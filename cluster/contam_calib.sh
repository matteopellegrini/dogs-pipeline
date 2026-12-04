#!/bin/bash
# Calibration of analysis/contamination/contam_estimate.py on synthetic mixtures of two unrelated dogs.
# One task = one sample: subsample a major and (optionally) a minor dog's archived BAM to a target depth and
# minor fraction, merge (one read group, so GLIMPSE2 sees one dog), impute with the pipeline's own stage 7,
# then estimate. Everything bulky (BAM, GLIMPSE chunks) lives in node-local $TMPDIR; kept per sample in
# contam_calib/<name>/: meta.json, estimate.json, counts.npz.
#
#   sbatch -A pi_mcdb -p pi_shared --qos=pi_shared24 -a 1-N%20 -c 8 --mem=48G -t 12:00:00 \
#          --constraint="$(cat cluster/avx2_constraint.txt)" -J contam_calib cluster/contam_calib.sh contam_calib/manifest.tsv
#
# Manifest rows: name, major BAM, minor BAM ('-' = none), minor fraction, target depth, seed.
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONIOENCODING=utf-8 DOGS_SITE=hoffman
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
LIST="${1:?usage: sbatch ... cluster/contam_calib.sh <manifest>}"
row=$(sed -n "${SLURM_ARRAY_TASK_ID:?}p" "$LIST"); [ -n "$row" ] || exit 0
IFS=$'\t' read -r name major minor frac depth seed <<< "$row"
grep -q avx2 /proc/cpuinfo || { echo "CONTAM-FAIL $name: no avx2 on $(hostname)"; exit 1; }
O=$D/contam_calib/$name
[ -s "$O/estimate.json" ] && { echo "CONTAM-SKIP $name (done)"; exit 0; }
mkdir -p "$O"
S=$D/envs/genomics/bin/samtools; B=$D/envs/genomics/bin/bcftools; PY=$D/envs/genomics/bin/python3
NP=${SLURM_CPUS_PER_TASK:-8}
T=$(mktemp -d "${TMPDIR:-/tmp}/contam_${name}.XXXXXX") || { echo "CONTAM-FAIL $name (no local tmp)"; exit 1; }
trap 'rm -rf "$T"' EXIT

# Mean depth of a BAM: mapped reads on chr1-38 + X times mean read length over 2.33 Gb.
depth_of() {
  local m len
  m=$($S idxstats "$1" | awk '$1 ~ /^chr([0-9]+|X)$/ {s+=$3} END {print s}')
  len=$($S view -F 0x904 "$1" chr1:20000000-60000000 | head -200000 | awk '{s+=length($10)} END {print s/NR}')
  awk -v m="$m" -v l="$len" 'BEGIN {print m*l/2.33e9}'
}
# Subsample BAM $1 to depth $2 with seed $3 into $4, all reads in read group "mix".
sub() {
  local d f
  d=$(depth_of "$1")
  f=$(awk -v t="$2" -v d="$d" 'BEGIN {x=t/d; if (x>0.9999) x=0.9999; printf "%.6f", x}')
  echo "  $(basename "$1"): source ${d}x, keep $f"
  $S view -@ "$NP" -u --subsample "$f" --subsample-seed "$3" "$1" \
    | $S addreplacerg -@ "$NP" -m overwrite_all -r "@RG\tID:mix\tSM:$name" -O bam,level=1 -o "$4" - || return 1
  $S view -c -F 0x904 "$4"
}
t0=$(date +%s)
if [ "$minor" = "-" ]; then
  na=$(sub "$major" "$depth" "$seed" "$T/a.bam" | tail -1) || { echo "CONTAM-FAIL $name subsample"; exit 1; }
  nb=0; mv "$T/a.bam" "$T/mix.bam"
else
  na=$(sub "$major" "$(awk -v d="$depth" -v f="$frac" 'BEGIN {print d*(1-f)}')" "$seed" "$T/a.bam" | tail -1) || { echo "CONTAM-FAIL $name subsample"; exit 1; }
  nb=$(sub "$minor" "$(awk -v d="$depth" -v f="$frac" 'BEGIN {print d*f}')" "$((seed + 1))" "$T/b.bam" | tail -1) || { echo "CONTAM-FAIL $name subsample"; exit 1; }
  $S merge -@ "$NP" -c -p -o "$T/mix.bam" "$T/a.bam" "$T/b.bam" && rm -f "$T/a.bam" "$T/b.bam"
fi
$S index -c -@ "$NP" "$T/mix.bam" || { echo "CONTAM-FAIL $name index"; exit 1; }
printf '{"name": "%s", "major": "%s", "minor": "%s", "target_fraction": %s, "target_depth": %s, "reads_major": %s, "reads_minor": %s, "true_fraction": %s}\n' \
  "$name" "$(basename "$major")" "$(basename "$minor")" "$frac" "$depth" "$na" "$nb" \
  "$(awk -v a="$na" -v b="$nb" 'BEGIN {printf "%.5f", b/(a+b)}')" > "$O/meta.json"
cat "$O/meta.json"

# Stage 7 of the pipeline, unchanged, on the mixture.
W=$T/work; P=$T/pub; mkdir -p "$W" "$P"
ln -s "$T/mix.bam" "$W/markdup.bam"; ln -s "$T/mix.bam.csi" "$W/markdup.bam.csi"
sheet=$T/sheet.tsv
printf 'sample_id\tfastq_dir\tage\toutput_name\twork_dir\tpub_dir\tfrom_stage\tsex\tnotes\n' > "$sheet"
printf '%s\t%s\t\t%s\t%s\t%s\t7\t\tcontamination calibration\n' "$name" "$D/fastq/none" "$name" "$W" "$P" >> "$sheet"
snap=$(mktemp "$D/.rdp_snapshot_contam.XXXXXX.sh"); cp run_dog_pipeline.sh "$snap"
TO_STAGE=7 PUBLISH_RESULTS=0 GLIMPSE_PARALLEL=$NP bash "$snap" "$sheet" 2 7 > "$O/stage7.log" 2>&1; rc=$?
rm -f "$snap"
bcf=$(compgen -G "$W/glimpse2/*_imputed_dog10k.bcf" | head -1)
[ $rc -eq 0 ] && [ -n "$bcf" ] || { echo "CONTAM-FAIL $name stage7 rc=$rc"; exit 1; }
BCFTOOLS=$B $PY analysis/contamination/contam_estimate.py --bam "$T/mix.bam" --bcf "$bcf" \
  --sites contam_calib/sites.tsv --ref "$D/canFam4_plusY.fa" --threads "$NP" \
  --meta "$O/meta.json" --out "$O/estimate.json.tmp" --npz "$O/counts.npz" \
  && mv "$O/estimate.json.tmp" "$O/estimate.json" || { echo "CONTAM-FAIL $name estimate"; exit 1; }
echo "CONTAM-DONE $name $(( $(date +%s) - t0 ))s"
