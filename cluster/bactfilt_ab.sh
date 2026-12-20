#!/bin/bash
# A/B test of analysis/omia/bacterial_read_filter.py: score each kit's Panel v3 calls with and without the
# bacterial-read filter (same BAM, imputed BCF, frozen model). Nothing published or applied.
#   sbatch -A pi_matteop -p campus --qos=campus24 -a 1-<N/CHUNK> -c 1 --mem=4G -t 4:00:00 \
#          --constraint="$(cat cluster/avx2_constraint.txt)" -J bactab cluster/bactfilt_ab.sh <kit names> <out dir>
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
export OPENBLAS_NUM_THREADS=1
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
grep -q avx2 /proc/cpuinfo || { echo "AB-FAIL no avx2 on $(hostname)"; exit 1; }
export PATH="$D/envs/genomics/bin:$PATH" DATA_PYTHON="$D/envs/genomics/bin/python3" FASTA="$D/canFam4_plusY.fa"
M=reference_panel/panel_v3; OUTD="${2:?out dir}"; C=${CHUNK:-5}
for r in $(seq $(( (${SLURM_ARRAY_TASK_ID:?} - 1) * C + 1 )) $(( SLURM_ARRAY_TASK_ID * C ))); do
  name=$(sed -n "${r}p" "${1:?list}"); [ -n "$name" ] || break
  row=$(awk -v n="$name" '$1==n' logs/nd1115_list.tsv | head -1); PUB=$(echo "$row" | cut -f3); WORK0=$(echo "$row" | cut -f4)
  [ -n "$PUB" ] || { echo "AB-SKIP $name not in list"; continue; }
  base=$(basename "$PUB"); A=/u/project/pellegrini_archive/data/dogs_bams
  bam=""; for c in "$A/$name.markdup.bam" "$A/$base.markdup.bam" "$WORK0/markdup.bam"; do [ -s "$c" ] && { bam=$c; break; }; done
  [ -n "$bam" ] || { echo "AB-SKIP $name no BAM"; continue; }
  O=$OUTD/$name; rm -rf "$O"; mkdir -p "$O"
  BACTERIAL_FILTER=0 bash analysis/omia/panel_v3_kit.sh "$name" "$bam" "/u/project/pellegrini_archive/data/dogs_imputed_v2/$name.bcf" \
       "$PUB" $M "$O/kit_off" >/dev/null \
    && cp -r "$O/kit_off" "$O/kit_on" \
    && "$DATA_PYTHON" analysis/omia/bacterial_read_filter.py $M/bacterial_sites.tsv "$bam" "$FASTA" $M/v3_small.alleles.tsv.gz "$O/kit_on" \
    && "$DATA_PYTHON" analysis/omia/panel_v3_breed_prior.py score $M "$O/kit_off" "$O/score_off" >/dev/null \
    && "$DATA_PYTHON" analysis/omia/panel_v3_breed_prior.py score $M "$O/kit_on" "$O/score_on" >/dev/null \
    && echo "AB-DONE $name" || echo "AB-FAIL $name"
done
