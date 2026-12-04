#!/bin/bash
# Cohort scan with the sample-contamination estimator (analysis/contamination/contam_estimate.py, calibrated by
# cluster/contam_calib.sh). Read-only: nothing published is touched. One kit per row; STRIDE rows per task.
#   Inputs: the kit's archived markdup BAM (else the work dir's) and the imputed BCF the live report uses (the list's
#   work dir glimpse2/*_imputed_dog10k.bcf, resolved: imp2 for wis1128_work rows). Sites = contam_calib/sites.tsv.
#   Output: contam_scan/<base>/{estimate.json,counts.npz}; summarise with analysis/contamination/contam_scan_summary.py.
#
#   sbatch -A pi_matteop -p campus --qos=campus24 -a 1-300%60 -c 4 --mem=8G -t 12:00:00 -J contam_scan \
#          --export=ALL,STRIDE=300 cluster/contam_scan.sh logs/wis1128_final_list.tsv
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONIOENCODING=utf-8
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
LIST="${1:?list}"; STRIDE=${STRIDE:-1}
A=/u/project/pellegrini_archive/data/dogs_bams
B=$D/envs/genomics/bin/bcftools; PY=$D/envs/genomics/bin/python3
N=$(wc -l < "$LIST")
for ((i=SLURM_ARRAY_TASK_ID; i<=N; i+=STRIDE)); do
  row=$(sed -n "${i}p" "$LIST"); [ -n "$row" ] || continue
  name=$(echo "$row" | cut -f1); PUB=$(echo "$row" | cut -f3); WORK0=$(echo "$row" | cut -f4)
  base=$(basename "$PUB"); O=$D/contam_scan/$base
  [ -s "$O/estimate.json" ] && { echo "CSCAN-SKIP $name (done)"; continue; }
  bcf=$(ls "$WORK0"/glimpse2/*_imputed_dog10k.bcf 2>/dev/null | head -1)
  [ -n "$bcf" ] || { echo "CSCAN-SKIP $name (no bcf)"; continue; }
  bcf=$(readlink -f "$bcf")
  bam=""
  for cand in "$A/$name.markdup.bam" "$A/$base.markdup.bam" "$A/${base#pk-}.markdup.bam" "$WORK0/markdup.bam" "$WORK0/sites.bam"; do
    [ -s "$cand" ] && { bam=$(readlink -f "$cand"); break; }
  done
  [ -n "$bam" ] || { echo "CSCAN-SKIP $name (no BAM)"; continue; }
  mkdir -p "$O"
  echo "{\"name\": \"$name\", \"bam\": \"$bam\", \"bcf\": \"$bcf\"}" > "$O/meta.json"
  if BCFTOOLS=$B $PY analysis/contamination/contam_estimate.py --bam "$bam" --bcf "$bcf" --sites contam_calib/sites.tsv \
       --ref "$D/canFam4_plusY.fa" --threads "${SLURM_CPUS_PER_TASK:-4}" --meta "$O/meta.json" \
       --out "$O/estimate.json.tmp" --npz "$O/counts.npz" > /dev/null 2> "$O/err.log"; then
    mv "$O/estimate.json.tmp" "$O/estimate.json"; echo "CSCAN-DONE $name"
  else
    echo "CSCAN-FAIL $name"; tail -3 "$O/err.log"
  fi
done
