#!/bin/bash
# Recompute ONLY the read-depth copy-number trait cards (SLC45A2 albinism, ALX4 blue eyes) in published
# traits_result.json files with the current trait_stage.py engine, then refresh the eye colour card.
# A kit's file is rewritten (old copy kept once as traits_result.pre-$TAG.json, the republish key for
# cluster/republish_files.sh) only when one of those cards' genotype/result/confidence changes.
#   sbatch -A pi_matteop -p campus -a 1-21%21 -c 1 --mem=3G -t 1:00:00 -J cnv1218 \
#          cluster/patch_cnv_traits_slurm.sh TAG LIST 100
# LIST rows: pk, barcode, pub dir, work dir (as logs/dims1217_list.tsv); kits sharing a pub dir run once.
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONIOENCODING=utf-8
PY=envs/genomics/bin/python3
TAG=$1; LIST=$2; PER=${3:-100}
start=$(( (SLURM_ARRAY_TASK_ID - 1) * PER + 1 )); end=$(( start + PER - 1 ))
ok=0; same=0; fail=0; skip=0; seen=""
while IFS=$'\t' read -r pk barcode pub work; do
  [[ -n "$pk" && -d "$pub" && -s "$pub/traits_result.json" ]] || continue
  case " $seen " in *" $pub "*) continue;; esac; seen="$seen $pub"
  [[ -f "$pub/traits_result.pre-$TAG.json" ]] && { skip=$((skip+1)); continue; }
  bam=""; for b in "$work/markdup.bam" "$work/sites.bam" "work_prosper/$pk/analysis/markdup.bam" "work_prosper/$pk/analysis/sites.bam"; do
    [[ -s "$b" ]] && { bam=$b; break; }; done     # a sites.bam slice gives no CNV call (empty baseline windows)
  [[ -n "$bam" ]] || { echo "CNV-NOBAM $pk"; fail=$((fail+1)); continue; }
  tmp="$pub/traits_result.json.$TAG.tmp"; cp -p "$pub/traits_result.json" "$tmp"
  if ! out=$($PY -I analysis/traits/patch_cnv_traits.py reference_json/trait_catalog.json "$tmp" --bam "$bam" 2>&1); then
    rm -f "$tmp"; echo "CNV-FAIL $pk"; fail=$((fail+1)); continue
  fi
  echo "$out" | sed "s/^/$pk\t/"
  if grep -q '^CHANGED' <<< "$out"; then
    if [[ -s "$pub/coat_color.json" ]] && grep -q '"eye_colour"' "$tmp"; then
      $PY -I analysis/traits/eye_colour.py "$pub/coat_color.json" "$tmp" > /dev/null 2>&1 || { rm -f "$tmp"; echo "EYE-FAIL $pk"; fail=$((fail+1)); continue; }
    fi
    cp -p "$pub/traits_result.json" "$pub/traits_result.pre-$TAG.json"
    mv "$tmp" "$pub/traits_result.json"; touch "$pub/traits_result.json"; ok=$((ok+1))
  else rm -f "$tmp"; same=$((same+1)); fi
done < <(sed -n "${start},${end}p" "$LIST")
echo "CNV-PATCH-DONE task=$SLURM_ARRAY_TASK_ID changed=$ok same=$same fail=$fail skip=$skip"
