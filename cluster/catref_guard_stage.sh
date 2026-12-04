#!/bin/bash
# Catalogue-reference calls (panel v3 step 7) on one published kit, into a STAGING copy of its results. Nothing
# published is touched: compare with analysis/imputation_panel/v3/catref_stage_compare.py, then promote + republish
# only on Matteo's go.
#   Reruns stage 13 (coat colour, AMY2B, single-gene traits; PANEL_V3=0 so 13c is not rerun) with CATREF_CALLS set,
#   then rewrites the MC1R / TYRP1 bs / KRT71 / ATP7B entries of omia_result.json (catref_omia_apply.py).
#   Inputs: the kit's live imputed BCF (pellegrini_archive/data/dogs_imputed_v2/<name>.bcf, imp2) and reads (archived
#   markdup BAM, else the work dir's markdup/sites BAM); per-kit GPs from catref_stage_prep.py in results_catref/_calls.
#
#   sbatch -A pi_matteop -p campus --qos=campus24 -a 1-N%40 -c 1 --mem=6G -t 1:00:00 -J catref_stage \
#          cluster/catref_stage.sh <list>            (rows: name, barcode, pub dir, work dir)
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONIOENCODING=utf-8 DOGS_SITE=hoffman
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
LIST="${1:?usage: sbatch ... cluster/catref_stage.sh <list>}"
A=/u/project/pellegrini_archive/data/dogs_bams
KEEP=/u/project/pellegrini_archive/data/dogs_imputed_v2
CALLS=$D/results_catref/_calls
row=$(sed -n "${SLURM_ARRAY_TASK_ID:?}p" "$LIST"); [ -n "$row" ] || exit 0
name=$(echo "$row" | cut -f1); PUB=$(echo "$row" | cut -f3); WORK0=$(echo "$row" | cut -f4)
base=$(basename "$PUB")
STAGE=$D/results_catref_g/$base
[ -s "$STAGE/.done" ] && { echo "CRSTAGE-SKIP $name (done)"; exit 0; }
lc=$(echo "$name" | tr '[:upper:]' '[:lower:]')
[ -s "$CALLS/$lc.tsv" ] || { echo "CRSTAGE-SKIP $name (no catref calls)"; exit 0; }
bcf="$KEEP/$name.bcf"
[ -s "$bcf" ] || { echo "CRSTAGE-SKIP $name (no imp2 BCF)"; exit 0; }
bam=""
for cand in "$A/$name.markdup.bam" "$A/$base.markdup.bam" "$A/${base#pk-}.markdup.bam" "$WORK0/markdup.bam" "$WORK0/sites.bam"; do
  [ -s "$cand" ] && { bam=$cand; break; }
done
[ -n "$bam" ] || { echo "CRSTAGE-SKIP $name (no BAM)"; exit 0; }
idx=""; for i in "$bam.csi" "$bam.bai" "${bam%.bam}.bai"; do [ -s "$i" ] && { idx=$i; break; }; done
[ -n "$idx" ] || { echo "CRSTAGE-FAIL $name: BAM has no index"; exit 1; }

mkdir -p "$STAGE"
find "$PUB" -maxdepth 1 -type f ! -name '*.pre-*' -exec cp -p {} "$STAGE/" \;
# guard rerun: start from the conditions table as it was before the catref rewrite (tag cr1203)
[ -s "$PUB/omia_result.pre-cr1203.json" ] && cp -p "$PUB/omia_result.pre-cr1203.json" "$STAGE/omia_result.json"
WORK=$D/work_crg/$base/analysis
rm -rf "$WORK"; mkdir -p "$WORK/glimpse2"
ln -s "$bam" "$WORK/markdup.bam"
case $idx in *.csi) ln -s "$idx" "$WORK/markdup.bam.csi";; *) ln -s "$idx" "$WORK/markdup.bam.bai";; esac
ln -s "$bcf" "$WORK/glimpse2/${name}_imputed_dog10k.bcf"; ln -s "$bcf.csi" "$WORK/glimpse2/${name}_imputed_dog10k.bcf.csi"

sheet=$(mktemp "$D/logs/sheet_cr.XXXXXX.tsv")
printf 'sample_id\tfastq_dir\tage\toutput_name\twork_dir\tpub_dir\tfrom_stage\tsex\tnotes\n' > "$sheet"
printf '%s\t%s\t\t%s\t%s\t%s\t13\t\tcatalogue-reference staging\n' "$name" "$D/fastq/none" "$name" "$WORK" "$STAGE" >> "$sheet"
snap=$(mktemp "$D/.rdp_snapshot_cr.XXXXXX.sh"); cp run_dog_pipeline.sh "$snap"
CATREF_CALLS="$CALLS/$lc.tsv" PANEL_V3=0 TO_STAGE=13 PUBLISH_RESULTS=0 bash "$snap" "$sheet" 2 13; rc=$?
rm -f "$sheet" "$snap"
if [ $rc -eq 0 ] && [ -s "$STAGE/coat_color.json" ]; then
  envs/genomics/bin/python3 analysis/imputation_panel/v3/catref_omia_apply.py "$CALLS/$lc.tsv" "$STAGE/omia_result.json" \
    "$STAGE/omia_result.json" "$CALLS/$lc.reads.json" "$STAGE/coat_color.json" || { echo "CRSTAGE-FAIL $name (omia apply)"; exit 1; }
  echo "$name $(date -Is)" > "$STAGE/.done"
  rm -rf "$D/work_crg/$base"
  echo "CRSTAGE-DONE $name"
else
  echo "CRSTAGE-FAIL $name rc=$rc"
  exit 1
fi
