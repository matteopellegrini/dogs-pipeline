#!/bin/bash
# Stage-9 rerun (breed 9, relatives 9b, chromosome painting 9c, Y line 9d) with another breed panel, into a STAGING
# copy of each kit's published results: nothing published is touched. Promote breed_result.json + local_ancestry.json
# afterwards (cluster/catref_promote.sh pattern), then republish those two files only.
#   Reads the SAME imputed BCF the live report uses: the list's work dir glimpse2/*_imputed_dog10k.bcf, resolved
#   (wis1128_work rows -> dogs_imputed_v2 = imp2; never the stale work_prosper v1 BCF for those kits).
#   Fresh work dir per kit (work_<TAG>/<base>/analysis: BCF symlink + BAM symlink for 9d) so no output is written
#   through a symlink into an original work dir.
#
#   sbatch -A pi_matteop -p campus --qos=campus24 -a 1-N%60 -c 2 --mem=16G -t 2:00:00 -J rerun9_<tag> \
#          --export=ALL,PANEL=breed_panel_v3b,TAG=bv3 cluster/rerun9_stage.sh <list>   (rows: name, barcode, pub, work)
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONIOENCODING=utf-8 DOGS_SITE=hoffman
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
LIST="${1:?list}"; PANEL="${PANEL:?PANEL=breed_panel_...}"; TAG="${TAG:?TAG}"
[ -s "$D/$PANEL/phat.npy" ] || { echo "RERUN9S-FAIL no panel $PANEL"; exit 1; }
row=$(sed -n "${SLURM_ARRAY_TASK_ID:?}p" "$LIST"); [ -n "$row" ] || exit 0
name=$(echo "$row" | cut -f1); PUB=$(echo "$row" | cut -f3); WORK0=$(echo "$row" | cut -f4)
base=$(basename "$PUB")
STAGE=$D/results_$TAG/$base
[ -s "$STAGE/.done" ] && { echo "RERUN9S-SKIP $name (done)"; exit 0; }
bcf=$(ls "$WORK0"/glimpse2/*_imputed_dog10k.bcf 2>/dev/null | head -1)
[ -n "$bcf" ] || { echo "RERUN9S-SKIP $name (no bcf)"; exit 0; }
bcf=$(readlink -f "$bcf")
idx=""; for i in "$bcf.csi" "$bcf.tbi"; do [ -s "$i" ] && { idx=$i; break; }; done
[ -n "$idx" ] || { echo "RERUN9S-FAIL $name: BCF has no index"; exit 1; }

rm -rf "$STAGE"; mkdir -p "$STAGE"
find "$PUB" -maxdepth 1 -type f ! -name '*.pre-*' -exec cp -p {} "$STAGE/" \;
WORK=$D/work_$TAG/$base/analysis
rm -rf "$WORK"; mkdir -p "$WORK/glimpse2"
ln -s "$bcf" "$WORK/glimpse2/${name}_imputed_dog10k.bcf"; ln -s "$idx" "$WORK/glimpse2/${name}_imputed_dog10k.bcf.${idx##*.}"
bam=$(readlink -f "$WORK0/markdup.bam" 2>/dev/null)
if [ -n "$bam" ] && [ -s "$bam" ]; then
  ln -s "$bam" "$WORK/markdup.bam"
  for i in "$bam.bai" "$bam.csi" "${bam%.bam}.bai"; do [ -s "$i" ] && { ln -s "$i" "$WORK/markdup.bam.${i##*.}"; break; }; done
fi

sheet=$(mktemp "$D/logs/sheet9s.XXXXXX.tsv")
printf 'sample_id\tfastq_dir\tage\toutput_name\twork_dir\tpub_dir\tfrom_stage\tsex\tnotes\n' > "$sheet"
printf '%s\t%s\t\t%s\t%s\t%s\t9\t\tstage-9 staging with %s\n' "$name" "$D/fastq/none" "$name" "$WORK" "$STAGE" "$PANEL" >> "$sheet"
# snapshot in the repo root (the pipeline resolves site/hoffman.sh from its own path)
snap=$(mktemp "$D/.rdp_snapshot9s.XXXXXX.sh"); cp run_dog_pipeline.sh "$snap"
BREED_PANEL="$D/$PANEL" TO_STAGE=9 PUBLISH_RESULTS=0 bash "$snap" "$sheet" 2 9 > "$WORK/../pipeline.log" 2>&1; rc=$?
rm -f "$sheet" "$snap"
k=$(envs/genomics/bin/python3 -c "import json,sys;d=json.load(open(sys.argv[1]));print(d.get('k'), d.get('snps_used'))" "$STAGE/breed_result.json" 2>/dev/null)
if [ $rc -eq 0 ] && [ "$STAGE/breed_result.json" -nt "$WORK/glimpse2" ] && [ -n "$k" ]; then
  echo "$name $(date -Is) k/snps $k" > "$STAGE/.done"
  echo "RERUN9S-DONE $name k/snps $k"
else
  echo "RERUN9S-FAIL $name rc=$rc k/snps '$k'"; tail -20 "$WORK/../pipeline.log"
  exit 1
fi
