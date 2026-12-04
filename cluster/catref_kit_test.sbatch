#!/bin/bash
# Freeze the 5 validated catalogue references into reference_panel/panel_v3/catref, then run catref_kit.sh on test kits
# (task N = line N of logs/catref_kit_test.tsv) and compare with the cohort GPs / reads in results_catref/_calls.
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 2 --mem=8G -t 1:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/catref_kit_test.%A.%a.log
D=/u/project/pellegrini/gkislik/dogs; cd $D
export PATH=$D/envs/genomics/bin:$PATH OPENBLAS_NUM_THREADS=1
M=$D/reference_panel/panel_v3/catref
if [ "${SLURM_ARRAY_TASK_ID}" = 1 ] && [ ! -s $M/sites.tsv ]; then
  mkdir -p $M.tmp
  for s in cat411 cat218 cat349 cat280 cat001; do
    bcftools view -Oz -o $M.tmp/$s.ref.vcf.gz panel_v3/catref/ref/$s.ref.bcf && tabix -f -p vcf $M.tmp/$s.ref.vcf.gz
  done
  printf '#site_id\tchrom\tpos\tref\talt\n' > $M.tmp/sites.tsv
  grep -E '^(cat411|cat218|cat349|cat280|cat001)\b' panel_v3/catref/jobs.tsv | cut -f1-5 >> $M.tmp/sites.tsv
  mv $M.tmp $M
fi
while [ ! -s $M/sites.tsv ]; do sleep 10; done
row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" logs/catref_kit_test.tsv); name=$(echo "$row" | cut -f1); pub=$(echo "$row" | cut -f3); w=$(echo "$row" | cut -f4)
base=$(basename $pub); A=/u/project/pellegrini_archive/data/dogs_bams
bam=""; for c in "$A/$name.markdup.bam" "$A/$base.markdup.bam" "$A/${base#pk-}.markdup.bam" "$w/markdup.bam"; do [ -s "$c" ] && { bam=$c; break; }; done
lc=$(echo $name | tr A-Z a-z); O=$D/logs/catref_kit_test/$lc
time bash analysis/imputation_panel/v3/catref_kit.sh $lc $bam /u/project/pellegrini_archive/data/dogs_imputed_v2/$name.bcf $M $O
echo "== cohort"; cat results_catref/_calls/$lc.tsv results_catref/_calls/$lc.reads.json; echo; echo "== kit"; cat $O/calls.tsv $O/reads.json
