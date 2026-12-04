#!/bin/bash
# KB (cat218) catalogue reference rebuilt from spanning-read genotypes, then re-validated and re-compared.
#  1. kb_ref_genotype.py count over every read slice -> call -> catref/gt/cat218.tsv (old pileup one kept as .pileup.tsv)
#  2. catref_build.sbatch + catref_validate.sbatch for the cat218 line, in this allocation
#  3. catref_vs_report.py + catref_combine.py on the five imputable sites
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 4 --mem=24G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/kb_fix.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; V=$D/panel_v3; C=$V/catref; E=$D/envs/genomics/bin; P=$E/python3; S=analysis/imputation_panel/v3
export OPENBLAS_NUM_THREADS=1 PATH=$D/envs/genomics/bin:$PATH
mkdir -p $C/kbfix $C/ref/old_pileup $C/val/old_pileup
[ -s $C/kbfix/counts.tsv ] || $P $S/kb_ref_genotype.py count $V/catalogue/slices_all.list $C/kbfix/counts.tsv
[ -s $C/gt/cat218.pileup.tsv ] || cp $C/gt/cat218.tsv $C/gt/cat218.pileup.tsv
$E/bcftools query -l $V/scaffold/chr38.bcf > $C/kbfix/scaffold_samples.txt
$P $S/kb_ref_genotype.py call $C/kbfix/counts.tsv $C/gt/cat218.pileup.tsv $C/kbfix/cat218.tsv $C/kbfix/scaffold_samples.txt
cp $C/kbfix/cat218.tsv $C/gt/cat218.tsv
n=$(grep -n "^cat218	" $C/jobs.tsv | cut -d: -f1)
for f in $C/ref/cat218.ref.bcf $C/ref/cat218.ref.bcf.csi; do [ -e $f ] && mv $f $C/ref/old_pileup/; done
for f in $C/val/cat218.kfold.tsv $C/val/cat218.cohort.tsv; do [ -e $f ] && mv $f $C/val/old_pileup/; done
SLURM_ARRAY_TASK_ID=$n bash $S/catref_build.sbatch
SLURM_ARRAY_TASK_ID=$n bash $S/catref_validate.sbatch
$P $S/catref_vs_report.py logs/kary1112_list.tsv $C work_panel_v3/cohort_reads.tsv.gz $C/compare/top5kb cat411 cat218 cat001 cat349 cat280
$P $S/catref_combine.py $C/compare/top5kb.kits.tsv logs/kary1112_list.tsv $C/compare/combinekb
echo KBFIX-DONE
