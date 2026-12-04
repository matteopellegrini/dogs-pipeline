#!/bin/bash
# PCA of every genotyped dog, step 1 (array 1-38, one chromosome per task):
# pick common biallelic SNPs from the Dog10K+DAP reference panel (MAF >= 0.05,
# one per 40 kb) and extract all 9,757 panel genotypes at them.
#SBATCH -A pi_matteop -p campus -c 2 --mem=8G -t 6:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/pca_panel.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; E=$D/envs/genomics/bin; O=$D/pca_all; S=$D/analysis/pca_all
c=$SLURM_ARRAY_TASK_ID; P=$D/ref_panel_v2/chr/chr$c.bcf
export OPENBLAS_NUM_THREADS=1
mkdir -p $O/sites $O/panel
$E/bcftools view -G -v snps -m2 -M2 -i 'AC/AN>=0.05 && AC/AN<=0.95' $P -Ou \
  | $E/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' \
  | awk -F'\t' '$2-last>=40000{print; last=$2}' > $O/sites/chr$c.tsv.tmp
mv $O/sites/chr$c.tsv.tmp $O/sites/chr$c.tsv
cut -f1,2 $O/sites/chr$c.tsv > $O/sites/chr$c.pos
$E/bcftools view -T $O/sites/chr$c.pos $P -Ou \
  | $E/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
  | $E/python -I $S/gt2npy.py $O/sites/chr$c.tsv $O/panel/chr$c.npy
[ $c = 1 ] && $E/bcftools query -l $P > $O/panel/samples.txt
echo PCA-PANEL-DONE chr$c $(wc -l < $O/sites/chr$c.tsv)
