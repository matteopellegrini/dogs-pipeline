#!/bin/bash
# Panel v3 build, relatedness input: the 306 gVCF-only SRA genomes (pilot_existing_dogs.tsv) at the PCA sites of one
# chromosome (array 1-38). gVCF hom-ref bands count as 0/0 (pilot_genotypes.py), so KING sees their opposite homozygotes.
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=8G -t 4:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_gvcf_pca.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; E=$D/envs/genomics/bin; O=$D/pca_all; V=$D/panel_v3; c=chr$SLURM_ARRAY_TASK_ID
export OPENBLAS_NUM_THREADS=1 THREADS=2
mkdir -p $V/king/gvcf
awk -F'\t' -v OFS='\t' '{print $1, $2, $3 "," $4}' $O/sites/$c.tsv | gzip > $V/king/gvcf/sites_$c.tsv.gz
cut -f1-3 analysis/imputation_panel/pilot_existing_dogs.tsv | grep -v '^#' > $V/king/gvcf/dogs.tsv
$E/python3 analysis/imputation_panel/pilot_genotypes.py $c $V/king/gvcf/sites_$c.tsv.gz $V/king/gvcf/dogs.tsv 2>/dev/null \
  | $E/bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
  | $E/python -I analysis/pca_all/gt2npy.py $O/sites/$c.tsv $V/king/gvcf/$c.npy
[ $c = chr1 ] && cut -f1 $V/king/gvcf/dogs.tsv > $V/king/gvcf/samples.txt
echo GVCF-PCA-DONE $c
