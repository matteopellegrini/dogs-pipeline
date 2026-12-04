#!/bin/bash
# Panel v3 build, step 3a (array 1-39; 39 = chrX PAR, which only the combined panel v2 file has): panel v2 per chromosome as VCF with AC/AN, the Beagle reference for phasing
# the added genomes (Beagle reads VCF/bref3, not BCF; pilot recipe).
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=8G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_prep_ref.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; E=$D/envs/genomics/bin; V=$D/panel_v3; c=chr$SLURM_ARRAY_TASK_ID; [ $c = chr39 ] && c=chrX
mkdir -p $V/ref
if [ ! -s $V/ref/v2_$c.bcf ]; then
  if [ $c = chrX ]; then $E/bcftools view -r chrX ref_panel_v2/AutoAndXPAR.Dog10K_DAP.bcf -Ob -o $V/ref/v2_$c.bcf && $E/bcftools index -f $V/ref/v2_$c.bcf
  else ln -sf $D/ref_panel_v2/chr/$c.bcf $V/ref/v2_$c.bcf; ln -sf $D/ref_panel_v2/chr/$c.bcf.csi $V/ref/v2_$c.bcf.csi; fi
fi
[ -s $V/ref/refac_$c.vcf.gz.csi ] && { echo "PREP-DONE $c (exists)"; exit 0; }
$E/bcftools +fill-tags $V/ref/v2_$c.bcf -Oz -o $V/ref/refac_$c.vcf.gz.tmp -- -t AC,AN
mv $V/ref/refac_$c.vcf.gz.tmp $V/ref/refac_$c.vcf.gz && $E/bcftools index -f $V/ref/refac_$c.vcf.gz
echo "PREP-DONE $c $($E/bcftools index -n $V/ref/refac_$c.vcf.gz) sites"
