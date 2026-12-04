#!/bin/bash
# Panel v3 build, step 4b: one catalogue reference per site (task N = line N of $V/catref/jobs.tsv, from catref_sites.py).
# Reference = only the streamed genomes whose genotype at the site was read directly (catref/gt/<site>.tsv): their
# phased scaffold haplotypes in a +-FLANK window plus the site, re-phased together with Beagle 5.5. Nothing is filled in.
# Kits are imputed against it later from their own stage-12 window genotypes (indel_window_target_impute.sh recipe).
#   sbatch -a 1-<n>%40 analysis/imputation_panel/v3/catref_build.sbatch
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=24G -t 4:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_catref.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; E=$D/envs/genomics/bin; V=$D/panel_v3; C=$V/catref
export OPENBLAS_NUM_THREADS=1; F=${FLANK:-500000}
read -r sid c pos ref alt < <(sed -n "${SLURM_ARRAY_TASK_ID:?}p" $C/jobs.tsv)
OUT=$C/ref/$sid.ref.bcf; mkdir -p $C/ref $C/logs
[ -s $OUT.csi ] && { echo "CATREF-DONE $sid (exists)"; exit 0; }
L=$(mktemp -d "${TMPDIR:-/tmp}/catref_$sid.XXXXXX"); trap 'rm -rf "$L"' EXIT
cut -f1 $C/gt/$sid.tsv > $L/dogs.txt
lo=$(( pos > F ? pos - F : 1 )); hi=$(( pos + F ))
# Window: the scaffold's phased biallelic records for these dogs, variable among them, minus anything at the site's own position
$E/bcftools view -r $c:$lo-$hi -S $L/dogs.txt -m2 -M2 $V/scaffold/$c.bcf -Ou \
  | $E/bcftools annotate -x INFO,^FORMAT/GT -Ou | $E/bcftools +fill-tags -Ou -- -t AC,AN \
  | $E/bcftools view -i "AC>0 && AC<AN && POS!=$pos" -Oz -o $L/win.vcf.gz
$E/bcftools index -t $L/win.vcf.gz
nwin=$($E/bcftools index -n $L/win.vcf.gz)
[ "$nwin" -ge 200 ] || { echo "CATREF-SKIP $sid only $nwin window sites"; exit 0; }
# The site, unphased, in the window's sample order
$E/bcftools query -l $L/win.vcf.gz > $L/order.txt
awk -F'\t' -v OFS='\t' -v c=$c -v p=$pos -v r=$ref -v a=$alt '
  NR==FNR {g[$1]=$2; next}
  {s[++n]=$1}
  END {
    print "##fileformat=VCFv4.2"; print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##contig=<ID=" c ">"
    h="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"; for(i=1;i<=n;i++) h=h "\t" s[i]; print h
    l=c "\t" p "\t.\t" r "\t" a "\t.\t.\t.\tGT"; for(i=1;i<=n;i++) l=l "\t" g[s[i]]; print l
  }' $C/gt/$sid.tsv $L/order.txt | $E/bgzip > $L/site.vcf.gz
$E/bcftools index -t $L/site.vcf.gz
$E/bcftools concat -a $L/win.vcf.gz $L/site.vcf.gz -Oz -o $L/merged.vcf.gz
$E/bcftools index -t $L/merged.vcf.gz
java -Xmx$(( ${SLURM_MEM_PER_NODE:-24576} / 1024 - 4 ))g -Djava.io.tmpdir=$L -jar $D/envs/lai/beagle.jar gt=$L/merged.vcf.gz \
  chrom=$c nthreads=${SLURM_CPUS_PER_TASK:-4} impute=false out=$L/phased > $C/logs/beagle_$sid.log 2>&1
$E/bcftools reheader --fai $D/canFam4.fa.fai $L/phased.vcf.gz | $E/bcftools +fill-tags -Ob -o $OUT.tmp -- -t AC,AN
mv $OUT.tmp $OUT && $E/bcftools index -f $OUT
# The site's genotypes must come out as they went in (observed, nothing to fill)
in=$(awk '{n+=($2=="0/1")+2*($2=="1/1")} END{print n}' $C/gt/$sid.tsv)
outac=$($E/bcftools query -i "POS=$pos && REF=\"$ref\" && ALT=\"$alt\"" -f '%AC/%AN' $OUT)
echo "CATREF-DONE $sid $c:$pos $(wc -l < $L/dogs.txt) dogs $nwin window sites site AC in=$in out=$outac"
