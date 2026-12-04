#!/bin/bash
# Panel v3 build, step 1: forced-allele calls at every catalogue small variant from the streamed genomes' read slices
# (frozen list $O/slices_all.list of sra_slices/<BS>.bam), in batches of 400 BAMs (array 1..ceil(n/400)); recipe of analysis/omia/catalogue_public_carriers.sh.
# Output panel_v3/catalogue/slices.<task>.tsv.gz: key (CHROM:POS:REF:ALT, normalised) dog GT DP.
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=16G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_catslices.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export PATH=$D/envs/genomics/bin:$PATH OPENBLAS_NUM_THREADS=1
P=reference_panel/panel_v3; O=panel_v3/catalogue; FASTA=canFam4_plusY.fa; NP=${SLURM_CPUS_PER_TASK:-4}; k=$SLURM_ARRAY_TASK_ID
mkdir -p $O
[ -s $O/alleles.tsv.gz.tbi ] || { zcat $P/v3_small.alleles.tsv.gz > $O/alleles.$k.tsv && bgzip -f $O/alleles.$k.tsv && \
  tabix -f -s1 -b2 -e2 $O/alleles.$k.tsv.gz && mv $O/alleles.$k.tsv.gz $O/alleles.tsv.gz && mv $O/alleles.$k.tsv.gz.tbi $O/alleles.tsv.gz.tbi || true; }
sed -n "$(( (k-1)*400 + 1 )),$(( k*400 ))p" $O/slices_all.list > $O/slices.$k.list
L=$(mktemp -d "${TMPDIR:-/tmp}/v3cat_$k.XXXXXX"); trap 'rm -rf "$L"' EXIT
bcftools mpileup --threads $NP -f $FASTA -R $P/v3_small.regions.tsv -q 20 -Q 20 -B -m 1 -d 1000 -a FORMAT/AD,FORMAT/DP \
    -b $O/slices.$k.list -Ou 2>$L/mpileup.log \
  | bcftools call -m -A -C alleles -T $O/alleles.tsv.gz -Ou 2>/dev/null | bcftools norm -f $FASTA -m -any -Ou 2>/dev/null \
  | bcftools query -f '%CHROM:%POS:%REF:%ALT[\t%SAMPLE=%GT=%DP]\n' \
  | awk -F'\t' -v OFS='\t' '{for(i=2;i<=NF;i++){split($i,a,"="); print $1,a[1],a[2],a[3]}}' | gzip > $O/slices.$k.tsv.gz.tmp
mv $O/slices.$k.tsv.gz.tmp $O/slices.$k.tsv.gz
echo "CATSLICES-DONE $k $(wc -l < $O/slices.$k.list) BAMs $(zcat $O/slices.$k.tsv.gz | wc -l) rows"
