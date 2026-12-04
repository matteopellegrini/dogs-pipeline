#!/bin/bash
# Panel v3 build, step 3b: phase one batch of added genomes on one chromosome against panel v2 with Beagle 5.5
# (impute=false: phases every panel site and fills the batch's missing genotypes from the reference).
# Task N = line N of $V/phase_jobs.tsv ("chrK<TAB>batch_NN"). Batches are independent, so stragglers become a new batch.
#   sbatch -a 1-<n>%<k> analysis/imputation_panel/v3/phase.sbatch   (Java heap = job memory - 10 GB; chromosomes <= 65 Mb run in 60G, 2026-12-01)
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 8 --mem=120G -t 24:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_phase.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; E=$D/envs/genomics/bin; V=$D/panel_v3
export OPENBLAS_NUM_THREADS=1 THREADS=${SLURM_CPUS_PER_TASK:-8}
read -r c b < <(sed -n "${SLURM_ARRAY_TASK_ID:?}p" ${JOBS:-$V/phase_jobs.tsv})
OUTB=$V/phased/$c.$b.bcf; mkdir -p $V/phased $V/logs
[ -s $OUTB.csi ] && { echo "PHASE-DONE $c $b (exists)"; exit 0; }
L=$(mktemp -d "${TMPDIR:-/tmp}/v3phase_${c}_${b}.XXXXXX"); trap 'rm -rf "$L"' EXIT
# Unphased genotypes at panel v2's sites (DP >= 5, else missing), AC/AN added for Beagle's input checks
$E/python3 analysis/imputation_panel/pilot_genotypes.py $c ref_panel_v2/sites/$c.tsv.gz $V/batches/$b.tsv 2>$V/logs/missing_$c.$b.txt \
  | $E/bcftools +fill-tags - -Oz -o $L/add.vcf.gz -- -t AC,AN
$E/bcftools index -f $L/add.vcf.gz
awk '{s+=$3; n++} END{printf "'$c' '$b': mean missing per dog %.3f over %d dogs\n", s/n, n}' $V/logs/missing_$c.$b.txt
java -Xmx$(( ${SLURM_MEM_PER_NODE:-122880} / 1024 - 10 ))g -Djava.io.tmpdir=$L -jar $D/envs/lai/beagle.jar gt=$L/add.vcf.gz ref=$V/ref/refac_$c.vcf.gz \
  chrom=$c nthreads=$THREADS impute=false out=$L/phased > $V/logs/beagle_$c.$b.log 2>&1
# Beagle writes no ##contig lines, which BCF needs
$E/bcftools reheader --fai $D/canFam4.fa.fai $L/phased.vcf.gz | $E/bcftools view -Ob -o $OUTB.tmp
mv $OUTB.tmp $OUTB && $E/bcftools index -f $OUTB
echo "PHASE-DONE $c $b $($E/bcftools query -l $OUTB | wc -l) dogs $($E/bcftools index -n $OUTB) sites"
