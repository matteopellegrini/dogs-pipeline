#!/bin/bash
# Panel v3 build, step 3c (array 1-39, 39 = chrX PAR): panel v2 + every phased batch of one chromosome -> panel v3 scaffold.
# Genomes in exclude_samples.tsv (pool-seq, cell lines, Pleistocene) are removed here (they were phased in batches).
# GLIMPSE2 aborts on monomorphic reference sites (AC==0 or AC==AN) and on duplicate records: drop both.
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=32G -t 24:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_merge.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; E=$D/envs/genomics/bin; V=$D/panel_v3; c=chr$SLURM_ARRAY_TASK_ID; [ $c = chr39 ] && c=chrX
mkdir -p $V/scaffold
L=$(mktemp -d "${TMPDIR:-/tmp}/v3merge_${c}.XXXXXX"); trap 'rm -rf "$L"' EXIT
grep -v '^#' $D/analysis/imputation_panel/v3/exclude_samples.tsv | cut -f1 > $L/exclude.txt
nb=$(ls $V/phased/$c.batch_*.bcf | wc -l); ne=$(grep -c "^$c	" $V/phase_jobs.tsv)
[ "$nb" = "$ne" ] || { echo "MERGE-FAIL $c: $nb of $ne batches phased"; exit 1; }
$E/bcftools merge -m none --threads 4 $V/ref/v2_$c.bcf $V/phased/$c.batch_*.bcf -Ou \
  | $E/bcftools view -S ^$L/exclude.txt --force-samples -Ou \
  | $E/bcftools +fill-tags -Ou -- -t AC,AN \
  | $E/bcftools view -i 'AC>0 && AC<AN' -Ou \
  | $E/bcftools norm -d exact -Ob -o $V/scaffold/$c.bcf.tmp
mv $V/scaffold/$c.bcf.tmp $V/scaffold/$c.bcf && $E/bcftools index -f $V/scaffold/$c.bcf
echo "MERGE-DONE $c $($E/bcftools query -l $V/scaffold/$c.bcf | wc -l) dogs $($E/bcftools index -n $V/scaffold/$c.bcf) sites (v2 $($E/bcftools index -n $V/ref/v2_$c.bcf))"
