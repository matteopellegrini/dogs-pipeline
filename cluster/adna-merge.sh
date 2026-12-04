#!/bin/bash
#SBATCH -J adna_merge -A pi_matteop -p campus -t 12:00:00 -c 4 --mem=16G -o /u/project/pellegrini/gkislik/dogs/ancient_wolves/logs/merge.%A_%a.log
# Merge one sample's run BAMs (line N of samples.txt), remove duplicates (single-end: same start + strand),
# index, and write mapped-read / coverage stats. Run BAMs are deleted once the sample BAM exists.
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; A=$D/ancient_wolves; cd $A
export PATH=$D/envs/adna/bin:$PATH
bs=$(sed -n "${SLURM_ARRAY_TASK_ID}p" samples.txt); mkdir -p bam stats
runs=$(awk -v b=$bs '$2==b {print "runbam/"$1".bam"}' adna_runs.tsv)
for r in $runs; do [ -s $r ] || { echo "missing $r"; exit 1; }; done
samtools merge -f -@ 4 -o $TMPDIR/m.bam $runs
samtools markdup -r -@ 4 -T $TMPDIR/md $TMPDIR/m.bam bam/$bs.bam.tmp 2> stats/$bs.markdup.txt
mv bam/$bs.bam.tmp bam/$bs.bam && samtools index bam/$bs.bam
n=$(samtools view -c bam/$bs.bam); bp=$(samtools view bam/$bs.bam | awk '{s+=length($10)} END{print s+0}')
echo -e "$bs\t$n\t$bp\t$(awk -v b=$bp 'BEGIN{printf "%.3f", b/2.33e9}')" > stats/$bs.cov.tsv
rm -f $runs
