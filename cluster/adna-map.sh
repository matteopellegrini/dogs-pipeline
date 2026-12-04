#!/bin/bash
#SBATCH -J adna_map -A pi_matteop -p campus -t 24:00:00 -c 8 --mem=16G -o /u/project/pellegrini/gkislik/dogs/ancient_wolves/logs/map.%A_%a.log
# Ancient wolves (Bergstrom 2022, ENA PRJEB42199), one task per sequencing run (line N of adna_runs.tsv).
# Reads are already adapter-trimmed and merged by the submitters (single-end, 30-284 bp).
# bwa aln with the paper's permissive settings (-l 16500 -n 0.01 -o 2), keep MAPQ >= 25 and length >= 30,
# coordinate-sort. Runs are capped at 150M reads (only Yana-1's runs are bigger), duplicates are removed
# after merging per sample (adna-merge.sh). Temp files stay on node-local $TMPDIR.
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; A=$D/ancient_wolves; cd $A
export PATH=$D/envs/adna/bin:/u/home/g/gkislik/project-pellegrini/sratoolkit.3.1.1-ubuntu64/bin:$PATH OPENBLAS_NUM_THREADS=1
NP=${SLURM_CPUS_PER_TASK:-8}; REF=$A/ref/canFam4_plusY.fa; MAXR=150000000
read -r run bs alias sp bases urls < <(sed -n "${SLURM_ARRAY_TASK_ID}p" adna_runs.tsv)
mkdir -p runbam done
[ -s done/$run ] && { echo "$run already done"; exit 0; }
L=$TMPDIR/$run; mkdir -p $L
fail() { echo "FAIL $run $bs: $*" | tee -a $A/logs/failures.txt; exit 1; }
# NCBI first (streamed, no temp files): on 2026-11-30 ENA's file server refused every connection from the compute
# nodes after 25 tasks started at once, while NCBI mirrors nearly all of these runs. ENA (plain http, retrying
# refused connections) is the fallback for runs NCBI does not carry.
keep30() { awk 'NR%4==2 {ok = length($0) >= 30} {b[NR%4]=$0} NR%4==0 && ok {print b[1]; print b[2]; print b[3]; print $0}'; }
src=NCBI
set +e; fastq-dump -Z -X $MAXR --skip-technical $run 2> $L/fqd.log | keep30 > $L/r.fq; rc=${PIPESTATUS[0]}; set -e
if [ "$rc" != 0 ] || [ ! -s $L/r.fq ]; then
  src=ENA; rm -f $L/r.fq
  for u in ${urls//;/ }; do
    curl -sS --retry 10 --retry-connrefused --retry-delay 60 -C - -o $L/$(basename $u) "http://$u" || fail "download $u (NCBI: $(tail -1 $L/fqd.log))"
  done
  cat $L/*.fastq.gz | gunzip -c | head -n $((MAXR * 4)) | keep30 > $L/r.fq || true
fi
echo "reads from $src"
[ -s $L/r.fq ] || fail "no reads"
nreads=$(( $(wc -l < $L/r.fq) / 4 ))
bwa aln -l 16500 -n 0.01 -o 2 -t $NP $REF $L/r.fq > $L/r.sai 2> $L/aln.log || fail "bwa aln"
bwa samse -r "@RG\tID:$run\tSM:$bs\tLB:$bs\tPL:ILLUMINA" $REF $L/r.sai $L/r.fq 2> $L/samse.log \
  | samtools view -@ 2 -b -q 25 -F 4 - | samtools sort -@ $NP -m 600M -T $L/s -o $L/r.bam - || fail "samse/sort"
mv $L/r.bam runbam/$run.bam
echo -e "$run\t$bs\t$alias\t$sp\t$nreads\t$(samtools view -c runbam/$run.bam)\t$src" > done/$run
rm -rf $L
