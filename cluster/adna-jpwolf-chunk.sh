#!/bin/bash
#SBATCH -J jpwc -A pi_matteop -p campus --qos=campus24 -t 24:00:00 -c 8 --mem=16G
#SBATCH -o /u/project/pellegrini/gkislik/dogs/cnv_te/jpwolf/logs/chunk.%x.%A_%a.log
# Chunked version of cluster/adna-jpwolf.sh. With the ancient-DNA settings (bwa aln -l 16500 -n 0.01 -o 2) a
# 150M-read museum genome maps at ~1.2M reads/h on 16 cores, i.e. ~125 h, past the 72 h limit. So:
#   prep  (array 1-13, one per line of runs.tsv): get the reads exactly as before (reuse fq/<id>.fq.gz if present),
#         take a uniform subsample of at most MAXREADS reads (every-k, so merged and unmerged reads keep their
#         proportions) and deal it round-robin into NCHUNK files fq/chunks/<id>.cNN.fq.gz; then delete the full fq.
#   map   (array 1-13*NCHUNK; task t = sample (t-1)/NCHUNK+1, chunk (t-1)%NCHUNK): bwa aln + samse, MAPQ >= 25,
#         sort -> bam/chunks/<id>.cNN.bam
#   merge (array 1-13): needs every chunk BAM; merge, remove duplicates (same start + strand), then the panel-site
#         depth in 100 kb bins exactly as adna-jpwolf.sh step 3 -> bins/bins.<id>.tsv.gz
# Submit:
#   P=$(sbatch --parsable -J jpwc_prep -a 1-13 cluster/adna-jpwolf-chunk.sh prep)
#   M=$(sbatch --parsable -J jpwc_map -a 1-130 -d afterany:$P cluster/adna-jpwolf-chunk.sh map)
#   sbatch -J jpwc_merge -a 1-13 -d afterany:$M cluster/adna-jpwolf-chunk.sh merge
set -euo pipefail
MODE=${1:?prep|map|merge}
D=/u/project/pellegrini/gkislik/dogs; J=$D/cnv_te/jpwolf; cd $J
export PATH=$D/envs/adna/bin:$D/envs/genomics/bin:/u/home/g/gkislik/project-pellegrini/sratoolkit.3.1.1-ubuntu64/bin:$PATH
export OPENBLAS_NUM_THREADS=1
NP=${SLURM_CPUS_PER_TASK:-8}; REF=$D/canFam4_plusY.fa; SITES=$D/ref_panel_v2/sites
ALNREF=$D/ancient_wolves/ref/canFam4_plusY.fa   # classic bwa index, same FASTA
NCHUNK=10; MAXREADS=50000000
T=${SLURM_ARRAY_TASK_ID:?}
if [ $MODE = map ]; then S=$(( (T-1)/NCHUNK + 1 )); C=$(printf %02d $(( (T-1)%NCHUNK ))); else S=$T; fi
read -r id run layout maxs note < <(sed -n "${S}p" runs.tsv)
mkdir -p bam/chunks bins stats logs fq/chunks
L=$TMPDIR/jpc_${MODE}_${id}_$T; mkdir -p $L; trap 'rm -rf $L' EXIT
fail() { echo "FAIL $MODE $id $run ${C:-}: $*" | tee -a $J/logs/failures.txt; exit 1; }
echo "$MODE $id $run ${C:+chunk $C }($note) on $(hostname) $(date)"
[ -s bins/bins.$id.tsv.gz ] && { echo "$id already done"; exit 0; }

if [ $MODE = prep ]; then
  [ -s fq/chunks/$id.done ] && { echo "chunks exist"; exit 0; }
  if [ -s fq/$id.fq.gz ]; then echo "reusing fq/$id.fq.gz"
  elif [ "$layout" = PAIRED ]; then
    fastq-dump --split-spot -Z -X $maxs --skip-technical $run 2> $L/fqd.log \
      | fastp --stdin --interleaved_in --merge --merged_out $L/m.fq.gz --out1 $L/u1.fq.gz --out2 /dev/null \
          --detect_adapter_for_pe -l 30 -w 8 -z 1 -j stats/$id.fastp.json -h /dev/null 2> $L/fastp.log \
      || fail "fastq-dump/fastp: $(tail -2 $L/fqd.log $L/fastp.log | tr '\n' ' ')"
    cat $L/m.fq.gz $L/u1.fq.gz > fq/$id.fq.gz.tmp && mv fq/$id.fq.gz.tmp fq/$id.fq.gz; rm -f $L/m.fq.gz $L/u1.fq.gz
  else
    fastq-dump -Z -X $maxs --skip-technical $run 2> $L/fqd.log \
      | fastp --stdin -o $L/r.fq.gz -l 30 -w 8 -z 1 -j stats/$id.fastp.json -h /dev/null 2> $L/fastp.log \
      || fail "fastq-dump/fastp: $(tail -2 $L/fqd.log $L/fastp.log | tr '\n' ' ')"
    cp $L/r.fq.gz fq/$id.fq.gz.tmp && mv fq/$id.fq.gz.tmp fq/$id.fq.gz; rm -f $L/r.fq.gz
  fi
  [ -s fq/$id.fq.gz ] || fail "no reads"
  N=$(( $(zcat fq/$id.fq.gz | wc -l) / 4 ))
  echo "reads: $N; keeping up to $MAXREADS in $NCHUNK chunks $(date)"
  # keep read i (0-based) when floor((i+1)p) > floor(ip): exactly round(N*p) reads, evenly spread
  zcat fq/$id.fq.gz | awk -v N=$N -v M=$MAXREADS -v K=$NCHUNK -v pre="$L/$id" '
    BEGIN { p = (N > M) ? M / N : 1 }
    { r = int((NR-1)/4); if ((NR-1)%4 == 0) keep = (int((r+1)*p) > int(r*p)); if (keep) { if ((NR-1)%4 == 0) j++; c = (j-1) % K;
        print | sprintf("gzip -1 > %s.c%02d.fq.gz", pre, c) } }
    END { printf "kept %d reads\n", j > "/dev/stderr" }' || fail subsample
  for f in $L/$id.c*.fq.gz; do mv $f fq/chunks/; done
  [ $(ls fq/chunks/$id.c*.fq.gz | wc -l) -eq $NCHUNK ] || fail "chunk count"
  echo "$N" > fq/chunks/$id.done && rm -f fq/$id.fq.gz
  echo "PREP-DONE $id $(date)"

elif [ $MODE = map ]; then
  q=fq/chunks/$id.c$C.fq.gz; o=bam/chunks/$id.c$C.bam
  [ -s $o ] && { echo "$o exists"; exit 0; }
  [ -s $q ] || fail "no chunk $q (prep failed?)"
  bwa aln -l 16500 -n 0.01 -o 2 -t $NP $ALNREF $q > $L/r.sai 2> $L/aln.log || fail "bwa aln: $(tail -2 $L/aln.log | tr '\n' ' ')"
  bwa samse -r "@RG\tID:$run\tSM:$id\tLB:$id\tPL:ILLUMINA" $ALNREF $L/r.sai $q 2> $L/samse.log \
    | samtools view -@ 2 -b -q 25 -F 4 - | samtools sort -@ $NP -m 1G -T $L/s -o $L/s.bam - || fail "samse/sort"
  mv $L/s.bam $o.tmp && mv $o.tmp $o
  echo "MAP-DONE $id c$C $(samtools view -c $o) reads MAPQ>=25 $(date)"

elif [ $MODE = merge ]; then
  if [ ! -s bam/$id.bam ]; then
    n=$(ls bam/chunks/$id.c*.bam 2>/dev/null | wc -l)
    [ $n -eq $NCHUNK ] || fail "only $n of $NCHUNK chunk BAMs"
    samtools merge -@ $NP -o $L/m.bam bam/chunks/$id.c*.bam || fail merge
    samtools markdup -r -@ $NP -T $L/md $L/m.bam $L/d.bam 2> stats/$id.markdup.txt || fail markdup
    mv $L/d.bam bam/$id.bam && samtools index bam/$id.bam
    echo "mapped: $(samtools view -c bam/$id.bam) reads after dedup"
  fi
  for c in $(seq 1 38); do echo chr$c; done | xargs -P $NP -I{} sh -c \
    "bcftools mpileup -f $REF -r {} -T $SITES/{}.tsv.gz -q 30 -Q 20 -a DP -Ou $J/bam/$id.bam 2>/dev/null \
       | bcftools query -f '%CHROM\t%POS\t%INFO/DP\n' > $L/dp.{}.tsv" || fail mpileup
  cat $L/dp.chr*.tsv | awk -F'\t' '{k=$1"\t"int($2/100000); if($3>0)c[k]++; s[k]+=$3} END{for(k in s) print k"\t"c[k]+0"\t"s[k]}' > $L/dp.bins
  awk -F'\t' -v id=$id 'NR==FNR {c[$1"\t"$2]=$3; s[$1"\t"$2]=$4; next} {k=$1"\t"$2; printf "%s\t%s\t%s\t%d\t%d\t%d\n", id, $1, $2, $3, c[k]+0, s[k]+0}' \
    $L/dp.bins site_counts.tsv | gzip -c > bins/bins.$id.tsv.gz.tmp && mv bins/bins.$id.tsv.gz.tmp bins/bins.$id.tsv.gz
  echo -e "$id\t$run\t$(samtools view -c bam/$id.bam)\t$(awk '{n+=$4; s+=$6} END{printf "%.2f", s/n}' <(zcat bins/bins.$id.tsv.gz))" > stats/$id.depth.tsv
  rm -f bam/chunks/$id.c*.bam fq/chunks/$id.c*.fq.gz
  echo "JPWOLF-DONE $id $(cat stats/$id.depth.tsv) $(date)"
fi
