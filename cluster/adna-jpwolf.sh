#!/bin/bash
#SBATCH -J jpwolf -A pi_matteop -p campus --qos=campus24 -t 24:00:00 -c 16 --mem=32G
#SBATCH -o /u/project/pellegrini/gkislik/dogs/cnv_te/jpwolf/logs/map.%A_%a.log
# Japanese / museum wolves re-mapped with ancient-DNA settings for the CNV study (step-1 depth failed QC with the
# modern bwa-mem2 pipeline: noisy depth and pile-ups at a few regions). One task per line of
# cnv_te/jpwolf/runs.tsv: out_id  run  layout(PAIRED|SINGLE)  max_spots  note.
#   sbatch -a 1-N cluster/adna-jpwolf.sh
# 1. Stream the run from NCBI (capped at max_spots), adapter-trim with fastp; paired reads are merged when they
#    overlap (short museum inserts), unmerged pairs keep read 1 only, so every genome gives single-end reads; >= 30 bp.
# 2. bwa aln -l 16500 -n 0.01 -o 2 (Bergstrom 2022 settings, as cluster/adna-map.sh), MAPQ >= 25, sort, remove
#    duplicates (same start + strand).
# 3. Depth at every panel v2 site exactly as step 1 (bcftools mpileup -q 30 -Q 20, FORMAT/DP), summed in 100 kb
#    bins -> bins/bins.<out_id>.tsv.gz with the same columns as analysis/cnv_te/cnv_bins.sbatch
#    (biosample chrom bin n_sites n_covered sum_dp; n_sites = panel sites in the bin, so uncovered sites count 0).
# Modern dogs from the same study go through the identical pipeline as the control for pipeline effects.
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; J=$D/cnv_te/jpwolf; cd $J
export PATH=$D/envs/adna/bin:$D/envs/genomics/bin:/u/home/g/gkislik/project-pellegrini/sratoolkit.3.1.1-ubuntu64/bin:$PATH
export OPENBLAS_NUM_THREADS=1
NP=${SLURM_CPUS_PER_TASK:-16}; REF=$D/canFam4_plusY.fa; SITES=$D/ref_panel_v2/sites
# bwa aln needs the classic bwa index (REF has only the bwa-mem2 one); same FASTA via symlink, identical .fai
ALNREF=$D/ancient_wolves/ref/canFam4_plusY.fa
read -r id run layout maxs note < <(sed -n "${SLURM_ARRAY_TASK_ID}p" runs.tsv)
mkdir -p bam bins stats logs fq
[ -s bins/bins.$id.tsv.gz ] && { echo "$id already done"; exit 0; }
L=$TMPDIR/jp_$id; mkdir -p $L
fail() { echo "FAIL $id $run: $*" | tee -a $J/logs/failures.txt; exit 1; }
echo "$id $run $layout cap $maxs ($note) on $(hostname) $(date)"

# --- panel site counts per 100 kb bin (once; atomic)
if [ ! -s site_counts.tsv ]; then
  for c in $(seq 1 38); do zcat $SITES/chr$c.tsv.gz | awk -F'\t' '{n[$1"\t"int($2/100000)]++} END{for(k in n) print k"\t"n[k]}'; done \
    > $L/sc.tsv && mv $L/sc.tsv site_counts.tsv.tmp.$id && mv site_counts.tsv.tmp.$id site_counts.tsv
fi

# --- 1. reads
if [ ! -s bam/$id.bam ]; then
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
  echo "reads ready $(date)"
  # --- 2. map
  bwa aln -l 16500 -n 0.01 -o 2 -t $NP $ALNREF fq/$id.fq.gz > $L/r.sai 2> $L/aln.log || fail "bwa aln: $(tail -2 $L/aln.log | tr '\n' ' ')"
  bwa samse -r "@RG\tID:$run\tSM:$id\tLB:$id\tPL:ILLUMINA" $ALNREF $L/r.sai fq/$id.fq.gz 2> $L/samse.log \
    | samtools view -@ 2 -b -q 25 -F 4 - | samtools sort -@ $NP -m 1G -T $L/s -o $L/s.bam - || fail "samse/sort"
  samtools markdup -r -@ $NP -T $L/md $L/s.bam $L/d.bam 2> stats/$id.markdup.txt || fail markdup
  mv $L/d.bam bam/$id.bam && samtools index bam/$id.bam
  rm -f $L/r.sai $L/s.bam fq/$id.fq.gz
  echo "mapped $(date): $(samtools view -c bam/$id.bam) reads after dedup"
fi

# --- 3. panel-site depth in 100 kb bins
for c in $(seq 1 38); do echo chr$c; done | xargs -P $NP -I{} sh -c \
  "bcftools mpileup -f $REF -r {} -T $SITES/{}.tsv.gz -q 30 -Q 20 -a DP -Ou $J/bam/$id.bam 2>/dev/null \
     | bcftools query -f '%CHROM\t%POS\t%INFO/DP\n' > $L/dp.{}.tsv" || fail mpileup
cat $L/dp.chr*.tsv | awk -F'\t' '{k=$1"\t"int($2/100000); if($3>0)c[k]++; s[k]+=$3} END{for(k in s) print k"\t"c[k]+0"\t"s[k]}' > $L/dp.bins
awk -F'\t' -v id=$id 'NR==FNR {c[$1"\t"$2]=$3; s[$1"\t"$2]=$4; next} {k=$1"\t"$2; printf "%s\t%s\t%s\t%d\t%d\t%d\n", id, $1, $2, $3, c[k]+0, s[k]+0}' \
  $L/dp.bins site_counts.tsv | gzip -c > bins/bins.$id.tsv.gz.tmp && mv bins/bins.$id.tsv.gz.tmp bins/bins.$id.tsv.gz
echo -e "$id\t$run\t$(samtools view -c bam/$id.bam)\t$(awk '{n+=$4; s+=$6} END{printf "%.2f", s/n}' <(zcat bins/bins.$id.tsv.gz))" > stats/$id.depth.tsv
rm -rf $L
echo "JPWOLF-DONE $id $(cat stats/$id.depth.tsv) $(date)"
