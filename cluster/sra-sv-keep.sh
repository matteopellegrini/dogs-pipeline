#!/bin/bash
# CNV / transposon / gene-copy study, step 2: re-stream a public canid genome from SRA (same download, sampling and
# alignment as cluster/sra-panel-genotype.sh) and keep the evidence the panel genotypes threw away, then delete the BAM:
#   sra_sv/<BS>.depth1k.tsv.gz  read depth in 1 kb bins (chr1-38, X, Y): chrom start end, then for MAPQ>=0 and MAPQ>=20
#                               the summed per-base depth and the read count (samtools bedcov -c; duplicates excluded).
#                               Gene copy number (incl. duplicated genes such as AMY2B, which MAPQ>=30 panel depth
#                               cannot see), 100 kb CNVs and exon-vs-intron depth for retrocopies all come from this.
#   sra_sv/<BS>.inform.bam      the ~5% of reads that carry structural evidence: not properly paired, split ([SA] or
#                               supplementary), soft-clipped >= 30 bp (not adapter read-through), or MAPQ < 20 (both unmapped excluded).
#                               Enough to call transposon insertions and retrocopy insertion sites now or later.
#   sra_mtY/<BS>.bam            chrM + chrY reads, only when the genome has none yet (new Dog10K genomes).
# Rows: biosample group breed role depth_x bases runs (role ignored; every genome is capped at CAP_X, default 10x).
#   sbatch -J sra_sv -a 1-N%20 -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 8 --mem=64G -t 1-00:00:00 \
#          --export=ALL,FAST=1 cluster/sra-sv-keep.sh cnv_te/sv_genomes.tsv
# Needs cnv_te/bins_1kb.bed (cnv_te/make_bins.sh). Temp files stay on node-local $TMPDIR (Hoffman2 support, 2026-11-24).
#SBATCH -o logs/%x.%A.%a.log
#SBATCH --requeue
set -uo pipefail
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
row=$(grep -v '^#' "${1:?list}" | sed -n "${SLURM_ARRAY_TASK_ID:?}p"); [ -n "$row" ] || exit 0
# Tab is an IFS whitespace character, so read would merge an empty breed column and shift every later field
IFS=$'\x1f' read -r bs group breed role depth bases runs <<< "${row//$'\t'/$'\x1f'}"
export PATH=/u/home/g/gkislik/project-pellegrini/sratoolkit.3.1.1-ubuntu64/bin:$D/envs/genomics/bin:$PATH
NP=${SLURM_CPUS_PER_TASK:-8}; REF=canFam4_plusY.fa; OUT=work_sra_sv/$bs; BINS=cnv_te/bins_1kb.bed
CAP_X=${CAP_X:-10}; role=panel
mkdir -p sra_sv sra_mtY "$OUT"
DONE=sra_sv/$bs.done
[ -s "$DONE" ] && { echo "SRASV-SKIP $bs (done)"; exit 0; }
[ -s "$BINS" ] || { echo "SRASV-FAIL $bs (no $BINS)"; exit 1; }
LOCK=work_sra_sv/$bs.lock
if ! mkdir "$LOCK" 2>/dev/null; then
  if [ -n "$(find "$LOCK" -maxdepth 0 -mmin -30)" ]; then echo "SRASV-BUSY $bs"; exit 0; fi
  rm -rf "$LOCK"; mkdir "$LOCK" || { echo "SRASV-BUSY $bs"; exit 0; }
fi
touch "$LOCK/${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}.$SLURM_ARRAY_TASK_ID"
( while sleep 600; do touch "$LOCK"; done ) & HB=$!
# Sort spills, fasterq-dump scratch and per-chromosome calls go to node-local $TMPDIR: thousands of small temp
# files on the network filesystem degraded the whole cluster (Hoffman2 support, 2026-11-24).
LTMP=$(mktemp -d "${TMPDIR:-/tmp}/sra_${bs}.XXXXXX") || { echo "SRASV-FAIL $bs (no local tmp)"; exit 1; }
trap 'kill $HB 2>/dev/null; rm -rf "$LOCK" "$LTMP"' EXIT
# A failed task drops its downloads and partial BAMs (a failed task kept ~30 GB each; 163 of them filled 4.7 TB),
# keeping only a finished markdup.bam, which a rerun resumes from.
fail() { echo "SRASV-FAIL $bs $group: $1"; rm -rf "$OUT/sra" "$OUT/ena" "$OUT/tmp" "$OUT"/tmp_sort* "$OUT"/markdup.bam.tmp* "$LTMP"/*; exit 1; }
t0=$(date +%s); echo "[$(date +%T)] $bs $group ($breed) role=$role ${depth}x runs=$runs on $(hostname)"

# Fraction of read pairs to keep: CAP_X over the raw depth (bases / 2.48 Gb); test dogs keep everything.
keep=1
[ "$role" = panel ] && keep=$(awk -v b="$bases" -v c="$CAP_X" 'BEGIN{k=c*2.48e9/b; if(k>1)k=1; printf "%.5f", k}')

# ENA mirror for runs NCBI no longer serves ("failed to resolve accession"; 4 dogs of PRJEB16012, Nov 2026).
ena_report() { curl -sS --retry 5 --retry-connrefused --retry-delay 30 \
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$1&result=read_run&fields=$2&format=tsv" | awk -F'\t' 'NR==2{print $2}'; }
# Download the run's FASTQ from ENA to $OUT/ena (resumable), then print it in fastq-dump's interleaved format
# (@run.N/1, @run.N/2) so the pairing step below treats it like any SRA run.
ena_fastq() {
  local r=$1 urls f1 f2 f
  urls=$(ena_report "$r" fastq_ftp | tr ';' '\n'); [ -n "$urls" ] || return 1
  f1=$(grep "_1\.fastq\.gz$" <<< "$urls"); f2=$(grep "_2\.fastq\.gz$" <<< "$urls")
  mkdir -p "$OUT/ena"
  for f in ${f1:-$urls} $f2; do
    curl -sS --retry 10 --retry-connrefused --retry-delay 60 -C - -o "$OUT/ena/$(basename $f)" "http://$f" || return 1
    gzip -t "$OUT/ena/$(basename $f)" || return 1
  done
  if [ -n "$f1" ] && [ -n "$f2" ]; then
    paste <(gunzip -c "$OUT/ena/$(basename $f1)" | paste - - - -) <(gunzip -c "$OUT/ena/$(basename $f2)" | paste - - - -) \
      | awk -F'\t' -v r="$r" '{n++; print "@" r "." n "/1\n" $2 "\n+\n" $4 "\n@" r "." n "/2\n" $6 "\n+\n" $8}'
  else
    gunzip -c "$OUT/ena/$(basename $(head -1 <<< "$urls"))" | awk -v r="$r" 'NR%4==1{n++; print "@" r "." n "/1"; next} NR%4==3{print "+"; next} {print}'
  fi
  rm -rf "$OUT/ena"
}

# Paired runs only when the sample has any (a few PAIRED submissions store each mate as its own spot: align those
# single-end, as sra-full-genotype.sh does).
pe=0; use=()
for r in ${runs//,/ }; do
  p=$(fastq-dump -X 1000 --split-spot -Z "$r" 2>/dev/null | awk 'END{print (NR/4 > 1500) ? 1 : (NR ? 0 : "x")}')
  [ "$p" = x ] && p=$(ena_report "$r" library_layout | awk '{print ($1 == "PAIRED") ? 1 : 0}')
  [ "$p" = 1 ] && pe=1
  use+=("$r:$p")
done
sel=(); for x in "${use[@]}"; do [ "$pe" = 0 ] || [ "${x#*:}" = 1 ] && sel+=("${x%%:*}"); done
echo "[$(date +%T)] keep=$keep $([ "$pe" = 1 ] && echo paired || echo single-end) runs used: ${sel[*]}"

# FAST: spots needed for CAP_X (bases per spot from the first 2,000 spots), if those spots are spread over the genome
nspots=0
if [ "${FAST:-0}" = 1 ] && [ "$role" = panel ] && [ "$keep" != 1.00000 ]; then
  fastq-dump -X 2000 --split-spot -Z "${sel[0]}" 2>/dev/null > "$OUT/head.fq"
  bps=$(awk -v pe="$pe" 'NR%4==2{b+=length($0)} END{print (NR ? b/(NR/4/(pe?2:1)) : 0)}' "$OUT/head.fq")
  nchr=$(bwa-mem2 mem $([ "$pe" = 1 ] && echo -p) -t "$NP" "$REF" "$OUT/head.fq" 2>/dev/null \
         | samtools view -F 0x904 -q 20 - | cut -f3 | grep -E '^chr[0-9]+$' | sort -u | wc -l)
  rm -f "$OUT/head.fq"
  if [ "${nchr:-0}" -ge 20 ] && awk -v b="$bps" 'BEGIN{exit !(b>50)}'; then
    nspots=$(awk -v c="$CAP_X" -v b="$bps" 'BEGIN{printf "%d", c*2.48e9/b}')
    keep=1
  fi
  echo "[$(date +%T)] FAST: first spots on $nchr autosomes, $bps bases/spot -> $([ "$nspots" -gt 0 ] && echo "read first $nspots spots" || echo "sorted or unknown: full read")"
fi

if [ ! -s "$OUT/markdup.bam" ]; then
  rm -rf "$OUT"/tmp_sort* "$OUT"/markdup.bam.tmp* "$OUT"/sra "$OUT"/tmp
  mkdir -p "$LTMP/sort1" "$LTMP/sort2"
  left=$nspots
  for r in "${sel[@]}"; do
    if [ "$nspots" -gt 0 ]; then
      [ "$left" -gt 0 ] || break
      fastq-dump --split-spot -Z -X "$left" --defline-seq '@$ac.$si/$ri' --defline-qual '+' "$r" 2>>"$OUT/fqd.log" \
        | awk -v f="$OUT/n.$r" '{print} END{print NR/4 > f}' || { echo "fastq-dump $r failed" >&2; exit 4; }
      left=$(( left - $(awk -v pe="$pe" '{printf "%d", $1/(pe?2:1)}' "$OUT/n.$r") ))
      continue
    fi
    if ! prefetch --max-size 400G -O "$OUT/sra" "$r" >/dev/null 2>>"$OUT/prefetch.log"; then
      echo "[$(date +%T)] prefetch $r failed, trying the ENA mirror" >&2
      ena_fastq "$r" || { echo "ENA download of $r failed" >&2; exit 3; }
      continue
    fi
    # prefetch saves some runs as <run>.sralite (reduced-quality format), not <run>.sra: both tools failed with
    # "cannot be opened as database" when given the .sra path that did not exist (exit 3; Nov 2026).
    sf=""; for x in "$OUT/sra/$r/$r.sra" "$OUT/sra/$r/$r.sralite"; do [ -s "$x" ] && { sf=$x; break; }; done
    [ -n "$sf" ] || { echo "prefetch $r left no .sra/.sralite: $(ls "$OUT/sra/$r" 2>/dev/null | tr '\n' ' ')" >&2; exit 3; }
    # fasterq-dump refuses to start ("disk-limit exeeded!") when node-local $TMPDIR is smaller than its temp-file
    # estimate (218 dogs failed this way, Nov 2026). Then stream the local .sra with fastq-dump: slower, no temp files.
    if fasterq-dump --size-check only -t "$LTMP/fqd" "$sf" >/dev/null 2>>"$OUT/fqd.log"; then
      fasterq-dump --split-spot --stdout -e 2 -t "$LTMP/fqd" --seq-defline '@$ac.$si/$ri' --qual-defline '+' \
          "$sf" 2>>"$OUT/fqd.log" || { echo "fasterq-dump $r failed" >&2; exit 4; }
    else
      echo "[$(date +%T)] $r: node-local scratch too small for fasterq-dump ($(df -h --output=avail "$LTMP" | tail -1 | tr -d ' ') free), streaming with fastq-dump" >&2
      fastq-dump --split-spot -Z --defline-seq '@$ac.$si/$ri' --defline-qual '+' "$sf" 2>>"$OUT/fqd.log" \
        || { echo "fastq-dump (local) $r failed" >&2; exit 4; }
    fi
    rm -rf "$OUT/sra/$r" "$LTMP/fqd"
  done \
  | awk -v pe="$pe" -v keep="$keep" 'BEGIN{srand(11)}
         NR%4==1{k=$1; sub(/\/[12]$/,"",k)} {rec[NR%4]=$0}
         NR%4==0{r=rec[1]"\n"rec[2]"\n"rec[3]"\n"rec[0]
                 if(!pe){if(rand()<keep){print r; n++}}
                 else if(k==pk){if(rand()<keep){print pr; print r; n++}; pk=""} else {pr=r; pk=k}}
         END{print n+0 > "'"$OUT"'/pairs.txt"}' \
  | bwa-mem2 mem $([ "$pe" = 1 ] && echo -p) -t "$NP" -R "@RG\tID:SRA-$bs\tSM:SRA-$bs\tPL:ILLUMINA\tLB:WGS" "$REF" - 2>"$OUT/bwa.log" \
  | samtools sort -n -m 400M -@ "$NP" -T "$LTMP/sort1/s" \
  | samtools fixmate -m -@ "$NP" - - \
  | samtools sort -m 400M -@ "$NP" -T "$LTMP/sort2/s" \
  | samtools markdup -@ "$NP" --write-index - "$OUT/markdup.bam.tmp" \
  && [ "$(cat "$OUT/pairs.txt" 2>/dev/null || echo 0)" -gt 1000000 ] \
  && mv "$OUT/markdup.bam.tmp" "$OUT/markdup.bam" && mv "$OUT/markdup.bam.tmp.csi" "$OUT/markdup.bam.csi" \
  || { tail -n 3 "$OUT/prefetch.log" "$OUT/fqd.log" "$OUT/bwa.log" 2>/dev/null; fail "align (pairs=$(cat "$OUT/pairs.txt" 2>/dev/null))"; }
  rm -rf "$OUT/sra" "$LTMP"/sort1 "$LTMP"/sort2
  echo "[$(date +%T)] pairs: $(cat "$OUT/pairs.txt")  BAM: $(du -sh "$OUT/markdup.bam" | cut -f1)"
fi
mdp=$(samtools idxstats "$OUT/markdup.bam" | awk -v rl="$(samtools view "$OUT/markdup.bam" chr1:10000000-10100000 | head -2000 | awk '{s+=length($10)} END{print (NR?s/NR:100)}')" \
      '$1 ~ /^chr[0-9]+$/ {r+=$3; L+=$2} END{printf "%.2f", r*rl/L}')
echo "[$(date +%T)] mapped depth ~${mdp}x"
contigs=$(awk '$1 ~ /^chr([0-9]+|X|Y)$/ {print $1}' "$REF.fai")

# 1 kb depth, all reads and MAPQ >= 20, one chromosome per process (bins copied to node-local disk first)
cp "$BINS" "$LTMP/bins.bed"
echo "$contigs" | xargs -P "$NP" -I{} sh -c \
  "awk -v c={} '\$1==c' $LTMP/bins.bed > $LTMP/b.{}.bed; [ -s $LTMP/b.{}.bed ] || exit 0; \
   samtools bedcov -c -Q 0 $LTMP/b.{}.bed $OUT/markdup.bam > $LTMP/q0.{}.tsv && \
   samtools bedcov -c -Q 20 $LTMP/b.{}.bed $OUT/markdup.bam | cut -f4,5 > $LTMP/q20.{}.tsv && \
   paste $LTMP/q0.{}.tsv $LTMP/q20.{}.tsv > $LTMP/d.{}.tsv" || fail depth
for c in $contigs; do [ -s "$LTMP/d.$c.tsv" ] && cat "$LTMP/d.$c.tsv"; done | gzip > "sra_sv/$bs.depth1k.tsv.gz.tmp" \
  && [ "$(gunzip -c "sra_sv/$bs.depth1k.tsv.gz.tmp" | wc -l)" -eq "$(wc -l < "$LTMP/bins.bed")" ] \
  && mv "sra_sv/$bs.depth1k.tsv.gz.tmp" "sra_sv/$bs.depth1k.tsv.gz" || fail "depth concat"

# Structural-evidence reads
# filter v2 (2026-12-06): a soft clip counts only if >= 30 bp and, in a pair, the fragment is longer than the read
# (shorter = adapter read-through); 10-29 bp clips in normal pairs were mostly low-quality read ends.
E='!(flag.unmap && flag.munmap) && ((flag.paired && !flag.proper_pair) || flag.supplementary || [SA] || mapq < 20 || (cigar =~ "([3-9][0-9]|[0-9]{3,})S" && (!flag.paired || tlen > length(seq) || -tlen > length(seq))))'
samtools view -@ "$NP" -b -F 0x500 -e "$E" -o "sra_sv/$bs.inform.bam.tmp" "$OUT/markdup.bam" \
  && samtools index -c "sra_sv/$bs.inform.bam.tmp" "sra_sv/$bs.inform.bam.csi" && mv "sra_sv/$bs.inform.bam.tmp" "sra_sv/$bs.inform.bam" \
  || fail inform
ninf=$(samtools idxstats "sra_sv/$bs.inform.bam" | awk '{s+=$3+$4} END{print s}')
ntot=$(samtools idxstats "$OUT/markdup.bam" | awk '{s+=$3+$4} END{print s}')

if [ ! -s "sra_mtY/$bs.bam" ]; then
  samtools view -@ "$NP" -b -F 0x904 -o "sra_mtY/$bs.bam.tmp" "$OUT/markdup.bam" chrM chrY \
    && samtools index "sra_mtY/$bs.bam.tmp" "sra_mtY/$bs.bam.bai" && mv "sra_mtY/$bs.bam.tmp" "sra_mtY/$bs.bam" || fail mtY
fi
echo -e "$bs\t$group\t$breed\tsv\traw=${depth}x\tmapped=${mdp}x\treads=$ntot\tinform=$ninf\tinform_bam=$(du -h "sra_sv/$bs.inform.bam" | cut -f1)\tmin=$(( ($(date +%s)-t0)/60 ))\tfilter=v2" > "$DONE"
rm -rf "$OUT"
echo "SRASV-DONE $(cat "$DONE")"
