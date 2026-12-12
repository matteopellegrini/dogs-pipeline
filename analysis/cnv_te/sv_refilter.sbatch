#!/bin/bash
#SBATCH -J sv_refilter -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=8G -t 12:00:00
#SBATCH -o logs/%x.%A_%a.log
# Re-filter step-2 BAMs made with the v1 read filter (.done line without filter=v2) to the v2 filter of
# cluster/sra-sv-keep.sh. v2 is a strict subset of v1, so nothing is lost by filtering the kept reads again.
# Writes sra_sv/<BS>.refilt (reads before/after, new size); skips genomes that already have one. Safe to rerun.
# One run does ~4 genomes an hour, so split it as an array: task i of N takes every N-th genome, e.g.
#   sbatch -a 1-16 analysis/cnv_te/sv_refilter.sbatch   (the 2026-12-06 single run timed out after 58 of 408)
set -uo pipefail
cd /u/project/pellegrini/gkislik/dogs
S=envs/genomics/bin/samtools
E='!(flag.unmap && flag.munmap) && ((flag.paired && !flag.proper_pair) || flag.supplementary || [SA] || mapq < 20 || (cigar =~ "([3-9][0-9]|[0-9]{3,})S" && (!flag.paired || tlen > length(seq) || -tlen > length(seq))))'
I=${SLURM_ARRAY_TASK_ID:-1}; N=${SLURM_ARRAY_TASK_COUNT:-1}; k=0
for d in sra_sv/*.done; do
  k=$((k+1)); [ $(( (k-1) % N + 1 )) -eq "$I" ] || continue
  bs=$(basename "$d" .done); b=sra_sv/$bs.inform.bam
  grep -q 'filter=v2' "$d" && continue; [ -s "sra_sv/$bs.refilt" ] && continue; [ -s "$b" ] || continue
  before=$($S idxstats "$b" | awk '{s+=$3+$4} END{print s}')
  $S view -@ 4 -b -e "$E" -o "$b.v2tmp" "$b" && $S index -c "$b.v2tmp" "$b.v2tmp.csi" || { echo "REFILT-FAIL $bs"; rm -f "$b.v2tmp" "$b.v2tmp.csi"; continue; }
  after=$($S idxstats "$b.v2tmp" | awk '{s+=$3+$4} END{print s}')
  mv "$b.v2tmp.csi" "$b.csi" && mv "$b.v2tmp" "$b"
  echo -e "$bs\tbefore=$before\tafter=$after\tinform_bam=$(du -h "$b" | cut -f1)\tfilter=v2" | tee "sra_sv/$bs.refilt"
done
echo REFILT-DONE
