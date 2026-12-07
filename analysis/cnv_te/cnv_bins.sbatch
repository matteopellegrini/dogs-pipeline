#!/bin/bash
# Step 1 of the CNV / transposon / gene-copy study: 100 kb read-depth bins for every streamed SRA genome, from the
# depth already stored at the ~29.2 M panel v2 sites (sra_panel/<BS>.panel_sites.bcf, FORMAT/DP = reads with
# MAPQ >= 30 and base quality >= 20, so duplicated sequence is invisible here: that is step 2's job).
#   sbatch -a 1-N%20 analysis/cnv_te/cnv_bins.sbatch <list of BCF paths> <out dir> [per-task genomes, default 100]
# Writes <out>/bins.<task>.tsv.gz: biosample chrom bin(100 kb index) n_sites n_covered sum_dp. Missing DP counts as 0
# (every BCF holds all panel sites, so a site with no reads is a real zero, as in a deletion).
#SBATCH -J cnv_bins -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=4G -t 12:00:00
#SBATCH -o logs/%x.%A.%a.log
set -uo pipefail
D="${SLURM_SUBMIT_DIR:?run via sbatch from the repo root}"; cd "$D"
LIST=${1:?list}; OUT=${2:?out}; PER=${3:-100}
export PATH=$D/envs/genomics/bin:$PATH
mkdir -p "$OUT"
T=${SLURM_ARRAY_TASK_ID:?}
first=$(( (T - 1) * PER + 1 )); last=$(( T * PER ))
LT=$(mktemp -d "${TMPDIR:-/tmp}/cnvb.XXXXXX"); trap 'rm -rf "$LT"' EXIT
n=0
sed -n "${first},${last}p" "$LIST" | while read -r bcf; do
  [ -s "$bcf" ] || { echo "missing $bcf"; continue; }
  bs=$(basename "$bcf" .panel_sites.bcf)
  bcftools query -f '%CHROM\t%POS\t[%DP]\n' "$bcf" 2>/dev/null \
    | awk -v bs="$bs" -F'\t' '$1 ~ /^chr[0-9]+$/ {b=int($2/100000); k=$1"\t"b; n[k]++; d=($3=="."?0:$3); if(d>0)c[k]++; s[k]+=d}
        END{for(k in n) printf "%s\t%s\t%d\t%d\t%d\n", bs, k, n[k], c[k]+0, s[k]}' >> "$LT/out.tsv" \
    || echo "query failed $bcf"
done
gzip -c "$LT/out.tsv" > "$OUT/bins.$T.tsv.gz.tmp" && mv "$OUT/bins.$T.tsv.gz.tmp" "$OUT/bins.$T.tsv.gz"
echo "CNVBINS-DONE task $T genomes $(gunzip -c "$OUT/bins.$T.tsv.gz" | cut -f1 | sort -u | wc -l)"
