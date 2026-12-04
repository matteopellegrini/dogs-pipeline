#!/bin/bash
# Panel v3 step 7, one kit: catalogue-reference calls for a NEW kit (pipeline stage 13, before the coat stage).
# The cohort got the same thing from catref_kits.sh + catref_stage_prep.py (published 2026-12-03, tag cr1203).
#
#   catref_kit.sh SAMPLE BAM IMPUTED_BCF CATREF_DIR OUT_DIR
#
# CATREF_DIR (reference_panel/panel_v3/catref): sites.tsv (site_id chrom pos ref alt) and one frozen reference per
#   site, <site_id>.ref.vcf.gz: deeply sequenced dogs whose genotype at the site was read directly, phased with their
#   +-500 kb window (catref_build.sbatch; KB re-genotyped by kb_fix.sbatch).
# Per site the kit's stage-12 window genotypes (the site itself hidden, as in validation) are imputed against the
# reference with Beagle 5.5 (gp=true); the kit's own reads at the sites are counted separately (same mpileup settings
# as panel_v3_kit.sh), so stage 13 / catref_omia_apply.py can combine the two (catref_calls.posterior).
# Writes OUT_DIR/calls.tsv (catref_calls.py format: site_id chrom pos ref alt gp0 gp1 gp2) and OUT_DIR/reads.json
# ({site_id: [ref_reads, alt_reads]}). A site whose window has no kit genotypes is left out (the locus then falls back
# to the existing calls). Needs bcftools, bgzip, tabix and java on PATH, FASTA.
set -uo pipefail
SAMPLE="${1:?sample}"; BAM="${2:?bam}"; IMP="${3:?imputed bcf}"; C="${4:?catref dir}"; O="${5:?out dir}"
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
FASTA="${FASTA:-$ROOT/canFam4_plusY.fa}"
BEAGLE="${BEAGLE_JAR:-$ROOT/envs/lai/beagle.jar}"
export OPENBLAS_NUM_THREADS=1
[[ -s "$IMP" && -s "$C/sites.tsv" && -s "$BEAGLE" ]] || { echo "catref: imputed BCF, $C/sites.tsv or beagle.jar missing - skipped"; exit 1; }
mkdir -p "$O"
T=$(mktemp -d "${TMPDIR:-/tmp}/catref_kit.XXXXXX"); trap 'rm -rf "$T"' EXIT
echo "$SAMPLE" > "$T/name"
printf '#site_id\tchrom\tpos\tref\talt\tgp0\tgp1\tgp2\n' > "$T/calls.tsv"
n=0
while IFS=$'\t' read -r sid c p r a; do
  [[ -n "$sid" && "$sid" != \#* ]] || continue
  R="$C/$sid.ref.vcf.gz"; [[ -s "$R" ]] || { echo "catref: $sid no reference"; continue; }
  bcftools query -f '%CHROM\t%POS\n' "$R" > "$T/$sid.sites"
  read -r lo hi < <(awk 'NR==1{f=$2} {l=$2} END{print f, l}' "$T/$sid.sites")
  # the site itself is hidden (-e POS=P): Beagle would keep a target genotype there instead of imputing it
  bcftools view -r "$c:$lo-$hi" -T "$T/$sid.sites" -e "POS=$p" -m2 -M2 "$IMP" -Ou 2>/dev/null \
    | bcftools annotate -x INFO,^FORMAT/GT -Ou | bcftools +setGT -Ou -- -t a -n u 2>/dev/null \
    | bcftools reheader -s "$T/name" - 2>/dev/null | bcftools view -Oz -o "$T/$sid.tgt.vcf.gz"
  nt=$(bcftools view -H "$T/$sid.tgt.vcf.gz" 2>/dev/null | wc -l)
  (( nt >= 50 )) || { echo "catref: $sid only $nt window genotypes - skipped"; continue; }
  java -Xmx${BEAGLE_MEM:-4}g -Djava.io.tmpdir="$T" -jar "$BEAGLE" gt="$T/$sid.tgt.vcf.gz" ref="$R" out="$T/$sid.imp" \
    gp=true nthreads=${BEAGLE_THREADS:-2} > "$T/$sid.beagle.log" 2>&1 || { echo "catref: $sid Beagle failed"; tail -5 "$T/$sid.beagle.log"; continue; }
  gp=$(bcftools query -i "POS=$p" -f '[%GP]\n' "$T/$sid.imp.vcf.gz" | head -1)
  [[ "$gp" == *,*,* ]] || { echo "catref: $sid no GP at $c:$p"; continue; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$sid" "$c" "$p" "$r" "$a" "${gp//,/$'\t'}" >> "$T/calls.tsv"
  echo "catref: $sid $c:$p GP $gp ($nt window genotypes)"; n=$((n+1))
done < "$C/sites.tsv"

# The kit's reads at the sites: catalogue alleles forced, no BAQ, one gapped read enough (panel_v3_kit.sh settings)
awk -F'\t' -v OFS='\t' '!/^#/ && NF>=5 {print $2, $3, $4 "," $5}' "$C/sites.tsv" | sort -k1,1 -k2,2n | bgzip > "$T/alleles.tsv.gz"
tabix -s1 -b2 -e2 "$T/alleles.tsv.gz"
awk -F'\t' -v OFS='\t' '!/^#/ && NF>=5 {print $2, $3, $3}' "$C/sites.tsv" > "$T/regions.tsv"
bcftools mpileup -f "$FASTA" -R "$T/regions.tsv" -q 20 -Q 20 -B -m 1 -d 1000 -a FORMAT/AD -Ou "$BAM" 2>/dev/null \
  | bcftools call -m -A -C alleles -T "$T/alleles.tsv.gz" -Ou 2>/dev/null \
  | bcftools norm -f "$FASTA" -Ou 2>/dev/null \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$T/reads.tsv"
awk -F'\t' 'NR==FNR { if ($0 !~ /^#/) s[$2":"$3":"$4":"$5]=$1; next }
  { k=$1":"$2":"$3":"$4; if (!(k in s) || (s[k] in seen)) next; split($5, ad, ","); if (ad[1] == ".") next
    seen[s[k]]=1; out = out (out ? ", " : "") "\"" s[k] "\": [" ad[1]+0 ", " ad[2]+0 "]" }
  END { print "{" out "}" }' "$C/sites.tsv" "$T/reads.tsv" > "$T/reads.json"
mv "$T/calls.tsv" "$O/calls.tsv"; mv "$T/reads.json" "$O/reads.json"
echo "catref: $n site(s) imputed for $SAMPLE -> $O/calls.tsv; reads $(cat "$O/reads.json")"
(( n > 0 ))
