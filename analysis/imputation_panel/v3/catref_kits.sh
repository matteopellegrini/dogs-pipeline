#!/bin/bash
# Panel v3 step 6B: impute one catalogue site into many kits (copy of analysis/omia/indel_window_target_impute.sh with
# Beagle 5.5). Targets = each kit's LIVE stage-12 GLIMPSE window genotypes: the imp2 re-imputation
# (pellegrini_archive/data/dogs_imputed_v2/<kit>.bcf, promoted 2026-11-13). The old <work_dir>/glimpse2/<kit>_imputed_dog10k.bcf
# skipped 169 failed chunks (about 60 holes of ~3 Mb per dog) and is used only for a kit with no imp2 file.
# Usage: catref_kits.sh REF_BCF CHROM POS LIST OUT_TSV     LIST: kit <tab> work_dir. OUT_TSV: kit GT DS GP
set -euo pipefail
R=$1; C=$2; P=$3; LIST=$4; OUT=$5
ROOT=/u/project/pellegrini/gkislik/dogs
IMP2=/u/project/pellegrini_archive/data/dogs_imputed_v2
export PATH="$ROOT/envs/genomics/bin:$PATH" OPENBLAS_NUM_THREADS=1
MEM=$(( ${SLURM_MEM_PER_NODE:-24576} / 1024 - 4 ))
T=$(mktemp -d "$(dirname "$OUT")/.tgt.XXXX")
read -r lo hi < <(bcftools query -f '%POS\n' "$R" | awk 'NR==1{f=$1} {l=$1} END{print f, l}')
bcftools query -f '%CHROM\t%POS\n' "$R" > "$T/sites.tsv"
n=0
while IFS=$'\t' read -r kit w; do
  f="$IMP2/$kit.bcf"
  [ -s "$f" ] || f="$w/glimpse2/${kit}_imputed_dog10k.bcf"
  [ -s "$f" ] || f=$(ls "$w"/glimpse2/*_imputed_dog10k.bcf 2>/dev/null | head -1 || true)
  [ -s "$f" ] || continue
  echo "$kit" > "$T/name"
  bcftools view -r "$C:$lo-$hi" -T "$T/sites.tsv" -e "POS=$P" -m2 -M2 "$f" -Ou 2>/dev/null | bcftools annotate -x INFO,^FORMAT/GT -Ou \
    | bcftools +setGT -Ou -- -t a -n u | bcftools reheader -s "$T/name" - -o "$T/k$n.bcf" 2>/dev/null && bcftools index -f "$T/k$n.bcf" && n=$((n+1))
done < "$LIST"   # the site itself is hidden (-e POS=P): some kits' imp2 BCFs already carry it, and Beagle keeps a target genotype instead of imputing
ls "$T"/k*.bcf | split -l 400 - "$T/batch."
for b in "$T"/batch.??; do bcftools merge -m none -l "$b" -Ob -o "$b.bcf" && bcftools index -f "$b.bcf"; done
ls "$T"/batch.??.bcf > "$T/batches"
bcftools merge -m none -l "$T/batches" -Oz -o "$T/target.vcf.gz"
bcftools view -Oz -o "$T/ref.vcf.gz" "$R"   # Beagle reads VCF, not BCF
java -Xmx${MEM}g -Djava.io.tmpdir="$T" -jar "$ROOT/envs/lai/beagle.jar" gt="$T/target.vcf.gz" ref="$T/ref.vcf.gz" out="$T/imp" gp=true \
  nthreads=${BEAGLE_THREADS:-4} > "$T/beagle.log" 2>&1 || { tail -20 "$T/beagle.log"; exit 1; }
bcftools query -i "POS=$P" -f '[%SAMPLE\t%GT\t%DS\t%GP\n]' "$T/imp.vcf.gz" > "$OUT"
echo "$n kits imputed at $C:$P -> $OUT ($(awk '$3>=0.5' "$OUT" | wc -l) with dosage >= 0.5)"
rm -rf "$T"
