#!/bin/bash
#SBATCH -J gbg_pull -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=8G -t 24:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/gbg_pull.%j.log
# Pull Gene by Gene deliveries from s3://prosperk9-seq-uploads to the raw-data archive (raw FASTQ only lives in
# pellegrini_archive).  Uses the read-only AWS profile "prosperk9-reader" in ~/.aws (set up once by Matteo with
# `envs/awscli/bin/aws configure --profile prosperk9-reader`; the key is never stored in the repo).
#   sbatch gbg_pull.sbatch [PREFIX]      PREFIX = one delivery folder in the bucket (default: whole bucket)
# Sync is incremental (already-downloaded files are skipped).  Objects already in Deep Archive (> 30 days) cannot be
# downloaded until restored: they are listed in the log.  After the sync, every *.md5 / md5*.txt checksum file found
# is checked in its folder; results go to <dest>/_md5check_<date>.log.  Nothing in the bucket is changed or deleted.
set -uo pipefail
D=/u/project/pellegrini/gkislik/dogs
AWS="$D/envs/awscli/bin/aws --profile prosperk9-reader --region us-west-2"
B=prosperk9-seq-uploads; P=${1:-}
DEST=/u/project/pellegrini_archive/data/ProsperKits/gbg_deliveries/${P}
mkdir -p "$DEST"
echo "$(date) sync s3://$B/$P -> $DEST"
$AWS s3api list-objects-v2 --bucket $B --prefix "$P" \
  --query "Contents[?StorageClass=='DEEP_ARCHIVE' || StorageClass=='GLACIER'].Key" --output text |
  tr '\t' '\n' | grep -v '^None$' | sed 's/^/ARCHIVED (needs restore): /'
$AWS s3 sync "s3://$B/$P" "$DEST" --no-progress --only-show-errors; rc=$?
echo "sync exit $rc; files now: $(find "$DEST" -type f | wc -l), size: $(du -sh "$DEST" | cut -f1)"
log="$DEST/_md5check_$(date +%Y%m%d_%H%M).log"
find "$DEST" -type f \( -iname '*.md5' -o -iname 'md5*.txt' -o -iname '*md5sum*' \) | while read -r f; do
  ( cd "$(dirname "$f")" && md5sum -c "$(basename "$f")" ) >> "$log" 2>&1
done
[ -s "$log" ] && echo "md5: $(grep -c ': OK$' "$log") OK, $(grep -c -v ': OK$' "$log") not OK (see $log)" || echo "md5: no checksum file found"
echo GBG-PULL-DONE
exit $rc
