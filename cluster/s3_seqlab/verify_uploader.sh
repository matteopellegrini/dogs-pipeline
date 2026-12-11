#!/bin/bash
# Check the lab's upload-only key does what it should, using ~/.prosperk9/seqlab-uploader.credentials
# (read here, never printed).  Expect: upload + list + read-back under incoming/ OK; delete, upload outside
# incoming/ and plain-HTTP access DENIED.  Removes its test object afterwards with the admin profile.
set -uo pipefail
F=~/.prosperk9/seqlab-uploader.credentials
val () { awk -v k="$1" -F' = ' '$1==k{print $2}' "$F"; }
B=$(val bucket); R=$(val region)
export AWS_PAGER=""
up () { env -u AWS_PROFILE -u AWS_SESSION_TOKEN AWS_ACCESS_KEY_ID="$(val aws_access_key_id)" \
        AWS_SECRET_ACCESS_KEY="$(val aws_secret_access_key)" AWS_SHARED_CREDENTIALS_FILE=/dev/null aws --region "$R" "$@"; }
t=$(mktemp); echo "prosperk9 upload test $(date -u)" > "$t"
chk () { local want=$1; shift; if "$@" >/dev/null 2>&1; then got=ok; else got=denied; fi
         printf '%-8s %-8s %s\n' "$([ $got = $want ] && echo PASS || echo FAIL)" "$got" "$*"; }
sleep 10   # new IAM keys take a few seconds to become valid
chk ok     up s3 cp "$t" "s3://$B/incoming/_test/upload_test.txt"
chk ok     up s3 ls "s3://$B/incoming/_test/"
chk ok     up s3api head-object --bucket "$B" --key incoming/_test/upload_test.txt
chk denied up s3 rm "s3://$B/incoming/_test/upload_test.txt"
chk denied up s3 cp "$t" "s3://$B/outside_incoming.txt"
chk denied up s3 ls "s3://$B/" --recursive
chk denied up --endpoint-url "http://s3.$R.amazonaws.com" s3 ls "s3://$B/incoming/"
aws s3 rm --recursive "s3://$B/incoming/_test/" >/dev/null
for v in $(aws s3api list-object-versions --bucket "$B" --prefix incoming/_test/ \
           --query '[Versions,DeleteMarkers][].[VersionId]' --output text 2>/dev/null | grep -v None); do
  aws s3api delete-object --bucket "$B" --key incoming/_test/upload_test.txt --version-id "$v" >/dev/null 2>&1
done
rm -f "$t"; echo VERIFY-DONE
