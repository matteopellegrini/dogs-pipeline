#!/bin/bash
# Switch prosperk9-seq-uploads to Gene by Gene's delivery method (their "Business API Services | Data Delivery"
# document, May 20 2026): GbG's AWS role GbGUploadToCustomerRole (account 609807360156) gets upload rights through
# the bucket policy, so no access key is needed.  Run in AWS CloudShell (us-west-2) as the account admin.
#   1. bucket policy = GbG's two statements + our TLS-only deny (kept; GbG uploads over HTTPS anyway)
#   2. lifecycle: every object (GbG may write anywhere in the bucket) -> Deep Archive after 30 days
#   3. --drop-key: delete the now-unneeded seqlab-uploader IAM user and its access key
set -euo pipefail
B=${1:-prosperk9-seq-uploads}
export AWS_PAGER=""
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
ROLE=arn:aws:iam::609807360156:role/GbGUploadToCustomerRole
cat > $T/policy.json <<EOF
{"Version":"2012-10-17","Statement":[
 {"Sid":"BucketPermissions","Effect":"Allow","Resource":["arn:aws:s3:::$B"],"Principal":{"AWS":["$ROLE"]},
  "Action":["s3:GetBucket*","s3:ListBucket*"]},
 {"Sid":"ObjectPermissions","Effect":"Allow","Resource":["arn:aws:s3:::$B/*"],"Principal":{"AWS":["$ROLE"]},
  "Action":["s3:AbortMultipartUpload","s3:ListMultipartUploadParts","s3:PutObject"]},
 {"Sid":"TLSOnly","Effect":"Deny","Principal":"*","Action":"s3:*","Resource":["arn:aws:s3:::$B","arn:aws:s3:::$B/*"],
  "Condition":{"Bool":{"aws:SecureTransport":"false"}}}]}
EOF
aws s3api put-bucket-policy --bucket "$B" --policy file://$T/policy.json
cat > $T/lifecycle.json <<'EOF'
{"Rules":[
 {"ID":"all-to-deep-archive","Status":"Enabled","Filter":{},"Transitions":[{"Days":30,"StorageClass":"DEEP_ARCHIVE"}]},
 {"ID":"old-versions","Status":"Enabled","Filter":{},"NoncurrentVersionExpiration":{"NoncurrentDays":30}},
 {"ID":"abort-multipart","Status":"Enabled","Filter":{},"AbortIncompleteMultipartUpload":{"DaysAfterInitiation":7}}]}
EOF
aws s3api put-bucket-lifecycle-configuration --bucket "$B" --lifecycle-configuration file://$T/lifecycle.json
echo "policy statements: $(aws s3api get-bucket-policy --bucket "$B" --query Policy --output text | grep -o '"Sid":"[A-Za-z]*"' | tr '\n' ' ')"
echo "lifecycle rules:   $(aws s3api get-bucket-lifecycle-configuration --bucket "$B" --query 'Rules[].ID' --output text)"
if [[ " $* " == *" --drop-key "* ]]; then
  U=seqlab-uploader
  if aws iam get-user --user-name $U >/dev/null 2>&1; then
    aws iam list-access-keys --user-name $U --query 'AccessKeyMetadata[].AccessKeyId' --output text |
      xargs -r -n1 aws iam delete-access-key --user-name $U --access-key-id
    aws iam delete-user-policy --user-name $U --policy-name $U-s3 2>/dev/null || true
    aws iam delete-user --user-name $U
    echo "IAM user $U and its key deleted"
  fi
  rm -f ~/.prosperk9/$U.credentials
fi
echo "Send GbG the bucket ARN: arn:aws:s3:::$B"
echo GBG-POLICY-DONE
