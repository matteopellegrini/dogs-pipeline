#!/bin/bash
# Run in AWS CloudShell (us-west-2): make the read-only IAM user Hoffman uses to pull Gene by Gene deliveries.
# Prints the key ONCE on the CloudShell screen; type it into `aws configure --profile prosperk9-reader` on Hoffman,
# then clear the screen.  Never paste it anywhere else.  Re-running does not make a second key.
set -euo pipefail
export AWS_PAGER=""
B=${1:-prosperk9-seq-uploads}; U=prosper-hoffman-reader
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cat > $T/rd.json <<J
{"Version":"2012-10-17","Statement":[
 {"Effect":"Allow","Action":["s3:ListBucket","s3:GetBucketLocation"],"Resource":"arn:aws:s3:::$B"},
 {"Effect":"Allow","Action":["s3:GetObject","s3:RestoreObject"],"Resource":"arn:aws:s3:::$B/*"}]}
J
aws iam get-user --user-name $U >/dev/null 2>&1 || aws iam create-user --user-name $U >/dev/null
aws iam put-user-policy --user-name $U --policy-name $U-s3 --policy-document file://$T/rd.json
if [ "$(aws iam list-access-keys --user-name $U --query 'length(AccessKeyMetadata)' --output text)" = 0 ]; then
  aws iam create-access-key --user-name $U --query 'AccessKey.[AccessKeyId,SecretAccessKey]' --output text |
    awk '{print "Access key ID:     " $1 "\nSecret access key: " $2}'
  echo "Type these into Hoffman now, then run: clear"
else
  echo "$U already has a key (not shown again). To replace it, delete it in IAM and re-run."
fi
