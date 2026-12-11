#!/bin/bash
# Create and configure the S3 bucket the sequencing lab uploads raw data to.
# !! DO NOT RE-RUN on prosperk9-seq-uploads: it would replace the Gene by Gene bucket policy and lifecycle
# !! (apply_gbg_policy.sh). For the Hoffman read-only key use reader_key.sh.
#
#   setup_bucket.sh BUCKET [REGION]            bucket + upload-only IAM user + its access key
#   setup_bucket.sh BUCKET [REGION] --reader   also a read-only IAM user for pulling to Hoffman
#
# Needs the AWS CLI signed in as an account admin (aws configure / aws sso login, done by Matteo).
# Safe to re-run: existing bucket / users / policies are updated, not duplicated; a new access key is made only
# if the user has none.  Secret keys are NEVER printed: they go to ~/.prosperk9/<user>.credentials (mode 600).
#
# Bucket: private (all public access blocked), bucket-owner-enforced ownership, SSE-S3 encryption, versioning,
# TLS-only policy.  Lifecycle: incoming/ -> Glacier Deep Archive after 30 days; old versions expire after 30 days;
# unfinished multipart uploads aborted after 7 days.
# Lab user (seqlab-uploader): upload/list/verify under incoming/ only; cannot delete or read anything else.
set -euo pipefail
B=${1:?bucket name}; R=${2:-us-west-2}; READER=0; [[ " $* " == *" --reader "* ]] && READER=1
[[ ${2:-} == --reader ]] && R=us-west-2
export AWS_PAGER=""
ACCT=$(aws sts get-caller-identity --query Account --output text)
echo "account $ACCT  bucket $B  region $R"
CRED=~/.prosperk9; mkdir -p $CRED; chmod 700 $CRED
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT

# --- bucket ---------------------------------------------------------------------------------------------
if aws s3api head-bucket --bucket "$B" 2>/dev/null; then
  echo "bucket exists"
else
  if [ "$R" = us-east-1 ]; then aws s3api create-bucket --bucket "$B" --region "$R" >/dev/null
  else aws s3api create-bucket --bucket "$B" --region "$R" --create-bucket-configuration LocationConstraint="$R" >/dev/null; fi
  echo "bucket created"
fi
aws s3api put-public-access-block --bucket "$B" --public-access-block-configuration \
  BlockPublicAcls=true,IgnorePublicAcls=true,BlockPublicPolicy=true,RestrictPublicBuckets=true
aws s3api put-bucket-ownership-controls --bucket "$B" --ownership-controls 'Rules=[{ObjectOwnership=BucketOwnerEnforced}]'
aws s3api put-bucket-encryption --bucket "$B" --server-side-encryption-configuration \
  '{"Rules":[{"ApplyServerSideEncryptionByDefault":{"SSEAlgorithm":"AES256"},"BucketKeyEnabled":true}]}'
aws s3api put-bucket-versioning --bucket "$B" --versioning-configuration Status=Enabled
cat > $T/policy.json <<EOF
{"Version":"2012-10-17","Statement":[{"Sid":"TLSOnly","Effect":"Deny","Principal":"*","Action":"s3:*",
 "Resource":["arn:aws:s3:::$B","arn:aws:s3:::$B/*"],"Condition":{"Bool":{"aws:SecureTransport":"false"}}}]}
EOF
aws s3api put-bucket-policy --bucket "$B" --policy file://$T/policy.json
cat > $T/lifecycle.json <<'EOF'
{"Rules":[
 {"ID":"incoming-to-deep-archive","Status":"Enabled","Filter":{"Prefix":"incoming/"},
  "Transitions":[{"Days":30,"StorageClass":"DEEP_ARCHIVE"}]},
 {"ID":"old-versions","Status":"Enabled","Filter":{},"NoncurrentVersionExpiration":{"NoncurrentDays":30}},
 {"ID":"abort-multipart","Status":"Enabled","Filter":{},"AbortIncompleteMultipartUpload":{"DaysAfterInitiation":7}}]}
EOF
aws s3api put-bucket-lifecycle-configuration --bucket "$B" --lifecycle-configuration file://$T/lifecycle.json
aws s3api put-object --bucket "$B" --key incoming/ >/dev/null
echo "bucket configured"

# --- IAM users --------------------------------------------------------------------------------------------
make_user () {   # name policy-file
  local U=$1 P=$2
  aws iam get-user --user-name "$U" >/dev/null 2>&1 || { aws iam create-user --user-name "$U" >/dev/null; echo "user $U created"; }
  aws iam put-user-policy --user-name "$U" --policy-name "${U}-s3" --policy-document file://$P
  if [ "$(aws iam list-access-keys --user-name "$U" --query 'length(AccessKeyMetadata)' --output text)" = 0 ]; then
    umask 077
    aws iam create-access-key --user-name "$U" --query 'AccessKey.[AccessKeyId,SecretAccessKey]' --output text |
      awk -v b="$B" -v r="$R" '{print "bucket = " b "\nregion = " r "\naws_access_key_id = " $1 "\naws_secret_access_key = " $2}' \
      > "$CRED/$U.credentials"
    chmod 600 "$CRED/$U.credentials"
    echo "access key for $U written to $CRED/$U.credentials (secret not shown)"
  else
    echo "$U already has an access key; not making another"
  fi
}
cat > $T/up.json <<EOF
{"Version":"2012-10-17","Statement":[
 {"Sid":"ListIncoming","Effect":"Allow","Action":"s3:ListBucket","Resource":"arn:aws:s3:::$B",
  "Condition":{"StringLike":{"s3:prefix":["incoming/","incoming/*"]}}},
 {"Sid":"Location","Effect":"Allow","Action":["s3:GetBucketLocation","s3:ListBucketMultipartUploads"],"Resource":"arn:aws:s3:::$B"},
 {"Sid":"UploadIncoming","Effect":"Allow","Action":["s3:PutObject","s3:GetObject","s3:AbortMultipartUpload",
  "s3:ListMultipartUploadParts"],"Resource":"arn:aws:s3:::$B/incoming/*"}]}
EOF
make_user seqlab-uploader $T/up.json
if [ $READER = 1 ]; then
cat > $T/rd.json <<EOF
{"Version":"2012-10-17","Statement":[
 {"Effect":"Allow","Action":["s3:ListBucket","s3:GetBucketLocation"],"Resource":"arn:aws:s3:::$B"},
 {"Effect":"Allow","Action":["s3:GetObject","s3:RestoreObject"],"Resource":"arn:aws:s3:::$B/*"}]}
EOF
  make_user prosper-hoffman-reader $T/rd.json
fi
echo SETUP-DONE
