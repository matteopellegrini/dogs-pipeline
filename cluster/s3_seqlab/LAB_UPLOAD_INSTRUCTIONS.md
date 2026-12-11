> **Superseded 2026-12-10:** Gene by Gene uploads through a cross-account role (`apply_gbg_policy.sh`), not an access key. The `seqlab-uploader` user and key described below were deleted. Kept only in case a future lab needs key-based uploads (`setup_bucket.sh` must not be re-run on prosperk9-seq-uploads).

# Prosper K9 — sequencing data upload (Amazon S3)

| | |
|---|---|
| Bucket | `prosperk9-seq-uploads` |
| Region | `us-west-2` (US West, Oregon) |
| Upload folder | `incoming/` — please put each delivery in its own sub-folder, e.g. `incoming/<order or batch ID>/` |
| Access | upload-only access key (sent separately through a secure channel) |

The key can upload, list and read back files under `incoming/` only. It cannot delete files or see anything
outside `incoming/`. Connections must use HTTPS (the AWS CLI and SDKs do this by default).

## Example (AWS CLI)

```bash
aws configure --profile prosperk9        # enter the access key ID + secret; region us-west-2
aws s3 cp --recursive ./<batch_dir>/ s3://prosperk9-seq-uploads/incoming/<batch_id>/ --profile prosperk9
aws s3 ls --recursive s3://prosperk9-seq-uploads/incoming/<batch_id>/ --profile prosperk9   # check
```

Large FASTQ files are uploaded in parts automatically. If a transfer is interrupted, re-run the same command
(`aws s3 sync` instead of `cp --recursive` skips files already uploaded).

## With each delivery, please include

1. An MD5 checksum file for all FASTQ files (e.g. `md5sum.txt`).
2. A sample sheet mapping your sample IDs to our kit barcodes (tube label codes).
3. When the upload is complete, an empty file named `UPLOAD_COMPLETE` in the delivery folder, and a short email to let us know.
