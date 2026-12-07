#!/bin/bash
#SBATCH -J cnv_analyze -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=48G -t 6:00:00
#SBATCH -o logs/%x.%j.log
# Step 1 analysis over cnv_te/bins100k (run after cnv_bins). Output -> cnv_te/step1/
set -euo pipefail
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
mkdir -p cnv_te/step1
envs/genomics/bin/python -I analysis/cnv_te/cnv_analyze.py cnv_te/bins100k panel_v3/manifest.fix1201.tsv \
  analysis/wolf_admix/meta_1204.tsv analysis/wolf_admix/make_groups.py analysis/cnv_te/biosample_projects.csv \
  reference_json/genes_canFam4.json canFam4_plusY.fa cnv_te/step1
