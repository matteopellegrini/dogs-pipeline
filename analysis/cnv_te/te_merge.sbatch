#!/bin/bash
#SBATCH -J te_merge -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 1 --mem=64G -t 12:00:00
#SBATCH -o logs/%x.%j.log
# Step 2b cohort: per-genome TE clusters (cnv_te/te_calls) -> sites, genotypes, dog vs wolf -> cnv_te/step2_te.
# Needs gene_cn.sbatch output (cnv_te/step2_cn: bin_median.npz, genomes.tsv, cn1k.f16).
set -euo pipefail
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
envs/genomics/bin/python -I analysis/cnv_te/te_merge.py cnv_te/te_calls sra_sv cnv_te/sv_genomes.tsv \
  cnv_te/step1b/genome_qc.tsv analysis/cnv_te/biosample_projects.csv reference_json/genes_canFam4.json \
  cnv_te/step2_cn cnv_te/step2_te
