#!/bin/bash
#SBATCH -J gene_cn -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=64G -t 20:00:00
#SBATCH -o logs/%x.%j.log
# Step 2a: gene / 10 kb copy number from sra_sv/*.depth1k.tsv.gz -> cnv_te/step2_cn (resumable: per-genome CN is kept).
set -euo pipefail
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
envs/genomics/bin/python -I analysis/cnv_te/gene_cn.py sra_sv cnv_te/sv_genomes.tsv cnv_te/step1b/genome_qc.tsv \
  analysis/cnv_te/biosample_projects.csv cnv_te/bins_1kb.bed canFam4_plusY.fa reference_json/genes_canFam4.json \
  cnv_te/step1b/dogwolf_regions.tsv cnv_te/step2_cn
