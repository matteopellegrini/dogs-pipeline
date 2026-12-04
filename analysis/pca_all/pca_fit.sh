#!/bin/bash
# PCA step 3: fit + project + outlier flags.
#SBATCH -A pi_matteop -p campus -c 8 --mem=64G -t 6:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/pca_fit.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; O=$D/pca_all
export OPENBLAS_NUM_THREADS=8
$D/envs/genomics/bin/python -I $D/analysis/pca_all/pca_fit.py $O $O/dog10k_samples.txt ${NOFIT:-}
