#!/bin/bash
# Panel v3 build: KING-robust duplicates/relatives (king.py) after gvcf_pca.sbatch and the pca_dogs.sh dogs_new pass.
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 8 --mem=96G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_king.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
$D/envs/genomics/bin/python -I analysis/imputation_panel/v3/king.py $D/pca_all $D/panel_v3/king/gvcf $D/panel_v3/king/king 0.2
