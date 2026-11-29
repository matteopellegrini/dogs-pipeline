#!/bin/bash
#SBATCH -J dap_grefold
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 1:00:00
#SBATCH -o logs/dap_grefold.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
$D/envs/genomics/bin/python3 -I $D/dap_behavior/genomic/genomic_refold.py $D $D/dap_behavior/genomic/prep ${THR:-0.15}
