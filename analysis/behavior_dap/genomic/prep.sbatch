#!/bin/bash
#SBATCH -J dap_gprep
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH -o logs/dap_gprep.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
$D/envs/genomics/bin/python3 -I $D/dap_behavior/genomic/genomic_prep.py $D $D/dap_behavior/genomic/prep
