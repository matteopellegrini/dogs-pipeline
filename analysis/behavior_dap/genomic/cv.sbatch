#!/bin/bash
#SBATCH -J dap_gcv
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 20:00:00
#SBATCH -a 0-20
#SBATCH -o logs/dap_gcv.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
$D/envs/genomics/bin/python3 -I $D/dap_behavior/genomic/genomic_cv.py $D $D/dap_behavior/genomic/prep $D/dap_behavior/genomic/cv2 ${SLURM_ARRAY_TASK_ID} 21
