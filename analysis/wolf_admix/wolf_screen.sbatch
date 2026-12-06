#!/bin/bash
# Pass 2 of the wolf grouping + dog-admixture screen.  sbatch wolf_screen.sbatch qc|f4 X_DIR TABLE OUT_PREFIX [flags]
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 4 --mem=64G -t 6:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/wolfscreen.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=4
envs/genomics/bin/python3 analysis/wolf_admix/wolf_screen.py "$@"
