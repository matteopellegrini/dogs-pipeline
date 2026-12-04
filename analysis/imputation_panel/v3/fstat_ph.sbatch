#!/bin/bash
# D / f4 test of a pseudo-haploid Japanese wolf for dog DNA (fstat_ph.py).  sbatch fstat_ph.sbatch SAMPLES.tsv OUT_PREFIX [flags]
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 2 --mem=32G -t 8:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/fstat_ph.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=1
envs/genomics/bin/python3 analysis/imputation_panel/v3/fstat_ph.py ref_panel_v2/sites "$@"
