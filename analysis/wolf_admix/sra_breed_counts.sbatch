#!/bin/bash
# SRA breed allele counts at the wolf-screen sites: array task t -> chromosome t/4+1, sample chunk t%4.
#   sbatch --array=0-151 sra_breed_counts.sbatch SAMPLES.tsv OUT_DIR
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 1 --mem=8G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/srabc.%A_%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=1
t=$SLURM_ARRAY_TASK_ID; c=$(( t / 4 + 1 )); k=$(( t % 4 ))
envs/genomics/bin/python3 analysis/wolf_admix/sra_breed_counts.py ref_panel_v2/sites "$1" chr$c "$2" --chunk $k/4
