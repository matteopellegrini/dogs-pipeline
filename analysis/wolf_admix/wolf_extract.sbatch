#!/bin/bash
# Pass 1 of the wolf grouping + dog-admixture screen: one chromosome per array task.
#   sbatch --array=1-38 wolf_extract.sbatch SAMPLES.tsv OUT_DIR [--thin 3]
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 2 --mem=24G -t 10:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/wolfx.%A_%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=1
export TMPDIR=${TMPDIR:-/tmp}
S=$1; O=$2; shift 2
envs/genomics/bin/python3 analysis/wolf_admix/wolf_extract.py ref_panel_v2/sites ref_panel_v2/chr "$S" chr${SLURM_ARRAY_TASK_ID} "$O" "$@"
