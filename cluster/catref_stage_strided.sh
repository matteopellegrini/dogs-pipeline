#!/bin/bash
# Run cluster/catref_stage.sh over every STRIDE-th row of a list (stays under the campus 500-submitted cap).
#   STRIDE=300 sbatch -A pi_matteop -p campus --qos=campus24 -a 1-300%60 -c 1 --mem=6G -t 4:00:00 -J catref_stage \
#          --export=ALL,STRIDE=300 cluster/catref_stage_strided.sh <list>
#SBATCH -o logs/%x.%A.%a.log
cd "$SLURM_SUBMIT_DIR"; N=$(wc -l < "$1")
for ((i=SLURM_ARRAY_TASK_ID; i<=N; i+=STRIDE)); do SLURM_ARRAY_TASK_ID=$i bash cluster/catref_stage.sh "$1"; done
