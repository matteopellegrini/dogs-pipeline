#!/bin/bash
# Run cluster/rerun9_stage.sh over every STRIDE-th row of a list (stays under the campus 500-submitted cap).
#   sbatch -A pi_matteop -p campus --qos=campus24 -a 1-300%60 -c 2 --mem=16G -t 8:00:00 -J rerun9_bv3 \
#          --export=ALL,STRIDE=300,PANEL=breed_panel_v3b,TAG=bv3 cluster/rerun9_stage_strided.sh <list>
#SBATCH -o logs/%x.%A.%a.log
cd "$SLURM_SUBMIT_DIR"; N=$(wc -l < "$1")
for ((i=SLURM_ARRAY_TASK_ID; i<=N; i+=STRIDE)); do SLURM_ARRAY_TASK_ID=$i bash cluster/rerun9_stage.sh "$1"; done
