#!/bin/bash
#SBATCH -J te_calls -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 1 --mem=6G -t 12:00:00
#SBATCH -o logs/%x.%A.%a.log
# Step 2b, one genome per task: line N of cnv_te/te_calls/list.txt (biosample IDs with a finished sra_sv/<BS>.done).
#   ls sra_sv/*.done | xargs -n1 basename | sed 's/.done$//' > cnv_te/te_calls/list.txt
#   sbatch -a 1-$(wc -l < cnv_te/te_calls/list.txt)%60 analysis/cnv_te/te_calls.sbatch
# Needs cnv_te/te_calls/te_map.npz (te_calls.py --build-map cnv_te/rmsk_ucsc/rmsk.txt.gz canFam4_plusY.fa.fai ...).
set -euo pipefail
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
O=cnv_te/te_calls
bs=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $O/list.txt)
[ -n "$bs" ] || exit 0
[ -s $O/$bs.te.tsv.gz ] && { echo "$bs done"; exit 0; }
envs/genomics/bin/python -I analysis/cnv_te/te_calls.py $O/te_map.npz sra_sv/$bs.inform.bam $O/$bs.te.tsv.gz
echo "TECALLS-DONE $bs $(zcat $O/$bs.te.tsv.gz | tail -n +2 | wc -l) clusters"
