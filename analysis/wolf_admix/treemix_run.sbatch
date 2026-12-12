#!/bin/bash
#SBATCH -J treemix -A pi_matteop -p campus --qos=campus24 -c 1 --mem=8G -t 20:00:00
#SBATCH -o logs/%x.%A.%a.log
# TreeMix runs over migration edges x replicates.  sbatch -a 1-45 treemix_run.sbatch IN.treemix.gz OUT_DIR [REPS]
# task T -> m = (T-1) / REPS, replicate = (T-1) % REPS + 1 (different seed); root COYOTE, -global, 500-SNP blocks.
set -euo pipefail
cd /u/project/pellegrini/gkislik/dogs
IN=$1; OUT=$2; REPS=${3:-5}
T=$SLURM_ARRAY_TASK_ID; m=$(( (T - 1) / REPS )); r=$(( (T - 1) % REPS + 1 ))
mkdir -p "$OUT"
envs/treemix/bin/treemix -i "$IN" -o "$OUT/m${m}.r${r}" -root COYOTE -k 500 -global -m "$m" -seed $(( 1000 * m + r )) \
  > "$OUT/m${m}.r${r}.stdout" 2>&1
echo "TREEMIX-DONE m=$m r=$r $(tail -1 "$OUT/m${m}.r${r}.llik" 2>/dev/null)"
