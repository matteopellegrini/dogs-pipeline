#!/bin/bash
# PCA step 2 (array 0..NT-1): SRA + customer dogs at the PCA sites.
#SBATCH -A pi_matteop -p campus -c 1 --mem=4G -t 12:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/pca_dogs.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; E=$D/envs/genomics/bin; O=$D/pca_all; S=$D/analysis/pca_all
export OPENBLAS_NUM_THREADS=1
mkdir -p $O/${OUTD:-dogs}
if [ ! -s $O/sites/all.pos ]; then
  for c in $(seq 1 38); do cat $O/sites/chr$c.tsv; done > $O/sites/all.tsv.$$ && mv $O/sites/all.tsv.$$ $O/sites/all.tsv
  cut -f1,2 $O/sites/all.tsv > $O/sites/all.pos.$$ && mv $O/sites/all.pos.$$ $O/sites/all.pos
fi
$E/python -I $S/pca_dogs.py $E/bcftools $O/sites/all.tsv $O/sites/all.pos ${LIST:-$O/dog_list.tsv} \
  $O/${OUTD:-dogs}/part$SLURM_ARRAY_TASK_ID.npz $SLURM_ARRAY_TASK_ID ${NT:-40}
