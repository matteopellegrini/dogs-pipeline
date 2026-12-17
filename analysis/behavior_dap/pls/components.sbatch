#!/bin/bash
#SBATCH -J dap_pls
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o logs/dap_pls.%j.log
# Behaviour components from genotypes: GRM eigenvectors, then pcs:50/200/1000 and full kernel.
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs
P=$D/dap_behavior/pls; G=$D/dap_behavior/genomic/prep
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
PY="$D/envs/genomics/bin/python3 -I -W ignore"
[ -s $P/grm_eig.npz ] || $PY $P/grm_eig.py $G/K.npy $P/grm_eig.npz 1000
for X in pcs:50 pcs:200 pcs:1000; do
  $PY $P/behavior_components.py $D/dap_behavior/table.npz $G/folds.npz $G/meta.npz $P/out $X $P/grm_eig.npz > $P/out/${X/:/}.log 2>&1
done
$PY $P/behavior_components.py $D/dap_behavior/table.npz $G/folds.npz $G/meta.npz $P/out kernel $G/K.npy > $P/out/kernel.log 2>&1
echo done
