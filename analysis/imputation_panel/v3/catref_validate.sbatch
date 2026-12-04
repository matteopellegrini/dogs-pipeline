#!/bin/bash
# Panel v3 build, step 6 (catalogue sites): validate one catalogue reference (task N = line N of $V/catref/jobs.tsv).
#  A. 5-fold hold-out inside the reference (catref_kfold.sh, Beagle 5.5): each fold's site genotype hidden and imputed
#     back from its own deep window genotypes against the other folds. Best case: kits' window genotypes are noisier.
#  B. Customer kits (work_panel_v3/seqcall/kits_work.tsv minus Cosmo/Admera/test copies): their stage-12 GLIMPSE window
#     genotypes imputed against the full reference (catref_kits.sh, Beagle 5.5); scored afterwards against each kit's
#     own reads at the site (work_panel_v3/cohort_reads.tsv.gz) by catref_score.py.
# Outputs: $V/catref/val/<site>.kfold.tsv (dog truth DS GP), <site>.cohort.tsv (kit GT DS GP).
#   sbatch -a 1-<n>%20 analysis/imputation_panel/v3/catref_validate.sbatch
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 4 --mem=24G -t 8:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/v3_catval.%A.%a.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; V=$D/panel_v3; C=$V/catref
export OPENBLAS_NUM_THREADS=1 BEAGLE_THREADS=${SLURM_CPUS_PER_TASK:-4}
read -r sid c pos ref alt < <(sed -n "${SLURM_ARRAY_TASK_ID:?}p" $C/jobs.tsv)
R=$C/ref/$sid.ref.bcf; mkdir -p $C/val
[ -s $R.csi ] || { echo "CATVAL-SKIP $sid no reference"; exit 0; }
L=$(mktemp -d "${TMPDIR:-/tmp}/catval_$sid.XXXXXX"); trap 'rm -rf "$L"' EXIT
if [ ! -s $C/val/$sid.kfold.tsv ]; then
  bash analysis/imputation_panel/v3/catref_kfold.sh $R $c $pos $L/kfold.tsv 5 | sed "s/^/$sid kfold /"
  cp $L/kfold.tsv $C/val/$sid.kfold.tsv
fi
if [ ! -s $C/val/$sid.cohort.tsv ]; then
  grep -viE '^(cosmo|admera|ucla|pk9-0002)|-ds[0-9]' work_panel_v3/seqcall/kits_work.tsv > $L/kits.tsv
  bash analysis/imputation_panel/v3/catref_kits.sh $R $c $pos $L/kits.tsv $L/cohort.tsv | sed "s/^/$sid cohort /"
  cp $L/cohort.tsv $C/val/$sid.cohort.tsv
fi
echo "CATVAL-DONE $sid $c:$pos"
