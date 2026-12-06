#!/bin/bash
# QC/PCA -> default country groups -> f4 screen, run after the extraction array.
#SBATCH -A pi_matteop -p campus --qos=campus24 -c 4 --mem=64G -t 8:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/wolfscreen.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=4
P=envs/genomics/bin/python3; A=analysis/wolf_admix; X=work/wolf_admix/x1204; O=work/wolf_admix/s1204
$P $A/wolf_screen.py qc $X $A/meta_1204.tsv $O
$P $A/make_groups.py $A/meta_1204.tsv $O.qc.tsv $O.groups_in.tsv
$P $A/wolf_screen.py f4 $X $O.groups_in.tsv $O
echo CHAIN-DONE
