#!/bin/bash
#SBATCH -J pbs_scan -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 1 --mem=40G -t 6:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/pbs_scan.%j.log
# Genome-wide PBS scan (dog / dingo / poles vs Eurasian wolf, coyote outgroup) from the wolf_extract npz files.
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=1
mkdir -p work/selscan
envs/genomics/bin/python3 analysis/selscan/pbs_scan.py work/wolf_admix/x1204 work/wolf_admix/s1204c.groups_in.tsv \
  analysis/wolf_admix/poles_1207d.tsv work/selscan/pbs1208 \
  --exclude SAMEA116045437,SAMEA116045434,SAMN43221680,SAMN43221686,SAMN43968556
