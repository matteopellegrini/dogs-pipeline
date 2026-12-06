#!/bin/bash
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24
#SBATCH -J qkp_blk -t 3:00:00 -c 2 --mem=48G -o logs/qkp1207d_blk.%j.log
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
P=envs/genomics/bin/python
$P analysis/wolf_admix/breed_qpadm_poles.py blocks work/wolf_admix/qkp1207d work/wolf_admix/x1204,work/wolf_admix/x1205o work/wolf_admix/s1204c.groups_in.tsv,analysis/wolf_admix/groups_1205o.tsv analysis/wolf_admix/poles_1207d.tsv --pole-min-an 10
