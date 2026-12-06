#!/bin/bash
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24
#SBATCH -J qkp_lean -t 8:00:00 -c 2 --mem=32G -o logs/qkp1207d_lean.%j.log
cd /u/project/pellegrini/gkislik/dogs
export OPENBLAS_NUM_THREADS=1
P=envs/genomics/bin/python
$P analysis/wolf_admix/breed_qpadm_poles.py fit work/wolf_admix/qkp1207d --right-wolves IBERIA,SCANDINAVIA,MIDDLE_EAST,INDIA,CHINA,JAPAN,USA --suffix .lean
