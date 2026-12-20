#!/bin/bash
#SBATCH -J site_audit
#SBATCH -o /u/project/pellegrini/gkislik/dogs/work_mgwas/audit_logs/%a.log
#SBATCH -t 6:00:00
#SBATCH --mem=4G
D=/u/project/pellegrini/gkislik/dogs
W=$D/work_mgwas
$D/envs/genomics/bin/python3 -I $D/analysis/microbiome_gwas/audit_report_sites.py \
  $D/reference_panel/panel_v3/bp_sites.tsv $W/dense_dogs.tsv $W/audit $SLURM_ARRAY_TASK_ID 40
