#!/bin/bash
# Pseudo-haploid calls (pseudohaploid.py) for IDS, plus the placement check (ph_compare.py) against reference genomes:
# 4 good Japanese wolves, 3 wolves each from China/Russia/Sweden/Canada/India/Iran (first with >= 20M sites), 6 dogs.
# SAMD00434011 is also made pseudo-haploid as a positive control (a good Japanese wolf should match the other three best).
#   IDS="SAMD00434018 SAMD00434019" sbatch analysis/imputation_panel/v3/pseudohaploid.sbatch
#SBATCH -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 2 --mem=16G -t 8:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/pseudohaploid.%j.log
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export PATH=$D/envs/genomics/bin:$PATH OPENBLAS_NUM_THREADS=1
O=$D/panel_v3/pseudohaploid; mkdir -p $O
IDS=${IDS:-"SAMD00434018 SAMD00434019"}; CTRL=${CTRL:-SAMD00434011}
python3 analysis/imputation_panel/v3/pseudohaploid.py ref_panel_v2/sites $O $(for i in $IDS $CTRL; do echo sra_panel/$i.panel_sites.bcf; done)
# references: first 3 per wolf group with >= 20M called sites; all listed Japanese wolves and dogs
awk -F'\t' -v D=$D '{f=D"/sra_panel/"$2".done"; if((getline l < f) > 0){close(f); if(match(l,/sites=[0-9]+/)){s=substr(l,RSTART+6,RLENGTH-6)+0; if(s>=20000000 && ($1!~/^wolf_/ || ++n[$1]<=3)) print $1"\t"$2}}}' \
  analysis/imputation_panel/v3/ph_ref_candidates.tsv > $O/refs.tsv
cut -f1 $O/refs.tsv | sort | uniq -c
python3 analysis/imputation_panel/v3/ph_compare.py $O $O/refs.tsv $O/placement.tsv $IDS $CTRL
echo PH-DONE
