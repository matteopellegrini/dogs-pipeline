#!/bin/bash
#SBATCH -J adna_setup -A pi_matteop -p campus -t 12:00:00 -c 8 --mem=32G -o /u/project/pellegrini/gkislik/dogs/ancient_wolves/logs/setup.%j.log
# Ancient-wolf setup: a separate conda env (classic bwa for aln, ADMIXTOOLS, ADMIXTURE, EIGENSOFT) so the
# pipeline env is untouched, then a classic bwa index of canFam4_plusY.fa (bwa-mem2 index files are not usable by bwa aln).
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D
export CONDA_PKGS_DIRS=$TMPDIR/pkgs
[ -x envs/adna/bin/bwa ] || /u/home/g/gkislik/miniconda3/bin/conda create -y -p $D/envs/adna -c conda-forge -c bioconda bwa=0.7.17 samtools=1.19 admixtools admixture eigensoft
mkdir -p ancient_wolves/ref
[ -s ancient_wolves/ref/canFam4_plusY.fa.sa ] || { ln -sf $D/canFam4_plusY.fa ancient_wolves/ref/canFam4_plusY.fa; ln -sf $D/canFam4_plusY.fa.fai ancient_wolves/ref/canFam4_plusY.fa.fai;
  envs/adna/bin/bwa index -a bwtsw -p $TMPDIR/canFam4_plusY.fa ancient_wolves/ref/canFam4_plusY.fa && for e in amb ann bwt pac sa; do mv $TMPDIR/canFam4_plusY.fa.$e ancient_wolves/ref/; done; }
ls -la ancient_wolves/ref; { envs/adna/bin/bwa 2>&1 || true; } | grep Version; ls envs/adna/bin | grep -E "qpDstat|qpfstats|admixture|smartpca|convertf" | tr "\n" " "; echo SETUP-DONE
