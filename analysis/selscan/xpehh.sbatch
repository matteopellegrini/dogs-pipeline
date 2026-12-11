#!/bin/bash
#SBATCH -J xpehh -A pi_mcdb -p pi_shared --qos=pi_shared24 -c 8 --mem=24G -t 20:00:00
#SBATCH -o /u/project/pellegrini/gkislik/dogs/logs/xpehh.%A_%a.log
# XP-EHH dogs vs wolves on the phased Dog10K panel, one chromosome per array task.
#   sbatch --array=1-38 xpehh.sbatch          (sample lists made by task 1 if missing; others wait for them)
# Dogs = one random dog per Dog10K breed / village group (limits breed-structure bias); wolves = the 57 CLUP wolves.
# Sites: biallelic SNPs with minor-allele frequency >= 0.05 over dogs + wolves.  Physical map (--pmap).
set -euo pipefail
D=/u/project/pellegrini/gkislik/dogs; cd $D; export OPENBLAS_NUM_THREADS=1
B=envs/genomics/bin/bcftools; S=envs/selscan/bin/selscan; O=work/selscan/xpehh; mkdir -p $O
C=chr${SLURM_ARRAY_TASK_ID}; IN=ref_panel_v2/chr/$C.dog10k_clean.bcf
if [ ! -s $O/dogs.txt ]; then
  if [ "$SLURM_ARRAY_TASK_ID" = 1 ]; then
    $B query -l ref_panel_v2/chr/chr1.dog10k_clean.bcf | envs/genomics/bin/python3 -c "
import sys, re, random
random.seed(1); ids=[l.strip() for l in sys.stdin]; g={}
for i in ids:
    if i.startswith('CLUP'): continue
    m=re.match(r'([A-Za-z]+)', i); g.setdefault(m.group(1), []).append(i)
open('$O/wolves.tmp','w').write(''.join(i+'\n' for i in ids if i.startswith('CLUP')))
open('$O/dogs.tmp','w').write(''.join(random.choice(v)+'\n' for k,v in sorted(g.items())))
print(len(g), 'dog groups', file=sys.stderr)"
    mv $O/wolves.tmp $O/wolves.txt; mv $O/dogs.tmp $O/dogs.txt
  else
    while [ ! -s $O/dogs.txt ]; do sleep 30; done
  fi
fi
T=$TMPDIR/xp_$C; mkdir -p $T
cat $O/dogs.txt $O/wolves.txt > $T/all.txt
$B view -S $T/all.txt -m2 -M2 -v snps $IN -Ou | $B view -q 0.05:minor -Ou | $B annotate -x INFO,^FORMAT/GT -Ob -o $T/all.bcf
$B view -S $O/dogs.txt $T/all.bcf -Ov -o $T/dogs.vcf
$B view -S $O/wolves.txt $T/all.bcf -Ov -o $T/wolves.vcf
echo "$C sites: $($B view -H $T/all.bcf | wc -l)"
$S --xpehh --vcf $T/dogs.vcf --vcf-ref $T/wolves.vcf --pmap --threads 8 --out $T/$C
cp $T/$C.xpehh.out* $O/
rm -rf $T
echo XPEHH-DONE $C
