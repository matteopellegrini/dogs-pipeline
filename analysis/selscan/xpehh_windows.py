#!/usr/bin/env python3
"""Standardise selscan XP-EHH (pop1 = dogs, pop2 = wolves) genome-wide and summarise in the PBS windows.

    xpehh_windows.py XPEHH_DIR PBS_WINDOWS.tsv.gz OUT_PREFIX

Per SNP: z = (xpehh - genome mean) / genome sd (selscan's norm, done here).  Per 50 kb window (25 kb step, same
grid as pbs_scan.py): max z, fraction of SNPs with z > 2 (long dog haplotypes), n SNPs.  Window percentiles are
genome-wide over windows with >= 20 SNPs.  Writes OUT.windows.tsv.gz (merged with the PBS columns) and
OUT.genes.tsv (best window per gene of interest +- 100 kb).
"""
import glob, os, sys
import numpy as np
import pandas as pd

XD, PBS, OUT = sys.argv[1:4]
STEP, WIN = 25000, 50000
GOI = {'AMY2B': (6, 47375000, 47391000), 'SI': (34, 30511625, 30599118), 'MGAM': (16, 6909414, 6983903),
       'SLC5A1': (26, 25294732, 25368002), 'SLC2A2': (34, 35627100, 35655785)}
FLANK = 100000
parts = []
for f in glob.glob(f'{XD}/chr*.xpehh.out'):
    x = pd.read_csv(f, sep='\t', usecols=['pos', 'xpehh'])
    x['chrom'] = int(os.path.basename(f).split('.')[0][3:])
    parts.append(x)
s = pd.concat(parts, ignore_index=True)
s = s[np.isfinite(s.xpehh)]
s['z'] = (s.xpehh - s.xpehh.mean()) / s.xpehh.std()
print('SNPs', len(s), 'mean', s.xpehh.mean(), 'sd', s.xpehh.std(), file=sys.stderr)
rows = []
for c, g in s.groupby('chrom'):
    b = (g.pos.values // STEP).astype(int); nb = b.max() + 2
    z = g.z.values
    n = np.bincount(b, minlength=nb).astype(float)
    hi = np.bincount(b, weights=(z > 2).astype(float), minlength=nb)
    mx = np.full(nb, -np.inf); np.maximum.at(mx, b, z)
    W = nb - 1
    rows.append(pd.DataFrame({'chrom': c, 'start': np.arange(W) * STEP, 'xp_n': n[:-1] + n[1:],
                              'xp_frac2': (hi[:-1] + hi[1:]) / np.maximum(n[:-1] + n[1:], 1),
                              'xp_max': np.maximum(mx[:-1], mx[1:])}))
w = pd.concat(rows, ignore_index=True)
w = w[w.xp_n >= 20].copy()
for k in ('xp_frac2', 'xp_max'):
    w[k + '_pct'] = w[k].rank(pct=True) * 100
p = pd.read_csv(PBS, sep='\t')
m = p.merge(w, on=['chrom', 'start'], how='outer')
m.to_csv(f'{OUT}.windows.tsv.gz', sep='\t', index=False, float_format='%.5g')
lines = []
for name, (c, a, e) in GOI.items():
    q = m[(m.chrom == c) & (m.start + WIN > a - FLANK) & (m.start < e + FLANK)]
    for k in ('xp_frac2', 'xp_max'):
        i = q[k].idxmax()
        lines.append({'gene': name, 'stat': k, 'best_win_start': int(q.start[i]), 'value': q[k][i],
                      'pct': q[k + '_pct'][i], 'PBS_DOG_pct_there': q.PBS_DOG_pct[i]})
pd.DataFrame(lines).to_csv(f'{OUT}.genes.tsv', sep='\t', index=False, float_format='%.4g')
# joint top: windows in the top 1% of both PBS_DOG and xp_frac2
j = m[(m.PBS_DOG_pct >= 99) & (m.xp_frac2_pct >= 99)]
j.to_csv(f'{OUT}.joint_top1.tsv', sep='\t', index=False, float_format='%.4g')
print('joint top-1% windows', len(j), file=sys.stderr)
