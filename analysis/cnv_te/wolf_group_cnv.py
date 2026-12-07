#!/usr/bin/env python3
"""How dog-like is each wolf group's copy number at the dog-wolf differentiated 100 kb bins?

    wolf_group_cnv.py STEP1_DIR OUT_DIR

Reads cnv_analyze.py outputs (cn100k.npz, genome_qc.tsv). For each wolf group G with >= 3 good genomes the
differentiated bins are found again WITHOUT G (same rules: |dog - wolf| >= 0.5 CN, >= 6 SE, >= 3 wolf studies agree),
so a group cannot pull the bins toward itself, and G is scored on them: 0 = dog mean, 1 = mean of the other wolves.
Also writes the per-bin mean CN of every wolf group (and village dogs, dingoes, coyotes) at the full-set bins, and
each group's score split by sequencing study, to tell ancestry from a lab effect.
"""
import sys, collections
import numpy as np

S, OUT = sys.argv[1:3]
z = np.load(f'{S}/cn100k.npz', allow_pickle=True)
CN, ids, kind, grp, good = z['CN'], z['ids'], z['kind'], z['group'], z['good']
chrom, b = z['chrom'], z['bin']
proj = {}
for l in open(f'{S}/genome_qc.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[0] != 'biosample': proj[f[0]] = f[3]
project = np.array([proj.get(i, '?') for i in ids])
dogs = good & np.isin(kind, ['dog', 'village'])
mdog = np.nanmean(CN[dogs], 0); vdog = np.nanvar(CN[dogs], 0) / dogs.sum()


def sig_bins(wolves):
    mw = np.nanmean(CN[wolves], 0)
    se = np.sqrt(vdog + np.nanvar(CN[wolves], 0) / wolves.sum())
    d = mdog - mw
    wp = [p for p, n in collections.Counter(project[wolves]).items() if n >= 3]
    pm = np.array([np.nanmean(CN[wolves & (project == p)], 0) for p in wp]).reshape(len(wp), -1)
    agree = ((np.sign(mdog - pm) == np.sign(d)) & (np.abs(mdog - pm) >= 0.25)).sum(0)
    return (np.abs(d) >= 0.5) & (np.abs(d) >= 6 * se) & (agree >= 3), mw


W = good & (kind == 'wolf')
full, mw_full = sig_bins(W)
groups = sorted(g for g, n in collections.Counter(grp[W]).items() if n >= 3)
rows = []
for g in groups:
    inG = W & (grp == g)
    s, mw = sig_bins(W & ~inG)
    ix = np.flatnonzero(s)
    zz = (CN[np.ix_(inG, ix)] - mdog[ix]) / (mw[ix] - mdog[ix])
    per = np.nanmean(np.clip(zz, -1, 2), 1)
    studies = collections.Counter(project[inG])
    by = '; '.join(f'{p} n={n} {np.nanmean(per[project[inG] == p]):.2f}' for p, n in studies.most_common())
    rows.append((g, inG.sum(), len(ix), per.mean(), per.std(ddof=1) / np.sqrt(len(per)), by))
rows.sort(key=lambda r: r[3])
with open(f'{OUT}/wolf_group_cnv_logo.tsv', 'w') as w:
    w.write('wolf_group\tn\tbins_without_group\twolf_like_cnv\tse\tby_study\n')
    for r in rows:
        w.write(f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]:.3f}\t{r[5]}\n')
        print(f'{r[0]:14s} n={r[1]:3d} bins={r[2]:2d} score={r[3]:.2f} ± {r[4]:.2f}   {r[5]}')

# per-bin group means at the full-set bins
ix = np.flatnonzero(full)
cols = [('dogs', dogs), ('village', good & (kind == 'village')), ('dingo', good & (kind == 'dingo')),
        ('coyote', good & (kind == 'coyote'))] + [(g, W & (grp == g)) for g in groups]
with open(f'{OUT}/wolf_group_cnv_bins.tsv', 'w') as w:
    w.write('chrom\tstart\t' + '\t'.join(c for c, _ in cols) + '\n')
    for i in ix:
        w.write(f'chr{chrom[i]}\t{b[i] * 100000}\t' + '\t'.join(f'{np.nanmean(CN[m, i]):.2f}' for _, m in cols) + '\n')
print('WOLFGROUP-DONE')
