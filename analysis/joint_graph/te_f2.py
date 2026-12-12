#!/usr/bin/env python3
"""Transposon-insertion block f2 for the joint graph (same markers and corrections as cnv_te/te_ancestry.py:
SINEC + L1 non-reference insertions, per-genome sensitivity correction, carrier -> allele frequency, shared-project
separation, noisy wild genomes excluded).  Blocks = 5 Mb.

    te_f2.py STEP2_TE_DIR OUT.npz [--exclude FILE] [--projects CSV] [--class SINEC|L1|both]
"""
import argparse, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import jg_common as J

ap = argparse.ArgumentParser()
ap.add_argument('indir'); ap.add_argument('out')
ap.add_argument('--exclude'); ap.add_argument('--block', type=float, default=5e6)
ap.add_argument('--class', dest='cls', default='both')
ap.add_argument('--no-japan', action='store_true', help='leave the Japanese museum wolves out (aDNA noise)')
ap.add_argument('--projects', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'cnv_te',
                                                   'biosample_projects.csv'))
a = ap.parse_args()
log = lambda *x: print(*x, file=sys.stderr, flush=True)

z = np.load(f'{a.indir}/te_genotypes.npz')
ids = z['ids']
S = pd.read_csv(f'{a.indir}/te_sites.tsv.gz', sep='\t', usecols=['site', 'chrom', 'te', 'bp', 'f_dog', 'f_village',
                                                                  'f_dingo', 'f_wolf'])
assert (S.site.values == z['site']).all()
B = pd.read_csv(f'{a.indir}/te_burden.tsv', sep='\t').set_index('biosample').loc[ids]
keepcls = ['SINEC', 'L1'] if a.cls == 'both' else [a.cls]
cls = S.te.isin(keepcls).values
gt = z['gt'][cls]; S = S[cls].reset_index(drop=True)
fx = (S[['f_dog', 'f_village', 'f_dingo', 'f_wolf']] >= 0.8).all(1).values
car = (gt[fx] == 1).sum(0); obs = (gt[fx] >= 0).sum(0)
B['sens'] = np.where(obs >= 20, car / np.maximum(obs, 1), np.nan)

JAPAN = not a.no_japan
WEST = {'LABRADOR_RETRIEVER', 'GOLDEN_RETRIEVER', 'BEAGLE', 'STANDARD_POODLE', 'ENGLISH_BULLDOG'}


def sub_of(kind, group):
    if kind in ('wolf', 'coyote', 'dingo'):
        return group
    if kind == 'jp_wolf':
        return 'JAPAN' if JAPAN else None
    if kind == 'village':
        return J.village_sub(group)
    if kind == 'dog':
        if group in J.ARCTIC_BREEDS:
            return 'ARCTIC'
        if group in WEST:
            return 'WEST'
    return None


B['sub'] = [sub_of(k, g) for k, g in zip(B.kind, B.group)]
keep = B['sub'].notna() & (B.sens >= 0.5)
if a.exclude:
    ex = set(pd.read_csv(a.exclude, sep='\t', comment='#').iloc[:, 0])
    keep &= ~B.index.isin(ex)
allsub = {s for p in J.POPS for s in J.SUB[p]}
keep &= B['sub'].isin(allsub)
members = {s: (keep & (B['sub'] == s)).values for s in allsub if (keep & (B['sub'] == s)).sum() > 0}
log('genomes per sub-population:', {s: int(m.sum()) for s, m in members.items()})

kg = keep.values
g = gt[:, kg]
ok = ((g == 1).sum(1) >= 2) & ((g >= 0).sum(1) >= 0.8 * kg.sum())
g = gt[ok]; S = S[ok].reset_index(drop=True)
del gt
C1 = (g == 1).astype(np.float32); O1 = (g >= 0).astype(np.float32)
del g
sens = np.nan_to_num(B.sens.values).astype(np.float32)
log(f'{len(S)} {"+".join(keepcls)} sites')

pj = pd.read_csv(a.projects).drop_duplicates('biosample').set_index('biosample').bioprojects
PROJ = [frozenset(x for x in str(pj.get(b, 'UNKNOWN')).split(';') if x != 'PRJNA448733') or frozenset(['UNKNOWN'])
        for b in ids]
allproj = sorted(set().union(*PROJ))
PJ = np.zeros((len(ids), len(allproj)), bool)
for i, ps in enumerate(PROJ):
    for p in ps:
        PJ[i, allproj.index(p)] = True


def stat(m):
    w = m.astype(np.float32)
    car = C1 @ w; obs = O1 @ w; den = O1 @ (w * sens)
    with np.errstate(invalid='ignore', divide='ignore'):
        c = np.clip(car / den, 0, 1)
    p = 1 - np.sqrt(1 - c)
    p[obs < 2] = np.nan
    e = p * (1 - p) / np.maximum(2 * obs - 1, 1)
    return p, e, int(m.sum())


blk = S.chrom.str.replace('chr', '').astype(int).values * 1000 + (S.bp.values // a.block).astype(int)
_, bi = np.unique(blk, return_inverse=True)
F2b, Wb, used = J.build(stat, members, bi, bi.max() + 1, PJ=PJ, log=log)
J.save(a.out, F2b, Wb, used, 'TE' if a.cls == 'both' else f'TE_{a.cls}', len(S))
log('genomes used:', used)
