#!/usr/bin/env python3
"""Wild-canid allele counts at the breed panel's sites, oriented to the panel's a1 allele.

    wild_at_panel.py X_DIR GROUPS_IN.tsv PANEL_SITES.tsv REF.fa OUT.npz

X_DIR = wolf_extract npz per chromosome (pos, tv, ids, G = pseudo-haploid alt allele 0/1, -1 missing).
GROUPS_IN.tsv = id<TAB>wgroup.  Output: groups, A1[site, group] (a1 allele count), N[site, group],
tv[site] (transversion), in PANEL_SITES order (sites not in X_DIR or with alleles not matching the
reference get N = 0).
"""
import glob, os, sys
import numpy as np

XDIR, GTAB, SITES, REF, OUT = sys.argv[1:6]
fai = {}
for l in open(REF + '.fai'):
    c, ln, off, lb, lby = l.split('\t')[:5]
    fai[c] = (int(ln), int(off), int(lb), int(lby))
fh = open(REF, 'rb')
def base(c, p):
    ln, off, lb, lby = fai[c]
    i = p - 1
    fh.seek(off + (i // lb) * lby + i % lb)
    return fh.read(1).decode().upper()

grp = {}
for l in open(GTAB):
    x = l.rstrip('\n').split('\t')
    if len(x) > 1 and x[0] != 'id' and x[1] not in ('', '-'):
        grp[x[0]] = x[1]
chrom, pos, a1, a2 = [], [], [], []
for l in open(SITES):
    x = l.rstrip('\n').split('\t')
    if x[0] == 'chrom':
        continue
    chrom.append(x[0]); pos.append(int(x[1])); a1.append(x[2]); a2.append(x[3])
S = len(pos); pos = np.array(pos)
groups = None
A1 = N = None
tvs = np.zeros(S, bool)
byc = {}
for i, c in enumerate(chrom):
    byc.setdefault(c, []).append(i)
for f in sorted(glob.glob(f'{XDIR}/chr*.npz')):
    c = os.path.basename(f)[:-4]
    if c not in byc:
        continue
    z = np.load(f)
    if groups is None:
        ids = list(z['ids'])
        groups = sorted({grp[i] for i in ids if i in grp})
        cols = {g: [j for j, i in enumerate(ids) if grp.get(i) == g] for g in groups}
        A1 = np.zeros((S, len(groups)), np.int32); N = np.zeros((S, len(groups)), np.int32)
    idx = np.array(byc[c]); zp = z['pos']
    k = np.searchsorted(zp, pos[idx]); k = np.clip(k, 0, len(zp) - 1)
    hit = zp[k] == pos[idx]
    G = z['G']
    nk = 0
    for si, ki in zip(idx[hit], k[hit]):
        r = base(c, int(pos[si]))
        if r == a1[si]:
            flip = True        # G counts alt = a2 -> a1 count = 1 - G
        elif r == a2[si]:
            flip = False       # alt = a1
        else:
            continue
        row = G[ki]
        for gj, g in enumerate(groups):
            x = row[cols[g]]; m = x >= 0
            n = int(m.sum())
            if n:
                alt = int(x[m].sum())
                A1[si, gj] = (n - alt) if flip else alt
                N[si, gj] = n
        tvs[si] = bool(z['tv'][ki]); nk += 1
    print(f'{c}: {nk} of {len(idx)} panel sites', file=sys.stderr, flush=True)
np.savez_compressed(OUT, groups=np.array(groups), A1=A1, N=N, tv=tvs,
                    n_ind=np.array([len(cols[g]) for g in groups]))
print('groups', groups, file=sys.stderr)
