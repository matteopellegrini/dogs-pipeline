#!/usr/bin/env python3
"""Genome-wide population branch statistic (PBS) scan: which windows changed most on the dog branch (or dingo,
West, East, Arctic ...) since the split from wolves, with coyote as the outgroup.  Used to rank AMY2B and SI
(and the other starch genes) against the genome-wide distribution.

    pbs_scan.py X_DIR GROUPS.tsv POLES.tsv OUT_PREFIX [--exclude ID,...] [--win 50000] [--step 25000]

Input = wolf_extract.py npz files (one allele per wild genome per site; Dog10K dogs as allele counts per breed group).
Populations
  WOLF    Eurasian wolf groups (not North America: coyote admixture; not Japan: museum genomes), each group weighted
          equally in the allele frequency
  COYOTE  outgroup
  focal   DOG (all Dog10K breed + village groups), the Dog10K poles in POLES.tsv (WEST, EAST, ARCTIC, ...) and DINGO
PBS_focal = (T(F,W) + T(F,C) - T(W,C)) / 2, T = -log(1 - Fst), Hudson Fst per window as ratio of sums with the
sample-size correction.  Also DOGvDINGO: PBS of DOG against DINGO and WOLF (change in dogs after the dingo split).
Outputs OUT.windows.tsv.gz (every window, every statistic) and OUT.genes.tsv (best window per gene of interest,
with genome-wide percentile and z) and OUT.top.tsv (top windows per statistic, merged into regions, with genes).
"""
import glob, gzip, json, os, sys
import numpy as np
import pandas as pd

XDIR, TAB, POLES, OUT = sys.argv[1:5]
args = sys.argv[5:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
EXCL = set(filter(None, opt('--exclude', '').split(',')))
WIN = opt('--win', 50000); STEP = opt('--step', 25000)
GENES_JSON = opt('--genes', 'reference_json/genes_canFam4.json')
log = lambda *a: print(*a, file=sys.stderr, flush=True)
WOLF_GROUPS = ['FINLAND', 'SCANDINAVIA', 'RUSSIA', 'E_EUROPE', 'IBERIA', 'ITALY', 'GREECE', 'SICILY', 'MIDDLE_EAST',
               'IRAN', 'C_ASIA', 'CHINA', 'PAKISTAN', 'INDIA']
# genes of interest: name -> (chrom, start, end).  AMY2B is not named in the gene table: tandem unit from step 2.
GOI = {'AMY2B': (6, 47375000, 47391000), 'SI': (34, 30511625, 30599118), 'MGAM': (16, 6909414, 6983903),
       'MGAM2': (16, 6819517, 6899621), 'SLC5A1': (26, 25294732, 25368002), 'SLC2A2': (34, 35627100, 35655785),
       'RNPC3': (6, 47454761, 47482210)}
FLANK = 100000

gmap = {}
for l in open(TAB):
    x = l.rstrip('\n').split('\t')
    if not l.startswith(('#', 'id\t')) and len(x) > 1 and x[1] not in ('', '-') and x[0] not in EXCL:
        gmap[x[0]] = x[1]
pole = {}
for l in open(POLES):
    x = l.rstrip('\n').split('\t')
    if not l.startswith('#') and len(x) > 1 and x[1] != 'DINGO':
        pole[x[0]] = x[1]


def hudson(p1, n1, p2, n2):
    """per-site Hudson numerator and denominator (n = called alleles); sites with n < 2 give 0/0"""
    ok = (n1 >= 2) & (n2 >= 2)
    a = np.where(ok, n1 - 1, 1); b = np.where(ok, n2 - 1, 1)
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / a - p2 * (1 - p2) / b
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return np.where(ok, num, 0.0), np.where(ok, den, 0.0)


files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
rows = []; setup = None
for f in files:
    ch = int(os.path.basename(f)[3:-4])
    z = np.load(f); G = z['G']; pos = z['pos'].astype(np.int64)
    if setup is None:
        ids = list(z['ids']); col = {i: j for j, i in enumerate(ids)}
        wcols = {g: [col[i] for i, gg in gmap.items() if gg == g and i in col] for g in WOLF_GROUPS}
        wcols = {g: c for g, c in wcols.items() if len(c) >= 2}
        ccols = [col[i] for i, g in gmap.items() if g == 'COYOTE' and i in col]
        dcols = [col[i] for i, g in gmap.items() if g == 'DINGO' and i in col]
        dg = list(z['dog_groups'])
        dog_all = [k for k, c in enumerate(dg)]
        poles = {}
        for k, c in enumerate(dg):
            if c in pole:
                poles.setdefault(pole[c], []).append(k)
        log('wolf groups:', {g: len(c) for g, c in wcols.items()}, 'coyote', len(ccols), 'dingo', len(dcols))
        log('Dog10K groups:', len(dg), ' poles:', {p: len(k) for p, k in poles.items()})
        log('Dog10K group codes:', ' '.join(dg))
        setup = True

    def wild(cols):
        g = G[:, cols]; called = g >= 0
        n = called.sum(1).astype(float); ac = np.where(called, g, 0).sum(1).astype(float)
        return np.where(n > 0, ac / np.maximum(n, 1), 0.0), n

    def dog(ks):
        ac = (z['dogA_ac'][:, ks].astype(float).sum(1) + z['dogB_ac'][:, ks].astype(float).sum(1))
        an = (z['dogA_an'][:, ks].astype(float).sum(1) + z['dogB_an'][:, ks].astype(float).sum(1))
        return np.where(an > 0, ac / np.maximum(an, 1), 0.0), an

    # wolf: equal weight per group
    ps, ns = zip(*[wild(c) for c in wcols.values()])
    P = np.vstack(ps); N = np.vstack(ns); has = N >= 2
    pw = np.where(has.sum(0) >= 5, (P * has).sum(0) / np.maximum(has.sum(0), 1), 0.0)
    nw = np.where(has.sum(0) >= 5, N.sum(0), 0.0)
    pc, nc = wild(ccols)
    foc = {'DOG': dog(dog_all), 'DINGO': wild(dcols)}
    for p, ks in poles.items():
        foc[p] = dog(ks)
    # 25 kb bins; windows = 2 adjacent bins
    b = pos // STEP; nb = int(b.max()) + 2
    acc = {}

    def binsum(v):
        return np.bincount(b, weights=v, minlength=nb)

    nwc, dwc = hudson(pw, nw, pc, nc)
    acc['W_C'] = (binsum(nwc), binsum(dwc))
    for k, (pf, nf) in foc.items():
        for other, (po, no) in (('W', (pw, nw)), ('C', (pc, nc))):
            nn, dd = hudson(pf, nf, po, no)
            acc[f'{k}_{other}'] = (binsum(nn), binsum(dd))
    pdg, ndg = foc['DINGO']; pdo, ndo = foc['DOG']
    nn, dd = hudson(pdo, ndo, pdg, ndg); acc['DOG_DINGO'] = (binsum(nn), binsum(dd))
    nn, dd = hudson(pdg, ndg, pw, nw); acc['DINGO_W'] = (binsum(nn), binsum(dd))
    nsites = np.bincount(b, weights=((nw > 0) & (nc >= 2) & (ndo > 0)).astype(float), minlength=nb)
    # also per-window dog and wolf allele-frequency difference summary: mean |p_dog - p_wolf|
    good = (nw > 0) & (ndo > 0)
    dpw = binsum(np.where(good, np.abs(pdo - pw), 0)); ngood = binsum(good.astype(float))
    W = nb - 1
    out = {'chrom': np.full(W, ch), 'start': np.arange(W) * STEP, 'end': np.arange(W) * STEP + WIN,
           'n_sites': nsites[:-1] + nsites[1:], 'mean_absdiff_dog_wolf':
           (dpw[:-1] + dpw[1:]) / np.maximum(ngood[:-1] + ngood[1:], 1)}
    fst = {}
    for k, (nn, dd) in acc.items():
        num = nn[:-1] + nn[1:]; den = dd[:-1] + dd[1:]
        fst[k] = np.clip(np.where(den > 0, num / np.maximum(den, 1e-12), np.nan), 0, 0.999)
    T = {k: -np.log(1 - v) for k, v in fst.items()}
    for k in foc:
        out[f'PBS_{k}'] = (T[f'{k}_W'] + T[f'{k}_C'] - T['W_C']) / 2
        out[f'Fst_{k}_W'] = fst[f'{k}_W']
    out['PBS_WOLF'] = (T['DOG_W'] + T['W_C'] - T['DOG_C']) / 2
    # dog branch after the dingo split: DOG vs DINGO vs WOLF
    out['PBS_DOGvDINGO'] = (T['DOG_DINGO'] + T['DOG_W'] - T['DINGO_W']) / 2
    out['Fst_DOG_DINGO'] = fst['DOG_DINGO']
    rows.append(pd.DataFrame(out))
    log(f'chr{ch}: {len(pos)} sites, {W} windows')

df = pd.concat(rows, ignore_index=True)
df = df[df.n_sites >= 20].reset_index(drop=True)
stats = [c for c in df.columns if c.startswith('PBS_')]
for s in stats:
    v = df[s]
    df[s + '_pct'] = v.rank(pct=True) * 100
    df[s + '_z'] = (v - v.mean()) / v.std()
df.to_csv(f'{OUT}.windows.tsv.gz', sep='\t', index=False, float_format='%.5g')
log('windows kept:', len(df))

# genes of interest: best window overlapping gene +- FLANK
genes = json.load(open(GENES_JSON))
lines = []
for name, (c, s, e) in GOI.items():
    w = df[(df.chrom == c) & (df.end > s - FLANK) & (df.start < e + FLANK)]
    if not len(w):
        continue
    for st in stats:
        i = w[st].idxmax()
        lines.append({'gene': name, 'stat': st, 'chrom': c, 'gene_start': s, 'gene_end': e,
                      'best_win_start': int(df.start[i]), 'value': df[st][i], 'pct': df[st + '_pct'][i],
                      'z': df[st + '_z'][i], 'n_win': len(w), 'mean_absdiff_dog_wolf': df.mean_absdiff_dog_wolf[i]})
pd.DataFrame(lines).to_csv(f'{OUT}.genes.tsv', sep='\t', index=False, float_format='%.4g')


def genes_in(c, s, e):
    L = genes.get(str(c), [])
    return ','.join(sorted({g['name'] for g in L if g['end'] > s and g['start'] < e and not g['name'].startswith('ENSCAFG')}))[:200]


tops = []
for st in stats:
    t = df.sort_values(st, ascending=False).head(200).sort_values(['chrom', 'start'])
    # merge overlapping / adjacent windows into regions
    reg = []
    for r in t.itertuples():
        v = getattr(r, st)
        if reg and reg[-1][0] == r.chrom and r.start <= reg[-1][2]:
            reg[-1][2] = max(reg[-1][2], r.end); reg[-1][3] = max(reg[-1][3], v); reg[-1][4] += 1
        else:
            reg.append([r.chrom, r.start, r.end, v, 1])
    reg.sort(key=lambda x: -x[3])
    for k, (c, s, e, v, n) in enumerate(reg[:40]):
        tops.append({'stat': st, 'rank': k + 1, 'chrom': c, 'start': s, 'end': e, 'max': v, 'n_win': n,
                     'genes': genes_in(c, s, e)})
pd.DataFrame(tops).to_csv(f'{OUT}.top.tsv', sep='\t', index=False, float_format='%.4g')
log('PBS-DONE')
