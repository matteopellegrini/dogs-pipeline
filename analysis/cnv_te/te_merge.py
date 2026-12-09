#!/usr/bin/env python3
"""Step 2b cohort: merge per-genome TE insertion clusters (te_calls.py) into sites, genotype every genome, compare
dogs and wolves.

  te_merge.py CALL_DIR SV_DIR SV_GENOMES STEP1_QC PROJ_CSV GENES_JSON CN_DIR OUT_DIR

Sites: clusters of all genomes with the same TE class on the same chromosome whose breakpoints chain within 150 bp.
A site is kept when
  - >= 2 genomes carry it (support >= 2 reads each),
  - evidence comes from both sides of the insertion across carriers (L or SL reads AND R or SR reads),
  - fewer than half of the carriers' clusters sit next to a reference copy of the same class (refnear),
  - the breakpoints of all clusters span <= 1 kb,
  - the cohort-median copy number at the site (gene_cn.py bin_median.npz, dogs) is 1-3: collapsed repeats and
    assembly gaps make discordant pairs pile up there,
  - it is on an autosome.
Genotype per genome: 1 = carrier (>= 2 supporting reads), 0 = no read (and the genome is usable: mapped depth >= 5x,
local CN >= 0.5 from cn1k), NA = one read (ambiguous) or not usable. Frequencies per kind; Fisher dog vs wolf.
Writes OUT/te_sites.tsv.gz, te_genotypes.npz, te_burden.tsv, summary.txt.
"""
import collections, glob, gzip, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
import sv_labels

CALL, SV, GEN, S1, PROJ, GENES, CND, OUT = sys.argv[1:9]
os.makedirs(OUT, exist_ok=True)
log = lambda *a: print(*a, file=sys.stderr, flush=True)
LINK, MAXSPAN, MINDEPTH, MINSUP = 150, 1000, 5.0, 2
AUTO = {f'chr{i}' for i in range(1, 39)}
KINDS = ['dog', 'village', 'dingo', 'wolf', 'jp_wolf', 'wolfdog', 'coyote']

meta = sv_labels.load(GEN, S1, PROJ, SV)
files = sorted(glob.glob(f'{CALL}/*.te.tsv.gz'))
ids = [os.path.basename(f).split('.')[0] for f in files]
ids = [b for b in ids if b in meta]
gi = {b: i for i, b in enumerate(ids)}
G = len(ids)
kind = np.array([meta[b]['kind'] for b in ids])
depth = np.array([meta[b]['depth'] for b in ids])
log(f'{G} genomes with calls')

# ---- load clusters --------------------------------------------------------------------------------------------------
parts = []
for b in ids:
    d = pd.read_csv(f'{CALL}/{b}.te.tsv.gz', sep='\t', dtype={'chrom': str, 'te': str})
    d = d[d.chrom.isin(AUTO) & (d.nL + d.nR + d.nSL + d.nSR >= MINSUP)]    # single-read clusters: second pass below
    d = d.astype({'bp': np.int32, 'nL': np.int16, 'nR': np.int16, 'nSL': np.int16, 'nSR': np.int16,
                  'span': np.int32, 'refnear': np.int8})
    d['g'] = np.int16(gi[b])
    parts.append(d)
C = pd.concat(parts, ignore_index=True)
C['sup'] = C.nL + C.nR + C.nSL + C.nSR
C['left'] = C.nL + C.nSL
C['right'] = C.nR + C.nSR
log(f'{len(C)} clusters with >= {MINSUP} reads; per genome median {C.groupby("g").size().median():.0f}')

# ---- chain into sites -----------------------------------------------------------------------------------------------
C = C.sort_values(['chrom', 'te', 'bp']).reset_index(drop=True)
new = (C.chrom != C.chrom.shift()) | (C.te != C.te.shift()) | (C.bp - C.bp.shift() > LINK)
C['site'] = np.cumsum(new.values) - 1
S = C.groupby('site').agg(chrom=('chrom', 'first'), te=('te', 'first'), bp=('bp', 'median'),
                          lo=('bp', 'min'), hi=('bp', 'max'), n_clusters=('g', 'size'))
S['bp'] = S.bp.astype(int)
S['span'] = S.hi - S.lo
# per site x genome support (sum when one genome has two clusters in a site)
SG = C.groupby(['site', 'g']).agg(sup=('sup', 'sum'), left=('left', 'sum'), right=('right', 'sum'),
                                  refnear=('refnear', 'max')).reset_index()
car = SG[SG.sup >= MINSUP]
S['n_carriers'] = car.groupby('site').size().reindex(S.index, fill_value=0)
S['left'] = car.groupby('site').left.sum().reindex(S.index, fill_value=0)
S['right'] = car.groupby('site').right.sum().reindex(S.index, fill_value=0)
S['refnear_frac'] = car.groupby('site').refnear.mean().reindex(S.index, fill_value=1.0)
log(f'{len(S)} raw sites, {int((S.n_carriers >= 2).sum())} with >= 2 carriers')

# ---- copy-number context from gene_cn.py ----------------------------------------------------------------------------
bmz = np.load(f'{CND}/bin_median.npz', allow_pickle=True)
bchrom, bstart, bdog = bmz['chrom'], bmz['start'], bmz['DOG']
off = {}
for c in pd.unique(bchrom):
    w = np.flatnonzero(bchrom == c)
    off[c] = w[0]
bin_of = np.array([off[c] + bp // 1000 for c, bp in zip(S.chrom, S.bp)])
S['cohort_cn'] = bdog[bin_of].round(2)

flt = {
    '>=2 carriers': S.n_carriers >= 2,
    'both sides': (S.left > 0) & (S.right > 0),
    'not next to ref copy': S.refnear_frac < 0.5,
    'span <= 1 kb': S.span <= MAXSPAN,
    'cohort CN 1-3': S.cohort_cn.between(1, 3),
}
keep = np.ones(len(S), bool)
fl = []
for k, m in flt.items():
    keep &= m.values
    fl.append(f'  after {k}: {keep.sum()}')
S = S[keep].copy()
log('\n'.join(fl))

# ---- genotypes ------------------------------------------------------------------------------------------------------
sid = {s: i for i, s in enumerate(S.index)}
N = len(S)
GT = np.zeros((N, G), np.int8)                                   # 0 absent, 1 carrier, -1 NA
sub = SG[SG.site.isin(sid)]
r = sub.site.map(sid).values
GT[r[sub.sup.values >= MINSUP], sub.g.values[sub.sup.values >= MINSUP]] = 1
# second pass: a single supporting read at a site makes that genome NA there rather than absent
win = {}
for i, (c, t, lo, hi) in enumerate(zip(S.chrom, S.te, S.lo, S.hi)):
    win.setdefault((c, t), []).append((lo - LINK, hi + LINK, i))
win = {k: (np.array([w[0] for w in v]), np.array([w[1] for w in v]), np.array([w[2] for w in v])) for k, v in win.items()}
for b in ids:
    j = gi[b]
    d = pd.read_csv(f'{CALL}/{b}.te.tsv.gz', sep='\t', dtype={'chrom': str, 'te': str})
    d = d[d.chrom.isin(AUTO) & (d.nL + d.nR + d.nSL + d.nSR == 1)]
    for (c, t), x in d.groupby(['chrom', 'te']):
        if (c, t) not in win:
            continue
        lo, hi, si = win[(c, t)]
        k = np.searchsorted(lo, x.bp.values, 'right') - 1
        ok = (k >= 0) & (x.bp.values <= hi[np.maximum(k, 0)])
        rows = si[k[ok]]
        GT[rows[GT[rows, j] == 0], j] = -1
usable = depth >= MINDEPTH
GT[:, ~usable] = -1
# local coverage: genome's CN at the site bin (cn1k)
q = pd.read_csv(f'{CND}/genomes.tsv', sep='\t')
cn = np.memmap(f'{CND}/cn1k.f16', np.float16, 'r', shape=(len(q), len(bchrom)))
ci = {b: i for i, b in enumerate(q.biosample)}
sb = bin_of[keep]
for j, b in enumerate(ids):
    if b in ci:
        loc = np.asarray(cn[ci[b], sb], np.float32)
        lo = (loc < 0.5) | np.isnan(loc)
        GT[lo & (GT[:, j] == 0), j] = -1
    else:
        GT[GT[:, j] == 0, j] = -1
np.savez_compressed(f'{OUT}/te_genotypes.npz', gt=GT, ids=np.array(ids), site=np.array(S.index))


def freq(mask):
    g = GT[:, mask]
    n = (g >= 0).sum(1)
    k = (g == 1).sum(1)
    return k, n


for k in KINDS:
    a, n = freq(kind == k)
    S[f'n_{k}'] = n
    S[f'f_{k}'] = np.where(n > 0, a / np.maximum(n, 1), np.nan).round(3)
dogm = np.isin(kind, ['dog', 'village'])
ad, nd = freq(dogm)
aw, nw = freq(kind == 'wolf')
S['n_DOG'] = nd
S['f_DOG'] = np.where(nd > 0, ad / np.maximum(nd, 1), np.nan).round(3)
S['p_dog_wolf'] = [fisher_exact([[x, y - x], [u, v - u]])[1] if y and v else np.nan
                   for x, y, u, v in zip(ad, nd, aw, nw)]

# genes
genes = json.load(open(GENES))
gidx = {}
for c, L in genes.items():
    L = sorted(L, key=lambda g: g['start'])
    gidx['chr' + c] = (np.array([g['start'] for g in L]), np.array([g['end'] for g in L]), [g['name'] for g in L])


def gene_at(c, p):
    if c not in gidx:
        return ''
    s, e, n = gidx[c]
    i = np.searchsorted(s, p, 'right')
    hits = [n[j] for j in range(max(0, i - 50), i) if e[j] >= p]
    return ','.join(hits[:3])


S['gene'] = [gene_at(c, p) for c, p in zip(S.chrom, S.bp)]
S.drop(columns=['lo', 'hi']).to_csv(f'{OUT}/te_sites.tsv.gz', sep='\t', compression='gzip')

# ---- burden per genome ----------------------------------------------------------------------------------------------
teS = S.te.values
bur = []
for j, b in enumerate(ids):
    row = dict(biosample=b, kind=kind[j], group=meta[b]['group'], depth=depth[j], usable=int(usable[j]))
    for t in ['SINEC', 'L1', 'ERV', 'SINE', 'LINE', 'LTR', 'DNA']:
        row[t] = int(((GT[:, j] == 1) & (teS == t)).sum())
    row['called'] = int((GT[:, j] >= 0).sum())
    bur.append(row)
bur = pd.DataFrame(bur)
bur.to_csv(f'{OUT}/te_burden.tsv', sep='\t', index=False)

# ---- summary --------------------------------------------------------------------------------------------------------
L = [f'{G} genomes ({int(usable.sum())} with mapped depth >= {MINDEPTH}x); {len(C)} clusters -> sites:'] + fl
L.append('\nsites per TE class: ' + ', '.join(f'{t} {n}' for t, n in S.te.value_counts().items()))
u = bur[bur.usable == 1]
L.append('\nnon-reference insertions carried per genome, median by kind (usable genomes):')
L.append(u.groupby('kind')[['SINEC', 'L1', 'ERV', 'SINE', 'DNA', 'depth']].median().round(1).to_string())
L.append('\nSINEC carried vs depth (Spearman rho, usable genomes): '
         f"{u[['SINEC', 'depth']].corr('spearman').iloc[0, 1]:.2f}")
both = (nd >= 30) & (nw >= 30)
L.append(f'\nsites called in >= 30 dogs and >= 30 wolves: {int(both.sum())}')
fD, fW = S.f_DOG.values, S.f_wolf.values
for lab, m in [('dog-only (dogs >= 5%, wolves 0)', both & (fD >= 0.05) & (fW == 0)),
               ('wolf-only (wolves >= 5%, dogs 0)', both & (fW >= 0.05) & (fD == 0)),
               ('shared (both >= 5%)', both & (fD >= 0.05) & (fW >= 0.05)),
               ('common in dogs, rare in wolves (dogs >= 50%, wolves <= 5%)', both & (fD >= 0.5) & (fW <= 0.05)),
               ('common in wolves, rare in dogs (wolves >= 50%, dogs <= 5%)', both & (fW >= 0.5) & (fD <= 0.05))]:
    L.append(f'  {lab}: {int(m.sum())}   by class: ' +
             ', '.join(f'{t} {n}' for t, n in S[m].te.value_counts().items()))
fc = S.f_coyote.values
L.append('\nof the dog-common/wolf-rare sites, also in coyotes (would be old polymorphism lost in wolves): '
         f'{int((both & (fD >= 0.5) & (fW <= 0.05) & (fc > 0)).sum())}')
top = S[both].sort_values('p_dog_wolf').head(30)
cols = ['chrom', 'bp', 'te', 'f_DOG', 'f_wolf', 'f_dingo', 'f_coyote', 'f_jp_wolf', 'n_DOG', 'n_wolf', 'p_dog_wolf', 'gene']
L.append('\nstrongest dog-vs-wolf frequency differences:')
L.append(top[[c for c in cols if c in top]].to_string())
open(f'{OUT}/summary.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
