#!/usr/bin/env python3
"""Copy-number block f2 for the joint graph, from the step-1b 100 kb panel-depth copy numbers (cnv_te/cnv_analyze.py).

    cnv_f2.py STEP1B_DIR OUT.npz [--min-poly 0.02] [--block 5e6]

Marker = one 100 kb bin; statistic = population mean copy number (clipped to 0-6).  Mean copy number is a linear
function of the frequencies of the variants underneath, so f2/f3/f4 of population means obey the same admixture
algebra as allele frequencies.  f2 per bin = (ma - mb)^2 - va/na - vb/nb.  Bins: autosomes, outside the chr8 IGH
stretch (74-76.5 Mb, known artefact), where some sample group (dog, village, wolf, dingo, coyote in bin_stats) has
>= --min-poly genomes with a deletion or duplication.  Genomes: good == 1 in genome_qc.tsv, same populations as
cnv_on_tree.py.  Shared sequencing projects are separated per pair (jg_common.owner_masks).
"""
import argparse, csv, gzip, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import jg_common as J

ap = argparse.ArgumentParser()
ap.add_argument('s1'); ap.add_argument('out')
ap.add_argument('--min-poly', type=float, default=0.02); ap.add_argument('--block', type=float, default=5e6)
a = ap.parse_args()
log = lambda *x: print(*x, file=sys.stderr, flush=True)

NOT_WEST = re.compile(r'HUSKY|SAMOYED|MALAMUTE|GREENLAND|ESKIMO|AKITA|SHIBA|CHOW|SHAR_PEI|JINDO|KAI|KISHU|SHIKOKU|HOKKAIDO|'
                      r'TIBET|LHASA|SHIH_TZU|PEKING|JAPANESE|CHIN$|THAI|SINGING|DINGO|BASENJI|SALUKI|AFGHAN|SLOUGHI|AZAWAKH|'
                      r'CANAAN|VILLAGE|CHINESE|KOREAN|PHU_QUOC|TAIWAN|LAIKA|YAKUT|CHUKOTKA|NENETS|KARELIAN_BEAR|'
                      r'GERMAN_SHEPHERD|WHITE_SWISS_SHEPHERD')


def sub_of(k, g):
    if k in ('wolf', 'coyote', 'dingo'):
        return {'coyote': 'COYOTE', 'dingo': 'DINGO'}.get(k, g)
    if k == 'village':
        return J.village_sub(g)
    if k == 'dog':
        if g in J.ARCTIC_BREEDS:
            return 'ARCTIC'
        return None if NOT_WEST.search(g) else 'WEST'
    return None


qc = {r['biosample']: r for r in csv.DictReader(open(f'{a.s1}/genome_qc.tsv'), delimiter='\t')}
z = np.load(f'{a.s1}/cn100k.npz', allow_pickle=True)
ids = [str(x) for x in z['ids']]; CN = z['CN']
if CN.shape[0] != len(ids):
    CN = CN.T
chrom = np.array([int(str(x).replace('chr', '')) if str(x).replace('chr', '').isdigit() else 0 for x in z['chrom']])
bstart = z['bin'].astype(np.int64)
if bstart.max() < 1e6:
    bstart = bstart * 100_000

# polymorphic bins from bin_stats
poly = {}
with gzip.open(f'{a.s1}/bin_stats.tsv.gz', 'rt') as h:
    for r in csv.DictReader(h, delimiter='\t'):
        m = max(float(r[f'{t}_{k}']) for t in ('del', 'dup') for k in ('dog', 'village', 'wolf', 'dingo', 'coyote')
                if r.get(f'{t}_{k}') not in (None, '', 'nan'))
        poly[(int(r['chrom'].replace('chr', '')) if r['chrom'].replace('chr', '').isdigit() else 0, int(r['start']))] = m
sel = np.array([(1 <= c <= 38) and not (c == 8 and 74_000_000 <= s < 76_500_000) and poly.get((c, s), 0) >= a.min_poly
                for c, s in zip(chrom, bstart)])
log(f'{sel.sum()} of {len(sel)} bins used (min_poly {a.min_poly})')

subs = {}
for j, i in enumerate(ids):
    r = qc.get(i)
    if r and r['good'] == '1':
        s = sub_of(r['kind'], r['group'])
        if s:
            subs[j] = s
rows = np.array(sorted(subs))
X = np.clip(CN[rows][:, sel].astype(np.float32), 0, 6)
del CN
allsub = {s for p in J.POPS for s in J.SUB[p]}
lab = np.array([subs[j] for j in rows])
members = {s: lab == s for s in allsub if (lab == s).any()}
log('genomes per sub-population:', {s: int(m.sum()) for s, m in members.items()})
projs = sorted({qc[ids[j]]['project'] or 'UNKNOWN' for j in rows})
pidx = {p: k for k, p in enumerate(projs)}
PJ = np.zeros((len(rows), len(projs)), bool)
for k, j in enumerate(rows):
    PJ[k, pidx[qc[ids[j]]['project'] or 'UNKNOWN']] = True


def stat(m):
    Y = X[m]
    n = np.isfinite(Y).sum(0)
    with np.errstate(invalid='ignore', divide='ignore'):
        mu = np.nanmean(Y, 0); v = np.nanvar(Y, 0, ddof=1)
    mu[n < 2] = np.nan
    return mu.astype(float), (v / n).astype(float), int(m.sum())


c, s = chrom[sel], bstart[sel]
_, bi = np.unique(c * 1000 + (s // a.block).astype(int), return_inverse=True)
F2b, Wb, used = J.build(stat, members, bi, bi.max() + 1, PJ=PJ, log=log)
J.save(a.out, F2b, Wb, used, 'CNV', int(sel.sum()))
log('genomes used:', used)
