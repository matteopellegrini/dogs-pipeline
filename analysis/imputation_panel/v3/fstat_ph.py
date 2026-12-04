#!/usr/bin/env python3
"""D / f4 statistics on single-allele (pseudo-haploid) calls at the panel sites, to test a low-coverage genome for dog DNA.

    fstat_ph.py SITES_DIR SAMPLES.tsv OUT_PREFIX [--seed 1] [--block 5000000] [--chroms chr1,chr2] [--jw-tests]

SAMPLES.tsv: id <tab> role <tab> kind <tab> path
  role  test | jw | dog | out          (tests are scored against every jw reference except themselves)
  kind  ph    pseudohaploid.py output (OUT/<id>.ph.tsv.gz: #CHROM POS REF ALT allele DP TV), used as is
        gt    sra_panel <id>.panel_sites.bcf: one allele drawn per site from the diploid call (DP >= 5)
        err:<SRC_ID>:<rate>   a copy of another sample's alleles with that fraction flipped at random (read-error calibration)
Every individual contributes ONE allele per site, so diploid references and single-read genomes are treated alike.

Statistics (alleles 0/1 at biallelic panel sites; outgroup allele taken as ancestral):
  D(J, T; Dg, O) = (ABBA - BABA) / (ABBA + BABA); ABBA = T and Dg share the allele O lacks, J has O's allele.
    D > 0: T shares more with the dog than the clean Japanese wolf J does (dog DNA in T, or T differs from J otherwise).
  alpha = f4(J, T; Dg, O) / f4(J, Dg2; Dg, O), f4 = (ABBA - BABA) per site: the dog share of T if T = (1-a) wolf + a dog
    (Dg2 another dog standing in for the contaminating dog).
Standard errors: delete-one block jackknife over BLOCK-bp blocks. Reported for all sites and transversions only
(post-mortem damage is C->T / G->A, i.e. transitions).
Outputs: OUT_PREFIX.D.tsv (per quadruple), OUT_PREFIX.summary.tsv (per test: mean over J, Dg, O + pooled jackknife).
"""
import gzip, io, os, subprocess, sys
from collections import defaultdict
import numpy as np
import pandas as pd

SITES, SAMPLES, OUT = sys.argv[1:4]
args = sys.argv[4:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
SEED = opt('--seed', 1); BLOCK = opt('--block', 5_000_000)
BCF = '/u/project/pellegrini/gkislik/dogs/envs/genomics/bin/bcftools'
CHROMS = opt('--chroms', ','.join(f'chr{i}' for i in range(1, 39))).split(',')
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}

samples = [l.rstrip('\n').split('\t') for l in open(SAMPLES) if l.strip() and not l.startswith('#')]
role = {s[0]: s[1] for s in samples}
ids = [s[0] for s in samples]
by_role = defaultdict(list)
for s in samples:
    by_role[s[1]].append(s[0])
jws, dogs, outs = by_role['jw'], by_role['dog'], by_role['out']
tests = by_role['test'] + (jws if '--jw-tests' in args else [])   # --jw-tests: each clean wolf vs the others (expected spread)
# a reference Japanese wolf can also be a test (each clean wolf against the others = the spread to expect)
src = {s[0]: s[2].split(':')[1] for s in samples if s[2].startswith('err:')}   # an error copy is never scored against its source
quads = [(j, t, d, o) for t in tests for j in jws if j not in (t, src.get(t)) for d in dogs for o in outs]
dens = sorted({(j, d2, d, o) for j, t, d, o in quads for d2 in dogs if d2 != d})

# pseudo-haploid files, bucketed by chromosome once
ph = {}
for sid, r, kind, path in samples:
    if kind != 'ph':
        continue
    d = defaultdict(lambda: ([], []))
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line[0] == '#':
                continue
            c, pos, ref, alt, a = line.split('\t')[:5]
            d[c][0].append(int(pos)); d[c][1].append(int(a))
    ph[sid] = {c: (np.array(p), np.array(a, np.int8)) for c, (p, a) in d.items()}
    print(f'loaded {sid}: {sum(len(v[0]) for v in ph[sid].values())} sites', file=sys.stderr, flush=True)

acc = defaultdict(lambda: defaultdict(lambda: np.zeros(3)))   # (stat key, tv) -> block -> [ABBA, BABA, n]
for ci, c in enumerate(CHROMS):
    pos, tv = [], []
    with gzip.open(f'{SITES}/{c}.tsv.gz', 'rt') as f:
        refalt = []
        for line in f:
            x = line.rstrip('\n').split('\t')
            r, a = x[2].split(',')[:2]
            pos.append(int(x[1])); refalt.append((r, a)); tv.append((r, a) not in TS)
    pos = np.array(pos); tv = np.array(tv); n = len(pos)
    ref_of = np.array([ra[0] for ra in refalt]); alt_of = np.array([ra[1] for ra in refalt]); del refalt
    al = {}
    for sid, r, kind, path in samples:
        g = np.full(n, -1, np.int8)
        if kind == 'ph':
            if c in ph[sid]:
                p, a = ph[sid][c]
                i = np.searchsorted(pos, p); ok = (i < n) & (pos[np.minimum(i, n - 1)] == p)
                g[i[ok]] = a[ok]
        elif kind == 'gt':
            rng = np.random.default_rng([SEED, ci, ids.index(sid)])
            q = subprocess.run([BCF, 'query', '-r', c, '-i', 'FMT/DP>=5', '-f', '%POS\t%REF\t%ALT\t[%GT]\n', path],
                               capture_output=True, text=True, check=True).stdout
            df = pd.read_csv(io.StringIO(q), sep='\t', names=['pos', 'ref', 'alt', 'gt'], dtype={'pos': np.int64, 'ref': str, 'alt': str, 'gt': str})
            pp = df['pos'].to_numpy(); gt = df['gt'].str.replace('|', '/', regex=False).to_numpy()
            i = np.searchsorted(pos, pp); ok = (i < n) & (pos[np.minimum(i, n - 1)] == pp)
            i = np.where(ok, i, 0)
            ok &= df['ref'].to_numpy() == ref_of[i]
            alt1 = df['alt'].str.split(',').str[0].to_numpy()
            altok = alt1 == alt_of[i]
            coin = rng.integers(0, 2, len(pp)).astype(np.int8)
            h0 = ok & (gt == '0/0'); h1 = ok & altok & (gt == '1/1'); het = ok & altok & ((gt == '0/1') | (gt == '1/0'))
            g[i[h0]] = 0; g[i[h1]] = 1; g[i[het]] = coin[het]
        al[sid] = g
    for sid, r, kind, path in samples:                          # simulated read errors on a copy of another sample
        if kind.startswith('err:'):
            _, src, rate = kind.split(':')
            rng = np.random.default_rng([SEED, ci, 99, ids.index(sid)])
            g = al[src].copy(); flip = (g >= 0) & (rng.random(n) < float(rate)); g[flip] = 1 - g[flip]
            al[sid] = g
    blk = ci * 1000 + pos // BLOCK

    def count(key, h1, h2, h3, o):
        a1, a2, a3, a4 = al[h1], al[h2], al[h3], al[o]
        m = (a1 >= 0) & (a2 >= 0) & (a3 >= 0) & (a4 >= 0)
        abba = m & (a1 == a4) & (a2 == a3) & (a2 != a4)
        baba = m & (a2 == a4) & (a1 == a3) & (a1 != a4)
        for t_, sel in ((0, m), (1, m & tv)):
            b = blk[sel]
            ub, inv = np.unique(b, return_inverse=True)
            A = np.bincount(inv, abba[sel].astype(float), len(ub)); B = np.bincount(inv, baba[sel].astype(float), len(ub))
            N = np.bincount(inv, minlength=len(ub)).astype(float)
            d = acc[(key, t_)]
            for k, bb in enumerate(ub):
                d[bb] += (A[k], B[k], N[k])

    for q in quads:
        count(('D',) + q, *q)
    for j, d2, d, o in dens:
        count(('F4den', j, d2, d, o), j, d2, d, o)
    print(f'{c} done ({n} sites)', file=sys.stderr, flush=True)


def jack(blocks, fn):
    """block jackknife: estimate and SE of fn(total counts)."""
    keys = list(blocks); tot = sum(blocks[k] for k in keys)
    est = fn(tot); g = len(keys)
    reps = np.array([fn(tot - blocks[k]) for k in keys])
    se = np.sqrt((g - 1) / g * ((reps - reps.mean()) ** 2).sum())
    return est, se


Dfn = lambda v: (v[0] - v[1]) / max(v[0] + v[1], 1)
f4fn = lambda v: (v[0] - v[1]) / max(v[2], 1)
with open(f'{OUT}.D.tsv', 'w') as w:
    w.write('test\tjw\tdog\tout\tsites\tD\tZ\tD_tv\tZ_tv\talpha\talpha_se\talpha_tv\talpha_tv_se\n')
    rows = []
    for j, t, d, o in quads:
        r = {}
        for tv_ in (0, 1):
            bl = acc[(('D', j, t, d, o), tv_)]
            D, se = jack(bl, Dfn)
            # alpha against every other dog as the stand-in contaminant, averaged
            als = []
            for d2 in dogs:
                if d2 == d:
                    continue
                den = acc[(('F4den', j, d2, d, o), tv_)]
                both = {k: np.concatenate([bl[k], den.get(k, np.zeros(3))]) for k in bl}
                als.append(jack(both, lambda v: f4fn(v[:3]) / f4fn(v[3:]) if f4fn(v[3:]) else np.nan))
            a = np.nanmean([x[0] for x in als]); ase = np.nanmean([x[1] for x in als])
            r[tv_] = (D, se, a, ase, int(sum(v[2] for v in bl.values())))
        rows.append((t, j, d, o, r))
        w.write(f'{t}\t{j}\t{d}\t{o}\t{r[0][4]}\t{r[0][0]:.4f}\t{r[0][0] / r[0][1] if r[0][1] else 0:.2f}\t'
                f'{r[1][0]:.4f}\t{r[1][0] / r[1][1] if r[1][1] else 0:.2f}\t{r[0][2]:.4f}\t{r[0][3]:.4f}\t{r[1][2]:.4f}\t{r[1][3]:.4f}\n')
with open(f'{OUT}.summary.tsv', 'w') as w:
    w.write('test\tquads\tD_mean\tD_min\tD_max\tZ_mean\tD_tv_mean\tZ_tv_mean\talpha_mean\talpha_tv_mean\n')
    for t in tests:
        rr = [x[4] for x in rows if x[0] == t]
        D = [x[0][0] for x in rr]; Z = [x[0][0] / x[0][1] for x in rr if x[0][1]]
        Dt = [x[1][0] for x in rr]; Zt = [x[1][0] / x[1][1] for x in rr if x[1][1]]
        line = (f'{t}\t{len(rr)}\t{np.mean(D):.4f}\t{min(D):.4f}\t{max(D):.4f}\t{np.mean(Z):.2f}\t{np.mean(Dt):.4f}\t'
                f'{np.mean(Zt):.2f}\t{np.nanmean([x[0][2] for x in rr]):.4f}\t{np.nanmean([x[1][2] for x in rr]):.4f}')
        w.write(line + '\n'); print(line)
print('FSTAT-DONE')
