#!/usr/bin/env python3
"""Per-breed allele counts of SRA-sequenced dogs at the wolf-screen sites (same thinning as wolf_extract.py).

    sra_breed_counts.py SITES_DIR SAMPLES.tsv CHROM OUT_DIR [--thin 3] [--seed 1] [--chunk I/N]

SAMPLES.tsv: biosample <tab> label <tab> path (sra_panel per-sample BCF, direct calls). Every dog contributes ONE allele
per site (pseudo-haploid, drawn from its call at FMT/DP >= 5), as the wild animals do, so deep and shallow genomes
weigh the same. Output OUT_DIR/<chrom>.<I>.npz: pos, labels, ac/an uint16 [sites x labels]; chunks are summed later.
"""
import gzip, io, os, subprocess, sys
import numpy as np
import pandas as pd

SITES, SAMPLES, CHROM, OUT = sys.argv[1:5]
args = sys.argv[5:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
THIN = opt('--thin', 3); SEED = opt('--seed', 1); CH = opt('--chunk', '0/1')
ci_, cn_ = map(int, CH.split('/'))
BCF = '/u/project/pellegrini/gkislik/dogs/envs/genomics/bin/bcftools'
ci = int(CHROM.replace('chr', ''))
log = lambda *a: print(*a, file=sys.stderr, flush=True)

pos, ref_of, alt_of = [], [], []
with gzip.open(f'{SITES}/{CHROM}.tsv.gz', 'rt') as f:
    for k, line in enumerate(f):
        if k % THIN:
            continue
        x = line.rstrip('\n').split('\t')
        r, a = x[2].split(',')[:2]
        pos.append(int(x[1])); ref_of.append(r); alt_of.append(a)
pos = np.array(pos, np.int64); ref_of = np.array(ref_of); alt_of = np.array(alt_of); n = len(pos)


def match(pp, rr, aa):
    i = np.searchsorted(pos, pp); ok = (i < n) & (pos[np.minimum(i, n - 1)] == pp)
    i = np.where(ok, i, 0)
    ok &= rr == ref_of[i]
    return np.where(ok, i, -1), ok & (aa == alt_of[i])


S = [l.rstrip('\n').split('\t') for l in open(SAMPLES) if l.strip() and not l.startswith('#')]
labels = sorted({s[1] for s in S})
li = {l: k for k, l in enumerate(labels)}
mine = [(j, s) for j, s in enumerate(S) if j % cn_ == ci_]
ac = np.zeros((n, len(labels)), np.uint16); an = np.zeros((n, len(labels)), np.uint16)
done = 0
for j, (sid, lab, path) in mine:
    if not os.path.exists(path):
        continue
    q = subprocess.run([BCF, 'query', '-r', CHROM, '-i', 'FMT/DP>=5', '-f', '%POS\t%REF\t%ALT\t[%GT]\n', path],
                       capture_output=True, text=True).stdout
    if not q:
        continue
    df = pd.read_csv(io.StringIO(q), sep='\t', names=['pos', 'ref', 'alt', 'gt'], dtype={'pos': np.int64, 'ref': str, 'alt': str, 'gt': str})
    i, altok = match(df['pos'].to_numpy(), df['ref'].to_numpy(), df['alt'].str.split(',').str[0].to_numpy())
    gt = df['gt'].str.replace('|', '/', regex=False).to_numpy()
    coin = np.random.default_rng([SEED, ci, j]).integers(0, 2, len(i))
    k = li[lab]
    for sel, val in (((i >= 0) & (gt == '0/0'), 0), (altok & (gt == '1/1'), 1),
                     (altok & ((gt == '0/1') | (gt == '1/0')), None)):
        rows = i[sel]
        an[rows, k] += 1
        ac[rows, k] += (coin[sel] if val is None else np.full(len(rows), val)).astype(np.uint16)
    done += 1
    if done % 100 == 0:
        log(f'  {done}/{len(mine)}')
os.makedirs(OUT, exist_ok=True)
np.savez_compressed(f'{OUT}/{CHROM}.{ci_}.npz', pos=pos.astype(np.int32), labels=np.array(labels), ac=ac, an=an)
log(f'{CHROM} chunk {CH}: {done} dogs SRACOUNT-DONE')
