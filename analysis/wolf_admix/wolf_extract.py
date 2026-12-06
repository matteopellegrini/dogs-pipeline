#!/usr/bin/env python3
"""Per-chromosome extraction for the wolf grouping + dog-admixture screen (pass 1 of 2).

    wolf_extract.py SITES_DIR REF_BCF_DIR SAMPLES.tsv CHROM OUT_DIR [--thin 3] [--seed 1]

SAMPLES.tsv (header line starting with #): id  group  kind  path
  kind  gt    sra_panel <id>.panel_sites.bcf: one allele drawn per site from the direct diploid call (FMT/DP >= 5)
        ref   a Dog10K sample in REF_BCF_DIR/<chrom>.bcf (high-depth calls): one random haplotype
Every wild individual contributes ONE allele per site (pseudo-haploid), so 5x and 30x genomes are treated alike.

Dog reference: every Dog10K breed / village sample in REF_BCF_DIR (ids LETTERS+DIGITS, not CLUP*), grouped by the
letter prefix, randomly split per breed into halves A and B (B stands in for the dog source in f4-ratio estimates).
Allele counts per group come from bcftools +fill-tags. The numeric-id samples (imputed cohort) are never used.

Output OUT_DIR/<chrom>.npz:
  pos int32, tv bool, ids (wild sample ids), G int8 [sites x wild] (0/1, -1 missing),
  dog_groups, dogA_ac/dogA_an/dogB_ac/dogB_an uint16 [sites x dog groups]
"""
import gzip, io, os, re, subprocess, sys, tempfile
import numpy as np
import pandas as pd

SITES, REFDIR, SAMPLES, CHROM, OUT = sys.argv[1:6]
args = sys.argv[6:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
THIN = opt('--thin', 3); SEED = opt('--seed', 1)
BCF = '/u/project/pellegrini/gkislik/dogs/envs/genomics/bin/bcftools'
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
ci = int(CHROM.replace('chr', '')) if CHROM.replace('chr', '').isdigit() else 99
tmp = os.environ.get('TMPDIR', '/tmp')
log = lambda *a: print(*a, file=sys.stderr, flush=True)

# --- sites (thinned) -------------------------------------------------------------------------------
pos, ref_of, alt_of = [], [], []
with gzip.open(f'{SITES}/{CHROM}.tsv.gz', 'rt') as f:
    for k, line in enumerate(f):
        if k % THIN:
            continue
        x = line.rstrip('\n').split('\t')
        r, a = x[2].split(',')[:2]
        pos.append(int(x[1])); ref_of.append(r); alt_of.append(a)
pos = np.array(pos, np.int64); ref_of = np.array(ref_of); alt_of = np.array(alt_of)
tv = np.array([(r, a) not in TS for r, a in zip(ref_of, alt_of)])
n = len(pos)
log(f'{CHROM}: {n} sites after thinning 1/{THIN}')
reg = os.path.join(tmp, f'wolfx_{CHROM}.regions.tsv')
pd.DataFrame({'c': CHROM, 'p': pos}).to_csv(reg, sep='\t', header=False, index=False)


def match(pp, rr, aa):
    """row index into pos for query positions with the same REF; -1 if no match. Also: does the first ALT match
    (needed only for genotypes carrying ALT; hom-ref sites may be written with ALT '.')."""
    i = np.searchsorted(pos, pp); ok = (i < n) & (pos[np.minimum(i, n - 1)] == pp)
    i = np.where(ok, i, 0)
    ok &= rr == ref_of[i]
    altok = ok & (aa == alt_of[i])
    return np.where(ok, i, -1), altok


# --- wild samples ----------------------------------------------------------------------------------
samples = [l.rstrip('\n').split('\t') for l in open(SAMPLES) if l.strip() and not l.startswith('#')]
ids = [s[0] for s in samples]
G = np.full((n, len(samples)), -1, np.int8)
refs = [s for s in samples if s[2] == 'ref']
for j, (sid, grp, kind, path) in enumerate(samples):
    if kind != 'gt' or not os.path.exists(path):
        continue
    rng = np.random.default_rng([SEED, ci, j])
    q = subprocess.run([BCF, 'query', '-r', CHROM, '-i', 'FMT/DP>=5', '-f', '%POS\t%REF\t%ALT\t[%GT]\n', path],
                       capture_output=True, text=True, check=True).stdout
    if not q:
        continue
    df = pd.read_csv(io.StringIO(q), sep='\t', names=['pos', 'ref', 'alt', 'gt'], dtype={'pos': np.int64, 'ref': str, 'alt': str, 'gt': str})
    i, altok = match(df['pos'].to_numpy(), df['ref'].to_numpy(), df['alt'].str.split(',').str[0].to_numpy())
    gt = df['gt'].str.replace('|', '/', regex=False).to_numpy()
    coin = rng.integers(0, 2, len(i)).astype(np.int8)
    ok = i >= 0
    for sel, val in ((ok & (gt == '0/0'), 0), (altok & (gt == '1/1'), 1)):
        G[i[sel], j] = val
    het = altok & ((gt == '0/1') | (gt == '1/0'))
    G[i[het], j] = coin[het]
    if j % 50 == 0:
        log(f'  {j}/{len(samples)} {sid}: {int((G[:, j] >= 0).sum())} called')

# Dog10K wolves from the reference panel: one random haplotype each
if refs:
    sl = os.path.join(tmp, f'wolfx_{CHROM}.refs.txt')
    open(sl, 'w').write(''.join(s[0] + '\n' for s in refs))
    q = subprocess.run([BCF, 'query', '-T', reg, '-s', ','.join(s[0] for s in refs), '-f', '%POS\t%REF\t%ALT[\t%GT]\n',
                        f'{REFDIR}/{CHROM}.bcf'], capture_output=True, text=True, check=True).stdout
    df = pd.read_csv(io.StringIO(q), sep='\t', header=None, dtype=str)
    i, altok = match(df[0].astype(np.int64).to_numpy(), df[1].to_numpy(), df[2].str.split(',').str[0].to_numpy())
    ok = altok
    for k, s in enumerate(refs):
        j = ids.index(s[0])
        gt = df[3 + k].to_numpy()
        rng = np.random.default_rng([SEED, ci, j])
        pick = rng.integers(0, 2, len(gt))
        a = np.array([g[2 * p] if len(g) == 3 else '.' for g, p in zip(gt, pick)])
        G[i[ok & (a == '0')], j] = 0; G[i[ok & (a == '1')], j] = 1

# --- Dog10K dog groups via +fill-tags ------------------------------------------------------------------
allref = subprocess.run([BCF, 'query', '-l', f'{REFDIR}/{CHROM}.bcf'], capture_output=True, text=True, check=True).stdout.split()
dogs = [s for s in allref if re.fullmatch(r'[A-Z]{4,6}\d+', s) and not s.startswith('CLUP')]
grp = {s: re.match(r'[A-Z]+', s).group(0) for s in dogs}
groups = sorted(set(grp.values()))
rng = np.random.default_rng([SEED, 7])
half = {}
for g in groups:
    mem = sorted(s for s in dogs if grp[s] == g)
    rng.shuffle(mem)
    for k, s in enumerate(mem):
        half[s] = 'A' if k % 2 == 0 else 'B'
gfile = os.path.join(tmp, f'wolfx_{CHROM}.dog_groups.txt')
with open(gfile, 'w') as w:
    for s in dogs:
        w.write(f'{s}\t{grp[s]}{half[s]}\n')
tags = sorted({f'{grp[s]}{half[s]}' for s in dogs})   # a one-dog breed has no B half
fmt = '%POS\t%REF\t%ALT' + ''.join(f'\t%AC_{t}\t%AN_{t}' for t in tags) + '\n'
qf = os.path.join(tmp, f'wolfx_{CHROM}.dogs.tsv')
p1 = subprocess.Popen([BCF, 'view', '-T', reg, '-s', ','.join(dogs), '-Ou', f'{REFDIR}/{CHROM}.bcf'], stdout=subprocess.PIPE)
p2 = subprocess.Popen([BCF, '+fill-tags', '-Ou', '--', '-S', gfile, '-t', 'AC,AN'], stdin=p1.stdout, stdout=subprocess.PIPE)
with open(qf, 'w') as w:
    subprocess.run([BCF, 'query', '-f', fmt], stdin=p2.stdout, stdout=w, check=True)
p1.wait(); p2.wait()
arr = {h: (np.zeros((n, len(groups)), np.uint16), np.zeros((n, len(groups)), np.uint16)) for h in 'AB'}
col = {h: [(k, 3 + 2 * tags.index(f'{g}{h}')) for k, g in enumerate(groups) if f'{g}{h}' in tags] for h in 'AB'}
matched = 0
for ch in pd.read_csv(qf, sep='\t', header=None, chunksize=50000, na_values='.',
                      dtype={**{0: np.int64, 1: str, 2: str}, **{c: np.float32 for c in range(3, 3 + 2 * len(tags))}}):
    i, ok = match(ch[0].to_numpy(), ch[1].to_numpy(), ch[2].str.split(',').str[0].to_numpy())
    matched += int(ok.sum())
    v = np.nan_to_num(ch.iloc[:, 3:].to_numpy()[ok]).astype(np.uint16)
    for h in 'AB':
        ks = [k for k, c in col[h]]; cs = [c - 3 for k, c in col[h]]
        arr[h][0][np.ix_(i[ok], ks)] = v[:, cs]
        arr[h][1][np.ix_(i[ok], ks)] = v[:, [c + 1 for c in cs]]
os.remove(qf)
log(f'{CHROM}: {len(dogs)} Dog10K dogs in {len(groups)} groups; {matched} sites matched')

os.makedirs(OUT, exist_ok=True)
np.savez_compressed(f'{OUT}/{CHROM}.npz', pos=pos.astype(np.int32), tv=tv, ids=np.array(ids), G=G,
                    dog_groups=np.array(groups), dogA_ac=arr['A'][0], dogA_an=arr['A'][1],
                    dogB_ac=arr['B'][0], dogB_an=arr['B'][1])
for fn in (reg, gfile):
    os.remove(fn)
log(f'{CHROM} EXTRACT-DONE')
