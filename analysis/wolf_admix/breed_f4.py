#!/usr/bin/env python3
"""Per-breed x wolf-group statistics on the wolf_extract.py npz files.

    breed_f4.py X_DIR GROUPS.tsv OUT_PREFIX [--block 5000000] [--min-dogs 2]

GROUPS.tsv: id <tab> wgroup (as for wolf_screen.py f4; COYOTE = outgroup, '-' = unused). DINGO is kept as a column.
Breed b = a Dog10K letter-prefix group (A + B halves pooled); Ref(-b) = all other Dog10K dogs pooled.
--sra DIR: breeds are instead the breed-panel labels of the SRA-sequenced dogs (sra_breed_counts.py output, one allele
per dog per site), and Ref(-b) = all other SRA-labelled dogs, so breed and reference come from the same calling pipeline.

  f4   = f4(Ref-b, B; Coyote, W) per site = (pRef - pB)(pC - pW)
         > 0: breed B shares more alleles with wolf group W than the average dog does (breed-specific wolf affinity)
  f3   = outgroup-f3(B, W; Coyote) = (pB - pC)(pW - pC): total shared drift of breed and wolf group
Both are averaged over sites where B (>= 2 alleles), Ref, W (>= 2 alleles) and coyotes (>= 2 alleles) are called.
Errors: delete-one block jackknife. -> OUT.f4.tsv, OUT.f3.tsv (long format: breed, n_dogs, wgroup, value, se, Z, sites)
"""
import glob, os, sys
import numpy as np

XDIR, TAB, OUT = sys.argv[1:4]
args = sys.argv[4:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
BLOCK = opt('--block', 5_000_000); MIND = opt('--min-dogs', 2); SRA = opt('--sra', '')
log = lambda *a: print(*a, file=sys.stderr, flush=True)
files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
gmap = {}
for l in open(TAB):
    x = l.rstrip('\n').split('\t')
    if l.startswith(('#', 'id\t')) or len(x) < 2 or x[1] in ('', '-'):
        continue
    gmap[x[0]] = x[1]

acc = {k: [] for k in ('f4n', 'f3n', 'cnt')}
meta = None
for f in files:
    z = np.load(f); G = z['G']; ids = list(z['ids']); pos = z['pos'].astype(np.int64)
    if meta is None:
        wg = sorted({g for g in gmap.values() if g != 'COYOTE'})
        cols = {g: [ids.index(i) for i in ids if gmap.get(i) == g] for g in wg + ['COYOTE']}
        breeds = list(z['dog_groups'])
        if SRA:
            breeds = list(np.load(glob.glob(f'{SRA}/{os.path.basename(f)[:-4]}.*.npz')[0])['labels'])
        meta = (wg, cols, breeds)
        log(f'{len(wg)} wolf groups, {len(breeds)} dog groups')
    wg, cols, breeds = meta
    if SRA:   # SRA-sequenced dogs by breed label: one allele per dog per site (sra_breed_counts.py chunks summed)
        parts = [np.load(c) for c in sorted(glob.glob(f'{SRA}/{os.path.basename(f)[:-4]}.*.npz'))]
        assert all(np.array_equal(p['pos'], z['pos']) and list(p['labels']) == breeds for p in parts)
        ac = sum(p['ac'].astype(np.float32) for p in parts); an = sum(p['an'].astype(np.float32) for p in parts)
        nd = an.max(0)
    else:
        ac = (z['dogA_ac'].astype(np.float32) + z['dogB_ac']); an = (z['dogA_an'].astype(np.float32) + z['dogB_an'])
        nd = an.max(0) / 2                                       # dogs per breed (on this chromosome)
    tot_ac, tot_an = ac.sum(1), an.sum(1)

    def freq(c):
        g = G[:, c]; m = g >= 0; n = m.sum(1)
        return np.where(n >= 2, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)
    pC = freq(cols['COYOTE'])
    PW = np.stack([freq(cols[g]) for g in wg], 1)                # sites x W
    pB = np.where(an >= 2, ac / np.maximum(an, 1), np.nan)       # sites x B
    ran = tot_an[:, None] - an
    pR = np.where(ran >= 20, (tot_ac[:, None] - ac) / np.maximum(ran, 1), np.nan)
    okC = np.isfinite(pC)
    mW = (np.isfinite(PW) & okC[:, None]).astype(np.float32)
    mB = (np.isfinite(pB) & np.isfinite(pR)).astype(np.float32)
    dW = np.nan_to_num(pC[:, None] - PW) * mW                     # (pC - pW)
    dB4 = np.nan_to_num(pR - pB) * mB                            # (pRef - pB)
    dB3 = np.nan_to_num(pB - pC[:, None]) * mB                   # (pB - pC)
    blk = pos // BLOCK
    starts = np.r_[0, np.flatnonzero(np.diff(blk)) + 1, len(pos)]
    for s, e in zip(starts[:-1], starts[1:]):
        acc['f4n'].append(dW[s:e].T @ dB4[s:e])                  # W x B
        acc['f3n'].append(-dW[s:e].T @ dB3[s:e])                 # (pW - pC)(pB - pC)
        acc['cnt'].append(mW[s:e].T @ mB[s:e])
    log(f'{os.path.basename(f)} done')

wg, cols, breeds = meta
cnt = np.stack(acc['cnt'])
ndog = nd                                                        # from the last chromosome (same samples everywhere)
for key, name in (('f4n', 'f4'), ('f3n', 'f3')):
    num = np.stack(acc[key]); N, C = num.sum(0), cnt.sum(0)
    est = N / np.maximum(C, 1)
    g = num.shape[0]
    reps = (N - num) / np.maximum(C - cnt, 1)
    se = np.sqrt((g - 1) / g * ((reps - reps.mean(0)) ** 2).sum(0))
    with open(f'{OUT}.{name}.tsv', 'w') as w:
        w.write('breed\tn_dogs\twgroup\tvalue\tse\tZ\tsites\n')
        for b, br in enumerate(breeds):
            if ndog[b] < MIND:
                continue
            for k, wn in enumerate(wg):
                w.write(f'{br}\t{int(ndog[b])}\t{wn}\t{est[k, b]:.6f}\t{se[k, b]:.6f}\t'
                        f'{est[k, b] / se[k, b] if se[k, b] else 0:.2f}\t{int(C[k, b])}\n')
log('BREED-DONE')
