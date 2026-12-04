#!/usr/bin/env python3
"""PCA of every genotyped dog, step 3: fit PCs on sequenced dogs, project the rest, flag outliers.

    pca_fit.py O DOG10K_IDS [NOFIT_IDS]

Fit set = Dog10K (high-coverage calls) + SRA dogs with call rate >= 0.9. Everyone else
(research-cohort panel dogs, customers, low-call SRA dogs) is projected by least squares on
the sites they have, so missing data does not pull them toward the origin.
Outlier score = mean distance to the 5 nearest fit dogs in PC1-10 space; flagged when above
the 99.9th percentile of the fit dogs' own score. Also per-dog call rate, het rate and F.
NOFIT_IDS (optional): genomes that are only projected, never fitted (2026-12-01: coyotes, a separate species that
would take a PC of its own, and the pool-seq / cell-line / Pleistocene genomes of exclude_samples.tsv).
Streamed genomes come from O/dogs (first pass), O/dogs_new (2026-12-01: wolves, dingoes, coyotes, retried dogs)
and O/dogs_new2; an id seen twice keeps its first copy.
Writes O/pcs.tsv and O/eig.tsv.
"""
import sys, glob
import numpy as np

O, D10 = sys.argv[1:3]
nofit = set(l.split()[0] for l in open(sys.argv[3]) if l.strip() and not l.startswith('#')) if len(sys.argv) > 3 else set()
K, KNN = 10, 5
chrs = range(1, 39)
Gp = np.concatenate([np.load(f'{O}/panel/chr{c}.npy') for c in chrs])        # sites x panel
pid = [l.strip() for l in open(f'{O}/panel/samples.txt')]
d10 = set(l.strip() for l in open(D10))
psrc = np.array(['dog10k' if s in d10 else 'research_cohort' for s in pid])
parts = sorted(glob.glob(f'{O}/dogs/part*.npz')) + sorted(glob.glob(f'{O}/dogs_new/part*.npz')) + sorted(glob.glob(f'{O}/dogs_new2/part*.npz'))
ids, src, Gd = list(pid), list(psrc), [Gp.T]
for f in parts:
    z = np.load(f)
    k = z['src'] != 'customer'          # customers come from the cust/ rerun (first pass lacked DP-free query)
    ids += list(z['ids'][k]); src += list(z['src'][k]); Gd.append(z['G'][k])
for f in sorted(glob.glob(f'{O}/cust/part*.npz')):
    z = np.load(f)
    ids += list(z['ids']); src += list(z['src']); Gd.append(z['G'])
G = np.concatenate(Gd); del Gd, Gp                                               # dogs x sites
ids, src = np.array(ids), np.array(src)
_, first = np.unique(ids, return_index=True)
if len(first) < len(ids):
    print(f'{len(ids) - len(first)} repeated ids dropped', flush=True)
    first = np.sort(first); G, ids, src = G[first], ids[first], src[first]
n, m = G.shape
obs = G != 3
call = obs.mean(1)
print(f'{n} dogs x {m} sites; sources', dict(zip(*np.unique(src, return_counts=True))), flush=True)

fit = ((src == 'dog10k') | ((src == 'sra') & (call >= 0.9))) & ~np.isin(ids, list(nofit))
print(f'{np.isin(ids, list(nofit)).sum()} genomes projected only (NOFIT_IDS)', flush=True)
Gf = G[fit].astype(np.float32); of = obs[fit]
p = np.where(of, Gf, 0).sum(0) / np.maximum(of.sum(0), 1) / 2
keep = (np.minimum(p, 1 - p) >= 0.01) & (of.mean(0) >= 0.9)
G, obs, p = G[:, keep], obs[:, keep], p[keep]
m = G.shape[1]
sd = np.sqrt(2 * p * (1 - p)).astype(np.float32)
print(f'fit dogs {fit.sum()}, sites kept {m}', flush=True)

def zs(rows):
    g = G[rows].astype(np.float32)
    o = obs[rows]
    return np.where(o, (g - 2 * p) / sd, 0).astype(np.float32), o

fi = np.where(fit)[0]
Zf, _ = zs(fi)
w, U = np.linalg.eigh(Zf @ Zf.T)
w, U = w[::-1][:K], U[:, ::-1][:, :K]
S = np.sqrt(w)
L = (Zf.T @ U) / S                                                               # m x K, orthonormal
tot = (Zf ** 2).sum()
del Zf
LL = (L[:, :, None] * L[:, None, :]).reshape(m, K * K)
PC = np.zeros((n, K), np.float32)
for a in range(0, n, 500):
    rows = np.arange(a, min(a + 500, n))
    Z, o = zs(rows)
    A = (o.astype(np.float32) @ LL).reshape(-1, K, K)
    b = Z @ L
    PC[rows] = np.linalg.solve(A + 1e-6 * np.eye(K), b[:, :, None])[:, :, 0]

g = G.astype(np.float32)
het = np.where(obs, g == 1, False).sum(1) / np.maximum(obs.sum(1), 1)
exp = (obs * (2 * p * (1 - p))).sum(1) / np.maximum(obs.sum(1), 1)
F = 1 - het / np.where(exp > 0, exp, np.nan)
del g

ref = PC[fit]
knn = np.zeros(n)
for a in range(0, n, 1000):
    d = np.sqrt(((PC[a:a + 1000, None, :] - ref[None, :, :]) ** 2).sum(-1))
    d.sort(1)
    knn[a:a + 1000] = np.where(fit[a:a + 1000, None], d[:, 1:KNN + 1], d[:, :KNN]).mean(1)
thr = np.percentile(knn[fit], 99.9)
print(f'kNN outlier threshold {thr:.3f}; flagged', dict(zip(*np.unique(src[knn > thr], return_counts=True))), flush=True)

with open(f'{O}/eig.tsv', 'w') as f:
    f.write('pc\teigenvalue\tvar_explained\n')
    for k in range(K):
        f.write(f'PC{k+1}\t{w[k]:.1f}\t{w[k]/tot:.4f}\n')
with open(f'{O}/pcs.tsv', 'w') as f:
    f.write('source\tid\tfit\tcall_rate\thet\tF\tknn5\toutlier\t' + '\t'.join(f'PC{k+1}' for k in range(K)) + '\n')
    for i in range(n):
        f.write(f'{src[i]}\t{ids[i]}\t{int(fit[i])}\t{call[i]:.4f}\t{het[i]:.4f}\t{F[i]:.4f}\t{knn[i]:.4f}\t{int(knn[i] > thr)}\t'
                + '\t'.join(f'{x:.5f}' for x in PC[i]) + '\n')
print('PCA-FIT-DONE', flush=True)
