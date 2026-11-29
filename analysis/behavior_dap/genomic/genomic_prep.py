#!/usr/bin/env python3
"""DAP genome-wide behaviour test, step 1: GRM, KING kinship, family-aware folds, PCs.

    genomic_prep.py D OUT_DIR

Dogs: every DAP dog >= 1 y with sex/neuter/age and at least one behaviour answer
(same filter as fit_behavior.py). Genotypes: panel v2.3 dosages from the weight build
(dap_weight/parts), sites with call rate >= 0.8 and MAF >= 0.01.
  K     = standardised GRM (GCTA style), float64
  KING  = robust kinship from hard calls, (N_AaAa - 2 N_AA,aa) / (H_i + H_j)
  folds = 5 folds over connected components of KING >= KIN_THR, so close relatives
          (parents, offspring, littermates) never sit on both sides of a split
  PCs   = top 10 eigenvectors of K (for h2 conditional on structure)
"""
import os, sys, json
import numpy as np

D, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
KIN_THR, SEED, K_FOLDS, CH = 0.177, 11, 5, 4000

t = np.load(f'{D}/dap_behavior/table.npz', allow_pickle=True)
male, neut, age, Y = t['male'], t['neutered'], t['age'], t['Y']
base = np.isfinite(male) & np.isfinite(neut) & np.isfinite(age) & (age >= 1) & np.isfinite(Y).any(1)
sel = np.where(base)[0]
n = len(sel)
print(f'{n} DAP dogs selected of {len(base)}', flush=True)

G_parts = []
for c in range(1, 39):
    p = np.load(f'{D}/dap_weight/parts/chr{c}.npz')
    G_parts.append(p['panel_dos'][:, sel])
G = np.concatenate(G_parts); del G_parts
miss = G == 255
callrate = 1 - miss.mean(1)
af = np.where(miss, 0, G).sum(1, dtype=np.int64) / np.maximum((~miss).sum(1), 1) / 200.0
keep = (callrate >= 0.8) & (np.minimum(af, 1 - af) >= 0.01)
G, af = G[keep], af[keep]
m = G.shape[0]
print(f'{len(keep)} sites, {m} kept; missing dosages {miss[keep].mean():.4%}', flush=True)

K = np.zeros((n, n)); NHH = np.zeros((n, n)); NOPP = np.zeros((n, n))
for a in range(0, m, CH):
    g = G[a:a+CH].astype(np.float32); ms = g == 255; g /= 100.0
    p = af[a:a+CH, None].astype(np.float32)
    g = np.where(ms, 2 * p, g)
    z = (g - 2 * p) / np.sqrt(2 * p * (1 - p))
    K += (z.T @ z).astype(np.float64)
    h = np.rint(g); h[ms] = -1
    het = (h == 1).astype(np.float32); h0 = (h == 0).astype(np.float32); h2 = (h == 2).astype(np.float32)
    NHH += het.T @ het
    o = h0.T @ h2; NOPP += o + o.T
    print(f'  sites {a + len(g)}/{m}', flush=True)
K /= m
H = np.diag(NHH).copy()
king = (NHH - 2 * NOPP) / (H[:, None] + H[None, :])
np.fill_diagonal(king, 0.5)
iu = np.triu_indices(n, 1); kv = king[iu]
print('KING off-diagonal quantiles 50/90/99/99.9%:', np.round(np.percentile(kv, [50, 90, 99, 99.9]), 3).tolist())
for thr in (0.354, 0.177, 0.0884):
    print(f'  pairs >= {thr}: {(kv >= thr).sum()}')

# connected components of close relatives
par = np.arange(n)
def find(x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for i, j in zip(*np.where(np.triu(king >= KIN_THR, 1))):
    a, b = find(i), find(j)
    if a != b: par[a] = b
comp = np.array([find(i) for i in range(n)])
_, comp = np.unique(comp, return_inverse=True)
sizes = np.bincount(comp)
print(f'{sizes.size} family groups; size>1: {(sizes > 1).sum()} (dogs {sizes[sizes > 1].sum()}); largest {sizes.max()}')
rng = np.random.RandomState(SEED)
order = rng.permutation(sizes.size)
order = order[np.argsort(-sizes[order], kind='stable')]
load = np.zeros(K_FOLDS, int); fold_of_comp = np.zeros(sizes.size, int)
for c in order:
    f = int(np.argmin(load)); fold_of_comp[c] = f; load[f] += sizes[c]
fold = fold_of_comp[comp]
print('fold sizes', np.bincount(fold).tolist())

w, V = np.linalg.eigh(K)
pcs = V[:, ::-1][:, :10] * np.sqrt(np.maximum(w[::-1][:10], 0))
print('top eigenvalues', np.round(w[::-1][:10], 1).tolist())

np.save(f'{OUT}/K.npy', K)
np.savez(f'{OUT}/meta.npz', sel=sel, fold=fold, comp=comp, pcs=pcs, n_sites=m)
dup = [(int(sel[i]), int(sel[j]), float(king[i, j])) for i, j in zip(*np.where(np.triu(king >= 0.354, 1)))]
json.dump({'n': n, 'n_sites': int(m), 'kin_thr': KIN_THR, 'duplicates_or_twins': dup[:200]}, open(f'{OUT}/prep.json', 'w'))
print('PREP-DONE')
