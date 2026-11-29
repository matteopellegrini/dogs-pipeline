#!/usr/bin/env python3
"""DAP genome-wide behaviour test, step 1b: family-aware folds from ANCESTRY-ADJUSTED
relatedness (KING chains whole inbred breeds into one 'family').

    genomic_refold.py D PREP_DIR [THR]

expected relatedness E = Q M Q^T, with M (breeds x breeds) the least-squares fit of the
GRM on breed composition; excess = K - E. Close relatives (parents, offspring,
littermates) sit far above their breed baseline. Groups = connected components of
excess >= THR (default 0.15); folds balanced by greedy assignment. Writes folds.npz.
"""
import sys
import numpy as np

D, PREP = sys.argv[1:3]
THR = float(sys.argv[3]) if len(sys.argv) > 3 else 0.15
t = np.load(f'{D}/dap_behavior/table.npz', allow_pickle=True)
pm = np.load(f'{PREP}/meta.npz')
sel = pm['sel']
K = np.load(f'{PREP}/K.npy')
Q = t['Q'][sel].astype(np.float64); Q /= Q.sum(1, keepdims=True)
Q = Q[:, Q.sum(0) > 0.5]                          # breeds with any real presence
P = np.linalg.pinv(Q.T @ Q + 1e-3 * np.eye(Q.shape[1]))
K0 = K.copy(); np.fill_diagonal(K0, np.nan)
Kf = np.where(np.isnan(K0), (K.sum(1) - np.diag(K))[:, None] / (len(K) - 1), K)   # diagonal -> row mean (diag carries 1+F)
M = P @ Q.T @ Kf @ Q @ P
ex = K - Q @ M @ Q.T
n = len(K); iu = np.triu_indices(n, 1); ev = ex[iu]
print(f'{n} dogs, {Q.shape[1]} breed columns; excess quantiles 50/99/99.9/99.99%:',
      np.round(np.percentile(ev, [50, 99, 99.9, 99.99]), 3).tolist())
for thr in (0.1, 0.15, 0.2, 0.3, 0.4):
    print(f'  pairs excess >= {thr}: {(ev >= thr).sum()}')
par = np.arange(n)
def find(x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for i, j in zip(*np.where(np.triu(ex >= THR, 1))):
    a, b = find(i), find(j)
    if a != b: par[a] = b
comp = np.unique([find(i) for i in range(n)], return_inverse=True)[1]
sizes = np.bincount(comp)
print(f'thr {THR}: {sizes.size} groups; size>1 {(sizes > 1).sum()} (dogs {sizes[sizes > 1].sum()}); largest',
      sorted(sizes)[-5:])
order = np.random.RandomState(11).permutation(sizes.size)
order = order[np.argsort(-sizes[order], kind='stable')]
load = np.zeros(5, int); fc = np.zeros(sizes.size, int)
for c in order:
    f = int(np.argmin(load)); fc[c] = f; load[f] += sizes[c]
fold = fc[comp]
print('fold sizes', np.bincount(fold).tolist())
if sizes.max() > 150:
    sys.exit('largest group too big; raise THR')
np.savez(f'{PREP}/folds.npz', fold=fold, comp=comp, thr=THR)
print('REFOLD-DONE')
