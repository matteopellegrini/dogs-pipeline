#!/usr/bin/env python3
"""Score one dog's imputed dosages (bcftools query: chrom pos ref alt DS) against a panel dir, Stage-9 estimator.
    python3 score_dog.py DS.tsv PANEL_DIR [PANEL_DIR ...]"""
import sys, gzip, numpy as np
from scipy.optimize import nnls
from scipy.linalg import solve_triangular
ds_path, panels = sys.argv[1], sys.argv[2:]
ds = {}
for l in (gzip.open(ds_path, 'rt') if ds_path.endswith('.gz') else open(ds_path)):
    c, pos, ref, alt, d = l.rstrip('\n').split('\t')[:5]
    try: ds[(c, pos)] = (ref, alt, float(d))
    except ValueError: pass
for pd in panels:
    sites = [l.rstrip('\n').split('\t') for l in open(f'{pd}/sites.tsv')][1:]
    P = np.load(f'{pd}/phat.npy'); breeds = [l.strip() for l in open(f'{pd}/breeds.txt')]
    x = np.full(len(sites), np.nan)
    for i, (c, pos, a1, a2) in enumerate(sites):
        r = ds.get((c, pos))
        if not r: continue
        ref, alt, d = r
        if ref == a1 and alt == a2: x[i] = 2 - d        # DS = dosage of ALT; panel wants dosage of a1
        elif ref == a2 and alt == a1: x[i] = d
    valid = ~np.isnan(x); Pv = P[valid]; xv = x[valid].astype(np.float32)
    A = np.vstack([Pv, np.ones((1, Pv.shape[1]), dtype=np.float32)]); b = np.hstack([xv, [1.0]]).astype(np.float32)
    G = (A.T @ A).astype(np.float64); rhs = (A.T @ b).astype(np.float64) - 0.5 * 0.3 * float(np.mean(np.diag(Pv.T @ Pv)))
    G[np.diag_indices_from(G)] += 1e-6; R = np.linalg.cholesky(G).T
    q, _ = nnls(R, solve_triangular(R.T, rhs, lower=True)); q /= q.sum()
    top = sorted(zip(breeds, q), key=lambda t: -t[1])[:8]
    print(f'{pd.split("/")[-1]:16s} sites {int(valid.sum())}: ' + ', '.join(f'{b} {100*v:.1f}%' for b, v in top if v > 0.005))
