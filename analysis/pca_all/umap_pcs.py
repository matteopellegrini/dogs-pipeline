#!/usr/bin/env python3
"""UMAP of the genotype PCs (step 4b, local).

    umap_pcs.py WORK_DIR

Fits UMAP (30 neighbours, min_dist 0.3, seed 42) on PC1-10 of every dog with at least 20% of
sites called, places the remaining dogs with .transform, writes WORK/umap.tsv (source, id, UMAP1, UMAP2).
"""
import sys, csv
import numpy as np
import umap

W = sys.argv[1]
rows = list(csv.DictReader(open(f'{W}/pcs.tsv'), delimiter='\t'))
X = np.array([[float(r[f'PC{k}']) for k in range(1, 11)] for r in rows], dtype=np.float32)
ok = np.array([float(r['call_rate']) >= 0.2 for r in rows])
m = umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=42)
U = np.zeros((len(rows), 2), np.float32)
U[ok] = m.fit_transform(X[ok])
if (~ok).any():
    U[~ok] = m.transform(X[~ok])
with open(f'{W}/umap.tsv', 'w') as f:
    f.write('source\tid\tUMAP1\tUMAP2\n')
    for r, u in zip(rows, U):
        f.write(f"{r['source']}\t{r['id']}\t{u[0]:.3f}\t{u[1]:.3f}\n")
print(len(rows), 'dogs;', int(ok.sum()), 'fitted')
