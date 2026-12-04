#!/usr/bin/env python3
"""Panel v3 build: KING-robust kinship between every streamed genome and every panel v2 dog (and among the streamed
genomes), on the PCA SNPs (MAF >= 0.05, one per 40 kb), to find duplicates of the same dog.

    king.py PCA_DIR GVCF_DIR OUT_PREFIX [MIN_PHI]

Reads PCA_DIR/panel/chr*.npy (panel v2, sites x dogs), PCA_DIR/dogs*/part*.npz (SRA direct calls; customers skipped),
GVCF_DIR/chr*.npy (gVCF-only genomes). phi = (N_het,het - 2 N_opposite_hom) / (N_het_i + N_het_j) over sites both
dogs have called; duplicates sit near 0.5, first-degree near 0.25. Writes OUT_PREFIX.pairs.tsv (phi >= MIN_PHI,
with the share of co-called sites where the genotypes differ) and OUT_PREFIX.samples.tsv (call rate, het, F).
"""
import glob, sys
import numpy as np

O, GV, OUT = sys.argv[1:4]
MIN_PHI = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
chrs = range(1, 39)
ids, src, blocks = [], [], []
Gp = np.concatenate([np.load(f'{O}/panel/chr{c}.npy') for c in chrs])
ids += [l.strip() for l in open(f'{O}/panel/samples.txt')]; src += ['panel_v2'] * Gp.shape[1]; blocks.append(Gp.T)
seen = set()
for f in sorted(glob.glob(f'{O}/dogs*/part*.npz')):
    z = np.load(f)
    zi, zs, zg = z['ids'], z['src'], z['G']          # each z[...] access re-reads the archive: load once
    take = []
    for i, (d, s) in enumerate(zip(zi, zs)):
        if s == 'customer' or d in seen:
            continue
        seen.add(d); ids.append(str(d)); src.append('sra'); take.append(i)
    blocks.append(zg[take].copy()); del zg
Gg = np.concatenate([np.load(f'{GV}/chr{c}.npy') for c in chrs])
ids += [l.strip() for l in open(f'{GV}/samples.txt')]; src += ['gvcf'] * Gg.shape[1]; blocks.append(Gg.T)
G = np.concatenate(blocks); del blocks, Gp, Gg
ids, src = np.array(ids), np.array(src)
n, m = G.shape
print(f'{n} genomes x {m} sites:', dict(zip(*np.unique(src, return_counts=True))), flush=True)

called = G != 3
H = (G == 1).astype(np.float32); A = (G == 2).astype(np.float32); R = (G == 0).astype(np.float32)
C = called.astype(np.float32)
p = (A.sum(0) * 2 + H.sum(0)) / np.maximum(2 * C.sum(0), 1)
exp_het = (2 * p * (1 - p))[None, :]
cr = C.mean(1); het = H.sum(1) / np.maximum(C.sum(1), 1)
F = 1 - het / np.maximum((C @ exp_het[0]) / np.maximum(C.sum(1), 1), 1e-9)
with open(f'{OUT}.samples.tsv', 'w') as w:
    w.write('id\tsource\tcall_rate\thet\tF\n')
    for i in range(n):
        w.write(f'{ids[i]}\t{src[i]}\t{cr[i]:.4f}\t{het[i]:.4f}\t{F[i]:.4f}\n')

# Rows: every non-panel genome; columns: everyone. Pairs within panel v2 are not needed.
rows = np.where(src != 'panel_v2')[0]
npairs = 0
with open(f'{OUT}.pairs.tsv', 'w') as w:
    w.write('id1\tsource1\tid2\tsource2\tphi\tn_sites\tdiscordance\n')
    for s in range(0, len(rows), 1000):
        r = rows[s:s + 1000]
        hh = H[r] @ H.T
        opp = R[r] @ A.T + A[r] @ R.T
        hi = H[r] @ C.T; hj = C[r] @ H.T                  # hets of i on sites j called, and vice versa
        nn = C[r] @ C.T
        same = R[r] @ R.T + hh + A[r] @ A.T
        phi = (hh - 2 * opp) / np.maximum(hi + hj, 1)
        for a, b in zip(*np.where((phi >= MIN_PHI) & (nn >= 2000))):
            i, j = r[a], b
            if i == j or (src[j] != 'panel_v2' and j < i):  # each non-panel pair once
                continue
            w.write(f'{ids[i]}\t{src[i]}\t{ids[j]}\t{src[j]}\t{phi[a, b]:.4f}\t{int(nn[a, b])}\t{1 - same[a, b] / nn[a, b]:.4f}\n')
            npairs += 1
        print(f'rows {s + len(r)}/{len(rows)}, pairs {npairs}', flush=True)
print('KING-DONE', flush=True)
