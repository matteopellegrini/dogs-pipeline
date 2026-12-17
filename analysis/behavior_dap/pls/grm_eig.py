#!/usr/bin/env python3
"""Top eigenvectors of the DAP genomic relationship matrix (for behavior_components.py pcs:N).

    grm_eig.py K.npy OUT.npz [N=1000]
"""
import sys
import numpy as np
from scipy.linalg import eigh

K = np.load(sys.argv[1])
N = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
n = len(K)
s, U = eigh(K, subset_by_index=[n - N, n - 1])
o = np.argsort(-s)
np.savez(sys.argv[2], U=U[:, o].astype(np.float32), s=s[o])
print(f'{n} dogs; top eigenvalues {np.round(s[o][:10], 1).tolist()}; sum top {N} = {s.sum():.0f} of trace {np.trace(K):.0f}')
