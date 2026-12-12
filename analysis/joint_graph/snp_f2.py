#!/usr/bin/env python3
"""SNP block f2 for the joint graph, from the TreeMix input (wolf_admix/treemix_input.py: transversions, sites in
genome order, wild genomes pseudo-haploid).  Blocks = runs of --block consecutive SNPs (the file has no positions).

    snp_f2.py TM.treemix.gz OUT.npz [--block 5000]
"""
import gzip, sys
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
import jg_common as J

src, out = sys.argv[1:3]
blk = int(sys.argv[sys.argv.index('--block') + 1]) if '--block' in sys.argv else 5000
with gzip.open(src, 'rt') as h:
    names = h.readline().split()
    X = np.array(h.read().replace(',', ' ').split(), dtype=np.int32).reshape(-1, 2 * len(names))
A, R = X[:, 0::2].astype(float), X[:, 1::2].astype(float)
N = A + R
print(f'{len(X)} SNPs x {len(names)} populations', file=sys.stderr)
col = {p: j for j, p in enumerate(names)}


def stat(s):
    if s not in col:
        return None
    n = N[:, col[s]]
    with np.errstate(invalid='ignore', divide='ignore'):
        p = A[:, col[s]] / n
        e = p * (1 - p) / (n - 1)
    p[n < 2] = np.nan
    return p, e, int(np.median(n))


bi = np.arange(len(X)) // blk
nb = bi.max() + 1
F2b, Wb, used = J.build(stat, None, bi, nb, log=lambda *x: print(*x, file=sys.stderr))
J.save(out, F2b, Wb, used, 'SNP', len(X))
print('median alleles per sub-population:', used, file=sys.stderr)
