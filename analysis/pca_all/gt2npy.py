#!/usr/bin/env python3
"""stdin: CHROM POS REF ALT GT... (bcftools query) -> uint8 alt-allele counts (sites x samples),
3 = missing; rows follow the site list, sites absent from stdin stay missing."""
import sys
import numpy as np

sites, out = sys.argv[1:3]
key = {}
for i, l in enumerate(open(sites)):
    ch, pos, ref, alt = l.rstrip('\n').split('\t')
    key[(ch, pos, ref, alt)] = i
CODE = {'0|0': 0, '0/0': 0, '0|1': 1, '1|0': 1, '0/1': 1, '1/1': 2, '1|1': 2}
G = None
for l in sys.stdin:
    f = l.rstrip('\n').split('\t')
    i = key.get(tuple(f[:4]))
    if i is None:
        continue
    if G is None:
        G = np.full((len(key), len(f) - 4), 3, np.uint8)
    G[i] = [CODE.get(g, 3) for g in f[4:]]
np.save(out, G)
print(f'{out}: {G.shape}, missing {np.mean(G == 3):.4%}', file=sys.stderr)
