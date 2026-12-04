#!/usr/bin/env python3
"""PCA of every genotyped dog, step 2: genotypes of individually stored dogs at the PCA sites.

    pca_dogs.py BCFTOOLS SITES.tsv SITES.pos LIST OUT.npz TASK NT

LIST rows: source  id  bcf. SRA dogs are direct calls (hom-ref records carry ALT '.'),
kept at DP >= 5; customer dogs are imputed GTs. Output: ids, sources, G (dogs x sites, 3 = missing).
"""
import sys, subprocess
import numpy as np

BCF, SITES, POS, LIST, OUT, TASK, NT = sys.argv[1:8]
TASK, NT = int(TASK), int(NT)
site = {}
for i, l in enumerate(open(SITES)):
    ch, pos, ref, alt = l.rstrip('\n').split('\t')
    site[(ch, pos)] = (i, ref, alt)
rows = [l.rstrip('\n').split('\t') for l in open(LIST) if l.strip()][TASK::NT]
CODE = {'0|0': 0, '0/0': 0, '0|1': 1, '1|0': 1, '0/1': 1, '1/1': 2, '1|1': 2}
G = np.full((len(rows), len(site)), 3, np.uint8)
for r, (src, did, bcf) in enumerate(rows):
    dp = '[%DP]' if src == 'sra' else '.'          # imputed customer BCFs have no DP
    cmd = f"{BCF} view -R {POS} {bcf} -Ou | {BCF} query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\t{dp}\\n'"
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if p.returncode:
        print(f'FAIL {did}: {p.stderr[-200:]}', flush=True)
        continue
    g = G[r]
    for l in p.stdout.splitlines():
        ch, pos, ref, alt, gt, dp = l.split('\t')
        s = site.get((ch, pos))
        if s is None or ref != s[1]:
            continue
        c = CODE.get(gt)
        if c is None or (c > 0 and alt != s[2]):
            continue
        if dp not in ('.', '') and int(dp) < 5:
            continue
        g[s[0]] = c
    print(f'{did} {np.mean(g != 3):.3f}', flush=True)
np.savez(OUT, ids=np.array([x[1] for x in rows]), src=np.array([x[0] for x in rows]), G=G)
print('PCA-DOGS-DONE', flush=True)
