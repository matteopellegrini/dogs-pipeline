#!/usr/bin/env python3
"""Relabel 5 SRA genomes submitted as Canis lupus that the 2026-12-04 f4 screen shows are dogs (dog share 0.76-0.82).
    relabel_1204.py MANIFEST.tsv   (edits in place; writes MANIFEST.pre-1204.tsv first)"""
import shutil, sys
F = sys.argv[1]
FIX = {'SAMN27591373': ('VILLAGE:Mongolia', 'Mongolian dog (submitted as Canis lupus; sample name Mongolia_dog)'),
       'SAMN27591378': ('TIBETAN_MASTIFF', 'Tibetan Mastiff (submitted as Canis lupus; sample name Tibetan_mastiff)'),
       'SAMN28746011': ('NO_LABEL', 'Dog, India (submitted as Canis lupus; f4 dog share 0.80)'),
       'SAMN28746013': ('NO_LABEL', 'Dog, India (submitted as Canis lupus; f4 dog share 0.80)'),
       'SAMN28746014': ('NO_LABEL', 'Dog, India (submitted as Canis lupus; f4 dog share 0.79)')}
bak = F[:-4] + '.pre-1204.tsv'
shutil.copy2(F, bak)
lines = open(F).read().split('\n'); h = lines[0].split('\t')
iS, iG, iB = h.index('species'), h.index('group'), h.index('breed')
n = 0
for k, l in enumerate(lines[1:], 1):
    x = l.split('\t')
    if x[0] in FIX:
        x[iS] = 'dog'; x[iG], x[iB] = FIX[x[0]]; lines[k] = '\t'.join(x); n += 1
open(F, 'w').write('\n'.join(lines))
print(n, 'rows relabelled; backup', bak)
