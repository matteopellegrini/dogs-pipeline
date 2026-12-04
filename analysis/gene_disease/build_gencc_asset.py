#!/usr/bin/env python3
"""Build the frontend gene->disease asset from the GenCC submissions export.

GenCC (thegencc.org) aggregates gene-disease validity curations from ClinGen,
Orphanet, PanelApp and clinical labs, with an evidence class per assertion.
Chosen over OMIM (registration-gated, no redistribution) and DisGeNET
(commercial license, text-mined noise). 91% of GenCC symbols match canFam4
gene names directly (Ensembl projects human symbols onto the dog annotation).

Input:  gencc.tsv (submissions-export-tsv from search.thegencc.org/download)
Output: dogs-app/lib/geneDiseases.json
        gene -> up to 6 {d: disease, c: definitive|strong|moderate,
        moi: recessive|dominant|X-linked|semidominant|...|''}

MOI is kept as a real category, not a truncated word: whether a condition is
recessive decides whether a single-copy CNV loss or a het variant is a
carrier finding or a risk finding, and the report words each row from it.
"""
import csv, json, sys, os
from collections import defaultdict

GENCC = sys.argv[1] if len(sys.argv) > 1 else 'gencc.tsv'
OUT = os.path.join(os.path.dirname(__file__), '../../dogs-app/lib/geneDiseases.json')
RANK = {'Definitive': 3, 'Strong': 2, 'Moderate': 1}
CLS = {3: 'definitive', 2: 'strong', 1: 'moderate'}

def moi_cat(title):
    t = title.lower()
    if 'recessive' in t: return 'recessive'
    if 'dominant' in t: return 'dominant'
    if 'x-linked' in t: return 'X-linked'
    if 'semidominant' in t: return 'semidominant'
    if 'mitochondrial' in t: return 'mitochondrial'
    return ''

best = defaultdict(dict)
for r in csv.DictReader(open(GENCC), delimiter='\t'):
    c = r['classification_title']
    if c not in RANK:
        continue
    g, d = r['gene_symbol'], r['disease_title'].strip()
    cur = best[g].get(d)
    if cur is None or RANK[c] > cur[0]:
        best[g][d] = (RANK[c], moi_cat(r['moi_title']))

asset = {}
for g, ds in best.items():
    rows = sorted(ds.items(), key=lambda kv: -kv[1][0])
    asset[g] = [{'d': d[:80], 'c': CLS[rk], 'moi': moi} for d, (rk, moi) in rows[:6]]

json.dump({'meta': {'source': 'GenCC submissions export', 'fetched': '2026-09-04',
                    'classes_kept': list(RANK), 'n_genes': len(asset)},
           'genes': asset}, open(OUT, 'w'))
print(f'{len(asset)} genes -> {OUT} ({os.path.getsize(OUT)//1024} KB)')
