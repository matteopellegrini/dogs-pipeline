#!/usr/bin/env python3
"""Rewrite the KB (cat218) entry of omia_result.json from the coat stage's K read call (panel_v3_apply.k_locus_genotype).

    k_locus_refresh.py COAT_JSON OMIA_JSON        (in place; prints old -> new)
Used when the coat stage's K rule changes without a 13c rerun (2026-12-03 KB CNV rule, tag kb1203).
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_v3_apply import k_locus_genotype, is_gt, KB_SITE

coat, path = json.load(open(sys.argv[1])), sys.argv[2]
o = json.load(open(path))
for v in o.get('variants', []):
    if v.get('site_id') != KB_SITE:
        continue
    key = next((k for k in v if is_gt(v[k])), None)
    if key is None:
        continue
    g = k_locus_genotype(coat, v[key])
    if g:
        print(f"KB {v[key].get('zygosity')}/{v[key].get('call_confidence')} -> {g['zygosity']}/{g['call_confidence']}")
        v[key] = g
tmp = path + '.tmp'
json.dump(o, open(tmp, 'w'), indent=1)
os.replace(tmp, path)
