#!/usr/bin/env python3
"""
Recompute only the read-depth copy-number trait cards (catalogue loci of type cnv_del / cnv_dup:
SLC45A2 albinism, ALX4 blue eyes) in an existing traits_result.json with the current trait_stage.py
engine, leaving every other card untouched (no BCF / omia / catref needed).

  patch_cnv_traits.py <trait_catalog.json> <traits_result.json> --bam <markdup.bam> [--out <file>] [--dry]

Prints one line per CNV card: CHANGED|SAME <trait> <old genotype> -> <new genotype> [<new confidence>].
Writes --out (default: in place) only when a card's genotype, result or confidence changed; exit 0 either
way. The eye colour card (top-level `eye_colour`) is NOT recomputed here: run eye_colour.py afterwards.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pysam
import trait_stage as ts

KEYS = ('genotype', 'result', 'confidence', 'status')


def main():
    a = sys.argv[1:]
    if len(a) < 2 or '--bam' not in a:
        sys.exit(__doc__)
    cat_path, tr_path = a[:2]
    out = a[a.index('--out') + 1] if '--out' in a else tr_path
    cat = json.load(open(cat_path))
    doc = json.load(open(tr_path))
    bam = pysam.AlignmentFile(a[a.index('--bam') + 1], 'rb')
    idx = {t['id']: i for i, t in enumerate(doc['traits'])}
    changed = False
    for tr in cat['traits']:
        if not any(l.get('type') in ('cnv_del', 'cnv_dup') for l in tr['loci']):
            continue
        new = ts.trait_entry(tr, None, bam, None, {})
        old = doc['traits'][idx[tr['id']]] if tr['id'] in idx else {}
        diff = any(old.get(k) != new.get(k) for k in KEYS)
        changed |= diff
        print('CHANGED' if diff else 'SAME', tr['id'], old.get('genotype'), '->', new['genotype'], f"[{new['confidence']}]")
        if tr['id'] in idx: doc['traits'][idx[tr['id']]] = new
        else: doc['traits'].append(new)
    if changed and '--dry' not in a:
        tmp = out + '.tmp'
        with open(tmp, 'w') as f:
            json.dump(doc, f, indent=2)
        os.replace(tmp, out)


if __name__ == '__main__':
    main()
