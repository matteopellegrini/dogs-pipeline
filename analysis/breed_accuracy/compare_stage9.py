#!/usr/bin/env python3
"""Live vs staged stage-9 breed results across the cohort (the deploy gate for a new breed panel).

    compare_stage9.py LIST STAGE_ROOT OUT_PREFIX        (LIST rows: name, barcode, pub dir, work dir)

Per kit with STAGE_ROOT/<base>/.done: breed_composition as the app shows it (breed_name, display groups), top-1,
and the shares. Reports
  - top-1 changes (by display name), with the before/after shares;
  - per display breed: kits at >= 5% live vs staged (the 2026-10-29 lesson: a rare breed must not multiply);
  - new display names appearing at >= 5% and at >= 1%;
  - mean absolute share change per kit (sum over breeds / 2) distribution.
Writes OUT_PREFIX.summary.txt and OUT_PREFIX.kits.tsv.
"""
import json, os, sys
from collections import Counter

LIST, ROOT, OUT = sys.argv[1:4]


def comp(p):
    try:
        d = json.load(open(p))
    except (OSError, ValueError):
        return None
    out = Counter()
    for e in d.get('breed_composition', []):
        out[e.get('breed_name') or e.get('breed')] += float(e.get('proportion', 0))
    return out


rows, top_ch, tv = [], Counter(), []
ge5_old, ge5_new, ge1_old, ge1_new = Counter(), Counter(), Counter(), Counter()
seen_old = set()
n = 0
for line in open(LIST):
    f = line.rstrip('\n').split('\t')
    if len(f) < 3:
        continue
    pub = f[2]; base = os.path.basename(pub)
    st = os.path.join(ROOT, base)
    if not os.path.exists(os.path.join(st, '.done')):
        continue
    a, b = comp(os.path.join(pub, 'breed_result.json')), comp(os.path.join(st, 'breed_result.json'))
    if not a or not b:
        continue
    n += 1
    for k, v in a.items():
        seen_old.add(k)
        if v >= 0.05: ge5_old[k] += 1
        if v >= 0.01: ge1_old[k] += 1
    for k, v in b.items():
        if v >= 0.05: ge5_new[k] += 1
        if v >= 0.01: ge1_new[k] += 1
    t1a, t1b = max(a, key=a.get), max(b, key=b.get)
    d = sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2
    tv.append(d)
    if t1a != t1b:
        top_ch[(t1a, t1b)] += 1
    rows.append((f[0], t1a, round(a[t1a], 3), t1b, round(b[t1b], 3), round(d, 3),
                 '; '.join(f'{k} {a.get(k, 0):.2f}->{b.get(k, 0):.2f}' for k in sorted(set(a) | set(b), key=lambda k: -abs(a.get(k, 0) - b.get(k, 0)))[:4])))

tv.sort()
q = lambda p: tv[min(len(tv) - 1, int(p * len(tv)))] if tv else 0
L = [f'kits compared: {n}',
     f'share moved per kit (total variation): median {q(0.5):.3f}, p90 {q(0.9):.3f}, p99 {q(0.99):.3f}, max {q(1.0) if tv else 0:.3f}',
     f'kits moving >= 10%: {sum(1 for x in tv if x >= 0.10)}, >= 20%: {sum(1 for x in tv if x >= 0.20)}',
     f'top-1 changed: {sum(top_ch.values())}']
L += [f'  {a} -> {b}: {c}' for (a, b), c in top_ch.most_common(40)]
L.append('\nper breed, kits at >= 5% (live -> staged), changes of >= 3 kits or >= 50%:')
for k in sorted(set(ge5_old) | set(ge5_new), key=lambda k: -(ge5_new[k] - ge5_old[k])):
    o, w = ge5_old[k], ge5_new[k]
    if abs(w - o) >= 3 or (o and abs(w - o) / o >= 0.5 and abs(w - o) >= 2) or (o == 0 and w > 0):
        L.append(f'  {k}: {o} -> {w}')
newnames = [k for k in ge1_new if k not in seen_old]
L.append('\nnames never seen in the live results: ' + (', '.join(f'{k} (>=1% {ge1_new[k]}, >=5% {ge5_new[k]})' for k in newnames) or 'none'))
open(OUT + '.summary.txt', 'w').write('\n'.join(L) + '\n')
with open(OUT + '.kits.tsv', 'w') as fh:
    fh.write('kit\ttop1_live\tshare\ttop1_staged\tshare\ttv\tbiggest moves\n')
    for r in sorted(rows, key=lambda r: -r[5]):
        fh.write('\t'.join(map(str, r)) + '\n')
print('\n'.join(L))
