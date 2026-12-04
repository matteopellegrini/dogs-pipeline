#!/usr/bin/env python3
"""Compare per-kit catalogue-reference calls (catref_kit.sh) with the cohort run (results_catref/_calls) for test kits.

    catref_kit_check.py COHORT_CALLS_DIR KIT_OUT_ROOT kit [kit ...]

Per site: max |GP difference|, read counts, and the decision (catref_calls.decide, coat rule; ATP7B disease rule)
from each source. Prints a per-site agreement summary.
"""
import json, os, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import catref_calls as crc

RULE = {'cat001': 'disease'}
cdir, kroot, kits = sys.argv[1], sys.argv[2], sys.argv[3:]
agree, dgp, reads_same = Counter(), {}, Counter()
for k in kits:
    a = crc.load(f'{cdir}/{k}.tsv'); b = crc.load(f'{kroot}/{k}/calls.tsv')
    ra = json.load(open(f'{cdir}/{k}.reads.json')) if os.path.exists(f'{cdir}/{k}.reads.json') else {}
    rb = json.load(open(f'{kroot}/{k}/reads.json')) if os.path.exists(f'{kroot}/{k}/reads.json') else {}
    for s in crc.SITES:
        if s not in a or s not in b:
            agree[(s, 'missing ' + ('cohort' if s not in a else 'kit'))] += 1
            continue
        d = max(abs(x - y) for x, y in zip(a[s]['gp'], b[s]['gp']))
        dgp[s] = max(dgp.get(s, 0), d)
        r1, r2 = ra.get(s, [0, 0]), rb.get(s, [0, 0])
        reads_same[(s, list(r1) == list(r2))] += 1
        da = crc.decide(crc.posterior(a[s]['gp'], *r1), RULE.get(s, 'coat'))
        db = crc.decide(crc.posterior(b[s]['gp'], *r2), RULE.get(s, 'coat'))
        same = (da and da[0]) == (db and db[0])
        agree[(s, 'same' if same else 'DIFF')] += 1
        if not same or d > 0.1:
            print(f'{k} {s} cohort GP {a[s]["gp"]} reads {r1} -> {da} | kit GP {b[s]["gp"]} reads {r2} -> {db}')
for s in crc.SITES:
    print(s, {k[1]: v for k, v in agree.items() if k[0] == s}, f'max|dGP| {dgp.get(s, 0):.3f}',
          'reads identical', reads_same.get((s, True), 0), 'differ', reads_same.get((s, False), 0))
