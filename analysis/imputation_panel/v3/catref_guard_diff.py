#!/usr/bin/env python3
"""Kits whose catalogue-reference decision changes with the read-conflict guard (catref_calls.posterior floor).

    catref_guard_diff.py CALLS_DIR > kits.tsv      (CALLS_DIR = results_catref/_calls: <kit>.tsv + <kit>.reads.json)

Compares decide(posterior(..., floor=0)) (as published 2026-12-03, tag cr1203) with the guarded posterior, per site.
Prints kit, site, reads, old decision, new decision; a summary goes to stderr.
"""
import glob, json, os, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import catref_calls as crc

RULE = {'cat001': 'disease'}
cdir = sys.argv[1]
n, ch = 0, Counter()
for f in sorted(glob.glob(f'{cdir}/*.tsv')):
    k = os.path.basename(f)[:-4]
    calls = crc.load(f)
    rj = f'{cdir}/{k}.reads.json'
    reads = json.load(open(rj)) if os.path.exists(rj) else {}
    for s, c in calls.items():
        r, a = reads.get(s, [0, 0])
        old = crc.decide(crc.posterior(c['gp'], r, a, floor=0), RULE.get(s, 'coat'))
        new = crc.decide(crc.posterior(c['gp'], r, a), RULE.get(s, 'coat'))
        n += 1
        if old != new:
            ch[(s, old and old[0], new and new[0])] += 1
            print(f'{k}\t{s}\t{r},{a}\t{old}\t{new}\t{"/".join(f"{x:.2f}" for x in c["gp"])}')
print(f'site calls {n}, changed {sum(ch.values())}', file=sys.stderr)
for key, v in sorted(ch.items(), key=lambda kv: str(kv[0])):
    print(' ', key, v, file=sys.stderr)
