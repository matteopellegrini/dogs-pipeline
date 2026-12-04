#!/usr/bin/env python3
"""Per-kit inputs for the catalogue-reference staging run (cluster/catref_stage.sh).

    catref_stage_prep.py CATREF_DIR COHORT_READS.tsv.gz OUT_DIR

From the validated sites' cohort runs (CATREF_DIR/val/<site>.cohort.tsv: kit GT DS GP, the site hidden from the kit)
writes, per kit:
  OUT_DIR/<kit>.tsv         site_id chrom pos ref alt gp0 gp1 gp2   (catref_calls.py format; $CATREF_CALLS)
  OUT_DIR/<kit>.reads.json  {site_id: [ref_reads, alt_reads]}       (the kit's reads at each site, for the omia step)
"""
import csv, gzip, json, os, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from catref_calls import SITES

C, READS, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
jobs = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(f'{C}/jobs.tsv') if l.strip()}
gps = defaultdict(dict)
for s in SITES:
    for x in csv.reader(open(f'{C}/val/{s}.cohort.tsv'), delimiter='\t'):
        gps[x[0].lower()][s] = x[3]
key2site = {':'.join(jobs[s][1:5]): s for s in SITES}
reads = defaultdict(dict)
with gzip.open(READS, 'rt') as f:
    head = f.readline().rstrip('\n').split('\t')
    for line in f:
        x = line.rstrip('\n').split('\t')
        s = key2site.get(':'.join(x[:4]))
        if not s:
            continue
        for k, v in zip(head[4:], x[4:]):
            if v not in ('.', ''):
                r, a = v.split(',')[:2]
                reads[k.lower()].setdefault(s, [int(r), int(a)])
n = 0
for kit, d in gps.items():
    with open(f'{OUT}/{kit}.tsv', 'w') as w:
        w.write('#site_id\tchrom\tpos\tref\talt\tgp0\tgp1\tgp2\n')
        for s, gp in sorted(d.items()):
            c, p, r, a = SITES[s]
            w.write(f'{s}\t{c}\t{p}\t{r}\t{a}\t' + '\t'.join(gp.split(',')) + '\n')
    json.dump(reads.get(kit, {}), open(f'{OUT}/{kit}.reads.json', 'w'))
    n += 1
print(f'{n} kits prepared in {OUT}')
