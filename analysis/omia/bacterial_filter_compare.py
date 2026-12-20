#!/usr/bin/env python3
"""Compare Panel v3 scores with and without the bacterial-read filter (cluster/bactfilt_ab.sh output).

    bacterial_filter_compare.py AB_DIR SITES.tsv
"""
import sys, os, glob, collections, numpy as np
AB, SITES = sys.argv[1:3]
flag = {l.split('\t')[4]: l.split('\t')[5] for l in open(SITES) if not l.startswith('chrom')}
per = collections.defaultdict(list); other_changed = []; n = 0; red = []
for d in sorted(glob.glob(f'{AB}/*/')):
    k = os.path.basename(d.rstrip('/'))
    try:
        a = np.load(f'{d}score_off/bp_p_carrier.npz'); b = np.load(f'{d}score_on/bp_p_carrier.npz')
    except OSError:
        continue
    n += 1
    sid = [str(s) for s in a['sid']]
    for i, s in enumerate(sid):
        ca, cb = str(a['call'][i, 0]), str(b['call'][i, 0])
        if s in flag:
            per[s].append((k, int(a['reads'][i, 0]), int(b['reads'][i, 0]), float(a['p'][i, 0]), float(b['p'][i, 0]), ca, cb))
        elif ca != cb or abs(float(a['p'][i, 0]) - float(b['p'][i, 0])) > 1e-6:
            other_changed.append((k, s, ca, cb))
    if os.path.exists(f'{d}kit_on/bacterial_reads.tsv'):
        for l in list(open(f'{d}kit_on/bacterial_reads.tsv'))[1:]:
            x = l.rstrip('\n').split('\t'); red.append((int(x[4]), int(x[5])))
print(f'kits scored both ways: {n}')
print(f'other catalogue sites changed: {len(other_changed)}', other_changed[:5])
q, dr = sum(r[0] for r in red), sum(r[1] for r in red)
print(f'filtered sites: {dr} of {q} MAPQ>=20 reads dropped ({dr / max(q, 1):.0%})')
for s, v in per.items():
    ch = collections.Counter((x[5], x[6]) for x in v)
    ra, rb = np.array([x[1] for x in v]), np.array([x[2] for x in v])
    pa, pb = np.array([x[3] for x in v]), np.array([x[4] for x in v])
    print(f'\n{flag[s]} ({s}): reads used median {np.median(ra):.0f} -> {np.median(rb):.0f} (max {ra.max()} -> {rb.max()}); '
          f'P(carrier) mean {pa.mean():.4f} -> {pb.mean():.4f}, max {pa.max():.3f} -> {pb.max():.3f}')
    for (ca, cb), c in ch.most_common():
        print(f'   {ca:>10s} -> {cb:<10s} {c}')
    for x in v:
        if x[5] != x[6] or abs(x[3] - x[4]) > 0.05:
            print(f'   {x[0]}: reads {x[1]}->{x[2]}  p {x[3]:.3f}->{x[4]:.3f}  {x[5]}->{x[6]}')
