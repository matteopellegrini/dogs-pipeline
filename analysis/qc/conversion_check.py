#!/usr/bin/env python3
"""Stage 1 guard: is this a bisulfite / enzymatic-methyl (converted) library?

Usage: conversion_check.py R1.fastq.gz R2.fastq.gz OUT.json [N_PAIRS]

Converted libraries turn nearly every unmethylated C into T, so in a read pair one
read has almost no C and its mate almost no G (directional: R1 C-poor + R2 G-poor;
PBAT / non-directional: the mirror). Ordinary dog DNA is ~20% C and ~20% G on both
reads, and a 100-150 bp read with <3% C AND a mate with <3% G essentially never
happens by chance. The fraction of such pairs is the converted fraction.

Exit code is always 0; the caller acts on 'verdict':
  converted     >= 20% of pairs flagged -> refuse the run (wrong library type)
  contaminated  >= 2%  of pairs flagged -> run, but hold from publishing
  ok            otherwise
Measured 2026-12-20 (200k pairs each): ordinary WGS kits 0.04-0.18% (AT-rich reads);
a heavily deaminated (damaged, not converted) kit 0.27%; a DT bisulfite delivery 53%;
a TBS-PL targeted-bisulfite delivery 39% (not every converted pair passes the 3% cut,
CpG-rich and short reads miss it). Chemical C>T damage spreads 1-2 changes over many
reads and does NOT trip this check; that is a different problem.
"""
import gzip, json, sys

LOW = 0.03
FAIL, HOLD = 0.20, 0.02


def reads(path, n):
    with gzip.open(path, 'rt') as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.strip()
                if i // 4 + 1 >= n:
                    return


def main():
    r1p, r2p, out = sys.argv[1:4]
    n = int(sys.argv[4]) if len(sys.argv) > 4 else 200_000
    pairs = conv = 0
    tot = {'r1': [0] * 4, 'r2': [0] * 4}
    for s1, s2 in zip(reads(r1p, n), reads(r2p, n)):
        if len(s1) < 50 or len(s2) < 50:
            continue
        c1, g1, c2, g2 = s1.count('C'), s1.count('G'), s2.count('C'), s2.count('G')
        for k, s, c, g in (('r1', s1, c1, g1), ('r2', s2, c2, g2)):
            t = tot[k]
            t[0] += s.count('A'); t[1] += c; t[2] += g; t[3] += s.count('T')
        l1, l2 = len(s1), len(s2)
        pairs += 1
        if (c1 < LOW * l1 and g2 < LOW * l2) or (g1 < LOW * l1 and c2 < LOW * l2):
            conv += 1
    frac = conv / pairs if pairs else 0.0
    comp = {k: {b: round(100 * v / max(sum(t), 1), 1) for b, v in zip('ACGT', t)} for k, t in tot.items()}
    verdict = 'converted' if frac >= FAIL else 'contaminated' if frac >= HOLD else 'ok'
    json.dump({'pairs_sampled': pairs, 'converted_pairs': conv, 'converted_fraction': round(frac, 5),
               'composition_pct': comp, 'verdict': verdict,
               'thresholds': {'read_low_base': LOW, 'refuse': FAIL, 'hold': HOLD}}, open(out, 'w'), indent=1)
    print(f'conversion check: {conv}/{pairs} pairs converted ({100 * frac:.2f}%) -> {verdict}')


if __name__ == '__main__':
    main()
