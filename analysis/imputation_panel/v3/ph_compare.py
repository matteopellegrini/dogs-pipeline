#!/usr/bin/env python3
"""Where do pseudo-haploid genomes sit? Allele mismatch of each pseudo-haploid genome against reference genomes' direct
calls (DP >= 5) at the sites both cover: P(a random allele of the reference genotype != the pseudo-haploid allele).
Lower = closer. Reported for all sites and transversions only (immune to C>T/G>A museum damage).

    ph_compare.py PH_DIR REFS.tsv OUT.tsv PH_ID [PH_ID ...]      REFS.tsv: group <tab> id (sra_panel/<id>.panel_sites.bcf)
"""
import gzip, subprocess, sys
PH, REFS, OUT = sys.argv[1:4]
ids = sys.argv[4:]
ph = {}
for i in ids:
    d = {}
    for l in gzip.open(f'{PH}/{i}.ph.tsv.gz', 'rt'):
        if l[0] == '#':
            continue
        ch, pos, r, a, al, dp, tv = l.rstrip('\n').split('\t')
        d[(ch, pos)] = (int(al), int(tv), r, a)
    ph[i] = d
    print(f'{i}: {len(d)} sites', flush=True)
union = sorted(set().union(*[set(d) for d in ph.values()]), key=lambda k: (k[0], int(k[1])))
with open(f'{PH}/_union.pos', 'w') as f:
    for ch, pos in union:
        f.write(f'{ch}\t{pos}\n')
rows = []
for line in open(REFS):
    grp, rid = line.split()[:2]
    cmd = (f"bcftools view -T {PH}/_union.pos sra_panel/{rid}.panel_sites.bcf -Ou | "
           f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\t[%DP]\\n'")
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True)
    acc = {i: [0.0, 0, 0.0, 0] for i in ids}
    for l in p.stdout:
        ch, pos, ref, alt, gt, dp = l.rstrip('\n').split('\t')
        if dp in ('.', '') or int(dp) < 5:
            continue
        g = {'0/0': 0, '0/1': 1, '1/0': 1, '1/1': 2}.get(gt.replace('|', '/'))
        if g is None:
            continue
        for i in ids:
            x = ph[i].get((ch, pos))
            if x is None or ref != x[2] or (g > 0 and alt != x[3]):
                continue
            mm = g / 2 if x[0] == 0 else (2 - g) / 2
            a = acc[i]; a[0] += mm; a[1] += 1
            if x[1]:
                a[2] += mm; a[3] += 1
    p.wait()
    for i in ids:
        a = acc[i]
        if i == rid:
            continue
        rows.append((i, grp, rid, a[1], a[0] / max(a[1], 1), a[3], a[2] / max(a[3], 1)))
        print(f'{i}\t{grp}\t{rid}\tn={a[1]}\tmm={a[0] / max(a[1], 1):.4f}\tn_tv={a[3]}\tmm_tv={a[2] / max(a[3], 1):.4f}', flush=True)
with open(OUT, 'w') as f:
    f.write('ph_id\tgroup\tref_id\tn\tmismatch\tn_tv\tmismatch_tv\n')
    for r in rows:
        f.write('\t'.join(str(x) if not isinstance(x, float) else f'{x:.5f}' for x in r) + '\n')
print('PH-COMPARE-DONE', flush=True)
