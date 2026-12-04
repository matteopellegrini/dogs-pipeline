#!/usr/bin/env python3
"""Combine the catalogue-reference imputation with each kit's own reads at the site, and test the combination.

    catref_combine.py KITS.tsv KIT_LIST OUT_PREFIX [--err 0.01]

KITS.tsv    catref_vs_report.py output (site, kit, report call, cat_p1 = P(>=1 copy), cat_p2 = P(2), ref/alt reads)
KIT_LIST    logs/kary1112_list.tsv (published dir -> breed_result.json, for the purebred checks)

Posterior P(G | reads) ~ prior(G) * L(reads | G), G = 0/1/2 copies of the alt allele, reads independent with error e:
    L(r, a | 0) = (1-e)^r e^a,  L(r, a | 1) = 0.5^(r+a),  L(r, a | 2) = e^r (1-e)^a
The imputation prior is the catref GP (the site itself was hidden from the kit, so prior and reads are independent).
Imputed GPs are overconfident at some sites (KB homozygotes imputed as hets), so priors are tempered before use:
    prior = normalise((1 - w) * GP^tau + w / 3)        variants: tau in {1, 0.5}, floor w in {0, 0.02, 0.1}
Calls: argmax posterior; 'confident' when the posterior max >= 0.9 (the report's bar).

Checks
  purebred truth (>= 90% one breed): Golden e/e at MC1R, GSD/Beagle/Rottweiler/Doberman/Boxer E/E, Labrador/
     Flat-coat/Newfoundland KB/KB, GSD/Beagle/Husky/Basenji/Sheltie ky/ky, Poodles/PWD/Bichon curly c1/c1,
     Golden/GSD/Beagle no curly.  Reads in these kits are used (they are the realistic input).
  read thinning: kits with >= 3 reads at a site; ONE random read is the evidence, the rest are the truth
     (truth carrier = >= 2 alt among the rest; truth 'has ref' = >= 1 ref among the rest).
"""
import csv, json, math, random, sys
from collections import Counter, defaultdict

KITS, LIST, OUT = sys.argv[1:4]
args = sys.argv[4:]
E = float(args[args.index('--err') + 1]) if '--err' in args else 0.01
rows = list(csv.DictReader(open(KITS), delimiter='\t'))
pub = {l.split('\t')[0].lower(): l.split('\t')[2] for l in open(LIST)}
top = {}
for k, p in pub.items():
    try:
        b = sorted(json.load(open(f'{p}/breed_result.json'))['breed_composition'], key=lambda x: -x['proportion'])
        top[k] = (b[0].get('breed') or b[0].get('breed_name'), b[0]['proportion'])
    except Exception:
        pass

def prior(r, tau, w):
    if not r['cat_p1']:
        return None
    p1, p2 = float(r['cat_p1']), float(r['cat_p2'])
    g = [max(1 - p1, 0), max(p1 - p2, 0), max(p2, 0)]
    g = [x ** tau if x > 0 else 0 for x in g]; s = sum(g) or 1
    g = [(1 - w) * x / s + w / 3 for x in g]; s = sum(g)
    return [x / s for x in g]

def post(pr, ref, alt):
    lk = [((1 - E) ** ref) * (E ** alt), 0.5 ** (ref + alt), (E ** ref) * ((1 - E) ** alt)]
    q = [a * b for a, b in zip(pr, lk)]; s = sum(q)
    return [x / s for x in q]

def call(q):
    g = max(range(3), key=lambda i: q[i]); return g, q[g] >= 0.9

TRUTH = [('cat411', {'GOLDEN_RETRIEVER'}, 2, 'MC1R e/e Goldens'),
         ('cat411', {'GERMAN_SHEPHERD', 'BEAGLE', 'ROTTWEILER', 'DOBERMAN_PINSCHER', 'BOXER'}, 0, 'MC1R E/E GSD etc'),
         ('cat218', {'LABRADOR_RETRIEVER', 'FLAT_COATED_RETRIEVER', 'NEWFOUNDLAND'}, 2, 'KB/KB Labs etc'),
         ('cat218', {'GERMAN_SHEPHERD', 'BEAGLE', 'SIBERIAN_HUSKY', 'BASENJI', 'SHETLAND_SHEEPDOG'}, 0, 'ky/ky GSD etc'),
         ('cat280', {'STANDARD_POODLE', 'MINIATURE_POODLE', 'TOY_POODLE', 'PORTUGUESE_WATER', 'BICHON_FRISE'}, 2, 'curly Poodles etc'),
         ('cat280', {'GOLDEN_RETRIEVER', 'GERMAN_SHEPHERD', 'BEAGLE'}, 0, 'no curly Golden/GSD/Beagle')]
VARIANTS = [('report', None, None), ('imputed only', 1, 0), ('imp+reads tau1', 1, 0), ('imp+reads tau1 w.02', 1, .02),
            ('imp+reads tau1 w.1', 1, .1), ('imp+reads tau.5', .5, 0), ('imp+reads tau.5 w.02', .5, .02)]

def method_call(r, name, tau, w, ref=None, alt=None):
    if name == 'report':
        return {'0': (0, True), '1': (1, True), '2': (2, True)}.get(r['rep'], (None, False))
    pr = prior(r, tau, w)
    if pr is None:
        return (None, False)
    if name == 'imputed only':
        return call(pr)
    return call(post(pr, int(r['ref_reads']) if ref is None else ref, int(r['alt_reads']) if alt is None else alt))

out = []
out.append('== purebred truth: correct confident / confident wrong / not confident (n)')
for site, breeds, exp, lab in TRUTH:
    R = [r for r in rows if r['site'] == site and r['kit'].lower() in top and top[r['kit'].lower()][0] in breeds and top[r['kit'].lower()][1] >= 0.9]
    line = f'  {lab:28s} n={len(R):3d} |'
    for name, tau, w in VARIANTS:
        c = Counter()
        for r in R:
            g, conf = method_call(r, name, tau, w)
            c['ok' if conf and g == exp else ('wrong' if conf else 'unc')] += 1
        line += f' {name}: {c["ok"]}/{c["wrong"]}/{c["unc"]} |'
    out.append(line)

out.append('\n== read thinning (1 read as evidence, the rest as truth; kits with >= 3 reads)')
random.seed(1)
for site in ('cat411', 'cat218', 'cat001', 'cat349', 'cat280'):
    R = [r for r in rows if r['site'] == site and int(r['ref_reads']) + int(r['alt_reads']) >= 3]
    res = defaultdict(Counter)
    for r in R:
        rr, aa = int(r['ref_reads']), int(r['alt_reads'])
        pool = ['r'] * rr + ['a'] * aa; random.shuffle(pool)
        ev, rest = pool[0], pool[1:]
        t_alt, t_ref = rest.count('a'), rest.count('r')
        carrier = t_alt >= 2; has_ref = t_ref >= 1
        for name, tau, w in VARIANTS[1:]:
            g, conf = method_call(r, name, tau, w, ref=int(ev == 'r'), alt=int(ev == 'a'))
            if g is None:
                continue
            if carrier:
                res[name]['carriers'] += 1; res[name]['carrier called'] += g >= 1 and conf
            if not carrier and t_alt == 0 and t_ref >= 2:
                res[name]['ref-only'] += 1; res[name]['ref-only called carrier'] += g >= 1 and conf
            if carrier and has_ref:
                res[name]['true het'] += 1; res[name]['het called hom'] += g == 2 and conf
            if carrier and not has_ref and t_alt >= 3:
                res[name]['alt-only>=3'] += 1; res[name]['alt-only called hom'] += g == 2 and conf
    out.append(f'  {site} kits={len(R)}')
    for name, *_ in VARIANTS[1:]:
        c = res[name]
        out.append(f'    {name:22s} carriers found {c["carrier called"]}/{c["carriers"]} | ref-only flagged {c["ref-only called carrier"]}/{c["ref-only"]}'
                   f' | het called hom {c["het called hom"]}/{c["true het"]} | alt-only(>=3) called hom {c["alt-only called hom"]}/{c["alt-only>=3"]}')

out.append('\n== full cohort with ALL reads: confident calls and changes vs the current report')
for site in ('cat411', 'cat218', 'cat001', 'cat349', 'cat280'):
    R = [r for r in rows if r['site'] == site]
    out.append(f'  {site} kits={len(R)} report confident={sum(r["rep"] in "012" for r in R)}')
    for name, tau, w in VARIANTS[1:]:
        cc = Counter()
        for r in R:
            g, conf = method_call(r, name, tau, w)
            if g is None:
                continue
            cc['confident'] += conf
            if conf and r['rep'] in '012' and str(g) != r['rep']:
                cc[f'changes {r["rep"]}->{g}'] += 1
        out.append(f'    {name:22s} ' + ', '.join(f'{k} {v}' for k, v in sorted(cc.items())))
open(f'{OUT}.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
