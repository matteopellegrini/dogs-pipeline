#!/usr/bin/env python3
"""Published vs catalogue-reference staging (results_catref/<base>): what would change in the reports.

    catref_stage_compare.py LIST STAGE_ROOT OUT_PREFIX       (LIST rows: name, barcode, pub dir, work dir)

Per kit with a finished staging copy (.done):
  coat_color.json  loci E, K, B: genotype + confidence ('?' in an allele = shown as "not determined" in the app);
                   every other locus too, as a check that nothing else moved; summary predicted colour / pattern
  traits_result.json  the curl trait (KRT71), and every other trait as the same check
  omia_result.json    the MC1R e1, TYRP1 bs, KRT71 c1, ATP7B and KB entries (zygosity / confidence)
Writes OUT_PREFIX.kits.tsv (one row per kit x item that changed) and OUT_PREFIX.summary.txt.
"""
import json, os, sys
from collections import Counter, defaultdict

LIST, ROOT, OUT = sys.argv[1:4]
SITES = {'cat411': 'MC1R e1 (recessive red)', 'cat349': 'TYRP1 bs (brown)', 'cat280': 'KRT71 c1 (curly)',
         'cat001': 'ATP7B (copper toxicosis)', 'cat218': 'CBD103 KB'}


def load(p):
    try:
        return json.load(open(p))
    except (OSError, ValueError):
        return None


def gt_of(locus):
    if not locus:
        return 'missing'
    a = locus.get('predicted_alleles') or ['?', '?']
    return '/'.join(str(x) for x in a)


def shown(g, conf):
    """How the app shows a coat locus (dogs-app CoatColorPanel locusView): a guessed allele ('e?') or no read allele
    -> not determined; a definite allele next to '?' -> that allele + 'second copy not determined'; else the call."""
    a = g.split('/')
    if g == 'missing' or any('?' in x and x != '?' for x in a) or all(x == '?' for x in a):
        return 'not determined'
    known = [x for x in a if x != '?']
    return g if len(known) == len(a) else f"{'/'.join(known)} + ? (second copy not determined)"


def omia_gt(o, sid):
    for v in (o or {}).get('variants', []):
        if v.get('site_id') == sid:
            e = next((v[k] for k in v if isinstance(v[k], dict) and 'zygosity' in v[k]), None)
            return (e or {}).get('zygosity', 'missing'), (e or {}).get('call_confidence', '')
    return 'missing', ''


rows, n = [], 0
coat_change = defaultdict(Counter); coat_shown = defaultdict(Counter); other_coat = Counter()
trait_change = Counter(); other_trait = Counter(); omia_change = defaultdict(Counter); summary_change = Counter()
for line in open(LIST):
    f = line.rstrip('\n').split('\t')
    if len(f) < 3:
        continue
    name, pub = f[0], f[2]
    st = os.path.join(ROOT, os.path.basename(pub))
    if not os.path.exists(f'{st}/.done'):
        continue
    n += 1
    c0, c1 = load(f'{pub}/coat_color.json'), load(f'{st}/coat_color.json')
    if c0 and c1:
        L0, L1 = c0.get('loci', {}), c1.get('loci', {})
        for locus in sorted(set(L0) | set(L1)):
            g0, g1 = gt_of(L0.get(locus)), gt_of(L1.get(locus))
            k0 = (L0.get(locus) or {}).get('confidence', ''); k1 = (L1.get(locus) or {}).get('confidence', '')
            if locus in ('E', 'K', 'B'):
                coat_change[locus][(g0, g1)] += 1
                coat_shown[locus][(shown(g0, k0), shown(g1, k1))] += 1
                if g0 != g1:
                    rows.append((name, f'coat {locus}', g0, g1))
            elif g0 != g1 or k0 != k1:
                other_coat[locus] += 1
                rows.append((name, f'coat {locus} (unexpected)', f'{g0} {k0}', f'{g1} {k1}'))
        s0, s1 = c0.get('summary', {}), c1.get('summary', {})
        for k in ('predicted_base_color', 'predicted_pattern'):
            if s0.get(k) != s1.get(k):
                summary_change[k] += 1
        b0, b1 = s0.get('predicted_base_color') or '', s1.get('predicted_base_color') or ''
        h0, h1 = b0.startswith('Not resolved'), b1.startswith('Not resolved')
        kind = ('unchanged' if b0 == b1 else 'hedged -> definite' if h0 and not h1 else
                'definite -> hedged' if h1 and not h0 else 'hedged -> other hedge' if h0 else 'definite -> different definite')
        summary_change[f'colour: {kind}'] += 1
        if kind != 'unchanged':
            rows.append((name, f'colour {kind}', b0[:90], b1[:90]))
    t0, t1 = load(f'{pub}/traits_result.json'), load(f'{st}/traits_result.json')
    if t0 and t1:
        T0 = {t['id']: t for t in t0.get('traits', [])}; T1 = {t['id']: t for t in t1.get('traits', [])}
        for tid in set(T0) | set(T1):
            a, b = T0.get(tid, {}), T1.get(tid, {})
            ka, kb = (a.get('genotype'), a.get('result')), (b.get('genotype'), b.get('result'))
            if tid == 'curl':
                trait_change[(a.get('result') or 'no call', b.get('result') or 'no call')] += 1
                if ka != kb:
                    rows.append((name, 'trait curl', f'{ka[0]} {ka[1]}', f'{kb[0]} {kb[1]}'))
            elif ka != kb:
                other_trait[tid] += 1
                rows.append((name, f'trait {tid} (unexpected)', f'{ka[0]} {ka[1]}', f'{kb[0]} {kb[1]}'))
    o0, o1 = load(f'{pub}/omia_result.json'), load(f'{st}/omia_result.json')
    for sid in SITES:
        z0, z1 = omia_gt(o0, sid), omia_gt(o1, sid)
        omia_change[sid][(z0[0], z1[0])] += 1
        if z0[0] != z1[0]:
            rows.append((name, f'omia {sid}', '/'.join(z0), '/'.join(z1)))

out = [f'kits compared: {n}']
for locus, lab in (('E', 'E locus (MC1R)'), ('K', 'K locus (KB)'), ('B', 'B locus (brown)')):
    c = coat_shown[locus]
    before = Counter(); after = Counter()
    for (a, b), k in c.items():
        before[a] += k; after[b] += k
    out.append(f'\n== {lab}: as shown in the app')
    out.append('  before: ' + ', '.join(f'{k} {v}' for k, v in before.most_common()))
    out.append('  after : ' + ', '.join(f'{k} {v}' for k, v in after.most_common()))
    out.append('  changes: ' + ', '.join(f'{a} -> {b}: {k}' for (a, b), k in c.most_common() if a != b))
out.append('\n== coat summary changed: ' + ', '.join(f'{k} {v}' for k, v in summary_change.items()))
out.append('== other coat loci changed (should be 0): ' + (', '.join(f'{k} {v}' for k, v in other_coat.items()) or 'none'))
out.append('\n== curl trait (KRT71): changes')
out += [f'  {a} -> {b}: {k}' for (a, b), k in trait_change.most_common() if a != b]
out.append('== other traits changed (should be 0): ' + (', '.join(f'{k} {v}' for k, v in other_trait.items()) or 'none'))
for sid, lab in SITES.items():
    c = omia_change[sid]
    out.append(f'\n== {lab} ({sid}) in the conditions/traits table')
    out.append('  ' + ', '.join(f'{a} -> {b}: {k}' for (a, b), k in c.most_common() if a != b) + f' | unchanged {sum(k for (a, b), k in c.items() if a == b)}')
with open(f'{OUT}.kits.tsv', 'w') as w:
    w.write('kit\titem\tbefore\tafter\n')
    for r in rows:
        w.write('\t'.join(map(str, r)) + '\n')
open(f'{OUT}.summary.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
