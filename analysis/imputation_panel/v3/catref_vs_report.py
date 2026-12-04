#!/usr/bin/env python3
"""Compare the catalogue-reference imputation (catref_kits.sh output) with what the published reports say now.

    catref_vs_report.py KIT_LIST CATREF_DIR COHORT_READS.tsv.gz OUT_PREFIX SITE...

KIT_LIST    logs/kary1112_list.tsv (name, barcode, published results dir, work dir)
Per site and kit: the report's call (omia_result.json, variants[site_id][kit]: zygosity, call_confidence, basis,
p_carrier, p_two, site_reads), the catref call (val/<site>.cohort.tsv: GT DS GP), and the kit's own reads at the site.
Classes: report = 0 / 1 / 2 copies when zygosity is ref/ref, het, alt/alt (hom); 'unc' otherwise (uncertain, no call).
         catref = argmax GP; 'confident' when max GP >= 0.9 (the report's own high-confidence bar).
Reads as partial truth: >= 2 alt reads = carrier; >= 2 ref and >= 2 alt = at least het;
                        >= 4 reads, 0 alt = probably not a carrier (a het is missed 1 time in 16 at 4 reads).
Outputs OUT_PREFIX.kits.tsv (one row per site x kit) and OUT_PREFIX.summary.txt.
"""
import csv, gzip, json, os, sys
from collections import Counter, defaultdict

KITS, C, READS, OUT = sys.argv[1:5]
SITES = sys.argv[5:]
jobs = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(f'{C}/jobs.tsv') if l.strip()}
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
                reads[s].setdefault(k.lower(), (int(r), int(a)))

imp = {}
for s in SITES:
    d = {}
    for x in csv.reader(open(f'{C}/val/{s}.cohort.tsv'), delimiter='\t'):
        gp = [float(v) for v in x[3].split(',')]
        d[x[0].lower()] = (gp, float(x[2]))
    imp[s] = d

rows = []
for line in open(KITS):
    name, barcode, pub = line.rstrip('\n').split('\t')[:3]
    f = f'{pub}/omia_result.json'
    if not os.path.exists(f):
        continue
    o = json.load(open(f))
    by = {v.get('site_id'): v for v in o.get('variants', [])}
    for s in SITES:
        v = by.get(s, {})
        e = next((v[k] for k in v if isinstance(v[k], dict) and k.lower() == name.lower()), None)
        if e is None:
            e = next((v[k] for k in v if isinstance(v[k], dict) and 'zygosity' in v[k]), {})
        z = e.get('zygosity', 'missing')
        rep = {'ref/ref': '0', 'het': '1', 'alt/alt': '2', 'hom': '2', 'hom_alt': '2'}.get(z, 'unc')
        gp, ds = imp[s].get(name.lower(), (None, None))
        if gp:
            cls = str(max(range(3), key=lambda i: gp[i])); conf = max(gp) >= 0.9
        else:
            cls, conf = 'none', False
        r, a = reads[s].get(name.lower(), (0, 0))
        truth = 'carrier' if a >= 2 else ('clear?' if r + a >= 4 and a == 0 else '')
        rows.append(dict(site=s, kit=name, rep_zyg=z, rep=rep, rep_conf=e.get('call_confidence', ''), rep_basis=e.get('basis', ''),
                         rep_pcar=e.get('p_carrier', ''), rep_reads=e.get('site_reads', ''), cat=cls, cat_conf=int(conf),
                         cat_p1=f'{1 - gp[0]:.3f}' if gp else '', cat_p2=f'{gp[2]:.3f}' if gp else '', ref_reads=r, alt_reads=a, reads=truth))

cols = list(rows[0])
with open(f'{OUT}.kits.tsv', 'w') as w:
    w.write('\t'.join(cols) + '\n')
    for r in rows:
        w.write('\t'.join(str(r[c]) for c in cols) + '\n')

out = []
for s in SITES:
    R = [r for r in rows if r['site'] == s]
    g = jobs[s]
    out.append(f'== {s} {g[1]}:{g[2]} {g[3]}>{g[4]}  kits={len(R)}')
    out.append('  report calls: ' + ', '.join(f'{k} {n}' for k, n in Counter(r['rep_zyg'] for r in R).most_common()))
    out.append('  report basis: ' + ', '.join(f'{k} {n}' for k, n in Counter(r['rep_basis'] for r in R).most_common()))
    out.append('  catref: ' + ', '.join(f'{k}{" (conf)" if c else ""} {n}' for (k, c), n in sorted(Counter((r['cat'], r['cat_conf']) for r in R).items())))
    t = Counter((r['rep'], r['cat'] + ('*' if r['cat_conf'] else '')) for r in R)
    out.append('  report (rows) x catref (cols, * = max GP >= 0.9):')
    cc = ['0*', '0', '1*', '1', '2*', '2', 'none']
    out.append('        ' + ''.join(f'{c:>7}' for c in cc))
    for rr in ['0', '1', '2', 'unc']:
        out.append(f'    {rr:>4}' + ''.join(f'{t.get((rr, c), 0):>7}' for c in cc))
    # agreement with reads where reads are informative
    for lab in ('carrier', 'clear?'):
        sub = [r for r in R if r['reads'] == lab]
        if not sub:
            continue
        if lab == 'carrier':
            rep_ok = sum(r['rep'] in ('1', '2') for r in sub); cat_ok = sum(r['cat'] in ('1', '2') for r in sub)
            rep_unc = sum(r['rep'] == 'unc' for r in sub)
            out.append(f'  kits with >=2 alt reads (carriers): {len(sub)} | report says carrier {rep_ok}, uncertain {rep_unc} | catref says carrier {cat_ok}')
        else:
            rep_bad = sum(r['rep'] in ('1', '2') for r in sub); cat_bad = sum(r['cat'] in ('1', '2') for r in sub)
            rep_unc = sum(r['rep'] == 'unc' for r in sub)
            out.append(f'  kits with >=4 reads, no alt (probably clear): {len(sub)} | report says carrier {rep_bad}, uncertain {rep_unc} | catref says carrier {cat_bad}')
    unc = [r for r in R if r['rep'] == 'unc']
    if unc:
        out.append(f'  report-uncertain kits that catref calls confidently: {sum(r["cat_conf"] for r in unc)} of {len(unc)} '
                   f'({", ".join(f"{k} {n}" for k, n in Counter(r["cat"] for r in unc if r["cat_conf"]).most_common())})')
    dis = [r for r in R if r['rep'] in ('0', '1', '2') and r['cat'] in ('0', '1', '2') and r['rep'] != r['cat'] and r['cat_conf'] and r['rep_conf'] == 'high']
    out.append(f'  both confident but different: {len(dis)} ' + ', '.join(f'report {a} -> catref {b}: {n}' for (a, b), n in Counter((r['rep'], r['cat']) for r in dis).most_common()))
open(f'{OUT}.summary.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
