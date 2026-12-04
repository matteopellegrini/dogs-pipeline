#!/usr/bin/env python3
"""PCA plot + outlier table for every genotyped dog (step 4, local).

    build_plot.py WORK_DIR REPO_DIR [OUT_NAME] [DROP_SOURCES]

Reads WORK/pcs.tsv, eig.tsv, customer_labels.tsv; labels Dog10K dogs by breed code prefix,
SRA dogs from analysis/sra_meta/sra_biosample_metadata.tsv. Writes WORK/pca_all.html and
WORK/outliers.tsv. Outliers: kNN score above the fit set's 99.9th percentile (from pca_fit.py),
among dogs with call rate >= 0.2, plus excess heterozygosity (F z < -5 within each source;
high F is not flagged: purebreds are legitimately inbred).
"""
import sys, json, csv
import numpy as np

W, R = sys.argv[1:3]
NAME = sys.argv[3] if len(sys.argv) > 3 else 'pca_all'
DROP = set(sys.argv[4].split(',')) if len(sys.argv) > 4 else set()
rows = [r for r in csv.DictReader(open(f'{W}/pcs.tsv'), delimiter='\t') if r['source'] not in DROP]
eig = list(csv.DictReader(open(f'{W}/eig.tsv'), delimiter='\t'))
d10 = json.load(open(f'{R}/breed_panel_inputs/harmonized_country.json'))
meta = {r['biosample']: r for r in csv.DictReader(open(f'{R}/analysis/sra_meta/sra_biosample_metadata.tsv'), delimiter='\t')}
cust = {r['id']: r for r in csv.DictReader(open(f'{W}/customer_labels.tsv'), delimiter='\t')}

def nice(code):
    return code.replace('_', ' ').title() if code else ''

for r in rows:
    s, i = r['source'], r['id']
    r['breed'], r['depth'], r['flag'] = '', '', ''
    if s == 'dog10k':
        code = next((d10[i[:n]] for n in (len(i.rstrip('0123456789')), 6, 4) if i[:n] in d10), '')
        r['breed'] = nice(code)
    elif s == 'sra':
        m = meta.get(i, {})
        ob = m.get('our_breed') or ''
        r['breed'] = (m.get('breed_reported') or ob) if any(ch.isdigit() for ch in ob) else (ob or m.get('breed_reported') or '')
        r['depth'], r['flag'] = m.get('mapped_depth', ''), m.get('qc_flag', '')
    elif s == 'customer':
        c = cust.get(i, {})
        if c.get('top_breed'):
            r['breed'] = f"{c['top_breed']} {float(c['top_pct']):.0%}"
        r['depth'] = c.get('depth', '')

PC = np.array([[float(r[f'PC{k}']) for k in range(1, 11)] for r in rows])
fit = np.array([r['fit'] == '1' for r in rows])
call = np.array([float(r['call_rate']) for r in rows])
knn = np.array([float(r['knn5']) for r in rows])
F = np.array([float(r['F']) if r['F'] not in ('nan', '') else np.nan for r in rows])
src = np.array([r['source'] for r in rows])
ok = call >= 0.2

# nearest labelled fit dog, to tell "rare breed" from "bad sample"
fi = np.where(fit & np.array([bool(r['breed']) for r in rows]))[0]
near = [''] * len(rows)
for a in range(0, len(rows), 1000):
    d = ((PC[a:a+1000, None, :] - PC[None, fi, :]) ** 2).sum(-1)
    for j, row in enumerate(d):
        o = np.argsort(row)
        o = o[fi[o] != a + j][:3]
        near[a + j] = '; '.join(rows[fi[k]]['breed'] for k in o)

thr = np.percentile(knn[fit], 99.9)
Fz = np.full(len(rows), np.nan)
for s in np.unique(src):
    k = (src == s) & ok & np.isfinite(F)
    med = np.median(F[k]); mad = np.median(np.abs(F[k] - med)) * 1.4826
    Fz[k] = (F[k] - med) / mad
why = []
for i in range(len(rows)):
    w = []
    if not ok[i]:
        w.append('low call rate')
    else:
        if knn[i] > thr: w.append('far from every reference dog')
        if Fz[i] < -5: w.append('excess heterozygosity')
    why.append(', '.join(w))
flag = np.array([bool(w) and w != 'low call rate' for w in why])

with open(f'{W}/{NAME}_outliers.tsv', 'w') as f:
    f.write('source\tid\treason\tknn5\tF\tF_z\tcall_rate\tdepth\tlabel\tsra_qc_flag\tnearest_reference_breeds\tPC1\tPC2\n')
    for i in sorted(np.where(flag)[0], key=lambda i: -knn[i]):
        r = rows[i]
        f.write(f"{r['source']}\t{r['id']}\t{why[i]}\t{knn[i]:.1f}\t{F[i]:.3f}\t{Fz[i]:.1f}\t{call[i]:.3f}\t{r['depth']}\t{r['breed']}\t{r['flag']}\t{near[i]}\t{PC[i,0]:.1f}\t{PC[i,1]:.1f}\n")

ve = [float(e['var_explained']) for e in eig]
data = {'src': src.tolist(), 'id': [r['id'] for r in rows], 'breed': [r['breed'] for r in rows],
        'depth': [r['depth'] for r in rows], 'call': np.round(call, 3).tolist(),
        'F': [None if not np.isfinite(x) else round(float(x), 3) for x in F], 'knn': np.round(knn, 1).tolist(),
        'why': why, 'near': near, 'pc': np.round(PC, 2).tolist(), 've': ve, 'thr': round(float(thr), 1)}
counts = {s: int((src == s).sum()) for s in np.unique(src)}
nflag = {s: int((flag & (src == s)).sum()) for s in np.unique(src)}
nlow = {s: int((~ok & (src == s)).sum()) for s in np.unique(src)}
html = open(f'{R}/analysis/pca_all/pca_template.html').read()
html = html.replace('__DATA__', json.dumps(data, separators=(',', ':')))
html = html.replace('__COUNTS__', json.dumps({'n': counts, 'flag': nflag, 'low': nlow}))
open(f'{W}/{NAME}.html', 'w').write(html)
print('dogs', counts, '\nflagged', nflag, '\nlow call', nlow, '\nthreshold', round(thr, 1))
