#!/usr/bin/env python3
"""
Customer-platform validation: score the UCLA dogs (GLIMPSE-imputed low-pass WGS, owner-reported
breeds in dog_details.xlsx) against one or more panel dirs with the Stage-9 estimator.

    python3 validate_ucla.py DS_DIR XLSX PANEL_DIR [PANEL_DIR ...]

Reports purebred top-1 / top-3, designer crosses (both parents in top-3), mixes (named breed in
top-3). Prints sample ids and breed names only — never owner names or emails.
"""
import glob, gzip, os, re, sys
import numpy as np
import openpyxl
from scipy.optimize import nnls
from scipy.linalg import solve_triangular
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_breeds import canonical, CROSSES, MIX_RE, SPLIT_RE, norm

ds_dir, xlsx, panels = sys.argv[1], sys.argv[2], sys.argv[3:]
# owner reports: SAMPLE NO. -> breed text (column names from the sheet header)
wb = openpyxl.load_workbook(xlsx, read_only=True); ws = wb[wb.sheetnames[0]]
rows = list(ws.iter_rows(values_only=True)); hdr = [str(h).strip() if h else '' for h in rows[0]]
i_no, i_breed = hdr.index('SAMPLE NO.'), hdr.index('BREED')
reported = {}
for r in rows[1:]:
    if r[i_no] is None or not r[i_breed]: continue
    try: reported[f'dogs-gen-{int(r[i_no])}'] = str(r[i_breed])
    except (TypeError, ValueError): continue

def load_ds(path):
    out = {}
    op = gzip.open if path.endswith('.gz') else open
    for l in op(path, 'rt'):
        c, pos, ref, alt, d = l.rstrip('\n').split('\t')[:5]
        try: out[(c, pos)] = (ref, alt, float(d))
        except ValueError: pass
    return out
dogs = {}
for p in sorted(glob.glob(f'{ds_dir}/*.tsv*')):
    sid = os.path.basename(p).split('.')[0].lower()
    if sid in reported: dogs[sid] = p
print(f'{len(dogs)} dogs with dosages and an owner report', file=sys.stderr)

def classify(text):
    t = norm(text)
    for k, (a, b) in CROSSES.items():
        if k in t: return 'cross', (a, b)
    if MIX_RE.search(t): return 'mix', [s for s in SPLIT_RE.split(MIX_RE.sub(' ', t)) if s.strip()]
    parts = [s for s in SPLIT_RE.split(t) if s.strip()]
    return ('multi' if len(parts) > 1 else 'pure'), parts

for pd in panels:
    sites = [l.rstrip('\n').split('\t') for l in open(f'{pd}/sites.tsv')][1:]
    P = np.load(f'{pd}/phat.npy'); breeds = [l.strip() for l in open(f'{pd}/breeds.txt')]
    names = [b.replace('_', ' ').title() for b in breeds]
    vocab = names
    G_cache = None
    stats = {'pure': [0, 0, 0], 'cross': [0, 0], 'mix': [0, 0], 'unmatched': 0}
    misses = []
    for sid, path in dogs.items():
        ds = load_ds(path)
        x = np.full(len(sites), np.nan)
        for i, (c, pos, a1, a2) in enumerate(sites):
            r = ds.get((c, pos))
            if not r: continue
            ref, alt, d = r
            if ref == a1 and alt == a2: x[i] = 2 - d
            elif ref == a2 and alt == a1: x[i] = d
        valid = ~np.isnan(x); Pv = P[valid]; xv = x[valid].astype(np.float32)
        A = np.vstack([Pv, np.ones((1, Pv.shape[1]), dtype=np.float32)]); b = np.hstack([xv, [1.0]]).astype(np.float32)
        G = (A.T @ A).astype(np.float64); rhs = (A.T @ b).astype(np.float64) - 0.5 * 0.3 * float(np.mean(np.diag(Pv.T @ Pv)))
        G[np.diag_indices_from(G)] += 1e-6; R = np.linalg.cholesky(G).T
        q, _ = nnls(R, solve_triangular(R.T, rhs, lower=True)); q /= q.sum()
        # group varieties for display like the report does (Poodle sizes, etc.) by title name prefix rules kept simple
        comp = {}
        for nm, v in zip(names, q):
            key = re.sub(r'^(Standard|Miniature|Toy) Poodle$', 'Poodle', nm)
            comp[key] = comp.get(key, 0) + v
        top = sorted(comp.items(), key=lambda t: -t[1])
        top3 = [n for n, v in top[:3]]
        kind, parts = classify(reported[sid])
        vocab_grouped = list(comp.keys())
        if kind == 'pure':
            want, sc = canonical(parts[0], vocab_grouped)
            if not want: stats['unmatched'] += 1; continue
            stats['pure'][2] += 1
            if top3[0] == want: stats['pure'][0] += 1
            if want in top3: stats['pure'][1] += 1
            else: misses.append((sid, want, f'{top[0][0]} {100*top[0][1]:.0f}%'))
        elif kind == 'cross':
            a, b_ = (canonical(parts[0], vocab_grouped)[0], canonical(parts[1], vocab_grouped)[0])
            stats['cross'][1] += 1
            if a in top3 and b_ in top3: stats['cross'][0] += 1
            else: misses.append((sid, f'{a}+{b_}', ', '.join(f'{n} {100*v:.0f}%' for n, v in top[:4])))
        elif kind == 'mix':
            wants = [canonical(p, vocab_grouped)[0] for p in parts]; wants = [w for w in wants if w]
            if not wants: stats['unmatched'] += 1; continue
            stats['mix'][1] += 1
            if any(w in top3 for w in wants): stats['mix'][0] += 1
        else:
            stats['unmatched'] += 1
    p = stats['pure']; c = stats['cross']; m = stats['mix']
    print(f'== {pd.rstrip("/").split("/")[-1]}: purebred top-1 {p[0]}/{p[2]} ({100*p[0]/max(p[2],1):.0f}%), top-3 {p[1]}/{p[2]}; '
          f'designer crosses both parents {c[0]}/{c[1]}; mixes named breed in top-3 {m[0]}/{m[1]}; unmatched {stats["unmatched"]}')
    for sid, want, got in misses[:12]: print(f'     miss {sid}: reported {want} -> {got}')
