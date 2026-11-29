#!/usr/bin/env python3
"""DAP genome-wide behaviour test, step 3: tables.   genomic_summary.py CV_DIR"""
import glob, json, sys
import numpy as np

CV = sys.argv[1]
rows = [json.load(open(f)) for f in sorted(glob.glob(f'{CV}/*.json'))]
rng = np.random.RandomState(0)

def dr(name, kind, a, b):
    z = np.load(f'{CV}/{kind}__{name}.npz'); y = z['y']
    bs = rng.randint(0, len(y), (1000, len(y)))
    d = np.array([np.corrcoef(z[b][i], y[i])[0, 1] - np.corrcoef(z[a][i], y[i])[0, 1] for i in bs])
    return np.percentile(d, 2.5), np.percentile(d, 97.5)

for kind in ('composite', 'item'):
    rs = sorted([r for r in rows if r['kind'] == kind], key=lambda r: -r['r_C_all'])
    print(f"\n{kind.upper()}S (sorted by ancestry+genome r)")
    print(f"{'trait':<46}{'n':>5}  h2cov h2pc |  A all  B all  C all [C-A 95% CI]  | A mix  C mix | A pure C pure | within-breed A  B  C")
    for r in rs:
        lo, hi = dr(r['trait'], kind, 'A', 'C')
        print(f"{r['trait']:<46}{r['n']:>5}  {r['h2_cov']:.2f}  {r['h2_pc']:.2f} | {r['r_A_all']:+.3f} {r['r_B_all']:+.3f} {r['r_C_all']:+.3f} "
              f"[{lo:+.3f},{hi:+.3f}] | {r['r_A_mixed']:+.3f} {r['r_C_mixed']:+.3f} | {r['r_A_pure']:+.3f} {r['r_C_pure']:+.3f} | "
              f"{r['r_A_withinbreed']:+.3f} {r['r_B_withinbreed']:+.3f} {r['r_C_withinbreed']:+.3f} (n {r['n_within']})")
print('\nmean fold REML h2 (GBLUP+sex / ancestry residual):')
for r in sorted(rows, key=lambda r: -np.mean([f['h2_B'] for f in r['folds']]))[:25]:
    print(f"  {r['trait']:<46} {np.mean([f['h2_B'] for f in r['folds']]):.2f} / {np.mean([f['h2_resid'] for f in r['folds']]):.2f}")
print('SUMMARY-DONE')
