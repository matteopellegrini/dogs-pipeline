#!/usr/bin/env python3
"""DAP genome-wide behaviour test, step 2: per-trait REML h2 and 5-fold CV.

    genomic_cv.py D PREP_DIR OUT_DIR TASK N_TASKS

Traits = the 18 owner-answer composites of fit_behavior.py + every single item.
Per trait, on the family-aware folds from genomic_prep.py:
  A  ancestry  : breed composition Q (ridge, lambda by inner CV) + sex  (what we shipped)
  B  GBLUP     : genome-wide relationship matrix + sex, REML variance ratio (no ancestry)
  C  A + GBLUP : GBLUP on the inner-OOF ancestry residual, added to the ancestry prediction
and, on all dogs, SNP h2 with covariates (sex, neuter, age) and again with 10 PCs.
"""
import ast, json, os, sys
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar

D, PREP, OUT, TASK, NT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
os.makedirs(OUT, exist_ok=True)
src = open(f'{D}/analysis/behavior_dap/fit_behavior.py').read()
COMPOSITES = next(ast.literal_eval(nd.value) for nd in ast.parse(src).body
                  if isinstance(nd, ast.Assign) and getattr(nd.targets[0], 'id', '') == 'COMPOSITES')
LAMBDAS = [0.3, 1, 3, 10, 30, 100]

t = np.load(f'{D}/dap_behavior/table.npz', allow_pickle=True)
pm = np.load(f'{PREP}/meta.npz')
sel, pcs = pm['sel'], pm['pcs']; fold = np.load(f'{PREP}/folds.npz')['fold']
K = np.load(f'{PREP}/K.npy', mmap_mode='r')
items = [str(i) for i in t['items']]; Yall = t['Y']
Q = t['Q'][sel].astype(np.float64); Q /= Q.sum(1, keepdims=True)
male, neut, age = t['male'][sel], t['neutered'][sel], t['age'][sel]
mixed = t['mixed'][sel].astype(bool); label = t['label'][sel]
n = len(sel)

def zcol(c):
    v = Yall[:, items.index(c)].astype(float)
    return (v - np.nanmean(v)) / np.nanstd(v)

def composite(spec):
    M = np.column_stack([s * zcol(c) for c, s in spec])
    k = np.isfinite(M).sum(1)
    y = np.where(k >= max(1, (M.shape[1] + 1) // 2), np.nanmean(np.where(np.isfinite(M), M, np.nan), 1), np.nan)
    return (y - np.nanmean(y)) / np.nanstd(y)

traits = [('composite', k, v[0]) for k, v in COMPOSITES.items()] + [('item', c, [(c, 1)]) for c in items]
mine = traits[TASK::NT]

def reml(Kss, y, X):
    nn, p = X.shape
    def nll(ld):
        V = Kss + np.exp(ld) * np.eye(nn)
        c = cho_factor(V, lower=True, check_finite=False, overwrite_a=True)
        ViX = cho_solve(c, X, check_finite=False); Viy = cho_solve(c, y, check_finite=False)
        XtViX = X.T @ ViX; b = np.linalg.solve(XtViX, X.T @ Viy)
        Vir = Viy - ViX @ b; ytPy = (y - X @ b) @ Vir
        ll = -0.5 * ((nn - p) * np.log(ytPy / (nn - p)) + 2 * np.log(np.diag(c[0])).sum() + np.linalg.slogdet(XtViX)[1])
        return -ll, b, Vir
    res = minimize_scalar(lambda ld: nll(ld)[0], bounds=(-4.6, 6.9), method='bounded', options={'xatol': 0.02})
    _, b, alpha = nll(res.x)
    return 1 / (1 + np.exp(res.x)), b, alpha

def ridge(Qt, Ct, yt, lam):
    nn, p = Qt.shape
    A = np.column_stack([np.ones(nn), Qt, Ct]); R = np.zeros(A.shape[1]); R[1:1 + p] = lam
    return np.linalg.solve(A.T @ A + np.diag(R), A.T @ yt)

def rpred(co, Qx, Cx):
    return np.column_stack([np.ones(len(Qx)), Qx, Cx]) @ co

def rfolds(nn, seed, k=5):
    idx = np.random.RandomState(seed).permutation(nn)
    return [idx[j::k] for j in range(k)]

def inner_oof(Qt, Ct, yt, lam, seed):
    p = np.zeros(len(yt))
    for te in rfolds(len(yt), seed):
        tr = np.setdiff1d(np.arange(len(yt)), te)
        p[te] = rpred(ridge(Qt[tr], Ct[tr], yt[tr], lam), Qt[te], Ct[te])
    return p

for kind, name, spec in mine:
    y_all = composite(spec)[sel] if kind == 'composite' else zcol(name)[sel]
    m = np.where(np.isfinite(y_all))[0]
    y = y_all[m]; Qm = Q[m]; Cs = male[m][:, None]
    Km = np.asarray(K[np.ix_(m, m)])
    oofA, oofB, oofC = np.zeros(len(m)), np.zeros(len(m)), np.zeros(len(m))
    fh = []
    for k in range(5):
        te = np.where(fold[m] == k)[0]; tr = np.where(fold[m] != k)[0]
        lam = max(LAMBDAS, key=lambda L: np.corrcoef(inner_oof(Qm[tr], Cs[tr], y[tr], L, 100 + k), y[tr])[0, 1])
        oofA[te] = rpred(ridge(Qm[tr], Cs[tr], y[tr], lam), Qm[te], Cs[te])
        Ktr = Km[np.ix_(tr, tr)]; Kte = Km[np.ix_(te, tr)]
        X = np.column_stack([np.ones(len(tr)), Cs[tr]])
        h2B, b, al = reml(Ktr, y[tr], X)
        oofB[te] = np.column_stack([np.ones(len(te)), Cs[te]]) @ b + Kte @ al
        res = y[tr] - inner_oof(Qm[tr], Cs[tr], y[tr], lam, 200 + k)
        h2C, b, al = reml(Ktr, res, np.ones((len(tr), 1)))
        oofC[te] = oofA[te] + b[0] + Kte @ al
        fh.append({'lambda': lam, 'h2_B': float(h2B), 'h2_resid': float(h2C)})
    Xc = np.column_stack([np.ones(len(m)), male[m], neut[m], age[m], age[m] ** 2, (age[m] < 2).astype(float)])
    h2_cov = reml(Km, y, Xc)[0]
    h2_pc = reml(Km, y, np.column_stack([Xc, pcs[m]]))[0]
    rr = lambda a, b: float(np.corrcoef(a, b)[0, 1])
    mx = mixed[m]
    out = {'kind': kind, 'trait': name, 'n': int(len(m)), 'h2_cov': float(h2_cov), 'h2_pc': float(h2_pc), 'folds': fh}
    for lab, mk in (('all', np.ones(len(m), bool)), ('mixed', mx), ('pure', ~mx)):
        for mod, p in (('A', oofA), ('B', oofB), ('C', oofC)):
            out[f'r_{mod}_{lab}'] = rr(p[mk], y[mk])
    # pooled within-breed r among purebreds of breeds with >= 60 dogs
    lb = label[m]; wb = np.zeros(len(m), bool); yd = y.copy(); pA = oofA.copy(); pC = oofC.copy(); pB = oofB.copy()
    for b_ in set(lb[~mx]):
        mk = (~mx) & (lb == b_)
        if b_ and mk.sum() >= 60:
            wb |= mk
            for v in (yd, pA, pB, pC): v[mk] -= v[mk].mean()
    out['n_within'] = int(wb.sum())
    for mod, p in (('A', pA), ('B', pB), ('C', pC)):
        out[f'r_{mod}_withinbreed'] = rr(p[wb], yd[wb])
    json.dump(out, open(f'{OUT}/{kind}__{name}.json', 'w'), indent=1)
    np.savez(f'{OUT}/{kind}__{name}.npz', idx=sel[m], y=y, A=oofA, B=oofB, C=oofC)
    print(f"{name:<45} n {len(m)} h2 {h2_cov:.2f}/{h2_pc:.2f} | r A {out['r_A_all']:+.3f} B {out['r_B_all']:+.3f} C {out['r_C_all']:+.3f}"
          f" | mixed A {out['r_A_mixed']:+.3f} C {out['r_C_mixed']:+.3f} | within A {out['r_A_withinbreed']:+.3f} C {out['r_C_withinbreed']:+.3f}", flush=True)
print('CV-DONE')
