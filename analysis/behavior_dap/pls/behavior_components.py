#!/usr/bin/env python3
"""Multivariate behaviour prediction: do COMPONENTS of the owner survey predict
better from a dog's genetics than single traits?

    behavior_components.py TABLE.npz FOLDS.npz META.npz OUT_DIR [X=ancestry|pcs:N|kernel] [EXTRA.npz]

Dogs, items and folds are those of the 2026-11-28 genome-wide test (6,821 adults,
45 survey items, 5 family-aware folds, so close relatives never straddle a split).
Every item is residualised on age, age^2, sex, neuter and sex x neuter (fitted on the
training dogs), then standardised on the training dogs.

Predictor X:
  ancestry  breed/population proportions Q (stage-9 style, ~318 columns)
  pcs:N     top-N eigenvectors of the genomic relationship matrix (EXTRA.npz: U, s)
  kernel    full GRM kernel ridge (EXTRA.npz: K) - the genome-wide upper bound

Methods, each scored on the held-out fold (Pearson r, observed vs predicted):
  items     ridge per item (today's approach, one model per trait)
  pca       phenotype PCs (survey factors) from training dogs, each predicted by ridge
  pls       PLS2 X -> Y, components scored as r(X-score, Y-score)
  mpc       most-predictable components: generalized eigenproblem on the training dogs'
            OUT-OF-FOLD ridge predictions (inner 5-fold, family-aware), so the weights
            are chosen on predictions the model never fitted. Behaviour weights w
            maximise cov(Yw, Yhat w) / var(Yw); score on the test fold = r(Yw, Yhat w).
Also: loadings stability across outer folds (Tucker congruence), r among mixed-breed
and among purebred dogs, and variance of Y each component carries.
"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh
from sklearn.cross_decomposition import PLSRegression

TABLE, FOLDS, META, OUT = sys.argv[1:5]
XMODE = sys.argv[5] if len(sys.argv) > 5 else 'ancestry'
EXTRA = sys.argv[6] if len(sys.argv) > 6 else None
os.makedirs(OUT, exist_ok=True)
NC = 8                      # components to keep per method
ALPHAS = [0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4]
rng = np.random.default_rng(7)

t = np.load(TABLE, allow_pickle=True)
sel = np.load(META)['sel']
fold = np.load(FOLDS)['fold']
items = [str(x) for x in t['items']]
Y0 = t['Y'][sel].astype(np.float64)
n, p = Y0.shape
male, neut, age = t['male'][sel], t['neutered'][sel], t['age'][sel]
C = np.column_stack([np.ones(n), age, age ** 2, male, neut, male * neut])
mixed = t['mixed'][sel].astype(bool)
answered = np.isfinite(Y0).mean(1)
print(f'{n} dogs x {p} items; {mixed.mean():.0%} mixed; X = {XMODE}', flush=True)

# ── predictor matrix ──────────────────────────────────────────────────────────
KERNEL = None
if XMODE == 'ancestry':
    Q = t['Q'][sel].astype(np.float64)
    Q /= np.maximum(Q.sum(1, keepdims=True), 1e-9)
    X = Q[:, Q.sum(0) > 0.5]
elif XMODE.startswith('pcs:'):
    e = np.load(EXTRA)
    k = int(XMODE.split(':')[1])
    X = e['U'][:, :k] * np.sqrt(np.maximum(e['s'][:k], 0))
elif XMODE == 'kernel':
    KERNEL = np.load(EXTRA, mmap_mode='r')['K'] if EXTRA.endswith('.npz') else np.load(EXTRA, mmap_mode='r')
    X = np.zeros((n, 1))
else:
    sys.exit(f'unknown X mode {XMODE}')
print(f'X: {X.shape[1]} columns' if KERNEL is None else 'X: GRM kernel', flush=True)


def prep_y(tr, te):
    """Residualise on covariates and standardise using training dogs; NaN -> 0 (= training mean)."""
    out = np.zeros_like(Y0)
    for j in range(p):
        y = Y0[:, j]
        ok = tr & np.isfinite(y)
        b, *_ = np.linalg.lstsq(C[ok], y[ok], rcond=None)
        r = y - C @ b
        mu, sd = r[ok].mean(), r[ok].std() + 1e-9
        out[:, j] = np.where(np.isfinite(r), (r - mu) / sd, 0.0)
    return out


def ridge_fit_predict(tr_idx, te_idx, Yt, alpha):
    """Multi-output ridge, X centred on training dogs (or kernel ridge)."""
    if KERNEL is not None:
        Ktr = np.asarray(KERNEL[np.ix_(tr_idx, tr_idx)])
        Kte = np.asarray(KERNEL[np.ix_(te_idx, tr_idx)])
        ym = Yt.mean(0)
        A = np.linalg.solve(Ktr + alpha * np.eye(len(tr_idx)), Yt - ym)
        return Kte @ A + ym
    Xtr, Xte = X[tr_idx], X[te_idx]
    xm = Xtr.mean(0); ym = Yt.mean(0)
    Xc = Xtr - xm
    B = np.linalg.solve(Xc.T @ Xc + alpha * np.eye(X.shape[1]), Xc.T @ (Yt - ym))
    return (Xte - xm) @ B + ym


def pick_alpha(tr_idx, Yt):
    """One alpha for all outputs: best mean inner-CV r over 3 family-aware inner folds."""
    inner = rng.permutation(np.unique(comp[tr_idx]))
    grp = {c: i % 3 for i, c in enumerate(inner)}
    f = np.array([grp[c] for c in comp[tr_idx]])
    best = None
    for a in ALPHAS:
        pred = np.zeros_like(Yt)
        for k in range(3):
            pred[f == k] = ridge_fit_predict(tr_idx[f != k], tr_idx[f == k], Yt[f != k], a)
        r = np.nanmean([np.corrcoef(pred[:, j], Yt[:, j])[0, 1] for j in range(Yt.shape[1])])
        if best is None or r > best[1]:
            best = (a, r)
    return best[0]


def oof_predictions(tr_idx, Yt, alpha, k=5):
    """Out-of-fold predictions within the training dogs (family-aware inner folds)."""
    inner = rng.permutation(np.unique(comp[tr_idx]))
    grp = {c: i % k for i, c in enumerate(inner)}
    f = np.array([grp[c] for c in comp[tr_idx]])
    pred = np.zeros_like(Yt)
    for j in range(k):
        pred[f == j] = ridge_fit_predict(tr_idx[f != j], tr_idx[f == j], Yt[f != j], alpha)
    return pred


def r_(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def orient(W, Ytr):
    """Sign each component so its largest structure loading is positive."""
    S = Ytr.T @ (Ytr @ W) / len(Ytr)
    s = np.sign(S[np.abs(S).argmax(0), np.arange(W.shape[1])])
    return W * s


comp = np.load(FOLDS)['comp']
SHRINK = (0.05, 0.3, 0.6, 0.9, 1.0)     # mpc: Syy shrunk toward identity; 1.0 = redundancy analysis (RRR)
METHODS = ['pca', 'varimax', 'pls'] + [f'mpc{l}' for l in SHRINK]
res = {m: {'r': [], 'r_mix': [], 'r_pure': [], 'var': [], 'load': []} for m in METHODS}


def varimax(L, iters=100, tol=1e-6):
    p_, k_ = L.shape; R = np.eye(k_); d = 0
    for _ in range(iters):
        Lr = L @ R
        u, sv, vt = np.linalg.svd(L.T @ (Lr ** 3 - Lr @ np.diag((Lr ** 2).sum(0)) / p_))
        R = u @ vt; dn = sv.sum()
        if dn < d * (1 + tol): break
        d = dn
    return R
item_r, item_r_mix = [], []
alphas = []
evalmask = answered >= 0.8
for k in range(5):
    tr, te = fold != k, fold == k
    tr_idx, te_idx = np.where(tr)[0], np.where(te)[0]
    Y = prep_y(tr, te)
    Ytr, Yte = Y[tr], Y[te]
    em = evalmask[te]
    mix_te, pure_te = mixed[te] & em, ~mixed[te] & em
    a = pick_alpha(tr_idx, Ytr); alphas.append(a)
    Yhat = ridge_fit_predict(tr_idx, te_idx, Ytr, a)

    # items
    item_r.append([r_(Yhat[em, j], Yte[em, j]) for j in range(p)])
    item_r_mix.append([r_(Yhat[mix_te, j], Yte[mix_te, j]) for j in range(p)])

    def score(name, W, Ph):
        """W: item weights (p x NC). Ph: predicted component scores on test (n_te x NC)."""
        Pt = Yte @ W
        tot = np.trace(np.cov(Ytr.T))
        res[name]['r'].append([r_(Ph[em, c], Pt[em, c]) for c in range(NC)])
        res[name]['r_mix'].append([r_(Ph[mix_te, c], Pt[mix_te, c]) for c in range(NC)])
        res[name]['r_pure'].append([r_(Ph[pure_te, c], Pt[pure_te, c]) for c in range(NC)])
        Str = Ytr @ W
        L = np.array([[r_(Ytr[:, j], Str[:, c]) for c in range(NC)] for j in range(p)])
        res[name]['var'].append((L ** 2).mean(0).tolist())   # share of item variance the component explains
        res[name]['load'].append(L.tolist())

    # pca: survey factors from training dogs, predicted with the item ridge (linear, so same)
    ev, V = eigh(np.cov(Ytr.T))
    W = orient(V[:, ::-1][:, :NC], Ytr)
    score('pca', W, Yhat @ W)
    # varimax-rotated survey factors (top NC PCs), easier to name
    Vk = V[:, ::-1][:, :NC]; Lk = Vk * np.sqrt(ev[::-1][:NC])
    Wv = orient(Vk @ varimax(Lk), Ytr)
    score('varimax', Wv, Yhat @ Wv)

    # pls2 (ancestry/PC X only; kernel mode skips it)
    if KERNEL is None:
        pls = PLSRegression(n_components=NC, scale=False).fit(X[tr], Ytr)
        Wy = orient(pls.y_weights_, Ytr)
        sgn = np.sign(np.sum(Wy * pls.y_weights_, 0))
        Tx = pls.transform(X[te]) * sgn
        score('pls', Wy, Tx)

    # mpc: weights from out-of-fold predictions inside the training dogs
    O = oof_predictions(tr_idx, Ytr, a)
    S0 = np.cov(Ytr.T)
    Sxy = (O - O.mean(0)).T @ (Ytr - Ytr.mean(0)) / (len(Ytr) - 1)
    Sxy = (Sxy + Sxy.T) / 2
    for l in SHRINK:
        Syy = (1 - l) * S0 + l * np.mean(np.diag(S0)) * np.eye(p)
        lam, V = eigh(Sxy, Syy)
        W = orient(V[:, ::-1][:, :NC], Ytr)
        score(f'mpc{l}', W, Yhat @ W)
    print(f'fold {k}: alpha {a}; best item r {max(item_r[-1]):.3f}; '
          f'pca1 {res["pca"]["r"][-1][0]:.3f}; mpc0.05 1..3 {np.round(res["mpc0.05"]["r"][-1][:3], 3).tolist()}'
          + (f'; pls1..3 {np.round(res["pls"]["r"][-1][:3], 3).tolist()}' if KERNEL is None else ''), flush=True)


def congruence(loads):
    """Mean |Tucker congruence| of each component's loadings across fold pairs (after best match)."""
    L = np.array(loads)                       # folds x p x NC
    out = []
    for c in range(NC):
        vals = []
        for i in range(5):
            for j in range(i + 1, 5):
                a, b = L[i][:, c], L[j][:, c]
                vals.append(abs(a @ b) / np.sqrt((a @ a) * (b @ b)))
        out.append(float(np.mean(vals)))
    return out


def align(loads):
    """Flip each fold's component signs to agree with fold 0 before averaging loadings."""
    L = np.array(loads)
    for i in range(1, len(L)):
        L[i] *= np.sign(np.sum(L[i] * L[0], 0) + 1e-12)
    return L


summary = {
    'x_mode': XMODE, 'n': int(n), 'alphas': alphas,
    'items': items,
    'item_r': np.nanmean(item_r, 0).round(4).tolist(),
    'item_r_mix': np.nanmean(item_r_mix, 0).round(4).tolist(),
}
for m, d in res.items():
    if not d['r']:
        continue
    summary[m] = {
        'r': np.nanmean(d['r'], 0).round(4).tolist(),
        'r_sd': np.nanstd(d['r'], 0).round(4).tolist(),
        'r_mix': np.nanmean(d['r_mix'], 0).round(4).tolist(),
        'r_pure': np.nanmean(d['r_pure'], 0).round(4).tolist(),
        'var_share': np.mean(d['var'], 0).round(4).tolist(),
        'congruence': np.round(congruence(d['load']), 3).tolist(),
        'loadings': align(d['load']).mean(0).round(3).tolist(),
    }
tag = XMODE.replace(':', '')
json.dump(summary, open(f'{OUT}/components_{tag}.json', 'w'), indent=1)

ir = np.array(summary['item_r'])
print(f'\n== X = {XMODE} (alpha {alphas})')
print(f'single items: best r {ir.max():.3f} ({items[ir.argmax()]}), median {np.median(ir):.3f}')
for m in METHODS:
    if m not in summary:
        continue
    s = summary[m]
    print(f'{m}:  r      ' + ' '.join(f'{x:+.3f}' for x in s['r']))
    print(f'{m}:  r mix  ' + ' '.join(f'{x:+.3f}' for x in s['r_mix']))
    print(f'{m}:  r pure ' + ' '.join(f'{x:+.3f}' for x in s['r_pure']))
    print(f'{m}:  R2item ' + ' '.join(f'{x:.3f}' for x in s['var_share']))
    print(f'{m}:  stable ' + ' '.join(f'{x:.2f}' for x in s['congruence']))
short = [x.replace('db_', '').replace('_frequency', '').replace('_level', '') for x in items]
for m in ('varimax', 'mpc0.6', 'mpc1.0'):
    if m not in summary:
        continue
    L = np.array(summary[m]['loadings'])
    print(f'\n{m} top loadings:')
    for c in range(NC):
        o = np.argsort(-np.abs(L[:, c]))[:6]
        print(f'| C{c + 1} r {summary[m]["r"][c]:.3f} mix {summary[m]["r_mix"][c]:.3f} R2 {summary[m]["var_share"][c]:.3f}: '
              + '; '.join(f'{short[j]} {L[j, c]:+.2f}' for j in o))
