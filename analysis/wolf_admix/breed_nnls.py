#!/usr/bin/env python3
"""Non-negative mixture model of each breed's EXTRA wolf ancestry from the wolf groups (f4 version of NNLS).

    breed_nnls.py X_DIR GROUPS.tsv OUT_PREFIX [--block 5000000] [--min-dogs 3] [--blocks-in OUT.blocks.npz]

Model: breed B = average dog (Ref) plus extra fractions a_k from wolf groups k:
    pB = (1 - sum a) pRef + sum_k a_k pWk
For every wolf group W (outgroup C = coyotes) this gives
    y_B[W] = f4(Ref, B; C, W) = E[(pRef - pB)(pC - pW)] = sum_k a_k M[W, k],   M[W, k] = E[(pRef - pWk)(pC - pW)]
y and M are measured from the data; a >= 0 is fitted by non-negative least squares after whitening with the block-
jackknife covariance of y (a qpAdm-style GLS). a_k is the extra ancestry relative to the average Dog10K dog; it is a
lower bound when the real source was an ancient population related to (but drifted from) the modern group.
Errors: delete-one block jackknife, refitting y and M in every replicate. Fit: chi2 of the whitened residual.
--dog-source DINGO: add the dingo (Ref = all dogs) as a wolf-free dog source, so that a breed's distance from the
mostly-Western average dog is not mistaken for wolf ancestry (refit from --blocks-in; total_extra excludes it).
Targets: every Dog10K breed / village group with >= MIN dogs, plus DINGO (from the wild genomes) as a check.
Outputs: OUT.nnls.tsv (breed x source weights, se), OUT.nnls_region.tsv (regional sums), OUT.blocks.npz (refits).
"""
import glob, os, sys
import numpy as np
from scipy.optimize import lsq_linear


def nnls(A, b, maxiter=None):   # bounded least squares; scipy's active-set nnls can stall on near-collinear sources
    r = lsq_linear(A, b, bounds=(0, np.inf), method='bvls', tol=1e-12)
    return r.x, float(np.linalg.norm(A @ r.x - b))
from scipy.stats import chi2 as chi2d

XDIR, TAB, OUT = sys.argv[1:4]
args = sys.argv[4:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
BLOCK = opt('--block', 5_000_000); MIND = opt('--min-dogs', 3); BIN = opt('--blocks-in', ''); DOGSRC = opt('--dog-source', '')
log = lambda *a: print(*a, file=sys.stderr, flush=True)
NOT_SOURCE = {'COYOTE', 'DINGO', 'REDWOLF_CL'}
REGION = {'FINLAND': 'Europe', 'SCANDINAVIA': 'Europe', 'E_EUROPE': 'Europe', 'RUSSIA': 'Europe',
          'IBERIA': 'Europe', 'ITALY': 'Europe', 'SICILY': 'Europe', 'GREECE': 'Europe',
          'IRAN': 'SW Asia', 'MIDDLE_EAST': 'SW Asia', 'PAKISTAN': 'South Asia', 'INDIA': 'South Asia',
          'HIMALAYAN': 'South Asia', 'C_ASIA': 'Central Asia', 'CHINA': 'East Asia', 'JAPAN': 'East Asia',
          'CANADA': 'North America', 'USA': 'North America', 'EASTERN_WOLF': 'North America',
          'MEXICAN': 'North America', 'GREENLAND': 'North America'}

if BIN:
    z = np.load(BIN, allow_pickle=True)
    Yn, Yc, Mn, Mc = z['Yn'], z['Yc'], z['Mn'], z['Mc']
    src, targets, ndog = list(z['src']), list(z['targets']), z['ndog']
else:
    gmap = {}
    for l in open(TAB):
        x = l.rstrip('\n').split('\t')
        if l.startswith(('#', 'id\t')) or len(x) < 2 or x[1] in ('', '-'):
            continue
        gmap[x[0]] = x[1]
    files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
    acc = {k: [] for k in ('Yn', 'Yc', 'Mn', 'Mc')}
    meta = None
    for f in files:
        z = np.load(f); G = z['G']; ids = list(z['ids']); pos = z['pos'].astype(np.int64)
        if meta is None:
            allg = sorted(set(gmap.values()))
            cols = {g: [k for k, i in enumerate(ids) if gmap.get(i) == g] for g in allg}
            # a source needs >= 2 called alleles per site, i.e. >= 2 pseudo-haploid samples
            src = [g for g in allg if g not in NOT_SOURCE and len(cols[g]) >= 2]
            breeds = list(z['dog_groups'])
            meta = (src, cols, breeds)
            log(f'{len(src)} source wolf groups: {src}; {len(breeds)} dog groups')
        src, cols, breeds = meta

        def freq(c):
            g = G[:, c]; m = g >= 0; n = m.sum(1)
            return np.where(n >= 2, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)

        ac = z['dogA_ac'].astype(np.float32) + z['dogB_ac']; an = z['dogA_an'].astype(np.float32) + z['dogB_an']
        nd = an.max(0) / 2
        tot_ac, tot_an = ac.sum(1), an.sum(1)
        pRall = np.where(tot_an >= 20, tot_ac / np.maximum(tot_an, 1), np.nan)
        pC = freq(cols['COYOTE'])
        PW = np.stack([freq(cols[g]) for g in src], 1)                     # sites x K
        # targets: breeds (Ref = all other dogs) + DINGO (Ref = all dogs)
        pB = np.where(an >= 2, ac / np.maximum(an, 1), np.nan)
        ran = tot_an[:, None] - an
        pR = np.where(ran >= 20, (tot_ac[:, None] - ac) / np.maximum(ran, 1), np.nan)
        pB = np.c_[pB, freq(cols['DINGO'])]; pR = np.c_[pR, pRall]
        okC = np.isfinite(pC)
        mW = (np.isfinite(PW) & okC[:, None]).astype(np.float32)
        dW = np.nan_to_num(pC[:, None] - PW) * mW                          # (pC - pW)
        mB = (np.isfinite(pB) & np.isfinite(pR)).astype(np.float32)
        dB = np.nan_to_num(pR - pB) * mB                                   # (pRef - pB)
        mK = (np.isfinite(PW) & np.isfinite(pRall)[:, None]).astype(np.float32)
        dK = np.nan_to_num(pRall[:, None] - PW) * mK                       # (pRef - pWk)
        blk = pos // BLOCK
        starts = np.r_[0, np.flatnonzero(np.diff(blk)) + 1, len(pos)]
        for s, e in zip(starts[:-1], starts[1:]):
            acc['Yn'].append(dW[s:e].T @ dB[s:e]); acc['Yc'].append(mW[s:e].T @ mB[s:e])
            acc['Mn'].append(dW[s:e].T @ dK[s:e]); acc['Mc'].append(mW[s:e].T @ mK[s:e])
        log(f'{os.path.basename(f)} done ({len(starts) - 1} blocks)')
    Yn, Yc, Mn, Mc = (np.stack(acc[k]).astype(np.float64) for k in ('Yn', 'Yc', 'Mn', 'Mc'))
    targets = breeds + ['DINGO']
    ndog = np.r_[nd, len(cols['DINGO'])]
    np.savez_compressed(f'{OUT}.blocks.npz', Yn=Yn, Yc=Yc, Mn=Mn, Mc=Mc, src=np.array(src),
                        targets=np.array(targets), ndog=ndog)

# ---- fit ----------------------------------------------------------------------------------------------
g = Yn.shape[0]
K = len(src)
Y = Yn.sum(0) / np.maximum(Yc.sum(0), 1)                                   # K x T
M = Mn.sum(0) / np.maximum(Mc.sum(0), 1)                                   # K x K
Yr = (Yn.sum(0) - Yn) / np.maximum(Yc.sum(0) - Yc, 1)                      # g x K x T
Mr = (Mn.sum(0) - Mn) / np.maximum(Mc.sum(0) - Mc, 1)                      # g x K x K
if DOGSRC:   # a wolf-free dog lineage as an extra source: its own y column is its M column (Ref = all dogs)
    d = targets.index(DOGSRC)
    M = np.c_[M, Y[:, d]]; Mr = np.concatenate([Mr, Yr[:, :, d:d + 1]], 2)
    src = src + [DOGSRC]; REGION[DOGSRC] = 'dog source'
    K1 = K + 1
else:
    K1 = K
regions = sorted(set(REGION[s] for s in src), key=lambda r: list(REGION.values()).index(r))
R = np.array([[REGION[s] == r for s in src] for r in regions], float)    # regions x K
log(f'{g} blocks, {K} sources, {len(targets)} targets; cond(M) = {np.linalg.cond(M):.1f}')

rows, rrows = [], []
for t, name in enumerate(targets):
    if (name != 'DINGO' and ndog[t] < MIND) or name == DOGSRC:
        continue
    y = Y[:, t]; yr = Yr[:, :, t]
    dev = yr - yr.mean(0)
    cov = (g - 1) / g * dev.T @ dev
    cov += np.eye(K) * 1e-6 * np.trace(cov) / K
    Li = np.linalg.inv(np.linalg.cholesky(cov))
    a, _ = nnls(Li @ M, Li @ y, maxiter=5000)
    res = Li @ (y - M @ a); c2 = float(res @ res); df = max(K - int((a > 0).sum()), 1)
    ar = np.stack([nnls(Li @ Mr[r], Li @ yr[r], maxiter=5000)[0] for r in range(g)])
    se = np.sqrt((g - 1) / g * ((ar - ar.mean(0)) ** 2).sum(0))
    tot, totr = a[:K].sum(), ar[:, :K].sum(1)          # extra WOLF ancestry (dog source excluded)
    tse = np.sqrt((g - 1) / g * ((totr - totr.mean()) ** 2).sum())
    reg, regr = R @ a, ar @ R.T
    rse = np.sqrt((g - 1) / g * ((regr - regr.mean(0)) ** 2).sum(0))
    p = float(chi2d.sf(c2, df))
    for k, s in enumerate(src):
        rows.append(f'{name}\t{int(ndog[t])}\t{s}\t{a[k]:.5f}\t{se[k]:.5f}\t{tot:.5f}\t{tse:.5f}\t{c2:.1f}\t{df}\t{p:.3g}\n')
    rrows.append(f'{name}\t{int(ndog[t])}\t{tot:.5f}\t{tse:.5f}\t' +
                 '\t'.join(f'{reg[i]:.5f}\t{rse[i]:.5f}' for i in range(len(regions))) + f'\t{c2:.1f}\t{df}\t{p:.3g}\n')
with open(f'{OUT}.nnls.tsv', 'w') as w:
    w.write('target\tn\tsource\tweight\tse\ttotal_extra\ttotal_se\tchi2\tdf\tp_fit\n'); w.writelines(rows)
with open(f'{OUT}.nnls_region.tsv', 'w') as w:
    w.write('target\tn\ttotal_extra\ttotal_se\t' + '\t'.join(f'{r}\t{r}_se' for r in regions) + '\tchi2\tdf\tp_fit\n')
    w.writelines(rrows)
np.savetxt(f'{OUT}.M.tsv', M, delimiter='\t', header='\t'.join(src), fmt='%.6g')
log('NNLS-DONE')
