#!/usr/bin/env python3
"""qpAdm-style models of dog breeds as (average dog) + (wolf group), golden-jackal outgroup.

Pass 1 (cluster):  breed_qpadm.py blocks OUT X_DIR[,X_DIR2...] GROUPS.tsv[,GROUPS2.tsv...] [--block 5000000] [--min-dogs 3]
Pass 2 (anywhere): breed_qpadm.py fit OUT [--drop ETHIOPIAN_WOLF,AFRICAN_GOLDEN_WOLF]

Pass 1 merges the npz extracts of wolf_extract.py (same sites; wild sample columns are concatenated) and stores, per 5 Mb
block and on the joint site set of the four populations, the f4 numerators with p0 = GOLDEN_JACKAL and r = every other
wild group (the "right" candidates):  f4(R0, Rr; T, REF-b) for every breed T (REF-b = all other Dog10K dogs; the SRA
dingoes use REF = all dogs) and f4(R0, Rr; W, REF) for every wild group W, plus site counts (block jackknife).

Pass 2, for every breed T (and the SRA dingoes):
  1-way  T = REF-b                       fits if T has no wolf ancestry beyond the average dog
  2-way  T = (1-a) REF-b + a W           for each wolf group W in turn
Right set: jackal (R0), coyote, red wolf, dhole, African wild dog, African golden wolf, Ethiopian wolf and every wolf
group except W. Statistic y_j = f4(R0, Rj; T, REF-b), x_j = f4(R0, Rj; W, REF-b), model y = a x; GLS with the jackknife
covariance; chi2 test of the residual (df = rights - 1 - 1). The 1-way test is chi2 of y itself (df = rights - 1).
Unlike the coyote-outgroup NNLS, a breed that is merely less drifted than the average dog fits the 1-way model here
(f4 is zero when T and REF form a clade), so a rejected 1-way model is evidence of gene flow, not drift.
Outputs OUT.qpadm.tsv (all 2-way models) and OUT.qpadm_best.tsv (per breed: 1-way p, best W, fitting Ws).
"""
import glob, os, sys
import numpy as np
from scipy.stats import chi2 as chi2d

MODE, OUT = sys.argv[1:3]
args = sys.argv[3:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
log = lambda *a: print(*a, file=sys.stderr, flush=True)
R0 = 'GOLDEN_JACKAL'
OUTGROUPS = ['COYOTE', 'RED_WOLF', 'DHOLE', 'AFRICAN_WILD_DOG', 'AFRICAN_GOLDEN_WOLF', 'ETHIOPIAN_WOLF']
NOT_WOLF = set(OUTGROUPS) | {R0, 'DINGO'}

if MODE == 'blocks':
    XDIRS, TABS = args[0].split(','), args[1].split(',')
    BLOCK = opt('--block', 5_000_000); MIND = opt('--min-dogs', 3)
    gmap = {}
    for t in TABS:
        for l in open(t):
            x = l.rstrip('\n').split('\t')
            if l.startswith(('#', 'id\t')) or len(x) < 2 or x[1] in ('', '-'):
                continue
            gmap[x[0]] = 'RED_WOLF' if x[1] == 'REDWOLF_CL' else x[1]
    chroms = sorted((os.path.basename(f)[:-4] for f in glob.glob(f'{XDIRS[0]}/chr*.npz')), key=lambda c: int(c[3:]))
    acc_n, acc_c = [], []
    meta = None
    for ch in chroms:
        zs = [np.load(f'{d}/{ch}.npz') for d in XDIRS]
        z = zs[0]
        for o in zs[1:]:
            assert np.array_equal(o['pos'], z['pos']), ch
        G = np.concatenate([o['G'] for o in zs], 1)
        ids = [i for o in zs for i in o['ids']]
        pos = z['pos'].astype(np.int64)
        if meta is None:
            wild = sorted({g for g in gmap.values()})
            cols = {g: [k for k, i in enumerate(ids) if gmap.get(i) == g] for g in wild}
            wild = [g for g in wild if len(cols[g]) >= 2]
            assert R0 in wild
            breeds = list(z['dog_groups'])
            meta = (wild, cols, breeds)
        wild, cols, breeds = meta

        def freq(c):
            g = G[:, c]; m = g >= 0; n = m.sum(1)
            return np.where(n >= 2, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)

        ac = z['dogA_ac'].astype(np.float32) + z['dogB_ac']; an = z['dogA_an'].astype(np.float32) + z['dogB_an']
        nd = an.max(0) / 2
        keep = np.flatnonzero(nd >= MIND)
        tot_ac, tot_an = ac.sum(1), an.sum(1)
        PB = np.where(an[:, keep] >= 2, ac[:, keep] / np.maximum(an[:, keep], 1), np.nan)
        ran = tot_an[:, None] - an[:, keep]
        PRm = np.where(ran >= 20, (tot_ac[:, None] - ac[:, keep]) / np.maximum(ran, 1), np.nan)
        PR = np.where(tot_an >= 20, tot_ac / np.maximum(tot_an, 1), np.nan)[:, None]
        PW = np.stack([freq(cols[g]) for g in wild], 1)
        p0 = PW[:, wild.index(R0)]
        rows = [g for g in wild if g != R0]
        PRow = PW[:, [wild.index(g) for g in rows]]
        # f4 numerators on the JOINT site set of all four populations (subtracting outgroup-f3 values measured on
        # different site sets biases f4 values of order 1e-4)
        ok0 = np.isfinite(p0)
        mR = (np.isfinite(PRow) & ok0[:, None]).astype(np.float32)
        dR = np.nan_to_num(p0[:, None] - PRow) * mR                         # (p0 - pj)
        PT = np.concatenate([PB, freq(cols['DINGO'])[:, None]], 1)           # targets: breeds + SRA dingoes
        PS = np.concatenate([PRm, PR], 1)                                    # their reference: REF-b / REF
        mT = (np.isfinite(PT) & np.isfinite(PS)).astype(np.float32)
        dT = np.nan_to_num(PT - PS) * mT                                     # (pT - pS1)
        wsrc = [k for k, g in enumerate(wild) if g != R0]
        PWs = PW[:, wsrc]
        mWs = (np.isfinite(PWs) & np.isfinite(PR)).astype(np.float32)
        dWs = np.nan_to_num(PWs - PR) * mWs                                  # (pW - pREF)
        blk = pos // BLOCK
        st = np.r_[0, np.flatnonzero(np.diff(blk)) + 1, len(pos)]
        for s, e in zip(st[:-1], st[1:]):
            acc_n.append(np.concatenate([dR[s:e].T @ dT[s:e], dR[s:e].T @ dWs[s:e]], 1))
            acc_c.append(np.concatenate([mR[s:e].T @ mT[s:e], mR[s:e].T @ mWs[s:e]], 1))
        log(f'{ch}: {len(pos)} sites, {len(st) - 1} blocks')
    bnames = [breeds[k] for k in keep]
    xnames = [f'T:{b}' for b in bnames] + ['T:DINGO'] + [f'W:{wild[k]}' for k in wsrc]
    np.savez_compressed(f'{OUT}.qblocks.npz', N=np.stack(acc_n), C=np.stack(acc_c), rows=np.array(rows),
                        xnames=np.array(xnames), breeds=np.array(bnames), ndog=nd[keep],
                        nwild=np.array([len(cols[g]) for g in wild]), wild=np.array(wild))
    log('QBLOCKS-DONE')
    sys.exit()

# ---- pass 2: fits -------------------------------------------------------------------------------------
z = np.load(f'{OUT}.qblocks.npz', allow_pickle=True)
N, C = z['N'].astype(np.float64), z['C'].astype(np.float64)
rows, xn, breeds, ndog = list(z['rows']), list(z['xnames']), list(z['breeds']), z['ndog']
DROP = set(filter(None, opt('--drop', '').split(',')))
g = N.shape[0]
O = N.sum(0) / np.maximum(C.sum(0), 1)
Or = (N.sum(0) - N) / np.maximum(C.sum(0) - C, 1)                          # g x R x X
xi = {n: k for k, n in enumerate(xn)}
wolves = [r for r in rows if r not in NOT_WOLF]
log(f'{g} blocks; rights pool {rows}; wolf groups {wolves}; drop {sorted(DROP)}')


def stat(right, col):
    """f4(R0, Rj; .) for j in right from one stored column: T:<target> = f4(R0, Rj; T, REF-b),
    W:<group> = f4(R0, Rj; W, REF); estimate and jackknife replicates."""
    ri = [rows.index(r) for r in right]
    return O[ri, xi[col]], Or[:, ri, xi[col]]


def jcov(reps):
    d = reps - reps.mean(0)
    return (g - 1) / g * d.T @ d


def chi(v, cov):
    cov = cov + np.eye(len(v)) * 1e-9 * np.trace(cov) / len(v)
    return float(v @ np.linalg.solve(cov, v))


out, best = [], []
targets = [(b, f'T:{b}', int(ndog[k])) for k, b in enumerate(breeds)] + [('DINGO', 'T:DINGO', -1)]
for T, S1, n in targets:
    base = [r for r in OUTGROUPS if r in rows and r not in DROP]
    right1 = base + wolves
    y, yr = stat(right1, S1)
    c1 = chi(y, jcov(yr)); p1 = float(chi2d.sf(c1, len(y)))
    fits = []
    for W in wolves:
        right = base + [w for w in wolves if w != W]
        y, yr = stat(right, S1)
        x, xr = stat(right, f'W:{W}')
        V = jcov(yr) + np.eye(len(y)) * 1e-9 * np.trace(jcov(yr)) / len(y)
        Vi = np.linalg.inv(V)
        a = float(x @ Vi @ y / (x @ Vi @ x))
        for _ in range(2):                                                # iterate: covariance of the residual
            V = jcov(yr - a * xr); V += np.eye(len(y)) * 1e-9 * np.trace(V) / len(y); Vi = np.linalg.inv(V)
            a = float(x @ Vi @ y / (x @ Vi @ x))
        ar = np.einsum('rj,jk,rk->r', xr, Vi, yr) / np.einsum('rj,jk,rk->r', xr, Vi, xr)
        se = float(np.sqrt((g - 1) / g * ((ar - ar.mean()) ** 2).sum()))
        res = y - a * x; c2 = float(res @ Vi @ res); df = len(y) - 1; p = float(chi2d.sf(c2, df))
        fits.append((W, a, se, c2, df, p))
        out.append(f'{T}\t{n}\t{W}\t{a:.4f}\t{se:.4f}\t{c2:.1f}\t{df}\t{p:.3g}\t{p1:.3g}\n')
    ok = [f for f in fits if f[5] > 0.05 and f[1] - 2 * f[2] > 0]
    bw = max(fits, key=lambda f: f[5])
    best.append(f'{T}\t{n}\t{c1:.1f}\t{len(right1)}\t{p1:.3g}\t{bw[0]}\t{bw[1]:.4f}\t{bw[2]:.4f}\t{bw[5]:.3g}\t'
                f'{",".join(f[0] for f in sorted(ok, key=lambda f: -f[5]))}\n')
sfx = '' if not DROP else '.drop'
with open(f'{OUT}{sfx}.qpadm.tsv', 'w') as w:
    w.write('target\tn\twolf_source\tweight\tse\tchi2\tdf\tp\tp_1way\n'); w.writelines(out)
with open(f'{OUT}{sfx}.qpadm_best.tsv', 'w') as w:
    w.write('target\tn\tchi2_1way\tdf_1way\tp_1way\tbest_wolf\tweight\tse\tp_best\tfitting_wolves(p>0.05,w>2se)\n')
    w.writelines(best)
log('QPADM-DONE')
