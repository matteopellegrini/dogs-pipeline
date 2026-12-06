#!/usr/bin/env python3
"""qpAdm with a two-pole dog baseline (golden-jackal outgroup): is a breed a mix of Western and East Asian dog
ancestry, or does it need extra ancestry from a wolf group?

Pass 1 (cluster):  breed_qpadm2p.py blocks OUT X_DIR[,X_DIR2] GROUPS.tsv[,GROUPS2.tsv] POLES.tsv [--min-dogs 3]
Pass 2 (anywhere): breed_qpadm2p.py fit OUT [--drop ETHIOPIAN_WOLF,AFRICAN_GOLDEN_WOLF]

POLES.tsv: Dog10K group code <tab> WEST|EAST. WEST = breeds developed in north-west / central Europe (wolfdogs
excluded), EAST = East Asian village dogs. A target that belongs to a pole is removed from that pole for its own tests.
Stored per 5 Mb block, each on the joint site set of its four populations (R0 = GOLDEN_JACKAL, Rj = every other wild group):
  y[t]  = f4(R0, Rj; T, West_t)        x_E[t] = f4(R0, Rj; East_t, West_t)        x_W[w] = f4(R0, Rj; W, West)
Models per target (right set: outgroups + every wolf group not used as a source):
  1-pole   T = West                         chi2 of y                       (df = rights)
  2-pole   T = West + a East                y = a x_E                       (df = rights - 1)
  2-pole + wolf  T = West + a East + c W    y = a x_E + c x_W, each wolf group W in turn (df = rights - 2)
A breed "needs wolf" when the 2-pole model is rejected and some 2-pole + wolf model fits with c > 2 se.
GLS with the block-jackknife covariance of the residual (two refinements); se of a, c by jackknife refits.
Outputs OUT.q2p.tsv (every 3-way model) and OUT.q2p_best.tsv (one row per target).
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
BLOCK = 5_000_000

if MODE == 'blocks':
    XDIRS, TABS, POLES = args[0].split(','), args[1].split(','), args[2]
    MIND = opt('--min-dogs', 3)
    gmap = {}
    for t in TABS:
        for l in open(t):
            x = l.rstrip('\n').split('\t')
            if l.startswith(('#', 'id\t')) or len(x) < 2 or x[1] in ('', '-'):
                continue
            gmap[x[0]] = 'RED_WOLF' if x[1] == 'REDWOLF_CL' else x[1]
    pole = {l.split('\t')[0]: l.split('\t')[1].strip() for l in open(POLES) if l.strip() and not l.startswith('#')}
    chroms = sorted((os.path.basename(f)[:-4] for f in glob.glob(f'{XDIRS[0]}/chr*.npz')), key=lambda c: int(c[3:]))
    acc_n, acc_c, meta = [], [], None
    for ch in chroms:
        zs = [np.load(f'{d}/{ch}.npz') for d in XDIRS]
        z = zs[0]
        for o in zs[1:]:
            assert np.array_equal(o['pos'], z['pos']), ch
        G = np.concatenate([o['G'] for o in zs], 1)
        ids = [i for o in zs for i in o['ids']]
        pos = z['pos'].astype(np.int64)
        if meta is None:
            wild = sorted(set(gmap.values()))
            cols = {g: [k for k, i in enumerate(ids) if gmap.get(i) == g] for g in wild}
            wild = [g for g in wild if len(cols[g]) >= 2]
            breeds = list(z['dog_groups'])
            iw = [k for k, b in enumerate(breeds) if pole.get(b) == 'WEST']
            ie = [k for k, b in enumerate(breeds) if pole.get(b) == 'EAST']
            meta = 1
            log(f'wild groups {wild}; West pole {len(iw)} groups, East pole {len(ie)} groups')

        def freq(c):
            g = G[:, c]; m = g >= 0; n = m.sum(1)
            return np.where(n >= 2, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)

        ac = z['dogA_ac'].astype(np.float32) + z['dogB_ac']; an = z['dogA_an'].astype(np.float32) + z['dogB_an']
        nd = an.max(0) / 2
        keep = np.flatnonzero(nd >= MIND)
        wac, wan = ac[:, iw].sum(1), an[:, iw].sum(1)
        eac, ean = ac[:, ie].sum(1), an[:, ie].sum(1)
        kac, kan = ac[:, keep], an[:, keep]
        inW = np.isin(keep, iw)[None, :]; inE = np.isin(keep, ie)[None, :]
        # per-target poles (target removed from its own pole)
        Wt_ac = wac[:, None] - kac * inW; Wt_an = wan[:, None] - kan * inW
        Et_ac = eac[:, None] - kac * inE; Et_an = ean[:, None] - kan * inE
        fr = lambda a, n, mn: np.where(n >= mn, a / np.maximum(n, 1), np.nan)
        PB, PWt, PEt = fr(kac, kan, 2), fr(Wt_ac, Wt_an, 20), fr(Et_ac, Et_an, 20)
        pdg = freq(cols['DINGO'])[:, None]                                  # SRA dingoes as an extra target
        pW0, pE0 = fr(wac, wan, 20)[:, None], fr(eac, ean, 20)[:, None]
        PB = np.c_[PB, pdg]; PWt = np.c_[PWt, pW0]; PEt = np.c_[PEt, pE0]
        PW = np.stack([freq(cols[g]) for g in wild], 1)
        p0 = PW[:, wild.index(R0)]
        rows = [g for g in wild if g != R0]
        PRow = PW[:, [wild.index(g) for g in rows]]
        mR = (np.isfinite(PRow) & np.isfinite(p0)[:, None]).astype(np.float32)
        dR = np.nan_to_num(p0[:, None] - PRow) * mR
        mY = (np.isfinite(PB) & np.isfinite(PWt)).astype(np.float32); dY = np.nan_to_num(PB - PWt) * mY
        mE = (np.isfinite(PEt) & np.isfinite(PWt)).astype(np.float32); dE = np.nan_to_num(PEt - PWt) * mE
        wsrc = [k for k, g in enumerate(wild) if g != R0]
        PWs = PW[:, wsrc]
        mX = (np.isfinite(PWs) & np.isfinite(pW0)).astype(np.float32); dX = np.nan_to_num(PWs - pW0) * mX
        blk = pos // BLOCK
        st = np.r_[0, np.flatnonzero(np.diff(blk)) + 1, len(pos)]
        for s, e in zip(st[:-1], st[1:]):
            r = dR[s:e].T; mr = mR[s:e].T
            acc_n.append(np.concatenate([r @ dY[s:e], r @ dE[s:e], r @ dX[s:e]], 1))
            acc_c.append(np.concatenate([mr @ mY[s:e], mr @ mE[s:e], mr @ mX[s:e]], 1))
        log(f'{ch}: {len(pos)} sites, {len(st) - 1} blocks')
    tn = [breeds[k] for k in keep] + ['DINGO']
    xnames = [f'Y:{t}' for t in tn] + [f'E:{t}' for t in tn] + [f'W:{wild[k]}' for k in wsrc]
    np.savez_compressed(f'{OUT}.q2blocks.npz', N=np.stack(acc_n), C=np.stack(acc_c), rows=np.array(rows),
                        xnames=np.array(xnames), targets=np.array(tn), ndog=np.r_[nd[keep], len(cols['DINGO'])],
                        pole=np.array([pole.get(t, '') for t in tn]))
    log('Q2BLOCKS-DONE')
    sys.exit()

# ---- pass 2 -------------------------------------------------------------------------------------------
z = np.load(f'{OUT}.q2blocks.npz', allow_pickle=True)
N, C = z['N'].astype(np.float64), z['C'].astype(np.float64)
rows, xn, targets, ndog, poles = list(z['rows']), list(z['xnames']), list(z['targets']), z['ndog'], list(z['pole'])
DROP = set(filter(None, opt('--drop', '').split(',')))
RW = list(filter(None, opt('--right-wolves', '').split(',')))   # restrict the wolf groups used as rights
SFX = opt('--suffix', '')
g = N.shape[0]
O = N.sum(0) / np.maximum(C.sum(0), 1)
Or = (N.sum(0) - N) / np.maximum(C.sum(0) - C, 1)
xi = {n: k for k, n in enumerate(xn)}
wolves = [r for r in rows if r not in NOT_WOLF]
base = [r for r in OUTGROUPS if r in rows and r not in DROP]
rwolves = [w for w in wolves if not RW or w in RW]
log(f'{g} blocks; outgroup rights {base}; wolf groups {wolves}')


def stat(right, col):
    ri = [rows.index(r) for r in right]
    return O[ri, xi[col]], Or[:, ri, xi[col]]


def jcov(reps):
    d = reps - reps.mean(0)
    v = (g - 1) / g * d.T @ d
    return v + np.eye(len(v)) * 1e-9 * np.trace(v) / len(v)


def gls(y, yr, X, Xr):
    """y ~ X b (X: n x k). Returns b, se, chi2, df, p."""
    k = X.shape[1]
    Vi = np.linalg.inv(jcov(yr))
    b = np.linalg.solve(X.T @ Vi @ X, X.T @ Vi @ y)
    for _ in range(2):
        Vi = np.linalg.inv(jcov(yr - np.einsum('rnk,k->rn', Xr, b)))
        b = np.linalg.solve(X.T @ Vi @ X, X.T @ Vi @ y)
    br = np.stack([np.linalg.solve(Xr[r].T @ Vi @ Xr[r], Xr[r].T @ Vi @ yr[r]) for r in range(g)])
    se = np.sqrt((g - 1) / g * ((br - br.mean(0)) ** 2).sum(0))
    res = y - X @ b; c2 = float(res @ Vi @ res); df = len(y) - k
    return b, se, c2, df, float(chi2d.sf(c2, df))


out, best = [], []
for t, T in enumerate(targets):
    if not np.isfinite(O[:, xi[f'Y:{T}']]).all():
        continue
    right = base + rwolves
    y, yr = stat(right, f'Y:{T}'); xe, xer = stat(right, f'E:{T}')
    c1 = float(y @ np.linalg.solve(jcov(yr), y)); p1 = float(chi2d.sf(c1, len(y)))
    b2, s2, c2, d2, p2 = gls(y, yr, xe[:, None], xer[:, :, None])
    fits = []
    for W in wolves:
        rr = base + [w for w in rwolves if w != W]
        y3, y3r = stat(rr, f'Y:{T}'); e3, e3r = stat(rr, f'E:{T}'); w3, w3r = stat(rr, f'W:{W}')
        X = np.c_[e3, w3]; Xr = np.stack([e3r, w3r], 2)
        b3, s3, c3, d3, p3 = gls(y3, y3r, X, Xr)
        fits.append((W, b3[0], s3[0], b3[1], s3[1], c3, d3, p3))
        out.append(f'{T}\t{int(ndog[t])}\t{poles[t]}\t{W}\t{b3[0]:.4f}\t{s3[0]:.4f}\t{b3[1]:.4f}\t{s3[1]:.4f}\t{c3:.1f}\t{d3}\t{p3:.3g}\n')
    okw = sorted([f for f in fits if f[7] > 0.05 and f[3] > 2 * f[4]], key=lambda f: -f[7])
    bw = max(fits, key=lambda f: f[7])
    needs = 'yes' if (p2 < 0.01 and okw) else ('unresolved' if p2 < 0.01 else 'no')
    best.append(f'{T}\t{int(ndog[t])}\t{poles[t]}\t{p1:.3g}\t{b2[0]:.4f}\t{s2[0]:.4f}\t{c2:.1f}\t{d2}\t{p2:.3g}\t'
                f'{bw[0]}\t{bw[1]:.4f}\t{bw[3]:.4f}\t{bw[4]:.4f}\t{bw[7]:.3g}\t{",".join(f[0] for f in okw)}\t{needs}\n')
sfx = ('' if not DROP else '.drop') + SFX
with open(f'{OUT}{sfx}.q2p.tsv', 'w') as w:
    w.write('target\tn\tpole\twolf\teast\teast_se\twolf_w\twolf_se\tchi2\tdf\tp\n'); w.writelines(out)
with open(f'{OUT}{sfx}.q2p_best.tsv', 'w') as w:
    w.write('target\tn\tpole\tp_west_only\teast\teast_se\tchi2_2pole\tdf_2pole\tp_2pole\tbest_wolf\tbest_east\tbest_wolf_w\t'
            'best_wolf_se\tp_best\tfitting_wolves\tneeds_wolf\n')
    w.writelines(best)
log('Q2P-DONE')
