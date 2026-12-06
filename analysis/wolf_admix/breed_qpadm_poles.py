#!/usr/bin/env python3
"""qpAdm with several dog poles (golden-jackal outgroup): which mix of dog ancestries explains a breed, and does it need
extra ancestry from a wolf group on top?

Pass 1 (cluster):  breed_qpadm_poles.py blocks OUT X_DIR[,X_DIR2] GROUPS.tsv[,GROUPS2.tsv] POLES.tsv [--min-dogs 3] [--pole-min-an 20]
Pass 2 (anywhere): breed_qpadm_poles.py fit OUT [--drop ETHIOPIAN_WOLF,AFRICAN_GOLDEN_WOLF] [--right-wolves A,B] [--suffix S]

POLES.tsv: Dog10K group code <tab> pole name. WEST is the base pole (north-west / central European breeds); every other
name is an extra pole (e.g. EAST = East Asian village dogs, GSD = German Shepherd line, SWASIA = Iranian, Azerbaijani
and Afghan village dogs, ARCTIC = Malamute, Greenland and Alaskan village dogs, AFRICA = Kenyan and Liberian village
dogs, DINGO = the SRA dingoes, a wild-table group used as a pole). A target that belongs to a pole is removed from that pole for its own tests.
Stored per 5 Mb block, each on the joint site set of its four populations (R0 = GOLDEN_JACKAL, Rj = every other wild group):
  y[t] = f4(R0, Rj; T, West_t)     x_P[t] = f4(R0, Rj; P_t, West_t) for each extra pole P     x_W[w] = f4(R0, Rj; W, West)
Models per target, for every subset S of the extra poles (right set: outgroups + every wolf group not used as a source):
  dogs only   T = West + sum_{P in S} a_P (P - West)                 (S empty: chi2 of y)
  dogs + wolf T = West + sum a_P (P - West) + c (W - West), each wolf group W in turn
A dog-only model fits when p > 0.01 and every weight (West = 1 - sum a) is > -2 se. A breed "needs wolf" when no dog-only
model fits and some dogs + wolf model fits (p > 0.05, feasible dog weights, c > 2 se).
GLS with the block-jackknife covariance of the residual (two refinements); se by jackknife refits.
Outputs OUT.qkp.tsv (every model) and OUT.qkp_best.tsv (one row per target).
"""
import glob, itertools, os, sys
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
    MIND = opt('--min-dogs', 3); PMIN = opt('--pole-min-an', 20)   # alleles a pole needs at a site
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
            XP = sorted({p for p in pole.values() if p != 'WEST'})
            ip = {P: [k for k, b in enumerate(breeds) if pole.get(b) == P] for P in XP}
            # a pole may instead be a wild-table group (e.g. the SRA dingoes, pseudo-haploid): same frequency for every target
            wp = {P: [c for code, pp in pole.items() if pp == P and code in cols for c in cols[code]] for P in XP}
            assert all(not (ip[P] and wp[P]) for P in XP), 'a pole mixes Dog10K and wild-table groups'
            meta = 1
            log(f'wild groups {wild}; West pole {len(iw)} groups; ' + '; '.join(f'{P} {len(ip[P])} groups/{len(wp[P])} wild samples' for P in XP))

        def freq(c):
            g = G[:, c]; m = g >= 0; n = m.sum(1)
            return np.where(n >= 2, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)

        ac = z['dogA_ac'].astype(np.float32) + z['dogB_ac']; an = z['dogA_an'].astype(np.float32) + z['dogB_an']
        nd = an.max(0) / 2
        keep = np.flatnonzero(nd >= MIND)
        kac, kan = ac[:, keep], an[:, keep]
        fr = lambda a, n, mn: np.where(n >= mn, a / np.maximum(n, 1), np.nan)

        def per_target(idx):
            # pole frequency with each target removed from its own pole; last column = whole pole (dingo target)
            pac, pan = ac[:, idx].sum(1), an[:, idx].sum(1)
            inP = np.isin(keep, idx)[None, :]
            return np.c_[fr(pac[:, None] - kac * inP, pan[:, None] - kan * inP, PMIN), fr(pac, pan, PMIN)]
        PWt = per_target(iw); pW0 = PWt[:, -1:]
        def wild_pole(c):
            g = G[:, c]; m = g >= 0; n = m.sum(1)
            f = np.where(n >= PMIN, np.where(m, g, 0).sum(1) / np.maximum(n, 1), np.nan)
            return np.repeat(f[:, None], len(keep) + 1, 1)
        PPt = {P: wild_pole(wp[P]) if wp[P] else per_target(ip[P]) for P in XP}
        PB = np.c_[fr(kac, kan, 2), freq(cols['DINGO'])]                     # SRA dingoes as an extra target
        PW = np.stack([freq(cols[g]) for g in wild], 1)
        p0 = PW[:, wild.index(R0)]
        rows = [g for g in wild if g != R0]
        PRow = PW[:, [wild.index(g) for g in rows]]
        mR = (np.isfinite(PRow) & np.isfinite(p0)[:, None]).astype(np.float32)
        dR = np.nan_to_num(p0[:, None] - PRow) * mR
        mY = (np.isfinite(PB) & np.isfinite(PWt)).astype(np.float32); dY = np.nan_to_num(PB - PWt) * mY
        dE, mE = [], []
        for P in XP:
            m = (np.isfinite(PPt[P]) & np.isfinite(PWt)).astype(np.float32); dE.append(np.nan_to_num(PPt[P] - PWt) * m); mE.append(m)
        dE, mE = np.concatenate(dE, 1), np.concatenate(mE, 1)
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
    xnames = [f'Y:{t}' for t in tn] + [f'{P}:{t}' for P in XP for t in tn] + [f'W:{wild[k]}' for k in wsrc]
    np.savez_compressed(f'{OUT}.qkblocks.npz', xpoles=np.array(XP), N=np.stack(acc_n), C=np.stack(acc_c), rows=np.array(rows),
                        xnames=np.array(xnames), targets=np.array(tn), ndog=np.r_[nd[keep], len(cols['DINGO'])],
                        pole=np.array([pole.get(t, '') for t in tn]))
    log('QKBLOCKS-DONE')
    sys.exit()

# ---- pass 2 -------------------------------------------------------------------------------------------
z = np.load(f'{OUT}.qkblocks.npz', allow_pickle=True)
N, C = z['N'].astype(np.float64), z['C'].astype(np.float64)
rows, xn, targets, ndog, poles = list(z['rows']), list(z['xnames']), list(z['targets']), z['ndog'], list(z['pole'])
XP = list(z['xpoles'])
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
SUBSETS = [S for k in range(len(XP) + 1) for S in itertools.combinations(XP, k)]
log(f'{g} blocks; outgroup rights {base}; wolf groups {wolves}; extra poles {XP}; {len(SUBSETS)} pole subsets')


def stat(right, col):
    ri = [rows.index(r) for r in right]
    return O[ri, xi[col]], Or[:, ri, xi[col]]


def jcov(reps):
    d = reps - reps.mean(0)
    v = (g - 1) / g * d.T @ d
    return v + np.eye(len(v)) * 1e-9 * np.trace(v) / len(v)


def gls(y, yr, X, Xr, nd):
    """y ~ X b (X: n x k). Returns b, se, se of sum(b) (West weight = 1 - sum), chi2, df, p."""
    k = X.shape[1]
    Vi = np.linalg.inv(jcov(yr))
    b = np.linalg.solve(X.T @ Vi @ X, X.T @ Vi @ y)
    for _ in range(2):
        Vi = np.linalg.inv(jcov(yr - np.einsum('rnk,k->rn', Xr, b)))
        b = np.linalg.solve(X.T @ Vi @ X, X.T @ Vi @ y)
    br = np.stack([np.linalg.solve(Xr[r].T @ Vi @ Xr[r], Xr[r].T @ Vi @ yr[r]) for r in range(g)])
    jse = lambda v: float(np.sqrt((g - 1) / g * ((v - v.mean(0)) ** 2).sum(0)))
    se = np.array([jse(br[:, i]) for i in range(k)])
    res = y - X @ b; c2 = float(res @ Vi @ res); df = len(y) - k
    return b, se, jse(br.sum(1)), c2, df, float(chi2d.sf(c2, df))


def fmt_w(S, b, se, west, wse):
    return ';'.join([f'WEST={west:.3f}({wse:.3f})'] + [f'{P}={b[i]:.3f}({se[i]:.3f})' for i, P in enumerate(S)])


out, best = [], []
for t, T in enumerate(targets):
    if T in XP:                                   # e.g. the dingoes when they are a pole
        continue
    if not np.isfinite(O[:, xi[f'Y:{T}']]).all():
        continue
    dog, wolf = [], []
    for S in SUBSETS:
        for W in [None] + wolves:
            rr = base + [w for w in rwolves if w != W]
            y, yr = stat(rr, f'Y:{T}')
            cols_ = [f'{P}:{T}' for P in S] + ([f'W:{W}'] if W else [])
            if not cols_:
                c2 = float(y @ np.linalg.solve(jcov(yr), y)); df = len(y); p = float(chi2d.sf(c2, df))
                b = se = np.zeros(0); west, wse, feas = 1.0, 0.0, True
            else:
                xs = [stat(rr, c) for c in cols_]
                X = np.stack([x for x, _ in xs], 1); Xr = np.stack([xr for _, xr in xs], 2)
                if not (np.isfinite(X).all() and np.isfinite(Xr).all()):
                    continue
                nd = len(S)
                b, se, sse, c2, df, p = gls(y, yr, X, Xr, nd)
                west = 1 - b.sum(); wse = sse
                feas = all(b[i] > -2 * se[i] for i in range(nd)) and west > -2 * wse
            rec = (S, W, b, se, west, wse, c2, df, p, feas)
            (wolf if W else dog).append(rec)
            Sn = '+'.join(('WEST',) + S)
            ww = f'{b[-1]:.4f}\t{se[-1]:.4f}' if W else '\t'
            out.append(f'{T}\t{int(ndog[t])}\t{poles[t]}\t{Sn}\t{W or ""}\t{fmt_w(S, b, se, west, wse)}\t{ww}\t{c2:.1f}\t{df}\t{p:.3g}\t{int(feas)}\n')
    okd = [r for r in dog if r[8] > 0.01 and r[9]]
    okd.sort(key=lambda r: (len(r[0]), -r[8]))
    okw = [r for r in wolf if r[8] > 0.05 and r[9] and r[2][-1] > 2 * r[3][-1]]
    okw.sort(key=lambda r: (len(r[0]), -r[8]))
    full = [r for r in dog if len(r[0]) == len(XP)]
    pfull = full[0][8] if full else np.nan
    bd = okd[0] if okd else max(dog, key=lambda r: r[8])
    needs = 'no' if okd else ('yes' if okw else 'unresolved')
    bw = okw[0] if okw else max(wolf, key=lambda r: r[8])
    best.append(f'{T}\t{int(ndog[t])}\t{poles[t]}\t{dog[0][8]:.3g}\t{pfull:.3g}\t{"+".join(("WEST",) + bd[0])}\t'
                f'{fmt_w(bd[0], bd[2], bd[3], bd[4], bd[5])}\t{bd[8]:.3g}\t{"+".join(("WEST",) + bw[0])}\t{bw[1]}\t'
                f'{bw[2][-1]:.4f}\t{bw[3][-1]:.4f}\t{fmt_w(bw[0], bw[2], bw[3], bw[4], bw[5])}\t{bw[8]:.3g}\t'
                f'{",".join(sorted({r[1] for r in okw}))}\t{needs}\n')
sfx = ('' if not DROP else '.drop') + SFX
with open(f'{OUT}{sfx}.qkp.tsv', 'w') as w:
    w.write('target\tn\tpole\tdog_sources\twolf\tdog_weights\twolf_w\twolf_se\tchi2\tdf\tp\tfeasible\n'); w.writelines(out)
with open(f'{OUT}{sfx}.qkp_best.tsv', 'w') as w:
    w.write('target\tn\tpole\tp_west_only\tp_all_poles\tbest_dog_model\tbest_dog_weights\tp_best_dog\t'
            'best_wolf_model\tbest_wolf\twolf_w\twolf_se\twolf_model_dog_weights\tp_best_wolf\tfitting_wolves\tneeds_wolf\n')
    w.writelines(best)
log('QKP-DONE')
