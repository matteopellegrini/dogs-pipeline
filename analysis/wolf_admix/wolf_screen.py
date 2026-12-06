#!/usr/bin/env python3
"""Pass 2 of the wolf grouping + dog-admixture screen, on the per-chromosome npz files from wolf_extract.py.

    wolf_screen.py qc X_DIR META.tsv OUT_PREFIX [--min-called 150000] [--every 8]
    wolf_screen.py f4 X_DIR GROUPS.tsv OUT_PREFIX [--block 5000000]

qc: per-sample called sites; wolf-only PCA (pairwise-overlap covariance, so low-coverage genomes need no imputation)
    and pairwise pseudo-haploid mismatch (duplicates / close relatives) on a thinned set of wolf-variable sites.
    -> OUT.qc.tsv, OUT.mismatch.npy, OUT.ids.txt, OUT.eigval.txt

f4: GROUPS.tsv = id <tab> wgroup (wolf group name, or COYOTE / DINGO / any label; '-' or missing = not used).
    Outgroup = COYOTE (pooled), dogs = Dog10K breed + village dogs split in halves A (test) and B (source stand-in).
    Per wolf i in group g (sites where i, the rest of g, coyotes and both dog halves are called):
      D_grp   = D(G-i, Wi; DogA, Coyote)          >0: Wi shares more alleles with dogs than the rest of its group
      a_grp   = f4(C, DA; G-i, Wi) / f4(C, DA; G-i, DB)   dog share of Wi relative to its group
      D_all / a_all   the same against all screened wolves except i (pooled)
    Per group pair (x, y): D(Gx, Gy; DogA, Coyote), and per group f4-ratio against all wolves.
    Errors: delete-one jackknife over BLOCK-bp blocks.  -> OUT.wolf.tsv, OUT.groups.tsv, OUT.pairs.tsv
"""
import glob, os, sys
from collections import defaultdict
import numpy as np

mode, XDIR, TAB, OUT = sys.argv[1:5]
args = sys.argv[5:]
opt = lambda k, d: type(d)(args[args.index(k) + 1]) if k in args else d
log = lambda *a: print(*a, file=sys.stderr, flush=True)
files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
log(f'{len(files)} chromosome files')


def load(f):
    z = np.load(f, allow_pickle=False)
    return {k: z[k] for k in z.files}


def jack(num, den):
    """num, den: [blocks x k]; ratio estimate and delete-one block jackknife SE per column."""
    N, Dn = num.sum(0), den.sum(0)
    est = np.divide(N, Dn, out=np.full(N.shape, np.nan), where=Dn != 0)
    g = num.shape[0]
    rn, rd = N - num, Dn - den
    reps = np.divide(rn, rd, out=np.full(rn.shape, np.nan), where=rd != 0)
    se = np.sqrt((g - 1) / g * np.nansum((reps - np.nanmean(reps, 0)) ** 2, 0))
    return est, se


if mode == 'qc':
    MINC = opt('--min-called', 150000); EVERY = opt('--every', 8)
    meta = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(TAB) if not l.startswith('id\t')}
    called = None; sub = []
    for f in files:
        z = load(f); G = z['G']; ids = list(z['ids'])
        c = (G >= 0).sum(0)
        called = c if called is None else called + c
        wolf = np.array([meta.get(i, ['', ''])[1] == 'WOLF' for i in ids])
        gw = G[:, wolf]
        m = gw >= 0
        nc = m.sum(1); f1 = np.where(m, gw, 0).sum(1) / np.maximum(nc, 1)
        keep = np.flatnonzero((nc >= 50) & (f1 >= 0.05) & (f1 <= 0.95))[::EVERY]
        sub.append(G[keep])
        log(f'{os.path.basename(f)}: {len(keep)} PCA sites')
    X = np.concatenate(sub); del sub
    ids = np.array(ids)
    wolf = np.array([meta.get(i, ['', ''])[1] == 'WOLF' for i in ids])
    use = wolf & (called >= MINC)
    W = X[:, use].astype(np.float32); M = W >= 0
    p = np.where(M, W, 0).sum(1) / np.maximum(M.sum(1), 1)
    sd = np.sqrt(np.maximum(p * (1 - p), 1e-3))
    Z = np.where(M, (W - p[:, None]) / sd[:, None], 0).astype(np.float32)
    Mf = M.astype(np.float32)
    ov = Mf.T @ Mf
    C = (Z.T @ Z) / np.maximum(ov, 1)
    C = C - C.mean(0) - C.mean(1)[:, None] + C.mean()          # double-centre
    ev, evec = np.linalg.eigh(C); o = np.argsort(ev)[::-1]; ev, evec = ev[o], evec[:, o]
    pcs = evec[:, :10] * np.sqrt(np.maximum(ev[:10], 0))
    A1 = (W == 1).astype(np.float32); A0 = (W == 0).astype(np.float32)
    mis = (A1.T @ A0 + A0.T @ A1) / np.maximum(ov, 1)
    np.fill_diagonal(mis, np.nan)
    uid = ids[use]
    np.save(f'{OUT}.mismatch.npy', mis); np.save(f'{OUT}.overlap.npy', ov)
    open(f'{OUT}.ids.txt', 'w').write('\n'.join(uid) + '\n')
    open(f'{OUT}.eigval.txt', 'w').write('\n'.join(f'{x:.5f}' for x in ev[:30]) + '\n')
    k = {s: j for j, s in enumerate(uid)}
    with open(f'{OUT}.qc.tsv', 'w') as w:
        w.write('id\tgroup\tlabel\tcountry\tdepth\tcalled\tpca_sites\tused\t' + '\t'.join(f'PC{j+1}' for j in range(10)) +
                '\tnn_id\tnn_mismatch\tnn_overlap\tmedian_mismatch\n')
        for j, s in enumerate(ids):
            mt = meta.get(s, [s, '', '', '', ''])
            row = [s, mt[1], mt[2], mt[3], mt[4], str(int(called[j])), str(int((X[:, j] >= 0).sum())), str(int(use[j]))]
            if s in k:
                r = k[s]; nn = int(np.nanargmin(mis[r]))
                row += [f'{x:.5f}' for x in pcs[r]] + [uid[nn], f'{mis[r, nn]:.4f}', str(int(ov[r, nn])), f'{np.nanmedian(mis[r]):.4f}']
            else:
                row += [''] * 14
            w.write('\t'.join(row) + '\n')
    log('QC-DONE', int(use.sum()), 'wolves in PCA,', X.shape[0], 'sites; eigvals', ev[:5])

elif mode == 'f4':
    BLOCK = opt('--block', 5_000_000)
    gmap = {}
    for l in open(TAB):
        if l.startswith('#') or l.startswith('id\t') or not l.strip():
            continue
        x = l.rstrip('\n').split('\t')
        if len(x) > 1 and x[1] not in ('', '-'):
            gmap[x[0]] = x[1]
    acc = defaultdict(list)                                     # name -> list of [blocks x k] arrays per chromosome
    order = None
    for ci, f in enumerate(files):
        z = load(f); G = z['G']; ids = list(z['ids']); pos = z['pos'].astype(np.int64)
        if order is None:
            wgroups = sorted({g for g in gmap.values() if g not in ('COYOTE',)})
            wolves = [i for i in ids if i in gmap and gmap[i] not in ('COYOTE',)]
            col = {i: ids.index(i) for i in ids}
            coy = [col[i] for i in ids if gmap.get(i) == 'COYOTE']
            screened = [i for i in wolves if gmap[i] not in ('DINGO', 'REDWOLF_CL')]
            order = (wgroups, wolves, coy, screened)
            log(f'{len(wolves)} samples in {len(wgroups)} groups; {len(coy)} coyotes; {len(screened)} wolves in the pooled reference')
        wgroups, wolves, coy, screened = order
        blk = pos // BLOCK
        starts = np.r_[0, np.flatnonzero(np.diff(blk)) + 1]
        red = lambda a: np.add.reduceat(a, starts, axis=0)

        def freq(cols):
            g = G[:, cols]; m = g >= 0
            return np.where(m, g, 0).sum(1).astype(np.float32), m.sum(1).astype(np.float32)
        cs, cn = freq(coy)
        pC = np.where(cn >= 2, cs / np.maximum(cn, 1), np.nan)
        dA = z['dogA_ac'].sum(1).astype(np.float32); nA = z['dogA_an'].sum(1).astype(np.float32)
        dB = z['dogB_ac'].sum(1).astype(np.float32); nB = z['dogB_an'].sum(1).astype(np.float32)
        pA = np.where(nA >= 20, dA / np.maximum(nA, 1), np.nan); pB = np.where(nB >= 20, dB / np.maximum(nB, 1), np.nan)
        base = np.isfinite(pC) & np.isfinite(pA) & np.isfinite(pB)
        x_ = pC - pA                                             # (C - DA)
        dd = pA + pC - 2 * pA * pC                               # D-denominator dog/outgroup term
        # group sums
        gs, gn = {}, {}
        for g in wgroups:
            gs[g], gn[g] = freq([col[i] for i in wolves if gmap[i] == g])
        ss, sn = freq([col[i] for i in screened])
        # per wolf
        W = G[:, [col[i] for i in wolves]].astype(np.float32)
        Mw = W >= 0
        GS = np.stack([gs[gmap[i]] for i in wolves], 1); GN = np.stack([gn[gmap[i]] for i in wolves], 1)
        ins = np.array([i in set(screened) for i in wolves], np.float32)
        for tag, S_, N_, self_in in (('grp', GS, GN, np.ones(len(wolves), np.float32)),
                                     ('all', ss[:, None], sn[:, None], ins)):
            Wv = np.where(Mw, W, 0)
            rs = S_ - Wv * self_in; rn = N_ - Mw * self_in
            ok = Mw & (rn >= 1) & base[:, None]
            pr = np.where(ok, rs / np.maximum(rn, 1), 0)
            xi = np.where(ok, Wv, 0)
            xx = np.where(base, x_, 0)[:, None]
            numD = np.where(ok, (pr - xi) * xx, 0)               # (Wi - pG-i)(DA - C): >0 = Wi closer to dogs
            denD = np.where(ok, (pr + xi - 2 * pr * xi) * np.where(base, dd, 0)[:, None], 0)
            numF = np.where(ok, xx * (pr - xi), 0)               # f4(C, DA; G-i, Wi)
            denF = np.where(ok, xx * (pr - np.where(base, pB, 0)[:, None]), 0)   # f4(C, DA; G-i, DB)
            acc[f'D_{tag}_n'].append(red(numD)); acc[f'D_{tag}_d'].append(red(denD))
            acc[f'a_{tag}_n'].append(red(numF)); acc[f'a_{tag}_d'].append(red(denF))
            acc[f'sites_{tag}'].append(red(ok.astype(np.float32)))
        # group pairs: D(Gx, Gy; DA, C) and per-group f4-ratio vs pooled screened wolves
        P = np.stack([np.where(gn[g] >= 2, gs[g] / np.maximum(gn[g], 1), np.nan) for g in wgroups], 1)
        nG = len(wgroups)
        pn, pd_ = [], []
        for a in range(nG):
            for b in range(nG):
                if a == b:
                    continue
                ok = base & np.isfinite(P[:, a]) & np.isfinite(P[:, b])
                px, py = np.where(ok, P[:, a], 0), np.where(ok, P[:, b], 0)
                pn.append(np.where(ok, (py - px) * (pA - pC), 0))          # >0: Gy closer to dogs than Gx
                pd_.append(np.where(ok, (px + py - 2 * px * py) * dd, 0))
        acc['pair_n'].append(red(np.nan_to_num(np.stack(pn, 1))))
        acc['pair_d'].append(red(np.nan_to_num(np.stack(pd_, 1))))
        pS = np.where(sn >= 10, ss / np.maximum(sn, 1), np.nan)
        ok = base[:, None] & np.isfinite(P) & np.isfinite(pS)[:, None]
        acc['ga_n'].append(red(np.where(ok, x_[:, None] * (pS[:, None] - P), 0)))
        acc['ga_d'].append(red(np.where(ok, x_[:, None] * (pS[:, None] - pB[:, None]), 0)))
        log(f'{os.path.basename(f)} done ({int(base.sum())} usable sites)')
    cat = {k: np.concatenate(v) for k, v in acc.items()}
    wgroups, wolves, coy, screened = order
    res = {}
    for tag in ('grp', 'all'):
        res[f'D_{tag}'] = jack(cat[f'D_{tag}_n'], cat[f'D_{tag}_d'])
        res[f'a_{tag}'] = jack(cat[f'a_{tag}_n'], cat[f'a_{tag}_d'])
        res[f'sites_{tag}'] = cat[f'sites_{tag}'].sum(0)
    with open(f'{OUT}.wolf.tsv', 'w') as w:
        w.write('id\tgroup\tsites_grp\tD_grp\tZ_grp\ta_grp\ta_grp_se\tsites_all\tD_all\tZ_all\ta_all\ta_all_se\n')
        for j, i in enumerate(wolves):
            r = [i, gmap[i]]
            for tag in ('grp', 'all'):
                D, Ds = res[f'D_{tag}']; a, as_ = res[f'a_{tag}']
                r += [str(int(res[f'sites_{tag}'][j])), f'{D[j]:.4f}', f'{D[j] / Ds[j] if Ds[j] else 0:.2f}', f'{a[j]:.4f}', f'{as_[j]:.4f}']
            w.write('\t'.join(r) + '\n')
    D, Ds = jack(cat['pair_n'], cat['pair_d'])
    with open(f'{OUT}.pairs.tsv', 'w') as w:
        w.write('Gx\tGy\tD\tZ\n')
        k = 0
        for a in range(len(wgroups)):
            for b in range(len(wgroups)):
                if a == b:
                    continue
                w.write(f'{wgroups[a]}\t{wgroups[b]}\t{D[k]:.4f}\t{D[k] / Ds[k] if Ds[k] else 0:.2f}\n'); k += 1
    a, as_ = jack(cat['ga_n'], cat['ga_d'])
    nmem = {g: sum(gmap[i] == g for i in wolves) for g in wgroups}
    with open(f'{OUT}.groups.tsv', 'w') as w:
        w.write('group\tn\ta_vs_all\tse\tZ\n')
        for j, g in enumerate(wgroups):
            w.write(f'{g}\t{nmem[g]}\t{a[j]:.4f}\t{as_[j]:.4f}\t{a[j] / as_[j] if as_[j] else 0:.2f}\n')
    log('F4-DONE')
