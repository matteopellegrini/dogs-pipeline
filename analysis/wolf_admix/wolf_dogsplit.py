#!/usr/bin/env python3
"""Is a wolf group's extra allele sharing with dogs recent (crossing with local dogs) or old (shared ancestry)?

    wolf_dogsplit.py X_DIR GROUPS.tsv POLES.tsv OUT_PREFIX [--block 5000000]

X_DIR: wolf_extract.py npz files (pseudo-haploid wild genotypes G + Dog10K allele counts per dog group).
GROUPS.tsv: id <tab> wgroup (COYOTE = outgroup, DINGO = SRA dingoes, '-' = unused), as for wolf_screen.py.
POLES.tsv: Dog10K code <tab> pole (WEST, EAST, SWASIA, ARCTIC, AFRICA, ...); dog sources = poles, plus DINGO from G.

For wolf group G and dog source S:   f4(Coyote, S; R, G) = mean over sites of (pC - pS)(pR - pG)
R = all Eurasian wolves except G (pooled), so > 0 means G shares more alleles with S than other Eurasian wolves do.
f4 adds along tree branches, so if G's excess comes only from sharing ancestry with the wolves dogs came from, it is
the SAME for every dog source (the dingo's long isolated drift does not enter); recent gene flow between G and the dogs
of one region raises f4 for that source only. Reported per (G, S), and the contrast f4(local) - f4(DINGO) per G.
Sites: transversions and all, where coyotes (>= 2 alleles), R (>= 10), G (>= 2) and every dog source are called.
Errors: delete-one block jackknife (differences jackknifed jointly). -> OUT.f4.tsv, OUT.contrast.tsv, OUT.pairs.tsv (every source pair per group)
"""
import glob, os, sys
import numpy as np

XDIR, TAB, POLES, OUT = sys.argv[1:5]
args = sys.argv[5:]
BLOCK = int(args[args.index('--block') + 1]) if '--block' in args else 5_000_000
log = lambda *a: print(*a, file=sys.stderr, flush=True)
NONEURASIA = {'CANADA', 'USA', 'EASTERN_WOLF', 'MEXICAN', 'GREENLAND', 'REDWOLF_CL', 'HIMALAYAN', 'DINGO', 'COYOTE'}
LOCAL = {'IBERIA': 'WEST', 'ITALY': 'WEST', 'SICILY': 'WEST', 'GREECE': 'WEST', 'E_EUROPE': 'WEST', 'SCANDINAVIA': 'WEST',
         'FINLAND': 'WEST', 'RUSSIA': 'WEST', 'MIDDLE_EAST': 'SWASIA', 'IRAN': 'SWASIA', 'PAKISTAN': 'SWASIA',
         'C_ASIA': 'SWASIA', 'INDIA': 'SWASIA', 'CHINA': 'EAST', 'JAPAN': 'EAST', 'HIMALAYAN': 'EAST',
         'CANADA': 'ARCTIC', 'USA': 'ARCTIC'}
gmap = {}
for l in open(TAB):
    x = l.rstrip('\n').split('\t')
    if not l.startswith(('#', 'id\t')) and len(x) > 1 and x[1] not in ('', '-'):
        gmap[x[0]] = x[1]
pole = {}
for l in open(POLES):
    x = l.rstrip('\n').split('\t')
    if not l.startswith('#') and len(x) > 1 and x[1] != 'DINGO':
        pole[x[0]] = x[1]
files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
setup = None
acc = {k: [] for k in ('num', 'cnt')}
for f in files:
    z = np.load(f); G = z['G']; ids = list(z['ids']); pos = z['pos'].astype(np.int64)
    if setup is None:
        col = {i: j for j, i in enumerate(ids)}
        wg = sorted({g for i, g in gmap.items() if i in col and g not in ('COYOTE', 'DINGO')})
        wg = [g for g in wg if sum(gmap.get(i) == g for i in ids) >= 2]
        members = {g: [col[i] for i in ids if gmap.get(i) == g] for g in wg + ['COYOTE', 'DINGO']}
        dg = list(z['dog_groups'])
        sources = sorted(set(pole.values())) + ['DINGO']
        scol = {s: [k for k, c in enumerate(dg) if pole.get(c) == s] for s in sources if s != 'DINGO'}
        setup = (wg, members, sources, scol)
        log(f'{len(wg)} wolf groups; sources ' + ', '.join(f'{s}({len(scol[s]) if s in scol else len(members["DINGO"])})' for s in sources))
    wg, members, sources, scol = setup

    def wild(cols):
        g = G[:, cols]; m = g >= 0
        return np.where(m, g, 0).sum(1).astype(np.float64), m.sum(1).astype(np.float64)
    cs, cn = wild(members['COYOTE'])
    pC = np.where(cn >= 2, cs / np.maximum(cn, 1), np.nan)
    pS = []
    for s in sources:
        if s == 'DINGO':
            a, n = wild(members['DINGO']); ok = n >= 10
        else:
            a = (z['dogA_ac'][:, scol[s]].astype(np.float64) + z['dogB_ac'][:, scol[s]]).sum(1)
            n = (z['dogA_an'][:, scol[s]].astype(np.float64) + z['dogB_an'][:, scol[s]]).sum(1); ok = n >= 10
        pS.append(np.where(ok, a / np.maximum(n, 1), np.nan))
    pS = np.stack(pS, 1)                                            # sites x sources
    base = np.isfinite(pC) & np.isfinite(pS).all(1)
    tv = z['tv'].astype(bool)
    gsum = {g: wild(members[g]) for g in wg}
    eur = [g for g in wg if g not in NONEURASIA]
    es = sum(gsum[g][0] for g in eur); en = sum(gsum[g][1] for g in eur)
    blk = pos // BLOCK; starts = np.r_[0, np.flatnonzero(np.diff(blk)) + 1]
    num = np.zeros((len(starts), 2, len(wg), len(sources))); cnt = np.zeros((len(starts), 2, len(wg)))
    X = (pC[:, None] - pS)                                          # sites x sources
    for k, g in enumerate(wg):
        s_, n_ = gsum[g]
        rs, rn = (es - s_, en - n_) if g in eur else (es, en)
        ok = base & (n_ >= 2) & (rn >= 10)
        pG = s_ / np.maximum(n_, 1); pR = rs / np.maximum(rn, 1)
        y = np.where(ok, pR - pG, 0)
        prod = X * y[:, None]; prod[~ok] = 0
        for t, sel in enumerate((np.ones_like(ok), tv)):
            num[:, t, k] = np.add.reduceat(np.where(sel[:, None], prod, 0), starts, 0)
            cnt[:, t, k] = np.add.reduceat((ok & sel).astype(np.float64), starts)
    acc['num'].append(num); acc['cnt'].append(cnt)
    log(f'{os.path.basename(f)}: {int(base.sum())} sites')

wg, members, sources, scol = setup
num = np.concatenate(acc['num']); cnt = np.concatenate(acc['cnt'])     # blocks x 2 x G x S, blocks x 2 x G
nb = num.shape[0]
est = num.sum(0) / cnt.sum(0)[..., None]
reps = (num.sum(0)[None] - num) / (cnt.sum(0)[None] - cnt)[..., None]   # delete-one replicates


def se(r):
    return np.sqrt((nb - 1) / nb * np.nansum((r - np.nanmean(r, 0)) ** 2, 0))


S_ = se(reps)
si = {s: j for j, s in enumerate(sources)}
with open(f'{OUT}.f4.tsv', 'w') as w:
    w.write('sites\twgroup\tn\tsource\tf4\tse\tZ\tn_sites\n')
    for t, tag in enumerate(('all', 'tv')):
        for k, g in enumerate(wg):
            for j, s in enumerate(sources):
                w.write(f'{tag}\t{g}\t{len(members[g])}\t{s}\t{est[t, k, j] * 1e4:.3f}\t{S_[t, k, j] * 1e4:.3f}\t'
                        f'{est[t, k, j] / S_[t, k, j]:.2f}\t{int(cnt.sum(0)[t, k])}\n')
with open(f'{OUT}.contrast.tsv', 'w') as w:
    w.write('sites\twgroup\tn\tlocal\tf4_local\tf4_dingo\tlocal_minus_dingo\tse\tZ\n')
    for t, tag in enumerate(('all', 'tv')):
        for k, g in enumerate(wg):
            L = LOCAL.get(g)
            if L not in si:
                continue
            d = est[t, k, si[L]] - est[t, k, si['DINGO']]
            dse = se(reps[:, t, k, si[L]] - reps[:, t, k, si['DINGO']])
            w.write(f'{tag}\t{g}\t{len(members[g])}\t{L}\t{est[t, k, si[L]] * 1e4:.3f}\t{est[t, k, si["DINGO"]] * 1e4:.3f}\t'
                    f'{d * 1e4:.3f}\t{dse * 1e4:.3f}\t{d / dse:.2f}\n')
            if t == 0:
                print(f'{g:13s} n={len(members[g]):3d}  f4 x1e4: {L} {est[t, k, si[L]] * 1e4:6.2f}  dingo {est[t, k, si["DINGO"]] * 1e4:6.2f}'
                      f'  diff {d * 1e4:6.2f} ± {dse * 1e4:.2f} (Z {d / dse:5.1f})')
# every pair of dog sources per wolf group: f4(S1) - f4(S2), jackknifed jointly (e.g. WEST - EAST for European wolves:
# extra sharing with Western dogs over East Asian dogs, two mainland lineages, without the dingo's own wolf history)
with open(f'{OUT}.pairs.tsv', 'w') as w:
    w.write('sites\twgroup\tn\ts1\ts2\tdiff\tse\tZ\n')
    for t, tag in enumerate(('all', 'tv')):
        for k, g in enumerate(wg):
            for a in sources:
                for b in sources:
                    if a == b:
                        continue
                    d = est[t, k, si[a]] - est[t, k, si[b]]
                    dse = se(reps[:, t, k, si[a]] - reps[:, t, k, si[b]])
                    w.write(f'{tag}\t{g}\t{len(members[g])}\t{a}\t{b}\t{d * 1e4:.3f}\t{dse * 1e4:.3f}\t{d / dse:.2f}\n')
print('DOGSPLIT-DONE')
