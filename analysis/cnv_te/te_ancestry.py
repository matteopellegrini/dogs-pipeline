#!/usr/bin/env python3
"""Ancestry from shared transposon insertions (step 2b follow-up): a population tree and f4 tests built only from
non-reference SINEC + L1 insertions (te_merge.py), as a marker type independent of the SNP work (analysis/wolf_admix).

  te_ancestry.py STEP2_TE_DIR OUT_DIR [--boot 200]

Why insertions: a SINE/LINE insertion is (almost) never lost precisely and never arises twice at the same base, so
sharing one is identity by descent with no recurrent mutation.  Two caveats are handled explicitly:
  1. Detection sensitivity differs by study (insert size, read length): genomes carry 70-100% of the insertions that
     are near-fixed in every canid.  Each genome's sensitivity s_i is measured on those sites and population carrier
     frequencies are divided by it (c = carriers / sum_i s_i over genomes with a call).  Every f4 is also reported
     without this correction, and per class (SINEC, L1): a result that depends on the correction is flagged.
  2. Reference bias: insertions present in the canFam4 reference dog (a Boxer) are invisible.  This removes sites
     that Western dogs share, so absolute West-vs-other dog statistics are biased; differences BETWEEN wolf groups
     in the same test (the comparisons the SNP work relies on) are not.
Genotypes are dominant (carrier / non-carrier); allele frequency p = 1 - sqrt(1 - c) (Hardy-Weinberg).  Sites: SINEC
+ L1, >= 2 carriers among the genomes kept, <= 20% missing.  Japanese museum wolves are left out of the tree (aDNA
noise: 65k "insertions" each) but kept as a test population (private noise cancels in f4).
  3. Shared studies: one project often sequenced several of the populations compared (PRJNA648123 alone holds all
     village groups plus some wolves, wolfdogs and coyotes).  Study artefacts shared within a project mimic shared
     ancestry, so every f4 and every f2 distance uses each project for only one of its populations (see masks()).
     Z without this step is reported (Z_no_deoverlap) to show how much it mattered.
Writes OUT/te_f2.tsv, te_tree.nwk, te_tree.png, te_f4.tsv, te_pops.tsv, te_sensitivity.tsv.
"""
import argparse, collections, os, sys
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('indir'); ap.add_argument('out')
ap.add_argument('--boot', type=int, default=200)
ap.add_argument('--block', type=float, default=5e6)
ap.add_argument('--exclude', help='file with biosample IDs (first column) to leave out, e.g. noisy wild genomes')
ap.add_argument('--projects', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'biosample_projects.csv'))
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
log = lambda *x: print(*x, file=sys.stderr, flush=True)

# ---- data -----------------------------------------------------------------------------------------------------------
z = np.load(f'{a.indir}/te_genotypes.npz')
ids = z['ids']
S = pd.read_csv(f'{a.indir}/te_sites.tsv.gz', sep='\t',
                usecols=['site', 'chrom', 'te', 'bp', 'f_dog', 'f_village', 'f_dingo', 'f_wolf'])
assert (S.site.values == z['site']).all()
B = pd.read_csv(f'{a.indir}/te_burden.tsv', sep='\t').set_index('biosample').loc[ids]
cls = S.te.isin(['SINEC', 'L1']).values
gt = z['gt'][cls]; S = S[cls].reset_index(drop=True)
log(f'{len(S)} SINEC/L1 sites x {len(ids)} genomes')

# sensitivity on insertions near-fixed in dogs, village dogs, dingoes and wolves
fx = (S[['f_dog', 'f_village', 'f_dingo', 'f_wolf']] >= 0.8).all(1).values
car = (gt[fx] == 1).sum(0); obs = (gt[fx] >= 0).sum(0)
B['sens'] = np.where(obs >= 20, car / np.maximum(obs, 1), np.nan)
B['n_fixed_obs'] = obs
log(f'{fx.sum()} near-fixed sites for sensitivity; median s by kind:',
    B.groupby('kind').sens.median().round(3).to_dict())

# ---- populations ----------------------------------------------------------------------------------------------------
VREG = {'Ukraine': 'EUROPE', 'Bulgaria': 'EUROPE', 'Greece': 'EUROPE',
        'Azerbaijan': 'SW_C_ASIA', 'Iran': 'SW_C_ASIA', 'Uzbekistan': 'SW_C_ASIA', 'Tajikistan': 'SW_C_ASIA',
        'Afghanistan': 'SW_C_ASIA', 'Nepal': 'S_ASIA', 'SriLanka': 'S_ASIA',
        'China': 'E_ASIA', 'Mongolia': 'E_ASIA', 'Cambodia': 'SE_ASIA', 'Thailand': 'SE_ASIA', 'Myanmar': 'SE_ASIA',
        'Philippines': 'SE_ASIA', 'Kenya': 'AFRICA', 'Congo': 'AFRICA', 'Liberia': 'AFRICA',
        'Mexico': 'AMERICAS', 'Nicaragua': 'AMERICAS', 'Belize': 'AMERICAS', 'CostaRica': 'AMERICAS',
        'Cuba': 'AMERICAS', 'TurksandCaicosIslands': 'AMERICAS', 'Alaska': 'ARCTIC',
        'Fiji': 'PACIFIC', 'FrenchPolynesia': 'PACIFIC'}

def pop_of(kind, group):
    if kind == 'village':
        c = group.replace('VILLAGE:', '').replace('VILLAGE_', '')
        return f'V_{VREG[c]}' if c in VREG else None
    if kind == 'wolf':
        if group in ('UNKNOWN', 'GREENLAND', 'HIMALAYAN', 'MEXICAN'):
            return None
        return 'W_MIDDLE_EAST' if group == 'IRAN' else f'W_{group}'
    if kind == 'jp_wolf':
        return 'W_JAPAN'
    if kind == 'dog' and group == 'NEW_GUINEA_SINGING_DOG':
        return 'NGSD'
    return group

B['pop'] = [pop_of(k, g) for k, g in zip(B.kind, B.group)]
keep = B['pop'].notna() & B.sens.notna() & (B.sens >= 0.5)
if a.exclude:
    ex = set(pd.read_csv(a.exclude, sep='\t', comment='#').iloc[:, 0])
    log(f'excluding {len(ex & set(B.index))} genomes listed in {a.exclude}')
    keep &= ~B.index.isin(ex)
B.loc[~keep, 'pop'] = None
pops = sorted(B['pop'].dropna().unique())
kind_of = B.dropna(subset=['pop']).groupby('pop').kind.first().to_dict()
log(f'{keep.sum()} genomes in {len(pops)} populations')

POOL = {
    'WEST': ['LABRADOR_RETRIEVER', 'GOLDEN_RETRIEVER', 'BEAGLE', 'STANDARD_POODLE', 'ENGLISH_BULLDOG'],
    'EAST': ['SHAR_PEI', 'CHOW_CHOW', 'SHIBA_INU', 'V_E_ASIA', 'V_SE_ASIA'],
    'EAST_BREEDS': ['SHAR_PEI', 'CHOW_CHOW', 'SHIBA_INU'],
    'ARCTIC': ['ALASKAN_MALAMUTE', 'GREENLAND', 'SIBERIAN_HUSKY', 'SAMOYED'],
    'DOG_ALL': [p for p in pops if kind_of.get(p) in ('dog', 'village') and p != 'NGSD'],
    'WOLF_EURASIA': [p for p in pops if kind_of.get(p) == 'wolf' and p not in
                     ('W_JAPAN', 'W_CANADA', 'W_USA', 'W_EASTERN_WOLF', 'W_ITALY', 'W_SICILY')],
}
ALLP = pops + list(POOL)
M = np.zeros((len(ids), len(ALLP)), np.float32)
for j, p in enumerate(ALLP):
    mem = POOL.get(p, [p])
    M[:, j] = B['pop'].isin(mem).values

# ---- site filter + genotype matrices --------------------------------------------------------------------------------
kept_g = keep.values
g = gt[:, kept_g]
ncar = (g == 1).sum(1); nobs = (g >= 0).sum(1)
ok = (ncar >= 2) & (nobs >= 0.8 * kept_g.sum())
g = gt[ok]; S = S[ok].reset_index(drop=True)
log(f'{ok.sum()} sites with >= 2 carriers and <= 20% missing')
del gt
C1 = (g == 1).astype(np.float32)
O1 = (g >= 0).astype(np.float32)
del g
sens = np.nan_to_num(B.sens.values).astype(np.float32)
Mk = (M * kept_g[:, None]) > 0                     # genome x pop membership
pidx = {p: j for j, p in enumerate(ALLP)}

# sequencing projects: a study that sequenced genomes for several populations can share library/pipeline artefacts
# (false insertions, or missed ones) between them, which looks exactly like shared ancestry.  In every statistic, a
# project that has genomes in more than one of the populations involved keeps them only in the population where it
# has the most genomes (ties: the first population listed); its genomes are dropped from the others.
UMBRELLA = {'PRJNA448733'}
pj = pd.read_csv(a.projects).drop_duplicates('biosample').set_index('biosample').bioprojects
PROJ = [frozenset(x for x in str(pj.get(b, 'UNKNOWN')).split(';') if x not in UMBRELLA) or frozenset(['UNKNOWN'])
        for b in ids]
B['projects'] = [';'.join(sorted(p)) for p in PROJ]
allproj = sorted(set().union(*PROJ))
PJ = np.zeros((len(ids), len(allproj)), bool)
for i, ps in enumerate(PROJ):
    for p in ps: PJ[i, allproj.index(p)] = True

def masks(names):
    """membership vectors for populations `names` after removing shared genomes and shared projects"""
    ms = [Mk[:, pidx[n]].copy() for n in names]
    for k in range(1, len(ms)):                    # a genome in two listed pops stays in the first
        for j in range(k): ms[k] &= ~ms[j]
    cnt = np.array([PJ[m].sum(0) for m in ms])     # pops x projects
    for q in np.where((cnt > 0).sum(0) > 1)[0]:
        own = int(np.argmax(cnt[:, q]))
        for k in range(len(ms)):
            if k != own: ms[k] &= ~PJ[:, q]
    return ms

def popfreq(m, correct=True):
    w = m.astype(np.float32)
    car = C1 @ w; obs = O1 @ w
    den = O1 @ (w * sens) if correct else obs
    with np.errstate(invalid='ignore', divide='ignore'):
        c = np.clip(car / den, 0, 1)
    c[obs < 2] = np.nan
    return 1 - np.sqrt(1 - c), obs                 # carrier -> allele frequency

blk = (S.chrom.str.replace('chr', '').astype(int).values * 1000 + (S.bp.values // a.block).astype(int))
ub, bi = np.unique(blk, return_inverse=True)
nb = len(ub)
isS = (S.te == 'SINEC').values
B[['kind', 'group', 'pop', 'depth', 'sens', 'n_fixed_obs', 'projects']].to_csv(f'{a.out}/te_sensitivity.tsv', sep='\t')
pd.DataFrame({'pop': ALLP, 'kind': [kind_of.get(p, 'pool') for p in ALLP],
              'genomes': Mk.sum(0),
              'projects': [len(set().union(*[PROJ[i] for i in np.where(Mk[:, j])[0]])) for j in range(len(ALLP))],
              'median_sens': [np.median(sens[Mk[:, j]]) for j in range(len(ALLP))]}
             ).to_csv(f'{a.out}/te_pops.tsv', sep='\t', index=False)

# ---- f4 with block jackknife ----------------------------------------------------------------------------------------
def jack(num_site, den_site=None, mask=None):
    """block jackknife (delete-one-block) of sum(num)/sum(den); den = 1 per site if None"""
    m = np.isfinite(num_site) if mask is None else mask & np.isfinite(num_site)
    if den_site is not None: m &= np.isfinite(den_site)
    num = np.bincount(bi[m], num_site[m], minlength=nb)
    den = np.bincount(bi[m], (np.ones(m.sum()) if den_site is None else den_site[m]), minlength=nb)
    use = np.bincount(bi[m], minlength=nb) > 0
    num, den = num[use], den[use]
    T, D = num.sum(), den.sum(); g_ = len(num)
    loo = (T - num) / (D - den)
    var = (g_ - 1) / g_ * np.sum((loo - loo.mean()) ** 2)
    return T / D, np.sqrt(var), int(m.sum())

ROWS = []
def f4test(lab, A, Bp, Cp, Dp, exp):
    if not all(p in pidx for p in (A, Bp, Cp, Dp)):
        log('skip', lab); return
    ms = masks([A, Bp, Cp, Dp])
    n = [int(m.sum()) for m in ms]
    full = [int(Mk[:, pidx[p]].sum()) for p in (A, Bp, Cp, Dp)]
    r = dict(test=lab, A=A, B=Bp, C=Cp, D=Dp, expect=exp, n_used='/'.join(map(str, n)), n_all='/'.join(map(str, full)))
    if min(n) < 2:
        ROWS.append({**r, 'note': 'too few genomes after project de-overlap'}); return
    F = [popfreq(m)[0] for m in ms]
    F0 = [popfreq(m, False)[0] for m in ms]
    x = (F[0] - F[1]) * (F[2] - F[3]); x0 = (F0[0] - F0[1]) * (F0[2] - F0[3])
    e, se, ns = jack(x); e0, se0, _ = jack(x0)
    eS, seS, _ = jack(x, mask=isS); eL, seL, _ = jack(x, mask=~isS)
    # same test WITHOUT project de-overlap, to show how much shared-study artefacts mattered
    Fn = [popfreq(Mk[:, pidx[p]])[0] for p in (A, Bp, Cp, Dp)]
    en, sen, _ = jack((Fn[0] - Fn[1]) * (Fn[2] - Fn[3]))
    ROWS.append({**r, 'f4': e, 'se': se, 'Z': e / se, 'sites': ns, 'Z_uncorrected': e0 / se0, 'Z_SINEC': eS / seS,
                 'Z_L1': eL / seL, 'Z_no_deoverlap': en / sen})

T0 = [
    ('neg: two Western breeds vs wolf', 'LABRADOR_RETRIEVER', 'GOLDEN_RETRIEVER', 'WOLF_EURASIA', 'COYOTE', '0'),
    ('neg: two Western breeds vs dingo', 'BEAGLE', 'STANDARD_POODLE', 'DINGO', 'COYOTE', '0'),
    ('neg: Labrador vs Golden, Finland vs Russia wolf', 'LABRADOR_RETRIEVER', 'GOLDEN_RETRIEVER', 'W_FINLAND', 'W_RUSSIA', '0'),
    ('neg: two Arctic breeds vs wolf', 'ALASKAN_MALAMUTE', 'SAMOYED', 'WOLF_EURASIA', 'COYOTE', '~0'),
    ('pos: Czech wolfdog wolf ancestry', 'GERMAN_SHEPHERD', 'CZECHOSLOVAKIAN_WOLFDOG', 'W_E_EUROPE', 'COYOTE', '<0 (wolfdog shares with wolf)'),
    ('pos: Saarloos wolfdog wolf ancestry', 'GERMAN_SHEPHERD', 'SAARLOOS_WOLFDOG', 'W_E_EUROPE', 'COYOTE', '<0'),
    ('pos: Eastern wolf coyote ancestry', 'DOG_ALL', 'COYOTE', 'W_CANADA', 'W_EASTERN_WOLF', '>0 (Eastern wolf shares with coyote)'),
    ('pos: US vs Canadian wolf coyote ancestry', 'DOG_ALL', 'COYOTE', 'W_CANADA', 'W_USA', '>=0'),
    ('dingo is East Eurasian', 'WEST', 'EAST', 'DINGO', 'COYOTE', '<0 (dingo with East)'),
    ('NGSD with dingo', 'EAST', 'DINGO', 'NGSD', 'COYOTE', '<0'),
]
WOLVES = [p for p in pops if kind_of.get(p) in ('wolf', 'jp_wolf')]
for W in WOLVES:
    T0.append((f'West vs East dogs | {W}', 'EAST', 'WEST', W, 'COYOTE', 'profile: <0 = W shares extra with West'))
for X in ['WEST', 'SALUKI', 'BASENJI', 'V_SW_C_ASIA', 'V_AFRICA', 'V_EUROPE', 'V_S_ASIA', 'TIBETAN_MASTIFF', 'ARCTIC']:
    T0.append((f'Middle East wolf -> {X} (vs East breeds)', 'EAST_BREEDS', X, 'W_MIDDLE_EAST', 'WOLF_EURASIA',
               '<0 if X shares extra with Middle East wolves'))
for W in WOLVES:
    T0.append((f'Arctic vs East dogs | {W}', 'EAST', 'ARCTIC', W, 'COYOTE', 'profile: <0 = W shares extra with Arctic'))
for W in WOLVES:
    T0.append((f'American Akita vs Shiba | {W}', 'SHIBA_INU', 'AMERICAN_AKITA', W, 'COYOTE', 'profile: <0 = W shares extra with American Akita'))
for t in T0:
    f4test(*t)
F4 = pd.DataFrame(ROWS)

# f4-ratio admixture for the wolfdogs: alpha = f4(COYOTE, X; WD, GSD) / f4(COYOTE, X; W_src, GSD)
for wd in ['CZECHOSLOVAKIAN_WOLFDOG', 'SAARLOOS_WOLFDOG']:
    for src in ['W_E_EUROPE', 'W_SCANDINAVIA', 'W_FINLAND']:
        for X in ['W_CHINA', 'W_INDIA']:
            names = ['COYOTE', X, wd, 'GERMAN_SHEPHERD', src]
            F = dict(zip(names, [popfreq(m)[0] for m in masks(names)]))
            num = (F['COYOTE'] - F[X]) * (F[wd] - F['GERMAN_SHEPHERD'])
            den = (F['COYOTE'] - F[X]) * (F[src] - F['GERMAN_SHEPHERD'])
            e, se, n = jack(num, den)
            F4 = pd.concat([F4, pd.DataFrame([dict(test=f'alpha {wd} from {src} (X={X})', A='COYOTE', B=X, C=wd,
                            D='GERMAN_SHEPHERD', expect='SNP qpAdm: 0.27 +- 0.02 (Czech)', f4=e, se=se, Z=e / se,
                            sites=n)])])
F4.to_csv(f'{a.out}/te_f4.tsv', sep='\t', index=False, float_format='%.4g')
log('f4 done')

# ---- f2 tree (neighbour joining, block bootstrap) -------------------------------------------------------------------
TP = [p for p in pops if p != 'W_JAPAN' and Mk[:, pidx[p]].sum() >= 2]   # Japan: aDNA noise; <2 genomes: no frequency
K = len(TP)
base = {p: popfreq(Mk[:, pidx[p]]) for p in TP}
F2b = np.zeros((nb, K, K)); Wb = np.zeros((nb, K, K)); nfix = 0
def f2site(pa, na, pb, nb_):
    return (pa - pb) ** 2 - pa * (1 - pa) / np.maximum(2 * na - 1, 1) - pb * (1 - pb) / np.maximum(2 * nb_ - 1, 1)
for i in range(K):
    for j in range(i + 1, K):
        mi, mj = Mk[:, pidx[TP[i]]], Mk[:, pidx[TP[j]]]
        if (PJ[mi].any(0) & PJ[mj].any(0)).any():
            ma, mb = masks([TP[i], TP[j]]); nfix += 1
            (pa, na), (pb, nb_) = (popfreq(ma) if ma.sum() >= 2 else (np.full(len(S), np.nan), None)), \
                                  (popfreq(mb) if mb.sum() >= 2 else (np.full(len(S), np.nan), None))
            if na is None or nb_ is None:
                pa, na = base[TP[i]]; pb, nb_ = base[TP[j]]   # cannot separate: keep (flagged in log)
                log(f'f2 {TP[i]} / {TP[j]}: project overlap cannot be removed')
        else:
            pa, na = base[TP[i]]; pb, nb_ = base[TP[j]]
        x = f2site(pa, na, pb, nb_)
        m = np.isfinite(x)
        F2b[:, i, j] = F2b[:, j, i] = np.bincount(bi[m], x[m], minlength=nb)
        Wb[:, i, j] = Wb[:, j, i] = np.bincount(bi[m], minlength=nb)
log(f'f2 blocks done ({nfix} pairs recomputed without shared projects)')

def f2mat(w):
    num = np.tensordot(w, F2b, 1); den = np.tensordot(w, Wb, 1)
    with np.errstate(invalid='ignore'):
        d = num / den
    np.fill_diagonal(d, 0)
    return d

def nj(D, names):
    D = D.copy(); nodes = list(names); edges = {}
    while len(nodes) > 2:
        n = len(nodes); r = D.sum(1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2)); lj = D[i, j] - li
        new = (nodes[i], nodes[j])
        edges[nodes[i]] = max(li, 0); edges[nodes[j]] = max(lj, 0)
        dn = 0.5 * (D[i] + D[j] - D[i, j])
        keepi = [k for k in range(n) if k not in (i, j)]
        D2 = np.zeros((n - 1, n - 1)); D2[:-1, :-1] = D[np.ix_(keepi, keepi)]
        D2[-1, :-1] = D2[:-1, -1] = dn[keepi]
        nodes = [nodes[k] for k in keepi] + [new]; D = D2
    edges[nodes[0]] = edges[nodes[1]] = D[0, 1] / 2
    return (nodes[0], nodes[1]), edges

def leaves(t):
    return frozenset([t]) if isinstance(t, str) else leaves(t[0]) | leaves(t[1])

rlen = {}
def reroot(t, out):
    """unrooted NJ tuple tree -> tree rooted on leaf `out`; branch lengths in rlen (keyed by node)"""
    adj = collections.defaultdict(list); elen = {}
    def walk(x):
        if isinstance(x, tuple):
            for c in x:
                adj[x].append(c); adj[c].append(x)
                elen[(x, c)] = elen[(c, x)] = el[c]
                walk(c)
    walk(t)
    def build(n, parent):
        L = elen[(n, parent)]
        ch = [c for c in adj[n] if c != parent]
        if not ch:
            rlen[n] = L; return n
        kids = [build(c, n) for c in ch]
        if len(kids) == 1:                       # old NJ top node: collapse
            rlen[kids[0]] += L; return kids[0]
        node = tuple(kids); rlen[node] = L; return node
    rest = build(adj[out][0], out)
    rlen[out] = rlen[rest]; rlen[rest] = 0.0     # whole root edge drawn on the coyote side
    return (out, rest)

def splits(t, allset):
    out = set()
    def rec(x):
        if isinstance(x, str): return frozenset([x])
        s = frozenset().union(*[rec(c) for c in x])
        if 1 < len(s) < len(allset) - 1:
            out.add(min(s, allset - s, key=lambda q: sorted(q)))
        return s
    rec(t)
    return out

D0 = f2mat(np.ones(nb))
t0, el = nj(D0, TP)
allset = frozenset(TP)
ref_splits = splits(t0, allset)
rng = np.random.default_rng(1)
cnt = collections.Counter()
for _ in range(a.boot):
    w = np.bincount(rng.integers(0, nb, nb), minlength=nb).astype(float)
    tb, _ = nj(f2mat(w), TP)
    cnt.update(splits(tb, allset) & ref_splits)
support = {s: cnt[s] / a.boot for s in ref_splits}
pd.DataFrame(D0, index=TP, columns=TP).to_csv(f'{a.out}/te_f2.tsv', sep='\t', float_format='%.5g')

# branch lengths: recompute on the rooted tree from NJ edges is fiddly; for display use NJ edge lengths of the
# node objects (edges dict keyed by node), root edge split at the coyote
rt = reroot(t0, 'COYOTE')
def bl(x):
    return rlen.get(x, 0.0)
def newick(x):
    if isinstance(x, str): return f'{x}:{bl(x):.5f}'
    s = min(leaves(x), allset - leaves(x), key=lambda q: sorted(q))
    sup = support.get(s)
    lab = f'{round(100 * sup)}' if sup is not None else ''
    return '(' + ','.join(newick(c) for c in x) + f'){lab}:{bl(x):.5f}'
with open(f'{a.out}/te_tree.nwk', 'w') as fh:
    fh.write(newick(rt) + ';\n')

# ---- plot -----------------------------------------------------------------------------------------------------------
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
COL = {'dog': '#2b6cb0', 'village': '#2f855a', 'dingo': '#b7791f', 'wolf': '#4a5568', 'wolfdog': '#9b2c2c',
       'coyote': '#805ad5'}
def kcol(p):
    k = kind_of.get(p, 'dog')
    return COL['dingo'] if p in ('DINGO', 'NGSD') else COL.get(k, '#000')
order = []
def lay(x, depth, ys):
    if isinstance(x, str):
        y = len(order); order.append(x); ys[x] = (depth + bl(x), y); return y
    cs = [lay(c, depth + bl(x), ys) for c in x]
    y = np.mean(cs); ys[x] = (depth + bl(x), y); return y
ys = {}
lay(rt, 0.0, ys)
fig, ax = plt.subplots(figsize=(9, 0.26 * len(order) + 1.5))
def draw(x, px):
    X, Y = ys[x]
    ax.plot([px, X], [Y, Y], color='#333', lw=1)
    if isinstance(x, str):
        nm = ('wolf ' + x[2:]) if x.startswith('W_') else ('village ' + x[2:]) if x.startswith('V_') else x
        ax.text(X, Y, ' ' + nm.replace('_', ' ').title().replace('Sw C', 'SW/C').replace('Se Asia', 'SE Asia').replace('Ngsd', 'New Guinea singing dog'),
                va='center', fontsize=8, color=kcol(x)); return
    ych = [ys[c][1] for c in x]
    ax.plot([X, X], [min(ych), max(ych)], color='#333', lw=1)
    s = min(leaves(x), allset - leaves(x), key=lambda q: sorted(q))
    if s in support and support[s] < 0.995:
        ax.text(X, Y + 0.15, f'{round(100 * support[s])}', fontsize=6, color='#c05621', ha='right', va='bottom')
    for c in x: draw(c, X)
draw(rt, 0.0)
ax.set_yticks([]); ax.invert_yaxis()
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.set_xlabel('insertion-frequency drift (f2, neighbour joining; rooted on coyote)')
ax.set_title(f'Shared SINEC + L1 insertions: {len(S):,} sites, {int(keep.sum())} genomes '
             f'(orange = block-bootstrap support < 100%, {a.boot} reps)', fontsize=9)
xm = max(v[0] for v in ys.values()); ax.set_xlim(0, xm * 1.45)
plt.tight_layout(); plt.savefig(f'{a.out}/te_tree.png', dpi=160)
log('DONE')
