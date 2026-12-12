"""Shared population definitions and block-f2 builder for the joint SNP + CNV + transposon admixture graph.

Every source (snp_f2.py, cnv_f2.py, te_f2.py) describes each genome by a SUB-population label and a per-site
statistic.  A common population is an EQUAL-WEIGHT mix of its sub-populations (so Finland's 94 SNP genomes do not
swamp Russia's 37 in one source while the transposon source has 8 of each): the same definition in every source.
f2 per site (unbiased):  (xa - xb)^2 - ea - eb,  x = mean over the sub-populations of the per-site statistic
(allele frequency, or mean copy number), e = sampling variance of x = sum_i e_i / k^2.  f2 is summed per genomic
block for the jackknife.  For the CNV and transposon sources, a sequencing project with genomes on both the dog and
the wild side keeps only its larger side (global_mask): study artefacts otherwise look like dog-wolf gene flow (see
te_ancestry.py), and one genome set for all pairs keeps the f-statistics additive (per-pair masking does not).
"""
import numpy as np

POPS = ['COYOTE', 'W_NAM', 'W_JAPAN', 'W_CHINA', 'W_CASIA', 'W_ME', 'W_SASIA', 'W_NEUR', 'W_SEUR',
        'DINGO', 'D_EAST', 'D_ARCTIC', 'D_WEST', 'D_SWAF']
SUB = {'COYOTE': ['COYOTE'], 'W_NAM': ['USA', 'CANADA'], 'W_JAPAN': ['JAPAN'], 'W_CHINA': ['CHINA'], 'W_CASIA': ['C_ASIA'],
       'W_ME': ['MIDDLE_EAST', 'IRAN'], 'W_SASIA': ['INDIA', 'PAKISTAN'],
       'W_NEUR': ['SCANDINAVIA', 'FINLAND', 'RUSSIA'], 'W_SEUR': ['E_EUROPE', 'IBERIA'],
       'DINGO': ['DINGO'], 'D_EAST': ['EAST'], 'D_ARCTIC': ['ARCTIC'], 'D_WEST': ['WEST'],
       'D_SWAF': ['SWASIA', 'AFRICA']}
NICE = {'COYOTE': 'Coyote', 'W_NAM': 'Wolf N America', 'W_JAPAN': 'Wolf Japan (extinct)', 'W_CHINA': 'Wolf China', 'W_CASIA': 'Wolf C Asia',
        'W_ME': 'Wolf Middle East', 'W_SASIA': 'Wolf S Asia', 'W_NEUR': 'Wolf N Europe/Russia',
        'W_SEUR': 'Wolf E Europe/Iberia', 'DINGO': 'Dingo', 'D_EAST': 'Dog E Asian village',
        'D_ARCTIC': 'Dog Arctic', 'D_WEST': 'Dog Western breeds', 'D_SWAF': 'Dog SW Asian+African village'}
# village-dog countries -> dog sub-populations (same poles as the SNP work, poles_1207d.tsv)
VPOLE = {'China': 'EAST', 'Mongolia': 'EAST', 'Cambodia': 'EAST', 'Myanmar': 'EAST', 'Thailand': 'EAST',
         'Iran': 'SWASIA', 'Azerbaijan': 'SWASIA', 'Afghanistan': 'SWASIA', 'Kenya': 'AFRICA', 'Liberia': 'AFRICA',
         'Alaska': 'ARCTIC'}
ARCTIC_BREEDS = {'ALASKAN_MALAMUTE', 'GREENLAND'}


def village_sub(group):
    c = group.replace('VILLAGE:', '').replace('VILLAGE_', '')
    return VPOLE.get(c)


def global_mask(members, PJ, log=print):
    """one consistent genome set (keeps every f-statistic additive): a sequencing project with genomes on both the
    dog side (D_*, DINGO) and the wild side (W_*, COYOTE) keeps only its larger side (ties: dogs).  Projects shared
    within one side are kept (e.g. one village-dog study across regions)."""
    keep = np.ones(PJ.shape[0], bool)
    s2p = {s: p for p in POPS for s in SUB[p]}
    dog = np.zeros(PJ.shape[0], bool); wild = np.zeros(PJ.shape[0], bool)
    for s, m in members.items():
        p = s2p[s]
        (dog if p.startswith('D_') or p == 'DINGO' else wild)[m] = True
    for q in range(PJ.shape[1]):
        nd, nw = (PJ[:, q] & dog).sum(), (PJ[:, q] & wild).sum()
        if nd and nw:
            drop = PJ[:, q] & (wild if nd >= nw else dog)
            keep &= ~drop
    log(f'shared dog/wild projects: {int((~keep & (dog | wild)).sum())} genomes dropped')
    return {s: m & keep for s, m in members.items()}


def build(stat, members, bi, nb, PJ=None, log=print, min_n=2):
    """stat(mask) -> (x, e, n): per-site statistic, its sampling variance, genomes used.
    members: sub-population -> boolean genome mask (None for sources with fixed per-sub data; then stat gets the
    sub name).  Returns F2b, Wb (blocks x K x K) and a table of genomes used per population."""
    K = len(POPS)
    F2b = np.zeros((nb, K, K)); Wb = np.zeros((nb, K, K))
    used = {}

    def popstat(p, mask=None):
        xs, es, ns = [], [], []
        for s in SUB[p]:
            if members is None:
                r = stat(s)
            else:
                if s not in members:
                    continue
                m = members[s] if mask is None else members[s] & mask
                if m.sum() < min_n:
                    continue
                r = stat(m)
            if r is None:
                continue
            xs.append(r[0]); es.append(r[1]); ns.append(r[2])
        if not xs:
            return None
        k = len(xs)
        return sum(xs) / k, sum(es) / k ** 2, ns

    if members is not None and PJ is not None:
        members = global_mask(members, PJ, log)
    base = {p: popstat(p) for p in POPS}
    missing = [p for p in POPS if base[p] is None]
    if missing:
        log('no data (left out of this source):', missing)
    P = [p for p in POPS if base[p] is not None]
    K = len(P)
    F2b = np.zeros((nb, K, K)); Wb = np.zeros((nb, K, K))
    for p in P:
        used[p] = base[p][2]
    allfin = np.logical_and.reduce([np.isfinite(base[p][0]) & np.isfinite(base[p][1]) for p in P])
    log(f'{int(allfin.sum())} of {len(allfin)} sites measured in every population (only these are used)')
    for p in P:
        base[p] = (np.where(allfin, base[p][0], np.nan), base[p][1], base[p][2])
    for i in range(K):
        for j in range(i + 1, K):
            xa, ea, _ = base[P[i]]; xb, eb, _ = base[P[j]]
            f = (xa - xb) ** 2 - ea - eb
            m = np.isfinite(f)
            F2b[:, i, j] = F2b[:, j, i] = np.bincount(bi[m], f[m], minlength=nb)
            Wb[:, i, j] = Wb[:, j, i] = np.bincount(bi[m], minlength=nb)
    log('f2 blocks done')
    return F2b, Wb, used


def save(path, F2b, Wb, used, source, nsites):
    P = [p for p in POPS if p in used]
    np.savez_compressed(path, F2b=F2b, Wb=Wb, pops=np.array(P), source=source, nsites=nsites,
                        used=np.array([f'{p}:' + ','.join(map(str, used[p])) for p in P]))
