#!/usr/bin/env python3
"""One admixture graph fitted jointly to SNP, copy-number and transposon f-statistics.

    joint_graph.py OUT_PREFIX F2_A.npz [F2_B.npz ...] [--max-mig 4] [--objective balanced|chi2]

Model (qpGraph / TreeMix algebra): every leaf's allele frequency (or mean copy number) is a weighted sum of
independent drift increments on the graph's edges; f2(A,B) = sum_e L_e (c_A(e) - c_B(e))^2 with c from the admixture
weights.  All sources share ONE topology and ONE set of admixture weights; each source has its own branch lengths
(the three marker types drift on different scales, and insertions/CNVs also arise on branches), fitted by
non-negative least squares.  Fitted statistics per source: f3(Coyote; X, Y) for all X <= Y (78 for 13 populations),
covariance from the delete-one-block jackknife, score = GLS residual r' Q^-1 r (chi-square like).

Search: start tree = neighbour joining on the source-averaged, scale-normalised f2, rooted on the coyote; NNI
hill-climbing on the joint objective; then greedy addition of admixture edges (every source edge x target edge, all
weights re-optimised), keeping the best each round, up to --max-mig.
Objective 'balanced' (default) = sum over sources of score / that source's score on the best tree, so each marker
type gets an equal vote (systematic error, not sampling error, dominates here); 'chi2' = plain sum of scores.
Writes OUT.models.tsv (score per source per step), OUT.residuals.tsv (worst f4 per source), OUT.graph.txt, OUT.png
"""
import itertools, sys, warnings
import numpy as np
warnings.filterwarnings('ignore', message='.*encountered in matmul')   # spurious Accelerate BLAS warnings (macOS)
from scipy.optimize import nnls, minimize, lsq_linear

args = sys.argv[1:]
opt = lambda k, d: args[args.index(k) + 1] if k in args else d
OUT = args[0]
files = [a for a in args[1:] if a.endswith('.npz')]
MAXM = int(opt('--max-mig', '4')); OBJ = opt('--objective', 'balanced')
log = lambda *x: print(*x, file=sys.stderr, flush=True)
sys.path.insert(0, __import__('os').path.dirname(__file__))
import jg_common as J

# ---------------------------------------------------------------- data: f3 basis + jackknife covariance per source
SRC = []
for f in files:
    z = np.load(f)
    zp = list(z['pops'])
    assert zp[0] == 'COYOTE' and set(zp) <= set(J.POPS), f
    idx = [J.POPS.index(p) for p in zp]               # a source may lack some populations (e.g. no CNV for Japan)
    F2b, Wb = z['F2b'], z['Wb']
    T, W = F2b.sum(0), Wb.sum(0)
    with np.errstate(invalid='ignore', divide='ignore'):
        f2 = T / W
        loo = (T[None] - F2b) / (W[None] - Wb)               # delete-one-block f2
    np.fill_diagonal(f2, 0)
    for b in range(len(loo)):
        np.fill_diagonal(loo[b], 0)
    K = len(zp); O = 0
    pairs = [(i, j) for i in range(1, K) for j in range(i, K)]

    def f3(M):
        return np.array([(M[..., O, i] + M[..., O, j] - M[..., i, j]) / 2 for i, j in pairs]).T
    y = f3(f2); Y = f3(loo)
    nb = len(Y)
    Q = (nb - 1) * np.cov(Y.T, bias=True)          # jackknife: (g-1)/g * sum (x - mean)^2
    Q += 1e-3 * np.mean(np.diag(Q)) * np.eye(len(y))
    Lc = np.linalg.cholesky(np.linalg.inv(Q))
    SRC.append(dict(name=str(z['source']), f2=f2, f2loo=loo, y=y, Wh=Lc.T, nsites=int(z['nsites']), nb=nb,
                    idx=np.array(idx), pairs=pairs, pops=zp))
    log(f'{f}: {z["source"]}, {int(z["nsites"])} markers, {nb} blocks, {len(zp)} populations')
LEAVES = [p for p in J.POPS if any(p in s['pops'] for s in SRC)]
K = len(LEAVES)
for s in SRC:
    s['idx'] = np.array([LEAVES.index(p) for p in s['pops']])


# ---------------------------------------------------------------- graph
class Graph:
    """nodes: leaves keep their names; internal nodes 'n<k>'. par[x] = list of (parent, wslot) where wslot is None
    (tree edge), (k, 0) -> weight w_k, (k, 1) -> 1 - w_k."""

    def __init__(self, par, nw):
        self.par = par; self.nw = nw

    def copy(self):
        return Graph({k: list(v) for k, v in self.par.items()}, self.nw)

    def nodes(self):
        s = set(self.par)
        for v in self.par.values():
            s.update(p for p, _ in v)
        return s

    def kids(self):
        k = {n: [] for n in self.nodes()}
        for c, ps in self.par.items():
            for p, ws in ps:
                k[p].append((c, ws))
        return k

    def edges(self):
        return [(p, c, ws) for c, ps in self.par.items() for p, ws in ps]

    def root(self):
        return next(n for n in self.nodes() if n not in self.par)

    def desc(self, x):
        k = self.kids(); out = set(); st = [x]
        while st:
            n = st.pop()
            if n not in out:
                out.add(n); st += [c for c, _ in k[n]]
        return out

    def newname(self):
        i = 0; ns = self.nodes()
        while f'n{i}' in ns:
            i += 1
        return f'n{i}'

    def design(self, w):
        """matrix C (leaves x edges): c_X(e)"""
        E = self.edges(); kids = self.kids()
        order = []; seen = set()

        def visit(n):                                   # post-order
            if n in seen:
                return
            seen.add(n)
            for c, _ in kids[n]:
                visit(c)
            order.append(n)
        visit(self.root())
        wv = lambda ws: 1.0 if ws is None else (w[ws[0]] if ws[1] == 0 else 1 - w[ws[0]])
        D = {}
        li = {l: i for i, l in enumerate(LEAVES)}
        for n in order:
            v = np.zeros(K)
            if n in li:
                v[li[n]] = 1
            for c, ws in kids[n]:
                v += wv(ws) * D[c]
            D[n] = v
        return np.array([wv(ws) * D[c] for p, c, ws in E]).T  # K x nE

    def add_mig(self, src_child, tgt_child):
        """admixture edge from the edge above src_child into the edge above tgt_child (both tree edges)"""
        g = self.copy(); k = g.nw; g.nw += 1
        (ps, _), = g.par[src_child]; (pt, _), = g.par[tgt_child]
        x = g.newname(); g.par[x] = [(ps, None)]; g.par[src_child] = [(x, None)]
        m = g.newname(); g.par[m] = [(pt, (k, 1)), (x, (k, 0))]; g.par[tgt_child] = [(m, None)]
        return g

    def tree_edges(self):
        """children whose single incoming edge is a tree edge (candidate source/target edges)"""
        return [c for c, ps in self.par.items() if len(ps) == 1 and ps[0][1] is None]


def design_f3(C, s):
    Cs = C[s['idx']]
    d = Cs - Cs[0][None]                                 # relative to the coyote (first population)
    return np.array([d[i] * d[j] for i, j in s['pairs']])   # n_stats x nE


def fit_source(A, s):
    """NNLS on the whitened system; identical / empty columns (e.g. the two root edges) are merged first"""
    nz = np.abs(A).sum(0) > 1e-12
    key = np.round(A[:, nz] / np.maximum(np.abs(A[:, nz]).max(0), 1e-300), 10)
    _, first, inv = np.unique(key.T, axis=0, return_index=True, return_inverse=True)
    cols = np.where(nz)[0][first]
    Aw = s['Wh'] @ A[:, cols]; yw = s['Wh'] @ s['y']
    try:
        Lu, r = nnls(Aw, yw, maxiter=100 * len(cols))
        r = r * r
    except RuntimeError:
        res = lsq_linear(Aw, yw, bounds=(0, np.inf), method='bvls')
        Lu, r = res.x, 2 * res.cost
    L = np.zeros(A.shape[1]); L[cols] = Lu
    return r, L


def scores(g, w):
    C = g.design(w)
    return [fit_source(design_f3(C, s), s)[0] for s in SRC]


BASE = None


def objective(sc):
    if OBJ == 'chi2' or BASE is None:
        return sum(sc)
    return sum(x / b for x, b in zip(sc, BASE))


def optw(g, w0, free=None):
    """optimise admixture weights (all, or only index `free`)"""
    if g.nw == 0:
        return np.zeros(0), scores(g, np.zeros(0))
    w0 = np.array(w0, float)
    idx = list(range(g.nw)) if free is None else [free]

    def f(x):
        w = w0.copy(); w[idx] = x
        return objective(scores(g, w))
    best = None
    starts = [w0[idx]] + ([np.full(len(idx), v) for v in (0.1, 0.3, 0.5)] if free is not None else [])
    for st in starts:
        r = minimize(f, st, method='L-BFGS-B', bounds=[(0.001, 0.999)] * len(idx), options=dict(maxiter=200))
        if best is None or r.fun < best.fun:
            best = r
    w = w0.copy(); w[idx] = best.x
    return w, scores(g, w)


# ---------------------------------------------------------------- start tree: NJ on normalised mean f2, coyote root
def nj(D, names):
    D = D.copy(); nodes = list(range(len(names))); par = {}; cnt = [len(names)]
    lab = {i: names[i] for i in range(len(names))}
    while len(nodes) > 2:
        n = len(nodes); sub = D[np.ix_(nodes, nodes)]
        r = sub.sum(1)
        q = (n - 2) * sub - r[:, None] - r[None]
        np.fill_diagonal(q, np.inf)
        a, b = np.unravel_index(np.argmin(q), q.shape)
        ia, ib = nodes[a], nodes[b]
        u = cnt[0]; cnt[0] += 1; lab[u] = None
        newrow = np.zeros(len(D) + 1)
        for k in nodes:
            newrow[k] = (D[ia, k] + D[ib, k] - D[ia, ib]) / 2
        D = np.pad(D, ((0, 1), (0, 1))); D[u, :] = newrow; D[:, u] = newrow; D[u, u] = 0
        par[ia] = u; par[ib] = u
        nodes = [k for k in nodes if k not in (ia, ib)] + [u]
    par[nodes[0]] = nodes[1]                            # last two joined; root later
    return par, lab


def full(s):
    M = np.full((K, K), np.nan); M[np.ix_(s['idx'], s['idx'])] = s['f2']
    return M / np.nanmean(s['f2'][np.triu_indices(len(s['idx']), 1)])
Dm = np.nanmean([full(s) for s in SRC], 0)
npar, lab = nj(Dm, LEAVES)
# undirected adjacency, then orient from the coyote
adj = {}
for c, p in npar.items():
    adj.setdefault(c, set()).add(p); adj.setdefault(p, set()).add(c)
coy = 0; (cp,) = adj[coy]
par = {}
names = {k: (lab[k] if lab.get(k) else f'n{k}') for k in adj}
par['COYOTE'] = [('R', None)]; par[names[cp]] = [('R', None)]


def orient(n, frm):
    for m in adj[n]:
        if m != frm:
            par[names[m]] = [(names[n], None)]; orient(m, n)
orient(cp, coy)
G = Graph(par, 0)


def nni_moves(g):
    """all nearest-neighbour interchanges on internal tree edges (tree only)"""
    out = []; kids = g.kids()
    for c, ps in g.par.items():
        p = ps[0][0]
        if p == 'R' or c in LEAVES:
            continue
        sib = [x for x, _ in kids[p] if x != c]
        ck = [x for x, _ in kids[c]]
        if len(sib) != 1 or len(ck) != 2:
            continue
        for x in ck:
            h = g.copy(); h.par[x] = [(p, None)]; h.par[sib[0]] = [(c, None)]
            out.append(h)
    return out


def tree_str(g, n=None):
    kids = g.kids(); n = n or g.root()
    if not kids[n]:
        return n
    return '(' + ','.join(tree_str(g, c) for c, _ in kids[n]) + ')'


sc = scores(G, np.zeros(0)); cur = objective(sc)
log('NJ start', tree_str(G), [round(x, 1) for x in sc])
while True:
    best = None
    for h in nni_moves(G):
        s2 = scores(h, np.zeros(0)); o = objective(s2)
        if o < cur - 1e-9 and (best is None or o < best[0]):
            best = (o, h, s2)
    if not best:
        break
    cur, G, sc = best
    log('NNI ->', [round(x, 1) for x in sc])
BASE = list(sc)
log('best tree', tree_str(G), 'scores', [round(x, 1) for x in sc])


# ---------------------------------------------------------------- residuals: worst f4 per source
def fitted_f2(g, w, s):
    C = g.design(w)
    _, L = fit_source(design_f3(C, s), s)
    C = C[s['idx']]
    d = C[:, None, :] - C[None, :, :]
    return (d * d * L).sum(-1)


def worst_f4(g, w, s, top=5):
    E = fitted_f2(g, w, s); F, Fl = s['f2'], s['f2loo']; nb = s['nb']
    out = []
    P = s['pops']
    for a, b, c, d in itertools.combinations(range(len(P)), 4):
        for (p, q, r, t) in ((a, b, c, d), (a, c, b, d), (a, d, b, c)):
            f4 = lambda M: (M[..., p, r] + M[..., q, t] - M[..., p, t] - M[..., q, r]) / 2
            o = f4(F); e = f4(E); jl = f4(Fl)
            se = np.sqrt((nb - 1) / nb * np.sum((jl - jl.mean()) ** 2))
            out.append(((o - e) / se, P[p], P[q], P[r], P[t], o, e))
    out.sort(key=lambda x: -abs(x[0]))
    return out[:top], sum(abs(x[0]) > 3 for x in out), len(out)


# ---------------------------------------------------------------- greedy admixture edges
models = [(0, G, np.zeros(0), sc)]
w = np.zeros(0)
for m in range(1, MAXM + 1):
    cand = []
    te = G.tree_edges()
    for s_, t_ in itertools.permutations(te, 2):
        if s_ in G.desc(t_) or t_ in G.desc(s_):   # cycle, or an edge within one lineage
            continue
        h = G.add_mig(s_, t_)
        w1, s1 = optw(h, np.append(w, 0.2), free=m - 1)
        cand.append((objective(s1), s_, t_, h, w1))
    cand.sort(key=lambda x: x[0])
    best = None
    for o, s_, t_, h, w1 in cand[:8]:                   # re-optimise all weights for the top candidates
        w2, s2 = optw(h, w1)
        if best is None or objective(s2) < best[0]:
            best = (objective(s2), s_, t_, h, w2, s2)
    o, s_, t_, G, w, sc = best
    models.append((m, G, w, sc))
    log(f'm={m}: +edge {s_} -> {t_}; weights {np.round(w, 3)}; scores {[round(x, 1) for x in sc]}')


# ---------------------------------------------------------------- report
def clade(g, n):
    return sorted(x for x in g.desc(n) if x in LEAVES)


def describe(g, w):
    lines = []
    for c, ps in g.par.items():
        if len(ps) == 2:
            (pt, wt), (x, ws) = ps
            k = ws[0]
            (sp_child,) = [cc for cc, pp in g.par.items() if pp[0][0] == x and len(pp) == 1]
            lines.append(f'{w[k]:.3f} from [{",".join(clade(g, sp_child))}] into [{",".join(clade(g, c))}]')
    return lines


with open(f'{OUT}.models.tsv', 'w') as h:
    h.write('m\t' + '\t'.join(f'score_{s["name"]}' for s in SRC) + '\tobjective\tedges\n')
    for m, g, ww, s_ in models:
        h.write(f'{m}\t' + '\t'.join(f'{x:.1f}' for x in s_) + f'\t{objective(s_):.3f}\t' + ' | '.join(describe(g, ww)) + '\n')
with open(f'{OUT}.graph.txt', 'w') as h:
    for m, g, ww, s_ in models:
        h.write(f'## m={m}  tree={tree_str(g)}\n')
        for l in describe(g, ww):
            h.write('  ' + l + '\n')
        for s in SRC:
            top, n3, nall = worst_f4(g, ww, s)
            h.write(f'  {s["name"]}: |Z|>3 in {n3}/{nall} f4; worst ')
            h.write('; '.join(f'f4({a},{b};{c},{d}) Z={z:.1f}' for z, a, b, c, d, o, e in top[:3]) + '\n')
with open(f'{OUT}.residuals.tsv', 'w') as h:
    h.write('m\tsource\tZ\tA\tB\tC\tD\tobserved\tfitted\n')
    for m, g, ww, s_ in models:
        for s in SRC:
            top, n3, nall = worst_f4(g, ww, s, top=20)
            for z, a, b, c, d, o, e in top:
                h.write(f'{m}\t{s["name"]}\t{z:.2f}\t{a}\t{b}\t{c}\t{d}\t{o:.6f}\t{e:.6f}\n')
print(open(f'{OUT}.graph.txt').read())
import pickle
pickle.dump([(m, g.par, g.nw, ww, s_) for m, g, ww, s_ in models], open(f'{OUT}.models.pkl', 'wb'))
