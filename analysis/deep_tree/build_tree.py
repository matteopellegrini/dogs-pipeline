#!/usr/bin/env python3
"""Neighbour-joining tree of every breed-panel population (+ wild canids) from drift distances.

    build_tree.py PANEL_DIR OUT_PREFIX [--wild WILD.npz] [--wild-groups G1,G2,...] [--tv-only]
                  [--root GROUP] [--drop POP,POP] [--boot N]

Distance = f2 (squared allele-frequency difference minus the sampling terms), averaged over sites
measured in both populations; panel populations use phat.npy (a1 frequency, n from reference_counts),
wild groups use pseudo-haploid counts from wild_at_panel.py.  NJ, rooted on --root (default COYOTE,
else GRAY_WOLF).  --boot N resamples 5 Mb-ish blocks (500 consecutive sites) for clade support.
Writes OUT.nwk, OUT.tree.json (nested nodes with branch lengths and support), OUT.f2.npy, OUT.pops.txt.
"""
import json, sys
import numpy as np

PD, OUT = sys.argv[1:3]
args = sys.argv[3:]
opt = lambda k, d=None: args[args.index(k) + 1] if k in args else d
log = lambda *a: print(*a, file=sys.stderr, flush=True)

P = np.load(f'{PD}/phat.npy').astype(np.float64)
pops = [l.strip() for l in open(f'{PD}/breeds.txt') if l.strip()]
nmap = {}
for l in open(f'{PD}/reference_counts.tsv'):
    x = l.rstrip('\n').split('\t')
    if x[0] != 'breed':
        nmap[x[0]] = int(x[1])
nA = np.array([2 * nmap.get(p, 10) for p in pops], float)          # alleles (approx: diploid)
F = P; NN = np.repeat(nA[None, :], P.shape[0], 0)
M = np.ones_like(P, bool)
tv = None
drop = set(filter(None, (opt('--drop', '') or '').split(',')))
if opt('--wild'):
    z = np.load(opt('--wild'))
    g = list(z['groups']); want = (opt('--wild-groups') or ','.join(g)).split(',')
    A1 = z['A1'].astype(float); N = z['N'].astype(float); tv = z['tv']
    for w in want:
        j = g.index(w)
        with np.errstate(invalid='ignore', divide='ignore'):
            f = np.where(N[:, j] > 0, A1[:, j] / np.maximum(N[:, j], 1), np.nan)
        F = np.column_stack([F, f]); NN = np.column_stack([NN, N[:, j]]); M = np.column_stack([M, N[:, j] >= 2])
        pops.append(w)
    log('wild groups:', want, 'sites with data:', [int((N[:, g.index(w)] >= 2).sum()) for w in want])
keep = [i for i, p in enumerate(pops) if p not in drop]
F, NN, M = F[:, keep], NN[:, keep], M[:, keep]; pops = [pops[i] for i in keep]
rows = np.ones(F.shape[0], bool)
if '--tv-only' in args and tv is not None:
    rows &= tv
if tv is not None:                    # only sites the wild extraction reached
    rows &= (z["N"].sum(1) > 0)
F, NN, M = F[rows], NN[rows], M[rows]
F = np.where(M, F, 0.0)
K = len(pops); S = F.shape[0]
log(f'{K} populations, {S} sites')
H = np.where(M, F * (1 - F) / np.maximum(NN - 1, 1), 0.0)

def f2_from(idx):
    Fi, Mi, Hi = F[idx], M[idx].astype(float), H[idx]
    # sum over sites both measured: (fa-fb)^2 - ha - hb
    sq = (Fi ** 2 * Mi).T @ Mi + Mi.T @ (Fi ** 2 * Mi) - 2 * (Fi * Mi).T @ (Fi * Mi)
    hh = (Hi * Mi).T @ Mi + Mi.T @ (Hi * Mi)
    cnt = Mi.T @ Mi
    return (sq - hh) / np.maximum(cnt, 1)

def nj(D, names):
    D = D.copy(); nodes = [{'name': n} for n in names]
    while len(nodes) > 2:
        n = len(nodes); r = D.sum(1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = np.unravel_index(np.argmin(Q), Q.shape)
        if i > j: i, j = j, i
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2)); lj = D[i, j] - li
        new = {'children': [dict(nodes[i], length=max(li, 0)), dict(nodes[j], length=max(lj, 0))]}
        du = 0.5 * (D[i] + D[j] - D[i, j])
        keepi = [k for k in range(n) if k not in (i, j)]
        D2 = np.zeros((n - 1, n - 1)); D2[:-1, :-1] = D[np.ix_(keepi, keepi)]
        D2[-1, :-1] = D2[:-1, -1] = du[keepi]
        D = D2; nodes = [nodes[k] for k in keepi] + [new]
    a, b = nodes; L = D[0, 1]
    return {'children': [dict(a, length=L / 2), dict(b, length=L / 2)]}

def leaves(t):
    return [t['name']] if 'name' in t else [x for c in t['children'] for x in leaves(c)]

def reroot(t, out):
    # unrooted view: build adjacency, then root on the edge above leaf `out`
    adj = {}; cnt = [0]
    def walk(n, parent=None, L=0):
        cnt[0] += 1; me = n.get('name') or f'_n{cnt[0]}'
        adj.setdefault(me, [])
        if parent is not None:
            adj[me].append((parent, L)); adj[parent].append((me, L))
        for c in n.get('children', []):
            walk(c, me, c['length'])
        return me
    root = walk(t)
    # remove the degree-2 root
    if len(adj[root]) == 2:
        (a, la), (b, lb) = adj[root]
        adj[a] = [(x, l) for x, l in adj[a] if x != root] + [(b, la + lb)]
        adj[b] = [(x, l) for x, l in adj[b] if x != root] + [(a, la + lb)]
        del adj[root]
    (nb, L), = adj[out]
    def build(n, parent, L):
        kids = [build(x, n, l) for x, l in adj[n] if x != parent]
        d = {'length': L}
        if n.startswith('_n'):
            d['children'] = kids
        else:
            d['name'] = n
        return d
    return {'children': [{'name': out, 'length': L / 2}, build(nb, out, L / 2)]}

def clades(t, acc):
    if 'name' in t:
        return frozenset([t['name']])
    s = frozenset().union(*[clades(c, acc) for c in t['children']])
    acc.add(s); return s

D = f2_from(np.arange(S)); np.fill_diagonal(D, 0); D = np.maximum(D, 0)
np.save(OUT + '.f2.npy', D)
open(OUT + '.pops.txt', 'w').write('\n'.join(pops) + '\n')
tree = nj(D, pops)
root = opt('--root') or ('COYOTE' if 'COYOTE' in pops else 'GRAY_WOLF')
tree = reroot(tree, root)
B = int(opt('--boot', '0'))
if B:
    ref = set(); clades(tree, ref)
    support = {c: 0 for c in ref}
    blk = np.arange(S) // 500; nb = blk.max() + 1
    rng = np.random.default_rng(1)
    starts = np.r_[0, np.flatnonzero(np.diff(blk)) + 1, S]
    for b in range(B):
        pick = rng.integers(0, nb, nb)
        idx = np.concatenate([np.arange(starts[k], starts[k + 1]) for k in pick])
        Db = f2_from(idx); np.fill_diagonal(Db, 0); Db = np.maximum(Db, 0)
        tb = reroot(nj(Db, pops), root); s = set(); clades(tb, s)
        for c in ref:
            support[c] += c in s
        log(f'boot {b + 1}/{B}')
    def annot(t):
        if 'children' in t:
            t['support'] = support[clades(t, set())] / B
            for c in t['children']:
                annot(c)
    annot(tree)
def nwk(t):
    s = t['name'] if 'name' in t else '(' + ','.join(nwk(c) for c in t['children']) + ')' + (
        f"{int(round(100 * t['support']))}" if 'support' in t else '')
    return s + f":{t.get('length', 0):.6f}"
open(OUT + '.nwk', 'w').write(nwk(tree) + ';\n')
json.dump(tree, open(OUT + '.tree.json', 'w'))
log('wrote', OUT + '.nwk')
