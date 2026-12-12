#!/usr/bin/env python3
"""Refit and draw the consensus joint graph: the joint best tree + the two dog-internal edges (models m<=2 of
joint3) + a Middle East wolf -> SW Asian/African village dog edge (the best third edge for SNPs, near-tied overall).

    consensus_plot.py MODELS.pkl OUT_PREFIX F2_SNP.npz F2_TE.npz F2_CNV.npz
"""
import sys, pickle, os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
pk, out, *f2 = [a for a in sys.argv[1:] if not a.startswith('--m=')]
MI = int(next((a[4:] for a in sys.argv if a.startswith('--m=')), 2))
sys.argv = ['x', out] + f2 + ['--max-mig', '0']
src = open(f'{HERE}/joint_graph.py').read().replace("__import__('os').path.dirname(__file__)", repr(HERE))
exec(src[:src.index('# ---------------------------------------------------------------- greedy admixture edges')])
M = pickle.load(open(pk, 'rb'))
BASE = list(M[0][4])
_, par, nw, w, _ = M[MI]
G = Graph(par, nw)
if MI == 2 and 'W_JAPAN' not in LEAVES:          # consensus: + Middle East wolf -> SW Asian/African village dogs
    G = G.add_mig('W_ME', 'D_SWAF')
    w = np.append(w, 0.05)
w, sc = optw(G, w)
print('weights', np.round(w, 3), 'scores', [round(x, 1) for x in sc], 'tree-only', [round(x, 1) for x in BASE])
for s in SRC:
    top, n3, nall = worst_f4(G, w, s)
    print(f'{s["name"]}: |Z|>3 in {n3}/{nall} f4 (tree only: {worst_f4(Graph(M[0][1], 0), np.zeros(0), s)[1]})')

# ---- draw: cladogram of the tree part (admixture targets drawn as arrows)
T = Graph({k: [v[0]] if len(v) == 1 else [p for p in v if p[1][1] == 1] for k, v in G.par.items()}, 0)
kids = {n: [c for c, _ in T.kids()[n]] for n in T.nodes()}
def squash(n):                      # skip single-child nodes (admixture split points)
    while len(kids[n]) == 1:
        n = kids[n][0]
    return n
y = {}; x = {}; order = []
def lay(n, d):
    n = squash(n); x[n] = d
    if n in LEAVES:
        y[n] = len(order); order.append(n); return y[n]
    ys = [lay(c, d + 1) for c in kids[n]]
    y[n] = np.mean(ys); return y[n]
root = squash(T.root()); lay(root, 0)
maxd = max(x[l] for l in LEAVES)
for l in LEAVES: x[l] = maxd
fig, ax = plt.subplots(figsize=(9, 6.5))
def draw(n):
    n = squash(n)
    for c in kids[n]:
        c = squash(c)
        ax.plot([x[n], x[n]], [y[n], y[c]], c='#555', lw=1.2); ax.plot([x[n], x[c]], [y[c], y[c]], c='#555', lw=1.2)
        draw(c)
draw(root)
col = lambda l: '#2b6cb0' if l.startswith('D_') or l == 'DINGO' else ('#8a6d3b' if l == 'COYOTE' else '#4a5568')
for l in LEAVES:
    ax.text(x[l] + 0.15, y[l], J.NICE[l], va='center', fontsize=10, color=col(l))
def node_of(cl):
    for n in T.nodes():
        if sorted(z for z in T.desc(n) if z in LEAVES) == sorted(cl):
            return squash(n)
for c, ps in G.par.items():
    if len(ps) == 2:
        (pt, _), (xs, ws) = ps
        (sc_child,) = [cc for cc, pp in G.par.items() if pp[0][0] == xs and len(pp) == 1]
        a = squash(sc_child); b = squash(c)
        ax.annotate('', xy=(x[b] - 0.25, y[b]), xytext=(x[a] - 0.25, y[a]),
                    arrowprops=dict(arrowstyle='->', color='#c05621', lw=1.6, connectionstyle='arc3,rad=0.3'))
        ax.text((x[a] + x[b]) / 2 - 0.6, (y[a] + y[b]) / 2, f'{w[ws[0]] * 100:.0f}%', color='#c05621', fontsize=10)
ax.set_xlim(-0.5, maxd + 3.5); ax.axis('off')
ax.set_title('Joint SNP + CNV + transposon admixture graph (topology only; shared weights)' + ('' if MI else ', no admixture edges'), fontsize=11)
plt.tight_layout(); plt.savefig(f'{out}.png', dpi=150)
pickle.dump((G.par, G.nw, w, sc), open(f'{out}.pkl', 'wb'))
