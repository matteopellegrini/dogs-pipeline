#!/usr/bin/env python3
"""Summarise TreeMix runs (treemix_run.sbatch) and draw the best graph per number of migration edges.

    treemix_plot.py RUN_DIR OUT_PREFIX [--m 0,1,2,...]

For each m: best replicate by likelihood, its fraction of variance explained (Pickrell's f: 1 - var(residual
covariance) / var(covariance), over population pairs), and the edges with weight and p-value.
-> OUT.summary.tsv, OUT.edges.tsv, OUT.m<k>.png (tree: x = drift from the coyote root; arrows = migration edges,
colour = weight), OUT.f.png (variance explained vs m).
"""
import glob, gzip, os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUN, OUT = sys.argv[1:3]
args = sys.argv[3:]
NICE = {'WEST': 'Dogs: Western breeds', 'GSD': 'Dogs: German Shepherd line', 'EAST': 'Dogs: East Asian village',
        'SWASIA': 'Dogs: SW Asian village', 'ARCTIC': 'Dogs: Arctic', 'AFRICA': 'Dogs: African village', 'DINGO': 'Dingo',
        'COYOTE': 'Coyote', 'E_EUROPE': 'Wolf: Eastern Europe', 'C_ASIA': 'Wolf: Central Asia', 'MIDDLE_EAST': 'Wolf: Middle East'}
DOGS = {'WEST', 'GSD', 'EAST', 'SWASIA', 'ARCTIC', 'AFRICA', 'DINGO'}
nice = lambda p: NICE.get(p, 'Wolf: ' + p.replace('_', ' ').title())


def parse(s):
    """Newick with branch lengths -> nested dicts {name, len, kids}."""
    s = s.strip().rstrip(';'); i = 0

    def node():
        nonlocal i
        n = {'name': '', 'len': 0.0, 'kids': []}
        if s[i] == '(':
            i += 1
            while True:
                n['kids'].append(node())
                if s[i] == ',':
                    i += 1; continue
                if s[i] == ')':
                    i += 1; break
        m = re.match(r'[^:,()]*', s[i:]); n['name'] = m.group(0); i += len(m.group(0))
        if i < len(s) and s[i] == ':':
            m = re.match(r':([-0-9.eE]+)', s[i:]); n['len'] = float(m.group(1)); i += len(m.group(0))
        return n
    return node()


def leaves(n):
    return [n['name']] if not n['kids'] else [x for k in n['kids'] for x in leaves(k)]


def get_f(stem):
    def rd(f):
        with gzip.open(f, 'rt') as h:
            names = h.readline().split()
            M = np.array([[float(x) for x in l.split()[1:]] for l in h])
        o = np.argsort(names)
        return M[np.ix_(o, o)]
    c, mc = rd(stem + '.cov.gz'), rd(stem + '.modelcov.gz')
    iu = np.triu_indices(len(c), 1)
    return 1 - np.var(c[iu] - mc[iu], ddof=1) / np.var(c[iu], ddof=1)


runs = {}
for f in glob.glob(f'{RUN}/m*.r*.llik'):
    m, r = map(int, re.search(r'm(\d+)\.r(\d+)\.llik', f).groups())
    ll = [float(x) for x in re.findall(r'Exiting ln\(likelihood\) with \d+ migration events: ([-0-9.eE]+)', open(f).read())]
    if ll:
        runs.setdefault(m, []).append((ll[-1], r))
ms = sorted(runs)
if '--m' in args:
    ms = [m for m in ms if m in {int(x) for x in args[args.index('--m') + 1].split(',')}]
summ, alledges = [], []
for m in ms:
    ll, r = max(runs[m]); stem = f'{RUN}/m{m}.r{r}'
    f = get_f(stem)
    lls = sorted(x for x, _ in runs[m])
    summ.append((m, len(runs[m]), r, ll, lls[-1] - lls[0], f))
    with gzip.open(stem + '.treeout.gz', 'rt') as h:
        tree = parse(h.readline())
        mig = [l.split() for l in h if l.strip()]
    # layout
    pos = {}; order = []

    def lay(n, x, parent=None):
        x2 = x + n['len']; n['x0'], n['x1'] = x, x2; n['set'] = frozenset(leaves(n))
        for k in n['kids']:
            lay(k, x2, n)
        if not n['kids']:
            n['y'] = len(order); order.append(n['name'])
        else:
            n['y'] = np.mean([k['y'] for k in n['kids']])
        pos[n['set']] = n
    lay(tree, 0.0)
    fig, ax = plt.subplots(figsize=(11, 0.42 * len(order) + 1.5))

    def draw(n):
        for k in n['kids']:
            ax.plot([n['x1'], n['x1']], [n['y'], k['y']], color='#5b6670', lw=1)
            ax.plot([k['x0'], k['x1']], [k['y'], k['y']], color='#5b6670', lw=1)
            draw(k)
        if not n['kids']:
            ax.text(n['x1'] + 0.002, n['y'], nice(n['name']), va='center', fontsize=9,
                    color='#9a4c12' if n['name'] in DOGS else ('#3d4a57' if n['name'] != 'COYOTE' else '#777777'))
    draw(tree)
    cmap = plt.get_cmap('YlOrRd')
    for e in mig:
        w, p = float(e[0]), e[3]
        src = pos.get(frozenset(leaves(parse(e[4])))); dst = pos.get(frozenset(leaves(parse(e[5]))))
        if not src or not dst:
            continue
        xs, xd = (src['x0'] + src['x1']) / 2, (dst['x0'] + dst['x1']) / 2
        ax.annotate('', xy=(xd, dst['y']), xytext=(xs, src['y']),
                    arrowprops=dict(arrowstyle='-|>', color=cmap(0.35 + 0.65 * min(w / 0.5, 1)), lw=1.6, alpha=0.9,
                                    connectionstyle='arc3,rad=0.25'))
        ax.text((xs + xd) / 2, (src['y'] + dst['y']) / 2, f'{w * 100:.0f}%', fontsize=8, color='#7a2e0b')
        alledges.append((m, ', '.join(sorted(nice(x) for x in leaves(parse(e[4])))),
                         ', '.join(sorted(nice(x) for x in leaves(parse(e[5])))), w, p))
    ax.set_yticks([]); ax.set_xlabel('Drift parameter (distance from coyote root)')
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.set_title(f'TreeMix, {m} migration edge{"s" if m != 1 else ""}: variance explained {f * 100:.2f}%', fontsize=11)
    xmax = max(n['x1'] for n in pos.values())
    ax.set_xlim(-0.002, xmax * 1.35)
    fig.tight_layout(); fig.savefig(f'{OUT}.m{m}.png', dpi=150); plt.close(fig)
with open(f'{OUT}.summary.tsv', 'w') as w:
    w.write('m\treplicates\tbest_rep\tlnL\tlnL_spread\tvar_explained\n')
    for s in summ:
        w.write(f'{s[0]}\t{s[1]}\t{s[2]}\t{s[3]:.2f}\t{s[4]:.2f}\t{s[5]:.5f}\n')
        print(f'm={s[0]} reps={s[1]} lnL={s[3]:.1f} (spread {s[4]:.1f}) f={s[5] * 100:.2f}%')
with open(f'{OUT}.edges.tsv', 'w') as w:
    w.write('m\tsource\ttarget\tweight\tp\n')
    for e in alledges:
        w.write(f'{e[0]}\t{e[1]}\t{e[2]}\t{e[3]:.3f}\t{e[4]}\n')
fig, ax = plt.subplots(figsize=(5, 3.2))
ax.plot([s[0] for s in summ], [s[5] * 100 for s in summ], 'o-', color='#3d4a57')
ax.axhline(99.8, color='#bbbbbb', lw=0.8, ls='--')
ax.set_xlabel('Migration edges'); ax.set_ylabel('Variance explained (%)')
fig.tight_layout(); fig.savefig(f'{OUT}.f.png', dpi=150)
