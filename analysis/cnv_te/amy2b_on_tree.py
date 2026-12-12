#!/usr/bin/env python3
"""AMY2B copy number (gene_cn.py amy2b.tsv) placed on the TreeMix graph, as cnv_on_tree.py does for step-1 CNVs.

    amy2b_on_tree.py STEP2_CN_DIR TREEOUT.gz OUT_PREFIX

Genomes -> TreeMix populations with the cnv_on_tree.py rules (wolves by region, COYOTE, DINGO, village dogs by the
TreeMix pole of their country, ARCTIC = Alaskan Malamute + Greenland dog + Alaskan village dogs, GSD, WEST = other
breeds except Arctic/East Asian/SW Asian/African ones). Only usable genomes (gene_cn.py MAD filter) with mapped
depth >= 3x. Breeds and village groups that the TreeMix model has no population for are shown in a second panel,
grouped by their known lineage, and are not used for the placement.

Per population: n, median copies, share of genomes with >= 4 copies (carries at least one expanded chromosome:
one 2-copy wolf-type chromosome + one >= 2-copy expanded one), share >= 8. State "expanded" = median >= 5
(between the wolf/coyote 2 and the dog median ~10). Fitch parsimony on the TreeMix backbone (root = coyote state)
gives the branch(es) where the state changes; migration edges are listed so a change that admixture could explain
instead is visible.
-> OUT.pops.tsv, OUT.changes.tsv, OUT.png
"""
import csv, gzip, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CN, TREE, OUT = sys.argv[1:4]
CUT, MINDP = 5.0, 3.0
ARCTIC = {'ALASKAN_MALAMUTE', 'GREENLAND'}
GSD = {'GERMAN_SHEPHERD', 'WHITE_SWISS_SHEPHERD'}
VPOLE = {'China': 'EAST', 'Mongolia': 'EAST', 'Cambodia': 'EAST', 'Myanmar': 'EAST', 'Thailand': 'EAST',
         'Iran': 'SWASIA', 'Azerbaijan': 'SWASIA', 'Afghanistan': 'SWASIA', 'Kenya': 'AFRICA', 'Liberia': 'AFRICA',
         'Alaska': 'ARCTIC'}
NOT_WEST = re.compile(r'HUSKY|SAMOYED|MALAMUTE|GREENLAND|ESKIMO|AKITA|SHIBA|CHOW|SHAR_PEI|JINDO|KAI|KISHU|SHIKOKU|HOKKAIDO|'
                      r'TIBET|LHASA|SHIH_TZU|PEKING|JAPANESE|CHIN$|THAI|SINGING|DINGO|BASENJI|SALUKI|AFGHAN|SLOUGHI|AZAWAKH|'
                      r'CANAAN|VILLAGE|CHINESE|KOREAN|PHU_QUOC|TAIWAN|LAIKA|YAKUT|CHUKOTKA|NENETS|KARELIAN_BEAR')
# off-tree groups -> lineage label for the second panel
OFF = [('Arctic / Siberian', r'HUSKY|SAMOYED|LAIKA|VILLAGE_?:?Alaska'),
       ('East Asian', r'AKITA|SHIBA|CHOW|SHAR_PEI|TIBET|JINDO|VILLAGE.*(China|Nepal|Philippines|Myanmar|Thailand|Cambodia|Mongolia)'),
       ('New Guinea singing dog', r'SINGING'),
       ('African / SW Asian', r'BASENJI|SALUKI|AFGHAN|VILLAGE.*(Kenya|Liberia|Congo|Iran|Azerbaijan|Afghanistan|Uzbekistan|Tajikistan)'),
       ('Other village', r'VILLAGE')]
NICE = {'WEST': 'Dogs: Western breeds', 'GSD': 'Dogs: German Shepherd line', 'EAST': 'Dogs: East Asian village',
        'SWASIA': 'Dogs: SW Asian village', 'ARCTIC': 'Dogs: Arctic', 'AFRICA': 'Dogs: African village', 'DINGO': 'Dingo',
        'COYOTE': 'Coyote', 'E_EUROPE': 'Wolf: Eastern Europe', 'C_ASIA': 'Wolf: Central Asia', 'MIDDLE_EAST': 'Wolf: Middle East'}
DOGS = {'WEST', 'GSD', 'EAST', 'SWASIA', 'ARCTIC', 'AFRICA', 'DINGO'}
nice = lambda p: NICE.get(p, 'Wolf: ' + p.replace('_', ' ').title())


def parse(s):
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


def all_nodes(n):
    yield n
    for k in n['kids']:
        yield from all_nodes(k)


with gzip.open(TREE, 'rt') as h:
    tree = parse(h.readline())
    mig = [l.split() for l in h if l.strip()]
tpops = leaves(tree)

qc = {r['biosample']: r for r in csv.DictReader(open(f'{CN}/genomes.tsv'), delimiter='\t')}
rows = [r for r in csv.DictReader(open(f'{CN}/amy2b.tsv'), delimiter='\t')
        if r['use'] == '1' and float(qc[r['biosample']]['median_depth']) >= MINDP and r['amy2b_cn'] not in ('', 'nan')]


def village_country(g):
    m = re.match(r'VILLAGE[_:](.+)', g)
    return m.group(1) if m else None


def pop_of(k, g):
    if k == 'wolf':
        return g if g in tpops else None
    if k == 'coyote':
        return 'COYOTE'
    if k == 'dingo':
        return 'DINGO' if 'SINGING' not in g else None
    if k == 'village':
        return VPOLE.get(village_country(g) or '')
    if k == 'dog':
        if g in ARCTIC:
            return 'ARCTIC'
        if g in GSD:
            return 'GSD'
        return None if NOT_WEST.search(g) else 'WEST'
    return None


vals, off = {}, {}
for r in rows:
    v = float(r['amy2b_cn'])
    p = pop_of(r['kind'], r['group'])
    if p:
        vals.setdefault(p, []).append(v)
    elif r['kind'] in ('dog', 'village', 'dingo'):
        lab = next((l for l, rx in OFF if re.search(rx, r['group'])), 'Other')
        off.setdefault((lab, r['group']), []).append(v)

stat = {}
with open(f'{OUT}.pops.tsv', 'w') as w:
    w.write('population\tn\tmedian\tq25\tq75\tshare_ge4\tshare_ge8\tstate\n')
    for p in tpops:
        v = np.array(vals.get(p, []))
        if len(v):
            st = dict(n=len(v), med=np.median(v), q25=np.percentile(v, 25), q75=np.percentile(v, 75),
                      ge4=(v >= 4).mean(), ge8=(v >= 8).mean())
            stat[p] = st
            w.write(f"{p}\t{st['n']}\t{st['med']:.2f}\t{st['q25']:.2f}\t{st['q75']:.2f}\t{st['ge4']:.2f}\t{st['ge8']:.2f}\t"
                    f"{'expanded' if st['med'] >= CUT else 'two-copy'}\n")
        else:
            w.write(f'{p}\t0\t\t\t\t\t\tmissing\n')
    for (lab, g), v in sorted(off.items()):
        v = np.array(v)
        w.write(f'off-tree {lab}: {g}\t{len(v)}\t{np.median(v):.2f}\t{np.percentile(v, 25):.2f}\t{np.percentile(v, 75):.2f}\t'
                f'{(v >= 4).mean():.2f}\t{(v >= 8).mean():.2f}\t\n')

# --- Fitch on the backbone
leaf_state = {p: ({int(stat[p]['med'] >= CUT)} if p in stat else {0, 1}) for p in tpops}


def up(n):
    if not n['kids']:
        n['S'] = leaf_state[n['name']]; return
    for k in n['kids']:
        up(k)
    sets = [k['S'] for k in n['kids']]
    inter = set.intersection(*sets)
    n['S'] = inter if inter else set.union(*sets)


up(tree)
coy = leaf_state['COYOTE']


def down(n, parent):
    if parent is None:
        n['s'] = next(iter(n['S'] & coy)) if n['S'] & coy else min(n['S'])
    else:
        n['s'] = parent['s'] if parent['s'] in n['S'] else min(n['S'])
    for k in n['kids']:
        down(k, n)


down(tree, None)
changes = []
for n in all_nodes(tree):
    for k in n['kids']:
        if k['s'] != n['s']:
            changes.append(('expansion' if k['s'] > n['s'] else 'back to two copies', sorted(leaves(k)), id(k)))
with open(f'{OUT}.changes.tsv', 'w') as w:
    w.write('change\tn_pops\tbranch_leading_to\n')
    for c in changes:
        w.write(f'{c[0]}\t{len(c[1])}\t{", ".join(c[1])}\n')
        print(f'{c[0]:20s} on branch to {", ".join(c[1])}')
print('migration edges:')
edges = []
for e in mig:
    src, dst = sorted(leaves(parse(e[4]))), sorted(leaves(parse(e[5])))
    edges.append((float(e[0]), src, dst))
    print(f'  {float(e[0]) * 100:.0f}%  {",".join(src)}  ->  {",".join(dst)}')
for p in tpops:
    if p in stat:
        s = stat[p]
        print(f"{p:12s} n={s['n']:3d} median {s['med']:5.2f} [{s['q25']:.1f}-{s['q75']:.1f}]  >=4: {s['ge4']:.2f}  >=8: {s['ge8']:.2f}")

# --- figure
order = []


def lay(n, x):
    n['x0'], n['x1'] = x, x + n['len']
    for k in n['kids']:
        lay(k, n['x1'])
    if not n['kids']:
        n['y'] = len(order); order.append(n['name'])
    else:
        n['y'] = np.mean([k['y'] for k in n['kids']])


lay(tree, 0.0)
byid = {id(n): n for n in all_nodes(tree)}
offk = sorted(off, key=lambda k: ([l for l, _ in OFF] + ['Other']).index(k[0]) * 100 + np.median(off[k]) / 100)
H = max(len(order), len(offk))
fig = plt.figure(figsize=(17, 0.36 * H + 2.4))
ax = fig.add_axes([0.01, 0.10, 0.30, 0.78]); sx = fig.add_axes([0.42, 0.10, 0.22, 0.78])
ox = fig.add_axes([0.78, 0.10, 0.20, 0.78])
for n in all_nodes(tree):
    for k in n['kids']:
        ax.plot([n['x1'], n['x1']], [n['y'], k['y']], color='#5b6670', lw=1)
        ax.plot([k['x0'], k['x1']], [k['y'], k['y']], color='#5b6670', lw=1)
    if not n['kids']:
        ax.text(n['x1'] + 0.002, n['y'], nice(n['name']), va='center', fontsize=8.5,
                color='#9a4c12' if n['name'] in DOGS else ('#3d4a57' if n['name'] != 'COYOTE' else '#777'))
for c in changes:
    k = byid[c[2]]
    ax.text((k['x0'] + k['x1']) / 2, k['y'] - 0.3, 'AMY2B +' if c[0] == 'expansion' else 'AMY2B −', fontsize=8,
            ha='center', va='bottom', color='#0b5d8a', bbox=dict(boxstyle='round,pad=0.15', fc='#eaf3f9', ec='#0b5d8a', lw=0.5))
ax.set_ylim(H - 0.5, -0.8); ax.set_yticks([]); ax.set_xlabel('Drift (TreeMix backbone, m = 6)')
ax.set_xlim(-0.002, max(n['x1'] for n in all_nodes(tree)) * 1.6)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
rng = np.random.default_rng(1)


def strip(axx, labels, data, colfun):
    for y, (lab, v) in enumerate(zip(labels, data)):
        if len(v):
            v = np.asarray(v)
            axx.scatter(v, y + rng.uniform(-0.18, 0.18, len(v)), s=11, color=colfun(lab), alpha=0.75, lw=0)
            axx.plot([np.median(v)] * 2, [y - 0.32, y + 0.32], color='#111', lw=1.6)
            axx.text(24.6, y, f'n={len(v)}', va='center', ha='right', fontsize=7, color='#555')
        else:
            axx.text(0.5, y, 'no usable genomes', va='center', fontsize=7, color='#999')
    axx.axvline(2, color='#bbb', lw=0.8, ls=':'); axx.axvline(CUT, color='#0b5d8a', lw=0.6, ls='--')
    axx.set_xlim(0, 25); axx.set_ylim(H - 0.5, -0.8); axx.set_xlabel('AMY2B copies (2 = two copies)')
    for s in ('top', 'right'):
        axx.spines[s].set_visible(False)


strip(sx, order, [vals.get(p, []) for p in order], lambda p: '#c2621a' if p in DOGS else '#3d6f9e')
sx.set_yticks(range(len(order))); sx.set_yticklabels([])
sx.set_title('Populations on the tree (each dot = one genome, bar = median)', fontsize=9)
strip(ox, [k[1] for k in offk], [off[k] for k in offk], lambda g: '#c2621a')
ox.set_yticks(range(len(offk)))
ox.set_yticklabels([f"{k[0]}: {k[1].replace('VILLAGE_', 'village ').replace('VILLAGE:', 'village ').replace('_', ' ').title()}"
                    for k in offk], fontsize=7.5)
ox.set_title('Dog groups the TreeMix model has no population for', fontsize=9)
fig.suptitle('AMY2B (pancreatic amylase) copy number on the TreeMix graph. Blue box = branch where the median switches '
             f'between two copies and expanded (>= {CUT:g}); Fitch parsimony, coyote root.\n'
             'Migration edges are not used for the placement; see the run log.', fontsize=10)
fig.savefig(f'{OUT}.png', dpi=150)
print('AMY2B-ON-TREE-DONE')
