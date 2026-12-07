#!/usr/bin/env python3
"""Place the dog-wolf differentiated CNV regions (cnv_analyze.py step 1) on a TreeMix graph.

    cnv_on_tree.py STEP1_DIR TREEOUT.gz OUT_PREFIX [--drop 3,10] [--variable 6,8]

--drop: region numbers (1-based, dogwolf_regions.tsv order) to leave out, e.g. ones that failed
region_quality_check.py. --variable: regions that are variable within dogs rather than fixed differences; they
keep their number and are marked * in the figure. Region numbers stay those of dogwolf_regions.tsv.

STEP1_DIR: cn100k.npz, genome_qc.tsv, dogwolf_regions.tsv (cnv_analyze.py).
TREEOUT.gz: TreeMix .treeout.gz (first line = newick backbone, then migration edges).

Each step-1 genome (good = 1) is put in a TreeMix population: wolves by region group, COYOTE, DINGO,
village dogs by the TreeMix pole of their country (VPOLE), ARCTIC also = Alaskan Malamute + Greenland dog, GSD = German + White Swiss
Shepherd, WEST = every other breed dog except Arctic, East Asian, SW Asian and African breeds.
TreeMix populations with no good step-1 genomes stay missing.

Per region and population: mean CN (over the region's bins), and the share of genomes with a gain (CN >= 2.6)
or a loss (CN <= 1.4). The state of a population is "high" if its mean CN is above the midpoint of the dog and
wolf means for the region, else "low". Fitch parsimony on the TreeMix backbone (missing = either state, root
resolved to the coyote's state) gives the branch(es) where the state changes. Migration edges are not used for
placement but are listed, so a change that a migration edge could explain instead is easy to spot.
-> OUT.pops.tsv, OUT.regions.tsv (mean CN and gain/loss share per pop), OUT.changes.tsv, OUT.png
"""
import csv, gzip, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S1, TREE, OUT = sys.argv[1:4]
_opt = dict(zip(sys.argv[4::2], sys.argv[5::2]))
DROP = {int(x) for x in _opt.get('--drop', '').split(',') if x}
VARIABLE = {int(x) for x in _opt.get('--variable', '').split(',') if x}
ARCTIC = {'ALASKAN_MALAMUTE', 'GREENLAND'}
GSD = {'GERMAN_SHEPHERD', 'WHITE_SWISS_SHEPHERD'}
# village dogs -> TreeMix dog poles (poles_1207d.tsv: EAST = VILLCN/KH/MM/TH, SWASIA = VILLIR/AZ/AF, AFRICA = VILLKE/LR,
# ARCTIC also has VILLAK); cnv_analyze.py labels Dog10K-duplicate village dogs VILLAGE:<country>
VPOLE = {'VILLAGE:China': 'EAST', 'VILLAGE_China': 'EAST', 'VILLAGE:Mongolia': 'EAST', 'VILLAGE:Cambodia': 'EAST',
         'VILLAGE:Myanmar': 'EAST', 'VILLAGE:Thailand': 'EAST', 'VILLAGE:Iran': 'SWASIA', 'VILLAGE:Azerbaijan': 'SWASIA',
         'VILLAGE:Afghanistan': 'SWASIA', 'VILLAGE:Kenya': 'AFRICA', 'VILLAGE:Liberia': 'AFRICA', 'VILLAGE:Alaska': 'ARCTIC'}
NOT_WEST = re.compile(r'HUSKY|SAMOYED|MALAMUTE|GREENLAND|ESKIMO|AKITA|SHIBA|CHOW|SHAR_PEI|JINDO|KAI|KISHU|SHIKOKU|HOKKAIDO|'
                      r'TIBET|LHASA|SHIH_TZU|PEKING|JAPANESE|CHIN$|THAI|SINGING|DINGO|BASENJI|SALUKI|AFGHAN|SLOUGHI|AZAWAKH|'
                      r'CANAAN|VILLAGE|CHINESE|KOREAN|PHU_QUOC|TAIWAN|LAIKA|YAKUT|CHUKOTKA|NENETS|KARELIAN_BEAR')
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


with gzip.open(TREE, 'rt') as h:
    tree = parse(h.readline())
    mig = [l.split() for l in h if l.strip()]
tpops = leaves(tree)

# --- genomes -> populations
qc = {r['biosample']: r for r in csv.DictReader(open(f'{S1}/genome_qc.tsv'), delimiter='\t')}


def pop_of(r):
    k, g = r['kind'], r['group']
    if k == 'wolf':
        return g if g in tpops else None
    if k == 'coyote':
        return 'COYOTE'
    if k == 'dingo':
        return 'DINGO'
    if k == 'village':
        return VPOLE.get(g)
    if k == 'dog':
        if g in ARCTIC:
            return 'ARCTIC'
        if g in GSD:
            return 'GSD'
        return None if NOT_WEST.search(g) else 'WEST'
    return None


z = np.load(f'{S1}/cn100k.npz', allow_pickle=True)
ids = [str(x) for x in z['ids']]; CN = z['CN']
if CN.shape[0] != len(ids):
    CN = CN.T
chrom = np.array([(str(x) if str(x).startswith("chr") else f"chr{x}") for x in z["chrom"]]); bstart = z['bin'].astype(np.int64)
if bstart.max() < 1e6:                       # bin index rather than start coordinate
    bstart = bstart * 100_000
members = {}
for j, i in enumerate(ids):
    r = qc.get(i)
    if r and r['good'] == '1':
        p = pop_of(r)
        if p:
            members.setdefault(p, []).append(j)
regions = list(csv.DictReader(open(f'{S1}/dogwolf_regions.tsv'), delimiter='\t'))
rnum = [i for i in range(1, len(regions) + 1) if i not in DROP]
regions = [regions[i - 1] for i in rnum]
rname = [f"{r['chrom']}:{int(r['start']) / 1e6:.1f}-{int(r['end']) / 1e6:.1f}" + (f" {r['genes']}" if r['genes'] else '')
         for r in regions]

# --- per-region, per-pop summaries
mean = np.full((len(regions), len(tpops)), np.nan); gain = mean.copy(); loss = mean.copy()
for a, r in enumerate(regions):
    sel = (chrom == r['chrom']) & (bstart >= int(r['start'])) & (bstart < int(r['end']))
    x = np.nanmean(CN[:, sel], 1)
    for b, p in enumerate(tpops):
        if p in members:
            v = x[members[p]]; v = v[np.isfinite(v)]
            if len(v):
                mean[a, b] = v.mean(); gain[a, b] = (v >= 2.6).mean(); loss[a, b] = (v <= 1.4).mean()
with open(f'{OUT}.pops.tsv', 'w') as w:
    w.write('population\tstep1_genomes\n')
    for p in tpops:
        w.write(f'{p}\t{len(members.get(p, []))}\n')
with open(f'{OUT}.regions.tsv', 'w') as w:
    w.write('region\tdirection\tpopulation\tn\tmean_cn\tgain_share\tloss_share\n')
    for a, r in enumerate(regions):
        for b, p in enumerate(tpops):
            if np.isfinite(mean[a, b]):
                w.write(f'{rname[a]}\t{r["direction"]}\t{p}\t{len(members[p])}\t{mean[a, b]:.2f}\t{gain[a, b]:.2f}\t{loss[a, b]:.2f}\n')

# --- Fitch parsimony per region on the backbone
for n in [tree]:
    pass


def all_nodes(n):
    yield n
    for k in n['kids']:
        yield from all_nodes(k)


changes = []
state_tab = {}
for a, r in enumerate(regions):
    cut = (float(r['cn_dog']) + float(r['cn_wolf'])) / 2
    leaf_state = {p: ({int(mean[a, b] > cut)} if np.isfinite(mean[a, b]) else {0, 1}) for b, p in enumerate(tpops)}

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
    for n in all_nodes(tree):
        for k in n['kids']:
            if k['s'] != n['s']:
                clade = sorted(leaves(k))
                changes.append((rname[a], r['direction'], cut, 'gain' if k['s'] > n['s'] else 'loss', clade, id(k)))
    state_tab[a] = {n['name']: n['s'] for n in all_nodes(tree) if not n['kids']}
with open(f'{OUT}.changes.tsv', 'w') as w:
    w.write('region\tdirection\tcut_cn\tchange\tn_pops\tbranch_leading_to\n')
    for c in changes:
        w.write(f'{c[0]}\t{c[1]}\t{c[2]:.2f}\t{c[3]}\t{len(c[4])}\t{", ".join(c[4])}\n')
        print(f'{c[0]:32s} {c[3]:4s} on branch to {", ".join(c[4]) if len(c[4]) <= 6 else f"{len(c[4])} pops: " + ", ".join(c[4][:6]) + ", ..."}')
print('migration edges:')
for e in mig:
    print(f'  {float(e[0]) * 100:.0f}%  {",".join(sorted(leaves(parse(e[4]))))}  ->  {",".join(sorted(leaves(parse(e[5]))))}')

# --- figure: tree (left) + mean-CN heatmap (right), change marks on branches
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
col = [tpops.index(p) for p in order]
fig = plt.figure(figsize=(16, 0.42 * len(order) + 2.6))
ax = fig.add_axes([0.02, 0.19, 0.36, 0.72]); hx = fig.add_axes([0.53, 0.19, 0.40, 0.72])
for n in all_nodes(tree):
    for k in n['kids']:
        ax.plot([n['x1'], n['x1']], [n['y'], k['y']], color='#5b6670', lw=1)
        ax.plot([k['x0'], k['x1']], [k['y'], k['y']], color='#5b6670', lw=1)
    if not n['kids']:
        ax.text(n['x1'] + 0.002, n['y'], nice(n['name']) + ('' if n['name'] in members else ('  (museum DNA, failed QC: see quick look)' if n['name'] == 'JAPAN' else '  (no CNV data)')),
                va='center', fontsize=8.5, color='#9a4c12' if n['name'] in DOGS else ('#3d4a57' if n['name'] != 'COYOTE' else '#777'))
ridx = {nm: rnum[i] for i, nm in enumerate(rname)}
marks = {}
for c in changes:
    marks.setdefault(c[5], []).append((ridx[c[0]], c[3]))
for nid, ms in marks.items():
    k = byid[nid]; xm = (k['x0'] + k['x1']) / 2
    txt = ' '.join(f"{i}{'*' if i in VARIABLE else ''}{'+' if t == 'gain' else '−'}" for i, t in sorted(ms))
    ax.text(xm, k['y'] - 0.28, txt, fontsize=7.5, ha='center', va='bottom', color='#0b5d8a',
            bbox=dict(boxstyle='round,pad=0.15', fc='#eaf3f9', ec='#0b5d8a', lw=0.5))
ax.set_ylim(len(order) - 0.5, -0.8); ax.set_yticks([]); ax.set_xlabel('Drift (TreeMix backbone)')
ax.set_xlim(-0.002, max(n['x1'] for n in all_nodes(tree)) * 1.55)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
M = mean[:, col].T
im = hx.imshow(M, aspect='auto', cmap='RdBu_r', vmin=1.0, vmax=3.0, interpolation='nearest')
hx.set_yticks(range(len(order))); hx.set_yticklabels([f'n={len(members.get(p, []))}' for p in order], fontsize=7.5)
hx.set_xticks(range(len(rname))); hx.set_xticklabels([f"{rnum[i]}{'*' if rnum[i] in VARIABLE else ''}. {nm}" for i, nm in enumerate(rname)], rotation=60, ha='right', fontsize=7.5)
for b in range(M.shape[0]):
    for a in range(M.shape[1]):
        if np.isfinite(M[b, a]):
            hx.text(a, b, f'{M[b, a]:.1f}', ha='center', va='center', fontsize=6.5, color='white' if abs(M[b, a] - 2) > 0.65 else '#222')
cb = fig.colorbar(im, ax=hx, fraction=0.03, pad=0.01); cb.set_label('Mean copy number')
fig.suptitle('Dog-wolf CNV regions on the TreeMix backbone: blue boxes = branch where the region switches state '
             '(number = region, + up / − down; Fitch parsimony, coyote root)'
             + (f'\nregions {", ".join(map(str, sorted(DROP)))} left out (failed the sample-quality/same-study check)' if DROP else '')
             + ('; * = copy number varies within dogs (carriers), not a fixed dog-wolf difference' if VARIABLE else ''), fontsize=10)
fig.savefig(f'{OUT}.png', dpi=150)
print('CNV-ON-TREE-DONE')
