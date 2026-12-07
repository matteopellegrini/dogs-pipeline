#!/usr/bin/env python3
"""Step 1 analysis: 100 kb copy number from panel-site depth for every streamed genome, and the large CNVs that differ
between dogs and wolves.

    cnv_analyze.py BINS_DIR MANIFEST META.tsv MAKE_GROUPS.py PROJECTS.csv GENES.json REF.fa OUT_DIR

BINS_DIR/bins.*.tsv.gz come from cnv_bins.sbatch (biosample chrom bin n_sites n_covered sum_dp). Depth here counts
only MAPQ >= 30 reads, so duplicated sequence (AMY2B and other multi-copy genes) is out of reach: this finds large
CNVs in unique sequence (deletions, and duplications whose copies map uniquely enough).

Per genome: mean depth per bin -> divided by the genome's autosomal median -> GC-corrected (median within 40 GC
strata of the bin) -> divided by the panel of normals (per-bin median over all kept dogs) -> copy number = 2 x ratio.
Per bin and group (wolf / dog / village dog / dingo / coyote): mean CN, share of genomes with CN < 1.4 or > 2.6.
A bin is dog-wolf differentiated when |mean CN dog - mean CN wolf| >= 0.5, the difference is >= 6 standard errors,
and the wolf mean from at least 3 separate sequencing projects agrees in sign (one project cannot make a call:
studies differ in library and GC behaviour, and most wolf studies sequenced only wolves). Adjacent differentiated bins
are merged into regions and annotated with genes. Each genome then gets a wolf-likeness score over those regions,
(CN - dog mean) / (wolf mean - dog mean) averaged, as an ancestry check that does not use SNPs.

Genomes the panel manifest dropped only as duplicates of a Dog10K genome are counted once (see dup_keep).
Writes OUT_DIR/{cn100k.npz, genome_qc.tsv, bin_stats.tsv.gz, dogwolf_regions.tsv, genome_scores.tsv, group_scores.tsv}.
"""
import ast, csv, glob, gzip, json, re, sys, collections
import numpy as np

BINS, MAN, META, MKG, PROJ, GENES, REF, OUT = sys.argv[1:9]
log = lambda *a: print(*a, file=sys.stderr, flush=True)
MIN_SITES, BIN = 300, 100_000

# ---- load bins ---------------------------------------------------------------------------------------------------
rows = collections.defaultdict(dict)
nsites = {}
for f in sorted(glob.glob(f'{BINS}/bins.*.tsv.gz')):
    for l in gzip.open(f, 'rt'):
        bs, ch, b, n, c, s = l.rstrip('\n').split('\t')
        k = (int(ch[3:]), int(b))
        rows[bs][k] = int(s) / int(n)
        nsites[k] = int(n)
keys = sorted(k for k, n in nsites.items() if n >= MIN_SITES)
ki = {k: i for i, k in enumerate(keys)}
ids = sorted(rows)
M = np.full((len(ids), len(keys)), np.nan, np.float32)
for g, bs in enumerate(ids):
    for k, v in rows[bs].items():
        if k in ki: M[g, ki[k]] = v
del rows
log(f'{len(ids)} genomes x {len(keys)} bins (>= {MIN_SITES} panel sites of {len(nsites)})')

# ---- labels ------------------------------------------------------------------------------------------------------
src = open(MKG).read()
CMAP = ast.literal_eval(re.search(r'^C = (\{.*?\})$', src, re.S | re.M).group(1))
LMAP = ast.literal_eval(re.search(r'^L = (\{.*?\})$', src, re.S | re.M).group(1))
region = {r['id']: LMAP.get(r['label']) or CMAP.get(r['country'], 'UNKNOWN')
          for r in csv.DictReader(open(META), delimiter='\t') if r['group'] == 'WOLF'}
man = {r['name']: r for r in csv.DictReader(open(MAN), delimiter='\t')}
proj = {r['biosample']: r['bioprojects'] for r in csv.DictReader(open(PROJ))}  # biosample,bioprojects (dog_wgs_biosamples.csv + ENA wild canids)


def cat(bs):
    m = man.get(bs)
    if not m: return 'unknown', ''
    sp, g = m['species'], m['group']
    if sp == 'wolf': return 'wolf', region.get(bs, 'UNKNOWN')
    if sp == 'dingo': return 'dingo', 'DINGO'
    if sp == 'other': return 'coyote', g
    if g.upper().startswith('VILLAGE'): return 'village', g
    return 'dog', g


# Genomes the panel manifest dropped as "duplicate:<ID>" (one copy per individual for imputation) are the only copy
# with read depth when <ID> is a Dog10K genome (Dog10K gives genotypes, not depth). Count such a genome once: when its
# original is not itself a kept genome here, and only the deepest copy per original. Labels come from the original ID.
VILL = {'LR': 'Liberia', 'AF': 'Afghanistan', 'IR': 'Iran', 'KE': 'Kenya', 'AZ': 'Azerbaijan', 'PF': 'French Polynesia',
        'FJ': 'Fiji', 'CG': 'Congo', 'KH': 'Cambodia', 'MX': 'Mexico', 'CR': 'Costa Rica', 'BZ': 'Belize', 'AK': 'Alaska',
        'BG': 'Bangladesh', 'PH': 'Philippines', 'CU': 'Cuba', 'CN': 'China', 'MM': 'Myanmar', 'TH': 'Thailand'}
idset = set(ids)
dup_of = {}
for b in ids:
    m = man.get(b, {})
    if m.get('decision') == 'drop' and m.get('reason', '').startswith('duplicate:'):
        t = m['reason'].split(':', 1)[1].split(',')[0].strip()
        if not (t in idset and man.get(t, {}).get('decision') == 'keep'):
            dup_of[b] = t
best = {}
for b, t in dup_of.items():
    d = float(np.nanmedian(M[ids.index(b)]))
    if t not in best or d > best[t][1]:
        best[t] = (b, d)
dup_keep = {b for b, _ in best.values()}


def cat2(bs):
    k, g = cat(bs)
    t = dup_of.get(bs)
    if t and bs in dup_keep:
        if k == 'wolf' and g == 'UNKNOWN':
            g = region.get(t, 'UNKNOWN')
        elif k == 'village' and t.startswith('VILL'):
            g = 'VILLAGE:' + VILL.get(t[4:6], t[4:6])
    return k, g


lab = [cat2(b) for b in ids]
kind = np.array([c for c, _ in lab]); grp = np.array([g for _, g in lab])
keep = np.array([man.get(b, {}).get('decision') == 'keep' or b in dup_keep or kind[i] == 'coyote' for i, b in enumerate(ids)])
log(f'duplicate-dropped genomes counted once: {len(dup_keep)} (of {len(dup_of)} whose original has no depth here)')
project = np.array([proj.get(b, '?').split(',')[0] for b in ids])

# ---- GC per bin --------------------------------------------------------------------------------------------------
gc = np.full(len(keys), np.nan)
want = collections.defaultdict(list)
for i, (c, b) in enumerate(keys): want[c].append((b, i))
seq, name = [], None


def flush(name, seq):
    if name is None or not re.fullmatch(r'chr\d+', name): return
    c = int(name[3:])
    if c not in want: return
    s = b''.join(seq).upper()
    for b, i in want[c]:
        w = s[b * BIN:(b + 1) * BIN]
        at, g_ = w.count(b'A') + w.count(b'T'), w.count(b'G') + w.count(b'C')
        gc[i] = g_ / max(at + g_, 1)


with open(REF, 'rb') as f:
    for l in f:
        if l.startswith(b'>'):
            flush(name, seq); name, seq = l[1:].split()[0].decode(), []
        else:
            seq.append(l.rstrip())
    flush(name, seq)
log('GC done')

# ---- normalise ---------------------------------------------------------------------------------------------------
R = M / np.nanmedian(M, 1, keepdims=True)
strata = np.digitize(gc, np.nanquantile(gc, np.linspace(0, 1, 41)[1:-1]))
for s in np.unique(strata):
    cols = strata == s
    R[:, cols] /= np.nanmedian(R[:, cols], 1, keepdims=True)
pon_set = keep & (kind == 'dog')
pon = np.nanmedian(R[pon_set], 0)
CN = (2 * R / pon).astype(np.float32)
CN[:, ~np.isfinite(pon) | (pon < 0.3)] = np.nan
mad = np.nanmedian(np.abs(CN - 2), 1)
depth = np.nanmedian(M, 1)
good = keep & (mad < 0.25) & (depth >= 3)
log(f'genomes good {good.sum()} / {len(ids)} (MAD < 0.25, median depth >= 3)')
np.savez_compressed(f'{OUT}/cn100k.npz', CN=CN, ids=np.array(ids), chrom=np.array([k[0] for k in keys]),
                    bin=np.array([k[1] for k in keys]), gc=gc, pon=pon, kind=kind, group=grp, good=good)
with open(f'{OUT}/genome_qc.tsv', 'w') as w:
    w.write('biosample\tkind\tgroup\tproject\tmedian_depth\tmad_cn\tgood\n')
    for i, b in enumerate(ids):
        w.write(f'{b}\t{kind[i]}\t{grp[i]}\t{project[i]}\t{depth[i]:.2f}\t{mad[i]:.3f}\t{int(good[i])}\n')

# ---- per-bin group statistics ------------------------------------------------------------------------------------
G = {k: good & (kind == k) for k in ('dog', 'village', 'wolf', 'dingo', 'coyote')}
dogs = good & np.isin(kind, ['dog', 'village'])
mean = {k: np.nanmean(CN[v], 0) for k, v in G.items()}
mdog, mwolf = np.nanmean(CN[dogs], 0), mean['wolf']
se = np.sqrt(np.nanvar(CN[dogs], 0) / dogs.sum() + np.nanvar(CN[G['wolf']], 0) / G['wolf'].sum())
diff = mdog - mwolf
wp = [p for p, n in collections.Counter(project[G['wolf']]).items() if n >= 3]
pm = np.array([np.nanmean(CN[G['wolf'] & (project == p)], 0) for p in wp]).reshape(len(wp), len(keys))
agree = ((np.sign(mdog - pm) == np.sign(diff)) & (np.abs(mdog - pm) >= 0.25)).sum(0)
sig = (np.abs(diff) >= 0.5) & (np.abs(diff) >= 6 * se) & (agree >= 3)
log(f'{len(wp)} wolf projects with >= 3 genomes; differentiated bins {sig.sum()}')
with gzip.open(f'{OUT}/bin_stats.tsv.gz', 'wt') as w:
    w.write('chrom\tstart\tend\tgc\t' + '\t'.join(f'cn_{k}\tdel_{k}\tdup_{k}' for k in G) + '\tdiff_dog_wolf\tse\twolf_projects_agree\tdifferentiated\n')
    for i, (c, b) in enumerate(keys):
        cols = []
        for k, v in G.items():
            x = CN[v, i]; x = x[np.isfinite(x)]
            cols += [f'{np.mean(x):.3f}' if len(x) else 'nan', f'{np.mean(x < 1.4):.3f}' if len(x) else 'nan',
                     f'{np.mean(x > 2.6):.3f}' if len(x) else 'nan']
        w.write(f'chr{c}\t{b * BIN}\t{(b + 1) * BIN}\t{gc[i]:.3f}\t' + '\t'.join(cols) +
                f'\t{diff[i]:.3f}\t{se[i]:.3f}\t{agree[i]}\t{int(sig[i])}\n')

# ---- regions + genes ---------------------------------------------------------------------------------------------
genes = json.load(open(GENES))
reg, cur = [], None
for i, (c, b) in enumerate(keys):
    if sig[i] and cur and cur['chrom'] == c and b == cur['end_bin'] + 1 and np.sign(diff[i]) == cur['sign']:
        cur['end_bin'] = b; cur['idx'].append(i)
    elif sig[i]:
        cur = {'chrom': c, 'start_bin': b, 'end_bin': b, 'sign': np.sign(diff[i]), 'idx': [i]}; reg.append(cur)
    else:
        cur = None
with open(f'{OUT}/dogwolf_regions.tsv', 'w') as w:
    w.write('chrom\tstart\tend\tn_bins\tdirection\tcn_dog\tcn_village\tcn_wolf\tcn_dingo\tcn_coyote\tdiff\tgenes\n')
    for r in reg:
        ix = r['idx']; s, e = r['start_bin'] * BIN, (r['end_bin'] + 1) * BIN
        gs = [g['name'] for g in genes.get(str(r['chrom']), []) if g['end'] > s and g['start'] < e and not g['name'].startswith('ENSCAFG')]
        m = {k: np.nanmean(mean[k][ix]) for k in G}
        w.write(f"chr{r['chrom']}\t{s}\t{e}\t{len(ix)}\t{'dogs higher' if r['sign'] > 0 else 'wolves higher'}\t"
                + '\t'.join(f'{m[k]:.2f}' for k in G) + f'\t{np.nanmean(diff[ix]):.2f}\t{",".join(gs[:25])}\n')
log(f'{len(reg)} differentiated regions')

# ---- wolf-likeness score over differentiated bins ----------------------------------------------------------------
ix = np.flatnonzero(sig)
if len(ix):
    z = (CN[:, ix] - mdog[ix]) / (mwolf[ix] - mdog[ix])
    score = np.nanmean(np.clip(z, -1, 2), 1)
    with open(f'{OUT}/genome_scores.tsv', 'w') as w:
        w.write('biosample\tkind\tgroup\tgood\twolf_like_cnv\n')
        for i, b in enumerate(ids): w.write(f'{b}\t{kind[i]}\t{grp[i]}\t{int(good[i])}\t{score[i]:.3f}\n')
    with open(f'{OUT}/group_scores.tsv', 'w') as w:
        w.write('kind\tgroup\tn\tmean_wolf_like_cnv\tse\n')
        for (k, g_) in sorted({(kind[i], grp[i]) for i in np.flatnonzero(good)}):
            v = score[good & (kind == k) & (grp == g_)]
            if len(v) >= 2: w.write(f'{k}\t{g_}\t{len(v)}\t{v.mean():.3f}\t{v.std(ddof=1) / np.sqrt(len(v)):.3f}\n')
log('CNVANALYZE-DONE')
