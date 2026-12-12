#!/usr/bin/env python3
"""Step 2a: gene and 10 kb copy number from the step-2 1 kb depth (sra_sv/<BS>.depth1k.tsv.gz), dogs vs wolves.

Unlike step 1 (panel-site depth, MAPQ >= 30), this uses ALL reads (MAPQ >= 0), so genes present in extra copies that
the reference holds once or a few times (AMY2B, other multi-copy families) show their real copy number: reads from
every copy pile onto the reference copies.

Per genome: depth per 1 kb bin = summed per-base depth / bin length; GC correction = median depth of "good" autosomal
bins (N < 1%, >= 90% of reads MAPQ >= 20) at the same GC percent; CN = 2 x depth / that median (2 = two copies, like
the median genome). Stored as float16 in OUT/cn1k.f16 (genomes x bins, row order OUT/genomes.tsv).
Cohort: per-bin median CN per category (OUT/bin_median.npz: also the high/low-copy mask for te_merge.py), gene CN
(mean over the gene's bins), 10 kb windows; dog vs wolf medians, Mann-Whitney p, coyote/dingo/Japanese-wolf medians,
and a leave-one-wolf-project-out check for the strongest differences. Only autosomes are tested (chrX CN depends
on sex). Positive control: AMY2B (canFam4 chr6:47,375,000-47,390,500; dogs carry 2-30 copies, wolves ~2).
Genomes with noisy depth (MAD of good-bin 1 kb CN > MAXMAD = 0.35; ~0.24 is the counting-noise floor at 10x) are kept in cn1k but left out of all cohort statistics.

  gene_cn.py SV_DIR SV_GENOMES STEP1_QC PROJ_CSV BINS_BED REF_FA GENES_JSON STEP1_REGIONS OUT_DIR
"""
import gzip, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import sv_labels

SV, GEN, S1, PROJ, BED, REF, GENES, S1REG, OUT = sys.argv[1:10]
os.makedirs(OUT, exist_ok=True)
log = lambda *a: print(*a, file=sys.stderr, flush=True)
MAXMAD, AMY = 0.35, ('chr6', 47_375_000, 47_390_500)
AUTO = {f'chr{i}' for i in range(1, 39)}

bed = pd.read_csv(BED, sep='\t', header=None, names=['c', 's', 'e'], dtype={'c': str, 's': np.int64, 'e': np.int64})
chrom, bstart, bend = bed.c.values, bed.s.values, bed.e.values
B = len(bed)
blen = (bend - bstart).astype(np.float64)
auto = np.isin(chrom, list(AUTO))
cidx = {}
for c in pd.unique(chrom):
    w = np.flatnonzero(chrom == c)
    cidx[c] = (w[0], w[-1] + 1)
log(f'{B} bins')

# ---- GC + N per bin (cached) ----------------------------------------------------------------------------------------
gcf = f'{OUT}/gc1k.npz'
if not os.path.exists(gcf):
    import pysam
    fa = pysam.FastaFile(REF)
    gc, nf = np.zeros(B), np.zeros(B)
    for c, (a, b) in cidx.items():
        s = np.frombuffer(fa.fetch(c).upper().encode(), np.uint8)
        g = np.concatenate([[0], np.cumsum((s == 71) | (s == 67))])
        n = np.concatenate([[0], np.cumsum(s == 78)])
        st, en = bstart[a:b], np.minimum(bend[a:b], len(s))
        L = np.maximum(en - st, 1)
        nn = n[en] - n[st]
        gc[a:b] = (g[en] - g[st]) / np.maximum(L - nn, 1)
        nf[a:b] = nn / L
    np.savez(gcf, gc=gc, nf=nf)
z = np.load(gcf)
gc, nf = z['gc'], z['nf']
gcp = np.clip(np.round(gc * 100), 0, 100).astype(np.int16)

# ---- per-genome CN --------------------------------------------------------------------------------------------------
meta = sv_labels.load(GEN, S1, PROJ, SV)
ids = [b for b in meta if os.path.exists(f'{SV}/{b}.depth1k.tsv.gz') and os.path.exists(f'{SV}/{b}.done')]
G = len(ids)
cnf = f'{OUT}/cn1k.f16'
qcf = f'{OUT}/genomes.tsv'
done = {}
if os.path.exists(qcf):
    q = pd.read_csv(qcf, sep='\t')
    if list(q.biosample) == ids and os.path.exists(cnf):
        done = {r.biosample: r for r in q.itertuples()}
cn = np.memmap(cnf, np.float16, 'r+' if done else 'w+', shape=(G, B))
qc = []
for i, bs in enumerate(ids):
    if bs in done:
        r = done[bs]
        qc.append((r.median_depth, r.mad_cn, r.x_cn))
        continue
    d = pd.read_csv(f'{SV}/{bs}.depth1k.tsv.gz', sep='\t', header=None, usecols=[3, 4, 6]).values
    if len(d) != B:
        log(f'{bs}: {len(d)} rows != {B}; skipped'); qc.append((np.nan, np.nan, np.nan)); cn[i] = np.nan; continue
    dp, n0, n20 = d[:, 0] / blen, d[:, 1], d[:, 2]
    good = auto & (nf < 0.01) & (n0 > 0) & (n20 >= 0.9 * n0)
    exp = np.full(101, np.nan)
    for p in range(101):
        m = good & (gcp == p)
        if m.sum() >= 500:
            exp[p] = np.median(dp[m])
    ok = np.flatnonzero(~np.isnan(exp))
    exp = np.interp(np.arange(101), ok, exp[ok])          # GC values with too few bins: nearest neighbours
    c = 2 * dp / exp[gcp]
    c[nf > 0.5] = np.nan
    cn[i] = np.clip(c, 0, 1000).astype(np.float16)
    gm = c[good]
    mad = float(np.median(np.abs(gm - np.median(gm))))
    xm = (chrom == 'chrX') & (nf < 0.01) & (n0 > 0) & (n20 >= 0.9 * n0)
    qc.append((float(np.median(dp[good])), mad, float(np.median(c[xm]))))
    if i % 25 == 0:
        log(f'{i}/{G} {bs} depth {qc[-1][0]:.1f} mad {mad:.3f}')
cn.flush()
with open(qcf, 'w') as w:
    w.write('biosample\tkind\tgroup\tproject\tmedian_depth\tmad_cn\tx_cn\n')
    for bs, (dpm, mad, x) in zip(ids, qc):
        m = meta[bs]
        w.write(f"{bs}\t{m['kind']}\t{m['group']}\t{m['project']}\t{dpm:.2f}\t{mad:.4f}\t{x:.3f}\n")
kind = np.array([meta[b]['kind'] for b in ids])
cat = np.array([sv_labels.category(k) for k in kind])
grp = np.array([meta[b]['group'] for b in ids])
prj = np.array([meta[b]['project'] for b in ids])
mad = np.array([q[1] for q in qc])
use = mad <= MAXMAD
log(f'{use.sum()}/{G} genomes pass MAD <= {MAXMAD}; by category:',
    {k: int(((cat == k) & use).sum()) for k in np.unique(cat)})
CATS = ['DOG', 'WOLF', 'DINGO', 'COYOTE', 'JP_WOLF', 'WOLFDOG']
sel = {k: np.flatnonzero((cat == k) & use) for k in CATS}

# ---- per-bin cohort medians (blocks) --------------------------------------------------------------------------------
bm = {k: np.full(B, np.nan, np.float32) for k in CATS}
step = 200_000
for a in range(0, B, step):
    blk = np.asarray(cn[:, a:a + step], np.float32)
    for k in CATS:
        if len(sel[k]):
            bm[k][a:a + step] = np.nanmedian(blk[sel[k]], axis=0)
np.savez_compressed(f'{OUT}/bin_median.npz', chrom=chrom, start=bstart, **bm)
log('bin medians written')

# ---- genes + 10 kb windows ------------------------------------------------------------------------------------------
genes = json.load(open(GENES))
grow, gval, wrow, wval = [], [], [], []
for c, (a, b) in cidx.items():
    if c not in AUTO:
        continue
    blk = np.asarray(cn[:, a:b], np.float32)                       # genomes x bins of this chromosome
    v = np.nan_to_num(blk); k = (~np.isnan(blk)).astype(np.float32)
    cs = np.concatenate([np.zeros((G, 1)), np.cumsum(v, 1)], 1)
    ck = np.concatenate([np.zeros((G, 1)), np.cumsum(k, 1)], 1)
    nb = b - a
    for g in genes.get(c[3:], []):
        s, e = g['start'] // 1000, min((g['end'] - 1) // 1000 + 1, nb)
        if e <= s:
            continue
        kk = ck[:, e] - ck[:, s]
        if np.median(kk) < 0.5 * (e - s):
            continue
        grow.append((g['name'], c, g['start'], g['end'], e - s))
        gval.append(((cs[:, e] - cs[:, s]) / np.maximum(kk, 1)).astype(np.float32))
    for s in range(0, nb - 9, 10):
        kk = ck[:, s + 10] - ck[:, s]
        if np.median(kk) < 8:
            continue
        wrow.append((c, int(bstart[a + s]), int(bstart[a + s]) + 10_000))
        wval.append(((cs[:, s + 10] - cs[:, s]) / np.maximum(kk, 1)).astype(np.float32))
GV, WV = np.array(gval), np.array(wval)
log(f'{len(grow)} genes, {len(wrow)} 10 kb windows')
np.savez_compressed(f'{OUT}/gene_cn.npz', cn=GV.astype(np.float16), genes=np.array([r[0] for r in grow]), ids=np.array(ids))


def compare(V, rows, cols, label):
    D, W = V[:, sel['DOG']], V[:, sel['WOLF']]
    md, mw = np.nanmedian(D, 1), np.nanmedian(W, 1)
    p = mannwhitneyu(np.nan_to_num(D, nan=2.0), np.nan_to_num(W, nan=2.0), axis=1).pvalue
    diff = mw - md
    other = {k: np.nanmedian(V[:, sel[k]], 1) if len(sel[k]) else np.full(len(V), np.nan) for k in CATS[2:]}
    fd = np.mean(D >= 2.5, 1)                           # share of dogs with a clear gain
    fw = np.mean(W >= 2.5, 1)
    # leave one wolf project out (projects with >= 3 usable wolves), for the strongest differences
    loo = np.full(len(V), np.nan)
    wp = prj[sel['WOLF']]
    big = [q for q in np.unique(wp) if (wp == q).sum() >= 3]
    top = np.flatnonzero((np.abs(diff) >= 0.5) & (p < 1e-6))
    for t in top:
        vals = [np.nanmedian(W[t, wp != q]) - md[t] for q in big]
        loo[t] = min(vals, key=abs) if np.sign(min(vals, key=abs)) == np.sign(diff[t]) else 0.0
    df = pd.DataFrame(rows, columns=cols)
    df['cn_dog'], df['cn_wolf'] = md.round(2), mw.round(2)
    for k in CATS[2:]:
        df[f'cn_{k.lower()}'] = other[k].round(2)
    df['diff_wolf_minus_dog'], df['p'], df['loo_min_diff'] = diff.round(2), p, np.round(loo, 2)
    df['dogs_cn_ge_2.5'], df['wolves_cn_ge_2.5'] = fd.round(3), fw.round(3)
    df.sort_values('p').to_csv(f'{OUT}/{label}.tsv.gz', sep='\t', index=False, compression='gzip')
    return df


gdf = compare(GV, grow, ['gene', 'chrom', 'start', 'end', 'n_bins'], 'gene_cn_dogwolf')
wdf = compare(WV, wrow, ['chrom', 'start', 'end'], 'win10k_dogwolf')

# ---- AMY2B positive control -----------------------------------------------------------------------------------------
a0 = cidx[AMY[0]][0]
s, e = a0 + AMY[1] // 1000, a0 + (AMY[2] - 1) // 1000 + 1
amy = np.nanmean(np.asarray(cn[:, s:e], np.float32), 1)
pd.DataFrame({'biosample': ids, 'kind': kind, 'group': grp, 'use': use.astype(int), 'amy2b_cn': amy.round(2)}) \
    .to_csv(f'{OUT}/amy2b.tsv', sep='\t', index=False)

# ---- summary --------------------------------------------------------------------------------------------------------
L = []
L.append(f'genomes {G}, usable {use.sum()} (MAD <= {MAXMAD}): ' +
         ', '.join(f'{k} {len(sel[k])}' for k in CATS))
L.append('\nAMY2B copy number (2 = two copies), median [IQR] by kind (usable genomes):')
for k in ['dog', 'village', 'dingo', 'wolf', 'jp_wolf', 'wolfdog', 'coyote']:
    v = amy[(kind == k) & use]
    if len(v):
        L.append(f'  {k:8s} n={len(v):3d}  {np.median(v):5.2f} [{np.percentile(v, 25):.2f}-{np.percentile(v, 75):.2f}]')
L.append('  by dog breed / village group (median):')
bb = pd.DataFrame({'g': grp, 'k': kind, 'a': amy, 'u': use})
bb = bb[bb.u & bb.k.isin(['dog', 'village'])].groupby('g').a.agg(['median', 'size']).sort_values('median')
L.append('   ' + '; '.join(f'{g} {r["median"]:.1f} (n={int(r["size"])})' for g, r in bb.iterrows()))
for lab, df in (('genes', gdf), ('10 kb windows', wdf)):
    sig = df[(df.p < 1e-6) & (df.diff_wolf_minus_dog.abs() >= 0.5)]
    rob = sig[sig.loo_min_diff.abs() >= 0.5]
    L.append(f'\n{lab}: {len(df)} tested; |wolf-dog| >= 0.5 copies and p < 1e-6: {len(sig)} '
             f'(dog higher {int((sig.diff_wolf_minus_dog < 0).sum())}, wolf higher {int((sig.diff_wolf_minus_dog > 0).sum())}); '
             f'still >= 0.5 with any one wolf project left out: {len(rob)}')
    show = rob.reindex(rob.diff_wolf_minus_dog.abs().sort_values(ascending=False).index).head(25)
    L.append(show.drop(columns=['p']).to_string(index=False))
# step-1 regions seen with all reads
if os.path.exists(S1REG):
    r1 = pd.read_csv(S1REG, sep='\t')
    L.append('\nStep-1 dog-wolf regions (100 kb, MAPQ>=30 panel depth) re-measured here (mean of their 10 kb windows):')
    for r in r1.itertuples():
        m = (wdf.chrom == r.chrom) & (wdf.start >= r.start) & (wdf.end <= r.end)
        if m.any():
            L.append(f'  {r.chrom}:{r.start/1e6:.1f}-{r.end/1e6:.1f} step1 {r.direction} dog {r.cn_dog} wolf {r.cn_wolf} | '
                     f'step2 dog {wdf[m].cn_dog.mean():.2f} wolf {wdf[m].cn_wolf.mean():.2f} '
                     f'coyote {wdf[m].cn_coyote.mean():.2f}')
open(f'{OUT}/summary.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
