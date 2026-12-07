#!/usr/bin/env python3
"""Quick look: copy number of the Japanese wolves (failed step-1 QC: museum DNA, noisy depth) at the dog-wolf regions.

    japan_quicklook.py STEP1_DIR OUT.tsv

For each region: each Japanese wolf's mean CN over the region's bins, the group mean, and reference means
(good wolves, Western breed dogs, East Asian village dogs, Arctic dogs, dingoes, coyotes). Noise yardstick per
Japanese genome: the SD of its mean CN over 2,000 random sets of the same number of bins elsewhere in the
genome (same-chromosome-run blocks), so a region value is judged against that genome's own depth noise.
Position = (CN_japan - CN_dog) / (CN_wolf - CN_dog): 0 = like dogs, 1 = like wolves.
"""
import csv, sys
import numpy as np

S1, OUT = sys.argv[1:3]
z = np.load(f'{S1}/cn100k.npz', allow_pickle=True)
ids = [str(x) for x in z['ids']]; CN = z['CN']
chrom = np.array([f'chr{x}' for x in z['chrom']]); bstart = z['bin'].astype(np.int64) * 100_000
qc = {r['biosample']: r for r in csv.DictReader(open(f'{S1}/genome_qc.tsv'), delimiter='\t')}
kind = np.array([qc[i]['kind'] for i in ids]); grp = np.array([qc[i]['group'] for i in ids])
good = np.array([qc[i]['good'] == '1' for i in ids])
jp = np.flatnonzero(grp == 'JAPAN')
EAST = {'VILLAGE:China', 'VILLAGE_China', 'VILLAGE:Mongolia', 'VILLAGE:Cambodia'}
ref = {'wolves': good & (kind == 'wolf') & (grp != 'JAPAN'),
       'dogs_west': good & (kind == 'dog') & ~np.isin(grp, ['ALASKAN_MALAMUTE', 'GREENLAND', 'SIBERIAN_HUSKY', 'SAMOYED']),
       'east_village': good & np.isin(grp, list(EAST)),
       'arctic': good & np.isin(grp, ['ALASKAN_MALAMUTE', 'GREENLAND']),
       'dingo': good & (kind == 'dingo'), 'coyote': good & (kind == 'coyote')}
regions = list(csv.DictReader(open(f'{S1}/dogwolf_regions.tsv'), delimiter='\t'))
rng = np.random.default_rng(1)
okbins = np.flatnonzero(np.isfinite(CN[jp]).all(0))
print('Japanese wolves:', ', '.join(f"{ids[j]} (depth {qc[ids[j]]['median_depth']}, noise {qc[ids[j]]['mad_cn']})" for j in jp))
rows = []
for r in regions:
    sel = np.flatnonzero((chrom == r['chrom']) & (bstart >= int(r['start'])) & (bstart < int(r['end'])))
    nb = len(sel)
    x = np.nanmean(CN[np.ix_(jp, sel)], 1)                       # per Japanese genome
    # noise: random runs of nb consecutive bins
    starts = rng.choice(okbins[:-nb] if nb > 1 else okbins, 2000)
    null = np.stack([np.nanmean(CN[np.ix_(jp, np.arange(s, s + nb))], 1) for s in starts], 1)
    sd = np.nanstd(null, 1)
    refm = {k: float(np.nanmean(np.nanmean(CN[np.ix_(np.flatnonzero(v), sel)], 1))) for k, v in ref.items()}
    gm = float(np.nanmean(x)); gse = float(np.sqrt(np.nansum(sd ** 2)) / np.isfinite(x).sum())
    pos = (gm - refm['dogs_west']) / (refm['wolves'] - refm['dogs_west'])
    name = f"{r['chrom']}:{int(r['start']) / 1e6:.1f}-{int(r['end']) / 1e6:.1f}" + (f" {r['genes']}" if r['genes'] else '')
    rows.append((name, r['direction'], nb, gm, gse, pos, refm, x, sd))
with open(OUT, 'w') as w:
    w.write('region\tdirection\tbins\tjapan_mean\tjapan_se\tposition_0dog_1wolf\t' + '\t'.join(ref) + '\t' +
            '\t'.join(ids[j] for j in jp) + '\n')
    for name, d, nb, gm, gse, pos, refm, x, sd in rows:
        w.write(f'{name}\t{d}\t{nb}\t{gm:.2f}\t{gse:.2f}\t{pos:.2f}\t' + '\t'.join(f'{refm[k]:.2f}' for k in ref) + '\t' +
                '\t'.join(f'{a:.2f}±{b:.2f}' for a, b in zip(x, sd)) + '\n')
        print(f'{name:30s} {d:13s} Japan {gm:4.2f}±{gse:.2f}  pos {pos:5.2f} | wolves {refm["wolves"]:.2f} West {refm["dogs_west"]:.2f}'
              f' East {refm["east_village"]:.2f} Arctic {refm["arctic"]:.2f} dingo {refm["dingo"]:.2f} coyote {refm["coyote"]:.2f}'
              f' | per genome ' + ' '.join(f'{a:.1f}' for a in x))
print('JAPAN-QUICKLOOK-DONE')
