#!/usr/bin/env python3
"""Do the dog-wolf CNV regions survive sample quality and study? (step-1 regions, good genomes only)

    region_quality_check.py STEP1_DIR OUT.tsv

Per region, four checks:
  1. Quality tracking: Spearman rho of region CN vs per-genome noise (mad_cn) and vs log depth, within wolves and
     within dogs separately. A region that tracks noise in BOTH species is artefact-prone.
  2. Quality-adjusted difference: least squares CN ~ wolf + mad_cn + log(depth) over dogs+wolves; the wolf coefficient
     next to the raw dog-wolf difference. A real difference barely moves.
  3. Same-study contrast: in projects that sequenced >= 3 good dogs AND >= 3 good wolves (same lab, same library
     prep), the wolf-minus-dog difference per project. A real difference keeps its sign inside each project.
  4. Spike propensity: share of all genomes with region CN >= 5 (depth pile-ups), and whether spikers are noisy.
Also: median instead of mean (heavy tails), and the share of the wolf-dog difference left after dropping the most
extreme 5% of wolves.
"""
import csv, sys, collections
import numpy as np

S1, OUT = sys.argv[1:3]
z = np.load(f'{S1}/cn100k.npz', allow_pickle=True)
ids = [str(x) for x in z['ids']]; CN = z['CN']
chrom = np.array([(str(x) if str(x).startswith('chr') else f'chr{x}') for x in z['chrom']])
bstart = z['bin'].astype(np.int64) * 100_000
qc = {r['biosample']: r for r in csv.DictReader(open(f'{S1}/genome_qc.tsv'), delimiter='\t')}
kind = np.array([qc[i]['kind'] for i in ids]); grp = np.array([qc[i]['group'] for i in ids])
proj = np.array([qc[i]['project'] for i in ids])
good = np.array([qc[i]['good'] == '1' for i in ids])
mad = np.array([float(qc[i]['mad_cn']) for i in ids]); ldep = np.log(np.array([float(qc[i]['median_depth']) for i in ids]))
W = good & (kind == 'wolf') & (grp != 'JAPAN'); D = good & (kind == 'dog')
regions = list(csv.DictReader(open(f'{S1}/dogwolf_regions.tsv'), delimiter='\t'))


def rank(a):
    r = np.empty(len(a)); r[np.argsort(a, kind='stable')] = np.arange(len(a)); return r


def spear(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10: return np.nan
    return float(np.corrcoef(rank(x[ok]), rank(y[ok]))[0, 1])


# projects with both species
pc = collections.Counter(proj[W]); pd_ = collections.Counter(proj[D])
both = sorted(p for p in pc if pc[p] >= 3 and pd_.get(p, 0) >= 3)
print(f'good wolves {W.sum()}, good dogs {D.sum()}; projects with >=3 dogs and >=3 wolves: '
      + ', '.join(f'{p} ({pd_[p]} dogs, {pc[p]} wolves)' for p in both))
cols = ['region', 'direction', 'raw_diff_w_minus_d', 'median_diff', 'trim5_diff', 'adj_diff', 'rho_wolf_mad', 'rho_wolf_depth',
        'rho_dog_mad', 'rho_dog_depth', 'same_study_diffs', 'same_study_sign_agree', 'spike_share_all', 'spike_share_wolf',
        'spike_share_dog', 'spiker_mad_vs_rest', 'verdict']
rows = []
for k, r in enumerate(regions, 1):
    sel = np.flatnonzero((chrom == r['chrom']) & (bstart >= int(r['start'])) & (bstart < int(r['end'])))
    x = np.nanmean(CN[:, sel], 1)
    xw, xd = x[W], x[D]
    raw = np.nanmean(xw) - np.nanmean(xd)
    med = np.nanmedian(xw) - np.nanmedian(xd)
    hi = np.nanpercentile(xw, 97.5); lo = np.nanpercentile(xw, 2.5)
    trim = np.nanmean(xw[(xw >= lo) & (xw <= hi)]) - np.nanmean(xd)
    m = (W | D) & np.isfinite(x)
    X = np.column_stack([np.ones(m.sum()), W[m].astype(float), mad[m], ldep[m]])
    beta = np.linalg.lstsq(X, x[m], rcond=None)[0]
    rw_m, rw_d = spear(xw, mad[W]), spear(xw, ldep[W]); rd_m, rd_d = spear(xd, mad[D]), spear(xd, ldep[D])
    ss = [(p, np.nanmean(x[W & (proj == p)]) - np.nanmean(x[D & (proj == p)])) for p in both]
    agree = sum(np.sign(d) == np.sign(raw) for _, d in ss)
    allg = good & np.isfinite(x)
    spk = allg & (x >= 5)
    spk_mad = (np.nanmedian(mad[spk]) / np.nanmedian(mad[allg & ~spk])) if spk.sum() >= 3 else np.nan
    flags = []
    if abs(beta[1]) < 0.5 * abs(raw): flags.append('shrinks after quality adjustment')
    if np.sign(med) != np.sign(raw) or abs(med) < 0.3: flags.append('median difference small')
    if abs(trim) < 0.5 * abs(raw): flags.append('driven by extreme wolves')
    if max(abs(rd_m), abs(rw_m)) >= 0.3: flags.append('tracks noise')
    if ss and agree < len(ss): flags.append(f'sign flips in {len(ss) - agree}/{len(ss)} same-study contrasts')
    if spk.sum() / allg.sum() >= 0.005: flags.append('spike-prone')
    verdict = 'robust' if not flags else '; '.join(flags)
    name = f"R{k} {r['chrom']}:{int(r['start']) / 1e6:.1f}-{int(r['end']) / 1e6:.1f}" + (f" {r['genes']}" if r['genes'] else '')
    row = [name, r['direction'], f'{raw:.2f}', f'{med:.2f}', f'{trim:.2f}', f'{beta[1]:.2f}', f'{rw_m:.2f}', f'{rw_d:.2f}',
           f'{rd_m:.2f}', f'{rd_d:.2f}', ' '.join(f'{p}:{d:+.2f}' for p, d in ss), f'{agree}/{len(ss)}',
           f'{spk.sum() / allg.sum():.4f}', f'{(spk & W).sum() / W.sum():.4f}', f'{(spk & D).sum() / D.sum():.4f}',
           f'{spk_mad:.2f}', verdict]
    rows.append(row)
    print(f'{name:28s} raw {raw:+.2f} med {med:+.2f} trim {trim:+.2f} adj {beta[1]:+.2f} | rho W mad {rw_m:+.2f} dep {rw_d:+.2f}'
          f' D mad {rd_m:+.2f} dep {rd_d:+.2f} | same-study {agree}/{len(ss)} '
          + ' '.join(f'{d:+.2f}' for _, d in ss) + f' | spikes {spk.sum()} (W {(spk & W).sum()} D {(spk & D).sum()})'
          f' spiker mad x{spk_mad:.2f} | {verdict}')
with open(OUT, 'w') as w:
    w.write('\t'.join(cols) + '\n')
    for row in rows: w.write('\t'.join(row) + '\n')
print('REGION-QC-DONE')
