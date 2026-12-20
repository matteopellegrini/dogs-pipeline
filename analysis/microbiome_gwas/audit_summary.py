#!/usr/bin/env python3
"""Summarise the report-site bacterial-read audit.

    audit_summary.py SITES.tsv META.json AUDITDIR OUT.tsv

Per reported site, across dogs with a BAM and a microbiome profile:
  depth ratio = MAPQ>=20 reads at the site / dog's genome mean depth
  rho_mic     = Spearman(depth ratio, log10 microbial read fraction)
  rho_taxon   = strongest Spearman(depth ratio, log10 abundance) over species with >=10% prevalence
  foreign_q20 = share of the caller's reads (MAPQ>=20) that look foreign (>=4 mismatches or >=20 bp clip)
  alt_foreign = share of ALT-supporting caller reads that are foreign; dogs_alt_foreign = dogs whose
                ALT evidence includes a foreign read (possible false carrier)
  ref_foreign_dogs_alt = dogs that also have a clean ALT read but whose REF evidence includes >=2 foreign
                reads (possible carrier diluted toward clear)
Flag: EXPOSED  = depth tracks bacteria (|rho| >= 0.3) AND >= 20% foreign caller reads,
                 or ALT evidence foreign in >= 3 dogs with >= 30% of all ALT reads foreign
      WATCH    = |rho| >= 0.15 or foreign_q20 >= 0.2 or dogs_alt_foreign >= 1
      CLEAN    = otherwise
"""
import sys, json, glob, numpy as np
from scipy.stats import rankdata

SITES, META, AD, OUT = sys.argv[1:5]
hdr = open(SITES).readline().rstrip('\n').split('\t')
ix = {k: i for i, k in enumerate(hdr)}
rows = [l.rstrip('\n').split('\t') for l in open(SITES)][1:]
meta = json.load(open(META))

dogs, res = [], []
for f in sorted(glob.glob(f'{AD}/audit_*.npz')):
    z = np.load(f)
    for d, o, r in zip(z['dogs'], z['ok'], z['res']):
        if o and str(d) in meta:
            dogs.append(str(d)); res.append(r)
res = np.array(res).astype(float)  # dogs x sites x 10
n, S = res.shape[:2]
gd = np.array([float(meta[d].get('genome_mean_depth') or np.nan) for d in dogs])
tot = np.array([float(meta[d].get('total_reads_after_qc') or np.nan) for d in dogs])
mapd = np.array([float(meta[d].get('reads_mapped') or np.nan) for d in dogs])
micf = np.log10(np.clip((tot - mapd) / tot, 1e-4, 1))
sp = {}
for i, d in enumerate(dogs):
    for k, v in (meta[d].get('species') or {}).items():
        sp.setdefault(k, np.zeros(n))[i] = float(v)
taxa = [k for k, v in sp.items() if (v > 0).mean() >= 0.10]
T = np.array([sp[k] for k in taxa])
for j in range(len(T)):
    nz = T[j][T[j] > 0]
    T[j] = np.log10(np.where(T[j] > 0, T[j], nz.min() / 2))
good = np.isfinite(gd) & (gd > 0) & np.isfinite(micf)
print(f'dogs audited with meta: {n}; usable: {good.sum()}; taxa >=10% prevalence: {len(taxa)}')


def rk(v):
    return (rankdata(v) - (len(v) + 1) / 2) / np.sqrt(((rankdata(v) - (len(v) + 1) / 2) ** 2).sum())


Rmic = rk(micf[good])
RT = np.array([rk(t[good]) for t in T])
out = []
for s in range(S):
    r = res[good, s, :]
    dr = r[:, 1] / gd[good]
    if np.ptp(dr) == 0:
        rho_mic, rho_t, tname = 0.0, 0.0, ''
    else:
        R = rk(dr)
        rho_mic = float(R @ Rmic)
        rt = RT @ R
        j = int(np.argmax(np.abs(rt))); rho_t, tname = float(rt[j]), taxa[j]
    nq = r[:, 1].sum(); fq = r[:, 3].sum() / max(nq, 1)
    fa = r[:, 2].sum() / max(r[:, 0].sum(), 1)
    alt, altf = r[:, 5].sum(), r[:, 7].sum()
    dogs_altf = int((r[:, 7] > 0).sum())
    dogs_alt = int((r[:, 5] > 0).sum())
    dil = int(((r[:, 5] - r[:, 7] > 0) & (r[:, 6] >= 2)).sum())
    rho = max(abs(rho_mic), abs(rho_t))
    altfrac = altf / alt if alt else 0.0
    if (rho >= 0.3 and fq >= 0.2) or (dogs_altf >= 3 and altfrac >= 0.3):
        flag = 'EXPOSED'
    elif rho >= 0.15 or fq >= 0.2 or dogs_altf >= 1:
        flag = 'WATCH'
    else:
        flag = 'CLEAN'
    x = rows[s]
    out.append([x[ix['site_id']], x[ix['gene']], x[ix['condition']], x[ix['report_class']], x[ix['kind']],
                x[ix['chrom']], x[ix['pos']], x[ix['ref']], x[ix['alt']],
                int((r[:, 1] > 0).sum()), f'{np.mean(dr):.2f}', f'{np.percentile(dr, 95):.2f}', f'{np.max(dr):.1f}',
                f'{fq:.3f}', f'{fa:.3f}', f'{rho_mic:+.3f}', f'{rho_t:+.3f}', tname.split('|')[-1],
                int(alt), int(altf), f'{altfrac:.2f}', dogs_alt, dogs_altf, dil, flag])
cols = ['site_id', 'gene', 'condition', 'report_class', 'kind', 'chrom', 'pos', 'ref', 'alt', 'dogs_with_reads',
        'depth_ratio_mean', 'depth_ratio_p95', 'depth_ratio_max', 'foreign_q20', 'foreign_all', 'rho_mic',
        'rho_taxon', 'taxon', 'alt_reads', 'alt_foreign_reads', 'alt_foreign_frac', 'dogs_with_alt',
        'dogs_alt_foreign', 'dogs_carrier_diluted', 'flag']
order = {'EXPOSED': 0, 'WATCH': 1, 'CLEAN': 2}
out.sort(key=lambda o: (order[o[-1]], -max(abs(float(o[15])), abs(float(o[16])))))
with open(OUT, 'w') as f:
    f.write('\t'.join(cols) + '\n')
    for o in out:
        f.write('\t'.join(map(str, o)) + '\n')
from collections import Counter
c = Counter(o[-1] for o in out)
print('flags:', dict(c))
for o in out[:25]:
    print('\t'.join(map(str, [o[0], o[1], o[2][:40], o[3], o[4], f'{o[5]}:{o[6]}', o[11], o[13], o[15], o[16],
                              o[17][:30], o[18], o[19], o[22], o[23], o[24]])))
