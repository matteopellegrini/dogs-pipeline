#!/usr/bin/env python3
"""Full-set breed x wolf-group table for the PCA artifact: every Dog10K group (any size) plus the SRA breed-panel labels.

    artifact_wolf_all.py DOG10K_F4.tsv SRA_F4.tsv NAMES.json OUT_DIR

Inputs are breed_f4.py outputs (breed, n_dogs, wgroup, value, se, Z, sites). Writes OUT_DIR/breed_wolf_all.csv, one row
per (source, breed) plus one 'Combined' row per breed (inverse-variance pool of its Dog10K and SRA rows): rel_<k>/se_<k> for the 19 wolf groups (k = column index in ORDER), relative to the breed's mean over
the 19 groups, x 1e-5, plus top group and max |Z|. Also prints the Dog10K-vs-SRA agreement for breeds in both.
"""
import json, sys
import numpy as np
import pandas as pd

D10, SRA, NAMES, OUT = sys.argv[1:5]
ORDER = ['IBERIA', 'ITALY', 'SICILY', 'GREECE', 'E_EUROPE', 'SCANDINAVIA', 'FINLAND', 'RUSSIA', 'MIDDLE_EAST', 'IRAN',
         'PAKISTAN', 'INDIA', 'HIMALAYAN', 'C_ASIA', 'CHINA', 'JAPAN', 'CANADA', 'USA', 'EASTERN_WOLF']
GNAME = dict(zip(ORDER, ['Iberia', 'Italy', 'Sicily', 'Greece', 'Eastern Europe', 'Scandinavia', 'Finland', 'Russia',
                         'Middle East', 'Iran', 'Pakistan', 'India', 'Himalaya', 'Central Asia', 'China', 'Japan',
                         'Canada', 'USA', 'Eastern wolf']))
names = json.load(open(NAMES))


def pretty(v):
    v = str(v)
    if v.startswith('VILLAGE_'):
        return 'Village dogs, ' + v[8:].replace('_', ' ')
    return v.replace('_', ' ').title().replace("'S", "'s")


def table(path, src):
    f = pd.read_csv(path, sep='\t', keep_default_na=False)
    f = f[f.wgroup.isin(ORDER) & (f.breed != '')].copy()
    f['rel'] = (f.value - f.groupby('breed').value.transform('mean')) * 1e5
    f['se'] = f.se * 1e5
    rel = f.pivot(index='breed', columns='wgroup', values='rel')[ORDER]
    se = f.pivot(index='breed', columns='wgroup', values='se')[ORDER]
    n = f.groupby('breed').n_dogs.first()
    out = pd.DataFrame(index=rel.index)
    out['src'] = src
    out['code'] = rel.index
    raw = [names.get(b, b) if src == 'Dog10K' else b for b in rel.index]
    raw = [v.get('breed') or v.get('name') if isinstance(v, dict) else v for v in raw]
    out['breed_key'] = [str(v).upper() for v in raw]
    out['name'] = [pretty(v) for v in raw]
    out['n_dogs'] = n.reindex(rel.index).astype(int)
    z = (rel / se).abs()
    out['top_wolf_group'] = rel.idxmax(1).map(GNAME)
    out['top_rel'] = rel.max(1).round(1)
    out['max_rel_z'] = z.max(1).round(1)
    for k, g in enumerate(ORDER):
        out[f'r{k}'] = rel[g].round(1)
        out[f's{k}'] = se[g].round(1)
    return out.reset_index(drop=True), rel


a, ra = table(D10, 'Dog10K')
b, rb = table(SRA, 'SRA')
both = pd.concat([a, b], ignore_index=True)
# a single SRA dog gives one allele per site, too few for a breed frequency: those rows carry no estimate
scols = [f's{k}' for k in range(len(ORDER))]
empty = ~(both[scols].astype(float) > 0).any(axis=1)
print(f'dropping {int(empty.sum())} rows without an estimate ({", ".join(sorted(set(both.src[empty])))})')
both = both[~empty].reset_index(drop=True)


def pooled(t):
    """One row per breed from all its Dog10K and SRA rows: inverse-variance average of each wolf-group value. The two
    datasets hold different dogs and each was compared with dogs from its own calling pipeline, so the estimates are
    independent; pooling the statistics (not the allele counts) keeps the two pipelines from mixing in the reference."""
    t = t.sort_values(['src', 'n_dogs'], ascending=[True, False])
    o = {'src': 'Combined', 'code': t.breed_key.iloc[0], 'breed_key': t.breed_key.iloc[0], 'name': t.name.iloc[0],
         'n_dogs': int(t.n_dogs.sum()), 'n_d10k': int(t.n_dogs[t.src == 'Dog10K'].sum()), 'n_sra': int(t.n_dogs[t.src == 'SRA'].sum())}
    rel, se = [], []
    for k in range(len(ORDER)):
        v, s = t[f'r{k}'].astype(float).values, t[f's{k}'].astype(float).values
        ok = np.isfinite(v) & np.isfinite(s) & (s > 0)
        w = 1 / s[ok] ** 2
        rel.append(float((w * v[ok]).sum() / w.sum()) if ok.any() else np.nan)
        se.append(float(1 / np.sqrt(w.sum())) if ok.any() else np.nan)
    rel, se = np.array(rel), np.array(se)
    o['top_wolf_group'] = GNAME[ORDER[int(np.nanargmax(rel))]]
    o['top_rel'] = round(float(np.nanmax(rel)), 1)
    o['max_rel_z'] = round(float(np.nanmax(np.abs(rel / se))), 1)
    for k in range(len(ORDER)):
        o[f'r{k}'] = round(rel[k], 1); o[f's{k}'] = round(se[k], 1)
    return o


comb = pd.DataFrame([pooled(t) for _, t in both.groupby('breed_key')])
both['n_d10k'] = np.where(both.src == 'Dog10K', both.n_dogs, 0)
both['n_sra'] = np.where(both.src == 'SRA', both.n_dogs, 0)
allr = pd.concat([comb, both], ignore_index=True)
allr.insert(0, 'key', allr.src + ':' + allr.code)
allr = allr.rename(columns={'breed_key': 'bkey'}).sort_values(['name', 'src']).reset_index(drop=True)
allr.to_csv(f'{OUT}/breed_wolf_all.csv', index=False)
nb = int(((comb.n_d10k > 0) & (comb.n_sra > 0)).sum())
print(f'{len(comb)} combined breeds ({nb} in both datasets) + {len(a)} Dog10K + {len(b)} SRA rows -> {OUT}/breed_wolf_all.csv')

# agreement between the two sources for the same breed (>= 10 dogs in each)
top1 = lambda t: t.sort_values('n_dogs', ascending=False).drop_duplicates('breed_key').set_index('breed_key')
ka, kb = top1(a), top1(b)
common = [k for k in ka.index.intersection(kb.index) if ka.loc[k, 'n_dogs'] >= 10 and kb.loc[k, 'n_dogs'] >= 10]
cols = [f'r{k}' for k in range(len(ORDER))]
rs = []
for k in common:
    x, y = ka.loc[k, cols].astype(float).values, kb.loc[k, cols].astype(float).values
    rs.append((k, int(ka.loc[k, 'n_dogs']), int(kb.loc[k, 'n_dogs']), np.corrcoef(x, y)[0, 1], ka.loc[k, 'top_wolf_group'], kb.loc[k, 'top_wolf_group'],
               ka.loc[k, 'max_rel_z'], kb.loc[k, 'max_rel_z']))
r = pd.DataFrame(rs, columns=['breed', 'n_d10k', 'n_sra', 'r', 'top_d10k', 'top_sra', 'z_d10k', 'z_sra']).sort_values('r')
print(f'{len(r)} breeds in both with >=10 dogs; median r {r.r.median():.2f}; same top group {np.mean(r.top_d10k == r.top_sra):.0%}')
strong = r[(r.z_d10k >= 4) & (r.z_sra >= 4)]
print(f'  of those with |Z|>=4 in both ({len(strong)}): median r {strong.r.median():.2f}; same top {np.mean(strong.top_d10k == strong.top_sra):.0%}')
pd.set_option('display.width', 200)
print(r.to_string(index=False, float_format=lambda v: f'{v:.2f}'))
