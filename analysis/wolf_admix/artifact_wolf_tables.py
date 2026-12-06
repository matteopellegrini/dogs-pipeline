#!/usr/bin/env python3
"""Tables for the "Wolf ancestry in dogs" section of the genotype-PCA artifact.

    artifact_wolf_tables.py WORK_DIR META.tsv NAMES.json OUT_DIR [QPADM_PREFIX]

WORK_DIR holds s1204.wolf.tsv, s1204c.groups.tsv, b1204.f4.tsv, n1204d.nnls_region.tsv.
Writes OUT_DIR/wolf_groups.csv, breed_wolf_f4.csv (long: breed x wolf group), breed_wolf.csv (one row per breed),
wolf_flags.csv (wolves carrying dog DNA). With QPADM_PREFIX, breed_wolf.csv also carries the qpAdm columns.
No customer data: only public reference genomes (Dog10K breeds, archive wolves).
"""
import json, os, sys
import pandas as pd

W, META, NAMES, OUT = sys.argv[1:5]
QP = sys.argv[5] if len(sys.argv) > 5 else ''
ORDER = ['IBERIA', 'ITALY', 'SICILY', 'GREECE', 'E_EUROPE', 'SCANDINAVIA', 'FINLAND', 'RUSSIA', 'MIDDLE_EAST', 'IRAN',
         'PAKISTAN', 'INDIA', 'HIMALAYAN', 'C_ASIA', 'CHINA', 'JAPAN', 'CANADA', 'USA', 'EASTERN_WOLF']
GNAME = {'IBERIA': 'Iberia', 'ITALY': 'Italy', 'SICILY': 'Sicily', 'GREECE': 'Greece', 'E_EUROPE': 'Eastern Europe',
         'SCANDINAVIA': 'Scandinavia', 'FINLAND': 'Finland', 'RUSSIA': 'Russia', 'MIDDLE_EAST': 'Middle East',
         'IRAN': 'Iran', 'PAKISTAN': 'Pakistan', 'INDIA': 'India', 'HIMALAYAN': 'Himalaya', 'C_ASIA': 'Central Asia',
         'CHINA': 'China', 'JAPAN': 'Japan', 'CANADA': 'Canada', 'USA': 'USA', 'EASTERN_WOLF': 'Eastern wolf',
         'DINGO': 'Dingo'}
REGION = {g: r for r, gs in [('Europe', ORDER[:8]), ('Southwest Asia', ORDER[8:10]), ('South Asia', ORDER[10:13]),
                             ('Central Asia', ORDER[13:14]), ('East Asia', ORDER[14:16]), ('North America', ORDER[16:])]
          for g in gs}
names = json.load(open(NAMES))


def bname(code):
    v = names.get(code, code)
    if isinstance(v, dict):
        v = v.get('breed') or v.get('name') or code
    v = str(v)
    if v.startswith('VILLAGE_'):
        return 'Village dogs, ' + v[8:].replace('_', ' ')
    return v.replace('_', ' ').title().replace("'S", "'s")


# wolf groups
g = pd.read_csv(f'{W}/s1204c.groups.tsv', sep='\t')
g = g[g.group.isin(ORDER + ['DINGO'])].copy()
g['name'] = g.group.map(GNAME); g['region'] = g.group.map(REGION).fillna('Dog (control)')
g['order'] = g.group.map({k: i for i, k in enumerate(ORDER + ['DINGO'])})
g = g.sort_values('order')[['group', 'name', 'region', 'n', 'a_vs_all', 'se', 'Z']]
g.round(4).to_csv(f'{OUT}/wolf_groups.csv', index=False)

# breed x wolf-group f4, relative to the breed's mean over the 19 groups (x 1e-5)
f = pd.read_csv(f'{W}/b1204.f4.tsv', sep='\t')
f = f[f.wgroup.isin(ORDER) & (f.n_dogs >= 3)].copy()
f['rel'] = (f.value - f.groupby('breed').value.transform('mean')) * 1e5
f['se'] = f.se * 1e5
f['name'] = f.breed.map(bname); f['wolf_group'] = f.wgroup.map(GNAME)
f[['breed', 'name', 'n_dogs', 'wgroup', 'wolf_group', 'rel', 'se']].round(2).to_csv(f'{OUT}/breed_wolf_f4.csv', index=False)

# one row per breed
z = f.assign(z=f.rel / f.se).groupby('breed').z.agg(lambda s: s.abs().max()).rename('max_rel_z')
top = f.sort_values('rel', ascending=False).groupby('breed').head(1).set_index('breed')
n = pd.read_csv(f'{W}/n1204d.nnls_region.tsv', sep='\t').set_index('target')
b = pd.DataFrame({'breed': top.index, 'name': top.name.values, 'n_dogs': top.n_dogs.values,
                  'top_wolf_group': top.wolf_group.values, 'top_rel': top.rel.round(1).values})
b = b.merge(z.round(1), left_on='breed', right_index=True)
raw = pd.read_csv(f'{W}/b1204.f4.tsv', sep='\t')
raw = raw[raw.wgroup.isin(ORDER)].groupby('breed')
b['wolf_sharing'] = b.breed.map(raw.value.mean() * 1e5).round(2)         # mean f4 over the 19 groups, x 1e-5
b['wolf_sharing_z'] = b.breed.map(raw.Z.mean()).round(1)
for c, s in [('nnls_total', 'total_extra'), ('nnls_se', 'total_se'), ('nnls_europe', 'Europe'),
             ('nnls_sw_asia', 'SW Asia'), ('nnls_s_asia', 'South Asia'), ('nnls_c_asia', 'Central Asia'),
             ('nnls_e_asia', 'East Asia'), ('nnls_n_america', 'North America'), ('nnls_p', 'p_fit')]:
    b[c] = b.breed.map(n[s]).round(4 if c != 'nnls_p' else 6)
if QP:
    q = pd.read_csv(f'{QP}.qpadm_best.tsv', sep='\t').set_index('target')
    b['qp_p_1way'] = b.breed.map(q.p_1way)
    b['qp_best'] = b.breed.map(q.best_wolf).map(GNAME)
    b['qp_weight'] = b.breed.map(q.weight).round(4)
    b['qp_se'] = b.breed.map(q.se).round(4)
    b['qp_p_best'] = b.breed.map(q.p_best)
    b['qp_fitting'] = b.breed.map(q.iloc[:, -1]).fillna('').map(lambda s: ', '.join(GNAME.get(x, x) for x in s.split(',') if x))
b.sort_values('wolf_sharing', ascending=False).to_csv(f'{OUT}/breed_wolf.csv', index=False)

# wolves carrying dog DNA (first-pass screen, Eurasian groups; North American values are coyote artefacts)
w = pd.read_csv(f'{W}/s1204.wolf.tsv', sep='\t')
m = pd.read_csv(META, sep='\t').set_index('id')
ov = set(l.split('\t')[0] for l in open(f'{W}/overrides_clean_1204.tsv') if l.strip() and not l.startswith(('#', 'id\t')))
dogs5 = {'SAMN27591373': 'Mongolian dog', 'SAMN27591378': 'Tibetan Mastiff', 'SAMN28746011': 'Dog, India',
         'SAMN28746013': 'Dog, India', 'SAMN28746014': 'Dog, India'}
w = w[~w.group.isin(['DINGO', 'COYOTE', 'CANADA', 'USA', 'EASTERN_WOLF', 'MEXICAN', 'GREENLAND', 'REDWOLF_CL'])]
w = w[(w.id.isin(ov)) | ((w.a_grp >= 0.04) & (w.Z_grp >= 3))].copy()
w['country'] = w.id.map(m.country).fillna('')
w['archive_label'] = w.id.map(m.label).fillna('')
w['dog_share'] = w.a_grp.clip(lower=0).round(3)                    # extra dog DNA vs its own group
w['vs_all_wolves'] = w.a_all.round(3)
w['call'] = ['Dog (archived as wolf): ' + dogs5[i] if i in dogs5 else
             'Wolf-dog hybrid' if s >= 0.25 else 'Wolf with some dog ancestry' for i, s in zip(w.id, w.dog_share)]
w['in_groups'] = ['no' if i in ov else 'yes' for i in w.id]
w = w.sort_values('dog_share', ascending=False)
w[['id', 'country', 'archive_label', 'dog_share', 'a_grp_se', 'Z_grp', 'vs_all_wolves', 'call', 'in_groups']].rename(
    columns={'a_grp_se': 'se', 'Z_grp': 'Z'}).to_csv(f'{OUT}/wolf_flags.csv', index=False)
print(len(g), len(f), len(b), len(w))
