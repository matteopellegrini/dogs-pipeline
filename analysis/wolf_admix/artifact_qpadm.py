#!/usr/bin/env python3
"""Multi-pole qpAdm results (breed_qpadm_poles.py *.qkp_best.tsv) as one table for the PCA artifact.

    artifact_qpadm.py BREED_WOLF_ALL.csv OUT.csv RUN:RIGHTS:PATH [RUN:RIGHTS:PATH ...]

RUN names the set of dog sources (e.g. p4, p6, p7), RIGHTS is 'full' (every wolf group as a reference) or 'lean'
(the 7 reference wolf groups). Names come from the Dog10K rows of breed_wolf_all.csv. Writes one row per
(run, rights, target) with the verdict, the best dog-only model and the best dog + wolf model, in display form.
"""
import re, sys
import pandas as pd

ALL, OUT = sys.argv[1:3]
SOURCES = {'WEST': 'Western breeds', 'EAST': 'East Asian village dogs', 'GSD': 'German Shepherd line',
           'SWASIA': 'SW Asian village dogs', 'ARCTIC': 'Arctic dogs', 'AFRICA': 'African village dogs', 'DINGO': 'Dingoes'}
WOLF = {'IBERIA': 'Iberia', 'ITALY': 'Italy', 'SICILY': 'Sicily', 'GREECE': 'Greece', 'E_EUROPE': 'Eastern Europe',
        'SCANDINAVIA': 'Scandinavia', 'FINLAND': 'Finland', 'RUSSIA': 'Russia', 'MIDDLE_EAST': 'Middle East', 'IRAN': 'Iran',
        'PAKISTAN': 'Pakistan', 'INDIA': 'India', 'HIMALAYAN': 'Himalaya', 'C_ASIA': 'Central Asia', 'CHINA': 'China',
        'JAPAN': 'Japan', 'CANADA': 'Canada', 'USA': 'USA', 'EASTERN_WOLF': 'Eastern wolf', 'GREENLAND': 'Greenland'}
a = pd.read_csv(ALL, keep_default_na=False)
name = dict(zip(a[a.src == 'Dog10K'].code, a[a.src == 'Dog10K'].name))
name['DINGO'] = 'Dingo (public genomes)'


def weights(s):
    """'WEST=0.12(0.03);EAST=0.88(0.03)' -> 'Western breeds 12% ± 6 · East Asian village dogs 88% ± 6' (±2 se),
    biggest first; also whether any share is far outside 0-100% (below -30% or above 130%), which marks a model that passes
    its tests only because its shares are too uncertain to reject, so is not credible."""
    out, odd = [], False
    for k, w, se in re.findall(r'(\w+)=(-?[\d.]+)\(([\d.]+)\)', s or ''):
        w, se = float(w), float(se)
        odd |= w < -0.3 or w > 1.3
        out.append((w, f'{SOURCES.get(k, k)} {w * 100:.0f}%' + (f' ± {2 * se * 100:.0f}' if se > 0 else '')))
    return ' · '.join(t for _, t in sorted(out, key=lambda x: -x[0])), int(odd)


rows = []
for spec in sys.argv[3:]:
    run, rights, path = spec.split(':', 2)
    d = pd.read_csv(path, sep='\t', keep_default_na=False)
    for _, r in d.iterrows():
        dw, dneg = weights(r.best_dog_weights)
        ww, wneg = weights(r.wolf_model_dog_weights)
        rows.append({'key': f'{run}:{rights}:{r.target}', 'run': run, 'rights': rights, 'code': r.target,
                     'name': name.get(r.target, r.target), 'n_dogs': int(r.n), 'source_of': SOURCES.get(r.pole, ''),
                     'verdict': {'no': 'Dogs only', 'yes': 'Needs wolf', 'unresolved': 'Unresolved'}[r.needs_wolf],
                     'dog_model': dw, 'dog_odd': dneg, 'p_dog': float(r.p_best_dog),
                     'wolf_group': WOLF.get(r.best_wolf, r.best_wolf), 'wolf_share': float(r.wolf_w), 'wolf_se': float(r.wolf_se),
                     'wolf_dogs': ww, 'wolf_odd': wneg, 'p_wolf': float(r.p_best_wolf),
                     'fitting_wolves': ', '.join(WOLF.get(w, w) for w in filter(None, str(r.fitting_wolves).split(',')))})
o = pd.DataFrame(rows)
o.to_csv(OUT, index=False)
print(o.groupby(['run', 'rights']).verdict.value_counts().unstack(fill_value=0).to_string())
