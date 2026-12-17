#!/usr/bin/env python3
"""External check of the DAP behaviour components in Darwin's Ark (Morrill 2022).

    da_validate.py TABLE.npz FOLDS.npz META.npz DA_DIR OUT.json [SHRINK=0.6] [NC=5]

1. DAP side: ancestry Q is collapsed onto the 101 Darwin's Ark reference breeds (so both
   cohorts are described in the same breed space; poodle sizes pooled, unmatched ancestry
   dropped and rows renormalised). Items residualised on age/sex/neuter, standardised.
   Ridge Q -> items on all DAP dogs; most-predictable components from out-of-fold
   predictions over the 5 family-aware folds (shrink toward identity as in
   behavior_components.py); structure loadings L on all DAP dogs.
2. Darwin's Ark side: 2,155 genotyped dogs, ancestry = their breedcalls; answers coded so
   higher = more of the behaviour and residualised on age, sex, sterilised.
   Crosswalk DAP item -> DA question(s) (sign). Item proxy = mean of matched z-scores.
   Component proxy = sum_j L_jc * item proxy_j over matched items.
3. Reports r(predicted, observed) in DA for items and components, the same restricted-proxy
   r held out inside DAP (what the crosswalk alone costs), and r with the DA factor scores.
"""
import csv
import json
import sys
from collections import defaultdict

import numpy as np
from scipy.linalg import eigh

TABLE, FOLDS, META, DA, OUT = sys.argv[1:6]
SHRINK = float(sys.argv[6]) if len(sys.argv) > 6 else 0.6
NC = int(sys.argv[7]) if len(sys.argv) > 7 else 5
ALPHA = 10.0
F = f'{DA}/DarwinsArk_20191115_'

# DAP item -> [(DA question id, sign)]; sign +1 = same direction as the DAP item.
XWALK = {
    'db_aggression_level_on_leash_unknown_human': [(48, 1)],
    'db_aggression_level_delivery_workers_at_home': [(48, 1), (38, 1)],
    'db_aggression_level_unknown_human_near_yard': [(38, 1), (48, 1)],
    'db_aggression_level_on_leash_unknown_dog': [(71, 1)],
    'db_aggression_level_unknown_aggressive_dog': [(71, 1)],
    'db_aggression_level_toys_taken_away': [(16, 1)],
    'db_aggression_level_food_taken_away': [(16, 1)],
    'db_aggression_level_approached_while_eating': [(16, 1)],
    'db_aggression_level_familiar_dog_while_eating': [(79, 1)],
    'db_aggression_level_familiar_dog_while_playing': [(79, 1)],
    'db_fear_level_unknown_human_away_from_home': [(46, 1), (12, 1)],
    'db_fear_level_unknown_human_touch': [(41, 1), (37, 1)],
    'db_fear_level_loud_noises': [(86, 1), (90, 1)],
    'db_fear_level_unknown_objects_outside': [(84, 1), (81, -1)],
    'db_fear_level_unknown_dogs': [(77, 1), (74, 1)],
    'db_fear_level_unknown_situations': [(84, 1), (81, -1)],
    'db_fear_level_unknown_aggressive_dog': [(77, 1)],
    'db_fear_level_nails_clipped_at_home': [(83, 1)],
    'db_fear_level_bathed_at_home': [(83, 1)],
    'db_left_alone_restlessness_frequency': [(19, 1), (40, 1)],
    'db_left_alone_barking_frequency': [(19, 1)],
    'db_left_alone_scratching_frequency': [(40, 1)],
    'db_attention_seeking_follows_humans_frequency': [(49, 1), (107, 1)],
    'db_attention_seeking_sits_close_to_humans_frequency': [(49, 1), (107, 1)],
    'db_training_obeys_sit_command_frequency': [(57, 1), (31, -1), (53, 1)],
    'db_training_obeys_stay_command_frequency': [(57, 1), (31, -1), (23, 1)],
    'db_training_distraction_frequency': [(21, -1)],
    'db_chases_birds_frequency': [(24, 1)],
    'db_chases_squirrels_frequency': [(24, 1)],
    'db_escapes_home_or_property_frequency': [(32, 1), (35, 1)],
    'db_chews_inappropriate_objects_frequency': [(30, 1)],
    'db_urinates_in_home_frequency': [(69, 1), (67, 1)],
    'db_urinates_alone_frequency': [(69, 1), (67, 1)],
    'db_defecates_alone_frequency': [(67, 1)],
    'db_hyperactive_frequency': [(6, 1), (13, 1)],
    'db_playful_frequency': [(2, 1), (4, 1)],
    'db_energetic_frequency': [(6, 1), (101, -1)],
    'db_chases_tail_frequency': [(7, 1)],
    'db_excitement_level_before_walk': [(27, 1), (47, 1)],
    'db_excitement_level_before_car_ride': [(27, 1)],
    'pa_activity_level': [(6, 1), (108, -1)],
    'pa_avg_activity_intensity': [(6, 1), (108, -1)],
    'df_appetite': [(62, 1)],
}
NAME_FIX = {'german shepherd dog': ['GERMAN_SHEPHERD'], 'australian cattle dog': ['AUSTRALIAN_CATTLE'],
            'american cocker spaniel': ['COCKER_SPANIEL'],
            'poodle': ['STANDARD_POODLE', 'MINIATURE_POODLE', 'TOY_POODLE'],
            'portuguese water dog': ['PORTUGUESE_WATER'], 'akita': ['AMERICAN_AKITA'], 'papillon': [],
            'bernese mountain dog': ['BERNESE_MOUNTAIN'], 'greater swiss mountain dog': ['GREATER_SWISS_MOUNTAIN'],
            'entlebucher': ['ENTLEBUCHER_MOUNTAIN']}
norm = lambda s: s.upper().replace(' ', '_').replace('-', '_').replace("'", '')


def r_(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 30 else float('nan')


# ── Darwin's Ark ancestry + breed space ─────────────────────────────────────
calls = defaultdict(dict)
for x in csv.DictReader(open(F + 'breedcalls.csv')):
    calls[int(x['dog'])][x['breed']] = float(x['pct'])
da_breeds = sorted({b for d in calls.values() for b in d})
t = np.load(TABLE, allow_pickle=True)
cols = [str(c) for c in t['breeds']]
cidx = {c: i for i, c in enumerate(cols)}
M = np.zeros((len(cols), len(da_breeds)))           # DAP column -> DA breed
for j, b in enumerate(da_breeds):
    for c in NAME_FIX.get(b, [norm(b)]):
        if c in cidx:
            M[cidx[c], j] = 1
print(f'{len(da_breeds)} DA breeds; mapped to {int(M.sum())} DAP columns', flush=True)


def renorm(Q):
    s = Q.sum(1, keepdims=True)
    return Q / np.maximum(s, 0.2), s.ravel()


# ── DAP fit ──────────────────────────────────────────────────────────────────
sel = np.load(META)['sel']
fold = np.load(FOLDS)['fold']
Y0 = t['Y'][sel].astype(np.float64)
items = [str(x) for x in t['items']]
n, p = Y0.shape
male, neut, age = t['male'][sel], t['neutered'][sel], t['age'][sel]
C = np.column_stack([np.ones(n), age, age ** 2, male, neut, male * neut])
Qd, cover = renorm(t['Q'][sel].astype(np.float64) @ M)
print(f'DAP ancestry covered by the DA breed set: median {np.median(cover):.2f}', flush=True)


def prep(Y0, C, mask):
    out = np.zeros_like(Y0)
    for j in range(Y0.shape[1]):
        y = Y0[:, j]; ok = mask & np.isfinite(y)
        b, *_ = np.linalg.lstsq(C[ok], y[ok], rcond=None)
        r = y - C @ b; mu, sd = r[ok].mean(), r[ok].std() + 1e-9
        out[:, j] = np.where(np.isfinite(r), (r - mu) / sd, 0.0)
    return out


def ridge(Xtr, Ytr, alpha=ALPHA):
    xm, ym = Xtr.mean(0), Ytr.mean(0); Xc = Xtr - xm
    B = np.linalg.solve(Xc.T @ Xc + alpha * np.eye(Xtr.shape[1]), Xc.T @ (Ytr - ym))
    return lambda X: (X - xm) @ B + ym


Y = prep(Y0, C, np.ones(n, bool))
O = np.zeros_like(Y)                     # out-of-fold predictions (family-aware folds)
for k in range(5):
    tr = fold != k
    O[~tr] = ridge(Qd[tr], Y[tr])(Qd[~tr])
S0 = np.cov(Y.T)
Sxy = (O - O.mean(0)).T @ (Y - Y.mean(0)) / (n - 1); Sxy = (Sxy + Sxy.T) / 2
Syy = (1 - SHRINK) * S0 + SHRINK * np.mean(np.diag(S0)) * np.eye(p)
lam, V = eigh(Sxy, Syy)
W = V[:, ::-1][:, :NC]
Sc = Y @ W
L = np.array([[np.corrcoef(Y[:, j], Sc[:, c])[0, 1] for c in range(NC)] for j in range(p)])
sg = np.sign(L[np.abs(L).argmax(0), np.arange(NC)]); W *= sg; L *= sg
mapped = np.array([it in XWALK for it in items])

# held-out DAP reference: full component and crosswalk-restricted proxy
dap = {'item_r': {}, 'comp_r': [], 'comp_r_restricted': []}
for c in range(NC):
    dap['comp_r'].append(r_(O @ W[:, c], Y @ W[:, c]))
    dap['comp_r_restricted'].append(r_(O @ W[:, c], Y[:, mapped] @ L[mapped, c]))
for j in np.where(mapped)[0]:
    dap['item_r'][items[j]] = r_(O[:, j], Y[:, j])
final = ridge(Qd, Y)

# ── Darwin's Ark answers ─────────────────────────────────────────────────────
qmeta = {int(x['id']): x['negative'] for x in csv.DictReader(open(F + 'questions.csv')) if x['id'].isdigit()}
dogs = {int(x['id']): x for x in csv.DictReader(open(F + 'dogs.csv'))}
da_ids = sorted(calls)
pos = {d: i for i, d in enumerate(da_ids)}
need = sorted({q for v in XWALK.values() for q, _ in v})
qpos = {q: i for i, q in enumerate(need)}
A = np.full((len(da_ids), len(need)), np.nan)
agey = np.full(len(da_ids), np.nan)
for x in csv.DictReader(open(F + 'answers.csv')):
    d = int(x['dog'])
    if d not in pos:
        continue
    q = int(x['question'])
    if q in qpos and x['answer'] not in ('NA', ''):
        v = float(x['answer'])
        A[pos[d], qpos[q]] = -v if qmeta.get(q) == 'agree' else v     # higher = more of the behaviour
        if x['age_years'] not in ('NA', ''):
            agey[pos[d]] = float(x['age_years'])
sexm = np.array([dogs.get(d, {}).get('sex') == 'male' for d in da_ids], float)
ster = np.array([dogs.get(d, {}).get('sterilized') == 'yes' for d in da_ids], float)
agey = np.where(np.isfinite(agey), agey, np.nanmedian(agey))
Cd = np.column_stack([np.ones(len(da_ids)), agey, agey ** 2, sexm, ster, sexm * ster])
Az = np.full_like(A, np.nan)
for j in range(A.shape[1]):
    a = A[:, j]; ok = np.isfinite(a)
    b, *_ = np.linalg.lstsq(Cd[ok], a[ok], rcond=None)
    r = a - Cd @ b
    Az[:, j] = (r - np.nanmean(r[ok])) / (np.nanstd(r[ok]) + 1e-9)
proxy = np.full((len(da_ids), p), np.nan)
for j, it in enumerate(items):
    if it in XWALK:
        proxy[:, j] = np.nanmean(np.column_stack([s * Az[:, qpos[q]] for q, s in XWALK[it]]), 1)
Qa = np.zeros((len(da_ids), len(da_breeds)))
bpos = {b: i for i, b in enumerate(da_breeds)}
for d, bb in calls.items():
    for b, v in bb.items():
        Qa[pos[d], bpos[b]] = v
# drop DA breeds with no DAP column (papillon) before renormalising, as on the DAP side
Qa[:, M.sum(0) == 0] = 0
Qa, _ = renorm(Qa)
Yhat = final(Qa)

ext = {'n': len(da_ids), 'item_r': {}, 'comp_r': []}
for j in np.where(mapped)[0]:
    ext['item_r'][items[j]] = r_(Yhat[:, j], proxy[:, j])
P = np.where(np.isfinite(proxy[:, mapped]), proxy[:, mapped], 0)
for c in range(NC):
    ext['comp_r'].append(r_(Yhat @ W[:, c], P @ L[mapped, c]))

# DA factor scores (Morrill 2022 factors 1-8)
fac = defaultdict(dict)
for x in csv.DictReader(open(F + 'factor_scores.csv')):
    d = int(x['dog'])
    if d in pos and x['score'] not in ('NA', ''):
        fac[int(x['factor'])][pos[d]] = float(x['score'])
fnames = {int(x['factor']): x.get('name', '') for x in csv.DictReader(open(F + 'factors.csv'))} if True else {}
ext['factor_r'] = {}
for f in range(1, 9):
    v = np.full(len(da_ids), np.nan)
    for i, s in fac[f].items():
        v[i] = s
    ext['factor_r'][f'{f}'] = [round(r_(Yhat @ W[:, c], v), 3) for c in range(NC)]

short = [x.replace('db_', '').replace('_frequency', '').replace('_level', '') for x in items]
out = {'shrink': SHRINK, 'dap': dap, 'external': ext, 'items': items,
       'loadings': L.round(3).tolist(), 'weights': W.round(5).tolist(), 'da_breeds': da_breeds}
json.dump(out, open(OUT, 'w'), indent=1)

print(f'\nDAP held-out (Q collapsed to DA breeds) vs Darwin\'s Ark external, {ext["n"]} dogs')
print('component  DAP-full  DAP-restricted  DA-external | top loadings')
for c in range(NC):
    o = np.argsort(-np.abs(L[:, c]))[:5]
    print(f'C{c + 1}        {dap["comp_r"][c]:+.3f}    {dap["comp_r_restricted"][c]:+.3f}          {ext["comp_r"][c]:+.3f}     | '
          + '; '.join(f'{short[j]} {L[j, c]:+.2f}' for j in o))
ir = sorted(((ext['item_r'][k], dap['item_r'][k], k) for k in ext['item_r']), reverse=True)
print('\nitems (DA-external, DAP held-out):')
for e, d_, k in ir:
    print(f'  {e:+.3f}  {d_:+.3f}  {k}')
print('\nr(predicted component, DA factor score):')
for f, v in ext['factor_r'].items():
    print(f'  factor {f}: ' + ' '.join(f'{x:+.3f}' for x in v))
