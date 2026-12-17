#!/usr/bin/env python3
"""Write reference_json/behavior_dims_model.json: behaviour DIMENSIONS for the Behavior Tendencies tab.

    export_dimensions.py TABLE.npz FOLDS.npz META.npz OUT_JSON [SHRINK=0.6]

A dimension is a weighted combination of the 45 owner-survey items, chosen to be as
predictable from breed ancestry as possible (most-predictable components, see
behavior_components.py; shrink 0.6). Items are residualised on age, age^2, sex, neuter and
sex x neuter, then z-scored. Held-out accuracy is fully nested over the 5 family-aware folds:
the weights, the ridge and the calibration never see the test fold.

Shipped model, per dimension, in the same form as behavior_dap_model.json so stage 11 scores
it with the same arithmetic:
    s = intercept + male*m + sum_g p_g * group_dev[g]    (composition pooled to groups, normalised)
    chance_above = 100 / (1 + exp(-(cal_a + cal_b * s)))
plus the item weights (so owners' answers could be scored), structure loadings and the
breeds that lean furthest each way (purebreds with >= 25 dogs, model prediction).
"""
import datetime
import json
import sys

import numpy as np
from scipy.linalg import eigh

TABLE, FOLDS, META, OUT = sys.argv[1:5]
SHRINK = float(sys.argv[5]) if len(sys.argv) > 5 else 0.6
LAM, NC, MIN_PURE = 10.0, 4, 25
POOL = {'STANDARD_POODLE': 'POODLE', 'MINIATURE_POODLE': 'POODLE', 'TOY_POODLE': 'POODLE'}

# Display spec, in component order (C1..C4 of the ancestry fit). 'anchor' fixes the sign:
# the anchor item must load positively on the shipped (display) direction.
SPEC = [
    ('house_manners', 'db_training_obeys_sit_command_frequency',
     'House manners & obedience',
     'Reliably house-trained, even when left alone, and responds to sit and stay.',
     'have better house manners', 'House-trained and obedient', 'More accidents, less obedient'),
    ('watchdog_reactivity', 'db_aggression_level_delivery_workers_at_home',
     'Watchdog reactivity',
     'Reacts to delivery people, strangers near home and unfamiliar dogs; also tends to be high-energy.',
     'are more reactive', 'Quick to react', 'Easy-going with strangers and dogs'),
    ('roaming_chase', 'db_escapes_home_or_property_frequency',
     'Roaming & chase drive',
     'Chases squirrels and birds, slips out of the yard, pulls on the lead and is easily distracted.',
     'have more roaming and chase drive', 'Strong urge to roam and chase', 'Stays close, little chase drive'),
    ('energy_people', 'db_energetic_frequency',
     'Energy & people focus',
     'Energetic and playful, follows their people around and likes to sit close.',
     'are more energetic and people-focused', 'Busy and people-focused', 'Calmer and more independent'),
]
SHORT = {
    'db_training_obeys_sit_command_frequency': 'obeys sit', 'db_training_obeys_stay_command_frequency': 'obeys stay',
    'db_urinates_alone_frequency': 'urinates when alone', 'db_defecates_alone_frequency': 'defecates when alone',
    'db_urinates_in_home_frequency': 'urinates indoors', 'db_fear_level_unknown_human_touch': 'fear of a stranger’s touch',
}

t = np.load(TABLE, allow_pickle=True)
sel = np.load(META)['sel']
fold = np.load(FOLDS)['fold']
items = [str(x) for x in t['items']]
br = [str(b) for b in t['breeds']]
groups = sorted(set(POOL.get(b, b) for b in br))
gi = {g: i for i, g in enumerate(groups)}
Q0 = t['Q'][sel].astype(np.float64)
Q0 /= Q0.sum(1, keepdims=True)
Q = np.zeros((len(Q0), len(groups)))
for j, b in enumerate(br):
    Q[:, gi[POOL.get(b, b)]] += Q0[:, j]
male = t['male'][sel].astype(float)
neut, age = t['neutered'][sel].astype(float), t['age'][sel].astype(float)
mixed = t['mixed'][sel].astype(bool)
Y0 = t['Y'][sel].astype(np.float64)
n, p = Y0.shape
C = np.column_stack([np.ones(n), age, age ** 2, male, neut, male * neut])

Y = np.zeros_like(Y0)
for j in range(p):
    y = Y0[:, j]; ok = np.isfinite(y)
    b, *_ = np.linalg.lstsq(C[ok], y[ok], rcond=None)
    r = y - C @ b
    Y[:, j] = np.where(ok, (r - r[ok].mean()) / r[ok].std(), 0.0)


def design(idx):
    return np.column_stack([np.ones(len(idx)), Q[idx], male[idx]])


def fit(A, Yt):
    R = np.zeros(A.shape[1]); R[1:1 + Q.shape[1]] = LAM
    return np.linalg.solve(A.T @ A + np.diag(R), A.T @ Yt)


def mpc(idx):
    """Most-predictable component weights from inner out-of-fold predictions on idx."""
    O = np.zeros((len(idx), p))
    f = fold[idx]
    for k in np.unique(f):
        tr, te = f != k, f == k
        O[te] = design(idx[te]) @ fit(design(idx[tr]), Y[idx[tr]])
    Yi = Y[idx]
    S0 = np.cov(Yi.T)
    Sxy = (O - O.mean(0)).T @ (Yi - Yi.mean(0)) / (len(idx) - 1)
    Sxy = (Sxy + Sxy.T) / 2
    Syy = (1 - SHRINK) * S0 + SHRINK * np.mean(np.diag(S0)) * np.eye(p)
    _, V = eigh(Sxy, Syy)
    return V[:, ::-1][:, :NC]


def loadings(W, idx):
    S = Y[idx] @ W
    return np.array([[np.corrcoef(Y[idx, j], S[:, c])[0, 1] for c in range(W.shape[1])] for j in range(p)])


def logistic(x, z, iters=50):
    X = np.column_stack([np.ones_like(x), x]); w = np.zeros(2)
    for _ in range(iters):
        q = 1 / (1 + np.exp(-X @ w))
        w += np.linalg.solve(X.T @ (X * (q * (1 - q))[:, None]) + 1e-9 * np.eye(2), X.T @ (z - q))
    return w


# Final weights on all dogs, oriented by the display anchors.
allidx = np.arange(n)
W = mpc(allidx)
L = loadings(W, allidx)
for c, (_, anchor, *_r) in enumerate(SPEC):
    if L[items.index(anchor), c] < 0:
        W[:, c] *= -1; L[:, c] *= -1
sd = (Y @ W).std(0)
W /= sd                                     # dimension score = Y @ W has sd 1 in the cohort
T = Y @ W

# Nested held-out: weights + ridge from the training folds only; signs aligned to the final W.
oof = np.zeros((n, NC)); truth = np.zeros((n, NC))
for k in range(5):
    tr, te = np.where(fold != k)[0], np.where(fold == k)[0]
    Wk = mpc(tr)
    Lk = loadings(Wk, tr)
    for c in range(NC):
        if np.dot(Lk[:, c], L[:, c]) < 0:
            Wk[:, c] *= -1
    Wk /= (Y[tr] @ Wk).std(0)
    B = fit(design(tr), Y[tr] @ Wk)
    oof[te] = design(te) @ B
    truth[te] = Y[te] @ Wk
r_all = [float(np.corrcoef(oof[:, c], truth[:, c])[0, 1]) for c in range(NC)]
r_mix = [float(np.corrcoef(oof[mixed, c], truth[mixed, c])[0, 1]) for c in range(NC)]
r_pure = [float(np.corrcoef(oof[~mixed, c], truth[~mixed, c])[0, 1]) for c in range(NC)]
tucker = []

B = fit(design(allidx), T)                  # shipped ridge
pure = (Q.max(1) > 0.85)
model = {'model': 'DAP_behavior_dimensions_v1', 'built': datetime.date.today().isoformat(),
         'groups': groups, 'pool': POOL, 'shrink': SHRINK, 'lambda': LAM,
         'source': 'US pet-dog owner survey (45 behaviour items scored 0-4), genotyped dogs >= 1 y',
         'method': ('Owner answers to 45 behaviour questions, adjusted for age, sex and neuter status, are '
                    'combined into a few dimensions chosen to be as predictable from breed ancestry as '
                    'possible. A ridge regression on breed composition (poodle sizes pooled) predicts each '
                    'dimension, and a logistic calibration on held-out predictions turns it into the chance a '
                    'dog with this ancestry is above the average dog. Accuracy is measured on related-dog-'
                    'aware held-out folds.'),
         'items': items, 'dimensions': {}}
print(f"{'dimension':<22} {'r':>5} {'mixed':>6} {'pure':>5} | calibration by OOF quintile (pred%/obs%) | 5-95% range")
for c, (key, anchor, display, blurb, phrase, hi_lab, lo_lab) in enumerate(SPEC):
    y = truth[:, c]
    above = (y > 0).astype(float)
    ca, cb = logistic(oof[:, c], above)
    pc = 1 / (1 + np.exp(-(ca + cb * oof[:, c])))
    qs = np.quantile(oof[:, c], [0, .2, .4, .6, .8, 1])
    cal = []
    for lo, hi in zip(qs[:-1], qs[1:]):
        s_ = (oof[:, c] >= lo) & (oof[:, c] <= hi)
        cal.append(f'{100 * pc[s_].mean():.0f}/{100 * above[s_].mean():.0f}')
    # breed examples: model prediction for a purebred female-average (male = 0.5) dog
    cnt = np.array([(Q[pure, g] > 0.85).sum() for g in range(len(groups))])
    s_breed = B[0, c] + 0.5 * B[-1, c] + B[1:-1, c]
    chance_breed = 100 / (1 + np.exp(-(ca + cb * s_breed)))
    ok = np.where(cnt >= MIN_PURE)[0]
    o = ok[np.argsort(-chance_breed[ok])]
    NAMES = {'BERNESE_MOUNTAIN': 'Bernese Mountain Dog', 'GREATER_SWISS_MOUNTAIN': 'Greater Swiss Mountain Dog',
             'PORTUGUESE_WATER': 'Portuguese Water Dog', 'AUSTRALIAN_CATTLE': 'Australian Cattle Dog',
             'ENTLEBUCHER_MOUNTAIN': 'Entlebucher Mountain Dog', 'SHIH_TZU': 'Shih Tzu'}
    nice = lambda g: NAMES.get(groups[g], groups[g].replace('_', ' ').title())
    top = [(nice(g), round(float(chance_breed[g]))) for g in o[:4]]
    bot = [(nice(g), round(float(chance_breed[g]))) for g in o[::-1][:4]]
    ordr = np.argsort(-np.abs(L[:, c]))[:6]
    model['dimensions'][key] = {
        'display': display, 'blurb': blurb, 'phrase': phrase, 'high_label': hi_lab, 'low_label': lo_lab,
        'weights': [round(float(x), 6) for x in W[:, c]],
        'loadings': [round(float(x), 3) for x in L[:, c]],
        'top_items': [[items[j], round(float(L[j, c]), 2)] for j in ordr],
        'intercept': round(float(B[0, c]), 6), 'male': round(float(B[-1, c]), 6),
        'group_dev': [round(float(x), 5) for x in B[1:-1, c]],
        'cal_a': round(float(ca), 5), 'cal_b': round(float(cb), 5),
        'base_rate_above': round(float(above.mean()), 4),
        'cv_r': round(r_all[c], 3), 'cv_r_mixed': round(r_mix[c], 3), 'cv_r_pure': round(r_pure[c], 3),
        'n_dogs': int(n), 'breeds_high': top, 'breeds_low': bot,
    }
    lo5, hi95 = np.percentile(pc * 100, [5, 95])
    print(f'{key:<22} {r_all[c]:5.3f} {r_mix[c]:6.3f} {r_pure[c]:5.3f} | ' + '  '.join(cal) + f' | {lo5:.0f}-{hi95:.0f}%')
    print('    top items: ' + '; '.join(f'{SHORT.get(i, i.replace("db_", "").replace("_frequency", ""))} {v:+.2f}'
                                        for i, v in model['dimensions'][key]['top_items']))
    print(f'    high: {top}\n    low:  {bot}')
json.dump(model, open(OUT, 'w'))
print(f'wrote {OUT}: {len(model["dimensions"])} dimensions, {len(groups)} groups, {n} dogs')
