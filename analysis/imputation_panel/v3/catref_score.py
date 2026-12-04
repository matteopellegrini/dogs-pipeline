#!/usr/bin/env python3
"""Panel v3 step 6: score the catalogue references from catref_validate.sbatch.

    catref_score.py CATREF_DIR COHORT_READS.tsv.gz OUT.tsv

Per site:
  hold-out (5-fold, deep window genotypes; best case)
    car_n, car_meanP     carriers hidden and imputed back: how many, mean P(>=1 copy)
    car_clear            carriers imputed clear (P(>=1) <= 0.2%): the misses that matter
    car_hi               carriers at P(>=1) >= 50%
    non_n, non_clear, non_hi   non-carriers: how many, imputed clear, imputed >= 50% (false alarms)
  customer kits (their GLIMPSE window genotypes; realistic)
    kits, imp_af         kits imputed, cohort allele frequency from the imputed dosages
    ref_af               the reference's own allele frequency (streamed public genomes)
    alt2_n, alt2_meanP, alt2_clear   kits with >= 2 alt reads (read-confirmed carriers) and how imputation treats them
    alt1_n, alt1_clear   kits with exactly 1 alt read (carrier or read error) and how many imputation calls clear
    rclear_n, rclear_hi  kits with >= 4 reads and no alt read: how many imputation puts at >= 50%
"""
import csv, gzip, os, sys

C, READS, OUT = sys.argv[1:4]
CLEAR, HI = 0.002, 0.5
sites = {r['site_id']: r for r in csv.DictReader(open(f'{C}/sites.tsv'), delimiter='\t') if r['site_id']}
jobs = [l.rstrip('\n').split('\t') for l in open(f'{C}/jobs.tsv') if l.strip()]
want = {f'{c}:{p}:{r}:{a}': s for s, c, p, r, a in jobs}

reads = {}  # site -> kit(lower) -> (ref, alt)
with gzip.open(READS, 'rt') as f:
    head = f.readline().rstrip('\n').split('\t')
    for line in f:
        x = line.rstrip('\n').split('\t')
        s = want.get(':'.join(x[:4]))
        if not s:
            continue
        d = {}
        for k, v in zip(head[4:], x[4:]):
            if v not in ('.', ''):
                r, a = v.split(',')[:2]
                d.setdefault(k.lower(), (int(r), int(a)))
        reads[s] = d


def p1(gp):
    g = [float(v) for v in gp.split(',')]
    return 1 - g[0]


cols = ['site_id', 'gene', 'kind', 'report_class', 'flag', 'ref_dogs', 'ref_carriers', 'ref_af',
        'car_n', 'car_meanP', 'car_clear', 'car_hi', 'non_n', 'non_clear', 'non_hi',
        'kits', 'imp_af', 'alt2_n', 'alt2_meanP', 'alt2_clear', 'alt1_n', 'alt1_clear', 'rclear_n', 'rclear_hi']
rows = []
for s, c, p, r, a in jobs:
    m = sites[s]
    o = dict(site_id=s, gene=m['gene'], kind=m['kind'], report_class=m['report_class'], flag=m['flag'],
             ref_dogs=m['n_dogs'], ref_carriers=int(m['n_het']) + int(m['n_hom']), ref_af=m['af'])
    kf = f'{C}/val/{s}.kfold.tsv'
    if os.path.exists(kf):
        car, non = [], []
        for x in csv.reader(open(kf), delimiter='\t'):
            (car if '1' in x[1] else non).append(p1(x[3]))
        o.update(car_n=len(car), car_meanP=f'{sum(car) / len(car):.3f}' if car else '', car_clear=sum(v <= CLEAR for v in car),
                 car_hi=sum(v >= HI for v in car), non_n=len(non), non_clear=sum(v <= CLEAR for v in non),
                 non_hi=sum(v >= HI for v in non))
    cf = f'{C}/val/{s}.cohort.tsv'
    if os.path.exists(cf):
        rd = reads.get(s, {})
        imp = {x[0].lower(): (float(x[2]), p1(x[3])) for x in csv.reader(open(cf), delimiter='\t')}
        a2 = [imp[k][1] for k in imp if rd.get(k, (0, 0))[1] >= 2]
        a1 = [imp[k][1] for k in imp if rd.get(k, (0, 0))[1] == 1]
        rc = [imp[k][1] for k in imp if k in rd and rd[k][1] == 0 and rd[k][0] >= 4]
        o.update(kits=len(imp), imp_af=f'{sum(v[0] for v in imp.values()) / (2 * len(imp)):.4f}' if imp else '',
                 alt2_n=len(a2), alt2_meanP=f'{sum(a2) / len(a2):.3f}' if a2 else '', alt2_clear=sum(v <= CLEAR for v in a2),
                 alt1_n=len(a1), alt1_clear=sum(v <= CLEAR for v in a1), rclear_n=len(rc), rclear_hi=sum(v >= HI for v in rc))
    rows.append(o)
with open(OUT, 'w') as w:
    w.write('\t'.join(cols) + '\n')
    for o in rows:
        w.write('\t'.join(str(o.get(k, '')) for k in cols) + '\n')
print(f'{len(rows)} sites scored -> {OUT}')
