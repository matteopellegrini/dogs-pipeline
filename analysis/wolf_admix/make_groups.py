#!/usr/bin/env python3
"""Default wolf groups by country (+ subspecies label) for the dog-admixture screen.
    make_groups.py META.tsv QC.tsv OUT.tsv [OVERRIDES.tsv]
Wolves not used in the PCA (too few calls) or flagged as duplicates in OVERRIDES get '-'. Unknown-country wolves get
'-' unless OVERRIDES assigns them (e.g. from PCA placement)."""
import csv, sys
META, QC, OUT = sys.argv[1:4]
ov = dict(l.rstrip('\n').split('\t')[:2] for l in open(sys.argv[4])) if len(sys.argv) > 4 else {}
C = {'Finland': 'FINLAND', 'Sweden': 'SCANDINAVIA', 'Norway': 'SCANDINAVIA', 'Spain': 'IBERIA', 'Portugal': 'IBERIA',
     'Italy': 'ITALY', 'Greece': 'GREECE', 'Poland': 'E_EUROPE', 'Slovakia': 'E_EUROPE', 'Ukraine': 'E_EUROPE',
     'Russia': 'RUSSIA', 'China': 'CHINA', 'Kazakhstan': 'C_ASIA', 'Kyrgyzstan': 'C_ASIA', 'Tajikistan': 'C_ASIA',
     'Azerbaijan': 'C_ASIA', 'Iran': 'IRAN', 'Israel': 'MIDDLE_EAST', 'Lebanon': 'MIDDLE_EAST', 'Saudi Arabia': 'MIDDLE_EAST',
     'Syria': 'MIDDLE_EAST', 'Turkey': 'MIDDLE_EAST', 'Pakistan': 'PAKISTAN', 'India': 'INDIA', 'Japan': 'JAPAN',
     'Canada': 'CANADA', 'United States of America': 'USA', 'Mexico': 'MEXICAN', 'Greenland': 'GREENLAND'}
L = {'Sicilian wolf': 'SICILY', 'Eastern wolf': 'EASTERN_WOLF', 'Mexican wolf': 'MEXICAN', 'Himalayan wolf': 'HIMALAYAN',
     'Indian wolf': 'INDIA'}
used = {r['id']: r['used'] == '1' for r in csv.DictReader(open(QC), delimiter='\t')}
with open(OUT, 'w') as w:
    w.write('id\twgroup\n')
    for r in csv.DictReader(open(META), delimiter='\t'):
        i = r['id']
        if r['group'] != 'WOLF':
            g = r['group']
        else:
            g = L.get(r['label']) or C.get(r['country'], '-')
            if not used.get(i, False):
                g = '-'
        g = ov.get(i, g)
        w.write(f'{i}\t{g}\n')
