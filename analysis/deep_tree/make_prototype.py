#!/usr/bin/env python3
"""Deep-ancestry circular tree prototype (standalone HTML).

    make_prototype.py TREE.json OUT.html [--dog LABEL=breed_result.json ...] [--hide COYOTE,...]

Tree from build_tree.py (rooted on the outgroup; hidden leaves are pruned for display).
Each --dog adds a selectable example whose breed_composition (and village components) is
highlighted on the tree.
"""
import json, re, sys

TREE, OUT = sys.argv[1:3]
args = sys.argv[3:]
dogs = []
for i, a in enumerate(args):
    if a == '--dog':
        lab, path = args[i + 1].split('=', 1)
        bc = json.load(open(path))['breed_composition']
        parts = {}
        for c in bc:
            if c.get('components'):
                for x in c['components']:
                    parts[x['code']] = parts.get(x['code'], 0) + x['proportion']
            elif c.get('breed') and c['breed'] != 'Other':
                parts[c['breed']] = parts.get(c['breed'], 0) + c['proportion']
        dogs.append({'label': lab, 'parts': parts})
hide = set((args[args.index('--hide') + 1] if '--hide' in args else 'COYOTE,MIXED_OTHER').split(','))

AKC = {'STANDARD_POODLE': 'Standard Poodle', 'MINIATURE_POODLE': 'Miniature Poodle', 'TOY_POODLE': 'Toy Poodle',
       'PETIT_BLEU_DE_GASCOGNE': 'Petit Bleu de Gascogne', 'RUSSIAN_EUROPEAN_LAIKA': 'Russian-European Laika'}
WILD = {'JAPAN': 'Japanese wolf (extinct)', 'DINGO': 'Dingo', 'COYOTE': 'Coyote', 'CHINA': 'Wolf · China',
        'MIDDLE_EAST': 'Wolf · Middle East', 'IBERIA': 'Wolf · Iberia', 'SCANDINAVIA': 'Wolf · Scandinavia',
        'USA': 'Wolf · North America', 'CANADA': 'Wolf · Canada', 'INDIA': 'Wolf · India', 'RUSSIA': 'Wolf · Russia',
        'C_ASIA': 'Wolf · Central Asia', 'ITALY': 'Wolf · Italy', 'IRAN': 'Wolf · Iran', 'GRAY_WOLF': 'Gray wolf'}
def pretty(c):
    if c in WILD: return WILD[c]
    if c in AKC: return AKC[c]
    if c.startswith('VILLAGE_'):
        return 'Village dog · ' + re.sub(r'(?<!^)(?=[A-Z])', ' ', c[8:]).replace('_', ' ').replace('  ', ' ')
    return c.replace('_', ' ').title().replace("'S", "'s")
def kind(c):
    if c in ('JAPAN',): return 'jpwolf'
    if c in WILD and c not in ('DINGO',): return 'wolf'
    if c in ('DINGO', 'NEW_GUINEA_SINGING_DOG'): return 'ancient'
    if c.startswith('VILLAGE_'): return 'village'
    return 'breed'

def prune(n):
    if 'name' in n:
        return None if n['name'] in hide else n
    kids = [k for k in (prune(c) for c in n['children']) if k]
    if not kids: return None
    if len(kids) == 1:
        k = dict(kids[0]); k['length'] = k.get('length', 0) + n.get('length', 0); return k
    m = dict(n); m['children'] = kids; return m
def strip(n):
    o = {'l': round(n.get('length', 0), 5)}
    if 'name' in n:
        o['c'] = n['name']; o['n'] = pretty(n['name']); o['k'] = kind(n['name'])
    else:
        o['ch'] = [strip(c) for c in n['children']]
        if 'support' in n: o['s'] = round(n['support'], 2)
    return o
t = prune(json.load(open(TREE)))
clades = json.load(open(__file__.replace('make_prototype.py', 'clades.json')))
data = {'tree': strip(t), 'dogs': dogs, 'clades': clades}
html = open(__file__.replace('make_prototype.py', 'prototype_template.html')).read()
open(OUT, 'w').write(html.replace('/*DATA*/null', json.dumps(data, separators=(',', ':'))))
print('wrote', OUT)
