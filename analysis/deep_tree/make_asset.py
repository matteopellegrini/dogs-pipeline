#!/usr/bin/env python3
"""Deep-ancestry tree asset for dogs-app (lib/deepTree.json).

    make_asset.py BOOT_TREE.json CLADES.json OUT.json [--min-support 0.5] [--hide COYOTE,MIXED_OTHER]

Prunes hidden leaves, collapses branch points with bootstrap support below --min-support into
polytomies (children inherit the collapsed branch length), and writes a compact nested tree:
{c: code, n: display name, k: kind, l: branch length} for tips, {l, ch: [...]} for branch points,
plus the named clades (arcs around the ring).
"""
import json, re, sys

TREE, CLADES, OUT = sys.argv[1:4]
args = sys.argv[4:]
opt = lambda k, d: args[args.index(k) + 1] if k in args else d
MINS = float(opt('--min-support', '0.5'))
hide = set(opt('--hide', 'COYOTE,MIXED_OTHER').split(','))
AKC = {'STANDARD_POODLE': 'Standard Poodle', 'MINIATURE_POODLE': 'Miniature Poodle', 'TOY_POODLE': 'Toy Poodle',
       'PETIT_BLEU_DE_GASCOGNE': 'Petit Bleu de Gascogne', 'RUSSIAN_EUROPEAN_LAIKA': 'Russian-European Laika',
       'DOGUE_DE_BORDEAUX': 'Dogue de Bordeaux', 'BOUVIER_DES_FLANDRES': 'Bouvier des Flandres',
       'CIRNECO_DELL_ETNA': "Cirneco dell'Etna", 'COTON_DE_TULEAR': 'Coton de Tulear',
       'BASSET_FAUVE_DE_BRETAGNE': 'Basset Fauve de Bretagne', 'GLEN_OF_IMAAL_TERRIER': 'Glen of Imaal Terrier',
       'BLACK_AND_TAN_COONHOUND': 'Black and Tan Coonhound',
       'GREAT_ANGLO_FRENCH_WHITE_AND_ORANGE_HOUND': 'Great Anglo-French White and Orange Hound',
       'GREAT_ANGLO_FRENCH_TRICOLOUR_HOUND': 'Great Anglo-French Tricolour Hound'}
WILD = {'JAPAN': 'Japanese wolf (extinct)', 'DINGO': 'Dingo', 'CHINA': 'Wolf · China',
        'MIDDLE_EAST': 'Wolf · Middle East', 'IBERIA': 'Wolf · Iberia', 'SCANDINAVIA': 'Wolf · Scandinavia',
        'USA': 'Wolf · North America', 'INDIA': 'Wolf · India'}
def pretty(c):
    if c in WILD: return WILD[c]
    if c in AKC: return AKC[c]
    if c.startswith('VILLAGE_'):
        r = c[8:].replace('MongolianBankharDog', 'Mongolia').replace('FrenchPolynesia', 'French Polynesia').replace('CostaRica', 'Costa Rica')
        return 'Village dog · ' + r.replace('_', ' ')
    return c.replace('_', ' ').title()
def kind(c):
    if c == 'JAPAN': return 'jpwolf'
    if c in WILD and c != 'DINGO': return 'wolf'
    if c in ('DINGO', 'NEW_GUINEA_SINGING_DOG'): return 'ancient'
    return 'village' if c.startswith('VILLAGE_') else 'breed'
def conv(n):
    L = round(n.get('length', 0), 5)
    if 'name' in n:
        return None if n['name'] in hide else {'c': n['name'], 'n': pretty(n['name']), 'k': kind(n['name']), 'l': L}
    kids = [k for k in (conv(c) for c in n['children']) if k]
    if not kids: return None
    if len(kids) == 1:
        kids[0]['l'] = round(kids[0]['l'] + L, 5); return kids[0]
    flat = []
    for k in kids:                       # collapse weakly supported child branch points into this one
        if 'ch' in k and k.pop('weak', False):
            for g in k['ch']:
                g['l'] = round(g['l'] + k['l'], 5); flat.append(g)
        else:
            flat.append(k)
    o = {'l': L, 'ch': flat}
    if n.get('support', 1) < MINS: o['weak'] = True
    return o
t = conv(json.load(open(TREE))); t.pop('weak', None)
def count(n): return 1 if 'c' in n else sum(count(c) for c in n['ch'])
def nodes(n): return 0 if 'c' in n else 1 + sum(nodes(c) for c in n['ch'])
def clean(n):
    n.pop('weak', None)
    for c in n.get('ch', []): clean(c)
clean(t)
codes = set()
def walk(n):
    if 'c' in n: codes.add(n['c'])
    for c in n.get('ch', []): walk(c)
walk(t)
clades = [{'name': c['name'], 'members': [m for m in c['members'] if m in codes]} for c in json.load(open(CLADES))]
json.dump({'version': '2026-12-12', 'tree': t, 'clades': [c for c in clades if c['members']]}, open(OUT, 'w'), separators=(',', ':'))
print(f'{count(t)} tips, {nodes(t)} branch points (min support {MINS}) -> {OUT}')
