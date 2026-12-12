#!/usr/bin/env python3
"""Print the top of a tree, collapsing clades of only dogs:  deep_print.py TREE.json [DEPTH]"""
import json, sys
t = json.load(open(sys.argv[1])); MAXD = int(sys.argv[2]) if len(sys.argv) > 2 else 8
WILD = {'COYOTE', 'JAPAN', 'CHINA', 'MIDDLE_EAST', 'INDIA', 'IBERIA', 'SCANDINAVIA', 'USA', 'DINGO', 'NEW_GUINEA_SINGING_DOG'}
def leaves(n): return [n['name']] if 'name' in n else [x for c in n['children'] for x in leaves(c)]
def show(n, d):
    L = leaves(n); w = [x for x in L if x in WILD]
    s = n.get('support'); sup = f' [{s:.2f}]' if s is not None else ''
    if 'name' in n or d >= MAXD or not w or len(L) == len(w) == 1:
        print('  ' * d + (n.get('name') or f'({len(L)}: {", ".join(L[:4])}...)') + (f'  wild: {w}' if w and len(L) > 1 else '') + f'  len={n.get("length", 0):.4f}{sup}')
        return
    print('  ' * d + f'+ {len(L)} leaves  len={n.get("length", 0):.4f}{sup}')
    for c in n['children']: show(c, d + 1)
show(t, 0)
