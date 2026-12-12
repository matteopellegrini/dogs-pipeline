#!/usr/bin/env python3
"""Print the smallest clade (<= MAX leaves) around each named leaf:  inspect_tree.py TREE.json LEAF,LEAF [MAX]"""
import json, sys
t = json.load(open(sys.argv[1])); want = sys.argv[2].split(','); MX = int(sys.argv[3]) if len(sys.argv) > 3 else 10
def leaves(n): return [n['name']] if 'name' in n else [x for c in n['children'] for x in leaves(c)]
def path(n, leaf, acc):
    if 'name' in n: return n['name'] == leaf
    for c in n['children']:
        if path(c, leaf, acc):
            acc.append(n); return True
    return False
print('root children sizes:', [len(leaves(c)) for c in t['children']], [leaves(c)[:3] for c in t['children']])
for w in want:
    acc = []; path(t, w, acc)
    best = None
    for n in acc:                       # acc: innermost first
        L = leaves(n)
        if len(L) > MX: break
        best = (L, n.get('support'))
    print(f'{w}: {best}')
