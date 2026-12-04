#!/usr/bin/env python3
"""Data files for the PCA dashboard artifact (step 5, local).

    make_artifact_data.py WORK_DIR REPO_DIR GEO_TOPOJSON

dogs.csv: one row per dog (customer kit numbers replaced by an anonymous index), labels, QC,
flag reason (from pca_all_outliers.tsv), UMAP1-2 (umap.tsv), sampling country where known, whether the dog lives
where it was sampled (village / indigenous dogs and wolves), PC1-10. Streamed wolves, dingoes and coyotes take their label
and country from WORK/wild/wild_labels.tsv (wild_labels.py).
Also origin: the country where the dog's breed was first developed (breed_origin.tsv), for Dog10K and
SRA breed dogs, research-cohort dogs confirmed purebred, and customer kits with at least 75% one breed.
pc_variance.csv: variance explained per PC. world.json: Natural Earth 110m countries as GeoJSON.
"""
import sys, csv, json, re

W, R, TOPO = sys.argv[1:4]
d10 = json.load(open(f'{R}/breed_panel_inputs/harmonized_country.json'))
meta = {r['biosample']: r for r in csv.DictReader(open(f'{R}/analysis/sra_meta/sra_biosample_metadata.tsv'), delimiter='\t')}
cust = {r['id']: r for r in csv.DictReader(open(f'{W}/customer_labels.tsv'), delimiter='\t')}
flags = {(r['source'], r['id']): r['reason'] for r in csv.DictReader(open(f'{W}/pca_all_outliers.tsv'), delimiter='\t')}
topo = json.load(open(TOPO))
umap_xy = {(r['source'], r['id']): (r['UMAP1'], r['UMAP2']) for r in csv.DictReader(open(f'{W}/umap.tsv'), delimiter='\t')}
origin = {r['breed_code']: r['origin_country'] for r in csv.DictReader(open(f'{R}/analysis/pca_all/breed_origin.tsv'), delimiter='\t')}
dap = {r['dog_id']: r['stated'] for r in csv.DictReader(open(f'{R}/breed_panel_v23/dap_confirmation_dogs.tsv'), delimiter='\t') if r['kept'] == '1'}
NE = {g['properties']['name'] for g in topo['objects']['countries']['geometries']}
# Streamed wild canids (wild_labels.py): label, sampling country, depth; show=0 keeps pool-seq, cell lines and
# duplicate copies of an animal already on the page off it (2026-12-01)
wild = {r['id']: r for r in csv.DictReader(open(f'{W}/wild/wild_labels.tsv'), delimiter='\t')}

# sampling places -> Natural Earth country names
PLACE = {'USA': 'United States of America', 'Alaska': 'United States of America', 'Yellowstone': 'United States of America',
         'SriLanka': 'Sri Lanka', 'CostaRica': 'Costa Rica', 'Dominican_Republic': 'Dominican Rep.', 'Borneo': 'Indonesia',
         'Java': 'Indonesia', 'Papua_New_Guinea': 'Papua New Guinea', 'Puerto_Rico': 'Puerto Rico', 'Czechia': 'Czechia',
         'South Korea': 'South Korea', 'United Kingdom': 'United Kingdom', 'MongolianBankharDog': 'Mongolia', 'Congo': 'Congo'}
WOLF_CC = {'AZ': 'Azerbaijan', 'CN': 'China', 'GR': 'Greece', 'IR': 'Iran', 'KG': 'Kyrgyzstan', 'KZ': 'Kazakhstan',
           'PT': 'Portugal', 'RU': 'Russia', 'SE': 'Sweden', 'TJ': 'Tajikistan'}

def ne(place):
    place = PLACE.get(place, place)
    return place if place in NE else ''

def d10lab(i):
    for n in (len(i.rstrip('0123456789')), 6, 4):
        if i[:n] in d10:
            return i[:n], d10[i[:n]]
    return '', ''

def nice(code):
    return code.replace('_', ' ').title() if code else ''

out, unplaced, k = [], set(), 0
for r in csv.DictReader(open(f'{W}/pcs.tsv'), delimiter='\t'):
    s, i = r['source'], r['id']
    label, depth, country, local, org = '', '', '', 0, ''
    if s == 'dog10k':
        code, lab = d10lab(i)
        label = nice(lab)
        org = origin.get(lab, '')
        if lab.startswith('VILLAGE_'):
            label, local = 'Village dog', 1
            country = ne(lab[8:]) or ''
            if not country: unplaced.add(lab)
            label = f"Village dog ({lab[8:].replace('_', ' ')})"
        elif lab == 'GRAY_WOLF':
            local = 1
            cc = code[4:] if code.startswith('CLUP') else ''
            country = WOLF_CC.get(cc, '') or (ne(code.split('-', 1)[1]) if code.startswith('WOLF-') else '')
            if not country: unplaced.add(code)
    elif s == 'sra' and i in wild:
        w = wild[i]
        if w['show'] == '0':
            continue
        label, depth, local = w['label'], w['depth'], 1
        country = ne(w['country']) if w['country'] else ''
        if w['country'] and not country: unplaced.add(w['country'])
    elif s == 'sra':
        m = meta.get(i, {})
        ob = m.get('our_breed') or ''
        label = (m.get('breed_reported') or ob) if any(ch.isdigit() for ch in ob) else (ob or m.get('breed_reported') or '')
        depth = m.get('mapped_depth', '')
        org = origin.get(m.get('our_breed_code', ''), '')
        c = (m.get('country') or '').split(':')[0].strip()
        country = ne(c) if c else ''
        if c and not country: unplaced.add(c)
        b = label.lower()
        if any(x in b for x in ('village', 'indigenous', 'singing dog')):
            local = 1
            if 'chernobyl' in b and not country: country = 'Ukraine'
            if 'singing dog' in b and not country: country = 'Papua New Guinea'
            if ('chinese' in b or 'china' in b) and not country: country = 'China'
    elif s == 'research_cohort':
        if i in dap:
            label, org = nice(dap[i]) + ' (confirmed purebred)', origin.get(dap[i], '')
    elif s == 'customer':
        k += 1
        c = cust.get(i, {})
        if c.get('top_breed'):
            label = f"{c['top_breed']} {float(c['top_pct']):.0%}"
        depth = c.get('depth', '')
        if c.get('top_pct') and float(c['top_pct']) >= 0.75:
            org = origin.get(c.get('top_code', ''), '')
        i = f'Customer kit {k:04d}'
    row = {'source': {'dog10k': 'Dog10K reference', 'sra': 'SRA genome', 'customer': 'Customer kit',
                      'research_cohort': 'Research cohort'}[s],
           'dog': i, 'label': label, 'depth': depth, 'call_rate': r['call_rate'],
           'F': '' if r['F'] in ('nan', '') else f"{float(r['F']):.3f}", 'score': f"{float(r['knn5']):.1f}",
           'flag': flags.get((s, r['id']), ''), 'country': country, 'local': local, 'origin': org}
    for p in range(1, 11):
        row[f'PC{p}'] = f"{float(r[f'PC{p}']):.2f}"
    u = umap_xy[(r['source'], r['id'])]
    row['UMAP1'], row['UMAP2'] = f'{float(u[0]):.3f}', f'{float(u[1]):.3f}'
    out.append(row)

with open(f'{W}/artifact/dogs.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader(); w.writerows(out)
with open(f'{W}/artifact/pc_variance.csv', 'w') as f:
    f.write('pc,var_explained\n')
    for e in csv.DictReader(open(f'{W}/eig.tsv'), delimiter='\t'):
        f.write(f"{e['pc']},{float(e['var_explained']):.4f}\n")

# TopoJSON -> GeoJSON (delta-decoded, quantized arcs), coordinates rounded to 0.01 degree
tr = topo['transform']; sx, sy = tr['scale']; tx, ty = tr['translate']
arcs = []
for a in topo['arcs']:
    x = y = 0; pts = []
    for dx, dy in a:
        x += dx; y += dy
        pts.append([round(x * sx + tx, 2), round(y * sy + ty, 2)])
    arcs.append(pts)
def ring(ix):
    pts = []
    for j in ix:
        seg = arcs[j] if j >= 0 else arcs[~j][::-1]
        pts.extend(seg if not pts else seg[1:])
    return pts
feats = []
for g in topo['objects']['countries']['geometries']:
    if g['type'] == 'Polygon':
        geom = {'type': 'Polygon', 'coordinates': [ring(rg) for rg in g['arcs']]}
    elif g['type'] == 'MultiPolygon':
        geom = {'type': 'MultiPolygon', 'coordinates': [[ring(rg) for rg in poly] for poly in g['arcs']]}
    else:
        continue
    feats.append({'type': 'Feature', 'properties': {'name': g['properties']['name']}, 'geometry': geom})
json.dump({'type': 'FeatureCollection', 'features': feats}, open(f'{W}/artifact/world.json', 'w'), separators=(',', ':'))
print(len(out), 'dogs; unplaced', sorted(unplaced))
