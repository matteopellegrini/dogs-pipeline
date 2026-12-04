#!/usr/bin/env python3
"""Labels and sampling countries for the streamed wild canids (wolves, dingoes, coyotes), for the PCA artifact.

    wild_labels.py REPO_DIR MANIFEST.tsv OUT.tsv

MANIFEST = panel_v3/manifest.fix1201.tsv (species, group, breed, depth, decision, reason per streamed genome).
Country, first that applies: the BioSample geo field (wild_biosample_geo.json, or sra_biosample_metadata.tsv),
a place named in the sample title (Alaska_wolf, GLW_Ontario1, Coyote_Alberta1), the study's description
(STUDY_COUNTRY, read from the NCBI BioProject titles 2026-12-01), then the subspecies' native range.
OUT: id, label, kind, country, depth, show (0 = keep off the page: pool-seq, cell lines, and duplicate copies of an
animal that is already on the page under another id).
"""
import sys, csv, json

R, MAN, OUT = sys.argv[1:4]
W = f'{R}/analysis/sra_meta/wild_canids'
geo = json.load(open(f'{W}/wild_biosample_geo.json'))
for l in open(f'{R}/analysis/pca_all/wild_extra_geo.tsv'):      # BioSample geo fetched later for the rest
    if l.strip() and not l.startswith('#'):
        a, c = l.rstrip('\n').split('\t')[:2]
        geo.setdefault(a, {})['geo'] = c
meta = {r['biosample']: r for r in csv.DictReader(open(f'{R}/analysis/sra_meta/sra_biosample_metadata.tsv'), delimiter='\t')}
excl = {l.split('\t')[0]: l.split('\t')[1] for l in open(f'{R}/analysis/imputation_panel/v3/exclude_samples.tsv')
        if l.strip() and not l.startswith('#')}
proj, title = {}, {}
for f in ('wolf_runinfo.csv', 'coyote_runinfo.csv'):
    for r in csv.DictReader(open(f'{W}/{f}')):
        proj[r['BioSample']] = r['BioProject']
        title.setdefault(r['BioSample'], r.get('SampleName', ''))
for f in ('bgi_runs.tsv', 'japanese_runs.tsv', 'nonillumina_runs.tsv'):
    for r in csv.DictReader(open(f'{W}/{f}'), delimiter='\t'):
        proj[r['sample_accession']] = r['study_accession']
        title[r['sample_accession']] = r.get('sample_title', '')

STUDY_COUNTRY = {
    'PRJEB57290': 'Italy', 'PRJEB80121': 'Italy', 'PRJEB102393': 'Italy',            # Sicilian / Italian wolves
    'PRJNA1078274': 'Spain', 'PRJNA482523': 'Spain',                                  # Iberian wolves
    'PRJNA826916': 'China', 'PRJNA559966': 'China', 'PRJEB34110': 'China', 'PRJNA1103004': 'China',
    'PRJNA639312': 'Iran', 'PRJNA990466': 'Pakistan', 'PRJNA714797': 'India',
    'PRJEB44869': 'Sweden', 'PRJEB53842': 'Canada', 'PRJEB39580': 'Russia', 'PRJDB12777': 'Japan',
    'PRJNA1157190': 'Australia', 'PRJNA593363': 'Australia', 'PRJNA475652': 'Australia', 'PRJNA613141': 'Australia',
}
TITLE_PLACE = {'alaska': 'United States of America', 'alabama': 'United States of America',
               'florida': 'United States of America', 'ohio': 'United States of America',
               'wisconsin': 'United States of America', 'minnesota': 'United States of America',
               'michigan': 'United States of America', 'yellowstone': 'United States of America',
               'texas': 'United States of America', 'montana': 'United States of America',
               'ontario': 'Canada', 'alberta': 'Canada', 'algonquin': 'Canada', 'quebec': 'Canada',
               'manitoba': 'Canada', 'saskatchewan': 'Canada', 'yukon': 'Canada', 'ellesmere': 'Canada'}
SUBSPECIES = {  # breed column (Canis lupus <x>) -> (label, native range)
    'lycaon': ('Eastern wolf', 'Canada'), 'baileyi': ('Mexican wolf', 'Mexico'), 'hodophilax': ('Japanese wolf', 'Japan'),
    'hattai': ('Hokkaido wolf', 'Japan'), 'chanco': ('Himalayan wolf', 'China'), 'pallipes': ('Indian wolf', 'India'),
    'signatus': ('Iberian wolf', 'Spain'), 'italicus': ('Italian wolf', 'Italy'), 'arctos': ('Arctic wolf', 'Canada'),
    'occidentalis': ('Gray Wolf', 'Canada'), 'dingo': ('Dingo', 'Australia'), 'hallstromi': ('New Guinea singing dog', 'Papua New Guinea'),
}
STUDY_LABEL = {'PRJEB57290': 'Sicilian wolf', 'PRJEB80121': 'Italian wolf', 'PRJEB102393': 'Italian wolf',
               'PRJEB39580': 'Pleistocene wolf', 'PRJEB53842': 'Gray Wolf (historical)'}
import re
TITLE_CODE = [(r'^CLUP(CN)', 'China'), (r'^CLUP(IR)', 'Iran'), (r'^CLUP(KG)', 'Kyrgyzstan'), (r'^CLUP(RU)', 'Russia'),
              (r'^CLUP(TJ)', 'Tajikistan'), (r'^CLUP(KZ)', 'Kazakhstan'), (r'^CLUP(AZ)', 'Azerbaijan'), (r'^CLUP(GR)', 'Greece'),
              (r'^CLUP(PT)', 'Portugal'), (r'^CLUP(SE)', 'Sweden'), (r'^CLATUS', 'United States of America'),
              (r'^India\d', 'India'), (r'^Iran\d', 'Iran'), (r'^IM\d', 'China'), (r'^QH\d', 'China')]   # Dog10K codes, Inner Mongolia, Qinghai
SAMPLE_OVERRIDE = {'SAMEA3373333': ('Pleistocene wolf (Taimyr)', 'Russia')}
NE_FIX = {'USA': 'United States of America', 'Russian Federation': 'Russia', 'Turkey': 'Turkey'}
BAD_GEO = ('missing', 'not ', 'unknown', 'na', 'n/a')

rows = [r for r in csv.DictReader(open(MAN), delimiter='\t')
        if r['species'] in ('wolf', 'dingo') or r['group'] == 'COYOTE']
dup_of = {r['name']: r['reason'].split(':', 1)[1] for r in rows if r['reason'].startswith('duplicate:')}
with open(OUT, 'w') as f:
    f.write('id\tlabel\tkind\tcountry\tdepth\tshow\n')
    for r in rows:
        b, p, t = r['name'], proj.get(r['name'], ''), (title.get(r['name']) or geo.get(r['name'], {}).get('title', ''))
        sub = r['breed'].split()[-1].lower() if r['breed'].lower().startswith('canis lupus ') else ''
        kind = 'coyote' if r['group'] == 'COYOTE' else r['species']
        if kind == 'coyote':
            label = 'Red wolf (coyote-like)' if 'redwolf' in t.lower().replace(' ', '') else 'Coyote'
        elif sub in SUBSPECIES:
            label = SUBSPECIES[sub][0]
        else:
            label = STUDY_LABEL.get(p, 'Dingo' if kind == 'dingo' else 'Gray Wolf')
        g = (geo.get(b, {}).get('geo') or meta.get(b, {}).get('country') or '').split(':')[0].strip()
        country = '' if not g or g.lower().startswith(BAD_GEO) else NE_FIX.get(g, g)
        if not country:
            country = next((c for rx, c in TITLE_CODE if re.match(rx, t)), '')
        if not country:
            tl = t.lower()
            country = next((c for k, c in TITLE_PLACE.items() if k in tl), '')
        country = country or STUDY_COUNTRY.get(p, '') or (SUBSPECIES[sub][1] if sub in SUBSPECIES else '')
        if b in SAMPLE_OVERRIDE:
            label, country = SAMPLE_OVERRIDE[b]
        show = 0 if (excl.get(b) in ('pooled', 'cell_line') or b in dup_of) else 1
        f.write(f"{b}\t{label}\t{kind}\t{country}\t{r['depth']}\t{show}\n")
print(len(rows), 'wild canids written to', OUT)
