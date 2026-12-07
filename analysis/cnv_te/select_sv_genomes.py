#!/usr/bin/env python3
"""Pick the ~400 genomes to re-stream for step 2 (CNV / transposon / gene-copy evidence) from the panel v3 manifest.

    select_sv_genomes.py MANIFEST OUT.tsv EXTRA.tsv META.tsv MAKE_GROUPS.py STREAM_LIST [STREAM_LIST ...]

Rows come from the original streaming lists (biosample group breed role depth_x bases runs), so the runs are exact;
role is set to 'sv'. Deepest genomes first within each group. EXTRA.tsv rows (Dog10K + SRA wolfdogs) go in as given.
"""
import ast, csv, re, sys, collections
MAN, OUT, EXTRA, META, MKG, *LISTS = sys.argv[1:]
# Wolf regions exactly as the admixture screen assigns them (make_groups.py's country and subspecies maps)
_src = open(MKG).read()
CMAP = ast.literal_eval(re.search(r'^C = (\{.*?\})$', _src, re.S | re.M).group(1))
LMAP = ast.literal_eval(re.search(r'^L = (\{.*?\})$', _src, re.S | re.M).group(1))
region = {}
for r in csv.DictReader(open(META), delimiter='\t'):
    if r['group'] == 'WOLF': region[r['id']] = LMAP.get(r['label']) or CMAP.get(r['country'], 'UNKNOWN')
WOLF_PER_GROUP, VILL_PER_GROUP, VILL_MAX, BREED_PER = 8, 5, 100, 5
BREEDS = ['SIBERIAN_HUSKY', 'ALASKAN_MALAMUTE', 'GREENLAND', 'SAMOYED', 'ALASKAN_(SLED|HUSKY)', 'SHIBA', 'AKITA', 'KISHU', 'JINDO',
          'CHOW', 'SHAR_?PEI', 'TIBETAN_MASTIFF', 'BASENJI', 'SALUKI', 'NEW_GUINEA', 'LABRADOR', 'GOLDEN_RETRIEVER',
          'GERMAN_SHEPHERD', 'BEAGLE', 'STANDARD_POODLE|^POODLE', 'ENGLISH_BULLDOG|^BULLDOG', 'PUG']
JP_WOLVES = {f'SAMD00434{i:03d}' for i in (11, 12, 13, 15, 16, 17)}   # clean Japanese wolves (018/019 dog-contaminated)

rows = {}
for p in LISTS:
    for l in open(p):
        if l.startswith('#') or not l.strip(): continue
        x = l.rstrip('\n').split('\t')
        if len(x) >= 7: rows.setdefault(x[0], x[:7])
man = list(csv.DictReader(open(MAN), delimiter='\t'))
pick, why = [], {}
def take(m, reason):
    if m['name'] in why or m['name'] not in rows: return False
    why[m['name']] = reason; pick.append(m); return True
dep = lambda m: -float(m['depth'] or 0)

by = collections.defaultdict(list)
for m in man: by[(m['species'], m['group'])].append(m)
# wolves (kept by the manifest), spread over groups; Japanese wolves always
for m in man:
    if m['name'] in JP_WOLVES: take(m, 'wolf:JAPAN')
for (sp, g), ms in sorted(by.items()):
    if sp == 'wolf':
        reg = collections.defaultdict(list)
        for m in ms:
            if m['decision'] == 'keep': reg[region.get(m['name'], 'UNKNOWN')].append(m)
        for rg, rm in sorted(reg.items()):
            for m in sorted(rm, key=dep)[:WOLF_PER_GROUP]: take(m, f'wolf:{rg}')
    if sp == 'dingo':
        for m in [m for m in ms if m['decision'] == 'keep']: take(m, 'dingo')
    if sp == 'other':                                   # coyotes (dropped from the panel as another species)
        for m in ms: take(m, f'outgroup:{g}')
vill = sorted({g for (sp, g) in by if sp == 'dog' and g.startswith('VILLAGE')})
nv = 0
for g in vill:
    for m in sorted([m for m in by[('dog', g)] if m['decision'] == 'keep'], key=dep)[:VILL_PER_GROUP]:
        if nv < VILL_MAX and take(m, f'village:{g}'): nv += 1
for pat in BREEDS:
    gs = [g for (sp, g) in by if sp == 'dog' and re.search(pat, g)]
    ms = sorted([m for g in gs for m in by[('dog', g)] if m['decision'] == 'keep'], key=dep)[:BREED_PER]
    for m in ms: take(m, f'breed:{m["group"]}')
    if not ms: print(f'  no keep genomes for breed pattern {pat}')
with open(OUT, 'w') as f:
    f.write('#biosample\tgroup\tbreed\trole\tdepth_x\tbases\truns\n')
    for m in pick:
        r = rows[m['name']][:]; r[3] = 'sv'; f.write('\t'.join(r) + '\n')
    extra = [l for l in open(EXTRA) if l.strip() and not l.startswith('#')]
    f.writelines(extra)
c = collections.Counter(v.split(':')[0] for v in why.values())
print(f'{len(pick) + len(extra)} genomes: {dict(c)} + Dog10K extras (wolfdogs, village dogs) {len(extra)}')
print('wolf groups:', dict(collections.Counter(v.split(":")[1] for v in why.values() if v.startswith("wolf"))))
print('breeds:', dict(collections.Counter(v.split(":")[1] for v in why.values() if v.startswith("breed"))))
print('village groups:', len({v for v in why.values() if v.startswith("village")}))
tb = sum(float(rows[m['name']][5]) for m in pick) / 1e12
print(f'raw bases listed {tb:.1f} Tb (streaming reads at most CAP_X=10x of each)')
miss = [m['name'] for m in man if m['species'] in ('wolf', 'dingo', 'other') and m['name'] not in rows]
print('wild genomes with no stream row:', len(miss))
