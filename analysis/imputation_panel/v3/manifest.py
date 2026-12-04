#!/usr/bin/env python3
"""Panel v3 build, step 2: which streamed genomes join the imputation panel.

    manifest.py DOGS_ROOT OUT.tsv

Candidates: every streamed BioSample with sra_panel/<BS>.done, plus the 306 gVCF-only genomes
(pilot_existing_dogs.tsv). Labels come from the streaming lists (first row with a group wins).
Kept: dogs (incl. village and indigenous dogs, New Guinea singing dogs), dingoes and grey wolves.
Dropped, with the reason in the last column:
  species     coyotes and any non-Canis-lupus canid
  test        the pilot's held-out validation dogs (scored against the panel, so never in it)
  qc_flag     BioSample metadata says cell line, tumour, targeted/partial or incomplete genotypes
  pooled / cell_line / ancient   hand-curated from BioProject descriptions (exclude_samples.tsv)
  call_rate   < MIN_CALL of the PCA SNPs genotyped at DP >= 5 (too thin to phase from its own reads)
  het_excess  dogs only: F < MIN_F (excess heterozygosity: contamination or a mixed sample). F is measured against
              mostly-dog allele frequencies, so clean 14-34x wolves reach -0.36: wolves are not tested.
  duplicate   KING phi >= DUP_PHI AND genotype discordance < DUP_DISC with a panel v2 dog, or with another streamed
              genome of higher call rate. Same-dog pairs sit at 0-5% discordance (call errors); close relatives in
              inbred breeds reach phi 0.35-0.39 but differ at 10-20% of sites (2026-12-01), so phi alone is not enough.
Relatives stay: pedigrees cost little in a reference panel.
"""
import csv, glob, os, sys

ROOT, OUT = sys.argv[1:3]
MIN_CALL = float(os.environ.get('MIN_CALL', '0.5'))
MIN_F = float(os.environ.get('MIN_F', '-0.10'))
DUP_PHI = float(os.environ.get('DUP_PHI', '0.25'))
DUP_DISC = float(os.environ.get('DUP_DISC', '0.10'))
os.chdir(ROOT)

lists = sorted(glob.glob('analysis/imputation_panel/pilot_v3_dogs.tsv')) + \
    sorted(glob.glob('analysis/imputation_panel/panel_v3_*.tsv')) + sorted(glob.glob('logs/sra_*.tsv'))
info = {}
for path in lists:
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 4 or not f[0].startswith(('SAM', 'SRS', 'ERS', 'DRS')):
            continue
        bs, group, breed, role = f[0], f[1], f[2], f[3]
        depth = f[4] if len(f) > 4 else ''
        old = info.get(bs)
        if old is None or (not old['group'] and group):
            info[bs] = dict(group=group, breed=breed, role=role, depth=depth, list=path)
        if role == 'test':
            info[bs]['role'] = 'test'

meta = {r['biosample']: r for r in csv.DictReader(open('analysis/sra_meta/sra_biosample_metadata.tsv'), delimiter='\t')}
king = {r['id']: r for r in csv.DictReader(open('panel_v3/king/king.samples.tsv'), delimiter='\t')}

cands = []
for p in glob.glob('sra_panel/*.done'):
    bs = os.path.basename(p)[:-5]
    i = info.get(bs, dict(group='', breed='', role='panel', depth='', list=''))
    cands.append(dict(name=bs, kind='sites', path=f'sra_panel/{bs}.panel_sites.bcf', **i))
for line in open('analysis/imputation_panel/pilot_existing_dogs.tsv'):
    if line.startswith('#') or not line.strip():
        continue
    name, kind, path, group = (line.rstrip('\n').split('\t') + [''] * 4)[:4]
    cands.append(dict(name=name, kind=kind, path=path, group=group, breed=group, role='panel', depth='', list='pilot_existing'))

BAD_FLAGS = ('cell_line', 'tumor', 'targeted_or_partial', 'incomplete_genotypes')
# Hand-curated from BioProject descriptions (2026-12-01): genomes labelled Canis lupus that are not individual modern
# animals (pool-seq, cell lines, Pleistocene remains). merge.sbatch removes the same list from the phased batches.
EXCLUDE = {l.split('\t')[0]: l.split('\t')[1] for l in open('analysis/imputation_panel/v3/exclude_samples.tsv')
           if l.strip() and not l.startswith('#')}
# Whole tokens only: 'FOX' alone matched foxhounds and fox terriers, and 'LYCAON' matched the eastern wolf
# (Canis lupus lycaon) as if it were the African wild dog (Lycaon pictus). 2026-12-01.
OTHER_SPECIES = ('COYOTE', 'LATRANS', 'JACKAL', 'AUREUS', 'DHOLE', 'CUON', 'AFRICAN_WILD', 'LYCAON_PICTUS', 'PICTUS',
                 'VULPES', 'RED_FOX', 'ARCTIC_FOX', 'GRAY_FOX', 'UROCYON', 'LUPULUS', 'ETHIOPIAN', 'SIMENSIS')


def species(c):
    g = (c['group'] + ' ' + c['breed']).upper().replace(' ', '_')
    toks = set(g.replace('-', '_').split('_')) | {g}
    if any(k in toks or ('_' in k and k in g) for k in OTHER_SPECIES):
        return 'other'
    if 'DINGO' in g:
        return 'dingo'
    if 'WOLF' in g and 'WOLFDOG' not in g and 'WOLF_DOG' not in g and 'WOLFHOUND' not in g and 'WOLFSPITZ' not in g:
        return 'wolf'
    return 'dog'


for c in cands:
    c['species'] = species(c)
    k = king.get(c['name'], {})
    c['call_rate'] = float(k['call_rate']) if k else -1
    c['F'] = float(k['F']) if k else 0.0
    c['qc_flag'] = meta.get(c['name'], {}).get('qc_flag', '')
    reason = ''
    if c['species'] == 'other':
        reason = 'species'
    elif c['role'] == 'test':
        reason = 'test'
    elif c['name'] in EXCLUDE:
        reason = EXCLUDE[c['name']]
    elif any(f in c['qc_flag'] for f in BAD_FLAGS):
        reason = 'qc_flag'
    elif not k:
        reason = 'no_king'
    elif c['call_rate'] < MIN_CALL:
        reason = 'call_rate'
    elif c['F'] < MIN_F and c['species'] == 'dog':   # F is relative to mostly-dog allele frequencies: wolves sit low naturally
        reason = 'het_excess'
    c['reason'] = reason

# Duplicates: drop the streamed genome when its twin is a panel v2 dog; between two streamed genomes keep the one
# with more PCA SNPs called. Only genomes that passed the other filters compete.
by = {c['name']: c for c in cands}
pairs = list(csv.DictReader(open('panel_v3/king/king.pairs.tsv'), delimiter='\t'))
for r in sorted(pairs, key=lambda r: -float(r['phi'])):
    if float(r['phi']) < DUP_PHI or float(r['discordance']) >= DUP_DISC:
        continue
    a, b = by.get(r['id1']), by.get(r['id2'])
    if r['source2'] == 'panel_v2':
        if a and not a['reason']:
            a['reason'] = f"duplicate:{r['id2']}"
        continue
    if not a or not b or a['reason'] or b['reason']:
        continue
    lo = a if a['call_rate'] < b['call_rate'] else b
    hi = b if lo is a else a
    lo['reason'] = f"duplicate:{hi['name']}"

cols = ['name', 'kind', 'path', 'species', 'group', 'breed', 'depth', 'call_rate', 'F', 'qc_flag', 'role', 'reason']
with open(OUT, 'w') as w:
    w.write('\t'.join(cols) + '\tdecision\n')
    for c in sorted(cands, key=lambda c: (c['species'], c['group'], c['name'])):
        w.write('\t'.join(str(c[k]) for k in cols) + '\t' + ('drop' if c['reason'] else 'keep') + '\n')

from collections import Counter
keep = [c for c in cands if not c['reason']]
print(f'{len(cands)} candidates -> {len(keep)} kept')
print('kept by species:', dict(Counter(c['species'] for c in keep)))
print('dropped by reason:', dict(Counter(c['reason'].split(':')[0] for c in cands if c['reason'])))
