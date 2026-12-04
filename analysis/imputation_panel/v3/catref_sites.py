#!/usr/bin/env python3
"""Panel v3 build, step 4a: which catalogue small variants get a catalogue reference, and from which dogs.

    catref_sites.py OUT_DIR SCAFFOLD_SAMPLES ID_MAP SCAFFOLD_KEYS

The catalogue sites stay out of the main panel: Beagle filling a site into dogs that were never read there assigns it
almost at random (cord1, 2026-11-15). Each site instead gets its own window reference built only from the streamed
genomes in the merged panel (the scaffold) whose genotype at the site was read directly (panel_v3/catalogue/slices.*:
forced-allele mpileup calls on the read slices, kept at DP >= MIN_DP).

  SCAFFOLD_SAMPLES  bcftools query -l panel_v3/scaffold/chr38.bcf
  ID_MAP            CHROM:POS:REF:ALT <tab> site_id, from known_variants/panel_v3/panel_v3_small.vcf.gz (norm -m -any)
  SCAFFOLD_KEYS     CHROM:POS:REF:ALT of the catalogue keys already in the scaffold (imputed by stage 12 already)
Outputs in OUT_DIR:
  sites.tsv   one row per catalogue key: counts, decision (build / skip) and reason
  jobs.tsv    site_id chrom pos ref alt, one line per reference to build (catref_build.sbatch array)
  gt/<site_id>.tsv   BioSample <tab> GT of the dogs that go into that site's reference
"""
import collections, csv, glob, gzip, os, re, sys

OUT, SAMPLES, IDMAP, INSCAF = sys.argv[1:5]
MIN_DP = int(os.environ.get('MIN_DP', '6'))
MIN_CARRIERS = int(os.environ.get('MIN_CARRIERS', '3'))
os.makedirs(f'{OUT}/gt', exist_ok=True)

# Held out of calls (panel_v3_breed_prior.py HOLD, 2026-11-16): alleles or positions under review
HOLD = {'new_ABCB1_442', 'cat159', 'cat396', 'new_PTEN_698', 'new_CYTB_52'}
# Read by seq_allele_caller.py, not by a pileup (long/complex insertions, homopolymer runs): the mpileup calls in the
# slices tables are not their genotypes. They get a reference once the caller has run over the slices.
HARD = {'cat073', 'cat147', 'cat010', 'cat446', 'slc7a9_donner'}
# Indels the plan lists as known call artefacts (frequencies impossible for the disease, 2026-11-15): built, but flagged
ARTEFACT_GENES = {'HSF4', 'ATP7B', 'LOC477558', 'DVL2', 'MICOS13', 'ATP7A', 'BTBD17'}

scaf = set(open(SAMPLES).read().split())
idmap = dict(l.rstrip('\n').split('\t')[:2] for l in open(IDMAP) if l.strip())
inscaf = set(open(INSCAF).read().split())
info = {r['site_id']: r for r in csv.DictReader(open('known_variants/panel_v3/panel_v3_sites.tsv'), delimiter='\t')}

# Slice BAM sample tags -> BioSample. BAMs cut by the panel streaming carry SM SRA-<BioSample>; 112 older ones are
# named by run (SM SRA-<run>), mapped back through the streaming lists. A BioSample with both keeps its own BAM.
run2bs = {}
for path in glob.glob('logs/sra_*.tsv') + glob.glob('analysis/imputation_panel/panel_v3_*.tsv') + \
        glob.glob('analysis/imputation_panel/pilot_v3_dogs.tsv'):
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if line.startswith('#') or not f[0].startswith(('SAM', 'SRS', 'ERS', 'DRS')):
            continue
        for x in f[5:]:
            for r in x.split(','):
                if re.fullmatch(r'[SDE]RR\d+', r.strip()):
                    run2bs.setdefault(r.strip(), f[0])
own_bam = set()
for b in open('panel_v3/catalogue/slices_all.list').read().split():
    n = os.path.basename(b)[:-4]
    if not re.fullmatch(r'[SDE]RR\d+', n):
        own_bam.add(n)


def biosample(sm):
    n = sm[4:] if sm.startswith('SRA-') else sm
    if re.fullmatch(r'[SDE]RR\d+', n):
        bs = run2bs.get(n)
        return None if (bs is None or bs in own_bam) else bs
    return n


gts = collections.defaultdict(dict)          # key -> BioSample -> GT
unmapped = set()
for f in sorted(glob.glob('panel_v3/catalogue/slices.*.tsv.gz')):
    for line in gzip.open(f, 'rt'):
        key, sm, gt, dp = line.rstrip('\n').split('\t')
        bs = biosample(sm)
        if bs is None:
            unmapped.add(sm)
            continue
        if bs not in scaf or dp in ('.', '') or int(dp) < MIN_DP:
            continue
        gt = gt.replace('|', '/')
        if gt in ('0/0', '0/1', '1/0', '1/1'):
            gts[key][bs] = '0/1' if gt == '1/0' else gt

rows, jobs = [], []
for key in sorted(set(idmap) | set(gts), key=lambda k: (k.split(':')[0], int(k.split(':')[1]))):
    sid = idmap.get(key, '')
    chrom, pos, ref, alt = key.split(':', 3)
    r = info.get(sid, {})
    g = gts.get(key, {})
    n_het = sum(v == '0/1' for v in g.values()); n_hom = sum(v == '1/1' for v in g.values())
    car = n_het + n_hom
    af = (n_het + 2 * n_hom) / (2 * len(g)) if g else 0.0
    flag = 'artefact_gene' if (r.get('gene') in ARTEFACT_GENES and r.get('kind') == 'indel') else ''
    if not sid:
        reason = 'not_a_catalogue_key'
    elif chrom == 'chrM':
        reason = 'chrM'
    elif sid in HOLD:
        reason = 'hold'
    elif sid in HARD:
        reason = 'hard_site_needs_seq_caller'
    elif key in inscaf:
        reason = 'in_scaffold'
    elif not g:
        reason = 'no_reads'
    elif car < MIN_CARRIERS:
        reason = f'carriers<{MIN_CARRIERS}'
    elif n_hom == len(g):
        reason = 'all_alt'
    else:
        reason = ''
    rows.append(dict(site_id=sid, key=key, gene=r.get('gene', ''), kind=r.get('kind', ''),
                     report_class=r.get('report_class', ''), condition=r.get('condition', ''), n_dogs=len(g),
                     n_het=n_het, n_hom=n_hom, af=f'{af:.4f}', flag=flag,
                     decision='skip' if reason else 'build', reason=reason))
    if not reason:
        jobs.append((sid, chrom, pos, ref, alt))
        with open(f'{OUT}/gt/{sid}.tsv', 'w') as o:
            for bs in sorted(g):
                o.write(f'{bs}\t{g[bs]}\n')

cols = list(rows[0])
with open(f'{OUT}/sites.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows:
        o.write('\t'.join(str(r[c]) for c in cols) + '\n')
with open(f'{OUT}/jobs.tsv', 'w') as o:
    for j in jobs:
        o.write('\t'.join(j) + '\n')
print(f'{len(rows)} keys; build {len(jobs)}; unmapped slice samples {len(unmapped)}')
print('skip reasons:', dict(collections.Counter(r['reason'].split('<')[0] for r in rows if r['reason'])))
print('built by kind:', dict(collections.Counter(r['kind'] for r in rows if r['decision'] == 'build')),
      '| flagged artefact genes:', sum(r['flag'] != '' and r['decision'] == 'build' for r in rows))
