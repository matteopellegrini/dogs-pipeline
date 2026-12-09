"""Sample labels for the step-2 genomes (cnv_te/sv_genomes.tsv), shared by gene_cn.py and te_merge.py.

kind: dog | village | wolf | jp_wolf | wolfdog | dingo | coyote
  - step-1b labels (cnv_te/step1b/genome_qc.tsv: kind, group = breed / wolf region, project) where the genome has one;
  - otherwise from the sv_genomes group column (GRAY_WOLF -> wolf/UNKNOWN, VILLAGE_* -> village, ...);
  - wolfdogs (Saarloos, Czechoslovakian) get their own kind; the Japanese museum wolves (C. l. hodophilax) are
    'jp_wolf': museum DNA (short, damaged inserts) behaves differently in depth and read-pair evidence, so they are
    reported apart from modern wolves and never pooled into the dog-vs-wolf tests.
depth: mapped depth (x) from sra_sv/<BS>.done.
"""
import csv, glob, os, re

DOGLIKE = ('dog', 'village')


def load(sv_genomes, step1_qc, proj_csv, sv_dir):
    rows = []
    with open(sv_genomes) as f:
        hdr = f.readline().lstrip('#').rstrip('\n').split('\t')
        for l in f:
            if l.startswith('#') or not l.strip():
                continue
            rows.append(dict(zip(hdr, l.rstrip('\n').split('\t'))))
    s1 = {r['biosample']: r for r in csv.DictReader(open(step1_qc), delimiter='\t')} if os.path.exists(step1_qc) else {}
    proj = {r['biosample']: r['bioprojects'].split(';')[0].split(',')[0] for r in csv.DictReader(open(proj_csv))}
    meta = {}
    for r in rows:
        bs, g, breed = r['biosample'], r['group'], r.get('breed', '')
        q = s1.get(bs)
        if q:
            kind, grp, pj = q['kind'], q['group'], q['project']
        else:
            pj = proj.get(bs, '?')
            if g == 'GRAY_WOLF':
                kind, grp = 'wolf', 'UNKNOWN'
            elif g in ('DINGO', 'NEW_GUINEA_SINGING_DOG'):
                kind, grp = 'dingo', g
            elif g == 'COYOTE':
                kind, grp = 'coyote', g
            elif g.upper().startswith('VILLAGE'):
                kind, grp = 'village', g
            else:
                kind, grp = 'dog', g
        if 'WOLFDOG' in g.upper():
            kind, grp = 'wolfdog', g
        if 'hodophilax' in breed:
            kind, grp = 'jp_wolf', 'JAPAN'
        depth = float('nan')
        d = f'{sv_dir}/{bs}.done'
        if os.path.exists(d):
            m = re.search(r'mapped=([0-9.]+)x', open(d).read())
            if m:
                depth = float(m.group(1))
        meta[bs] = dict(kind=kind, group=grp, project=pj or '?', depth=depth, breed=breed)
    return meta


def category(kind):
    """Pooled category used in the dog-vs-wolf tests."""
    return 'DOG' if kind in DOGLIKE else kind.upper()
