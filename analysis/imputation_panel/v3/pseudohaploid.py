#!/usr/bin/env python3
"""Pseudo-haploid calls for genomes that cannot be phased into the panel (2026-12-02: Japanese wolves SAMD00434018/019,
museum libraries that map at ~15x but are nearly all duplicates, so only 3-8M panel sites are covered, mostly by 1-2 reads).

    pseudohaploid.py SITES_DIR OUT_DIR BCF [BCF ...]

Input: the streaming pipeline's direct calls at panel v2 sites (sra_panel/<id>.panel_sites.bcf: mpileup -q30 -Q20 on the
markdup BAM, call -m -C alleles; read counts were not kept). One allele per covered site: a homozygous call gives its
allele, a heterozygous call a random one of its two (seeded per sample), i.e. one random chromosome, as in ancient-DNA
pseudo-haploid calling. Hom-ref records carry ALT '.', so the panel ALT is taken from SITES_DIR/chrN.tsv.gz.
Output OUT_DIR/<id>.ph.tsv.gz: CHROM POS REF ALT allele(0/1) DP TV(1 = transversion; museum DNA damage is C>T/G>A,
so f-statistics on these genomes should use TV=1 only).
"""
import gzip, os, random, subprocess, sys

SITES, OUT = sys.argv[1:3]
BCFS = sys.argv[3:]
os.makedirs(OUT, exist_ok=True)
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
alt_of = {}
for c in range(1, 39):
    for l in gzip.open(f'{SITES}/chr{c}.tsv.gz', 'rt'):
        ch, pos, al = l.rstrip('\n').split('\t')[:3]
        r, a = al.split(',')[:2]
        alt_of[(ch, int(pos))] = (r, a)
print(f'{len(alt_of)} panel sites', flush=True)
for bcf in BCFS:
    sid = os.path.basename(bcf).split('.')[0]
    rng = random.Random(sid)
    p = subprocess.Popen(['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%DP]\n', bcf], stdout=subprocess.PIPE, text=True)
    n = het = tv = skip = 0
    dps = {}
    with gzip.open(f'{OUT}/{sid}.ph.tsv.gz.tmp', 'wt') as w:
        w.write('#CHROM\tPOS\tREF\tALT\tallele\tDP\tTV\n')
        for l in p.stdout:
            ch, pos, ref, alt, gt, dp = l.rstrip('\n').split('\t')
            s = alt_of.get((ch, int(pos)))
            if s is None or ref != s[0] or (alt != '.' and alt != s[1]) or dp in ('.', '') or int(dp) < 1:
                skip += 1
                continue
            g = gt.replace('|', '/')
            if g == '0/0':
                a = 0
            elif g == '1/1':
                a = 1
            elif g in ('0/1', '1/0'):
                a = rng.randrange(2); het += 1
            else:
                skip += 1
                continue
            t = int((s[0], s[1]) not in TS)
            w.write(f'{ch}\t{pos}\t{s[0]}\t{s[1]}\t{a}\t{dp}\t{t}\n')
            n += 1; tv += t
            d = min(int(dp), 10); dps[d] = dps.get(d, 0) + 1
    p.wait()
    os.replace(f'{OUT}/{sid}.ph.tsv.gz.tmp', f'{OUT}/{sid}.ph.tsv.gz')
    print(f'PH {sid} sites={n} transversions={tv} het_calls={het} ({het / max(n, 1):.4f}) skipped={skip} '
          f'DP: ' + ' '.join(f'{k}{"+" if k == 10 else ""}:{v / n:.3f}' for k, v in sorted(dps.items())), flush=True)
