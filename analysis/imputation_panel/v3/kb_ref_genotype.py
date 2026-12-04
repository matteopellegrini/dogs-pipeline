#!/usr/bin/env python3
"""Re-genotype the catalogue-reference dogs at the CBD103 KB deletion (cat218) from reads that span the whole G run.

    kb_ref_genotype.py count SLICES.list OUT_COUNTS.tsv        (sbatch: one pass over the read slices)
    kb_ref_genotype.py call  COUNTS.tsv OLD_GT.tsv OUT_GT.tsv SCAFFOLD_SAMPLES   (BioSample <tab> GT, catref_sites.py format)

The KB allele is a 3-bp deletion inside a G5 run (canFam4 chr16:55468988-55468992, GGGGG -> GG; catalogue key
chr16:55468987 TGGG>T). The forced-allele pileup behind catref/gt/cat218.tsv counts reads that stop inside the run as
reference: 40 of 227 reference Labradors (a KB/KB breed) came out 0/1, and the imputation learned that, calling
KB/KB Labradors heterozygous (2026-12-03). Here a read counts only if it holds both flanks of the run
(seq_allele_caller.py 'run' logic: ref = G5, alt = G2, other lengths = 'other').

Calls are allele-fraction BANDS, not a 50:50 het model. The spanning-read fraction f = alt / (ref + alt) is bimodal at
1.0 and ~0.7-0.8 in KB/KB breeds (Labrador/Flat-coat/Newfoundland: 43 of 70 dogs >= 0.95, 20 at 0.65-0.95 with >= 10
reads), i.e. a copy-number variant of the beta-defensin region adds a deletion-free copy in some dogs; ky breeds sit at
0 (36 of 44). Bands: f < 0.10 -> 0/0; 0.25 <= f < 0.60 -> 0/1; f >= 0.85 -> 1/1; anything else, or < MIN_DP (6)
spanning reads, is left out of the reference (a KB/KB dog with an extra copy must not be taught as a het).
For 6-9 reads the 0/0 and 1/1 bands need zero reads of the other allele.
Slice BAM names are mapped to BioSamples as in catref_sites.py (own BioSample-named slice first, else run -> BioSample).
"""
import glob, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'omia'))
import seq_allele_caller as sac

KB = {'cat218': dict(chrom='chr16', pos=55468988, run=(r'GCAGGAAAT(G+)AATTATAAATAC', 5, 2))}
MIN_DP = 6


def count(slices, out):
    sac.SITES.clear(); sac.SITES.update(KB)          # this run counts the KB site only
    lst = out + '.list'
    with open(lst, 'w') as w:
        for b in open(slices).read().split():
            w.write(f'{os.path.basename(b)[:-4]}\t{b}\n')
    sac.main(lst, out)


def run2bs_map():
    m = {}
    for path in glob.glob('logs/sra_*.tsv') + glob.glob('analysis/imputation_panel/panel_v3_*.tsv') + \
            glob.glob('analysis/imputation_panel/pilot_v3_dogs.tsv'):
        for line in open(path):
            f = line.rstrip('\n').split('\t')
            if line.startswith('#') or not f[0].startswith(('SAM', 'SRS', 'ERS', 'DRS')):
                continue
            for x in f[5:]:
                for r in x.split(','):
                    if re.fullmatch(r'[SDE]RR\d+', r.strip()):
                        m.setdefault(r.strip(), f[0])
    return m


def call(counts, old_gt, out, scaffold):
    old = dict(l.rstrip('\n').split('\t')[:2] for l in open(old_gt) if l.strip())
    scaf = set(open(scaffold).read().split())
    r2b = run2bs_map()
    reads = {}
    rows = [l.rstrip('\n').split('\t') for l in open(counts)]
    head = rows[0]
    i_s, i_site, i_r, i_a = head.index('sample'), head.index('site_id'), head.index('ref_reads'), head.index('alt_reads')
    own = {x[i_s] for x in rows[1:] if not re.fullmatch(r'[SDE]RR\d+', x[i_s])}
    for x in rows[1:]:
        if x[i_site] != 'cat218':
            continue
        s = x[i_s]
        bs = s if not re.fullmatch(r'[SDE]RR\d+', s) else (None if r2b.get(s) in own else r2b.get(s))
        if bs is None:
            continue
        r, a = int(x[i_r]), int(x[i_a])
        pr, pa = reads.get(bs, (0, 0)); reads[bs] = (pr + r, pa + a)
    n = {'kept': 0, 'not_in_scaffold': 0, 'low_depth': 0, 'between_bands': 0, 'changed': 0, 'new': 0}
    change = {}
    with open(out, 'w') as w:
        for bs in sorted(reads):
            r, a = reads[bs]
            if bs not in scaf:
                n['not_in_scaffold'] += 1; continue
            if r + a < MIN_DP:
                n['low_depth'] += 1; continue
            f = a / (r + a); deep = r + a >= 10
            if (f < 0.10 and (deep or a == 0)):
                gt = '0/0'
            elif 0.25 <= f < 0.60:
                gt = '0/1'
            elif f >= 0.85 and (deep or r == 0):
                gt = '1/1'
            else:
                n['between_bands'] += 1; continue
            w.write(f'{bs}\t{gt}\n'); n['kept'] += 1
            if bs not in old:
                n['new'] += 1
            elif old[bs] != gt:
                n['changed'] += 1; change[(old[bs], gt)] = change.get((old[bs], gt), 0) + 1
    print('KB re-genotype:', n, '| old -> new:', change)


if __name__ == '__main__':
    {'count': count, 'call': call}[sys.argv[1]](*sys.argv[2:])
