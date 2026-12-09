#!/usr/bin/env python3
"""Step 2b: non-reference transposon (TE) insertion evidence from one genome's sra_sv/<BS>.inform.bam.

  te_calls.py --build-map rmsk.txt.gz REF.fa.fai OUT.npz     (once: UCSC canFam4 RepeatMasker -> 50 bp TE-class map)
  te_calls.py MAP.npz <BS>.inform.bam OUT.tsv.gz             (per genome)

A TE that is in this dog but not in the reference shows up as reads in unique sequence (MAPQ >= 20, "anchors")
whose partner lands in copies of that TE family elsewhere in the genome:
  - discordant pairs: anchor mapped, mate mapped to another chromosome or > 2 kb away, mate inside a TE;
    a forward-strand anchor points at an insertion to its right (L evidence), a reverse-strand one to its left (R);
  - split reads: anchor soft-clipped >= 20 bp whose supplementary alignment ([SA], > 2 kb away) is inside a TE;
    gives the breakpoint to the base (SL: clip on the right, SR: clip on the left).
Evidence is grouped per (chromosome, TE class) and clustered (gap <= 500 bp). Each cluster is one candidate:
  chrom bp te nL nR nSL nSR span refnear
refnear = a reference copy of the same TE class within 300 bp of bp: the usual false positive (reads from a
reference copy whose partner was misplaced into another copy), kept here and filtered in te_merge.py.
The caller uses only reads that both the v1 and v2 read filters of sra-sv-keep.sh keep (discordant pairs and [SA]
reads), so it gives the same result before and after sv_refilter.

TE classes (young, polymorphic dog families get their own class):
  SINEC (all SINEC subfamilies: reads of young SINEC_Cf copies often place their partner in older look-alike SINEC copies), SINE (other: MIR), L1, LINE (other), ERV (LTR/ERV*), LTR (other), DNA
"""
import collections, gzip, re, sys
import numpy as np

RES = 50
NAMES = ['', 'SINEC', 'SINE', 'L1', 'LINE', 'ERV', 'LTR', 'DNA']
FILL_ORDER = [7, 6, 4, 2, 5, 3, 1]          # low to high priority: a later class overwrites an overlapping earlier one
MINQ, MINCLIP, FAR, GAP, REFWIN = 20, 20, 2000, 500, 300


def classify(name, cls, fam):
    cls = cls.rstrip('?')
    if cls == 'SINE':
        return 1 if name.startswith('SINEC') else 2
    if cls == 'LINE':
        return 3 if fam == 'L1' else 4
    if cls == 'LTR':
        return 5 if fam.startswith('ERV') else 6
    if cls == 'DNA':
        return 7
    return 0


def build_map(rmsk, fai, out):
    size = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
    chroms = [c for c in size if re.fullmatch(r'chr(\d+|X)', c)]
    arr = {c: np.zeros(size[c] // RES + 1, np.int8) for c in chroms}
    by = collections.defaultdict(list)
    n = collections.Counter()
    for l in gzip.open(rmsk, 'rt'):
        f = l.split('\t')
        c = f[5]
        if c not in arr:
            continue
        code = classify(f[10], f[11], f[12])
        if code:
            by[code].append((c, int(f[6]), int(f[7])))
            n[NAMES[code]] += 1
    for code in FILL_ORDER:
        for c, s, e in by[code]:
            arr[c][s // RES:(e - 1) // RES + 1] = code
    np.savez_compressed(out, **arr)
    print('TE copies per class:', dict(n), file=sys.stderr)


def call(mapf, bamf, outf):
    import pysam
    M = dict(np.load(mapf))

    def te(c, p):
        a = M.get(c)
        if a is None or p < 0:
            return 0
        i = p // RES
        return int(a[i]) if i < len(a) else 0

    def te_read(c, p):                       # a partner read of ~100-150 bp starting at p
        a, b = te(c, p), te(c, p + 100)
        if a and b:
            return a if FILL_ORDER.index(a) >= FILL_ORDER.index(b) else b
        return a or b

    ev = collections.defaultdict(list)
    bam = pysam.AlignmentFile(bamf)
    n = collections.Counter()
    for r in bam.fetch(until_eof=True):
        if r.flag & 0xD04 or r.mapping_quality < MINQ:    # unmapped, secondary, duplicate, supplementary
            continue
        c = r.reference_name
        if c not in M:
            continue
        n['anchor_reads'] += 1
        if r.is_paired and not r.mate_is_unmapped and not r.is_proper_pair:
            mc, mp = r.next_reference_name, r.next_reference_start
            if mc != c or abs(mp - r.reference_start) > FAR:
                code = te_read(mc, mp)
                if code:
                    n['disc'] += 1
                    if r.is_reverse:
                        ev[(c, code)].append((r.reference_start, 1))   # R
                    else:
                        ev[(c, code)].append((r.reference_end, 0))     # L
        if r.has_tag('SA'):
            cig = r.cigartuples
            lc = cig[0][1] if cig[0][0] == 4 else 0
            rc = cig[-1][1] if cig[-1][0] == 4 else 0
            if max(lc, rc) >= MINCLIP:
                sa = r.get_tag('SA').split(';')[0].split(',')
                sc, sp = sa[0], int(sa[1]) - 1
                if sc != c or abs(sp - r.reference_start) > FAR:
                    code = te_read(sc, sp)
                    if code:
                        n['split'] += 1
                        if rc >= lc:
                            ev[(c, code)].append((r.reference_end, 2))  # SL
                        else:
                            ev[(c, code)].append((r.reference_start, 3))  # SR
    out = gzip.open(outf + '.tmp', 'wt')
    out.write('chrom\tbp\tte\tnL\tnR\tnSL\tnSR\tspan\trefnear\n')
    ncl = 0
    for (c, code), L in sorted(ev.items()):
        L.sort()
        i = 0
        while i < len(L):
            j = i + 1
            while j < len(L) and L[j][0] - L[j - 1][0] <= GAP:
                j += 1
            cl = L[i:j]
            k = [0, 0, 0, 0]
            for _, t in cl:
                k[t] += 1
            sp = [p for p, t in cl if t >= 2]
            if sp:
                bp = int(np.median(sp))
            elif k[0] and k[1]:
                bp = (max(p for p, t in cl if t == 0) + min(p for p, t in cl if t == 1)) // 2
            elif k[0]:
                bp = max(p for p, t in cl if t == 0)
            else:
                bp = min(p for p, t in cl if t == 1)
            refnear = int(any(te(c, bp + d) == code for d in range(-REFWIN, REFWIN + 1, RES)))
            out.write(f'{c}\t{bp}\t{NAMES[code]}\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{cl[-1][0] - cl[0][0]}\t{refnear}\n')
            ncl += 1
            i = j
    out.close()
    import os
    os.replace(outf + '.tmp', outf)
    print(f'{bamf}: {dict(n)} -> {ncl} clusters', file=sys.stderr)


if __name__ == '__main__':
    if sys.argv[1] == '--build-map':
        build_map(*sys.argv[2:5])
    else:
        call(*sys.argv[1:4])
