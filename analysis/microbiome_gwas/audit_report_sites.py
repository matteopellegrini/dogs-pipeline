#!/usr/bin/env python3
"""Bacterial-read audit of the reported (Panel v3 small-variant) sites, per dog shard.

    audit_report_sites.py SITES.tsv DOGS.tsv OUTDIR TASK NTASKS

SITES.tsv = reference_panel/panel_v3/bp_sites.tsv (site_id, chrom, pos, ref, alt, gene, ..., kind, ...)
DOGS.tsv  = dog, bcf, bam (work_mgwas/dense_dogs.tsv)

For every dog x site, counts reads the way the report caller sees them (bcftools mpileup -q 20 -Q 20,
no dups/secondary/supplementary/qcfail) plus MAPQ>=0 for context, and splits them into "foreign"
(>=4 mismatches beyond the variant's own indel bases, or a soft-clip >= 20 bp) vs clean reads.
Columns of the per-shard array (dogs x sites x 10):
  0 n_all   1 n_q20   2 foreign_all   3 foreign_q20
  4 ref_q20 5 alt_q20 (BQ>=20 at an SNV; for indels: reads with/without an indel at the site)
  6 ref_foreign_q20   7 alt_foreign_q20   8 mismatch_only_foreign_q20 (NM rule)   9 clip_only_foreign_q20
"""
import sys, os, numpy as np, pysam

SITES, DOGS, OUT, TASK, NT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
hdr = open(SITES).readline().rstrip('\n').split('\t')
ix = {k: i for i, k in enumerate(hdr)}
sites = []
for l in open(SITES):
    x = l.rstrip('\n').split('\t')
    if x[0] == 'site_id':
        continue
    sites.append((x[ix['chrom']], int(x[ix['pos']]), x[ix['ref']], x[ix['alt']]))
dogs = [l.split('\t')[0::2] for l in open(DOGS).read().split('\n') if l.strip()]
dogs = [(d.strip(), b.strip()) for d, b in dogs][TASK::NT]
A = '/u/project/pellegrini_archive/data/dogs_bams'
res = np.zeros((len(dogs), len(sites), 10), dtype=np.int32)
ok = np.zeros(len(dogs), bool)

for di, (dog, bam) in enumerate(dogs):
    if not os.path.exists(bam):
        bam = f'{A}/{dog}.markdup.bam'
    if not os.path.exists(bam):
        print('NO-BAM', dog, flush=True); continue
    try:
        bf = pysam.AlignmentFile(bam, 'rb')
    except Exception as e:
        print('BAM-ERR', dog, e, flush=True); continue
    ok[di] = True
    for si, (c, p, ref, alt) in enumerate(sites):
        snv = len(ref) == 1 and len(alt) == 1 and alt not in '.<'
        p0 = p - 1
        try:
            it = bf.fetch(c, p0, p0 + max(1, len(ref)))
        except ValueError:
            continue
        for r in it:
            if r.flag & 0x704 or r.is_unmapped:
                continue
            q20 = r.mapping_quality >= 20
            cig = r.cigartuples or []
            clip = max([n for o, n in cig if o == 4] + [0])
            indel_bases = sum(n for o, n in cig if o in (1, 2))
            nm = r.get_tag('NM') if r.has_tag('NM') else 0
            mm = nm - indel_bases
            fo_mm, fo_clip = mm >= 4, clip >= 20
            fo = fo_mm or fo_clip
            res[di, si, 0] += 1
            res[di, si, 2] += fo
            if not q20:
                continue
            res[di, si, 1] += 1
            res[di, si, 3] += fo
            res[di, si, 8] += fo_mm and not fo_clip
            res[di, si, 9] += fo_clip and not fo_mm
            allele = None
            if snv:
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if rp == p0:
                        if r.query_qualities is not None and r.query_qualities[qp] >= 20:
                            b = r.query_sequence[qp]
                            allele = 'r' if b == ref else 'a' if b == alt else None
                        break
            else:
                # indel: does the read carry an I/D starting within 1 bp of the anchor?
                rp, has = r.reference_start, False
                for o, n in cig:
                    if o in (0, 7, 8, 3):
                        rp += n
                    elif o == 2:
                        if abs(rp - (p0 + 1)) <= 1:
                            has = True
                        rp += n
                    elif o == 1:
                        if abs(rp - (p0 + 1)) <= 1:
                            has = True
                    if rp > p0 + len(ref) + 2:
                        break
                if r.reference_start < p0 and r.reference_end and r.reference_end > p0 + len(ref):
                    allele = 'a' if has else 'r'
            if allele == 'r':
                res[di, si, 4] += 1; res[di, si, 6] += fo
            elif allele == 'a':
                res[di, si, 5] += 1; res[di, si, 7] += fo
    bf.close()
    if di % 10 == 0:
        print(f'{di + 1}/{len(dogs)} {dog}', flush=True)

np.savez_compressed(f'{OUT}/audit_{TASK:03d}.npz', dogs=np.array([d for d, _ in dogs]), ok=ok, res=res)
print('AUDIT-DONE', TASK, ok.sum(), flush=True)
