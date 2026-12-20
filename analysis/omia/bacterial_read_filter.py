#!/usr/bin/env python3
"""Re-count the caller's reads at the Panel v3 sites that oral-bacteria reads map onto, without those reads.

    bacterial_read_filter.py SITES.tsv BAM FASTA ALLELES.tsv.gz KIT_DIR

At a handful of catalogue sites (reference_panel/panel_v3/bacterial_sites.tsv, from the 2026-12-19 audit of 1,091
customer BAMs: analysis/microbiome_gwas/audit_report_sites.py) up to 84% of the MAPQ>=20 reads are bacterial, the
site depth rises with the swab's bacterial load (up to 44x the dog's genome depth) and every bacterial read carries
the REFERENCE base. Left in, they make a bacteria-heavy swab look confidently clear, and would drown a true carrier.

Bacterial ("foreign") reads are recognised as in the audit: >= 4 mismatches beyond the read's own indel bases, or a
soft-clip >= 20 bp. Reads within 50 bp of each listed site are filtered that way into a small BAM, the SAME
bcftools mpileup | call | norm | query pipeline as panel_v3_kit.sh is rerun on it at the listed sites only, and the
rows of KIT_DIR/reads.tsv.gz for those sites are replaced (a site left with no clean read gets no row = 0 reads,
which the scorer treats like any uncovered site: breed prior and imputation). Everything else is untouched.
KIT_DIR/bacterial_reads.tsv records, per listed site, the caller-eligible reads (MAPQ>=20) and how many were dropped.
"""
import sys, os, gzip, subprocess, tempfile, shutil
import pysam

SITES, BAM, FASTA, ALLELES, K = sys.argv[1:6]
PAD = 50
sites = []
for l in open(SITES):
    x = l.rstrip('\n').split('\t')
    if x[0] == 'chrom' or l.startswith('#'):
        continue
    sites.append((x[0], int(x[1]), x[2], x[3]))
if not sites:
    sys.exit(0)

bf = pysam.AlignmentFile(BAM, 'rb')
order = {c: i for i, c in enumerate(bf.references)}
sites.sort(key=lambda s: (order.get(s[0], 1 << 30), s[1]))


def foreign(r):
    cig = r.cigartuples or []
    clip = max([n for o, n in cig if o == 4] + [0])
    indel = sum(n for o, n in cig if o in (1, 2))
    nm = r.get_tag('NM') if r.has_tag('NM') else 0
    return clip >= 20 or nm - indel >= 4


tmp = tempfile.mkdtemp(prefix='bactfilt.', dir=os.environ.get('TMPDIR'))
try:
    keep, seen, stats = [], set(), []
    for c, p, ref, alt in sites:
        n_q20 = n_drop = 0
        if c in order:
            for r in bf.fetch(c, max(0, p - 1 - PAD), p - 1 + max(1, len(ref)) + PAD):
                if r.flag & 0x704 or r.is_unmapped:
                    continue
                at_site = r.reference_start <= p - 1 < (r.reference_end or 0)
                fo = foreign(r)
                if at_site and r.mapping_quality >= 20:
                    n_q20 += 1; n_drop += fo
                if fo:
                    continue
                k = (r.query_name, r.flag, r.reference_id, r.reference_start)
                if k not in seen:
                    seen.add(k); keep.append(r)
        stats.append((c, p, ref, alt, n_q20, n_drop))
    keep.sort(key=lambda r: (r.reference_id, r.reference_start))
    fb = os.path.join(tmp, 'clean.bam')
    with pysam.AlignmentFile(fb, 'wb', header=bf.header) as out:
        for r in keep:
            out.write(r)
    pysam.index(fb)
    reg = os.path.join(tmp, 'sites.regions.tsv')
    with open(reg, 'w') as f:
        for c, p, *_ in sites:
            f.write(f'{c}\t{p}\n')
    cmd = (f'bcftools mpileup -f "{FASTA}" -R "{reg}" -q 20 -Q 20 -B -m 1 -d 1000 -a FORMAT/AD,FORMAT/DP -Ou "{fb}" 2>/dev/null'
           f' | bcftools call -m -A -C alleles -T "{ALLELES}" -Ou 2>/dev/null'
           f' | bcftools norm -f "{FASTA}" -Ou 2>/dev/null'
           f" | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n'")
    new = [l for l in subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout.splitlines() if l]
    listed = {(c, str(p)) for c, p, *_ in sites}
    src = os.path.join(K, 'reads.tsv.gz')
    with gzip.open(src, 'rt') as f:
        lines = f.read().splitlines()
    hdr, body = lines[0], lines[1:]
    old = [l for l in body if tuple(l.split('\t')[:2]) in listed]
    body = [l for l in body if tuple(l.split('\t')[:2]) not in listed]
    new = [l for l in new if tuple(l.split('\t')[:2]) in listed]
    body += new
    body.sort(key=lambda l: (order.get(l.split('\t')[0], 1 << 30), int(l.split('\t')[1])))
    with gzip.open(src + '.tmp', 'wt') as f:
        f.write('\n'.join([hdr] + body) + '\n')
    os.replace(src + '.tmp', src)
    oldad = {tuple(l.split('\t')[:2]): l.split('\t')[4] for l in old}
    newad = {tuple(l.split('\t')[:2]): l.split('\t')[4] for l in new}
    with open(os.path.join(K, 'bacterial_reads.tsv'), 'w') as f:
        f.write('chrom\tpos\tref\talt\tq20_reads\tbacterial_dropped\tAD_before\tAD_after\n')
        for c, p, ref, alt, n, d in stats:
            f.write(f'{c}\t{p}\t{ref}\t{alt}\t{n}\t{d}\t{oldad.get((c, str(p)), "-")}\t{newad.get((c, str(p)), "-")}\n')
    print(f'bacterial filter: {len(sites)} sites, dropped {sum(s[5] for s in stats)} of {sum(s[4] for s in stats)} '
          f'MAPQ>=20 reads', file=sys.stderr)
finally:
    shutil.rmtree(tmp, ignore_errors=True)
