#!/usr/bin/env python3
"""Genotype-coverage QC: how much real genotype information a sample has.

Mean depth counts reads, not information. A library of 19-bp fragments, or one
full of bacterial reads, can report "0.1x" yet touch almost none of the SNPs
that imputation and the breed model use. This measures the information directly
at the breed-panel SNP sites (131k positions):

  sites_covered      panel sites with >=1 usable read (MAPQ>=30, BQ>=20, no
                     dups/secondary/supplementary; overlapping mates once)
  mean_gpmax         mean imputation confidence (max genotype probability)
                     over ALL panel sites
  frac_gp99          fraction of panel sites imputed with GPmax >= 0.99
  mismatch_pct       read vs imputed call disagreement at covered sites: a read
                     allele that contradicts a homozygous call. Normal samples
                     sit at 0.02-0.1%; bisulfite libraries, contamination or a
                     sample swap push it past 1%.

Tier (thresholds from the 2026-12 downsampling calibration; override via env):
  FAIL     sites_covered < GQ_LIMITED_SITES, or mean_gpmax < GQ_MIN_GPMAX,
           or mismatch_pct > GQ_MAX_MISMATCH
  LIMITED  sites_covered < GQ_PASS_SITES
  PASS     otherwise

usage: genotype_qc.py BAM IMPUTED_BCF OUT.json [POS_FILE] [REF_FASTA]
"""
import json, os, random, subprocess, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.environ.get('DOGS_ROOT', os.path.abspath(os.path.join(HERE, '..', '..')))


def tool(name):
    p = os.path.join(D, 'envs', 'genomics', 'bin', name)
    return p if os.path.exists(p) else name


def thresholds():
    g = lambda k, v: float(os.environ.get(k, v))
    return {'pass_sites': int(g('GQ_PASS_SITES', 10000)), 'limited_sites': int(g('GQ_LIMITED_SITES', 5000)),
            'min_gpmax': g('GQ_MIN_GPMAX', 0.90), 'max_mismatch_pct': g('GQ_MAX_MISMATCH', 1.0)}


def tier(r, t):
    reasons = []
    if r['sites_covered'] < t['limited_sites']:
        reasons.append(f"only {r['sites_covered']:,} of {r['total_sites']:,} panel SNPs have a usable read "
                       f"(minimum {t['limited_sites']:,})")
    if r['mean_gpmax'] < t['min_gpmax']:
        reasons.append(f"imputation confidence {r['mean_gpmax']:.3f} < {t['min_gpmax']}")
    if r['mismatch_pct'] > t['max_mismatch_pct']:
        reasons.append(f"reads disagree with imputed calls at {r['mismatch_pct']:.2f}% of sites "
                       f"(> {t['max_mismatch_pct']}%: converted DNA, contamination or sample mix-up)")
    if reasons:
        return 'FAIL', reasons
    if r['sites_covered'] < t['pass_sites']:
        return 'LIMITED', [f"{r['sites_covered']:,} panel SNPs covered (full report needs {t['pass_sites']:,})"]
    return 'PASS', []


def main():
    bam, bcf, out = sys.argv[1:4]
    pos = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] else os.path.join(D, 'reference_panel', 'breed_sites.pos')
    ref = sys.argv[5] if len(sys.argv) > 5 else os.path.join(D, 'canFam4_plusY.fa')
    random.seed(1)
    total = sum(1 for _ in open(pos))
    reads = {}
    p = subprocess.Popen([tool('samtools'), 'mpileup', '-A', '-l', pos, '-q', '30', '-Q', '20', '-B', '-f', ref, bam],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for line in p.stdout:
        c, ps, rb, n, bases = line.split('\t')[:5]
        if n == '0':
            continue
        b = []; j = 0; rb = rb.upper()
        while j < len(bases):
            ch = bases[j]
            if ch == '^': j += 2; continue
            if ch in '+-':
                k = j + 1; num = ''
                while bases[k].isdigit(): num += bases[k]; k += 1
                j = k + int(num); continue
            if ch in '.,': b.append(rb)
            elif ch.upper() in 'ACGT': b.append(ch.upper())
            j += 1
        if b:
            reads[(c, ps)] = random.choice(b)
    if p.wait() not in (0, None):
        sys.exit(f'genotype_qc: samtools mpileup failed on {bam}')
    q = subprocess.run([tool('bcftools'), 'query', '-T', pos, '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%GP]\n', bcf],
                       capture_output=True, text=True, check=True).stdout
    n_all = 0; gp_sum = 0.0; gp99 = 0
    cnt = Counter(); n_cov = het = 0
    for line in q.splitlines():
        c, ps, r, a, gt, gp = line.split('\t')
        try:
            m = max(float(v) for v in gp.split(','))
        except ValueError:
            continue
        n_all += 1; gp_sum += m; gp99 += m >= 0.99
        x = reads.get((c, ps))
        if x is None or ',' in a or x not in (r, a):
            continue
        cls = {'0/0': 'rr', '0/1': 'ra', '1/0': 'ra', '1/1': 'aa'}.get(gt.replace('|', '/'))
        if cls is None:
            continue
        n_cov += 1; het += cls == 'ra'; cnt[(cls, x == a)] += 1
    hom = n_cov - cnt[('ra', True)] - cnt[('ra', False)]
    r = {'method': 'Genotype coverage at the breed-panel SNP sites: reads with MAPQ>=30 and base quality >=20 '
                   '(duplicates excluded, overlapping mates counted once); imputation confidence = mean max '
                   'genotype probability over all panel sites; mismatch = reads contradicting a homozygous call.',
         'total_sites': total,
         'sites_covered': len(reads),
         'frac_sites_covered': round(len(reads) / total, 4) if total else 0,
         'sites_compared': n_cov,
         'mean_gpmax': round(gp_sum / n_all, 4) if n_all else 0.0,
         'frac_gp99': round(gp99 / n_all, 4) if n_all else 0.0,
         'imputed_het_pct_at_covered': round(100 * het / n_cov, 2) if n_cov else 0.0,
         'mismatch_pct': round(100 * (cnt[('rr', True)] + cnt[('aa', False)]) / hom, 3) if hom else 0.0}
    t = thresholds()
    r['tier'], r['reasons'] = tier(r, t)
    r['thresholds'] = t
    json.dump(r, open(out, 'w'), indent=1)
    print(f"genotype_qc: {r['tier']} sites={r['sites_covered']} gpmax={r['mean_gpmax']} "
          f"mismatch={r['mismatch_pct']}% {'; '.join(r['reasons'])}")


if __name__ == '__main__':
    main()
