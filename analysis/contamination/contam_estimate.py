#!/usr/bin/env python3
"""Fraction of a second dog's DNA in a low-pass sample, from read counts pooled over panel SNPs.

At ~1 read per site a single site cannot show the 0 / 0.5 / 1 allele-balance peaks of a one-genome dog, but
pooled over ~700k panel SNPs the reads still carry the signal. If a fraction c of the reads comes from another
dog, then at a site where this dog is homozygous the reads show the other allele at rate  e + c*q, with e the
sequencing/mapping error and q the panel frequency of the other allele (the contaminant carries it with that
probability). e does not depend on q and c does, so the two separate.

  A  hom-site fit:  sites the imputation calls homozygous with GP >= 0.99; binomial fit of rate e + c*q.
  B  mixture fit:   every covered site; this dog's genotype weighted by its imputed GP, the other dog's by
                    Hardy-Weinberg at the panel frequency; reads binomial at (1-c)g/2 + c*h/2 with error e.
Both use the imputed genotypes, which saw the same (contaminated) reads, and mis-imputed hets look like
contamination, so neither is unbiased at low depth: analysis/contamination/ calibrates them on synthetic
mixtures (cluster/contam_calib.sh). Spread: jackknife over chromosomes.

Usage: contam_estimate.py --bam BAM --bcf IMPUTED.bcf --sites SITES.tsv --ref FASTA --out OUT.json [--npz OUT.npz]
       contam_estimate.py --from-npz COUNTS.npz --out OUT.json
SITES.tsv: CHROM POS REF ALT P (P = panel ALT frequency; autosomal biallelic SNPs).
"""
import argparse, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import logsumexp

GP_HOM = 0.99


def counts_for_chrom(a, chrom, targets):
    cmd = (f"{a.bcftools} mpileup -f {a.ref} -r {chrom} -T {targets} -q 20 -Q 20 -a FORMAT/AD -d 500 -Ou {a.bam} 2>/dev/null"
           f" | {a.bcftools} query -f '%POS\\t%REF\\t%ALT\\t[%AD]\\n'")
    out = {}
    for line in subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.splitlines():
        pos, ref, alts, ad = line.split('\t')
        ad = ad.split(',')
        out[int(pos)] = (ref, alts.split(','), [int(x) if x != '.' else 0 for x in ad])
    return chrom, out


def load(a):
    sites = {}
    for line in open(a.sites):
        c, p, r, al, f = line.rstrip('\n').split('\t')[:5]
        sites[(c, int(p))] = (r, al, float(f))
    chroms = sorted({c for c, _ in sites}, key=lambda c: int(c[3:]) if c[3:].isdigit() else 99)
    tmp = tempfile.mkdtemp(dir=os.path.dirname(os.path.abspath(a.out)))
    targets = os.path.join(tmp, 'targets.tsv')
    with open(targets, 'w') as f:
        for (c, p) in sorted(sites, key=lambda x: (chroms.index(x[0]), x[1])):
            f.write(f"{c}\t{p}\n")
    with ThreadPoolExecutor(a.threads) as ex:
        reads = dict(ex.map(lambda c: counts_for_chrom(a, c, targets), chroms))
    gp = {}
    q = subprocess.run(f"{a.bcftools} query -T {targets} -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GP]\\n' {a.bcf}",
                       shell=True, capture_output=True, text=True)
    for line in q.stdout.splitlines():
        c, p, r, al, g = line.split('\t')
        k = (c, int(p))
        if k in sites and sites[k][0] == r and sites[k][1] == al and g != '.':
            gp[k] = [float(x) for x in g.split(',')[:3]]
    os.remove(targets); os.rmdir(tmp)
    rows = []
    for (c, p), (r, al, f) in sites.items():
        if (c, p) not in gp or c not in reads or p not in reads[c]:
            continue
        rref, ralts, ad = reads[c][p]
        if rref != r:
            continue
        k = ad[ralts.index(al) + 1] if al in ralts else 0
        n = ad[0] + k
        if n == 0:
            continue
        rows.append((chroms.index(c), n, k, f, *gp[(c, p)]))
    arr = np.array(rows, dtype=float)
    return dict(chrom=arr[:, 0].astype(int), n=arr[:, 1], k=arr[:, 2], p=arr[:, 3], gp=arr[:, 4:7]), chroms


def fit_hom(d, mask=None):
    m = np.ones(len(d['n']), bool) if mask is None else mask
    homr, homa = (d['gp'][:, 0] >= GP_HOM) & m, (d['gp'][:, 2] >= GP_HOM) & m
    n = np.concatenate([d['n'][homr], d['n'][homa]])
    k = np.concatenate([d['k'][homr], d['n'][homa] - d['k'][homa]])     # reads showing the other allele
    q = np.concatenate([d['p'][homr], 1 - d['p'][homa]])                # its panel frequency
    def nll(x):
        r = np.clip(x[0] + x[1] * q, 1e-9, 1 - 1e-9)
        return -(k * np.log(r) + (n - k) * np.log1p(-r)).sum()
    best = min((minimize(nll, x0, method='L-BFGS-B', bounds=[(1e-6, 0.2), (0, 0.6)]) for x0 in ([1e-3, 0.0], [5e-3, 0.05], [1e-3, 0.3])),
               key=lambda r: r.fun)
    return dict(e=float(best.x[0]), c=float(best.x[1]), sites=int(len(n)), reads=int(n.sum()),
                other_frac=float(k.sum() / max(n.sum(), 1)))


def fit_mix(d, mask=None, e=None):
    """Full fit over (c, e); with e given (the jackknife), a 1-D fit over c only."""
    m = np.ones(len(d['n']), bool) if mask is None else mask
    n, k, p, gp = d['n'][m], d['k'][m], d['p'][m], np.clip(d['gp'][m], 1e-6, 1)
    lg = np.log(gp / gp.sum(1, keepdims=True))
    lh = np.log(np.clip(np.stack([(1 - p) ** 2, 2 * p * (1 - p), p ** 2], 1), 1e-12, 1))
    def ll(c, e):
        terms = []
        for g in range(3):
            for h in range(3):
                a = (1 - c) * g / 2 + c * h / 2
                a = a * (1 - e) + (1 - a) * e
                terms.append(lg[:, g] + lh[:, h] + k * np.log(a) + (n - k) * np.log1p(-a))
        return logsumexp(np.stack(terms, 1), axis=1).sum()
    if e is None:
        best = min((minimize(lambda x: -ll(*x), x0, method='L-BFGS-B', bounds=[(0, 0.5), (1e-6, 0.1)]) for x0 in ([0.0, 1e-3], [0.1, 1e-3])),
                   key=lambda r: r.fun)
        c, e = best.x
        f = -best.fun
    else:
        r = minimize_scalar(lambda c: -ll(c, e), bounds=(0, 0.5), method='bounded', options={'xatol': 1e-5})
        c, f = r.x, -r.fun
    return dict(c=float(c), e=float(e), llr=float(f - ll(0.0, e)))


def jackknife(d, nchrom, fn, key='c', **kw):
    vals = np.array([fn(d, d['chrom'] != i, **kw)[key] for i in range(nchrom) if (d['chrom'] == i).any()])
    g = len(vals)
    return float(np.sqrt((g - 1) / g * ((vals - vals.mean()) ** 2).sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bam'); ap.add_argument('--bcf'); ap.add_argument('--sites'); ap.add_argument('--ref')
    ap.add_argument('--from-npz', help='refit from saved counts instead of counting again')
    ap.add_argument('--out', required=True); ap.add_argument('--npz')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--bcftools', default=os.environ.get('BCFTOOLS', 'bcftools'))
    ap.add_argument('--meta', help='JSON merged into the output (e.g. true fraction of a synthetic mixture)')
    a = ap.parse_args()
    if a.from_npz:
        z = np.load(a.from_npz)
        d, chroms = {k: z[k] for k in ('chrom', 'n', 'k', 'p', 'gp')}, list(z['chroms'])
    else:
        d, chroms = load(a)
    if a.npz and not a.from_npz:
        np.savez_compressed(a.npz, chroms=np.array(chroms), **{k: v for k, v in d.items()})
    out = json.load(open(a.meta)) if a.meta else {}
    out.update(sites_covered=int(len(d['n'])), mean_reads_per_site=float(d['n'].mean()),
               hom=fit_hom(d), mix=fit_mix(d))
    out['hom']['c_se'] = jackknife(d, len(chroms), fit_hom)
    out['mix']['c_se'] = jackknife(d, len(chroms), fit_mix, e=out['mix']['e'])
    json.dump(out, open(a.out, 'w'), indent=1)
    print(json.dumps(out))


if __name__ == '__main__':
    main()
