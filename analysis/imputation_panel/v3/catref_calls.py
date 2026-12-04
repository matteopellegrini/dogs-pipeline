#!/usr/bin/env python3
"""Per-kit catalogue-reference calls (panel v3 step 7): the five sites whose catalogue-reference imputation passed
validation (2026-12-03), combined with the kit's own reads at the site.

    MC1R  cat411  chr5:64186728  G>A   e1, recessive red          coat stage E locus + omia entry
    CBD103 cat218 chr16:55468987 TGGG>T KB                        coat stage K locus, PRESENCE ONLY (one copy vs two is
                                                                  not reliable: Labradors 18/22 KB/KB, reads too sparse)
    TYRP1 cat349  chr11:33385200 C>T   bs, brown                  coat stage B locus (bs copies) + omia entry
    KRT71 cat280  chr27:44113063 G>A   c1, curly coat             trait stage 'curl' + omia entry
    ATP7B cat001  chr22:196868   G>A   copper toxicosis risk       omia entry

Per-kit file (written by catref_stage_prep.py, read by stage 13 via $CATREF_CALLS and by trait_stage.py --catref):
    site_id  chrom  pos  ref  alt  gp0  gp1  gp2      (GP of 0 / 1 / 2 ALT copies from catref_kits.sh; the site itself
                                                      was hidden from the kit, so the reads at it are independent)
posterior(): GP x read likelihood (per-read error 1%; reads given as ref / alt counts); a GP that a read contradicts
             is floored at 0.5% first.
conflicted(): the kit's reads contradict the GP's best genotype. When that leaves decide() undecided, every consumer
             (coat E/K/B, the curl trait, the omia table) shows the locus as NOT DETERMINED instead of falling back to
             its read-only call: one or two reads must not overrule a ~99.5% imputation, nor be overruled by it.
decide():    'coat'    -> argmax copies when its posterior >= 0.90 (stage 13's own bar), else None
             'disease' -> panel v3 report bars: clear when P(>=1) <= 0.2%, two copies at P(2) >= 90%,
                          one copy at P(>=1) >= 95% (and not two), else None (stays uncertain)
"""
import os

SITES = {
    'cat411': ('chr5', 64186728, 'G', 'A'),
    'cat218': ('chr16', 55468987, 'TGGG', 'T'),
    'cat349': ('chr11', 33385200, 'C', 'T'),
    'cat280': ('chr27', 44113063, 'G', 'A'),
    'cat001': ('chr22', 196868, 'G', 'A'),
}
ERR = 0.01
GP_FLOOR = 0.005   # applied only when the kit's reads contradict the GP's best genotype (posterior())


def load(path):
    """{site_id: {'chrom', 'pos', 'ref', 'alt', 'gp': [p0, p1, p2]}} or {} when there is no file."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 8:
            continue
        try:
            gp = [float(x) for x in f[5:8]]
        except ValueError:
            continue
        s = sum(gp)
        if s <= 0:
            continue
        out[f[0]] = dict(chrom=f[1], pos=int(f[2]), ref=f[3], alt=f[4], gp=[x / s for x in gp])
    return out


def conflicted(gp, ref_reads=0, alt_reads=0):
    r, a = int(ref_reads or 0), int(alt_reads or 0)
    g = max(range(3), key=lambda i: gp[i])
    return (a > 0 and g == 0) or (r > 0 and g == 2)


def posterior(gp, ref_reads=0, alt_reads=0, err=ERR, floor=GP_FLOOR):
    r, a = int(ref_reads or 0), int(alt_reads or 0)
    # Beagle rounds GP to 2 decimals, so a "certain" 1/0/0 can sit against the kit's own reads (an ALT read on an
    # imputed 0/0, a REF read on an imputed 1/1). Then the zeros are floored, so the reads can pull the call down to
    # undetermined instead of it staying 'high'. Without a conflicting read the GP is used as is (ATP7B's clear bar
    # needs P(>=1) <= 0.2%). 2026-12-03: 36 of 9,365 cohort site calls (catref_kit per-kit test found the case).
    if conflicted(gp, r, a):
        gp = [max(x, floor) for x in gp]
    lk = [((1 - err) ** r) * (err ** a), 0.5 ** (r + a), (err ** r) * ((1 - err) ** a)]
    q = [g * l for g, l in zip(gp, lk)]
    s = sum(q) or 1.0
    return [x / s for x in q]


def decide(q, kind='coat'):
    """-> (copies 0/1/2, confidence 'high'/'medium') or None."""
    if kind == 'disease':
        p1, p2 = 1 - q[0], q[2]
        if p1 <= 0.002:
            return 0, 'high'
        if p2 >= 0.90:
            return 2, 'high' if p2 >= 0.99 else 'medium'
        if p1 >= 0.95:
            return 1, 'high' if q[1] >= 0.99 else 'medium'
        return None
    g = max(range(3), key=lambda i: q[i])
    if q[g] < 0.90:
        return None
    return g, ('high' if q[g] >= 0.99 else 'medium')
