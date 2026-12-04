#!/usr/bin/env python3
"""
Stage 13b: single-gene physical traits -> traits_result.json (Embark-style
"Traits" section: coat type, body features, body size genes, performance).

  trait_stage.py <trait_catalog.json> <out.json> --bcf <imputed.bcf> --bam <markdup.bam>
                 [--omia <omia_result.json with Panel v3 calls>]
                 [--sex male|female] [--catref <per-kit catref_calls file (KRT71 curl from the catalogue reference)>]

Genotyping engines (chosen per locus by its `type`):
  snp / small indel   Dog10K-imputed GT when the site is in the panel and
                      max(GP) >= 0.8, else a BAM pileup (MQ>=20, BQ>=20);
                      indels are read from CIGAR at the position.
  ins (structural)    reads carrying an insertion of ~len at the breakpoint OR
                      soft-clipped at it, vs reads spanning it cleanly.
  cnv_dup / cnv_del   mean depth over the event vs the flanks (BAM), copy-number
                      ratio -> 1.0 normal, ~1.5 het dup, ~0.5 het del, ~0 hom del.
  panel_v3            the dog's Panel v3 call for catalogue `site_id`, read from
                      omia_result.json (--omia), so a trait card and the health
                      report never disagree (FGF4 retrogenes, hair ridge, SGK3).
Each trait's interpretation is a rule in interpret() keyed by trait id, or, for
catalogue-driven traits, the entry's own `rule` (recessive / dominant / additive)
with alt_label, ref_label and pheno_alt2 / pheno_het / pheno_ref2; the catalogue
carries coordinates, alleles and copy. Calls carry a confidence and
the evidence (source, reads, GP) so the report can say how sure we are.
"""
import json, os, sys, math
import numpy as np
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'imputation_panel', 'v3'))
import catref_calls as _crc
CONFLICT_SRC = 'catalogue reference vs reads disagree'
CATREF = {}       # --catref <per-kit catref_calls file>: validated catalogue-reference calls (KRT71 curl), else empty

MIN_GP = 0.8
MIN_BQ, MIN_MQ = 20, 20


# ───────────────────────── genotyping engines ─────────────────────────
def imputed_gt(bcf, chrom, pos, ref, alt):
    """-> (n_alt, max_gp, gt_str) or None if site absent / different alleles"""
    if bcf is None: return None
    try:
        for rec in bcf.fetch(chrom, pos - 1, pos):
            if rec.pos != pos: continue
            if not (rec.ref == ref and alt in rec.alts):
                # allow the swapped orientation
                if rec.ref == alt and ref in rec.alts:
                    s = rec.samples[0]; gt = s.get('GT'); gp = s.get('GP')
                    if gt is None or None in gt: return None
                    n_alt = 2 - sum(1 for a in gt if a and a > 0)
                    return n_alt, (max(gp) if gp else None), '|'.join(str(a) for a in gt) + ' (swapped)'
                continue
            s = rec.samples[0]; gt = s.get('GT'); gp = s.get('GP')
            if gt is None or None in gt: return None
            n_alt = sum(1 for a in gt if a and a > 0)
            return n_alt, (max(gp) if gp else None), '|'.join(str(a) for a in gt)
    except ValueError:
        return None
    return None


def pileup_bases(bam, chrom, pos):
    counts = {}
    for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_base_quality=MIN_BQ,
                          min_mapping_quality=MIN_MQ, ignore_overlaps=True):
        if col.reference_pos != pos - 1: continue
        for r in col.pileups:
            if r.is_del or r.is_refskip or r.query_position is None: continue
            b = r.alignment.query_sequence[r.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
    return counts


def cigar_indel_counts(bam, chrom, pos, kind, length, tol=None):
    """Reads with a deletion ('del') or insertion ('ins') of ~length near pos, OR soft-clipped
    inside the event window (an insertion the aligner would not gap), vs reads that span the
    whole event window [pos-5, pos+length+5] cleanly. -> (n_event, n_span)"""
    if tol is None: tol = max(3, length + 2) if kind == 'ins' else max(3, min(length, 20))
    w0, w1 = pos - 1 - tol, pos - 1 + (length if kind == 'del' else length) + tol   # 0-based window
    n_event = n_span = 0
    for r in bam.fetch(chrom, max(0, pos - 300), pos + length + 300):
        if r.mapping_quality < MIN_MQ or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if r.reference_end <= w0 or r.reference_start >= w1: continue
        rp = r.reference_start; hit = False; first = True
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):        # M/=/X
                rp += ln
            elif op == 2:              # D
                if kind == 'del' and abs(rp - (pos - 1)) <= tol and abs(ln - length) <= max(2, length // 4): hit = True
                rp += ln
            elif op == 1:              # I
                if kind == 'ins' and abs(rp - (pos - 1)) <= tol and abs(ln - length) <= max(2, length // 4): hit = True
            elif op == 3:              # N
                rp += ln
            elif op == 4:              # S: soft clip at the breakpoint = evidence only for insertions the aligner
                bp = r.reference_start if first else rp   # will not gap (>= 10 bp); never for deletions, where clips
                if kind == 'ins' and length >= 10 and ln >= 5 and w0 - 2 <= bp <= w1 + 2: hit = True   # come from divergent reference sequence
            first = False
        if hit: n_event += 1
        elif r.reference_start <= w0 - 3 and r.reference_end >= w1 + 3: n_span += 1
    return n_event, n_span


def region_depth(bam, chrom, start, end):
    n = bam.count(chrom, start, end, read_callback=lambda r: r.mapping_quality >= MIN_MQ and not r.is_duplicate and not r.is_secondary)
    return n / max(1, end - start)


def cnv_ratio(bam, chrom, start, end, flank=None):
    flank = flank or max(20000, end - start)
    inside = region_depth(bam, chrom, start, end)
    left = region_depth(bam, chrom, max(0, start - flank), start)
    right = region_depth(bam, chrom, end, end + flank)
    base = (left + right) / 2
    return (inside / base if base > 0 else None), inside, base


ZYGOSITY_N_ALT = {'ref/ref': 0, 'het': 1, 'ref/alt': 1, 'alt/ref': 1, 'alt/alt': 2}   # 'uncertain' -> no call


def panel_v3_call(omia, site_id):
    """The dog's Panel v3 genotype for one catalogue site. The per-dog result sits under the
    dog's own key (the one dict holding 'zygosity')."""
    v = (omia or {}).get(site_id)
    if v is None:
        return dict(n_alt=None, source='not in Panel v3 results', confidence='none', evidence={})
    call = next((x for x in v.values() if isinstance(x, dict) and 'zygosity' in x), None)
    n_alt = ZYGOSITY_N_ALT.get((call or {}).get('zygosity'))
    if n_alt is None:
        return dict(n_alt=None, source='Panel v3 (not determined)', confidence='none',
                    evidence={'zygosity': (call or {}).get('zygosity')})
    conf = call.get('call_confidence') or 'medium'
    ev = {k: call[k] for k in ('zygosity', 'basis', 'site_reads', 'breakpoint_alt_reads', 'breakpoint_ref_reads',
                               'depth_ratio', 'p_carrier') if k in call}
    return dict(n_alt=n_alt, source=f"Panel v3 ({call.get('basis', 'call')})",
                confidence=conf if conf in ('high', 'medium', 'low') else 'medium', evidence=ev)


# ───────────────────────── per-locus call ─────────────────────────
def call_locus(loc, bcf, bam, omia=None):
    """-> dict(n_alt, source, confidence, evidence) ; n_alt None = no call"""
    t = loc.get('type', 'snp')
    if t == 'panel_v3':
        return panel_v3_call(omia, loc['site_id'])
    chrom = loc['chrom']; pos = int(loc.get('pos') or loc.get('start'))
    if t in ('snp', 'del', 'ins') and len(loc.get('ref', '')) == 1 and len(loc.get('alt', '')) == 1 and t == 'snp':
        # Catalogue-reference imputation first (panel v3 step 7, --catref), combined with the reads at the site.
        cr = next((v for v in CATREF.values() if v['chrom'] == chrom and v['pos'] == pos), None)
        if cr and {cr['ref'], cr['alt']} == {loc['ref'], loc['alt']}:
            c = pileup_bases(bam, chrom, pos) if bam is not None else {}
            nr, na = c.get(cr['ref'], 0), c.get(cr['alt'], 0)
            d = _crc.decide(_crc.posterior(cr['gp'], nr, na), 'coat')
            if d is None and _crc.conflicted(cr['gp'], nr, na):
                # the imputation and the kit's own reads disagree: not determined, not the read-only call
                return dict(n_alt=None, source=CONFLICT_SRC, confidence='none',
                            evidence={'gp': [round(x, 3) for x in cr['gp']], 'ref_reads': nr, 'alt_reads': na})
            if d:
                n_alt = d[0] if cr['alt'] == loc['alt'] else 2 - d[0]
                return dict(n_alt=n_alt, source='catalogue reference imputed', confidence=d[1],
                            evidence={'gp': [round(x, 3) for x in cr['gp']], 'ref_reads': nr, 'alt_reads': na})
        r = imputed_gt(bcf, chrom, pos, loc['ref'], loc['alt'])
        if r and r[1] is not None and r[1] >= MIN_GP:
            return dict(n_alt=r[0], source='Dog10K imputed', confidence='high' if r[1] >= 0.95 else 'medium', evidence={'gt': r[2], 'max_gp': round(r[1], 3)})
        if bam is not None:
            c = pileup_bases(bam, chrom, pos); nr, na = c.get(loc['ref'], 0), c.get(loc['alt'], 0); tot = nr + na
            if tot >= 3 or (tot >= 1 and not (r and r[1] is not None and r[1] >= 0.5)):
                frac = na / tot
                n_alt = 2 if frac >= 0.85 else (0 if frac <= 0.15 else 1)
                conf = 'high' if tot >= 12 else ('medium' if tot >= 5 else 'low')
                return dict(n_alt=n_alt, source=f'reads ({tot})', confidence=conf, evidence={'ref_reads': nr, 'alt_reads': na, 'other': {k: v for k, v in c.items() if k not in (loc['ref'], loc['alt'])}})
        if r and r[1] is not None and r[1] >= 0.5:   # imputed call below the confident threshold
            return dict(n_alt=r[0], source='Dog10K imputed (low GP)', confidence='low', evidence={'gt': r[2], 'max_gp': round(r[1], 3)})
        return dict(n_alt=None, source='no data', confidence='none', evidence={})
    if t in ('del', 'ins'):
        if bam is None: return dict(n_alt=None, source='no BAM', confidence='none', evidence={})
        ne, ns = cigar_indel_counts(bam, chrom, pos, t, int(loc['len']))
        tot = ne + ns
        if tot == 0: return dict(n_alt=None, source='no reads', confidence='none', evidence={})
        frac = ne / tot
        n_alt = 2 if frac >= 0.8 else (0 if frac <= 0.1 else 1)
        conf = 'high' if tot >= 12 else ('medium' if tot >= 5 else 'low')
        return dict(n_alt=n_alt, source=f'reads ({tot})', confidence=conf, evidence={'event_reads': ne, 'spanning_reads': ns})
    if t in ('cnv_dup', 'cnv_del'):
        if bam is None: return dict(n_alt=None, source='no BAM', confidence='none', evidence={})
        ratio, inside, base = cnv_ratio(bam, chrom, int(loc['start']), int(loc['end']))
        if ratio is None or base * (int(loc['end']) - int(loc['start'])) < 30:
            return dict(n_alt=None, source='insufficient coverage', confidence='none', evidence={'ratio': ratio})
        if t == 'cnv_dup':
            n_alt = 0 if ratio < 1.25 else (1 if ratio < 1.75 else 2)
        else:
            n_alt = 0 if ratio > 0.75 else (1 if ratio > 0.25 else 2)
        conf = 'high' if base * (int(loc['end']) - int(loc['start'])) >= 300 else 'medium'
        return dict(n_alt=n_alt, source='read depth', confidence=conf, evidence={'depth_ratio': round(ratio, 2), 'depth_inside': round(inside, 2), 'depth_flanks': round(base, 2)})
    return dict(n_alt=None, source='unsupported', confidence='none', evidence={})


# ───────────────────────── trait interpretation rules ─────────────────────────
def gstr(a, b): return f'{a}{b}'

def rule_recessive(calls, allele_alt, allele_ref, pheno_alt2, pheno_carrier, pheno_ref, label_locus=None):
    """single-locus recessive (two alt copies -> phenotype)"""
    c = calls[0]
    if c['n_alt'] is None: return None
    g = [allele_alt] * c['n_alt'] + [allele_ref] * (2 - c['n_alt'])
    txt = pheno_alt2 if c['n_alt'] == 2 else (pheno_carrier if c['n_alt'] == 1 else pheno_ref)
    return ''.join(sorted(g)), txt, c['confidence']

def rule_dominant(calls, allele_alt, allele_ref, pheno_any, pheno_ref):
    c = calls[0]
    if c['n_alt'] is None: return None
    g = [allele_alt] * c['n_alt'] + [allele_ref] * (2 - c['n_alt'])
    return ''.join(sorted(g)), (pheno_any if c['n_alt'] >= 1 else pheno_ref), c['confidence']

def rule_additive3(calls, allele_alt, allele_ref, p2, p1, p0):
    c = calls[0]
    if c['n_alt'] is None: return None
    g = [allele_alt] * c['n_alt'] + [allele_ref] * (2 - c['n_alt'])
    return ''.join(sorted(g)), [p0, p1, p2][c['n_alt']], c['confidence']


def interpret(trait, calls, ctx):
    tid = trait['id']; loci = trait['loci']
    known = [c for c in calls if c['n_alt'] is not None]
    if not known: return None
    conf = min((c['confidence'] for c in known), key=lambda x: ['none', 'low', 'medium', 'high'].index(x))
    if tid == 'coat_length':
        # any two long-coat alleles across the FGF5 variants -> long
        n_lh = sum(c['n_alt'] for c in known)
        g = f'{"Lh" * min(2, n_lh)}{"Sh" * max(0, 2 - min(2, n_lh))}' if n_lh <= 2 else 'LhLh'
        return g, ('Likely long coat' if n_lh >= 2 else ('Likely short coat (carries one long-coat copy)' if n_lh == 1 else 'Likely short coat')), conf
    if tid == 'furnishings':
        return rule_dominant(calls, 'F', 'I', 'Likely furnished (mustache, beard and/or eyebrows)', 'Likely unfurnished')
    if tid == 'curl':
        n = sum(c['n_alt'] for c in known); furnished = ctx.get('furnished')
        g = 'C' * (2 - min(2, n)) + 'T' * min(2, n)
        if n >= 1: txt = 'Likely wavy or curly coat' if n == 1 else 'Likely curly coat'
        else: txt = 'Likely wavy coat (furnishings add curl)' if furnished else 'Likely straight coat'
        return g, txt, conf
    if tid == 'shedding':
        c = calls[0]; n = c['n_alt']; furnished = ctx.get('furnished')
        g = 'C' * (2 - n) + 'T' * n
        if furnished: txt = 'Likely light shedding (furnished coats shed little regardless)'
        else: txt = 'Likely light shedding' if n == 2 else 'Likely heavy or seasonal shedding'
        return g, txt, conf
    if tid == 'hairless_xolo':
        return rule_dominant(calls, 'Dup', 'N', 'Likely hairless (one copy)', 'Very unlikely to be hairless')
    if tid == 'hairless_terrier':
        return rule_recessive(calls, 'D', 'N', 'Likely hairless', 'Normal coat, carries the hairless variant', 'Very unlikely to be hairless')
    if tid == 'albinism':
        return rule_recessive(calls, 'D', 'N', 'Likely albino (oculocutaneous albinism)', 'Not albino, carries the variant', 'Likely not albino')
    if tid == 'saddle_tan':
        # I = the 16-bp duplication (Embark's letter); II favours black-and-tan points, N/I or N/N saddle tan
        return rule_additive3(calls, 'I', 'N', 'Black-and-tan points more likely than a saddle (only shows in tan-pointed dogs)',
                              'Saddle tan pattern possible (only shows in tan-pointed dogs)', 'Saddle tan pattern possible (only shows in tan-pointed dogs)')
    if tid == 'red_intensity':
        # additive over the intensity loci: count intensifying (red) alleles, which may be REF or ALT per locus
        n = 0
        for l, c in zip(loci, calls):
            if c['n_alt'] is None: continue
            n += c['n_alt'] if l.get('red_allele') == l['alt'] else 2 - c['n_alt']
        m = 2 * len(known)
        frac = n / m
        txt = 'Intense red pigment' if frac >= 0.67 else ('Intermediate red pigment (tan to red)' if frac >= 0.34 else 'Dilute red pigment (cream to yellow)')
        return f'{n}/{m} intensifying alleles', txt, conf
    if tid == 'muzzle':
        return rule_additive3(calls, 'A', 'C', 'Likely short muzzle', 'Likely medium or long muzzle', 'Likely medium or long muzzle')
    if tid == 'bobtail':
        return rule_dominant(calls, 'G', 'C', 'Likely natural bobtail (one copy)', 'Likely normal-length tail')
    if tid == 'hind_dewclaws':
        n = min(2, sum(c['n_alt'] for c in known))
        return 'T' * n + 'C' * (2 - n), ('About a 50% chance of hind dewclaws' if n >= 1 else 'Unlikely to have hind dewclaws'), conf
    if tid == 'muscling':
        c = calls[0]; n = c['n_alt']; sex = ctx.get('sex')
        g = 'T' * n + 'C' * (2 - n)
        if n == 2 or (n == 1 and sex == 'male'): txt = 'Likely heavy back muscling (in bulky large breeds)'
        elif n == 1: txt = 'Carries one copy of the muscling variant (heavy muscling needs two in females)'
        else: txt = 'Likely normal muscling'
        return g, txt, conf
    if tid == 'eye_color':
        return rule_dominant(calls, 'Dup', 'N', 'More likely to have blue eyes', 'Less likely to have blue eyes')
    if tid.startswith('size_'):
        return rule_additive3(calls, trait['alt_label'], trait['ref_label'], trait['pheno_alt2'], trait['pheno_het'], trait['pheno_ref2'])
    if tid == 'altitude':
        return rule_dominant(calls, 'A', 'G', 'Enhanced tolerance of low oxygen (high altitude)', 'Normal altitude tolerance')
    if tid == 'appetite':
        return rule_dominant(calls, 'D', 'N', 'Higher food motivation (POMC deletion) — prone to overeating and weight gain', 'Normal food motivation')
    if tid == 'ear_carriage':
        # Two independent drop-ear loci (Rudolph et al. 2025): count the DERIVED alleles, which are
        # ALT at MSRB3 and REF at the HMGA2 SINE (the canFam4 reference carries it). Each locus
        # needs a call: 3-4 derived = drop ears, 0-2 = mostly erect.
        if any(c['n_alt'] is None for c in calls): return None
        n = sum(c['n_alt'] if l.get('derived') == l['alt'] else 2 - c['n_alt'] for l, c in zip(loci, calls))
        txt = 'Likely floppy (drop) ears' if n >= 3 else 'Likely erect or semi-erect ears'
        return f'{n}/4 drop-ear alleles', txt, conf
    # Catalogue-driven traits (no code per trait): rule + labels + phenotype text come from the catalogue entry.
    rule = trait.get('rule')
    a, r = trait.get('alt_label', 'A'), trait.get('ref_label', 'N')
    if rule == 'recessive':
        return rule_recessive(calls, a, r, trait['pheno_alt2'], trait['pheno_het'], trait['pheno_ref2'])
    if rule == 'dominant':
        return rule_dominant(calls, a, r, trait['pheno_alt2'], trait['pheno_ref2'])
    if rule == 'additive':
        return rule_additive3(calls, a, r, trait['pheno_alt2'], trait['pheno_het'], trait['pheno_ref2'])
    return None


def main():
    args = sys.argv[1:]; cat_path, out_path = args[:2]
    def opt(n): return args[args.index(n) + 1] if n in args else None
    cat = json.load(open(cat_path))
    bcf = pysam.VariantFile(opt('--bcf')) if opt('--bcf') else None
    bam = pysam.AlignmentFile(opt('--bam'), 'rb') if opt('--bam') else None
    ctx = {'sex': opt('--sex')}
    CATREF.update(_crc.load(opt('--catref')))
    omia = None
    if opt('--omia'):
        try:
            omia = {v['site_id']: v for v in json.load(open(opt('--omia'))).get('variants', []) if v.get('site_id')}
        except (OSError, ValueError) as e:
            print(f'omia_result.json unreadable ({e}): Panel v3 trait cards will be no-calls')
    traits_out = []
    # furnishings first: it modifies curl and shedding
    order = sorted(cat['traits'], key=lambda t: 0 if t['id'] == 'furnishings' else 1)
    for tr in order:
        calls = [dict(locus=l['id'], **call_locus(l, bcf, bam, omia)) for l in tr['loci']]
        # a locus whose catalogue-reference call and reads disagree makes the whole trait not determined (the trait's
        # other sites alone would otherwise give a definite answer)
        res = None if any(c.get('source') == CONFLICT_SRC for c in calls) else interpret(tr, calls, ctx)
        entry = {'id': tr['id'], 'name': tr['name'], 'group': tr['group'], 'gene': tr['gene'],
                 'description': tr.get('description', ''), 'loci': calls}
        if res:
            g, txt, conf = res
            entry.update({'genotype': g, 'result': txt, 'confidence': conf, 'status': 'called'})
            if tr['id'] == 'furnishings': ctx['furnished'] = g.count('F') >= 1
        else:
            entry.update({'genotype': None, 'result': 'Not resolvable at this sequencing depth', 'confidence': 'none', 'status': 'no_call'})
        traits_out.append(entry)
    out = {'traits': traits_out, 'method': cat.get('method', ''), 'catalog_version': cat.get('version', '')}
    json.dump(out, open(out_path, 'w'), indent=2)
    print('traits: ' + '; '.join(f"{t['name']}: {t['genotype']} -> {t['result']} [{t['confidence']}]" for t in traits_out))


if __name__ == '__main__':
    main()
