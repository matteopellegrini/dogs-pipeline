#!/usr/bin/env python3
"""Rewrite the catalogue-reference sites' entries of a kit's omia_result.json (the Genetic Health / traits table).

    catref_omia_apply.py CATREF_CALLS OMIA_IN OMIA_OUT READS_JSON [COAT_JSON]

CATREF_CALLS   the kit's per-site GPs (catref_calls.py format)
REF_READS..    JSON {site_id: [ref_reads, alt_reads]} of the kit's own reads at each site (catref_stage_prep.py)

Sites and rules (catref_calls.decide):
  cat411 MC1R e1, cat349 TYRP1 bs, cat280 KRT71 c1   'coat' rule (posterior >= 0.90), so the table agrees with the
                                                     coat and trait cards built from the same posterior
  cat001 ATP7B                                       'disease' rule = the panel v3 report bars (clear at P(>=1) <=
                                                     0.2%, a copy at >= 95%, two at P(2) >= 90%)
  cat218 CBD103 KB                                   left alone: its entry follows the coat stage's K read call
                                                     (panel_v3_apply.k_locus_genotype); the imputation is used for
                                                     KB presence on the coat card only
COAT_JSON (the staged coat_color.json): the MC1R entry follows the coat card - it takes the imputed call only when the
coat stage's E locus did (its text carries the catalogue-reference note), so the two never disagree.
An undecided posterior keeps the existing entry, unless the kit's reads contradict the imputation
(catref_calls.conflicted): then the entry becomes 'uncertain' (basis 'catref_conflict'), not the read-only call. A new entry is built with panel_v3_apply.genotype() (basis
'catref_imputed', p_carrier, p_two, the reads at the site). Prints one line per changed site.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'omia'))
import catref_calls as crc
from panel_v3_apply import genotype, is_gt

RULE = {'cat411': 'coat', 'cat349': 'coat', 'cat280': 'coat', 'cat001': 'disease'}
CALL = {0: 'clear', 1: 'carrier', 2: 'two_copies'}


NOTE = 'imputed from the DNA around the site'


def main(calls_path, omia_in, omia_out, reads_json, coat_path=None):
    cr = crc.load(calls_path)
    e_used, e_conflict = True, False
    if coat_path and os.path.exists(coat_path):
        e_txt = ((json.load(open(coat_path)).get('loci') or {}).get('E') or {}).get('interpretation', '')
        e_used = NOTE in e_txt
        e_conflict = e_txt.startswith('Not determined: the MC1R')   # coat stage: imputation and reads disagree
    reads = json.loads(reads_json) if reads_json.strip().startswith('{') else json.load(open(reads_json))
    o = json.load(open(omia_in))
    changed = []
    for v in o.get('variants', []):
        sid = v.get('site_id')
        if sid not in RULE or sid not in cr or (sid == 'cat411' and not e_used and not e_conflict):
            continue
        key = next((k for k in v if is_gt(v[k])), None)
        if key is None:
            continue
        r, a = reads.get(sid, [0, 0])
        q = crc.posterior(cr[sid]['gp'], r, a)
        d = crc.decide(q, RULE[sid])
        if (d is None and crc.conflicted(cr[sid]['gp'], r, a)) or (sid == 'cat411' and e_conflict):
            g = genotype('uncertain', 1 - q[0], 'catref_conflict', {'site_reads': r + a, 'ref_reads': r, 'alt_reads': a,
                                                                    'catref_gp': [round(x, 4) for x in cr[sid]['gp']]})
            old = v[key]
            if old.get('zygosity') != g['zygosity'] or old.get('basis') != g['basis']:
                changed.append(f"{sid}:{old.get('zygosity')}/{old.get('call_confidence')}>uncertain(conflict)")
            for k0 in ('af_dog10k',):
                if k0 in old:
                    g[k0] = old[k0]
            v[key] = g
            continue
        if d is None:
            continue
        g = genotype(CALL[d[0]], 1 - q[0], 'catref_imputed', {'site_reads': r + a, 'p_two': round(q[2], 4),
                                                               'catref_gp': [round(x, 4) for x in cr[sid]['gp']]})
        g['call_confidence'] = d[1]
        old = v[key]
        if old.get('zygosity') != g['zygosity'] or old.get('call_confidence') != g['call_confidence']:
            changed.append(f"{sid}:{old.get('zygosity')}/{old.get('call_confidence')}>{g['zygosity']}/{g['call_confidence']}")
        for k0 in ('af_dog10k',):
            if k0 in old:
                g[k0] = old[k0]
        v[key] = g
    tmp = omia_out + '.tmp'
    json.dump(o, open(tmp, 'w'), indent=1)
    os.replace(tmp, omia_out)
    print('CATREF-OMIA ' + (' '.join(changed) if changed else 'no change'))


if __name__ == '__main__':
    main(*sys.argv[1:6])
