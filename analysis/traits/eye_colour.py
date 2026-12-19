#!/usr/bin/env python3
"""
Eye colour card: combines the pigment genes that set a dog's eye colour into one
prediction, written into traits_result.json as the top-level key `eye_colour`.

  eye_colour.py <coat_color.json> <traits_result.json> [--out <file>]   (default: in place)

No genotyping happens here: the inputs are the stage-13 coat-colour calls and the
stage-13b trait cards, so the eye card never disagrees with the coat or trait cards.

What sets eye colour in dogs (the colour of the iris follows the skin pigment genes):
  B  TYRP1 brown b/b         liver dogs have amber / light-brown eyes (near certain)
     HPS3 cocoa co/co        brown pigment, lighter eyes (French Bulldog)
  D  MLPH dilute d/d         amber or grey-amber eyes (Weimaraner type)
     b/b + d/d (isabella)    light amber, grey or green-tinged
     OCA2 / SLC45A2 albinism very pale, blue-grey eyes
  Blue:
     ALX4 98.6-kb duplication   raises the chance of one or both eyes blue
                                (Deane-Coombs et al. 2018; incomplete penetrance)
     merle (PMEL SINE)          one or both eyes may be blue or flecked; a cryptic
                                merle allele looks solid and we cannot tell the class
     piebald sp/sp (MITF)       a blue eye only where white covers the eye area
Everything else is brown. The shade of brown is polygenic and is not predicted.
"""
import json, sys

VERSION = 'eye1'

SWATCH = {
    'brown': '#5a3a1e', 'amber': '#b5782b', 'amber_grey': '#9c8a62',
    'light': '#a89c6c', 'pale': '#a9bccb', 'blue': '#5e8fc4',
}


def alleles(loci, key):
    return list((loci.get(key) or {}).get('predicted_alleles') or [])


def count(al, a):
    return sum(1 for x in al if x == a)


def unsure(al):
    return not al or any('?' in x for x in al)


def trait(traits, tid):
    for t in traits:
        if t.get('id') == tid:
            return t
    return None


def n_alt(t):
    """variant copies for a single-locus trait card, or None when not called"""
    if not t or t.get('status') != 'called' or not t.get('loci'):
        return None
    l = t['loci'][0]
    # partial CNV call (cnv1218 engine): at least one copy seen, the second unresolved -> count as one
    if l.get('n_alt') is None and l.get('n_alt_possible') == [1, 2]:
        return 1
    return l.get('n_alt')


def predict(coat, tr):
    loci = coat.get('loci') or {}
    traits = tr.get('traits') or []
    b, d, m, s = alleles(loci, 'B'), alleles(loci, 'D'), alleles(loci, 'M'), alleles(loci, 'S')
    nb, nd = count(b, 'b'), count(d, 'd')
    b_unsure, d_unsure = unsure(b), unsure(d)
    merle = any(x.startswith('M') for x in m)
    m_unsure = not merle and unsure(m)
    piebald = count(s, 'sp') == 2
    alx4 = n_alt(trait(traits, 'eye_color'))
    cocoa = n_alt(trait(traits, 'cocoa')) == 2
    # Albinism only on a confident call: the SLC45A2 deletion is read from depth, and at
    # near-zero depth it can look homozygous-deleted (9 false 'albino' kits, 2026-12-18).
    albino = any(n_alt(trait(traits, t)) == 2 and (trait(traits, t) or {}).get('confidence') == 'high'
                 for t in ('albinism', 'albinism_oca2'))

    factors, notes = [], []

    def fac(gene, label, call, effect, active):
        factors.append({'gene': gene, 'label': label, 'call': call, 'effect': effect, 'active': active})

    # ── base iris colour from the pigment genes ──
    bb, dd = nb == 2 and not b_unsure, nd == 2 and not d_unsure
    if albino:
        key, colour = 'pale', 'Very pale blue-grey'
        why = 'The albinism variant removes most pigment, so the eyes are very pale, usually blue-grey.'
    elif bb and dd:
        key, colour = 'light', 'Light amber, grey or green-tinged'
        why = 'Two brown and two dilute copies (an isabella / lilac dog): the lightest pigmented eyes, often pale amber, grey or greenish.'
    elif bb or cocoa:
        key, colour = 'amber', 'Amber to light brown'
        why = ('Two brown copies (a liver dog): liver dogs almost always have amber or light-brown eyes.' if bb else
               'Two cocoa copies: brown pigment instead of black, which usually comes with lighter, amber-brown eyes.')
    elif dd:
        key, colour = 'amber_grey', 'Amber or grey-amber'
        why = 'Two dilute copies (a blue or grey dog): dilute dogs usually have lighter amber or grey-amber eyes.'
    else:
        key, colour = 'brown', 'Brown'
        why = 'No brown, dilute or albinism variants in two copies, so the eyes should be the usual brown.'

    fac('TYRP1', 'Brown (B locus)', '/'.join(b) or 'not read',
        'Two copies give amber / light-brown eyes' + (' (this dog)' if bb else ''), bb)
    fac('MLPH', 'Dilute (D locus)', '/'.join(d) or 'not read',
        'Two copies give amber or grey-amber eyes' + (' (this dog)' if dd else ''), dd)
    if cocoa:
        fac('HPS3', 'Cocoa', 'co/co', 'Brown pigment, lighter eyes (this dog)', True)
    if albino:
        fac('OCA2 / SLC45A2', 'Albinism', 'two copies', 'Very pale eyes (this dog)', True)

    if key == 'brown' and (b_unsure or d_unsure):
        colour = 'Brown (most likely)'
        notes.append('The brown or dilute gene could not be fully read at this sequencing depth; '
                     'if this dog has a liver (brown) or blue-grey nose, expect lighter amber eyes instead.')

    # ── blue eyes ──
    blue_bits = []
    if alx4 is not None and alx4 >= 1:
        blue_bits.append('raised')
        fac('ALX4', 'Blue-eye duplication', f'{alx4} cop{"y" if alx4 == 1 else "ies"}',
            'Raises the chance of one or both eyes blue (the Husky and Australian Shepherd blue eye). '
            'Not every dog with it has blue eyes, and some get just one blue eye or a split eye.', True)
    else:
        fac('ALX4', 'Blue-eye duplication', 'not found' if alx4 == 0 else 'not read',
            'The main cause of blue eyes outside merle', False)
    if merle:
        blue_bits.append('possible')
        fac('PMEL', 'Merle', '/'.join(m),
            'Merle dogs often have one or both eyes blue or flecked with blue. A cryptic merle allele looks solid and leaves the eyes brown; '
            'the type cannot be told apart from this sequencing.', True)
    else:
        fac('PMEL', 'Merle', '/'.join(m) or 'not read', 'Merle can make one or both eyes blue', False)
    if piebald:
        blue_bits.append('small')
        fac('MITF', 'Piebald white spotting', 'sp/sp',
            'A blue eye can appear when white markings cover the eye area', True)

    if 'raised' in blue_bits and 'possible' in blue_bits:
        blue, blue_label = 'raised', 'Raised chance (blue-eye duplication and merle)'
    elif 'raised' in blue_bits:
        blue, blue_label = 'raised', 'Raised chance'
    elif 'possible' in blue_bits:
        blue, blue_label = 'possible', 'Possible (merle)'
    elif 'small' in blue_bits:
        blue, blue_label = 'small', 'Small chance (only where white covers the eye)'
    elif alx4 is None:
        blue, blue_label = 'unknown', 'Not fully read'
        notes.append('The blue-eye duplication could not be read at this sequencing depth.')
    elif m_unsure:
        # too few reads at the merle site to rule it out; the owner can see whether the coat is merle
        blue, blue_label = 'unlikely', 'Unlikely, unless your dog is merle'
    else:
        blue, blue_label = 'unlikely', 'Unlikely'

    if blue in ('raised', 'possible'):
        headline = f'{colour.split(" (")[0]}, or blue'
    else:
        headline = colour

    if blue == 'raised':
        why += ' On top of that, this dog carries the blue-eye duplication, so one or both eyes may be blue.'
    elif blue == 'possible':
        why += ' This dog also carries a merle allele, so one or both eyes may be blue or flecked with blue.'

    confident = not (b_unsure or d_unsure or alx4 is None or m_unsure)
    return {
        'version': VERSION,
        'headline': headline,
        'colour': colour,
        'colour_key': key,
        'swatch': SWATCH[key],
        'blue': blue,
        'blue_label': blue_label,
        'blue_swatch': SWATCH['blue'] if blue in ('raised', 'possible') else None,
        'summary': why,
        'factors': factors,
        'notes': notes,
        'confidence': 'high' if confident else 'medium',
        'method': ('Combined from the coat-colour genes (brown TYRP1, dilute MLPH, merle PMEL, piebald MITF), '
                   'the cocoa and albinism genes and the ALX4 blue-eye duplication. The shade of brown (dark '
                   'or light) depends on many small genes and is not predicted. Puppies’ eyes are blue-grey '
                   'until about 8 to 12 weeks old.'),
    }


def main():
    a = sys.argv[1:]
    if len(a) < 2:
        sys.exit(__doc__)
    out = a[a.index('--out') + 1] if '--out' in a else a[1]
    coat = json.load(open(a[0]))
    tr = json.load(open(a[1]))
    tr['eye_colour'] = predict(coat, tr)
    with open(out, 'w') as f:
        json.dump(tr, f, indent=2, ensure_ascii=False)
    e = tr['eye_colour']
    print(f"eye_colour: {e['headline']} | blue {e['blue']} | {e['confidence']}")


if __name__ == '__main__':
    main()
