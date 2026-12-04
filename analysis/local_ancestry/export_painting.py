"""Chromosome paintings for every published kit in a list (rows: name, barcode, pub, work), from its published
local_ancestry.json. One row per breed per diploid segment: copies = 1 or 2. canFam4, 1-based.
usage: export_painting_v3.py LIST OUT.tsv.gz"""
import gzip, json, os, sys
LIST, OUT = sys.argv[1:3]
n_ok, missing, seen = 0, [], set()
with gzip.open(OUT, 'wt') as out:
    out.write('# Prosper K9 chromosome paintings (local ancestry HMM, breed panel v3, 321 populations), exported 2026-12-03. canFam4 coordinates, 1-based.\n'
              '# Each diploid segment is listed once per breed it contains; copies=2 means both chromosome copies come from that breed.\n'
              '# posterior = HMM posterior of the segment ancestry pair; confident = posterior >= 0.5.\n')
    out.write('kit\tbarcode\tchrom\tstart\tend\tlength_bp\tbreed_code\tbreed_name\tdisplay_group\tcopies\tpaired_with\tposterior\tconfident\n')
    for line in open(LIST):
        f = line.rstrip('\n').split('\t')
        if len(f) < 3 or f[2] in seen:
            continue
        seen.add(f[2]); k, bc = f[0], f[1]
        try:
            d = json.load(open(os.path.join(f[2], 'local_ancestry.json')))
        except Exception:
            missing.append(k); continue
        names, groups = d.get('names', {}), d.get('groups', {})
        for s in d.get('segments', []):
            a, b = s['anc']
            post, conf = s.get('posterior', ''), int(bool(s.get('confident')))
            for code, other, copies in ([(a, a, 2)] if a == b else [(a, b, 1), (b, a, 1)]):
                nm = names.get(code, code)
                out.write('\t'.join(map(str, [k, bc, s['chrom'], s['start'], s['end'], s['end'] - s['start'] + 1, code,
                                              nm, groups.get(code, nm), copies, other, post, conf])) + '\n')
        n_ok += 1
print(f'{len(seen)} kits; {n_ok} exported; {len(missing)} without local_ancestry.json: {missing[:20]}')
