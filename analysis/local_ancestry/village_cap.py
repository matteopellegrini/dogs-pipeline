#!/usr/bin/env python3
"""Apply the village cap (lai_hmm.apply_village_cap) to an existing results dir in place.

usage: village_cap.py <results_dir> [--dry-run]
Writes breed_result.json and local_ancestry.json (backups *.pre-vcap.json). Idempotent: a dir that
already carries village_cap is left alone. Prints one TSV line: dir, status, hmm_village, global_village.
"""
import json, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lai_hmm import village_cap_info, apply_village_cap, apply_village_cap_lai

def main():
    d = sys.argv[1]; dry = '--dry-run' in sys.argv
    bp, lp = os.path.join(d, 'breed_result.json'), os.path.join(d, 'local_ancestry.json')
    if not os.path.exists(bp): print(f'{d}\tno_breed_result'); return
    breed = json.load(open(bp))
    if breed.get('village_cap'): print(f'{d}\talready'); return
    if 'breed_composition_global' not in breed: print(f'{d}\tno_global'); return
    info = village_cap_info(breed)
    if not info: print(f'{d}\tunchanged'); return
    print(f'{d}\tcapped\t{info["hmm_village"]:.4f}\t{info["global_village"]:.4f}')
    if dry: return
    apply_village_cap(breed, info)
    shutil.copy2(bp, bp.replace('.json', '.pre-vcap.json'))
    json.dump(breed, open(bp + '.tmp', 'w'), indent=2); os.replace(bp + '.tmp', bp)
    if os.path.exists(lp):
        lai = json.load(open(lp)); apply_village_cap_lai(lai, info)
        shutil.copy2(lp, lp.replace('.json', '.pre-vcap.json'))
        json.dump(lai, open(lp + '.tmp', 'w')); os.replace(lp + '.tmp', lp)

if __name__ == '__main__':
    main()
