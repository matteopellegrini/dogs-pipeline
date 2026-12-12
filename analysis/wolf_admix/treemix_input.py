#!/usr/bin/env python3
"""TreeMix input (allele counts per population) from the wolf_extract.py npz files.

    treemix_input.py X_DIR GROUPS.tsv POLES.tsv OUT.treemix.gz [--exclude ID,ID,...] [--min-wild 4] [--all-sites]

Populations: every wolf group in GROUPS.tsv with >= --min-wild genomes after --exclude (minus groups in SKIP),
COYOTE (root) and DINGO (SRA genomes, pseudo-haploid), plus Dog10K dog sources pooled by POLES.tsv pole
(WEST, GSD, EAST, SWASIA, ARCTIC, AFRICA; allele counts from both Dog10K halves).
Wild genomes give one allele per site (pseudo-haploid), so a group's count is n(alt), n(ref) over its called genomes.
Sites: transversions only (unless --all-sites), every population called (wild >= 2 alleles, dog source >= 10),
and polymorphic over all populations. Also writes OUT.pops.tsv (population, kind, genomes or Dog10K groups).
"""
import glob, gzip, os, sys
import numpy as np

XDIR, TAB, POLES, OUT = sys.argv[1:5]
args = sys.argv[5:]
opt = lambda k, d: args[args.index(k) + 1] if k in args else d
EXCL = set(filter(None, opt('--exclude', '').split(',')))
MINW = int(opt('--min-wild', '4')); TV = '--all-sites' not in args
SKIP = {'EASTERN_WOLF', 'HIMALAYAN', 'GREENLAND', 'MEXICAN', 'REDWOLF_CL'}
log = lambda *a: print(*a, file=sys.stderr, flush=True)
gmap = {}
for l in open(TAB):
    x = l.rstrip('\n').split('\t')
    if not l.startswith(('#', 'id\t')) and len(x) > 1 and x[1] not in ('', '-') and x[0] not in EXCL:
        gmap[x[0]] = x[1]
pole = {}
for l in open(POLES):
    x = l.rstrip('\n').split('\t')
    if not l.startswith('#') and len(x) > 1 and x[1] != 'DINGO':
        pole[x[0]] = x[1]
files = sorted(glob.glob(f'{XDIR}/chr*.npz'), key=lambda f: int(os.path.basename(f)[3:-4]))
setup = None; nkeep = 0
with gzip.open(OUT, 'wt') as w:
    for f in files:
        z = np.load(f); G = z['G']; ids = list(z['ids'])
        if setup is None:
            col = {i: j for j, i in enumerate(ids)}
            cnt = {}
            for i, g in gmap.items():
                if i in col and g not in SKIP:
                    cnt.setdefault(g, []).append(col[i])
            wild = {g: c for g, c in cnt.items() if len(c) >= MINW or g in ('COYOTE', 'DINGO')}
            dg = list(z['dog_groups'])
            dogs = {}
            for k, c in enumerate(dg):
                if c in pole:
                    dogs.setdefault(pole[c], []).append(k)
            pops = sorted(wild) + sorted(dogs)
            setup = (wild, dogs, pops)
            w.write(' '.join(pops) + '\n')
            with open(OUT.replace('.treemix.gz', '') + '.pops.tsv', 'w') as p:
                p.write('population\tkind\tn\n')
                for g in sorted(wild):
                    p.write(f'{g}\twild\t{len(wild[g])}\n')
                for s in sorted(dogs):
                    p.write(f'{s}\tDog10K groups\t{len(dogs[s])}\n')
            log(f'{len(pops)} populations: ' + ', '.join(f'{g}({len(wild[g])})' for g in sorted(wild)) + ' | ' +
                ', '.join(f'{s}({len(dogs[s])} groups)' for s in sorted(dogs)))
        wild, dogs, pops = setup
        alt, tot = [], []
        for g in sorted(wild):
            x = G[:, wild[g]]; m = x >= 0
            alt.append(np.where(m, x, 0).sum(1)); tot.append(m.sum(1))
        for s in sorted(dogs):
            a = (z['dogA_ac'][:, dogs[s]].astype(np.int64) + z['dogB_ac'][:, dogs[s]]).sum(1)
            n = (z['dogA_an'][:, dogs[s]].astype(np.int64) + z['dogB_an'][:, dogs[s]]).sum(1)
            alt.append(a); tot.append(n)
        A = np.stack(alt, 1).astype(np.int64); N = np.stack(tot, 1).astype(np.int64)
        nw = len(wild)
        ok = (N[:, :nw] >= 2).all(1) & (N[:, nw:] >= 10).all(1)
        ok &= (A.sum(1) > 0) & (A.sum(1) < N.sum(1))
        if TV:
            ok &= z['tv'].astype(bool)
        R = N - A
        for i in np.flatnonzero(ok):
            w.write(' '.join(f'{a},{r}' for a, r in zip(A[i], R[i])) + '\n')
        nkeep += int(ok.sum())
        log(f'{os.path.basename(f)}: {int(ok.sum())} sites (total {nkeep})')
log('TREEMIX-INPUT-DONE', nkeep)
