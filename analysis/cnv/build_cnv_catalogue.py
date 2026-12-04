#!/usr/bin/env python3
"""Build the annotated dog CNV catalogue (canFam4) from published resources.

Sources (all under known_variants/):
  A  OMIA causal variants: gross deletions/duplications >= 1 kb from the
     2026-11-01 OMIA download, plus cnv_curated_seed.tsv for CNVs whose
     coordinates OMIA leaves in free text or omits (whole-gene deletions,
     retrocopies, AMY2B).
  B  Serres-Armero et al. 2021 Genome Res (PMID 33863806) Table S2: 96 CNV x
     trait associations (72 windows), canFam3.
  C  Same paper: Table S1 wolf/dog/village differentiated windows and Data S4
     breed-clade differentiated regions (domestication / breed structure);
     plus Wang, ..., Hoh 2026 Genomics 118:111257 supplementary Data (mmc3):
     307 breed-specific CNV regions from 436 dogs / 105 breeds, ROS_Cfam_1.0.
  P  Same paper, Data S2 copy-number matrix (340 canids): collapsed to
     population CNV regions with gain/loss frequencies in breed dogs, village
     dogs and wolves. Not a report list - it is the "known common CNV"
     background the genotyper uses to avoid flagging polymorphisms as rare.

Not used: ICDC (somatic tumour CNAs, not germline - meaningless for a cheek
swab) and DBVDC (SNVs + short indels only, no CNV calls).

Outputs (reference_panel/cnv_catalogue/):
  cnv_catalogue.tsv               tiers A-C, one row per CNV, canFam4 1-based
  cnv_population_regions.tsv.gz   tier P
  build_report.txt                counts + every liftover failure

Run from the repo root:  python3 analysis/cnv/build_cnv_catalogue.py
"""
import csv
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from pyliftover import LiftOver

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
KV = os.path.join(ROOT, "known_variants")
OMIA_DIR = os.path.join(KV, "omia_download_2026-11-01")
GR = os.path.join(KV, "cnv_sources", "genome_res_2021")
HOH = os.path.join(KV, "cnv_sources", "genomics_2026", "extracted",
                   "1-s2.0-S0888754326000650-mmc3", "mmc3.txt")
HOH_REF = "Wang 2026 Genomics 118:111257"
OUT = os.path.join(ROOT, "reference_panel", "cnv_catalogue")

MIN_CNV_BP = 1000
# Depth-only detection heuristic: a het del/dup shifts depth by 0.5x of
# diploid. With 150-bp reads (6.67 reads/kb per 1x) and ~2x Poisson
# overdispersion, z >= 5 needs depth_x * length_kb >= 60.
DEPTH_KB_X = 60.0
PGR_PMID = "33863806"

GR_POP_LOSS = 1.5   # CN <= 1.5 of diploid 2 = loss carrier
GR_POP_GAIN = 3.0   # CN >= 3 = gain carrier
GR_POP_MIN_FREQ = 0.01

report = []


def log(msg):
    report.append(msg)
    print(msg, file=sys.stderr)


# ── reference helpers ────────────────────────────────────────────────────────
CHAINS = {
    "canFam3": os.path.join(OMIA_DIR, "chains", "canFam3ToCanFam4.over.chain.gz"),
    "canFam6": os.path.join(OMIA_DIR, "chains", "canFam6ToCanFam4.over.chain.gz"),
    # UCSC GenArk GCF_014441545.1ToCanFam4 (source names are RefSeq accessions)
    "ROS_Cfam_1.0": os.path.join(OMIA_DIR, "chains", "rosCfam1ToCanFam4.over.chain.gz"),
}
# ROS_Cfam_1.0 (Labrador) RefSeq accessions: chr1..chr38 = NC_051805.1..NC_051842.1
ROS_ACC = {f"chr{i}": f"NC_0518{4 + i:02d}.1" for i in range(1, 39)}
ROS_ACC["chrX"] = "NC_051843.1"
_lo = {}


def liftover(build, chrom, start, end):
    """Lift a 1-based closed interval to canFam4.

    Lifts both ends, stepping inward up to 10% of the span when an end falls in
    a chain gap. Rejects results on another chromosome or whose length changed
    by more than 50%. Returns (chrom, start, end, status).
    """
    if build == "canFam4":
        return chrom, start, end, "native"
    if build not in CHAINS:
        return None, None, None, f"no_chain_{build}"
    if build not in _lo:
        _lo[build] = LiftOver(CHAINS[build])   # ~12 s per chain load
    lo = _lo[build]
    if build == "ROS_Cfam_1.0":
        chrom = ROS_ACC.get(chrom, chrom)
    span = end - start
    step = max(1, span // 100)

    def lift(pos, direction):
        for k in range(11):
            p = pos + direction * k * step
            if not start <= p <= end:
                break
            hit = lo.convert_coordinate(chrom, p - 1)
            if hit:
                return hit[0][0], hit[0][1] + 1, k
        return None, None, None

    c1, s, k1 = lift(start, +1)
    c2, e, k2 = lift(end, -1)
    if c1 is None or c2 is None:
        return None, None, None, "unmapped"
    if c1 != c2:
        return None, None, None, f"split_{c1}_{c2}"
    if s > e:
        s, e = e, s
    ratio = (e - s) / span if span > 0 else 1
    if abs(ratio - 1) > 0.5:
        # Tandem CNVs (AMY2B, USH2A roan, MAP9) carry a different number of
        # copies in canFam4, so the lifted span legitimately grows or shrinks.
        # Keep it only when both ends lifted exactly and the change is <= 3x.
        if k1 == k2 == 0 and 1 / 3 <= ratio <= 3:
            return c1, s, e, f"lifted_length_{span}_to_{e - s}"
        return None, None, None, f"length_changed_{span}_to_{e - s}"
    return c1, s, e, "lifted" if k1 == k2 == 0 else "lifted_trimmed"


def load_genes():
    # Despite its name, genes_canFam4.json is Ensembl's ROS_Cfam_1.0 gene set
    # (ENSCAFG00845 ids; NR3C1/LCORL/IDUA match NCBI's ROS_Cfam_1.0 positions to
    # within 1 kb, and only 46/468 Panel v3 small variants fall inside their
    # gene as-is vs 454/468 after lifting). Lift every gene to canFam4.
    g = json.load(open(os.path.join(ROOT, "reference_json", "genes_canFam4.json")))
    by_chrom = defaultdict(list)
    dropped = 0
    for c, items in g.items():
        for e in items:
            if not e.get("name"):
                continue
            lc, ls, le, _ = liftover("ROS_Cfam_1.0", "chr" + c, e["start"], max(e["end"], e["start"] + 1))
            if lc:
                by_chrom[lc].append((ls, le, e["name"]))
            else:
                dropped += 1
    log(f"[genes] ROS_Cfam_1.0 -> canFam4: {sum(len(v) for v in by_chrom.values())} lifted, {dropped} dropped")
    return {c: sorted(v) for c, v in by_chrom.items()}


GENES = load_genes()
GENE_SPAN = defaultdict(list)
for _c, _items in GENES.items():
    for _s, _e, _n in _items:
        GENE_SPAN[_n].append((_c, _s, _e))


def unnamed(name):
    return name.startswith(("ENSCAFG", "LOC")) or name.startswith("ENSCAF")


def genes_overlapping(chrom, start, end):
    """Named genes overlapping [start, end]; those fully inside get a '*'."""
    hits = []
    for s, e, n in GENES.get(chrom, []):
        if s > end:
            break
        if e >= start:
            hits.append((n, s >= start and e <= end))
    named = [h for h in hits if not unnamed(h[0])]
    use = named or hits
    seen, out = set(), []
    for n, inside in use:
        if n not in seen:
            seen.add(n)
            out.append(n + ("*" if inside else ""))
    return out


def detection(length_bp, cnv_type):
    if cnv_type == "RETROCOPY":
        return "exon_depth", ""
    kb = max(length_bp, 1) / 1000
    need = DEPTH_KB_X / kb
    method = "depth" if need <= 5 else "breakpoint+depth"
    return method, f"{need:.2f}"


# ── population background (tier P) first: tiers A-C are annotated with it ──
def breed_of(sample):
    return re.sub(r"\d.*$", "", sample)


def group_of(breed):
    if breed.startswith("Wolf") or breed in ("GoldenJackal", "Coyote", "AfricanWolf"):
        return "wild"
    if breed.startswith("VillDog"):
        return "village"
    return "dog"


def build_population():
    f = gzip.open(os.path.join(GR, "Supplemental_Data_S2_COPYNUMBER-CALLS.bed.gz"), "rt")
    samples = f.readline().rstrip("\n").split("\t")[3:]
    breeds = [breed_of(s) for s in samples]
    groups = np.array([group_of(b) for b in breeds])
    gmask = {g: groups == g for g in ("dog", "village", "wild")}
    log(f"[P] matrix samples: {len(samples)} "
        f"(dog {gmask['dog'].sum()}, village {gmask['village'].sum()}, wild {gmask['wild'].sum()})")

    segs = []
    for line in f:
        p = line.rstrip("\n").split("\t")
        if "Un" in p[0]:
            continue
        v = np.array([np.nan if x == "NA" else float(x) for x in p[3:]])
        ok = ~np.isnan(v)
        if ok.sum() < 20:
            continue
        loss = (v <= GR_POP_LOSS) & ok
        gain = (v >= GR_POP_GAIN) & ok
        fl, fg = loss.sum() / ok.sum(), gain.sum() / ok.sum()
        if max(fl, fg) < GR_POP_MIN_FREQ:
            continue
        direction = "LOSS" if fl >= fg else "GAIN"
        carriers = loss if direction == "LOSS" else gain
        segs.append((p[0], int(p[1]), int(p[2]), direction, carriers, ok, v))

    # Merge adjacent same-direction segments (gap <= 1 kb) only when they are
    # carried by the same dogs (Jaccard >= 0.5 with the region's first
    # segment); OR-ing carrier sets along a run would let any dog with any
    # nearby CNV count as a carrier of the whole region.
    regions = []
    for seg in segs:
        c, s, e, d, car = seg[:5]
        if regions:
            r = regions[-1]
            inter = (car & r["seed"]).sum()
            union = (car | r["seed"]).sum()
            if r["chrom"] == c and r["dir"] == d and s - r["end"] <= 1000 \
                    and union and inter / union >= 0.5:
                r["end"] = max(r["end"], e)
                r["ok"] |= seg[5]
                r["cn"].append(seg[6])
                continue
        regions.append({"chrom": c, "start": s, "end": e, "dir": d, "seed": car.copy(),
                        "ok": seg[5].copy(), "cn": [seg[6]]})

    rows = []
    breed_n = Counter(b for b, g in zip(breeds, groups) if g == "dog")
    for r in regions:
        # carriers from each dog's median copy number across the region
        cn = np.nanmedian(np.vstack(r["cn"]), axis=0)
        okc = ~np.isnan(cn)
        r["carriers"] = okc & ((cn <= GR_POP_LOSS) if r["dir"] == "LOSS" else (cn >= GR_POP_GAIN))
        freq = {g: (r["carriers"] & m).sum() / max(1, (okc & m).sum())
                for g, m in gmask.items()}
        if max(freq.values()) == 0:
            continue
        bc = Counter(b for b, hit, g in zip(breeds, r["carriers"], groups) if hit and g == "dog")
        top = sorted(((n / breed_n[b], n, b) for b, n in bc.items() if n >= 2),
                     reverse=True)[:3]
        lc, ls, le, st = liftover("canFam3", r["chrom"], r["start"] + 1, r["end"])
        rows.append({
            "chrom": lc or "", "start": ls or "", "end": le or "",
            "length": (le - ls + 1) if lc else "",
            "direction": r["dir"],
            "freq_dog": round(freq["dog"], 4),
            "freq_village": round(freq["village"], 4),
            "freq_wild": round(freq["wild"], 4),
            "cn_median": round(float(np.nanmedian(cn)), 2),
            "cn_min": round(float(np.nanmin(cn)), 2),
            "cn_max": round(float(np.nanmax(cn)), 2),
            "top_breeds": ";".join(f"{b}:{n}/{breed_n[b]}" for _, n, b in top),
            "genes": ",".join(genes_overlapping(lc, ls, le)[:30]) if lc else "",
            # >= 90% of breed dogs differ from canFam3: the reference (Boxer
            # Tasha) is the outlier there, not the dogs
            # Multi-allelic loci (AMY2B: 3.5-35 copies) are gained in every dog
            # too, but their copy number still varies - keep them.
            "class": ("multiallelic" if np.nanmax(cn) - np.nanmin(cn) >= 3 else "reference_specific")
                     if freq["dog"] >= 0.9 else
                     "common" if freq["dog"] >= 0.05 else "rare",
            "canfam3": f"{r['chrom']}:{r['start'] + 1}-{r['end']}",
            "liftover": st,
        })
    nf = sum(1 for x in rows if not x["chrom"])
    log(f"[P] {len(segs)} variable segments -> {len(rows)} population CNV regions "
        f"({nf} failed liftover)")
    return [x for x in rows if x["chrom"]]


def pop_index(pop):
    idx = defaultdict(list)
    for r in pop:
        idx[r["chrom"]].append(r)
    return idx


POP_DIR = {"DEL": {"LOSS"}, "DUP": {"GAIN"}, "RETROCOPY": {"GAIN"}}


def pop_overlap(idx, chrom, start, end, cnv_type):
    """Highest dog frequency among same-direction population regions with
    >= 50% reciprocal overlap (reference-specific regions excluded)."""
    best = None
    dirs = POP_DIR.get(cnv_type, {"LOSS", "GAIN"})
    for r in idx.get(chrom, []):
        if r["direction"] not in dirs or r["class"] == "reference_specific":
            continue
        s, e = r["start"], r["end"]
        ov = min(e, end) - max(s, start) + 1
        if ov <= 0:
            continue
        if ov / (end - start + 1) >= 0.5 and ov / (e - s + 1) >= 0.5:
            if best is None or r["freq_dog"] > best["freq_dog"]:
                best = r
    return best


# ── tier A: OMIA + curated seed ─────────────────────────────────────────────
ACC_BUILD = [(r"NC_0065\d\d\.3|NC_006621\.3", "canFam3"),
             (r"NC_0492\d\d\.1", "canFam4"),
             (r"NC_0518\d\d\.1", "ROS_Cfam_1.0"),
             (r"NC_0065\d\d\.4|NC_006621\.4|NC_0066\d\d\.4", "canFam6")]
REF_BUILD = {"CanFam3.1": "canFam3", "UU_Cfam_GSD_1.0": "canFam4",
             "Dog10K_Boxer_Tasha": "canFam6", "ROS_Cfam_1.0": "ROS_Cfam_1.0"}
CNV_TYPES = {"deletion, gross (>20)": "DEL", "duplication": "DUP",
             "delins, gross (>20)": "DEL", "complex rearrangement": "CPX"}


def omia_rows():
    return {r["OMIA Variant ID"]: r for r in csv.DictReader(
        open(os.path.join(OMIA_DIR, "omia_dog_variants.tsv")), delimiter="\t")}


def panel_v3_sv():
    f = os.path.join(ROOT, "reference_panel", "panel_v3", "sv_sites.tsv")
    return list(csv.DictReader(open(f), delimiter="\t"))


def match_panel_v3(sv, chrom, start, end, gene, cnv_type):
    """Panel v3 SV site for the same gene with the best reciprocal overlap
    (>= 50% both ways), or a same-gene insertion site within 5 kb."""
    best, best_ov = "", 0.0
    for s in sv:
        if s["chrom"] != chrom or gene not in s["gene"].split("/"):
            continue
        if s["type"] != cnv_type and not (cnv_type == "RETROCOPY" and s["type"] == "INS"):
            continue
        ss, se = int(s["start"]), int(s["end"])
        ov = min(se, end) - max(ss, start) + 1
        if ov > 0:
            recip = min(ov / (se - ss + 1), ov / (end - start + 1))
            if recip >= 0.5 and recip > best_ov:
                best, best_ov = s["site_id"], recip
        elif not best and s["type"] == "INS" and abs(ss - start) < 5000:  # retrocopy sites
            best = s["site_id"]
    return best


def tier_a(omia, sv):
    out = []
    seeded = set()
    for r in csv.DictReader(open(os.path.join(ROOT, "analysis", "cnv", "cnv_curated_seed.tsv")),
                            delimiter="\t"):
        ids = [i for i in r["omia_variant_id"].split(";") if i != "."]
        seeded.update(ids)
        o = omia.get(ids[0]) if ids else None
        pmids = r["pmid"] if r["pmid"] != "." else ";".join(
            sorted({p.strip() for i in ids for p in omia[i]["PubMed ID(s)"].split(",") if p.strip()}))
        if r["coord_source"].startswith("gene_"):
            spans = GENE_SPAN.get(r["gene"], [])
            if not spans or r["coord_source"] == "gene_upstream_unresolved":
                chrom = start = end = None
                status = "unresolved"
                if spans:
                    chrom = spans[0][0]
            else:
                chrom, start, end = spans[0]
                status = r["coord_source"]
        else:
            chrom, start, end, status = liftover(r["build"], r["chrom"], int(r["start"]), int(r["end"]))
            if chrom and r["coord_source"] == "published_approx":
                status += "_approx"
        out.append(dict(
            source="curated_seed" if not o else "OMIA",
            source_id=(";".join("OMIA_var:" + i for i in ids)) or r["seed_id"],
            gene=r["gene"], type=r["type"], phenotype=r["phenotype"], breeds=r["breeds"],
            evidence="causal" if o else "established trait CNV",
            chrom=chrom, start=start, end=end, coord_status=status,
            orig=f"{r['build']}:{r['chrom']}:{r['start']}-{r['end']}",
            pmid=pmids, note=r["note"]))

    for vid, r in omia.items():
        if vid in seeded or r["Variant Type"] not in CNV_TYPES:
            continue
        g = r["g. or m."]
        m = re.search(r"(?:g\.\s*|:)(\d+)_(\d+)", g)
        if not m:
            continue
        s, e = int(m.group(1)), int(m.group(2))
        if e - s + 1 < MIN_CNV_BP:
            continue
        build = REF_BUILD.get(r["Reference Sequence"])
        for pat, b in ACC_BUILD:
            if re.search(pat, g):
                build = b
        build = build or "canFam3"
        chrom = "chr" + r["Chr."]
        lc, ls, le, st = liftover(build, chrom, s, e)
        out.append(dict(
            source="OMIA", source_id="OMIA_var:" + vid, gene=r["Gene"],
            type=CNV_TYPES[r["Variant Type"]], phenotype=r["Variant Phenotype"],
            breeds=r["Breed(s)"].replace(" (Dog)", ""),
            evidence=f"causal ({r['AVCG Pathogenicity Classification*'] or 'unclassified'})",
            chrom=lc, start=ls, end=le, coord_status=st,
            orig=f"{build}:{chrom}:{s}-{e}", pmid=r["PubMed ID(s)"].replace(", ", ";"),
            note=r["Verbal Description"][:200].replace("\n", " ").replace("\t", " ")))
    by_gene = defaultdict(list)
    for site in sv:
        for g in site["gene"].split("/"):
            by_gene[g].append(site)
    for x in out:
        x["tier"] = "A"
        if not x["start"]:
            # liftover failed: reuse Panel v3's hand-curated canFam4 breakpoints
            # when exactly one SV site of the same type exists for the gene
            cands = [site for site in by_gene.get(x["gene"], []) if site["type"] == x["type"]]
            if len(cands) == 1:
                site = cands[0]
                x["chrom"], x["start"], x["end"] = site["chrom"], int(site["start"]), int(site["end"])
                x["coord_status"] = f"panel_v3_curated ({x['coord_status']})"
    # one row per locus: OMIA often lists one CNV under several phenotypes or
    # papers (KITLG pigment + SCC; whole-gene F9/DMD records on a gene span)
    merged = {}
    for x in out:
        key = (x["chrom"], x["start"], x["end"], x["type"]) if x["start"] else id(x)
        if key not in merged:
            merged[key] = x
            continue
        m = merged[key]
        for f, sep in (("source_id", ";"), ("phenotype", "; "), ("breeds", "; "),
                       ("pmid", ";"), ("note", " | "), ("orig", ";")):
            vals = [v for v in m[f].split(sep) + x[f].split(sep) if v]
            m[f] = sep.join(dict.fromkeys(vals))
    out = list(merged.values())
    for x in out:
        x["panel_v3_site"] = match_panel_v3(sv, x["chrom"], x["start"], x["end"], x["gene"], x["type"]) \
            if x["chrom"] and x["start"] else ""
    return out


# ── tiers B and C: Serres-Armero 2021 ───────────────────────────────────────
def gr_chrom(c):
    c = c.strip()
    if c.lower().startswith("chrun"):
        return "chrUn_" + c[5:].lstrip("-_")
    return "chr" + c[3:] if c.lower().startswith("chr") else "chr" + c


def tier_b():
    by_win = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(GR, "derived_TableS2_CNV_GWAS_hits.tsv")), delimiter="\t"):
        by_win[(gr_chrom(r["chrom"]), int(r["start"]), int(r["end"]))].append(r)
    out = []
    for (c, s, e), hits in by_win.items():
        lc, ls, le, st = liftover("canFam3", c, s + 1, e)
        types = {h["sv_type"] for h in hits}
        desc = "; ".join(sorted({h["description"] for h in hits if h["description"] not in ("-", "")}))
        out.append(dict(
            tier="B", source="SerresArmero2021_TableS2", source_id=f"GR2021_S2:{c}:{s}-{e}",
            gene="", type="DUP" if types == {"dups"} else "DEL" if types == {"dels"} else "CNV",
            phenotype="; ".join(sorted({h["trait"] for h in hits})), breeds="",
            evidence="CNV-GWAS min p=" + min((h["pvalue"] for h in hits), key=float),
            chrom=lc, start=ls, end=le, coord_status=st, orig=f"canFam3:{c}:{s + 1}-{e}",
            pmid=PGR_PMID, note=desc[:300], panel_v3_site=""))
    log(f"[B] {sum(len(v) for v in by_win.values())} trait associations -> {len(out)} windows")
    return out


def tier_c():
    out = []
    for r in csv.DictReader(open(os.path.join(GR, "derived_TableS1_wolf_dog_village_differentiated_windows.tsv")),
                            delimiter="\t"):
        if not r["start"].isdigit():
            continue
        c = gr_chrom(r["chrom"])
        s, e = int(r["start"]), int(r["end"])
        lc, ls, le, st = liftover("canFam3", c, s + 1, e)
        mw, md = float(r["mean_wolf"]), float(r["mean_dog"])
        out.append(dict(
            tier="C", source="SerresArmero2021_TableS1", source_id=f"GR2021_S1:{c}:{s}-{e}",
            gene="", type="DUP" if md > mw else "DEL",
            phenotype="Wolf vs dog copy-number divergence (domestication)", breeds="",
            evidence=f"VST wolf-dog={r['VST_wolf_dog']}; mean CN wolf {mw}, dog {md}, village {r['mean_village']}",
            chrom=lc, start=ls, end=le, coord_status=st, orig=f"canFam3:{c}:{s + 1}-{e}",
            pmid=PGR_PMID, note=(r["gene_description"] if r["gene_description"] != "NA" else "")[:200],
            panel_v3_site=""))
    n1 = len(out)
    for line in open(os.path.join(GR, "Supplemental_Data_S4_DIFFERENTIATED-REGIONS.txt")):
        p = line.rstrip("\n").split("\t")
        m = re.match(r"(chr\w+):(\d+)-(\d+)", p[0])
        if not m:
            continue
        c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
        lc, ls, le, st = liftover("canFam3", c, s + 1, e)
        pairs = [x for x in p[1:] if x]
        clades = Counter(x for pr in pairs for x in pr.split("_") if x)
        out.append(dict(
            tier="C", source="SerresArmero2021_DataS4", source_id=f"GR2021_S4:{c}:{s}-{e}",
            gene="", type="CNV", phenotype="Breed-clade copy-number differentiation", breeds="",
            evidence=f"top 0.1% VST in {len(pairs)} clade pairs; most frequent clade: "
                     + ",".join(k for k, _ in clades.most_common(2)),
            chrom=lc, start=ls, end=le, coord_status=st, orig=f"canFam3:{c}:{s + 1}-{e}",
            pmid=PGR_PMID, note="", panel_v3_site=""))
    n2 = len(out)
    # Hoh lab breed-specific CNVRs on ROS_Cfam_1.0 (NC_051805.1..NC_051842.1
    # = chr1..chr38; the supplement does not name the assembly, NCBI does)
    for r in csv.DictReader(open(HOH, newline="", encoding="utf-8-sig"), delimiter="\t"):
        r = {k.strip(): (v or "").strip() for k, v in r.items()}
        acc = re.match(r"NC_0518(\d\d)\.1", r["chrom"])
        c = f"chr{int(acc.group(1)) - 4}"
        s, e = int(r["region_start"]), int(r["region_end"])
        lc, ls, le, st = liftover("ROS_Cfam_1.0", c, s, e)
        genes = [g for g in r["overlap_gene_names"].split(";") if g not in ("NA", "")]
        out.append(dict(
            tier="C", source="Hoh2026_mmc3", source_id=f"HOH2026:{c}:{s}-{e}",
            gene=",".join(g for g in genes if not unnamed(g))[:200],
            type="DUP" if r["cnv_type"] == "gain" else "DEL",
            phenotype="Breed-specific copy-number " + r["cnv_type"], breeds=r["signature_breeds"],
            evidence="breed carrier fraction " + r["breed_summary"].strip('"'),
            chrom=lc, start=ls, end=le, coord_status=st, orig=f"ROS_Cfam_1.0:{c}:{s}-{e}",
            pmid=HOH_REF, note=r["overlap_gene_class"][:200] if r["overlap_gene_class"] != "NA" else "",
            panel_v3_site=""))
    log(f"[C] {n1} wolf/dog windows + {n2 - n1} breed-clade regions + {len(out) - n2} Hoh 2026 breed-specific CNVRs")
    return out


COLUMNS = ["cnv_id", "tier", "source", "source_id", "chrom", "start", "end", "length",
           "type", "gene", "genes_overlapped", "phenotype", "breeds", "evidence",
           "pop_freq_dog", "pop_freq_wild", "pop_cn_range", "detect_by", "min_depth_x_for_depth_call",
           "panel_v3_site", "coord_status", "orig_coords", "pmid", "note"]


def main():
    os.makedirs(OUT, exist_ok=True)
    pop = build_population()
    pidx = pop_index(pop)
    omia = omia_rows()
    rows = tier_a(omia, panel_v3_sv()) + tier_b() + tier_c()

    order = {"A": 0, "B": 1, "C": 2}
    rows.sort(key=lambda x: (order[x["tier"]], x["chrom"] or "zz", x["start"] or 0))
    out = []
    for i, x in enumerate(rows, 1):
        placed = bool(x["chrom"] and x["start"])
        length = x["end"] - x["start"] + 1 if placed else ""
        genes = genes_overlapping(x["chrom"], x["start"], x["end"]) if placed else []
        if not x["gene"]:
            x["gene"] = ",".join(g.rstrip("*") for g in genes[:5])
        method, need = detection(length or 0, x["type"]) if placed else ("unresolved", "")
        p = pop_overlap(pidx, x["chrom"], x["start"], x["end"], x["type"]) if placed else None
        if not placed:
            log(f"[{x['tier']}] UNPLACED {x['source_id']} {x['gene']} {x['orig']} ({x['coord_status']})")
        out.append({
            "cnv_id": f"CNV{x['tier']}{i:04d}", "tier": x["tier"], "source": x["source"],
            "source_id": x["source_id"], "chrom": x["chrom"] or "", "start": x["start"] or "",
            "end": x["end"] or "", "length": length, "type": x["type"], "gene": x["gene"],
            "genes_overlapped": ",".join(genes[:40]) + (f",+{len(genes) - 40}" if len(genes) > 40 else ""),
            "phenotype": x["phenotype"], "breeds": x["breeds"], "evidence": x["evidence"],
            "pop_freq_dog": p["freq_dog"] if p else "", "pop_freq_wild": p["freq_wild"] if p else "",
            "pop_cn_range": f"{p['cn_min']}-{p['cn_max']} (median {p['cn_median']})" if p else "",
            "detect_by": method, "min_depth_x_for_depth_call": need,
            "panel_v3_site": x["panel_v3_site"], "coord_status": x["coord_status"],
            "orig_coords": x["orig"], "pmid": x["pmid"], "note": x["note"],
        })

    with open(os.path.join(OUT, "cnv_catalogue.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    pcols = list(pop[0].keys())
    with gzip.open(os.path.join(OUT, "cnv_population_regions.tsv.gz"), "wt") as f:
        w = csv.DictWriter(f, pcols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(pop, key=lambda r: (r["chrom"], r["start"])))

    t = Counter(r["tier"] for r in out)
    log(f"catalogue rows: {len(out)} ({dict(t)}); placed "
        f"{sum(1 for r in out if r['chrom'] and r['start'])}; population regions {len(pop)}")
    open(os.path.join(OUT, "build_report.txt"), "w").write("\n".join(report) + "\n")


if __name__ == "__main__":
    main()
