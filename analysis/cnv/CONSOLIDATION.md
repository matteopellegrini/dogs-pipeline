# Coverage-analysis consolidation: one 50kb source of truth

Status: DRAFT (2026-09-03) — written while the 1,283-dog karyotype backfill
runs; nothing here is implemented yet.

## Why

The pipeline currently carries two independent coverage-analysis stacks:

| | 1Mb stack (stage 6a/6b/6c) | 50kb stack (stage 6e) |
|---|---|---|
| per-dog data | `coverage_1mb.tsv`, `coverage_cnv.tsv` (adaptive) | `coverage_50kb.tsv.gz` (fixed grid) |
| panel | `coverage_1mb_panel.json` (18MB) + `coverage_cnv_panel.json` (169MB) | `coverage_50kb_panel.npz` (0.9MB) + `cov50k_matrix.npz` (archive) |
| caller | ratio-band events + own aneuploidy test | `segment_caller.py` (CBS-style, chromosome-first aneuploidy, sigma gates, recurrence track) |
| report artifact | `coverage_1mb.json` (chart + events), `cnv_homdel.json` | `cnv50_result.json` |
| UI | CoverageChart, CnvTable (legacy fallback) | LargeDnaChanges |

Two callers with different thresholds can disagree, and a karyotype chart that
flags what the "Large DNA changes" section doesn't (or vice versa) is
indefensible in a customer report. The 50kb caller is strictly the better
instrument; the only thing the 1Mb stack still does better is *display*
(a ~2,500-point genome view is readable; 47,091 points are not).

## Exactness argument

Both grids come from `samtools bedcov` base counts on the same BAM, and 1Mb is
an exact multiple of 50kb with aligned boundaries, so each 1Mb window's base
count is the sum of its 20 constituent 50kb windows (chromosome-end truncation
truncates both grids identically; summing base counts and dividing by the real
span reproduces the bedcov depth exactly). Panel statistics need per-dog
values, not summary stats (median of sums ≠ sum of medians) — and we keep the
full per-dog matrix (`cov50k_matrix.npz`, all dogs × 47,091 windows). Its
float16 storage costs ~0.1% relative error, negligible against per-window MADs
of 5–10%.

## Target architecture

**Single source of truth:** `coverage_50kb.tsv.gz` + `coverage_50kb_panel.npz`
+ `segment_caller.py`. Everything else is derived.

1. **Calls** — segments, aneuploidy, confidence: `cnv50_result.json` only.
   The 1Mb stack makes no calls of any kind.
2. **Karyotype chart** — `coverage_1mb.json` keeps its schema (CoverageChart
   untouched) but is produced by a new aggregation step:
   - per-dog 1Mb depths = 20:1 sum of the dog's 50kb grid;
   - panel bands / `pct_dogs` tail counts from a new
     `coverage_1mb_panel.json` built once by aggregating each matrix dog to
     1Mb (sex-split chrX, same JSON schema as today);
   - `_meta.events` and `_meta.aneuploidy` are **projected from
     `cnv50_result.json`** (mapped into the existing display schema), not
     recomputed — so chart and caller can never disagree. Ordering: run 6e
     before the chart emit inside stage 6.
3. **qc_result.json** — depth summaries derive from the same aggregated 1Mb
   windows (identical numbers); fastp/flagstat parts unchanged.

## What retires

- Stage 5's 1Mb bedcov (`coverage_1mb.tsv`) and adaptive-window bedcov
  (`coverage_cnv.tsv`) — after one clean cycle, since stage 6 currently dies
  without `coverage_cnv.tsv`.
- Stage 6b/6c: legacy adaptive CNV events + `cnv_homdel.json`, and the
  stage-12 SnpEff re-annotation patch of `cnv_homdel.json` (gene overlap now
  comes from `genes_canFam4.json` inside the 50kb caller).
- `coverage_cnv_panel.json` (169MB) and the 1Mb section of
  `analysis/coverage_panel/build_panels.py`; the new 1Mb display panel is
  built from `cov50k_matrix.npz` instead.
- The stale 6-dog relic `reference_panel/coverage_1mb.json`.
- UI: `CnvTable` legacy fallback in `LargeDnaChanges` (all published kits will
  carry `cnv50_result.json` after the current republish), and the chat route's
  `cnv_homdel.json` context block (its `cnv50` block already covers it).

## Migration order (each step independently verifiable)

1. **Build the display panel from the matrix**: new
   `analysis/cnv/build_1mb_display_panel.py` aggregates `cov50k_matrix.npz`
   20:1 → same JSON schema as `coverage_1mb_panel.json`. Validate against the
   just-rebuilt bedcov-based 1,283-dog panel: per-window medians should match
   to float16 error (<0.5%); pct/band arrays spot-checked on 3 dogs.
2. **Rewrite stage 6**: move 6e first; replace the 6a python block with the
   aggregation + projection step; drop 6b/6c; qc_result from aggregated
   windows. Single-dog test on COSMO3 + DOGS-Gen-111 (trisomy X must render
   identically in CoverageChart).
3. **Report edits**: chat route drops `cnv_homdel.json`; LargeDnaChanges drops
   the legacy fallback; delete CnvTable.
4. **Backfill + silent republish** (cheap: pure JSON recompute per dog, no
   BAM).
5. **After one clean cycle**: remove stage 5's 1Mb/adaptive bedcov emissions,
   the stage-6 `coverage_cnv.tsv` guard, stage-12 patch block, and the retired
   panels.

## Risks / notes

- The 1Mb ratio-band coloring in CoverageChart derives from `ratio` arrays, so
  a window can still *look* red without an event row; that is already true
  today and is exactly why events must come from one caller.
- chrX male PAR handling exists in both stacks (chart rescaling vs caller
  PAR/nonPAR); projection must map the caller's chrX calls onto the chart's
  rescaled ratio space (display-only concern).
- `segment_caller.py` sex inference should adopt the PAR/nonPAR ratio test
  (recorded TODO from the mosaic-X case) as part of step 2, so chart sex and
  caller sex come from one function.
- Old kits republished before this lands keep working: schema of every
  published artifact is unchanged throughout.
