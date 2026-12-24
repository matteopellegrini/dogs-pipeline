#!/usr/bin/env bash
# ============================================================
# run_dog_pipeline.sh  —  Full WGS → Dashboard pipeline
#
# Mode 1 — sample sheet (recommended):
#   bash run_dog_pipeline.sh sample_sheet.tsv [row] [from_stage]
#   Row defaults to 2 (first data row). TSV columns (tab-separated, header required):
#     sample_id  fastq_dir  age  output_name  work_dir  pub_dir  from_stage  sex  notes
#
# Mode 2 — positional args (legacy):
#   bash run_dog_pipeline.sh <DogName> [age] [from_stage] [fastq_dir]
#
# Sample sheet example (sample_sheet.tsv):
#   sample_id  fastq_dir                     age  output_name  work_dir                pub_dir                        from_stage
#   COSMO2     /path/to/COSMO2               3    cosmo2       /path/to/COSMO2/analysis /path/to/public/cosmo2        1
#   Kiki2      /path/to/Kiki                 7    kiki2        /path/to/Kiki2/analysis  /path/to/public/kiki2         1
# ============================================================
set -euo pipefail

# ── Site profile ─────────────────────────────────────────────
# One pipeline, several machines. A site profile supplies paths, tool locations
# and parallelism for wherever this is running. An explicit DOGS_SITE always
# wins; otherwise detect. $SGE_ROOT is set on Hoffman2 SGE nodes; Slurm nodes
# (Hoffman2 moved to Slurm 2026-10) have no SGE_ROOT, so also key on the project dir.
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DOGS_SITE="${DOGS_SITE:-$(
  if   [[ -n "${SGE_ROOT:-}" || -d /u/project/pellegrini ]]; then echo hoffman
  elif [[ "$(uname -s)" == Darwin ]]; then echo mac
  else                                     echo generic
  fi)}"
SITE_FILE="$PIPELINE_DIR/site/${DOGS_SITE}.sh"
[[ -f "$SITE_FILE" ]] || { echo "ERROR: no site profile at $SITE_FILE (DOGS_SITE=$DOGS_SITE)"; exit 1; }
# shellcheck source=/dev/null
source "$SITE_FILE"

D="${D:-/Users/matteopellegrini/Downloads/dogs}"   # base dir for default paths

# ── Parse arguments: sample sheet or legacy positional ───────
if [[ "${1:-}" == *.tsv ]]; then
    SHEET="$1"
    SHEET_ROW="${2:-2}"      # which data row to run (1-indexed including header, so 2 = first sample)
    FROM_STAGE_ARG="${3:-}"

    [[ -f "$SHEET" ]] || { echo "ERROR: sample sheet not found: $SHEET"; exit 1; }

    _row() { awk -F'\t' -v r="$SHEET_ROW" 'NR==r {print $'"$1"'}' "$SHEET"; }
    DOG_NAME=$(_row 1)
    FASTQ_DIR=$(_row 2)
    DOG_ACTUAL_AGE=$(_row 3)
    DOG_LOWER=$(_row 4)
    OUT=$(_row 5)
    PUB=$(_row 6)
    FROM_STAGE="${FROM_STAGE_ARG:-$(_row 7)}"
    FROM_STAGE="${FROM_STAGE:-1}"
# Optional stop point. Re-running one stage matters now that intermediates are
# not all kept: a coverage re-analysis must start at stage 6 (the BAM stage 5
# needs is discarded by local-scratch runs) and must not continue into stage 7,
# which needs that same BAM. Default 99 = run everything.
TO_STAGE="${TO_STAGE:-99}"

    [[ -n "$DOG_NAME" ]]  || { echo "ERROR: empty sample_id in row $SHEET_ROW of $SHEET"; exit 1; }
    [[ -n "$FASTQ_DIR" ]] || { echo "ERROR: empty fastq_dir in row $SHEET_ROW of $SHEET"; exit 1; }
    [[ -n "$OUT" ]]       || OUT="$D/$DOG_NAME/analysis"
    [[ -n "$PUB" ]]       || PUB="$D/dogs-app/public/$DOG_LOWER"
else
    # Legacy positional mode
    DOG_NAME="${1:?Usage: $0 <sample_sheet.tsv> [row] [from_stage]  OR  $0 <DogName> [age] [from_stage] [fastq_dir]}"
    DOG_ACTUAL_AGE="${2:-}"
    FROM_STAGE="${3:-1}"
    FASTQ_SRC="${4:-$DOG_NAME}"
    DOG_LOWER=$(echo "$DOG_NAME" | tr '[:upper:]' '[:lower:]')
    FASTQ_DIR=$D/$FASTQ_SRC
    OUT=$D/$DOG_NAME/analysis
    PUB=$D/dogs-app/public/$DOG_LOWER
fi
# Alignment reference. DEFAULT SINCE 2026-09-13: canFam4 + KP081776.1 as chrY
# (canFam4_plusY.fa), so Y reads map and stage 9d calls the paternal
# haplogroup. Reports processed before that date were aligned to canFam4.fa
# (no chrY) and are not backfilled. Override with FASTA=$D/canFam4.fa to
# reproduce an old alignment; under SGE an override reaches the job only via
# `qsub -v FASTA=...`. Coverage/karyotype windows exclude chrY (regex
# ^chr([0-9]+|X)$); GLIMPSE/snpEff/coat calls are per-site and unaffected.
FASTA="${FASTA:-$D/canFam4_plusY.fa}"
# BWA-MEM2 index prefix: the legacy reference is indexed under canFam4_idx;
# any other FASTA is indexed under its own path (build_ref_plusY.sh does).
if [[ "$FASTA" == "$D/canFam4.fa" ]]; then REF=$D/canFam4_idx; else REF="$FASTA"; fi
VEP_CACHE=$D/vep_cache

# Shared reference data (same for every dog)
# Imputation reference v2 (2026-11-11): Dog10K (1,929) + Dog Aging Project (7,828) haplotypes at the sites both
# carry, duplicates and monomorphic sites removed (analysis/imputation_panel/build_panel.sbatch). The old panel
# (dog10k_panel/AutoAndXPAR.Dog10K.phased_plus_disease_rh.bcf) held 116 all-ALT sites that made GLIMPSE2 abort
# 169 of 813 chunks, so 21% of the genome was never imputed. The 20 hand-added disease sites DAP lacks are
# imputed from a Dog10K-only window panel after the main run (ADDED_SITES below).
DOG10K_PANEL=${DOG10K_PANEL:-$D/ref_panel_v2/AutoAndXPAR.Dog10K_DAP.bcf}
ADDED_WINDOWS=${ADDED_WINDOWS:-$D/ref_panel_v2/added_windows.bcf}
ADDED_SITES=${ADDED_SITES:-$D/ref_panel_v2/added_sites.tsv}
CHUNKS_DIR=$D/COSMO/glimpse2_dog10k/chunks   # reuse existing chunk definitions
REF_JSON=$D/reference_json                     # shared reference JSONs (genome annotations,
                                               # OMIA catalogue, PRS baseline); deliberately
                                               # outside public/ so no genomic data is
                                               # world-readable and the cluster needs no app checkout
OMIA_DB=$REF_JSON/omia_variants.json           # OMIA variant catalogue (2026-10-28: + CYS3, + 16 OMIA-positioned breed variants, - somatic BRAF)
# Merged Parker + Dog10K breed panel (see analysis/breed_accuracy/README.md).
# Built by make_merged_plink.py with harmonised labels, village dogs grouped by
# region, wolves pooled, min-n 6 -> 230 breeds over 131,353 SNPs.
# Coverage panels-of-normals built from 96 dogs by
# analysis/coverage_panel/build_panels.py. Thresholds are calibrated per scale
# against replicate agreement — see that directory's README.
COV_PANEL_1MB=$D/reference_panel/coverage_1mb_panel.json
COV_PANEL_CNV=$D/reference_panel/coverage_cnv_panel.json
COV_Z_1MB=5.0
COV_Z_CNV=6.0
BREED_PANEL=${BREED_PANEL:-$D/breed_panel_v3b}   # v3 (2026-12-03): v2.3 + ~5,800 public genomes (pseudo-haploid, half weight), 321 populations (minus NZ Heading Dog, Huntaway, Shiloh, VILLAGE_Ukraine); breed_panel_v23 = v2.3 (318); breed_panel_v2 = v2 (311); breed_panel/ = v1
# breed_panel_v21/ (2026-10-29, 322) is NOT the default: its imputed public-genome columns drew rare breeds (Dutch Shepherd,
# Sloughi, Podengo, Kelpie...) into customer mixes.
BREED_SITES=$BREED_PANEL/sites.tsv     # chrom, pos, a1, a2 in Phat row order
BREED_PHAT=$BREED_PANEL/phat.npy       # (131353 x N_breeds) float32 allele frequencies
BREED_LABELS=$BREED_PANEL/breeds.txt   # canonical breed names, Phat column order
BREED_LASSO=0.3                        # non-negative L1 penalty; see lasso_sweep.py
SCOPE_P=$D/COSMO/analysis/cosmo_scope177Phat.txt     # (143933 SNPs × 177 breeds) full Parker panel allele freq matrix
SCOPE_CLUST=$D/COSMO/analysis/scope_clust.txt        # breed ordering for Phat columns
PARKER_BIM=$D/COSMO/analysis/cosmo_parker_full.bim
PARKER_FAM=$D/COSMO/analysis/cosmo_parker_full.fam
PARKER_BED=$D/COSMO/analysis/cosmo_parker_full.bed

SNPEFF_DB="canFam4_NCBI_AR106"   # SnpEff database built on canFam4 from NCBI RefSeq AR106 (cluster/build_snpeff_canfam4.sh);
                                 # the stock ROS_Cfam_1.115 is Ensembl ROS_Cfam_1.0, a different assembly

# Microbiome
METAPHLAN_BIN="${METAPHLAN_BIN:-$HOME/Library/Python/3.9/bin/metaphlan}"
MICROBIOME_REF="$D/reference_panel/microbiome_panel.json"

# Strip PATH entries with spaces (e.g. Claude plugin paths) that break $MM word-splitting
PATH=$(echo "$PATH" | tr ':' '\n' | grep -v ' ' | tr '\n' ':' | sed 's/:$//')
export PATH

# Use env bin dirs directly — avoids micromamba lock contention when multiple
# tools run simultaneously in a pipe (bwa | samtools sort | fixmate | markdup).
ENV_GENOMICS="${ENV_GENOMICS:-$HOME/micromamba/envs/genomics}"
ENV_GLIMPSE="${ENV_GLIMPSE:-$HOME/micromamba/envs/glimpse_x86}"
# Put the pinned genomics env first on PATH. Several inline Python blocks invoke
# `samtools`/`bcftools` by bare name; without this they resolve to whatever the
# host happens to provide — Homebrew on the Mac, nothing at all on Hoffman, where
# Stage 6 died with FileNotFoundError. Prepending makes every bare invocation use
# the same pinned build the rest of the pipeline uses via $MM.
export PATH="$ENV_GENOMICS/bin:$PATH"

MM="env PATH=$ENV_GENOMICS/bin:$PATH LD_LIBRARY_PATH=$ENV_GENOMICS/lib"
MM_GLIMPSE="env PATH=$ENV_GLIMPSE/bin:$PATH LD_LIBRARY_PATH=$ENV_GLIMPSE/lib"
NPROC="${NPROC:-8}"
GLIMPSE_PARALLEL="${GLIMPSE_PARALLEL:-8}"

# ── Node-local scratch ───────────────────────────────────────
# On a cluster, $OUT accumulates ~15-20GB of intermediates per sample (3GB BAM,
# merged/trimmed FASTQs, GLIMPSE chunks, SnpEff output). Ninety-six tasks doing
# that on shared project storage is slow and antisocial, so the working
# directory moves to node-local disk and only small artifacts are copied back.
#
# $PUB is NOT redirected — the result JSONs are the product and belong on
# shared storage.
#
# Consequence: intermediates vanish with the job, so --from-stage resume is not
# possible for local-scratch runs. Array jobs always start from stage 1 anyway.
FINAL_OUT=""
# Scratch is for FRESH runs only. A resume (--from-stage > 1) reads intermediates
# that a previous run left in the persistent work directory; redirecting $OUT to
# an empty scratch makes them invisible. That is not hypothetical — job 14285418
# resumed 96 dogs from stage 9, found no BCF, and Stage 9 wrote a uniform
# breed profile from zero coverage before Stage 10 died.
if (( FROM_STAGE > 1 )) && [[ "${USE_LOCAL_SCRATCH:-0}" == "1" ]]; then
  echo "NOTE: resuming from stage $FROM_STAGE — using $OUT directly, not scratch" >&2
  USE_LOCAL_SCRATCH=0
fi
if [[ "${USE_LOCAL_SCRATCH:-0}" == "1" ]]; then
  # Defaults to $TMPDIR (node-local, auto-cleaned by the scheduler). Set
  # LOCAL_SCRATCH_ROOT to a shared scratch filesystem instead if $TMPDIR is too
  # small — that trades local-disk speed for capacity, and we clean up ourselves.
  _scratch="${LOCAL_SCRATCH_ROOT:-${TMPDIR:-}}"
  # A site profile that sets LOCAL_SCRATCH_ROOT is stating where intermediates
  # belong, so create it rather than treating "does not exist yet" as "disabled".
  # Falling back silently is worse than failing: 96 samples x ~18GB of
  # intermediates then accumulate in $OUT forever instead of being cleaned up
  # after each sample, and nothing says so except one line of stderr.
  # $TMPDIR is different — it is a fallback guess, so a missing one just disables.
  if [[ -n "${LOCAL_SCRATCH_ROOT:-}" ]] && ! mkdir -p "$_scratch" 2>/dev/null; then
    echo "ERROR: LOCAL_SCRATCH_ROOT=$_scratch does not exist and cannot be created" >&2
    exit 1
  fi
  if [[ -n "$_scratch" && -d "$_scratch" ]]; then
    FINAL_OUT="$OUT"
    OUT="$_scratch/${DOG_LOWER}/analysis"
    mkdir -p "$FINAL_OUT"
  else
    echo "WARNING: USE_LOCAL_SCRATCH=1 but no usable scratch root" \
         "(LOCAL_SCRATCH_ROOT='${LOCAL_SCRATCH_ROOT:-}', TMPDIR='${TMPDIR:-}')" \
         "— intermediates stay in $OUT and will NOT be cleaned up" >&2
  fi
fi

mkdir -p "$OUT" "$PUB"
LOG=$OUT/pipeline.log

# A logging failure must never decide the pipeline's exit status — see the
# EXIT-trap bug above.
log() { echo "[$(date '+%H:%M:%S')] $*" | tee -a "$LOG" || true; }
die() { log "ERROR: $*"; exit 1; }

log "Site profile: $DOGS_SITE  (D=$D, NPROC=$NPROC, GLIMPSE_PARALLEL=$GLIMPSE_PARALLEL, publish=$PUBLISH_RESULTS)"
log "Run config: sample=$DOG_NAME from_stage=$FROM_STAGE out=$OUT"
log "Reference: $FASTA (bwa-mem2 index $REF)$( grep -q "^chrY" "$FASTA.fai" 2>/dev/null && echo " — chrY present, Y haplogroup enabled" )"

# ── Preflight ────────────────────────────────────────────────
# Every prerequisite is checked up front. Previously a missing tool or reference
# surfaced as a crash deep into a 75-minute run; on a cluster that is 100 array
# tasks failing at 3am instead of one clear message before anything starts.
preflight() {
  local missing=0
  local t
  for t in "$ENV_GENOMICS/bin/bwa-mem2" "$ENV_GENOMICS/bin/samtools" \
           "$ENV_GENOMICS/bin/bcftools" "$ENV_GENOMICS/bin/fastp" \
           "$ENV_GLIMPSE/bin/GLIMPSE2_phase" "$ENV_GLIMPSE/bin/GLIMPSE2_ligate" \
           "$METAPHLAN_BIN"; do
    [[ -x "$t" ]] || { log "  MISSING TOOL: $t"; missing=1; }
  done
  # Every reference the pipeline reads. Derived from a sweep of $D/... paths in
  # this script — stages 8, 11 and 12 each died on a different missing file
  # because the transfer list was assembled by hand.
  for f in "$FASTA" "$DOG10K_PANEL" "$MICROBIOME_REF" "$PARKER_BED" "$PARKER_BIM" "$PARKER_FAM" \
           "$SCOPE_P" "$SCOPE_CLUST" "$OMIA_DB" "$REF_JSON/prs_reference.json" \
           "$REF_JSON/prs_lmm_betas.json.gz" \
           "$REF_JSON/darwins_ark_size_prs.tsv.gz" "$REF_JSON/darwins_ark_blend.json" \
           "$REF_JSON/darwins_ark/manifest.json.gz" "$REF_JSON/darwins_ark/wts_biddability.tsv.gz" \
           "$REF_JSON/mito_haplogroups.json.gz" "$REF_JSON/ortho_risk.json" \
           "$D/reference_panel/coverage_50kb_panel.npz" \
           "$D/relatives_ref/geno.npy" "$D/relatives_ref/meta.json.gz" "$D/relatives_ref/keys.tsv" \
           "$D/COSMO/glimpse2_dog10k/het_out/dog10k_het.het" \
           "$D/COSMO/glimpse2_dog10k/het_out/panel_af.tsv.gz"; do
    [[ -e "$f" ]] || { log "  MISSING REFERENCE: $f"; missing=1; }
  done
  [[ -d "$CHUNKS_DIR" ]] || { log "  MISSING REFERENCE: $CHUNKS_DIR"; missing=1; }
  # GLIMPSE2 is built with AVX2. On a node without it the binary prints its
  # banner and then dies with SIGILL *inside the compute loop* — so it cannot be
  # caught by running --help. Every chunk fails in ~0.2s, Stage 7 produces no
  # genotypes, and the run dies 45 minutes later when bcftools concat gets no
  # input. Job 14270502 task 19 lost DOGS-Gen-28 exactly this way on n6161.
  # A heterogeneous cluster will keep handing us such nodes; catch it in 1ms.
  # Only enforced when this run actually reaches Stage 7 — stage-6-only or
  # stage-9+ backfills never touch GLIMPSE2 and must not be refused a node
  # for a binary they will not execute.
  if (( FROM_STAGE <= 7 && TO_STAGE >= 7 )) \
     && [[ -r /proc/cpuinfo ]] && ! grep -qm1 '\bavx2\b' /proc/cpuinfo; then
    log "  CPU LACKS avx2 on $(hostname) — GLIMPSE2 would crash with SIGILL in Stage 7"
    missing=1
  fi
  # Inline Python calls these by bare name — make sure PATH resolves them into
  # the pinned env rather than to a host copy (or nothing).
  for b in samtools bcftools; do
    _r="$(command -v "$b" 2>/dev/null || true)"
    if [[ -z "$_r" ]]; then
      log "  '$b' not on PATH"; missing=1
    elif [[ "$_r" != "$ENV_GENOMICS/bin/$b" ]]; then
      log "  WARNING: bare '$b' resolves to $_r, not $ENV_GENOMICS/bin/$b"
    fi
  done
  # estimate_chunk indexes every chunk with `$MM_GLIMPSE bcftools index` and
  # DELETES the chunk on failure. The glimpse env has no bcftools of its own, so
  # if it is not inherited from PATH here, a whole Stage 7 silently produces
  # nothing after hours of work. Check the exact invocation the pipeline uses.
  $MM_GLIMPSE bcftools --version >/dev/null 2>&1 \
    || { log "  bcftools not reachable under \$MM_GLIMPSE — every chunk would be deleted after genotyping"; missing=1; }
  $MM_GLIMPSE GLIMPSE2_phase --help >/dev/null 2>&1 \
    || { log "  GLIMPSE2_phase not runnable under \$MM_GLIMPSE"; missing=1; }

  # Stage 10 needs a JVM for SnpEff.
  if [[ ! -x "$ENV_GENOMICS/bin/java" ]] && ! find "$ENV_GENOMICS/lib/jvm/bin" -name java >/dev/null 2>&1 \
     && ! command -v java >/dev/null 2>&1; then
    log "  java not found — Stage 10 (SnpEff) needs it"; missing=1
  fi

  # Stage 15 needs MetaPhlAn's ~8GB database. It is downloaded separately from
  # the tool, so the binary existing proves nothing; without it Stage 15 fails
  # around 40 minutes into a run.
  if [[ -n "${METAPHLAN_DB:-}" ]]; then
    [[ -d "$METAPHLAN_DB" ]] || { log "  METAPHLAN_DB is not a directory: $METAPHLAN_DB"; missing=1; }
    # A pinned index must actually be there, or MetaPhlAn quietly downloads ~40GB
    # of a different version instead of failing.
    if [[ -n "${METAPHLAN_INDEX:-}" && -d "$METAPHLAN_DB" ]]; then
      compgen -G "$METAPHLAN_DB/${METAPHLAN_INDEX}*.bt2l" >/dev/null \
        || { log "  METAPHLAN_INDEX $METAPHLAN_INDEX has no .bt2l files in $METAPHLAN_DB"; missing=1; }
    fi
  elif [[ -x "$METAPHLAN_BIN" ]]; then
    "$METAPHLAN_BIN" --version 2>&1 | grep -qi "installed databases" \
      || log "  WARNING: MetaPhlAn reports no installed database — Stage 15 will fail. Either run
        $METAPHLAN_BIN --install, or set METAPHLAN_DB to an existing database directory."
  fi

  # node only matters where this site actually publishes; the cluster stages
  # results instead and publishes later from a login node.
  if [[ "${PUBLISH_RESULTS:-0}" == "1" ]] && ! command -v node >/dev/null 2>&1; then
    log "  node not found — Stage 17 publishes with it (set PUBLISH_RESULTS=0 to stage instead)"; missing=1
  fi
  # Every inline Python block runs under DATA_PYTHON, so it needs the full set —
  # pysam included, which the stage-8/9 blocks import.
  if [[ -z "${DATA_PYTHON:-}" || ! -x "${DATA_PYTHON:-}" ]]; then
    log "  DATA_PYTHON not set or not executable: ${DATA_PYTHON:-<unset>}"; missing=1
  else
    for _m in numpy pysam pandas scipy sklearn; do
      "$DATA_PYTHON" -c "import $_m" 2>/dev/null || { log "  DATA_PYTHON ($DATA_PYTHON) lacks $_m"; missing=1; }
    done
    "$DATA_PYTHON" -c 'import sys; sys.exit(0 if sys.version_info >= (3,7) else 1)' \
      || { log "  DATA_PYTHON ($DATA_PYTHON) is $("$DATA_PYTHON" -V 2>&1) — 3.7+ required"; missing=1; }
  fi
  (( missing == 0 )) || die "Preflight failed for site '$DOGS_SITE' — see above. Nothing has been run."
  log "Preflight OK"
}
preflight

# Validate a site's setup without running anything:
#     DOGS_SITE=hoffman bash run_dog_pipeline.sh sample_sheet.tsv 2 1 --preflight-only
if [[ " $* " == *" --preflight-only "* ]]; then
  log "--preflight-only — exiting before any work"
  exit 0
fi

PIPELINE_START=$(date +%s)
PEAK_MEM_FILE=$(mktemp)
echo 0 > "$PEAK_MEM_FILE"

# Background process: poll RSS of this process tree every 10 s and record peak
(
  while kill -0 $$ 2>/dev/null; do
    # Sum RSS of all processes owned by current user (macOS-compatible)
    rss_kb=$(ps -u "$(id -u)" -o rss= 2>/dev/null | awk 'BEGIN{t=0} {t+=$1} END{print t}')
    cur=$(cat "$PEAK_MEM_FILE")
    if (( rss_kb > cur )); then echo "$rss_kb" > "$PEAK_MEM_FILE"; fi
    sleep 10
  done
) &
MEM_POLL_PID=$!

# Print runtime + peak memory summary on exit (normal or error)
# Small, high-value artifacts worth keeping from a local-scratch run. The BAM,
# FASTQs, GLIMPSE chunks and SnpEff output are deliberately NOT kept — the JSONs
# in $PUB are the product, and realigning is cheaper than storing 3GB x 96.
#   coverage_*.tsv     feed the panel-of-normals work
#   *_metaphlan.*      let stage 15 be re-run without remapping
#   fastp.*            QC provenance
_keep_from_scratch() {
  [[ -n "$FINAL_OUT" && -d "$OUT" ]] || return 0
  mkdir -p "$FINAL_OUT"
  local f
  # markdup.bam is KEPT while the pipeline is still being iterated on —
  # deleting it forced three realignment campaigns (stage-8/13 reruns,
  # sites.bam, 50kb grid). BUT the per-user quota on the project filesystem
  # is nearly consumed by unrelated data (batch 14583198 went Eqw on 'Disk
  # quota exceeded'), so when BAM_ARCHIVE_DIR is set (site profile) the BAM
  # lands there — the archive filesystem has two orders of magnitude more
  # headroom — with a symlink in FINAL_OUT so stage 8/13 fallback still
  # resolves. Revisit (delete or CRAM) once the callers settle.
  for f in pipeline.log pipeline.done fastp.json fastp.html \
           coverage_1mb.tsv coverage_cnv.tsv coverage_50kb.tsv.gz \
           sites.bam sites.bam.bai sites.bam.csi sites.bed \
           "${DOG_LOWER}_metaphlan.txt" "${DOG_LOWER}_metaphlan.mapout.bz2"; do
    [[ -e "$OUT/$f" ]] && cp -p "$OUT/$f" "$FINAL_OUT/$f" 2>/dev/null || true
  done
  local bam
  for bam in markdup.bam markdup.bam.bai markdup.bam.csi; do
    [[ -e "$OUT/$bam" ]] || continue
    if [[ -n "${BAM_ARCHIVE_DIR:-}" ]] && mkdir -p "$BAM_ARCHIVE_DIR" 2>/dev/null; then
      cp -p "$OUT/$bam" "$BAM_ARCHIVE_DIR/${DOG_LOWER}.$bam" 2>/dev/null \
        && ln -sf "$BAM_ARCHIVE_DIR/${DOG_LOWER}.$bam" "$FINAL_OUT/$bam" 2>/dev/null || true
    else
      cp -p "$OUT/$bam" "$FINAL_OUT/$bam" 2>/dev/null || true
    fi
  done
  # The imputed BCF too. It was deliberately left out as an intermediate, but
  # that made stages 8-13 unrepeatable: re-scoring 96 dogs against a revised
  # breed panel needed a full re-run from stage 1 (~90 min each) instead of
  # minutes, and we have now wanted exactly that twice. ~200MB per dog, so ~19GB
  # for 96 against ~7TB free — cheap insurance for a pipeline whose downstream
  # models are still being iterated on.
  if [[ -d "$OUT/glimpse2" ]]; then
    mkdir -p "$FINAL_OUT/glimpse2"
    for f in "$OUT/glimpse2/"*_imputed_dog10k.bcf*; do
      [[ -e "$f" ]] && cp -p "$f" "$FINAL_OUT/glimpse2/" 2>/dev/null || true
    done
  fi
  # Remove the working directory ourselves, but ONLY on success. $TMPDIR would be
  # cleaned by the scheduler anyway; a shared scratch root would not, and 96 x
  # ~18GB left behind fills 2TB fast. On failure it is left in place so the run
  # can be debugged.
  if [[ -e "$OUT/pipeline.done" ]]; then
    echo "[$(date '+%H:%M:%S')] Kept artifacts in $FINAL_OUT; removing scratch $OUT" \
      | tee -a "$FINAL_OUT/pipeline.log" 2>/dev/null || true
    rm -rf "$OUT" 2>/dev/null || true
    # $LOG lived inside the directory just removed, and _finish still has its
    # summary to print. Without this the tee fails, and because we are inside
    # the EXIT trap under set -e that failure becomes the script's exit status:
    # every task in job 14306032 reported "pipeline exited 1" after completing
    # successfully. Repointing also means the runtime and peak-memory summary
    # lands in the log we keep, instead of being written to a deleted file.
    LOG="$FINAL_OUT/pipeline.log"
    # $OUT is <scratch>/<dog>/analysis — take the <dog> wrapper too, or scratch
    # accumulates one empty directory per sample (96 here, 1045 for the
    # microbiome reference rebuild). rmdir only ever removes an empty directory,
    # so this cannot touch a sibling run's data.
    rmdir "$(dirname "$OUT")" 2>/dev/null || true
  else
    echo "[$(date '+%H:%M:%S')] Kept artifacts in $FINAL_OUT; scratch RETAINED for debugging: $OUT" \
      | tee -a "$FINAL_OUT/pipeline.log" 2>/dev/null || true
  fi
}

_finish() {
  kill "$MEM_POLL_PID" 2>/dev/null || true
  _keep_from_scratch
  local end=$(date +%s)
  local elapsed=$(( end - PIPELINE_START ))
  local h=$(( elapsed / 3600 ))
  local m=$(( (elapsed % 3600) / 60 ))
  local s=$(( elapsed % 60 ))
  # An existing-but-empty peak file made $peak_kb empty, and the awk below then
  # parsed "/1048576" as a regex — failing the exit trap after a successful run.
  local peak_kb=$(cat "$PEAK_MEM_FILE" 2>/dev/null || echo 0)
  peak_kb=${peak_kb:-0}
  local peak_mb=$(( peak_kb / 1024 ))
  local peak_gb
  peak_gb=$(awk "BEGIN{printf \"%.1f\", $peak_kb/1048576}")
  rm -f "$PEAK_MEM_FILE"
  log "========================================"
  log " Total runtime : ${h}h ${m}m ${s}s"
  log " Peak memory   : ${peak_mb} MB (${peak_gb} GB)"
  log "========================================"
}
trap _finish EXIT

log "========================================"
log " Pipeline start: $DOG_NAME"
log " FASTQ dir: $FASTQ_DIR"
log " Output:    $OUT"
log " Public:    $PUB"
log "========================================"

# Pre-derive path variables so they're available when skipping early stages
IMPUTED_BCF="$OUT/glimpse2/${DOG_LOWER}_imputed_dog10k.bcf"

if (( FROM_STAGE <= 1 && TO_STAGE >= 1 )); then

# ── Stage 1: Merge FASTQ ─────────────────────────────────────
log "=== Stage 1: Merge FASTQ lanes ==="
R1_FILES=$(ls "$FASTQ_DIR"/*_R1_*.fastq.gz 2>/dev/null | sort -V) || die "No R1 FASTQ files in $FASTQ_DIR"
R2_FILES=$(ls "$FASTQ_DIR"/*_R2_*.fastq.gz 2>/dev/null | sort -V) || die "No R2 FASTQ files in $FASTQ_DIR"
log "R1 files: $(echo $R1_FILES | tr ' ' '\n' | wc -l)"
log "R2 files: $(echo $R2_FILES | tr ' ' '\n' | wc -l)"

cat $R1_FILES > "$OUT/merged_R1.fastq.gz"
cat $R2_FILES > "$OUT/merged_R2.fastq.gz"
log "Merged: R1=$(ls -lh $OUT/merged_R1.fastq.gz | awk '{print $5}'), R2=$(ls -lh $OUT/merged_R2.fastq.gz | awk '{print $5}')"

# Conversion guard (2026-12-20). The old lab delivered bisulfite / targeted-bisulfite
# libraries (DT..., TBS-PL...) alongside the genome ones under the same kit number;
# 32 of them were genotyped as WGS and one reached a customer report. Sample 200k
# pairs: a converted library has C-poor reads whose mates are G-poor. Refuse outright
# when the library is converted; stage 17 holds publishing when a smaller share is.
# Override (deliberate methylation work only): ALLOW_CONVERTED=1.
python3 "$D/analysis/qc/conversion_check.py" "$OUT/merged_R1.fastq.gz" "$OUT/merged_R2.fastq.gz" \
    "$OUT/conversion_check.json" 2>&1 | tee -a "$LOG" || log "WARNING: conversion check did not run"
CONV_VERDICT=$(python3 -c "import json;print(json.load(open('$OUT/conversion_check.json'))['verdict'])" 2>/dev/null || echo unknown)
if [[ "$CONV_VERDICT" == converted && "${ALLOW_CONVERTED:-0}" != 1 ]]; then
    rm -f "$OUT/merged_R1.fastq.gz" "$OUT/merged_R2.fastq.gz"
    die "Bisulfite/enzymatic-converted library (see $OUT/conversion_check.json) — this is not a genome library. Check the kit's deliveries for a DW/WGS file and point the sample sheet at it."
fi
fi # end stage 1

if (( FROM_STAGE <= 2 && TO_STAGE >= 2 )); then
# ── Stage 2: Adapter trimming ─────────────────────────────────
log "=== Stage 2: Adapter trimming (fastp) ==="
$MM fastp \
  --in1  "$OUT/merged_R1.fastq.gz" \
  --in2  "$OUT/merged_R2.fastq.gz" \
  --out1 "$OUT/trimmed_R1.fastq.gz" \
  --out2 "$OUT/trimmed_R2.fastq.gz" \
  --detect_adapter_for_pe \
  --trim_poly_g --trim_poly_x \
  --length_required 36 \
  --qualified_quality_phred 20 \
  --thread $NPROC \
  --json "$OUT/fastp.json" \
  --html "$OUT/fastp.html" \
  2>"$OUT/fastp.log"
rm -f "$OUT/merged_R1.fastq.gz" "$OUT/merged_R2.fastq.gz"
log "Trimming done"
fi # end stage 2

if (( FROM_STAGE <= 4 && TO_STAGE >= 4 )); then
# ── Stages 3+4: Alignment → sort → fixmate → markdup (single pipe) ──
# Piping avoids writing the intermediate SAM (~30-50 GB) and namesorted/
# fixmate BAMs to disk — cuts disk I/O by ~3-4x and wall time by ~40%.
log "=== Stage 3: Alignment (bwa-mem2) ==="
log "=== Stage 4: Sort + markdup (piped) ==="
# Sort spills go to node-local $TMPDIR, not $OUT: thousands of small temp files on the network filesystem
# degraded the whole cluster (Hoffman2 support, 2026-11-24).
SORT_TMP=$(mktemp -d "${TMPDIR:-/tmp}/sort_${DOG_NAME}.XXXXXX")
$MM bwa-mem2 mem \
  -t $NPROC \
  -R "@RG\tID:${DOG_NAME}\tSM:${DOG_NAME}\tPL:ILLUMINA\tLB:WGS" \
  "$REF" \
  "$OUT/trimmed_R1.fastq.gz" \
  "$OUT/trimmed_R2.fastq.gz" \
  2>"$OUT/bwa.log" \
| $MM samtools sort -n -@ $NPROC -T "$SORT_TMP/n" \
| $MM samtools fixmate -m -@ $NPROC - - \
| $MM samtools sort -@ $NPROC -T "$SORT_TMP/c" \
| $MM samtools markdup -@ $NPROC --write-index - "$OUT/markdup.bam"
rm -rf "$SORT_TMP"
rm -f "$OUT/trimmed_R1.fastq.gz" "$OUT/trimmed_R2.fastq.gz"
$MM samtools flagstat "$OUT/markdup.bam" | tee -a "$LOG"
log "BAM ready: $OUT/markdup.bam"

# ── Permanent mini-BAM of known-variant regions ──────────────────────────
# Disk cleanup deletes markdup.bam eventually; when stage 8/13 was later rerun
# on 92 BAM-less dogs it silently degraded every read-based call to
# "insufficient reads". Keep a few-MB extract (catalogue sites, MC1R, TYRP1,
# PMEL merle junction, chrM) so read-based stages can always be rerun.
"$DATA_PYTHON" - << PYEOF > "$OUT/sites.bed"
import json
regs = [('chrM', 0, 17000), ('chr10', 643510, 645512),
        ('chr5', 64185000, 64189000), ('chr11', 33399000, 33402000),
        # ASIP ventral promoter, hair-cycle promoter and coding exon 4 (A locus)
        ('chr24', 23863000, 23865000), ('chr24', 23890500, 23893000), ('chr24', 23906000, 23906400)]
db = json.load(open("$OMIA_DB"))
for v in db['variants']:
    c, p = v.get('chrom'), v.get('pos')
    if not c or not p: continue
    e = v.get('pos_end') or p
    regs.append((c, max(0, int(p) - 500), int(e) + 500))
for c, s, e in regs: print(f'{c}\t{s}\t{e}')
PYEOF
$MM samtools view -b -M -L "$OUT/sites.bed" "$OUT/markdup.bam" > "$OUT/sites.bam"
$MM samtools index "$OUT/sites.bam"
log "sites.bam ready ($($MM samtools view -c "$OUT/sites.bam") reads at known-variant regions)"
fi # end stages 3+4

if (( FROM_STAGE <= 5 && TO_STAGE >= 5 )); then
# ── Stage 5: Coverage windows (1Mb for karyotype; adaptive for CNV) ─
log "=== Stage 5: Coverage windows ==="

# 5a — 1Mb windows for karyotype
awk 'BEGIN{OFS="\t"} $1~/^chr([0-9]+|X)$/ {
  for(s=0; s<$2; s+=1000000)
    print $1, s, (s+1000000<$2 ? s+1000000 : $2)
}' "$FASTA.fai" > "$OUT/windows_1mb.bed"
$MM samtools bedcov "$OUT/windows_1mb.bed" "$OUT/markdup.bam" > "$OUT/coverage_1mb.tsv"
log "1Mb coverage: $(wc -l < $OUT/coverage_1mb.tsv) windows"

# 5b — estimate mean depth from 1Mb data, then compute adaptive CNV window
# Artifact rejection is handled by the 6-dog reference panel (ref_depth_pct), so windows
# can be small enough to detect known deletions (~50-100kb at 2-6x depth).
# Formula: w = max(15000, 50000 / mean) → 23kb @ 2x, 15kb @ 3x+
# A deletion must occupy ~85% of the window to cross the <15% depth threshold.
CNV_WINDOW=$(awk '
  { bases+=$4; size+=($3-$2) }
  END {
    mean = bases/size
    w = int(50000 / mean + 0.5)
    if (w < 15000)  w = 15000
    if (w > 200000) w = 200000
    print w
  }
' "$OUT/coverage_1mb.tsv")
log "Adaptive CNV window: ${CNV_WINDOW} bp (50000/mean, min 15kb, max 200kb)"

awk -v w="$CNV_WINDOW" 'BEGIN{OFS="\t"} $1~/^chr([0-9]+|X)$/ {
  for(s=0; s<$2; s+=w)
    print $1, s, (s+w<$2 ? s+w : $2)
}' "$FASTA.fai" > "$OUT/windows_cnv.bed"
$MM samtools bedcov "$OUT/windows_cnv.bed" "$OUT/markdup.bam" > "$OUT/coverage_cnv.tsv"
log "CNV coverage: $(wc -l < $OUT/coverage_cnv.tsv) windows"

# 5c — fixed 50kb grid for the unified CNV framework (planned replacement for
# the dual 1Mb/adaptive scheme): one window scale for every dog regardless of
# depth, so a cohort panel-of-normals can be built per window and segments can
# span 50kb to whole chromosomes. Emitted for every sample NOW so the batch in
# flight captures it while its BAM still exists (~2MB gz; kept from scratch).
awk 'BEGIN{OFS="\t"} $1~/^chr([0-9]+|X)$/ {
  for(s=0; s<$2; s+=50000)
    print $1, s, (s+50000<$2 ? s+50000 : $2)
}' "$FASTA.fai" > "$OUT/windows_50kb.bed"
$MM samtools bedcov "$OUT/windows_50kb.bed" "$OUT/markdup.bam" | gzip > "$OUT/coverage_50kb.tsv.gz"
log "50kb coverage: $(gunzip -c "$OUT/coverage_50kb.tsv.gz" | wc -l) windows"
fi # end stage 5

if (( FROM_STAGE <= 6 && TO_STAGE >= 6 )); then
# ── Stage 6: Coverage + QC + CNV JSON ────────────────────────
log "=== Stage 6: Coverage / QC / CNV JSON ==="

# CNV_WINDOW is computed in stage 5, so resuming at stage 6 left it unset and
# set -u killed the run. That mattered: stage 5 needs markdup.bam, which
# local-scratch runs discard, whereas coverage_cnv.tsv is kept — so stage 6 is
# exactly where a coverage re-analysis has to restart. Recover the window width
# from the data instead of depending on an earlier stage's variable.
if [[ -z "${CNV_WINDOW:-}" ]]; then
  [[ -s "$OUT/coverage_cnv.tsv" ]] \
    || die "stage 6 needs $OUT/coverage_cnv.tsv (run from stage 5 to regenerate it)"
  CNV_WINDOW=$(awk 'NR==1 {print $3-$2; exit}' "$OUT/coverage_cnv.tsv")
  log "Recovered CNV window from coverage_cnv.tsv: ${CNV_WINDOW} bp"
fi
"$DATA_PYTHON" - << PYEOF
import json, collections, statistics, subprocess, re, os

tsv_1mb  = "$OUT/coverage_1mb.tsv"
tsv_cnv  = "$OUT/coverage_cnv.tsv"
pub      = "$PUB"
cnv_win  = int("$CNV_WINDOW")

def chrom_key(c):
    c2 = c.replace('chr','')
    return (0, int(c2)) if c2.isdigit() else (1, c2)

def load_tsv(path):
    rows = []
    with open(path) as f:
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) < 4: continue
            chrom, start, end, bases = cols[0], int(cols[1]), int(cols[2]), int(cols[3])
            size = end - start
            if size <= 0: continue
            rows.append((chrom, start, end, bases / size))
    return rows

COMMON_PCT = 5.0    # cohort share at or above which a region is "common"
KARY_COMMON_PCT = 1.0   # the same for 1 Mb karyotype events (headline gate below)

def annotate_freq(events, idx, bin_bp, sex, band=None, common_pct=COMMON_PCT):
    """Tag each event with how often the reference cohort is flagged there.

    Recurrence analysis over 93 dogs found chr19:21.3-21.5Mb flagged as a gain
    in 42 of them and chr5:85.9Mb in 41, while NO bin was flagged in more than
    half. That pattern is the point: a reference artifact would hit nearly every
    dog, since all dogs map to the same reference, whereas hitting a fraction is
    what a real copy-number polymorphism looks like. The events are genuine and
    still not findings -- a region carried by 45% of dogs is common, and
    presenting it as a discovery about one dog is a category error.

    Takes the MAXIMUM frequency across the event's bins, not the peak bin's.
    Conservative on purpose: if any part of an event coincides with a region
    dogs commonly vary at, it is most likely that polymorphism, and the cost of
    wrongly calling something rare (alarming an owner) exceeds the cost of
    wrongly calling it common (a quieter listing).

    band=(lo, hi): the events were defined by the dog's own ratio falling
    outside lo/hi, so the cohort must be counted on that same rule, from the
    panel's stored values. The panel's ng/nl counts are |z| >= 5 flags, and
    where the cohort is widely spread z never gets there: chr8 74-76 Mb (the
    IGH locus) has 26% of 1,283 panel dogs below 0.65 but nl = 0, so every
    carrier was told "cohort_freq 0.0, rare" and the karyotype headlined it.
    """
    for ev in events:
        key = 'all' if ev['chrom'] != 'chrX' else ('F' if sex == 'female' else 'M')
        fr = []
        for b in range(ev['start'], ev['end'], bin_bp):
            st = idx.get((ev['chrom'], b, key))
            if st and st.get('n'):
                c = st.get('ng', 0) if ev['direction'] == 'gain' else st.get('nl', 0)
                fr.append(c / st['n'])
                vals = [v for v in (st.get('vals') or []) if v > 0] if band else []
                if vals:
                    # male non-PAR chrX: panel values sit at ~0.5, the event
                    # ratio was rescaled so hemizygous reads 1.0
                    sc = 2.0 if key == 'M' and st['median'] < 0.75 else 1.0
                    hit = (sum(1 for v in vals if v * sc > band[1]) if ev['direction'] == 'gain'
                           else sum(1 for v in vals if v * sc < band[0]))
                    fr.append(hit / len(vals))
        ev['cohort_freq'] = round(max(fr) * 100, 1) if fr else None
        ev['novelty'] = ('unknown' if ev['cohort_freq'] is None
                         else 'common' if ev['cohort_freq'] >= common_pct else 'rare')
    return events

# --- coverage_1mb.json (karyotype) ---
import statistics as _stats, json as _json
windows_1mb = load_tsv(tsv_1mb)
data = collections.defaultdict(dict)
for chrom, start, end, depth in windows_1mb:
    data[chrom][start // 1000000] = round(depth, 4)
raw = {}
for chrom in sorted(data, key=chrom_key):
    pts = data[chrom]
    raw[chrom] = [pts.get(i, 0) for i in range(max(pts) + 1)]

# Genome-wide median (autosomal) for ratio normalisation
auto_depths = [d for c, arr in raw.items() if c != 'chrX' for d in arr if d > 0]
kiki_median = _stats.median(auto_depths)

# Sex determination: male = one X (depth ~0.5× autosomal), female = two X (~1.0×)
x_depths = [d for d in raw.get('chrX', []) if d > 0]
x_auto_ratio = _stats.median(x_depths) / kiki_median if x_depths else 1.0
predicted_sex = 'male' if x_auto_ratio < 0.75 else 'female'
# For ratio normalisation of chrX: divide by 0.5 for males so hemizygous X → 1.0
chrx_norm = 0.5 if predicted_sex == 'male' else 1.0
print(f"Sex determination: chrX/auto ratio = {x_auto_ratio:.3f} → {predicted_sex} (chrX norm divisor: {chrx_norm})")

# 96-dog panel-of-normals: per-window median and robust SD, so a window can be
# reported as "N SD from 96 dogs" rather than just "looks low".
cov_panel_path = "$COV_PANEL_1MB"
Z_CUT = float("$COV_Z_1MB")
try:
    with open(cov_panel_path) as _f:
        _pd = _json.load(_f)
    panel_idx = {(c, e['start'], k): e[k]
                 for c, es in _pd['panel'].items() for e in es
                 for k in ('all', 'F', 'M') if k in e}
    panel_n = _pd.get('meta', {}).get('n_samples')
    # Which panel produced this report. The panels are no longer tracked in git
    # (they are regenerated build artifacts, and the CNV one is 29MB), so the
    # identifying information lives here instead — enough to tell whether two
    # reports were scored against the same reference.
    import hashlib as _hl
    with open(cov_panel_path, 'rb') as _pf:
        panel_sha = _hl.sha256(_pf.read()).hexdigest()[:12]
except Exception as _e:
    panel_idx, panel_n = {}, None
    print(f"WARNING: no coverage panel at {cov_panel_path} ({_e}) — "
          "windows will carry no significance")

result = {}
for chrom, arr in raw.items():
    # Tooltip depth tracks. These used to be copied from a legacy reference
    # file that lost its 'cosmo'/'panel' keys in a rebuild, which silently
    # zero-padded both series in every report since. The sample's own depth
    # is already in hand, and the panel's expected depth is derived per
    # window from the panel stats in the loop below.
    cosmo_arr = arr
    panel_arr = []   # per window: panel median ratio × sample median depth, or None
    n = len(arr)
    if chrom == 'chrX' and predicted_sex == 'male':
        # PAR1 windows are diploid in males (depth ≈ autosomal); non-PAR windows are hemizygous (depth ≈ 0.5×).
        # Use per-window normalization: above 0.75× autosomal → PAR1 → divide by kiki_median;
        # below 0.75× autosomal → non-PAR → divide by kiki_median × 0.5, so both map to ratio 1.0.
        par_thresh = kiki_median * 0.75
        ratio_arr, scale_arr = [], []
        for d in arr:
            if d == 0:
                ratio_arr.append(0.0); scale_arr.append(1.0)
            elif d >= par_thresh:
                ratio_arr.append(round(d / kiki_median, 4))        # PAR1: diploid norm
                scale_arr.append(1.0)
            else:
                ratio_arr.append(round(d / (kiki_median * 0.5), 4)) # non-PAR: hemizygous norm
                scale_arr.append(2.0)
    else:
        ratio_arr = [round(d / kiki_median, 4) if d > 0 else 0.0 for d in arr]
        scale_arr = [1.0] * len(arr)
    # Robust z against the panel. Computed from the UNADJUSTED ratio
    # (depth / autosomal median), because that is the space the panel medians
    # live in — ratio_arr rescales male chrX so hemizygous reads as 1.0, which
    # would not line up with a male chrX panel median of ~0.5.
    pkey = 'all' if chrom != 'chrX' else ('F' if predicted_sex == 'female' else 'M')
    # Alongside this dog's z, carry how often the REFERENCE COHORT itself varies
    # at each window. A reader looking at a dip or a bump cannot tell whether it
    # matters; "34 of 93 healthy dogs are also low here" answers that directly,
    # and answers it for every window rather than only the flagged ones.
    #
    # Deliberately computed even where this dog's own window is unscoreable:
    # the frequency describes the cohort, not the sample, so "do other dogs vary
    # here?" has an answer either way.
    # The band is the more useful of the two for reading the chart. At 1Mb the
    # flag frequency is 0 almost everywhere (megabase averaging washes out focal
    # CNVs — only 8 of 2,498 windows are flagged in >=5% of the cohort), so on
    # its own it cannot tell a reader whether the bump they are looking at is
    # ordinary. The spread of the reference dogs at that window can: drawn
    # behind the bars, a bar inside the band is normal variation and a bar
    # outside it is not, with no numbers to interpret.
    #
    # Emitted in the SAME units as ratio_arr, hence scale_arr: on a male chrX
    # the ratio is rescaled so hemizygous reads as 1.0, while the panel median
    # sits at ~0.5, and a band in raw panel units would sit at half height and
    # look alarming on every male.
    BAND_SD = 2.0
    z_arr, pct_arr, lo_arr, hi_arr = [], [], [], []
    for i, d in enumerate(arr):
        st = panel_idx.get((chrom, i * 1000000, pkey))
        sc = scale_arr[i] if i < len(scale_arr) else 1.0
        # Expected depth of a typical panel dog here, expressed at this
        # sample's sequencing depth so Sample and Panel are comparable.
        panel_arr.append(round(st['median'] * kiki_median, 2) if st else None)
        # THE question a reader has: of the reference dogs, how many show this
        # much coverage here, or more? Counted from the panel's actual values at
        # this window, in the direction this dog deviates. A threshold-crossing
        # frequency cannot answer it — that asks how many dogs cross a fixed
        # line, not how many are as extreme as this one — and median/spread
        # cannot either, because the answer lives in the tail.
        vals = st.get('vals') if st else None
        if vals and d > 0:
            obs = d / kiki_median
            if obs >= st['median']:
                cnt = sum(1 for v in vals if v >= obs)
            else:
                cnt = sum(1 for v in vals if v <= obs)
            pct_arr.append(round(100 * cnt / len(vals), 1))
        else:
            pct_arr.append(None)
        if st and 0.004 <= st['mad_sd'] <= 0.30:
            lo_arr.append(round(max(0.0, st['median'] - BAND_SD * st['mad_sd']) * sc, 4))
            hi_arr.append(round((st['median'] + BAND_SD * st['mad_sd']) * sc, 4))
        else:
            lo_arr.append(None)
            hi_arr.append(None)
        if not st or d <= 0 or not (0.004 <= st['mad_sd'] <= 0.30):
            z_arr.append(None)
            continue
        z_arr.append(round(((d / kiki_median) - st['median']) / st['mad_sd'], 2))
    result[chrom] = {
        'cosmo': [round(v, 2) for v in cosmo_arr],
        'panel': panel_arr,
        'ratio': ratio_arr,
        'z': z_arr,
        'pct_dogs': pct_arr,
        'band_lo': lo_arr,
        'band_hi': hi_arr,
        'band_sd': BAND_SD,
    }

# Merge runs of adjacent flagged windows into events. "3 regions of unusual
# coverage" is a statement a dog owner can act on; "7 flagged windows" is not.
# Regions are the runs of windows the CHART draws in red or orange — i.e. the
# ones a reader can actually see — not runs defined by a z statistic.
#
# z was the wrong instrument here. It assumes the reference dogs are roughly
# normally distributed at a window, and at the scale of a real deletion they are
# not: at chr8's end the 93 panel dogs span 0.43-1.47, so a dog near the bottom
# scores z -1.1 and is "not flagged" while being in the lowest few percent of
# the population. That produced a chart shouting DELETION in red at windows the
# table said nothing about, and a tooltip quoting 2-4% beside a table row
# claiming "not seen".
#
# The honest statistic is the empirical one, and it is exactly a minor allele
# frequency: of the reference dogs, what share carry this much loss or gain
# here. No distributional assumption, and it means the same thing whether the
# deletion is 1Mb or 40.
DEL_T, DUP_T = 0.65, 1.35
events = []
for chrom in sorted(result):
    ratios = result[chrom].get('ratio') or []
    pcts   = result[chrom].get('pct_dogs') or []
    run = None
    for i, r in enumerate(list(ratios) + [None]):
        # ratio 0 means no coverage measured, not a deletion
        d = None
        if r is not None and r > 0:
            if r < DEL_T: d = 'loss'
            elif r > DUP_T: d = 'gain'
        if d and run is None:
            run = [i, i, d]
        elif d and run and run[2] == d:
            run[1] = i
        elif run is not None:
            lo, hi, direction = run
            seg = [pcts[j] for j in range(lo, hi + 1) if j < len(pcts) and pcts[j] is not None]
            events.append({'chrom': chrom, 'start': lo * 1000000,
                           'end': (hi + 1) * 1000000,
                           'windows': hi - lo + 1,
                           'direction': direction,
                           # range across the region, because that is what a
                           # reader sees when they hover along it
                           'pct_min': min(seg) if seg else None,
                           'pct_max': max(seg) if seg else None,
                           'pct_dogs': min(seg) if seg else None})
            run = [i, i, d] if d else None
events.sort(key=lambda e: (e['pct_dogs'] if e['pct_dogs'] is not None else 999, -e['windows']))

# Whole-chromosome events are aneuploidy, not copy-number variation, and must
# not be reported as "a gain on chrX". DOGS-Gen-111 is the case that forced
# this: 124 of her 125 chrX windows were elevated (X:autosome 1.461, i.e. three
# copies), which the event merger split into two large gains purely because one
# unscoreable window interrupted the run. Her breed-matched, same-batch control
# DOGS-Gen-110 measured 1.001, so the signal is hers and not the assay's.
#
# Detect per chromosome rather than by widening the merge gap: a chromosome
# qualifies when most of its SCOREABLE windows are flagged the same way. Using a
# fraction rather than a count makes it work on chr38 as well as chr1.
ANEUPLOIDY_FRAC = 0.80
aneuploidy = []
aneuploid_chroms = set()
for chrom in sorted(result):
    zs = result[chrom].get('z') or []
    scoreable = [i for i, z in enumerate(zs) if z is not None]
    if len(scoreable) < 10:
        continue                      # too little to judge a whole chromosome
    up   = [i for i in scoreable if zs[i] >=  Z_CUT]
    down = [i for i in scoreable if zs[i] <= -Z_CUT]
    hit, direction = (up, 'gain') if len(up) >= len(down) else (down, 'loss')
    frac = len(hit) / len(scoreable)
    if frac < ANEUPLOIDY_FRAC:
        continue
    # Copy number straight from the unadjusted ratio: 2 copies is the diploid
    # baseline, so a male's single X (~0.5) and a trisomy (~1.5) both fall out
    # of the same arithmetic without special-casing.
    rr = [raw[chrom][i] / kiki_median for i in scoreable if raw[chrom][i] > 0]
    med_ratio = _stats.median(rr) if rr else 0.0
    copies = round(med_ratio * 2)
    expected = 1 if (chrom == 'chrX' and predicted_sex == 'male') else 2
    if copies == expected:
        continue                      # flagged but not a copy-number change
    aneuploidy.append({
        'chrom': chrom, 'direction': direction,
        'call': {0: 'nullisomy', 1: 'monosomy',
                 3: 'trisomy', 4: 'tetrasomy'}.get(copies, f'{copies}-copy'),
        'copies_est': copies, 'expected_copies': expected,
        'median_ratio': round(med_ratio, 3),
        'fraction_flagged': round(frac, 3),
        'windows_flagged': len(hit), 'windows_scoreable': len(scoreable),
        'peak_z': max((zs[i] for i in hit), key=abs)})
    aneuploid_chroms.add(chrom)

# An aneuploid chromosome is fully described by its aneuploidy entry, so its
# windows must not ALSO appear in the event list — otherwise a trisomy reads as
# two large gains, which is both wrong in kind and needlessly alarming.
if aneuploid_chroms:
    events = [e for e in events if e['chrom'] not in aneuploid_chroms]
for a in aneuploidy:
    print(f"ANEUPLOIDY: {a['chrom']} {a['call']} — {a['copies_est']} copies "
          f"(expected {a['expected_copies']}), median ratio {a['median_ratio']}, "
          f"{a['windows_flagged']}/{a['windows_scoreable']} windows flagged")

annotate_freq(events, panel_idx, 1000000, predicted_sex, band=(DEL_T, DUP_T),
              common_pct=KARY_COMMON_PCT)

# Headline gate. The report paints, tables and headlines every event whose
# novelty is not 'common', so 'common' here means "not a finding", with the
# reason recorded beside it. Two kinds of region are not findings:
#  - shared by >= 1% of the panel on the same ratio band. At 5% the cohort
#    still headlined 336 of 1,878 published kits with a "large deletion";
#    a finding should be something about 1 in 100 dogs or fewer carry.
#  - touching either end of the chromosome. Terminal 1 Mb windows track the
#    library and platform more than the dog: chr16:60 Mb was a loss headline
#    in 73 of 664 batch-2 kits against 3 of 1,110 batch-1 kits.
# Together these leave 24 deletion headlines across the published cohort.
for ev in events:
    n_win = len(result[ev['chrom']].get('ratio') or [])
    if ev['start'] == 0 or ev['end'] >= n_win * 1000000:
        ev['novelty'], ev['novelty_reason'] = 'common', 'chromosome-end'
    elif ev['novelty'] == 'common':
        ev['novelty_reason'] = 'cohort'

# Per-dog confidence. A dog with 242 events should not produce 242 findings —
# it should say the coverage is not clean enough to call structural variation.
#
# Thresholds read off the 93-dog cohort, which separates cleanly: 93 dogs at
# 0-9 events, three at 55-270. A six-fold gap, so 20 is comfortably inside it.
# Depth is NOT the criterion — the lowest-coverage dog in the cohort (1.00x)
# produced 9 events, while a 2.40x dog produced 89 of which 85 were gains. That
# asymmetry is the second signal: real copy-number variation is not
# one-directional, so a gain-dominated profile is a mapping artifact even when
# the count alone would pass.
_gains = sum(1 for e in events if e['direction'] == 'gain')
_losses = len(events) - _gains
_reasons = []
# The old thresholds were calibrated against z-defined events and do not carry
# over. In particular the gain-dominated rule now misfires on clean samples:
# with regions defined by the ratio bands, gains above 1.35 are common at
# chromosome ends while losses below 0.65 are rare, so gain-dominance is the
# NORMAL pattern — Kiki2, platform-matched and clean, comes out 11 gains to 1
# loss. That rule is dropped rather than retuned; it was an artifact signature
# for a statistic no longer in use.
#
# What remains is a volume check. A clean dog sits around a dozen regions
# (Kiki2 12, Luna Genotek 13), so this only catches samples an order of
# magnitude worse. PROVISIONAL: wants recalibrating across the 96-dog cohort
# on this new basis before it is trusted as a QC gate.
if len(events) > 40:
    _reasons.append(f'{len(events)} flagged regions (a clean sample has roughly a dozen)')
cov_confidence = 'low' if _reasons else 'ok'
# Carry the verdict onto each aneuploidy entry. "Your dog has three copies of
# the X chromosome" is a strong claim to render, and whoever renders it should
# not have to remember to cross-check a sibling field before doing so.
for a in aneuploidy:
    a['confidence'] = cov_confidence
if _reasons:
    print(f"coverage confidence LOW: {'; '.join(_reasons)}")
print(f"coverage events at |z| >= {Z_CUT}: {len(events)} "
      f"({_gains} gain / {_losses} loss), confidence={cov_confidence}")

result['_meta'] = {'predicted_sex': predicted_sex,
                   'panel_sha': panel_sha,
                   'chrx_auto_ratio': round(x_auto_ratio, 3),
                   'panel_n': panel_n, 'z_threshold': Z_CUT,
                   'coverage_confidence': cov_confidence,
                   'confidence_reasons': _reasons,
                   'n_gain': _gains, 'n_loss': _losses,
                   'n_rare': sum(1 for e in events if e.get('novelty') == 'rare'),
                   'common_pct': KARY_COMMON_PCT,
                   'freq_rule': 'ratio-band',
                   'events': events,
                   'aneuploidy': aneuploidy}
with open(f'{pub}/coverage_1mb.json', 'w') as f:
    json.dump(result, f)
print(f"coverage_1mb.json: {len(result)-1} chromosomes, median depth {kiki_median:.2f}×, sex={predicted_sex}")

# --- qc_result.json (derived from 1Mb windows) ---
depths = [w[3] for w in windows_1mb]
mean_d   = statistics.mean(depths)
median_d = statistics.median(depths)
std_d    = statistics.stdev(depths)
pct = {t: round(sum(1 for d in depths if d >= t)/len(depths)*100, 1) for t in [10,15,20,30]}
# Thresholds for what this product actually does, not for base-resolution
# variant calling. 20x/15x are the bar when you are genotyping individual
# positions from the reads; nothing here does that. Genotypes come from
# GLIMPSE2 imputation against Dog10K, which is designed for low-pass input,
# and copy number is read at 1Mb, where a 7x sample puts ~70,000 reads in
# every window — a coefficient of variation under half a percent, against the
# 50% shift a real deletion produces. Calling that "FAIL" told the report, and
# the assistant reading it, that a perfectly good sample was inadequate.
# GLIMPSE2 is designed for exactly this input: published imputation accuracy
# holds well down to ~1x, so anything at or above that is a normal sample for
# this product and gets no flag at all. Below 1x accuracy starts to degrade
# (WARN); below 0.2x there is essentially no library and nothing downstream
# can be trusted (FAIL).
qc_status = 'PASS' if mean_d >= 1 else ('WARN' if mean_d >= 0.2 else 'FAIL')

chrom_data = collections.defaultdict(list)
for chrom, *_, d in windows_1mb: chrom_data[chrom].append(d)
chroms_out = []
for chrom in sorted(chrom_data, key=chrom_key):
    ds = chrom_data[chrom]
    chroms_out.append({'chrom': chrom, 'mean_depth': round(statistics.mean(ds),1),
        'median_depth': round(statistics.median(ds),1),
        'p10_depth': round(sorted(ds)[len(ds)//10],1),
        'n_bins': len(ds), 'low_bins': sum(1 for d in ds if d < 15)})
# --- read stats from fastp.json + samtools flagstat ---
read_stats = {}
fastp_path = "$OUT/fastp.json"
if os.path.exists(fastp_path):
    with open(fastp_path) as _f:
        fp = json.load(_f)
    bf = fp['summary']['before_filtering']
    af = fp['summary']['after_filtering']
    read_stats['total_reads_raw']              = bf['total_reads']
    read_stats['total_reads_after_qc']         = af['total_reads']
    read_stats['total_bases_raw_gb']           = round(bf['total_bases'] / 1e9, 2)
    read_stats['pct_q30_raw']                  = round(bf['q30_rate'] * 100, 1)
    read_stats['read_length_bp']               = bf.get('read1_mean_length', bf.get('read_mean_length'))
    read_stats['read_length_after_trimming_bp']= af.get('read1_mean_length', af.get('read_mean_length'))
    hist = fp.get('insert_size', {}).get('histogram', [])
    if hist:
        h = hist[1:]  # skip index 0 (undetermined)
        tot = sum(h)
        if tot > 0:
            read_stats['fragment_size_mean_bp'] = round(sum(i * c for i, c in enumerate(h, 1)) / tot)

flagstat = subprocess.run(
    ['samtools', 'flagstat', "$OUT/markdup.bam"],
    capture_output=True, text=True).stdout
for line in flagstat.splitlines():
    if 'primary mapped' in line and 'primary duplicate' not in line:
        m = re.match(r'(\d+)', line)
        if m: read_stats['reads_mapped'] = int(m.group(1))
    if 'primary duplicates' in line:
        m = re.match(r'(\d+)', line)
        if m and read_stats.get('total_reads_after_qc'):
            read_stats['duplication_rate_pct'] = round(
                int(m.group(1)) / read_stats['total_reads_after_qc'] * 100, 1)

# Reads per 1Mb window, and the Poisson precision that follows from it. This is
# the number that decides whether megabase copy number is trustworthy.
_rl = read_stats.get('read_length_bp') or 100
_reads_per_mb = (mean_d * 1_000_000) / _rl
_mb_cv_pct = round(100 / (_reads_per_mb ** 0.5), 2) if _reads_per_mb > 0 else None

qc = {'genome_mean_depth': round(mean_d,1), 'genome_median_depth': round(median_d,1),
    'genome_std_depth': round(std_d,1), 'uniformity_cv': round(std_d/mean_d,3),
    'pct_bins_gt10x': pct[10], 'pct_bins_gt15x': pct[15],
    'pct_bins_gt20x': pct[20], 'pct_bins_gt30x': pct[30],
    'n_low_bins': sum(1 for d in depths if d < 15), 'n_total_bins': len(depths),
    'chromosomes': chroms_out, 'qc_status': qc_status,
    'warning': None if mean_d >= 1 else
               f"Mean depth {mean_d:.1f}x is below 1x; genotype imputation accuracy degrades below this point."
               if mean_d >= 0.2 else
               f"Mean depth {mean_d:.1f}x — essentially no usable coverage; results cannot be trusted.",
    'assessment': (f"Mean genome coverage {mean_d:.1f}x across {len(depths)} 1Mb bins. "
                   f"At 1Mb resolution that is ~{_reads_per_mb:,.0f} reads per window "
                   f"(±{_mb_cv_pct}% counting precision), which is ample for copy-number "
                   f"analysis; a deletion shifts a window by ~50%."),
    'reads_per_mb_window': round(_reads_per_mb),
    'mb_precision_pct': _mb_cv_pct,
    'depth_note': ('Low-pass whole-genome sequencing. Genotypes are imputed against the '
                   'Dog10K panel rather than called from reads, so per-base depth '
                   'thresholds used for variant calling (20x, 30x) do not apply.'),
    'method': 'samtools bedcov over 1Mb bins',
    **read_stats}
with open(f'{pub}/qc_result.json', 'w') as f:
    json.dump(qc, f, indent=2)
print(f"qc_result.json: {qc_status}, mean={mean_d:.1f}x, cnv_window={cnv_win}bp")

# --- cnv_homdel.json (adaptive-window data → structured for CnvTable) ---
windows_cnv = load_tsv(tsv_cnv)
mean_d2 = statistics.mean(d for _,_,_,d in windows_cnv)
hom_del_thresh = mean_d2 * 0.15

# Load gene annotations — read from cosmo reference dir (always present),
# not from the sample pub dir which may not have it yet at Stage 6.
import json as _json, glob as _glob, os as _os
_gene_paths = [f'$REF_JSON/cnv_genes.json', f'{pub}/cnv_genes.json']
gene_map = {}
for _gp in _gene_paths:
    try:
        with open(_gp) as _f: gene_map = _json.load(_f); break
    except Exception: pass
try:
    with open(f'{pub}/coverage_1mb.json') as _f: cov_1mb = _json.load(_f)
except Exception: cov_1mb = {}

# Load reference panel coverage (pooled alignment of reference dogs)
ref_panel_path = "$D/reference_panel/coverage_1mb.json"
ref_panel = {}
try:
    with open(ref_panel_path) as _f:
        ref_panel = _json.load(_f)
    n_ref_dogs = ref_panel.get('_meta', {}).get('n_dogs', '?')
    print(f"Panel-of-normals: loaded {ref_panel_path} ({n_ref_dogs} reference dogs)")
except Exception as e:
    print(f"WARNING: could not load reference panel from {ref_panel_path}: {e}")
    print("ref_depth_pct will be None for all regions")

# ── CNV-scale panel of normals ──────────────────────────────────────────────
# The legacy reference above is 6 dogs pooled at 1Mb, used to judge regions as
# small as 50kb — 20x coarser than the calls it was vetting. This panel is 92
# dogs on a fixed 50kb grid with a per-bin median and robust SD, so a 50kb call
# is finally compared against many dogs at its own scale.
#
# Stage 5 sizes this dog's windows as 50000/mean_depth, so they never line up
# with the panel's grid. Re-bin by overlap, identically to build_panels.py —
# valid only downward, which is why a native window wider than the bin is
# refused rather than stretched.
cnv_panel_path = "$COV_PANEL_CNV"
Z_CUT_CNV = float("$COV_Z_CNV")
cnv_panel_idx, cnv_panel_n, cnv_bin = {}, None, None
try:
    with open(cnv_panel_path) as _f:
        _cp = _json.load(_f)
    cnv_bin = _cp['meta']['window_bp']
    cnv_panel_n = _cp['meta'].get('n_samples')
    cnv_panel_idx = {(c, e['start'], k): e[k]
                     for c, es in _cp['panel'].items() for e in es
                     for k in ('all', 'F', 'M') if k in e}
    print(f"CNV panel: {cnv_panel_n} dogs at {cnv_bin}bp, {len(cnv_panel_idx)} bins")
except Exception as _e:
    print(f"WARNING: no CNV panel at {cnv_panel_path} ({_e}) — "
          "ref_depth_pct falls back to the legacy 1Mb reference, no CNV z-scores")

def rebin_cnv(rows, bin_bp):
    acc, span = {}, {}
    for c, s, e, dpb in rows:
        for b in range(s // bin_bp, (e - 1) // bin_bp + 1):
            lo, hi = max(s, b * bin_bp), min(e, (b + 1) * bin_bp)
            if hi > lo:
                k = (c, b * bin_bp)
                acc[k] = acc.get(k, 0.0) + dpb * (hi - lo)
                span[k] = span.get(k, 0.0) + (hi - lo)
    # divide by length ACTUALLY covered, not bin_bp: a chromosome's final bin is
    # partial, and using the full width would make every chromosome end look
    # depleted — the bug that once flagged 39 windows in 96 of 96 dogs.
    return {k: v / span[k] for k, v in acc.items() if span[k] > 0}

cnv_z, cnv_events = {}, []
if cnv_panel_idx:
    _widest = max(e - s for _, s, e, _ in windows_cnv)
    if _widest > cnv_bin:
        print(f"WARNING: native CNV window {_widest}bp exceeds panel bin {cnv_bin}bp — "
              "skipping CNV z-scores (re-binning upward would invent resolution)")
    else:
        _binned = rebin_cnv(windows_cnv, cnv_bin)
        _auto = [v for (c, _), v in _binned.items() if c != 'chrX' and v > 0]
        _base = statistics.median(_auto) if _auto else 0.0
        if _base <= 0:
            print("WARNING: zero autosomal CNV coverage — skipping CNV z-scores")
        else:
            for (c, s), v in _binned.items():
                key = 'all' if c != 'chrX' else ('F' if predicted_sex == 'female' else 'M')
                st = cnv_panel_idx.get((c, s, key))
                if not st or v <= 0 or not (0.004 <= st['mad_sd'] <= 0.30):
                    continue
                cnv_z[(c, s)] = ((v / _base) - st['median']) / st['mad_sd']
            # Merge contiguous flagged bins into events. Unlike the homozygous
            # deletion path below, this sees GAINS too — the old detector could
            # only ever find losses, because its only test was norm < 0.15.
            for c, s in sorted(cnv_z):
                z = cnv_z[(c, s)]
                if abs(z) < Z_CUT_CNV:
                    continue
                if cnv_events and cnv_events[-1]['chrom'] == c and s == cnv_events[-1]['end']:
                    ev = cnv_events[-1]
                    ev['end'] = s + cnv_bin
                    ev['bins'] += 1
                    if abs(z) > abs(ev['peak_z']):
                        ev['peak_z'] = z
                else:
                    cnv_events.append({'chrom': c, 'start': s, 'end': s + cnv_bin,
                                       'bins': 1, 'peak_z': z})
            for ev in cnv_events:
                ev['peak_z'] = round(ev['peak_z'], 2)
                ev['direction'] = 'gain' if ev['peak_z'] > 0 else 'loss'
                ev['size_kb'] = round((ev['end'] - ev['start']) / 1000, 1)
            # A trisomic chromosome is elevated in every bin, so this detector
            # sees it as dozens of independent gains — 37 of them on a synthetic
            # trisomy X. The 1Mb path already suppresses those; without the same
            # filter here the aneuploidy gets reported twice, the second time in
            # entirely the wrong vocabulary.
            _sup = [e for e in cnv_events if e['chrom'] in aneuploid_chroms]
            if _sup:
                cnv_events = [e for e in cnv_events if e['chrom'] not in aneuploid_chroms]
                print(f"CNV: suppressed {len(_sup)} event(s) on aneuploid "
                      f"{', '.join(sorted(aneuploid_chroms))} — reported as aneuploidy instead")
            cnv_events.sort(key=lambda e: -abs(e['peak_z']))
            annotate_freq(cnv_events, cnv_panel_idx, cnv_bin, predicted_sex)
            _cg = sum(1 for e in cnv_events if e['direction'] == 'gain')
            _cr = sum(1 for e in cnv_events if e.get('novelty') == 'rare')
            print(f"CNV events at |z| >= {Z_CUT_CNV}: {len(cnv_events)} "
                  f"({_cg} gain / {len(cnv_events)-_cg} loss), {_cr} rare "
                  f"(<{COMMON_PCT}% of cohort), over {len(cnv_z)} scoreable bins")

# All genes across all chroms
all_genes = [g for gs in gene_map.values() for g in gs]

# Deletions are called on the PANEL's own 50kb grid, not on this dog's adaptive
# window. Stage 5 sizes that window as max(15000, 50000/depth), so a 7x dog is
# called at 15kb — but the reference it is judged against is binned at 50kb, and
# a 15kb call checked against a bin averaging 3.3x more sequence is checked
# against diluted evidence. The 15kb floor was never statistically motivated
# either: at 7x a 15kb window holds ~1,050 reads, putting the <15% threshold 28
# standard deviations below the mean, so resolution was never the limit.
#
# Calling at the panel's resolution means every call can be answered with the
# question that actually matters — how many reference dogs are this low here —
# instead of the one we were guessing at, which was whether low coverage in the
# panel meant bad mappability or a deletion other dogs also carry. Those two are
# indistinguishable in a median, and we were labelling both "mappability
# artefact".
raw_dels = []
if cnv_panel_idx and cnv_bin and windows_cnv:
    _widest_d = max(e - s for _, s, e, _ in windows_cnv)
    if _widest_d <= cnv_bin:
        _b = rebin_cnv(windows_cnv, cnv_bin)
        _auto_d = [v for (c, _), v in _b.items() if c != 'chrX' and v > 0]
        _base_d = statistics.median(_auto_d) if _auto_d else 0.0
        if _base_d > 0:
            for (c, st_bp), v in sorted(_b.items()):
                ratio_d = v / _base_d
                if ratio_d >= 0.15:
                    continue
                key = 'all' if c != 'chrX' else ('F' if predicted_sex == 'female' else 'M')
                pstat = cnv_panel_idx.get((c, st_bp, key))
                vals = pstat.get('vals') if pstat else None
                pct = (round(100 * sum(1 for x in vals if x <= ratio_d) / len(vals), 1)
                       if vals else None)
                raw_dels.append({'chrom': c, 'start': st_bp, 'end': st_bp + cnv_bin,
                                 'depth': round(v, 2), 'norm': round(ratio_d, 3),
                                 'window_bp': cnv_bin, 'pct_dogs': pct})
    else:
        print(f"WARNING: native CNV window {_widest_d}bp exceeds panel bin {cnv_bin}bp — "
              "no deletion calls")
else:
    print("WARNING: no CNV panel — no deletion calls")

# Merge adjacent windows (gap ≤ 1 window) into contiguous regions
raw_dels.sort(key=lambda w: (w['chrom'], w['start']))
merged = []
for w in raw_dels:
    if merged and merged[-1]['chrom'] == w['chrom'] and w['start'] <= merged[-1]['end'] + w['window_bp']:
        r = merged[-1]; r['end'] = max(r['end'], w['end'])
        r['norms'].append(w['norm']); r['pcts'].append(w['pct_dogs'])
    else:
        merged.append({'chrom': w['chrom'], 'start': w['start'], 'end': w['end'],
                       'norms': [w['norm']], 'pcts': [w['pct_dogs']]})

regions = []; disrupted_all = {}; _nongenic = 0
for r in merged:
    size_bp = r['end'] - r['start']
    avg_norm = sum(r['norms']) / len(r['norms'])
    # How many reference dogs are at least this low here. Same statistic as the
    # karyotype, and it replaces both ref_depth_pct and the artefact verdict.
    #
    # That verdict could not be supported: it called a region a mappability
    # artefact whenever the reference dogs were also low, which is equally what
    # a deletion many dogs carry looks like. On Luna Genotek seven of eight so
    # labelled had a tight panel spread (consistent with mappability) but
    # chr27:20.400Mb had a robust SD of 0.281 against a median of 0.356 — the
    # dogs disagree with each other there, which is a polymorphism, not a
    # mapping failure. Reporting the frequency states what we observe and
    # asserts no mechanism: a uniformly unmappable region comes out near 100%
    # and is self-evidently uninteresting.
    seg_p = [x for x in r['pcts'] if x is not None]
    pct_dogs = max(seg_p) if seg_p else None
    pct_min  = min(seg_p) if seg_p else None
    # Average coverage the reference dogs have here, as a percent of normal.
    # Distinct from the frequency and worth showing beside it: the frequency
    # says how many dogs are as low as this one, while this says what the
    # region looks like in a typical dog. A region where the panel sits at 30%
    # is hard to map for everyone, and a rare call there deserves more scepticism
    # than the same call where the panel sits at 100%.
    _k = 'all' if r['chrom'] != 'chrX' else ('F' if predicted_sex == 'female' else 'M')
    _meds = [cnv_panel_idx[(r['chrom'], b, _k)]['median']
             for b in range(r['start'], r['end'], cnv_bin)
             if (r['chrom'], b, _k) in cnv_panel_idx]
    ref_depth_pct = round(statistics.median(_meds) * 100) if _meds else None
    # Disrupted genes
    chrom_num = r['chrom'].replace('chr','')
    disrupted = []; disrupted_details = []
    for g in gene_map.get(chrom_num, []):
        if g['end'] < r['start'] or g['start'] > r['end']: continue
        ov = 'full' if g['start'] >= r['start'] and g['end'] <= r['end'] else 'partial'
        exon_ov = 'exonic' if any(es < r['end'] and ee > r['start']
                                  for es, ee in g.get('exons', [])) else 'intronic'
        detail = {'gene': g['name'], 'biotype': g['biotype'],
                  'chrom': r['chrom'], 'start': g['start'], 'end': g['end'],
                  'overlap': ov, 'exon_overlap': exon_ov}
        disrupted.append(g['name'])
        disrupted_details.append(detail)
        if g['name'] not in disrupted_all:
            disrupted_all[g['name']] = detail
    # Report only CNVs that disrupt a gene. The size bar let through losses in
    # gene deserts — Luna Genotek's sole reported CNV was 120kb at the tip of
    # chr8 hitting nothing at all. True, and not actionable: an owner cannot do
    # anything with it and a clinician would not either. What makes a copy
    # number change worth a customer's attention is the gene it removes.
    if not disrupted:
        _nongenic += 1
        continue
    size_str = (f"{size_bp/1e6:.2f}Mb" if size_bp >= 1_000_000
                else f"{size_bp//1000}kb" if size_bp >= 1000 else f"{size_bp}bp")
    regions.append({'chrom': r['chrom'], 'start': r['start'], 'end': r['end'], 'size': size_str,
                    'sample_pct_mean': round(avg_norm*100),
                    'pct_dogs': pct_dogs, 'pct_min': pct_min,
                    'ref_depth_pct': ref_depth_pct,
                    'disrupted_genes': disrupted, 'disrupted_gene_details': disrupted_details,
                    'n_named_genes': sum(1 for _g in disrupted
                                         if not re.match(r'^ENSCAFG\d+$', _g)),
                    })

# No artefact split any more: rarity is reported, not a mechanism we cannot
# observe. A region every reference dog is also missing comes out near 100% and
# speaks for itself.
real_regions = regions
artefact_regions = []
# Only include disrupted genes from real (non-artefact) regions
real_gene_names = {g for r in real_regions for g in r['disrupted_genes']}
real_disrupted = {k: v for k, v in disrupted_all.items() if k in real_gene_names}

win_kb = round(cnv_win/1000, 1)
ref_meta = ref_panel.get('_meta', {})
n_ref_dogs = ref_meta.get('n_dogs', '?')
# Say which reference actually produced ref_depth_pct, rather than naming one
# unconditionally — the fallback is silent otherwise.
_ref_src = (f'{cnv_panel_n}-dog panel at {round((cnv_bin or 0)/1000)}kb'
            if cnv_panel_idx else f'legacy {n_ref_dogs}-dog pooled reference at 1Mb')
cnv_out = {
    'regions': real_regions, 'disrupted_genes': list(real_disrupted.values()),
    'artefact_regions': artefact_regions,
    'events': cnv_events,
    'summary': {
        'total_regions': len(real_regions), 'unique_genes': len(real_disrupted),
        'n_nongenic_skipped': _nongenic,
        'n_events': len(cnv_events),
        'n_event_gain': sum(1 for e in cnv_events if e['direction'] == 'gain'),
        'n_event_loss': sum(1 for e in cnv_events if e['direction'] == 'loss'),
        'n_event_rare': sum(1 for e in cnv_events if e.get('novelty') == 'rare'),
        'common_pct': COMMON_PCT,
        'event_z_threshold': Z_CUT_CNV,
        'panel_n': cnv_panel_n, 'panel_bin_bp': cnv_bin,
        'method': (f'Deletions called on the reference panel grid ({round((cnv_bin or 0)/1000)}kb), '
                   f'depth normalised to genome-wide mean, ratio<0.15 for homozygous loss. '
                   f'Each region reports the share of the {cnv_panel_n}-dog panel that is at '
                   f'least as low there. Only regions disrupting a gene are listed.'),
        'event_note': (f'{len(cnv_events)} region(s) at |z| >= {Z_CUT_CNV} against the '
                       f'{cnv_panel_n}-dog panel, of which '
                       f'{sum(1 for e in cnv_events if e.get("novelty") == "rare")} are rare '
                       f'(flagged in <{COMMON_PCT}% of the reference cohort). Unlike the '
                       f'deletion list, this detects gains as well as losses. Regions common '
                       f'in the cohort are copy-number polymorphisms that many healthy dogs '
                       f'carry, not findings specific to this dog.' if cnv_panel_idx else
                       'No CNV panel available; gains were not screened for.'),
        'min_detectable_kb': round(win_kb*2), 'calling_resolution_kb': win_kb,
        'panel_note': (f'{len(real_regions)} gene-disrupting deletion region(s). Frequencies are '
                       f'the share of {cnv_panel_n} reference dogs at least as low at that point; '
                       f'a region most dogs also lack is common variation or unmappable sequence, '
                       f'not a finding about this dog.'),
    }
}
with open(f'{pub}/cnv_homdel.json', 'w') as f:
    json.dump(cnv_out, f, indent=2)
print(f"cnv_homdel.json: {len(regions)} regions, {len(disrupted_all)} disrupted genes")
PYEOF

# ── 6c2: Sex chromosomes ────────────────────────────────────
# predicted_sex above is X dosage alone, which calls an XXY male female
# (DOGS-Gen-15, 2026-11-14). The shared X/Y region (PAR, chrX 0-6.6 Mb) counts
# X + Y copies, so it can add a Y the X dosage cannot see; stage 9d settles it
# with Y reads when the reference has chrY. Normalisation keeps the X-dosage call
# (_meta.x_dosage_sex): an XXY dog's two X are compared with females.
"$DATA_PYTHON" "$D/analysis/sex_karyotype/sex_karyotype.py" "$PUB" \
  || log "  WARNING: sex karyotype failed — predicted_sex left as the X-dosage call"

# ── 6d: Mitochondrial lineage ───────────────────────────────
# Variants are called from a chrM-ONLY remap of the raw FASTQs, never from the
# whole-genome BAM's chrM slice: canFam4 carries 321 NUMTs covering the entire
# mito sequence, so ~98% of chrM reads in the whole-genome BAM are MAPQ<20 and
# a MAPQ-filtered caller is nearly blind there. Against a chrM-only index the
# same reads map at MAPQ 60. NUMT reads contaminate the remap instead, but mito
# depth (66-543x measured) dwarfs nuclear depth (1-7x), so they are a few
# percent of the pile — invisible to haploid consensus calling.
log "=== Stage 6d: Mitochondrial lineage (chrM remap) ==="
MITO_DIR=$OUT/mito
mkdir -p "$MITO_DIR"
$MM samtools faidx "$FASTA" chrM > "$MITO_DIR/chrM.fa"
$MM samtools faidx "$MITO_DIR/chrM.fa"
$MM bwa-mem2 index "$MITO_DIR/chrM.fa" >/dev/null 2>&1
MITO_R1=$(ls "$FASTQ_DIR"/*_R1_*.fastq.gz 2>/dev/null | sort -V)
MITO_R2=$(ls "$FASTQ_DIR"/*_R2_*.fastq.gz 2>/dev/null | sort -V)
[[ -n "$MITO_R1" && -n "$MITO_R2" ]] || die "Stage 6d: no _R1_/_R2_ FASTQs in $FASTQ_DIR"
# gunzip -c, not zcat: macOS zcat appends ".Z" to filenames and dies, which
# silently fed bwa an empty stream on Mac runs (0 reads, bogus haplogroup).
$MM bwa-mem2 mem -t "$NPROC" "$MITO_DIR/chrM.fa" <(gunzip -c $MITO_R1) <(gunzip -c $MITO_R2) 2>"$MITO_DIR/bwa.log" \
  | $MM samtools view -b -F 4 -q 20 - \
  | $MM samtools sort -o "$MITO_DIR/chrM.bam" -
$MM samtools index "$MITO_DIR/chrM.bam"
$MM bcftools mpileup -f "$MITO_DIR/chrM.fa" -d 4000 -q 20 -Q 20 -a AD,DP "$MITO_DIR/chrM.bam" 2>/dev/null \
  | $MM bcftools call -mv --ploidy 1 -Oz -o "$MITO_DIR/chrM.vcf.gz" 2>/dev/null
$MM bcftools query -f '%POS\t%REF\t%ALT\t%QUAL\t[%AD]\n' "$MITO_DIR/chrM.vcf.gz" > "$MITO_DIR/snps.tsv"
MITO_DEPTH=$($MM samtools depth -a "$MITO_DIR/chrM.bam" | awk '{s+=$3; n++} END {printf "%.0f", (n?s/n:0)}')
log "  chrM mean depth ${MITO_DEPTH}x, $(wc -l < "$MITO_DIR/snps.tsv") raw variant rows"

MITO_DEPTH="$MITO_DEPTH" MITO_DIR="$MITO_DIR" PUB_DIR="$PUB" REFJ="$REF_JSON" SAMPLE="$DOG_NAME" \
"$DATA_PYTHON" - <<'PYEOF'
import gzip, json, os

# Assignment is SNP-set based (symmetric difference vs each labeled reference's
# substitutions relative to canFam4 chrM). Whole-sequence distance is broken
# here: a low-pass consensus inherits the reference everywhere reads don't
# disagree, so sequence distance is dominated by shared VNTR/reference noise.
refs = json.load(gzip.open(os.environ['REFJ'] + '/mito_haplogroups.json.gz', 'rt'))
mito_dir, pub = os.environ['MITO_DIR'], os.environ['PUB_DIR']
depth = int(os.environ['MITO_DEPTH'] or 0)

dog, het = set(), 0
for line in open(mito_dir + '/snps.tsv', encoding='utf-8'):
    f = line.rstrip('\n').split('\t')
    if len(f) < 5 or len(f[1]) != 1 or len(f[2]) != 1:
        continue
    pos, ref_a, alt, qual, ad = int(f[0]), f[1], f[2], float(f[3]), f[4]
    parts = [int(x) for x in ad.split(',') if x.isdigit()]
    af = parts[-1] / sum(parts) if parts and sum(parts) else 1.0
    if qual < 30:
        continue
    if 0.10 <= af < 0.90:
        het += 1
    if af >= 0.7:
        dog.add((pos - 1, alt))

if depth < 5 or (len(dog) == 0 and het == 0):
    # No usable mitochondrial reads (or an upstream failure produced an empty
    # call set): an empty variant set would spuriously 'match' the most
    # reference-like records, so refuse to assign rather than fabricate.
    out = {
        'haplogroup': None, 'nearest_haplotype': None, 'confidence': 'none',
        'suppressed': True, 'mean_chrm_depth': depth, 'n_snps_vs_reference': 0,
        'candidate_heteroplasmy_sites': 0,
        'group_story': '', 'group_frequencies': {},
        'summary': ('Maternal lineage could not be determined: no usable mitochondrial '
                    'sequence was recovered for this sample.'),
        'method': 'Suppressed — insufficient mitochondrial read data.',
    }
    with open(pub + '/mito_result.json', 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=2)
    print('mito_result.json: suppressed (depth {}x, {} snps)'.format(depth, len(dog)))
    raise SystemExit(0)

hits = sorted((len(dog ^ {tuple(s) for s in r['snps']}), r['haplotype'], r['acc'])
              for r in refs['refs'])
d0, hap0, acc0 = hits[0]
group = hap0[0]
margin = next(d for d, h, a in hits if h[0] != group) - d0
conf = 'high' if margin >= 20 else ('moderate' if margin >= 10 else 'low')

out = {
    'haplogroup': group,
    'nearest_haplotype': hap0,
    'nearest_acc': acc0,
    'snp_distance': d0,
    'margin_to_other_group': margin,
    'confidence': conf,
    'n_snps_vs_reference': len(dog),
    'mean_chrm_depth': depth,
    'candidate_heteroplasmy_sites': het,
    'heteroplasmy_note': ('Sites at intermediate allele fraction overlap the noise floor from '
                          'nuclear mitochondrial insertions (NUMTs) and are not individually '
                          'reported.'),
    'top_matches': [{'haplotype': h, 'snp_distance': d} for d, h, a in hits[:3]],
    'group_story': refs['groups'].get(group, ''),
    'group_frequencies': {'A': '~65-70% of dogs', 'B': '~20%', 'C': '~5-10%', 'D': 'rare'},
    'method': ('chrM-only remap of raw reads (whole-genome alignments are MAPQ-degraded by '
               'NUMTs), haploid consensus calling, SNP-set nearest neighbor against '
               '{} haplotype-labeled GenBank mitogenomes.'.format(refs['meta']['n_refs'])),
    'snps': sorted([p, b] for p, b in dog),
}
# ── Known mitochondrial disease variants ──
# The full mitogenome is called at 60-500x, so screening the (few) published
# canine mtDNA disease variants is essentially free. Heteroplasmy-aware: the
# report carries the fraction of reads supporting each variant.
try:
    dz = json.load(gzip.open(os.environ['REFJ'] + '/mito_disease.json.gz', 'rt'))
except Exception:
    dz = json.load(open(os.environ['REFJ'] + '/mito_disease.json'))
screen = []
rows = []
for line in open(os.environ['MITO_DIR'] + '/snps.tsv', encoding='utf-8'):
    f2 = line.rstrip('\n').split('\t')
    if len(f2) >= 5:
        rows.append(f2)
for dvar in dz['variants']:
    hit = None
    for f2 in rows:
        p2, r2, a2 = int(f2[0]), f2[1], f2[2]
        if dvar['type'] == 'del' and len(r2) > len(a2) and abs(p2 - dvar['chrm_pos']) <= dvar.get('window', 3):
            hit = f2; break
        if dvar['type'] == 'snv' and p2 == dvar['chrm_pos'] and r2 == dvar.get('ref') and a2 == dvar.get('alt'):
            hit = f2; break
    entry = {'name': dvar['name'], 'gene': dvar['gene'], 'breed': dvar['breed'],
             'description': dvar['description'], 'reference': dvar['reference'],
             'detected': bool(hit)}
    if hit:
        parts = [int(x) for x in hit[4].split(',') if x.isdigit()]
        entry['heteroplasmy_pct'] = round(100.0 * parts[-1] / sum(parts), 1) if parts and sum(parts) else None
        entry['note'] = 'Detected — discuss with your veterinarian; mitochondrial variants pass from mother to all offspring.'
    screen.append(entry)
out['disease_screen'] = screen
out['disease_screen_note'] = dz['note']

with open(pub + '/mito_result.json', 'w', encoding='utf-8') as f:
    json.dump(out, f, indent=2)
print('mito_result.json: haplogroup {} ({}), dist {}, margin {}, depth {}x, screen {}'.format(
    group, hap0, d0, margin, depth, ['%s=%s' % (e['gene'], e['detected']) for e in screen]))
PYEOF

# ── Stage 6e: Unified 50kb CNV / aneuploidy (segmentation vs panel-of-normals)
# One framework across scales, replacing the dual 1Mb/adaptive analysis in the
# report. Requires the fixed 50kb grid (stage 5c) — absent on legacy runs, in
# which case a null result is written and the report falls back gracefully.
log "  Unified 50kb CNV segmentation…"
"$DATA_PYTHON" - << PYEOF
import gzip, json, os, sys
import numpy as np
sys.path.insert(0, "$D/analysis/cnv")
from segment_caller import call_sample

pub = "$PUB"
cov_path = "$OUT/coverage_50kb.tsv.gz"
panel_path = "$D/reference_panel/coverage_50kb_panel.npz"
out_path = pub + "/cnv50_result.json"
if not os.path.exists(cov_path):
    json.dump(None, open(out_path, "w"))
    print("cnv50_result.json: null (no 50kb grid for this run)")
else:
    panel = dict(np.load(panel_path, allow_pickle=True))
    counts = []
    with gzip.open(cov_path, "rt") as f:
        for l in f:
            counts.append(float(l.rstrip("\n").split("\t")[3]))
    v = np.array(counts, dtype=np.float64)
    chrom = panel["chrom"]
    auto = chrom != "chrX"
    med = np.median(v[auto][v[auto] > 0])
    v = v / med
    sex = "F" if float(np.median(v[~auto])) > 0.75 else "M"
    r = call_sample(v, sex, panel)

    # Gene overlap for reported segments (reference gene table; chrom keys
    # are bare numbers, X included).
    # Genome-wide canFam4 gene spans: Ensembl ROS_Cfam_1.0 genes lifted to
    # canFam4 (analysis/genes/build_genes_canfam4.py) — the per-sample
    # cnv_genes.json copies only cover chromosomes the legacy caller touched.
    gene_map = {}
    try:
        gene_map = json.load(open("$REF_JSON/genes_canFam4.json"))
    except Exception:
        pass
    for g in r["segments"]:
        c = g["chrom"].replace("chr", "")
        hits = [e["name"] for e in gene_map.get(c, [])
                if e.get("name") and e["start"] < g["end"] and e["end"] > g["start"]]
        # Store the full overlap list (the report renders it behind an
        # expander); 100 is a safety valve, not a display cap — aneuploidy is
        # excluded from segments, so real segments rarely exceed a few Mb.
        g["genes"] = hits[:100]
        g["n_genes"] = len(hits)
    rare = [g for g in r["segments"] if not g.get("common_variant")]
    result = {
        "sex_inferred": sex,
        "confidence": r.get("confidence"),
        "sigma": r["sigma"],
        "aneuploidies": r["aneuploidies"],
        "segments": r["segments"],
        "n_rare": len(rare),
        "n_common": len(r["segments"]) - len(rare),
        "n_reference_dogs": 1257,
        "method": ("50kb-window coverage vs a 1,257-dog panel of normals; "
                   "recursive segmentation; chromosome-level shifts reported as "
                   "aneuploidy; events shared by >=5% of dogs marked as common "
                   "copy-number polymorphisms."),
    }
    if r.get("note"):
        result["note"] = r["note"]
    json.dump(result, open(out_path, "w"), indent=2)
    print(f"cnv50_result.json: conf={r.get('confidence')} aneuploidies={len(r['aneuploidies'])} rare={len(rare)} common={result['n_common']}")
PYEOF
fi # end stage 6

if (( FROM_STAGE <= 7 && TO_STAGE >= 7 )); then
# ── Stage 7: Genotype estimation via GLIMPSE2 ───────────────
#
# The Dog10K panel ($DOG10K_PANEL) is a pre-phased reference panel —
# it is prepared ONCE and shared across all dogs. It is never modified here.
#
# GLIMPSE2_phase reads this dog's low-pass BAM and, for each genomic chunk,
# uses the reference panel's haplotype structure (LD) to estimate genotype
# posteriors (GP) at all 30.4M panel positions. The result is a per-dog BCF
# with genotype calls and posteriors — not a new phased panel.
#
# GLIMPSE2_ligate joins overlapping chunk BCFs into a single per-chromosome
# BCF by selecting the highest-confidence genotype call in the overlap regions.
# bcftools concat then merges all chromosomes into one genome-wide BCF.
log "=== Stage 7: Genotype estimation (GLIMPSE2 × Dog10K + Dog Aging Project reference panel) ==="
GENO_DIR="$OUT/glimpse2/genotyped"
LIGATED_DIR="$OUT/glimpse2/ligated"
IMPUTED_BCF="$OUT/glimpse2/${DOG_LOWER}_imputed_dog10k.bcf"
mkdir -p "$GENO_DIR" "$LIGATED_DIR"

# Resume safety (2026-12-20): chunk outputs are only reusable if they came from
# THIS alignment and THIS panel. Seven DW kits were rerun from stage 1 into a
# scratch dir that still held 644/813 chunks imputed from their bisulfite (DT)
# BAM; the SKIP below reused them and the reports came out ~55% village dog +
# wolf (imputed calls contradicted 16-18% of the kit's own reads). The stamp
# records the BAM (size + mtime, following symlinks) and the panel; any
# mismatch, or chunks with no stamp at all, clears genotyped + ligated output.
_fstat() { stat -L -c '%s %Y' "$1" 2>/dev/null || stat -L -f '%z %m' "$1"; }
GLIMPSE_STAMP="$GENO_DIR/.inputs"
_want_stamp="bam=$(_fstat "$OUT/markdup.bam") panel=$DOG10K_PANEL $(_fstat "$DOG10K_PANEL") chunks=$CHUNKS_DIR"
if [[ "$(cat "$GLIMPSE_STAMP" 2>/dev/null)" != "$_want_stamp" ]]; then
  _stale=$(find "$GENO_DIR" -maxdepth 1 -name '*_chunk*.bcf' 2>/dev/null | wc -l | tr -d ' ')
  if (( _stale > 0 )); then
    log "  Clearing $_stale GLIMPSE2 chunks made from a different BAM or panel (stale resume)"
  fi
  rm -f "$GENO_DIR"/*_chunk*.bcf* "$LIGATED_DIR"/*.bcf* "$IMPUTED_BCF" "$IMPUTED_BCF".csi
  printf '%s\n' "$_want_stamp" > "$GLIMPSE_STAMP"
fi

estimate_chunk() {
  local chr="$1" id="$2" ireg="$3" oreg="$4"
  local outfile="$GENO_DIR/${chr}_chunk${id}.bcf"
  # GLIMPSE2_phase: estimates this dog's genotypes at panel positions using BAM reads + LD
  if ! $MM_GLIMPSE GLIMPSE2_phase \
    --bam-file      "$OUT/markdup.bam" \
    --reference     "$DOG10K_PANEL" \
    --fasta         "$FASTA" \
    --input-region  "$ireg" \
    --output-region "$oreg" \
    --threads 1 \
    --output "$outfile" 2>&1 | grep -v "AC/AN INFO fields" | tail -1; then
    echo "WARN ${chr}_chunk${id}: GLIMPSE2_phase failed — skipping"
    return 0
  fi
  if [ ! -f "$outfile" ]; then
    echo "WARN ${chr}_chunk${id}: no output produced — skipping"
    return 0
  fi
  $MM_GLIMPSE bcftools index -f "$outfile" || { echo "WARN ${chr}_chunk${id}: index failed — skipping"; rm -f "$outfile"; return 0; }
  echo "DONE ${chr}_chunk${id}"
}
export -f estimate_chunk
export OUT DOG10K_PANEL FASTA GENO_DIR

log "Estimating genotypes across chunks (${GLIMPSE_PARALLEL} parallel jobs)..."
GLIMPSE_PIDS_STR=""
glimpse_wait_slot() {
  while true; do
    local running=0 live_pids=""
    for pid in $GLIMPSE_PIDS_STR; do
      if kill -0 "$pid" 2>/dev/null; then
        running=$((running + 1))
        live_pids="${live_pids:+$live_pids }$pid"
      fi
    done
    GLIMPSE_PIDS_STR="$live_pids"
    if [ "$running" -lt "$GLIMPSE_PARALLEL" ]; then break; fi
    sleep 2
  done
}
for chunkfile in "$CHUNKS_DIR"/*.txt; do
  chr=$(basename "$chunkfile" .txt)
  while IFS=$'\t' read -r id chrom ireg oreg rest; do
    outfile="$GENO_DIR/${chr}_chunk${id}.bcf"
    if [ -f "$outfile" ] && [ -f "${outfile}.csi" ]; then
      echo "SKIP ${chr}_chunk${id}"; continue
    fi
    glimpse_wait_slot
    estimate_chunk "$chr" "$id" "$ireg" "$oreg" &
    GLIMPSE_PIDS_STR="${GLIMPSE_PIDS_STR:+$GLIMPSE_PIDS_STR }$!"
  done < "$chunkfile"
done
kill "$MEM_POLL_PID" 2>/dev/null || true
wait "$MEM_POLL_PID" 2>/dev/null || true
wait
_nchunks=$(cat "$CHUNKS_DIR"/*.txt | wc -l)
_nok=$(ls "$GENO_DIR"/*_chunk*.bcf.csi 2>/dev/null | wc -l)
if (( _nok < _nchunks )); then
  log "WARNING: only $_nok of $_nchunks GLIMPSE2 chunks produced genotypes — the missing regions are ABSENT from the imputed BCF"
fi
log "Genotype estimation complete ($_nok/$_nchunks chunks)"
( while kill -0 $$ 2>/dev/null; do
    rss_kb=$(ps -u "$(id -u)" -o rss= 2>/dev/null | awk 'BEGIN{t=0} {t+=$1} END{print t}')
    cur=$(cat "$PEAK_MEM_FILE")
    if (( rss_kb > cur )); then echo "$rss_kb" > "$PEAK_MEM_FILE"; fi
    sleep 10
  done ) &
MEM_POLL_PID=$!

log "Ligating chunks per chromosome..."
_ligated=0; _empty=""
for chr in $(ls "$CHUNKS_DIR"/*.txt | xargs -I{} basename {} .txt); do
  list=$(mktemp)
  # `|| true` matters: with `set -o pipefail`, an `ls` that matches nothing exits
  # non-zero and `set -e` kills the script before the emptiness guard below can
  # skip the chromosome. That happens whenever every chunk of a chromosome was
  # skipped or failed at runtime.
  ls "$GENO_DIR"/${chr}_chunk*.bcf 2>/dev/null | sort -V > "$list" || true
  [ -s "$list" ] || { rm -f "$list"; _empty="$_empty $chr"; continue; }
  $MM_GLIMPSE GLIMPSE2_ligate --input "$list" --output "$LIGATED_DIR/${chr}.bcf" \
    || die "GLIMPSE2_ligate failed for $chr"
  $MM_GLIMPSE bcftools index -f "$LIGATED_DIR/${chr}.bcf"
  rm -f "$list"
  _ligated=$((_ligated + 1))
done
log "Ligated $_ligated chromosomes"
if [ -n "$_empty" ]; then
  # Not fatal — the merge still succeeds — but the final BCF is missing these
  # chromosomes entirely, so say so rather than letting it pass unnoticed.
  log "WARNING: no genotypes for:$_empty — these are ABSENT from the imputed BCF"
fi

log "Merging chromosomes..."
$MM_GLIMPSE bcftools concat \
  $(ls "$LIGATED_DIR"/chr*.bcf | sort -V) \
  -O b -o "$IMPUTED_BCF"
$MM_GLIMPSE bcftools index -f "$IMPUTED_BCF"

# Hand-added disease sites the Dog Aging Project lacks (ADDED_SITES: chrom pos ref alt win_start win_end): GLIMPSE2
# on the window around each site against the Dog10K-only window panel, the exact record kept, then merged in.
if [[ -s "$ADDED_SITES" && -s "$ADDED_WINDOWS" ]]; then
  ADD_DIR="$OUT/glimpse2/added"; mkdir -p "$ADD_DIR"
  _added=0
  while IFS=$'\t' read -r a_chr a_pos a_ref a_alt a_lo a_hi; do
    [[ "$a_chr" == chrom ]] && continue
    a_out="$ADD_DIR/${a_chr}_${a_pos}.bcf"
    olo=$(( a_pos - 250000 > a_lo ? a_pos - 250000 : a_lo )); ohi=$(( a_pos + 250000 < a_hi ? a_pos + 250000 : a_hi ))
    if ! $MM_GLIMPSE GLIMPSE2_phase --bam-file "$OUT/markdup.bam" --reference "$ADDED_WINDOWS" --fasta "$FASTA" \
         --input-region "$a_chr:$a_lo-$a_hi" --output-region "$a_chr:$olo-$ohi" --threads 1 \
         --output "$ADD_DIR/win.bcf" > "$ADD_DIR/win.log" 2>&1; then
      log "  WARN added site $a_chr:$a_pos: GLIMPSE2_phase failed ($(tail -1 "$ADD_DIR/win.log"))"; continue
    fi
    $MM_GLIMPSE bcftools view -i "POS=$a_pos && REF=\"$a_ref\" && ALT=\"$a_alt\"" -Ob -o "$a_out" "$ADD_DIR/win.bcf"
    $MM_GLIMPSE bcftools index -f "$a_out"
    _added=$((_added + 1))
  done < "$ADDED_SITES"
  if (( _added > 0 )); then
    $MM_GLIMPSE bcftools concat -a -Ob -o "$ADD_DIR/merged.bcf" "$IMPUTED_BCF" $(ls "$ADD_DIR"/chr*_*.bcf | sort -V) \
      && mv "$ADD_DIR/merged.bcf" "$IMPUTED_BCF" && $MM_GLIMPSE bcftools index -f "$IMPUTED_BCF" \
      || die "could not merge the added disease sites into $IMPUTED_BCF"
  fi
  log "Added disease sites imputed from the Dog10K window panel: $_added"
  rm -rf "$ADD_DIR"
fi
TOTAL=$($MM_GLIMPSE bcftools stats "$IMPUTED_BCF" 2>/dev/null | grep "^SN.*number of records" | awk '{print $NF}')
log "Imputed BCF: $TOTAL variants → $IMPUTED_BCF"
# Genotype-coverage QC: panel SNPs with a usable read, imputation confidence and
# read-vs-call disagreement. Mean depth counts reads, not information (19-bp
# fragment libraries and bacteria-heavy swabs report "0.1x" with almost no
# genotype data), so the stage-17 publish gate uses this instead. Also published
# for the report's QC card.
mkdir -p "$PUB"
if python3 "$D/analysis/qc/genotype_qc.py" "$OUT/markdup.bam" "$IMPUTED_BCF" "$OUT/genotype_qc.json" \
     "$D/reference_panel/breed_sites.pos" "$FASTA" 2>&1 | while read -r l; do log "  $l"; done \
   && [[ -s "$OUT/genotype_qc.json" ]]; then
  cp "$OUT/genotype_qc.json" "$PUB/genotype_qc.json"
else
  log "  WARN genotype QC failed — the publish gate falls back to mean depth"
fi
fi # end stage 7

if (( FROM_STAGE <= 8 && TO_STAGE >= 8 )); then
# ── Stage 8: OMIA genotyping from Dog10K imputed panel ───────
log "=== Stage 8: OMIA genotyping (Dog10K imputed + BAM fallback) ==="
# markdup.bam may have been cleaned up; sites.bam is the permanent extract of
# the same reads at known-variant regions. NEVER run without one of them — a
# BAM-less rerun silently rewrites every read-based call as "insufficient
# reads" (happened to 92 published dogs on 2026-08-29).
CALL_BAM="$OUT/markdup.bam"
[[ -f "$CALL_BAM" ]] || CALL_BAM="$OUT/sites.bam"
[[ -f "$CALL_BAM" ]] || die "Stage 8 needs reads: neither markdup.bam nor sites.bam in $OUT — refusing to write a degraded report"
"$DATA_PYTHON" - << PYEOF
import subprocess, pysam, json, re

BCF       = "$IMPUTED_BCF"
BAM       = "$CALL_BAM"
OMIA      = "$OMIA_DB"
QC_JSON   = "$PUB/qc_result.json"
PUB       = "$PUB"
DOG       = "$DOG_LOWER"
GP_HIGH   = 0.90   # minimum max(GP) to report a GLIMPSE2 call
# Panel ALT frequency below which an imputed ref/ref means nothing: GLIMPSE2
# genotypes by copying reference haplotypes, so an allele carried by fewer than
# ~20 of the panel's ~4,000 haplotypes (0.5%) is effectively invisible to it —
# the copying prior overwhelms low-pass read evidence and returns 0|0 with
# GP 1.0 even for true carriers. Confirmed case: harlequin PSMB7 chr9:58614853
# T>G (panel AF 0.0003) imputed "ref/ref, high confidence" for a customer's
# known harlequin dog. 0.5% is also where low-pass imputation r2 collapses in
# general, so ref/ref below it must be corroborated by direct reads (the
# stage-13 H-locus read-first pattern). ALT-POSITIVE imputed calls are not
# touched: an imputed het/alt at a rare allele went AGAINST the prior and is
# if anything under-called.
RARE_AF   = 0.005
with open(QC_JSON) as f:
    mean_depth = json.load(f)['genome_mean_depth']
# The BAM fallback used to be gated on WHOLE-GENOME depth >= 10x, which turned
# it off for every dog in this low-pass product — the known-variants tab showed
# 430 of 479 variants as untestable on a 7x sample. The gate was redundant:
# gt_from_bam already refuses any SITE with fewer than 5 informative reads and
# grades each call high/medium/low by the reads actually present, which is the
# right granularity. At 7x mean, ~70% of sites clear 5 reads; the ones that do
# not are individually skipped rather than the whole assay being switched off.
print(f"Mean depth: {mean_depth:.1f}x — BAM fallback per-site (>=5 reads at the position)")

with open(OMIA) as f:
    omia_ref = json.load(f)

def query_glimpse2(chrom, pos, ref, alt):
    """Return (gt, af, gp_list, in_panel) from imputed BCF."""
    result = subprocess.run(
        ['bcftools', 'query', '-r', f'{chrom}:{pos}-{pos}',
         '-f', '%CHROM\t%POS\t%REF\t%ALT\t%INFO/RAF\t[%GT]\t[%GP]\n', BCF],
        capture_output=True, text=True)
    for line in result.stdout.strip().split('\n'):
        if not line: continue
        parts = line.split('\t')
        if len(parts) < 7: continue
        _, p, r, a, af_s, gt, gp_s = parts[:7]
        if int(p) != pos or r != ref or alt not in a.split(','): continue
        try:
            af_parts = af_s.split(',')
            alt_idx = a.split(',').index(alt)
            af = float(af_parts[min(alt_idx, len(af_parts)-1)])
        except Exception:
            af = None
        gp = None
        try:
            gp = [round(float(x), 4) for x in gp_s.split(',')]
        except Exception:
            pass
        return gt, af, gp, True   # in_panel = True
    return None, None, None, False  # not in Dog10K panel

_fasta = pysam.FastaFile("$FASTA")
def pileup_counts(chrom, pos, min_bq=20, min_mq=20):
    """Base counts at pos from the BAM, with the same read filters as
    gt_from_bam. Returns {} on any failure — callers treat that as no
    coverage."""
    counts = {}
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
        for col in bam_fh.pileup(chrom, pos-1, pos, truncate=True,
                                  min_base_quality=min_bq, min_mapping_quality=min_mq,
                                  ignore_overlaps=True, ignore_orphans=True):
            if col.reference_pos != pos-1: continue
            for r in col.pileups:
                if not r.is_del and not r.is_refskip:
                    b = r.alignment.query_sequence[r.query_position].upper()
                    counts[b] = counts.get(b, 0) + 1
        bam_fh.close()
    except Exception:
        pass
    return counts

def gt_from_bam(chrom, pos, ref, alt, min_bq=20, min_mq=20):
    # Refuse to call unless the assembly base at this position IS the variant's
    # stated reference allele. The OMIA catalogue mixes strands and assembly
    # versions, and where its "alt" is actually the canFam4 reference base,
    # every read in every dog supports "alt" — counting bases then reports a
    # healthy animal as homozygous for haemophilia. Of the first 13 affected
    # calls this fallback produced, 12 were exactly that (0 ref reads, alt ==
    # assembly base); the 13th, MC1R e/e with the ref matching, was real.
    # The imputed path is immune because the BCF's ref/alt must match the
    # assembly; this check gives the direct path the same protection.
    try:
        base = _fasta.fetch(chrom, pos - 1, pos).upper()
    except Exception:
        return None
    if base != ref.upper():
        return {'zygosity': 'not_callable', 'affected': False,
                'call_confidence': 'none', 'source': 'assembly_mismatch',
                'note': (f'OMIA ref {ref} does not match canFam4 base {base} at this '
                         f'position (strand or assembly-version discrepancy); '
                         f'cannot be genotyped from reads')}
    counts = pileup_counts(chrom, pos, min_bq=min_bq, min_mq=min_mq)
    total = sum(counts.values())
    n_ref = counts.get(ref.upper(), 0)
    n_alt = counts.get(alt.upper(), 0)
    n_v = n_ref + n_alt
    # Floor lowered from 5 informative reads to 2 so a low-pass dog reports
    # most of the catalogue rather than listing it untested. 2-4 reads is
    # honest as a LOW-confidence call: with per-base error ~1% after the
    # BQ>=20 filter, two concordant reads mis-genotype at well under 1%,
    # while het vs hom remains genuinely uncertain — the zygosity_note says
    # so, and affected low-confidence calls tell the owner to confirm with a
    # targeted test before acting.
    if total < 2 or n_v < 2:
        return None
    f_alt = n_alt / n_v
    zyg = 'ref/ref' if f_alt < 0.1 else ('alt/alt' if f_alt > 0.9 else 'het')
    if n_v < 5:
        # At 2-4 reads a het can easily sample only one allele: an all-ref or
        # all-alt pile does not exclude het, so only the presence calls are
        # trustworthy; zygosity is indicative.
        conf = 'low'
    else:
        conf = 'high' if total >= 20 else ('medium' if total >= 10 else 'low')
    out = {'zygosity': zyg, 'depth': total, 'ref_count': n_ref, 'alt_count': n_alt,
           'affected': zyg in ('alt/alt', 'het'), 'call_confidence': conf,
           'source': 'bam_direct'}
    if n_v < 5 and out['affected']:
        out['note'] = ('Called from only {} reads — low confidence; confirm with a '
                       'targeted DNA test before acting on this.').format(n_v)
    return out

def gt_sv_from_bam(chrom, pos, svtype='', pos_end=None, bnd_window=15, min_mq=20, ins_len=None, cigar_only=False, min_alt=2):
    """Genotype a known structural variant (del/ins/dup/inv/untyped) at a
    known position from read alignments.

    Two orthogonal read signatures, per event class:
      - deletions shorter than a read appear as D operations in the CIGAR of
        every read crossing them;
      - any breakpoint (insertion, duplication junction, inversion, or a
        deletion longer than a read) truncates alignments, so reads soft-clip
        at the breakpoint coordinate.
    Reads that span the site cleanly with margin count as reference support.
    Catalogue coordinates are approximate to a few bases (target-site
    duplications, ambiguous naming), hence the +-bnd_window tolerance —
    same approach validated for MDR1 (4-bp del) and merle (PMEL SINE).

    ins_len (catalogue field, set on entries added from 2026-10-28): a small
    insertion or duplication that fits inside a read shows up as an I
    operation, not a clip, and such a read otherwise counts as clean REFERENCE
    support. With ins_len set, an I of ins_len/2..2*ins_len bases within the
    window is alt evidence. Entries without the field keep the clip-only rule.

    cigar_only (catalogue field evidence='cigar'): for indels small enough to
    sit inside a read, count only the D/I operation itself. Reads soft-clipped
    near the site are neither alt nor ref: in microsatellites (STRN's CA
    repeat) clip noise alone produced 'two copies' calls in Labradors from
    2-4 reads, while real carriers show the exact D/I (PDK4 D16, MAP3K7CL
    I1+D7 in every alt read).
    """
    # Size-awareness matters: the catalogue mixes 1-4bp deletions (visible as
    # D operations inside reads) with deletions of tens of KILOBASES (never
    # visible as D — only as soft-clips at the two breakpoints). Counting any
    # overlapping D as the pathogenic allele mis-called a normal Poodle
    # homozygous for a 130kb dwarfism deletion off a benign 1bp indel.
    # pos_end == pos is a 1-bp deletion; only read-internal (cigar) evidence can size it, so it counts there alone.
    exp_len = (pos_end - pos) if (pos_end and (pos_end > pos or (cigar_only and pos_end == pos))) else None
    large = exp_len is not None and exp_len > 60
    breakpoints = [pos, pos_end] if large else [pos]
    # Evidence is counted per FRAGMENT, not per alignment: overlapping mates of
    # one pair are a single molecule, and counting them twice let a lone
    # chimeric fragment (both mates 62S19M30S at the same spot) satisfy the
    # 2-read floor and call a healthy dog alt/alt for a RELN deletion.
    frag_del, frag_clip, frag_span, frag_skip = set(), set(), set(), set()
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
        for bp in breakpoints:
            lo, hi = bp - bnd_window, bp + bnd_window
            for r in bam_fh.fetch(chrom, max(0, bp - 200), bp + 200):
                if r.is_unmapped or r.mapping_quality < min_mq or r.is_secondary or r.is_supplementary:
                    continue
                start, end = r.reference_start + 1, r.reference_end
                cig = r.cigartuples or []
                aligned = sum(ln for op, ln in cig if op in (0, 7, 8))
                has_del = False
                has_ins = False
                if ins_len:
                    rp = start
                    for op, ln in cig:
                        if op in (0, 2, 3, 7, 8):
                            rp += ln
                        elif op == 1 and lo <= rp <= hi and max(1, ins_len // 2) <= ln <= ins_len * 2:
                            has_ins = True
                if not large:
                    rp = start
                    for op, ln in cig:
                        if op in (0, 7, 8):
                            rp += ln
                        elif op == 2:
                            if rp - 1 <= hi and rp + ln >= lo:
                                # D length must be consistent with the expected
                                # deletion; unknown-size dels require >=2bp so a
                                # ubiquitous 1bp homopolymer slip cannot call.
                                if exp_len is not None and cigar_only:
                                    # read-internal evidence: the deletion's own size, +-1/3
                                    # (an 8-bp STRN deletion must not match the CA repeat's
                                    # common 4-bp length allele; a 2-bp deletion not a 1-bp slip)
                                    size = exp_len + 1
                                    if abs(ln - size) <= max(1, size // 3) and ln >= min(2, size):
                                        has_del = True
                                elif exp_len is not None:
                                    if exp_len // 2 <= ln <= exp_len * 2:
                                        has_del = True
                                elif ln >= 2:
                                    has_del = True
                            rp += ln
                        elif op == 3:
                            rp += ln
                clip_left  = cig and cig[0][0] in (4, 5) and cig[0][1] >= 8 and lo <= start <= hi
                clip_right = cig and cig[-1][0] in (4, 5) and cig[-1][1] >= 8 and lo <= end <= hi
                # A mostly-clipped alignment is mapping noise, not a breakpoint:
                # a <30bp anchor can land anywhere in the genome.
                if (clip_left or clip_right) and aligned < 30:
                    clip_left = clip_right = False
                name = r.query_name
                if has_del or has_ins:
                    frag_del.add(name)
                elif (clip_left or clip_right) and cigar_only:
                    frag_skip.add(name)
                elif clip_left or clip_right:
                    frag_clip.add(name)
                elif start <= lo - 5 and end >= hi + 5:
                    frag_span.add(name)
        bam_fh.close()
    except Exception:
        return None
    # A fragment with any alt-supporting alignment is alt; only fragments with
    # no alt evidence at all count as reference support.
    n_del  = len(frag_del)
    n_clip = len(frag_clip - frag_del)
    n_span = len(frag_span - frag_del - frag_clip - frag_skip)
    t = (svtype or '').lower()
    if 'del' in t:
        n_alt = n_del + n_clip          # short dels cigar; long dels clip
    elif t and ins_len:
        n_alt = n_del + n_clip          # ins/dup with known size: I operations (counted in frag_del) + clips
    elif t:
        n_alt = n_clip                  # ins/dup/inv: junction clips only
    else:
        n_alt = n_del + n_clip          # untyped: any structural evidence
    n_v = n_alt + n_span
    if n_v < 2:
        return None
    f_alt = n_alt / n_v
    zyg = 'ref/ref' if f_alt < 0.1 else ('alt/alt' if f_alt > 0.9 else 'het')
    conf = 'low' if n_v < 5 else ('high' if n_v >= 20 else ('medium' if n_v >= 10 else 'low'))
    if zyg != 'ref/ref' and n_alt < max(2, min_alt):
        return None                      # a single anomalous read is not a call; min_alt (catalogue) raises the
                                         # floor where slips are common (1-bp indels in HSF4's 10-G run)
    out = {'zygosity': zyg, 'depth': n_v, 'ref_count': n_span, 'alt_count': n_alt,
           'affected': zyg in ('alt/alt', 'het'), 'call_confidence': conf,
           'source': 'bam_direct_sv', 'sv_evidence': {'del_reads': n_del, 'clip_reads': n_clip}}
    if out['affected'] and conf != 'high':
        out['note'] = ('Structural change seen in {} of {} reads — {} confidence; confirm with a '
                       'targeted DNA test before acting on this.').format(n_alt, n_v, conf)
    if not t:
        out['note'] = (out.get('note', '') + ' Variant type not specified in the catalogue; '
                       'this call reports structural evidence at the position.').strip()
    return out

variants = []
n_panel = 0; n_bam = 0; n_indel = 0; n_not_callable = 0
n_rare_bam = 0; n_rare_lowdepth = 0

for v in omia_ref.get('variants', []):
    chrom = v.get('chrom') or ''
    pos   = v.get('pos')
    ref   = v.get('ref') or ''
    alt   = v.get('alt') or ''
    new_v = {k: val for k, val in v.items() if k not in ('cosmo', 'nelk')}

    is_snv = pos and len(ref) == 1 and len(alt) == 1

    if not is_snv:
        # Deletions ARE resolvable from reads: an aligner marks a deletion in
        # the CIGAR of every read spanning it, so counting deletion-carrying
        # vs clean-spanning reads genotypes it like a SNV pileup. Added for
        # MDR1 (ABCB1 4-bp del, chr14:13704489) — the most-requested variant
        # in the catalogue — but applies to any del with coordinates.
        # Insertions and complex events stay uncalled.
        del_call = None
        if pos and chrom:
            del_call = gt_sv_from_bam(chrom, int(pos), v.get('variant_type') or '', v.get('pos_end'), ins_len=v.get('ins_len'),
                                      cigar_only=v.get('evidence') == 'cigar', min_alt=int(v.get('min_alt') or 2))
        if del_call:
            new_v[DOG] = del_call
            n_bam += 1
        else:
            new_v[DOG] = {'zygosity': 'indel_no_call', 'affected': False,
                          'call_confidence': 'none', 'source': 'indel'}
            n_indel += 1

    else:
        gt, af, gp, in_panel = query_glimpse2(chrom, int(pos), ref, alt)

        if in_panel:
            # Site is in Dog10K panel — only report if GP is high-confidence
            n_panel += 1
            max_gp = max(gp) if gp else 0.0
            # Report the genotype at every panel site, graded by posterior
            # rather than hidden below a single cutoff: >=0.90 high,
            # >=0.70 medium, >=0.50 low. Below 0.50 the posterior barely
            # prefers one genotype over another and no call is honest.
            # (Previously anything under 0.90 was suppressed entirely, which
            # left most of the catalogue "untested" for sub-2x dogs.)
            if max_gp >= 0.50:
                alleles = re.split(r'[|/]', gt)
                zyg = ('alt/alt' if set(alleles) == {'1'} else
                       'ref/ref' if set(alleles) == {'0'} else 'het')
                conf = 'high' if max_gp >= GP_HIGH else ('medium' if max_gp >= 0.70 else 'low')
                call = {'zygosity': zyg, 'affected': zyg in ('alt/alt', 'het'),
                        'call_confidence': conf, 'glimpse2_gt': gt,
                        'glimpse2_gp': gp, 'source': 'dog10k_imputed'}
                if conf != 'high' and call['affected']:
                    call['note'] = ('Genotype posterior {:.2f} — below the high-confidence threshold; '
                                    'confirm with a targeted DNA test before acting on this.').format(max_gp)
                if af is not None:
                    call['af_dog10k'] = round(af, 4)
                # Rare-allele guard (stage 13's H-locus read-first pattern):
                # an imputed ref/ref at a site whose ALT is rarer than RARE_AF
                # in the panel is re-called from the reads, keeping the
                # GLIMPSE2 fields as display context. Alt-positive imputed
                # calls are deliberately left alone.
                if call['zygosity'] == 'ref/ref' and af is not None and af < RARE_AF:
                    bam_call = gt_from_bam(chrom, int(pos), ref, alt)
                    if bam_call and bam_call.get('source') == 'bam_direct':
                        bam_call['source'] = 'bam_direct_rare_allele'
                        bam_call['glimpse2_gt'] = gt
                        bam_call['glimpse2_gp'] = gp
                        bam_call['af_dog10k'] = round(af, 4)
                        n_inf = bam_call['ref_count'] + bam_call['alt_count']
                        if bam_call['zygosity'] == 'ref/ref' and bam_call['call_confidence'] != 'high':
                            bam_call['note'] = (
                                'This allele is nearly absent from the Dog10K panel '
                                '(AF {:.2%}), so imputation cannot detect a carrier; '
                                'ref/ref rests on the {} reads covering this position, '
                                'which cannot fully exclude one copy at this '
                                'depth.').format(af, n_inf)
                        call = bam_call
                        n_rare_bam += 1
                    else:
                        counts = pileup_counts(chrom, int(pos))
                        n_inf = counts.get(ref.upper(), 0) + counts.get(alt.upper(), 0)
                        call['call_confidence'] = 'low'
                        call['site_read_depth'] = n_inf
                        call['note'] = (
                            'This allele is nearly absent from the Dog10K panel '
                            '(AF {:.2%}), so imputation reports ref/ref even for true '
                            'carriers, and only {} usable read(s) cover the position — '
                            'a carrier cannot be excluded. A targeted DNA test is the '
                            'only way to rule this allele out.').format(af, n_inf)
                        n_rare_lowdepth += 1
            else:
                call = {'zygosity': 'low_gp_no_call', 'affected': False,
                        'call_confidence': 'low', 'glimpse2_gt': gt,
                        'glimpse2_gp': gp, 'source': 'dog10k_imputed',
                        'note': f'max GP {max_gp:.2f} too uncertain to call'}
            new_v[DOG] = call

        else:
            # Not in the imputation panel: read the genotype directly from the
            # aligned reads at that position. gt_from_bam grades its own
            # confidence from the site depth and returns None below 5 reads.
            bam_call = gt_from_bam(chrom, int(pos), ref, alt)
            if bam_call and bam_call.get('source') == 'assembly_mismatch':
                new_v[DOG] = bam_call
                n_not_callable += 1
            elif bam_call:
                new_v[DOG] = bam_call
                n_bam += 1
            else:
                new_v[DOG] = {'zygosity': 'no_call', 'affected': False,
                              'call_confidence': 'none',
                              'source': 'not_in_panel_insufficient_reads',
                              'note': 'Fewer than 5 usable reads at this position'}
                n_not_callable += 1

    variants.append(new_v)

def is_snv_v(v): return len(v.get('ref') or '')==1 and len(v.get('alt') or '')==1
affected_snv = sum(1 for v in variants if (v.get(DOG) or {}).get('affected') and is_snv_v(v))
high_conf    = sum(1 for v in variants if (v.get(DOG) or {}).get('affected')
                   and (v.get(DOG) or {}).get('call_confidence') == 'high' and is_snv_v(v))

result = {
    'summary': {
        'total_screened': len(variants),
        'affected_snv': affected_snv,
        'affected_high_confidence': high_conf,
        'indel_unknown': n_indel,
        'unaffected': sum(1 for v in variants
                          if not (v.get(DOG) or {}).get('affected') and is_snv_v(v)),
        'in_dog10k_panel': n_panel,
        'called_from_bam': n_bam,
        'not_callable': n_not_callable,
        'rare_allele_read_recalled': n_rare_bam,
        'rare_allele_low_depth': n_rare_lowdepth,
        'mean_depth': mean_depth,
        'bam_fallback_used': True,
    },
    'method': (
        f'Primary: GLIMPSE2 Dog10K imputed panel (30.4M SNPs); high-confidence calls require max GP ≥ {GP_HIGH}. '
        f'SNVs not in the panel are read directly from the aligned reads at that position '
        f'(minimum 5 reads; confidence graded per site by depth — these calls may be lower '
        f'confidence than imputed ones). '
        f'Imputed ref/ref at sites whose ALT allele is rarer than {RARE_AF:.1%} in the panel is '
        f'never trusted on the GLIMPSE2 posterior alone — imputation cannot detect an allele that '
        f'rare — and is re-called from the reads; where reads are too few, the call is reported at '
        f'low confidence with an explicit caveat.'
    ),
    'variants': variants,
}
with open(f'{PUB}/omia_result.json', 'w') as f:
    json.dump(result, f, indent=2)
print(f"omia_result.json: {len(variants)} variants | panel={n_panel} bam={n_bam} not_callable={n_not_callable} indels={n_indel} | rare-allele ref/ref: {n_rare_bam} re-called from reads, {n_rare_lowdepth} low-depth caveat")
print(f"  affected SNVs: {affected_snv} ({high_conf} high confidence)")
PYEOF
fi # end stage 8

if (( FROM_STAGE <= 9 && TO_STAGE >= 9 )); then
# ── Stage 9: Breed prediction (GLIMPSE2 genotypes → supervised SCOPE) ──
#
# Step 1 — Infer genotypes at all ~143k Parker panel sites
#   Query the Dog10K imputed BCF (from Stage 7) at every Parker SNP position.
#   Extract GP-weighted posterior dosages: E[alt copies] = P(het)×1 + P(hom_alt)×2.
#   Handles allele-orientation mismatches between BIM (Parker) and BCF (Dog10K).
#
# Step 2 — Supervised SCOPE ancestry projection
#   Use the dosage vector as the sample's genotype input to SCOPE.
#   NNLS projection onto the 177-breed Parker 2017 reference Q matrix
#   estimates admixture proportions across all breeds.
log "=== Stage 9: Breed prediction (GLIMPSE2 genotypes at Parker sites → supervised SCOPE) ==="
"$DATA_PYTHON" - << PYEOF
import subprocess, tempfile, os, re, numpy as np, json
from scipy.optimize import nnls
from scipy.linalg import solve_triangular

BCF     = "$IMPUTED_BCF"
SITES   = "$BREED_SITES"
PHAT    = "$BREED_PHAT"
BREEDS  = "$BREED_LABELS"
LASSO   = float("$BREED_LASSO")
PUB     = "$PUB"
DOG     = "$DOG_NAME"

# Load Parker SNP positions and build lookup: (chr_with_prefix, pos) → row index
# Sites come from the panel itself, in Phat row order, carrying the a1/a2
# orientation its frequencies were computed against. Deriving them from a .bim
# instead would risk a silent row/allele mismatch against Phat.
parker_snps = []
pos_index = {}
with open(SITES) as f:
    next(f)
    for line in f:
        c, pos_s, a1, a2 = line.rstrip('\n').split('\t')
        pos = int(pos_s)
        parker_snps.append({'chrom': c, 'pos': pos, 'a1': a1, 'a2': a2})
        pos_index[(c, pos)] = len(parker_snps) - 1
n_snps = len(parker_snps)
print(f"Breed panel: {n_snps} SNPs to query")

# Write a BED file for bcftools -R (avoids ARG_MAX on 100k+ positions)
bed_fh = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
for s in parker_snps:
    bed_fh.write(f"{s['chrom']}\t{s['pos']-1}\t{s['pos']}\n")
bed_fh.close()

# Extract GP posteriors for all Parker SNPs in a single bcftools call
result = subprocess.run(
    ['bcftools', 'query', '-R', bed_fh.name,
     '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GP]\n', BCF],
    capture_output=True, text=True)
os.unlink(bed_fh.name)

dosages = np.full(n_snps, np.nan)
genotyped = 0
for line in result.stdout.strip().split('\n'):
    if not line: continue
    parts = line.split('\t')
    if len(parts) < 5: continue
    c, pos_s, ref, alt, gp_s = parts[0], int(parts[1]), parts[2], parts[3], parts[4]
    idx = pos_index.get((c, pos_s))
    if idx is None: continue
    s = parker_snps[idx]
    if ref not in (s['a1'], s['a2']) or alt not in (s['a1'], s['a2']): continue
    try:
        gp = [float(x) for x in gp_s.split(',')]
        if len(gp) < 3: continue
        # Dosage = E[copies of a1] to match Phat allele freq orientation
        # GP = [P(hom_ref), P(het), P(hom_alt)]
        if ref == s['a1']:   # REF=a1: E[a1] = 2*P(hom_ref) + P(het)
            dosages[idx] = 2.0 * gp[0] + gp[1]
        else:                # REF=a2: E[a1] = P(het) + 2*P(hom_alt)
            dosages[idx] = gp[1] + 2.0 * gp[2]
        genotyped += 1
    except Exception:
        continue

valid = ~np.isnan(dosages)
pct_covered = 100 * valid.sum() / n_snps
# Refuse to produce a profile from too little data. With zero coverage NNLS
# happily returns a near-uniform vector, which looks like a real result and is
# not — that is exactly what got written for 96 dogs when a resume could not
# find its BCF. 20% is well below any healthy sample (real dogs run ~86%).
if pct_covered < 20:
    raise SystemExit(
        f"ERROR: only {valid.sum()}/{n_snps} panel SNPs genotyped "
        f"({pct_covered:.1f}%). Refusing to write a breed profile. "
        f"Check that {BCF} exists and is the imputed BCF for this dog.")
print(f"Imputed dosages: {valid.sum()}/{n_snps} Parker SNPs ({pct_covered:.1f}%)")

# Allele frequency matrix, one column per breed, rows aligned to SITES.
# Stored as .npy rather than text: 115MB and instant to load, against ~170MB
# and ~30s for np.loadtxt on the same numbers.
P = np.load(PHAT)
print(f"Phat shape: {P.shape}")

# Breed labels, one per Phat column. Already canonical and harmonised by
# analysis/breed_accuracy/harmonize.py — Parker and Dog10K code vocabularies
# collapsed onto one biology, village dogs grouped by region, wolves pooled.
# So no merging happens here any more; the panel arrives ready to use.
breed_labels = [l.strip() for l in open(BREEDS) if l.strip()]
breed_counts = {}
assert P.shape == (n_snps, len(breed_labels)), \
    f"panel mismatch: Phat {P.shape} vs {n_snps} sites x {len(breed_labels)} breeds"
print(f"Breed labels: {len(breed_labels)} (first 3: {breed_labels[:3]})")

# NNLS supervised projection: find q s.t. P_valid @ q ≈ dosages_valid, q ≥ 0
P_v = P[valid, :]          # restrict to genotyped sites
x_v = dosages[valid]

# Constrained NNLS with sum-to-1 row appended.
#
# That row is effectively inert — one row against ~131k data rows — and the
# simplex is really imposed by the normalisation two lines below. Do NOT
# "fix" this by weighting the row so it binds: P holds allele frequencies in
# [0,1] while the dosages are in [0,2], so the correct scale is sum(q) ~ 2 and
# forcing sum(q) = 1 is a misspecified constraint. Weighting it costs real
# accuracy on held-out dogs — 95.09% -> 92.55% at w=1e4.
#
# Fitting x/2 instead makes sum(q)=1 correct, and then the constraint weight
# makes no difference at all (95.09% at every weight tried).
#
# Regularisation, on the other hand, splits: RIDGE is neutral to harmful (it
# spreads mass across correlated breeds, which is exactly the leakage we want
# less of), but a non-negative LASSO helps materially on MIXED dogs — 27% lower
# proportion error against simulated crosses of known composition. Purebred
# top-1 is a metric that cannot see this, which is why the first sweep missed
# it. Adding the penalty is free: with q >= 0 it is linear, so
#     ||Aq-b||^2 + lam*1'q  =  q'Gq - 2(A'b - lam/2)'q + const
# i.e. the same Gram matrix with a shifted right-hand side. Beware a sharp
# cliff — lam=1 is near-optimal, lam=3 collapses the solution entirely.
# See analysis/breed_accuracy/{regularization_sweep,lasso_sweep}.py.
A = np.vstack([P_v, np.ones((1, P_v.shape[1]))])
b = np.hstack([x_v, [1.0]])
if LASSO:
    # Non-negative L1. With q >= 0 the penalty is linear, so it is a shift of
    # the normal-equation right-hand side rather than a different solver:
    #   ||Aq-b||^2 + lam*1'q = q'(A'A)q - 2(A'b - lam/2)'q + const
    G = (A.T @ A).astype(np.float64)
    rhs = (A.T @ b).astype(np.float64) - 0.5 * LASSO * float(np.mean(np.diag(P_v.T @ P_v)))
    G[np.diag_indices_from(G)] += 1e-6
    R = np.linalg.cholesky(G).T
    q_raw, _ = nnls(R, solve_triangular(R.T, rhs, lower=True))
else:
    q_raw, _ = nnls(A, b)
q_total = q_raw.sum()
q = q_raw / (q_total + 1e-12)  # normalize to sum to 1

# Build top breeds by proportion
breed_props = sorted(zip(breed_labels, q.tolist()), key=lambda x: -x[1])
top = [(b, s) for b, s in breed_props if s > 0.001][:20]
print("Top breeds:", [(b, round(s, 4)) for b, s in top[:5]])

# Parker code → human-readable breed name
PARKER_NAMES = {
    'ACKR':'American Cocker Spaniel','AFGH':'Afghan Hound','AIRT':'Airedale Terrier',
    'AKIT':'Akita','AMAL':'Alaskan Malamute','AMST':'American Staffordshire Terrier',
    'AHRT':'American Hairless Terrier','ANAT':'Anatolian Shepherd Dog',
    'AUSC':'Australian Cattle Dog','AUST':'Australian Shepherd',
    'AUST2':'Australian Terrier','BASS':'Basset Hound','BEAG':'Beagle',
    'BEAU':'Beauceron','BELS':'Belgian Malinois','BELG':'Belgian Sheepdog',
    'BELT':'Belgian Tervuren','BERN':'Bernese Mountain Dog',
    'BICH':'Bichon Frise','BLOO':'Bloodhound','BORD':'Border Collie',
    'BORZ':'Borzoi','BOST':'Boston Terrier','BOUX':'Bouvier des Flandres',
    'BOXR':'Boxer','BRIA':'Briard','BRIT':'Brittany',
    'BRUS':'Brussels Griffon','BULL':'Bulldog','BMAS':'Bullmastiff',
    'CAIR':'Cairn Terrier','CANE':'Cane Corso','CAVA':'Cavalier King Charles Spaniel',
    'CHIH':'Chihuahua','CHIN':'Chinese Crested','CHOW':'Chow Chow',
    'CLUM':'Clumber Spaniel','COCK':'Cocker Spaniel','COLL':'Collie',
    'COOK':'Cocker Spaniel','DACH':'Dachshund','DALM':'Dalmatian',
    'DAND':'Dandie Dinmont Terrier','DOBP':'Doberman Pinscher',
    'ECKR':'English Cocker Spaniel','EENGL':'English Foxhound',  # ECKR confirmed = English Cocker Spaniel
    'ESSP':'English Springer Spaniel','ESET':'English Setter',
    'ESKD':'American Eskimo Dog','FBUL':'French Bulldog',
    'FCR':'Flat-Coated Retriever','FINN':'Finnish Spitz',
    'FOXH':'Foxhound','FTRT':'Fox Terrier','GERM':'German Shepherd Dog',
    'GOLD':'Golden Retriever','GORD':'Gordon Setter',
    'GRDN':'Grand Danois','GREY':'Greyhound',
    'GSHP':'German Shorthaired Pointer','GSNAU':'Giant Schnauzer',
    'GWPG':'German Wirehaired Pointer','HAVA':'Havanese',
    'IBIZ':'Ibizan Hound','ICAL':'Icelandic Sheepdog',
    'IRIS':'Irish Setter','IRSW':'Irish Water Spaniel',
    'IRWT':'Irish Wolfhound','ISET':'Irish Setter',
    'ITAL':'Italian Greyhound','JACK':'Jack Russell Terrier',
    'JAP':'Japanese Chin','KEES':'Keeshond','KERRY':'Kerry Blue Terrier',
    'KOMN':'Komondor','KOMO':'Komondor','KUVZ':'Kuvasz',
    'LAB':'Labrador Retriever','LAKE':'Lakeland Terrier',
    'LHAP':'Lhasa Apso','MALT':'Maltese','MAST':'Mastiff',
    'MPIN':'Miniature Pinscher','MSCHN':'Miniature Schnauzer',
    'MPOO':'Miniature Poodle','NFLD':'Newfoundland',
    'NORW':'Norwegian Elkhound','NORB':'Norwich Terrier',
    'NOVA':'Nova Scotia Duck Tolling Retriever','OLDBS':'Old English Sheepdog',
    'OTTO':'Otterhound','PAPI':'Papillon','PEKE':'Pekingese',
    'PHAR':'Pharaoh Hound','PLSK':'Polish Lowland Sheepdog',
    'PNTG':'Pointer','POOD':'Poodle','PORT':'Portuguese Water Dog',
    'PRESA':'Dogo Canario','PUG':'Pug','PULI':'Puli',
    'ROTT':'Rottweiler','SALU':'Saluki','SAMO':'Samoyed',
    'SCHA':'Schapendoes','SCHN':'Schnauzer','SCOT':'Scottish Terrier',
    'SHAR':'Shar-Pei','SHED':'Shetland Sheepdog',
    'SHIB':'Shiba Inu','SHIH':'Shih Tzu','SILK':'Silky Terrier',
    'SLOU':'Sloughi','SMAL':'Small Munsterlander',
    'SOFT':'Soft Coated Wheaten Terrier','SPOO':'Standard Poodle',
    'SSKI':'Swedish Vallhund','STAF':'Staffordshire Bull Terrier',
    'SUSA':'Sussex Spaniel','TPOO':'Toy Poodle','TIBT':'Tibetan Mastiff',
    'TIBS':'Tibetan Spaniel','TIBT2':'Tibetan Terrier',
    'VISZL':'Vizsla','WEIM':'Weimaraner','WELCS':'Welsh Corgi',
    'WELSH':'Welsh Terrier','WEST':'West Highland White Terrier',
    'WHIP':'Whippet','WFOX':'Wire Fox Terrier',
    'WIRE':'Wirehaired Pointing Griffon','XOLO':'Xoloitzcuintli',
    'YORK':'Yorkshire Terrier',
    # Extended Parker panel codes not in original lookup
    'AESK':'American Eskimo Dog','AUCD':'Australian Cattle Dog',
    'AUSS':'Australian Shepherd','AZWK_Mali':'Azawakh (Mali)',
    'BEDT':'Bedlington Terrier','BERD':'Bergamasco Shepherd',
    'BLDH':'Bloodhound','BMAL':'Belgian Malinois',
    'BMD':'Bernese Mountain Dog','BOER':'Boerboel',
    'BORT':'Border Terrier','BOUV':'Bouvier des Flandres',
    'BOX':'Boxer','BPIC':'Berger Picard',
    'BRTR':'Brittany','BSJI':'Basenji',
    'BULD':'Bulldog','BULM':'Bullmastiff','BULT':'Bull Terrier',
    'CANE_Italy':'Cane Corso (Italy)','CARD':'Cardigan Welsh Corgi',
    'CCRT':'Curly-Coated Retriever','CIRN_Italy':'Cirneco dell\'Etna',
    'CKCS':'Cavalier King Charles Spaniel','COTO':'Coton de Tuléar',
    'CPAT_Italy':'Cane Pastore Abruzzese','CRES':'Chinese Crested',
    'DANE':'Great Dane','DDBX':'Dogue de Bordeaux',
    'DEER':'Scottish Deerhound','EURA':'Eurasier',
    'FIEL':'Field Spaniel','FINS':'Finnish Spitz',
    'GDJK':'Grand Basset Griffon Vendéen','GLEN':'Glen of Imaal Terrier',
    'GPYR':'Great Pyrenees','GREE':'Greenland Dog',
    'GSD':'German Shepherd Dog','GSNZ':'Giant Schnauzer',
    'GSMD':'Greater Swiss Mountain Dog','GWHP':'German Wirehaired Pointer',
    'HUSK':'Siberian Husky','ICES':'Icelandic Sheepdog',
    'INCA':'Peruvian Hairless Dog','IRIT':'Irish Terrier',
    'ITGY':'Italian Greyhound','IWOF':'Irish Wolfhound',
    'IWSP':'Irish Water Spaniel','KELP':'Australian Kelpie',
    'KERY':'Kerry Blue Terrier','LEON':'Leonberger',
    'LHSA':'Lhasa Apso','LMUN':'Large Munsterlander',
    'LVMD_Italy':'Levriero Meridionale (Italy)',
    'MAAB_Italy':'Maremma Abruzzese Sheepdog','MBLT':'Miniature Bull Terrier',
    'MNTY':'Montenegrin Mountain Hound','MSNZ':'Miniature Schnauzer',
    'MXOL':'Mexican Hairless Dog','NEAP':'Neapolitan Mastiff',
    # NELK is Norwegian ELKhound, not Norrbottenspets. Confirmed empirically:
    # a known Norwegian Elkhound sample projects onto NELK. The panel has no
    # Norrbottenspets population, and the code NORW ('Norwegian Elkhound' in
    # this table) is not in the panel at all.
    'NELK':'Norwegian Elkhound','NEWF':'Newfoundland',
    'NORF':'Norfolk Terrier','NOWT':'Norwich Terrier',
    'NSDT':'Nova Scotia Duck Tolling Retriever','OES':'Old English Sheepdog',
    'OTTR':'Otterhound','PARS':'Parson Russell Terrier',
    'PBGV':'Petit Basset Griffon Vendéen','PEMB':'Pembroke Welsh Corgi',
    'POM':'Pomeranian','PTWD':'Portuguese Water Dog',
    'PUMI':'Pumi','RATT':'Rat Terrier',
    'REDB':'Redbone Coonhound','RHOD':'Rhodesian Ridgeback',
    'SALU_ArabPen':'Saluki (Arabian Peninsula)',
    'SALU_CentAsia':'Saluki (Central Asia)','SALU_Tribal':'Saluki (Tribal)',
    'SCWT':'Soft Coated Wheaten Terrier','SKIP':'Schipperke',
    'SLOU_NAfrica':'Sloughi (North Africa)','SPIN':'Spinone Italiano',
    # SSHP is Shetland Sheepdog, not Smooth Collie — confirmed by Dog10K Table S1
    # (Nature/Genome Biology supplement), which lists every SSHP sample as
    # "Shetland Sheepdog". Same class of error as NELK: this name table carries
    # 236 codes for a 177-population panel and some panel codes were given the
    # wrong name out of that superset. Shetland Sheepdog is a top-30 AKC breed
    # whose apparent absence from the panel was the tell.
    'SSHP':'Shetland Sheepdog','SSNZ':'Standard Schnauzer',
    'STBD':'Saint Bernard','SVAL':'Swedish Vallhund',
    'TIBM':'Tibetan Mastiff','TIBM_China':'Tibetan Mastiff (China)',
    'TURV':'Belgian Tervuren','TYFX':'Toy Fox Terrier',
    'VIZS':'Vizsla','VPIN_Italy':'Volpino Italiano',
    'WHPG':'Wirehaired Pointing Griffon','WHWT':'West Highland White Terrier',
    'WOLF-China':'Gray Wolf (China)','WOLF-Croatia':'Gray Wolf (Croatia)',
    'WOLF-India':'Gray Wolf (India)','WOLF-Israel':'Gray Wolf (Israel)',
    'WOLF-Italy':'Gray Wolf (Italy)','WOLF-Portugal':'Gray Wolf (Portugal)',
    'WOLF-Yellowstone':'Gray Wolf (Yellowstone)',
    'XIGO_China':'Xigou (China)',
    'WOLF':'Gray Wolf',   # the seven regional wolf populations, pooled
}

# ── AKC display grouping (PRESENTATION level) ────────────────────────
# Two separate problems, one mechanism: group by the name a customer should see
# and sum the proportions.
#
# 1. Same breed, two reference cohorts. AUSS/AUST are both "Australian
#    Shepherd", as are BELS/BMAL, BRIT/BRTR, CHIN/CRES and TIBM/TIBT. Showing a
#    customer two "Australian Shepherd" rows is simply wrong. These are caught
#    automatically by grouping on the display name.
#
# 2. AKC treats separately-bred varieties as ONE breed. Poodles are bred within
#    size variety so they form real genetic clusters, and Parker is right to
#    keep them apart for the MODEL — but a Labradoodle owner should see
#    "Poodle 59%", not Standard 27% / Miniature 20% / Toy 12%. Leave-one-out
#    supports this: Miniature Poodle reference dogs get called Toy Poodle, so
#    the panel cannot reliably separate the varieties anyway.
#
# Only merged where AKC calls it one breed. Schnauzers stay separate (Giant,
# Miniature and Standard are three distinct AKC breeds), as do Parson vs Russell
# Terrier and Bull Terrier vs Miniature Bull Terrier.
# Breed labels are already canonical names (STANDARD_POODLE, VILLAGE_EastAsia).
# This groups them into what a customer should actually read, and sums the
# proportions. Only where AKC treats the varieties as ONE breed — Schnauzers
# stay separate, and Shetland Sheepdog is NOT folded into Collie (SSHP was
# mislabelled "Smooth Collie" in the old Parker table; Dog10K Table S1 confirms
# it is a Sheltie).
AKC_DISPLAY = {
    'STANDARD_POODLE': 'Poodle', 'MINIATURE_POODLE': 'Poodle',
    'TOY_POODLE': 'Poodle',
    'PETIT_BLEU_DE_GASCOGNE': 'Petit Bleu de Gascogne',
    # Old German Shepherd is a coat variant, not a breed AKC or FCI recognises,
    # and the panel cannot separate it: its held-out dog is called German
    # Shepherd with 0% assigned to its own population.
    'OLD_GERMAN_SHEPHERD': 'German Shepherd', 'GERMAN_SHEPHERD': 'German Shepherd',
    'RUSSIAN_EUROPEAN_LAIKA': 'Russian-European Laika',
    # White Swiss Shepherd is deliberately NOT folded in with them. It is a
    # separate FCI breed and, unlike the Poodle varieties, the panel tells it
    # apart: held-out White Swiss dogs are called White Swiss 2/2 (74% own
    # share), held-out German Shepherds are called German Shepherd 2/2 (78%).
    # Merging would erase working discrimination. Note a pure GSD carries ~19%
    # White Swiss cross-loading, so only a materially higher share indicates
    # real White Swiss ancestry.
}

def _pretty(label):
    """canonical panel label -> the string a customer sees"""
    if label == 'GRAY_WOLF':
        return 'Gray Wolf'
    if label.startswith('VILLAGE_'):
        region = re.sub(r'(?<!^)(?=[A-Z])', ' ', label[len('VILLAGE_'):])
        return f'Village Dog ({region})'
    return label.replace('_', ' ').title()


def _display(code):
    return AKC_DISPLAY.get(code) or _pretty(code)

_grouped = {}
_best = {}
for _b, _s in zip(breed_labels, q.tolist()):
    d = _display(_b)
    g = _grouped.setdefault(d, {'breed': _b, 'breed_name': d, 'proportion': 0.0,
                                'components': []})
    g['proportion'] += _s
    g['components'].append({'code': _b, 'proportion': round(_s, 6)})
    if _s > _best.get(d, -1.0):
        _best[d] = _s
        g['breed'] = _b        # keep the dominant contributing code for provenance

# Drop components the fit assigned no mass. The lasso makes the solution
# genuinely sparse — typically ~14 non-zero of 230 — so without this the
# dashboard's expandable "Other ancestry" list renders 200+ rows of 0.000%.
# A component at exactly zero carries no information, in the report or in
# breed_composition_raw.
_MIN_REPORTED = 5e-5
_display_list = sorted((g for g in _grouped.values() if g['proportion'] >= _MIN_REPORTED),
                       key=lambda g: -g['proportion'])
for g in _display_list:
    g['proportion'] = round(g['proportion'], 6)
    g['components'] = sorted(g['components'], key=lambda c: -c['proportion'])
    if len(g['components']) == 1:
        del g['components']    # only carry provenance where something was merged

breed_result = {
    # Grouped for display: what the dashboard renders (it shows breed_name and
    # takes the top 6). breed_composition_raw keeps the per-population values.
    'breed_composition': _display_list,
    'breed_composition_raw': [{'breed': b,
                               'breed_name': _pretty(b),
                               'proportion': round(s, 6)}
                              for b, s in sorted(zip(breed_labels, q.tolist()), key=lambda x: -x[1])
                              if s >= _MIN_REPORTED],
    'snps_used': int(valid.sum()),
    'k': P.shape[1],
    'pct_parker_covered': round(pct_covered, 1),
    'reference_panel': (f'Breed panel v3 (2026-12): Parker 2017 (Cell Reports) + Dog10K + Hayward 2016 + Shannon 2015 + US pet-dog '
                        f'research cohort + public whole genomes (NCBI SRA), '
                        f'{P.shape[0]:,} SNPs, {P.shape[1]} populations (breeds, village-dog populations by region, gray wolf)'),

    'method': ('Supervised SCOPE NNLS projection onto Parker 2017 allele frequency matrix. '
               f'P matrix: {P.shape[0]} SNPs × {P.shape[1]} breeds. '
               'Dosages from GLIMPSE2 Dog10K imputed BCF (posterior GP-weighted, E[a1]).')
}
with open(f'{PUB}/breed_result.json', 'w') as f:
    json.dump(breed_result, f, indent=2)
print("breed_result.json written")
PYEOF

# ── 9b: Relatives (KING-robust kinship vs reference dogs) ───
# KING-robust, not a GRM: with global allele frequencies a GRM scores two
# unrelated Boxers at phi ~0.9 purely from breed homogeneity, while KING keeps
# same-breed background below ~0.05 — under the 2nd-degree threshold (0.0884).
# Validated on this cohort: same-dog kit pairs 0.499, cross-platform same-dog
# 0.489, known sib groups 0.20-0.26, Cosmo vs Luna -0.03 (unrelated).
log "=== Stage 9b: Relatives (KING kinship vs the relatives_ref reference dogs) ==="
REL_DS="$OUT/relatives_ds.tsv"
awk 'NR>1{print $1"\t"$2}' "$BREED_SITES" > "$OUT/relatives_sites.pos"
$MM bcftools query -R "$OUT/relatives_sites.pos" -f '%CHROM\t%POS\t%REF\t%ALT[\t%DS]\n' \
    "$IMPUTED_BCF" > "$REL_DS"
log "  dosages at $(wc -l < "$REL_DS") reference sites"

REL_DS="$REL_DS" REL_REF="$D/relatives_ref" PUB_DIR="$PUB" SAMPLE="$DOG_NAME" \
"$DATA_PYTHON" - <<'PYEOF'
import gzip, json, os
import numpy as np

# Depth gate, calibrated by downsampling cosmo3 (2026-08-28): at 0.3x KING
# still finds every true duplicate at phi 0.47 with zero false matches, but at
# 0.1x self-detection is lost entirely while FOUR spurious matches appear at up
# to phi 0.437 — imputation collapse fabricates near-identical relatives.
# Below the gate we publish an empty, honest result rather than noise.
MIN_DEPTH = 0.3
try:
    _qc = json.load(open(os.environ['PUB_DIR'] + '/qc_result.json'))
    _depth = float(_qc.get('genome_mean_depth') or 0)
except Exception:
    _depth = None
if _depth is not None and _depth < MIN_DEPTH:
    out = {
        'n_reference_dogs': 0, 'n_sites_used': 0, 'matches': [], 'n_matches': 0,
        'suppressed': True,
        'summary': ('Relative matching is not reported for this sample: sequencing depth '
                    '({:.1f}x) is below the {}x minimum at which kinship estimates are '
                    'reliable for imputed genotypes.').format(_depth, MIN_DEPTH),
        'method': 'Suppressed by depth gate (calibrated on downsampled truth data).',
    }
    with open(os.environ['PUB_DIR'] + '/relatives_result.json', 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=2)
    print('relatives_result.json: suppressed (depth {}x < {}x)'.format(_depth, MIN_DEPTH))
    raise SystemExit(0)

ref_dir = os.environ['REL_REF']
R = np.load(ref_dir + '/geno.npy')                       # sites x refs, int8, -1 = missing
meta = json.load(gzip.open(ref_dir + '/meta.json.gz', 'rt'))
keys = {}
with open(ref_dir + '/keys.tsv', encoding='utf-8') as f:
    for i, line in enumerate(f):
        keys[tuple(line.rstrip('\n').split('\t'))] = i

q = np.full(R.shape[0], -1, dtype=np.int8)
for line in open(os.environ['REL_DS'], encoding='utf-8'):
    p = line.rstrip('\n').split('\t')
    i = keys.get((p[0], p[1], p[2], p[3]))
    if i is None:
        continue
    ds = float(p[4])
    q[i] = 0 if ds < 0.5 else (1 if ds < 1.5 else 2)

use = q >= 0
Rs, qs = R[use], q[use]
valid = Rs >= 0                                           # per-ref non-missing mask
het_rows, homA_rows, homB_rows = qs == 1, qs == 0, qs == 2
Nhh   = (Rs[het_rows] == 1).sum(axis=0)
Nopp  = (Rs[homA_rows] == 2).sum(axis=0) + (Rs[homB_rows] == 0).sum(axis=0)
nhet_r = (Rs == 1).sum(axis=0)
nhet_q = valid[het_rows].sum(axis=0)                      # query hets over each ref's sites
denom = nhet_q + nhet_r
phi = np.where(denom > 0, (Nhh - 2.0 * Nopp) / np.maximum(denom, 1), -1.0)

t = meta['thresholds']
def category(v):
    # The 'distant' tier (0.045-0.088) is deliberately NOT reported: pilot runs
    # showed a recurring artifact trio of high-heterozygosity reference dogs
    # polluting that band even for 1x queries. Second degree and closer only.
    if v >= t['self']: return 'same_dog'
    if v >= t['first_degree']: return 'first_degree'
    if v >= t['second_degree']: return 'second_degree'
    return None

# Reference sources as owners see them. Dog Aging Project dogs joined the
# reference on 2026-11-09 (relatives/add_dap.py); like the other sources they
# are shown by breed, weight and relationship only, never by identifier.
SOURCE_NAMES = {'dog10k': 'Dog10K research panel', 'dap': 'US pet-dog research cohort'}
sample_name = os.environ.get('SAMPLE', '').lower()
# A match must also stand out from this dog's own background: its 20th-highest
# kinship over the whole reference (self-level values excluded). First-cross
# "designer" dogs of inbred breeds (Cavalier, Bernese, Bichon x Poodle) sit at
# 0.10-0.13 against dozens of unrelated dogs of the same cross, only 0.01-0.05
# above their background, while every validated relative (Saluki sibs, Greyhound
# littermates, French Bulldog parent/offspring) stands 0.16-0.3 above it
# (relatives/background_rule.py, 2026-11-09).
BG_RANK, BG_MARGIN = 20, 0.06
_bgv = np.sort(phi[phi < t['self']])[::-1]
background = float(_bgv[BG_RANK - 1]) if len(_bgv) >= BG_RANK else -1.0
matches = []
for j in np.argsort(phi)[::-1]:
    cat = category(float(phi[j]))
    if cat is None or len(matches) >= 10:
        break
    s = meta['samples'][j]
    # Reference dogs that ARE this sample are not a finding — skip the self
    # row by id, AND (user decision 2026-09-01) skip anything at self-level
    # kinship: a duplicate kit of the same dog listed as a "relative" is
    # confusing, and phi >= 0.45 is genetically the same dog regardless of id.
    if s['id'].lower() == sample_name or cat == 'same_dog':
        continue
    if float(phi[j]) - background < BG_MARGIN:
        continue
    # Privacy: reference-dog identifiers never reach the report — only breed,
    # source and relationship tier. Panel dogs are public research data.
    entry = {
        'kinship': round(float(phi[j]), 3),
        'category': cat,
        'breed': s['label'],
        'source': SOURCE_NAMES.get(s['source'], 'ProsperK9 reference cohort'),
    }
    # Reference dogs processed through the full pipeline carry their own
    # report-derived descriptors — still anonymous, but far more vivid than a
    # bare breed label ("a 24 kg black Labrador Retriever").
    if s.get('weight_kg'): entry['weight_kg'] = s['weight_kg']
    if s.get('coat'): entry['coat'] = s['coat']
    matches.append(entry)

out = {
    'n_reference_dogs': len(meta['samples']),
    'n_sites_used': int(use.sum()),
    'matches': matches,
    'n_matches': len(matches),
    'summary': ('No relatives detected among the reference dogs.' if not matches else
                '{} match(es) at third-degree kinship or closer.'.format(len(matches))),
    'thresholds': t,
    'background_kinship': round(background, 3),
    'background_margin': BG_MARGIN,
    'method': meta['method'] + ' Same-breed background stays below the second-degree '
              'threshold, and each match must also stand 0.06 above this dog\'s own background kinship '
              '(its 20th-highest value), so shared breed mix alone is not reported as a relative.',
}
with open(os.environ['PUB_DIR'] + '/relatives_result.json', 'w', encoding='utf-8') as f:
    json.dump(out, f, indent=2)
top = matches[0] if matches else None
print('relatives_result.json: {} matches{}'.format(
    len(matches), '' if not top else '; top {} {} ({})'.format(top['kinship'], top['category'], top['breed'])))
PYEOF

# ── 9c: Local ancestry (chromosome painting) ───────────────
# Two-step ancestry: the stage-9 lasso picks the candidate breeds and the
# prior; a diploid HMM on the SAME breed allele frequencies then assigns
# ancestry along the genome from the dosages already queried for 9b. The
# genome-wide mean of the local posteriors REPLACES breed_composition in
# breed_result.json (the lasso estimate is kept as breed_composition_global)
# — user decision 2026-09-11. FLARE was tried first and rejected by simulation
# (see analysis/local_ancestry/). Seconds per dog; no depth gate needed —
# proportions held to 0.25x on the cosmo3 downsample series.
log "=== Stage 9c: Local ancestry HMM (chromosome painting) ==="
if [[ -s "$REL_DS" ]]; then
    BREED_PANEL="$BREED_PANEL" "$DATA_PYTHON" "$D/analysis/local_ancestry/lai_hmm.py" \
        "$REL_DS" "$PUB/breed_result.json" "$OUT/local_ancestry" --ds \
        --panel "$BREED_PANEL" --write-breed-result \
      && cp "$OUT/local_ancestry.lai.json" "$PUB/local_ancestry.json" \
      && log "  local_ancestry.json written; breed_composition now from the HMM" \
      || log "  WARNING: local ancestry failed — breed_result.json left as the global estimate"
else
    log "  no dosage file ($REL_DS) — local ancestry skipped"
fi

# ── 9d: Paternal line (Y haplogroup) ───────────────────────
# Only when the alignment reference carries chrY (canFam4_plusY.fa =
# canFam4 + KP081776.1; the Y-enabled pipeline for new samples, 2026-09-12).
# Females get 'not applicable'; the Y/autosome coverage ratio is recorded as
# a second, independent sex signal.
if grep -q $'^chrY\t' "$FASTA.fai" 2>/dev/null; then
    log "=== Stage 9d: Paternal line (Y haplogroup, Oetjens 2018 tree) ==="
    Y_SEX=$("$DATA_PYTHON" -c "import json;print(json.load(open('$PUB/coverage_1mb.json')).get('_meta',{}).get('predicted_sex','unknown'))" 2>/dev/null || echo unknown)
    Y_AUTO=$("$DATA_PYTHON" -c "import json;print(json.load(open('$PUB/qc_result.json')).get('genome_mean_depth',0))" 2>/dev/null || echo 0)
    "$DATA_PYTHON" "$D/analysis/y_haplogroup/y_haplogroup.py" "$OUT/markdup.bam" "$REF_JSON/y_tree_oetjens2018.tsv" \
        "$PUB/y_result.json" --auto-depth "$Y_AUTO" --sex "$Y_SEX" \
      || log "  WARNING: Y haplogroup stage failed"
    # Y reads settle the sex chromosomes (XXY, X0); if they change the dog's sex,
    # the paternal line is called again with the corrected sex.
    if [[ -s "$PUB/y_result.json" ]]; then
        "$DATA_PYTHON" "$D/analysis/sex_karyotype/sex_karyotype.py" "$PUB" --y "$PUB/y_result.json" \
          || log "  WARNING: sex karyotype (with Y) failed"
        Y_SEX2=$("$DATA_PYTHON" -c "import json;print(json.load(open('$PUB/coverage_1mb.json')).get('_meta',{}).get('predicted_sex','unknown'))" 2>/dev/null || echo unknown)
        if [[ "$Y_SEX2" != "$Y_SEX" ]]; then
            log "  sex revised by Y reads: $Y_SEX -> $Y_SEX2; re-calling the paternal line"
            "$DATA_PYTHON" "$D/analysis/y_haplogroup/y_haplogroup.py" "$OUT/markdup.bam" "$REF_JSON/y_tree_oetjens2018.tsv" \
                "$PUB/y_result.json" --auto-depth "$Y_AUTO" --sex "$Y_SEX2" \
              || log "  WARNING: Y haplogroup re-call failed"
        fi
    fi
else
    log "  (stage 9d skipped: reference has no chrY)"
fi

fi # end stage 9

if (( FROM_STAGE <= 10 && TO_STAGE >= 10 )); then
# ── Stage 10: Functional annotation (SnpEff) ────────────────
log "=== Stage 10: SnpEff annotation ==="
ANN_DIR="$OUT/snpeff"
mkdir -p "$ANN_DIR"

BCFTOOLS_BIN="$ENV_GENOMICS/bin/bcftools"
BGZIP_BIN="$ENV_GENOMICS/bin/bgzip"
# The imputed BCF carries exactly the Dog10K panel sites, so their snpEff annotation is the same for every dog: it is
# computed once (cluster/dog10k_annotate.sh: same snpEff, database and -canon; reference_panel/dog10k_ann) and
# copied in by position and alleles, which gives the same annotated VCF without a per-dog snpEff run.
SNPEFF_ANN_REF="${SNPEFF_ANN_REF:-$D/reference_panel/dog10k_ann/dog10k_sites.ann.bcf}"
if [[ -s "$SNPEFF_ANN_REF" && -s "$SNPEFF_ANN_REF.csi" ]]; then
log "SnpEff: precomputed Dog10K panel annotation ($SNPEFF_ANN_REF)"
"$BCFTOOLS_BIN" annotate -a "$SNPEFF_ANN_REF" -c INFO/ANN,INFO/LOF,INFO/NMD -Ov "$IMPUTED_BCF" 2>"$ANN_DIR/snpeff.log" \
  | "$BGZIP_BIN" -c > "$ANN_DIR/${DOG_LOWER}_annotated.vcf.gz"
else
# snpEff wrapper (conda python script) needs python + java in PATH
# openjdk lands in lib/jvm/bin on macOS conda but bin/ on Linux conda — check
# both inside the pinned env before falling back to whatever is on PATH.
SNPEFF_JAVA="$(find "$ENV_GENOMICS/lib/jvm/bin" -name java 2>/dev/null | head -1 || true)"
[ -z "$SNPEFF_JAVA" ] && [ -x "$ENV_GENOMICS/bin/java" ] && SNPEFF_JAVA="$ENV_GENOMICS/bin/java"
[ -z "$SNPEFF_JAVA" ] && SNPEFF_JAVA="$(command -v java 2>/dev/null || true)"
[ -z "$SNPEFF_JAVA" ] && die "java not found — required for SnpEff"
export PATH="$ENV_GENOMICS/bin:$(dirname "$SNPEFF_JAVA"):$PATH"
log "Java: $SNPEFF_JAVA"

# SnpEff works directly with BCF/VCF; no chr-prefix stripping needed.
# -canon: use only canonical transcripts (one effect per variant)
# -noStats: skip the HTML/CSV summary report (faster)
# -noLog: suppress usage reporting
# SnpEff cannot read BCF; pipe bcftools view to convert on the fly
# Use explicit paths to avoid $MM env-prefix issues with PATH inheritance
SNPEFF_BIN="$ENV_GENOMICS/bin/snpEff"
"$BCFTOOLS_BIN" view "$IMPUTED_BCF" \
  | "$SNPEFF_BIN" ann \
      -canon \
      -noStats \
      -noLog \
      -v \
      "$SNPEFF_DB" \
      2>"$ANN_DIR/snpeff.log" \
  | "$BGZIP_BIN" -c > "$ANN_DIR/${DOG_LOWER}_annotated.vcf.gz"
fi
"$BCFTOOLS_BIN" index -t "$ANN_DIR/${DOG_LOWER}_annotated.vcf.gz"
log "SnpEff done: $(wc -l < $ANN_DIR/snpeff.log) log lines"

# ── Rebuild cnv_genes.json genome-wide for this sample ──
# Stage 6 uses a static reference cnv_genes.json that only covers chromosomes
# with CNVs in the reference dog. Gene spans come from the lifted canFam4 table
# ($REF_JSON/genes_canFam4.json); the snpEff ANN field supplies only each gene's
# biotype, matched by gene name (Ensembl IDs in the table have no RefSeq
# counterpart and stay 'unknown'). No exon-level overlap is claimed: the table
# carries no exons.
log "  Rebuilding cnv_genes.json from the canFam4 gene table…"
"$DATA_PYTHON" - << PYEOF
import gzip, json, re
from collections import defaultdict

ANN_VCF  = "$ANN_DIR/${DOG_LOWER}_annotated.vcf.gz"
CNV_JSON = "$PUB/cnv_homdel.json"
PUB      = "$PUB"

biotype = {}
with gzip.open(ANN_VCF, 'rt') as f:
    for line in f:
        if line.startswith('#'): continue
        m = re.search(r'ANN=([^;\t]+)', line)
        if not m: continue
        for ann in m.group(1).split(','):
            parts = ann.split('|')
            if len(parts) >= 8 and parts[3] and parts[7]:
                biotype.setdefault(parts[3], parts[7])

gene_map = defaultdict(list)
for c, items in json.load(open("$REF_JSON/genes_canFam4.json")).items():
    for g in items:
        gene_map[c].append({'gene_id': g['name'], 'name': g['name'],
                            'start': g['start'], 'end': g['end'], 'strand': '+',
                            'biotype': biotype.get(g['name'], 'unknown'),
                            'exons': [], 'cds': []})
print(f"cnv_genes.json: {sum(len(v) for v in gene_map.values())} genes across {len(gene_map)} chromosomes")
with open(f'{PUB}/cnv_genes.json', 'w') as f:
    json.dump(gene_map, f)

with open(CNV_JSON) as f:
    cnv = json.load(f)

def find_genes(chrom, start, end):
    chrom_num = chrom.replace('chr', '')
    disrupted, details = [], []
    for g in gene_map.get(chrom_num, []):
        if g['end'] < start or g['start'] > end: continue
        ov = 'full' if g['start'] >= start and g['end'] <= end else 'partial'
        disrupted.append(g['name'])
        details.append({'gene': g['name'], 'biotype': g['biotype'],
                        'chrom': chrom, 'start': g['start'], 'end': g['end'],
                        'overlap': ov})
    return disrupted, details

all_disrupted = {}
for r in cnv.get('regions', []):
    genes, dets = find_genes(r['chrom'], r['start'], r['end'])
    r['disrupted_genes'] = genes
    r['disrupted_gene_details'] = dets
    for d in dets:
        all_disrupted[d['gene']] = d

cnv['disrupted_genes'] = list(all_disrupted.values())
cnv['summary']['unique_genes'] = len(all_disrupted)
with open(CNV_JSON, 'w') as f:
    json.dump(cnv, f, indent=2)
print(f"cnv_homdel.json re-annotated: {len(all_disrupted)} disrupted genes")
for r in cnv.get('regions', []):
    print(f"  {r['chrom']}:{r['start']}-{r['end']} → "
          + ", ".join(f"{d['gene']} ({d['overlap']})" for d in r['disrupted_gene_details']))
PYEOF

# Parse SnpEff ANN field → functional_variants.json
"$DATA_PYTHON" "$D/analysis/snpeff/functional_variants.py" "$ANN_DIR/${DOG_LOWER}_annotated.vcf.gz" "$IMPUTED_BCF" "$PUB" "$SNPEFF_DB"
fi # end stage 10

if (( FROM_STAGE <= 11 && TO_STAGE >= 11 )); then
# ── Stage 11: PRS from imputed dosages ──────────────────────
log "=== Stage 11: PRS (imputed Parker dosages) ==="
"$DATA_PYTHON" - << PYEOF
import subprocess, numpy as np, json, csv, io, tempfile, os, gzip

BCF      = "$IMPUTED_BCF"
BIM      = "$PARKER_BIM"
FAM      = "$PARKER_FAM"
BED      = "$PARKER_BED"
PUB      = "$PUB"
REF_PRS  = "$REF_JSON/prs_reference.json"

# ── Parker breed code → AKC breed name (plural form used by kkakey/dog_traits_AKC) ──
PARKER_TO_AKC = {
    # Breed names match kkakey/dog_traits_AKC exactly (AKC uses "Retrievers (X)" etc.)
    'ACKR':'American Cocker Spaniels','AFGH':'Afghan Hounds','AIRT':'Airedale Terriers',
    'AKIT':'Akitas','AMAL':'Alaskan Malamutes','AMST':'American Staffordshire Terriers',
    'AHRT':'American Hairless Terriers','ANAT':'Anatolian Shepherd Dogs',
    'AESK':'American Eskimo Dogs','AUCD':'Australian Cattle Dogs',
    'AUST':'Australian Terriers','AUSS':'Australian Shepherds',
    'AZWK_Mali':'Azawakhs','BASS':'Basset Hounds','BEAG':'Beagles',
    'BEDT':'Bedlington Terriers','BELS':'Belgian Sheepdogs','BELM':'Belgian Malinois',
    'TURV':'Belgian Tervuren','BELT':'Belgian Tervuren','BERD':'Bergamasco Sheepdogs',
    'BPIC':'Berger Picards',
    'BMAL':'Bernese Mountain Dogs','BMD':'Bernese Mountain Dogs',
    'BICH':'Bichons Frises','BLDH':'Bloodhounds',
    'BOER':'Boerboels','BORD':'Border Collies',
    'BORT':'Border Terriers','BORZ':'Borzois',
    'BOST':'Boston Terriers','BOUV':'Bouviers des Flandres',
    'BOX':'Boxers','BRIA':'Briards',
    'BRIT':'Brittanys','BRTR':'Brittanys','BRUS':'Brussels Griffons',
    'BSJI':'Basenjis',
    'BULD':'Bulldogs','BULM':'Bullmastiffs','BULT':'Bull Terriers',
    'MBLT':'Miniature Bull Terriers','CAIR':'Cairn Terriers',
    'CANE':'Cane Corso','CANE_Italy':'Cane Corso',
    'CARD':'Cardigan Welsh Corgis',
    'CKCS':'Cavalier King Charles Spaniels','CCRT':'Retrievers (Curly-Coated)',
    'CHIH':'Chihuahuas',
    'CHIN':'Japanese Chin','CRES':'Chinese Crested','CHOW':'Chow Chows',
    'COOK':'Spaniels (Cocker)',
    'ESSP':'Spaniels (English Springer)',
    'COLL':'Collies','SSHP':'Shetland Sheepdogs',
    'COTO':'Coton de Tulear','DACH':'Dachshunds','DALM':'Dalmatians',
    'DANE':'Great Danes','DDBX':'Dogues de Bordeaux',
    'DEER':'Scottish Deerhounds','DOBP':'Doberman Pinschers',
    'ECKR':'English Cocker Spaniels','ESET':'Setters (English)',
    'FBUL':'French Bulldogs','FCR':'Retrievers (Flat-Coated)',
    'FIEL':'Spaniels (Field)','FINS':'Finnish Spitz',
    'WFOX':'Fox Terriers (Wire)',
    'GSD':'German Shepherd Dogs',
    'GSHP':'Pointers (German Shorthaired)','GSNZ':'Giant Schnauzers',
    'GOLD':'Retrievers (Golden)','GORD':'Setters (Gordon)',
    'GREY':'Greyhounds','GREE':'Greyhounds','GLEN':'Glen of Imaal Terriers',
    'GPYR':'Great Pyrenees','GSMD':'Greater Swiss Mountain Dogs',
    'GWHP':'Pointers (German Wirehaired)','HAVA':'Havanese',
    'HUSK':'Siberian Huskies','IBIZ':'Ibizan Hounds',
    'ICES':'Icelandic Sheepdogs','ISET':'Setters (Irish)',
    'IRIT':'Irish Terriers',
    'IWSP':'Spaniels (Irish Water)','IWOF':'Irish Wolfhounds','ITGY':'Italian Greyhounds',
    'JACK':'Russell Terriers',
    'KEES':'Keeshonden',
    'KERY':'Kerry Blue Terriers','KOMO':'Komondorok',
    'KUVZ':'Kuvaszok',
    'LAB':'Retrievers (Labrador)',
    'LHSA':'Lhasa Apsos',
    'LEON':'Leonbergers','MALT':'Maltese','MAST':'Mastiffs',
    'MPOO':'Poodles','MSNZ':'Miniature Schnauzers',
    'MPIN':'Miniature Pinschers',
    'NEAP':'Neapolitan Mastiffs','NEWF':'Newfoundlands',
    'NORF':'Norfolk Terriers',
    'NSDT':'Retrievers (Nova Scotia Duck Tolling)',
    'OES':'Old English Sheepdogs',
    'OTTR':'Otterhounds','PAPI':'Papillons',
    'PARS':'Parson Russell Terriers',
    'PBGV':'Petits Bassets Griffons Vendeens',
    'PEKE':'Pekingese','PEMB':'Pembroke Welsh Corgis',
    'PHAR':'Pharaoh Hounds',
    'SPOO':'Poodles','TPOO':'Poodles',
    'PTWD':'Portuguese Water Dogs',
    'POM':'Pomeranians','PUG':'Pugs','PULI':'Pulik','PUMI':'Pumik',
    'RATT':'Rat Terriers','RHOD':'Rhodesian Ridgebacks',
    'ROTT':'Rottweilers',
    'SALU':'Salukis','SALU_ArabPen':'Salukis','SALU_CentAsia':'Salukis','SALU_Tribal':'Salukis',
    'SAMO':'Samoyeds',
    'SCOT':'Scottish Terriers','SCWT':'Soft Coated Wheaten Terriers',
    'SHAR':'Chinese Shar-Pei',
    'SHIB':'Shiba Inu','SHIH':'Shih Tzu','SILK':'Silky Terriers',
    'SKIP':'Skye Terriers','SLOU_NAfrica':'Sloughis','SPIN':'Spinoni Italiani',
    'SSNZ':'Standard Schnauzers','STAF':'Staffordshire Bull Terriers',
    'TIBS':'Tibetan Spaniels','TIBT':'Tibetan Terriers',
    'TIBM':'Tibetan Mastiffs','TIBM_China':'Tibetan Mastiffs',
    'TYFX':'Fox Terriers (Smooth)',
    'YORK':'Yorkshire Terriers','VIZS':'Vizslas',
    'SVAL':'Swedish Vallhunds',
    'WEIM':'Weimaraners','WHWT':'West Highland White Terriers',
    'WELS':'Spaniels (Welsh Springer)',
    'WHIP':'Whippets','WHPG':'Wirehaired Pointing Griffons',
    'XOLO':'Xoloitzcuintli','MXOL':'Xoloitzcuintli',
}

TRAIT_COLS = [
    'Affectionate With Family','Good With Young Children','Good With Other Dogs',
    'Shedding Level','Coat Grooming Frequency','Drooling Level',
    'Openness To Strangers','Playfulness Level','Watchdog/Protective Nature',
    'Adaptability Level','Trainability Level','Energy Level',
    'Barking Level','Mental Stimulation Needs',
]

# ── Fetch AKC trait data ──────────────────────────────────────────────────
print("Fetching AKC trait data...")
r = subprocess.run(['curl', '-sL',
    'https://raw.githubusercontent.com/kkakey/dog_traits_AKC/main/data/breed_traits.csv'],
    capture_output=True, text=True)
akc_rows = list(csv.DictReader(io.StringIO(r.stdout)))
akc_by_breed = {row['Breed'].strip().replace('\xa0',' '): row for row in akc_rows}
TRAIT_COLS = [c for c in TRAIT_COLS if c in next(iter(akc_by_breed.values()))]
print(f"  {len(akc_by_breed)} AKC breeds, {len(TRAIT_COLS)} trait columns")

# ── Parker panel ──────────────────────────────────────────────────────────
breeds_fam = []
with open(FAM) as f:
    for line in f:
        breeds_fam.append(line.split()[0])
breeds_fam = np.array(breeds_fam)
n_ref = len(breeds_fam)

parker_snps = []
with open(BIM) as f:
    for line in f:
        p = line.strip().split()
        parker_snps.append({'chrom': p[0], 'pos': int(p[3]), 'a1': p[4], 'a2': p[5]})
n_snps = len(parker_snps)
print(f"Parker: {n_snps} SNPs, {n_ref} samples ({len(np.unique(breeds_fam))} breeds)")

def load_bed(bed_path, n_samples, n_snps):
    with open(bed_path, 'rb') as f:
        magic = f.read(3)
        assert magic == b'\x6c\x1b\x01', "Invalid BED file"
        bps = (n_samples + 3) // 4
        G = np.zeros((n_snps, n_samples), dtype=np.float32)
        for i in range(n_snps):
            rb = np.frombuffer(f.read(bps), dtype=np.uint8)
            for j in range(n_samples):
                g = (rb[j // 4] >> ((j % 4) * 2)) & 0x03
                G[i, j] = [0, np.nan, 1, 2][g]
    return G

print("Loading Parker BED...")
G_ref = load_bed(BED, n_ref, n_snps)

# ── Imputed dosages at Parker positions ───────────────────────────────────
print("Extracting imputed dosages at Parker SNP positions...")
_bed = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
for s in parker_snps:
    _bed.write(f"chr{s['chrom']}\t{s['pos']-1}\t{s['pos']}\n")
_bed.close()
result = subprocess.run(
    ['bcftools', 'query', '-R', _bed.name, '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GP]\n', BCF],
    capture_output=True, text=True)
os.unlink(_bed.name)

# Build position index for fast lookup
pos_index = {(s['chrom'], s['pos']): i for i, s in enumerate(parker_snps)}

# Orient dosages to Parker A2 convention (copies of A2 to match BED encoding)
sample_dosage = np.full(n_snps, np.nan)
genotyped = 0
for line in result.stdout.strip().split('\n'):
    if not line: continue
    parts = line.split('\t')
    if len(parts) < 5: continue
    chrom = parts[0].replace('chr', ''); pos = int(parts[1])
    ref, alt = parts[2], parts[3]
    idx = pos_index.get((chrom, pos))
    if idx is None: continue
    s = parker_snps[idx]
    if ref not in (s['a1'], s['a2']) or alt not in (s['a1'], s['a2']): continue
    try:
        gp = [float(x) for x in parts[4].split(',')]
        if len(gp) < 3: continue
        # Need E[copies of A2] to match Parker BED encoding
        if alt == s['a2']:
            sample_dosage[idx] = gp[1] + 2.0 * gp[2]
        else:  # alt == a1, ref == a2
            sample_dosage[idx] = 2.0 * gp[0] + gp[1]
        genotyped += 1
    except: pass

print(f"  {genotyped}/{n_snps} Parker SNPs covered (allele-oriented)")

# ── LD pruning from valid SNPs only + NaN fill ───────────────────────────
valid_all  = np.where(~np.isnan(sample_dosage))[0]
prune_idx  = valid_all[::5]           # every 5th valid SNP
valid_snps = np.ones(len(prune_idx), dtype=bool)  # all pruned are valid by construction

G_sub_raw = G_ref[prune_idx, :]
row_means  = np.nanmean(G_sub_raw, axis=1, keepdims=True)
G_sub      = np.where(np.isnan(G_sub_raw), row_means, G_sub_raw)
s_sub      = sample_dosage[prune_idx]
print(f"  LD-pruned valid SNPs: {len(prune_idx)}")

# ── Ridge-regularized GWAS PRS ────────────────────────────────────────────
def compute_prs_ridge(breed_scores_by_code, G_sub, s_sub, breeds, lambda_frac=0.1):
    y = np.array([breed_scores_by_code.get(b, np.nan) for b in breeds])
    valid = ~np.isnan(y)
    if valid.sum() < 30: return np.nan, np.nan
    y_v = y[valid]; G_v = G_sub[:, valid]
    G_c = G_v - G_v.mean(axis=1, keepdims=True)
    y_c = y_v - y_v.mean()
    var_j = np.sum(G_c**2, axis=1)
    beta  = np.dot(G_c, y_c) / (var_j + lambda_frac * var_j.mean())
    prs_raw = np.dot(beta, s_sub)
    prs_ref = np.dot(G_sub.T, beta)
    prs_ref_v = prs_ref[valid]
    prs_z = (prs_raw - prs_ref_v.mean()) / (prs_ref_v.std() + 1e-8)
    percentile = float(np.mean(prs_ref_v <= prs_raw) * 100)
    return prs_z, percentile

# ── LMM betas (GEMMA) for the benchmarked traits ──────────────────────────
# Replaces on-the-fly marginal-ridge GWAS for the 14 AKC behaviour traits and
# height/weight. Benchmarked 2026-08-16, 5-fold breed-blocked CV on held-out
# breeds: LMM betas beat the ridge on 12-13/16 traits — the ridge's
# structure-confounded betas lost even on purebreds.
# DENSE (all ~131k SNPs, no p-cut): sparse CV-chosen cuts optimised
# breed-level ranking but were brittle for individual mixed-breed dogs
# (58-SNP weight score predicted a 13.6 kg dog at 44.6 kg; dense: 17.0 kg).
# Dense loses almost nothing at breed level (mean r 0.437 vs 0.444).
# Artifact: analysis/prs_lmm/ (GEMMA -lmm, GRM + genotype-source covariate,
# merged Parker+Dog10K panel; shared site table + per-trait beta vectors).
with gzip.open("$REF_JSON/prs_lmm_betas.json.gz", 'rt') as _f:
    LMM = json.load(_f)
LMM_SITES = LMM['sites']   # [chrom, pos, effect_allele, other_allele, panel_af]

# One BCF query for every artifact site, GP -> E[alt copies].
_bedf = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
for _sn in LMM_SITES:
    _bedf.write(f"{_sn[0]}\t{_sn[1]-1}\t{_sn[1]}\n")
_bedf.close()
_q = subprocess.run(['bcftools', 'query', '-R', _bedf.name,
                     '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GP]\n', BCF],
                    capture_output=True, text=True)
lmm_dose = {}
for _line in _q.stdout.splitlines():
    _f2 = _line.split('\t')
    if len(_f2) != 5: continue
    _gp = _f2[4].split(',')
    if len(_gp) != 3: continue
    try:
        _g = [float(x) for x in _gp]
    except ValueError:
        continue
    lmm_dose[(_f2[0], int(_f2[1]))] = (_f2[2], _f2[3], _g[1] + 2.0*_g[2])
print(f"LMM artifact: {len(LMM['traits'])} traits, {len(LMM_SITES)} sites, "
      f"{len(lmm_dose)} imputed in this dog")

# Precompute each site's dosage of its EFFECT allele once (shared site table,
# so this is trait-independent); None where the dog has no imputed genotype
# or the imputed alleles don't match the panel's.
_lmm_ea_dose = []
for _sn in LMM_SITES:
    _hit = lmm_dose.get((_sn[0], _sn[1]))
    if _hit and {_sn[2], _sn[3]} == {_hit[0], _hit[1]}:
        _lmm_ea_dose.append(_hit[2] if _sn[2] == _hit[1] else 2.0 - _hit[2])
    else:
        _lmm_ea_dose.append(None)

def compute_prs_lmm(tinfo):
    """Dense PRS from stored GEMMA betas; z and percentile against the stored
    reference distribution. Sites this dog cannot be imputed at contribute
    their panel-mean (beta * 2af), which keeps the dog's raw score on the
    same scale as ref_prs_sorted."""
    prs, matched = 0.0, 0
    for _sn, d, beta in zip(LMM_SITES, _lmm_ea_dose, tinfo['beta']):
        if beta == 0.0:
            continue
        if d is None:
            d = 2.0 * _sn[4]
        else:
            matched += 1
        prs += beta * d
    ref = tinfo['ref_prs_sorted']
    mu, sd = float(np.mean(ref)), float(np.std(ref)) + 1e-8
    z = (prs - mu) / sd
    pct = float(np.searchsorted(ref, prs) / len(ref) * 100)
    return z, pct, matched

# ── Compute per trait ─────────────────────────────────────────────────────
print("Computing PRS per trait (GEMMA LMM betas):")
traits_out = {}
for trait in TRAIT_COLS:
    tinfo = LMM['traits'].get(trait)
    if not tinfo: continue
    prs_z, pct, matched = compute_prs_lmm(tinfo)
    predicted = float(np.clip(tinfo['truth_mean'] + prs_z * tinfo['truth_sd'], 1, 5))
    traits_out[trait] = {
        'prs_z': round(float(prs_z), 3),
        'percentile': round(float(pct), 1),
        'predicted_score': round(predicted, 2),
        'n_ref_samples': int(LMM['meta']['n_dogs']),
        'n_snps': tinfo['n_snps'],
        'snps_matched': matched,
        'cv_r': tinfo['cv_r'],
        'description': f'LMM-PRS prediction for {trait.lower()}',
    }
    print(f"  {trait}: z={prs_z:.3f}, pct={pct:.1f}, pred={predicted:.2f} "
          f"({matched}/{tinfo['n_snps']} snps)")

# Carry heritability annotations from cosmo reference result
with open(REF_PRS) as f:
    ref_prs = json.load(f)
for t, v in traits_out.items():
    ref = ref_prs['traits'].get(t) or {}
    if ref.get('heritability'): v['heritability'] = ref['heritability']

# ── Physical traits PRS ───────────────────────────────────────────────────
print("Computing physical trait PRS...")

BREED_HEIGHT_CM = {
    'Afghan Hounds':68,'Airedale Terriers':58,'Akitas':65,'Alaskan Malamutes':61,
    'Australian Cattle Dogs':47,'Australian Shepherds':52,'Basenjis':42,
    'Basset Hounds':33,'Beagles':34,'Bearded Collies':53,'Belgian Malinois':60,
    'Belgian Sheepdogs':61,'Belgian Tervuren':61,'Bernese Mountain Dogs':64,
    'Bichons Frises':28,'Bloodhounds':62,'Border Collies':51,'Border Terriers':33,
    'Borzois':71,'Boston Terriers':38,'Bouviers des Flandres':64,'Boxers':58,
    'Briards':63,'Brittanys':50,'Bulldogs':38,'Bullmastiffs':66,'Cairn Terriers':28,
    'Cane Corso':66,'Cardigan Welsh Corgis':30,'Cavalier King Charles Spaniels':31,
    'Retrievers (Chesapeake Bay)':60,'Chihuahuas':18,'Chinese Crested':30,
    'Chinese Shar-Pei':48,'Chow Chows':48,'Spaniels (Cocker)':37,'Collies':61,
    'Retrievers (Curly-Coated)':65,'Dalmatians':56,'Doberman Pinschers':66,
    'Dogues de Bordeaux':63,'Spaniels (English Cocker)':40,'Setters (English)':63,
    'Spaniels (English Springer)':50,'Retrievers (Flat-Coated)':60,'French Bulldogs':30,
    'German Shepherd Dogs':62,'Pointers (German Shorthaired)':60,
    'Pointers (German Wirehaired)':63,'Retrievers (Golden)':58,'Setters (Gordon)':65,
    'Great Danes':79,'Great Pyrenees':71,'Greater Swiss Mountain Dogs':67,
    'Greyhounds':70,'Havanese':23,'Ibizan Hounds':60,'Setters (Irish)':67,
    'Irish Terriers':46,'Spaniels (Irish Water)':57,'Irish Wolfhounds':81,
    'Italian Greyhounds':35,'Keeshonden':46,'Kerry Blue Terriers':47,
    'Komondorok':70,'Kuvaszok':70,'Retrievers (Labrador)':57,'Leonbergers':72,
    'Lhasa Apsos':25,'Maltese':23,'Mastiffs':76,'Miniature Bull Terriers':33,
    'Miniature Pinschers':28,'Miniature Schnauzers':32,'Newfoundlands':69,
    'Norwegian Elkhounds':50,'Retrievers (Nova Scotia Duck Tolling)':50,
    'Old English Sheepdogs':56,'Papillons':23,'Parson Russell Terriers':33,
    'Pembroke Welsh Corgis':27,'Pomeranians':18,'Poodles':38,
    'Portuguese Water Dogs':52,'Pugs':30,'Rhodesian Ridgebacks':64,
    'Rottweilers':63,'Russell Terriers':28,'Salukis':66,'Samoyeds':55,
    'Scottish Deerhounds':76,'Shetland Sheepdogs':37,'Shiba Inu':38,'Shih Tzu':25,
    'Siberian Huskies':56,'Silky Terriers':23,'Soft Coated Wheaten Terriers':47,
    'Standard Schnauzers':47,'Tibetan Mastiffs':71,'Tibetan Spaniels':25,
    'Tibetan Terriers':38,'Vizslas':58,'Weimaraners':65,'Spaniels (Welsh Springer)':46,
    'West Highland White Terriers':27,'Whippets':51,'Fox Terriers (Wire)':38,
    'Yorkshire Terriers':18,'Entlebucher Mountain Dogs':50,
}
BREED_WEIGHT_KG = {
    'Afghan Hounds':25,'Airedale Terriers':24,'Akitas':40,'Alaskan Malamutes':38,
    'Australian Cattle Dogs':20,'Australian Shepherds':25,'Basenjis':10,
    'Basset Hounds':22,'Beagles':9,'Bearded Collies':22,'Belgian Malinois':28,
    'Belgian Sheepdogs':28,'Belgian Tervuren':28,'Bernese Mountain Dogs':40,
    'Bichons Frises':5.5,'Bloodhounds':45,'Border Collies':17,'Border Terriers':6,
    'Borzois':35,'Boston Terriers':8,'Bouviers des Flandres':38,'Boxers':30,
    'Briards':35,'Brittanys':16,'Bulldogs':23,'Bullmastiffs':55,'Cairn Terriers':6.5,
    'Cane Corso':50,'Cardigan Welsh Corgis':14,'Cavalier King Charles Spaniels':7,
    'Retrievers (Chesapeake Bay)':30,'Chihuahuas':2.5,'Chinese Crested':5,
    'Chinese Shar-Pei':22,'Chow Chows':28,'Spaniels (Cocker)':12,'Collies':28,
    'Retrievers (Curly-Coated)':32,'Dalmatians':25,'Doberman Pinschers':35,
    'Dogues de Bordeaux':55,'Spaniels (English Cocker)':13,'Setters (English)':28,
    'Spaniels (English Springer)':22,'Retrievers (Flat-Coated)':32,'French Bulldogs':11,
    'German Shepherd Dogs':32,'Pointers (German Shorthaired)':27,
    'Pointers (German Wirehaired)':32,'Retrievers (Golden)':30,'Setters (Gordon)':28,
    'Great Danes':65,'Great Pyrenees':45,'Greater Swiss Mountain Dogs':55,
    'Greyhounds':30,'Havanese':5,'Ibizan Hounds':22,'Setters (Irish)':30,
    'Irish Terriers':12,'Spaniels (Irish Water)':26,'Irish Wolfhounds':55,
    'Italian Greyhounds':4,'Keeshonden':18,'Kerry Blue Terriers':16,
    'Komondorok':50,'Kuvaszok':50,'Retrievers (Labrador)':30,'Leonbergers':55,
    'Lhasa Apsos':6,'Maltese':3,'Mastiffs':90,'Miniature Bull Terriers':11,
    'Miniature Pinschers':4,'Miniature Schnauzers':7,'Newfoundlands':60,
    'Norwegian Elkhounds':22,'Retrievers (Nova Scotia Duck Tolling)':21,
    'Old English Sheepdogs':34,'Papillons':4,'Parson Russell Terriers':6.5,
    'Pembroke Welsh Corgis':12,'Pomeranians':2.5,'Poodles':8,
    'Portuguese Water Dogs':21,'Pugs':8,'Rhodesian Ridgebacks':36,'Rottweilers':48,
    'Russell Terriers':5,'Salukis':23,'Samoyeds':24,'Scottish Deerhounds':45,
    'Shetland Sheepdogs':7,'Shiba Inu':9,'Shih Tzu':6,'Siberian Huskies':22,
    'Silky Terriers':4,'Soft Coated Wheaten Terriers':16,'Standard Schnauzers':17,
    'Tibetan Mastiffs':60,'Tibetan Spaniels':5,'Tibetan Terriers':11,'Vizslas':25,
    'Weimaraners':32,'Spaniels (Welsh Springer)':18,'West Highland White Terriers':8,
    'Whippets':12,'Wirehaired Pointing Griffons':27,'Fox Terriers (Wire)':7.5,
    'Yorkshire Terriers':3,'Entlebucher Mountain Dogs':25,
}
COAT_LEN_ORD = {'Short':1,'Medium':2,'Long':3}

def cont_scores(lookup):
    return {c: lookup[PARKER_TO_AKC[c]] for c in np.unique(breeds_fam)
            if PARKER_TO_AKC.get(c) in lookup}

def ord_scores_phys(col, omap):
    out = {}
    for c in np.unique(breeds_fam):
        akc = PARKER_TO_AKC.get(c)
        if not akc or akc not in akc_by_breed: continue
        v = akc_by_breed[akc].get(col,'').strip().replace('\xa0',' ')
        if v in omap: out[c] = float(omap[v])
    return out

def bin_scores_phys(col, target):
    out = {}
    for c in np.unique(breeds_fam):
        akc = PARKER_TO_AKC.get(c)
        if not akc or akc not in akc_by_breed: continue
        v = akc_by_breed[akc].get(col,'').strip().replace('\xa0',' ')
        if v: out[c] = 1.0 if v == target else 0.0
    return out

phys_traits = {}

# Height — dense GEMMA LMM betas (breed-blocked CV r 0.82 vs 0.71 for the ridge)
_th = LMM['traits'].get('height_cm')
z_h, pct_h, _mh = compute_prs_lmm(_th) if _th else (np.nan, np.nan, 0)
if not np.isnan(z_h):
    mu, sd = _th['truth_mean'], _th['truth_sd']
    pred_h = float(np.clip(mu + z_h * sd, 20, 110))
    phys_traits['height_cm'] = {
        'pred_cm': round(pred_h, 1),
        'prs_z': round(float(z_h), 3),
        'percentile': round(float(pct_h), 1),
        'n_ref_samples': int(len(prune_idx)),
        'description': 'Predicted adult height at withers.',
        'heritability': {'h2': 0.62, 'ci': '0.55–0.69', 'source': 'Hayward 2016 (Nat Gen)'},
    }
    print(f"  Height: {pred_h:.1f}cm (z={z_h:.3f}, pct={pct_h:.1f})")

# Weight — dense GEMMA LMM betas (breed-blocked CV r 0.67 vs 0.58 for the
# ridge at breed level; dense chosen over sparse cuts for individual-dog
# robustness — see the artifact header above)
_tw = LMM['traits'].get('weight_kg')
z_w, pct_w, _mw = compute_prs_lmm(_tw) if _tw else (np.nan, np.nan, 0)
if not np.isnan(z_w):
    mu, sd = _tw['truth_mean'], _tw['truth_sd']
    pred_w = float(np.clip(mu + z_w * sd, 1, 120))
    phys_traits['weight_kg'] = {
        'pred_kg': round(pred_w, 1),
        'pred_lbs': round(pred_w * 2.205, 1),
        'prs_z': round(float(z_w), 3),
        'percentile': round(float(pct_w), 1),
        'n_ref_samples': int(len(prune_idx)),
        'description': 'Predicted adult weight.',
        'heritability': {'h2': 0.60, 'ci': '0.52–0.68', 'source': 'Hayward 2016 (Nat Gen)'},
    }
    print(f"  Weight: {pred_w:.1f}kg / {pred_w*2.205:.1f}lbs (z={z_w:.3f}, pct={pct_w:.1f})")

# ── Weight: breed-composition model x Darwin's Ark size PRS ─────────────────
# History. The dense LMM pred blended with the Darwin's Ark size PRS
# (darwins_ark_blend.json, fit on 94 cohort dogs, claimed r=0.92 / MAE 5.1 kg)
# was re-validated 2026-09-10 on 878 ProsperK9 customers with self-reported
# weights: r=0.63, MAE 8.2 kg, bias +4.1 kg. A third of those dogs were
# puppies weighed at swab time; on the 577 adults (>=1 y) the blend is
# r=0.73, MAE 6.5 kg, bias +0.4 kg, with toy purebreds sometimes floored at
# 1 kg because the DA PRS term is linear in kg.
#
# Current model (analysis/weight_model/fit_weight_model.py, 5x5-fold CV on the
# 577 adults, never in-sample; full comparison table in the model JSON):
#   breed_pred = exp(sum_b p_b * log W_b) over breed_composition_raw, where W_b
#     is a per-breed adult weight fit by box-constrained ridge in log space
#     (each W_b within 1.5x of its prior: AKC breed-standard weight where the
#     label joins, proportion-weighted marginal mean otherwise);
#   pred_kg = exp(a + b*log(breed_pred) + c*da_size_prs + d*male), Huber fit
#     (label noise: 65-77 kg "pit mixes"), so the PRS and sex act
#     multiplicatively. male = 1/0 from the stage-6 X-coverage sex call
#     (coverage_1mb.json _meta.predicted_sex), 0.5 if missing; fitted
#     multiplier x1.17 for males (309 M / 268 F), in line with breed standards.
# CV: r=0.74, MAE 5.6 kg, bias -1.3 kg (median-type predictor) vs the blend's
# 0.73 / 6.5 / +0.4 on the same dogs (paired-bootstrap MAE gain 0.90 kg,
# 95% CI 0.60-1.20; without the sex term 0.76). Bias by actual weight: <8 kg
# +32%, 8-15 +10%, 15-25 +9%, 25-40 -8%, >40 kg -39% (blend:
# +7/+18/+24/+1/-34%); by predicted weight the model is within +-5% below
# 15 kg and -12/-5/+16% above. The residual regression-to-the-mean is what
# r=0.74 implies; the >40 kg shortfall is dominated by self-reported 65-77 kg
# dogs whose ancestry predicts ~28 kg. Adding the LMM prs_z, dense pred,
# height, targeted size loci or Darwin's Ark-trained breed scores as extra
# covariates added no skill; the breed model alone (no PRS) is MAE 5.9 kg.
# Falls back to the old blend if the model JSON or breed_result.json is
# unavailable.
#
# 2026-11-08: weight_breed_model.json is now DAP_breed_sex
# (analysis/weight_model/dap/): the same breed recipe fit on 6,821 genotyped
# Dog Aging Project adults (box 2.0, all 318 v2.3 labels; the customer-trained
# model had no weight for 94 of them), stack on log breed pred + sex only.
# Darwin's Ark PRS dropped (DAP CV MAE 4.11 -> 4.10 kg with it; its stack
# coefficient is absent, so _da_prs no longer moves pred_kg). External test on
# 573 customer adults never used in fitting: r 0.765, MAE 5.30 kg, bias -1.1
# (customer-only refit, honest CV: 0.741 / 5.56). Cornell/Hayward weights
# trained a worse model (MAE 6.08; no age field, compressed breed weights).
if 'weight_kg' in phys_traits:
    with open("$REF_JSON/darwins_ark_blend.json") as _f:
        _DAB = json.load(_f)
    _da_rows = []
    with gzip.open("$REF_JSON/darwins_ark_size_prs.tsv.gz", 'rt') as _f:
        for _line in _f:
            _da_rows.append(_line.split())
    _bedf2 = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
    for _r in _da_rows:
        _bedf2.write(f"{_r[0]}\t{int(_r[1])-1}\t{_r[1]}\n")
    _bedf2.close()
    _q2 = subprocess.run(['bcftools', 'query', '-R', _bedf2.name,
                          '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GP]\n', BCF],
                         capture_output=True, text=True)
    os.unlink(_bedf2.name)
    _da_dose = {}
    for _line in _q2.stdout.splitlines():
        _f2 = _line.split('\t')
        if len(_f2) != 5: continue
        _gp = _f2[4].split(',')
        if len(_gp) != 3: continue
        try:
            _g = [float(x) for x in _gp]
        except ValueError:
            continue
        _da_dose[(_f2[0], _f2[1])] = (_f2[2], _f2[3], _g[1] + 2.0*_g[2])
    _da_prs, _da_matched = 0.0, 0
    for _c, _p, _ea, _oa, _beta, _af in _da_rows:
        _beta, _af = float(_beta), float(_af)
        _hit = _da_dose.get((_c, _p))
        if _hit and {_ea, _oa} == {_hit[0], _hit[1]}:
            _d = _hit[2] if _ea == _hit[1] else 2.0 - _hit[2]
            _da_matched += 1
        else:
            _d = 2.0 * _af
        _da_prs += _beta * _d
    _dense_kg = phys_traits['weight_kg']['pred_kg']
    _blend_kg = float(np.clip(_DAB['intercept']
                              + _DAB['coef_dense_pred_kg'] * _dense_kg
                              + _DAB['coef_da_size_prs'] * _da_prs, 1, 120))
    phys_traits['weight_kg'].update({
        'pred_kg_dense': round(float(_dense_kg), 1),
        'pred_kg_blend': round(_blend_kg, 1),
        'da_size_prs': round(_da_prs, 2),
        'da_sites_matched': f'{_da_matched}/{len(_da_rows)}',
    })
    _wbm, _wcomp = None, []
    try:
        with open("$REF_JSON/weight_breed_model.json") as _f:
            _wbm = json.load(_f)
        with open(f'{PUB}/breed_result.json') as _f:
            _brj_w = json.load(_f)
        _wcomp = [(_r['breed'], float(_r['proportion']))
                  for _r in (_brj_w.get('breed_composition_raw') or _brj_w.get('breed_composition') or [])]
    except Exception as _e:
        print(f"  weight_breed_model unavailable ({_e}); keeping the dense x DA blend")
    if _wbm and _wcomp and sum(p for _, p in _wcomp) > 0:
        _wbw = _wbm['breed_weight']
        _tot = sum(p for _, p in _wcomp)
        _log_bp = sum(p * np.log(max(_wbw.get(b, _wbm['default_kg']), 0.5)) for b, p in _wcomp) / _tot
        _breed_kg = float(np.exp(_log_bp))
        _st = _wbm['stack']
        # sex from the stage-6 X-coverage call; 0.5 (sex-neutral) if missing
        _sex_call, _male = None, 0.5
        try:
            with open(f'{PUB}/coverage_1mb.json') as _f:
                _sex_call = json.load(_f).get('_meta', {}).get('predicted_sex')
            _male = {'male': 1.0, 'female': 0.0}.get(_sex_call, 0.5)
        except Exception:
            pass
        _log_pred = (_st['intercept'] + _st['coef_log_breed_pred'] * _log_bp
                     + _st['covariates'].get('da_size_prs', 0.0) * _da_prs
                     + _st['covariates'].get('male', 0.0) * _male)
        _final_kg = float(np.clip(np.exp(_log_pred), 1, 120))
        _cv = _wbm['cv']['summary'][_wbm['model']]
        _sex_txt = ({'male': 'a male', 'female': 'a female'}.get(_sex_call, 'unknown sex')
                    if 'male' in _st['covariates'] else None)
        _sex_part = (f" and the dog's sex from X-chromosome coverage (this dog: {_sex_txt}; "
                     f"males run x{_st.get('male_multiplier', 1.0):.2f} heavier)" if _sex_txt else '')
        if _wbm.get('training'):
            # DAP-trained model (2026-11-08): external validation on customers
            _w_note = (f"Breed-composition adult-weight model: per-breed weights fit to "
                       f"{_wbm['n_train']:,} adult US pet dogs with owner-reported weights "
                       f"(box-constrained to {_wbm['box']:g}x the AKC breed-standard prior)" + _sex_part
                       + f". Tested on {_cv['n']} ProsperK9 customers' adult dogs that were not used to "
                       f"build it: r={_cv['r']:.2f}, MAE {_cv['mae']:.1f} kg, bias {_cv['bias']:+.1f} kg. "
                       f"The prediction is a typical adult weight for this ancestry and does not see "
                       f"body condition, so individual dogs differ from it by {_cv['mae']:.0f} kg on average.")
        else:
            _w_note = (f"Breed-composition adult-weight model (per-breed weights fit to "
                       f"{_wbm['n_train']} ProsperK9 customer-reported adult weights, "
                       f"box-constrained to 1.5x the AKC breed-standard prior) combined "
                       f"multiplicatively with the Darwin's Ark size PRS (Morrill 2022)" + _sex_part
                       + f". Cross-validated on those {_wbm['n_train']} dogs (never in-sample): "
                       f"r={_cv['r']:.2f}, MAE {_cv['mae']:.1f} kg, bias {_cv['bias']:+.1f} kg; "
                       f"the prediction is a typical adult weight for this ancestry and "
                       f"does not see body condition, so individual dogs differ from it by "
                       f"{_cv['mae']:.0f} kg on average. Self-reported weights; dogs under "
                       f"1 year were excluded from fitting.")
        phys_traits['weight_kg'].update({
            'pred_kg': round(_final_kg, 1),
            'pred_lbs': round(_final_kg * 2.205, 1),
            'pred_kg_breed': round(_breed_kg, 1),
            'sex_used': _sex_call if 'male' in _st['covariates'] else None,
            'method_note': _w_note,
            'validation': {'n_dogs': _cv.get('n', _wbm['n_train']), 'n_train': _wbm['n_train'],
                           'design': _wbm['cv']['design'],
                           'cv_r': round(_cv['r'], 3), 'cv_mae_kg': round(_cv['mae'], 2),
                           'cv_bias_kg': round(_cv['bias'], 2),
                           'model': _wbm['model']},
        })
        print(f"  Weight: {_final_kg:.1f}kg (breed model {_breed_kg:.1f}kg, DA prs {_da_prs:.1f}, "
              f"sex {_sex_call}, {_da_matched}/{len(_da_rows)} sites; old blend {_blend_kg:.1f}kg, "
              f"dense {_dense_kg:.1f}kg)")
    else:
        phys_traits['weight_kg'].update({
            'pred_kg': round(_blend_kg, 1),
            'pred_lbs': round(_blend_kg * 2.205, 1),
            'method_note': ('Blend of the breed-level dense LMM prediction with the '
                            "Darwin's Ark individual-level size PRS (Morrill 2022). "
                            'Held-out validation on 577 adult customers with self-reported '
                            'weights: r=0.73, MAE 6.5 kg, bias +0.4 kg.'),
        })
        print(f"  Weight blended (fallback): {_blend_kg:.1f}kg (dense {_dense_kg:.1f}kg, "
              f"DA prs {_da_prs:.1f}, {_da_matched}/{len(_da_rows)} sites)")

# ── Darwin's Ark individual-level traits (behaviour factors + physical) ────
# Trained on 2,155 dogs with INDIVIDUAL owner-reported phenotypes (Morrill
# 2022), so unlike the AKC breed-level scores these see within-breed
# variation. Weights are p<=0.1, platform-filtered to Dog10K-imputable sites
# (every site scores; no fallback dilution). Honest z uses the manifest's
# z_scale — in-sample references overstate spread ~25-40% (held-out CV;
# independently confirmed by 96 external dogs, sd ratio 0.795 vs 0.796).
# Behaviour factors additionally blend with the dog's breed-composition
# expectation (per-breed means from 14k survey-only purebreds) — held-out CV
# showed ancestry ~ PRS in signal with blend best on 8/9 traits.
import math as _math
with gzip.open("$REF_JSON/darwins_ark/manifest.json.gz", 'rt') as _f:
    _DAM = json.load(_f)
_da_all = {}      # trait -> list of (chr, pos, ea, oa, beta, af)
_da_union = {}    # (chr,pos) -> None (union of sites for ONE bcftools query)
for _t in _DAM['traits']:
    _rows = []
    with gzip.open(f"$REF_JSON/darwins_ark/wts_{_t}.tsv.gz", 'rt') as _f:
        for _line in _f:
            _p = _line.split()
            _rows.append((_p[0], _p[1], _p[2], _p[3], float(_p[4]), float(_p[5])))
            _da_union[(_p[0], _p[1])] = None
    _da_all[_t] = _rows
_bedf3 = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
for _c, _p in sorted(_da_union, key=lambda cp: (cp[0], int(cp[1]))):
    _bedf3.write(f"{_c}\t{int(_p)-1}\t{_p}\n")
_bedf3.close()
_q3 = subprocess.run(['bcftools', 'query', '-R', _bedf3.name,
                      '-f', '%CHROM\t%POS\t%REF\t%ALT\t[%GP]\n', BCF],
                     capture_output=True, text=True)
os.unlink(_bedf3.name)
_dam_dose = {}
for _line in _q3.stdout.splitlines():
    _f2 = _line.split('\t')
    if len(_f2) != 5: continue
    _gp = _f2[4].split(',')
    if len(_gp) != 3: continue
    try:
        _g = [float(x) for x in _gp]
    except ValueError:
        continue
    _dam_dose[(_f2[0], _f2[1])] = (_f2[2], _f2[3], _g[1] + 2.0*_g[2])
print(f"Darwin's Ark traits: {len(_DAM['traits'])} traits, "
      f"{len(_da_union)} union sites, {len(_dam_dose)} imputed")

# breed-composition expectation per trait (ancestry blend input)
_da_means = _DAM.get('breed_trait_means', {})
_da_comp = []
try:
    with open(f'{PUB}/breed_result.json') as _f:
        _brj = json.load(_f)
    _da_comp = [(_r['breed'], float(_r['proportion']))
                for _r in (_brj.get('breed_composition_raw') or _brj.get('breed_composition') or [])]
except Exception:
    pass
def _da_ancestry_expectation(trait):
    _tot, _s = 0.0, 0.0
    for _b, _pr in _da_comp:
        _v = _da_means.get(_b, {}).get(trait)
        if _v is not None:
            _tot += _pr; _s += _pr * _v
    return (_s / _tot) if _tot >= 0.5 else None

da_traits = {'factors': {}, 'physical': {}}
for _t, _info in _DAM['traits'].items():
    _prs, _matched = 0.0, 0
    for _c, _p, _ea, _oa, _beta, _af in _da_all[_t]:
        _hit = _dam_dose.get((_c, _p))
        if _hit and {_ea, _oa} == {_hit[0], _hit[1]}:
            _d = _hit[2] if _ea == _hit[1] else 2.0 - _hit[2]
            _matched += 1
        else:
            _d = 2.0 * _af
        _prs += _beta * _d
    _ref = _info['ref_prs_sorted']
    _rmu = float(np.mean(_ref)); _rsd = float(np.std(_ref)) + 1e-9
    _z = (_prs - _rmu) / (_rsd * _info['z_scale'])
    _pct = 50.0 * (1.0 + _math.erf(_z / _math.sqrt(2.0)))
    _entry = {'display': _info['display'],
              'prs_z': round(_z, 3),
              'percentile': round(_pct, 1),
              'h2_snp': _info['h2_snp'],
              'n_sites': _info['n_sites'],
              'sites_matched': _matched,
              'n_training_dogs': _info['n_pheno']}
    if 'cv_r_heldout' in _info:
        _entry['cv_r'] = _info['cv_r_heldout']
    if _info['kind'] == 'physical':
        _pred = _info['truth_mean'] + _z * _info['truth_sd']
        _anch = min(_info['anchors'], key=lambda a: abs(a[0] - _pred))
        _entry['predicted'] = _anch[1]
        da_traits['physical'][_t] = _entry
        print(f"  DA {_info['display']}: {_anch[1]} (z={_z:+.2f}, pct={_pct:.0f})")
    elif _info['kind'] == 'factor':
        _bl = _info.get('ancestry_blend')
        _anc = _da_ancestry_expectation(_t)
        if _bl and _anc is not None:
            _bv = _bl['w0'] + _bl['w_prs_z'] * _z + _bl['w_ancestry'] * _anc
            _zb = (_bv - _info['truth_mean']) / (_info['truth_sd'] + 1e-9)
            _entry['blended_percentile'] = round(50.0 * (1.0 + _math.erf(_zb / _math.sqrt(2.0))), 1)
            _entry['ancestry_expectation'] = round(_anc, 3)
            _entry['cv_r_blend'] = _bl['cv_r_blend']
        da_traits['factors'][_t] = _entry
        print(f"  DA {_info['display']}: z={_z:+.2f} pct={_pct:.0f}"
              + (f" blended_pct={_entry['blended_percentile']:.0f}" if 'blended_percentile' in _entry else ""))
    # 'size' kind feeds the weight blend above; skip separate reporting

# ── DAP behaviour (begin) ──────────────────────────────────────────────────
# Dog Aging Project behaviour models (analysis/behavior_dap/export_model.py): per trait a
# ridge on breed composition (poodle sizes pooled) + sex, fit to ~6,800 DAP owners' answers
# (held-out r 0.18-0.31), then a logistic calibration on held-out predictions. Reported as
# the chance a dog with this ancestry and sex is above the average dog, next to the rate for
# all dogs; ancestry moves most dogs only a few points (2026-11-08 v2: the v1 percentile of
# the prediction distribution overstated tiny shifts). Needs only breed_result.json and the
# stage-6 sex call, so cluster/backfill_behavior.py reruns this block on published reports.
dap_behavior = None
try:
    with open("$REF_JSON/behavior_dap_model.json") as _f:
        _BDM = json.load(_f)
    with open(f'{PUB}/breed_result.json') as _f:
        _brb = json.load(_f)
    _bgi = {_g: _i for _i, _g in enumerate(_BDM['groups'])}
    _bcomp = {}
    for _r in (_brb.get('breed_composition_raw') or _brb.get('breed_composition') or []):
        _g = _BDM['pool'].get(_r['breed'], _r['breed'])
        if _g in _bgi and float(_r['proportion']) > 0:
            _bcomp[_g] = _bcomp.get(_g, 0.0) + float(_r['proportion'])
    _btot = sum(_bcomp.values())
    _bsex = None
    try:
        with open(f'{PUB}/coverage_1mb.json') as _f:
            _bsex = json.load(_f).get('_meta', {}).get('predicted_sex')
    except Exception:
        pass
    _bmale = {'male': 1.0, 'female': 0.0}.get(_bsex, 0.5)
    if _btot >= 0.5:
        dap_behavior = {'version': 2, 'traits': {}, 'sex_used': _bsex, 'model': _BDM['model'],
                        'method': _BDM['method'], 'source': _BDM['source']}
        for _bt, _bm in _BDM['traits'].items():
            _bs = (_bm['intercept'] + _bm['male'] * _bmale
                   + sum(_p * _bm['group_dev'][_bgi[_g]] for _g, _p in _bcomp.items()) / _btot)
            _bp = 100.0 / (1.0 + np.exp(-(_bm['cal_a'] + _bm['cal_b'] * _bs)))
            dap_behavior['traits'][_bt] = {
                'display': _bm['display'], 'blurb': _bm['blurb'], 'phrase': _bm['phrase'],
                'score': round(float(_bs), 4), 'chance_above': round(float(_bp), 1),
                'base_rate': round(100.0 * _bm['base_rate_above'], 1),
                'cv_r': _bm['cv_r'], 'cv_r_mixed': _bm['cv_r_mixed'],
                'n_dogs': _bm['n_dogs'], 'replaces': _bm['replaces']}
        print("  DAP behaviour: " + ", ".join(f"{_k} {_v['chance_above']:.0f}/{_v['base_rate']:.0f}"
                                              for _k, _v in dap_behavior['traits'].items()))
        # Behaviour dimensions (analysis/behavior_dap/pls/export_dimensions.py, 2026-12-17): survey-item
        # combinations chosen to be as predictable from ancestry as possible (held-out r 0.25-0.43,
        # vs 0.18-0.31 for the single traits above). Same scoring arithmetic; optional model file.
        try:
            with open("$REF_JSON/behavior_dims_model.json") as _f:
                _BDD = json.load(_f)
            _dgi = {_g: _i for _i, _g in enumerate(_BDD['groups'])}
            _dcomp = {}
            for _r in (_brb.get('breed_composition_raw') or _brb.get('breed_composition') or []):
                _g = _BDD['pool'].get(_r['breed'], _r['breed'])
                if _g in _dgi and float(_r['proportion']) > 0:
                    _dcomp[_g] = _dcomp.get(_g, 0.0) + float(_r['proportion'])
            _dtot = sum(_dcomp.values())
            if _dtot >= 0.5:
                dap_behavior['dimensions'] = {}
                dap_behavior['dimensions_model'] = _BDD['model']
                for _dk, _dm in _BDD['dimensions'].items():
                    _ds = (_dm['intercept'] + _dm['male'] * _bmale
                           + sum(_p * _dm['group_dev'][_dgi[_g]] for _g, _p in _dcomp.items()) / _dtot)
                    _dp = 100.0 / (1.0 + np.exp(-(_dm['cal_a'] + _dm['cal_b'] * _ds)))
                    dap_behavior['dimensions'][_dk] = {
                        'display': _dm['display'], 'blurb': _dm['blurb'], 'phrase': _dm['phrase'],
                        'high_label': _dm['high_label'], 'low_label': _dm['low_label'],
                        'score': round(float(_ds), 4), 'chance_above': round(float(_dp), 1),
                        'base_rate': round(100.0 * _dm['base_rate_above'], 1),
                        'cv_r': _dm['cv_r'], 'cv_r_mixed': _dm['cv_r_mixed'], 'n_dogs': _dm['n_dogs'],
                        'breeds_high': [_b for _b, _ in _dm['breeds_high']],
                        'breeds_low': [_b for _b, _ in _dm['breeds_low']]}
                print("  DAP behaviour dimensions: " + ", ".join(
                    f"{_k} {_v['chance_above']:.0f}/{_v['base_rate']:.0f}" for _k, _v in dap_behavior['dimensions'].items()))
        except FileNotFoundError:
            pass
        except Exception as _e:
            print(f"  DAP behaviour dimensions unavailable ({_e})")
    else:
        print(f"  DAP behaviour: skipped (only {_btot:.0%} of ancestry in model labels)")
except Exception as _e:
    print(f"  DAP behaviour unavailable ({_e})")
# ── DAP behaviour (end) ────────────────────────────────────────────────────

# Coat type — per-category binary, pick highest z-score
coat_types = ['Double','Smooth','Wavy','Curly','Silky','Wiry','Rough']
ct_best, ct_best_z, ct_best_pct = None, -np.inf, 50.0
for ct in coat_types:
    sc = bin_scores_phys('Coat Type', ct)
    if len(sc) < 20: continue
    z, pct = compute_prs_ridge(sc, G_sub, s_sub, breeds_fam)
    if not np.isnan(z) and z > ct_best_z:
        ct_best, ct_best_z, ct_best_pct = ct, z, pct
if ct_best:
    phys_traits['coat_type'] = {
        'predicted': ct_best,
        'prs_z': round(float(ct_best_z), 3),
        'percentile': round(float(ct_best_pct), 1),
        'n_ref_samples': int(len(prune_idx)),
        'description': 'Predicted coat texture/type.',
        'heritability': {'h2': 0.32, 'ci': '0.18–0.46', 'source': 'Parker 2017 (Cell Reports)'},
    }
    print(f"  Coat type: {ct_best} (z={ct_best_z:.3f})")

# Coat length — ordinal Short=1, Medium=2, Long=3
cl_sc = ord_scores_phys('Coat Length', COAT_LEN_ORD)
z_cl, pct_cl = compute_prs_ridge(cl_sc, G_sub, s_sub, breeds_fam)
if not np.isnan(z_cl):
    vals = list(cl_sc.values()); mu, sd = np.mean(vals), np.std(vals)
    pred_ord = float(np.clip(mu + z_cl * sd, 1, 3))
    pred_cl = min(COAT_LEN_ORD, key=lambda k: abs(COAT_LEN_ORD[k] - pred_ord))
    phys_traits['coat_length'] = {
        'predicted': pred_cl,
        'pred_ordinal': round(pred_ord, 2),
        'prs_z': round(float(z_cl), 3),
        'percentile': round(float(pct_cl), 1),
        'n_ref_samples': int(len(prune_idx)),
        'description': 'Predicted coat length.',
        'heritability': {'h2': 0.63, 'ci': '0.52–0.74', 'source': 'Parker 2017 (Cell Reports)'},
    }
    print(f"  Coat length: {pred_cl} (ord={pred_ord:.2f}, z={z_cl:.3f})")

prs_result = {
    'traits': traits_out,
    'individual_traits': {
        **da_traits,
        'method': ("Individual-level PRS from Darwin's Ark (Morrill 2022, Science; 2,155 dogs "
                   "with owner-reported phenotypes; GEMMA LMM, p<=0.1 weights on "
                   "platform-imputable sites). Percentiles are held-out-calibrated (z_scale). "
                   "Behaviour factors blend PRS with the dog's breed-composition expectation."),
    },
    'physical_traits': phys_traits,
    **({'dap_behavior': dap_behavior} if dap_behavior else {}),
    'method': (f'GEMMA linear-mixed-model betas (GRM + genotype-source covariate), '
               f'trained on the merged Parker+Dog10K panel ({LMM["meta"]["n_dogs"]} dogs); '
               f'dense PRS = sum(beta x GLIMPSE2-imputed dosage) over all '
               f'{len(LMM_SITES)} panel SNPs (no p-value thresholding — sparse scores '
               f'are brittle for individual mixed-breed dogs). '
               f'Coat type and length remain marginal-ridge. '
               f'{len(lmm_dose)}/{len(LMM_SITES)} LMM sites imputed in this dog.'),
    'reference': 'AKC breed trait scores (kkakey/dog_traits_AKC) + breed-standard height/weight',
    'snps': n_snps,
    'snps_imputed': genotyped,
    'n_ref_breeds': int(len(np.unique(breeds_fam))),
}
with open(f'{PUB}/prs_result.json', 'w') as f:
    json.dump(prs_result, f, indent=2)
print(f"prs_result.json written ({len(traits_out)} traits)")
PYEOF
# ── 11c: Orthopedic risk (breed-ancestry-weighted epidemiology) ──────────
# Hip dysplasia and cranial cruciate ligament rupture are polygenic — no
# single variant to genotype — but both have solid breed-level epidemiology
# (OFA hip statistics; VetCompass/JAVMA CCL odds), and this dog's ancestry
# composition is known precisely. The report therefore gives an
# ancestry-weighted risk, clearly framed as breed statistics, not an
# individual DNA test.
log "  Orthopedic risk (ancestry-weighted)"
PUB_DIR="$PUB" REFJ="$REF_JSON" "$DATA_PYTHON" - <<'PYEOF'
import json, os, re

pub = os.environ['PUB_DIR']
art = json.load(open(os.environ['REFJ'] + '/ortho_risk.json'))
breed = json.load(open(pub + '/breed_result.json'))
bc = breed['breed_composition']
comp = (sorted(bc.items(), key=lambda x: -x[1]) if isinstance(bc, dict)
        else [(e.get('breed_name') or e.get('breed'), e['proportion']) for e in bc])

def norm(x):
    return re.sub(r'[^a-z0-9]+', '', str(x).replace('_', ' ').lower())

def weighted(table, default):
    total_w = 0.0; acc = 0.0; contrib = []
    for name, prop in comp:
        v = table.get(norm(name))
        if v is None:
            # panel size-variant labels: try dropping leading Standard/Miniature/Toy
            v = table.get(norm(re.sub(r'^(standard|miniature|toy)\s+', '', str(name), flags=re.I)))
        if v is None:
            v = default
        else:
            contrib.append({'breed': str(name).replace('_', ' ').title(), 'value': v, 'proportion': round(prop, 3)})
        acc += prop * v; total_w += prop
    return (acc / total_w if total_w else default), contrib

hip_tab = art['hip_dysplasia']['by_breed']
hip_mean = art['hip_dysplasia']['population_mean_pct']
hip, hip_contrib = weighted(hip_tab, hip_mean)
hip_ratio = hip / hip_mean
hip_cat = ('elevated' if hip_ratio >= 1.5 else 'somewhat elevated' if hip_ratio >= 1.15
           else 'reduced' if hip_ratio <= 0.7 else 'average')

ccl_tab = art['ccl']['by_breed']
ccl, ccl_contrib = weighted(ccl_tab, 1.0)
ccl_cat = ('elevated' if ccl >= 1.5 else 'somewhat elevated' if ccl >= 1.15
           else 'reduced' if ccl <= 0.7 else 'average')

out = {
  'hip_dysplasia': {
    'ancestry_weighted_pct': round(hip, 1),
    'population_average_pct': hip_mean,
    'relative_risk': round(hip_ratio, 2),
    'category': hip_cat,
    'top_contributors': sorted(hip_contrib, key=lambda c: -c['proportion'] * c['value'])[:4],
    'source': art['hip_dysplasia']['source'],
    'caveat': art['hip_dysplasia']['caveat'],
  },
  'ccl': {
    'relative_risk': round(ccl, 2),
    'category': ccl_cat,
    'top_contributors': sorted(ccl_contrib, key=lambda c: -c['proportion'] * abs(c['value'] - 1))[:4],
    'sources': art['ccl']['sources'],
  },
  'prevention_note': ('For both conditions, keeping a lean body weight is the single most '
                      'effective ownable factor; controlled exercise, and for at-risk dogs a '
                      'discussion with your vet about conditioning and neuter timing, also help.'),
  'method': art['method'],
}
with open(pub + '/ortho_result.json', 'w') as f:
    json.dump(out, f, indent=2)
print('ortho_result.json: hip {:.1f}% ({}), CCL RR {:.2f} ({})'.format(hip, hip_cat, ccl, ccl_cat))
PYEOF

fi # end stage 11

if (( FROM_STAGE <= 12 && TO_STAGE >= 12 )); then
# ── Stage 12: Inbreeding (F_ROH + genotype F vs Dog10K, depth-corrected) ──────
# bcftools roh runs >= 500 kb and genotype F, both corrected for sequencing depth with the downsampling
# calibration in reference_json/inbreeding_depth_calibration.json (analysis/inbreeding/).
log "=== Stage 12: Inbreeding ==="
"$DATA_PYTHON" "$D/analysis/inbreeding/inbreeding_stage.py" "$IMPUTED_BCF" "$PUB" \
    --af-file "$D/COSMO/glimpse2_dog10k/het_out/panel_af.tsv.gz" \
    --het-file "$D/COSMO/glimpse2_dog10k/het_out/dog10k_het.het" \
    --calibration "$REF_JSON/inbreeding_depth_calibration.json" \
  || die "Stage 12 inbreeding failed"
fi # end stage 12

if (( FROM_STAGE <= 12 && TO_STAGE >= 12 )); then
# ── Stage 12b: MHC (DLA) diversity from the imputed phased genotypes ────────
# Class II (DLA-DRA/DRB1/DQA1/DQB1) and class I (DLA-88/DLA-64) windows on
# chr12: heterozygosity percentile vs the cohort, whether the dog carries two
# copies of the same DLA haplotype, breed context from the Dog10K panel, and
# the comparison with what genome-wide F_ROH predicts. analysis/mhc/.
log "=== Stage 12b: MHC (DLA) diversity ==="
if [[ -s "$IMPUTED_BCF" && -s "$REF_JSON/mhc_reference.json" ]]; then
    "$DATA_PYTHON" "$D/analysis/mhc/mhc_stage.py" "$IMPUTED_BCF" "$REF_JSON/mhc_reference.json" "$PUB/mhc_result.json" \
        --breed "$PUB/breed_result.json" --inbreeding "$PUB/inbreeding_result.json" \
      || log "  WARNING: MHC diversity failed — mhc_result.json not written"
else log "  imputed BCF or mhc_reference.json missing — MHC diversity skipped"; fi
fi # end stage 12b

if (( FROM_STAGE <= 13 && TO_STAGE >= 13 )); then
# ── Stage 13: Coat color (GLIMPSE2 imputed genotypes at causal loci) ─────
log "=== Stage 13: Coat color ==="
# Same BAM resolution as stage 8: fall back to the permanent sites.bam, refuse
# to run with neither (merle and B-locus phasing need reads).
CALL_BAM="$OUT/markdup.bam"
[[ -f "$CALL_BAM" ]] || CALL_BAM="$OUT/sites.bam"
[[ -f "$CALL_BAM" ]] || die "Stage 13 needs reads: neither markdup.bam nor sites.bam in $OUT — refusing to write a degraded report"
# Catalogue-reference calls (panel v3 step 7, LIVE on the cohort 2026-12-03 tag cr1203): MC1R e1, CBD103 KB (presence),
# TYRP1 bs, KRT71 c1 and ATP7B imputed from this kit's window genotypes against deeply sequenced reference dogs
# (analysis/imputation_panel/v3/catref_kit.sh, frozen references in reference_panel/panel_v3/catref). Used by the coat
# stage below, the omia rewrite after 13c and the trait stage. A staging run that passes its own CATREF_CALLS keeps it;
# CATREF=0 turns the step off. On failure the loci keep their read/GLIMPSE calls.
CATREF_DIR="${CATREF_DIR:-$D/reference_panel/panel_v3/catref}"
CATREF_READS="${CATREF_READS:-}"
if [[ -z "${CATREF_CALLS:-}" && "${CATREF:-1}" == "1" ]]; then
    if [[ -s "$CATREF_DIR/sites.tsv" && -s "$IMPUTED_BCF" ]]; then
        log "  catalogue-reference imputation (MC1R e1, KB, TYRP1 bs, KRT71, ATP7B)"
        rm -rf "$OUT/catref"
        if FASTA="$FASTA" bash "$D/analysis/imputation_panel/v3/catref_kit.sh" "$DOG_LOWER" "$CALL_BAM" "$IMPUTED_BCF" \
               "$CATREF_DIR" "$OUT/catref" > "$OUT/catref.log" 2>&1; then
            CATREF_CALLS="$OUT/catref/calls.tsv"; CATREF_READS="$OUT/catref/reads.json"
        else log "  WARNING: catalogue-reference imputation failed — those loci keep their read/GLIMPSE calls"; fi
        sed 's/^/    /' "$OUT/catref.log" | tee -a "$LOG" || true
    else log "  catalogue references or imputed BCF missing — catalogue-reference calls skipped"; fi
fi
if [[ -n "${CATREF_CALLS:-}" && -z "$CATREF_READS" ]]; then   # staging layout: <kit>.tsv next to <kit>.reads.json
    CATREF_READS="${CATREF_CALLS%.tsv}.reads.json"
fi
export IMPUTED_BCF MARKDUP_BAM="$CALL_BAM" PUB DOG_LOWER \
       ASIP_DIR="$D/analysis/asip" ASIP_HAPS="$D/reference_json/asip_haplotypes.json" \
       CATREF_LIB="$D/analysis/imputation_panel/v3" CATREF_CALLS="${CATREF_CALLS:-}"
"$DATA_PYTHON" - << 'PYEOF'
import subprocess, json, pysam, re, tempfile, os, sys

BCF     = os.environ['IMPUTED_BCF']
BAM     = os.environ['MARKDUP_BAM']
PUB     = os.environ['PUB']
MIN_GP  = 0.80   # min max(GP) to trust a GLIMPSE2 call

# Catalogue-reference calls (panel v3 step 7; analysis/imputation_panel/v3/catref_calls.py): imputed GPs for MC1R e1,
# CBD103 KB and TYRP1 bs from deeply sequenced reference dogs whose genotype at the site was read directly. Used only
# when CATREF_CALLS names a per-kit file and only where this kit's own reads do not already decide the locus.
# Unset (the default) = the coat stage behaves exactly as before.
sys.path.insert(0, os.environ.get('CATREF_LIB', ''))
try:
    import catref_calls as _crc
    CATREF = _crc.load(os.environ.get('CATREF_CALLS'))
except ImportError:
    _crc, CATREF = None, {}
if CATREF:
    print('catalogue-reference calls: ' + ', '.join(f"{k} GP {'/'.join(f'{x:.2f}' for x in v['gp'])}" for k, v in sorted(CATREF.items())))
CATREF_NOTE = ('imputed from the DNA around the site, matched against thousands of deeply sequenced dogs whose '
               'genotype here was read directly')

# ── Causal variant table ──────────────────────────────────────────────────
# exp_ref/exp_alt: expected REF/ALT in canFam4; if swapped in BCF, n_alt is flipped.
# inheritance: 'recessive' (need 2 copies) | 'dominant' (1 copy sufficient)
KNOWN_VARIANTS = [
    # E locus: MC1R (chr5) — MC1R's CDS sits at chr5:64,186,690–64,187,643 on the MINUS
    # strand in canFam4 (verified by translating the reverse complement: the frame opens
    # with MSGQGPQRRLLGSLN and codon 306 is CGA = Arg exactly at 64,186,728–). Earlier
    # revisions placed the gene at chr5:63.92Mb (another assembly's coordinate) and called
    # 64186854 a "CPNE7 intron proxy" — both wrong.
    #
    # e1 — the causal recessive-red stop, MC1R c.916 p.Arg306* (codon CGA→TGA). Plus
    # strand: ref G, alt A. NOT in the Dog10K panel, so only direct reads can show it;
    # min_reads=1 because even a single read at the stop codon is informative context.
    dict(locus='E', chrom='chr5', pos=64186728, exp_ref='G', exp_alt='A',
         allele='e', inheritance='recessive', min_reads=1,
         effect='MC1R p.Arg306* — causal recessive-red (e) stop, c.916C>T coding = chr5:64186728 G>A plus strand'),
    # e_tag — MC1R c.790 M264V (codon 264). The canFam4 REFERENCE (a German Shepherd, a
    # masked breed) carries V264 = the Em melanistic-mask allele; the ALT (plus-strand T,
    # coding A) is the ordinary non-mask M264 that the e stop arose on. So alt copies
    # bound the possible e copies: alt/alt is NECESSARY for e/e but far from sufficient
    # (alt AF ≈71% in Dog10K), and ref copies are mask-type functional MC1R.
    dict(locus='E', chrom='chr5', pos=64186854, exp_ref='C', exp_alt='T',
         allele='e_tag', inheritance='recessive',
         effect='MC1R c.790 M264V (chr5:64186854) — REF C = V264 Em mask haplotype; ALT T = non-mask M264 background that e arises on'),

    # K locus: CBD103 (chr16). KB is the 3-bp deletion (ΔG23, Candille 2007), which
    # in canFam4 sits at chr16:55,468,988-55,468,990 (left-aligned in a GGGGG run;
    # context ...GCAGGAAATG[GGG]GGAATTATAAA...). It is read directly from the BAM
    # (detect_kb_deletion below): Newfoundland 6/6 reads deleted, Golden 3/3,
    # Standard Poodle 3/3; Dachshunds and a GSD 0/n (2026-09-20).
    #
    # The two SNPs used until 2026-09-20 (chr16:57074438 "p.Lys43Arg" and 57036106)
    # were NOT KB: the panel carries T/C at the first, not the expected A/G, and
    # Dog10K allele frequencies show no KB-breed vs ky-breed contrast there
    # (0.37 vs 0.41). The 57.07 Mb "CBD103" in the gene annotation is a paralogous
    # defensin. Cohort calls made from them were noise (Goldens 5/10 ky/ky,
    # Dachshunds 10/10 KB) — kit 31240411303312 (white with brown patches) was
    # reported solid black.
    #
    # Tag SNPs with the strongest KB-vs-ky contrast in Dog10K (AF 0.75 vs 0.05).
    # Evidence only: they are haplotype proxies, never a genotype. Used as a
    # provisional fallback solely when no read spans the deletion, gated by
    # KB_TAG_FALLBACK (set after calibration against read-level calls).
    dict(locus='K', chrom='chr16', pos=55464672, exp_ref='G', exp_alt='A',
         allele='KB_tag', inheritance='dominant', effect='CBD103 region KB-haplotype tag (Dog10K AF 0.75 in KB breeds / 0.05 in ky breeds)'),
    dict(locus='K', chrom='chr16', pos=55464673, exp_ref='C', exp_alt='A',
         allele='KB_tag', inheritance='dominant', effect='CBD103 region KB-haplotype tag 2'),

    # A locus: ASIP (chr24) is called from reads by analysis/asip/asip_locus.py
    # (promoter haplotypes + p.Ala82Ser/p.Arg83His + p.Arg96Cys), not from this
    # table. The two sites that stood here until 2026-11-09 were placeholders: one
    # was the p.Arg96Cys (a) site read as tan points, the other 1.4 kb past ASIP.

    # B locus: TYRP1 (chr11, PLUS strand in canFam4).
    # bc: c.121T>A p.Cys41Ser at chr11:33,376,317 (TGT -> AGT, first base of codon 41;
    # verified 2026-11-01 by translating ...G-V-[C41]-C-P-D-L-S-P-V-S-G... against TYRP1).
    # The ALT is the brown allele: Dog10K ALT AF 7.7% overall but Boykin 1.00 (5/5 hom),
    # Weimaraner 0.80, Vizsla 0.71, GWP/GSP/Field/IWS 0.38-0.40. It is NOT an independent
    # haplotype marker: in full-depth SRA genomes bc sits in cis on nearly every bd chromosome
    # (Lagotto/Lapponian bd 2 -> bc 2), and also on its own chromosome (Lapphund bc 2, bd 0);
    # never with bs. So B counts brown CHROMOSOMES as bs + max(bd, bc), not variants.
    # (Mislabelled "b1 p.Arg345Cys" until 2026-11-01; codon 345 is the bd site.)
    dict(locus='B', chrom='chr11', pos=33376317, exp_ref='T', exp_alt='A',
         allele='b', inheritance='recessive', effect='TYRP1 p.Cys41Ser (bc) — brown/liver'),
    # chr11:33400944 A>G ("bc-region brown haplotype tag", 2026-09 to 2026-11-01) was REMOVED:
    # it is homozygous in never-brown breeds (Kangal, Tibetan Mastiff, New Guinea Singing Dog)
    # and carried B/b and b/b calls for ~190 customer dogs on its own. Before it, chr11:33440938
    # ("b2 p.Gln354*") had been removed for the same reason (53% panel AF, carried by Boxers).

    # D locus: MLPH (chr25)
    # d1: splice site c.123+1G>A — recessive dilute
    dict(locus='D', chrom='chr25', pos=48403161, exp_ref='G', exp_alt='A',
         allele='d', inheritance='recessive', effect='MLPH c.123+1G>A splice site — dilute (blue/isabella)'),
    # d2: c.705G>C (Chow Chow, Sloughi, Thai Ridgeback; Bauer et al. 2018). Labelled a
    # "tagging SNP" until 2026-11-28; it is the causal d2 allele (catalogue cat137).
    dict(locus='D', chrom='chr25', pos=48431759, exp_ref='G', exp_alt='C',
         allele='d', inheritance='recessive', effect='MLPH c.705G>C (d2) — dilute'),

    # S locus: MITF (chr20) — piebald spotting
    dict(locus='S', chrom='chr20', pos=5711695, exp_ref=None, exp_alt=None,
         allele='sp', inheritance='recessive', effect='MITF — piebald white spotting'),

    # H locus: PSMB7 (chr9) — harlequin, a modifier of merle.
    # Clark et al. 2011 (Genomics 97:244-8) mapped harlequin to a PSMB7 exon-2
    # missense, p.Val49Gly = chr9:58614853 T>G in canFam4 (verified: ref base is
    # T inside the GTG Val codon at 58614852-4, directly upstream of the exon-2
    # splice donor; T>G makes GGG Gly). Dominant, but expressed ONLY on a merle
    # background; H/H is embryonic lethal, so every harlequin is H/h.
    # The allele runs at AF~0.0003 in the Dog10K panel (nearly private to Great
    # Danes), so GLIMPSE2 imputes 0|0 with GP 1.0 even for a true carrier
    # (confirmed on a known harlequin) — the call MUST come from direct reads;
    # the imputed genotype is kept only as display context.
    dict(locus='H', chrom='chr9', pos=58614853, exp_ref='T', exp_alt='G',
         allele='H', inheritance='dominant', min_reads=1,
         effect='PSMB7 p.Val49Gly (chr9:58614853 T>G) — harlequin merle-modifier; imputation blind at this allele frequency, called from reads'),
    # M (PMEL SINE insertion) and W (KIT structural) not callable from SNP imputation
]

ALLELES_REFERENCE = {
    'E': {'Em': 'Melanistic mask (dominant)', 'E': 'Wild type extension',
          'e':  'Recessive red/yellow — two copies needed',
          'e?': 'Possibly recessive red — e-compatible background but causal stop not covered by reads'},
    'K': {'KB':  'Dominant black — one copy = solid black',
          'kbr': 'Brindle (incompletely dominant)',
          'ky':  'Non-black/agouti — A locus determines pattern'},
    'A': {'ay': 'Sable/fawn (dominant, regulatory variant)',
          'aw': 'Wild type agouti', 'at': 'Tan points / tricolor (recessive)',
          'a':  'Recessive black (recessive)'},
    'B': {'B': 'Black eumelanin (dominant)', 'b': 'Brown/liver eumelanin — two copies needed'},
    'D': {'D': 'Full pigment (dominant)', 'd': 'Dilute/blue — two copies needed'},
    'M': {'M': 'Merle (dominant, PMEL SINE insertion — detected from reads at the insertion site)', 'm': 'Non-merle'},
    'H': {'H':  'Harlequin (dominant, PSMB7 V49G) — on a merle coat, turns the diluted merle areas white, leaving torn black patches; H/H is embryonic lethal so harlequins are always H/h',
          'H?': 'Possible harlequin — read evidence suggestive but not conclusive',
          'h':  'Non-harlequin'},
    'S': {'S': 'Solid / minimal white', 'sp': 'Piebald spotting (recessive)', 'sw': 'Extreme white (recessive)'},
    'W': {'w': 'Non-white', 'W': 'Extreme white (dominant, KIT structural — not detectable from SNP data)'},
}

LOCUS_INFO = {
    'E': dict(gene='MC1R',  chrom='chr5',  name='Extension locus',
              role='Master pigment switch: eumelanin (black/brown) vs phaeomelanin (yellow/red)',
              phenotype_contribution='e/e → all coat pigment yellow/red; called from reads at the causal MC1R stop plus the M264V haplotype; low-pass depth can leave it unresolved'),
    'K': dict(gene='CBD103', chrom='chr16', name='Dominant black locus',
              role='KB locks melanocytes in eumelanin production, overriding the A locus',
              phenotype_contribution='KB/- → solid eumelanin; ky/ky → A locus controls patterning'),
    'A': dict(gene='ASIP',  chrom='chr24', name='Agouti locus',
              role='Controls eumelanin/phaeomelanin switching within the hair shaft',
              phenotype_contribution='Only expressed when ky/ky at K locus; determines sable/tan-points/solid pattern'),
    'B': dict(gene='TYRP1', chrom='chr11', name='Brown locus',
              role='Modifies eumelanin color: B → black, b/b → brown/liver/chocolate',
              phenotype_contribution='b/b converts all black pigment to brown; no effect on phaeomelanin'),
    'D': dict(gene='MLPH',  chrom='chr25', name='Dilution locus',
              role='Melanosome transport: d/d dilutes pigment (black → blue, brown → isabella)',
              phenotype_contribution='d/d lightens all eumelanin; phaeomelanin unaffected'),
    'M': dict(gene='PMEL',  chrom='chr10', name='Merle locus',
              role='SINE insertion causes mosaic pigment dilution producing merle pattern',
              phenotype_contribution='Detected from sequencing reads at the PMEL insertion site; the merle class (cryptic to harlequin) needs a specialized length test'),
    'H': dict(gene='PSMB7', chrom='chr9',  name='Harlequin locus',
              role='Modifier of merle: one H copy on a merle background whitens the diluted merle areas, leaving full-pigment patches (the harlequin pattern of Great Danes)',
              phenotype_contribution='Expressed only together with a merle (M) allele — no visible effect on non-merle coats. Called from direct reads: the allele is too rare for panel imputation, and merle itself is often unassessable at low depth'),
    'S': dict(gene='MITF',  chrom='chr20', name='Spotting locus',
              role='Controls melanocyte migration extent → white spotting area',
              phenotype_contribution='sp/sp → piebald; limited resolution from single SNP'),
    'W': dict(gene='KIT',   chrom='chr13', name='White locus',
              role='Extreme white spotting; dominant W linked to deafness risk',
              phenotype_contribution='Not detectable from short-read SNP data'),
}

# ── Rarer E, B and D alleles (2026-11-28) ─────────────────────────────────
# The breed-specific alleles Wisdom Panel reports beside e1/bs/bd/bc/d1/d2. Each was
# checked against canFam4 by translation and against its paper (MC1R minus strand,
# c.1 = chr5:64187643; TYRP1 and MLPH plus strand). Called in call_extra_alleles().
#   e2/e3 are recessive red and count with e1; b* count as brown copies; d3 counts as a
#   dilute copy; eA, eH and EG are reported but do not change the predicted colour.
# EG is p.Gly78Val = c.233G>T = chr5:64187411 (Dreger & Schmutz 2010); the Panel v3
# catalogue entry cat410 sits 3 bp off at c.236 (codon 79), so it is NOT used here.
EXTRA_ALLELES = [
    dict(locus='E', name='e2', kind='snp', chrom='chr5', pos=64188072, ref='C', alt='G',
         effect='MC1R c.-432G>C (e2) — recessive red; Australian Cattle Dog (Dürig et al. 2018)'),
    dict(locus='E', name='e3', kind='del', chrom='chr5', pos=64186827, length=2,
         effect='MC1R c.816_817delCT (e3) — recessive red; Siberian and Alaskan Husky (Dürig et al. 2018)'),
    dict(locus='E', name='eA', kind='snp', chrom='chr5', pos=64186743, ref='G', alt='A',
         effect='MC1R p.Arg301Cys (eA) — ancient red; spitz breeds, Huskies and village dogs'),
    dict(locus='E', name='eH', kind='snp', chrom='chr5', pos=64187394, ref='C', alt='T',
         effect='MC1R p.Asp84Asn (eH) — Cocker Spaniel type sable (Honkanen et al. 2024)'),
    dict(locus='E', name='EG', kind='snp', chrom='chr5', pos=64187411, ref='C', alt='A',
         effect='MC1R p.Gly78Val (EG) — grizzle/domino; Saluki, Afghan Hound (Dreger & Schmutz 2010)'),
    dict(locus='B', name='basd', kind='snp', chrom='chr11', pos=33377856, ref='T', alt='G',
         effect='TYRP1 p.Tyr185* (basd) — brown/liver; Australian Shepherd (Hrckova Turnova et al. 2017)'),
    dict(locus='B', name='be', kind='snp', chrom='chr11', pos=33385234, ref='T', alt='G',
         effect='TYRP1 p.Phe342Cys (be) — brown/liver; Lancashire Heeler (Wright et al. 2019)'),
    dict(locus='B', name='bh', kind='snp', chrom='chr11', pos=33376321, ref='G', alt='A',
         effect='TYRP1 p.Cys42Tyr (bh) — brown/liver; Siberian Husky (Van Buren et al. 2021)'),
    dict(locus='D', name='d3', kind='ins', chrom='chr25', pos=48431713, length=1, window=10,
         effect='MLPH c.667_668insC (d3) — dilute; Pumi, Mudi, Chihuahua, Shih Tzu, Pekingese (Van Buren et al. 2020)'),
]

# ── Batch BCF query ───────────────────────────────────────────────────────
bed = tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False)
for v in KNOWN_VARIANTS + [a for a in EXTRA_ALLELES if a['kind'] == 'snp']:
    bed.write(f"{v['chrom']}\t{v['pos']-1}\t{v['pos']}\n")
bed.close()

res = subprocess.run(
    ['bcftools', 'query', '-R', bed.name,
     '-f', '%CHROM\t%POS\t%REF\t%ALT\t%INFO/RAF\t[%GT]\t[%GP]\n', BCF],
    capture_output=True, text=True)
os.unlink(bed.name)

bcf_hits = {}
for line in res.stdout.strip().split('\n'):
    if not line: continue
    p = line.split('\t')
    if len(p) < 6: continue
    chrom, pos, ref, alt, raf_s, gt_s = p[0], int(p[1]), p[2], p[3], p[4], p[5]
    gp_s = p[6] if len(p) > 6 else ''
    try:    gp = [float(x) for x in gp_s.split(',')]; max_gp = max(gp)
    except: gp = None; max_gp = 0.0
    try:    raf = float(raf_s.split(',')[0])
    except: raf = None
    n_alt = sum(1 for a in re.split(r'[|/]', gt_s) if a == '1')
    bcf_hits[(chrom, pos)] = dict(ref=ref, alt=alt, gt=gt_s, n_alt=n_alt,
                                   raf=raf, gp=gp, max_gp=max_gp)

print(f"BCF hits: {len(bcf_hits)}/{len(KNOWN_VARIANTS)} positions in Dog10K panel")

# ── BAM pileup fallback ───────────────────────────────────────────────────
def bam_pileup(chrom, pos, min_reads=5):
    try:
        bam = pysam.AlignmentFile(BAM, 'rb')
        counts = {}
        for col in bam.pileup(chrom, pos-1, pos, truncate=True,
                               min_base_quality=20, min_mapping_quality=20,
                               ignore_overlaps=True, ignore_orphans=True):
            if col.reference_pos != pos - 1: continue
            for r in col.pileups:
                if not r.is_del and not r.is_refskip:
                    b = r.alignment.query_sequence[r.query_position].upper()
                    counts[b] = counts.get(b, 0) + 1
        bam.close()
        return counts if sum(counts.values()) >= min_reads else None
    except Exception:
        return None

# ── Per-variant calling ───────────────────────────────────────────────────
variant_calls = []
for v in KNOWN_VARIANTS:
    key = (v['chrom'], v['pos'])
    hit = bcf_hits.get(key)
    if hit and hit['max_gp'] >= MIN_GP:
        ref, alt, n_alt, raf = hit['ref'], hit['alt'], hit['n_alt'], hit['raf']
        # Flip n_alt (and the ALT frequency) if BCF orientation is swapped vs expectation
        if v['exp_ref'] and v['exp_alt'] and ref == v['exp_alt'] and alt == v['exp_ref']:
            n_alt = 2 - n_alt
            ref, alt = v['exp_ref'], v['exp_alt']
            if raf is not None:
                raf = 1 - raf
        variant_calls.append({**v, 'found': True, 'source': 'Dog10K imputed',
            'n_alt': n_alt, 'ref': ref, 'alt': alt, 'gt': hit['gt'],
            'gp': hit['gp'], 'max_gp': hit['max_gp'], 'raf': raf,
            'conf': 'high' if hit['max_gp'] >= 0.90 else 'medium'})
    elif hit:
        variant_calls.append({**v, 'found': True, 'source': 'Dog10K imputed (low GP)',
            'n_alt': hit['n_alt'], 'ref': hit['ref'], 'alt': hit['alt'],
            'gt': hit['gt'], 'gp': hit['gp'], 'max_gp': hit['max_gp'],
            'raf': hit['raf'], 'conf': 'low'})
    else:
        counts = bam_pileup(v['chrom'], v['pos'], v.get('min_reads', 5))
        if counts:
            total = sum(counts.values())
            variant_calls.append({**v, 'found': True, 'source': f'BAM pileup ({total} reads)',
                'n_alt': None, 'bam_counts': counts, 'total_reads': total,
                'conf': 'medium' if total >= 15 else 'low'})
        else:
            variant_calls.append({**v, 'found': False, 'source': 'not in panel / no BAM reads',
                'n_alt': None, 'conf': 'none'})

# ── Per-locus diploid genotype calling ───────────────────────────────────
def n_copies(locus, allele, calls):
    """Max ALT copies seen across all variants for this locus+allele."""
    hits = [c for c in calls if c['locus'] == locus and c['allele'] == allele
            and c['found'] and c['n_alt'] is not None]
    return max((c['n_alt'] for c in hits), default=None)

def any_found(locus, calls):
    return any(c['locus'] == locus and c['found'] for c in calls)

# ── Merle (PMEL SINE insertion) from read alignments ─────────────────────
# The merle allele is a ~250-280bp SINE inserted at the intron10/exon11
# boundary of PMEL. Coordinate derived by mapping the RefSeq (ROS_Cfam
# NC_051814.1:299657, NM_001103216.1 exon structure) junction flank onto
# canFam4: unique 800bp MAPQ60 hit -> junction at chr10:644,511 (15bp TSD).
# Short reads cannot span the insertion, so a merle chromosome shows up as
# reads SOFT-CLIPPED at the junction; a non-merle chromosome as reads
# spanning it cleanly. The poly-A length that separates cryptic from full
# merle is NOT measurable from short reads — a positive call is therefore
# "a merle-type insertion is present", class unknown.
MERLE_CHROM, MERLE_POS, MERLE_TSD = 'chr10', 644511, 15

def detect_merle_sine():
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
    except Exception:
        return None
    n_clip = 0; n_span = 0
    lo, hi = MERLE_POS - MERLE_TSD, MERLE_POS + MERLE_TSD
    try:
        for r in bam_fh.fetch(MERLE_CHROM, MERLE_POS - 200, MERLE_POS + 200):
            if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary:
                continue
            start, end = r.reference_start + 1, r.reference_end  # 1-based inclusive
            cig = r.cigartuples or []
            clip_left  = cig and cig[0][0] in (4, 5)
            clip_right = cig and cig[-1][0] in (4, 5)
            # a clip whose breakpoint falls inside the TSD window is insertion evidence
            if (clip_right and lo <= end <= hi and cig[-1][1] >= 8) or                (clip_left and lo <= start <= hi and cig[0][1] >= 8):
                n_clip += 1
            elif start <= lo - 5 and end >= hi + 5:
                n_span += 1
    except Exception:
        return None
    finally:
        bam_fh.close()
    return {'n_clip': n_clip, 'n_span': n_span}

MERLE_EVIDENCE = detect_merle_sine()

# Breed context for merle (2026-10-29). Merle is confined to the breeds below, counting those it has been bred into
# (poodles, bullies, Frenchies, Chihuahuas, Pomeranians); all 10 cohort dogs with merle reads had >=19% ancestry
# from them. A dog with under 10% from these breeds and no merle read is called m/m instead of "m/?".
MERLE_BREEDS = {'AUSTRALIAN_SHEPHERD', 'MINIATURE_AMERICAN_SHEPHERD', 'BORDER_COLLIE', 'COLLIE', 'SHETLAND_SHEEPDOG',
                'DACHSHUND', 'CATAHOULA_LEOPARD', 'GREAT_DANE', 'CHIHUAHUA', 'POMERANIAN', 'CARDIGAN_WELSH_CORGI',
                'PYRENEAN_SHEPHERD', 'BEAUCERON', 'MUDI', 'ENGLISH_SHEPHERD', 'STANDARD_POODLE', 'MINIATURE_POODLE',
                'TOY_POODLE', 'FRENCH_BULLDOG', 'AMERICAN_PIT_BULL_TERRIER', 'AMERICAN_STAFFORDSHIRE_TERRIER',
                'ENGLISH_BULLDOG', 'AMERICAN_BULLDOG', 'COCKER_SPANIEL', 'HAVANESE', 'AMERICAN_HAIRLESS_TERRIER',
                'RAT_TERRIER'}
MERLE_BREED_MAX = 0.10
try:
    _br = json.load(open(os.path.join(PUB, 'breed_result.json')))
    MERLE_BREED_SHARE = sum(float(e['proportion']) for e in _br.get('breed_composition_raw') or []
                            if e.get('breed') in MERLE_BREEDS)
except Exception:
    MERLE_BREED_SHARE = None          # no breed result: merle is called from reads alone

# Harlequin needs its own read evidence even though the site IS in the Dog10K
# panel: at panel AF ~0.0003 GLIMPSE2 returns 0|0/GP 1.0 for true carriers, so
# the per-variant loop's "imputed hit wins" routing is exactly wrong here.
H_CHROM, H_POS, H_REF, H_ALT = 'chr9', 58614853, 'T', 'G'
H_EVIDENCE = bam_pileup(H_CHROM, H_POS, min_reads=1)

# ── K locus (dominant black) from read alignments ────────────────────────
# KB = 3-bp deletion at chr16:55,468,988-55,468,990 (see KNOWN_VARIANTS
# comment). A read carrying it shows a 3-bp 'D' at that position (±3 bp for
# alignment jitter in the G run); a read spanning the site with no deletion is a
# ky chromosome. Counted the same way merle and harlequin are.
KB_CHROM, KB_POS, KB_LEN = 'chr16', 55468988, 3
# Calibrated 2026-09-20 on 349 kits with a confident read-level call (GP>=0.8 at
# the tag): tag 0/0 -> KB present 2%; 0/1 -> 85% (KB/KB 47%); 1/1 -> 100%
# (KB/KB 95%). Used only when no read spans the deletion (~57% of low-pass kits).
KB_TAG_FALLBACK = True

def detect_deletion(chrom, pos, length, tol=3):
    """Reads carrying an exact `length`-bp deletion within ±tol of pos (1-based)
    vs reads that span pos..pos+length cleanly. Used for KB (CBD103) and the
    TYRP1 bd allele; neither indel is in the imputation panel."""
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
    except Exception:
        return None
    n_del = n_ref = 0
    try:
        for r in bam_fh.fetch(chrom, pos - 200, pos + 200):
            if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary:
                continue
            p = r.reference_start + 1   # 1-based
            hit = spans = False
            for op, ln in r.cigartuples or []:
                if op in (0, 7, 8):          # M, =, X
                    if p <= pos - tol and p + ln - 1 >= pos + length + tol - 1:
                        spans = True
                    p += ln
                elif op == 2:                # D
                    if ln == length and pos - tol <= p <= pos + tol:
                        hit = True
                    p += ln
                elif op == 3:                # N
                    p += ln
            if hit: n_del += 1
            elif spans: n_ref += 1
    except Exception:
        return None
    finally:
        bam_fh.close()
    return {'n_del': n_del, 'n_ref': n_ref, 'site': f'{chrom}:{pos}-{pos + length - 1}'}

KB_EVIDENCE = detect_deletion(KB_CHROM, KB_POS, KB_LEN)

# ── B locus: the two TYRP1 brown alleles the panel does not carry ────────
# TYRP1 is on the PLUS strand in canFam4 (verified by translating chr11:33.38 Mb
# against the dog TYRP1 protein: ...QRLPEPQ[331]DVAQCLEVGLFDT[345]PPFYSN...).
#   bs  p.Gln331*   c.991C>T   chr11:33,385,200 C>T (CAG -> TAG)
#   bd  p.Pro345del c.1033_1035delCCT  chr11:33,385,242-244 (CCTCCT run, left-aligned)
# Neither site is in the Dog10K panel (no records within 150 bp), so they were
# invisible until 2026-09-20: a cohort scan found bs variant reads in 145 kits
# and bd deletion reads in 46, 81 of them looking homozygous, and 24 of those
# were being reported B/B (black nose) — red-nose pit bulls mostly. No reads
# at either site in any never-brown breed (GSD, Husky, Malamute, Boxer, Rottie).
BS_CHROM, BS_POS = 'chr11', 33385200
BD_POS, BD_LEN = 33385242, 3
_bs = bam_pileup(BS_CHROM, BS_POS, min_reads=1) or {}
BS_EVIDENCE = {'n_alt': _bs.get('T', 0), 'n_ref': _bs.get('C', 0), 'site': f'{BS_CHROM}:{BS_POS}'}
BD_EVIDENCE = detect_deletion(BS_CHROM, BD_POS, BD_LEN) or {'n_del': 0, 'n_ref': 0, 'site': f'{BS_CHROM}:{BD_POS}-{BD_POS + BD_LEN - 1}'}

def read_brown_allele(name, effect, n_alt, n_ref, pos):
    """Turn read counts at a TYRP1 site into a synthetic 'b' call for the B
    rules: copies 2 (variant reads only), 1 (both), or 1 low-confidence from a
    single variant read. None when no variant read was seen."""
    # Homozygous needs >=3 variant reads and no reference read (likelihood
    # ratio 8:1 vs a carrier); two variant reads alone are a carrier call.
    if n_alt >= 3 and n_ref == 0:
        copies, conf = 2, ('high' if n_alt >= 5 else 'medium')
    elif n_alt >= 1 and n_ref >= 1:
        copies, conf = 1, ('medium' if n_alt >= 2 else 'low')
    elif n_alt == 2:
        copies, conf = 1, 'medium'
    elif n_alt == 1:
        copies, conf = 1, 'low'
    else:
        return None
    return dict(locus='B', chrom=BS_CHROM, pos=pos, allele='b', inheritance='recessive',
                effect=effect, found=True, n_alt=copies, conf=conf, read_based=True,
                source=f'BAM reads ({n_alt} with the {name} variant / {n_ref} without)')

B_READ_CALLS = [c for c in (
    read_brown_allele('bs', 'TYRP1 p.Gln331* (bs) — brown/liver', BS_EVIDENCE['n_alt'], BS_EVIDENCE['n_ref'], BS_POS),
    read_brown_allele('bd', 'TYRP1 p.Pro345del (bd) — brown/liver', BD_EVIDENCE['n_del'], BD_EVIDENCE['n_ref'], BD_POS),
) if c]

# bc (p.Cys41Ser) is in the panel, so it is imputed; direct reads replace the imputed dosage
# when >=5 reads cover it (the 18x Cosmo genome, Admera/UCLA-depth kits).
BC_POS = 33376317
_bc = bam_pileup(BS_CHROM, BC_POS, min_reads=1) or {}
BC_EVIDENCE = {'n_alt': _bc.get('A', 0), 'n_ref': _bc.get('T', 0), 'site': f'{BS_CHROM}:{BC_POS}'}

def bs_bd_phase():
    """bs and bd are 42 bp apart, so one read covers both. Count reads covering both sites as
    (bs, bd) = variant/variant (cis), variant/reference or reference/variant (trans evidence)."""
    out = {'both': 0, 'bs_only': 0, 'bd_only': 0}
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
    except Exception:
        return out
    try:
        for r in bam_fh.fetch(BS_CHROM, BS_POS - 1, BD_POS + BD_LEN + 3):
            if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary:
                continue
            bs_base, has_del, spans_bd = None, False, False
            p = r.reference_start + 1
            q = 0
            for op, ln in r.cigartuples or []:
                if op in (0, 7, 8):
                    if p <= BS_POS < p + ln:
                        bs_base = r.query_sequence[q + BS_POS - p].upper()
                    if p <= BD_POS - 3 and p + ln - 1 >= BD_POS + BD_LEN + 2:
                        spans_bd = True
                    p += ln; q += ln
                elif op == 2:
                    if ln == BD_LEN and BD_POS - 3 <= p <= BD_POS + 3:
                        has_del = True
                    p += ln
                elif op in (1, 4):
                    q += ln
                elif op == 3:
                    p += ln
            if bs_base not in ('C', 'T') or not (has_del or spans_bd):
                continue
            v_bs, v_bd = bs_base == 'T', has_del
            if v_bs and v_bd: out['both'] += 1
            elif v_bs: out['bs_only'] += 1
            elif v_bd: out['bd_only'] += 1
    except Exception:
        pass
    finally:
        bam_fh.close()
    return out

BS_BD_PHASE = bs_bd_phase() if (BS_EVIDENCE['n_alt'] and BD_EVIDENCE['n_del']) else None

def detect_insertion(chrom, pos, length, window):
    """Reads carrying a `length`-bp insertion anywhere in pos..pos+window (1-based; a
    homopolymer lets the aligner place it at either end of the run) vs reads that span
    the window cleanly. Used for MLPH d3 (a C added to a run of eight)."""
    try:
        bam_fh = pysam.AlignmentFile(BAM, 'rb')
    except Exception:
        return None
    n_ins = n_ref = 0
    try:
        for r in bam_fh.fetch(chrom, pos - 200, pos + window + 200):
            if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary:
                continue
            p = r.reference_start + 1
            hit = spans = False
            for op, ln in r.cigartuples or []:
                if op in (0, 7, 8):
                    if p <= pos - 3 and p + ln - 1 >= pos + window + 3:
                        spans = True
                    p += ln
                elif op == 1:
                    if ln == length and pos <= p <= pos + window + 1:
                        hit = True
                elif op in (2, 3):
                    p += ln
            if hit: n_ins += 1
            elif spans: n_ref += 1
    except Exception:
        return None
    finally:
        bam_fh.close()
    return {'n_ins': n_ins, 'n_ref': n_ref}

def extra_copies(n_alt, n_ref):
    """Copies of a rare allele from reads. One variant read is never enough (with nine extra
    sites a single error read would make a few percent of low-pass kits carriers), and the
    variant must be at least a fifth of the reads (homopolymer slippage at d3)."""
    tot = n_alt + n_ref
    if n_alt >= 2 and n_alt >= 0.2 * tot:
        if n_alt >= 3 and n_ref == 0:
            return 2, ('high' if n_alt >= 5 else 'medium')
        return 1, ('high' if n_alt >= 3 and n_ref >= 2 else 'medium')
    if n_alt == 1:
        # one variant read: an error or a carrier the depth cannot confirm
        return (None, 'none') if n_ref <= 1 else (0, 'low')
    if tot >= 3:
        return 0, ('high' if tot >= 8 else 'medium')
    if tot >= 1:
        return 0, 'low'
    return None, 'none'

def call_extra_alleles():
    """One call per EXTRA_ALLELES entry. Where the panel carries the site (eA, EG, be) at
    GP >= 0.95 the imputed dosage is used, unless the reads show the variant (>= 2 reads:
    imputation is blind to rare carriers) or rule it out with >= 8 reads. Elsewhere reads
    only; with too few, not determined."""
    out = []
    for a in EXTRA_ALLELES:
        if a['kind'] == 'snp':
            c = bam_pileup(a['chrom'], a['pos'], min_reads=1) or {}
            n_alt, n_ref = c.get(a['alt'], 0), c.get(a['ref'], 0)
        elif a['kind'] == 'del':
            ev = detect_deletion(a['chrom'], a['pos'], a['length']) or {'n_del': 0, 'n_ref': 0}
            n_alt, n_ref = ev['n_del'], ev['n_ref']
        else:
            ev = detect_insertion(a['chrom'], a['pos'], a['length'], a['window']) or {'n_ins': 0, 'n_ref': 0}
            n_alt, n_ref = ev['n_ins'], ev['n_ref']
        copies, conf = extra_copies(n_alt, n_ref)
        source = f'BAM reads ({n_alt} with the {a["name"]} variant / {n_ref} without)'
        hit = bcf_hits.get((a['chrom'], a['pos'])) if a['kind'] == 'snp' else None
        reads_decide = bool(copies) or (n_alt + n_ref >= 8 and n_alt == 0)
        if not reads_decide and hit and hit['max_gp'] >= 0.95 and hit['ref'] == a['ref'] and hit['alt'] == a['alt']:
            # (worded so the locus confidence cap, which keys on 'Dog10K imputed', leaves it alone)
            copies, conf, source = hit['n_alt'], 'medium', f'imputed from the Dog10K panel (GP {hit["max_gp"]:.2f}; {n_alt + n_ref} reads)'
        out.append(dict(locus=a['locus'], name=a['name'], chrom=a['chrom'], pos=a['pos'], effect=a['effect'],
                        allele=a['name'], inheritance='recessive', extra=True,
                        found=copies is not None, n_alt=copies, conf=conf, source=source,
                        variant_reads=n_alt, reference_reads=n_ref))
    return out

EXTRA_CALLS = call_extra_alleles()
print('extra alleles: ' + ', '.join(f"{c['name']}={c['n_alt'] if c['found'] else '?'}" for c in EXTRA_CALLS))
B_EXTRA = [c for c in EXTRA_CALLS if c['locus'] == 'B' and c['found'] and c['n_alt']]
# Listed with the locus's other variants in coat_color.json; d3 joins the D rule as a 'd' allele.
variant_calls += [{**c, 'allele': 'd'} if c['locus'] == 'D' else c for c in EXTRA_CALLS]

def call_locus(locus, calls):
    """Returns (allele1, allele2, confidence, interpretation)."""

    if locus == 'E':
        # Two informative sites, both inside MC1R (see the variant table):
        #   e1  chr5:64186728 G>A  — the causal p.Arg306* stop; BAM reads only.
        #   tag chr5:64186854 C>T  — c.790 M264V; REF = Em mask-type functional
        #       haplotype, ALT = the non-mask background e arises on, so the
        #       imputed alt count is an upper bound on possible e copies.
        e1  = next((c for c in calls if c['locus'] == 'E' and c.get('pos') == 64186728
                    and c.get('bam_counts')), None)
        tag = next((c for c in calls if c['locus'] == 'E' and c.get('pos') == 64186854
                    and c['found'] and c.get('n_alt') is not None), None)
        e1_ref = e1['bam_counts'].get('G', 0) if e1 else 0
        e1_alt = e1['bam_counts'].get('A', 0) if e1 else 0
        n_tag = tag['n_alt'] if tag else None
        # Catalogue-reference imputation at the stop itself, combined with the reads there, when the reads alone
        # do not decide (the three read rules below).
        reads_decide = (e1_alt >= 2 and e1_ref == 0) or (e1_ref >= 1 and e1_alt >= 1) or e1_ref >= 2
        cr = CATREF.get('cat411') if CATREF else None
        if cr and not reads_decide:
            d = _crc.decide(_crc.posterior(cr['gp'], e1_ref, e1_alt), 'coat')
            if d is None and _crc.conflicted(cr['gp'], e1_ref, e1_alt):
                return '?', '?', 'low', ('Not determined: the MC1R recessive-red site imputed from the DNA around it and '
                                         'this dog\'s own read(s) there disagree, and the sequencing depth is too low to settle it')
            # More e copies than non-mask MC1R backgrounds (the tag): the two imputations disagree, so leave the
            # locus to the rules below (the app shows no confidence grade, so a 'low' call would still read as a call).
            if d and n_tag is not None and d[0] > n_tag:
                d = None
            if d:
                g, conf = d
                rd = f' ({e1_ref + e1_alt} read{"s" if e1_ref + e1_alt != 1 else ""} at the site)' if e1_ref + e1_alt else ''
                if g == 2:
                    return ('e', 'e', conf, f'Recessive red (e/e): both MC1R copies carry the p.Arg306* stop, {CATREF_NOTE}{rd} '
                            f'— all coat pigment is phaeomelanin (cream/yellow/red)')
                if g == 1:
                    # e arises only on the non-mask background: with one mask-type (Em) copy the dog is Em/e
                    a1 = 'Em' if n_tag == 1 else 'E'
                    return (a1, 'e', conf, f'Carrier for recessive red ({a1}/e): one MC1R copy carries the p.Arg306* stop, '
                            f'{CATREF_NOTE}{rd} — eumelanin coat is expressed'
                            + ('; the other copy is the V264 mask-type haplotype' if a1 == 'Em' else ''))
                if n_tag == 0:
                    return ('Em', 'Em', conf, f'No recessive-red stop ({CATREF_NOTE}{rd}) and both copies are the V264 '
                            f'mask-type functional haplotype (Em/Em) — eumelanin coat expressed; a melanistic mask may show '
                            f'where the coat is phaeomelanin-patterned')
                if n_tag == 1:
                    return ('E', 'Em', conf, f'No recessive-red stop ({CATREF_NOTE}{rd}); one mask-type (V264) and one '
                            f'standard MC1R copy — eumelanin coat is expressed')
                return ('E', 'E', conf, f'No recessive-red stop ({CATREF_NOTE}{rd}) — eumelanin coat is expressed')
        if not tag and not e1:
            return '?', '?', 'low', 'MC1R not covered by the imputation panel or by reads at this depth'
        # Direct reads at the stop codon outrank the tag; the tag then adds to the
        # confidence when it agrees and holds it at low when it contradicts
        # (2026-10-29: graded alone, 2 stop reads + a 2-copy non-mask tag read
        # "low" on a dog Embark confirms e/e). The tag's alt count bounds the
        # number of e copies: e only arises on the non-mask (ALT) background.
        n_tag = tag['n_alt'] if tag else None
        if e1_alt >= 2 and e1_ref == 0:
            conf = ('low' if n_tag is not None and n_tag < 2 else
                    'high' if e1_alt >= 4 or (e1_alt >= 3 and n_tag == 2) else
                    'medium' if e1_alt >= 3 or n_tag == 2 else 'low')
            return ('e', 'e', conf,
                f'Recessive red (e/e): {e1_alt} reads at MC1R p.306 carry the p.Arg306* stop and none the functional '
                f'allele' + (', and both MC1R copies are the background recessive red arises on' if n_tag == 2 else '') +
                f' — all coat pigment is phaeomelanin (cream/yellow/red)')
        if e1_ref >= 1 and e1_alt >= 1:
            conf = 'low' if n_tag == 0 else ('high' if e1_alt >= 2 and e1_ref >= 2 else 'medium')
            return ('E', 'e', conf,
                f'Carrier for recessive red (E/e): reads at MC1R p.306 show both the functional allele '
                f'({e1_ref}) and the p.Arg306* stop ({e1_alt}) — eumelanin coat is expressed')
        if e1_ref >= 2:
            # No stop read. With the tag on at most one non-mask copy, an e copy needs that one copy AND
            # every read to have missed it; with none, e is impossible.
            if n_tag == 0:
                return ('Em', 'Em', 'high',
                    f'No recessive-red stop in {e1_ref} reads at MC1R p.306 and both copies are the V264 mask-type '
                    f'functional haplotype (Em/Em) — eumelanin coat expressed; a melanistic mask may show where the '
                    f'coat is phaeomelanin-patterned')
            if n_tag == 1:
                return ('E', 'Em', 'high' if e1_ref >= 4 else 'medium',
                    f'No recessive-red stop in {e1_ref} reads at MC1R p.306; one mask-type (V264) and one standard '
                    f'MC1R copy — a functional copy is present and eumelanin coat is expressed')
            return ('E', 'E' if e1_ref >= 3 else '?',
                'high' if e1_ref >= 5 else 'medium' if e1_ref >= 3 else 'low',
                f'No recessive-red stop in {e1_ref} reads at MC1R p.306 — a functional copy is present, '
                f'eumelanin coat is expressed')
        # Stop codon not covered decisively — bound e by the M264V tag.
        if n_tag == 0:
            return ('Em', 'Em', 'medium',
                'Both MC1R copies are the V264 mask-type functional haplotype (Em/Em) — eumelanin coat '
                'expressed; a melanistic mask may show where the coat is phaeomelanin-patterned')
        if n_tag == 1:
            return ('E', 'Em', 'medium',
                'One mask-type (V264) and one standard MC1R copy — at most one recessive-red allele '
                'possible, so a functional copy is present and eumelanin coat is expressed')
        if n_tag == 2:
            hint = (f' One read at the stop codon does carry e — consistent with E/e or e/e.'
                    if e1_alt == 1 else '')
            return ('e?', 'e?', 'low',
                'Both MC1R copies are the non-mask haplotype that recessive red arises on, but the causal '
                'p.Arg306* stop itself is not covered by enough reads to decide. The dog may be e/e '
                '(cream/yellow/red coat) or E/E / E/e (eumelanin coat expressed).' + hint +
                ' The dog\'s actual coat color resolves this.')
        return '?', '?', 'low', 'E locus not resolvable at this sequencing depth'

    elif locus == 'K':
        # Read-level call at the CBD103 deletion; the imputed tags are a
        # gated fallback only. Interpretations that come from reads contain
        # 'CBD103 deletion' — the confidence cap below keys on that.
        ev = KB_EVIDENCE or {'n_del': 0, 'n_ref': 0}
        nd, nr = ev['n_del'], ev['n_ref']
        # KB/KB needs >=3 deletion reads and none without (two reads both
        # deleted happens in a quarter of carriers; calibration showed most
        # such dogs are KB/ky). Phenotype is solid either way.
        if nd >= 3 and nr == 0:
            return 'KB', 'KB', 'high' if nd >= 5 else 'medium', \
                f'Dominant black — {nd} of {nd} reads at the CBD103 deletion carry it (KB/KB): solid eumelanin, A locus hidden'
        if nd >= 1 and nr >= 1:
            # KB/KB dogs often carry an extra CBD103 copy without the deletion (beta-defensin CNV): their reads run
            # ~70-80% deleted, so a handful of reads cannot tell KB/ky (50%) from KB/KB. KB/ky only when the reads favour
            # 50% over 75% by >= 10x (2026-12-03: 72 of 93 cohort KB/ky calls could not; a 100% Labrador read 4 del / 1 not).
            lr = (0.5 ** (nd + nr)) / ((0.75 ** nd) * (0.25 ** nr))
            if lr >= 10:
                return 'KB', 'ky', 'high' if lr >= 100 else 'medium', \
                    f'Dominant black carrier — {nd} read(s) with the CBD103 deletion and {nr} without (KB/ky): solid eumelanin, A locus hidden'
            return 'KB', '?', 'high' if nd >= 2 else 'medium', \
                (f'Dominant black — {nd} read(s) carry the CBD103 deletion and {nr} do not: at least one KB copy (solid '
                 f'eumelanin, A locus hidden). Whether the second copy is KB is not resolved: KB/KB dogs often carry an extra '
                 f'CBD103 copy without the deletion, which looks like a one-copy read mix at this depth')
        if nd in (1, 2) and nr == 0:
            return 'KB', '?', 'medium' if nd == 2 else 'low', \
                f'{nd} read(s) carry the CBD103 deletion — at least one KB copy (solid eumelanin); whether the second copy is KB is not resolved at this depth'
        # Catalogue-reference imputation of the KB deletion (no deletion read here), PRESENCE ONLY: it tells KB from
        # ky/ky reliably, not KB/KB from KB/ky. Reads spanning the site without the deletion count as ky reads.
        cr = CATREF.get('cat218') if CATREF else None
        if cr and nr < 6:
            q = _crc.posterior(cr['gp'], nr, 0)
            p_kb = 1 - q[0]
            rd = f' ({nr} read{"s" if nr != 1 else ""} span the site without it)' if nr else ''
            if p_kb >= 0.90:
                return 'KB', '?', 'high' if p_kb >= 0.99 else 'medium', \
                    f'Dominant black — at least one KB copy at the CBD103 deletion, {CATREF_NOTE}{rd}: solid eumelanin, A locus hidden; whether both copies are KB is not resolved'
            if p_kb <= 0.10:
                return 'ky', 'ky', 'high' if p_kb <= 0.01 else 'medium', \
                    f'No KB — the CBD103 deletion is absent, {CATREF_NOTE}{rd} (ky/ky): the A locus sets the pattern'
            if _crc.conflicted(cr['gp'], nr, 0):
                return '?', '?', 'low', ('Not determined: the CBD103 (KB) site imputed from the DNA around it and this '
                                         'dog\'s own read(s) there disagree, and the sequencing depth is too low to settle it')
        # Imputed KB-haplotype tag (GP >= 0.8 only); None when unusable.
        n_tag = None
        if KB_TAG_FALLBACK:
            tag_hits = [c['n_alt'] for c in calls if c['locus'] == 'K' and c['allele'] == 'KB_tag'
                        and c['found'] and c['n_alt'] is not None and c['source'] == 'Dog10K imputed']
            n_tag = max(tag_hits) if tag_hits else None
        if nd == 0 and nr >= 3:
            # A KB/ky dog shows no deletion in 3 spanning reads 1 time in 8, so a
            # het-tag background keeps this provisional until ~6 reads.
            if n_tag == 2:
                return '?', '?', 'low', (f'{nr} reads span the CBD103 deletion site without it, but the KB-linked haplotype is '
                    'imputed on both chromosomes — the two lines of evidence disagree, so K is not resolved; the coat pattern tells you')
            conf = 'high' if nr >= 6 else ('low' if n_tag == 1 else 'medium')
            return 'ky', 'ky', conf, \
                f'No KB — {nr} reads span the CBD103 deletion site and none carry it (ky/ky): the A locus sets the pattern'
        if nd == 0 and nr in (1, 2):
            if n_tag == 0:
                return 'ky', 'ky', 'medium', \
                    f'No KB — {nr} read(s) span the CBD103 deletion site without it and the KB-linked haplotype is imputed on neither chromosome (ky/ky): the A locus sets the pattern'
            if n_tag in (1, 2):
                return '?', '?', 'low', (f'{nr} read(s) span the CBD103 deletion site without it, but the KB-linked haplotype is imputed on '
                    f'{"one chromosome" if n_tag == 1 else "both chromosomes"} — one KB copy could easily be missed in so few reads, so K is not resolved; '
                    'a solid coat means KB, a patterned coat (sable, tan points, brindle) means ky/ky')
            return 'ky', 'ky', 'low', \
                f'Likely no KB — {nr} read(s) span the CBD103 deletion site without it (ky/ky), but one KB copy could be missed at this depth; the dog\'s coat pattern resolves it'
        if KB_TAG_FALLBACK:
            if n_tag == 2:
                return 'KB', '?', 'medium', ('No read spans the CBD103 deletion; the KB-linked haplotype is imputed on both chromosomes '
                    '(every such dog carried KB in our calibration), so dominant black — solid eumelanin, A locus hidden')
            if n_tag == 0:
                return 'ky', 'ky', 'medium', ('No read spans the CBD103 deletion; the KB-linked haplotype is imputed on neither chromosome '
                    '(98% ky/ky in our calibration), so the A locus sets the pattern')
            if n_tag == 1:
                return 'KB', '?', 'low', ('No read spans the CBD103 deletion; the KB-linked haplotype is imputed on one chromosome, '
                    'which carried KB in about 85% of calibration dogs — provisionally dominant black (solid); '
                    'a patterned coat (sable, tan points, brindle) would mean ky/ky')
        return '?', '?', 'low', 'No read spans the CBD103 deletion site at this sequencing depth — dominant black (KB) not resolved; the dog\'s coat pattern tells you: solid = KB, patterned/sable/tan-points = ky/ky'

    elif locus == 'A':
        if ASIP is None:
            return '?', '?', 'low', 'The A locus could not be read from this sample.'
        return ASIP['alleles'][0], ASIP['alleles'][1], ASIP['confidence'], ASIP['interpretation']

    elif locus == 'B':
        # Count brown CHROMOSOMES, not variants: bs + max(bd, bc). bc rides in cis on nearly
        # every bd chromosome (full-depth SRA genomes), so bc het + bd het is ONE brown copy
        # (Cosmo, 18x: bc 0|1 + bd 10/3 reads, black nose). bs never carries bc; bs + bd hets
        # are trans unless a read carries both. bs/bd are read-only (not in the panel); bc is
        # imputed, replaced by reads when >=5 cover it. A single variant read (conf 'low')
        # can make a dog a possible carrier but never completes a b/b on its own.
        bc_call = next((c for c in calls if c['locus'] == 'B' and c['pos'] == BC_POS
                        and c['found'] and c['n_alt'] is not None), None)
        bc_reads = BC_EVIDENCE['n_alt'] + BC_EVIDENCE['n_ref']
        if bc_reads >= 5:
            a, r = BC_EVIDENCE['n_alt'], BC_EVIDENCE['n_ref']
            bc, bc_how = (0 if a == 0 else 2 if r == 0 else 1), f'read directly ({a} variant / {r} reference reads)'
        elif bc_call:
            bc, bc_how = bc_call['n_alt'], 'imputed'
        else:
            bc, bc_how = None, None
        rc = {c['effect'].split('(')[1][:2]: c for c in B_READ_CALLS}   # 'bs' / 'bd'
        d = {k: (rc[k]['n_alt'] if k in rc else 0) for k in ('bs', 'bd')}
        strict = {k: (d[k] if k in rc and rc[k]['conf'] != 'low' else 0) for k in d}
        cov = {'bs': BS_EVIDENCE['n_alt'] + BS_EVIDENCE['n_ref'], 'bd': BD_EVIDENCE['n_del'] + BD_EVIDENCE['n_ref']}
        # bs copies from the catalogue-reference imputation (with the reads at the site) when < 3 reads cover it.
        cr = CATREF.get('cat349') if CATREF else None
        bs_cr = None
        if cr and cov['bs'] < 3:
            bs_cr = _crc.decide(_crc.posterior(cr['gp'], BS_EVIDENCE['n_ref'], BS_EVIDENCE['n_alt']), 'coat')
            if bs_cr:
                d['bs'] = strict['bs'] = bs_cr[0]
                cov['bs'] = 3              # the bs site counts as checked
            elif _crc.conflicted(cr['gp'], BS_EVIDENCE['n_ref'], BS_EVIDENCE['n_alt']):
                return '?', '?', 'low', ('Not determined: the TYRP1 bs brown site imputed from the DNA around it and this '
                                         'dog\'s own read(s) there disagree, and the sequencing depth is too low to settle it')
        if bc is None and not rc and cov['bs'] < 3 and cov['bd'] < 3:
            return '?', '?', 'low', 'TYRP1 brown alleles not assessable at this sequencing depth'
        cis_sd = bool(BS_BD_PHASE and BS_BD_PHASE['both'] > 0
                      and BS_BD_PHASE['both'] >= BS_BD_PHASE['bs_only'] + BS_BD_PHASE['bd_only'])
        # basd, be and bh (rare, breed-specific, >= 2 variant reads each) add brown copies.
        n_extra = sum(c['n_alt'] for c in B_EXTRA)
        def count(dd):
            if cis_sd and dd['bs'] == 1 and dd['bd'] == 1:
                return min(2, max(1, bc or 0) + n_extra)
            return min(2, dd['bs'] + max(dd['bd'], bc or 0) + n_extra)
        n, n_strict = count(d), count(strict)
        # Is the dog's other chromosome actually checked? Only if both read-only sites have reads.
        resolved = cov['bs'] >= 3 and cov['bd'] >= 3
        rb_used = [c for c in B_READ_CALLS if c['n_alt'] > 0 and not (bs_cr and '(bs)' in c['effect'])]
        names = [f"{k} ({rc[k]['source'][11:-1]})" for k in ('bs', 'bd') if k in rc and not (k == 'bs' and bs_cr)]
        if bs_cr and bs_cr[0]:
            names.insert(0, f'bs p.Gln331* ({bs_cr[0]} cop{"y" if bs_cr[0] == 1 else "ies"}, {CATREF_NOTE})')
        if bc:
            names.insert(0, f'bc p.Cys41Ser ({bc_how}, {bc} cop{"y" if bc == 1 else "ies"})')
        names += [f"{c['name']} ({c['variant_reads']} variant / {c['reference_reads']} reference reads)" for c in B_EXTRA]
        found = ('Brown variants found: ' + '; '.join(names) + '.') if names else ''
        cis_note = (' bc and bd are counted as one brown chromosome copy when both are present — '
                    'bc rides on the bd chromosome in most dogs.') if bc and d['bd'] else ''
        if cis_sd:
            cis_note += f" bs and bd were seen on the same read ({BS_BD_PHASE['both']} reads), so they count as one copy."
        def _cap(a1, a2, conf, interp):
            if rb_used:
                conf = min([conf] + [c['conf'] for c in rb_used], key=lambda x: CONF_RANK[x])
            return a1, a2, conf, (interp + ' ' + found + cis_note).strip()
        if n_strict == 2:
            hom = any(v == 2 for v in strict.values()) or bc == 2 or any(c['n_alt'] == 2 for c in B_EXTRA)
            return _cap('b', 'b', 'high' if hom else 'medium',
                'Brown/liver eumelanin (b/b): both TYRP1 copies carry a brown allele — black pigment '
                'becomes brown; nose and pads liver/brown.')
        if n_strict == 1:
            if n == 2:
                return _cap('b', '?', 'low', 'At least one brown copy (b); a single read suggests a brown '
                    'variant on the other copy as well, which this depth cannot confirm. Liver nose = brown (b/b).')
            if not resolved:
                return _cap('b', '?', 'low', 'One brown copy (b). The other copy could not be checked for the '
                    'bs and bd brown variants at this sequencing depth, so the dog may be a carrier (black nose) '
                    'or brown (liver nose).')
            return _cap('B', 'b', 'medium', 'Carrier (B/b): one brown allele detected. Pigment stays black '
                '(black nose and pads); puppies may inherit brown if the other parent also carries it.')
        if n == 1:
            return _cap('B', 'b', 'low', 'Possible carrier (B/b): one brown variant seen in a single read. '
                'Pigment expected black; a liver nose would mean the dog is brown.')
        if resolved and bc is not None:
            return 'B', 'B', 'high', 'No brown alleles detected (B/B) — black eumelanin, black nose and pads'
        return 'B', 'B', 'medium', ('No brown alleles detected (B/B) — black eumelanin, black nose and pads. '
            'The bs and bd brown variants are read directly and had few reads at this depth.')

    elif locus == 'D':
        d_by_pos = {c['pos']: c['n_alt'] for c in calls
                    if c['locus'] == 'D' and c['allele'] == 'd' and not c.get('extra')
                    and c['found'] and c['n_alt'] is not None}
        if not d_by_pos:
            return '?', '?', 'low', 'MLPH dilute alleles not found in Dog10K panel'
        # d3 (read directly) joins only once d1/d2 are known, so it can add a copy but never
        # stand in for the main dilute alleles.
        d_by_pos.update({c['pos']: c['n_alt'] for c in calls
                         if c['locus'] == 'D' and c.get('extra') and c['found'] and c['n_alt'] is not None})
        any_hom = any(n == 2 for n in d_by_pos.values())
        n_het_sites = sum(1 for n in d_by_pos.values() if n == 1)
        if any_hom or n_het_sites >= 2:
            return 'd', 'd', 'high', 'Dilute coat (d/d) — black→blue, brown→isabella'
        if n_het_sites == 1:
            return 'D', 'd', 'high', 'Carrier for dilute (D/d) — full pigment expressed'
        return 'D', 'D', 'high', 'No dilute alleles detected (D/D) — full pigment'

    elif locus == 'M':
        ev = MERLE_EVIDENCE
        no_merle_breeds = MERLE_BREED_SHARE is not None and MERLE_BREED_SHARE < MERLE_BREED_MAX
        pct = round(100 * (MERLE_BREED_SHARE or 0))
        breed_note = ("none of the dog's ancestry comes from breeds that carry merle" if pct == 0 else
                      f"only {pct}% of the dog's ancestry comes from breeds that carry merle")
        if not ev:
            if no_merle_breeds:
                return 'm', 'm', 'medium', f'Not merle (m/m): no read data at the PMEL junction, but {breed_note}.'
            return 'm', 'm', 'low', 'Merle (PMEL SINE insertion) not assessable — no read data at the PMEL junction'
        nc, ns = ev['n_clip'], ev['n_span']
        if nc == 0 and no_merle_breeds:
            seen = (f'no merle insertion in the {ns} read{"" if ns == 1 else "s"} spanning the PMEL junction' if ns
                    else 'no read spans the PMEL junction')
            return 'm', 'm', 'high' if ns >= 2 else 'medium', f'Not merle (m/m): {seen}, and {breed_note}.'
        if nc >= 2:
            if ns == 0 and nc >= 3:
                return 'M*', 'M*', 'low', ('Merle-type SINE insertion detected on both read sets ({} clipped, 0 spanning reads) — '
                    'likely two merle-family alleles. The class (cryptic to full merle) requires a specialized '
                    'length test.').format(nc)
            return 'M*', 'm', 'medium' if nc >= 3 else 'low', ('Merle-type SINE insertion detected ({} clipped vs {} clean reads at the '
                'PMEL junction). The dog carries a merle-family allele; whether it shows as merle depends on the '
                'insertion length (cryptic merle looks solid), which requires a specialized test.').format(nc, ns)
        if nc == 1:
            return 'm', '?', 'low', ('One read hints at a merle-type insertion ({} clean reads) — inconclusive at this '
                'sequencing depth; a targeted merle test would resolve it.').format(ns)
        if ns >= 5:
            return 'm', 'm', 'medium', 'No merle insertion seen across {} reads spanning the PMEL junction (m/m).'.format(ns)
        if ns >= 2:
            return 'm', 'm', 'low', ('No merle insertion seen, but only {} reads span the PMEL junction — a merle allele '
                'could be missed at this depth.').format(ns)
        return 'm', '?', 'low', 'Too few reads at the PMEL junction to assess merle at this sequencing depth.'

    elif locus == 'H':
        # Report harlequin only alongside merle status: H is invisible without
        # a merle allele, and merle itself is often unassessable at low depth.
        ev = MERLE_EVIDENCE
        if ev and ev['n_clip'] >= 2:
            merle_note = (' This dog also carries a merle-family allele, so the harlequin '
                          'pattern would be expressed.')
        elif ev and ev['n_clip'] == 0 and ev['n_span'] >= 5:
            merle_note = (' This dog shows no merle allele, so harlequin would not be visible — '
                          'a carrier only, relevant when breeding to merles.')
        else:
            merle_note = (' Merle is not assessable at this sequencing depth, so whether the '
                          'pattern would show cannot be determined from this data alone.')
        counts = H_EVIDENCE or {}
        n_ref, n_alt = counts.get(H_REF, 0), counts.get(H_ALT, 0)
        total = n_ref + n_alt
        # Imputed genotype at the site — display context and weak corroboration
        # only (a 0|0 here proves nothing; see H_EVIDENCE comment).
        imp = next((c for c in calls if c['locus'] == 'H' and c['found']
                    and c.get('n_alt') is not None), None)
        imp_alt = imp['n_alt'] if imp else 0
        if n_alt >= 2 or (n_alt == 1 and imp_alt >= 1):
            return ('H', 'h', 'medium' if n_alt >= 3 else 'low',
                f'Harlequin allele detected: {n_alt} of {total} reads carry PSMB7 p.Val49Gly. '
                f'Harlequin is dominant but only visible on a merle coat, and H/H is embryonic '
                f'lethal, so harlequins are always H/h.' + merle_note)
        if n_alt == 1:
            return ('H?', 'h', 'low',
                f'One of {total} reads carries the harlequin PSMB7 p.Val49Gly allele — suggestive '
                f'but not conclusive at this depth; a targeted harlequin test would resolve it.'
                + merle_note)
        if imp_alt >= 1:
            return ('H?', 'h', 'low',
                'Imputation suggests a harlequin (PSMB7 V49G) allele but no sequencing read '
                'confirms it — treat as unconfirmed; a targeted harlequin test would resolve it.'
                + merle_note)
        # No ALT evidence anywhere. Confidence in h/h comes from read depth
        # alone — the imputed 0|0 is uninformative for an allele this rare.
        if n_ref >= 5:
            return ('h', 'h', 'medium',
                f'No harlequin allele in {n_ref} reads at the PSMB7 p.49 site (h/h).')
        if n_ref >= 2:
            return ('h', 'h', 'low',
                f'No harlequin allele in the {n_ref} reads covering the PSMB7 p.49 site (h/h), '
                f'but at this depth one chromosome copy can be missed. Harlequin is essentially '
                f'confined to Great Danes and their crosses; for other breeds h/h is the safe call.')
        if n_ref == 1:
            return ('h', '?', 'low',
                'Only one read covers the PSMB7 harlequin site and it shows the non-harlequin '
                'allele — the second chromosome copy is unsampled, so a harlequin (H) allele '
                'cannot be excluded at this sequencing depth. The Dog10K imputation cannot help: '
                'the allele is too rare for the panel (AF ~0.03%). For a dog with harlequin-like '
                'patching, a targeted H-locus test is the definitive answer.' + merle_note)
        return ('?', '?', 'low',
            'No reads cover the PSMB7 harlequin site and the allele is too rare for panel '
            'imputation — H locus not assessable at this sequencing depth.' + merle_note)

    elif locus == 'S':
        n_sp = n_copies('S', 'sp', calls)
        if not any_found('S', calls):
            return '?', '?', 'low', 'MITF spotting variant not found in Dog10K panel'
        if n_sp == 2:
            return 'sp', 'sp', 'medium', 'Piebald spotting (sp/sp) — white markings expected'
        if n_sp == 1:
            return 'S',  'sp', 'medium', 'Carrier for piebald (S/sp) — minimal or no white markings'
        return 'S', 'S', 'medium', 'No piebald allele at MITF queried position'

    elif locus == 'W':
        return '?', '?', 'low', 'KIT extreme white (structural variant) not detectable from SNP data'

    return '?', '?', 'low', 'Unknown locus'

# A locus (ASIP): dog patterns come from two promoter modules (Bannasch et al.
# 2021, Nat Ecol Evol): the hair-cycle promoter haplotype sets sable / agouti /
# tan points and the ventral promoter sets black saddle vs black back; recessive
# black is the coding change p.Arg96Cys. Read-based, validated on Cosmo 18x
# (at/at, as Embark reports) and purebred customer dogs (analysis/asip).
import sys
sys.path.insert(0, os.environ['ASIP_DIR'])
try:
    from asip_locus import call_asip
    ASIP = call_asip(BAM, os.environ['ASIP_HAPS'])
    print(f"ASIP: {ASIP['alleles']} ({ASIP['confidence']}), {ASIP['informative_reads']} informative reads")
except Exception as _e:
    print(f'ASIP caller failed: {_e}')
    ASIP = None

loci_gt = {}
CONF_RANK = {'low': 0, 'medium': 1, 'high': 2}
for locus in ['E', 'K', 'A', 'B', 'D', 'M', 'H', 'S', 'W']:
    a1, a2, conf, interp = call_locus(locus, variant_calls)
    # A locus can never be more confident than the imputed sites it was decided
    # from. At 0.2x a KB/KB "high" came from one site at GP 0.64 backed by a
    # single read, on a dog that is red and white (kit 31231210404804,
    # 2026-09-13). E decided from reads at the p.306 stop is exempt.
    # Catalogue-reference calls (CATREF_NOTE in the text) are exempt too: validated on their own, not on these sites.
    if locus in ('E', 'K', 'B', 'D') and not (locus == 'E' and 'reads at MC1R' in interp) \
            and not (locus == 'K' and 'CBD103 deletion' in interp) and CATREF_NOTE not in interp:
        site_confs = [c['conf'] for c in variant_calls
                      if c['locus'] == locus and c['found'] and c.get('n_alt') is not None
                      and c['source'].startswith('Dog10K imputed')]
        if site_confs and min(CONF_RANK[c] for c in site_confs) < CONF_RANK.get(conf, 0):
            conf = min(site_confs, key=lambda c: CONF_RANK[c])
            interp += (' Imputed at low certainty at this sequencing depth, so treat as provisional; '
                       "the dog's actual coat resolves this.")
    loci_gt[locus] = dict(allele1=a1, allele2=a2, confidence=conf, interpretation=interp)

# ── Rarer E alleles ───────────────────────────────────────────────────────
# e2 and e3 are recessive red like e1, so their copies add to the e copies of the p.306
# call. eA, eH and EG are listed but leave the predicted colour alone: they show only on a
# dog with no E or EM copy, and how they look depends on the K and A loci.
E_EXTRA = [c for c in EXTRA_CALLS if c['locus'] == 'E' and c['found'] and c['n_alt']]
if E_EXTRA:
    g = loci_gt['E']
    a1, a2 = g['allele1'], g['allele2']
    red_extra = sum(c['n_alt'] for c in E_EXTRA if c['name'] in ('e2', 'e3'))
    note = (' Also found: ' + '; '.join(f"{c['n_alt']} cop{'y' if c['n_alt'] == 1 else 'ies'} of {c['effect']} "
                                         f"({c['variant_reads']} variant / {c['reference_reads']} reference reads)"
                                         for c in E_EXTRA) + '.')
    conf = min([g['confidence']] + [c['conf'] for c in E_EXTRA], key=lambda x: CONF_RANK[x])
    if red_extra and [a1, a2].count('e') + red_extra >= 2:
        a1, a2 = 'e', 'e'
        interp = ('Recessive red (e/e): both MC1R copies carry a recessive-red allele — all coat pigment '
                  'is phaeomelanin (cream/yellow/red).' + note)
    elif red_extra:
        known = [a for a in (a1, a2) if a not in ('?', 'e?', 'e')]
        if known:
            a1, a2 = max(known, key=lambda a: a == 'Em'), 'e'
            interp = (f'Carrier for recessive red ({a1}/e): one MC1R copy carries a recessive-red allele and the other '
                      'is functional — eumelanin coat is expressed.' + note)
        else:
            a1, a2, conf = '?', 'e', 'low'
            interp = ('One MC1R copy carries a recessive-red allele; the other copy is not resolved at this depth, '
                      'so the dog may be a carrier or cream/yellow/red. The dog\'s coat colour tells you.' + note)
    else:
        interp = (g['interpretation'] + note + ' These alleles show only on a dog with no E or EM copy, and how '
                  'they look depends on the K and A loci.')
    loci_gt['E'] = {**g, 'allele1': a1, 'allele2': a2, 'confidence': conf, 'interpretation': interp}

# ── Cross-locus E locus validation ────────────────────────────────────────
# When the E locus is unresolved ('e?' — both copies on the non-mask M264V
# background but the causal p.Arg306* stop not covered by reads), use K and B
# to name what the coat would be if a functional copy is present, so the report
# states both scenarios concretely instead of asserting cream/red.
e_gt = loci_gt['E']
if e_gt['allele1'] == 'e?' and e_gt['allele2'] == 'e?':
    k_gt = loci_gt['K']
    b_gt = loci_gt['B']
    has_KB = 'KB' in (k_gt['allele1'], k_gt['allele2'])
    is_bb  = b_gt['allele1'] == 'b' and b_gt['allele2'] == 'b'
    if has_KB and is_bb:
        alt_color = 'chocolate'
    elif has_KB:
        alt_color = 'black'
    elif k_gt['allele1'] in ('ky', '?') and is_bb:
        alt_color = 'chocolate or sable (A locus)'
    else:
        alt_color = 'black or sable (A locus)'
    updated_interp = (
        e_gt['interpretation'] +
        f' If a functional MC1R copy is present, the coat would be {alt_color} '
        f'based on K ({k_gt["allele1"]}/{k_gt["allele2"]}) and '
        f'B ({b_gt["allele1"]}/{b_gt["allele2"]}) loci.'
    )
    loci_gt['E'] = {**e_gt, 'interpretation': updated_interp,
                    'eumelanic_alternative': alt_color}

# ── Phenotype prediction: hierarchical epistasis protocol ─────────────────
# Implements the standard five-locus diagnostic hierarchy:
#   Step 2: B + D  → eumelanin base pigment (black / chocolate / blue / isabella)
#   Step 3 Tier 1: E locus  → e/e = cream/yellow, terminate
#   Step 3 Tier 2: K locus  → KB = solid eumelanin, terminate; kbr = brindle modifier
#   Step 3 Tier 3: A locus  → sable / agouti / tan-points / recessive black

def predict_phenotype(loci_gt):
    e1, e2 = loci_gt['E']['allele1'], loci_gt['E']['allele2']
    k1, k2 = loci_gt['K']['allele1'], loci_gt['K']['allele2']
    a1, a2 = loci_gt['A']['allele1'], loci_gt['A']['allele2']
    b1, b2 = loci_gt['B']['allele1'], loci_gt['B']['allele2']
    d1, d2 = loci_gt['D']['allele1'], loci_gt['D']['allele2']

    # Step 2: eumelanin base pigment (B + D)
    # b/? means one b allele confirmed, second allele unknown (could be B or another b).
    is_bb    = b1 == 'b' and b2 == 'b'
    is_b_unk = (b1 == 'b' and b2 == '?') or (b1 == '?' and b2 == 'b')
    is_dd    = d1 == 'd' and d2 == 'd'
    if is_bb and is_dd:
        eume_color = 'isabella/lilac'
        nose_color = 'isabella/lilac nose and pads'
    elif is_bb:
        eume_color = 'chocolate'
        nose_color = 'liver/brown nose and pads'
    elif is_b_unk and is_dd:
        eume_color = 'isabella/lilac or blue/grey'
        nose_color = 'isabella/lilac or blue/grey nose and pads (b allele status uncertain)'
    elif is_b_unk:
        eume_color = 'chocolate or black'
        nose_color = 'liver/brown or black nose and pads (b allele status uncertain)'
    elif is_dd:
        eume_color = 'blue/grey'
        nose_color = 'blue/grey nose and pads'
    elif b1 == '?' and b2 == '?':
        # B locus not determined (e.g. the imputed bs call and the dog's own reads disagree): name both
        eume_color = 'black or chocolate' if not is_dd else 'blue/grey or isabella/lilac'
        nose_color = ('black or liver/brown nose and pads' if not is_dd else
                      'blue/grey or isabella/lilac nose and pads') + ' (brown locus not determined)'
    else:
        eume_color = 'black'
        nose_color = 'black nose and pads'

    # Step 3 Tier 1: E locus — e/e = recessive red, overrides all other loci
    is_e_hom = e1 == 'e' and e2 == 'e'
    has_em   = 'Em' in (e1, e2)

    # Unresolved E ('e?'): both MC1R copies on the e-compatible background but
    # the causal stop not covered by reads. State both scenarios rather than
    # asserting either one — the owner's eyes resolve it instantly.
    if e1 == 'e?' or (e1 == '?' and e2 == '?'):
        alt_solid = f'solid {eume_color}' if 'KB' in (k1, k2) else f'{eume_color} (patterned by the A locus)'
        base_color = (f'Not resolved at this sequencing depth — either cream/yellow/red (if e/e) '
                      f'or {alt_solid} (if a functional MC1R copy is present). '
                      f'The dog\'s actual coat color tells you which; {nose_color} from B/D loci either way')
        pattern = (f'If e/e: solid phaeomelanin (cream/yellow/red). '
                   f'Otherwise: {alt_solid}. Skin pigment ({nose_color}) comes from B and D loci independently.')
        dilution = 'See B/D loci — applies to the eumelanin scenario'
        return base_color, pattern, dilution

    if is_e_hom:
        base_color = (f'Phaeomelanin — cream / yellow / red '
                      f'(e/e overrides K, A, B loci for coat; {nose_color} from B/D loci)')
        pattern = ('Solid phaeomelanin coat — no eumelanin in hair regardless of K or A locus. '
                   f'Skin pigment ({nose_color}) is determined by B and D loci independently.')
        dilution = 'Not applicable to coat (phaeomelanin unaffected by D locus)'
        return base_color, pattern, dilution

    # Step 3 Tier 2: K locus — KB = solid eumelanin
    has_KB  = 'KB' in (k1, k2)
    has_kbr = 'kbr' in (k1, k2)
    is_ky_hom = k1 == 'ky' and k2 == 'ky'
    mask_note = ' with melanistic mask (Em)' if has_em else ''

    if has_KB:
        base_color = f'Eumelanin — solid {eume_color}'
        pattern = (f'Solid {eume_color}{mask_note} — KB dominant black suppresses A locus entirely. '
                   f'{nose_color.capitalize()}.')
        if loci_gt['K']['confidence'] == 'low':
            base_color = f'Eumelanin — likely solid {eume_color} (K locus provisional)'
            pattern += (' The K call is provisional at this sequencing depth: if the coat shows a pattern '
                        '(sable, tan points, brindle) the dog is ky/ky and the A locus applies.')
        dil_str = (f'Dilute (d/d) — {eume_color} coat' if is_dd
                   else f'Full pigment (D/D or D/d)')
        return base_color, pattern, dil_str

    # Step 3 Tier 3: A locus (reached only when ky/ky or kbr/ky)
    brindle = ' brindled' if has_kbr else ''

    has_Ay = 'ay' in (a1, a2)
    has_aw = 'aw' in (a1, a2)
    has_at = 'at' in (a1, a2)
    is_a   = a1 == 'a' and a2 == 'a'

    dil_str = (f'Dilute (d/d) — {eume_color} eumelanin' if is_dd
               else 'Full pigment (D/D or D/d)')

    if has_Ay:
        base_color = f'Eumelanin base — {eume_color}; phaeomelanin coat (sable/fawn)'
        pattern = (f'{eume_color.capitalize()}-based{brindle} sable/fawn{mask_note} — '
                   f'predominantly phaeomelanin (yellow/red/cream) coat with {eume_color}-tipped hairs. '
                   f'{nose_color.capitalize()}.')
    elif has_aw:
        base_color = f'Eumelanin base — {eume_color}; agouti banding (wolf sable)'
        pattern = (f'{eume_color.capitalize()}-based{brindle} wolf sable / agouti{mask_note} — '
                   f'individual hairs banded with alternating {eume_color} and phaeomelanin. '
                   f'{nose_color.capitalize()}.')
    elif has_at:
        # Black saddle vs black back comes from the ASIP ventral promoter
        # (asip_locus.tan_form); None when the reads do not settle it.
        form = ASIP.get('tan_form') if ASIP else None
        if form == 'saddle':
            base_color = f'Eumelanin — {eume_color} saddle with tan'
            pattern = (f'{eume_color.capitalize()}-based{brindle} saddle-pattern tan points{mask_note} — '
                       f'born mostly {eume_color} with tan points; the tan spreads over the head, legs and '
                       f'shoulders as the dog matures, leaving a {eume_color} saddle on the back '
                       f'(the German Shepherd, Airedale and Beagle pattern). {nose_color.capitalize()}.')
        elif form == 'back':
            base_color = f'Eumelanin — {eume_color} with tan points'
            pattern = (f'{eume_color.capitalize()}-based{brindle} tan points{mask_note} — '
                       f'{eume_color} body that stays {eume_color} into adulthood (the tan does not spread into a '
                       f'saddle), with phaeomelanin markings on muzzle, eyebrows, chest, inner ears, and lower legs '
                       f'(the Doberman and Rottweiler pattern). {nose_color.capitalize()}.')
        else:
            base_color = f'Eumelanin — {eume_color} with tan points'
            pattern = (f'{eume_color.capitalize()}-based{brindle} tan points{mask_note} — '
                       f'{eume_color} body with phaeomelanin markings on muzzle, eyebrows, chest, '
                       f'inner ears, and lower legs. {nose_color.capitalize()}.')
    elif is_a:
        base_color = f'Eumelanin — solid {eume_color} (recessive black)'
        pattern = (f'Solid {eume_color}{mask_note} via recessive black (a/a) — '
                   f'A locus bypasses phaeomelanin expression entirely. {nose_color.capitalize()}.')
    else:
        base_color = f'Eumelanin base — {eume_color} (A locus undetermined)'
        pattern = (f'{eume_color.capitalize()}-based{brindle} coat{mask_note}; '
                   f'A locus pattern not determined at this sequencing depth (sable, agouti or tan points). '
                   f'{nose_color.capitalize()}.')

    if k1 == '?' and k2 == '?':
        # K locus not determined: dominant black (KB) would hide the A-locus pattern above, so name both
        base_color = (f'Not resolved at this sequencing depth — either solid {eume_color} (if the dog carries '
                      f'dominant black, KB) or: {base_color[0].lower()}{base_color[1:]}')
        pattern = f'If KB: solid {eume_color}{mask_note}. Otherwise: {pattern}'
    return base_color, pattern, dil_str

base_color, pattern, dilution = predict_phenotype(loci_gt)

# IRF4: check CNV data
try:
    with open(f'{PUB}/cnv_homdel.json') as _f:
        cnv = json.load(_f)
    irf4_dels = [g for r in cnv.get('regions', [])
                 for g in r.get('disrupted_genes', []) if 'IRF4' in g]
    if irf4_dels:
        irf4_note = ('IRF4 deletion detected — associated with progressive graying/silvering '
                     'of eumelanin pigment, particularly visible in dark-coated dogs')
    else:
        irf4_note = 'No IRF4 deletion detected in this sample.'
except Exception:
    irf4_note = 'IRF4 deletion status unknown (CNV data unavailable)'

overall_conf = ('medium'
    if all(loci_gt[l]['confidence'] in ('high', 'medium') for l in ['E', 'K', 'B', 'D'])
    else 'low')

e_gt = loci_gt['E']
validation_warning = None

# ── Build per-locus output ────────────────────────────────────────────────
loci_result = {}
for locus in ['E', 'K', 'A', 'B', 'D', 'M', 'H', 'S', 'W']:
    info = LOCUS_INFO[locus]
    g    = loci_gt[locus]
    obs  = []
    for vc in variant_calls:
        if vc['locus'] != locus or not vc['found'] or vc.get('extra'): continue   # extras: own list below
        ov = {'pos': vc['pos'], 'source': vc['source'], 'effect': vc['effect']}
        if vc.get('n_alt') is not None:
            ov.update(gt=vc.get('gt',''), n_alt=vc['n_alt'],
                      ref=vc.get('ref',''), alt=vc.get('alt',''))
        if vc.get('gp'):
            ov['gp'] = [round(x,3) for x in vc['gp']]
            ov['max_gp'] = round(vc['max_gp'], 3)
        # GLIMPSE2's INFO/RAF is the ALT allele frequency in the reference
        # panel (per its own header), not the REF frequency — no 1-x flip.
        if vc.get('raf') is not None:
            ov['af'] = round(vc['raf'], 4)
        if vc.get('bam_counts'):
            ov['bam_counts'] = vc['bam_counts']
            ov['depth'] = vc['total_reads']
        obs.append(ov)

    locus_entry = {
        'gene': info['gene'], 'chrom': info['chrom'],
        'name': info['name'], 'role': info['role'],
        'phenotype_contribution': info['phenotype_contribution'],
        'alleles_reference': ALLELES_REFERENCE[locus],
        'predicted_alleles': [g['allele1'], g['allele2']],
        'confidence': g['confidence'],
        'interpretation': g['interpretation'],
        'observed_variants': obs,
    }
    if g.get('eumelanic_alternative'):
        locus_entry['eumelanic_alternative'] = g['eumelanic_alternative']
    if locus == 'K' and KB_EVIDENCE:
        locus_entry['read_evidence'] = KB_EVIDENCE
    if locus == 'A' and ASIP:
        locus_entry['read_evidence'] = {k: ASIP[k] for k in ('informative_reads', 'class_post', 'hcp_reads',
                                                            'tag_reads', 'r96c_reads', 'vp_reads')}
    if locus == 'B':
        locus_entry['read_evidence'] = {'bs': BS_EVIDENCE, 'bd': BD_EVIDENCE, 'bc': BC_EVIDENCE,
                                        **({'bs_bd_phase': BS_BD_PHASE} if BS_BD_PHASE else {})}
        for c in B_READ_CALLS:
            obs.append({'pos': c['pos'], 'source': c['source'], 'effect': c['effect'], 'n_alt': c['n_alt']})
    extra = [c for c in EXTRA_CALLS if c['locus'] == locus]
    if extra:
        # one row per rarer allele, called or not, for the "other variants tested" list in the app
        locus_entry['extra_alleles'] = [
            {'name': c['name'], 'pos': c['pos'], 'effect': c['effect'], 'copies': c['n_alt'],
             'confidence': c['conf'], 'source': c['source'],
             'variant_reads': c['variant_reads'], 'reference_reads': c['reference_reads']} for c in extra]
    loci_result[locus] = locus_entry

coat = {
    'summary': {
        'predicted_base_color': base_color,
        'predicted_pattern': pattern,
        'predicted_dilution': dilution,
        'predicted_white': 'Not detectable from SNP data (S locus limited; W requires structural variant)',
        'predicted_merle': loci_gt['M']['interpretation'],
        'predicted_harlequin': loci_gt['H']['interpretation'],
        'overall_confidence': overall_conf,
        **({'validation_warning': validation_warning} if validation_warning else {}),
        'caveat': ('E, B, D loci called from Dog10K GLIMPSE2 imputed BCF (causal SNPs); K (dominant black) is read directly from the reads at the CBD103 deletion. '
                   'A (sable, agouti, tan points, recessive black) is read from the reads across the ASIP promoter haplotypes and coding changes, so at low sequencing depth it is often not determined. '
                   'Merle (M) is screened from reads at the PMEL insertion site (the exact merle class needs a length test); extreme white (W) requires PCR or long-read. '
                   'Harlequin (H, PSMB7 V49G) is called from direct reads — the allele is too rare for panel imputation — and is only expressed on a merle background. '
                   'Commercial tests (Embark, Wisdom Panel) cover additional alleles.'),
        'irf4_note': irf4_note,
    },
    'loci': loci_result,
    'method': (f'Coat color genotyping from GLIMPSE2 Dog10K imputed BCF (min GP={MIN_GP}). '
               'Causal SNPs queried at known canFam4 positions; BAM pileup fallback for sites not in panel. '
               'B counts brown TYRP1 chromosome copies as bs + max(bd, bc): bs/bd read from the BAM, bc '
               '(p.Cys41Ser) imputed or read directly at >=5 reads; bc rides in cis on bd chromosomes, bs and bd '
               'are trans unless one read carries both. D (d1/d2) heterozygotes are handled as compound hets. '
               'Harlequin (H, PSMB7 p.V49G chr9:58614853 T>G, Clark et al. 2011) called from BAM reads: '
               'the allele is near-absent from the Dog10K panel (AF~0.0003), so imputation returns ref/ref even for true carriers.'),
}
with open(f'{PUB}/coat_color.json', 'w') as f:
    json.dump(coat, f, indent=2)
print('coat_color.json written')
for locus, g in loci_gt.items():
    print(f"  {locus}: {g['allele1']}/{g['allele2']} ({g['confidence']})")
PYEOF

fi # end stage 13

if (( FROM_STAGE <= 13 && TO_STAGE >= 13 )); then
# ── Stage 13b2: AMY2B (pancreatic amylase) copy number from read depth ───
# Diploid copies of the ~15 kb amylase unit vs GC-matched two-copy windows on chr6
# (analysis/traits/amy2b.py). Needs the full markdup.bam: sites.bam lacks the control windows.
log "=== Stage 13b2: AMY2B copy number ==="
if [[ -s "$OUT/markdup.bam" ]]; then
    "$DATA_PYTHON" "$D/analysis/traits/amy2b.py" "$OUT/markdup.bam" "$PUB/amy2b_result.json" --fasta "$FASTA" \
      || log "  WARNING: AMY2B stage failed — amy2b_result.json not written"
else log "  markdup.bam missing — AMY2B skipped"; fi
fi # end stage 13b2

if (( FROM_STAGE <= 13 && TO_STAGE >= 13 )); then
# ── Stage 13c: panel v3 genetic-health calls (on by default since 2026-11-14; PANEL_V3=0 turns it off) ───
# Scores this kit against the frozen cohort fit in reference_panel/panel_v3 (per-breed allele frequencies, read
# errors, SV depth components: analysis/omia/panel_v3_breed_prior.py score) and rewrites omia_result.json against
# reference_json/omia_variants_v3.json. The app's condition catalogue has been the panel v3 one since 2026-11-06
# and every published report carries these calls, so new kits get them too. Stage 8's file is kept as
# $OUT/omia_result.stage8.json, so a stage-13 rerun starts again from it.
if [[ "${PANEL_V3:-1}" == "1" ]]; then
    log "=== Stage 13c: Panel v3 genetic-health calls ==="
    PV3_MODEL="${PANEL_V3_MODEL:-$D/reference_panel/panel_v3}"
    PV3_BAM="$OUT/markdup.bam"
    if [[ -s "$PV3_BAM" && -s "$PV3_MODEL/bp_model.npz" && -s "$REF_JSON/omia_variants_v3.json" && -s "$PUB/omia_result.json" ]]; then
        # a stage-8 file has no panel v3 calls yet: (re)take it as the base
        grep -q '"panel_v3"' "$PUB/omia_result.json" || cp "$PUB/omia_result.json" "$OUT/omia_result.stage8.json"
        if FASTA="$FASTA" DATA_PYTHON="$DATA_PYTHON" bash "$D/analysis/omia/panel_v3_kit.sh" "$DOG_LOWER" "$PV3_BAM"                "$IMPUTED_BCF" "$PUB" "$PV3_MODEL" "$OUT/panel_v3/kit"            && "$DATA_PYTHON" "$D/analysis/omia/panel_v3_breed_prior.py" score "$PV3_MODEL" "$OUT/panel_v3/kit" "$OUT/panel_v3/score"            && "$DATA_PYTHON" "$D/analysis/omia/panel_v3_apply.py" "$OUT/panel_v3/score" "$REF_JSON/omia_variants_v3.json"                "$DOG_LOWER" "$OUT/omia_result.stage8.json" "$OUT/panel_v3/omia_result.json" "$PUB/coat_color.json"; then
            cp "$OUT/panel_v3/omia_result.json" "$PUB/omia_result.json"
            log "  omia_result.json rewritten with panel v3 calls"
            # RPGRIP1 cord1, PNPLA1, ABCA4, KLKB1: the pileup misses their carriers, so panel v3 holds them; they are
            # called from the variant's own sequence in the reads instead (analysis/omia/seq_allele_caller.py, 2026-11-15)
            if [[ -s "$PV3_MODEL/seq_prior.json" ]]; then
                printf '%s\t%s\n' "$DOG_LOWER" "$PV3_BAM" > "$OUT/panel_v3/seqcall.bams"
                printf '%s\t%s\n' "$DOG_LOWER" "$PUB" > "$OUT/panel_v3/seqcall.pub"
                if "$DATA_PYTHON" "$D/analysis/omia/seq_allele_caller.py" count "$OUT/panel_v3/seqcall.bams" "$OUT/panel_v3/seqcall_counts.tsv" \
                   && "$DATA_PYTHON" "$D/analysis/omia/seq_allele_caller.py" apply "$PV3_MODEL/seq_prior.json" "$OUT/panel_v3/seqcall_counts.tsv" "$OUT/panel_v3/seqcall.pub"; then
                    log "  sequence caller: cord1/PNPLA1/ABCA4/KLKB1 called"
                else log "  WARNING: sequence caller failed — those four stay not determined"; fi
            fi
        else log "  WARNING: panel v3 scoring failed — omia_result.json left as stage 8 wrote it"; fi
    else log "  panel v3 model, catalogue, markdup.bam or omia_result.json missing — panel v3 skipped"; fi
fi
# Catalogue-reference entries of the Genetic Health / traits table (MC1R, TYRP1 bs, KRT71, ATP7B; KB stays the read
# call): rewritten from the same posterior the coat and trait cards use, so the table and the cards agree.
if [[ -n "${CATREF_CALLS:-}" && -s "${CATREF_CALLS:-}" && -s "$PUB/omia_result.json" ]]; then
    CR_READS="{}"; [[ -s "${CATREF_READS:-}" ]] && CR_READS="$CATREF_READS"
    "$DATA_PYTHON" "$D/analysis/imputation_panel/v3/catref_omia_apply.py" "$CATREF_CALLS" "$PUB/omia_result.json" \
        "$PUB/omia_result.json" "$CR_READS" "$PUB/coat_color.json" 2>&1 | sed 's/^/  /' | tee -a "$LOG" \
      || log "  WARNING: catalogue-reference omia rewrite failed"
fi
fi # end stage 13c

if (( FROM_STAGE <= 13 && TO_STAGE >= 13 )); then
# ── Stage 13b: single-gene physical traits (Embark-style Traits section) ───
# Coat length/curl/furnishings/shedding, muzzle, bobtail, dewclaws, muscling,
# eye colour, size genes, altitude, appetite, ear carriage. Imputed sites first, reads for
# the rest (indels, insertions, copy-number events). analysis/traits/.
# Runs after 13c: the leg-length (FGF4), hair-ridge and SGK3 cards take the dog's
# Panel v3 call from omia_result.json so they match the Genetic Health report.
log "=== Stage 13b: Single-gene traits ==="
TRAIT_BAM="$OUT/markdup.bam"; [[ -s "$TRAIT_BAM" ]] || TRAIT_BAM="$OUT/sites.bam"
if [[ -s "$REF_JSON/trait_catalog.json" && ( -s "$IMPUTED_BCF" || -s "$TRAIT_BAM" ) ]]; then
    "$DATA_PYTHON" "$D/analysis/traits/trait_stage.py" "$REF_JSON/trait_catalog.json" "$PUB/traits_result.json" \
        $( [[ -s "$IMPUTED_BCF" ]] && echo --bcf "$IMPUTED_BCF" ) $( [[ -s "$TRAIT_BAM" ]] && echo --bam "$TRAIT_BAM" ) $( [[ -s "$PUB/omia_result.json" ]] && echo --omia "$PUB/omia_result.json" ) \
        $( [[ -n "${CATREF_CALLS:-}" && -s "${CATREF_CALLS:-}" ]] && echo --catref "$CATREF_CALLS" ) \
      || log "  WARNING: trait stage failed — traits_result.json not written"
    # Eye colour card: combines the coat calls (B, D, merle, piebald) with the cocoa, albinism and
    # ALX4 trait cards into traits_result.json -> eye_colour (no genotyping; coat_color.json is final here).
    if [[ -s "$PUB/traits_result.json" && -s "$PUB/coat_color.json" ]]; then
        "$DATA_PYTHON" "$D/analysis/traits/eye_colour.py" "$PUB/coat_color.json" "$PUB/traits_result.json" >> "$LOG" 2>&1 \
          || log "  WARNING: eye colour not added to traits_result.json"
    fi
else log "  trait catalogue or inputs missing — traits skipped"; fi
fi # end stage 13b

# Stages 15-17 had no FROM_STAGE guard at all, so they ran on every resume
# regardless of what was asked. TO_STAGE could not stop them either.
if (( FROM_STAGE <= 15 && TO_STAGE >= 15 )); then
# ── Stage 15: Oral microbiome (MetaPhlAn4) ───────────────────
log "=== Stage 15: Oral microbiome (MetaPhlAn4) ==="
BAM_FOR_MICRO="$OUT/markdup.bam"
UNMAPPED_FQ="$OUT/${DOG_LOWER}_unmapped.fastq"
MICRO_OUT="$OUT/${DOG_LOWER}_metaphlan.txt"
MICRO_BT2="$OUT/${DOG_LOWER}_metaphlan.mapout.bz2"

    [[ -f "$BAM_FOR_MICRO" ]] || die "markdup.bam not found at $BAM_FOR_MICRO"
    [[ -f "$MICROBIOME_REF" ]] || die "Microbiome reference CSV not found at $MICROBIOME_REF"

    # Extract unmapped reads to avoid OOM on large BAMs
    log "  Extracting unmapped reads from BAM…"
    "$ENV_GENOMICS/bin/samtools" fastq -f 4 -@ 4 "$BAM_FOR_MICRO" > "$UNMAPPED_FQ"
    N_READS=$(wc -l < "$UNMAPPED_FQ")
    log "  Unmapped reads: $((N_READS/4)) ($(wc -c < "$UNMAPPED_FQ" | awk '{printf "%.1f", $1/1e6}') MB)"

    METAPHLAN_LOG="$OUT/${DOG_LOWER}_metaphlan_stderr.log"
    # A site may point at an existing database (a shared cluster copy, or one
    # downloaded separately) instead of MetaPhlAn's default per-install location.
    # The database is ~34GB extracted, so this avoids fetching it per environment.
    MPA_DB_ARG=()
    if [[ -n "${METAPHLAN_DB:-}" ]]; then
        [[ -d "$METAPHLAN_DB" ]] || die "METAPHLAN_DB set but not a directory: $METAPHLAN_DB"
        # MetaPhlAn 4.2 renamed --bowtie2db to --db_dir; the old name is rejected.
        MPA_DB_ARG=(--db_dir "$METAPHLAN_DB")
        # Pin the index too, or MetaPhlAn ignores db_dir and fetches "latest".
        [[ -n "${METAPHLAN_INDEX:-}" ]] && MPA_DB_ARG+=(--index "$METAPHLAN_INDEX")
        log "  Using MetaPhlAn database: $METAPHLAN_DB"
    fi
    # Ensure MetaPhlAn4's Python bin is in PATH so its helper scripts (read_fastx.py) can be found
    export PATH="$(dirname "$METAPHLAN_BIN"):$PATH"
    log "  Running MetaPhlAn4…"
    if [[ -f "$MICRO_BT2" ]]; then
        if bzip2 -t "$MICRO_BT2" 2>/dev/null; then
            log "  Reusing existing mapout: $MICRO_BT2"
            "$METAPHLAN_BIN" "$MICRO_BT2" ${MPA_DB_ARG[@]+"${MPA_DB_ARG[@]}"} \
                --input_type mapout \
                --nproc 4 \
                -o "$MICRO_OUT" 2>"$METAPHLAN_LOG" \
            || { log "  MetaPhlAn4 error:"; cat "$METAPHLAN_LOG" | head -20 | while read -r l; do log "    $l"; done; die "MetaPhlAn4 failed"; }
        else
            log "  Mapout truncated — removing and re-running from FASTQ"
            rm -f "$MICRO_BT2"
            "$METAPHLAN_BIN" "$UNMAPPED_FQ" ${MPA_DB_ARG[@]+"${MPA_DB_ARG[@]}"} \
                --input_type fastq \
                --mapout "$MICRO_BT2" \
                --nproc 4 \
                -o "$MICRO_OUT" 2>"$METAPHLAN_LOG" \
            || { log "  MetaPhlAn4 error:"; cat "$METAPHLAN_LOG" | head -20 | while read -r l; do log "    $l"; done; die "MetaPhlAn4 failed"; }
        fi
    else
        "$METAPHLAN_BIN" "$UNMAPPED_FQ" ${MPA_DB_ARG[@]+"${MPA_DB_ARG[@]}"} \
            --input_type fastq \
            --mapout "$MICRO_BT2" \
            --nproc 4 \
            -o "$MICRO_OUT" 2>"$METAPHLAN_LOG" \
        || { log "  MetaPhlAn4 error:"; cat "$METAPHLAN_LOG" | head -20 | while read -r l; do log "    $l"; done; die "MetaPhlAn4 failed"; }
    fi

    log "  Computing microbiome JSONs…"
    # Pin to an interpreter that has the data-science stack. Bare `python3` here
    # resolves to the genomics env (prepended to PATH by Stage 10), which lacks
    # pandas — so a fresh run reaches this point without it while a resume-from-15
    # does not. Probe explicit candidates for the full stack.
    _site_python="${DATA_PYTHON:-}"
    DATA_PYTHON=""
    for cand in "$_site_python" /usr/bin/python3 "$(command -v python3 || true)"; do
        if [ -n "$cand" ] && [ -x "$cand" ] && "$cand" -c 'import pandas,numpy,scipy,sklearn' 2>/dev/null; then
            DATA_PYTHON="$cand"; break
        fi
    done
    [ -n "$DATA_PYTHON" ] || die "No python3 with pandas/numpy/scipy/sklearn found for microbiome analysis"
    log "  Using python: $DATA_PYTHON"
    "$DATA_PYTHON" - << PYEOF 2>&1 | while IFS= read -r l; do log "  [py] $l"; done; [ "${PIPESTATUS[0]}" -eq 0 ] || die "Microbiome Python block failed"
import json, re, math, datetime
import numpy as np
from scipy.stats import percentileofscore, entropy
from sklearn.linear_model import RidgeCV, ElasticNetCV

PUB      = "$PUB"
OUT      = "$OUT"
DOG      = "$DOG_NAME"
MICRO_OUT = "$MICRO_OUT"
REF_PANEL = "$MICROBIOME_REF"
ACTUAL_AGE = "$DOG_ACTUAL_AGE"

# ── 1. Parse MetaPhlAn4 output ─────────────────────────────
RANK_MAP = {'k':'k','p':'p','c':'c','o':'o','f':'f','g':'g','s':'s','t':'t'}

def short_name(clade):
    parts = clade.split('|')
    last = parts[-1]
    return re.sub(r'^[a-z]__', '', last).replace('_', ' ')

taxa = {'kingdom':[],'phyla':[],'classes':[],'orders':[],'families':[],'genera':[],'species':[]}
rank_to_key = {'k':'kingdom','p':'phyla','c':'classes','o':'orders',
               'f':'families','g':'genera','s':'species'}
total_classified = 0.0

with open(MICRO_OUT) as fh:
    for line in fh:
        if line.startswith('#'): continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 2: continue
        clade = parts[0]
        # MetaPhlAn 4.2.4+ added NCBI_tax_id as col 1; abundance is col 2 if present, else col 1
        pct = float(parts[2]) if len(parts) >= 3 and parts[1].replace('|','').isdigit() else float(parts[1])
        ranks = [seg.split('__')[0] for seg in clade.split('|')]
        deepest = ranks[-1]
        if deepest not in rank_to_key: continue
        entry = {'clade': clade, 'rank': deepest,
                 'name': short_name(clade),
                 'relative_abundance': round(pct, 6),
                 'estimated_reads': None}
        taxa[rank_to_key[deepest]].append(entry)
        if deepest == 'k' and 'Bacteria' in clade:
            total_classified = pct

# Sort each rank by abundance descending
for k in taxa:
    taxa[k].sort(key=lambda x: -x['relative_abundance'])

n_species = len(taxa['species'])
n_reads_total = 0
with open("$OUT/pipeline.log") as lf:
    for line in lf:
        if 'reads_processed' in line.lower() or 'Total reads' in line:
            pass  # best-effort; leave as 0

# Scale all relative_abundance values to % of all reads
scale = total_classified / 100.0
for key in taxa:
    for entry in taxa[key]:
        entry['relative_abundance'] = round(entry['relative_abundance'] * scale, 6)

micro_result = {
    'sample': DOG.lower(),
    'run_date': datetime.date.today().isoformat(),
    'db_version': 'mpa_vJan25_CHOCOPhlAnSGB_202503',
    'total_classified_pct': round(total_classified, 4),
    **taxa,
}
with open(f'{PUB}/microbiome_result.json', 'w') as fh:
    json.dump(micro_result, fh, indent=2)
print(f"microbiome_result.json: {n_species} species, {total_classified:.2f}% classified")

# ── 2. Reference panel: the 96 cohort dogs, processed by THIS pipeline ─────
# Replaces the 1,045-sample MetaPhlAn 3.18 CSV. That reference was larger but
# taxonomically incompatible: the version gap meant the age model matched only
# ~16 of its 62 features for a typical sample, and diversity percentiles were
# meaningless. Here every feature matches by construction — same MetaPhlAn,
# same database, same read handling.
with open(REF_PANEL) as fh:
    _panel = json.load(fh)
panel_dogs = _panel['dogs']
sp_filtered = sorted({c for d in panel_dogs for c in d['species']})
print(f"Panel: {len(panel_dogs)} dogs, {len(sp_filtered)} species features "
      f"(db {_panel['meta'].get('db_version','?')})")

# ── 3. This dog's species dict (% of classified bacteria) ──
kiki_species = {}
for sp in taxa['species']:
    kiki_species[sp['clade']] = round(sp['relative_abundance'] / scale, 6)
matched_features = [f for f in sp_filtered if f in kiki_species]
print(f"Matched features: {len(matched_features)}")

# ── 4. Age prediction (RidgeCV on the cohort) ──────────────
# Panel v2 contains this cohort's own dogs: never train on the sample being
# scored (self-inclusion leaks the label and flatters the prediction).
aged = [d for d in panel_dogs
        if d.get('age') is not None
        and len([v for v in d['species'].values() if v]) >= 5
        and str(d.get('sample', '')).lower() != "$DOG_LOWER".lower()]
# Two conditions under which the prediction must not be made.
#
# Too few aged dogs: the model is fiction.
#
# Platform mismatch: validated directly on this cohort. Four MGI (100bp)
# samples scored against the Illumina (151bp) panel all predicted ~+5 years
# over baseline, with near-identical per-feature contributions for a
# 2.5-year-old and a 9-year-old — the model reads the batch shift as age, and
# no per-sample statistic we tried (range, centroid or nearest-neighbour
# distance) can detect the shift. Read length is the fingerprint we have.
# The UI shows no age card when the file carries null.
MIN_AGED = 20
_panel_rl = set(_panel['meta'].get('read_lengths_bp') or [])
_sample_rl = None
try:
    with open(f'{PUB}/qc_result.json') as _qf:
        _sample_rl = json.load(_qf).get('read_length_bp')
except Exception:
    pass
_platform_ok = not _panel_rl or _sample_rl is None or int(_sample_rl) in _panel_rl
# MICROBIOME_AGE_FORCE=1 (env) overrides the read-length guard for a deliberate
# cross-platform run (e.g. 150bp DNBSEQ vs the 151bp panel). The estimate may
# then carry a batch shift; the result records that it was forced.
_age_forced = ("${MICROBIOME_AGE_FORCE:-0}" == "1") and not _platform_ok
if _age_forced:
    print(f"WARNING: read length {_sample_rl}bp not in panel {sorted(_panel_rl)} — age prediction FORCED by MICROBIOME_AGE_FORCE=1")
    _platform_ok = True
skip_reason = None
_sample_n_sp = len([v for v in kiki_species.values() if v])
if len(aged) < MIN_AGED:
    skip_reason = f"only {len(aged)} panel dogs have ages (<{MIN_AGED})"
elif _sample_n_sp < 5:
    skip_reason = f"only {_sample_n_sp} species detected in this sample (<5) — profile too sparse to score"
elif not _platform_ok:
    skip_reason = (f"read length {_sample_rl}bp vs panel {sorted(_panel_rl)} — "
                   f"cross-platform age prediction reads batch shift as age")
if skip_reason:
    print(f"WARNING: age prediction skipped — {skip_reason}")
    with open(f'{PUB}/microbiome_age_result.json', 'w') as fh:
        fh.write('null')
else:
    X_ref = np.log10(np.array([[d['species'].get(f, 0.0) for f in sp_filtered]
                               for d in aged]) + 1e-5)
    y_ref = np.array([d['age'] for d in aged])

    # ElasticNet for the pooled 600+-dog panel (validated 2026-09-01: CV MAE
    # 2.12y r 0.67 vs Ridge 2.30y r 0.61); RidgeCV kept for small panels
    # where ElasticNet's sparsity is unstable.
    if len(aged) >= 100:
        try:
            model = ElasticNetCV(l1_ratio=[.1, .5, .9], n_alphas=20, max_iter=5000, cv=5)
        except TypeError:  # sklearn >=1.9 renamed n_alphas -> alphas=<int>
            model = ElasticNetCV(l1_ratio=[.1, .5, .9], alphas=20, max_iter=5000, cv=5)
        model_name = 'ElasticNetCV (log10, prevalence>10%, pooled panel)'
    else:
        model = RidgeCV(alphas=[0.01,0.1,1,10,100], cv=5)
        model_name = 'RidgeCV (log10, prevalence>10%, cohort panel)'
    model.fit(X_ref, y_ref)

    from sklearn.model_selection import cross_val_score
    cv_r2  = cross_val_score(model, X_ref, y_ref, cv=5, scoring='r2').mean()
    cv_mae = -cross_val_score(model, X_ref, y_ref, cv=5, scoring='neg_mean_absolute_error').mean()

    kiki_vec = np.array([kiki_species.get(f, 0.0) for f in sp_filtered])
    kiki_vec_log = np.log10(kiki_vec + 1e-5).reshape(1,-1)
    pred_age = float(model.predict(kiki_vec_log)[0])

    coef_pairs = sorted(zip(sp_filtered, model.coef_), key=lambda x: -abs(x[1]))[:10]
    top_species = [{'name': re.sub(r'.*\|s__', '', f).replace('_', ' '), 'coefficient': round(c, 5)}
                   for f, c in coef_pairs]

    age_result = {
        'predicted_age_years': round(pred_age, 2),
        'cv_r2':               round(cv_r2,  3),
        'cv_mae_years':        round(cv_mae, 3),
        'n_training_samples':  len(aged),
        'n_species_features':  len(sp_filtered),
        'n_features_matched': len(matched_features),
        'model':               model_name,
        'reference':           f"{len(aged)} reference dogs with known ages, same pipeline and database",
        'top_species':         top_species,
    }
    if ACTUAL_AGE:
        try:
            age_result['actual_age_years'] = float(ACTUAL_AGE)
        except ValueError:
            pass
    if _age_forced:
        age_result['platform_note'] = (f"Read length {_sample_rl}bp differs from the reference panel "
                                       f"({sorted(_panel_rl)}bp); estimate forced across platforms and may carry a batch shift.")

    with open(f'{PUB}/microbiome_age_result.json', 'w') as fh:
        json.dump(age_result, fh, indent=2)
    print(f"microbiome_age_result.json: predicted={pred_age:.1f} yrs "
          f"(cv_r2={cv_r2:.2f}, mae={cv_mae:.2f} on {len(aged)} dogs)")

# ── 5. Pathobionts and diversity vs the cohort ─────────────
PATHOBIONTS = {
    's__Porphyromonas_gulae':          ('red',    'canine periodontal disease'),
    's__Tannerella_forsythia':         ('red',    'periodontal disease'),
    's__Porphyromonas_cangingivalis':  ('red',    'canine periodontitis'),
    's__Porphyromonas_canoris':        ('orange', 'canine oral disease'),
    's__Porphyromonas_gingivicanis':   ('red',    'canine periodontitis'),
    's__Treponema_denticola':          ('red',    'periodontal disease'),
    's__Fusobacterium_nucleatum':      ('orange', 'periodontal disease'),
    's__Prevotella_intermedia':        ('orange', 'periodontal disease'),
}

sp_pct_dict = {sp['clade']: sp['relative_abundance'] / scale
               for sp in taxa['species']}

pathobiont_hits = []
for clade_suffix, (color, assoc) in PATHOBIONTS.items():
    pct = 0.0
    for clade, v in sp_pct_dict.items():
        if clade_suffix in clade and '|t__' not in clade:
            pct += v
    if pct > 0:
        name_clean = clade_suffix.replace('s__','').replace('_',' ')
        pathobiont_hits.append({'name': name_clean, 'pct': round(pct,3),
                                'color': color, 'association': assoc})

pathobiont_hits.sort(key=lambda x: -x['pct'])
pathobiont_total = sum(h['pct'] for h in pathobiont_hits)
commensal_pct   = max(0.0, 100.0 - pathobiont_total)

ref_path_vec = np.array([d['pathobiont_pct'] for d in panel_dogs])
path_pct = round(percentileofscore(ref_path_vec, pathobiont_total, kind='rank'), 1)
r_pm, r_pmed, r_p75p, r_p90p = (round(float(x),2) for x in
    [ref_path_vec.mean(), np.median(ref_path_vec),
     np.percentile(ref_path_vec,75), np.percentile(ref_path_vec,90)])

# Diversity vs the cohort. Directly comparable now — same database — so the
# genus-level cross-version matching machinery is gone. The dashboard no longer
# displays these, but they are kept in the JSON for the record.
sample_richness = len(taxa['species'])
_ab = np.array([s['relative_abundance'] for s in taxa['species']])
sample_shannon = round(float(entropy(_ab / _ab.sum())), 4) if len(_ab) else 0.0
ref_rich = np.array([d['richness'] for d in panel_dogs])
ref_shan = np.array([d['shannon'] for d in panel_dogs])

health_result = {
    'sample_richness':        sample_richness,
    'sample_shannon':         sample_shannon,
    'richness_percentile':    round(percentileofscore(ref_rich, sample_richness, kind='rank'), 1),
    'shannon_percentile':     round(percentileofscore(ref_shan, sample_shannon, kind='rank'), 1),
    'ref_richness_p50':       int(np.median(ref_rich)),
    'ref_shannon_p50':        round(float(np.median(ref_shan)), 4),
    'reference':              f"{len(panel_dogs)} cohort dogs, same pipeline and database",
    'pathobiont_burden_pct':  round(pathobiont_total, 3),
    'pathobiont_percentile':  path_pct,
    'commensal_pct':          round(commensal_pct, 3),
    'ref_pathobiont_mean':    r_pm,
    'ref_pathobiont_median':  r_pmed,
    'ref_pathobiont_p75':     r_p75p,
    'ref_pathobiont_p90':     r_p90p,
    'pathobiont_hits':        pathobiont_hits,
}
with open(f'{PUB}/microbiome_health_result.json', 'w') as fh:
    json.dump(health_result, fh, indent=2)
print(f"microbiome_health_result.json: pathobionts={pathobiont_total:.1f}% "
      f"({path_pct}th pct of cohort), richness={sample_richness}")
PYEOF

    log "  Microbiome stage complete."

fi # end stage 15
if (( FROM_STAGE <= 15 && TO_STAGE >= 15 )); then
# ── Stage 15b: Bacterial activity (HUMAnN functional profile) ───────
# "What <dog>'s mouth bacteria are doing": four health-relevant functions
# (breath sulfur compounds, gingipains, nitrate reduction, ammonia) scored as
# percentiles against reference_panel/oral_function_panel.json (built from
# the 2026-10 cohort run, analysis/oral_function/build_oral_function_panel.py).
# Same recipe as that run: unmapped reads capped at 5M, HUMAnN in profile
# mode with the sample's MetaPhlAn table (header patched to the vJun23 name
# HUMAnN 3.9 accepts), UniRef90 -> EC level-4 regroup, CPM. Skipped, not
# fatal, when the HUMAnN environment is absent (Mac) or the sample has fewer
# than ORAL_FUNCTION_MIN_READS microbial reads: the dashboard card simply
# does not render without oral_function_result.json.
log "=== Stage 15b: Bacterial activity (HUMAnN) ==="
HUMANN_ENV="${HUMANN_ENV:-$D/envs/humann}"
HUMANN_DB_DIR="${HUMANN_DB_DIR:-$D/humann_db}"
ORAL_FUNCTION_PANEL="${ORAL_FUNCTION_PANEL:-$D/reference_panel/oral_function_panel.json}"
ORAL_FUNCTION_MIN_READS="${ORAL_FUNCTION_MIN_READS:-1000000}"
HUMANN_READ_CAP="${HUMANN_READ_CAP:-5000000}"
UNMAPPED_FQ="$OUT/${DOG_LOWER}_unmapped.fastq"
MICRO_OUT="$OUT/${DOG_LOWER}_metaphlan.txt"
if [[ "${SKIP_HUMANN:-0}" == "1" ]]; then
    log "  SKIP_HUMANN=1 — bacterial activity card not computed"
elif [[ ! -x "$HUMANN_ENV/bin/humann" ]]; then
    log "  HUMAnN not installed at $HUMANN_ENV — bacterial activity card skipped"
elif [[ ! -f "$ORAL_FUNCTION_PANEL" ]]; then
    log "  Reference panel missing at $ORAL_FUNCTION_PANEL — bacterial activity card skipped"
elif [[ ! -f "$MICRO_OUT" || ! -f "$UNMAPPED_FQ" ]]; then
    log "  MetaPhlAn profile or unmapped reads missing — bacterial activity card skipped"
else
    # Microbial read count = reads MetaPhlAn processed (the cohort's depth measure).
    MICRO_READS=$(grep -m1 -o '^#[0-9]* reads processed' "$MICRO_OUT" | tr -dc '0-9')
    MICRO_READS="${MICRO_READS:-0}"
    log "  Microbial reads: $MICRO_READS (minimum for the card: $ORAL_FUNCTION_MIN_READS)"
    if (( MICRO_READS < ORAL_FUNCTION_MIN_READS )); then
        log "  Below the minimum — bacterial activity card skipped"
        rm -f "$PUB/oral_function_result.json"
    else
        HUMANN_DIR="$OUT/humann"
        rm -rf "$HUMANN_DIR"; mkdir -p "$HUMANN_DIR"
        HUMANN_FQ="$HUMANN_DIR/${DOG_LOWER}_humann_input.fastq"
        # Random cap at HUMANN_READ_CAP reads (fixed seed) so deep kits are
        # comparable with the reference; below the cap every read is kept.
        KEEP_P=$(awk -v n="$MICRO_READS" -v cap="$HUMANN_READ_CAP" 'BEGIN{p=cap/n; if(p>1)p=1; printf "%.6f", p}')
        awk -v p="$KEEP_P" 'BEGIN{srand(11)} NR%4==1{k=(rand()<p)} k' "$UNMAPPED_FQ" > "$HUMANN_FQ"
        log "  HUMAnN input: $(( $(wc -l < "$HUMANN_FQ") / 4 )) reads (keep fraction $KEEP_P)"
        HUMANN_PROFILE="$HUMANN_DIR/${DOG_LOWER}_profile_for_humann.tsv"
        sed 's/mpa_vJan25_CHOCOPhlAnSGB_202503/mpa_vJun23_CHOCOPhlAnSGB_202403/' "$MICRO_OUT" > "$HUMANN_PROFILE"
        HUMANN_LOG="$HUMANN_DIR/humann.log"
        # HUMAnN's env first (its metaphlan wrapper must shadow the real one:
        # HUMAnN parses the last line of `metaphlan --version`), then the
        # genomics env for bowtie2/diamond. OpenBLAS threads pinned to 1 as in
        # the cohort run.
        if ( export PATH="$HUMANN_ENV/bin:$ENV_GENOMICS/bin:$PATH" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; \
             humann --input "$HUMANN_FQ" --output "$HUMANN_DIR" --threads "$NPROC" \
                 --nucleotide-database "$HUMANN_DB_DIR/chocophlan" --protein-database "$HUMANN_DB_DIR/uniref" \
                 --output-basename "$DOG_LOWER" --remove-temp-output --taxonomic-profile "$HUMANN_PROFILE" >"$HUMANN_LOG" 2>&1 \
             && humann_regroup_table -i "$HUMANN_DIR/${DOG_LOWER}_genefamilies.tsv" -g uniref90_level4ec -o "$HUMANN_DIR/${DOG_LOWER}_ec.tsv" >>"$HUMANN_LOG" 2>&1 \
             && humann_renorm_table -i "$HUMANN_DIR/${DOG_LOWER}_ec.tsv" -u cpm -o "$HUMANN_DIR/${DOG_LOWER}_ec_cpm.tsv" >>"$HUMANN_LOG" 2>&1 \
             && humann_renorm_table -i "$HUMANN_DIR/${DOG_LOWER}_pathabundance.tsv" -u cpm -o "$HUMANN_DIR/${DOG_LOWER}_pathabundance_cpm.tsv" >>"$HUMANN_LOG" 2>&1 ); then
            rm -f "$HUMANN_FQ"
            rm -rf "$HUMANN_DIR"/*_humann_temp_* 2>/dev/null || true   # HUMAnN leaves the emptied temp dir behind
            gzip -f "$HUMANN_DIR/${DOG_LOWER}_genefamilies.tsv" 2>/dev/null || true
            python3 "$D/analysis/oral_function/score_oral_function.py" \
                --ec "$HUMANN_DIR/${DOG_LOWER}_ec_cpm.tsv" --profile "$MICRO_OUT" --reads "$MICRO_READS" \
                --panel "$ORAL_FUNCTION_PANEL" --min-reads "$ORAL_FUNCTION_MIN_READS" --out "$PUB/oral_function_result.json" 2>&1 \
                | while IFS= read -r l; do log "  [oral_function] $l"; done
            [[ -f "$PUB/oral_function_result.json" ]] && log "  oral_function_result.json written" \
                || log "  oral_function_result.json not written (see messages above)"
        else
            # A failed HUMAnN run must not sink the report: the rest of the
            # pipeline publishes without the card and the operator sees why here.
            log "  WARNING: HUMAnN failed — bacterial activity card skipped. Last lines:"
            tail -5 "$HUMANN_LOG" 2>/dev/null | while IFS= read -r l; do log "    $l"; done
            rm -f "$HUMANN_FQ" "$PUB/oral_function_result.json"
        fi
    fi
fi

# New-process swabs (MGI / Complete Genomics; read length absent from the cohort panel) are placed on the
# old-lab cohort's scale: the average new-process shift from reference swabs, leaving out this dog, is
# removed and the result reported as a low / typical / high band. Old-process samples are untouched.
"${DATA_PYTHON:-python3}" "$D/analysis/microbiome/platform_adjust.py" "$PUB" --sample "$DOG_LOWER" 2>&1 \
    | while IFS= read -r l; do log "  [platform] $l"; done

fi # end stage 15b
if (( FROM_STAGE <= 16 && TO_STAGE >= 16 )); then
# ── Stage 16: Copy reference JSONs ───────────────────────────
log "=== Stage 16: Copy reference JSONs ==="
# NB: cnv_genes.json is NOT copied here — Stage 10 rebuilds it genome-wide for
# this sample, and copying cosmo's static version over it replaced each dog's
# own CNV gene calls with cosmo's.
for f in centromeres.json genes_1mb.json karyotype_zoom.json; do
    cp "$REF_JSON/$f" "$PUB/$f"
    log "  Copied $f"
done

fi # end stage 16
if (( FROM_STAGE <= 17 && TO_STAGE >= 17 )); then
# ── Stage 17: Publish results ───────────────────────────────
log "=== Stage 17: Publish results ==="

# Every sample publishes the same way: results go to private Blob storage keyed
# by the kit barcode, and the kit is flipped to complete. No git, no site
# rebuild, and the genomic data is never world-readable. The barcode is the
# sample's output_name upper-cased, so the sample sheet needs no extra column.
# QC publish gate. Below QC_PUBLISH_MIN mean depth the sample is HELD for
# operator review instead of queued for publishing — in the registered-first
# relaunch flow, publishing auto-emails the customer, so a bad sample must
# never reach that step unreviewed. Dial via env; cohort context: batch 1+2
# median is 0.8x, so 1.0 holds roughly the lower half — intended as a strict
# starting point for the relaunch while the new lab's depth profile is
# unknown, to be lowered with evidence.
QC_PUBLISH_MIN="${QC_PUBLISH_MIN:-1.0}"
QC_DEPTH=$(python3 -c "import json;print(json.load(open('$PUB/qc_result.json'))['genome_mean_depth'])" 2>/dev/null || echo "")
QC_HOLD=0
# Genotype-coverage gate (stage 7 genotype_qc.json). The tier is recomputed here
# so threshold changes (GQ_* env) apply without rerunning stage 7. FAIL always
# holds; LIMITED holds unless QC_LIMITED_ACTION=publish. Mean depth is only the
# fallback for runs that predate genotype QC.
QC_LIMITED_ACTION="${QC_LIMITED_ACTION:-publish}"
GQ_JSON="$PUB/genotype_qc.json"; [[ -s "$GQ_JSON" ]] || GQ_JSON="$OUT/genotype_qc.json"
GQ_TIER=""
if [[ -s "$GQ_JSON" ]]; then
    GQ_TIER=$(GQ_JSON="$GQ_JSON" GQ_DIR="$D/analysis/qc" python3 - <<'GQEOF' 2>/dev/null || echo ""
import json, os, sys
sys.path.insert(0, os.environ['GQ_DIR'])
import genotype_qc as g
p = os.environ['GQ_JSON']; r = json.load(open(p))
t = g.thresholds(); r['tier'], r['reasons'] = g.tier(r, t); r['thresholds'] = t
json.dump(r, open(p, 'w'), indent=1)
print(r['tier'])
GQEOF
)
fi
if [[ -n "$GQ_TIER" ]]; then
    log "  Genotype QC: $GQ_TIER"
    [[ "$GQ_TIER" == FAIL ]] && QC_HOLD=1
    [[ "$GQ_TIER" == LIMITED && "$QC_LIMITED_ACTION" != publish ]] && QC_HOLD=1
elif [[ -n "$QC_DEPTH" ]] && python3 -c "exit(0 if float('$QC_DEPTH') < float('$QC_PUBLISH_MIN') else 1)"; then
    QC_HOLD=1
fi
# Converted-read hold (see stage 1). Missing check file (older runs) = no hold.
CONV_VERDICT=$(python3 -c "import json;print(json.load(open('$OUT/conversion_check.json'))['verdict'])" 2>/dev/null || echo "")
if [[ "$CONV_VERDICT" == converted || "$CONV_VERDICT" == contaminated ]]; then
    log "  QC HOLD: bisulfite-converted reads in the library ($CONV_VERDICT) — NOT queued for publish"
    OUT="$OUT" PUB="$PUB" SAMPLE="$DOG_NAME" python3 - <<'CONVEOF' || true
import json, os
out, pub, sample = os.environ['OUT'], os.environ['PUB'], os.environ['SAMPLE']
c = json.load(open(f'{out}/conversion_check.json'))
hold = {'sample': sample, 'barcode': sample.upper(), 'verdict': 'CONVERTED READS',
        'converted_fraction': c.get('converted_fraction'), 'conversion_check': c,
        'recommendation': ('Part or all of this library is bisulfite/enzymatic-converted DNA, so genotypes are '
                           'unreliable. Find the kit\'s genome (DW/WGS) delivery and rerun from it, or ask the lab.')}
json.dump(hold, open(f'{pub}/.qc-hold.json', 'w'), indent=1)
with open(f'{pub}/.qc-hold', 'w') as f:
    f.write(f"{sample}\tconverted_fraction={c.get('converted_fraction')}\tCONVERTED READS\n")
CONVEOF
    rm -f "$PUB/.pending-publish"
elif (( QC_HOLD )); then
    if [[ -n "$GQ_TIER" ]]; then
        log "  QC HOLD: genotype coverage $GQ_TIER — NOT queued for publish (operator review)"
    else
        log "  QC HOLD: mean depth ${QC_DEPTH}x < ${QC_PUBLISH_MIN}x — NOT queued for publish (operator review)"
    fi
    # Triage for the operator's lab conversation: plain low depth means a
    # top-up run of the same library fixes it; high duplication or heavy
    # adapter trimming (short fragments) means the library itself is the
    # problem and resequencing deeper won't help.
    PUB="$PUB" OUT="$OUT" SAMPLE="$DOG_NAME" QC_MIN="$QC_PUBLISH_MIN" GQ_JSON="$GQ_JSON" PYTHONIOENCODING=utf-8 python3 - <<'QCEOF' || true
import json, os, math
pub, out, sample = os.environ['PUB'], os.environ['OUT'], os.environ['SAMPLE']
thr = float(os.environ['QC_MIN'])
q = json.load(open(f'{pub}/qc_result.json'))
depth = float(q['genome_mean_depth'])
dup = float(q.get('duplication_rate_pct') or 0)
rl_raw = float(q.get('read_length_bp') or 0)
rl_trim = float(q.get('read_length_after_trimming_bp') or rl_raw)
reads = float(q.get('total_reads_after_qc') or 0)
mapped = float(q.get('reads_mapped') or 0)
mapfrac = mapped / reads if reads else None
gq = None
try: gq = json.load(open(os.environ.get('GQ_JSON', '')))
except Exception: pass
problems = []
if dup > 30:
    problems.append(f'HIGH DUPLICATION ({dup:.0f}%) — low library complexity; deeper sequencing of this library gives diminishing returns. Recommend a new library (or new swab).')
if rl_raw and rl_trim < 0.6 * rl_raw:
    problems.append(f'SHORT FRAGMENTS (reads trim from {rl_raw:.0f} to {rl_trim:.0f} bp) — degraded input DNA; resequencing will not fix this. Recommend a new swab.')
if mapfrac is not None and mapfrac < 0.6:
    problems.append(f'LOW DOG FRACTION ({100*mapfrac:.0f}% of reads map to the dog genome) — bacteria-heavy swab; a top-up works but inefficiently.')
if problems:
    verdict = 'LIBRARY PROBLEM'
    recommendation = ' '.join(problems)
elif gq and gq.get('tier') == 'FAIL' and gq.get('mismatch_pct', 0) > gq['thresholds']['max_mismatch_pct']:
    verdict = 'READS CONTRADICT GENOTYPES'
    recommendation = ('; '.join(gq.get('reasons', [])) + '. Check for converted DNA, contamination or a sample mix-up '
                      'before any top-up.')
elif (gq and gq.get('sites_covered', 0) < 0.2 * gq['thresholds']['limited_sites']) or (not gq and depth <= 0.05):
    verdict = 'NO USABLE DATA'
    recommendation = ('Essentially no dog genotype data (' + (f"{gq['sites_covered']:,} panel SNPs covered" if gq else f'{depth}x')
                      + ') despite normal-looking library metrics — wrong sample type, failed extraction or failed run. '
                      'Investigate before asking for a top-up; a new swab is the likely fix.')
elif gq:
    N, s_cov, target = gq['total_sites'], max(gq['sites_covered'], 1), gq['thresholds']['pass_sites']
    lam = -math.log(1 - min(s_cov, N - 1) / N); lam_t = -math.log(1 - min(target, N - 1) / N)
    factor = max(2, math.ceil(lam_t / lam))
    verdict = 'UNDER-SEQUENCED'
    recommendation = (f"{gq['sites_covered']:,} panel SNPs covered; a full report needs {target:,}. Library metrics look healthy "
                      f'(dup {dup:.0f}%, read length {rl_trim:.0f}bp' + (f', {100*mapfrac:.0f}% dog reads' if mapfrac is not None else '')
                      + f'). Ask the lab for a top-up run of the SAME library: roughly {factor}x the current reads.')
else:
    factor = math.ceil(thr / depth)
    verdict = 'UNDER-SEQUENCED'
    recommendation = (f'Library metrics look healthy (dup {dup:.0f}%, read length {rl_trim:.0f}bp'
                      + (f', {100*mapfrac:.0f}% dog reads' if mapfrac is not None else '') + '). '
                      f'Ask the lab for a top-up run of the SAME library: roughly {factor}x the current reads reaches {thr}x.')
hold = {'sample': sample, 'barcode': sample.upper(), 'mean_depth_x': depth, 'threshold_x': thr,
        'duplication_pct': dup, 'read_length_raw_bp': rl_raw, 'read_length_trimmed_bp': rl_trim,
        'total_reads': int(reads), 'dog_mapped_fraction': round(mapfrac, 3) if mapfrac is not None else None,
        'verdict': verdict, 'recommendation': recommendation, 'genotype_qc': gq}
json.dump(hold, open(f'{pub}/.qc-hold.json', 'w'), indent=1)
with open(f'{pub}/.qc-hold', 'w') as f:
    f.write(f"{sample}\tdepth={depth}\tsites={gq.get('sites_covered') if gq else 'NA'}\t{verdict}\n")
print(f'QC triage: {verdict} — {recommendation[:120]}')
QCEOF
    rm -f "$PUB/.pending-publish"
elif (( PUBLISH_RESULTS )); then
    log "  Publishing $DOG_NAME to Blob storage"
    ( cd "$D/dogs-app" && node scripts/publish-results.mjs "$DOG_NAME" "$PUB" ) \
        || die "Publishing results for $DOG_NAME failed"
else
    # Compute nodes have no outbound internet. Results are staged; publish later
    # from a login node with cluster/publish-pending.sh.
    log "  PUBLISH_RESULTS=0 — results staged at $PUB, not published"
    echo "$DOG_NAME" > "$PUB/.pending-publish"
fi

log " Pipeline complete: $DOG_NAME"
log " Dashboard: kit $(echo "$DOG_NAME" | tr '[:lower:]' '[:upper:]')"
fi # end stage 17
echo "DONE" > "$OUT/pipeline.done"
