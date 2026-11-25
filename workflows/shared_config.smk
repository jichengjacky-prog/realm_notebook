# ═══════════════════════════════════════════════════════════════════════════════
# Shared configuration for all Rosetta Discovery workflow steps.
# Include this AFTER configfile: in each step-specific Snakefile:
#   configfile: "config.yaml"
#   include: "workflows/shared_config.smk"
# ═══════════════════════════════════════════════════════════════════════════════

import os
import re

# ── Paths & parameters (read from config dict, set by configfile: directive) ──
SNAKEFILE_DIR  = workflow.basedir if hasattr(workflow, 'basedir') else os.getcwd()
SHAPEDB_LIST    = config.get("shapedb_list",    "")
TARGET_PDB      = config.get("target_pdb",      "")
ANCHOR_RESIDUES = config.get("anchor_residues", "")
MOTIFS_FILE     = config.get("motifs_file",     "")
OUTPUT_DIR      = config.get("output_dir",      "output")
REALM_LOCATION  = config.get("realm_location",  SNAKEFILE_DIR)
ENAMINE_PATH    = config.get("enamine_path",    "")
PYTHON_BIN      = config.get("python_bin",      "python3.11")
SNAKEMAKE_BIN   = config.get("snakemake_bin",   "snakemake")

# ── Algorithm parameters ─────────────────────────────────────────────────
NUM_CONFORMERS  = config.get("num_conformers",  400)
TOP_N           = config.get("top_n",           10)
BATCH_SIZE      = config.get("batch_size",      10)
MAX_LIGANDS     = config.get("max_ligands",     10)
TOP_HITS        = config.get("top_hits",        0)
ATR             = config.get("atr",             -2.0)
REP             = config.get("rep",             150.0)
DDG             = config.get("ddg",             -9.0)
MIN_MOTIF_RATIO = config.get("min_motif_ratio", 0.25)
MAX_CONFS_PER_SUB = config.get("max_confs_per_sub", 10)

# ── Optional paths ───────────────────────────────────────────────────────
EXTRA_PARAMS    = config.get("extra_params",    "extra_arg/sample_extra_arg")
PRIORITY_DONORS = config.get("priority_donors", "")
LICENSE_KEY     = config.get("license_key",     "")
WEIGHTS_FILE    = config.get("weights_file") or os.path.join(REALM_LOCATION, "function", "discovery", "score_weights.json")
TMP_ROOT        = config.get("tmp_root")     or os.path.join(OUTPUT_DIR, "tmp")

# ── SIF (Singularity Image File) paths ───────────────────────────────────
# Configurable via YAML; fall back to hardcoded defaults under realm_location/sif/
SIF_ROSETTA     = config.get("sif_rosetta")     or os.path.join(REALM_LOCATION, "sif", "rosetta_condensed_9_4_2026_optimized.sif")
SIF_CONFORMATOR = config.get("sif_conformator") or os.path.join(REALM_LOCATION, "sif", "conformator_container.sif")
SIF_SHAPEDB     = config.get("sif_shapedb")     or os.path.join(REALM_LOCATION, "sif", "shapedb_container.sif")

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(TMP_ROOT, exist_ok=True)

# ── Derived paths ────────────────────────────────────────────────────────
BATCHES_DIR = os.path.join(OUTPUT_DIR, "batches")
BATCH_SHARD_SIZE = 1000
PARSE_DONE_FLAG = os.path.join(OUTPUT_DIR, ".parse_shapedb.done")
os.makedirs(BATCHES_DIR, exist_ok=True)

# ── LSF cluster resource defaults ────────────────────────────────────────
# Serial Rosetta compute jobs (the per-chunk arrays) may queue on BOTH the
# long and short queues: `bsub -q "long short"` submits to the first queue
# in the list that can take the job. 8h walltime fits both (short = 8h max).
LSF_QUEUE_ROSETTA    = config.get("lsf_queue_rosetta",    "long short")
LSF_QUEUE_DEFAULT    = config.get("lsf_queue_default",    "short")
LSF_WALLTIME_ROSETTA  = config.get("lsf_walltime_rosetta",  "8:00")
LSF_WALLTIME_DEFAULT  = config.get("lsf_walltime_default",  "4:00")
LSF_MEM_MB_ROSETTA    = int(config.get("lsf_mem_mb_rosetta", 2000))
# Controller/monitor jobs (they submit the Rosetta arrays and then poll for
# up to 48h) stay on the long queue with a long walltime.
LSF_QUEUE_MONITOR    = config.get("lsf_queue_monitor",    "long")
LSF_QUEUE_BOTH   = config.get("lsf_queue_both",    "long short")
LSF_WALLTIME_BOTH =  config.get("lsf_walltime_both",    "8:00")

# Exact execution-host names to exclude from all pipeline LSF submissions.
# Validate before interpolating into shell commands; retain LSF's usual
# type==local restriction when adding the hname string resource.
LSF_EXCLUDE_HOSTS = config.get("lsf_exclude_hosts", [])
if LSF_EXCLUDE_HOSTS is None:
    LSF_EXCLUDE_HOSTS = []
if not isinstance(LSF_EXCLUDE_HOSTS, list):
    raise ValueError("lsf_exclude_hosts must be a YAML list of host names")
if any(not isinstance(host, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", host)
       for host in LSF_EXCLUDE_HOSTS):
    raise ValueError("lsf_exclude_hosts entries must contain only letters, digits, dots, underscores, or hyphens")
LSF_EXCLUDE_HOSTS = list(dict.fromkeys(LSF_EXCLUDE_HOSTS))
LSF_HOST_SELECT = (
    "select[type==local&&" + "&&".join(f"hname!='{host}'" for host in LSF_EXCLUDE_HOSTS) + "] "
    if LSF_EXCLUDE_HOSTS else ""
)

# ── Admission control: ceiling on this user's total live LSF jobs ────────
# This cluster enforces a per-user job limit of short JL/U=512 + long JL/U=800
# = 1,312 live jobs.  Controllers submit their LSF arrays themselves (outside
# Snakemake's accounting), so the master cannot bound the ELEMENTS it creates.
# Each controller therefore admits its own arrays only while the running total
# stays under this ceiling, which lets the master offer as much work as it likes
# without any single fat batch overshooting the limit.
MAX_TOTAL_JOBS = int(config.get("max_total_jobs", 1250))

# ── Helper: batch file path (sharded into subdirectories) ────────────────
def batch_file_path(batch_id):
    shard = int(batch_id) // BATCH_SHARD_SIZE
    shard_dir = os.path.join(BATCHES_DIR, f"{shard:04d}")
    return os.path.join(shard_dir, f"batch_{batch_id}.txt")

# ── Batch slicing support (for large runs) ───────────────────────────────
# Set via --config batch_start=0 batch_end=500 to process a slice.
# When set, BATCH_IDS is generated from start/end without glob_wildcards.
BATCH_START = int(config.get("batch_start", -1))
BATCH_END   = int(config.get("batch_end",   -1))

# ── Helper: discover or generate batch IDs ────────────────────────────────
def discover_batch_ids(pattern_subdir, pattern_file):
    """
    If batch_start/batch_end are set, generate IDs from the range.
    Otherwise, use glob_wildcards to discover from filesystem.
    This avoids expensive NFS globbing for sliced runs.
    """
    if BATCH_START >= 0 and BATCH_END > BATCH_START:
        return [str(i) for i in range(BATCH_START, BATCH_END)]
    # Fallback: glob from filesystem (slow for 30K dirs on NFS)
    ids, = glob_wildcards(os.path.join(TMP_ROOT, pattern_subdir, pattern_file))
    return sorted(ids, key=int)


# ═══════════════════════════════════════════════════════════════════════════════
# Batched (LSF job array) submission for the scoring steps (3 and 7)
# ═══════════════════════════════════════════════════════════════════════════════
# Steps 3 and 7 used to let Snakemake submit ONE LSF job per batch (500 bsub per
# slice, 6000 per full run).  Scoring a batch is cheap, so submission overhead
# dominated.  They now follow the same shape as the Rosetta steps: a single
# slice controller submits ONE `bsub -J smk_scoreN_s<start>[1-N]` array (one
# element == one batch) and waits for it.
#
# The controller submits those elements outside Snakemake's accounting, so it
# admits its own arrays only while this user's live job count stays under
# max_total_jobs (same convention as the step 2/5/6 controllers).
SCORE_SCRIPT = (config.get("score_script")
                or os.path.join(REALM_LOCATION, "utils", "score_round_batch.py"))
# Largest number of elements in a single `bsub` array.  A 500-batch slice needs
# one submission; an unsliced run (all batches in one DAG) is split into
# several arrays submitted one after another.
SCORE_ARRAY_MAX = int(config.get("score_array_max", 500))
# Give up (and fail the slice) if the arrays have not drained after this long.
SCORE_MAX_WAIT_HOURS = int(config.get("score_max_wait_hours", 160))

# Shell for the step 3 / step 7 slice controller.  `__ROUND__` is the Rosetta
# round number (1 or 2) and `__STEP__` is only used in log lines.  Braces that
# belong to the SHELL are doubled here (`${{VAR}}`), exactly as in the other
# Snakefiles, because Snakemake formats this string before the shell sees it;
# only `{params.*}` placeholders stay single.
_SCORE_SLICE_SHELL = r"""
        # ── Slice controller — ONE LSF job array, one element per batch ──
        # Snakemake submits this single job; the controller bsub's the
        # per-batch work itself as an LSF array and waits for it.  It is
        # idempotent: batches whose scores CSV already exists are never
        # resubmitted, so a rerun after a partial failure redoes only the
        # batches that are still missing.
        set -uo pipefail

        ROUND="__ROUND__"
        TMP_DIR="{params.tmp_root}"
        LIST_FILE="$TMP_DIR/.score_round${{ROUND}}_slice_{params.slice_tag}.pending.txt"
        ELEM_LOG_DIR="$TMP_DIR/.score_round${{ROUND}}_slice_{params.slice_tag}_arraylogs"
        mkdir -p "$ELEM_LOG_DIR"

        # ── Pending list: batches of this slice without a scores CSV ──────
        : > "$LIST_FILE"
        for BATCH_ID in {params.ready_ids}; do
            CSV="$TMP_DIR/batch_${{BATCH_ID}}/scores_round${{ROUND}}.csv"
            if [ -s "$CSV" ]; then
                continue
            fi
            echo "$BATCH_ID" >> "$LIST_FILE"
        done
        N=$(wc -l < "$LIST_FILE")
        N=$((N))
        echo "[__STEP__] slice {params.slice_tag}: $N batch(es) still need scoring (round $ROUND)"
        if [ "$N" -eq 0 ]; then
            echo "[__STEP__] nothing to do — every batch in this slice is already scored"
            exit 0
        fi

        # ── Submit the array(s) ──────────────────────────────────────────
        ARRAY_MAX={params.array_max}
        ARRAY_JOB_IDS=()
        OFFSET=0
        while [ "$OFFSET" -lt "$N" ]; do
            TAKE=$(( N - OFFSET ))
            if [ "$TAKE" -gt "$ARRAY_MAX" ]; then
                TAKE=$ARRAY_MAX
            fi

            # Admission control: the master bounds CONTROLLERS via
            # --resources load, but it cannot see the array elements this
            # controller creates.  `bjobs` with no arguments lists exactly
            # this user's live jobs, which is what the per-user limit counts.
            while true; do
                MY_JOBS=$(bjobs -noheader 2>/dev/null | wc -l)
                if [ $(( MY_JOBS + TAKE )) -le {params.max_total_jobs} ]; then
                    break
                fi
                echo "[$(date)] admission: $MY_JOBS live jobs + $TAKE new would exceed {params.max_total_jobs} — waiting 60s"
                sleep 60
            done

            JOB_NAME="smk_score${{ROUND}}_s{params.slice_tag}_o${{OFFSET}}"
            # Keep bsub's output: piping straight into grep throws away the
            # rejection reason (queue limits, bad resource request, ...).
            # The `[1-N]` suffix on the job name is what makes this an LSF job
            # ARRAY — without it bsub runs a single job and the elements never
            # exist (LSB_JOBINDEX would be unset).
            BSUB_OUT=$(bsub \
                -q "{params.child_queue}" \
                -J "${{JOB_NAME}}[1-${{TAKE}}]" \
                -o "$ELEM_LOG_DIR/${{JOB_NAME}}_%I.out" \
                -e "$ELEM_LOG_DIR/${{JOB_NAME}}_%I.err" \
                -M {params.child_mem_mb} -W {params.child_walltime} -n 1 \
                -R "{params.host_select}rusage[mem={params.child_mem_mb}]" \
                "{params.python_bin}" "{params.score_script}" \
                    --round "$ROUND" \
                    --batch-list "$LIST_FILE" \
                    --offset "$OFFSET" \
                    --tmp-root "$TMP_DIR" \
                    --batches-dir "{params.batches_dir}" \
                    --realm "{params.realm}" \
                    --weights-file "{params.weights_file}" \
                2>&1)
            ARRAY_JOB_ID=$(printf '%s\n' "$BSUB_OUT" | sed -n 's/.*Job <\([0-9]*\)>.*/\1/p')
            if [ -z "$ARRAY_JOB_ID" ]; then
                echo "ERROR: bsub returned no array job id for $JOB_NAME ($TAKE elements): $BSUB_OUT"
                exit 1
            fi
            ARRAY_JOB_IDS+=("$ARRAY_JOB_ID")
            FIRST_BATCH=$(sed -n "$(( OFFSET + 1 ))p" "$LIST_FILE")
            LAST_BATCH=$(sed -n "$(( OFFSET + TAKE ))p" "$LIST_FILE")
            echo "[__STEP__] submitted $JOB_NAME[1-$TAKE] ($ARRAY_JOB_ID): batches $FIRST_BATCH..$LAST_BATCH"
            OFFSET=$(( OFFSET + TAKE ))
        done

        # ── Wait for the arrays (same polling convention as step 2/5/6) ───
        echo "[__STEP__] waiting for ${{#ARRAY_JOB_IDS[@]}} array job(s), up to {params.max_wait_hours}h..."
        WAIT_START=$(date +%s)
        ALL_FINISHED=0
        CLEAN_CHECK=0
        while true; do
            NOW=$(date +%s)
            ELAPSED_HRS=$(( (NOW - WAIT_START) / 3600 ))
            if [ "$ELAPSED_HRS" -ge {params.max_wait_hours} ]; then
                echo "WARNING: maximum wait time ({params.max_wait_hours}h) exceeded — breaking out"
                break
            fi

            STILL_RUNNING=0
            for ARRAY_JID in "${{ARRAY_JOB_IDS[@]}}"; do
                # Query by positional job id: `bjobs -J <numeric-id>` matches
                # job NAMES only on this cluster and silently returns nothing.
                # An empty reply means no live element (all DONE/EXIT or aged
                # out), which must not keep the controller waiting forever —
                # hence the two-consecutive-clean-polls guard below.
                ELEM_STATS=$(bjobs -o "stat" -noheader "$ARRAY_JID" 2>/dev/null | tr -d ' ')
                if echo "$ELEM_STATS" | grep -qE 'RUN|PEND|WAIT|USUSP|PSUSP|SSUSP'; then
                    STILL_RUNNING=1
                fi
            done

            if [ "$STILL_RUNNING" -eq 0 ]; then
                CLEAN_CHECK=$(( CLEAN_CHECK + 1 ))
                if [ "$CLEAN_CHECK" -ge 2 ]; then
                    ALL_FINISHED=1
                    break
                fi
            else
                CLEAN_CHECK=0
            fi
            sleep 30
        done

        if [ "$ALL_FINISHED" -ne 1 ]; then
            echo "ERROR: wait loop ended before every array finished — NOT marking slice done"
            exit 1
        fi

        # ── Verify: every pending batch must now have a scores CSV ────────
        DONE=0
        MISSING=0
        while IFS= read -r BATCH_ID; do
            CSV="$TMP_DIR/batch_${{BATCH_ID}}/scores_round${{ROUND}}.csv"
            if [ -s "$CSV" ]; then
                DONE=$(( DONE + 1 ))
            else
                echo "ERROR: batch $BATCH_ID produced no scores_round${{ROUND}}.csv"
                MISSING=$(( MISSING + 1 ))
            fi
        done < "$LIST_FILE"

        echo "[__STEP__] slice {params.slice_tag}: $DONE/$N batch(es) scored, $MISSING missing"
        if [ "$MISSING" -gt 0 ]; then
            echo "ERROR: $MISSING/$N batch(es) unscored — NOT marking slice done"
            exit 1
        fi
        echo "[__STEP__] slice {params.slice_tag} complete (round $ROUND)"
"""


def score_slice_shell(round_num, step_label):
    """Shell for a scoring slice controller (see _SCORE_SLICE_SHELL above)."""
    return _SCORE_SLICE_SHELL.replace("__ROUND__", str(round_num)).replace("__STEP__", step_label)


def score_ready_batch_ids(batch_ids, upstream_flag):
    """Slice batches whose upstream (previous step) done flag exists on disk.

    Keeps DAG building from aborting on a batch that a previous step has not
    produced yet; a genuinely missing flag still fails loudly via the step
    sentinel, which depends on every batch in BATCH_IDS.
    """
    return [b for b in batch_ids
            if os.path.exists(os.path.join(TMP_ROOT, f"batch_{b}", upstream_flag))]
