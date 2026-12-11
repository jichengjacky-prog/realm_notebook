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
CDPKIT_NATIVE_CONVERTER = config.get("cdpkit_native_converter", True)
if type(CDPKIT_NATIVE_CONVERTER) is not bool:
    raise ValueError("cdpkit_native_converter must be a YAML boolean")
TOP_N           = config.get("top_n",           10)
BATCH_SIZE      = config.get("batch_size",      10)
MAX_LIGANDS     = config.get("max_ligands",     10)
TOP_HITS        = config.get("top_hits",        0)
ATR             = config.get("atr",             -2.0)
REP             = config.get("rep",             150.0)
DDG             = config.get("ddg",             -9.0)
ROUND2_DDG      = config.get("round2_ddg", DDG)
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
ROSETTA_CONFORMERS_PER_JOB = int(config.get("lsf_rosetta_conformers_per_job", 0))
ROSETTA_ARRAY_SIZE = int(config.get("lsf_rosetta_array_size", 10))
ROSETTA_CONFORMER_JOB_SCRIPT = os.path.join(REALM_LOCATION, "function", "discovery", "rosetta_conformer_jobs.py")
ROSETTA_CONFORMER_JOB_SHELL = r"""
        if [ {params.conformers_per_job} -gt 0 ]; then
            exec {params.python_bin:q} {params.conformer_job_script:q} controller \
                --done {output.done_flag:q} --batches {params.batches_dir:q} --round {params.round_num} \
                --conformers-per-job {params.conformers_per_job} --array-size {params.rosetta_array_size} \
                --job-limit {params.conformer_job_limit} --target {params.target_pdb:q} \
                --anchors {params.anchor_residues:q} --motifs {params.motifs_file:q} \
                --realm {params.discovery_root:q} --sif {params.sif_rosetta:q} \
                --atr={params.atr:q} --rep={params.rep:q} --ddg={params.ddg:q} \
                --extra={params.extra_params:q} --priority={params.priority_donors:q} \
                --contact-filter={params.contact_filter:q} \
                --selected-ligands={params.selected_ligands:q} \
                --queues {params.rosetta_queue:q} --walltime {params.rosetta_walltime:q} \
                --memory {params.rosetta_mem_mb} --host-select={resources.lsf_host_select:q} \
                > {log:q} 2>&1
        fi
"""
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
# element processes a sequential group of batches) and waits for it.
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
SCORE_BATCHES_PER_TASK = int(config.get("score_batches_per_task", 10))
if SCORE_BATCHES_PER_TASK < 1:
    raise ValueError("score_batches_per_task must be positive")
# Bound simultaneous readers of the shared filesystem. With the pipeline's
# twelve slices, the default permits at most 72 scoring workers per run.
SCORE_ARRAY_CONCURRENCY = int(config.get("score_array_concurrency", min(6, SCORE_ARRAY_MAX)))
if SCORE_ARRAY_MAX < 1 or not 1 <= SCORE_ARRAY_CONCURRENCY <= SCORE_ARRAY_MAX:
    raise ValueError("Expected 1 <= score_array_concurrency <= score_array_max")
# Give up (and fail the slice) if the arrays have not drained after this long.
SCORE_MAX_WAIT_HOURS = int(config.get("score_max_wait_hours", 160))
SCORE_SERIALIZE_ARRAYS = config.get("score_serialize_arrays", False)
if not isinstance(SCORE_SERIALIZE_ARRAYS, bool):
    raise ValueError("score_serialize_arrays must be true or false")
SCORE_ROUND2_SOURCE = config.get("score_round2_source", "placements")
if SCORE_ROUND2_SOURCE not in ("placements", "published"):
    raise ValueError("score_round2_source must be placements or published")

# Shell for the step 3 / step 7 slice controller.  `__ROUND__` is the Rosetta
# round number (1 or 2) and `__STEP__` is only used in log lines.  Braces that
# belong to the SHELL are doubled here (`${{VAR}}`), exactly as in the other
# Snakefiles, because Snakemake formats this string before the shell sees it;
# only `{params.*}` placeholders stay single.
_SCORE_SLICE_SHELL = r"""
        # ── Slice controller — ONE LSF job array, sequential batches per element ──
        # Snakemake submits this single job; the controller bsub's the
        # per-batch work itself as an LSF array and waits for it.  It is
        # idempotent: batches whose scores CSV already exists are never
        # resubmitted, so a rerun after a partial failure redoes only the
        # batches that are still missing.
        set -uo pipefail

        ROUND="__ROUND__"
        TMP_DIR="{params.tmp_root}"
        SERIALIZE_ARRAYS=__SERIALIZE_ARRAYS__
        wait_for_score_arrays() {{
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
                ELEM_STATUS=0
                ELEM_STATS=$(bjobs -o "stat" -noheader "$ARRAY_JID" 2>&1) || ELEM_STATUS=$?
                if [ "$ELEM_STATUS" -ne 0 ] && ! printf '%s\n' "$ELEM_STATS" | grep -qiE '^No (unfinished |matching )?job found|^Job <[0-9]+> is not found'; then
                    echo "WARNING: bjobs failed while checking array $ARRAY_JID: $ELEM_STATS"
                    STILL_RUNNING=1
                elif printf '%s\n' "$ELEM_STATS" | grep -qE 'RUN|PEND|WAIT|USUSP|PSUSP|SSUSP|UNKWN|ZOMBI'; then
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
            return 1
        fi

        }}
        if [ "$SERIALIZE_ARRAYS" = true ]; then
            # This lock spans execution, not only submission. It also protects
            # old masters that launch multiple scoring slices concurrently.
            exec 8>>"$TMP_DIR/.score_execution.lock"
            if [ -O "$TMP_DIR/.score_execution.lock" ]; then
                chmod g+rw "$TMP_DIR/.score_execution.lock" || exit 1
            fi
            flock -x 8 || exit 1
            ACTIVE_ARRAY_FILE="$TMP_DIR/.score_active_array.id"
            if [ -s "$ACTIVE_ARRAY_FILE" ]; then
                ACTIVE_ARRAY_ID=$(cat "$ACTIVE_ARRAY_FILE")
                if ! [[ "$ACTIVE_ARRAY_ID" =~ ^[0-9]+$ ]]; then
                    echo "ERROR: invalid saved scoring array id"; exit 1
                fi
                ARRAY_JOB_IDS=("$ACTIVE_ARRAY_ID")
                # A previous controller may have died with live children.
                wait_for_score_arrays || exit 1
                : > "$ACTIVE_ARRAY_FILE"
            fi
        fi
        # A fresh list belongs to this controller invocation for its lifetime.
        # Never let a retry replace or append to a list used by older arrays.
        LIST_FILE=$(mktemp "$TMP_DIR/.score_round${{ROUND}}_slice_{params.slice_tag}.XXXXXX.pending.txt")
        ELEM_LOG_DIR="$TMP_DIR/.score_round${{ROUND}}_slice_{params.slice_tag}_arraylogs"
        mkdir -p "$ELEM_LOG_DIR"

        # ── Pending list: batches of this slice without a scores CSV ──────
        for BATCH_ID in {params.ready_ids}; do
            CSV="$TMP_DIR/batch_${{BATCH_ID}}/scores_round${{ROUND}}.csv"
            if [ -s "$CSV" ]; then
                continue
            fi
            echo "$BATCH_ID"
        done > "$LIST_FILE"
        N=$(wc -l < "$LIST_FILE")
        N=$((N))
        echo "[__STEP__] slice {params.slice_tag}: $N batch(es) still need scoring (round $ROUND)"
        if [ "$N" -eq 0 ]; then
            echo "[__STEP__] nothing to do — every batch in this slice is already scored"
            exit 0
        fi

        # ── Submit the array(s) ──────────────────────────────────────────
        ARRAY_MAX={params.array_max}
        BATCHES_PER_TASK={params.batches_per_task}
        ARRAY_JOB_IDS=()
        OFFSET=0
        # Serialize admission checks and submissions across scoring slices in
        # this run. Without a lock, all controllers can see the same free slots.
        exec 9>"$TMP_DIR/.score_submission.lock"
        while [ "$OFFSET" -lt "$N" ]; do
            TAKE=$(( (N - OFFSET + BATCHES_PER_TASK - 1) / BATCHES_PER_TASK ))
            if [ "$TAKE" -gt "$ARRAY_MAX" ]; then
                TAKE=$ARRAY_MAX
            fi
            BATCH_TAKE=$(( TAKE * BATCHES_PER_TASK ))
            if [ "$BATCH_TAKE" -gt "$(( N - OFFSET ))" ]; then
                BATCH_TAKE=$(( N - OFFSET ))
            fi

            # Admission control: the master bounds CONTROLLERS via
            # --resources load, but it cannot see the array elements this
            # controller creates.  `bjobs` with no arguments lists exactly
            # this user's live jobs, which is what the per-user limit counts.
            while true; do
                flock -x 9 || exit 1
                JOB_STATUS=0
                JOB_LIST=$(bjobs -noheader -o stat 2>&1) || JOB_STATUS=$?
                if [ "$JOB_STATUS" -ne 0 ] && ! printf '%s\n' "$JOB_LIST" | grep -qiE '^No (unfinished |matching )?job found'; then
                    flock -u 9
                    echo "WARNING: bjobs failed during scoring admission: $JOB_LIST"
                    sleep 60
                    continue
                fi
                MY_JOBS=$(printf '%s\n' "$JOB_LIST" | awk '$1 ~ /^(PEND|RUN|WAIT|PSUSP|USUSP|SSUSP|UNKWN|ZOMBI)$/ {{ n++ }} END {{ print n+0 }}')
                if [ $(( MY_JOBS + TAKE )) -le {params.max_total_jobs} ]; then
                    # Hold the lock until bsub has registered this array.
                    break
                fi
                flock -u 9
                echo "[$(date)] admission: $MY_JOBS live jobs + $TAKE new would exceed {params.max_total_jobs} — waiting 60s"
                sleep 60
            done

            JOB_NAME="smk_score${{ROUND}}_s{params.slice_tag}_o${{OFFSET}}"
            # Keep bsub's output: piping straight into grep throws away the
            # rejection reason (queue limits, bad resource request, ...).
            # The `[1-N]` suffix on the job name is what makes this an LSF job
            # ARRAY — without it bsub runs a single job and the elements never
            # exist (LSB_JOBINDEX would be unset).
            BSUB_STATUS=0
            BSUB_OUT=$(bsub \
                -q "{params.child_queue}" \
                -J "${{JOB_NAME}}[1-${{TAKE}}]%{params.array_concurrency}" \
                -o "$ELEM_LOG_DIR/${{JOB_NAME}}_%J_%I.out" \
                -e "$ELEM_LOG_DIR/${{JOB_NAME}}_%J_%I.err" \
                -M {params.child_mem_mb} -W {params.child_walltime} -n 1 \
                -R "{params.host_select}rusage[mem={params.child_mem_mb}]" \
                "{params.python_bin}" "{params.score_script}" \
                    --round "$ROUND" \
                    --round2-score-source __ROUND2_SCORE_SOURCE__ \
                    --batch-list "$LIST_FILE" \
                    --offset "$OFFSET" \
                    --batches-per-task "$BATCHES_PER_TASK" \
                    --tmp-root "$TMP_DIR" \
                    --batches-dir "{params.batches_dir}" \
                    --realm "{params.realm}" \
                    --weights-file "{params.weights_file}" \
                2>&1) || BSUB_STATUS=$?
            flock -u 9
            ARRAY_JOB_ID=$(printf '%s\n' "$BSUB_OUT" | sed -n 's/.*Job <\([0-9]*\)>.*/\1/p')
            if [ "$BSUB_STATUS" -ne 0 ] || [ -z "$ARRAY_JOB_ID" ]; then
                echo "ERROR: bsub returned no array job id for $JOB_NAME ($TAKE elements): $BSUB_OUT"
                exit 1
            fi
            ARRAY_JOB_IDS+=("$ARRAY_JOB_ID")
            FIRST_BATCH=$(sed -n "$(( OFFSET + 1 ))p" "$LIST_FILE")
            LAST_BATCH=$(sed -n "$(( OFFSET + BATCH_TAKE ))p" "$LIST_FILE")
            echo "[__STEP__] submitted $JOB_NAME[1-$TAKE]%{params.array_concurrency} ($ARRAY_JOB_ID): $BATCH_TAKE batches, up to $BATCHES_PER_TASK per task, batches $FIRST_BATCH..$LAST_BATCH"
            OFFSET=$(( OFFSET + BATCH_TAKE ))
            if [ "$SERIALIZE_ARRAYS" = true ]; then
                printf '%s\n' "$ARRAY_JOB_ID" > "$ACTIVE_ARRAY_FILE" || exit 1
                if [ -O "$ACTIVE_ARRAY_FILE" ]; then
                    chmod g+rw "$ACTIVE_ARRAY_FILE" || exit 1
                fi
                wait_for_score_arrays || exit 1
                : > "$ACTIVE_ARRAY_FILE"
                ARRAY_JOB_IDS=()
            fi
        done

        if [ "$SERIALIZE_ARRAYS" != true ]; then
            wait_for_score_arrays || exit 1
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
    return (_SCORE_SLICE_SHELL.replace("__ROUND__", str(round_num))
            .replace("__STEP__", step_label)
            .replace("__ROUND2_SCORE_SOURCE__", SCORE_ROUND2_SOURCE)
            .replace("__SERIALIZE_ARRAYS__", str(SCORE_SERIALIZE_ARRAYS).lower()))


def score_ready_batch_ids(batch_ids, upstream_flag):
    """Slice batches whose upstream (previous step) done flag exists on disk.

    Keeps DAG building from aborting on a batch that a previous step has not
    produced yet; a genuinely missing flag still fails loudly via the step
    sentinel, which depends on every batch in BATCH_IDS.
    """
    return [b for b in batch_ids
            if os.path.exists(os.path.join(TMP_ROOT, f"batch_{b}", upstream_flag))]
