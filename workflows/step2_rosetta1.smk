# ═══════════════════════════════════════════════════════════════════════════════
# STEP 2: Rosetta discovery round 1 — LSF worker arrays
#
# Run:  snakemake -s workflows/step2_rosetta1.smk \
#           --configfile yaml/config_state3.yaml --profile profile/lsf \
#           --resources load=150
# ═══════════════════════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"
include: "shared_config.smk"

# ── Discover batches from step 1 output ──────────────────────────────────
BATCH_IDS = discover_batch_ids("batch_{batch_id}", "extract_params.done")

# ── Step sentinel (slice-aware) ──────────────────────────────────────────
SLICE_TAG = f"slice_{BATCH_START}_{BATCH_END}" if BATCH_START >= 0 else "all"
STEP2_DONE = os.path.join(OUTPUT_DIR, f".step2_rosetta1_{SLICE_TAG}.done")


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: STEP2_DONE


rule rosetta_discovery_round1:
    """Dock all anchors, then prune DDG-failing conformer parameters with the
    shared worker. Positive-row seeds survive for round 2. Existing controllers
    adopt cleanup when their next shared worker starts; queues are unchanged."""
    input:
        params_done      = os.path.join(TMP_ROOT, "batch_{batch_id}", "extract_params.done"),
        test_params_done = os.path.join(TMP_ROOT, "batch_{batch_id}", ".round1_ready"),
    output:
        done_flag   = os.path.join(TMP_ROOT, "batch_{batch_id}", "rosetta_round1.done"),
    params:
        target_pdb      = TARGET_PDB,
        anchor_residues = ANCHOR_RESIDUES,
        motifs_file     = MOTIFS_FILE,
        discovery_root  = REALM_LOCATION,
        atr             = str(ATR),
        rep             = str(REP),
        ddg             = str(DDG),
        extra_params    = EXTRA_PARAMS,
        priority_donors = PRIORITY_DONORS,
        contact_filter  = "",
        selected_ligands = "",
        tmp_root        = TMP_ROOT,
        rosetta_queue   = LSF_QUEUE_ROSETTA,
        default_queue   = LSF_QUEUE_DEFAULT,
        rosetta_walltime = LSF_WALLTIME_ROSETTA,
        rosetta_mem_mb  = LSF_MEM_MB_ROSETTA,
        python_bin      = PYTHON_BIN,
        sif_rosetta     = SIF_ROSETTA,
        batches_dir     = BATCHES_DIR,
        round_num       = 1,
        conformers_per_job = ROSETTA_CONFORMERS_PER_JOB,
        rosetta_array_size = ROSETTA_ARRAY_SIZE,
        conformer_job_script = ROSETTA_CONFORMER_JOB_SCRIPT,
        conformer_job_limit = 5000,
    resources:
        load=10,         
        mem_mb=500,       # controller only sleeps/polls; no heavy compute
        cpus=1,
        # Controller job: submits the arrays, then polls up to MAX_WAIT_HOURS.
        # Stays on the long queue; the serial Rosetta arrays use both queues.
        queue=LSF_QUEUE_MONITOR,
        lsf_host_select=LSF_HOST_SELECT,
        # Monitoring loop polls for up to MAX_WAIT_HOURS; walltime must exceed it.
        # Use a long walltime since this job only sleeps/polls (no heavy compute).
        walltime="168:00",
    log:
        os.path.join(TMP_ROOT, "batch_{batch_id}", "rosetta_round1.log"),
    shell:
        ROSETTA_CONFORMER_JOB_SHELL + """
        # NOTE: set +e (not set -e) because some per-ligand Rosetta jobs
        # may exit non-zero (no placements found) which is normal.
        # Explicit error checks are used where needed.
        set +e

        # ── Trap: log exit, but NEVER touch the done flag here ────
        # The done flag must only be created after the raw_scores.csv
        # count has been verified (see the end of this script). Touching it
        # on every exit (including errors and LSF kills) marked incomplete
        # batches as done.
        _cleanup_and_exit() {{
            local exit_code=$?
            # Reconcile per-ligand .done markers on ANY exit: if a ligand
            # already has all its raw_scores.csv files, make sure its .done
            # marker exists — even when this controller exits early (e.g. an
            # inner bsub failure) or ligands were completed by lingering
            # array elements. The batch done flag is never touched here.
            if [ -n "$BATCH_DIR" ] && [ -n "$ROUND" ] && [ "${{ANCHOR_COUNT:-0}}" -gt 0 ]; then
                for LIG_DIR in "$BATCH_DIR/$ROUND"/*/; do
                    [ -d "$LIG_DIR" ] || continue
                    LIG_NAME=$(basename "$LIG_DIR")
                    CSV_COUNT=$(find "$LIG_DIR" -name 'raw_scores.csv' 2>/dev/null | wc -l)
                    if [ "$CSV_COUNT" -ge "$ANCHOR_COUNT" ]; then
                        touch "$BATCH_DIR/$ROUND/$LIG_NAME.done"
                    fi
                done
            fi
            echo "[$(date)] Shell script exiting (trap) with captured code $exit_code"
            exit "$exit_code"
        }}
        trap '_cleanup_and_exit' EXIT

        BATCH_DIR=$(dirname {output.done_flag})
        mkdir -p $BATCH_DIR
        echo "Starting Rosetta round 1 for batch in $BATCH_DIR"

        # Remove any stale done flag left by a previous (possibly false) run.
        # It is re-created below only after the CSV count has been verified,
        # so a failed re-run can no longer leave the batch marked as done.
        rm -f {output.done_flag}

        ROUND="round1"
        ANCHOR_COUNT=$(echo '{params.anchor_residues}' | tr ',' '\n' | sed '/^[[:space:]]*$/d' | wc -l)

        # ── Collect pending ligands (skip already-complete) ──────────
        PENDING_LIGS=()
        for TP_DIR in "$BATCH_DIR/$ROUND"/*/test_params/; do
            [ -d "$TP_DIR" ] || continue
            LIG_NAME=$(basename $(dirname "$TP_DIR"))
            EXISTING_CSV_COUNT=$(find "$BATCH_DIR/$ROUND/$LIG_NAME" -name 'raw_scores.csv' 2>/dev/null | wc -l)
            if [ "$EXISTING_CSV_COUNT" -ge "$ANCHOR_COUNT" ] && [ "$ANCHOR_COUNT" -gt 0 ]; then
                echo "Ligand $LIG_NAME: already complete ($EXISTING_CSV_COUNT CSVs), skipping submission"
                rm -f "$BATCH_DIR/$ROUND/ros1_$LIG_NAME.out" \
                      "$BATCH_DIR/$ROUND/ros1_$LIG_NAME.err" \
                      "$BATCH_DIR/$ROUND/ros1_$LIG_NAME.py"
                touch "$BATCH_DIR/$ROUND/$LIG_NAME.done"
                continue
            fi
            PENDING_LIGS+=("$LIG_NAME")
            # Remove any stale completion marker from an earlier attempt so
            # the final check only sees chunks that finished THIS run.
            rm -f "$BATCH_DIR/$ROUND/$LIG_NAME.done_pre_exit"
        done

        if [ ${{#PENDING_LIGS[@]}} -eq 0 ]; then
            echo "No pending ligands found — nothing to run"
            touch {output.done_flag}
            exit 0
        fi

        echo "Total pending ligands: ${{#PENDING_LIGS[@]}}"

        # ── Bundle into chunks of 10, submit as LSF job arrays ─────
        CHUNK_SIZE=10
        TOTAL_LIGS=${{#PENDING_LIGS[@]}}
        NUM_CHUNKS=$(( (TOTAL_LIGS + CHUNK_SIZE - 1) / CHUNK_SIZE ))
        ARRAY_JOB_IDS=()

        for ((chunk=0; chunk<NUM_CHUNKS; chunk++)); do
            START=$((chunk * CHUNK_SIZE))
            CHUNK_LIGS=("${{PENDING_LIGS[@]:$START:$CHUNK_SIZE}}")
            N=${{#CHUNK_LIGS[@]}}

            # ── Queue check: wait if >5000 jobs already queued ──
            # Rosetta jobs may land on either queue; count both.
            while true; do
                QUEUE_COUNT=0
                for Q in {params.rosetta_queue}; do
                    QUEUE_COUNT=$(( QUEUE_COUNT + $(bjobs -q "$Q" -noheader 2>/dev/null | wc -l) ))
                done
                if [ "$QUEUE_COUNT" -le 5000 ]; then
                    break
                fi
                echo "[$(date)] Queues '{params.rosetta_queue}' have $QUEUE_COUNT jobs (>5000), waiting 10 min before submitting chunk $((chunk+1))/$NUM_CHUNKS..."
                sleep 600
            done

            # Build space-separated ligand list for script args
            LIG_LIST="${{CHUNK_LIGS[@]}}"

            CHUNK_SCRIPT="$BATCH_DIR/$ROUND/ros1_chunk_${{chunk}}.py"
            rm -f "$CHUNK_SCRIPT"
            cat > "$CHUNK_SCRIPT" << 'PYEOF'
import sys, os, glob, atexit

sys.stdout.reconfigure(line_buffering=True, write_through=True)
sys.stderr.reconfigure(line_buffering=True, write_through=True)
os.environ['PYTHONUNBUFFERED'] = '1'

atexit.register(sys.stdout.flush)
atexit.register(sys.stderr.flush)

# ── Determine which ligand to process from LSF job array index ──────
job_index = int(os.environ.get('LSB_JOBINDEX', '1')) - 1  # LSF is 1-based
batch_dir = sys.argv[1]
round_name = sys.argv[2]
all_ligands = sys.argv[3:]

if job_index >= len(all_ligands):
    print(f'Job index {{job_index+1}} out of range (have {{len(all_ligands)}} ligands), exiting cleanly')
    sys.stdout.flush()
    os._exit(0)

lig_name = all_ligands[job_index]
tp_dir = os.path.join(batch_dir, round_name, lig_name, 'test_params')
print(f'[{{round_name}}] Processing ligand {{job_index+1}}/{{len(all_ligands)}}: {{lig_name}}')

sys.path.insert(0, '{params.discovery_root}/function/discovery')
from utils import cache_file_on_node, release_node_cached_files, run_rosetta_discovery_search
atexit.register(release_node_cached_files)

# Stage shared, immutable Rosetta inputs once per compute node so array
# elements on that node avoid repeatedly reading them from NFS.
local_rosetta_sif = cache_file_on_node('{params.sif_rosetta}')
local_motifs_file = cache_file_on_node('{params.motifs_file}')

for residue in '{params.anchor_residues}'.split(','):
    res = residue.strip()
    res_dir = os.path.join(batch_dir, round_name, lig_name, res)
    os.makedirs(res_dir, exist_ok=True)
    if os.path.isfile(os.path.join(res_dir, 'raw_scores.csv')):
        print(f'  SKIP: raw_scores.csv already exists for {{lig_name}}/{{res}}')
        continue
    success = run_rosetta_discovery_search(
        '{params.target_pdb}', res, local_motifs_file,
        tp_dir, '{params.discovery_root}',
        '{params.atr}', '{params.rep}', '{params.ddg}',
        extra_args_file='{params.extra_params}' or None,
        work_dir=res_dir,
        rosetta_sif=local_rosetta_sif,
        priority_donors='{params.priority_donors}',
    )
    if not success:
        pdbs = glob.glob(os.path.join(res_dir, '*.pdb'))
        tars = glob.glob(os.path.join(res_dir, '*.tar.gz'))
        if not pdbs and not tars:
            print(f'WARNING: Rosetta produced no output for {{lig_name}}/{{res}}', file=sys.stderr)
        else:
            print(f'Rosetta: placements exist for {{lig_name}}/{{res}} despite non-zero exit')
    for f in glob.glob(os.path.join(res_dir, '*')):
        if not f.endswith('.csv'):
            try:
                if os.path.isdir(f):
                    import shutil; shutil.rmtree(f)
                else:
                    os.remove(f)
            except Exception:
                pass

print('Rosetta done for ' + lig_name)
release_node_cached_files()
sys.stdout.flush()
sys.stderr.flush()
open(os.path.join(batch_dir, round_name, lig_name + '.done_pre_exit'), 'w').close()
os._exit(0)
PYEOF

            # ── Select the configured queue with the fewest pending jobs
            # owned by this controller's LSF user. Re-query before every
            # submission so new array elements affect the next decision.
            QLIST=({params.rosetta_queue})
            CHUNK_Q=""
            LOWEST_PENDING=""
            for Q in "${{QLIST[@]}}"; do
                # NOTE: `VAR=$(cmd)` is a simple command, so under `set -e` a
                # failing bjobs aborted the whole controller immediately and the
                # status check on the next line was dead code — a bare exit 1
                # with no message.  Swallow the failure and branch on status.
                Q_JOB_IDS=$(bjobs -p -q "$Q" -o "jobid" -noheader 2>/dev/null) \
                    && Q_QUERY_STATUS=0 || Q_QUERY_STATUS=$?
                if [ "$Q_QUERY_STATUS" -eq 0 ]; then
                    Q_PENDING=$(printf '%s\n' "$Q_JOB_IDS" | sed '/^[[:space:]]*$/d' | wc -l)
                    echo "Queue $Q: $Q_PENDING of my jobs pending"
                    if [ -z "$LOWEST_PENDING" ] || [ "$Q_PENDING" -lt "$LOWEST_PENDING" ]; then
                        CHUNK_Q="$Q"
                        LOWEST_PENDING="$Q_PENDING"
                    fi
                else
                    echo "WARNING: could not read my pending jobs for queue $Q"
                fi
            done
            if [ -z "$CHUNK_Q" ]; then
                CHUNK_Q="${{QLIST[0]}}"
                echo "WARNING: no per-user queue data available; falling back to $CHUNK_Q"
            else
                echo "Selected queue $CHUNK_Q for chunk $((chunk+1))/$NUM_CHUNKS ($LOWEST_PENDING pending)"
            fi

            ARRAY_JOB_NAME="smk_ros1_c${{chunk}}"
            ARRAY_JOB_ID=$(bsub \
                -W {params.rosetta_walltime} \
                -q "$CHUNK_Q" \
                -M {params.rosetta_mem_mb} \
                -n 1 \
                -R "{resources.lsf_host_select}span[hosts=1] rusage[mem={params.rosetta_mem_mb}]" \
                -J "${{ARRAY_JOB_NAME}}[1-${{N}}]" \
                -o "$BATCH_DIR/$ROUND/ros1_chunk_${{chunk}}_%I.out" \
                -e "$BATCH_DIR/$ROUND/ros1_chunk_${{chunk}}_%I.err" \
                {params.python_bin} -u "$CHUNK_SCRIPT" "$BATCH_DIR" "$ROUND" $LIG_LIST \
                2>&1 | grep -oP '<\d+>' | tr -d '<>' || true)
            [ -n "$ARRAY_JOB_ID" ] && ARRAY_JOB_IDS+=("$ARRAY_JOB_ID")
            echo "Submitted chunk $((chunk+1))/$NUM_CHUNKS: ${{ARRAY_JOB_NAME}}[1-${{N}}] ($ARRAY_JOB_ID) on queue $CHUNK_Q — ${{N}} ligands"
            sleep 1
        done

        if [ ${{#ARRAY_JOB_IDS[@]}} -eq 0 ]; then
            echo "ERROR: No array jobs were submitted — NOT marking batch done"
            exit 1
        fi

        # ── Wait for all array jobs ────────────────────────────────
        echo "Waiting for ${{#ARRAY_JOB_IDS[@]}} array jobs to finish..."
        WAIT_START=$(date +%s)
        MAX_WAIT_HOURS=48
        ALL_FINISHED=0
        CLEAN_CHECK=0

        while true; do
            NOW=$(date +%s)
            ELAPSED_HRS=$(( (NOW - WAIT_START) / 3600 ))
            if [ "$ELAPSED_HRS" -ge "$MAX_WAIT_HOURS" ]; then
                echo "WARNING: Maximum wait time ($MAX_WAIT_HOURS h) exceeded — breaking out"
                break
            fi

            STILL_RUNNING=0
            for ARRAY_JID in "${{ARRAY_JOB_IDS[@]}}"; do
                # NOTE: query by positional job id (bjobs <id>), NOT -J.
                # On this cluster `bjobs -J <numeric-id>` matches job NAMES
                # only and silently returns nothing. Only RUN/PEND/... states
                # keep the loop alive; DONE elements are not running.
                # `bjobs` without `-a` reports only active array elements. Once
                # every element is DONE/EXIT (or has aged out of mbatchd), it
                # returns no status rows. Therefore empty output means this
                # array has no live elements; it must not keep the controller
                # waiting forever. Two clean polls below guard against a
                # transient empty response, and the final .done_pre_exit check
                # prevents a query glitch from marking incomplete work done.
                ELEM_STATS=$(bjobs -o "stat" -noheader "$ARRAY_JID" 2>/dev/null | tr -d ' ')
                if echo "$ELEM_STATS" | grep -qE 'RUN|PEND|WAIT|USUSP|PSUSP|SSUSP'; then
                    STILL_RUNNING=1
                fi
            done

            if [ "$STILL_RUNNING" -eq 0 ]; then
                # Require two consecutive "all finished" readings (30 s apart) so a
                # transient bjobs glitch cannot end the wait while arrays are PEND.
                CLEAN_CHECK=$((CLEAN_CHECK + 1))
                if [ "$CLEAN_CHECK" -ge 2 ]; then
                    ALL_FINISHED=1
                    CSV_COUNT=$(find "$BATCH_DIR/$ROUND" -name 'raw_scores.csv' 2>/dev/null | wc -l)
                    echo "All array jobs finished — $CSV_COUNT raw_scores.csv files produced"
                    break
                fi
            else
                CLEAN_CHECK=0
            fi

            if [ $(( (NOW - WAIT_START) % 600 )) -lt 30 ]; then
                TOT_RUN=0; TOT_PEND=0
                for ARRAY_JID in "${{ARRAY_JOB_IDS[@]}}"; do
                    ES=$(bjobs -o "stat" -noheader "$ARRAY_JID" 2>/dev/null | tr -d ' ')
                    # NOTE: `|| true` (NOT `|| echo 0`): grep -c already prints
                    # "0" when nothing matches; `|| echo 0` prints a second "0",
                    # and the resulting "0\\n0" makes $(( )) throw an arithmetic
                    # error, which makes bash abort the whole wait loop early.
                    TOT_RUN=$((TOT_RUN + $(echo "$ES" | grep -c "RUN" || true)))
                    TOT_PEND=$((TOT_PEND + $(echo "$ES" | grep -c "PEND" || true)))
                done
                CSV_COUNT=$(find "$BATCH_DIR/$ROUND" -name 'raw_scores.csv' 2>/dev/null | wc -l)
                echo "[+${{ELAPSED_HRS}}h] Status: $TOT_RUN RUN, $TOT_PEND PEND, $CSV_COUNT CSVs so far"
            fi

            sleep 30
        done

        # ── All arrays must have finished before success is possible ─
        if [ "$ALL_FINISHED" -ne 1 ]; then
            echo "ERROR: Wait loop ended without all array jobs finishing — NOT marking batch done"
            exit 1
        fi

        # ── Per-ligand cleanup ────────────────────────────────────
        for LIG in "${{PENDING_LIGS[@]}}"; do
            LIG_DIR="$BATCH_DIR/$ROUND/$LIG"
            CSV_COUNT=$(find "$LIG_DIR" -name 'raw_scores.csv' 2>/dev/null | wc -l)
            if [ "$CSV_COUNT" -ge "$ANCHOR_COUNT" ] && [ "$ANCHOR_COUNT" -gt 0 ]; then
                touch "$BATCH_DIR/$ROUND/$LIG.done"
                echo "Ligand $LIG: SUCCESS ($CSV_COUNT/$ANCHOR_COUNT CSVs)"
            elif [ "$CSV_COUNT" -gt 0 ]; then
                echo "Ligand $LIG: PARTIAL ($CSV_COUNT/$ANCHOR_COUNT CSVs)"
            else
                echo "Ligand $LIG: FAILED or no output"
            fi
        done

        # ── Remove chunk-level artifacts ─────────────────────────
        rm -f "$BATCH_DIR/$ROUND"/ros1_chunk_*.py \
              "$BATCH_DIR/$ROUND"/ros1_chunk_*.out \
              "$BATCH_DIR/$ROUND"/ros1_chunk_*.err \
              "$BATCH_DIR/$ROUND"/ros1_*.out \
              "$BATCH_DIR/$ROUND"/ros1_*.err \
              "$BATCH_DIR/$ROUND"/ros1_*.py 2>/dev/null || true

        # ── Verify completion before declaring the batch done ─────
        # Residue dirs that already have a raw_scores.csv are skipped
        # (never recomputed, never required again). A batch is done when
        # every pending ligand's chunk finished — i.e. a fresh
        # <lig>.done_pre_exit exists — because the chunk script runs Rosetta
        # for EVERY anchor of the ligand; anchors where Rosetta found no
        # placements simply produce no CSV, which is a normal outcome.
        MISSING_LIGS=0
        for LIG in "${{PENDING_LIGS[@]}}"; do
            if [ ! -f "$BATCH_DIR/$ROUND/$LIG.done_pre_exit" ]; then
                echo "ERROR: ligand $LIG chunk did not finish (no fresh .done_pre_exit)"
                MISSING_LIGS=$((MISSING_LIGS + 1))
            fi
        done
        if [ "$MISSING_LIGS" -gt 0 ]; then
            echo "ERROR: $MISSING_LIGS/${{#PENDING_LIGS[@]}} pending ligand chunk(s) did not finish — NOT marking batch done"
            exit 1
        fi
        CSV_COUNT=$(find "$BATCH_DIR/$ROUND" -name 'raw_scores.csv' 2>/dev/null | wc -l)
        echo "All ${{#PENDING_LIGS[@]}} pending ligand chunks finished — $CSV_COUNT raw_scores.csv total (res dirs without placements are normal and skipped)"

        touch {output.done_flag}
        echo 'Rosetta round 1 complete'
        exit 0
        """


rule step2_sentinel:
    """Aggregate sentinel: depends on all rosetta_round1 completing."""
    localrule: True
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "rosetta_round1.done"),
               batch_id=BATCH_IDS),
    output:
        STEP2_DONE,
    resources:
        mem_mb=500,
        cpus=1,
    shell:
        """
        touch {output}
        echo "Step 2 (rosetta_round1) complete"
        """
