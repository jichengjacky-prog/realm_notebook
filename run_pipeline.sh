#!/bin/bash
# ═══════════════════════════════════════════════════════════════════════════════
# Rosetta Discovery Pipeline — Modular Step Controller with Batch Slicing
#
# Each step is an independent Snakemake workflow. For batch-heavy steps
# (1,2,3,5,6,7), batches are processed in slices of BATCH_SLICE_SIZE to keep
# DAG building fast (~2s per slice instead of ~5min for all 30K).
#
# Usage:
#   ./run_pipeline.sh [configfile] [start_step] [end_step]
#   ./run_pipeline.sh yaml/config_state3.yaml          # all steps
#   ./run_pipeline.sh yaml/config_state3.yaml 2        # resume from step 2
#   ./run_pipeline.sh yaml/config_state3.yaml 2 5      # steps 2-5 only
# ═══════════════════════════════════════════════════════════════════════════════

set -euo pipefail

CONFIGFILE="${1:-yaml/config_state3.yaml}"
START_STEP="${2:-1}"
END_STEP="${3:-8}"

PROFILE="profile/lsf"
WORKFLOW_DIR="$(dirname "$0")/workflows"
REALM_DIR="$(dirname "$0")"
BATCH_SLICE_SIZE=500      # batches per Snakemake invocation
MAX_CONCURRENT_SLICES=12  # max slices to run simultaneously

# ── Derive paths from config ─────────────────────────────────────────────
# Use the realm_env Python (which has PyYAML) to parse config.
# The local yaml/ directory shadows the PyYAML package for system python3,
# causing "module 'yaml' has no attribute 'safe_load'" errors.
_REALM_PYTHON="${REALM_CONFIG_PYTHON:-/home/ji.cheng4-umw/miniforge3/envs/realm_env/bin/python3.11}"

PYTHON_BIN=$("$_REALM_PYTHON" -c "
import yaml
with open('$CONFIGFILE') as f:
    cfg = yaml.safe_load(f)
print(cfg.get('python_bin', 'python3.11'))
" 2>/dev/null || echo "python3.11")

SNAKEMAKE=$("$_REALM_PYTHON" -c "
import yaml
with open('$CONFIGFILE') as f:
    cfg = yaml.safe_load(f)
print(cfg.get('snakemake_bin', 'snakemake'))
" 2>/dev/null || echo "snakemake")

OUTPUT_DIR=$("$_REALM_PYTHON" -c "
import yaml
with open('$CONFIGFILE') as f:
    cfg = yaml.safe_load(f)
print(cfg.get('output_dir', 'output'))
" 2>/dev/null || echo "output/UNKNOWN_CONFIG_DIR")

# %6 limits each scoring array, not the combined readers from all slices.
# Runs on busy shared storage can reduce scoring slices independently of docking.
SCORE_MAX_CONCURRENT_SLICES=$("$_REALM_PYTHON" - "$CONFIGFILE" "$MAX_CONCURRENT_SLICES" <<'PY'
import sys
import yaml
with open(sys.argv[1]) as handle:
    config = yaml.safe_load(handle)
maximum = int(sys.argv[2])
value = config.get('score_max_concurrent_slices', maximum)
if type(value) is not int or not 1 <= value <= maximum:
    sys.exit(f'score_max_concurrent_slices must be an integer from 1 to {maximum}')
print(value)
PY
)

# ── Ensure output directory exists ──────────────────────────────────────
mkdir -p "$OUTPUT_DIR"

# ── Discover total batch count ───────────────────────────────────────────
# Use subshells with || true to prevent set -eo pipefail from killing the
# script when the directory doesn't exist yet.
TOTAL_BATCHES=$( (find -H "$OUTPUT_DIR/batches" -name "batch_*.txt" 2>/dev/null || true) | wc -l)
if [ "$TOTAL_BATCHES" -eq 0 ]; then
    TOTAL_BATCHES=$( (find "$OUTPUT_DIR/tmp" -maxdepth 2 -name "extract_params.done" 2>/dev/null || true) | wc -l)
fi
echo "Total batches discovered: $TOTAL_BATCHES"

# ── Step sentinel files ──────────────────────────────────────────────────
STEP1_DONE="$OUTPUT_DIR/.step1_extract.done"
STEP2_DONE="$OUTPUT_DIR/.step2_rosetta1.done"
STEP3_DONE="$OUTPUT_DIR/.step3_score1.done"
STEP4_DONE="$OUTPUT_DIR/.round1_compacted.done"
STEP5_DONE="$OUTPUT_DIR/.step5_conformers.done"
STEP6_DONE="$OUTPUT_DIR/.step6_rosetta2.done"
STEP7_DONE="$OUTPUT_DIR/.step7_score2.done"
STEP8_DONE="$OUTPUT_DIR/cleanup.done"

echo "╔══════════════════════════════════════════════════════════════╗"
echo "║   Rosetta Discovery Pipeline — Modular + Sliced            ║"
echo "╠══════════════════════════════════════════════════════════════╣"
echo "║ Config:      $CONFIGFILE"
echo "║ Output dir:  $OUTPUT_DIR"
echo "║ Steps:       $START_STEP → $END_STEP"
echo "║ Slice size:  $BATCH_SLICE_SIZE batches"
echo "║ Total:       $TOTAL_BATCHES batches"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""

# ═══════════════════════════════════════════════════════════════════════════════
# Zombie watchdog — runs in background, kills stuck LSF jobs every 10 min
# ═══════════════════════════════════════════════════════════════════════════════
WATCHDOG_PID=""
WATCHDOG_INTERVAL=600  # 10 minutes between checks
WATCHDOG_LOG="$OUTPUT_DIR/.zombie_watchdog.log"
# A job must be idle for at least this long (seconds) before it is killed.
# Controllers are polling processes (~0 CPU, <100 MB) that legitimately sit
# idle for a long time while their arrays are queued/running, so be tolerant:
# default = 1 hour of no output before bkill. Override via env var.
WATCHDOG_MIN_RUN_SEC="${WATCHDOG_MIN_RUN_SEC:-3600}"
# Controller rules that are NEVER zombie-killed, no matter how idle they
# look. These rules are coordinators: they bsub child jobs/arrays and then
# poll bjobs at ~0.02 CPU / <100 MB for as long as those jobs run (often
# >1 h), which makes the idle heuristic below fire on perfectly healthy jobs
# and abort whole slices. Space-separated rule names, matched against the LSF
# job name "smk.<rule>.<jobid>". Override via env var; set it empty
# (WATCHDOG_SKIP_RULES="") to kill idle jobs of every rule again.
#   rosetta_discovery_round{1,2} — Rosetta slice controllers (steps 2 and 6)
#   score_round{1,2}_slice       — scoring slice controllers (steps 3 and 7)
WATCHDOG_SKIP_RULES="${WATCHDOG_SKIP_RULES:-rosetta_discovery_round1 rosetta_discovery_round2 score_round1_slice score_round2_slice}"

zombie_watchdog() {
    echo "[watchdog] Started (PID $$, interval=${WATCHDOG_INTERVAL}s, min_run=${WATCHDOG_MIN_RUN_SEC}s, skip_rules='${WATCHDOG_SKIP_RULES}')" >> "$WATCHDOG_LOG"
    while true; do
        killed=0
        # Use bjobs -o for clean, machine-parseable output:
        #   jobid stat cpu_peak max_mem run_time job_name
        # Example row:
        #   927288 RUN 1.02 4.5 Gbytes 6015 second(s) smk_ros1_Z4057430206
        while IFS= read -r line; do
            [ -z "$line" ] && continue
            # Parse the 6 space-separated fields (max_mem has an embedded space: "4.5 Gbytes")
            read -r jid stat cpu mem_val mem_unit run_val run_unit jobname \
                < <(echo "$line" | awk '{
                    printf "%s %s %s %s %s %s %s",
                           $1, $2, $3, $4, $5, $6, $7
                    # job_name is everything from field 8 onward (may contain spaces)
                    for (i=8; i<=NF; i++) printf " %s", $i
                    printf "\n"
                }')

            # Only check RUNning snakemake jobs (job name contains "smk")
            [ "$stat" != "RUN" ] && continue
            [[ "$jobname" != *smk* ]] && continue

            # ── Controller exemption ─────────────────────────────────
            # The Rosetta round controllers submit array jobs and poll
            # them, so they legitimately look idle for hours. Never apply
            # the zombie heuristic to them: killing one aborts its batch.
            skip_rule=0
            for _rule in $WATCHDOG_SKIP_RULES; do
                case "$jobname" in
                    *".${_rule}."*) skip_rule=1; break ;;
                esac
            done
            [ "$skip_rule" -eq 1 ] && continue

            # ── Parse runtime (seconds) ──────────────────────────────
            # run_val is the numeric part, e.g. "6015"
            run_sec="${run_val:-0}"
            # Must be idle >= WATCHDOG_MIN_RUN_SEC (default 1h) to avoid
            # false positives on freshly started jobs AND on controllers
            # that are legitimately waiting on their arrays.
            [ "$run_sec" -lt "$WATCHDOG_MIN_RUN_SEC" ] 2>/dev/null && continue

            # ── Parse CPU peak ───────────────────────────────────────
            # cpu is a clean float like "1.02" or "0.00"
            cpu_idle=$(awk -v c="${cpu:-1.0}" 'BEGIN { print (c+0 <= 0.05) ? 1 : 0 }')
            [ "$cpu_idle" -ne 1 ] && continue

            # ── Parse memory ─────────────────────────────────────────
            # mem_val is the numeric part, mem_unit is "Gbytes" or "Mbytes"
            mem_num="${mem_val:-0}"
            mem_unit="${mem_unit:-Mbytes}"
            # Convert to MB for comparison: Gbytes → multiply by 1024
            mem_mb=0
            case "$mem_unit" in
                Gbytes|Gbyte|GB) mem_mb=$(awk -v m="$mem_num" 'BEGIN { printf "%.0f", m * 1024 }') ;;
                Mbytes|Mbyte|MB|*) mem_mb=$(awk -v m="$mem_num" 'BEGIN { printf "%.0f", m }') ;;
            esac
            # Memory must be < 100 MB to qualify as idle/zombie
            [ "$mem_mb" -ge 100 ] 2>/dev/null && continue

            # ── All conditions met: zombie detected ──────────────────
            run_min=$((run_sec / 60))
            echo "[watchdog] $(date '+%H:%M:%S') ZOMBIE: $jid CPU=$cpu MEM=${mem_num}${mem_unit}(${mem_mb}MB) RUNTIME=${run_min}m $jobname -> bkill" >> "$WATCHDOG_LOG"
            bkill "$jid" 2>/dev/null || true
            killed=$((killed + 1))
        done < <(bjobs -r -u ji.cheng4-umw -o "jobid stat cpu_peak max_mem run_time job_name" -noheader 2>/dev/null)

        [ "$killed" -gt 0 ] && echo "[watchdog] Killed $killed zombie(s) this cycle" >> "$WATCHDOG_LOG"
        sleep "$WATCHDOG_INTERVAL"
    done
}

start_watchdog() {
    zombie_watchdog &
    WATCHDOG_PID=$!
    echo "[watchdog] Launched background watchdog (PID $WATCHDOG_PID)" >> "$WATCHDOG_LOG"
}

stop_watchdog() {
    if [ -n "$WATCHDOG_PID" ] && kill -0 "$WATCHDOG_PID" 2>/dev/null; then
        kill "$WATCHDOG_PID" 2>/dev/null || true
        wait "$WATCHDOG_PID" 2>/dev/null || true
        echo "[watchdog] Stopped (PID $WATCHDOG_PID)" >> "$WATCHDOG_LOG"
    fi
}

# Start the watchdog and ensure it's cleaned up on exit
if [ "${REALM_ENABLE_WATCHDOG:-1}" = 1 ]; then
    start_watchdog
    trap 'stop_watchdog' EXIT
fi

# ═══════════════════════════════════════════════════════════════════════════════
# Helper: run a sliced step (iterates over batch slices)
# ═══════════════════════════════════════════════════════════════════════════════
run_sliced_step() {
    local step_num="$1"
    local step_name="$2"
    local workflow_file="$3"
    local sentinel="$4"
    local extra_args="${5:-}"
    local max_slices="$MAX_CONCURRENT_SLICES"
    if [ "$step_num" -eq 3 ] || [ "$step_num" -eq 7 ]; then
        max_slices="$SCORE_MAX_CONCURRENT_SLICES"
    fi

    if [ "$step_num" -lt "$START_STEP" ] || [ "$step_num" -gt "$END_STEP" ]; then
        echo "--- Skipping step $step_num ($step_name) — outside range ---"
        return 0
    fi

    if [ -f "$sentinel" ]; then
        echo "--- Step $step_num ($step_name) already complete ---"
        return 0
    fi

    echo ""
    echo "╔══════════════════════════════════════════════════════════════╗"
    echo "║  STEP $step_num: $step_name (sliced, $BATCH_SLICE_SIZE batches/slice)"
    echo "║  Maximum concurrent slices: $max_slices"
    echo "╚══════════════════════════════════════════════════════════════╝"
    echo ""

    local total_slices=$(( (TOTAL_BATCHES + BATCH_SLICE_SIZE - 1) / BATCH_SLICE_SIZE ))
    local pids=()
    local slice_sentinels=()
    local failed=0

    for ((slice=0; slice<total_slices; slice++)); do
        local start=$((slice * BATCH_SLICE_SIZE))
        local end=$((start + BATCH_SLICE_SIZE))
        if [ "$end" -gt "$TOTAL_BATCHES" ]; then
            end=$TOTAL_BATCHES
        fi

        local slice_sentinel="$OUTPUT_DIR/.step${step_num}_${step_name}_slice_${start}_${end}.done"
        slice_sentinels+=("$slice_sentinel")

        # Skip slice if its sentinel already exists
        if [ -f "$slice_sentinel" ]; then
            echo "--- Slice $((slice+1))/$total_slices (batches $start–$((end-1))) [$step_name] — already done ---"
            continue
        fi

        # Wait for one tracked child and retain its status. Discarding reaped
        # failures here could incorrectly mark an incomplete scoring step done.
        while [ "${#pids[@]}" -ge "$max_slices" ]; do
            if ! wait "${pids[0]}"; then
                failed=1
            fi
            pids=("${pids[@]:1}")
        done

        echo "--- Slice $((slice+1))/$total_slices (batches $start–$((end-1))) [$step_name] launched ---"

        (
            "$SNAKEMAKE" \
                -s "$WORKFLOW_DIR/$workflow_file" \
                --configfile "$CONFIGFILE" \
                --profile "$PROFILE" \
                --keep-going \
                --rerun-incomplete \
                --config batch_start="$start" batch_end="$end" \
                $extra_args \
                2>&1 | tee "$OUTPUT_DIR/step${step_num}_${step_name}_slice${slice}.log"
            exit_code=${PIPESTATUS[0]}
            if [ "$exit_code" -eq 0 ]; then
                touch "$slice_sentinel"
                echo "--- Slice $((slice+1))/$total_slices DONE [$step_name] ---"
            else
                echo "ERROR: Step $step_num slice $slice failed (exit $exit_code)" >&2
                exit "$exit_code"
            fi
        ) &
        pids+=($!)
    done

    # Wait for all remaining slices to finish
    for pid in "${pids[@]}"; do
        if ! wait "$pid"; then
            failed=1
        fi
    done

    if [ "$failed" -ne 0 ]; then
        echo "ERROR: One or more slices of step $step_num failed"
        exit 1
    fi

    # All slices complete — create aggregate sentinel
    touch "$sentinel"
    echo "--- Step $step_num ($step_name) complete ($total_slices slices) ---"
}

# ═══════════════════════════════════════════════════════════════════════════════
# Helper: run a single (unsliced) step
# ═══════════════════════════════════════════════════════════════════════════════
run_step() {
    local step_num="$1"
    local step_name="$2"
    local workflow_file="$3"
    local sentinel="$4"
    local extra_args="${5:-}"

    if [ "$step_num" -lt "$START_STEP" ] || [ "$step_num" -gt "$END_STEP" ]; then
        echo "--- Skipping step $step_num ($step_name) — outside range ---"
        return 0
    fi

    if [ -f "$sentinel" ]; then
        echo "--- Step $step_num ($step_name) already complete ---"
        return 0
    fi

    echo ""
    echo "╔══════════════════════════════════════════════════════════════╗"
    echo "║  STEP $step_num: $step_name"
    echo "╚══════════════════════════════════════════════════════════════╝"
    echo ""

    "$SNAKEMAKE" \
        -s "$WORKFLOW_DIR/$workflow_file" \
        --configfile "$CONFIGFILE" \
        --profile "$PROFILE" \
        --keep-going \
        --rerun-incomplete \
        $extra_args \
        2>&1 | tee "$OUTPUT_DIR/step${step_num}_${step_name}.log"

    local exit_code=${PIPESTATUS[0]}
    if [ "$exit_code" -ne 0 ]; then
        echo "ERROR: Step $step_num ($step_name) failed with exit code $exit_code"
        exit "$exit_code"
    fi
    echo "--- Step $step_num ($step_name) completed successfully ---"
}

# ═══════════════════════════════════════════════════════════════════════════════
# Run each step
# ═══════════════════════════════════════════════════════════════════════════════

# Step 1 is NOT sliced — it reads the shapedb list and creates batch files
# internally.  Slicing depends on batch files that don't exist yet.
run_step 1 "parse_and_extract" \
    "step1_parse_and_extract.smk" \
    "$STEP1_DONE" \
    "--resources load=1000"

# Re-discover batch count now that step 1 has created batch files.
TOTAL_BATCHES=$( (find -H "$OUTPUT_DIR/batches" -name "batch_*.txt" 2>/dev/null || true) | wc -l)
if [ "$TOTAL_BATCHES" -eq 0 ]; then
    TOTAL_BATCHES=$( (find "$OUTPUT_DIR/tmp" -maxdepth 2 -name "extract_params.done" 2>/dev/null || true) | wc -l)
fi
echo "Total batches after step 1: $TOTAL_BATCHES"

if [ "$TOTAL_BATCHES" -eq 0 ]; then
    echo "ERROR: No batch files found in $OUTPUT_DIR/batches/ or $OUTPUT_DIR/tmp/" >&2
    echo "Step 1 (parse_and_extract) may have failed silently — check its log." >&2
    exit 1
fi

run_sliced_step 2 "rosetta_round1" \
    "step2_rosetta1.smk" \
    "$STEP2_DONE" \
    "--resources load=40"

run_sliced_step 3 "score_round1" \
    "step3_score1.smk" \
    "$STEP3_DONE" \
    "--resources load=100"

run_step 4 "filter_top" \
    "step4_filter.smk" \
    "$STEP4_DONE" \
    "--resources mem_mb=8000"

run_sliced_step 5 "generate_conformers" \
    "step5_conformers.smk" \
    "$STEP5_DONE" \
    "--resources load=1000"

run_sliced_step 6 "rosetta_round2" \
    "step6_rosetta2.smk" \
    "$STEP6_DONE" \
    "--resources load=190"

run_sliced_step 7 "score_round2" \
    "step7_score2.smk" \
    "$STEP7_DONE" \
    "--resources load=100"

run_step 8 "aggregate_cleanup" \
    "step8_aggregate.smk" \
    "$STEP8_DONE" \
    "--resources mem_mb=20000"

echo ""
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║   PIPELINE COMPLETE                                        ║"
echo "║   Final results: $OUTPUT_DIR/top_ligands.csv               ║"
echo "╚══════════════════════════════════════════════════════════════╝"
