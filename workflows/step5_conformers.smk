# ═══════════════════════════════════════════════════════════════════════════════
# STEP 5: Generate CDPKit conformers for top-N ligands → round2 test_params
#
# Run:  snakemake -s workflows/step5_conformers.smk \
#           --configfile yaml/config_state3.yaml --profile profile/lsf
# ═══════════════════════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"
include: "shared_config.smk"

# ── Discover batches from step 1 output (all batches, but only top-N ligands processed) ─
BATCH_IDS = discover_batch_ids("batch_{batch_id}", "extract_params.done")

TOP_LIST = config.get("round2_input_list") or os.path.join(OUTPUT_DIR, "top_ligands_round1.txt")
BATCH_WORKER = bool(config.get("cdpkit_batch_worker", False))
SELECTED_BATCHES = config.get("round2_input_manifest_dir", "")
STEP5_DONE = os.path.join(OUTPUT_DIR, ".step5_conformers.done")


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: STEP5_DONE


rule generate_conformers:
    """Reuse top-N ligand params from round 1 and generate CDPKit conformers.
    Submits one LSF job per ligand internally via bsub, then waits for all."""
    input:
        batch_file  = lambda wildcards: batch_file_path(wildcards.batch_id),
        top_list    = TOP_LIST,
    output:
        done_flag        = os.path.join(TMP_ROOT, "batch_{batch_id}", "conformers_generated.done"),
        test_params_done = os.path.join(TMP_ROOT, "batch_{batch_id}", ".round2_ready"),
    resources:
        # Long-only runs can raise the cost to leave queue slots for children.
        load=int(config.get("cdpkit_batch_load", 1000)) if BATCH_WORKER else int(config.get("lsf_conformer_controller_load", 1)),
        mem_mb=4000 if BATCH_WORKER else 2000,
        cpus=1,
        # This rule is a slice controller: it submits one child bsub job per
        # top ligand and then polls until they all finish.  It must therefore
        # run on the LONG queue (same convention as step2's controller), not on
        # the short queue: the short queue has a per-user limit of 512 jobs, and
        # controllers occupying it held every slot their own children needed, so
        # the children sat PEND forever and never produced a single .params.
        queue=LSF_QUEUE_BOTH if BATCH_WORKER else LSF_QUEUE_MONITOR,
        lsf_host_select=LSF_HOST_SELECT,
        # The polling loop below is unbounded, so the walltime has to be
        # generous; this job only sleeps/polls and does no heavy compute
        # (step2's controller uses the same 168:00 convention).
        walltime=config.get("cdpkit_batch_walltime", "8:00") if BATCH_WORKER else "168:00",
    params:
        batch_worker = BATCH_WORKER,
        batch_worker_script = os.path.join(REALM_LOCATION, "function", "discovery", "generate_batch_conformers.py"),
        native_converter = CDPKIT_NATIVE_CONVERTER,
        native_build = os.path.join(REALM_LOCATION, "function", "discovery", "native", "build.sh"),
        publish_slots = int(config.get("cdpkit_publish_slots", 6)),
        publish_lock_dir = os.path.join(TMP_ROOT, ".conformer_publication"),
        selected_file = lambda wildcards: os.path.join(SELECTED_BATCHES, "batch_" + wildcards.batch_id + ".txt") if SELECTED_BATCHES else "",
        realm_location = REALM_LOCATION,
        enamine_path   = ENAMINE_PATH,
        num_conformers = NUM_CONFORMERS,
        license_key    = LICENSE_KEY,
        tmp_root       = TMP_ROOT,
        python_bin     = PYTHON_BIN,
        sif_conformator = SIF_CONFORMATOR,
        # Children may queue on BOTH queues (LSF_QUEUE_BOTH = "long short"),
        # exactly like step2's Rosetta arrays; the submission loop below picks
        # whichever queue currently has the fewest of this user's pending jobs.
        # They must NOT inherit the controller's queue/walltime.
        child_queue    = LSF_QUEUE_BOTH,
        child_walltime = "2:00",
    log:
        os.path.join(TMP_ROOT, "batch_{batch_id}", "generate_conformers.log"),
    shell:
        """
        set -e
        BATCH_DIR=$(dirname {output.done_flag})
        mkdir -p $BATCH_DIR
        # Native conversion is the workflow default for both worker modes.
        # Build only when missing/stale; a failed build keeps the Python path.
        export SINGULARITYENV_CDPKIT_NATIVE_CONVERTER=0
        if [ "{params.native_converter}" = "True" ]; then
            if bash {params.native_build:q} --if-needed; then
                export SINGULARITYENV_CDPKIT_NATIVE_CONVERTER=1
            else
                echo "Native converter build unavailable; using Python conversion"
            fi
        fi
        if [ "{params.batch_worker}" = "True" ]; then
            exec {params.python_bin:q} -u {params.batch_worker_script:q} \
                --batch-dir "$BATCH_DIR" --batch-file {input.batch_file:q} \
                --top-list {input.top_list:q} --selected-file={params.selected_file:q} \
                --realm {params.realm_location:q} --enamine {params.enamine_path:q} \
                --num-conformers {params.num_conformers} --sif={params.sif_conformator:q} \
                --publish-slots {params.publish_slots} --publish-lock-dir {params.publish_lock_dir:q} \
                --ready {output.test_params_done:q} --done {output.done_flag:q} > {log:q} 2>&1
        fi
        # NOTE: this used to be: rm -rf "$BATCH_DIR"/round1
        # It is deliberately removed: deleting ~4,500 files per batch on the
        # shared filesystem took tens of minutes (measured ~13 deletes/min),
        # and it ran BEFORE any child conformer job was submitted — so every
        # controller sat in the delete while the short queue stayed half empty
        # and its own children were never started.  round1 is no longer needed
        # (step 4 wrote top_ligands_round1.txt from scores_round1.csv), so
        # reclaim the space with a bulk cleanup after round 2 completes.

        LIGANDS_FILE="$BATCH_DIR/.r2_ligands.txt"
        {params.python_bin} -c "
import sys, os
sys.path.insert(0, '{params.realm_location}/function/discovery')

top_set = set()
with open('{input.top_list}') as fh:
    fh.readline()
    for line in fh:
        line = line.strip()
        if line:
            top_set.add(line.split(',')[0])

ligands = []
with open('{input.batch_file}') as fh:
    for line in fh:
        parts = line.strip().split(',')
        if len(parts) == 4:
            name = parts[0]
            # Exact set lookup rather than a substring scan: top_set holds
            # ligand ids and this name is one, so it is equivalent.  The old
            # any(name in entry for entry in top_set) form was O(500 x top_set)
            # around 7.6M substring checks per batch in pure Python, which on
            # its own cost seconds-to-minutes per batch before any child ran.
            if name in top_set:
                ligands.append((name, int(parts[1]), parts[2], parts[3]))

with open('$LIGANDS_FILE', 'w') as f:
    for l in ligands:
        f.write(','.join(str(x) for x in l) + '\\n')
print(f'Top-N ligands in this batch: {{len(ligands)}}')
" 2>&1 | tee -a {log}

        if [ ! -s "$LIGANDS_FILE" ]; then
            echo 'No top-N ligands in this batch, skipping'
            mkdir -p "$BATCH_DIR"
            touch {output.test_params_done}
            touch {output.done_flag}
            exit 0
        fi

        JOB_IDS=""
        FAILED_SUBMITS=0
        while IFS=, read -r lig_name conf_num chunk subchunk || [ -n "$lig_name" ]; do
            [ -n "$lig_name" ] || continue
            # Idempotency guard.  If this ligand's conformers are already on
            # disk, do not resubmit them.  Without this check every snakemake
            # retry of a controller (profile restart-times: 2) re-submitted the
            # batch's ENTIRE child set, which is what inflated the queue far
            # beyond the number of top-list ligands.
            # NOTE: success is recorded by the child as a .conformers_ok marker,
            # NOT inferred from a .params count.  create_test_params_dir always
            # leaves one original params file behind, so the old compgen -G test
            # reported every ligand as done even when every conformer conversion
            # had failed.  Counting against num_conformers is the opposite
            # error: CDPKit's yield is molecule-dependent and is routinely BELOW
            # the requested num_conformers (observed 165 and 99 of 200), so such
            # a ligand could never satisfy the test and the controller failed and
            # resubmitted it forever.
            if [ -f "$BATCH_DIR/round2/$lig_name/.conformers_ok" ]; then
                echo "  $lig_name: conformers already generated — not resubmitting"
                continue
            fi
            # Fresh ligands have no test_params directory yet. Under bash's
            # pipefail setting, find on that missing directory aborts the
            # controller before it can submit the first conformer job.
            EXISTING_PARAMS=0
            if [ -d "$BATCH_DIR/round2/$lig_name/test_params" ]; then
                EXISTING_PARAMS=$(find "$BATCH_DIR/round2/$lig_name/test_params" -maxdepth 1 -name '*.params' | wc -l)
            fi
            echo "  $lig_name: no success marker yet ($EXISTING_PARAMS params on disk) — submitting conformer job"
            JOB_NAME="smk_genconf_${{lig_name:0:20}}"
            SCRIPT="$BATCH_DIR/genconf_$lig_name.py"
            # Remove any stale .py from prior failed runs to avoid syntax errors
            rm -f "$SCRIPT"
            cat > "$SCRIPT" << 'PYEOF'
import sys, os
lig_name = sys.argv[1]
conf_num = int(sys.argv[2])
chunk = sys.argv[3]
subchunk = sys.argv[4]
batch_dir = sys.argv[5]
realm = sys.argv[6]
enamine = sys.argv[7]
num_conf = int(sys.argv[8])
sif_conformer = sys.argv[9] if len(sys.argv) > 9 else None

sys.path.insert(0, os.path.join(realm, 'function/discovery'))
from utils import create_test_params_dir, generate_and_add_conformers_to_test_params

create_test_params_dir(
    [(lig_name, conf_num, chunk, subchunk)], batch_dir, realm, enamine,
    round_name='round2', source_round='round1'
)
ok = generate_and_add_conformers_to_test_params(
    batch_dir, [(lig_name, conf_num, chunk, subchunk)], realm, enamine,
    num_conformers=num_conf, round_name='round2',
    conformator_sif=sif_conformer, source_round='round1'
)
# Report the REAL outcome and fail loudly.  The old code printed success
# unconditionally, so a run in which every single conformer conversion failed
# still looked successful in the logs and to the controller's completion check.
if not ok:
    print(f'ERROR: conformer generation failed for {{lig_name}}')
    sys.exit(1)
# Record success explicitly.  A .params count cannot express "done" because
# CDPKit legitimately yields fewer conformers than requested for some
# molecules, so the controller waits on this marker instead.
open(os.path.join(batch_dir, 'round2', lig_name, '.conformers_ok'), 'w').close()
print(f'Conformers generated for {{lig_name}}')
PYEOF
            # ── Select the child queue with the fewest pending jobs of mine ──
            # Same approach as step2: re-query before every submission so a
            # queue that just filled up pushes the next child to the other one.
            QLIST=({params.child_queue})
            CHILD_Q=""
            LOWEST_PENDING=""
            for Q in "${{QLIST[@]}}"; do
                # NOTE: `VAR=$(cmd)` is a simple command, so under `set -e` a
                # failing bjobs aborted the whole controller immediately and the
                # status check on the next line was dead code — producing a bare
                # exit 1 with no message at all.  Swallow the failure here and
                # branch on the status instead.
                Q_JOB_IDS=$(bjobs -p -q "$Q" -o "jobid" -noheader 2>/dev/null) \
                    && Q_QUERY_STATUS=0 || Q_QUERY_STATUS=$?
                if [ "$Q_QUERY_STATUS" -eq 0 ]; then
                    Q_PENDING=$(printf '%s\n' "$Q_JOB_IDS" | sed '/^[[:space:]]*$/d' | wc -l)
                    if [ -z "$LOWEST_PENDING" ] || [ "$Q_PENDING" -lt "$LOWEST_PENDING" ]; then
                        CHILD_Q="$Q"
                        LOWEST_PENDING="$Q_PENDING"
                    fi
                fi
            done
            if [ -z "$CHILD_Q" ]; then
                CHILD_Q="${{QLIST[0]}}"
                echo "WARNING: no per-user queue data available; falling back to $CHILD_Q"
            fi

            # Submit with retries and KEEP bsub's output.  The old form piped
            # bsub straight into `grep -oP '<\d+>'`, which throws the error text
            # away: a rejected submission yielded an empty id that looked exactly
            # like success, the child was never started, and the controller then
            # waited forever for a .conformers_ok marker that could never appear
            # (ending in a bare exit 1 with no explanation).
            JOB_ID=""
            BSUB_OUT=""
            for _attempt in 1 2 3; do
                BSUB_OUT=$(bsub -q "$CHILD_Q" \
                    -W {params.child_walltime} \
                    -M 4000 \
                    -n 1 \
                    -R "{resources.lsf_host_select}span[hosts=1] rusage[mem=4000]" \
                    -J "$JOB_NAME" \
                    -o "$BATCH_DIR/genconf_$lig_name.out" \
                    -e "$BATCH_DIR/genconf_$lig_name.err" \
                    {params.python_bin} "$SCRIPT" \
                    "$lig_name" "$conf_num" "$chunk" "$subchunk" \
                    "$BATCH_DIR" '{params.realm_location}' '{params.enamine_path}' \
                    '{params.num_conformers}' '{params.sif_conformator}' 2>&1)
                JOB_ID=$(printf '%s\n' "$BSUB_OUT" | grep -oP '<\d+>' | tr -d '<>' | head -1)
                if [ -n "$JOB_ID" ]; then
                    break
                fi
                echo "WARNING: bsub attempt $_attempt/3 returned no job id for $JOB_NAME: $BSUB_OUT"
                sleep 5
            done
            if [ -n "$JOB_ID" ]; then
                JOB_IDS="$JOB_IDS $JOB_ID"
                echo "Submitted $JOB_NAME ($JOB_ID)"
            else
                echo "ERROR: could not submit $JOB_NAME after 3 attempts: $BSUB_OUT"
                FAILED_SUBMITS=$((FAILED_SUBMITS + 1))
            fi
            sleep 0.1
        done < "$LIGANDS_FILE"

        if [ -z "$JOB_IDS" ]; then
            if [ "$FAILED_SUBMITS" -gt 0 ]; then
                echo "ERROR: $FAILED_SUBMITS ligand(s) could not be submitted — NOT marking batch done"
                exit 1
            fi
            echo "No conformer jobs submitted — skipping"
            touch {output.test_params_done}
            touch {output.done_flag}
            exit 0
        fi

        echo "Submitted jobs:$JOB_IDS — waiting for conformer sets..."
        EXPECTED_LIGS=$(wc -l < "$LIGANDS_FILE")
        echo "Expecting conformers for $EXPECTED_LIGS ligand(s)"

        EMPTY_STREAK=0
        while true; do
            # A ligand is complete when its child wrote the .conformers_ok
            # marker.  Counting .params files against num_conformers was wrong:
            # create_test_params_dir always writes one original params file
            # (so any count-based test passed even with zero conformers), and
            # CDPKit's yield is molecule-dependent and often below the requested
            # num_conformers, so a strict count could never be satisfied either.
            PARAMS_COUNT=0
            READY_LIGS=0
            while IFS=, read -r lig_name _rest || [ -n "$lig_name" ]; do
                [ -n "$lig_name" ] || continue
                LIG_PARAMS=0
                if [ -d "$BATCH_DIR/round2/$lig_name/test_params" ]; then
                    LIG_PARAMS=$(find "$BATCH_DIR/round2/$lig_name/test_params" -maxdepth 1 -name '*.params' | wc -l)
                fi
                PARAMS_COUNT=$((PARAMS_COUNT + LIG_PARAMS))
                if [ -f "$BATCH_DIR/round2/$lig_name/.conformers_ok" ]; then
                    READY_LIGS=$((READY_LIGS + 1))
                fi
            done < "$LIGANDS_FILE"
            echo "  Conformer progress: $READY_LIGS/$EXPECTED_LIGS ligands complete ($PARAMS_COUNT .params files)"
            if [ "$READY_LIGS" -ge "$EXPECTED_LIGS" ]; then
                echo "All ligands have their conformers — conformer generation complete"
                break
            fi
            # Ask LSF about our children.  A single empty bjobs reply can be a
            # transient failure (hundreds of controllers poll every 30s), and
            # treating that as "all jobs finished" made the controller exit 1,
            # get retried, and resubmit everything.  So require several
            # consecutive empty confirmations before believing it.
            # Only ACTIVE states count as running.  LSF keeps a finished job
            # visible to `bjobs <id>` as DONE (and a failed one as EXIT) for a
            # while, so the old `bjobs ... | grep -q .` test reported an
            # already-finished child as still running.  Whenever any ligand was
            # missing — e.g. because its bsub had been rejected — the controller
            # then polled forever instead of failing fast.
            # NOTE: piping through tr keeps this safe under `set -e` even when
            # bjobs exits non-zero for an unknown job id.
            STILL_RUNNING=0
            for JID in $JOB_IDS; do
                JID_STAT=$(bjobs -o stat -noheader "$JID" 2>/dev/null | tr -d ' ')
                case "$JID_STAT" in
                    RUN|PEND|WAIT|USUSP|PSUSP|SSUSP)
                        STILL_RUNNING=1
                        break
                        ;;
                esac
            done
            if [ "$STILL_RUNNING" -eq 1 ]; then
                EMPTY_STREAK=0
            else
                EMPTY_STREAK=$((EMPTY_STREAK + 1))
                echo "  no live children seen (empty confirmation $EMPTY_STREAK/3)"
                if [ "$EMPTY_STREAK" -ge 3 ] && [ "$READY_LIGS" -lt "$EXPECTED_LIGS" ]; then
                    echo "ERROR: All LSF jobs finished but only $READY_LIGS/$EXPECTED_LIGS ligands have conformers ($PARAMS_COUNT .params)"
                    exit 1
                fi
            fi
            sleep 30
        done

        # Belt and braces: never mark a batch done while a ligand was never
        # submitted (its marker can then never appear).
        if [ "$FAILED_SUBMITS" -gt 0 ]; then
            echo "ERROR: $FAILED_SUBMITS ligand(s) were never submitted — NOT marking batch done"
            exit 1
        fi

        touch {output.test_params_done}
        touch {output.done_flag}
        echo 'Conformer generation complete'
        """


rule step5_sentinel:
    """Aggregate sentinel: depends on all conformer_generated completing."""
    localrule: True
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "conformers_generated.done"),
               batch_id=BATCH_IDS),
    output:
        STEP5_DONE,
    resources:
        mem_mb=500,
        cpus=1,
    shell:
        """
        touch {output}
        echo "Step 5 (generate_conformers) complete"
        """
