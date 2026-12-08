# ═══════════════════════════════════════════════════════════════════════════════
# STEP 3: Score round 1 placements → per-batch scores_round1.csv
#
# Shape (same as step 7): one CONTROLLER job per batch slice.  The controller
# bundles the slice's unscored batches into an LSF job ARRAY
# (`bsub -J 'smk_score1_s<start>_o0[1-N]%6'` by default; configurable batches per element), waits for it,
# then verifies that every pending batch produced a scores CSV.  Batches whose
# scores_round1.csv already exists are never resubmitted, so a rerun after a
# partial failure redoes only the missing ones.
#
# The per-batch work lives in utils/score_round_batch.py and scores sequential batch groups per
# array element.  Per-batch logs are still written to batch_<id>/score_round1.log
# by that script; LSF's own per-element stdout and stderr land in
# <tmp_root>/.score_round1_slice_<start>_arraylogs/.
# The shared scorer skips zero-byte and header-only input score CSVs. Valid
# header-only batch results are completed no-hit batches and remain preserved.
#
# round1/ payloads are intentionally NOT deleted here: nothing may remove them
# before step 4.  Cleanup happens in step4_filter.smk once
# top_ligands_round1.txt is written.
#
# Run:  snakemake -s workflows/step3_score1.smk \
#           --configfile yaml/config_state3.yaml --profile profile/lsf \
#           --keep-going --rerun-incomplete --config batch_start=N batch_end=M
# ═══════════════════════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"
include: "shared_config.smk"

# ── Discover batches from step 2 output ──────────────────────────────────
UPSTREAM_FLAG = "rosetta_round1.done"
BATCH_IDS = discover_batch_ids("batch_{batch_id}", UPSTREAM_FLAG)
READY_IDS = score_ready_batch_ids(BATCH_IDS, UPSTREAM_FLAG)
SLICE_TAG = str(BATCH_START) if BATCH_START >= 0 else "all"

# ── Step sentinel ────────────────────────────────────────────────────────
STEP3_DONE = os.path.join(OUTPUT_DIR, ".step3_score1.done")
if BATCH_START >= 0 and BATCH_END > BATCH_START:
    # Only run_pipeline.sh may mark the whole step complete after all slices.
    STEP3_DONE = os.path.join(
        OUTPUT_DIR, f".step3_score_round1_slice_{BATCH_START}_{BATCH_END}.done"
    )


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: STEP3_DONE


if READY_IDS:
    rule score_round1_slice:
        """Slice controller: submit this slice's unscored batches as one LSF array."""
        input:
            expand(os.path.join(TMP_ROOT, "batch_{batch_id}", UPSTREAM_FLAG),
                   batch_id=READY_IDS),
        output:
            # Preserve finished batches before the controller builds its pending
            # list; otherwise Snakemake deletes every output in a partial slice.
            update(expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "scores_round1.csv"),
                          batch_id=READY_IDS)),
        resources:
            # One controller per slice; concurrency between slices is bounded by
            # run_pipeline.sh's MAX_CONCURRENT_SLICES and by --resources load.
            load=1,
            mem_mb=2000,
            cpus=1,
            # Controller convention (see step 2/5/6): long queue, long walltime —
            # it only builds a list, submits arrays and polls their status.
            queue=LSF_QUEUE_MONITOR,
            lsf_host_select=LSF_HOST_SELECT,
            walltime="168:00",
        params:
            python_bin     = PYTHON_BIN,
            score_script   = SCORE_SCRIPT,
            weights_file   = WEIGHTS_FILE,
            realm          = REALM_LOCATION,
            batches_dir    = BATCHES_DIR,
            tmp_root       = TMP_ROOT,
            ready_ids      = " ".join(READY_IDS),
            slice_tag      = SLICE_TAG,
            array_max      = SCORE_ARRAY_MAX,
            batches_per_task = SCORE_BATCHES_PER_TASK,
            array_concurrency = SCORE_ARRAY_CONCURRENCY,
            max_total_jobs = MAX_TOTAL_JOBS,
            child_queue    = LSF_QUEUE_BOTH,
            child_walltime = LSF_WALLTIME_DEFAULT,
            child_mem_mb   = 2000,
            host_select    = LSF_HOST_SELECT,
            max_wait_hours = SCORE_MAX_WAIT_HOURS,
        shell:
            score_slice_shell(1, "step3")


rule step3_sentinel:
    """Aggregate sentinel: depends on all score_round1 completing."""
    localrule: True
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "scores_round1.csv"),
               batch_id=BATCH_IDS),
    output:
        STEP3_DONE,
    resources:
        mem_mb=500,
        cpus=1,
    shell:
        """
        touch {output}
        echo "Step 3 (score_round1) complete"
        """
