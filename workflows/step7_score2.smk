# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7: Score round 2 placements → per-batch scores_round2.csv
#
# Shape (same as step 3): one CONTROLLER job per batch slice.  The controller
# bundles the slice's unscored batches into an LSF job ARRAY
# (`bsub -J 'smk_score2_s<start>_o0[1-N]%6'` by default; configurable batches per element), waits for it,
# then verifies that every pending batch produced a scores CSV.  Batches whose
# scores_round2.csv already exists are never resubmitted, so a rerun after a
# partial failure redoes only the missing ones.
#
# The per-batch work (scoring) lives in utils/score_round_batch.py and is
# invoked once per array element.  Nothing is deleted: the placements' PDBs and
# raw/weighted scores stay in batch_<id>/round2/ so hits can be inspected and
# re-analysed (pass --cleanup-round2 to score_round_batch.py to reclaim space).
# Per-batch logs are still written to batch_<id>/score_round2.log by that
# script; LSF's own per-element stdout and stderr land in
# <tmp_root>/.score_round2_slice_<start>_arraylogs/.
# The shared scorer skips zero-byte and header-only input score CSVs. Valid
# header-only batch results are completed no-hit batches and remain preserved.
# score_round2_source: published reads canonical weighted CSVs once, without
# walking PDB or parameter trees or recomputing the published weighted totals.
#
# The controller submits its elements outside Snakemake's accounting, so it
# admits each array only while this user's total live job count stays under
# max_total_jobs (shared_config.smk) — the same convention as the step 2/5/6
# controllers.
#
# Run:  snakemake -s workflows/step7_score2.smk \
#           --configfile yaml/config_state4_r2.yaml --profile profile/lsf \
#           --keep-going --rerun-incomplete --config batch_start=N batch_end=M
#
# NOTE: pass --config batch_start=N batch_end=M unless you want all batches.
# Without it, discover_batch_ids() falls back to glob_wildcards(), which
# os.walk()s the whole tmp tree (tens of millions of directories).
# ═══════════════════════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"
include: "shared_config.smk"

# ── Discover batches from step 6 output ──────────────────────────────────
UPSTREAM_FLAG = "rosetta_round2.done"
BATCH_IDS = discover_batch_ids("batch_{batch_id}", UPSTREAM_FLAG)
READY_IDS = score_ready_batch_ids(BATCH_IDS, UPSTREAM_FLAG)
SLICE_TAG = str(BATCH_START) if BATCH_START >= 0 else "all"

# ── Step sentinel ────────────────────────────────────────────────────────
STEP7_DONE = os.path.join(OUTPUT_DIR, ".step7_score2.done")
# Sliced runs report only their own completion. The pipeline controller
# writes the global marker after every slice has completed successfully.
if BATCH_START >= 0 and BATCH_END > BATCH_START:
    STEP7_DONE = os.path.join(
        OUTPUT_DIR, f".step7_score_round2_slice_{BATCH_START}_{BATCH_END}.done"
    )


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: STEP7_DONE


if READY_IDS:
    rule score_round2_slice:
        """Slice controller: submit this slice's unscored batches as one LSF array."""
        input:
            expand(os.path.join(TMP_ROOT, "batch_{batch_id}", UPSTREAM_FLAG),
                   batch_id=READY_IDS),
        output:
            # Keep completed batches available to the controller's resume check.
            update(expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "scores_round2.csv"),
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
            score_slice_shell(2, "step7")


rule step7_sentinel:
    """Aggregate sentinel: depends on all score_round2 completing."""
    localrule: True
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "scores_round2.csv"),
               batch_id=BATCH_IDS),
    output:
        STEP7_DONE,
    resources:
        mem_mb=500,
        cpus=1,
    shell:
        """
        touch {output}
        echo "Step 7 (score_round2) complete"
        """
