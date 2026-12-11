# Step 4: filter raw placement scores and select the top ligands.
# Ranking remains raw_scores.csv total descending. Preserve every positive row
# and every hit seed before deleting per-anchor and no-hit intermediates.
# Export score and raw ddg from the same selected placement in the top list.
import glob
import os

configfile: "config.yaml"
include: "shared_config.smk"

# Discover the shallow manifest tree, avoiding recursive walks through round1/.
BATCH_IDS = sorted((os.path.basename(p)[6:-4] for p in
    glob.glob(os.path.join(BATCHES_DIR, "*", "batch_*.txt"))), key=int)
FILTER_WORKERS = int(config.get("filter_workers", 6))
if FILTER_WORKERS < 1:
    raise ValueError("filter_workers must be positive")

rule all:
    input:
        os.path.join(OUTPUT_DIR, ".round1_compacted.done"),


rule collect_round1_positive_rows:
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "rosetta_round1.done"), batch_id=BATCH_IDS),
    output:
        os.path.join(OUTPUT_DIR, "round1_positive_rows", "manifest.json"),
    params:
        script=os.path.join(REALM_LOCATION, "utils", "compact_round1.py"),
        python=PYTHON_BIN,
        run=OUTPUT_DIR,
        anchors=ANCHOR_RESIDUES,
        workers=FILTER_WORKERS,
    resources:
        mem_mb=8000,
        cpus=1,
        queue=LSF_QUEUE_MONITOR,
        lsf_host_select=LSF_HOST_SELECT,
        walltime="168:00",
    log:
        os.path.join(OUTPUT_DIR, "collect_round1_positive_rows.log"),
    shell:
        "{params.python:q} -u {params.script:q} export --run {params.run:q} "
        "--anchors {params.anchors:q} --workers {params.workers} "
        "--prune-as-collected --cleanup-workers 2 > {log:q} 2>&1"

rule filter_top_round1:
    """Collect every raw placement with bounded I/O concurrency; publish atomically."""
    input:
        os.path.join(OUTPUT_DIR, "round1_positive_rows", "manifest.json"),
    output:
        top_list=os.path.join(OUTPUT_DIR, "top_ligands_round1.txt"),
        report=os.path.join(OUTPUT_DIR, "filter_top_round1.summary.json"),
    params:
        max_ligands=MAX_LIGANDS,
        min_motif_ratio=MIN_MOTIF_RATIO,
        tmp_root=TMP_ROOT,
        batches_dir=BATCHES_DIR,
        python_bin=PYTHON_BIN,
        script=os.path.join(REALM_LOCATION, "utils", "filter_raw_round1.py"),
        workers=FILTER_WORKERS,
    resources:
        mem_mb=8000,
        cpus=1,
        queue=LSF_QUEUE_MONITOR,
        lsf_host_select=LSF_HOST_SELECT,
        walltime="168:00",
    log:
        os.path.join(OUTPUT_DIR, "filter_top_round1.log"),
    shell:
        """
        {params.python_bin:q} -u {params.script:q} \
            --tmp-root {params.tmp_root:q} --batches-dir {params.batches_dir:q} \
            --output {output.top_list:q} --report {output.report:q} \
            --max-ligands {params.max_ligands} \
            --min-motif-ratio {params.min_motif_ratio} \
            --workers {params.workers} > {log:q} 2>&1
        """


rule cleanup_round1_intermediates:
    input:
        top_list=os.path.join(OUTPUT_DIR, "top_ligands_round1.txt"),
        collection=os.path.join(OUTPUT_DIR, "round1_positive_rows", "manifest.json"),
    output:
        os.path.join(OUTPUT_DIR, ".round1_compacted.done"),
    params:
        script=os.path.join(REALM_LOCATION, "utils", "compact_round1.py"),
        python=PYTHON_BIN,
        run=OUTPUT_DIR,
    resources:
        mem_mb=4000,
        cpus=1,
        queue=LSF_QUEUE_MONITOR,
        lsf_host_select=LSF_HOST_SELECT,
        walltime="168:00",
    log:
        os.path.join(OUTPUT_DIR, "cleanup_round1_intermediates.log"),
    shell:
        "{params.python:q} -u {params.script:q} prune --run {params.run:q} "
        "--cleanup-workers 2 > {log:q} 2>&1"
