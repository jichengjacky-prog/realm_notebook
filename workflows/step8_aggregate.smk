# ═══════════════════════════════════════════════════════════════════════════════
# STEP 8: Aggregate final results + cleanup intermediates → top_ligands.csv
#
# Run:  snakemake -s workflows/step8_aggregate.smk \
#           --configfile yaml/config_state3.yaml
# ═══════════════════════════════════════════════════════════════════════════════

import os
import glob

configfile: "config.yaml"
include: "shared_config.smk"

# ── Discover batches from step 7 output ──────────────────────────────────
# Inspect only per-batch CSVs, without walking every conformer directory.
BATCH_IDS = sorted(
    [os.path.basename(os.path.dirname(path)).removeprefix("batch_")
     for path in glob.glob(os.path.join(TMP_ROOT, "batch_*", "scores_round2.csv"))],
    key=int,
)

TOP_LIGANDS_CSV = os.path.join(OUTPUT_DIR, "top_ligands.csv")
CLEANUP_DONE    = os.path.join(OUTPUT_DIR, "cleanup.done")


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: CLEANUP_DONE


rule aggregate_results:
    """Aggregate all per-batch scores, deduplicate by base ligand, and write top-N CSV.
    Runs on LSF via bsub because heapq aggregation over all batches is memory-intensive."""
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "scores_round2.csv"),
               batch_id=BATCH_IDS),
    output:
        TOP_LIGANDS_CSV,
    params:
        max_ligands     = MAX_LIGANDS,
        min_motif_ratio = MIN_MOTIF_RATIO,
        ddg_filter      = "--max-ddg=" + str(float(config["round2_ddg"])) if "round2_ddg" in config else "",
        tmp_root        = TMP_ROOT,
        python_bin      = PYTHON_BIN,
        batches_dir     = BATCHES_DIR,
        aggregate_script = os.path.join(REALM_LOCATION, "utils", "aggregate_scores_round2.py"),
    resources:
        mem_mb=16000,
        cpus=1,
        queue=LSF_QUEUE_DEFAULT,
        lsf_host_select=LSF_HOST_SELECT,
        walltime=LSF_WALLTIME_DEFAULT,
    log:
        os.path.join(OUTPUT_DIR, "aggregate_results.log"),
    shell:
        """
        set -e
        {params.python_bin:q} {params.aggregate_script:q} \
            --tmp-root {params.tmp_root:q} \
            --batches-dir {params.batches_dir:q} \
            --output {output:q} \
            --min-motif-ratio {params.min_motif_ratio} \
            {params.ddg_filter} \
            --max-ligands {params.max_ligands} > {log:q} 2>&1
        """


rule cleanup_intermediates:
    """Record aggregation completion; step 4 owns verified round-1 cleanup.
    Preserve round-2 scores, placements and conformer parameters."""
    input:
        top_ligands = TOP_LIGANDS_CSV,
    output:
        CLEANUP_DONE,
    params:
        tmp_root = TMP_ROOT,
        python_bin = PYTHON_BIN,
    resources:
        mem_mb=2000,
        cpus=1,
        queue=LSF_QUEUE_DEFAULT,
        lsf_host_select=LSF_HOST_SELECT,
        walltime=LSF_WALLTIME_DEFAULT,
    log:
        os.path.join(OUTPUT_DIR, "cleanup_intermediates.log"),
    shell:
        """
        set -e
        {params.python_bin} -c "
import shutil, glob, os, csv

# Build set of base ligand names from top_ligands.csv
# Format: rank,ligand_name,score,real_motif_ratio,chunk,subchunk
# ligand_name is like PV-XXXX_58 (placement name with residue suffix)
top_ligand_bases = set()
with open('{input.top_ligands}', 'r') as fh:
    reader = csv.DictReader(fh)
    for row in reader:
        lig_full = row.get('ligand_name', '')
        if lig_full:
            # Strip residue suffix: PV-XXXX_58 -> PV-XXXX
            base = '_'.join(lig_full.split('_')[:-1]) if '_' in lig_full else lig_full
            top_ligand_bases.add(base)
print(f'Top ligand bases to preserve: {{len(top_ligand_bases)}}')

with open('{output}', 'w') as fh:
    fh.write('done\\n')
print('  Aggregation complete; round-2 results and conformer params retained. Round-1 cleanup belongs to step 4.')
" > {log} 2>&1
        """
