# ═══════════════════════════════════════════════════════════════════════════════
# STEP 1: Parse shapedb list → batch files + extract library params → test_params
#
# Run:  snakemake -s workflows/step1_parse_and_extract.smk \
#           --configfile yaml/config_state3.yaml --profile profile/lsf
# ═══════════════════════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"
include: "shared_config.smk"


# ── Parse shapedb list → batch files (idempotent, uses done flag) ────────

def _read_batch_count_from_flag():
    with open(PARSE_DONE_FLAG) as f:
        first_line = f.readline().strip()
    if not first_line:
        return None
    tokens = first_line.split()
    if not tokens:
        return None
    try:
        return int(tokens[0])
    except (ValueError, IndexError):
        return None


should_parse = True
if os.path.exists(PARSE_DONE_FLAG):
    n = _read_batch_count_from_flag()
    if n is not None and n > 0:
        batch_ids = list(range(n))
        should_parse = False
    else:
        os.remove(PARSE_DONE_FLAG)

if should_parse:
    archive_groups = {}
    entry_count = 0
    with open(SHAPEDB_LIST, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if TOP_HITS > 0 and entry_count >= TOP_HITS:
                break
            fields = [f.strip() for f in line.split(",")]
            if len(fields) < 4:
                continue
            score, ligand_conf, chunk, subchunk = fields[:4]
            float(score)  # Validate the input score before accepting the hit.
            ligand_name, _, conf_num = ligand_conf.rpartition("_")
            archive_groups.setdefault((chunk, subchunk), []).append((ligand_name, int(conf_num)))
            entry_count += 1

    batch_ids = []

    def write_batch(batch):
        batch_id = len(batch_ids)
        path = batch_file_path(batch_id)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            for (chunk, subchunk), ligands in batch:
                for name, conf_num in ligands:
                    fh.write(f"{name},{conf_num},{chunk},{subchunk}\n")
        batch_ids.append(batch_id)

    # Pack whole archives in first-hit order. A group larger than BATCH_SIZE
    # gets its own batch so two workers never share its archive in this run.
    batch = []
    batch_size = 0
    for archive, ligands in archive_groups.items():
        if batch and batch_size + len(ligands) > BATCH_SIZE:
            write_batch(batch)
            batch = []
            batch_size = 0
        batch.append((archive, ligands))
        batch_size += len(ligands)
    if batch:
        write_batch(batch)

    with open(PARSE_DONE_FLAG, "w") as f:
        f.write(f"{len(batch_ids)} batches, {entry_count} entries\n")

# Use batch_ids from the parsing step (or resume branch) directly.
# discover_batch_ids() looks for extract_params.done files which are
# OUTPUTS of the extract_params rule — they don't exist on a fresh run,
# so BATCH_IDS would be empty and Snakemake would never trigger extract_params.
BATCH_IDS = [str(i) for i in batch_ids]

# ── Step sentinel ────────────────────────────────────────────────────────
STEP1_DONE = os.path.join(OUTPUT_DIR, ".step1_extract.done")


# ── Rules ─────────────────────────────────────────────────────────────────

rule all:
    input: STEP1_DONE


rule extract_params:
    """Extract conformer params from the Enamine library for one batch."""
    input:
        batch_file = lambda wildcards: batch_file_path(wildcards.batch_id),
    output:
        done_flag        = os.path.join(TMP_ROOT, "batch_{batch_id}", "extract_params.done"),
        test_params_done = os.path.join(TMP_ROOT, "batch_{batch_id}", ".round1_ready"),
    params:
        realm_location = REALM_LOCATION,
        enamine_path   = ENAMINE_PATH,
        tmp_root       = TMP_ROOT,
        python_bin     = PYTHON_BIN,
    resources:
        load=1,
        mem_mb=2000,
        cpus=1,
        queue=LSF_QUEUE_ROSETTA,
        lsf_host_select=LSF_HOST_SELECT,
        walltime=LSF_WALLTIME_DEFAULT,
    log:
        os.path.join(TMP_ROOT, "batch_{batch_id}", "extract_params.log"),
    shell:
        """
        set -e
        BATCH_DIR=$(dirname {output.done_flag})
        mkdir -p $BATCH_DIR

        # Skip if extract_params was already done (idempotent guard)
        if [ -f {output.test_params_done} ]; then
            echo "SKIP: {output.test_params_done} already exists — extract_params previously done"
            touch {output.done_flag}
            exit 0
        fi

        {params.python_bin} -c "
import sys; sys.path.insert(0, '{params.realm_location}/function/discovery')
from utils import create_test_params_dir

ligands = []
with open('{input.batch_file}') as fh:
    for line in fh:
        parts = line.strip().split(',')
        if len(parts) == 4:
            ligands.append((parts[0], int(parts[1]), parts[2], parts[3]))

lig_dirs = create_test_params_dir(ligands, '$BATCH_DIR', '{params.realm_location}',
                       '{params.enamine_path}', tmp_root='{params.tmp_root}', round_name='round1')
print(f'extract_params complete — {{len(lig_dirs)}} ligand dirs created')
" > {log} 2>&1
        touch {output.test_params_done}
        touch {output.done_flag}
        """


rule step1_sentinel:
    """Aggregate sentinel: depends on all extract_params completing."""
    localrule: True
    input:
        expand(os.path.join(TMP_ROOT, "batch_{batch_id}", "extract_params.done"),
               batch_id=BATCH_IDS),
    output:
        STEP1_DONE,
    resources:
        mem_mb=500,
        cpus=1,
    shell:
        """
        touch {output}
        echo "Step 1 (extract_params) complete"
        """
