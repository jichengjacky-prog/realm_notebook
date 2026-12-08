#!/bin/bash
# Snakemake cluster-generic submit wrapper for LSF.
set -euo pipefail
if [ "$#" -lt 1 ]; then
    echo "Usage: submit.sh [bsub options] JOBSCRIPT" >&2
    exit 2
fi
JOBSCRIPT="${@: -1}"
BSB_ARGS=("${@:1:$#-1}")
# Resolve profile symlinks before ascending to the repository root.
WRAPPER_PATH=$(readlink -f -- "${BASH_SOURCE[0]}")
REPO_ROOT=$(cd -P -- "$(dirname -- "$WRAPPER_PATH")/../.." && pwd -P)
# The running parent invokes this script afresh for every submission. Only
# GALR2 round-1 jobs receive current workflow sources; other jobs pass through.
JOBSCRIPT=$(/home/ji.cheng4-umw/miniforge3/envs/realm_env/bin/python3.11 \
    "$REPO_ROOT/utils/refresh_galr2_jobscript.py" "$JOBSCRIPT")
bsub -u '' "${BSB_ARGS[@]}" < "$JOBSCRIPT" 2>&1 | sed -n 's/.*Job <\([0-9]*\)>.*/\1/p'
