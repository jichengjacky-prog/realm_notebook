# Shared discovery runtime

Reuse `/home/ji.cheng4-umw/miniforge3/envs/realm_env` in place for discovery controllers and launch bundles. Supply its Python and Snakemake to launchers through explicit paths. Do not clone or copy this environment into run directories or bundles.

For group launches, check that `summer.thyme-umw` can traverse the environment's parent directories, read its runtime files, and execute the required binaries. If a required path needs a permission change, add only the missing group bits to that path. Keep unrelated home files and other Conda environments outside the permission change.

# Smoke runs

Place future smoke-run code and artifacts under `tests/` or `tmp/`. Keep reusable test scripts and fixtures in `tests/`. Put one-off scripts, logs, trajectories, and generated reports in a run-specific directory under `tmp/`.

## Temporary folder cleanup

Use `rsync` with an empty source to delete all contents of a `tmp` folder while keeping the folder itself. Run this from the repository root for `output/snakemake_state4/tmp`.

```bash
(
  set -e
  empty_dir=$(mktemp -d)
  trap 'rmdir -- "$empty_dir"' EXIT
  rsync -r --delete --one-file-system -- "$empty_dir/" output/snakemake_state4/tmp/
)
```
