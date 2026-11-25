#!/usr/bin/env python3
"""Backfill `.conformers_ok` markers for ligands whose conformers are complete.

Context: step 5's controller previously decided a ligand was finished by
counting `.params` files against `num_conformers`.  That is not a usable test:
`create_test_params_dir` always writes one original params file (so any count
passed even with zero conformers), while CDPKit's yield is molecule-dependent
and is routinely BELOW the requested number (observed 165 and 99 of 200), so a
strict count could never be satisfied either.  Success is now recorded by the
child as `round2/<ligand>/.conformers_ok`, and the controller waits on that.

Ligands generated before the marker existed have no marker.  This script infers
completeness safely: the child prints `Generated N conformers` once CDPKit
returns and only converts afterwards, so a ligand is complete exactly when its
params count has reached N.  A run interrupted part-way has fewer params than N
and is deliberately NOT marked, so it gets regenerated.

Idempotent and safe to run while conformer jobs are still in flight: a ligand
that is mid-generation simply fails the test and stays unmarked.

Usage:
    python3 utils/backfill_conformer_markers.py            # dry run
    python3 utils/backfill_conformer_markers.py --write    # write markers
"""

import argparse
import os
import re
import sys
import glob

GENERATED_RE = re.compile(r"^\s*Generated (\d+) conformers\s*$", re.M)


def count_params(test_params_dir):
    try:
        with os.scandir(test_params_dir) as it:
            return sum(1 for e in it if e.name.endswith(".params"))
    except OSError:
        return -1


def generated_max(batch_dir, ligand):
    """Largest 'Generated N conformers' across every attempt, or None."""
    out_path = os.path.join(batch_dir, "genconf_%s.out" % ligand)
    if not os.path.isfile(out_path):
        return None
    try:
        with open(out_path, errors="ignore") as fh:
            text = fh.read()
    except OSError:
        return None
    values = [int(m.group(1)) for m in GENERATED_RE.finditer(text)]
    return max(values) if values else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tmp-root", default=None,
                        help="default: <repo>/output/snakemake_state4/tmp")
    parser.add_argument("--write", action="store_true",
                        help="actually write markers (default is a dry run)")
    parser.add_argument("--limit", type=int, default=0,
                        help="stop after N candidates (0 = no limit)")
    args = parser.parse_args()

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp_root = args.tmp_root or os.path.join(repo, "output", "snakemake_state4", "tmp")

    total = already = candidates = 0
    complete, truncated, unverifiable = [], [], []

    for test_params in glob.glob(os.path.join(tmp_root, "batch_*", "round2", "*", "test_params")):
        ligand_dir = os.path.dirname(test_params)
        ligand = os.path.basename(ligand_dir)
        batch_dir = os.path.dirname(os.path.dirname(ligand_dir))
        total += 1

        marker = os.path.join(ligand_dir, ".conformers_ok")
        if os.path.isfile(marker):
            already += 1
            continue

        n = count_params(test_params)
        if n <= 1:                      # nothing beyond the original params file
            continue
        candidates += 1

        gen = generated_max(batch_dir, ligand)
        if gen is None:
            unverifiable.append((ligand, n))
        elif n >= gen:
            complete.append((ligand_dir, marker, n, gen))
        else:
            truncated.append((ligand, n, gen))

        if args.limit and candidates >= args.limit:
            break

    print(f"round2 ligand dirs scanned     : {total}")
    print(f"  already marked               : {already}")
    print(f"  candidates (params > 1)      : {candidates}")
    print()
    print(f"  COMPLETE (params >= generated): {len(complete)}")
    print(f"  truncated, will regenerate    : {len(truncated)}")
    print(f"  unverifiable (no .out / no N) : {len(unverifiable)}")
    for lig, n in unverifiable[:5]:
        print(f"      {lig}: {n} params, no 'Generated N' found")
    for lig, n, gen in truncated[:5]:
        print(f"      {lig}: {n} of {gen} — left unmarked")

    if not args.write:
        print("\nDRY RUN — no markers written. Re-run with --write.")
        return 0

    written = failed = 0
    for ligand_dir, marker, n, gen in complete:
        try:
            with open(marker, "w"):
                pass
            written += 1
        except OSError as exc:
            failed += 1
            print(f"  FAILED {marker}: {exc}", file=sys.stderr)
    print(f"\nmarkers written: {written}   failed: {failed}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
