#!/usr/bin/env python3
"""Aggregate every batch's scores_round2.csv into the final top-ligands CSV.

Drop-in replacement for the inline python of step 8's `aggregate_results` rule.
The inline version re-sorted the FULL global ligand list (millions of names) once
per scored placement — O(rows x ligands x log ligands) — which takes hours with
2.7M ligands.  This version resolves each placement's base ligand by matching
the placement name's own underscore-separated tokens against the ligand set
(ligand names contain no "_"), which is O(rows x tokens^2) and takes seconds.

Same semantics as before:
  * a placement's base ligand is the LONGEST ligand name contained in it;
  * keep the highest-scoring placement per base ligand;
  * drop placements whose real_motif_ratio <= --min-motif-ratio;
  * emit the top --max-ligands bases by score.

Usage:
    python utils/aggregate_scores_round2.py \
        --tmp-root output/snakemake_state4/tmp \
        --batches-dir output/snakemake_state4/batches \
        --output output/snakemake_state4/top_ligands.csv \
        --min-motif-ratio 0.3 --max-ligands 1000
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import sys
import time

DETAIL_COLUMNS = ['ddg', 'required_hbond_count', 'required_hbond_residue',
                  'required_hbond_atom', 'required_hbond_geometry']


def load_placements(tmp_root):
    """All (placement, score, motif_ratio) rows of every scores_round2.csv."""
    rows = []
    files = sorted(glob.glob(os.path.join(tmp_root, "batch_*", "scores_round2.csv")))
    for path in files:
        try:
            with open(path, "r") as fh:
                for row in csv.DictReader(fh):
                    lig = (row.get("ligand") or "").strip()
                    if not lig:
                        continue
                    try:
                        score = float(row.get("score", ""))
                        motif = float(row.get("real_motif_ratio", ""))
                    except (TypeError, ValueError):
                        continue
                    rows.append((lig, score, motif, row))
        except OSError as exc:
            print(f"WARNING: could not read {path}: {exc}", file=sys.stderr)
    return files, rows


def build_ligand_index(batches_dir, wanted):
    """Global ligand set + chunk/subchunk for the ligands we actually need.

    `wanted` is the set of candidate tokens taken from the placement names, so
    the (ligand -> chunk info) map stays tiny even though the ligand universe is
    millions of names.
    """
    ligands = set()
    info = {}
    batch_files = sorted(glob.glob(os.path.join(batches_dir, "*", "batch_*.txt")))
    for path in batch_files:
        with open(path, "r") as fh:
            for line in fh:
                parts = line.rstrip("\n").split(",")
                if len(parts) < 4 or not parts[0]:
                    continue
                name = parts[0]
                ligands.add(name)
                if name in wanted:
                    info[name] = (parts[2], parts[3])
    return batch_files, ligands, info


def base_ligand(placement, ligands):
    """Longest ligand name contained in `placement` (token-span search)."""
    tokens = placement.split("_")
    best = None
    n = len(tokens)
    for start in range(n):
        # longest spans first, so the first hit is the longest
        for end in range(n, start, -1):
            if best is not None and (end - start) <= len(best.split("_")):
                break
            candidate = "_".join(tokens[start:end])
            if candidate in ligands:
                best = candidate
                break
    if best is None:
        # Same fallback as the original: strip the last token.
        best = "_".join(tokens[:-1]) if len(tokens) > 1 else placement
    return best


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tmp-root", required=True)
    parser.add_argument("--batches-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-motif-ratio", type=float, required=True)
    parser.add_argument("--max-ligands", type=int, required=True)
    parser.add_argument("--max-ddg", type=float, help="Keep placements with raw DDG at or below this value")
    args = parser.parse_args(argv)
    if args.max_ligands < 0:
        parser.error('max-ligands must be nonnegative; 0 retains all passing ligands')
    if args.max_ddg is not None and not math.isfinite(args.max_ddg):
        parser.error('max-ddg must be finite')

    t0 = time.time()
    files, rows = load_placements(args.tmp_root)
    print(f"read {len(rows)} scored placement(s) from {len(files)} scores_round2.csv "
          f"({time.time() - t0:.1f}s)")

    if not rows:
        # Still write a header-only file so downstream steps see a valid CSV.
        tmp = args.output + ".tmp"
        with open(tmp, "w", newline="") as fh:
            csv.writer(fh).writerow(["rank", "ligand_name", "score",
                                     "real_motif_ratio", "chunk", "subchunk"] + DETAIL_COLUMNS)
        os.replace(tmp, args.output)
        print(f"no scored placements — wrote header-only {args.output}")
        return 0

    # Candidate tokens: every ligand name must be one of these (ligand names
    # never contain "_", so they always appear as a single token).
    wanted = set()
    for lig, _score, _motif, _detail in rows:
        wanted.update(lig.split("_"))

    batch_files, ligands, info = build_ligand_index(args.batches_dir, wanted)
    print(f"indexed {len(ligands)} ligand name(s) from {len(batch_files)} batch file(s) "
          f"({time.time() - t0:.1f}s)")

    kept = 0
    seen = {}
    unresolved = 0
    for lig, score, motif, detail in rows:
        if not math.isfinite(motif) or motif <= args.min_motif_ratio:
            continue
        if args.max_ddg is not None:
            try:
                ddg = float(detail.get('ddg', ''))
            except (TypeError, ValueError):
                continue
            if not math.isfinite(ddg) or ddg > args.max_ddg:
                continue
        kept += 1
        base = base_ligand(lig, ligands)
        if base not in info:
            unresolved += 1
        chunk, subchunk = info.get(base, ("", ""))
        if base not in seen or score > seen[base][0]:
            seen[base] = (score, lig, motif, chunk, subchunk, detail)

    ranked = sorted(seen.items(), key=lambda kv: -kv[1][0])
    if args.max_ligands:
        ranked = ranked[:args.max_ligands]

    tmp = args.output + ".tmp"
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(tmp, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["rank", "ligand_name", "score", "real_motif_ratio",
                         "chunk", "subchunk"] + DETAIL_COLUMNS)
        for rank, (_base, (score, lig, motif, chunk, subchunk, detail)) in enumerate(ranked, 1):
            writer.writerow([rank, lig, f"{score:.6f}", f"{motif:.6f}", chunk, subchunk] +
                            [detail.get(key, '') for key in DETAIL_COLUMNS])
    os.replace(tmp, args.output)

    print(f"placements passing motif (>{args.min_motif_ratio}) and DDG "
          f"(<= {args.max_ddg if args.max_ddg is not None else 'unrestricted'}) filters: {kept}/{len(rows)}")
    print(f"unique base ligands: {len(seen)}; written: {len(ranked)} "
          f"(cap: {args.max_ligands or 'none'})")
    if unresolved:
        print(f"WARNING: {unresolved} placement(s) matched no ligand name in the batch files")
    print(f"wrote {args.output} in {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
