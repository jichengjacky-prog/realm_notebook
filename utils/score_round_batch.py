#!/usr/bin/env python3
"""Score Rosetta batches → <batch_dir>/scores_round<N>.csv.

This is the ARRAY ELEMENT used by the step 3 / step 7 slice controllers
(workflows/step3_score1.smk, workflows/step7_score2.smk): one LSF job array per
batch slice with configurable sequential batches per element. Round 1 consumes the weighted score
CSVs already published by Rosetta, reading each once without traversing
parameter directories. Round 2 can use the same published-score path with
--round2-score-source published, preserving the totals and contact evidence
already produced by Rosetta. The legacy placement-PDB path remains the default.
Both rounds skip zero-byte and header-only input score CSVs. Valid header-only
batch outputs represent completed no-hit batches and are retained on resume.

Invocation as an array element (batch chosen by LSF's 1-based index):

    python utils/score_round_batch.py --round 2 \
        --batch-list <pending list file> [--offset K] [--batches-per-task 10] \
        --tmp-root <output_dir/tmp> --batches-dir <output_dir/batches> \
        --realm <pipeline root> --weights-file <score_weights.json>

Invocation for a single batch (handy for debugging):

    python utils/score_round_batch.py --round 2 --batch-id 123 ...

Exit status: 0 when the batch's CSV was written, 1 on any failure, so a bad
element shows up as EXIT in LSF and the controller refuses to mark the slice
done.

Round 2 keeps ALL of the batch's round2/ output by default (placement PDBs,
raw/weighted scores, test_params).  `--cleanup-round2` opts into deleting the
heavy per-residue payload while still keeping `test_params` and `*.pdb`.
"""

from __future__ import annotations

import argparse
import csv
import glob
from itertools import chain
import os
from pathlib import Path
import shutil
import socket
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compact_round1 import read_compact_rows


class _Tee:
    """Write to the terminal AND the per-batch log file."""

    def __init__(self, *streams):
        self._streams = streams

    def write(self, data):
        for stream in self._streams:
            stream.write(data)
            stream.flush()
        return len(data)

    def flush(self):
        for stream in self._streams:
            stream.flush()


def _base_ligand(placement_name, ordered_ligands):
    """Match against batch names sorted by decreasing length once per batch."""
    for lig in ordered_ligands:
        if lig in placement_name:
            return lig
    return "_".join(placement_name.split("_")[:-1])


def _score_csv_rows(path, stats, required_fields=()):
    """Open once and skip zero-byte, header-only, and blank-row score CSVs."""
    with open(path, newline="") as handle:
        stats["csv_files"] += 1
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        if fields is None:
            stats["empty_csv_files"] += 1
            return
        if not set(required_fields).issubset(fields):
            raise ValueError(f"Invalid weighted score header: {path}")
        first = next(reader, None)
        if first is None:
            stats["empty_csv_files"] += 1
            return
        yield from chain([first], reader)


def read_published_scores(round_dir, stats=None, details=None):
    """Read canonical round<N>/<ligand>/<anchor>/weighted_scores.csv once.

    Preserve CSV row order, last valid score per placement, and motif ratios
    used by the previous CSV fallback. These CSVs already contain the weighted
    totals (including contact bonuses); do not apply weights or filters again.
    Skip zero-byte and header-only files after checking their contents. A size
    cutoff alone cannot distinguish a short valid CSV from an empty one.
    Missing files and malformed nonempty headers remain errors.
    """
    scores, motif_ratios = {}, {}
    if stats is None:
        stats = {}
    stats.update(csv_files=0, empty_csv_files=0)
    with os.scandir(round_dir) as ligands:
        for ligand in ligands:
            if not ligand.is_dir() or ligand.name.startswith("."):
                continue
            with os.scandir(ligand.path) as children:
                for anchor in children:
                    if not anchor.name.isdecimal() or not anchor.is_dir():
                        continue
                    path = os.path.join(anchor.path, "weighted_scores.csv")
                    for row in _score_csv_rows(path, stats, ("file", "total")):
                        name = os.path.basename(row.get("file", "")).replace(".pdb", "")
                        if not name:
                            continue
                        try:
                            scores[name] = float(row.get("total", "0"))
                            if details is not None:
                                details[name] = row
                        except (TypeError, ValueError):
                            pass
                        try:
                            motif_ratios[name] = float(row.get("real_motif_ratio", 0))
                        except (TypeError, ValueError):
                            pass
    return scores, motif_ratios


def read_round1_scores(round_dir, stats=None):
    archived = read_compact_rows(round_dir, 'weighted')
    if archived is not None:
        scores, motif_ratios = {}, {}
        if stats is not None:
            stats.update(csv_files=1, empty_csv_files=int(not archived), compacted_batches=1)
        for row in archived:
            name = os.path.basename(row.get('file', '')).replace('.pdb', '')
            if not name:
                continue
            try:
                scores[name] = float(row.get('total', '0'))
            except (TypeError, ValueError):
                pass
            try:
                motif_ratios[name] = float(row.get('real_motif_ratio', 0))
            except (TypeError, ValueError):
                pass
        return scores, motif_ratios
    return read_published_scores(round_dir, stats)


def _cleanup_round2(batch_dir):
    """Drop the heavy per-residue Rosetta output, keeping test_params and PDBs.

    OPT-IN: only runs with `--cleanup-round2` (the default keeps everything, so
    the placement PDBs survive for inspection and re-analysis).  Removes every
    direct child of every <batch_dir>/round2/<ligand>/ directory except
    `test_params` and `*.pdb`, plus the batch's rosetta_round2_*.log files.
    """
    round_dir = os.path.join(batch_dir, "round2")
    if os.path.isdir(round_dir):
        for lig_dir in sorted(glob.glob(os.path.join(round_dir, "*"))):
            if not os.path.isdir(lig_dir):
                continue
            for child in os.listdir(lig_dir):
                if child == "test_params" or child.endswith(".pdb"):
                    continue
                target = os.path.join(lig_dir, child)
                try:
                    if os.path.isdir(target) and not os.path.islink(target):
                        shutil.rmtree(target)
                    else:
                        os.remove(target)
                except OSError as exc:  # never fail scoring because cleanup failed
                    print(f"WARNING: could not remove {target}: {exc}")

    for stale in glob.glob(os.path.join(batch_dir, "rosetta_round2_*.log")):
        try:
            os.remove(stale)
        except OSError as exc:
            print(f"WARNING: could not remove {stale}: {exc}")


def score_batch(batch_id, round_num, args):
    """Score one batch; returns a process exit code."""
    batch_dir = os.path.join(args.tmp_root, f"batch_{batch_id}")
    if not os.path.isdir(batch_dir):
        print(f"ERROR: batch directory {batch_dir} does not exist")
        return 1
    round_dir = os.path.join(batch_dir, f"round{round_num}")
    if not os.path.isdir(round_dir):
        # Step 5 deliberately creates no round2 directory for a batch with
        # no selected ligands. Require its explicit upstream success markers
        # and empty selection list before accepting that as an empty result.
        selection = os.path.join(batch_dir, ".r2_ligands.txt")
        empty_round2 = (
            round_num == 2
            and os.path.isfile(os.path.join(batch_dir, "conformers_generated.done"))
            and os.path.isfile(os.path.join(batch_dir, "rosetta_round2.done"))
            and os.path.isfile(selection)
            and os.path.getsize(selection) == 0
        )
        if empty_round2:
            output = os.path.join(batch_dir, "scores_round2.csv")
            with open(output + ".tmp", "w", newline="") as fh:
                csv.writer(fh).writerow(["ligand", "score", "real_motif_ratio"])
            os.replace(output + ".tmp", output)
            message = f"batch {batch_id}: no selected round-2 ligands; wrote empty scores CSV"
            with open(os.path.join(batch_dir, "score_round2.log"), "w") as fh:
                fh.write(message + "\n")
            print(message)
            return 0
        print(f"ERROR: {round_dir} does not exist — nothing to score for batch {batch_id}")
        return 1

    out_csv = os.path.join(batch_dir, f"scores_round{round_num}.csv")
    log_path = os.path.join(batch_dir, f"score_round{round_num}.log")

    # Mirror everything into the per-batch log the old rules declared via log:.
    log = open(log_path, "w")
    real_out, real_err = sys.stdout, sys.stderr
    sys.stdout = _Tee(real_out, log)
    sys.stderr = _Tee(real_err, log)
    try:
        print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] host={socket.gethostname()} "
              f"array_index={os.environ.get('LSB_JOBINDEX', '-')} "
              f"batch={batch_id} round={round_num}")

        batch_file = os.path.join(args.batches_dir, f"{batch_id // 1000:04d}",
                                  f"batch_{batch_id}.txt")
        batch_ligands = set()
        with open(batch_file, "r") as fh:
            for line in fh:
                parts = line.strip().split(",")
                if len(parts) >= 1 and parts[0]:
                    batch_ligands.add(parts[0])

        io_stats = {"csv_files": 0, "empty_csv_files": 0}
        details = {}
        detail_columns = ['ddg', 'required_hbond_count', 'required_hbond_residue',
                          'required_hbond_atom', 'required_hbond_geometry'] if round_num == 2 else []
        if round_num == 1:
            scores, motif_ratios = read_round1_scores(round_dir, io_stats)
        elif getattr(args, 'round2_score_source', 'placements') == 'published':
            print('Round 2: using published CSV totals; no PDB traversal or rescoring')
            scores, motif_ratios = read_published_scores(round_dir, io_stats, details)
        else:
            # Keep round-2 PDB scoring and custom score weights unchanged.
            # Round 1 does not need the discovery module or its CDPKit imports.
            sys.path.insert(0, os.path.join(args.realm, "function", "discovery"))
            from utils import score_placements
            scores = score_placements(round_dir, weights_file=args.weights_file)
            motif_ratios = {}
            for csv_path in glob.glob(os.path.join(round_dir, "*", "*", "weighted_scores.csv")):
                for row in _score_csv_rows(csv_path, io_stats):
                    pdb_name = os.path.basename(row.get("file", ""))
                    lig_name = pdb_name.replace(".pdb", "")
                    if lig_name:
                        details[lig_name] = {key: row.get(key, '') for key in detail_columns}
                        try:
                            motif_ratios[lig_name] = float(row.get("real_motif_ratio", 0))
                        except ValueError:
                            pass
        print(f"batch {batch_id}: skipped {io_stats['empty_csv_files']} empty score CSVs "
              f"out of {io_stats['csv_files']} checked")

        best = {}
        ordered_ligands = sorted(batch_ligands, key=len, reverse=True)
        for lig, sc in scores.items():
            base = _base_ligand(lig, ordered_ligands)
            if base not in best or sc > best[base][0]:
                best[base] = (sc, lig, motif_ratios.get(lig, 0.0))

        # Write atomically: a killed element must never leave a half-written CSV
        # that a later run would mistake for a finished batch.
        tmp_csv = out_csv + ".tmp"
        with open(tmp_csv, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["ligand", "score", "real_motif_ratio"] + detail_columns)
            for base, (sc, lig, mr) in sorted(best.items(), key=lambda x: -x[1][0]):
                writer.writerow([lig, f"{sc:.6f}", f"{mr:.6f}"] +
                                [details.get(lig, {}).get(key, '') for key in detail_columns])
        os.replace(tmp_csv, out_csv)

        print(f"batch {batch_id}: scored {len(best)} unique ligands "
              f"(from {len(scores)} placements), round {round_num}")
        if not best:
            print(f"WARNING: batch {batch_id} has no scored placements — "
                  f"scores CSV contains only its header")

        # round1/ data is intentionally KEPT by step 3: nothing may delete it
        # before step 4.  For round 2 nothing is deleted either by default —
        # the placement PDBs (and raw/weighted scores) stay on disk so hits can
        # be inspected or re-analysed later.  Pass --cleanup-round2 to reclaim
        # the space (that path still keeps test_params and *.pdb).
        if round_num == 2 and args.cleanup_round2:
            _cleanup_round2(batch_dir)
        return 0
    except Exception as exc:  # noqa: BLE001 — report and fail the element
        import traceback
        traceback.print_exc()
        print(f"ERROR: scoring batch {batch_id} failed: {exc}")
        return 1
    finally:
        sys.stdout, sys.stderr = real_out, real_err
        log.close()


def _resolve_batch_ids(args):
    """Nonoverlapping batch group from the pending list and LSF array index."""
    if args.batch_id is not None:
        return [int(args.batch_id)]

    # LSF array indexes are 1-based.  Never fall back to a default here: a
    # missing/zero index would silently pick the wrong line (rows[-1] is the
    # LAST batch), so refuse to guess.
    raw = os.environ.get("LSB_JOBINDEX", "").strip()
    if not raw:
        raise SystemExit("ERROR: --batch-list needs an LSF array job, but "
                         "LSB_JOBINDEX is unset (use --batch-id for a single batch)")
    try:
        index = int(raw) - 1
    except ValueError:
        raise SystemExit(f"ERROR: unparsable LSB_JOBINDEX={raw!r}")
    if index < 0:
        raise SystemExit(f"ERROR: LSB_JOBINDEX={raw!r} is out of range (must be >= 1)")

    with open(args.batch_list, "r") as fh:
        rows = [line.strip() for line in fh if line.strip()]
    pos = args.offset + index * args.batches_per_task
    return [int(row) for row in rows[pos:pos + args.batches_per_task]]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--round", dest="round_num", type=int, choices=(1, 2), required=True)
    parser.add_argument("--batch-id", help="score this batch directly (no array index needed)")
    parser.add_argument("--batch-list", help="file with one batch id per line (array mode)")
    parser.add_argument("--offset", type=int, default=0,
                        help="index of the first list line covered by this array")
    parser.add_argument("--batches-per-task", type=int, default=1,
                        help="sequential batches per array element (default: 1 for legacy arrays)")
    parser.add_argument("--tmp-root", required=True)
    parser.add_argument("--batches-dir", required=True)
    parser.add_argument("--realm", required=True)
    parser.add_argument("--weights-file", required=True)
    parser.add_argument("--round2-score-source", choices=('placements', 'published'),
                        default='placements',
                        help="Round 2: published reads existing weighted totals once without PDB traversal; "
                             "placements recomputes scores with --weights-file (legacy default)")
    parser.add_argument("--cleanup-round2", action="store_true",
                        help="round 2 only: delete heavy round2/ payloads after "
                             "scoring (keeps test_params and *.pdb). Default: keep "
                             "everything so placement PDBs survive.")
    args = parser.parse_args(argv)

    if args.batch_id is None and not args.batch_list:
        parser.error("either --batch-id or --batch-list is required")
    if args.offset < 0 or args.batches_per_task < 1:
        parser.error("--offset must be nonnegative and --batches-per-task must be positive")

    batch_ids = _resolve_batch_ids(args)
    if not batch_ids:
        print(f"array element {os.environ.get('LSB_JOBINDEX', '?')} is past the end of "
              f"{args.batch_list} — nothing to do")
        return 0
    failures = 0
    for batch_id in batch_ids:
        # Finish independent batches even if one fails; a retry's pending list
        # contains only those without a completed CSV.
        failures += score_batch(batch_id, args.round_num, args) != 0
    if len(batch_ids) > 1:
        print(f"array task: {len(batch_ids) - failures}/{len(batch_ids)} batches succeeded")
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
