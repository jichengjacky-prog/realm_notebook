#!/usr/bin/env python3
"""
manual_filter_top_round1.py — manual stand-in for workflows/step4_filter.smk
(multithreaded edition)

Reads round-1 scores and writes the top-N ligand list, ranked by ddg
(most negative = best binding, ascending); placements below
--min-motif-ratio are filtered out, and --max-ddg keeps only placements
with ddg <= the given cutoff (e.g. --max-ddg -20 for the stricter round-2
rule).  Nothing is deleted — round1 temporary results are left untouched.

Because the list is ranked by ddg ascending, --max-ddg is equivalent to
post-filtering the written CSV afterwards: every qualifying ligand forms a
prefix of it, so filtering the 'ddg' column of an existing top list gives
exactly the same set — as long as the cutoff does not fall past the
--max-ligands boundary (then the cut list is truncated and you should
re-run with --max-ddg and a larger --max-ligands to recover the rest).

Two data sources are supported (--source):

  raw    (default) walk every per-placement
         <tmp_root>/batch_*/round1/<ligand>/<anchor>/raw_scores.csv
         and keep every column (file, ddg, total_motifs, significant_motifs,
         real_motif_ratio, hbond_motif_count, hbond_motif_energy_sum, total).
         Authoritative, but it opens ~27M small files on the shared FS.

  batch  read the small per-batch <tmp_root>/batch_*/scores_round1.csv
         written by workflows/step3_score1.smk (columns: ligand, score,
         real_motif_ratio).  Orders of magnitude cheaper, and the only
         source left once step 5 deletes round1/.  LOSSY, though: each
         batch carries only its single best placement per ligand, batches
         whose placement PDBs were missing when step 3 ran have few or no
         rows, and the motif/hbond columns do not exist at all.
         'score' is the weighted total from score_placements(), i.e. -ddg
         under the default weights, so ranking by score descending gives
         the same order as ranking by ddg ascending.  Ligands are recovered
         from the placement name using that batch's own batch_<id>.txt list.

         Filtering differs from the raw source, because step 3 keeps only
         ONE row per ligand: --min-motif-ratio is applied to that single
         best-scoring placement, whereas 'raw' tests every placement and
         keeps a ligand when any one of them passes.  'batch' is therefore
         stricter and can drop a real top hit — e.g. Z27074034 in batch_1
         is stored with mr=0.272727 (score 19.967), so it is discarded at
         --min-motif-ratio 0.3 even though another of its placements reaches
         ddg=-19.3316 at mr>0.3.  Where a ligand survives in both sources
         its ddg is identical (verified: PV-005619773076 -> -19.189150).
         Pass --min-motif-ratio 0 to rank purely by ddg.

  auto   use 'batch' when any scores_round1.csv exists, else 'raw'.

The batch source writes the subset of columns it actually has:
    ligand,placement,score,ddg,real_motif_ratio
(ddg is derived as -score so utils/histogram_top_ligands.py still works).
The raw source keeps its original 9-column schema.

Batches are processed in parallel (one worker thread per batch; --workers
controls the pool size) and a progress monitor prints the remaining queue
and the number of finished batches every --monitor-interval seconds.

Usage:
    python3 utils/manual_filter_top_round1.py \
        [--tmp-root output/snakemake_state4/tmp] \
        [--out output/snakemake_state4/top_ligands_round1.txt] \
        [--source raw|batch|auto] \
        [--max-ligands 10] [--min-motif-ratio 0.25] \
        [--batches-dir output/snakemake_state4/batches] \
        [--workers 32] [--monitor-interval 60]

    # cheap run straight off the batch-level scores
    python3 utils/manual_filter_top_round1.py --source batch \
        --max-ligands 100000 --min-motif-ratio 0.3
"""

import argparse
import csv
import glob
import heapq
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
REALM = os.path.dirname(HERE)  # utils/ is directly under the realm root

# Columns of raw_scores.csv, in header order (written by
# function/rosetta/score_placed_ligands_with_filtering.py).
RAW_COLUMNS = [
    "file",
    "ddg",
    "total_motifs",
    "significant_motifs",
    "real_motif_ratio",
    "hbond_motif_count",
    "hbond_motif_energy_sum",
    "total",
]


def discover_batches_dir(tmp_root):
    """batches dir (batch ligand lists) lives next to tmp_root."""
    return os.path.join(os.path.dirname(os.path.abspath(tmp_root)), "batches")


def load_batch_ligands_global(batches_dir):
    """Collect all known base ligand names from batches/batch_*.txt files."""
    batch_ligands_global = set()
    if not batches_dir or not os.path.isdir(batches_dir):
        return batch_ligands_global
    for batch_file in glob.glob(os.path.join(batches_dir, "*", "batch_*.txt")):
        try:
            with open(batch_file, "r") as fh:
                for line in fh:
                    parts = line.strip().split(",")
                    if len(parts) >= 1 and parts[0]:
                        batch_ligands_global.add(parts[0])
        except OSError:
            continue
    return batch_ligands_global


def get_base_ligand_global(placement_name, batch_ligands_global, sorted_ligands=None):
    # Fast path: the round1 dir name IS the canonical ligand name for
    # virtually all placements — an exact set lookup avoids scanning the
    # ~2.7M-name substring list per row.
    if placement_name in batch_ligands_global:
        return placement_name
    # Slow path (merged/variant names): substring scan over the
    # pre-sorted (length desc) list, exactly like step3/step4 grouping.
    for lig in sorted_ligands if sorted_ligands is not None else sorted(batch_ligands_global, key=len, reverse=True):
        if lig in placement_name:
            return lig
    # Fallback: placement_name is already the canonical ligand name (the
    # path segment right after round1/), so keep it as-is.  The old
    # '_'.join(name.split('_')[:-1]) hack returned '' for names without
    # underscores and merged unrelated ligands into one base.
    return placement_name


def process_batch(batch_dir, min_motif_ratio, batch_ligands_global, sorted_ligands=None,
                  max_ddg=None):
    """Aggregate one batch's round1 raw_scores.csv files.

    Returns (seen, n_rows, n_files) where seen maps base ligand → the best
    qualifying placement row of that batch (dict of all raw_scores.csv
    columns plus "ligand" and "_ddg").  "Best" = most negative ddg (best
    binding).

    Only rows with real_motif_ratio > min_motif_ratio qualify; header-only
    files (zero placements) contribute no rows.

    Implementation notes (this is the hot path — it was 60x slower with
    glob.glob('round1/*/*/raw_scores.csv'), which expands 3 wildcard
    levels with per-entry stats on the shared filesystem):
      * os.scandir walks only the two directory levels we need
        (round1/<lig>/<res>), never descending into placements/.
      * header-only raw_scores.csv files (105 bytes, zero placements)
        are detected via stat size and never opened.
      * base-ligand matching uses an exact set lookup first (see
        get_base_ligand_global); the sorted substring scan is a rare
        fallback for merged/variant names.
    """
    seen = {}
    n_rows = 0
    n_files = 0
    r1 = os.path.join(batch_dir, "round1")
    try:
        with os.scandir(r1) as it:
            lig_dirs = [(e.name, e.path) for e in it if e.is_dir()]
    except OSError:
        return seen, n_rows, n_files
    for lig, lig_path in lig_dirs:
        try:
            with os.scandir(lig_path) as it2:
                res_dirs = [(e.name, e.path) for e in it2 if e.is_dir()]
        except OSError:
            continue
        for res, res_path in res_dirs:
            sf = os.path.join(res_path, "raw_scores.csv")
            try:
                if os.path.getsize(sf) <= 105:
                    n_files += 1
                    continue  # header-only marker, no placements
            except OSError:
                continue
            n_files += 1
            try:
                with open(sf, "r") as fh:
                    reader = csv.DictReader(fh)
                    for row in reader:
                        if not row.get("file"):
                            continue  # header-only marker, no placements
                        try:
                            ddg = float(row["ddg"])
                            mr = float(row["real_motif_ratio"])
                        except (KeyError, ValueError):
                            continue
                        if mr <= min_motif_ratio:
                            continue
                        if max_ddg is not None and ddg > max_ddg:
                            continue
                        n_rows += 1
                        base = get_base_ligand_global(lig, batch_ligands_global, sorted_ligands)
                        # Best placement per base = most negative ddg.
                        if base not in seen or ddg < seen[base]["_ddg"]:
                            entry = {col: row.get(col, "") for col in RAW_COLUMNS}
                            entry["ligand"] = lig
                            entry["_ddg"] = ddg
                            seen[base] = entry
            except OSError as e:
                print(f"WARNING: cannot read {sf}: {e}", file=sys.stderr)
    return seen, n_rows, n_files


def keep_top_n(seen, max_ligands):
    """Return the max_ligands bases with the most negative ddg, as a list
    of (ddg, base, row) tuples sorted ascending by ddg (best first)."""
    entries = [(row["_ddg"], base, row) for base, row in seen.items()]
    return heapq.nsmallest(max_ligands, entries, key=lambda e: (e[0], e[1]))


def write_top_list(entries, out_path):
    """Write header 'ligand' + all raw_scores.csv columns, one row per top ligand."""
    header = ["ligand"] + RAW_COLUMNS
    with open(out_path, "w") as fh:
        fh.write(",".join(header) + "\n")
        for ddg, base, row in entries:
            # First column = the round1 dir name (same convention as step4's
            # top_ligands_round1.txt, which step5 matches against).
            fields = [row.get("ligand", base)]
            for col in RAW_COLUMNS:
                val = row.get(col, "")
                if col == "file":
                    fields.append(val)
                elif col == "hbond_motif_count":
                    try:
                        fields.append(str(int(float(val))))
                    except (TypeError, ValueError):
                        fields.append(val)
                else:
                    try:
                        fields.append(f"{float(val):.6f}")
                    except (TypeError, ValueError):
                        fields.append(val)
            fh.write(",".join(fields) + "\n")
    return len(entries)


# ── Batch-level source (workflows/step3_score1.smk output) ───────────────
# One small CSV per batch: <tmp_root>/batch_<id>/scores_round1.csv with
# columns ligand,score,real_motif_ratio — the batch's single best placement
# per ligand.  BATCH_SHARD_SIZE mirrors shared_config.smk.
BATCH_SHARD_SIZE = 1000
SPARSE_BATCH_ROWS = 50  # a scores file with fewer rows is flagged as suspicious


def batch_scores_path(batch_dir):
    """Path of the step-3 per-batch scores CSV for one batch dir."""
    return os.path.join(batch_dir, "scores_round1.csv")


def batch_file_for(batches_dir, batch_id):
    """batches/<shard>/batch_<id>.txt — shards hold BATCH_SHARD_SIZE files."""
    return os.path.join(
        batches_dir, f"{batch_id // BATCH_SHARD_SIZE:04d}", f"batch_{batch_id}.txt"
    )


def load_batch_ligand_list(batches_dir, batch_id):
    """Read one batch's ligand names (first CSV column); None if unreadable."""
    names = []
    try:
        with open(batch_file_for(batches_dir, batch_id), "r") as fh:
            for line in fh:
                parts = line.strip().split(",")
                if parts and parts[0]:
                    names.append(parts[0])
    except OSError:
        return None
    return names


def make_base_finder(ligand_names):
    """Return find(placement_name) -> base ligand name (or None).

    Batch-level rows store a full placement name
    ("res62_orexin_state4_receptor_R_PV-005619773076_14_16"), not the round1
    dir name, so the ligand has to be recovered from it.  Only this batch's
    ~500 ligands are searched — searching the ~2.7M global list per row is
    what the raw path avoids by pre-sorting it once.

    Ligand ids are single '_'-separated tokens in practice (PV-…, Z…), so
    the common case is one O(tokens) pass.  The contiguous-token-join scan
    is a fallback for ids that themselves contain underscores; it takes the
    longest match, mirroring the raw path's longest-substring rule.
    """
    lig_set = set(ligand_names)
    if not lig_set:
        return lambda placement_name: None

    def find(placement_name):
        if placement_name in lig_set:
            return placement_name
        toks = placement_name.split("_")
        best = None
        for tok in toks:  # fast path: ligand id is a whole token
            if tok in lig_set and (best is None or len(tok) > len(best)):
                best = tok
        if best is not None:
            return best
        n = len(toks)  # slow path: multi-token ligand id
        for i in range(n):
            for j in range(i + 2, n + 1):
                cand = "_".join(toks[i:j])
                if cand in lig_set and (best is None or len(cand) > len(best)):
                    best = cand
        return best

    return find


def process_batch_scores(batch_dir, min_motif_ratio, batches_dir, max_ddg=None):
    """Aggregate one batch's step-3 scores_round1.csv.

    Returns (seen, n_rows, n_files, n_unmatched):
      * seen maps base ligand -> row dict (ligand, placement, score,
        real_motif_ratio and "_ddg" for keep_top_n);
      * n_rows counts rows passing the min-motif-ratio filter;
      * n_files is 1 when the batch has a scores_round1.csv, else 0;
      * n_unmatched counts rows whose ligand could not be resolved against
        the batch's own ligand list (the placement name is kept instead).
    """
    seen = {}
    n_rows = 0
    n_files = 0
    n_unmatched = 0

    sf = batch_scores_path(batch_dir)
    if not os.path.isfile(sf):
        return seen, n_rows, n_files, n_unmatched
    n_files = 1

    try:
        batch_id = int(os.path.basename(batch_dir).split("_")[-1])
    except ValueError:
        batch_id = -1
    names = load_batch_ligand_list(batches_dir, batch_id) if batch_id >= 0 else None
    find = make_base_finder(names) if names else None

    try:
        with open(sf, "r") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                placement = (row.get("ligand") or "").strip()
                if not placement:
                    continue
                try:
                    score = float(row.get("score") or "")
                    mr = float(row.get("real_motif_ratio") or 0.0)
                except (TypeError, ValueError):
                    continue
                if mr <= min_motif_ratio:
                    continue
                # score == -ddg, so most negative ddg == highest score.
                ddg = -score
                if max_ddg is not None and ddg > max_ddg:
                    continue
                n_rows += 1
                base = find(placement) if find else None
                if not base:
                    base = placement
                    n_unmatched += 1
                if base not in seen or ddg < seen[base]["_ddg"]:
                    seen[base] = {
                        "ligand": base,
                        "placement": placement,
                        "score": score,
                        "real_motif_ratio": mr,
                        "_ddg": ddg,
                    }
    except OSError as e:
        print(f"WARNING: cannot read {sf}: {e}", file=sys.stderr)

    return seen, n_rows, n_files, n_unmatched


def write_top_list_from_batch_scores(entries, out_path):
    """Write the top list built from batch-level scores_round1.csv.

    Only the columns that actually exist in the source are written:
    ligand,placement,score,ddg,real_motif_ratio.  'ligand' stays the first
    column (step5 matches top_ligands_round1.txt against it) and 'ddg' is
    derived as -score so utils/histogram_top_ligands.py works unchanged.
    """
    header = ["ligand", "placement", "score", "ddg", "real_motif_ratio"]
    with open(out_path, "w") as fh:
        fh.write(",".join(header) + "\n")
        for ddg, base, row in entries:
            fh.write(
                ",".join(
                    [
                        row.get("ligand", base),
                        row.get("placement", ""),
                        f"{row.get('score', 0.0):.6f}",
                        f"{ddg:.6f}",
                        f"{row.get('real_motif_ratio', 0.0):.6f}",
                    ]
                )
                + "\n"
            )
    return len(entries)


def run_batch_source(batch_dirs, out_path, batches_dir, args):
    """Scan the per-batch scores_round1.csv files and write the top list."""
    print(
        "\nNOTE: --source batch reads <tmp_root>/batch_*/scores_round1.csv (the\n"
        "      step-3 output) instead of the per-placement round1 raw_scores.csv\n"
        "      tree.  It is orders of magnitude cheaper, but LOSSY: each batch\n"
        "      carries only its single best placement per ligand (ligand, score,\n"
        "      real_motif_ratio); batches whose placement PDBs were missing when\n"
        "      step 3 ran have few or no rows, and total_motifs /\n"
        "      significant_motifs / hbond_* do not exist.  Use --source raw when\n"
        "      round1/ is still present and you need the full columns.\n"
        "\n"
        f"      --min-motif-ratio {args.min_motif_ratio} is applied to each ligand's\n"
        "      single best-scoring placement (all step 3 stored), so it is\n"
        "      stricter than the raw source, which tests every placement.\n",
        flush=True,
    )
    if args.max_ddg is not None:
        print(
            f"      --max-ddg {args.max_ddg}: keeping only ligands whose placement "
            f"reaches ddg <= {args.max_ddg}\n",
            flush=True,
        )

    total_batches = len(batch_dirs)
    state = {"finished": 0, "rows": 0, "n_seen": 0, "stop": threading.Event()}
    started = time.monotonic()

    def monitor():
        while not state["stop"].is_set():
            state["stop"].wait(args.monitor_interval)
            if state["stop"].is_set():
                break
            elapsed = time.monotonic() - started
            remaining = total_batches - state["finished"]
            if state["finished"] > 0:
                rate = state["finished"] / elapsed  # batches per second
                eta_min = remaining / rate / 60.0 if rate > 0 else float("nan")
                eta_txt = f" | ETA: {eta_min:6.1f} min"
            else:
                eta_txt = ""
            print(
                f"[{elapsed/60.0:5.1f} min] queue: {remaining} pending | "
                f"finished batches: {state['finished']}/{total_batches} | "
                f"rows: {state['rows']} | unique ligands: {state['n_seen']}{eta_txt}",
                flush=True,
            )

    monitor_thread = threading.Thread(target=monitor, daemon=True)
    monitor_thread.start()

    seen = {}
    n_rows = 0
    n_files = 0
    n_unmatched = 0
    n_with_scores = 0
    n_missing_scores = 0
    n_sparse = 0

    def merge_result(future):
        nonlocal n_rows, n_files, n_unmatched
        nonlocal n_with_scores, n_missing_scores, n_sparse
        try:
            batch_seen, batch_rows, batch_files, batch_unmatched = future.result()
        except Exception as e:
            # One bad batch must not kill the whole scan.
            print(f"WARNING: batch failed and was skipped: {e}", file=sys.stderr)
            state["finished"] += 1
            return
        n_rows += batch_rows
        n_files += batch_files
        n_unmatched += batch_unmatched
        if batch_files:
            n_with_scores += 1
            if batch_rows < SPARSE_BATCH_ROWS:
                n_sparse += 1
        else:
            n_missing_scores += 1
        for base, row in batch_seen.items():
            if base not in seen or row["_ddg"] < seen[base]["_ddg"]:
                seen[base] = row
        state["finished"] += 1
        state["rows"] = n_rows
        state["n_seen"] = len(seen)

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [
            executor.submit(
                process_batch_scores, bd, args.min_motif_ratio, batches_dir,
                args.max_ddg,
            )
            for bd in batch_dirs
        ]
        for fut in as_completed(futures):
            merge_result(fut)

    state["stop"].set()
    monitor_thread.join(timeout=2)

    elapsed = time.monotonic() - started
    print(
        f"scan finished in {elapsed/60.0:.2f} min: {total_batches} batches, "
        f"{n_rows} qualifying rows from {n_files} scores_round1.csv files",
        flush=True,
    )
    print(
        f"batches with scores file       : {n_with_scores} "
        f"(of which fewer than {SPARSE_BATCH_ROWS} rows: {n_sparse})"
    )
    print(f"batches without scores file    : {n_missing_scores}")
    if n_missing_scores or n_sparse:
        print(
            "WARNING: those batches contribute little or nothing — the top list\n"
            "         is biased towards batches that scored well at step 3.",
            file=sys.stderr,
        )
    if n_unmatched:
        print(
            f"WARNING: {n_unmatched} rows kept the raw placement name as the "
            f"ligand (missing/unreadable batch ligand list)",
            file=sys.stderr,
        )
    print(f"unique base ligands with hits  : {len(seen)}")

    if not seen:
        print("WARNING: no qualifying placements found — nothing to write")
        sys.exit(0)

    entries = keep_top_n(seen, args.max_ligands)
    n_top = write_top_list_from_batch_scores(entries, out_path)
    print(f"wrote {n_top} top ligands to {out_path}")

    print("\nTop ligands (ranked by ddg, most negative = best):")
    for ddg, base, row in entries:
        print(
            f"  {base}: ddg={ddg:.6f} score={row.get('score', 0.0):.6f} "
            f"real_motif_ratio={row.get('real_motif_ratio', 0.0):.6f}"
        )


def _batch_sort_key(path):
    """Sort batch_<id> dirs numerically when possible (batch_1000 < batch_2)."""
    name = os.path.basename(path)
    try:
        return (0, int(name.split("_")[-1]))
    except ValueError:
        return (1, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tmp-root",
        default=os.path.join(REALM, "output", "snakemake_state4", "tmp"),
        help="directory holding batch_*/round1 data (default: output/snakemake_state4/tmp)",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="output top-ligand CSV (default: <tmp_root>/../top_ligands_round1.txt)",
    )
    parser.add_argument("--max-ligands", type=int, default=10)
    parser.add_argument("--min-motif-ratio", type=float, default=0.25)
    parser.add_argument(
        "--max-ddg",
        type=float,
        default=None,
        help=(
            "keep only placements with ddg <= this cutoff (e.g. --max-ddg -20). "
            "Default: no ddg cutoff.  Applied during selection, which for the "
            "ddg-sorted output is the same as post-filtering the written CSV"
        ),
    )
    parser.add_argument(
        "--batches-dir",
        default=None,
        help="batches dir with batch_*.txt ligand lists (default: <tmp_root>/../batches)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(32, (os.cpu_count() or 4) + 4),
        help="number of worker threads (default: min(32, cpu+4))",
    )
    parser.add_argument(
        "--source",
        choices=("raw", "batch", "auto"),
        default="raw",
        help=(
            "where round-1 scores come from: 'raw' (default) walks every "
            "per-placement round1/<ligand>/<anchor>/raw_scores.csv; 'batch' "
            "reads the small per-batch scores_round1.csv instead (far less "
            "I/O, but lossy — see the module docstring); 'auto' picks 'batch' "
            "when any scores_round1.csv exists, otherwise 'raw'"
        ),
    )
    parser.add_argument(
        "--monitor-interval",
        type=float,
        default=60.0,
        help="progress print interval in seconds (default: 60)",
    )
    args = parser.parse_args()

    tmp_root = os.path.abspath(args.tmp_root)
    out_path = args.out or os.path.join(os.path.dirname(tmp_root), "top_ligands_round1.txt")
    batches_dir = args.batches_dir or discover_batches_dir(tmp_root)

    if not os.path.isdir(tmp_root):
        print(f"ERROR: tmp root not found: {tmp_root}", file=sys.stderr)
        sys.exit(1)

    print(f"tmp root        : {tmp_root}")
    print(f"batches dir     : {batches_dir}")
    print(f"output          : {out_path}")
    print(f"max ligands     : {args.max_ligands}")
    print(f"min motif ratio : {args.min_motif_ratio}")
    print(f"max ddg         : {args.max_ddg if args.max_ddg is not None else '(no cutoff)'}")
    print(f"workers         : {args.workers}")
    print(f"monitor interval: {args.monitor_interval}s")

    # ── Enumerate batches ────────────────────────────────────────────────
    batch_dirs = sorted(
        (
            d
            for d in glob.glob(os.path.join(tmp_root, "batch_*"))
            if os.path.isdir(d)
        ),
        key=_batch_sort_key,
    )
    total_batches = len(batch_dirs)
    print(f"batches to scan: {total_batches}")
    if total_batches == 0:
        print("WARNING: no batch dirs found under tmp root — nothing to write")
        sys.exit(0)

    # ── Resolve the data source ──────────────────────────────────────────
    source = args.source
    if source == "auto":
        n_with_scores = sum(
            1 for d in batch_dirs if os.path.isfile(batch_scores_path(d))
        )
        source = "batch" if n_with_scores > 0 else "raw"
        print(
            f"source          : auto -> {source} "
            f"({n_with_scores}/{total_batches} batches have scores_round1.csv)"
        )
    else:
        print(f"source          : {source}")

    # ── Batch-level path: 6000 small scores_round1.csv files ─────────────
    # Deliberately skips load_batch_ligands_global(): reading all ~2.7M
    # ligand names is pointless here, since each batch resolves its own
    # placements against its own batch_<id>.txt list.
    if source == "batch":
        run_batch_source(batch_dirs, out_path, batches_dir, args)
        return

    # ── Raw path: every per-placement raw_scores.csv ─────────────────────
    batch_ligands_global = load_batch_ligands_global(batches_dir)
    print(f"known base ligands from batches dir: {len(batch_ligands_global)}")

    # ── Shared progress state (monitor thread only reads; main thread writes) ──
    state = {
        "finished": 0,
        "rows": 0,
        "n_files": 0,
        "n_seen": 0,
        "stop": threading.Event(),
    }
    started = time.monotonic()

    def monitor():
        while not state["stop"].is_set():
            state["stop"].wait(args.monitor_interval)
            if state["stop"].is_set():
                break
            elapsed = time.monotonic() - started
            remaining = total_batches - state["finished"]
            if state["finished"] > 0:
                rate = state["finished"] / elapsed  # batches per second
                eta_min = remaining / rate / 60.0 if rate > 0 else float("nan")
                eta_txt = f" | ETA: {eta_min:6.1f} min"
            else:
                eta_txt = ""
            print(
                f"[{elapsed/60.0:5.1f} min] queue: {remaining} pending | "
                f"finished batches: {state['finished']}/{total_batches} | "
                f"rows: {state['rows']} | unique ligands: {state['n_seen']}{eta_txt}",
                flush=True,
            )

    monitor_thread = threading.Thread(target=monitor, daemon=True)
    monitor_thread.start()

    # ── Parallel scan: one task per batch ────────────────────────────────
    seen = {}
    n_rows = 0
    n_files = 0

    def merge_result(future):
        nonlocal n_rows, n_files
        try:
            batch_seen, batch_rows, batch_files = future.result()
        except Exception as e:
            # One bad batch must not kill the whole scan: count it as
            # finished and keep going (its data is simply not aggregated).
            print(f"WARNING: batch failed and was skipped: {e}", file=sys.stderr)
            state["finished"] += 1
            return
        n_rows += batch_rows
        n_files += batch_files
        for base, row in batch_seen.items():
            if base not in seen or row["_ddg"] < seen[base]["_ddg"]:
                seen[base] = row
        state["finished"] += 1
        state["rows"] = n_rows
        state["n_files"] = n_files
        state["n_seen"] = len(seen)

    # Pre-sort the (huge) ligand set ONCE — sorting it per placement row
    # (as a naive get_base_ligand_global would) costs ~0.5s per row.
    sorted_ligands = tuple(sorted(batch_ligands_global, key=len, reverse=True))

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [
            executor.submit(
                process_batch, bd, args.min_motif_ratio,
                batch_ligands_global, sorted_ligands,
                args.max_ddg,
            )
            for bd in batch_dirs
        ]
        for fut in as_completed(futures):
            merge_result(fut)

    state["stop"].set()
    monitor_thread.join(timeout=2)

    elapsed = time.monotonic() - started
    print(
        f"scan finished in {elapsed/60.0:.1f} min: "
        f"{state['finished']}/{total_batches} batches, "
        f"{n_rows} placement rows from {n_files} raw_scores.csv files",
        flush=True,
    )
    print(f"unique base ligands with hits: {len(seen)}")

    if not seen:
        print("WARNING: no qualifying placements found — nothing to write")
        sys.exit(0)

    entries = keep_top_n(seen, args.max_ligands)
    n_top = write_top_list(entries, out_path)
    print(f"wrote {n_top} top ligands to {out_path}")

    print("\nTop ligands (ranked by ddg, most negative = best):")
    for ddg, base, row in entries:
        print(
            f"  {base}: ddg={ddg:.6f} "
            f"real_motif_ratio={row.get('real_motif_ratio', '')} "
            f"total_motifs={row.get('total_motifs', '')}"
        )


if __name__ == "__main__":
    main()
