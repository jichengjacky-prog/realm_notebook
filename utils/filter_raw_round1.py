#!/usr/bin/env python3
"""Collect Step 4 hits by raw total, filtering motif ratio before selecting each ligand.

Reads only round1/<ligand>/<numeric-anchor>/raw_scores.csv. Parameter and
placement trees are not scanned. Publish atomically after all batches succeed.
Export the raw ddg from the same placement selected by total, not -total.
"""
import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import csv
import glob
import heapq
from itertools import chain
import json
import math
import os
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compact_round1 import read_compact_rows


def batch_files(batches_dir):
    files = glob.glob(os.path.join(batches_dir, '*', 'batch_*.txt'))
    return sorted(files, key=lambda p: int(Path(p).stem.split('_')[-1]))


def ligand_index(files):
    names = set()
    for path in files:
        with open(path, newline='') as handle:
            for row in csv.reader(handle):
                if row and row[0]:
                    names.add(row[0])
    return names, sorted(names, key=lambda n: (-len(n), n))


def confirmed_empty_weighted(anchor):
    """A valid, header-only paired CSV proves there are no scored placements.

    Missing, truncated or populated weighted CSVs do not justify dropping a
    missing raw input. Weighted scores are never substituted for raw totals.
    """
    try:
        with open(os.path.join(anchor, 'weighted_scores.csv'), newline='') as handle:
            reader = csv.DictReader(handle)
            if not {'file', 'total', 'real_motif_ratio'}.issubset(reader.fieldnames or []):
                return False
            return next(reader, None) is None
    except FileNotFoundError:
        return False


def scan_batch(batch_id, tmp_root, names, ordered_names, min_motif_ratio):
    root = Path(tmp_root) / f'batch_{batch_id}' / 'round1'
    seen = {}
    counts = dict(csv_files=0, empty_csv_files=0, missing_raw_confirmed_empty=0, placement_rows=0,
                  qualified_rows=0, invalid_rows=0)
    archived = read_compact_rows(root, 'raw')
    if archived is not None:
        counts['compacted_batches'] = 1
        # Match the original directory traversal, including equal-score ties.
        for row in sorted(archived, key=lambda r: (r['ligand_id'], r['anchor_residue'])):
            ligand = row['ligand_id']
            base = ligand if ligand in names else next((n for n in ordered_names if n in ligand), ligand)
            counts['placement_rows'] += 1
            try:
                score, motif, ddg = (float(row[k]) for k in ('total', 'real_motif_ratio', 'ddg'))
                if not all(math.isfinite(v) for v in (score, motif, ddg)):
                    raise ValueError('Non-finite score')
            except (KeyError, TypeError, ValueError):
                counts['invalid_rows'] += 1
                continue
            if motif <= min_motif_ratio:
                continue
            counts['qualified_rows'] += 1
            if base not in seen or score > seen[base][0]:
                seen[base] = (score, ligand, motif, ddg)
        return seen, counts
    with os.scandir(root) as entries:
        ligands = sorted((e.name, e.path) for e in entries
                         if not e.name.startswith('.') and e.is_dir())
    for ligand, directory in ligands:
        # Exact lookup avoids sorting millions of known IDs per placement.
        # Retain the old longest-substring fallback for variant directory names.
        base = ligand if ligand in names else next(
            (n for n in ordered_names if n in ligand), ligand)
        with os.scandir(directory) as entries:
            anchors = sorted(e.path for e in entries if e.name.isdecimal() and e.is_dir())
        for anchor in anchors:
            path = os.path.join(anchor, 'raw_scores.csv')
            try:
                raw_handle = open(path, newline='')
            except FileNotFoundError:
                if not confirmed_empty_weighted(anchor):
                    raise
                counts['missing_raw_confirmed_empty'] += 1
                print(f'Skipping missing raw CSV confirmed empty by weighted CSV: {path}', flush=True)
                continue
            with raw_handle as handle:
                counts['csv_files'] += 1
                header = handle.readline()
                if not header:
                    counts['empty_csv_files'] += 1
                    continue
                fields = next(csv.reader([header]))
                if not {'file', 'total', 'real_motif_ratio', 'ddg'}.issubset(fields):
                    raise ValueError(f'Invalid raw score header: {path}')
                first = handle.readline()
                if not first:
                    counts['empty_csv_files'] += 1
                    continue
                for row in csv.DictReader(chain([first], handle), fieldnames=fields):
                    if not row.get('file'):
                        continue
                    counts['placement_rows'] += 1
                    try:
                        score = float(row['total'])
                        motif = float(row['real_motif_ratio'])
                        ddg = float(row['ddg'])
                        if not all(math.isfinite(value) for value in (score, motif, ddg)):
                            raise ValueError('Non-finite score')
                    except (KeyError, TypeError, ValueError):
                        counts['invalid_rows'] += 1
                        continue
                    if motif <= min_motif_ratio:
                        continue
                    counts['qualified_rows'] += 1
                    if base not in seen or score > seen[base][0]:
                        seen[base] = (score, ligand, motif, ddg)
    return seen, counts


def collect(tmp_root, batches_dir, output, max_ligands, min_motif_ratio,
            workers=6, report=None):
    if workers < 1 or max_ligands < 0:
        raise ValueError('workers must be positive; max_ligands must be nonnegative (0 means all)')
    started = time.monotonic()
    files = batch_files(batches_dir)
    if not files:
        raise ValueError(f'No batch manifests in {batches_dir}')
    ids = [int(Path(p).stem.split('_')[-1]) for p in files]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate batch manifests')
    for batch_id in ids:
        marker = Path(tmp_root) / f'batch_{batch_id}' / 'rosetta_round1.done'
        if not marker.is_file():
            raise ValueError(f'Incomplete round-1 batch: {marker}')
    print(f'Indexing {len(files)} batch manifests', flush=True)
    names, ordered_names = ligand_index(files)
    print(f'Collecting raw totals: {len(ids)} batches, {len(names)} ligands, '
          f'{workers} readers, motif ratio > {min_motif_ratio}', flush=True)
    seen, totals = {}, {}
    def scan(batch_id):
        return scan_batch(batch_id, tmp_root, names, ordered_names, min_motif_ratio)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        # Bound queued work as well as readers, and merge in batch order.
        pending = deque(pool.submit(scan, batch_id) for batch_id in ids[:workers])
        for finished in range(1, len(ids) + 1):
            batch_seen, counts = pending.popleft().result()
            next_index = finished + workers - 1
            if next_index < len(ids):
                pending.append(pool.submit(scan, ids[next_index]))
            for base, row in batch_seen.items():
                if base not in seen or row[0] > seen[base][0]:
                    seen[base] = row
            for key, count in counts.items():
                totals[key] = totals.get(key, 0) + count
            if finished == 1 or finished % 100 == 0 or finished == len(ids):
                print(f'Batches {finished}/{len(ids)}; unique qualifying ligands '
                      f'{len(seen)}; elapsed {(time.monotonic()-started)/60:.1f} min', flush=True)
    # Higher raw total remains better. Lexical ties are deterministic.
    ranked = heapq.nsmallest(max_ligands or len(seen), seen.items(), key=lambda item: (-item[1][0], item[0]))
    destination = Path(output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    staging = destination.with_name(destination.name + '.partial')
    with staging.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['ligand', 'score', 'ddg', 'real_motif_ratio'])
        for _, (score, ligand, motif, ddg) in ranked:
            writer.writerow([ligand, f'{score:.6f}', f'{ddg:.6f}', f'{motif:.6f}'])
    summary = dict(source='raw_scores.csv', ranking='total descending',
                   min_motif_ratio_exclusive=min_motif_ratio, batches=len(ids),
                   indexed_ligands=len(names), qualifying_ligands=len(seen),
                   selected_ligands=len(ranked), max_ligands=max_ligands,
                   elapsed_seconds=time.monotonic()-started, **totals)
    if report:
        report_path = Path(report)
        report_tmp = report_path.with_name(report_path.name + '.partial')
        report_tmp.write_text(json.dumps(summary, indent=2) + '\n')
        os.replace(report_tmp, report_path)
    os.replace(staging, destination)
    print(json.dumps(summary, sort_keys=True), flush=True)
    print(f'Wrote {destination}', flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--tmp-root', required=True)
    parser.add_argument('--batches-dir', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--report')
    parser.add_argument('--max-ligands', type=int, required=True)
    parser.add_argument('--min-motif-ratio', type=float, required=True)
    parser.add_argument('--workers', type=int, default=6)
    collect(**vars(parser.parse_args()))


if __name__ == '__main__':
    main()
