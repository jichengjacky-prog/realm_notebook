#!/usr/bin/env python3
"""Collect every round-1 score row, verify the collection, then prune intermediates.

All hit seed parameters remain at their original paths. No docking or rescoring
is performed. Streaming cleanup requires verified plain positive-row CSVs per batch;
no parameter/PDB backups or compressed archives are created.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from contextlib import contextmanager, ExitStack
import csv
import errno
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import threading
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'function' / 'discovery'))
import round2_parameter_cleanup as parameter_cleanup

KINDS = ('raw', 'weighted')
PREFIX = ['batch_id', 'ligand_id', 'anchor_residue']
VERSION = 1


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(data)
    return h.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        os.fchmod(handle.fileno(), 0o660)
        json.dump(value, handle, sort_keys=True)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
        staged = Path(handle.name)
    staged.replace(path)


def archive_root(run):
    return Path(run) / 'round1_positive_rows'


def read_text(path, **kwargs):
    """Accept older compressed collections during migration; write plain files."""
    path = Path(path)
    return gzip.open(path, 'rt', **kwargs) if path.suffix == '.gz' else path.open(**kwargs)


def batch_paths(run, batch_id):
    base = archive_root(run) / 'batches' / f'{batch_id // 1000:04d}'
    return base, base / f'batch_{batch_id}.json'


def read_compact_rows(round_dir, kind):
    """Return None before export, otherwise validated rows from the durable shard."""
    round_dir = Path(round_dir)
    batch = round_dir.parent
    if not re.fullmatch(r'batch_\d+', batch.name):
        return None
    run = batch.parent.parent
    batch_id = int(batch.name.removeprefix('batch_'))
    base, meta_path = batch_paths(run, batch_id)
    if not meta_path.is_file():
        if (batch / '.round1_compacted.json').exists():
            raise ValueError(f'Missing round-1 archive metadata: {meta_path}')
        return None
    meta = json.loads(meta_path.read_text())
    if meta.get('version') != VERSION or meta.get('batch_id') != batch_id:
        raise ValueError(f'Invalid round-1 archive identity: {meta_path}')
    done = batch / 'rosetta_round1.done'
    if not done.is_file() or done.stat().st_mtime_ns != meta['done_mtime_ns']:
        raise ValueError(f'Round 1 changed after archive creation: {batch}')
    item = meta['scores'][kind]
    path = base / item['file']
    if digest(path) != item['sha256']:
        raise ValueError(f'Round-1 archive checksum mismatch: {path}')
    with read_text(path, newline='') as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != item['rows']:
        raise ValueError(f'Round-1 archive row count mismatch: {path}')
    return rows


def manifests(run):
    files = sorted((Path(run) / 'batches').glob('*/batch_*.txt'),
                   key=lambda p: int(p.stem.removeprefix('batch_')))
    if not files:
        raise ValueError('No batch manifests found')
    ids = [int(p.stem.removeprefix('batch_')) for p in files]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate batch identifiers')
    return list(zip(ids, files))


def safe_name(name):
    if not re.fullmatch(r'[A-Za-z0-9_.+-]+', name) or name in ('.', '..'):
        raise ValueError(f'Unsafe ligand name: {name!r}')
    return name


def seed_hashes(directory):
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError(f'Missing or symlinked seed directory: {directory}')
    with os.scandir(directory) as entries:
        entries = list(entries)
    if any(not e.is_file(follow_symlinks=False) for e in entries):
        raise ValueError(f'Unexpected seed-directory content: {directory}')
    files = [Path(e.path) for e in entries]
    if not any(p.suffix == '.params' and p.stat().st_size for p in files):
        raise ValueError(f'No seed parameter file: {directory}')
    return {p.name: digest(p) for p in files}


def canonical_row(row, fields):
    return (json.dumps([row.get(k, '') for k in fields], ensure_ascii=True) + '\n').encode()


def write_scores(path, fields, rows):
    expected = hashlib.sha256()
    staged = path.with_suffix(path.suffix + '.partial')
    with staged.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            expected.update(canonical_row(row, fields))
    actual = hashlib.sha256()
    count = 0
    with staged.open(newline='') as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != fields:
            raise ValueError(f'Export header mismatch: {path}')
        for row in reader:
            count += 1
            actual.update(canonical_row(row, fields))
    if count != len(rows) or actual.digest() != expected.digest():
        raise ValueError(f'Export round-trip verification failed: {path}')
    with staged.open('rb') as handle:
        os.fsync(handle.fileno())
    staged.replace(path)
    return dict(file=path.name, rows=count, fields=fields, sha256=digest(path),
                rows_sha256=actual.hexdigest())


def migrate_plain_collection(run, batch_id, meta):
    """Reuse verified old results as plain CSVs, then remove compressed copies."""
    base, meta_path = batch_paths(run, batch_id)
    batch = Path(run) / 'tmp' / f'batch_{batch_id}'
    # Do not change a collection's identity during an interrupted older prune.
    if (batch / '.round1_prune_started.json').exists():
        return meta
    old_files = list(meta.get('superseded_compressed_files', []))
    changed = False
    for kind, item in list(meta['scores'].items()):
        if item['file'].endswith('.gz'):
            rows = read_compact_rows(batch / 'round1', kind)
            meta['scores'][kind] = write_scores(base / f'batch_{batch_id}.{kind}.csv', item['fields'], rows)
            old_files.append(dict(file=item['file'], sha256=item['sha256']))
            changed = True
    if meta['sources_file'].endswith('.gz'):
        old = base / meta['sources_file']
        if digest(old) != meta['sources_sha256']:
            raise ValueError(f'Source inventory checksum mismatch: {old}')
        with read_text(old) as handle:
            inventory = json.load(handle)
        path = base / f'batch_{batch_id}.sources.json'
        atomic_json(path, inventory)
        old_files.append(dict(file=meta['sources_file'], sha256=meta['sources_sha256']))
        meta.update(sources_file=path.name, sources_sha256=digest(path))
        changed = True
    if changed:
        meta['superseded_compressed_files'] = old_files
        atomic_json(meta_path, meta)
    # The new checked CSVs and metadata are durable before old copies go away.
    for item in old_files:
        path = base / item['file']
        if path.exists():
            if digest(path) != item['sha256']:
                raise ValueError(f'Superseded collection changed: {path}')
            path.unlink()
    return meta


def export_batch(run, batch_id, source, anchors):
    started = time.monotonic()
    run = Path(run)
    batch = run / 'tmp' / f'batch_{batch_id}'
    done = batch / 'rosetta_round1.done'
    if not done.is_file():
        raise ValueError(f'Round 1 is not complete: {batch}')
    base, meta_path = batch_paths(run, batch_id)
    base.mkdir(parents=True, exist_ok=True)
    if meta_path.exists():
        meta = json.loads(meta_path.read_text())
        if meta['manifest_sha256'] != digest(source) or meta['anchors'] != anchors:
            raise ValueError(f'Archive inputs changed: {batch}')
        for kind in KINDS:
            read_compact_rows(batch / 'round1', kind)
        return migrate_plain_collection(run, batch_id, meta)
    with source.open(newline='') as handle:
        names = [safe_name(row[0]) for row in csv.reader(handle) if row]
    root = batch / 'round1'
    if root.is_symlink():
        raise ValueError(f'Refusing symlinked round1 root: {root}')
    with os.scandir(root) as entries:
        entries = list(entries)
    name_set = set(names)
    if len(name_set) != len(names):
        raise ValueError(f'Duplicate ligand names in {source}')
    directories, legacy_markers, retained_job_files = [], [], {}
    for entry in entries:
        if entry.is_dir(follow_symlinks=False):
            directories.append(entry)
            continue
        base_name = re.sub(r'\.done(?:_pre_exit)?$', '', entry.name)
        if (base_name != entry.name and base_name in name_set
                and entry.is_file(follow_symlinks=False) and entry.stat().st_size == 0):
            legacy_markers.append(entry.name)
        elif (re.fullmatch(r'ros1_chunk_\d+(?:_\d+)?\.(?:py|out|err)', entry.name)
              and entry.is_file(follow_symlinks=False)):
            # Preserve legacy scheduler provenance; it is small relative to
            # per-anchor CSVs and is not needed by the score collection.
            s = entry.stat()
            retained_job_files[entry.name] = [s.st_size, s.st_mtime_ns]
        else:
            raise ValueError(f'Unexpected non-directory or symlink: {entry.path}')
    actual_names = {e.name for e in directories}
    if actual_names != set(names):
        raise ValueError(f'Unexpected/missing ligand directories: {batch}')
    rows = {kind: [] for kind in KINDS}
    fields = {kind: PREFIX.copy() for kind in KINDS}
    inventory, hits, seeds = [], set(), {}
    empty_files = missing_empty_raw = 0
    for ligand in names:
        directory = root / ligand
        with os.scandir(directory) as entries:
            present = {e.name for e in entries if e.name.isdecimal() and e.is_dir(follow_symlinks=False)}
        if present != set(anchors):
            raise ValueError(f'Incomplete anchor set: {directory}: {present}')
        for anchor in anchors:
            parsed = {}
            for kind in KINDS:
                path = directory / anchor / f'{kind}_scores.csv'
                try:
                    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
                except FileNotFoundError:
                    parsed[kind] = None
                    continue
                except OSError as exc:
                    if exc.errno == errno.ELOOP:
                        raise ValueError(f'Symlinked score file: {path}') from exc
                    raise
                with os.fdopen(fd, newline='') as handle:
                    before = os.fstat(handle.fileno())
                    reader = csv.DictReader(handle)
                    header = reader.fieldnames
                    data = list(reader)
                    after = os.fstat(handle.fileno())
                if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                    raise ValueError(f'Score file changed during export: {path}')
                if header is not None and (not {'file', 'total', 'ddg', 'real_motif_ratio'}.issubset(header)
                                           or len(header) != len(set(header)) or set(header) & set(PREFIX)):
                    raise ValueError(f'Invalid score header: {path}')
                valid = []
                for row in data:
                    if None in row or any(value is None for value in row.values()):
                        raise ValueError(f'Malformed score row: {path}')
                    if not any(row.values()):
                        continue
                    if not row.get('file'):
                        raise ValueError(f'Score row has no placement: {path}')
                    valid.append(row)
                parsed[kind] = (header, valid)
                inventory.append([str(path.relative_to(root)), after.st_size, after.st_mtime_ns])
                empty_files += int(not valid)
                for key in header or []:
                    if key not in fields[kind]:
                        fields[kind].append(key)
                for row in valid:
                    rows[kind].append(dict(batch_id=str(batch_id), ligand_id=ligand,
                                           anchor_residue=anchor, **row))
                    hits.add(ligand)
            if parsed['weighted'] is None:
                raise ValueError(f'Missing weighted scores: {directory / anchor}')
            if parsed['raw'] is None:
                header, data = parsed['weighted']
                if not header or data:
                    raise ValueError(f'Missing raw scores without valid empty weighted CSV: {directory / anchor}')
                missing_empty_raw += 1
    cleanup_plans = parameter_cleanup.read_round1_journal(batch)
    if not set(cleanup_plans).issubset(name_set):
        raise ValueError(f'Unknown ligands in DDG cleanup journal: {batch}')
    protected = set(hits)
    for ligand, plan in cleanup_plans.items():
        parameter_cleanup.validate_pruned_parameters(root / ligand, receipt=plan)
        if plan['retained']:
            protected.add(ligand)
    for ligand in sorted(protected):
        seeds[ligand] = seed_hashes(root / ligand / 'test_params')
    scores = {}
    for kind in KINDS:
        scores[kind] = write_scores(base / f'batch_{batch_id}.{kind}.csv', fields[kind], rows[kind])
    inv_path = base / f'batch_{batch_id}.sources.json'
    atomic_json(inv_path, inventory)
    meta = dict(version=VERSION, batch_id=batch_id, manifest_sha256=digest(source),
                done_mtime_ns=done.stat().st_mtime_ns, anchors=anchors, ligands=len(names),
                positive_ligands=sorted(hits), seed_hashes=seeds, scores=scores,
                ddg_cleanup=cleanup_plans,
                sources_file=inv_path.name, sources_sha256=digest(inv_path),
                source_csv_files=len(inventory), empty_csv_files=empty_files,
                missing_raw_confirmed_empty=missing_empty_raw, legacy_empty_markers=legacy_markers,
                retained_job_files=retained_job_files,
                elapsed_seconds=time.monotonic()-started)
    atomic_json(meta_path, meta)
    return meta


def selected_seed_guard(run):
    """Protect existing custom selections before deleting any batch."""
    import yaml
    config_path = Path(run) / 'config.yaml'
    cfg = yaml.safe_load(config_path.read_text()) if config_path.exists() else {}
    explicit = (cfg or {}).get('round2_input_list')
    path = Path(explicit) if explicit else Path(run) / 'top_ligands_round1.txt'
    if not explicit and not path.exists():
        return None, None, set()  # All positive seeds survive for later selection.
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or 'ligand' not in reader.fieldnames:
            raise ValueError(f'Invalid selected ligand list: {path}')
        names = {safe_name(row['ligand']) for row in reader}
    return path, digest(path), names


def bounded_batches(function, files, workers):
    """Keep only one batch per worker in flight; stop scheduling after errors."""
    source = iter(files)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(function, item) for item in list_next(source, workers)}
        try:
            while pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    future.result()
                pending.update(pool.submit(function, item) for item in list_next(source, len(done)))
        finally:
            for future in pending:
                future.cancel()


def list_next(source, count):
    from itertools import islice
    return list(islice(source, count))


def export_all(run, anchors, workers, cleanup_workers=0):
    run = Path(run)
    files = manifests(run)
    for batch_id, _ in files:
        if not (run / 'tmp' / f'batch_{batch_id}' / 'rosetta_round1.done').is_file():
            raise ValueError(f'All round-1 batches must finish before export: batch_{batch_id}')
    dest = archive_root(run)
    dest.mkdir(exist_ok=True)
    started = time.monotonic()
    with ExitStack() as stack:
        guard = stack.enter_context((dest / '.export.lock').open('a'))
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if cleanup_workers:
            prune_guard = stack.enter_context((dest / '.prune.lock').open('a'))
            fcntl.flock(prune_guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
            empty = dest / 'empty_source'
            empty.mkdir(exist_ok=True)
            if any(empty.iterdir()):
                raise ValueError('Cleanup source must be empty')
            selected_path, selected_hash, selected = selected_seed_guard(run)
            deletion_slots = threading.Semaphore(cleanup_workers)
        totals = dict(batches=0, ligands=0, positive_ligands=0, raw_rows=0, weighted_rows=0)
        cleaned = dict(completed_batches=0, deleted_entries=0)
        progress_guard = threading.Lock()

        def process(item):
            batch_id, source = item
            meta = export_batch(run, batch_id, source, anchors)
            with progress_guard:
                totals['batches'] += 1
                totals['ligands'] += meta['ligands']
                totals['positive_ligands'] += len(meta['positive_ligands'])
                for kind in KINDS:
                    totals[kind + '_rows'] += meta['scores'][kind]['rows']
                if totals['batches'] == 1 or totals['batches'] % 25 == 0:
                    progress = dict(totals, total_batches=len(files), elapsed_seconds=time.monotonic()-started)
                    atomic_json(dest / 'export_progress.json', progress)
                    print(json.dumps(progress), flush=True)
            if cleanup_workers:
                with deletion_slots:
                    if selected_path is not None and digest(selected_path) != selected_hash:
                        raise ValueError('Selected ligand list changed during streaming cleanup')
                    with source.open(newline='') as handle:
                        batch_names = {row[0] for row in csv.reader(handle) if row}
                    if (selected & batch_names) - set(meta['positive_ligands']):
                        raise ValueError(f'Selected ligands lack archived positive rows: batch_{batch_id}')
                    result = prune_batch(run, batch_id, source, digest(batch_paths(run, batch_id)[1]), empty)
                    with progress_guard:
                        cleaned['completed_batches'] += 1
                        cleaned['deleted_entries'] += result['deleted_entries'] or 0
                        if cleaned['completed_batches'] == 1 or cleaned['completed_batches'] % 10 == 0:
                            progress = dict(cleaned, collected_batches=totals['batches'], total_batches=len(files),
                                            mode='delete_as_collected', elapsed_seconds=time.monotonic()-started)
                            atomic_json(dest / 'cleanup_progress.json', progress)
                            print(json.dumps(progress), flush=True)

        bounded_batches(process, files, workers)
        atomic_json(dest / 'export_progress.json', dict(totals, total_batches=len(files),
                                                       elapsed_seconds=time.monotonic()-started))
        if cleanup_workers:
            atomic_json(dest / 'cleanup_progress.json', dict(cleaned, collected_batches=totals['batches'],
                        total_batches=len(files), mode='delete_as_collected', elapsed_seconds=time.monotonic()-started))
        # Read one batch's metadata at a time: round-1 DDG journals can be large.
        combined_fields = {kind: [] for kind in KINDS}
        for batch_id, _ in files:
            meta = json.loads(batch_paths(run, batch_id)[1].read_text())
            for kind in KINDS:
                combined_fields[kind] = list(dict.fromkeys(combined_fields[kind] + meta['scores'][kind]['fields']))
        combined = {}
        for kind in KINDS:
            fields = combined_fields[kind]
            path = dest / f'{kind}_scores.csv'
            staged = path.with_suffix('.partial')
            count = 0
            expected_rows = hashlib.sha256()
            with staged.open('w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=fields)
                writer.writeheader()
                for batch_id, _ in files:
                    for row in read_compact_rows(run / 'tmp' / f'batch_{batch_id}' / 'round1', kind):
                        writer.writerow(row)
                        expected_rows.update(canonical_row(row, fields))
                        count += 1
            actual_rows = hashlib.sha256()
            verified = 0
            with staged.open(newline='') as handle:
                for row in csv.DictReader(handle):
                    actual_rows.update(canonical_row(row, fields))
                    verified += 1
            if verified != count or count != totals[kind + '_rows'] or actual_rows.digest() != expected_rows.digest():
                raise ValueError('Combined CSV row count mismatch')
            with staged.open('rb') as handle:
                os.fsync(handle.fileno())
            staged.replace(path)
            combined[kind] = dict(file=path.name, rows=count, sha256=digest(path))
        result = dict(version=VERSION, complete=True, positive_definition='Every nonempty raw or weighted placement row; no ranking, motif, DDG or top-N cutoff',
                      totals=totals, combined=combined, batches={str(b):digest(batch_paths(run,b)[1]) for b,_ in files})
        atomic_json(dest / 'manifest.json', result)
        print('Verified complete round-1 positive-row collection: ' + json.dumps(totals), flush=True)
        return result


@contextmanager
def writer_slot(run, slots=6):
    directory = Path(run) / 'tmp' / '.conformer_publication'
    directory.mkdir(exist_ok=True)
    handle = None
    try:
        while handle is None:
            for i in range(slots):
                candidate = (directory / f'writer_{i}.lock').open('a')
                try:
                    fcntl.flock(candidate, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    candidate.close()
                    continue
                handle = candidate
                break
            if handle is None:
                time.sleep(.5)
        yield
    finally:
        if handle is not None:
            handle.close()


def prune_batch(run, batch_id, source, expected_digest, empty):
    run = Path(run)
    batch = run / 'tmp' / f'batch_{batch_id}'
    root = batch / 'round1'
    base, meta_path = batch_paths(run, batch_id)
    if digest(meta_path) != expected_digest:
        raise ValueError(f'Collection metadata changed: {batch}')
    meta = json.loads(meta_path.read_text())
    receipt = batch / '.round1_compacted.json'
    if receipt.exists():
        result = json.loads(receipt.read_text())
        if result['export_sha256'] != expected_digest:
            raise ValueError(f'Cleanup receipt does not match export: {batch}')
        return result
    with (batch / '.generate_conformers.lock').open('a') as generation_guard:
        fcntl.flock(generation_guard, fcntl.LOCK_EX)
        with (batch / '.conformer_jobs_round1.lock').open('a') as round1_guard:
            fcntl.flock(round1_guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
            if root.is_symlink() or root.resolve() != run.resolve() / 'tmp' / f'batch_{batch_id}' / 'round1':
                raise ValueError(f'Invalid cleanup root: {root}')
            if digest(source) != meta['manifest_sha256']:
                raise ValueError(f'Batch manifest changed: {source}')
            if (batch / 'rosetta_round1.done').stat().st_mtime_ns != meta['done_mtime_ns']:
                raise ValueError(f'Round 1 was rerun after export: {batch}')
            if not (batch / 'scores_round1.csv').is_file():
                raise ValueError(f'Round-1 batch scoring has not completed: {batch}')
            for kind in KINDS:
                read_compact_rows(root, kind)
            inv = base / meta['sources_file']
            if digest(inv) != meta['sources_sha256']:
                raise ValueError(f'Source inventory checksum mismatch: {inv}')
            with read_text(inv) as handle:
                started_path = batch / '.round1_prune_started.json'
                if started_path.exists() and json.loads(started_path.read_text())['export_sha256'] != expected_digest:
                    raise ValueError(f'Cleanup journal does not match collection: {batch}')
                for relative, size, mtime in json.load(handle):
                    path = root / relative
                    # Missing files are permitted only when resuming a journaled prune.
                    if not path.exists() and started_path.exists():
                        continue
                    s = path.stat()
                    if s.st_size != size or s.st_mtime_ns != mtime:
                        raise ValueError(f'Source changed after verified collection: {path}')
            for ligand, hashes in meta['seed_hashes'].items():
                if seed_hashes(root / ligand / 'test_params') != hashes:
                    raise ValueError(f'Hit seed parameters changed: {ligand}')
            # Protect only the seed tree. Protecting the ligand parent itself
            # would make rsync skip its anchor children as well.
            # Anchor CSVs and no-hit parameter trees are disposable after export.
            rules = base / f'batch_{batch_id}.protect'
            rules.write_text(''.join(f'P /{safe_name(n)}/test_params/***\n' for n in meta['seed_hashes'])
                             + ''.join(f'P /{safe_name(n)}\n' for n in meta.get('retained_job_files', {})))
            atomic_json(batch / '.round1_prune_started.json', dict(export_sha256=expected_digest))
            with writer_slot(run):
                command = ['rsync', '-r', '--delete', '--one-file-system', '--stats',
                           '--filter', f'merge {rules}', '--', str(empty) + '/', str(root) + '/']
                result = subprocess.run(command, text=True, capture_output=True)
            if result.returncode:
                raise RuntimeError(f'Cleanup failed for {batch}: {result.stdout} {result.stderr}')
            if {p.name for p in root.iterdir()} != set(meta['seed_hashes']) | set(meta.get('retained_job_files', {})):
                raise ValueError(f'Unexpected remaining round1 directories: {batch}')
            for name, expected in meta.get('retained_job_files', {}).items():
                s = (root / name).stat()
                if [s.st_size, s.st_mtime_ns] != expected:
                    raise ValueError(f'Legacy job file changed: {root / name}')
            for ligand, hashes in meta['seed_hashes'].items():
                if {p.name for p in (root / ligand).iterdir()} != {'test_params'}:
                    raise ValueError(f'Intermediates remain for {ligand}')
                if seed_hashes(root / ligand / 'test_params') != hashes:
                    raise ValueError(f'Protected hit seed changed during cleanup: {ligand}')
            deleted = re.search(r'Number of deleted files:\s*([\d,]+)', result.stdout)
            value = dict(batch_id=batch_id, export_sha256=expected_digest,
                         protected_hit_ligands=len(meta['positive_ligands']),
                         protected_parameter_ligands=len(meta['seed_hashes']),
                         deleted_entries=int(deleted[1].replace(',', '')) if deleted else None)
            atomic_json(receipt, value)
            return value


def prune_all(run, workers):
    run = Path(run)
    dest = archive_root(run)
    export = json.loads((dest / 'manifest.json').read_text())
    files = manifests(run)
    if not export.get('complete') or set(export['batches']) != {str(b) for b,_ in files}:
        raise ValueError('A verified collection of every batch is required before cleanup')
    if not (run / 'top_ligands_round1.txt').is_file():
        raise ValueError('Round-1 hit selection must finish before cleanup')
    old_report = run / 'filter_top_round1.summary.json'
    if old_report.exists():
        old = json.loads(old_report.read_text())
        if old.get('batches') == len(files) and old.get('source') == 'raw_scores.csv':
            if old['placement_rows'] != export['totals']['raw_rows']:
                raise ValueError('Collected raw row count differs from the completed round1 filter audit')
    for item in export['combined'].values():
        if digest(dest / item['file']) != item['sha256']:
            raise ValueError('Combined positive-row CSV checksum mismatch')
    # Protect all currently selected seeds, including explicit custom round2 inputs.
    import yaml
    cfg = yaml.safe_load((run / 'config.yaml').read_text()) if (run / 'config.yaml').exists() else {}
    selected_file = Path(cfg.get('round2_input_list') or run / 'top_ligands_round1.txt')
    with selected_file.open(newline='') as handle:
        selected = {row['ligand'] for row in csv.DictReader(handle)}
    hits = set()
    for b,_ in files:
        hits.update(json.loads(batch_paths(run,b)[1].read_text())['positive_ligands'])
    if not selected.issubset(hits):
        raise ValueError(f'{len(selected-hits)} selected ligands lack archived positive rows; refusing cleanup')
    empty = dest / 'empty_source'
    empty.mkdir(exist_ok=True)
    if any(empty.iterdir()):
        raise ValueError('Cleanup source must be empty')
    with (dest / '.prune.lock').open('a') as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        count = entries = 0
        started = time.monotonic()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for result in pool.map(lambda item: prune_batch(run, *item, export['batches'][str(item[0])], empty), files):
                count += 1
                entries += result['deleted_entries'] or 0
                if count == 1 or count % 10 == 0:
                    progress = dict(completed_batches=count, total_batches=len(files), deleted_entries=entries,
                                    elapsed_seconds=time.monotonic()-started)
                    atomic_json(dest / 'cleanup_progress.json', progress)
                    print(json.dumps(progress), flush=True)
        result = dict(complete=True, batches=count, deleted_entries=entries,
                      preserved_hit_ligands=export['totals']['positive_ligands'],
                      positive_rows=export['totals'], export_sha256=digest(dest / 'manifest.json'))
        atomic_json(run / '.round1_compacted.done', result)
        print('Round-1 cleanup complete: ' + json.dumps(result), flush=True)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['export', 'prune', 'all'])
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--anchors', default='')
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--cleanup-workers', type=int, default=2)
    parser.add_argument('--prune-as-collected', action='store_true',
                        help='Delete each batch after its positive CSVs are verified, while later batches are collected')
    args = parser.parse_args()
    if not 1 <= args.workers <= 6 or not 1 <= args.cleanup_workers <= 6:
        parser.error('Reader and writer concurrency must be between 1 and 6')
    os.umask(0o002)
    if args.mode in ('export', 'all'):
        anchors = [a.strip() for a in args.anchors.split(',') if a.strip()]
        if not anchors or any(not a.isdecimal() for a in anchors):
            parser.error('--anchors must list the complete round1 anchor set')
        export_all(args.run, anchors, args.workers, args.cleanup_workers if args.prune_as_collected else 0)
    if args.mode in ('prune', 'all'):
        prune_all(args.run, args.cleanup_workers)


if __name__ == '__main__':
    main()
