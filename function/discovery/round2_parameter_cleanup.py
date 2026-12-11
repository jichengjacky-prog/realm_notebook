"""Prune completed docking conformers using native DDG evidence in either round.

Read existing placement comments only; never rescore. Preserve conformers with
any DDG-passing pose before motif/contact filtering, plus saved-pose parameters.
"""
from contextlib import contextmanager
from collections import OrderedDict
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
import time

EVIDENCE = 'ddg_conformers.json'
RECEIPT = '.conformer_ddg_cleanup.json'
ROUND1_JOURNAL = 'round1_parameter_cleanup.jsonl'
_ROUND1_READ_CACHE = OrderedDict()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_write(path, text):
    path = Path(path)
    mode = path.stat().st_mode & 0o777 if path.exists() else 0o660
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        os.fchmod(handle.fileno(), mode)
        handle.write(text)
        handle.flush()
        os.fsync(handle.fileno())
        temporary = Path(handle.name)
    temporary.replace(path)


def save(path, data):
    atomic_write(path, json.dumps(data, sort_keys=True) + '\n')


def valid_name(name):
    if not re.fullmatch(r'[A-Za-z0-9_.+-]+\.params', name) or name.startswith('.'):
        raise ValueError(f'Invalid parameter filename: {name!r}')
    return name


def pose_parameter(name, ligand, names):
    match = re.search(r'(?:^|_)' + re.escape(ligand) + r'(?:_part[0-9a-f]{12})?_(\d+)_\d+\.pdb$', Path(name).name)
    candidate = f'{ligand}_{match[1]}.params' if match else ''
    if candidate not in names:
        raise ValueError(f'Cannot identify tested conformer for pose {name!r}')
    return candidate


def capture_ddg(work, ligand, names, cutoff):
    """Read every native placement, including poses excluded from score CSVs."""
    cutoff = float(cutoff)
    if not math.isfinite(cutoff) or not names or len(names) != len(set(names)):
        raise ValueError('Expected finite cutoff and unique tested conformers')
    best = {valid_name(name): None for name in names}
    seen = set()
    with tarfile.open(Path(work) / 'placements.tar.gz', 'r|gz') as archive:
        for member in archive:
            if not member.isfile() or not member.name.endswith('.pdb'):
                continue
            name = Path(member.name).name
            if name == 'skeleton.pdb':
                continue  # Receptor-only dehydration reference, not a placement.
            if name in seen:
                raise ValueError(f'Duplicate native placement: {name}')
            seen.add(name)
            with archive.extractfile(member) as handle:
                data = handle.read()
            values = re.findall(rb'^Scoring: Post-HighResDock system ddG:\s*([^\s]+)', data, re.M)
            labels = re.findall(rb'^Placement: Ligand name:\s*([^\s]+)', data, re.M)
            if len(values) != 1 or len(labels) != 1:
                raise ValueError(f'Missing or ambiguous native DDG/conformer metadata: {name}')
            ddg = float(values[0])
            if not math.isfinite(ddg):
                raise ValueError(f'Non-finite native DDG: {name}')
            parameter = labels[0].decode('ascii') + '.params'
            if parameter != pose_parameter(name, ligand, best):
                raise ValueError(f'Placement name and parameter metadata disagree: {name}')
            if best[parameter] is None or ddg < best[parameter]:
                best[parameter] = ddg
    return dict(version=1, ligand=ligand, max_ddg=cutoff, best_ddg=best,
                native_placements=len(seen), complete=True,
                source='native placement DDG comments before motif and contact filters')


def merge_evidence(results):
    evidence = [r.get('ddg_evidence') for r in results]
    if not evidence or any(e is None for e in evidence):
        return None  # Legacy results have no proof: preserve their parameters.
    first = evidence[0]
    merged = dict(first, best_ddg={}, native_placements=0)
    for item in evidence:
        if (not item.get('complete') or item['ligand'] != first['ligand']
                or item['max_ddg'] != first['max_ddg']):
            raise ValueError('Inconsistent conformer DDG evidence')
        if set(merged['best_ddg']) & set(item['best_ddg']):
            raise ValueError('Duplicate tested conformers across docking shards')
        merged['best_ddg'].update(item['best_ddg'])
        merged['native_placements'] += item['native_placements']
    return merged


def index_names(text):
    names = [row for line in text.splitlines()
             if (row := line.strip()).endswith('.params') and not row.startswith('#')]
    if len(names) != len(set(names)):
        raise ValueError('Duplicate parameter-index entries')
    return [valid_name(n) for n in names]


def verify_sources(ligand, plan):
    for relative, expected in plan['source_sha256'].items():
        if digest(ligand / relative) != expected:
            raise ValueError(f'Docking result changed after cleanup planning: {ligand / relative}')


def validate_pruned_parameters(ligand, requested=None, receipt=None):
    """Recognize finalized empty/trimmed ensembles without regenerating them."""
    ligand = Path(ligand)
    path = ligand / RECEIPT
    if receipt is None:
        if not path.is_file():
            return False
        receipt = json.loads(path.read_text())
    if receipt.get('status') != 'complete':
        raise ValueError(f'DDG cleanup is incomplete; resume the docking controller: {ligand}')
    if requested is not None and receipt['requested'] != requested:
        raise ValueError(f'Conformer request changed after DDG cleanup: {ligand}')
    if receipt.get('round', 2) == 2:
        marker = json.loads((ligand / '.conformers_ok').read_text())
        if (not marker.get('ddg_pruned') or marker['parameter_files'] != len(receipt['retained'])
                or marker['requested'] != receipt['requested']):
            raise ValueError(f'Pruned generation marker does not match receipt: {ligand}')
    params = ligand / 'test_params'
    if digest(params / 'residue_types.txt') != receipt['retained_index_sha256']:
        raise ValueError(f'Pruned parameter index changed: {params}')
    for name, expected in receipt['retained_sha256'].items():
        if digest(params / name) != expected:
            raise ValueError(f'Retained parameter changed: {params / name}')
    if any((params / n).exists() for n in receipt['removed']):
        raise ValueError(f'Removed conformer parameters reappeared: {params}')
    verify_sources(ligand, receipt)
    return True


def shared_lock(path):
    """Keep owned coordination files group-writable; flock permits read handles."""
    try:
        handle = Path(path).open('a')
    except PermissionError:
        handle = Path(path).open('rb')
    stat = os.fstat(handle.fileno())
    if stat.st_uid == os.geteuid() and stat.st_mode & 0o060 != 0o060:
        os.fchmod(handle.fileno(), (stat.st_mode & 0o777) | 0o060)
    return handle


@contextmanager
def publication_slot(directory):
    directory = Path(directory)
    directory.mkdir(exist_ok=True)
    stat = directory.stat()
    if stat.st_uid == os.geteuid() and stat.st_mode & 0o070 != 0o070:
        directory.chmod((stat.st_mode & 0o7777) | 0o070)
    acquired = None
    try:
        while acquired is None:
            accessible = False
            for offset in range(6):
                try:
                    handle = shared_lock(directory / f'writer_{(os.getpid()+offset)%6}.lock')
                except FileNotFoundError:
                    # An older owner-created directory may be read-only to the
                    # group until its next worker repairs its own permissions.
                    continue
                accessible = True
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    handle.close()
                    continue
                acquired = handle
                break
            if acquired is None:
                if not accessible:
                    raise PermissionError(f'No accessible publication locks in {directory}')
                time.sleep(.25)
        yield
    finally:
        if acquired is not None:
            acquired.close()


def prune_ligand(ligand, anchors, cutoff, slots, round_num=2):
    # Limit validation reads as well as deletion, across all slice controllers.
    with publication_slot(slots):
        return _prune_ligand(ligand, anchors, cutoff, round_num)


def _prune_ligand(ligand, anchors, cutoff, round_num, plan=None, record=None, evidence=None):
    ligand = Path(ligand)
    cutoff = float(cutoff)
    if not math.isfinite(cutoff):
        raise ValueError('DDG cutoff must be finite')
    if round_num not in (1, 2):
        raise ValueError('Expected docking round 1 or 2')
    params = ligand / 'test_params'
    if params.is_symlink() or ligand.is_symlink() or not params.is_dir():
        raise ValueError(f'Invalid parameter directory: {params}')
    receipt_path = ligand / RECEIPT
    if record is None:
        record = lambda value: save(receipt_path, value)
        if receipt_path.exists():
            plan = json.loads(receipt_path.read_text())
    if plan is not None:
        plan = dict(plan)
        if plan.get('round', 2) != round_num:
            raise ValueError(f'Cleanup round mismatch: {ligand}')
        if plan['max_ddg'] != cutoff:
            raise ValueError(f'DDG cutoff changed; rebuild the original ensemble before redocking: {ligand}')
        if plan['status'] == 'complete':
            validate_pruned_parameters(ligand, receipt=plan)
            return plan
        if plan['status'] != 'planned':
            raise ValueError(f'Invalid cleanup receipt: {receipt_path}')
    else:
        old_index = (params / 'residue_types.txt').read_text()
        original = index_names(old_index)
        if not original:
            raise ValueError(f'Empty unverified ensemble: {ligand}')
        # Extra published anchors also need evidence before discarding anything.
        anchors = sorted(set(anchors) | {p.name for p in ligand.iterdir()
                                        if p.is_dir() and p.name.isdecimal()})
        if not anchors or any((a not in evidence if evidence is not None
                               else not (ligand / a / EVIDENCE).is_file()) for a in anchors):
            return dict(status='kept_unverified', ligand=ligand.name, reason='missing native DDG evidence')
        keep, sources, best = set(), {}, {n: None for n in original}
        for anchor in anchors:
            directory = ligand / anchor
            proof = evidence[anchor] if evidence is not None else json.loads((directory / EVIDENCE).read_text())
            if (not proof.get('complete') or proof.get('version') != 1
                    or proof['ligand'] != ligand.name or proof['max_ddg'] != cutoff
                    or set(proof['best_ddg']) != set(original)):
                raise ValueError(f'Incomplete or mismatched DDG coverage: {directory}')
            if evidence is None:
                sources[f'{anchor}/{EVIDENCE}'] = digest(directory / EVIDENCE)
            for name in ('raw_scores.csv', 'weighted_scores.csv'):
                actual = digest(directory / name)
                if actual != proof['score_sha256'][name]:
                    raise ValueError(f'Score/evidence publication mismatch: {directory / name}')
                sources[f'{anchor}/{name}'] = actual
                if round_num == 1:
                    # Every collected positive row must keep its seed, even
                    # if a future score definition differs from native DDG.
                    with (directory / name).open(newline='') as handle:
                        for row in csv.DictReader(handle):
                            keep.add(pose_parameter(row['file'], ligand.name, original))
            for name, value in proof['best_ddg'].items():
                if value is not None:
                    if not math.isfinite(value):
                        raise ValueError(f'Invalid DDG evidence for {name}')
                    best[name] = value if best[name] is None else min(best[name], value)
                    if value <= cutoff:
                        keep.add(name)
            for pose in directory.glob('*.pdb'):
                keep.add(pose_parameter(pose.name, ligand.name, original))
                sources[f'{anchor}/{pose.name}'] = digest(pose)
        removed = [n for n in original if n not in keep]
        retained = [n for n in original if n in keep]
        if any((params / n).is_symlink() or not (params / n).is_file() for n in original):
            raise ValueError(f'Missing or symlinked tested parameter: {params}')
        marker = ligand / '.conformers_ok'
        generation = (json.loads(marker.read_text()) if round_num == 2
                      else dict(requested=len(original), parameter_files=len(original)))
        if generation['parameter_files'] != len(original):
            raise ValueError(f'Conformer-generation count mismatch: {ligand}')
        removed_set = set(removed)
        new_index = ''.join(line for line in old_index.splitlines(keepends=True) if line.strip() not in removed_set)
        plan = dict(version=1, status='planned', round=round_num, ligand=ligand.name, max_ddg=cutoff,
                    requested=generation['requested'], original=original, retained=retained, removed=removed,
                    best_ddg=best, source_sha256=sources,
                    original_marker_sha256=digest(marker) if round_num == 2 else None,
                    original_index_sha256=digest(params / 'residue_types.txt'),
                    retained_index=new_index,
                    retained_index_sha256=hashlib.sha256(new_index.encode()).hexdigest(),
                    retained_sha256={n:digest(params / n) for n in retained},
                    no_emitted_pose=sum(v is None for v in best.values()),
                    removal_rule='No native pose with DDG <= cutoff after successful complete docking; saved-pose parameters protected')
        record(plan)
    verify_sources(ligand, plan)
    for name, expected in plan['retained_sha256'].items():
        if digest(params / name) != expected:
            raise ValueError(f'Protected parameter changed: {params / name}')
    current_index = digest(params / 'residue_types.txt')
    if current_index not in (plan['original_index_sha256'], plan['retained_index_sha256']):
        raise ValueError(f'Parameter index changed during cleanup: {params}')
    atomic_write(params / 'residue_types.txt', plan['retained_index'])
    # Risk only the explicitly evaluated failures. Everything else, including
    # unlisted seed files and control files, is protected from deletion.
    with tempfile.TemporaryDirectory(prefix=f'round{round_num}-prune-', dir='/tmp') as scratch:
        empty = Path(scratch) / 'empty'
        empty.mkdir()
        rules = Path(scratch) / 'rules'
        rules.write_text(''.join(f'R /{valid_name(n)}\n' for n in plan['removed']) + 'P *\n')
        command = ['rsync', '-r', '--delete', '--one-file-system', '--filter', f'merge {rules}',
                   '--', str(empty) + '/', str(params) + '/']
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(f'Parameter cleanup failed: {params}: {result.stderr}')
    if any((params / n).exists() for n in plan['removed']):
        raise ValueError(f'Failed conformer parameters remain: {params}')
    for name, expected in plan['retained_sha256'].items():
        if digest(params / name) != expected:
            raise ValueError(f'Protected parameter changed during cleanup: {params / name}')
    if round_num == 2:
        save(ligand / '.conformers_ok', dict(requested=plan['requested'], parameter_files=len(plan['retained']),
                                           ddg_pruned=True, max_ddg=cutoff, original_parameter_files=len(plan['original'])))
    plan['status'] = 'complete'
    record(plan)
    return plan


def read_round1_journal(batch, with_offset=False):
    """Read appended records only; bound cached batches to limit controller RAM."""
    path = Path(batch) / ROUND1_JOURNAL
    if not path.exists():
        return ({}, 0) if with_offset else {}
    key = str(path.absolute())
    with path.open('rb') as handle:
        stat = os.fstat(handle.fileno())
        identity = (stat.st_dev, stat.st_ino)
        previous = _ROUND1_READ_CACHE.pop(key, None)
        if previous is not None and previous[0] == identity and previous[1] <= stat.st_size:
            _, end, records = previous
        else:
            end, records = 0, {}
        handle.seek(end)
        for line in handle:
            if not line.endswith(b'\n'):
                break  # Interrupted append; the last fsynced plan still applies.
            plan = json.loads(line)
            if plan.get('round') != 1 or plan.get('status') not in ('planned', 'complete'):
                raise ValueError(f'Invalid round-1 cleanup journal: {path}')
            records[plan['ligand']] = plan
            end += len(line)
    _ROUND1_READ_CACHE[key] = (identity, end, records)
    while len(_ROUND1_READ_CACHE) > 8:
        _ROUND1_READ_CACHE.popitem(last=False)
    return (dict(records), end) if with_offset else dict(records)


def prune_round1_ligand(ligand, anchors, cutoff, slots, evidence=None):
    ligand = Path(ligand)
    batch = ligand.parent.parent
    anchors = [a.strip() for a in anchors if a.strip()]
    evidence = {a: p for a, p in (evidence or {}).items() if p is not None}
    with shared_lock(batch / '.generate_conformers.lock') as guard:
        fcntl.flock(guard, fcntl.LOCK_EX)
        with publication_slot(slots):
            plans, end = read_round1_journal(batch, with_offset=True)
            path = batch / ROUND1_JOURNAL
            new = not path.exists()
            with path.open('a+b') as journal:
                if new:
                    os.fchmod(journal.fileno(), 0o660)
                if os.fstat(journal.fileno()).st_size != end:
                    journal.truncate(end)

                def record(value):
                    journal.write((json.dumps(value, sort_keys=True) + '\n').encode())
                    journal.flush()
                    os.fsync(journal.fileno())

                return _prune_ligand(ligand, anchors, cutoff, 1,
                                    plan=plans.get(ligand.name), record=record, evidence=evidence)


def prune_batch(args, root, mapped):
    root = Path(root)
    if getattr(args, 'selected_ligands', ''):
        with Path(args.selected_ligands).open(newline='') as handle:
            names = [r[0] for r in csv.reader(handle) if r]
    else:
        names = [p.parent.name for p in root.glob('*/test_params')]
    totals = dict(ligands=0, removed=0, retained=0, kept_unverified=0)
    with (root.parent / '.generate_conformers.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for name in names:
            if Path(name).name != name or name in ('.', '..'):
                raise ValueError(f'Invalid selected ligand {name!r}')
            anchors = [mapped[name]] if name in mapped else [a.strip() for a in args.anchors.split(',') if a.strip()]
            result = prune_ligand(root / name, anchors, args.ddg, root.parent.parent / '.conformer_publication', args.round)
            if result['status'] == 'kept_unverified':
                totals['kept_unverified'] += 1
                continue
            totals['ligands'] += 1
            totals['removed'] += len(result['removed'])
            totals['retained'] += len(result['retained'])
    save(root.parent / f'round{args.round}_parameter_cleanup.json', totals)
    print(f'Completed round-{args.round} DDG parameter cleanup: ' + json.dumps(totals), flush=True)
    return totals
