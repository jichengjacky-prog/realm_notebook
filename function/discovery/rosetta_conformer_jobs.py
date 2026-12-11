"""Run conformer-sized LSF array elements and keep per-ligand Rosetta results."""

import argparse
import base64
import csv
import fcntl
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

from utils import cache_file_on_node, release_node_cached_files, run_rosetta_discovery_search
import round2_parameter_cleanup as parameter_cleanup


SCORES = ("weighted_scores.csv", "raw_scores.csv")
WAIT_SECONDS = 160 * 60 * 60


def parameter_names(directory):
    listing = directory / "residue_types.txt"
    names = [
        row for line in listing.read_text().splitlines()
        if (row := line.strip()).endswith(".params") and not row.startswith("#")
    ]
    if not names or len(names) != len(set(names)):
        raise ValueError(f"Expected unique conformer entries in {listing}")
    for name in names:
        if Path(name).name != name or not (directory / name).is_file():
            raise ValueError(f"Invalid conformer entry {name!r} in {listing}")
    return names


def pack_jobs(tasks, limit):
    jobs = []
    sizes = []
    for task in sorted(tasks, key=lambda task: len(task["names"]), reverse=True):
        count = len(task["names"])
        for index, size in enumerate(sizes):
            if size + count <= limit:
                jobs[index].append(task)
                sizes[index] += count
                break
        else:
            jobs.append([task])
            sizes.append(count)
    return jobs


def best_anchors(batch, batches):
    scores = batch / "scores_round1.csv"
    if not scores.is_file():
        return {}
    batch_id = int(batch.name.removeprefix("batch_"))
    origin = batches / f"{batch_id // 1000:04d}" / f"batch_{batch_id}.txt"
    ligands = []
    if origin.is_file():
        ligands = sorted((line.strip().split(",", 1)[0] for line in origin.read_text().splitlines()
                          if line.strip()), key=len, reverse=True)
    mapped = {}
    with scores.open(newline="") as handle:
        for row in csv.DictReader(handle):
            placement = (row.get("ligand") or "").strip()
            match = re.match(r"res(\d+)_", placement)
            if match:
                ligand = next((name for name in ligands if name in placement), placement)
                mapped[ligand] = match[1]
    return mapped


def plan_tasks(args, root, state):
    anchors = [anchor.strip() for anchor in args.anchors.split(",") if anchor.strip()]
    mapped = best_anchors(root.parent, args.batches) if args.round == 2 else {}
    signature = [args.target, args.motifs, args.sif, args.extra, args.priority, args.atr, args.rep, args.ddg]
    if getattr(args, 'contact_filter', ''):
        signature.append(Path(args.contact_filter).read_text())
    tasks, groups = [], []
    round1_plans = parameter_cleanup.read_round1_journal(root.parent) if args.round == 1 else {}
    selected_file = getattr(args, 'selected_ligands', '')
    if selected_file:
        if args.round != 2:
            raise ValueError('Selected ligand manifests are only supported for round 2')
        with Path(selected_file).open(newline='') as handle:
            rows = [row for row in csv.reader(handle) if row]
        selected = [row[0] for row in rows]
        if any(len(row) != 4 or Path(row[0]).name != row[0] or row[0] in ('.', '..') for row in rows):
            raise ValueError(f'Invalid selected ligand manifest: {selected_file}')
        if len(selected) != len(set(selected)):
            raise ValueError(f'Duplicate selected ligands: {selected_file}')
        parameter_dirs = [root/name/'test_params' for name in sorted(selected)]
        for params in parameter_dirs:
            if not params.is_dir() or not (params.parent/'.conformers_ok').is_file():
                raise ValueError(f'Selected ligand lacks completed conformers: {params.parent}')
    else:
        parameter_dirs = sorted(root.glob("*/test_params"))
    for params in parameter_dirs:
        ligand = params.parent.name
        residues = [mapped[ligand]] if ligand in mapped else anchors
        pending = [residue for residue in residues if not (params.parent / residue / "raw_scores.csv").is_file()]
        cleanup_receipt = params.parent / parameter_cleanup.RECEIPT
        if cleanup_receipt.exists():
            receipt = json.loads(cleanup_receipt.read_text())
            if receipt['max_ddg'] != float(args.ddg) or pending:
                raise ValueError(f'Rebuild the original ensemble before redocking pruned conformers: {params.parent}')
        if ligand in round1_plans:
            receipt = round1_plans[ligand]
            if receipt['max_ddg'] != float(args.ddg) or pending:
                raise ValueError(f'Rebuild the original ensemble before redocking pruned conformers: {params.parent}')
            parameter_cleanup.prune_round1_ligand(params.parent, residues, args.ddg,
                                                 root.parent.parent / '.conformer_publication')
        if not pending:
            continue
        names = parameter_names(params)
        group = []
        for start in range(0, len(names), args.conformers_per_job):
            selected = names[start:start + args.conformers_per_job]
            part = None
            if len(names) > args.conformers_per_job:
                key = hashlib.sha256(json.dumps([signature, ligand, residues, selected]).encode()).hexdigest()
                part = str(state / f"{key}.json.gz")
            task = {"ligand": ligand, "anchors": pending, "names": selected, "part": part}
            group.append(task)
            completed = read_part(part) if part and Path(part).is_file() else {}
            if any(anchor not in completed for anchor in pending):
                tasks.append(task)
        groups.append(group)
    return pack_jobs(tasks, args.conformers_per_job), groups


def stage_parameters(source, destination, names):
    destination.mkdir()
    for name in (*names, "patches.txt", "exclude_pdb_component_list.txt"):
        shutil.copyfile(source / name, destination / name)
    rows = (source / "residue_types.txt").read_text().splitlines()
    selected = set(names)
    (destination / "residue_types.txt").write_text("\n".join(
        row for row in rows if not row.strip().endswith(".params") or row.strip().startswith("#")
        or row.strip() in selected
    ) + "\n")


def read_part(path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def write_part(path, result):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        staged = Path(handle.name)
    try:
        with gzip.open(staged, "wt") as handle:
            json.dump(result, handle)
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def placement_name(value, shard):
    path = Path(value)
    if not shard:
        return path.name
    # Keep Rosetta's trailing conformer and pose numbers for regeneration.
    end = re.search(r"_\d+_\d+$", path.stem)
    split = end.start() if end else len(path.stem)
    return f"{path.stem[:split]}_part{shard}{path.stem[split:]}{path.suffix}"


def collect_scores(work, keep_pose, shard, contact_filter=None, params_dir=None, ddg_cleanup=None):
    result = {}
    if keep_pose:
        result['round2'] = True
    for name in SCORES:
        with (work / name).open(newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames or not {"file", "total"}.issubset(reader.fieldnames):
                raise ValueError(f"Invalid Rosetta score file {work / name}")
            result[name] = [reader.fieldnames, list(reader)]
    if ddg_cleanup is not None:
        result['ddg_evidence'] = parameter_cleanup.capture_ddg(work, **ddg_cleanup)
    if contact_filter:
        from placement_contact_filter import filter_scores
        filter_scores(work, result, params_dir, contact_filter)
    weighted = result["weighted_scores.csv"][1]
    if keep_pose and weighted:
        best = max(weighted, key=lambda row: float(row["total"]))
        original = Path(best["file"]).name
        with tarfile.open(work / "placements.tar.gz") as archive:
            for member in archive:
                if member.isfile() and Path(member.name).name == original:
                    with archive.extractfile(member) as handle:
                        pose = base64.b64encode(handle.read()).decode()
                    break
            else:
                raise ValueError(f"Best scored pose {original} missing from {work}")
        result["pose"] = [float(best["total"]), placement_name(original, shard), pose]
    for name in SCORES:
        for row in result[name][1]:
            row["file"] = placement_name(row["file"], shard)
    return result


def publish_scores(destination, results):
    """Publish canonical per-anchor output, with the resume marker written last."""
    destination.mkdir(parents=True, exist_ok=True)
    evidence = parameter_cleanup.merge_evidence(results)
    poses = [result["pose"] for result in results if "pose" in result]
    if poses:
        _, name, encoded = max(poses, key=lambda pose: pose[0])
        staged = destination / ".best_pose.partial"
        staged.write_bytes(base64.b64decode(encoded))
        staged.replace(destination / name)
    for name in SCORES:
        staged = destination / f".{name}.partial"
        with staged.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=results[0][name][0])
            writer.writeheader()
            for result in results:
                for row in result[name][1]:
                    writer.writerow({**row, "file": str(destination / row["file"])})
        if name == 'raw_scores.csv':
            if evidence is not None:
                evidence['score_sha256'] = {
                    'raw_scores.csv': parameter_cleanup.digest(staged),
                    'weighted_scores.csv': parameter_cleanup.digest(destination / 'weighted_scores.csv'),
                }
                if not all(result.get('round1') for result in results):
                    parameter_cleanup.save(destination / parameter_cleanup.EVIDENCE, evidence)
            elif any(result.get('round2') for result in results):
                (destination / parameter_cleanup.EVIDENCE).unlink(missing_ok=True)
        staged.replace(destination / name)
    return evidence


def cleanup_enabled(config):
    # Older in-memory controllers wrote ddg_cleanup=False for round 1 because
    # cleanup was then round-2-only. New workers adopt it without a restart;
    # the explicit opt-out remains authoritative for both rounds.
    return (not config.get('keep_failed_conformer_params', False)
            and (config['round'] == 1 or config.get('ddg_cleanup', True)))


def dock_task(task, config, sif, motifs):
    ligand = Path(config["root"]) / task["ligand"]
    part = Path(task["part"]) if task["part"] else None
    results = read_part(part) if part and part.is_file() else {}
    proofs = {}
    with tempfile.TemporaryDirectory(prefix="rosetta-conformers-", dir="/tmp") as scratch:
        work = Path(scratch)
        params = ligand / "test_params"
        shard = ""
        if part:
            stage_parameters(params, work / "test_params", task["names"])
            params = work / "test_params"
            shard = part.name[:12]
        for anchor in task["anchors"]:
            destination = ligand / anchor
            if anchor in results or (destination / "raw_scores.csv").is_file():
                continue
            output = work / anchor
            if not run_rosetta_discovery_search(
                config["target"], anchor, motifs, str(params), config["realm"],
                config["atr"], config["rep"], config["ddg"], extra_args_file=config["extra"] or None,
                work_dir=str(output), rosetta_sif=sif, priority_donors=config["priority"],
            ):
                raise RuntimeError(f"Rosetta failed for {ligand.name} anchor {anchor}")
            result = collect_scores(output, config["round"] == 2, shard,
                                    config.get('contact_filter'), params,
                                    dict(ligand=task['ligand'], names=task['names'], cutoff=config['ddg'])
                                    if cleanup_enabled(config) else None)
            if config['round'] == 1:
                result['round1'] = True
            if part:
                results[anchor] = result
                write_part(part, results)
            else:
                proofs[anchor] = publish_scores(destination, [result])
            shutil.rmtree(output)
    if config['round'] == 1 and not part and cleanup_enabled(config):
        parameter_cleanup.prune_round1_ligand(ligand, config['anchors'].split(','), config['ddg'],
                                             ligand.parent.parent.parent / '.conformer_publication', proofs)


def handle_termination(signum, frame):
    raise SystemExit(128 + signum)


def worker(manifest, offset):
    with manifest.open("rb") as handle:
        config = json.loads(handle.readline())
        handle.seek(offset)
        jobs = json.loads(handle.readline())
    index = int(os.environ["LSB_JOBINDEX"]) - 1
    if not 0 <= index < len(jobs):
        raise ValueError(f"LSB_JOBINDEX outside the array range 1–{len(jobs)}")
    failed = False
    try:
        sif = cache_file_on_node(config["sif"])
        motifs = cache_file_on_node(config["motifs"])
        for task in jobs[index]:
            try:
                dock_task(task, config, sif, motifs)
            except (OSError, ValueError, RuntimeError, tarfile.TarError) as error:
                print(f"ERROR: {task['ligand']}: {error}", file=sys.stderr, flush=True)
                failed = True
    finally:
        release_node_cached_files()
    return int(failed)


def lsf(command):
    return subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)


def live_jobs():
    result = lsf(["bjobs", "-noheader", "-o", "jobid stat queue"])
    if result.returncode and not re.fullmatch(r"\s*No (?:(?:matching|unfinished) )?job found\s*\.?\s*", result.stdout, re.I):
        raise RuntimeError(f"bjobs failed: {result.stdout.strip()}")
    return [line.split() for line in result.stdout.splitlines() if re.match(r"^\s*\d+", line)]


def pause(deadline):
    if time.monotonic() >= deadline:
        raise TimeoutError("Rosetta jobs have not cleared; current state will be available on retry")
    time.sleep(30)


def wait_for_jobs(ids, deadline):
    while any(row[0].split("[", 1)[0] in ids for row in live_jobs()):
        pause(deadline)


def write_manifest(handle, settings, jobs, array_size):
    handle.write(json.dumps(settings).encode() + b"\n")
    arrays = []
    for start in range(0, len(jobs), array_size):
        members = jobs[start:start + array_size]
        arrays.append((handle.tell(), len(members)))
        handle.write(json.dumps(members).encode() + b"\n")
    return arrays


def submit_jobs(args, state, arrays, manifest, diary, deadline):
    queues = args.queues.split()
    for chunk, (offset, size) in enumerate(arrays):
        listing = live_jobs()
        while sum(args.round == 2 or row[2] in queues for row in listing) + size > args.job_limit:
            pause(deadline)
            listing = live_jobs()
        queue = min(queues, key=lambda name: sum(row[1] == "PEND" and row[2] == name for row in listing))
        tag = f"{manifest.stem}_{chunk}"
        name = f"smk_ros{args.round}_conf_b{args.done.parent.name.removeprefix('batch_')}_{chunk}"
        worker_command = shlex.join([sys.executable, __file__, "worker", str(manifest), str(offset)])
        command = [
            "bsub", "-W", args.walltime, "-q", queue, "-M", args.memory, "-n", "1",
            "-R", f"{args.host_select}span[hosts=1] rusage[mem={args.memory}]",
            "-J", f"{name}[1-{size}]", "-o", str(state / f"{tag}.%I.log"), worker_command,
        ]
        result = lsf(command)
        match = re.search(r"Job <(\d+)>", result.stdout)
        if result.returncode or not match:
            raise RuntimeError(f"Rosetta array submission failed: {result.stdout.strip()}")
        with diary.open("a") as log:
            log.write(match[1] + "\n")
            log.flush()
            os.fsync(log.fileno())
        print(f"Submitted {name}[1-{size}] on {queue} as {match[1]}", flush=True)


def finish_groups(root, groups, args=None):
    for group in groups:
        ligand = root / group[0]["ligand"]
        proofs = {}
        for anchor in group[0]["anchors"]:
            destination = ligand / anchor
            if (destination / "raw_scores.csv").is_file():
                continue
            results = []
            for task in group:
                part = task["part"]
                if not part or not Path(part).is_file() or anchor not in (data := read_part(part)):
                    raise RuntimeError(f"Missing Rosetta results for {ligand.name} anchor {anchor}")
                results.append(data[anchor])
            proofs[anchor] = publish_scores(destination, results)
        if args is not None and args.round == 1 and not getattr(args, 'keep_failed_conformer_params', False):
            # Unsharded ligands are cleaned by their worker, including workers
            # launched by already-running older controllers.
            if any(task['part'] for task in group):
                parameter_cleanup.prune_round1_ligand(ligand, args.anchors.split(','), args.ddg,
                                                     root.parent.parent / '.conformer_publication', proofs)


def controller(args):
    batch = args.done.parent
    root = batch / f"round{args.round}"
    state = batch / f".conformer_jobs_round{args.round}"
    deadline = time.monotonic() + WAIT_SECONDS
    with state.with_suffix(".lock").open("a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state.mkdir(exist_ok=True)
        args.done.unlink(missing_ok=True)
        diary = state / "job_ids.txt"
        if diary.is_file():
            wait_for_jobs(set(diary.read_text().splitlines()), deadline)
            diary.unlink()
        jobs, groups = plan_tasks(args, root, state)
        print(f"Planned {len(jobs)} jobs with up to {args.conformers_per_job} conformers each", flush=True)
        if jobs:
            settings = {**vars(args), "root": str(root), "done": str(args.done), "batches": str(args.batches)}
            settings['contact_filter'] = (json.loads(Path(args.contact_filter).read_text())
                                          if getattr(args, 'contact_filter', '') else None)
            settings['ddg_cleanup'] = not getattr(args, 'keep_failed_conformer_params', False)
            with tempfile.NamedTemporaryFile(dir=state, suffix=".jsonl", delete=False) as handle:
                manifest = Path(handle.name)
                arrays = write_manifest(handle, settings, jobs, args.array_size)
            submit_jobs(args, state, arrays, manifest, diary, deadline)
            wait_for_jobs(set(diary.read_text().splitlines()), deadline)
        finish_groups(root, groups, args)
        if args.round == 2 and not getattr(args, 'keep_failed_conformer_params', False):
            parameter_cleanup.prune_batch(args, root, best_anchors(batch, args.batches))
        shutil.rmtree(state)
        args.done.touch()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    submit = subparsers.add_parser("controller")
    for name in ("done", "batches"):
        submit.add_argument(f"--{name}", type=Path, required=True)
    for name in ("round", "conformers-per-job", "array-size", "job-limit"):
        submit.add_argument(f"--{name}", type=int, required=True)
    for name in ("target", "anchors", "motifs", "realm", "sif", "atr", "rep", "ddg", "extra", "priority",
                 "queues", "walltime", "memory", "host-select"):
        submit.add_argument(f"--{name}", required=True)
    run = subparsers.add_parser("worker")
    submit.add_argument('--contact-filter', default='')
    submit.add_argument('--selected-ligands', default='')
    submit.add_argument('--keep-failed-conformer-params', action='store_true',
                        help='Disable default parameter cleanup after verified docking DDG evidence')
    run.add_argument("manifest", type=Path)
    run.add_argument("offset", type=int)
    options = parser.parse_args()
    if options.command == "worker":
        signal.signal(signal.SIGTERM, handle_termination)
        return worker(options.manifest, options.offset)
    if options.round not in (1, 2) or not options.anchors.strip() or not options.queues.strip():
        parser.error("Expected round 1 or 2 with at least one anchor and queue")
    if not 1 <= options.array_size <= min(options.job_limit, 10000) or options.conformers_per_job < 1:
        parser.error("Invalid conformer budget, array size, or live-job limit")
    controller(options)
    return 0


if __name__ == "__main__":
    sys.exit(main())
