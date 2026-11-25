#!/usr/bin/env python3
"""Regenerate round-2 Rosetta placement PDBs recorded in per-batch scores CSVs.

The step-7 scoring runs used to delete everything under
<tmp_root>/batch_<id>/round2/<ligand>/ except test_params, so the placement
PDBs are gone.  This script rebuilds them for exactly the placements that are
recorded in each batch's scores_round2.csv:

  * batch id      <- the batch_<id>/ folder the CSV lives in (no ambiguity)
  * ligand        <- the token of the placement name that is listed in that
                     batch's batches/<shard>/batch_<id>.txt
  * target residue<- the leading res<N> of the placement name (the round-1 best
                     anchor round 2 was run at)
  * conformers    <- the ligand's preserved test_params/ directory

Each placement is re-run with the same Rosetta settings as step 6
(run_rosetta_discovery_search) and its best-scoring pose is extracted from the
resulting archive, reproducing the original layout:

    <tmp_root>/batch_<id>/round2/<ligand>/<res>/<best pose>.pdb

Usage:
    # what would be regenerated?
    python utils/regenerate_placements_round2.py --config yaml/config_state4_r2.yaml --dry-run

    # submit one LSF array element per placement
    python utils/regenerate_placements_round2.py --config yaml/config_state4_r2.yaml --submit

    # run a few locally (debugging)
    python utils/regenerate_placements_round2.py --config yaml/config_state4_r2.yaml --execute --limit 2

Array elements are started by the --submit mode as
`... --element-list <file> --offset 0 [--run-id X]`; each element picks its row
from $LSB_JOBINDEX (1-based).
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import time

RES_RE = re.compile(r"^res(\d+)$")


# ── config ────────────────────────────────────────────────────────────────
def load_config(path):
    import yaml  # provided by the realm_env python
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    realm = cfg.get("realm_location") or os.getcwd()

    def abspath(value, default=None):
        value = value or default
        if not value:
            return None
        return value if os.path.isabs(value) else os.path.join(realm, value)

    return {
        "realm": realm,
        "output_dir": abspath(cfg.get("output_dir", "output")),
        "tmp_root": abspath(cfg.get("tmp_root")) or os.path.join(abspath(cfg.get("output_dir", "output")), "tmp"),
        "batches_dir": os.path.join(abspath(cfg.get("output_dir", "output")), "batches"),
        "target_pdb": abspath(cfg.get("target_pdb")),
        "motifs_file": abspath(cfg.get("motifs_file")),
        "extra_params": abspath(cfg.get("extra_params")),
        "sif_rosetta": abspath(cfg.get("sif_rosetta"),
                               os.path.join("sif", "rosetta_condensed_9_4_2026_optimized.sif")),
        "atr": str(cfg.get("atr", -2.0)),
        "rep": str(cfg.get("rep", 150.0)),
        "ddg": str(cfg.get("ddg", -9.0)),
        "lsf_queue": cfg.get("lsf_queue_rosetta", "long short"),
        "walltime": cfg.get("lsf_walltime_rosetta", "8:00"),
        "mem_mb": int(cfg.get("regenerate_mem_mb", 4000)),
        "lsf_exclude_hosts": cfg.get("lsf_exclude_hosts") or [],
    }


def host_select(cfg):
    hosts = [h for h in cfg["lsf_exclude_hosts"] if isinstance(h, str) and h]
    if not hosts:
        return ""
    return "select[type==local&&" + "&&".join(f"hname!='{h}'" for h in hosts) + "] "


# ── placement discovery ───────────────────────────────────────────────────
def batch_ligands(batches_dir, batch_id):
    """Ligand names listed in this batch's batch file (sharded by 1000)."""
    path = os.path.join(batches_dir, f"{batch_id // 1000:04d}", f"batch_{batch_id}.txt")
    names = set()
    if not os.path.isfile(path):
        return names
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split(",")
            if parts and parts[0]:
                names.add(parts[0])
    return names


def resolve_placement(placement, ligands):
    """(ligand, residue, conformer) for a placement name, or (None, None, None).

    Ligand names never contain "_", so the ligand is one of the placement's
    tokens; the target residue is the first res<N> token; the second-to-last
    token is the conformer index (Rosetta names poses
    "<ligand>_<conformer>_<pose>.pdb").
    """
    tokens = placement.split("_")
    ligand = None
    for token in sorted(tokens, key=len, reverse=True):
        if token in ligands:
            ligand = token
            break
    residue = None
    for token in tokens:
        m = RES_RE.match(token)
        if m:
            residue = m.group(1)
            break
    conformer = None
    if len(tokens) >= 2 and tokens[-1].isdigit() and tokens[-2].isdigit():
        conformer = tokens[-2]
    return ligand, residue, conformer


def collect_jobs(cfg, include_existing=False):
    """Every (batch_id, ligand, residue, conformer, placement) in the score CSVs.

    With include_existing=True, placements whose PDB is already on disk are
    returned too (used by --fix-names, which renames them to the recorded name).
    """
    jobs = []
    skipped = []
    already = 0
    files = sorted(glob.glob(os.path.join(cfg["tmp_root"], "batch_*", "scores_round2.csv")))
    for path in files:
        batch_id = int(os.path.basename(os.path.dirname(path)).split("_")[-1])
        with open(path) as fh:
            rows = [r for r in csv.DictReader(fh) if (r.get("ligand") or "").strip()]
        if not rows:
            continue
        ligands = batch_ligands(cfg["batches_dir"], batch_id)
        for row in rows:
            placement = row["ligand"].strip()
            ligand, residue, conformer = resolve_placement(placement, ligands)
            if not ligand or not residue:
                skipped.append((batch_id, placement, "unparsable name"))
                continue
            tp_dir = os.path.join(cfg["tmp_root"], f"batch_{batch_id}", "round2", ligand, "test_params")
            if not os.path.isdir(tp_dir):
                skipped.append((batch_id, placement, "no test_params"))
                continue
            if conformer and not os.path.isfile(os.path.join(tp_dir, f"{ligand}_{conformer}.params")):
                skipped.append((batch_id, placement, f"no {ligand}_{conformer}.params"))
                continue
            res_dir = os.path.join(cfg["tmp_root"], f"batch_{batch_id}", "round2", ligand, residue)
            if is_complete(res_dir):
                already += 1
                if not include_existing:
                    continue
            jobs.append((batch_id, ligand, residue, conformer, placement))
    return jobs, skipped, already


# ── Rosetta run (mirrors step 6's chunk script) ───────────────────────────
def is_complete(res_dir):
    """True when a finished Rosetta result (archive/raw scores) and a pose exist.

    An interrupted element can leave stray *.pdb files with no
    placements.tar.gz / raw_scores.csv; those are partial and must be redone.
    """
    if not glob.glob(os.path.join(res_dir, "*.pdb")):
        return False
    return (os.path.isfile(os.path.join(res_dir, "placements.tar.gz"))
            or os.path.isfile(os.path.join(res_dir, "raw_scores.csv")))


def clean_partial(res_dir):
    """Remove leftovers of an interrupted attempt so Rosetta can run again."""
    for pattern in ("*.pdb", "raw_scores.csv", "weighted_scores.csv", "placements.tar.gz"):
        for path in glob.glob(os.path.join(res_dir, pattern)):
            try:
                os.remove(path)
            except OSError:
                pass
    shutil.rmtree(os.path.join(res_dir, ".regen_params"), ignore_errors=True)


def keep_best_scoring_pdb(res_dir):
    """Extract only the highest-weighted placement PDB from Rosetta's archive."""
    scores_path = os.path.join(res_dir, "weighted_scores.csv")
    archive_path = os.path.join(res_dir, "placements.tar.gz")
    if not os.path.isfile(scores_path) or not os.path.isfile(archive_path):
        return None
    best_row, best_score = None, None
    with open(scores_path, newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                score = float(row.get("total", ""))
            except (TypeError, ValueError):
                continue
            if best_score is None or score > best_score:
                best_row, best_score = row, score
    if best_row is None:
        print(f"  no scored pose in {scores_path}")
        return None
    pdb_name = os.path.basename(best_row.get("file", ""))
    if not pdb_name.endswith(".pdb"):
        print(f"  WARNING: best row has no PDB name in {scores_path}", file=sys.stderr)
        return None
    with tarfile.open(archive_path, "r:gz") as archive:
        member = next((m for m in archive.getmembers()
                       if m.isfile() and os.path.basename(m.name) == pdb_name), None)
        if member is None:
            print(f"  WARNING: {pdb_name} missing from {archive_path}", file=sys.stderr)
            return None
        source = archive.extractfile(member)
        if source is None:
            return None
        output_path = os.path.join(res_dir, pdb_name)
        with source, open(output_path, "wb") as out_fh:
            shutil.copyfileobj(source, out_fh)
    print(f"  kept best pose {pdb_name} (weighted score {best_score})")
    return output_path


def _single_conformer_params_dir(tp_dir, ligand, conformer, res_dir):
    """Stage a test_params copy holding ONLY the placement's conformer.

    Rosetta reads `residue_types.txt` from that directory and loads every
    `*.params` file it lists, so copying just the conformer's params file is not
    enough — residue_types.txt must be rewritten to list only that one,
    otherwise Rosetta aborts with "Cannot find file
    '/input/test_params/<ligand>_<n>.params'".  The recorded placement came from
    exactly one conformer (`<ligand>_<n>.params`), so a one-conformer library
    reproduces it and finishes far faster.

    The staged directory must be named "test_params" because
    run_rosetta_discovery_search() binds it to /input/test_params/ and writes
    `-params_directory_path /input/test_params/`.
    """
    params_name = f"{ligand}_{conformer}.params"
    staging = os.path.join(res_dir, ".regen_params")
    shutil.rmtree(staging, ignore_errors=True)
    single_dir = os.path.join(staging, "test_params")
    os.makedirs(single_dir, exist_ok=True)
    shutil.copy2(os.path.join(tp_dir, params_name), os.path.join(single_dir, params_name))

    for name in os.listdir(tp_dir):          # residue_types.txt, patches.txt, ...
        if name.endswith(".params"):
            continue
        src = os.path.join(tp_dir, name)
        if name == "residue_types.txt":
            with open(src) as fh:
                header = [line for line in fh if not line.strip().endswith(".params")]
            with open(os.path.join(single_dir, name), "w") as fh:
                fh.writelines(header)
                fh.write(params_name + "\n")
        else:
            shutil.copy2(src, os.path.join(single_dir, name))
    return staging, single_dir


def run_job(cfg, batch_id, ligand, residue, conformer=None, placement=None, index=None,
            all_conformers=False):
    batch_dir = os.path.join(cfg["tmp_root"], f"batch_{batch_id}")
    res_dir = os.path.join(batch_dir, "round2", ligand, residue)
    tp_dir = os.path.join(batch_dir, "round2", ligand, "test_params")
    os.makedirs(res_dir, exist_ok=True)

    if is_complete(res_dir):
        print(f"[{index}] batch {batch_id} {ligand} res{residue}: already regenerated, skipping")
        return "skip"
    if glob.glob(os.path.join(res_dir, "*.pdb")):
        print(f"[{index}] batch {batch_id} {ligand} res{residue}: clearing partial result")
        clean_partial(res_dir)

    # Attempt 1 (default): only the conformer recorded in the placement — fast,
    # but for some ligands that single conformer yields no placement passing the
    # cutoffs.  Attempt 2 then falls back to the ligand's FULL conformer library,
    # i.e. exactly what step 6 ran.
    attempts = []
    if conformer and not all_conformers:
        staging, single_dir = _single_conformer_params_dir(tp_dir, ligand, conformer, res_dir)
        attempts.append((single_dir, f"conformer {conformer} only", staging))
        attempts.append((tp_dir, "ALL conformers (fallback)", None))
    else:
        attempts.append((tp_dir, "ALL conformers", None))

    sys.path.insert(0, os.path.join(cfg["realm"], "function", "discovery"))
    from utils import cache_file_on_node, release_node_cached_files, run_rosetta_discovery_search

    local_sif = cache_file_on_node(cfg["sif_rosetta"])
    local_motifs = cache_file_on_node(cfg["motifs_file"])
    try:
        for attempt, (tp_used, which, _staging) in enumerate(attempts, 1):
            print(f"[{index}] host={socket.gethostname()} batch {batch_id} {ligand} "
                  f"res{residue} (attempt {attempt}: {which})", flush=True)
            if attempt > 1:
                # Clear what the failed attempt left so the function's
                # "already completed" guard does not skip the retry.
                for stale in ("raw_scores.csv", "weighted_scores.csv", "placements.tar.gz"):
                    p = os.path.join(res_dir, stale)
                    if os.path.isfile(p):
                        os.remove(p)
            success = run_rosetta_discovery_search(
                cfg["target_pdb"], residue, local_motifs,
                tp_used, cfg["realm"],
                cfg["atr"], cfg["rep"], cfg["ddg"],
                extra_args_file=cfg["extra_params"] or None,
                work_dir=res_dir,
                rosetta_sif=local_sif,
            )
            if not success:
                pdbs = glob.glob(os.path.join(res_dir, "*.pdb"))
                tars = glob.glob(os.path.join(res_dir, "*.tar.gz"))
                if not pdbs and not tars:
                    print(f"  Rosetta produced no output on attempt {attempt}", file=sys.stderr)
            best = keep_best_scoring_pdb(res_dir)
            if best:
                # The score CSV records the pose as "<placement>.pdb" (step 7
                # derived the ligand column with pdb_name.replace('.pdb','')), so
                # give the retained pose that exact name.
                if placement:
                    target = os.path.join(res_dir, placement + ".pdb")
                    if os.path.abspath(best) != os.path.abspath(target):
                        os.replace(best, target)
                        print(f"  named it {os.path.basename(target)}")
                return "ok"
            if attempt < len(attempts):
                print("  no pose retained — retrying with the full conformer library")
        print(f"ERROR: no best pose retained for batch {batch_id} {ligand} res{residue}",
              file=sys.stderr)
        return "failed"
    finally:
        for _tp, _which, staging_dir in attempts:
            if staging_dir:
                shutil.rmtree(staging_dir, ignore_errors=True)
        try:
            release_node_cached_files()
        except Exception:
            pass


# ── job list / array submission ───────────────────────────────────────────
def write_job_list(path, jobs):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        for batch_id, ligand, residue, conformer, placement in jobs:
            fh.write(f"{batch_id}\t{ligand}\t{residue}\t{conformer or ''}\t{placement}\n")


def read_job_list(path, offset, index):
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    pos = offset + index
    if pos >= len(rows):
        return None
    return rows[pos]


def submit_array(cfg, config_path, list_file, jobs, script_path, log_dir):
    os.makedirs(log_dir, exist_ok=True)
    tag = time.strftime("%m%d_%H%M%S")
    job_name = f"smk_regen_r2_{tag}"
    sel = host_select(cfg)
    cmd = [
        "bsub", "-q", cfg["lsf_queue"], "-J", f"{job_name}[1-{len(jobs)}]",
        "-o", os.path.join(log_dir, f"{job_name}_%I.out"),
        "-e", os.path.join(log_dir, f"{job_name}_%I.err"),
        "-M", str(cfg["mem_mb"]), "-W", cfg["walltime"], "-n", "1",
        "-R", f"{sel}rusage[mem={cfg['mem_mb']}]",
        sys.executable, script_path, "--config", config_path, "--element-list", list_file,
    ]
    out = subprocess.run(cmd, capture_output=True, text=True)
    print(out.stdout.strip() or out.stderr.strip())
    m = re.search(r"Job <(\d+)>", out.stdout)
    return m.group(1) if m else None


# ── main ──────────────────────────────────────────────────────────────────
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--dry-run", action="store_true", help="list what would be regenerated")
    parser.add_argument("--execute", action="store_true", help="run sequentially here")
    parser.add_argument("--submit", action="store_true", help="submit one LSF array element per placement")
    parser.add_argument("--limit", type=int, default=0, help="only handle the first N placements")
    parser.add_argument("--element-list", help="(array element mode) job list file")
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--copy-to", metavar="DIR",
                        help="copy every regenerated placement PDB into DIR and "
                             "write a manifest.tsv next to them")
    parser.add_argument("--fix-names", action="store_true",
                        help="rename already-regenerated PDBs to match the recorded "
                             "placement name (scores_round2.csv ligand column)")
    parser.add_argument("--all-conformers", action="store_true",
                        help="search the ligand's full conformer library instead of "
                             "only the conformer recorded in the placement (slower)")
    args = parser.parse_args(argv)

    cfg = load_config(args.config)

    # ── array element mode ───────────────────────────────────────────────
    if args.element_list:
        raw = os.environ.get("LSB_JOBINDEX", "").strip()
        if not raw:
            raise SystemExit("ERROR: --element-list needs an LSF array job (LSB_JOBINDEX unset)")
        index = int(raw) - 1
        if index < 0:
            raise SystemExit(f"ERROR: LSB_JOBINDEX={raw!r} must be >= 1")
        row = read_job_list(args.element_list, args.offset, index)
        if row is None:
            print(f"array element {raw} past the end of {args.element_list} — nothing to do")
            return 0
        batch_id, ligand, residue = int(row[0]), row[1], row[2]
        conformer = row[3] if len(row) > 3 and row[3] else None
        placement = row[4] if len(row) > 4 and row[4] else None
        status = run_job(cfg, batch_id, ligand, residue, conformer=conformer,
                         placement=placement, index=raw, all_conformers=args.all_conformers)
        return 0 if status in ("ok", "skip") else 1

    # ── copy every regenerated placement PDB into one folder ─────────────
    if args.copy_to:
        jobs, skipped, _already = collect_jobs(cfg, include_existing=True)
        dest = args.copy_to
        os.makedirs(dest, exist_ok=True)
        scores = {}
        top_csv = os.path.join(cfg["output_dir"], "top_ligands.csv")
        if os.path.isfile(top_csv):
            with open(top_csv) as fh:
                for row in csv.DictReader(fh):
                    scores[(row.get("ligand_name") or "").strip()] = (
                        row.get("rank", ""), row.get("score", ""))
        copied = missing = 0
        manifest = os.path.join(dest, "manifest.tsv")
        with open(manifest, "w") as mf:
            mf.write("placement\tbatch_id\tligand\tresidue\tconformer\t"
                     "top_rank\tscore\tsource\n")
            for batch_id, ligand, residue, conformer, placement in jobs:
                res_dir = os.path.join(cfg["tmp_root"], f"batch_{batch_id}",
                                       "round2", ligand, residue)
                src = os.path.join(res_dir, placement + ".pdb")
                if not (is_complete(res_dir) and os.path.isfile(src)):
                    missing += 1
                    continue
                shutil.copy2(src, os.path.join(dest, placement + ".pdb"))
                rank, score = scores.get(placement, ("", ""))
                mf.write(f"{placement}\t{batch_id}\t{ligand}\t{residue}\t"
                         f"{conformer or ''}\t{rank}\t{score}\t{src}\n")
                copied += 1
        print(f"copied {copied} placement PDB(s) to {dest} "
              f"({missing} not regenerated yet, {len(skipped)} unresolvable)")
        print(f"manifest: {manifest}")
        return 0

    # ── rename already-extracted PDBs to the recorded placement name ─────
    if args.fix_names:
        jobs, skipped, _already = collect_jobs(cfg, include_existing=True)
        renamed = kept = 0
        for batch_id, ligand, residue, _conf, placement in jobs:
            res_dir = os.path.join(cfg["tmp_root"], f"batch_{batch_id}", "round2", ligand, residue)
            target = os.path.join(res_dir, placement + ".pdb")
            if not is_complete(res_dir):
                continue          # not regenerated yet — will be re-run
            if os.path.exists(target):
                kept += 1
                continue
            pdbs = sorted(glob.glob(os.path.join(res_dir, "*.pdb")))
            if len(pdbs) == 1:
                os.replace(pdbs[0], target)
                print(f"renamed {os.path.basename(pdbs[0])} -> {placement}.pdb")
                renamed += 1
            else:
                print(f"WARNING: {len(pdbs)} PDBs in {res_dir}, leaving as-is", file=sys.stderr)
        print(f"fix-names: renamed {renamed}, already correct {kept}, "
              f"unresolvable {len(skipped)}")
        return 0

    # ── discovery ────────────────────────────────────────────────────────
    t0 = time.time()
    jobs, skipped, already = collect_jobs(cfg)
    if args.limit:
        jobs = jobs[: args.limit]
    print(f"placements recorded in per-batch scores_round2.csv: {len(jobs) + len(skipped) + already}")
    print(f"already regenerated (PDB present, skipped): {already}")
    print(f"to regenerate now: {len(jobs)} (in {time.time() - t0:.1f}s)")
    if skipped:
        print(f"SKIPPED (not resolvable): {len(skipped)}")
        for row in skipped[:10]:
            print("   ", row)

    if args.dry_run or not (args.execute or args.submit):
        for batch_id, ligand, residue, conformer, placement in jobs[:20]:
            print(f"  batch_{batch_id}  {ligand}  res{residue}  {('conformer ' + conformer) if conformer else 'all conformers'}   <- {placement}")
        if len(jobs) > 20:
            print(f"  ... and {len(jobs) - 20} more")
        print("\n(dry run — pass --submit to run these as an LSF array, or --execute to run here)")
        return 0

    if not jobs:
        print("nothing to regenerate")
        return 0

    list_file = os.path.join(cfg["output_dir"], "regenerate_placements", "pending.tsv")
    write_job_list(list_file, jobs)
    print(f"wrote job list: {list_file}")

    if args.execute:
        results = {}
        for i, (batch_id, ligand, residue, conformer, _p) in enumerate(jobs, 1):
            status = run_job(cfg, batch_id, ligand, residue, conformer=conformer,
                             placement=_p, index=f"{i}/{len(jobs)}",
                             all_conformers=args.all_conformers)
            results[status] = results.get(status, 0) + 1
        print(f"done: {results}")
        return 0

    log_dir = os.path.join(cfg["output_dir"], "regenerate_placements", "arraylogs")
    job_id = submit_array(cfg, os.path.abspath(args.config), list_file, jobs,
                          os.path.abspath(__file__), log_dir)
    if not job_id:
        print("ERROR: bsub did not return an array job id", file=sys.stderr)
        return 1
    print(f"submitted LSF array {job_id}[1-{len(jobs)}] on queue {cfg['lsf_queue']} "
          f"(logs: {log_dir})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
