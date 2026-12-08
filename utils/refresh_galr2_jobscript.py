"""Give new GALR2 round-1 submissions current workflow sources without a restart.

The long-lived Snakemake parent keeps its DAG and resources. Its remote batch
process reads config.yaml again, but normally inherits an old source cache.
Only this run's round-1 jobs are redirected to a versioned cache of the two
current workflow files. Other submissions are returned unchanged.
"""
import hashlib
import json
import os
import re
import shlex
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RUN = REPO / "tmp/galr2_frame2060_screen/runs/summer.thyme-umw"
CACHE_OPTION = re.compile(r"(--runtime-source-cache-path\s+)('[^']*'|\"[^\"]*\"|[^\s;]+)")


def immutable_file(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_bytes() != content:
            raise RuntimeError(f"Unexpected content in versioned cache: {path}")
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        staged = Path(handle.name)
        handle.write(content)
        handle.flush()
        os.fsync(handle.fileno())
        os.fchmod(handle.fileno(), 0o660)
    try:
        try:
            os.link(staged, path)
        except FileExistsError:
            if path.read_bytes() != content:
                raise RuntimeError(f"Concurrent cache content mismatch: {path}")
    finally:
        staged.unlink()


def refresh(jobscript, repo=REPO, run=RUN):
    jobscript = Path(jobscript)
    content = jobscript.read_text()
    header = next((line for line in content.splitlines() if line.startswith("# properties = ")), None)
    if header is None:
        return jobscript
    properties = json.loads(header.removeprefix("# properties = "))
    if properties.get("rule") != "rosetta_discovery_round1":
        return jobscript
    batch = str(properties.get("wildcards", {}).get("batch_id", ""))
    if not batch.isdigit() or properties.get("output") != [str(run / "tmp" / f"batch_{batch}" / "rosetta_round1.done")]:
        return jobscript
    command_lines = [line for line in content.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    if len(command_lines) != 1:
        raise ValueError("Expected one generated Snakemake command for the GALR2 batch")
    command = command_lines[0]
    tokens = shlex.split(command)
    for flag, expected in (("--snakefile", repo / "workflows/step2_rosetta1.smk"), ("--configfiles", run / "config.yaml")):
        if tokens.count(flag) != 1 or tokens[tokens.index(flag)+1] != str(expected):
            raise ValueError(f"Unexpected {flag} in GALR2 jobscript")
    if len(CACHE_OPTION.findall(command)) != 1:
        raise ValueError("Expected exactly one runtime source cache in GALR2 jobscript")
    sources = {name: (repo / "workflows" / name).read_bytes()
               for name in ("step2_rosetta1.smk", "shared_config.smk")}
    digest = hashlib.sha256(b"galr2-live-cache-v1\0" + b"\0".join(name.encode()+b"\0"+data for name,data in sources.items())).hexdigest()
    cache = run / ".snakemake/galr2_live_cache" / digest
    updated_command = CACHE_OPTION.sub(lambda match: match[1] + shlex.quote(str(cache)), command)
    updated = content.replace(command, updated_command, 1)
    updated = updated.replace("\n", f"\n# GALR2 current workflow cache: {digest}\n", 1)
    old_mask = os.umask(0o007)
    try:
        for name,data in sources.items():
            # Snakemake LocalSourceFile.get_cache_path() uses file/<absolute path>.
            target = cache / "file" / str(repo / "workflows" / name).lstrip("/")
            immutable_file(target, data)
        immutable_file(cache / "source_manifest.json", (json.dumps({"sources":{name:hashlib.sha256(data).hexdigest() for name,data in sources.items()},"source_root":str(repo),"config":str(run/'config.yaml')},indent=2)+"\n").encode())
        output = cache / f"jobscript_{hashlib.sha256(updated.encode()).hexdigest()}.sh"
        immutable_file(output, updated.encode())
    finally:
        os.umask(old_mask)
    return output


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: refresh_galr2_jobscript.py JOBSCRIPT")
    print(refresh(Path(sys.argv[1])))
