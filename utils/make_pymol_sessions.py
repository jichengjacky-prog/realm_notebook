#!/usr/bin/env python3
"""Create PyMOL sessions for a flat directory of placement PDB files.

The ligand residue and highlighted placement residues are inferred from the
PDB records and ``res<index>_`` filename prefixes.  Both can be overridden.

Example:
    python utils/make_pymol_sessions.py output/run/placement_pdbs
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("placement_dir", type=Path, help="directory containing placement PDBs")
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="output directory (default: <placement_dir>/pymol_sessions)",
    )
    parser.add_argument("--ligand-residue", help="ligand residue index (default: infer)")
    parser.add_argument("--ligand-chain", help="ligand chain (default: infer)")
    parser.add_argument(
        "--highlight-residues",
        help="comma- or plus-separated residue indices (default: infer from filenames)",
    )
    parser.add_argument(
        "--neighbor-cutoff",
        type=float,
        default=5.0,
        help="ligand-neighbor cutoff in angstroms (default: 5.0)",
    )
    parser.add_argument(
        "--hbond-cutoff",
        type=float,
        default=3.5,
        help="hydrogen-bond cutoff in angstroms (default: 3.5)",
    )
    return parser.parse_args()


def pdb_files(directory: Path) -> list[Path]:
    if not directory.is_dir():
        raise ValueError(f"placement directory does not exist: {directory}")
    files = sorted(path for path in directory.glob("*.pdb") if path.name != "skeleton.pdb")
    if not files:
        raise ValueError(f"no placement PDBs found in {directory}")
    return files


def infer_ligand(pdb_path: Path) -> tuple[str, str]:
    """Return the chain and residue index of the largest HETATM residue."""
    residues: Counter[tuple[str, str]] = Counter()
    with pdb_path.open(errors="replace") as handle:
        for line in handle:
            if line.startswith("HETATM"):
                residues[(line[21].strip(), line[22:26].strip())] += 1
    if not residues:
        raise ValueError(f"no HETATM ligand found in {pdb_path}")
    return residues.most_common(1)[0][0]


def infer_highlights(files: list[Path]) -> list[str]:
    residues: set[str] = set()
    for path in files:
        prefix = re.match(r"^(?:res-?\d+_)+", path.name)
        if prefix:
            residues.update(re.findall(r"res(-?\d+)_", prefix.group()))
    return sorted(residues, key=int)


def parse_residue_list(value: str) -> list[str]:
    residues = [item.strip() for item in re.split(r"[,+]", value) if item.strip()]
    if not residues or any(not re.fullmatch(r"-?\d+[A-Za-z]?", item) for item in residues):
        raise ValueError(f"invalid residue list: {value!r}")
    return residues


def object_name(path: Path, index: int) -> str:
    safe_stem = re.sub(r"[^A-Za-z0-9_]", "_", path.stem)
    return f"pose_{index:04d}_{safe_stem}"


def color_by_element(cmd, selection: str) -> None:
    for element, color in (
        ("H", "white"),
        ("O", "red"),
        ("N", "blue"),
        ("Cl", "green"),
        ("F", "cyan"),
        ("Br", "brown"),
        ("I", "purple"),
        ("S", "yellow"),
    ):
        cmd.color(color, f"({selection}) and elem {element}")


def build_sessions(
    pymol2,
    files: list[Path],
    output_dir: Path,
    ligand_chain: str,
    ligand_residue: str,
    highlights: list[str],
    neighbor_cutoff: float,
    hbond_cutoff: float,
) -> tuple[Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    full_session = output_dir / "all_proteins_session.pse"
    hbonds_session = output_dir / "hbonds_only_session.pse"
    molecule_names: list[str] = []

    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.set("internal_gui_width", 600)
        cmd.set("sphere_scale", 0.5)
        cmd.set("dash_width", 2.0)

        for index, path in enumerate(files, 1):
            name = object_name(path, index)
            molecule_names.append(name)
            cmd.load(str(path.resolve()), name)

            ligand = f"{name} and chain {ligand_chain} and resi {ligand_residue}"
            neighbors = f"{name} and byres (({ligand}) around {neighbor_cutoff})"
            cmd.color("cyan", name)
            cmd.show("sticks", neighbors)
            cmd.color("yellow", f"({neighbors}) and elem C")

            if highlights:
                highlighted = f"{name} and resi {'+'.join(highlights)}"
                cmd.show("sticks", highlighted)
                cmd.color("orange", f"({highlighted}) and elem C")

            cmd.color("white", f"({ligand}) and elem C")
            color_by_element(cmd, name)

            hbonds = f"{name}_hbonds"
            cmd.distance(hbonds, ligand, neighbors, cutoff=hbond_cutoff, mode=2)
            cmd.set("dash_color", "yellow", hbonds)
            cmd.group(f"{name}_group", f"{name} {hbonds}")

            if index == 1 or index % 25 == 0 or index == len(files):
                print(f"Loaded {index}/{len(files)}: {path.name}", flush=True)

        cmd.save(str(full_session.resolve()))
        print(f"Saved {full_session}", flush=True)

        # Measurement objects retain their endpoint coordinates after the
        # molecule objects are removed, producing a compact hbond-only view.
        for name in molecule_names:
            cmd.delete(name)
        cmd.save(str(hbonds_session.resolve()))
        print(f"Saved {hbonds_session}", flush=True)

    return full_session, hbonds_session


def main() -> int:
    args = parse_args()
    try:
        files = pdb_files(args.placement_dir)
        inferred_chain, inferred_residue = infer_ligand(files[0])
        ligand_chain = args.ligand_chain if args.ligand_chain is not None else inferred_chain
        ligand_residue = (
            args.ligand_residue if args.ligand_residue is not None else inferred_residue
        )
        highlights = (
            parse_residue_list(args.highlight_residues)
            if args.highlight_residues
            else infer_highlights(files)
        )
        if not ligand_chain:
            raise ValueError("the inferred ligand chain is blank; pass --ligand-chain explicitly")
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    try:
        import pymol2
    except ImportError:
        print(
            "error: pymol2 is not installed in this Python environment; "
            "run with a PyMOL-enabled Python",
            file=sys.stderr,
        )
        return 1

    output_dir = args.output_dir or args.placement_dir / "pymol_sessions"
    print(f"Placement PDBs: {len(files)}")
    print(f"Ligand selection: chain {ligand_chain}, residue {ligand_residue}")
    print(f"Highlighted residues: {','.join(highlights) if highlights else 'none'}")
    build_sessions(
        pymol2,
        files,
        output_dir,
        ligand_chain,
        ligand_residue,
        highlights,
        args.neighbor_cutoff,
        args.hbond_cutoff,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
