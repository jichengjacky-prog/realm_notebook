#!/usr/bin/env python3
"""Filter a placement PyMOL session by hydrogen-bond count and annotate the H-bonds.

Reads the per-placement hydrogen bonds produced by
``utils/check_hbonds_in_placements.py`` and writes, for every requested
threshold, a copy of the session that keeps only the poses meeting it.

Each retained pose is annotated with its real (geometry-checked) hydrogen
bonds, drawn as distance objects and labelled with the interacting atoms and
the measured geometry:

* green dashes - the protein donates the hydrogen
* cyan dashes  - the ligand donates the hydrogen

The coarse "polar contact" objects written by the original session builder are
muted (or removed with ``--remove-original-dashes``) so the checked H-bonds
stand out.

Example:
    python utils/filter_pymol_session_by_hbonds.py \\
        --session output/snakemake_state4/placement_pdbs/pymol_sessions/\\
all_proteins_with_orexin_state4_background_session.pse \\
        --hbond-dir output/snakemake_state4/placement_pdbs/hbond_check \\
        --min-hbonds 1 --min-hbonds 2
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

POSE_PATTERN = re.compile(r"^pose_\d+_(.+)$")
PROTEIN_RESIDUE_PATTERN = re.compile(r":([A-Za-z]{3})(-?\d+)")

DONOR_COLORS = {
    "protein_donor": "green",
    "ligand_donor": "cyan",
}

DONOR_TAGS = {
    "protein_donor": "P-L",
    "ligand_donor": "L-P",
}


def sanitize(stem: str) -> str:
    """Mirror the object-name sanitisation used when the session was built."""
    return re.sub(r"[^A-Za-z0-9_]", "_", stem)


def load_hbonds(hbond_dir: Path) -> dict[str, list[dict]]:
    """placement stem -> list of hydrogen-bond rows."""
    details = hbond_dir / "hbond_details.tsv"
    if not details.is_file():
        raise FileNotFoundError(f"missing {details}; run check_hbonds_in_placements.py first")
    by_placement: dict[str, list[dict]] = defaultdict(list)
    with details.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_placement[row["placement"]].append(row)
    return by_placement


def pose_objects(cmd) -> dict[str, str]:
    """sanitised placement stem -> pose object name."""
    mapping: dict[str, str] = {}
    for name in cmd.get_names("objects"):
        if name.endswith("_hbonds") or name.endswith("_group"):
            continue
        match = POSE_PATTERN.match(name)
        if match:
            mapping[match.group(1)] = name
    return mapping


def delete_object(cmd, name: str) -> None:
    try:
        cmd.delete(name)
    except Exception:
        pass


def split_sides(row: dict) -> tuple[str, str, str, str]:
    """Return (protein_residue_label, protein_atom, ligand_atom, direction)."""
    direction = row["direction"]
    if row["donor_residue"].startswith("A:"):
        prot_label, prot_atom = row["donor_residue"], row["donor_atom"]
        lig_atom = row["acceptor_atom"]
    else:
        prot_label, prot_atom = row["acceptor_residue"], row["acceptor_atom"]
        lig_atom = row["donor_atom"]
    return prot_label, prot_atom, lig_atom, direction


def annotate(cmd, pose_obj: str, hbonds: list[dict], args) -> list[str]:
    """Draw one labelled distance object per hydrogen bond. Returns their names."""
    created: list[str] = []
    pose_num = re.match(r"^pose_(\d+)_", pose_obj).group(1)
    for index, row in enumerate(hbonds, 1):
        prot_label, prot_atom, lig_atom, direction = split_sides(row)
        match = PROTEIN_RESIDUE_PATTERN.search(prot_label)
        if not match:
            print(f"  warning: cannot parse protein residue {prot_label!r}", file=sys.stderr)
            continue
        resname, resseq = match.group(1), match.group(2)

        prot_sel = f"{pose_obj} and chain A and resi {resseq} and name {prot_atom}"
        lig_sel = f"{pose_obj} and chain B and name {lig_atom}"
        if cmd.count_atoms(prot_sel) != 1 or cmd.count_atoms(lig_sel) != 1:
            print(f"  warning: ambiguous selection for {pose_obj} {prot_label} {prot_atom}"
                  f"/{lig_atom}", file=sys.stderr)
            continue

        # The pose number keeps names unique: identical interactions recur across poses.
        name = (f"hb_{pose_num}_{index:02d}_{resname}{resseq}_{prot_atom}_{lig_atom}"
                f"_{row['d_DA']}A_{row['angle_DHA']}deg_{DONOR_TAGS.get(direction, 'X')}")
        cmd.distance(name, prot_sel, lig_sel)
        cmd.set("dash_color", DONOR_COLORS.get(direction, "yellow"), name)
        cmd.set("dash_width", args.dash_width, name)
        cmd.set("dash_gap", 0.35, name)
        created.append(name)

        if args.labels:
            text = (f"{resname}{resseq}:{prot_atom}-{lig_atom} "
                    f"{row['d_DA']}A/{row['angle_DHA']}deg {DONOR_TAGS.get(direction, '')}")
            cmd.label(prot_sel, f'"{text}"')
    return created


def build_session(threshold: int, by_placement: dict, args) -> int:
    import pymol2

    session = args.session
    if not session.is_file():
        print(f"error: session not found: {session}", file=sys.stderr)
        return 2

    qualifying = {
        placement: hbonds
        for placement, hbonds in by_placement.items()
        if len(hbonds) >= threshold
    }

    output = args.output_dir / f"hbonds_{threshold}plus_session.pse"

    with pymol2.PyMOL() as pymol:
        cmd = pymol.cmd
        cmd.load(str(session))

        stems = pose_objects(cmd)
        by_stem = {sanitize(placement): placement for placement in by_placement}

        kept: list[str] = []
        removed = 0
        for stem, pose_obj in sorted(stems.items()):
            placement = by_stem.get(stem)
            if placement is not None and placement in qualifying:
                kept.append(pose_obj)
                continue
            delete_object(cmd, pose_obj)
            delete_object(cmd, f"{pose_obj}_hbonds")
            delete_object(cmd, f"{pose_obj}_group")
            removed += 1

        if args.mute_original_dashes and not args.remove_original_dashes:
            for pose_obj in kept:
                old = f"{pose_obj}_hbonds"
                try:
                    cmd.set("dash_color", args.muted_color, old)
                    cmd.set("dash_width", 1.0, old)
                except Exception:
                    pass
        elif args.remove_original_dashes:
            for pose_obj in kept:
                delete_object(cmd, f"{pose_obj}_hbonds")

        if args.labels:
            cmd.set("label_size", args.label_size)
            cmd.set("label_color", args.label_color)
            cmd.set("label_outline_color", args.label_outline_color)
            cmd.set("label_position", (0.0, 0.0, 2.0))

        total_hbonds = 0
        for pose_obj in kept:
            stem = POSE_PATTERN.match(pose_obj).group(1)
            placement = by_stem.get(stem)
            if placement is None:
                continue
            hbonds = qualifying[placement]
            names = annotate(cmd, pose_obj, hbonds, args)
            total_hbonds += len(names)
            if names:
                cmd.group(f"{pose_obj}_group", " ".join(names))

        cmd.save(str(output))
        print(f"[threshold >= {threshold}] kept {len(kept)} poses, removed {removed}, "
              f"annotated {total_hbonds} H-bonds -> {output}")

    return 0


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--session", type=Path, required=True,
                        help="input PyMOL session to filter")
    parser.add_argument("--hbond-dir", type=Path, required=True,
                        help="directory holding hbond_details.tsv")
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="output directory (default: alongside the input session)")
    parser.add_argument("--min-hbonds", type=int, action="append", default=None,
                        help="threshold(s) to emit; repeat for several (default: 1 and 2)")
    parser.add_argument("--labels", dest="labels", action="store_true", default=True,
                        help="label the interacting atoms (default: on)")
    parser.add_argument("--no-labels", dest="labels", action="store_false",
                        help="do not add atom labels")
    parser.add_argument("--label-size", type=float, default=11.0)
    parser.add_argument("--label-color", default="black")
    parser.add_argument("--label-outline-color", default="white")
    parser.add_argument("--dash-width", type=float, default=3.0)
    parser.add_argument("--mute-original-dashes", dest="mute_original_dashes",
                        action="store_true", default=True,
                        help="grey out the original polar-contact dashes (default: on)")
    parser.add_argument("--keep-original-dashes", dest="mute_original_dashes",
                        action="store_false")
    parser.add_argument("--remove-original-dashes", action="store_true", default=False,
                        help="delete the original polar-contact dashes instead of muting")
    parser.add_argument("--muted-color", default="grey70")
    args = parser.parse_args(argv)
    if args.min_hbonds is None:
        args.min_hbonds = [1, 2]
    if args.output_dir is None:
        args.output_dir = args.session.parent
    return args


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        by_placement = load_hbonds(args.hbond_dir)
    except FileNotFoundError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    if not by_placement:
        print("error: no hydrogen bonds found in hbond_details.tsv", file=sys.stderr)
        return 2

    for threshold in sorted(set(args.min_hbonds)):
        status = build_session(threshold, by_placement, args)
        if status != 0:
            return status
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
