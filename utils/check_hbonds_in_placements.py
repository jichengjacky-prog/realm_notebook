#!/usr/bin/env python3
"""Check intermolecular hydrogen bonds in Rosetta placement PDB files.

The placement PDBs written by ``ligand_discovery_search`` carry hydrogens, so
hydrogen bonds can be detected geometrically instead of relying on the
``Hbond_score`` values recorded in the motif comments (those describe the
library motif, not the final pose).

Protein is expected on chain A and the ligand on chain B, which is what the
placements in ``output/snakemake_state4/placement_pdbs`` contain.  A hydrogen
bond is reported when::

    d(D...A) <= --max-da   (default 3.5 A)
    d(H...A) <= --max-ha   (default 2.5 A)
    angle(D-H...A) >= --min-angle   (default 120 deg)

Usage:
    python utils/check_hbonds_in_placements.py output/snakemake_state4/placement_pdbs
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

TWO_LETTER_ELEMENTS = {
    "CL", "BR", "NA", "MG", "ZN", "FE", "CA", "MN", "SE", "SI", "CU", "NI", "CO",
}
POLAR_ELEMENTS = {"N", "O"}


# ── PDB parsing ────────────────────────────────────────────────────────────

class Atom:
    __slots__ = ("serial", "name", "resname", "chain", "resseq", "icode",
                 "x", "y", "z", "element", "is_hetero")

    def __init__(self, serial, name, resname, chain, resseq, icode,
                 x, y, z, element, is_hetero):
        self.serial = serial
        self.name = name
        self.resname = resname
        self.chain = chain
        self.resseq = resseq
        self.icode = icode
        self.x = x
        self.y = y
        self.z = z
        self.element = element
        self.is_hetero = is_hetero

    @property
    def residue_key(self) -> tuple[str, str, str, str]:
        return (self.chain, self.resseq, self.icode, self.resname)

    @property
    def residue_label(self) -> str:
        return f"{self.chain}:{self.resname}{self.resseq}{self.icode}"

    @property
    def atom_label(self) -> str:
        return self.name


def guess_element(atom_name: str) -> str:
    match = re.match(r"^\d*([A-Za-z]{1,2})", atom_name.strip())
    if not match:
        return ""
    candidate = match.group(1)
    if len(candidate) == 2 and candidate.upper() in TWO_LETTER_ELEMENTS:
        return candidate.capitalize()
    return candidate[0].upper()


def distance(a: Atom, b: Atom) -> float:
    return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)


def angle_deg(a: Atom, vertex: Atom, c: Atom) -> float:
    """Angle a-vertex-c in degrees."""
    v1 = (a.x - vertex.x, a.y - vertex.y, a.z - vertex.z)
    v2 = (c.x - vertex.x, c.y - vertex.y, c.z - vertex.z)
    n1 = math.sqrt(sum(v * v for v in v1))
    n2 = math.sqrt(sum(v * v for v in v2))
    if n1 == 0.0 or n2 == 0.0:
        return 0.0
    cos = sum(p * q for p, q in zip(v1, v2)) / (n1 * n2)
    cos = max(-1.0, min(1.0, cos))
    return math.degrees(math.acos(cos))


def parse_pdb(path: Path) -> tuple[list[Atom], dict]:
    """Return (atoms, metadata) for one placement PDB."""
    atoms: list[Atom] = []
    meta: dict = {}
    in_comments = False

    with path.open(errors="replace") as handle:
        for line in handle:
            record = line[0:6].strip()
            if record in ("ATOM", "HETATM"):
                if len(line) < 54:
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                element = line[76:78].strip() if len(line) >= 78 else ""
                if not element:
                    element = guess_element(line[12:16])
                atoms.append(
                    Atom(
                        serial=line[6:11].strip(),
                        name=line[12:16].strip(),
                        resname=line[17:20].strip(),
                        chain=line[21].strip() or "_",
                        resseq=line[22:26].strip(),
                        icode=line[26].strip(),
                        x=x, y=y, z=z,
                        element=element,
                        is_hetero=(record == "HETATM"),
                    )
                )
                continue

            if line.startswith("##Begin comments##"):
                in_comments = True
                continue
            if line.startswith("##End comments##"):
                in_comments = False
                continue
            if not in_comments:
                continue

            _parse_comment_line(line.rstrip("\n"), meta)

    return atoms, meta


def _parse_comment_line(line: str, meta: dict) -> None:
    if line.startswith("Scoring: Post-HighResDock system ddG:"):
        meta["ddg"] = _to_float(line.split(":")[-1])
    elif line.startswith("Placement: Anchor residue index:"):
        meta["anchor_residue_index"] = line.split(":")[-1].strip()
    elif line.startswith("Placement: Anchor residue type:"):
        meta["anchor_residue_type"] = line.split(":")[-1].strip()
    elif line.startswith("Placement: Ligand name:"):
        meta["ligand_name"] = line.split(":")[-1].strip()
    elif line.startswith("Placement motifs: Real motif ratio:"):
        meta["real_motif_ratio"] = _to_float(line.split(":")[-1])
    elif line.startswith("Placement motifs: Total motifs made:"):
        meta["total_motifs"] = _to_float(line.split(":")[-1])
    elif line.startswith(
        "Placement motifs: Motifs made against significant residues count:"
    ):
        meta["significant_motifs"] = _to_float(line.split(":")[-1])
    elif line.startswith("Placement motifs: Motifs made against significant residues:"):
        residues = line.split(":", 2)[2]
        meta["significant_residues"] = [
            item.strip() for item in residues.split(",") if item.strip()
        ]
    elif ": Placement motif " in line:
        score_text = line.rsplit(":", 1)[-1].strip()
        score = _to_float(score_text)
        if score is not None:
            meta.setdefault("motif_hbond_scores", []).append(score)


def _to_float(text: str) -> float | None:
    try:
        return float(text.strip())
    except (TypeError, ValueError):
        return None


# ── hydrogen-bond detection ────────────────────────────────────────────────

def find_donors(atoms: list[Atom]) -> list[tuple[Atom, Atom]]:
    """Pair every polar hydrogen with the N/O it is bonded to."""
    by_residue: dict[tuple, list[Atom]] = defaultdict(list)
    for atom in atoms:
        by_residue[atom.residue_key].append(atom)

    donors: list[tuple[Atom, Atom]] = []
    for residue_atoms in by_residue.values():
        heavy = [a for a in residue_atoms if a.element != "H"]
        for hydrogen in residue_atoms:
            if hydrogen.element != "H":
                continue
            if not heavy:
                continue
            parent = min(heavy, key=lambda h: distance(h, hydrogen))
            if parent.element in POLAR_ELEMENTS and distance(parent, hydrogen) <= 1.4:
                donors.append((parent, hydrogen))
    return donors


def detect_hbonds(
    protein: list[Atom],
    ligand: list[Atom],
    max_da: float,
    max_ha: float,
    min_angle: float,
    candidates: list[tuple[float, float]] | None = None,
) -> list[dict]:
    """Return all protein<->ligand hydrogen bonds.

    Every donor-acceptor pair within ``max_da`` is appended to ``candidates`` as
    ``(d_HA, angle_DHA)`` so callers can inspect threshold sensitivity.
    """
    prot_acceptors = [a for a in protein if a.element in POLAR_ELEMENTS]
    lig_acceptors = [a for a in ligand if a.element in POLAR_ELEMENTS]

    hits: list[dict] = []

    def scan(donor_side_name, donor_side, acceptors):
        for donor_heavy, hydrogen in find_donors(donor_side):
            for acceptor in acceptors:
                if acceptor.residue_key == donor_heavy.residue_key:
                    continue
                d_da = distance(donor_heavy, acceptor)
                if d_da > max_da:
                    continue
                d_ha = distance(hydrogen, acceptor)
                theta = angle_deg(donor_heavy, hydrogen, acceptor)
                if candidates is not None:
                    candidates.append((d_ha, theta))
                if d_ha > max_ha or theta < min_angle:
                    continue
                hits.append(
                    {
                        "direction": donor_side_name,
                        "donor": donor_heavy,
                        "hydrogen": hydrogen,
                        "acceptor": acceptor,
                        "d_da": d_da,
                        "d_ha": d_ha,
                        "angle": theta,
                    }
                )

    scan("protein_donor", protein, lig_acceptors)
    scan("ligand_donor", ligand, prot_acceptors)
    return hits


def count_polar_contacts(protein: list[Atom], ligand: list[Atom], cutoff: float) -> int:
    """Count N/O ... N/O pairs within cutoff, ignoring hydrogen geometry."""
    protein_polar = [a for a in protein if a.element in POLAR_ELEMENTS]
    ligand_polar = [a for a in ligand if a.element in POLAR_ELEMENTS]
    return sum(
        1
        for p in protein_polar
        for l in ligand_polar
        if distance(p, l) <= cutoff
    )


# ── driving ────────────────────────────────────────────────────────────────

def load_manifest(path: Path | None) -> dict[str, dict]:
    if path is None or not path.is_file():
        return {}
    rows: dict[str, dict] = {}
    with path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            if not line.strip():
                continue
            values = line.rstrip("\n").split("\t")
            row = dict(zip(header, values))
            stem = Path(row.get("placement", "")).name
            if stem:
                rows[stem] = row
    return rows


def analyse(args: argparse.Namespace) -> int:
    placement_dir: Path = args.placement_dir
    if not placement_dir.is_dir():
        print(f"error: not a directory: {placement_dir}", file=sys.stderr)
        return 2

    pdb_files = sorted(p for p in placement_dir.glob("*.pdb") if p.name != "skeleton.pdb")
    if args.limit:
        pdb_files = pdb_files[: args.limit]
    if not pdb_files:
        print(f"error: no placement PDBs in {placement_dir}", file=sys.stderr)
        return 2

    manifest = load_manifest(args.manifest or placement_dir / "manifest.tsv")

    output_dir: Path = args.output_dir or placement_dir / "hbond_check"
    output_dir.mkdir(parents=True, exist_ok=True)

    detail_rows: list[dict] = []
    summary_rows: list[dict] = []
    residue_counter: Counter = Counter()
    residue_placements: dict[str, set] = defaultdict(set)
    all_candidates: list[tuple[float, float]] = []
    skipped: list[str] = []

    for path in pdb_files:
        atoms, meta = parse_pdb(path)
        protein = [a for a in atoms if not a.is_hetero]
        ligand = [a for a in atoms if a.is_hetero]

        if not protein or not ligand:
            skipped.append(path.name)
            continue

        hits = detect_hbonds(
            protein, ligand, args.max_da, args.max_ha, args.min_angle,
            candidates=all_candidates,
        )
        contacts = count_polar_contacts(protein, ligand, args.max_da)

        anchor = meta.get("anchor_residue_index", "")
        significant = meta.get("significant_residues", [])
        anchor_label = str(anchor).strip()
        significant_set = {str(s).strip() for s in significant}

        hbond_residues: list[str] = []
        anchor_hit = False
        significant_hits: list[str] = []
        for hit in hits:
            donor = hit["donor"]
            acceptor = hit["acceptor"]
            if hit["direction"] == "protein_donor":
                prot_atom = donor
            else:
                prot_atom = acceptor
            label = prot_atom.residue_label
            hbond_residues.append(label)
            residue_counter[label] += 1
            residue_placements[label].add(path.name)
            if anchor_label and prot_atom.resseq == anchor_label:
                anchor_hit = True
            if prot_atom.resseq in significant_set:
                significant_hits.append(prot_atom.resseq)

            detail_rows.append(
                {
                    "placement": path.stem,
                    "direction": hit["direction"],
                    "donor_residue": donor.residue_label,
                    "donor_atom": donor.atom_label,
                    "acceptor_residue": acceptor.residue_label,
                    "acceptor_atom": acceptor.atom_label,
                    "d_DA": f"{hit['d_da']:.2f}",
                    "d_HA": f"{hit['d_ha']:.2f}",
                    "angle_DHA": f"{hit['angle']:.1f}",
                }
            )

        manifest_row = manifest.get(path.stem, {})
        ligand_name = meta.get("ligand_name", manifest_row.get("ligand", path.stem))
        motif_hbonds = meta.get("motif_hbond_scores", [])
        motif_hbond_nonzero = sum(1 for s in motif_hbonds if s != 0.0)
        n_prot_donor = sum(1 for h in hits if h["direction"] == "protein_donor")
        n_lig_donor = sum(1 for h in hits if h["direction"] == "ligand_donor")

        summary_rows.append(
            {
                "placement": path.stem,
                "ligand_name": ligand_name,
                "anchor_residue_index": anchor,
                "anchor_residue_type": meta.get("anchor_residue_type", ""),
                "batch_id": manifest_row.get("batch_id", ""),
                "top_rank": manifest_row.get("top_rank", ""),
                "whole_score": manifest_row.get("score", ""),
                "ddg": _fmt(meta.get("ddg")),
                "real_motif_ratio": _fmt(meta.get("real_motif_ratio")),
                "total_motifs": _fmt(meta.get("total_motifs")),
                "significant_motifs": _fmt(meta.get("significant_motifs")),
                "motif_hbond_energy_sum": f"{sum(motif_hbonds):.6f}",
                "significant_residues": ",".join(str(s) for s in significant),
                "motif_hbond_count": motif_hbond_nonzero,
                "n_hbonds": len(hits),
                "n_protein_donor": n_prot_donor,
                "n_ligand_donor": n_lig_donor,
                "n_polar_contacts": contacts,
                "n_hbond_residues": len(set(hbond_residues)),
                "hbond_residues": ";".join(sorted(set(hbond_residues), key=_residue_sort_key)),
                "anchor_hbond": int(anchor_hit),
                "significant_residue_hbonds": ";".join(sorted(set(significant_hits), key=int)),
                "min_d_DA": f"{min((h['d_da'] for h in hits), default=float('nan')):.2f}"
                if hits else "",
            }
        )

    _write_tsv(output_dir / "hbond_details.tsv", DETAIL_COLUMNS, detail_rows)
    _write_tsv(output_dir / "hbond_summary.tsv", SUMMARY_COLUMNS, summary_rows)
    _write_residue_table(output_dir / "hbond_by_receptor_residue.tsv",
                         residue_counter, residue_placements)
    _write_report(output_dir / "hbond_report.md", summary_rows, residue_counter,
                  residue_placements, all_candidates, skipped, args)

    _print_report(summary_rows, residue_counter, output_dir, skipped, args)
    return 0


def _write_report(path, summary_rows, residue_counter, residue_placements,
                  candidates, skipped, args) -> None:
    total = len(summary_rows)
    with_hbond = sum(1 for r in summary_rows if r["n_hbonds"] > 0)
    counts = [r["n_hbonds"] for r in summary_rows]
    distribution = Counter(counts)

    lines: list[str] = []
    lines.append("# Hydrogen-bond check: ligand vs. receptor\n")
    lines.append(f"Criteria: `d(D...A) <= {args.max_da} A`, "
                 f"`d(H...A) <= {args.max_ha} A`, "
                 f"`angle(D-H...A) >= {args.min_angle} deg`\n")
    lines.append(f"- Placements analysed: **{total}**")
    if skipped:
        lines.append(f"- Skipped (no protein or no ligand): {len(skipped)}")
    lines.append(f"- Placements with at least one H-bond: **{with_hbond}** "
                 f"({100.0 * with_hbond / total:.1f}%)" if total else "")
    if counts:
        lines.append(f"- H-bonds per placement: min {min(counts)}, "
                     f"median {sorted(counts)[len(counts) // 2]}, "
                     f"max {max(counts)}, mean {sum(counts) / len(counts):.2f}")
        lines.append(f"- Total H-bonds: **{sum(counts)}**")
    lines.append(f"- Placements where the anchor residue H-bonds the ligand: "
                 f"{sum(1 for r in summary_rows if r['anchor_hbond'])}")
    lines.append(f"- Placements with an H-bond to a significant residue: "
                 f"{sum(1 for r in summary_rows if r['significant_residue_hbonds'])}")
    lines.append("")

    lines.append("## Distribution of H-bonds per placement\n")
    lines.append("| H-bonds | placements |")
    lines.append("| --- | --- |")
    for value in sorted(distribution):
        lines.append(f"| {value} | {distribution[value]} |")
    lines.append("")

    lines.append("## Receptor residues forming H-bonds\n")
    lines.append("| residue | H-bonds | placements |")
    lines.append("| --- | --- | --- |")
    for label, count in sorted(residue_counter.items(), key=lambda kv: -kv[1]):
        lines.append(f"| {label} | {count} | {len(residue_placements[label])} |")
    lines.append("")

    lines.append("## Threshold sensitivity\n")
    lines.append("All donor-acceptor pairs within the D...A cutoff, by "
                 "H...A distance and D-H...A angle.\n")
    lines.append("| H...A <= | angle >= 90 | >= 120 | >= 140 | >= 150 |")
    lines.append("| --- | --- | --- | --- | --- |")
    for hc in (2.2, 2.5, 2.8, 3.0, 3.5):
        cells = [
            str(sum(1 for x, y in candidates if x <= hc and y >= ac))
            for ac in (90, 120, 140, 150)
        ]
        lines.append(f"| {hc} | " + " | ".join(cells) + " |")
    lines.append("")

    lines.append("## Placements with the most H-bonds\n")
    lines.append("| H-bonds | ddG | anchor | placement | residues |")
    lines.append("| --- | --- | --- | --- | --- |")
    for row in sorted(summary_rows, key=lambda r: -r["n_hbonds"])[:20]:
        lines.append(
            f"| {row['n_hbonds']} | {row['ddg']} | {row['anchor_residue_index']} | "
            f"{row['placement']} | {row['hbond_residues']} |"
        )
    lines.append("")

    path.write_text("\n".join(lines) + "\n")
    print(f"wrote {path}", flush=True)


def _residue_sort_key(label: str):
    match = re.search(r":([A-Za-z]{3})(\d+)", label)
    if match:
        return (int(match.group(2)), label)
    return (10**9, label)


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


DETAIL_COLUMNS = [
    "placement", "direction", "donor_residue", "donor_atom",
    "acceptor_residue", "acceptor_atom", "d_DA", "d_HA", "angle_DHA",
]

SUMMARY_COLUMNS = [
    "placement", "ligand_name", "anchor_residue_index", "anchor_residue_type",
    "batch_id", "top_rank", "whole_score", "ddg", "real_motif_ratio",
    "total_motifs", "significant_motifs", "motif_hbond_energy_sum",
    "significant_residues", "motif_hbond_count", "n_hbonds", "n_protein_donor",
    "n_ligand_donor", "n_polar_contacts", "n_hbond_residues", "hbond_residues",
    "anchor_hbond", "significant_residue_hbonds", "min_d_DA",
]


def _write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")
    print(f"wrote {path} ({len(rows)} rows)", flush=True)


def _write_residue_table(path: Path, counter: Counter, placements: dict) -> None:
    with path.open("w") as handle:
        handle.write("protein_residue\tn_hbonds\tn_placements\n")
        for label, count in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0])):
            handle.write(f"{label}\t{count}\t{len(placements[label])}\n")
    print(f"wrote {path} ({len(counter)} residues)", flush=True)


def _print_report(summary_rows, residue_counter, output_dir, skipped, args) -> None:
    total = len(summary_rows)
    with_hbond = sum(1 for r in summary_rows if r["n_hbonds"] > 0)
    print()
    print("=" * 72)
    print("Hydrogen-bond check (ligand <-> protein)")
    print("=" * 72)
    print(f"criteria: d(D..A) <= {args.max_da} A, d(H..A) <= {args.max_ha} A, "
          f"angle(D-H..A) >= {args.min_angle} deg")
    print(f"placements analysed : {total}")
    if skipped:
        print(f"skipped (no ligand or no protein): {len(skipped)}")
    print(f"placements with >=1 H-bond: {with_hbond} "
          f"({100.0 * with_hbond / total:.1f}%)" if total else "")
    counts = [r["n_hbonds"] for r in summary_rows]
    if counts:
        print(f"H-bonds per placement: min={min(counts)} "
              f"median={sorted(counts)[len(counts) // 2]} max={max(counts)} "
              f"mean={sum(counts) / len(counts):.2f}")
    print(f"total H-bonds: {sum(counts)}")
    print(f"placements with a polar contact (<= {args.max_da} A): "
          f"{sum(1 for r in summary_rows if r['n_polar_contacts'] > 0)}")
    print(f"placements whose anchor residue H-bonds the ligand: "
          f"{sum(1 for r in summary_rows if r['anchor_hbond'])}")
    print(f"placements with a significant-residue H-bond: "
          f"{sum(1 for r in summary_rows if r['significant_residue_hbonds'])}")
    print()
    print("Top receptor residues by H-bond count:")
    for label, count in sorted(residue_counter.items(), key=lambda kv: -kv[1])[:15]:
        print(f"  {label:<12} {count:>5} H-bonds")
    print(f"\noutputs in {output_dir}")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("placement_dir", type=Path,
                        help="directory containing placement PDBs")
    parser.add_argument("--manifest", type=Path,
                        help="manifest TSV to join (default: <placement_dir>/manifest.tsv)")
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="output directory (default: <placement_dir>/hbond_check)")
    parser.add_argument("--max-da", type=float, default=3.5,
                        help="donor-acceptor distance cutoff in A (default: 3.5)")
    parser.add_argument("--max-ha", type=float, default=2.5,
                        help="hydrogen-acceptor distance cutoff in A (default: 2.5)")
    parser.add_argument("--min-angle", type=float, default=120.0,
                        help="minimum D-H...A angle in degrees (default: 120)")
    parser.add_argument("--limit", type=int, default=0,
                        help="only analyse the first N PDBs (debugging)")
    return parser.parse_args(argv)


def main(argv=None) -> int:
    return analyse(parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
