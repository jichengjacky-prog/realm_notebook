#!/usr/bin/env python3
"""Export the H-bond-checked placements as an ``*_ligands_to_investigate`` sheet.

The column layout follows the existing PTH2/NLRP1 selection sheets, e.g.
``pth2_-15ddg_0.25real_2hbonds_ligands_to_investigate.csv``::

    file,ddg,total_motifs,significant_motifs,real_motif_ratio,hbond_motif_count,
    hbond_motif_energy_sum,closest_autodock_recovery_rmsd,
    closest_autodock_recovery_ddg,strain_energy,total,ligand_name

Two extra columns are appended (``hbond_checked_count``,
``hbond_checked_residues``) because the filter here is the geometry-checked
hydrogen-bond count from ``check_hbonds_in_placements.py`` rather than the
motif-declared ``hbond_motif_count`` used by the older sheets.

Like those sheets, one row per ligand is kept: the placement with the lowest
ddG.  The autodock/strain columns do not exist in this project's pipeline, so
they carry the same placeholders the PTH2 sheet uses (100 / 0 / 0), and
``total`` is the plain sum of the score columns exactly as in that sheet.

Usage:
    python utils/export_hbond_ligands_xlsx.py \
        --hbond-dir output/snakemake_state4/placement_pdbs/hbond_check \
        --placement-dir output/snakemake_state4/placement_pdbs \
        --min-hbonds 1
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from xlsx_writer import write_xlsx  # noqa: E402

REFERENCE_COLUMNS = [
    "file", "ddg", "total_motifs", "significant_motifs", "real_motif_ratio",
    "hbond_motif_count", "hbond_motif_energy_sum",
    "closest_autodock_recovery_rmsd", "closest_autodock_recovery_ddg",
    "strain_energy", "total", "ligand_name",
]
EXTRA_COLUMNS = ["hbond_checked_count", "hbond_checked_residues"]

# Placeholders used by the PTH2 sheet for placements with no autodock/strain data.
AUTODOCK_RMSD_PLACEHOLDER = 100.0
AUTODOCK_DDG_PLACEHOLDER = 0.0
STRAIN_ENERGY_PLACEHOLDER = 0.0

SUM_COLUMNS = [
    "ddg", "total_motifs", "significant_motifs", "real_motif_ratio",
    "hbond_motif_count", "hbond_motif_energy_sum",
    "closest_autodock_recovery_rmsd", "closest_autodock_recovery_ddg",
    "strain_energy",
]


def to_float(value, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def load_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_rows(summary: list[dict], manifest: dict[str, dict], min_hbonds: int,
               placement_dir: Path) -> list[dict]:
    rows: list[dict] = []
    for record in summary:
        n_hbonds = int(to_float(record.get("n_hbonds")))
        if n_hbonds < min_hbonds:
            continue

        placement = record["placement"]
        manifest_row = manifest.get(placement, {})

        source = (manifest_row.get("source") or "").strip()
        file_path = source if source else str(placement_dir / f"{placement}.pdb")

        ligand_name = (manifest_row.get("ligand") or "").strip()
        if not ligand_name:
            # "PV-000489853257_118" -> "PV-000489853257"
            ligand_name = record.get("ligand_name", placement).rsplit("_", 1)[0]

        row = {
            "file": file_path,
            "ddg": to_float(record.get("ddg")),
            "total_motifs": to_float(record.get("total_motifs")),
            "significant_motifs": to_float(record.get("significant_motifs")),
            "real_motif_ratio": to_float(record.get("real_motif_ratio")),
            "hbond_motif_count": to_float(record.get("motif_hbond_count")),
            "hbond_motif_energy_sum": to_float(record.get("motif_hbond_energy_sum")),
            "closest_autodock_recovery_rmsd": AUTODOCK_RMSD_PLACEHOLDER,
            "closest_autodock_recovery_ddg": AUTODOCK_DDG_PLACEHOLDER,
            "strain_energy": STRAIN_ENERGY_PLACEHOLDER,
            "ligand_name": ligand_name,
            "hbond_checked_count": n_hbonds,
            "hbond_checked_residues": record.get("hbond_residues", ""),
            "anchor": record.get("anchor_residue_index", ""),
            "placement": placement,
        }
        row["total"] = sum(row[column] for column in SUM_COLUMNS)
        rows.append(row)

    # One row per ligand: keep the lowest ddG placement, then best ddG first.
    best: dict[str, dict] = {}
    for row in rows:
        current = best.get(row["ligand_name"])
        if current is None or row["ddg"] < current["ddg"]:
            best[row["ligand_name"]] = row
    return sorted(best.values(), key=lambda r: r["ddg"])


def format_value(column: str, value):
    if value is None or value == "":
        return ""
    if column in ("file", "ligand_name", "hbond_checked_residues", "anchor"):
        return value
    if column in ("hbond_motif_count", "hbond_checked_count"):
        return int(round(float(value)))
    if column in ("total_motifs", "significant_motifs",
                  "closest_autodock_recovery_rmsd", "closest_autodock_recovery_ddg",
                  "strain_energy"):
        return float(value)
    return round(float(value), 6)


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--hbond-dir", type=Path, required=True,
                        help="directory holding hbond_summary.tsv")
    parser.add_argument("--placement-dir", type=Path, required=True,
                        help="directory holding manifest.tsv and the placement PDBs")
    parser.add_argument("--manifest", type=Path, default=None,
                        help="manifest TSV (default: <placement-dir>/manifest.tsv)")
    parser.add_argument("--output", type=Path, default=None,
                        help="output .xlsx path")
    parser.add_argument("--min-hbonds", type=int, default=1,
                        help="minimum checked H-bond count (default: 1)")
    parser.add_argument("--ddg-cutoff", type=float, default=-19.5,
                        help="ddG cutoff used in the file name (default: -19.5)")
    parser.add_argument("--real-cutoff", type=float, default=0.25,
                        help="real motif ratio used in the file name (default: 0.25)")
    parser.add_argument("--sheet-name", default="ligands_to_investigate")
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)

    summary_path = args.hbond_dir / "hbond_summary.tsv"
    if not summary_path.is_file():
        print(f"error: missing {summary_path}", file=sys.stderr)
        return 2

    manifest_path = args.manifest or args.placement_dir / "manifest.tsv"
    manifest = {row["placement"]: row
                for row in load_tsv(manifest_path)} if manifest_path.is_file() else {}

    rows = build_rows(load_tsv(summary_path), manifest, args.min_hbonds,
                      args.placement_dir)
    if not rows:
        print(f"error: no placements with >= {args.min_hbonds} checked H-bond(s)",
              file=sys.stderr)
        return 2

    output = args.output or (
        args.hbond_dir
        / f"orexin_state4_{args.ddg_cutoff:g}ddg_{args.real_cutoff:g}real_"
          f"{args.min_hbonds}hbonds_ligands_to_investigate.xlsx"
    )

    columns = REFERENCE_COLUMNS + EXTRA_COLUMNS
    table = [[format_value(column, row[column]) for column in columns] for row in rows]
    widths = [70, 10, 13, 19, 17, 17, 23, 30, 30, 13, 12, 20, 20, 40]
    write_xlsx(output, columns, table, sheet_name=args.sheet_name, widths=widths)

    print(f"wrote {output}")
    print(f"  placements passing >= {args.min_hbonds} checked H-bond(s): "
          f"{sum(1 for _ in rows)} ligands after lowest-ddG reduction")
    print(f"  columns: {', '.join(columns)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
