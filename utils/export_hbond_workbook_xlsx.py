#!/usr/bin/env python3
"""Export the H-bond-checked placements as a multi-sheet review workbook.

Mirrors the layout of ``pth2_-15ddg_0.25real_2hbonds_ligands_to_investigate.xlsx``:
a ``raw (backup DO NOT EDIT)`` sheet holding the unfiltered score table, an
``anchor identified`` sheet, per-anchor ``res<N> sorted backup`` sheets, and
per-anchor ``res<N> All Thoughts`` review sheets carrying the
``Does <reviewer> Like?`` / ``Comments`` column pairs, plus a ``Drugs To Order``
ordering sheet with a ``cp`` column.

Columns that exist in the PTH2 workbook but have no source in this project are
kept (so the layout matches) and left blank: ``smiles`` and ``cLogp``.  The
autodock/strain columns carry the same placeholders the PTH2 sheet uses.

Usage:
    python utils/export_hbond_workbook_xlsx.py \
        --hbond-dir output/snakemake_state4/placement_pdbs/hbond_check \
        --placement-dir output/snakemake_state4/placement_pdbs \
        --min-hbonds 1
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from export_hbond_ligands_xlsx import (  # noqa: E402
    EXTRA_COLUMNS, REFERENCE_COLUMNS, build_rows, format_value, load_tsv,
)
from xlsx_writer import write_workbook  # noqa: E402

REVIEWERS = ["Ari", "Summer", "Mary Shay"]

SCORE_COLUMNS = [
    "ddg", "total_motifs", "significant_motifs", "real_motif_ratio",
    "hbond_motif_count", "hbond_motif_energy_sum",
    "closest_autodock_recovery_rmsd", "closest_autodock_recovery_ddg",
    "strain_energy", "total",
]

RAW_COLUMNS = REFERENCE_COLUMNS + EXTRA_COLUMNS
# PTH2's "anchor identified" puts anchor straight after file.
ANCHOR_COLUMNS = ["file", "anchor"] + [c for c in RAW_COLUMNS if c != "file"]
THOUGHTS_COLUMNS = (
    ["file", "ligand_name"]
    + [item for name in REVIEWERS
       for item in (f"Does {name} Like?", "Comments")]
    + ["anchor"] + SCORE_COLUMNS + EXTRA_COLUMNS
)
# PTH2's ordering sheet: cp command, source file, destination dir, then details.
# It carries only the Ari/Summer reviewers plus the final decision column.
ORDER_HEADER = (
    ["", "file", "", "ligand_name", "smiles"]
    + ["Does Ari Like?", "Comments", "Does Summer Like?", "Comments"]
    + ["Final Thoughts/Selection?", "Comments", "cLogp", "anchor"]
    + SCORE_COLUMNS
)

WIDTHS = {
    "file": 78, "anchor": 8, "ligand_name": 18, "": 6,
    "hbond_checked_residues": 34, "Comments": 34, "smiles": 40, "cLogp": 8,
}


def widths_for(columns: list[str]) -> list[float]:
    out = []
    for column in columns:
        if column in WIDTHS:
            out.append(WIDTHS[column])
        elif column.endswith("Like?") or column.startswith("Final Thoughts"):
            out.append(14)
        elif column in ("real_motif_ratio", "hbond_motif_energy_sum"):
            out.append(17)
        elif column in ("closest_autodock_recovery_rmsd",
                        "closest_autodock_recovery_ddg"):
            out.append(24)
        elif column in ("total_motifs", "significant_motifs", "strain_energy"):
            out.append(12)
        else:
            out.append(12)
    return out


def table(columns: list[str], rows: list[dict]) -> list[list]:
    # Reviewer columns have no source data yet, so missing keys render blank.
    return [[format_value(c, r.get(c, "")) for c in columns] for r in rows]


def order_table(rows: list[dict]) -> list[list]:
    """Drugs To Order rows: cp marker, source file, blank destination, ... ."""
    out = []
    for row in rows:
        line = ["cp", format_value("file", row["file"]), ""]
        line.append(format_value("ligand_name", row["ligand_name"]))
        line.append("")                      # smiles (no source in this project)
        line += ["", "", "", ""]             # Ari / Summer review + comments
        line += ["", "", ""]                 # final selection, comments, cLogp
        line.append(format_value("anchor", row["anchor"]))
        line += [format_value(c, row[c]) for c in SCORE_COLUMNS]
        out.append(line)
    return out


def build_sheets(rows: list[dict]) -> list[dict]:
    sheets: list[dict] = []

    sheets.append({
        "name": "Drugs To Order",
        "header": ORDER_HEADER,
        "rows": order_table(rows),
        "widths": widths_for(ORDER_HEADER),
    })

    by_anchor: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_anchor[str(row.get("anchor", "")).strip() or "unknown"].append(row)

    def anchor_key(value: str):
        return (0, int(value)) if value.isdigit() else (1, 0)

    for anchor in sorted(by_anchor, key=anchor_key):
        subset = by_anchor[anchor]
        sheets.append({
            "name": f"res{anchor} All Thoughts",
            "header": THOUGHTS_COLUMNS,
            "rows": table(THOUGHTS_COLUMNS, subset),
            "widths": widths_for(THOUGHTS_COLUMNS),
        })
    for anchor in sorted(by_anchor, key=anchor_key):
        subset = by_anchor[anchor]
        sheets.append({
            "name": f"res{anchor} sorted backup",
            "header": ANCHOR_COLUMNS,
            "rows": table(ANCHOR_COLUMNS, subset),
            "widths": widths_for(ANCHOR_COLUMNS),
        })

    sheets.append({
        "name": "anchor identified",
        "header": ANCHOR_COLUMNS,
        "rows": table(ANCHOR_COLUMNS, rows),
        "widths": widths_for(ANCHOR_COLUMNS),
    })
    sheets.append({
        "name": "raw (backup DO NOT EDIT)",
        "header": RAW_COLUMNS,
        "rows": table(RAW_COLUMNS, rows),
        "widths": widths_for(RAW_COLUMNS),
    })
    return sheets


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--hbond-dir", type=Path, required=True,
                        help="directory holding hbond_summary.tsv")
    parser.add_argument("--placement-dir", type=Path, required=True,
                        help="directory holding manifest.tsv and the placement PDBs")
    parser.add_argument("--manifest", type=Path, default=None)
    parser.add_argument("--output", type=Path, default=None,
                        help="output .xlsx path")
    parser.add_argument("--min-hbonds", type=int, default=1)
    parser.add_argument("--ddg-cutoff", type=float, default=-19.5)
    parser.add_argument("--real-cutoff", type=float, default=0.25)
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)

    summary_path = args.hbond_dir / "hbond_summary.tsv"
    if not summary_path.is_file():
        print(f"error: missing {summary_path}", file=sys.stderr)
        return 2
    manifest_path = args.manifest or args.placement_dir / "manifest.tsv"
    manifest = {r["placement"]: r for r in load_tsv(manifest_path)} \
        if manifest_path.is_file() else {}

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
    sheets = build_sheets(rows)
    write_workbook(output, sheets)

    print(f"wrote {output}")
    print(f"  {len(rows)} ligands across "
          f"{len({r['anchor'] for r in rows})} anchors")
    print(f"  {len(sheets)} sheets: {', '.join(s['name'] for s in sheets)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
