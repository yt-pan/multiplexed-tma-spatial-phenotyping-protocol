#!/usr/bin/env python3
"""Step 09: prepare CELESTA-ready imaging table and marker report."""

import argparse
import json
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


ID_CANDIDATES = ["unique_cell_id", "cell_id"]
COORD_CANDIDATES = [("centroid_y", "centroid_x"), ("Y", "X"), ("y", "x")]
SIGNATURE_METADATA_COLS = {"Cell_type", "Lineage_level", "cell_type", "lineage_level"}


def parse_args():
    p = argparse.ArgumentParser(
        description="Prepare CELESTA imaging input from a selected single-cell feature table.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--singlecell_csv", required=True, help="Selected Step 07 or Step 08 single-cell table.")
    p.add_argument("--signature_matrix", required=True, help="CELESTA marker signature matrix CSV.")
    p.add_argument("--output_dir", required=True, help="Step 09 output directory.")
    p.add_argument("--marker_columns", default=None, help="Optional comma-separated marker columns. Default: signature markers present in table.")
    p.add_argument("--cell_id_col", default=None, help="Cell identifier column. Default: unique_cell_id if available, else cell_id.")
    p.add_argument("--prefix", default="celesta", help="Output prefix.")
    p.add_argument("--fill_missing", type=float, default=0.0, help="Value used for missing marker measurements.")
    return p.parse_args()


def pick_cell_id_col(df, requested):
    if requested:
        if requested not in df.columns:
            raise ValueError(f"Requested cell id column not found: {requested}")
        return requested
    for col in ID_CANDIDATES:
        if col in df.columns:
            return col
    raise ValueError("No cell identifier column found.")


def pick_coords(df):
    for y, x in COORD_CANDIDATES:
        if y in df.columns and x in df.columns:
            return y, x
    return None, None


def main():
    args = parse_args()
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    cells = pd.read_csv(args.singlecell_csv)
    sig = pd.read_csv(args.signature_matrix)
    sig_markers = [c for c in sig.columns if c not in SIGNATURE_METADATA_COLS]
    if args.marker_columns:
        markers = [x.strip() for x in args.marker_columns.split(",") if x.strip()]
    else:
        markers = [m for m in sig_markers if m in cells.columns]
    missing_in_cells = [m for m in sig_markers if m not in cells.columns]
    extra_in_cells = [m for m in cells.columns if m in sig_markers and m not in markers]
    if not markers:
        raise ValueError("No CELESTA signature markers are present in the single-cell table.")
    cell_id_col = pick_cell_id_col(cells, args.cell_id_col)
    y_col, x_col = pick_coords(cells)
    imaging = pd.DataFrame(index=cells[cell_id_col].astype(str))
    if y_col and x_col:
        imaging["Y"] = cells[y_col].values
        imaging["X"] = cells[x_col].values
    for marker in markers:
        imaging[marker] = pd.to_numeric(cells[marker], errors="coerce").fillna(args.fill_missing).values
    imaging.index.name = ""
    imaging.to_csv(out / f"{args.prefix}_input.csv")
    sig.to_csv(out / f"{args.prefix}_signature_matrix.csv", index=False)
    report = pd.DataFrame(
        {
            "marker": sig_markers,
            "present_in_singlecell_table": [m in cells.columns for m in sig_markers],
            "included_in_celesta_input": [m in markers for m in sig_markers],
        }
    )
    report.to_csv(out / "marker_match_report.csv", index=False)
    qc = out / "qc"
    qc.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(max(7, len(report) * 0.35), 3.5), dpi=180)
    colors = ["0.25" if inc else "0.75" for inc in report["included_in_celesta_input"]]
    ax.bar(range(len(report)), report["present_in_singlecell_table"].astype(int), color=colors)
    ax.set_xticks(range(len(report)))
    ax.set_xticklabels(report["marker"], rotation=60, ha="right")
    ax.set_ylim(0, 1.2)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["missing", "present"])
    ax.set_title("CELESTA marker availability")
    fig.tight_layout()
    fig.savefig(qc / "marker_match_report.png")
    plt.close(fig)
    summary = {
        "singlecell_csv": str(Path(args.singlecell_csv).resolve()),
        "signature_matrix": str(Path(args.signature_matrix).resolve()),
        "cell_id_col": cell_id_col,
        "coordinate_columns": [y_col, x_col] if y_col and x_col else None,
        "cells": int(len(imaging)),
        "markers_in_signature": len(sig_markers),
        "markers_included": markers,
        "signature_markers_missing_in_cells": missing_in_cells,
        "signature_markers_present_but_not_included": extra_in_cells,
        "fill_missing": args.fill_missing,
    }
    (out / "step09_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()
