#!/usr/bin/env python3
"""Step 09: prepare CELESTA-ready imaging table and marker report."""

import argparse
import json
from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


ID_CANDIDATES = ["unique_cell_id", "cell_id"]
COORD_CANDIDATES = [("centroid_y", "centroid_x"), ("Y", "X"), ("y", "x")]
SIGNATURE_METADATA_COLS = {"Cell_type", "Lineage_level", "cell_type", "lineage_level"}


def marker_units(frame,mode):
    if mode not in ('raw','p99'):raise ValueError(mode)
    x=frame.to_numpy(dtype=float)
    if not np.isfinite(x).all() or len(x)==0:raise ValueError('Require finite marker values and a nonempty field')
    if mode=='raw':return frame.copy(),{c:1.0 for c in frame.columns}
    q=np.quantile(x,0.99,axis=0,method='linear')
    if np.any(~np.isfinite(q)) or np.any(q<=0):
        bad=frame.columns[(~np.isfinite(q))|(q<=0)].tolist()
        raise ValueError(f'Nonpositive or nonfinite 99th percentile for {bad}. Inspect channel order, zeros and sparse markers.')
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        factor=1000./q
        values=x*factor
    if not np.isfinite(values).all():raise ValueError('Scale overflow')
    result=frame.astype(float).copy()
    result.iloc[:,:]=values
    return result,dict(zip(frame.columns,map(float,factor)))


def parse_args():
    p = argparse.ArgumentParser(
        description="Prepare CELESTA imaging input from a selected single-cell feature table.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--singlecell_csv", required=True, help="Selected Step 07 or Step 08 single-cell table.")
    p.add_argument("--signature_matrix", required=True, help="CELESTA marker signature matrix CSV.")
    p.add_argument("--output_dir", required=True, help="Step 09 output directory.")
    p.add_argument("--marker_columns", default=None, help="Optional comma-separated list of all signature markers. Outputs follow signature order.")
    p.add_argument("--cell_id_col", default=None, help="Cell identifier column. Default: unique_cell_id if available, else cell_id.")
    p.add_argument("--marker_units",choices=["raw","p99"],default="raw",help="Optional within-field linear rescaling of each marker to p99=1000, without clipping. Default preserves source units.")
    p.add_argument("--prefix", default="celesta", help="Output prefix.")
    p.add_argument("--fill_missing", type=float, default=None,
                   help="Explicit replacement value for missing or nonfinite marker measurements. Default: reject them.")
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
    cells = pd.read_csv(args.singlecell_csv, dtype={k: str for k in ("slide_id","core_id","unique_cell_id","cell_id")})
    sig = pd.read_csv(args.signature_matrix)
    if list(sig.columns[:2])!=["Cell_type","Lineage_level"] or sig.iloc[:,:2].isna().any().any() or sig.iloc[:,0].duplicated().any() or sig.iloc[:,1].duplicated().any():
        raise ValueError("Signature requires unique complete Cell_type and Lineage_level entries")
    if not (sig.iloc[:,2:].isin([0,1])|sig.iloc[:,2:].isna()).all().all():
        raise ValueError("Use only 0, 1 or NA in the signature")
    if cells.empty or sig.empty:
        raise ValueError("Cell table and signature matrix must both contain rows.")
    if not {"slide_id","core_id"}.issubset(cells.columns):
        raise ValueError("Provide both slide_id and core_id. Use one slide/core per fit.")
    core=cells[["slide_id","core_id"]].drop_duplicates()
    if len(core)!=1 or core.isna().any().any() or any(not v.strip() or v!=v.strip() for v in core.iloc[0]):
        raise ValueError("CELESTA requires one slide/core with complete identifiers per run.")
    if (out/f"{args.prefix}_input.csv").exists():
        raise FileExistsError("Choose a fresh preparation directory to avoid stale cell inputs")
    sig_markers = [c for c in sig.columns if c not in SIGNATURE_METADATA_COLS]
    markers = sig_markers
    missing_in_cells = [m for m in sig_markers if m not in cells.columns]
    if not markers or missing_in_cells:
        raise ValueError(f"Input must include every signature marker. Missing measurement columns: {missing_in_cells}. "
                         "To change the panel, supply a matching signature matrix.")
    if args.marker_columns:
        requested = [x.strip() for x in args.marker_columns.split(",") if x.strip()]
        if len(requested) != len(markers) or set(requested) != set(markers):
            raise ValueError("--marker_columns must list every signature marker exactly once.")
    cell_id_col = pick_cell_id_col(cells, args.cell_id_col)
    y_col, x_col = pick_coords(cells)
    if not (y_col and x_col):
        raise ValueError("CELESTA requires X and Y coordinates for every cell.")
    if cells[cell_id_col].astype(str).str.strip().eq("").any() or cells[cell_id_col].isna().any() or cells[cell_id_col].duplicated().any():
        raise ValueError("Cell identifiers must be present and unique.")
    coordinates = cells[[y_col, x_col]].apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(coordinates.to_numpy()).all():
        raise ValueError("Every cell must have finite X and Y coordinates.")
    measurements = cells[markers].apply(pd.to_numeric, errors="coerce")
    invalid = ~np.isfinite(measurements.to_numpy())
    missing_counts = {m: int(count) for m, count in zip(markers, invalid.sum(axis=0)) if count}
    if args.fill_missing is not None and not np.isfinite(args.fill_missing):
        raise ValueError("--fill_missing must be finite.")
    if missing_counts:
        if args.fill_missing is None:
            raise ValueError(f"Missing or nonfinite signature measurements: {missing_counts}. "
                             "Resolve the missing data before phenotyping or specify a justified replacement explicitly.")
        measurements = measurements.mask(invalid, args.fill_missing)
    measurements, multipliers = marker_units(measurements,args.marker_units)
    imaging = pd.DataFrame(index=cells[cell_id_col].astype(str))
    imaging[["Y", "X"]] = coordinates.to_numpy()
    imaging[markers] = measurements.to_numpy()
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
        "slide_id": core.iloc[0,0], "core_id": core.iloc[0,1],
        "cells": int(len(imaging)),
        "markers_in_signature": len(sig_markers),
        "markers_included": markers,
        "signature_markers_missing_in_cells": missing_in_cells,
        "signature_markers_present_but_not_included": [],
        "fill_missing": args.fill_missing,
        "imputed_measurements_by_marker": missing_counts,
        "marker_units": args.marker_units,
        "marker_multipliers": multipliers,
    }
    (out / "step09_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()
