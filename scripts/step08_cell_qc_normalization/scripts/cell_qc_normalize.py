#!/usr/bin/env python3
"""Step 08: cell-level QC filtering and marker normalization."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


DEFAULT_ID_COLS = {"slide_id", "core_id", "cell_id", "unique_cell_id", "cell_area", "cell_circumference", "centroid_y", "centroid_x"}


def parse_args():
    p = argparse.ArgumentParser(
        description="Filter single-cell feature tables and write normalized marker matrices.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input_csv", required=True, help="Selected Step 07 single-cell CSV.")
    p.add_argument("--output_dir", required=True, help="Step 08 output directory.")
    p.add_argument("--marker_columns", default=None, help="Comma-separated marker columns. Default: numeric non-ID, non-BCV columns.")
    p.add_argument("--min_area", type=float, default=None, help="Minimum cell area. If omitted, no lower area filter is applied.")
    p.add_argument("--max_area", type=float, default=None, help="Maximum cell area. If omitted, no upper area filter is applied.")
    p.add_argument("--max_marker_missing_fraction", type=float, default=0.5, help="Maximum allowed missing marker fraction per cell.")
    p.add_argument("--log1p", action="store_true", help="Apply log1p before z-score normalization.")
    p.add_argument("--zscore", action="store_true", help="Write z-scored marker matrix.")
    return p.parse_args()


def infer_marker_columns(df):
    numeric = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    return [c for c in numeric if c not in DEFAULT_ID_COLS and not c.endswith("_BCV")]


def save_hist(values, title, out_png, xlabel):
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(5, 3.5), dpi=180)
    ax.hist(values.dropna(), bins=80, color="0.25")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Cells")
    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def main():
    args = parse_args()
    out = Path(args.output_dir).resolve()
    qc = out / "qc"
    out.mkdir(parents=True, exist_ok=True)
    qc.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.input_csv, dtype={k: str for k in ("slide_id","core_id","unique_cell_id","cell_id")})
    marker_cols = [x.strip() for x in args.marker_columns.split(",")] if args.marker_columns else infer_marker_columns(df)
    if not 0 <= args.max_marker_missing_fraction <= 1 or df.empty:
        raise ValueError("Invalid missing fraction or empty input")
    if set(marker_cols) - set(df) or len(marker_cols)!=len(set(marker_cols)):
        raise ValueError("Missing or duplicate requested markers")
    if "cell_area" not in df and (args.min_area is not None or args.max_area is not None):
        raise ValueError("Area filtering requires cell_area")
    df[marker_cols] = df[marker_cols].apply(pd.to_numeric,errors="raise").replace([np.inf,-np.inf],np.nan)
    if not marker_cols:
        raise ValueError("No marker columns found.")

    keep = pd.Series(True, index=df.index)
    if "cell_area" in df.columns:
        if args.min_area is not None:
            keep &= df["cell_area"] >= args.min_area
        if args.max_area is not None:
            keep &= df["cell_area"] <= args.max_area
        save_hist(df["cell_area"], "Cell area before filtering", qc / "cell_area_before_filtering.png", "Cell area")
    n_area = int(keep.sum())
    missing_fraction = df[marker_cols].isna().mean(axis=1)
    keep &= missing_fraction <= args.max_marker_missing_fraction
    filtered = df.loc[keep].copy()
    filtered.to_csv(out / "filtered_singlecell.csv", index=False)

    marker_matrix = filtered[marker_cols].copy()
    if args.log1p:
        marker_matrix = np.log1p(marker_matrix.clip(lower=0))
    normalized = marker_matrix.copy()
    if args.zscore:
        normalized = (normalized - normalized.mean(axis=0)) / normalized.std(axis=0, ddof=0).replace(0, np.nan)
    id_cols = [c for c in ["unique_cell_id", "slide_id", "core_id", "cell_id", "centroid_y", "centroid_x"] if c in filtered.columns]
    pd.concat([filtered[id_cols].reset_index(drop=True), normalized.reset_index(drop=True)], axis=1).to_csv(
        out / "normalized_marker_matrix.csv", index=False
    )
    if "cell_area" in filtered.columns:
        save_hist(filtered["cell_area"], "Cell area after filtering", qc / "cell_area_after_filtering.png", "Cell area")
    save_hist(missing_fraction, "Marker missing fraction", qc / "marker_missing_fraction.png", "Missing fraction")
    summary = {
        "input_csv": str(Path(args.input_csv).resolve()),
        "cells_after_area": n_area,
        "removed_for_missing_after_area": n_area-len(filtered),
        "cells_input": int(len(df)),
        "cells_retained": int(len(filtered)),
        "cells_removed": int(len(df) - len(filtered)),
        "markers": marker_cols,
        "min_area": args.min_area,
        "max_area": args.max_area,
        "max_marker_missing_fraction": args.max_marker_missing_fraction,
        "log1p": bool(args.log1p),
        "zscore": bool(args.zscore),
    }
    (out / "step08_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(summary)
    if filtered.empty: raise SystemExit("QC excluded all objects")


if __name__ == "__main__":
    main()
