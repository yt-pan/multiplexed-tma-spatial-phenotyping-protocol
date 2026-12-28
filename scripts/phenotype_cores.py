"""Run Steps 9 to 11 independently for each retained slide/core pair."""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


SCRIPTS = Path(__file__).resolve().parent


def fit(group, directory, args):
    inputs = directory / "08_qc"
    inputs.mkdir(parents=True)
    group.to_csv(inputs / "filtered_singlecell.csv", index=False)
    features = inputs / "for_export.csv"
    group.assign(unique_core_id=group.slide_id + "_" + group.core_id).to_csv(features, index=False)
    prepared = directory / "09_prepared"
    fitted = directory / "10_celesta"
    exported = directory / "11_export"
    subprocess.run([sys.executable, SCRIPTS / "step09_prepare_celesta/scripts/prepare_celesta_input.py",
                    "--singlecell_csv", inputs / "filtered_singlecell.csv",
                    "--signature_matrix", args.signature, "--output_dir", prepared], check=True)
    subprocess.run([args.rscript, SCRIPTS / "step10_celesta/run_celesta.R",
                    "--input_table", prepared / "celesta_input.csv",
                    "--signature_matrix", prepared / "celesta_signature_matrix.csv",
                    "--output_dir", fitted, "--project_title", directory.name], check=True)
    assignments = fitted / "celesta_cell_assignments.csv"
    subprocess.run([args.rscript, SCRIPTS / "step11_scope_analysis/prepare_scope_input.R",
                    "--cell_assignment_csv", assignments, "--singlecell_csv", features,
                    "--output_dir", exported, "--assignment_cell_id_col", "cell_id",
                    "--feature_cell_id_col", "unique_cell_id", "--image_col", "unique_core_id",
                    "--phenotype_col", "Final cell type", "--x_col", "centroid_x",
                    "--y_col", "centroid_y"], check=True)
    ids = group.unique_cell_id
    spatial = pd.read_csv(exported / "scope_input.csv", dtype=str, keep_default_na=False).set_index("CellID")
    types = pd.read_csv(assignments, dtype=str, keep_default_na=False).set_index("cell_id")
    if (len(spatial) != len(group) or not spatial.index.is_unique or set(spatial.index) != set(ids)
            or not spatial.loc[ids, "Celltype"].equals(types.loc[ids, "Final cell type"])):
        raise ValueError(f"Cell identifier or phenotype mismatch in {directory}")
    np.testing.assert_allclose(spatial.loc[ids, ["X", "Y"]].to_numpy(float),
                               group[["centroid_x", "centroid_y"]].to_numpy(float))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=Path, required=True, help="Filtered Step 8 table")
    p.add_argument("--signature", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True, help="New directory for per-core results")
    p.add_argument("--rscript", default="Rscript")
    args = p.parse_args()
    ids = ["slide_id", "core_id", "unique_cell_id"]
    data = pd.read_csv(args.cells, dtype=str, keep_default_na=False)
    if data.empty or not set(ids).issubset(data) or data.unique_cell_id.duplicated().any():
        p.error("Expected slide_id, core_id and unique_cell_id with one row per retained cell")
    if any(data[c].str.strip().eq("").any() for c in ids):
        p.error("Missing slide, core or cell identifier")
    if not args.signature.is_file():
        p.error("Signature CSV not found")
    args.output.mkdir(parents=True, exist_ok=False)
    for i, ((slide, core), group) in enumerate(data.groupby(ids[:2], sort=True), start=1):
        folder = args.output / f"core_{i:04d}"
        print(f"Fitting {slide} / {core} ({len(group)} cells) in {folder}", flush=True)
        fit(group, folder, args)
        pd.DataFrame([dict(slide_id=slide, core_id=core, directory=folder.name, cells=len(group))]).to_csv(
            args.output / "cores.csv", mode="a", header=i == 1, index=False)


if __name__ == "__main__":
    main()
