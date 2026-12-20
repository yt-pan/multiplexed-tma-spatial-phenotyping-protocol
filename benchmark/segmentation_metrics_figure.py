"""Plot pooled public cell-segmentation metrics by metric and method."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


METRICS = ["precision", "recall", "f1", "mean_iou", "pq", "dice", "foreground_iou"]
LABELS = {
    "precision": "Precision",
    "recall": "Recall",
    "f1": "Instance F1",
    "mean_iou": "Mean IoU",
    "pq": "Panoptic quality",
    "dice": "Foreground Dice",
    "foreground_iou": "Foreground IoU",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path, help="scores.csv from benchmark/score.py")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    table = pd.read_csv(args.scores)
    table = table.loc[table["field"].eq("Pooled"), ["method", *METRICS]].copy()
    if table.empty:
        raise ValueError("scores.csv has no Pooled rows")
    table = table.set_index("method")
    table = table.rename(columns=LABELS).T

    fig, axis = plt.subplots(figsize=(10.5, 5.4), constrained_layout=True)
    colors = ["#2F6B7C", "#5E9F9B", "#E3A857", "#C96B5B", "#6E6AA8", "#8A6B4A"]
    table.plot.bar(ax=axis, ylim=(0, 1), width=0.82, color=colors[:len(table.columns)])
    axis.set_title("Pooled COMET breast cell-segmentation comparison")
    axis.set_xlabel("")
    axis.set_ylabel("Score")
    axis.grid(axis="y", color="#D9E1E2", linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, frameon=False)
    axis.tick_params(axis="x", rotation=20)
    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")


if __name__ == "__main__":
    main()
