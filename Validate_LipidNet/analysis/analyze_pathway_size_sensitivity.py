"""Test whether pathway reaction count is associated with sensitivity."""

from __future__ import annotations

import argparse
import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import linregress, pearsonr, spearmanr


COLORS = {"raw": "#087F8C", "log": "#C7543D", "ink": "#263238"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-csv",
        type=Path,
        default=Path("ec_level_sensitivity_analysis/01_pathway_sensitivity_comparison.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("pathway_size_sensitivity_analysis")
    )
    return parser.parse_args()


def short_name(pathway: str) -> str:
    replacements = {
        " metabolism": "",
        " synthesis": " synth.",
        " oxidation": " oxid.",
        "Phosphatidylinositol phosphate": "PIP",
        "Glycerophospholipid": "Glycerophospho",
        "Glycosphingolipid": "Glycosphingo",
        "Triacylglycerol": "TAG",
    }
    name = pathway
    for source, target in replacements.items():
        name = name.replace(source, target)
    return "\n".join(textwrap.wrap(name, width=17))


def calculate_statistics(data: pd.DataFrame) -> pd.DataFrame:
    reaction_count = data["Total reactions"].to_numpy(float)
    sensitivity = data["Reaction sensitivity (all reactions) (%)"].to_numpy(float)
    rows = []
    for scale, predictor in (("raw", reaction_count), ("log10", np.log10(reaction_count))):
        pearson = pearsonr(predictor, sensitivity)
        spearman = spearmanr(predictor, sensitivity)
        regression = linregress(predictor, sensitivity)
        rows.append(
            {
                "Pathway size scale": scale,
                "N pathways": len(data),
                "Total reactions": int(reaction_count.sum()),
                "Pearson r": pearson.statistic,
                "Pearson p": pearson.pvalue,
                "Spearman rho": spearman.statistic,
                "Spearman p": spearman.pvalue,
                "OLS slope (sensitivity percentage points)": regression.slope,
                "OLS intercept": regression.intercept,
                "OLS R-squared": regression.rvalue**2,
            }
        )
    return pd.DataFrame(rows)


def plot_analysis(data: pd.DataFrame, statistics: pd.DataFrame, output_dir: Path) -> None:
    reaction_count = data["Total reactions"].to_numpy(float)
    sensitivity = data["Reaction sensitivity (all reactions) (%)"].to_numpy(float)
    figure, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)

    for axis, scale, title, color in zip(
        axes,
        ("raw", "log10"),
        ("A. Raw pathway reaction count", "B. Log10 pathway reaction count"),
        (COLORS["raw"], COLORS["log"]),
    ):
        predictor = reaction_count if scale == "raw" else np.log10(reaction_count)
        result = statistics[statistics["Pathway size scale"] == scale].iloc[0]
        axis.scatter(
            predictor,
            sensitivity,
            s=72,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )
        order = np.argsort(predictor)
        fitted = result["OLS intercept"] + result[
            "OLS slope (sensitivity percentage points)"
        ] * predictor[order]
        axis.plot(predictor[order], fitted, color=COLORS["ink"], linewidth=1.5)
        for x_value, y_value, pathway in zip(predictor, sensitivity, data["Pathway"]):
            axis.annotate(
                short_name(pathway),
                (x_value, y_value),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7,
                color=COLORS["ink"],
            )
        axis.set_title(title, loc="left", weight="bold")
        axis.set_xlabel(
            "Number of reference reactions"
            if scale == "raw"
            else "log10(number of reference reactions)"
        )
        axis.grid(alpha=0.22)
        axis.spines[["top", "right"]].set_visible(False)
        axis.text(
            0.03,
            0.04,
            f"Pearson r = {result['Pearson r']:.3f} (p = {result['Pearson p']:.3f})\n"
            f"Spearman rho = {result['Spearman rho']:.3f} (p = {result['Spearman p']:.3f})",
            transform=axis.transAxes,
            fontsize=8.5,
            bbox={"facecolor": "white", "edgecolor": "#D5DCDD", "alpha": 0.9},
        )

    axes[0].set_ylabel("Reaction sensitivity (%)")
    axes[0].set_ylim(30, 100)
    figure.suptitle(
        "Pathway size versus LipidNet reaction sensitivity",
        fontsize=15,
        weight="bold",
        color=COLORS["ink"],
    )
    figure.text(
        0.5,
        0.01,
        "Sensitivity uses the unrounded 'Reaction sensitivity (all reactions) (%)' values from the validation CSV; n = 14 pathways.",
        ha="center",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 0.94))
    figure.savefig(output_dir / "pathway_size_vs_sensitivity.png", dpi=300, bbox_inches="tight")
    figure.savefig(output_dir / "pathway_size_vs_sensitivity.pdf", bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    arguments = parse_args()
    data = pd.read_csv(arguments.input_csv)
    required_columns = {
        "Pathway",
        "Total reactions",
        "Reaction sensitivity (all reactions) (%)",
    }
    missing = required_columns.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    data = data[["Pathway", "Total reactions", "Reaction sensitivity (all reactions) (%)"]].copy()
    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    statistics = calculate_statistics(data)
    data.to_csv(arguments.output_dir / "pathway_size_sensitivity_data.csv", index=False)
    statistics.to_csv(arguments.output_dir / "pathway_size_sensitivity_statistics.csv", index=False)
    plot_analysis(data, statistics, arguments.output_dir)
    print(statistics.to_string(index=False))


if __name__ == "__main__":
    main()