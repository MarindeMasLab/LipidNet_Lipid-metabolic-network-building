"""Create supporting plots for the LipidNet EC validation report."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D


PATHWAY_SHORT_NAMES = {
    "Glycerophospholipid metabolism": "Glycerophospholipid",
    "Phosphatidylinositol phosphate metabolism": "Phosphatidylinositol phosphate",
    "Glycosphingolipid metabolism": "Glycosphingolipid",
    "Inositol phosphate metabolism": "Inositol phosphate",
    "Triacylglycerol synthesis": "Triacylglycerol synthesis",
}
EXCLUDED_EC_VALUES = {"", "N/A", "Error"}
COLORS = {
    "teal": "#178C86",
    "coral": "#D8674B",
    "gold": "#D6A62A",
    "ink": "#263238",
    "gray": "#CBD2D3",
    "light_gray": "#EDF0F0",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot pathway- and EC-level LipidNet validation results."
    )
    parser.add_argument(
        "--workbook", type=Path, default=Path("lipidnet_ec_validation.xlsx")
    )
    parser.add_argument(
        "--ec-csv", type=Path, default=Path("lipidnet_ec_validation_by_ec.csv")
    )
    parser.add_argument("--output-dir", type=Path, default=Path("ec_validation_plots"))
    parser.add_argument(
        "--minimum-reactions",
        type=int,
        default=2,
        help="Minimum reference reactions required for EC distribution plots.",
    )
    parser.add_argument(
        "--top-ec",
        type=int,
        default=5,
        help="Number of most represented EC numbers shown per pathway.",
    )
    return parser.parse_args()


def configure_style() -> None:
    sns.set_theme(style="whitegrid", context="paper")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "axes.edgecolor": COLORS["ink"],
            "axes.linewidth": 0.7,
            "grid.color": "#DFE4E5",
            "grid.linewidth": 0.6,
            "legend.frameon": False,
            "savefig.bbox": "tight",
        }
    )


def load_data(workbook: Path, ec_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    coverage = pd.read_excel(workbook, sheet_name="Pathway coverage")
    ec_data = pd.read_csv(ec_csv, keep_default_na=False)
    ec_data = ec_data[~ec_data["EC number"].astype(str).isin(EXCLUDED_EC_VALUES)].copy()
    numeric_columns = [
        "Reference reactions with EC",
        "EC reactions in pathway (%)",
        "Sensitivity mean (%)",
        "Sensitivity SD (%)",
        "Sensitivity min (%)",
        "Sensitivity max (%)",
        "Fully predicted mean (%)",
    ]
    ec_data[numeric_columns] = ec_data[numeric_columns].apply(pd.to_numeric)
    return coverage, ec_data


def short_name(pathway: str) -> str:
    return PATHWAY_SHORT_NAMES.get(pathway, pathway)


def save_figure(figure: plt.Figure, output_dir: Path, stem: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_dir / f"{stem}.png", dpi=300, facecolor="white")
    figure.savefig(output_dir / f"{stem}.pdf", facecolor="white")
    plt.close(figure)


def plot_pathway_coverage(coverage: pd.DataFrame, output_dir: Path) -> None:
    data = coverage.sort_values("Reference reactions", ascending=True).copy()
    labels = [short_name(pathway) for pathway in data["Pathway"]]
    positions = np.arange(len(data))

    figure, axis = plt.subplots(figsize=(8.2, 6.3))
    axis.barh(
        positions,
        data["Reference reactions"],
        color=COLORS["gray"],
        height=0.72,
        label="Evaluated reference reactions",
    )
    axis.barh(
        positions,
        data["EC-annotated reactions"],
        color=COLORS["teal"],
        height=0.72,
        label="Reactions with an EC annotation",
    )
    for position, (_, row) in zip(positions, data.iterrows()):
        axis.text(
            row["Reference reactions"] + max(data["Reference reactions"]) * 0.012,
            position,
            f'{int(row["EC-annotated reactions"])}/{int(row["Reference reactions"])} '
            f'({row["EC annotation coverage (%)"]:.0f}%)',
            va="center",
            fontsize=8,
            color=COLORS["ink"],
        )

    axis.set_yticks(positions, labels)
    axis.set_xlabel("Number of Recon3D reference reactions")
    axis.set_title("EC annotation coverage of evaluated pathway reactions", loc="left", weight="bold")
    axis.set_xlim(0, max(data["Reference reactions"]) * 1.26)
    axis.legend(loc="lower right")
    axis.grid(axis="y", visible=False)
    sns.despine(ax=axis, left=True, bottom=False)
    figure.tight_layout()
    save_figure(figure, output_dir, "pathway_ec_annotation_coverage")


def plot_sensitivity_distributions(
    ec_data: pd.DataFrame, output_dir: Path, minimum_reactions: int
) -> None:
    data = ec_data[ec_data["Reference reactions with EC"] >= minimum_reactions].copy()
    pathway_order = (
        data.groupby("Pathway")["Sensitivity mean (%)"]
        .median()
        .sort_values(ascending=True)
        .index.tolist()
    )
    data["Pathway label"] = data["Pathway"].map(short_name)
    label_order = [short_name(pathway) for pathway in pathway_order]

    figure, axis = plt.subplots(figsize=(8.5, 6.7))
    sns.boxplot(
        data=data,
        x="Sensitivity mean (%)",
        y="Pathway label",
        order=label_order,
        color=COLORS["light_gray"],
        width=0.58,
        linewidth=0.8,
        fliersize=0,
        ax=axis,
    )
    sns.stripplot(
        data=data,
        x="Sensitivity mean (%)",
        y="Pathway label",
        order=label_order,
        color=COLORS["teal"],
        alpha=0.58,
        size=3.3,
        jitter=0.22,
        ax=axis,
    )
    counts = data.groupby("Pathway label").size()
    for position, label in enumerate(label_order):
        axis.text(102, position, f"n={counts[label]}", va="center", fontsize=7.5)

    axis.axvline(50, color=COLORS["coral"], linestyle="--", linewidth=0.9)
    axis.set_xlim(-2, 111)
    axis.set_xlabel("EC-level sensitivity across saved validation runs (%)")
    axis.set_ylabel("")
    axis.set_title(
        f"Sensitivity distribution by pathway (EC groups with at least {minimum_reactions} reactions)",
        loc="left",
        weight="bold",
    )
    axis.grid(axis="y", visible=False)
    sns.despine(ax=axis, left=True, bottom=False)
    figure.tight_layout()
    save_figure(figure, output_dir, "ec_sensitivity_distributions")


def plot_top_ec_panels(ec_data: pd.DataFrame, output_dir: Path, top_ec: int) -> None:
    pathways = sorted(ec_data["Pathway"].unique())
    columns = 3
    rows = math.ceil(len(pathways) / columns)
    figure, axes = plt.subplots(rows, columns, figsize=(13.5, 3.0 * rows), sharex=True)
    flat_axes = np.asarray(axes).reshape(-1)

    maximum_reactions = ec_data["Reference reactions with EC"].max()
    size_scale = 170 / math.sqrt(maximum_reactions)
    for axis, pathway in zip(flat_axes, pathways):
        pathway_data = (
            ec_data[ec_data["Pathway"] == pathway]
            .nlargest(top_ec, "Reference reactions with EC")
            .sort_values("Sensitivity mean (%)", ascending=True)
        )
        positions = np.arange(len(pathway_data))
        lower_error = pathway_data["Sensitivity mean (%)"] - pathway_data["Sensitivity min (%)"]
        upper_error = pathway_data["Sensitivity max (%)"] - pathway_data["Sensitivity mean (%)"]
        axis.errorbar(
            pathway_data["Sensitivity mean (%)"],
            positions,
            xerr=np.vstack([lower_error, upper_error]),
            fmt="none",
            ecolor=COLORS["gray"],
            elinewidth=1.1,
            capsize=2,
            zorder=1,
        )
        sizes = np.sqrt(pathway_data["Reference reactions with EC"]) * size_scale
        axis.scatter(
            pathway_data["Sensitivity mean (%)"],
            positions,
            s=sizes,
            color=COLORS["coral"],
            edgecolor="white",
            linewidth=0.6,
            zorder=2,
        )
        axis.set_yticks(positions, pathway_data["EC number"], fontsize=7.5)
        axis.set_title(short_name(pathway), loc="left", weight="bold")
        axis.set_xlim(-3, 103)
        axis.grid(axis="y", visible=False)
        sns.despine(ax=axis, left=True, bottom=False)

    for axis in flat_axes[len(pathways) :]:
        axis.set_visible(False)
    for axis in flat_axes[-columns:]:
        if axis.get_visible():
            axis.set_xlabel("Sensitivity (%)")

    legend_counts = [1, 5, 25, 100]
    legend_handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="none",
            markersize=math.sqrt(math.sqrt(count) * size_scale),
            markerfacecolor=COLORS["coral"],
            markeredgecolor="white",
            label=str(count),
        )
        for count in legend_counts
    ]
    figure.legend(
        handles=legend_handles,
        title="Reference reactions with EC",
        loc="lower center",
        ncol=len(legend_counts),
        bbox_to_anchor=(0.5, -0.005),
    )
    figure.suptitle(
        f"Sensitivity of the {top_ec} most represented EC groups in each pathway",
        x=0.06,
        y=0.995,
        ha="left",
        fontsize=13,
        weight="bold",
    )
    figure.text(
        0.06,
        0.977,
        "Points show mean sensitivity; whiskers span the observed minimum to maximum across saved runs.",
        ha="left",
        fontsize=8.5,
        color="#536164",
    )
    figure.tight_layout(rect=(0, 0.035, 1, 0.96))
    save_figure(figure, output_dir, "top_ec_sensitivity_by_pathway")


def main() -> None:
    args = parse_args()
    if args.minimum_reactions < 1:
        raise ValueError("--minimum-reactions must be at least 1")
    if args.top_ec < 1:
        raise ValueError("--top-ec must be at least 1")
    configure_style()
    coverage, ec_data = load_data(args.workbook, args.ec_csv)
    plot_pathway_coverage(coverage, args.output_dir)
    plot_sensitivity_distributions(ec_data, args.output_dir, args.minimum_reactions)
    plot_top_ec_panels(ec_data, args.output_dir, args.top_ec)
    print(f"Wrote plots to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()