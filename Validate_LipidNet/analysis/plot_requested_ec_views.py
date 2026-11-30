"""Generate requested EC-composition and LipidNet performance plots."""

from __future__ import annotations

import argparse
import colorsys
import math
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D


PATHWAY_METRICS = {
    "Eicosanoid metabolism": (77.0, 13.0),
    "Fatty acid oxidation": (54.0, 3.0),
    "Fatty acid synthesis": (71.0, 2.0),
    "Glycerophospholipid metabolism": (39.0, 7.0),
    "Glycosphingolipid metabolism": (90.0, 57.0),
    "Inositol phosphate metabolism": (86.0, 41.0),
    "N-glycan degradation": (50.0, 100.0),
    "N-glycan metabolism": (72.0, 64.0),
    "N-glycan synthesis": (76.0, 37.0),
    "O-glycan metabolism": (89.0, 83.0),
    "Phosphatidylinositol phosphate metabolism": (92.0, 57.0),
    "Sphingolipid metabolism": (91.0, 43.0),
    "Steroid metabolism": (80.0, 28.0),
    "Triacylglycerol synthesis": (86.0, 39.0),
}
PATHWAY_REACTION_COUNTS = {
    "Eicosanoid metabolism": 93,
    "Fatty acid oxidation": 820,
    "Fatty acid synthesis": 224,
    "Glycerophospholipid metabolism": 139,
    "Glycosphingolipid metabolism": 61,
    "Inositol phosphate metabolism": 62,
    "N-glycan degradation": 2,
    "N-glycan metabolism": 4,
    "N-glycan synthesis": 10,
    "O-glycan metabolism": 6,
    "Phosphatidylinositol phosphate metabolism": 17,
    "Sphingolipid metabolism": 105,
    "Steroid metabolism": 90,
    "Triacylglycerol synthesis": 7,
}
PATHWAY_SHORT_NAMES = {
    "Glycerophospholipid metabolism": "Glycerophospholipid",
    "Phosphatidylinositol phosphate metabolism": "Phosphatidylinositol phosphate",
    "Glycosphingolipid metabolism": "Glycosphingolipid",
    "Inositol phosphate metabolism": "Inositol phosphate",
}
EXCLUDED_EC_VALUES = {"", "N/A", "Error"}
SENSITIVITY_COLOR = "#007C83"
PRECISION_COLOR = "#D45D3F"
INK = "#263238"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ec-csv", type=Path, default=Path("lipidnet_ec_validation_by_ec.csv")
    )
    parser.add_argument(
        "--reaction-csv",
        type=Path,
        default=Path("lipidnet_ec_validation_by_reaction.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("requested_ec_plots")
    )
    parser.add_argument(
        "--ec-per-page", type=int, default=24, help="EC numbers shown on each plot 3 page."
    )
    parser.add_argument(
        "--metric-ec-per-page",
        type=int,
        default=30,
        help="EC numbers shown on each reaction/performance plot page.",
    )
    return parser.parse_args()


def short_name(pathway: str) -> str:
    return PATHWAY_SHORT_NAMES.get(pathway, pathway)


def load_ec_data(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, keep_default_na=False)
    data = data[~data["EC number"].astype(str).isin(EXCLUDED_EC_VALUES)].copy()
    numeric_columns = [
        "Reference reactions with EC",
        "Sensitivity mean (%)",
    ]
    data[numeric_columns] = data[numeric_columns].apply(pd.to_numeric)
    data["Pathway sensitivity (%)"] = data["Pathway"].map(
        lambda pathway: PATHWAY_METRICS[pathway][0]
    )
    data["Pathway precision (%)"] = data["Pathway"].map(
        lambda pathway: PATHWAY_METRICS[pathway][1]
    )
    return data


def load_reaction_data(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, keep_default_na=False)
    numeric_columns = [
        "Fully predicted runs",
        "Partially predicted runs",
        "Not predicted runs",
    ]
    data[numeric_columns] = data[numeric_columns].apply(pd.to_numeric)
    return data


def make_ec_colors(ec_numbers: list[str]) -> dict[str, str]:
    colors = {}
    count = len(ec_numbers)
    for index, ec_number in enumerate(sorted(ec_numbers)):
        hue = (index * 0.61803398875) % 1.0
        saturation = 0.48 + 0.16 * ((index % 3) / 2)
        lightness = 0.44 + 0.18 * ((index % 4) / 3)
        colors[ec_number] = mcolors.to_hex(colorsys.hls_to_rgb(hue, lightness, saturation))
    return colors


def ec_assignment_shares(data: pd.DataFrame) -> pd.DataFrame:
    shares = data.pivot_table(
        index="Pathway",
        columns="EC number",
        values="Reference reactions with EC",
        aggfunc="sum",
        fill_value=0,
    )
    return shares.div(shares.sum(axis=1), axis=0) * 100


def aggregate_ec_level(data: pd.DataFrame, level: int) -> pd.DataFrame:
    if level not in {1, 2, 3, 4}:
        raise ValueError("EC level must be between 1 and 4")
    reaction_sets: dict[tuple[str, str], set[str]] = {}
    for row in data.itertuples(index=False):
        ec_number = str(getattr(row, "_1"))
        grouped_ec = ".".join(ec_number.split(".")[:level])
        key = (row.Pathway, grouped_ec)
        reaction_sets.setdefault(key, set()).update(
            reaction_id.strip()
            for reaction_id in str(getattr(row, "_4")).split(";")
            if reaction_id.strip()
        )
    return pd.DataFrame(
        [
            {
                "Pathway": pathway,
                "EC number": ec_number,
                "Reference reactions with EC": len(reaction_ids),
            }
            for (pathway, ec_number), reaction_ids in reaction_sets.items()
        ]
    )


def add_segment_labels_horizontal(
    axis: plt.Axes, shares: pd.DataFrame, pathway_order: list[str]
) -> None:
    cumulative = np.zeros(len(pathway_order))
    for ec_number in shares.columns:
        widths = shares.loc[pathway_order, ec_number].to_numpy()
        for position, (left, width) in enumerate(zip(cumulative, widths)):
            if width >= 5:
                axis.text(
                    left + width / 2,
                    position,
                    ec_number,
                    ha="center",
                    va="center",
                    fontsize=5.5,
                    rotation=90 if width < 10 else 0,
                    color="white" if width < 18 else INK,
                    clip_on=True,
                )
        cumulative += widths


def plot_horizontal_pathways(
    shares: pd.DataFrame,
    ec_colors: dict[str, str],
    output_dir: Path,
    output_stem: str = "plot1_horizontal_pathways_with_metrics",
    plot_label: str = "Plot 1",
    title: str = "EC composition and LipidNet pathway performance",
) -> None:
    pathway_order = sorted(
        shares.index,
        key=lambda pathway: PATHWAY_METRICS[pathway][0],
    )
    figure = plt.figure(figsize=(15.2, 7.4))
    grid = figure.add_gridspec(1, 2, width_ratios=[5.6, 1.9], wspace=0.025)
    axis = figure.add_subplot(grid[0, 0])
    table_axis = figure.add_subplot(grid[0, 1], sharey=axis)
    positions = np.arange(len(pathway_order))
    cumulative = np.zeros(len(pathway_order))
    for ec_number in shares.columns:
        widths = shares.loc[pathway_order, ec_number].to_numpy()
        axis.barh(
            positions,
            widths,
            left=cumulative,
            height=0.72,
            color=ec_colors[ec_number],
            edgecolor="white",
            linewidth=0.25,
        )
        cumulative += widths
    axis.set_xlim(0, 100)
    axis.set_yticks(positions, [short_name(pathway) for pathway in pathway_order])
    axis.set_xlabel("Share of EC assignments in pathway (%)")
    axis.set_title(title, loc="left", weight="bold")
    axis.grid(axis="y", visible=False)
    axis.spines[["top", "right", "left"]].set_visible(False)

    table_axis.set_xlim(0, 3)
    table_axis.set_ylim(axis.get_ylim())
    table_axis.set_xticks(
        [0.5, 1.5, 2.5],
        ["Sensitivity\n(%)", "Precision\n(%)", "Reactions\n(n)"],
        weight="bold",
    )
    table_axis.tick_params(axis="x", top=True, labeltop=True, bottom=False, labelbottom=False)
    table_axis.tick_params(axis="y", left=False, labelleft=False)
    for position, pathway in enumerate(pathway_order):
        sensitivity, precision = PATHWAY_METRICS[pathway]
        table_axis.text(0.5, position, f"{sensitivity:.0f}", ha="center", va="center")
        table_axis.text(1.5, position, f"{precision:.0f}", ha="center", va="center")
        table_axis.text(
            2.5,
            position,
            f"{PATHWAY_REACTION_COUNTS[pathway]}",
            ha="center",
            va="center",
        )
        if position % 2 == 0:
            table_axis.axhspan(position - 0.36, position + 0.36, color="#F2F4F4", zorder=-1)
    table_axis.axvline(1, color="#D5DADB", linewidth=0.7)
    table_axis.axvline(2, color="#D5DADB", linewidth=0.7)
    table_axis.spines[["top", "right", "bottom", "left"]].set_visible(False)
    table_axis.grid(False)

    figure.text(
        0.01,
        0.01,
        "Segments are shares of EC assignments, not mutually exclusive reaction shares; multi-EC reactions contribute to each assigned EC.",
        fontsize=8,
        color="#526164",
    )
    figure.savefig(output_dir / f"{output_stem}.png", dpi=300, bbox_inches="tight")
    legend_figures = make_ec_legend_figures(ec_colors, plot_label)
    with PdfPages(output_dir / f"{output_stem}.pdf") as pdf:
        pdf.savefig(figure, bbox_inches="tight")
        for page, legend_figure in enumerate(legend_figures, start=1):
            pdf.savefig(legend_figure, bbox_inches="tight")
            legend_figure.savefig(
                output_dir / f"{output_stem}_legend_page_{page:02d}.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(legend_figure)
    plt.close(figure)


def plot_vertical_pathways(
    shares: pd.DataFrame,
    ec_colors: dict[str, str],
    output_dir: Path,
    output_stem: str = "plot2_vertical_pathways_with_metric_lines",
    plot_label: str = "Plot 2",
    title: str = "EC composition with pathway sensitivity and precision",
) -> None:
    pathway_order = sorted(
        PATHWAY_METRICS,
        key=lambda pathway: (PATHWAY_METRICS[pathway][0], pathway),
    )
    positions = np.arange(len(pathway_order))
    figure, axis = plt.subplots(figsize=(15.5, 8.2))
    cumulative = np.zeros(len(pathway_order))
    for ec_number in shares.columns:
        heights = shares.loc[pathway_order, ec_number].to_numpy()
        axis.bar(
            positions,
            heights,
            bottom=cumulative,
            width=0.72,
            color=ec_colors[ec_number],
            edgecolor="white",
            linewidth=0.2,
        )
        cumulative += heights
    for position, pathway in zip(positions, pathway_order):
        axis.text(
            position,
            101.5,
            f"n={PATHWAY_REACTION_COUNTS[pathway]}",
            ha="center",
            va="bottom",
            fontsize=8,
            weight="bold",
            color=INK,
            clip_on=False,
        )

    sensitivity = [PATHWAY_METRICS[pathway][0] for pathway in pathway_order]
    precision = [PATHWAY_METRICS[pathway][1] for pathway in pathway_order]
    axis.plot(
        positions,
        sensitivity,
        color=SENSITIVITY_COLOR,
        marker="o",
        linewidth=2.2,
        markersize=5,
        label="Pathway sensitivity",
        zorder=5,
    )
    axis.plot(
        positions,
        precision,
        color=PRECISION_COLOR,
        marker="s",
        linewidth=2.2,
        markersize=4.5,
        label="Pathway precision",
        zorder=5,
    )
    axis.set_ylim(0, 111)
    axis.set_ylabel("Percentage (%)")
    axis.set_xticks(positions, [short_name(pathway) for pathway in pathway_order], rotation=52, ha="right")
    axis.set_title(
        title,
        loc="left",
        weight="bold",
        pad=28,
    )
    handles, labels = axis.get_legend_handles_labels()
    figure.legend(
        handles,
        labels,
        loc="upper right",
        bbox_to_anchor=(0.985, 0.985),
        ncol=2,
    )
    axis.grid(axis="x", visible=False)
    axis.spines[["top", "right"]].set_visible(False)
    figure.text(
        0.01,
        0.01,
        "Stacked bars show EC-assignment composition; n above each bar is the number of evaluated reactions in Table 3. Lines show pathway-level metrics.",
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 1))
    figure.savefig(output_dir / f"{output_stem}.png", dpi=300, bbox_inches="tight")
    legend_figures = make_ec_legend_figures(ec_colors, plot_label)
    with PdfPages(output_dir / f"{output_stem}.pdf") as pdf:
        pdf.savefig(figure, bbox_inches="tight")
        for page, legend_figure in enumerate(legend_figures, start=1):
            pdf.savefig(legend_figure, bbox_inches="tight")
            legend_figure.savefig(
                output_dir / f"{output_stem}_legend_page_{page:02d}.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(legend_figure)
    plt.close(figure)


def make_ec_legend_figures(
    ec_colors: dict[str, str], plot_label: str
) -> list[plt.Figure]:
    ec_numbers = sorted(ec_colors)
    entries_per_page = 96
    columns = 4
    figures = []
    pages = math.ceil(len(ec_numbers) / entries_per_page)
    for page, start in enumerate(range(0, len(ec_numbers), entries_per_page), start=1):
        page_ecs = ec_numbers[start : start + entries_per_page]
        rows = math.ceil(len(page_ecs) / columns)
        figure, axis = plt.subplots(figsize=(11.7, 8.3))
        axis.set_xlim(0, columns)
        axis.set_ylim(rows, -2)
        axis.axis("off")
        axis.text(
            0,
            -1.15,
            f"{plot_label} EC color legend (page {page}/{pages})",
            fontsize=14,
            weight="bold",
            color=INK,
        )
        for index, ec_number in enumerate(page_ecs):
            column = index // rows
            row = index % rows
            axis.add_patch(
                plt.Rectangle(
                    (column + 0.03, row - 0.28),
                    0.18,
                    0.56,
                    color=ec_colors[ec_number],
                    ec="none",
                )
            )
            axis.text(column + 0.27, row, ec_number, va="center", fontsize=8.5, color=INK)
        figures.append(figure)
    return figures


def aggregate_ec_metrics(data: pd.DataFrame) -> pd.DataFrame:
    pathway_total = len(PATHWAY_METRICS)
    rows = []
    for ec_number, group in data.groupby("EC number"):
        weights = group["Reference reactions with EC"].to_numpy()
        rows.append(
            {
                "EC number": ec_number,
                "Pathways with EC": group["Pathway"].nunique(),
                "Pathways with EC (%)": 100 * group["Pathway"].nunique() / pathway_total,
                "Reference reactions with EC": weights.sum(),
                "EC sensitivity (%)": np.average(group["Sensitivity mean (%)"], weights=weights),
                "Mean pathway precision (%)": np.average(
                    group["Pathway precision (%)"], weights=weights
                ),
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["EC sensitivity (%)", "EC number"],
        ascending=[True, True],
    )


def ec_pathway_shares(data: pd.DataFrame) -> pd.DataFrame:
    shares = data.pivot_table(
        index="EC number",
        columns="Pathway",
        values="Reference reactions with EC",
        aggfunc="sum",
        fill_value=0,
    )
    return shares.div(shares.sum(axis=1), axis=0) * 100


def draw_ec_page(
    data: pd.DataFrame,
    pathway_shares: pd.DataFrame,
    pathway_colors: dict[str, str],
    page: int,
    pages: int,
) -> plt.Figure:
    positions = np.arange(len(data))
    figure, axis = plt.subplots(figsize=(15.5, 7.7))
    ec_numbers = data["EC number"].tolist()
    cumulative = np.zeros(len(data))
    for pathway in pathway_shares.columns:
        heights = pathway_shares.loc[ec_numbers, pathway].to_numpy()
        axis.bar(
            positions,
            heights,
            bottom=cumulative,
            width=0.68,
            color=pathway_colors[pathway],
            edgecolor="white",
            linewidth=0.45,
            label=short_name(pathway),
            zorder=2,
        )
        cumulative += heights
    for position, percentage in zip(positions, data["Pathways with EC (%)"]):
        axis.text(
            position,
            101.2,
            f"{percentage:.1f}%",
            ha="center",
            va="bottom",
            rotation=90,
            fontsize=7,
            weight="bold",
            color=INK,
            clip_on=False,
            zorder=6,
        )
    axis.plot(
        positions,
        data["EC sensitivity (%)"],
        color=SENSITIVITY_COLOR,
        marker="o",
        linewidth=2,
        markersize=4.5,
        label="EC sensitivity",
        zorder=4,
    )
    axis.plot(
        positions,
        data["Mean pathway precision (%)"],
        color=PRECISION_COLOR,
        marker="s",
        linewidth=1.8,
        markersize=4,
        label="Mean precision of pathways containing EC (context)",
        zorder=4,
    )
    axis.set_ylim(0, 108)
    axis.set_ylabel("Percentage (%)")
    axis.set_xticks(positions, data["EC number"], rotation=58, ha="right")
    axis.set_title(
        f"Pathway composition of EC groups and associated performance (page {page}/{pages})",
        loc="left",
        weight="bold",
        pad=40,
    )
    metric_handles = [
        Line2D([], [], color=SENSITIVITY_COLOR, marker="o", linewidth=2, label="EC sensitivity"),
        Line2D(
            [],
            [],
            color=PRECISION_COLOR,
            marker="s",
            linewidth=2,
            label="Mean precision of pathways containing EC (context)",
        ),
    ]
    figure.legend(
        handles=metric_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.155),
        ncol=2,
        fontsize=8,
    )
    pathway_handles = [
        plt.Rectangle((0, 0), 1, 1, color=pathway_colors[pathway], label=short_name(pathway))
        for pathway in pathway_shares.columns
    ]
    figure.legend(
        handles=pathway_handles,
        title="Pathway contribution to each 100% EC bar",
        loc="lower center",
        bbox_to_anchor=(0.5, 0.035),
        ncol=5,
        fontsize=7.5,
        title_fontsize=8,
    )
    axis.grid(axis="x", visible=False)
    axis.spines[["top", "right"]].set_visible(False)
    figure.text(
        0.01,
        0.01,
        "Bars show each pathway's share of reference reactions carrying the EC and sum to 100%. Labels above bars show the percentage of 14 pathways containing the EC. Precision is pathway context, not EC-specific precision.",
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.22, 1, 0.94))
    return figure


def plot_ec_prevalence_pages(
    ec_summary: pd.DataFrame,
    pathway_shares: pd.DataFrame,
    pathway_colors: dict[str, str],
    output_dir: Path,
    ec_per_page: int,
) -> None:
    pages = math.ceil(len(ec_summary) / ec_per_page)
    pdf_path = output_dir / "plot3_ec_prevalence_with_metric_lines_all_pages.pdf"
    with PdfPages(pdf_path) as pdf:
        for page, start in enumerate(range(0, len(ec_summary), ec_per_page), start=1):
            page_data = ec_summary.iloc[start : start + ec_per_page]
            figure = draw_ec_page(page_data, pathway_shares, pathway_colors, page, pages)
            pdf.savefig(figure, bbox_inches="tight")
            figure.savefig(
                output_dir / f"plot3_ec_prevalence_with_metric_lines_page_{page:02d}.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(figure)


def write_color_key(ec_colors: dict[str, str], output_dir: Path) -> None:
    pd.DataFrame(
        sorted(ec_colors.items()), columns=["EC number", "Bar color (hex)"]
    ).to_csv(output_dir / "ec_color_key.csv", index=False)


def write_pathway_color_key(pathway_colors: dict[str, str], output_dir: Path) -> None:
    pd.DataFrame(
        [(pathway, pathway_colors[pathway]) for pathway in sorted(pathway_colors)],
        columns=["Pathway", "Plot 3 bar color (hex)"],
    ).to_csv(output_dir / "pathway_color_key.csv", index=False)


def aggregate_reaction_metrics_by_ec(
    reaction_data: pd.DataFrame, level: int
) -> pd.DataFrame:
    expanded_rows = []
    for row in reaction_data.itertuples(index=False):
        ec_numbers = {
            ".".join(ec_number.strip().split(".")[:level])
            for ec_number in str(row[2]).split(";")
            if ec_number.strip() not in EXCLUDED_EC_VALUES
        }
        total_runs = row[3] + row[4] + row[5]
        for ec_number in ec_numbers:
            expanded_rows.append(
                {
                    "Pathway": row[0],
                    "Reaction ID": row[1],
                    "EC number": ec_number,
                    "Fully predicted runs": row[3],
                    "Recovered runs": row[3] + row[4],
                    "Total runs": total_runs,
                }
            )
    expanded = pd.DataFrame(expanded_rows).drop_duplicates(
        ["Pathway", "Reaction ID", "EC number"]
    )
    total_reference_reactions = sum(PATHWAY_REACTION_COUNTS.values())
    rows = []
    for ec_number, group in expanded.groupby("EC number"):
        reaction_count = len(group)
        rows.append(
            {
                "EC number": ec_number,
                "Reaction count": reaction_count,
                "Reaction share (%)": 100 * reaction_count / total_reference_reactions,
                "Sensitivity (%)": 100
                * group["Recovered runs"].sum()
                / group["Total runs"].sum(),
                "Full-prediction rate (%)": 100
                * group["Fully predicted runs"].sum()
                / group["Total runs"].sum(),
                "Mean pathway precision (%)": np.average(
                    [PATHWAY_METRICS[pathway][1] for pathway in group["Pathway"]]
                ),
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["Reaction count", "EC number"], ascending=[False, True]
    )


def draw_ec_metric_page(
    data: pd.DataFrame, level: int, page: int, pages: int
) -> plt.Figure:
    positions = np.arange(len(data))
    figure, left_axis = plt.subplots(figsize=(15.5, 7.7))
    right_axis = left_axis.twinx()

    left_axis.plot(
        positions,
        data["Reaction share (%)"],
        color="#C69B18",
        marker="D",
        linewidth=1.8,
        markersize=4,
        label="Reaction share",
    )
    left_axis.plot(
        positions,
        data["Sensitivity (%)"],
        color=SENSITIVITY_COLOR,
        marker="o",
        linewidth=2.1,
        markersize=4.5,
        label="Sensitivity",
    )
    left_axis.plot(
        positions,
        data["Mean pathway precision (%)"],
        color=PRECISION_COLOR,
        marker="s",
        linewidth=1.8,
        markersize=4,
        label="Mean pathway precision (context)",
    )
    left_axis.plot(
        positions,
        data["Full-prediction rate (%)"],
        color="#5267A8",
        marker="^",
        linewidth=1.8,
        markersize=4.5,
        label="Full-prediction rate (accuracy proxy)",
    )
    right_axis.plot(
        positions,
        data["Reaction count"],
        color=INK,
        marker="o",
        linewidth=2.2,
        markersize=4.5,
        label="Reaction count",
    )

    left_axis.set_ylim(0, 104)
    right_axis.set_ylim(bottom=0)
    left_axis.set_ylabel("Percentage (%)")
    right_axis.set_ylabel("Number of reference reactions")
    left_axis.set_xticks(positions, data["EC number"], rotation=58, ha="right")
    left_axis.set_title(
        f"Level-{level} EC reaction coverage and performance (page {page}/{pages})",
        loc="left",
        weight="bold",
    )
    percentage_handles, percentage_labels = left_axis.get_legend_handles_labels()
    count_handles, count_labels = right_axis.get_legend_handles_labels()
    figure.legend(
        percentage_handles + count_handles,
        percentage_labels + count_labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.96),
        ncol=3,
        fontsize=8,
    )
    left_axis.grid(axis="x", visible=False)
    left_axis.spines["top"].set_visible(False)
    right_axis.spines["top"].set_visible(False)
    figure.text(
        0.01,
        0.01,
        "Reaction share uses all 1,640 evaluated pathway reactions as denominator. Precision is pathway context; full-prediction rate is a strict recovery proxy, not true EC accuracy.",
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.05, 1, 0.9))
    return figure


def plot_ec_metric_pages(
    data: pd.DataFrame, level: int, output_dir: Path, ec_per_page: int
) -> None:
    stem = f"plot4_ec_level_{level}_reaction_and_performance_metrics"
    for stale_page in output_dir.glob(f"{stem}_page_*.png"):
        stale_page.unlink()
    pages = math.ceil(len(data) / ec_per_page)
    with PdfPages(output_dir / f"{stem}.pdf") as pdf:
        for page, start in enumerate(range(0, len(data), ec_per_page), start=1):
            page_data = data.iloc[start : start + ec_per_page]
            figure = draw_ec_metric_page(page_data, level, page, pages)
            pdf.savefig(figure, bbox_inches="tight")
            figure.savefig(
                output_dir / f"{stem}_page_{page:02d}.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(figure)
    data.to_csv(output_dir / f"{stem}.csv", index=False)


def main() -> None:
    args = parse_args()
    if args.ec_per_page < 5:
        raise ValueError("--ec-per-page must be at least 5")
    if args.metric_ec_per_page < 5:
        raise ValueError("--metric-ec-per-page must be at least 5")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.edgecolor": INK,
            "axes.linewidth": 0.7,
            "grid.color": "#DDE3E4",
            "grid.linewidth": 0.6,
            "legend.frameon": False,
        }
    )
    ec_data = load_ec_data(args.ec_csv)
    reaction_data = load_reaction_data(args.reaction_csv)
    shares = ec_assignment_shares(ec_data)
    ec_colors = make_ec_colors(shares.columns.tolist())
    pathway_shares = ec_pathway_shares(ec_data)
    pathway_colors = make_ec_colors(pathway_shares.columns.tolist())
    plot_horizontal_pathways(shares, ec_colors, args.output_dir)
    plot_vertical_pathways(shares, ec_colors, args.output_dir)
    plot_ec_prevalence_pages(
        aggregate_ec_metrics(ec_data),
        pathway_shares,
        pathway_colors,
        args.output_dir,
        args.ec_per_page,
    )
    write_color_key(ec_colors, args.output_dir)
    write_pathway_color_key(pathway_colors, args.output_dir)
    for level in (1, 2, 3, 4):
        plot_ec_metric_pages(
            aggregate_reaction_metrics_by_ec(reaction_data, level),
            level,
            args.output_dir,
            args.metric_ec_per_page,
        )
    for level in (3, 2, 1):
        level_data = aggregate_ec_level(ec_data, level)
        level_shares = ec_assignment_shares(level_data)
        level_colors = make_ec_colors(level_shares.columns.tolist())
        plot_horizontal_pathways(
            level_shares,
            level_colors,
            args.output_dir,
            output_stem=f"plot1_horizontal_pathways_ec_level_{level}",
            plot_label=f"Plot 1, EC level {level}",
            title=f"Level-{level} EC composition and LipidNet pathway performance",
        )
        plot_vertical_pathways(
            level_shares,
            level_colors,
            args.output_dir,
            output_stem=f"plot2_vertical_pathways_ec_level_{level}",
            plot_label=f"Plot 2, EC level {level}",
            title=f"Level-{level} EC composition with pathway sensitivity and precision",
        )
        pd.DataFrame(
            sorted(level_colors.items()),
            columns=[f"Level-{level} EC number", "Bar color (hex)"],
        ).to_csv(args.output_dir / f"ec_level_{level}_color_key.csv", index=False)
    print(f"Wrote requested plots to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()