"""Plot pathway composition by ordered EC-effect plateau at levels 1-4."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from plot_requested_ec_views import (
    EXCLUDED_EC_VALUES,
    INK,
    PATHWAY_METRICS,
    PATHWAY_REACTION_COUNTS,
    PRECISION_COLOR,
    SENSITIVITY_COLOR,
    short_name,
)


PLATEAU_COLORS = [
    "#A33B20",
    "#D06B36",
    "#E4A64A",
    "#E5D76E",
    "#AFCB72",
    "#65AD7C",
    "#2D8D83",
    "#347A9A",
    "#4D65A5",
    "#71589B",
    "#95558A",
    "#B2576B",
    "#CF7771",
]
UNASSIGNED_COLOR = "#C9CED0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ec-csv", type=Path, default=Path("lipidnet_ec_validation_by_ec.csv")
    )
    parser.add_argument(
        "--ordered-statistics",
        type=Path,
        default=Path("ec_ordered_effect_plots/ordered_ec_effect_statistics.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("plateau_pathway_plots")
    )
    return parser.parse_args()


def plateau_label(plateau: str, mean_effect: float) -> str:
    if not plateau:
        return "Transition/unassigned"
    return f"{plateau} ({mean_effect:+.1f} pp)"


def build_plateau_mapping(
    ordered_statistics: pd.DataFrame, level: int
) -> tuple[dict[str, str], list[str], dict[str, float]]:
    level_data = ordered_statistics[ordered_statistics["EC level"] == level].copy()
    level_data["EC group"] = level_data["EC group"].astype(str)
    effect_by_plateau = (
        level_data[level_data["Plateau"] != ""]
        .groupby("Plateau")["Mean effect (pp)"]
        .mean()
        .to_dict()
    )
    ordered_plateaus = (
        level_data[level_data["Plateau"] != ""]
        .groupby("Plateau", as_index=False)
        .agg(first_order=("Order", "min"))
        .sort_values("first_order")["Plateau"]
        .tolist()
    )
    mapping = {
        row["EC group"]: plateau_label(
            str(row["Plateau"]), effect_by_plateau.get(str(row["Plateau"]), 0.0)
        )
        if row["Plateau"]
        else "Transition/unassigned"
        for _, row in level_data.iterrows()
    }
    labels = [
        plateau_label(plateau, effect_by_plateau[plateau])
        for plateau in ordered_plateaus
    ]
    if "Transition/unassigned" in mapping.values():
        labels.append("Transition/unassigned")
    label_effects = {
        plateau_label(plateau, effect_by_plateau[plateau]): effect_by_plateau[plateau]
        for plateau in ordered_plateaus
    }
    return mapping, labels, label_effects


def build_plateau_shares(
    ec_data: pd.DataFrame, mapping: dict[str, str], level: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    reaction_sets: dict[tuple[str, str], set[str]] = {}
    for row in ec_data.itertuples(index=False, name=None):
        pathway = str(row[0])
        ec_number = str(row[1]).strip()
        if ec_number in EXCLUDED_EC_VALUES:
            continue
        grouped_ec = ".".join(ec_number.split(".")[:level])
        category = mapping.get(grouped_ec, "Transition/unassigned")
        reaction_ids = {
            reaction_id.strip()
            for reaction_id in str(row[4]).split(";")
            if reaction_id.strip()
        }
        reaction_sets.setdefault((pathway, category), set()).update(reaction_ids)
    counts = pd.DataFrame(
        [
            {"Pathway": pathway, "Category": category, "Reactions": len(reactions)}
            for (pathway, category), reactions in reaction_sets.items()
        ]
    ).pivot_table(
        index="Pathway", columns="Category", values="Reactions", fill_value=0
    )
    shares = counts.div(counts.sum(axis=1), axis=0) * 100
    return shares, counts


def category_colors(labels: list[str]) -> dict[str, str]:
    colors = {
        label: PLATEAU_COLORS[index % len(PLATEAU_COLORS)]
        for index, label in enumerate(labels)
        if label != "Transition/unassigned"
    }
    if "Transition/unassigned" in labels:
        colors["Transition/unassigned"] = UNASSIGNED_COLOR
    return colors


def plot_horizontal(
    shares: pd.DataFrame,
    labels: list[str],
    colors: dict[str, str],
    level: int,
    output_dir: Path,
) -> None:
    pathway_order = sorted(
        shares.index, key=lambda pathway: (PATHWAY_METRICS[pathway][0], pathway)
    )
    dense_legend = len(labels) > 10
    figure = plt.figure(figsize=(15.2, 9.2 if dense_legend else 8.2))
    legend_bottom = 0.065 if dense_legend else 0.045
    plot_bottom = 0.38 if dense_legend else 0.22
    grid = figure.add_gridspec(1, 2, width_ratios=[5.6, 1.9], wspace=0.025)
    axis = figure.add_subplot(grid[0, 0])
    table_axis = figure.add_subplot(grid[0, 1], sharey=axis)
    positions = np.arange(len(pathway_order))
    cumulative = np.zeros(len(pathway_order))
    for label in labels:
        widths = shares.reindex(columns=labels, fill_value=0).loc[pathway_order, label]
        axis.barh(
            positions,
            widths,
            left=cumulative,
            height=0.72,
            color=colors[label],
            edgecolor="white",
            linewidth=0.35,
        )
        cumulative += widths.to_numpy()
    axis.set_xlim(0, 100)
    axis.set_yticks(positions, [short_name(pathway) for pathway in pathway_order])
    axis.set_xlabel("Share of EC-associated reactions assigned to effect plateau (%)")
    axis.set_title(
        f"Level-{level} EC-effect plateau composition by pathway",
        loc="left",
        weight="bold",
    )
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
            str(PATHWAY_REACTION_COUNTS[pathway]),
            ha="center",
            va="center",
        )
        if position % 2 == 0:
            table_axis.axhspan(position - 0.36, position + 0.36, color="#F2F4F4", zorder=-1)
    table_axis.axvline(1, color="#D5DADB", linewidth=0.7)
    table_axis.axvline(2, color="#D5DADB", linewidth=0.7)
    table_axis.spines[["top", "right", "bottom", "left"]].set_visible(False)
    table_axis.grid(False)
    figure.legend(
        handles=[plt.Rectangle((0, 0), 1, 1, color=colors[label], label=label) for label in labels],
        loc="lower center",
        bbox_to_anchor=(0.5, legend_bottom),
        ncol=5 if dense_legend else min(5, len(labels)),
        fontsize=8,
        title="Ordered EC-effect plateau (mean effect)",
        title_fontsize=8,
    )
    figure.text(
        0.01,
        0.002,
        "Reactions are deduplicated within each pathway-plateau. Transition/unassigned contains EC groups outside detected plateaus.",
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, plot_bottom, 1, 1))
    stem = output_dir / f"plateau_plot1_horizontal_pathways_ec_level_{level}"
    figure.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white", bbox_inches="tight")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(figure)


def plot_vertical(
    shares: pd.DataFrame,
    labels: list[str],
    colors: dict[str, str],
    level: int,
    output_dir: Path,
) -> None:
    pathway_order = sorted(
        shares.index, key=lambda pathway: (PATHWAY_METRICS[pathway][0], pathway)
    )
    positions = np.arange(len(pathway_order))
    figure, axis = plt.subplots(figsize=(15.5, 8.8))
    cumulative = np.zeros(len(pathway_order))
    aligned = shares.reindex(columns=labels, fill_value=0)
    for label in labels:
        heights = aligned.loc[pathway_order, label].to_numpy()
        axis.bar(
            positions,
            heights,
            bottom=cumulative,
            width=0.72,
            color=colors[label],
            edgecolor="white",
            linewidth=0.35,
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
    axis.set_xticks(
        positions,
        [short_name(pathway) for pathway in pathway_order],
        rotation=52,
        ha="right",
    )
    axis.set_title(
        f"Level-{level} EC-effect plateau composition and pathway performance",
        loc="left",
        weight="bold",
        pad=28,
    )
    metric_handles = [
        Line2D([], [], color=SENSITIVITY_COLOR, marker="o", linewidth=2, label="Pathway sensitivity"),
        Line2D([], [], color=PRECISION_COLOR, marker="s", linewidth=2, label="Pathway precision"),
    ]
    figure.legend(handles=metric_handles, loc="upper right", bbox_to_anchor=(0.985, 0.985), ncol=2)
    figure.legend(
        handles=[plt.Rectangle((0, 0), 1, 1, color=colors[label], label=label) for label in labels],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.02),
        ncol=min(5, len(labels)),
        fontsize=8,
        title="Ordered EC-effect plateau (mean effect)",
        title_fontsize=8,
    )
    axis.grid(axis="x", visible=False)
    axis.spines[["top", "right"]].set_visible(False)
    figure.text(
        0.01,
        0.002,
        "Stacked bars show plateau composition among EC-associated reactions; transition/unassigned denotes EC groups outside detected plateaus.",
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.14, 1, 1))
    stem = output_dir / f"plateau_plot2_vertical_pathways_ec_level_{level}"
    figure.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white", bbox_inches="tight")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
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
    ec_data = pd.read_csv(args.ec_csv, keep_default_na=False)
    ordered_statistics = pd.read_csv(
        args.ordered_statistics,
        keep_default_na=False,
        dtype={"EC group": str},
    )
    composition_rows = []
    for level in range(1, 5):
        mapping, labels, _ = build_plateau_mapping(ordered_statistics, level)
        shares, counts = build_plateau_shares(ec_data, mapping, level)
        colors = category_colors(labels)
        plot_horizontal(shares, labels, colors, level, args.output_dir)
        plot_vertical(shares, labels, colors, level, args.output_dir)
        for pathway in shares.index:
            for label in labels:
                composition_rows.append(
                    {
                        "EC level": level,
                        "Pathway": pathway,
                        "Plateau": label,
                        "Unique reactions": int(counts.get(label, pd.Series(dtype=float)).get(pathway, 0)),
                        "Composition (%)": shares.get(label, pd.Series(dtype=float)).get(pathway, 0.0),
                    }
                )
    pd.DataFrame(composition_rows).to_csv(
        args.output_dir / "pathway_plateau_composition.csv", index=False
    )
    print(f"Wrote plateau-composition pathway plots to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()