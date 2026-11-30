"""Create clustered EC-by-pathway sensitivity heatmaps at EC levels 1-4."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage


EXCLUDED_ECS = {"", "N/A", "Error"}
PATHWAY_SHORT_NAMES = {
    "Glycerophospholipid metabolism": "Glycerophospholipid",
    "Phosphatidylinositol phosphate metabolism": "PIP metabolism",
    "Glycosphingolipid metabolism": "Glycosphingolipid",
    "Inositol phosphate metabolism": "Inositol phosphate",
    "Triacylglycerol synthesis": "Triacylglycerol",
}
FIGURE_HEIGHTS = {1: 7.0, 2: 12.0, 3: 18.0, 4: 52.0}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reaction-csv",
        type=Path,
        default=Path("lipidnet_ec_validation_by_reaction.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("ec_clustered_heatmaps")
    )
    parser.add_argument(
        "--association-statistics",
        type=Path,
        default=Path("ec_association_plots/ec_pathway_adjusted_statistics.csv"),
    )
    parser.add_argument(
        "--clusters",
        type=int,
        default=4,
        help="Exploratory maximum number of clusters reported for each axis.",
    )
    return parser.parse_args()


def parse_ec_numbers(value: object, level: int) -> set[str]:
    return {
        ".".join(ec.strip().split(".")[:level])
        for ec in str(value).split(";")
        if ec.strip() not in EXCLUDED_ECS
    }


def build_matrices(
    reaction_data: pd.DataFrame, level: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    pathway_means = reaction_data.groupby("Pathway")[
        "Sensitivity across runs (%)"
    ].mean()
    residual_rows = []
    for reaction in reaction_data.itertuples(index=False):
        pathway = reaction[0]
        residual = float(reaction[6]) - pathway_means[pathway]
        for ec_number in parse_ec_numbers(reaction[2], level):
            residual_rows.append(
                {
                    "EC group": ec_number,
                    "Pathway": pathway,
                    "Reaction ID": reaction[1],
                    "Residual": residual,
                }
            )
    expanded = pd.DataFrame(residual_rows).drop_duplicates(
        ["EC group", "Pathway", "Reaction ID"]
    )
    matrix = expanded.pivot_table(
        index="EC group",
        columns="Pathway",
        values="Residual",
        aggfunc="mean",
    )
    support = expanded.pivot_table(
        index="EC group",
        columns="Pathway",
        values="Reaction ID",
        aggfunc="nunique",
        fill_value=0,
    )
    pathway_order = sorted(reaction_data["Pathway"].unique())
    return matrix.reindex(columns=pathway_order), support.reindex(columns=pathway_order)


def calculate_linkage(values: np.ndarray) -> np.ndarray | None:
    if values.shape[0] < 2:
        return None
    return linkage(
        values,
        method="average",
        metric="euclidean",
        optimal_ordering=True,
    )


def cluster_summary(
    matrix: pd.DataFrame,
    support: pd.DataFrame,
    row_linkage: np.ndarray | None,
    column_linkage: np.ndarray | None,
    level: int,
    cluster_count: int,
) -> pd.DataFrame:
    rows = []
    row_order = leaves_list(row_linkage) if row_linkage is not None else np.arange(len(matrix))
    column_order = (
        leaves_list(column_linkage)
        if column_linkage is not None
        else np.arange(matrix.shape[1])
    )
    row_clusters = (
        fcluster(row_linkage, min(cluster_count, len(matrix)), criterion="maxclust")
        if row_linkage is not None
        else np.ones(len(matrix), dtype=int)
    )
    column_clusters = (
        fcluster(
            column_linkage,
            min(cluster_count, matrix.shape[1]),
            criterion="maxclust",
        )
        if column_linkage is not None
        else np.ones(matrix.shape[1], dtype=int)
    )
    row_ranks = {original: rank + 1 for rank, original in enumerate(row_order)}
    column_ranks = {original: rank + 1 for rank, original in enumerate(column_order)}
    for index, ec_group in enumerate(matrix.index):
        values = matrix.loc[ec_group]
        rows.append(
            {
                "EC level": level,
                "Axis": "EC group",
                "Item": ec_group,
                "Cluster": row_clusters[index],
                "Leaf order": row_ranks[index],
                "Observed cells": values.notna().sum(),
                "Reaction support": support.loc[ec_group].sum(),
                "Mean residual (pp)": values.mean(),
            }
        )
    for index, pathway in enumerate(matrix.columns):
        values = matrix[pathway]
        rows.append(
            {
                "EC level": level,
                "Axis": "Pathway",
                "Item": pathway,
                "Cluster": column_clusters[index],
                "Leaf order": column_ranks[index],
                "Observed cells": values.notna().sum(),
                "Reaction support": support[pathway].sum(),
                "Mean residual (pp)": values.mean(),
            }
        )
    return pd.DataFrame(rows)


def magnitude_summary(
    matrix: pd.DataFrame,
    support: pd.DataFrame,
    association_statistics: pd.DataFrame,
    level: int,
) -> pd.DataFrame:
    level_statistics = association_statistics[
        association_statistics["EC level"] == level
    ].copy()
    level_statistics["EC group"] = level_statistics["EC group"].astype(str)
    level_statistics = level_statistics.set_index("EC group")
    rows = []
    for ec_group, residual_row in matrix.iterrows():
        residuals = residual_row.dropna()
        if len(residuals) < 2:
            continue
        weights = support.loc[ec_group, residuals.index].to_numpy(float)
        values = residuals.to_numpy(float)
        weighted_mean = np.average(values, weights=weights)
        weighted_sd = np.sqrt(
            np.average((values - weighted_mean) ** 2, weights=weights)
        )
        positive_support = weights[values > 0].sum()
        negative_support = weights[values < 0].sum()
        dominant_fraction = max(positive_support, negative_support) / weights.sum()
        same_positive = bool(np.all(values > 0))
        same_negative = bool(np.all(values < 0))
        if same_positive and values.min() >= 5 and weighted_mean >= 10:
            category = "robust positive"
        elif same_negative and values.max() <= -5 and weighted_mean <= -10:
            category = "robust negative"
        elif same_positive or same_negative:
            category = "consistent weak"
        else:
            category = "heterogeneous"
        statistics = (
            level_statistics.loc[str(ec_group)]
            if str(ec_group) in level_statistics.index
            else None
        )
        rows.append(
            {
                "EC level": level,
                "EC group": ec_group,
                "Observed pathways": len(residuals),
                "Total reaction support": int(weights.sum()),
                "Support-weighted mean effect (pp)": weighted_mean,
                "Unweighted mean effect (pp)": values.mean(),
                "Support-weighted SD (pp)": weighted_sd,
                "Minimum effect (pp)": values.min(),
                "Maximum effect (pp)": values.max(),
                "Effect range (pp)": values.max() - values.min(),
                "Minimum absolute effect (pp)": np.abs(values).min(),
                "Dominant-direction support fraction": dominant_fraction,
                "Heterogeneity ratio": weighted_sd
                / (abs(weighted_mean) + weighted_sd)
                if abs(weighted_mean) + weighted_sd > 0
                else 0.0,
                "Magnitude-aware category": category,
                "Permutation p": statistics["Permutation p"]
                if statistics is not None
                else np.nan,
                "FDR q": statistics["FDR q"] if statistics is not None else np.nan,
                "Pathway effects": "; ".join(
                    f"{pathway}={effect:+.3f}"
                    for pathway, effect in residuals.items()
                ),
            }
        )
    return pd.DataFrame(rows)


def plot_clustered_heatmap(
    matrix: pd.DataFrame,
    row_linkage: np.ndarray | None,
    column_linkage: np.ndarray | None,
    level: int,
    output_dir: Path,
) -> None:
    display_matrix = matrix.copy()
    display_matrix.columns = [
        PATHWAY_SHORT_NAMES.get(pathway, pathway) for pathway in matrix.columns
    ]
    annotate = level <= 2
    grid = sns.clustermap(
        display_matrix,
        row_linkage=row_linkage,
        col_linkage=column_linkage,
        row_cluster=row_linkage is not None,
        col_cluster=column_linkage is not None,
        cmap=sns.diverging_palette(18, 190, s=80, l=45, as_cmap=True),
        center=0,
        vmin=-70,
        vmax=70,
        mask=display_matrix.isna(),
        linewidths=0.25 if level < 4 else 0,
        linecolor="white",
        figsize=(14.5, FIGURE_HEIGHTS[level]),
        dendrogram_ratio=(0.12, 0.13),
        colors_ratio=0.02,
        cbar_pos=(0.02, 0.82, 0.018, 0.12),
        cbar_kws={"label": "Sensitivity relative to pathway mean (pp)"},
        annot=annotate,
        fmt=".1f",
        annot_kws={"fontsize": 6},
        xticklabels=True,
        yticklabels=True,
    )
    grid.ax_heatmap.set_xlabel("")
    grid.ax_heatmap.set_ylabel(f"Level-{level} EC group")
    grid.ax_heatmap.tick_params(axis="x", rotation=55, labelsize=8)
    grid.ax_heatmap.tick_params(axis="y", labelsize=8 if level < 4 else 4.5)
    grid.fig.suptitle(
        f"Hierarchical clustering of all level-{level} EC groups and pathways",
        x=0.08,
        y=0.995,
        ha="left",
        fontsize=14,
        weight="bold",
    )
    grid.fig.text(
        0.08,
        0.004,
        "Average-linkage clustering on Euclidean distances after neutral-zero imputation. Blank heatmap cells denote EC-pathway combinations without annotated reactions.",
        fontsize=8,
        color="#526164",
    )
    stem = output_dir / f"clustered_all_ec_level_{level}_heatmap"
    grid.fig.savefig(stem.with_suffix(".png"), dpi=220, facecolor="white", bbox_inches="tight")
    grid.fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(grid.fig)


def main() -> None:
    args = parse_args()
    if args.clusters < 2:
        raise ValueError("--clusters must be at least 2")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="white", context="paper")
    reaction_data = pd.read_csv(args.reaction_csv, keep_default_na=False)
    association_statistics = pd.read_csv(
        args.association_statistics, keep_default_na=False
    )
    summaries = []
    magnitude_summaries = []
    for level in range(1, 5):
        matrix, support = build_matrices(reaction_data, level)
        imputed = matrix.fillna(0.0)
        row_linkage = calculate_linkage(imputed.to_numpy())
        column_linkage = calculate_linkage(imputed.to_numpy().T)
        plot_clustered_heatmap(
            matrix, row_linkage, column_linkage, level, args.output_dir
        )
        matrix.to_csv(args.output_dir / f"level_{level}_residual_matrix.csv")
        support.to_csv(args.output_dir / f"level_{level}_reaction_support.csv")
        summaries.append(
            cluster_summary(
                matrix,
                support,
                row_linkage,
                column_linkage,
                level,
                args.clusters,
            )
        )
        magnitude_summaries.append(
            magnitude_summary(
                matrix,
                support,
                association_statistics,
                level,
            )
        )
    pd.concat(summaries, ignore_index=True).to_csv(
        args.output_dir / "hierarchical_cluster_assignments.csv", index=False
    )
    pd.concat(magnitude_summaries, ignore_index=True).to_csv(
        args.output_dir / "cross_pathway_magnitude_statistics.csv", index=False
    )
    print(f"Wrote clustered heatmaps to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()