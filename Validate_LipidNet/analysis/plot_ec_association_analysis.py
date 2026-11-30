"""Test and plot EC-family associations with LipidNet reaction sensitivity."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from scipy.stats import spearmanr


PATHWAY_SENSITIVITY = {
    "Eicosanoid metabolism": 77.0,
    "Fatty acid oxidation": 54.0,
    "Fatty acid synthesis": 71.0,
    "Glycerophospholipid metabolism": 39.0,
    "Glycosphingolipid metabolism": 90.0,
    "Inositol phosphate metabolism": 86.0,
    "N-glycan degradation": 50.0,
    "N-glycan metabolism": 72.0,
    "N-glycan synthesis": 76.0,
    "O-glycan metabolism": 89.0,
    "Phosphatidylinositol phosphate metabolism": 92.0,
    "Sphingolipid metabolism": 91.0,
    "Steroid metabolism": 80.0,
    "Triacylglycerol synthesis": 86.0,
}
PATHWAY_SHORT_NAMES = {
    "Glycerophospholipid metabolism": "Glycerophospholipid",
    "Phosphatidylinositol phosphate metabolism": "PIP metabolism",
    "Glycosphingolipid metabolism": "Glycosphingolipid",
    "Inositol phosphate metabolism": "Inositol phosphate",
    "Triacylglycerol synthesis": "Triacylglycerol",
}
EXCLUDED_ECS = {"", "N/A", "Error"}
LOW_COLOR = "#C7543D"
HIGH_COLOR = "#087F8C"
NEUTRAL_COLOR = "#B8C1C3"
INK = "#263238"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reaction-csv",
        type=Path,
        default=Path("lipidnet_ec_validation_by_reaction.csv"),
    )
    parser.add_argument(
        "--ec-csv", type=Path, default=Path("lipidnet_ec_validation_by_ec.csv")
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("ec_association_plots")
    )
    parser.add_argument("--permutations", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=20_260_915)
    parser.add_argument("--minimum-reactions", type=int, default=5)
    return parser.parse_args()


def configure_style() -> None:
    sns.set_theme(style="whitegrid", context="paper")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.edgecolor": INK,
            "axes.linewidth": 0.7,
            "grid.color": "#DFE4E5",
            "grid.linewidth": 0.6,
            "legend.frameon": False,
            "savefig.bbox": "tight",
        }
    )


def parse_ec_numbers(value: object, level: int) -> set[str]:
    return {
        ".".join(ec.strip().split(".")[:level])
        for ec in str(value).split(";")
        if ec.strip() not in EXCLUDED_ECS
    }


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    adjusted = np.empty(len(p_values), dtype=float)
    running_minimum = 1.0
    for reverse_index in range(len(p_values) - 1, -1, -1):
        rank = reverse_index + 1
        candidate = p_values[order[reverse_index]] * len(p_values) / rank
        running_minimum = min(running_minimum, candidate)
        adjusted[order[reverse_index]] = running_minimum
    return adjusted


def group_memberships(
    reaction_data: pd.DataFrame, level: int, minimum_reactions: int
) -> dict[str, set[int]]:
    memberships: dict[str, set[int]] = {}
    for index, ec_value in enumerate(reaction_data["EC numbers"]):
        for ec_number in parse_ec_numbers(ec_value, level):
            memberships.setdefault(ec_number, set()).add(index)
    return {
        ec_number: indexes
        for ec_number, indexes in memberships.items()
        if len(indexes) >= minimum_reactions
    }


def permutation_analysis(
    reaction_data: pd.DataFrame,
    permutations: int,
    seed: int,
    minimum_reactions: int,
) -> pd.DataFrame:
    sensitivity = reaction_data["Sensitivity across runs (%)"].to_numpy(float)
    pathways = reaction_data["Pathway"].to_numpy()
    pathway_means = pd.Series(sensitivity).groupby(pathways).transform("mean").to_numpy()
    residuals = sensitivity - pathway_means
    pathway_indexes = [
        np.flatnonzero(pathways == pathway) for pathway in pd.unique(pathways)
    ]
    random = np.random.default_rng(seed)
    results = []

    for level in range(1, 5):
        memberships = group_memberships(reaction_data, level, minimum_reactions)
        ec_numbers = sorted(memberships)
        membership_matrix = np.zeros(
            (len(ec_numbers), len(reaction_data)), dtype=np.float32
        )
        for group_index, ec_number in enumerate(ec_numbers):
            membership_matrix[group_index, list(memberships[ec_number])] = 1
        counts = membership_matrix.sum(axis=1)
        observed = (membership_matrix @ residuals) / counts
        exceedances = np.zeros(len(ec_numbers), dtype=int)

        batch_size = 250
        for start in range(0, permutations, batch_size):
            current_batch = min(batch_size, permutations - start)
            permuted = np.empty(
                (current_batch, len(reaction_data)), dtype=np.float32
            )
            for permutation_index in range(current_batch):
                shuffled = residuals.copy()
                for indexes in pathway_indexes:
                    shuffled[indexes] = random.permutation(shuffled[indexes])
                permuted[permutation_index] = shuffled
            null_effects = (permuted @ membership_matrix.T) / counts
            exceedances += (np.abs(null_effects) >= np.abs(observed)).sum(axis=0)

        p_values = (exceedances + 1) / (permutations + 1)
        q_values = benjamini_hochberg(p_values)
        for group_index, ec_number in enumerate(ec_numbers):
            indexes = np.array(sorted(memberships[ec_number]))
            results.append(
                {
                    "EC level": level,
                    "EC group": ec_number,
                    "Reactions": len(indexes),
                    "Pathways": len(set(pathways[indexes])),
                    "Raw sensitivity (%)": sensitivity[indexes].mean(),
                    "Pathway-adjusted effect (pp)": observed[group_index],
                    "Permutation p": p_values[group_index],
                    "FDR q": q_values[group_index],
                }
            )
    return pd.DataFrame(results)


def save_figure(figure: plt.Figure, output_dir: Path, stem: str) -> None:
    figure.savefig(output_dir / f"{stem}.png", dpi=300, facecolor="white")
    figure.savefig(output_dir / f"{stem}.pdf", facecolor="white")
    plt.close(figure)


def select_extremes(data: pd.DataFrame, per_direction: int) -> pd.DataFrame:
    significant = data[data["FDR q"] < 0.10]
    low = significant.nsmallest(per_direction, "Pathway-adjusted effect (pp)")
    high = significant.nlargest(per_direction, "Pathway-adjusted effect (pp)")
    return pd.concat([low, high]).drop_duplicates("EC group").sort_values(
        "Pathway-adjusted effect (pp)"
    )


def plot_adjusted_effects(results: pd.DataFrame, output_dir: Path) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(12.5, 10.5))
    for level, axis in zip(range(1, 5), axes.flat):
        selected = select_extremes(
            results[results["EC level"] == level], 5 if level < 4 else 8
        )
        positions = np.arange(len(selected))
        colors = np.where(
            selected["Pathway-adjusted effect (pp)"] < 0, LOW_COLOR, HIGH_COLOR
        )
        axis.hlines(
            positions,
            0,
            selected["Pathway-adjusted effect (pp)"],
            color=colors,
            linewidth=2,
        )
        axis.scatter(
            selected["Pathway-adjusted effect (pp)"],
            positions,
            s=30 + 2.2 * np.sqrt(selected["Reactions"]),
            color=colors,
            edgecolor="white",
            linewidth=0.6,
            zorder=3,
        )
        for position, (_, row) in zip(positions, selected.iterrows()):
            side = "left" if row["Pathway-adjusted effect (pp)"] < 0 else "right"
            offset = -1.2 if side == "left" else 1.2
            axis.text(
                row["Pathway-adjusted effect (pp)"] + offset,
                position,
                f'n={int(row["Reactions"])}',
                va="center",
                ha="right" if side == "left" else "left",
                fontsize=7,
            )
        axis.axvline(0, color=INK, linewidth=0.8)
        axis.set_yticks(positions, selected["EC group"])
        axis.set_title(f"EC level {level}", loc="left", weight="bold")
        axis.set_xlabel("Sensitivity relative to pathway mean (percentage points)")
        axis.grid(axis="y", visible=False)
        sns.despine(ax=axis, left=True)
    figure.suptitle(
        "EC families with pathway-adjusted low or high LipidNet sensitivity",
        x=0.04,
        ha="left",
        fontsize=14,
        weight="bold",
    )
    figure.text(
        0.04,
        0.01,
        "Only FDR q<0.10 groups are shown. Points are sized by reaction count; negative values indicate poorer recovery than other reactions in the same pathways.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.035, 1, 0.96))
    save_figure(figure, output_dir, "01_pathway_adjusted_ec_effects")


def plot_effect_vs_support(results: pd.DataFrame, output_dir: Path) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(12.5, 9.5), sharey=True)
    for level, axis in zip(range(1, 5), axes.flat):
        data = results[results["EC level"] == level].copy()
        data["Evidence"] = np.select(
            [
                (data["FDR q"] < 0.10) & (data["Pathway-adjusted effect (pp)"] < 0),
                (data["FDR q"] < 0.10) & (data["Pathway-adjusted effect (pp)"] > 0),
            ],
            ["Lower sensitivity", "Higher sensitivity"],
            default="Not FDR-supported",
        )
        palette = {
            "Lower sensitivity": LOW_COLOR,
            "Higher sensitivity": HIGH_COLOR,
            "Not FDR-supported": NEUTRAL_COLOR,
        }
        for evidence in ["Not FDR-supported", "Lower sensitivity", "Higher sensitivity"]:
            subset = data[data["Evidence"] == evidence]
            axis.scatter(
                subset["Reactions"],
                subset["Pathway-adjusted effect (pp)"],
                s=24 + 14 * subset["Pathways"],
                color=palette[evidence],
                alpha=0.8,
                edgecolor="white",
                linewidth=0.5,
            )
        labels = select_extremes(data, 3)
        for _, row in labels.iterrows():
            axis.annotate(
                row["EC group"],
                (row["Reactions"], row["Pathway-adjusted effect (pp)"]),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7,
            )
        axis.axhline(0, color=INK, linewidth=0.8)
        axis.set_xscale("log")
        axis.set_title(f"EC level {level}", loc="left", weight="bold")
        axis.set_xlabel("Number of reactions (log scale)")
        axis.set_ylabel("Pathway-adjusted sensitivity (pp)")
        sns.despine(ax=axis)
    handles = [
        Line2D([], [], marker="o", linestyle="none", color=color, label=label)
        for label, color in {
            "Lower sensitivity": LOW_COLOR,
            "Higher sensitivity": HIGH_COLOR,
            "Not FDR-supported": NEUTRAL_COLOR,
        }.items()
    ]
    figure.legend(handles=handles, loc="lower center", ncol=3)
    figure.suptitle(
        "Effect size, reaction support, and statistical evidence",
        x=0.04,
        ha="left",
        fontsize=14,
        weight="bold",
    )
    figure.tight_layout(rect=(0, 0.055, 1, 0.96))
    save_figure(figure, output_dir, "02_ec_effect_vs_reaction_support")


def plot_cross_pathway_heatmap(
    reaction_data: pd.DataFrame, results: pd.DataFrame, output_dir: Path
) -> None:
    level = 3
    selected = results[
        (results["EC level"] == level)
        & (results["FDR q"] < 0.10)
        & (results["Pathways"] >= 2)
    ].copy()
    selected = pd.concat(
        [
            selected.nsmallest(7, "Pathway-adjusted effect (pp)"),
            selected.nlargest(7, "Pathway-adjusted effect (pp)"),
        ]
    ).drop_duplicates("EC group")
    pathway_means = reaction_data.groupby("Pathway")[
        "Sensitivity across runs (%)"
    ].mean()
    rows = []
    for reaction in reaction_data.itertuples(index=False):
        residual = reaction[6] - pathway_means[reaction[0]]
        for ec_number in parse_ec_numbers(reaction[2], level):
            if ec_number in set(selected["EC group"]):
                rows.append((ec_number, reaction[0], residual))
    matrix = (
        pd.DataFrame(rows, columns=["EC group", "Pathway", "Residual"])
        .pivot_table(index="EC group", columns="Pathway", values="Residual", aggfunc="mean")
        .reindex(selected.sort_values("Pathway-adjusted effect (pp)")["EC group"])
    )
    matrix.columns = [PATHWAY_SHORT_NAMES.get(column, column) for column in matrix.columns]
    figure, axis = plt.subplots(figsize=(13.5, 7.5))
    sns.heatmap(
        matrix,
        cmap=sns.diverging_palette(18, 190, s=80, l=45, as_cmap=True),
        center=0,
        vmin=-60,
        vmax=60,
        linewidths=0.5,
        linecolor="white",
        mask=matrix.isna(),
        cbar_kws={"label": "Sensitivity relative to pathway mean (pp)"},
        ax=axis,
    )
    axis.set_xlabel("")
    axis.set_ylabel("Level-3 EC group")
    axis.set_title(
        "Cross-pathway consistency of selected level-3 EC effects",
        loc="left",
        weight="bold",
    )
    axis.tick_params(axis="x", rotation=55)
    figure.text(
        0.01,
        0.01,
        "Blank cells indicate that the EC group was not annotated in that pathway. Red indicates lower and teal higher sensitivity than the corresponding pathway mean.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 1))
    save_figure(figure, output_dir, "03_cross_pathway_level3_heatmap")


def plot_pathway_burden(ec_data: pd.DataFrame, output_dir: Path) -> None:
    valid = ec_data[~ec_data["EC number"].astype(str).isin(EXCLUDED_ECS)].copy()
    valid["Reference reactions with EC"] = pd.to_numeric(
        valid["Reference reactions with EC"]
    )
    valid["Sensitivity mean (%)"] = pd.to_numeric(valid["Sensitivity mean (%)"])
    rows = []
    for pathway, group in valid.groupby("Pathway"):
        burden = group.loc[
            group["Sensitivity mean (%)"] < 50, "Reference reactions with EC"
        ].sum() / group["Reference reactions with EC"].sum()
        rows.append(
            {
                "Pathway": pathway,
                "Sensitivity": PATHWAY_SENSITIVITY[pathway],
                "Low-sensitivity burden": burden,
            }
        )
    data = pd.DataFrame(rows)
    rho, p_value = spearmanr(data["Sensitivity"], data["Low-sensitivity burden"])
    figure, axis = plt.subplots(figsize=(8.5, 6.5))
    axis.scatter(
        100 * data["Low-sensitivity burden"],
        data["Sensitivity"],
        s=62,
        color=HIGH_COLOR,
        edgecolor="white",
        linewidth=0.7,
    )
    for _, row in data.iterrows():
        axis.annotate(
            PATHWAY_SHORT_NAMES.get(row["Pathway"], row["Pathway"]),
            (100 * row["Low-sensitivity burden"], row["Sensitivity"]),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=7.5,
        )
    axis.text(
        0.98,
        0.96,
        f"Spearman rho = {rho:.3f}\np = {p_value:.3f}, n = {len(data)}",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=10,
        bbox={"facecolor": "white", "edgecolor": "#CCD3D4", "pad": 6},
    )
    axis.set_xlabel("Reaction-membership burden in EC groups below 50% sensitivity (%)")
    axis.set_ylabel("Pathway sensitivity (%)")
    axis.set_title(
        "Descriptive relationship between poorly recovered EC groups and pathway sensitivity",
        loc="left",
        weight="bold",
    )
    sns.despine(ax=axis)
    figure.text(
        0.01,
        0.01,
        "Exploratory and partly outcome-derived: this correlation summarizes the pattern but is not an independent causal test.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 1))
    save_figure(figure, output_dir, "04_pathway_low_sensitivity_burden")


def main() -> None:
    args = parse_args()
    if args.permutations < 100:
        raise ValueError("--permutations must be at least 100")
    configure_style()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    reaction_data = pd.read_csv(args.reaction_csv, keep_default_na=False)
    results = permutation_analysis(
        reaction_data, args.permutations, args.seed, args.minimum_reactions
    )
    results.to_csv(args.output_dir / "ec_pathway_adjusted_statistics.csv", index=False)
    plot_adjusted_effects(results, args.output_dir)
    plot_effect_vs_support(results, args.output_dir)
    plot_cross_pathway_heatmap(reaction_data, results, args.output_dir)
    plot_pathway_burden(pd.read_csv(args.ec_csv, keep_default_na=False), args.output_dir)
    print(f"Wrote EC association plots to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()