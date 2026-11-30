"""Compare LipidNet sensitivity at reaction and EC levels.

EC-level sensitivity is meaningful for reference reactions with EC annotations:
for each pathway and EC hierarchy level, each distinct EC group contributes one
mean sensitivity. This macro-average measures coverage of biochemical classes,
whereas reaction-level sensitivity measures coverage of reaction instances.
Precision is intentionally not computed because generated reactions without EC
annotations cannot be matched to the reference EC model.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import pearsonr, spearmanr

LEVELS = (1, 2, 3, 4)
EXCLUDED = {"", "N/A", "Error", "nan", "None"}
COLORS = {"reaction": "#D95F02", "ec": "#1B9E77", "weighted": "#7570B3"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reaction-csv", type=Path, default=Path("lipidnet_ec_validation_by_reaction.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("ec_level_sensitivity_analysis"))
    return parser.parse_args()


def split_ec_numbers(value: object) -> list[str]:
    if pd.isna(value):
        return []
    values = str(value).replace(";", ",").replace("|", ",").split(",")
    return [value.strip() for value in values if value.strip() not in EXCLUDED]


def expand_memberships(reactions: pd.DataFrame, level: int) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for row in reactions.itertuples(index=False):
        for ec in split_ec_numbers(getattr(row, "EC_numbers")):
            parts = ec.split(".")
            if len(parts) < level:
                continue
            rows.append(
                {
                    "Pathway": row.Pathway,
                    "Reaction ID": row.Reaction_ID,
                    "EC group": ".".join(parts[:level]),
                    "Sensitivity (%)": row.Sensitivity,
                }
            )
    return pd.DataFrame(rows).drop_duplicates(["Pathway", "Reaction ID", "EC group"])


def safe_percent(condition: pd.Series) -> float:
    return float(condition.mean() * 100) if len(condition) else np.nan


def entity_summary(values: pd.Series, label: str) -> dict[str, object]:
    return {
        "Entity level": label,
        "Entities": int(values.size),
        "Mean sensitivity (%)": values.mean(),
        "Median sensitivity (%)": values.median(),
        "SD (%)": values.std(),
        "Entities >= 50% (%)": safe_percent(values >= 50),
        "Entities >= 99.9% (%)": safe_percent(values >= 99.9),
        "Entities <= 0.1% (%)": safe_percent(values <= 0.1),
    }


def compute_metrics(reactions: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    memberships = {level: expand_memberships(reactions, level) for level in LEVELS}
    pathways = sorted(reactions["Pathway"].unique())
    pathway_rows: list[dict[str, object]] = []
    detail_rows: list[dict[str, object]] = []

    for pathway in pathways:
        pathway_reactions = reactions[reactions["Pathway"] == pathway]
        annotated = pathway_reactions[pathway_reactions["Reaction_ID"].isin(
            memberships[4].loc[memberships[4]["Pathway"] == pathway, "Reaction ID"]
        )]
        result: dict[str, object] = {
            "Pathway": pathway,
            "Total reactions": len(pathway_reactions),
            "EC-annotated reactions": len(annotated),
            "Annotation coverage (%)": len(annotated) / len(pathway_reactions) * 100,
            "Reaction sensitivity (all reactions) (%)": pathway_reactions["Sensitivity"].mean(),
            "Reaction sensitivity (EC-annotated reactions) (%)": annotated["Sensitivity"].mean(),
        }
        for level in LEVELS:
            current = memberships[level]
            current = current[current["Pathway"] == pathway]
            ec_means = current.groupby("EC group")["Sensitivity (%)"].mean()
            support = current.groupby("EC group")["Reaction ID"].nunique()
            result[f"L{level} unique EC groups"] = len(ec_means)
            result[f"L{level} EC sensitivity (macro) (%)"] = ec_means.mean()
            result[f"L{level} EC sensitivity (support-weighted) (%)"] = np.average(
                ec_means, weights=support.loc[ec_means.index]
            ) if len(ec_means) else np.nan
            result[f"L{level} EC groups >= 50% (%)"] = safe_percent(ec_means >= 50)
            for ec_group, value in ec_means.items():
                detail_rows.append(
                    {
                        "Pathway": pathway,
                        "EC level": level,
                        "EC group": ec_group,
                        "Reaction support": int(support[ec_group]),
                        "EC sensitivity (%)": value,
                    }
                )
        result["L4 macro gain vs reaction (pp)"] = (
            result["L4 EC sensitivity (macro) (%)"] - result["Reaction sensitivity (all reactions) (%)"]
        )
        pathway_rows.append(result)

    pathway_df = pd.DataFrame(pathway_rows)
    detail_df = pd.DataFrame(detail_rows)
    summary_rows = [entity_summary(reactions["Sensitivity"], "Reaction instances")]
    for level in LEVELS:
        ec_means = detail_df.loc[detail_df["EC level"] == level].groupby("EC group")["EC sensitivity (%)"].mean()
        summary_rows.append(entity_summary(ec_means, f"EC groups, level {level}"))
    summary_df = pd.DataFrame(summary_rows)
    return pathway_df, summary_df, detail_df


def save_figure(fig: plt.Figure, output_dir: Path, stem: str) -> None:
    fig.savefig(output_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_pathway_comparison(data: pd.DataFrame, output_dir: Path) -> None:
    ordered = data.sort_values("Reaction sensitivity (all reactions) (%)")
    y = np.arange(len(ordered))
    fig, ax = plt.subplots(figsize=(10, 7.5))
    for i, row in ordered.reset_index(drop=True).iterrows():
        x1 = row["Reaction sensitivity (all reactions) (%)"]
        x2 = row["L4 EC sensitivity (macro) (%)"]
        ax.plot([x1, x2], [i, i], color="#A0A7AD", lw=2)
    ax.scatter(ordered["Reaction sensitivity (all reactions) (%)"], y, s=65, color=COLORS["reaction"], label="Reaction-level")
    ax.scatter(ordered["L4 EC sensitivity (macro) (%)"], y, s=65, color=COLORS["ec"], label="EC-level macro")
    ax.set_yticks(y, ordered["Pathway"])
    ax.set_xlabel("Sensitivity (%)")
    ax.set_title("Pathway sensitivity: reaction instances versus EC groups", loc="left", weight="bold")
    ax.legend()
    sns.despine(ax=ax, left=True)
    save_figure(fig, output_dir, "01_reaction_vs_ec_sensitivity_dumbbell")


def plot_scatter(data: pd.DataFrame, output_dir: Path) -> None:
    x = data["Reaction sensitivity (all reactions) (%)"]
    y = data["L4 EC sensitivity (macro) (%)"]
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.scatter(x, y, s=data["L4 unique EC groups"] * 5 + 35, color=COLORS["ec"], edgecolor="#263238")
    lo, hi = min(x.min(), y.min()) - 3, max(x.max(), y.max()) + 3
    ax.plot([lo, hi], [lo, hi], "--", color="#7B8794", label="Identity")
    for _, row in data.iterrows():
        ax.annotate(row["Pathway"], (row["Reaction sensitivity (all reactions) (%)"], row["L4 EC sensitivity (macro) (%)"]), xytext=(4, 3), textcoords="offset points", fontsize=7)
    rho, rho_p = spearmanr(x, y)
    r, r_p = pearsonr(x, y)
    ax.text(0.03, 0.97, f"Spearman rho = {rho:.3f} (p = {rho_p:.3f})\nPearson r = {r:.3f} (p = {r_p:.3f})", transform=ax.transAxes, va="top", bbox={"facecolor": "white", "alpha": 0.85})
    ax.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="Reaction-level sensitivity (%)", ylabel="L4 EC macro sensitivity (%)")
    ax.set_title("Reaction-level and EC-level pathway sensitivity", loc="left", weight="bold")
    ax.legend()
    sns.despine(ax=ax)
    save_figure(fig, output_dir, "02_reaction_vs_ec_sensitivity_scatter")


def plot_hierarchy(data: pd.DataFrame, output_dir: Path) -> None:
    cols = ["Reaction sensitivity (all reactions) (%)"] + [f"L{level} EC sensitivity (macro) (%)" for level in (4, 3, 2, 1)]
    ordered = data.sort_values(cols[0], ascending=False)
    labels = ["Reaction", "EC L4", "EC L3", "EC L2", "EC L1"]
    fig, ax = plt.subplots(figsize=(10, 7))
    sns.heatmap(ordered[cols], annot=True, fmt=".1f", cmap="YlGnBu", vmin=0, vmax=100, xticklabels=labels, yticklabels=ordered["Pathway"], ax=ax, cbar_kws={"label": "Sensitivity (%)"})
    ax.set_title("Sensitivity across reaction and EC hierarchy levels", loc="left", weight="bold")
    save_figure(fig, output_dir, "03_hierarchical_ec_sensitivity_heatmap")


def plot_tiers(detail: pd.DataFrame, pathway: pd.DataFrame, output_dir: Path) -> pd.DataFrame:
    level4 = detail[detail["EC level"] == 4]
    rows = []
    for name, group in level4.groupby("Pathway"):
        values = group["EC sensitivity (%)"]
        rows.append({"Pathway": name, "0-25%": (values < 25).mean() * 100, "25-50%": ((values >= 25) & (values < 50)).mean() * 100, "50-75%": ((values >= 50) & (values < 75)).mean() * 100, "75-100%": (values >= 75).mean() * 100})
    tiers = pd.DataFrame(rows).merge(pathway[["Pathway", "Reaction sensitivity (all reactions) (%)"]], on="Pathway").sort_values("Reaction sensitivity (all reactions) (%)")
    fig, ax = plt.subplots(figsize=(10.5, 7))
    left = np.zeros(len(tiers))
    for column, color in zip(["0-25%", "25-50%", "50-75%", "75-100%"], ["#D73027", "#FDAE61", "#ABD9E9", "#2C7BB6"]):
        ax.barh(tiers["Pathway"], tiers[column], left=left, color=color, label=column)
        left += tiers[column].to_numpy()
    ax.set_xlabel("Share of unique level-4 EC groups (%)")
    ax.set_title("Level-4 EC recovery tiers by pathway", loc="left", weight="bold")
    ax.legend(title="EC sensitivity")
    sns.despine(ax=ax, left=True)
    save_figure(fig, output_dir, "04_pathway_ec_recovery_tiers")
    return tiers


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    reactions = pd.read_csv(args.reaction_csv, keep_default_na=False).rename(columns={"Reaction ID": "Reaction_ID", "EC numbers": "EC_numbers", "Sensitivity across runs (%)": "Sensitivity"})
    reactions["Sensitivity"] = pd.to_numeric(reactions["Sensitivity"], errors="coerce")
    reactions = reactions.dropna(subset=["Pathway", "Reaction_ID", "Sensitivity"])
    pathway, summary, detail = compute_metrics(reactions)
    pathway.to_csv(args.output_dir / "01_pathway_sensitivity_comparison.csv", index=False)
    summary.to_csv(args.output_dir / "02_model_wide_sensitivity_summary.csv", index=False)
    detail.to_csv(args.output_dir / "03_ec_group_sensitivity_details.csv", index=False)
    configure = sns.set_theme(style="whitegrid", context="paper")
    plot_pathway_comparison(pathway, args.output_dir)
    plot_scatter(pathway, args.output_dir)
    plot_hierarchy(pathway, args.output_dir)
    tier_table = plot_tiers(detail, pathway, args.output_dir)
    tier_table.to_csv(args.output_dir / "03_pathway_ec_tier_distribution.csv", index=False)
    detail[detail["EC level"] == 4].to_csv(
        args.output_dir / "04_level4_ec_sensitivity_details.csv", index=False
    )
    print(summary.to_string(index=False))
    print(f"Wrote results and figures to {args.output_dir}")


if __name__ == "__main__":
    main()
