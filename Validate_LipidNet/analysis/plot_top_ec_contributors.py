"""Analyze and plot the top positive and negative EC contributors to LipidNet sensitivity."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


POSITIVE_COLOR = "#087F8C"
NEGATIVE_COLOR = "#C7543D"
INK = "#263238"
EXCLUDED_ECS = {"", "N/A", "Error"}

EC_CLASS_NAMES = {
    "1": "1. Oxidoreductases",
    "2": "2. Transferases",
    "3": "3. Hydrolases",
    "4": "4. Lyases",
    "5": "5. Isomerases",
    "6": "6. Ligases",
    "7": "7. Translocases",
    "1.1": "1.1 Acting on CH-OH",
    "1.3": "1.3 Acting on CH-CH",
    "1.6": "1.6 Acting on NAD(P)H",
    "1.13": "1.13 Acting on single donors (oxygenases)",
    "1.14": "1.14 Acting on paired donors",
    "1.17": "1.17 Acting on CH or CH2",
    "2.1": "2.1 One-carbon transferases",
    "2.3": "2.3 Acyltransferases",
    "2.4": "2.4 Glycosyltransferases",
    "2.5": "2.5 Alkyl/aryl transferases",
    "2.7": "2.7 Phosphorus transferases (kinases)",
    "2.8": "2.8 Sulfur/CoA transferases",
    "3.1": "3.1 Esterases / Hydrolases",
    "3.2": "3.2 Glycosylases",
    "3.3": "3.3 Ether hydrolases",
    "3.4": "3.4 Peptidases",
    "3.5": "3.5 Non-peptide C-N hydrolases",
    "3.6": "3.6 Acid anhydride hydrolases",
    "3.9": "3.9 Phosphorus-nitrogen hydrolases",
    "4.1": "4.1 Carbon-carbon lyases",
    "4.2": "4.2 Carbon-oxygen lyases",
    "4.3": "4.3 Carbon-nitrogen lyases",
    "4.4": "4.4 Carbon-sulfur lyases",
    "4.6": "4.6 Phosphorus-oxygen lyases",
    "5.1": "5.1 Racemases and epimerases",
    "5.3": "5.3 Intramolecular oxidoreductases",
    "5.5": "5.5 Intramolecular lyases",
    "6.2": "6.2 Acid-thiol ligases (CoA ligases)",
    "6.4": "6.4 Carbon-carbon ligases",
    "1.3.8": "1.3.8 Acyl-CoA dehydrogenases",
    "2.3.1": "2.3.1 Acyltransferases (phospho/sphingo/glycerolipid)",
    "6.2.1": "6.2.1 Acid-thiol ligases (acyl-CoA synthetases)",
    "5.3.3": "5.3.3 Enoyl-CoA / steroid isomerases",
    "3.1.2": "3.1.2 Thiolester hydrolases (acyl-CoA hydrolases)",
    "3.1.1": "3.1.1 Carboxylic-ester hydrolases (lipases/phospholipases)",
    "3.1.3": "3.1.3 Phosphoric-monoester hydrolases (phosphatases)",
    "3.1.4": "3.1.4 Phosphoric-diester hydrolases (phospholipases C/D)",
    "1.14.19": "1.14.19 Fatty acid desaturases",
    "1.14.13": "1.14.13 Cytochrome P450 monooxygenases",
    "1.14.14": "1.14.14 Microsomal cytochrome P450 monooxygenases",
    "2.4.1": "2.4.1 Hexosyltransferases (glycolipid synthesis)",
    "2.7.1": "2.7.1 Phosphotransferases (kinases)",
    "2.7.8": "2.7.8 Phosphotransferases (sphingolipid / lipid synthesis)",
    "3.2.1": "3.2.1 Glycosidases (glycan / glycolipid degradation)",
    "4.1.2": "4.1.2 Aldehyde-lyases",
    "4.2.1": "4.2.1 Hydro-lyases (enoyl-CoA hydratases)",
    "2.3.1.16": "2.3.1.16 Acetyl-CoA C-acyltransferase (thiolase)",
    "2.3.1.9": "2.3.1.9 Acetoacetyl-CoA thiolase",
    "2.3.1.155": "2.3.1.155 Glycerophospholipid acyltransferase",
    "1.3.8.8": "1.3.8.8 Long-chain acyl-CoA dehydrogenase",
    "1.3.8.7": "1.3.8.7 Medium-chain acyl-CoA dehydrogenase",
    "6.2.1.3": "6.2.1.3 Long-chain-fatty-acid--CoA ligase",
    "5.3.3.8": "5.3.3.8 Dodecenoyl-CoA delta-isomerase",
    "3.1.2.3": "3.1.2.3 Hydroxyisobutyryl-CoA hydrolase",
    "3.1.2.27": "3.1.2.27 Choloyl-CoA hydrolase",
    "3.1.2.11": "3.1.2.11 Dodecanoyl-CoA hydrolase",
    "3.1.2.2": "3.1.2.2 Palmitoyl-CoA hydrolase",
    "3.1.1.32": "3.1.1.32 Phospholipase ABHD3",
    "3.1.1.4": "3.1.1.4 Phospholipase A2",
    "3.1.1.3": "3.1.1.3 Triacylglycerol lipase",
    "1.14.19.1": "1.14.19.1 Stearoyl-CoA desaturase",
    "1.14.13.54": "1.14.13.54 Ketosteroid hydroxylase",
    "5.5.1.4": "5.5.1.4 Prostaglandin-H2 D-isomerase",
    "1.13.99.1": "1.13.99.1 Inositol oxygenase",
    "3.3.2.6": "3.3.2.6 Leukotriene-A4 hydrolase",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reaction-csv",
        type=Path,
        default=Path("lipidnet_ec_validation_by_reaction.csv"),
    )
    parser.add_argument(
        "--ordered-statistics",
        type=Path,
        default=Path("ec_ordered_effect_plots_heuristic/ordered_ec_effect_statistics.csv"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("top_ec_contributions"),
    )
    parser.add_argument("--top-n", type=int, default=10)
    return parser.parse_args()


def parse_ec_numbers(value: object, level: int) -> set[str]:
    return {
        ".".join(ec.strip().split(".")[:level])
        for ec in str(value).split(";")
        if ec.strip() not in EXCLUDED_ECS
    }


def get_ec_description(ec_str: str) -> str:
    if ec_str in EC_CLASS_NAMES:
        return EC_CLASS_NAMES[ec_str]
    return f"EC {ec_str}"


def compute_ec_contributions(
    reaction_data: pd.DataFrame, ordered_stats: pd.DataFrame | None = None
) -> pd.DataFrame:
    sensitivity = reaction_data["Sensitivity across runs (%)"].to_numpy(float)
    pathways = reaction_data["Pathway"].to_numpy()
    pathway_means = (
        pd.Series(sensitivity).groupby(pathways).transform("mean").to_numpy(float)
    )
    residuals = sensitivity - pathway_means

    plateau_map = {}
    ci_low_map = {}
    ci_high_map = {}
    if ordered_stats is not None:
        for _, row in ordered_stats.iterrows():
            key = (int(row["EC level"]), str(row["EC group"]))
            plateau_map[key] = str(row["Plateau"]) if pd.notna(row["Plateau"]) else ""
            ci_low_map[key] = float(row["Bootstrap CI low (pp)"]) if pd.notna(row.get("Bootstrap CI low (pp)")) else np.nan
            ci_high_map[key] = float(row["Bootstrap CI high (pp)"]) if pd.notna(row.get("Bootstrap CI high (pp)")) else np.nan

    all_rows = []
    for level in range(1, 5):
        memberships: dict[str, list[int]] = {}
        for index, ec_val in enumerate(reaction_data["EC numbers"]):
            for ec in parse_ec_numbers(ec_val, level):
                memberships.setdefault(ec, []).append(index)

        level_rows = []
        for ec, idxs in memberships.items():
            n_reactions = len(idxs)
            annotated_pathways = sorted(set(pathways[idxs]))
            n_pathways = len(annotated_pathways)
            raw_sens = float(sensitivity[idxs].mean())
            adj_effect = float(residuals[idxs].mean())
            net_impact = n_reactions * adj_effect
            plateau_val = plateau_map.get((level, ec), "")
            ci_low = ci_low_map.get((level, ec), np.nan)
            ci_high = ci_high_map.get((level, ec), np.nan)

            level_rows.append(
                {
                    "EC level": level,
                    "EC group": ec,
                    "Description": get_ec_description(ec),
                    "Reactions": n_reactions,
                    "Pathways": n_pathways,
                    "Annotated pathways list": "; ".join(annotated_pathways),
                    "Raw sensitivity (%)": raw_sens,
                    "Pathway-adjusted effect (pp)": adj_effect,
                    "Net reaction impact": net_impact,
                    "Bootstrap CI low (pp)": ci_low,
                    "Bootstrap CI high (pp)": ci_high,
                    "Plateau": plateau_val,
                }
            )

        level_df = pd.DataFrame(level_rows)
        level_df["Effect rank (highest to lowest)"] = (
            level_df["Pathway-adjusted effect (pp)"].rank(ascending=False, method="min").astype(int)
        )
        level_df["Impact rank (highest to lowest)"] = (
            level_df["Net reaction impact"].rank(ascending=False, method="min").astype(int)
        )
        all_rows.append(level_df)

    return pd.concat(all_rows, ignore_index=True)


def compute_pathway_specific_drivers(reaction_data: pd.DataFrame) -> pd.DataFrame:
    sensitivity = reaction_data["Sensitivity across runs (%)"].to_numpy(float)
    pathways = reaction_data["Pathway"].to_numpy()
    pathway_means = (
        pd.Series(sensitivity).groupby(pathways).transform("mean").to_numpy(float)
    )
    residuals = sensitivity - pathway_means

    rows = []
    for pathway, group_idxs in reaction_data.groupby("Pathway").groups.items():
        idxs = list(group_idxs)
        p_sens = sensitivity[idxs]
        p_res = residuals[idxs]
        p_ecs = reaction_data.iloc[idxs]["EC numbers"].tolist()

        for level in [3, 4]:
            ec_map: dict[str, list[int]] = {}
            for loc_i, ec_val in enumerate(p_ecs):
                for ec in parse_ec_numbers(ec_val, level):
                    ec_map.setdefault(ec, []).append(loc_i)

            for ec, loc_idxs in ec_map.items():
                n = len(loc_idxs)
                eff = float(p_res[loc_idxs].mean())
                raw_s = float(p_sens[loc_idxs].mean())
                rows.append(
                    {
                        "Pathway": pathway,
                        "EC level": level,
                        "EC group": ec,
                        "Description": get_ec_description(ec),
                        "Reactions in pathway": n,
                        "Pathway mean sensitivity (%)": float(p_sens.mean()),
                        "EC raw sensitivity in pathway (%)": raw_s,
                        "Pathway-relative effect (pp)": eff,
                        "Pathway net impact": n * eff,
                    }
                )
    return pd.DataFrame(rows)


def plot_top_contributors_by_effect(
    contributions: pd.DataFrame, top_n: int, output_dir: Path
) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(14.5, 11.0))
    for level, axis in zip(range(1, 5), axes.flat):
        level_data = contributions[contributions["EC level"] == level].copy()
        n_show = min(top_n, len(level_data) // 2) if level < 3 else top_n
        top_pos = level_data.nlargest(n_show, "Pathway-adjusted effect (pp)")
        top_neg = level_data.nsmallest(n_show, "Pathway-adjusted effect (pp)")
        selected = (
            pd.concat([top_neg, top_pos])
            .drop_duplicates("EC group")
            .sort_values("Pathway-adjusted effect (pp)")
        )

        positions = np.arange(len(selected))
        effects = selected["Pathway-adjusted effect (pp)"].to_numpy()
        colors = np.where(effects < 0, NEGATIVE_COLOR, POSITIVE_COLOR)

        axis.hlines(positions, 0, effects, color=colors, linewidth=2.2, alpha=0.85)
        axis.scatter(
            effects,
            positions,
            s=45 + 1.8 * np.sqrt(selected["Reactions"]),
            color=colors,
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
        )

        for pos, (_, row) in zip(positions, selected.iterrows()):
            eff = row["Pathway-adjusted effect (pp)"]
            side = "left" if eff < 0 else "right"
            offset = -1.5 if side == "left" else 1.5
            axis.text(
                eff + offset,
                pos,
                f"n={row['Reactions']}",
                va="center",
                ha="right" if side == "left" else "left",
                fontsize=7.5,
                color="#37474F",
            )

        labels = [
            f"{row['EC group']} ({row['Description'][:28]}...)"
            if len(row["Description"]) > 30
            else f"{row['EC group']} ({row['Description']})"
            for _, row in selected.iterrows()
        ]
        axis.set_yticks(positions, labels, fontsize=7.5 if level >= 3 else 8.5)
        axis.axvline(0, color=INK, linewidth=0.9, linestyle="-")
        axis.set_xlabel("Pathway-adjusted sensitivity effect (pp)", fontsize=8.5)
        axis.set_title(
            f"EC Level {level}: Top Positive and Negative Effect Sizes",
            loc="left",
            weight="bold",
            fontsize=10.5,
        )
        axis.grid(axis="y", visible=False)
        sns.despine(ax=axis, left=True)

    figure.suptitle(
        "Top Positive vs Negative EC Contributors by Effect Size (Δ pp relative to pathway mean)",
        x=0.03,
        ha="left",
        fontsize=13,
        weight="bold",
    )
    figure.text(
        0.03,
        0.01,
        "Positive values (teal) indicate ECs recovered with higher sensitivity than other reactions in the same pathway; negative values (coral) indicate lower sensitivity bottlenecks. Points sized by reaction count n.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.035, 1, 0.96))
    save_plot(figure, output_dir, "01_top_ec_contributors_by_effect_size")


def plot_top_contributors_by_impact(
    contributions: pd.DataFrame, top_n: int, output_dir: Path
) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(14.5, 11.0))
    for level, axis in zip(range(1, 5), axes.flat):
        level_data = contributions[contributions["EC level"] == level].copy()
        n_show = min(top_n, len(level_data) // 2) if level < 3 else top_n
        top_pos = level_data.nlargest(n_show, "Net reaction impact")
        top_neg = level_data.nsmallest(n_show, "Net reaction impact")
        selected = (
            pd.concat([top_neg, top_pos])
            .drop_duplicates("EC group")
            .sort_values("Net reaction impact")
        )

        positions = np.arange(len(selected))
        impacts = selected["Net reaction impact"].to_numpy()
        colors = np.where(impacts < 0, NEGATIVE_COLOR, POSITIVE_COLOR)

        axis.hlines(positions, 0, impacts, color=colors, linewidth=2.4, alpha=0.85)
        axis.scatter(
            impacts,
            positions,
            s=45 + 1.8 * np.sqrt(selected["Reactions"]),
            color=colors,
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
        )

        for pos, (_, row) in zip(positions, selected.iterrows()):
            imp = row["Net reaction impact"]
            side = "left" if imp < 0 else "right"
            offset = -120 if side == "left" else 120
            axis.text(
                imp + offset,
                pos,
                f"n={row['Reactions']}, Δ={row['Pathway-adjusted effect (pp)']:+.1f}pp",
                va="center",
                ha="right" if side == "left" else "left",
                fontsize=7.0,
                color="#37474F",
            )

        labels = [
            f"{row['EC group']} ({row['Description'][:28]}...)"
            if len(row["Description"]) > 30
            else f"{row['EC group']} ({row['Description']})"
            for _, row in selected.iterrows()
        ]
        axis.set_yticks(positions, labels, fontsize=7.5 if level >= 3 else 8.5)
        axis.axvline(0, color=INK, linewidth=0.9, linestyle="-")
        axis.set_xlabel("Net Reaction Impact (Reactions × Δ pp)", fontsize=8.5)
        axis.set_title(
            f"EC Level {level}: Top Model-Wide Reaction Leverage Drivers",
            loc="left",
            weight="bold",
            fontsize=10.5,
        )
        axis.grid(axis="y", visible=False)
        sns.despine(ax=axis, left=True)

    figure.suptitle(
        "Top Positive vs Negative EC Contributors by Net Model Impact (Reaction Count × Effect Size)",
        x=0.03,
        ha="left",
        fontsize=13,
        weight="bold",
    )
    figure.text(
        0.03,
        0.01,
        "Net impact combines effect magnitude with reaction abundance to measure which enzymes contribute the most total correct vs missed reactions across the entire model.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.035, 1, 0.96))
    save_plot(figure, output_dir, "02_top_ec_contributors_by_net_impact")


def plot_level4_detailed(contributions: pd.DataFrame, output_dir: Path) -> None:
    level4 = contributions[contributions["EC level"] == 4].copy()
    top_pos = level4.nlargest(15, "Pathway-adjusted effect (pp)")
    top_neg = level4.nsmallest(15, "Pathway-adjusted effect (pp)")
    selected = (
        pd.concat([top_neg, top_pos])
        .drop_duplicates("EC group")
        .sort_values("Pathway-adjusted effect (pp)")
    )

    figure, axis = plt.subplots(figsize=(13.0, 10.5))
    positions = np.arange(len(selected))
    effects = selected["Pathway-adjusted effect (pp)"].to_numpy()
    colors = np.where(effects < 0, NEGATIVE_COLOR, POSITIVE_COLOR)

    axis.barh(positions, effects, color=colors, height=0.65, alpha=0.85, edgecolor="white")
    for pos, (_, row) in zip(positions, selected.iterrows()):
        eff = row["Pathway-adjusted effect (pp)"]
        raw = row["Raw sensitivity (%)"]
        n = row["Reactions"]
        side = "left" if eff < 0 else "right"
        offset = -1.2 if side == "left" else 1.2
        axis.text(
            eff + offset,
            pos,
            f"Raw={raw:.1f}%, n={n}",
            va="center",
            ha="right" if side == "left" else "left",
            fontsize=8,
            color="#263238",
            weight="semibold",
        )

    labels = [
        f"EC {row['EC group']} — {row['Description']}"
        for _, row in selected.iterrows()
    ]
    axis.set_yticks(positions, labels, fontsize=8)
    axis.axvline(0, color=INK, linewidth=0.9)
    axis.set_xlabel("Pathway-adjusted sensitivity effect (percentage points)", fontsize=9.5)
    axis.set_title(
        "Level-4 Specific Enzymes: Top 15 Positive and Top 15 Negative Drivers of Sensitivity",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    axis.grid(axis="y", visible=False)
    sns.despine(ax=axis, left=True)

    figure.text(
        0.02,
        0.01,
        "Bars show sensitivity relative to pathway average. Annotated text displays raw unadjusted recovery (%) and evaluated reaction count n.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.035, 1, 0.97))
    save_plot(figure, output_dir, "03_level4_top_drivers_detailed")


def plot_pathway_breakdown_heatmap(
    pathway_drivers: pd.DataFrame, output_dir: Path
) -> None:
    l3_drivers = pathway_drivers[pathway_drivers["EC level"] == 3].copy()
    top_ecs = (
        l3_drivers.groupby("EC group")["Pathway net impact"]
        .sum()
        .abs()
        .nlargest(20)
        .index.tolist()
    )
    subset = l3_drivers[l3_drivers["EC group"].isin(top_ecs)].copy()

    matrix = subset.pivot_table(
        index="EC group",
        columns="Pathway",
        values="Pathway-relative effect (pp)",
        aggfunc="mean",
    )
    labels = [f"{ec} ({get_ec_description(ec)[:25]})" for ec in matrix.index]

    figure, axis = plt.subplots(figsize=(14.0, 9.5))
    sns.heatmap(
        matrix,
        cmap=sns.diverging_palette(18, 190, s=80, l=45, as_cmap=True),
        center=0,
        vmin=-50,
        vmax=50,
        linewidths=0.5,
        linecolor="white",
        cbar_kws={"label": "Sensitivity relative to pathway mean (pp)"},
        ax=axis,
    )
    axis.set_yticklabels(labels, rotation=0, fontsize=8)
    axis.set_xlabel("")
    axis.set_ylabel("Level-3 EC Family", fontsize=9.5)
    axis.set_title(
        "Cross-Pathway Consistency of the Most Impactful Level-3 EC Families",
        loc="left",
        weight="bold",
        fontsize=12,
    )
    axis.tick_params(axis="x", rotation=45, labelsize=8.5)
    figure.tight_layout()
    save_plot(figure, output_dir, "04_cross_pathway_top_ec_heatmap")


def save_plot(figure: plt.Figure, output_dir: Path, stem: str) -> None:
    figure.savefig(output_dir / f"{stem}.png", dpi=300, facecolor="white", bbox_inches="tight")
    figure.savefig(output_dir / f"{stem}.pdf", facecolor="white", bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    reaction_data = pd.read_csv(args.reaction_csv, keep_default_na=False)
    ordered_stats = None
    if args.ordered_statistics.exists():
        ordered_stats = pd.read_csv(args.ordered_statistics, keep_default_na=False)

    contributions = compute_ec_contributions(reaction_data, ordered_stats)
    pathway_drivers = compute_pathway_specific_drivers(reaction_data)

    contributions.to_csv(
        args.output_dir / "all_ec_contributions_ranked.csv", index=False
    )

    top_effect_pos = contributions[contributions["Pathway-adjusted effect (pp)"] > 0].sort_values(
        ["EC level", "Pathway-adjusted effect (pp)"], ascending=[True, False]
    )
    top_effect_neg = contributions[contributions["Pathway-adjusted effect (pp)"] < 0].sort_values(
        ["EC level", "Pathway-adjusted effect (pp)"], ascending=[True, True]
    )
    top_effect_pos.to_csv(args.output_dir / "top_positive_ecs_by_effect.csv", index=False)
    top_effect_neg.to_csv(args.output_dir / "top_negative_ecs_by_effect.csv", index=False)

    top_impact_pos = contributions[contributions["Net reaction impact"] > 0].sort_values(
        ["EC level", "Net reaction impact"], ascending=[True, False]
    )
    top_impact_neg = contributions[contributions["Net reaction impact"] < 0].sort_values(
        ["EC level", "Net reaction impact"], ascending=[True, True]
    )
    top_impact_pos.to_csv(args.output_dir / "top_positive_ecs_by_impact.csv", index=False)
    top_impact_neg.to_csv(args.output_dir / "top_negative_ecs_by_impact.csv", index=False)

    pathway_drivers.to_csv(args.output_dir / "pathway_specific_ec_drivers.csv", index=False)

    plot_top_contributors_by_effect(contributions, args.top_n, args.output_dir)
    plot_top_contributors_by_impact(contributions, args.top_n, args.output_dir)
    plot_level4_detailed(contributions, args.output_dir)
    plot_pathway_breakdown_heatmap(pathway_drivers, args.output_dir)

    print(f"Successfully generated EC contribution analysis in {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
