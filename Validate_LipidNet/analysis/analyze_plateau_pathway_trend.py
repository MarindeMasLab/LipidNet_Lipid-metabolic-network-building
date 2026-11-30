"""Test whether level-4 EC plateau composition predicts pathway sensitivity."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr, rankdata, spearmanr

from plot_requested_ec_views import PATHWAY_METRICS, short_name


COLORS = {
    "index": "#3F6C8E",
    "effect": "#087F8C",
    "negative": "#C7543D",
    "plateau": "#B68A24",
    "ink": "#263238",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--composition-csv",
        type=Path,
        default=Path("plateau_pathway_plots/pathway_plateau_composition.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("plateau_trend_analysis")
    )
    parser.add_argument("--permutations", type=int, default=100_000)
    parser.add_argument("--seed", type=int, default=20_260_915)
    return parser.parse_args()


def monte_carlo_spearman(
    predictor: np.ndarray,
    outcome: np.ndarray,
    permutations: int,
    seed: int,
) -> tuple[float, float]:
    predictor_rank = rankdata(predictor)
    outcome_rank = rankdata(outcome)
    predictor_centered = predictor_rank - predictor_rank.mean()
    outcome_centered = outcome_rank - outcome_rank.mean()
    denominator = np.sqrt(
        np.sum(predictor_centered**2) * np.sum(outcome_centered**2)
    )
    if denominator == 0:
        return np.nan, np.nan
    observed = np.sum(predictor_centered * outcome_centered) / denominator
    random = np.random.default_rng(seed)
    exceedances = 0
    for _ in range(permutations):
        permuted = random.permutation(outcome_centered)
        statistic = np.sum(predictor_centered * permuted) / denominator
        exceedances += abs(statistic) >= abs(observed)
    return observed, (exceedances + 1) / (permutations + 1)


def pathway_scores(composition: pd.DataFrame, level: int) -> pd.DataFrame:
    level_data = composition[composition["EC level"] == level].copy()
    level_data["Plateau number"] = pd.to_numeric(
        level_data["Plateau"].str.extract(r"^P(\d+)")[0], errors="coerce"
    )
    level_data["Plateau effect (pp)"] = pd.to_numeric(
        level_data["Plateau"].str.extract(r"\(([+-]?\d+\.\d+) pp\)")[0],
        errors="coerce",
    )
    rows = []
    for pathway, group in level_data.groupby("Pathway"):
        assigned = group[group["Plateau number"].notna()].copy()
        if assigned.empty:
            continue
        assigned_mass = assigned["Composition (%)"].sum()
        weights = assigned["Composition (%)"] / assigned_mass
        negative_fraction = assigned.loc[
            assigned["Plateau effect (pp)"] < 0, "Composition (%)"
        ].sum() / assigned_mass
        neutral_fraction = assigned.loc[
            assigned["Plateau effect (pp)"].eq(0), "Composition (%)"
        ].sum() / assigned_mass
        positive_fraction = assigned.loc[
            assigned["Plateau effect (pp)"] > 0, "Composition (%)"
        ].sum() / assigned_mass
        plateau_position = np.sum(weights * assigned["Plateau number"])
        rows.append(
            {
                "EC level": level,
                "Pathway": pathway,
                "Pathway sensitivity (%)": PATHWAY_METRICS[pathway][0],
                "Assigned plateau mass (%)": assigned_mass,
                "Unassigned mass (%)": 100 - assigned_mass,
                "Plateau position trend score": plateau_position,
                "Weighted mean plateau number": plateau_position,
                "Weighted mean plateau effect (pp)": np.sum(
                    weights * assigned["Plateau effect (pp)"]
                ),
                "Negative plateau fraction": negative_fraction,
                "Near-neutral plateau fraction": neutral_fraction,
                "Positive plateau fraction": positive_fraction,
                "Positive-minus-negative balance": positive_fraction
                - negative_fraction,
            }
        )
    return pd.DataFrame(rows)


def test_statistics(
    scores: pd.DataFrame, permutations: int, seed: int
) -> pd.DataFrame:
    outcome = scores["Pathway sensitivity (%)"].to_numpy(float)
    predictors = [
        "Plateau position trend score",
        "Weighted mean plateau number",
        "Weighted mean plateau effect (pp)",
        "Negative plateau fraction",
        "Positive plateau fraction",
        "Positive-minus-negative balance",
        "Unassigned mass (%)",
    ]
    rows = []
    for index, predictor_name in enumerate(predictors):
        if predictor_name not in scores.columns:
            continue
        predictor = scores[predictor_name].to_numpy(float)
        rho, permutation_p = monte_carlo_spearman(
            predictor, outcome, permutations, seed + index
        )
        if np.ptp(predictor) == 0 or np.ptp(outcome) == 0:
            pearson_r, pearson_p = np.nan, np.nan
        else:
            pearson_r, pearson_p = pearsonr(predictor, outcome)
        rows.append(
            {
                "Predictor": predictor_name,
                "Spearman rho": rho,
                "Monte Carlo permutation p": permutation_p,
                "Pearson r": pearson_r,
                "Pearson p": pearson_p,
            }
        )

    plateau_position = scores["Plateau position trend score"].to_numpy(float)
    plateau_model = sm.OLS(outcome, sm.add_constant(plateau_position)).fit(cov_type="HC3")
    plateau_position_estimable = np.ptp(plateau_position) > 0
    rows.append(
        {
            "Predictor": "OLS: plateau position trend score",
            "Spearman rho": np.nan,
            "Monte Carlo permutation p": np.nan,
            "Pearson r": np.nan,
            "Pearson p": np.nan,
            "OLS slope": plateau_model.params[1] if plateau_position_estimable else np.nan,
            "OLS HC3 p": plateau_model.pvalues[1] if plateau_position_estimable else np.nan,
            "OLS R-squared": plateau_model.rsquared,
            "OLS CI low": plateau_model.conf_int()[1, 0] if plateau_position_estimable else np.nan,
            "OLS CI high": plateau_model.conf_int()[1, 1] if plateau_position_estimable else np.nan,
        }
    )

    predictor = scores["Weighted mean plateau effect (pp)"].to_numpy(float)
    model = sm.OLS(outcome, sm.add_constant(predictor)).fit(cov_type="HC3")
    predictor_estimable = np.ptp(predictor) > 0
    rows.append(
        {
            "Predictor": "OLS: weighted mean plateau effect",
            "Spearman rho": np.nan,
            "Monte Carlo permutation p": np.nan,
            "Pearson r": np.nan,
            "Pearson p": np.nan,
            "OLS slope": model.params[1] if predictor_estimable else np.nan,
            "OLS HC3 p": model.pvalues[1] if predictor_estimable else np.nan,
            "OLS R-squared": model.rsquared,
            "OLS CI low": model.conf_int()[1, 0] if predictor_estimable else np.nan,
            "OLS CI high": model.conf_int()[1, 1] if predictor_estimable else np.nan,
        }
    )
    return pd.DataFrame(rows)


def add_pathway_labels(axis: plt.Axes, data: pd.DataFrame, x_column: str) -> None:
    for _, row in data.iterrows():
        axis.annotate(
            short_name(row["Pathway"]),
            (row[x_column], row["Pathway sensitivity (%)"]),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=6.5,
        )


def plot_analysis(
    scores: pd.DataFrame,
    tests: pd.DataFrame,
    composition: pd.DataFrame,
    output_dir: Path,
    level: int,
) -> None:
    figure, axes = plt.subplots(2, 2, figsize=(13.5, 10.0))
    panels = [
        (
            "Plateau position trend score",
            COLORS["index"],
            "A. Directional shift toward higher numbered plateaus",
        ),
        (
            "Weighted mean plateau effect (pp)",
            COLORS["effect"],
            "B. Association with mean plateau effect",
        ),
        (
            "Positive-minus-negative balance",
            COLORS["negative"],
            "C. Positive-minus-negative plateau balance",
        ),
    ]
    for axis, (predictor, color, title) in zip(axes.flat[:3], panels):
        x_values = scores[predictor] * (100 if "fraction" in predictor or "balance" in predictor else 1)
        plot_data = scores.copy()
        plot_data["Plot x"] = x_values
        axis.scatter(
            x_values,
            scores["Pathway sensitivity (%)"],
            s=58,
            color=color,
            edgecolor="white",
            linewidth=0.7,
        )
        add_pathway_labels(axis, plot_data, "Plot x")
        test = tests[tests["Predictor"] == predictor].iloc[0]
        axis.text(
            0.98,
            0.05,
            f"Spearman rho={test['Spearman rho']:.3f}\n"
            f"permutation p={test['Monte Carlo permutation p']:.3f}",
            transform=axis.transAxes,
            ha="right",
            va="bottom",
            fontsize=9,
            bbox={"facecolor": "white", "edgecolor": "#CDD3D4", "pad": 5},
        )
        axis.set_xlabel(
            predictor + (" (%)" if "fraction" in predictor or "balance" in predictor else "")
        )
        axis.set_ylabel("Pathway sensitivity (%)")
        axis.set_title(title, loc="left", weight="bold")
        axis.spines[["top", "right"]].set_visible(False)

    level_data = composition[
        (composition["EC level"] == level)
        & composition["Plateau"].str.startswith("P")
    ].copy()
    level_data["Plateau number"] = level_data["Plateau"].str.extract(
        r"^P(\d+)"
    )[0].astype(int)
    plateau_summary = []
    for plateau_number, group in level_data.groupby("Plateau number"):
        weights = group["Composition (%)"].to_numpy(float)
        sensitivities = group["Pathway"].map(
            lambda pathway: PATHWAY_METRICS[pathway][0]
        ).to_numpy(float)
        plateau_summary.append(
            (
                plateau_number,
                np.average(sensitivities, weights=weights),
                weights.sum(),
            )
        )
    plateau_summary = pd.DataFrame(
        plateau_summary,
        columns=["Plateau number", "Weighted pathway sensitivity", "Weight"],
    )
    axis = axes.flat[3]
    x_plateau = plateau_summary["Plateau number"].to_numpy(float)
    y_plateau = plateau_summary["Weighted pathway sensitivity"].to_numpy(float)
    axis.plot(
        x_plateau,
        y_plateau,
        color=COLORS["plateau"],
        marker="o",
        linewidth=2,
        label="Plateau average",
    )

    if len(plateau_summary) >= 2 and np.ptp(x_plateau) > 0 and np.ptp(y_plateau) > 0:
        slope, intercept = np.polyfit(x_plateau, y_plateau, 1)
        r_val, p_val = pearsonr(x_plateau, y_plateau)
        rho_val, _ = spearmanr(x_plateau, y_plateau)
        x_fit = np.linspace(x_plateau.min(), x_plateau.max(), 100)
        axis.plot(
            x_fit,
            slope * x_fit + intercept,
            color="#37474F",
            linestyle="--",
            linewidth=1.6,
            label=f"Linear trend (slope={slope:+.2f})",
        )
        axis.text(
            0.98,
            0.05,
            f"Pearson r={r_val:.3f} (p={p_val:.3f})\n"
            f"Spearman rho={rho_val:.3f}\n"
            f"Slope={slope:+.2f}% / plateau",
            transform=axis.transAxes,
            ha="right",
            va="bottom",
            fontsize=9,
            bbox={"facecolor": "white", "edgecolor": "#CDD3D4", "pad": 5},
        )
        axis.legend(loc="upper left", frameon=False, fontsize=8.5)

    axis.set_xlabel("Ordered plateau number")
    axis.set_ylabel("Composition-weighted pathway sensitivity (%)")
    axis.set_title(
        "D. Plateau-wise weighted sensitivity trend", loc="left", weight="bold"
    )
    axis.spines[["top", "right"]].set_visible(False)
    figure.suptitle(
        f"Does level-{level} plateau composition explain pathway sensitivity?",
        x=0.04,
        ha="left",
        fontsize=14,
        weight="bold",
    )
    figure.text(
        0.04,
        0.01,
        "Pathways in the original stacked-bar figure were intentionally ordered by sensitivity; left-to-right appearance is therefore not an independent trend test. Plateau definitions are also outcome-derived, so these analyses are exploratory.",
        fontsize=8.5,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 0.96))
    stem = output_dir / f"level{level}_plateau_composition_vs_pathway_sensitivity"
    figure.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white", bbox_inches="tight")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    args = parse_args()
    if args.permutations < 1_000:
        raise ValueError("--permutations must be at least 1000")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    composition = pd.read_csv(args.composition_csv, keep_default_na=False)

    for level in [2, 3, 4]:
        scores = pathway_scores(composition, level)
        tests = test_statistics(scores, args.permutations, args.seed)
        scores.to_csv(args.output_dir / f"level{level}_pathway_plateau_scores.csv", index=False)
        tests.to_csv(args.output_dir / f"level{level}_plateau_trend_tests.csv", index=False)
        plot_analysis(scores, tests, composition, args.output_dir, level)

        trend_test = tests[tests["Predictor"] == "Plateau position trend score"].iloc[0]
        positive_plateau_test = tests[tests["Predictor"] == "Positive plateau fraction"].iloc[0]
        regression_test = tests[tests["Predictor"] == "OLS: plateau position trend score"].iloc[0]
        print(f"Directional plateau-trend analysis (level {level}):")
        print(
            f"  Plateau position trend score: rho={trend_test['Spearman rho']:.4f}, "
            f"perm p={trend_test['Monte Carlo permutation p']:.4f}"
        )
        print(
            f"  OLS plateau-position slope: beta={regression_test['OLS slope']:.4f}, "
            f"p={regression_test['OLS HC3 p']:.4f}, "
            f"R2={regression_test['OLS R-squared']:.4f}"
        )
        print(
            f"  Positive plateau fraction: rho={positive_plateau_test['Spearman rho']:.4f}, "
            f"perm p={positive_plateau_test['Monte Carlo permutation p']:.4f}"
        )
    print(f"Wrote plateau trend analysis to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()