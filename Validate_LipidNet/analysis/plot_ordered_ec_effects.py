"""Plot ordered pathway-adjusted EC effects and detect exploratory plateaus."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


EXCLUDED_ECS = {"", "N/A", "Error"}
EFFECT_COLOR = "#087F8C"
CI_COLOR = "#93C7C8"
ZERO_COLOR = "#263238"
PLATEAU_COLORS = ["#F3D7A4", "#D9E7C5", "#D8DFEF", "#E8D8E8"]
FIGURE_WIDTHS = {1: 9.0, 2: 14.0, 3: 19.0, 4: 42.0}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reaction-csv",
        type=Path,
        default=Path("lipidnet_ec_validation_by_reaction.csv"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("ec_ordered_effect_plots")
    )
    parser.add_argument("--bootstraps", type=int, default=2_000)
    parser.add_argument("--seed", type=int, default=20_260_915)
    parser.add_argument(
        "--plateau-method",
        choices=("bic", "heuristic", "slope"),
        default="bic",
        help=(
            "Select plateaus by bootstrap-weighted BIC, the legacy size/range "
            "heuristic, or significant adjacent bootstrap slopes."
        ),
    )
    parser.add_argument("--minimum-plateau-size", type=int, default=3)
    parser.add_argument("--maximum-plateau-range", type=float, default=10.0)
    return parser.parse_args()


def parse_ec_numbers(value: object, level: int) -> set[str]:
    return {
        ".".join(ec.strip().split(".")[:level])
        for ec in str(value).split(";")
        if ec.strip() not in EXCLUDED_ECS
    }


def membership_matrix(
    reaction_data: pd.DataFrame, level: int
) -> tuple[list[str], np.ndarray]:
    memberships: dict[str, set[int]] = {}
    for index, value in enumerate(reaction_data["EC numbers"]):
        for ec_number in parse_ec_numbers(value, level):
            memberships.setdefault(ec_number, set()).add(index)
    ec_numbers = sorted(memberships)
    matrix = np.zeros((len(ec_numbers), len(reaction_data)), dtype=np.float32)
    for row, ec_number in enumerate(ec_numbers):
        matrix[row, list(memberships[ec_number])] = 1.0
    return ec_numbers, matrix


def pathway_residuals(reaction_data: pd.DataFrame) -> np.ndarray:
    sensitivity = reaction_data["Sensitivity across runs (%)"].to_numpy(float)
    pathway_means = (
        pd.Series(sensitivity)
        .groupby(reaction_data["Pathway"].to_numpy())
        .transform("mean")
        .to_numpy()
    )
    return sensitivity - pathway_means


def bootstrap_effects(
    reaction_data: pd.DataFrame,
    memberships: np.ndarray,
    residuals: np.ndarray,
    bootstraps: int,
    seed: int,
) -> np.ndarray:
    random = np.random.default_rng(seed)
    pathway_indexes = [
        np.flatnonzero(reaction_data["Pathway"].to_numpy() == pathway)
        for pathway in reaction_data["Pathway"].unique()
    ]
    output = np.full((bootstraps, memberships.shape[0]), np.nan, dtype=float)
    batch_size = 100
    for start in range(0, bootstraps, batch_size):
        current = min(batch_size, bootstraps - start)
        weights = np.zeros((current, len(reaction_data)), dtype=float)
        for indexes in pathway_indexes:
            probabilities = np.full(len(indexes), 1.0 / len(indexes))
            weights[:, indexes] = random.multinomial(
                len(indexes), probabilities, size=current
            )
        numerator = (weights * residuals) @ memberships.T
        denominator = weights @ memberships.T
        output[start : start + current] = np.divide(
            numerator,
            denominator,
            out=np.full_like(numerator, np.nan),
            where=denominator > 0,
        )
    return output


def two_sided_bootstrap_p(differences: np.ndarray) -> float:
    valid = differences[np.isfinite(differences)]
    if len(valid) == 0:
        return np.nan
    lower = (np.count_nonzero(valid <= 0) + 1) / (len(valid) + 1)
    upper = (np.count_nonzero(valid >= 0) + 1) / (len(valid) + 1)
    return min(1.0, 2 * min(lower, upper))


def adjacent_tests(ordered_bootstrap: np.ndarray) -> pd.DataFrame:
    rows = []
    for index in range(ordered_bootstrap.shape[1] - 1):
        difference = ordered_bootstrap[:, index + 1] - ordered_bootstrap[:, index]
        valid = difference[np.isfinite(difference)]
        rows.append(
            {
                "Left position": index,
                "Right position": index + 1,
                "Median difference (pp)": np.median(valid) if len(valid) else np.nan,
                "Difference CI low (pp)": np.quantile(valid, 0.025)
                if len(valid)
                else np.nan,
                "Difference CI high (pp)": np.quantile(valid, 0.975)
                if len(valid)
                else np.nan,
                "Raw bootstrap p": two_sided_bootstrap_p(valid),
            }
        )
    tests = pd.DataFrame(rows)
    valid = tests["Raw bootstrap p"].notna()
    tests["Holm p"] = np.nan
    if valid.any():
        tests.loc[valid, "Holm p"] = multipletests(
            tests.loc[valid, "Raw bootstrap p"], method="holm"
        )[1]
    tests["Significant adjacent change"] = tests["Holm p"] < 0.05
    return tests


def detect_heuristic_plateaus(
    effects: np.ndarray,
    tests: pd.DataFrame,
    minimum_size: int,
    maximum_range: float,
) -> list[tuple[int, int]]:
    unresolved_edges = (~tests["Significant adjacent change"]).to_numpy()
    candidates = []
    start = 0
    for edge, unresolved in enumerate(unresolved_edges):
        if not unresolved:
            candidates.append((start, edge))
            start = edge + 1
    candidates.append((start, len(effects) - 1))

    plateaus = []
    for candidate_start, candidate_end in candidates:
        segment_start = candidate_start
        for position in range(candidate_start + 1, candidate_end + 1):
            if effects[position] - effects[segment_start] > maximum_range:
                plateaus.append((segment_start, position - 1))
                segment_start = position
        plateaus.append((segment_start, candidate_end))
    return merge_short_plateaus(plateaus, effects, minimum_size)
    return plateaus


def detect_slope_plateaus(
    effects: np.ndarray,
    tests: pd.DataFrame,
    minimum_size: int
) -> list[tuple[int, int]]:
    """Split ordered effects at locally significant adjacent bootstrap slopes."""
    plateaus = []
    start = 0
    for edge, significant in enumerate(tests["Raw bootstrap p"] < 0.05):
        if significant:
            plateaus.append((start, edge))
            start = edge + 1
    plateaus.append((start, len(effects) - 1))
    return merge_short_plateaus(plateaus, effects, minimum_size)

def merge_short_plateaus(
    plateaus: list[tuple[int, int]], effects: np.ndarray, minimum_size: int
) -> list[tuple[int, int]]:
    """Merge short segments with the neighboring segment causing least SSE increase."""
    plateaus = list(plateaus)
    while len(plateaus) > 1:
        short_index = next(
            (
                index
                for index, (start, end) in enumerate(plateaus)
                if end - start + 1 < minimum_size
            ),
            None,
        )
        if short_index is None:
            break
        options = []
        if short_index > 0:
            left_start = plateaus[short_index - 1][0]
            short_end = plateaus[short_index][1]
            values = effects[left_start : short_end + 1]
            options.append((np.sum((values - values.mean()) ** 2), short_index - 1))
        if short_index + 1 < len(plateaus):
            short_start = plateaus[short_index][0]
            right_end = plateaus[short_index + 1][1]
            values = effects[short_start : right_end + 1]
            options.append((np.sum((values - values.mean()) ** 2), short_index))
        _, merge_index = min(options)
        merged = (
            plateaus[merge_index][0],
            plateaus[merge_index + 1][1],
        )
        plateaus[merge_index : merge_index + 2] = [merged]
    return plateaus

def detect_bic_plateaus(
    effects: np.ndarray,
    ordered_bootstrap: np.ndarray,
    minimum_size: int
) -> tuple[list[tuple[int, int]], pd.DataFrame]:
    """Select contiguous constant-effect segments with a BIC change-point penalty."""
    count = len(effects)
    variances = np.nanvar(ordered_bootstrap, axis=0, ddof=1)
    positive_variances = variances[np.isfinite(variances) & (variances > 0)]
    if len(positive_variances) == 0:
        raise ValueError("BIC segmentation requires positive bootstrap variances")
    typical_variance = np.median(positive_variances)
    numerical_variance = (
        np.finfo(ordered_bootstrap.dtype).eps
        * np.maximum(1.0, np.nanmax(np.abs(ordered_bootstrap), axis=0))
    ) ** 2
    usable_variances = np.where(
        np.isfinite(variances) & (variances > numerical_variance),
        variances,
        typical_variance,
    )
    weights = 1.0 / usable_variances

    segment_cost = np.zeros((count, count + 1))
    for start in range(count):
        total_weight = 0.0
        mean = 0.0
        weighted_residual = 0.0
        for end in range(start, count):
            updated_weight = total_weight + weights[end]
            difference = effects[end] - mean
            mean += weights[end] * difference / updated_weight
            weighted_residual += (
                weights[end] * total_weight / updated_weight * difference**2
            )
            total_weight = updated_weight
            segment_cost[start, end + 1] = weighted_residual

    costs = np.full((count + 1, count + 1), np.inf)
    previous = np.full((count + 1, count + 1), -1, dtype=int)
    costs[0, 0] = 0.0
    maximum_segments = count // minimum_size
    for segments in range(1, maximum_segments + 1):
        for end in range(segments * minimum_size, count + 1):
            starts = np.arange((segments - 1) * minimum_size, end - minimum_size + 1)
            candidates = costs[segments - 1, starts] + segment_cost[starts, end]
            best = int(np.argmin(candidates))
            costs[segments, end] = candidates[best]
            previous[segments, end] = starts[best]

    segment_counts = np.arange(1, maximum_segments + 1)
    weighted_costs = costs[1 : maximum_segments + 1, count]
    criteria = weighted_costs + (2 * segment_counts - 1) * np.log(count)
    selected_count = int(segment_counts[np.argmin(criteria)])
    plateaus = []
    end = count
    for segments in range(selected_count, 0, -1):
        start = previous[segments, end]
        plateaus.append((start, end - 1))
        end = start
    plateaus.reverse()
    diagnostics = pd.DataFrame(
        {
            "Candidate plateaus": segment_counts,
            "Weighted residual cost": weighted_costs,
            "BIC": criteria,
            "Selected": segment_counts == selected_count,
        }
    )
    return plateaus, diagnostics


def plot_level(
    summary: pd.DataFrame,
    plateaus: list[tuple[int, int]],
    level: int,
    output_dir: Path,
    method_note: str,
) -> None:
    positions = np.arange(len(summary))
    figure, axis = plt.subplots(figsize=(FIGURE_WIDTHS[level], 7.5))
    for plateau_index, (start, end) in enumerate(plateaus, start=1):
        axis.axvspan(
            start - 0.45,
            end + 0.45,
            color=PLATEAU_COLORS[(plateau_index - 1) % len(PLATEAU_COLORS)],
            alpha=0.65,
            zorder=0,
        )
        axis.text(
            (start + end) / 2,
            1.012,
            f"P{plateau_index}: n={end-start+1}",
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=8,
            weight="bold",
        )
    axis.fill_between(
        positions,
        summary["Bootstrap CI low (pp)"],
        summary["Bootstrap CI high (pp)"],
        color=CI_COLOR,
        alpha=0.45,
        label="95% reaction-bootstrap interval",
    )
    axis.plot(
        positions,
        summary["Mean effect (pp)"],
        color=EFFECT_COLOR,
        marker="o",
        markersize=3.5 if level < 4 else 2.3,
        linewidth=1.6,
        label="Pathway-adjusted mean effect",
    )
    axis.axhline(0, color=ZERO_COLOR, linewidth=0.8, linestyle="--")
    axis.set_xticks(
        positions,
        summary["EC group"],
        rotation=62,
        ha="right",
        fontsize=8 if level < 3 else 6 if level == 3 else 3.5,
    )
    axis.set_ylabel("Pathway-adjusted sensitivity effect (pp)")
    axis.set_xlabel(f"Level-{level} EC groups ordered from lowest to highest effect")
    axis.set_title(
        f"Ordered pathway-adjusted effects for all level-{level} EC groups",
        loc="left",
        weight="bold",
        pad=48,
    )
    axis.legend(loc="upper left")
    axis.grid(axis="x", visible=False)
    axis.spines[["top", "right"]].set_visible(False)
    figure.text(
        0.01,
        0.01,
        method_note,
        fontsize=8,
        color="#526164",
    )
    figure.tight_layout(rect=(0, 0.04, 1, 0.91))
    stem = output_dir / f"ordered_ec_level_{level}_mean_effects"
    figure.savefig(stem.with_suffix(".png"), dpi=250, facecolor="white", bbox_inches="tight")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(figure)


def analyze_level(
    reaction_data: pd.DataFrame,
    residuals: np.ndarray,
    level: int,
    bootstraps: int,
    seed: int,
    plateau_method: str,
    minimum_plateau_size: int,
    maximum_plateau_range: float,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    ec_numbers, memberships = membership_matrix(reaction_data, level)
    support = memberships.sum(axis=1)
    effects = (memberships @ residuals) / support
    bootstrap = bootstrap_effects(
        reaction_data, memberships, residuals, bootstraps, seed + level
    )
    order = np.argsort(effects, kind="stable")
    ordered_bootstrap = bootstrap[:, order]
    ordered_effects = effects[order]
    tests = adjacent_tests(ordered_bootstrap)
    if plateau_method == "bic":
        plateaus, selection = detect_bic_plateaus(
            ordered_effects, ordered_bootstrap, minimum_plateau_size
        )
    elif plateau_method == "slope":
        plateaus = detect_slope_plateaus(
            ordered_effects, tests, minimum_plateau_size
        )
        selection = pd.DataFrame(
            {
                "Candidate plateaus": [len(plateaus)],
                "Weighted residual cost": [np.nan],
                "BIC": [np.nan],
                "Selected": [True],
            }
        )
    else:
        plateaus = detect_heuristic_plateaus(
            ordered_effects,
            tests,
            minimum_plateau_size,
            maximum_plateau_range,
        )
        selection = pd.DataFrame(
            {
                "Candidate plateaus": [len(plateaus)],
                "Weighted residual cost": [np.nan],
                "BIC": [np.nan],
                "Selected": [True],
            }
        )
    plateau_id = np.full(len(order), "", dtype=object)
    plateau_rows = []
    for index, (start, end) in enumerate(plateaus, start=1):
        plateau_id[start : end + 1] = f"P{index}"
        plateau_rows.append(
            {
                "EC level": level,
                "Plateau": f"P{index}",
                "Start position": start + 1,
                "End position": end + 1,
                "EC groups": end - start + 1,
                "Minimum effect (pp)": ordered_effects[start],
                "Maximum effect (pp)": ordered_effects[end],
                "Effect range (pp)": ordered_effects[end] - ordered_effects[start],
                "First EC": ec_numbers[order[start]],
                "Last EC": ec_numbers[order[end]],
            }
        )
    summary = pd.DataFrame(
        {
            "EC level": level,
            "Order": np.arange(1, len(order) + 1),
            "EC group": np.array(ec_numbers)[order],
            "Reaction support": support[order].astype(int),
            "Mean effect (pp)": ordered_effects,
            "Bootstrap median (pp)": np.nanmedian(ordered_bootstrap, axis=0),
            "Bootstrap CI low (pp)": np.nanquantile(
                ordered_bootstrap, 0.025, axis=0
            ),
            "Bootstrap CI high (pp)": np.nanquantile(
                ordered_bootstrap, 0.975, axis=0
            ),
            "Plateau": plateau_id,
        }
    )
    tests.insert(0, "EC level", level)
    tests["Left EC"] = summary.iloc[:-1]["EC group"].to_numpy()
    tests["Right EC"] = summary.iloc[1:]["EC group"].to_numpy()
    selection.insert(0, "EC level", level)
    selection.insert(1, "Method", plateau_method)
    return summary, tests, pd.DataFrame(plateau_rows), selection


def main() -> None:
    args = parse_args()
    if args.bootstraps < 200:
        raise ValueError("--bootstraps must be at least 200")
    if args.minimum_plateau_size < 3:
        raise ValueError("--minimum-plateau-size must be at least 3")
    if args.maximum_plateau_range <= 0:
        raise ValueError("--maximum-plateau-range must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    reaction_data = pd.read_csv(args.reaction_csv, keep_default_na=False)
    residuals = pathway_residuals(reaction_data)
    summaries = []
    tests = []
    plateaus = []
    selections = []
    for level in range(1, 5):
        summary, level_tests, level_plateaus, level_selection = analyze_level(
            reaction_data,
            residuals,
            level,
            args.bootstraps,
            args.seed,
            args.plateau_method,
            args.minimum_plateau_size,
            args.maximum_plateau_range,
        )
        if args.plateau_method == "bic":
            method_note = (
                "Shaded plateaus are contiguous constant-effect segments; their number is selected by "
                f"bootstrap-variance-weighted BIC with at least {args.minimum_plateau_size} EC groups per "
                "segment and no effect-range constraint. Regions remain exploratory because ordering and "
                "segmentation use the observed effects."
            )
        elif args.plateau_method == "slope":
            method_note = (
                "Shaded plateaus are maximal contiguous runs separated only by locally significant adjacent "
                f"bootstrap slopes (raw p < 0.05), with at least {args.minimum_plateau_size} EC groups per "
                "plateau and no global multiplicity correction. Regions remain exploratory because ordering "
                "and boundary tests use observed effects."
            )
        else:
            method_note = (
                f"Shaded plateaus contain >={args.minimum_plateau_size} adjacent groups, span "
                f"<={args.maximum_plateau_range:g} pp, and contain no Holm-adjusted significant adjacent "
                "bootstrap change. Regions are exploratory because ordering and selection use observed effects."
            )
        plot_level(summary, list(zip(
            level_plateaus["Start position"].astype(int) - 1,
            level_plateaus["End position"].astype(int) - 1,
        )) if not level_plateaus.empty else [], level, args.output_dir, method_note)
        summaries.append(summary)
        tests.append(level_tests)
        plateaus.append(level_plateaus)
        selections.append(level_selection)
    pd.concat(summaries, ignore_index=True).to_csv(
        args.output_dir / "ordered_ec_effect_statistics.csv", index=False
    )
    pd.concat(tests, ignore_index=True).to_csv(
        args.output_dir / "adjacent_effect_bootstrap_tests.csv", index=False
    )
    pd.concat(plateaus, ignore_index=True).to_csv(
        args.output_dir / "plateau_regions.csv", index=False
    )
    pd.concat(selections, ignore_index=True).to_csv(
        args.output_dir / "plateau_model_selection.csv", index=False
    )
    print(f"Wrote ordered EC effect plots to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()