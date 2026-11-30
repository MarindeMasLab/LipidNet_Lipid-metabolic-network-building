"""Regenerate all LipidNet validation summaries, analyses, and figures."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parent
ANALYSIS_SCRIPTS = ROOT / "analysis"
DEFAULT_VALIDATIONS = ROOT / "Validations"
DEFAULT_EC_WORKBOOK = ROOT / "pathway_reactions_with_ec_2.xlsx"
DEFAULT_OUTPUT = ROOT / "results"


@dataclass(frozen=True)
class Step:
    name: str
    script: Path
    arguments: tuple[str, ...]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--validation-dir", type=Path, default=DEFAULT_VALIDATIONS,
        help="Directory containing the saved pathway validations.",
    )
    parser.add_argument(
        "--ec-workbook", type=Path, default=DEFAULT_EC_WORKBOOK,
        help="Workbook mapping pathway reactions to EC numbers.",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=DEFAULT_OUTPUT,
        help="Destination for all regenerated outputs.",
    )
    parser.add_argument(
        "--stage", choices=("all", "report", "analyses"), default="all",
        help="Run the report, downstream analyses, or both.",
    )
    parser.add_argument(
        "--permutations", type=int, default=100_000,
        help="Permutation count for each plateau trend analysis.",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Print the commands without running them.",
    )
    parser.add_argument(
        "--clean", action="store_true",
        help="Remove the output directory before running the selected stages.",
    )
    return parser.parse_args()


def command_step(name: str, script: str, *arguments: object) -> Step:
    return Step(
        name=name,
        script=ANALYSIS_SCRIPTS / script,
        arguments=tuple(str(argument) for argument in arguments),
    )


def report_step(validation_dir: Path, ec_workbook: Path, output_dir: Path) -> Step:
    return command_step(
        "EC validation report",
        "generate_ec_validation_report.py",
        "--validation-dir", validation_dir,
        "--ec-workbook", ec_workbook,
        "--output-prefix", output_dir / "tables" / "lipidnet_ec_validation",
    )


def analysis_steps(output_dir: Path, permutations: int) -> list[Step]:
    tables = output_dir / "tables"
    reaction_csv = tables / "lipidnet_ec_validation_by_reaction.csv"
    ec_csv = tables / "lipidnet_ec_validation_by_ec.csv"
    workbook = tables / "lipidnet_ec_validation.xlsx"
    steps = [
        command_step(
            "EC-level sensitivity", "analyze_ec_level_sensitivity.py",
            "--reaction-csv", reaction_csv,
            "--output-dir", output_dir / "ec_level_sensitivity_analysis",
        ),
        command_step(
            "EC association analysis", "plot_ec_association_analysis.py",
            "--reaction-csv", reaction_csv,
            "--ec-csv", ec_csv,
            "--output-dir", output_dir / "ec_association_plots",
        ),
        command_step(
            "EC validation figures", "plot_ec_validation_report.py",
            "--workbook", workbook, "--ec-csv", ec_csv,
            "--output-dir", output_dir / "ec_validation_plots",
        ),
        command_step(
            "Requested EC views", "plot_requested_ec_views.py",
            "--ec-csv", ec_csv,
            "--reaction-csv", reaction_csv,
            "--output-dir", output_dir / "requested_ec_plots",
        ),
        command_step(
            "Clustered EC heatmaps", "plot_clustered_ec_heatmaps.py",
            "--reaction-csv", reaction_csv,
                "--association-statistics", output_dir / "ec_association_plots" / "ec_pathway_adjusted_statistics.csv",
            "--output-dir", output_dir / "ec_clustered_heatmaps",
        ),
        command_step(
            "Pathway-size sensitivity", "analyze_pathway_size_sensitivity.py",
            "--input-csv", output_dir / "ec_level_sensitivity_analysis" / "01_pathway_sensitivity_comparison.csv",
            "--output-dir", output_dir / "pathway_size_sensitivity_analysis",
        ),
    ]

    for method in ("heuristic", "bic", "slope"):
        suffix = "slope_min3" if method == "slope" else method
        ordered_dir = output_dir / f"ec_ordered_effect_plots_{suffix}"
        plateau_dir = output_dir / f"plateau_pathway_plots_{method}"
        steps.extend(
            [
                command_step(
                    f"Ordered EC effects ({method})", "plot_ordered_ec_effects.py",
                    "--reaction-csv", reaction_csv,
                    "--output-dir", ordered_dir,
                    "--plateau-method", method,
                    "--minimum-plateau-size", 3,
                ),
                command_step(
                    f"Plateau pathway views ({method})", "plot_plateau_pathway_views.py",
                    "--ec-csv", ec_csv,
                    "--ordered-statistics", ordered_dir / "ordered_ec_effect_statistics.csv",
                    "--output-dir", plateau_dir,
                ),
                command_step(
                    f"Plateau trend analysis ({method})", "analyze_plateau_pathway_trend.py",
                    "--composition-csv", plateau_dir / "pathway_plateau_composition.csv",
                    "--output-dir", output_dir / f"plateau_trend_analysis_{method}",
                    "--permutations", permutations,
                ),
            ]
        )

    heuristic_statistics = (
        output_dir / "ec_ordered_effect_plots_heuristic" / "ordered_ec_effect_statistics.csv"
    )
    steps.append(
        command_step(
            "Top EC contributors", "plot_top_ec_contributors.py",
            "--reaction-csv", reaction_csv,
            "--ordered-statistics", heuristic_statistics,
            "--output-dir", output_dir / "top_ec_contributions",
            "--top-n", 15,
        )
    )
    return steps


def validate_inputs(arguments: argparse.Namespace, steps: list[Step]) -> None:
    missing = [step.script for step in steps if not step.script.is_file()]
    if arguments.stage in {"all", "report"}:
        missing.extend(
            path for path in (arguments.validation_dir, arguments.ec_workbook) if not path.exists()
        )
    elif arguments.stage == "analyses":
        prefix = arguments.output_dir / "tables" / "lipidnet_ec_validation"
        missing.extend(
            Path(f"{prefix}{suffix}")
            for suffix in ("_by_reaction.csv", "_by_ec.csv", ".xlsx")
            if not Path(f"{prefix}{suffix}").is_file()
        )
    if missing:
        formatted = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(f"Required pipeline inputs are missing:\n{formatted}")


def run_step(step: Step, dry_run: bool) -> None:
    command = [sys.executable, str(step.script), *step.arguments]
    print(f"\n[{step.name}]", flush=True)
    print(" ".join(command), flush=True)
    if not dry_run:
        subprocess.run(command, cwd=ROOT, check=True)


def main() -> None:
    arguments = parse_args()
    if arguments.permutations < 1_000:
        raise ValueError("--permutations must be at least 1000")
    arguments.validation_dir = arguments.validation_dir.resolve()
    arguments.ec_workbook = arguments.ec_workbook.resolve()
    arguments.output_dir = arguments.output_dir.resolve()

    steps: list[Step] = []
    if arguments.stage in {"all", "report"}:
        steps.append(
            report_step(arguments.validation_dir, arguments.ec_workbook, arguments.output_dir)
        )
    if arguments.stage in {"all", "analyses"}:
        steps.extend(analysis_steps(arguments.output_dir, arguments.permutations))

    validate_inputs(arguments, steps)
    if not arguments.dry_run:
        if arguments.clean and arguments.output_dir.exists():
            shutil.rmtree(arguments.output_dir)
        (arguments.output_dir / "tables").mkdir(parents=True, exist_ok=True)
    for step in steps:
        run_step(step, arguments.dry_run)

    print(f"\nCompleted {len(steps)} pipeline steps. Outputs: {arguments.output_dir}")


if __name__ == "__main__":
    main()