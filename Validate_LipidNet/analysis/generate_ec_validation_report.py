"""Generate reaction- and EC-level summaries from saved LipidNet validations."""

from __future__ import annotations

import argparse
import pickle
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, pstdev
from typing import Any

import pandas as pd


MINIMAL_MATCH = 5
COMPARTMENT_SUFFIX = 2
UNANNOTATED_EC_VALUES = {"N/A", "Error"}


class FakeCompound:
    """Compatibility class for objects pickled from validation scripts."""

    atributes: list[Any]


class FakeReaction:
    """Compatibility class for objects pickled from validation scripts."""

    link: list[list[tuple[Any, ...]]]
    reactant: str
    product: str


class SerializedMol:
    """Discard an RDKit molecule payload while unpickling report inputs."""

    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        pass


class ValidationUnpickler(pickle.Unpickler):
    def find_class(self, module: str, name: str):
        if module == "__main__" and name == "FakeCompound":
            return FakeCompound
        if module == "__main__" and name == "FakeReaction":
            return FakeReaction
        if module == "rdkit.Chem.rdchem" and name == "Mol":
            return SerializedMol
        return super().find_class(module, name)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Summarize saved LipidNet validation results by EC number."
    )
    parser.add_argument(
        "--validation-dir", type=Path, default=Path("Validations")
    )
    parser.add_argument(
        "--ec-workbook", type=Path, default=Path("pathway_reactions_with_ec_2.xlsx")
    )
    parser.add_argument(
        "--output-prefix", type=Path, default=Path("lipidnet_ec_validation")
    )
    return parser.parse_args()


def load_validation(path: Path) -> tuple[dict, dict, dict]:
    with path.open("rb") as handle:
        recon_reactions = ValidationUnpickler(handle).load()
        metabolites = ValidationUnpickler(handle).load()
        putative_reactions = ValidationUnpickler(handle).load()
    return recon_reactions, metabolites, putative_reactions


def reaction_members(reaction: FakeReaction, side: int) -> list[str]:
    return [member[2] for member in reaction.link[side]]


def atom_count(compound: FakeCompound) -> int:
    formula = str(compound.atributes[1][0][0])
    return sum(
        int(count or 1)
        for element, count in re.findall(r"([A-Z][a-z]?|R)(\d*)", formula)
    )


def classify_validation(path: Path) -> tuple[dict[str, str], dict[str, set[str]], int]:
    recon_reactions, metabolites, putative_reactions = load_validation(path)
    non_transport_putative = {
        reaction_id: reaction
        for reaction_id, reaction in putative_reactions.items()
        if reaction.reactant[:-COMPARTMENT_SUFFIX]
        != reaction.product[:-COMPARTMENT_SUFFIX]
    }
    associations_by_endpoints: dict[tuple[str, str], list[tuple[str, FakeReaction]]] = defaultdict(list)
    for association_id, association in non_transport_putative.items():
        associations_by_endpoints[(association.reactant, association.product)].append(
            (association_id, association)
        )
    statuses: dict[str, str] = {}
    reaction_hits: dict[str, set[str]] = {}

    for reaction_id, reaction in recon_reactions.items():
        substrates = [
            metabolite_id
            for metabolite_id in reaction_members(reaction, 1)
            if atom_count(metabolites[metabolite_id]) > MINIMAL_MATCH
        ]
        products = [
            metabolite_id
            for metabolite_id in reaction_members(reaction, 2)
            if atom_count(metabolites[metabolite_id]) > MINIMAL_MATCH
        ]
        if not substrates or not products:
            continue
        compartments = [
            metabolite_id[-COMPARTMENT_SUFFIX:]
            for metabolite_id in substrates + products
        ]
        if any(compartment != compartments[0] for compartment in compartments):
            continue

        hit_substrates: set[str] = set()
        hit_products: set[str] = set()
        hit_associations: set[str] = set()
        candidates = []
        for substrate in substrates:
            for product in products:
                candidates.extend(associations_by_endpoints.get((substrate, product), []))
                candidates.extend(associations_by_endpoints.get((product, substrate), []))
        for association_id, association in candidates:
            if association.reactant in substrates and association.product in products:
                hit_associations.add(association_id)
                hit_substrates.update(set(reaction_members(association, 1)) & set(substrates))
                hit_products.update(set(reaction_members(association, 2)) & set(products))
            elif association.product in substrates and association.reactant in products:
                hit_associations.add(association_id)
                hit_substrates.update(set(reaction_members(association, 2)) & set(substrates))
                hit_products.update(set(reaction_members(association, 1)) & set(products))

        if len(hit_substrates) == len(substrates) and len(hit_products) == len(products):
            status = "fully predicted"
        elif hit_associations:
            status = "partially predicted"
        else:
            status = "not predicted"
        statuses[reaction_id] = status
        reaction_hits[reaction_id] = hit_associations

    return statuses, reaction_hits, len(non_transport_putative)


def load_ec_mapping(
    workbook: Path, validation_dir: Path | None = None
) -> dict[str, dict[str, list[str]]]:
    pathway_names: dict[str, list[str]] = defaultdict(list)
    if validation_dir is not None:
        for path in validation_dir.iterdir():
            if path.is_dir():
                pathway_names[path.name[:31].strip()].append(path.name)

    mapping: dict[str, dict[str, list[str]]] = {}
    for sheet_name, frame in pd.read_excel(workbook, sheet_name=None).items():
        pathway = sheet_name.strip()
        matches = pathway_names.get(pathway, [])
        if len(matches) > 1:
            raise ValueError(f"Ambiguous validation pathways for Excel sheet {sheet_name!r}: {matches}")
        if matches:
            pathway = matches[0]
        elif pathway == "Phosphatidylinositol phosphate":
            pathway = "Phosphatidylinositol phosphate metabolism"
        pathway_mapping: dict[str, list[str]] = {}
        for row in frame.itertuples(index=False, name=None):
            reaction_id = str(row[0]).strip()
            ec_numbers = []
            for value in row[1:]:
                if pd.isna(value):
                    continue
                ec_number = str(value).strip()
                if ec_number not in ec_numbers:
                    ec_numbers.append(ec_number)
            pathway_mapping[reaction_id] = ec_numbers or ["N/A"]
        mapping[pathway] = pathway_mapping
    return mapping


def validation_files(validation_dir: Path, pathway: str) -> list[Path]:
    pathway_dir = validation_dir / pathway
    iteration_files = list(
        (pathway_dir / "Layer 0 iterations").glob(
            "validation_check_layer_0_iteration=*.pkl"
        )
    )
    if not iteration_files:
        iteration_files = list(
            pathway_dir.glob("validation_check_layer_0_iteration=*.pkl")
        )
    if not iteration_files:
        iteration_files = list(
            (pathway_dir / "Layer 0 validations").glob(
                "validation_check_layer_0_iteration=*.pkl"
            )
        )
    if iteration_files:
        return sorted(iteration_files, key=iteration_number)

    defaults = [
        pathway_dir / "validation_default.pkl",
        pathway_dir / "Layer 0 iterations" / "validation_default.pkl",
    ]
    return [path for path in defaults if path.exists()]


def iteration_number(path: Path) -> int:
    match = re.search(r"iteration=(\d+)", path.name)
    return int(match.group(1)) if match else 0


def summarize(values: list[float]) -> tuple[float, float, float, float]:
    return mean(values), pstdev(values), min(values), max(values)


def build_reports(
    validation_dir: Path, ec_mapping: dict[str, dict[str, list[str]]]
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    ec_rows = []
    reaction_rows = []
    pathway_rows = []

    for pathway, reaction_ecs in ec_mapping.items():
        files = validation_files(validation_dir, pathway)
        if not files:
            pathway_rows.append({"Pathway": pathway, "Saved runs": 0, "Note": "No validation pickle found"})
            continue

        runs = []
        for path in files:
            statuses, reaction_hits, putative_total = classify_validation(path)
            runs.append((path, statuses, reaction_hits, putative_total))

        reference_reactions = set(runs[0][1])
        ec_reactions: dict[str, set[str]] = defaultdict(set)
        for reaction_id in reference_reactions:
            workbook_reaction_id = reaction_id.removeprefix("R_")
            for ec_number in reaction_ecs.get(workbook_reaction_id, ["N/A"]):
                ec_reactions[ec_number].add(reaction_id)

        annotated_reactions = set().union(
            *(reactions for ec, reactions in ec_reactions.items() if ec not in UNANNOTATED_EC_VALUES)
        ) if any(ec not in UNANNOTATED_EC_VALUES for ec in ec_reactions) else set()
        pathway_rows.append(
            {
                "Pathway": pathway,
                "Saved runs": len(runs),
                "Reference reactions": len(reference_reactions),
                "EC-annotated reactions": len(annotated_reactions),
                "EC annotation coverage (%)": 100 * len(annotated_reactions) / len(reference_reactions),
                "Note": "",
            }
        )

        for reaction_id in sorted(reference_reactions):
            workbook_reaction_id = reaction_id.removeprefix("R_")
            ec_numbers = reaction_ecs.get(workbook_reaction_id, ["N/A"])
            status_counts = defaultdict(int)
            for _, statuses, _, _ in runs:
                status_counts[statuses[reaction_id]] += 1
            reaction_rows.append(
                {
                    "Pathway": pathway,
                    "Reaction ID": reaction_id,
                    "EC numbers": "; ".join(ec_numbers),
                    "Fully predicted runs": status_counts["fully predicted"],
                    "Partially predicted runs": status_counts["partially predicted"],
                    "Not predicted runs": status_counts["not predicted"],
                    "Sensitivity across runs (%)": 100
                    * (status_counts["fully predicted"] + status_counts["partially predicted"])
                    / len(runs),
                }
            )

        for ec_number, reactions in sorted(ec_reactions.items()):
            sensitivity_values = []
            full_values = []
            hit_share_values = []
            for _, statuses, reaction_hits, putative_total in runs:
                recovered = sum(statuses[reaction_id] != "not predicted" for reaction_id in reactions)
                fully_predicted = sum(statuses[reaction_id] == "fully predicted" for reaction_id in reactions)
                ec_hits = set().union(*(reaction_hits[reaction_id] for reaction_id in reactions))
                sensitivity_values.append(100 * recovered / len(reactions))
                full_values.append(100 * fully_predicted / len(reactions))
                hit_share_values.append(100 * len(ec_hits) / putative_total if putative_total else 0.0)

            sensitivity = summarize(sensitivity_values)
            full = summarize(full_values)
            hit_share = summarize(hit_share_values)
            ec_rows.append(
                {
                    "Pathway": pathway,
                    "EC number": ec_number,
                    "Reference reactions with EC": len(reactions),
                    "EC reactions in pathway (%)": 100 * len(reactions) / len(reference_reactions),
                    "Reaction IDs": "; ".join(sorted(reactions)),
                    "Saved runs": len(runs),
                    "Sensitivity mean (%)": sensitivity[0],
                    "Sensitivity SD (%)": sensitivity[1],
                    "Sensitivity min (%)": sensitivity[2],
                    "Sensitivity max (%)": sensitivity[3],
                    "Fully predicted mean (%)": full[0],
                    "Fully predicted SD (%)": full[1],
                    "EC hit share mean (%)": hit_share[0],
                    "EC hit share SD (%)": hit_share[1],
                    "EC hit share min (%)": hit_share[2],
                    "EC hit share max (%)": hit_share[3],
                    "True EC precision": "Not identifiable: false-positive putative reactions have no EC label",
                }
            )

    return pd.DataFrame(ec_rows), pd.DataFrame(reaction_rows), pd.DataFrame(pathway_rows)


def write_reports(
    prefix: Path, ec_report: pd.DataFrame, reaction_report: pd.DataFrame, pathway_report: pd.DataFrame
) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    ec_report.to_csv(prefix.with_name(prefix.name + "_by_ec.csv"), index=False)
    reaction_report.to_csv(prefix.with_name(prefix.name + "_by_reaction.csv"), index=False)
    with pd.ExcelWriter(prefix.with_suffix(".xlsx"), engine="openpyxl") as writer:
        ec_report.to_excel(writer, sheet_name="EC statistics", index=False)
        reaction_report.to_excel(writer, sheet_name="Reaction details", index=False)
        pathway_report.to_excel(writer, sheet_name="Pathway coverage", index=False)
        definitions = pd.DataFrame(
            [
                ("Sensitivity", "(fully + partially predicted reference reactions carrying the EC) / reference reactions carrying the EC"),
                ("EC reactions in pathway", "reference reactions carrying the EC / all evaluated non-transport reference reactions; percentages can overlap for multi-EC reactions"),
                ("EC hit share", "unique putative reactions hitting a reference reaction carrying the EC / all non-transport putative reactions; this is not EC precision"),
                ("True EC precision", "not identifiable because putative reactions absent from Recon3D have no EC annotation"),
                ("SD", "population standard deviation across the saved validation runs"),
            ],
            columns=["Metric", "Definition"],
        )
        definitions.to_excel(writer, sheet_name="Definitions", index=False)


def main() -> None:
    args = parse_args()
    ec_mapping = load_ec_mapping(args.ec_workbook, args.validation_dir)
    reports = build_reports(args.validation_dir, ec_mapping)
    write_reports(args.output_prefix, *reports)
    print(f"Wrote {args.output_prefix.with_suffix('.xlsx')}")
    print(f"EC rows: {len(reports[0])}; reaction rows: {len(reports[1])}")


if __name__ == "__main__":
    main()