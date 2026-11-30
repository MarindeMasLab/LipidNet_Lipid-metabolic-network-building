"""Extract reaction-to-EC mappings from an SBML model."""

from __future__ import annotations

import argparse
import csv
import io
import logging
import re
from pathlib import Path
from urllib.parse import quote, urlsplit

import cobra
import pandas as pd
import requests
from bs4 import BeautifulSoup


LOGGER = logging.getLogger(__name__)
DEFAULT_PATHWAYS = ("N-glycan metabolism", "N-glycan degradation")
REACTION_SOURCES = (
    "kegg.reaction", "rhea", "metanetx.reaction", "bigg.reaction", "biocyc"
)
EC_PATTERN = re.compile(r"(?<![\d.])\d+(?:\.(?:\d+|-)){3}(?![\d.])")


class LookupResponseError(Exception):
    """A database returned an invalid response or identifier."""


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True, help="SBML model to read.")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("output"),
        help="Prefix for the two output Excel workbooks.",
    )
    parser.add_argument(
        "--pathway",
        action="append",
        help="Pathway name to include; repeat for multiple pathways.",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use only EC annotations already present on model reactions.",
    )
    return parser.parse_args(argv)


def annotation_values(value: object, context: str) -> list[str]:
    if value is None:
        return []
    values = value if isinstance(value, list) else [value]
    cleaned = []
    for item in values:
        if not isinstance(item, str):
            raise ValueError(f"{context} must contain string annotation values.")
        cleaned.append(item.strip())
    if any(not item for item in cleaned):
        LOGGER.warning("%s contains an empty annotation value.", context)
    return list(dict.fromkeys(item for item in cleaned if item))


def fetch(url: str, params: dict[str, str | int] | None = None) -> requests.Response:
    response = requests.get(url, params=params, timeout=10)
    response.raise_for_status()
    return response


def sparql_ec_numbers(endpoint: str, query: str) -> list[str]:
    response = fetch(endpoint, {"query": query, "format": "application/sparql-results+json"})
    try:
        bindings = response.json()["results"]["bindings"]
        if not isinstance(bindings, list):
            raise TypeError("bindings is not a list")
        numbers = []
        for binding in bindings:
            value = binding["ec"]["value"]
            if not isinstance(value, str):
                raise TypeError("EC value is not a string")
            number = value.rsplit("/", 1)[-1]
            if not EC_PATTERN.fullmatch(number):
                raise ValueError(f"invalid EC number {number!r}")
            numbers.append(number)
    except (KeyError, TypeError, ValueError) as error:
        raise LookupResponseError(f"Invalid SPARQL response from {endpoint}: {error}") from error
    return list(dict.fromkeys(numbers))


def lookup_kegg(identifier: str) -> list[str]:
    if not re.fullmatch(r"R[0-9]{5,}", identifier):
        raise LookupResponseError(f"Invalid KEGG reaction identifier: {identifier!r}")
    response = fetch(f"https://rest.kegg.jp/get/{identifier}")
    entry = next((line[12:].split() for line in response.text.splitlines() if line.startswith("ENTRY")), [])
    if not entry or entry[0] != identifier:
        raise LookupResponseError(f"KEGG response has no matching ENTRY for {identifier}")
    numbers: list[str] = []
    in_enzyme_field = False
    for line in response.text.splitlines():
        field = line[:12].strip()
        if field:
            in_enzyme_field = field == "ENZYME"
        if in_enzyme_field:
            numbers.extend(EC_PATTERN.findall(line[12:]))
    return list(dict.fromkeys(numbers))


def lookup_rhea(identifier: str) -> list[str]:
    if identifier.upper().startswith("RHEA:"):
        identifier = identifier[5:]
    if not re.fullmatch(r"[0-9]+", identifier):
        raise LookupResponseError(f"Invalid Rhea identifier: {identifier!r}")
    reaction = f"<http://rdf.rhea-db.org/{identifier}>"
    query = (
        "PREFIX rh: <http://rdf.rhea-db.org/> "
        "SELECT DISTINCT ?ec WHERE { "
        f"{{ {reaction} rh:ec ?ec }} UNION "
        f"{{ ?master (rh:directionalReaction|rh:bidirectionalReaction) {reaction} . "
        "?master rh:ec ?ec } }"
    )
    return sparql_ec_numbers("https://sparql.rhea-db.org/sparql", query)


def lookup_metanetx(identifier: str) -> list[str]:
    if not re.fullmatch(r"MNXR[0-9]+", identifier):
        raise LookupResponseError(f"Invalid MetaNetX reaction identifier: {identifier!r}")
    response = fetch(f"https://www.metanetx.org/equa_info/{identifier}")
    soup = BeautifulSoup(response.text, "html.parser")
    header = soup.find("td", string=re.compile(r"^\s*EC\s+number\s*$", re.I))
    if header is None:
        if soup.find(string=re.compile(r"Not found \(or deleted\):")):
            return []
        raise LookupResponseError("MetaNetX response has no EC number field")
    cell = header.find_next_sibling("td")
    if cell is None:
        raise LookupResponseError("MetaNetX EC number field has no value cell")
    return list(dict.fromkeys(EC_PATTERN.findall(cell.get_text(" ", strip=True))))


def lookup_metanetx_crossref(source: str, identifier: str) -> list[str]:
    if source == "biocyc" and identifier.upper().startswith("META:"):
        identifier = identifier[5:]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", identifier):
        raise LookupResponseError(f"Invalid {source} identifier: {identifier!r}")
    if source == "bigg.reaction":
        namespace = "bigg.reaction"
    elif source == "biocyc":
        namespace = "metacyc.reaction"
    else:
        raise ValueError(f"Unsupported cross-reference source: {source}")
    uri = f"https://identifiers.org/{namespace}:{quote(identifier, safe='')}"
    query = (
        "PREFIX mnx: <https://rdf.metanetx.org/schema/> "
        "SELECT DISTINCT ?ec WHERE { "
        f"?reaction mnx:reacXref <{uri}> ; mnx:classification ?ec . }}"
    )
    return sparql_ec_numbers("https://rdf.metanetx.org/sparql/", query)


def lookup_gene(identifier: str) -> list[str]:
    if not re.fullmatch(r"[0-9]+", identifier):
        raise LookupResponseError(f"Invalid NCBI GeneID: {identifier!r}")
    url = "https://rest.uniprot.org/uniprotkb/search"
    params: dict[str, str | int] | None = {
        "query": f"xref:GeneID-{identifier}",
        "fields": "accession,ec",
        "format": "tsv",
        "size": 500,
    }
    numbers: list[str] = []
    seen: set[str] = set()
    while url:
        if url in seen:
            raise LookupResponseError("UniProt pagination loop")
        seen.add(url)
        response = fetch(url, params)
        reader = csv.DictReader(io.StringIO(response.text), delimiter="\t")
        if "EC number" not in (reader.fieldnames or []):
            raise LookupResponseError("UniProt response has no EC number column")
        for row in reader:
            field = row["EC number"]
            if field is None:
                raise LookupResponseError("UniProt response has an incomplete row")
            for value in field.split(";"):
                number = value.strip()
                if number and not EC_PATTERN.fullmatch(number):
                    raise LookupResponseError(f"Invalid UniProt EC number: {number!r}")
                if number:
                    numbers.append(number)
        next_url = response.links.get("next", {}).get("url")
        if not next_url:
            break
        parsed = urlsplit(next_url)
        if parsed.scheme != "https" or parsed.netloc != "rest.uniprot.org":
            raise LookupResponseError(f"Unexpected UniProt pagination URL: {next_url}")
        url, params = next_url, None
    return list(dict.fromkeys(numbers))


def lookup_reaction(source: str, identifier: str) -> list[str]:
    if source == "kegg.reaction":
        return lookup_kegg(identifier)
    if source == "rhea":
        return lookup_rhea(identifier)
    if source == "metanetx.reaction":
        return lookup_metanetx(identifier)
    if source in {"bigg.reaction", "biocyc"}:
        return lookup_metanetx_crossref(source, identifier)
    raise ValueError(f"Unsupported reaction annotation source: {source}")


def reaction_ec_numbers(reaction: cobra.Reaction, offline: bool) -> list[str]:
    direct = annotation_values(reaction.annotation.get("ec-code"), reaction.id)
    if direct:
        return direct
    if offline:
        return ["N/A"]

    failed = False
    for annotation in REACTION_SOURCES:
        identifiers = annotation_values(
            reaction.annotation.get(annotation), f"{reaction.id} {annotation}"
        )
        for identifier in identifiers:
            try:
                numbers = lookup_reaction(annotation, identifier)
            except (requests.RequestException, LookupResponseError) as error:
                LOGGER.warning(
                    "Reaction %s: %s %s lookup failed: %s",
                    reaction.id, annotation, identifier, error,
                )
                failed = True
                continue
            if numbers:
                return numbers

    gene_numbers: list[str] = []
    for gene in sorted(reaction.genes, key=lambda item: item.id):
        identifiers = annotation_values(gene.annotation.get("ncbigene"), gene.id)
        for identifier in identifiers:
            try:
                gene_numbers.extend(lookup_gene(identifier))
            except (requests.RequestException, LookupResponseError) as error:
                LOGGER.warning(
                    "Reaction %s: NCBI GeneID %s lookup failed: %s",
                    reaction.id, identifier, error,
                )
                failed = True
    if gene_numbers:
        return list(dict.fromkeys(gene_numbers))
    return ["Error" if failed else "N/A"]


def select_reactions(model: cobra.Model, pathways: list[str]) -> dict[str, list[cobra.Reaction]]:
    selected: dict[str, dict[str, cobra.Reaction]] = {
        pathway: {} for pathway in dict.fromkeys(pathways)
    }
    found: set[str] = set()
    for group in model.groups:
        if group.name not in selected:
            continue
        found.add(group.name)
        for member in group.members:
            if isinstance(member, cobra.Reaction):
                selected[group.name][member.id] = member
            else:
                LOGGER.warning(
                    "Skipping non-reaction member %s in pathway %s.", member.id, group.name
                )
    missing = selected.keys() - found
    if missing:
        raise ValueError(f"Pathways not found in the model: {', '.join(sorted(missing))}")
    empty = [name for name, reactions in selected.items() if not reactions]
    if empty:
        raise ValueError(f"Pathways without reactions: {', '.join(empty)}")
    return {
        name: [reactions[reaction_id] for reaction_id in sorted(reactions)]
        for name, reactions in selected.items()
    }


def sheet_names(pathways: list[str]) -> dict[str, str]:
    names: dict[str, str] = {}
    seen: set[str] = set()
    for pathway in pathways:
        name = pathway[:31]
        normalized = name.strip().casefold()
        if (
            not normalized
            or re.search(r"[\\/*?:\[\]]", name)
            or name.startswith("'")
            or name.endswith("'")
        ):
            raise ValueError(f"Invalid Excel sheet name for pathway: {pathway!r}")
        if normalized in seen:
            raise ValueError(f"Pathway sheet names collide after truncation: {name!r}")
        names[pathway] = name
        seen.add(normalized)
    return names


def write_workbooks(
    mapping: dict[str, dict[str, list[str]]], output: Path
) -> tuple[Path, Path]:
    names = sheet_names(list(mapping))
    reaction_path = Path(f"{output}_pathway_reactions_with_ec.xlsx")
    library_path = Path(f"{output}_ec_number_library.xlsx")
    reaction_path.parent.mkdir(parents=True, exist_ok=True)

    with pd.ExcelWriter(reaction_path, engine="openpyxl") as writer:
        for pathway, reactions in mapping.items():
            ec_columns = max(len(numbers) for numbers in reactions.values())
            columns = ["Reaction ID"] + [
                f"EC Number {index}" for index in range(1, ec_columns + 1)
            ]
            rows = [[reaction_id, *numbers] for reaction_id, numbers in reactions.items()]
            pd.DataFrame(rows, columns=columns).to_excel(
                writer, sheet_name=names[pathway], index=False
            )

    with pd.ExcelWriter(library_path, engine="openpyxl") as writer:
        for pathway, reactions in mapping.items():
            library: dict[str, list[str]] = {}
            for reaction_id, numbers in reactions.items():
                for number in numbers:
                    library.setdefault(number, []).append(reaction_id)
            frame = pd.DataFrame(
                {number: pd.Series(ids, dtype=object) for number, ids in library.items()}
            )
            frame.to_excel(writer, sheet_name=names[pathway], index=False)
    return reaction_path, library_path


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    model = cobra.io.read_sbml_model(str(args.model))
    reactions = select_reactions(model, args.pathway or list(DEFAULT_PATHWAYS))
    sheet_names(list(reactions))

    cache: dict[str, list[str]] = {}
    mapping: dict[str, dict[str, list[str]]] = {}
    for pathway, members in reactions.items():
        mapping[pathway] = {}
        for reaction in members:
            if reaction.id not in cache:
                print(f"[{pathway}] {reaction.id}", flush=True)
                cache[reaction.id] = reaction_ec_numbers(reaction, args.offline)
            mapping[pathway][reaction.id] = cache[reaction.id]

    reaction_path, library_path = write_workbooks(mapping, args.output)
    print(f"Reaction-to-EC workbook: {reaction_path}")
    print(f"EC-to-reaction workbook: {library_path}")
    errors = sum(numbers == ["Error"] for numbers in cache.values())
    if errors:
        LOGGER.error("%d reactions could not be resolved because lookups failed.", errors)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
