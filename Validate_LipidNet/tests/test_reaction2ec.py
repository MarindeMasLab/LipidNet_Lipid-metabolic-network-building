import contextlib
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import cobra
import openpyxl
import requests
from cobra.core import Group


VALIDATION_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(VALIDATION_ROOT / "analysis"))

import generate_ec_validation_report
import reaction2ec


def response(text="", payload=None, links=None):
    result = Mock()
    result.text = text
    result.json.return_value = payload
    result.links = links or {}
    return result


def sparql_response(*numbers):
    return response(
        payload={
            "results": {
                "bindings": [{"ec": {"value": number}} for number in numbers]
            }
        }
    )


def make_model(path):
    model = cobra.Model("test")
    a = cobra.Metabolite("a_c", compartment="c")
    b = cobra.Metabolite("b_c", compartment="c")
    annotated = cobra.Reaction("annotated")
    annotated.add_metabolites({a: -1, b: 1})
    annotated.annotation["ec-code"] = ["1.1.1.1", "2.7.1.1"]
    lookup = cobra.Reaction("lookup")
    lookup.add_metabolites({a: -1, b: 1})
    lookup.annotation["kegg.reaction"] = "R12345"
    gene_linked = cobra.Reaction("gene")
    gene_linked.add_metabolites({a: -1, b: 1})
    gene_linked.gene_reaction_rule = "gene1"
    model.add_reactions([annotated, lookup, gene_linked])
    model.genes.get_by_id("gene1").annotation["ncbigene"] = "2597"
    for index, name in enumerate(reaction2ec.DEFAULT_PATHWAYS):
        group = Group(f"group_{index}", name=name)
        group.add_members([annotated, lookup, gene_linked])
        model.add_groups([group])
    cobra.io.write_sbml_model(model, str(path))


class ReactionMappingTests(unittest.TestCase):
    def test_direct_annotations_are_deduplicated_without_network(self):
        reaction = cobra.Reaction("direct")
        reaction.annotation["ec-code"] = ["1.1.1.1", "1.1.1.1", "2.7.1.1"]
        with patch.object(reaction2ec.requests, "get") as get:
            numbers = reaction2ec.reaction_ec_numbers(reaction, offline=False)
        self.assertEqual(numbers, ["1.1.1.1", "2.7.1.1"])
        get.assert_not_called()

    def test_kegg_lookup_only_reads_enzyme_field(self):
        reaction = cobra.Reaction("lookup")
        reaction.annotation["kegg.reaction"] = "R00710"
        record = (
            "ENTRY       R00710                      Reaction\n"
            "NAME        unrelated 1.1.1.1\n"
            "ENZYME      1.2.1.3  1.2.1.5\n"
            "            1.2.1.47\n"
            "PATHWAY     unrelated 2.7.1.1\n"
        )
        with patch.object(reaction2ec.requests, "get", return_value=response(record)) as get:
            numbers = reaction2ec.reaction_ec_numbers(reaction, offline=False)
        self.assertEqual(numbers, ["1.2.1.3", "1.2.1.5", "1.2.1.47"])
        get.assert_called_once_with(
            "https://rest.kegg.jp/get/R00710", params=None, timeout=10
        )

    def test_metanetx_lookup_only_reads_ec_cell(self):
        reaction = cobra.Reaction("metanetx")
        reaction.annotation["metanetx.reaction"] = "MNXR152236"
        html = (
            "<table><tr><td>description</td><td>9.9.9.9</td></tr>"
            "<tr><td>EC number</td><td>2.4.1.14</td></tr></table>"
        )
        with patch.object(reaction2ec.requests, "get", return_value=response(html)):
            self.assertEqual(reaction2ec.reaction_ec_numbers(reaction, False), ["2.4.1.14"])

    def test_bigg_and_biocyc_use_exact_metanetx_cross_references(self):
        for source, identifier, expected in (
            ("bigg.reaction", "PFK", "bigg.reaction:PFK"),
            ("biocyc", "META:6PFRUCTPHOS-RXN", "metacyc.reaction:6PFRUCTPHOS-RXN"),
        ):
            with self.subTest(source=source):
                result = sparql_response("2.7.1.11")
                with patch.object(reaction2ec.requests, "get", return_value=result) as get:
                    self.assertEqual(
                        reaction2ec.lookup_reaction(source, identifier), ["2.7.1.11"]
                    )
                self.assertIn(expected, get.call_args.kwargs["params"]["query"])

    def test_rhea_lookup_accepts_directional_reactions(self):
        result = sparql_response("http://purl.uniprot.org/enzyme/2.7.1.11")
        with patch.object(reaction2ec.requests, "get", return_value=result) as get:
            self.assertEqual(reaction2ec.lookup_rhea("RHEA:16110"), ["2.7.1.11"])
        query = get.call_args.kwargs["params"]["query"]
        self.assertIn("directionalReaction|rh:bidirectionalReaction", query)

    def test_failed_reaction_lookup_can_fall_back_to_gene(self):
        reaction = cobra.Reaction("gene_fallback")
        reaction.annotation["rhea"] = "1234"
        reaction.gene_reaction_rule = "gene1"
        gene = next(iter(reaction.genes))
        gene.annotation["ncbigene"] = "5678"
        with (
            patch.object(
                reaction2ec.requests,
                "get",
                side_effect=[
                    requests.Timeout("timed out"),
                    response("Entry\tEC number\nP04406\t1.2.1.12; 2.6.99.-\n"),
                ],
            ) as get,
            self.assertLogs("reaction2ec", level="WARNING"),
        ):
            numbers = reaction2ec.reaction_ec_numbers(reaction, offline=False)
        self.assertEqual(numbers, ["1.2.1.12", "2.6.99.-"])
        self.assertEqual(get.call_count, 2)
        self.assertEqual(get.call_args.args[0], "https://rest.uniprot.org/uniprotkb/search")
        self.assertEqual(get.call_args.kwargs["params"]["query"], "xref:GeneID-5678")

    def test_unexpected_database_response_is_an_error(self):
        reaction = cobra.Reaction("invalid_response")
        reaction.annotation["metanetx.reaction"] = "MNXR123"
        with (
            patch.object(reaction2ec.requests, "get", return_value=response("<html>Blocked</html>")),
            self.assertLogs("reaction2ec", level="WARNING"),
        ):
            self.assertEqual(reaction2ec.reaction_ec_numbers(reaction, False), ["Error"])

    def test_gene_lookup_reads_and_deduplicates_all_pages(self):
        next_page = "https://rest.uniprot.org/uniprotkb/search?cursor=next"
        pages = [
            response(
                "Entry\tEC number\nP1\t1.2.1.12\n",
                links={"next": {"url": next_page}},
            ),
            response("Entry\tEC number\nP2\t1.2.1.12; 2.6.99.-\n"),
        ]
        with patch.object(reaction2ec.requests, "get", side_effect=pages):
            self.assertEqual(reaction2ec.lookup_gene("2597"), ["1.2.1.12", "2.6.99.-"])

    def test_incomplete_gene_response_is_not_treated_as_missing_annotation(self):
        with patch.object(
            reaction2ec.requests, "get", return_value=response("Entry\tEC number\nP1\n")
        ):
            with self.assertRaisesRegex(reaction2ec.LookupResponseError, "incomplete row"):
                reaction2ec.lookup_gene("2597")

    def test_failed_and_absent_lookups_are_distinguished(self):
        reaction = cobra.Reaction("failed")
        reaction.annotation["rhea"] = "1234"
        with (
            patch.object(reaction2ec.requests, "get", side_effect=requests.Timeout("timed out")),
            self.assertLogs("reaction2ec", level="WARNING"),
        ):
            self.assertEqual(reaction2ec.reaction_ec_numbers(reaction, False), ["Error"])
        self.assertEqual(reaction2ec.reaction_ec_numbers(cobra.Reaction("missing"), False), ["N/A"])

    def test_sheet_name_collisions_fail_before_writing(self):
        with self.assertRaisesRegex(ValueError, "collide"):
            reaction2ec.sheet_names(["a" * 31 + "1", "a" * 31 + "2"])
        with self.assertRaisesRegex(ValueError, "collide"):
            reaction2ec.sheet_names(["Pathway", " Pathway "])


class WorkbookIntegrationTests(unittest.TestCase):
    def test_offline_cli_outputs_are_compatible_with_validation_report(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "model.xml"
            prefix = root / "nested" / "ec_mapping"
            make_model(model_path)
            command = [
                sys.executable,
                str(VALIDATION_ROOT / "analysis" / "reaction2ec.py"),
                "--model",
                str(model_path),
                "--output",
                str(prefix),
                "--offline",
            ]
            subprocess.run(command, check=True, capture_output=True, text=True)
            reaction_path = root / "nested" / "ec_mapping_pathway_reactions_with_ec.xlsx"
            library_path = root / "nested" / "ec_mapping_ec_number_library.xlsx"
            mapping = generate_ec_validation_report.load_ec_mapping(reaction_path)
            self.assertEqual(set(mapping), set(reaction2ec.DEFAULT_PATHWAYS))
            for reactions in mapping.values():
                self.assertEqual(reactions["annotated"], ["1.1.1.1", "2.7.1.1"])
                self.assertEqual(reactions["lookup"], ["N/A"])
                self.assertEqual(reactions["gene"], ["N/A"])
            library = openpyxl.load_workbook(library_path, read_only=True)
            rows = list(library.worksheets[0].values)
            headers = rows[0]
            ec_column = headers.index("1.1.1.1")
            na_column = headers.index("N/A")
            self.assertEqual({row[ec_column] for row in rows[1:] if row[ec_column]}, {"annotated"})
            self.assertEqual({row[na_column] for row in rows[1:] if row[na_column]}, {"gene", "lookup"})
            library.close()

    def test_long_pathway_name_is_resolved_for_the_report(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pathway = "A pathway name longer than thirty-one characters"
            validation_dir = root / "validations"
            (validation_dir / pathway).mkdir(parents=True)
            reaction_path, _ = reaction2ec.write_workbooks(
                {pathway: {"reaction": ["1.2.3.4"]}}, root / "mapping"
            )
            mapping = generate_ec_validation_report.load_ec_mapping(
                reaction_path, validation_dir
            )
            self.assertEqual(mapping[pathway]["reaction"], ["1.2.3.4"])

    def test_ambiguous_pathway_names_fail_in_the_report(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pathway = "a" * 31 + "1"
            validation_dir = root / "validations"
            (validation_dir / pathway).mkdir(parents=True)
            (validation_dir / ("a" * 31 + "2")).mkdir()
            reaction_path, _ = reaction2ec.write_workbooks(
                {pathway: {"reaction": ["1.2.3.4"]}}, root / "mapping"
            )
            with self.assertRaisesRegex(ValueError, "Ambiguous validation pathways"):
                generate_ec_validation_report.load_ec_mapping(reaction_path, validation_dir)

    def test_gene_fallback_uses_annotations_loaded_from_sbml(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "model.xml"
            make_model(model_path)

            def fake_get(url, params=None, timeout=None):
                if url == "https://rest.uniprot.org/uniprotkb/search":
                    return response("Entry\tEC number\nP04406\t1.2.1.12\n")
                if url == "https://rest.kegg.jp/get/R12345":
                    return response("ENTRY       R12345                      Reaction\n")
                self.fail(f"Unexpected lookup: {url}")

            with (
                patch.object(reaction2ec.requests, "get", side_effect=fake_get),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                status = reaction2ec.main(
                    [
                        "--model",
                        str(model_path),
                        "--output",
                        str(root / "mapping"),
                        "--pathway",
                        reaction2ec.DEFAULT_PATHWAYS[0],
                    ]
                )
            self.assertEqual(status, 0)
            mapping = generate_ec_validation_report.load_ec_mapping(
                root / "mapping_pathway_reactions_with_ec.xlsx"
            )
            self.assertEqual(mapping[reaction2ec.DEFAULT_PATHWAYS[0]]["gene"], ["1.2.1.12"])

    def test_failed_online_lookup_writes_error_and_returns_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            model_path = root / "model.xml"
            make_model(model_path)
            with (
                patch.object(reaction2ec.requests, "get", side_effect=requests.Timeout("timed out")),
                self.assertLogs("reaction2ec", level="WARNING"),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                status = reaction2ec.main(
                    [
                        "--model",
                        str(model_path),
                        "--output",
                        str(root / "mapping"),
                        "--pathway",
                        reaction2ec.DEFAULT_PATHWAYS[0],
                    ]
                )
            self.assertEqual(status, 1)
            mapping = generate_ec_validation_report.load_ec_mapping(
                root / "mapping_pathway_reactions_with_ec.xlsx"
            )
            self.assertEqual(mapping[reaction2ec.DEFAULT_PATHWAYS[0]]["lookup"], ["Error"])


if __name__ == "__main__":
    unittest.main()
