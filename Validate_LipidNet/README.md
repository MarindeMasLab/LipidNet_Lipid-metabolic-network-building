# LipidNet validation analysis

`run_analysis_pipeline.py` regenerates all summaries, statistical analyses, and
figures from the saved LipidNet validations. Maintained implementations live in
`analysis/`; the workflow does not use legacy files.

## Inputs

- `Validations/`: saved pathway validation runs.
- `pathway_reactions_with_ec_2.xlsx`: reaction-to-EC mapping workbook.

## Run the analysis

```bash
python3 run_analysis_pipeline.py --clean
```

Generated tables and figures are written to `results/`. The complete workflow
runs 17 ordered stages, including report generation, EC analyses, clustered
heatmaps, pathway-size analysis, heuristic/BIC/slope plateau analyses, and
top-contributor plots.

```bash
# Inspect commands without writing files
python3 run_analysis_pipeline.py --dry-run

# Generate source reports only
python3 run_analysis_pipeline.py --stage report --clean

# Analyze reports already present in results/tables
python3 run_analysis_pipeline.py --stage analyses

# Faster statistically valid smoke run
python3 run_analysis_pipeline.py --permutations 1000 --clean
```

Use `--validation-dir`, `--ec-workbook`, and `--output-dir` to override input or
output locations. The default plateau trend tests use 100,000 permutations.

## Create an EC mapping

The EC-mapping tool is adapted from the validation utility in
`lipidnet_test-validation`. In a Python environment with `pip`, install its
dependencies with:

```bash
python3 -m pip install -r requirements-ec-mapping.txt
```

From this directory, generate both reaction-to-EC and EC-to-reaction workbooks:

```bash
python3 analysis/reaction2ec.py --model Recon3D.xml --output results/ec_mapping
```

By default this maps the two pathways used by the original utility:
`N-glycan metabolism` and `N-glycan degradation`. To select other pathways,
repeat `--pathway`:

```bash
python3 analysis/reaction2ec.py --model Recon3D.xml --output results/ec_mapping \
  --pathway "Fatty acid oxidation" --pathway "N-glycan metabolism"
```

The tool uses existing reaction EC annotations first, then looks up reaction
identifiers in KEGG, Rhea, and MetaNetX (including BiGG and BioCyc/MetaCyc
cross-references). If necessary, it looks up NCBI GeneIDs in UniProt.
Online lookups send those identifiers to the respective services and may
return ambiguous matches; review the mapping before scientific use. To avoid
network requests, add `--offline`; reactions lacking direct EC annotations
are then marked `N/A`. In particular, the bundled model has no direct EC
annotations for the default pathways, so an offline mapping of those pathways
contains only `N/A`.

The outputs are `results/ec_mapping_pathway_reactions_with_ec.xlsx` and
`results/ec_mapping_ec_number_library.xlsx`. Failed online lookups are
reported as `Error` if no other source resolves the reaction, and the command
exits with a nonzero status. The reaction workbook can be used as input to the
existing report:

```bash
python3 run_analysis_pipeline.py --stage report \
  --ec-workbook results/ec_mapping_pathway_reactions_with_ec.xlsx
```

The report includes only the selected pathways; the supplied default workbook
still covers the original 14 pathways. Excel sheet names are limited to 31
characters; the report resolves longer pathway names from their matching
directories in `Validations/`.

Run the focused mapping tests with:

```bash
python3 -m unittest discover -s tests -p 'test_reaction2ec.py'
```

## Generate validation runs

The original validation engine remains available:

```bash
python3 validateLipidNet.py PATHWAY MODE
```

`MODE` is `DF`, `HP NAME VALUE`, or `L0 ITERATION`. Pathway indices are defined
inside `validateLipidNet.py`. The analysis pipeline consumes existing validation
runs and does not rerun this expensive generation step.