# LipidNet
Run Lipid Net

## User guide
How to use in terminal:

`python LipidNet.py`

The correct execution of this code requires the following files:

- Lipids_of_interest.txt (containing SMILES or INCHI for lipids of interest. See example file for format).
- model_variables.pkl (Pickle file containing data from original GEM reconstruction on the following order: Compartments, Metabolites, Genes and Reactions).
- special_compounds.txt (containing KEGG IDs of compounds that have a known repeated unit).