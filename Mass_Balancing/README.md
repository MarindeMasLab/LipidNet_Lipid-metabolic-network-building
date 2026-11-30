# Mass Balancing Algorithm
This algorithm extracts only the mass balancing pipeline described in LipidNet algorithm in order to generalize the algorithm for any mass-balancing requirements. 

The algorithm takes as input both a list of reactions that need to be mass-balanced and a list of all the metabolites involved in those reactions (see format on example files: `LCAT_metabolites.csv` and `LCAT_reactions.csv`). The algorithm has two distinct pipelines:
1. **Coefficient mass_balance:** Takes current metabolites within the reaction and tries to find a coefficient combination that mass balances the reaction. This pipeline may also add  protons (H) or water (H2O) to either side of the reaction to mass balance it.
2. **Structural mass balance:** From the original reaction takes one substrate and one product, calculates the Maximum Common Substructure (MCS) between them, creates a query structure with atoms not in the MCS and tries to find the most similar metabolite to said query structure. The process is repeated until the reaction is mass-balanced. In order to search for the most similar metabolites, the algorithm takes 4 different options:
    - **Option 0:** Search only in metabolites that are already part of the reaction.
    - **Option 1:** Search fisrt in metabolites that are already part of the reaction and then in the entire metabolites list.
    - **Option 2:** Search fisrt in metabolites that are already part of the reaction and then online.
    - **Option 3:** Search fisrt in metabolites that are already part of the reaction, then in the entire metabolites list and finally online.

Since this process can only be done with one substrate and one product, all possible substrate-product combinations in the original reaction are tested in order to find the best match.

## User guide
In order to execute the algorithm the following line should be run:

`check_mass_balance.py MODE OPTION`

Where `MODE` should be replaced with `COEFFCIENTS` or `STRUCTURE` depending on the desired pipeline and `OPTION` should be replaced with the number corresponding to the desired structure mass balancing option described above. This number can be ommited if `COEFFICIENT` pipeline is selected. 

**Example line for coefficent mode**
`python check_mass_balance.py COEFFICIENTS`

**Example line for structure mode**
`python check_mass_balance.py STRUCTURE 3`

The algorithm then asks the user to input both names for the csv files containing the metabolites list and the reactions list (see format on example files: `LCAT_metabolites.csv` and `LCAT_reactions.csv`).

Finally the algorithm saves the mass balancing results in a csv file. If COEFFICIENTS mode is selected the results are saved in `Mass_balance_coefficients.csv` and if STRUCTURE mode is selected, depending on the option selected, the results are saved in `Mass_balance_..._metabolites.csv`.  