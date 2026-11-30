#IMPORTS
from warnings import warn
import csv
import sys 
import pickle

from IPython.display import display, clear_output
from tabulate import tabulate

from Class import *
from Pattern import *
from Equations import *
from equations_mass_balance import *
from mass_balance import *

#CONSTANTS
#Poner como argv
reactions_file = input('Write reactions file name: ')
metabolites_file = input('Write metabolites file name: ')

#READ INPUT
mode = sys.argv[1]

if mode == 'STRUCTURE':
    option = int(sys.argv[2])


#IMPORT METABOLITES AND REACTION LIST
reactions = {}
with open(reactions_file, 'r') as file:
    csvreader = csv.reader(file)
    flag = 0
    for row in csvreader:
        if flag == 0:
            flag = 1
        else:
            reactions[row[0]] = row[1]

metabolites = {}
with open(metabolites_file, 'r') as file:
    csvreader = csv.reader(file)
    flag = 0
    for row in csvreader:
        if flag == 0:
            flag = 1
        else:
            metabolites[row[0]] = row[1:]

#TRANSFORM METABOLITE AND REACTION LIST INTO FAKE COMPOUNDS AND REACTIONS
metabolites_list = {}
for metabolite in metabolites:
    loi_line = metabolites[metabolite][11]
    if loi_line == 'NaN':
        continue
    mol = generate_LOI(loi_line)
    metabolites_list[metabolite] = FakeCompound(metabolite, mol)

reactions_list = {}
for reaction_ in reactions:
    mets = [[],[]]
    entire_reaction = reactions[reaction_].split(' --> ')
    for side in range(2):
        mets[side] = entire_reaction[side].split(' + ')

    reactions_list[reaction_] = FakeReaction(reaction_, mets[0][0], mets[1][0])
    reactions_list[reaction_].add_reactants(mets[0][1:], 1) #Add all substrates
    reactions_list[reaction_].add_reactants(mets[1][1:], 2) #Add all products

original_reactions_list = copy.deepcopy(reactions_list)
#Delete reactions containing metabolites with unknown structure
for id in list(reactions.keys()):
    equation = reactions[id]
    if 'pcholdoc_hs_e' in equation or 'pcholet_hs_e' in equation or 'pe13_hs_e' in equation:
        del reactions[id]
        del reactions_list[id]
        del original_reactions_list[id]
#display(reactions_list['LCAT35e'].Substrate())

#MODE 1: Mass balancing through coefficients and addition of H or H2O
if mode == 'COEFFICIENTS':
    #Make dictionary with metabolites' formulas
    formulas = {}
    for metabolite in metabolites_list:
        formulas[metabolite[:-2]] = metabolites_list[metabolite].Formula1()

    balanced_reactions = []
    #Check coefficients
    for reaction_ID in list(reactions_list.keys()): 
        #Create equation string with metabolite formulas              
        equation = reactions[reaction_ID].split()
        for element in equation:
            if element[:-2] in formulas:
                equation[equation.index(element)] = formulas[element[:-2]]
            if element == '-->':
                equation[equation.index(element)] = '->'
        eq = ' '.join(equation)
        
        MB = [[],[]]
        NewSpecies = [[],[]]
        AllSpecies = [[],[]]

        (MB[0], MB[1], AddH, AddH2O, NewSpecies[0], NewSpecies[1], AllSpecies[0], AllSpecies[1], eq, eq_init, TestOfBalance) = mass_balance(eq, reaction_ID)
        balanced_reactions.append([reaction_ID, eq_init, eq, str(MB)]) #[Initial equation, new equation with added species, mass balance coefficients]

    print(tabulate(balanced_reactions, headers = ['Reaction ID', 'Initial reaction', 'New reaction', 'Coefficients'],tablefmt="fancy_grid"))
    
    headers = ['Reaction ID', 'Initial reaction', 'New reaction', 'Coefficients']
    with open('Mass_balance_coefficients.csv', 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(headers)
        writer.writerows(balanced_reactions)   

#MODE 2: Mass balancing through structure (add other metabolites)
elif mode == 'STRUCTURE':
    #Option 0: Mass balance only with metabolites in original reaction
    if option == 0:
        print('SEARCHING IN ORIGINAL REACTION...')
        ONLINE_SEARCH= False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = {}
            unique_reac_list = {}

            mets = [[],[]]
            entire_reaction = reactions[reaction_].split(' --> ')
            for side in range(2):
                mets[side] = entire_reaction[side].split(' + ')
                for met in mets[side]:
                    unique_met_list[met] = metabolites_list[met] 
            
            reactions_list = copy.deepcopy(original_reactions_list)

            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_original_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)
    
    #Option 1: Mass balance first with metabolites in original reaction then try with mtabolites from entire metabolite list
    elif option == 1:
        print('SEARCHING IN ORIGINIAL REACTION...')
        ONLINE_SEARCH = False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = {}
            unique_reac_list = {}

            mets = [[],[]]
            entire_reaction = reactions[reaction_].split(' --> ')
            for side in range(2):
                mets[side] = entire_reaction[side].split(' + ')
                for met in mets[side]:
                    unique_met_list[met] = metabolites_list[met] 
            
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_original_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)
    

        print('SEARCHING IN ENTIRE METABOLITES LIST...')
        ONLINE_SEARCH = False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = metabolites_list
            unique_reac_list = {}
            
            reactions_list = copy.deepcopy(original_reactions_list)

           #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_list_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)

    #Option 2: Mass balance first with metabolites in original reaction then try with online metabolites
    elif option == 2:   
        
        print('SEARCHING IN ORIGINAL REACTION...')
        ONLINE_SEARCH = False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = {}
            unique_reac_list = {}

            mets = [[],[]]
            entire_reaction = reactions[reaction_].split(' --> ')
            for side in range(2):
                mets[side] = entire_reaction[side].split(' + ')
                for met in mets[side]:
                    unique_met_list[met] = metabolites_list[met] 
            
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_original_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)
        
        print('SEARCHING ONLINE...')
        ONLINE_SEARCH = True
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = metabolites_list
            unique_reac_list = {}
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_online_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)
    
    #Option 3: Mass balance first with metabolites in original reaction, then try first with metabolite list and finally with online metabolites
    elif option == 3:
        print('SEARCHING IN ORIGINAL REACTION...')
        ONLINE_SEARCH = False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = {}
            unique_reac_list = {}

            mets = [[],[]]
            entire_reaction = reactions[reaction_].split(' --> ')
            for side in range(2):
                mets[side] = entire_reaction[side].split(' + ')
                for met in mets[side]:
                    unique_met_list[met] = metabolites_list[met] 
            
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)

            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_original_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)

        print('SEARCHING IN ENTIRE METABOLITES LIST...')
        ONLINE_SEARCH = False
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = metabolites_list
            unique_reac_list = {}
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_list_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)

        print('SEARCHING ONLINE...')
        ONLINE_SEARCH = True
        values = [['Reaction ID', 'Substrate tested', 'Product tested', 'All Substrates', 'All products', 'Mass balanced?']]
        for reaction_ in list(reactions_list.keys()):
            unique_met_list = metabolites_list
            unique_reac_list = {}
            
            reactions_list = copy.deepcopy(original_reactions_list)
            
            #Create all possible substrate-product combinations to test
            n = 1
            for sub in reactions_list[reaction_].Substrate():
                for prod in reactions_list[reaction_].Product():
                    unique_reac_list[reaction_ + '-' + str(n)] =  FakeReaction(reaction_, sub[2], prod[2])
                    n += 1

            metabolites_by_size = IDs_by_size(list(unique_met_list.keys()), unique_met_list)
            balance_check = mass_balance_reactions(metabolites_by_size, unique_met_list, unique_reac_list, ONLINE_SEARCH)
            
            #Save values
            i = 0
            for id in unique_reac_list:
                reactant_tested = unique_reac_list[id].reactant
                product_tested = unique_reac_list[id].product
                all_substrates = str([x[2] for x in unique_reac_list[id].Substrate()])
                all_products = str([x[2] for x in unique_reac_list[id].Product()])
                mass_balanced = balance_check[i]
                values.append([id, reactant_tested, product_tested, all_substrates, all_products, mass_balanced])
                i += 1

            with open('Mass_balance_online_metabolites.csv', 'w', newline='') as file:
                writer = csv.writer(file)
                writer.writerows(values)
        
    else:
        print('No correct option provided. Option should be between 0 and 3')

else:
    print('No correct mode provided. Mode can only be STRUCTURE or COEFFICIENTS')

