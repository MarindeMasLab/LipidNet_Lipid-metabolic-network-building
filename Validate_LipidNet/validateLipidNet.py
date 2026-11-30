'''
How to use:
    In terminal: python validateLipidNet.py parameter 1 parameter 2
    where 
        first parameter: 3 is the pathway 3 in the list of pathways below
        second parameter: 3 options
            HP: test a given value for a given hyperparameter -> HP "name of the hyperparameter" "value of the hyperparameter" (i.e. HO Threshold 2)
            L0: iterate with different layer zero -> L0 "iteration where the algorithm has to start from" (i.e. L0 0 or L0 200)
            DF: test with the default hyperparameter values -> DF
    Example: python validateLipidNet.py 3 L0 0

[0] Sphingolipid metabolism              	
[1] Steroid metabolism           	
[2] N-glycan degradation            	
[3] O-glycan metabolism     	
[4] Fatty acid oxidation 
[5] Phosphatidylinositol phosphate metabolism 
[6] Glycerophospholipid metabolism 
[7] Triacylglycerol synthesis 
[8] Eicosanoid metabolism 
[9] N-glycan synthesis
[10] Fatty acid synthesis 
[11] Inositol phosphate metabolism 
[12] Glycosphingolipid metabolism 
[13] N-glycan metabolism 
'''

#IMPORTS
import os
from warnings import warn
import re
import pickle
import csv
import sys 
import itertools
import random
import math

from IPython.display import display, clear_output
import networkx as nx
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
from rdkit.Chem.Draw import SimilarityMaps
from PIL import Image

import libsbml as ls
import pubchempy as pcp
import numpy as np


from Class import *
from Pattern import *
from Equations import *

#GENERAL VARIABLES AND HYPER PARAMETERS
EXTRA_FORMULA = 'Extra_Formula.txt'
VARIABLES_FILE_VALIDATION = "model_variables_validation.pkl" # File containing the validation expanded network.
LOI_FILE = "Lipids_of_interest.txt"  # File containing the list of lipids of interest.
RECON_FILE = "Recon3D.xml"  # SBML file of the model Recon3D (See the validation part).
IMAGES_FOLDER = 'NodeImages'  # Folder where we save compounds' images (for network representation).
TIMEOUT = 0.1  # Timeout used for HTML requests.
THRESHOLD = 25  # Maximum size of R-group we allow to attach (to avoid having very small molecules connected to every LOI).
MINIMAL_MATCH = 5  # Minimum size of a match to be considered an overlap.
MAXIMAL_PATTERN_SIZE = 4  # Maximum size of a pattern (when trying to connect lipids by repeats of an unkown pattern).
COMPARTMENT_SUFFIX = 2  # Size of the compartment suffix (e.g. '_cy' in Programa_3.py, '_c' in Recon3D).
PROGRAMA_COMPARTMENT_SUFFIX = 2  # Temporary: Programa_3.py's value while COMPARTMENT_SUFFIX is fixed to Recon3D's value
CYTOSOL_SUFFIX = '_c'  # Suffix for cytosol compartment.
MAX_BACK_COUNT = 4  # Max number of times we can "go_backwards" in the MCS when searching for added or substituted compounds.

#New parameters
MIN_SIZE_LAYER_0 = 2 #Minimum size for layer 0 creation during validation
MCS_TOLERANCE = 0 #Maximum value of tolerance when 2 or more MCS associations are found for a specific LOI. Value between 0 and 1
ONLINE_SEARCH_VALIDATION = False #For validation purposes, online search should be ommited. For real purposes, this should be True
LAYER0_ITERATIONS = 5 #Amount of iterations we want to make for creation of layer 0

#Read input from terminal
path = int(sys.argv[1]) #Pathway to validate
val_mode = sys.argv[2] #Mode to check: can be Hyperparameters, Layer0 or default algorithm
if val_mode == 'HP':
    hyperparameter = sys.argv[3] #Hyper parameter to check
    hyper_value = int(sys.argv[4]) #Hyperparameter value
    first_iteration = 0 #Avoid error
    #Set value to given hyperparameter
    if hyperparameter == 'THRESHOLD':
        THRESHOLD = hyper_value
        print('THRESHOLD = ' + str(THRESHOLD))
    elif hyperparameter == 'MAXIMAL_PATTERN_SIZE':
        MAXIMAL_PATTERN_SIZE = hyper_value
        print('MAXIMAL_PATTERN_SIZE = ' + str(MAXIMAL_PATTERN_SIZE))
    elif hyperparameter == 'MAX_BACK_COUNT':
        MAX_BACK_COUNT = hyper_value
        print('MAX_BACK_COUNT = ' + str(MAX_BACK_COUNT))
if val_mode == 'L0':
    first_iteration = int(sys.argv[3])
if val_mode == 'DF':
    first_iteration = 0
#RDKIT MOLECULE GENERATION
def generate_molecule(id):
    """Fetch the Mol file from the KEGG page and generate a rdkit molecule for the ID provided.
    
    Parameters
    ----------
    id : str
        KEGG ID of the compound.
        
    Returns
    -------
    mol_file : str
        Mol file of the compound's structure
    compound_mol : rdkit Mol object
        molecule representing the structure of the compound
    """
    #ID string correction
    split_vec = id.split('_')
    id = split_vec[0]
    

    mol_file = getHtml('https://www.genome.jp/dbget-bin/www_bget?-f+m+compound+'+id, TIMEOUT)
    try: 
        mol_file = mol_file.decode('utf-8')
    except:
        pass
    r_group_line = re.findall('M  RGP.*\n', mol_file)
    if not r_group_line:
        mol_block = re.sub('M  [A-Z]{3}[\s\S]*M  END\n', 'M  END\n', mol_file)  # Keep only atoms positions and bonds
    else:
        # Also keep the R groups labels.
        mol_block = re.sub('M  [A-Z]{3}[\s\S]*M  END\n', r_group_line[0] + 'M  END\n', mol_file)
    compound_mol = Chem.MolFromMolBlock(mol_block) 
    if compound_mol is None:
        with open(EXTRA_FORMULA, 'r') as extra_formula:
            for line in extra_formula:
                if line.startswith(id):
                    representation = line.split('\t\t')[-1][:-1]
                    if representation.startswith('InChI='):
                        compound_mol = Chem.MolFromInchi(representation)
                    else:
                        compound_mol = Chem.MolFromSmiles(representation)
                    mol_file = Chem.MolToMolBlock(compound_mol)
    return (mol_file, compound_mol)

def generate_LOI(LOI_line):
    """Generate a rdkit molecule for the lipid of interest provided.
    
    Parameters
    ----------
    LOI_line : str
        one line of the LOI file
        
    Returns
    -------
    lipid : rdkit Mol object
        molecule representing the structure of the LOI
    """
    
    representation = LOI_line.split('\t')[1]
    if representation.startswith('InChI='):
        lipid = Chem.MolFromInchi(representation)
    else:  # SMILES representation
        lipid = Chem.MolFromSmiles(representation)
    return lipid

def sanitized_mol_from_SMARTS(SMARTS_string):
    """Generate and sanitize a molecule from its SMARTS representation.
    
    Parameters
    ----------
    smarts : str
        SMARTS representation of the molecule
    
    Returns
    -------
    mol : rdkit Mol object
        
    Notes
    -----
    mol is None if the SMARTS representation is incorrect.
    """
    
    mol = Chem.MolFromSmarts(SMARTS_string)
    # MolFromSmarts ignores charges, we have to add them if there were any in the SMARTS.
    if re.findall('[\+\-]', SMARTS_string): 
        ref = Chem.MolFromSmiles(SMARTS_string) # MolFromSmiles doesn't ignore those charges, ref will be our reference molecule
        charges = {}  # will contain charged atoms' indexes and their charge
        # Find atoms with charges
        for atom_ in ref.GetAtoms(): 
            if atom_.GetFormalCharge() != 0:
                charges[atom_.GetIdx()] = atom_.GetFormalCharge()
        # Find the corresponding atoms in mol and assign their charge
        match = ref.GetSubstructMatches(mol)[0]
        for idx_in_ref in charges:
            idx_in_mol = match.index(idx_in_ref)
            mol.GetAtomWithIdx(idx_in_mol).SetFormalCharge(charges[idx_in_ref])
    # Sanitize the molecule
    AllChem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    Chem.AssignStereochemistry(mol)
    return mol

class FakeCompound(compound):
    """Represent a compound in the network, notably storing its ID and structure. Child of Class.py's compound.
    
    Parameters
    ----------
    ident : str
    structure : rdkit Mol object
    repeat_unit : list of ints
        Indexes of structure's atoms that are part of the repeated pattern, if the compound has one (defaults to [])
    type : {'fictive', 'LOI', 'in_original_network', 'online'}
        Type of the compound: linking node created by the progamm, lipid of interest, compound of the original network or
        compound found during an online database search (defaults to 'fictive').
    
    Attributes
    ----------
    ident : str
    structure : rdkit Mol object
    repeat_unit : list of ints
    type : {'fictive', 'LOI', 'in_original_network'}
    elongation_checked : bool
        Has the terminal elongation pathway already been checked? (to avoid recomputation)
    repeat_checked : bool
        Has the elongation by addition of copies of repeat_unit pathway already been checked? (to avoid recomputation)
    degradation_checked : bool
        Has the terminal degradation pathway already been checked? (to avoid recomputation)
    terminal_atoms : list of ints
        Indexe(s) of the terminal carbon(s) (can be multiple if the main carbon chain ends with two methyl groups)
    image_file : str
    query_structure : rdkit Mol object
        Structure used when the compound is a query for a substructure match. It is build using SMARTS representation, with
        charges removed. This structure allows a '*' to match any atom, and for example an 'O-' to match any 'O'.
    R_group_labels : dict
        Labels of each R-group. Each R-group is an entry with the index of the '*' atom in self.structure as key, and
        the associated label as value.
        Labels are defined because not every R-group are equivalent, for some compounds, only certain R-groups are allowed,
        while for other compounds the same R-groups are not possible. To keep track of this, notably when mass balancing,
        we label R-groups. R-groups that are in the substrate and product of a same reaction will have the same label,
        as they represent the same pool of possible substructures. Other R-groups will have other labels.
        Non yet labelled groups will have label -1. Other labels will be non-negative integers.
    atributes : list
        Same as Class.py's compound.atributes
        
    Warns
    -----
    RuntimeWarning
        If the provided structure is None
    """
    
    def __init__(self, ident, structure, repeat_unit=[], type='fictive'):
        self.ident = ident
        if structure is None:
            warn('None molecule provided for fakeCompound construction', RuntimeWarning)
        self.structure = structure
        self.repeat_unit = repeat_unit
        self.type = type
        self.elongation_checked = False
        self.repeat_checked = False
        self.degradation_checked = False
        self.terminal_atoms = []
        self.image_file = os.path.join(IMAGES_FOLDER, self.ident+'.png')
        self.query_structure = Chem.MolFromSmarts(re.sub('[\+\-]', '', Chem.MolToSmiles(structure, isomericSmiles=True)))
        self.R_group_labels = {}
        for atom in self.structure.GetAtoms():
            if atom.GetSymbol()[0] in '*R':
                self.R_group_labels[atom.GetIdx()] = -1
        
        # Inherited attributes
        formula = Chem.rdMolDescriptors.CalcMolFormula(self.structure)
        formula = re.sub('\*', 'R', formula)
        formula = re.sub('\+', '', formula)
        self.atributes = [[(self.ident, self.ident)], [(formula, formula)]]
        
    def get_SMILES(self, with_Hs=True, root=-1):
        """Return the compound's SMILES representation.
        
        Parameters
        ----------
        with_Hs : bool
            Should the SMILES explicitly state all H (defaults to True)
        root : int
            Index of the atom from which the SMILES begins (defaults to -1, meaning SMILES canonicalization will define it)
        
        Returns
        -------
        str
        """
        
        return Chem.MolToSmiles(self.structure, isomericSmiles=True, allHsExplicit=with_Hs, rootedAtAtom=root)
            
    def get_terminal_atoms(self):
        """Find if needed, and return the indexes of the main carbon chain's terminal carbon(s).
        
        Returns
        -------
        list of ints
        
        Notes
        -----
        If terminal_atoms was void, it is updated to avoid later recomputation
        """
        
        if not self.terminal_atoms:
            # The carbon chain can start by a single-, double- or triple-bonded carbon.
            chain_SMARTS = ['[CH3]C', '[CH2]=C', '[CH]#C']  
            carbon_chains = []
            main_carbon_chain_candidates = []
            for possibility in chain_SMARTS:
                main_carbon_chain_candidates += list(self.structure.GetSubstructMatches(Chem.MolFromSmarts(possibility)))
            while main_carbon_chain_candidates:
                carbon_chains = main_carbon_chain_candidates
                main_carbon_chain_candidates = []
                for index in range(len(chain_SMARTS)):
                    chain_SMARTS[index] += '~C'
                    main_carbon_chain_candidates += list(self.structure.GetSubstructMatches(Chem.MolFromSmarts(
                                                                                                        chain_SMARTS[index])))
            # No more match for the extended carbon chain, the terminal atom is the first one of previous iteration's result.
            self.terminal_atoms = [chain[0] for chain in carbon_chains]
        return self.terminal_atoms
    
    def set_ID(self, new_ID):
        """Change compound's ID.
        
        Parameters
        ----------
        new_ID : str
        """
        
        self.ident = new_ID
        self.atributes[0] = [(new_ID, new_ID)]
    
    def generate_image(self):
        """Generate an image file representing the compound."""
        Draw.MolToFile(self.structure, self.image_file, size=(500,200), kekulize=False, highlightAtoms=self.repeat_unit)
        
    def to_dict(self):
        """Return a dict representation of the compound"""
        self.generate_image()
        return {'SMILES' : self.get_SMILES(), 'type' : self.type,
                'image' : 'file:///'+os.path.abspath(self.image_file).replace('\\','/')}
    
    def get_reactions(self, reactions_list):
        """Return the Ids of the reactions the metabolite is involved in.
        
        Parameters
        ----------
        reactions_list : dict
            FakeReaction objects, with their ID as key.
            
        Returns
        -------
        IDs_list : list of str.
        """
        
        IDs_list = []
        for reaction_ID in reactions_list:
            species_involved = [x[1] for x in reactions_list[reaction_ID].link[0]]
            if self.ident in species_involved:
                IDs_list.append(reaction_ID)
        return IDs_list   
                
class FakeReaction(reaction):
    """Represent a reaction in the network, notably storing its ID, reactants and products. Child of Class.py's reaction.
    
    Parameters
    ----------
    ID : str
    reactant : str
        ID of the reactant
    product : str
        ID of the product
    
    Attributes
    ----------
    ID : str
    reactant : str
    product : str
    liks : list
        Same ass Class.py reaction.py
    """
    
    def __init__(self, ID, reactant, product):
        self.ID = ID
        self.reactant = reactant
        self.product = product
        self.link = [[(reactant, reactant), (product, product)], [(1, reactant, reactant)], [(1, product, product)]]
        
    def add_reactants(self, reactants_list, where):
        """Add a list of substrates or products to the reaction (notably useful to mass balance it).
        
        Parameters
        ----------
        reactants_list : list of str
            list of IDs to add to the reaction.
        where : int
            Where should the IDs be added. If 1, they will be added to the substrates, if 2, to the products.
            
        Raises
        ------
        ValueError
            When where is neither 1 nor 2.
        """
        
        if where not in [1, 2]:
            raise ValueError("Invalid value for 'where': " + str(where)
                             + "\nWhere must be either 1 for substrates or 2 for products.")
        self.link[0] += [(x, x) for x in reactants_list]
        self.link[where] += [(1, x, x) for x in reactants_list]

#BASIC FUNCTIONS
def IDs_by_size(IDs_list, metabolites_list):
    """Associate a list of IDs to their corresponding compound's size.
    
    Parameters
    ----------
    IDs_list : list of str
        The IDs must be existing keys of metabolites_list
    metabolites_list : dict
        FakeCompounds indexed by their IDs
        
    Returns
    -------
    indexed_list : dict
        for each molecule size, list of IDs corresponding to a FakeCompound with that many atoms
    """
    indexed_list = {}
    for compound_ID in IDs_list:
        size = metabolites_list[compound_ID].structure.GetNumAtoms()
        if size in indexed_list:
            indexed_list[size].append(compound_ID)
        else:
            indexed_list[size] = [compound_ID]
    return indexed_list

#IDENTIFYING ADDITION OF REPEAT UNIT
def is_repeat_terminal(mol, repeat_unit):
    """Para saber si para una cierta molecula la unidad repetida esta asignada a los atomos terminales
    
    Parameters
    ----------
    mol: la estructura de la libreria rdkit de la molecula
    repeat_unit: lita con los indices que corresponde a la unidad repetida
        
    Returns
    -------
    True si la unidad repetida esta en los atomos terminales, False si no
    """
    fragment_SMILES = Chem.MolFragmentToSmiles(mol, repeat_unit, allHsExplicit=True, isomericSmiles=True)
    fragment_mol = Chem.MolFromSmiles(fragment_SMILES, sanitize=False)
    Chem.SanitizeMol(fragment_mol, Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_KEKULIZE)

    #Check if new fragment is not in terminal atoms
    edges = []
    for atom_ in fragment_mol.GetAtoms():
        if atom_.GetTotalValence()-atom_.GetFormalCharge() < Chem.GetPeriodicTable().GetDefaultValence(atom_.GetSymbol()): 
            edges.append(atom_.GetIdx())
            atom_.SetAtomMapNum(len(edges))
    if len(edges) == 1:
        #display(Draw.MolToImage(mol, highlightAtoms = unit))
        return (True, None, None)
    else:
        return (False, fragment_mol, edges)

def change_repeat_unit(mol, fragment):
    """Cambia la unidad repetida a otro lugar si qes que la unidad repetida esta en una zona terminal
    
    Parameters
    ----------
    mol: la estructura de la libreria rdkit de la molecula
    fragment: lita con los indices que corresponde al fragmento repetido
        
    Returns
    -------
    new_fragment_mol: objeto tipo mol que contiene la unidad repetida
    unit: lita con los indices que corresponde al nuevo fragmento repetido
    """
    fragment_SMILES = Chem.MolFragmentToSmiles(mol, fragment, allHsExplicit=True, isomericSmiles=True)
    fragment_mol = Chem.MolFromSmiles(fragment_SMILES, sanitize=False)
    matches = mol.GetSubstructMatches(fragment_mol) #Make match with every repeat unit in molecule
    for unit in matches:
        (is_terminal, new_fragment_mol, edges) = is_repeat_terminal(mol, unit)
        if not is_terminal:
            if len(edges) == 2 and not any(check in unit for check in fragment):
                #display(Draw.MolToImage(mol, highlightAtoms = unit))
                return (new_fragment_mol, unit)
    return (None, None)

def repeat_fragment(mol_org, fragment, repeats=1):
    """Return the product of an addition of a certain number of copies of a specified fragment to a molecule
    
    Create the SMILES corresponding to multiple copies of the fragment bonded together, and use it to create a reaction SMARTS.
    This reaction is run on the provided molecule to obtain the desired product.
    
    Parameters
    ----------
    mol : rdkit Mol object 
        The molecule we want to elongate
    fragment : list of ints 
       Indexes of the atoms in mol belonging to the fragment we want to repeat
    repeats : int
        number of copies of fragment to add (defaults to one)
        
    Returns
    -------
    productMol : rdkit Mol object

    Raises
    ------
    ValueError
        When fragment does not represent a segment of mol that can be simply repeated. 
        For example, some indexes do not correspond to atoms of mol. This error also raises when the fragment represented has
        several disconnected parts, or contains an incomplete ring or branch.
    """
    #print('REPEAT FRAGMENT') 
    mol = copy.deepcopy(mol_org) # Prevents the original molecule from being modified (when protecting atoms)
    #print('SMILES mol: ' + Chem.MolToSmiles(mol))
    #print('Fragment: ' + str(fragment))
    #print('Cantidad de carbones molécula: ' + str(len(re.findall('C',Chem.MolToSmiles(mol)))))
    fragment_SMILES = Chem.MolFragmentToSmiles(mol, fragment, allHsExplicit=True, isomericSmiles=True)
    fragment_mol = Chem.MolFromSmiles(fragment_SMILES, sanitize=False)
    #display(Draw.MolToImage(fragment_mol))
    # Manually sanitize the molecule to avoid automatic modifications of aromaticity
    Chem.SanitizeMol(fragment_mol, Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    #display(Draw.MolToImage(fragment_mol))
    if (fragment_mol is None) or ('.' in fragment_SMILES):
        raise ValueError("fragment doesn't represent a segment of a linear structure, and therefore can't be simply repeated.")
                         
    # Find the atoms on the edges of the fragment (the ones linked to the rest of the molecule)
    # Their valence is incorrect because they miss a bond (the one to the rest of the molecule)
    edges = []
    for atom_ in fragment_mol.GetAtoms():
        if atom_.GetTotalValence()-atom_.GetFormalCharge() < Chem.GetPeriodicTable().GetDefaultValence(atom_.GetSymbol()): 
            edges.append(atom_.GetIdx())
            atom_.SetAtomMapNum(len(edges))  # Map numbers needed for the chemical reaction 
    #print('Edges: ' + str(edges))
    #ADDED possibility of len(edges) == 1 too in order to detect repeat unit present in terminal atoms
    if len(edges) != 2:
        if is_repeat_terminal(mol, fragment)[0]:
            #This means repeat unit is present in terminal atoms, change_repeat_unit is used to change fragment to another location
            try:
                (fragment_mol, fragment) = change_repeat_unit(mol, fragment)
                Chem.SanitizeMol(fragment_mol, Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_KEKULIZE)
            except: 
                #If repeat_unit cant be changed, raise error
                raise ValueError("fragment doesn't represent a segment of a linear structure, and therefore can't be simply repeated.")   
        else:
            #print('hmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmm')
            #display(Draw.MolToImage(mol, highlightAtoms = fragment))
            raise ValueError("fragment doesn't represent a segment of a linear structure, and therefore can't be simply repeated.")
                         
    # New SMILES containing the map numbers and starting at one edge
    fragment_SMILES = Chem.MolToSmiles(fragment_mol, rootedAtAtom=edges[0], isomericSmiles=True)
    # Identify ring indexes in fragment_SMILES
    ring_indexes = re.findall('(?<![:H])[0-9]', fragment_SMILES)
    if ring_indexes:
        number_of_rings = int(max(ring_indexes))
    else:
        number_of_rings = 0
    # Repeat the fragment.
    # We insert the fragment SMILES starting with the first edge as a branch connected to the second edge, and loop.
    repeated_SMILES = fragment_SMILES
    for k in range(int(repeats)):
        # Correct added rings indexes
        added_fragment_SMILES = fragment_SMILES
        for ring_index in range(1, number_of_rings + 1):
            new_ring_index = ring_index + number_of_rings*(k+1)
            if new_ring_index > 9:
                new_ring_index = '%' + str(new_ring_index)  # SMILES specification for 2-digit ring numbers
            else:
                new_ring_index = str(new_ring_index)
            added_fragment_SMILES = re.sub('(?<![:H])'+str(ring_index), new_ring_index, added_fragment_SMILES)
        # Add the fragment to the SMILES
        
        #Make repeat a raw string to avoid errors with re.sub
        repeat = ']('+re.sub('\:1','',added_fragment_SMILES)+')'
        repeated_SMILES = re.sub(':2\]', repeat.encode('unicode_escape').decode(), repeated_SMILES) 
    
    # We only want the reaction to modify the input fragment. We therefore protect each other atom.
    for atom_ in mol.GetAtoms():
        if atom_.GetIdx() not in fragment:
            atom_.SetProp('_protected','1')
        else:
            atom_.ClearProp('_protected')
    # Generate and run the reaction from its SMARTS representation
    reaction_SMARTS = fragment_SMILES + '>>' + repeated_SMILES
    reaction_ = AllChem.ReactionFromSmarts(reaction_SMARTS)
    product_mol = reaction_.RunReactants([mol])[0][0]

    # The product isn't sanitized yet
    try:
        Chem.SanitizeMol(product_mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL^Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    except:
        pass
    AllChem.Compute2DCoords(product_mol)
    return product_mol
    
def is_repeat(reactant, product, repeat_unit=[]):
    """Check if the provided product can be obtained by an addition of copies of the repeat unit on the provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
    repeat_unit : list of ints
        Indexes of the atoms of the repeat unit in reactant 
        (defaults to [], which means the reactant.repeat_unit will be used)
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with more copies of the repeat unit, False else
    number_of_repeats : int
        Number of copies of the repeat units to add to reactant to obtain product, or -1 if does_match is False
    product_unit : list of ints
        Indexes of the atoms of the repeat unit in product, or [] if does_match is False
    
    Raises
    ------
    ValueError
        If repeat_unit isn't specified and reactant doesn't have a repeat_unit attribute different from [].
    """
    #print('IS REPEAT')
    #print(reactant.ident)
    #print(product.ident)
    
    #print(repeat_unit)
    

    if not repeat_unit:
        if reactant.repeat_unit:
            #print(reactant.repeat_unit)
            #print('aaaaa')
            repeat_unit = reactant.repeat_unit
        else:
            raise ValueError("Void repeat_unit provided")
    # Check if sizes are compatible
    atoms_of_difference = product.structure.GetNumAtoms() - reactant.structure.GetNumAtoms()
    if atoms_of_difference>0 and atoms_of_difference%len(repeat_unit)==0:
        units_of_difference = atoms_of_difference / len(repeat_unit)
        # Create the repeated compound of product's size
        try:
            repeated_compound = repeat_fragment(reactant.structure, repeat_unit, units_of_difference)
        except ValueError:
            return (False,-1,())
            
        # Check they match, and find the repeat unit in product
        if product.structure.HasSubstructMatch(repeated_compound, useChirality=True):
            # Look for the bonds in reactant that link the unit to the rest of the molecule:
            for index in repeat_unit:
                for neighbor in reactant.structure.GetAtomWithIdx(index).GetNeighbors():
                    if neighbor.GetIdx() not in repeat_unit:
                        bond_index = reactant.structure.GetBondBetweenAtoms(index, neighbor.GetIdx()).GetIdx() 
                        # Cut it, find the match on product and get the corresponding indexes of the repeat unit
                        cut_mol = Chem.FragmentOnBonds(reactant.structure, [bond_index], addDummies=False)
                        # Transform the molecule to a query
                        cut_mol = Chem.MolFromSmarts(Chem.MolFragmentToSmiles(cut_mol, list(range(cut_mol.GetNumAtoms())),
                                                                                isomericSmiles=True))
                        reactant_match = reactant.structure.GetSubstructMatch(cut_mol, useChirality=True)
                        product_match = product.structure.GetSubstructMatch(cut_mol) #<<<<<<<<<
                        product_unit = []
                        for reactant_index in repeat_unit:
                            try:
                                cut_mol_index = reactant_match.index(reactant_index)
                            except:
                                print()
                                print(reactant_match)
                                print(reactant_index)
                                print(product_match)
                                print(repeat_unit)
                                #display(Draw.MolToImage(reactant.structure))
                                #display(Draw.MolToImage(cut_mol))
                                print(reactant.get_SMILES())
                                print(Chem.MolToSmiles(cut_mol,isomericSmiles=True,allHsExplicit=True))
                                print('Molecule valences are incorrect. Molecule cannot be created')
                            #print(product_match)
                            try:
                                product_unit.append(product_match[cut_mol_index])
                            except:
                                #display(Draw.MolToImage(cut_mol))
                                print(Chem.MolToSmiles(cut_mol))
                                print(reactant_match)
                                print(reactant_index)
                                print(product_match)
                                print(repeat_unit)
                                print(cut_mol_index)
                                #display(Draw.MolToImage(reactant.structure))
                                #display(Draw.MolToImage(product.structure))
                                return(False, -1, [])
                        return (True, units_of_difference, product_unit)
    return (False,-1,[])

#IDENTIFYING ADDITION OF UNKNOWN PATTERN
def is_unknown_repeat(reactant, product, all_patterns=False):
    """Check if the provided product can be obtained by an addition of copies of a pattern in reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
    all_patterns : list of bool
        Should the function return every possible pattern leading to a match
        Defaults to False, meaning only the first found pattern is returned
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with more copies of a pattern, False else
    number_of_repeats : int
        Number of copies of the pattern to add to reactant to obtain product, or -1 if does_match is False
    reactant_units : list of lists of ints
        Indexes of the atoms of the identified pattern(s) in reactant, or [[]] if does_match is False
    product_units : list of lists ints
        Indexes of the atoms of the identified pattern(s) in product, or [[]] if does_match is False
    """
    #print('Me gustan las redes metabolicas')
    reactant = copy.deepcopy(reactant)  # Avoid modification of the original compound (when modifying the repeat unit)
    all_reactant_patterns = []
    all_product_patterns = []
    right_number_of_repeats = 0
    # Even if we want all patterns, we keep only smallest ones.
    # This is to avoid considering a pattern which is twice an already found pattern.
    smallest_pattern_size = float('Inf')
    # Check size compatibility.
    if reactant.structure.GetNumAtoms() < product.structure.GetNumAtoms(): 
        # We will break each bond and see if product is the same compound as reactant with more copies of a pattern inserted 
        # instead of the bond.
        for bond in reactant.structure.GetBonds():
            # Check that breaking this bond won't change any stereochemistry. 
            # If this bond is a double bond or a neighbor bond has a defined stereochemistry, we won't cut it.
            authorize_breaking = bond.GetBondType() == Chem.BondType.SINGLE
            for neighbor_bond in bond.GetBeginAtom().GetBonds():
                if neighbor_bond.GetIdx() != bond.GetIdx():
                    authorize_breaking &= (neighbor_bond.GetStereo()==Chem.BondStereo.STEREONONE)
            for neighbor_bond in bond.GetEndAtom().GetBonds():
                if neighbor_bond.GetIdx()!=bond.GetIdx():
                    authorize_breaking &= (neighbor_bond.GetStereo()==Chem.BondStereo.STEREONONE)
            if authorize_breaking:
                # The pattern can be either side of this bond. 
                # We start with one edge atom and his neighbors, and then extend it, until a maximum size.
                # We do the same dor the other side of the bond.
                patterns = [[bond.GetBeginAtomIdx()], [bond.GetEndAtomIdx()]]
                not_used_atoms = list(range(reactant.structure.GetNumAtoms()))  # Atoms that can still be used to extend the pattern
                not_used_atoms.remove(patterns[0][0])
                not_used_atoms.remove(patterns[1][0])
                for size in range(min(MAXIMAL_PATTERN_SIZE-1, smallest_pattern_size+1)): 
                    for k in range(len(patterns)):
                        # Extend the pattern by adding all neighbor atoms.
                        extended_pattern = copy.deepcopy(patterns[k])
                        for index in patterns[k]:
                            for neighbor in reactant.structure.GetAtomWithIdx(index).GetNeighbors():
                                if neighbor.GetIdx() in not_used_atoms:
                                    not_used_atoms.remove(neighbor.GetIdx())
                                    extended_pattern.append(neighbor.GetIdx())
                        patterns[k] = extended_pattern
                        # Check if product matches reactant with repeats of the pattern
                        reactant.repeat_unit = patterns[k]
                        (does_match, number_of_repeats, product_unit) = is_repeat(reactant, product)
                        if does_match and not all_patterns:
                            #reactant_org.repeat_unit = [patterns[k]]
                            #product.repeat_unit = [product_unit]
                            return (does_match, number_of_repeats, [patterns[k]], [product_unit]) 
                        elif does_match: 
                            all_reactant_patterns.append(patterns[k])
                            all_product_patterns.append(product_unit)
                            smallest_pattern_size = len(product_unit)
                            right_number_of_repeats = number_of_repeats
        if all_reactant_patterns:
            return (True, right_number_of_repeats, all_reactant_patterns, all_product_patterns) 
    
    return (False,-1,[[]],[[]])

#IDENTIFYING R-GROUP ADDITION
def is_R_group(reactant, product):
    """Check if the provided product can be obtained by addition of an R-group to the provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with addition of an R-group, False else
    is_proton : bool
        True if the R-group added is a proton, False else.
    
    Raises
    ------
    ValueError
        If reactant cannot be added an R-group, that is its SMILES does not contain the '*' character
    """
    
    reactant_SMILES = reactant.get_SMILES(with_Hs=False)
    if '*' not in reactant_SMILES:
        raise ValueError("reactant cannot be added an R-group: the '*' character is not present in its SMILES")
    if product.get_SMILES(with_Hs=False) == re.sub('[=-]*[0-9]*\*[=-]*', '', reactant_SMILES): #Changed requisite of [*] to *
        return(True, True)
    else:
        query_mol = sanitized_mol_from_SMARTS(reactant.get_SMILES())
        does_match = product.structure.GetSubstructMatches(query_mol, useChirality=True)
        R_group_size = product.structure.GetNumAtoms() - query_mol.GetNumAtoms()
        if does_match and R_group_size<=THRESHOLD:
            return (True, False)
        else:
            return (False, False)
    
def is_unknown_R_group(reactant, product):
    """Check if the provided product can be obtained by addition of an R-group to the provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with addition of an R-group, False else
    """
    if product.structure.HasSubstructMatch(reactant.query_structure, useChirality=True):
        if product.structure.GetNumAtoms() - reactant.structure.GetNumAtoms() < THRESHOLD:
            if reactant.structure.GetNumAtoms() > MINIMAL_MATCH:
                return True
    return False

#IDENTIFYING TERMINAL ELONGATION
def is_elongation(reactant, product):
    """Check if the provided product can be obtained by terminal elongation of the provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with a terminal elongation, False else
    number_of_carbon_pairs : int
        Number of carbon pairs to add to reactant to obtain product, or -1 if does_match is False
    repeat_unit : list of ints
        Indexes of the atoms in product that correspond to reactant's repeat_unit, if any. 
        The value will be [] if does_match is False
    """
    if reactant.get_terminal_atoms() and product.get_terminal_atoms(): #Check if both mols have C as a terminal atom
        atoms_of_difference = product.structure.GetNumAtoms() - reactant.structure.GetNumAtoms()
        if atoms_of_difference > 0 and (atoms_of_difference%2 == 0):  # Else we definitely don't have an elongation
            for teminal_atom in reactant.get_terminal_atoms():
                # Create a query molecule without the terminal carbon and compare it to the product.
                # The SMARTS is reactant's SMILES with the five first characters ('[CH3]') removed.
                query_SMARTS = atoms_of_difference*'C' + reactant.get_SMILES(root=teminal_atom)[5:] 
                query_mol = sanitized_mol_from_SMARTS(query_SMARTS)
                product_match = product.structure.GetSubstructMatch(query_mol, useChirality=True)
                if product_match:
                    if reactant.repeat_unit:
                        # We can define the repeat unit of product as the same as reactant's one
                        reactant_match = query_mol.GetSubstructMatch(reactant.structure, useChirality=True)
                        repeat_unit = []
                        for reactant_index in reactant.repeat_unit:
                            query_index = reactant_match[reactant_index]
                            product_index = product_match[query_index]
                            repeat_unit.append(product_index)
                        return(True, atoms_of_difference / 2, repeat_unit)
                    else:
                        return(True, atoms_of_difference / 2, [])

    return(False, -1, [])

#ADDING COPIES OF A PATTERN
def add_unit(reactant, product_id, repeat_unit=[]):
    """Return the product of the addition of one copy of a pattern to a reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product_id : str
    repeat_unit : tuple of ints
        Indexes of the atoms of reactant's pattern to repeat. If not provided, the reactant.repeat_unit will be used instead
    
    Returns
    -------
    product : fakeCompound object
        product of the addition of one copy of the pattern
        
    Raises
    ------
    ValueError
        If repeatUnit is [] and reactant does not have a defined repeat_unit attribute
    """
    #print('ADD_UNIT')
    #print(reactant.ident)
    #print(product_id)
    #print(repeat_unit)

    if not repeat_unit:
        if reactant.repeat_unit:
            repeat_unit = reactant.repeat_unit
        else:
            raise ValueError('No pattern to repeat')
    product_mol = repeat_fragment(reactant.structure, repeat_unit)  
    # Create the FakeCompound object
    product = FakeCompound(product_id, product_mol)
    product.repeat_unit = is_repeat(reactant, product, repeat_unit)[2]   
    #product.repeat_unit = repeat_unit 
    return product

#IDENTIFYING ADDITION OF COPIES OF THE REPEAT UNIT AND OF AN R-GROUP
def is_repeat_and_R_group(reactant, product):
    """Check if the provided product can be obtained by addition of repeat units and of an R-group to the provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with an addition of copies of its repeat unit and of an R-group, False else
    is_proton : bool
        True if the R-group is a proton, False else
    number_of_repeats : int
        Number of copies of the repeat unit to add to reactant to obtain product, or -1 if does_match is False
        
    Raises
    ------
    ValueError
        If reactant does not have a non void repeat_unit attribute
    """
    
    number_of_repeats = 0
    (matches_R_group, matches_proton) = is_R_group(reactant, product)
    if matches_proton:
        return(True, True, number_of_repeats)
    else:
        if not matches_R_group:
            return (False, False, -1)
        # Product matches reactant.
        # Find the number of copies of th repeat unit in product by adding copies until it does not match anymore.
        while matches_R_group:
            reactant = add_unit(reactant, '')
            number_of_repeats += 1
            (matches_R_group, matches_proton) = is_R_group(reactant, product)
            if matches_proton:
                return(True, True, number_of_repeats)
        # As the last addition leads to a non-match, the number_of_repeats to return is one less
        return (True, False, number_of_repeats-1)

#REMOVING CARBON PAIRS
def remove_carbon_pair(reactant, product_id):
    """Return the product of the degradation of one terminal carbon pair to a reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product_id : str
    
    Returns
    -------
    product : fakeCompound object
        product of the degradation of one terminal carbon pair
    """
    #Check if repeat_unit is terminal, if so, change it 
    #if reactant.repeat_unit:
    #    if is_repeat_terminal(reactant.structure, reactant.repeat_unit)[0]:
    #        reactant.repeat_unit = change_repeat_unit(reactant.structure, reactant.repeat_unit)[1]
    #        #display(Draw.MolToImage(reactant.structure, highlightAtoms = reactant.repeat_unit))
    
    # Removing the 'CC' at reactant's SMILES beginning gives us the product SMILES
    print('Reactant: ' + reactant.ident)
    product_SMILES = reactant.get_SMILES(root=reactant.get_terminal_atoms()[0], with_Hs=False)[2:]
    product_mol = Chem.MolFromSmiles(product_SMILES)
    product_repeat_unit = []
    try: match = reactant.structure.GetSubstructMatch(product_mol)
    except: 
        print(product_SMILES)
        #display(Draw.MolToImage(reactant.structure))
        raise
    #print(match)
    for reactant_index in reactant.repeat_unit:
            #print(reactant_index)
            try:
                #product_repeat_unit.append(reactant_index)
                product_repeat_unit.append(match.index(reactant_index))
            except:
                for react_indx in reactant.repeat_unit:
                    product_repeat_unit.append(react_indx)
                break
                #print('reac SMILES: ' + reactant.get_SMILES())
                #print('prod SMILES: ' + product_SMILES)
                #print('reac repeat: ' + str(reactant.repeat_unit))
                #print(match)
                #display(Draw.MolToImage(reactant.structure, highlightAtoms = reactant.repeat_unit))
                #display(Draw.MolToImage(product_mol))
                #raise


    product=FakeCompound(product_id, product_mol, repeat_unit=product_repeat_unit)
    return product

#CUSTOM MCS
def get_atom_from_mol(map_from_index, mol, current_mapping, neighbor_atoms, not_used_atoms, not_used_non_carbons):
    """Get an atom from the given molecule.
    
    During the custom MCS search, return the atom with given index from the reference molecule. This addition updates some 
    information about the current mapping.
    
    Parameters
    ----------
    map_from_index : int
        Index of the atom to get
    mol : rdkit mol object
        Molecule containing the atom to get
    current_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents
    neighbor_atoms : list of lists of ints
        Two lists of indexes, representing the atoms of mol and query respectively that are neighbors to the mapped atoms in
        current_mapping.
    not_used_atoms : list of ints
        Indexes of the atoms of mol that have not yet been mapped or eliminated because unmappable.
    not_used_non_carbons : list
        Indexes of the non carbon atoms of mol that have not yet been mapped or eliminated because unmappable.
        
    Returns
    -------
    map_from_atom : rdkit Atom object
        Atom corresponding to map_from_index
    new_neighbor_atoms : list of lists of ints
        Updated version of neighbor_atoms
    map_from_neighbors_in_current_mapping : list of ints
        Indexes of the neighbors of map_from_atom that are already mapped
        
    Notes
    -----
    not_used_atoms and not_used_non_carbons are not returned but are modified (list objects are mutable) to take the update
    into account.
    """
    
    map_from_atom = mol.GetAtomWithIdx(map_from_index)
    not_used_atoms.remove(map_from_index)
    if map_from_atom.GetSymbol() != 'C':
        not_used_non_carbons.remove(map_from_index)
    # Update neighbor atoms list (for "children" function calls).
    new_neighbor_atoms = copy.deepcopy(neighbor_atoms)
    map_from_neighbors_in_current_mapping = []
    for neighbor_atom in map_from_atom.GetNeighbors():
        neighbor_index = neighbor_atom.GetIdx()
        if neighbor_index in current_mapping:
            map_from_neighbors_in_current_mapping.append(neighbor_index)
        elif (neighbor_index in not_used_atoms) and (neighbor_index not in new_neighbor_atoms[0]):
            # Non carbon are added to the beginning, to be treated first.
            # This will save computation time because as soon as too much of them are removed because unmappable,
            # we will be able to eliminate the current candidate without exploring the mapping extension further.
            if neighbor_index in not_used_non_carbons: 
                new_neighbor_atoms[0].insert(0, neighbor_index)
            else:
                new_neighbor_atoms[0].append(neighbor_index)
    return (map_from_atom, new_neighbor_atoms, map_from_neighbors_in_current_mapping)

def respects_chirality(chiral_center_in_mol, chiral_center_in_query, mapping, map_from_index=-1, map_to_index=-1):
    """Check the respect of chirality between two mapped atoms.
    
    Given a mapping of atoms of a reference molecule to atoms of a query molecule, check the mapping preserves
    the chirality of a given atom.
    
    Parameters
    ----------
        chiral_center_in_mol : rdkit Atom object
            Atom of the reference molecule, considered as the potential chiral center to check.
        chiral_center_in_query : rdkit Atom object
            Atom of the query molecule. It has to be the atom mapped to chiral_center_in_mol.
        mapping : dict
            Mapping of indexes of atoms of the reference molecule to indexes of atoms of the query molecule.
        map_from_index : int
            Optional atom index not yet added to the mapping, but that should be considered as if it was.
            Defaults to -1, which means there is no such atom.
        map_to_index : int
            Optional atom index not part of the mapping, but that should be considered as if it was, mapped to map_from_index.
            Defaults to -1, which means there is no such atom.
            
    Returns
    -------
        compatible : bool
            True if no chirality violation has been encountered. False else.
    """
    
    # If at least 3 of chiral_center_in_mol's neighbors are already mapped, this could define a chirality,
    # which must be preserved between the two molecules. 
    # Each still unmapped neighbor is just a degree of freedom, not defining the chirality yet.
    compatible = True
    if chiral_center_in_mol.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
        chiral_group_in_mapping = [] 
        already_mapped = 0
        for atom_ in chiral_center_in_mol.GetNeighbors():
            atom_index = atom_.GetIdx()
            if atom_index in mapping:
                chiral_group_in_mapping.append(mapping[atom_index])
                already_mapped += 1
            elif atom_index == map_from_index:
                chiral_group_in_mapping.append(map_to_index)
                already_mapped += 1
            else:
                chiral_group_in_mapping.append(-1)  # Represents a degree of freedom (or a proton)
        if already_mapped > 2:
            # As soon as the third atom is mapped, a chirality is defined
            if chiral_center_in_query.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                compatible=False
            else:                
                chiral_group_in_query = []
                for atom_ in chiral_center_in_query.GetNeighbors():
                    atom_index = atom_.GetIdx()
                    if (atom_index in list(mapping.values())) or (atom_index == map_to_index):
                        chiral_group_in_query.append(atom_index)
                    else : 
                        chiral_group_in_query.append(-1)
                # If only 3 atoms are in the chiral group, the fourth one is a proton.
                # Add a virtual atom index (-1) to represent it.
                if len(chiral_group_in_mapping) == 3:
                    chiral_group_in_mapping.insert(0,-1)
                if len(chiral_group_in_query) == 3:
                    chiral_group_in_query.insert(0,-1)
                # To check if chirality is preserved, we can compare the lists of indexes of atoms 
                # in the chiral group. If we can obtain one list by an even number of permutations on
                # the other one, the chiral tag should be conserved. Otherwise, it has to be reversed.
                # Here the permutations are done then the chiral tags are compared.
                need_chiral_tag_inversion = False
                for k in range(len(chiral_group_in_mapping)):
                    if chiral_group_in_mapping[k] != chiral_group_in_query[k]:
                        need_chiral_tag_inversion = not need_chiral_tag_inversion
                        permutation_k = chiral_group_in_query.index(chiral_group_in_mapping[k])
                        chiral_group_in_query[permutation_k] = chiral_group_in_query[k]
                        chiral_group_in_query[k] = chiral_group_in_mapping[k]
                if need_chiral_tag_inversion != (chiral_center_in_mol.GetChiralTag()
                                                 !=chiral_center_in_query.GetChiralTag()):
                    compatible = False
    return compatible
                                      
def is_compatible(map_from_atom, map_to_atom, mol, query, current_mapping, map_from_neighbors_in_current_mapping=[],
                  use_chirality=True, use_bond_type=True):
    """
    Check the compatibility of two atoms regarding their addition to a given mapping (substructure).
    
    During custom MCS search, given the two molecules compared, one atom of each, and a current mapping, this method returns
    if the correspondance of one atom to the other can be added to the mapping. The criterias are: the atoms are the same 
    chemical element, there is a one-to-one correspondance in their already mapped neighbors, the bonds added by the addition
    of the atoms are of the same bond type and have the same stereochemistry, and the addition of the atoms does not violate
    the correspondance of the chiralities of already mapped chiral centers. Chirality and bond type constraints can by removed
    using use_chirality and use_bond_type parameters.
    
    Parameters
    ----------
    map_from_atom : rdkit Atom object
        Atom of the reference molecule to be mapped
    map_to_atom : rdkit Atom object
        Atom of the query molecule to be mapped
    mol : rdkit Mol object
        The reference molecule
    query : rdkit Mol object
        The query molecule
    current_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the common substructure currently tested and expanded.
    map_from_neighbors_in_current_mapping : list of ints
        Indexes of the neighbors of map_from_atom that are already mapped. Defaults to [], which means the list is not provided
        and has to be computed from map_from_atom and current_mapping.
    use_chirality : bool
        Should the chirality of chiral centers be used as compatibility constraint? Defaults to True.
    use_bond_type : bool
        Should bond type be used as compatibility constraint? Defaults to True.
        
    Returns
    -------
    compatible : bool
    """
    
    map_from_index = map_from_atom.GetIdx()
    map_to_index = map_to_atom.GetIdx()
    # Compute map_from_neighbors_in_current_mapping if it was not provided.
    if not map_from_neighbors_in_current_mapping:
        for neighbor_atom in map_from_atom.GetNeighbors():
            neighbor_index = neighbor_atom.GetIdx()
            if neighbor_index in current_mapping:
                map_from_neighbors_in_current_mapping.append(neighbor_index)
    # Check compatiblity.
    compatible = (map_from_atom.GetSymbol()==map_to_atom.GetSymbol()) or (map_from_atom.GetSymbol()[0] in 'R*')
    if compatible:
        map_to_neighbors = []
        map_to_neighbors_in_current_mapping = []
        for neighbor_atom in map_to_atom.GetNeighbors():
            neighbor_index = neighbor_atom.GetIdx()
            map_to_neighbors.append(neighbor_index)
            if neighbor_index in list(current_mapping.values()):
                map_to_neighbors_in_current_mapping.append(neighbor_index)
        # Compare the lists of already mapped neighbors.
        # If there is no one-to-one correspondance, the atoms are not compatible
        if len(map_from_neighbors_in_current_mapping) != len(map_to_neighbors_in_current_mapping):
            compatible = False
        else:
            k = 0
            while (k < len(map_from_neighbors_in_current_mapping)) and compatible:
                map_from_neighbor_index = map_from_neighbors_in_current_mapping[k]
                map_from_neighbor_atom = mol.GetAtomWithIdx(map_from_neighbor_index)
                map_to_neighbor_index = current_mapping[map_from_neighbor_index]
                map_to_neighbor_atom = query.GetAtomWithIdx(map_to_neighbor_index)
                if (map_to_neighbor_index not in map_to_neighbors):
                    compatible=False
                else:
                    # The neighbor of map_to and map_from match, check the bond compatibility.
                    bond_in_mol = mol.GetBondBetweenAtoms(map_from_neighbor_index, map_from_index)
                    bond_in_query = query.GetBondBetweenAtoms(map_to_neighbor_index, map_to_index)
                    if use_bond_type:
                        if bond_in_mol.GetBondType() != bond_in_query.GetBondType():
                            compatible = False
                    if compatible and use_chirality:
                        # Check stereochemistry.
                        if ((bond_in_mol.GetStereo()!=Chem.BondStereo.STEREONONE) 
                            and (bond_in_mol.GetStereo()!=bond_in_query.GetStereo())):
                            compatible = False
                        # Check that the addition of map_from_atom doesn't create a chirality mismatch.
                        # The potential chiral center considered is map_from_neighbor_atom.
                        if ((map_from_neighbor_atom.GetTotalDegree() == 4)
                            and (map_to_neighbor_atom.GetTotalDegree() == 4)):
                            # No need to check chirality if one of the atoms has less than 4 neighbors (meaning it's not a
                            # chiral center)
                            compatible &= respects_chirality(map_from_neighbor_atom, map_to_neighbor_atom, current_mapping,
                                                             map_from_index, map_to_index)
                        '''elif use_chirality:
                            print 'atom '+ str(map_from_neighbor_atom.GetIdx())+' : '+str(map_from_neighbor_atom.GetTotalDegree())
                            print 'atom '+ str(map_to_neighbor_atom.GetIdx())+' : '+str(map_to_neighbor_atom.GetTotalDegree())'''
                k += 1
    return compatible

def has_already_been_explored(current_mapping, maximal_extensions, neighbors_list=[]):
    """Return True if the current mapping is a subset of an already explored mapping.
    
    This avoids recomputing explored paths and saves a lot of computational time.
    
    Parameters
    ----------
    current_mapping : dict
        Mapping of a subset of a molecule's atom indexes (values) on a subset of another molecule's atom indexes (keys).
        It represents a common substructure between them.
    maximal_extensions: list of dicts
        List of mappings already explored.
    neighbors_list : list of ints
        List of indexes of the first molecule's atoms that are not in the mapping but are neighbors to it. current_mapping will
        not be considered already explored if one of the neighbors is not in the maximal extension tested.
        Defaults to [], meaning we do not consider the neighbors when deciding if current_mapping is a subset of a maximal
        extension.
        
    Returns
    -------
        True if current_mapping is a subset of a mapping in maximal_extensions.
    """
    
    already_explored = False
    k = 0
    while not already_explored and (k < len(maximal_extensions)):
        subset_of_current_extension = (current_mapping.items() <= maximal_extensions[k].items())
        for neighbor in neighbors_list:
            if neighbor not in maximal_extensions[k]:
                subset_of_current_extension = False
        already_explored = subset_of_current_extension
        k += 1
    return  already_explored
   
def add_atom_to_mapping(map_from_atom, map_to_atom, current_mapping, current_non_carbons, maximal_extensions, neighbor_atoms):
    """
    Add given atom pair to the current_mapping.
    
    During the custom MCS search, add the correspondance between two given atoms to the mapping (substructure).
    
    Parameters
    ----------
    map_from_atom : rdkit Atom object
        Atom of the reference molecule to be mapped
    map_to_atom : rdkit Atom object
        Atom of the query molecule to be mapped
    current_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the common substructure currently tested and expanded.
    current_non_carbons : int
        Number of non carbon atoms mapped in current_mapping.
    maximal_extensions : list of dicts
        List of mappings of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        They represent the maximal extensions of mappings already encountered during the depth-first search.
    neighbor_atoms : list of lists of ints
        Two lists of indexes, representing the atoms of mol and query respectively that are neighbors to the mapped atoms in
        current_mapping.
        
    Returns
    -------
    added : bool
        False if the atoms are not added to the mapping, True else. The reason why the atom pair would not be added is if
        the extension created by the addition of the aforementionned to the mapping has already been explored
        (i.e. if it is included in one of the maximal_extensions).
    new_current_mapping : dict
        Updated value of current_mapping after addition of the atom pair
    new_current_non_carbons : int
        Updated value of current_non_carbons after addition of the atom pair
    new_neighbor_atoms : list of lists of ints
        Updated value of neighbor_atoms after addition of the atom pair
    """
    
    map_from_index = map_from_atom.GetIdx()
    map_to_index = map_to_atom.GetIdx()
    # Update current mapping (for "children" function calls).
    new_current_mapping = copy.deepcopy(current_mapping)
    new_current_mapping[map_from_index] = map_to_index
    # Check we're not trying to explore a subset of an already explored mapping.
    if not has_already_been_explored(new_current_mapping, maximal_extensions, neighbor_atoms[0]):
        # Update neighbor atoms list (the second part: query atom indexes)
        new_neighbor_atoms = copy.deepcopy(neighbor_atoms)
        new_neighbor_atoms[1].remove(map_to_index)
        for map_to_neighbor_atom in map_to_atom.GetNeighbors():
            map_to_neighbor_index = map_to_neighbor_atom.GetIdx()
            if ((map_to_neighbor_index not in list(new_current_mapping.values())) 
                and (map_to_neighbor_index not in (new_neighbor_atoms[1]))):
                if map_to_neighbor_atom.GetSymbol() == 'C':
                    new_neighbor_atoms[1].append(map_to_neighbor_index)
                else:
                    new_neighbor_atoms[1].insert(0,map_to_neighbor_index)
        # Call the children function (exploration of the new current mapping extensions)
        new_current_non_carbons = current_non_carbons + (map_to_atom.GetSymbol()!='C')
        return (True, new_current_mapping, new_current_non_carbons, new_neighbor_atoms)
    return (False, {}, 0, [])

def add_ring_to_mapping(mol, query, current_mapping, not_used_atoms, not_used_non_carbons, neighbor_atoms, current_non_carbons,
                        maximal_extensions, ring_in_mol, ring_in_query, use_chirality=True, use_bond_type=True):
    """
    Add given pair of atom rings to the current_mapping.
    
    During the custom MCS search, add the correspondance between two given atom rings to the mapping (substructure).
    Call is_compatible and add_atom_to_mapping successively on each atom of the ring.
    
    Parameters
    ----------
    mol : rdkit Mol object
        Reference molecule
    query : rdkit Mol object
        Query molecule
    current_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the common substructure currently tested and expanded.
    not_used_atoms : list of ints
        Indexes of the atoms of mol that have not yet been mapped or eliminated because unmappable.
    not_used_non_carbons : list
        Indexes of the non carbon atoms of mol that have not yet been mapped or eliminated because unmappable.
    neighbor_atoms : list of lists of ints
        Two lists of indexes, representing the atoms of mol and query respectively that are neighbors to the mapped atoms in
        current_mapping.
    current_non_carbons : int
        Number of non carbon atoms mapped in current_mapping.
    maximal_extensions : list of dicts
        List of mappings of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        They represent the maximal extensions of mappings already encountered during the depth-first search.
    ring_in_mol : list of ints
        Indexes of the atoms of the ring in the reference molecule (the first atom of the ring is not included, the others are
        given in the order they are met when going through the ring).
    ring_in_query : list of ints
        Indexes of the atoms of the ring in the query molecule (the first atom of the ring is not included, the others are
        given in the order they are met when going through the ring).
    use_chirality : bool
        Should the search consider only substructures conserving the chirality between the two molecules? Defaults to True.
    use_bond_type : bool
        Should the search consider only substructures conserving the bond types between the two molecules? Defaults to True.
        
    Returns
    -------
    can_add_the_ring : bool
        False if the rings are not added to the mapping, True else. The rings won't be added if any compatibility check or
        atom addition returned False.
    new_current_mapping : dict
        Updated value of current_mapping after addition of the ring pair
    new_not_used_atoms : list
        Updated value of not_used_atoms after addition of the ring pair
    new_not_used_non_carbons : list
        Updated value of not_used_non_carbons after addition of the ring pair
    new_neighbor_atoms : list of lists of ints
        Updated value of neighbor_atoms after addition of the ring pair
    new_current_non_carbons : int
        Updated value of new_current_non_carbons after addition of the ring pair
    """
    
    k = 0
    new_current_mapping = copy.deepcopy(current_mapping)
    new_not_used_atoms = copy.deepcopy(not_used_atoms)
    new_not_used_non_carbons = copy.deepcopy(not_used_non_carbons)
    new_neighbor_atoms = copy.deepcopy(neighbor_atoms)
    new_current_non_carbons = current_non_carbons
    can_add_the_ring = len(ring_in_mol) == len(ring_in_query)
    while can_add_the_ring and (k<len(ring_in_mol)):
        map_from_index = ring_in_mol[k]
        map_to_index = ring_in_query[k]
        k += 1
        if (map_from_index in new_current_mapping):
            can_add_the_ring &= new_current_mapping[map_from_index] == map_to_index
        elif (map_from_index not in new_neighbor_atoms[0]) or (map_to_index not in new_neighbor_atoms[1]):
            can_add_the_ring = False
        else:
            new_neighbor_atoms[0].remove(map_from_index)
            (map_from_atom, new_neighbor_atoms, map_from_neighbors_in_current_mapping) = get_atom_from_mol(map_from_index, mol,
                                                                                                       new_current_mapping,
                                                                                                       new_neighbor_atoms,
                                                                                                       new_not_used_atoms,
                                                                                                       new_not_used_non_carbons)
            map_to_atom = query.GetAtomWithIdx(map_to_index)
            if is_compatible(map_from_atom, map_to_atom, mol, query, new_current_mapping, map_from_neighbors_in_current_mapping,
                             use_chirality=use_chirality, use_bond_type=use_bond_type):
                (can_add_the_ring, new_current_mapping, new_current_non_carbons, new_neighbor_atoms) = (
                                add_atom_to_mapping(map_from_atom, map_to_atom, new_current_mapping, new_current_non_carbons,
                                                    maximal_extensions, new_neighbor_atoms))
            else:
                can_add_the_ring = False
    return(can_add_the_ring, new_current_mapping, new_not_used_atoms, new_not_used_non_carbons, new_neighbor_atoms,
           new_current_non_carbons)
    
def custom_MCS(mol, query, current_mapping, current_non_carbons, neighbor_atoms, not_used_atoms, not_used_non_carbons,
               best_mapping, best_non_carbons, maximal_extensions=[], use_chirality=True, use_bond_type=True):
    """Recursive function used to find the 'custom' maximum common substructure (MCS) between two molecules.
    
    The MCS is the biggest overlap between the two molecules. Here, we look for the overlap with the maximum number of 
    non carbon atoms. The total size of the overlap will only be a tiebreaker.
    The overlap must take into account chirality, double bond stereochemistry and aromaticity of bonds.
    
    Parameters
    ----------
    mol : rdkit Mol object
        Reference molecule for the MCS search
    query : rdkit Mol object
        Query molecule for the MCS search
    current_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the common substructure currently tested and expanded.
    current_non_carbons : int
        Number of non carbon atoms mapped in current_mapping.
    neighbor_atoms : list of lists of ints
        Two lists of indexes, representing the atoms of mol and query respectively that are neighbors to the mapped atoms in
        current_mapping.
    not_used_atoms : list of ints
        Indexes of the atoms of mol that have not yet been mapped or eliminated because unmappable.
    not_used_non_carbons : list
        Indexes of the non carbon atoms of mol that have not yet been mapped or eliminated because unmappable.
    best_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the best already found common substructure. It is our current candidate for the MCS.
    best_non_carbons : int
        Number of non carbon atoms mapped in best_mapping
    maximal_extensions : list of dicts
        List of mappings of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        They represent the maximal extensions of mappings already encountered during the depth-first search.
        It avoids testing again a subset of those extensions, as they will never lead to a new MCS candidate.
    use_chirality : bool
        Should the search consider only substructures conserving the chirality between the two molecules? Defaults to True.
    use_bond_type : bool
        Should the search consider only substructures conserving the bond types between the two molecules? Defaults to True.
        
    Returns
    -------
    best_found_mapping : dict
        The best MCS candidate encountered during this function call. Either best_mapping or a discovered better mapping.
    best_found_non_carb : int
        Number of non carbon atoms mapped in best_found_mapping.
    maximal_found_extension : dict
        The maximal extension of the current mapping encountered during the depth-first search.
        It allows the retropropagation of the information to the function call that called the current one.
    """
    
    '''print '------> call'
    print maximal_extensions
    display(Draw.MolsToGridImage([mol, query], subImgSize=(500,200), molsPerRow=2,
                            highlightAtomLists=[current_mapping.keys(), current_mapping.values()], highlightColor=(0,1,0),
                            legends=[str(neighbor_atoms[0]),str(neighbor_atoms[1])]))
    print current_mapping'''
    current_mapping_is_maximal = True
    # Eliminate the current mapping if it obviously can't become better than the best candidate.
    eliminate = len(not_used_non_carbons)+current_non_carbons < best_non_carbons
    eliminate |= ((len(not_used_non_carbons)+current_non_carbons == best_non_carbons)
                  and (len(not_used_atoms)+len(current_mapping) < len(best_mapping)))
    if eliminate:
        return (best_mapping, best_non_carbons, maximal_extensions)
    # Explore all the possible extensions of current mapping.
    while neighbor_atoms[0]:
        # Get an atom neighbor to the current substructure.
        # First try to get an atom unexplored in the last maximal extension.
        unexplored_found = False
        k = 0
        while (k < len(neighbor_atoms[0])) and (not unexplored_found):
            if maximal_extensions:
                if neighbor_atoms[0][k] not in maximal_extensions[-1]:
                    unexplored_found = True
            k += 1
        if unexplored_found:
            map_from_index = neighbor_atoms[0].pop(k-1)
        else:
            map_from_index = neighbor_atoms[0].pop(0)
        (map_from_atom, new_neighbor_atoms, map_from_neighbors_in_current_mapping) = get_atom_from_mol(map_from_index, mol,
                                                                                                       current_mapping,
                                                                                                       neighbor_atoms,
                                                                                                       not_used_atoms,
                                                                                                       not_used_non_carbons)
        # Get a possible match in query for mol's atom map_from.
        for map_to_index in neighbor_atoms[1]:
            map_to_atom = query.GetAtomWithIdx(map_to_index)                              
            if is_compatible(map_from_atom, map_to_atom, mol, query, current_mapping, map_from_neighbors_in_current_mapping,
                             use_chirality=use_chirality, use_bond_type=use_bond_type):
                if (not map_from_atom.IsInRing()) and (not map_to_atom.IsInRing()):
                    current_mapping_is_maximal = False
                    (added, new_current_mapping, new_current_non_carbons, new_new_neighbor_atoms) = (
                                                add_atom_to_mapping(map_from_atom, map_to_atom, current_mapping, 
                                                                    current_non_carbons, maximal_extensions,
                                                                    new_neighbor_atoms))
                    if added:
                        (best_mapping, best_non_carbons, maximal_extensions) = custom_MCS(mol, query, new_current_mapping,
                                                                                         new_current_non_carbons,
                                                                                         new_new_neighbor_atoms,
                                                                                         copy.deepcopy(not_used_atoms),
                                                                                         copy.deepcopy(not_used_non_carbons),
                                                                                         best_mapping, best_non_carbons,
                                                                                         maximal_extensions,
                                                                                         use_chirality=use_chirality,
                                                                                         use_bond_type=use_bond_type)
                        '''print '<------ back'
                        display(Draw.MolsToGridImage([mol, query], subImgSize=(500,200), molsPerRow=2,
                                                highlightAtomLists=[current_mapping.keys(), current_mapping.values()],
                                                highlightColor=(0,1,0), legends=[str(neighbor_atoms[0]),
                                                str(neighbor_atoms[1])]))
                        print current_mapping'''
                elif map_from_atom.IsInRing() and map_to_atom.IsInRing():
                    # Get the indexes of atoms in the rings.
                    ring_in_mol = []
                    for ring in mol.GetRingInfo().AtomRings():
                        if map_from_index in ring:
                            position_in_ring = ring.index(map_from_index)
                            while len(ring_in_mol) < len(ring)-1:
                                position_in_ring += 1
                                position_in_ring *= position_in_ring < len(ring)
                                ring_in_mol.append(ring[position_in_ring])
                            break
                    ring_in_query = []
                    for ring in query.GetRingInfo().AtomRings():
                        if map_to_index in ring:
                            position_in_ring = ring.index(map_to_index)
                            while len(ring_in_query) < len(ring)-1:
                                position_in_ring += 1
                                position_in_ring *= position_in_ring < len(ring)
                                ring_in_query.append(ring[position_in_ring])
                            break
                    (added, new_current_mapping, new_current_non_carbons, new_new_neighbor_atoms) = (
                                                add_atom_to_mapping(map_from_atom, map_to_atom, current_mapping, 
                                                                    current_non_carbons, maximal_extensions,
                                                                    new_neighbor_atoms))
                    if added:
                        # We try to add the ring, a loss of aromaticity won't prevent from adding the ring
                        (can_add_the_ring, ring_current_mapping, ring_not_used_atoms, ring_not_used_non_carbons,
                         ring_neighbor_atoms, ring_current_non_carbons) = add_ring_to_mapping(mol, query, new_current_mapping,
                                                                                              not_used_atoms,
                                                                                              not_used_non_carbons,
                                                                                              new_new_neighbor_atoms,
                                                                                              new_current_non_carbons,
                                                                                              maximal_extensions,
                                                                                              ring_in_mol, ring_in_query,
                                                                                              use_chirality=use_chirality,
                                                                                              use_bond_type=False)
                        if can_add_the_ring:
                            current_mapping_is_maximal = False
                            (best_mapping, best_non_carbons, maximal_extensions) = custom_MCS(mol, query, ring_current_mapping,
                                                                                    ring_current_non_carbons,
                                                                                    ring_neighbor_atoms,
                                                                                    copy.deepcopy(ring_not_used_atoms),
                                                                                    copy.deepcopy(ring_not_used_non_carbons),
                                                                                    best_mapping, best_non_carbons,
                                                                                    maximal_extensions,
                                                                                    use_chirality=use_chirality,
                                                                                    use_bond_type=use_bond_type)
                            '''print '<------ back'
                            display(Draw.MolsToGridImage([mol, query], subImgSize=(500,200), molsPerRow=2,
                                                highlightAtomLists=[current_mapping.keys(), current_mapping.values()],
                                                highlightColor=(0,1,0), legends=[str(neighbor_atoms[0]),
                                                str(neighbor_atoms[1])]))
                            print current_mapping'''
                        # Also test in reverse order.
                        (can_add_the_ring, ring_current_mapping, ring_not_used_atoms, ring_not_used_non_carbons,
                         ring_neighbor_atoms, ring_current_non_carbons) = add_ring_to_mapping(mol, query, new_current_mapping,
                                                                                              not_used_atoms,
                                                                                              not_used_non_carbons,
                                                                                              new_new_neighbor_atoms,
                                                                                              new_current_non_carbons,
                                                                                              maximal_extensions,
                                                                                              ring_in_mol, ring_in_query[::-1],
                                                                                              use_chirality=use_chirality,
                                                                                              use_bond_type=False)
                        if can_add_the_ring:
                            current_mapping_is_maximal = False
                            (best_mapping, best_non_carbons, maximal_extensions) = custom_MCS(mol, query, ring_current_mapping,
                                                                                    ring_current_non_carbons,
                                                                                    ring_neighbor_atoms,
                                                                                    copy.deepcopy(ring_not_used_atoms),
                                                                                    copy.deepcopy(ring_not_used_non_carbons),
                                                                                    best_mapping, best_non_carbons,
                                                                                    maximal_extensions,
                                                                                    use_chirality=use_chirality,
                                                                                    use_bond_type=use_bond_type)
                            '''print '<------ back'
                            display(Draw.MolsToGridImage([mol, query], subImgSize=(500,200), molsPerRow=2,
                                                highlightAtomLists=[current_mapping.keys(), current_mapping.values()],
                                                highlightColor=(0,1,0), legends=[str(neighbor_atoms[0]),
                                                str(neighbor_atoms[1])]))
                            print current_mapping'''
                    
    if current_mapping_is_maximal and not has_already_been_explored(current_mapping, maximal_extensions): 
        #print 'MAXIMAL'
        maximal_extensions.append(current_mapping)
    # Return the best found mapping.
    current_mapping_is_best = current_non_carbons > best_non_carbons
    current_mapping_is_best |= (current_non_carbons==best_non_carbons) and (len(current_mapping)>len(best_mapping))
    if current_mapping_is_best:
        return (current_mapping, current_non_carbons, maximal_extensions)
    else:
        return (best_mapping, best_non_carbons, maximal_extensions)

def run_custom_MCS_search(mol, query, use_chirality=True, use_bond_type=True):
    """Initialize and run the search of the MCS using custom_MCS.
    
    Call custom_MCS on each starting pair of atoms (one of each molecule) that could lead to the MCS.
    If some are present in both molecules, the atoms used are starting points will only be non carbon atoms, as the MCS will
    contain at least one. Once every possible correspondance in query has been tried for one atom of mol, the atom of mol
    can be removed from the list of mappable atoms, because the best mapping containing it has already been found.
    
    Parameters
    ----------
    mol : rdkit Mol object
        Reference molecule for the MCS search
    query : rdkit Mol object
        Query molecule for the MCS search
    use_chirality : bool
        Should the search consider only substructures conserving the chirality between the two molecules? Defaults to True.
    use_bond_type : bool
        Should the search consider only substructures conserving the bond types between the two molecules? Defaults to True.
        
    Returns
    -------
    best_mapping : dict
        Mapping of a subset of query's atom indexes (values) on a subset of mol atom indexes (keys).
        It represents the best found common substructure.
    best_non_carbons : int
        Number of non carbon atoms mapped in best_mapping
    """
    
    best_mapping = {}
    best_non_carbons = 0
    not_used_atoms = list(range(mol.GetNumAtoms()))
    non_carbons_in_mol = []
    carbons_in_mol = []
    for atom_ in mol.GetAtoms():
        if atom_.GetSymbol() != 'C':
            if atom_.IsInRing():
                non_carbons_in_mol.insert(0, atom_.GetIdx())  # To check ring atoms first (saves computation time).
            else:
                non_carbons_in_mol.append(atom_.GetIdx())
        else:
            if atom_.IsInRing():
                carbons_in_mol.insert(0, atom_.GetIdx())
            else:
                carbons_in_mol.append(atom_.GetIdx())
    non_carbons_in_query = []
    carbons_in_query = []
    for atom_ in query.GetAtoms():
        if atom_.GetSymbol() != 'C':
            non_carbons_in_query.append(atom_.GetIdx())
        else:
            carbons_in_query.append(atom_.GetIdx())
    
    if non_carbons_in_mol and non_carbons_in_query:
        mol_starting_points = copy.deepcopy(non_carbons_in_mol)
        query_starting_points = copy.deepcopy(non_carbons_in_query)
        current_non_carbons = 1
    else:
        mol_starting_points = carbons_in_mol
        query_starting_points = carbons_in_query
        current_non_carbons = 0
        
    for mol_atom_index in mol_starting_points:
        mol_atom = mol.GetAtomWithIdx(mol_atom_index)
        mol_atom_neighbors = [atom_.GetIdx() for atom_ in mol_atom.GetNeighbors() if atom_.GetIdx() in not_used_atoms]
        for query_atom_index in query_starting_points:
            query_atom = query.GetAtomWithIdx(query_atom_index)
            if (mol_atom.GetSymbol() == query_atom.GetSymbol()) and (mol_atom.IsInRing() == query_atom.IsInRing()):
                query_atom_neighbors = [atom_.GetIdx() for atom_ in query_atom.GetNeighbors()]
                (best_mapping, best_non_carbons) = custom_MCS(mol, query, {mol_atom_index: query_atom_index},
                                                              current_non_carbons, [copy.deepcopy(mol_atom_neighbors),
                                                                                    copy.deepcopy(query_atom_neighbors)],
                                                              copy.deepcopy(not_used_atoms), copy.deepcopy(non_carbons_in_mol),
                                                              best_mapping, best_non_carbons, maximal_extensions=[],
                                                              use_chirality=use_chirality,
                                                              use_bond_type=use_bond_type)[0:2]
        # Here best_mapping is the best mapping containing mol_atom, as we ran the search for every match with mol_atom
        # We can therefore remove mol_atom from the computation to save some time
        not_used_atoms.remove(mol_atom_index)
        if mol_atom_index in non_carbons_in_mol:
            non_carbons_in_mol.remove(mol_atom_index)
    
    return (best_mapping, best_non_carbons)

#IDENTIFYING INSATURATION REACTIONS
def is_insaturation(reactant, product):
    """Check if the provided product can be obtained by insaturation of some bonds in provided reactant.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
        
    Returns
    -------
    does_match : bool
        True if product matches reactant with some bonds replaced by double bonds, False else
    insaturations_in_reactant : tuple of ints
        Indexes of reactant's bonds that are replaced by double bonds in product's structure, or double bonds that are replaced
        by triple bonds. [] if does_match is False.
    double_insaturations_in_reactant : tuple of ints
        Indexes of reactant's single bonds that are replaced by triple bonds in product's structure. [] if does_match is False.
    insaturations_in_product : tuple of ints
        Indexes of product's bonds that correspond to reactant's insaturations_in_reactant. [] if does_match is False.
    double_insaturations_in_product : tuple of ints
        Indexes of product's bonds that correspond to reactant's double_insaturations_in_reactant. [] if does_match is False.
    """
    
    insaturations_in_reactant = []
    insaturations_in_product = []
    double_insaturations_in_reactant = []
    double_insaturations_in_product = []
    reactant_mol = reactant.structure
    product_mol = product.structure
    size = reactant_mol.GetNumAtoms()
    if size == product_mol.GetNumAtoms():
        (mcs, non_carbons) = run_custom_MCS_search(reactant.structure, product.structure, use_chirality=True,
                                                   use_bond_type=False)
        if len(mcs) == size:
            for bond_in_reactant in reactant_mol.GetBonds():
                begin_index = bond_in_reactant.GetBeginAtomIdx()
                end_index = bond_in_reactant.GetEndAtomIdx()
                if (begin_index in mcs) and (end_index in mcs):
                    bond_in_product = product_mol.GetBondBetweenAtoms(mcs[begin_index], mcs[end_index])
                    if (bond_in_reactant.GetBondType() != bond_in_product.GetBondType()):
                        simple_insaturation = ((bond_in_reactant.GetBondType() == Chem.BondType.SINGLE)
                                               and (bond_in_product.GetBondType() == Chem.BondType.DOUBLE))
                        simple_insaturation |= ((bond_in_reactant.GetBondType() == Chem.BondType.DOUBLE)
                                                and (bond_in_product.GetBondType() == Chem.BondType.TRIPLE))
                        if simple_insaturation:
                            insaturations_in_reactant.append(bond_in_reactant.GetIdx())
                            insaturations_in_product.append(bond_in_product.GetIdx())
                        elif ((bond_in_reactant.GetBondType() == Chem.BondType.DOUBLE)
                              and (bond_in_product.GetBondType() == Chem.BondType.TRIPLE)):
                            double_insaturations_in_reactant.append(bond_in_reactant.GetIdx())
                            double_insaturations_in_product.append(bond_in_product.GetIdx())
                        else:
                            return (False, [], [], [], [])
            return (True, insaturations_in_reactant, double_insaturations_in_reactant, insaturations_in_product,
                    double_insaturations_in_product)
    return(False, [], [], [], [])

#R LABELLING
def make_labels_equivalent(reference_label, other_label, equivalent_labels):
    """Make two labels equivalent.
    
    Parameters
    ----------
    reference_label : int
    other_label : int
    equivalent_labels : list of lists of ints
        list of groups of labels that are equivalent. They will at the end all be replaced by the first member of each group.
        
    Notes
    -----
    equivalent_labels is not returned but is modified.
    reference_label and other_label are interchangeable, there is no special meaning to "reference" here.
    """
    
    if reference_label != other_label:
        reference_group = []
        other_group = []
        # Check if the labels are already part of a group of equivalent labels
        for (group_index, labels_group) in enumerate(equivalent_labels):
            if reference_label in labels_group:
                reference_group = labels_group
                reference_group_index = group_index
            if other_label in labels_group:
                other_group = labels_group
                other_group_index = group_index
        # Either create a new group, add one label to the other's group or merge both groups.
        if (not reference_group) and (not other_group):
            equivalent_labels.append([reference_label, other_label])
        elif not reference_group:
            equivalent_labels[other_group_index].append(reference_label)
        elif not other_group:
            equivalent_labels[reference_group_index].append(other_label)
        elif reference_group_index != other_group_index:
            equivalent_labels[reference_group_index] += other_group
            equivalent_labels.pop(other_group_index)
        
def make_R_groups_equivalent(reference_R, other_R, default_label, equivalent_labels):
    """Given the label of two R-groups (or -1 for undefined label), return the label to assign to them.
    
    The returned value is either the label of one of the R-group if one is labelled, or the default given label.
    if both R-groups are already labelled, the labels are made equivalent.
    
    Parameters
    ----------
    reference_R : int
        Label of one of the R-groups. -1 if it is not already labelled.
    other_R : int
        Label of the other R-group. -1 if it is not already labelled.
    default_label : int
        label to assign if neither of the R-groups is labelled.
    equivalent_labels : list of lists of ints
        list of groups of labels that are equivalent. They will at the end all be replaced by the first member of each group.
        
    Returns
    -------
    label_to_assign : int
    default_used : bool
        True if the default_label has been used (to communicate that it is not available anymore).
        
    Notes
    -----
    equivalent_labels is not returned but is modified.
    reference_R and other_R are interchangeable, there is no special meaning to "reference" here.
    """
    
    if (reference_R != -1) and (other_R != -1):
        make_labels_equivalent(reference_R, other_R, equivalent_labels)
        return (reference_R, False)
    elif reference_R != -1:
        return (reference_R, False)
    elif other_R != -1:
        return (other_R, False)
    else:
        return (default_label, True)
                
def reference_label(label, equivalent_labels):
    """Returns the reference label corresponding to given label.
    
    It is either the first element of the group of equivalent labels, or the given label if there is no equivalent labels.
    We don't care about the label we give, the only importance is to have the same label for equivalent Rs and different labels
    for different Rs.
    
    Parameters
    ----------
    label : int
    equivalent_labels : ist of lists of ints
        list of groups of labels that are equivalent. They will at the end all be replaced by the first member of each group.
    """
    
    for label_group in equivalent_labels:
        if label in label_group:
            return label_group[0]
    return label
    
def set_all_labels(compound_IDs, label, equivalent_labels, metabolites_list):
    """Set all labels of the given compounds to the same label.
    
    This function is typically called on the reactants list of a reaction where all R-groups are equivalent.
    The assigned label is either the one of one of the compounds if one of them is already labelled, or the input label.
    
    Parameters
    ----------
    compound_IDs : list of str
        list of compound IDs to label
    label : int
        label to assign if no compound is already labelled.
    equivalent_labels : ist of lists of ints
        list of groups of labels that are equivalent. They will at the end all be replaced by the first member of each group.
    metabolites_list : dict
        FakeCompounds objects, with their ID as keys.
        
    Note
    ----
    Nothing is returned but the FakeCompound objects are modified (a label is assigned to them).
    """
    
    compounds_labels_lists = [metabolites_list[x].R_group_labels for x in compound_IDs]
    already_defined_labels = []
    for R_labels in compounds_labels_lists:
        already_defined_labels += [x for x in list(R_labels.values()) if x != -1]
    if already_defined_labels:
        label = already_defined_labels[0]
    if len(already_defined_labels) > 1:
        for other_label in already_defined_labels[1:]:
            make_labels_equivalent(label, other_label, equivalent_labels)
    for R_labels in compounds_labels_lists:
        for index in R_labels:
            if R_labels[index] == -1:
                R_labels[index] = label
     
def set_different_labels(substrates, products, current_label, equivalent_labels, metabolites_list):
    """Set different labels of the substrates and products of a reaction.
    
    This function is typically called on the reactant lists of a reaction where all R-groups are not equivalent.
    For each R-group in substrates, the corresponding R-group in products must be found, either by using an MCS or by using
    a similarity approach based on molecular fingerprint (basically a way to encode patterns found in the structure).
    The assigned label is either the one of the R-group ifit is already labelled in either the substrate or the product,
    or ta new label greater than or equal to the input label.
    
    Parameters
    ----------
    substrates : list of str
        list of compound IDs in the substrates side of a reaction.
    products : list of str
        list of compound IDs in the products side of a reaction.
    current_label : int
        Minimum label to assign if no compound is already labelled.
    equivalent_labels : ist of lists of ints
        list of groups of labels that are equivalent. They will at the end all be replaced by the first member of each group.
    metabolites_list : dict
        FakeCompounds objects, with their ID as keys.
        
    Returns
    -------
    current_label : int
        First unassigned label (last labell used + 1).
        
    Note
    ----
    The FakeCompound objects are modified (a label is assigned to them).
    """
    
    if (len(products) == 1) and (len(substrates) == 1):
        # One substrate with multiple R-groups reacts to obtain one product with multiple R-groups.
        # An MCS search will be used to map the R-group of each compound ot the ones of the other.
        substrate_labels = metabolites_list[substrates[0]].R_group_labels
        product_labels = metabolites_list[products[0]].R_group_labels
        substrate_mol = metabolites_list[substrates[0]].structure
        product_mol = metabolites_list[products[0]]
        best_R_mapped_to_R = []
        # Perform the MCS with different set of parameters, to keep the one matching the maximum number of R-groups.
        for params in [(True, True), (True, False), (False, True), (False, False)]:
            (mcs, non_carbons) = run_custom_MCS_search(substrate_mol, product_mol, use_chirality=params[0],
                                                       use_bond_type=params[1])
            R_mapped = [x for x in substrate_labels if x in mcs]
            R_mapped_to_R = sum([x for x in R_mapped if mcs[x] in product_labels])
            if R_mapped_to_R >= best_R_mapped_to_R:
                best_R_mapped_to_R = R_mapped_to_R
                keep_mcs = mcs
        R_index_mapping = {}  # Mapping of R-groups of the substrate to R-groups of the product.
        unmapped_indexes = [list(substrate_labels.keys()), list(product_labels.keys())]  # R-groups not in the MCS for each compound.
        for substrate_index in best_R_mapped_to_R:
            product_index = keep_mcs[substrate_index]
            R_index_mapping[substrate_index] = product_index
            unmapped_indexes[0].remove(substrate_index)
            unmapped_indexes[1].remove(product_index)
        # The unmapped R-groups are mapped together (allow us to map the last R-group if only one of them was not mapped).
        for substrate_index in unmapped_indexes[0]:
            product_index = unmapped_indexes[1].pop(0)
            R_index_mapping[substrate_index] = product_index
            unmapped_indexes[0].remove(substrate_index)
        # Assign the same label to each pair of mapped R-groups
        for substrate_index in R_index_mapping:
            product_index = R_index_mapping[substrate_index]
            (assign_label, increment_label) = make_R_groups_equivalent(substrate_labels[substrate_index],
                                                                       product_labels[product_index], current_label,
                                                                       equivalent_labels)
            substrate_labels[substrate_index] = assign_label
            product_labels[product_index] = assign_label
            current_label += increment_label
            
    elif (len(products) == 1) or (len(substrates) == 1):
        # Multiple compound with a single R-group are associated into one compound with multiple non-equivalent R-groups.
        if len(products) == 1:
            reactants_list = substrates
            compound_ID = products
        else:
            reactants_list = products
            compound_ID = substrates
        compound_ = metabolites_list[compound_ID]
        # Use fingerprint similarity approach to decide which R_group correspond to which reactant.
        # ie find which part of the compound_ each reactant is similar to.
        weights = {}
        compound_mol = compound_.structure
        for reactant_ID in reactants_list:
            reactant_mol = metabolites_list[reactant_ID].structure
            # Compute fingerprint similarity weights.
            weights[reactant_ID] = SimilarityMaps.GetAtomicWeightsForFingerprint(reactant_mol, compound_mol,
                                                                                 SimilarityMaps.GetMorganFingerprint)
        for atom_idx in compound_.R_group_labels:
            # Find the reactant which matches the best this part of the molecule, and associate the label to it.
            best_weight = -float('Inf')
            for reactant_ID in weights:
                if weights[reactant_ID][atom_idx] > best_weight:
                    best_weight = weights[reactant_ID][atom_idx]
                    most_similar_reactant = reactant_ID
            reactant_labels = metabolites_list[most_similar_reactant].R_group_labels
            reactant_R_index = list(reactant_labels.keys())[0]
            (assign_label, increment_label) = make_R_groups_equivalent(compound_.R_group_labels[atom_idx],
                                                                       reactant_labels[reactant_R_index], current_label,
                                                                       equivalent_labels)
            compound_.R_group_labels[atom_idx] = assign_label
            reactant_labels[reactant_R_index] = assign_label
            current_label += increment_label
            weights.pop(most_similar_reactant)
    else:
        # Multiple single_R compounds react to give multiple single_R compounds.
        # We use a MCS as similarity measure to map each substrate to the corresponding product.
        substrates_to_products_mapping = {}
        unmapped_products = copy.deepcopy(products)
        for substrate_ID in substrates:
            substrate_mol = metabolites_list[substrate_ID].structure
            best_non_carbons = 0
            best_MCS_size = 0
            # Find the most similar compound on the other side.
            for product_ID in unmapped_products:
                product_mol = metabolites_list[product_ID].structure
                (mcs, non_carbons) = run_custom_MCS_search(substrate_mol, product_mol)
                if (non_carbons > best_non_carbons) or ((non_carbons > best_non_carbons) and (len(mcs) > best_MCS_size)):
                    best_non_carbons = non_carbons
                    best_MCS_size = len(mcs)
                    best_match = product_ID
            # Assign the label
            substrate_label = metabolites_list[substrate_ID].R_group_labels
            substrate_R_index = list(substrate_label.keys())[0]
            product_label = metabolites_list[best_match].R_group_labels
            product_R_index = list(product_label.keys())[0]
            (assign_label, increment_label) = make_R_groups_equivalent(substrate_label[substrate_R_index],
                                                                       product_label[product_R_index], current_label,
                                                                       equivalent_labels)
            substrate_label[substrate_R_index] = assign_label
            product_label[product_R_index] = assign_label
            current_label += increment_label
            unmapped_products.remove(best_match)
    return current_label
 
def initial_R_labelling(metabolites_list, r_IDs, reactions_list, start_at=0):
    """Define the labels of the R-groups in metabolites_list.
    
    Assign the label of the R-groups participationg in each reaction, and during this process, establish a list of equivalent
    labels. Then, the labels of the same compound in different compartments are also made equivalent. Finally, the labelling
    are made canonical (all equivalent labels are replaced by the same representant of the group) in order to have labels being
    either equal for equivalent R-groups or different for non equivalent R-groups.
    
    Parameters
    ----------
    metabolites_list : dict
        dict containing all metabolites, with their IDs as keys
    r_IDs : list of str
        list of IDs representing the compounds of metabolites_list having at least one R-group (ie a '*' in their SMILES).
        They have to be keys of metabolites_list.
    reactions_list : dict
        dict containing all reactions. The keys are their Ids, the values are reaction objects.
    start_at : int
        First available label. Defaults to 0.
    
    Note
    ----
        The Fakecompounds objects in metabolites_list are directly modified to take into account their R-group labels.
    """
    equivalent_labels = []
    current_label = start_at
    single_R = []  # Compounds with a single R-group.
    multiple_equivalent_Rs = []  # Compounds with multiple equivalent R-groups.
    multiple_different_Rs = []  # Compounds with multiple different R-groups.
    # Categorize the compounds.
    for compound_ID in r_IDs:
        compound_ = metabolites_list[compound_ID]
        if len(compound_.R_group_labels) == 1:
            single_R.append(compound_ID)
        else:
            equivalent_R_groups = True
            for atom_idx in compound_.R_group_labels:
                if compound_.structure.GetAtomWithIdx(atom_idx).GetSymbol() != '*':
                    equivalent_R_groups = False
            if equivalent_R_groups:
                multiple_equivalent_Rs.append(compound_ID)
            else:
                multiple_different_Rs.append(compound_ID)
    
    # Label the R-groups participationg in each reaction.
    for reaction_ID in reactions_list:
        reaction_ = reactions_list[reaction_ID]
        try:
            R_count = int(CountAtom(reaction_.Substrate(), TIMEOUT, metabolites_list, list(metabolites_list.keys()), [], [])
                                    [0][-1][0])
        except TypeError:  # This happens when a substrate has no available atom formula (glycans with no equivalent structure).
            try:
                R_count = int(CountAtom(reaction_.Product(), TIMEOUT, metabolites_list, list(metabolites_list.keys()), [], [])
                                        [0][-1][0])
            except TypeError as e:
                print(e)
                print("Can't compute R count in reaction " + reaction_ID + ". Ignore this reaction.")
                R_count = 0
        if R_count > 0:
            substrates = [x[2] for x in reaction_.Substrate() if x[2] in r_IDs]
            products = [x[2] for x in reaction_.Product() if x[2] in r_IDs]
            if products:
                if (substrates[0] in multiple_equivalent_Rs) or (products[0] in multiple_equivalent_Rs) or (R_count == 1):
                    # Either all the R-groups in the reaction are equivalent, or only one R-group is involved.
                    set_all_labels(substrates + products, current_label, equivalent_labels, metabolites_list)
                    last_label_used = current_label
                else:
                    last_label_used = set_different_labels(substrates , products, current_label, equivalent_labels,
                                                           metabolites_list)
                current_label = last_label_used + 1
    
    # Make labels of the same compound in different compartment equivalent.
    for compound_ID in r_IDs:
        for other_ID in r_IDs:
            if other_ID.startswith(compound_ID[:-PROGRAMA_COMPARTMENT_SUFFIX+1]):
                compound_labels = metabolites_list[compound_ID].R_group_labels
                other_labels = metabolites_list[other_ID].R_group_labels
                for atom_index in compound_labels:
                    (assign_label, increment_label) = make_R_groups_equivalent(compound_labels[atom_index],
                                                                               other_labels[atom_index], current_label,
                                                                               equivalent_labels)
                    compound_labels[atom_index] = assign_label
                    other_labels[atom_index] = assign_label
                    current_label += increment_label
    
    # Replace all equivalent label by the same representant of the group
    for compound_ID in r_IDs:
        compound_ = metabolites_list[compound_ID]
        for R_index in compound_.R_group_labels:
            if compound_.R_group_labels[R_index] == -1:
                compound_.R_group_labels[R_index] = current_label
                current_label += 1
            else:
                compound_.R_group_labels[R_index] = reference_label(compound_.R_group_labels[R_index], equivalent_labels)

#EXPANDING THE NETWORK
#Basic functions
def make_association(substrate_ID, product_ID, reactions_list, unconnected_LOIs=[], connected_compounds=[], 
                     other_connected_compounds=[]):
    """Create a FakeReaction, add it to the reactions_list and return its ID.
    
    Parameters
    ----------
    substraite_ID : str
    compound_ID : str
    reactions_list : dict
        FakeReaction objects with their IDs as keys.
    unconnected_LOIs : list of str
        IDs of the unconnected LOIs. substrate_ID and product_ID are removed from this list if they were in it.
        Defaults to [], meaning we won't take care of removing the IDs.
    connected_compounds : list of str
        IDs of the connected compounds. substrate_ID and product_ID are added in this list if they were in unconnected_LOIs.
        Defaults to [], meaning we won't take care of communicate the connection.
    other_connected_compounds : list of str
        equivalent to connected_compounds, generaly with a narrower set of IDs (e.g. only recently connected ones).
        Defaults to [], meaning there's no such set of IDs.
    
    Returns
    -------
    reaction_ID : str
    
    Note
    ----
    If provided, unconnected_LOIs and connected_compounds are modified.
    """
    #if substrate_ID.startswith(product_ID[:-4]):
    #    return ''
    #if substrate_ID.endswith('_x'):
    #    substrate_ID = substrate_ID[:-2]
    #if product_ID.endswith('_x'):
    #    product_ID = product_ID[:-2]
        
    reaction_ID = substrate_ID + ' -> ' + product_ID
    reactions_list[reaction_ID] = FakeReaction(reaction_ID, substrate_ID, product_ID)
    if substrate_ID in unconnected_LOIs:
        unconnected_LOIs.remove(substrate_ID)
        connected_compounds.append(substrate_ID)
        other_connected_compounds.append(substrate_ID)
    if product_ID in unconnected_LOIs:
        unconnected_LOIs.remove(product_ID)
        connected_compounds.append(product_ID)
        other_connected_compounds.append(product_ID)
    return reaction_ID

def connect(reactant, product, method, how_many, pathway_ID, repeat_unit=[]):
    """Generate a pathway of reactions to transform a reactant to a product. Also generates the intermediate products.
    
    Parameters
    ----------
    reactant : fakeCompound object
    product : fakeCompound object
    method : {'repeat', 'degradation'}
        Type of reactions to be performed: either addition of copies of a repeat unit or terminal carbon pairs degradation.
    how_many : int
        Number of reactions to perform to in order to obtain the product.
    pathway_ID : str
        ID of the pathway generated. the compounds generated will be called 1_pathwayID, 2_pathwayID, etc.
    repeat_unit : list of ints
        Indexes of atoms in reactant's repeat unit. If [] (default value), reactant.repeat_unit is used instead.
        
    Returns
    -------
    generated_compounds : dict
        FakeCompound objects created to represent the intermediate products (keys are their IDs).
    generated_reactions : dict
        FakeReaction objects created to represent the pathway (keys are their IDs).
        
    Raises
    ------
    ValueError
        If method is 'repeat' and repeat_unit is [], but reactant does not have a non void repeat_unit attribute,
        or if method is not one of 'repeat' and 'degradation'
    """
    print(reactant.ident)
    print(product.ident)
    print(method)
    print(how_many)
    print(pathway_ID)
    print(repeat_unit)
    
    generated_compounds = {}
    generated_reactions = {}
    current_reactant = reactant
    if not repeat_unit:
        if reactant.repeat_unit:
            repeat_unit = reactant.repeat_unit
        elif method == 'repeat':
            raise ValueError("Method is 'repeat' but no repeat_unit was provided")

    # Intermediate products and reactions
    for iteration in range(int(how_many)-1):
        product_ID = 'C_' + str(iteration+1) + '_' + pathway_ID
        if method == 'repeat':
            current_product = add_unit(current_reactant, product_ID, repeat_unit)
            repeat_unit = current_product.repeat_unit
        elif method == 'degradation':
            current_product = remove_carbon_pair(current_reactant, product_ID)
        else :
            raise ValueError("Unknown method provided.")
        generated_compounds[product_ID] = current_product
        make_association(current_reactant.ID1(), product_ID, generated_reactions)
        current_reactant = current_product
        
    # Final reaction
    make_association(current_reactant.ID1(), product.ID1(), generated_reactions)
    return (generated_compounds, generated_reactions) 

def add_to_layer(loi_ID, loi_layer, layers):
    """Add given LOI to given layer.
    
    Parameters
    ----------
    loi_ID : str
    loi_layer : int
        Layer in which the LOI should be added.
    layers : list of list of str
        For each layer, a list of IDs of LOIsin this layer.
    """
    if loi_layer < len(layers):
        layers[loi_layer].append(loi_ID)
    else:
        layers.append([loi_ID])
        
def update_lists(loi_ID, unconnected_LOIs, connected_compounds, generated_compounds, generated_reactions, metabolites_list,
                 reactions_list, product_layer, layers):
    """Update the lists of unconnected and connected compounds, of metabolites and reactions, and the layers list.
    
    Typically called after a whole pathway generation thanks to connect().
    
    Parameters
    ----------
    loi_ID : str
        LOI newly connected.
    unconnected_LOIs : list of str
        IDs of the unconnected LOIs.
    connected_compounds : list of str
        IDs of the connected compounds.
    generated_compounds : dict
        FakeCompound objects created newly generated (keys are their IDs).
    generated_reactions : dict
        FakeReaction objects newly generated (keys are their IDs).
    metabolites_list : dict
        dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    reactions_list : dict
        dict containing all reactions of the network, with their IDs as keys.
    LOI_layer : int
        layer in which the LOI should be added.
    layers : list of list of ints
        For each layer, a list of IDs of LOIsin this layer.
    """
    if loi_ID in unconnected_LOIs:
        unconnected_LOIs.remove(loi_ID)
        connected_compounds.append(loi_ID)
    metabolites_list.update(generated_compounds)
    reactions_list.update(generated_reactions)
    connected_compounds += list(generated_compounds.keys())
    # If layers list is empty means that we are adding intra-layer connections
    if layers:
        layers[product_layer] += list(generated_compounds.keys())

#Connection R-groups + repeat unit
def expand_r_and_n(metabolites_list, connected_compounds, still_unconnected, r_and_n_IDs, reactions_list):
    """Expand the network by connecting the compounds of r_and_n_IDs (by addition of the repeat unit + addition of an R-group).
    
    For each compound having both one or more R-group(s) and a repeat unit, find every matching LOI. Then create a linear
    elongation pathway by addition of copies of the repeat unit to the 'proton compound' (the compound with a H as the R-group).
    Then, each matching compound is connected it's corresponding 'proton compound' via substitution of the proton with the 
    R-group.
    
    Parameters
    ----------
    metabolites_list : dict
        dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand.
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest).
    r_and_n_IDs : list of str
        IDs of the connected compounds with a defined repeat unit and one or more R-group(s).
    reactions_list : dict
        dict containing all reactions of the network, with their IDs as keys.
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """
    
    last_reaction = ''
    couldnt_connect = copy.deepcopy(still_unconnected)
    progress = ''
    for (k, compound_ID) in enumerate(r_and_n_IDs):
        print('\r' + len(progress)*' ', end=' ')
        progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(r_and_n_IDs)) + ' (' + compound_ID + ');\t'
                    + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
        print('\r' + progress, end=' ')
        compound_ = metabolites_list[compound_ID]
        proton_compounds = {}  # dict of the proton compounds found in LOI, with number of repeat units to add as keys.
        to_connect = {}  # dict of lists of other matching LOIs for each number of repeat units.
        highest_number_of_repeats = -1

        # Check for LOIs matching the compound.
        for loi_ID in still_unconnected:
            loi = metabolites_list[loi_ID]
            if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                (R_group, is_proton_compound, number_of_repeats) = is_repeat_and_R_group(compound_, loi)
                if R_group:
                    if loi_ID in couldnt_connect:
                        connected_compounds.append(loi_ID)
                        couldnt_connect.remove(loi_ID)
                    if is_proton_compound:
                        proton_compounds[number_of_repeats] = loi_ID
                    else:
                        if number_of_repeats in to_connect:
                            to_connect[number_of_repeats].append(loi_ID)
                        else:
                            to_connect[number_of_repeats]=[loi_ID]
                    highest_number_of_repeats = max(highest_number_of_repeats, number_of_repeats)

        # Connect the found LOIs.
        current_compound = compound_
        previous_proton_compound = compound_
        for current_number_of_repeats in range(highest_number_of_repeats+1): 
            # Connect the proton compound if it has been found, create it else.
            if current_number_of_repeats in proton_compounds:
                current_proton_compound = metabolites_list[proton_compounds[current_number_of_repeats]]
            else:
                proton_compound_mol = Chem.MolFromSmiles(re.sub('[=-]*\[[0-9]*\*\][=-]*', '',
                                                                current_compound.get_SMILES(with_Hs=False)))
                current_proton_compound = FakeCompound('H_r' + str(current_number_of_repeats) + '_' + compound_ID,
                                                        proton_compound_mol)
                # Find the repeat unit atoms indexes.
                match = current_compound.structure.GetSubstructMatches(proton_compound_mol)[0]
                unit = []
                for index in current_compound.repeat_unit:
                    unit.append(match.index(index))
                current_proton_compound.repeat_unit = unit
                metabolites_list[current_proton_compound.ID1()] = current_proton_compound
                connected_compounds.append(current_proton_compound.ID1())
            last_reaction = make_association(previous_proton_compound.ID1(), current_proton_compound.ID1(), reactions_list)
            # Connect the other LOIs to the proton compound.
            if current_number_of_repeats in to_connect:
                for loi_ID in to_connect[current_number_of_repeats]:
                    last_reaction = make_association(current_proton_compound.ID1(), loi_ID, reactions_list)
            current_compound = add_unit(current_compound, '')
            previous_proton_compound = current_proton_compound
        #clear_output(wait=True)

    still_unconnected = copy.deepcopy(couldnt_connect)
    print('\nFinished!')
    return still_unconnected

#Connection R-groups
def expand_R_groups(metabolites_list, connected_compounds, still_unconnected, r_IDs, r_and_n_IDs, reactions_list):
    """Expand the network by connecting the compounds of r_IDs (by addition of an R-group).
    
    Connect only the matching LOI that can't themselves be obtained by elongation of another matching LOI.
    
    Parameters
    ----------
    metabolites_list : dict
        Dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest)
    r_IDs : list of str
        IDs of the connected compounds with one or more R-group(s)
    r_and_n_IDs : list of str
        IDs of the connected compounds with a defined repeat unit and one or more R-group(s)
    reactions_list : dict
        Dict containing all reactions of the network, with their IDs as keys
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """

    last_reaction = ''
    # Sort the list of unconnected LOIs (to check the smallest ones first).
    unconnected_by_size = IDs_by_size(still_unconnected, metabolites_list)
    sorted_unconnected = []
    for size in np.sort(list(unconnected_by_size.keys())):
        for loi_ID in unconnected_by_size[size]:
            sorted_unconnected.append(loi_ID)
    
    couldnt_connect = copy.deepcopy(sorted_unconnected)
    only_r_group_IDs = [x for x in r_IDs if (x not in r_and_n_IDs) and (x in metabolites_list)]
    progress = ''
    for (k, compound_ID) in enumerate(only_r_group_IDs):
        print('\r' + len(progress)*' ', end=' ')
        progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(only_r_group_IDs)) + ' (' + compound_ID + ');\t'
                    + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
        print('\r' + progress, end=' ')
        compound_ = metabolites_list[compound_ID]
        # If we find the simplest matching compound (a proton for each R-group), we connect it to compound_.
        # Else we will just connect everyone to compound_.
        to_connect = []  # LOIs to connect directly to compound_
        proton_compound_ID = ''
        # Check for LOIs to connect
        for loi_ID in sorted_unconnected:
            loi = metabolites_list[loi_ID]
            if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                (R_group, is_proton_compound) = is_R_group(compound_, loi)
                if R_group:
                    if is_proton_compound:
                        proton_compound_ID = loi_ID
                        # No need to check further, the other R-group will be connected to the proton compound in later steps
                        # of the elongation.
                        break
                    else:
                        # Check if the LOI is an elongation of an already connected smaller LOI.
                        is_further_than_next_layer = False
                        for matching_LOI_ID in to_connect:
                            if is_unknown_R_group(metabolites_list[matching_LOI_ID], loi):
                                is_further_than_next_layer = True
                        if not is_further_than_next_layer:
                            # Remove matching LOIs that will be in further layers because loi can be
                            # inserted between them and compound_.
                            new_to_connect = [loi_ID]
                            for matching_LOI_ID in to_connect:
                                if not is_unknown_R_group(loi, metabolites_list[matching_LOI_ID]):
                                    new_to_connect.append(matching_LOI_ID)
                            to_connect = new_to_connect
            #clear_output(wait=True)

        # Connect found LOIs.
        if not proton_compound_ID:
            for loi_ID in to_connect:
                if loi_ID in couldnt_connect:
                    couldnt_connect.remove(loi_ID)
                    connected_compounds.append(loi_ID)
                last_reaction = make_association(compound_ID, loi_ID, reactions_list)
        else:
            # Connect only the proton compound
            last_reaction = make_association(compound_ID, proton_compound_ID, reactions_list, couldnt_connect,
                                             connected_compounds)
        #clear_output(wait=True)
    still_unconnected = copy.deepcopy(couldnt_connect)
    print('\nFinished!')
    return still_unconnected

#Elongation and degradation pathways (repeat unit or terminal elongation)
def expand_elongation_and_degradation(metabolites_list, connected_compounds, still_unconnected, reactions_list):
    """Expand the network by adding elongation and degradation pathways.
    
    Expand the network with a layer approach: for each compound in layer 0 (compounds in the network), the first LOI in its
    elongation pathway will be added to layer 1, the second to layer 2, etc. Four types of pathway are explored for each
    compound: elongation by adding copies of the repeat unit if this unit is defined, degradation of copies of a repeated
    pattern, terminal elongation by adding carbon pairs, terminal degradation by removing carbon pairs,
    insaturation of a single bond, saturation of a double bond, R-group addition and R-group degradation.
    Once the iteration over one layer is completed, the next layer is processed the same way, on the updated list of
    unconnected compounds. Each layer after layer 0 is processed a second time looking for intra-layer connexions before
    taking care of next layer.
    
    Parameters
    ----------
    metabolites_list : dict
        Dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest)
    reactions_list : dict
        Dict containing all reactions of the network, with their IDs as keys
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """
    
    last_reaction = ''
    layers = [copy.deepcopy(connected_compounds)]  # List of list of IDs (one list for each layer).
    current_layer = 0
    stop = False
    couldnt_connect = copy.deepcopy(still_unconnected)
    progress = ''
    while not stop:
        layers[current_layer] = np.unique(layers[current_layer])
        print('\nLayer ' + str(current_layer) + ':')
        # Inter-layer connections
        for (k, compound_ID) in enumerate(layers[current_layer]):
            compound_ = metabolites_list[compound_ID]
            # LOIs with the same structure as compound (differing only by charges, or hydrogen counts).
            identity = []
            # LOIs to connect with repeats of the repeat unit. 
            # Values are IDs of LOIs to connect and keys are number of copies added.
            repeats = {}
            # LOIs to connect with terminal elongation. Values are IDs of LOIs to connect 
            # and keys are corresponding number of carbon pairs added.
            terminal_elongations = {}
            # LOIs to connect with degradation of copies of a pattern. Keys are the indexes of atoms in the pattern, 
            # and values are dictionnaries of number of patterns removed and associated LOI ID.
            pattern_degradation = {}
            # LOIs to connect with terminal degradation. Values are Ids of compounds to connect 
            # and keys are corresponding number of carbon pairs removed.
            terminal_degradation = {}
            # LOIs to connect by insaturation of single bonds. Values are the insaturated bonds and keys are IDs.
            insaturation = {}
            # LOIs to connect by saturation of double bonds. Values are the saturated bonds and keys are IDs.
            saturation = {}
            # LOIs to connect with addition of an R-group.
            R_elongation = []
            # LOIs to connect with degradation of an R-group.
            # with the key as root and 
            R_degradation = []

            # Check for matches.
            for (n, loi_ID) in enumerate(still_unconnected):
                print('\r' + len(progress)*' ', end=' ')
                progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(layers[current_layer])) + ' (' + compound_ID + '), LOI '
                      + str(n + 1) + ' / ' + str(len(still_unconnected)) + ' (' + loi_ID + ');\t' + str(len(reactions_list))
                      + ' reactions added (last: ' + last_reaction + ')')
                print('\r' + progress, end=' ')
                loi = metabolites_list[loi_ID]
                if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                    does_match = True
                    # Check for identity
                    if ((compound_.structure.GetNumAtoms() == loi.structure.GetNumAtoms())
                        and (compound_.structure.HasSubstructMatch(loi.structure))):
                        identity.append(loi_ID)
                    else:
                        # Check for addition of copies of the repeat unit.
                        if compound_.repeat_checked or not compound_.repeat_unit:
                            repeat_match = False
                        else: 
                            (repeat_match, number_of_repeats, loi_unit) = is_repeat(compound_, loi)
                        if repeat_match:
                            loi.repeat_unit = loi_unit
                            repeats[number_of_repeats] = loi_ID
                        else:
                            # Check for terminal elongation.
                            if compound_.elongation_checked:
                                elongation_match = False
                            else: 
                                (elongation_match, number_of_carbon_pairs, loi_unit) = is_elongation(compound_, loi)
                            if elongation_match:
                                if not loi.repeat_unit:
                                    loi.repeat_unit = loi_unit
                                terminal_elongations[number_of_carbon_pairs] = loi_ID
                            else:
                                # Check for terminal carbon degradation.
                                if compound_.degradation_checked:
                                    degradation_match = False
                                else: 
                                    (degradation_match, number_of_carbon_pairs) = is_elongation(loi, compound_)[:2]
                                if degradation_match:
                                    terminal_degradation[number_of_carbon_pairs] = loi_ID
                                else:
                                    # Check for unknown pattern degradation.
                                    (degradation_match, number_of_repeats, loi_patterns, compound_patterns) = is_unknown_repeat(
                                                                                        loi, compound_, all_patterns=True)
                                    if degradation_match:
                                        already_identified_pattern = False
                                        for pattern in pattern_degradation:
                                            if pattern in compound_patterns:
                                                pattern_degradation[tuple(pattern)][number_of_repeats] = loi_ID
                                                already_identified_pattern = True
                                        if not already_identified_pattern:
                                            pattern_degradation[tuple(compound_patterns[0])] = {number_of_repeats: loi_ID}
                                    else:
                                        # Check for insaturations
                                        (insaturation_match, compound_bonds, double_compound_bonds, loi_bonds,
                                         double_loi_bonds) = is_insaturation(compound_, loi)
                                        if insaturation_match:
                                            is_further_than_next_layer = False
                                            for set_of_insaturated_bonds in list(insaturation.values()):
                                                if (all([x in set_of_insaturated_bonds[0] for x in compound_bonds])
                                                    and all([x in set_of_insaturated_bonds[1] for x in double_compound_bonds])):
                                                    is_further_than_next_layer = True
                                                    insaturation_match = False
                                            if not is_further_than_next_layer:
                                                # Remove matching LOIs that will be in further layers because loi can be
                                                # inserted between them and compound_.
                                                for matching_LOI_ID in list(insaturation.keys()):
                                                    set_of_insaturated_bonds = insaturation[matching_LOI_ID]
                                                    if (all([x in compound_bonds for x in set_of_insaturated_bonds[0]])
                                                        and all([x in double_compound_bonds
                                                                 for x in set_of_insaturated_bonds[1]])):
                                                        insaturation.pop(matching_LOI_ID)
                                                insaturation[loi_ID] = (compound_bonds, double_compound_bonds)
                                        if not insaturation_match:
                                            # Check for insaturations
                                            (saturation_match, loi_bonds, double_loi_bonds, compound_bonds,
                                             double_compond_bonds) = is_insaturation(loi, compound_)
                                            if saturation_match:
                                                is_further_than_next_layer = False
                                                for set_of_saturated_bonds in list(saturation.values()):
                                                    if (all([x in set_of_saturated_bonds[0] for x in compound_bonds])
                                                        and all([x in set_of_saturated_bonds[1]
                                                                 for x in double_compound_bonds])):
                                                        is_further_than_next_layer = True
                                                        saturation_match = False
                                                if not is_further_than_next_layer:
                                                    # Remove matching LOIs that will be in further layers because loi can be
                                                    # inserted between them and compound_.
                                                    for matching_LOI_ID in list(saturation.keys()):
                                                        set_of_saturated_bonds = saturation[matching_LOI_ID]
                                                        if (all([x in compound_bonds for x in set_of_saturated_bonds[0]])
                                                            and all([x in double_compound_bonds for x 
                                                                     in set_of_saturated_bonds[1]])):
                                                            saturation.pop(matching_LOI_ID)
                                                    saturation[loi_ID] = (compound_bonds, double_compound_bonds)
                                            if not saturation_match:
                                                # Check for R-group elongation.
                                                R_match = False
                                                if is_unknown_R_group(compound_, loi):
                                                    is_further_than_next_layer = False
                                                    for matching_LOI_ID in R_elongation:
                                                        if is_unknown_R_group(metabolites_list[matching_LOI_ID], loi):
                                                            is_further_than_next_layer = True
                                                    if not is_further_than_next_layer:
                                                        R_match = True
                                                        # Remove matching LOIs that will be in further layers because loi can be
                                                        # inserted between them and compound_.
                                                        new_R_elongation = [loi_ID]
                                                        for matching_LOI_ID in R_elongation:
                                                            if not is_unknown_R_group(loi, metabolites_list[matching_LOI_ID]):
                                                                new_R_elongation.append(matching_LOI_ID)
                                                        R_elongation = new_R_elongation
                                                if not R_match:
                                                    # Check for R-group degradation
                                                    if is_unknown_R_group(loi, compound_):
                                                        is_further_than_next_layer = False
                                                        for matching_LOI_ID in R_degradation:
                                                            if is_unknown_R_group(loi, metabolites_list[matching_LOI_ID]):
                                                                is_further_than_next_layer = True
                                                        if not is_further_than_next_layer:
                                                            R_match = True
                                                            # Remove matching LOIs that will be in further layers because loi
                                                            # can be inserted between them and compound_.
                                                            new_R_degradation = [loi_ID]
                                                            for matching_LOI_ID in R_degradation:
                                                                if not is_unknown_R_group(metabolites_list[matching_LOI_ID],
                                                                                          loi):
                                                                    new_R_degradation.append(matching_LOI_ID)
                                                            R_degradation = new_R_degradation
                                                if not R_match:
                                                    does_match = False  # No way to connect the lipid.  
                                      

            # Connect identified LOIs : sort the lists of matching LOIs to create linear pathways going through all of them.
            
            # Repeat unit elongation.
            reactant = compound_
            reactant_number_of_repeats = 0
            sorted_repeats = np.sort(list(repeats.keys()))
            for (rank, number_of_repeats) in enumerate(sorted_repeats):
                product_ID = repeats[number_of_repeats]
                product = metabolites_list[product_ID]
                
                product_layer = current_layer + rank + 1
                
                add_to_layer(product_ID, current_layer + rank + 1, layers)
                # Create the reactions
                pathway_ID = reactant.ID1()[:-3] + '-' + product_ID
                last_reaction = pathway_ID
                (generated_compounds, generated_reactions) = connect(reactant, product, 'repeat',
                                                                     number_of_repeats - reactant_number_of_repeats,
                                                                     pathway_ID)
                update_lists(product_ID, couldnt_connect, connected_compounds, generated_compounds, generated_reactions,
                             metabolites_list, reactions_list, product_layer, layers)
                product.repeat_checked = True # Avoid later re-checking of LOIs matching product with more repeats
                reactant = product
                reactant_number_of_repeats = number_of_repeats

            # Terminal elongation.
            reactant = compound_
            reactant_number_of_carbon_pairs = 0
            sorted_elongations = np.sort(list(terminal_elongations.keys()))
            for (rank, number_of_carbon_pairs) in enumerate(sorted_elongations):
                product_ID = terminal_elongations[number_of_carbon_pairs]
                product = metabolites_list[product_ID]

                product_layer = current_layer + rank + 1

                add_to_layer(product_ID, current_layer + rank + 1, layers)
                # Create the reactions.
                pathway_ID = reactant.ID1()[:-3] + '-' + product_ID
                last_reaction = pathway_ID
                (generated_compounds, generated_reactions) = connect(product, reactant, 'degradation',
                                                                     number_of_carbon_pairs - reactant_number_of_carbon_pairs,
                                                                     pathway_ID)
                update_lists(product_ID, couldnt_connect, connected_compounds, generated_compounds, generated_reactions,
                             metabolites_list, reactions_list, product_layer, layers)
                product.elongation_checked = True # Avoid later re-checking of LOIs matching product with terminal elongation
                reactant = product
                reactant_number_of_carbon_pairs = number_of_carbon_pairs

            # Terminal degradation.
            reactant = compound_
            reactant_number_of_carbon_pairs = 0
            sorted_degradations = np.sort(list(terminal_degradation.keys()))
            for (rank, number_of_carbon_pairs) in enumerate(sorted_degradations):
                product_ID = terminal_degradation[number_of_carbon_pairs]
                product = metabolites_list[product_ID]

                product_layer = current_layer + rank + 1

                add_to_layer(product_ID, current_layer + rank + 1, layers)
                # Create the reactions.
                pathway_ID = reactant.ID1()[:-3] + '-' + product_ID
                last_reaction = pathway_ID
                (generated_compounds, generated_reactions) = connect(reactant, product, 'degradation',
                                                                     number_of_carbon_pairs - reactant_number_of_carbon_pairs,
                                                                     pathway_ID)
                update_lists(product_ID, couldnt_connect, connected_compounds, generated_compounds, generated_reactions,
                             metabolites_list, reactions_list, product_layer, layers)
                product.degradation_checked = True # Avoid later re-checking of LOIs matching product with terminal degradation
                reactant = product
                reactant_number_of_carbon_pairs = number_of_carbon_pairs

            # Degraded pattern.
            for pattern in pattern_degradation:
                reactant_pattern = pattern
                reactant = compound_
                reactant_number_of_repeats = 0
                sorted_repeats = np.sort(list(pattern_degradation[pattern].keys()))
                for (rank, number_of_repeats) in enumerate(sorted_repeats):
                    product_ID = pattern_degradation[pattern][number_of_repeats]
                    product = metabolites_list[product_ID]

                    product_layer = current_layer + rank + 1
                    
                    add_to_layer(product_ID, current_layer + rank + 1, layers)
                    # Find the pattern to use.
                    (degradation, n_repeats, product_patterns_list, reactant_patterns_list) = is_unknown_repeat(product,
                                                                                                    reactant, all_patterns=True)
                    for (m, reactant_possible_pattern) in enumerate(reactant_patterns_list):
                        use_this_pattern = True
                        for index in reactant_possible_pattern:
                            if index not in reactant_pattern:
                                use_this_pattern = False
                                break
                        if use_this_pattern:
                            product_pattern = product_patterns_list[m]
                            break
                    # Create the reactions.
                    pathway_ID = reactant.ID1()[:-3] + '-' + product_ID
                    last_reaction = pathway_ID
                    (generated_compounds, generated_reactions) = connect(product, reactant, 'repeat',
                                                                         number_of_repeats - reactant_number_of_repeats,
                                                                         pathway_ID, product_pattern)
                    update_lists(product_ID, couldnt_connect, connected_compounds, generated_compounds, generated_reactions,
                             metabolites_list, reactions_list, product_layer, layers)
                    reactant = product
                    reactant_number_of_repeats = number_of_repeats
                    reactant_pattern = product_pattern
                    
            # instauration, saturation, R-group elongation and R-group degradation
            for product_list in [identity, insaturation, saturation, R_elongation, R_degradation]:
                for product_ID in product_list:
                    product = metabolites_list[product_ID]
                    add_to_layer(product_ID, current_layer + 1, layers)
                    # Create the reaction.
                    last_reaction = make_association(compound_ID, product_ID, reactions_list, couldnt_connect,
                                                     connected_compounds)
            #clear_output(wait=True)

        # Intra-layer connections (except for the first layer)
        layers[current_layer] = np.unique(layers[current_layer])
        if current_layer > 0:
            print('\nIntra-layer:')
            for (k, compound_ID) in enumerate(layers[current_layer]):
                compound_ = metabolites_list[compound_ID]
                for (n, loi_ID) in enumerate(layers[current_layer]):
                    print('\r' + len(progress)*' ', end=' ')
                    progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(layers[current_layer])) + ' (' + compound_ID
                                + '), LOI ' + str(n + 1) + ' / ' + str(len(layers[current_layer])) + ' (' + loi_ID + ');\t'
                                + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
                    print('\r' + progress, end=' ')
                    loi = metabolites_list[loi_ID]
                    # Check the lipids are in the same compartment and in different pathways.
                    same_compartment = compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:])
                    same_pathway = compound_ID.endswith(loi_ID) or loi_ID.endswith(compound_ID)
                    if compound_.type=='fictive' and loi.type=='fictive':
                        same_pathway |= re.findall('^C_[0-9]+(.*)', compound_ID) == re.findall('^C_[0-9]+(.*)', loi_ID)
                    if same_compartment and not same_pathway:
                        # Check for identity
                        if ((compound_.structure.GetNumAtoms() == loi.structure.GetNumAtoms())
                            and (compound_.structure.HasSubstructMatch(loi.structure))):
                            last_reaction = make_association(compound_ID, loi_ID, reactions_list)
                        else:
                            # Check for repeat unit elongation.
                            if compound_.repeat_unit:
                                (repeat_match, number_of_repeats) = is_repeat(compound_,loi)[0:2]
                            else:
                                repeat_match = False
                            if repeat_match:
                                pathway_ID = compound_ID[:-3] + '-' + loi_ID
                                last_reaction = pathway_ID
                                try:
                                    (generated_compounds, generated_reactions) = connect(compound_, loi, 'repeat',
                                                                                     number_of_repeats, pathway_ID)
                                    update_lists('', [], connected_compounds, generated_compounds, generated_reactions,
                                             metabolites_list, reactions_list, 0, [])
                                except:
                                    pass
                            else:
                                # Check for terminal elongation.
                                (elongation_match, number_of_carbon_pairs) = is_elongation(compound_,loi)[0:2]
                                if elongation_match:
                                    pathway_ID = compound_ID[:-3] + '-' + loi_ID
                                    last_reaction = pathway_ID
                                    try: 
                                        (generated_compounds, generated_reactions) = connect(loi, compound_, 'degradation',
                                                                                         number_of_carbon_pairs,
                                                                                         pathway_ID)
                                        update_lists('', [], connected_compounds, generated_compounds, generated_reactions,
                                                 metabolites_list, reactions_list, 0, [])
                                    except: 
                                        pass
                                else:
                                    # Check for unknown pattern degradation.
                                    # No need to check terminal degradation, as it will be found by terminal elongation when loi
                                    # will be the compound, and compound_ the LOI (which will be tested during this intra-layer
                                    # round).
                                    (degradation_match, number_of_repeats, loi_patterns_list,
                                     compound_patterns_list) = is_unknown_repeat(loi, compound_, all_patterns=True)
                                    if degradation_match:
                                        loi_pattern = []
                                        if loi.repeat_unit:
                                            loi_pattern = loi.repeat_unit
                                        elif compound_.repeat_unit:
                                            for (k, possible_compound_pattern) in enumerate(compound_patterns_list):
                                                use_this_pattern = True
                                                for index in possible_compound_pattern:
                                                    if index not in compound_.repeat_unit:
                                                        use_this_pattern = False
                                                        break
                                                if use_this_pattern:
                                                    loi_pattern = loi_patterns_list[k]
                                                    break
                                        if not loi_pattern:
                                            loi_pattern = loi_patterns_list[0]
                                        pathway_ID = compound_ID[:-3] + '-' + loi_ID
                                        last_reaction = pathway_ID
                                        try:
                                            (generated_compounds, generated_reactions) = connect(loi, compound_, 'repeat',
                                                                                             number_of_repeats,
                                                                                             pathway_ID, loi_pattern)
                                            update_lists('', [], connected_compounds, generated_compounds, generated_reactions,
                                                     metabolites_list, reactions_list, 0, [])
                                        except:
                                            pass
                                    else:
                                        # Check for insaturation.
                                        # No need to check saturation, as it will be found by insaturation when loi
                                        # will be the compound, and compound_ the LOI (which will be tested during this
                                        # intra-layer round).
                                        if is_insaturation(compound_, loi)[0]:
                                            last_reaction = make_association(compound_ID, loi_ID, reactions_list)
                                        else:
                                            # Check for R-group elongation.
                                            # No need to check R-group degradation, as it will be found by R-group elongation
                                            # when loi will be the compound, and compound_ the LOI (which will be tested during
                                            # this intra-layer round).
                                            if is_unknown_R_group(compound_, loi):
                                                last_reaction = make_association(compound_ID, loi_ID, reactions_list)
                #clear_output(wait=True)
        current_layer += 1
        still_unconnected = copy.deepcopy(couldnt_connect) # So that couldnt_connect.pop() do not affect still_unconnected.
        stop = (current_layer >= len(layers))
    print('\nFinished!')
    return still_unconnected

#Unknown pattern elongation to reach still unconnected lipids
def expand_unknown_pattern_elongation(metabolites_list, connected_compounds, still_unconnected, reactions_list):
    """Expand the network with elongation pathways by addition of an unknown pattern.
    
    Same layer structure as expand_elongation_and_degradation. Here, elongation by addition of an unknown pattern is the only
    type of pathway tested.
    
    Parameters
    ----------
    metabolites_list : dict
        Dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest)
    reactions_list : dict
        Dict containing all reactions of the network, with their IDs as keys
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """

    last_reaction = ''
    layers = [copy.deepcopy(connected_compounds)]
    current_layer = 0
    stop = False
    couldnt_connect = copy.deepcopy(still_unconnected)
    progress = ''
    while not stop:
        layers[current_layer] = np.unique(layers[current_layer])
        print('\nLayer ' + str(current_layer) + ':')
        # Inter-layer connections
        for (k, compound_ID) in enumerate(layers[current_layer]):
            print('\r' + len(progress)*' ', end=' ')
            progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(layers[current_layer])) + ' (' + compound_ID + ');\t'
                        + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
            print('\r' + progress, end=' ')
            compound_ = metabolites_list[compound_ID]
            # LOIs to connect with addition of copies of a pattern. Keys are the indexes of atoms in the pattern, 
            # and values are dictionnaries of number of patterns addedand associated LOI ID.
            pattern_elongation = {}
            # Check for matches.
            for loi_ID in still_unconnected:
                loi = metabolites_list[loi_ID]
                if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                    does_match = False
                    for compound_pattern in pattern_elongation:  # Start with already identified patterns.
                        (repeat_match, number_of_repeats, loi_pattern) = is_repeat(compound_, loi, compound_pattern)
                        if repeat_match:
                            if not loi.repeat_unit:
                                loi.repeat_unit = loi_pattern
                            pattern_elongation[tuple(compound_pattern)][number_of_repeats] = loi_ID
                            does_match = True
                    if not does_match:
                        (repeat_match, number_of_repeats, compound_patterns, loi_patterns) = is_unknown_repeat(compound_, loi)
                        if repeat_match:
                            pattern_elongation[tuple(compound_patterns[0])] = {number_of_repeats: loi_ID}
                            does_match = True
                    if does_match and (loi_ID in couldnt_connect):
                        couldnt_connect.remove(loi_ID)
                        connected_compounds.append(loi_ID)

            # Connect matching LOIs.
            for compound_pattern in pattern_elongation:
                reactant = compound_
                reactant_number_of_repeats = 0
                reactant_pattern = compound_pattern
                # Sort the list to create a linear pathway going through all found LOIs.
                sorted_repeats = np.sort(list(pattern_elongation[compound_pattern].keys()))
                for (rank, number_of_repeats) in enumerate(sorted_repeats):
                    product_ID = pattern_elongation[compound_pattern][number_of_repeats]
                    product=metabolites_list[product_ID]

                    product_layer = current_layer + rank + 1
                    
                    add_to_layer(product_ID, current_layer + rank + 1, layers)
                    # Create the reactions.
                    pathway_ID = reactant.ID1()[:-3] + '-' + product_ID
                    last_reaction = pathway_ID
                    (generated_compounds, generated_reactions) = connect(reactant, product, 'repeat',
                                                                        number_of_repeats-reactant_number_of_repeats,
                                                                        pathway_ID, reactant_pattern)
                    update_lists('', [], connected_compounds, generated_compounds, generated_reactions, metabolites_list,
                                 reactions_list, product_layer, layers)
                    reactant = product
                    reactant_number_of_repeats = number_of_repeats
                    # Find the product (next loop's reactant) pattern indexes.
                    reactant_pattern = is_repeat(reactant, product, reactant_pattern)[2]

        # Intra-layer connections (except for the first layer).
        if current_layer > 0:
            print('\nIntra-layer:')
            layers[current_layer] = np.unique(layers[current_layer])
            for (k, compound_ID) in enumerate(layers[current_layer]):
                print('\r' + len(progress)*' ', end=' ')
                progress = ('\rCompound ' + str(k + 1) + ' / ' + str(len(layers[current_layer])) + ' ;\t'
                            + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
                print('\r' + progress, end=' ')
                compound_ = metabolites_list[compound_ID]
                for loi_ID in layers[current_layer]:
                    loi = metabolites_list[loi_ID]
                    # Check the lipids are in the same compartment, in different pathways.
                    same_compartment = compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:])
                    same_pathway = compound_ID.endswith(loi_ID) or loi_ID.endswith(compound_ID)
                    if compound_.type=='fictive' and loi.type=='fictive':
                        same_pathway |= re.findall('^C_[0-9]+(.*)', compound_ID) == re.findall('^C_[0-9]+(.*)', loi_ID)
                    if same_compartment and not same_pathway:
                        (repeat_match, number_of_repeats, compound_patterns, loi_patterns) = is_unknown_repeat(compound_, loi)
                        if repeat_match:
                            pathway_ID = compound_ID[:-3] + '-' + loi_ID
                            last_reaction = pathway_ID
                            (generated_compounds, generated_reactions) = connect(compound_, loi,' repeat', number_of_repeats,
                                                                                 pathway_ID,
                                                                                 compound_patterns[0])
                            update_lists('', [], connected_compounds, generated_compounds, generated_reactions,
                                         metabolites_list, reactions_list, 0, [])
            #clear_output(wait=True)
        current_layer += 1
        still_unconnected = copy.deepcopy(couldnt_connect) # So that the pop() in couldnt_connect do not affect still_unconnected
        stop = (current_layer >= len(layers))
    print('\nFinished!')
    return still_unconnected

#Find the best match for unconnected LOIs (custom MCS search)
def expand_MCS_search(metabolites_list, connected_compounds, still_unconnected, reactions_list):
    """Expand the network by connecting the remaining LOIs to the connected compounds sharing the maximum overlapp.
        
    Parameters
    ----------
    metabolites_list : dict
        Dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest)
    reactions_list : dict
        Dict containing all reactions of the network, with their IDs as keys
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """
    
    last_reaction = ''
    couldnt_connect = copy.deepcopy(still_unconnected)  # Redundant if you executed the cells in the right order.
    connected_on_last_round = copy.deepcopy(connected_compounds)
    progress = ''
    current_parameters = (True, True)
    next_parameters = [(True, False), (False, True), (False, False)]
    while connected_on_last_round or next_parameters:
        if not connected_on_last_round:
            # We can not expand anymore, it is time to go to the next set of parameters
            current_parameters = next_parameters.pop(0)
            connected_on_last_round = copy.deepcopy(connected_compounds)
            print(('\nChange parameters: use_chirality=' + str(current_parameters[0]) + ' and use_bond_type='
                   + str(current_parameters[1])), end=' ')
        print('\n New round:')
        connected_on_current_round = []
        for (k, loi_ID) in enumerate(still_unconnected):
            # Find best match(es) in connected compounds.
            loi = metabolites_list[loi_ID]
            loi_mol = loi.structure 
            best_MCSs = []
            best_compounds = []
            best_non_carbons = -1
            best_MCS_size = -1
            for (n, compound_ID) in enumerate(connected_on_last_round):
                print('\r' + len(progress)*' ', end=' ')
                progress = ('\rLOI ' + str(k + 1) + ' / ' + str(len(still_unconnected)) + ' (' + loi_ID + '), compound '
                            + str(n + 1) + ' / ' + str(len(connected_on_last_round)) + ' (' + compound_ID + ') ;\t'
                            + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
                print('\r' + progress, end=' ')
                if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                    compound_ = metabolites_list[compound_ID]
                    compound_mol = compound_.structure
                    (current_MCS, current_non_carbons) = run_custom_MCS_search(compound_mol, loi_mol,
                                                                               use_chirality=current_parameters[0],
                                                                               use_bond_type=current_parameters[1])
                    if ((compound_mol.GetNumAtoms()-len(current_MCS) < THRESHOLD)
                                and (loi_mol.GetNumAtoms()-len(current_MCS) < THRESHOLD)
                                and (len(current_MCS) > MINIMAL_MATCH)):
                        if (current_non_carbons > best_non_carbons) or (current_non_carbons==best_non_carbons 
                                                                        and len(current_MCS)>best_MCS_size):
                            best_non_carbons = current_non_carbons
                            best_MCS_size = len(current_MCS)
                            best_MCSs = [current_MCS]
                            best_compounds = [compound_ID]
                        elif (current_non_carbons==best_non_carbons) and (len(current_MCS)==best_MCS_size):
                            best_MCSs.append(current_MCS)
                            best_compounds.append(compound_ID)
                        elif (current_non_carbons>= (1 - MCS_TOLERANCE) * best_non_carbons) and (len(current_MCS)>= (1 - MCS_TOLERANCE) * best_MCS_size):
                            best_MCSs.append(current_MCS)
                            best_compounds.append(compound_ID)
            # Equivalent to intra-layer search: keep matches the LOIs connected on current round that have an at least
            # as good MCS. Only performed if an MCS was found (ie only if the compound can be connected)
            if best_MCSs:
                for (n, compound_ID) in enumerate(connected_on_current_round):
                    print('\r' + len(progress)*' ', end=' ')
                    progress = ('\rLOI ' + str(k + 1) + ' / ' + str(len(still_unconnected)) + ' (' + loi_ID + '), intra-layer '
                                + str(n + 1) + ' / ' + str(len(connected_on_current_round)) + ' (' + compound_ID + ') ;\t'
                                + str(len(reactions_list)) + ' reactions added (last: ' + last_reaction + ')')
                    print('\r' + progress, end=' ')
                    if compound_ID.endswith(loi_ID[-COMPARTMENT_SUFFIX:]):
                        compound_ = metabolites_list[compound_ID]
                        compound_mol = compound_.structure
                        (current_MCS, current_non_carbons) = run_custom_MCS_search(compound_mol, loi_mol,
                                                                                   use_chirality=current_parameters[0],
                                                                                   use_bond_type=current_parameters[1])
                        if ((compound_mol.GetNumAtoms()-len(current_MCS) < THRESHOLD)
                                    and (loi_mol.GetNumAtoms()-len(current_MCS) < THRESHOLD)
                                    and (len(current_MCS) > MINIMAL_MATCH)):
                            better_MCS = (current_non_carbons > best_non_carbons) or (current_non_carbons==best_non_carbons
                                                                                      and len(current_MCS)>best_MCS_size)
                            equivalent_MCS = (current_non_carbons==best_non_carbons) and (len(current_MCS)==best_MCS_size)
                            within_tolerance_MCS = (current_non_carbons>= (1 - MCS_TOLERANCE) * best_non_carbons) and (len(current_MCS)>= (1 - MCS_TOLERANCE) * best_MCS_size)
                            if better_MCS or equivalent_MCS or within_tolerance_MCS:
                                best_MCSs.append(current_MCS)
                                best_compounds.append(compound_ID)
            # Connect the best LOIs.
            for (k, current_MCS) in enumerate(best_MCSs):
                last_reaction = make_association(best_compounds[k], loi_ID, reactions_list, couldnt_connect,
                                                 connected_compounds, connected_on_current_round)
        # Refresh connected and unconnected lists.
        still_unconnected = copy.deepcopy(couldnt_connect)
        # Search elongation and degradation pathway from newly connected LOIs.
        print('\n Search elongation and degradation pathway from newly connected LOIs:')
        connected_on_current_round_extended = copy.deepcopy(connected_on_current_round)
        still_unconnected = expand_elongation_and_degradation(metabolites_list, connected_on_current_round_extended,
                                                              still_unconnected, reactions_list)
        print('Search unknown pattern elongation pathway from newly connected LOIs:')
        still_unconnected = expand_unknown_pattern_elongation(metabolites_list, connected_on_current_round_extended,
                                                              still_unconnected, reactions_list)
        for connected_LOI_ID in connected_on_current_round_extended:
            if connected_LOI_ID in couldnt_connect:
                connected_compounds.append(connected_LOI_ID)
                couldnt_connect.remove(connected_LOI_ID)
        connected_on_last_round = connected_on_current_round_extended
        #clear_output(wait=True)
    print('\nFinished!')
    return still_unconnected

#GRAPH CREATION FOR CYTOSCAPE REPRESENTATION
def generate_graph(metabolites_list, connected_compounds, reactions_list, filename):
    """Generate a graphml representation of the network.
    
    Parameters
    ----------
    metabolites_list : dict
        dict of FakeCompounds objects, with their ID as key.
    connected_compounds : list of str
        ID of the metabolites present in the network.
    reactions_list : dict
        dict of FakeReactions object, representing the reactions present inside the network. Their ID are used as keys.
    filename : str
        output graphml representation file.
        
    Returns
    -------
    expansion_graph : networkx Graph object
        graph describing the network. Reactions and species are nodes, and edges link a reaction to its reactants and products.
    """

    expansion_graph = nx.Graph()
    expansion_graph.add_node('origin')
    all_nodes=[]
    all_edges=[]
    for compound_ID in connected_compounds:
        compound_ = metabolites_list[compound_ID]
        all_nodes.append((compound_ID, compound_.to_dict()))
        if compound_.type == 'in_original_network':
            all_edges.append((compound_ID, 'origin'))    
    for reaction_ in list(reactions_list.values()):
        all_nodes.append((reaction_.ID, {'style': 'reaction'}))
        for substrate in reaction_.Substrate():
            all_edges.append((reaction_.ID, substrate[2]))
        for product in reaction_.Product():
            all_edges.append((product[2], reaction_.ID))
    expansion_graph.add_nodes_from(all_nodes)
    expansion_graph.add_edges_from(all_edges)
    nx.write_graphml(expansion_graph, os.path.join(IMAGES_FOLDER,filename))
    return expansion_graph

#TRANSFORM ASSOCIATION NETWORK INTO A METABOLIC NETWORK (MASS BALANCING)
#Seach for a match of a given structure
def create_star_compound(compound, R_group_index, metabolites_list, compartment_suffix):
    """Return the ID of the star compound (compound which formula is only 'R') substituted at given position of given compound.
    
    Search for the star compound in the right compartment, then in the cytosol, then in other compartments.
    Create it in the right compartment if it was found nowhere. The star compound will have the same label as the R position.
    
    Parameters
    ----------
    compound : FakeCompound object
    R_group_index : int
        index of the 'R' atom to be substituted (the one corresponding to the star compound)
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
    compartment_suffix : str
        Suffix of the compartment in which the compund should be created (e.g '_cy')
        
    Returns
    -------
    star_compound_ID : str
        ID of the found or created compound.
    """
    
    label = compound.R_group_labels[R_group_index]
    if label  == -1:
        # -1 is the code for unknown label. Then we'll have to assign a new unused label to the compound.
        negative_labels = re.findall('Cstar(\-[0-9]+)\_', str(metabolites_list.keys()))
        if negative_labels:
            label = min([int(x) for x in negative_labels])-1
        else:
            label = -2
        compound.R_group_labels[R_group_index] = label
            
    star_ID = 'Cstar' + str(label)
    star_compound_ID = star_ID + compartment_suffix
    if star_compound_ID in metabolites_list:
        return star_compound_ID
    if (star_ID + CYTOSOL_SUFFIX) in metabolites_list:
        return (star_ID + CYTOSOL_SUFFIX)
    in_other_comparments = re.findall (star_ID + '_[a-z]+', str(metabolites_list.keys()))
    if in_other_comparments:
        return in_other_comparments[0]
    # The compund does not exist, create it.
    star_compound_ID = star_ID + compartment_suffix
    metabolites_list[star_compound_ID] = FakeCompound(star_compound_ID, Chem.MolFromSmiles('*'))
    return star_compound_ID

def is_in_metabolites(structure, metabolites_by_size, metabolites_list, in_compartment='.', use_chirality=True,
                      use_bond_type=True):
    """Look for a given structure in a given metabolites list, and return the ID if found.
    
    Parameters
    ----------
    structure : rdkit Mol object
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
    in_compartment : str
        regular expression identifying the compartment(s) to search. 
        Defaults to '.', meaning every compartment will be searched.
    use_chirality : bool
        If False, a compound is considered a match even if the chirality or stereochemistry do not match. Defaults to True.
    use_bond_type : bool
        If False, a compound is comsidered a match even if the bond type (single, double, etc.) do not match. Defaults to True.
        
    Returns
    -------
    compound_ID : str
        ID of the first matching compound encountered. '' if no matching compound were found.
    """
    
    size = structure.GetNumAtoms()
    matching_IDs = []
    if size in metabolites_by_size:
        for compound_ID in metabolites_by_size[size]:
            if re.findall(in_compartment, compound_ID):
                compound_mol = metabolites_list[compound_ID].structure
                if use_bond_type and use_chirality:
                    if compound_mol.HasSubstructMatch(structure, useChirality=True):
                        return compound_ID
                elif (atom(Chem.rdMolDescriptors.CalcMolFormula(structure))
                      == atom(Chem.rdMolDescriptors.CalcMolFormula(compound_mol))):
                    # Because use_chirality or use_bond_type is False, we may have multiple matches.
                    # We therefore have to find them all and then keep only the best one(s).
                    (best_mapping, best_non_carbons) = run_custom_MCS_search(structure, compound_mol,
                                                                             use_chirality=use_chirality,
                                                                             use_bond_type=use_bond_type)
                    if len(best_mapping) == size:
                        matching_IDs.append((compound_ID, best_mapping))
                        
    if len(matching_IDs) == 1:
        return matching_IDs[0][0]
    elif matching_IDs:
        # Remove duplicates in different compartments.
        new_matching_IDs = []
        for (index, (compound_ID, mcs)) in enumerate(matching_IDs):
            core_ID = compound_ID[:-COMPARTMENT_SUFFIX]
            keep = True
            for (other_ID, other_mcs) in matching_IDs[index+1:]:
                if other_ID.startswith(core_ID):
                    keep = False
            if keep:
                new_matching_IDs.append((compound_ID, mcs))
        matching_IDs = new_matching_IDs
            
        # Look for the best matching compound found.
        best_matches = []
        best_chiral_mismatches = float('Inf')
        best_bond_type_mismatches = float('Inf')
        best_stereochemistry_mismatches = float('Inf')
        for (compound_ID, mcs) in matching_IDs:
            inverted_mcs = dict(zip(mcs.values(),mcs.keys()))
            compound_mol = metabolites_list[compound_ID].structure
            chiral_mismatches = 0
            bond_type_mismatches = 0
            stereochemistry_mismatches = 0
            if not use_chirality:
                # Count the number of chirality mismatches.
                for (chiral_center_index_in_structure, tag) in Chem.FindMolChiralCenters(structure):
                    if chiral_center_index_in_structure in mcs:
                        chiral_center_in_structure = structure.GetAtomWithIdx(chiral_center_index_in_structure)
                        chiral_center_in_compound = compound_mol.GetAtomWithIdx(mcs[chiral_center_index_in_structure])
                        # Check the match in both order, so that a undefined chirality in one molecule counts as
                        # "half a mismatch" if the other one is defined.
                        mismatch = not respects_chirality(chiral_center_in_structure, chiral_center_in_compound, mcs)
                        mismatch += not respects_chirality(chiral_center_in_compound, chiral_center_in_structure, inverted_mcs)
                        mismatch /= 2.0
                        chiral_mismatches += mismatch
            if not use_bond_type:
                # Count the number of bond type  and stereochemistry mismatches.
                for bond_in_structure in structure.GetBonds():
                    begin_index = bond_in_structure.GetBeginAtomIdx()
                    end_index = bond_in_structure.GetEndAtomIdx()
                    if (begin_index in mcs) and (end_index in mcs):
                        bond_in_compound = compound_mol.GetBondBetweenAtoms(mcs[begin_index], mcs[end_index])
                        bond_type_mismatches += (bond_in_structure.GetBondType() != bond_in_compound.GetBondType())
                        mismatch = (bond_in_structure.GetStereo() != bond_in_compound.GetStereo())
                        if ((bond_in_structure.GetStereo() == Chem.BondStereo.STEREONONE)
                            != (bond_in_compound.GetStereo() == Chem.BondStereo.STEREONONE)):
                            # If one is undefined and the other one is not, this is half a mismatch
                            mismatch /= 2.0
                        stereochemistry_mismatches += mismatch
            # Compare to the current best match. bond_type_mismatches is the least important, as we know insaturation of a
            # bond can happen.
            if (chiral_mismatches, stereochemistry_mismatches, bond_type_mismatches) < (best_chiral_mismatches,
                                                                                        best_stereochemistry_mismatches,
                                                                                        best_bond_type_mismatches):
                best_matches = [compound_ID]
                best_chiral_mismatches = chiral_mismatches
                best_stereochemistry_mismatches = stereochemistry_mismatches
                best_bond_type_mismatches = bond_type_mismatches
            elif (chiral_mismatches, stereochemistry_mismatches, bond_type_mismatches) == (best_chiral_mismatches,
                                                                                         best_stereochemistry_mismatches,
                                                                                         best_bond_type_mismatches):
                best_matches.append(compound_ID)
                
        #if len(best_matches) != 1:
        #    print(best_matches)
        #    display(Draw.MolsToGridImage([metabolites_list[id].structure for id in best_matches]))
        #    display(Draw.MolToImage(structure))
        #    raise Exception("Multiple compounds found. No tie-breaker able to choose one of them has been implemented yet.")
        #else:
        #    return best_matches[0]
        return best_matches[0]

    return ''  # When no one has been found

def find_match_online(query_SMILES, similarity_search=True):
    """Search online databases (pubchem or KEGG) for a structure matching query_SMILES.
    
    Return the ID and the Mol object corresponding to the best match.
    
    Parameters
    ----------
    query_SMILES : str
    similarity_search : bool
        If False, only exact match will be accepted. Defaults to True.
    
    Returns
    -------
    result_mol : rdkit Mol object
    result_id : str
        ID of the entry, in the form: 'Source:ID_in_that_database'
    similarity_score : float
        Similarity score between 0 and 1 (exact match). This score comes from the online search tool.
    """
    
    # PubChem search
    if not '*' in query_SMILES:
        pubchem_results = pcp.get_compounds(query_SMILES, 'smiles')
        if pubchem_results[0].cid is not None:
            result_inchi = str(pubchem_results[0].inchi)
            result_id = 'C_pubchem:' + str(pubchem_results[0].cid)
            return(Chem.MolFromInchi(result_inchi), result_id, 1.0)          
        
    # KEGG search (using SIMCOMP REST API).
    KEGG_results = ''
    if '*' in query_SMILES:
        # Need to use molfile search (in order to consider '*' as 'R' and not as the wildcard symbol for any atom).
        structure = Chem.MolFromSmiles(query_SMILES)
        if structure is not None:
            Chem.MolToMolFile(structure,'tmp.mol')
            KEGG_results = getHtml('http://rest.genome.jp/simcomp/', TIMEOUT, file_data=['molfile','tmp.mol'])
    else:
        # No absolute need to use molfile, so we will avoid building the molecule and use directly the SMILES.
        KEGG_results = getHtml('http://rest.genome.jp/simcomp/', TIMEOUT, additional_data={'smiles': query_SMILES})
        try:
            KEGG_results = KEGG_results.decode('utf-8')
        except:
            pass
    KEGG_identity = re.findall('(.*)\t1.0+\n', KEGG_results)
    if KEGG_identity:
        return(generate_molecule(KEGG_identity[0])[1], 'C_KEGG:' + KEGG_identity[0], 1.0)
    if similarity_search:
        # Similarity search.
        KEGG_similarity = re.findall('.*\t[0-9\.]+\n', KEGG_results)
        if KEGG_similarity:
            KEGG_similarity = KEGG_similarity[0].split('\t')
            result_id = 'C_KEGG:' + KEGG_similarity[0]
            return(generate_molecule(KEGG_similarity[0])[1], result_id, float(KEGG_similarity[1][:-1]))
    return(None, '', 0)
    
def find_corresponding_metabolite(structure_SMILES, metabolites_by_size, metabolites_list, in_compartment='',
                                  alternative_SMILES='', online_search=True, similarity_search=True):
    """Return the ID of a metabolite with given structure.
    
    Try to find the metabolite matching the input SMILES representation, in the given metabolites_list and in the given
    compartment, with conserved chirality and bond types. If it doesn't exist, try to find it in other compartments.
    If a match could not be found, repeat the process without the chirality constraint, then again without the bond type 
    constraint.
    If no match can be found in metabolites_list, get the best match from online databases and add it to metabolites_list.
    
    Parameters
    ----------
    structure_SMILES : str
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
    in_compartment : str
        Suffix of the compartment to search. Defaults to '', which means the match can be in any compartment.
    alternative_SMILES : str
        Alternative structure to search in metabolites_list before trying to find a match online.
        Typically the same as structure with an additional oxygen. Defaults to None.
    online_search : bool
        If False, no attempt to find a match online will be made. Defaults to True
    similarity_search : bool
        If False, only exact match will be accepted. Defaults to True.
        
    Returns
    -------
    found_id : str
        ID of found FakeCompound.
    similarity_score : float
        2.0 if the compound was found in the network, 1.0 if a perfect match was found online, or a similarity score between
        0.0 and 1.0 if a similarity search was performed.

    Note
    ----
    If the compound was found from online databases, metabolites_list and metabolites_by_size are modified (dict are mutable)
    to take its addition into account.
    """
    
    # Regular expressions for searching given compartment, cytosol, and other compartments.
    if not in_compartment:
        compartment_regex = '.'
    else:
        compartment_regex = in_compartment + '$'
    cytosol_regex = CYTOSOL_SUFFIX + '$'
    everywhere_else_regex = '^(?!.*' + compartment_regex + '|.*' + cytosol_regex + ')'
        
    structure = Chem.MolFromSmiles(structure_SMILES)
    if alternative_SMILES:
        alternative_structure = Chem.MolFromSmiles(alternative_SMILES)
    else:
        alternative_structure = None
    if structure is None:
        # As structure_SMILES is usually not the representation of a molecule, but the representation of a molecular fragment,
        # it might not be possible to build a valid molecule from it.
        # This notably happen when the molecular fragment is an aromatic ring. Cutting the bond linking the ring to the rest of
        # the original compound might have produced a structure that is not a valid aromatic ring anymore (it would be necessary
        # to change some bond types, move the double bonds, change an O- into a double bonded O...).
        # In those case, only a similarity search in online databases can give a result, therefore we skip the matbolites_list
        # search.
        found_id = ''
    else:
        params = [(True, True), (False, True), (False, False)]
        # 1. With chirality and bond type constraints.
        # 2. Without chirality constraint but with bond type constraint.
        # 3. Without Chirality nor bond type constraints.
        for set_of_params in params:
            # Search in the right compartment.
            found_id = is_in_metabolites(structure, metabolites_by_size, metabolites_list, in_compartment=compartment_regex,
                                         use_chirality=set_of_params[0], use_bond_type=set_of_params[1])
            if not found_id:
                # Search in the cytosol.
                found_id = is_in_metabolites(structure, metabolites_by_size, metabolites_list,
                                             in_compartment=cytosol_regex, use_chirality=set_of_params[0],
                                             use_bond_type=set_of_params[1])
            if not found_id:
                # Search everywhere else.
                found_id = is_in_metabolites(structure, metabolites_by_size, metabolites_list,
                                             in_compartment=everywhere_else_regex, use_chirality=set_of_params[0],
                                             use_bond_type=set_of_params[1])
            if (not found_id) and (alternative_structure is not None):
                found_id = is_in_metabolites(alternative_structure, metabolites_by_size, metabolites_list,
                                             in_compartment=compartment_regex, use_chirality=set_of_params[0],
                                             use_bond_type=set_of_params[1])
                if not found_id:
                    found_id = is_in_metabolites(alternative_structure, metabolites_by_size, metabolites_list,
                                                 in_compartment=cytosol_regex, use_chirality=set_of_params[0],
                                                 use_bond_type=set_of_params[1])
                if not found_id:
                    found_id = is_in_metabolites(alternative_structure, metabolites_by_size, metabolites_list,
                                                 in_compartment=everywhere_else_regex, use_chirality=set_of_params[0],
                                                 use_bond_type=set_of_params[1])
            if found_id:
                return (found_id, 2.0)
            
    # Online search.
    if online_search and not found_id:
        (found_molecule, found_id, similarity_score) = find_match_online(structure_SMILES, similarity_search=similarity_search)
        if (found_molecule is None) and (alternative_SMILES):
            (found_molecule, found_id, similarity_score) = find_match_online(alternative_SMILES,
                                                                             similarity_search=similarity_search)
        if found_molecule is not None:
            # Check the molecule does not already exist in metabolites_list.
            # Search in the right compartment.
            existing_id = is_in_metabolites(found_molecule, metabolites_by_size, metabolites_list,
                                            in_compartment=compartment_regex, use_chirality=True, use_bond_type=True)
            if not existing_id:
                # Search in the cytosol.
                existing_id = is_in_metabolites(found_molecule, metabolites_by_size, metabolites_list,
                                                in_compartment=cytosol_regex, use_chirality=True, use_bond_type=True)
            if not existing_id:
                # Search everywhere else.
                existing_id = is_in_metabolites(found_molecule, metabolites_by_size, metabolites_list,
                                                in_compartment=everywhere_else_regex, use_chirality=True, use_bond_type=True)
            if existing_id:
                return (existing_id, similarity_score)
            else:
                found_id += in_compartment
                if found_id not in metabolites_list:                
                    metabolites_list[found_id] = FakeCompound(found_id, found_molecule, type='online')
                    if found_molecule.GetNumAtoms() in metabolites_by_size:
                        if found_id not in metabolites_by_size[found_molecule.GetNumAtoms()]:
                            metabolites_by_size[found_molecule.GetNumAtoms()].append(found_id)
                    else:
                        metabolites_by_size[found_molecule.GetNumAtoms()] = [found_id]
        return (found_id, similarity_score)
    return ('', 0)

#Identify the list of substrates and products
def unmapped_group(mol, mapped, init):
    """Return the indexes of all atom in the unmapped group.
    
    When transforming associations to reactions, given a list of index of atoms within a group that is not in the MCS of
    the reactant and the product, find all the indexes of the group and return it.
    
    Parameters
    ----------
    mol : rdkit Mol object
    mapped : list of ints
        Indexes of the atoms in the MCS.
    init : list of ints
        Indexes of the initial identified atoms of the group.
        
    Returns
    -------
    R_group : list of ints
        Indexes of all atoms in the group.
    """
    
    R_group = copy.deepcopy(init)
    not_tested = copy.deepcopy(init)
    while not_tested:
        test_atom = mol.GetAtomWithIdx(not_tested.pop(0))
        for neighbor in test_atom.GetNeighbors():
            neighbor_index = neighbor.GetIdx()
            if neighbor_index not in R_group and neighbor_index not in mapped:
                not_tested.append(neighbor_index)
                R_group.append(neighbor_index)
    return R_group

def set_label_to_added_compound(reactant, R_group, R_id, metabolites_list):
    """Set an R-group label to a given compound corresponding to a given substructure of given reactant.
    
    The assigned R-group label will be the one of the reactant. If the given compound already has a label assigned,
    duplicate the compound to assign the right label. returns the ID of the labelled compound.
    
    Parameters
    ----------
    reactant : FakeCompound object
        Reactant admitting the compound as a substructure.
    R_group : list of ints
        Indexes of the atoms of reactant.structure that have been used to find the compound.
    R_id : str
        ID of the compound. This is the result of find_corresponding_metabolite on reactant's R_group.
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
        
    Returns
    -------
    labelled_ID : str
        ID of the labelled compound. Either R_id or its duplicate compound.
    """
    
    # Find the index of the R group.
    R_index = -1
    k = 0
    while (R_index == -1) and (k < len(R_group)):
        if R_group[k] in reactant.R_group_labels:
            R_index = R_group[k]
        k += 1
    # Assign its label.
    label_to_assign = reactant.R_group_labels[R_index]
    compound_labels = metabolites_list[R_id].R_group_labels
    compound_R_index = list(compound_labels.keys())[0]
    if compound_labels[compound_R_index] == -1:
        compound_labels[compound_R_index] = label_to_assign
        return R_id
    else:
        labelled_ID = R_id[:-COMPARTMENT_SUFFIX] + 'relabelled' + str(label_to_assign) + R_id[-COMPARTMENT_SUFFIX:]
        if labelled_ID not in metabolites_list:
            metabolites_list[labelled_ID] = copy.deepcopy(metabolites_list[R_id])
            metabolites_list[labelled_ID].set_ID(labelled_ID)
    return labelled_ID
   
def added_or_substituted(reactant, product, reactant_atom, product_atom, already_added, best_mapping, metabolites_by_size,
                         metabolites_list, compartment, online_search=True, similarity_search=False, compare_similarity_to=0,
                         ex_return=(), back_count=0):
    """Find which compounds are added, degraded or substituted at one position of a given reactant to obtain a given product.
    
    Given an atom of a reactant molecule and the corresponding atom in a product molecule, find the additions and substitutions
    happening during the reaction at this position. Then return the IDs of the compounds to be added to each side of the
    reaction. A common substructure (mapping) of the two molecules must be given. It allows to determine the structures
    connected to the given position and that are outside of the common substructure. Those structures are then identified
    thanks to find_corresponding_metabolite(). If the structure can't be identified, try to reduce the common substructure
    (ie increase the searched structure) and repeat the process.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
    reactant_atom : rdkit Atom object
        An atom of reactant_mol.
    product_atom : rdkit Atom object
        An atom of product_mol.
    already_added : list of list of ints
        Indexes of atoms of each molecule that have already been considered during the mass balance process of the reaction.
        They are therefore atoms that do not need to be considered.
    best_mapping : dict
        Mapping of a subset of reactant_mol's atoms' indexes to a subset of product_mol's atoms' indexes.
        This represents the common substructure of reactant_mol and product_mol, used to infer what has to be added or removed.
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
    compartment : str
        Suffix of the compartment in which the reaction happens.
    online_search : bool
        If False, no attempt to find a match online will be made. Defaults to True
    similarity_search : bool
        If False, only exact match will be accepted. Defaults to True.
    compare_similarity_to : int
        If a similarity search has to be performed, we reduce the common substructure and repeat the process. To keep only
        the best of hte two results, we keep track of the similarity score obtained, and pass it as parameter for the new
        call to the method. If the new call can't find a better similarity than compare_similarity_to, it will return the
        previous results. Defaults to 0, which means no previous result has yet been found.
    ex_return : tuple
        If as explained above we have to make a child method call, the current return will be passed to the child as parameter
        in order for the child to be able to return it if needed. ex_return represents the parent's result. Defaults to (),
        which means there is no parent result yet.
    back_count : int
        If as explained above we have to make a child method call, count the "depth" of this child call, so that we stop going
        backwards if a maximum number of iterations has been reached.
        
    Returns
    -------
    to_add : list of lists of str
        list of IDs of compounds to be added to each side of the reaction to mass balance it (with regards to this atom
        position only). The first list is the list of compounds infered from reactant_mol (and therefore to be added on the
        product's side of the equation).
    new_already_added : list of list of ints
        Updated value of already_added, as new substructures have been considered.
    success : bool
        True if each substructure to add, degrade or substitute has been successfully identified. False else.
    """
    
    reactant_mol = reactant.structure
    product_mol = product.structure
    to_add=[[],[]]
    new_already_added = copy.deepcopy(already_added)
    go_backwards = False  # Indicates if we need to reduce the common substructure and repeat the process.
    similarity = 0  # Score increased by 2 for each substructure found in metabolites_list, 1 for each found online,
    # and between 0 and 1 if a similarity search has to be performed. This is the score to compare to compare_similarity_to.
    
    for reactant_neighbor in reactant_atom.GetNeighbors():
        if (reactant_neighbor.GetIdx() not in new_already_added[0]) and (reactant_neighbor.GetIdx() not in best_mapping):
            # Identify the group  containing reactant_neighbor.
            R_group = unmapped_group(reactant_mol, best_mapping.keys(), [reactant_neighbor.GetIdx()])
            R_molecule = Chem.MolFragmentToSmiles(reactant_mol, R_group, isomericSmiles=True)
            # Check if the structure corresponds to a 'star' compoud (one with just 'R' as formula)
            if re.findall('^\[[\*R][0-9]*\]$', R_molecule):
                R_id = create_star_compound(reactant, reactant_neighbor.GetIdx(), metabolites_list, compartment)
                similarity_score = 2.0
            else:
                # Try to find a match to the structure
                if reactant_atom.GetSymbol()=='O':
                    # As oxygens can be mass balanced by addition of water, we can allow the extension of the structure
                    # to the 'O' linking it to the rest of the molecule.
                    R_molecule_with_O = Chem.MolFragmentToSmiles(reactant_mol, R_group + [reactant_atom.GetIdx()],
                                                                 isomericSmiles=True)
                    (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                             in_compartment=compartment,
                                                                             alternative_SMILES=R_molecule_with_O,
                                                                             online_search=online_search,
                                                                             similarity_search=similarity_search)
                else:
                    (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                             in_compartment=compartment,
                                                                             online_search=online_search,
                                                                             similarity_search=similarity_search)
            if not R_id:
                go_backwards = True
                break
            elif ('*' in R_molecule) and ('*' in metabolites_list[R_id].get_SMILES()):
                # Assign its label.
                set_label_to_added_compound(reactant, R_group, R_id, metabolites_list)
            if similarity_score < 1:
                # The compound has been found by a similarity search. As it is not exactly equal to the searched structure,
                # we may have to "mass balance" it again (ie add the missing pieces to the other side of the equation).
                R_structure = Chem.MolFromSmiles(R_molecule)
                if R_structure is not None:
                    R_compound = FakeCompound('', R_structure)
                    difference_with_R_molecule = association_to_compounds_list(metabolites_list[R_id], R_compound,
                                                                               metabolites_by_size, metabolites_list)
                    to_add[0] += difference_with_R_molecule[0]
                    to_add[1] += difference_with_R_molecule[1]
                else:
                    # As the molecule can not be created, we can only make sure the similarity search result is
                    # mass balance-able in regard with the query SMILES. 
                    # Count the atoms other than H and O  in each SMILES and keep the result only if the counts are equal.
                    R_atoms = re.findall('[A-Z]', R_molecule.upper())
                    R_atoms, R_counts = np.unique(R_atoms, return_counts=True)
                    R_atom_counts = dict(zip(R_atoms, R_counts))
                    
                    simil_SMILES = metabolites_list[R_id].get_SMILES(with_Hs=False)
                    simil_atoms = re.findall('[A-Z]', simil_SMILES.upper())
                    simil_atoms, simil_counts = np.unique(simil_atoms, return_counts=True)
                    simil_atom_counts = dict(zip(simil_atoms, simil_counts))
                    
                    counts_equal = len(re.findall('\*', R_molecule)) == len(re.findall('\*', simil_SMILES))
                    for element in np.unique(np.concatenate((R_atoms, simil_atoms))):
                        if element not in 'OH':
                            if (element not in R_atoms) or (element not in simil_atoms):
                                counts_equal = False
                            else:
                                counts_equal &= R_atom_counts[element] == simil_atom_counts[element]
                    if not counts_equal:
                        go_backwards = True
                        break
        
            similarity += similarity_score
            to_add[0].append(R_id)
            new_already_added[0] += R_group
            
    if not go_backwards:  # If we already have an incomplete result, no need to check the product.
        for product_neighbor in product_atom.GetNeighbors():
            if product_neighbor.GetIdx() not in new_already_added[1] and product_neighbor.GetIdx() not in best_mapping.values():
                R_group = unmapped_group(product_mol, best_mapping.values(), [product_neighbor.GetIdx()])
                R_molecule = Chem.MolFragmentToSmiles(product_mol, R_group, isomericSmiles=True)
                # Check if the structure corresponds to a 'star' compoud (one with just 'R' as formula)
                if re.findall('^\[[\*R][0-9]*\]$', R_molecule):
                    R_id = create_star_compound(product, product_neighbor.GetIdx(), metabolites_list, compartment)
                    similarity_score = 2.0
                else:
                    # Try to find a match to the structure
                    if product_atom.GetSymbol()=='O':
                        R_molecule_with_O = Chem.MolFragmentToSmiles(product_mol, R_group + [product_atom.GetIdx()],
                                                                     isomericSmiles=True)
                        (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                                 in_compartment=compartment,
                                                                                 alternative_SMILES=R_molecule_with_O,
                                                                                 online_search=online_search,
                                                                                 similarity_search=similarity_search)
                    else:
                        (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                                 in_compartment=compartment,
                                                                                 online_search=online_search,
                                                                                 similarity_search=similarity_search)
                if not R_id:
                    go_backwards = True
                    break
                elif ('*' in R_molecule) and ('*' in metabolites_list[R_id].get_SMILES()):
                    # Assign its label.
                    set_label_to_added_compound(product, R_group, R_id, metabolites_list)
                if similarity_score < 1:
                    R_structure = Chem.MolFromSmiles(R_molecule)
                    if R_structure is not None:
                        R_compound = FakeCompound('', R_structure)
                        difference_with_R_molecule = association_to_compounds_list(metabolites_list[R_id], R_compound,
                                                                                   metabolites_by_size, metabolites_list)
                        to_add[0] += difference_with_R_molecule[1]
                        to_add[1] += difference_with_R_molecule[0]
                    else:
                        # As the molecule can not be created, we can only make sure the similarity search result is
                        # mass balance-able in regard with the query SMILES. 
                        # Count the atoms other than H and O  in each SMILES and keep the result only if the counts are equal.
                        R_atoms = re.findall('[A-Z]', R_molecule.upper())
                        R_atoms, R_counts = np.unique(R_atoms, return_counts=True)
                        R_atom_counts = dict(zip(R_atoms, R_counts))

                        simil_SMILES = metabolites_list[R_id].get_SMILES(with_Hs=False)
                        simil_atoms = re.findall('[A-Z]', simil_SMILES.upper())
                        simil_atoms, simil_counts = np.unique(simil_atoms, return_counts=True)
                        simil_atom_counts = dict(zip(simil_atoms, simil_counts))

                        counts_equal = len(re.findall('\*', R_molecule)) == len(re.findall('\*', simil_SMILES))
                        for element in np.unique(np.concatenate((R_atoms, simil_atoms))):
                            if element not in 'OH':
                                if (element not in R_atoms) or (element not in simil_atoms):
                                    counts_equal = False
                                else:
                                    counts_equal &= R_atom_counts[element] == simil_atom_counts[element]
                        if not counts_equal:
                            go_backwards = True
                            break
                
                similarity += similarity_score
                to_add[1].append(R_id)
                new_already_added[1] += R_group
    
    # If we are a child call, and the parent call's similarity score was better, we return the parent's result
    if (compare_similarity_to > similarity) and (not go_backwards):
        return ex_return
        
    if go_backwards or similarity_search:
        # We can go backwards only if we are on a linear branch (reactant_atom and product_atom have exactly one neighbor
        # inside the mapping and one outside).
        # If one of them has more than one neighbor in the mapping, going backwards would probably cut the mapping in two
        # unconnected parts. So we don't allow it
        # If one of them has more than one neighbor outside the mapping, we will transform what previously was two R-groups
        # into an only one. It makes comparision of the two results complicated, we prefer not to allow it.
        neighbors_lists = [[],[],[],[]]
        # This list contains the neighbors of reactant_atom in mapping, the neighbors of reactant_atom neighbors outside 
        # the mapping, then same for product_atom's neighbors.
        for neighbor in reactant_atom.GetNeighbors():
            if neighbor.GetIdx() in best_mapping:
                neighbors_lists[0].append(neighbor)
            else:
                neighbors_lists[1].append(neighbor)
        for neighbor in product_atom.GetNeighbors():
            if neighbor.GetIdx() in best_mapping.values():
                neighbors_lists[2].append(neighbor)
            else:
                neighbors_lists[3].append(neighbor)
        if all([len(x)==1 for x in neighbors_lists]) and (back_count < MAX_BACK_COUNT):
            new_best_mapping = copy.deepcopy(best_mapping)
            new_best_mapping.pop(reactant_atom.GetIdx())
            return added_or_substituted(reactant, product, neighbors_lists[0][0], neighbors_lists[2][0], already_added,
                                        new_best_mapping, metabolites_by_size, metabolites_list, compartment,
                                        online_search=online_search, similarity_search=similarity_search,
                                        compare_similarity_to=similarity, ex_return=(to_add, new_already_added, True),
                                        back_count=back_count+1)
        elif go_backwards:
            # Impossible to go backwards (ie reduce the common substructure), even though it would be needed
            # because not all the structures have been successfully identified.
            return([[],[]],[[],[]], False)
        
    return (to_add, new_already_added, True)

def association_to_compounds_list(reactant, product, metabolites_by_size, metabolites_list):
    """Find the compounds to add to an association in order to create a mass balanced reaction.
    
    Perform an MCS search on reactant and product. Everything not in the MCS has to be added to the other side of the reaction.
    This will be done by calling added_or_substituted on every position in the MCS. The R-groups ('*' in the SMILES replaced by
    an R-group) are treated independently.
    
    Parameters
    ----------
    reactant : FakeCompound object
    product : FakeCompound object
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    metabolites_list : dict
        FakeCompounds objects with their ID as key.
        
    Returns
    -------
    to_add_to_substrates : list of str
        Ids of the compound to add to reactant's side of the equation.
    to_add_to_products : list of str
        Ids of the compound to add to product's side of the equation.
    """

    # Because we are interested in mass balance, the only criteria for the MCS search is atom type.
    # Chirality and bond type constraints are not taken into account.
    compartment = reactant.ID1()[-COMPARTMENT_SUFFIX:]
    if re.findall('[R\*]', Chem.MolToSmiles(product.structure)):
        # Invert the order in order for '*' to be considered as the SMARTS wildcard symbol.
        tmp = product
        product = reactant
        reactant = tmp
        order_inverted = True
    else:
        order_inverted = False
    reactant_mol = reactant.structure
    product_mol = product.structure
    (best_mapping, best_non_carbons1) = run_custom_MCS_search(reactant_mol, product_mol, use_chirality=False)

    # Find the added compounds.
    to_add = [[],[]]
    already_added = [[],[]]
    for index in best_mapping:
        reactant_atom = reactant_mol.GetAtomWithIdx(index)
        product_atom = product_mol.GetAtomWithIdx(best_mapping[index])
        if index not in already_added[0]:
            # Find '*'s replaced by R-groups.
            if (reactant_atom.GetSymbol()[0] in 'R*') and (product_atom.GetSymbol()[0] not in 'R*'):
                # Add the star compound
                to_add[0].append(create_star_compound(reactant, index, metabolites_list, compartment))
                # Add the group replacing the star
                R_group = unmapped_group(product_mol, best_mapping.values(), [best_mapping[index]])
                R_molecule = Chem.MolFragmentToSmiles(product_mol, R_group, isomericSmiles=True)
                (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                         in_compartment=compartment)
                to_add[1].append(R_id)
                already_added[1] += R_group
            elif (reactant_atom.GetSymbol()[0] not in 'R*') and (product_atom.GetSymbol()[0] in 'R*'):
                # Add the star compound
                to_add[1].append(create_star_compound(product, best_mapping[index], metabolites_list, compartment))
                # Add the group replacing the star
                R_group = unmapped_group(reactant_mol, best_mapping.keys(), [index])
                R_molecule = Chem.MolFragmentToSmiles(reactant_mol, R_group, isomericSmiles=True)
                (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                         in_compartment=compartment)
                to_add[0].append(R_id)
                already_added[0] += R_group
            else:
                # Find additions or substitutions on other positions.
                (found_to_add, found_already_added, success) = added_or_substituted(reactant, product, reactant_atom,
                                                                                    product_atom, already_added, best_mapping,
                                                                                    metabolites_by_size,  metabolites_list,
                                                                                    compartment, online_search=False)
                if not success and ONLINE_SEARCH_VALIDATION:
                    (found_to_add, found_already_added, success) = added_or_substituted(reactant, product, reactant_atom,
                                                                                        product_atom, already_added,
                                                                                        best_mapping, metabolites_by_size,
                                                                                        metabolites_list, compartment,
                                                                                        online_search=True)
                if not success and ONLINE_SEARCH_VALIDATION:
                    (found_to_add, found_already_added, success) = added_or_substituted(reactant, product, reactant_atom,
                                                                                        product_atom, already_added,
                                                                                        best_mapping, metabolites_by_size,
                                                                                        metabolites_list, compartment,
                                                                                        online_search=True,
                                                                                        similarity_search=True)
                if success:
                    to_add[0] += found_to_add[0]
                    to_add[1] += found_to_add[1]
                    already_added = found_already_added
    
    if order_inverted:
        return (to_add[0], to_add[1])
    else:
        return (to_add[1], to_add[0])
    
def transport_metabolite_to(metabolite_ID, metabolites_list, compartment_suffix, metabolites_by_size={}):
    """Given a metabolite and a compartment, create the transport reaction from the original compartment to the given one.
    
    Return the transport reaction and the transported metabolite's ID. The transported metabolite is also added to
    metabolites_list and, if provided, metabolites_by_size.
    
    Parameters
    ----------
    metabolite_ID : str
    metabolites_list : dict
        FakeCompound objects with their ID as key.
    compartment_suffix : str
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    
    Returns
    -------
    transport_reaction : FakeReaction object
    new_ID : str
     ID of the metabolite after transport to the given comoartment.
    """
    
    new_ID = metabolite_ID[:-COMPARTMENT_SUFFIX] + compartment_suffix
    if new_ID not in metabolites_list:
        metabolite_in_new_compartment = copy.deepcopy(metabolites_list[metabolite_ID])
        metabolite_in_new_compartment.set_ID(new_ID)
        metabolites_list[new_ID] = metabolite_in_new_compartment
        if metabolites_by_size:
            metabolites_by_size[metabolite_in_new_compartment.structure.GetNumAtoms()].append(new_ID)
    reaction_ID = metabolite_ID + ' -> ' + new_ID
    return (FakeReaction(reaction_ID, metabolite_ID, new_ID), new_ID)

def simi_search(added, structure, met_list, compartment):
    """Hace una busqueda por similitud a partir de una estructura busca que estructura en una lista de metabolitos es la mas similar. Esta funcion sirve para el balanceo
    
    Parameters
    ----------
    added: lista que contiene una lista con los metabolitos que ya fueron anadidos previamente
    structure: archivo tipo rdkit que ocntiene la estructura que queremos buscar dentro de la lista de metabolitos
    met_list: diccionario que contiene la lista de metabolitos
    compartment: comparimento donde se esta llevando a cabo la reaccion
        
    Returns
    -------
    best_match: id del metabolito com mejor score
    best_similarity_score: score del metabolito con mejor similitud basandose en su estructura
    """
    best_similiarity_score = 0
    best_match = None
    leng = 0
    for met in met_list.keys():
        if met_list[met].ident in added or not met.endswith(compartment): 
            continue
        metabolite =  met_list[met].structure
        try:
            #(best_mapping, best_non_carbons) = run_custom_MCS_search(metabolite, structure, use_chirality=False)
            best_mapping = list(metabolite.GetSubstructMatch(structure))
        except: 
            continue
        sim = structure.GetNumAtoms()/metabolite.GetNumAtoms()
        if len(best_mapping) > leng:
            leng = len(best_mapping)
            best_match = met
            best_similiarity_score = sim    
        if len(best_mapping) == leng:
            if sim > best_similiarity_score:
                leng = len(best_mapping)
                best_match = met
                best_similiarity_score = sim
            if sim == best_similiarity_score and met[-2:] == compartment:
                leng = len(best_mapping)
                best_match = met
                best_similiarity_score = sim
            
    return(best_match, best_similiarity_score)

def change_balance_validation(mode, to_add, reaction_, original_met_list, metabolites_list, cofactors, compartment):
    """Changes previously added metabolites for mass balancing to new metabolites found through a similiarity search

    Parameters
    ----------
    mode: String that can be either 'similitude search', which searches for a similar metabolite to query strucutre or 'cofactor' which changes cofactor molecules
    to_add : lista de listas que contiene los metabolitos previamente anadidos (i.e. fosfato)
    reaction_ : es un objeto tipo fake reaction que contiene sustrato y producto de la asociacion predicha entre dos moleculas
    original_met_list: diccionario con los metabolitos de la red (modelo) (copia del originañ)
    metabolites_list: diccionario con los metabolitos de la red (modelo)
    cofactors: diccionario con los cofactores y que molecula donan
    compartment: comparimento donde se esta llevando a cabo la reaccion

        
    Returns
    -------
    to_add: lista de listas que contiene los nuevos metabolitos anadidos (i.e. atp)
    """    
    added = [reaction_.reactant, reaction_.product]
    if mode == 'similitude search':
        #Create query structure
        reactant = metabolites_list[reaction_.reactant].structure
        product = metabolites_list[reaction_.product].structure

        try:
            where = 1
            (best_mapping, n) = run_custom_MCS_search(reactant, product, use_chirality=False, use_bond_type=False)
            R_group = []
            for atom in range(reactant.GetNumAtoms()):
                if atom not in best_mapping:
                    R_group.append(atom)
            R_molecule = Chem.MolFragmentToSmiles(reactant, R_group, isomericSmiles=True)
        except:
            try:
                where = 2
                (best_mapping, n) = run_custom_MCS_search(product, reactant, use_chirality=False, use_bond_type=False)
                R_group = []
                for atom in range(product.GetNumAtoms()):
                    if atom not in best_mapping:
                        R_group.append(atom)
                R_molecule = Chem.MolFragmentToSmiles(product, R_group, isomericSmiles=True)
            except:
                return to_add
 
        query_structure = Chem.MolFromSmiles(R_molecule)
        cycle = 0
        new_to_add = [[],[]]
        best_similarity_score = 0
        while best_similarity_score < 1 and cycle < 4:
            #print(cycle)
            (best_match, best_similarity_score) = simi_search(added, query_structure, original_met_list, compartment)
            #print(best_match)
            #print(best_similarity_score)
            if best_match is None:
                break
            match_mol = metabolites_list[best_match].structure

            new_to_add[where%2].append(best_match)
            if best_similarity_score >= 1:
                break
            (best_mapping, n) = run_custom_MCS_search(match_mol, query_structure, use_chirality=False, use_bond_type=False)
            #display(Draw.MolToImage(query_structure))
            #display(Draw.MolToImage(match_mol, highlightAtoms = best_mapping))
            R_group = []
            for atom in range(match_mol.GetNumAtoms()):
                if atom not in best_mapping:
                    R_group.append(atom)

            R_molecule = Chem.MolFragmentToSmiles(match_mol, R_group, isomericSmiles=True)
            query_structure = Chem.MolFromSmiles(R_molecule)
            added.append(best_match)
            cycle += 1
            where += 1
        if best_similarity_score == 1:
            add_h_or_h2o(reaction_,metabolites_list, new_to_add, compartment)
            return new_to_add
        else:
            return to_add
        
    elif mode == 'cofactor':
        for cofactor in cofactors:
            if cofactor in to_add[0] and cofactors[cofactor] not in added:
                new_to_add = [[],[]]
                where = 2
                cycle = 0
                best_similarity_score = 0
                best_match = cofactors[cofactor]
                query_structure = metabolites_list[cofactor].structure
                while best_similarity_score < 1 and cycle < 4:
                    new_to_add[where%2].append(best_match)
                    match_mol = metabolites_list[best_match].structure
                    (best_mapping, n) = run_custom_MCS_search(match_mol, query_structure, use_chirality=False, use_bond_type=False)
                    #display(Draw.MolToImage(match_mol, highlightAtoms = best_mapping))
                    R_group = []
                    for atom in range(match_mol.GetNumAtoms()):
                        if atom not in best_mapping:
                            R_group.append(atom)

                    R_molecule = Chem.MolFragmentToSmiles(match_mol, R_group, isomericSmiles=True)
                    query_structure = Chem.MolFromSmiles(R_molecule)
                    added.append(best_match)
                    cycle += 1
                    where += 1
                    (best_match, best_similarity_score) = simi_search(added, query_structure, original_met_list, compartment)                    
                    if best_similarity_score == 1 or not best_match:
                        break

                if best_similarity_score == 1:
                    try:
                        to_add[0].remove(cofactor)
                    except:
                        to_add[1].remove(cofactor)
                    to_add[0].extend(new_to_add[0])
                    to_add[1].extend(new_to_add[1])
        return to_add
   
def add_h_or_h2o(reaction, metabolites_list, to_add, compartment): 
    """Anade protones o aguas si la reaccion aun no esta balanceada
    
    Parameters
    ----------
    reaction: objeto tipo fake reacction
    metabolites_list: diccionario con los metabolitos de la red (modelo)
    to_add: lista de listas que contiene los metabolitos previamente anadidos (i.e. atp)
    compartment: compartimento donde ocurrre la reaccion
        
    Returns
    -------
    modifica el to_add anadiendole protones o aguas 
    """
    subs = [reaction.reactant]
    prods = [reaction.product]
    subs.extend(to_add[0])
    prods.extend(to_add[1])

    #Find H and H2O in reaction compartment
    hydrogen = None
    water = None
    for met in metabolites_list.keys():
        if met == ('C_M_h' + compartment):
            hydrogen = met
        if met == ('C_M_h2o' + compartment):
            water = met

    #Find H and H2O in other compartments if there is no H or H2O in reaction compartment
    if hydrogen is None:
        for met in metabolites_list.keys():
            if met.startswith('C_M_h_'):
                hydrogen = met     
    if water is None:
        for met in metabolites_list.keys():
            if met.startswith('C_M_h2o_'):
                water = met

    #Define metabolites formulas
    formulas = {'substrates': [], 'products': []}
    for x in subs:
        formulas['substrates'].append(metabolites_list[x].Formula1())
    for x in prods:
        formulas['products'].append(metabolites_list[x].Formula1())

    subsh = 0
    prodsh = 0
    subso = 0
    prodso = 0 
    s = ''.join(formulas['substrates'])
    p = ''.join(formulas['products'])
    #Find Hs and Os in substrates
    for value in re.findall('H[0-9]*|O[0-9]*', s):
        if value == 'H':
            subsh += 1
        elif value.startswith('H'):
            subsh += int(value[1:])
        elif value == 'O':
            subso += 1
        elif value.startswith('O'):
            subso += int(value[1:])
    #Find Hs and Os in products
    for value in re.findall('H[0-9]*|O[0-9]*', p):
        if value == 'H':
            prodsh += 1
        elif value.startswith('H'):
            prodsh += int(value[1:])
        elif value == 'O':
            prodso += 1
        elif value.startswith('O'):
            prodso += int(value[1:])
    #Add H2O if needed
    if subso < prodso:
        for i in range(prodso - subso):
            to_add[0].append(water)
            subso += 1
            subsh += 2
    elif prodso < subso:
        for i in range(subso - prodso):
            to_add[1].append(water)
            prodso += 1
            prodsh += 2
    #Add H if needed
    if subsh < prodsh:
        for i in range(prodsh - subsh):
            to_add[0].append(hydrogen)
            subsh += 1
    elif prodsh < subsh:
        for i in range(subsh - prodsh):
            to_add[1].append(hydrogen)
            prodsh += 1
    
def mass_balance_reactions(metabolites_by_size, metabolites_list, reactions_list, cofactors):
    """Mass balance the network's reactions.
    
    Parameters
    ----------
    metabolites_by_size : dict
        dict of number of atoms mapped to a list of IDs of metabolites of this size. Typically the output of IDs_by_size()
    metabolites_list : dict
        FakeCompound objects with their ID as key.
    metabolites_list : dict
        FakeReaction objects with their ID as key.
    """
    original_met_list = copy.deepcopy(metabolites_list)

    progress = ''
    for (k, reaction_ID) in enumerate(list(reactions_list.keys())):
        #print('\r' + len(progress) * ' ', end=' ')
        print(len(progress)*' ')
        progress = 'Reaction ' + str(k+1) + ' / ' + str(len(reactions_list)) + ' (' + reaction_ID + ')'
        #print('\r' + progress, end=' ')
        print(progress)
        reaction_ = reactions_list[reaction_ID]
        compartment_suffix = reaction_.reactant[-COMPARTMENT_SUFFIX:]
        to_add = association_to_compounds_list(metabolites_list[reaction_.reactant], metabolites_list[reaction_.product],
                                               metabolites_by_size, metabolites_list)
        
        if not to_add[0] and not to_add[1] or [x for x in to_add[0] + to_add[1] if not x.endswith(compartment_suffix)]:
            to_add = change_balance_validation('similitude search', to_add, reaction_, original_met_list, metabolites_list, metabolites_by_size, cofactors, compartment_suffix)
        
        to_add = change_balance_validation('cofactor', to_add, reaction_, original_met_list, metabolites_list, metabolites_by_size, cofactors, compartment_suffix)
        
        #Add Hs and H2Os if needed
        add_h_or_h2o(reaction_,metabolites_list, to_add, compartment_suffix)

        
        already_added = []
        new_substrates = []
        for substrate_ID in to_add[0]:
            # Remove compounds added to both sides.
            if substrate_ID in to_add[1]:
                to_add[1].remove(substrate_ID)
            elif substrate_ID not in already_added:
                already_added.append(substrate_ID)
                # Transport metabolites that are not in the right compartment
                if not substrate_ID.endswith(compartment_suffix):
                    if not substrate_ID.endswith(CYTOSOL_SUFFIX):
                        # Transport all metabolites found to the cytosol, then the one from the cytosol to the reaction
                        # compartment.
                        for id in list(metabolites_list.keys()):
                            if (id.startswith(substrate_ID[:-COMPARTMENT_SUFFIX])) and (len(id) == len(substrate_ID)):
                                (transport_reaction, cytosol_compound) = transport_metabolite_to(id, metabolites_list,
                                                                                                 CYTOSOL_SUFFIX,
                                                                                                 metabolites_by_size)
                                reactions_list[transport_reaction.ID] = transport_reaction
                                substrate_ID = cytosol_compound
                    if not substrate_ID.endswith(compartment_suffix):
                        (transport_reaction, substrate_ID) = transport_metabolite_to(substrate_ID, metabolites_list,
                                                                                     compartment_suffix, metabolites_by_size)
                        reactions_list[transport_reaction.ID] = transport_reaction
                # Now substrante_ID is an Id in the right compartment.
                new_substrates.append(substrate_ID)
        reaction_.add_reactants(new_substrates, 1)
        
        already_added = []
        new_products = []
        for product_ID in to_add[1]:
            if product_ID not in already_added:
                already_added.append(product_ID)
                # Transport metabolites that are not in the right compartment
                if not product_ID.endswith(compartment_suffix):
                    if not product_ID.endswith(CYTOSOL_SUFFIX):
                        # Transport all metabolites found to the cytosol, then he one from the cytosol to the reaction
                        # compartment.
                        for id in list(metabolites_list.keys()):
                            if (id.startswith(product_ID[:-COMPARTMENT_SUFFIX])) and (len(id) == len(product_ID)):
                                (transport_reaction, cytosol_compound) = transport_metabolite_to(id, metabolites_list,
                                                                                                 CYTOSOL_SUFFIX,
                                                                                                 metabolites_by_size)
                                reactions_list[transport_reaction.ID] = transport_reaction
                                product_ID = cytosol_compound
                    if product_ID.endswith(CYTOSOL_SUFFIX):
                        (transport_reaction, product_ID) = transport_metabolite_to(product_ID, metabolites_list,
                                                                              compartment_suffix, metabolites_by_size)
                        reactions_list[transport_reaction.ID] = transport_reaction
                # Now substrante_ID is an Id in the right compartment.
                new_products.append(product_ID)
        reaction_.add_reactants(new_products, 2)
        
    print('\nFinished!')

#RUN THE EXPANSION
def run_a_complete_expansion(metabolites_list, connected_compounds, still_unconnected, r_and_n_IDs, r_IDs, reactions_list, cofactors, file_to_save,
                             graph_filename=''):
    """Expand the given network and save the expansion in a graphml file. Also returns the still unconnected LOIs list.
    
    Parameters
    ----------
    metabolites_list : dict
        dict containing all metabolites (LOIs, already connected compounds and linking nodes), with their IDs as keys.
    connected_compounds : list of str
        IDs of the compounds already connected to the network we want to expand.
    still_unconnected : list of str
        IDs of the compounds still not connected to the network (lipids of interest).
    r_and_n_IDs : list of str
        IDs of the connected compounds with a defined repeat unit and one or more R-group(s).
    r_IDs : list of str
        IDs of the connected compounds with one or more R-group(s).
    reactions_list : dict
        dict containing all reactions of the network, with their IDs as keys.
    graph_filename : str
        Name of the file where the graph should be saved. Defaults to '', meaning the graphml file won't be generated.
            
    Returns
    -------
    still_unconnected : list of str
        IDs of the LOIs still unconnected after expansion of the network.
        
    Notes
    -----
        connected_compounds, metabolites_list and reactions_list are not returned but are modified to take the expansion into
        account (list and dict are mutable).
    """
    try:
        with open('Validations/' + pathway_of_interest + '/expansions/' + file_to_save,'rb') as expansion:
            metabolites_list.update(pickle.load(expansion))
            connected_compounds += pickle.load(expansion)
            still_unconnected += pickle.load(expansion)
            reactions_list.update(pickle.load(expansion))
    except:
        initial_R_labelling(metabolites_list, r_IDs, reactions_list)
        
        print('Expanding the network')
        print(str(len(still_unconnected)) + ' unconnected lipids of interest.')
        print('--------------------------------------------------------')
        #clear_output(wait=True)
        print('Connecting R-and-n-compounds:')
        still_unconnected = expand_r_and_n(metabolites_list, connected_compounds, still_unconnected, r_and_n_IDs, reactions_list)
        print(str(len(still_unconnected)) + ' unconnected lipids of interest.')
        print('--------------------------------------------------------')
        #clear_output(wait=True)
        print('Connecting R-group compounds:')
        still_unconnected = expand_R_groups(metabolites_list, connected_compounds, still_unconnected, r_IDs, r_and_n_IDs,
                                            reactions_list)
        print(str(len(still_unconnected)) + ' unconnected lipids of interest.')
        print('--------------------------------------------------------')
        #clear_output(wait=True)
        print('Generating elongation and degradation pathways:')
        still_unconnected = expand_elongation_and_degradation(metabolites_list, connected_compounds, still_unconnected,
                                                            reactions_list)
        print(str(len(still_unconnected)) + ' unconnected lipids of interest.')
        print('--------------------------------------------------------')
        #clear_output(wait=True)
        print('Generating unknown pattern elongation pathways:')
        still_unconnected = expand_unknown_pattern_elongation(metabolites_list, connected_compounds, still_unconnected,
                                                            reactions_list)
        print(str(len(still_unconnected)) + ' unconnected lipids of interest.')
        print('--------------------------------------------------------')
        #clear_output(wait=True)
        print('Trying to find a match for remaining LOIs by MCS search:')
        still_unconnected = expand_MCS_search(metabolites_list, connected_compounds, still_unconnected, reactions_list)
        print('--------------------------------------------------------')
        print('Expansion completed')
        print(str(len(still_unconnected)) + ' still unconnected lipids of interest.')
        print('Saving validation expansion (no balancing)')
        if val_mode == 'L0':
            pass
        else:
            with open('Validations/'  + pathway_of_interest + '/expansions/' + file_to_save,'wb') as variables_file_validation:
                pickle.dump(metabolites_list, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
                pickle.dump(connected_compounds, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
                pickle.dump(still_unconnected, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
                pickle.dump(reactions_list, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            print('validation expansion saved in expansions/' + file_to_save)
        
    
    metabolites_by_size = IDs_by_size(list(metabolites_list.keys()), metabolites_list)
    print('Mass balance reactions:')
    mass_balance_reactions(metabolites_by_size, metabolites_list, reactions_list, cofactors)
    
    if graph_filename:
        print('\nGenerate the corresponding graphml file.')
        network_graph = generate_graph(metabolites_list, list(metabolites_list.keys()), reactions_list, graph_filename)
        print('graphml file successfully generated.')
    
    return still_unconnected

#VALIDATION
#Import a subsystem from Recon3D
sbml_reader = ls.SBMLReader()
recon_document = sbml_reader.readSBML(RECON_FILE)
####print(recon_document.getNumErrors())
recon_model = recon_document.getModel()
with open('reconMets.csv','r') as recon_mets_file:
    recon_mets = recon_mets_file.read()

# Subsystems of interest.
lipid_subsystems = ['Sphingolipid metabolism', 'Steroid metabolism', 'N-glycan degradation', 'O-glycan metabolism',
                    'Fatty acid oxidation', 'Phosphatidylinositol phosphate metabolism', 'Glycerophospholipid metabolism',
                    'Triacylglycerol synthesis', 'Eicosanoid metabolism', 'N-glycan synthesis', 'Fatty acid synthesis',
                    'Inositol phosphate metabolism', 'Glycosphingolipid metabolism', 'N-glycan metabolism']
# dict to easily access subsystems by name
recon_subsystems = {}
for subsystem in recon_model.getPlugin("groups").getListOfGroups():
    if subsystem.getName() in lipid_subsystems:
        reactions = []
        species = []
        structure_missing = []
        for reaction_ in subsystem.getListOfMembers():
            reaction_ID = reaction_.getIdRef()
            reactions.append(reaction_ID)
            for reactant in recon_model.getReaction(reaction_ID).getListOfReactants():
                reactant_ID = reactant.getSpecies()
                if reactant_ID not in species:
                    species.append(reactant_ID)
                    corrected_ID = re.sub('__','_',reactant_ID)
                    corrected_ID = re.sub('M_forcoa_','M_formcoa_',corrected_ID)
                    find = re.findall('\"' + corrected_ID[2:-2] + '\[' + corrected_ID[-1] + '\]\",(.*)', recon_mets)
                    if not find:
                        print(reactant_ID)
                        raise
                    find = re.sub('","', '\t', find[0])
                    find = re.sub('"', '', find).split('\t')
                    if not (find[2] or find[3]):
                        if find[1]: print(find[1])
                        structure_missing.append(reactant_ID)
            for product in recon_model.getReaction(reaction_ID).getListOfProducts():
                product_ID = product.getSpecies()
                if product_ID not in species:
                    species.append(product_ID)
                    corrected_ID = re.sub('__','_',product_ID)
                    corrected_ID = re.sub('M_forcoa_','M_formcoa_',corrected_ID)
                    find = re.findall('\"' + corrected_ID[2:-2] + '\[' + corrected_ID[-1] + '\]\",(.*)', recon_mets)
                    if not find:
                        print(product_ID)
                        raise
                    find = re.sub('","', '\t', find[0])
                    find = re.sub('"', '', find).split('\t')
                    if not (find[2] or find[3]):
                        if find[1]: print(find[1])
                        structure_missing.append(product_ID)
        recon_subsystems[subsystem.getName()] = {'reactions': reactions, 'species': species, 'missing': structure_missing}

#Validate a subsystem
def create_layer_0(recon_metabolites, recon_graph, cofactor_to_add, mode):
    """Creates a layer 0 for validation
    
    Parameters
    ----------
    recon_metabolites: Dictionary contaning metabolites form Recon3D
    recon_graph: Graph objecto for graphic representation
    cofactor_to_add: Dictionary with cofactors needed to add to layer 0
    mode: If 'check iterations' creates different sets of initial layers to test them
        
    Returns
    -------
    sorted_nodes: Original network metabolites sorted by degree of connection
    layers: list of lists of all initial layer created 
    """
    #Sort metabolites according to their degree of connection. 
    #We only want in layer 0 those who have the least amount of connections
    sorted_nodes = sorted(recon_graph.degree, key = lambda x: x[1])
    sorted_nodes = [x for x in sorted_nodes if (not x[0].startswith('R_')) and (x[0]!='origin') and (x[1]>0)]
    percentage = 10/100 #Amount of metabolites we want in layer 0 (10% of total)
    mets = [x[0] for x in sorted_nodes]
    comps = np.unique([x[-1:] for x in mets]).tolist() #List of compartments in pathway
    lowest_degree_nodes = [x for x in sorted_nodes if x[1] == 1] #Nodes of mowest degree possible
    layers = []
    layer_0_size = math.ceil(percentage*len(sorted_nodes)) #Size of layer 0

    if mode == '':
        layer_0 = []
        for compartment in comps:
            nodes_in_compartment = [x for x in sorted_nodes if x[0].endswith(compartment)] #Metabolites in said compartment
            tot = math.ceil(percentage*len(nodes_in_compartment)) #Amount of metabolites needed for said compartment
            newly_added = 0
            for node in sorted_nodes:
                if node[0].endswith(compartment) and newly_added < tot:
                    layer_0.append(node)
                    newly_added += 1

        #Add cofactors to layer 0 if they are not present yet
        for cofactor in cofactor_to_add:
            for node in sorted_nodes:
                if cofactor == node[0] and node not in layer_0:
                    layer_0.append(node)

        #For very small pathways, if layer0 is too small
        if len(layer_0) < MIN_SIZE_LAYER_0:
            nodes_to_add = MIN_SIZE_LAYER_0 - len(layer_0)
            for node in sorted_nodes:
                if node not in layer_0 and nodes_to_add > 0:
                    layer_0.append(node)
                    nodes_to_add -= 1
        layers.append(layer_0)
        return (sorted_nodes, layers)
    
    if mode == 'check_iterations':
        if len(lowest_degree_nodes) > layer_0_size:
            # Possible combinations of size r from set n: C(n, r) = (n!) / [(r!) x (n - r)!]  
            possible_combinations = int(math.factorial(len(lowest_degree_nodes))/(math.factorial(layer_0_size)*(math.factorial(len(lowest_degree_nodes) - layer_0_size))))
            print(possible_combinations)
            #If there are more than 500 different combinations, make 500 random samples. Else, create all 500 or less combinations
            if possible_combinations > LAYER0_ITERATIONS: 
                for i in range(LAYER0_ITERATIONS):
                    layer_0 = []
                    for compartment in comps:
                        nodes_in_compartment = [x for x in sorted_nodes if x[0].endswith(compartment)] #Total nodes in compartment
                        tot = math.ceil(percentage*len(nodes_in_compartment)) #Nodes in layer 0 from compartment

                        #Check the lowest degree within sain compartment, save it in list
                        lowest_degree_nodes_in_comp = []
                        degree = 1
                        while not lowest_degree_nodes_in_comp:
                            lowest_degree_nodes_in_comp = [x for x in nodes_in_compartment if x[1] == degree]
                            degree += 1
                        #If there are more lowest degree nodes than sample size, select random and add to layer 0, else, add all
                        if tot < len(lowest_degree_nodes_in_comp): 
                            compartment_nodes = random.sample(lowest_degree_nodes_in_comp, tot)
                            layer_0.extend(compartment_nodes) #Add to layer 0
                        else:
                            layer_0.extend(lowest_degree_nodes_in_comp)

                            #If we require more nodes from said compartment to complete layer 0, add nodes with higher degree
                            miss = tot - len(layer_0)
                            for node in sorted_nodes:
                                if node not in layer_0 and node[0].endswith(compartment) and miss > 0:
                                    layer_0.append(node)
                                    miss -= 1
                    layers.append(layer_0) #Add iteration of layer 0
            else:
                layers = [list(x) for x in list(itertools.combinations(lowest_degree_nodes, layer_0_size))]
        else:
            layers.append(lowest_degree_nodes)

        #Add cofactors to layer 0 if they are not present yet
        index = 0
        for layer in layers:
            for cofactor in cofactor_to_add:
                for node in sorted_nodes:
                    if cofactor == node[0] and node not in layer:
                        layers[index].append(node) 
            index += 1

        #For very small pathways, if layer0 is too small, 
        index = 0
        for layer in layers:
            if len(layer) < MIN_SIZE_LAYER_0:
                nodes_to_add = MIN_SIZE_LAYER_0 - len(layer)
                for node in sorted_nodes:
                    if node not in layer and nodes_to_add > 0:
                        layers[index].append(node) 
                        nodes_to_add -= 1
            index += 1
        return (sorted_nodes, layers)


def validate_on_subsystem(pathway_of_interest, recon_subsystems, recon_mets, file_to_save, mode, layers, iteration, sorted_nodes):
    """Validate the algorithm with a specific pathway of iterest
    
    Parameters
    ----------
    pathway of interest: String contaning the name of the pathway to validate
    recon_subsystems: Dictionary containing all subsystems from Recon3D
    recon_mets: List containing name of all metabolites in Recon3D
    file_to_save: Name of the file to save the validation
    mode: Mode for layer 0 creation (can be '' or 'check iterations')
    layers: list of lists of all initial layer created 
    iteration: Initial iteration for layer 0 check
    sorted_nodes: Original network metabolites sorted by degree of connection
        
    Returns
    -------
    predicted_reactions: List of reactions that were fully predicted
    over_predicted_reactions: List of reactions that were overpredicted, (associations between netabolites were found more than once)
    under_predicted_reactions: List of reactions that were partially predicted
    recon_reactions: Dictionary containing all reactions from the original network
    validation_metabolites_list: Dictionary containing all metabolites in the predicted network
    validation_reactions_list: Dictionary containing all reactions predicted by the algorithm
    validation_still_unconnected: List of compounds that are still unconnected
    validation_connected_compounds: List of compounds that were succesfully connected
    putative_hit_reactions:  List containing reactions in original network that are found in the predicted network
    non_transport_putative_reactions: List containing reactions in predicted network that are not transport reactions
    non_transport_recon_reactions: List containing reactions in original network that are not transport reactions
    layer_0: List contaning metabolites sued for the initial layer
    layers: list of lists of all initial layer created 
    sorted_nodes: List of original network metabolites sorted by degree of connection
    """
    # Try to regenerate the validation variables from file_to_save.
    try:
        with open('Validations/' + pathway_of_interest + '/' + file_to_save,'rb') as variables_file_validation:
            recon_reactions = pickle.load(variables_file_validation)
            validation_metabolites_list = pickle.load(variables_file_validation)
            validation_reactions_list = pickle.load(variables_file_validation)
            validation_still_unconnected = pickle.load(variables_file_validation)
            validation_connected_compounds = pickle.load(variables_file_validation)
            layer_0 = pickle.load(variables_file_validation)
    except IOError:
        # If it doesn't exist, recompute it.
        recon_metabolites = {}
        recon_reactions = {}
        missing_reactions = 0
        errors = []
        for species_ID in recon_subsystems[pathway_of_interest]['species']:
            if species_ID not in recon_subsystems[pathway_of_interest]['missing']:
                corrected_ID = re.sub('__','_',species_ID)
                corrected_ID = re.sub('M_forcoa_','M_formcoa_',corrected_ID)
                find = re.findall('\"' + corrected_ID[2:-2] + '\[' + corrected_ID[-1] + '\]\",(.*)', recon_mets)
                find = re.sub('","', '\t', find[0])
                find = re.sub('"', '', find).split('\t')
                if find[3]:
                    structure = generate_LOI('\t'+find[3])
                else:
                    if not find[2]:
                        print(species_ID)
                        print(find)
                    structure = generate_LOI('\t'+find[2])
                if structure:
                    recon_metabolites['C_'+species_ID] = FakeCompound('C_'+species_ID, structure)
                else:
                    errors.append(species_ID)

        for reaction_ID in recon_subsystems[pathway_of_interest]['reactions']:
            reactants = []
            products = []
            missing = False
            for reactant in recon_model.getReaction(reaction_ID).getListOfReactants():
                species_ID = reactant.getSpecies()
                missing |= (species_ID in recon_subsystems[pathway_of_interest]['missing'] or species_ID in errors)
                reactants.append('C_' + species_ID)
            for product in recon_model.getReaction(reaction_ID).getListOfProducts():
                species_ID = product.getSpecies()
                missing |= (species_ID in recon_subsystems[pathway_of_interest]['missing'] or species_ID in errors)
                products.append('C_' + species_ID)
            if missing:
                missing_reactions += 1
            else:
                recon_reactions[reaction_ID] = FakeReaction(reaction_ID, reactants.pop(0), products.pop(0))
                recon_reactions[reaction_ID].add_reactants(reactants, 1)
                recon_reactions[reaction_ID].add_reactants(products, 2)
        recon_graph = generate_graph(recon_metabolites, list(recon_metabolites.keys()), recon_reactions,
                                     'reconGraph_' + pathway_of_interest + '.graphml')

        validation_metabolites_list = copy.deepcopy(recon_metabolites)
        metabolites_by_size = IDs_by_size(list(validation_metabolites_list.keys()), validation_metabolites_list)
        
        cofactor_to_add = []
        for met in validation_metabolites_list:
            if met.startswith(('C_M_atp', 'C_M_udpacgal', 'C_M_paps', 'C_M_nadph')):
                cofactor_to_add.append(met) 

        cofactors = {}
        for met in validation_metabolites_list.keys():
            if met.startswith('C_M_atp'): #Donates phosphate
                cofactors['C_M_pi' + met[-2:]] = met
            if met.startswith('C_M_udpacgal'): #Donates acgal
                cofactors['C_M_acgal' + met[-2:]] = met
            if met.startswith('C_M_paps'): #Donates sulfate
                cofactors['C_M_so4' + met[-2:]] = met
        #Agregar demás cofactores

        if not layers:
            if mode == 'check_iterations':
                (sorted_nodes, layers) = create_layer_0(recon_metabolites, recon_graph, cofactor_to_add, mode)
            else:
                (sorted_nodes, layers) = create_layer_0(recon_metabolites, recon_graph, cofactor_to_add, '')
        #print(len(sorted_nodes))  
        layer_0 = layers[iteration - first_iteration]
        print(layer_0)
        validation_connected_compounds = [x[0] for x in layer_0]
        for compound_ID in validation_connected_compounds:
            recon_metabolites[compound_ID].type='in_original_network'
        validation_still_unconnected = [x[0] for x in sorted_nodes if x[0] not in validation_connected_compounds]
        print(validation_still_unconnected)
        for loi_ID in validation_still_unconnected:
            recon_metabolites[loi_ID].type='LOI'
        validation_metabolites_list = copy.deepcopy(recon_metabolites)
        validation_reactions_list = {}
        validation_r_IDs = [id for id in validation_connected_compounds if '*' in validation_metabolites_list[id].get_SMILES()]
        validation_r_and_n_IDs = []
        validation_still_unconnected = run_a_complete_expansion(validation_metabolites_list, validation_connected_compounds,
                                                                validation_still_unconnected, validation_r_and_n_IDs,
                                                                validation_r_IDs, validation_reactions_list, cofactors, file_to_save, '')
        # Save the validation variables to avoid future recomputation.
        print('Saving validation expansion')
        with open('Validations/'  + pathway_of_interest + '/' + file_to_save,'wb') as variables_file_validation:
            pickle.dump(recon_reactions, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(validation_metabolites_list, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(validation_reactions_list, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(validation_still_unconnected, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(validation_connected_compounds, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(layer_0, variables_file_validation, protocol=pickle.HIGHEST_PROTOCOL)
        print('validation expansion saved in ' + file_to_save)
    
    # Run the comparison between the expansion and recon3D's reactions. 
    predicted_reactions = {}
    over_predicted_reactions = []
    under_predicted_reactions = {}
    non_transport_putative_reactions = [x for x in validation_reactions_list 
                                        if validation_reactions_list[x].reactant[:-COMPARTMENT_SUFFIX]
                                        !=validation_reactions_list[x].product[:-COMPARTMENT_SUFFIX]]
    putative_hit_reactions = []
    non_transport_recon_reactions = []
    for reaction_ID in recon_reactions:
        reaction_ = recon_reactions[reaction_ID]
        substrates = [x[2] for x in reaction_.Substrate()
                      if validation_metabolites_list[x[2]].structure.GetNumAtoms() > MINIMAL_MATCH]
        products = [x[2] for x in reaction_.Product()
                    if validation_metabolites_list[x[2]].structure.GetNumAtoms() > MINIMAL_MATCH]
        # Don't count transport and exchange reaction
        if all([x[-COMPARTMENT_SUFFIX:] == substrates[0][-COMPARTMENT_SUFFIX:] for x in substrates + products]):
            non_transport_recon_reactions.append(reaction_ID)
            hit_substrates = []
            hit_products = []
            hit_associations = []
            for predicted_association_ID in non_transport_putative_reactions:
                predicted_association = validation_reactions_list[predicted_association_ID]
                if (predicted_association.reactant in substrates) and (predicted_association.product in products):
                    hit_associations.append(predicted_association_ID)
                    for predicted_substrate in [x[2] for x in predicted_association.Substrate()]:
                        if (predicted_substrate in substrates) and (predicted_substrate not in hit_substrates):
                            hit_substrates.append(predicted_substrate)
                    for predicted_product in [x[2] for x in predicted_association.Product()]:
                        if (predicted_product in products) and (predicted_product not in hit_products):
                            hit_products.append(predicted_product)
                elif (predicted_association.product in substrates) and (predicted_association.reactant in products):
                    hit_associations.append(predicted_association_ID)
                    for predicted_substrate in [x[2] for x in predicted_association.Substrate()]:
                        if (predicted_substrate in products) and (predicted_substrate not in hit_products):
                            hit_products.append(predicted_substrate)
                    for predicted_product in [x[2] for x in predicted_association.Product()]:
                        if (predicted_product in substrates) and (predicted_product not in hit_substrates):
                            hit_substrates.append(predicted_product)
            putative_hit_reactions += hit_associations
            if (len(hit_substrates) == len(substrates)) and (len(hit_products) == len(products)):
                predicted_reactions[reaction_ID] = hit_associations
                if len(hit_associations) > max(len(substrates), len(products)):
                    over_predicted_reactions.append(reaction_ID)
            else:
                under_predicted_reactions[reaction_ID] = hit_associations    
    
    return (predicted_reactions, over_predicted_reactions, under_predicted_reactions, recon_reactions,
            validation_metabolites_list, validation_reactions_list, validation_still_unconnected,
            validation_connected_compounds, putative_hit_reactions, non_transport_putative_reactions, non_transport_recon_reactions, layer_0, layers, sorted_nodes)

#RUN VALIDATION
def check_hyperparameter(pathway_of_interest, hyperparameter, hyper_value):
    """Runs validation for  specific hyperparameter
    
    Parameters
    ----------
    pathway of interest: Name of pathway to check
    hyperparameter: Name of hypermparameter to check
    hyper_value: Value for hyperparameter
        
    Returns
    -------
    validation_values: List containing important statistical values for analysis (mainly sensitivity and precision)
    """
    sorted_nodes = []
    validation_file = VARIABLES_FILE_VALIDATION[:-4] + '_' + pathway_of_interest + '_' + hyperparameter + '=' + str(hyper_value) + '.pkl'
    (predicted_reactions, over_predicted_reactions, under_predicted_reactions, recon_reactions, validation_metabolites_list,
    validation_reactions_list, validation_still_unconnected,
    validation_connected_compounds, putative_hit_reactions, 
    non_transport_putative_reactions, 
    non_transport_recon_reactions, layer_0, layers, sorted_nodes) = validate_on_subsystem(pathway_of_interest, recon_subsystems, recon_mets, validation_file,'',[],0, sorted_nodes)

    partially_predicted_reactions = [x for x in under_predicted_reactions if under_predicted_reactions[x]]
    non_predicted_reactions = [x for x in under_predicted_reactions if not under_predicted_reactions[x]]
    new_reactions = [x for x in non_transport_putative_reactions]  
    sensitivity_val = len(predicted_reactions)
    sensitivity_perc = 100.0*len(predicted_reactions)/len(non_transport_recon_reactions)
    parcially_val = len(partially_predicted_reactions)
    parcially_perc = 100.0*len(partially_predicted_reactions)/len(non_transport_recon_reactions)
    non_val = len(non_predicted_reactions)
    non_perc = 100.0*len(non_predicted_reactions)/len(non_transport_recon_reactions)
    notrecon_val = len([x for x in non_transport_putative_reactions if x not in putative_hit_reactions])
    notrecon_perc = 100.0*notrecon_val/len(non_transport_putative_reactions)
            
    
    validation_values =[hyper_value, sensitivity_val, parcially_val, non_val, notrecon_val, len(non_transport_recon_reactions), len(non_transport_putative_reactions)]

    print(('Fully predicted Recon3D reaction (~sensitivity): ' + str(sensitivity_val) + ' (' + str(sensitivity_perc) + ' %)'))
    print(('Partially predicted Recon3D reaction: ' + str(parcially_val) + ' (' + str(parcially_perc) + ' %)'))
    print(('Not predicted Recon3D reaction: ' + str(non_val) + ' (' + str(non_perc) + ' %)'))
    print(('Predicted reaction not in Recon3D (they could be true but unknown reactions) (~1-precision): ' + str(notrecon_val) + ' (' + str(notrecon_perc) + ' %)'))
    return validation_values

def check_default(pathway_of_interest):
    """Runs validation for default values
    
    Parameters
    ----------
    pathway of interest: Name of pathway to check
        
    Returns
    -------
    Only creates pkl file
    """
    sorted_nodes = []
    print('Checking default...')
    validation2_file = 'validation_default.pkl'
    (predicted_reactions, over_predicted_reactions, under_predicted_reactions, recon_reactions, validation_metabolites_list,
    validation_reactions_list, validation_still_unconnected,
    validation_connected_compounds,  putative_hit_reactions, non_transport_putative_reactions, 
    non_transport_recon_reactions, layer_0, layers,sorted_nodes) = validate_on_subsystem(pathway_of_interest, recon_subsystems, recon_mets, validation2_file,'',[],0, sorted_nodes)

    partially_predicted_reactions = [x for x in under_predicted_reactions if under_predicted_reactions[x]]
    non_predicted_reactions = [x for x in under_predicted_reactions if not under_predicted_reactions[x]]
    new_reactions = [x for x in non_transport_putative_reactions]  
    sensitivity_val = len(predicted_reactions)
    sensitivity_perc = 100.0*len(predicted_reactions)/len(non_transport_recon_reactions)
    parcially_val = len(partially_predicted_reactions)
    parcially_perc = 100.0*len(partially_predicted_reactions)/len(non_transport_recon_reactions)
    non_val = len(non_predicted_reactions)
    non_perc = 100.0*len(non_predicted_reactions)/len(non_transport_recon_reactions)
    notrecon_val = len([x for x in non_transport_putative_reactions if x not in putative_hit_reactions])
    notrecon_perc = 100.0*len(putative_hit_reactions)/len(non_transport_putative_reactions)
    #display(layer_0)
    print(('Fully predicted Recon3D reaction (~sensitivity): ' + str(sensitivity_val) + ' (' + str(sensitivity_perc) + ' %)'))
    print(('Partially predicted Recon3D reaction: ' + str(parcially_val) + ' (' + str(parcially_perc) + ' %)'))
    print(('Not predicted Recon3D reaction: ' + str(non_val) + ' (' + str(non_perc) + ' %)'))
    print(('Predicted reaction not in Recon3D (they could be true but unknown reactions) (~1-precision): ' + str(notrecon_val) + ' (' + str(notrecon_perc) + ' %)'))

def check_layer_0(pathway_of_interest):
    """Runs validation for checking different combinations of layer 0
    
    Parameters
    ----------
    pathway of interest: Name of pathway to check
        
    Returns
    -------
    Only creates pkl file
    """
    layers = []
    sorted_nodes = []
    iteration = first_iteration
    print('Starting iteration ' + str(iteration))
    to_write = []
    best_sensitivity_perc = 0
    while True:
        validation2_file = 'validation_check_layer_0_iteration=' + str(iteration) + '.pkl'
        (predicted_reactions, over_predicted_reactions, under_predicted_reactions, recon_reactions, validation_metabolites_list,
        validation_reactions_list, validation_still_unconnected,
        validation_connected_compounds,  putative_hit_reactions, non_transport_putative_reactions, 
        non_transport_recon_reactions, layer_0, layers, sorted_nodes) = validate_on_subsystem(pathway_of_interest, recon_subsystems, recon_mets, validation2_file, 'check_iterations', layers, iteration, sorted_nodes)

        partially_predicted_reactions = [x for x in under_predicted_reactions if under_predicted_reactions[x]]
        non_predicted_reactions = [x for x in under_predicted_reactions if not under_predicted_reactions[x]]
        new_reactions = [x for x in non_transport_putative_reactions]  
        sensitivity_val = len(predicted_reactions)
        sensitivity_perc = 100.0*len(predicted_reactions)/len(non_transport_recon_reactions)
        parcially_val = len(partially_predicted_reactions)
        #parcially_perc = 100.0*len(partially_predicted_reactions)/len(non_transport_recon_reactions)
        non_val = len(non_predicted_reactions)
        #non_perc = 100.0*len(non_predicted_reactions)/len(non_transport_recon_reactions)
        notrecon_val = len([x for x in non_transport_putative_reactions if x not in putative_hit_reactions])
        #notrecon_perc = 100.0*len(putative_hit_reactions)/len(non_transport_putative_reactions)

        if sensitivity_perc > best_sensitivity_perc:
            best_iteration = iteration
            best_sensitivity_perc = sensitivity_perc
            best_layer_0 = layer_0
            try: 
                os.remove('Validations/' + pathway_of_interest + '/' + 'validation_check_layer_0_iteration=' + str(iteration - 1) + '.pkl')
            except:
                pass
        else:
            os.remove('Validations/' + pathway_of_interest + '/' + validation2_file)

        validation_values =[iteration, sensitivity_val, parcially_val, non_val, notrecon_val, len(non_transport_recon_reactions), len(non_transport_putative_reactions), str(layer_0)]
 
        values = []
        with open('Validations/' + pathway_of_interest + '/' + pathway_of_interest + '_layer_0_iterations.csv', 'r') as file:
            csvreader = csv.reader(file)
            for row in csvreader:
                values.append(row)

        values[iteration] = validation_values

        with open('Validations/' + pathway_of_interest +'/' + pathway_of_interest + '_layer_0_iterations.csv', 'w', newline='') as file:
            writer = csv.writer(file)
            writer.writerows(values)

        if len(layers) == 1:
            break
        elif iteration == first_iteration + len(layers) - 1: 
            break
        else:
            iteration += 1
        
#Select path to check
pathway_of_interest = list(recon_subsystems.keys())[path]
print(pathway_of_interest)

#Make expansion
if val_mode == 'HP':
    validation_values = check_hyperparameter(pathway_of_interest, hyperparameter, hyper_value)
    '''
    values = []
    with open('Validations/' + pathway_of_interest + '/' + pathway_of_interest + '_iterations.csv', 'r') as file:
        csvreader = csv.reader(file)
        for row in csvreader:
            values.append(row)

    if hyperparameter == 'THRESHOLD':
        values[hyper_value - 18] = validation_values
    elif hyperparameter == 'MAXIMAL_PATTERN_SIZE':
        values[hyper_value + 12] = validation_values
    elif hyperparameter == 'MAX_BACK_COUNT':
        values[hyper_value + 18] = validation_values

    with open('Validations/' + pathway_of_interest +'/' + pathway_of_interest + '_iterations.csv', 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerows(values)
    '''
elif val_mode == 'DF':
    check_default(pathway_of_interest)
elif val_mode == 'L0':
    check_layer_0(pathway_of_interest)

    
    
    

'''
#PARTIALLY AND NON PREDICTED REACTIONS ANALYSIS
display(validation_reactions_list)
aa = [x for x in under_predicted_reactions if not under_predicted_reactions[x]]
bb = [x for x in under_predicted_reactions if under_predicted_reactions[x]]
for reaction_ID in bb:
    print(reaction_ID)
    print(under_predicted_reactions[reaction_ID])
    reaction_ = recon_reactions[reaction_ID]
    subs = [x[2] for x in reaction_.Substrate()]
    prods =  [x[2] for x in reaction_.Product()]
    Draw.MolsToGridImage([validation_metabolites_list[x].structure for x in subs], legends=subs, subImgSize=(round(1000/len(subs)),200), molsPerRow=len(subs)).show()
    display(Draw.MolsToGridImage([validation_metabolites_list[x].structure for x in prods], legends=prods, subImgSize=(round(1000/len(prods)),200), molsPerRow=len(prods)))
    print()
    print()
    for reacsss in under_predicted_reactions[reaction_ID]:
        print(reacsss)
        pred = validation_reactions_list[reacsss]
        subs = [x[2] for x in pred.Substrate()]
        prods =  [x[2] for x in pred.Product()]
        display(Draw.MolsToGridImage([validation_metabolites_list[x].structure for x in subs], legends=subs, subImgSize=(round(1000/len(subs)),200), molsPerRow=len(subs)))
        display(Draw.MolsToGridImage([validation_metabolites_list[x].structure for x in prods], legends=prods, subImgSize=(round(1000/len(prods)),200), molsPerRow=len(prods)))
        print()
        print()
'''

