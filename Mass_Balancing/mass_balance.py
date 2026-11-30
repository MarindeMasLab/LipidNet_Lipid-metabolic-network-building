#IMPORTS
import os
from warnings import warn
import re
import itertools

from IPython.display import display, clear_output
from rdkit import Chem
from rdkit.Chem import Draw, AllChem


import pubchempy as pcp
import numpy as np

from Class import *
from Pattern import *
from Equations import *

#GENERAL VARIABLES AND HYPER PARAMETERS
EXTRA_FORMULA = 'Extra_Formula.txt'
VARIABLES_FILE = "model_variables.pkl"  # File containing the working environment from the model of Programa_3.py.
VARIABLES_FILE_2 = "model_variables2.pkl"  # File containing variables from this notebook (to avoid recomputation).
VARIABLES_FILE_VALIDATION = "model_variables_validation.pkl" # File containing the validation expanded network.
SPECIAL_COMPOUNDS = 'special_compounds_test.txt' #TESTING ONLY
# SPECIAL_COMPOUNDS = 'special_compounds.txt'  # File containing the IDs of compounds with a repeat unit.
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

#ONLINE_SEARCH_VALIDATION = True #For validation purposes, online search should be ommited. For real purposes, this should be True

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
    
    representation = LOI_line.split('\t')[0]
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
                                                                               metabolites_by_size, metabolites_list, True)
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
                                                                                   metabolites_by_size, metabolites_list, True)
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

def association_to_compounds_list(reactant, product, metabolites_by_size, metabolites_list, ONLINE_SEARCH_VALIDATION):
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
                                                                         in_compartment=compartment, online_search=ONLINE_SEARCH_VALIDATION)
                to_add[1].append(R_id)
                already_added[1] += R_group
            elif (reactant_atom.GetSymbol()[0] not in 'R*') and (product_atom.GetSymbol()[0] in 'R*'):
                # Add the star compound
                to_add[1].append(create_star_compound(product, best_mapping[index], metabolites_list, compartment))
                # Add the group replacing the star
                R_group = unmapped_group(reactant_mol, best_mapping.keys(), [index])
                R_molecule = Chem.MolFragmentToSmiles(reactant_mol, R_group, isomericSmiles=True)
                (R_id, similarity_score) = find_corresponding_metabolite(R_molecule, metabolites_by_size, metabolites_list,
                                                                         in_compartment=compartment, online_search=ONLINE_SEARCH_VALIDATION)
                to_add[0].append(R_id)
                already_added[0] += R_group
            else:
                # Find additions or substitutions on other positions.
                (found_to_add, found_already_added, success) = added_or_substituted(reactant, product, reactant_atom,
                                                                                    product_atom, already_added, best_mapping,
                                                                                    metabolites_by_size,  metabolites_list,
                                                                                    compartment, online_search=False)
                #print(found_to_add)
                if not success and ONLINE_SEARCH_VALIDATION:
                    print('ENTERED')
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
                    #print(to_add)
    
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

def simi_search(added, structure, met_list, compartment, where):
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

def change_balance(mode, to_add, reaction_, original_met_list, metabolites_list, compartment):
    added = [reaction_.reactant, reaction_.product]
    #print(added)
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
        while best_similarity_score < 1:
            #display(Draw.MolToImage(query_structure))
            #display(Draw.MolToImage(match_mol, highlightAtoms = best_mapping))
            #print(cycle)
            (best_match, best_similarity_score) = simi_search(added, query_structure, original_met_list, compartment, where)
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
        if best_similarity_score  == 1:
            add_h_or_h2o(reaction_,metabolites_list, new_to_add, compartment)
            return new_to_add, True
        else:
            return new_to_add, False  
   
def add_h_or_h2o(reaction, metabolites_list, to_add, compartment): 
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

def mass_balance_reactions(metabolites_by_size, metabolites_list, reactions_list, online_search):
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
    balance_check = []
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
        print('Substrate to check: ' + reaction_.reactant)
        print('Product to check: ' + reaction_.product)
        to_add = association_to_compounds_list(metabolites_list[reaction_.reactant], metabolites_list[reaction_.product],
                                               metabolites_by_size, metabolites_list, online_search)
        to_add = list(to_add)
        if reaction_.reactant in to_add[1] or reaction_.product in to_add[0]:
            to_add = [[],[]]
        #print(to_add)
        if not to_add[0] and not to_add[1] or [x for x in to_add[0] + to_add[1] if not x.endswith(compartment_suffix)]:
            to_add, mass_balanced = change_balance('similitude search', to_add, reaction_, original_met_list, metabolites_list, compartment_suffix)

            if not mass_balanced:
                balance_check.append(False)
                print()
                print('Not able to mass balance the equation')
                print()
                continue

        #Add Hs and H2Os if needed
        #add_h_or_h2o(reaction_,metabolites_list, to_add, compartment_suffix)
        for i in range(2):
            to_add[i] = [x for x in to_add[i] if x is not None]

        #print(to_add)
        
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
        
        balance_check.append(True)
        print()
        print('Correctly mass balanced')
        print()
        subs = 'All Substrates: '
        for sub in reaction_.Substrate():
            subs += sub[2] + ' '
        
        prods = 'All Products: '
        for prod in reaction_.Product():
            prods += prod[2] + ' '

        print(subs)
        print(prods)

    print('Finished!')
    return balance_check

