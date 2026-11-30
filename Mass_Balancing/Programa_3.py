#!/usr/bin/python
# -*- coding: utf-8 -*-
import re
import copy
#import urllib
#import urllib2
#import time
from Class import *
from Pattern import *
from Equations import *

#### Initial Parameters
ListOfPaths = '00_Pathways_Lipid_Met_Carma.txt' # in the current folder
ModelCompounds = '00_HMR2_Compounds.txt' # in the current folder
ExtraFormula = 'Extra_Formula.txt'
ModelReactions = ''
ModelGenes = ''
EnsblDB = '00_DB_SUM' # From Ensembl database: ensembl gene ID vs Entrez vs Name. From HMR2/04_Network_building/01_GPR/01_Uniprot_DB_ENSG_vs_EC
time = 20# Time to download url: Parameter defined in function getHtml
Path = open(ListOfPaths, "r").read().split('\n') # From analysis using metaboanalyst. Folder: /03_Pathway_Analysis_Metabolites_Data_and_Model/metaboanalyst/Pathway_Enrichment_Analysis_Not_Match and Pathway_Enrichment_Analysis_Match
Compound = open(ModelCompounds, "r").read().split('\n') # Extracted from /01_HMR2_Model_Analysis/01_Compare_HMR2_vs_Recon2/Summary_Compound_HMR2
EF = [_f for _f in open(ExtraFormula, "r").read().split('\n') if _f]
Output = '00_Lipid_Carma_KEGG_Model.xml' # Output model
ModID = Output
ModName = Output
variablesFile="model_variables.pkl" #File where the working environment is saved
specialCompounds="special_compounds.txt" #File where we save the IDs of the compounds with a (group)n in their formula
open(specialCompounds,'w').close() #Erase or create the file
#### Initial List and dictionaries
PathList = {}
RxnList = {}
MetList = {}
GPRList = {}
MetEquiv = {}
RxnEquiv = {}
PathIdent = []
RxnIdent = []
MetIdent = []
GPRIdent = []
#### List and dictionaries for the subcelular location annotation
RxnList_CL = {}
MetList_CL = {}
RxnIdent_CL = []
MetIdent_CL = []
Compartment_CL = []

######### Pathways ###########	
i = 0
while i < len(Path)-1:
	PathID = Path[i].split('\t')[0]
	PathName = Path[i].split('\t')[1]
	PathURL = 'http://www.kegg.jp/kegg-bin/download?entry='+PathID+'&format=kgml'
	PathReferer='https://www.kegg.jp/kegg-bin/show_pathway?'+PathID
	PathList[PathID] = pathway(PathURL,time,PathID,PathReferer)
	if PathList[PathID].Compounds():
		print(PathName+': defined in human'+'('+str(i+1)+'/'+str(len(Path)-1)+')')
	######### Compounds ###########	
		c=0
		while c < len(PathList[PathID].Compounds()):
			CompID = PathList[PathID].Compounds()[c][0]
			if not CompID in MetIdent and not CompID in MetEquiv:
				MetIdent = MetIdent + [CompID]
				CompURL = PathList[PathID].Compounds()[c][1]
				MetList[CompID] = compound(CompURL,CompID,time,EF,specialCompounds)
				if MetList[CompID].ID1() != MetList[CompID].ID2():
					MetIdent[len(MetIdent)-1] = MetList[CompID].ID1()
					MetEquiv [CompID] = MetList[CompID].ID1()
					MetList[MetList[CompID].ID1()] = copy.deepcopy(MetList[CompID]) # Change the reference in the dictionary to account for the 1th ID
					del MetList[CompID]
			print('Metabolite('+str(c+1)+'/'+str(len(PathList[PathID].Compounds()))+')_Pathway'+'('+str(i+1)+'/'+str(len(Path)-1)+')')
			c = c+1
		######### Reactions ###########	
		j=0
		while j < len(PathList[PathID].Reactions()):
			RxnID = PathList[PathID].Reactions()[j][0][0]
			if not RxnID in RxnIdent and not RxnID in RxnEquiv:
				######### Define New Reaction ###########	
				RxnIdent = RxnIdent + [RxnID]
				RxnURL = PathList[PathID].Reactions()[j][1]
				RxnTermDyn = PathList[PathID].Reactions()[j][0][1]
				RxnList[RxnID] = reaction(RxnURL,time,RxnID,PathName,RxnTermDyn)	
				######### Check if all the compounds in the jth reaction are in the compound list ###########
				RxnCmp = [x[2] for x in RxnList[RxnID].Substrate()]+[x[2] for x in RxnList[RxnID].Product()]
				c=0
				while c < len(RxnCmp):
					CompID = RxnCmp[c]
					if not CompID in MetIdent and not CompID in MetEquiv:
						MetIdent = MetIdent + [CompID]
						if CompID[0] == "C":
							CompURL = 'http://www.kegg.jp/dbget-bin/www_bget?cpd:'+CompID
						if CompID[0] == "G":
							CompURL = 'http://www.kegg.jp/dbget-bin/www_bget?gl:'+CompID
						MetList[CompID] = compound(CompURL,CompID,time,EF,specialCompounds)
						if MetList[CompID].ID1() != MetList[CompID].ID2():
							MetIdent[len(MetIdent)-1] = MetList[CompID].ID1()
							MetEquiv [CompID] = MetList[CompID].ID1()
							MetList[MetList[CompID].ID1()] = copy.deepcopy(MetList[CompID]) # Change the reference in the dictionary to account for the 1th ID
							del MetList[CompID]
					c = c+1
				######### Define Substrates, Products and New Compounds ###########
				# Evaluate the relation between substrates and products #
				Rxn = getRxncons(RxnList[RxnID],time,MetEquiv,MetList,MetIdent,EF,specialCompounds)
				RxnList[RxnID] = Rxn
				# Check reaction ID 
				if RxnID != RxnList[RxnID].ID:
					RxnEquiv[RxnID] = RxnList[RxnID].ID # Glycan Reaction : Compound Reaction
					RxnIdent[len(RxnIdent)-1] = RxnList[RxnID].ID
					RxnList[RxnList[RxnID].ID] = copy.deepcopy(RxnList[RxnID]) # Change the reference in the dictionary to account for the new ID
					tmpID = RxnList[RxnList[RxnID].ID].ID
					del RxnList[RxnID] # remove the old reaction ID
					RxnID = tmpID
				# Mass Balance the reaction
				if RxnList[RxnID].MBTest() != '0' and RxnList[RxnID].MBTest() != '1':
					AtomSubstrate = CountAtom(RxnList[RxnID].Substrate(),time,MetList,MetIdent,EF,specialCompounds) # Compounds: Substrates			
					AtomProduct = CountAtom(RxnList[RxnID].Product(),time,MetList,MetIdent,EF,specialCompounds) # Compounds: Products
					RxnList[RxnID].MBTest = lambda: str(sum([int(x[0][0])-int(x[1][0]) for x in zip(AtomSubstrate[0],AtomProduct[0])]))
				if RxnList[RxnID].MBTest() != '0':
					RxnStch = RxnBalance(RxnList[RxnID].Substrate(),RxnList[RxnID].Product(),RxnList[RxnID].GTest(),MetList,MetEquiv)
					if RxnStch[2] != 0: # it is necessary to include H to balance the reaction
						RxnH = Proton(RxnStch[2],RxnList[RxnID],time,MetIdent,MetList,EF,specialCompounds)
						if RxnStch[2] == -1: # Substrate
							RxnList[RxnID].SetSubstrate(RxnH)
						elif RxnStch[2] == 1: # Product
							RxnList[RxnID].SetProduct(RxnH)
					if RxnStch[3] != 0: # it is necessary to include H2O to balance the reaction
						RxnW = Water(RxnStch[3],RxnList[RxnID],time,MetIdent,MetList,EF,specialCompounds)
						if RxnStch[3] == -1: # Substrate
							RxnList[RxnID].SetSubstrate(RxnW)
						elif RxnStch[3] == 1: # Product
							RxnList[RxnID].SetProduct(RxnW)
					tmp1 = copy.deepcopy(RxnList[RxnID].Substrate())
					z=0
					while z < len(tmp1): 
						tmp1[z][0] = RxnStch[0][z]
						z = z+1
					RxnList[RxnID].SetSubstrate(tmp1)
					tmp2 = copy.deepcopy(RxnList[RxnID].Product())
					z=0
					while z < len(tmp2): 
						tmp2[z][0] = RxnStch[1][z]
						z = z+1
					RxnList[RxnID].SetProduct(tmp2)
				######### Define New GPR ###########	
				tmpGPR = ()
				tmpSC = ()
				for x in RxnList[RxnID].EC():
					if not x in GPRIdent:
						GPRIdent = GPRIdent + [x]
						GPRList[x] = gpr(x,time)
					tmpGPR = tmpGPR + GPRList[x].GprSubcell()[0:2]
					tmpSC = tmpSC + GPRList[x].GprSubcell()[2:4]
				RxnList[RxnID].GPR = tmpGPR
				RxnList[RxnID].Subcel = tmpSC
				######### Expand the annotations based on the cellular location ###########	
				Compartment_CL=rxnSubcel(RxnList[RxnID],RxnList_CL, MetList_CL, RxnIdent_CL, MetIdent_CL, Compartment_CL,RxnList,MetList,MetEquiv)
			print('Reaction('+str(j+1)+'/'+str(len(PathList[PathID].Reactions()))+')_Pathway'+'('+str(i+1)+'/'+str(len(Path)-1)+')')
			j = j+1	
	else:
		print(PathName+': not defined in human'+'('+str(i+1)+'/'+str(len(Path)-1)+')')
	i = i+1	

######### Genes ###########	
GeneList = {}
GeneIdent = []
g = 0
while g < len(GPRList):
#	print'g:'
#	print g
	if GPRList[GPRIdent[g]].GprSubcell():
#		List = re.findall('(\[[A-Za-z0-9]+\])', GPRList[GPRIdent[g]].GprSubcell()[1])
		List = re.findall('([A-Za-z0-9\-]+)', GPRList[GPRIdent[g]].GprSubcell()[1].replace("and","").replace("or",""))
		z = 0
		while z < len(List):
			if not List[z] in GeneIdent:	
				GeneIdent = GeneIdent + [List[z]]
				GeneList[List[z]] = gene(List[z],EnsblDB)
#			print'z:'
#			print z
			z = z+1
	g = g+1

######### Network reconstruction in SBML format ###########
import time
archi=open(Output,'w')
head = Head(ModID,ModName)
archi.write(head+'\n')
# Subcellular location
archi.write('<listOfCompartments>\n')
s=0
while s < len(Compartment_CL):	
	SLModel = DefCompart(Compartment_CL[s])
	archi.write(SLModel+'\n')
#	print's:'
#	print s
	s = s+1

archi.write('</listOfCompartments>\n')
# Compounds
archi.write('<listOfSpecies>\n')
c=0
for metID in MetList_CL:	
	CompModel = DefComp(MetList_CL[metID])
	archi.write(CompModel+'\n')
#	print'c:'
#	print c
	c = c+1

# Modifiers
m=0
for geneID in GeneList:	
	ModModel = DefMod(GeneList[geneID])
	archi.write(ModModel+'\n')
#	print'm:'
#	print m
	m = m+1

archi.write('</listOfSpecies>\n')
# Reactions
archi.write('<listOfReactions>\n')
r=0
for rxnID in RxnList_CL:	
#	print RxnList_CL[rxnID].ID
#	print  RxnList_CL[rxnID].Name()
	RxnModel = DefRxn(RxnList_CL[rxnID],MetEquiv)
	archi.write(RxnModel+'\n')
#	print'r:'
#	print r
	r = r+1

archi.write('</listOfReactions>\n')
archi.write('</model></sbml>\n')
archi.close
print('The reconstruction has been successfully written to '+Output+'\n')

print('Saving variable environment')
import pickle
import dill
with open(variablesFile,'wb') as savedVariables:
	for variable in [Compartment_CL,MetList_CL,GeneList,RxnList_CL]:
		pickle.dump(variable,savedVariables,protocol=pickle.HIGHEST_PROTOCOL)
print('Variable environment saved in '+variablesFile)



 