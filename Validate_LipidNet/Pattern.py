#!/usr/bin/python
# -*- coding: utf-8 -*-
#import urllib2
import re
#import numpy as np
#from scipy import linalg
import time
import copy
############### Head ############### 
def Head(ModID,ModName):
	head = '<?xml version="1.0" encoding="UTF-8" ?><sbml xmlns="http://www.sbml.org/sbml/level2/version3" level="2" version="3"><model metaid="metaid_'+ModID+'" id="'+ModID+'" name="'+ModName+'"><notes><body xmlns="http://www.w3.org/1999/xhtml"><p>This SBML representation of the Homo sapiens generic metabolic network is made available under the Creative Commons Attribution-Share Alike 3.0 Unported Licence (see <a href="http://www.creativecommons.org">www.creativecommons.org</a>).</p></body></notes><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#metaid_'+ModID+'"><dc:creator rdf:parseType="Resource"><rdf:Bag><rdf:li rdf:parseType="Resource"><vCard:N rdf:parseType="Resource"><vCard:Family>Marin de Mas</vCard:Family><vCard:Given>Igor</vCard:Given></vCard:N><vCard:EMAIL>igor.marin@csic.idaea.es</vCard:EMAIL><vCard:ORG><vCard:Orgname>IDAEA-CSIC, Spain</vCard:Orgname></vCard:ORG></rdf:li></rdf:Bag></dc:creator><dcterms:created rdf:parseType="Resource"><dcterms:W3CDTF>'+time.strftime("\%d\%m\%Y,\%H:\%M:\%S")+'</dcterms:W3CDTF></dcterms:created><dcterms:modified rdf:parseType="Resource"><dcterms:W3CDTF>'+time.strftime("%d/%m/%Y,%H:%M:%S")+'</dcterms:W3CDTF></dcterms:modified><bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:9606" /></rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation><listOfUnitDefinitions><unitDefinition id="mmol_per_gDW_per_hr"><listOfUnits><unit kind="mole" scale="-3"/><unit kind="second" multiplier="0.00027778" exponent="-1"/></listOfUnits></unitDefinition></listOfUnitDefinitions>'
	return head

############### Subcel. Loc ############### 
def DefCompart(CSL):
	if len(re.sub(' $','',re.sub('^ ','',CSL)).split(" "))>1: 
		ID = (CSL.split(" ")[0][0]+CSL.split(" ")[1][0]).lower().replace(" ","")
	else:
		if len(CSL.split(" "))>1: 
			ID = CSL[0:3].lower().replace(" ","")
		else:
			ID = CSL[0:2].lower().replace(" ","")
#	if len(CSL.split(" "))>1: 
#		ID = (CSL.split(" ")[0][0]+CSL.split(" ")[1][0]).lower().replace(" ","")
#	else:
#		ID = CSL[0:2].lower().replace(" ","")
#	ID = CSL[0:2].lower()
	GO = '0005576'
	CL = '<compartment metaid="metaid_C_'+ID+'" id="C_'+ID+'" name="'+CSL+'" spatialDimensions="3" sboTerm="SBO:0000290"><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#metaid_C_'+ID+'"><bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:obo.go:GO:'+GO+'"/></rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation></compartment>'
	return CL

############### Compound ############### 
def DefComp(Comp):
	CompID = Comp.ID1	
	#CompIDRef = '<rdf:li rdf:resource="urn:miriam:kegg.compound:'+CompID.split('_')[0]+'" />'
	CompName = Comp.Name().replace("&","").replace(";","")
	Comparment = Comp.Subcel[0:2].lower()
	Formula = Comp.Formula1()
	PubChem = Comp.PubChem() # NO
	if PubChem:
		PubChemID = '<rdf:li rdf:resource="urn:miriam:obo.PubChem:PubChem:'+PubChem+'" />'
	else:
		PubChemID = ''
	CheBI = Comp.CheBI()
	if CheBI:
		CheBIID = '<rdf:li rdf:resource="urn:miriam:obo.chebi:CHEBI:'+CheBI+'" />'
	else:
		CheBIID = ''
	LIPIDMAPS =  Comp.LIPIDMAPS()
	if LIPIDMAPS:
		LIPIDMAPSID = '<rdf:li rdf:resource="urn:miriam:lipidmaps:'+LIPIDMAPS+'" />'
	else:
		LIPIDMAPSID = ''
	LipidBank =  Comp.LipidBank() # NO
	if LipidBank:
		LipidBankID = '<rdf:li rdf:resource="urn:miriam:obo.LipidBank:LipidBank:'+LipidBank+'" />'
	else:
		LipidBankID = ''
	if Comp.ID1[0] == 'C':
		Kegg = '<rdf:li rdf:resource="urn:miriam:kegg.compound:'+re.findall('C[0-9]+',Comp.ID1)[0]+'" />'
	elif Comp.ID1[0] == 'G':
		Kegg = '<rdf:li rdf:resource="urn:miriam:kegg.compound:'+re.findall('G[0-9]+',Comp.ID1)[0]+'" />'
	else:
		Kegg = ''
	ID = Kegg + PubChemID + CheBIID + LIPIDMAPSID + LipidBankID
	ModelComp = '<species metaid="metaid_M_'+CompID+'" id="M_'+CompID+'" name="'+CompName+'" compartment="C_'+Comparment+'" boundaryCondition="false" sboTerm="SBO:0000299"><notes><body xmlns="http://www.w3.org/1999/xhtml"><p>FORMULA:' +Formula+'</p></body></notes><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#metaid_M_'+CompID+'"><bqbiol:is><rdf:Bag>'+ID+'</rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation></species>'
	return ModelComp

############### Modifier ############### 
def DefMod(Gene):
	if Gene.Name():
		GeneID = Gene.Name().replace("[","").replace("]","")
	else:
		GeneID = ''
	if Gene.Ensg():
		GeneEnsbl = Gene.Ensg()
	else:
		GeneEnsbl = ''
	if Gene.Entrez():
		GeneEntrez = Gene.Entrez()
	else:
		GeneEntrez = ''
	Comparment = 'cy'
	ModelMod = '<species metaid="metaid_E_'+GeneID+'" id="E_'+GeneID+'" name="'+GeneEnsbl+'" compartment="C_'+Comparment+'" sboTerm="SBO:0000014"><notes><body xmlns="http://www.w3.org/1999/xhtml"><p>SHORT NAME: '+GeneID+'</p></body></notes><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#metaid_E_'+GeneID+'"><bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:'+GeneEnsbl+'" /><rdf:li rdf:resource="urn:miriam:'+GeneEntrez+'" /></rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation></species>'
	return ModelMod	

############### Reaction ############### 
def DefRxn(Rxn,MetEquiv):
	RxnID = Rxn.ID
	RxnName = Rxn.Name()#.replace(";","")
	if RxnName:
		RxnName = Rxn.Name()[0]#.replace(";","")
	if not RxnName: 
		RxnName = RxnID
	else:
		if len(RxnName) < 2 and Rxn.Name()[1]:
			RxnName = Rxn.Name()[1]#.replace(";","")
		else:
			RxnName = Rxn.Name()[0]#.replace(";","")
#		RxnName = Rxn.Name()[0]#.replace(";","")
	#Comparment = Rxn.Subcel[0:2].lower()
	RxnEC = Rxn.EC()
	if RxnEC:
		RxnEC = RxnEC[0]
	else: 
		RxnEC = ''
	RxnTermodyn = Rxn.Termodyn()
	if RxnTermodyn == 'irreversible':
		RxnRev = 'false'
		lb = '0'
	else:
		RxnRev = 'true'
		lb = '-1000.00000000'
	RxnPathway = Rxn.Pathway()
	S = []
	corrected_susbtrate = []  #coorective patch to have the rght substrates IDs in RxnList_CL
	for x in Rxn.Substrate():
		met = x[2].split("_")[0]
		cl = x[2].split("_")[1]
		if met in MetEquiv:
			corrected_x2 = str(MetEquiv[met])+"_"+str(cl)
			S = S + [[corrected_x2,str(x[0])]]
			
		else:
			corrected_x2 = str(met)+"_"+str(cl)
			S = S + [[corrected_x2,str(x[0])]]
		corrected_x = copy.deepcopy(x)
		corrected_x[2] = corrected_x2
		corrected_susbtrate.append(corrected_x)
	Rxn.SetSubstrate(corrected_susbtrate)
	RxnSubstrate =  ['<speciesReference species="M_'+x[0]+'" stoichiometry="'+str(x[1])+'"/>' for x in S] # ID + Stoichometry
#	RxnSubstrate =  ['<speciesReference species="M_'+x[2]+'" stoichiometry="'+str(x[0])+'"/>' for x in Rxn.Substrate] # ID + Stoichometry
	SubsRef = ''
	z = 0
	while z < len(RxnSubstrate):
		SubsRef = SubsRef + RxnSubstrate[z]
		z = z+1
	P = []
	corrected_product = []  #coorective patch to have the rght substrates IDs in RxnList_CL
	for x in Rxn.Product():
		met = x[2].split("_")[0]
		cl = x[2].split("_")[1]
		if met in MetEquiv:
			corrected_x2 = str(MetEquiv[met])+"_"+str(cl)
			P = P + [[corrected_x2,str(x[0])]]
		else:
			corrected_x2 = str(met)+"_"+str(cl)
			P = P + [[corrected_x2,str(x[0])]]
		corrected_x = copy.deepcopy(x)
		corrected_x[2] = corrected_x2
		corrected_product.append(corrected_x)
	Rxn.SetProduct(corrected_product)
	RxnProduct =  ['<speciesReference species="M_'+x[0]+'" stoichiometry="'+str(x[1])+'"/>' for x in P] # ID + Stoichometry
# 	RxnProduct =  ['<speciesReference species="M_'+x[2]+'" stoichiometry="'+str(x[0])+'"></speciesReference>' for x in Rxn.Product] # ID + Stoichometry
	ProdRef = ''
	z = 0
	while z < len(RxnProduct):
		ProdRef = ProdRef + RxnProduct[z]
		z = z+1 
	RxnGPRIdent = Rxn.GPR  
	if RxnGPRIdent[0].replace("[","").replace("]",""):    
#		RxnGPR = ['<modifierSpeciesReference species="E_'+x+'"/>' for x in re.findall('\[([A-Za-z0-9*]+)\]', Rxn.GPR[1])]
		RxnGPR = ['<modifierSpeciesReference species="E_'+x+'"/>' for x in re.findall('([A-Za-z0-9\-]+)', Rxn.GPR[1].replace("and","").replace("or",""))]
		ModRef = ''
		z = 0
		while z < len(RxnGPR):
			ModRef = ModRef + RxnGPR[z]
			z = z+1   
		GeneAss = RxnGPRIdent[0].replace("[","(").replace("]",")")
	else:
		ModRef = ''
		GeneAss = ''
	ModelRxn = '<reaction metaid="metaid_R_HMR_'+RxnID+'" id="R_HMR_'+RxnID+'" name="'+RxnName+'" reversible="'+RxnRev+'" sboTerm="SBO:0000176"><notes><body xmlns="http://www.w3.org/1999/xhtml"><p>SUBSYSTEM:'+RxnPathway+'</p></body></notes><annotation><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#metaid_R_HMR_'+RxnID+'"><bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:ec-code:EC:'+RxnEC+'"/></rdf:Bag></bqbiol:is></rdf:Description></rdf:RDF></annotation><listOfReactants>'+SubsRef+'</listOfReactants><listOfProducts>'+ProdRef+'</listOfProducts><listOfModifiers>'+ModRef+'</listOfModifiers><kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>FLUX_VALUE</ci></math><listOfParameters><parameter id="LB_R_HMR_'+RxnID+'" name="LOWER_BOUND" value=" '+lb+'" units="mmol_per_gDW_per_hr"/><parameter id="UB_R_HMR_'+RxnID+'" name="UPPER_BOUND" value="1000.00000000" units="mmol_per_gDW_per_hr"/><parameter id="OBJ_R_HMR_'+RxnID+'" name="OBJECTIVE_COEFFICIENT" value="0.00000000" units="dimensionless"/><parameter id="FLUX_VALUE" value="0.00000000" units="mmol_per_gDW_per_hr"/></listOfParameters></kineticLaw><geneassociation>'+GeneAss+'</geneassociation></reaction>'
	return ModelRxn



