#!/usr/bin/python
# -*- coding: utf-8 -*-
import numpy as np
import scipy
#import sys
import re
from collections import defaultdict
#from scipy.optimize import fsolve
#from scipy.optimize import nnls 
#from scipy.sparse.linalg import lsqr
from sympy.solvers import solve
#from sympy import Symbol
#import matplotlib.pyplot as plt
from math import gcd
import numpy.matlib
#from sympy import *
import sympy
from numpy import size#,matrix,zeros
#from numpy.linalg import det
#import scipy.optimize as optimize
from scipy.optimize import linprog
#import re

""""Count the total number of each atom within reagents or products: OPTION 1""" 
def CountAtom(Reaction,time,MetList,MetIdent,EF,specialCompounds):
	from Class import compound
	Compound = {}
	CompoundList = []
	AtomCount = (['0'],['0'],['0'],['0'],['0'],['0'],['0']) # C,H,O,N,P,S,R 
	z=0
	while z < len(Reaction):
		CompoundID = Reaction[z][2]
		if not CompoundID in MetIdent:
			MetIdent = MetIdent + [CompoundID]
			MetURL = Reaction[z][1]
			MetList[CompoundID] = compound(MetURL,CompoundID,time,EF,specialCompounds)
			Compound[CompoundID] = MetList[CompoundID]
			CompoundList = CompoundList + [CompoundID]			
		else:
			Compound[CompoundID] = MetList[CompoundID]	
			CompoundList = CompoundList + [CompoundID]	
		AtomCount = [[str(int(x[0][0])+int(x[1][0])*int(Reaction[z][0]))] for x in zip(AtomCount,Compound[CompoundID].Atom3())]
		z += 1	
	return AtomCount,CompoundList

""""Glycans: Transform a glycan reaction to be MB""" 
def Reformulation(eq):
	from Function import glycan
	CompLs = list('ABCDEFGHIJKLMNOPQRSTUVWXYZ')
	#define a dictionary
	GLIdent = []
	GlList = {}
	p = 0
	while p < len(eq.split('->')):
		k = 0
		while k < len(eq.split('->')[p].split('+')):
			Gl = glycan(eq.split('->')[p].split('+')[k])
			g = 0
			while g < len(Gl):
				if not Gl[g][0][0] in GLIdent:
					GLIdent = GLIdent + [Gl[g][0][0]]
					GlList[Gl[g][0][0]] = CompLs.pop(0)				
				g = g + 1 			
			k = k +1 
		p = p + 1
	#Transform Substrates notation
	Sb = ''
	p = 0
	while p < 1:
		k = 0
		while k < len(eq.split('->')[p].split('+')):
			GlF = glycan(eq.split('->')[p].split('+')[k])
			g = 0
			c = ''
			while g < len(GlF):
				a = GlF[g][0][0].replace(GlF[g][0][0],GlList[GlF[g][0][0]])
				b = GlF[g][0][1]
				c = c+str(a)+str(b)
				g = g + 1
			Sb = Sb+' + '+c
			k = k + 1
		p = p + 1				
	#Transform Products notation
	Pr = ''
	p = 1
	while p < 2:
		k = 0
		while k < len(eq.split('->')[p].split('+')):
			GlF = glycan(eq.split('->')[p].split('+')[k])
			g = 0
			c = ''
			while g < len(GlF):
				a = GlF[g][0][0].replace(GlF[g][0][0],GlList[GlF[g][0][0]])
				b = GlF[g][0][1]
				c = c+str(a)+str(b)
				g = g + 1
			Pr = Pr+' + '+c
			k = k + 1
		p = p + 1
	# Transform reaction notation
	SP = Sb[3:]+' -> '+Pr[3:]
	return SP

""""Mass Balance for molecular formula: OPTION 2""" 
def MBCore(eq):
	Ls = list('abcdefghijklmnopqrstuvwxyz')
	LS = len(eq.split('->')[0].split('+'))
	#Mass Balance
	Ss,Os,Es,a,i=defaultdict(list),Ls[:],[],1,1
	for p in eq.split('->'):
		for k in p.split('+'):
			c = [Ls.pop(0), 1]
			for e,m in re.findall('([A-Z][a-z]?)([0-9]*)',k):
				m = 1 if m == '' else int(m)
				a*= m
				d = [c[0],c[1]*m*i]
				Ss[e][:0],Es[:0] = [d],[[e,d]]
		i=-1
	Ys = dict((s,eval('sympy.Symbol("'+s+'")')) for s in Os if s not in Ls)
	Qs = [eval('+'.join('%d*%s'%(c[1],c[0]) for c in Ss[s]),{},Ys) for s in Ss]+[Ys['a']-a]
	k = solve(Qs,*Ys)
	BadKTest = [x for x in [str(k[x]<=0) for x in [x for x in k]] if "True" in x]
	if not k or BadKTest or len(k)<len(Ys): # The system has no solution or not a single solution
		SubsStch = ''
		ProdStch = ''
	else:
		N = [k[Ys[s]] for s in sorted(Ys)]
		g = N[0]
		for a1, a2 in zip(N[0::2],N[1::2]):g = gcd(g,a2)
		N = [x/g for x in N]
		SubsStch = N[0:LS]
		ProdStch = N[LS:len(N)]
	return SubsStch , ProdStch

""""Transform equation to matrix""" 
def eq2mat(eq):
	#Transform Equation to Matrix
	Subs = [x.split(' + ')  for x in eq.split(' -> ')][0]
	Prod = [x.split(' + ')  for x in eq.split(' -> ')][1]
	Met = Subs+Prod
	a = [re.findall('[A-Z]',x) for x in Met]
	AtomList = []
	for j in a:
		for x in j:
			if not x in AtomList:
				AtomList = AtomList + [x]
	Matrix = numpy.zeros(shape=(len(AtomList),len(Met)))
	i = 0
	while i < len(AtomList): #loop for atoms (row)	
		j = 0
		while j < len(Met): #loop for compounds (column)
			AtomJth = re.findall(AtomList[i]+'([0-9]+)',Met[j])
			if not AtomJth:
				AtomJth = re.findall(AtomList[i],Met[j])
				if AtomJth:
					AtomJth = [1]
				else:
					AtomJth = [0]
#			if Met[j] in Prod: 
#				Matrix[i,j] = str(int(AtomJth[0])*(-1))
#			else:
#				Matrix[i,j] = AtomJth[0]
			Matrix[i,j] = AtomJth[0]
			j += 1
		i += 1	
	return Matrix

""""Define null space""" 
def nullity(Matrix):
	Matrix=Matrix.astype(float)
	Matrix2 =Matrix.tolist()
	#Calculate the nullity or dimentionMallity
	rank_m = np.linalg.matrix_rank(Matrix2, tol=None)
	nullity = len(Matrix2[0])-rank_m
	if nullity != 0 or len(Matrix2[0]) != len(Matrix2):
		#Calculate Linearly independent Matrix
		rank_ref = 1
		R_independent = Matrix[0]
		R2 = Matrix[0]
		i=1
		while i < len(Matrix2): # antes Matrix2[0]
			R2 = np.vstack([R2, Matrix[i,:]])
			rank_ith = np.linalg.matrix_rank(R2, tol=None)
			if rank_ith <= rank_m and rank_ith != rank_ref:
				rank_ref = rank_ith
				R_independent = np.vstack([R_independent, Matrix[i,:]])
			i += 1
		#Extended matrix
		ExpMatrix = [[0 for col in range(len(Matrix2[0]))] for row in range(nullity)]
		if ExpMatrix:
			c=0
			while c < np.shape(ExpMatrix)[0]:
				g = 0
				while g <= c:
					ExpMatrix[c][len(Matrix2[0])-(g+1)]=1
					g = g+1
				c = c+1
			ExpMatrix2 = np.vstack([R_independent, ExpMatrix])
		else:
			ExpMatrix2 = R_independent
	else:
		ExpMatrix2 = Matrix
		R_independent = Matrix
	return ExpMatrix2 , R_independent

""""Inverse Matrix""" 
def inv(A):
	#Cofactor Matrix
	MC = numpy.zeros(shape=(len(A),len(A)))
	r = 1
	for i in range(size(A[0])):
		for j in range(size(A[1])):
			cof = scipy.delete(scipy.delete(A, i, 0), j, 1)
			MC[i,j] = numpy.linalg.det(cof)*r
			if abs(MC[i,j]) < 0.001:
				MC[i,j] = 0.
			r = -1*r
	#Adjunt Matrix
	MADJ=MC.transpose() # Matriz adjunta 
	#Determinant
	determ = numpy.linalg.det(A)
	#Inverse Matrix
	IM = 1/determ*(MADJ) # inverse_matrix = 1/det(A)*adjunt_matrix where adjunt_matrix = transposed_cofactor_matrix
	#np.linalg.inv(A)
	return IM

""""Mass Balance for molecular formula REM approach: OPTION 3""" 
def MB_REM(eq):
	# equaction to matrix
	M = eq2mat(eq)
	# determine the null space 
	A = nullity(M)	 
	# determine the inverse matrix in order to get the solution
	Solution = inv(A[0])[:,len(A[0])-1] # the last column of the inverse matrix A
	# Solution = inv(nullity(eq2mat(eq)))[:,len(A[0])-1] 
	# If not solution then reduce original Matrix to Row-echelon form
	if not Solution.all(): # np.prod(Solution) == 0:
		REM = np.array(sympy.Matrix(M).rref()[0])
		REM = REM[~np.all(REM == 0, axis=1)]
		A = nullity(REM)
		Solution = inv(A[0])[:,len(A[0])-1]
	#Normalize results
	#Solution = abs(Solution)/min(abs(Solution))
	BadSolTest = [s for s in Solution.tolist() if not str(Solution.tolist()).isdigit()]
	if not Solution.all() or BadSolTest:
		SubsStch = ''
		ProdStch = ''
	else:
		Solution = abs(Solution)/min(abs(Solution))
		LS = len(eq.split('->')[0].split('+'))
		SubsStch = Solution[0:LS].tolist()
		ProdStch = Solution[LS:len(Solution)].tolist()
	return SubsStch , ProdStch

""""Mass Balance using LP approach: OPTION 4"""
def MB_LP(eq):
	A =  eq2mat(eq).tolist() # Matrix
	C_subs = numpy.ones(shape=(1,len(eq.split("->")[0].split("+")))).tolist()[0]
	C_prod = (numpy.ones(shape=(1,len(eq.split("->")[1].split("+"))))*(-1)).tolist()[0]
	C =C_subs+C_prod # array to minimize
	B = 0
	B = (B,)*len(A) # equaly array
	# boundaries
	y=0
	for x in range(0,len(C_subs)):
		locals()['bound%s' % x] = (1,100)	
		y += 1	
	for x in range(y,y+len(C_prod)):
		locals()['bound%s' % x] = (-100,-1)	
		y += 1	
	boundaries = [locals()['bound%s' % x] for x in range(0,y)]
	# LP solver
	res = linprog(C, A_eq=A, b_eq=B, bounds=boundaries,options={"disp": False})
	if not res.success:
		SubsStch = ''
		ProdStch = ''
	else:
		Solution = abs(res.x)/min(abs(res.x))
		LS = len(eq.split('->')[0].split('+'))
		SubsStch = Solution[0:LS].tolist()
		ProdStch = Solution[LS:len(Solution)].tolist()
	return SubsStch , ProdStch 

""""Reaction Balance for molecular formula"""  	
def RxnBalance(Substrate,Product,Gtest,MetList,MetEquiv):
	ListOfFunc = [MBCore, MB_REM, MB_LP]
	#Buiding the metabolic reaction based on Metabolite ID
	if Gtest == '1':# and Gtest != '0':
		s = 0
		S = ''
		while s < len(Substrate):
			if Substrate[s][2] in MetEquiv:
				S = S+' + '+MetList[MetEquiv[Substrate[s][2]]].Formula2() 
			else:
				S = S+' + '+MetList[Substrate[s][2]].Formula2() 
			s = s + 1
		S = S[3:].replace(" +  + "," + ")
		p = 0
		P = ''
		while p < len(Product):
			if Product[p][2] in MetEquiv:
				P = P+' + '+MetList[MetEquiv[Product[p][2]]].Formula2() 
			else:
				P = P+' + '+MetList[Product[p][2]].Formula2() 
			p = p + 1
		P = P[3:].replace(" +  + "," + ")
		eq0 = S+" -> "+P
		eq = Reformulation(eq0)
	if Gtest != '1':# and Gtest != '0':
		s = 0
		S = ''
		while s < len(Substrate):
			if Substrate[s][2] in MetEquiv:
				S = S+' + '+MetList[MetEquiv[Substrate[s][2]]].Formula1() 
			else:
				S = S+' + '+MetList[Substrate[s][2]].Formula1() 
			s = s + 1
		S = S[3:].replace(" +  + "," + ")
		p = 0
		P = ''
		while p < len(Product):
			if Product[p][2] in MetEquiv:
				P = P+' + '+MetList[MetEquiv[Product[p][2]]].Formula1() 
			else:
				P = P+' + '+MetList[Product[p][2]].Formula1() 
			p = p + 1
		P = P[3:].replace(" +  + "," + ")
		eq0 = S+" -> "+P
		eq = eq0
	if re.findall('\)n', eq): # check if it is a general formula
		eq = re.sub('\)n','',re.sub('\(','',re.sub('\)n[A-Za-z0-9]+','',eq)))
	# Balance the biochemical reaction
	MB = ('', '')
	i = 0
	while not MB[0] and i < len(ListOfFunc):
		MB = ListOfFunc[i](eq)
		AddH = 0 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
		AddH2O = 0 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it				
		if not MB[0] and not re.findall("H[^A-Z0-9]|[^A-Z0-9]H$|^[H][^A-Z0-9]",eq): # not H in the original equation
			# Add H to substrates
			MB = ListOfFunc[i](eq.replace("->"," + H ->"))
			AddH = -1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
			AddH2O = 0 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it
			# Add H to products
			if not MB[0]:
				MB = ListOfFunc[i](eq.replace("->","-> H + "))
				AddH = 1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
				AddH2O = 0 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it	
		if not MB[0] and not re.findall("H2O[^A-Z0-9]|[^A-Z0-9]H2O$|^[H2O][^A-Z0-9]",eq): # not H2O in the original equation
			# Add H2O to substrates
			MB = ListOfFunc[i](eq.replace("->"," + H2O ->"))
			AddH = 0 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
			AddH2O = -1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it
			# Add H2O to products
			if not MB[0]:
				MB = ListOfFunc[i](eq.replace("->","-> H2O + "))
				AddH = 0 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
				AddH2O = 1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it	
		if not MB[0] and not re.findall("H[^A-Z0-9]|[^A-Z0-9]H$|^[H][^A-Z0-9]",eq) and not re.findall("H2O[^A-Z0-9]|[^A-Z0-9]H2O$|^[H2O][^A-Z0-9]",eq):
			# Add H2O and H to substrates
			MB = ListOfFunc[i](eq.replace("->"," + H2O + H ->"))
			AddH = -1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
			AddH2O = -1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it
			if not MB[0]:
				# Add H2O and H to products
				MB = ListOfFunc[i](eq.replace("->","-> H2O + H + "))
				AddH = 1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
				AddH2O = 1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it	
				if not MB[0]:
					# Add H2O to products and H to substrates
					MB = ListOfFunc[i](eq.replace("->"," + H -> H2O + "))
					AddH = -1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
					AddH2O = 1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it	
					if not MB[0]:
						# Add H2O to substrates and H to products
						MB = ListOfFunc[i](eq.replace("->"," + H2O -> H + "))
						AddH = 1 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
						AddH2O = -1 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it
		#print i
		i += 1
	metIni = len(Substrate)+len(Product)
	metCalc = len(MB[0]+MB[1])-abs(AddH)-abs(AddH2O)
	CalcTest = metCalc-metIni
	if not MB[0] or CalcTest != 0:
		MB = ([int(x[0]) for x in Substrate],[int(x[0]) for x in Product])
		AddH = 0 # In case it is necessary to add H+, and H+ compound has not been previously added into the model, this flag is used to include it
		AddH2O = 0 # In case it is necessary to add H2O, and H2O compound has not been previously added into the model, this flag is used to include it
	return MB[0] , MB[1], AddH, AddH2O

""""Proton""" 
def Proton(isH,Reaction,time,MetIdent,MetList,EF,specialCompounds):
	from Class import compound

	if isH != 0:
		CompoundID = 'C00080'
		MetURL = 'http://www.genome.jp/dbget-bin/www_bget?cpd:C00080'
		if not CompoundID in MetIdent: # if H+ is not in the list of compounds, include it
			MetIdent = MetIdent + [CompoundID]
			MetList[CompoundID] = compound(MetURL,CompoundID,time,EF,specialCompounds)
			MetList[CompoundID].AssRxn1 =  lambda: ''
			MetList[CompoundID].AssRxn2 =  lambda: ''
			MetList[CompoundID].AssRxn3 =  lambda: ''
		if isH < 0: # a H+ is added to substrates
			AddMet = Reaction.Substrate() + [[1,'http://www.genome.jp/dbget-bin/www_bget?cpd:C00080', 'C00080']]
		elif isH > 0: # a H+ is added to products
			AddMet = Reaction.Product() + [[1,'http://www.genome.jp/dbget-bin/www_bget?cpd:C00080', 'C00080']]
#	else:
#		Substrate = Reaction.Substrate()
#		Product = Reaction.Product()		
	return AddMet

""""Water""" 
def Water(isW,Reaction,time,MetIdent,MetList,EF,specialCompounds):
	from Class import compound

	if isW != 0:
		CompoundID = 'C00001'
		MetURL = 'http://www.genome.jp/dbget-bin/www_bget?cpd:C00001'
		if not CompoundID in MetIdent: # if H+ is not in the list of compounds, include it
			MetIdent = MetIdent + [CompoundID]
			MetList[CompoundID] = compound(MetURL,CompoundID,time,EF,specialCompounds)
			MetList[CompoundID].AssRxn1 =  lambda: ''
			MetList[CompoundID].AssRxn2 =  lambda: ''
			MetList[CompoundID].AssRxn3 =  lambda: ''
		if isW < 0: # a H+ is added to substrates
			AddMet = Reaction.Substrate() + [[1,'http://www.genome.jp/dbget-bin/www_bget?cpd:C00001', 'C00001']]
		elif isW > 0: # a H+ is added to products
			AddMet = Reaction.Product() + [[1,'http://www.genome.jp/dbget-bin/www_bget?cpd:C00001', 'C00001']]
#	else:
#		Substrate = Reaction.Substrate()
#		Product = Reaction.Product()		
	return AddMet

