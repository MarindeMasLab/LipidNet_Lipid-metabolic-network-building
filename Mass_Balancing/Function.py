#!/usr/bin/python
# -*- coding: utf-8 -*-
import urllib.request, urllib.error, urllib.parse#,cookielib
import re
import urllib.request, urllib.parse, urllib.error
import requests
#import numpy as np
#from scipy import linalg
import copy
import time
#from itertools import groupby

####################### Warm up ####################### 
""""Download a HTML code""" 
def getHtml(url,timeout,referer=False, file_data=[], additional_data={}):
    try:
        if additional_data:
            url += '?' + urllib.parse.urlencode(additional_data)
        if file_data:
            with open(file_data[1], 'rb') as f:
                response = requests.post(url, files={file_data[0]: f})
                return response.text
        else:
            req = urllib.request.Request(url)
        if referer:
            req.add_header('Referer', referer)
        return urllib.request.urlopen(req).read()
    except Exception as e:
        print('Exception "'+str(e)+'" in getHtml with URL "'+url+'"')
        time.sleep(timeout)
        return ''
    return ''

""""Download a HTMLS code""" 
def getHtmlS(url,timeout):
    try:
        hdr = {'User-Agent': 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.11 (KHTML, like Gecko) Chrome/23.0.1271.64 Safari/537.11',
       'Accept': 'text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8',
#       'Accept-Charset': 'ISO-8859-1,utf-8;q=0.7,*;q=0.3',
       'Accept-Encoding': 'none',
       'Accept-Language': 'en-US,en;q=0.8',
       'Connection': 'keep-alive'}
        req = urllib.request.Request(url,headers=hdr)
        return urllib.request.urlopen(req).read()
    except Exception as e:
        time.sleep(timeout)
        print('Exception "'+str(e)+'" in getHtml with URL "'+url+'"')
        return ''
    return ''

""""Multiple Replacement"""  
def multiple_replace(dict, text):
    # Create a regular expression  from the dictionary keys
    regex = re.compile("(%s)" % "|".join(map(re.escape, list(dict.keys()))))
    # For each match, look-up corresponding value in dictionary
    return regex.sub(lambda mo: dict[mo.string[mo.start():mo.end()]], text)

"""Generate strings contained in nested (), indexing i = level"""
def ParseNestedParen(string, level):
    if len(re.findall("\[", string)) == len(re.findall("\]", string)):
        LeftRightIndex = [x for x in zip(
        [Left.start()+1 for Left in re.finditer('\[', string)],
        reversed([Right.start() for Right in re.finditer('\]', string)]))]
    elif len(re.findall("\[", string)) > len(re.findall("\]", string)):
        return ParseNestedParen(string + ']', level)
    elif len(re.findall("\[", string)) < len(re.findall("\]", string)):
        return ParseNestedParen('[' + string, level)
    else:
        return 'fail'
    return [string[LeftRightIndex[level][0]:LeftRightIndex[level][1]]]

####################### Path Ident. ####################### 
""""Path: Extract the links from a HTML page"""  
def getLinkPath(page):
    try:
        urls0 = re.findall(r'name="rn:(R[0-9]+)" type="([a-z]+)', page)
        urls1 = [ x[0].replace("R" , "http://www.kegg.jp/dbget-bin/www_bget?rn:R") for x in urls0 ]
        urls21 = re.findall(r'name="cpd:(C[0-9]+)" type="compound"\n.*link="([a-zA-Z0-9\:\.\+\-\_\?\/]+)', page)
        urls22 = re.findall(r'name="gl:(G[0-9]+)" type="compound"\n.*link="([a-zA-Z0-9\:\.\+\-\_\?\/]+)', page)
        urls2 = urls21+urls22
        urls3 = list(zip(urls0, urls1))
        return urls2 , urls3
    except Exception as e:
        print(e)
        return ''

####################### Reaction Ident. #######################
""""Reaction: Extract the links from a HTML page""" 
def getReacParam(page,time):
    try:
        urls0 = page.replace("href=\"" , "http://www.genome.jp")
        ID = re.findall(r'KEGG REACTION: ([A-Z0-9]+)', urls0)[0]
        #Associated compounds and links
#		urls11 = re.findall(r'(http://www.genome.jp[^\'" >]+).>(C\w+)<', urls0)  #Associated compounds and links
#		urls12 = re.findall(r'(http://www.genome.jp[^\'" >]+).>(G\w+)<', urls0)  #Associated compounds and links
#		urls1 = urls11+urls12
        a0 = urls0.replace("\n","").replace("<tr><th","\n<tr><th").replace("</td></tr>","</td></tr>\n")
        b0 = re.findall(r'<nobr>Equation</nobr>.*', a0)
        urls11 = [('http://www.genome.jp/dbget-bin/www_bget?cpd:'+str(x),str(x)) for x in sorted(set(re.findall(r'C[0-9]+',b0[0])))]
        urls12 = [('http://www.genome.jp/dbget-bin/www_bget?gl:'+str(x),str(x)) for x in sorted(set(re.findall(r'G[0-9]+',b0[0])))]
        urls1 = urls11+urls12
        #Associated reagents and links
#		a1 = re.findall(r'(hidden">.*<a http://www.genome.jp[^\'" >]+.*</a><br>)', urls0)[0]
#		b1 = re.findall(r'(.*)&lt',a1)[0]
#		c1 = b1.replace(" ","").replace("hidden\">","</a>").replace("</a><","</a>1<").replace(">+<",">+1<").replace(">+",">").replace(">n<",">1<")
#		urls21 = re.findall(r'</a>([0-9]+)<a(http://www.genome.jp[^\'" >]+)">(C[0-9]+)',c1)
#		urls22 = re.findall(r'</a>([0-9]+)<a(http://www.genome.jp[^\'" >]+)">(G[0-9]+)',c1)
        a1 = re.findall(r'(.*)&lt',b0[0])[0]
        b1 = a1.replace(" ","").replace("hidden\">","</a>").replace("</a><","</a>1<").replace(">+<",">+1<").replace(">+",">").replace(">n<",">1<")
        c11 = re.sub('<ahttp://www.genome\.jp/dbget-bin/www_bget\?cpd:C[0-9]+','',b1).replace(">C",">1C").replace(">","\n")
        d11 = ''
        if c11: d11 = re.findall(r'([0-9]+)(C[0-9]+)',c11)
        urls21 = [(str(x[0]),'http://www.genome.jp/dbget-bin/www_bget?cpd:'+str(x[1]),str(x[1])) for x in d11]
        c12 = re.sub('<ahttp://www.genome\.jp/dbget-bin/www_bget\?gl:G[0-9]+','',b1).replace(">G",">1G").replace(">","\n")
        d12 = ''
        if c12: d12 = re.findall(r'([0-9]+)(G[0-9]+)',c12)
        urls22 = [(str(x[0]),'http://www.genome.jp/dbget-bin/www_bget?gl:'+str(x[1]),str(x[1])) for x in d12]
        urls2 = urls21+urls22
        #Associated products and links
#		a2 = re.findall(r'(hidden">.*<a http://www.genome.jp[^\'" >]+.*</a><br>)', urls0)[0]
#		b2 = re.findall(r'&lt;(.*)',a2)[0]
#		c2 = b2.replace(" ","").replace("=>","</a>").replace("</a><","</a>1<").replace(">+<",">+1<").replace(">+",">").replace(">n<",">1<")
#		urls31 = re.findall(r'</a>([0-9]+)<a(http://www.genome.jp[^\'" >]+)">(C[0-9]+)',c2)
#		urls32 = re.findall(r'</a>([0-9]+)<a(http://www.genome.jp[^\'" >]+)">(G[0-9]+)',c2)
        a2 = re.findall(r'&lt;(.*)',b0[0])[0]
        b2 = a2.replace(" ","").replace("hidden\">","</a>").replace("</a><","</a>1<").replace(">+<",">+1<").replace(">+",">").replace(">n<",">1<")
        c21 = re.sub('<ahttp://www.genome\.jp/dbget-bin/www_bget\?cpd:C[0-9]+','',b2).replace(">C",">1C").replace(">","\n")
        d21 = ''
        if c21: d21 = re.findall(r'([0-9]+)(C[0-9]+)',c21)
        urls31 = [(str(x[0]),'http://www.genome.jp/dbget-bin/www_bget?cpd:'+str(x[1]),str(x[1])) for x in d21]
        c22 = re.sub('<ahttp://www.genome\.jp/dbget-bin/www_bget\?gl:G[0-9]+','',b2).replace(">G",">1G").replace(">","\n")
        d22 = ''
        if c22: d22 = re.findall(r'([0-9]+)(G[0-9]+)',c22)
        urls32 = [(str(x[0]),'http://www.genome.jp/dbget-bin/www_bget?gl:'+str(x[1]),str(x[1])) for x in d22]
        urls3 = urls31+urls32
        #Name
        a3=re.findall('<nobr>Name.*\n.*hidden">([^\n]+)<br>\n</div></div></td></tr>', urls0)
        if a3:
            b3 = a3[0].replace("<br>\n" , "").replace(" " , "_")
            #c3 = re.findall('[A-Za-z0-9\_\-\+:\/\\\]+', b3)
            #urls4 = [x.replace("_"," ").replace(";","") for x in c3]
            urls4=[b3]
        else:
            a31 = re.findall('(<nobr>Definition[\S\s]+:hidden">[A-Za-z0-9+=;,-<>& ()\[\]]+)<br>', urls0)
            if a31:
                a3 = re.findall(r':hidden\">.*:hidden\">(.*)', a31[0].split("<br>\n</div>")[0])
#			a3 = re.findall(r':hidden\">(.*)',re.findall('(<nobr>Definition[\S\s]+:hidden">[A-Za-z0-9+=;,-<>& ()\[\]]+)<br>', urls0)[0].split("<br>\n</div>")[0])
            if a3:
#				b = a[0].replace("<br>\n" , "").replace(" " , "_").replace(";" , " ")
#				c = re.findall('[A-Za-z0-9\_\-\+:\/\\\]+', b)
#				urls4 = [x.replace("_"," ") for x in c]
                urls4 = [a3[0].replace(" " , "_")]
            else:
                urls4 = ''
        #EC
#		urls5 = re.findall(r"Enzyme[\S\s]+?.*(http[a-zA-Z0-9./:?_-]+)\">([0-9.]+)", urls0)
##		if not urls5:
##			urls5 = re.findall(r"hidden\">([0-9.-]+)<br>", urls0)
#		if not urls5: # If there is not E.C. number, then check in all the databases 
#			a4 = getHtml('http://www.genome.jp/dbget-bin/get_linkdb?-t+alldb+rn:'+ID,time)
#			b4 = re.findall(r"hsa:.*EC:([0-9.]+)[\)\]]", a4)
#			if not b4:
#				b4 = re.findall(r"hsa:.*EC:([0-9.]+)", a4)
#			if b4:
#				c4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+b4[0]
#				urls5 = [[c4,b4[0]]]
#			if not urls5: # If there is not E.C. number, then check in the ortology 
#				a4 = re.findall(r"Orthology[\S\s]+?.*(http[a-zA-Z0-9./:?_-]+)\"", urls0)
#				b4 = getHtml(a4[0],time)
#				c4 = re.findall(r"hsa:([0-9]+)", b4) # check the gene
#				d4 = getHtml("http://www.genome.jp/dbget-bin/www_bget?hsa:"+c4[0],time)
#				e4 = re.findall(r"EC:([0-9.]+)[\)\]]", d4)
#				f4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+d4[0]
#				urls5 = [[f4,e4[0]]]
#				if not urls5: # If there is not E.C. number, then check in uniprot
#					a4 = re.findall(r"(http://www.uniprot.org/uniprot/[A-Za-z0-9]+)\"", d4)
#					b4 = getHtml(a4[0],time) #Uniprot
#					c4 = re.findall(r"EC:.*EC/([0-9.]+)\"", f4)
#					d4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+c4[0]
#					urls5 = [[d4,c4[0]]]
        a = urls0.replace("\n","").replace("Enzymes and Genes:","\nEnzymes and Genes:")
        b = a.replace("<nobr>Enzyme</nobr>","\n<nobr>Enzyme</nobr>").replace("</div></td></tr>","</div></td></tr>\n")
        c =  re.findall(r"(Enzyme</nobr>.*\<\/tr>)", b)
        alt = re.findall(r"hidden\">([0-9.-]+)<br>", urls0)
        urls5 = ''
        if c: urls5 = re.findall(r"(http[a-zA-Z0-9./:?_-]+)\">([0-9.]+)", c[0])
#		urls5 = re.findall(r"Enzyme[\S\s]+?.*(http[a-zA-Z0-9./:?_-]+)\">([0-9.]+)", urls0)
        if not urls5: # If there is not E.C. number, then check in all the databases
            a4 = getHtml('http://www.genome.jp/dbget-bin/get_linkdb?-t+alldb+rn:'+ID,time)
#			b4 = re.findall(r"hsa:.*EC:([0-9.]+)[\)\]]", a4)
            b4 = sorted(set(str([_f for _f in [re.findall(r"[0-9]+\.[0-9]+\.[0-9]+\.[0-9]+",x[0]) for x in [_f for _f in [re.findall(r"EC:(.*)",x) for x in [x for x in re.findall(r"hsa:.*", a4)]] if _f]] if _f]).replace("[","").replace("]","").replace("'","").split(", ")))
            if not b4:
                b4 = re.findall(r"hsa:.*EC:([0-9.]+)", a4)
                if not alt:
                    alt = re.findall(r"hsa:.*EC:([0-9.-]+)", a4)
            if b4[0]:
#				c4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+b4[0]
#				urls5 = [[c4,b4[0]]]
                urls5 = []
                for y in b4:
                    urls5 = urls5 + [['http://www.genome.jp/dbget-bin/www_bget?ec:'+str(y),str(y)]]
            del a4
            del b4
        if not urls5: # If there is not E.C. number, then check in the ortology I
            a4 = re.findall(r"Orthology.*", urls0.replace("\n","").replace("<nobr>Orthology</nobr>","\n<nobr>Orthology</nobr>").replace("</table></td></tr>","</table></td></tr>\n"))
            if a4: b4 = re.findall('>([0-9\.]+)</a>',a4[0])
            if b4:
                urls5 = []
                for y in b4:
                    urls5 = urls5 + [['http://www.genome.jp/dbget-bin/www_bget?ec:'+str(y),str(y)]]
        if not urls5: # If there is not E.C. number, then check in the ortology II
            a4 = re.findall(r"Orthology[\S\s]+?.*(http[a-zA-Z0-9./:?_-]+)\"", urls0)
            if a4:
                b4 = getHtml(a4[0],time)
                c4 = re.findall(r"hsa:([0-9]+)", b4) # check the gene
                del b4
                if c4:
                    d4 = getHtml("http://www.genome.jp/dbget-bin/www_bget?hsa:"+c4[0],time)
                    e4 = re.findall(r"EC:([0-9.]+)[\)\]]", d4)
                    if not alt:
                        alt = re.findall(r"EC:([0-9.-]+)[\)\]]", d4)
                    if e4:
                        f4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+d4[0]
                        urls5 = [[f4,e4[0]]]
                        del f4
                    del e4
            if not urls5:
                d4 = ''
            del a4
        if not urls5: # If there is not E.C. number, then check in uniprot
            if d4:
                a4 = re.findall(r"(http://www.uniprot.org/uniprot/[A-Za-z0-9]+)\"", d4)
                if a4:
                    b4 = getHtml(a4[0],time) #Uniprot
                    c4 = re.findall(r"EC:.*EC/([0-9.]+)\"", b4)
                    if c4:
                        d4 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+c4[0]
                        urls5 = [[d4,c4[0]]]
        if not urls5: # If there is not E.C. number, then check in pair reaction in KEGG
            if re.findall(r'<nobr>RPair</nobr>', urls0):
                a4 = urls0.replace("\n","").replace("Enzymes and Genes:","\n<nobr>RPair</nobr>").replace("</table></td></tr>","</table></td></tr>\n")
                b4 = re.findall(r'<nobr>RPair</nobr>.*', a4)[0].replace("http","\nhttp")
                c4 = re.findall(r'(http.*)">RP',b4)
                if c4:
                    urls5  = []
                    for x in c4:
                        d4 = getHtml(x,time)
                        e4 = d4.replace("\n","").replace("Enzymes and Genes:","\nEnzymes and Genes:")
                        f4 = e4.replace("<nobr>Enzyme</nobr>","\n<nobr>Enzyme</nobr>").replace("</div></td></tr>","</div></td></tr>\n")
                        g4 =  re.findall(r"(Enzyme.*\<\/tr>)", f4)
                        if g4:
                            g4 = [_f for _f in [re.findall(r'(http.*)\">(.*)',x) for x in g4[0].replace("href=\"" , "\nhttp://www.genome.jp").split("</a>")] if _f]
                            for y in g4:
                                if y[0][0] not in [x[0] for x in urls5]: urls5 = urls5 + [[y[0][0],y[0][1]]]
        if not urls5:
            if alt:
                urls5 = [['http://www.genome.jp/dbget-bin/www_bget?ec:'+alt[0],alt[0]]]
            else:
                urls5 = [['','']]
        #Equivalent reaction in case the original reaction includes Glycans
        if  urls32 or urls22:
            a5 = re.findall('Remark[\S\s]+Same as:[\S\s]+">(R[0-9]+)</a>', urls0)
            if a5:
                urls6 = a5[0]
            if not a5:
                urls6 = '1'
        else:
            urls6 = '0'
        #Are glycans involved in the reaction?
        if urls12:
            urls7 = 1
        else:
            urls7 = 0
        #Are metabolites involved in the reaction?
        if urls11:
            urls8 = 1
        else:
            urls8 = 0
        return [urls1 , urls2 , urls3 , urls4 , urls5 , urls6 , urls7 , urls8]
    except Exception as e:
        print('Exception "'+str(e)+'" in getReacParam')
        return ''

""""Reaction: Evaluate the consistency between the species of the reaction"""  
def getRxncons(rxn,time,MetEquiv,MetList,MetIdent,EF,specialCompounds):
    from Class import compound, reaction
    RxnCmp = [x[2] for x in rxn.Substrate()]+[x[2] for x in rxn.Product()]
    #Cmptest = [x for x in RxnCmp if "C" in x]
    Glytest = [x for x in RxnCmp if "G" in x]
    if not Glytest:# if there is only Compounds don't do any change
        reaction2 = rxn
    else:# if there are Glycans
        # 1st check if there is an equivalent reaction with compounds
        if rxn.Equivalent() != '1':
            RxnID2 = rxn.Equivalent()
            RxnURL2 = 'http://www.kegg.jp/dbget-bin/www_bget?rn:'+rxn.Equivalent()
            PathName2 = rxn.Pathway()
            RxnTermDyn2 = rxn.Termodyn()
            reaction2 = reaction(RxnURL2,time,RxnID2,PathName2,RxnTermDyn2)
            ######### Check if all the compounds in the jth reaction are in the compound list ###########
            RxnCmp2 = [x[2] for x in reaction2.Substrate()]+[x[2] for x in reaction2.Product()]
            c=0
            while c < len(RxnCmp2):
                CompID = RxnCmp2[c]
                if not CompID in MetIdent and not CompID in MetEquiv:
                    MetIdent = MetIdent + [CompID]
                    if CompID[0] == "C":
                        CURL = 'http://www.kegg.jp/dbget-bin/www_bget?cpd:'+CompID
                    if CompID[0] == "G":
                        CURL = 'http://www.kegg.jp/dbget-bin/www_bget?gl:'+CompID
                    MetList[CompID] = compound(CURL,CompID,time,EF,specialCompounds)
                    if MetList[CompID].ID1() != MetList[CompID].ID2():
                        MetIdent[len(MetIdent)-1] = MetList[CompID].ID1()
                        MetEquiv [CompID] = MetList[CompID].ID1()
                        MetList[MetList[CompID].ID1()] = copy.deepcopy(MetList[CompID]) # Change the reference in the dictionary to account for the 1th ID
                        del MetList[CompID]
                c = c+1
        # 2st check if the glycans have associated compounds
        else:
            #Substrates
            Sini = copy.deepcopy(rxn.Substrate())
            GlyS = [x[2] for x in rxn.Substrate()]
            s = 0
            count = 0
            while s < len(GlyS):
                if GlyS[s] in MetEquiv: # If the Glycan have an alternative compund, then, replace it in the reaction
                    NewS = MetEquiv[GlyS[s]]
                    count = count + 1
                    Sini[s][1] = Sini[s][1].replace('gl:'+GlyS[s],'cpd:'+NewS)
                    Sini[s][2] = Sini[s][2].replace(GlyS[s],NewS)
                s = s + 1
            #Products
            Pini = copy.deepcopy(rxn.Product())
            GlyP = [x[2] for x in rxn.Product()]
            p = 0
            while p < len(GlyP):
                if GlyP[p] in MetEquiv: # If the Glycan have an alternative compund, then, replace it in the reaction
                    NewP = MetEquiv[GlyP[p]]
                    count = count + 1
                    Pini[p][1] = Pini[p][1].replace('gl:'+GlyP[p],'cpd:'+NewP)
                    Pini[p][2] = Pini[p][2].replace(GlyP[p],NewP)
                p = p + 1
            # Analize the results of substrates and products
            if (len(GlyS)+len(GlyP))-count == 0: # all the glycans have an associated compound
                ######### Check if all the compounds in the jth reaction are in the compound list ###########
                RxnCmp = [x[2] for x in Pini]+[x[2] for x in Sini]
                c=0
                while c < len(RxnCmp):
                    CompID = RxnCmp[c]
                    if not CompID in MetIdent and not CompID in MetEquiv:
                        MetIdent = MetIdent + [CompID]
                        if CompID[0] == "C":
                            CURL = 'http://www.kegg.jp/dbget-bin/www_bget?cpd:'+CompID
                        if CompID[0] == "G":
                            CURL = 'http://www.kegg.jp/dbget-bin/www_bget?gl:'+CompID
                        MetList[CompID] = compound(CURL,CompID,time,EF,specialCompounds)
                        if MetList[CompID].ID1() != MetList[CompID].ID2():
                            MetIdent[len(MetIdent)-1] = MetList[CompID].ID1()
                            MetEquiv [CompID] = MetList[CompID].ID1()
                            MetList[MetList[CompID].ID1()] = copy.deepcopy(MetList[CompID]) # Change the reference in the dictionary to account for the 1th ID
                            del MetList[CompID]
                    c = c+1
                ######### Replace the old glycans by the new compounds ###########
                reaction2 = copy.deepcopy(rxn)
                reaction2.SetProduct(Pini)
                reaction2.SetSubstrate(Sini)
            else: # not all the glycans have an associated compound
                if len(RxnCmp)-len(Glytest) == 0: # if the reaction only has glycans don't do anything because it will be transformed latelly to be mass balanced
                    reaction2 = rxn
                    rxn.MBTest =  lambda: '1' # if all the component of the reaction are glycans then, it is necessary to transform their composition in order to be mass balanced
                else: # assume that the stoichometry is 1 for all the elements of the reaction
                    reaction2 = rxn
                    rxn.MBTest =  lambda: '0' # modify this parameter to avoid mass balance because it is assumed  a 1 to 1 stoichometry (default value = R -then the reaction is balanced)
    return reaction2

""""Reaction: Extract the GPR from a HTML page"""  
#def getGPR(page,ec):
#	try:
#		urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Homo sapiens',page))) # for homo sapiens
#		if not urls0: # if not for homo sapiens try with mus musculus
#			urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Mus musculus',page))) # for mus musculus
#		if urls0:
#			urls1 = [x[0:][0] for x in urls0]
#			urls2 = [x[0:][1] for x in urls0]
#			a = re.findall('[\S]+', re.findall("<b>Reaction:</b> EC.*[\S\s].*class=ecoparagraph",page)[0])
#			i=0
#			dict = {"<SUB>" : "*", "</SUB>" : "", "</SUB>(" : " and (", "</SUB>[" : " and [", "][" : " and ", ")(" : " and ", "'" : "", "," : "", ";" : "", "<BR>" : ""}
#			dict2 = {", " : "*", "), (" : " and ", "(" : "", ")" : "", "," : "", ";" : "", "'" : ""}
#			b=[""]*len(a)
#			while i<len(a):
#				j=0
#				while j<len(urls1):
#					IsVar=re.findall(r".*[\S\s].*"+urls1[j].upper()+r".*[\S\s].*",a[i].upper())
#					if not IsVar:
#						IsVar=re.findall(urls1[j].upper(),a[i].upper())
#					if IsVar:
#						h = multiple_replace(dict, IsVar[0])
#						UniqGene = sorted(set(h.replace("]","").replace("[","").split(" and "))) # in case that some of the subunits of the complex are encoded by the same gene it is necessary to change "S and S" by 2*A
#						UniqCount = [len(list(group)) for key, group in groupby(h.replace("]","").replace("[","").split(" and "))]
#						s = str(zip(UniqGene,UniqCount))
#						b[i]=multiple_replace(dict2, s)
#					j += 1
#				i +=1	
#			urls3 = str(b).replace("'', ","").replace("', ''" , ")").replace("', '" , ") or (").replace("'" , "(")
#			urls4 = re.sub(r"\*[0-9]+" , "", urls3)
#		else: #If there is no informatio about eh enzyme in BioCyc for human or mouse, then check in KEGG
#			GPRURL2 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+ec
#			GPRPage2 = getHtml(GPRURL2,time)
#			urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'hsa:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if not urls0: # if not for homo sapiens try with mus musculus
#				urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'mmu:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if urls0:
#				urls1 = [x[0:] for x in urls0]
#				urls2 = urls1
#				urls3 = str(urls1).replace("[","").replace("]","").replace(","," or").replace("'","")
#				urls4 = urls3
#			else:
#				urls1 = ''
#				urls2 = ''
#				urls3 = ''
#				urls4 = ''
#		return urls0 , urls1 , urls2 , urls3 , urls4
#	except Exception, e:
#		return ''
#
#def getGPR(page,ec):
#	try:
#		urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Homo sapiens',page))) # for homo sapiens
#		if not urls0: # if not for homo sapiens try with mus musculus
#			urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Mus musculus',page))) # for mus musculus
#		if urls0:
#			urls1 = [x[0:][0] for x in urls0] # list of genes
#			urls2 = [x[0:][1] for x in urls0] # list of gene BioCyc IDs
#			a = page.replace("\n","").replace("Enzymes and Genes:","\nEnzymes and Genes:")
#			a2 = re.findall(r'Enzymes and Genes:.*[\S\s]+',a)
#			b = a2[0].replace("<br> <a href=","\n<br> <a href=").replace("</a>)","</a>)\n")			
#			c = re.findall(r'<br> <a href=.*[\S\s].*>Homo sapiens</a>',b) #evaluate the ezymes active in human
#			dict = {"<SUB>" : "*", "</SUB>" : "", "</SUB>(" : " and (", "</SUB>[" : " and [", "][" : "] and [", ")(" : " and ", "'" : "", "," : "", ";" : "", "<BR>" : ""}
#			dict2 = {", " : "*", "), (" : " and ", "(" : "", ")" : "", "," : "", ";" : "", "'" : ""}
#			f=[]
#			g=[]
#			i=0
#			while i<len(c):
#				c2 = c[i].replace(' ','\n')
#				c3 = c2.replace('\"\n','\" \n')
#				isourl = re.findall(r'(http://biocyc.org/META/NEW-IMAGE\?type=ENZYME.*[\S\s].*)\" ',c3.replace("/META","http://biocyc.org/META")) # if it is a complex 
#				if not isourl:
#					isourl = re.findall(r'(http://biocyc.org/gene\?orgid.*[\S\s].*-MONOMER)\" ',c3.replace("/gene?orgid","http://biocyc.org/gene?orgid")) # if it is not a complex 
#				isopage = getHtml(isourl[0],time)
#				d1 =  isopage.replace('\n',' ').replace('<br>','<br>\n')
#				d2 = re.findall(r'Subunit composition.*=(.*)', d1.replace(" <br>",""))
#				if not d2:
#					d1 = isopage.replace('\n',' ').replace('</a>','</a>\n')
#					d2 = re.findall("/META/NEW-IMAGE\?type=REACTION.*\</a>",d1.replace(" <br>",""))
#				d = re.findall('[\S]+', d2[0])
#				j=0
#				e=[""]*len(d)
#				while j<len(d):
#					z=0
#					while z<len(urls1):
#						IsVar = re.findall(r".*[\S\s].*"+urls1[z].upper()+r".*[\S\s].*",d[j].upper())
#						if not IsVar:
#							IsVar = re.findall(urls1[z].upper(),d[j].upper())
#						if IsVar:
#							h = multiple_replace(dict, IsVar[0]).replace("] and [","]*1 and [").replace("] or [","]*1 or [").replace(")","").replace("(","")		
##							h = '[[(PDHB)*2 and (PDHA1)*2]*30]*2 and [DLAT] and [(PDHX)] and [(DLD)*2]'
##							h = h.replace("] and [","]*1 and [").replace("] or [","]*1 or [").replace("][","] and [").replace(")","").replace("(","")
#							h = re.sub(']$', ']*1', h)
#							if not re.findall(r']',h) or not re.findall(r']',h): h = "["+str(h)+"]*1" # to adapt the case of single gene reaction association
#							h2 = re.findall(r'(\[[A-Za-z0-9 \(\)\*]+\])\*([0-9]+)',h)
#							h4 = []
#							p=0
#							while p<len(h2):
#								p1 = h2[p][0].replace("[","").replace("]","").split(" and ")
#								p2 = h2[p][1]
#								h3= []
#								q=0
#								while q<len(p1):
#									h3 = h3+[str(p1[q])+'*'+str(p2)]
#									q += 1
#								h3 = str(h3).replace("'","").replace(", "," and ")
#								h4 = h4+[h3]		
#								p += 1
#							h4 = str(h4).replace("', '"," and ")
#							UniqGene = sorted(set(h4.replace("]","").replace("[","").split("and"))) # in case that some of the subunits of the complex are encoded by the same gene it is necessary to change "S and S" by 2*A
#							UniqCount = [len(list(group)) for key, group in groupby(h4.replace("]","").replace("[","").split(" and "))]
#							s = str(zip(UniqGene,UniqCount))
#							e[j]=multiple_replace(dict2, s)
#						z += 1
#					f = f+e
#					j += 1
#				i += 1
#			urls3 = sorted(set(f))
#			r=0
#			while r < len(urls3):
#				GsprGenes = re.findall(r'[A-Za-z0-9]+', re.sub(r"\*[0-9]+" , "", str(urls3[r]).replace(" and "," ").replace(" or "," ")))
#				intersection = len(GsprGenes)-len(set(GsprGenes).intersection(urls1))
#				if intersection < 1:
#					g = g+[str(urls3[r])]
#				r += 1
#			urls3 = str(g).replace("'', ","").replace("', ''" , ")").replace("', '" , ") or (").replace("'" , "(").replace("](]","])]").replace("\"","").replace(" *","*").replace("[ ","[").replace(" ]","]")
#			urls4 = re.sub(r"\*[0-9]+" , "", urls3)
#		else: #If there is no informatio about eh enzyme in BioCyc for human or mouse, then check in KEGG
#			GPRURL2 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+ec
#			GPRPage2 = getHtml(GPRURL2,time)
#			urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'hsa:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if not urls0: # if not for homo sapiens try with mus musculus
#				urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'mmu:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if urls0:
#				urls1 = [x[0:] for x in urls0]
#				urls2 = urls1
#				urls3 = str(urls1).replace("[","").replace("]","").replace(","," or").replace("'","")
#				urls4 = urls3
#			else:
#				urls1 = ''
#				urls2 = ''
#				urls3 = ''
#				urls4 = ''
#		return urls0 , urls1 , urls2 , urls3 , urls4
#	except Exception, e:
#		return ''
#
#def getGPR(page,ec):
#	try:
#		urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Homo sapiens',page))) # for homo sapiens
#		if not urls0: # if not for homo sapiens try with mus musculus
#			urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Mus musculus',page))) 
#		if urls0:
#			urls1 = [x[0:][0] for x in urls0] # list of genes
#			urls2 = [x[0:][1] for x in urls0] # list of gene BioCyc IDs
#			a = page.replace("\n","").replace("Enzymes and Genes:","\nEnzymes and Genes:")
#			a2 = re.findall(r'Enzymes and Genes:.*[\S\s]+',a)
#			b = a2[0].replace("<br> <a href=","\n<br> <a href=").replace("</a>)","</a>)\n")			
#			c = re.findall(r'<br> <a href=.*[\S\s].*>Homo sapiens</a>',b) #evaluate the ezymes active in human
#			if not c:
#				c = re.findall(r'<br> <a href=.*[\S\s].*>Mus musculus</a>',b) #evaluate the ezymes active in human
#			dict = {"<SUB>" : "*", "<@SUB>" : "", "<@SUB>(" : " and (", "<@SUB>[" : " and [", "][" : "] and [", ")(" : " and ", "'" : "", "," : "", ";" : "", "<BR>" : ""}
#			dict2 = {", " : "*", "), (" : " and ", "(" : "", ")" : "", "," : "", ";" : "", "'" : ""}
#			f=[]
#			g=[]
#			i=0
#			while i<len(c):
#				c2 = c[i].replace(' ','\n')
#				c3 = c2.replace('\"\n','\" \n')
#				isourl = re.findall(r'(http://biocyc.org/META/NEW-IMAGE\?type=ENZYME.*[\S\s].*)\" ',c3.replace("/META","http://biocyc.org/META")) # if it is a complex 
#				if not isourl:
#					isourl = re.findall(r'<br>\n<a\nhref=\"(http://biocyc.org/gene\?orgid.*[\S\s].*)\" ',c3.replace("/gene?orgid","http://biocyc.org/gene?orgid"))# if it is not a complex 
#				isopage = getHtml(isourl[0],time)
#				d1 =  isopage.replace('\n',' ').replace('<br>','<br>\n')
#				d2 = re.findall(r'Subunit composition.*=(.*)', d1.replace(" <br>",""))
#				if not d2:
#					isourl2 = re.findall(r'/gene-tab.*META&tab=SUMMARY',isopage)
#					if isourl2:
#						isourl2 = ['http://biocyc.org'+isourl2[0]]
#						isopage2 = getHtml(isourl2[0],time)
#						d2 = re.findall(r'Subunit(.*)', isopage2.replace("<tr><td","\n").replace("</td></tr>","\n"))
#				if not d2:
#					d1 = isopage.replace('\n',' ').replace('</a>','</a>\n')
#					d2 = re.findall("/META/NEW-IMAGE\?type=REACTION.*\</a>",d1.replace(" <br>",""))
#				synonim = re.findall(r'Synonyms.*>(.*)<', d1.replace(" </tr>","\n"))
#				if synonim: synonim = filter(None,[re.sub(' $','',re.sub('^ ','',x)) for x in synonim[0].split(",")])
#				d = re.findall('[\S]+', d2[0].replace("</SUB>","<@SUB>").replace("/"," "))
#				j=0
#				e=[""]*len(d)
#				while j<len(d):
#					z=0
#					while z<len(urls1):
#						IsVar = ''
#						if not re.findall('/META/NEW-IMAGE\?TYPE=REACTION',d[j].upper()):
#							if re.findall(urls1[z].upper(),d[j].upper()): IsVar = [d[j].upper()]
##							IsVar = re.findall(r".*[\S\s].*"+urls1[z].upper()+r".*[\S\s].*",d[j].upper()) 
#							if not IsVar and synonim:
#								dict3 = {}
#								for x in synonim:
#									dict3[x.upper()] = urls1[z].upper()
#								IsVar = filter(None,[re.findall(x.upper().replace("(","\(").replace(")","\)").replace("\"","\"").replace("\'","\'"),d[j].upper()) for x in synonim])
#								if IsVar: IsVar = [multiple_replace(dict3,x) for x in IsVar[0]]
#								del dict3
#							if not IsVar:
#								IsVar = re.findall(urls1[z].upper(),d[j].upper())
#						if IsVar:
#							h = multiple_replace(dict, IsVar[0]).replace("] and [","]*1 and [").replace("] or [","]*1 or [").replace(")","").replace("(","")		
#							h = re.sub(']$', ']*1', h)
#							if not re.findall(r']',h) or not re.findall(r']',h): h = "["+str(h)+"]*1" # to adapt the case of single gene reaction association
##							h2 = re.findall(r'(\[[A-Za-z0-9 \(\)\*\-\w]+\])\*([0-9]+)',h)
#							if re.findall(r'Subunit composition.*=', d1):
#								s = h
#							else:
#								h2 = re.findall(r'(\[[A-Za-z0-9 \.\>\<\(\)\*\-\w\;\'\"\]\[]+])\*([0-9]+)',h)
#								h22 = list(h2[0])
#								h22[0] = "["+str(h2[0][0].replace(h2[0][0],urls1[0]))+"]"
#								h2 = [tuple(h22)]
#								h4 = []
#								p=0
#								while p<len(h2):
#									p1 = h2[p][0].replace("[","").replace("]","").split(" and ")
#									p2 = h2[p][1]
#									h3= []
#									q=0
#									while q<len(p1):
#										h3 = h3+[str(p1[q])+'*'+str(p2)]
#										q += 1
#									h3 = str(h3).replace("'","").replace(", "," and ")
#									h4 = h4+[h3]		
#									p += 1
#								h4 = str(h4).replace("', '"," and ")
#								UniqGene = sorted(set(h4.replace("]","").replace("[","").split("and"))) # in case that some of the subunits of the complex are encoded by the same gene it is necessary to change 	"S and S" by 2*A
#								UniqCount = [len(list(group)) for key, group in groupby(h4.replace("]","").replace("[","").split(" and "))]
#								s = str(zip(UniqGene,UniqCount))
#							e[j]=multiple_replace(dict2, s)
#						print e[j]
#						print str(z)+'_'+str(j)+'_'+str(i)
#						z += 1
#					f = f+e
#					j += 1		
#				i += 1	
#			urls3 = filter(None,sorted(set(f)))
#			if not urls3: urls3 = [str(x)+'*1' for x in urls1]
#			r=0
#			while r < len(urls3):
#				GsprGenes = sorted(set(re.findall(r'[A-Za-z0-9]+', re.sub(r"\*[0-9]+" , "", str(urls3[r]).replace(" and "," ").replace(" or "," ")))))
#				GsprGenes = [x.upper() for x in GsprGenes]
#				intersection = len(GsprGenes)-len(set(GsprGenes).intersection([x.upper() for x in urls1]))
#				if intersection < 1:
#					g = g+[str(urls3[r].upper())]
#				r += 1
#			urls3 = str(g).replace("'', ","").replace("', ''" , ")").replace("', '" , ") or (").replace("'" , "(").replace("](]","])]").replace("\"","").replace(" *","*").replace("[ ","[").replace(" ]","]").replace("(]",")]").replace("[)","[(")
#			if re.findall(r'Subunit composition.*=', d1):
#				urls3 = urls3
#			else:
#				w = []
#				print urls3
#				for x in urls3.split(" or "): # Evaluate Isoforms
#					dict4 = {}
#					for y in x.split(" and "): # Evaluate complex
#						a = re.findall(r'([A-Za-z0-9\-]+)\*([0-9\*]+)',y)
#						print a
#						if not a[0][0] in dict4:
#							dict4[a[0][0]] = eval(a[0][1])
#						else:
#							dict4[a[0][0]] = eval(str(dict4[a[0][0]])+'+'+a[0][1])
#						print dict4
#					z = [(a+'*'+str(dict4[a])) for a in dict4]
#					print z
#					w = w + [z]	
#				urls3 = str(sorted(set([str(x).replace(", "," and ").replace("'","") for x in w]))).replace("'","").replace(", "," or ").replace("[","([").replace("]","])")
#				print urls3
#			urls4 = re.sub(r"\*[0-9]+" , "", urls3)
#		else: #If there is no informatio about eh enzyme in BioCyc for human or mouse, then check in KEGG
#			GPRURL2 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+ec
#			GPRPage2 = getHtml(GPRURL2,time)
#			urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'hsa:............................................',GPRPage2)))).replace("(","").replace(")","").replace#("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if not urls0[0]: # if not for homo sapiens try with mus musculus
#				urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'mmu:............................................',GPRPage2)))).replace("(","").replace(")","").replace#("'","").replace(" ","").replace("[","").replace("]","").split(",")))
#			if urls0[0]:
#				urls1 = [x[0:] for x in urls0]
#				urls2 = urls1
#				urls3 = "[(["+str(urls1).replace("[","").replace("]","").replace(", ","*1]) or ([").replace("'","")+"*1])]"
#				urls4 = re.sub("\*[0-9]+","",str(urls3))
#			else:
#				urls1 = ''
#				urls2 = ''
#				urls3 = ''
#				urls4 = ''
#		return urls0 , urls1 , urls2 , urls3 , urls4
#	except Exception, e:
#		return ''

def getGPR(page,ec,time):
    try:
        urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Homo sapiens',page))) # for homo sapiens
        if not urls0: # if not for homo sapiens try with mus musculus
            urls0 = sorted(set(re.findall(r'<b>Gene:</b>..([a-zA-Z0-9]+)....([A-Za-z0-9:,-_\/]+)<br>.*Mus musculus',page)))
        if urls0:
            urls1 = [i for i in reversed(sorted([x[0:][0] for x in urls0], key=len))] # Sort genes by name lenght
            Ls = list('ABCDEFGHIJKLMNOPQRSTUVWXYZ')
            urls2 = []
            urls22 = []
            for x in urls1:
                for y in urls0:
                    if re.findall(r"\('"+str(x)+"',",str(y)):
                        urls2 = urls2 + [y[1]]
                        urls22 = urls22 + [(y[0],y[1],Ls.pop(0))]
            #Info on the reaction
            #reacInfo=re.findall('<p class=ecoparagraph>  Reaction:.*',page.replace('\n','').replace('</p>','\n'))[0]
            #reacInfo=reacInfo.split(' ')

            #print urls22
            a = page.replace("\n","").replace("Enzymes and Genes:","\nEnzymes and Genes:")
            a2 = re.findall(r'Enzymes and Genes:.*[\S\s]+',a)
            b = a2[0].replace("<br> <a href=","\n<br> <a href=").replace("</a>)","</a>)\n")
            c = re.findall(r'<br> <a href=.*[\S\s].*>Homo sapiens</a>',b) #evaluate the ezymes active in human
            if not c:
                c = re.findall(r'<br> <a href=.*[\S\s].*>Mus musculus</a>',b) #evaluate the ezymes active in mouse
            dict = {"<SUB>" : "*", "<@SUB>(" : " and (", "<@SUB>[" : " and [", "][" : "] and [", ")(" : " and ", "'" : "", "," : "", ";" : "", "<BR>" : ""}
            #dict2 = {", " : "*", "), (" : " and ", "(" : "", ")" : "", "," : "", ";" : "", "'" : ""}
            gpr2 = []
            i=0
            while i<len(c): #isoforms
                d=''
                c2 = c[i].replace(' ','\n')
                c3 = c2.replace('\"\n','\" \n')
                isourl = re.findall(r'(http://biocyc.org/META/NEW-IMAGE\?type=ENZYME.*)\" ',c3.replace("/META","http://biocyc.org/META")) # if it is a complex
                if not isourl:
                    isourl = re.findall(r'<br>\n<a\nhref=\"(http://biocyc.org/gene\?orgid.*)\" ',c3.replace("/gene?orgid","http://biocyc.org/gene?orgid"))# if it is not a complex
                isopage = getHtml(isourl[0],time)
                d1 =  isopage.replace('\n',' ').replace('</a>','\n</a>')
#				d2 = re.findall(r'Subunit composition.*=(.*)', d1.replace(" <br>",""))
                d2 = re.findall(r'</a> </p>  <p class=ecoparagraph>  Subunit composition.* = (.*)', d1.replace(" <br>",""))
                if not d2: d2 = re.findall(r'</a> </p>  <p class=ecoparagraph>  Subunit Composition.*=(.*)', d1.replace(" <br>",""))
                if not d2:
                    d2 = re.findall(r'Subunit composition.*=(.*)', d1.replace(" <br>",""))
                    if d2: d2 = d2[0]
                if not d2:
                    d2 = re.findall(r'Subunit Composition.*=(.*)', d1.replace(" <br>",""))
                    if d2: d2 = d2[0]
                if d2:
                    d2=d2[0]	# if we found subunit composition then only use the first match
                    d = [d2[1:-1].replace("</SUB>","<@SUB>").replace("/"," ").replace("(","[").replace(")","]")]
                if not d2:
                    isourl2 = re.findall(r'/gene-tab.*META&tab=SUMMARY',isopage)
                    if isourl2:
                        isourl2 = ['http://biocyc.org'+isourl2[0]]
                        isopage2 = getHtml(isourl2[0],time)
                        d2 = re.findall(r'Subunit Composition</td><td align=LEFT valign=TOP>(.*)', isopage2.replace("<tr><td","\n").replace("</td></tr>","\n"))
                if not d2:
                    d1 = page.replace('\n',' ').replace('</a>','</a>\n')
                    d2 = re.findall("Reaction:.*(/META/NEW-IMAGE\?type=REACTION.*\</a>)",d1.replace(" <br>",""))
                if not d2:
                    d1 = isopage.replace('\n',' ').replace('</a>','</a>\n')
                    d2 = re.findall("/META/NEW-IMAGE\?type=REACTION.*\</a>",d1.replace(" <br>",""))
#				synonim = re.findall(r'Synonyms.*>(.*)<', d1.replace(" </tr>","\n"))
                synonim = str(re.findall(r'<p class=ecoparagraph>  Synonyms:(.*)', d1.replace(" </p>","\n"))).replace("'",",").replace("]","").replace("[",",").replace("  ","").split(",")
                if synonim: synonim = [_f for _f in [re.sub(' $','',re.sub('^ ','',x)) for x in synonim] if _f]
#				if synonim: synonim = filter(None,[re.sub(' $','',re.sub('^ ','',x)) for x in synonim[0].split(",")])
                if not d:
                    d = [_f for _f in re.findall('[\S]+', str(d2).replace("</SUB>","<@SUB>").replace("/"," ").replace("(","[").replace(")","]")) if _f]
                j=0
                e=[""]*len(d)
                while j<len(d):
                    z=0
                    while z<len(urls1):
                        IsVar = ''
                        if not re.findall('/NEW-IMAGE\?TYPE=REACTION',d[j].upper()):
                            if re.findall(urls1[z].upper(),d[j].upper()): IsVar = [d[j].upper()]
                            if not IsVar and synonim:
                                dict3 = {}
                                for x in synonim:
                                    dict3[x.upper()] = urls1[z].upper()
                                IsVar = [_f for _f in [re.findall(x.upper().replace("\\","\\\\").replace("(","\(").replace(")","\)").replace("\"","\"").replace("\'","\'"),d[j].upper()) for x in synonim] if _f]
                                if IsVar: IsVar = [multiple_replace(dict3,x) for x in IsVar[0]]
                                del dict3
                            if not IsVar:
                                IsVar = re.findall(urls1[z].upper(),d[j].upper())
                        if IsVar:
                            h = multiple_replace(dict, IsVar[0]).replace("<@SUB>","").replace("] and [","]*1 and [").replace("] or [","]*1 or [").replace(")","").replace("(","")
                            h = re.sub(']$', ']*1', h)
                            if not re.findall(r']',h) or not re.findall(r'\[',h): h = "["+str(h)+"]*1" # to adapt the case of single gene reaction association
                            h = "["+str(h)+"]*1"
                            if re.findall(r'Subunit composition.*=', d1) or  re.findall(r'Subunit Composition:.*=', d1):
                                z = len(urls1) # if we are analyzing a complex, then if the gpr is found stop the iteration
                                s = h
                            else:
                                NestLevel = re.findall(r'(?=(\]\*[0-9]+\]\*))',h)
                                h0 =  ParseNestedParen(str(h), len(NestLevel))[0]
                                Mult = re.findall(r'([\]\*0-9]+$)',h)
                                if Mult:
                                    Mult = eval(str(Mult[0].split("*")[1:]).replace("'","").replace("]","").replace("[","").replace(", ","*"))
                                else:
                                    Mult = 1
                                h = h0
                                for x in urls1: h = h.replace(x,"@")
                                h = [_f for _f in h.split("@") if _f]
                                dict4= {'\\' : "", "\"" : "", "'" : "", "?" : "", ")" : "", "(" : "", "]" : "", "[" : "", "*" : "", "$" : "", "." : ""}
                                hh = []
                                for x in h:
                                    for w in urls1:
                                        for y in urls1:
                                            x1 = multiple_replace(dict4,x)
                                            m1 = str(y)+x1+str(w)
                                            m2 = str(y)+x1
                                            if re.findall(m1,multiple_replace(dict4,h0)) or re.findall(m2+"$",multiple_replace(dict4,h0)):
                                                t = re.findall(r'([0-9]+)',str(x))
                                                if t:
                                                    t = str(eval(str(t).replace("\'","").replace("\"","").replace("]","").replace("[","").replace(", ","*")))
                                                else:
                                                    t = '1'
                                                hh = hh + [str(y)+'*'+t]
                                hh = sorted(set([_f for _f in hh if _f]))
 #								if not hh: hh = [str(h0)+"*1"]
                                if not hh: hh = ["["+str(multiple_replace(dict4,h0))+"]*1"] # no hh means that the string only contains the gene name
                                h22 = str(hh).replace("'","").replace(", "," and ")
                                UniqGene = sorted(set([x.split("*")[0] for x in hh])) # if some of the subunits of the complex encoded by the same gene it is necessary to change"S and S" by 2*A
                                GeneCount = [(x.split("*")[0],x.split("*")[1]) for x in h22.replace("[","").replace("]","").split(" and ")]
                                UniqCount = []
                                for x in UniqGene:
                                    count = '0'
                                    for y in GeneCount:
                                        if re.findall(x,y[0]): count = count+'+'+y[1]
                                    UniqCount = UniqCount + [[x,str(eval(count))]]
                                s = "["+str([str(x).replace("', '","*") for x in UniqCount]).replace("'","").replace("\"","").replace(", "," and ")+"]*"+str(Mult)
                                z = len(urls1)
                        else:
                            s = ''
                            z += 1
                    e[j]= s #multiple_replace(dict2, s)
                    j += 1
                e = sorted(set([_f for _f in e if _f])) # remove empty and duplicate elements
                if e:
                    gpr = str(e).replace("'[","").replace("]'","").replace("'","").replace(", "," and ")
                else:
                   gpr=urls0[i][0]+"*1"
                gpr2 =  gpr2 + [str(gpr).replace("'[","").replace("]'","").replace("'","")]
                i += 1
#				# reorder and solve the GPR to make it easier to interpreste
#				hh = "["+str(e).replace("'[","").replace("]'","").replace("'","").replace(", "," and ")+"]*1"
#				gpr = []
#				gpr2 = []
#				for x in hh.split(" or "):
#					if re.findall(r' and ',x):
#						loc = len(x.split(" and "))-1
#						x2 = x.split(" and ")[loc]
#					else:
#						x2 = x		
#					NestLevel = len(re.findall(r'(?=(\]\*[0-9]+\]\*))',x2))
#					LowerNest =  ParseNestedParen(str(x), NestLevel-1)
#					# Determine cue
#					cue = re.findall("\]\*([0-9]+)$",hh)
#					if cue: cue = cue[0]
#					if not cue: cue = '1'
##					cue = '1'
#					nl = 0
#					while nl < NestLevel-1:				
#						nh = ParseNestedParen(str(x), nl)
#						newcue = re.findall(r'\*([0-9]+)$',nh[0])
#						if not newcue: newcue = ['1']
#						cue = cue+"*"+newcue[0]
#						nl += 1	
#					print nh
#					nh = LowerNest[0].replace("\*","\*"+cue"\*")
#					nh = re.sub("[\[]+","[",re.sub("[\]]+","]",re.sub("\*[0-9]+","",nh[0])))
#					complexes = re.sub("\]","]*"+cue, str(nh))
#					if re.findall(r'\*',nh[0]):
#						complexes = re.sub("\*[0-9]+","*"+cue,nh[0])
#					else:
#						complexes = str(nh[0])+"*"+cue
#					print complexes
#					cmpls = []
#					for y in complexes.split(" and "):
#						GnSub = re.findall(r'(\[[A-Z0-9]+\]\*)(.*)',y)
#						cmpls = cmpls + [str(GnSub[0][0])+str(eval(GnSub[0][1]))]	
#					gpr = gpr + [str(cmpls).replace("'","").replace(", "," and ")]
            urls3 = [str(sorted(set(gpr2))).replace("'[","").replace("]'","").replace("'","").replace(", "," or ")]
            #urls3 = [str(gpr2).replace("'[","").replace("]'","").replace("'","").replace(", "," or ")]
            testIs = [_f for _f in [x.replace("[","").replace("]","") for x in urls3] if _f]
            if not urls3 or not testIs: urls3 = [str(x)+'*1' for x in urls1]
            g = []
            r=0
            while r < len(urls3):
                GsprGenes = sorted(set(re.findall(r'[A-Za-z0-9]+', re.sub(r"\*[0-9]+" , "", str(urls3[r]).replace(" and "," ").replace(" or "," ")))))
                GsprGenes = [x.upper().replace("[","").replace("]","") for x in GsprGenes]
                intersection = len(GsprGenes)-len(set(GsprGenes).intersection([x.upper() for x in urls1]))
                if intersection < 1:
                    g = g+[str(urls3[r].upper()).replace(" AND "," and ").replace(" OR "," or ")]
                r += 1
            urls3 = str(g).replace("'', ","").replace("', ''" , ")").replace("', '" , ") or (").replace("'" , "(").replace("](]","])]").replace("\"","").replace(" *","*").replace("[ ","[").replace(" ]","]").replace("(]",")]").replace("[)","[(")
            #Merge multi-mers (A and A -> A*2)
            w = []
            for x in urls3.split(" or "): # Evaluate Isoforms
                dict4 = {}
                for y in x.split(" and "): # Evaluate complex
                    y2 = re.sub('(\(|\)|\]|\[)','',y)
                    #					y2 = re.sub('(\(|\))','',re.sub('[[[]+','[',re.sub('[]]]+',']',y)))
                    a = re.findall(r'([A-Za-z0-9\-]+)\*([0-9\*]+)',y2)
                    #print a
                    if not a[0][0] in dict4:
                        dict4[a[0][0]] = eval(a[0][1])
                    else:
                        dict4[a[0][0]] = eval(str(dict4[a[0][0]])+'+'+a[0][1])
                        #print dict4
                z = [(x+'*'+str(dict4[x])) for x in dict4]
                w = w + [z]
            urls3 = str(sorted(set([str(x).replace(", "," and ").replace("'","") for x in w]))).replace("'","").replace(", "," or ").replace("[","([").replace("]","])")
            urls4 = re.sub(r"\*[0-9]+" , "", urls3)
        else: #If there is no informatio about eh enzyme in BioCyc for human or mouse, then check in KEGG
            GPRURL2 = 'http://www.genome.jp/dbget-bin/www_bget?ec:'+ec
            GPRPage2 = getHtml(GPRURL2,time)
            urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'hsa:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
            if not urls0[0]: # if not for homo sapiens try with mus musculus
                urls0 = sorted(set(str(re.findall(r'(\([A-Za-z0-9]+\))', str(re.findall(r'mmu:............................................',GPRPage2)))).replace("(","").replace(")","").replace("'","").replace(" ","").replace("[","").replace("]","").split(",")))
            if urls0[0]:
                urls1 = [x[0:] for x in urls0]
                urls2 = urls1
                urls3 = "[(["+str(urls1).replace("[","").replace("]","").replace(", ","*1]) or ([").replace("'","")+"*1])]"
                urls4 = re.sub("\*[0-9]+","",str(urls3))
            else:
                urls1 = ''
                urls2 = ''
                urls3 = ''
                urls4 = ''
        return urls0 , urls1 , urls2 , urls3 , urls4
    except Exception as e:
        raise
        return ''

""""Reaction: Extract the Subcellular location from Uniprot based on GPR genes""" 
#def getLocation(gpr):
#	try:
#		gpr = re.sub(r"\*[0-9]+" , "", gpr)
#		urls0 = [x.replace("[","").replace("(","").replace("]","").replace(")","").replace(",","").replace(" ","") for x in  gpr.split('or')]
#		dict = {"Cell" : "Cytosol", "Membrane" : "Cytosol", "Lipid-anchor" : "Cytosol", "Cytosol membrane" : "Cytosol", "Multi-pass membrane protein" : "Cytosol", "Single-pass membrane protein" : "Cytosol", " Mitochondrion inner membrane" : "Mitochondrion", "Intermembrane side" : "Mitochondrion", "Endoplasmic reticulum membrane" : "Endoplasmic"}
#		LocationList = []
#		Locations = []
#		n = 0
#		while n < len(urls0): # isoforms
#			a = urls0[n].split('and')
#			m = 0
#			d = ''
#			while m < len(a): # subunits
#				b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+a[m]+'_HUMAN'
#				bb =  getHtml(b,time)			
#				cc = bb.replace("\nCC","").replace("-!-","\n")
#				dd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
#				if not dd:
#					b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+a[m]+'_MOUSE'
#					bb =  getHtml(b,time)			
#					cc = bb.replace("\nCC","").replace("-!-","\n")
#					dd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
#				if dd:
#					ee = re.sub('}[.,;]','}@',dd.group(1), flags=re.DOTALL).replace("  ","").replace("@ ","").replace(" {","{").replace("SUBCELLULAR LOCATION: ","").split("}")
#					SubUnLoc = []
#					for x in ee:
#						if x:
#							ff=x.split("{")[0]
#							if re.findall(':',ff): # if there is ":" in the subcellular location, the real location is after :
#								a = ff.split(":")
#								ff = a[1]
#							ff=multiple_replace(dict,ff.split("{")[0])
#							if re.findall('itochondri',ff) or re.findall('inner',ff):
#								ff = 'Mitochondrion'
#							if re.findall('ytosol',ff) or re.findall('embrane',ff) or re.findall('ytoplasm',ff) or re.findall('atrix side',ff):
#								ff = 'Cytosol'
#							if re.findall('ecreted',ff) or re.findall('xtracel',ff):
#								ff = 'Extracellular'
#							if re.findall('ndoplasma',ff):
#								ff = 'Endoplasmatic'
#							if not re.findall('Note=',ff):
#								SubUnLoc = SubUnLoc + [ff]
#								Locations = Locations + [ff]
#					d = sorted(set(SubUnLoc))
#					m = len(a) # once it is defined a cellular location the process stops because is assumed that all the subunit of the same complex are in the same place			
#				else:
#					m = m+1
#			if not d: 
#				d = ['Cytosol'] # by default, if there is not anotated location, the reaction is located into the cytosol
#				Locations = Locations + [d][0]
#			LocationList = LocationList + [d]
#			n = n+1
#		Locations = list(set(Locations))
#		l = 0
#		RuleLoc = {}
#		while l < len(Locations):
#			L = Locations[l]
#			k = 0
#			LocGPR = '['
#			while k < len(LocationList):
#				g = 0
#				while g < len(LocationList[k]):
#					if L == LocationList[k][g]:
#						LocGPR = LocGPR + urls0[k]+'] or ['
#					g = g+1
#				k = k+1
#			LocGPR = LocGPR[:-5].replace("and"," and ").replace("  "," ")
#			RuleLoc[Locations[l]] = LocGPR
#			l = l + 1
#		return RuleLoc
#	except Exception, e:
#		return ''
#
#def getLocation(gpr,genelist1,genelist2):
#	try:
#		gpr2 = gpr
#		gpr = re.sub(r"\*[0-9]+" , "", gpr)
#		urls0 = [x.replace("[","").replace("(","").replace("]","").replace(")","").replace(",","").replace(" ","") for x in  gpr2.split('or')]
#		dict = {"Cell" : "Cytosol", "Membrane" : "Cytosol", "Lipid-anchor" : "Cytosol", "Cytosol membrane" : "Cytosol", "Multi-pass membrane protein" : "Cytosol", "Single-pass membrane protein" : "Cytosol", " Mitochondrion inner membrane" : "Mitochondrion", "Intermembrane side" : "Mitochondrion", "Endoplasmic reticulum membrane" : "Endoplasmic"}
#		LocationList = []
#		Locations = []
#		uniprot = ''
#		biocyc = ''
#		n = 0
#		while n < len(urls0): # isoforms
#			a = urls0[n].split('and')
#			m = 0
#			d = ''
#			while m < len(a): # subunits
#				print str(n)+'_'+str(m)+'_00'
#				b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+re.sub(r"\*[0-9]+" , "", a[m])+'_HUMAN' #location in genome net human
#				bb =  getHtml(b,time)			
#				cc = bb.replace("\nCC","").replace("-!-","\n")
#				dd = re.findall(r"GO:[0-9]+.*;.*C:(.*);",cc)
#				print str(n)+'_'+str(m)+'_A'
#				if not dd:
#					ddd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
#					if ddd:
#						dd = [ddd.group(1)]
#						print str(n)+'_'+str(m)+'_A2'
##				if not dd:
##					b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+re.sub(r"\*[0-9]+" , "", a[m])+'_MOUSE' #location in genome net mouse
##					bb =  getHtml(b,time)			
##					cc = bb.replace("\nCC","").replace("-!-","\n")
##					print str(n)+'_'+str(m)+'_B'
##					if not dd:
##						if ddd:
##							dd = [ddd.group(1)]
##							ddd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
##							print str(n)+'_'+str(m)+'_B2'
#					if not dd:
#						index = genelist1.index(re.sub(r"\*[0-9]+" , "", a[m]))
#						b = 'http://biocyc.org/gene?orgid=META&id='+genelist2[index] #location in BioCyc human #########################
#						if genelist2[index] != re.sub(r"\*[0-9]+" , "", a[m]):
#							bb =  getHtml(b,time)
#							cc = bb.replace("\n","").replace("<td align=RIGHT valign=TOP class=\"label\">","\n<td align=RIGHT valign=TOP class=\"label\"")
##							dd = re.search('<td align=RIGHT valign=TOP class=\"label\"[\S\s]+Location(.*)',cc)
#							dd = re.findall(r'<td align=RIGHT valign=TOP class=\"label\"[\S\s]+Location(.*)',cc)
#							biocyc = '1'
#							print str(n)+'_'+str(m)+'_D'
#							if not dd: #location in Uniprot
#								biocyc = ''
#								cc = bb.replace("\n","").replace("http://www.uniprot.org","\nhttp://www.uniprot.org").replace("nbsp","nbsp\n")
#								cc2 = re.findall(r'(http://www.uniprot.org.*)\">',cc)
#								if cc2:
#									cc3 =  getHtml(cc2[0],time)								
#									cc4 = cc3.replace("\n","").replace("</span>Subcellular location","\n</span>Subcellular location").replace("&#xd;","\n")
##									dd = re.search('</span>Subcellular location(.*)',cc4)
#									dd = re.findall('</span>Subcellular location(.*)',cc4)
#									uniprot = '1'	
#									print str(n)+'_'+str(m)+'_E'
#				if dd:
#					ee = [re.sub('}[.,;]','}@',x, flags=re.DOTALL).replace("  ","").replace("@ ","").replace(" {","{").replace("SUBCELLULAR LOCATION: ","").split("}")[0] for x in dd]
#					if  uniprot:
#						ee = re.findall(r'>([A-Za-z ]+)</a>',ee[0])
#						uniprot = ''
#					SubUnLoc = []
##					for x in ee:
##						if x:
##							ff=x.split("{")[0]
##							if biocyc:
##								ff = re.findall(r'>([A-Za-z0-9 ,;-]+)<',ff)[0]
##								if re.findall(r',',ff):
##									ee = ee + [ff.split(",")[1:]]
##									ff = ff.split(",")[0]
##								biocyc = ''
##							if re.findall(':',ff): # if there is ":" in the subcellular location, the real location is after :
##								a = ff.split(":")
##								ff = a[1]
##							ff=multiple_replace(dict,ff.split("{")[0])
##							if re.findall('eroxisom',ff):
##								ff = 'Peroxisome'
##							if re.findall('itochondri',ff) or re.findall('inner',ff):
##								ff = 'Mitochondrion'
##							if re.findall('ytosol',ff) or re.findall('embrane',ff) or re.findall('ytoplasm',ff) or re.findall('atrix side',ff) or re.findall('uffle',ff):
##								ff = 'Cytosol'
##							if re.findall('ecreted',ff) or re.findall('xtracel',ff):
##								ff = 'Extracellular'
##							if re.findall('ndoplasma',ff):
##								ff = 'Endoplasmatic'
##							if  re.findall('ucle',ff):
##								ff = 'Nucleus'
##							if not re.findall('Note=',ff):
##								SubUnLoc = SubUnLoc + [ff]
##								Locations = Locations + [ff]
#					x=0
#					while x < len(ee):
#						if ee[x]:
#							ff=ee[x].split("{")[0]
#							if biocyc:
#								ff = re.findall(r'>([A-Za-z0-9 ,;-]+)<',ff)[0]
#								if re.findall(r',',ff):
#									ee = ee + ff.split(",")[1:]
#									ff = ff.split(",")[0]	
#								biocyc = ''
#							if re.findall(':',ff): # if there is ":" in the subcellular location, the real location is after :
#								a = ff.split(":")
#								ff = a[1]
#							ff = multiple_replace(dict,ff.split("{")[0])
#							if re.findall('eroxisom',ff):
#								ff = 'Peroxisome'
#							if re.findall('itochondri',ff) or re.findall('inner',ff):
#								ff = 'Mitochondrion'
#							if  re.findall('ucle',ff) or re.findall('enter',ff) or re.findall('entro',ff) or re.findall('entri',ff):
#								ff = 'Nucleus'
#							if re.findall('ytosol',ff) or re.findall('embrane',ff) or re.findall('ytoplasm',ff) or re.findall('atrix side',ff) or re.findall('uffle',ff) or re.findall('ytosk',ff) or re.findall('ranul',ff):								
#								ff = 'Cytosol'
#							if re.findall('ecreted',ff) or re.findall('xtracel',ff) or re.findall('band',ff) or re.findall('Band',ff):
#								ff = 'Extracellular'
#							if re.findall('ndoplasm',ff):
#								ff = 'Endoplasmatic'
#							if not re.findall('Note=',ff):
#								SubUnLoc = SubUnLoc + [ff]
#								Locations = Locations + [ff]
#							x += 1
#					d = sorted(set(SubUnLoc))
#					m = len(a) # once it is defined a cellular location the process stops because is assumed that all the subunit of the same complex are in the same place			
#				else:
#					m = m+1
#			if not d: 
#				d = ['Cytosol'] # by default, if there is not anotated location, the reaction is located into the cytosol
#				Locations = Locations + [d][0]
#				print 'not dd'
#			LocationList = LocationList + [d]
#			print str(n)+'_'+str(m)+'_000'
#			n = n+1
#		Locations = list(set(Locations))
#		l = 0
#		RuleLoc = {}
#		RuleLoc2 = {}
#		while l < len(Locations):
#			L = Locations[l]
#			k = 0
#			LocGPR = '['
#			while k < len(LocationList):
#				g = 0
#				while g < len(LocationList[k]):
#					if L == LocationList[k][g]:
#						LocGPR = LocGPR + urls0[k]+'] or ['
#					g = g+1
#				k = k+1
#			LocGPR = LocGPR[:-5].replace("and"," and ").replace("  "," ")
#			RuleLoc[Locations[l]] = LocGPR
#			RuleLoc2[Locations[l]] = re.sub('\*[0-9]+','',LocGPR)
#			l = l + 1
#		print 'FIN'
#		return RuleLoc , RuleLoc2
#	except Exception, e:
#		return ''
def getLocation(gpr,genelist1,genelist2,time):
    try:
        gpr2 = gpr
        gpr = re.sub(r"\*[0-9]+" , "", gpr)
        urls0 = [x.replace("[","").replace("(","").replace("]","").replace(")","").replace(",","").replace(" ","") for x in  gpr2.split('or')]
        dict = {"Cell" : "Cytosol", "Membrane" : "Cytosol", "Lipid-anchor" : "Cytosol", "Cytosol membrane" : "Cytosol", "Multi-pass membrane protein" : "Cytosol", "Single-pass membrane protein" : "Cytosol","terminal bouton":"Cytosol","catalytic complex":"Cytosol", "endocytic vesicle":"Cytosol", "presynapse":"Cytosol","neuron projection":"Cytosol","synapse":"Cytosol","glutamatergic synapse":"Cytosol","lamellipodium":"Cytosol","postsynapse":"Cytosol","transport vesicle":"Cytosol","AMPA glutamate receptor complex":"Cytosol","caveola":"Cytosol","excitatory synapse":"Cytosol", " Mitochondrion inner membrane" : "Mitochondrion", "Intermembrane side" : "Mitochondrion", "Endoplasmic reticulum membrane" : "Endoplasmic"}
        LocationList = []
        Locations = []
        uniprot = ''
        biocyc = ''
        n = 0
        while n < len(urls0): # isoforms
            a = urls0[n].split('and')
            m = 0
            d = ''
            while m < len(a): # subunits
                #print str(n)+'_'+str(m)+'_00'
                b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+re.sub(r"\*[0-9]+" , "", a[m])+'_HUMAN' #location in genome net human
                bb =  getHtml(b,time)
                cc = bb.replace("\nCC","").replace("-!-","\n")
                dd = re.findall(r"GO:[0-9]+.*;.*C:(.*);",cc)
                #print str(n)+'_'+str(m)+'_A'
                if not dd:
                    ddd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
                    if ddd:
                        dd = [ddd.group(1)]
                        #print str(n)+'_'+str(m)+'_A2'
                if not dd:
                    b = 'http://www.genome.jp/dbget-bin/www_bget?sp:'+re.sub(r"\*[0-9]+" , "", a[m])+'_MOUSE' #location in genome net mouse
                    bb =  getHtml(b,time)
                    cc = bb.replace("\nCC","").replace("-!-","\n")
                    dd = re.findall(r"GO:[0-9]+.*;.*C:(.*);",cc)
                    #print str(n)+'_'+str(m)+'_B'
                    if not dd:
                        ddd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
                        if ddd:
                            dd = [ddd.group(1)]
                            ddd = re.search('(SUBCELLULAR LOCATION:.*)',cc)
                            #print str(n)+'_'+str(m)+'_B2'
                    if not dd and genelist1:
                        index = [x.upper() for x in genelist1].index(re.sub(r"\*[0-9]+" , "", a[m].upper()))
                        b = 'http://biocyc.org/gene?orgid=META&id='+genelist2[index].upper() #location in BioCyc human #########################
                        if genelist2[index].upper() != re.sub(r"\*[0-9]+" , "", a[m].upper()):
                            bb =  getHtml(b,time)
                            cc = bb.replace("\n","").replace("<td align=RIGHT valign=TOP class=\"label\">","\n<td align=RIGHT valign=TOP class=\"label\"")
#							dd = re.search('<td align=RIGHT valign=TOP class=\"label\"[\S\s]+Location(.*)',cc)
                            dd = re.findall(r'<td align=RIGHT valign=TOP class=\"label\"[\S\s]+Location(.*)',cc)
                            biocyc = '1'
                            #print str(n)+'_'+str(m)+'_D'
                            if not dd: #location in Uniprot
                                biocyc = ''
                                cc = bb.replace("\n","").replace("http://www.uniprot.org","\nhttp://www.uniprot.org").replace("nbsp","nbsp\n")
                                cc2 = re.findall(r'(http://www.uniprot.org.*)\">',cc)
                                if cc2:
                                    cc3 =  getHtml(cc2[0],time)
                                    cc4 = cc3.replace("\n","").replace("</span>Subcellular location","\n</span>Subcellular location").replace("&#xd;","\n")
#									dd = re.search('</span>Subcellular location(.*)',cc4)
                                    dd = re.findall('</span>Subcellular location(.*)',cc4)
                                    uniprot = '1'
                                    #print str(n)+'_'+str(m)+'_E'
                if dd:
                    ee = [re.sub('}[.,;]','}@',x, flags=re.DOTALL).replace("  ","").replace("@ ","").replace(" {","{").replace("SUBCELLULAR LOCATION: ","").split("}")[0] for x in dd]
                    if  uniprot:
                        ee = re.findall(r'>([A-Za-z ]+)</a>',ee[0])
                        uniprot = ''
                    SubUnLoc = []
                    x=0
                    while x < len(ee):
                        if ee[x]:
                            ff=ee[x].split("{")[0]
                            if biocyc:
                                ff = re.findall(r'>([A-Za-z0-9 ,;\-\(\)]+)<',ff)[0]
                                if re.findall(r',',ff):
                                    ee = ee + ff.split(",")[1:]
                                    ff = ff.split(",")[0]
                                biocyc = ''
                            if re.findall(':',ff): # if there is ":" in the subcellular location, the real location is after :
                                a = ff.split(":")
                                ff = a[1]
                            ff = multiple_replace(dict,ff.split("{")[0])
                            if re.findall('eroxisom',ff):
                                ff = 'Peroxisome'
                            if re.findall('itochondri',ff) or re.findall('inner',ff) or re.findall('espira',ff):
                                ff = 'Mitochondrion'
                            if re.findall('lysosom',ff) or re.findall('Lysosom',ff):
                                ff = 'Lysosome'
                            if re.findall('olgi',ff):
                                ff = 'Golgi apparatus'
                            if  re.findall('ucle',ff) or re.findall('enter',ff) or re.findall('entro',ff) or re.findall('entri',ff) or re.findall('pindle',ff) or re.findall('RNA',ff) or re.findall('DNA',ff) or re.findall('SMN complex',ff) or re.findall('RISC complex',ff) or re.findall('axon',ff) or re.findall('Axon',ff):
                                ff = 'Nucleus'
                            if re.findall('ecreted',ff) or re.findall('xtracel',ff) or re.findall('band',ff) or re.findall('Band',ff) or re.findall('line',ff) or re.findall('Line',ff) or re.findall('rush border',ff) or re.findall('rush Border',ff) or re.findall('focal adhesion',ff) or re.findall('junction',ff) or re.findall('sarco',ff) or re.findall('Sarco',ff) or re.findall('disc',ff) or re.findall('Disc',ff):
                                ff = 'Extracellular'
                            if re.findall('ndoplasm',ff) or re.findall('ndosom',ff):
                                ff = 'Endoplasmatic reticulum'
                            if re.findall('ytosol',ff) or re.findall('embrane',ff) or re.findall('ytoplasm',ff) or re.findall('atrix side',ff) or re.findall('uffle',ff) or re.findall('ytosk',ff) or re.findall('ranul',ff) or re.findall('icrovill',ff) or re.findall('rotein',ff) or re.findall('ntracel',ff) or re.findall('cell',ff) or re.findall('myelin sheath',ff) or re.findall('dendritic shaft',ff) or re.findall('bodi',ff) or re.findall('body',ff) or re.findall('microtubule',ff) or re.findall('chloride',ff) or re.findall('Dendrit',ff) or re.findall('dendrit',ff) or re.findall('cell',ff) or re.findall('Cell',ff) or re.findall('Endosom',ff) or re.findall('endosom',ff) or re.findall('lipid',ff) or re.findall('Lipid',ff) or re.findall('ynaptic',ff) or re.findall('erikary',ff):
                                ff = 'Cytosol'
                            if not re.findall('Note=',ff):
                                SubUnLoc = SubUnLoc + [ff]
                                Locations = Locations + [ff]
                            x += 1
                    d = sorted(set(SubUnLoc))
                    m = len(a) # once it is defined a cellular location the process stops because is assumed that all the subunit of the same complex are in the same place
                else:
                    m = m+1
            if not d:
                d = ['Cytosol'] # by default, if there is not anotated location, the reaction is located into the cytosol
                Locations = Locations + [d][0]
                #print 'not dd'
            LocationList = LocationList + [d]
            #print str(n)+'_'+str(m)+'_000'
            n = n+1
        Locations = list(set(Locations))
        l = 0
        RuleLoc = {}
        RuleLoc2 = {}
        while l < len(Locations):
            L = Locations[l]
            k = 0
            LocGPR = '['
            while k < len(LocationList):
                g = 0
                while g < len(LocationList[k]):
                    if L == LocationList[k][g]:
                        LocGPR = LocGPR + urls0[k]+'] or ['
                    g = g+1
                k = k+1
            LocGPR = LocGPR[:-5].replace("and"," and ").replace("  "," ")
            RuleLoc[Locations[l]] = LocGPR
            RuleLoc2[Locations[l]] = re.sub('\*[0-9]+','',LocGPR)
            l = l + 1
        #print 'FIN'
        return RuleLoc , RuleLoc2
    except Exception as e:
        RuleLoc = {}
        RuleLoc2 = {}
        RuleLoc['Cytosol'] = ''
        RuleLoc2['Cytosol'] = ''
        print('Exception "'+str(e)+'" in getLocation with following arguments:')
        print('gpr: '+str(gpr))
        print('genelist1: '+str(genelist1))
        print('genelist2: '+str(genelist2))
        return RuleLoc , RuleLoc2

####################### Compound Ident. ####################### 
""""Compound: Get molecular formula"""  
#def getFormula(page):
#	try:
#		urls21 = ''		
#		formula = re.findall('Formula[\S\s]+?([A-Za-z0-9()]+)<', page)  # formula for compound
#		if not formula:
#			formula = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', page)  # formula for glycan
#		if formula:
#			FormTest = re.findall('\)n', formula[0]) # check if it is a general formula
#			if FormTest: #If it is a generic formula look at PubChem for the specific one					
#				PubChem1 = re.findall('PubChem[\S\s]+?sid=([0-9]+)', page) # First try with PubChem
#				if PubChem1:
#					PubChem1 = PubChem1[0]
#					PubChem2 = getHtml('https://pubchem.ncbi.nlm.nih.gov/compound/'+PubChem1+'#section=Top',20)
#					PubChem3 = re.findall('<title>.*', PubChem2)
#					if PubChem3:
#						urls21 = PubChem3[0].split("|")[1].split("-")[0].replace(" ","")
#				if not PubChem1 or not urls21: # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
#					ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)[0]
#					if ChEBI1:
#						ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
#						ChEBI3 = re.findall('<table class="chebiTableContent"[\W\w]+Formula[\W\w]+<td>([\W\w]+<br/>)',ChEBI2)
#						if ChEBI3:
#							urls21 = ChEBI3[0].split("</td>")
#			else: # It is not a generic formula and can be used in MB
#				urls21 = formula[0]
#		else: # In there is not associated formula then look in other DBs
#			PubChem1 = re.findall('PubChem[\S\s]+?sid=([0-9]+)', page) # First try with PubChem
#			if PubChem1:
#				PubChem1 = PubChem1[0]
#				PubChem2 = getHtml('https://pubchem.ncbi.nlm.nih.gov/compound/'+PubChem1+'#section=Top',20)
#				PubChem3 = re.findall('<title>.*', PubChem2)
#				if PubChem3:
#					urls21 = PubChem3[0].split("|")[1].split("-")[0].replace(" ","")
#			if not PubChem1 or not urls21: # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
#				ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)[0]
#				if ChEBI1:
#					ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
#					ChEBI3 = re.findall('<table class="chebiTableContent"[\W\w]+Formula[\W\w]+<td>([\W\w]+<br/>)',ChEBI2)
#					if ChEBI3:
#						urls21 = ChEBI3[0].split("</td>")
#		return urls21 # Formula1
#	except Exception, e:
#		return ''

#def getFormula(page):
#	try:
#		global EF
#		urls21 = ''		
#		formula = re.findall('Formula[\S\s]+?([A-Za-z0-9()\-]+)<', page)  # formula for compound
#		if formula:
#			CoreForm = re.sub('\(','',re.sub('\)n[0-9\-]+','',formula[0]))
#			AtomList = sorted(set(re.findall('[A-Z]',CoreForm)))
#			NewForm = []
#			i = 0
#			while i < len(AtomList): #loop for atoms (row)	
#				AtomIth = re.findall(AtomList[i]+'([0-9]+)',CoreForm)
#				AtomInForm = re.findall(AtomList[i],CoreForm)
#				dif = len(AtomInForm)-len(AtomIth)
#				AtomIth = AtomIth + [str(dif)]
#				AtomIth = eval(str(AtomIth).replace("\'","").replace(",","+").replace("[","").replace("]","").replace(" ",""))
#				NewForm = NewForm + [AtomList[i],str(AtomIth)]			
#				i += 1
#			formula = [str(NewForm).replace(", ","").replace("'","").replace("]","").replace("[","")]
#		if not formula:
#			formula = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', page)  # formula for glycan
#		if formula:
#			FormTest = re.findall('\)n', formula[0]) # check if it is a general formula
#			if FormTest: #If it is a generic formula look if exist an alternative compound
#				if re.findall("Comment",page):	
#					page2 = re.sub("</tr>","</tr>\n",re.sub("Comment","\nComment",re.sub("\n"," ", page)))
#					altlink = re.findall(r'href="/dbget-bin/www_bget\?cpd:[A-Z0-9]+',page2)
#					if altlink: 
#						altlink = altlink[0].replace("href=\"","http://www.genome.jp")
#						altpage = getHtml(altlink,time)
#						form = re.findall('Formula[\S\s]+?([A-Za-z0-9()]+)<', altpage)  # formula for compound
#						if not form:
#							form = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', altpage)  # formula for glycan
#						if form: urls21 = form[0]
#				if not urls21 or not re.findall("Comment",page): # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
#					ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)[0]
#					if ChEBI1:
#						ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
#						ChEBI22 =  re.sub("Formula","\nFormula",re.sub("<br/>","\n",re.sub("\n"," ",ChEBI2)))
#						ChEBI3 = re.findall('Formula .*',ChEBI22)
#						if ChEBI3:
#							urls21 = ChEBI3[0].replace(" ","").split("<td>")[1]
#			if not FormTest or not urls21: # It is not a generic formula and can be used in MB
#				urls21 = formula[0]
#		else: # In there is not associated formula then look in other DBs
#			ident = re.findall('KEGG.*(C[0-9]+)</title>',page)
#			if not ident: ident = re.findall('KEGG.*(G[0-9]+)</title>',page)
#			a = filter(None,[re.findall(ident[0]+'.*',x) for x in EF])
#			if a: urls21 = a[0][0].split("\t")[2]
#			if not urls21 or re.findall("Comment",page):	
#				page2 = re.sub("</tr>","</tr>\n",re.sub("Comment","\nComment",re.sub("\n"," ", page)))
#				altlink = re.findall(r'href="/dbget-bin/www_bget\?cpd:[A-Z0-9]+',page2)
#				if altlink: 
#					altlink = altlink[0].replace("href=\"","http://www.genome.jp")
#					altpage = getHtml(altlink,time)
#					form = re.findall('Formula[\S\s]+?([A-Za-z0-9()]+)<', altpage)  # formula for compound
#					if not form:
#						form = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', altpage)  # formula for glycan
#					if form: urls21 = form[0]
#			if not urls21 or not re.findall("Comment",page): # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
#				ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)[0]
#				if ChEBI1:
#					ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
#					ChEBI22 =  re.sub("Formula","\nFormula",re.sub("<br/>","\n",re.sub("\n"," ",ChEBI2)))
#					ChEBI3 = re.findall('Formula .*',ChEBI22)
#					if ChEBI3:
#						urls21 = ChEBI3[0].replace(" ","").split("<td>")[1]
#		return urls21 # Formula1
#	except Exception, e:
#		return ''
def getFormula(page,time,EF,specialCompounds):
    try:
        urls21 = ''
        formula = re.findall('Formula[\S\s]+?([A-Za-z0-9()\-]+)<', page)  # formula for compound
        if formula:
            if re.findall('\)n',formula[0]): #If there is a (group)n in the formula, we save the compound ID (it will be used in putativeReactions.ipynb)
                ID=re.findall('<title>KEGG COMPOUND: ([CG0-9]*)</title>',page)[0]
                with open(specialCompounds,'a') as f:
                    f.write(ID+'\n')
            CoreForm = re.sub('\(','',re.sub('\)n[0-9\-]*','',formula[0])) #remove the (group)n of the formula (consider only the compound with n=1)
            AtomList = sorted(set(re.findall('[A-Z]',CoreForm)))
            NewForm = []
            i = 0
            while i < len(AtomList): #loop for atoms (row)
                AtomIth = re.findall(AtomList[i]+'([0-9]+)',CoreForm)
                AtomInForm = re.findall(AtomList[i],CoreForm)
                dif = len(AtomInForm)-len(AtomIth)
                AtomIth = AtomIth + [str(dif)]
                AtomIth = eval(str(AtomIth).replace("\'","").replace(",","+").replace("[","").replace("]","").replace(" ",""))
                NewForm = NewForm + [AtomList[i],str(AtomIth)]
                i += 1
            formula = [str(NewForm).replace(", ","").replace("'","").replace("]","").replace("[","")]
            urls21 = formula[0]
        if not urls21:
            formula = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', page)  # formula for glycan
            if formula: urls21 = formula[0]
        if not urls21:
#			FormTest = re.findall('\)n', formula[0]) # check if it is a general formula
#			if FormTest: #If it is a generic formula look if exist an alternative compound
            if re.findall("Comment",page):
                page2 = re.sub("</tr>","</tr>\n",re.sub("Comment","\nComment",re.sub("\n"," ", page)))
                altlink = re.findall(r'href="/dbget-bin/www_bget\?cpd:[A-Z0-9]+',page2)
                if altlink:
                    altlink = altlink[0].replace("href=\"","http://www.genome.jp")
                    altpage = getHtml(altlink,time)
                    form = re.findall('Formula[\S\s]+?([A-Za-z0-9()]+)<', altpage)  # formula for compound
                    if not form:
                        form = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', altpage)  # formula for glycan
                    if form: urls21 = form[0]
            if not urls21 or not re.findall("Comment",page): # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
#				ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)[0]
#				if ChEBI1:
                ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)
                if ChEBI1:
                    ChEBI11 = ChEBI1[0]
                    ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI11,time)
#					ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
                    ChEBI22 =  re.sub("Formula","\nFormula",re.sub("<br/>","\n",re.sub("\n"," ",ChEBI2)))
                    ChEBI3 = re.findall('Formula .*',ChEBI22)
                    if ChEBI3:
                        urls21 = ChEBI3[0].replace(" ","").split("<td>")[1]
#			if not FormTest or not urls21: # It is not a generic formula and can be used in MB
#				urls21 = formula[0]
        if not urls21: # In there is not associated formula then look in other DBs
            ident = re.findall('KEGG.*(C[0-9]+)</title>',page)
            if not ident: ident = re.findall('KEGG.*(G[0-9]+)</title>',page)
            a = [_f for _f in [re.findall(ident[0]+'.*',x.split('\t\t')[0]) for x in EF] if _f]
            if a: urls21 = a[0][0].split("\t")[2]
            if not urls21 or re.findall("Comment",page):
                page2 = re.sub("</tr>","</tr>\n",re.sub("Comment","\nComment",re.sub("\n"," ", page)))
                altlink = re.findall(r'href="/dbget-bin/www_bget\?cpd:[A-Z0-9]+',page2)
                if altlink:
                    altlink = altlink[0].replace("href=\"","http://www.genome.jp")
                    altpage = getHtml(altlink,time)
                    form = re.findall('Formula[\S\s]+?([A-Za-z0-9()]+)<', altpage)  # formula for compound
                    if not form:
                        form = re.findall('Composition[\S\s]+?:hidden">([\S\s]+?)<br>', altpage)  # formula for glycan
                    if form: urls21 = form[0]
            if not urls21 or not re.findall("Comment",page): # If there is not Pubchem ID or if Pubchem does not contains the formula, then try with ChEBI
                ChEBI1 = re.findall('chebiId=CHEBI:([0-9]+)', page)
                if ChEBI1:
                    ChEBI1=ChEBI1[0]
                    ChEBI2 = getHtml('http://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:'+ChEBI1,time)
                    ChEBI22 =  re.sub("Formula","\nFormula",re.sub("<br/>","\n",re.sub("\n"," ",ChEBI2)))
                    ChEBI3 = re.findall('Formula .*',ChEBI22)
                    if ChEBI3:
                        urls21 = ChEBI3[0].replace(" ","").split("<td>")[1]
        if not urls21:
            urls21 = ''
        return urls21 # Formula1
    except Exception as e:
        print('Exception "'+str(e)+'" in getFormula')
        return ''


""""Compound: Extract the links from a HTML page"""  
def getCompParam(page,ident,time,EF,specialCompounds):
    try:
        #Associated reactions and links
        urls1 = [list(zip([x[0].replace("href=\"" , "http://www.genome.jp")],[x[1]])) for x in re.findall(r'(href=\"[^\'" >]+).>(R\w+)<', page)]

        # If the compound is a Glycan ...
        GlyTest = re.findall(r'KEGG GLYCAN: G[0-9]+', page)
        if GlyTest:
            urls01 = re.findall('Remark[\S\s]+Same as:[\S\s]+">(C[0-9]+)</a>', page) # principal identifier
            if urls01: # If the compound is a Glycan and it has an alternative compound
                urls02 = ident # secondary identifier
                urls22 = getFormula(page,time,EF,specialCompounds)
                urls8 =	re.findall('GlycomeDB[\S\s]+?glycomeId=([A-Z0-9]+)"', page) #GlycomeDB
                urls9 =	re.findall('GlycomeDB[\S\s]+?>(JCGG-[A-Z0-9]+)<', page) #JCGGDB
                urls01 = urls01[0]
                page2 = getHtml('http://www.genome.jp/dbget-bin/www_bget?cpd:'+urls01,time) # page of the primary compound
                urls3 = re.findall('>Name<[\S\s]+?.*hidden">([\S\s]+?)<br>', page.replace("\&","").replace(";",""))# # #Name
                urls21 = getFormula(page2,time,EF,specialCompounds)
                page=page2
            else: # If the compound is a Glycan and it has not an alternative compound
                urls01 = ident  # principal identifier
                urls02 = ident  # secondary identifier
                urls21 = getFormula(page,time,EF,specialCompounds) # principal formula
                urls22 = urls21 #secondary formula
                urls3 = [urls21] #Name
                urls8 =	re.findall('GlycomeDB[\S\s]+?glycomeId=([A-Z0-9]+)"', page) #GlycomeDB
                urls9 =	re.findall('GlycomeDB[\S\s]+?>(JCGG-[A-Z0-9]+)<', page) #JCGGDB
        else: # If the compound is not a Glycan
            urls01 = ident  # principal identifier
            urls02 = ident  # secondary identifier
            urls21 = getFormula(page,time,EF,specialCompounds)
            urls22 = urls21 #secondary formula
            urls3 = re.findall('>Name<[\S\s]+?.*hidden">([\S\s]+?)<br>', page.replace("\&","").replace(";",""))# # #Name
            urls8 =	re.findall('GlycomeDB[\S\s]+?glycomeId=([A-Z0-9]+)"', page) #GlycomeDB
            urls9 =	re.findall('GlycomeDB[\S\s]+?>(JCGG-[A-Z0-9]+)<', page) #JCGGDB

        #PubChem
        urls4 = re.findall('PubChem[\S\s]+?sid=([0-9]+)', page)
        #CheBI
        urls5 = re.findall('chebiId=CHEBI:([0-9]+)', page)
        #LIPIDMAPS
        urls6 = re.findall('LIPIDMAPS[\S\s]+?LMID=([A-Z0-9]+)"', page)
        #LipidBank
        urls7 =	re.findall('LipidBank[\S\s]+?id=([A-Z0-9]+)"', page)
        del GlyTest
        return list(zip([urls01],[urls02])) , list(zip([urls21],[urls22])) , urls1, urls3 , urls4 , urls5 , urls6 , urls7, urls8 , urls9
        # (ID1,ID2), (Formula1, Formula2), Associated reactions, Name, PubChem, CheBI, LIPIDMAPS, LipidBank, GlycomeDB, JCGGDB
    except Exception as e:
        print('Exception "'+str(e)+'" in getCompParam')
        return ''

""""Compound: Determine the atomic composition of a compound"""  
def atom(Formula):
    try:
        if 'C' in Formula:
            C = re.findall(r'C([0-9]+)', Formula)
            if not C:
                C = ['1']
        else:
            C = ['0']
        if 'H' in Formula:
            H = re.findall(r'H([0-9]+)', Formula)
            if not H:
                H = ['1']
        else:
            H = ['0']
        if 'O' in Formula:
            O = re.findall(r'O([0-9]+)', Formula)
            if not O:
                O = ['1']
        else:
            O = ['0']
        if 'N' in Formula:
            N = re.findall(r'N([0-9]+)', Formula)
            if not N:
                N = ['1']
        else:
            N = ['0']
        if 'P' in Formula:
            P = re.findall(r'P([0-9]+)', Formula)
            if not P:
                P = ['1']
        else:
            P = ['0']
        if 'S' in Formula:
            S = re.findall(r'S([0-9]+)', Formula)
            if not S:
                S = ['1']
        else:
            S = ['0']
        if 'R' in Formula:
            R = re.findall(r'R([0-9]+)', Formula)
            if not R:
                R = ['1']
        else:
            R = ['0']
        return C, H, O, N, P, S, R
    except Exception as e:
        print('Exception "'+str(e)+'" in atom with Formula: '+str(Formula))
        return ''

""""Compound: Determine the composition of a glycans"""  
def glycan(Formula):
    try:
        a = [re.split("\(|\)|\-",x[0]) for x in re.findall(r'\(([A-Za-z0-9\-\(\)]+)\)([0-9]+)', Formula)]
        b =[x[1] for x in re.findall(r'\(([A-Za-z0-9\-\(\)]+)\)([0-9]+)', Formula)]
        CompList = []
        z = 0
        while z < len(b):
            c = [x for x in a[z] if x]
            w = 0
            while w < len(c):
                CompList = CompList + [list(zip([c[w]],[b[z]]))]
                w = w+1
            z = z+1
        List = list(set([x[0][0] for x in CompList]))
        GlyComp = []
        z = 0
        while z < len(List):
            c = List[z]
            d = sum([int(x[0][1]) for x in CompList if x[0][0] == c])
            GlyComp = GlyComp + [list(zip([c],[d]))]
            z = z+1
        return GlyComp
    except Exception as e:
        print('Exception "'+str(e)+'" in glycan with Formula: '+str(Formula))
        return ''

####################### Subcellular specific Reactions and Metabolites ####################### 
""""Subcellular location of the metabolites and reactions"""  
def rxnSubcel(subcel,RxnList_CL, MetList_CL, RxnIdent_CL, MetIdent_CL, Compartment_CL,RxnList,MetList,MetEquiv):
    Rxn = subcel.ID
    if not subcel.Subcel: # if there is not subcelular location associated to a given reaction, then it is assumed that is in the cytosol
        subcel.Subcel = {'Cytosol' : ''},{'Cytosol' : ''}
#	ListCL = [x for x in [x for x in subcel.Subcel]]
#	ListCL = sorted(set([re.findall(r"'([A-Za-z \-]+)'",str(x).split(":")[0])[0] for x in subcel.Subcel]))
#	ListCL = sorted(set(str([re.findall("'([A-Za-z ]+)':",str(x)) for x in subcel.Subcel]).replace("^ ","").replace(" $","").replace("[","").replace("]","").replace("'","").split(", ")))
    ListCL = sorted(set(str([re.findall("'([A-Za-z ]+)':",str(x)) for x in subcel.Subcel]).replace("[","").replace("]","").replace("'","").split(", ")))
    if 'tmp' in locals(): del tmp
    e = 0
    while e < len(ListCL):
        if not ListCL[e] in Compartment_CL:
            Compartment_CL = Compartment_CL + [ListCL[e]]
        #Prefix:
        if len(re.sub(' $','',re.sub('^ ','',ListCL[e])).split(" "))>1:
            prefix = (ListCL[e].split(" ")[0][0]+ListCL[e].split(" ")[1][0]).lower().replace(" ","")
        else:
            if len(ListCL[e].split(" "))>1:
                prefix = ListCL[e][0:3].lower().replace(" ","")
            else:
                prefix = ListCL[e][0:2].lower().replace(" ","")
        #Reaction annotation:
        RxnList_CL[Rxn+'_'+prefix] = copy.deepcopy(RxnList[Rxn])
        RxnIdent_CL = RxnIdent_CL + [Rxn+'_'+prefix]
        # CL
        RxnList_CL[Rxn+'_'+prefix].Subcel =  ListCL[e]
        # ID
        RxnList_CL[Rxn+'_'+prefix].ID = Rxn+'_'+prefix
#		# CL-specific GPR
#		tmp =  copy.deepcopy(RxnList[Rxn].Subcel)
#		RxnList_CL[Rxn+'_'+prefix].GPR =  [x[ListCL[e]] for x in tmp]
        # CL-specific GPR
        tmp =  copy.deepcopy(RxnList[Rxn].Subcel)
        l=0
        GSPR = []
        GPR = []
        while l < len(tmp):
            if re.findall('\*',str(tmp[l])):
                if re.findall(ListCL[e],str(tmp[l])):
                    GSPR = GSPR + [tmp[l][ListCL[e]]]
            if not re.findall('\*',str(tmp[l])):
                if re.findall(ListCL[e],str(tmp[l])):
                    GPR = GPR + [tmp[l][ListCL[e]]]
            #print l
            l += 1
        GSPR = str(GSPR).replace("'","").replace(", "," or ")
        GPR = str(GPR).replace("'","").replace(", "," or ")
        RxnList_CL[Rxn+'_'+prefix].GPR =  [GSPR,GPR]
        del tmp
        ##### Substrates and Products are in the same CL than the reaction
        # CL-specific Substrates
        tmp = copy.deepcopy(RxnList[Rxn].Substrate())
        RxnList_CL[Rxn+'_'+prefix].SetSubstrate([[x[0],x[1],x[2]+ '_'+prefix] for x in tmp])
        SubsList = [x[2] for x in tmp]
        s = 0
        while s < len(SubsList):
            if SubsList[s] in MetEquiv:
                SubsList[s] = MetEquiv[SubsList[s]]
            if not SubsList[s]+'_'+prefix in MetIdent_CL:
                MetIdent_CL = MetIdent_CL + [SubsList[s]+'_'+prefix]
                MetList_CL[SubsList[s]+'_'+prefix] = copy.deepcopy(MetList[SubsList[s]])
                MetList_CL[SubsList[s]+'_'+prefix].ID1 = SubsList[s]+'_'+prefix
                MetList_CL[SubsList[s]+'_'+prefix].Subcel = ListCL[e]
            s = s + 1
        del tmp
        # CL-specific Products
        tmp = copy.deepcopy(RxnList[Rxn].Product())
        RxnList_CL[Rxn+'_'+prefix].SetProduct([[x[0],x[1],x[2]+ '_'+prefix] for x in tmp])
        ProdList = [x[2] for x in tmp]
        s = 0
        while s < len(ProdList):
            if ProdList[s] in MetEquiv:
                ProdList[s] = MetEquiv[ProdList[s]]
            if not ProdList[s]+'_'+prefix in MetIdent_CL:
                MetIdent_CL = MetIdent_CL + [ProdList[s]+'_'+prefix]
                MetList_CL[ProdList[s]+'_'+prefix] = copy.deepcopy(MetList[ProdList[s]])
                MetList_CL[ProdList[s]+'_'+prefix].ID1 = ProdList[s]+'_'+prefix
                MetList_CL[ProdList[s]+'_'+prefix].Subcel = ListCL[e]
            s = s + 1
        #print e
        e = e + 1
        del tmp
    return Compartment_CL

####################### Transporter ####################### 



####################### Compare with database ####################### 
