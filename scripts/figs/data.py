import pandas as pd, sys, os
sys.path.insert(0, os.path.abspath("..")); sys.path.insert(0, os.path.abspath("."))
from load_audit import load_audit
import numpy as np, re, json
DD='../data/'
A=load_audit('../data/Data_file_1_evidence_audit.xlsx')
X=pd.read_excel(DD+'Data_file_2_descriptors_sorbents_credit.xlsx',sheet_name=None)
P=A[A.type_code!='R'].copy()
EVM={'prospective':'Prospective','measured':'Measured','computed':'Computed'}
P['evidence']=P['evidence (derived)'].map(EVM)
P['site_named']=P['site_named (derived)']=='yes'
P['text']=(P.title.astype(str)+' | '+P.note.astype(str)+' | '+P.coordination_site.astype(str))
MOTIFS=[('Zr6','UiO|MOF-80[18]|Zr6|Zr-MOF|zirconium|Zr node|Zr-based'),
        ('AlOH',r'MOF-303|CAU-10|MIL-53|MIL-160|Al-fum|alumin\w* fumarate|LAMOF|MOF-521'),
        ('OMS','MOF-74|dobdc|open metal|BTDD|Co2Cl2|HKUST|paddle'),
        ('SAC',r'single-atom|single atom|\bSACs?\b|M–Nx?|M-Nx?|–N4|-N4|N4 site|Cu–Nx|Fe–N|dual-atom|TM–N'),
        ('MOH',r'arsen|phosphat|fluorid|oxyanion|\bLa\b|La-|lanthan|uran|U\(VI\)'),
        ('PBA',r'Prussian|PBA|hexacyano')]
for k,pat in MOTIFS: P['m_'+k]=P.text.str.contains(pat,case=False,regex=True)
TASK={'L':'Extract','P':'Predict','G':'Generate','A':'Agent'}
P['process']=P.area
CR=X['S8_credit']; S5n=X['Table3_metal_nodes']; S7=X['S7_sorbents']
