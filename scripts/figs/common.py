import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, os, re
from matplotlib.patches import Rectangle, FancyBboxPatch, Polygon, Circle, Wedge, PathPatch
from matplotlib.path import Path
OUT='art'; PRE='preview'
os.makedirs(OUT,exist_ok=True); os.makedirs(PRE,exist_ok=True)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':6.5,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,
 'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,'xtick.major.size':2.2,'ytick.major.size':2.2,
 'xtick.direction':'out','ytick.direction':'out','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,
 'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold',
 'axes.edgecolor':'#262626','xtick.color':'#262626','ytick.color':'#262626','text.color':'#000000','axes.labelcolor':'#000000',
 'legend.frameon':False,'legend.fontsize':6.5,'axes.unicode_minus':True,'savefig.transparent':True,'axes.labelpad':2,'xtick.major.pad':1.5,'ytick.major.pad':1.5,'lines.linewidth':0.8,'hatch.linewidth':0.5})
MM=1/25.4
DOM={'Materials':'#E08214','Water harvesting':'#74ADD1','Water treatment':'#2C5F9E'}
TYP={'P':'#0072B2','L':'#CC79A7','A':'#E69F00','G':'#009E73','R':'#BBBBBB'}
TYN={'P':'Predictive','L':'LLM method','A':'Agent','G':'Generative','R':'Review'}
EVC={'Computed':'#A6A6A6','Measured':'#56B4E9','Prospective':'#D55E00'}
ZC={2:'#009E73',3:'#E69F00',4:'#0072B2'}
DK='#262626'
def fig(w,h): 
    f=plt.figure(figsize=(w*MM,h*MM)); f._wh=(w,h); return f
def ax(f,l,t,w,h,**k):
    W,H=f._wh; return f.add_axes([l/W,1-(t+h)/H,w/W,h/H],**k)
def save(f,name):
    f.savefig(f'{OUT}/{name}.pdf'); f.savefig(f'{PRE}/{name}.png',dpi=300,transparent=False,facecolor='white'); plt.close(f)
def wilson(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return c-h,c+h
# ---------- source data: the values behind every chart panel are written next to the artwork ----------
import json as _json, pandas as _pd, matplotlib.colors as _mc
from matplotlib.container import BarContainer as _BC
from matplotlib.collections import PathCollection as _PC
SRC='source'; os.makedirs(SRC,exist_ok=True)
_SD=[]
def sd(df,sheet='data'):
    """Register the table a panel is drawn from; written when the panel is saved."""
    _SD.append((sheet,_pd.DataFrame(df).reset_index(drop=True)))
def _generic(f):
    rows=[]
    for ai,a in enumerate(f.axes):
        for bc in a.containers:
            if isinstance(bc,_BC):
                for r in bc.patches: rows.append({'axes':ai+1,'element':'bar','x':r.get_x(),'y':r.get_y(),'width':r.get_width(),'height':r.get_height()})
        for c in a.collections:
            if isinstance(c,_PC):
                for x,y in c.get_offsets(): rows.append({'axes':ai+1,'element':'point','x':float(x),'y':float(y)})
    return _pd.DataFrame(rows)
def flush(name,f=None):
    global _SD
    tabs=_SD if _SD else ([('plotted values',_generic(f))] if f is not None else [])
    out={}
    for sh,df in tabs:
        k=sh; j=2
        while k in out: k=f'{sh} {j}'; j+=1
        out[k]=_json.loads(df.to_json(orient='split',index=False,force_ascii=False))
    _json.dump(out,open(f'{SRC}/{name}.json','w',encoding='utf-8'),ensure_ascii=False)
    _SD=[]
if '_save0' not in globals():
    _save0=save
    def save(f,name):
        flush(name,f); _save0(f,name)
