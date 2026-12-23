exec(open('../figs/common.py').read())
import pandas as pd, sys, os
sys.path.insert(0, os.path.abspath("..")); sys.path.insert(0, os.path.abspath("."))
from load_audit import load_audit
import sys
from PIL import Image
from matplotlib.patches import FancyArrowPatch
sys.path.insert(0,'..'); from sitecode import coag_metal
OUT='.'; PRE='.'
A=load_audit('../data/Data_file_1_evidence_audit.xlsx')
P=A[A.type_code=='P']; C=P[P.area=='Coagulation'].copy(); O=P[(P.domain=='Water treatment')&(P.area!='Coagulation')]
import json
SJ=json.load(open('../stats.json')); NC=len(P[P.area=='Coagulation']); NMET=int(SJ['coag_metal_identified'].split('/')[0]); NSITE=int(SJ['P_coag']['site'].split('/')[0])
st=pd.read_csv('../data/coag_setting.csv'); C=C.merge(st,on='corpus_id')
SPC={'random':'#56B4E9','not stated':'#A6A6A6','temporal':'#E69F00','grouped':'#009E73','external':'#009E73'}
f=fig(183,218)
def title(x,y,L,t):
    f.text(x/183,1-y/218,L,fontsize=8,fontweight='bold',va='top'); f.text((x+3.6)/183,1-y/218,t,fontsize=7,fontweight='bold',va='top')
# ================= a =================
title(0,1,'a',f'The chemistry a coagulant brings to water, and what the {NC} models were given')
HA=104
bg=ax(f,0,6,183,HA); bg.axis('off'); bg.set_xlim(0,183); bg.set_ylim(HA,0)
bg.add_patch(FancyBboxPatch((0.5,0.5),119,HA-1.5,boxstyle='round,pad=0,rounding_size=2',fc='#F4F6F9',ec='none'))
bg.add_patch(FancyBboxPatch((122.5,0.5),60,HA-1.5,boxstyle='round,pad=0,rounding_size=2',fc='#F4F6F9',ec='none'))
def place(fn,xc,yc,w):
    im=Image.open('structures_png/t_'+fn+'.png'); h=w*im.size[1]/im.size[0]
    ia=ax(f,xc-w/2,6+yc-h/2,w,h); ia.imshow(im); ia.axis('off')
xs=lambda pH: 6+(pH-4)*(108/5.0)
def row(y0,head,items,arrows,segs):
    bg.text(3,y0,head,fontsize=6.3,fontweight='bold',va='top')
    for fn,xc,w,lab,sub in items:
        place(fn,xc,y0+13.5,w)
        bg.text(xc,y0+24.6,lab,ha='center',va='top',fontsize=6.0); bg.text(xc,y0+27.9,sub,ha='center',va='top',fontsize=5.4,color='#444444')
    for x0,x1,t in arrows:
        bg.annotate('',xy=(x1,y0+13.5),xytext=(x0,y0+13.5),arrowprops=dict(arrowstyle='-|>',lw=0.8,color='#333333',mutation_scale=7))
        bg.text((x0+x1)/2,y0+11.2,t,ha='center',fontsize=5.6)
    yb=y0+31.6
    for a0,a1,c,t in segs:
        bg.add_patch(Rectangle((xs(a0),yb),xs(a1)-xs(a0),5.0,fc=c,ec='white',lw=0.6)); bg.text((xs(a0)+xs(a1))/2,yb+2.5,t,ha='center',va='center',fontsize=5.0,linespacing=0.95)
    for pH in range(4,10): bg.plot([xs(pH)]*2,[yb+5.0,yb+5.9],color='#333333',lw=0.5); bg.text(xs(pH),yb+6.1,str(pH),ha='center',va='top',fontsize=5.4)
    bg.text(xs(9)+1.5,yb+6.1,'pH',fontsize=5.6,va='top')
row(3.6,'Aluminium coagulants (alum, PACl)',
    [('al_aqua',14,17,'[Al(H$_2$O)$_6$]$^{3+}$','monomer'),('al_oh',42,17,'[Al(OH)(H$_2$O)$_5$]$^{2+}$','first hydrolysis'),
     ('al13',71,22,'Al$_{13}$ Keggin cation','[AlO$_4$Al$_{12}$(OH)$_{24}$(H$_2$O)$_{12}$]$^{7+}$'),('al_floc',101,24,'Al(OH)$_3$(am)','sweep floc')],
    [(25,31,'−H$^+$'),(52.5,58.5,'OH/Al ↑'),(84,88.5,'pH ↑')],
    [(4,5.2,'#DCE6F2','Al$^{3+}$ and small polymers:\ncharge neutralisation'),(5.2,6.2,'#C9D9EC','Al$_{13}$ and polymers'),(6.2,8.2,'#E9D8B4','Al(OH)$_3$(am): sweep flocculation'),(8.2,9,'#DCE6F2','Al(OH)$_4^-$')])
row(51.0,'Iron(III) coagulants (ferric chloride, ferric sulfate)',
    [('fe_aqua',14,17,'[Fe(H$_2$O)$_6$]$^{3+}$','monomer'),('fe_oh',42,17,'[Fe(OH)(H$_2$O)$_5$]$^{2+}$','first hydrolysis'),
     ('fe_dimer',71,22,'[Fe$_2$(OH)$_2$(H$_2$O)$_8$]$^{4+}$','μ-OH dimer'),('fe_floc',101,24,'Fe(OH)$_3$(am)','ferrihydrite, sweep floc')],
    [(25,31,'−H$^+$'),(52.5,58.5,'OH/Fe ↑'),(84,88.5,'pH ↑')],
    [(4,5.2,'#EFE0D2','Fe(III) hydroxo cations:\ncharge neutralisation'),(5.2,9,'#E2C7A6','Fe(OH)$_3$(am), ferrihydrite: sweep flocculation over a wider pH range')])
bg.text(3,HA-6.0,'log $^*$K$_{11}$: Al$^{3+}$ −4.98, Fe$^{3+}$ −2.20; Fe(III) hydrolyses and precipitates at lower pH than Al(III).',fontsize=5.2,va='bottom',color='#333333')
bg.text(3,HA-2.4,'Basicity (OH/M) and the Al$_{13}$ fraction ($^{27}$Al NMR, ferron assay) set which species forms at a given dose.',fontsize=5.2,va='bottom',color='#333333')
# right box
bg.text(125,4.2,f'Inputs of the {NC} coagulation models',fontsize=6.3,fontweight='bold',va='top')
items=['raw-water turbidity, pH, temperature,\nalkalinity, conductivity','organic matter (UV$_{254}$, DOC, colour)','flow, coagulant dose or type',f'current density and time (EC, {(C.setting=="EC").sum()} studies)','floc images (16 studies)']
for i,t in enumerate(items):
    yy=12+i*9.0; bg.add_patch(Circle((126.5,yy+1.1),0.9,fc='#2C5F9E',ec='none')); bg.text(129,yy,t,fontsize=5.8,va='top',linespacing=0.95)
bg.add_patch(FancyBboxPatch((125,62),55,24,boxstyle='round,pad=0,rounding_size=1.2',fc='white',ec='#D55E00',lw=0.7))
bg.text(127,64.3,'Coordination quantities offered',fontsize=5.9,fontweight='bold',va='top',color='#D55E00')
for i,t in enumerate([f'hydrolysis constants, speciation: 0 of {NC}',f'Al$_{{13}}$ fraction or basicity: 0 of {NC}',f'hydrolysis species named in text: {NSITE} of {NC}']):
    bg.text(127,69.6+i*5.0,t,fontsize=5.6,va='top')
# ================= b funnel =================
title(0,114,'b','From coagulant to coordination chemistry')
a=ax(f,24,122,32,36)
lab=['Coagulation\nstudies','Coagulant metal\nidentified','Hydrolysis species\nnamed','Coordination\ndescriptor used']; v=[NC,NMET,NSITE,0]
cols=['#2C5F9E','#5B8CC4','#A9C4E4','#D55E00']
sd(pd.DataFrame({'stage':[l_.replace(chr(10),' ') for l_ in lab],'studies':v}),'b')
for i,(l,x) in enumerate(zip(lab,v)):
    yy=3-i; a.barh(yy,max(x,0.0),height=0.62,color=cols[i],lw=0); a.text(x+4,yy,str(x),va='center',fontsize=6.5,fontweight='bold')
a.set_yticks([3,2,1,0]); a.set_yticklabels(lab,fontsize=5.9,linespacing=0.95); a.set_xlim(0,230); a.set_xlabel('Studies'); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False)
# ================= c setting x split =================
title(62,114,'c','Setting and strictest test')
a=ax(f,80,122,40,36)
setn=[('Plant','Plant\noperation'),('Jar','Jar tests,\nlaboratory'),('EC','Electro-\ncoagulation')]
order=[('random','random split'),('not stated','not stated'),('temporal','temporal'),('grouped','grouped or external')]
for i,(k,lbl) in enumerate(setn):
    S=C[C.setting==k]; x=0; yy=2-i
    for s,nm in order:
        n=(S.strictest_split.isin(['grouped','external'])).sum() if s=='grouped' else (S.strictest_split==s).sum()
        a.barh(yy,n,left=x,height=0.62,color=SPC[s],lw=0)
        if n>=3: a.text(x+n/2,yy,str(n),ha='center',va='center',fontsize=5.8,color='white' if s in ('random','grouped') else 'black')
        x+=n
    a.text(x+2,yy,f'{len(S)}',va='center',fontsize=6.2,fontweight='bold')
a.set_yticks([2,1,0]); a.set_yticklabels([s[1] for s in setn],fontsize=5.9,linespacing=0.95); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False)
a.set_xlim(0,max(len(C[C.setting==k_]) for k_,_ in setn)*1.12); a.set_xlabel('Studies')
sd(pd.DataFrame([{'setting':s1.replace('-'+chr(10),'').replace(chr(10),' '),**{nm:int(C[C.setting==k_].strictest_split.isin(['grouped','external']).sum() if s=='grouped' else (C[C.setting==k_].strictest_split==s).sum()) for s,nm in order},'total':int((C.setting==k_).sum())} for k_,s1 in setn]),'c')
la=ax(f,62,163,60,5); la.axis('off'); la.set_xlim(0,58); la.set_ylim(0,1)
for i,(s,nm) in enumerate(order):
    x0=[0,15,29,42][i]; la.add_patch(Rectangle((x0,0.3),2.2,0.45,fc=SPC[s],lw=0)); la.text(x0+3,0.52,nm,fontsize=5.6,va='center')
# ================= d practice comparison =================
title(124,114,'d','Coagulation against other treatment models')
a=ax(f,151,122,30,36)
pr=[('Random split only',lambda S:S.strictest_split=='random'),('Split not stated',lambda S:S.strictest_split=='not stated'),('Temporal hold-out',lambda S:S.strictest_split=='temporal'),
    ('Grouped or external',lambda S:S.strictest_split.isin(['grouped','external'])),('Metal site named',lambda S:S['site_named (derived)']=='yes'),
    ('Coord. descriptor',lambda S:S.feature_type=='coord'),('Prospective test',lambda S:S.prospective_test!='none'),('Code or data linked',lambda S:S.code_or_data_link=='yes')]
for i,(nm,fn) in enumerate(pr):
    yy=len(pr)-1-i
    vals=[]
    for S,c,mk in ((C,'#D55E00','o'),(O,'#2C5F9E','D')):
        k=fn(S).sum(); n=len(S); p=100*k/n; lo,hi=wilson(k,n); vals.append(p)
        a.plot([100*lo,100*hi],[yy,yy],color=c,lw=0.7,alpha=0.6); a.scatter(p,yy,s=13,color=c,marker=mk,lw=0,zorder=3)
    a.plot(vals,[yy,yy],color='#BBBBBB',lw=0.6,zorder=1)
a.set_yticks(range(len(pr))); a.set_yticklabels([p[0] for p in pr][::-1],fontsize=5.9); a.tick_params(axis='y',length=0)
a.set_xlim(-3,100); a.set_xticks([0,50,100]); a.set_xlabel('Share of studies (%)'); a.spines['left'].set_visible(False)
a.grid(axis='x',lw=0.3,color='#DDDDDD')
sd(pd.DataFrame([{'measure':nm,'group':g_,'count':int(fn(S_).sum()),'total':len(S_),'percent':round(100*fn(S_).mean(),2),'ci95 low':round(100*wilson(int(fn(S_).sum()),len(S_))[0],2),'ci95 high':round(100*wilson(int(fn(S_).sum()),len(S_))[1],2)} for nm,fn in pr for S_,g_ in ((C,'coagulation'),(O,'other treatment'))]),'d')
la=ax(f,128,163,55,5); la.axis('off'); la.set_xlim(0,55); la.set_ylim(0,1)
la.scatter([2],[0.52],s=13,color='#D55E00',marker='o',lw=0); la.text(4,0.52,f'coagulation ({len(C)})',fontsize=5.6,va='center')
la.scatter([27],[0.52],s=13,color='#2C5F9E',marker='D',lw=0); la.text(29,0.52,f'other treatment ({len(O)})',fontsize=5.6,va='center')
# ================= e R2 by setting =================
title(0,168,'e','Reported accuracy is high in every setting')
a=ax(f,12,175,80,36)
rng=np.random.default_rng(3)
for i,(k,lbl) in enumerate(setn):
    S=C[C.setting==k].dropna(subset=['best_test_R2'])
    v=S.best_test_R2.clip(lower=0.5).values; x=i+rng.uniform(-0.22,0.22,len(v))
    a.scatter(x,v,s=9,c=[SPC[s] for s in S.strictest_split],lw=0,alpha=0.9,zorder=3)
    md=np.median(S.best_test_R2); a.plot([i-0.3,i+0.3],[md,md],color='#262626',lw=0.9,zorder=4); a.text(i+0.33,md,f'{md:.2f}',va='center',fontsize=5.8)
    a.text(i,1.035,f'n = {len(S)}',ha='center',fontsize=5.8)
a.set_xticks([0,1,2]); a.set_xticklabels(['Plant operation','Jar tests, laboratory','Electrocoagulation'],fontsize=6); a.set_xlim(-0.5,2.6); a.set_ylim(0.47,1.06)
a.set_ylabel('Best reported test R$^2$'); a.set_yticks([0.5,0.6,0.7,0.8,0.9,1.0])
sd(C.dropna(subset=['best_test_R2'])[['corpus_id','setting','strictest_split','best_test_R2']].assign(R2_plotted=lambda x:x.best_test_R2.clip(lower=0.5)),'e')
r=C[C.corpus_id==545].iloc[0]
a.annotate('leave-one-month-out\nR$^2$ = −0.39 (drawn at 0.5)',xy=(0,0.5),xytext=(0.35,0.58),fontsize=5.6,arrowprops=dict(arrowstyle='-',lw=0.4,color='#666666'),linespacing=0.95)
# ================= f per year =================
title(100,168,'f','Coagulation studies per year')
a=ax(f,108,175,72,36)
yrs=list(range(2019,2027)); bot=np.zeros(len(yrs))
for k,lbl,c in (('Plant','plant operation','#2C5F9E'),('Jar','jar tests, laboratory','#74ADD1'),('EC','electrocoagulation','#E69F00')):
    v=np.array([((C.setting==k)&(C.year==y)).sum() for y in yrs]); a.bar(yrs,v,bottom=bot,width=0.7,color=c,lw=0,label=lbl); bot+=v
for y,b in zip(yrs,bot): a.text(y,b+1,str(int(b)),ha='center',fontsize=5.8)
a.set_xticks(yrs); a.set_xticklabels(["'"+str(y)[2:] for y in yrs]); a.set_ylabel('Studies'); a.set_ylim(0,max(bot)*1.12)
a.legend(loc='upper left',fontsize=5.8,handlelength=0.9,borderaxespad=0.2)
sd(pd.DataFrame({'year':yrs,**{lbl:[int(((C.setting==k)&(C.year==y)).sum()) for y in yrs] for k,lbl,c in (('Plant','plant operation','#2C5F9E'),('Jar','jar tests, laboratory','#74ADD1'),('EC','electrocoagulation','#E69F00'))}}),'f')
flush('Fig9')
f.savefig('Fig9.pdf'); f.savefig('Fig9.png',dpi=300,facecolor='white')
print(len(C),len(O))
