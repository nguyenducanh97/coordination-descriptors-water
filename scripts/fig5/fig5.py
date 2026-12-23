"""Main-text Fig. 5: practices, inputs and metals of the 502 predictive studies. Panels b-d from Data file 1; panel a = areas x practices."""
import sys;sys.path.insert(0,'..')
from load_audit import load_audit
D=load_audit('../data/Data_file_1_evidence_audit.xlsx');P=D[D.type_code=='P'].copy()
import re
from collections import Counter,defaultdict
# two-letter symbols may follow another symbol or a bracket (MnFe-LDH, (Zr, La, Fe)); CoRE is a MOF database, not cobalt; Y must stand alone
EL=r'(?!CoRE)(Al|Fe|Zr|La|Ce|Cu|Co|Ni|Mn|Zn|Ti|Mg|Cr|Ag|Bi|Mo|Ga|Ru|Pd|Pt|Au|Ir|Hf|Nb)(?![a-z])|(?<![A-Za-z(])(Y)(?![a-z])'
NAME={r'alumin|\balum\b|\bPACl\b':'Al',r'ferric|ferrous|\biron\b|goethite|hematite|magnetite|ferrihydrite|ferrate':'Fe','zirconium|UiO|MOF-80[18]|PCN-22|NU-1000|DUT-67':'Zr','lanthan':'La','cerium':'Ce',r'copper|HKUST|\bCuO':'Cu','cobalt|ZIF-67':'Co','nickel':'Ni','manganese|birnessite|\\bMnO':'Mn','zinc|ZIF-8':'Zn','titan':'Ti','magnesium':'Mg'}
def els(s):
    s=str(s);return {a or b for a,b in re.findall(EL,s)}|{v for k,v in NAME.items() if re.search(k,s,re.I)}
N=P[P['site_named (derived)']=='yes'].copy();N['els']=N.coordination_site.map(els)
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt,numpy as np,pandas as pd,pymupdf,matplotlib.font_manager as fm,glob
from matplotlib.path import Path
from matplotlib.patches import PathPatch,Rectangle,Circle
for f in glob.glob('fonts/*.ttf'): fm.fontManager.addfont(f)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':6,'pdf.fonttype':42,'axes.linewidth':.5})
G,B,Y,S,DB,T,NV,INK='#3FA68A','#5692C0','#D9A227','#A9B2BD','#2F6FA8','#C5603F','#34445E','#000000'
W,H0=518.74,240;TOP=14;Y2=TOP+H0+12;HB=202;HT=Y2+HB
fig=plt.figure(figsize=(W/72,HB/72));c=fig.add_axes([0,0,1,1]);c.set_xlim(0,W);c.set_ylim(HB,0);c.axis('off')
def ttl(x,l,t): c.text(x,0,l,fontsize=9,fontweight='bold',va='top');c.text(x+12,1.2,t,fontsize=7.5,fontweight='bold',va='top')
tx=lambda x,y,s,**k:c.text(x,y,s,**{**dict(va='center',fontsize=6),**k})
SRC={}
# b ---- inputs by area
ttl(0,'b','What each model was given')
ar=[a for a in P.area.value_counts().index if (P.area==a).sum()>=5]
order=['Coagulation','Organics, PFAS','Oxyanions','Heavy metals','AOP / Fenton','Water harvesting','Nitrate reduction','Membranes, CDI','Resource recovery','Uranium','Other sorbates'];assert set(order)==set(ar)
F=[('coord','Coordination',G),('comp','Composition, geometry',B),('learn','Learned',Y),('proc','Process only',S)]
x0,w=64,82
for (k,l,col),(lx,ly) in zip(F,[(0,20),(50,20),(0,30),(50,30)]):
    c.add_patch(Rectangle((lx,ly-2.6),5.2,5.2,fc=col));tx(lx+7.5,ly,l)
yy=[43+i*11 for i in range(11)]+[43+11*11+4];rows=[]
for y,a in zip(yy,order+['All predictive']):
    s=P if a=='All predictive' else P[P.area==a];n=len(s);x=x0;k0=(s.feature_type=='coord').sum()
    tx(0,y,a,fontweight='bold' if a[:3]=='All' else 'normal')
    for k,l,col in F:
        v=(s.feature_type==k).sum();ww=w*v/n
        if v: c.add_patch(Rectangle((x,y-3.9),ww,7.8,fc=col,ec='white',lw=.4))
        x+=ww;rows.append((a,n,l,int(v),round(100*v/n,1)))
    tx(x0+w+25,y,f'{k0}/{n}',ha='right',fontweight='bold' if k0 else 'normal',color=INK if k0 else '#6A737E')
c.plot([0,x0+w+25],[43+10*11+7.6]*2,color=NV,lw=.6)
tx(x0+w+25,33,'coord.',ha='right',fontstyle='normal',fontsize=5.5)
ax_y=yy[-1]+8
for p in(0,50,100): c.plot([x0+w*p/100]*2,[ax_y-2.5,ax_y],color=NV,lw=.4);tx(x0+w*p/100,ax_y+5,str(p),ha='center',fontsize=5.5)
tx(x0+w/2,ax_y+13,'Share of studies in the area (%)',ha='center')
SRC['b inputs by area']=pd.DataFrame(rows,columns=['application area','predictive studies','input type','studies','% of area'])
# c ---- the 38 descriptor studies
X0=194;ttl(X0,'c','Few descriptor studies pass every test')
d=P[P.feature_type=='coord'].copy()
d['L']=np.where(d.label_source=='sim','Computed','Measured');d['T']=d.strictest_split.map(lambda s:'Held out' if s in('grouped','external') else 'Random' if s=='random' else 'Not stated')
d['O']=d.prospective_test.map({'material':'Made','conditions':'Conditions','none':'Not tested'})
cols=[('L',['Computed','Measured']),('T',['Random','Not stated','Held out']),('O',['Not tested','Conditions','Made'])]
xs=[X0,X0+62,X0+118];u=3.05;gap=7;top=41;nw=4.2
g=d.groupby(['L','T','O']).size().reset_index(name='n');pos={}
for i,(k,lv) in enumerate(cols):
    y=top+(2-len(lv)+1)*gap/2
    for v in lv:
        n=int((d[k]==v).sum());pos[k,v]=[y,n];c.add_patch(Rectangle((xs[i],y),nw,n*u,fc=NV,zorder=3))
        y+=n*u+gap
idx={v:i for k,lv in cols for i,v in enumerate(lv)}
def hi(r): return r['T']=='Held out' and r.O=='Made'
def col(r): return T if hi(r) else '#8DB0CF' if r.L=='Computed' else '#9FD2C4'
def ribbon(xa,ya,xb,yb,h,cc,z,al):
    m=(xa+xb)/2;v=[(xa,ya),(m,ya),(m,yb),(xb,yb),(xb,yb+h),(m,yb+h),(m,ya+h),(xa,ya+h),(xa,ya)];q=[1,4,4,4,2,4,4,4,79]
    c.add_patch(PathPatch(Path(v,q),fc=cc,ec='white',lw=.25,alpha=al,zorder=z))
for a,b in(('L','T'),('T','O')):
    oa={k:v[0] for k,v in pos.items()};ob=dict(oa);R=list(g.iterrows());geo={}
    third='O' if a=='L' else 'L'
    for i,r in sorted(R,key=lambda t:(idx[t[1][a]],idx[t[1][b]],idx[t[1][third]])): geo[i]=[oa[a,r[a]]];oa[a,r[a]]+=r.n*u
    kb=(lambda t:(idx[t[1][b]],idx[t[1]['L']],idx[t[1]['O']])) if a=='L' else (lambda t:(idx[t[1][b]],idx[t[1][a]],idx[t[1]['L']]))
    # inside the test column keep the outgoing order (by outcome), so that a study enters and leaves at the same height
    if a=='L': kb=lambda t:(idx[t[1]['T']],idx[t[1]['O']],idx[t[1]['L']])
    for i,r in sorted(R,key=kb): geo[i].append(ob[b,r[b]]);ob[b,r[b]]+=r.n*u
    i0=[k for k,_ in cols].index(a)
    for i,r in R: ribbon(xs[i0]+nw,geo[i][0],xs[i0+1],geo[i][1],r.n*u,col(r),2 if hi(r) else 1,1 if hi(r) else .85)
for i,h in enumerate(['Labels','Test','Outcome']): tx(xs[i]+(0 if i==0 else nw/2),29,h,fontweight='bold',ha=['left','center','center'][i])
lab={'Computed':'computed','Measured':'measured','Random':'random\nsplit','Not stated':'not stated','Held out':'held out','Not tested':'not tested','Conditions':'conditions','Made':'made'}
for (k,v),(y,n) in pos.items():
    i=[q for q,_ in cols].index(k);ym=y+n*u/2
    if i<2: c.text(xs[i]+nw+2.5,ym,f'{n}',fontsize=7.5,fontweight='bold',va='center',zorder=5);tx(xs[i]+nw+(13 if n>9 else 8.5),ym,lab[v],zorder=5)
    else: c.text(xs[i]+nw+2.5,ym-3.6,f'{n}',fontsize=7.5,fontweight='bold',va='center',zorder=5);tx(xs[i]+nw+2.5,ym+3.8,lab[v],zorder=5)
yb=ax_y+5;c.add_patch(Rectangle((X0,yb-2.6),5.2,5.2,fc=T));tx(X0+8,yb,'measured labels, held-out test and')
tx(X0+8,yb+8,'material made: 3 studies')
SRC['c descriptor studies']=g.rename(columns={'L':'labels','T':'strictest test','O':'prospective test','n':'studies'})
# d ---- metals
X1=366;ttl(X1,'d','Metals named, rarely described')
n=Counter();k=Counter()
for _,r in N.iterrows():
    for e in r.els:n[e]+=1;k[e]+=r.feature_type=='coord'
top10=[e for e,_ in sorted(n.items(),key=lambda t:(-t[1],t[0]))][:10];print([(e,n[e],k[e]) for e in top10],'none',(N.els.map(len)==0).sum())
HOST={'Fe':'MILs, oxides, Fe–N','Zn':'ZIF-8, MOF-5, LDHs','Al':'Al–OH, LDHs, Al13','Co':'ZIF-67, Co–N','Zr':'UiO-66, MOF-808','Cu':'HKUST-1, Cu–N','Mg':'LDHs, MOF-74','La':'La–O, La(OH)3','Ni':'LDHs','Ce':'CeO2, Ce MOFs'}
c.add_patch(Rectangle((X1,17.4),5.2,5.2,fc='#BCD0E2'));tx(X1+7.5,20,'studies naming the metal')
c.add_patch(Rectangle((X1,27.4),5.2,5.2,fc=G));tx(X1+7.5,30,'of these, with a coordination descriptor')
xb=X1+14;sc=100/60
dy=(yy[-1]-43)/9
for i,e in enumerate(top10):
    y=43+i*dy;tx(xb-4,y,e,ha='right',fontweight='bold')
    c.add_patch(Rectangle((xb,y-4.4),n[e]*sc,8.8,fc='#BCD0E2'))
    if k[e]: c.add_patch(Rectangle((xb,y-4.4),k[e]*sc,8.8,fc=G))
    tx(xb+n[e]*sc+3,y,f'{k[e]}/{n[e]}',fontweight='bold' if k[e] else 'normal')
    
c.plot([xb,xb],[37,ax_y-2.5],color=NV,lw=.6);c.plot([xb,xb+100],[ax_y-2.5]*2,color=NV,lw=.6)
for p in(0,20,40,60): c.plot([xb+p*sc]*2,[ax_y-2.5,ax_y],color=NV,lw=.4);tx(xb+p*sc,ax_y+5,str(p),ha='center',fontsize=5.5)
tx(xb+50,ax_y+13,'Predictive studies',ha='center')
SRC['d metals named']=pd.DataFrame([(e,n[e],k[e]) for e in n],columns=['metal','studies naming the metal at the site','of these, with a coordination descriptor']).sort_values('studies naming the metal at the site',ascending=False)
fig.savefig('low.pdf',transparent=True);plt.close(fig)
# a ---- heatmap
from matplotlib.colors import LinearSegmentedColormap as LC
fa=plt.figure(figsize=(W/72,(TOP+H0)/72));c=fa.add_axes([0,0,1,1]);c.set_xlim(0,W);c.set_ylim(TOP+H0,0);c.axis('off')
ttl(0,'a','Practices differ by application area')
CM={'t':LC.from_list('t',['#FFFFFF','#8DB0CF','#2F6FA8']),'c':LC.from_list('c',['#FFFFFF','#93CDBD','#3FA68A']),'p':LC.from_list('p',['#FFFFFF','#EBCB85','#D9A227'])}
C=[('Random\nsplit only','t',lambda s:s.strictest_split=='random'),('Split not\nstated','t',lambda s:s.strictest_split=='not stated'),('Temporal\nhold-out','t',lambda s:s.strictest_split=='temporal'),('Grouped or\nexternal','t',lambda s:s.strictest_split.isin(['grouped','external'])),
 ('Metal site\nnamed','c',lambda s:s['site_named (derived)']=='yes'),('Coord.\ndescriptor','c',lambda s:s.feature_type=='coord'),('New material\nmade','p',lambda s:s.prospective_test=='material'),('Code or data\nlinked','p',lambda s:s.code_or_data_link=='yes')]
cw,ch,rh=41,14.2,15.6;cx=[];x=144
for j,(_,g_,_f) in enumerate(C):
    if j in(4,6): x+=5
    cx.append(x);x+=cw+3.2
for g_,l,colr,i,j in(('t','How models were tested','#2F6FA8',0,3),('c','Chemistry reported',G,4,5),('p','Practice',Y,6,7)):
    xa,xb_=cx[i],cx[j]+cw;c.add_patch(Rectangle((xa,23),xb_-xa,2.6,fc=colr));tx((xa+xb_)/2,18,l,ha='center',fontweight='bold')
for x,(l,_,_f) in zip(cx,C): c.text(x+cw/2,35,l,ha='center',va='center',fontsize=6,linespacing=1.05)
tx(137,40,'studies',ha='right',fontsize=5.5)
R=[];y=47
for a in order+['All predictive']:
    al=a=='All predictive';s=P if al else P[P.area==a];n_=len(s)
    if al: y+=3;c.plot([0,cx[-1]+cw],[y-1.6]*2,color=NV,lw=.6);y+=1.6
    ym=y+ch/2;tx(0,ym,a,fontweight='bold' if al else 'normal');bw=38*n_/502
    c.add_patch(Rectangle((137-bw,ym-3),bw,6,fc=NV if al else '#C9D0D8'));tx(137-bw-3,ym,str(n_),ha='right',fontweight='bold' if al else 'normal')
    for x,(l,g_,f_) in zip(cx,C):
        k_=int(f_(s).sum());v=100*k_/n_;c.add_patch(Rectangle((x,y),cw,ch,fc=CM[g_](v/100),ec='#E3E7EC' if v<3 else 'none',lw=.4))
        dk=v>=55;tx(x+cw/2,ym,f'{v:.0f}',ha='center',color='white' if dk else INK,fontweight='bold' if dk else 'normal');R.append((a,n_,l.replace('\n',' '),k_,round(v,1)))
    y+=rh
y+=8;tx(0,y,'Share of studies in the area (%)');x=100
for g_ in'tcp':
    for q in(0.,.25,.5,.75,1.): c.add_patch(Rectangle((x,y-3.4),8.6,6.8,fc=CM[g_](q),ec='#E3E7EC' if q==0 else 'none',lw=.4));x+=9
    x+=6
tx(x,y,'0 to 100')
SRC={'a practices by area':pd.DataFrame(R,columns=['application area','predictive studies','practice','studies','% of area']),**SRC}
fa.savefig('top.pdf',transparent=True);plt.close(fa)
o=pymupdf.open();pg=o.new_page(width=W,height=HT)
pg.show_pdf_page(pymupdf.Rect(0,0,W,TOP+H0),pymupdf.open('top.pdf'),0)
pg.show_pdf_page(pymupdf.Rect(0,Y2,W,HT),pymupdf.open('low.pdf'),0)
o.save('Figure 5.pdf',garbage=3,deflate=True)
pg.get_pixmap(dpi=600).save('Figure 5.png')
with pd.ExcelWriter('Figure 5.xlsx') as xw:
    pd.DataFrame([('Source data for Figure 5',),('Each sheet holds the values drawn in one panel; sheet names start with the panel letter.',),('All panels are computed from Data file 1 (502 predictive studies). Panel d: metals are read from the coded coordination site by element symbol or name, mineral name, or framework name (patterns EL and NAME in fig5.py).',)]).to_excel(xw,sheet_name='README',index=False,header=False)
    for k_,v_ in SRC.items(): v_.to_excel(xw,sheet_name=k_[:31],index=False)
