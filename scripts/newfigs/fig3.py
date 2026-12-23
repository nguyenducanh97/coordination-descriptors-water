from nf import *
from chem2d import *
import pandas as pd
W,H=183,111
f=fig(W,H); c=canvas(f); NAME='Figure 3'
HAL='#56B4E9'
# ======== row 1 ========
title(c,0,0,'a','First water binds at μ-OH groups and ring heteroatoms')
box(c,0,6,120,46)
img(c,FR+'s_al_cau10_c.png',3,8.5,w=33,card=True)
c.text(2.5,34.5,'Al–OH–Al chain of CAU-10 (crystal\nstructure); μ-OH points into the\nchannel and binds the first water',fontsize=6.5,va='top')
c.text(2.5,44.5,'Stage I sets the step position α;\nstages II–IV fill the pore volume',fontsize=6.5,va='top')
c.text(41,8,'Linkers of the isostructural Al-rod family',fontsize=7,fontweight='bold',va='top')
for cx,kind,lab in [(52,'b','CAU-10\nisophthalate'),(79,'f','MIL-160\nfuran-2,5-dicarboxylate'),(106,'p','MOF-303\npyrazole-3,5-dicarboxylate')]:
    cy=18.5
    if kind=='b':
        P=ring(c,cx,cy,6,3.8); inner(c,P,0,1,cx,cy); inner(c,P,2,3,cx,cy); inner(c,P,4,5,cx,cy); sub(c,P,1,cx,cy,1.9,'CO$_2^-$'); sub(c,P,5,cx,cy,1.9,'CO$_2^-$')
    if kind=='f':
        P=ring(c,cx,cy,5,3.6); inner(c,P,1,2,cx,cy); inner(c,P,3,4,cx,cy); atom(c,P[0],'O',halo=HAL); sub(c,P,1,cx,cy,1.9,'CO$_2^-$'); sub(c,P,4,cx,cy,1.9,'CO$_2^-$')
    if kind=='p':
        P=ring(c,cx,cy,5,3.6,rot=36); inner(c,P,1,2,cx,cy); inner(c,P,3,4,cx,cy); atom(c,P[0],'N',halo=HAL); atom(c,P[4],'NH',halo=HAL); sub(c,P,1,cx,cy,1.9,'CO$_2^-$'); sub(c,P,3,cx,cy,1.9,'CO$_2^-$')
    c.text(cx,25.8,lab,fontsize=6.5,ha='center',va='top')
c.scatter([42.2],[34.6],s=55,color=HAL,alpha=0.35,linewidths=0); c.text(44.2,34.6,'ring heteroatom: a second binding site next to μ-OH (MIL-160, MOF-303)',fontsize=6.5,va='center')
stages=[('I','μ-OH and\nN sites'),('II','isolated\nclusters'),('III','chains'),('IV','H-bonded\nnetwork')]
for k,(rn,lab) in enumerate(stages):
    xx=41+k*19.4; box(c,xx,37.5,17.8,13,fc='white',ec='#D5DAE1',r=1.0,lw=0.4,z=-3)
    c.plot([xx+1.4,xx+16.4],[48.6,48.6],color='#F2B134',lw=2.0,solid_capstyle='butt',zorder=2)
    if k==0: pts=[(xx+5,47.0),(xx+12,47.0)]
    if k==1: pts=[(xx+4,46.9),(xx+5.3,45.7),(xx+5.6,47.1),(xx+12,46.9),(xx+13.2,45.8)]
    if k==2: pts=[(xx+2.6+1.38*i,46.3+0.7*np.sin(i)) for i in range(10)]
    if k==3: pts=[(xx+2.4+1.45*i,44.2+1.1*j+0.25*np.sin(i+j)) for i in range(10) for j in range(3)]
    c.scatter([p[0] for p in pts],[p[1] for p in pts],s=4.5,color=HAL,edgecolor='#2C5F9E',linewidths=0.3,zorder=4)
    c.text(xx+1.1,38.6,rn,fontsize=6.5,fontweight='bold',va='top'); c.text(xx+5.4,38.6,lab,fontsize=6.5,va='top',linespacing=0.95)
    if k<3: arrow(c,xx+17.9,44,xx+19.3,44,ms=4.5)
title(c,124,0,'b','One ring atom moves the step')
d=pd.DataFrame(dict(framework=['CAU-10','MIL-160'],linker=['isophthalate','furan-2,5-dicarboxylate'],uptake_onset_p_p0=[0.18,0.08],capacity_g_g=[0.32,0.37]))
sd(NAME,'b CAU-10 vs MIL-160',d)
CB,CM='#7F7F7F','#D55E00'
for x0,col,yl,lim,tk in [(133.5,'uptake_onset_p_p0','Uptake onset (p/p$_0$)',(0,0.22),[0,0.1,0.2]),(165,'capacity_g_g','Capacity (g g$^{-1}$)',(0.28,0.40),[0.30,0.35,0.40])]:
    a_=ax(f,x0,9,17.5,37); v=d[col].values; a_.plot([0,1],v,color='#BBBBBB',lw=0.8,zorder=1)
    a_.scatter([0],[v[0]],s=22,color=CB,zorder=3); a_.scatter([1],[v[1]],s=22,color=CM,zorder=3)
    for x,y in zip([0,1],v): a_.text(x+0.12,y+(lim[1]-lim[0])*0.045,'%.2f'%y,ha='center',fontsize=6.5)
    a_.set_xlim(-0.45,1.45); a_.set_ylim(*lim); a_.set_yticks(tk); a_.set_xticks([0,1]); a_.set_xticklabels(['CAU-10','MIL-160']); a_.set_ylabel(yl)
# ======== row 2 ========
title(c,0,56,'c','Pore size decides reversibility')
box(c,0,62,62,49)
xs=np.linspace(0,1,200)
def iso(a_,step,hyst,tit):
    ads=1/(1+np.exp(-(xs-step)/0.025)); a_.plot(xs,ads,color='#2C5F9E',lw=1.0)
    if hyst: des=1/(1+np.exp(-(xs-(step-hyst))/0.025)); a_.plot(xs,des,color='#2C5F9E',lw=1.0,ls=(0,(2.5,1.5)))
    a_.set_xticks([]); a_.set_yticks([]); a_.set_xlabel('p/p$_0$',labelpad=1); a_.set_ylabel('uptake',labelpad=1); a_.set_title(tit,fontsize=6.5,loc='left',pad=1.5); a_.set_facecolor('none')
iso(ax(f,5,68,24,16),0.3,0,'d < 20.76 Å: reversible')
iso(ax(f,35.5,68,24,16),0.6,0.12,'d > 20.76 Å: hysteresis')
c.text(2.5,90,'Co$_2$Cl$_2$(BTDD): water bound first at the open Co$^{2+}$\nsites narrows the 22 Å channels below the critical\ndiameter, so the step near p/p$_0$ = 0.28 stays reversible',fontsize=6.5,va='top')
for k,(v,lab) in enumerate([('0.97 g g$^{-1}$','uptake at\n94% RH'),('−5.1 wt%','capacity over\nsix cycles'),('≈ 0.28','step for M =\nMn, Co, Ni')]):
    xx=2.5+k*20; c.text(xx,100.2,v,fontsize=8,fontweight='bold',va='top'); c.text(xx,104,lab,fontsize=6.5,va='top')
sd(NAME,'c Co2Cl2(BTDD)',pd.DataFrame([dict(quantity='critical pore diameter at 25 C (A)',value=20.76),dict(quantity='Co2Cl2(BTDD) channel diameter (A)',value=22),dict(quantity='Co2Cl2(BTDD) uptake at 94% RH (g/g)',value=0.97),dict(quantity='loss of deliverable capacity over 6 cycles (wt%)',value=5.1),dict(quantity='step position, M = Mn, Co, Ni (p/p0, approx.)',value=0.28)]))
title(c,66,56,'d','Water cycling separates frameworks that share the Zr$_6$ node')
box(c,66,62,117,49)
nodes=[('s_zr6_mof801_c.png','MOF-801','12-c','#009E73'),('s_zr6_mof802_b.png','MOF-802','10-c','#009E73'),('s_zr6_mof841_c.png','MOF-841','8-c','#009E73'),('s_zr6_dut67_c.png','DUT-67','8-c','#E69F00')]
for k,(fn,nm,cn,col) in enumerate(nodes):
    xx=68.5+k*28.6
    img(c,FR+fn,xx+0.8,64.5,w=24.8,h=19.5,card=True)
    c.text(xx+13.2,85.3,'%s, Zr$_6$ %s'%(nm,cn),fontsize=6.5,fontweight='bold',ha='center',va='top')
    c.add_patch(Rectangle((xx+1,89.1),24.6,1.0,fc=col,ec='none'))
cats=[('kept uptake over five cycles:','#009E73','MOF-801, MOF-802, MOF-841, UiO-66, CAU-10',[1,1,1,1,1]),
      ('lost uptake after cycle 1:','#E69F00','MOF-74 analogues, DUT-67',[1,.78,.78,.78,.78]),
      ('lost uptake in every cycle:','#D55E00','MOF-808, MOF-805, MOF-806, three commercial MOFs',[1,.85,.72,.6,.5])]
for k,(lab,col,lst,pat) in enumerate(cats):
    yy=92.3+k*6.0
    for i,v in enumerate(pat): c.add_patch(Rectangle((69+i*1.3,yy+4.4-4.4*v),0.95,4.4*v,fc=col,ec='none'))
    c.text(76.5,yy+2.2,lab,fontsize=6.5,fontweight='bold',va='center')
    c.text(111,yy+2.2,lst,fontsize=6.5,va='center')
sd(NAME,'d cycling (23 solids)',pd.DataFrame([dict(outcome=l.rstrip(':'),frameworks=x) for l,_,x,_ in cats]+[dict(outcome='node connectivity',frameworks='MOF-801 12-c; MOF-802 10-c; MOF-841 8-c; DUT-67 8-c; MOF-808 6-c')]))
f.savefig('Figure3_draft.pdf',dpi=600); f.savefig('Figure3_draft.png',dpi=300)
write_sd(NAME,'Figure 3.xlsx'); print('ok')
