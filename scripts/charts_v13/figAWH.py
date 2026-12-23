"""New figure: climate-to-sorbent design charts for atmospheric water harvesting (Section 8.4).
Characteristic-curve (Polanyi-Dubinin) model:
  A = R T ln(p0(T)/p)            adsorption potential
  A* = -R T_ref ln(alpha)          step potential, T_ref = 298.15 K (database isotherms near 25 C)
  night loading  : -R T_n ln(RH_n) <= A*(alpha + d)
  day unloading  : R T_d ln(p0(T_d)/p0(T_c)) >= A*(alpha_lo),  alpha_lo = max(alpha - d, alpha/2)
  (vapour over the bed is held at p0(T_c) by the condenser; Kim et al., Nat. Commun. 2018)
  Qst at the step ~ dHvap + A*  (Dubinin; thermal expansion of the adsorbate neglected)
p0(T): Wagner & Pruss, J. Phys. Chem. Ref. Data 31 (2002) 387.
Sorbents: Table S7 (301 measured, Oppenheim & Dinca database)."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0,HERE)
from nf import *
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.patches import Wedge
OUT='out/'; os.makedirs(OUT,exist_ok=True)
NAME='Figure 9'
R=8.314462618e-3; TREF=298.15; DELTA=0.05; HVAP=43.99  # kJ/mol, 25 C
def p0(T):
    Tc,pc=647.096,22.064e3; t=1-T/Tc
    a=(-7.85951783,1.84408259,-11.7866497,22.6807411,-15.9618719,1.80122502)
    return pc*np.exp(Tc/T*(a[0]*t+a[1]*t**1.5+a[2]*t**3+a[3]*t**3.5+a[4]*t**4+a[5]*t**7.5))  # kPa
assert abs(p0(298.15)-3.1699)<0.002
def Astar(al): return -R*TREF*np.log(al)
TG=np.linspace(273.15,473.15,40001)
def Td_min(al,Tc):
    """lowest T_d (K) with R T ln(p0(T)/p0(Tc)) >= A*(al)"""
    need=Astar(al); g=R*TG*np.log(p0(TG)/p0(Tc))
    ok=np.where((g>=need)&(TG>Tc))[0]
    return TG[ok[0]] if len(ok) else np.nan
def lo(al): return np.maximum(al-DELTA,al/2)
def loads(al,RHn,Tn): return -R*Tn*np.log(RHn) <= Astar(np.minimum(al+DELTA,0.999))
def unloads(al,Td,Tc): return R*Td*np.log(p0(Td)/p0(Tc)) >= Astar(lo(al))

S=pd.read_excel('../data/Data_file_2_descriptors_sorbents_credit.xlsx','S7_sorbents')
S['stab']=S.water_stability_score_source
SUB={'Co2Cl2BTDD':'Co_{2}Cl_{2}(BTDD)','Ni2Cl2BTDD':'Ni_{2}Cl_{2}(BTDD)','MIL-101(Cr)-SO3H':'MIL-101(Cr)-SO_{3}H','MIL-125(Ti)-NH2':'MIL-125(Ti)-NH_{2}',
     'Zn2Co3(MFU-4l)':'Zn_{2}Co_{3}(MFU-4l)','Ni8(L3)6':'Ni_{8}(L3)_{6}','UiO-66(Zr)-NH3Cl':'UiO-66(Zr)-NH_{3}Cl','ZnCo4(MFU-4l)':'ZnCo_{4}(MFU-4l)','MIL-101(Cr)-NH2':'MIL-101(Cr)-NH_{2}','MIL-101(Cr)-pNH2':'MIL-101(Cr)-pNH_{2}'}
def nm(m): return M(SUB.get(m,m))
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
W,H=183,112
f=fig(W,H); c=canvas(f)
BL='#0072B2'; OR='#E69F00'; GR='#009E73'; VE='#D55E00'; SKY='#56B4E9'; GY='#999999'
LEG=dict(frameon=False,fontsize=6.5,handlelength=1.6,handletextpad=0.5,borderaxespad=0.3,labelspacing=0.3,borderpad=0.2)
R1,R2=0,58          # row title positions (mm)
AB1,AB2=45,102      # common axes bottoms of rows 1 and 2

# ================= a: schematic =================
title2(c,0,R1,'a','One curve sets both halves of the cycle')
box(c,0,6.5,88,47)
imgA(c,'renders/mof801_dry_tr.png',2,9,21,15)
imgA(c,'renders/mof801_wet_tr.png',2,32,21,15)
c.text(12.5,25.2,'dry',fontsize=6.5,ha='center',va='top'); c.text(12.5,48.2,'loaded',fontsize=6.5,ha='center',va='top')
arrow(c,12.5,28.3,12.5,31.6,lw=0.6,ms=5); c.text(14,29.9,M('H_{2}O'),fontsize=6.5,va='center')
ca=ax(f,35,11,48,AB1-11)
Ag=np.linspace(0,14,400); As=Astar(0.14); q=0.39/(1+np.exp((Ag-As)/0.35))+0.02*np.exp(-Ag/2)
ca.plot(Ag,q,color=BL,lw=1.2)
ca.axvline(As,color=DK,lw=0.5,ls=(0,(2,2)))
An=-R*293.15*np.log(0.30); Ad=R*343.15*np.log(p0(343.15)/p0(303.15))
ca.scatter([An],[0.39],s=16,color=SKY,zorder=4,edgecolor=DK,lw=0.4); ca.scatter([Ad],[0.02*np.exp(-Ad/2)],s=16,color=VE,zorder=4,edgecolor=DK,lw=0.4)
ca.annotate('',xy=(Ad+0.1,0.06),xytext=(An+0.5,0.40),arrowprops=dict(arrowstyle='-|>',color=DK,lw=0.6,connectionstyle='arc3,rad=-0.35',mutation_scale=6))
ca.text(An,0.43,'night',fontsize=6.5,ha='center'); ca.text(Ad+0.6,0.035,'day',fontsize=6.5,ha='left',va='center')
ca.text(As+0.3,0.46,'A*',fontsize=6.5,ha='left',va='top')
ca.set_xlim(0,14); ca.set_ylim(0,0.48); ca.set_xticks([0,5,10]); ca.set_yticks([0,0.2,0.4])
ca.set_xlabel(M('A (kJ mol^{−1})'),labelpad=1); ca.set_ylabel(M('q (g g^{−1})'),labelpad=1)
sd(NAME,'a characteristic curve',pd.DataFrame(dict(A_kJmol=Ag,q_schematic_gg=q)).iloc[::8].assign(note='schematic MOF-801-like step at alpha = 0.14'))

# ================= b: minimum regeneration temperature =================
title2(c,95,R1,'b','Step position fixes the regeneration heat')
BT=13; b=ax(f,106,BT,74,AB1-8.5-BT)
al=np.linspace(0.02,0.9,300); rows=[]
cols={20:'#56B4E9',30:'#0072B2',40:'#003F6B'}
for tc in (20,30,40):
    td=np.array([Td_min(x,tc+273.15) for x in al])-273.15
    b.plot(al,td,color=cols[tc],lw=1.1,label=M('T_{c} = %d °C'%tc))
    for x,y in zip(al,td): rows.append(dict(alpha=x,Tc_C=tc,Td_min_midstep_C=y))
tdc=np.array([Td_min(lo(x),303.15) for x in al])-273.15
b.plot(al,tdc,color='#0072B2',lw=0.8,ls=(0,(3,1.5)),label='whole step, 30 °C')
for x,y in zip(al,tdc): rows.append(dict(alpha=x,Tc_C=30,Td_min_fullstep_C=y))
b.axhspan(100,160,color='#EEEEEE',lw=0,zorder=0)
b.scatter([0.14],[77],marker='*',s=36,color=OR,edgecolor=DK,lw=0.4,zorder=5)
for m,tx,ty in [('MOF-303(Al)',0.03,30),('Co2Cl2BTDD',0.21,93),('MIL-101(Cr)',0.33,80)]:
    r=S[S.material==m].iloc[0]; y=Td_min(r.alpha,303.15)-273.15
    b.scatter([r.alpha],[y],s=10,color='white',edgecolor=DK,lw=0.6,zorder=5)
    b.annotate(nm(m),xy=(r.alpha,y),xytext=(tx,ty),fontsize=6.5,va='center',ha='left',arrowprops=dict(arrowstyle='-',lw=0.4,color=DK,shrinkA=0,shrinkB=2))
b.set_xlim(0,0.9); b.set_ylim(20,160); b.set_xticks([0,0.2,0.4,0.6,0.8]); b.set_yticks([25,50,75,100,125,150])
b.set_ylabel(M('Minimum T_{d} (°C)'),labelpad=1); b.tick_params(labelbottom=False)
hh,ll=b.get_legend_handles_labels()
hh+= [Line2D([],[],marker='*',ls='none',ms=6,mfc=OR,mec=DK,mew=0.4), Patch(fc='#EEEEEE',ec='none')]
ll+= ['MOF-801 device','beyond flat-plate collectors']
b.legend(hh,ll,loc='upper right',**LEG)
bt=b.twiny(); bt.set_xlim(0,0.9); ticks=[1,2,4,6]
bt.set_xticks([np.exp(-k/(R*TREF)) for k in ticks]); bt.set_xticklabels([str(k) for k in ticks])
bt.spines['top'].set_visible(True); bt.tick_params(axis='x',labelsize=6.5,pad=0.5,length=2)
bt.set_xlabel(M('A* (kJ mol^{−1})'),labelpad=1.5)
h=ax(f,106,AB1-7,74,7)
h.hist(S.alpha,bins=np.arange(0,0.95,0.025),color=GY,lw=0)
h.set_xlim(0,0.9); h.set_xticks([0,0.2,0.4,0.6,0.8]); h.set_yticks([0,20]); h.set_ylabel('n',labelpad=1)
h.set_xlabel(M('Step position, α (P/P_{0})'),labelpad=1)
sd(NAME,'b Td_min vs alpha',pd.DataFrame(rows))
sd(NAME,'b alpha of 301 sorbents',S[['material','alpha','qmax','metal','ref']])

# ================= c: viable-sorbent map =================
title2(c,0,R2,'c','What a site and a heat source can deliver')
Tn,Tc=293.15,303.15
rh=np.arange(0.10,0.801,0.01); tds=np.arange(40,120.1,1.0)
A=S.alpha.values; Q=S.qmax.values
best=np.full((len(tds),len(rh)),np.nan); cnt=np.zeros_like(best); mrows=[]
for i,t in enumerate(tds):
    un=unloads(A,t+273.15,Tc)
    for j,x in enumerate(rh):
        ok=un & loads(A,x,Tn)
        cnt[i,j]=ok.sum(); best[i,j]=Q[ok].max() if ok.any() else np.nan
        if (i%5==0) and (j%5==0): mrows.append(dict(RH_night=round(x,2),Td_C=t,n_viable=int(ok.sum()),best_qmax=(Q[ok].max() if ok.any() else np.nan),best_material=(S.material.values[ok][np.argmax(Q[ok])] if ok.any() else '')))
cm=ax(f,11,66,54,AB2-66)
cmap=LinearSegmentedColormap.from_list('q',['#F7FBFF','#9ECAE1','#2171B5','#08306B'])
lev=[0,0.2,0.4,0.6,0.8,1.0,1.2,1.4,3.0]
pc=cm.contourf(rh*100,tds,np.nan_to_num(best,nan=-1),levels=[-1.5,0]+lev[1:],colors=['#FFFFFF']+[cmap(k/7) for k in range(8)])
cs=cm.contour(rh*100,tds,cnt,levels=[10,50,100,200],colors=DK,linewidths=0.5)
cm.clabel(cs,fmt='%d',fontsize=6.5,inline=True,inline_spacing=1)
cm.set_xlabel(M('Night relative humidity, RH_{n} (%)'),labelpad=1); cm.set_ylabel(M('Bed temperature, T_{d} (°C)'),labelpad=1)
cm.set_xlim(10,80); cm.set_ylim(40,120)
for x,y,lab in [(30,70,'1'),(45,70,'2'),(70,70,'3')]:
    cm.scatter([x],[y],s=26,marker='o',color='white',edgecolor=DK,lw=0.6,zorder=5); cm.text(x,y,lab,fontsize=6.5,ha='center',va='center',zorder=6)
cm.legend([Line2D([],[],color=DK,lw=0.5)],['sorbents that cycle'],loc='lower left',**LEG)
cb=ax(f,68,70,2.2,AB2-70)
import matplotlib as mpl
cbar=mpl.colorbar.ColorbarBase(cb,cmap=mpl.colors.ListedColormap([cmap(k/7) for k in range(8)]),norm=BoundaryNorm(lev,8),ticks=[0.2,0.6,1.0,1.4],orientation='vertical')
cbar.outline.set_linewidth(0.4); cb.tick_params(labelsize=6.5,length=1.5,width=0.4)
c.text(67.5,67.6,M('q_{max} (g g^{−1})'),fontsize=6.5,va='center',ha='left')
sd(NAME,'c viable map (every 5th node)',pd.DataFrame(mrows))

# ================= d: three climates =================
title2(c,95,R2,'d','The sorbents that pass, by climate')
sc=[('1  Arid, RH_{n} 30%',0.30,293.15,303.15),('2  Semi-arid, RH_{n} 45%',0.45,293.15,303.15),('3  Humid, RH_{n} 70%',0.70,298.15,305.15)]
NROW=3*5+0.8; d=ax(f,127,66,53,AB2-66); d.patch.set_visible(False)
yl=[]; ylab=[]; y=0; drows=[]; heads=[]
SCOL={1.0:(BL,BL),0.5:('#9ECAE1',BL),0.0:('white',BL)}
for k,(lab,rhn,tn,tc) in enumerate(sc):
    ok=loads(A,rhn,tn)&unloads(A,343.15,tc); ok100=loads(A,rhn,tn)&unloads(A,373.15,tc)
    tp=S[ok].sort_values('qmax',ascending=False).head(4)
    heads.append((y,lab)); y+=1
    for _,r in tp.iterrows():
        fc,ec=SCOL.get(r.stab,('#DDDDDD',GY))
        d.plot([0,r.qmax],[y,y],color='#BBBBBB',lw=0.8,zorder=1)
        d.scatter([r.qmax],[y],s=18,color=fc,edgecolor=ec,lw=0.7,zorder=3)
        yl.append(y); ylab.append(nm(r.material)); drows.append(dict(scenario=lab.replace('_{n}','_n'),Td_C=70,material=r.material,alpha=r.alpha,qmax=r.qmax,stability_score_source=r.stab,n_viable_70C=int(ok.sum()),n_viable_100C=int(ok100.sum())))
        y+=1
    y+=0.4
d.set_ylim(NROW-0.6,-0.6); d.set_xlim(0,1.75)
d.set_yticks(yl); d.set_yticklabels(ylab)
d.spines['left'].set_visible(False); d.tick_params(axis='y',length=0)
d.set_xticks([0,0.5,1.0,1.5]); d.set_xlabel(M('q_{max} (g g^{−1})'),labelpad=1)
tr=mpl.transforms.blended_transform_factory(c.transData,d.transData)
for yy,lab in heads: c.text(95,yy,M(lab),transform=tr,fontsize=6.5,fontweight='bold',va='center',ha='left')
mk=lambda fc,ec: Line2D([],[],marker='o',ls='none',ms=4.2,mfc=fc,mec=ec,mew=0.7)
d.legend([mk(BL,BL),mk('#9ECAE1',BL),mk('white',BL),mk('#DDDDDD',GY)],['stable','partly stable','unstable','no score'],loc='upper right',**dict(LEG,handletextpad=0.2))
sd(NAME,'d top sorbents by climate',pd.DataFrame(drows))
f.savefig(OUT+'F_AWH.pdf',dpi=600); f.savefig(OUT+'F_AWH.png',dpi=300)
write_sd(NAME,OUT+'Figure 9.xlsx'); write_ss(OUT+'F_AWH_ss.json',f)
for x in (0.1,0.2,0.3,0.4): print(x,'Tdmin Tc20/30/40',[round(Td_min(x,t+273.15)-273.15,1) for t in (20,30,40)],'full30',round(Td_min(lo(x),303.15)-273.15,1))
for lab,rhn,tn,tc in sc: print(lab,(loads(A,rhn,tn)&unloads(A,343.15,tc)).sum(),(loads(A,rhn,tn)&unloads(A,373.15,tc)).sum())
