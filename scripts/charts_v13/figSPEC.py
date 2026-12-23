"""New figure: speciation features that coagulation and capture models can compute from pH and dose (Section 9.3/9.4).
Hydrolysis constants: Brown & Ekberg, Hydrolysis of Metal Ions (Wiley, 2016), I = 0, 25 C
  (tabulated with uncertainties by COST Action NECTAR WG1, cost-nectar.eu/docs/wg1_pt/Al.pdf and FeIII.pdf, read 12 Dec 2026).
  Al: (1,1) -4.98, (1,2) -10.63, (1,3) -15.66, (1,4) -22.91, (2,2) -7.62, (3,4) -14.06, (13,32) -100.03; gibbsite log*Ks 7.75
  Fe: (1,1) -2.20, (1,2) -5.71, (1,3) -12.26, (1,4) -21.60, (2,2) -2.91; Fe(OH)3(s) (ferrihydrite) log*Ks 3.50
  log*beta_pq for p M3+ + q H2O = Mp(OH)q(3p-q)+ + q H+.  pH fixed (set by alkalinity), no sulfate/chloride/NOM complexation, I = 0.
Amorphous Al(OH)3, log*Ks 10.8: Stumm & Morgan, Aquatic Chemistry, 3rd ed. (Wiley, 1996). Al13 is left out of the coagulation
  equilibrium (b-d) because it forms under kinetic control during partial neutralisation; panel e treats it at fixed basicity without a solid.
Acid pKa (NIST SRD 46, I = 0, 25 C): H3PO4 2.15, 7.20, 12.35; H3AsO4 2.24, 6.96, 11.50; H3AsO3 9.23; HF 3.17."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0,HERE)
from nf import *
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
OUT='out/'; os.makedirs(OUT,exist_ok=True)
NAME='Figure 12'
AL=dict(sp=[(1,0,M('Al^{3+}'),0.0),(1,1,M('AlOH^{2+}'),-4.98),(1,2,M('Al(OH)_{2}^{+}'),-10.63),(1,3,M('Al(OH)_{3}(aq)'),-15.66),(1,4,M('Al(OH)_{4}^{−}'),-22.91),
             (2,2,M('Al_{2}(OH)_{2}^{4+}'),-7.62),(3,4,M('Al_{3}(OH)_{4}^{5+}'),-14.06)],Ks=10.8,solid='amorphous Al(OH)3',M=26.98)
ALG=dict(AL,Ks=7.75,solid='gibbsite')
AL13=dict(sp=AL['sp']+[(13,32,M('Al_{13}^{7+}'),-100.03)],Ks=None,solid='none',M=26.98)
FE=dict(sp=[(1,0,M('Fe^{3+}'),0.0),(1,1,M('FeOH^{2+}'),-2.20),(1,2,M('Fe(OH)_{2}^{+}'),-5.71),(1,3,M('Fe(OH)_{3}(aq)'),-12.26),(1,4,M('Fe(OH)_{4}^{−}'),-21.60),
             (2,2,M('Fe_{2}(OH)_{2}^{4+}'),-2.91)],Ks=3.50,solid='ferrihydrite',M=55.845)
def dis(sys_,logm,pH):
    """concentrations (mol/L of species) for free log[M3+]=logm"""
    return np.array([10**(lb+p*logm+q*pH) for p,q,_,lb in sys_['sp']])
def tot(sys_,logm,pH): return sum(p*c for (p,q,_,_),c in zip(sys_['sp'],dis(sys_,logm,pH)))
def solve(sys_,MT,pH,solid=True):
    lo,hi=-40.0,np.log10(MT)
    if solid:
        lsat=sys_['Ks']-3*pH
        if lsat<hi and tot(sys_,lsat,pH)<MT:
            c=dis(sys_,lsat,pH); return c,MT-tot(sys_,lsat,pH)
    for _ in range(200):
        mid=(lo+hi)/2
        if tot(sys_,mid,pH)>MT: hi=mid
        else: lo=mid
    c=dis(sys_,(lo+hi)/2,pH); return c,0.0
def features(sys_,MT,pH,solid=True):
    c,ppt=solve(sys_,MT,pH,solid); P=np.array([s[0] for s in sys_['sp']]); Q=np.array([s[1] for s in sys_['sp']])
    md=(P*c).sum(); fr=P*c/MT
    nbar=((Q*c).sum()+3*ppt)/MT; zbar=((3*P-Q)*c).sum()/md if md>0 else np.nan
    return fr,ppt/MT,nbar,zbar,md
pHs=np.round(np.arange(3.0,10.001,0.02),3); MT=1e-4
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib as mpl
W,H=183,112
f=fig(W,H); c=canvas(f)
ALC='#E69F00'; FEC='#A65628'; BL='#0072B2'; DK2='#262626'
SPC_AL=['#FFF3D6','#FDE2A6','#F8C96B','#EDB24A','#D99A2B','#BFE1F5','#8CC3E8']
SPC_FE=['#F7E3D7','#EBC2A8','#DB9C78','#C77D55','#B0653E','#BFE1F5']
LEG=dict(frameon=False,fontsize=6.5,handlelength=1.6,handletextpad=0.5,borderaxespad=0.3,labelspacing=0.3,borderpad=0.2)
R1,R2=0,58; AB1,AB2=40,102
def xl(s): return s.replace('−','-')

# ================ a: schematic ================
title2(c,0,R1,'a','Hydrolysis turns dose and pH into species')
box(c,0,6.5,88,47)
SP='structures_spec/'
SL=[(SP+'al_aqua_tr.png','[Al(H_{2}O)_{6}]^{3+}',0.0),(SP+'al_dimer_tr.png','Al_{2}(OH)_{2}^{4+}',1.0),
    ('renders/al13_tr.png','Al_{13}^{7+}',32/13),(SP+'al_sheet_tr.png','Al(OH)_{3} sheet',3.0),(SP+'al_oh4_tr.png','Al(OH)_{4}^{−}',4.0)]
SW=16.6; X0=2.0; YI=8.5; HI=21.0; XA0,XA1=8.0,80.0; YA=44.5
for k,(p,lab,n) in enumerate(SL):
    x=X0+k*SW; cx=x+SW/2-0.4
    imgA(c,p,x+0.6,YI,SW-2.0,HI,anchor='b')
    c.text(cx,YI+HI+1.4,M(lab),fontsize=6.5,ha='center',va='top')
    xn=XA0+(XA1-XA0)*n/4
    c.plot([cx,xn],[YI+HI+4.6,YA-0.9],color='#8C8C8C',lw=0.4,ls=(0,(1.2,1.2)),zorder=2)
    if k<4: arrow(c,x+SW-1.6,YI+HI*0.55,x+SW+0.8,YI+HI*0.55,lw=0.6,ms=5)
c.add_patch(FancyArrowPatch((XA0-1.5,YA),(XA1+3.5,YA),arrowstyle='-|>',mutation_scale=5,color=DK2,lw=0.6,zorder=3))
for n in range(5):
    xn=XA0+(XA1-XA0)*n/4; c.plot([xn,xn],[YA,YA+0.9],color=DK2,lw=0.6); c.text(xn,YA+1.3,str(n),fontsize=6.5,ha='center',va='top')
c.text((XA0+XA1)/2,YA+4.3,M('OH per Al, n_{OH}'),fontsize=7,ha='center',va='top')

# ================ b, c: speciation ================
def spec_panel(sys_,x,axl,letter,ttl,cols,lab_pos,ylab=True):
    title2(c,x,R1,letter,ttl)
    a=ax(f,axl,9,33,AB1-9)
    F=[]; PP=[]; rows=[]
    for pH in pHs:
        fr,pp,nb,zb,md=features(sys_,MT,pH); fd=fr/fr.sum(); F.append(fd); PP.append(pp)
        rows.append(dict(pH=pH,**{'share of dissolved, '+xl(s_[2]):v for s_,v in zip(sys_['sp'],fd)},fraction_precipitated=pp,dissolved_molL=md))
    F=np.array(F); PP=np.array(PP)
    a.stackplot(pHs,*[F[:,k] for k in range(F.shape[1])],colors=cols,lw=0)
    a.plot(pHs,PP,color='#000000',lw=1.0,ls=(0,(3,1.2)))
    if sys_ is AL:
        PG=np.array([features(ALG,MT,p)[1] for p in pHs]); a.plot(pHs,PG,color='#000000',lw=0.7,ls=(0,(1,1)))
        for r_,v in zip(rows,PG): r_['fraction_precipitated_gibbsite']=v
    a.set_xlim(3,10); a.set_ylim(0,1); a.set_xticks([3,4,5,6,7,8,9,10]); a.set_yticks([0,0.5,1])
    a.set_xlabel('pH',labelpad=1)
    if ylab: a.set_ylabel('Share of dissolved metal',labelpad=1)
    cum=np.cumsum(F,axis=1)
    for k,sp_ in enumerate(sys_['sp']):
        if sp_[2] in lab_pos:
            px,dy=lab_pos[sp_[2]]; jj=int(np.argmin(abs(pHs-px))); yc=cum[jj,k]-F[jj,k]/2+dy
            a.text(pHs[jj],yc,sp_[2],fontsize=6.5,ha='center',va='center')
    return pd.DataFrame(rows)
db=spec_panel(AL,95,103,'b','Al(III), 0.1 mM',SPC_AL,{M('Al^{3+}'):(3.55,0),M('AlOH^{2+}'):(4.75,0.06),M('Al(OH)_{3}(aq)'):(6.6,-0.3),M('Al(OH)_{4}^{−}'):(9.0,0)})
dc=spec_panel(FE,140,148,'c','Fe(III), 0.1 mM',SPC_FE,{M('FeOH^{2+}'):(3.5,0),M('Fe(OH)_{2}^{+}'):(4.9,0),M('Fe(OH)_{3}(aq)'):(7.3,0),M('Fe(OH)_{4}^{−}'):(9.35,0)},ylab=False)
sd(NAME,'b Al speciation 0.1 mM',db); sd(NAME,'c Fe speciation 0.1 mM',dc)
c.legend([Line2D([],[],color='k',lw=1.0,ls=(0,(3,1.2))),Line2D([],[],color='k',lw=0.7,ls=(0,(1,1)))],
         ['precipitated, amorphous solid','precipitated, gibbsite'],loc='center',bbox_to_anchor=(141.5,51.0),bbox_transform=c.transData,ncol=2,columnspacing=1.5,**dict(LEG,borderaxespad=0))

# ================ d: features vs pH ================
title2(c,0,R2,'d','Three features from one calculation')
hS=(AB2-66-3.6)/3; d1=ax(f,10,66,44,hS); d2=ax(f,10,66+hS+1.8,44,hS); d3=ax(f,10,66+2*hS+3.6,44,hS); rows=[]
SYS=[(AL,ALC,'-','Al, amorphous'),(ALG,ALC,(0,(2,1.2)),'Al, gibbsite'),(FE,FEC,'-',M('Fe(OH)_{3}(s)'))]
for sys_,col,ls,lab in SYS:
    out=[features(sys_,MT,p) for p in pHs]
    nb=np.array([o[2] for o in out]); zb=np.array([o[3] for o in out]); md=np.array([o[4] for o in out]); pp=np.array([o[1] for o in out])
    d1.plot(pHs,nb,color=col,lw=1.0,ls=ls,label=lab); d2.plot(pHs,zb,color=col,lw=1.0,ls=ls); d3.plot(pHs,np.log10(md*sys_['M']*1e3),color=col,lw=1.0,ls=ls)
    for p,a1,b1,c1,e1 in zip(pHs,nb,zb,md,pp): rows.append(dict(solid=sys_['solid'],pH=p,nbar_OH_per_M=a1,zbar_dissolved=b1,dissolved_M_molL=c1,dissolved_mgL=c1*sys_['M']*1e3,f_ppt=e1))
for a_ in (d1,d2,d3): a_.set_xlim(3,10); a_.set_xticks([3,4,5,6,7,8,9,10])
d1.set_ylim(0,4.3); d1.set_yticks([0,2,4]); d1.tick_params(labelbottom=False); d1.set_ylabel(M('n_{OH}'),labelpad=1)
d2.set_ylim(-1.1,3.2); d2.set_yticks([-1,0,1,2,3]); d2.tick_params(labelbottom=False); d2.set_ylabel(M('z_{diss}'),labelpad=1); d2.axhline(0,color='#BBBBBB',lw=0.4)
d3.set_ylim(-5,1); d3.set_yticks([-4,-2,0]); d3.set_xlabel('pH',labelpad=1); d3.set_ylabel(M('log M_{diss}'),labelpad=1)
d3.axhline(np.log10(0.2),color=DK2,lw=0.5,ls=(0,(1,1.5))); d3.text(7.3,np.log10(0.2)-0.35,M('0.2 mg L^{−1}'),fontsize=6.5,ha='center',va='top')
hh,ll=d1.get_legend_handles_labels(); c.legend(hh,ll,loc='center left',bbox_to_anchor=(8.5,63.6),bbox_transform=c.transData,ncol=3,**dict(LEG,handlelength=1.3,columnspacing=1.0,handletextpad=0.35,borderaxespad=0,borderpad=0))
for a_ in (d1,d2,d3): a_.yaxis.set_label_coords(-0.115,0.5)
sd(NAME,'d features vs pH 0.1 mM',pd.DataFrame(rows))

# ================ e: dose-pH map ================
title2(c,62,R2,'e','Dose and pH place a jar test')
e=ax(f,73,66,34,AB2-66)
pe=np.arange(4.0,9.001,0.05); ld=np.arange(-1.0,1.501,0.05)   # log10 dose, mg Al/L
FP=np.zeros((len(ld),len(pe))); ZB=np.zeros_like(FP); erows=[]
for i,l in enumerate(ld):
    MTd=10**l/26.98/1e3
    for j,p in enumerate(pe):
        fr,pp,nb,zb,md=features(AL,MTd,p); FP[i,j]=pp; ZB[i,j]=zb
        if i%2==0 and j%4==0: erows.append(dict(log10_dose_mgAl_L=round(l,2),dose_mgAl_L=10**l,pH=round(p,2),f_ppt=pp,zbar=zb,nbar=nb,dissolved_mgL=md*26.98e3))
cmap=LinearSegmentedColormap.from_list('pp',['#FFFFFF','#FBE3B0','#E69F00','#7A5300'])
e.pcolormesh(pe,ld,FP,cmap=cmap,vmin=0,vmax=1,shading='auto',rasterized=True)
cs=e.contour(pe,ld,ZB,levels=[0,1,2],colors=BL,linewidths=0.7)
zx={}
for lev_,seg in zip(cs.levels,cs.allsegs):
    pts=np.vstack(seg); k=np.argmin(abs(pts[:,1]+0.85)); zx[int(lev_)]=pts[k,0]
e.text(zx[2]-0.07,-0.85,'+2',fontsize=6.5,ha='right',va='center',color='k')
e.text(zx[1]+0.07,-0.85,'+1',fontsize=6.5,ha='left',va='center',color='k')
e.text(zx[0]+0.07,-0.85,'0',fontsize=6.5,ha='left',va='center',color='k')
e.axhline(np.log10(2.7),color='#000000',lw=0.5,ls=(0,(2,2)))
e.set_xlim(4,9); e.set_ylim(-1,1.5); e.set_xticks([4,5,6,7,8,9]); e.set_yticks([-1,0,1]); e.set_yticklabels(['0.1','1','10'])
e.set_xlabel('pH',labelpad=1); e.set_ylabel(M('Al dose (mg L^{−1})'),labelpad=1)
e.legend([Line2D([],[],color=BL,lw=0.7),Line2D([],[],color='k',lw=0.5,ls=(0,(2,2)))],[M('z_{diss}'),'0.1 mM'],loc='lower right',**LEG)
cb=ax(f,109,70,2,AB2-70)
cbar=mpl.colorbar.ColorbarBase(cb,cmap=cmap,norm=mpl.colors.Normalize(0,1),ticks=[0,0.5,1]); cbar.outline.set_linewidth(0.4); cb.tick_params(labelsize=6.5,length=1.5,width=0.4)
c.text(108.5,67.6,M('f_{ppt}'),fontsize=6.5,va='center',ha='left')
sd(NAME,'e dose-pH map (amorphous)',pd.DataFrame(erows))

# ================ f: target speciation ================
title2(c,124,R2,'f','Target charge sets the pairing')
g=ax(f,136,66,44,AB2-66); rows=[]
acids=[('phosphate',[2.15,7.20,12.35],'#009E73'),('arsenate',[2.24,6.96,11.50],'#CC79A7'),('arsenite',[9.23],'#56B4E9'),('fluoride',[3.17],'#7F7F7F')]
for nmx,pk,col in acids:
    pk=np.array(pk); n=len(pk); terms=[np.ones_like(pHs)]
    for k in range(1,n+1): terms.append(np.prod(10.0**(-pk[:k]))/10.0**(-pHs*k))
    T=np.array(terms); fr=T/T.sum(0); charge=-(np.arange(n+1)[:,None]*fr).sum(0)
    g.plot(pHs,charge,color=col,lw=1.1,label=nmx)
    for p_,q_ in zip(pHs,charge): rows.append(dict(target=nmx,pKa=';'.join(map(str,pk)),pH=p_,mean_charge=q_))
g.set_xlim(3,10); g.set_ylim(-2.2,0.1); g.set_xticks([3,4,5,6,7,8,9,10]); g.set_yticks([-2,-1,0])
g.set_xlabel('pH',labelpad=1); g.set_ylabel('Mean charge',labelpad=1)
pp_al=np.array([features(AL,MT,p)[1] for p in pHs]); win=pHs[pp_al>=0.8]
g.axvspan(win.min(),win.max(),color=ALC,alpha=0.15,lw=0)
hh,ll=g.get_legend_handles_labels(); hh.append(Patch(fc=ALC,alpha=0.15,ec='none')); ll.append(M('Al, f_{ppt} ≥ 0.8'))
g.legend(hh,ll,loc='lower left',**LEG)
sd(NAME,'f target mean charge',pd.DataFrame(rows))
f.savefig(OUT+'F_SPEC.pdf',dpi=600); f.savefig(OUT+'F_SPEC.png',dpi=300)
write_sd(NAME,OUT+'Figure 12.xlsx'); write_ss(OUT+'F_SPEC_ss.json',f)
for sys_ in (AL,ALG,FE):
    out=[(p,)+features(sys_,MT,p)[1:] for p in pHs]
    mn=min(out,key=lambda o:o[4]); print(sys_['solid'],'min dissolved %.2e M (%.3g mg/L) at pH %.2f'%(mn[4],mn[4]*sys_['M']*1e3,mn[0]))
    w=[o[0] for o in out if o[1]>=0.8] or [np.nan]; print('  >=80%% ppt pH %.2f-%.2f'%(min(w),max(w)), 'max fppt %.3f'%max(o[1] for o in out))
    print('  zbar at pH 5,6,6.5,7:',[round(features(sys_,MT,p)[3],2) for p in (5,6,6.5,7)], ' nbar',[round(features(sys_,MT,p)[2],2) for p in (5,6,7)])
