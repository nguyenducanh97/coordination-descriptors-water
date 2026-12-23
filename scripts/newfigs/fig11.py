from nf import *
import pandas as pd
W,H=183,113
f=fig(W,H); c=canvas(f); NAME='Figure 13'
# ======== row 1 ========
title(c,0,0,'a','A fair test holds out what a new material changes')
box(c,0,6,111,46)
cols=['#56B4E9','#E69F00','#009E73','#CC79A7','#0072B2']; rng=np.random.default_rng(3)
def grid(x0,y0,mode):
    for p in range(5):
        for r in range(6):
            test=(mode=='random' and rng.random()<0.22) or (mode=='grouped' and p==3)
            c.add_patch(Rectangle((x0+r*2.75,y0+p*2.9),2.2,2.2,fc=cols[p],ec=DK if test else 'none',lw=0.9 if test else 0,alpha=1 if test else 0.55,zorder=2))
c.text(2.5,8.5,'Random split',fontsize=7,fontweight='bold',va='top'); grid(2.5,12.5,'random')
c.text(27,8.5,'Grouped split',fontsize=7,fontweight='bold',va='top'); grid(27,12.5,'grouped')
c.text(2.5,28.5,'rows of one source in\nboth sets: interpolation',fontsize=6.5,va='top')
c.text(27,28.5,'a whole paper, metal or\ncluster held out: transfer',fontsize=6.5,va='top')
c.add_patch(Rectangle((2.5,37.8),2.2,2.2,fc='#BBBBBB',ec=DK,lw=0.9)); c.text(5.7,38.9,'test row',fontsize=6.5,va='center')
c.add_patch(Rectangle((19,37.8),2.2,2.2,fc='#BBBBBB',ec='none',alpha=0.55)); c.text(22.2,38.9,'training row (colour = source)',fontsize=6.5,va='center')
c.text(2.5,42.5,'Random splits put near-copies of test rows\nin training; only grouped or external tests\nmeasure transfer.',fontsize=6.5,va='top')
c.plot([52.5,52.5],[8,50],color='#C9CED8',lw=0.6)
c.text(55,8.5,'Per ion',fontsize=7,fontweight='bold',va='top'); c.text(80,8.5,'Per framework',fontsize=7,fontweight='bold',va='top')
img(c,os.path.join(ROOT,'fig9','structures_png','t_al_aqua.png'),55,12.5,w=21,h=17,card=True)
img(c,FR+'s_zn_zif8_c.png',80,12.5,w=14.2,h=17,card=True); img(c,FR+'s_zn4o_mof5_c.png',95.6,12.5,w=13.4,h=17,card=True)
c.text(55,31.3,'one value per metal:\nlog $^{*}$K$_{11}$, k$_{ex}$',fontsize=6.5,va='top')
c.text(80,31.3,'Zn–azolate   Zn–carboxylate',fontsize=6.5,va='top')
c.text(80,34.6,'same Zn$^{2+}$, other donor: donor\ntype and pK$_a$, node nuclearity',fontsize=6.5,va='top')
c.text(55,43,'Only per-framework quantities can separate the\nstable and unstable frameworks of one metal.',fontsize=6.5,va='top')
title(c,115,0,'b','Held-out sources expose interpolation')
pairs=[('Pesticide photocatalysis, MOF/COF (8 source studies)',0.94,-0.53,'study','pesticide photocatalysis'),
       ('Aromatic pollutants on MOFs',0.953,-0.221,'study','aromatic pollutants'),
       ('Heavy metals, 89 MOF composites',0.94,0.914,'material','heavy metals (Zn held out)'),
       ('Water isotherms, 64 MOFs',0.955,0.95,'material','water isotherms (new MOFs)')]
b=ax(f,126,7.5,24,37)
for lab,r0,r1,kind,sh in pairs:
    col='#D55E00' if kind=='study' else '#56B4E9'; b.plot([0,1],[r0,r1],color=col,lw=1.2,marker='o',ms=3.4,mec='white',mew=0.4)
b.set_xlim(-0.2,1.15); b.set_ylim(-0.65,1.08); b.set_yticks([-0.5,0,0.5,1.0]); b.set_xticks([0,1]); b.set_xticklabels(['random','held out'])
b.axhline(0,color='#999999',lw=0.5,ls=(0,(2,2))); b.set_ylabel('Reported test R$^2$',labelpad=1)
for (lab,r0,r1,kind,sh),yy in zip(pairs,[-0.53,-0.221,0.84,1.02]): b.text(1.1,yy,sh,fontsize=6.5,va='center',clip_on=False)
c.text(115,48.3,'Orange: whole source studies held out; blue: one material\nheld out within a dataset. Transfer to an external sorption\nset gave R$^2$ = −7.2 (off scale).',fontsize=6.5,va='top')
sd(NAME,'b paired R2',pd.DataFrame([dict(system=p[0],random_or_in_sample=p[1],held_out=p[2],held_out_unit=p[3]) for p in pairs]+[dict(system='Five sorption datasets (re-analysis), transfer to external dataset',random_or_in_sample=None,held_out=-7.2,held_out_unit='external dataset')]))
# ======== row 2 ========
title(c,0,59,'c','Descriptors pay off per framework, not per ion')
rows=[('random','trees',0.748,(-0.004,-0.009,0.002),(0.037,0.017,0.055)),
      ('random','linear',0.691,(-0.003,-0.008,0.003),(0.009,-0.009,0.027)),
      ('cluster held out','trees',0.600,(-0.007,-0.017,0.005),(0.041,0.016,0.064)),
      ('cluster held out','linear',0.673,(-0.011,-0.019,-0.003),(0.006,-0.014,0.025)),
      ('metal held out','trees',0.633,(-0.012,-0.026,0.003),(-0.019,-0.049,0.009)),
      ('metal held out','linear',0.680,(-0.008,-0.019,0.004),(-0.009,-0.028,0.007))]
fa=ax(f,30,70,46,35); CI,CF='#999999','#CC79A7'
for i,(sp,mo,base,b1,b2) in enumerate(rows):
    y=len(rows)-1-i
    fa.errorbar(b1[0],y+0.17,xerr=[[b1[0]-b1[1]],[b1[2]-b1[0]]],fmt='o',ms=3.0,color=CI,ecolor=CI,elinewidth=0.9,capsize=0)
    fa.errorbar(b2[0],y-0.17,xerr=[[b2[0]-b2[1]],[b2[2]-b2[0]]],fmt='D',ms=2.8,color=CF,ecolor=CF,elinewidth=0.9,capsize=0)
    fa.text(0.0715,y,'%.3f'%base,fontsize=6.5,va='center',ha='left',clip_on=False)
fa.axvline(0,color=DK,lw=0.5); fa.set_yticks(range(len(rows))); fa.set_yticklabels(['%s, %s'%(r[0],r[1]) for r in rows][::-1])
fa.set_xlim(-0.055,0.07); fa.set_xticks([-0.04,0,0.04]); fa.set_ylim(-0.6,len(rows)-0.4); fa.set_xlabel('Change in ROC-AUC (95% CI)',labelpad=1)
c.text(76.5,69.5,'base\nAUC',fontsize=6.5,va='bottom')
c.scatter([2],[66.5],s=9,color=CI,marker='o'); c.text(3.6,66.5,'+ per-ion log $^{*}$K$_{11}$, k$_{ex}$',fontsize=6.5,va='center')
c.scatter([36.5],[66.5],s=8,color=CF,marker='D'); c.text(38.1,66.5,'+ per-framework descriptors',fontsize=6.5,va='center')
sd(NAME,'c ablation',pd.DataFrame([dict(split=r[0],model=r[1],base_ROC_AUC=r[2],per_ion_delta=r[3][0],per_ion_lo=r[3][1],per_ion_hi=r[3][2],per_framework_delta=r[4][0],per_framework_lo=r[4][1],per_framework_hi=r[4][2]) for r in rows]))
title(c,87,59,'d','Hydrolysis ranks metals')
k=pd.read_csv('k11_share.csv'); Z={'Mg':2,'Ni':2,'Co':2,'Zn':2,'Cu':2,'U':2,'La':3,'Al':3,'Cr':3,'Fe':3,'Ti':4,'Hf':4,'Zr':4}
da=ax(f,95,65.5,43,39.5)
for _,r in k.iterrows(): da.scatter(r.logK11,100*r.share,s=6+r['size']*0.33,color=ZC[Z[r.metal]],edgecolor='white',linewidth=0.4,zorder=3)
off={'Mg':(0.5,1),'Ni':(-2.0,-4.5),'Co':(-2.0,4.0),'Zn':(0.6,-4),'La':(0.2,5),'Cu':(0.4,4),'U':(0.5,-1),'Al':(0.4,-7),'Cr':(-1.7,2),'Ti':(0.3,-7),'Fe':(-0.9,4.5),'Hf':(-2.2,-1),'Zr':(-1.0,-9)}
for _,r in k.iterrows(): dx,dy=off.get(r.metal,(0.3,2)); da.text(r.logK11+dx,100*r.share+dy,r.metal,fontsize=6.5)
da.set_xlabel('log $^{*}$K$_{11}$ of the aqua ion',labelpad=1); da.set_ylabel('Frameworks labelled stable (%)',labelpad=1); da.set_ylim(0,112); da.set_xlim(-13,1.5); da.set_xticks([-12,-8,-4,0])
da.text(-12.6,111,'13 metals: ρ = 0.74, p = 0.004',fontsize=6.5,va='top')
for z,lab in [(2,'M$^{2+}$'),(3,'M$^{3+}$'),(4,'M$^{4+}$')]: da.scatter([],[],s=12,color=ZC[z],label=lab)
da.legend(loc='lower right',handletextpad=0.1,borderaxespad=0.1,labelspacing=0.2)
sd(NAME,'d logK11 vs stable share',k.rename(columns={'size':'n_frameworks','sum':'n_stable','share':'stable_share'}))
title(c,142,59,'e','Within one metal')
ea=ax(f,142,64.5,15,15)
ea.pie([87.3,12.7],colors=['#CC79A7','#DDDDDD'],startangle=90,counterclock=False,wedgeprops=dict(width=0.38,edgecolor='white',linewidth=0.6))
ea.text(0,0,'87%',ha='center',va='center',fontsize=6.5,fontweight='bold'); ea.set_aspect('equal')
c.text(158.5,66,'of label variance\nlies within metals\n(944 frameworks,\n44 metals)',fontsize=6.5,va='top')
au=pd.read_csv('ws24_within_metal_auc.csv')
lab={'frac_donor_N':'N-donor share','donor_pKa':'donor pK$_a$','node_nuclearity':'node nuclearity','mu_O_per_M':'bridging O per M','frac_donor_carbox':'carboxylate share'}
au=au[au.descriptor.isin(list(lab))]
eb=ax(f,166,83.5,14,18)
vals=sorted([(lab[d],v) for d,v in zip(au.descriptor,au.within_metal_auc)],key=lambda t:-t[1])
eb.barh(range(len(vals)),[v-0.5 for _,v in vals],left=0.5,color=['#CC79A7' if v>0.55 else '#BBBBBB' for _,v in vals],height=0.62)
eb.set_yticks(range(len(vals))); eb.set_yticklabels([n for n,_ in vals]); eb.invert_yaxis(); eb.axvline(0.5,color=DK,lw=0.5)
eb.set_xlim(0.38,0.62); eb.set_xticks([0.4,0.5,0.6]); eb.set_xticklabels(['0.4','','0.6']); eb.set_xlabel('ROC-AUC\nwithin metal',labelpad=1)
sd(NAME,'e within-metal AUC',au); sd(NAME,'e variance',pd.DataFrame([dict(quantity='share of label variance within metals',value=0.873,n_frameworks=944,n_metals=44)]))
f.savefig('Figure13_draft.pdf',dpi=600); f.savefig('Figure13_draft.png',dpi=300)
write_sd(NAME,'Figure 13.xlsx'); print('ok')
