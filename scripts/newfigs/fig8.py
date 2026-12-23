from nf import *
import pandas as pd, re
W,H=183,104
f=fig(W,H); c=canvas(f); NAME='Figure S6'
# ======== row 1 ========
title(c,0,0,'a','Physisorbed water binds near its condensation enthalpy')
a=ax(f,3,9,82,20)
a.set_xlim(0,520); a.set_ylim(0,1); a.set_yticks([]); a.spines['left'].set_visible(False)
a.axvspan(270,480,color='#D55E00',alpha=0.25,lw=0); a.axvline(44,color='#0072B2',lw=1.6)
a.set_xlabel('Isosteric heat of water adsorption, Q$_{st}$ (kJ mol$^{-1}$)')
a.text(52,0.5,'44: condensation\nenthalpy of water',fontsize=6.5,va='center')
a.text(375,0.5,'270–480: Q$_{st}$ of the most\nwater/air-selective MOFs\nin one force-field screen',fontsize=6.5,va='center',ha='center')
box(c,0,37,86,12.5)
c.text(2,38.4,'Clausius–Clapeyron: Q$_{st}$ = −R [∂ln p/∂(1/T)]$_q$, from isotherms at two or more\ntemperatures. Values an order of magnitude above 44 kJ mol$^{-1}$ point to\nforce-field or charge artefacts, not to chemisorption.',fontsize=6.5,va='top')
sd(NAME,'a Qst scale',pd.DataFrame([dict(quantity='condensation enthalpy of water, 25 C (kJ/mol)',low=44,high=44),dict(quantity='Qst range of the most water/air-selective MOFs in a force-field screen (kJ/mol)',low=270,high=480)]))
title(c,90,0,'b','High R$^2$ everywhere; few tests on new frameworks')
rows=[('Water/air selectivity, CoRE → hypothetical MOFs',0.86,0.86,'sim','transfer within simulation'),
      ('Uptake at 100% RH, 2,600 ARC-MOFs',0.848,0.848,'sim','random split'),
      ('Uptake, selectivity, stability, 23,307 MOFs',0.856,0.856,'sim','random split'),
      ('Isotherm features, 344 measured isotherms',0.81,0.94,'exp','random split; 7 later MOFs'),
      ('Isotherms of 64 MOFs, leave-one-MOF-out',0.93,0.98,'exp','grouped by framework'),
      ('Same model, 3 independently measured MOFs',0.95,0.95,'exp','external frameworks'),
      ('Trained on simulated data, tested on experiment',0.483,0.483,'sim','experimental test set'),
      ('Trained on extracted measurements, same test',0.802,0.802,'exp','experimental test set')]
b=ax(f,146,7.5,35,35)
for i,(lab,lo,hi,src,test) in enumerate(rows):
    y=len(rows)-1-i; col='#0072B2' if src=='exp' else '#999999'
    mk='D' if test in ('grouped by framework','external frameworks','experimental test set') else 'o'
    if hi>lo: b.plot([lo,hi],[y,y],color=col,lw=2.0,solid_capstyle='round')
    b.scatter([(lo+hi)/2],[y],marker=mk,s=15,color=col if src=='exp' else 'white',edgecolor=col,linewidth=0.9,zorder=3)
b.set_yticks(range(len(rows))); b.set_yticklabels([r[0] for r in rows][::-1]); b.set_xlim(0.4,1.0); b.set_xticks([0.4,0.6,0.8,1.0]); b.set_ylim(-0.6,len(rows)-0.4)
b.set_xlabel('Reported R$^2$',labelpad=1)
c.text(90,50.6,'Filled: measured labels; open: simulated. Diamond: tested on unseen frameworks or\non experiment; circle: random or in-silico split.',fontsize=6.5,va='top')
sd(NAME,'b reported R2',pd.DataFrame([dict(model=r[0],R2_low=r[1],R2_high=r[2],labels=('measured' if r[3]=='exp' else 'simulated'),test=r[4]) for r in rows]))
# ======== row 2 ========
title(c,0,57,'c','Where water labels come from')
box(c,0,63,86,41)
img(c,os.path.join(ROOT,'charts_v13','renders','mof801_wet_tr.png'),2.5,65.5,w=27,h=24,card=True)
c.text(2.5,91.5,'Hydrated MOF-801\n(crystal structure):\nwater at μ$_3$-OH',fontsize=6.5,va='top')
items=[('Force-field GCMC','step position shifts with the water\nmodel, charges and framework rigidity','#999999'),
       ('ML potential + flexible MC','quantitative isotherms for MOF-303;\nlevel of theory and flexibility essential','#56B4E9'),
       ('Measured isotherms','a few hundred; need activation, defect,\ntemperature and cycle records','#0072B2')]
for k,(t,d,col) in enumerate(items):
    yy=65.5+k*12.6; c.add_patch(Rectangle((33,yy),1.4,10.4,fc=col,ec='none'))
    c.text(36,yy+0.3,t,fontsize=6.5,fontweight='bold',va='top'); c.text(36,yy+3.6,d,fontsize=6.5,va='top',linespacing=1.0)
title(c,90,57,'d','The best uncertainty band spans the candidates')
e=pd.read_excel(os.path.join(ROOT,'Source data','Figure 8.xlsx'),sheet_name='e').sort_values('qmax')
cc=ax(f,122,63.5,36,33)
for i,(_,r) in enumerate(e.iterrows()): cc.scatter([r.qmax],[i],s=13,color=ZC[int(r['node charge'])],zorder=3)
mid=float(e.qmax.median()); half=8*18.015/1000
cc.axvspan(mid-half,mid+half,color='#BBBBBB',alpha=0.35,lw=0); cc.axvline(mid,color='#7F7F7F',lw=0.6,ls=(0,(2,2)))
def nm(m):
    if m.startswith('(Zn'): return '(Zn,Ni)-bibta, Ni %s'%re.search(r'Ni([0-9.]+)\)',m).group(1)
    return {'Co2Cl2BTDD':'Co$_2$Cl$_2$(BTDD)','MIL-101(Cr)-SO3H':'MIL-101(Cr)-SO$_3$H','MIL-125(Ti)-NH2':'MIL-125(Ti)-NH$_2$','UiO-66(Zr)-NH3Cl':'UiO-66(Zr)-NH$_3$Cl','ZnCo4(MFU-4l)':'ZnCo$_4$(MFU-4l)'}.get(m,m)
cc.set_yticks(range(len(e))); cc.set_yticklabels([nm(m) for m in e.material]); cc.set_ylim(-0.6,len(e)-0.4)
cc.set_xlabel('Measured maximum uptake (g g$^{-1}$)',labelpad=1); cc.set_xlim(0.45,1.05)
c.text(160,64,'Grey: 95%\nprediction\ninterval of the\nbest measured-\nisotherm model,\n±0.14 g g$^{-1}$, on\nthe median',fontsize=6.5,va='top')
for z,lab in [(2,'M$^{2+}$'),(3,'M$^{3+}$'),(4,'M$^{4+}$')]: c.scatter([161.5],[86+ (z-2)*3.6],s=12,color=ZC[z]); c.text(163.5,86+(z-2)*3.6,lab,fontsize=6.5,va='center')
sd(NAME,'d sorbents and interval',e.assign(interval_low=mid-half,interval_high=mid+half))
f.savefig('FigureS6_draft.pdf',dpi=600); f.savefig('FigureS6_draft.png',dpi=300)
write_sd(NAME,'Figure S6.xlsx'); print('ok')
