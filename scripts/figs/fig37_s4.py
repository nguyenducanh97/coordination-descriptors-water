"""Fig. 2b-d (metal-node descriptors, Data file 2 sheet Table3_metal_nodes) and Fig. 6b-e and Fig. S5 (compiled sorbents, sheet S7_sorbents)."""
exec(open('common.py').read()); exec(open('data.py').read()); exec(open('viol.py').read())
from scipy.stats import kruskal
def _clean_lab(s): return s.replace('$_','').replace('$','').replace('{','').replace('}','')
rng=np.random.default_rng(7)
S3=S5n; S5=S7   # sheet names in Data file 2
S=S3[S3.Z2_over_r.notna()].copy()
lab={'Zr4+':'Zr^{4+}','Hf4+':'Hf^{4+}','Ti4+':'Ti^{4+}','Ce4+':'Ce^{4+}','Al3+':'Al^{3+}','Cr3+':'Cr^{3+}','Fe3+':'Fe^{3+}','Bi3+':'Bi^{3+}','La3+':'La^{3+}','Fe2+':'Fe^{2+}','Co2+':'Co^{2+}','Ni2+':'Ni^{2+}','Cu2+':'Cu^{2+}','Zn2+':'Zn^{2+}','Mg2+':'Mg^{2+}'}
def L(i): s=lab[i]; return '$\\mathregular{'+s.replace('^{','^{').replace('+','+')+'}$'
# --- 3b log K11 ---
f=fig(58,50); a=ax(f,11,3,44,37)
s=S[S.logK11.notna()]
a.axhline(-7,color='#888888',ls=(0,(3,2)),lw=0.6); a.text(29.5,-6.6,'pH 7',fontsize=6,ha='right',va='bottom',color='#555555')
a.axhspan(-14,-7,color='#F1F4F8',zorder=0)
for _,r in s.iterrows(): a.scatter(r.Z2_over_r,r.logK11,s=18,color=ZC[int(r.Z)],lw=0,zorder=3)
off={'Zr4+':(0.6,0.6),'Hf4+':(0.6,-0.9),'Ti4+':(0.6,0),'Al3+':(0.7,0),'Cr3+':(0.7,0),'Fe3+':(0.7,0.4),'Bi3+':(0.7,0.2),'La3+':(0.7,0.0)}
col={'Cu2+':-7.0,'Zn2+':-8.1,'Fe2+':-9.2,'Co2+':-10.3,'Ni2+':-11.4,'Mg2+':-12.5}
for _,r in s.iterrows():
    if r.ion in col:
        a.plot([r.Z2_over_r-0.3,3.0],[r.logK11,col[r.ion]],color='#999999',lw=0.35,zorder=1); a.text(2.8,col[r.ion],L(r.ion),fontsize=6,va='center',ha='right')
    else:
        o=off.get(r.ion,(0.7,0)); a.text(r.Z2_over_r+o[0],r.logK11+o[1],L(r.ion),fontsize=6,va='center')
a.set_xlim(-1,30); a.set_ylim(-13,2); a.set_xlabel('Z$^2$/r (Å$^{-1}$)'); a.set_ylabel('log $^*$K$_{11}$'); a.set_yticks([-12,-8,-4,0])
sd(s[['ion','Z','Z2_over_r','logK11']],'metal ions')
save(f,'F3b')
# --- 3c kex ---
f=fig(58,50); a=ax(f,11,3,44,37)
s=S[S['kex_s-1'].notna()]
for _,r in s.iterrows(): a.scatter(r.Z2_over_r,np.log10(r['kex_s-1']),s=18,color=ZC[int(r.Z)],lw=0,zorder=3)
off={'Cu2+':(0.7,0.0),'Fe3+':(0.7,0.2),'Al3+':(0.7,0),'Cr3+':(0.7,0)}; col={'Fe2+':7.8,'Co2+':6.5,'Mg2+':5.2,'Ni2+':3.9}
for _,r in s.iterrows():
    y=np.log10(r['kex_s-1'])
    if r.ion in col: a.plot([r.Z2_over_r+0.2,7.6],[y,col[r.ion]],color='#999999',lw=0.35,zorder=1); a.text(7.8,col[r.ion],L(r.ion),fontsize=6,va='center')
    else: o=off[r.ion]; a.text(r.Z2_over_r+o[0],y+o[1],L(r.ion),fontsize=6,va='center')
a.annotate('Jahn–Teller\nlabile d$^9$',(6.0,9.75),(10.5,9.75),fontsize=6,arrowprops=dict(arrowstyle='-',lw=0.4,color='#777777'),va='center',linespacing=1.0)
a.annotate('inert d$^3$',(14.6,-5.6),(15.6,-2.6),fontsize=6,arrowprops=dict(arrowstyle='-',lw=0.4,color='#777777'),va='center')
a.set_xlim(3,20); a.set_ylim(-7,11); a.set_xlabel('Z$^2$/r (Å$^{-1}$)'); a.set_ylabel('log k$_{ex}$ (s$^{-1}$)')
sd(s[['ion','Z','Z2_over_r','kex_s-1']].assign(log10_kex=lambda x:np.log10(x['kex_s-1'])),'metal ions')
save(f,'F3c')
# --- 3d donor class within metals (WS24; Data file 2 sheet S16_within_metal_donor) ---
W=pd.read_excel('../data/Data_file_2_descriptors_sorbents_credit.xlsx',sheet_name='S16_within_metal_donor')
W=W[W.donor_class.isin(['carboxylate','azolate','other N-donor','mixed'])].copy(); W['n']=W.n.astype(int); W['stable_share']=W.stable_share.astype(float)
ION={k:'$\\mathregular{%s^{%s}}$'%(k,'+' if k=='Ag' else '2+') for k in ['Ag','Cd','Co','Cu','Mn','Ni','Zn']}
mets=W[(W.donor_class=='azolate')&(W.metal!='all 44 metals')].sort_values('stable_share',ascending=False).metal.tolist()
f=fig(62,50); a=ax(f,13,3,46,37)
CA,CC='#009E73','#0072B2'
def row(m): 
    g=W[W.metal==m].set_index('donor_class'); return g.loc['azolate'],g.loc['carboxylate']
ys={m:len(mets)-i+1 for i,m in enumerate(mets)}
for m in mets:
    az,cb=row(m); y=ys[m]
    a.plot([cb.stable_share,az.stable_share],[y,y],color='#9A9A9A',lw=0.7,zorder=1)
    a.scatter(cb.stable_share,y,s=2.2*cb.n,facecolor='white',edgecolor=CC,lw=0.8,zorder=3)
    a.scatter(az.stable_share,y,s=2.2*az.n,color=CA,lw=0,zorder=3)
az,cb=row('all 44 metals')
a.axhline(1.0,color='#BBBBBB',lw=0.5)
a.plot([cb.stable_share,az.stable_share],[0.35,0.35],color='#9A9A9A',lw=0.7,zorder=1)
a.scatter(cb.stable_share,0.35,s=16,marker='D',facecolor='white',edgecolor=CC,lw=0.8,zorder=3); a.scatter(az.stable_share,0.35,s=16,marker='D',color=CA,lw=0,zorder=3)
a.set_yticks([ys[m] for m in mets]+[0.35]); a.set_yticklabels([ION[m] for m in mets]+['All 44'])
a.set_ylim(-0.3,len(mets)+2.0); a.set_xlim(-0.04,1.06); a.set_xticks([0,0.25,0.5,0.75,1.0]); a.set_xticklabels(['0','25','50','75','100'])
a.set_xlabel('Labelled water-stable (%)')
a.scatter(0.03,len(mets)+1.75,s=14,color=CA,lw=0); a.text(0.07,len(mets)+1.75,'azolate',fontsize=5.8,va='center')
a.scatter(0.33,len(mets)+1.75,s=14,facecolor='white',edgecolor=CC,lw=0.8); a.text(0.37,len(mets)+1.75,'carboxylate',fontsize=5.8,va='center')
sd(W[['metal','donor_class','n','n_stable','stable_share']],'donor classes')
save(f,'F3d')
d=S5.copy(); al=np.linspace(0.01,0.75,300); xx=-1/np.log(al)
f=fig(100,64); a=ax(f,12,10,76,42)
ax_t=ax(f,12,2,76,7); ax_r=ax(f,89,10,8,42)
for z in (2,3,4):
    s_=d[d.z==z]; ax_t.hist(s_.alpha,bins=np.linspace(0,0.95,39),histtype='step',color=ZC[z],lw=0.8); ax_r.hist(s_.qmax,bins=np.linspace(0,3.2,33),histtype='step',color=ZC[z],lw=0.8,orientation='horizontal')
ax_t.set_xlim(0,0.95); ax_r.set_ylim(-0.06,3.2); ax_t.axis('off'); ax_r.axis('off')
a.axvspan(0,0.3,color='#EEF2F6',zorder=0); a.text(0.15,3.12,'arid window\n(step < 30% RH)',ha='center',va='top',fontsize=6,color='#555555',linespacing=1.0)
for z in (2,3,4):
    s=d[d.z==z]; a.scatter(s.alpha,s.qmax,s=7,color=ZC[z],alpha=0.75,lw=0,zorder=2,label={2:'M$^{2+}$ node (%d)',3:'M$^{3+}$ node (%d)',4:'M$^{4+}$ node (%d)'}[z]%len(s))
a.plot(al,-0.25*xx**2+1.75*xx,color='#333333',lw=0.9,zorder=1); a.text(0.74,3.12,'capacity\nbound',fontsize=6,color='#333333',va='top',ha='right',linespacing=1.0)
nam={'MOF-801(Zr)':('MOF-801',(0.2,1.75)),'MOF-303(Al)':('MOF-303',(0.2,1.45)),'MIL-160(Al)':('MIL-160',(0.03,1.2)),'MOF-74(Mg)':('Mg$_2$(dobdc)',(0.02,0.95)),'Co2Cl2BTDD':('Co$_2$Cl$_2$(BTDD)',(0.36,1.22)),
     'MIL-101(Cr)':('MIL-101(Cr)',(0.47,1.42)),'Cr-soc-MOF-1':('Cr-soc-MOF-1',(0.55,2.3)),'UiO-66(Zr)':('UiO-66',(0.45,0.80)),'MIL-101(Cr)-SO3H':('MIL-101(Cr)-SO$_3$H',(0.37,1.05))}
for m,(t,p_) in nam.items():
    r=d[d.material==m].iloc[0]; a.scatter(r.alpha,r.qmax,s=14,facecolors='none',edgecolors='k',linewidths=0.6,zorder=3)
    a.annotate(t,(r.alpha,r.qmax),xytext=p_,fontsize=5.8,va='center',arrowprops=dict(arrowstyle='-',lw=0.35,color='#666666',shrinkA=0,shrinkB=1.5))
a.set_xlim(0,0.95); a.set_ylim(-0.06,3.2); a.set_xlabel('Step position α (P/P$_0$)'); a.set_ylabel('Maximum uptake (g g$^{-1}$)')
a.legend(loc='upper left',bbox_to_anchor=(0.70,0.58),fontsize=6,markerscale=1.6,handletextpad=0.1,labelspacing=0.3)
sd(d[['material','metal','z','alpha','qmax','ref']].rename(columns={'z':'node charge'}),'sorbents')
sd(pd.DataFrame({'alpha':al,'bound qmax (g/g)':-0.25*xx**2+1.75*xx}),'capacity bound')
sd(pd.DataFrame([{'material':m,'label':_clean_lab(t)} for m,(t,p_) in nam.items()]),'labelled sorbents')
save(f,'F7b')
f=fig(40,64); a=ax(f,10,6,28,46)
for i,z in enumerate((2,3,4)):
    v=d[d.z==z].alpha.values; violin(a,v,i,ZC[z],width=0.8,rng=rng,s=3)
    a.text(i,1.03,f'{np.median(v):.2f}',ha='center',fontsize=6)
a.set_xticks([0,1,2]); a.set_xticklabels(['M$^{2+}$','M$^{3+}$','M$^{4+}$']); a.set_ylabel('Step position α'); a.set_ylim(-0.03,1.08); a.set_xlim(-0.55,2.75)
p_kw=kruskal(*[d[d.z==z].alpha.values for z in (2,3,4)]).pvalue
sd(d[['material','z','alpha']].rename(columns={'z':'node charge'}),'sorbents')
sd(pd.DataFrame([{'node charge':z,'n':int((d.z==z).sum()),'median alpha':float(np.median(d[d.z==z].alpha))} for z in (2,3,4)]+[{'node charge':'Kruskal-Wallis p','n':len(d),'median alpha':round(p_kw,3)}]),'medians')
save(f,'F7c'); print('KW alpha p',round(p_kw,2))
f=fig(40,64); a=ax(f,10,6,28,46)
for i,z in enumerate((2,3,4)):
    v=d[d.z==z].qmax.values; violin(a,v,i,ZC[z],width=0.8,rng=rng,s=3)
    a.text(i,2.08,f'{np.median(v):.2f}',ha='center',fontsize=6)
a.set_xticks([0,1,2]); a.set_xticklabels(['M$^{2+}$','M$^{3+}$','M$^{4+}$']); a.set_ylabel('Maximum uptake (g g$^{-1}$)'); a.set_ylim(-0.05,2.2); a.set_xlim(-0.55,2.75)
sd(d[['material','z','qmax']].rename(columns={'z':'node charge'}),'sorbents')
sd(pd.DataFrame([{'node charge':z,'n':int((d.z==z).sum()),'median qmax (g/g)':float(np.median(d[d.z==z].qmax))} for z in (2,3,4)]),'medians')
save(f,'F7d')
hi=d[(d.alpha<=0.3)&(d.qmax>=0.6)].sort_values('qmax')
f=fig(183,40); a=ax(f,52,2,80,31); a2=ax(f,140,2,40,31)
import re as _re
def nmap(s):
    m=_re.match(r'\(Zn([0-9.]+)Ni([0-9.]+)\)5\(OAc([0-9.]+)Cl([0-9.]+)\)4\(bibta\)3',s)
    if m: return f'(Zn,Ni)$_5$(OAc,Cl)$_4$(bibta)$_3$, Ni {m.group(2)}'
    return s.replace('Co2Cl2BTDD','Co$_2$Cl$_2$(BTDD)').replace('SO3H','SO$_3$H').replace('NH3Cl','NH$_3$Cl').replace('NH2','NH$_2$')
yy=np.arange(len(hi))
a.barh(yy,hi.qmax,0.66,color=[ZC[int(z)] for z in hi.z],lw=0)
for yv,(_,r) in zip(yy,hi.iterrows()):
    a.text(r.qmax+0.008,yv,f'{r.qmax:.2f}',va='center',fontsize=5.6,color='#444444'); a2.plot([0,r.alpha],[yv,yv],color='#CCCCCC',lw=0.8); a2.scatter(r.alpha,yv,s=14,color=ZC[int(r.z)],lw=0,zorder=3)
a2.set_yticks(yy); a2.set_yticklabels([]); a2.tick_params(axis='y',length=0); a2.set_xlim(0,0.32); a2.set_xticks([0,0.1,0.2,0.3]); a2.set_xlabel('Step position α'); a2.axvline(0.3,color='#888888',lw=0.5,ls=(0,(2,2))); a2.set_ylim(-0.6,len(hi)-0.4)
a.set_yticks(yy); a.set_yticklabels([nmap(m) for m in hi.material],fontsize=5.8); a.tick_params(axis='y',length=0)
a.set_xlim(0.5,1.02); a.set_ylim(-0.6,len(hi)-0.4); a.set_xlabel('Maximum uptake (g g$^{-1}$)')
sd(hi[['material','z','alpha','qmax','ref']].rename(columns={'z':'node charge'}),'sorbents')
save(f,'F7e'); print('alpha<=0.3 and qmax>=0.6:',len(hi))
d=S5.copy(); x=-1/np.log(d.alpha); d['bound']=-0.25*x**2+1.75*x; d['ratio']=d.qmax/d.bound
f=fig(183,58)
a=ax(f,12,4,70,42); a.hist(d.ratio[(d.ratio<3)],bins=np.arange(0,1.15,0.05),color='#2C5F9E',lw=0); a.set_xlim(0,1.12); a.axvline(1,color='k',ls=(0,(3,2)),lw=0.7)
a.set_xlabel('Measured / bound capacity'); a.set_ylabel('Sorbents'); a.text(1.03,a.get_ylim()[1]*0.9,'bound',fontsize=6)
b=ax(f,100,4,78,42)
for z in (2,3,4): s=d[(d.z==z)&(d.alpha<=0.75)]; b.scatter(s.alpha,s.ratio,s=6,color=ZC[z],alpha=0.75,lw=0,label={2:'M$^{2+}$',3:'M$^{3+}$',4:'M$^{4+}$'}[z])
b.axhline(1,color='k',ls=(0,(3,2)),lw=0.7); b.set_xlabel('Step position α (P/P$_0$), α ≤ 0.75'); b.set_ylabel('Measured / bound'); b.set_ylim(0,1.25); b.legend(loc='upper right',ncol=3,fontsize=6.5,markerscale=1.8,handletextpad=0.1)
sd(d[['material','z','alpha','qmax','bound','ratio']].rename(columns={'z':'node charge','bound':'bound qmax (g/g)','ratio':'measured/bound'}),'sorbents')
save(f,'FS4'); print('ratio>1 at a<=0.75:',int(((d.ratio>1)&(d.alpha<=0.75)).sum()),'n',len(d))
