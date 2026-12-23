exec(open('common.py').read()); exec(open('data.py').read()); exec(open('viol.py').read())
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors, matplotlib.cm as mcm
from scipy.stats import spearmanr
rng=np.random.default_rng(7)
LOW=0.5
def clip(v): return np.maximum(np.asarray(v,dtype=float),LOW)
GRP={'Coagulation':'Coagulation','Organics, PFAS':'Sorption','Oxyanions':'Sorption','Heavy metals':'Sorption','Uranium':'Sorption','Other sorbates':'Sorption','Resource recovery':'Sorption',
     'AOP / Fenton':'Catalysis','Nitrate reduction':'Catalysis','Membranes, CDI':'Membranes, plant','Plant operation':'Membranes, plant','Water harvesting':'Water harvesting',
     'LLM, water':'LLM and agents','LLM, coordination':'LLM and agents','General':'Reviews'}
GORD=['Coagulation','Sorption','Catalysis','Membranes, plant','Water harvesting','LLM and agents']
GCOL={'Coagulation':'#2C5F9E','Sorption':'#56B4E9','Catalysis':'#D55E00','Membranes, plant':'#999999','Water harvesting':'#74ADD1','LLM and agents':'#6A51A3'}
P['grp']=P.area.map(GRP); A['grp']=A.area.map(GRP)
N=len(P)
# ---------- F1a right part: motif x task dots ----------
TK=['L','P','G','A']; ORD={'Computed':1,'Measured':2,'Prospective':3}
keys=['Zr6','AlOH','OMS','SAC','MOH','PBA']; cols={'Zr6':'#E08214','AlOH':'#74ADD1','OMS':'#74ADD1','SAC':'#2C5F9E','MOH':'#2C5F9E','PBA':'#2C5F9E'}
EVC2={'Computed':'#A6A6A6','Measured':'#56B4E9','Prospective':'#D55E00'}
X0,Y0=92.5,16.0; W,H=90.0,83.0
f=fig(W,H); a=ax(f,0,0,W,H); a.set_xlim(X0,X0+W); a.set_ylim(Y0+H,Y0); a.axis('off')
M1A={}
for i,k in enumerate(keys):
    yc=22.2+i*12.9; s=P[P['m_'+k]]; tot=len(s); M1A[k]=(tot,s.type_code.value_counts().to_dict())
    lw=0.3+0.25*min(tot,12)
    a.plot([93,98],[yc,yc],color='#9AA3AE',lw=lw*72/25.4/2.0,solid_capstyle='butt')
    a.plot([98,140],[yc,yc],color='#D5DAE1',lw=0.4*72/25.4/2.0)
    for j,t in enumerate(TK):
        n=int((s.type_code==t).sum()); x=104+j*12
        if n==0: a.add_patch(Circle((x,yc),0.7,fc='white',ec='#AAB2BD',lw=0.4,zorder=3))
        else:
            r=0.9+0.5*n**0.5; a.add_patch(Circle((x,yc),r,fc=cols[k],ec='none',zorder=3))
            a.text(x,yc,str(n),ha='center',va='center',fontsize=6,fontweight='bold',color='white',zorder=4)
    if tot:
        e=max(s.evidence,key=lambda v:ORD[v])
        a.add_patch(FancyBboxPatch((157,yc-3.2),18,3.2,boxstyle='round,pad=0,rounding_size=1.0',fc=EVC2[e],ec='none'))
        a.text(166,yc-1.6,e.lower(),ha='center',va='center',fontsize=6,fontweight='bold',color='white')
        a.text(166,yc+2.8,f'n = {tot}',ha='center',va='center',fontsize=6,color='black')
    else:
        a.add_patch(FancyBboxPatch((157,yc-3.2),18,3.2,boxstyle='round,pad=0,rounding_size=1.0',fc='white',ec='#AAB2BD',lw=0.4))
        a.text(166,yc-1.6,'none audited',ha='center',va='center',fontsize=6,color='black')
sd(pd.DataFrame([{'motif':k,'audited primary studies':int(P['m_'+k].sum()),**{TYN[t]:int((P[P['m_'+k]].type_code==t).sum()) for t in TK},'highest evidence':(max(P[P['m_'+k]].evidence,key=lambda v:ORD[v]) if P['m_'+k].sum() else 'none audited')} for k in keys]),'motif by study type')
save(f,'F1a_right'); print('F1a',M1A)
# ---------- F1b Sankey ----------
f=fig(116,63); a=ax(f,0,1,116,61); a.set_xlim(0,1); a.set_ylim(0,1.07); a.axis('off')
P['site']=np.where(P.site_named,'Site named','No site')
levels=[('domain',['Materials','Water harvesting','Water treatment'],DOM),('type_code',['P','L','A','G'],TYP),
        ('site',['Site named','No site'],{'Site named':'#2C5F9E','No site':'#C9CED6'}),('evidence',['Computed','Measured','Prospective'],EVC)]
gap=0.035
def stack(col,keys_):
    c=P[col].value_counts(); usable=1-gap*(len(keys_)-1); y=1.0; pos={}
    for k in keys_: h=c.get(k,0)/N*usable; pos[k]=[y-h,y]; y-=h+gap
    return pos,usable
X=[0.165,0.43,0.65,0.84]; bw=0.022
POS=[stack(c,k) for c,k,_ in levels]
def band(x0,y0a,y0b,x1,y1a,y1b,c,al=0.42):
    xm=(x0+x1)/2
    verts=[(x0,y0b),(xm,y0b),(xm,y1b),(x1,y1b),(x1,y1a),(xm,y1a),(xm,y0a),(x0,y0a),(x0,y0b)]
    codes=[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.LINETO,Path.CURVE4,Path.CURVE4,Path.CURVE4,Path.CLOSEPOLY]
    a.add_patch(PathPatch(Path(verts,codes),fc=c,ec='none',alpha=al,lw=0))
for L_ in range(3):
    (c0,k0,col0),(c1,k1,col1)=levels[L_],levels[L_+1]; (p0,u0),(p1,u1)=POS[L_],POS[L_+1]
    outp={k:p0[k][1] for k in k0}; inp={k:p1[k][1] for k in k1}
    for a_ in k0:
        for b_ in k1:
            n=((P[c0]==a_)&(P[c1]==b_)).sum()
            if not n: continue
            h=n/N*u0
            band(X[L_]+bw,outp[a_]-h,outp[a_],X[L_+1],inp[b_]-h,inp[b_],col0[a_] if L_<2 else col1[b_]); outp[a_]-=h; inp[b_]-=h
labs={'P':'Predictive','L':'LLM method','A':'Agent','G':'Generative'}
for L_,(c,keys_,col) in enumerate(levels):
    p_,_=POS[L_]; cnt=P[c].value_counts()
    for k in keys_:
        a.add_patch(Rectangle((X[L_],p_[k][0]),bw,p_[k][1]-p_[k][0],fc=col[k],lw=0))
        nm=labs.get(k,k)
        if L_==0: a.text(X[L_]-0.01,(p_[k][0]+p_[k][1])/2,f'{nm}\n{cnt.get(k,0)}',va='center',ha='right',fontsize=6.2,linespacing=1.0)
        else:
            small=(p_[k][1]-p_[k][0])<0.07
            a.text(X[L_]+bw+0.008,(p_[k][0]+p_[k][1])/2,(f'{nm} {cnt.get(k,0)}' if small else f'{nm}\n{cnt.get(k,0)}'),va='center',ha='left',fontsize=6.0 if small else 6.2,linespacing=1.0,bbox=dict(fc='white',ec='none',alpha=0.7,pad=0.2) if L_<3 else None)
for x,t,ha in zip([X[0]+bw,X[1],X[2],1.0],['Domain','Study type','Metal site','Highest evidence'],['right','left','left','right']): a.text(x,1.02,t,ha=ha,fontsize=6.5,fontweight='bold',va='bottom')
sd(pd.DataFrame([{'from level':levels[l][0],'from':labs.get(a_,a_),'to level':levels[l+1][0],'to':labs.get(b_,b_),'primary studies':int(((P[levels[l][0]]==a_)&(P[levels[l+1][0]]==b_)).sum())} for l in range(3) for a_ in levels[l][1] for b_ in levels[l+1][1]]),'flows')
sd(pd.DataFrame([{'level':c,'node':labs.get(k_,k_),'primary studies':int((P[c]==k_).sum())} for c,ks_,_ in levels for k_ in ks_]),'nodes')
save(f,'F1b')
# ---------- F1c ----------
f=fig(62,63)
a=ax(f,1,4,26,26); k=int(P.site_named.sum()); n=len(P)
a.pie([k,n-k],colors=['#2C5F9E','#E3E7ED'],startangle=90,counterclock=False,wedgeprops=dict(width=0.32,lw=0)); a.set_aspect('equal')
a.text(0,0.08,f'{k}/{n}',ha='center',va='center',fontsize=7.5,fontweight='bold'); a.text(0,-0.22,'name a\nmetal site',ha='center',va='center',fontsize=6,linespacing=1.0)
pc=P[P.type_code=='P']; kc=int((pc.feature_type=='coord').sum())
a2=ax(f,33,4,26,26); a2.pie([kc,len(pc)-kc],colors=['#D55E00','#E3E7ED'],startangle=90,counterclock=False,wedgeprops=dict(width=0.32,lw=0)); a2.set_aspect('equal')
a2.text(0,0.08,f'{kc}/{len(pc)}',ha='center',va='center',fontsize=7.5,fontweight='bold'); a2.text(0,-0.22,'use a coord.\ndescriptor',ha='center',va='center',fontsize=6,linespacing=1.0)
b=ax(f,22,37,30,22)
dd=['Materials','Water treatment','Water harvesting']; y=np.arange(3)[::-1]
for i,d in enumerate(dd):
    s_=P[P.domain==d]; kk=int(s_.site_named.sum()); nn=len(s_)
    b.barh(y[i],100,color='#E3E7ED',height=0.62,lw=0); b.barh(y[i],kk/nn*100,color=DOM[d],height=0.62,lw=0)
    b.text(102,y[i],f'{kk}/{nn}',va='center',fontsize=6.2)
b.set_yticks(y); b.set_yticklabels(['Materials','Water treat.','Water harv.']); b.tick_params(axis='y',length=0)
b.set_xlim(0,100); b.set_xticks([0,50,100]); b.set_xlabel('Studies naming a site (%)')
sd(pd.DataFrame([{'measure':'Primary studies naming a metal site','count':k,'total':n},{'measure':'Predictive studies using a coordination descriptor','count':kc,'total':len(pc)}]+[{'measure':'Naming a metal site, '+d,'count':int(P[P.domain==d].site_named.sum()),'total':int((P.domain==d).sum())} for d in dd]).assign(percent=lambda x:(x['count']/x.total*100).round(1)),'shares')
save(f,'F1c')
# ---------- F2b audited primary studies per year ----------
years=list(range(2019,2027)); f=fig(86,56); a=ax(f,11,3,72,42); bot=np.zeros(len(years))
for g in GORD:
    v=np.array([((P.year==yv)&(P.grp==g)).sum() for yv in years]); a.bar(years,v,0.72,bottom=bot,color=GCOL[g],lw=0,label=g); bot+=v
for x,v in zip(years,bot): a.text(x,v+4,str(int(v)),ha='center',fontsize=6)
a.set_xticks(years); a.set_xticklabels(["'"+str(y_)[2:] for y_ in years]); a.set_xlabel('Publication year (2026 to early December)'); a.set_ylabel('Audited primary studies')
a.legend(loc='upper left',fontsize=6.3,handlelength=0.9,labelspacing=0.25,borderaxespad=0.1); a.set_ylim(0,max(bot)*1.12)
sd(pd.DataFrame({'year':years,**{g:[int(((P.year==yv)&(P.grp==g)).sum()) for yv in years] for g in GORD}}).assign(total=lambda x:x[GORD].sum(axis=1)),'studies per year')
save(f,'F2b'); print('per year',dict(zip(years,bot)))
# ---------- F2c studies per area (lollipop) ----------
ac=P.area.value_counts(); order=list(ac.index[::-1])
f=fig(82,56); a=ax(f,26,3,52,42); yy=np.arange(len(order))
cc=[GCOL[GRP[o]] for o in order]
a.hlines(yy,0.8,[ac[o] for o in order],color=cc,lw=1.2); a.scatter([ac[o] for o in order],yy,s=14,color=cc,zorder=3,lw=0)
for i,o in enumerate(order): a.text(ac[o]*1.18,i,str(ac[o]),va='center',fontsize=6.2)
a.set_yticks(yy); a.set_yticklabels([o.replace('LLM, coordination','LLM, coordination mat.') for o in order],fontsize=6.2); a.tick_params(axis='y',length=0)
a.set_xscale('log'); a.set_xlim(0.8,400); a.set_xticks([1,10,100]); a.set_xticklabels(['1','10','100']); a.set_xlabel(f'Primary studies (of {N}), log scale'); a.spines['left'].set_visible(False)
sd(pd.DataFrame({'application area':list(ac.index),'area group':[GRP[o] for o in ac.index],'primary studies':list(ac.values)}),'studies per area')
save(f,'F2c')
# ---------- F2d heatmap group x type ----------
f=fig(86,58); a=ax(f,24,3,50,38)
rows=GORD; tt=['P','L','A','G','R']
M=np.array([[((A.grp==g)&(A.type_code==t)).sum() for t in tt] for g in rows])
M[:,4]=[((A.type_code=='R')&(A.grp==g)).sum() for g in rows]
cm=mcolors.LinearSegmentedColormap.from_list('b',['#F4F7FB','#9CC3E4','#2C5F9E','#173A66'])
_nrm=mcolors.PowerNorm(0.5,0,M.max()); im=mcm.ScalarMappable(norm=_nrm,cmap=cm)
for _i in range(M.shape[0]):
    for _j in range(M.shape[1]): a.add_patch(Rectangle((_j-0.5+0.03,_i-0.5+0.03),0.94,0.94,fc=cm(_nrm(M[_i,_j])),ec='none'))
a.set_ylim(M.shape[0]-0.5,-0.5); a.set_xlim(-0.5,M.shape[1]-0.5)
for i in range(M.shape[0]):
    for j in range(5): a.text(j,i,str(M[i,j]),ha='center',va='center',fontsize=6.3,color='white' if _nrm(M[i,j])>0.55 else 'black')
a.set_xticks(range(5)); a.set_xticklabels([TYN[t] for t in tt],rotation=30,ha='right'); a.set_yticks(range(len(rows))); a.set_yticklabels(rows); a.tick_params(length=0)
for sp in a.spines.values(): sp.set_visible(False)
cb=ax(f,77,3,2.2,38); cbar=f.colorbar(im,cax=cb); cbar.outline.set_visible(False); cbar.ax.tick_params(labelsize=6,length=1.5); cbar.set_ticks([0,25,100,200]); cbar.set_label('Records',fontsize=6.5,labelpad=1)
sd(pd.DataFrame(M,index=rows,columns=[TYN[t] for t in tt]).rename_axis('area group').reset_index(),'records by group and type')
save(f,'F2d'); print('reviews by grp',M[:,4], 'R total',(A.type_code=='R').sum())
# ---------- F2e cumulative ----------
f=fig(82,58); a=ax(f,12,3,50,38); yrs=np.arange(2019,2027)
labpos=[]
for t in ['P','L','A','G','R']:
    c=np.cumsum([((A.year==y_)&(A.type_code==t)).sum() for y_ in yrs]); c=np.where(c>0,c,np.nan)
    a.plot(yrs,c,color=TYP[t],lw=1.4,marker='o',ms=2.4,mec='none'); labpos.append([t,c[-1]])
labpos.sort(key=lambda z:z[1]); prev=0
for t,v in labpos:
    yv=max(v,prev*1.62) if prev else v; prev=yv
    a.text(2026.2,yv,f'{TYN[t]} {int(v)}',va='center',fontsize=6.2,color='black')
a.axvspan(2022.9,2026,color='#EEEEEE',lw=0,zorder=0); a.text(2023.05,1.25,'post-ChatGPT',fontsize=6,color='black')
a.set_yscale('log'); a.set_ylim(1,1000); a.set_yticks([1,10,100,1000]); a.set_yticklabels(['1','10','100','1000'])
a.set_xlim(2019,2026); a.set_xticks(yrs); a.set_xticklabels(["'"+str(y_)[2:] for y_ in yrs]); a.set_xlabel('Publication year'); a.set_ylabel('Cumulative audited records (log)')
sd(pd.DataFrame({'year':yrs,**{TYN[t]:np.cumsum([((A.year==y_)&(A.type_code==t)).sum() for y_ in yrs]) for t in ['P','L','A','G','R']}}),'cumulative records')
save(f,'F2e')
# ---------- FS2d feature types (waffle, one square = 4 studies) ----------
p=P[P.type_code=='P']; ft=['coord','comp','proc','learn']; FTC={'coord':'#009E73','comp':'#0072B2','proc':'#E69F00','learn':'#CC79A7'}
FTN={'coord':'Coordination descriptors','comp':'Composition or geometry','proc':'Process variables only','learn':'Learned representation'}
cnt=p.feature_type.value_counts()
f=fig(92,34); a=ax(f,1,1,52,30); a.set_xlim(0,26); a.set_ylim(0,5.4); a.axis('off'); a.set_aspect('equal')
seq=[]
for t in ft: seq+= [t]*int(round(cnt.get(t,0)/4))
for i,t in enumerate(seq):
    c,r=i%26,4-i//26; a.add_patch(FancyBboxPatch((c+0.1,r+0.1),0.8,0.8,boxstyle='round,pad=0,rounding_size=0.16',fc=FTC[t],ec='none'))

b=ax(f,56,2,36,28); b.axis('off'); b.set_xlim(0,1); b.set_ylim(0,1)
for i,t in enumerate(ft):
    y=0.88-i*0.25; b.add_patch(FancyBboxPatch((0,y-0.07),0.09,0.14,boxstyle='round,pad=0,rounding_size=0.02',fc=FTC[t],ec='none'))
    b.text(0.14,y+0.035,f'{int(cnt.get(t,0))}',fontsize=7.5,fontweight='bold',va='center'); b.text(0.14,y-0.075,FTN[t],fontsize=6,va='center')
b.text(0,-0.06,'one square = 4 studies',fontsize=5.8,color='black',va='center')
sd(pd.DataFrame({'feature type':[FTN[t] for t in ft],'predictive studies':[int(cnt.get(t,0)) for t in ft],'squares drawn (one = 4 studies)':[int(round(cnt.get(t,0)/4)) for t in ft]}),'feature types')
save(f,'FS2d'); print('feat',cnt.to_dict())
# ---------- FS2e R2 by feature ----------
f=fig(86,34); a=ax(f,28,2,54,23)
for i,t in enumerate(ft):
    v=clip(pd.to_numeric(p[(p.feature_type==t)].best_test_R2,errors='coerce').dropna().values); y=3-i
    violin(a,v,y,FTC[t],width=0.8,horiz=True,rng=rng,s=4)
a.set_yticks([3,2,1,0]); a.set_yticklabels([f'{nm} ({int(pd.to_numeric(p[p.feature_type==t].best_test_R2,errors="coerce").notna().sum())})' for nm,t in zip(['Coordination','Composition','Process','Learned'],ft)]); a.tick_params(axis='y',length=0)
a.set_xlim(0.48,1.0); a.set_xlabel('Best reported test R$^2$ (values < 0.5 drawn at 0.5)'); a.set_ylim(-0.6,3.7)
sd(p[p.feature_type.isin(ft)].assign(best_test_R2=lambda x:pd.to_numeric(x.best_test_R2,errors='coerce')).dropna(subset=['best_test_R2']).assign(feature_type=lambda x:x.feature_type.map(FTN),R2_plotted=lambda x:np.maximum(x.best_test_R2,LOW))[['corpus_id','feature_type','best_test_R2','R2_plotted']],'studies')
save(f,'FS2e')
# ---------- F8g / F8h water treatment by area ----------
W_=P[(P.domain=='Water treatment')&(~P.area.str.startswith('LLM'))]
pr=[a_ for a_ in W_.area.value_counts().index]
srt=sorted(pr,key=lambda k_:(W_.area==k_).sum())
f=fig(88,52); a=ax(f,25,3,48,40)
for i,k_ in enumerate(srt):
    s_=W_[W_.area==k_]; n=len(s_); kk=int(s_.site_named.sum())
    a.barh(i,100,0.64,color='#DDE2E8',lw=0); a.barh(i,kk/n*100,0.64,color='#2C5F9E',lw=0); a.text(102,i,f'{kk}/{n}',va='center',fontsize=6.2)
a.set_yticks(range(len(srt))); a.set_yticklabels(srt); a.tick_params(axis='y',length=0); a.set_xlim(0,100); a.set_xticks([0,50,100]); a.set_xlabel('Studies naming the metal site (%)')
sd(pd.DataFrame([{'application area':k_,'metal site named':int(W_[W_.area==k_].site_named.sum()),'studies':int((W_.area==k_).sum())} for k_ in srt[::-1]]).assign(percent=lambda x:(x['metal site named']/x.studies*100).round(1)),'site named by area')
save(f,'F8g')
f=fig(88,52); a=ax(f,25,3,40,40); ev=['Computed','Measured','Prospective']
M=np.array([[((W_.area==k_)&(W_.evidence==e)).sum() for e in ev] for k_ in srt[::-1]])
cm=mcolors.LinearSegmentedColormap.from_list('o',['#FBF7F3','#F3C9A6','#D55E00','#8C3A00'])
_nrm=mcolors.PowerNorm(0.5,0,M.max()); im=mcm.ScalarMappable(norm=_nrm,cmap=cm)
for _i in range(M.shape[0]):
    for _j in range(M.shape[1]): a.add_patch(Rectangle((_j-0.5+0.03,_i-0.5+0.03),0.94,0.94,fc=cm(_nrm(M[_i,_j])),ec='none'))
a.set_ylim(M.shape[0]-0.5,-0.5); a.set_xlim(-0.5,M.shape[1]-0.5)
for i in range(M.shape[0]):
    for j in range(3): a.text(j,i,str(M[i,j]) if M[i,j] else '–',ha='center',va='center',fontsize=6.3,color='white' if _nrm(M[i,j])>0.55 else ('black' if M[i,j] else '#AAAAAA'))
a.set_yticks(range(len(srt))); a.set_yticklabels(srt[::-1]); a.set_xticks(range(3)); a.set_xticklabels(ev,rotation=30,ha='right'); a.tick_params(length=0)
for sp in a.spines.values(): sp.set_visible(False)
sm=[(W_.area==k_).sum() for k_ in srt[::-1]]
b=ax(f,67,3,16,40); b.barh(range(len(srt)),sm,0.6,color='#BFC7D1',lw=0); b.set_ylim(len(srt)-0.5,-0.5); b.set_yticks([]); b.set_xlabel('n'); b.spines['left'].set_visible(False); b.set_xticks([0,200])
sd(pd.DataFrame(M,index=srt[::-1],columns=ev).rename_axis('application area').reset_index().assign(total=sm),'evidence by area')
save(f,'F8h')
# ---------- F4b R2 vs n ----------
SPC={'random':'#56B4E9','temporal':'#E69F00','grouped':'#009E73','external':'#009E73','not stated':'#999999'}; FMK={'proc':'o','comp':'s','coord':'D','learn':'^'}
p=P[P.type_code=='P'].copy(); p['R2']=pd.to_numeric(p.best_test_R2,errors='coerce'); p['np_']=pd.to_numeric(p.n_points,errors='coerce')
q=p[p.R2.notna()&p.np_.notna()].copy(); q['R2c']=clip(q.R2)
rho,pv=spearmanr(q.np_,q.R2)
f=fig(92,58); a=ax(f,12,3,56,42)
for _,r in q.iterrows():
    a.scatter(r.np_,r.R2c,s=9,marker=FMK.get(r.feature_type,'o'),color=SPC.get(r.strictest_split,'#999'),lw=0,zorder=3,alpha=0.85)
    if r.prospective_test in ('material','conditions'): a.scatter(r.np_,r.R2c,s=40,facecolors='none',edgecolors='k',lw=0.5,zorder=4)
a.set_xscale('log'); a.set_xlabel('Data points, n'); a.set_ylabel('Best reported test R$^2$'); a.set_ylim(0.48,1.01); a.text(0.98,0.04,'R$^2$ < 0.5 drawn at 0.5',transform=a.transAxes,ha='right',fontsize=5.6,color='black')
a.text(0.03,0.04,f'Spearman ρ = {rho:.2f}\np = {pv:.3f}, n = {len(q)}',transform=a.transAxes,ha='left',fontsize=6,linespacing=1.1)
h=[Line2D([],[],ls='',marker='o',mfc=SPC[k_],mec='none',ms=4,label=l) for k_,l in [('random','random split'),('temporal','temporal'),('external','grouped/external'),('not stated','not stated')]]
h+=[Line2D([],[],ls='',marker=FMK[k_],mfc='#777777',mec='none',ms=3.6,label=l) for k_,l in [('proc','process'),('comp','composition'),('coord','coordination'),('learn','learned')]]
h+=[Line2D([],[],ls='',marker='o',mfc='none',mec='k',ms=6,label='prospective test')]
a.legend(handles=h,loc='upper left',ncol=1,fontsize=5.8,handletextpad=0.1,labelspacing=0.35,bbox_to_anchor=(1.01,1.0))
sd(q[['corpus_id','np_','R2','R2c','strictest_split','feature_type','prospective_test']].rename(columns={'np_':'n_points','R2':'best_test_R2','R2c':'R2_plotted'}),'studies')
sd(pd.DataFrame([{'Spearman rho':round(rho,3),'p':round(pv,4),'n':len(q)}]),'correlation')
save(f,'F4b'); print('rho',rho,pv,len(q))
# ---------- F4c Wilson ----------
Np=len(p)
items=[('Random split only',(p.strictest_split=='random').sum(),'#56B4E9'),('Split not stated',(p.strictest_split=='not stated').sum(),'#999999'),('Grouped or external test',p.strictest_split.isin(['grouped','external']).sum(),'#009E73'),('Coordination site named',int(p.site_named.sum()),'#2C5F9E'),
       ('Coordination descriptor',(p.feature_type=='coord').sum(),'#2C5F9E'),('Experimental labels',(p.label_source=='exp').sum(),'#888888'),('New material made',(p.prospective_test=='material').sum(),'#D55E00'),('Code or data linked',(p.code_or_data_link=='yes').sum(),'#888888')]
f=fig(88,58); a=ax(f,34,3,42,42)
for i,(n_,k_,c) in enumerate(items):
    lo,hi_=wilson(k_,Np); y=len(items)-1-i; a.plot([lo*100,hi_*100],[y,y],color=c,lw=1.6,solid_capstyle='round'); a.scatter(k_/Np*100,y,s=22,marker='D',color='white',edgecolors=c,linewidths=1.0,zorder=3)
    a.text(103,y,f'{k_}/{Np}',va='center',fontsize=6.2)
a.axvline(50,color='#BBBBBB',lw=0.5,ls=(0,(2,2)))
a.set_yticks(range(len(items))[::-1]); a.set_yticklabels([i_[0] for i_ in items]); a.tick_params(axis='y',length=0); a.set_xlim(0,100); a.set_xlabel(f'Share of {Np} predictive studies (%), 95% CI'); a.spines['left'].set_visible(False)
sd(pd.DataFrame([{'measure':n_,'count':int(k_),'total':Np,'percent':k_/Np*100,'ci95 low':wilson(k_,Np)[0]*100,'ci95 high':wilson(k_,Np)[1]*100} for n_,k_,c in items]).round(2),'shares with 95% CI')
save(f,'F4c'); print({i_[0]:int(i_[1]) for i_ in items})
# ---------- F4d by year ----------
p['yg']=p.year.clip(lower=2022)
f=fig(92,50); a=ax(f,30,3,50,30); gs=[2022,2023,2024,2025,2026]; ns=[(p.yg==g).sum() for g in gs]
rowsH=[('Random split only',lambda s:(s.strictest_split=='random')),('Split not stated',lambda s:(s.strictest_split=='not stated')),('Grouped or external',lambda s:s.strictest_split.isin(['grouped','external'])),('Site named',lambda s:s.site_named),('Coord. descriptor',lambda s:s.feature_type=='coord'),('New material made',lambda s:s.prospective_test=='material'),('Code or data linked',lambda s:(s.code_or_data_link=='yes'))]
M=np.array([[fn(p[p.yg==g]).mean()*100 for g in gs] for _,fn in rowsH])
cm=mcolors.LinearSegmentedColormap.from_list('b',['#F4F7FB','#9CC3E4','#2C5F9E','#173A66']); _nrm=mcolors.Normalize(0,100); im=mcm.ScalarMappable(norm=_nrm,cmap=cm)
for _i in range(M.shape[0]):
    for _j in range(M.shape[1]): a.add_patch(Rectangle((_j-0.5+0.03,_i-0.5+0.03),0.94,0.94,fc=cm(_nrm(M[_i,_j])),ec='none'))
a.set_ylim(M.shape[0]-0.5,-0.5); a.set_xlim(-0.5,M.shape[1]-0.5)
for i in range(M.shape[0]):
    for j in range(5): a.text(j,i,f'{M[i,j]:.0f}',ha='center',va='center',fontsize=6.2,color='white' if M[i,j]>55 else 'black')
a.set_yticks(range(len(rowsH))); a.set_yticklabels([r[0] for r in rowsH]); a.set_xticks(range(5)); a.set_xticklabels([f"{'≤2022' if g==2022 else g}\n(n = {n_})" for g,n_ in zip(gs,ns)],fontsize=6); a.tick_params(length=0)
for sp in a.spines.values(): sp.set_visible(False)
cb=ax(f,82,3,2,30); cbar=f.colorbar(im,cax=cb); cbar.outline.set_visible(False); cbar.ax.tick_params(labelsize=6,length=1.5); cbar.set_label('% of studies',fontsize=6.3)
sd(pd.DataFrame(M,index=[r_[0] for r_ in rowsH],columns=[f"{'<=2022' if g==2022 else g} (n = {n_})" for g,n_ in zip(gs,ns)]).round(1).rename_axis('measure, % of studies').reset_index(),'shares by year')
save(f,'F4d')
# ---------- F4e R2 by split ----------
f=fig(88,50); a=ax(f,14,3,70,36)
gr=[('Random',['random'],'#56B4E9'),('Not stated',['not stated'],'#999999'),('Temporal',['temporal'],'#E69F00'),('Grouped or\nexternal',['grouped','external'],'#009E73')]
for i,(n_,ks,c) in enumerate(gr):
    v=clip(p[p.strictest_split.isin(ks)].R2.dropna().values); violin(a,v,i,c,width=0.8,rng=rng,s=4)
    a.text(i,1.012,f'n = {len(v)}',ha='center',fontsize=6)
a.set_xticks(range(4)); a.set_xticklabels([g[0] for g in gr],fontsize=6.3); a.set_ylabel('Best test R$^2$ (< 0.5 drawn at 0.5)'); a.set_ylim(0.48,1.04); a.set_xlim(-0.5,3.7); a.tick_params(axis='x',length=0)
sd(p[p.R2.notna()][['corpus_id','strictest_split','R2']].assign(group=lambda x:x.strictest_split.map({'random':'Random','not stated':'Not stated','temporal':'Temporal','grouped':'Grouped or external','external':'Grouped or external'}),R2_plotted=lambda x:np.maximum(x.R2,LOW)).rename(columns={'R2':'best_test_R2'}),'studies')
save(f,'F4e')
for g in gr: print(g[0], np.median(p[p.strictest_split.isin(g[1])].R2.dropna()))
# ---------- FS2 by area group ----------
f=fig(183,56)
for i,gname in enumerate(['Coagulation','Sorption','Catalysis']):
    a=ax(f,12+i*58,6,46,38); s=q[q.grp==gname]
    for _,r in s.iterrows(): a.scatter(r.np_,r.R2c,s=10,color=SPC.get(r.strictest_split,'#999'),lw=0,alpha=0.85)
    a.set_xscale('log'); a.set_xlim(5,3e5); a.set_ylim(0.48,1.01); a.set_xlabel('Data points, n')
    if len(s)>5: rr,pp=spearmanr(s.np_,s.R2); a.text(0.03,0.04,f'ρ = {rr:.2f}, p = {pp:.2f}',transform=a.transAxes,fontsize=6)
    if i==0: a.set_ylabel('Best test R$^2$')
    a.text(0.02,1.04,f'{gname} (n = {len(s)})',transform=a.transAxes,fontsize=7,fontweight='bold')
h=[Line2D([],[],ls='',marker='o',mfc=SPC[k_],mec='none',ms=4,label=l) for k_,l in [('random','random split'),('not stated','not stated'),('temporal','temporal'),('external','grouped or external')]]
f.legend(handles=h,loc='lower right',bbox_to_anchor=(0.99,0.0),ncol=4,fontsize=6.5)
sd(q[q.grp.isin(['Coagulation','Sorption','Catalysis'])][['corpus_id','grp','np_','R2','R2c','strictest_split']].rename(columns={'grp':'area group','np_':'n_points','R2':'best_test_R2','R2c':'R2_plotted'}),'studies')
save(f,'FS2')
# ---------- FS3 sensitivity ----------
subs=[('All',p),('Materials and harvesting',p[p.domain.isin(['Materials','Water harvesting'])]),('Experimental labels',p[p.label_source=='exp']),('No weak venue',p[p.weak_venue=='no']),('Excluding coagulation',p[p.area!='Coagulation']),('2025–26 only',p[p.year>=2025])]
metrics=[('Random split only',lambda s:s.strictest_split=='random'),('Grouped or external',lambda s:s.strictest_split.isin(['grouped','external'])),('Coord. site named',lambda s:s.site_named),('Coord. descriptor',lambda s:s.feature_type=='coord'),('New material made',lambda s:s.prospective_test=='material'),('Code or data linked',lambda s:s.code_or_data_link=='yes')]
cols6=['#2C5F9E','#74ADD1','#E69F00','#009E73','#CC79A7','#888888']
f=fig(183,70); a=ax(f,30,3,110,55)
for i,(mn,fn) in enumerate(metrics):
    for j,(sn,s) in enumerate(subs):
        k_=int(fn(s).sum()); n_=len(s); lo,hi_=wilson(k_,n_); y=len(metrics)-1-i+(2.5-j)*0.13
        a.barh(y,k_/n_*100,0.12,color=cols6[j],lw=0); a.plot([lo*100,hi_*100],[y,y],color='k',lw=0.5)
a.set_yticks(range(len(metrics))[::-1]); a.set_yticklabels([m[0] for m in metrics]); a.tick_params(axis='y',length=0); a.set_xlim(0,100); a.set_xlabel('Share of predictive studies (%)')
a.legend(handles=[Rectangle((0,0),1,1,fc=c) for c in cols6],labels=[f'{sn} ({len(s)})' for sn,s in subs],loc='lower right',bbox_to_anchor=(1.0,0.06),fontsize=6.5,handlelength=1.6)
sd(pd.DataFrame([{'measure':mn,'subset':sn,'count':int(fn(s).sum()),'total':len(s),'percent':fn(s).mean()*100,'ci95 low':wilson(int(fn(s).sum()),len(s))[0]*100,'ci95 high':wilson(int(fn(s).sum()),len(s))[1]*100} for mn,fn in metrics for sn,s in subs]).round(2),'shares by subset')
save(f,'FS3')
# ---------- FS5 milestones ----------
L_=CR[~CR.study.str.contains('A-Lab')]; nb=sum(str(v) not in ('nan','Not reported','Random start only') for v in L_['LLM-free baseline or ablation'])
ms=[('Grouped or external test',p.strictest_split.isin(['grouped','external']).sum(),Np,50),('Coordination descriptor used',(p.feature_type=='coord').sum(),Np,50),('Prospective material test',(p.prospective_test=='material').sum(),Np,30),
    ('Code and data linked',(p.code_or_data_link=='yes').sum(),Np,90),('Baseline or ablation (agents)',nb,len(L_),100)]
f=fig(183,52); a=ax(f,50,4,110,38)
for i,(n_,k_,t,tg) in enumerate(ms):
    y=len(ms)-1-i; a.barh(y,100,0.6,color='#EEF1F5',lw=0); a.barh(y,k_/t*100,0.6,color='#2C5F9E',lw=0); a.text(k_/t*100+1,y,f'{k_}/{t} ({k_/t*100:.0f}%)',va='center',fontsize=6.3)
    a.plot([tg,tg],[y-0.38,y+0.38],color='#D55E00',lw=1.6); a.text(tg,y+0.42,f'target {tg}%',ha='center',va='bottom',fontsize=5.8,color='black')
a.set_yticks(range(len(ms))[::-1]); a.set_yticklabels([m[0] for m in ms]); a.tick_params(axis='y',length=0); a.set_xlim(0,100); a.set_xlabel('Share of studies (%)'); a.set_ylim(-0.5,len(ms)-0.2)
sd(pd.DataFrame([{'milestone':n_,'count':int(k_),'total':int(t),'percent':round(k_/t*100,1),'target percent':tg} for n_,k_,t,tg in ms]),'milestones')
save(f,'FS5')
# ---------- S1 domain bar ----------
f=fig(54,6); a=ax(f,0,0,54,6); a.axis('off'); a.set_xlim(0,len(A)); a.set_ylim(0,1); x=0
for d in ['Materials','Water treatment','Water harvesting']:
    n_=(A.domain==d).sum(); a.add_patch(Rectangle((x,0),n_,1,fc=DOM[d],lw=0)); x+=n_
sd(A.domain.value_counts().reindex(['Materials','Water treatment','Water harvesting']).rename_axis('domain').reset_index(name='audited records'),'records by domain')
save(f,'FS1_bar'); print('S1 dom',A.domain.value_counts().to_dict())
json.dump({'F1a':{k:[v[0],v[1]] for k,v in M1A.items()}},open('fig_counts.json','w'))
