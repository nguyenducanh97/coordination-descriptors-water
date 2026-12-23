exec(open('common.py').read())
import pandas as pd
CR=pd.read_excel('../data/Data_file_2_descriptors_sorbents_credit.xlsx',sheet_name='S8_credit')
# ---- Fig 5b (papers read vs records) ----
f=fig(88,46); a=ax(f,25,6,58,32)
studies=['Nandy 2021','WS24 2024','ChatGPT asst. 2023','L2M3 2025','Jiang 2026','LitMOF 2026']
papers=[4000,np.nan,228,39476,3030,36000]; recs=[5000,911,26257,20000,3276,120000]
y=np.arange(len(studies))[::-1]
a.barh(y+0.19,papers,height=0.36,color='#A6A6A6',lw=0,label='papers read'); a.barh(y-0.19,recs,height=0.36,color='#2C5F9E',lw=0,label='records obtained')
a.set_xscale('log'); a.set_xlim(100,3e5); a.set_yticks(y); a.set_yticklabels(studies); a.tick_params(axis='y',length=0)
a.set_xticks([1e2,1e3,1e4,1e5]); a.set_xticklabels(['10$^2$','10$^3$','10$^4$','10$^5$']); a.set_xlabel('Count (log scale)')
a.text(115,y[1]+0.19,'n.r.',va='center',fontsize=6,color='#666666')
a.legend(loc='lower left',bbox_to_anchor=(0,1.0),ncol=2,fontsize=6.5,handlelength=0.9,borderaxespad=0.1,columnspacing=1)
sd(pd.DataFrame({'study':studies,'papers read':papers,'records obtained':recs}),'extraction scale')
save(f,'F5b')
# ---- Fig 6 b-d ----
cols=['Target set by','Literature and planning','Next experiment or design chosen by','Execution','Interpretation']
def cat(v):
    v=str(v)
    if v in ('nan','Not reported'): return 'nr'
    if 'ptimiser' in v or 'Random' in v or 'Active learning' in v: return 'opt'
    if v.startswith('LLM') and ('human' in v.lower()): return 'llmh'
    if v.startswith('LLM'): return 'llm'
    if v.startswith('Human') and 'robot' in v.lower(): return 'robot'
    if v.startswith('Human'): return 'human'
    return 'robot'
ACOL={'llm':'#9C8AC9','llmh':'#CDB6E2','opt':'#F5C77E','human':'#9FD8C2','robot':'#D9D9D9','nr':'#FFFFFF'}
ANAM={'llm':'LLM','llmh':'LLM with human input','opt':'Optimiser or random','human':'Human','robot':'Robot, simulation or other model','nr':'not reported'}
short={'GPT-4 Reticular Chemist':'GPT-4 Reticular Chemist','Fine-tuned GPT linker design (LAMOFs)':'Fine-tuned GPT linkers','ChatGPT Research Group':'ChatGPT Research Group','MOFsyn Agent':'MOFsyn Agent',
 'ChemAgents robotic chemist':'ChemAgents','LLM-RDF':'LLM-RDF','Coscientist':'Coscientist','ChemCrow':'ChemCrow','Evaporator design loop':'Evaporator design loop','Adsorb-Agent':'Adsorb-Agent (simulation)',
 'A-Lab (no LLM, reference)':'A-Lab (no LLM, reference)','ECOMATS multi-agent (Nature Water)':'ECOMATS (Nat. Water)','Agentic MOF discovery (Nat. Comput. Sci.)':'Agentic MOF discovery','LFAST COF synthesis (JACS)':'LFAST COF platform','Agent-guided NiM-MOF OER (ACS Catal.)':'Agent-guided NiM-MOF',
 'Knowledge-guided MOF photocatalyst loop (JACS)':'Knowledge-guided MOF loop','Reasoning multi-agent SAC design (ACS Cent. Sci.)':'Reasoning SAC agents (simulation)'}
order=[r for r in CR.index if 'A-Lab' not in CR.loc[r,'study']]; order=sorted(order,key=lambda r:(CR.loc[r,'year'],r))+[r for r in CR.index if 'A-Lab' in CR.loc[r,'study']]
def baseline(v): v=str(v); return v not in ('nan','Not reported','Random start only')
f=fig(118,94); a=ax(f,40,13,74,80); n=len(order); a.set_xlim(0,7); a.set_ylim(0,n); a.axis('off')
for i,r in enumerate(order):
    y=n-1-i; row=CR.loc[r]
    for j,cn in enumerate(cols):
        k=cat(row[cn]); a.add_patch(Rectangle((j+0.04,y+0.06),0.92,0.88,fc=ACOL[k],ec='#BBBBBB' if k=='nr' else 'none',lw=0.4))
        if k=='nr': a.text(j+0.5,y+0.5,'n.r.',ha='center',va='center',fontsize=5.6,color='#666666')
    b=baseline(row['LLM-free baseline or ablation']); a.scatter(5.5,y+0.5,s=20,color='#222222' if b else 'white',edgecolors='#222222',linewidths=0.6,zorder=3)
    cm=str(row['Coordination material']); fc='#009E73' if cm.startswith('Yes') else ('#9FD8C2' if cm.startswith('Partly') else 'white'); a.scatter(6.5,y+0.5,s=20,color=fc,edgecolors='#009E73',linewidths=0.6,zorder=3)
    nm=short.get(row['study'],row['study']); a.text(-0.1,y+0.5,f"{nm}",ha='right',va='center',fontsize=6.0,style='italic' if 'A-Lab' in nm else 'normal')
    a.text(7.08,y+0.5,"'"+str(int(row['year']))[2:],ha='left',va='center',fontsize=5.8,color='#666666')
a.plot([-3.2,7],[1,1],color='#555555',lw=0.6,ls=(0,(2,1.5)),clip_on=False)
for j,t in enumerate(['Target','Plan','Next\nchoice','Make','Inter-\npret','Base-\nline','Coord.\ncpd.']): a.text(j+0.5,n+0.15,t,ha='center',va='bottom',fontsize=6.2,linespacing=0.95)
la=ax(f,1,0.5,116,5); la.axis('off'); la.set_xlim(0,116); la.set_ylim(0,1)
x=6
for k in ['llm','llmh','opt','human','robot']:
    la.add_patch(Rectangle((x,0.25),3.2,0.5,fc=ACOL[k],lw=0)); la.text(x+4,0.5,ANAM[k],va='center',fontsize=6.2); x+=7.2+len(ANAM[k])*1.12
sd(pd.DataFrame([{'study':short.get(CR.loc[r,'study'],CR.loc[r,'study']),'year':int(CR.loc[r,'year']),**{c_:ANAM[cat(CR.loc[r,c_])] for c_ in cols},'LLM-free baseline or ablation':('yes' if baseline(CR.loc[r,'LLM-free baseline or ablation']) else 'no'),'coordination material':str(CR.loc[r,'Coordination material'])} for r in order]),'credit matrix')
save(f,'F6b')
L=CR[~CR.study.str.contains('A-Lab')]
f=fig(60,40); a=ax(f,2,2,30,30)
dc=L.decisive.replace({'Optimiser + human':'Optimiser'}).value_counts(); kk=['LLM','Optimiser','Human']; cc=['#9C8AC9','#F5C77E','#9FD8C2']
a.pie([dc.get(k,0) for k in kk],colors=cc,startangle=90,counterclock=False,wedgeprops=dict(width=0.36,lw=0.8,edgecolor='white')); a.set_aspect('equal')
a.text(0,0.1,str(len(L)),ha='center',va='center',fontsize=9,fontweight='bold'); a.text(0,-0.22,'studies',ha='center',va='center',fontsize=6)
b=ax(f,34,6,26,24); b.axis('off'); b.set_xlim(0,1); b.set_ylim(0,1)
for i,(k,c) in enumerate(zip(kk,cc)):
    y=0.9-i*0.3; b.add_patch(Rectangle((0,y-0.07),0.12,0.14,fc=c,lw=0)); b.text(0.18,y,f'{k}  {dc.get(k,0)}',va='center',fontsize=6.5)
sd(pd.DataFrame({'decisive actor':kk,'studies':[int(dc.get(k,0)) for k in kk]}),'decisive actor')
save(f,'F6c'); print('decisive',dc.to_dict())
f=fig(60,50); a=ax(f,11,5,36,33,projection='polar')
st=cols; sn=['Target','Plan','Next\nchoice','Make','Interpret']
groups=[('LLM involved',lambda k:k in ('llm','llmh'),'#6A51A3'),('Human involved',lambda k:k in ('human','llmh'),'#2E9C77'),('Machine',lambda k:k in ('opt','robot'),'#E69F00')]
ang=np.linspace(0,2*np.pi,len(st),endpoint=False); angc=np.r_[ang,ang[0]]
shares={}
for lab_,fn,c in groups:
    v=[np.mean([fn(cat(x)) for x in L[col]])*100 for col in st]; shares[lab_]=[round(x) for x in v]; v=np.r_[v,v[0]]
    a.plot(angc,v,color=c,lw=1.0); a.fill(angc,v,color=c,alpha=0.12)
a.set_xticks(ang); a.set_xticklabels(sn,fontsize=6.2); a.set_ylim(0,100); a.set_yticks([50,100]); a.set_yticklabels(['50%','100%'],fontsize=5.6); a.set_theta_offset(np.pi/2); a.set_theta_direction(-1)
a.spines['polar'].set_linewidth(0.5); a.grid(lw=0.4,color='#CCCCCC'); a.tick_params(pad=0)
la=ax(f,1,44,58,5); la.axis('off'); la.set_xlim(0,58); la.set_ylim(0,1)
for i,(lab_,c) in enumerate(zip(['LLM','Human','Optimiser, robot or model'],['#6A51A3','#2E9C77','#E69F00'])): x0=[0,12,27][i]; la.plot([x0,x0+3],[0.5,0.5],color=c,lw=1.5); la.text(x0+4,0.5,lab_,fontsize=6,va='center')
sd(pd.DataFrame([{'stage':c_.replace(chr(10),' '),**{g_[0]:shares[g_[0]][i_] for g_ in groups}} for i_,c_ in enumerate(st)]),'share of studies (%)')
save(f,'F6d'); print(shares)
print('baseline',sum(baseline(v) for v in L['LLM-free baseline or ablation']),len(L))
for col in cols: print(col, L[col].map(cat).value_counts().to_dict())
