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

CR=pd.read_excel('../data/Data_file_2_descriptors_sorbents_credit.xlsx',sheet_name='S8_credit'); p=P[P.type_code=='P'].copy(); Np=len(p)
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
