exec(open('common.py').read())
import pandas as pd, sys, os
sys.path.insert(0, os.path.abspath("..")); sys.path.insert(0, os.path.abspath("."))
from load_audit import load_audit
import json
A=load_audit('../data/Data_file_1_evidence_audit.xlsx'); P=A[A.type_code=='P']
areas=P.area.value_counts(); areas=areas[areas>=5]
cols=[('Random split\nonly',lambda S:S.strictest_split=='random'),('Split not\nstated',lambda S:S.strictest_split=='not stated'),('Temporal\nhold-out',lambda S:S.strictest_split=='temporal'),
      ('Grouped or\nexternal',lambda S:S.strictest_split.isin(['grouped','external'])),('Metal site\nnamed',lambda S:S['site_named (derived)']=='yes'),
      ('Coord.\ndescriptor',lambda S:S.feature_type=='coord'),('New material\nmade',lambda S:S.prospective_test=='material'),('Code or\ndata linked',lambda S:S.code_or_data_link=='yes')]
M=np.array([[fn(P[P.area==a]).mean()*100 for _,fn in cols] for a in areas.index]); K=np.array([[fn(P[P.area==a]).sum() for _,fn in cols] for a in areas.index])
allrow=np.array([[fn(P).mean()*100 for _,fn in cols]]); allk=np.array([[fn(P).sum() for _,fn in cols]])
M=np.vstack([M,allrow]); K=np.vstack([K,allk]); labels=[f'{a} ({n})' for a,n in areas.items()]+[f'All predictive ({len(P)})']
f=fig(183,92); a=ax(f,44,12,124,76)
from matplotlib.colors import LinearSegmentedColormap
cm=LinearSegmentedColormap.from_list('b',['#FFFFFF','#C9D9EC','#2C5F9E'])
a.imshow(M,cmap=cm,vmin=0,vmax=100,aspect='auto')
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        a.text(j,i,f'{M[i,j]:.0f}',ha='center',va='center',fontsize=6.2,color='white' if M[i,j]>62 else 'black')
a.set_xticks(range(len(cols))); a.set_xticklabels([c[0] for c in cols],fontsize=6.2,linespacing=0.95); a.xaxis.tick_top()
a.set_yticks(range(len(labels))); a.set_yticklabels(labels,fontsize=6.4); a.tick_params(length=0)
for s in a.spines.values(): s.set_visible(False)
a.axhline(len(labels)-1.5,color='#262626',lw=0.7)
ca=ax(f,171,12,3,40); cb=f.colorbar(a.images[0],cax=ca); cb.set_label('% of studies in the area',fontsize=6.2); cb.ax.tick_params(labelsize=6,length=1.5); cb.outline.set_linewidth(0.4)
sd(pd.DataFrame(M.round(1),index=labels,columns=[c[0].replace(chr(10),' ') for c in cols]).rename_axis('application area, % of studies').reset_index(),'percent')
sd(pd.DataFrame(K,index=labels,columns=[c[0].replace(chr(10),' ') for c in cols]).rename_axis('application area, studies').reset_index(),'counts')
save(f,'FS6')
json.dump({'areas':labels,'M':M.round(1).tolist(),'K':K.tolist()},open('fs6.json','w'))
print(labels)
