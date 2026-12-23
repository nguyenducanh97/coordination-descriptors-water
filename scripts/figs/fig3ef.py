"""Fig. 2e (schematic: hydroxide attack at the metal vs proton attack at the donor; VESTA renders) and Fig. 2f (pH window, Leus et al. 2016; Data file 2 sheet pH_window_Leus2016)."""
exec(open('common.py').read())
import pandas as pd, matplotlib.image as mpimg, matplotlib.colors as mcol
from matplotlib.patches import FancyArrowPatch
REN='../structures/renders/'
CA,CC='#009E73','#0072B2'
# ---------- 3e ----------
f=fig(92,33); a=ax(f,0,0,92,33); a.set_xlim(0,92); a.set_ylim(0,33); a.axis('off')
def img(name,x,y,w):
    im=mpimg.imread(REN+name); h=w*im.shape[0]/im.shape[1]; a.imshow(im,extent=(x,x+w,y,y+h),zorder=2); return h
def arrow(p0,p1,rad=0.0,lw=0.7,col='#262626',st='-|>'):
    a.add_patch(FancyArrowPatch(p0,p1,connectionstyle=f'arc3,rad={rad}',arrowstyle=st,mutation_scale=6,lw=lw,color=col,zorder=4))
# row 1: carboxylate at a high-valent node; OH- attacks the metal
a.add_patch(Rectangle((0,17.2),92,15.6,fc='#EEF4FA',ec='none',zorder=0))
a.add_patch(Rectangle((0,0.2),92,15.6,fc='#EAF6F1',ec='none',zorder=0))
h=img('oo_chelate.png',6,20.2,16)          # Zr at left (~x 6-11), C-H at right
a.text(2.0,30.6,'OH$^{-}$',fontsize=6.5,ha='left',va='center')
arrow((4.8,29.4),(8.3,25.6),rad=0.35)
a.text(13.5,18.4,'M–O$_2$CR',fontsize=6,ha='center',va='center')
arrow((25,24.8),(32,24.8))
a.text(28.5,26.5,'high pH',fontsize=5.8,ha='center')
a.text(33.5,24.8,'M–OH + RCO$_2^{-}$',fontsize=6.5,ha='left',va='center')
a.text(58.5,28.6,'Carboxylate, pK$_a$ ≈ 4',fontsize=6.2,ha='left',va='center',fontweight='bold')
a.text(58.5,24.8,'weak base: OH$^{-}$ displaces it',fontsize=5.8,ha='left',va='center')
a.text(58.5,21.6,'by attacking the metal',fontsize=5.8,ha='left',va='center')
# row 2: azolate at a divalent node; H+ attacks the donor N
h=img('n_imidazolate.png',3,2.0,19)        # Zn at right (green), N next to it
a.text(23.6,13.4,'H$_3$O$^{+}$',fontsize=6.5,ha='center',va='center')
arrow((22.6,12.2),(17.4,7.3),rad=-0.3)
a.text(12.5,1.4,'M–N(azolate)',fontsize=6,ha='center',va='center')
arrow((26,7.8),(32,7.8))
a.text(29,9.5,'low pH',fontsize=5.8,ha='center')
a.text(33.5,7.8,'M–OH$_2$ + H–azole',fontsize=6.5,ha='left',va='center')
a.text(58.5,11.6,'Azolate, pK$_a$ ≈ 14',fontsize=6.2,ha='left',va='center',fontweight='bold')
a.text(58.5,7.8,'strong base: holds against OH$^{-}$,',fontsize=5.8,ha='left',va='center')
a.text(58.5,4.6,'but acid protonates the donor',fontsize=5.8,ha='left',va='center')
save(f,'F3e')
# ---------- 3f ----------
W=pd.read_excel('../data/Data_file_2_descriptors_sorbents_credit.xlsx',sheet_name='pH_window_Leus2016',nrows=8)
order=['MIL-101(Cr)','UiO-66','NH2-UiO-66','UiO-67','MIL-53(Al)','NH2-MIL-101(Al)','Cu-BTC','ZIF-8']
W=W.set_index('framework').loc[order]
C=['3d_pH0','3d_pH4','3d_pH12','3d_water','3d_steam5h','2mo_pH0','2mo_pH4','2mo_pH12','2mo_water']
CL=['pH 0','pH 4','pH 12','H$_2$O','steam','pH 0','pH 4','pH 12','H$_2$O']
lab={'MIL-101(Cr)':'MIL-101(Cr)','UiO-66':'UiO-66 (Zr)','NH2-UiO-66':'NH$_2$-UiO-66 (Zr)','UiO-67':'UiO-67 (Zr)','MIL-53(Al)':'MIL-53(Al)','NH2-MIL-101(Al)':'NH$_2$-MIL-101(Al)','Cu-BTC':'Cu-BTC','ZIF-8':'ZIF-8 (Zn)'}
cmap=mcol.LinearSegmentedColormap.from_list('ret',['#FFFFFF','#9EC5E8','#4F8BC9'])
f=fig(88,33); a=ax(f,25,7.0,61,24.5)
rows=[]
for i,fw in enumerate(order):
    for j,c in enumerate(C):
        v=W.loc[fw,c]; P=float(W.loc[fw,'pristine'])
        if isinstance(v,str):
            a.add_patch(Rectangle((j,i),1,1,fc='#D9D9D9',ec='white',lw=0.6)); a.text(j+0.5,i+0.5,'D',fontsize=5.2,ha='center',va='center'); rows.append(dict(framework=fw,condition=c,retention_pct=None,note='dissolved'))
        else:
            r=100*float(v)/P; rows.append(dict(framework=fw,condition=c,retention_pct=round(r,1),note=''))
            a.add_patch(Rectangle((j,i),1,1,fc=cmap(min(r,100)/100),ec='white',lw=0.6))
            a.text(j+0.5,i+0.5,('>100' if r>100.5 else '%d'%round(r)),fontsize=5.0,ha='center',va='center')
a.set_xlim(0,len(C)); a.set_ylim(len(order),0)
a.set_yticks([i+0.5 for i in range(len(order))]); a.set_yticklabels([lab[o] for o in order],fontsize=5.8)
a.set_xticks([j+0.5 for j in range(len(C))]); a.set_xticklabels(CL,fontsize=5.6); a.xaxis.tick_top()
for s in a.spines.values(): s.set_visible(False)
a.tick_params(axis='x',length=0,pad=1.2); a.tick_params(axis='y',length=0,pad=4.5)
a.axvline(5,color='#262626',lw=0.7)
a.text(2.5,-1.55,'3 days',fontsize=5.8,ha='center',va='bottom'); a.text(7.0,-1.55,'2 months',fontsize=5.8,ha='center',va='bottom')
for i,fw in enumerate(order):
    a.add_patch(Rectangle((-0.2,i+0.08),0.14,0.84,fc=(CA if fw=='ZIF-8' else CC),ec='none',clip_on=False))
a.text(4.5,len(order)+0.55,'Surface area retained (% of pristine); D, dissolved',fontsize=5.6,ha='center',va='top')
sd(pd.DataFrame(rows),'surface area retained')
save(f,'F3f')
