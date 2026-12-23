"""Fig. 4d (saved as F5d_lamof; the scripts use the pre-renumbering prefix F5 for Fig. 4): what the fine-tuned GPT-3.5 linker loop produced (Zheng et al., JACS 2023, ref. [146]).
Isotherm step (% RH) and water uptake at 25 C for LAMOF-1 to -10 (Table 1 of [146]); colour = five-membered ring of the
linker, marker = Al-rod SBU (Figure 1 of [146]); two-linker (MTV) frameworks are open and joined to their parents.
Right: 2D skeletal formulae of the linker cores. Data: ../data/lamof_zheng2023.csv"""
exec(open('common.py').read())
import pandas as pd
d=pd.read_csv('../data/lamof_zheng2023.csv')
RC={'pyrazole':'#0072B2','thiophene':'#E69F00','furan':'#D55E00','thiazole':'#009E73','none':'#CC79A7'}
MK={'cis':'o','cis-trans':'^','trans':'s'}
f=fig(90,43)
a=ax(f,10.5,1.5,43,34)
a.axvspan(5,30,color='#EEF4FA',zorder=0,lw=0)
a.text(6.0,0.676,'arid window\nstep < 30% RH',fontsize=5.8,va='top',ha='left',linespacing=1.1)
num=lambda s:int(s.split('-')[1])
P={num(r.framework):r for r in d.itertuples()}
for r in d.itertuples():
    if isinstance(r.mtv_parents,str):
        for p in r.mtv_parents.split(';'):
            q=P[num(p)]; a.plot([r.step_RH_pct,q.step_RH_pct],[r.uptake_gg,q.uptake_gg],color='#A6A6A6',lw=0.5,ls=(0,(2,1.2)),zorder=1)
OFF={1:(1.5,0.010),2:(1.4,-0.012),3:(1.4,-0.012),4:(1.4,0.008),5:(1.4,-0.010),6:(1.4,-0.012),7:(-1.6,-0.016),8:(1.4,0.009),9:(-1.6,0.011),10:(1.4,-0.012)}
for r in d.itertuples():
    n=num(r.framework); mtv=isinstance(r.mtv_parents,str)
    c=RC.get(r.ring,'#FFFFFF')
    a.scatter(r.step_RH_pct,r.uptake_gg,s=26 if MK[r.sbu]!='s' else 22,marker=MK[r.sbu],fc='white' if mtv else c,ec=DK if mtv else c,lw=0.7,zorder=3)
    dx,dy=OFF[n]; a.text(r.step_RH_pct+dx,r.uptake_gg+dy,str(n),fontsize=6,ha='left' if dx>0 else 'right',va='center',zorder=4)
a.set_xlim(5,57); a.set_ylim(0.39,0.68)
a.set_xticks([10,20,30,40,50]); a.set_yticks([0.40,0.45,0.50,0.55,0.60,0.65])
a.set_xlabel('Isotherm step (% RH)'); a.set_ylabel('Water uptake (g g$^{-1}$)')
# ---------- linker key: 2D skeletal cores ----------
k=ax(f,57.5,0,32.5,43); k.set_xlim(0,32.5); k.set_ylim(0,43); k.axis('off'); k.set_aspect('equal')
R=1.9
def ring(cx,cy,het,subs,col,rot=0):
    ang=[np.deg2rad(270+rot+72*i) for i in range(5)]
    V=[(cx+R*np.cos(t),cy+R*np.sin(t)) for t in ang]
    for i in range(5):
        p,q=V[i],V[(i+1)%5]
        def trim(P,Q,i0):
            return (P[0]+(Q[0]-P[0])*0.22,P[1]+(Q[1]-P[1])*0.22) if i0 in het else P
        a0=trim(p,q,i); b0=trim(q,p,(i+1)%5)
        k.plot([a0[0],b0[0]],[a0[1],b0[1]],color=DK,lw=0.6,solid_capstyle='round')
    for i,lab in het.items():
        k.add_patch(Circle(V[i],0.95,fc=col,ec='none',alpha=0.45,zorder=1))
        k.text(V[i][0],V[i][1],lab[0],fontsize=5.8,ha='center',va='center',color='#000000',fontweight='bold',zorder=3)
        if len(lab)>1: k.text(V[i][0]+0.62*np.cos(ang[i]),V[i][1]+0.62*np.sin(ang[i])-0.95,lab[1:],fontsize=5,ha='center',va='center',zorder=3)
    for i in subs:
        t=ang[i]; x0,y0=V[i]; x1,y1=x0+1.5*np.cos(t),y0+1.5*np.sin(t)
        k.plot([x0,x1],[y0,y1],color=DK,lw=0.6,solid_capstyle='round')
rows=[('pyrazole','1, 8',{0:'NH',1:'N'},[4,2],-36),
      ('thiophene','2, 3, 8–10',{0:'S'},[1,4],0),
      ('furan','4, 5, 10',{0:'O'},[1,4],0),
      ('thiazole','6, 9',{0:'S',2:'N'},[1,4],0)]
y=39.6
for name,ids,het,subs,rot in rows:
    ring(5.0,y,het,subs,RC[name],rot); k.text(10.6,y+0.9,name,fontsize=6.2,va='center',fontweight='bold',color='#000000')
    k.add_patch(Rectangle((9.6,y+0.2),0.7,1.4,fc=RC[name],ec='none'))
    k.text(10.6,y-1.3,'LAMOF-'+ids,fontsize=5.6,va='center'); y-=7.3
# muconate: zigzag chain
xs=np.linspace(1.4,8.6,6); ys=[y+0.6*(-1)**i for i in range(6)]
k.plot(xs,ys,color=DK,lw=0.6); 
for i in (1,3): k.plot([xs[i]+0.15,xs[i+1]+0.15],[ys[i]+0.45,ys[i+1]+0.45],color=DK,lw=0.6)
k.text(10.6,y+0.9,'no ring',fontsize=6.2,va='center',fontweight='bold'); k.add_patch(Rectangle((9.6,y+0.2),0.7,1.4,fc=RC['none'],ec='none'))
k.text(10.6,y-1.3,'LAMOF-7 (muconate)',fontsize=5.6,va='center')
yk=3.4; k.text(0.6,yk+3.1,'Al-rod SBU',fontsize=5.8,va='center')
xk=0.9
for lab,m in [('cis','o'),('cis–trans','^'),('trans','s'),('two linkers','O')]:
    k.scatter(xk,yk,marker='o' if m=='O' else m,s=12,fc='white' if m=='O' else '#7F7F7F',ec=DK if m=='O' else '#7F7F7F',lw=0.6,clip_on=False)
    k.text(xk+0.9,yk,lab,fontsize=5.6,va='center',style='italic' if lab in('cis','trans') else 'normal')
    xk+= {'cis':4.8,'cis–trans':11.2,'trans':5.6}.get(lab,0)
    if lab=='trans': xk=0.9; yk-=2.6
sd(d[['framework','linker','ring','substitution','sbu','mtv_parents','step_RH_pct','uptake_gg','bet_m2g','pore_volume_cm3g']].assign(source='Zheng et al., J. Am. Chem. Soc. 145 (2023) 28284, Table 1 and Figure 1'),'d')
save(f,'F5d_lamof')  # old-numbering prefix F5 = Fig. 4 (F4d is Fig. 3d)
