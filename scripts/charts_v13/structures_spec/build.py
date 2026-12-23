"""Idealised Al(III) hydrolysis species for the speciation schematic (Fig. 12a): bond lengths Al-O 1.90 (octahedral), 1.77 (tetrahedral), O-H 0.96 A.
The gibbsite-type layer is an ideal dioctahedral Al(OH)3 sheet (Al-Al 2.9 A), the building unit of the hydroxide floc."""
import numpy as np
def wr(fn,at,title):
    open(fn,'w').write('%d\n%s\n'%(len(at),title)+''.join('%s %.4f %.4f %.4f\n'%(e,*p) for e,p in at))
def hs(o,out,n=2,ang=52):
    out=out/np.linalg.norm(out); t=np.cross(out,[0.3,0.5,0.8]); t/=np.linalg.norm(t); u=np.cross(out,t)
    if n==1: return [('H',o+0.96*out)]
    a=np.radians(ang); return [('H',o+0.96*(np.cos(a)*out+np.sin(a)*t)),('H',o+0.96*(np.cos(a)*out-np.sin(a)*t))]
# 1 hexaaqua
d=1.90; V=[np.array(v,float) for v in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]]
at=[('Al',np.zeros(3))]
for v in V: o=d*v; at+=[('O',o)]+hs(o,v)
wr('al_aqua.xyz',at,'Al(H2O)6')
# 2 dimer Al2(OH)2(H2O)8, edge sharing along y, Al-Al 2.90
h=1.45; A1=np.array([-h,0,0]); A2=np.array([h,0,0]); at=[('Al',A1),('Al',A2)]
yb=np.sqrt(d**2-h**2)
for s in (1,-1):
    o=np.array([0,s*yb,0]); at+=[('O',o)]+hs(o,np.array([0,s,0]),n=1)
for A,sx in ((A1,-1),(A2,1)):
    # remaining 4 ligands: trans to bridges approx: -x direction and +-z
    for v in [np.array([sx*h,yb,0])/d,np.array([sx*h,-yb,0])/d,np.array([0,0,1.0]),np.array([0,0,-1.0])]:
        o=A+d*v; at+=[('O',o)]+hs(o,v)
    # 4th: average of trans positions -> use direction (sx*0.5, 0, 0) combos: place along x,+-y is bridge; add second terminal at sx with small y? keep 3 terminal + 1 more along x tilted
wr('al_dimer.xyz',at,'Al2(OH)2(H2O)n')
# 3 gibbsite-type layer
a=2.90; z=1.0; r=np.linspace(-4,4,9)
a1=np.array([a,0,0]); a2=np.array([a/2,a*np.sqrt(3)/2,0])
Al=[];O=[]
for i in range(-6,7):
    for j in range(-6,7):
        P=i*a1+j*a2
        if (i-j)%3!=0: Al.append(P)     # dioctahedral: 2/3 of sites
        O.append(P+(a1+a2)/3+[0,0,z]); O.append(P+2*(a1+a2)/3+[0,0,-z])
Al=[p for p in Al if np.linalg.norm(p[:2])<6.3]
keep=[o for o in O if min(np.linalg.norm(o-p) for p in Al)<2.1]
at=[('Al',p) for p in Al]
for o in keep: at+=[('O',o),('H',o+[0,0,0.96*np.sign(o[2])])]
wr('al_sheet.xyz',at,'gibbsite-type Al(OH)3 layer')
for p in Al: print('Al-O', sorted(round(np.linalg.norm(o-p),2) for o in keep)[:6])
# 4 aluminate
T=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)],float)/np.sqrt(3); at=[('Al',np.zeros(3))]
for v in T: o=1.77*v; at+=[('O',o)]+hs(o,v,n=1)
wr('al_oh4.xyz',at,'Al(OH)4-')
