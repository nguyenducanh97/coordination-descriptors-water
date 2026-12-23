# Generic VESTA scene styler. usage: mkvesta2.py raw.vesta out.vesta key=val ...
#  col=El:r,g,b;El:r,g,b   rad=El:r;El:r   bound=x0,x1,y0,y1,z0,z1
#  bonds=A-B:dmax:poly:boundmode:r,g,b|...   rx= ry= rz= zoom= model=2 br=0.2 palpha=255 cellw=0 spec=40
import sys, re, math
src, out = sys.argv[1], sys.argv[2]
o = dict(a.split('=',1) for a in sys.argv[3:])
L = open(src, encoding='latin-1').read().splitlines()
def find(name): return next(k for k,l in enumerate(L) if l.split()[:1]==[name])
col = {k:tuple(int(v) for v in c.split(',')) for k,c in (p.split(':') for p in o.get('col','').split(';') if p)}
rad = {k:float(v) for k,v in (p.split(':') for p in o.get('rad','').split(';') if p)}
# label -> element from STRUC
i = find('STRUC'); j=i+1; lab2el={}
while not L[j].strip().startswith('0 0 0'):
    f=L[j].split(); lab2el[f[2]]=f[1]; j+=2
def recol(name, labcol):
    i=find(name); j=i+1
    while not re.match(r'^\s*0 0', L[j]):
        f=L[j].split(); lab=f[1]; el=lab2el.get(lab, re.match(r'[A-Z][a-z]?',lab).group(0))
        if el in col or el in rad:
            c=col.get(el,(int(f[3]),int(f[4]),int(f[5]))); r=rad.get(el,float(f[2]))
            tail=' 255  0' if name=='SITET' else ' 255'
            L[j]='%3d %10s  %.4f %3d %3d %3d %3d %3d %3d%s'%(int(f[0]),lab,r,*c,*c,tail)
        j+=1
recol('SITET',1); recol('ATOMT',1)
b=[float(v) for v in o.get('bound','0,1,0,1,0,1').split(',')]
i=find('BOUND'); L[i+1]='  %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f'%tuple(b)
br=float(o.get('br',0.2))
i=find('SBOND'); j=i+1
while not L[j].strip().startswith('0 0'): j+=1
new=[]
for n,spec in enumerate([s for s in o.get('bonds','').split('|') if s],1):
    pr,dmax,poly,bm,rgb=spec.split(':'); A,B=pr.split('-'); r,g,bb=rgb.split(',')
    new.append('%3d %5s %5s    0.00000 %10.5f  0  %s  %s  0  1  %.3f  2.000 %s %s %s'%(n,A,B,float(dmax),bm,poly,br,r,g,bb))
L[i+1:j]=new
def setl(key,val):
    k=next(k for k,l in enumerate(L) if l.startswith(key)); L[k]=val
setl('MODEL','MODEL   %s  1  0'%o.get('model','2'))
setl('DPTHQ','DPTHQ 0 -0.5000  3.5000')
k=L.index('POLYP'); L[k+1]=' %s 1  1.000 %s'%(o.get('palpha','255'), o.get('pedge','90 90 90'))
k=L.index('UCOLP'); L[k+1]='   0   0  0.000 255 255 255'
k=L.index('BONDP'); L[k+1]='  %s  16  %.3f  2.000 127 127 127'%(o.get('bcol','1'),br)
spec=int(o.get('spec',40))
k=L.index('POLYM'); L[k+1]=' %3d %3d %3d 255'%(spec,spec,spec); L[k+2]='  20.000'
k=L.index('ATOMM'); L[k+1]=' %3d %3d %3d 255'%(spec,spec,spec)
k=L.index('LIGHT0 1'); L[k+7]='  60  60  60 255'; L[k+8]=' 205 205 205 255'; L[k+9]=' %3d %3d %3d 255'%(spec,spec,spec)
ax,ay,az=(math.radians(float(o.get(q,0))) for q in ('rx','ry','rz'))
def mm(A,B): return [[sum(A[r][t]*B[t][c] for t in range(3)) for c in range(3)] for r in range(3)]
Rx=[[1,0,0],[0,math.cos(ax),-math.sin(ax)],[0,math.sin(ax),math.cos(ax)]]
Ry=[[math.cos(ay),0,math.sin(ay)],[0,1,0],[-math.sin(ay),0,math.cos(ay)]]
Rz=[[math.cos(az),-math.sin(az),0],[math.sin(az),math.cos(az),0],[0,0,1]]
R=mm(Rx,mm(Ry,Rz)); k=L.index('SCENE')
for r in range(3): L[k+1+r]=' %9.6f %9.6f %9.6f  0.000000'%tuple(R[r])
L[k+7]='  %.3f'%float(o.get('zoom',1.0))
open(out,'w',encoding='latin-1',newline='').write('\r\n'.join(L)+'\r\n')
print('ok',out, lab2el)
