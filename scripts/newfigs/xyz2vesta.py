"""Write a VESTA scene (P1 box) from an XYZ fragment, using template.vesta for all display sections."""
import sys, numpy as np, re
from ase.io import read
COL={'H':(242,242,242),'C':(90,90,90),'N':(48,80,180),'O':(215,48,31),'Al':(242,177,52),'Zr':(43,123,186),'Zn':(53,151,143),'Ni':(80,190,90),'Cu':(224,130,20)}
RAD={'H':0.595,'C':0.91,'N':0.95,'O':1.085,'Al':1.61,'Zr':1.785,'Zn':1.53,'Ni':1.49,'Cu':1.45}
def main(xyz,out,title):
    a=read(xyz); P=a.positions; s=a.get_chemical_symbols()
    lo=P.min(0)-1.5; L=(P.max(0)-lo+1.5).max(); f=(P-lo)/L
    T=open('template.vesta',encoding='latin-1').read().replace('\r\n','\n').split('\n')
    def idx(name): return next(k for k,l in enumerate(T) if l.split()[:1]==[name])
    def block(name,new,endpat):
        i=idx(name); j=i+1
        while not re.match(endpat,T[j]): j+=1
        T[i+1:j]=new
    T[idx('TITLE')+1]=title
    i=idx('CELLP'); T[i+1]='  %.6f  %.6f  %.6f  90.000000  90.000000  90.000000'%(L,L,L)
    st=[]
    for k,(el,(x,y,z)) in enumerate(zip(s,f),1):
        st.append('%3d %-2s %10s  1.0000   %.6f   %.6f   %.6f    1a       1'%(k,el,el+str(k),x,y,z))
        st.append('                            0.000000   0.000000   0.000000  0.00')
    block('STRUC',st,r'^\s*0 0 0 0 0 0 0')
    block('THERI',['%3d %10s  0.000000'%(k,el+str(k)) for k,el in enumerate(s,1)],r'^\s*0 0 0')
    block('SITET',['%3d %10s  %.4f %3d %3d %3d %3d %3d %3d 255  0'%(k,el+str(k),RAD.get(el,0.4),*COL.get(el,(200,200,200)),*COL.get(el,(200,200,200))) for k,el in enumerate(s,1)],r'^\s*0 0 0 0 0 0')
    els=list(dict.fromkeys(s))
    block('ATOMT',['%3d %10s  %.4f %3d %3d %3d %3d %3d %3d 255'%(k,el,RAD.get(el,0.4),*COL.get(el,(200,200,200)),*COL.get(el,(200,200,200))) for k,el in enumerate(els,1)],r'^\s*0 0 0 0 0 0')
    open(out,'w',encoding='latin-1',newline='').write('\r\n'.join(T)+'\r\n'); print('wrote',out,len(s),'atoms, box',round(L,2))
if __name__=='__main__': main(*sys.argv[1:4])
