"""Cut coordination fragments from experimental CIFs (WS14/WS24 sets) for VESTA rendering.
Crystal coordinates are kept; periodic images are unwrapped along bonds (ASE neighbour list)."""
import warnings, numpy as np, os
warnings.filterwarnings('ignore')
from ase.io import read, write
from ase import Atoms
from ase.neighborlist import neighbor_list
W=os.path.join('data', 'data_sets') + os.sep
OUT=os.path.join('data', 'fragments') + os.sep
CUT={('Zr','O'):2.6,('Al','O'):2.15,('Zn','N'):2.25,('Zn','O'):2.3,('Ni','N'):2.25,('Cu','O'):2.3,
     ('C','O'):1.45,('C','C'):1.65,('C','N'):1.5,('N','N'):1.45,('O','H'):1.15,('C','H'):1.15,('N','H'):1.15,('Zr','Zr'):3.9,('Al','Al'):3.9}
def cut(a,b): return CUT.get((a,b)) or CUT.get((b,a))
def graph(at):
    i,j,D=neighbor_list('ijD',at,4.0); s=at.get_chemical_symbols(); nb={}
    for x,y,d in zip(i,j,D):
        c=cut(s[x],s[y]); r=np.linalg.norm(d)
        if c and r<c: nb.setdefault(x,[]).append((y,d))
    return nb
def unwrap(at, nb, start, allowed):
    """BFS from start over bonds whose (from,to) element pair passes allowed(elA, elB, depth info)."""
    s=at.get_chemical_symbols(); pos={start:at.positions[start]}; q=[start]
    while q:
        x=q.pop(0)
        for y,d in nb.get(x,[]):
            if y in pos or not allowed(x,y,pos): continue
            pos[y]=pos[x]+d; q.append(y)
    return pos
def emit(at,pos,name,extra=''):
    idx=list(pos); f=Atoms([at[i].symbol for i in idx],positions=[pos[i] for i in idx]); f.center(vacuum=4.0)
    write(OUT+name+'.xyz',f); return f
def zr_node(cif,name):
    at=read(W+cif); nb=graph(at); s=at.get_chemical_symbols()
    z0=s.index('Zr')
    zr=unwrap(at,nb,z0,lambda x,y,p: s[y] in ('Zr','O') and (s[x]=='Zr' or (s[x]=='O' and s[y]=='Zr')))
    zr={k:v for k,v in zr.items() if s[k]=='Zr'}
    pos=dict(zr)
    # O bound to node, H on those O, carboxylate C, alpha C / formate H
    for k in list(pos):
        for y,d in nb.get(k,[]):
            if s[y]=='O' and y not in pos: pos[y]=pos[k]+d
    for k in [k for k in pos if s[k]=='O']:
        for y,d in nb.get(k,[]):
            if s[y] in ('C','H') and y not in pos: pos[y]=pos[k]+d
    carb=[k for k in pos if s[k]=='C']
    nlink=nform=0
    for k in carb:
        nO=sum(1 for y,d in nb.get(k,[]) if s[y]=='O'); hasC=False
        for y,d in nb.get(k,[]):
            if s[y] in ('C','H') and y not in pos: pos[y]=pos[k]+d
            if s[y]=='C': hasC=True
        if hasC: nlink+=1
        else: nform+=1
    nOH=sum(1 for k in pos if s[k]=='H' and any(s[y]=='O' for y,d in nb.get(k,[])))
    f=emit(at,pos,name)
    print('%-12s %-26s Zr %d  atoms %3d  linker CO2 %2d  formate/other CO2 %2d  O-H %d'%(name,cif,len(zr),len(f),nlink,nform,nOH))
def al_chain(cif,name,nal=4):
    at=read(W+cif); nb=graph(at); s=at.get_chemical_symbols()
    a0=s.index('Al'); chain=[a0]; pos={a0:at.positions[a0]}
    # walk Al-O(H)-Al
    while len(chain)<nal:
        x=chain[-1]; found=False
        for o,d in nb.get(x,[]):
            if s[o]!='O': continue
            if sum(1 for h,_ in nb.get(o,[]) if s[h]=='Al')<2: continue
            for y,d2 in nb.get(o,[]):
                if s[y]=='Al' and y not in pos:
                    pos[y]=pos[x]+d+d2; chain.append(y); found=True; break
            if found: break
        if not found: break
    for k in list(chain):
        for y,d in nb.get(k,[]):
            if s[y]=='O' and y not in pos: pos[y]=pos[k]+d
    for k in [k for k in pos if s[k]=='O']:
        for y,d in nb.get(k,[]):
            if s[y] in ('C','H') and y not in pos: pos[y]=pos[k]+d
    for k in [k for k in pos if s[k]=='C']:
        for y,d in nb.get(k,[]):
            if s[y]=='C' and y not in pos: pos[y]=pos[k]+d
    f=emit(at,pos,name); print('%-12s %-26s Al %d atoms %d'%(name,cif,len(chain),len(f)))
def zn_azolate(cif,name):
    at=read(W+cif); nb=graph(at); s=at.get_chemical_symbols(); z=s.index('Zn')
    pos={z:at.positions[z]}
    for y,d in nb.get(z,[]):
        if s[y]=='N': pos[y]=pos[z]+d
    # whole imidazolate rings + substituents, not crossing to another Zn
    q=[k for k in pos if s[k]=='N']
    while q:
        x=q.pop(0)
        for y,d in nb.get(x,[]):
            if y in pos or s[y] in ('Zn','Ni','Cu'): continue
            pos[y]=pos[x]+d; q.append(y)
    f=emit(at,pos,name); print('%-12s %-26s atoms %d'%(name,cif,len(f)))
if __name__=='__main__' and False:
    for cif,n in [('WS14s/CIFs/MOF-801-SC.cif','zr6_mof801'),('WS14s/CIFs/UiO-66.cif','zr6_uio66'),('WS14s/CIFs/MOF-841.cif','zr6_mof841'),
                  ('WS14s/CIFs/dut-67-zr.cif','zr6_dut67'),('WS24s/CIFs/BOHWUS.cif','zr6_mof808'),('WS14s/CIFs/MOF-802.cif','zr6_mof802')]:
        try: zr_node(cif,n)
        except Exception as e: print(n,'ERR',e)
    al_chain('WS14s/CIFs/CAU-10.cif','al_cau10',4)
    zn_azolate('WS14s/CIFs/ZIF-8.cif','zn_zif8')

def zn4o(path,name):
    at=read(path); nb=graph(at); s=at.get_chemical_symbols()
    # find the mu4-O bonded to 4 Zn
    o=[k for k in range(len(s)) if s[k]=='O' and sum(1 for y,d in nb.get(k,[]) if s[y]=='Zn')==4][0]
    pos={o:at.positions[o]}
    for y,d in nb[o]:
        if s[y]=='Zn': pos[y]=pos[o]+d
    for k in [k for k in pos if s[k]=='Zn']:
        for y,d in nb.get(k,[]):
            if s[y]=='O' and y not in pos: pos[y]=pos[k]+d
    for k in [k for k in pos if s[k]=='O' and k!=o]:
        for y,d in nb.get(k,[]):
            if s[y]=='C' and y not in pos: pos[y]=pos[k]+d
    for k in [k for k in pos if s[k]=='C']:
        for y,d in nb.get(k,[]):
            if s[y]=='C' and y not in pos: pos[y]=pos[k]+d
    f=emit(at,pos,name); print(name,'atoms',len(f))
if __name__=='__main__':
    al_chain('WS14s/CIFs/CAU-10.cif','al_cau10',6)
    zn4o(os.path.join('data', 'at_MOF5.cif'),'zn4o_mof5')
    for cif,n in [('WS14s/CIFs/MOF-801-SC.cif','zr6_mof801'),('WS14s/CIFs/MOF-841.cif','zr6_mof841'),('WS14s/CIFs/dut-67-zr.cif','zr6_dut67'),('WS14s/CIFs/MOF-802.cif','zr6_mof802')]:
        zr_node(cif,n)
    zn_azolate('WS14s/CIFs/ZIF-8.cif','zn_zif8')
