# Metal-donor distances in single-metal WS24 structures (sheet WS24_bond_lengths).
#   python ws24_bond_lengths.py <CIF folder> [output csv]
# CIFs are from data_sets.zip, Zenodo 12110918. Writes ws24_bonds.csv, one row per bond.
# Bond = shorter than sum of covalent radii + 0.30 A, and longer than 1.4 A. O_link: O bonded to C;
# O_oxo_hydroxo: inorganic O on two or more metals; O_terminal: inorganic O on one metal.
# Needs numpy, pandas, ase.
import sys
from multiprocessing import Pool
from pathlib import Path
import os,warnings; warnings.filterwarnings('ignore')
import numpy as np
from ase.data import covalent_radii as cr
from ase.io import read
from ase.neighborlist import neighbor_list
METALS=set('Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf W Re Ir Pt Au Hg Tl Pb Bi Th U Np Pu'.split())
def one(f):
    n=os.path.splitext(os.path.basename(f))[0]
    try:
        a=read(f); Z=a.numbers; sy=np.array(a.get_chemical_symbols()); N=len(a)
        i,j,d=neighbor_list('ijd',a,3.1); m=np.array([s in METALS for s in sy]); R=cr[Z[i]]+cr[Z[j]]
        ok=m[i]&(~m[j])&(sy[j]!='H')&(sy[j]!='C')&(d<R+0.30)&(d>1.4)
        nH=np.bincount(i[(~m[i])&(sy[j]=='H')&(d<1.25)&(d>0.5)],minlength=N)
        nC=np.bincount(i[(sy[j]=='C')&(d<1.65)&(~m[i])&(sy[i]!='H')],minlength=N)
        nM=np.bincount(i[(~m[i])&m[j]&(d<R+0.30)],minlength=N); rows=[]
        for x,y,dd in zip(i[ok],j[ok],d[ok]):
            k=sy[y]; t=k
            if k=='O': t='O_link' if nC[y] else ('O_oxo_hydroxo' if nM[y]>=2 else 'O_terminal')
            rows.append((n,str(sy[x]),int(x),str(k),t,round(float(dd),4),int(nH[y]),int(nM[y])))
        return rows
    except Exception as e: return [(n,'ERR',0,str(e)[:60],'',0.,0,0)]


if __name__ == '__main__':
    import pandas as pd
    files = sorted(str(p) for p in Path(sys.argv[1]).glob('*.cif'))
    with Pool() as pool:
        rows = [r for x in pool.imap(one, files) for r in x]
    columns = ['MOF_name', 'metal', 'atom_index', 'donor', 'donor_type', 'distance_A', 'n_H', 'n_metals']
    pd.DataFrame(rows, columns=columns).to_csv(sys.argv[2] if len(sys.argv) > 2 else 'ws24_bonds.csv', index=False)
