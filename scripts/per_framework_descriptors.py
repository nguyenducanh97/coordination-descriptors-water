"""Per-framework coordination descriptors from WS24 crystal structures (Table S16; Section 10.1).

For every CIF (P1, solvent removed, as distributed with WS24) the script finds the metal atoms and their first
coordination shells with covalent-radius cut-offs, and returns framework-level versions of the quantities of
Table 2 that a per-metal constant cannot carry:

  cn_mean            mean number of donor atoms (O, N, S, halide) around a metal
  frac_donor_N       share of first-shell donors that are N (azolate-type linkers) rather than O
  frac_donor_carbox  share of first-shell donors that are carboxylate O
  donor_pKa          mean aqueous pKa of the protonated donor group (representative values of Table S6:
                     carboxylate 4.0, tetrazolate 4.9, phosphonate 6.5, 1,2,3-triazolate 9.3, phenoxide 9.5,
                     pyrazolate 14.2, imidazolate 14.5); donors outside these classes are not counted
  mu_O_per_M         bridging inorganic O (bonded to >= 2 metals, no C, N, P or S neighbour) per metal
  mu_OH_frac         share of those bridging O that carry H (mu-OH or mu-OH2)
  term_O_per_M       terminal aqua or hydroxo O (one metal, no C, N, P or S neighbour) per metal
  node_nuclearity    metals per secondary building unit (metals joined by bridging inorganic atoms, by both
                     O of one carboxylate, or by adjacent N of one azolate ring); log2 of the mean SBU size
  node_extended      1 if any SBU is periodic (rod, layer or 3D inorganic connectivity), else 0
  metal_density      metal atoms per nm^3

Usage: python per_framework_descriptors.py <folder with CIFs> <out.csv>
"""
import sys, os, glob, numpy as np, pandas as pd
from collections import defaultdict, deque
from ase.io import read
from ase.data import covalent_radii, atomic_numbers
from ase.neighborlist import neighbor_list

NONMETAL = {'H','He','B','C','N','O','F','Ne','Si','P','S','Cl','Ar','Ge','As','Se','Br','Kr','Te','I','Xe'}
DONOR = {'O','N','S','F','Cl','Br','I'}
PKA = {'carboxylate': 4.0, 'tetrazolate': 4.9, 'phosphonate': 6.5, 'triazolate': 9.3, 'phenoxide': 9.5,
       'pyrazolate': 14.2, 'imidazolate': 14.5}
MULT = 1.15

def ring_with(atom, adj, sym, maxsize=6):
    """Smallest ring (list of atom indices) through `atom` in the non-metal, non-H bond graph."""
    best = None
    for start in adj[atom]:
        prev = {start: atom}; q = deque([start]); depth = {start: 1}
        while q:
            u = q.popleft()
            if depth[u] >= maxsize: continue
            for v in adj[u]:
                if v == atom and u != start and depth[u] >= 2:
                    path = [u]
                    while path[-1] != start: path.append(prev[path[-1]])
                    ring = [atom] + path[::-1]
                    if best is None or len(ring) < len(best): best = ring
                    continue
                if v not in depth and v != atom:
                    depth[v] = depth[u] + 1; prev[v] = u; q.append(v)
        if best and len(best) <= 5: break
    return best

def describe(path):
    at = read(path)
    sym = at.get_chemical_symbols(); n = len(at)
    metal = np.array([s not in NONMETAL for s in sym])
    rad = np.array([covalent_radii[atomic_numbers[s]] for s in sym]) * MULT
    i, j, d, S = neighbor_list('ijdS', at, {(a, b): (covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]]) * MULT
                                               for a in set(sym) for b in set(sym)})
    nb = defaultdict(list)
    for a, b, s in zip(i, j, S):
        if a == b and not np.any(s): continue
        nb[a].append((b, tuple(s)))
    org_adj = defaultdict(set)   # covalent graph without metals and H
    for a in range(n):
        if metal[a] or sym[a] == 'H': continue
        for b, s in nb[a]:
            if not metal[b] and sym[b] != 'H': org_adj[a].add(b)
    def neigh_sym(a): return [sym[b] for b, _ in nb[a]]
    def metals_of(a): return [(b, s) for b, s in nb[a] if metal[b]]
    M = np.where(metal)[0]
    if len(M) == 0: return None
    cn = []; donors = []; dclass = []
    for m in M:
        ds = [(b, s) for b, s in nb[m] if sym[b] in DONOR]
        cn.append(len(ds))
        for b, s in ds:
            donors.append(sym[b]); c = None
            if sym[b] == 'O':
                cs = [x for x, _ in nb[b] if sym[x] == 'C']; ps = [x for x, _ in nb[b] if sym[x] == 'P']
                if cs:
                    c0 = cs[0]; oo = [x for x, _ in nb[c0] if sym[x] == 'O']
                    if len(oo) == 2 and len(nb[c0]) == 3: c = 'carboxylate'
                    elif any(sym[x] == 'C' for x in org_adj[c0]) and len(oo) == 1: c = 'phenoxide'
                elif ps: c = 'phosphonate'
            elif sym[b] == 'N':
                r = ring_with(b, org_adj, sym)
                if r and len(r) == 5:
                    nn = [x for x in r if sym[x] == 'N']
                    if len(nn) == 4: c = 'tetrazolate'
                    elif len(nn) == 3: c = 'triazolate'
                    elif len(nn) == 2:
                        other = [x for x in nn if x != b][0]
                        c = 'pyrazolate' if other in org_adj[b] else 'imidazolate'
            dclass.append(c)
    # inorganic oxygens
    muO = 0; muOH = 0; term = 0
    for a in range(n):
        if sym[a] != 'O': continue
        ns = neigh_sym(a); nm = sum(metal[b] for b, _ in nb[a])
        if nm == 0 or any(x in ('C','N','P','S') for x in ns): continue
        if nm >= 2:
            muO += 1; muOH += ('H' in ns)
        else: term += 1
    # secondary building units: union of metals linked through a shared bridging atom, a shared carboxylate C
    # or adjacent N atoms of one azolate ring; offsets tracked to detect periodic (extended) units
    links = defaultdict(list)
    def link(m1, s1, m2, s2):
        off = tuple(np.array(s2) - np.array(s1)); links[m1].append((m2, off)); links[m2].append((m1, tuple(-np.array(off))))
    for a in range(n):
        if metal[a]: continue
        ms = metals_of(a)
        if len(ms) >= 2 and sym[a] in DONOR:
            for k in range(1, len(ms)): link(ms[0][0], ms[0][1], ms[k][0], ms[k][1])
        if sym[a] == 'C':
            oo = [(x, s) for x, s in nb[a] if sym[x] == 'O']
            if len(oo) == 2:
                m0 = [(m, tuple(np.array(s0) + np.array(sm))) for (o, s0) in oo[:1] for m, sm in metals_of(o)]
                m1 = [(m, tuple(np.array(s1) + np.array(sm))) for (o, s1) in oo[1:] for m, sm in metals_of(o)]
                for x in m0:
                    for y in m1: link(x[0], x[1], y[0], y[1])
        if sym[a] == 'N':
            for b, sb in nb[a]:
                if sym[b] == 'N' and b > a:
                    for x, sx in metals_of(a):
                        for y, sy in metals_of(b): link(x, sx, y, tuple(np.array(sb) + np.array(sy)))
    seen = {}; sizes = []; extended = 0
    for m in M:
        if m in seen: continue
        comp = {m: (0, 0, 0)}; q = deque([m]); ext = False
        while q:
            u = q.popleft()
            for v, off in links[u]:
                o = tuple(np.array(comp[u]) + np.array(off))
                if v not in comp: comp[v] = o; q.append(v)
                elif comp[v] != o: ext = True
        for v in comp: seen[v] = True
        sizes.append(len(comp)); extended |= ext
    cls = [c for c in dclass if c]
    return dict(n_metal=len(M), cn_mean=float(np.mean(cn)),
                frac_donor_N=donors.count('N') / max(1, len(donors)),
                frac_donor_carbox=sum(c == 'carboxylate' for c in dclass) / max(1, len(dclass)),
                donor_pKa=(float(np.mean([PKA[c] for c in cls])) if cls else np.nan),
                mu_O_per_M=muO / len(M), mu_OH_frac=(muOH / muO if muO else 0.0), term_O_per_M=term / len(M),
                node_nuclearity=float(np.log2(np.mean(sizes))), node_extended=int(extended),
                metal_density=len(M) / (at.get_volume() / 1000.0))

def main(folder, out):
    rows = []
    for p in sorted(glob.glob(os.path.join(folder, '*.cif'))):
        name = os.path.splitext(os.path.basename(p))[0]
        try:
            r = describe(p); rows.append(dict(MOF_name=name, ok=r is not None, **(r or {})))
        except Exception as e:
            rows.append(dict(MOF_name=name, ok=False, error=str(e)[:120]))
    D = pd.DataFrame(rows); D.to_csv(out, index=False); return D

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
