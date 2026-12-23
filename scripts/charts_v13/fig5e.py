"""Fig. 6e: GPT-4 Reticular Chemist (Zheng et al., Angew. Chem. Int. Ed. 62 (2023) e202311983, Table 1):
reaction temperature against experiment number for the 23 representative human-run experiments, colour = BTB-X linker,
marker = modulator. Right: 2D skeletal formulae of the four BTB-X linkers (Fig. S1 and Section S2.1 of the SI of that paper):
H3BTB-H = 1,3,5-tris(4-carboxyphenyl)benzene; H3BTB-oF = 4-[3,5-bis(4-carboxy-3-fluorophenyl)phenyl]-2-fluorobenzoic acid
(F ortho to the carboxylate); H3BTB-mF = 5'-(4-carboxy-2-fluorophenyl)-2,2''-difluoro-[1,1':3',1''-terphenyl]-4,4''-dicarboxylic
acid (F meta to the carboxylate); H3BTB-CH3 = 4,4',4''-(2,4,6-trimethylbenzene-1,3,5-triyl)tribenzoic acid."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
from nf import *
import pandas as pd

SRC = '../Source data/Figure 6.xlsx'   # written by make_source_data.py
d = pd.read_excel(SRC, sheet_name='e')
d.columns = ['exp', 'linker', 'mod', 'temp']
LC = {'H': '#0072B2', 'oF': '#E69F00', 'mF': '#009E73', 'CH3': '#CC79A7'}
MK = {'FA': 'o', 'TFA': 's', 'FA/HCl': '^', 'FA/H2O': 'D'}
MS = {'o': 20, 's': 17, '^': 20, 'D': 14}

f = fig(90, 43)
a = ax(f, 10.5, 7.2, 41.5, 28.3)
for lk in ['H', 'oF', 'mF', 'CH3']:
    s = d[d.linker == lk]
    a.plot(s.exp, s.temp, color=LC[lk], lw=0.8, zorder=2)
# connect consecutive linker blocks so that the sequence reads as one search
for (i, r0), (_, r1) in zip(d.iloc[:-1].iterrows(), d.iloc[1:].iterrows()):
    if r0.linker != r1.linker:
        a.plot([r0.exp, r1.exp], [r0.temp, r1.temp], color=LC[r1.linker], lw=0.8, zorder=2)
for r in d.itertuples():
    m = MK[r.mod]
    a.scatter(r.exp, r.temp, marker=m, s=MS[m], fc=LC[r.linker], ec=LC[r.linker], lw=0.5, zorder=3)
a.set_xlim(-3, 95); a.set_ylim(95, 155)
a.set_xticks([0, 20, 40, 60, 80]); a.set_yticks([100, 120, 140])
a.set_xlabel('Experiment number'); a.set_ylabel('Temperature (\u00b0C)')
# modulator key (one row above the axes)
k0 = ax(f, 10.5, 0, 41.5, 6.0); k0.set_xlim(0, 41.5); k0.set_ylim(0, 6); k0.axis('off')
k0.text(0, 3.0, 'modulator', fontsize=5.8, va='center')
x = 11.0
for lab, m in [('FA', 'o'), ('TFA', 's'), ('FA/HCl', '^'), ('FA/H$_2$O', 'D')]:
    k0.scatter(x, 3.0, marker=m, s=MS[m] * 0.75, fc='white', ec=DK, lw=0.6, clip_on=False)
    k0.text(x + 1.3, 3.0, lab, fontsize=5.8, va='center')
    x += {'o': 5.6, 's': 6.6, '^': 9.4}.get(m, 0)

# ---------- linker key: 2D skeletal formulae ----------
k = ax(f, 54.0, 0, 36.0, 43); k.set_xlim(0, 36); k.set_ylim(0, 43); k.axis('off'); k.set_aspect('equal')
r, b, st = 1.42, 1.15, 1.05   # ring radius, inter-ring bond, carboxylate stub (mm)
LW = 0.55


def hexagon(cx, cy, rot, dbl):
    """pointy hexagon; vertex i at angle rot+60*i (deg). dbl: edges (i,i+1) drawn with an inner second line."""
    V = [(cx + r * np.cos(np.deg2rad(rot + 60 * i)), cy + r * np.sin(np.deg2rad(rot + 60 * i))) for i in range(6)]
    for i in range(6):
        p, q = V[i], V[(i + 1) % 6]
        k.plot([p[0], q[0]], [p[1], q[1]], color=DK, lw=LW, solid_capstyle='round', zorder=4)
        if i in dbl:
            f_ = 0.70
            pa = (cx + (p[0] - cx) * f_, cy + (p[1] - cy) * f_); qa = (cx + (q[0] - cx) * f_, cy + (q[1] - cy) * f_)
            pa, qa = (pa[0] + (qa[0] - pa[0]) * 0.12, pa[1] + (qa[1] - pa[1]) * 0.12), (qa[0] - (qa[0] - pa[0]) * 0.12, qa[1] - (qa[1] - pa[1]) * 0.12)
            k.plot([pa[0], qa[0]], [pa[1], qa[1]], color=DK, lw=LW, solid_capstyle='round', zorder=4)
    return V


def stub(p, ang, L):
    q = (p[0] + L * np.cos(np.deg2rad(ang)), p[1] + L * np.sin(np.deg2rad(ang)))
    k.plot([p[0], q[0]], [p[1], q[1]], color=DK, lw=LW, solid_capstyle='round', zorder=4)
    return q


def label(p, ang, L, txt, col, fs=5.2):
    q = stub(p, ang, L)
    t = (q[0] + (0.62 if len(txt) < 2 else 0.95) * np.cos(np.deg2rad(ang)), q[1] + (0.62 if len(txt) < 2 else 0.95) * np.sin(np.deg2rad(ang)))
    rad = 0.72 if len(txt) < 2 else 1.0
    k.add_patch(Circle(t, rad, fc=col, ec='none', alpha=0.45, zorder=1))
    k.text(t[0] + 0.1, t[1] - 0.12, txt, fontsize=fs, ha='center', va='center', fontweight='bold', zorder=5)


def btb(cx, cy, kind, col):
    Vc = hexagon(cx, cy, 90, dbl=(0, 2, 4))          # central ring, vertices at 90,150,...
    for j, th in enumerate((90, 210, 330)):           # arms leave the central ring at vertices 0, 2, 4
        p0 = Vc[2 * j]
        p1 = (p0[0] + b * np.cos(np.deg2rad(th)), p0[1] + b * np.sin(np.deg2rad(th)))
        k.plot([p0[0], p1[0]], [p0[1], p1[1]], color=DK, lw=LW, zorder=4)
        ox, oy = p0[0] + (b + r) * np.cos(np.deg2rad(th)), p0[1] + (b + r) * np.sin(np.deg2rad(th))
        Vo = hexagon(ox, oy, th, dbl=(1, 3, 5))       # outer ring: vertex 0 = C4 (para, carboxylate), vertex 3 = C1 (ipso)
        stub(Vo[0], th, st)                           # carboxylate arm
        if kind == 'oF': label(Vo[1], th + 60, 0.55, 'F', col)   # C3: ortho to the carboxylate
        if kind == 'mF': label(Vo[2], th + 120, 0.55, 'F', col)  # C2: meta to the carboxylate, next to the central ring
    if kind == 'CH3':
        for j, th in enumerate((150, 270, 30)):
            label(Vc[2 * j + 1], th, 0.7, 'Me', col, fs=4.8)


cells = [('H', 'BTB-H', 8.6, 33.2), ('oF', 'BTB-oF', 27.0, 33.2), ('mF', 'BTB-mF', 8.6, 13.4), ('CH3', 'BTB-CH$_3$', 27.0, 13.4)]
for kind, name, cx, cy in cells:
    btb(cx, cy, kind, LC[kind])
    yl = cy - 6.6
    k.add_patch(Rectangle((cx - 5.6, yl - 0.75), 0.7, 1.5, fc=LC[kind], ec='none'))
    k.text(cx - 4.6, yl, name, fontsize=6.2, va='center', ha='left', fontweight='bold')
k.text(18.0, 0.9, 'stubs mark the carboxylate groups', fontsize=5.4, ha='center', va='center')

os.makedirs('out', exist_ok=True)
f.savefig('out/F5e.pdf'); f.savefig('out/F5e.png', dpi=400)
sd('Figure 6', 'e', d.rename(columns={'exp': 'experiment number', 'linker': 'BTB linker substituent', 'mod': 'modulator', 'temp': 'temperature (C)'}))
print('ok')
