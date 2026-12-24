# Metal-contaminant bonds: surface transfer test, pH edges, Fe dose, redox potentials, phosphate affinity.
#   python contaminant_bonds.py <Data_file_4_contaminant_bonds.xlsx> <folder with wateq4f.dat> [output folder]
# Needs numpy, pandas, scipy, openpyxl, phreeqpython. wateq4f.dat comes with PHREEQC (USGS).
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import linregress, spearmanr, mannwhitneyu

HINTS = ['log_K1_acetate', 'log_star_K11', 'log_K1_oxalate', 'log_K1_glycinate', 'radius_A', 'electronegativity', 'ionization_energy_eV']


def surface_transfer(t):
    """How well one hint about the metal predicts its bond to a strong site of hydrous ferric oxide."""
    out = []
    for name, d in (('seven M2+', t[t.charge == 2]), ('six M2+, no Hg', t[(t.charge == 2) & (t.metal != 'Hg')]), ('nine ions', t)):
        for h in HINTS + ['none']:
            y = d.log_Ks_surface.values
            if h == 'none':
                loo = np.mean([abs(y[i] - np.delete(y, i).mean()) for i in range(len(y))]); out.append((name, h, len(y), None, None, None, None, loo)); continue
            x = d[h].values.astype(float); r = linregress(x, y); e = []
            for i in range(len(y)):
                q = linregress(np.delete(x, i), np.delete(y, i)); e.append(abs(y[i] - q.intercept - q.slope * x[i]))
            out.append((name, h, len(y), r.rvalue ** 2, r.slope, r.intercept, r.pvalue, float(np.mean(e))))
    return pd.DataFrame(out, columns=['ions', 'hint', 'n', 'r2', 'slope', 'intercept', 'p', 'leave_one_out_error_log_units'])


def hfo(fe_mol):
    """hydrous ferric oxide of Dzombak and Morel: 89 g per mol Fe, 600 m2/g, 0.005 strong and 0.2 weak sites per Fe."""
    return f'SURFACE 1\nHfo_sOH {0.005*fe_mol} 600 {89*fe_mol}\nHfo_wOH {0.2*fe_mol}\n'


SELENITE = """SOLUTION_MASTER_SPECIES
Sx SxO3-2 0 SxO3 126.96
SOLUTION_SPECIES
SxO3-2 = SxO3-2
log_k 0
SxO3-2 + H+ = HSxO3-
log_k 8.5
SxO3-2 + 2H+ = H2SxO3
log_k 11.25
SURFACE_SPECIES
Hfo_wOH + SxO3-2 + H+ = Hfo_wSxO3- + H2O
log_k 12.69
Hfo_wOH + SxO3-2 = Hfo_wOHSxO3-2
log_k 5.17
"""


class Phreeqc:
    def __init__(self, folder):
        from phreeqpython import PhreeqPython
        self.ip = PhreeqPython(database=Path('wateq4f.dat'), database_directory=Path(folder)).ip
        self.ip.run_string(SELENITE + 'END\n')

    def run(self, solution, surface, total, ph):
        s = f"""SOLUTION 1
units mol/kgw
temp 25
pH {ph}
{solution}
END
{surface}END
USE solution 1
USE surface 1
PHASES
Fix_H+
H+ = H+
log_k 0
EQUILIBRIUM_PHASES 1
Fix_H+ {-ph} NaOH 10
-force_equality true
SELECTED_OUTPUT 1
-reset false
USER_PUNCH 1
-headings pH c
10 PUNCH -LA("H+"), TOT("{total}")
END
"""
        self.ip.run_string(s); a = self.ip.get_selected_output_array(); return a[-1]


def sorbed(pq, element, key, ph, extra='', background='Na 0.01\nN(5) 0.01 charge'):
    c = 1e-6; got = pq.run(f'{background}\n{element} {c}\n{extra}', hfo(1e-3), key, ph); return 1 - got[1] / c


def half_ph(p, f):
    """pH values at which half of the target is bound, by linear interpolation"""
    s = np.asarray(f) - .5; return [float(p[i] + (p[i + 1] - p[i]) * s[i] / (s[i] - s[i + 1])) for i in range(len(s) - 1) if s[i] * s[i + 1] < 0]


def iron_potential(t):
    """E of the 1:1 couple Fe(III)L/Fe(II)L from the two constants; 0.771 V for the aqua ions."""
    return 0.771 - 0.05916 * (t.log_K1_FeIII - t.log_K1_FeII)


def phosphate_isotherms(path):
    """Langmuir fits for the single-metal sorbents of the open phosphate dataset (sheet of scenario III; Wu et al. 2023).

    One isotherm per sorbent and pH (4-8.5), averaged over temperatures; at least four points, the lowest at 1-5 mg/L and
    the highest at 20 mg/L or more, so that both the affinity and the capacity are constrained.
    """
    from scipy.optimize import curve_fit
    f = lambda c, q, k: q * k * c / (1 + k * c)
    m = ['La', 'Al', 'Fe', 'Zr', 'Ca', 'Mg']; d = pd.read_excel(path); d.columns = m + ['ssa', 'pv', 'ps', 'pH', 'T', 'bg', 'Ce', 'q']
    d = d[d[m].notna().sum(axis=1) == 1].copy(); d['metal'] = d[m].notna().idxmax(axis=1)
    d['key'] = d[m + ['ssa', 'pv', 'ps']].apply(lambda r: '|'.join(map(str, r)), axis=1)
    for c in ('pH', 'Ce', 'q'): d[c] = pd.to_numeric(d[c], errors='coerce')
    out = []
    for (k, p), g in d[d.pH.between(4, 8.5)].dropna(subset=['q']).groupby(['key', 'pH']):
        h = g.groupby('Ce').q.mean(); c, q = h.index.values, h.values
        if len(h) < 4 or not 1 <= c.min() <= 5 or c.max() < 20: continue
        fits = [curve_fit(f, c, q, p0=[1.2 * q.max(), k0], bounds=([0, 0], [np.inf, np.inf]), maxfev=20000)[0] for k0 in (.001, .01, .1, 1, 10, 100)]
        best = min(fits, key=lambda z: ((q - f(c, *z)) ** 2).sum()); out.append((g.metal.iloc[0], p, len(h), c.min(), c.max(), q.max(), *best))
    return pd.DataFrame(out, columns=['metal', 'pH', 'n_points', 'Ce_min', 'Ce_max', 'q_max_observed', 'q_max_mgP_per_g', 'K_L_L_per_mg'])


def main(xlsx, dat, out='.'):
    x = lambda s: pd.read_excel(xlsx, sheet_name=s)
    r = surface_transfer(x('surface_bonds')); print(r.round(3).to_string())
    i = x('iron_potentials'); e = iron_potential(i); print('iron ligands', len(i), 'range', round(e.min(), 2), round(e.max(), 2), 'median', round(e.median(), 2))
    L = x('phosphate_isotherms'); g = L.groupby('metal').agg(n=('K_L_L_per_mg', 'size'), K_L=('K_L_L_per_mg', 'median'), q_observed=('q_max_observed', 'median')); print(g.round(3))
    a, b = L[L.metal == 'La'].K_L_L_per_mg, L[L.metal.isin(['Al', 'Fe'])].K_L_L_per_mg; print('La against Al and Fe, Mann-Whitney p =', round(mannwhitneyu(a, b).pvalue, 4))
    pq = Phreeqc(dat); P = np.arange(3, 11.01, .25); rows = []
    for name, el, key in (('Pb2+', 'Pb', 'Pb'), ('Cu2+', 'Cu(2)', 'Cu'), ('Zn2+', 'Zn', 'Zn'), ('Cd2+', 'Cd', 'Cd'), ('Ni2+', 'Ni', 'Ni'), ('Arsenate', 'As(5)', 'As'), ('Phosphate', 'P', 'P'), ('Fluoride', 'F', 'F'), ('Selenite', 'Sx', 'Sx'), ('Selenate', 'Se(6)', 'Se'), ('Uranyl', 'U(6)', 'U')):
        f = [sorbed(pq, el, key, p) for p in P]; rows += [(name, p, v) for p, v in zip(P, f)]; print(name, 'half-uptake pH', [round(h, 2) for h in half_ph(P, f)])
    pd.DataFrame(rows, columns=['target', 'pH', 'fraction_bound']).to_csv(Path(out) / 'pH_edges_recomputed.csv', index=False)
    As = 50e-6 / 74.92
    for name, ex in (('As(V) alone', ''), ('sulfate 1 mM', 'S(6) 1e-3'), ('phosphate 0.3 mg/L P', f'P {0.3e-3/30.974}'), ('phosphate 1 mg/L P', f'P {1e-3/30.974}'), ('silicate 10 mg/L Si', f'Si {10e-3/28.086}')):
        lo, hi = np.log10(.01), np.log10(200)
        for _ in range(40):
            m = (lo + hi) / 2; c = pq.run(f'Na 0.01\nN(5) 0.01 charge\nAs(5) {As}\n{ex}', hfo(10 ** m * 1e-3 / 55.845), 'As', 7)[1] * 74.92e6; lo, hi = (m, hi) if c > 10 else (lo, m)
        print(name, 'Fe needed (mg/L)', round(10 ** hi, 2))


if __name__ == '__main__':
    main(*sys.argv[1:])
