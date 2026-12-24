# Hidden-metal test: how much does a model need to be told about a metal it never saw?
#   python teach_metal_bond.py Data_file_3_metal_ligand_bonds.xlsx [output folder]
# Reads sheet logK1_constants, writes teaching_test_out_of_fold_predictions.csv, teaching_summary.csv and
# teaching_by_metal.csv. Ligands = Morgan count fingerprint (radius 2, 256 bits) + functional group counts +
# number of O, N, S/P/Se donors. Boosted trees, 12 folds, each holding out whole elements; CIs from 2,000
# resamples of elements.
# Needs numpy, pandas, openpyxl, scikit-learn, rdkit, pymatgen.
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from pymatgen.core import Element, Species
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdMolDescriptors
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold, KFold

RDLogger.DisableLog('rdApp.*')
ACETATE, GLYCINE, OXALATE = 'CC(=O)O', 'NCC(=O)O', 'O=C(O)C(=O)O'
SMARTS = ['C(=O)[OX2H1]', '[nX2]', '[nX3H1]', '[NX3;H2]', '[NX3;H1]', '[NX3;H0]',
          'c[OX2H1]', '[SX2H1]', 'P(=O)[OX2H1]', '[F,Cl,Br,I;-1]']
PATTERNS = [Chem.MolFromSmarts(s) for s in SMARTS]
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=256, countSimulation=True)


def ligand_features(smiles):
    m = Chem.MolFromSmiles(smiles)
    groups = [len(m.GetSubstructMatches(p)) for p in PATTERNS]
    return np.r_[FP.GetCountFingerprintAsNumPy(m).astype(float), m.GetNumHeavyAtoms(),
                 groups, rdMolDescriptors.CalcNumRotatableBonds(m)]


def atomic_features(symbol, charge):
    e = Element(symbol)
    radius = None
    for cn in ('VI', 'VIII', 'IVSQ', 'IV', 'VII', 'V', 'IX', 'II'):
        for spin in ('High Spin', '', 'Low Spin'):
            try:
                radius = Species(symbol, charge).get_shannon_radius(cn, spin, 'ionic')
                break
            except Exception:
                pass
        if radius:
            break
    g = e.group
    nd = g - charge if 3 <= g <= 12 and e.row >= 4 else (10 if g > 12 and e.row >= 4 else 0)
    nf = 0
    if e.is_lanthanoid:
        nd, nf = 0, e.Z - 54 - charge
    if e.is_actinoid:
        nd, nf = 0, max(0, e.Z - 86 - charge)
    r = radius or np.nan
    return dict(Z=e.Z, row=e.row, group=g, EN=e.X, IE1=float(e.ionization_energy or np.nan),
                q=charge, r=r, z2r=charge ** 2 / r, zr=charge / r, nd=nd, nf=nf)


def model():
    return HistGradientBoostingRegressor(max_iter=200, learning_rate=.1, max_leaf_nodes=31,
                                         min_samples_leaf=20, max_bins=64, random_state=0)


def predict(X, y, splits):
    p = np.full(len(y), np.nan)
    for train, test in splits:
        p[test] = model().fit(X[train], y[train]).predict(X[test])
    return p


def r2(y, p):
    return 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def main(book, out):
    k = pd.read_excel(book, 'logK1_constants', keep_default_na=False, na_values=[''])
    k = k.rename(columns={'ligand_SMILES_neutral': 'L', 'log_K1_25C': 'y'})
    bond = {n: k[k.L == s].set_index(['metal', 'charge']).y for n, s in
            (('acetate', ACETATE), ('glycinate', GLYCINE))}
    for n, t in bond.items():
        k[n] = [t.get(i, np.nan) for i in zip(k.metal, k.charge)]
    g = k[~k.L.isin([ACETATE, GLYCINE, OXALATE]) & k.acetate.notna() & k.glycinate.notna()]
    g = g.reset_index(drop=True)
    ions = {i: atomic_features(i[0], int(i[1])) for i in set(zip(g.metal, g.charge))}
    g = g.join(pd.DataFrame([ions[i] for i in zip(g.metal, g.charge)]))
    lig = {s: ligand_features(s) for s in g.L.unique()}
    X = np.array([lig[s] for s in g.L])
    keep = np.r_[np.where((X[:, :256] > 0).mean(0) > .01)[0], np.arange(256, X.shape[1])]
    X = np.c_[X[:, keep], g[['nO', 'nN', 'nS']].values.astype(float)]
    y, metal = g.y.values, g.metal.values
    print(len(y), 'constants,', len(set(metal)), 'elements')
    table, charge = ['Z', 'row', 'group', 'EN', 'IE1'], ['q', 'r', 'z2r', 'zr', 'nd', 'nf']
    told = {'No metal': np.empty((len(y), 0)),
            'Metal name': pd.get_dummies(g.metal).values.astype(float),
            'Charge, r, z2/r, dn': g[charge].values,
            'Z, group, period, χ, IE': g[table].values,
            'All atomic data': g[table + charge].values,
            'Acetate bond': g[['acetate']].values,
            'Glycinate bond': g[['glycinate']].values,
            'Both bonds': g[['acetate', 'glycinate']].values,
            'Both + charge data': g[['acetate', 'glycinate'] + charge].values}
    P = {n: predict(np.c_[X, A], y, GroupKFold(12).split(X, y, metal)) for n, A in told.items()}
    for n in ('All atomic data', 'Both bonds'):
        P['random split: ' + n] = predict(np.c_[X, told[n]], y,
                                          KFold(12, shuffle=True, random_state=0).split(X))
    names = np.unique(metal)
    rows = {m: np.where(metal == m)[0] for m in names}
    rng = np.random.default_rng(0)
    draws = [np.concatenate([rows[m] for m in rng.choice(names, len(names))]) for _ in range(2000)]
    summary = []
    for n, p in P.items():
        e = np.abs(y - p)
        ci = np.percentile([e[d].mean() for d in draws], [2.5, 97.5])
        cr = np.percentile([r2(y[d], p[d]) for d in draws], [2.5, 97.5])
        summary.append([n, e.mean(), *ci, r2(y, p), *cr])
    s = pd.DataFrame(summary, columns=['information_about_metal', 'MAE', 'MAE_low', 'MAE_high',
                                       'R2', 'R2_low', 'R2_high']).round(2)
    print(s.to_string(index=False))
    a, b = np.abs(y - P['All atomic data']), np.abs(y - P['Glycinate bond'])
    d = [(a[i] - b[i]).mean() for i in draws]
    print('MAE gain, glycinate over all atomic data: %.2f (%.2f to %.2f)'
          % ((a - b).mean(), *np.percentile(d, [2.5, 97.5])))
    out.mkdir(parents=True, exist_ok=True)
    s.to_csv(out / 'teaching_summary.csv', index=False)
    t = g[['metal', 'charge', 'L', 'y']].rename(columns={'L': 'ligand_SMILES_neutral', 'y': 'log_K1'})
    for n, p in P.items():
        t['pred: ' + n] = p.round(3)
    t.to_csv(out / 'teaching_test_out_of_fold_predictions.csv', index=False)
    by = pd.DataFrame({n: pd.Series(np.abs(y - p)).groupby(metal).mean() for n, p in P.items()
                       if not n.startswith('random')}).round(2)
    by.insert(0, 'n_constants', pd.Series(metal).value_counts())
    by.sort_values('n_constants', ascending=False).to_csv(out / 'teaching_by_metal.csv', index_label='metal')


if __name__ == '__main__':
    main(sys.argv[1], Path(sys.argv[2] if len(sys.argv) > 2 else '.'))
