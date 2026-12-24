# Can solution bond constants rank WS24 water stability?
#   python bond_transfer_ws24.py Data_file_3_metal_ligand_bonds.xlsx
# We match carboxylate MOFs to acetate log K1 and azolate MOFs to imidazole log K1, at the usual charge of
# the metal. Stable means WS24 water label 3 or 4. CIs from 3,000 resamples over metals.
# Uses sheets logK1_constants, transfer_by_metal, WS24_acid_base_boiling, DFT_MOF74_enthalpy.
# Needs numpy, pandas, openpyxl, scipy, scikit-learn.
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score


def interval(f, rng, n=3000):
    metals = f.metal.unique()
    rows = {m: np.where(f.metal.values == m)[0] for m in metals}
    y, s, out = f.stable.values, f.logK1.values, []
    for _ in range(n):
        i = np.concatenate([rows[m] for m in rng.choice(metals, len(metals))])
        if 0 < y[i].mean() < 1:
            out.append(roc_auc_score(y[i], s[i]))
    return np.percentile(out, [2.5, 97.5])


def main(book):
    read = lambda s: pd.read_excel(book, s, keep_default_na=False, na_values=[''])
    c = read('logK1_constants')
    k = {n: c[c.ligand_SMILES_neutral == s].set_index(['metal', 'charge']).log_K1_25C for n, s in
         (('acetate', 'CC(=O)O'), ('imidazole', 'c1c[nH]cn1'), ('glycinate', 'NCC(=O)O'))}
    t, w, d = read('transfer_by_metal'), read('WS24_acid_base_boiling'), read('DFT_MOF74_enthalpy')
    w['stable'] = w.water_label >= 3
    rng = np.random.default_rng(1)
    for donor, ligand in (('carboxylate', 'acetate'), ('azolate', 'imidazole')):
        q = t[t.donor == donor].set_index('metal').charge
        f = w[(w.donor == donor) & w.metal.isin(q.index)].copy()
        f['charge'] = f.metal.map(q)
        f['logK1'] = [k[ligand].get(i, np.nan) for i in zip(f.metal, f.charge)]
        f = f.dropna(subset=['logK1'])
        m = f.groupby('metal').agg(n=('stable', 'size'), share=('stable', 'mean'),
                                   logK1=('logK1', 'first'), charge=('charge', 'first'))
        m = m[m.n >= 5]
        rho = spearmanr(m.logK1, m.share)
        print('%s: %d frameworks, AUC %.2f (%.2f-%.2f); %d metals with 5 or more, rho %.2f, p %.3f'
              % (donor, len(f), roc_auc_score(f.stable, f.logK1), *interval(f, rng), len(m), *rho))
        if donor == 'carboxylate':
            v = m[m.charge == 2]
            print('  divalent metals only: %d, rho %.2f, p %.2f' % (len(v), *spearmanr(v.logK1, v.share)))
            hi = f.logK1 >= 1.75
            print('  log K1 >= 1.75: %d of %d stable; below: %d of %d'
                  % (f[hi].stable.sum(), hi.sum(), f[~hi].stable.sum(), (~hi).sum()))
    h = d[d.guest == 'H2O'].iloc[0]
    p = [(h[m], k['glycinate'].get((m, 2), np.nan)) for m in d.columns[1:]]
    p = np.array([x for x in p if x[1] == x[1]], float)
    print('first-water enthalpy against log K1 of glycinate: %d metals, rho %.2f, p %.2f'
          % (len(p), *spearmanr(p[:, 0], p[:, 1])))


if __name__ == '__main__':
    main(sys.argv[1])
