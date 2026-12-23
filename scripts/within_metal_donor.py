"""Within-metal comparison of water stability by donor class in WS24 (944 single-metal frameworks, 44 metals).
Usage: python within_metal_donor.py <features_and_labels.csv> <ws24_per_framework_descriptors.csv> <Data_file_2.xlsx> <outdir>
Donor classes from the per-framework descriptors: carboxylate (>=50% carboxylate O donors, <20% N donors); azolate (>=50% N donors,
mean donor pKa >= 9: imidazolate, pyrazolate, triazolate); other N-donor (>=50% N donors otherwise: pyridyl, tetrazolate); mixed (rest).
Stable = Burtch label 3 or 4. Mantel-Haenszel test over the metals with >=25 frameworks that contain both classes; logistic model with
metal fixed effects and standardised pore descriptors (Di, Df, Dif, GPOV), bootstrap 95% CI (1,000 resamples, seed 20261208)."""
import sys, os, json, numpy as np, pandas as pd, openpyxl
from scipy.stats import chi2
from sklearn.linear_model import LogisticRegression
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import descriptor_ablation as da
def cls(r):
    if r.frac_donor_carbox >= 0.5 and r.frac_donor_N < 0.2: return 'carboxylate'
    if r.frac_donor_N >= 0.5: return 'azolate' if (pd.notna(r.donor_pKa) and r.donor_pKa >= 9) else 'other N-donor'
    return 'mixed'
def mh(D, A, B, mets):
    num = den = a_ = e_ = v_ = 0; rows = []
    for m in mets:
        s = D[(D.metal == m) & D.donor.isin(A + B)]; N = s.donor.isin(A)
        a = (N & (s.y == 1)).sum(); b = (N & (s.y == 0)).sum(); c = ((~N) & (s.y == 1)).sum(); e = ((~N) & (s.y == 0)).sum(); n = a + b + c + e
        if a + b == 0 or c + e == 0: continue
        num += a * e / n; den += b * c / n; a_ += a; e_ += (a + b) * (a + c) / n; v_ += (a + b) * (c + e) * (a + c) * (b + e) / (n * n * (n - 1))
        rows.append(m)
    X = (abs(a_ - e_) - 0.5) ** 2 / v_
    return dict(OR=num / den, chi2=X, p=chi2.sf(X, 1), metals=rows, n=int(D[D.metal.isin(rows) & D.donor.isin(A + B)].shape[0]))
def main(ws_csv, pf_csv, xlsx, outdir):
    os.makedirs(outdir, exist_ok=True)
    wb = openpyxl.load_workbook(xlsx, data_only=True); s5 = da.sheet(wb, 'Table3_metal_nodes'); s5 = s5[s5.ion.notna()].set_index('ion')
    D, ws = da.ws24_frame(ws_csv, pf_csv, s5); D['donor'] = D.apply(cls, axis=1)
    g = D.groupby('metal').y.agg(['size', 'mean'])
    within = D.groupby('metal').y.apply(lambda s: ((s - s.mean()) ** 2).sum()).sum() / ((D.y - D.y.mean()) ** 2).sum()
    elig = [m for m in g.index if g.loc[m, 'size'] >= 25 and (D[(D.metal == m)].donor == 'azolate').any() and (D[(D.metal == m)].donor == 'carboxylate').any()]
    r1 = mh(D, ['azolate'], ['carboxylate'], elig); r2 = mh(D, ['azolate', 'other N-donor'], ['carboxylate'], elig)
    S = D[D.metal.isin(r1['metals']) & D.donor.isin(['azolate', 'carboxylate'])].copy(); geo = ['Di', 'Df', 'Dif', 'GPOV']
    X = pd.concat([pd.get_dummies(S.metal, drop_first=True).astype(float), (S.donor == 'azolate').astype(float).rename('azolate'),
                   ((S[geo] - S[geo].mean()) / S[geo].std()).fillna(0)], axis=1); y = S.y.values
    fit = lambda X, y: LogisticRegression(C=1e6, max_iter=5000).fit(X, y).coef_[0][list(X.columns).index('azolate')]
    b = fit(X, y); rng = np.random.default_rng(20261208); bs = []
    for _ in range(1000):
        i = rng.integers(0, len(S), len(S)); bs.append(fit(X.iloc[i], y[i]))
    rows = []
    for m in r1['metals']:
        for c in ['carboxylate', 'other N-donor', 'azolate', 'mixed']:
            s = D[(D.metal == m) & (D.donor == c)]
            rows.append(dict(metal=m, donor_class=c, n=len(s), n_stable=int(s.y.sum()), stable_share=round(s.y.mean(), 3) if len(s) else None))
    for c in ['carboxylate', 'other N-donor', 'azolate', 'mixed']:
        s = D[D.donor == c]; rows.append(dict(metal='all 44 metals', donor_class=c, n=len(s), n_stable=int(s.y.sum()), stable_share=round(s.y.mean(), 3)))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, 'ws24_within_metal_donor.csv'), index=False)
    D[['MOF_name', 'metal', 'y', 'donor', 'frac_donor_carbox', 'frac_donor_N', 'donor_pKa']].to_csv(os.path.join(outdir, 'ws24_donor_class_per_framework.csv'), index=False)
    st = dict(n_frameworks=len(D), n_metals=int(D.metal.nunique()), within_metal_variance_share=round(within, 3),
              metals_with_both_labels=int(((g['mean'] > 0) & (g['mean'] < 1)).sum()), frameworks_in_those=int(g[(g['mean'] > 0) & (g['mean'] < 1)]['size'].sum()),
              azolate_vs_carboxylate=dict(OR=round(r1['OR'], 2), chi2=round(r1['chi2'], 1), p=float('%.2g' % r1['p']), n=r1['n'], metals=r1['metals']),
              Ndonor_vs_carboxylate=dict(OR=round(r2['OR'], 2), chi2=round(r2['chi2'], 1), p=float('%.2g' % r2['p']), n=r2['n']),
              adjusted_OR=round(float(np.exp(b)), 2), adjusted_CI=[round(float(v), 2) for v in np.exp(np.percentile(bs, [2.5, 97.5]))])
    json.dump(st, open(os.path.join(outdir, 'ws24_within_metal_donor_stats.json'), 'w'), indent=1); print(json.dumps(st))
if __name__ == '__main__': main(*sys.argv[1:5])
