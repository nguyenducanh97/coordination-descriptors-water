"""Descriptor-ablation benchmark for the coordination-descriptor framework (Table 2; Tables S5, S16; Section 10.1).

Questions
  1. Do the tabulated per-metal descriptors of Table 3 (first hydrolysis constant log K11 and water-exchange
     rate constant k_ex) improve prediction for metals that a model has not seen?
  2. Do per-framework versions of the Table 2 quantities, computed from the crystal structures
     (per_framework_descriptors.py: node nuclearity and periodicity, bridging inorganic O, terminal aqua/hydroxo O,
     coordination number, donor type and donor pKa, metal density), do better?
  3. Are the answers robust to the model (gradient-boosted trees vs regularised linear models), to the missing
     k_ex values (log K11 alone; complete-case subsets) and to the oxidation states assumed for WS24?

Datasets
  WS24 (Terrones et al., J. Am. Chem. Soc. 146 (2024) 20333; Zenodo record 12110918; not redistributed):
    features/features_and_labels.csv and the CIFs of data_sets/WS24s and data_sets/WS14s. Target: stable
    (Burtch label 3 or 4) versus unstable (1 or 2). Frameworks whose metal-centred RACs average over two metals,
    or whose centre is not a metal, are left out (944 of 1,092 remain).
  The 301 compiled water sorbents of Data file 2 (sheet S7_sorbents). Target: step position alpha.

Feature sets
  B0  geometry + charge/identity baseline (WS24: 11 Zeo++ descriptors, assigned metal charge, depth-0 metal-centred
      and linker-connecting-atom RACs; sorbents: charge, atomic number, Pauling electronegativity, donor, mixed flag)
  B1  B0 + log K11 + log10 k_ex (Table 3; missing where not tabulated)      B1a  B0 + log K11 only
  B2  B0 + per-framework descriptors (WS24 only)                             B3   B2 + log K11 + log10 k_ex
  R0  Zeo++ + all RACs + charge (the feature space of the WS24 study)        R2   R0 + per-framework descriptors
Models
  hgb     scikit-learn HistGradientBoosting, fixed hyperparameters (missing values allowed)
  linear  L2-regularised logistic regression (WS24) or ridge regression (sorbents); median imputation with
          missing-value indicators, standardisation, penalty chosen by inner 5-fold cross-validation on the
          training fold only
Splits: random (5-fold, 5 repeats, predictions averaged), by metal (leave-one-metal-out) and, for WS24, by structural
cluster (leave-one-cluster-out over 20 k-means clusters of the standardised Zeo++ and RAC features; Meredig et al. 2018). Out-of-fold predictions
are pooled; 95% intervals and differences from 1,000 paired bootstrap resamples.
Oxidation-state sensitivity (WS24): (i) as assigned (Fe(III), Co/Ni/Cu/Mn/Zn(II), Ln(III), U as uranyl);
(ii) Fe as Fe(II); (iii) frameworks of Fe, Co, Mn, Cu, Ce and V, whose oxidation state is ambiguous, left out.

Usage: python descriptor_ablation.py <features_and_labels.csv> <ws24_per_framework_descriptors.csv> <Data_file_2.xlsx> <outdir>
"""
import sys, os, warnings, numpy as np, pandas as pd, openpyxl
from threadpoolctl import threadpool_limits
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegressionCV, RidgeCV
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedKFold, KFold, LeaveOneGroupOut
from sklearn.cluster import KMeans
from sklearn.metrics import roc_auc_score, r2_score, mean_absolute_error
warnings.filterwarnings('ignore')
SEED = 20261208
EL = {3:'Li',4:'Be',11:'Na',12:'Mg',13:'Al',19:'K',20:'Ca',21:'Sc',22:'Ti',23:'V',24:'Cr',25:'Mn',26:'Fe',27:'Co',
      28:'Ni',29:'Cu',30:'Zn',31:'Ga',32:'Ge',37:'Rb',38:'Sr',39:'Y',40:'Zr',41:'Nb',42:'Mo',44:'Ru',45:'Rh',46:'Pd',
      47:'Ag',48:'Cd',49:'In',50:'Sn',51:'Sb',55:'Cs',56:'Ba',57:'La',58:'Ce',59:'Pr',60:'Nd',62:'Sm',63:'Eu',64:'Gd',
      65:'Tb',66:'Dy',67:'Ho',68:'Er',69:'Tm',70:'Yb',71:'Lu',72:'Hf',73:'Ta',74:'W',78:'Pt',79:'Au',80:'Hg',81:'Tl',
      82:'Pb',83:'Bi',92:'U'}
OX = {'Li':1,'Na':1,'K':1,'Rb':1,'Cs':1,'Ag':1,'Be':2,'Mg':2,'Ca':2,'Sr':2,'Ba':2,'Mn':2,'Co':2,'Ni':2,'Cu':2,'Zn':2,
      'Cd':2,'Hg':2,'Pb':2,'U':2,'Al':3,'Sc':3,'Cr':3,'Fe':3,'Ga':3,'Y':3,'In':3,'Sb':3,'Bi':3,'Ti':4,'Zr':4,'Hf':4}
for ln in ['La','Ce','Pr','Nd','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm','Yb','Lu']: OX[ln] = 3
S5MAP = {'Zn':'Zn2+','Cu':'Cu2+','Co':'Co2+','Zr':'Zr4+','Ni':'Ni2+','Mg':'Mg2+','Al':'Al3+','La':'La3+',
         'Fe':'Fe3+','Cr':'Cr3+','U':'UO2 2+','Hf':'Hf4+','Ti':'Ti4+','Bi':'Bi3+'}
AMBIG = {'Fe','Co','Mn','Cu','Ce','V'}
ZN = {v:k for k,v in EL.items()}
CHI = {'Zr':1.33,'Zn':1.65,'Al':1.61,'Co':1.88,'Cr':1.66,'Ni':1.91,'Cu':1.90,'Cd':1.69,'Ti':1.54,'Hf':1.30,'Fe':1.83,
       'La':1.10,'Mn':1.55,'Mg':1.31,'Y':1.22,'In':1.78,'Ga':1.81,'V':1.63,'Dy':1.22,'Pb':2.33,'Er':1.24,'Ba':0.89,
       'Ce':1.12,'Eu':1.20}
PF = ['cn_mean','frac_donor_N','frac_donor_carbox','donor_pKa','mu_O_per_M','term_O_per_M','node_nuclearity',
      'node_extended','metal_density']

def sheet(wb, name):
    r = list(wb[name].iter_rows(values_only=True)); return pd.DataFrame(r[1:], columns=r[0])
def s5_values(s5, ion):
    if not ion or ion not in s5.index: return np.nan, np.nan
    k11 = s5.loc[ion, 'logK11']; kex = s5.loc[ion, 'kex_s-1']
    return (float(k11) if pd.notna(k11) else np.nan), (np.log10(float(kex)) if pd.notna(kex) else np.nan)

def make(kind, task):
    if kind == 'hgb':
        return (HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=10,
                                               l2_regularization=1.0, random_state=SEED) if task == 'clf' else
                HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, max_leaf_nodes=8, min_samples_leaf=10,
                                              l2_regularization=1.0, random_state=SEED))
    imp = SimpleImputer(strategy='median', add_indicator=True, keep_empty_features=True)
    est = (LogisticRegressionCV(Cs=np.logspace(-3, 2, 11), cv=5, max_iter=5000, scoring='roc_auc') if task == 'clf'
           else RidgeCV(alphas=np.logspace(-3, 4, 15)))
    return make_pipeline(imp, StandardScaler(), est)

def oof(kind, task, X, y, split, groups, reps=5):
    pred = (lambda m, A: m.predict_proba(A)[:, 1]) if task == 'clf' else (lambda m, A: m.predict(A))
    if split in ('metal', 'cluster'):
        P = np.zeros(len(y))
        for tr, te in LeaveOneGroupOut().split(X, y, groups): P[te] = pred(make(kind, task).fit(X.iloc[tr], y[tr]), X.iloc[te])
        return P
    P = np.zeros((reps, len(y)))
    for r in range(reps):
        cv = StratifiedKFold(5, shuffle=True, random_state=r) if task == 'clf' else KFold(5, shuffle=True, random_state=r)
        for tr, te in cv.split(X, y): P[r, te] = pred(make(kind, task).fit(X.iloc[tr], y[tr]), X.iloc[te])
    return P.mean(0)

def boot(y, p, base=None, f=roc_auc_score, B=1000):
    rng = np.random.default_rng(SEED); n = len(y); a = []; d = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        if f is roc_auc_score and len(np.unique(y[i])) < 2: continue
        a.append(f(y[i], p[i]))
        if base is not None: d.append(f(y[i], p[i]) - f(y[i], base[i]))
    lo, hi = np.percentile(a, [2.5, 97.5]); dl, dh = (np.percentile(d, [2.5, 97.5]) if d else (np.nan, np.nan))
    return lo, hi, dl, dh

def run(rows, ds, sub, S, ycol, task, splits, kinds, sets, FS, baseof, gcol='metal'):
    y = S[ycol].values.astype(float if task == 'reg' else int); g = S[gcol].values; f = roc_auc_score if task == 'clf' else r2_score
    for split in splits:
        for kind in kinds:
            P = {k: oof(kind, task, S[FS[k]].astype(float), y, split, g) for k in sets}
            if task == 'reg' and split in ('metal', 'cluster'):
                Pn = np.zeros(len(y))
                for tr, te in LeaveOneGroupOut().split(S, y, g): Pn[te] = y[tr].mean()
                P['mean'] = Pn
            for k, p in P.items():
                b = baseof.get(k); lo, hi, dl, dh = boot(y, p, P[b] if b in P else None, f)
                rows.append(dict(dataset=ds, subset=sub, split=split, model=kind, features=k, n=len(y), groups=len(set(g)),
                                 metric='ROC-AUC' if task == 'clf' else 'R2', value=round(f(y, p), 3), ci_low=round(lo, 3),
                                 ci_high=round(hi, 3), base=(b if b in P else ''),
                                 delta=(round(f(y, p) - f(y, P[b]), 3) if b in P else np.nan),
                                 delta_ci_low=round(dl, 3), delta_ci_high=round(dh, 3),
                                 MAE=(round(mean_absolute_error(y, p), 3) if task == 'reg' else np.nan)))
            print(ds, sub, split, kind, {k: round(f(y, p), 3) for k, p in P.items()}, flush=True)

def ws24_frame(ws_csv, pf_csv, s5, fe='Fe3+'):
    ws = pd.read_csv(ws_csv); pf = pd.read_csv(pf_csv)
    zz = np.sqrt(ws['mc-Z-0-all']); zr = np.round(zz); single = np.abs(zz - zr) < 0.02
    ws = ws.assign(metal=[EL.get(int(r), 'other') if s else 'mixed' for r, s in zip(zr, single)])
    m5 = dict(S5MAP); m5['Fe'] = fe
    ox = dict(OX); ox['Fe'] = int(fe[2])
    vals = [s5_values(s5, m5.get(m)) for m in ws.metal]
    ws = ws.assign(z_assumed=ws.metal.map(ox), logK11=[v[0] for v in vals], log_kex=[v[1] for v in vals],
                   y=(ws.water_label >= 3).astype(int)).merge(pf[['MOF_name'] + PF], on='MOF_name', how='left')
    return ws[ws.z_assumed.notna()].reset_index(drop=True), ws

def main(ws_csv, pf_csv, xlsx, outdir):
    os.makedirs(outdir, exist_ok=True)
    wb = openpyxl.load_workbook(xlsx, data_only=True)
    s5 = sheet(wb, 'Table3_metal_nodes'); s5 = s5[s5.ion.notna()].set_index('ion')
    rows = []; info = {}
    with threadpool_limits(1):
        # ---------------- 301 sorbents
        s7 = sheet(wb, 'S7_sorbents'); s7 = s7[s7.material.notna()].reset_index(drop=True)
        m1 = s7.metal.str.split(',').str[0].str.strip()
        ions = [(f'{m}{z}+' if (',' not in mm and f'{m}{z}+' in s5.index) else '') for m, z, mm in zip(m1, s7.z, s7.metal)]
        vals = [s5_values(s5, i) for i in ions]
        s7 = s7.assign(mixed=s7.metal.str.contains(',').astype(int), Zatom=m1.map(ZN), chi=m1.map(CHI),
                       donorN=s7.donor.map(lambda d: np.nan if not isinstance(d, str) else (1.0 if d == 'N' else 0.0 if d == 'O' else 0.5)),
                       logK11=[v[0] for v in vals], log_kex=[v[1] for v in vals])
        FSs = {'B0': ['z','Zatom','chi','donorN','mixed'], 'B1': ['z','Zatom','chi','donorN','mixed','logK11','log_kex'],
               'B1a': ['z','Zatom','chi','donorN','mixed','logK11']}
        bs = {'B1': 'B0', 'B1a': 'B0'}
        info['sorbents'] = dict(n=len(s7), metals=s7.metal.nunique(), k11=int(s7.logK11.notna().sum()), kex=int(s7.log_kex.notna().sum()),
                                donor=int(s7.donorN.notna().sum()))
        run(rows, '301 sorbents step position', 'all 301 sorbents', s7, 'alpha', 'reg', ['random','metal'], ['hgb','linear'], ['B0','B1','B1a'], FSs, bs)
        run(rows, '301 sorbents step position', 'log K11 tabulated', s7[s7.logK11.notna()].reset_index(drop=True), 'alpha', 'reg', ['metal'], ['hgb','linear'], ['B0','B1','B1a'], FSs, bs)
        # ---------------- WS24
        D, ws = ws24_frame(ws_csv, pf_csv, s5)
        GEO = ['Di','Df','Dif','VSA','GSA','VPOV','GPOV','POAV_vol_frac','PONAV_vol_frac','GPOAV','GPONAV']
        ATOM = ['mc-Z-0-all','mc-chi-0-all','mc-T-0-all','mc-S-0-all','lc-Z-0-all','lc-chi-0-all']
        RAC = [c for c in ws.columns if c.startswith(('f-','mc-','D_mc','lc-','D_lc','func-','D_func'))]
        B0 = GEO + ['z_assumed'] + ATOM
        FS = {'B0': B0, 'B1': B0 + ['logK11','log_kex'], 'B1a': B0 + ['logK11'], 'B2': B0 + PF, 'B3': B0 + PF + ['logK11','log_kex'],
              'R0': GEO + RAC + ['z_assumed'], 'R2': GEO + RAC + ['z_assumed'] + PF}
        bw = {'B1': 'B0', 'B1a': 'B0', 'B2': 'B0', 'B3': 'B2', 'R2': 'R0'}
        info['WS24'] = dict(n_all=len(ws), n=len(D), metals=D.metal.nunique(), stable=round(D.y.mean(), 3), k11=int(D.logK11.notna().sum()),
                            kex=int(D.log_kex.notna().sum()), pf_ok=int(D[PF[0]].notna().sum()))
        run(rows, 'WS24 water stability', 'all single-metal MOFs', D, 'y', 'clf', ['random','metal'], ['hgb','linear'], ['B0','B1','B1a','B2','B3'], FS, bw)
        run(rows, 'WS24 water stability', 'all single-metal MOFs', D, 'y', 'clf', ['random','metal'], ['hgb'], ['R0','R2'], FS, bw)
        for sub, S in [('log K11 tabulated', D[D.logK11.notna()]), ('log K11 and k_ex tabulated', D[D.logK11.notna() & D.log_kex.notna()])]:
            run(rows, 'WS24 water stability', sub, S.reset_index(drop=True), 'y', 'clf', ['metal'], ['hgb','linear'], ['B0','B1','B1a','B2'], FS, bw)
        D2, _ = ws24_frame(ws_csv, pf_csv, s5, fe='Fe2+')
        run(rows, 'WS24 water stability', 'Fe assigned as Fe(II)', D2, 'y', 'clf', ['metal'], ['hgb','linear'], ['B0','B1'], FS, bw)
        D3 = D[~D.metal.isin(AMBIG)].reset_index(drop=True)
        run(rows, 'WS24 water stability', 'Fe, Co, Mn, Cu, Ce, V left out', D3, 'y', 'clf', ['metal'], ['hgb','linear'], ['B0','B1','B2'], FS, bw)
        info['WS24']['n_unambiguous'] = len(D3); info['WS24']['metals_unambiguous'] = D3.metal.nunique()
        Z = StandardScaler().fit_transform(D[GEO + RAC].astype(float).fillna(D[GEO + RAC].median()))
        D = D.assign(cluster=KMeans(n_clusters=20, n_init=10, random_state=SEED).fit_predict(Z))
        info['WS24']['clusters'] = 20; info['WS24']['cluster_sizes'] = ' '.join(map(str, sorted(D.cluster.value_counts().tolist())))
        run(rows, 'WS24 water stability', 'all single-metal MOFs', D, 'y', 'clf', ['cluster'], ['hgb','linear'], ['B0','B1','B2','B3'], FS, bw, gcol='cluster')
    R = pd.DataFrame(rows); R.to_csv(os.path.join(outdir, 'descriptor_ablation_results.csv'), index=False)
    pd.DataFrame([dict(dataset=k, **v) for k, v in info.items()]).to_csv(os.path.join(outdir, 'descriptor_ablation_coverage.csv'), index=False)
    return R, info

if __name__ == '__main__':
    main(*sys.argv[1:5])
