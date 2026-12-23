"""Every count and interval reported in the paper, written to stats.json."""
import pandas as pd, sys, os, json
sys.path.insert(0, os.path.abspath("."))
from load_audit import load_audit, CODED
from scipy.stats import spearmanr, mannwhitneyu, kruskal
from math import sqrt
from sitecode import coag_metal

def w(k, n, z=1.96):
    k = int(k); n = int(n)
    if n == 0: return '0/0'
    p = k/n; d = 1+z*z/n; c = (p+z*z/(2*n))/d; h = z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return f"{k}/{n} ({100*p:.0f}%; {max(0,100*(c-h)):.0f}–{min(100,100*(c+h)):.0f}%)"

K = load_audit('data/Data_file_1_evidence_audit.xlsx')
K['site_named'] = K['site_named (derived)'] == 'yes'
S = {}
S['audited'] = len(K)
S['by_source'] = K.record_source.value_counts().to_dict()
S['types'] = K.type_code.value_counts().to_dict(); S['reviews'] = w((K.type_code == 'R').sum(), len(K))
S['records_by_domain'] = K.domain.value_counts().to_dict()
P = K[K.type_code != 'R']; S['primary'] = len(P)
S['primary_domain'] = P.domain.value_counts().to_dict()
S['primary_year'] = {int(k): int(v) for k, v in P.year.value_counts().sort_index().items()}
S['primary_area'] = P.area.value_counts().to_dict()
S['evidence'] = P['evidence (derived)'].value_counts().to_dict()
S['site_primary'] = w(P.site_named.sum(), len(P))
S['site_primary_by_domain'] = {d: f"{int(g.site_named.sum())}/{len(g)}" for d, g in P.groupby('domain')}
S['weak_primary'] = w((P.weak_venue == 'yes').sum(), len(P))
S['code_primary'] = w((P.code_or_data_link == 'yes').sum(), len(P))

def block(Q):
    n = len(Q); o = {'n': n}
    o['split'] = Q.strictest_split.value_counts().to_dict()
    o['random'] = w((Q.strictest_split == 'random').sum(), n)
    o['not_stated'] = w((Q.strictest_split == 'not stated').sum(), n)
    o['random_or_ns'] = w(Q.strictest_split.isin(['random', 'not stated']).sum(), n)
    o['temporal'] = w((Q.strictest_split == 'temporal').sum(), n)
    o['grouped_ext'] = w(Q.strictest_split.isin(['grouped', 'external']).sum(), n)
    for f in ['proc', 'comp', 'coord', 'learn']: o['feat_'+f] = w((Q.feature_type == f).sum(), n)
    o['site'] = w(Q.site_named.sum(), n)
    r2 = pd.to_numeric(Q.best_test_R2, errors='coerce'); npts = pd.to_numeric(Q.n_points, errors='coerce')
    o['r2_reported'] = int(r2.notna().sum()); o['r2_ge90'] = w(int((r2 >= 0.9).sum()), int(r2.notna().sum()))
    o['r2_median'] = round(float(r2.median()), 3) if r2.notna().any() else None
    m = r2.notna() & npts.notna()
    if m.sum() > 5:
        rho, p = spearmanr(npts[m], r2[m]); o['spearman_n_r2'] = (round(float(rho), 2), round(float(p), 3), int(m.sum()))
    o['npts_median'] = float(npts.median()) if npts.notna().any() else None; o['npts_reported'] = int(npts.notna().sum())
    o['prosp_mat'] = w((Q.prospective_test == 'material').sum(), n)
    o['prosp_cond'] = int((Q.prospective_test == 'conditions').sum())
    o['prosp_any'] = w(Q.prospective_test.isin(['material', 'conditions']).sum(), n)
    o['code'] = w((Q.code_or_data_link == 'yes').sum(), n)
    o['labels'] = Q.label_source.value_counts().to_dict()
    o['exp_labels'] = int((Q.label_source == 'exp').sum())
    o['measured'] = w(Q.label_source.isin(['exp', 'plant', 'exp/sim']).sum(), n)
    o['computed_labels'] = int(Q.label_source.isin(['sim', 'none']).sum())
    return o

Q = P[P.type_code == 'P']
CG = Q[Q.area == 'Coagulation']
S['coag_metal_identified'] = w(sum(coag_metal(x) for x in CG.coordination_site), len(CG))
S['coag_EC'] = int(CG.coordination_site.astype(str).str.contains('EC|electrode', regex=True).sum())
S['coag_plant_labels'] = int((CG.label_source == 'plant').sum())
S['coag_floc_images'] = int((CG.feature_type == 'learn').sum())
S['P_all'] = block(Q)
S['P_noncoag'] = block(Q[Q.area != 'Coagulation'])
S['P_coag'] = block(CG)
S['P_other_treatment'] = block(Q[(Q.domain == 'Water treatment') & (Q.area != 'Coagulation')])
S['P_by_area'] = {a: block(g) for a, g in Q.groupby('area')}
S['P_by_domain'] = {a: block(g) for a, g in Q.groupby('domain')}
S['P_by_year'] = {str(y): block(g) for y, g in Q.groupby(Q.year.where(Q.year > 2022, 2022))}
S['P_exp'] = block(Q[Q.label_source == 'exp']); S['P_noweak'] = block(Q[Q.weak_venue == 'no'])
S['P_mat_harv'] = block(Q[Q.domain.isin(['Materials', 'Water harvesting'])]); S['P_2025_26'] = block(Q[Q.year >= 2025])
r2 = pd.to_numeric(Q.best_test_R2, errors='coerce')
S['r2_med_random'] = float(r2[Q.strictest_split == 'random'].median()); S['r2_med_ge'] = float(r2[Q.strictest_split.isin(['grouped', 'external'])].median())
S['r2_n_by_split'] = {k: int(r2[Q.strictest_split.isin(v)].notna().sum()) for k, v in {'random': ['random'], 'not stated': ['not stated'], 'temporal': ['temporal'], 'grouped/external': ['grouped', 'external']}.items()}
S['r2_n_by_feature'] = {f: int(r2[Q.feature_type == f].notna().sum()) for f in ['coord', 'comp', 'proc', 'learn']}
S['r2_med_proc'] = float(r2[Q.feature_type == 'proc'].median()); S['r2_med_mat'] = float(r2[Q.feature_type.isin(['comp', 'coord', 'learn'])].median())
S['r2_med_coord'] = float(r2[Q.feature_type == 'coord'].median())
a = r2[Q.feature_type == 'coord'].dropna(); b = r2[Q.feature_type == 'comp'].dropna()
S['mw_coord_vs_comp'] = (len(a), len(b), round(float(mannwhitneyu(a, b).pvalue), 3))
coord = Q[Q.feature_type == 'coord']
S['coord_area'] = coord.area.value_counts().to_dict(); S['coord_sim_labels'] = int(coord.label_source.isin(['sim']).sum())
nc = Q[Q.feature_type != 'coord']; S['noncoord_sim_labels'] = w(nc.label_source.isin(['sim']).sum(), len(nc))
S['coord_ids'] = coord.corpus_id.tolist()
S['ge_ids'] = Q[Q.strictest_split.isin(['grouped', 'external'])].corpus_id.tolist()
S['pm_ids'] = Q[Q.prospective_test == 'material'].corpus_id.tolist()
L = P[P.type_code.isin(['L', 'A', 'G'])]
S['LAG_n'] = len(L); S['LAG_types'] = L.type_code.value_counts().to_dict(); S['LAG_area'] = L.area.value_counts().to_dict()
S['LAG_year'] = {int(k): int(v) for k, v in L.year.value_counts().sort_index().items()}
S['LAG_prosp'] = w(L.prospective_test.isin(['material', 'conditions']).sum(), len(L)); S['LAG_prosp_mat'] = w((L.prospective_test == 'material').sum(), len(L))
S['LAG_code'] = w((L.code_or_data_link == 'yes').sum(), len(L)); S['LAG_site'] = w(L.site_named.sum(), len(L)); S['LAG_weak'] = w((L.weak_venue == 'yes').sum(), len(L))
A_ = L[L.type_code == 'A']; S['A_n'] = len(A_); S['A_exp'] = w(A_.label_source.isin(['exp', 'exp/sim']).sum(), len(A_))
S['A_prosp'] = w(A_.prospective_test.isin(['material', 'conditions']).sum(), len(A_)); S['A_by_area'] = A_.area.value_counts().to_dict()
# Data file 2
X = pd.read_excel('data/' + CODED, sheet_name=None)
d = X['S7_sorbents']; S['sorbents'] = len(d); S['sorbents_by_z'] = {int(k): int(v) for k, v in d.z.value_counts().sort_index().items()}
S['sorbent_alpha_median_by_z'] = {int(z): round(float(g.alpha.median()), 2) for z, g in d.groupby('z')}
S['sorbent_qmax_median_by_z'] = {int(z): round(float(g.qmax.median()), 2) for z, g in d.groupby('z')}
S['sorbent_KW_alpha_p'] = round(float(kruskal(*[g.alpha.values for _, g in d.groupby('z')]).pvalue), 2)
S['sorbent_KW_qmax_p'] = round(float(kruskal(*[g.qmax.values for _, g in d.groupby('z')]).pvalue), 4)
S['sorbents_arid_high'] = int(((d.alpha <= 0.3) & (d.qmax >= 0.6)).sum())
import numpy as np
x = -1/np.log(d.alpha); ratio = d.qmax/(-0.25*x**2+1.75*x)
S['sorbents_above_bound_alpha_le_075'] = int(((ratio > 1) & (d.alpha <= 0.75)).sum()); S['sorbents_alpha_le_075'] = int((d.alpha <= 0.75).sum())
S['sorbent_stability_scored'] = int(d.water_stability_score_source.notna().sum())
CR = X['S8_credit']; LL = CR[~CR.study.str.contains('A-Lab')]
S['agents'] = len(LL); S['agents_decisive'] = LL.decisive.replace({'Optimiser + human': 'Optimiser'}).value_counts().to_dict()
E = LL[LL.experimental == True]; S['agents_experimental'] = len(E)
S['agents_experimental_opt_or_human'] = int(E.decisive.str.contains('Optimiser|Human').sum())
S['agents_baseline'] = int(sum(str(v) not in ('nan', 'Not reported', 'Random start only') for v in LL['LLM-free baseline or ablation']))
json.dump(S, open('stats.json', 'w'), indent=1, default=str, ensure_ascii=False)
for k, v in S.items():
    if not k.startswith('P_by'): print(k, ':', v)
print('--- by area')
for a, o in S['P_by_area'].items(): print(a, o['n'], '| rand', o['random'], '| ns', o['not_stated'], '| ge', o['grouped_ext'], '| coord', o['feat_coord'], '| site', o['site'], '| pm', o['prosp_mat'], '| code', o['code'])
