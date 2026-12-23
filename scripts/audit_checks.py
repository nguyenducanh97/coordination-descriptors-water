"""Rule-based consistency checks on the evidence audit (Data file 1, sheet audit); Section 2.2 and SI S1.

Checks: controlled vocabularies; feature type and split present for every predictive (P) study; derived
evidence level consistent with label source and prospective test; no test R2 above 1; unique identifiers and
DOIs; publication years within the search window. Non-predictive studies may carry model fields where they
train and test a model (for example an LLM extraction study that fits a classifier); those fields are not
used in the statistics of the predictive studies.

Usage: python audit_checks.py data/Data_file_1_evidence_audit.xlsx   (exit status 1 if any check fails)
"""
import sys, pandas as pd

def main(path):
    a = pd.read_excel(path, sheet_name='audit')
    V = {'type_code': {'P','L','A','G','R'}, 'domain': {'Materials','Water harvesting','Water treatment'},
         'label_source': {'exp','exp/sim','none','plant','sim'}, 'feature_type': {'comp','coord','learn','proc'},
         'strictest_split': {'external','grouped','not stated','prospective','random','temporal'},
         'prospective_test': {'conditions','material','none'}, 'code_or_data_link': {'no','yes'}, 'weak_venue': {'no','yes'}}
    P = a.type_code == 'P'; prim = a.type_code != 'R'; ev = a['evidence (derived)']
    doi = a.doi.where(a.doi.str.startswith('https://doi.org/', na=False))
    checks = {f'vocabulary of {c}': a[c].notna() & ~a[c].isin(v) for c, v in V.items()}
    checks.update({
        'predictive study without feature type': P & a.feature_type.isna(),
        'predictive study without split': P & a.strictest_split.isna(),
        'test R2 above 1': a.best_test_R2 > 1,
        'duplicate corpus_id': a.corpus_id.duplicated(keep=False),
        'duplicate DOI': doi.notna() & doi.duplicated(keep=False),
        'year outside 2019-2026': (a.year < 2019) | (a.year > 2026),
        'prospective test but evidence not prospective': prim & a.prospective_test.isin(['material','conditions']) & (ev != 'prospective'),
        'evidence prospective without prospective test': prim & (ev == 'prospective') & ~a.prospective_test.isin(['material','conditions']),
        'evidence measured with simulated or no labels': prim & (ev == 'measured') & a.label_source.isin(['sim','none']),
        'evidence computed with measured labels': prim & (ev == 'computed') & a.label_source.isin(['exp','plant','exp/sim']),
        'review with an evidence level': ~prim & ev.notna(),
        'primary study without site_named': prim & a['site_named (derived)'].isna()})
    bad = 0
    for name, mask in checks.items():
        n = int(mask.sum()); bad += n
        print(f'{name}: {n}' + (f'  corpus_id {a.loc[mask, "corpus_id"].tolist()[:20]}' if n else ''))
    print(f'{len(a)} records, {len(checks)} checks, {bad} failures')
    return bad

if __name__ == '__main__':
    sys.exit(1 if main(sys.argv[1]) else 0)
