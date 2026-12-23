import pandas as pd

AUDIT = 'Data_file_1_evidence_audit.xlsx'
CODED = 'Data_file_2_descriptors_sorbents_credit.xlsx'

def load_audit(path='data/' + AUDIT):
    """Read the audit sheet of Data file 1 (648 audited records).

    'n/a' and 'none' are coded values, not missing data, so pandas' default
    missing-value strings are switched off; only empty cells are missing."""
    D = pd.read_excel(path, sheet_name='audit', keep_default_na=False, na_values=[''])
    for c in ['venue', 'doi', 'note', 'evidence (derived)', 'site_named (derived)']:
        D[c] = D[c].fillna('')
    return D
