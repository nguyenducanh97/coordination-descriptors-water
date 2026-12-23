#!/bin/sh
# Recompute every statistic and redraw every chart panel from the two data files.
set -e
python audit_checks.py data/Data_file_1_evidence_audit.xlsx
python stats.py
cd figs
python figs.py
python fig37_s4.py
python fig3ef.py
python fig4d_lamof.py   # Fig. 4d, LAMOF series (data/lamof_zheng2023.csv)
python f56.py
python fs5.py
python fs6.py
cd ../fig9
python fig9.py
cd ../fig5
python fig5.py          # Fig. 5 and its source-data workbook; needs PyMuPDF
cd ..
python make_source_data.py "Source data"
cp "fig5/Figure 5.xlsx" "Source data/"
cd newfigs             # Figs. 3, S6 and 13 and their source-data workbooks
python fig3.py
python fig8.py
python fig11.py
cp "Figure 3.xlsx" "Figure S6.xlsx" "Figure 13.xlsx" "../Source data/"
cd ..
# Optional: descriptor-ablation benchmark (Table S16). Needs scikit-learn, threadpoolctl and ASE, and WS24
# (Zenodo record 12110918: features.zip -> features/features_and_labels.csv; data_sets.zip -> WS24s/CIFs and WS14s/CIFs) downloaded by the user:
# python per_framework_descriptors.py path/to/cifs ws24_per_framework_descriptors.csv
# python descriptor_ablation.py path/to/features_and_labels.csv ws24_per_framework_descriptors.csv data/Data_file_2_descriptors_sorbents_credit.xlsx ablation
# python within_metal_donor.py path/to/features_and_labels.csv ws24_per_framework_descriptors.csv data/Data_file_2_descriptors_sorbents_credit.xlsx ablation
