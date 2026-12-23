# Data and code for: Teaching AI the metal–ligand bond: coordination descriptors for water harvesting and treatment materials

Duc Anh Nguyen, Hongrae Im and Am Jang, Department of Global Smart City, Sungkyunkwan University (SKKU). Coordination Chemistry Reviews (submitted).

## Files
- `Data_file_1_evidence_audit.xlsx`: evidence audit of the 648 audited records (584 primary studies and 64 reviews). Sheets: README (column definitions and conventions), audit (one row per record, coded from the full text), corrections (the records recoded after a further reading in December 2026, with old and new values), excluded (the 161 records not retrieved or excluded at eligibility, with route, stage and reason) and search_and_flow (the nine OpenAlex queries and the record flow).
- `Data_file_2_descriptors_sorbents_credit.xlsx`: metal-ion descriptors (main-text Table 3, sheet Table3_metal_nodes); linker descriptors (Table S6); 301 compiled water sorbents with step position, capacity and the original publication of each isotherm (Table S7); the agent credit-attribution matrix (Table S8); the results of the descriptor-ablation benchmark (Table S16, sheet S16_ablation); the per-framework coordination descriptors of the WS24 structures (sheet S16_framework_descriptors); the within-metal donor analysis plotted in Fig. 2d (sheet S16_within_metal_donor); the surface areas after acid, base, water and steam treatments plotted in Fig. 2f (sheet pH_window_Leus2016, from Leus et al., Microporous Mesoporous Mater. 226 (2016) 110); and the step positions, uptakes and linker chemistry of the LAMOF series plotted in Fig. 6d (sheet LAMOF_Zheng2023, from Zheng et al., J. Am. Chem. Soc. 145 (2023) 28284). Sheet README defines every column and gives sources.
- `Source_data/`: the source data of every figure, one Excel file per figure and one sheet per data panel.
- `scripts/`: Python scripts that compute every count and interval reported in the paper and draw the chart panels of Figs. 1-13 and S1-S7 from the two data files, with the structure files used for the molecular models of Figs. 11a and 12a, the design-chart (Fig. 9) and speciation (Fig. 12) calculations, the rule-based consistency checks of the audit and the descriptor-ablation benchmark.

## Record flow
- Database search (OpenAlex, nine queries, 2019-2026, searched from December 2025 and last updated 3-5 December 2026): 2,286 unique records; 289 removed before screening (242 errata, paratext and datasets; 47 duplicates of records identified by other methods); 1,997 screened on title and abstract (1,309 excluded, 22 duplicate versions); 666 sought in full text (15 not retrieved, 70 excluded after assessment); 581 included.
- Other methods (targeted searches and citation chaining): 143 assessed (73 outside the scope, 3 preprints without a peer-reviewed version); 67 included.
- Audited: 648 records (584 primary studies and 64 reviews).

## Contents of scripts/
- `audit_checks.py`: 20 rule-based consistency checks on Data file 1 (controlled vocabularies, required fields of predictive studies, derived evidence level against label source and prospective test, R2 <= 1, unique identifiers and DOIs, years 2019-2026); exits with status 1 if any check fails.
- `per_framework_descriptors.py`: per-framework coordination descriptors (coordination number, donor type and donor pKa, bridging and terminal inorganic O, node nuclearity and periodicity, metal density) from the WS24 CIFs (data_sets.zip of Zenodo record 12110918, folders WS24s/CIFs and WS14s/CIFs); needs ASE. Output = sheet S16_framework_descriptors of Data file 2.
- `descriptor_ablation.py`: descriptor-ablation benchmark of Table S16. Trains gradient-boosted trees and regularised linear models with and without the per-metal descriptors of main-text Table 3 and the per-framework descriptors, under random, leave-one-metal-out and leave-one-cluster-out splits, with oxidation-state and k_ex sensitivity tests, on WS24 water-stability labels (Terrones et al., J. Am. Chem. Soc. 146 (2024) 20333; features.zip of Zenodo record 12110918) and on the step positions of the 301 sorbents of Table S7; writes descriptor_ablation_results.csv and descriptor_ablation_coverage.csv.
- `within_metal_donor.py`: within-metal comparison of water stability by donor class (azolate, carboxylate, other N-donor, mixed) in the 944 single-metal WS24 frameworks, with a Mantel-Haenszel test stratified by metal and a logistic model with metal fixed effects and pore descriptors (Fig. 2d, SI S1); needs the WS24 features and ws24_per_framework_descriptors.csv; output = sheet S16_within_metal_donor of Data file 2.
- `load_audit.py`: reads the audit sheet of Data file 1 ("n/a" and "none" are coded values, not missing data).
- `stats.py`: computes every count and interval reported in the paper and writes `stats.json`.
- `sitecode.py`: rules used for the derived columns (named coordination site; coagulant metal identified).
- `figs/`: chart panels, written to `figs/art/` (PDF) and `figs/preview/` (PNG). `figs.py` draws Figs. 1a (right), 1b, 1c, 4b-e, 10g, 10h, S1, S2a-d, S3 and S4; `fig37_s4.py` draws Figs. 2b-d, 8b-e and S5; `fig3ef.py` draws Figs. 2e and 2f; `fig4d_lamof.py` draws Fig. 6d (from `data/lamof_zheng2023.csv`); `f56.py` draws Figs. 6b and 7b-d; `fs5.py` draws Fig. S7 and `fs6.py` an earlier version of Fig. 5a. Shared helpers are in `common.py`, `data.py` and `viol.py`; each script also writes the values behind every panel to `figs/source/` and `fig9/source/`.
- `fig9/fig9.py`: Fig. 11 (coagulation), using `fig9/structures_png/` for panel a.
- `fig5/fig5.py`: Fig. 5 (practices, inputs, descriptor studies and metals of the 502 predictive studies), computed from Data file 1; also writes its source-data workbook. The metals of panel d are read from the coded coordination site with the patterns given in the script. Needs PyMuPDF.
- `newfigs/`: Figs. 3, S6 and 13 (`fig3.py`, `fig8.py`, `fig11.py`), with the fragments cut from experimental CIFs (`fragments.py`) and the VESTA scene tools; see `newfigs/README.txt`.
- `charts_v13/`: Fig. 9 (`figAWH.py`, design charts for sorbent water harvesting from the characteristic curve), Fig. 12 (`figSPEC.py`, Al(III) and Fe(III) speciation features from dose and pH; method in Section S2 of the Supplementary Information) and the linker key of Fig. 6e (`fig5e.py`), with the idealised Al(III) structures and VESTA scenes of Fig. 12a; see `charts_v13/README.txt`.
- Script and output file names keep the figure numbers in use when each script was written; the numbers given here are those of the submitted manuscript.
- `structures/`: idealised coordinates (`.xyz`) and VESTA files (`.vesta`) of the Al(III) and Fe(III) hydrolysis species in Fig. 11a: [M(H2O)6]3+, [M(OH)(H2O)5]2+, the Al13 Keggin cation, the [Fe2(OH)2(H2O)8]4+ dimer and Al(OH)3(am) and ferrihydrite-like sheet fragments.
- `make_source_data.py`: collects those values into one Excel file per figure (`Source data/Figure 1.xlsx` ... `Figure S7.xlsx`), one sheet per data panel; the scripts in `newfigs/` and `charts_v13/` write the workbooks of Figs. 3, 6e, S6, 9, 12 and 13 themselves. `Source_data/` holds the workbooks of all 13 main and 7 supplementary figures.
- `data/`: the two data files and `coag_setting.csv` (setting of each coagulation study, by corpus_id: plant operation, jar tests or electrocoagulation).

## Notes
- Only peer-reviewed records read in full are audited. Statistics describe the literature that the search terms reach.
- Sorbent step positions and capacities in Table S7 were taken from the public database released with Oppenheim & Dincă, J. Am. Chem. Soc. 146 (2024) 20615 (https://doi.org/10.1021/jacs.4c02743); node charges were assigned in this work, and each entry is cited to the original publication that reported the isotherm.
- Licence: CC BY 4.0.


## Additional data
`Additional_data/` holds the WS24 files used here, unpacked into folders (CC BY 4.0, Terrones et al.) and links to the other published sources. See `Additional_data/README.md`. The licence of those files and their authors' credit are as stated there.
