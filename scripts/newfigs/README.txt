Figure numbers in this file are those in use when the scripts were written; the main README gives the numbers of the submitted manuscript.
Figures 3, S6 and 13 of the submitted manuscript (fig3.py, fig8.py and fig11.py; added 9 Dec 2026).
fragments.py   cuts coordination fragments (CAU-10 Al-OH chain; Zr6 nodes of MOF-801, MOF-802, MOF-841, DUT-67; Zn-imidazolate of ZIF-8; Zn4O node of MOF-5)
               from experimental CIFs of the WS24 data set (Zenodo 12110918, WS14s/WS24s CIFs) and of MOF-5, keeping crystallographic positions.
xyz2vesta.py, mkvesta2.py, template.vesta   write and style the VESTA scenes; renders/ holds the scenes and the PNGs exported by VESTA.
nf.py, chem2d.py   plotting style and 2D skeletal helpers.  fig3.py, fig8.py, fig11.py draw the figures and write their source-data workbooks.
Inputs: renders/ and the renders of charts_v13/ and fig9/; k11_share.csv (per-metal stable share and log *K11); ws24_within_metal_auc.csv (within-metal
ROC-AUC of the per-framework descriptors, the values of Figure 13.xlsx, sheet e); and Source data/Figure 8.xlsx sheet e (arid-climate sorbents), which
make_source_data.py writes, so run fig8.py after it. Run the scripts from inside newfigs/ (run_all.sh does this).
