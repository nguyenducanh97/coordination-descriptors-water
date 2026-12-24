Figure numbers in this file are those in use when the scripts were written; the main README gives the numbers of the submitted manuscript.
Figures 9 and 12 and the linker key of Fig. 6e (added 12 Dec 2026).
figAWH.py    Fig. 9: design charts for sorbent water harvesting from the characteristic curve (A* = -R T_ref ln alpha; night loading,
             day unloading against the condenser, Qst ~ dHvap + A*), applied to the 301 sorbents of Data file 2, sheet S7_sorbents.
             Saturation pressure: IAPWS-95 auxiliary equation (Wagner and Pruss 2002). Writes the source-data workbook of Fig. 9.
figSPEC.py   Fig. 12: Al(III) and Fe(III) speciation features (precipitated fraction, n_OH, z_diss, dissolved metal) from dose and pH,
             with hydrolysis constants of Brown and Ekberg (2016), amorphous Al(OH)3 from Stumm and Morgan (1996) and pKa values of
             NIST SRD 46; writes the source-data workbook of Fig. 12. Method: Supplementary Information, Section S2.
fig5e.py     Fig. 6e with the skeletal formulae of the four BTB-X linkers.
nf.py        plotting style shared with ../newfigs; M() writes plain labels and records sub/superscript ranges (F_*_ss.json), which
             are applied as character formatting so that every label stays one editable text object.
transp2.py   makes renders fully transparent: every connected region of background white (outer background and enclosed pores)
             becomes transparent, small white features (H atoms, highlights) are kept; *_tr.png are the renders used in the figures.
structures_spec/  build.py writes idealised coordinates (Al-O 1.90 A octahedral, 1.77 A tetrahedral) of [Al(H2O)6]3+, the
             edge-sharing dimer, a gibbsite-like hydroxide sheet and Al(OH)4-; *_p.vesta are the polyhedral VESTA scenes and
             *_pa.png the exported renders (outer background removed, transp.py) and *_tr.png the fully transparent renders (transp2.py).
renders/     polyhedral renders of MOF-801 (dry and hydrated, from the CIFs listed in the Fig. 8 caption) and of Al13 used in Figs. 9a and 12a.
