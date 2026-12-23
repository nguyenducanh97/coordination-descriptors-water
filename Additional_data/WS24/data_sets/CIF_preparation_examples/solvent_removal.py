# This script removes overlapping atoms
# and floating (unbound) solvent from CIFs.
# Use molSimplify version 1.7.3

from molSimplify.Informatics.MOF.PBC_functions import solvent_removal, overlap_removal

cleaned_path = 'cleaned_example_2.cif'

# Remove overlapping atoms and floating solvent
overlap_removal('example_2.cif', cleaned_path) # Input CIF should have P1 symmetry.
solvent_removal(cleaned_path, cleaned_path)
