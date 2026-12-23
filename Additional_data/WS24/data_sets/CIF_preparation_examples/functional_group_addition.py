# This script shows how functional
# groups can be added to a CIF.
# Use molSimplify version 1.7.3

import os
from molSimplify.Informatics.MOF.MOF_functionalizer import functionalize_MOF

write_path = 'functionalized_folder/'

if not os.path.exists(write_path):
    os.mkdir(write_path) # Making the folder if it does not exist yet.

# Input CIF should have P1 symmetry.
functionalized_atoms = functionalize_MOF('example_1.cif', write_path, 
    path_between_functionalizations=3, functionalization_limit=1, functional_group='SH')

# Other possible functional groups include -F, -CH3, and -NO2