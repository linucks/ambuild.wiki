========================================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================================================================
**Term**                                   **Explanation**
========================================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================================================================
addBondType                                Specifies a bonding rule between two endGroups.
atomMargin                                 The additional distance to be added on to the van der Waals radii of two atoms to determine if they are close enough to clash.
bondAngleMargin                            The tolerance (in degrees) from the ideal of 180 that defines an acceptable bond.
bondMargin                                 Two atoms are considered close enough to bond if they are within the bond length defined for the two atoms +/- the bondMargin.
bondType                                   The bondType as was specified when using the addBondType argument.
boxDim                                     This is a list of three numbers specifying the size of the cell A, B, and C dimensions (given in angstroms, Å). Dimensions are defined from 0 to A, B, or C.
capAtom                                    This is the index of the atom in the .car file that is to be the capAtom (the atom that caps the endGroup and defines the vector that the new bond will be made along) (Figure 4). The capAtom is removed when the new bond is formed and the corresponding endGroup in the other building block may not be in the same position, depending on the type of the two endGroups, which defines the new bond length.
cellEndGroups                              A list of the endGroup types in the cell that the new blocks will be bonded to. If more than one endGroup type is supplied, the endGroup will be randomly chosen from that list. If this is expressed as ‘None’ a random endGroup will be chosen.
center                                     True or False argument asking whether to place the first monomer/block in the centre of the cell or not (if possible).
clashCheck                                 This is a True or False check for clashes between the bond and any atoms that fall within a cylinder of radius clashDist (default = 1.6 Å), centred on the bond axis.
clashDist                                  A float specifying the perpendicular distance from the bond axis that determines if an atom is clashing with the bond. clashDist must be smaller than the cell size to ensure that the atom is visible.
count                                      The maximum number of permissible bonds for a single fragment.
delAtom                                    This optional column specifies an atom that will be removed when the endGroup forms a bond. This can be used to unsaturate an atom on bonding, for example, if the endGroup is the nitrogen of an NH\ :sub:`2` group, one of the hydrogen atoms could act as the capAtom and the other as the delAtom. On bonding to another NH\ :sub:`2` endGroup a N=N double bond would be formed. If the delAtom argument is given as “ -1 ”, or omitted, this means that no atoms should be deleted during bond formation.
deleteBlocksIndices                        Removes blocks from the simulation cell.
deleteBlocksTypes                          This deletes numBlocks of the specified fragment type.
dihedral                                   This optional column specifies the atom that defines the dihedral angle around the bond between two endGroups. This can be used to specify the orientation of molecules when they are attached with a Grow step. If the Dihedral argument is given as “ -1 ”, or omitted, this means that there is no dihedral angle. This is also the dihedral angle about the bond, given in the third column in the .csv file.
doDihedral                                 This asks whether or not to include the dihedral terms (True or False).
doImproper                                 This asks whether or not to include the improper terms (True or False).
doLog                                      This argument (expressed as True or False) specifies if a log file will be created. This is not recommended as it generates lots of data and slows the program.
dump                                       A True or False command asking whether or not to save the current state of the cell at various intervals.
dumpPeriod                                 How often to save the current state of the cell (*e.g.* a dumpPeriod of 20 indicates that the state of the cell should be saved after every 20 steps).
endGroup                                   This is the index of the atom in the .car file that is to be the endGroup (the atoms that form part of the new bond between fragments) (Figure 4). As with the .csv file, the indexing in the car file starts from 0, so if the first atom in the .car file is to be the endGroup, the endGroup column should be 0.
filename                                   the path to the .car file. There will need to be a corresponding .csv file that defines the endGroups and capAtoms *etc.*
filePath                                   The filePath argument gives the location of the .car file containing the cell dimensions and the coordinates of molecules. In this case the molecule will be read in as a static structure that is not moved during any of the MD or geometry optimisation steps. The name of this static will be named after the .car file. When using the filePath argument, the cell dimensions will be taken from the PBC line in the .car file.
fragmentType                               a name that will be used to identify the fragment. This cannot contain the ":" or "-" characters.
growBlocks                                 Growing a building block involves adding a fragment to an existing block in the cell. This is done with the growBlocks command.
growPolymer                                The simplest and most automatic way to create a structure. This builds a linear polymer.
indices                                    A list of the indices of the blocks to be deleted.
integrator                                 The integrator option can be either 'nvt', or 'npt', where 'nvt' runs by default.
joinBlocks                                 The joinBlocks command is used to join existing blocks in the cell together.
length                                     The number of subunits that will be created.
libraryAddFragment                         Creates a cell library containing all the building blocks that will be used in the simulation.
libraryEndGroups                           A list of the endGroup types from the library that will be used to form the bonds. If more than one endGroup type is supplied, the endGroup will be randomly chosen from that list.
maxTries                                   The maximum number of attempts to make when performing a particular function.
mdCycles                                   This is the number of HOOMD-blue MD cycles to run.
monomers                                   The list of Ambuild fragmentTypes (as specified when adding each fragment to the cell using the libraryAddFragment argument-see Section 3.2) that will be joined to create a subunit.
multiple                                   If True, this will remove blocks that contain more than one fragment, if False, this will only remove single-fragment blocks.
nblocks                                    The number of building blocks of that fragmentType to add to the cell.
nohup python **methane**.py > **log**>&1 & Runs Ambuild in the directory of the input script, outputting to a log file. This script will run in the background.
numBlocks                                  This optional variable specifies the number of blocks to remove. If omitted all blocks of the specified fragmentTypes will be removed.
optCycles                                  This is the number of HOOMD-blue optimisation cycles to run.
optimiseGeometry                           Optimises the geometry of the simulation cell.
P                                          The pressure coefficient used in the simulation.
point                                      A list of three floats defining a point around which the centroids of the blocks will be seeded (requires the radius argument).
python **input**.py                        Runs Ambuild in the directory of the input script, outputting to the screen.
python **input**.py > **log**>&1           Runs Ambuild in the directory of the input script, outputting to a log file.
quiet                                      This asks whether the normal HOOMD-blue runtime output should be printed to the screen (False) or not (True).
radius                                     A single float specifying the radius of a sphere around the point within which the centroids of the building blocks will be seeded (requires the point argument).
random                                     Whether to build up the polymer deterministically or stochastically, but where the final ratio of fragments will approach that specified in ratio. Expressed as True or False.
ratio                                      A list of integers specifying the number of each type in the subunit. This list should be as long as the list of monomers.
rCut                                       This is the van der Waals cut-off distance used (angstroms).
rigidBody                                  This asks whether to do a rigid-body (True) or all-atom (False) optimisation.
runMD                                      Runs a molecular dynamics simulation on the cell contents.
runMDAndOptimise                           This runs a very short optimisation loop to stabilise the structure, then runs an MD simulation, before running a full geometry optimisation to convergence (if possible).
save                                       This saves all of the deleted blocks so they can be re-added with the restoreBlocks command.
seed                                       The seed command is used to seed the system with molecular building blocks.
selfBond                                   This is a True or False check that asks whether or not a block should be allowed to bond to itself, with a default of True.
Solvent                                    This optional variable can be used to specify that this fragmentType is solvent and so won't be clash-checked in Zip steps.
T                                          The temperature coefficient used in the simulation (this doesn’t directly relate to a temperature in Kelvin and is reliant on a number of factors).
toGrow                                     Specifies the number of blocks to add.
toJoin                                     The number of blocks to join.
Type                                       This is a string (starting with a letter) that names the endGroup. This is used to specify bonding rules and to control which endGroups in which building blocks are bonded in Grow or Join steps (see sections 5.1 and 5.2).
ab_util.py                                 In order to extract coordinates the ab_util.py script (/opt/ambuild.git/ambuild/ab_util.py) can be used. The script should be called with the path to the .pkl file as the first argument. The util script will then create a .xyz file of the coordinates and a .cml file suitable for viewing with Avogadro2.
ab_util.py -b                              The ab_util script also accepts a “--blocks” or “-b” argument, which tells the script to write out separate files for each block in the cell.
ab_util.py -f                              The ab_util script also accepts a “--fragments” or “-f” argument, which tells the script to write out files for each fragment separately.
zipBlocks                                  The zipBlocks command joins existing building blocks in the cell by changing the bondMargin and bondAngleMargin parameters that were specified when the cell was created, and then looping over all the free endGroups to see if any more can bond with the new parameters (Figure 6). The blocks remain stationary in this step, unlike in the joinBlocks argument.
zone                                       A list of six floats specifying a box within the cell within which the centroids of the blocks will be seeded.
========================================== ===============================================================================================================================================================================================================================================================================================================================================================================================================================================================================================================
