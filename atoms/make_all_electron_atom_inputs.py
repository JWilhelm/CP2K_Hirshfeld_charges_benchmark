#!/usr/bin/env python3
"""All-electron free atoms (LDA, DKH2 as inside the Hirshfeld analysis) for the elements of the benchmark and six heavier ones -> atoms_all_electron/<element>/"""
import os

CONFIGURATIONS = {"H": "1s1", "Li": "1s2 2s1", "C": "1s2 2s2 2p2", "N": "1s2 2s2 2p3", "O": "1s2 2s2 2p4", "F": "1s2 2s2 2p5",
                  "Na": "1s2 2s2 2p6 3s1", "Mg": "1s2 2s2 2p6 3s2", "Cl": "1s2 2s2 2p6 3s2 3p5", "Ca": "1s2 2s2 2p6 3s2 3p6 4s2",
                  # heavier atoms, only for the check of the density fit
                  "K": "1s2 2s2 2p6 3s2 3p6 4s1", "Fe": "1s2 2s2 2p6 3s2 3p6 3d6 4s2", "Br": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p5",
                  "Ag": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 5s1", "Cs": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 5s2 5p6 6s1",
                  "Au": "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 4f14 5s2 5p6 5d10 6s1"}
for element, configuration in CONFIGURATIONS.items():
    os.makedirs(f"atoms_all_electron/{element}", exist_ok=True)
    with open(f"atoms_all_electron/{element}/atom.inp", "w") as f:
        f.write(f"""&GLOBAL
  PROGRAM_NAME ATOM
  PROJECT {element}
&END GLOBAL
&ATOM
  ELECTRON_CONFIGURATION {configuration}
  ELEMENT {element}
  &AE_BASIS
    BASIS_TYPE GEOMETRICAL_GTO
  &END AE_BASIS
  &METHOD
    METHOD_TYPE KOHN-SHAM
    RELATIVISTIC DKH(2)
    &XC
      &XC_FUNCTIONAL PADE
      &END XC_FUNCTIONAL
    &END XC
  &END METHOD
  &PRINT
    &FIT_DENSITY
      NUM_GTO 8
    &END FIT_DENSITY
    &ORBITALS
      XMGRACE T
    &END ORBITALS
  &END PRINT
&END ATOM
""")
