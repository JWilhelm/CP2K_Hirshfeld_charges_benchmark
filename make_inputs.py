#!/usr/bin/env python3
"""Writes all inputs of the Hirshfeld benchmark into cases/<system>/<method>/.
scf.inp: SCF, cube file with the default DENSITY_INCLUDE; density_cube.inp: restart from it, cube file of the full density (used for the reference); <shape>_<reference charge>_<one step or iterated>.inp: restart from it, print the charges.
The set (fixed before the first run): six molecules, three rock-salt crystals, one molecule with a ghost atom."""
import os

SYSTEMS = {  # name: (cell in Angstrom, multiplicity, atoms)
    "H2O": (10.0, 1, [("O", 0, 0, -0.065587), ("H", 0, -0.757136, 0.520545), ("H", 0, 0.757136, 0.520545)]),
    "CH4": (10.0, 1, [("C", 0, 0, 0), ("H", 0.629, 0.629, 0.629), ("H", -0.629, -0.629, 0.629), ("H", -0.629, 0.629, -0.629), ("H", 0.629, -0.629, -0.629)]),
    "CO": (10.0, 1, [("C", 0, 0, 0), ("O", 0, 0, 1.128)]),
    "LiF": (10.0, 1, [("Li", 0, 0, 0), ("F", 0, 0, 1.564)]),
    "formamide": (10.0, 1, [("C", 0, 0.420, 0), ("O", 1.196, 0.246, 0), ("N", -0.940, -0.562, 0), ("H", -0.447, 1.444, 0), ("H", -0.648, -1.526, 0), ("H", -1.920, -0.336, 0)]),
    "OH_radical": (10.0, 2, [("O", 0, 0, 0), ("H", 0, 0, 0.970)]),
    "H2O_ghost": (10.0, 1, [("O", 0, 0, -0.065587), ("H", 0, -0.757136, 0.520545), ("H", 0, 0.757136, 0.520545), ("H_ghost", 0, 0, -1.6)]),
}
CRYSTALS = {"NaCl": ("Na", "Cl", 5.640), "MgO": ("Mg", "O", 4.212), "CaO": ("Ca", "O", 4.811)}
for name, (cation, anion, a) in CRYSTALS.items():
    cat = [(cation, x * a, y * a, z * a) for x, y, z in ((0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0))]
    ani = [(anion, x * a, y * a, z * a) for x, y, z in ((0.5, 0, 0), (0, 0.5, 0), (0, 0, 0.5), (0.5, 0.5, 0.5))]
    SYSTEMS[name] = (a, 1, cat + ani)

METHODS = {  # name: (METHOD, basis set, potential)
    "GPW": ("GPW", "DZVP-MOLOPT-SR-GTH", "GTH-PBE"),
    "GAPW": ("GAPW", "DZVP-MOLOPT-SR-GTH", "GTH-PBE"),
    "GAPW_all_electron": ("GAPW", "Ahlrichs-def2-SVP", "ALL"),
}
COMBINATIONS = [(s, r, c) for s in ("GAUSSIAN", "DENSITY") for r in ("ATOMIC", "MULLIKEN") for c in ("F", "T")]

INPUT = """&GLOBAL
  PRINT_LEVEL LOW
  PROJECT {project}
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    BASIS_SET_FILE_NAME EMSL_BASIS_SETS
    BASIS_SET_FILE_NAME BASIS_pob
    MULTIPLICITY {mult}
    POTENTIAL_FILE_NAME {potfile}
    UKS {uks}
    WFN_RESTART_FILE_NAME scf-RESTART.wfn
    &MGRID
      CUTOFF 400
      REL_CUTOFF 60
    &END MGRID
{prints}    &QS
      EPS_DEFAULT 1.0E-12
      METHOD {method}
    &END QS
    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF 40
      SCF_GUESS {guess}
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_ALL
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-6
        MAX_SCF 10
      &END OUTER_SCF
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC {a} {a} {a}
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
"""
CUBE = """    &PRINT
      &E_DENSITY_CUBE
        DENSITY_INCLUDE TOTAL_DENSITY
        STRIDE 1 1 1
      &END E_DENSITY_CUBE
    &END PRINT
"""
HIRSHFELD = """    &PRINT
      &HIRSHFELD
        REFERENCE_CHARGE {1}
        SELF_CONSISTENT {2}
        SHAPE_FUNCTION {0}
      &END HIRSHFELD
      &MULLIKEN
      &END MULLIKEN
    &END PRINT
"""

for system, (a, mult, atoms) in SYSTEMS.items() if __name__ == "__main__" else ():
    for name, (method, basis, potential) in METHODS.items():
        if name == "GAPW_all_electron" and system in CRYSTALS:
            basis = "pob-DZVP-rev2"  # Ahlrichs-def2-SVP is linearly dependent in the crystals
        kinds = []
        for kind in dict.fromkeys(atom[0] for atom in atoms):
            element = kind.split("_")[0]
            kinds.append(f"    &KIND {kind}\n      BASIS_SET {basis}\n      ELEMENT {element}" +
                         ("\n      GHOST T" if "ghost" in kind else f"\n      POTENTIAL {potential}") + "\n    &END KIND")
        common = dict(mult=mult, uks="T" if mult > 1 else "F", method=method, a=a, kinds="\n".join(kinds),
                      potfile="POTENTIAL" if potential == "ALL" else "GTH_POTENTIALS",
                      coord="\n".join("      {:8s} {:12.6f} {:12.6f} {:12.6f}".format(*atom) for atom in atoms))
        folder = f"cases/{system}/{name}"
        os.makedirs(folder, exist_ok=True)
        with open(f"{folder}/scf.inp", "w") as f:
            f.write(INPUT.format(project="scf", prints=CUBE.replace("        DENSITY_INCLUDE TOTAL_DENSITY\n", ""), guess="ATOMIC", **common))
        with open(f"{folder}/density_cube.inp", "w") as f:
            f.write(INPUT.format(project="density_cube", prints=CUBE, guess="RESTART", **common))
        if method != "GPW":
            with open(f"{folder}/soft_density_cube.inp", "w") as f:
                f.write(INPUT.format(project="soft_density_cube", prints=CUBE.replace("TOTAL_DENSITY", "SOFT_DENSITY"), guess="RESTART", **common))
        for combination in COMBINATIONS:
            label = "{}_{}_{}".format(*combination[:2], "iterated" if combination[2] == "T" else "one_step")
            with open(f"{folder}/{label}.inp", "w") as f:
                f.write(INPUT.format(project=label, prints=HIRSHFELD.format(*combination), guess="RESTART", **common))
