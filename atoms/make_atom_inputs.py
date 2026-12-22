#!/usr/bin/env python3
"""Inputs of free, neutral, spherical atoms for the ATOM code of CP2K: same setup as the atomic density inside
the Hirshfeld analysis (LDA, no confinement, geometric Gaussian basis, pseudopotential of the kind).
One atom for every element with a default GTH-PBE pseudopotential. usage: make_atom_inputs.py GTH_POTENTIALS"""
import itertools
import os
import re
import sys

SYMBOLS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr
Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re
Os Ir Pt Au Hg Tl Pb Bi Po At Rn""".split()
AUFBAU = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (4, 0), (3, 2), (4, 1), (5, 0), (4, 2), (5, 1), (6, 0), (4, 3), (5, 2), (6, 1)]

INPUT = """&GLOBAL
  PROGRAM_NAME ATOM
  PROJECT {el}
&END GLOBAL
&ATOM
  CORE {core}
  ELECTRON_CONFIGURATION {conf}
  ELEMENT {el}
  &METHOD
    METHOD_TYPE KOHN-SHAM
    &XC
      &XC_FUNCTIONAL PADE
      &END XC_FUNCTIONAL
    &END XC
  &END METHOD
  &POTENTIAL
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    POTENTIAL_NAME {pot}
    PSEUDO_TYPE GTH
  &END POTENTIAL
  &PP_BASIS
    BASIS_TYPE GEOMETRICAL_GTO
  &END PP_BASIS
  &PRINT
    &FIT_DENSITY
      NUM_GTO 8
    &END FIT_DENSITY
    &ORBITALS
      XMGRACE T
    &END ORBITALS
  &END PRINT
&END ATOM
"""

lines = open(sys.argv[1]).read().split("\n")
for i, line in enumerate(lines):
    words = line.split()
    if len(words) < 2 or line.startswith("#") or words[0] not in SYMBOLS or "GTH-PBE" not in words[1:]:
        continue
    el, pot = words[0], words[1]
    valence = [int(x) for x in re.sub("#.*", "", lines[i + 1]).split()]
    electrons_left = SYMBOLS.index(el) + 1
    total = [0, 0, 0, 0]
    for n, l in AUFBAU:
        filled = min(electrons_left, 2 * (2 * l + 1))
        total[l] += filled
        electrons_left -= filled
    # closed core shells of each l: closest to total - valence, with exactly Z - Z_valence electrons
    full = [2, 6, 10, 14]
    val = (valence + [0, 0, 0, 0])[:4]
    ncore = SYMBOLS.index(el) + 1 - sum(val)
    fits = [n for n in itertools.product(range(7), range(6), range(4), range(2)) if sum(n[l] * full[l] for l in range(4)) == ncore]
    fits.sort(key=lambda n: sum(abs(total[l] - val[l] - n[l] * full[l]) for l in range(4)))
    core, conf = [], []
    for l, letter in enumerate("spdf"):
        core += [f"{l + 1 + k}{letter}{full[l]}" for k in range(fits[0][l])]
        n = l + 1 + fits[0][l]
        while val[l] > 0:
            conf.append(f"{n}{letter}{min(val[l], full[l])}")
            val[l] -= min(val[l], full[l])
            n += 1
    core = " ".join(core) if core else "none"
    os.makedirs(f"atoms/{el}", exist_ok=True)
    with open(f"atoms/{el}/atom.inp", "w") as f:
        f.write(INPUT.format(el=el, pot=pot, core=core, conf=("CORE " if core != "none" else "") + " ".join(conf)))
