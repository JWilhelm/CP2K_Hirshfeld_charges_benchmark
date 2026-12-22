#!/usr/bin/env python3
"""GAPW: CP2K partitions the soft density on the grid and gives the electrons Q_A of the hard minus soft density of atom A
to atom A. This script applies the same rule outside of CP2K: soft density from soft_density_cube.inp, Q_A from ONE printed
result (GAUSSIAN ATOMIC one_step), then the other seven results of each case are predicted and compared with the output.
usage: check_gapw_hard_density.py <label of a build>   -> one line per case, largest difference in electrons (one core)"""
import glob
import os
import re
import sys

import numpy as np

from make_table import printed_charges
from reference_charges import CONVERGED, populations, read_cube, summed_shapes

label = sys.argv[1]
for folder in sorted(glob.glob("cases/*/GAPW*")):
    cube = [f for f in glob.glob(f"{folder}/soft_density_cube-*DENSITY-1_0.cube") if "SPIN" not in f]
    _, xyz, step, density = read_cube(cube[0])
    dv = float(np.prod(step))
    text = open(f"{folder}/scf.inp").read()
    kinds = [line.split()[0] for line in text[text.index("&COORD"):text.index("&END COORD")].split("\n")[1:-1]]
    real = [i for i, kind in enumerate(kinds) if "ghost" not in kind]
    elements = [kinds[i] for i in real]
    out = open(f"{folder}/{label}_1_ranks/GAUSSIAN_MULLIKEN_one_step.out").read()
    rows = out[out.index("Hirshfeld Charges"):].split("\n")[3:3 + len(kinds)]
    mulliken = np.array([float(rows[i].split()[3]) for i in real])  # column Ref Charge
    out = open(f"{folder}/{label}_1_ranks/GAUSSIAN_ATOMIC_one_step.out").read()
    rows = out[out.index("Hirshfeld Charges"):].split("\n")[3:3 + len(kinds)]
    z = np.array([float(rows[i].split()[3]) for i in real])
    hard = None
    differences = []
    for shape, key in (("GAUSSIAN", "gaussian_number"), ("DENSITY", "free_atom")):
        shapes = summed_shapes(key, elements, xyz[real], step, density.shape, "atoms_all_electron" if "all_electron" in folder else "atoms")
        if hard is None:
            printed = np.array(printed_charges(f"{folder}/{label}_1_ranks/GAUSSIAN_ATOMIC_one_step.out")[0])[real]
            hard = z - printed - populations(shapes, z, density, dv)
        for name, start in (("ATOMIC", z), ("MULLIKEN", mulliken)):
            n_atom = populations(shapes, start, density, dv) + hard
            for kind in ("one_step", "iterated"):
                if kind == "iterated":
                    change = 1.0
                    while change > CONVERGED:
                        new = populations(shapes, n_atom, density, dv) + hard
                        change = np.abs(new - n_atom).max()
                        n_atom = new
                q, _ = printed_charges(f"{folder}/{label}_1_ranks/{shape}_{name}_{kind}.out")
                if (shape, name, kind) != ("GAUSSIAN", "ATOMIC", "one_step"):
                    differences.append(float("inf") if isinstance(q, str) else np.abs(np.array(q)[real] - (z - n_atom)).max())
    print(f"{folder:32s} largest difference of the 7 predicted results {max(differences):.4f}   Q_A", " ".join(f"{h:.3f}" for h in hard), flush=True)
