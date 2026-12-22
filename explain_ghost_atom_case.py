#!/usr/bin/env python3
"""Why the converged charges of H2O with a ghost atom, GAPW, SHAPE_FUNCTION GAUSSIAN, are 0.014 e off the reference, and
what happens when the ghost atom takes part (REFERENCE_CHARGE MULLIKEN starts with a small positive electron number there).
The iteration is done here outside of CP2K in five variants: full density or soft density, with or without the ghost
atom, hard minus soft electrons Q_A inside or after the iterations. Q_A comes from the printed one-step result.
usage: explain_ghost_atom_case.py (one core; needs the two cube files)"""
import numpy as np

from make_table import printed_charges
from reference_charges import CONVERGED, populations, read_cube, summed_shapes

for method in ("GAPW", "GAPW_all_electron"):
    folder = f"cases/H2O_ghost/{method}"
    _, xyz, step, full = read_cube(f"{folder}/density_cube-TOTAL_ELECTRON_DENSITY-1_0.cube")
    _, _, _, soft = read_cube(f"{folder}/soft_density_cube-ELECTRON_DENSITY-1_0.cube")
    dv = float(np.prod(step))
    elements = ["O", "H", "H", "H"]  # the last atom is the ghost atom with the functions of H
    shapes = summed_shapes("gaussian_number", elements, xyz, step, full.shape, "atoms")

    def table(name):
        out = open(f"{folder}/both_1_ranks/{name}.out").read()
        rows = out[out.index("Hirshfeld Charges"):].split("\n")[3:7]
        return np.array([float(r.split()[3]) for r in rows]), np.array([float(r.split()[4]) for r in rows])

    z, n_one_step = table("GAUSSIAN_ATOMIC_one_step")
    mulliken, _ = table("GAUSSIAN_MULLIKEN_one_step")
    hard = n_one_step - populations(shapes, z, soft, dv)

    def iterate(density, q, ghost):
        weights = mulliken.copy()
        if not ghost:
            weights[3] = 0.0
        while True:
            new = populations(shapes, weights, density, dv) + q
            new[3] = new[3] if ghost else 0.0
            change = np.abs(new - weights).max()
            weights = new
            if change < CONVERGED:
                return weights

    zero = np.zeros(4)
    core = 6.0 if method == "GAPW" else 8.0
    print(method, " Q_A of O H H ghost:", np.round(hard, 4))
    for text, n in (("full density, no ghost atom (= reference)", iterate(full, zero, False)),
                    ("full density, with ghost atom", iterate(full, zero, True)),
                    ("soft density + Q_A in every iteration, no ghost atom (= rule of the pull request)", iterate(soft, hard, False)),
                    ("soft density + Q_A in every iteration, with ghost atom", iterate(soft, hard, True)),
                    ("soft density iterated, Q_A added at the end, with ghost atom (= rule of the current master)", iterate(soft, zero, True) + hard)):
        print(f"  {text:92s} O {core - n[0]:7.3f}  H {1 - n[1]:6.3f}  ghost {-n[3]:7.3f}")
    for label in ("current_master", "both"):
        q = printed_charges(f"{folder}/{label}_1_ranks/GAUSSIAN_MULLIKEN_iterated.out")[0]
        print(f"  {'printed by ' + label:92s} O {q[0]:7.3f}  H {q[1]:6.3f}  ghost {q[3]:7.3f}")
