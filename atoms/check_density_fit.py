#!/usr/bin/env python3
"""Compares the shape functions of SHAPE_FUNCTION DENSITY of 102 free atoms with the density of the atom (ATOM code):
current master: 8 Gaussians, exponents optimised by the ATOM code; pull request: least-squares fit with 40 Gaussians
0.05 * 1.55**i, the first 18 of them are used; if their sum at the nucleus is negative, the 17th coefficient is raised
until the sum has the opposite sign.
misplaced = 1/2 integral |fit - density| over r > 0.5 bohr, in electrons (the core does not matter for the charges);
grid = the smallest value within 4.5 bohr when Gaussians steeper than a limit are skipped, as the real-space grid of
CP2K does with Gaussians narrower than its spacing (worst of all limits above 86 bohr^-2);
tail = electrons in the region beyond 1 bohr where the shape function of the pull request is negative.
usage: atoms/check_density_fit.py (in the main folder, a few seconds)"""
import os
import sys

import numpy as np

sys.path.insert(0, ".")
sys.argv = sys.argv[:1]
from reference_charges import fitted_atom, free_atom

trapz = getattr(np, "trapezoid", None) or np.trapz
exponents = 0.05 * 1.55 ** np.arange(40)
near = np.concatenate([[0.0], np.geomspace(1e-4, 4.5, 4000)])


def least_squares_fit(r, n):
    """coefficients of the 40 Gaussians with the correct number of electrons (as density_fit in atom_fit.F)"""
    w, a = 4 * np.pi * r**2, exponents
    m = np.zeros((41, 41))
    m[:40, :40] = (np.pi / (a[:, None] + a[None])) ** 1.5
    m[:40, 40] = m[40, :40] = (np.pi / a) ** 1.5
    t = [trapz(w * n * np.exp(-x * r**2), r) for x in a] + [trapz(w * n, r)]
    return np.linalg.solve(m, t)[:40]


def value(r, a, c):
    return np.exp(-np.outer(r**2, a)) @ c


def lowest_on_a_grid(a, c):
    return min(value(near, a[:k], c[:k]).min() for k in range(1, len(a) + 1) if k == len(a) or a[k] > 87.0)


rows = []
print("atom               misplaced: 8 Gaussians  40 Gaussians  pull request   lowest value: 8 Gaussians  40 Gaussians  pull request    tail")
for folder in ("atoms", "atoms_all_electron"):
    for element in sorted(e for e in os.listdir(folder) if os.path.exists(f"{folder}/{e}/atom.out")):
        r, n = free_atom(folder, element)
        order = np.argsort(fitted_atom(folder, element)[0])
        a8, c8 = (x[order] for x in fitted_atom(folder, element))
        c40 = least_squares_fit(r, n)
        a18, c18 = exponents[:18], c40[:18].copy()
        if c18.sum() < 0.0:
            c18[16] -= 2.0 * c18.sum()
        fit = value(r, a18, c18)
        tail = trapz(np.where((r > 1.0) & (r < 14.0) & (fit < 0.0), -4 * np.pi * r**2 * fit, 0.0), r)
        fits = ((a8, c8), (exponents, c40), (a18, c18))
        outer = np.where(r > 0.5, 4 * np.pi * r**2, 0.0)
        row = [0.5 * trapz(outer * np.abs(value(r, a, c) - n), r) for a, c in fits] + [lowest_on_a_grid(a, c) for a, c in fits] + [tail]
        rows.append(row)
        name = element + (" all-electron" if folder != "atoms" else "")
        print(f"{name:28s}{row[0]:14.4f}{row[1]:14.4f}{row[2]:14.4f}{row[3]:28.2e}{row[4]:14.2e}{row[5]:14.2e}{row[6]:9.4f}")
rows = np.array(rows)
print("more than 0.02 misplaced", *((rows[:, k] > 0.02).sum() for k in range(3)), "of", len(rows))
print("largest misplaced       ", *(f"{rows[:, k].max():.3f}" for k in range(3)))
print("negative somewhere      ", *((rows[:, k] < 0.0).sum() for k in range(3, 6)), "of", len(rows))
print("tail above 0.001        ", (rows[:, 6] > 0.001).sum(), "of", len(rows), f"  largest {rows[:, 6].max():.4f}")
