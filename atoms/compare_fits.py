#!/usr/bin/env python3
"""Other ways to describe the density of the 102 free atoms with Gaussians 0.05 * 1.55**i, and the convergence with their
number. One line per fit:
misplaced = 1/2 integral |fit - density| over r > 0.5 bohr, in electrons (the core does not matter for the charges);
negative = atoms whose shape function is negative within 4.5 bohr of the nucleus on some real-space grid (CP2K skips
Gaussians narrower than its grid spacing; every limit above 86 bohr^-2 is tried).
All fits have the correct number of electrons before Gaussians are left out.
usage: atoms/compare_fits.py (in the main folder, needs scipy, about a minute)"""
import os
import sys

import numpy as np
from scipy.optimize import nnls

sys.path.insert(0, ".")
sys.argv = sys.argv[:1]
from reference_charges import fitted_atom, free_atom

trapz = getattr(np, "trapezoid", None) or np.trapz
near = np.concatenate([[0.0], np.geomspace(1e-4, 4.5, 4000)])
atoms = [(folder, e, *free_atom(folder, e)) for folder in ("atoms", "atoms_all_electron")
         for e in sorted(os.listdir(folder)) if os.path.exists(f"{folder}/{e}/atom.out")]


def gaussians(n):
    return 0.05 * 1.55 ** np.arange(n)


def value(r, a, c):
    return np.exp(-np.outer(r**2, a)) @ c


def normalised(r, a):
    """Gaussians with one electron each, and the integration weights dr"""
    dr = np.zeros_like(r)
    dr[:-1] += np.diff(r) / 2
    dr[1:] += np.diff(r) / 2
    return np.exp(-np.outer(r**2, a)) * (a / np.pi) ** 1.5, dr


def least_squares(r, n, a, power):
    """smallest integral of (fit - density)**2 r**power dr with the correct number of electrons, any sign"""
    b, dr = normalised(r, a)
    w, k = dr * r**power, len(a)
    s = np.sqrt(np.einsum("ij,i,ij->j", b, w, b))
    m = np.zeros((k + 1, k + 1))
    m[:k, :k] = (b * w[:, None]).T @ b / np.outer(s, s)
    m[:k, k] = m[k, :k] = 1 / s
    t = np.append((b * w[:, None]).T @ n / s, trapz(4 * np.pi * r**2 * n, r))
    return np.linalg.solve(m, t)[:k] / s * (a / np.pi) ** 1.5


def non_negative(r, n, a, power):
    """the same with coefficients >= 0 (exact solution; the number of electrons is a strongly weighted extra equation)"""
    b, dr = normalised(r, a)
    s = np.sqrt(dr * r**power)
    b, t = b * s[:, None], n * s
    big = 1e3 * np.abs(b).max()
    x, _ = nnls(np.vstack([b, np.full(len(a), big)]), np.append(t, big * trapz(4 * np.pi * r**2 * n, r)), maxiter=20000)
    return x * (a / np.pi) ** 1.5


def report(name, fits):
    misplaced, lowest = [], []
    for (folder, element, r, n), (a, c) in zip(atoms, fits):
        outer = np.where(r > 0.5, 4 * np.pi * r**2, 0.0)
        misplaced.append(0.5 * trapz(outer * np.abs(value(r, a, c) - n), r))
        lowest.append(min(value(near, a[:k], c[:k]).min() for k in range(1, len(a) + 1) if k == len(a) or a[k] > 87.0))
    m, worst = np.array(misplaced), np.argmax(misplaced)
    label = atoms[worst][1] + (" all-electron" if atoms[worst][0] != "atoms" else "")
    print(f"{name:58s}{(m > 0.02).sum():6d}{np.median(m):10.4f}{m.max():10.3f}  {label:16s}{(np.array(lowest) < 0).sum():6d}", flush=True)


def first_of(fitted, used):
    """fit with all, use the first ones; a negative sum at the nucleus changes its sign with the last but one"""
    a, fits = gaussians(fitted), []
    for _, _, r, n in atoms:
        c = least_squares(r, n, a, 2)[:used]
        if c.sum() < 0.0:
            c[used - 2] -= 2.0 * c.sum()
        fits.append((a[:used], c))
    return fits


rising = 0
for _, _, r, n in atoms:
    i = (r > 0.02) & (r < 8.0)
    rising += (np.diff(n[i]) > 1e-6 * n[i].max()).any()
print(f"{rising} of {len(atoms)} densities increase somewhere with r; a sum of Gaussians with coefficients >= 0 never does.\n")
print(f"{'':58s}atoms with more than")
print(f"{'fit':58s}{'0.02':>6s}{'median':>10s}{'largest misplaced':>19s}{'negative':>15s}")
by_size = []
for folder, element, r, n in atoms:
    a, c = fitted_atom(folder, element)
    order = np.argsort(a)
    by_size.append((a[order], c[order]))
report("current CP2K master: 8 Gaussians, optimised exponents", by_size)
report("pull request: 40 fitted, the first 18 used", first_of(40, 18))
print("\ncoefficients >= 0, all fitted Gaussians used")
for power in (2, 4):
    for k in (12, 16, 18, 20, 24, 40):
        a = gaussians(k)
        report(f"  weight 4 pi r^{power} dr, {k} Gaussians up to {a[-1]:.3g} bohr^-2", [(a, non_negative(r, n, a, power)) for _, _, r, n in atoms])
print("\ncoefficients of any sign, all fitted Gaussians used")
for power in (2, 4, 6):
    a = gaussians(18)
    report(f"  weight 4 pi r^{power} dr, 18 Gaussians up to {a[-1]:.3g} bohr^-2", [(a, least_squares(r, n, a, power)) for _, _, r, n in atoms])
print("\nnumber of fitted Gaussians, the first 18 used")
for k in (18, 20, 24, 28, 32, 36, 40):
    report(f"  {k} fitted, up to {gaussians(k)[-1]:.2g} bohr^-2", first_of(k, 18))
print("\nnumber of used Gaussians, 40 fitted")
for k in (12, 14, 16, 17, 18, 19, 20, 22, 24):
    report(f"  {k} used, up to {gaussians(k)[-1]:.3g} bohr^-2", first_of(40, k))
