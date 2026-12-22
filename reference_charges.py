#!/usr/bin/env python3
"""Independent Hirshfeld charges from the cube file of the density: q_A = Z_A - sum over grid of w_A(r) n(r) dV,
w_A = N_A s_A(r) / sum_B N_B s_B(r), s = spherical shape function normalised to one electron, periodic images included.
Shape functions: free_atom       density of the free atom on the radial grid of the ATOM code (definition of Hirshfeld)
                 fitted_atom     the same density in the expansion in 8 Gaussians that CP2K uses
                 gaussian_bohr   one Gaussian, width = covalent radius in Angstrom converted to bohr
                 gaussian_number one Gaussian, width = number of the covalent radius in Angstrom taken as bohr
N_A: Z_A (ATOMIC), Mulliken population (MULLIKEN) or, for the iterated charges, the populations of the analysis itself.
usage: reference_charges.py cases/<system>/<method> ...   -> reference.json in each folder (one core)
       with --default-cube: from the cube file of scf.inp, in which GAPW replaces the hard density of each atom by one
       Gaussian (DENSITY_INCLUDE TOTAL_HARD_APPROX, the default)   -> reference_default_cube.json"""
import glob
import json
import re
import sys

import numpy as np

BOHR = 0.529177210903
COVALENT_RADIUS = {"H": 0.32, "Li": 1.23, "C": 0.77, "N": 0.75, "O": 0.73, "F": 0.72, "Na": 1.54, "Mg": 1.36, "Cl": 0.99, "Ca": 1.74}
CUTOFF_RADIUS = 20.0  # bohr, largest distance at which a free atom contributes
CONVERGED = 1.0e-7  # largest change of a population in the last iteration


def read_cube(name):
    with open(name) as f:
        f.readline(), f.readline()
        natom = int(f.readline().split()[0])
        grid = [f.readline().split() for _ in range(3)]
        n = [int(g[0]) for g in grid]
        step = np.array([float(g[1 + i]) for i, g in enumerate(grid)])
        atoms = np.array([[float(x) for x in f.readline().split()] for _ in range(natom)])
        data = np.array(f.read().split(), dtype=float).reshape(n)
    return atoms[:, 1], atoms[:, 2:], step, data


def free_atom(folder, element):
    """radial grid and density (electrons / bohr^3) from the printed radial orbitals and occupations"""
    letters, density, radius = "spdf", 0.0, None
    conf = re.search(r"ELECTRON_CONFIGURATION (.*)", open(f"{folder}/{element}/atom.inp").read()).group(1)
    for l, letter in enumerate(letters):
        occupation = [int(o) for o in re.findall(rf"\d{letter}(\d+)", conf)]
        if not occupation:
            continue
        text = open(glob.glob(f"{folder}/{element}/*orbital_{letter}.agr")[0]).read()
        text = re.sub(r"(\d)([-+]\d{3})\b", r"\1E\2", text)  # Fortran writes 0.1E-121 as 0.1-121
        sets = [np.array([row.split() for row in block.split("\n") if re.match(r"\s*[-\d.]", row)], dtype=float)
                for block in re.split(r"@TYPE.*|@type.*", text)[1:]]
        for occ, orbital in zip(occupation, sets):
            radius = orbital[:, 0]
            density = density + occ * orbital[:, 1]**2 / (4 * np.pi)
    order = np.argsort(radius)
    return radius[order], density[order]


def fitted_atom(folder, element):
    text = open(f"{folder}/{element}/atom.out").read()
    block = text[text.index("Optimized representation of density"):]
    start, factor = [float(x) for x in re.search(r"Starting exponent:\s+(\S+)\s+Proportionality factor:\s+(\S+)", block).groups()]
    numbers = block[block.index("Expansion coefficients"):].split("\n")[1:3]
    return start * factor**np.arange(1, 9), np.array(" ".join(numbers).split(), dtype=float)


def summed_shapes(shape, elements, xyz, step, n, atoms_folder):
    """s_A(r) of every atom on the grid, summed over the periodic images"""
    axes = [np.arange(n[i]) * step[i] for i in range(3)]
    length = step * n
    result = np.zeros((len(elements), *n))
    images = [int(np.ceil(CUTOFF_RADIUS / length[i])) for i in range(3)]
    tables = {}
    for iatom, element in enumerate(elements):
        if element not in tables:
            r = np.linspace(0, CUTOFF_RADIUS, 40001)
            if shape == "free_atom":
                radius, density = free_atom(atoms_folder, element)
                table = np.exp(np.interp(r, radius, np.log(np.maximum(density, 1e-300))))
                table /= np.trapezoid(4 * np.pi * radius**2 * density, radius) if hasattr(np, "trapezoid") else np.trapz(4 * np.pi * radius**2 * density, radius)
            elif shape == "fitted_atom":
                exponents, coefficients = fitted_atom(atoms_folder, element)
                table = np.exp(-np.outer(r**2, exponents)) @ coefficients / np.sum(coefficients * (np.pi / exponents)**1.5)
            else:
                width = COVALENT_RADIUS[element] / (BOHR if shape == "gaussian_bohr" else 1.0)
                table = np.exp(-r**2 / (2 * width**2)) / (2 * np.pi * width**2)**1.5
            tables[element] = (r, table)
        r, table = tables[element]
        squares = [[(axes[i] - xyz[iatom, i] - m * length[i])**2 for m in range(-images[i] - 1, images[i] + 2)] for i in range(3)]
        for x2 in squares[0]:
            for y2 in squares[1]:
                for z2 in squares[2]:
                    if x2.min() + y2.min() + z2.min() > CUTOFF_RADIUS**2:
                        continue
                    distance = np.sqrt(x2[:, None, None] + y2[None, :, None] + z2[None, None, :])
                    result[iatom] += np.interp(distance, r, table, right=0.0)
    return result


def populations(shapes, weights, density, dv):
    total = np.tensordot(weights, shapes, axes=1)
    safe = np.where(np.abs(total) > 1e-30, total, 1.0)
    ratio = np.where(np.abs(total) > 1e-30, density / safe, 0.0)
    return weights * np.array([np.sum(s * ratio) for s in shapes]) * dv


project, output = ("scf", "reference_default_cube.json") if "--default-cube" in sys.argv else ("density_cube", "reference.json")
for folder in [a for a in sys.argv[1:] if not a.startswith("--")] if __name__ == "__main__" else ():
    # DENSITY_INCLUDE TOTAL_DENSITY adds TOTAL_ to the file names in GAPW, not in GPW
    total = "TOTAL_" if project == "density_cube" and "/GAPW" in folder else ""
    charge_number, xyz, step, density = read_cube(f"{folder}/{project}-{total}ELECTRON_DENSITY-1_0.cube")
    spin_cube = glob.glob(f"{folder}/{project}-{total}SPIN_DENSITY-1_0.cube")
    spin = read_cube(spin_cube[0])[3] if spin_cube else None
    text = open(f"{folder}/scf.inp").read()
    kinds = [line.split()[0] for line in text[text.index("&COORD"):text.index("&END COORD")].split("\n")[1:-1]]
    real = [i for i, kind in enumerate(kinds) if "ghost" not in kind]
    elements = [kinds[i] for i in real]
    dv = float(np.prod(step))
    atoms_folder = "atoms_all_electron" if "all_electron" in folder else "atoms"
    out = open(f"{folder}/current_master_1_ranks/GAUSSIAN_ATOMIC_one_step.out").read()
    block = out[out.index("Mulliken Population Analysis"):]
    mulliken = np.array([float(re.search(rf"^\s+{i + 1}\s+\S+\s+\d+\s+(.*)$", block, re.M).group(1).split()[0]) for i in range(len(kinds))])
    if spin is not None:
        rows = [re.search(rf"^\s+{i + 1}\s+\S+\s+\d+\s+(.*)$", block, re.M).group(1).split() for i in range(len(kinds))]
        mulliken = np.array([float(row[0]) + float(row[1]) for row in rows])
    zeff = {}
    for i, element in enumerate(elements):
        if atoms_folder == "atoms":
            conf = re.search(r"ELECTRON_CONFIGURATION (.*)", open(f"atoms/{element}/atom.inp").read()).group(1)
        else:
            conf = re.search(r"ELECTRON_CONFIGURATION (.*)", open(f"atoms_all_electron/{element}/atom.inp").read()).group(1)
        zeff[element] = sum(int(x) for x in re.findall(r"\d[spdf](\d+)", conf))
    z = np.array([zeff[e] for e in elements], dtype=float)
    result = {"atoms": elements, "electrons_on_the_grid": float(density.sum() * dv), "mulliken_populations": mulliken.tolist()}
    for shape in ("free_atom", "fitted_atom", "gaussian_bohr", "gaussian_number"):
        shapes = summed_shapes(shape, elements, xyz[real], step, density.shape, atoms_folder)
        for name, start in (("ATOMIC", z), ("MULLIKEN", mulliken[real])):
            n_atom = populations(shapes, start, density, dv)
            entry = {"charges": (z - n_atom).tolist()}
            if spin is not None:
                total = np.tensordot(start, shapes, axes=1)
                entry["spin_moments"] = [float(np.sum(start[a] * shapes[a] * np.where(np.abs(total) > 1e-30, spin / np.where(np.abs(total) > 1e-30, total, 1), 0)) * dv) for a in range(len(elements))]
            result[f"{shape}_{name}_one_step"] = entry
        old, steps = z, 0
        while True:
            new = populations(shapes, old, density, dv)
            steps += 1
            change = np.abs(new - old).max()
            old = new
            if change < CONVERGED or steps == 5000:
                break
        result[f"{shape}_iterated"] = {"charges": (z - old).tolist(), "iterations": steps, "last_change": float(change)}
        if spin is not None:
            total = np.tensordot(old, shapes, axes=1)
            result[f"{shape}_iterated"]["spin_moments"] = [float(np.sum(old[a] * shapes[a] * np.where(np.abs(total) > 1e-30, spin / np.where(np.abs(total) > 1e-30, total, 1), 0)) * dv) for a in range(len(elements))]
    json.dump(result, open(f"{folder}/{output}", "w"), indent=1)
    print(folder, "done", flush=True)
