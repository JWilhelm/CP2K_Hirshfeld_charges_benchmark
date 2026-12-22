#!/usr/bin/env python3
"""Second, fully independent reference for the all-electron molecules: PBE / def2-SVP density from PySCF on atom-centred
integration grids (the core is resolved, nothing is approximated), free-atom densities of the ATOM code.
usage: check_reference_with_pyscf.py   -> pyscf_reference.json (one core)"""
import json

import numpy as np
from pyscf import dft, gto

from make_inputs import SYSTEMS
from reference_charges import BOHR, free_atom

results = {}
for system in ("H2O", "CH4", "CO", "LiF", "formamide", "OH_radical"):
    _, mult, atoms = SYSTEMS[system]
    mol = gto.M(atom=[(a[0], a[1:]) for a in atoms], basis="def2-svp", spin=mult - 1, verbose=0)
    mf = (dft.UKS if mult > 1 else dft.RKS)(mol, xc="pbe,pbe")
    mf.grids.level = 6
    mf.conv_tol = 1e-9
    mf.kernel()
    dm = mf.make_rdm1()
    if mult > 1:
        dm = dm[0] + dm[1]
    density = mf._numint.eval_rho(mol, mf._numint.eval_ao(mol, mf.grids.coords), dm)
    shapes = []
    for i in range(mol.natm):
        radius, n = free_atom("atoms_all_electron", atoms[i][0])
        distance = np.linalg.norm(mf.grids.coords - mol.atom_coord(i), axis=1)
        z = mol.atom_charge(i)
        shapes.append(np.exp(np.interp(distance, radius, np.log(np.maximum(n, 1e-300)))) / z)
    shapes = np.array(shapes)
    z = mol.atom_charges().astype(float)

    def populations(weights):
        total = weights @ shapes
        ratio = np.where(total > 1e-30, density / np.where(total > 1e-30, total, 1.0), 0.0)
        return weights * (shapes @ (ratio * mf.grids.weights))

    one_step = populations(z)
    old = z
    for _ in range(1000):
        new = populations(old)
        change = np.abs(new - old).max()
        old = new
        if change < 1e-7:
            break
    results[system] = {"free_atom_ATOMIC_one_step": (z - one_step).tolist(), "free_atom_iterated": (z - old).tolist()}
    cube = json.load(open(f"cases/{system}/GAPW_all_electron/reference.json"))
    for key, values in results[system].items():
        print(f"{system:11s} {key:27s} PySCF", " ".join(f"{q:7.3f}" for q in values), "  cube file", " ".join(f"{q:7.3f}" for q in cube[key]["charges"]))
json.dump(results, open("pyscf_reference.json", "w"), indent=1)
