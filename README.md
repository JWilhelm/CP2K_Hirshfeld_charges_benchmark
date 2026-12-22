# CP2K: Hirshfeld charges (issue cp2k/cp2k#5847)

`&DFT &PRINT &HIRSHFELD` prints q_A = Z_A - integral of w_A(r) n(r), with w_A = N_A s_A / sum_B N_B s_B and s_A a
spherical shape function of atom A that integrates to one electron. `SHAPE_FUNCTION` selects s_A (one Gaussian, or the
density of the free atom), `REFERENCE_CHARGE` selects N_A, and `SELF_CONSISTENT T` repeats the analysis with
N_A = population of the previous iteration. This repository compares the printed charges with an independent
evaluation of the same formula, with the current CP2K master and with two pull requests (A and B).

## What is wrong in the current CP2K master, and which pull request corrects it

Pull request A, "Hirshfeld charges: include the hard GAPW density in the iterations":
1. **GAPW with `SELF_CONSISTENT T`**: the iterations use the soft density only; the electrons of the hard minus soft
   density of each atom are added once, after the last iteration. The charges are not a solution of the iteration.
2. **The iterations stop at a change of 0.01 electrons**, and a ghost atom takes part when it starts with a positive Mulliken
   population: the result depends on the charges the iterations start from.

Pull request B, "Hirshfeld charges: keep the valence density of all-electron atoms in SHAPE_FUNCTION DENSITY" (contains A):
3. **The density of the free atom is fitted with 8 Gaussians.** The fit describes the core and loses the valence density
   (all-electron Ca: 1.75 electrons misplaced beyond 0.5 bohr; `atoms/check_density_fit.txt`: 102 atoms).
4. **Ghost atoms with `SHAPE_FUNCTION DENSITY`**: division by the nuclear charge zero, the run aborts.

## Which build made which outputs

| folder name | build |
|---|---|
| `current_master_*` | the current CP2K master |
| `gapw_iterations_*` | the current CP2K master + pull request A |
| `free_atom_density_*` | the current CP2K master + only the change of `create_shape_function` of pull request B, without A |
| `both_*` | pull request B as it is, which contains A |

`*_1_ranks` and `*_2_ranks`: number of MPI ranks. "Program compiled at" in the outputs is the time when one module of CP2K was
compiled last, so it can be the same in two builds.

## The shape function of pull request B

40 Gaussians (exponents 0.05 * 1.55**i bohr^-2) are fitted to the free-atom density and the 18 widest are used. The grid
routines of CP2K skip a Gaussian whose radius is smaller than half the grid spacing. A first version of the pull request used
all 40; in MgO (GAPW, GTH) the sum of the remaining ones was negative at the Mg nuclei, these four grid points got the weight
zero, and 0.021 electrons per cell were lost. The version here loses none (`Total Charge` in the outputs).

`atoms/check_density_fit.py` compares the fits for 102 free atoms (output: `.txt`):
- more than 0.02 electrons misplaced beyond 0.5 bohr: 69 atoms with 8 Gaussians, 4 with the pull request (Lu 0.057, Tm 0.042,
  Er 0.022, all-electron Au 0.086)
- negative near the nucleus: 35 atoms with 8 Gaussians, none with the pull request
- weak point: beyond about 8 bohr the new fit can be slightly negative, by more than 0.001 electrons in 7 atoms (Au, Hg, Lu, Pt,
  Tm, Zn, all-electron Au; largest 0.029 for all-electron Au, 0.014 for Lu); the 8 Gaussians are never negative there

## Not an error of the code, not changed

The default `SHAPE_FUNCTION GAUSSIAN` uses the covalent radius in Angstrom as a number in bohr for the width of the
Gaussian. The printed charges follow from this definition, but have no chemical meaning for many compounds (Ca in CaO:
negative charge). `SHAPE_FUNCTION DENSITY` is the definition of Hirshfeld (Theor. Chim. Acta 44, 129 (1977)).

## Test cases

10 systems, fixed before the runs: H2O, CH4, CO, LiF molecule, formamide, OH radical (spin-polarised), H2O with a ghost
atom, and the crystals NaCl, MgO, CaO. 3 methods: GPW and GAPW (GTH pseudopotentials, DZVP-MOLOPT-SR-GTH) and
all-electron GAPW (Ahlrichs-def2-SVP; crystals pob-DZVP-rev2, because def2-SVP is linearly dependent in the crystals
and the SCF aborts). 8 combinations of `SHAPE_FUNCTION`, `REFERENCE_CHARGE` and `SELF_CONSISTENT`, all PBE:
240 cases, each on 1 and 2 MPI ranks with each of the four builds. No case was removed.
A case counts as right when all charges (and spin moments) on 1 and on 2 ranks are within 0.02 e of the reference.

## Reference

`reference_charges.py` integrates the formula on the grid of the cube file of the density (`density_cube.inp`), with the
free-atom densities on the radial grid of the CP2K ATOM code (`atoms/`, `atoms_all_electron/`), without any fit, and
iterates until no population changes by more than 1e-7.

**The reference was corrected once, after the first results were known.** The first version (`reference_default_cube.json`)
used the cube file CP2K writes by default, in which GAPW replaces the hard density of each atom by one Gaussian
(`DENSITY_INCLUDE TOTAL_HARD_APPROX`). `check_reference_with_pyscf.py` (density from PySCF on atom-centred grids that
resolve the core, same basis set and functional) showed that this approximation shifts the all-electron charges by up to
0.044 e, more than the tolerance. The final reference (`reference.json`) uses `DENSITY_INCLUDE TOTAL_DENSITY` for all
cases; tolerance and test set were not changed.
Counts with the first version: 150, 174, 169, 216 of 240 (current master, A, only the change of B, A and B).

| cases right (within 0.02 e) | current CP2K master | with A | only the change of B | with A and B |
|---|---|---|---|---|
| GPW, 80 cases | 72 | 76 | 76 | 80 |
| GAPW, 80 cases | 54 | 70 | 56 | 72 |
| all-electron GAPW, 80 cases | 18 | 28 | 33 | 65 |
| **all 240 cases** | **144** | **174** | **165** | **217** |

Two cases are right with the current master and not with one of the two changes alone: CO, all-electron GAPW, `DENSITY`,
iterated (`ATOMIC` and `MULLIKEN`): 0.001 e off with the current master, 0.048 e with A, 0.051 e with only the change of B,
0.006 e with both. Two errors cancel in the current master. With A and B no case that was right gets wrong.

## The 23 cases that are not right with both pull requests

All are GAPW cases, listed in `table_all_cases.md` (last column, last entry "NO"); the largest error is 0.105 e:

- `SHAPE_FUNCTION GAUSSIAN`, all-electron GAPW: CaO, MgO, NaCl (4 combinations each), CO (2, iterated), H2O with ghost
  atom (1, `REFERENCE_CHARGE MULLIKEN`, one step: the ghost atom keeps its Mulliken population as reference charge).
- `SHAPE_FUNCTION DENSITY`, GTH pseudopotentials, iterated: CH4, H2O, H2O with ghost atom, formamide (2 each).

GAPW partitions only the soft density on the grid and gives the electrons of the hard minus soft density of atom A entirely
to atom A. This rule is in the current CP2K master and was not changed. `check_gapw_hard_density.py` applies the same rule
outside of CP2K (soft density, one number per atom taken from one printed result) and predicts the other seven results of
all 20 GAPW cases within 0.018 e (`check_gapw_hard_density.txt`), so this rule explains most of the deviations.

## Ghost atom in the iterations

`explain_ghost_atom_case.py` (output: `.txt`) repeats the iterations for H2O with a ghost atom outside of CP2K. When the
ghost atom takes part, the charge of O moves by 0.008 e; this happened with `REFERENCE_CHARGE MULLIKEN` only, so the
converged charges depended on the start. With pull request A both starts give -1.415 (reference -1.429; the rest is the
GAPW rule above).

## Files

- `make_inputs.py`, `cases/<system>/<method>/*.inp`: inputs; `run_cases.sh`, `run_density_cubes.sh`: runs
- `cases/<system>/<method>/<build>_<ranks>_ranks/*.out`: outputs; `reference.json`: reference
- `make_table.py` -> `table_all_cases.md`: table of all test cases
- `atoms/`, `atoms_all_electron/`: free atoms with the ATOM code; `atoms/check_density_fit.py`, `.txt`: quality of the fits
- `check_gapw_hard_density.py`, `explain_ghost_atom_case.py`: see above; `constrained_dft_forces/`: forces of constrained DFT with `SHAPE_FUNCTION DENSITY`,
  which uses the same free-atom densities, against finite differences of the energy, current CP2K master and pull request B
- cube and wavefunction files are left out (size); the inputs write them again. In the outputs only the folder names and the
  login name were replaced by neutral ones
