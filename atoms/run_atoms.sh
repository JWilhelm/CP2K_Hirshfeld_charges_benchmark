#!/bin/bash
# all free atoms, NPAR runs at a time, one core each; usage: CP2K=<binary> NPAR=4 ./run_atoms.sh (in the folder that contains atoms/ and atoms_all_electron/)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ls -d atoms/*/ atoms_all_electron/*/ | while read -r d; do grep -q "PROGRAM ENDED" "$d/atom.out" 2>/dev/null || echo "$d"; done | xargs -P "${NPAR:-4}" -I{} sh -c 'cd {} && nice -n 10 mpirun --bind-to none -n 1 "$CP2K" -i atom.inp -o atom.out > stdout 2>&1'
