#!/bin/bash
# usage: CP2K=<binary> NPAR=2 ./run_density_cubes.sh   restart from scf.inp, writes the cube files of the full
# density and (GAPW) of the soft density (1 rank per run)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ls cases/*/*/${ONLY:-*density_cube}.inp | sed 's/.inp$//' | xargs -P "${NPAR:-2}" -I{} sh -c 'cd $(dirname {}) && f=$(basename {}) && nice -n 10 mpirun --bind-to none -n 1 "$CP2K" -i $f.inp -o $f.out > $f.stdout 2>&1; rm -f $f-RESTART.wfn*'
