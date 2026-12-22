#!/bin/bash
# density fit of every free atom with N = 12, 16, 20, 24 Gaussians -> fit_<N>/<atoms|atoms_all_electron>/<element>/; usage as run_atoms.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for n in ${NGTO:-12 16 20 24}; do
  for a in ${ATOMS:-atoms/*/ atoms_all_electron/*/}; do
    a=${a%/}; mkdir -p "fit_$n/$a"
    sed "s/NUM_GTO 8/NUM_GTO $n/" "$a/atom.inp" > "fit_$n/$a/atom.inp"
    grep -q "PROGRAM ENDED" "fit_$n/$a/atom.out" 2>/dev/null || echo "fit_$n/$a"
  done
done | xargs -P "${NPAR:-4}" -I{} sh -c 'cd {} && nice -n 10 mpirun --bind-to none -n 1 "$CP2K" -i atom.inp -o atom.out > stdout 2>&1'
