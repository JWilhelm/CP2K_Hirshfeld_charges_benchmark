#!/bin/bash
# usage: CP2K=<binary> LABEL=<name of the build> ./run_forces.sh   forces against finite differences of the energy (1 core)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$LABEL"; cp ./*.inp ./*.inc HeH.xyz "$LABEL"; cd "$LABEL" || exit 1
for f in HeH-noconstraint HeH-cdft-debug-forces; do
  nice -n 10 mpirun --bind-to none -n 1 "$CP2K" -i $f.inp -o $f.out > $f.stdout 2>&1
done
rm -f ./*.wfn* ./*.inp ./*.inc HeH.xyz
