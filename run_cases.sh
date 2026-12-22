#!/bin/bash
# usage: CP2K=<binary> LABEL=<name of the build> [NPAR=2] ./run_cases.sh [cases/<system>/<method> ...]
# ONLY='<files>' runs only these inputs
# scf.inp on 2 MPI ranks (once), then every charge input on 1 and 2 ranks; outputs in <case>/<LABEL>_<ranks>_ranks/
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one_case() {
  cd "$1" || exit 1
  if ! grep -q "PROGRAM ENDED" scf.out 2>/dev/null; then
    nice -n 10 mpirun --bind-to none -n 2 "$CP2K" -i scf.inp -o scf.out > scf.stdout 2>&1
  fi
  for ranks in 1 2; do
    d=${LABEL}_${ranks}_ranks; mkdir -p "$d"
    for inp in ${ONLY:-*_one_step.inp *_iterated.inp}; do
      grep -q "PROGRAM ENDED" "$d/${inp%.inp}.out" 2>/dev/null && continue  # finished in an earlier start of this script
      ln -sf ../scf-RESTART.wfn "$d/"
      (cd "$d" && nice -n 10 mpirun --bind-to none -n $ranks "$CP2K" -i "../$inp" -o "${inp%.inp}.out" > "${inp%.inp}.stdout" 2>&1; rm -f ./*-RESTART.wfn*)
    done
  done
}
export -f one_case
if [ $# -eq 0 ]; then set -- cases/*/*/; fi
printf '%s\n' "$@" | xargs -P "${NPAR:-2}" -I{} bash -c 'one_case {}'
