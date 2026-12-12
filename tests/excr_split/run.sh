#!/usr/bin/env bash
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build"
mkdir -p "$work"
export PYTHONPATH="$fabm/src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$work"

build_library() {
    cmake -S "$fabm/src/drivers/python" -B "$work/$1" \
        -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_Fortran_FLAGS="-O1 -fcheck=all" \
        -DFABM_EMBED_VERSION=OFF -DFABM_INSTITUTES=ersem -DFABM_ERSEM_BASE="$here" \
        -DPYFABM_DIR="$work" -DPYFABM_NAME="$1" -DPRODUCER_SOURCE="$2"
    cmake --build "$work/$1" --target fabm --parallel 1
}

git -C "$root" show "${EXCR_BASE_REF:-HEAD}:src/primary_producer.F90" > "$work/baseline.F90"
build_library baseline "$work/baseline.F90"
build_library split "$root/src/primary_producer.F90"
"${PYTHON:-$WORK_DIR/miniforge3/envs/xfvcom/bin/python}" -m pytest -p no:cacheprovider \
    -q "$here/test_excr_split.py"
