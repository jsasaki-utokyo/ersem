#!/usr/bin/env bash
set -eu
if [[ -z ${PYTHON:-} && -n ${WORK_DIR:-} ]]; then
    PYTHON="$WORK_DIR/miniforge3/envs/xfvcom/bin/python"
fi
if [[ -z ${PYTHON:-} ]] || ! command -v "$PYTHON" >/dev/null; then
    echo 'Set PYTHON to a working interpreter or WORK_DIR to the parent of miniforge3/envs/xfvcom.' >&2
    exit 1
fi

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build"
mkdir -p "$work"
export PYTHONPATH="$fabm/src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1

build_library() {
    cmake -S "$fabm/src/drivers/python" -B "$work/$1" \
        -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_Fortran_FLAGS="-O1 -fcheck=all" \
        -DFABM_EMBED_VERSION=OFF -DFABM_INSTITUTES=ersem -DFABM_ERSEM_BASE="$here" \
        -DPYFABM_DIR="$work" -DPYFABM_NAME="$1" -DB1_SOURCE="$2"
    cmake --build "$work/$1" --target fabm --parallel 1
}

if [[ -n ${B1_BASE_REF:-} ]]; then
    git -C "$root" show "$B1_BASE_REF:src/bacteria_docdyn.F90" > "$work/baseline.F90"
    build_library baseline "$work/baseline.F90"
    export B1_BASE_LIB="$work/baseline"
fi
build_library b1 "$root/src/bacteria_docdyn.F90"
export B1_TEST_LIB="$work/b1"
"$PYTHON" -m pytest -p no:cacheprovider -q "$here/test_b1.py"
