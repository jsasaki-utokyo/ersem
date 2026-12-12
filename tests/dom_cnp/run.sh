#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build"
python=${PYTHON:-"${WORK_DIR:?set WORK_DIR or PYTHON}/miniforge3/envs/xfvcom/bin/python"}
export PYTHONPATH="$fabm/src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

build_library() {
    cmake -S "$fabm/src/drivers/python" -B "$work/$1" \
        -DCMAKE_Fortran_COMPILER=gfortran -DCMAKE_Fortran_FLAGS="-O1 -fcheck=all" \
        -DFABM_EMBED_VERSION=OFF -DFABM_INSTITUTES=ersem -DFABM_ERSEM_BASE="$here" \
        -DPYFABM_DIR="$work" -DPYFABM_NAME="$1" -DERSEM_SRC="$2"
    cmake --build "$work/$1" --target fabm --parallel 1
}

mkdir -p "$work/reference"
# Use extraction times so switching to an older reference rebuilds the baseline.
git -C "$root" archive "${DOM_BASE_REF:-${B1_BASE_REF:-HEAD}}" src | tar -xm -C "$work/reference"
build_library baseline "$work/reference/src"
build_library cnp "$root/src"
"$python" -m pytest -p no:cacheprovider -q "$here/test_dom_cnp.py" "$@"
