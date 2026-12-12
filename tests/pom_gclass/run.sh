#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build"
python=${PYTHON:-"${WORK_DIR:?set WORK_DIR or PYTHON}/miniforge3/envs/xfvcom/bin/python"}
export NETCDF_F=${NETCDF_F:-$(nf-config --prefix)}
export PYTHONPATH="$fabm/src:$root/tests/dom_cnp${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

build_library() {
    cmake -S "$fabm/src/drivers/python" -B "$work/ifx-$1" \
        -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_Fortran_FLAGS="-O0 -check bounds" \
        -DCMAKE_BUILD_TYPE=Debug -DFABM_EMBED_VERSION=OFF \
        -DCMAKE_SHARED_LINKER_FLAGS="-Wl,--no-as-needed -L$NETCDF_F/lib -Wl,-rpath,$NETCDF_F/lib -lnetcdff" \
        -DFABM_INSTITUTES=ersem -DFABM_ERSEM_BASE="$2" -DPYFABM_DIR="$work" -DPYFABM_NAME="$1"
    cmake --build "$work/ifx-$1" --target fabm --parallel 1
}

mkdir -p "$work/reference"
git -C "$root" archive 0873ebf CMakeLists.txt src | tar -xm -C "$work/reference"
build_library baseline "$work/reference"
build_library gclass "$root"
"$here/box.sh"
"$python" -m pytest -p no:cacheprovider -q "$here/test_pom_gclass.py" "$@"
