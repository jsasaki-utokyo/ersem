#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build"
python=${PYTHON:-"${WORK_DIR:?set WORK_DIR or PYTHON}/miniforge3/envs/xfvcom/bin/python"}
export NETCDF_F=${NETCDF_F:-$(nf-config --prefix)}
export PYTHONPATH="$fabm/src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

build_library() {
    local compiler=ifx flags="-O0 -check bounds" institutes=ersem definitions=
    if [[ $3 == Release ]]; then
        # Match build_box_main.sh and the box host's vectorized depth dimension.
        # The Python driver sets vectorization and contiguity for nonzero rank.
        compiler=mpiifx
        flags=
        institutes="ersem;bb"
        definitions="_FABM_DIMENSION_COUNT_=2;_FABM_DEPTH_DIMENSION_INDEX_=1"
        definitions+=";_FABM_VERTICAL_BOTTOM_TO_SURFACE_;_FABM_BOTTOM_INDEX_=-1"
    fi
    cmake -S "$fabm/src/drivers/python" -B "$work/ifx-$1" \
        -DCMAKE_Fortran_COMPILER="$compiler" -DCMAKE_Fortran_FLAGS="$flags" \
        -DCMAKE_BUILD_TYPE="$3" -DFABM_EMBED_VERSION=OFF -DPYFABM_DEFINITIONS="$definitions" \
        -DCMAKE_SHARED_LINKER_FLAGS="-Wl,--no-as-needed -L$NETCDF_F/lib -Wl,-rpath,$NETCDF_F/lib -lnetcdff" \
        -DFABM_INSTITUTES="$institutes" -DFABM_ERSEM_BASE="$2" -DPYFABM_DIR="$work" -DPYFABM_NAME="$1"
    cmake --build "$work/ifx-$1" --target fabm --parallel 1
}

mkdir -p "$work/reference" "$work/previous"
git -C "$root" archive 8600b1a CMakeLists.txt src | tar -xm -C "$work/reference"
git -C "$root" archive 52286d8 CMakeLists.txt src | tar -xm -C "$work/previous"
build_library baseline "$work/reference" Debug
build_library previous "$work/previous" Debug
build_library zoo "$root" Debug
build_library release_baseline "$work/reference" Release
build_library release_zoo "$root" Release
"$python" -m pytest -p no:cacheprovider -q "$here/test_zoo_egestion.py" "$@"
