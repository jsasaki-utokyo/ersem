#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
fabm=${FABM_ROOT:-"$root/../fabm"}
work="$here/build/box"
export NETCDF_F=${NETCDF_F:-$(nf-config --prefix)}
export NETCDF_FORTRAN_INC="$NETCDF_F/include" NETCDF_FORTRAN_LIB="$NETCDF_F/lib"

# FABM currently exposes MUSE_DOM_CNP as a CMake option. MUSE_GCLASS is
# a preprocessor definition, needed by both the engine and the box clients.
cmake -S "$fabm/src/drivers/box" -B "$work" -DCMAKE_Fortran_COMPILER=mpiifx \
    -DCMAKE_BUILD_TYPE=Debug '-DFABM_INSTITUTES=ersem;bb' -DFABM_ERSEM_BASE="$root" \
    -DFABM_EMBED_VERSION=OFF -DFABM_BOX_MUSE=ON -DMUSE_DOM_CNP=ON \
    -DCMAKE_Fortran_FLAGS="-DMUSE_GCLASS -O0"
cmake --build "$work" --parallel 1

cd "$work"
ifx -check bounds -I modules -I modules_muse "$here/bed_reference.F90" \
    CMakeFiles/fabm_box.dir/box_muse_cfg.F90.o libbox_muse_engine.a fabm/libfabm.a \
    -L"$NETCDF_F/lib" -lnetcdff -o bed_reference
./bed_reference "$root/doc/pom_gclass.nml" > bed_rates.txt
