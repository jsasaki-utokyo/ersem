#!/usr/bin/env bash
# jsasaki 2026-12-12: G-class step 1. Build the serial gates outside the source trees.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
muse=${MUSE_ROOT:-"$root/../muse"}
mkdir -p "$here/build"
work=$(mktemp -d "$here/build/run.XXXXXXXX")
cp "$muse/src/sed_network_c.F90" "$work/"
cd "$work"

# Import only the actual CMass declaration, keeping the test independent of FABM.
sed -n '/::[[:space:]]*CMass[[:space:]]*=/p' "$root/src/shared.F90" > cmass.inc
flags=(-std=f2008 -O2 -fcheck=all -ffpe-trap=invalid,zero,overflow)
gfortran "${flags[@]}" -ffree-line-length-none -c sed_network_c.F90
gfortran "${flags[@]}" -Wall -Wextra -I. "$root/src/organic_kernel.F90" \
   "$here/test_organic_kernel.F90" sed_network_c.o -o test_organic_kernel
./test_organic_kernel
