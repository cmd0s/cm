#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build the original CM algorithm for a matched Linux timing comparison.
set -euo pipefail
cd "$(dirname "$0")/.."
work=$PWD/.cm-lab
prefix=$work/reference
jobs=${CM_BUILD_JOBS:-2}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir -p "$work"
# Never replace a binary that might be needed for checkpoint recovery.
mkdir "$prefix" || { echo "Use a fresh checkout for the reference build" >&2; exit 1; }

extract() {
    local archive=$prefix/$1.tar.gz
    if [[ -n $3 ]]; then
        cp "$3" "$archive"
    else
        curl -fsSL --proto '=https' --max-time 120 --retry 3 \
            -o "$archive" "https://www.multiprecision.org/downloads/$1.tar.gz"
    fi
    echo "$2  $archive" | sha256sum -c -
    tar -C "$prefix" -xzf "$archive"
}

extract cm-0.4.4 c6fb97620b0aa1ada3b44aa242cb1801cbefe76dfc54a92065520c3519a16d7e \
    "${CM_UPSTREAM_ARCHIVE:-}"
extract mpfrcx-0.6.3 9da9b3614c0a3e00e6ed2b82fc935d1c838d97074dc59cb388f8fafbe3db8594 \
    "${CM_MPFRCX_ARCHIVE:-}"

export CC=gcc MPICC=mpicc.openmpi CFLAGS="-O2 -ffile-prefix-map=$prefix=."
export CPPFLAGS="" LDFLAGS=""
(
    cd "$prefix/mpfrcx-0.6.3"
    ./configure --prefix="$prefix/deps" --disable-shared --enable-static
    make -j"$jobs"
    make install
)
cd "$prefix/cm-0.4.4"
# The sole source adjustment matches the fork's CM_SINGLE_THREAD flag.
sed -i '/^   pari_mt_init ();/i\   sd_nbthreads ("1", d_SILENT);' lib/pari.c
test "$(grep -Fc 'sd_nbthreads ("1", d_SILENT);' lib/pari.c)" -eq 1
./configure --prefix="$prefix/install" --with-mpfrcx="$prefix/deps" \
    --disable-shared --enable-static --enable-mpi
grep -q '^#define HAVE_FLINT 1' config.h
make -j"$jobs"
make -j"$jobs" check
make install
sha256sum "$prefix/install/bin/ecpp" "$prefix/install/bin/ecpp-mpi"
