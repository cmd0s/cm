#!/bin/bash
# Needs the Command Line Tools and Homebrew packages listed in lab/README.md.
set -euo pipefail
cd "$(dirname "$0")/.."
work=$PWD/.cm-lab
brew_prefix=${BREW_PREFIX:-/opt/homebrew}
jobs=${CM_BUILD_JOBS:-8}
case "$jobs" in [1-8]) ;; *) echo "CM_BUILD_JOBS must be 1..8" >&2; exit 2 ;; esac
for formula in gmp mpfr libmpc pari flint open-mpi prrte; do
    test -d "$brew_prefix/opt/$formula" || { echo "Missing Homebrew package $formula" >&2; exit 1; }
done
mkdir -p "$work/downloads" "$work/logs" "$work/prefix"

fetch_verified() {
    local archive=$work/downloads/$1.tar.gz
    if [[ ! -f $archive ]]; then
        curl -fsSL --proto '=https' --max-time 120 -o "$archive.part" \
            "https://www.multiprecision.org/downloads/$1.tar.gz"
        echo "$2  $archive.part" | shasum -a 256 -c -
        mv "$archive.part" "$archive"
    fi
    echo "$2  $archive" | shasum -a 256 -c -
}

# Never replace a snapshot taken before the edits.
if [[ ! -d $work/upstream ]]; then
    fetch_verified cm-0.4.4 c6fb97620b0aa1ada3b44aa242cb1801cbefe76dfc54a92065520c3519a16d7e
    stage=$(mktemp -d "$work/stock.XXXXXXXX")
    tar xzf "$work/downloads/cm-0.4.4.tar.gz" -C "$stage"
    mv "$stage/cm-0.4.4" "$work/upstream"
fi
if [[ ! -f $work/prefix/lib/libmpfrcx.a || ! -f $work/prefix/include/mpfrcx.h ]]; then
    fetch_verified mpfrcx-0.6.3 9da9b3614c0a3e00e6ed2b82fc935d1c838d97074dc59cb388f8fafbe3db8594
    stage=$(mktemp -d "$work/mpfrcx.XXXXXXXX")
    tar xzf "$work/downloads/mpfrcx-0.6.3.tar.gz" -C "$stage"
    (
        cd "$stage/mpfrcx-0.6.3"
        CPPFLAGS="-I$brew_prefix/include" LDFLAGS="-L$brew_prefix/lib" CFLAGS="-O3 -mcpu=native" \
            ./configure --prefix="$work/prefix" --disable-shared
        make -j"$jobs"
        make install
    )
fi
