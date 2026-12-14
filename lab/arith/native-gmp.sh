#!/bin/bash
# macOS arm64, GMP 6.3.0 has an applem1 assembly path for applem1..9.
set -euo pipefail
cd "$(dirname "$0")/../.."
work=$PWD/.cm-lab/arith
mkdir -p "$work"
cd "$work"
archive=gmp-6.3.0.tar.xz
if [[ ! -f $archive ]]; then
    curl --fail --silent --show-error --max-time 90 \
      "https://ftp.gnu.org/gnu/gmp/$archive" --output "$archive.part"
    mv "$archive.part" "$archive"
fi
echo "a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898  $archive" | shasum -a 256 -c -
test -f gmp-6.3.0/configure || tar xf "$archive"
mkdir -p gmp-build
cd gmp-build
if [[ ! -e Makefile ]]; then
    CC=clang CFLAGS="-O3 -mcpu=native" ../gmp-6.3.0/configure \
      --build=applem4-apple-darwin --disable-static --enable-shared \
      --prefix="$PWD/isolated" > config-console.log 2>&1
fi
make -j2 > build.log 2>&1
make -j2 -C tune tuneup > tune-compile.log 2>&1
cd ..
./compare --check "$PWD/gmp-build/.libs/libgmp.10.dylib"
