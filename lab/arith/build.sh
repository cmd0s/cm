#!/bin/bash
# Build the unmodified FLINT 3.7-dev powmod.c against the installed 3.6 library.
set -euo pipefail
cd "$(dirname "$0")/../.."
work=$PWD/.cm-lab/arith
prefix=${BREW_PREFIX:-/opt/homebrew}/opt
mkdir -p "$work"
revision=47cfcea9a83321df209941d24016b7aef43c7440
sourcefile="$work/powmod-$revision.c"
if [[ ! -f $sourcefile ]]; then
    curl --fail --silent --show-error --max-time 60 \
      "https://raw.githubusercontent.com/flintlib/flint/$revision/src/mpn_extras/powmod.c" \
      --output "$sourcefile.part"
    mv "$sourcefile.part" "$sourcefile"
fi
echo "08f525f2675754dac2fa90d0e79508be68c20bcac8d1cbf4288dd2b166c1a0d5  $sourcefile" | shasum -a 256 -c -
flags=(-std=c11 -O3 -mcpu=native -I"$prefix/flint/include" -I"$prefix/flint/include/flint" -I"$prefix/gmp/include" -I"$prefix/mpfr/include")
clang "${flags[@]}" -c "$sourcefile" -o "$work/powmod.o"
ar rcs "$work/libcm_powmod.a" "$work/powmod.o"
clang "${flags[@]}" -Wall -Wextra -Werror lab/arith/compare.c "$work/powmod.o" \
    -L"$prefix/flint/lib" -L"$prefix/gmp/lib" -lflint -lgmp -o "$work/compare"
otool -L "$work/compare"
"$work/compare" --check
