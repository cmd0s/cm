#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/cm-metal.XXXXXXXX")
trap 'rm -f "$tmp/probe"; rmdir "$tmp"' EXIT

build() {
    gmp=${GMP_PREFIX:-${BREW_PREFIX:-/opt/homebrew}/opt/gmp}
    "${CC:-cc}" -O3 -std=c11 -Wall -Wextra -Werror -I"$gmp/include" \
        "$@" "$here/probe.m" -L"$gmp/lib" -lgmp -o "$tmp/probe"
}
if [ "${1:-}" = --cpu-only ]; then
    shift
    build -x c -D_POSIX_C_SOURCE=200809L
elif [ "$(uname -s)" = Darwin ]; then
    build -DUSE_METAL -fobjc-arc -framework Foundation -framework Metal
else
    printf '%s\n' 'Metal requires macOS. Run with --cpu-only for a C check.' >&2
    exit 77
fi
"$tmp/probe" "$here/mr2.h" "$@"
