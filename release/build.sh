#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build a native CLI archive without installing into the checkout or the host.
set -euo pipefail
umask 022
export LC_ALL=C

die() { echo "$*" >&2; exit 1; }
[[ $# -le 1 ]] || die "Usage: release/build.sh [output-directory]"
root=$(cd "$(dirname "$0")/.." && pwd -P)
output=${1:-dist}
jobs=${CM_BUILD_JOBS:-2}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || die "CM_BUILD_JOBS must be a positive integer"
version=$(awk '/^#define CM_VERSION_STRING / {gsub(/"/,"",$3); print $3}' "$root/lib/cm.h")
[[ $version =~ ^0\.4\.4-omc[0-9]+$ ]] || die "Unexpected version in lib/cm.h"
grep -Fq "AC_INIT([cm],[$version]," "$root/configure.ac" || die "Version mismatch"

export CPPFLAGS="" LDFLAGS=""
case "$(uname -s)-$(uname -m)" in
    Linux-x86_64|Linux-aarch64)
        # Native builds only. Do not label other distributions as Ubuntu.
        . /etc/os-release
        [[ $ID == ubuntu && $VERSION_ID == 24.04 ]] || die "Use Ubuntu 24.04"
        arch=$(uname -m)
        target=ubuntu-24.04-${arch/aarch64/arm64}
        export CC=gcc MPICC=mpicc.openmpi
        ;;
    Darwin-arm64)
        target=macos-arm64
        brew_prefix=$(brew --prefix)
        [[ $brew_prefix == /opt/homebrew ]] || die "Use the standard Apple Silicon Homebrew prefix"
        export PATH="$brew_prefix/opt/texinfo/bin:$brew_prefix/opt/open-mpi/bin:$brew_prefix/opt/prrte/bin:$PATH"
        export CC=clang MPICC="$brew_prefix/opt/open-mpi/bin/mpicc"
        export CPPFLAGS="-I$brew_prefix/include" LDFLAGS="-L$brew_prefix/lib"
        export LIBTOOLIZE=glibtoolize
        ;;
    *) die "Use Ubuntu 24.04 (x86_64 or arm64) or macOS (arm64)" ;;
esac
command -v "$MPICC" >/dev/null || die "Install Open MPI with its compiler wrapper"
command -v python3 >/dev/null || die "Install Python 3 to package the binaries"

work=$(mktemp -d "${TMPDIR:-/tmp}/cm-release.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
[[ $work == /* && $work != *[[:space:]]* ]] || die "Set TMPDIR to an absolute path without spaces"
export CFLAGS="-O2 -ffile-prefix-map=$work=."
source_tree=$work/cm
mpfrcx=mpfrcx-0.6.3
name=cm-$version-$target

# Copy local inputs before checking their digest. Only extract verified bytes.
unpack() {
    local archive=$work/$1.tar.gz
    if [[ -n $3 ]]; then
        cp "$3" "$archive"
    else
        curl --fail --silent --show-error --location --proto '=https' --retry 3 \
            --max-time 120 "https://www.multiprecision.org/downloads/$1.tar.gz" -o "$archive"
    fi
    if [[ $target == macos-arm64 ]]; then
        echo "$2  $archive" | shasum -a 256 -c -
    else
        echo "$2  $archive" | sha256sum -c -
    fi
    tar -xzf "$archive" -C "$work"
}

# Use only the source inputs. A prior local build may have left configure,
# Makefile.in, binaries and machine-specific headers in the checkout.
mkdir -p "$source_tree"/{config,data/af,data/df,data/mf,doc,lib,m4,src,tests}
(
    cd "$root"
    cp AUTHORS COPYING ChangeLog INSTALL NEWS README Makefile.am configure.ac "$source_tree/"
    cp m4/{lx_find_mpi,valgrind-tests}.m4 "$source_tree/m4/"
    cp doc/{Makefile.am,cm.texi,version.texi} "$source_tree/doc/"
    cp data/Makefile.am "$source_tree/data/"
    for dir in data/af data/df data/mf; do
        cp "$dir"/{Makefile.am,*.dat.gz} "$source_tree/$dir/"
    done
    for dir in lib src; do
        cp "$dir"/{Makefile.am,*.[ch]} "$source_tree/$dir/"
    done
    cp tests/{Makefile.am,*.c,*.py} "$source_tree/tests/"
)

# On hosts without Autotools, reuse the pinned 0.4.4 release templates only
# when the source inputs still match apart from version and EXTRA_DIST.
case ${CM_AUTOTOOLS:-regenerate} in
    regenerate) (cd "$source_tree" && autoreconf -fi) ;;
    release)
        unpack cm-0.4.4 c6fb97620b0aa1ada3b44aa242cb1801cbefe76dfc54a92065520c3519a16d7e \
            "${CM_UPSTREAM_ARCHIVE:-}"
        dist=$work/cm-0.4.4
        (
            cd "$source_tree"
            sed "s/0[.]4[.]4/$version/g" "$dist/configure.ac" | cmp configure.ac -
            for file in m4/*.m4 doc/cm.texi doc/version.texi; do
                cmp "$dist/$file" "$file"
            done
            for dir in . data data/af data/df data/mf doc lib src tests; do
                sed '/^EXTRA_DIST = /d' "$dir/Makefile.am" | cmp "$dist/$dir/Makefile.am" -
                cp "$dist/$dir/Makefile.in" "$dir/"
                sed -n '/^EXTRA_DIST = /p' "$dir/Makefile.am" >> "$dir/Makefile.in"
            done
            cp "$dist"/{aclocal.m4,config.h.in} .
            cp -R "$dist/config/." config/
            cp "$dist"/m4/l{ibtool,t*}.m4 m4/
            cp "$dist"/doc/{cm.info,stamp-vti} doc/
            sed "s/0[.]4[.]4/$version/g" "$dist/configure" > configure
            chmod +x configure
        )
        ;;
    *) die "Use CM_AUTOTOOLS=regenerate or CM_AUTOTOOLS=release" ;;
esac

unpack "$mpfrcx" 9da9b3614c0a3e00e6ed2b82fc935d1c838d97074dc59cb388f8fafbe3db8594 \
    "${CM_MPFRCX_ARCHIVE:-}"
(
    cd "$work/$mpfrcx"
    bash ./configure --prefix="$work/prefix" --disable-shared --enable-static
    make -j"$jobs"
    make install
)
(
    cd "$source_tree"
    # Prefer the verified static archive even if Homebrew also has MPFRCX.
    export CPPFLAGS="-I$work/prefix/include $CPPFLAGS -DCM_RELOCATABLE -DCM_SINGLE_THREAD"
    export LDFLAGS="-L$work/prefix/lib $LDFLAGS"
    bash ./configure --prefix=/usr --disable-shared --enable-static --enable-mpi
    grep -q '^#define HAVE_FLINT 1' config.h || die "Install FLINT development headers"
    make -j"$jobs"
    make -j"$jobs" check || { cat tests/test-suite.log >&2; exit 1; }
    make -C src DESTDIR="$work/stage" install
    make -C data DESTDIR="$work/stage" install
)
package=$work/stage/usr
cp "$source_tree"/{AUTHORS,COPYING} "$work/$mpfrcx/COPYING.LESSER" "$package/"
cp "$root/release"/{README.md,ubuntu-runtime.txt} "$work/$mpfrcx.tar.gz" "$package/"
(
    cd "$package"
    echo "CM $version ($target)"
    if [[ $target == macos-arm64 ]]; then
        echo "Built on macOS $(sw_vers -productVersion)"
        otool -L bin/ecpp-mpi
    else
        echo "Built on Ubuntu $VERSION_ID"
        xargs dpkg-query -W < ubuntu-runtime.txt
    fi
) > "$package/BUILD-INFO.txt"
python3 -B "$root/release/pack.py" "$work" "$name" "$output"
