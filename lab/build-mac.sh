#!/bin/bash
# Keep all build products separate from both sets of sources.
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
work=$root/.cm-lab
prefix=$work/prefix
kind=${1:-omc2}
case "$kind" in
  reference) src=$work/upstream ;;
  candidate|omc2) src=$root ;;
  *) echo "Use reference, candidate or omc2" >&2; exit 2 ;;
esac
test -f "$src/lib/ecpp.c"
jobs=${CM_BUILD_JOBS:-8}
case "$jobs" in [1-8]) ;; *) echo "CM_BUILD_JOBS must be 1..8" >&2; exit 2 ;; esac
brew_prefix=${BREW_PREFIX:-/opt/homebrew}
export PATH="$brew_prefix/opt/open-mpi/bin:$brew_prefix/opt/prrte/bin:$brew_prefix/bin:$PATH"
export CFLAGS="-O3 -mcpu=native -ffile-prefix-map=$root=."
export CPPFLAGS="-I$prefix/include -I$brew_prefix/include"
if [[ $kind != reference ]]; then
    export CPPFLAGS="$CPPFLAGS -DCM_RELOCATABLE -DCM_SINGLE_THREAD"
fi
export LDFLAGS="-L$prefix/lib -L$brew_prefix/lib"
export CC=clang
export MPICC="$brew_prefix/opt/open-mpi/bin/mpicc"
build=$work/$kind
mkdir -p "$build" "$work/logs"
preinv=${CM_BUILD_PREINV:-0}
case "$kind:$preinv" in
  omc2:1)
    lab/arith/build.sh
    export CPPFLAGS="$CPPFLAGS -DCM_HAVE_PREINV"
    export LDFLAGS="$LDFLAGS -L$work/arith"
    export LIBS="-lcm_powmod -lflint -lgmp"
    ;;
  *:0) ;;
  *) echo "Use CM_BUILD_PREINV=1 only for omc2" >&2; exit 2 ;;
esac
# Use identical PARI thread limits in the two versions, including make check.
# Do not change the original source snapshot.
mkdir -p "$build/src-tree"
# Some files shipped by Autotools are read-only in the release tarball.
# Only make our disposable copies writable before refreshing them.
find "$build/src-tree" -type f ! -perm -0200 -exec chmod u+w {} +
for name in AUTHORS COPYING ChangeLog INSTALL Makefile.am NEWS README configure.ac data doc lib m4 src tests; do
    cp -Rp "$src/$name" "$build/src-tree/"
done
# Git omits the generated Autotools files. Reuse those from the verified
# 0.4.4 distribution only while the build inputs are compatible.
version=$(awk '/^#define CM_VERSION_STRING / {gsub(/"/,"",$3); print $3}' "$src/lib/cm.h")
[[ $version =~ ^0\.4\.4(-omc[0-9]+)?$ ]]
grep -Fq "AC_INIT([cm],[$version]," "$src/configure.ac"
if [[ ! -f $src/configure ]] || ! grep -Fxq "PACKAGE_VERSION='$version'" "$src/configure"; then
    dist=$work/upstream
    test -f "$dist/configure" || { echo "Run lab/prepare-mac.sh first" >&2; exit 1; }
    find "$build/src-tree" -type f ! -perm -0200 -exec chmod u+w {} +
    # The fork changes only the release string in AC_INIT. Verify this
    # before adapting the release's generated configure in the build tree.
    sed "s/0[.]4[.]4/$version/g" "$dist/configure.ac" | cmp "$src/configure.ac" - ||
        { echo "Run autoreconf -fi first" >&2; exit 1; }
    for input in m4/lx_find_mpi.m4 m4/valgrind-tests.m4; do
        cmp "$dist/$input" "$src/$input" || { echo "Run autoreconf -fi first" >&2; exit 1; }
    done
    for dir in . data data/af data/df data/mf doc lib src tests; do
        sed '/^EXTRA_DIST = /d' "$src/$dir/Makefile.am" | cmp "$dist/$dir/Makefile.am" - ||
            { echo "Run autoreconf -fi first" >&2; exit 1; }
        mkdir -p "$build/src-tree/$dir"
        cp -p "$dist/$dir/Makefile.in" "$build/src-tree/$dir/"
        sed -n '/^EXTRA_DIST = /p' "$src/$dir/Makefile.am" >> "$build/src-tree/$dir/Makefile.in"
    done
    cp -Rp "$dist"/{aclocal.m4,config,config.h.in,configure} "$build/src-tree/"
    sed -i '' "s/0[.]4[.]4/$version/g" "$build/src-tree/configure"
    # Reconfigure on a version change below, not on every incremental build.
    touch -r "$dist/configure" "$build/src-tree/configure"
    # Checkout mtimes are newer than the release's prebuilt manual. Reuse
    # it only if both Texinfo inputs are byte-identical to the release.
    if cmp -s "$src/doc/cm.texi" "$dist/doc/cm.texi" &&
       cmp -s "$src/doc/version.texi" "$dist/doc/version.texi"; then
        cp "$dist"/doc/{cm.info,stamp-vti} "$build/src-tree/doc/"
    elif ! command -v makeinfo >/dev/null; then
        echo "Install Texinfo to build the changed manual" >&2
        exit 1
    fi
    mkdir -p "$build/src-tree/m4"
    cp -p "$dist"/m4/l{ibtool,t*}.m4 "$build/src-tree/m4/"
else
    cp -Rp "$src"/{Makefile.in,aclocal.m4,config,config.h.in,configure} "$build/src-tree/"
fi
if [[ $kind == reference ]]; then
    # Upstream lacks CM_SINGLE_THREAD. Match the benchmark thread limit.
    sed -i '' '/^   pari_mt_init ();/i\
   sd_nbthreads ("1", d_SILENT);
' "$build/src-tree/lib/pari.c"
fi
test "$(grep -c 'sd_nbthreads ("1", d_SILENT);' "$build/src-tree/lib/pari.c")" -eq 1
cd "$build"
# On case-insensitive volumes Automake's dist rule finds install/ before
# src-tree/INSTALL and copies local binaries and paths into the tarball.
# Patch the disposable template so config.status keeps the fix on rebuilds.
mkdir -p install
pick_source='if test "$$file" = INSTALL; then d=$(srcdir);'
if [[ -d INSTALL ]] && ! grep -Fq "$pick_source" src-tree/Makefile.in; then
    sed -i '' '/if test -f \$\$file || test -d \$\$file; then d=\.;/ {
        s/if test -f/'"$pick_source"' elif test -f/
    }' src-tree/Makefile.in
    grep -Fq "$pick_source" src-tree/Makefile.in ||
        { echo "Cannot safely package INSTALL with this Automake version" >&2; exit 1; }
fi
if [[ ! -e Makefile ]] || ! grep -Fxq "VERSION = $version" Makefile ||
   ! grep -Fxq "CFLAGS = $CFLAGS" Makefile ||
   ! grep -Fxq "CPPFLAGS = $CPPFLAGS" Makefile; then
    bash ./src-tree/configure --prefix="$build/install" --disable-shared --enable-mpi
    touch src-tree/lib/flint.c
fi
if [[ $preinv == 1 ]]; then touch src-tree/lib/flint.c; fi
make -j"$jobs"
make install
shasum -a 256 install/bin/ecpp install/bin/ecpp-mpi > binaries.sha256
