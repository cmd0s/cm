#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Test the installed archive without changing any local lab builds.
set -euo pipefail
[[ $# == 1 && -f $1 ]] || { echo "Usage: release/test.sh <binary.tar.gz>" >&2; exit 2; }
root=$(cd "$(dirname "$0")/.." && pwd -P)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/cm-tests.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
prefix=$tmp/.cm-lab/omc2/install
mkdir -p "$prefix" "$tmp"/{lab,lib,tests}
tar -xzf "$1" --strip-components=1 -C "$prefix"
unset CM_MODPOLDIR CM_BENCH_BUILD
if [[ $(uname -s) == Darwin ]]; then
    export PATH="/opt/homebrew/opt/open-mpi/bin:/opt/homebrew/opt/prrte/bin:$PATH"
fi
python3 -B "$root/release/smoke.py" "$prefix"

# The lab harness locates its installation relative to the Python files.
cp "$root"/lab/{*.py,results.csv} "$tmp/lab/"
cp "$root"/tests/{tprpdispatch.c,test_scaled_point.py} "$tmp/tests/"
cp "$root"/lib/cm-prp-dispatch.h "$tmp/lib/"
cd "$tmp"
for test in test-local overlap_test test_checkpoints test_cycle_mpi test_resume_mpi test_omc2_mpi; do
    echo "Running lab/$test.py"
    python3 -B "lab/$test.py"
done
