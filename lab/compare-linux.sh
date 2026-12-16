#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Reproduce the paired runs in LINUX.md after installing both builds.
set -euo pipefail
cd "$(dirname "$0")/.."
unset CM_BENCH_BUILD CM_MODPOLDIR
for build in reference omc2; do
    for tool in ecpp ecpp-mpi; do
        test -x ".cm-lab/$build/install/bin/$tool" || {
            echo "Missing $build/$tool. Follow the setup in lab/LINUX.md." >&2
            exit 1
        }
    done
done
mkdir -p .cm-lab/logs
for name in warmup warmup-mpi linux-default linux-serial linux-mpi; do
    if [[ -e .cm-lab/runs/$name || -e .cm-lab/logs/$name.csv ]]; then
        echo "Existing $name results. Use a fresh checkout for this series." >&2
        exit 1
    fi
done

python3 -B lab/bench.py warmup --cases m521 --profiles reference control
python3 -B lab/bench.py warmup-mpi --cases m521 --profiles fixed24 --ranks 4
python3 -B lab/report.py warmup warmup-mpi > .cm-lab/logs/warmup.csv

compare_series() {
    local label=$1 profile=$2 ranks=$3
    shift 3
    local csv=.cm-lab/logs/$label.csv
    python3 -B lab/bench.py "$label" --cases "$@" --profiles reference "$profile" \
        --ranks "$ranks" --repeat 2
    python3 -B lab/report.py "$label" > "$csv"
    python3 -B lab/paired.py "$csv" --cases "$@" --profile "$profile" \
        --ranks "$ranks" --repeat 2 --include-gp
}

compare_series linux-default control 1 m2203 m3217
compare_series linux-serial fast24 1 m2203 m3217
compare_series linux-mpi fixed24 4 m2203
