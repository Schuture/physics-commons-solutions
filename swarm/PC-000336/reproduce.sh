#!/usr/bin/env bash
# Reproduce selected parts locally. Run from the directory containing submission.
# Default uses saved roots. Use sim/replay.py to regenerate the samples.
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
out="${OUT:-$PWD/.tmp/pc336}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
export TMPDIR="$out/temp" XDG_CACHE_HOME="$out/cache" MPLCONFIGDIR="$out/mpl"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR"
export TMP="$TMPDIR" TEMP="$TMPDIR"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cd "$base"
function replay_log {
    local name="$1"
    shift
    echo "Replaying $name"
    python3 -u "$@" | tee "$out/$name.log"
}
function replay_samples {
    local data="${SAMPLES:-$base/data}"
    replay_log mx sim/statistics_mx.py --input "$data" --output "$out"
    replay_log scans sim/scan_stats.py --input "$data/scan" --output "$out"
    replay_log phases sim/twist_stats.py --input "$data/phase" --output "$out"
    replay_log robust sim/robust.py --input "$data" --output "$out"
    replay_log speeds sim/audit.py --input "$data" --output "$out"
    local field="${FIELDDIR:-$base/data/field}"
    replay_log field sim/field_stats.py --input "$field" --saved "$data/spaced3" --output "$out"
    replay_log figures sim/figures.py --results "$out" --field "$field"
}
function replay_fields {
    local field="${FIELDDIR:-$out/field}"
    mkdir -p "$field"
    replay_log fields6 sim/fields.py "$field" 6 2,64 3,48 4,32 5,24 6,16 7,16 8,14
    replay_log fields6large sim/fields.py "$field" 6 9,15
    replay_log fields8 sim/fields.py "$field" 8 2,40 3,32 4,24 5,16 6,14
    replay_log fields10 sim/fields.py "$field" 10 2,24 3,16 4,12
}
function replay_small {
    local src
    for src in code/*.py
    do
        replay_log "$(basename "$src" .py)" "$src"
    done
    replay_log arithmetic cert/arithmetic.py
    replay_log cert_tests cert/test.py
    replay_log test_single cert/test_single.py
    replay_log check_inequalities sim/check_inequalities.py
    replay_log test_fields sim/fields.py "$out/test_fields" 6 1,1 2,2 --test
}
function replay_certificates {
    replay_log first_gap cert/certify.py 48 32 4 112 520 185860 186122
    replay_log second_gap cert/certify.py 32 21 6 112 460 155976 164627
    replay_log gap4 cert/certify.py 48 32 4 112 610 185336 186384
    replay_log occupied cert/occupied.py
    replay_log integrals cert/integrals.py
    replay_log single cert/single.py 176 520 0 1
    replay_log arithmetic cert/arithmetic.py "$out"
}
function replay_diagnostics {
    local tmp
    tmp="$(mktemp -d "$TMPDIR/diagnostics.XXXXXX")"
    replay_log validate sim/validate.py
    replay_log registration sim/registration.py
    replay_log compare sim/compare_eliminate.py 6,3,2,5 6,3,3,3 6,3,4,1 8,3,3,1
    replay_log test_scan sim/scan.py "$tmp/scan" 6 2,4 3,2 --test
    replay_log test_twists sim/twists.py "$tmp/phase" 2,0,1,3 3,1,2,2 --test
    replay_log alias sim/spaced.py "$tmp/spaced" 6 3 1,1 2,384 3,320 4,224 --test
}
if [ "$#" = 0 ]; then set -- verify stats; fi
for action in "$@"
do
    case "$action" in
        verify) replay_log integrity sim/replay.py --verify ;;
        stats) replay_samples ;;
        small) replay_small ;;
        fields) replay_fields ;;
        cert) replay_certificates ;;
        diagnostics) replay_diagnostics ;;
        *) echo 'Expected verify, stats, fields, small, cert or diagnostics.' >&2; exit 1 ;;
    esac
done
echo "Outputs in $out"
