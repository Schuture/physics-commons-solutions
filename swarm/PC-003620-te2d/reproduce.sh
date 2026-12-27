#!/usr/bin/env bash
# Run from the workspace root. The default stage checks all finite proof inputs.
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD/.tmp"
unset PYTHONOPTIMIZE
work=.tmp/reproduce
mkdir -p "$work"
src=submission/scripts
record=submission/output

python_output() {
    local file=$1
    python3 "$src/$file.py" > "$work/$file.txt"
    if cmp -s "$work/$file.txt" "$record/$file.txt" ; then
        echo "$file passed and matched the recorded output."
    else
        echo "$file passed. The printed numerical output differs, see $work/$file.txt."
    fi
}

proof_checks() {
    for file in primary junction_certificate ; do
        python_output "$file"
        cmp "$work/$file.txt" "$record/$file.txt"
    done
    echo "Building and running the C++ integer checks."
    g++ -std=c++17 -O3 -DPRINT_VECTOR "$src/chords.cpp" -o "$work/chords"
    "$work/chords" > "$work/witness.txt"
    grep -v '^vector ' "$work/witness.txt" > "$work/chords.txt"
    gzip -dc "$record/witness.txt.gz" | cmp - "$work/witness.txt"
    cmp "$work/chords.txt" "$record/chords.txt"
    tail -n 2 "$work/chords.txt"
    echo "All three finite inputs to the main theorem passed."
    echo "Checking the additional determinant margin for Theorem W."
    python_output warped_junction
    cmp "$work/warped_junction.txt" "$record/warped_junction.txt"
    echo "All proof checks and exact comparisons passed."
}
sanitizer_checks() {
    echo "Building and running the instrumented integer checks."
    local opts=(-std=c++17 -pedantic -Wall -Wextra -Wconversion -O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all -DPRINT_VECTOR)
    g++ "${opts[@]}" "$src/chords.cpp" -o "$work/safe" 2>"$work/warnings.txt"
    cat "$work/warnings.txt"
    "$work/safe" > "$work/safe-witness.txt"
    gzip -dc "$record/witness.txt.gz" | cmp - "$work/safe-witness.txt"
    {
        g++ --version | head -n 1
        echo "g++ ${opts[*]} $src/chords.cpp -o $work/safe"
        cat "$work/warnings.txt"
        echo 'UBSan build exited with status zero and produced exactly the recorded output, including the vectors.'
        sha256sum "$work/safe-witness.txt"
    } | tee "$work/ubsan.txt"
}
secondary_check() {
    RECHECK_WORKERS="${RECHECK_WORKERS:-4}" python_output recheck
    cmp "$work/recheck.txt" "$record/recheck.txt"
    tail -n 3 "$work/recheck.txt"
}
diagnostics() {
    # Keep the wall time down with independent one-thread programs.
    local -a programs=(spectra_test angular_test levels geometry_test lift_test chord_tests
        polygon_algebra pair_bounds product_tests bounded_product triple_count
        strip_pairs strip_evolution strip_assembly strip_planar_sharp strip_mix oriented
        raw_flow raw_paths rotation mixed_rotation phase_variance discrete clipping
        cap_filter local_clipping switch packet flow tangent directional variable
        area energies arcs blocks transmission count sectors velocity variance dilute local_count finite_sample multigap warped disks lattice)
    python3 - "$src" "$work" "$record" "${programs[@]}" <<'DIAGNOSTICS'
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os,subprocess,sys
src,work,record=map(Path,sys.argv[1:4])
def run(program):
    out=work/(program+'.txt')
    with out.open('wb') as f:
        subprocess.run([sys.executable,str(src/(program+'.py'))],stdout=f,check=True)
    if out.read_bytes()==(record/out.name).read_bytes():
        return f'{program} passed and matched the recorded output.'
    return f'{program} passed. The printed numerical output differs, see {out}.'
with ThreadPoolExecutor(max_workers=int(os.environ.get('DIAGNOSTIC_WORKERS',4))) as pool:
    for message in pool.map(run,sys.argv[4:]):
        print(message,flush=True)
DIAGNOSTICS
}
exploration() {
    # This optional stage alone reads a seed program, to replay exploratory trials.
    for file in defect_explore halfline ; do python_output "$file" ; done
    python3 "$src/try_defect_chord.py"
    g++ -std=c++17 -O3 .tmp/try.cpp -o .tmp/try
    for t in 36 50 80 100 130 160 ; do
        .tmp/try 220000 "$t" 450000 150000 512 1048576 1 0 10 3500 400000 500
    done > "$work/try_defect_chord.txt"
    cmp "$work/try_defect_chord.txt" "$record/try_defect_chord.txt"
    for file in try_defect_runs try_large ; do
        bash -e "$src/$file.sh" > "$work/$file.txt"
        cmp "$work/$file.txt" "$record/$file.txt"
    done
    echo "Replayed the exploratory parameter trials, including failed candidates."
}
case "${1:-proof}" in
    proof) proof_checks ;;
    secondary) secondary_check ;;
    ubsan) sanitizer_checks ;;
    diagnostics) diagnostics ;;
    exploration) exploration ;;
    all) proof_checks; secondary_check; sanitizer_checks; diagnostics; exploration ;;
    *) echo "Use proof, secondary, ubsan, diagnostics, exploration, or all." >&2; exit 1 ;;
esac
python3 check.py submission
