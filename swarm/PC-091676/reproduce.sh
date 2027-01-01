#!/usr/bin/env bash
# Run in a fresh copy of the submission. See README.md for what is written.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .tmp submission/results
export TMPDIR="$PWD/.tmp" XDG_CACHE_HOME="$PWD/.tmp/plotcache" MPLCONFIGDIR="$PWD/.tmp/mplconfig"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
n=${WORKERS:-6}
[[ $n =~ ^[1-8]$ ]] || { echo "WORKERS must be 1 to 8" >&2; exit 1; }
r=submission/results
run_python() {
    local prog=$1
    shift
    echo "Running $prog $*" >&2
    python3 "submission/code/$prog.py" "$@"
}
check_continuum() {
    g++ -std=c++17 -O3 -ftrapv submission/certificate/verify.cpp -o .tmp/verify
    .tmp/verify 256 < submission/certificate/trial.txt > .tmp/verified
    diff -u submission/certificate/bounds.txt .tmp/verified
    cat .tmp/verified
    python3 submission/shell-cert/verify.py > .tmp/shell-bounds
    diff -u submission/shell-cert/bounds.txt .tmp/shell-bounds
    cat .tmp/shell-bounds
}
check_precise() {
    g++ -std=c++17 -O3 -fwrapv submission/certificate/precise.cpp -o .tmp/precise
    .tmp/precise 256 < submission/certificate/trial.txt > .tmp/precise_bounds
    diff -u submission/certificate/precise_bounds.txt .tmp/precise_bounds
    cat .tmp/precise_bounds
}
compare_bounds() {
    python3 submission/certificate/compare.py > .tmp/compare_bounds
    diff -u "$r/comparison.json" .tmp/compare_bounds
    cat .tmp/compare_bounds
}
check_individual() {
    run_python paircheck --n 128 512
    run_python bigcheck --n 512 2048 4096
    run_python edgecheck
    run_python delaycheck
    run_python peakcheck
}
check_commands() {
    local mode=${1:-verify} size trial density it
    while read -r size trial density it; do
        if [[ $mode == create ]]; then
            run_python drive --n "$size" --i "$trial" --dens "$density" --save
            run_python drivecheck --n "$size" --i "$trial" --refine "$it"
            run_python driveout --n "$size" --i "$trial" --record
        else
            run_python drivecheck --n "$size" --i "$trial"
            run_python driveout --n "$size" --i "$trial"
        fi
    done <<'CONFIG'
32 0 8 2
32 1 16 2
64 0 16 2
128 0 16 3
CONFIG
}
check_digital() {
    local mode=${1:-verify} size trial bits
    # These stages rely on the separate nominal command verification.
    while read -r size trial bits; do
        if [[ $mode == create ]]; then
            run_python digitinput --n "$size" --i "$trial" --record
            run_python digital --n "$size" --i "$trial" --bits "$bits" --record
        else
            run_python digitinput --n "$size" --i "$trial"
            run_python digital --n "$size" --i "$trial"
        fi
    done <<'WORDS'
32 0 24
32 1 24
64 0 28
128 0 34
WORDS
}
step_large() {
    run_python forward run --workers "$n"
    run_python forward report
}
check_receiver() {
    if [[ ${1:-verify} == create ]]; then
        run_python export_receiver
        run_python verified_receiver "$r/receiver_windows.npz" --batch --output "$r/receiver_proof.json"
    else
        run_python verified_receiver "$r/receiver_windows.npz" --batch --output .tmp/receiver_proof.json
        diff -u "$r/receiver_proof.json" .tmp/receiver_proof.json
    fi
    run_python receiver_compare
}
check_tolerance() {
    if [[ ${1:-verify} == create ]]; then
        run_python receiver_guard "$r/receiver_windows.npz" --output "$r/receiver_guard.json"
    else
        run_python receiver_guard "$r/receiver_windows.npz" --output .tmp/receiver_guard.json
        diff -u "$r/receiver_guard.json" .tmp/receiver_guard.json
    fi
}
summarize() {
    run_python analyze
    run_python innovations report
    run_python variance_test
    run_python forward report
    run_python forecast report
    run_python certstats
    run_python bigread --n 512 2048 4096 --summary
    run_python maps report
    run_python local stats
    run_python tagstats
    run_python balanced report
    run_python optics --experiments pilot tx
    run_python device report
    run_python stitch --report
    run_python figures
}
regenerate() {
    run_python predictions
    run_python prescribe_test > "$r/prescribe_test.json"
    run_python ensemble --workers "$n"
    run_python ensemble --workers "$n" --draws 256
    run_python analyze
    run_python innovations predict
    run_python audit
    run_python ballcheck
    run_python windowcheck
    python3 -c 'import sys; sys.path.insert(0, "submission/code"); from transmit import export_sample; export_sample()'
    run_python reset "$r/launch_pair.npz" "$r/reset.npz" --index 816 --check
    run_python pulse "$r/launch_pair.npz" "$r/pulse.npz" --seed 584014 --check > "$r/pulse.json"
    run_python paircheck --create --n 128 512
    check_receiver create
    check_tolerance create
    check_commands create
    check_digital create
    run_python bigcheck --n 512 2048 4096 --design --record
    run_python bigread --n 512 2048 4096 --synthesize
    run_python gapread
    run_python forward launch
    run_python forward run --workers "$n"
    run_python batchcheck draw --workers "$n"
    run_python batchcheck draw --workers "$n" --redo --mode 1
    run_python batchcheck collect
    run_python certstats --replay
    python3 submission/certificate/compare.py > "$r/comparison.json"
    run_python forecast run --workers "$n"
    for g in 4 8; do
        run_python doublets --g "$g" > "$r/doublets_$((2*g*g)).json"
    done
    run_python peakcheck --design --record
    run_python shells
    run_python shellread --workers "$n"
    run_python maps prediction
    run_python maps draw --workers "$n"
    run_python edges --workers "$n"
    run_python edgecheck --create
    run_python edgerefine
    run_python delay draw --workers "$n"
    run_python delay refine
    run_python delaycheck --create
    run_python local theory
    run_python local draw --workers "$n"
    run_python tag prediction
    run_python tag run --workers "$n"
    run_python balanced prediction
    run_python balanced run --workers "$n"
    run_python transmit --legacy --workers "$n"
    run_python transmit --sample --workers "$n"
    run_python receiver --workers "$n"
    run_python pilot --workers "$n"
    run_python bandgrad
    run_python device run --workers "$n"
    run_python stitch --workers "$n"
    summarize
    run_python quick > "$r/quick.txt"
}
action=${1:-demo}
if [[ $action != continuum && $action != precise && $action != receiver && $action != tolerance && $action != doublets ]]; then make -C submission/code; fi
case "$action" in
    demo)
        run_python demo "$r/big_fields_4096_0.npz" --compare "$r/big_proof_4096_0.json"
        run_python scan "$r/scan_input.npz" .tmp/scan.npz
        run_python meter "$r/window_A_0.npz" .tmp/dos.npz --seed 75173062
        run_python reset "$r/launch_pair.npz" .tmp/reset.npz --index 816 --check
        run_python pulse "$r/launch_pair.npz" .tmp/pulse.npz --seed 584014 --check
        run_python prescribe submission/example.json --out .tmp/demo.npz
        run_python prescribe_test
        ;;
    continuum) check_continuum ;;
    precise) check_precise ;;
    forecast)
        run_python forecast run --workers "$n"
        run_python forecast report
        ;;
    doublets)
        for g in 4 8; do
            run_python doublets --g "$g" > .tmp/doublets.json
            diff -u "$r/doublets_$((2*g*g)).json" .tmp/doublets.json
            cat .tmp/doublets.json
        done
        ;;
    individual) check_individual ;;
    commands) check_commands ;;
    digital) check_commands; check_digital ;;
    forward) step_large ;;
    receiver) check_receiver ;;
    tolerance) check_tolerance ;;
    ensemble)
        run_python batchcheck verify --workers "$n"
        run_python certstats
        compare_bounds
        ;;
    read)
        run_python bigread --n 512 2048 4096
        run_python gapread
        ;;
    summarize) summarize ;;
    regenerate) regenerate ;;
    *) echo "Choose demo, continuum, precise, forecast, doublets, individual, commands, digital, forward, receiver, tolerance, ensemble, read, summarize or regenerate." >&2; exit 1 ;;
esac

