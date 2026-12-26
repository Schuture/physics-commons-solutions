#!/usr/bin/env bash
# Revised PC-004108. Use the archived ranks directly, never new search ranks.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
quick=0
if [[ ${1:-} == --smoke ]]; then quick=1; shift; fi
if (( quick )); then out=build/smoke; else out=${OUT:-build/rerun}; fi
mkdir -p "$out"
if [[ ! -x build/free_energy || free_energy.cpp -nt build/free_energy || ch4_pimc.hpp -nt build/free_energy ]]; then
    bash build.sh free_energy
fi
if (( $# == 0 )); then set -- fm3m flex_fm3m q_r5 q_r0 st_r0 repeat_q_r5 fixed_q_r5 fixed_q_r0 fixed_st_r0; fi
for name in "$@"; do
    eq=1800; prod=1400; strain=1; tieq=160; blocks=20; bs=20; ng=10; P=8
    case "$name" in
        fm3m)  seed=2305; opt=(--proto fm3m --rep 2 --vpm 48.5); eq=1000; strain=0;;
        flex_fm3m) seed=2301; opt=(--proto fm3m --rep 2 --vpm 48.5);;
        q_r5)  seed=2302; opt=(--json csp_opls06_50K_q.json --rank 5);;
        repeat_q_r5) seed=4302; opt=(--json csp_opls06_50K_q.json --rank 5);;
        q_r0)  seed=2303; opt=(--json csp_opls06_50K_q.json --rank 0); eq=1400; tieq=120; blocks=12;;
        st_r0) seed=2304; opt=(--json csp_opls06_50K_st.json --rank 0); eq=1400; tieq=120; blocks=12;;
        fixed_q_r5) seed=3302; opt=(--json csp_opls06_50K_q.json --rank 5);;
        fixed_q_r0) seed=3303; opt=(--json csp_opls06_50K_q.json --rank 0);;
        fixed_st_r0) seed=3304; opt=(--json csp_opls06_50K_st.json --rank 0);;
        *) echo "Unrecognized run '$name'" >&2; exit 2;;
    esac
    if [[ $name == fixed_* ]]; then
        # Shape-constrained controls, volume and site positions still sampled.
        strain=0; eq=120; prod=200; tieq=100; blocks=12
    fi
    if (( quick )); then
        # Exercise the same code paths using much shorter trajectories.
        P=2; eq=12; prod=40; ng=4; tieq=4; blocks=8; bs=4
    fi
    echo "Running $name"
    build/free_energy "${opt[@]}" --qH 0.060 --T 50 --PGPa 0 --rc 10.5 --P "$P" --spin 0 \
         --kE 700 --krot 0 --strain "$strain" --dstr 0.045 --npt_eq "$eq" --npt_prod "$prod" \
         --nlam "$ng" --ti_eq "$tieq" --ti_blocks "$blocks" --ti_bs "$bs" --seed "$seed" \
         --hist "$out/hist_50K_P${P}_$name.dat" --out "$out/$name.json" | tee "$out/$name.log"
done
