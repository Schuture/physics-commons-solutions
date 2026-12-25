#!/usr/bin/env bash
set -euo pipefail
OUT=suite_results.dat
FAST="--k_compact 1 --n_kseg 3 --n_wlin 4 --n_wlog 8 --w_cut_lin 0.15 --w_max 30 --n_c 4 --n_lseg 4 --n_pseg 3 --n_m 3 --m_grow 5.5 --n_m0 1 --wm_max 60"
echo "# model ref rs eta lam_ph ell T wp/EF qTF/kF Z_kF m*/m lam0_fine lam0 dlam_tri dlam_cr dlam_sig2 dlam_sig2_Z dlam_sig2_chi dlam_tot lam_vc_vert lam_vc_full RV RV_vert Z2_kF dmu2 ward_lhs ward_rhs ward_rel overlap nk nw nc nl np nm secs" > "$OUT"

# Fast 1-loop exact checks (static TF, p-wave, rs=5,6 T-scan for Tc_ME)
./plasmon_vc_v3 --model static --ref g0 --rs 2.0 --T 0.01 --do_vc 0 --do_ward 0 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 2.0 --ell 1 --T 0.01 --do_vc 0 --do_ward 0 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 2.0 --ell 2 --T 0.01 --do_vc 0 --do_ward 0 $FAST --no_header >> "$OUT"
for T in 0.002 0.005 0.01 0.015 0.02 0.03; do
  ./plasmon_vc_v3 --model rpa --ref g0 --rs 6.0 --T $T --do_vc 0 --do_ward 0 --w_cut_lin 0.2 --n_wlog 14 --w_max 60 --no_header >> "$OUT"
done
for rs in 1.0 2.0 3.0 4.0 5.0 6.0; do
  ./plasmon_vc_v3 --model rpa --ref gw0 --rs $rs --T 0.01 --do_vc 0 --do_ward 0 --w_cut_lin 0.4 --n_wlog 20 --w_max 80 --no_header >> "$OUT"
done

# Full beyond-Migdal vertex runs (14 runs)
./plasmon_vc_v3 --model rpa --ref g0 --rs 0.03 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 0.25 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 4.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 6.0 --T 0.01 $FAST --dump rpa6 --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref g0 --rs 6.0 --T 0.02 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref gw0 --rs 2.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa --ref gw0 --rs 4.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa_ko --ref g0 --rs 2.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model spp_scan --ref g0 --rs 1.0 --eta 0.1 --c4 0.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model spp_scan --ref g0 --rs 1.0 --eta 0.3 --c4 0.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model spp_scan --ref g0 --rs 1.0 --eta 1.0 --c4 0.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model spp_scan --ref g0 --rs 1.0 --eta 5.0 --c4 0.0 --T 0.01 $FAST --no_header >> "$OUT"
./plasmon_vc_v3 --model rpa_ph --ref g0 --rs 2.0 --eta 0.1 --lam_ph 0.5 --T 0.02 $FAST --no_header >> "$OUT"
# Finer w_max & nw convergence check at rs=1.0
./plasmon_vc_v3 --model rpa --ref g0 --rs 1.0 --T 0.01 --k_compact 1 --n_kseg 3 --n_wlin 4 --n_wlog 11 --w_cut_lin 0.15 --w_max 60 --n_c 4 --n_lseg 4 --n_pseg 3 --n_m 3 --m_grow 5.5 --n_m0 1 --wm_max 90 --no_header >> "$OUT"
echo "SUITE_COMPLETE"
