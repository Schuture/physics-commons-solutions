#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$(dirname "$0")"

if [ "${1:-}" = "--all" ]; then
  echo "=== Rebuilding C engines ==="
  gcc -O3 -march=native -Wall -Wextra hs_fast.c -lm -o hs_fast
  gcc -O3 -march=native -Wall -Wextra aqs_jam.c -lm -o aqs_jam
  gcc -O3 -march=native -Wall -Wextra swap_fire.c -lm -o swap_fire
  echo "=== Full regeneration note: see solution.md §8 for exact commands ==="
  exit 0
fi

echo "=== 1. Compile C engines (sanity check) ==="
gcc -O3 -march=native -Wall -Wextra hs_fast.c -lm -o .hs_fast_chk
gcc -O3 -march=native -Wall -Wextra aqs_jam.c -lm -o .aqs_jam_chk
gcc -O3 -march=native -Wall -Wextra swap_fire.c -lm -o .swap_fire_chk

echo "=== 2. Verify FCC calibration, Jin-Yoshino crystal packing benchmarks, and fcc_rand_864.cfg ==="
python3 fcc_benchmark.py > .fcc_repro.json
python3 -c "
import json
a = json.load(open('fcc_benchmark.json'))
b = json.load(open('.fcc_repro.json'))
assert abs(a['FCC_mono_N500']['Q6w_mean'] - b['FCC_mono_N500']['Q6w_mean']) < 1e-12
assert abs(a['crystal_packing_benchmarks_JY_c045']['phi_AlB2_max_from_JY_PD']['phi_mix'] - b['crystal_packing_benchmarks_JY_c045']['phi_AlB2_max_from_JY_PD']['phi_mix']) < 1e-12
print('FCC Q6w =', round(b['FCC_mono_N500']['Q6w_mean'], 10), '| AlB2+FCC mix =', round(b['crystal_packing_benchmarks_JY_c045']['phi_AlB2_max_from_JY_PD']['phi_mix'], 6))
"
./.hs_fast_chk audit fcc_rand_864.cfg
python3 verify_cert.py fcc_rand_864.cfg --skip-lp --skip-vor --out-json .fcc_rand_repro.json > /dev/null
python3 -c "
import json
d = json.load(open('.fcc_rand_repro.json'))
assert d['N'] == 864 and abs(d['phi'] - 0.45) < 1e-12 and d['P_D']['KS_p'] > 0.99
print(f\"  OK fcc_rand_864.cfg (initial FCC lattice state): N={d['N']} phi={d['phi']:.6f} KS_p={d['P_D']['KS_p']:.4f}\")
"
./.aqs_jam_chk arc_bisect fcc_rand_864.cfg 0.640 0.655 1e-4 1e-12 20000 | grep -E "BRACKET|PHI_IJ"

echo "=== 3. Audit all saved configuration certificates (exact P(D), O(N^2) overlaps, LP, Hessian, B, G, Q6w, fractionation) ==="
declare -A RIGID_DPHI=(
  [cert_n250_iso]="1e-3"
  [cert_n500_iso]="1e-4"
  [cert_n500_iso_s2]="1e-3"
  [cert_n500_iso_s3]="1e-3"
  [cert_n1000_iso]="1e-3"
  [cert_n2000_iso]="1e-3"
  [cert_n500_sj700]="1e-3"
  [cert_n500_sj685]="1e-3"
  [cert_n1000_sj700]="1e-4"
  [cert_n2000_sj700]="1e-3"
)
for name in cert_n250_iso cert_n500_iso cert_n500_iso_s2 cert_n500_iso_s3 cert_n1000_iso cert_n2000_iso cert_n500_sj700 cert_n500_sj685 cert_n1000_sj700 cert_n2000_sj700; do
  cfg="certs/${name}.cfg"
  dp="${RIGID_DPHI[$name]}"
  echo "--- Checking $cfg (rigid eval dphi=$dp) ---"
  ./.hs_fast_chk audit "$cfg"
  ./.aqs_jam_chk eval_moduli "$cfg" "$dp" .mod_repro.cfg 1e-13 60000
  python3 verify_cert.py "$cfg" --moduli-cfg .mod_repro.cfg --n-perm 200 --out-json ".${name}_repro.json" > /dev/null
  python3 -c "
import json
d = json.load(open('.${name}_repro.json'))
ref = json.load(open('certs/${name}.json'))
assert d['overlap_free'], 'Overlap detected!'
assert d['min_gap'] >= 0.0, f'Negative gap {d[\"min_gap\"]}'
assert abs(d['phi'] - ref['phi']) < 1e-12
assert d['P_D']['KS_p'] > 0.99, f'KS failed: {d[\"P_D\"][\"KS_p\"]}'
hm = d['harmonic_moduli']
assert hm['n_neg_nonrot'] == 0, f'Negative Hessian mode: {hm[\"n_neg_nonrot\"]}'
assert hm['B'] > 0 and hm['G'] > 0, f'Not rigid! B={hm[\"B\"]} G={hm[\"G\"]}'
o = d['order_and_fractionation']
assert o['f_xtal_TWF'] < 0.02, f'Crystalline! {o[\"f_xtal_TWF\"]}'
print(f\"  OK phi={d['phi']:.10f} gam={d['gamma']:.5f} min_gap={d['min_gap']:.2e} Z_nr(${dp})={hm['Z_nr']:.4f} B={hm['B']:.4f} G={hm['G']:.5f} Q6w={o['Q6w_mean']:.4f} f_xtal={o['f_xtal_TWF']:.4f} z2={o['subbox_2x2x2']['z']:.2f} z3={o['subbox_3x3x3']['z']:.2f}\")
"
done

echo "=== 4. Verify near-isostatic rigidity of cert_n500_iso at dphi=1e-5 ==="
./.aqs_jam_chk eval_moduli certs/cert_n500_iso.cfg 1e-5 .mod_repro.cfg 1e-13 60000
python3 verify_cert.py certs/cert_n500_iso.cfg --moduli-cfg .mod_repro.cfg --skip-lp --skip-vor --out-json .cert_n500_d5_repro.json > /dev/null
python3 -c "
import json
hm = json.load(open('.cert_n500_d5_repro.json'))['harmonic_moduli']
assert hm['n_neg_nonrot'] == 0 and hm['B'] > 0 and hm['G'] > 0
print(f\"  OK dphi=1e-5: Nc={hm['n_overlaps']} n_nr={hm['n_nr']} Z_nr={hm['Z_nr']:.4f} B={hm['B']:.4f} G={hm['G']:.6f} n_neg={hm['n_neg_nonrot']}\")
"

echo "=== 5. Regenerate summary.json and figures ==="
python3 analyze_summary.py
python3 make_figures.py

rm -f .hs_fast_chk .aqs_jam_chk .swap_fire_chk .fcc_repro.json .fcc_rand_repro.json .mod_repro.cfg .cert_*_repro.json
echo "=== Reproduction PASSED ==="
