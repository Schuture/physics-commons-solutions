#!/usr/bin/env python3
"""Print crisp markdown summary tables from exact_verification.json and bootstrap_results.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    with open(os.path.join(HERE, 'exact_verification.json')) as f:
        ev = json.load(f)
    with open(os.path.join(HERE, 'bootstrap_results.json')) as f:
        br = json.load(f)

    print("=== EXACT VERIFICATION ===")
    print(f"max_unitarity_err_50dps: {ev['max_unitarity_err_50dps']:.3e}")
    print(f"max_bose_fermi_duality_err_50dps: {ev['max_bose_fermi_duality_err_50dps']:.3e}")
    print(f"max_thresh_duality_err_50dps: {ev['max_thresh_duality_err_50dps']:.3e}")
    print(f"analyticity: {ev['analyticity']}")
    print("critical_b4:", ev['critical_b4'])
    print("\n--- Theorem 1 Kernel ---")
    for r in ev['theorem1_kernel_checks']:
        print(f"| {r['lam']:+.2f} | {r['K_at_sB']:.1e} | {r['Kp_at_sB']:.1e} | {r['c']:.6f} | {r['cauchy_rel_err']:.2e} | {r['null_sqrt_err']:.2e} | {r['min_K_over_Sconj']:.4f} | {r['max_phase_err']:.2e} | {r['K_inf_num']:.6f} ({r['K_inf_exact']:.6f}) |")
    print("\n--- Theorem 2 Kernel ---")
    for r in ev['theorem2_kernel_checks']:
        print(f"| {r['lam']:.2f} | {r['K_inf_at_4_3']:.6f} | {r['cauchy_rel_err']:.2e} | {r['max_phase_err']:.2e} | [{r['T_inf_at_4_3']:.6f}, {r['T_thresh_at_4_3']:.6f}] | [{r['T_inf_at_2']:.6f}, {r['T_thresh_at_2']:.6f}] |")
    print("\n--- q-deformed AB Crossing ---")
    for r in ev['q_crossing_AB_checks']:
        print(f"| ({r['N']},{r['k']}) | {r['kappa']} | {r['lam']:.4f} | {r['I_sing_err']:.1e} | {r['I_reg_err']:.1e} | {r['A_sing_err']:.1e} | {r['A_reg_err']:.1e} | {r['SUN_nuI_shift']:+.2e} | {r['TypeII_nuI_shift']:+.2e} |")

    print(f"\n=== BOOTSTRAP RESULTS (runtime {br['runtime_seconds']}s) ===")
    print("\n--- A1: Single-channel convergence (sB=2.0) ---")
    for r in br['A_conv_gB2']:
        print(f"| {r['lam']:.2f} | {r['N_max']:3d} | {r['M_grid']:3d} | {r['val']:.7f} | {r['exact']:.7f} | {r['ratio']:.8f} | {r['os_viol']:+.2e} | {r['c_inf']:.4f} | {r['status']} |")
    print("\n--- A2: Single-channel (lam, sB) scan at N_max=80, M_grid=400 ---")
    for r in br['A_scan_gB2']:
        print(f"| {r['lam']:.2f} | {r['sB']:.1f} | {r['val']:.6f} | {r['exact']:.6f} | {r['ratio']:.7f} | {r['os_viol']:+.2e} | {r['status']} |")
    print("\n--- A3: Single-channel pole-free T(4/3) at N_max=80, M_grid=400 ---")
    for r in br['A_scan_polefree_T43']:
        print(f"| {r['lam']:.2f} | {r['boot_min']:.6f} | {r['exact_inf']:.6f} | {r['boot_max']:.6f} | {r['exact_thresh']:.6f} | {r['os_viol_min']:+.2e}/{r['os_viol_max']:+.2e} | {r['status_min']}/{r['status_max']} |")
    print("\n--- A4: 1D + LHC (sigma_- <= 0 on s<=0) ---")
    for r in br['A_1D_LHC']:
        print(f"| {r['lam']:.2f} | {r['val']:.4f} | {r['exact_no_LHC']:.4f} | {r['ratio']:.4f} | {r['os_viol']:+.2e} | {r['status']} |")
    print("\n--- B1: Multi-channel strict N->inf scan (sB=2.0, N1=8, N2=4, m_max=10, M_s=100) ---")
    for r in br['B_scan_gB2']:
        print(f"| {r['lam']:.2f} | {r['val']:.4f} | {r['exact_1404']:.4f} | {r['ratio']:.5f} | {r['os_viol_I']:+.2e} (m={r['os_worst_m']},s={r['os_worst_s']:.2g}) | {r['os_min_ImA']:+.1e} | {r['os_min_Ims']:+.1e} | {r['os_min_Ima']:+.1e} | {r['max_non_arg2_coeff']:.2e} | {r['status']} |")
    print("\n--- B2: Multi-channel convergence ---")
    for r in br['B_conv_gB2']:
        print(f"| {r['lam']:.2f} | ({r['N1']},{r['N2']}) | {r['m_max']:2d} | {r['M_s']:3d} | {r['K_th']:2d} | {r['val']:.4f} | {r['exact_1404']:.4f} | {r['ratio']:.5f} | {r['os_viol_I']:+.2e} | {r['os_min_ImA']:+.1e} | {r['max_non_arg2_coeff']:.2e} | {r['status']} |")
    print("\n--- B3: Multi-channel pole-free T_I(4/3) ---")
    for r in br['B_scan_polefree_T43']:
        print(f"| {r['lam']:.2f} | {r['boot_min']:.4f} | {r['exact_inf']:.4f} | {r['violI_min']:+.2e} | {r['non2_min']:.1e} | {r['boot_max']:.4f} | {r['exact_thresh']:.4f} | {r['violI_max']:+.2e} | {r['non2_max']:.1e} | {r['status_min']}/{r['status_max']} |")
    print("\n--- C1: Finite-N q-deformed max gB2 ---")
    for r in br['C_finiteN_gB2']:
        print(f"| {r['lam']:.2f} | {r['N']:3d} | {r['C_d']:.2f} | {r['C_e']:.3f} | {r['C_A']:.3f} | {r['val']:.4f} | {r['exact_inf']:.4f} | {r['ratio']:.5f} | {r['status']} |")
    print("\n--- C2: Finite-N q-deformed pole-free lam=0.50 ---")
    for r in br['C_finiteN_polefree_lam05']:
        print(f"| {r['N']:3d} | {r['C_d']:.2f} | {r['min_TI']:.4f} | {r['max_TI']:.4f} | [{r['exact_inf']:.4f}, {r['exact_thresh']:.4f}] | {r['status_min']}/{r['status_max']} |")
    print("\n--- C3: Theorem 4 check (lam=0.5, N=10, parity-even) ---")
    print(br['C_theorem4_check_N10_lam05_even'])


if __name__ == '__main__':
    main()
