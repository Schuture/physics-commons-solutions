#!/usr/bin/env python3
"""Collect all PIMC-TI JSON files, compute exact Polson-Frenkel-Vega f_PFV(N),
and write clean summary tables to submission/PC-004108/summary.json."""
import glob, json, math, os

HBAR2_OVER_M_K = 2.0 * 24.253350089 / (12.0 + 4.0 * 1.007825032)  # 3.0257496 A^2*K

def enrich(d):
    N, T, V = d["N"], d["T"], d["V_pm"]
    F_phys = d["F_pm"]
    lam2 = 2.0 * math.pi * HBAR2_OVER_M_K / T
    # Exact PFV O(ln N / N)-free free energy per molecule:
    # f_PFV(N) = F_phys(N)/N + (3T/2N)*ln(N) + (T/N)*ln(V)
    # Note: F_phys/N = F_ref + TI_int + CM_corr, where CM_corr = -(3/N)*F1d + (1.5T/N)*ln(lam2/N) - (T/N)*ln(V)
    # Thus f_PFV = F_ref + TI_int - (3/N)*F1d + (1.5T/N)*ln(lam2)
    f_pfv = F_phys + (1.5 * T / N) * math.log(N) + (T / N) * math.log(V)
    d["f_PFV"] = round(f_pfv, 4)
    d["F_ref_plus_TI"] = round(d["F_ref"] + d["TI_int"], 4)
    d["pfv_shift"] = round(f_pfv - F_phys, 4)
    return d

def main():
    files = sorted(glob.glob("work/PC-004108/fe_*.json") + glob.glob("work/PC-004108/conv_*.json"))
    out = {}
    for f in files:
        key = os.path.basename(f).replace(".json", "")
        out[key] = enrich(json.load(open(f)))
    os.makedirs("submission/PC-004108", exist_ok=True)
    with open("submission/PC-004108/summary.json", "w") as fp:
        json.dump(out, fp, indent=2, sort_keys=True)
    print(f"Wrote {len(out)} records to submission/PC-004108/summary.json\n")
    groups = [
        ("SUITE A: OPLS-AA qH=0.060, T=50 K, P=8 (Quantum)", [
            "fe_50K_P8_fm3c", "fe_50K_P8_fm3m", "fe_50K_P8_hcp", "fe_50K_P8_bcc",
            "fe_50K_P8_q_r5", "fe_50K_P8_st_r0", "fe_50K_P8_q_r0"]),
        ("SUITE A_cl: OPLS-AA qH=0.060, T=50 K, P=1 (Classical)", [
            "fe_50K_P1_fm3c", "fe_50K_P1_fm3m", "fe_50K_P1_fcc_ferro", "fe_50K_P1_pa3",
            "fe_50K_P1_hcp", "fe_50K_P1_bcc", "fe_50K_P1_st_r1", "fe_50K_P1_st_r0",
            "fe_50K_P1_q_r0", "fe_50K_P1_q_r5", "fe_50K_P1_q_r2"]),
        ("SUITE A2: Nuclear-spin eq. CH4 (spin=1), T=50 K, P=8", [
            "fe_50K_P8_spin1_fm3m", "fe_50K_P8_spin1_hcp"]),
        ("SUITE B_10K_P1: OPLS-AA-oct qH=0.143, T=10 K, P=1", [
            "fe_10K_oct_P1_fm3c", "fe_10K_oct_P1_fm3m", "fe_10K_oct_P1_pa3", "fe_10K_oct_P1_hcp"]),
        ("SUITE B_10K_P8: OPLS-AA-oct qH=0.143, T=10 K, P=8", [
            "fe_10K_oct_P8_r0", "fe_10K_oct_P8_fm3c", "fe_10K_oct_P8_fm3c_krot60",
            "fe_10K_oct_P8_fm3m", "fe_10K_oct_P8_hcp"]),
        ("SUITE B_30K_P8: OPLS-AA-oct qH=0.143, T=30 K, P=8", [
            "fe_30K_oct_P8_fm3m", "fe_30K_oct_P8_fm3c", "fe_30K_oct_P8_hcp"]),
        ("CONV C1: Trotter P (fm3m, N=32, T=50 K, qH=0.060)", [
            "conv_P1_fm3m", "conv_P2_fm3m", "conv_P4_fm3m", "fe_50K_P8_fm3m",
            "conv_P12_fm3m", "conv_P12_eq_fm3m", "conv_P16_fm3m", "conv_P16_eq_fm3m"]),
        ("CONV C2: Supercell N (fm3m vs hcp, T=50 K, qH=0.060)", [
            "conv_N32_P1_fm3m_v2", "conv_N_rep3_P1_fm3m", "conv_N_rep4_P1_fm3m", "conv_N96_P1_hcp",
            "conv_N_rep2_P4_fm3m", "conv_N_rep3_P4_fm3m", "conv_N48_P4_hcp", "conv_N96_P4_hcp"]),
        ("CONV C3: Cutoff rc (fm3m, T=50 K, qH=0.060)", [
            "conv_rc8.5_P1_fm3m", "conv_rc10.5_P1_fm3m", "conv_rc12.0_P1_fm3m", "conv_rc14.0_P1_fm3m",
            "conv_rc8.5_P4_fm3m", "conv_N_rep2_P4_fm3m", "conv_rc12.0_P4_fm3m"]),
        ("CONV C4: n_lam & kE (fm3m, N=32, P=4, T=50 K)", [
            "conv_nlam6_P4_fm3m", "conv_N_rep2_P4_fm3m", "conv_nlam16_P4_fm3m",
            "conv_kE400_P4_fm3m", "conv_kE1200_P4_fm3m"]),
    ]
    for title, keys in groups:
        print(f"=== {title} ===")
        print(f"{'key':28s} {'N':>3s} {'P':>2s} {'V/N':>6s} {'a_eff':>5s} {'<L>':>5s} {'sig':>5s} {'rspr':>5s} {'F_phys':>9s} {'f_PFV':>9s} {'SE':>5s} {'tau':>4s}")
        for k in keys:
            if k not in out: continue
            r = out[k]
            print(f"{k:28s} {r['N']:3d} {r['P']:2d} {r['V_pm']:6.2f} {r['a_eff']:5.3f} {r['L_mean']:5.3f} {r['sig_tr']:5.3f} {r['rot_spread']:5.3f} {r['F_pm']:9.2f} {r['f_PFV']:9.2f} {r['F_se']:5.2f} {r['max_tau']:4.2f}")
        print()

if __name__ == "__main__":
    main()
