"""PC-008263 Script 2b: Self-consistent HF positive control verifying spontaneous
Theta_II symmetry breaking (J_th != 0, dE < 0, exact Kirchhoff j_dp == j_pp)
right across the exact 4x4 Stoner critical coupling V_pd^{c,Fock} = 1.399 eV on
the Weber-reversed (pi-flux, s=-1) skewed-kagome model at t'=2.00 eV, plus the
V_pd=3.0 linear-response amplification check against 1/(1 - stoner_th).

Run with:
    OMP_NUM_THREADS=1 python3 submission/PC-008263/02b_hf_positive_control.py
"""
import importlib.util
import json

spec = importlib.util.spec_from_file_location("hf", "submission/PC-008263/02_hf_and_stoner.py")
hf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hf)


def main():
    out = {}
    print("=== 1. Spontaneous Theta_II onset across V_c=1.399 eV (weber_rev t'=2.00, fixed Delta_eff) ===")
    r12 = hf.run_hf_q0(24, 1.5, 2.0, 3.6, 10.5, 4.0, 1.2, n_h=1.125, s=-1, t_110=0.0, spin_sym=True, T=0.01)
    nt = r12["n_orb"][0] + r12["n_orb"][1]
    d_eff = float(3.6 + 2.0 * 1.2 * nt[0] - 2.0 * 1.2 * (nt[1] + nt[2]))
    st12 = hf.stoner_imaginary_bond(24, 1.5, 2.0, 0.0, -1, 3.6, 10.5, 4.0, 1.2, 1.125, T=0.01)
    print(f"  Matched Delta_eff={d_eff:.4f} eV (n_d={r12['n_d']:.4f}), V_c_fock={st12['V_pd_c_fock']:.3f} eV")
    onset = []
    for V in [1.2, 1.5, 1.8, 2.2]:
        r0 = hf.run_hf_q0(24, 1.5, 2.0, d_eff, 10.5, 4.0, V, n_h=1.125, s=-1, t_110=0.0,
                          fock_only_vpd=True, spin_sym=True, seed_theta=0.0, max_iter=1200, mix=0.25, T=0.01)
        r1 = hf.run_hf_q0(24, 1.5, 2.0, d_eff, 10.5, 4.0, V, n_h=1.125, s=-1, t_110=0.0,
                          fock_only_vpd=True, spin_sym=True, seed_theta=0.15, max_iter=1200, mix=0.25, T=0.01)
        row = {
            "V_pd": V, "dE": round(r1["E"] - r0["E"], 6), "J_th": round(r1["J_th"], 6),
            "j_dp": round(r1["j_dp"], 6), "j_pp": round(r1["j_pp"], 6),
            "n_d": round(r1["n_d"], 4), "it": r1["it"],
        }
        onset.append(row)
        print(f"  V={V:.1f}: dE={row['dE']:+.6f} J_th={row['J_th']:+.6f} (dp={row['j_dp']:+.6f}, pp={row['j_pp']:+.6f}) n_d={row['n_d']:.4f}")
    out["delta_eff_matched_eV"] = round(d_eff, 6)
    out["V_pd_c_fock_eV"] = round(st12["V_pd_c_fock"], 6)
    out["spontaneous_onset"] = onset

    print("\n=== 2. Linear-response RPA amplification (weber_rev_sq, t_pd=1, t_pp=0.5, D_eff=1, n_h=1.1, phi_ext=0.01) ===")
    st_sq = hf.stoner_imaginary_bond(24, 1.0, 0.5, 0.5, -1, 1.0, 0.0, 0.0, 3.0, n_h=1.1, T=0.01)
    r_v0 = hf.run_hf_q0(20, 1.0, 0.5, 1.0, 0.0, 0.0, 0.0, n_h=1.1, s=-1, t_110=0.5,
                        fock_only_vpd=True, spin_sym=True, phi_ext=0.01, max_iter=600, mix=0.25, T=0.005)
    r_v3 = hf.run_hf_q0(20, 1.0, 0.5, 1.0, 0.0, 0.0, 3.0, n_h=1.1, s=-1, t_110=0.5,
                        fock_only_vpd=True, spin_sym=True, phi_ext=0.01, max_iter=600, mix=0.25, T=0.005)
    ratio = float(r_v3["J_th"] / r_v0["J_th"])
    rpa = float(1.0 / (1.0 - st_sq["stoner_th"]))
    print(f"  J_th(V=0)={r_v0['J_th']:+.6f}, J_th(V=3)={r_v3['J_th']:+.6f}, ratio={ratio:.4f}, 1/(1-stoner_th)={rpa:.4f}")
    out["rpa_amplification"] = {
        "J_th_V0": round(r_v0["J_th"], 6), "J_th_V3": round(r_v3["J_th"], 6),
        "ratio": round(ratio, 4), "stoner_th_V3": round(st_sq["stoner_th"], 6),
        "rpa_expected": round(rpa, 4),
    }

    with open("submission/PC-008263/data_02b_hf_positive_control.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-008263/data_02b_hf_positive_control.json")


if __name__ == "__main__":
    main()
