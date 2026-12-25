"""Run comprehensive 3D spherical N=2 direct constrained search benchmarks for PC-011187:
  1. Exact DVR recovery & Euler-Lagrange -v_ext verification for H-, He(1S), Li+, Be2+, He(3S).
  2. Radial grid convergence (Mr = 16, 24, 32, 44) and partial-wave convergence (L = 0..8).
  3. Direct input of PySCF FCI/cc-pV5Z (He) & aug-cc-pVQZ (H-) densities (no potential!).
  4. Non-interacting limit V_ee = 0 (recover exact T_W[n]) & high-Z series (Z=2,3,4,6,10).
  5. Convex-combination 3D density slice rho(alpha) = alpha n_He + (1-alpha) n_Be2+.
  6. Independent Mori-Sanchez & Cohen (2018) 2^2-point stochastic cross-check on 3D He.
"""
import json
import math
import time
import numpy as np
from dcs_spherical import SphericalDCS, mori_sanchez_cohen_3d_check


def vext_err(r, m, lam, Z, thresh=1e-8):
    v_true = -Z / r
    mask = m > thresh
    shift = float(np.dot(m[mask], lam[mask] + v_true[mask]) / np.sum(m[mask]))
    diff = (lam[mask] - shift) - (-v_true[mask])
    return float(np.max(np.abs(diff))), float(math.sqrt(np.dot(m[mask], diff * diff) / np.sum(m[mask])))


def main():
    t0 = time.time()
    out = {}

    # ---------------------------------------------------------------
    # 1. Exact DVR recovery & Euler-Lagrange check: isoelectronic + 3S
    # ---------------------------------------------------------------
    print("=== 1. Exact 3D spherical N=2 recovery (H-, He 1S, Li+, Be2+, He 3S) ===")
    iso_configs = [
        ("H_minus", 1.0, 0, 28, 4, 40.0, 2.0),
        ("He_1S",   2.0, 0, 28, 4, 22.0, 0.8),
        ("Li_plus", 3.0, 0, 28, 4, 16.0, 0.55),
        ("Be_2plus",4.0, 0, 28, 4, 12.0, 0.4),
        ("He_3S",   2.0, 2, 28, 3, 35.0, 1.2),
    ]
    out["exact_recovery"] = []
    for name, Z, spin, Mr, L, rmax, rscale in iso_configs:
        s = SphericalDCS(Mr=Mr, L=L, r_max=rmax, r_scale=rscale, spin=spin)
        gs = s.exact_ground_state(Z=Z)
        res = s.solve(gs["m"], maxiter=600, gtol=1e-10)
        vmax, vrms = vext_err(s.r, gs["m"], res["lam"], Z, thresh=1e-8)
        row = {
            "name": name, "Z": Z, "spin": spin, "Mr": Mr, "L": L,
            "r_max": rmax, "r_scale": rscale,
            "E_exact": gs["E"], "F_exact": gs["F"], "T_exact": gs["T"], "Vee_exact": gs["Vee"],
            "F_init_ks": res["F_init"], "F_dcs": res["F"], "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "dF": res["F"] - gs["F"], "Ec_captured": res["F_init"] - res["F"],
            "dens_linf": res["dens_linf"], "dens_l1": res["dens_l1"],
            "el_resid": res["el_resid"], "vext_max_err": vmax, "vext_rms_err": vrms,
            "top_noon": res["top_noon"][:4], "nit": res["nit"], "time_s": res["time_s"],
        }
        out["exact_recovery"].append(row)
        print(f"  {name:9s}: F_KS={row['F_init_ks']:.7f} -> F_DCS={row['F_dcs']:.8f} (exact {row['F_exact']:.8f}, dF={row['dF']:+.2e}) "
              f"dens={row['dens_linf']:.1e} v_rms={vrms:.2e} EL={row['el_resid']:.1e} ({res['nit']} it, {res['time_s']}s)")

    # ---------------------------------------------------------------
    # 2. Radial grid convergence (He 1S, L=4) + one size beyond (Mr=44)
    # ---------------------------------------------------------------
    print("\n=== 2. Radial grid convergence (He 1S, L=4, r_max=22, r_scale=0.8) ===")
    out["he_mr_conv"] = []
    for Mr in [14, 20, 28, 36, 44]:
        s = SphericalDCS(Mr=Mr, L=4, r_max=22.0, r_scale=0.8, spin=0)
        gs = s.exact_ground_state(Z=2.0)
        res = s.solve(gs["m"], maxiter=600, gtol=1e-10)
        vmax, vrms = vext_err(s.r, gs["m"], res["lam"], 2.0)
        row = {
            "Mr": Mr, "L": 4, "E_exact": gs["E"], "F_exact": gs["F"],
            "F_init_ks": res["F_init"], "F_dcs": res["F"], "dF": res["F"] - gs["F"],
            "dens_linf": res["dens_linf"], "el_resid": res["el_resid"],
            "vext_rms_err": vrms, "time_s": res["time_s"], "nit": res["nit"],
        }
        out["he_mr_conv"].append(row)
        print(f"  Mr={Mr:2d}: E_ex={gs['E']:.9f} F_ex={gs['F']:.9f} F_dcs={res['F']:.9f} dF={row['dF']:+.2e} v_rms={vrms:.2e} ({res['time_s']}s)")

    # ---------------------------------------------------------------
    # 3. Partial-wave convergence L = 0..8 on fixed He density (Mr=24)
    #    (Target density = L=8 exact He density, showing monotonic upper bound!)
    # ---------------------------------------------------------------
    print("\n=== 3. Partial-wave monotonic convergence (He 1S, fixed L=8 target density, Mr=24) ===")
    s_ref = SphericalDCS(Mr=24, L=8, r_max=22.0, r_scale=0.8, spin=0)
    gs_ref = s_ref.exact_ground_state(Z=2.0)
    m_he = gs_ref["m"]
    print(f"  Ref L=8: E={gs_ref['E']:.9f} F={gs_ref['F']:.9f} T={gs_ref['T']:.9f} Vee={gs_ref['Vee']:.9f} (exact Pekeris ~ -2.903724377)")
    out["he_L_conv"] = []
    chi_prev = None
    for L in [0, 1, 2, 3, 4, 5, 6, 7, 8]:
        s = SphericalDCS(Mr=24, L=L, r_max=22.0, r_scale=0.8, spin=0)
        if chi_prev is not None:
            chi0 = np.zeros((L + 1, 24, 24))
            chi0[:L] = chi_prev
            res = s.solve(m_he, chi_init=chi0, maxiter=600, gtol=1e-10)
        else:
            res = s.solve(m_he, maxiter=600, gtol=1e-10)
        chi_prev = res["U"]
        vmax, vrms = vext_err(s.r, m_he, res["lam"], 2.0)
        row = {
            "L": L, "Mr": 24, "F_ref_L8": gs_ref["F"], "F_ks": res["F_init"],
            "F_dcs": res["F"], "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "F_minus_Fref": res["F"] - gs_ref["F"],
            "frac_Ec": (res["F_init"] - res["F"]) / (res["F_init"] - gs_ref["F"]),
            "dens_linf": res["dens_linf"], "el_resid": res["el_resid"],
            "vext_rms_err": vrms, "time_s": res["time_s"], "nit": res["nit"],
        }
        out["he_L_conv"].append(row)
        print(f"  L={L}: F_dcs={res['F']:.9f} F-Fref={row['F_minus_Fref']:+.3e} frac_Ec={100*row['frac_Ec']:6.2f}% "
              f"dens={res['dens_linf']:.1e} v_rms={vrms:.2e} ({res['time_s']}s)")

    # Also run L=10 check on Mr=20 (one angular cutoff beyond L=8!) to measure remaining L>8 tail
    print("\n=== 3b. Partial-wave L=8 vs L=10 check (Mr=20, He 1S) ===")
    out["he_L_tail"] = []
    for L in [6, 8, 10]:
        s = SphericalDCS(Mr=20, L=L, r_max=22.0, r_scale=0.8, spin=0)
        gs = s.exact_ground_state(Z=2.0)
        out["he_L_tail"].append({"L": L, "Mr": 20, "E": gs["E"], "F": gs["F"], "T": gs["T"], "Vee": gs["Vee"]})
        print(f"  Mr=20 L={L:2d}: E={gs['E']:.9f} F={gs['F']:.9f} T={gs['T']:.9f} Vee={gs['Vee']:.9f}")

    # ---------------------------------------------------------------
    # 4. Direct input of PySCF FCI densities (He cc-pV5Z & H- aug-cc-pVQZ)
    # ---------------------------------------------------------------
    print("\n=== 4. PySCF FCI target densities fed directly into SphericalDCS (no potential!) ===")
    out["pyscf_input"] = []
    ref_json = json.load(open("data/ref_benchmarks.json"))
    for label, fname, Z, rmax, rscale in [
        ("He", "data/ref_He_cc-pV5Z.npz", 2.0, 22.0, 0.8),
        ("H_minus", "data/ref_H_minus_aug-cc-pVQZ.npz", 1.0, 40.0, 2.0),
    ]:
        d = np.load(fname, allow_pickle=True)
        dm1 = d["dm1_ao"]
        basis = str(d["basis"]); sym = str(d["sym"]); q = int(d["charge"]); spin = int(d["spin"])
        fci_ref = [x for x in ref_json["atoms"][label] if x["basis"] == basis][0]
        s = SphericalDCS(Mr=32, L=6, r_max=rmax, r_scale=rscale, spin=0)
        m_py, n_r, nelec_int = s.pyscf_density_m(sym, q, spin, basis, dm1)
        res = s.solve(m_py, maxiter=600, gtol=1e-9)
        vmax, vrms = vext_err(s.r, m_py, res["lam"], Z, thresh=1e-6)
        row = {
            "name": label, "basis": basis, "Mr": 32, "L": 6,
            "nelec_quad": nelec_int,
            "F_fci_pyscf": fci_ref["F_fci"], "T_fci_pyscf": fci_ref["T_fci"], "Vee_fci_pyscf": fci_ref["Vee_fci"],
            "F_ks": res["F_init"], "F_dcs": res["F"], "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "dF_vs_fci": res["F"] - fci_ref["F_fci"],
            "dens_linf": res["dens_linf"], "dens_l1": res["dens_l1"],
            "vext_rms_err": vrms, "time_s": res["time_s"],
        }
        out["pyscf_input"].append(row)
        print(f"  {label:8s} ({basis}, N_quad={nelec_int:.10f}): F_FCI={fci_ref['F_fci']:.7f} F_KS={res['F_init']:.7f} "
              f"F_DCS={res['F']:.7f} (dF={row['dF_vs_fci']:+.3e}) dens={res['dens_linf']:.1e} ({res['time_s']}s)")

    # ---------------------------------------------------------------
    # 5. Limiting case V_ee = 0 (recover exact T_W[n]) & high-Z scaling
    # ---------------------------------------------------------------
    print("\n=== 5. Limiting case V_ee = 0 (exact T_s = T_W) & high-Z scaling (Mr=24, L=4) ===")
    s_free = SphericalDCS(Mr=24, L=0, r_max=22.0, r_scale=0.8, spin=0)
    gs_he = s_free.exact_ground_state(Z=2.0)
    s_free.v_llp[:] = 0.0
    res_free = s_free.solve(gs_he["m"], maxiter=200, gtol=1e-12)
    T_W_dvr = float(2.0 * np.dot(np.sqrt(gs_he["m"]), s_free.T0 @ np.sqrt(gs_he["m"])))
    out["vee0_limit"] = {
        "T_W_dvr": T_W_dvr, "F_dcs_vee0": res_free["F"], "diff": res_free["F"] - T_W_dvr,
        "dens_linf": res_free["dens_linf"],
    }
    print(f"  V_ee=0: T_W={T_W_dvr:.12f}, F_DCS={res_free['F']:.12f}, diff={res_free['F']-T_W_dvr:+.2e}")

    out["high_z"] = []
    for Z in [1.0, 2.0, 3.0, 4.0, 6.0, 10.0]:
        s = SphericalDCS(Mr=24, L=4, r_max=28.0 / Z, r_scale=1.6 / Z, spin=0)
        if Z == 1.0:
            s = SphericalDCS(Mr=24, L=4, r_max=40.0, r_scale=2.0, spin=0)
        gs = s.exact_ground_state(Z=Z)
        res = s.solve(gs["m"], maxiter=600, gtol=1e-9)
        Ec_dcs = res["F"] - res["F_init"]
        out["high_z"].append({
            "Z": Z, "E_exact": gs["E"], "F_exact": gs["F"], "F_ks": res["F_init"],
            "F_dcs": res["F"], "dF": res["F"] - gs["F"], "Ec_dcs": Ec_dcs,
            "dens_linf": res["dens_linf"],
        })
        print(f"  Z={Z:4.1f}: F_exact={gs['F']:.7f} F_DCS={res['F']:.7f} dF={res['F']-gs['F']:+.2e} Ec={Ec_dcs:.6f}")

    # ---------------------------------------------------------------
    # 6. Convex-combination 3D density slice: alpha n_He + (1-alpha) n_Be2+
    #    (Direct constrained search with NO external potential / NO inversion!)
    # ---------------------------------------------------------------
    print("\n=== 6. 3D convex-combination density slice: alpha n_He + (1-alpha) n_Be2+ (Mr=24, L=4) ===")
    s_mix = SphericalDCS(Mr=24, L=4, r_max=22.0, r_scale=0.6, spin=0)
    m_he_m = s_mix.exact_ground_state(Z=2.0)["m"]
    m_be_m = s_mix.exact_ground_state(Z=4.0)["m"]
    out["convex_slice"] = []
    for alpha in [0.0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0]:
        m_a = alpha * m_he_m + (1.0 - alpha) * m_be_m
        res = s_mix.solve(m_a, maxiter=600, gtol=1e-9)
        row = {
            "alpha": alpha, "F_ks": res["F_init"], "F_dcs": res["F"],
            "T_dcs": res["T"], "Vee_dcs": res["Vee"],
            "Ec_dcs": res["F"] - res["F_init"],
            "dens_linf": res["dens_linf"], "el_resid": res["el_resid"],
            "top_noon": res["top_noon"][:4], "time_s": res["time_s"],
        }
        out["convex_slice"].append(row)
        print(f"  alpha={alpha:.1f}: F_KS={res['F_init']:.7f} F_DCS={res['F']:.7f} Ec={row['Ec_dcs']:.6f} "
              f"dens={res['dens_linf']:.1e} EL={res['el_resid']:.1e}")

    # Check discrete convexity vs endpoints
    F0 = out["convex_slice"][0]["F_dcs"]
    F1 = out["convex_slice"][-1]["F_dcs"]
    for row in out["convex_slice"]:
        lin = row["alpha"] * F1 + (1.0 - row["alpha"]) * F0
        row["F_minus_chord"] = row["F_dcs"] - lin
        print(f"    alpha={row['alpha']:.1f}: F_DCS - chord = {row['F_minus_chord']:+.6f} (<=0 means convex!)")

    # ---------------------------------------------------------------
    # 7. Independent cross-check: Mori-Sanchez & Cohen 2^2-point moves
    # ---------------------------------------------------------------
    print("\n=== 7. Mori-Sanchez & Cohen (2018) 2^2-point cross-check on 3D He (Mr=12, L=0) ===")
    s_msc = SphericalDCS(Mr=12, L=0, r_max=15.0, r_scale=0.8, spin=0)
    gs_msc = s_msc.exact_ground_state(Z=2.0)
    out_sk = s_msc.solve(gs_msc["m"], maxiter=300, gtol=1e-11)
    out_mc = mori_sanchez_cohen_3d_check(s_msc, gs_msc["m"], n_cycles=60000, seed=7)
    out["msc_crosscheck"] = {
        "Mr": 12, "L": 0, "F_exact": gs_msc["F"],
        "F_sinkhorn": out_sk["F"], "dens_sinkhorn": out_sk["dens_linf"],
        "F_msc": out_mc["F"], "dens_msc": out_mc["dens_linf"], "accepted_msc": out_mc["accepted"],
        "diff_msc_minus_sk": out_mc["F"] - out_sk["F"],
    }
    print(f"  Exact:    {gs_msc['F']:.10f}")
    print(f"  Sinkhorn: {out_sk['F']:.10f} (err={out_sk['F']-gs_msc['F']:+.2e}, dens={out_sk['dens_linf']:.1e})")
    print(f"  MSC 2^2:  {out_mc['F']:.10f} (diff={out_mc['F']-out_sk['F']:+.2e}, dens={out_mc['dens_linf']:.1e}, acc={out_mc['accepted']})")

    # Save JSON and also save He exact+DCS radial data for plotting/inspection
    with open("data/spherical_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nAll spherical experiments done in {time.time()-t0:.1f}s -> data/spherical_results.json")


if __name__ == "__main__":
    main()
