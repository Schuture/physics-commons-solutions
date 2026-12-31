"""Targeted supplement for Part 1 (PC-007082):
1. Finite sublimation relaxation timescale tau_sub sweep AT the FRADO-vs-OL25 divergence point
   (M=1e8 M_sun, R=12000 r_g, Gamma=0.35, Z=3 Z_sun, gray k0=25).
2. Pure FRADO vs OL25 asymptotic check: setting T_evap(rho) -> 1500 K, tau_sub -> 0, dT -> 0.5 K recovers FRADO!
3. Launch height z0/R0 sensitivity (0.005, 0.015, 0.03, 0.05) and rho_surface sensitivity (1e-15, 1e-13, 1e-11 g/cm^3).
4. Scan along R=12000 r_g, Z=3 across Gamma comparing FRADO, reversible OL25, and irreversible OL25.
5. UV/IR opacity ratio gamma_uv sweep at (R=12000 r_g, Gamma=0.70, Z=1).
6. Save data/extra_part1_checks.json.
"""

import json
import os
import sys
import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(SRC_DIR)
sys.path.insert(0, SRC_DIR)
import part1_dust_global_escape as p1


def main():
    print("=== 1. tau_sub sweep at divergence point (R=12000 r_g, Gamma=0.35, Z=3, gray) ===")
    r_fr = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="frado_fixed", shield_H_over_R=0.05, n_Rp=48, n_phi=32)
    print(f"  FRADO fixed 1500 K: status={r_fr['status']}, z_max/R0={r_fr.get('z_max_R0',0):.3f}, v_inf={r_fr.get('v_inf_kms',0):.1f} km/s, T_d0={r_fr['T_d0']:.1f} K")
    tau_rows = []
    for ts in [0.0, 0.1, 0.5, 1.0, 5.0, 20.0, 100.0]:
        r = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="owen2025", shield_H_over_R=0.05, tau_sub_yr=ts, n_Rp=48, n_phi=32)
        tau_rows.append({"tau_sub_yr": ts, "status": r["status"], "z_max_R0": r.get("z_max_R0", 0.0), "v_inf_kms": r.get("v_inf_kms", 0.0), "T_d0": r["T_d0"]})
        print(f"  OL25 tau_sub={ts:6.2f} yr: status={r['status']:11s}, z_max/R0={r.get('z_max_R0',0):6.3f}, v_inf={r.get('v_inf_kms',0):7.1f} km/s")

    print("\n=== 2. FRADO vs OL25 asymptotic limit (fixed T_evap=1500, dT=0.5 K -> FRADO) ===")
    orig_Te = p1.T_evap_owen2025
    p1.T_evap_owen2025 = lambda rho: 1500.0 + 0.0 * np.asarray(rho)
    r_lim_ol = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="owen2025_irrev", dT=0.5, shield_H_over_R=0.05, n_Rp=48, n_phi=32)
    p1.T_evap_owen2025 = orig_Te
    print(f"  FRADO : z_max={r_fr.get('z_max_R0',0):.4f}, v_inf={r_fr.get('v_inf_kms',0):.2f} km/s")
    print(f"  OL25->: z_max={r_lim_ol.get('z_max_R0',0):.4f}, v_inf={r_lim_ol.get('v_inf_kms',0):.2f} km/s")

    print("\n=== 3. z0/R0 and rho_surface sensitivity at (R=12000 r_g, Gamma=0.35, Z=3, gray) ===")
    z0_rows = []
    for z0 in [0.005, 0.015, 0.03, 0.05]:
        rf = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="frado_fixed", shield_H_over_R=0.05, z0_over_R0=z0, n_Rp=48, n_phi=32)
        ro = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="owen2025", shield_H_over_R=0.05, z0_over_R0=z0, n_Rp=48, n_phi=32)
        z0_rows.append({"z0_over_R0": z0, "frado_status": rf["status"], "frado_vinf": rf.get("v_inf_kms", 0.0), "ol25_status": ro["status"], "ol25_zmax": ro.get("z_max_R0", 0.0), "ol25_vinf": ro.get("v_inf_kms", 0.0)})
        print(f"  z0/R0={z0:.3f}: FRADO={rf['status']} (v={rf.get('v_inf_kms',0):.0f}) | OL25={ro['status']} (z={ro.get('z_max_R0',0):.2f}, v={ro.get('v_inf_kms',0):.0f})")

    rho_rows = []
    for rs in [1e-15, 1e-13, 1e-11]:
        ro = p1.launch_cloud_trajectory(12000.0, 1e8, 0.35, Z_rel=3.0, model="owen2025", shield_H_over_R=0.05, rho_surface=rs, n_Rp=48, n_phi=32)
        rho_rows.append({"rho_surface": rs, "status": ro["status"], "z_max_R0": ro.get("z_max_R0", 0.0), "v_inf_kms": ro.get("v_inf_kms", 0.0), "Tevap_init": float(p1.T_evap_owen2025(rs))})
        print(f"  rho_surf={rs:.0e} (T_evap0={p1.T_evap_owen2025(rs):.0f} K): OL25={ro['status']}, z_max={ro.get('z_max_R0',0):.3f}, v_inf={ro.get('v_inf_kms',0):.1f}")

    print("\n=== 4. Scan R=12000, Z=3 across Gamma (compare FRADO vs OL25 vs OL25_irrev) ===")
    scan12000 = []
    for g in [0.10, 0.15, 0.20, 0.25, 0.35, 0.50, 0.65, 0.80, 0.95]:
        rf = p1.launch_cloud_trajectory(12000.0, 1e8, g, Z_rel=3.0, model="frado_fixed", shield_H_over_R=0.05, n_Rp=48, n_phi=32)
        ro = p1.launch_cloud_trajectory(12000.0, 1e8, g, Z_rel=3.0, model="owen2025", shield_H_over_R=0.05, n_Rp=48, n_phi=32)
        ri = p1.launch_cloud_trajectory(12000.0, 1e8, g, Z_rel=3.0, model="owen2025_irrev", shield_H_over_R=0.05, n_Rp=48, n_phi=32)
        scan12000.append({
            "Gamma": g, "T_d0": rf["T_d0"],
            "frado": rf["status"], "frado_zmax": rf.get("z_max_R0", 0.0), "frado_vinf": rf.get("v_inf_kms", 0.0),
            "ol25": ro["status"], "ol25_zmax": ro.get("z_max_R0", 0.0), "ol25_vinf": ro.get("v_inf_kms", 0.0),
            "ol25_irrev": ri["status"], "ol25_irrev_zmax": ri.get("z_max_R0", 0.0), "ol25_irrev_vinf": ri.get("v_inf_kms", 0.0),
        })
        print(f"  G={g:.2f} (T_d0={rf['T_d0']:6.1f} K): FRADO={rf['status']:11s}(z={rf.get('z_max_R0',0):.2f},v={rf.get('v_inf_kms',0):.0f}) | "
              f"OL25={ro['status']:11s}(z={ro.get('z_max_R0',0):.2f},v={ro.get('v_inf_kms',0):.0f}) | "
              f"OL25_irr={ri['status']:11s}(z={ri.get('z_max_R0',0):.2f})")

    print("\n=== 5. gamma_uv sweep at (R=12000 r_g, Gamma=0.70, Z=1) ===")
    uv_rows = []
    for guv in [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 20.0, 30.0]:
        rf = p1.launch_cloud_trajectory(12000.0, 1e8, 0.70, Z_rel=1.0, model="frado_fixed", shield_H_over_R=0.05, gamma_uv=guv, n_Rp=48, n_phi=32)
        ro = p1.launch_cloud_trajectory(12000.0, 1e8, 0.70, Z_rel=1.0, model="owen2025", shield_H_over_R=0.05, gamma_uv=guv, n_Rp=48, n_phi=32)
        ri = p1.launch_cloud_trajectory(12000.0, 1e8, 0.70, Z_rel=1.0, model="owen2025_irrev", shield_H_over_R=0.05, gamma_uv=guv, n_Rp=48, n_phi=32)
        uv_rows.append({
            "gamma_uv": guv, "T_d0": rf["T_d0"],
            "frado": rf["status"], "frado_vinf": rf.get("v_inf_kms", 0.0),
            "ol25": ro["status"], "ol25_vinf": ro.get("v_inf_kms", 0.0), "ol25_zmax": ro.get("z_max_R0", 0.0),
            "ol25_irrev": ri["status"], "ol25_irrev_zmax": ri.get("z_max_R0", 0.0),
        })
        print(f"  guv={guv:4.1f} (T_d0={rf['T_d0']:6.1f} K): FRADO={rf['status']:11s}(v={rf.get('v_inf_kms',0):5.0f}) | "
              f"OL25={ro['status']:11s}(z={ro.get('z_max_R0',0):.2f},v={ro.get('v_inf_kms',0):5.0f}) | OL25_irr={ri['status']:11s}")

    out = {
        "div_point": {"R_rg": 12000.0, "Gamma": 0.35, "Z_rel": 3.0},
        "frado_div_point": r_fr, "tau_sub_div_point": tau_rows,
        "frado_limit_check": {"frado_zmax": r_fr.get("z_max_R0", 0.0), "frado_vinf": r_fr.get("v_inf_kms", 0.0),
                              "ol25_lim_zmax": r_lim_ol.get("z_max_R0", 0.0), "ol25_lim_vinf": r_lim_ol.get("v_inf_kms", 0.0)},
        "z0_sensitivity": z0_rows, "rho_surface_sensitivity": rho_rows,
        "scan_R12000_Z3": scan12000, "gamma_uv_R12000_Z1": uv_rows,
    }
    out_path = os.path.join(BASE_DIR, "data", "extra_part1_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
