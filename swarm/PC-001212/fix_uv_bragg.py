"""Check sub-Bragg staircase spacing dz < lam_min / (2*n_max) = 0.126 um
for the UV wavelengths of pSiO2_LL_L22 (N_lay=385, dz=0.093 um) and
pSiO2_LL_L30 (N_lay=520, dz=0.094 um), eliminating the artificial staircase
Bragg back-reflection spike at lam = 2*n*dz!
"""
import json
import math
import time
import numpy as np
from rcwa_solver import solve_rcwa
from design_and_converge import (
    n_sio2_malitson, n_porous_LL, make_smooth_prism, summarize_rows, bb_weights_log_trapz
)


def main():
    d = json.load(open("data/design_summary.json"))
    out = {}

    for key, L, N_sub, dM, Mcap in [
        ("pSiO2_LL_L22", 22.0, 385, 8, 95),
        ("pSiO2_LL_L30", 30.0, 520, 6, 108),
    ]:
        H = L * math.tan(math.radians(58.5))
        dz = H / N_sub
        sp = [dict(r) for r in d["champions"][key]["spectrum"]]
        lams = np.array([r["lam_um"] for r in sp])
        print(f"=== {key}: sub-Bragg UV check N_lay={N_sub} (dz={dz:.4f} um, 2*n*dz={2*1.21*dz:.4f} um < 0.305 um) ===", flush=True)
        # Re-evaluate all points where lam < 0.50 um (where old 2*n*dz >= 0.30 um could hit Bragg!)
        # Actually check lam < 0.45 um: L22 had lam=0.3050, 0.3544, 0.4130; L30 had 0.3050, 0.3686, 0.4591
        for i, r in enumerate(sp):
            if r["lam_um"] <= 0.47:
                lam = r["lam_um"]
                nl = r["n"]
                M = min(Mcap, int(math.ceil(L / lam)) + dM)
                lays = make_smooth_prism(nl, H, N_sub)
                t0 = time.time()
                rs = solve_rcwa(lays, lam, L, M, pol="TE")
                rp = solve_rcwa(lays, lam, L, M, pol="TM")
                old_R, old_ex = r["R"], r["eta_x"]
                r["eta_x_TE"] = rs["eta_x"]
                r["eta_x_TM"] = rp["eta_x"]
                r["eta_x"] = 0.5 * (rs["eta_x"] + rp["eta_x"])
                r["eta_z"] = 0.5 * (rs["eta_z"] + rp["eta_z"])
                r["R"] = 0.5 * (rs["R"] + rp["R"])
                r["T"] = 0.5 * (rs["T"] + rp["T"])
                r["A_max"] = max(abs(rs["A"]), abs(rp["A"]))
                r["M"] = M
                r["N_lay_used"] = N_sub
                print(f"  lam={lam:.4f} M={M:3d}: R {old_R:.4f} -> {r['R']:.4f} | eta_x {old_ex:+.5f} -> {r['eta_x']:+.5f} (TE={r['eta_x_TE']:+.5f}, TM={r['eta_x_TM']:+.5f}, A={r['A_max']:.1e}, {time.time()-t0:.1f}s)", flush=True)
        sm5800 = summarize_rows(sp, lams, 5800.0)
        sm5778 = summarize_rows(sp, lams, 5778.0)
        sm5770 = summarize_rows(sp, lams, 5770.2)
        out[key] = {
            "N_lay_uv": N_sub, "dz_uv_um": dz,
            "summary_5800K": sm5800, "summary_5778K": sm5778, "summary_5770K": sm5770,
            "spectrum": sp,
        }
        old_s = d["champions"][key]["summary_5800K"]
        print(f"  TOTAL {key}: |eta_x| {old_s['abs_eta_x']:.5f} ({old_s['Theta_deg']:.3f} deg) -> {sm5800['abs_eta_x']:.5f} ({sm5800['Theta_deg']:.3f} deg) | R_avg {old_s['R_avg']:.4f} -> {sm5800['R_avg']:.4f}", flush=True)

    json.dump(out, open("data/uv_subbragg_fix.json", "w"), indent=2)
    print("Saved data/uv_subbragg_fix.json", flush=True)


if __name__ == "__main__":
    main()
