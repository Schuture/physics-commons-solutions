"""Supplement to Stage 1: properly optimize the inverted pasta phases —
tube ('bucatini') and bubble ('Swiss cheese') — using the guaranteed-positive
cavity-minimum parameterization n_cav_q in (0, n_bar_q) near the crust-core
transition for all 7 Skyrme functionals, AND run exact 2D hexagonal (tube) /
3D BCC (bubble) Floquet-Bloch proton spectra for every surviving inverted phase!
"""

import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces
from etf_pasta import optimize_etf_geom, eval_etf_cell
from bloch_proton import pasta2d_bloch_spectrum, sphere_ws_radial_bands, pasta3d_bcc_bloch_spectrum

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def main():
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    forces = get_forces()
    run_names = ["RATP", "BSk26", "SkMs", "SLy4", "BSk24", "NRAPR", "SV-sym34"]

    out = {"inverted_etf": {}, "tube_2d_bloch": [], "bubble_ws_and_bcc": []}

    for name in run_names:
        f = forces[name]
        rows = s1["etf_scans"][name]
        inhom = [r for r in rows if r["winner"] != "uniform"]
        if not inhom:
            continue
        n_cc = inhom[-1]["n_bar"]
        cands = [r for r in rows if n_cc - 0.010 <= r["n_bar"] <= n_cc + 0.004]
        res_list = []
        print(f"\n--- Inverted phases: {name} (n_cc_prev={n_cc:.3f}) ---")
        prev = {"tube": None, "bubble": None}
        for r in cands:
            nb = r["n_bar"]
            eu = r["uniform"]["e"]
            ew = r["e_winner"]
            w_prev = r["winner"]
            rec = {"n_bar": nb, "winner_prev": w_prev, "e_winner_prev": ew, "e_uniform": eu, "geoms": {}}
            for g in ("tube", "bubble"):
                d = optimize_etf_geom(f, g, nb, init_params=prev[g], n_pts=60, final_n_pts=140,
                                      kind="cosws", include_so=True)
                if d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.02:
                    prev[g] = d["params"]
                rec["geoms"][g] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}
                if d.get("converged") and d.get("is_inhom"):
                    beats = "BEATS!" if d["e"] < ew else ""
                    print(f"  n={nb:.3f} {g:6s}: de_u={(d['e']-eu)*1e3:+6.2f}keV (vs {w_prev}:{(d['e']-ew)*1e3:+6.2f}keV) "
                          f"R={d['R']:5.2f} u={d['u_fill']:.3f} np_cav={d['np_dil']:.5f} gap={d['classical_drip_gap']:+6.2f}MeV {beats}")
                    # Run Bloch if within 1.5 keV of winner or beating it!
                    if d["e"] < ew + 0.0015 and d["e"] < eu:
                        if g == "tube":
                            s2 = pasta2d_bloch_spectrum(f, d, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=14)
                            s2["beats_prev"] = bool(d["e"] < ew)
                            s2["de_vs_prev_keV"] = float((d["e"] - ew) * 1e3)
                            s2["etf_classical_gap"] = float(d["classical_drip_gap"])
                            s2["etf_np_dil"] = float(d["np_dil"])
                            out["tube_2d_bloch"].append(s2)
                            print(f"     -> 2D-hex tube Bloch: mup-Ucav={s2['mu_p_minus_Usaddle']:+.3f} np_cav={s2['np_dil_tot']:.5f}(ab={s2['np_dil_above']:.5f}, tl={s2['np_dil_tail']:.5f}) Zab={s2['Z_above_frac']:.4f} bw={s2['top_occ_bw']:.3f}")
                        else:
                            sws = sphere_ws_radial_bands(d, l_max=10, N_r=160)
                            s3 = pasta3d_bcc_bloch_spectrum(f, d, G_cut=1.45, N_grid=20, N_k=3)
                            s3["beats_prev"] = bool(d["e"] < ew)
                            s3["de_vs_prev_keV"] = float((d["e"] - ew) * 1e3)
                            s3["etf_classical_gap"] = float(d["classical_drip_gap"])
                            s3["ws_mup_Ud_N"] = sws["neumann"]["mu_p_minus_Udil"]
                            s3["ws_mup_Ud_D"] = sws["dirichlet"]["mu_p_minus_Udil"]
                            s3["ws_np0_N"] = sws["neumann"]["np_0_tot"]
                            s3["ws_np0_ab_N"] = sws["neumann"]["np_0_above"]
                            out["bubble_ws_and_bcc"].append(s3)
                            print(f"     -> 3D-BCC bubble Bloch: mup-Ucav={s3['mu_p_minus_Usaddle']:+.3f} np_cav={s3['np_dil_tot']:.5f}(ab={s3['np_dil_above']:.5f}, tl={s3['np_dil_tail']:.5f}) Zab={s3['Z_above_frac']:.4f} bw={s3['top_occ_bw']:.3f}")
            res_list.append(rec)
        out["inverted_etf"][name] = res_list

    out_path = os.path.join(DATA_DIR, "inverted_phases.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=1)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
