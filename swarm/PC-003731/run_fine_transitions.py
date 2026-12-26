"""Fine-grid (dn=0.001) 6-geometry ETF scan around the crust-core transition
for the 4 pasta-forming low-L functionals (RATP, BSk26, SLy4, BSk24) plus
exact 2D-hex (tube) / 3D-BCC (bubble) Floquet-Bloch on winning inverted points,
AND diagnostic/fix verification of the SLy4 square-lattice n=0.070 npc spike.
"""

import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces, beta_eq_uniform
from etf_pasta import optimize_etf_geom
from bloch_proton import pasta2d_bloch_spectrum, pasta3d_bcc_bloch_spectrum

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def main():
    t0 = time.time()
    forces = get_forces()
    specs = {
        "RATP":  [0.083, 0.084, 0.085, 0.086, 0.087],
        "BSk26": [0.082, 0.083, 0.084, 0.085, 0.086, 0.087],
        "SLy4":  [0.077, 0.078, 0.079, 0.080, 0.081, 0.082],
        "BSk24": [0.078, 0.079, 0.080, 0.081, 0.082, 0.083],
    }
    out = {"fine_scans": {}, "winning_inverted_bloch": [], "inverted_conv": [], "sq_npc_diag": []}

    for name, nlist in specs.items():
        f = forces[name]
        print(f"\n=== Fine 6-geom scan: {name} ===")
        prev = {g: None for g in ("sphere", "rod", "slab", "tube", "bubble")}
        rows = []
        for nb in nlist:
            eu = float(beta_eq_uniform(f, nb)["e"])
            geoms = {}
            best_g, best_e, best_d = "uniform", float(eu), None
            for g in ("rod", "slab", "tube", "bubble"):
                d = optimize_etf_geom(f, g, nb, init_params=prev[g], n_pts=60, final_n_pts=140,
                                      kind="cosws", include_so=True)
                if d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.02:
                    prev[g] = d["params"]
                geoms[g] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}
                if d.get("converged") and d.get("is_inhom") and d["e"] < best_e:
                    best_g, best_e, best_d = g, float(d["e"]), d
            rec = {"n_bar": nb, "e_uniform": float(eu), "winner": best_g, "e_winner": best_e,
                   "de_u_keV": float((best_e - eu) * 1e3), "geoms": geoms}
            rows.append(rec)
            s_parts = []
            for g in ("rod", "slab", "tube", "bubble"):
                dg = geoms[g]
                if dg.get("converged") and dg.get("is_inhom"):
                    s_parts.append(f"{g[0]}:{(dg['e']-eu)*1e3:+.2f}")
            print(f"  n={nb:.3f} win={best_g:7s} de_u={(best_e-eu)*1e3:+6.2f}keV | " + " ".join(s_parts))
            if best_g in ("tube", "bubble") and best_d is not None:
                if best_g == "tube":
                    sb = pasta2d_bloch_spectrum(f, best_d, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                    print(f"     -> 2D-hex tube: mup-Uc={sb['mu_p_minus_Usaddle']:+.3f} npc={sb['np_dil_tot']:.5f}(ab={sb['np_dil_above']:.5f},tl={sb['np_dil_tail']:.5f}) bw={sb['top_occ_bw']:.3f}")
                else:
                    sb = pasta3d_bcc_bloch_spectrum(f, best_d, G_cut=1.45, N_grid=20, N_k=3)
                    print(f"     -> 3D-BCC bubble: mup-Uc={sb['mu_p_minus_Usaddle']:+.3f} npc={sb['np_dil_tot']:.5f}(ab={sb['np_dil_above']:.5f},tl={sb['np_dil_tail']:.5f}) bw={sb['top_occ_bw']:.3f}")
                out["winning_inverted_bloch"].append(sb)
                # Convergence check on BSk24 n=0.080 tube and BSk24 n=0.082 bubble
                if name == "BSk24" and best_g == "tube" and abs(nb - 0.080) < 1e-4:
                    for Gc, Ng, Nk, Nkz in [(1.9, 40, 6, 14), (2.2, 44, 6, 16), (2.6, 48, 8, 18)]:
                        scv = pasta2d_bloch_spectrum(f, best_d, lattice="hex", G_cut=Gc, N_grid=Ng, N_k=Nk, N_kz=Nkz)
                        out["inverted_conv"].append(dict(kind="tube_2d", n_bar=nb, G_cut=Gc, N_grid=Ng, N_k=Nk, N_kz=Nkz,
                                                         mup_Uc=scv["mu_p_minus_Usaddle"], np_cav=scv["np_dil_tot"],
                                                         ab=scv["np_dil_above"], bw=scv["top_occ_bw"]))
                if name == "BSk24" and best_g == "bubble" and abs(nb - 0.082) < 1e-4:
                    for Gc, Ng, Nk in [(1.3, 18, 3), (1.45, 20, 3), (1.65, 22, 3), (1.45, 20, 4)]:
                        scv = pasta3d_bcc_bloch_spectrum(f, best_d, G_cut=Gc, N_grid=Ng, N_k=Nk)
                        out["inverted_conv"].append(dict(kind="bubble_3d", n_bar=nb, G_cut=Gc, N_grid=Ng, N_k=Nk, nG=scv["nG"],
                                                         mup_Uc=scv["mu_p_minus_Usaddle"], np_cav=scv["np_dil_tot"],
                                                         ab=scv["np_dil_above"], bw=scv["top_occ_bw"]))
        out["fine_scans"][name] = rows

    # Also test SLy4 n=0.070 sq lattice npc with diagnostic
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    from etf_pasta import eval_etf_cell
    r70 = min(s1["etf_scans"]["SLy4"], key=lambda x: abs(x["n_bar"] - 0.070))
    det70 = eval_etf_cell(forces["SLy4"], "rod", 0.070, r70["geoms"]["rod"]["params"], n_pts=140, kind="cosws", return_details=True)
    for Nk, Nkz in [(6, 16), (8, 20), (10, 24)]:
        sq = pasta2d_bloch_spectrum(forces["SLy4"], det70, lattice="sq", G_cut=2.2, N_grid=44, N_k=Nk, N_kz=Nkz)
        out["sq_npc_diag"].append(dict(N_k=Nk, N_kz=Nkz, mup_Us=sq["mu_p_minus_Usaddle"], npd=sq["np_dil_tot"],
                                       ab=sq["np_dil_above"], npc=sq["npc_perp_over_np"], bw=sq["top_occ_bw"]))
        print(f"  SLy4 sq n=0.070 Nk={Nk} Nkz={Nkz}: mup-Us={sq['mu_p_minus_Usaddle']:+.4f} npc={sq['npc_perp_over_np']:+.5f}")

    out_path = os.path.join(DATA_DIR, "fine_transitions.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=1)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
