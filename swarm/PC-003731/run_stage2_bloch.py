"""Stage 2 driver: Microscopic quantum Floquet-Bloch proton spectrum across ALL
competing geometries near the crust-core transition for all 7 Skyrme functionals.

  2A. Full SELF-CONSISTENT Skyrme HF + Floquet-Bloch for slab (lasagna):
      - No density ansatz! Exact coupled quantum n_n(z), n_p(z), variable B_q(z),
        exact block-diagonal spin-orbit W_q(z), exact FFT Poisson Coulomb, exact
        beta equilibrium, optimized period a = 2R.
      - Direct comparison: full SC HF+Bloch vs non-SC Bloch on ETF potential.
      - Spin-orbit toggle (ON vs OFF) and BCS pairing sensitivity (Delta_p = 0, 0.5, 1.0, 1.5 MeV).
  2B. Exact 2D periodic hexagonal-lattice Floquet-Bloch for rod ('spaghetti') and
      tube ('bucatini') ETF geometries (plus square-lattice check for BSk24 & SLy4).
  2C. Exact spherical WS radial Neumann/Dirichlet band-edge bracket AND exact
      3D periodic BCC Floquet-Bloch for sphere and bubble ('Swiss cheese') geometries.
"""

import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces
from etf_pasta import eval_etf_cell, _gl_grid
from bloch_proton import (
    _periodic_1d_interp, slab_bloch_spectrum, self_consistent_slab_hf,
    pasta2d_bloch_spectrum, sphere_ws_radial_bands, pasta3d_bcc_bloch_spectrum
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def rebuild_etf_detail(f, geom, row):
    """Reconstruct full array-populated ETF dict from saved optimal params."""
    gd = row["geoms"][geom]
    if not gd.get("converged") or not gd.get("is_inhom"):
        return None
    det = eval_etf_cell(f, geom, row["n_bar"], gd["params"], n_pts=140,
                        kind="cosws", include_so=True, return_details=True)
    if det is None:
        return None
    det["e_uniform"] = gd["e_uniform"]
    det["de_from_uniform"] = gd["de_from_uniform"]
    det["is_inhom"] = gd["is_inhom"]
    return det


def compact_sc_slab(sc):
    keep = {k: v for k, v in sc.items() if not isinstance(v, np.ndarray)}
    # Store min/max proton densities & profile sample (compact)
    keep["np_min"] = float(np.min(sc["np_"]))
    keep["np_max"] = float(np.max(sc["np_"]))
    keep["nn_min"] = float(np.min(sc["nn"]))
    keep["nn_max"] = float(np.max(sc["nn"]))
    return keep


def main():
    t0 = time.time()
    s1_path = os.path.join(DATA_DIR, "stage1_etf.json")
    with open(s1_path) as fp:
        s1 = json.load(fp)
    forces = get_forces()
    run_names = ["RATP", "BSk26", "SkMs", "SLy4", "BSk24", "NRAPR", "SV-sym34"]

    out_path = os.path.join(DATA_DIR, "stage2_bloch.json")
    if os.path.exists(out_path):
        with open(out_path) as fp:
            out = json.load(fp)
    else:
        out = {
            "slab_sc_hf": {},
            "slab_nonsc_vs_sc": [],
            "slab_so_and_pairing": [],
            "pasta2d_hex": {},
            "pasta2d_sq_check": [],
            "sphere_ws_radial": {},
            "pasta3d_bcc": [],
        }

    def save_ckpt():
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)

    # --- 2A. Full self-consistent Skyrme HF + Floquet-Bloch in slab geometry ---
    print("=== 2A. Full Self-Consistent Skyrme HF + Floquet-Bloch (Slab) ===")
    for name in run_names:
        if name in out["slab_sc_hf"]:
            print(f"  [cached SC slab {name}]")
            continue
        f = forces[name]
        rows = s1["etf_scans"][name]
        # Pick 5-6 densities near the pasta/slab/CC region (from winner=='rod'/'slab'/'tube'/'bubble' up to uniform)
        inhom_rows = [r for r in rows if r["winner"] != "uniform"]
        if len(inhom_rows) == 0:
            continue
        n_cc_est = inhom_rows[-1]["n_bar"]
        # Pick 4 key densities spanning [n_cc - 0.012, n_cc] (plus 1 point right above n_cc)
        cand = [r for r in rows if n_cc_est - 0.012 <= r["n_bar"] <= n_cc_est + 0.002]
        if len(cand) > 5:
            idx = np.linspace(0, len(cand) - 1, 5).round().astype(int)
            cand = [cand[i] for i in idx]
        sc_list = []
        print(f"\n--- SC Slab HF: {name} (n_cc_etf ~ {n_cc_est:.3f}) ---")
        for r in cand:
            nb = r["n_bar"]
            det_s = rebuild_etf_detail(f, "slab", r)
            # Determine candidate period a from ETF slab if available, else typical 16-22 fm
            a_etf = 2.0 * det_s["R"] if det_s is not None else 20.0
            a_etf = float(np.clip(a_etf, 14.0, 28.0))
            N_z = 96
            z_g = np.arange(N_z) * (a_etf / N_z)
            # Optimize period a at 1 representative density for BSk24 & SLy4; use a_etf elsewhere
            facs = (0.90, 1.00, 1.10) if (name in ("BSk24", "SLy4") and abs(nb - (n_cc_est - 0.004)) < 0.0015) else (1.00,)
            best_sc = None
            for fac in facs:
                a_try = a_etf * fac
                z_try = np.arange(N_z) * (a_try / N_z)
                if det_s is not None:
                    inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], z_try * (det_s["R"] / (0.5 * a_try)))
                    inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], z_try * (det_s["R"] / (0.5 * a_try)))
                    inn *= (1 - det_s["Yp"]) * nb / np.mean(inn)
                    inp *= det_s["Yp"] * nb / np.mean(inp)
                else:
                    inn, inp = None, None
                sc = self_consistent_slab_hf(
                    f, nb, a_try, init_nn=inn, init_np=inp,
                    M_pw=18, N_z=N_z, N_kz=16, N_kp=12,
                    include_so=False, max_iter=80, mix=0.42, tol=2e-6
                )
                if best_sc is None or sc["e"] < best_sc["e"]:
                    best_sc = sc
            pb = best_sc["proton_bloch"]
            u_e = r["uniform"]["e"]
            de_u = (best_sc["e"] - u_e) * 1e3
            print(f"  n={nb:.3f} win_etf={r['winner']:7s} a={best_sc['a']:5.2f} "
                  f"inhom={str(best_sc['is_inhom']):5s} conv={str(best_sc['converged']):5s} "
                  f"de_u={de_u:+6.2f}keV Yp={best_sc['Yp']:.4f} "
                  f"mup-UR={pb['mu_p_minus_UR']:+6.3f} "
                  f"npR={pb['np_R_tot']:.5f} (ab={pb['np_R_above']:.5f}, tl={pb['np_R_tail']:.5f}) "
                  f"npc/np={pb['npc_z_over_np']:.4f} bw={pb['top_occ_bw']:.3f}")
            rec = compact_sc_slab(best_sc)
            rec["e_uniform"] = u_e
            rec["de_u_keV"] = float(de_u)
            rec["winner_etf"] = r["winner"]
            sc_list.append(rec)

            # Non-SC vs SC comparison for BSk24 and SLy4
            if name in ("BSk24", "SLy4") and det_s is not None and best_sc["is_inhom"]:
                z_c = np.arange(N_z) * (2.0 * det_s["R"] / N_z)
                Bz_e = _periodic_1d_interp(det_s["xi"], det_s["Bp"], det_s["R"], z_c)
                Uz_e = _periodic_1d_interp(det_s["xi"], det_s["Up"], det_s["R"], z_c)
                Wz_e = _periodic_1d_interp(det_s["xi"], det_s["Wp"], det_s["R"], z_c)
                ns = slab_bloch_spectrum(2.0 * det_s["R"], Bz_e, Uz_e, det_s["Yp"] * nb,
                                         W_z=Wz_e, include_so=False, M_pw=18, N_kz=16, N_kp=14)
                out["slab_nonsc_vs_sc"].append(dict(
                    force=name, n_bar=nb, a_etf=2.0 * det_s["R"], a_sc=best_sc["a"],
                    nonsc_mup_minus_UR=ns["mu_p_minus_UR"], sc_mup_minus_UR=pb["mu_p_minus_UR"],
                    nonsc_npR_tot=ns["np_R_tot"], sc_npR_tot=pb["np_R_tot"],
                    nonsc_npR_above=ns["np_R_above"], sc_npR_above=pb["np_R_above"],
                    nonsc_npR_tail=ns["np_R_tail"], sc_npR_tail=pb["np_R_tail"],
                    nonsc_Z_above=ns["Z_above_frac"], sc_Z_above=pb["Z_above_frac"],
                    nonsc_npc_over_np=ns["npc_z_over_np"], sc_npc_over_np=pb["npc_z_over_np"],
                ))
        out["slab_sc_hf"][name] = sc_list
        save_ckpt()

    # Spin-orbit toggle + BCS pairing sensitivity on BSk24 and SLy4 near drip onset
    print("\n=== 2A-bis. Spin-Orbit & BCS Pairing Sensitivity (Slab) ===")
    if not out["slab_so_and_pairing"]:
        for name in ("BSk24", "SLy4"):
            f = forces[name]
            rows = s1["etf_scans"][name]
            inhom = [r for r in rows if r["winner"] != "uniform"]
            n_cc = inhom[-1]["n_bar"]
            targets = [r for r in rows if abs(r["n_bar"] - (n_cc - 0.008)) < 0.0025 or abs(r["n_bar"] - (n_cc - 0.002)) < 0.0015]
            seen = set()
            for r in targets:
                if r["n_bar"] in seen:
                    continue
                seen.add(r["n_bar"])
                det_s = rebuild_etf_detail(f, "slab", r)
                if det_s is None:
                    continue
                a = 2.0 * det_s["R"]
                N_z = 96
                z_g = np.arange(N_z) * (a / N_z)
                inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], z_g)
                inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], z_g)
                sc_base = None
                for so in (False, True):
                    sc = self_consistent_slab_hf(
                        f, r["n_bar"], a, init_nn=inn, init_np=inp,
                        M_pw=18, N_z=N_z, N_kz=16, N_kp=12,
                        include_so=so, delta_pair_p=0.0, max_iter=70, mix=0.42, tol=3e-6
                    )
                    pb = sc["proton_bloch"]
                    out["slab_so_and_pairing"].append(dict(
                        force=name, n_bar=r["n_bar"], include_so=so, delta_pair_p=0.0,
                        a=a, e=sc["e"], mup_minus_UR=pb["mu_p_minus_UR"],
                        npR_tot=pb["np_R_tot"], npR_above=pb["np_R_above"], npR_tail=pb["np_R_tail"],
                        Z_above_frac=pb["Z_above_frac"], npc_over_np=pb["npc_z_over_np"],
                    ))
                    print(f"  {name:5s} n={r['n_bar']:.3f} SO={str(so):5s} Dp=0.0: mup-UR={pb['mu_p_minus_UR']:+.3f} npR={pb['np_R_tot']:.5f} ab={pb['np_R_above']:.5f} npc/np={pb['npc_z_over_np']:.4f}")
                    if so:
                        sc_base = sc
                Wz_b = sc_base["Wp"]
                for dp in (0.5, 1.0, 1.5):
                    sp = slab_bloch_spectrum(a, sc_base["Bp"], sc_base["Up"], sc_base["Yp"] * r["n_bar"],
                                             W_z=Wz_b, include_so=True, M_pw=18, N_kz=16, N_kp=20, delta_pair=dp)
                    out["slab_so_and_pairing"].append(dict(
                        force=name, n_bar=r["n_bar"], include_so=True, delta_pair_p=dp,
                        a=a, e=None, mup_minus_UR=sp["mu_p_minus_UR"],
                        npR_tot=sp["np_R_tot"], npR_above=sp["np_R_above"], npR_tail=sp["np_R_tail"],
                        Z_above_frac=sp["Z_above_frac"], npc_over_np=sp["npc_z_over_np"],
                    ))
                    print(f"  {name:5s} n={r['n_bar']:.3f} SO=True  Dp={dp:.1f}: mup-UR={sp['mu_p_minus_UR']:+.3f} npR={sp['np_R_tot']:.5f} ab={sp['np_R_above']:.5f} npc/np={sp['npc_z_over_np']:.4f}")

    # --- 2B. Exact 2D periodic hexagonal-lattice Floquet-Bloch (rod & tube) ---
    save_ckpt()
    print("\n=== 2B. 2D Periodic Hexagonal-Lattice Floquet-Bloch (Rod & Tube) ===")
    for name in run_names:
        if name in out["pasta2d_hex"]:
            print(f"  [cached 2D hex {name}]")
            continue
        f = forces[name]
        rows = s1["etf_scans"][name]
        inhom = [r for r in rows if r["winner"] != "uniform"]
        if not inhom:
            continue
        n_cc = inhom[-1]["n_bar"]
        p2d_list = []
        # Select densities spanning rod -> slab -> tube -> CC (up to 6 densities per geom if available)
        for geom in ("rod", "tube"):
            cands = [r for r in rows if r["geoms"][geom].get("is_inhom") and n_cc - 0.028 <= r["n_bar"] <= n_cc + 0.001]
            # Prioritize winning densities + near-CC densities
            if len(cands) > 5:
                idx = np.linspace(0, len(cands) - 1, 5).round().astype(int)
                cands = [cands[i] for i in idx]
            for r in cands:
                det = rebuild_etf_detail(f, geom, r)
                if det is None:
                    continue
                s2 = pasta2d_bloch_spectrum(f, det, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                s2["winner_etf"] = r["winner"]
                s2["etf_classical_gap"] = float(det["classical_drip_gap"])
                s2["etf_np_dil"] = float(det["np_dil"])
                p2d_list.append(s2)
                print(f"  {name:8s} {geom:4s} n={r['n_bar']:.3f} (win={r['winner']:6s}): "
                      f"mup-Us={s2['mu_p_minus_Usaddle']:+6.3f} (cl={det['classical_drip_gap']:+6.2f}) "
                      f"npd={s2['np_dil_tot']:.5f} (ab={s2['np_dil_above']:.5f}, tl={s2['np_dil_tail']:.5f}) "
                      f"Zab={s2['Z_above_frac']:.4f} npc/np={s2['npc_perp_over_np']:.4f} bw={s2['top_occ_bw']:.3f}")
                # Square-lattice check for BSk24 and SLy4 rod near transition
                if name in ("BSk24", "SLy4") and geom == "rod" and r["n_bar"] >= n_cc - 0.012:
                    s2q = pasta2d_bloch_spectrum(f, det, lattice="sq", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                    out["pasta2d_sq_check"].append(dict(
                        force=name, n_bar=r["n_bar"],
                        hex_mup_Us=s2["mu_p_minus_Usaddle"], sq_mup_Us=s2q["mu_p_minus_Usaddle"],
                        hex_npd_ab=s2["np_dil_above"], sq_npd_ab=s2q["np_dil_above"],
                        hex_npd_tl=s2["np_dil_tail"], sq_npd_tl=s2q["np_dil_tail"],
                        hex_npc=s2["npc_perp_over_np"], sq_npc=s2q["npc_perp_over_np"],
                        hex_Zab=s2["Z_above_frac"], sq_Zab=s2q["Z_above_frac"],
                    ))
        out["pasta2d_hex"][name] = p2d_list
        save_ckpt()

    # --- 2C. Spherical WS radial bracket & 3D periodic BCC Floquet-Bloch ---
    print("\n=== 2C. Spherical WS Radial Bracket & 3D BCC Floquet-Bloch ===")
    for name in run_names:
        if name in out["sphere_ws_radial"]:
            print(f"  [cached 3D/WS {name}]")
            continue
        f = forces[name]
        rows = s1["etf_scans"][name]
        inhom = [r for r in rows if r["winner"] != "uniform"]
        if not inhom:
            continue
        n_cc = inhom[-1]["n_bar"]
        ws_list = []
        for geom in ("sphere", "bubble"):
            cands = [r for r in rows if r["geoms"][geom].get("is_inhom") and n_cc - 0.032 <= r["n_bar"] <= n_cc + 0.001]
            if len(cands) > 4:
                idx = np.linspace(0, len(cands) - 1, 4).round().astype(int)
                cands = [cands[i] for i in idx]
            for r in cands:
                det = rebuild_etf_detail(f, geom, r)
                if det is None:
                    continue
                sws = sphere_ws_radial_bands(det, l_max=10, N_r=160)
                sws["n_bar"] = r["n_bar"]
                sws["winner_etf"] = r["winner"]
                sws["etf_classical_gap"] = float(det["classical_drip_gap"])
                sws["etf_np_dil"] = float(det["np_dil"])
                ws_list.append(sws)
                neu, diri = sws["neumann"], sws["dirichlet"]
                dil_key = "np_R" if geom == "sphere" else "np_0"
                print(f"  WS {name:8s} {geom:6s} n={r['n_bar']:.3f} (win={r['winner']:6s}): "
                      f"mup-Ud=[{neu['mu_p_minus_Udil']:+.2f},{diri['mu_p_minus_Udil']:+.2f}] "
                      f"bw={neu['last_level_bw']:.3f} Zab=[{neu['Z_above_frac']:.3f},{diri['Z_above_frac']:.3f}] "
                      f"npd_N={neu[dil_key+'_tot']:.5f}(ab={neu[dil_key+'_above']:.5f})")
            # Run exact 3D periodic BCC Bloch at the highest inhomogeneous density for each geom!
            if cands:
                r3 = cands[-1]
                det3 = rebuild_etf_detail(f, geom, r3)
                if det3 is not None:
                    s3 = pasta3d_bcc_bloch_spectrum(f, det3, G_cut=1.45, N_grid=20, N_k=3)
                    s3["winner_etf"] = r3["winner"]
                    s3["etf_classical_gap"] = float(det3["classical_drip_gap"])
                    out["pasta3d_bcc"].append(s3)
                    print(f"  3D-BCC {name:8s} {geom:6s} n={r3['n_bar']:.3f}: nG={s3['nG']} "
                          f"mup-Us={s3['mu_p_minus_Usaddle']:+.3f} npd={s3['np_dil_tot']:.5f}"
                          f"(ab={s3['np_dil_above']:.5f}, tl={s3['np_dil_tail']:.5f}) "
                          f"Zab={s3['Z_above_frac']:.4f} bw={s3['top_occ_bw']:.3f}")
        out["sphere_ws_radial"][name] = ws_list
        save_ckpt()

    save_ckpt()
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
