"""Experiment 2: Dynamic frequency-dependent C3 phonon LGE (with/without Z(omega_n)),
controlled ablations (gamma_3=0, ideal LLL, no form factor, eta=0, g scaling),
n -> infinity surface-state convergence, Hartree/SWMc sensitivity, and hole-doping spot check.
Strictly 1 CPU core.
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import time
import numpy as np

from swmc_model import (
    G_PHONON_MONO,
    HBAR_VS,
    KB_MEV,
    SWMcParams,
    find_mu_for_density_fast,
    linear_layer_potentials,
)
from direct_2d_lge import hartree_qm_sc
from gap_solver import (
    extract_pair_fs_c6,
    solve_dynamic_c3_phonon_lge,
    solve_dynamic_c3_Tc,
    solve_static_c3_lge,
)


def compact_dyn(d: dict) -> dict:
    out = {
        "mode": d["mode"],
        "temp_over_O0": d["temp_over_O0"],
        "temp_k": d["temp_k"],
        "omega0_mev": d["omega0_mev"],
        "grid_kind": d["grid_kind"],
        "include_Z": d["include_Z"],
        "Z_w0_mean": d["Z_w0_mean"],
        "Z_max": d["Z_max"],
        "use_pair_breaking": d["use_pair_breaking"],
        "ratio_m0_over_p": d["ratio_m0_over_p"],
        "winner_m": d["winner_m"],
    }
    for m in (0, 1, -1):
        dm = d[f"m{m}"]
        out[f"m{m}"] = {
            "mu": dm["mu"],
            "alpha_c": dm["alpha_c"],
            "freq_sign_change": dm["freq_sign_change"],
            "min_gap_freq_ratio": dm["min_gap_freq_ratio"],
            "dominant_L": dm["dominant_L"],
            "winding": dm["winding"],
            "n_nodes": dm["n_nodes"],
            "min_over_max_amp": dm["min_over_max_amp"],
            "weights": {str(k): v for k, v in dm["weights"].items()},
        }
    return out


def select_key_points(rows_h: list[dict]) -> list[tuple[str, int, float, float]]:
    """Select key (label, n, D_ext, ne_1e12) points from Exp 1 Hartree map."""
    available = [r for r in rows_h if r.get("status") == "ok" and not r.get("semimetal", False)]
    ok = [r for r in available if r["h_conv"] and r["h_err"] < 2e-6]
    selected = []
    seen = set()

    def add(label, r):
        key = (r["n"], round(r["D_ext"], 3), round(r["ne_1e12"], 3))
        if key not in seen:
            seen.add(key)
            selected.append((label, r["n"], r["D_ext"], r["ne_1e12"]))

    # At each n maximize the 50 mK static eigenvalue over all channels and points.
    # A large value here does not guarantee a dynamic transition.
    for n in (4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 20):
        sub = [r for r in ok if r["n"] == n]
        if sub:
            static_max = max(sub, key=lambda r: max(r["pb_50mK"]["m0"], r["pb_50mK"]["m1"], r["pb_50mK"]["m-1"]))
            add(f"static_max_n{n}", static_max)

    m0_wins = [r for r in ok if r["n"] > 6 and r["pb_50mK"]["winner_m"] == 0]
    m0_wins.sort(key=lambda r: -r["pb_50mK"]["m0"])
    for i, r in enumerate(m0_wins[:5]):
        add(f"top_m0win_{i}", r)

    # Also add single-contour m=0 winners and n=20 negative-bk2 diagnostic point
    m0_single = [r for r in m0_wins if r["topo"] == "single"]
    if m0_single:
        add("best_m0_single", m0_single[0])
    # This failed Hartree case is a separate diagnostic, outside both selected samples.
    neg_bk2 = [r for r in available if r["n"] == 20 and r["bk2_dos"] < 0]
    if neg_bk2:
        neg_bk2.sort(key=lambda r: -r["pb_50mK"]["ratio"])
        add("diag_n20_negbk2", neg_bk2[0])
    # Also check the largest bare eigenvalue among m=0 winners (eta=0).
    bm0 = [r for r in ok if r["n"] > 6 and r["bare"]["winner_m"] == 0]
    bm0.sort(key=lambda r: -r["bare"]["m0"])
    if bm0:
        add("top_bare_m0", bm0[0])

    return selected


def main():
    t0 = time.time()
    rows_h = json.load(open("exp1_hartree_map.json"))
    pts = select_key_points(rows_h)
    print(f"=== Exp 2a: Dynamic C3 phonon LGE (g0 & g0/n, with & without Z) on {len(pts)} key points ===")

    dyn_results = []
    for label, n, d, ne in pts:
        tp = time.time()
        h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
        if pfs["N_k"] == 0:
            continue
        # Fixed-temperature comparison at 5e-3 Omega_0, hybrid 12+32 or 12+20.
        # Use n_wedge=16 on large multi-loop contours.
        if pfs["M_sec"] > 48:
            pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=16, k_max=0.72, nk_cart=161, tau=-1)
        n_om = 44 if pfs["M_sec"] <= 36 else 32
        r_noZ = solve_dynamic_c3_phonon_lge(
            pfs, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=6.0,
            mode="bloch", use_pair_breaking=True, include_Z=False, n_omega_max=n_om, use_freq_compression=True
        )
        r_Z = solve_dynamic_c3_phonon_lge(
            pfs, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=6.0,
            mode="bloch", use_pair_breaking=True, include_Z=True, n_omega_max=n_om, use_freq_compression=True
        )
        r_nopb = solve_dynamic_c3_phonon_lge(
            pfs, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=6.0,
            mode="bloch", use_pair_breaking=False, include_Z=True, n_omega_max=n_om, use_freq_compression=True
        )
        # Optional temperature searches. None = skipped. A returned 0 means
        # subcritical at the lower endpoint, 0.25 means the upper bound was reached.
        tc_noZ = tc_Z = tc_gn_noZ = None
        if max(r_noZ["m0"]["mu"], r_noZ["m1"]["mu"], r_noZ["m-1"]["mu"]) >= 0.4:
            tc_noZ = solve_dynamic_c3_Tc(
                pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", use_pair_breaking=True,
                include_Z=False, n_omega_max=min(n_om, 40), T_lo_over_O0=5e-4, T_hi_over_O0=0.25
            )
        if max(r_Z["m0"]["mu"], r_Z["m1"]["mu"], r_Z["m-1"]["mu"]) >= 0.5:
            tc_Z = solve_dynamic_c3_Tc(
                pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", use_pair_breaking=True,
                include_Z=True, n_omega_max=min(n_om, 40), T_lo_over_O0=5e-4, T_hi_over_O0=0.25
            )
        if max(r_noZ["m0"]["mu"], r_noZ["m1"]["mu"], r_noZ["m-1"]["mu"]) / n >= 0.4:
            tc_gn_noZ = solve_dynamic_c3_Tc(
                pfs, g_ev_nm2=G_PHONON_MONO / n, mode="bloch", use_pair_breaking=True,
                include_Z=False, n_omega_max=min(n_om, 40), T_lo_over_O0=5e-4, T_hi_over_O0=0.25
            )

        rec = {
            "label": label, "n": n, "D_ext": d, "ne_1e12": ne,
            "vz_eff_mev": h["vz_eff_mev"], "u_outer_mev": h["u_outer_mev"],
            "topo": pfs["topo"], "M_sec": pfs["M_sec"],
            "bk2_mean": pfs["bk2_mean"], "bk2_dos": pfs["bk2_dos"],
            "tr_g_ratio_dos": pfs["tr_g_ratio_dos"],
            "eta_rms_mev": pfs["eta_rms_mev"], "w_top_dos": pfs["w_top_dos"],
            "dos_pair": pfs["dos_pair"], "migdal_vF_over_vs": pfs["migdal_vF_over_vs"],
            "dyn_noZ": compact_dyn(r_noZ),
            "dyn_Z": compact_dyn(r_Z),
            "dyn_Z_nopb": compact_dyn(r_nopb),
            "tc_g0_noZ": {k: v for k, v in tc_noZ.items() if k != "at_T_lo"} if tc_noZ else None,
            "tc_g0_Z": {k: v for k, v in tc_Z.items() if k != "at_T_lo"} if tc_Z else None,
            "tc_gn_noZ": {k: v for k, v in tc_gn_noZ.items() if k != "at_T_lo"} if tc_gn_noZ else None,
        }
        dyn_results.append(rec)
        print(f"  {label:16s} n={n:2d} D={d:.1f} ne={ne:.1f} bk2={pfs['bk2_dos']:5.2f} ({time.time()-tp:4.1f}s) | "
              f"noZ: win=m{r_noZ['winner_m']} r={r_noZ['ratio_m0_over_p']:.3f} mu=({r_noZ['m0']['mu']:.2f},{r_noZ['m1']['mu']:.2f},{r_noZ['m-1']['mu']:.2f}) | "
              f"Z({r_Z['Z_w0_mean']:.2f}): win=m{r_Z['winner_m']} r={r_Z['ratio_m0_over_p']:.3f} "
              f"mu=({r_Z['m0']['mu']:.2f},{r_Z['m1']['mu']:.2f},{r_Z['m-1']['mu']:.2f}) "
              f"domL0={r_Z['m0']['dominant_L']} domL1={r_Z['m1']['dominant_L']}")

    with open("exp2_dynamic_results.json", "w") as f:
        json.dump(dyn_results, f, indent=2)

    print("\n=== Exp 2b: Controlled Ablation Study (causal role of Berry curvature vs trigonal warping vs quantum metric) ===")
    ablation_pts = [
        (4, 0.8, 0.52),
        (6, 0.8, 0.80),
        (8, 1.2, 0.50),
        (9, 1.2, 0.70),
        (11, 0.8, 1.30),
        (12, 0.8, 1.70),
    ]
    ablation_out = []
    for n, d, ne in ablation_pts:
        h = hartree_qm_sc(n, ne, d, eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
        pfs_full = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
        # No trigonal warping (gamma_3 = 0) with SAME layer potential u_layers and SAME density n_e
        p_no_tw = SWMcParams(gamma3=0.0)
        mi_notw = find_mu_for_density_fast(n, h["u"], ne, tau=-1, nk=161, params=p_no_tw)
        pfs_notw = extract_pair_fs_c6(n, h["u"], mi_notw["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1, params=p_no_tw)

        row = {"n": n, "D_ext": d, "ne": ne, "vz_eff_mev": h["vz_eff_mev"],
               "bk2_full": pfs_full["bk2_dos"], "tr_g_ratio_full": pfs_full["tr_g_ratio_dos"],
               "eta_rms_full": pfs_full["eta_rms_mev"],
               "bk2_notw": pfs_notw["bk2_dos"], "tr_g_ratio_notw": pfs_notw["tr_g_ratio_dos"]}

        variants = [
            ("full_bloch_pb", pfs_full, "bloch", True),
            ("full_bloch_nopb", pfs_full, "bloch", False),
            ("full_lll_nopb", pfs_full, "ideal_lll", False),
            ("full_noFF_nopb", pfs_full, "no_form_factor", False),
            ("notw_bloch", pfs_notw, "bloch", False),
            ("notw_lll", pfs_notw, "ideal_lll", False),
        ]
        for vname, pfs_v, mode_v, pb_v in variants:
            if pfs_v["N_k"] == 0:
                continue
            pv = pfs_v
            if pv["M_sec"] > 48:
                pv = extract_pair_fs_c6(n, h["u"], h["mu"] if "full" in vname else mi_notw["mu"],
                                        n_wedge=16, k_max=0.72, nk_cart=161, tau=-1,
                                        params=SWMcParams() if "full" in vname else p_no_tw)
            st = solve_static_c3_lge(pv, g_ev_nm2=G_PHONON_MONO, mode=mode_v, temp_k=0.05, use_pair_breaking=pb_v)
            dyn = solve_dynamic_c3_phonon_lge(
                pv, g_ev_nm2=G_PHONON_MONO, temp_over_O0=5e-3, cutoff_ratio=6.0,
                mode=mode_v, use_pair_breaking=pb_v, include_Z=False, n_omega_max=36, use_freq_compression=True
            )
            row[vname] = {
                "st_m0": st["m0"]["lambda"], "st_m1": st["m1"]["lambda"], "st_m-1": st["m-1"]["lambda"],
                "st_win": st["winner_m"],
                "st_ratio": st["ratio_m0_over_p"] if np.isfinite(st["ratio_m0_over_p"]) else None,
                "dyn_m0": dyn["m0"]["mu"], "dyn_m1": dyn["m1"]["mu"], "dyn_m-1": dyn["m-1"]["mu"],
                "dyn_win": dyn["winner_m"], "dyn_ratio": dyn["ratio_m0_over_p"],
                "dyn_m0_domL": dyn["m0"]["dominant_L"], "dyn_m1_domL": dyn["m1"]["dominant_L"],
                "dyn_m-1_domL": dyn["m-1"]["dominant_L"],
            }
        # Coupling-strength lambda sweep on full_bloch_nopb vs notw_lll (tests sensitivity to g!)
        g_sweep = []
        for g_mult in (0.25, 0.5, 1.0, 2.0, 4.0):
            d_gs = solve_dynamic_c3_phonon_lge(
                pfs_full if pfs_full["M_sec"] <= 48 else pv,
                g_ev_nm2=G_PHONON_MONO * g_mult, temp_over_O0=2e-3, cutoff_ratio=6.0,
                mode="bloch", use_pair_breaking=True, include_Z=True, n_omega_max=36, use_freq_compression=True
            )
            g_sweep.append({"g_mult": g_mult, "win": d_gs["winner_m"], "ratio": d_gs["ratio_m0_over_p"],
                            "mu0": d_gs["m0"]["mu"], "mu1": d_gs["m1"]["mu"], "mum1": d_gs["m-1"]["mu"]})
        row["g_sweep_Z_pb"] = g_sweep
        ablation_out.append(row)
        print(f"  n={n:2d} D={d} ne={ne} bk2={row['bk2_full']:.2f}/{row['bk2_notw']:.2f} tr_g/|O|={row['tr_g_ratio_full']:.2f} | "
              f"full_dyn=m{row['full_bloch_pb']['dyn_win']}({row['full_bloch_pb']['dyn_ratio']:.2f}) "
              f"nopb=m{row['full_bloch_nopb']['dyn_win']}({row['full_bloch_nopb']['dyn_ratio']:.2f}) "
              f"LLL=m{row['full_lll_nopb']['dyn_win']}({row['full_lll_nopb']['dyn_ratio']:.2f}) "
              f"noTW=m{row['notw_bloch']['dyn_win']}({row['notw_bloch']['dyn_ratio']:.2f}) "
              f"noTW+LLL=m{row['notw_lll']['dyn_win']}({row['notw_lll']['dyn_ratio']:.2f})")

    with open("exp2_ablations.json", "w") as f:
        json.dump(ablation_out, f, indent=2, allow_nan=False)

    print("\n=== Exp 2c: exploratory surface-state sequence (n = 8, 12, 16, 20, 26) ===")
    inf_out = []
    for n in (8, 12, 16, 20, 26):
        for ne in (0.9, 1.3, 1.7, 2.1):
            h = hartree_qm_sc(n, ne, 0.8, eps_r=4.0, tau=-1, k_max=0.85, nk=35, max_iter=70, tol_ev=5e-6, val_deg=4.0)
            pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
            if pfs["N_k"] == 0:
                continue
            st_pb = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
            st_b = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", use_pair_breaking=False)
            rec = {
                "n": n, "ne": ne, "u_outer_mev": h["u_outer_mev"], "u_surf_drop_mev": h["u_drop_surface_mev"],
                "u_bulk_drop_mev": h["u_drop_bulk_mev"], "semimetal": h["semimetal"], "gap_mev": h["gap_mev"],
                "topo": pfs["topo"], "bk2_mean": pfs["bk2_mean"], "bk2_dos": pfs["bk2_dos"],
                "tr_g_ratio_dos": pfs["tr_g_ratio_dos"], "w_bot_dos": pfs["w_bot_dos"], "w_top_dos": pfs["w_top_dos"],
                "eta_rms_mev": pfs["eta_rms_mev"], "dos_pair": pfs["dos_pair"],
                "bare_m0": st_b["m0"]["lambda"], "bare_m1": st_b["m1"]["lambda"], "bare_m-1": st_b["m-1"]["lambda"],
                "bare_ratio": st_b["ratio_m0_over_p"], "bare_win": st_b["winner_m"],
                "pb_m0": st_pb["m0"]["lambda"], "pb_m1": st_pb["m1"]["lambda"], "pb_m-1": st_pb["m-1"]["lambda"],
                "pb_ratio": st_pb["ratio_m0_over_p"], "pb_win": st_pb["winner_m"],
                "pb_m0_domL": st_pb["m0"]["dominant_L"], "pb_m1_domL": st_pb["m1"]["dominant_L"],
            }
            inf_out.append(rec)
            print(f"  n={n:2d} ne={ne:.1f} semi={str(h['semimetal'])[0]} u_out={h['u_outer_mev']:5.1f}meV "
                  f"u_s/b={h['u_drop_surface_mev']:4.1f}/{h['u_drop_bulk_mev']:4.1f} "
                  f"bk2={pfs['bk2_dos']:5.2f} w_top={pfs['w_top_dos']:.2f} "
                  f"bare=m{st_b['winner_m']}({st_b['ratio_m0_over_p']:.3f}) "
                  f"pb=m{st_pb['winner_m']}({st_pb['ratio_m0_over_p']:.3f}, m0={st_pb['m0']['lambda']:.2f}, m1={st_pb['m1']['lambda']:.2f})")

    with open("exp2_inf_limit.json", "w") as f:
        json.dump(inf_out, f, indent=2)

    print("\n=== Exp 2d: SWMc parameter & Hartree dielectric sensitivity + hole-doping spot check ===")
    sens_out = []
    # Check at n=8, D=0.8, ne=1.5 and n=10, D=0.8, ne=1.7
    for n, d, ne in [(8, 0.8, 1.5), (10, 0.8, 1.7)]:
        for tag, eps_r, vdeg, p in [
            ("base_eps4_v4", 4.0, 4.0, SWMcParams()),
            ("eps5_v4", 5.0, 4.0, SWMcParams()),
            ("eps6_v4", 6.0, 4.0, SWMcParams()),
            ("eps5_v1", 5.0, 1.0, SWMcParams()),
            ("g3_085", 4.0, 4.0, SWMcParams(gamma3=-0.29 * 0.85)),
            ("g3_115", 4.0, 4.0, SWMcParams(gamma3=-0.29 * 1.15)),
            ("g2_0", 4.0, 4.0, SWMcParams(gamma2=0.0)),
            ("g4_085", 4.0, 4.0, SWMcParams(gamma4=-0.141 * 0.85)),
            ("g4_115", 4.0, 4.0, SWMcParams(gamma4=-0.141 * 1.15)),
            ("delta_0", 4.0, 4.0, SWMcParams(delta=0.0)),
        ]:
            h = hartree_qm_sc(n, ne, d, eps_r=eps_r, tau=-1, params=p, k_max=0.88, nk=45, val_deg=vdeg, tol_ev=2e-6)
            pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1, params=p)
            if pfs["N_k"] == 0:
                continue
            st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
            rec = {"n": n, "ne": ne, "tag": tag, "vz_eff": h["vz_eff_mev"], "bk2_dos": pfs["bk2_dos"],
                   "m0": st["m0"]["lambda"], "m1": st["m1"]["lambda"], "m-1": st["m-1"]["lambda"],
                   "ratio": st["ratio_m0_over_p"], "win": st["winner_m"]}
            sens_out.append(rec)
            print(f"  [sens] n={n} {tag:14s}: vz={h['vz_eff_mev']:4.1f} bk2={pfs['bk2_dos']:5.2f} "
                  f"m0={st['m0']['lambda']:.3f} m1={st['m1']['lambda']:.3f} m-1={st['m-1']['lambda']:.3f} ratio={st['ratio_m0_over_p']:.3f} win=m{st['winner_m']}")

    # Hole-doping spot check: n = 7, 8, 10, band_idx = n - 1, ne_hole in [0.6, 1.0, 1.4, 1.8]
    hole_out = []
    for n in (7, 8, 10):
        u = linear_layer_potentials(n, 0.025)
        for nh in (0.6, 1.0, 1.4, 1.8):
            # Hole density means filling bottom n-1 bands + partial band (n-1)
            ks = np.linspace(-0.72, 0.72, 141); dk = ks[1] - ks[0]
            KX, KY = np.meshgrid(ks, ks, indexing="ij"); mk = (KX*KX+KY*KY) <= 0.72**2
            from swmc_model import build_hamiltonian_batch
            ev = np.sort(np.linalg.eigvalsh(build_hamiltonian_batch(n, KX[mk], KY[mk], u, tau=-1))[:, n - 1])[::-1]
            idx_h = max(1, min(int(round(nh * 0.01 / (dk*dk/(4*np.pi**2)))), len(ev) - 2))
            mu_h = float(0.5 * (ev[idx_h - 1] + ev[idx_h]))
            pfs_h = extract_pair_fs_c6(n, u, mu_h, n_wedge=24, k_max=0.72, nk_cart=161, tau=-1, band_idx=n - 1)
            if pfs_h["N_k"] == 0:
                continue
            st_h = solve_static_c3_lge(pfs_h, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
            rec = {"n": n, "nh_1e12": nh, "topo": pfs_h["topo"], "bk2_dos": pfs_h["bk2_dos"],
                   "m0": st_h["m0"]["lambda"], "m1": st_h["m1"]["lambda"], "m-1": st_h["m-1"]["lambda"],
                   "ratio": st_h["ratio_m0_over_p"], "win": st_h["winner_m"]}
            hole_out.append(rec)
            print(f"  [hole] n={n} nh={nh:.1f} topo={pfs_h['topo']:10s} bk2={pfs_h['bk2_dos']:+5.2f} "
                  f"m0={st_h['m0']['lambda']:.3f} m1={st_h['m1']['lambda']:.3f} m-1={st_h['m-1']['lambda']:.3f} win=m{st_h['winner_m']}")

    with open("exp2_sensitivity_and_holes.json", "w") as f:
        json.dump({"sensitivity": sens_out, "holes": hole_out}, f, indent=2)
    print(f"\nExp 2 done in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
