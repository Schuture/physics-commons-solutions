"""Job 2: Full relativistic EOB dynamical-tide evolutions (Gao & Steinhoff 2026, 2611.14243)
reading converged mode spectra from work/PC-013720/results/production_modes.json.

Runs:
  1. Validation: Gao & Steinhoff (2026) 1.20+1.50 Msun DDLZ1_PT (52 -> 1336 Hz)
  2. Pereira et al. (2025) 1.4+1.4 (nq/nh=1.1,1.3,1.5,1.7,1.9), 1.8+1.4, 2.0+1.4 (1.1,1.5,1.9)
  3. Counsell et al. (2025) 500.dat hybrid binary
  4. Miao, Zhou & Li (2024) soft CSS c_s^2=1 surrogates (300,40) and (400,160)
  5. EOB tolerance & f_start convergence table.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np

from eos import MSUN_S
from eob_inspiral import EOBDynamicalTideSystem, ModeSpec, phase_shift_between, analytic_estimates, MSUN_ERG

BASE = os.path.join(os.path.dirname(__file__), "..")
MODES_PATH = os.path.join(BASE, "results", "production_modes_v2.json")
OUT_PATH = os.path.join(BASE, "results", "production_eob.json")


def final_mode_energy_erg(sys_eob: EOBDynamicalTideSystem, sol, mode_idx: int) -> float:
    """Oscillator energy E_mode = |b_+|^2 / lambda [erg] at the end of evolution (and peak)."""
    md = sys_eob.dyn_modes[mode_idx]
    eta = sys_eob.eta
    lam, w = md._lam_hat, md._w_hat
    kap = lam * w / eta
    off = 4 + 6 * mode_idx
    be = sol.y[off + 1, -1]
    ga = sol.y[off + 2, -1]
    pb = sol.y[off + 4, -1]
    pg = sol.y[off + 5, -1]
    bp = 0.5 * ((be - 1j * ga) + 1j * kap * (pb - 1j * pg))
    # Dimensionless H_mode = eta * |bp|^2 / lam -> physical erg = H_mode * eta * M_msun * MSUN_ERG
    E_dim = eta * (abs(bp)**2) / lam
    return float(E_dim * eta * sys_eob.M_msun * MSUN_ERG)


def run_imode_pair(m1, m2, f1_f, L1_f, f2_f, L2_f, f1_i, L1_i, f_start, f_end,
                   rtol=1e-9, atol=1e-11, use_fdyn=True, both_stars_i=False):
    """Run (base, base + i_mode on body 1 [or both]) and return exact GW phase shift, SPA phase, & energy."""
    f_modes = [ModeSpec(1, "f", f1_f, L1_f, use_fdyn), ModeSpec(2, "f", f2_f, L2_f, use_fdyn)]
    s_base = EOBDynamicalTideSystem(m1, m2, f_modes)
    sol_b, fg_b = s_base.evolve(f_start, f_end, rtol=rtol, atol=atol)

    i_specs = [ModeSpec(1, "i", f1_i, L1_i, True)]
    if both_stars_i:
        i_specs.append(ModeSpec(2, "i", f1_i, L1_i, True))
    s_with = EOBDynamicalTideSystem(m1, m2, f_modes + i_specs)
    sol_w, fg_w = s_with.evolve(f_start, f_end, rtol=rtol, atol=atol)

    f_hi = min(fg_b[-1], fg_w[-1]) * 0.9995
    f_al = max(fg_b[0], fg_w[0]) * 1.005
    f_085 = 0.85 * f_end
    fe_pts = np.array([min(f_085, f_hi), f_hi])
    dp_pts, dpsi_pts = phase_shift_between(sol_w, fg_w, sol_b, fg_b, f_al, fe_pts, M_s=s_base.M_s)
    # Sample a dense grid for inspecting step vs beat vs off-resonant rise and SPA phase
    fg_grid = np.linspace(f_al * 1.01, f_hi, 32)
    dp_grid, dpsi_grid = phase_shift_between(sol_w, fg_w, sol_b, fg_b, f_al, fg_grid, M_s=s_base.M_s)
    # Also compute exact (t_c, phi_c)-aligned SPA phase jump relative to pre-resonance tangent
    # For a step Delta phi_r at f_r, Delta Psi_SPA(f) ~ Delta phi_r * (1 - f/f_r) for f > f_r.
    dpsi_min, dpsi_max = float(np.min(dpsi_grid)), float(np.max(dpsi_grid))
    i_idx = len(s_with.dyn_modes) - (2 if both_stars_i else 1)
    E_end_erg = final_mode_energy_erg(s_with, sol_w, i_idx)
    return {
        "f_start": float(f_al), "f_end": float(f_hi),
        "f_085_isco": float(fe_pts[0]),
        "dphi_eob_085_isco": float(dp_pts[0]),
        "dphi_eob_end": float(dp_pts[1]),
        "dpsi_spa_end_from_fal": float(dpsi_pts[1]),
        "dpsi_spa_minmax": [dpsi_min, dpsi_max],
        "f_grid": [float(x) for x in fg_grid[::4]],
        "dphi_grid": [float(x) for x in dp_grid[::4]],
        "dpsi_grid": [float(x) for x in dpsi_grid[::4]],
        "E_mode_end_erg": E_end_erg,
        "nsteps_base": len(sol_b.t), "nsteps_with": len(sol_w.t),
    }


def save(out):
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)


def main():
    t_all = time.time()
    modes_data = json.load(open(MODES_PATH))
    out = {"gs_validation": {}, "pereira_eob": [], "counsell_eob": [], "mzl_eob": [], "eob_convergence": []}

    # =========================================================================
    # 1. Gao & Steinhoff (2026) arXiv:2611.14243 Validation (1.20+1.50 Msun, 52 -> 1336 Hz)
    # =========================================================================
    print("=== 1. Gao & Steinhoff (2026) 1.20+1.50 Msun EOB Validation (52 -> 1336 Hz) ===", flush=True)
    m1, m2 = 1.20, 1.50
    f1_f, L1_f = 1552.7, 1610.0
    f2_f, L2_f = 1695.7, 405.0
    f2_i, L2_i = 804.0, 0.0957
    f_end_gs = 1336.0
    t0 = time.time()
    s_pp = EOBDynamicalTideSystem(m1, m2, [])
    sol_pp, f_pp = s_pp.evolve(52.0, f_end_gs, rtol=1e-9, atol=1e-11)
    s_ad = EOBDynamicalTideSystem(m1, m2, [ModeSpec(1, "f", f1_f, L1_f, False), ModeSpec(2, "f", f2_f, L2_f, False)])
    sol_ad, f_ad = s_ad.evolve(52.0, f_end_gs, rtol=1e-9, atol=1e-11)
    s_fd = EOBDynamicalTideSystem(m1, m2, [ModeSpec(1, "f", f1_f, L1_f, True), ModeSpec(2, "f", f2_f, L2_f, True)])
    sol_fd, f_fd = s_fd.evolve(52.0, f_end_gs, rtol=1e-9, atol=1e-11)
    s_fi = EOBDynamicalTideSystem(m1, m2, [ModeSpec(1, "f", f1_f, L1_f, True), ModeSpec(2, "f", f2_f, L2_f, True), ModeSpec(2, "i", f2_i, L2_i, True)])
    sol_fi, f_fi = s_fi.evolve(52.0, f_end_gs, rtol=1e-9, atol=1e-11)
    # Cross-check i-mode with f_adiabatic (should match f_dyn to ~1% and be 10x faster!)
    s_ai = EOBDynamicalTideSystem(m1, m2, [ModeSpec(1, "f", f1_f, L1_f, False), ModeSpec(2, "f", f2_f, L2_f, False), ModeSpec(2, "i", f2_i, L2_i, True)])
    sol_ai, f_ai = s_ai.evolve(52.0, f_end_gs, rtol=1e-9, atol=1e-11)

    fe = np.array([100.0, 400.0, 800.0, 1000.0, 1200.0, 1334.0])
    dp_ad_pp, _ = phase_shift_between(sol_ad, f_ad, sol_pp, f_pp, 52.0, fe, M_s=s_pp.M_s)
    dp_fd_ad, _ = phase_shift_between(sol_fd, f_fd, sol_ad, f_ad, 52.0, fe, M_s=s_ad.M_s)
    dp_i_fd, dpsi_i_fd = phase_shift_between(sol_fi, f_fi, sol_fd, f_fd, 52.0, fe, M_s=s_fd.M_s)
    dp_i_ad, _ = phase_shift_between(sol_ai, f_ai, sol_ad, f_ad, 52.0, fe, M_s=s_ad.M_s)
    E_i_gs = final_mode_energy_erg(s_fi, sol_fi, 2)
    out["gs_validation"] = {
        "f_eval_hz": [float(x) for x in fe],
        "dphi_ad_pp": [float(x) for x in dp_ad_pp],
        "dphi_fd_ad": [float(x) for x in dp_fd_ad],
        "dphi_i_fd": [float(x) for x in dp_i_fd],
        "dpsi_spa_i_fd": [float(x) for x in dpsi_i_fd],
        "dphi_i_fad": [float(x) for x in dp_i_ad],
        "E_i_end_erg": E_i_gs,
        "GS_targets": {"ad_pp": -11.2, "fd_ad": -4.6, "i_fd": -6.0e-3, "E_i_erg": 3.0e48},
    }
    print(f"  Done ({time.time()-t0:.1f}s):", flush=True)
    print(f"    ad-pp  = {np.round(dp_ad_pp, 3)} (GS: -11.2 rad)", flush=True)
    print(f"    fd-ad  = {np.round(dp_fd_ad, 3)} (GS: -4.6 rad)", flush=True)
    print(f"    i -fd  = {[f'{x:.3e}' for x in dp_i_fd]} (GS: -6.0e-3 rad)", flush=True)
    print(f"    i -fad = {[f'{x:.3e}' for x in dp_i_ad]} | E_i={E_i_gs:.3e} erg (GS: 3e48 erg)", flush=True)
    save(out)

    # =========================================================================
    # 2. Pereira et al. (2025) Full Relativistic EOB Evolutions
    # =========================================================================
    print("\n=== 2. Pereira et al. (2025) Full Relativistic EOB Evolutions ===", flush=True)
    targets = [
        (1.4, 1.4, [1.10, 1.30, 1.40, 1.50, 1.60, 1.70, 1.90]),
        (1.8, 1.4, [1.10, 1.50, 1.90]),
        (2.0, 1.4, [1.10, 1.50, 1.90]),
    ]
    # Pure hadronic 1.4 Msun companion f-mode (from Pereira nq/nh=1.1 f-mode ~ 1660 Hz, Lam ~ 600)
    f14_comp, L14_comp = 1663.6, 605.5
    p_map = {(round(r["M_msun"], 2), round(r["nq_over_nh"], 3)): r for r in modes_data["pereira"]}

    for m1_t, m2_t, nqs in targets:
        f_isco = 1.0 / (6.0**1.5 * np.pi * (m1_t + m2_t) * MSUN_S)
        for nq in nqs:
            key = (round(m1_t, 2), round(nq, 3))
            if key not in p_map:
                continue
            r = p_map[key]
            f_i = r["i_mode"]["f_hz"]; L_i = r["Lambda_i_use"]
            f_f = r["f_mode"]["f_hz"]; L_f = r["Lambda_f_use"]
            f_start = max(180.0, min(0.45 * f_i, 0.45 * f_isco))
            # Use full f_dyn + i_dyn on 1.4+1.4 (1.1, 1.5, 1.9) and f_ad + i_dyn on the rest for speed
            # (verified in step 1 to match to ~1% on the i-mode phase step!)
            use_fd = (m1_t == 1.4 and nq in [1.10, 1.50, 1.90])
            t0 = time.time()
            ev = run_imode_pair(
                m1_t, m2_t, f_f, L_f, f14_comp, L14_comp,
                f_i, L_i, f_start=f_start, f_end=f_isco,
                rtol=1e-9, atol=1e-11, use_fdyn=use_fd,
            )
            ae = analytic_estimates(m1_t, m2_t, f_i, L_i, r["R_km"])
            rec = {
                "m1": m1_t, "m2": m2_t, "nq_over_nh": nq,
                "f_i_hz": f_i, "Lambda_i": L_i, "Ihat_i": r["i_mode"]["Ihat"],
                "f_isco_hz": f_isco, "crossed": bool(f_i < f_isco),
                "use_fdyn": use_fd, "eob": ev,
                "dphi_newt_1star": float(ae["dphi_newt"]),
                "dphi_15pn_1star": float(ae["dphi_15pn"]),
                "E_15pn_erg": float(ae["E_15pn_erg"]),
                "dphi_P_eq1_on_QP": r["dphi_P_eq1_on_QP"],
            }
            out["pereira_eob"].append(rec)
            save(out)
            print(
                f"  {m1_t:.1f}+{m2_t:.1f} nq={nq:.2f} fd={int(use_fd)} ({time.time()-t0:.1f}s) | f_i={f_i:7.1f} (ISCO={f_isco:.0f}) "
                f"| EOB={ev['dphi_eob_end']:+.3e} (0.85:{ev['dphi_eob_085_isco']:+.3e}) | 1.5PN={ae['dphi_15pn']:+.3e} | Newt={ae['dphi_newt']:+.3e} "
                f"| SPA_end={ev['dpsi_spa_end_from_fal']:+.3e} | E_end={ev['E_mode_end_erg']:.2e} erg (1.5PN:{ae['E_15pn_erg']:.2e}) | P_eq1(QP)={r['dphi_P_eq1_on_QP']:+.3e}",
                flush=True
            )

    # Equal-mass binary additivity check (both identical 1.4 Msun hybrid stars with nq/nh=1.5)
    r15_eq = p_map[(1.4, 1.5)]
    f_isco14 = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    ev_1star = run_imode_pair(1.4, 1.4, r15_eq["f_mode"]["f_hz"], r15_eq["Lambda_f_use"], r15_eq["f_mode"]["f_hz"], r15_eq["Lambda_f_use"],
                              r15_eq["i_mode"]["f_hz"], r15_eq["Lambda_i_use"], 400.0, f_isco14, rtol=1e-9, atol=1e-11, use_fdyn=False, both_stars_i=False)
    ev_2star = run_imode_pair(1.4, 1.4, r15_eq["f_mode"]["f_hz"], r15_eq["Lambda_f_use"], r15_eq["f_mode"]["f_hz"], r15_eq["Lambda_f_use"],
                              r15_eq["i_mode"]["f_hz"], r15_eq["Lambda_i_use"], 400.0, f_isco14, rtol=1e-9, atol=1e-11, use_fdyn=False, both_stars_i=True)
    out["bns_additivity_check"] = {
        "model": "Pereira 1.4+1.4 nq/nh=1.50 (both stars identical)",
        "dphi_1star": ev_1star["dphi_eob_end"],
        "dphi_2star": ev_2star["dphi_eob_end"],
        "ratio_2_to_1": ev_2star["dphi_eob_end"] / ev_1star["dphi_eob_end"],
        "dpsi_spa_2star_end": ev_2star["dpsi_spa_end_from_fal"],
    }
    print(f"  Additivity (1.4+1.4, nq=1.50): 1-star={ev_1star['dphi_eob_end']:+.4e}, 2-star={ev_2star['dphi_eob_end']:+.4e}, ratio={ev_2star['dphi_eob_end']/ev_1star['dphi_eob_end']:.5f}", flush=True)
    save(out)

    # =========================================================================
    # 3. Counsell 500.dat & Miao-Zhou-Li Surrogates
    # =========================================================================
    print("\n=== 3. Counsell 500.dat & Miao-Zhou-Li Surrogates EOB ===", flush=True)
    for r in modes_data["counsell_500"]:
        m = r["M_msun"]
        if m not in [1.4, 1.6, 1.8]:
            continue
        f_isco = 1.0 / (6.0**1.5 * np.pi * (2.0 * m) * MSUN_S)
        f_i = r["i_mode"]["f_hz"]; L_i = r["Lambda_i_use"]
        f_f = r["f_mode"]["f_hz"]; L_f = r["f_mode"]["Lambda"]
        f_start = max(180.0, min(0.45 * f_i, 0.45 * f_isco))
        ev = run_imode_pair(m, m, f_f, L_f, f_f, L_f, f_i, L_i, f_start, f_isco, rtol=1e-9, atol=1e-11, use_fdyn=False)
        ae = analytic_estimates(m, m, f_i, L_i, r["R_km"])
        out["counsell_eob"].append({"M": m, "f_i_hz": f_i, "Lambda_i": L_i, "f_isco_hz": f_isco, "eob": ev, "dphi_15pn_1star": float(ae["dphi_15pn"])})
        print(f"  500.dat {m:.1f}+{m:.1f}: f_i={f_i:.1f} (ISCO={f_isco:.0f}), EOB={ev['dphi_eob_end']:+.3e}, 1.5PN={ae['dphi_15pn']:+.3e}", flush=True)
    save(out)

    for r in modes_data["mzl_surrogates"]:
        if (r["label"] == "soft_poly_g2_R12" and (r["eps_t_MeV"], r["delta_eps_MeV"]) in [(300.0, 40.0), (400.0, 160.0)]):
            f_isco = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
            f_i = r["i_mode"]["f_hz"]; L_i = r["i_mode"]["Lambda"]
            f_f = r["f_mode"]["f_hz"]; L_f = r["f_mode"]["Lambda"]
            f_start = max(150.0, min(0.45 * f_i, 0.45 * f_isco))
            ev = run_imode_pair(1.4, 1.4, f_f, L_f, f_f, L_f, f_i, L_i, f_start, f_isco, rtol=1e-9, atol=1e-11, use_fdyn=False)
            ae = analytic_estimates(1.4, 1.4, f_i, L_i, r["R_km"])
            out["mzl_eob"].append({"label": r["label"], "et": r["eps_t_MeV"], "de": r["delta_eps_MeV"], "f_i_hz": f_i, "Lambda_i": L_i, "eob": ev, "dphi_15pn_1star": float(ae["dphi_15pn"]), "dphi_MZL_eq3": r["dphi_MZL_eq3_on_QMZL"]})
            print(f"  MZL {r['eps_t_MeV']:.0f},{r['delta_eps_MeV']:.0f}: f_i={f_i:.1f}, EOB={ev['dphi_eob_end']:+.3e}, 1.5PN={ae['dphi_15pn']:+.3e}, MZL={r['dphi_MZL_eq3_on_QMZL']:+.3e}", flush=True)
    save(out)

    # =========================================================================
    # 4. EOB Convergence Table (Pereira 1.4+1.4, nq/nh=1.5)
    # =========================================================================
    print("\n=== 4. EOB Tolerance & f_start Convergence (1.4+1.4, nq/nh=1.5) ===", flush=True)
    r15 = p_map[(1.4, 1.5)]
    f_isco14 = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    for tol in [1e-7, 1e-8, 1e-9, 1e-10]:
        ev = run_imode_pair(1.4, 1.4, r15["f_mode"]["f_hz"], r15["Lambda_f_use"], r15["f_mode"]["f_hz"], r15["Lambda_f_use"],
                            r15["i_mode"]["f_hz"], r15["Lambda_i_use"], 400.0, f_isco14, rtol=tol, atol=tol * 1e-2, use_fdyn=False)
        out["eob_convergence"].append({"type": "tol", "rtol": tol, "f_start": 400.0, "dphi_eob": ev["dphi_eob_end"], "E_end_erg": ev["E_mode_end_erg"]})
        print(f"  rtol={tol:.0e}: dphi={ev['dphi_eob_end']:+.7e} rad, E={ev['E_mode_end_erg']:.6e} erg", flush=True)
    for fs in [200.0, 400.0, 600.0]:
        ev = run_imode_pair(1.4, 1.4, r15["f_mode"]["f_hz"], r15["Lambda_f_use"], r15["f_mode"]["f_hz"], r15["Lambda_f_use"],
                            r15["i_mode"]["f_hz"], r15["Lambda_i_use"], fs, f_isco14, rtol=1e-9, atol=1e-11, use_fdyn=False)
        out["eob_convergence"].append({"type": "f_start", "rtol": 1e-9, "f_start": fs, "dphi_eob": ev["dphi_eob_end"], "E_end_erg": ev["E_mode_end_erg"]})
        print(f"  f_start={fs:5.1f}: dphi={ev['dphi_eob_end']:+.7e} rad, E={ev['E_mode_end_erg']:.6e} erg", flush=True)

    save(out)
    print(f"\nALL JOB 2 DONE in {(time.time()-t_all)/60:.1f} min -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
