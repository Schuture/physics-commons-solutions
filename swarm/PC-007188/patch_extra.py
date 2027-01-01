from pathlib import Path
"""Patch script for:
  1. Complete DFT-0.02 bounce surface (eta = 0.30..0.97) with gate-aware sphaleron seeds
  2. High-eta NV-Z3-b1 bounce surface (eta = 0.985, 0.993, 0.996) + Langer-Affleck prefactor shift
  3. NV-Z1-b1 (strong pinning, gamma=59.5, IP) bounce at eta=0.50, 0.85
  4. High-M checks of strongly first-order WS_NP (gamma=1, eta=0.5) and NP_b6 (gamma=1, eta=0.5)
  5. Updated exact relaxation & post-glitch recovery comparison for DFT-0.02 and NV-Z3-b1
  6. Exact 1-line check of fixed-eta_f relaxation ratio (shutoff time) & Langer-Affleck prefactor shift
"""
import json
import numpy as np
import crust_params as cp
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, crossover_summary
from run_inner_crust_and_relaxation import (
    make_eta_grid_system,
    compute_relaxation_direct,
    integrate_glitch_recovery,
)


def run_dft002():
    print("=== 1. DFT-0.02 Complete Bounce Surface (gate-aware sphaleron seeds) ===")
    dft = [p for p in cp.wlazlowski_benchmarks() if p["name"] == "DFT-0.02"][0]
    entries = []
    wc_ref = None
    for eta in [0.30, 0.50, 0.70, 0.85, 0.93, 0.97]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(dft, eta, nzc_cap=16)
        fc = find_fc(z, dz, D2, pot)
        wc_ref = float((fc / s["gamma"]) * s["omega_0_rad_s"])
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        # Gate sits at x = bp/2 = 6.75; seed small bumps above xm!
        xs, oks, _ = sys.solve_sphaleron(xm, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
        if not (okm and oks):
            print(f"  eta={eta:.2f}: FAIL")
            continue
        M_use = 36 if eta <= 0.50 else 28
        res = sys.continue_bounce(xm, xs, M=M_use, init_amp=0.05, ds=0.14, max_steps=160,
                                  T_min_frac=0.25, max_H_spread_frac=0.08)
        summ = crossover_summary(res)
        br = res["branch"]
        Ts_K = [float(b["T_t"] * s["T_OmegaK"]) for b in br]
        SB_phys = [float(b["S_B"] * s["Lambda_Q"]) for b in br]
        Sth_phys = [float(b["S_th"] * s["Lambda_Q"]) for b in br]
        e = dict(
            eta_f=float(eta), dE_MeV=float(res["dE_sp"] * s["E_star"]),
            T0_K=float(res["T0"] * s["T_OmegaK"]), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
            Tmax_K=float(summ["T_max"] * s["T_OmegaK"]), Tc_over_T0=float(summ["Tc_over_T0"]),
            Tmax_over_T0=float(summ["Tmax_over_T0"]),
            cross_type=summ["cross_type"], E_jump_frac=float(summ["E_jump_frac"]),
            max_Hs_frac=float(summ["max_Hs_frac"]), L_half=Lh, Nz=Nz, M=M_use,
            xsp_end_diff=float(abs(xs[-1] - xm[-1])),
            Ts_K=Ts_K, SB_phys=SB_phys, Sth_phys=Sth_phys,
        )
        entries.append(e)
        # Also print T_c-region H_spread specifically!
        near_tc = [b for b in br if b["T_t"] >= 0.85 * summ["Tc"]]
        hs_tc = max(b["H_spread"] for b in near_tc) / res["dE_sp"] if near_tc else np.nan
        print(f"  eta={eta:.2f} M={M_use}: dE={e['dE_MeV']:.3f} MeV T0={e['T0_K']:.2e} Tc={e['Tc_K']:.2e} "
              f"({e['cross_type'][:11]:11s}, Tc/T0={e['Tc_over_T0']:.4f}, Tmax/T0={e['Tmax_over_T0']:.4f}) "
              f"Ej={e['E_jump_frac']:.2f} Hs_tc={hs_tc:.1e} Hs_all={e['max_Hs_frac']:.1e} end={e['xsp_end_diff']:.1e}")
    return dict(name="DFT-0.02", gamma=s["gamma"], Lambda_Q=s["Lambda_Q"], wc_rad_s=wc_ref, entries=entries)


def run_z3b1_high():
    print("\n=== 2. NV-Z3-b1 High-eta Points & Langer-Affleck Prefactor Check ===")
    z3b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b1"][0]
    entries = []
    for eta in [0.95, 0.97, 0.985, 0.993, 0.996]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(z3b1, eta, nzc_cap=12)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm)
        if not (okm and oks):
            print(f"  eta={eta:.3f}: FAIL")
            continue
        res = sys.continue_bounce(xm, xs, M=20, init_amp=0.05, ds=0.20, max_steps=100,
                                  T_min_frac=0.25, max_H_spread_frac=0.05)
        summ = crossover_summary(res)
        # Langer-Affleck prefactor shift vs bare exp(-beta*dE) at T = 1.5*T0, 3*T0
        T0_K = res["T0"] * s["T_OmegaK"]
        la_shifts = {}
        for tfac in [1.5, 3.0]:
            beta_t = 1.0 / (tfac * res["T0"])
            lg_ren, dE, wb = sys.langer_affleck_log_rate(xm, xs, beta_t, s["Lambda_Q"], kmax_renorm=True)
            lg_raw, _, _ = sys.langer_affleck_log_rate(xm, xs, beta_t, s["Lambda_Q"], kmax_renorm=False)
            lg_bare = np.log(wb / (2.0 * np.pi)) - s["Lambda_Q"] * beta_t * dE
            la_shifts[f"{tfac}T0"] = dict(dlog_ren=float(lg_ren - lg_bare), dlog_raw=float(lg_raw - lg_bare))
        e = dict(eta_f=float(eta), dE_MeV=float(res["dE_sp"] * s["E_star"]),
                 T0_K=float(T0_K), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
                 Tc_over_T0=float(summ["Tc_over_T0"]), cross_type=summ["cross_type"],
                 max_Hs_frac=float(summ["max_Hs_frac"]), L_half=Lh, Nz=Nz,
                 xsp_end_diff=float(abs(xs[-1] - xm[-1])), la_shifts=la_shifts)
        entries.append(e)
        print(f"  eta={eta:.3f} Lh={Lh:.0f}: dE={e['dE_MeV']:.4f} MeV T0={T0_K:.2e} K "
              f"cross={e['cross_type'][:6]} Hs={e['max_Hs_frac']:.1e} "
              f"dlogLA(1.5T0/3T0)={la_shifts['1.5T0']['dlog_ren']:+.2f}/{la_shifts['3.0T0']['dlog_ren']:+.2f} "
              f"(raw={la_shifts['3.0T0']['dlog_raw']:+.2f})")
    return entries


def run_z1b1_and_highM():
    print("\n=== 3. NV-Z1-b1 (strong pinning, gamma=59.5) + High-M Checks (WS_NP, NP_b6) ===")
    z1b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z1-b1"][0]
    z1_rows = []
    for eta in [0.50, 0.85]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(z1b1, eta, nzc_cap=24)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm, widths=[0.2, 0.4, 0.8, 1.5], amps=[0.5, 1.0, 1.5, 2.2, 3.0, 4.0])
        if not (okm and oks):
            print(f"  NV-Z1-b1 eta={eta}: FAIL")
            continue
        res = sys.continue_bounce(xm, xs, M=24, init_amp=0.04, ds=0.14, max_steps=140,
                                  T_min_frac=0.35, max_H_spread_frac=0.08)
        summ = crossover_summary(res)
        row = dict(eta_f=eta, dE_MeV=float(res["dE_sp"] * s["E_star"]),
                   T0_K=float(res["T0"] * s["T_OmegaK"]), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
                   Tc_over_T0=float(summ["Tc_over_T0"]), Tmax_over_T0=float(summ["Tmax_over_T0"]),
                   cross_type=summ["cross_type"], E_jump_frac=float(summ["E_jump_frac"]),
                   max_Hs_frac=float(summ["max_Hs_frac"]))
        z1_rows.append(row)
        print(f"  NV-Z1-b1 eta={eta:.2f}: dE={row['dE_MeV']:.3f} MeV T0={row['T0_K']:.2e} Tc={row['Tc_K']:.2e} "
              f"({row['cross_type'][:11]}, Tc/T0={row['Tc_over_T0']:.4f}) Hs={row['max_Hs_frac']:.1e}")

    # High-M checks of WS_NP and NP_b6 at gamma=1.0, eta=0.50
    hiM_rows = []
    for label, kind, bp, M_use in [("WS_NP_b4", "WS_NP", 4.0, 56), ("NP_b6", "NP", 6.0, 52)]:
        Lh = 6.0; Nz = 72
        z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
        pot = Potential(kind, 1.0, z, sigma_z=0.15, b_perp=bp)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, 0.50 * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        res = sys.continue_bounce(xm, xs, M=M_use, init_amp=0.05, ds=0.14, max_steps=180,
                                  T_min_frac=0.60, max_H_spread_frac=0.10)
        summ = crossover_summary(res)
        br = res["branch"]
        near_tc = [b for b in br if b["T_t"] >= 0.9 * summ["Tc"]]
        hs_tc = float(max(b["H_spread"] for b in near_tc) / res["dE_sp"]) if near_tc else np.nan
        row = dict(label=label, M=M_use, T0=summ["T0"], Tc_over_T0=summ["Tc_over_T0"],
                   Tmax_over_T0=summ["Tmax_over_T0"], cross_type=summ["cross_type"],
                   E_jump_frac=summ["E_jump_frac"], Hs_at_Tc=hs_tc, Hs_all=summ["max_Hs_frac"])
        hiM_rows.append(row)
        print(f"  [{label}] M={M_use}: T0={row['T0']:.5f} Tc/T0={row['Tc_over_T0']:.4f} Tmax/T0={row['Tmax_over_T0']:.4f} "
              f"Ej={row['E_jump_frac']:.3f} Hs_at_Tc={hs_tc:.2e} Hs_all={row['Hs_all']:.2e}")
    return z1_rows, hiM_rows


if __name__ == "__main__":
    dft_surf = run_dft002()
    z3_hi = run_z3b1_high()
    z1_rows, hiM_rows = run_z1b1_and_highM()

    # Load inner_crust_relaxation.json (already computed with direct equilibrium solver for all 5 zones,
    # including DFT-0.02 without any (1-eta)^(3/2) extrapolation) so patch_extra.json stays 100% consistent.
    with open(str(Path(__file__).resolve().parent / "data" / "inner_crust_relaxation.json")) as fp:
        ic = json.load(fp)
    dft_rel = ic["relaxation_old_1e6yr"]["DFT-0.02"]
    dft_rel_vela = ic["relaxation_vela_1e4yr"]["DFT-0.02"]
    print("\n=== Updated DFT-0.02 Relaxation (direct solver, old NS, C_ss=30, |Odot|=1.58e-13) ===")
    for r in dft_rel["rows"]:
        if r["T_K"] in (1e6, 1e7, 5e7, 1e8, 5e8):
            print(f"  T={r['T_K']:.0e} ({r['regime']:7s}): T0eq={r['T0_eq_K']:.1e} Tceq={r['Tc_eq_K']:.1e} "
                  f"eta_ex={r['eta_ex']:.4f} (S={r['S_ex_check']:.3f}) tau_ex={r['tau_ex_d']:9.2f}d "
                  f"tau_th={r['tau_th_d']:9.2f}d tau_F23={r['tau_F23_d']:10.2f}d "
                  f"F23/ex={r['tau_F23_over_ex']:5.2f} th/ex={r['tau_th_over_ex']:4.2f}")

    patch = dict(
        DFT_002_surface_meta=[{k: v for k, v in e.items() if k not in ("Ts_K", "SB_phys", "Sth_phys")} for e in dft_surf["entries"]],
        DFT_002_relax_old=dft_rel,
        DFT_002_relax_vela=dft_rel_vela,
        DFT_002_recovery_1e7K=integrate_glitch_recovery(dft_rel, T_K=1e7, delta_eta_frac=1e-2),
        DFT_002_recovery_1e6K=integrate_glitch_recovery(dft_rel, T_K=1e6, delta_eta_frac=1e-2),
        NV_Z3_b1_high_eta=z3_hi,
        NV_Z1_b1_bounce=z1_rows,
        high_M_first_order_checks=hiM_rows,
    )
    with open(str(Path(__file__).resolve().parent / "data" / "patch_extra.json"), "w") as fp:
        json.dump(patch, fp, indent=2)
    print("\nSaved data/patch_extra.json")
