from pathlib import Path
"""Production script 2: Full (gamma, eta_f) crossover phase diagram, strong-pinning
sigma_z scaling, geometry/potential sensitivity, dissipation & inertial-mass effects,
and bounce fluctuation-determinant / negative-mode audit (checking Morse flip at T_max!).
Saves compact JSON to .tmp/PC-007188/data/phase_diagram.json.
"""
import json
import os
import time
import numpy as np
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, crossover_summary

(Path(__file__).resolve().parent / "data").mkdir(parents=True, exist_ok=True)


def run_bounce_point(kind, gamma, eta_f, sigma_z=0.15, b_perp=4.0, c_gap=1.5,
                     L_half=None, nz_cell=None, M=28, ds=0.18, max_steps=160,
                     T_min_frac=0.25, save_curve=False):
    if L_half is None:
        # Scale box with exact bulge width ~ 1 / (sqrt(gamma) * (1 - eta_f)^{1/4})!
        w_bulge = 1.0 / (np.sqrt(max(gamma, 0.03)) * max(1.0 - eta_f, 0.02) ** 0.25)
        L_half = float(int(np.ceil(min(30.0, max(5.0, 5.5 * w_bulge)))))
        if gamma >= 10.0:
            L_half = 4.0
    if nz_cell is None:
        nz_cell = 16 if L_half <= 5.0 else (12 if L_half <= 11.0 else 8)
        if gamma >= 20.0:
            nz_cell = 20
    Nz = int(round(L_half * nz_cell))
    z, dz, D2 = make_z_grid(L_half, Nz, bc="neumann")
    pot = Potential(kind, gamma, z, sigma_z=sigma_z, b_perp=b_perp, c_gap=c_gap)
    fc = find_fc(z, dz, D2, pot)
    sys = VortexSystem(z, dz, D2, pot, eta_f * fc)
    xm, okm, _ = sys.solve_min()
    xs, oks, _ = sys.solve_sphaleron(xm)
    if not (okm and oks):
        return None
    dE = float(sys.energy_static(xs) - sys.energy_static(xm))
    mu_m, _, _, _, _ = sys.static_spectrum(xm)
    mu_s, _, _, _, _ = sys.static_spectrum(xs)
    w0 = float(np.sqrt(mu_m[0]))
    wb = float(np.sqrt(-mu_s[0]))
    T0 = wb / (2.0 * np.pi)
    res = sys.continue_bounce(xm, xs, M=M, init_amp=0.05, ds=ds, max_steps=max_steps,
                              T_min_frac=T_min_frac, max_H_spread_frac=0.08)
    summ = crossover_summary(res)
    out = dict(
        kind=kind, gamma=float(gamma), eta_f=float(eta_f), sigma_z=sigma_z,
        b_perp=float(b_perp), c_gap=float(c_gap), L_half=L_half, Nz=Nz, M=M,
        fc_over_g=float(fc / gamma), dE_over_g=float(dE / gamma),
        w0=w0, wb=wb, T0_over_TK=float(wb / np.pi**3),
        w0_over_wb=float(w0 / wb), Sth_T0_over_dE=float(1.0 / T0),
        xsp0=float(xs[0]), xsp_end_diff=float(abs(xs[-1] - xm[-1])),
        order0=res["order"], **summ,
    )
    if save_curve:
        br = res["branch"]
        stride = max(1, len(br) // 35)
        pts = br[::stride]
        if br[-1] is not pts[-1]:
            pts = pts + [br[-1]]
        out["curve"] = [dict(T_over_T0=float(b["T_t"] / T0), S_B=float(b["S_B"]),
                             S_th=float(b["S_th"]), dE_H_frac=float(b["dE_H"] / dE),
                             H_spr_frac=float(b["H_spread"] / dE), x_amp=float(b["x_amp"]))
                        for b in pts]
    return out


def scan_phase_diagram():
    print("=== 1. (gamma, eta_f) Phase Diagram: Discrete Gaussian NP (sigma_z=0.15, b_perp=4.0) ===")
    rows = []
    for gamma in [0.1, 0.3, 1.0, 3.0, 10.0, 30.0]:
        for eta in [0.35, 0.50, 0.65, 0.80, 0.92]:
            save_c = (gamma in (0.3, 1.0, 3.0, 10.0) and eta in (0.50, 0.92))
            # Bulge-length-aware domain size (verified xsp_end_diff << 1!)
            w_b = 1.0 / (np.sqrt(gamma) * (1.0 - eta) ** 0.25)
            Lh = float(int(np.ceil(min(30.0, max(4.0, 6.0 * w_b)))))
            if gamma >= 10.0:
                Lh = 4.0
            if gamma == 0.1:
                sig = None  # continuum accurate to <1% at gamma=0.1; keeps Nz compact!
                nzc = max(3, int(round(64 / Lh)))
                M = 20
            elif gamma == 0.3 and Lh >= 12:
                sig = None
                nzc = max(5, int(round(72 / Lh)))
                M = 24
            else:
                sig = 0.15
                nzc = 16 if gamma >= 10.0 else (12 if Lh <= 8 else 10)
                M = 24 if Lh >= 10 else 28
            t0 = time.time()
            r = run_bounce_point("NP", gamma, eta, sigma_z=sig, L_half=Lh, nz_cell=nzc, M=M,
                                 ds=0.18 if eta <= 0.5 else 0.22, max_steps=160, T_min_frac=0.35, save_curve=save_c)
            if r is not None:
                rows.append(r)
                print(f"  g={gamma:4.1f} eta={eta:.2f} Lh={Lh:2.0f} ({time.time()-t0:4.1f}s) sig={str(sig):>4} "
                      f"T0={r['T0']:.5f} T0/TK={r['T0_over_TK']:.5f} end={r['xsp_end_diff']:.1e} "
                      f"ord0={r['order0'][:5]} cross={r['cross_type'][:11]:11s} "
                      f"Tc/T0={r['Tc_over_T0']:.4f} Tmax/T0={r['Tmax_over_T0']:.4f} Ej={r['E_jump_frac']:.2f} Hs={r['max_Hs_frac']:.1e}")
    return rows


def scan_static_wide():
    """Wide static scan from gamma=0.003 to 100 (exact T_0, w_0, dE across 4.5 decades!)."""
    print("\n=== 2. Wide Static Scan: NP sigma_z=0.15 vs Uniform-z vs IP (c_gap=1.5) ===")
    out = {}
    for label, kind, sig, cg in [("NP_sig015", "NP", 0.15, 1.5), ("NP_unif", "NP", None, 1.5), ("IP_sig015", "IP", 0.15, 1.5)]:
        arr = []
        gammas = [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0] if sig is None else [0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
        for g in gammas:
            Lh = float(int(np.ceil(min(40.0, max(4.0, 5.0 / np.sqrt(g))))))
            nzc = 16 if Lh <= 6 else (12 if Lh <= 12 else (6 if sig is None else 12))
            if g >= 30.0 and sig is not None:
                nzc = 24
            if sig is None:
                Lh = 8.0 / np.sqrt(g)
                Nz = 120
            else:
                Nz = int(round(Lh * nzc))
            z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
            pot = Potential(kind, g, z, sigma_z=sig, b_perp=4.0, c_gap=cg)
            fc = find_fc(z, dz, D2, pot)
            sys = VortexSystem(z, dz, D2, pot, 0.5 * fc)
            xm, okm, _ = sys.solve_min()
            xs, oks, _ = sys.solve_sphaleron(xm)
            if not (okm and oks):
                continue
            dE = float(sys.energy_static(xs) - sys.energy_static(xm))
            mu_m, _, _, _, _ = sys.static_spectrum(xm)
            mu_s, _, _, _, _ = sys.static_spectrum(xs)
            w0 = float(np.sqrt(mu_m[0]))
            wb = float(np.sqrt(-mu_s[0]))
            arr.append(dict(gamma=g, fc_over_g=float(fc / g), dE_over_g=float(dE / g),
                            w0=w0, wb=wb, wb_over_g=float(wb / g), T0_over_TK=float(wb / np.pi**3),
                            w0_over_wb=float(w0 / wb), L_half=Lh, Nz=Nz))
            print(f"  [{label:9s}] g={g:6.3g} fc/g={fc/g:.4f} dE/g={dE/g:.4f} w0={w0:8.4f} wb={wb:8.4f} T0/TK={wb/np.pi**3:.5f}")
        out[label] = arr
    return out


def scan_strong_pinning_sigma_z():
    print("\n=== 3. Strong-Pinning Axial Width Scaling (wb * sigma_z / gamma) ===")
    rows = []
    for g in [10.0, 30.0, 100.0]:
        for sig in [0.08, 0.12, 0.15, 0.20, 0.25, None]:
            Lh = 4.0
            nzc = 40 if sig == 0.08 else 24
            Nz = int(round(Lh * nzc))
            z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
            pot = Potential("NP", g, z, sigma_z=sig, b_perp=4.0)
            fc = find_fc(z, dz, D2, pot)
            sys = VortexSystem(z, dz, D2, pot, 0.5 * fc)
            xm, okm, _ = sys.solve_min()
            xs, oks, _ = sys.solve_sphaleron(xm)
            if not (okm and oks):
                continue
            dE = float(sys.energy_static(xs) - sys.energy_static(xm))
            mu_m, _, _, _, _ = sys.static_spectrum(xm)
            mu_s, _, _, _, _ = sys.static_spectrum(xs)
            w0 = float(np.sqrt(mu_m[0]))
            wb = float(np.sqrt(-mu_s[0]))
            s_val = 1.0 if sig is None else sig
            # Peak height g(0) = 1 / (sqrt(2*pi) * sigma_z) for small sigma_z
            g0 = float(pot.g_z[0])
            row = dict(gamma=g, sigma_z=sig, fc_over_g=float(fc / g), dE_over_g=float(dE / g),
                       w0=w0, wb=wb, wb_sig_over_g=float(wb * s_val / g), wb_over_g_g0=float(wb / (g * g0)), g0=g0)
            rows.append(row)
            print(f"  g={g:5.1f} sig={str(sig):>4} fc/g={fc/g:.4f} w0={w0:7.3f} wb={wb:8.3f} wb*sig/g={wb*s_val/g:.4f} wb/(g*g0)={wb/(g*g0):.4f}")
    return rows


def scan_geometry_sensitivity():
    print("\n=== 4. Pinning Geometry & Potential-Shape Sensitivity (gamma=1.0, eta_f=0.50 & 0.85) ===")
    configs = [
        ("NP_b3", "NP", 1.0, 0.50, 0.15, 3.0, 1.5),
        ("NP_b4", "NP", 1.0, 0.50, 0.15, 4.0, 1.5),
        ("NP_b6", "NP", 1.0, 0.50, 0.15, 6.0, 1.5),
        ("NP_b10", "NP", 1.0, 0.50, 0.15, 10.0, 1.5),
        ("NP_b4_eta85", "NP", 1.0, 0.85, 0.15, 4.0, 1.5),
        ("NP_unif_b4", "NP", 1.0, 0.50, None, 4.0, 1.5),
        ("BCC_NP_b4", "BCC_NP", 1.0, 0.50, 0.15, 4.0, 1.5),
        ("BCC_NP_b6", "BCC_NP", 1.0, 0.50, 0.15, 6.0, 1.5),
        ("IP_c12", "IP", 1.0, 0.50, 0.15, 4.0, 1.2),
        ("IP_c15", "IP", 1.0, 0.50, 0.15, 4.0, 1.5),
        ("IP_c20", "IP", 1.0, 0.50, 0.15, 4.0, 2.0),
        ("WS_NP_b4_eta50", "WS_NP", 1.0, 0.50, 0.15, 4.0, 1.5),
        ("WS_NP_b4_eta85", "WS_NP", 1.0, 0.85, 0.15, 4.0, 1.5),
        ("cos_sep_b4", "cos_sep", 1.0, 0.50, 0.15, 4.0, 1.5),
        ("cos_2d_b4", "cos_2d", 1.0, 0.50, 0.15, 4.0, 1.5),
    ]
    rows = []
    for label, kind, g, eta, sig, bp, cg in configs:
        # Use larger L_half for wide b_perp or large eta_f (bulge width ~ (1-eta)^{-1/4})!
        Lh = 8.0 if (eta >= 0.80 or bp >= 6.0) else 6.0
        nzc = 10 if Lh >= 8.0 else 12
        M = 40 if kind == "WS_NP" else 28
        ds = 0.12 if kind == "WS_NP" else 0.18
        r = run_bounce_point(kind, g, eta, sigma_z=sig, b_perp=bp, c_gap=cg,
                             L_half=Lh, nz_cell=nzc, M=M, ds=ds, max_steps=180,
                             T_min_frac=0.35, save_curve=(kind in ("WS_NP", "IP", "BCC_NP")))
        if r is None:
            print(f"  [{label:16s}] FAILED")
            continue
        r["label"] = label
        rows.append(r)
        print(f"  [{label:16s}] fc/g={r['fc_over_g']:.4f} dE/g={r['dE_over_g']:.4f} T0={r['T0']:.4f} "
              f"cross={r['cross_type'][:11]:11s} Tc/T0={r['Tc_over_T0']:.4f} Tmax/T0={r['Tmax_over_T0']:.4f} Ej={r['E_jump_frac']:.2f} Hs={r['max_Hs_frac']:.1e}")
    return rows


def scan_mass_and_drag():
    print("\n=== 5. Inertial Mass (mu_m) and Ohmic Drag (alpha_d) Effects on T_0 ===")
    rows = []
    for g in [0.3, 1.0, 3.0, 10.0]:
        Lh = 8.0 if g == 0.3 else (5.0 if g <= 3.0 else 4.0)
        nzc = 12 if g <= 3.0 else 16
        Nz = int(round(Lh * nzc))
        z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
        pot = Potential("NP", g, z, sigma_z=0.15, b_perp=4.0)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, 0.5 * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        nu0 = sys.crossover_T0_with_mass_drag(xs, mu_m=0.0, alpha_d=0.0)
        drag_ratios = {str(al): float(sys.crossover_T0_with_mass_drag(xs, mu_m=0.0, alpha_d=al) / nu0)
                       for al in [0.0, 1e-3, 1e-2, 0.1, 0.5, 1.0, 3.0]}
        mass_ratios = {str(mm): float(sys.crossover_T0_with_mass_drag(xs, mu_m=mm, alpha_d=0.0) / nu0)
                       for mm in [0.0, 1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0]}
        rows.append(dict(gamma=g, nu0=float(nu0), drag=drag_ratios, mass=mass_ratios))
        print(f"  g={g:4.1f} nu0={nu0:.4f} | drag(0.1/1.0)={drag_ratios['0.1']:.4f}/{drag_ratios['1.0']:.4f} "
              f"| mass(0.05/0.3/1.0)={mass_ratios['0.05']:.4f}/{mass_ratios['0.3']:.4f}/{mass_ratios['1.0']:.4f}")
    return rows


def audit_fluctuation_modes():
    """Verify exact index-1 vs index-2 Morse structure along first-order (NP g=1 eta=0.5)
    and second-order (NP g=1 eta=0.9) (1+1)D bounces using odd-Nt Fourier Hessian!"""
    print("\n=== 6. (1+1)D Bounce Fluctuation Determinant & Morse Negative-Mode Audit ===")
    out = {}
    for label, eta in [("NP_g1_eta090_2nd", 0.90), ("NP_g1_eta050_1st", 0.50)]:
        Lh = 4.0; Nz = 24; M = 14  # 2*Nz*(2M+1) = 1392 -> fast exact complex eig!
        z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
        pot = Potential("NP", 1.0, z, sigma_z=0.15, b_perp=4.0)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        res = sys.continue_bounce(xm, xs, M=M, init_amp=0.06, ds=0.22, max_steps=60, T_min_frac=0.45, save_vecs=True)
        br = res["branch"]
        # Pick 5 spread points (for 1st order, include before AND after turning point T_max!)
        idxs = sorted(set([0, len(br) // 4, len(br) // 2, 3 * len(br) // 4, len(br) - 1]))
        if label.endswith("1st"):
            i_max = int(np.argmax([b["T_t"] for b in br]))
            idxs = sorted(set([0, max(1, i_max // 2), i_max, min(len(br) - 1, i_max + 2), len(br) - 1]))
        rows = []
        for idx in idxs:
            b = br[idx]
            pf = sys.bounce_fluctuation_prefactor(b["vec"], b["Omega"], M, xm, M_eval=M)
            row = dict(idx=idx, T_over_T0=float(b["T_t"] / res["T0"]), S_B=float(b["S_B"]),
                       S_th=float(b["S_th"]), dE_H_frac=float(b["dE_H"] / res["dE_sp"]),
                       n_neg=pf["n_neg"], zero_ev_abs=float(abs(pf["zero_ev"])),
                       zm_res=pf["zm_res"], log_det_ratio=pf["log_det_ratio"],
                       zm_phys_sq=pf["zm_phys_sq"], min_neg_ev=pf["min_neg_ev"])
            rows.append(row)
            print(f"  [{label}] idx={idx:2d} T/T0={row['T_over_T0']:.4f} SB-Sth={b['S_B']-b['S_th']:+.4f} "
                  f"n_neg={row['n_neg']} |ev0|={row['zero_ev_abs']:.1e} zm_res={row['zm_res']:.1e} logDet={row['log_det_ratio']:+.3f}")
        out[label] = dict(T0=res["T0"], order0=res["order"], rows=rows)
    return out


if __name__ == "__main__":
    data = dict(
        phase_diagram=scan_phase_diagram(),
        static_wide=scan_static_wide(),
        strong_pinning_sigma_z=scan_strong_pinning_sigma_z(),
        geometry_sensitivity=scan_geometry_sensitivity(),
        mass_and_drag=scan_mass_and_drag(),
        fluctuation_audit=audit_fluctuation_modes(),
    )
    with open(str(Path(__file__).resolve().parent / "data" / "phase_diagram.json"), "w") as fp:
        json.dump(data, fp, indent=2)
    print("\nSaved .tmp/PC-007188/data/phase_diagram.json")
