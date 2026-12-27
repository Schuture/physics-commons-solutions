"""
Full convergence, domain-independence, and parameter-sensitivity suite for PC-007924.
Writes convergence_table.csv and sensitivity_table.csv next to this script.
"""
import csv
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m


def measure_run(res, Lw_R, tw_bar_ratio=2.0, phi_b=0.405, R=5.15e-3, t_win_frac=0.45):
    h = res["hist"]
    x, r, tw, psi, phi, f_st, d, p = (
        res["x"], res["r"], res["tw"], res["psi"], res["phi"], res["f_st"], res["d"], res["params"]
    )
    dx = x[1] - x[0]; dr = r[1] - r[0]
    rf = np.linspace(0.0, 1.0, len(r) + 1)
    w_r = rf[1:] ** 2 - rf[:-1] ** 2
    t, xc, u, twm, w50, w10, wf, dsh, gdw, uwu, pmin, pmax = (
        h[:, 0], h[:, 1], h[:, 3], h[:, 4], h[:, 5], h[:, 6], h[:, 7], h[:, 8], h[:, 9], h[:, 10], h[:, 11], h[:, 12]
    )
    mk = (t >= 3.0) & (xc > -Lw_R + 5.0) & (xc < -2.5)
    if mk.sum() < 5:
        mk = (t >= t_win_frac * t[-1]) & (xc > -Lw_R + 3.0)
    if mk.sum() < 3:
        mk = np.ones(len(t), dtype=bool)
    c = float(-np.polyfit(t[mk], xc[mk], 1)[0]) if mk.sum() >= 3 else float("nan")
    um = float(u[mk].mean())
    ix = int(np.argmax(tw))
    d_phi = (
        float(np.max(np.sum(phi[np.abs(x - x[ix]) < 2.5, :] < (phi[0, 0] - 0.005), axis=1) * dr))
        if np.any(np.abs(x - x[ix]) < 2.5)
        else 0.0
    )
    tw_ex = np.maximum(tw - 1.0, 0.0)
    int_ex = np.cumsum(tw_ex) * dx
    l_drop80 = (
        float(np.interp(0.90, int_ex / int_ex[-1], x) - np.interp(0.10, int_ex / int_ex[-1], x))
        if int_ex[-1] > 0
        else 0.0
    )
    w50_m = float(w50[mk].mean())
    w10_m = float(w10[mk].mean())
    R_mm = R * 1e3

    # 1D axial dipole scaling diagnostics (using exact laminar stress c_lam * u)
    tw_lam = p["c_lam"] * um
    L_cap = p["L_nd"] * max(tw_bar_ratio - tw_lam, 0.0) * p["C_D"]
    P_lam = p["c_lam"] * float(h[-1, 3]) / m.mu_ref
    Pp_ex = d["Pp"] - P_lam
    Pp_ex_bar = Pp_ex @ w_r
    Pp_ex_rad = Pp_ex - Pp_ex_bar[:, None]
    rad_rms_over_bar = float(np.sqrt((Pp_ex_rad[ix] ** 2) @ w_r) / max(Pp_ex_bar[ix], 1e-6))
    I_sol_snap = float(np.sum(np.maximum(tw - tw_lam, 0.0)) * dx)
    I_Pp_snap = float(np.sum(np.maximum(Pp_ex_bar, 0.0)) * dx)
    mu_eff = I_sol_snap / max(I_Pp_snap, 1e-9)
    phi_bar = phi @ w_r
    dphi_bar = float(phi_bar.max() - phi_bar.min())
    denom_1d = mu_eff * max(c + um, 1e-6) * max(dphi_bar, 1e-6)
    ell_1d_pred = float(np.sqrt(phi_b * L_cap / denom_1d)) if (L_cap > 0 and c + um > 0) else float("nan")
    w50_over_1d_pred = round(w50_m / ell_1d_pred, 3) if np.isfinite(ell_1d_pred) and ell_1d_pred > 0 else float("nan")

    return dict(
        t_lo=round(float(t[mk][0]), 2), t_hi=round(float(t[mk][-1]), 2),
        t_end_reached=round(float(t[-1]), 2), stopped_early=int(res.get("stopped_early", False)),
        n_steps=len(h), u=round(um, 4), c=round(c, 4), c_over_u=round(c / max(um, 1e-6), 3),
        tw_max=round(float(twm[mk].mean()), 2),
        w50=round(w50_m, 3), w50_mm=round(w50_m * R_mm, 2),
        w50_drift=round(float(w50[mk][-1] - w50[mk][0]), 3),
        w10=round(w10_m, 3), w10_mm=round(w10_m * R_mm, 2),
        wf=round(float(wf[mk].mean()), 3), l_drop80=round(l_drop80, 3),
        d_sh=round(float(dsh[mk].mean()), 3), d_phi=round(d_phi, 3),
        gdw=round(float(gdw[mk].mean()), 3), Uw_over_U=round(float(uwu[mk].mean()), 3),
        phi_min=round(float(pmin[mk].mean()), 4), phi_max=round(float(pmax[mk].mean()), 4),
        dphi_bar=round(dphi_bar, 4), mu_eff=round(mu_eff, 3),
        rad_rms_over_bar=round(rad_rms_over_bar, 3),
        L_cap=round(L_cap, 5), ell_1d_pred=round(ell_1d_pred, 3) if np.isfinite(ell_1d_pred) else None,
        w50_over_1d_pred=w50_over_1d_pred if np.isfinite(w50_over_1d_pred) else None,
        psi_max=round(float(psi.max()), 2), C_D=float(f"{p['C_D']:.4e}"),
        L_nd_CD=round(float(p["L_nd"] * p["C_D"]), 5),
        e_p=float(f"{d['e_p']:.2e}"), e_t=float(f"{d['e_t']:.2e}"), e_u=float(f"{d['e_u']:.2e}"),
    )


def main():
    t0 = time.time()
    conv_rows = []
    base = dict(tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5, use_perc=True, eps_mu=1e-2, dt_max=0.04, Lw_R=16.0, t_end=7.5)
    for Nx, Nr in [(32, 8), (48, 10), (64, 14), (96, 18), (128, 22)]:
        r = m.run_1p5d(**dict(base, Nx=Nx, Nr=Nr), verbose=False)
        conv_rows.append(dict(study="mesh_perc", Nx=Nx, Nr=Nr, dt_max=base["dt_max"], eps_mu=base["eps_mu"], Lw_R=base["Lw_R"],
                              **measure_run(r, base["Lw_R"], base["tw_bar_ratio"])))
    base_np = dict(tw_bar_ratio=1.3, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5, use_perc=False, eps_mu=1e-2, dt_max=0.04, Lw_R=16.0, t_end=13.0)
    for Nx, Nr in [(32, 8), (48, 10), (64, 14), (96, 18)]:
        r = m.run_1p5d(**dict(base_np, Nx=Nx, Nr=Nr), verbose=False)
        conv_rows.append(dict(study="mesh_noperc", Nx=Nx, Nr=Nr, dt_max=base_np["dt_max"], eps_mu=base_np["eps_mu"], Lw_R=base_np["Lw_R"],
                              **measure_run(r, base_np["Lw_R"], base_np["tw_bar_ratio"])))
    for dt_m in [0.08, 0.04, 0.02, 0.01]:
        r = m.run_1p5d(**dict(base, Nx=48, Nr=10, dt_max=dt_m), verbose=False)
        conv_rows.append(dict(study="dt_perc", Nx=48, Nr=10, dt_max=dt_m, eps_mu=base["eps_mu"], Lw_R=base["Lw_R"],
                              **measure_run(r, base["Lw_R"], base["tw_bar_ratio"])))
    for em in [2e-2, 1e-2, 5e-3, 2.5e-3]:
        r = m.run_1p5d(**dict(base, Nx=64, Nr=14, eps_mu=em), verbose=False)
        conv_rows.append(dict(study="eps_mu_perc", Nx=64, Nr=14, dt_max=base["dt_max"], eps_mu=em, Lw_R=base["Lw_R"],
                              **measure_run(r, base["Lw_R"], base["tw_bar_ratio"])))
    for lw in [12.0, 16.0, 24.0, 32.0]:
        nx = int(round(lw * 3))
        r = m.run_1p5d(**dict(base, Nx=nx, Nr=10, Lw_R=lw), verbose=False)
        conv_rows.append(dict(study="domain_perc", Nx=nx, Nr=10, dt_max=base["dt_max"], eps_mu=base["eps_mu"], Lw_R=lw,
                              **measure_run(r, lw, base["tw_bar_ratio"])))
    with open(os.path.join(HERE, "convergence_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader(); w.writerows(conv_rows)
    print(f"Wrote convergence_table.csv ({len(conv_rows)} rows) in {time.time() - t0:.1f}s")

    sens_rows = []
    cases = [
        # Driving stress sweeps
        ("tw_perc", dict(tw_bar_ratio=1.05, use_perc=True, t_end=13.0)),
        ("tw_perc", dict(tw_bar_ratio=1.30, use_perc=True, t_end=10.5)),
        ("tw_perc", dict(tw_bar_ratio=1.60, use_perc=True, t_end=9.0)),
        ("tw_perc", dict(tw_bar_ratio=2.00, use_perc=True, t_end=7.5)),
        ("tw_perc", dict(tw_bar_ratio=2.90, use_perc=True, Lw_R=24.0, Nx=72, t_end=7.0)),
        ("tw_noperc", dict(tw_bar_ratio=1.05, use_perc=False, t_end=16.0)),
        ("tw_noperc", dict(tw_bar_ratio=1.30, use_perc=False, t_end=15.0)),
        ("tw_noperc", dict(tw_bar_ratio=2.00, use_perc=False, t_end=14.0)),
        ("tw_noperc", dict(tw_bar_ratio=2.90, use_perc=False, t_end=14.0)),
        # Constitutive sweeps (PERC)
        ("g0_perc", dict(g0=0.125, use_perc=True, t_end=8.0)),
        ("g0_perc", dict(g0=0.25, use_perc=True, t_end=8.0)),
        ("g0_perc", dict(g0=0.50, use_perc=True, t_end=7.5)),
        ("g0_perc", dict(g0=1.00, use_perc=True, t_end=7.0)),
        ("gf_perc", dict(gf=0.25, use_perc=True, Lw_R=24.0, Nx=72, t_end=6.0)),
        ("gf_perc", dict(gf=0.50, use_perc=True, t_end=7.5)),
        ("gf_perc", dict(gf=0.80, use_perc=True, t_end=9.0)),
        ("gf_perc", dict(gf=1.00, use_perc=True, t_end=10.0)),
        ("mus1_perc", dict(ms1=0.35, use_perc=True, t_end=7.5)),
        ("mus1_perc", dict(ms1=0.42, use_perc=True, t_end=7.5)),
        ("mus1_perc", dict(ms1=0.50, use_perc=True, t_end=7.5)),
        ("xif_perc", dict(xi_f=0.05, use_perc=True, t_end=7.5)),
        ("xif_perc", dict(xi_f=0.10, use_perc=True, t_end=7.5)),
        ("phi_perc", dict(phi_b=0.390, use_perc=True, t_end=13.0)),
        ("phi_perc", dict(phi_b=0.405, use_perc=True, t_end=7.5)),
        ("phi_perc", dict(phi_b=0.415, use_perc=True, Lw_R=24.0, Nx=72, t_end=6.5)),
        # Pipe length L sweeps (PERC and noPerc; Lw_R=24 for fast PERC runs to avoid left-wall truncation)
        ("L_perc", dict(L_pipe=0.06, use_perc=True, t_end=12.0)),
        ("L_perc", dict(L_pipe=0.10, use_perc=True, t_end=10.0)),
        ("L_perc", dict(L_pipe=0.20, use_perc=True, t_end=7.5)),
        ("L_perc", dict(L_pipe=0.40, use_perc=True, Lw_R=24.0, Nx=72, t_end=7.0)),
        ("L_perc", dict(L_pipe=0.60, use_perc=True, Lw_R=24.0, Nx=72, t_end=6.0)),
        ("L_noperc", dict(L_pipe=0.06, use_perc=False, t_end=14.0)),
        ("L_noperc", dict(L_pipe=0.10, use_perc=False, t_end=14.0)),
        ("L_noperc", dict(L_pipe=0.20, use_perc=False, t_end=14.0)),
        ("L_noperc", dict(L_pipe=0.40, use_perc=False, t_end=14.0)),
        ("L_noperc", dict(L_pipe=0.60, use_perc=False, t_end=14.0)),
        # Permeability sweeps (PERC and noPerc)
        ("km_perc", dict(kap_mult=30.0, use_perc=True, t_end=10.0)),
        ("km_perc", dict(kap_mult=40.0, use_perc=True, t_end=10.0)),
        ("km_perc", dict(kap_mult=50.0, use_perc=True, t_end=10.0)),
        ("km_perc", dict(kap_mult=70.0, use_perc=True, t_end=9.5)),
        ("km_perc", dict(kap_mult=100.0, use_perc=True, t_end=7.5)),
        ("km_perc", dict(kap_mult=150.0, use_perc=True, Lw_R=24.0, Nx=72, t_end=7.5)),
        ("km_perc", dict(kap_mult=200.0, use_perc=True, Lw_R=24.0, Nx=72, t_end=6.5)),
        ("km_perc", dict(kap_mult=300.0, use_perc=True, Lw_R=24.0, Nx=72, t_end=5.5)),
        ("km_noperc", dict(kap_mult=30.0, use_perc=False, t_end=18.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=60.0, use_perc=False, t_end=15.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=100.0, use_perc=False, t_end=14.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=300.0, use_perc=False, t_end=12.0, Nx=64, Nr=12, Lw_R=16.0)),
        # Pipe radius sweeps (PERC and noPerc, fixed L=0.2 m and fixed L/R=38.835)
        ("R_fixedL", dict(R=3.0e-3, L_pipe=0.2, use_perc=True, Lw_R=24.0, Nx=72, t_end=4.2)),
        ("R_fixedL", dict(R=5.15e-3, L_pipe=0.2, use_perc=True, t_end=7.5)),
        ("R_fixedL", dict(R=7.0e-3, L_pipe=0.2, use_perc=True, t_end=8.0)),
        ("R_fixedL", dict(R=10.0e-3, L_pipe=0.2, use_perc=True, t_end=8.0)),
        ("R_fixedL", dict(R=17.0e-3, L_pipe=0.2, use_perc=True, t_end=8.0)),
        ("R_fixedLnd", dict(R=3.0e-3, L_pipe=38.835 * 3.0e-3, use_perc=True, Lw_R=24.0, Nx=72, t_end=5.5)),
        ("R_fixedLnd", dict(R=5.15e-3, L_pipe=38.835 * 5.15e-3, use_perc=True, t_end=7.5)),
        ("R_fixedLnd", dict(R=7.0e-3, L_pipe=38.835 * 7.0e-3, use_perc=True, t_end=8.0)),
        ("R_fixedLnd", dict(R=10.0e-3, L_pipe=38.835 * 10.0e-3, use_perc=True, t_end=8.0)),
        ("R_fixedLnd", dict(R=17.0e-3, L_pipe=38.835 * 17.0e-3, use_perc=True, t_end=8.0)),
        ("R_noperc_fixedL", dict(R=3.0e-3, L_pipe=0.2, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedL", dict(R=5.15e-3, L_pipe=0.2, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedL", dict(R=7.0e-3, L_pipe=0.2, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedL", dict(R=10.0e-3, L_pipe=0.2, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedL", dict(R=17.0e-3, L_pipe=0.2, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedLnd", dict(R=3.0e-3, L_pipe=38.835 * 3.0e-3, use_perc=False, t_end=10.0)),
        ("R_noperc_fixedLnd", dict(R=5.15e-3, L_pipe=38.835 * 5.15e-3, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedLnd", dict(R=7.0e-3, L_pipe=38.835 * 7.0e-3, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedLnd", dict(R=10.0e-3, L_pipe=38.835 * 10.0e-3, use_perc=False, t_end=14.0)),
        ("R_noperc_fixedLnd", dict(R=17.0e-3, L_pipe=38.835 * 17.0e-3, use_perc=False, t_end=14.0)),
    ]
    for group, ov in cases:
        kw = dict(tw_bar_ratio=2.0, phi_b=0.405, R=5.15e-3, L_pipe=0.2,
                  Nx=48, Nr=10, Lw_R=16.0, t_end=8.0, dt_max=0.04,
                  g0=0.5, gf=0.5, kap_mult=100.0, use_perc=True, eps_mu=1e-2, xi_f=0.0, ms1=0.42)
        kw.update(ov)
        r = m.run_1p5d(**kw, verbose=False)
        sens_rows.append(dict(
            group=group, tw_bar=kw["tw_bar_ratio"], phi_b=kw["phi_b"], R_mm=round(kw["R"] * 1e3, 2),
            L_m=round(kw["L_pipe"], 4), km=kw["kap_mult"], perc=int(kw["use_perc"]),
            g0=kw["g0"], gf=kw["gf"], ms1=kw["ms1"], xi_f=kw["xi_f"],
            Lw_R=kw["Lw_R"], Nx=kw["Nx"], Nr=kw["Nr"],
            **measure_run(r, kw["Lw_R"], kw["tw_bar_ratio"], kw["phi_b"], kw["R"]),
        ))
    with open(os.path.join(HERE, "sensitivity_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()))
        w.writeheader(); w.writerows(sens_rows)
    print(f"Done: convergence_table.csv ({len(conv_rows)}), sensitivity_table.csv ({len(sens_rows)}) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
