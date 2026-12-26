"""
Full convergence, domain-independence, and constitutive-sensitivity suite for PC-007924.
Writes convergence_table.csv and sensitivity_table.csv next to this script.
"""
import csv, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_soliton as m

def measure_run(res, Lw_R, t_win_frac=0.45):
    h = res["hist"]
    x, r, tw, psi, phi, f_st, d, p = res["x"], res["r"], res["tw"], res["psi"], res["phi"], res["f_st"], res["d"], res["params"]
    dx = x[1] - x[0]; dr = r[1] - r[0]
    t, xc, u, twm, w50, w10, wf, dsh, gdw, uwu, pmin, pmax = (
        h[:, 0], h[:, 1], h[:, 3], h[:, 4], h[:, 5], h[:, 6], h[:, 7], h[:, 8], h[:, 9], h[:, 10], h[:, 11], h[:, 12]
    )
    mk = (t >= 3.0) & (xc > -Lw_R + 5.0) & (xc < -2.5)
    if mk.sum() < 5:
        mk = (t >= t_win_frac * t[-1]) & (xc > -Lw_R + 3.0)
    if mk.sum() < 3:
        mk = np.ones(len(t), dtype=bool)
    c = float(-np.polyfit(t[mk], xc[mk], 1)[0]) if mk.sum() >= 3 else np.nan
    um = float(u[mk].mean())
    ix = np.argmax(tw)
    d_phi = float(np.max(np.sum(phi[np.abs(x - x[ix]) < 2.5, :] < (phi[0, 0] - 0.005), axis=1) * dr)) if np.any(np.abs(x - x[ix]) < 2.5) else 0.0
    tw_ex = np.maximum(tw - 1.0, 0.0)
    int_ex = np.cumsum(tw_ex) * dx
    l_drop80 = float(np.interp(0.90, int_ex / int_ex[-1], x) - np.interp(0.10, int_ex / int_ex[-1], x)) if int_ex[-1] > 0 else 0.0
    return dict(
        t_lo=round(float(t[mk][0]), 2), t_hi=round(float(t[mk][-1]), 2),
        n_steps=len(h), u=round(um, 4), c=round(c, 4), c_over_u=round(c / max(um, 1e-6), 3),
        tw_max=round(float(twm[mk].mean()), 2), w50=round(float(w50[mk].mean()), 3),
        w50_drift=round(float(w50[mk][-1] - w50[mk][0]), 3), w10=round(float(w10[mk].mean()), 3),
        wf=round(float(wf[mk].mean()), 3), l_drop80=round(l_drop80, 3),
        d_sh=round(float(dsh[mk].mean()), 3), d_phi=round(d_phi, 3),
        gdw=round(float(gdw[mk].mean()), 3), Uw_over_U=round(float(uwu[mk].mean()), 3),
        phi_min=round(float(pmin[mk].mean()), 4), phi_max=round(float(pmax[mk].mean()), 4),
        psi_max=round(float(psi.max()), 2), C_D=float(f"{p['C_D']:.4e}"),
        L_nd_CD=round(float(p["L_nd"] * p["C_D"]), 5),
        e_p=float(f"{d['e_p']:.2e}"), e_t=float(f"{d['e_t']:.2e}"), e_u=float(f"{d['e_u']:.2e}")
    )

def main():
    t0 = time.time()
    conv_rows = []
    base = dict(tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5, use_perc=True, eps_mu=1e-2, dt_max=0.04, Lw_R=16.0, t_end=7.5)
    for Nx, Nr in [(32, 8), (48, 10), (64, 14), (96, 18), (128, 22)]:
        r = m.run_1p5d(**dict(base, Nx=Nx, Nr=Nr), verbose=False)
        conv_rows.append(dict(study="mesh_perc", Nx=Nx, Nr=Nr, dt_max=base["dt_max"], eps_mu=base["eps_mu"], Lw_R=base["Lw_R"], **measure_run(r, base["Lw_R"])))
    base_np = dict(tw_bar_ratio=1.3, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5, use_perc=False, eps_mu=1e-2, dt_max=0.04, Lw_R=16.0, t_end=13.0)
    for Nx, Nr in [(32, 8), (48, 10), (64, 14), (96, 18)]:
        r = m.run_1p5d(**dict(base_np, Nx=Nx, Nr=Nr), verbose=False)
        conv_rows.append(dict(study="mesh_noperc", Nx=Nx, Nr=Nr, dt_max=base_np["dt_max"], eps_mu=base_np["eps_mu"], Lw_R=base_np["Lw_R"], **measure_run(r, base_np["Lw_R"])))
    for dt_m in [0.08, 0.04, 0.02, 0.01]:
        r = m.run_1p5d(**dict(base, Nx=48, Nr=10, dt_max=dt_m), verbose=False)
        conv_rows.append(dict(study="dt_perc", Nx=48, Nr=10, dt_max=dt_m, eps_mu=base["eps_mu"], Lw_R=base["Lw_R"], **measure_run(r, base["Lw_R"])))
    for em in [2e-2, 1e-2, 5e-3, 2.5e-3]:
        r = m.run_1p5d(**dict(base, Nx=64, Nr=14, eps_mu=em), verbose=False)
        conv_rows.append(dict(study="eps_mu_perc", Nx=64, Nr=14, dt_max=base["dt_max"], eps_mu=em, Lw_R=base["Lw_R"], **measure_run(r, base["Lw_R"])))
    for lw in [12.0, 16.0, 24.0, 32.0]:
        nx = int(round(lw * 3))
        r = m.run_1p5d(**dict(base, Nx=nx, Nr=10, Lw_R=lw), verbose=False)
        conv_rows.append(dict(study="domain_perc", Nx=nx, Nr=10, dt_max=base["dt_max"], eps_mu=base["eps_mu"], Lw_R=lw, **measure_run(r, lw)))
    with open(os.path.join(HERE, "convergence_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader(); w.writerows(conv_rows)

    sens_rows = []
    cases = [
        ("tw_perc", dict(tw_bar_ratio=1.05, use_perc=True, t_end=13.0)),
        ("tw_perc", dict(tw_bar_ratio=1.30, use_perc=True, t_end=10.5)),
        ("tw_perc", dict(tw_bar_ratio=1.60, use_perc=True, t_end=9.0)),
        ("tw_perc", dict(tw_bar_ratio=2.00, use_perc=True, t_end=7.5)),
        ("tw_perc", dict(tw_bar_ratio=2.90, use_perc=True, t_end=6.0)),
        ("tw_noperc", dict(tw_bar_ratio=1.05, use_perc=False, t_end=16.0)),
        ("tw_noperc", dict(tw_bar_ratio=1.30, use_perc=False, t_end=15.0)),
        ("tw_noperc", dict(tw_bar_ratio=2.00, use_perc=False, t_end=14.0)),
        ("tw_noperc", dict(tw_bar_ratio=2.90, use_perc=False, t_end=14.0)),
        ("g0_perc", dict(g0=0.25, use_perc=True, t_end=8.0)),
        ("g0_perc", dict(g0=0.50, use_perc=True, t_end=7.5)),
        ("g0_perc", dict(g0=1.00, use_perc=True, t_end=7.0)),
        ("gf_perc", dict(gf=0.25, use_perc=True, t_end=6.0)),
        ("gf_perc", dict(gf=0.50, use_perc=True, t_end=7.5)),
        ("gf_perc", dict(gf=0.80, use_perc=True, t_end=9.0)),
        ("gf_perc", dict(gf=1.00, use_perc=True, t_end=10.0)),
        ("mus1_perc", dict(ms1=0.35, use_perc=True, t_end=7.5)),
        ("mus1_perc", dict(ms1=0.42, use_perc=True, t_end=7.5)),
        ("mus1_perc", dict(ms1=0.50, use_perc=True, t_end=7.5)),
        ("L_perc", dict(L_pipe=0.06, use_perc=True, t_end=12.0)),
        ("L_perc", dict(L_pipe=0.10, use_perc=True, t_end=10.0)),
        ("L_perc", dict(L_pipe=0.20, use_perc=True, t_end=7.5)),
        ("L_perc", dict(L_pipe=0.40, use_perc=True, t_end=6.0)),
        ("L_perc", dict(L_pipe=0.60, use_perc=True, t_end=5.0)),
        ("phi_perc", dict(phi_b=0.390, use_perc=True, t_end=13.0)),
        ("phi_perc", dict(phi_b=0.405, use_perc=True, t_end=7.5)),
        ("phi_perc", dict(phi_b=0.415, use_perc=True, t_end=7.5)),
        ("km_noperc", dict(kap_mult=30.0, use_perc=False, t_end=18.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=60.0, use_perc=False, t_end=15.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=100.0, use_perc=False, t_end=14.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("km_noperc", dict(kap_mult=300.0, use_perc=False, t_end=12.0, Nx=64, Nr=12, Lw_R=16.0)),
        ("R_fixedL", dict(R=3.0e-3, L_pipe=0.2, use_perc=True, t_end=5.0)),
        ("R_fixedL", dict(R=5.15e-3, L_pipe=0.2, use_perc=True, t_end=7.5)),
        ("R_fixedLnd", dict(R=3.0e-3, L_pipe=38.835 * 3.0e-3, use_perc=True, t_end=6.0)),
        ("R_fixedLnd", dict(R=5.15e-3, L_pipe=38.835 * 5.15e-3, use_perc=True, t_end=7.5)),
        ("xif_perc", dict(xi_f=0.05, use_perc=True, t_end=7.5)),
        ("xif_perc", dict(xi_f=0.10, use_perc=True, t_end=7.5)),
    ]
    for group, ov in cases:
        kw = dict(tw_bar_ratio=2.0, phi_b=0.405, R=5.15e-3, L_pipe=0.2,
                  Nx=48, Nr=10, Lw_R=16.0, t_end=8.0, dt_max=0.04,
                  g0=0.5, gf=0.5, kap_mult=100.0, use_perc=True, eps_mu=1e-2, xi_f=0.0, ms1=0.42)
        kw.update(ov)
        r = m.run_1p5d(**kw, verbose=False)
        sens_rows.append(dict(group=group, tw_bar=kw["tw_bar_ratio"], phi_b=kw["phi_b"], R_mm=round(kw["R"] * 1e3, 2),
                              L_m=round(kw["L_pipe"], 4), km=kw["kap_mult"], perc=int(kw["use_perc"]),
                              g0=kw["g0"], gf=kw["gf"], ms1=kw["ms1"], xi_f=kw["xi_f"], Nx=kw["Nx"], Nr=kw["Nr"],
                              **measure_run(r, kw["Lw_R"])))
    with open(os.path.join(HERE, "sensitivity_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()))
        w.writeheader(); w.writerows(sens_rows)
    print(f"Done: convergence_table.csv ({len(conv_rows)}), sensitivity_table.csv ({len(sens_rows)}) in {time.time() - t0:.1f}s")

if __name__ == "__main__":
    main()
