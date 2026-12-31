#!/usr/bin/env python3
"""Quantitative DNS validation & high-Re asymptotic analysis for PC-001631.

Datasets (all in ./data/):
- Torroja high-Re ZPG TBL DNS (Sillero, Jimenez & Moser 2013, Phys. Fluids 25, 105102):
  Re_theta = 4000, 4500, 5000, 5500, 6000, 6500 + tbl.xdata (15,361 streamwise stations).
- Torroja low-Re ZPG TBL DNS (Simens et al. 2009 / Jimenez et al. 2010):
  Re_theta = 1100, 1551, 1968.
- KTH ZPG TBL DNS (Schlatter & Orlu 2010, J. Fluid Mech. 659, 116-126):
  Re_theta = 2540, 3030, 3630, 4060.
- Torroja channel DNS for apples-to-apples closure comparison:
  Re_tau = 2003 (Hoyas & Jimenez 2006), Re_tau = 4179 (Lozano-Duran & Jimenez 2014).

Outputs written to ./outputs/:
- summary.json (all numbers, tables, error bars, sensitivity checks)
- tbl_xdata_convergence.csv
- momentum_budget_residuals.csv
- zpg_vs_channel_closures.csv
- high_re_asymptotics.csv
- zpg_nonparallel_summary.png
"""
import csv
import json
import re
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
DATA = HERE / "data"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def parse_torroja_tbl(path: Path):
    meta = {}
    cols = None
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("%"):
                for m in re.finditer(
                    r"(u_\{tau\}|Re_\{theta\}|Re_\{tau\}|delta_99|delta\^\*|theta)\s*=\s*([0-9.eE+-]+)",
                    line,
                ):
                    meta[m.group(1)] = float(m.group(2))
                if "y/d99" in line and "y+" in line:
                    cols = line.lstrip("%").split()
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    arr = np.array(rows)
    return meta, {c: arr[:, i] for i, c in enumerate(cols)}


def parse_kth_tbl(path: Path):
    meta = {}
    cols = None
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("%"):
                for m in re.finditer(
                    r"(Re_\{\\theta\}|Re_\{\\delta\^\*\}|Re_\{\\tau\}|H_\{12\}|c_f)\s*=\s*([0-9.eE+-]+)",
                    line,
                ):
                    meta[m.group(1)] = float(m.group(2))
                if "y/\\delta_{99}" in line and "y+" in line:
                    cols = line.lstrip("%").split()
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    arr = np.array(rows)
    return meta, {c: arr[:, i] for i, c in enumerate(cols)}


def parse_torroja_channel(path: Path):
    Re_tau = None
    cols = None
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("%"):
                m = re.search(r"Re_\{\\tau\}\s*=\s*([0-9.eE+-]+)", line)
                if m:
                    Re_tau = float(m.group(1))
                if "y/h" in line and "y+" in line:
                    cols = line.lstrip("%").split()
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    arr = np.array(rows)
    return {"Re_tau": Re_tau}, {c: arr[:, i] for i, c in enumerate(cols)}


def load_tbl_xdata():
    arr = np.loadtxt(DATA / "tbl.xdata", comments="%")
    return {
        "x": arr[:, 0],
        "ut": arr[:, 1],
        "Uinf": arr[:, 2],
        "Re_theta": arr[:, 3],
        "Re_tau": arr[:, 4],
        "Cf": arr[:, 5],
        "H": arr[:, 6],
        "nu": 1.0 / 3500.0,
    }


def smooth_deriv(x, y, x0, half_win, deg=1):
    idx = int(np.argmin(np.abs(x - x0)))
    i0 = max(0, idx - half_win)
    i1 = min(len(x), idx + half_win + 1)
    xs = x[i0:i1] - x[idx]
    p = np.polyfit(xs, y[i0:i1], deg)
    # value and first derivative at xs = 0
    return float(p[-1]), float(p[-2])


def calc_cn_from_prof(meta, d):
    y_phys = d["y/d99"] * meta["delta_99"]
    Uinf = d["umed"][-1]
    Delta_s = meta["delta^*"] * Uinf
    return float(np.trapezoid(d["urms"] ** 2 - d["vrms"] ** 2, y_phys) / Delta_s)


def section_1_xdata_convergence(xd, profs_hi, kap=0.384):
    """Streamwise derivative convergence table using 9-sig-fig tbl.xdata."""
    x, ut, Uinf, Ret, Retau, Cf, H, nu = (
        xd["x"],
        xd["ut"],
        xd["Uinf"],
        xd["Re_theta"],
        xd["Re_tau"],
        xd["Cf"],
        xd["H"],
        xd["nu"],
    )
    d99 = Retau * nu / ut
    th = Ret * nu / Uinf
    ds = H * th
    Uinf_p = Uinf / ut
    Delta_s = ds * Uinf_p

    rows = []
    exact_x = {}
    print("=== SECTION 1: tbl.xdata STREAMWISE DERIVATIVES & CONVERGENCE ===")
    for R0 in [4000, 4500, 5000, 5500, 6000, 6500]:
        i = int(np.argmin(np.abs(Ret - R0)))
        exact_x[R0] = float(x[i])
        cn = calc_cn_from_prof(*profs_hi[R0])
        for hw, deg in [(200, 1), (400, 1), (800, 1), (1200, 1), (800, 2)]:
            ut_v, ut_p = smooth_deriv(x, ut, x[i], hw, deg)
            _, d99_p = smooth_deriv(x, d99, x[i], hw, deg)
            _, Ds_p = smooth_deriv(x, Delta_s, x[i], hw, deg)
            _, th_p = smooth_deriv(x, th, x[i], hw, deg)
            _, Ui_p = smooth_deriv(x, Uinf, x[i], hw, deg)
            # Re_theta exact window check
            _, R_lo = smooth_deriv(x, Ret, x[max(0, i - hw)], 5, 1)
            I1 = float(Delta_s[i] / d99[i])
            G = float((1.0 - 1.0 / H[i]) * Uinf_p[i])
            eps = float(1.0 / Uinf_p[i])
            # Exact advection parameter beta_inf = -(d99 * ut'/ut) * Uinf+^2
            beta_inf_xd = float(-d99[i] * (ut_p / ut_v) * Uinf_p[i] ** 2)
            A0 = kap * (1.0 - G * eps) + G * eps**2
            A_cn = kap - (G + cn) * eps * (kap - eps)
            beta_inf_asym0 = 1.0 / (I1 * A0)
            beta_inf_asym_cn = 1.0 / (I1 * A_cn)
            beta_pg = float((d99[i] / ut_v**2) * Uinf[i] * Ui_p)  # -d99/tau_w dPe/dx
            Ds_p_asym0 = eps * (kap + eps) / A0
            Ds_p_asym_cn = eps * (kap + eps) / A_cn
            rows.append(
                dict(
                    Re_theta=R0,
                    x=float(x[i]),
                    dx_half=float(x[min(len(x) - 1, i + hw)] - x[i]),
                    half_win=hw,
                    poly_deg=deg,
                    Re_tau=float(Retau[i]),
                    Uinf_plus=float(Uinf_p[i]),
                    I1=I1,
                    G=G,
                    cn=cn,
                    dth_dx_over_halfCf=float(th_p / (Cf[i] / 2.0)),
                    beta_PG=beta_pg,
                    dDelta_s_dx=Ds_p,
                    dDelta_s_dx_asym0=Ds_p_asym0,
                    dDelta_s_dx_asym_cn=Ds_p_asym_cn,
                    d99_dx=d99_p,
                    beta_inf_xdata=beta_inf_xd,
                    beta_inf_asym0=beta_inf_asym0,
                    beta_inf_asym_cn=beta_inf_asym_cn,
                    beta_inf_leading=1.0 / (kap * I1),
                )
            )
            if hw == 800 and deg == 1:
                print(
                    f"Re_th={R0} (hw={hw},d=1) Re_tau={Retau[i]:6.1f} I1={I1:.3f} G={G:.3f} cn={cn:.3f} | "
                    f"dth/(Cf/2)={th_p/(Cf[i]/2):.4f} bPG={beta_pg:+.4f} | "
                    f"Ds'={Ds_p:.5f} (asym0={Ds_p_asym0:.5f}, +cn={Ds_p_asym_cn:.5f}) | "
                    f"b_inf={beta_inf_xd:.4f} (asym0={beta_inf_asym0:.4f}, +cn={beta_inf_asym_cn:.4f}, lead={1/(kap*I1):.4f})"
                )

    with open(OUT / "tbl_xdata_convergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Report hw sensitivity spread at Re_theta = 5500, 6000
    print("  [hw/deg sensitivity at Re_theta=5500 and 6000]:")
    for R0 in [5500, 6000]:
        sub = [r for r in rows if r["Re_theta"] == R0]
        vals = [r["beta_inf_xdata"] for r in sub]
        print(f"    Re_th={R0}: beta_inf_xdata in [{min(vals):.4f}, {max(vals):.4f}] (dth/(Cf/2) in [{min(r['dth_dx_over_halfCf'] for r in sub):.4f}, {max(r['dth_dx_over_halfCf'] for r in sub):.4f}])")
    return rows, exact_x


def section_2_momentum_budgets(xd, profs_hi, exact_x, kap=0.384):
    """Exact RANS x-momentum budget and stress integral across Re_theta=4500..6000."""
    print("\n=== SECTION 2: EXACT RANS MOMENTUM BUDGET & ASYMPTOTIC STRESS (TORROJA) ===")
    nu = xd["nu"]
    x, ut_arr, Uinf_arr, Ret_arr, Retau_arr = xd["x"], xd["ut"], xd["Uinf"], xd["Re_theta"], xd["Re_tau"]
    rows = []
    # Also compute universal buffer deficit J_buf(y+)
    B0_ref = 4.17  # MN23 ZPG log-law intercept with kappa=0.384
    jbuf_info = {}

    for r0, rm, rp in [(4500, 4000, 5000), (5000, 4500, 5500), (5500, 5000, 6000), (6000, 5500, 6500)]:
        mm, dm = profs_hi[rm]
        m0, d0 = profs_hi[r0]
        mp, dp = profs_hi[rp]
        # High-precision ut, Uinf, Re_tau from tbl.xdata (interpolated at exact profile Re_theta)
        ut0 = float(np.interp(m0["Re_{theta}"], Ret_arr, ut_arr))
        utm = float(np.interp(mm["Re_{theta}"], Ret_arr, ut_arr))
        utp_v = float(np.interp(mp["Re_{theta}"], Ret_arr, ut_arr))
        Re_tau0 = float(np.interp(m0["Re_{theta}"], Ret_arr, Retau_arr))
        d99_0 = float(Re_tau0 * nu / ut0)
        dx = exact_x[rp] - exact_x[rm]
        # Local 9-sig-fig ut'/ut from tbl.xdata (hw=800, deg=1)
        _, ut_prime_xd = smooth_deriv(x, ut_arr, exact_x[r0], 800, 1)
        ut_prime_fd = (utp_v - utm) / dx

        Y = d0["y/d99"]
        yp = d0["y+"]
        y0 = Y * d99_0
        # Physical interpolation of profiles at rm, rp onto y0 (using exact xdata utau!)
        def ip(m, d, key, scale):
            d99_loc = float(np.interp(m["Re_{theta}"], Ret_arr, Retau_arr) * nu / np.interp(m["Re_{theta}"], Ret_arr, ut_arr))
            return np.interp(y0, d["y/d99"] * d99_loc, d[key] * scale)

        Um = ip(mm, dm, "umed", utm)
        Up = ip(mp, dp, "umed", utp_v)
        dUdx_fd = (Up - Um) / dx
        dUdx_cont = -(ut0**2 / nu) * d0["dvmdy"]
        uu_m = ip(mm, dm, "urms", utm) ** 2
        uu_p = ip(mp, dp, "urms", utp_v) ** 2
        pm_m = ip(mm, dm, "pm", utm**2)
        pm_p = ip(mp, dp, "pm", utp_v**2)
        d_uu_dx = (uu_p - uu_m) / dx
        d_p_dx = (pm_p - pm_m) / dx

        U0 = d0["umed"] * ut0
        V0 = d0["vmed"] * ut0
        dUdy0 = d0["dumdy"] * ut0**2 / nu
        fac = d99_0 / ut0**2

        adv_fd = fac * (U0 * dUdx_fd + V0 * dUdy0)
        adv_cont = fac * (U0 * dUdx_cont + V0 * dUdy0)
        adv_wlaw_xd = (d99_0 * ut_prime_xd / ut0) * (d0["umed"] ** 2)
        p_uu_term = fac * (d_p_dx + d_uu_dx)

        # Quadrature check: trapezoid vs Simpson on cumulative integrals
        int_adv_fd = cumulative_trapezoid(adv_fd, Y, initial=0.0)
        int_adv_cont = cumulative_trapezoid(adv_cont, Y, initial=0.0)
        int_wlaw = cumulative_trapezoid(adv_wlaw_xd, Y, initial=0.0)
        int_uu = cumulative_trapezoid(fac * d_uu_dx, Y, initial=0.0)
        int_p = cumulative_trapezoid(fac * d_p_dx, Y, initial=0.0)
        tau = d0["dumdy"] - d0["uv"]

        # Exact asymptotic parameters
        Uinf_p = float(d0["umed"][-1])
        eps = 1.0 / Uinf_p
        I1 = float((m0["delta^*"] / m0["delta_99"]) * Uinf_p)
        G = float((1.0 - m0["theta"] / m0["delta^*"]) * Uinf_p)
        cn = calc_cn_from_prof(m0, d0)
        A0 = kap * (1.0 - G * eps) + G * eps**2
        A_cn = kap - (G + cn) * eps * (kap - eps)
        u_r = d0["umed"] / Uinf_p
        # Asymptotic stress (leading + A0 + A_cn + normal-stress A1=1.26)
        A1_townsend = 1.26
        asym_loc_0 = -(1.0 / (I1 * A0)) * u_r**2
        asym_loc_cn = -(1.0 / (I1 * A_cn)) * u_r**2
        asym_int_0 = 1.0 - (Y / (I1 * A0)) * (u_r**2 - 2 * eps / kap * u_r + 2 * (eps / kap) ** 2)
        asym_int_cn = 1.0 - (Y / (I1 * A_cn)) * (u_r**2 - 2 * eps / kap * u_r + 2 * (eps / kap) ** 2)
        # Also pure-log U_log = ln(yp)/kap + B0_ref
        u_r_log = np.where(yp > 1, (np.log(np.maximum(yp, 1e-12)) / kap + B0_ref) / Uinf_p, 0.0)
        asym_int_log_cn = 1.0 - (Y / (I1 * A_cn)) * (u_r_log**2 - 2 * eps / kap * u_r_log + 2 * (eps / kap) ** 2)
        asym_int_full = asym_int_cn + (A1_townsend / I1) * eps * Y

        # Buffer deficit J_buf(y^+) = int_0^{y+} (U^+^2 - U_log^+^2) ds
        mask_buf = yp > 0
        integrand_buf = np.zeros_like(yp)
        Ulog = np.zeros_like(yp)
        Ulog[mask_buf] = np.log(yp[mask_buf]) / kap + B0_ref
        integrand_buf[mask_buf] = d0["umed"][mask_buf] ** 2 - Ulog[mask_buf] ** 2
        J_buf = cumulative_trapezoid(integrand_buf, yp, initial=0.0)
        i100 = int(np.argmin(np.abs(yp - 100.0)))
        i200 = int(np.argmin(np.abs(yp - 200.0)))
        jbuf_info[str(r0)] = {
            "J_buf_at_yp100": float(J_buf[i100]),
            "J_buf_at_yp200": float(J_buf[i200]),
            "stress_shift_yp100": float(-J_buf[i100] / (I1 * A_cn * Re_tau0 * Uinf_p**2)),
            "stress_shift_yp200": float(-J_buf[i200] / (I1 * A_cn * Re_tau0 * Uinf_p**2)),
        }

        # Quadrature convergence check (trapz vs Simpson at Y ~ 0.15)
        i15 = int(np.argmin(np.abs(Y - 0.15)))
        simp_15 = float(simpson(adv_fd[: i15 + 1], x=Y[: i15 + 1]))
        quad_diff = abs(simp_15 - int_adv_fd[i15])

        print(
            f"\nRe_th={r0} (Re_tau={Re_tau0:.1f}, quad_diff@0.15={quad_diff:.2e}, "
            f"b_inf_xd={-d99_0*ut_prime_xd/ut0*Uinf_p**2:.4f}, b_inf_fd3={-d99_0*ut_prime_fd/ut0*Uinf_p**2:.4f}, "
            f"1/(I1*A0)={1/(I1*A0):.4f}, 1/(I1*Acn)={1/(I1*A_cn):.4f}):"
        )
        print(
            f"  {'Y':>6} {'y+':>6} {'tau':>8} {'1+adv_f':>8} {'+p+uu':>8} {'res_f':>8} "
            f"{'1+wlaw':>8} {'asym_0':>8} {'asym_cn':>8} {'+A1':>8} {'adv_f':>8} {'wlaw':>8} {'a_cn':>8} {'int_uu':>7} {'int_p':>7}"
        )
        for Y0 in [0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50]:
            i = int(np.argmin(np.abs(Y - Y0)))
            tf = 1.0 + int_adv_fd[i] + int_p[i] + int_uu[i]
            tc = 1.0 + int_adv_cont[i] + int_p[i] + int_uu[i]
            print(
                f"  {Y[i]:6.4f} {yp[i]:6.1f} {tau[i]:8.5f} {1+int_adv_fd[i]:8.5f} {tf:8.5f} {tau[i]-tf:+8.5f} "
                f"{1+int_wlaw[i]:8.5f} {asym_int_0[i]:8.5f} {asym_int_cn[i]:8.5f} {asym_int_full[i]:8.5f} "
                f"{adv_fd[i]:+8.4f} {adv_wlaw_xd[i]:+8.4f} {asym_loc_cn[i]:+8.4f} {int_uu[i]:+7.4f} {int_p[i]:+7.4f}"
            )
            rows.append(
                dict(
                    Re_theta=r0,
                    Re_tau=Re_tau0,
                    Y=float(Y[i]),
                    yp=float(yp[i]),
                    tau_dns=float(tau[i]),
                    tau_adv_fd=float(1.0 + int_adv_fd[i]),
                    tau_adv_cont=float(1.0 + int_adv_cont[i]),
                    tau_full_fd=float(tf),
                    tau_full_cont=float(tc),
                    res_fd=float(tau[i] - tf),
                    res_cont=float(tau[i] - tc),
                    tau_walllaw=float(1.0 + int_wlaw[i]),
                    tau_asym_0=float(asym_int_0[i]),
                    tau_asym_cn=float(asym_int_cn[i]),
                    tau_asym_log_cn=float(asym_int_log_cn[i]),
                    tau_asym_full=float(asym_int_full[i]),
                    adv_fd=float(adv_fd[i]),
                    adv_cont=float(adv_cont[i]),
                    adv_walllaw=float(adv_wlaw_xd[i]),
                    adv_asym_0=float(asym_loc_0[i]),
                    adv_asym_cn=float(asym_loc_cn[i]),
                    int_uu=float(int_uu[i]),
                    int_p=float(int_p[i]),
                    A1_eps_Y_over_I1=float((A1_townsend / I1) * eps * Y[i]),
                    Xi_dns=float(yp[i] * d0["dumdy"][i]),
                    quad_diff_Y015=quad_diff,
                )
            )
        # Note also MN23/Coles wake feedback test on local advection at Re_th=6000!
        if r0 == 6000:
            print("  [Check wake feedback at Re_th=6000: adv_fd - adv_walllaw vs -Y*(Xi - 1/kap)/(I1*(1-(G+1/kap)*eps))]")
            denom_w = I1 * (1.0 - (G + 1.0 / kap) * eps)
            for Y0 in [0.05, 0.10, 0.15, 0.20, 0.30]:
                i = int(np.argmin(np.abs(Y - Y0)))
                xi_exc = max(0.0, yp[i] * d0["dumdy"][i] - 1.0 / kap)
                pred_wk = -xi_exc / denom_w
                # Wait: exact wake term in d(tau)/dY is -Dp/eps / I1 * (Y * W'(Y)), and Y W'(Y) = Xi - 1/kap!
                print(f"    Y={Y[i]:.4f}: adv_fd-wlaw={adv_fd[i]-adv_wlaw_xd[i]:+.4f}, -(Xi-1/kap)/[I1(1-(G+1/k)eps)]={pred_wk:+.4f}, Xi={yp[i]*d0['dumdy'][i]:.4f}")

    # Direct wall-normal check of viscous sublayer non-parallelism in Re_theta=6500
    m65, d65 = profs_hi[6500]
    i_sub = np.argmin(np.abs(d65["y+"] - 2.0))
    lam_np = -1.0 / (
        (m65["delta^*"] / m65["delta_99"] * d65["umed"][-1])
        * (kap * (1.0 - (1 - m65["theta"] / m65["delta^*"]) * d65["umed"][-1] / d65["umed"][-1]))
        * m65["Re_{tau}"]
        * d65["umed"][-1] ** 2
    )
    print(f"\n  Viscous-sublayer non-parallel coefficient nu*ut'/ut^2 at Re_th=6500 ~ {lam_np:.3e} (compare channel -1/Re_tau = {-1/m65['Re_{tau}']:.3e}, ratio = {lam_np/(-1/m65['Re_{tau}']):.4e}!)")

    with open(OUT / "momentum_budget_residuals.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows, jbuf_info


def section_3_all_13_zpg_profiles(profs_lo, profs_kth, profs_hi, kap=0.384):
    """Cross-code (Torroja vs KTH) & Re_tau scaling of tau^+, beta_eff, I1, G, C0, B0."""
    print("\n=== SECTION 3: CROSS-CODE ZPG TBL VALIDATION (13 PROFILES, Re_tau=446..1989) ===")
    summary = []
    entries = (
        [("Torroja-low", r, profs_lo[r], False) for r in [1100, 1551, 1968]]
        + [("KTH", r, profs_kth[r], True) for r in [2540, 3030, 3630, 4060]]
        + [("Torroja-hi", r, profs_hi[r], False) for r in [4000, 4500, 5000, 5500, 6000, 6500]]
    )
    for src, r, (m, d), is_kth in entries:
        if is_kth:
            Y, yp, U, dUdy, uv = d["y/\\delta_{99}"], d["y+"], d["U+"], d["dU+/dy+"], d["uv+"]
            Re_tau = m["Re_{\\tau}"]
            Uinf_p = float(U[-1])
            H = m["H_{12}"]
            I1 = float(m["Re_{\\delta^*}"] / Re_tau)
            # KTH uv+ sign check
            if np.min(uv) < 0:
                tau = dUdy - uv
            else:
                tau = dUdy + uv
            uu_vv = d["urms+"] ** 2 - d["vrms+"] ** 2
        else:
            Y, yp, U, dUdy, uv = d["y/d99"], d["y+"], d["umed"], d["dumdy"], d["uv"]
            Re_tau = m["Re_{tau}"]
            Uinf_p = float(U[-1])
            H = m["delta^*"] / m["theta"]
            I1 = float((m["delta^*"] / m["delta_99"]) * Uinf_p)
            tau = dUdy - uv
            uu_vv = d["urms"] ** 2 - d["vrms"] ** 2
        eps = 1.0 / Uinf_p
        G = float((1.0 - 1.0 / H) * Uinf_p)
        cn = float(np.trapezoid(uu_vv, Y) / I1)
        A_cn = kap - (G + cn) * eps * (kap - eps)
        A0 = kap * (1.0 - G * eps) + G * eps**2
        i05, i10, i15 = [int(np.argmin(np.abs(Y - Y0))) for Y0 in [0.05, 0.10, 0.15]]
        def asym_tau(idx):
            u_r = U[idx] / Uinf_p
            return float(1.0 - (Y[idx] / (I1 * A_cn)) * (u_r**2 - 2 * eps / kap * u_r + 2 * (eps / kap) ** 2))
        # Check residual of 1 - tau vs 1 - asym_tau at Y=0.10, 0.15
        rec = dict(
            source=src,
            Re_theta=r,
            Re_tau=float(Re_tau),
            Uinf_plus=Uinf_p,
            I1=I1,
            G=G,
            cn=cn,
            C0=float(Uinf_p - np.log(Re_tau) / kap),
            B_at_Y010=float(U[i10] - np.log(yp[i10]) / kap),
            Pi_eff_from_I1=float(kap * I1 - 1.0),
            beta_inf_asym_cn=float(1.0 / (I1 * A_cn)),
            beta_inf_asym_0=float(1.0 / (I1 * A0)),
            beta_inf_leading=float(1.0 / (kap * I1)),
            tau_dns_Y010=float(tau[i10]),
            tau_asym_Y010=asym_tau(i10),
            tau_dns_Y015=float(tau[i15]),
            tau_asym_Y015=asym_tau(i15),
            tau_dns_Y005=float(tau[i05]),
            tau_asym_Y005=asym_tau(i05),
            Xi_Y010=float(yp[i10] * dUdy[i10]),
            Xi_Y015=float(yp[i15] * dUdy[i15]),
            max_err_tau_Y010_015=float(max(abs(tau[i10] - asym_tau(i10)), abs(tau[i15] - asym_tau(i15)))),
        )
        summary.append(rec)
        print(
            f"{src:11s} Ret={r:4d} Re_t={Re_tau:6.1f} I1={I1:.3f} G={G:.3f} cn={cn:.3f} C0={rec['C0']:.3f} | "
            f"Y=.10: tau={tau[i10]:.4f} asym={rec['tau_asym_Y010']:.4f} | "
            f"Y=.15: tau={tau[i15]:.4f} asym={rec['tau_asym_Y015']:.4f} | "
            f"b_inf_cn={rec['beta_inf_asym_cn']:.3f}"
        )
    return summary


def section_4_zpg_vs_channel_closures(profs_hi, profs_kth, chans):
    """Compare tau^+, Xi, nu_T^+/(kap y^+), and l_m/(kap y) between ZPG TBL and Channel DNS!"""
    print("\n=== SECTION 4: ZPG TBL vs CHANNEL CLOSURE COMPARISON (Matched Re_tau ~ 2000 & 4179) ===")
    cases = []
    # ZPG Torroja Re_theta = 6500 (Re_tau = 1989.5)
    m, d = profs_hi[6500]
    cases.append(("ZPG_Torroja_Retau1989", m["Re_{tau}"], d["y/d99"], d["y+"], d["umed"], d["dumdy"], -d["uv"], 0.384))
    # ZPG KTH Re_theta = 4060 (Re_tau = 1271.5)
    m, d = profs_kth[4060]
    cases.append(("ZPG_KTH_Retau1272", m["Re_{\\tau}"], d["y/\\delta_{99}"], d["y+"], d["U+"], d["dU+/dy+"], -d["uv+"], 0.384))
    # Channel Torroja Re_tau = 2003
    m, d = chans[2000]
    cases.append(("Chan_Torroja_Retau2003", m["Re_tau"], d["y/h"], d["y+"], d["U+"], d["-Om_z+"], -d["uv'+"], 0.417))
    # Channel Torroja Re_tau = 4179
    m, d = chans[4200]
    cases.append(("Chan_Torroja_Retau4179", m["Re_tau"], d["y/h"], d["y+"], d["U+"], d["-Om_z+"], -d["uv'+"], 0.417))

    windows = [(0.05, 0.11), (0.05, 0.15), (0.05, 0.20), (0.08, 0.20), (0.15, 0.35), (0.20, 0.45)]
    rows = []
    for name, Retau, Y, yp, U, dUdy, rs, kap_ref in cases:
        # Check sign of Reynolds shear stress rs = <-u'v'>^+ (must be > 0 inside flow)
        if np.median(rs[(Y > 0.05) & (Y < 0.5)]) < 0:
            rs = -rs
        tau = dUdy + rs
        Xi = yp * dUdy
        # Cross-check dUdy using CubicSpline on U(y+)
        cs = CubicSpline(yp, U)
        Xi_sp = yp * cs(yp, 1)
        # Eddy viscosity nu_T^+ / (kap * y^+) = (rs / dUdy) / (kap * y^+) = rs / (kap * Xi)
        nuT_ratio = np.divide(rs, kap_ref * Xi, out=np.full_like(Xi, np.nan), where=Xi > 0)
        # Mixing length l_m / (kap * y) = sqrt(rs) / (kap * Xi)
        lm_ratio = np.divide(np.sqrt(np.maximum(rs, 0.0)), kap_ref * Xi, out=np.full_like(Xi, np.nan), where=(rs > 0) & (Xi > 0))
        # Effective stress slope b_eff = -d(tau)/dY
        print(f"\n{name} (Re_tau={Retau:.1f}, kap_ref={kap_ref}, max|Xi-Xi_spline| on [0.05,0.45] = "
              f"{np.max(np.abs(Xi[(Y>=0.05)&(Y<=0.45)] - Xi_sp[(Y>=0.05)&(Y<=0.45)])):.4f}):")
        for Y0, Y1 in windows:
            mask = (Y >= Y0) & (Y <= Y1)
            if mask.sum() < 5:
                continue
            p_xi = np.polyfit(Y[mask], Xi[mask], 1)
            p_xi_sp = np.polyfit(Y[mask], Xi_sp[mask], 1)
            p_tau = np.polyfit(Y[mask], tau[mask], 1)
            p_nu = np.polyfit(Y[mask], nuT_ratio[mask], 1)
            p_lm = np.polyfit(Y[mask], lm_ratio[mask], 1)
            kap_fit = 1.0 / p_xi[1]
            S0_fit = p_xi[0]
            b_fit = -p_tau[0]
            c_nu = -p_nu[0] / p_nu[1]  # normalized local slope -(d nuT/dY)/nuT(0)
            c_lm = -p_lm[0] / p_lm[1]
            # Check exact relation: S0 = (c_nu - b_fit)/kap_fit approx (at midpoint)
            print(
                f"  [{Y0:.2f},{Y1:.2f}] (n={mask.sum():3d}, y+=[{yp[mask][0]:5.0f},{yp[mask][-1]:5.0f}]): "
                f"kap={kap_fit:.3f} S0={S0_fit:+.3f} (sp:{p_xi_sp[0]:+.3f}) | "
                f"b_tau={b_fit:.3f} | c_nu={c_nu:+.3f} | c_lm={c_lm:+.3f} | S0/b={S0_fit/max(b_fit,1e-9):+.2f}"
            )
            rows.append(
                dict(
                    case=name,
                    Re_tau=float(Retau),
                    kap_ref=kap_ref,
                    Y_min=Y0,
                    Y_max=Y1,
                    n_pts=int(mask.sum()),
                    yp_min=float(yp[mask][0]),
                    yp_max=float(yp[mask][-1]),
                    kap_fit=float(kap_fit),
                    S0_fit=float(S0_fit),
                    S0_spline=float(p_xi_sp[0]),
                    beta_tau_fit=float(b_fit),
                    c_nu_norm=float(c_nu),
                    c_lm_norm=float(c_lm),
                    S0_over_beta_tau=float(S0_fit / b_fit) if b_fit != 0 else np.nan,
                    nuT_ratio_mid=float(np.mean(nuT_ratio[mask])),
                    lm_ratio_mid=float(np.mean(lm_ratio[mask])),
                )
            )
    with open(OUT / "zpg_vs_channel_closures.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows


def section_5_high_re_asymptotics(kap=0.384, B0=4.17, Pi=0.55):
    """Self-consistent Coles composite profile from Re_delta = 10^3 to 10^60.

    Demonstrates:
    1. Exact finite-Re evolution of I1 = Delta*/delta_99, G, C0, delta_99/delta.
    2. Ultra-high-Re degeneracy delta_99/Delta* ~ Re^{-0.01} once 0.01 U_inf^+ > 2*Pi/kap.
    3. Exact S_0_eff(Y, Re_tau) across closures (Luchini C_L=1.20, BVN24 caveat 5.4, ML -1/(2kap))
       at fixed Y = 0.05, 0.10, 0.11 and Kaplun alpha = 1/3, 1/2, 2/3.
    4. Exact conversion between Y = y/delta_99, y/Delta_1.25, y/delta_Coles, and y/Delta*.
    """
    print("\n=== SECTION 5: HIGH-Re ASYMPTOTICS (COLES COMPOSITE, kap=0.384, B0=4.17, Pi=0.55) ===")
    # Standard Coles profile: F0(z) = -ln(z)/kap + (Pi/kap)*(1 + cos(pi*z)) for 0 < z <= 1, 0 for z > 1
    # Check: at z=1, F0(1)=0; as z->0, F0(z) ~ -ln(z)/kap + 2*Pi/kap => C_w = 2*Pi/kap, C0 = B0 + 2*Pi/kap
    # Exact integrals on [0, 1] for Coles profile:
    # int_0^1 (-ln z) dz = 1; int_0^1 (1+cos(pi z)) dz = 1 => int_0^1 F0(z) dz = (1 + Pi)/kap
    Cw = 2.0 * Pi / kap
    C0 = B0 + Cw
    # Numerical integrals for I1_d = int_0^1 F0 dz and I2_d = int_0^1 F0^2 dz (exact analytical too!)
    zz = np.linspace(1e-7, 1.0, 200000)
    F0 = -np.log(zz) / kap + (Pi / kap) * (1.0 + np.cos(np.pi * zz))
    I1_d = float(np.trapezoid(F0, zz))
    I2_d = float(np.trapezoid(F0**2, zz))
    G = I2_d / I1_d
    # Analytical check: int_0^1 F0 = (1+Pi)/kap
    assert abs(I1_d - (1.0 + Pi) / kap) < 1e-4, (I1_d, (1.0 + Pi) / kap)
    print(f"  Coles constants: Cw={Cw:.4f}, C0={C0:.4f}, I1_delta={I1_d:.4f}, I2_delta={I2_d:.4f}, G={G:.4f}")

    # Log10(Re_{tau,delta}) spanning lab/DNS up to formal asymptopia 10^100
    # Note: Re_{tau,delta} = delta * u_tau / nu; Re_delta = delta * U_inf / nu = Re_{tau,delta} * U_inf^+.
    log10_Re_td = [3.0, 3.3, 3.7, 4.0, 4.3, 5.0, 6.0, 8.0, 12.0, 20.0, 40.0, 60.0, 100.0]
    CL_chan_pipe = 1.20  # MN23 Fig. 8(b): dashed line 1.2*beta (channel=1.15, pipe=2.5)
    rows = []
    print(
        f"  {'Re_td':>7} {'Re_t99':>8} {'Uinf+':>6} {'d99/d':>7} {'I1_99':>6} "
        f"{'b_d_inf':>7} {'b99_inf':>7} {'b99_int@.1':>10} {'b99_loc@.1':>10} {'S0_L@.1':>8} {'S0_ML@.1':>8} {'b_a=.5':>7} {'b_a=.5_99':>9}"
    )
    for lR in log10_Re_td:
        lnRe_td = lR * np.log(10.0)
        Uinf_p = lnRe_td / kap + C0
        eps = 1.0 / Uinf_p
        # Solve F0(z99) = 0.01 * Uinf_p exactly!
        target = 0.01 * Uinf_p
        def f_root(z):
            return -np.log(z) / kap + (Pi / kap) * (1.0 + np.cos(np.pi * z)) - target
        # For very large target, lower bracket is ~ exp(-kap * (target - Cw))
        z_lo = np.exp(-kap * (target + 1.0)) if target < 600 else 0.0
        if target > 500:
            # Exact asymptotic solution (cos(pi z) -> 1):
            ln_z99 = -kap * (target - Cw)
            z99 = 0.0
        else:
            z99 = float(brentq(f_root, max(z_lo, 1e-300), 1.0 - 1e-15))
            ln_z99 = float(np.log(z99))
        # I1_99 = Delta* / delta_99 = I1_d / z99
        # Re_tau99 = Re_{tau,delta} * z99; Re_delta = Re_{tau,delta} * Uinf_p
        ln_Ret99 = lnRe_td + ln_z99
        ln_Re_delta = lnRe_td + np.log(Uinf_p)
        if z99 > 0:
            I1_99 = I1_d / z99
            b_d_inf = 1.0 / (I1_d * (kap * (1.0 - G * eps) + G * eps**2))
            b_99_inf = b_d_inf * z99
        else:
            I1_99 = float("inf")
            b_d_inf = 1.0 / (I1_d * (kap * (1.0 - G * eps) + G * eps**2))
            b_99_inf = 0.0
        A_eps = kap * (1.0 - G * eps) + G * eps**2

        # At Y = y / delta_99 = 0.10: z = 0.10 * z99, U^+/Uinf^+ = 1 - eps * F0(z)
        ln_z01 = np.log(0.10) + ln_z99
        u_r_01 = max(0.0, 1.0 - eps * (-ln_z01 / kap + Cw))  # exact log overlap at Y=0.10
        z99_eff = z99 if z99 > 0 else 0.0
        b99_loc_01 = b_d_inf * z99_eff * u_r_01**2
        b99_int_01 = b_d_inf * z99_eff * (u_r_01**2 - 2 * eps / kap * u_r_01 + 2 * (eps / kap) ** 2)
        # Also at y/delta = 0.05, 0.10, 0.15 (fixed Coles coordinate!)
        b_d_lim = 1.0 / (1.0 + Pi)
        def eval_z_col(z_val):
            ur_v = 1.0 - eps * (-np.log(z_val) / kap + Cw)
            bl_v = b_d_inf * ur_v**2
            bi_v = b_d_inf * (ur_v**2 - 2 * eps / kap * ur_v + 2 * (eps / kap) ** 2)
            return bl_v, bi_v

        bd_loc_005, bd_int_005 = eval_z_col(0.05)
        bd_loc_01, bd_int_01 = eval_z_col(0.10)
        bd_loc_015, bd_int_015 = eval_z_col(0.15)
        # First-order O(1/ln Re) asymptotic approximations at y/delta = 0.10
        den_ln = lnRe_td + kap * C0
        bd_loc_1st_01 = b_d_lim * (1.0 + (2.0 * np.log(0.10) + kap * (G - 2.0 * Cw)) / den_ln)
        bd_int_1st_01 = b_d_lim * (1.0 + (2.0 * np.log(0.10) + kap * (G - 2.0 * Cw) - 2.0) / den_ln)
        # Kaplun alpha = 0.5: y^+ = Re_{tau,delta}^0.5 => u_r = 0.5 + O(eps)
        u_r_a5 = (0.5 * lnRe_td / kap + B0) / Uinf_p
        b_d_a5 = b_d_inf * u_r_a5**2
        b_d_a5_int = b_d_inf * (u_r_a5**2 - 2 * eps / kap * u_r_a5 + 2 * (eps / kap) ** 2)
        b_99_a5 = b_d_a5 * z99_eff
        # Also alpha = 1/3, 2/3
        u_r_a3 = ((1.0 / 3.0) * lnRe_td / kap + B0) / Uinf_p
        u_r_a6 = ((2.0 / 3.0) * lnRe_td / kap + B0) / Uinf_p

        rec = dict(
            log10_Re_tau_delta=lR,
            log10_Re_delta=float(ln_Re_delta / np.log(10.0)),
            log10_Re_tau99=float(ln_Ret99 / np.log(10.0)),
            Uinf_plus=float(Uinf_p),
            eps=float(eps),
            delta99_over_delta=float(z99),
            ln_delta99_over_delta=float(ln_z99),
            I1_99=float(I1_99),
            beta_d_inf=float(b_d_inf),
            beta_d_inf_asym_lim=float(b_d_lim),
            beta_99_inf=float(b_99_inf),
            beta_125_inf=float(1.25 * b_99_inf),
            beta_d_loc_z01=float(bd_loc_01),
            beta_d_int_z01=float(bd_int_01),
            rel_err_bd_loc_z01=float(bd_loc_01 / b_d_lim - 1.0),
            rel_err_bd_int_z01=float(bd_int_01 / b_d_lim - 1.0),
            bd_loc_1st_z01=float(bd_loc_1st_01),
            bd_int_1st_z01=float(bd_int_1st_01),
            bd_loc_z005=float(bd_loc_005),
            bd_loc_z015=float(bd_loc_015),
            bd_int_z005=float(bd_int_005),
            bd_int_z015=float(bd_int_015),
            beta_99_loc_Y01=float(b99_loc_01),
            beta_99_int_Y01=float(b99_int_01),
            S0_L_chanpipe_99_int_Y01=float(CL_chan_pipe * b99_int_01),
            S0_L_chanpipe_99_loc_Y01=float(CL_chan_pipe * b99_loc_01),
            S0_L_chanpipe_d_loc_z01=float(CL_chan_pipe * bd_loc_01),
            S0_ML_99_int_Y01=float(-b99_int_01 / (2.0 * kap)),
            beta_d_kaplun_a13=float(b_d_inf * u_r_a3**2),
            beta_d_kaplun_a12=float(b_d_a5),
            beta_d_kaplun_a12_int=float(b_d_a5_int),
            beta_d_kaplun_a23=float(b_d_inf * u_r_a6**2),
            beta_99_kaplun_a12=float(b_99_a5),
            d_Delta_s_dx=float(eps * (kap + eps) / A_eps),
        )
        rows.append(rec)
        print(
            f"  1e{lR:5.1f} 1e{rec['log10_Re_tau99']:6.2f} {Uinf_p:6.2f} {z99:7.4f} {I1_99:6.2f} "
            f"{b_d_inf:7.4f} {b_99_inf:7.4f} {b99_int_01:10.4f} {b99_loc_01:10.4f} "
            f"{rec['S0_L_chanpipe_99_int_Y01']:+8.4f} {rec['S0_ML_99_int_Y01']:+8.4f} {b_d_a5:7.4f} {b_99_a5:9.4f}"
        )

    # Sensitivity to kappa in [0.379, 0.390] and Pi in [0.45, 0.65] at Re_delta = 1e4 and 1e5
    sens = []
    for k_t in [0.379, 0.384, 0.390]:
        for Pi_t in [0.45, 0.55, 0.65]:
            Cw_t = 2.0 * Pi_t / k_t
            C0_t = 4.17 + Cw_t
            I1_t = (1.0 + Pi_t) / k_t
            F0_t = -np.log(zz) / k_t + (Pi_t / k_t) * (1.0 + np.cos(np.pi * zz))
            G_t = float(np.trapezoid(F0_t**2, zz) / I1_t)
            lnR = 4.0 * np.log(10.0)
            Ui = lnR / k_t + C0_t
            ep = 1.0 / Ui
            z99_t = float(brentq(lambda z: -np.log(z) / k_t + (Pi_t / k_t) * (1.0 + np.cos(np.pi * z)) - 0.01 * Ui, 1e-6, 1.0 - 1e-12))
            bd = 1.0 / (I1_t * (k_t * (1.0 - G_t * ep) + G_t * ep**2))
            u_r = 1.0 - ep * (-(np.log(0.10 * z99_t)) / k_t + Cw_t)
            b99_i = bd * z99_t * (u_r**2 - 2 * ep / k_t * u_r + 2 * (ep / k_t) ** 2)
            b99_l = bd * z99_t * u_r**2
            sens.append(dict(kappa=k_t, Pi=Pi_t, beta_d_lim=1.0 / (1.0 + Pi_t), beta_99_int_Y01=b99_i, beta_99_loc_Y01=b99_l, delta99_over_delta=z99_t))
    print(f"  [Sensitivity at Re_{{tau,delta}}=1e4, kap in [0.379,0.390], Pi in [0.45,0.65]]:")
    print(f"    beta_d_lim in [{min(s['beta_d_lim'] for s in sens):.4f}, {max(s['beta_d_lim'] for s in sens):.4f}]")
    print(f"    beta_99_int@Y=0.10 in [{min(s['beta_99_int_Y01'] for s in sens):.4f}, {max(s['beta_99_int_Y01'] for s in sens):.4f}]")
    print(f"    beta_99_loc@Y=0.10 in [{min(s['beta_99_loc_Y01'] for s in sens):.4f}, {max(s['beta_99_loc_Y01'] for s in sens):.4f}]")

    # Wake-model independence check: Monkewitz & Nagib (2023) Eqs. (9)-(10) ZPG outer fit
    Y_mn = np.linspace(1e-6, 2.0, 400000)
    def l1pe(x_v):
        return np.where(x_v > 40.0, x_v, np.log1p(np.exp(x_v)))
    YWp_mn = ((1.0 / 19.0) * l1pe(19.0 * (Y_mn - 0.59)) - (1.0 / 15.0) * l1pe(np.log(2.0) + 15.0 * (Y_mn - 0.92))) / (
        0.92 - 0.59 - np.log(2.0) / 15.0
    )
    Xi_mn = (1.0 / kap + 7.7 * np.maximum(0.0, Y_mn - 0.11)) * (1.0 - YWp_mn)
    I1_mn = float(np.trapezoid(Xi_mn, Y_mn))
    F_mn = -cumulative_trapezoid((Xi_mn / Y_mn)[::-1], Y_mn[::-1], initial=0.0)[::-1]
    I1_mn_F = float(np.trapezoid(F_mn, Y_mn))
    Cw_mn = float(F_mn[10] + np.log(Y_mn[10]) / kap)
    G_mn = float(np.trapezoid(F_mn**2, Y_mn) / I1_mn)
    Ui_mn_1e4 = float(np.log(1e4) / kap + B0 + Cw_mn)
    Y99_mn_1e4 = float(Y_mn[int(np.argmin(np.abs(F_mn - 0.01 * Ui_mn_1e4)))])
    mn23_check = dict(
        I1_delta_Samie=I1_mn,
        I1_delta_Samie_from_F=I1_mn_F,
        G_mn23=G_mn,
        Cw_mn23=Cw_mn,
        beta_Samie_lim=float(1.0 / (kap * I1_mn)),
        delta99_over_delta_Samie_at_1e4=Y99_mn_1e4,
        I1_99_at_1e4=float(I1_mn / Y99_mn_1e4),
        beta_99_lim_at_1e4=float(Y99_mn_1e4 / (kap * I1_mn)),
    )
    print(
        f"  [MN23 Eqs.(9)-(10) outer fit]: I1_Samie={I1_mn:.4f}, G={G_mn:.4f}, Cw={Cw_mn:.4f}, "
        f"beta_Samie_lim=1/(kap*I1)={mn23_check['beta_Samie_lim']:.4f}, "
        f"at Re=1e4: d99/d_Samie={Y99_mn_1e4:.4f}, I1_99={mn23_check['I1_99_at_1e4']:.4f}, beta_99_lim={mn23_check['beta_99_lim_at_1e4']:.4f}"
    )

    # Illustrative closure comparison across limits (showing opposite signs & Re-independent fixed-y/delta limits)
    r1e4 = [r for r in rows if r["log10_Re_tau_delta"] == 4.0][0]
    b_d_lim = 1.0 / (1.0 + Pi)
    b_kap_lim = 0.25 / (1.0 + Pi)
    closure_limits = []
    print(f"  Scale conversion: beta_eff^(Delta_1.25) = 1.25 * beta_eff^(delta_99); beta_eff^(Delta*) = I1_99 * beta_eff^(delta_99).")
    print("  [Illustrative closure comparison — opposite signs, proving Xi remains unclosed]:")
    for label, CL_v in [
        ("Chan/pipe linear-resp (C_L=1.15)", 1.15),
        ("Chan/pipe linear-resp (C_L=1.25)", 1.25),
        ("Mixing-length (l_m=kap*y, -1/(2k))", -1.0 / (2.0 * kap)),
        ("BVN24 APG caveat (5.07)", 5.07),
        ("BVN24 FPG caveat (5.65)", 5.65),
    ]:
        c_rec = dict(
            closure=label,
            C_L=float(CL_v),
            S0_d_fixed_z_Re_inf=float(CL_v * b_d_lim),
            S0_d_kaplun_a12_Re_inf=float(CL_v * b_kap_lim),
            S0_d_int_z01_1e4=float(CL_v * r1e4["beta_d_int_z01"]),
            S0_d_loc_z01_1e4=float(CL_v * r1e4["beta_d_loc_z01"]),
            S0_99_int_Y01_1e4=float(CL_v * r1e4["beta_99_int_Y01"]),
            S0_99_loc_Y01_1e4=float(CL_v * r1e4["beta_99_loc_Y01"]),
            Delta_Xi_99_005_011_1e4=float(CL_v * r1e4["beta_99_int_Y01"] * 0.06),
            pct_inv_kap_005_011_1e4=float(100.0 * CL_v * r1e4["beta_99_int_Y01"] * 0.06 * kap),
        )
        closure_limits.append(c_rec)
        print(
            f"    {label:34s}: fixed-z(inf)={c_rec['S0_d_fixed_z_Re_inf']:+.3f}, "
            f"Kap(a=1/2,inf)={c_rec['S0_d_kaplun_a12_Re_inf']:+.3f}, "
            f"1e4(Y=.1 int/loc)={c_rec['S0_99_int_Y01_1e4']:+.3f}/{c_rec['S0_99_loc_Y01_1e4']:+.3f}"
        )

    with open(OUT / "high_re_asymptotics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows, sens, mn23_check, closure_limits


def make_figure(profs_hi, profs_kth, chans, xd, exact_x, asym_rows):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))
    kap = 0.384

    # Panel (a): Total shear stress tau^+(Y) vs exact advection integral & asymptotic law at Re_theta=6000
    ax = axes[0, 0]
    r0, rm, rp = 6000, 5500, 6500
    m0, d0 = profs_hi[r0]
    mm, dm = profs_hi[rm]
    mp, dp = profs_hi[rp]
    nu = xd["nu"]
    ut0 = float(np.interp(m0["Re_{theta}"], xd["Re_theta"], xd["ut"]))
    utm = float(np.interp(mm["Re_{theta}"], xd["Re_theta"], xd["ut"]))
    utp = float(np.interp(mp["Re_{theta}"], xd["Re_theta"], xd["ut"]))
    Re_tau0 = float(np.interp(m0["Re_{theta}"], xd["Re_theta"], xd["Re_tau"]))
    d99_0 = Re_tau0 * nu / ut0
    dx = exact_x[rp] - exact_x[rm]
    Y = d0["y/d99"]
    y0 = Y * d99_0
    def ip(m, d, key, sc):
        d99_l = float(np.interp(m["Re_{theta}"], xd["Re_theta"], xd["Re_tau"]) * nu / np.interp(m["Re_{theta}"], xd["Re_theta"], xd["ut"]))
        return np.interp(y0, d["y/d99"] * d99_l, d[key] * sc)
    adv_fd = (d99_0 / ut0**2) * (d0["umed"] * ut0 * (ip(mp, dp, "umed", utp) - ip(mm, dm, "umed", utm)) / dx + d0["vmed"] * ut0 * d0["dumdy"] * ut0**2 / nu)
    puu = (d99_0 / ut0**2) * ((ip(mp, dp, "pm", utp**2) - ip(mm, dm, "pm", utm**2)) + (ip(mp, dp, "urms", utp)**2 - ip(mm, dm, "urms", utm)**2)) / dx
    tau_dns = d0["dumdy"] - d0["uv"]
    tau_full = 1.0 + cumulative_trapezoid(adv_fd + puu, Y, initial=0.0)
    _, ut_pr = smooth_deriv(xd["x"], xd["ut"], exact_x[r0], 800, 1)
    tau_wlaw = 1.0 + cumulative_trapezoid((d99_0 * ut_pr / ut0) * d0["umed"] ** 2, Y, initial=0.0)
    Uinf_p = d0["umed"][-1]
    eps = 1.0 / Uinf_p
    I1 = (m0["delta^*"] / m0["delta_99"]) * Uinf_p
    G = (1.0 - m0["theta"] / m0["delta^*"]) * Uinf_p
    cn = calc_cn_from_prof(m0, d0)
    A_cn = kap - (G + cn) * eps * (kap - eps)
    u_r = d0["umed"] / Uinf_p
    tau_asym = 1.0 - (Y / (I1 * A_cn)) * (u_r**2 - 2 * eps / kap * u_r + 2 * (eps / kap) ** 2)
    mask = Y <= 0.35
    ax.plot(Y[mask], tau_dns[mask], "k-", lw=2.2, label=r"DNS $\tau^+$ ($Re_\theta=6000$)")
    ax.plot(Y[mask], tau_full[mask], "o", ms=3.2, color="#1f77b4", markevery=6, label=r"$1+\int(\mathrm{adv}+\partial_x(P+\langle u'^2\rangle))$")
    ax.plot(Y[mask], tau_wlaw[mask], "--", color="#d62728", lw=1.6, label=r"Exact wall-law $1 + \frac{\delta_{99}u_\tau'}{u_\tau}\int U^{+2}dY$")
    ax.plot(Y[mask], tau_asym[mask], "-.", color="#2ca02c", lw=1.7, label=r"Asymptotic Thm. 1 ($\mathcal{A}(\epsilon,c_n)$)")
    ax.plot(Y[mask], 1.0 - Y[mask], ":", color="gray", lw=1.4, label=r"Channel $1 - Y$ ($\beta=1$)")
    ax.set_xlabel(r"$Y = y/\delta_{99}$ (or $y/h$)")
    ax.set_ylabel(r"Total shear stress $\tau^+$")
    ax.set_title(r"(a) Total stress & exact non-parallel integral ($Re_\tau=1848$)")
    ax.set_xlim(0, 0.35)
    ax.set_ylim(0.76, 1.01)
    ax.legend(fontsize=7.7, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel (b): Local advection d(tau^+)/dY = -beta_eff(Y)
    ax = axes[0, 1]
    adv_wlaw = (d99_0 * ut_pr / ut0) * d0["umed"] ** 2
    adv_asym = -(1.0 / (I1 * A_cn)) * u_r**2
    adv_lead = -(1.0 / (kap * I1)) * np.ones_like(Y)
    ax.plot(Y[mask], -adv_fd[mask], "k-", lw=1.8, label=r"DNS $-\delta_{99}u_\tau^{-2}(U\partial_x U+V\partial_y U)$")
    ax.plot(Y[mask], -adv_wlaw[mask], "--", color="#d62728", lw=1.6, label=r"Wall-law $-(\delta_{99}u_\tau'/u_\tau)U^{+2}$")
    ax.plot(Y[mask], -adv_asym[mask], "-.", color="#2ca02c", lw=1.7, label=r"Asym. $\beta_{\mathrm{eff}}^{\mathrm{loc}}(Y,Re_\tau)$")
    ax.plot(Y[mask], -adv_lead[mask], ":", color="#9467bd", lw=1.6, label=r"Outer limit ($Re_\tau\to\infty$): $(\kappa I_1)^{-1}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1.1, label=r"Channel $\beta=1$")
    ax.axvspan(0.05, 0.11, color="gold", alpha=0.18, label="ZPG log window")
    ax.set_xlabel(r"$Y = y/\delta_{99}$")
    ax.set_ylabel(r"Effective pressure-gradient $\beta_{\mathrm{eff}}^{\mathrm{loc}}$")
    ax.set_title(r"(b) Local advection vs. asymptotic $(U^+/U_\infty^+)^2$ law")
    ax.set_xlim(0, 0.35)
    ax.set_ylim(0, 1.12)
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel (c): Indicator function Xi(Y) and normalized eddy viscosity nu_T^+/(kap y^+)
    ax = axes[1, 0]
    m65, d65 = profs_hi[6500]
    mc2, dc2 = chans[2000]
    mc4, dc4 = chans[4200]
    mk4, dk4 = profs_kth[4060]
    for Yc, ypc, dUc, lbl, col, ls in [
        (d65["y/d99"], d65["y+"], d65["dumdy"], r"ZPG Torroja $Re_\tau=1989$", "#1f77b4", "-"),
        (dk4["y/\\delta_{99}"], dk4["y+"], dk4["dU+/dy+"], r"ZPG KTH $Re_\tau=1272$", "#17becf", "--"),
        (dc2["y/h"], dc2["y+"], dc2["-Om_z+"], r"Channel $Re_\tau=2003$", "#d62728", "-"),
        (dc4["y/h"], dc4["y+"], dc4["-Om_z+"], r"Channel $Re_\tau=4179$", "#ff7f0e", "--"),
    ]:
        mk = (Yc >= 0.03) & (Yc <= 0.45)
        ax.plot(Yc[mk], (ypc * dUc)[mk], color=col, ls=ls, lw=1.8, label=lbl)
    ax.axhline(1.0 / 0.384, color="#1f77b4", ls=":", lw=1.0, alpha=0.6)
    ax.axhline(1.0 / 0.417, color="#d62728", ls=":", lw=1.0, alpha=0.6)
    ax.set_xlabel(r"$Y = y/\delta_{99}$ or $y/h$")
    ax.set_ylabel(r"$\Xi = y^+ \mathrm{d}U^+/\mathrm{d}y^+$")
    ax.set_title(r"(c) ZPG TBL vs. Channel indicator function $\Xi(Y)$")
    ax.set_xlim(0.03, 0.45)
    ax.set_ylim(2.1, 4.8)
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel (d): High-Re asymptotics over physical range [10^3, 10^12] + ultra-high-Re inset [10^3, 10^100]
    ax = axes[1, 1]
    lR = np.array([r["log10_Re_tau_delta"] for r in asym_rows])
    m_phys = lR <= 12.01
    ax.axhline(1.0 / (1.0 + 0.55), color="#1f77b4", ls=":", lw=1.3, label=r"Fixed-$y/\delta$ limit $(1+\Pi)^{-1}=0.645$")
    ax.plot(lR[m_phys], [r["beta_d_loc_z01"] for r in asym_rows if r["log10_Re_tau_delta"] <= 12.01], "o-", color="#2ca02c", lw=1.8, ms=4, label=r"$\beta_\delta^{\mathrm{loc}}(y/\delta=0.10)$")
    ax.plot(lR[m_phys], [r["beta_d_int_z01"] for r in asym_rows if r["log10_Re_tau_delta"] <= 12.01], "s--", color="#1f77b4", lw=1.7, ms=4, label=r"$\beta_\delta^{\mathrm{int}}(y/\delta=0.10)$")
    ax.plot(lR[m_phys], [r["beta_99_int_Y01"] for r in asym_rows if r["log10_Re_tau_delta"] <= 12.01], "^-.", color="#d62728", lw=1.5, ms=4, label=r"$\beta_{99}^{\mathrm{int}}(Y=0.10)$")
    ax.plot(lR[m_phys], [r["beta_d_kaplun_a12"] for r in asym_rows if r["log10_Re_tau_delta"] <= 12.01], "d:", color="#9467bd", lw=1.7, ms=4, label=r"Kaplun $\alpha=\frac{1}{2}$ (loc) $\to \frac{1}{4(1+\Pi)}$")
    ax.axhline(0.25 / (1.0 + 0.55), color="#9467bd", ls=":", lw=1.1, alpha=0.7)
    ax.set_xlabel(r"$\log_{10}(Re_{\tau,\delta})$")
    ax.set_ylabel(r"Effective stress-gradient $\beta_{\mathrm{eff}}$")
    ax.set_title(r"(d) Overlap limits & large $\mathcal{O}(1/\ln Re)$ corrections")
    ax.set_xlim(3, 12)
    ax.set_ylim(0.0, 1.05)
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # Inset in empty top-right region: formal ultra-high-Re divergence of literal delta_99 (Re_tau_delta up to 10^100)
    ax_in = ax.inset_axes([0.58, 0.73, 0.39, 0.23])
    ax_in.plot(lR, [r["beta_d_inf"] for r in asym_rows], "-", color="#1f77b4", lw=1.3, label=r"$\beta_{\delta,\infty}$")
    ax_in.plot(lR, [r["beta_99_inf"] for r in asym_rows], "--", color="#d62728", lw=1.3, label=r"$\beta_{99,\infty}$")
    ax_in.axhline(1.0 / (1.0 + 0.55), color="#1f77b4", ls=":", lw=0.8)
    ax_in.set_xlim(3, 100)
    ax_in.set_ylim(0, 0.95)
    ax_in.set_xticks([10, 50, 100])
    ax_in.set_yticks([0.0, 0.5])
    ax_in.tick_params(labelsize=6.6, pad=1.5)
    ax_in.set_xlabel(r"$\log_{10}Re_{\tau,\delta}$ (formal $\delta_{99}$)", fontsize=6.4, labelpad=1.0)
    ax_in.legend(fontsize=6.4, loc="upper right", handlelength=1.4, borderpad=0.2)
    ax_in.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(OUT / "zpg_nonparallel_summary.png", dpi=160)
    plt.close(fig)
    print(f"\nSaved figure {OUT / 'zpg_nonparallel_summary.png'}")


def section_6_tke_budget_obstruction(profs_hi, profs_kth, chans):
    """Exact kappa-free TKE-budget decomposition of dXi/dY and non-parallel TKE advection."""
    print("\n=== SECTION 6: EXACT TKE-BUDGET DECOMPOSITION OF dXi/dY (CLOSURE OBSTRUCTION) ===")

    def load_torroja_kbal(r):
        arrs = [np.loadtxt(DATA / f"Re_theta.{r}.bal.{c}", comments="%") for c in ["uu", "vv", "ww"]]
        kbal = 0.5 * (arrs[0][:, 2:9] + arrs[1][:, 2:9] + arrs[2][:, 2:9])
        return dict(
            Y=arrs[0][:, 0],
            yp=arrs[0][:, 1],
            P=kbal[:, 0],
            Adv=kbal[:, 1],
            T_turb=kbal[:, 2],
            T_pres=kbal[:, 3],
            Diss=kbal[:, 4],
            T_visc=kbal[:, 5],
            Res=kbal[:, 6],
        )

    def load_kth_kbal():
        rows_k = []
        with open(DATA / "bud_4060_dns_k.prof") as f:
            for line in f:
                s = line.strip()
                if s and (s[0].isdigit() or s[0] == "-"):
                    parts = s.split()
                    if len(parts) == 9:
                        try:
                            rows_k.append([float(x) for x in parts])
                        except ValueError:
                            pass
        a = np.array(rows_k)
        return dict(
            Y=a[:, 0],
            yp=a[:, 1],
            Adv=a[:, 2],
            P=a[:, 3],
            Diss=a[:, 4],
            T_turb=a[:, 5],
            T_pres=a[:, 6],
            T_visc=a[:, 7],
            Res=a[:, 8],
        )

    def load_chan2000_kbal():
        a = np.loadtxt(DATA / "Re2000.bal.kbal", comments="%")
        return dict(
            Y=a[:, 0],
            yp=a[:, 1],
            Diss=a[:, 2],
            P=a[:, 3],
            T_pres=a[:, 5],
            T_turb=a[:, 6],
            T_visc=a[:, 7],
            Adv=np.zeros_like(a[:, 0]),
            Res=a[:, 8],
        )

    specs = [
        ("ZPG_Torroja_Retau1848", profs_hi[6000], load_torroja_kbal(6000), False, False),
        ("ZPG_Torroja_Retau1989", profs_hi[6500], load_torroja_kbal(6500), False, False),
        ("ZPG_KTH_Retau1272", profs_kth[4060], load_kth_kbal(), True, False),
        ("Chan_Torroja_Retau2003", chans[2000], load_chan2000_kbal(), False, True),
    ]
    rows = []
    ck_sign_profiles = {}
    for name, (m, d), b, is_kth, is_chan in specs:
        if is_kth:
            Yp, dUdy, rs = d["y/\\delta_{99}"], d["dU+/dy+"], -d["uv+"]
        elif is_chan:
            Yp, dUdy, rs = d["y/h"], d["-Om_z+"], -d["uv'+"]
        else:
            Yp, dUdy, rs = d["y/d99"], d["dumdy"], -d["uv"]
        if np.median(rs[(Yp > 0.05) & (Yp < 0.5)]) < 0:
            rs = -rs
        Y, yp = b["Y"], b["yp"]
        rs_b = np.interp(Y, Yp, rs)
        dUdy_b = np.interp(Y, Yp, dUdy)
        Xi = yp * dUdy_b
        P_sh = rs_b * dUdy_b
        eps_d = -b["Diss"]
        C_k = -b["Adv"]
        T_out = -(b["T_turb"] + b["T_pres"] + b["T_visc"])
        P_n = b["P"] - P_sh

        if not is_chan:
            pts = []
            for Y0 in [0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 0.40]:
                idx = int(np.argmin(np.abs(Y - Y0)))
                pts.append(dict(Y=float(Y[idx]), yp=float(yp[idx]), y_Ck_over_rs=float(yp[idx] * C_k[idx] / rs_b[idx])))
            ck_sign_profiles[name] = pts

        for Y1, Y2 in [(0.05, 0.11), (0.05, 0.15), (0.20, 0.40)]:
            mk = (Y >= Y1) & (Y <= Y2)
            if mk.sum() < 5:
                continue
            Le_y = (rs_b[mk] ** 1.5) / (yp[mk] * eps_d[mk])
            Phi = P_sh[mk] / eps_d[mk]
            Xibar = float(np.mean(Xi[mk]))
            s_Xi = float(np.polyfit(Y[mk], Xi[mk], 1)[0])
            s_lnXi = float(np.polyfit(Y[mk], np.log(Xi[mk]), 1)[0])
            s_rs = float(0.5 * np.polyfit(Y[mk], np.log(rs_b[mk]), 1)[0])
            s_Le = float(-np.polyfit(Y[mk], np.log(Le_y), 1)[0])
            s_Phi = float(np.polyfit(Y[mk], np.log(Phi), 1)[0])
            log_err = abs(s_lnXi - (s_rs + s_Le + s_Phi))
            assert log_err < 1e-12, log_err
            s_Ck = float(np.polyfit(Y[mk], yp[mk] * C_k[mk] / rs_b[mk], 1)[0])
            s_Tout = float(np.polyfit(Y[mk], yp[mk] * T_out[mk] / rs_b[mk], 1)[0])
            s_Res = float(np.polyfit(Y[mk], yp[mk] * b["Res"][mk] / rs_b[mk], 1)[0])
            rec = dict(
                case=name,
                Y_min=Y1,
                Y_max=Y2,
                yp_min=float(yp[mk][0]),
                yp_max=float(yp[mk][-1]),
                Xi_mean=Xibar,
                dXi_dY=s_Xi,
                Xibar_dlnXi_dY=Xibar * s_lnXi,
                term_stress_drop=Xibar * s_rs,
                term_Leps_contraction=Xibar * s_Le,
                term_Phi_imbalance=Xibar * s_Phi,
                additive_d_yCk_over_rs=s_Ck,
                additive_d_yTout_over_rs=s_Tout,
                additive_d_yRes_over_rs=s_Res,
                log_identity_err=float(log_err),
            )
            rows.append(rec)
            print(
                f"  {name:22s} [{Y1:.2f},{Y2:.2f}] dXi/dY={s_Xi:+.3f} | "
                f"stress={rec['term_stress_drop']:+.3f}, L_eps={rec['term_Leps_contraction']:+.3f}, "
                f"Phi={rec['term_Phi_imbalance']:+.3f} (err={log_err:.1e}) | add C_k={s_Ck:+.3f}, T_out={s_Tout:+.3f}"
            )

    with open(OUT / "tke_budget_decomposition.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows, ck_sign_profiles


def section_7_samie_high_re_check(kap=0.384):
    """High-Re_tau (6k..20k) experimental check using Samie et al. (2018, JFM 851) NSTAP data."""
    print("\n=== SECTION 7: HIGH-Re_tau EXPERIMENTAL CHECK (SAMIE ET AL. 2018, Re_tau=6k..20k) ===")
    rows = []
    for tag in ["6k", "10k", "14k", "20k"]:
        txt = (DATA / f"samie_Re_{tag}.txt").read_text()
        meta = {}
        pts = []
        for line in txt.splitlines():
            if line.startswith("%"):
                m = re.search(r"(Uinf|utau|delta|nu|Retau)\s*=\s*([0-9.eE+-]+)", line)
                if m:
                    meta[m.group(1)] = float(m.group(2))
            elif line.strip():
                parts = line.split()
                if len(parts) == 4:
                    try:
                        pts.append([float(x) for x in parts])
                    except ValueError:
                        pass
        a = np.array(pts)
        zp, zd, U, uu = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        Uip = float(np.mean(U[zd >= 1.1])) if np.any(zd >= 1.1) else float(U[-1])
        F = np.maximum(0.0, Uip - U)
        I1_s = float(np.trapezoid(F, zd)) + float(zd[0] * (F[0] + 1.0 / kap))
        I2_s = float(np.trapezoid(F**2, zd)) + float(zd[0] * (F[0] ** 2 + 2.0 * F[0] / kap + 2.0 / kap**2))
        G_s = I2_s / I1_s
        z99 = float(np.interp(0.99 * Uip, U, zd))
        I1_99 = I1_s / z99
        eps = 1.0 / Uip
        A0 = kap * (1.0 - G_s * eps) + G_s * eps**2
        u_01 = float(np.interp(0.10, zd, U)) / Uip
        b_lim = 1.0 / (kap * I1_s)
        b_loc = u_01**2 / (I1_s * A0)
        b_int = (u_01**2 - 2.0 * eps / kap * u_01 + 2.0 * (eps / kap) ** 2) / (I1_s * A0)

        # Overlap OLS fit U^+ = (1/kap)*ln(z^+) + B0 + S0*(z/delta_Samie) on z^+ >= 300, z/delta <= 0.11
        mo = (zp >= 300.0) & (zd <= 0.11)
        n_ov = int(mo.sum())
        X3 = np.column_stack([np.log(zp[mo]), np.ones(n_ov), zd[mo]])
        c3 = np.linalg.lstsq(X3, U[mo], rcond=None)[0]
        if n_ov > 3:
            s2_3 = float(np.sum((U[mo] - X3 @ c3) ** 2) / (n_ov - 3))
            se3 = np.sqrt(np.diag(s2_3 * np.linalg.inv(X3.T @ X3)))
            se3_s0 = float(se3[2])
        else:
            se3_s0 = None
        y2 = U[mo] - np.log(zp[mo]) / kap
        X2 = np.column_stack([np.ones(n_ov), zd[mo]])
        c2 = np.linalg.lstsq(X2, y2, rcond=None)[0]
        s2_2 = float(np.sum((y2 - X2 @ c2) ** 2) / max(n_ov - 2, 1))
        se2 = np.sqrt(np.diag(s2_2 * np.linalg.inv(X2.T @ X2)))
        rec = dict(
            dataset=f"Samie2018_Re_{tag}",
            Re_tau_Samie=float(meta["Retau"]),
            Uinf_plus=Uip,
            delta99_over_delta_Samie=z99,
            I1_Samie=I1_s,
            I1_99=I1_99,
            G=G_s,
            beta_Samie_lim=float(b_lim),
            beta_Samie_loc_01=float(b_loc),
            beta_Samie_int_01=float(b_int),
            rel_err_int_01=float(b_int / b_lim - 1.0),
            n_overlap=n_ov,
            yp_min=float(zp[mo][0]),
            yp_max=float(zp[mo][-1]),
            kap_free=float(1.0 / c3[0]),
            S0_Samie_free=float(c3[2]),
            S0_Samie_free_se=se3_s0,
            S0_Samie_fixkap=float(c2[1]),
            S0_Samie_fixkap_se=float(se2[1]),
            rms_log_utau=float(np.std(y2)),
        )
        rows.append(rec)
        se3_str = f"{se3_s0:.2f}" if se3_s0 is not None else "n/a"
        print(
            f"  Re_{tag:3s} (Retau={meta['Retau']:6.0f}): d99/dS={z99:.3f} I1_S={I1_s:.3f} I1_99={I1_99:.3f} G={G_s:.3f} | "
            f"b_lim={b_lim:.3f} b_int(.1)={b_int:.3f} ({100*rec['rel_err_int_01']:+.1f}%) | "
            f"n={n_ov:2d} S0_free={c3[2]:+.2f}+/-{se3_str} S0_fixk={c2[1]:+.2f}+/-{se2[1]:.2f}"
        )
    return rows


def make_obstruction_figure(tke_rows, samie_rows, kap=0.384):
    """Two-panel diagnostic figure for Review Point 2:
    (a) Exact kappa-free TKE-budget decomposition of dXi/dY (Channel vs ZPG TBL),
    (b) High-Re_tau Samie et al. (2018) overlap U^+ - log vs opposite-sign closures.
    """
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # Panel (a): Grouped bar chart of exact log-derivative TKE decomposition
    ax = axes[0]
    selected = [
        ("Chan_Torroja_Retau2003", 0.20, 0.40, "Channel $Re_\\tau=2003$\n$[0.20, 0.40]$"),
        ("ZPG_Torroja_Retau1989", 0.05, 0.11, "ZPG Torroja $1989$\n$[0.05, 0.11]$"),
        ("ZPG_KTH_Retau1272", 0.05, 0.11, "ZPG KTH $1272$\n$[0.05, 0.11]$"),
        ("ZPG_Torroja_Retau1989", 0.20, 0.40, "ZPG Torroja $1989$\n$[0.20, 0.40]$"),
    ]
    lookup = {(r["case"], r["Y_min"], r["Y_max"]): r for r in tke_rows}
    labels, tot, s_str, s_le, s_phi = [], [], [], [], []
    for c, y1, y2, lbl in selected:
        r = lookup[(c, y1, y2)]
        labels.append(lbl)
        tot.append(r["Xibar_dlnXi_dY"])
        s_str.append(r["term_stress_drop"])
        s_le.append(r["term_Leps_contraction"])
        s_phi.append(r["term_Phi_imbalance"])

    x = np.arange(len(labels))
    w = 0.19
    ax.bar(x - 1.5 * w, tot, w, color="#222222", label=r"Total $\bar{\Xi}\,\mathrm{d}\ln\Xi/\mathrm{d}Y$")
    ax.bar(x - 0.5 * w, s_str, w, color="#d62728", label=r"Direct $\tau_R^+$ drop ($\frac{1}{2}\bar{\Xi}\,\mathrm{d}\ln\tau_R^+/\mathrm{d}Y$)")
    ax.bar(x + 0.5 * w, s_le, w, color="#1f77b4", label=r"$L_\varepsilon/y$ contraction ($-\bar{\Xi}\,\mathrm{d}\ln(L_\varepsilon/y)/\mathrm{d}Y$)")
    ax.bar(x + 1.5 * w, s_phi, w, color="#2ca02c", label=r"$\Phi_{\mathcal{P}/\varepsilon}$ (transport + adv. $\mathcal{C}_k$)")
    ax.axhline(0.0, color="black", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.3)
    ax.set_ylabel(r"Contribution to $\mathrm{d}\Xi/\mathrm{d}Y$")
    ax.set_title(r"(a) Exact TKE-budget decomposition of $\mathrm{d}\Xi/\mathrm{d}Y$")
    ax.set_ylim(-2.8, 8.4)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)
    ax.grid(axis="y", alpha=0.25)

    # Panel (b): Samie et al. (2018) Re_tau=10k & 20k overlap residuals vs opposite-sign closures
    ax = axes[1]
    for tag, col, mk, lbl in [
        ("10k", "#1f77b4", "o", r"Samie et al. (2018) $Re_\tau=10{,}100$"),
        ("20k", "#d62728", "s", r"Samie et al. (2018) $Re_\tau=19{,}680$"),
    ]:
        txt = (DATA / f"samie_Re_{tag}.txt").read_text()
        pts = []
        for line in txt.splitlines():
            if not line.startswith("%") and line.strip():
                parts = line.split()
                if len(parts) == 4:
                    try:
                        pts.append([float(v) for v in parts])
                    except ValueError:
                        pass
        a = np.array(pts)
        zp, zd, U = a[:, 0], a[:, 1], a[:, 2]
        m = (zp >= 300.0) & (zd <= 0.16)
        # Subtract pure log law using mean B0 on [300, 0.11] so curves share 0 baseline
        mo = (zp >= 300.0) & (zd <= 0.11)
        B_loc = float(np.mean(U[mo] - np.log(zp[mo]) / kap))
        ax.plot(zd[m], U[m] - (np.log(zp[m]) / kap + B_loc), mk + "-", color=col, ms=4.5, lw=1.2, alpha=0.9, label=lbl)

    z_line = np.linspace(0.0, 0.12, 100)
    # Use Re_20k predicted beta_Samie_int = 0.390 (zero-meaned around z_mid = 0.055)
    b_int_20k = [r["beta_Samie_int_01"] for r in samie_rows if r["dataset"] == "Samie2018_Re_20k"][0]
    z_mid = 0.055
    s_lr_lo, s_lr_hi = 1.15 * b_int_20k, 1.25 * b_int_20k
    s_ml = -b_int_20k / (2.0 * kap)
    ax.fill_between(
        z_line,
        s_lr_lo * (z_line - z_mid),
        s_lr_hi * (z_line - z_mid),
        color="#ff7f0e",
        alpha=0.25,
        label=rf"Chan/pipe closure ($S_0 = +{s_lr_lo:.2f}$ to $+{s_lr_hi:.2f}$)",
    )
    ax.plot(z_line, 0.5 * (s_lr_lo + s_lr_hi) * (z_line - z_mid), "--", color="#ff7f0e", lw=1.5)
    ax.plot(z_line, s_ml * (z_line - z_mid), "-.", color="#9467bd", lw=1.7, label=rf"Mixing length ($S_0 = {s_ml:.2f}$)")
    ax.axhline(0.0, color="gray", ls=":", lw=1.2, label=r"Pure log law ($S_0 = 0$, $\kappa = 0.384$)")
    ax.axvline(0.11, color="black", ls=":", lw=1.0, alpha=0.6)
    ax.text(0.112, -0.095, r"MN23 $Y_{\mathrm{break}}=0.11$", fontsize=7.6, color="#333333")
    ax.set_xlabel(r"$z / \delta_{\mathrm{Samie}}$")
    ax.set_ylabel(r"$U^+ - (\kappa^{-1}\ln y^+ + B_0)$")
    ax.set_title(r"(b) High-$Re_\tau$ overlap ($y^+\geq 300$) vs. opposite-sign closures")
    ax.set_xlim(0.0, 0.16)
    ax.set_ylim(-0.11, 0.16)
    ax.legend(fontsize=7.3, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(OUT / "tke_obstruction_and_samie.png", dpi=160)
    plt.close(fig)
    print(f"Saved figure {OUT / 'tke_obstruction_and_samie.png'}")


def main():
    xd = load_tbl_xdata()
    profs_hi = {r: parse_torroja_tbl(DATA / f"Re_theta.{r}.prof") for r in [4000, 4500, 5000, 5500, 6000, 6500]}
    profs_lo = {r: parse_torroja_tbl(DATA / f"lowre_Re_theta.{r}.prof") for r in [1100, 1551, 1968]}
    profs_kth = {r: parse_kth_tbl(DATA / f"kth_vel_{r}_dns.prof") for r in [2540, 3030, 3630, 4060]}
    chans = {r: parse_torroja_channel(DATA / f"chan_Re{r}.prof") for r in [2000, 4200]}

    xd_rows, exact_x = section_1_xdata_convergence(xd, profs_hi)
    bud_rows, jbuf_info = section_2_momentum_budgets(xd, profs_hi, exact_x)
    all13 = section_3_all_13_zpg_profiles(profs_lo, profs_kth, profs_hi)
    cl_rows = section_4_zpg_vs_channel_closures(profs_hi, profs_kth, chans)
    asym_rows, sens, mn23_check, closure_limits = section_5_high_re_asymptotics()
    tke_rows, ck_profiles = section_6_tke_budget_obstruction(profs_hi, profs_kth, chans)
    samie_rows = section_7_samie_high_re_check()
    make_figure(profs_hi, profs_kth, chans, xd, exact_x, asym_rows)
    make_obstruction_figure(tke_rows, samie_rows)

    summary = {
        "jbuf_info": jbuf_info,
        "all_13_profiles": all13,
        "high_re_sensitivity_Re_tau_delta_1e4": sens,
        "mn23_outer_fit_check": mn23_check,
        "closure_illustrative_limits": closure_limits,
        "tke_budget_decomposition": tke_rows,
        "tke_advection_sign_profiles": ck_profiles,
        "samie_2018_high_re_check": samie_rows,
        "key_xdata_hw800_deg1": [r for r in xd_rows if r["half_win"] == 800 and r["poly_deg"] == 1],
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"Saved {OUT / 'summary.json'}")


if __name__ == "__main__":
    main()
