"""
Experiment 1: Solver cross-checks, U(1) gauge invariance, exact nonperturbative
current decomposition, asymptotic limits (adiabatic strong-A0 & high-frequency
frozen Jacobi-Anger), exact (lambda, alpha) scaling law, weak-drive Kubo /
Tran-Dauphin-Goldman sum rule vs n=1 Rayleigh emission, and O(E^4) nonlinear
saturation breakdown (both RWA and non-RWA time-domain Bloch equations).
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import time
import numpy as np
from numba import njit
from scipy.special import jv

from physics_core import (
    BOHR_PER_ANG, SQRT3,
    haldane_d_and_grad, haldane_geometry,
    simulate_haldane_convII_fast, simulate_haldane_general,
    simulate_haldane_unitary_decomp, simulate_haldane_houston_sbe,
    harmonic_amplitudes, cd_val,
)


@njit
def kubo_sigma_haldane(omegas, Nk, a0, t1, t2, M0, phi0, t3, eta_warp, gamma):
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    w_k = 1.0 / (A_cell * Nk * Nk)
    nw = len(omegas)
    sxx = np.zeros(nw, dtype=np.complex128)
    sxy = np.zeros(nw, dtype=np.complex128)

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            kx = u1 * G1x + u2 * G2x
            ky = u1 * G1y + u2 * G2y
            dx, dy, dz, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                kx, ky, a0, t1, t2, M0, phi0, t3, eta_warp, False
            )
            r = np.sqrt(dx * dx + dy * dy + dz * dz)
            wcv = 2.0 * r
            hx, hy, hz = dx / r, dy / r, dz / r
            px = hx * dxx + hy * dyx + hz * dzx
            py = hx * dxy + hy * dyy + hz * dzy
            vxx, vyx, vzx = dxx - px * hx, dyx - px * hy, dzx - px * hz
            vxy, vyy, vzy = dxy - py * hx, dyy - py * hy, dzy - py * hz
            mxx = vxx * vxx + vyx * vyx + vzx * vzx
            # Im[v_vc^x v_cv^y] with q=-1, |u_-> lower band:
            # Verify sign: sigma_xy(0) = -(1/2pi) C!
            # Tr(P_v vx P_c vy) = vx_perp.vy_perp - i h.(vx_perp x vy_perp)
            # Check! P_v = (1-h.s)/2, P_c = (1+h.s)/2 -> (-h.s)(vx.s)(+h.s)(vy.s) gives -i h.(vx x vy)!
            cx = vyx * vzy - vzx * vyy
            cy = vzx * vxy - vxx * vzy
            cz = vxx * vyy - vyx * vxy
            im_xy = -(hx * cx + hy * cy + hz * cz)
            for m in range(nw):
                w = omegas[m]
                g1 = 1.0 / (w - wcv + 1j * gamma)
                g2 = 1.0 / (w + wcv + 1j * gamma)
                sxx[m] += 1j * (mxx / wcv) * (g1 + g2)
                sxy[m] += 1j * ((1j * im_xy) / wcv) * (g1 - g2)
    for m in range(nw):
        sxx[m] *= w_k
        sxy[m] *= w_k
    return sxx, sxy


@njit
def rwa_dir_haldane(omegas, E0, Nk, a0, t1, t2, M0, phi0, eta_warp, T1, T2):
    """Steady-state RWA absorption rate Gamma_pm(w) = P_abs_pm(w)/w including full saturation."""
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    w_k = 1.0 / (A_cell * Nk * Nk)
    gp = 1.0 / T2
    g1 = 1.0 / T1
    nw = len(omegas)
    Gp = np.zeros(nw)
    Gm = np.zeros(nw)
    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            kx = u1 * G1x + u2 * G2x
            ky = u1 * G1y + u2 * G2y
            dx, dy, dz, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                kx, ky, a0, t1, t2, M0, phi0, 0.0, eta_warp, False
            )
            r = np.sqrt(dx * dx + dy * dy + dz * dz)
            wcv = 2.0 * r
            hx, hy, hz = dx / r, dy / r, dz / r
            px = hx * dxx + hy * dyx + hz * dzx
            py = hx * dxy + hy * dyy + hz * dzy
            hxx, hyx, hzx = (dxx - px * hx) / r, (dyx - px * hy) / r, (dzx - px * hz) / r
            hxy, hyy, hzy = (dxy - py * hx) / r, (dyy - py * hy) / r, (dzy - py * hz) / r
            Om = 0.5 * (hx * (hyx * hzy - hzx * hyy) + hy * (hzx * hxy - hxx * hzy) + hz * (hxx * hyy - hyx * hxy))
            Trg = 0.25 * (hxx * hxx + hyx * hyx + hzx * hzx + hxy * hxy + hyy * hyy + hzy * hzy)
            for m in range(nw):
                w = omegas[m]
                dlt = wcv - w
                # Check helicity sign matching Kubo sigma_pm = sxx +- i sxy:
                # P_abs_pm = E0^2 Re(sxx +- i sxy) = E0^2 (Re sxx -+ Im sxy).
                # Since Im sxy = -(1/2) wcv Om * pi delta -> P_abs_+ has +Om, P_abs_- has -Om!
                or2_p = E0 * E0 * (Trg + Om)  # length-gauge exact on-shell coupling (wcv/w = 1 at resonance)
                or2_m = E0 * E0 * (Trg - Om)
                Gp[m] += 0.5 * gp * or2_p / (dlt * dlt + gp * gp + (gp / g1) * or2_p)
                Gm[m] += 0.5 * gp * or2_m / (dlt * dlt + gp * gp + (gp / g1) * or2_m)
    for m in range(nw):
        Gp[m] *= w_k
        Gm[m] *= w_k
    return Gp, Gm


def jacobi_anger_frozen_current(Nk, A0, omega0, helicity, a0, t1, t2, M0, phi0, eta_warp, n_target):
    """Exact high-frequency (omega0 >> W) frozen-state Jacobi-Anger harmonic current J_n."""
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    # Sample 64 points over one optical cycle for A(t) = A0 (-sin wt, helicity cos wt) (since E=E0(cos, hel sin), dA/dt=-E)
    Nt_cyc = 64
    th = np.linspace(0.0, 2.0 * np.pi, Nt_cyc, endpoint=False)
    Axs = -A0 * np.sin(th)
    Ays = helicity * A0 * np.cos(th)
    ph_n = np.exp(1j * n_target * th)

    jx_t = np.zeros(Nt_cyc)
    jy_t = np.zeros(Nt_cyc)
    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            dx0, dy0, dz0, *_ = haldane_d_and_grad(k0x, k0y, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
            r0 = np.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0)
            sx, sy, sz = -dx0 / r0, -dy0 / r0, -dz0 / r0
            for m in range(Nt_cyc):
                _, _, _, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                    k0x + Axs[m], k0y + Ays[m], a0, t1, t2, M0, phi0, 0.0, eta_warp, False
                )
                jx_t[m] += dxx * sx + dyx * sy + dzx * sz
                jy_t[m] += dxy * sx + dyy * sy + dzy * sz
    pref = -1.0 / (A_cell * Nk * Nk)
    jx_t *= pref; jy_t *= pref
    jxn = np.mean(jx_t * ph_n)
    jyn = np.mean(jy_t * ph_n)
    jp = (jxn - 1j * jyn) / np.sqrt(2.0)
    jm = (jxn + 1j * jyn) / np.sqrt(2.0)
    return jp, jm


def main():
    t_wall0 = time.time()
    out = {}
    a0 = BOHR_PER_ANG
    t1 = 0.075
    t2 = t1 / 3.0
    M0 = 0.0
    phi0 = np.pi / 2.0

    # 1. Unified Chern number + Kubo sigma_xy(0) + KK benchmark
    print("=== 1. Chern Number & Kubo/TDG Sum Rule Benchmark ===")
    bench = []
    omegas_k = np.linspace(0.005, 3.0, 6000)
    for label, Mv, ph, t3v, etav in [
        ("Haldane_trivial_phi0.06", 2.54 * t2, 0.06, 0.0, 0.0),
        ("Haldane_M0_phi+pi/2", 0.0, np.pi / 2, 0.0, 0.0),
        ("Haldane_M0_phi-pi/2", 0.0, -np.pi / 2, 0.0, 0.0),
        ("Haldane_M2.54_phi1.16", 2.54 * t2, 1.16, 0.0, 0.0),
        ("Haldane_M0_warp2", 0.0, np.pi / 2, 0.0, 2.0),
        ("Haldane_t3_0.7_C2", 0.0, np.pi / 2, 0.7 * t1, 0.0),
    ]:
        Cf, Cg, gap, bw, ITrg, IOmTrg = haldane_geometry(96, a0, t1, t2, Mv, ph, t3v, etav, False)
        s0 = kubo_sigma_haldane(np.array([1e-6]), 96, a0, t1, t2, Mv, ph, t3v, etav, 1e-6)[1][0].real
        sxx, sxy = kubo_sigma_haldane(omegas_k, 96, a0, t1, t2, Mv, ph, t3v, etav, 0.004)
        C_kk = -4.0 * float(np.trapezoid(sxy.imag / omegas_k, omegas_k))
        row = dict(label=label, C_fhs=float(Cf), C_geom=float(Cg), gap=float(gap), bw=float(bw),
                   neg_2pi_sxy0=float(-2 * np.pi * s0), C_kk=C_kk,
                   I_Trg_2pi=float(ITrg), I_OmTrg_4pi2=float(IOmTrg))
        bench.append(row)
        print(f"  {label:26s}: C_fhs={Cf:+.6f} C_geom={Cg:+.6f} -2pi*sxy0={-2*np.pi*s0:+.6f} C_kk={C_kk:+.6f} gap={gap:.5f} bw={bw:.5f}")
    out["kubo_benchmark"] = bench

    # 2. Warping test: TDG linear absorption vs n=1 Rayleigh emission
    print("\n=== 2. Warping: TDG Absorption Sum Rule vs n=1 Rayleigh Emission ===")
    warp_lin = []
    for eta in [0.0, 0.5, 1.0, 2.0, 4.0]:
        sxx, sxy = kubo_sigma_haldane(omegas_k, 96, a0, t1, t2, 0.0, np.pi / 2, 0.0, eta, 0.004)
        tdg = float(-2.0 * np.trapezoid(sxy.imag / omegas_k, omegas_k))  # (P_abs_+ - P_abs_-)/E^2 / w = C/2
        y1p = np.abs(sxx + 1j * sxy) ** 2
        y1m = np.abs(sxx - 1j * sxy) ** 2
        ray_int = float(np.trapezoid((y1p - y1m) / omegas_k, omegas_k))
        ray_cd = float(np.trapezoid(y1p - y1m, omegas_k) / np.trapezoid(y1p + y1m, omegas_k))
        # Also Rayleigh at fixed omega=0.20 (above gap ~ 0.26? Wait use 0.30, in band!)
        idx = int(np.argmin(np.abs(omegas_k - 0.30)))
        cd1_030 = cd_val(y1p[idx], y1m[idx])
        warp_lin.append(dict(eta=eta, tdg_abs=tdg, ray_int=ray_int, ray_cd_int=ray_cd, cd1_w030=cd1_030))
        print(f"  eta={eta:.1f}: TDG={tdg:+.6f} (exact C/2=-0.500000) | int(Y1+-Y1-)/w={ray_int:+.6e} | intCD1={ray_cd:+.6f} | CD1(w=0.30)={cd1_030:+.6f}")
    out["warp_linear_vs_rayleigh"] = warp_lin

    # 3. O(E^4) Nonlinear saturation breakdown of TDG absorption sum rule
    print("\n=== 3. O(E^4) Breakdown of TDG Absorption Sum Rule (RWA, T1=T2=1000) ===")
    _, Cg, _, _, _, IOmTrg = haldane_geometry(96, a0, t1, t2, 0.0, np.pi / 2, 0.0, 0.0, False)
    T1, T2 = 1000.0, 1000.0
    omegas_rwa = np.linspace(0.10, 0.55, 18000)  # covers entire band gap=0.150..bw=0.450 cleanly
    sat_rows = []
    for E0 in [1e-6, 1e-5, 3e-5, 1e-4, 2e-4, 3e-4, 5e-4, 1e-3, 2e-3]:
        Gp, Gm = rwa_dir_haldane(omegas_rwa, E0, 96, a0, t1, t2, 0.0, np.pi / 2, 0.0, T1, T2)
        dir_num = float(np.trapezoid(Gp - Gm, omegas_rwa) / (E0 * E0))
        pred = float(0.5 * Cg - np.pi * E0 * E0 * T1 * T2 * IOmTrg)
        sat_rows.append(dict(E0=E0, dir_over_E2=dir_num, pred_O_E2=pred, exact_C_half=float(0.5 * Cg),
                             delta_from_C=float(dir_num - 0.5 * Cg), delta_pred=float(-np.pi * E0 * E0 * T1 * T2 * IOmTrg)))
        print(f"  E0={E0:.1e}: DIR/E^2={dir_num:+.8f} | pred={pred:+.8f} | dev={dir_num-0.5*Cg:+.4e} (pred dev {-np.pi*E0*E0*T1*T2*IOmTrg:+.4e})")
    out["tdg_saturation_rwa"] = sat_rows

    # 3b. Cross-check TDG saturation in FULL NON-RWA time-domain Bloch equations at peak frequency w=0.30!
    print("\n=== 3b. Full Non-RWA Time-Domain Bloch Cross-Check at w=0.30 (T1=T2=200) ===")
    T1b, T2b = 200.0, 200.0
    w_res = 0.30
    Tc_res = 2.0 * np.pi / w_res
    dt_res = Tc_res / 120.0
    tt_res = 60.0 * Tc_res  # ~1256 a.u. > 6 * T1
    Nt_res = int(round(tt_res / dt_res))
    nonrwa_rows = []
    for E0 in [1e-4, 1e-3, 3e-3, 6e-3]:
        Gp_r, Gm_r = rwa_dir_haldane(np.array([w_res]), E0, 64, a0, t1, t2, 0.0, np.pi / 2, 0.0, T1b, T2b)
        _, sxy_w = kubo_sigma_haldane(np.array([w_res]), 64, a0, t1, t2, 0.0, np.pi / 2, 0.0, 0.0, 1.0 / T2b)
        dG_kubo = float(-2.0 * sxy_w[0].imag / w_res)
        vals = {}
        for hel in [+1.0, -1.0]:
            tr, exr, eyr, jxr, jyr = simulate_haldane_convII_fast(
                64, Nt_res, dt_res, E0, w_res, 0.0, hel, a0, t1, t2, 0.0, np.pi / 2, 0.0, T2b, T1b, tt_res, 2
            )
            # Average P_abs = E . J over final 10 cycles
            n_win = 10 * 120
            p_avg = float(np.mean(exr[-n_win:] * jxr[-n_win:] + eyr[-n_win:] * jyr[-n_win:]))
            vals[hel] = p_avg / (w_res * E0 * E0)
        dG_td = vals[+1.0] - vals[-1.0]
        dG_rwa = float((Gp_r[0] - Gm_r[0]) / (E0 * E0))
        nonrwa_rows.append(dict(E0=E0, dG_td_over_E2=dG_td, dG_rwa_over_E2=dG_rwa, dG_kubo_linear=dG_kubo))
        print(f"  E0={E0:.1e}: TD dG/E^2={dG_td:+.6f} | RWA={dG_rwa:+.6f} | Kubo_lin={dG_kubo:+.6f} | TD/RWA={dG_td/dG_rwa:.4f}")
    out["tdg_saturation_nonrwa_check"] = nonrwa_rows

    # 4. Three-solver & U(1) gauge-invariance cross-check (T2=inf and T2=220, C=+1!)
    print("\n=== 4. Independent Solver & U(1) Gauge-Invariance Cross-Check (C=+1, M0=2.54*t2, phi=1.16) ===")
    w0 = 0.014; Tc = 2.0 * np.pi / w0; tt = 4.0 * Tc; dt = 2.0; Nt = int(round(tt / dt))
    Nk_g = 6
    gauge_rows = []
    for T2v in [0.0, 220.0]:
        _, _, _, jxf, jyf = simulate_haldane_convII_fast(Nk_g, Nt, dt, 0.0045, w0, 2.0, +1.0, a0, t1, t2, 2.54*t2, 1.16, 0.0, T2v, 0.0, tt, 0)
        _, jxg, jyg = simulate_haldane_general(Nk_g, Nt, dt, 0.0045, w0, 2.0, +1.0, a0, t1, t2, 2.54*t2, 1.16, 0.0, 0.0, T2v, 0.0, tt, 0, False)
        _, jxh0, jyh0 = simulate_haldane_houston_sbe(Nk_g, Nt, dt, 0.0045, w0, 2.0, +1.0, a0, t1, t2, 2.54*t2, 1.16, 0.0, T2v, tt, 0.0)
        _, jxh1, jyh1 = simulate_haldane_houston_sbe(Nk_g, Nt, dt, 0.0045, w0, 2.0, +1.0, a0, t1, t2, 2.54*t2, 1.16, 0.0, T2v, tt, 1.7)
        scale = float(np.max(np.hypot(jxf, jyf)))
        e_gen = float(np.max(np.hypot(jxf - jxg, jyf - jyg)) / scale)
        e_h0 = float(np.max(np.hypot(jxf - jxh0, jyf - jyh0)) / scale)
        e_h1 = float(np.max(np.hypot(jxf - jxh1, jyf - jyh1)) / scale)
        e_gdiff = float(np.max(np.hypot(jxh0 - jxh1, jyh0 - jyh1)) / scale)
        gauge_rows.append(dict(T2=T2v, rel_err_fast_vs_gen=e_gen, rel_err_fast_vs_houston0=e_h0,
                               rel_err_fast_vs_houston_twist=e_h1, rel_err_gauge_twist=e_gdiff))
        print(f"  T2={T2v:5.1f}: fast-vs-gen={e_gen:.3e} | fast-vs-Houston(0)={e_h0:.3e} | fast-vs-Houston(twist)={e_h1:.3e} | U(1) twist={e_gdiff:.3e}")
    out["solver_gauge_check"] = gauge_rows

    # 5. Exact Nonperturbative Decomposition (strong field, variational dk s!)
    print("\n=== 5. Exact Nonperturbative Decomposition (E0=0.015, w0=0.014, M0=0, phi=pi/2, C=+1) ===")
    dt_d = 0.25; Nt_d = int(round(6.0 * Tc / dt_d))
    td, Ct, nerr, jex, jey, jtx, jty, jdx, jdy = simulate_haldane_unitary_decomp(
        48, Nt_d, dt_d, 0.015, w0, +1.0, a0, t1, t2, 0.0, np.pi / 2, 0.0
    )
    err_split = float(np.max(np.hypot(jex - (jtx + jdx), jey - (jty + jdy))))
    rel_split = float(err_split / np.max(np.hypot(jex, jey)))
    err_C = float(np.max(np.abs(Ct - Ct[0])))
    jex_p, jex_m = harmonic_amplitudes(td, jex, jey, w0, 13)
    jtx_p, jtx_m = harmonic_amplitudes(td, jtx, jty, w0, 13)
    jdx_p, jdx_m = harmonic_amplitudes(td, jdx, jdy, w0, 13)
    decomp_harm = []
    for n in [1, 3, 5, 7, 9, 11, 13]:
        row = dict(n=n, Jex_tot=float(np.hypot(abs(jex_p[n]), abs(jex_m[n]))),
                   Jtop_tot=float(np.hypot(abs(jtx_p[n]), abs(jtx_m[n]))),
                   Jdyn_tot=float(np.hypot(abs(jdx_p[n]), abs(jdx_m[n]))))
        decomp_harm.append(row)
        print(f"  n={n:2d}: |J_ex|={row['Jex_tot']:.4e}  |J_top|={row['Jtop_tot']:.4e}  |J_dyn|={row['Jdyn_tot']:.4e}")
    print(f"  C0={Ct[0]:+.10f}, max|C(t)-C0|={err_C:.3e}, max|(|s|-1)|={nerr:.3e}, max|J_ex-(J_top+J_dyn)|={err_split:.3e} (rel {rel_split:.3e})")
    out["exact_decomposition"] = dict(C0=float(Ct[0]), max_err_C=err_C, max_norm_err=float(nerr),
                                      max_err_split=err_split, rel_err_split=rel_split, harmonics=decomp_harm)

    # 6. Asymptotic limits: (a) Adiabatic strong-A0, (b) High-frequency frozen Jacobi-Anger
    print("\n=== 6a. Adiabatic Strong-A0 Limit (w0=0.002, E0=0.002 => A0*a0=1.89) ===")
    w_ad = 0.002; E_ad = 0.002; Tc_ad = 2.0 * np.pi / w_ad; tt_ad = 12.0 * Tc_ad
    dt_ad = 2.0; Nt_ad = int(round(tt_ad / dt_ad))
    ad_rows = {}
    for hel in [+1.0, -1.0]:
        ta, exa, eya, jxa, jya = simulate_haldane_convII_fast(48, Nt_ad, dt_ad, E_ad, w_ad, 0.0, hel, a0, t1, t2, 0.0, np.pi/2, 0.0, 0.0, 0.0, tt_ad, 2)
        # Measure final 4 cycles (flat CW)
        n_win = int(round(4.0 * Tc_ad / dt_ad))
        jp, jm = harmonic_amplitudes(ta[-n_win:], jxa[-n_win:], jya[-n_win:], w_ad, 9, window="blackman")
        ep, em = harmonic_amplitudes(ta[-n_win:], exa[-n_win:], eya[-n_win:], w_ad, 3, window="blackman")
        j1 = abs(jp[1]) if hel > 0 else abs(jm[1])
        e1 = abs(ep[1]) if hel > 0 else abs(em[1])
        ratio_hall = float(j1 / e1)
        y_hi = float(np.sum(np.abs(jp[2:])**2 + np.abs(jm[2:])**2) / (j1 * j1))
        ad_rows[f"hel_{int(hel):+d}"] = dict(J1_over_E1=ratio_hall, exact_1_over_2pi=float(1/(2*np.pi)), Y_ge2_over_Y1=y_hi)
        print(f"  hel={int(hel):+d}: |J1/E1|={ratio_hall:.6f} (exact |C|/2pi={1/(2*np.pi):.6f}), Y(n>=2)/Y1={y_hi:.3e}")
    out["adiabatic_strong_A0"] = ad_rows

    print("\n=== 6b. High-Frequency Frozen Jacobi-Anger Limit (w0=3.0 >> W=0.45, A0=0.5) ===")
    w_hf = 3.0; A0_hf = 0.5; E_hf = A0_hf * w_hf; Tc_hf = 2.0 * np.pi / w_hf
    dt_hf = Tc_hf / 128.0; tt_hf = 12.0 * Tc_hf; Nt_hf = int(round(tt_hf / dt_hf))
    n_win_hf = 4 * 128
    hf_rows = []
    for eta in [0.0, 1.0, 2.0]:
        vals = {}
        for hel in [+1.0, -1.0]:
            th, _, _, jxh, jyh = simulate_haldane_convII_fast(48, Nt_hf, dt_hf, E_hf, w_hf, 0.0, hel, a0, t1, t2, 0.0, np.pi/2, eta, 0.0, 0.0, tt_hf, 2)
            jp, jm = harmonic_amplitudes(th[-n_win_hf:], jxh[-n_win_hf:], jyh[-n_win_hf:], w_hf, 7, window="blackman")
            ja_p, ja_m = jacobi_anger_frozen_current(48, A0_hf, w_hf, hel, a0, t1, t2, 0.0, np.pi/2, eta, 5)
            vals[hel] = (abs(jm[5])**2 if hel > 0 else abs(jp[5])**2, abs(ja_m)**2 if hel > 0 else abs(ja_p)**2)
        cd5_num = cd_val(vals[+1.0][0], vals[-1.0][0])
        cd5_ja = cd_val(vals[+1.0][1], vals[-1.0][1])
        hf_rows.append(dict(eta=eta, Y5p_num=vals[+1.0][0], Y5m_num=vals[-1.0][0], CD5_num=cd5_num,
                            Y5p_JA=vals[+1.0][1], Y5m_JA=vals[-1.0][1], CD5_JA=cd5_ja))
        print(f"  eta={eta:.1f}: Y5+= {vals[+1.0][0]:.4e} (JA {vals[+1.0][1]:.4e}) | CD5_num={cd5_num:+.4f} (JA {cd5_ja:+.4f})")
    out["high_freq_frozen_JA"] = hf_rows

    # 7. Exact (lambda, alpha) scaling law verification
    print("\n=== 7. Exact (lambda, alpha) Scaling Law Verification ===")
    lam, alp = 1.5, 1.3
    w_s = 0.014; E_s = 0.0045; Tc_s = 2.0 * np.pi / w_s; tt_s = 24.0 * Tc_s; dt_s = 1.0; Nt_s = int(round(tt_s / dt_s))
    ts1, _, _, jx1, jy1 = simulate_haldane_convII_fast(36, Nt_s, dt_s, E_s, w_s, 10.0, +1.0, a0, t1, t2, 0.0, np.pi/2, 0.0, 220.0, 0.0, tt_s, 0)
    # Rescaled: H -> lam * H(alp*k), so a0 -> alp*a0, t1,t2 -> lam*t1,t2, T2 -> T2/lam, w -> lam*w, E -> lam*E/alp, dt -> dt/lam, tt -> tt/lam
    ts2, _, _, jx2, jy2 = simulate_haldane_convII_fast(36, Nt_s, dt_s/lam, lam*E_s/alp, lam*w_s, 10.0, +1.0, alp*a0, lam*t1, lam*t2, 0.0, np.pi/2, 0.0, 220.0/lam, 0.0, tt_s/lam, 0)
    # Expect J2(t/lam) = (lam/alp) J1(t)
    scale_err = float(np.max(np.hypot(jx2 - (lam/alp)*jx1, jy2 - (lam/alp)*jy1)) / np.max(np.hypot(jx1, jy1)))
    # Also test fixed (E_s, w_s) with lam=1.5, alp=1.0 and lam=1.0, alp=1.3 -> CD changes!
    def run_cd57(a_u, t1_u, t2_u):
        t_a, _, _, jxp, jyp = simulate_haldane_convII_fast(36, Nt_s, dt_s, E_s, w_s, 10.0, +1.0, a_u, t1_u, t2_u, 0.0, np.pi/2, 0.0, 220.0, 0.0, tt_s, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(36, Nt_s, dt_s, E_s, w_s, 10.0, -1.0, a_u, t1_u, t2_u, 0.0, np.pi/2, 0.0, 220.0, 0.0, tt_s, 0)
        jpp, jpm = harmonic_amplitudes(t_a, jxp, jyp, w_s, 9)
        jmp, jmm = harmonic_amplitudes(t_a, jxm, jym, w_s, 9)
        return cd_val(abs(jpm[5])**2, abs(jmp[5])**2), cd_val(abs(jpp[7])**2, abs(jmm[7])**2), float(abs(jpm[5])**2)
    c_base = run_cd57(a0, t1, t2)
    c_lam = run_cd57(a0, 1.5*t1, 1.5*t2)
    c_alp = run_cd57(1.3*a0, t1, t2)
    out["scaling_law"] = dict(lam=lam, alp=alp, rel_exact_scaling_err=scale_err,
                              base=dict(CD5=c_base[0], CD7=c_base[1], Y5p=c_base[2]),
                              lam_1p5_fixed_Ew=dict(CD5=c_lam[0], CD7=c_lam[1], Y5p=c_lam[2]),
                              alp_1p3_fixed_Ew=dict(CD5=c_alp[0], CD7=c_alp[1], Y5p=c_alp[2]))
    print(f"  Exact scaling identity rel err = {scale_err:.3e}")
    print(f"  Fixed (E,w): base CD5={c_base[0]:+.4f} CD7={c_base[1]:+.4f} | lam=1.5 CD5={c_lam[0]:+.4f} CD7={c_lam[1]:+.4f} | alp=1.3 CD5={c_alp[0]:+.4f} CD7={c_alp[1]:+.4f}")

    # Save JSON
    os.makedirs("data", exist_ok=True)
    with open("data/exp1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/exp1_results.json in {time.time() - t_wall0:.1f}s")


if __name__ == "__main__":
    main()
