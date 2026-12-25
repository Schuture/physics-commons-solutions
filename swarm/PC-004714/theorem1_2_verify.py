#!/usr/bin/env python3
"""Numerical verification and bound tables for Theorems 1 & 2 (PC-004714)."""
import json
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def tmm_1d(z_eps, dz, w, c=1.0):
    k0 = w / c
    M = np.eye(2, dtype=np.complex128)
    for eps in z_eps:
        k = k0 * np.sqrt(eps + 0j)
        if abs(k * dz) < 1e-10:
            Mi = np.array([[1.0, dz], [-k**2 * dz, 1.0]], dtype=np.complex128)
        else:
            cs, sn = np.cos(k * dz), np.sin(k * dz)
            Mi = np.array([[cs, sn / k], [-k * sn, cs]], dtype=np.complex128)
        M = Mi @ M
    A = np.column_stack([M @ np.array([1.0, -1j * k0]), np.array([-1.0, -1j * k0])])
    B = np.column_stack([-M @ np.array([1.0, 1j * k0]), np.array([1.0, -1j * k0])])
    return la.solve(A, B)


def rcwa_2d_tm(eps_slices, dz, W, w, M_fourier, c=1.0):
    k0 = w / c
    ms = np.arange(-M_fourier, M_fourier + 1)
    nG = len(ms)
    ky = 2 * np.pi * ms / W
    kz_sq = k0**2 - ky**2 + 0j
    kz = np.sqrt(kz_sq)
    kz = np.where(np.imag(kz) < 0, -kz, kz)
    kz = np.where((np.abs(np.imag(kz)) < 1e-14) & (np.real(kz) < 0), -kz, kz)
    prop_idx = np.where(np.real(kz_sq) > 1e-14)[0]

    def redheffer(SA, SB):
        I = np.eye(nG, dtype=np.complex128)
        D1 = la.solve(I - SB[0] @ SA[3], I)
        D2 = la.solve(I - SA[3] @ SB[0], I)
        return (
            SA[0] + SA[1] @ D1 @ SB[0] @ SA[2],
            SA[1] @ D1 @ SB[1],
            SB[2] @ D2 @ SA[2],
            SB[3] + SB[2] @ D2 @ SA[3] @ SB[1],
        )

    Z = np.zeros((nG, nG), dtype=np.complex128)
    I = np.eye(nG, dtype=np.complex128)
    Stot = (Z, I, I, Z)
    Kz_mat = np.diag(kz)

    for eps_y in eps_slices:
        Ny = len(eps_y)
        ehat = np.fft.fft(eps_y) / Ny
        E = ehat[(ms[:, None] - ms[None, :]) % Ny]
        evals, Wmat = la.eig(k0**2 * E - np.diag(ky**2))
        q = np.sqrt(evals + 0j)
        q = np.where(np.imag(q) < 0, -q, q)
        q = np.where((np.abs(np.imag(q)) < 1e-14) & (np.real(q) < 0), -q, q)
        Pmat = np.diag(np.exp(1j * q * dz))
        Am = Kz_mat @ Wmat + Wmat @ np.diag(q)
        Bm = Kz_mat @ Wmat - Wmat @ np.diag(q)
        M_sys = np.block([[Am, Bm @ Pmat], [Bm @ Pmat, Am]])
        sol = la.solve(M_sys, np.hstack([np.vstack([2 * Kz_mat, Z]), np.vstack([Z, 2 * Kz_mat])]))
        cPL, cML = sol[:nG, :nG], sol[nG:, :nG]
        cPR, cMR = sol[:nG, nG:], sol[nG:, nG:]
        Stot = redheffer(Stot, (
            Wmat @ (cPL + Pmat @ cML) - I,
            Wmat @ (cPR + Pmat @ cMR),
            Wmat @ (Pmat @ cPL + cML),
            Wmat @ (Pmat @ cPR + cMR) - I,
        ))

    kzp = np.real(kz[prop_idx])
    sq = np.sqrt(kzp)
    S11 = (Stot[0][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S12 = (Stot[1][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S21 = (Stot[2][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    S22 = (Stot[3][np.ix_(prop_idx, prop_idx)] * sq[:, None]) / sq[None, :]
    return np.block([[S11, S12], [S21, S22]]), ms[prop_idx], kzp


def count_2d_box(k, W, L, neumann=False):
    m_max = int(np.floor(k * W / (2 * np.pi) + 1e-12))
    cnt = 0
    for m in range(-m_max, m_max + 1):
        rem = max(0.0, k**2 - (2 * np.pi * m / W)**2)
        p_max = int(np.floor(np.sqrt(rem) * L / np.pi + 1e-12))
        cnt += (p_max + 1) if neumann else p_max
    return cnt


def avg_sec_2d(NA):
    return 1.0 + NA**2 / 6.0 if NA < 1e-8 else np.arcsin(NA) / NA

def avg_sec_3d(NA):
    return 1.0 + NA**2 / 4.0 if NA < 1e-8 else 2.0 * (1.0 - np.sqrt(1.0 - NA**2)) / NA**2

def tau0_causal_min_over_Lc(F_over_L, R, NA_lens, NA_in=0.0):
    if np.isinf(F_over_L):
        s = NA_in
        c = np.sqrt(1.0 - s**2)
        t = s / c
        return np.sqrt(1.0 + R**2 * t**2) - R / c
    sgn = np.sign(F_over_L)
    F = abs(F_over_L)
    Ra = F * NA_lens / np.sqrt(1.0 - NA_lens**2)
    ys = np.linspace(-Ra, Ra, 201)
    s_ins = np.linspace(-NA_in, NA_in, 21) if NA_in > 0 else np.array([0.0])
    s_lens = ys / np.sqrt(F**2 + ys**2)
    s_out = s_ins[None, :] - sgn * s_lens[:, None]
    assert np.max(np.abs(s_out)) < 1.0, "Non-propagating exit angle!"
    c_out = np.sqrt(1.0 - s_out**2)
    t_out = s_out / c_out
    sag = sgn * (np.sqrt(F**2 + ys**2) - F)[:, None]
    vals = np.sqrt(1.0 + R**2 * t_out**2) - R / c_out + sag
    return float(np.max(vals))

def tau_bar_dev_min_over_Lc(F_over_L, R, NA_lens, NA_in=0.0, dim=2):
    tau0 = tau0_causal_min_over_Lc(F_over_L, R, NA_lens, NA_in)
    if np.isinf(F_over_L):
        asec = avg_sec_2d(NA_in) if dim == 2 else avg_sec_3d(NA_in)
        return tau0 + R * asec, tau0
    sgn = np.sign(F_over_L)
    F = abs(F_over_L)
    Ra = F * NA_lens / np.sqrt(1.0 - NA_lens**2)
    if dim == 2:
        ys = np.linspace(-Ra, Ra, 401)
        wt_y = np.ones_like(ys) / len(ys)
        s_lens = ys / np.sqrt(F**2 + ys**2)
        s_ins = np.linspace(-NA_in, NA_in, 101) if NA_in > 0 else np.array([0.0])
        wt_s = np.ones_like(s_ins) / len(s_ins)
        s_out = s_ins[None, :] - sgn * s_lens[:, None]
        asec = float(np.sum((1.0 / np.sqrt(1.0 - s_out**2)) * wt_y[:, None] * wt_s[None, :]))
        asag = float(np.sum(sgn * (np.sqrt(F**2 + ys**2) - F) * wt_y))
    else:
        rs = (np.arange(100) + 0.5) / 100.0 * Ra
        wt_r = 2 * rs / np.sum(2 * rs)
        s_lens = rs / np.sqrt(F**2 + rs**2)
        asag = float(np.sum(sgn * (np.sqrt(F**2 + rs**2) - F) * wt_r))
        if NA_in > 0:
            s_ins = np.sqrt((np.arange(40) + 0.5) / 40.0) * NA_in
            phis = (np.arange(40) + 0.5) / 40.0 * np.pi
            sr = s_lens[:, None, None]
            si = s_ins[None, :, None]
            ph = phis[None, None, :]
            so2 = (si * np.cos(ph) - sgn * sr)**2 + (si * np.sin(ph))**2
            assert np.max(so2) < 1.0, "Non-propagating 3D exit angle!"
            asec = float(np.mean(np.sum((1.0 / np.sqrt(1.0 - so2)) * wt_r[:, None, None], axis=0)))
        else:
            asec = float(np.sum((1.0 / np.sqrt(1.0 - s_lens**2)) * wt_r))
    return tau0 + R * asec - asag, tau0

def solve_bw_asymptotic(tau_bar_over_Lc, nmax, nmin=1.0, dim=2, eta=1.0, scale_Np_over_K=1.0):
    def f(b):
        wp, wm = 1.0 + b / 2.0, 1.0 - b / 2.0
        if dim == 1:
            rhs = nmax * wp - nmin * wm
        elif dim == 2:
            rhs = (np.pi / 4.0) * (nmax**2 * wp**2 - nmin**2 * wm**2)
        else:
            rhs = (2.0 / 3.0) * (nmax**3 * wp**3 - nmin**3 * wm**3)
        return eta * tau_bar_over_Lc * b - scale_Np_over_K * rhs
    if f(0.0) >= 0:
        return 0.0
    if f(2.0) <= 0:
        return 2.0
    lo, hi = 0.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def solve_bw_sp1d_oblique(tau_over_Lc, NA, nmax, nmin=1.0):
    def f(b):
        wp, wm = 1.0 + b / 2.0, 1.0 - b / 2.0
        rhs = np.sqrt(max(0.0, nmax**2 * wp**2 - NA**2)) - np.sqrt(max(0.0, nmin**2 * wm**2 - NA**2))
        return tau_over_Lc * b - rhs
    if f(0.0) >= 0:
        return 0.0
    if f(2.0) <= 0:
        return 2.0
    lo, hi = 0.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def solve_bw_finite_L_eta1(tau_bar_over_Lc, L_over_lamc, nmax, nmin=1.0, dim=2,
                           eps_tol=0.0, edge_mult=5.0, C_refl=0.0, scale_Np_over_K=1.0):
    kcL = 2 * np.pi * L_over_lamc
    delta_phi = np.arcsin(eps_tol / (1.0 - eps_tol)) if eps_tol > 0 else 0.0
    def f(b):
        wp, wm = 1.0 + b / 2.0, 1.0 - b / 2.0
        if dim == 1:
            rhs = kcL * (nmax * wp - nmin * wm) + 3 * np.pi
        elif dim == 2:
            rhs = (np.pi / 4.0) * kcL * (nmax**2 * wp**2 - nmin**2 * wm**2) + edge_mult * np.pi * wp
        else:
            rhs = (2.0 / 3.0) * kcL * (nmax**3 * wp**3 - nmin**3 * wm**3) + edge_mult * np.pi * wp**2
        lhs = tau_bar_over_Lc * kcL * b - 2 * delta_phi - C_refl
        return lhs - scale_Np_over_K * rhs
    if f(2.0) <= 0:
        return 2.0
    lo, hi = 0.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def solve_bw_thm1b_subband(L_over_lamc, R=100.0, NA=0.9, nmax=2.0, nmin=1.0,
                           eta=0.9, eps_tol=0.1, delta=0.05, edge_mult=5.0, C_w=1.322226):
    """Rigorous Theorem 1(b) 2D bound for eta < 1 using half-step shifted sin^2 sub-band
    partition of unity (Lemma 4(5)), valid for L >> R*lam_c / cos^4(theta_max)."""
    c = np.sqrt(1.0 - NA**2)
    t = NA / c
    tb = np.sqrt(1.0 + R**2 * t**2) - R / c + R * np.arcsin(NA) / NA
    kcL = 2.0 * np.pi * L_over_lamc
    h_min = (1.0 - delta) * (np.sqrt(eta) - eps_tol) - eps_tol
    assert h_min > 0.0, "Need eps_tol < (1-delta)/(2-delta) * sqrt(eta)"
    dphi = np.arcsin(eps_tol / (np.sqrt(eta) - eps_tol)) if eps_tol > 0 else 0.0
    dphi_h = np.arcsin(eps_tol / ((1.0 - delta) * (np.sqrt(eta) - eps_tol))) if eps_tol > 0 else 0.0
    db = (delta / (2.0 * np.pi)) * (c**2) * np.sqrt(1.0 / (R * L_over_lamc))

    def f(b):
        wp, wm = 1.0 + b / 2.0, 1.0 - b / 2.0
        M = max(2, int(np.ceil(2.0 * b / db)) - 1)
        scale_M = (M + 1.0) / M
        r = wp / max(1e-12, wm)
        bdry = float(quad(lambda s: 0.5 * np.log((r**2 - s**2) / (1.0 - s**2)), 0.0, 1.0, epsabs=1e-10)[0]) if r > 1.0 + 1e-12 else 0.0
        rhs = (np.pi / 4.0) * kcL * (nmax**2 * wp**2 - nmin**2 * wm**2) + edge_mult * np.pi * wp + bdry
        dmin_margin = 8.0 * np.sqrt(R / (L_over_lamc * max(1e-12, wm)))
        lhs = (tb - dmin_margin) * kcL * b - scale_M * (M * (C_w * np.log(1.0 / h_min) + 2.0 * dphi_h) + 2.0 * dphi)
        return lhs - scale_M * rhs

    if f(1.9) <= 0:
        return 1.9, max(2, int(np.ceil(2.0 * 1.9 / db)) - 1)
    lo, hi = 0.0, 1.9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    b_sol = 0.5 * (lo + hi)
    M_sol = max(2, int(np.ceil(2.0 * b_sol / db)) - 1)
    return float(b_sol), int(M_sol)

def sm_bw(R, NA, nmax, vgx_mode="sin"):
    eta_max = nmax**2 - 1.0
    vgx = 1.0 if vgx_mode == "c" else NA
    d = max(R * NA - vgx, 0.0)
    return np.inf if d == 0 else (eta_max / (2 * np.sqrt(3))) * np.sqrt(1 - NA**2) * vgx / d

def pm_bw(F_over_L, NA, nmax):
    eta_max = nmax**2 - 1.0
    return (eta_max / (2 * np.sqrt(3))) * (1.0 / F_over_L) * np.sqrt(1 - NA**2) / (1.0 - np.sqrt(1 - NA**2))


def main():
    results = {}

    print("=== 1. 1D Verification (Causal Lorentz-Dispersive & Negative-eps Slabs) ===")
    w1, w2 = 1.9, 2.1
    ws = np.linspace(w1, w2, 2001)
    f_lo, f_hi = 2.0, 2.0
    eps_disp = lambda w: 1.0 + f_lo / (1.0 - w**2) + f_hi / (9.0 - w**2)
    e1, e2 = eps_disp(w1), eps_disp(w2)
    n1, n2 = np.sqrt(max(0.0, e1)), np.sqrt(max(0.0, e2))

    phi_t = np.unwrap([np.angle(tmm_1d([eps_disp(w)], 10.0, w)[1, 0]) for w in ws])
    dphi = phi_t[-1] - phi_t[0]
    bnd = (n2 * w2 - n1 * w1) * 10.0 + 3 * np.pi
    print(f"  Causal Lorentz L=10:  eps=[{e1:.3f},{e2:.3f}], dphi={dphi:.3f}, bnd={bnd:.3f}, ratio={dphi/bnd:.4f}")
    assert dphi <= bnd

    ws_b = np.linspace(w1, w2, 10001)
    phi_b = np.unwrap([np.angle(tmm_1d([eps_disp(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_b = phi_b[-1] - phi_b[0]
    bnd_b = (n2 * w2 - n1 * w1) * 100.0 + 3 * np.pi
    print(f"  Causal Lorentz L=100: dphi={dphi_b:.3f}, bnd={bnd_b:.3f}, ratio={dphi_b/bnd_b:.4f}")
    assert dphi_b <= bnd_b

    # Swept uniform slab matching Miller-Monticone 2026 p.143: eps sweeps 1-eta to 1+eta across [w1,w2]
    # Note: realize via Lorentz poles just outside [1.9, 2.1] at w_lo = 1.7, w_hi = 2.3!
    f_s = 0.08
    eps_sw = lambda w: 1.0 + f_s / (1.7**2 - w**2) + f_s / (2.3**2 - w**2)
    es1, es2 = eps_sw(w1), eps_sw(w2)
    # Wait: symmetric poles make eps(1.9) == eps(2.1)! Use asymmetric poles: strong pole just BELOW w1?
    # No, d(eps)/dw > 0 everywhere! Wait: f_s/(w_p^2 - w^2) increases with w BOTH below w_p AND above w_p!
    # Check: d/dw(1/(w_p^2 - w^2)) = +2w/(w_p^2 - w^2)^2 > 0!
    print(f"  Symmetric-pole sweep: eps(1.9)={es1:.3f}, eps(2.1)={es2:.3f}, eps_mid={eps_sw(2.0):.3f}")
    phi_sw = np.unwrap([np.angle(tmm_1d([eps_sw(w)], 100.0, w)[1, 0]) for w in ws_b])
    dphi_sw = phi_sw[-1] - phi_sw[0]
    bnd_sw = (np.sqrt(es2) * w2 - np.sqrt(es1) * w1) * 100.0 + 3 * np.pi
    print(f"  Symmetric-pole L=100: dphi={dphi_sw:.3f}, bnd={bnd_sw:.3f}, ratio={dphi_sw/bnd_sw:.4f}")
    assert dphi_sw <= bnd_sw

    # Negative-eps Lorentz slab test
    f_lo2, f_hi2 = 4.0, 2.0
    e_n = [1.0 + f_lo2 / (1.0 - w**2) + f_hi2 / (9.0 - w**2) for w in ws]
    phi_n = np.unwrap([np.angle(tmm_1d([e], 1.0, w)[1, 0]) for e, w in zip(e_n, ws)])
    dphi_n = phi_n[-1] - phi_n[0]
    bnd_n = (np.sqrt(max(0.0, max(e_n))) * w2 - np.sqrt(max(0.0, min(e_n))) * w1) * 1.0 + 3 * np.pi
    print(f"  Negative-eps Lorentz L=1: eps=[{min(e_n):.3f},{max(e_n):.3f}], dphi={dphi_n:.3f}, bnd={bnd_n:.3f}")
    assert dphi_n <= bnd_n
    results["1d_lorentz"] = {
        "L10_ratio": float(dphi / bnd), "L100_ratio": float(dphi_b / bnd_b),
        "swept_L100_ratio": float(dphi_sw / bnd_sw), "swept_eps": [float(es1), float(es2)],
        "eps_min": float(e1), "eps_max": float(e2),
        "neg_eps_range": [float(min(e_n)), float(max(e_n))], "neg_eps_dphi": float(dphi_n), "neg_eps_bnd": float(bnd_n),
    }

    print("\n=== 2. Exact Wigner-Smith Q_+ = Q - Q_bdry Check (PEC Air Gap) ===")
    w_t, eps_fd, L_gap = 2.0, 1e-7, 0.25
    for s_th in [0.0, 0.6, 0.9]:
        ky_c = w_t * s_th
        kz_m = lambda w: np.sqrt(w**2 - ky_c**2)
        r_m = lambda w: -np.exp(2j * kz_m(w) * L_gap)
        Q_m = np.imag(np.conj(r_m(w_t)) * (r_m(w_t + eps_fd) - r_m(w_t - eps_fd)) / (2 * eps_fd))
        Qb_m = (w_t / kz_m(w_t)**2) * np.imag(np.conj(r_m(w_t)))
        U_exact = (w_t / kz_m(w_t)) * 4.0 * (0.5 * L_gap - np.sin(2 * kz_m(w_t) * L_gap) / (4 * kz_m(w_t)))
        err = abs((Q_m - Qb_m) - U_exact)
        print(f"  PEC gap sin(th)={s_th}: Q={Q_m:.6f}, Qb={Qb_m:.6f}, Q-Qb={Q_m-Qb_m:.6f}, U_exact={U_exact:.6f}, err={err:.2e}")
        assert err < 1e-8

    print("\n=== 3. 2D RCWA Convergence Table (W=12, L=2.5, w=2.2) ===")
    W, L, Ny = 12.0, 2.5, 128
    ys = np.linspace(0, W, Ny, endpoint=False)
    def make_eps(Nz):
        return [np.clip(3.0 + 1.5*np.cos(2*np.pi*ys/W + 0.7*(s+0.5)/Nz*4) + 1.0*np.sin(4*np.pi*ys/W - 0.5*(s+0.5)/Nz*4), 1.0, 6.0) for s in range(Nz)]
    S_ref, mp_ref, _ = rcwa_2d_tm(make_eps(20), L / 20, W, 2.2, 18)
    conv_rows = []
    print(f"  {'M_f':>4s} {'Nz':>4s} | {'unit_err':>9s} {'recip_err':>9s} {'det_err':>9s} {'||S-S_ref||':>11s}")
    for M_f, Nz in [(6, 4), (8, 4), (10, 8), (12, 8), (14, 12), (16, 16), (18, 20)]:
        S, mp, _ = rcwa_2d_tm(make_eps(Nz), L / Nz, W, 2.2, M_f)
        Np = len(mp)
        T = S[Np:, :Np]
        P_flip = np.zeros((Np, Np))
        for i, m in enumerate(mp):
            P_flip[i, np.where(mp == -m)[0][0]] = 1.0
        P2 = la.block_diag(P_flip, P_flip)
        ue = float(la.norm(S.conj().T @ S - np.eye(2 * Np)))
        re = float(la.norm(S - P2 @ S.T @ P2))
        de = float(abs(np.linalg.det(S) - ((-1)**Np) * np.linalg.det(T) / np.conj(np.linalg.det(T))))
        se = float(la.norm(S - S_ref))
        print(f"  {M_f:4d} {Nz:4d} | {ue:9.2e} {re:9.2e} {de:9.2e} {se:11.2e}")
        conv_rows.append({"M_f": M_f, "Nz": Nz, "unit_err": ue, "recip_err": re, "det_err": de, "S_err_vs_ref": se})
    results["rcwa_conv"] = conv_rows

    print("\n=== 4. 2D Inhomogeneous Lorentz-Dispersive Slab w/ Wood Anomalies ===")
    eps_base_2d = make_eps(4)
    f_l, f_h = 0.25, 1.0
    w1_2, w2_2 = 1.4, 2.8
    ws_2 = np.linspace(w1_2, w2_2, 561)
    wood = [2 * np.pi * m / W for m in range(1, 10)]
    prev_det, acc, emin_2, emax_2, max_det_err2 = None, 0.0, 1e9, -1e9, 0.0
    for w in ws_2:
        if any(abs(w - w0) < 2e-4 for w0 in wood):
            continue
        disp = f_l / (1.0 - w**2) + f_h / (16.0 - w**2)
        es = [e + disp for e in eps_base_2d]
        emin_2 = min(emin_2, min(np.min(e) for e in es))
        emax_2 = max(emax_2, max(np.max(e) for e in es))
        S, mp, _ = rcwa_2d_tm(es, L / 4, W, w, 10)
        Np = len(mp)
        T = S[Np:, :Np]
        dS = np.linalg.det(S)
        max_det_err2 = max(max_det_err2, abs(dS - ((-1)**Np) * np.linalg.det(T) / np.conj(np.linalg.det(T))))
        if prev_det is None:
            acc = np.angle(dS); start_ang = acc
        else:
            acc += np.angle(dS / prev_det)
        prev_det = dS
    d_arg = acc - start_ang
    Np1 = 2 * int(np.floor(w1_2 * W / (2 * np.pi))) + 1
    Np2 = 2 * int(np.floor(w2_2 * W / (2 * np.pi))) + 1
    NN2 = count_2d_box(w2_2 * np.sqrt(emax_2), W, L, neumann=True)
    ND1 = count_2d_box(w1_2 * np.sqrt(max(0.0, emin_2)), W, L, neumann=False)
    bnd_2d = 2 * np.pi * (NN2 - ND1 + 5 * Np2 - 3 * Np1)
    print(f"  eps in [{emin_2:.3f}, {emax_2:.3f}], Np: {Np1}->{Np2}, max_det_err={max_det_err2:.2e}")
    print(f"  d_arg_det/(2pi) = {d_arg/(2*np.pi):.3f}  <=  NN2-ND1={NN2-ND1}  <=  bnd/(2pi)={bnd_2d/(2*np.pi):.1f}")
    assert d_arg <= bnd_2d
    results["2d_lorentz_wood"] = {
        "eps_min": float(emin_2), "eps_max": float(emax_2), "d_arg_over_2pi": float(d_arg / (2 * np.pi)),
        "NN2_minus_ND1": int(NN2 - ND1), "bnd_over_2pi": float(bnd_2d / (2 * np.pi)), "max_det_err": float(max_det_err2),
    }

    print("\n=== 5. Universal Causal Reflection Delay Lemma Constants ===")
    I_out, _ = quad(lambda x: np.sin(np.pi * x)**2 * (1/x + 1/(1-x)), 0, 1, epsabs=1e-12)
    print(f"  I_out = {I_out:.8f},  I_out/(2*pi) = {I_out/(2*np.pi):.8f},  I_out/(2*pi*e) = {I_out/(2*np.pi*np.e):.8f}")
    cin_conv = []
    for n in [100, 200, 400, 800, 1200]:
        u = (np.arange(n) + 0.5) / n
        x = 0.5 * (1.0 - np.cos(np.pi * u))
        wx = 0.5 * np.pi * np.sin(np.pi * u) / n
        psi = np.sin(np.pi * x)
        dpsi = np.pi * np.cos(np.pi * x)
        X, Y = np.meshgrid(x, x, indexing="ij")
        PX, PY = np.meshgrid(psi, psi, indexing="ij")
        WX, WY = np.meshgrid(wx, wx, indexing="ij")
        diff = X - Y
        diag = np.abs(diff) < 1e-13
        ratio = np.where(diag, 1.0, np.log(PX / PY) / np.where(diag, 1.0, diff))
        if np.any(diag):
            ratio[diag] = dpsi / psi
        c_vec = float(np.sum(2 * (PX**2 + PY**2) * ratio**2 * WX * WY) / (16 * np.pi))
        c_scl = float(np.sum((PX + PY)**2 * ratio**2 * WX * WY) / (16 * np.pi))
        print(f"  cosine-grid n={n:4d}: C_in_scalar={c_scl:.6f}, C_in_vector={c_vec:.6f}")
        cin_conv.append({"n": n, "C_in_scalar": c_scl, "C_in_vector": c_vec})
    # Compute H[w'] causal chord-delay constant C_w for w(x) = sin^2(pi*x)
    def K_hw(y):
        val, _ = quad(
            lambda x: (np.sin(2 * np.pi * x) - np.sin(2 * np.pi * y)) / (y - x) if abs(x - y) > 1e-12 else -2 * np.pi * np.cos(2 * np.pi * y),
            0.0, 1.0, epsabs=1e-11, limit=200
        )
        return val + np.sin(2 * np.pi * y) * np.log(y / (1.0 - y))
    ys_hw = np.linspace(1e-6, 1.0 - 1e-6, 2001)
    ks_hw = np.array([K_hw(y) for y in ys_hw])
    C_w = float(np.trapezoid(np.maximum(0.0, ks_hw), ys_hw))
    print(f"  Causal chord-delay H[w'] constant C_w = {C_w:.6f} (int K = {np.trapezoid(ks_hw, ys_hw):.6f}, I_out/pi = {I_out/np.pi:.6f})")
    results["causal_refl_constants"] = {"I_out": float(I_out), "C_in_conv": cin_conv, "C_w_hw": C_w}

    print("\n=== 6. Comparison Table: Metalens-Spaceplate Bounds (nmax=2, eta=1, eps=0, L>>lambda_c) ===")
    Rs = np.array([1, 1.5, 2, 3, 5, 10, 20, 40, 70, 100, 150, 200, 300, 500, 1000], dtype=float)
    F_L, NA_lens, NA_in_comb = 100.0, 0.5, 0.3
    pm_val = pm_bw(F_L, NA_lens, 2.0)

    b_sp_sm_sin = [sm_bw(R, 0.5, 2.0, "sin") for R in Rs]
    b_sp_sm_c = [sm_bw(R, 0.5, 2.0, "c") for R in Rs]
    b_sp_1d = [solve_bw_sp1d_oblique(np.sqrt(1 + R**2 * (0.5/np.sqrt(0.75))**2), 0.5, 2.0, 1.0) for R in Rs]
    b_sp_2d_full = [solve_bw_asymptotic(tau_bar_dev_min_over_Lc(np.inf, R, 0.0, 0.999, dim=2)[0], 2.0, 1.0, dim=2) for R in Rs]
    b_sp_3d_full = [solve_bw_asymptotic(tau_bar_dev_min_over_Lc(np.inf, R, 0.0, 0.999, dim=3)[0], 2.0, 1.0, dim=3) for R in Rs]
    b_sp_2d_exact1 = solve_bw_asymptotic(100.0 * (np.pi / 2.0), 2.0, 1.0, dim=2)
    b_sp_3d_exact1 = solve_bw_asymptotic(100.0 * 2.0, 2.0, 1.0, dim=3)
    print(f"  Exact NA->1 asymptotic at R=100, nmax=2: 2D={b_sp_2d_exact1:.5f} (NA=0.999: {b_sp_2d_full[list(Rs).index(100.0)]:.5f}), "
          f"3D={b_sp_3d_exact1:.5f} (NA=0.999: {b_sp_3d_full[list(Rs).index(100.0)]:.5f})")
    results["exact_NA1_R100"] = {"2D_exact_NA1": float(b_sp_2d_exact1), "3D_exact_NA1": float(b_sp_3d_exact1)}

    b_comb_2d_k_gen, b_comb_2d_k_eta1, b_comb_2d_norm, tau_comb_norm, tau0_comb_list = [], [], [], [], []
    b_comb_3d_k_gen, b_comb_3d_k_eta1 = [], []
    for R in Rs:
        tb_norm, t0_norm = tau_bar_dev_min_over_Lc(F_L, R, NA_lens, 0.0, dim=2)
        tb_k, _ = tau_bar_dev_min_over_Lc(F_L, R, NA_lens, NA_in_comb, dim=2)
        tb_k3, _ = tau_bar_dev_min_over_Lc(F_L, R, NA_lens, NA_in_comb, dim=3)
        tau_comb_norm.append(tb_norm)
        tau0_comb_list.append(t0_norm)
        b_comb_2d_norm.append(solve_bw_asymptotic(tb_norm, 2.0, 1.0, dim=2))
        # General Theorem 2 (left-incidence only, w=sin^2): factor 4*(N_p/K) on RHS
        b_comb_2d_k_gen.append(solve_bw_asymptotic(tb_k, 2.0, 1.0, dim=2, scale_Np_over_K=4.0 / NA_in_comb))
        b_comb_3d_k_gen.append(solve_bw_asymptotic(tb_k3, 2.0, 1.0, dim=3, scale_Np_over_K=4.0 / NA_in_comb**2))
        # Exact eta=1, eps=0 reciprocal corollary (left+right orthonormal, w=1): factor 1*(N_p/K) on RHS
        b_comb_2d_k_eta1.append(solve_bw_asymptotic(tb_k, 2.0, 1.0, dim=2, scale_Np_over_K=1.0 / NA_in_comb))
        b_comb_3d_k_eta1.append(solve_bw_asymptotic(tb_k3, 2.0, 1.0, dim=3, scale_Np_over_K=1.0 / NA_in_comb**2))

    # Also pure diverging lens (F/L = -100, NA_lens = 0.5)
    tb_neg_1, _ = tau_bar_dev_min_over_Lc(-F_L, 1.0, NA_lens, 0.0, dim=2)
    tb_neg_100, _ = tau_bar_dev_min_over_Lc(-F_L, 100.0, NA_lens, 0.0, dim=2)
    print(f"  Diverging lens F/L=-100, NA=0.5: R=1 tau_bar={tb_neg_1:.2f} L/c, R=100 tau_bar={tb_neg_100:.2f} L/c")

    print(f"  Pure Lens PM(2020) (F/L=100, NA=0.5, nmax=2): {pm_val:.4f}")
    print(f"  {'R':>6s} {'RL/F':>5s} | {'SM(sin)':>7s} {'Casc':>7s} | {'SP-1D':>6s} {'SP-2Df':>6s} {'SP-3Df':>6s} | {'tau_avg':>7s} {'C2D-g':>6s} {'C2D-e1':>6s}")
    table_rows = []
    for i, R in enumerate(Rs):
        casc = min(pm_val, b_sp_sm_sin[i])
        print(f"  {R:6.1f} {R/F_L:5.2f} | {b_sp_sm_sin[i]:7.4f} {casc:7.4f} | {b_sp_1d[i]:6.4f} {b_sp_2d_full[i]:6.4f} {b_sp_3d_full[i]:6.4f} | {tau_comb_norm[i]:7.2f} {b_comb_2d_k_gen[i]:6.4f} {b_comb_2d_k_eta1[i]:6.4f}")
        table_rows.append({
            "R": float(R), "RL_over_F": float(R / F_L),
            "SM_sin": float(b_sp_sm_sin[i]), "SM_c": float(b_sp_sm_c[i]), "cascaded": float(casc),
            "SP_1D_oblique": float(b_sp_1d[i]), "SP_2D_fullNA": float(b_sp_2d_full[i]), "SP_3D_fullNA": float(b_sp_3d_full[i]),
            "tau_avg_norm_over_Lc": float(tau_comb_norm[i]), "tau0_norm_over_Lc": float(tau0_comb_list[i]),
            "comb_2D_NAin0_ref": float(b_comb_2d_norm[i]),
            "comb_2D_NAin03_Thm2_gen_4x": float(b_comb_2d_k_gen[i]),
            "comb_2D_NAin03_Thm2_eta1_1x": float(b_comb_2d_k_eta1[i]),
            "comb_3D_NAin03_Thm2_gen_4x": float(b_comb_3d_k_gen[i]),
            "comb_3D_NAin03_Thm2_eta1_1x": float(b_comb_3d_k_eta1[i]),
        })
    results["comparison_table"] = table_rows

    tau_dev0 = [tau0_comb_list[i] + Rs[i] for i in range(len(Rs))]
    assert all(tau_dev0[i+1] > tau_dev0[i] for i in range(len(Rs)-1))
    print(f"  Verified strict monotonicity of tau_dev_min(0): {tau_dev0[0]:.2f} -> {tau_dev0[-1]:.2f} L/c")

    print("\n=== 7. Finite-L & Tolerance Sensitivity (2D Thm 1(a) eta=1, NA=0.999 & Thm 1(b) sub-band eta<1, NA=0.9) ===")
    tol_rows = []
    tb_sp2, _ = tau_bar_dev_min_over_Lc(np.inf, 100.0, 0.0, 0.999, dim=2)
    for L_lam in [10, 50, 200, 1000]:
        for eps_t in [0.0, 0.1, 0.2]:
            bw = solve_bw_finite_L_eta1(tb_sp2, L_lam, 2.0, 1.0, dim=2, eps_tol=eps_t, edge_mult=5.0)
            print(f"  Thm 1(a) L/lam_c={L_lam:4d}, NA=0.999, eta=1.0, eps={eps_t:.1f}: dw/wc <= {bw:.5f}")
            tol_rows.append({"theorem": "1a", "L_over_lamc": L_lam, "NA": 0.999, "eta": 1.0, "eps": eps_t, "bw_upper": float(bw)})
    tb_sp2_09, _ = tau_bar_dev_min_over_Lc(np.inf, 100.0, 0.0, 0.9, dim=2)
    b_ref_09 = solve_bw_asymptotic(tb_sp2_09, 2.0, 1.0, dim=2)
    print(f"  Ref Thm 1(a) asymp. L->inf, NA=0.9, eta=1.0, eps=0.0: dw/wc <= {b_ref_09:.5f}")
    subband_rows = []
    for L_lam in [1e4, 1e5, 1e6, 1e8]:
        for eta, eps_t in [(0.9, 0.1), (0.8, 0.2)]:
            bw, M_s = solve_bw_thm1b_subband(L_lam, R=100.0, NA=0.9, nmax=2.0, nmin=1.0,
                                             eta=eta, eps_tol=eps_t, delta=0.05, edge_mult=5.0, C_w=C_w)
            print(f"  Thm 1(b) L/lam_c={L_lam:.0e}, NA=0.9, eta={eta:.1f}, eps={eps_t:.1f}: dw/wc <= {bw:.5f} (M_sub={M_s})")
            subband_rows.append({"theorem": "1b_subband", "L_over_lamc": float(L_lam), "NA": 0.9, "delta": 0.05,
                                 "eta": eta, "eps": eps_t, "M_sub": M_s, "bw_upper": float(bw)})
    results["finite_L_tol_eta1"] = tol_rows
    results["thm1b_subband_NA09"] = {"ref_eta1_asymp": float(b_ref_09), "rows": subband_rows}

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    ax = axes[0]
    ax.loglog(Rs, b_sp_1d, "k-o", ms=4, label="Exact 1D Thm 1 (causal, NA=0.5)")
    ax.loglog(Rs, b_sp_sm_c, "k--", label="Shastri-Monticone 2022 ($v_{gx}\\to c$)")
    ax.loglog(Rs, b_sp_sm_sin, "k:", label="Shastri-Monticone 2022 ($v_{gx}=c\\sin\\alpha$)")
    ax.loglog(Rs, b_sp_2d_full, "b-s", ms=4, label="Exact 2D Thm 1 (full NA, vol.)")
    ax.loglog(Rs, b_sp_3d_full, "r-^", ms=4, label="Asymp. 3D Thm 1 (full NA, vol.)")
    ax.axhline(pm_val, color="gray", ls="-.", label=f"Presutti-Monticone 2020 ($F/L={int(F_L)}$)")
    ax.axvline(F_L, color="green", ls=":", alpha=0.7, label="$RL = F$")
    ax.set_xlabel("Space compression ratio $R = L_{\\mathrm{eff}}/L$")
    ax.set_ylabel("Fractional bandwidth upper bound $\\Delta\\omega/\\omega_c$")
    ax.set_title("Pure Spaceplate & Cascaded Ref. ($n_{\\max}=2, n_{\\min}=1$)")
    ax.set_ylim(3e-4, 2.5)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower left")

    ax2 = axes[1]
    ax2.loglog(Rs, tau_comb_norm, "b-o", ms=4, label="$\\bar{\\tau}_{\\mathrm{dev,min}}/(L/c)$ (normal inc.)")
    ax2.loglog(Rs, tau_dev0, "r-s", ms=4, label="$\\tau_{\\mathrm{dev,min}}(0)/(L/c)$ (center ray)")
    naive_spread = np.abs(Rs / F_L - 1.0) * F_L * (1.0 / np.sqrt(1 - NA_lens**2) - 1.0)
    ax2.loglog(Rs, np.maximum(naive_spread, 0.05), "k--", label="Naive $|\\tau_{\\mathrm{ref}}(R_a)-\\tau_{\\mathrm{ref}}(0)|/(L/c)$")
    ax2.axvline(F_L, color="green", ls=":", alpha=0.7, label="$RL = F$ (focus at exit)")
    ax2.set_xlabel("Space compression ratio $R = L_{\\mathrm{eff}}/L$")
    ax2.set_ylabel("Required delay / $(L/c)$")
    ax2.set_title("Causal Delay vs. Naive Delay Spread ($F/L=100, \\mathrm{NA}=0.5$)")
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(fontsize=8, loc="upper left")

    plt.tight_layout()
    plt.savefig("submission/PC-004714/bounds_comparison.png", dpi=160)
    with open("submission/PC-004714/theorem1_2_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved submission/PC-004714/bounds_comparison.png and theorem1_2_results.json")


if __name__ == "__main__":
    main()
