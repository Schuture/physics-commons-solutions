#!/usr/bin/env python3
"""
Exact azimuthal m-block SVD analysis of the free-space vector Maxwell
aperture-to-focal-region operator T.

Computes and verifies:
  1. Exact trace/Weyl sum rules and independent analytic Lommel-Gram cross-check.
  2. Convergence tables in (Nq, Nr, m_max) plus a finer resolution beyond relied-on.
  3. Polarization-dependent Shannon/Weyl laws + exact m=0 TE/TM (longitudinal Ez)
     subleading trace shift + exact O(c NA^2) second-moment polarization-coupling
     deficit kappa_2(NA) (with paraxial limit 4/(3 pi^2)).
  4. Matrix-valued Widom-Sobolev asymptotic log-transition law (Bollmann & Muller,
     JFA 2024 / arXiv:2311.06036) for amplitude norm (NA < 1 and NA = 1),
     power norm (NA < 1), and 4pi double-cone (coupled in-plane par + decoupled pz,
     3 distinct symbol eigenvalue branches, NA < 1).
  5. Universal grazing-edge scaling law lambda_n^(m)(a) ~ (a^2 - m^2)^{1/4} mu_n^edge
     for the power-normalized disk operator at NA = 1 (where the symbol is singular).
  6. 3D ball (exact VSW decomposition at 4pi + cap check) and thin cylinder
     B_a x [-h, h] regularization of the NA = 1 grazing edge.
  7. Shannon channel capacity via water-filling and equal allocation across SNR
     and NA (plus explicit comparison with Weyl/Widom-Sobolev capacity formulas).

Usage (single-threaded):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-003611/spectral_analysis.py
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import json
import time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv, spherical_jn
from scipy.linalg import svdvals, eigvalsh

OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def disk_svd_m(m, a, NA, Nq, Nr, mode="vec_pow", return_vectors=False):
    """Exact SVD eigenvalues lambda_n = sigma_n^2 for azimuthal order m on disk B_a."""
    th0 = np.arcsin(NA) if NA < 1.0 else np.pi / 2.0
    xt, wt = leggauss(Nq)
    th = 0.5 * th0 * (xt + 1.0)
    wt = 0.5 * th0 * wt
    st, ct = np.sin(th), np.cos(th)

    xr, wr = leggauss(Nr)
    rho = 0.5 * a * (xr + 1.0)
    wr = 0.5 * a * wr
    sr = np.sqrt(rho * wr)

    arg = np.outer(rho, st)
    Jm = jv(m, arg)

    if mode in ("scalar_amp", "scalar_pow"):
        sa = np.sqrt(wt * st * ct) if mode == "scalar_amp" else np.sqrt(wt * st)
        B = (sr[:, None] * Jm) * sa[None, :]
    elif mode in ("m0_te_amp", "m0_te_pow"):
        sa = np.sqrt(wt * st * ct) if "amp" in mode else np.sqrt(wt * st)
        B = (sr[:, None] * jv(1, arg)) * sa[None, :]
    elif mode in ("m0_tm_amp", "m0_tm_pow"):
        sa = np.sqrt(wt * st * ct) if "amp" in mode else np.sqrt(wt * st)
        B = np.empty((2 * Nr, Nq))
        B[:Nr, :] = -(sr[:, None] * jv(1, arg)) * (ct * sa)[None, :]
        B[Nr:, :] = (sr[:, None] * Jm) * (st * sa)[None, :]
    elif mode in ("vec_amp", "vec_pow"):
        Jm1 = jv(m - 1, arg)
        Jp1 = jv(m + 1, arg)
        sa = np.sqrt(wt * st * ct) if mode == "vec_amp" else np.sqrt(wt * st)
        inv_s2 = 1.0 / np.sqrt(2.0)
        B = np.empty((3 * Nr, 2 * Nq))
        B[:Nr, :Nq] = -inv_s2 * (sr[:, None] * Jm1) * sa[None, :]
        B[Nr:2 * Nr, :Nq] = -inv_s2 * (sr[:, None] * Jp1) * sa[None, :]
        B[2 * Nr:, :Nq] = 0.0
        B[:Nr, Nq:] = inv_s2 * (sr[:, None] * Jm1) * (ct * sa)[None, :]
        B[Nr:2 * Nr, Nq:] = -inv_s2 * (sr[:, None] * Jp1) * (ct * sa)[None, :]
        B[2 * Nr:, Nq:] = (sr[:, None] * Jm) * (st * sa)[None, :]
    elif mode.startswith("4pi_"):
        sa = np.sqrt(wt * st * ct) if "amp" in mode else np.sqrt(wt * st)
        Jm1 = jv(m - 1, arg)
        Jp1 = jv(m + 1, arg)
        if mode.endswith("_par"):
            # Exact coupled in-plane (E_+, E_-) block for 4pi double-cone:
            # s-even and p-odd share the (E_+, E_-) target subspace and couple for |m| >= 1.
            B = np.empty((2 * Nr, 2 * Nq))
            B[:Nr, :Nq] = (sr[:, None] * Jm1) * sa[None, :]
            B[Nr:, :Nq] = (sr[:, None] * Jp1) * sa[None, :]
            B[:Nr, Nq:] = (sr[:, None] * Jm1) * (ct * sa)[None, :]
            B[Nr:, Nq:] = -(sr[:, None] * Jp1) * (ct * sa)[None, :]
        elif mode.endswith("_pz"):
            # p-even (pure E_z) is strictly orthogonal to (E_+, E_-) in target space.
            B = np.sqrt(2.0) * (sr[:, None] * Jm) * (st * sa)[None, :]
        else:
            raise ValueError(mode)
    else:
        raise ValueError(mode)

    if return_vectors:
        U, s, Vt = np.linalg.svd(B, full_matrices=False)
        return s ** 2, U, Vt
    return svdvals(B) ** 2


def lommel_integral(n, xi1, xi2, a):
    """Exact analytic Lommel integral int_0^a rho J_n(rho*xi1) J_n(rho*xi2) d rho."""
    xi1, xi2 = np.broadcast_arrays(xi1, xi2)
    diff = xi1 ** 2 - xi2 ** 2
    out = np.empty_like(diff)
    mask = np.abs(diff) > 1e-12 * np.maximum(1.0, xi1 ** 2 + xi2 ** 2)
    x1m, x2m = xi1[mask], xi2[mask]
    out[mask] = a * (x2m * jv(n, a * x1m) * jv(n - 1, a * x2m)
                     - x1m * jv(n - 1, a * x1m) * jv(n, a * x2m)) / diff[mask]
    x1d = xi1[~mask]
    out[~mask] = 0.5 * a ** 2 * (jv(n, a * x1d) ** 2 - jv(n - 1, a * x1d) * jv(n + 1, a * x1d))
    return out


def disk_lommel_gram_m(m, a, NA, Nq, mode="vec_pow"):
    """Independent algorithm: angular Gram matrix T_m^dagger T_m using exact Lommel integrals."""
    th0 = np.arcsin(NA) if NA < 1.0 else np.pi / 2.0
    xt, wt = leggauss(Nq)
    th = 0.5 * th0 * (xt + 1.0)
    wt = 0.5 * th0 * wt
    st, ct = np.sin(th), np.cos(th)
    sa = np.sqrt(wt * st * ct) if "amp" in mode else np.sqrt(wt * st)
    xi1, xi2 = st[:, None], st[None, :]
    Lm = lommel_integral(m, xi1, xi2, a)
    Lm1 = lommel_integral(m - 1, xi1, xi2, a)
    Lp1 = lommel_integral(m + 1, xi1, xi2, a)
    G = np.empty((2 * Nq, 2 * Nq))
    W = np.outer(sa, sa)
    G[:Nq, :Nq] = 0.5 * (Lm1 + Lp1) * W
    G[:Nq, Nq:] = 0.5 * (-Lm1 + Lp1) * ct[None, :] * W
    G[Nq:, :Nq] = 0.5 * (-Lm1 + Lp1) * ct[:, None] * W
    G[Nq:, Nq:] = (0.5 * (Lm1 + Lp1) * np.outer(ct, ct) + Lm * np.outer(st, st)) * W
    return np.maximum(eigvalsh(G)[::-1], 0.0)


def full_disk_spectrum(a, NA, Nq, Nr, mode, m_max=None):
    """Assemble full spectrum across m in [-m_max, m_max] exploiting exact +/-m degeneracy."""
    c = a * NA
    auto_stop = m_max is None
    if m_max is None:
        m_max = int(c) + 35
    chunks = [disk_svd_m(0, a, NA, Nq, Nr, mode)]
    m_used = 0
    for m in range(1, m_max + 1):
        em = disk_svd_m(m, a, NA, Nq, Nr, mode)
        chunks.append(em)
        chunks.append(em)
        m_used = m
        if auto_stop and m > c + 15 and em[0] < 1e-16:
            break
    return np.sort(np.concatenate(chunks))[::-1], m_used


def A_func(h_fn, b=1.0, n_quad=600):
    """Widom-Sobolev kernel A(h; b) = (1/(2pi)^2) int_0^1 [h(tb) - t h(b)] / [t(1-t)] dt."""
    xs, ws = leggauss(n_quad)
    t = 0.5 * (xs + 1.0)
    wt = 0.5 * ws
    f = (h_fn(t * b) - t * h_fn(b)) / (t * (1.0 - t))
    return float(np.sum(wt * f) / (4.0 * np.pi ** 2))


def weyl_vec_pow(h_fn, a, NA, n_quad=600):
    """Weyl term a^2 * int_{cos(th0)}^1 h(1/u) * u du for power-normalized disk."""
    u0 = np.sqrt(1.0 - NA ** 2) if NA < 1.0 else 0.0
    xs, ws = leggauss(n_quad)
    u = 0.5 * (1.0 - u0) * xs + 0.5 * (1.0 + u0)
    wu = 0.5 * (1.0 - u0) * ws
    return float(a ** 2 * np.sum(wu * u * h_fn(1.0 / u)))


def weyl_4pi(h_fn, a, NA, branch="all", n_quad=600):
    u0 = np.sqrt(1.0 - NA ** 2) if NA < 1.0 else 0.0
    xs, ws = leggauss(n_quad)
    u = 0.5 * (1.0 - u0) * xs + 0.5 * (1.0 + u0)
    wu = 0.5 * (1.0 - u0) * ws
    if branch == "par":
        val = h_fn(2.0 / u) + h_fn(2.0 * u)
    elif branch == "pz":
        val = h_fn(2.0 * (1.0 - u ** 2) / u)
    else:
        val = h_fn(2.0 / u) + h_fn(2.0 * u) + h_fn(2.0 * (1.0 - u ** 2) / u)
    return float(0.5 * a ** 2 * np.sum(wu * u * val))


def exact_kappa2(NA, Nr=100, Nq=160, Na=100):
    """Exact asymptotic constant in 2 Tr(K_sc^2) - Tr(K_vec_amp^2) ~ kappa_2(NA) * c * NA^2."""
    xr, wr = leggauss(Nr)
    r = 0.5 * NA * (xr + 1.0)
    wr = 0.5 * NA * wr
    xa, wa = leggauss(Na)
    alp = 0.5 * np.pi * (xa + 1.0)
    wa = 0.5 * np.pi * wa
    xq, wq = leggauss(Nq)
    ca, sa = np.cos(alp), np.sin(alp)
    tot = 0.0
    for ri, wri in zip(r, wr):
        kz = np.sqrt(1.0 - ri ** 2)
        qmax = -ri * ca + np.sqrt(np.maximum(0.0, NA ** 2 - ri ** 2 * sa ** 2))
        q = 0.5 * qmax[:, None] * (xq[None, :] + 1.0)
        wq_m = 0.5 * qmax[:, None] * wq[None, :]
        r2p = ri ** 2 + q ** 2 + 2.0 * ri * q * ca[:, None]
        kzp = np.sqrt(np.maximum(0.0, 1.0 - r2p))
        dk2 = q ** 2 + (kz - kzp) ** 2
        integrand = (dk2 - 0.25 * dk2 ** 2) / np.maximum(q ** 2, 1e-30)
        tot += wri * ri * 2.0 * np.sum(wa * np.sum(wq_m * integrand, axis=1))
    return float((tot / (2.0 * np.pi ** 2)) / NA ** 3)


def waterfill_capacity(lams, snr_tot):
    """Exact water-filling capacity sum_n max(0, log2(nu * lam_n)) s.t. sum_n max(0, nu - 1/lam_n) = snr_tot."""
    pos = lams[lams > 1e-30]
    inv = np.sort(1.0 / pos)
    csum = np.cumsum(inv)
    ks = np.arange(1, len(inv) + 1)
    nus = (snr_tot + csum) / ks
    valid = nus > inv
    # Find largest k such that nu_k > inv_k and (k == len or nu_k <= inv_{k+1})
    k_opt = int(np.nonzero(valid)[0][-1]) + 1
    nu = float(nus[k_opt - 1])
    cap = float(np.sum(np.log2(nu * pos[:k_opt])))
    return cap, k_opt, nu


def waterfill_weyl_vec_pow(a, NA, snr_tot):
    """Exact Weyl-limit water-filling capacity for power-normalized disk (NA < 1 or NA = 1)."""
    u0 = np.sqrt(1.0 - NA ** 2) if NA < 1.0 else 0.0
    # Density of modes: dN = a^2 * u du for u in [u0, 1], with eigenvalue lam(u) = 1/u.
    # Power allocation p(u) = max(0, nu - u). Active modes: u in [u0, u_c] with u_c = min(1, nu).
    # If nu >= 1 (all modes active): snr_tot = a^2 * int_{u0}^1 (nu - u) u du
    #   = a^2 * [nu*(1-u0^2)/2 - (1-u0^3)/3].
    # If nu < 1 (only grazing modes u in [u0, nu] active):
    #   snr_tot = a^2 * int_{u0}^{nu} (nu - u) u du = a^2 * [nu^3/6 - nu*u0^2/2 + u0^3/3].
    s = snr_tot / a ** 2
    s_full = (1.0 - u0 ** 2) / 2.0 - (1.0 - u0 ** 3) / 3.0
    if s >= s_full:
        nu = (s + (1.0 - u0 ** 3) / 3.0) / (0.5 * (1.0 - u0 ** 2))
        uc = 1.0
    else:
        # Solve nu^3/6 - nu*u0^2/2 + u0^3/3 - s = 0 on [u0, 1] by bisection
        lo, hi = u0, 1.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            val = mid ** 3 / 6.0 - 0.5 * mid * u0 ** 2 + u0 ** 3 / 3.0 - s
            if val < 0:
                lo = mid
            else:
                hi = mid
        nu = 0.5 * (lo + hi)
        uc = nu
    # Capacity: a^2 * int_{u0}^{uc} u * log2(nu / u) du
    # Antiderivative of u ln(nu/u): (u^2/2) ln(nu/u) + u^2/4
    val_hi = 0.5 * uc ** 2 * np.log(nu / uc) + 0.25 * uc ** 2
    val_lo = (0.5 * u0 ** 2 * np.log(nu / u0) + 0.25 * u0 ** 2) if u0 > 0 else 0.0
    return float(a ** 2 * (val_hi - val_lo) / np.log(2.0)), float(nu), float(uc)


def grazing_edge_eigs(Umax, N):
    """Eigenvalues mu_n^edge of universal grazing-edge operator K_edge(s,s') = sinc((s^2-s'^2)/(2pi))/pi."""
    Smax = np.sqrt(2.0 * Umax)
    xs, ws = leggauss(N)
    s = 0.5 * Smax * (xs + 1.0)
    w_s = 0.5 * Smax * ws
    xx, wx = leggauss(N)
    x = 0.5 * (xx + 1.0)
    w_x = 0.5 * wx
    ph = 0.5 * np.outer(x, s ** 2)
    pref = np.sqrt(w_x / np.pi)[:, None]
    ss = np.sqrt(w_s)[None, :]
    B = np.vstack([pref * np.cos(ph) * ss, pref * np.sin(ph) * ss])
    return svdvals(B) ** 2


def main():
    t0 = time.time()
    results = {}

    # 1. Convergence tables & independent Lommel-Gram cross-check
    print("1. Convergence tables & Lommel-Gram cross-check...")
    conv_q = []
    ref_eigs, _ = full_disk_spectrum(a=20.0, NA=0.8, Nq=140, Nr=140, mode="vec_pow", m_max=60)
    for Nq in [30, 45, 60, 80, 100, 140]:
        ev, _ = full_disk_spectrum(a=20.0, NA=0.8, Nq=Nq, Nr=Nq, mode="vec_pow", m_max=60)
        n_cmp = min(len(ev), len(ref_eigs))
        max_abs = float(np.max(np.abs(ev[:n_cmp] - ref_eigs[:n_cmp])))
        tr_ex = 20.0 ** 2 * (1.0 - np.sqrt(1.0 - 0.8 ** 2))
        conv_q.append({
            "Nq_Nr": Nq,
            "trace_err": float(abs(ev.sum() - tr_ex)),
            "max_eig_abs_err_vs_140": max_abs,
            "lam0": float(ev[0]),
            "C_snr100": float(np.sum(np.log2(1.0 + 100.0 * ev))),
        })
    conv_m = []
    for m_max in [15, 20, 25, 30, 40, 60]:
        ev, _ = full_disk_spectrum(a=20.0, NA=0.8, Nq=100, Nr=100, mode="vec_pow", m_max=m_max)
        tr_ex = 20.0 ** 2 * (1.0 - np.sqrt(1.0 - 0.8 ** 2))
        conv_m.append({
            "m_max": m_max,
            "trace_err": float(abs(ev.sum() - tr_ex)),
            "N_gt_1e-6": int(np.sum(ev > 1e-6)),
            "C_snr100": float(np.sum(np.log2(1.0 + 100.0 * ev))),
        })
    # Independent Lommel-Gram check (m=0, 1, 5 at a=12, NA=0.8 and NA=1.0)
    lommel_check = []
    for NA in [0.8, 1.0]:
        for m in [0, 1, 5]:
            e_svd = disk_svd_m(m, a=12.0, NA=NA, Nq=90, Nr=90, mode="vec_pow")
            e_lom = disk_lommel_gram_m(m, a=12.0, NA=NA, Nq=90, mode="vec_pow")
            n_cmp = min(len(e_svd), len(e_lom))
            lommel_check.append({
                "NA": NA, "m": m,
                "max_abs_diff": float(np.max(np.abs(e_svd[:n_cmp] - e_lom[:n_cmp]))),
                "max_rel_diff_gt_1e-10": float(np.max(
                    np.abs(e_svd[:n_cmp] - e_lom[:n_cmp])[e_svd[:n_cmp] > 1e-10]
                    / e_svd[:n_cmp][e_svd[:n_cmp] > 1e-10]
                )),
                "lam0_svd": float(e_svd[0]),
                "lam0_lom": float(e_lom[0]),
            })
    results["convergence_quadrature"] = conv_q
    results["convergence_mmax"] = conv_m
    results["lommel_crosscheck"] = lommel_check

    # 2. Exact Weyl / Shannon sum rules & m=0 TE/TM (Ez) trace identity
    print("2. Weyl/Shannon sum rules & m=0 TE/TM trace identities...")
    m0_table = []
    for NA in [0.3, 0.6, 0.8, 0.95, 1.0]:
        for a in [12.0, 30.0, 60.0]:
            c = a * NA
            Nq = max(80, int(1.6 * a) + 40)
            esc = disk_svd_m(0, a, NA, Nq, Nq, "scalar_amp")
            ete = disk_svd_m(0, a, NA, Nq, Nq, "m0_te_amp")
            etm = disk_svd_m(0, a, NA, Nq, Nq, "m0_tm_amp")
            # Exact analytical formula for Tr(K_{0,sc} - K_{0,TE}) = (1/2)*(1 - J_0(c)^2)
            exact_sc_minus_te = 0.5 * (1.0 - float(jv(0, c)) ** 2)
            # Exact analytical formula for Tr(K_{0,sc} - K_{0,TM}):
            xs, ws = leggauss(400)
            v = 0.5 * c * (xs + 1.0)
            wv = 0.5 * c * ws
            exact_sc_minus_tm = (1.0 - NA ** 2) * exact_sc_minus_te + NA ** 2 * float(np.sum(wv * jv(1, v) ** 2 / v))
            m0_table.append({
                "NA": NA, "a": a, "c": c,
                "tr_sc": float(esc.sum()),
                "tr_te": float(ete.sum()),
                "tr_tm": float(etm.sum()),
                "sc_minus_te_num": float(esc.sum() - ete.sum()),
                "sc_minus_te_exact": exact_sc_minus_te,
                "sc_minus_tm_num": float(esc.sum() - etm.sum()),
                "sc_minus_tm_exact": exact_sc_minus_tm,
                "diff_te_err": float(abs((esc.sum() - ete.sum()) - exact_sc_minus_te)),
                "diff_tm_err": float(abs((esc.sum() - etm.sum()) - exact_sc_minus_tm)),
                "N_gt_05_sc": int(np.sum(esc > 0.5)),
                "N_gt_05_te": int(np.sum(ete > 0.5)),
                "N_gt_05_tm": int(np.sum(etm > 0.5)),
            })
    results["m0_ez_identities"] = m0_table

    # 3. Exact second-moment polarization-coupling deficit kappa_2(NA)
    print("3. Exact second-moment polarization-coupling deficit kappa_2(NA)...")
    kappa2_table = []
    for NA in [0.2, 0.5, 0.8, 0.95, 1.0]:
        k2_ex = exact_kappa2(NA)
        rows = []
        for a in [15.0, 30.0, 50.0]:
            c = a * NA
            Nq = max(70, int(1.5 * a) + 40)
            es, _ = full_disk_spectrum(a, NA, Nq, Nq, "scalar_amp")
            ev, _ = full_disk_spectrum(a, NA, Nq, Nq, "vec_amp")
            d2 = float(2.0 * np.sum(es ** 2) - np.sum(ev ** 2))
            rows.append({"a": a, "c": c, "d2": d2, "d2_over_c_NA2": d2 / (c * NA ** 2)})
        kappa2_table.append({"NA": NA, "kappa2_exact": k2_ex, "numerical": rows})
    results["kappa2_deficit"] = kappa2_table
    results["kappa2_paraxial_exact"] = float(4.0 / (3.0 * np.pi ** 2))

    # 4. Widom-Sobolev log-transition law: scalar, vec_amp, vec_pow (NA < 1), 4pi (NA < 1)
    print("4. Matrix-valued Widom-Sobolev log-transition scaling...")
    h_var1 = lambda t: t * (1.0 - t)
    h_cap1 = lambda t: np.log2(1.0 + 1.0 * t)
    h_cap10 = lambda t: np.log2(1.0 + 10.0 * t)
    h_cap100 = lambda t: np.log2(1.0 + 100.0 * t)

    # 4a. Scalar vs vec_amp (NA = 0.6 and 1.0, plus one finer size a=70 for NA=0.6 & 1.0!)
    ws_amp = {}
    for NA in [0.6, 0.8, 1.0]:
        a_list = [12, 20, 32, 50, 70] if NA in (0.6, 1.0) else [12, 20, 32, 50]
        rows = []
        for a in a_list:
            c = a * NA
            Nq = max(70, int(1.5 * a) + 40)
            es, _ = full_disk_spectrum(a, NA, Nq, Nq, "scalar_amp")
            ev, _ = full_disk_spectrum(a, NA, Nq, Nq, "vec_amp")
            eps = 0.01
            rows.append({
                "a": a, "c": c,
                "tr_sc_err": float(abs(es.sum() - 0.25 * c ** 2)),
                "tr_va_err": float(abs(ev.sum() - 0.5 * c ** 2)),
                "V_sc_over_c": float(np.sum(es * (1.0 - es)) / c),
                "V_va_over_c": float(np.sum(ev * (1.0 - ev)) / c),
                "Nmid_sc_001": int(np.sum((es > eps) & (es < 1.0 - eps))),
                "Nmid_va_001": int(np.sum((ev > eps) & (ev < 1.0 - eps))),
                "N_gt_05_sc": int(np.sum(es > 0.5)),
                "N_gt_05_va": int(np.sum(ev > 0.5)),
                "dC1_sc_over_c": float((np.sum(h_cap1(es)) - 0.25 * c ** 2 * h_cap1(1.0)) / c),
                "dC1_va_over_c": float((np.sum(h_cap1(ev)) - 0.5 * c ** 2 * h_cap1(1.0)) / c),
                "dC10_va_minus_2sc": float(np.sum(h_cap10(ev)) - 2.0 * np.sum(h_cap10(es))),
                "dC100_va_minus_2sc": float(np.sum(h_cap100(ev)) - 2.0 * np.sum(h_cap100(es))),
                "dC1_va_minus_2sc": float(np.sum(h_cap1(ev)) - 2.0 * np.sum(h_cap1(es))),
            })
        ws_amp[f"NA={NA}"] = {
            "rows": rows,
            "ws_V_sc_coeff": float(1.0 / np.pi ** 2),
            "ws_V_va_coeff": float(2.0 / np.pi ** 2),
            "ws_Nmid_001_sc_coeff": float((2.0 / np.pi ** 2) * np.log((1.0 - 0.01) / 0.01)),
            "ws_C1_sc_coeff": float(4.0 * A_func(h_cap1, 1.0)),
            "ws_C1_va_coeff": float(8.0 * A_func(h_cap1, 1.0)),
        }
    results["ws_amplitude_norm"] = ws_amp

    # 4b. Vector power norm (NA = 0.6, 0.8, 0.95 — smooth symbol!)
    ws_pow = {}
    for NA in [0.6, 0.8, 0.95]:
        b = 1.0 / np.sqrt(1.0 - NA ** 2)
        h_vb = lambda t, bb=b: t * (bb - t)
        a_list = [12, 20, 32, 50, 70] if NA == 0.6 else [12, 20, 32, 50]
        rows = []
        for a in a_list:
            c = a * NA
            Nq = max(70, int(1.5 * a) + 40)
            ev, _ = full_disk_spectrum(a, NA, Nq, Nq, "vec_pow")
            th0 = np.arcsin(NA)
            tr_ex = a ** 2 * (1.0 - np.cos(th0))
            rows.append({
                "a": a, "c": c, "b": b,
                "tr_err": float(abs(ev.sum() - tr_ex)),
                "lam0": float(ev[0]),
                "dVar_over_a": float((np.sum(h_vb(ev)) - weyl_vec_pow(h_vb, a, NA)) / a),
                "dC1_over_a": float((np.sum(h_cap1(ev)) - weyl_vec_pow(h_cap1, a, NA)) / a),
                "dC100_over_a": float((np.sum(h_cap100(ev)) - weyl_vec_pow(h_cap100, a, NA)) / a),
                "N_gt_05": int(np.sum(ev > 0.5)),
                "N_gt_1": int(np.sum(ev > 1.0)),
                "N_eff": float(ev.sum() ** 2 / np.sum(ev ** 2)),
            })
        ws_pow[f"NA={NA}"] = {
            "b": float(b),
            "ws_dVar_coeff": float((2.0 / np.pi ** 2) * NA * b ** 2),
            "ws_dC1_coeff": float(8.0 * NA * A_func(h_cap1, b)),
            "ws_dC100_coeff": float(8.0 * NA * A_func(h_cap100, b)),
            "rows": rows,
        }
    results["ws_power_norm"] = ws_pow

    # 4c. 4pi double-cone (NA = 0.6, smooth 3-eigenvalue symbol: coupled in-plane par + decoupled pz)
    print("4c. 4pi double-cone coupled matrix Widom-Sobolev (NA=0.6)...")
    NA4 = 0.6
    u04 = np.sqrt(1.0 - NA4 ** 2)
    b1, b2, b3 = 2.0 / u04, 2.0 * u04, 2.0 * NA4 ** 2 / u04
    h_sq = lambda t: t * t
    ws_4pi_rows = []
    for a in [15, 30, 50, 75]:
        Nq = max(70, int(1.5 * a) + 40)
        epar, _ = full_disk_spectrum(a, NA4, Nq, Nq, "4pi_par")
        epz, _ = full_disk_spectrum(a, NA4, Nq, Nq, "4pi_pz")
        etot = np.concatenate([epar, epz])
        ws_4pi_rows.append({
            "a": a, "c": a * NA4,
            "tr_par_err": float(abs(epar.sum() - (a ** 2 * (1.0 - u04) + (a ** 2 / 3.0) * (1.0 - u04 ** 3)))),
            "tr_pz_err": float(abs(epz.sum() - a ** 2 * (2.0 / 3.0 - u04 + u04 ** 3 / 3.0))),
            "dTr2_par_over_a": float((np.sum(epar ** 2) - weyl_4pi(h_sq, a, NA4, "par")) / a),
            "dTr2_pz_over_a": float((np.sum(epz ** 2) - weyl_4pi(h_sq, a, NA4, "pz")) / a),
            "dTr2_tot_over_a": float((np.sum(etot ** 2) - weyl_4pi(h_sq, a, NA4, "all")) / a),
            "N_gt_05_par": int(np.sum(epar > 0.5)),
            "N_gt_05_pz": int(np.sum(epz > 0.5)),
            "N_gt_05_tot": int(np.sum(etot > 0.5)),
            "shannon_3branch": float(0.75 * (a * NA4) ** 2),
        })
    results["ws_4pi_double_cone"] = {
        "NA": NA4, "b1": b1, "b2": b2, "b3": b3,
        "ws_par_coeff": float(-NA4 * (b1 ** 2 + b2 ** 2) / np.pi ** 2),
        "ws_pz_coeff": float(-NA4 * b3 ** 2 / np.pi ** 2),
        "ws_tot_coeff": float(-NA4 * (b1 ** 2 + b2 ** 2 + b3 ** 2) / np.pi ** 2),
        "rows": ws_4pi_rows,
    }

    # 5. NA = 1.0 power norm: universal grazing-edge scaling law & Tr(K^2) ~ (1/2) a^2 log a
    print("5. NA = 1.0 grazing-edge universal law & Tr(K^2) log divergence...")
    edge_conv = []
    for Umax, N in [(180.0, 450), (360.0, 600), (600.0, 750)]:
        mu = grazing_edge_eigs(Umax, N)
        edge_conv.append({
            "Umax": Umax, "N": N,
            "mu_top6": [float(x) for x in mu[:6]],
            "mu29_times_sqrt_2pi30": float(mu[29] * np.sqrt(2.0 * np.pi * 30.0)),
        })
    na1_scaling = []
    for a in [10, 20, 40, 60, 80]:
        Nq = int(1.6 * a) + 80
        ete = disk_svd_m(0, a, 1.0, Nq, Nq, "m0_te_pow")
        etm = disk_svd_m(0, a, 1.0, Nq, Nq, "m0_tm_pow")
        e_half = disk_svd_m(a // 2, a, 1.0, Nq, Nq, "vec_pow")
        Tm = np.sqrt(a ** 2 - (a // 2) ** 2)
        na1_scaling.append({
            "a": a,
            "te_top4_scaled": [float(x / np.sqrt(a)) for x in ete[:4]],
            "tm_top4_scaled": [float(x / np.sqrt(a)) for x in etm[:4]],
            "m_half_top4_scaled": [float(x / np.sqrt(Tm)) for x in e_half[:4]],
        })
    na1_full = []
    for a in [10, 18, 30, 50, 70]:
        Nq = max(70, int(1.5 * a) + 50)
        ev, _ = full_disk_spectrum(a, 1.0, Nq, Nq, "vec_pow")
        tr2 = float(np.sum(ev ** 2))
        na1_full.append({
            "a": a,
            "tr_err": float(abs(ev.sum() - a ** 2)),
            "lam0": float(ev[0]),
            "lam0_over_sqrta": float(ev[0] / np.sqrt(a)),
            "tr2_over_a2": float(tr2 / a ** 2),
            "N_eff": float(ev.sum() ** 2 / tr2),
            "N_eff_over_shannon": float((ev.sum() ** 2 / tr2) / (0.5 * a ** 2)),
            "N_gt_05": int(np.sum(ev > 0.5)),
            "N_gt_1": int(np.sum(ev > 1.0)),
            "dC1_over_a": float((np.sum(h_cap1(ev)) - weyl_vec_pow(h_cap1, a, 1.0)) / a),
            "dC100_over_a": float((np.sum(h_cap100(ev)) - weyl_vec_pow(h_cap100, a, 1.0)) / a),
        })
    results["na1_grazing_edge"] = {
        "universal_operator_convergence": edge_conv,
        "m_scaling": na1_scaling,
        "full_spectrum_scaling": na1_full,
    }

    # 6. Full 4pi disk at NA = 1.0 (coupled in-plane par + decoupled pz)
    print("6. Full 4pi disk at NA = 1.0...")
    a4_1 = 20.0
    Nq = 90
    epar4, _ = full_disk_spectrum(a4_1, 1.0, Nq, Nq, "4pi_par")
    epz4, _ = full_disk_spectrum(a4_1, 1.0, Nq, Nq, "4pi_pz")
    results["disk_4pi_na1"] = {
        "a": a4_1,
        "tr_par": float(epar4.sum()), "tr_par_exact": float(4.0 * a4_1 ** 2 / 3.0),
        "tr_pz": float(epz4.sum()), "tr_pz_exact": float(2.0 * a4_1 ** 2 / 3.0),
        "lam0_par": float(epar4[0]), "lam0_pz": float(epz4[0]),
        "N_gt_05_par": int(np.sum(epar4 > 0.5)),
        "N_gt_05_pz": int(np.sum(epz4 > 0.5)),
        "N_gt_05_tot": int(np.sum(epar4 > 0.5) + np.sum(epz4 > 0.5)),
        "shannon_3branch": float(0.75 * a4_1 ** 2),
    }

    # 7. 3D ball (exact VSW at 4pi) and thin cylinder B_a x [-h, h]
    print("7. 3D ball (4pi VSW) & thin cylinder...")
    ball_rows = []
    for a in [5.0, 10.0, 20.0, 40.0]:
        Nr = int(2.5 * a) + 80
        xr, wr = leggauss(Nr)
        r = 0.5 * a * (xr + 1.0)
        w = 0.5 * a * wr
        Lmax = int(a) + 30
        te_list, tm_list = [], []
        for l in range(1, Lmax + 1):
            jl = spherical_jn(l, r)
            jlm1 = spherical_jn(l - 1, r)
            jlp1 = spherical_jn(l + 1, r)
            lam_te = float(4.0 * np.sum(w * r ** 2 * jl ** 2))
            lam_tm = float(4.0 * np.sum(w * r ** 2 * ((l + 1) * jlm1 ** 2 + l * jlp1 ** 2) / (2 * l + 1)))
            te_list.append((l, 2 * l + 1, lam_te))
            tm_list.append((l, 2 * l + 1, lam_tm))
        tr_num = sum(g * v for _, g, v in te_list + tm_list)
        tr_ex = (8.0 / 3.0) * a ** 3
        ball_rows.append({
            "a": a, "tr_num": tr_num, "tr_exact": tr_ex, "tr_err": abs(tr_num - tr_ex),
            "l1_te": te_list[0][2], "l1_tm": tm_list[0][2],
            "la_te": te_list[int(a) - 1][2], "la_tm": tm_list[int(a) - 1][2],
            "N_gt_1": sum(g for _, g, v in te_list + tm_list if v > 1.0),
            "N_gt_05": sum(g for _, g, v in te_list + tm_list if v > 0.5),
            "shannon_2a2": 2.0 * a ** 2,
        })
    results["ball_3d_4pi"] = ball_rows

    cyl_rows = []
    a_c = 12.0
    Nq_c = 100
    xt, wt = leggauss(Nq_c)
    th = 0.5 * (np.pi / 2.0) * (xt + 1.0)
    wt = 0.5 * (np.pi / 2.0) * wt
    st, ct = np.sin(th), np.cos(th)
    sa = np.sqrt(wt * st)
    xr, wr = leggauss(Nq_c)
    rho = 0.5 * a_c * (xr + 1.0)
    wr = 0.5 * a_c * wr
    sr = np.sqrt(rho * wr)
    L1 = (sr[:, None] * jv(1, np.outer(rho, st))) * sa[None, :]
    G_rho = L1.T @ L1
    for h in [0.0, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]:
        G = G_rho if h == 0.0 else G_rho * np.sinc(h * (ct[:, None] - ct[None, :]) / np.pi)
        ev = np.maximum(eigvalsh(G)[::-1], 0.0)
        cyl_rows.append({
            "h": h, "lam0_per_2h": float(ev[0]),
            "top3_per_2h": [float(x) for x in ev[:3]],
            "trace_per_2h": float(ev.sum()),
        })
    results["thin_cylinder_na1_a12_m0te"] = cyl_rows

    # 8. Shannon channel capacity via water-filling vs equal allocation (a=30)
    print("8. Water-filling vs equal-allocation Shannon capacity...")
    cap_table = []
    a_cap = 30.0
    for NA in [0.5, 0.8, 0.95, 1.0]:
        Nq_cap = 95
        es, _ = full_disk_spectrum(a_cap, NA, Nq_cap, Nq_cap, "scalar_amp")
        eva, _ = full_disk_spectrum(a_cap, NA, Nq_cap, Nq_cap, "vec_amp")
        evp, _ = full_disk_spectrum(a_cap, NA, Nq_cap, Nq_cap, "vec_pow")
        c = a_cap * NA
        N_sh = 0.5 * c ** 2
        for snr_per_mode in [0.05, 0.2, 1.0, 10.0, 100.0]:
            snr_tot = snr_per_mode * N_sh
            c_wf_sc, k_sc, _ = waterfill_capacity(es, snr_tot / 2.0)
            c_wf_va, k_va, _ = waterfill_capacity(eva, snr_tot)
            c_wf_vp, k_vp, _ = waterfill_capacity(evp, snr_tot)
            c_eq_va = float(np.sum(np.log2(1.0 + snr_per_mode * eva)))
            c_eq_vp = float(np.sum(np.log2(1.0 + snr_per_mode * evp)))
            c_wf_weyl, _, uc = waterfill_weyl_vec_pow(a_cap, NA, snr_tot)
            cap_table.append({
                "NA": NA, "a": a_cap, "c": c, "N_sh": N_sh,
                "snr_per_mode": snr_per_mode, "snr_tot": snr_tot,
                "C_wf_2sc": 2.0 * c_wf_sc,
                "C_wf_va": c_wf_va, "k_wf_va": k_va,
                "C_eq_va": c_eq_va,
                "C_wf_vp": c_wf_vp, "k_wf_vp": k_vp,
                "C_eq_vp": c_eq_vp,
                "C_wf_vp_weyl": c_wf_weyl, "u_cutoff_weyl": uc,
                "wf_gain_vp_over_eq": c_wf_vp / c_eq_vp,
                "vec_bonus_wf_va_minus_2sc": c_wf_va - 2.0 * c_wf_sc,
            })
    results["channel_capacity"] = cap_table
    results["runtime_sec"] = time.time() - t0

    out_path = OUT_DIR / "spectral_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Done in {results['runtime_sec']:.2f}s -> {out_path}")

    # Compact stdout summary for verification
    print("\n--- KEY CHECKS ---")
    print("Quadrature conv (a=20, NA=0.8):", [(r["Nq_Nr"], f"{r['trace_err']:.1e}", f"{r['max_eig_abs_err_vs_140']:.1e}") for r in conv_q])
    print("Lommel cross-check max_abs_diff:", max(r["max_abs_diff"] for r in lommel_check))
    print("m=0 TE/TM identity max err:", max(max(r["diff_te_err"], r["diff_tm_err"]) for r in m0_table))
    print("kappa2(NA=0.5,0.8,1.0) exact vs a=50:", [(r["NA"], round(r["kappa2_exact"], 5), round(r["numerical"][-1]["d2_over_c_NA2"], 5)) for r in kappa2_table if r["NA"] in (0.5, 0.8, 1.0)])
    print("NA=0.6 vec_amp V/c last slope:", (ws_amp["NA=0.6"]["rows"][-1]["V_va_over_c"] - ws_amp["NA=0.6"]["rows"][-2]["V_va_over_c"]) / np.log(70/50), "vs", ws_amp["NA=0.6"]["ws_V_va_coeff"])
    print("NA=0.6 vec_pow dVar/a last slope:", (ws_pow["NA=0.6"]["rows"][-1]["dVar_over_a"] - ws_pow["NA=0.6"]["rows"][-2]["dVar_over_a"]) / np.log(70/50), "vs", ws_pow["NA=0.6"]["ws_dVar_coeff"])
    print("4pi NA=0.6 dTr2_tot/a last slope:", (ws_4pi_rows[-1]["dTr2_tot_over_a"] - ws_4pi_rows[-2]["dTr2_tot_over_a"]) / np.log(75/50), "vs", results["ws_4pi_double_cone"]["ws_tot_coeff"])
    print("NA=1.0 mu1_edge (Umax=600,N=750):", edge_conv[-1]["mu_top6"][0], "a=80 TE/sqrt(a):", na1_scaling[-1]["te_top4_scaled"][0])


if __name__ == "__main__":
    main()
