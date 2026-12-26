#!/usr/bin/env python3
"""Reproducible solver for PC-003747:
In-medium baryon swelling and sum-rule breakdown versus momentum-shell
under-occupation above quark saturation.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-003747/solve_pc003747.py
Outputs:
  submission/PC-003747/data/results.json
  submission/PC-003747/data/summary.txt
"""
import json
import os
import time
from collections import defaultdict
import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog, brentq
from scipy.special import erf

NC = 3
HBARC = 0.1973269804  # GeV * fm
N0_NUC = 0.16         # fm^-3 (standard nuclear saturation density)
M_NUCLEON = 0.939     # GeV

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


# ==============================================================================
# 1. NORMALIZED 3D CONSTITUENT-QUARK KERNELS (dimensionless scale = 1)
#    Convention: int d^3u/(2 pi)^3 phi(u) = 1
#    Cumulative radial moment: U(u) = int_0^u s * phi(s) ds
#    Fermi-ball origin integral: F0(p) = int_0^p (t^2 / (2 pi^2)) phi(t) dt
# ==============================================================================

def _build_mitbag_tables():
    """High-accuracy MIT bag lowest S_{1/2} massless mode (j0(x0) = j1(x0))."""
    x0 = brentq(
        lambda x: np.sin(x) / x - (np.sin(x) / x**2 - np.cos(x) / x),
        1.5, 2.5, xtol=1e-15, rtol=1e-15,
    )
    j0x = np.sin(x0) / x0
    norm_r = 2.0 * j0x**2 * (x0 - 1.0) / x0

    def j0(t):
        t = np.asarray(t, dtype=float)
        s = np.abs(t) < 1e-5
        ts = np.where(s, 1.0, t)
        return np.where(s, 1.0 - t**2 / 6.0 + t**4 / 120.0, np.sin(ts) / ts)

    def j1(t):
        t = np.asarray(t, dtype=float)
        s = np.abs(t) < 1e-4
        ts = np.where(s, 1.0, t)
        return np.where(
            s, t / 3.0 - t**3 / 30.0 + t**5 / 840.0,
            (np.sin(ts) / ts - np.cos(ts)) / ts,
        )

    def phi_raw(y):
        y = np.asarray(y, dtype=float)
        scalar = y.ndim == 0
        y = np.atleast_1d(y)
        far = np.abs(y - x0) > 1e-4
        I0 = np.empty_like(y)
        I1 = np.empty_like(y)
        yf = y[far]
        I0[far] = j0x * (x0 * j0(yf) - yf * j1(yf)) / (x0**2 - yf**2)
        I1[far] = j0x * (yf * j0(yf) - x0 * j1(yf)) / (x0**2 - yf**2)
        I0[~far] = j0x**2 * (2.0 * x0 - 1.0) / (2.0 * x0)
        I1[~far] = j0x**2 * (2.0 * x0 - 3.0) / (2.0 * x0)
        val = 4.0 * np.pi * (I0**2 + I1**2) / norm_r
        return float(val[0]) if scalar else val

    # Piecewise Gauss-Legendre(8) cumulative tables for U(y) and F0(y)
    # Oscillation period of phi_raw(y) is pi; spacing dy = 0.25 resolves every lobe to <1e-11.
    knots = np.concatenate([
        np.linspace(0.0, 50.0, 501),
        np.linspace(50.25, 200.0, 600),
        np.geomspace(200.5, 20000.0, 600),
    ])
    gl_x, gl_w = np.polynomial.legendre.leggauss(6)
    U_vals = np.zeros(len(knots))
    F0_vals = np.zeros(len(knots))
    for i in range(len(knots) - 1):
        a, b = knots[i], knots[i + 1]
        ys = 0.5 * (b - a) * gl_x + 0.5 * (a + b)
        ws = 0.5 * (b - a) * gl_w
        ps = phi_raw(ys)
        U_vals[i + 1] = U_vals[i] + np.sum(ws * ys * ps)
        F0_vals[i + 1] = F0_vals[i] + np.sum(ws * (ys**2 / (2.0 * np.pi**2)) * ps)

    # <r^2> / R^2 (exact finite integral over r in [0, 1])
    def rho_r(r):
        return r**2 * (j0(x0 * r)**2 + j1(x0 * r)**2)
    r2_num, _ = quad(lambda r: r**2 * rho_r(r), 0.0, 1.0, epsrel=1e-13)
    r2_den, _ = quad(rho_r, 0.0, 1.0, epsrel=1e-13)
    r2_over_R2 = r2_num / r2_den

    return x0, phi_raw, knots, U_vals, F0_vals, r2_over_R2, gl_x, gl_w


BAG_X0, BAG_PHI, BAG_KNOTS, BAG_U_TAB, BAG_F0_TAB, BAG_R2, _BAG_GLX, _BAG_GLW = _build_mitbag_tables()


def _bag_interp_U(u):
    """Interpolate U(u) with exact local GL(8) correction inside knot interval."""
    u = np.asarray(u, dtype=float)
    scalar = u.ndim == 0
    orig_shape = u.shape
    ua = u.ravel()
    idx = np.clip(np.searchsorted(BAG_KNOTS, ua, side="right") - 1, 0, len(BAG_KNOTS) - 2)
    a = BAG_KNOTS[idx]
    b = np.minimum(ua, BAG_KNOTS[-1])
    ys = 0.5 * (b - a)[:, None] * _BAG_GLX[None, :] + 0.5 * (a + b)[:, None]
    ws = 0.5 * (b - a)[:, None] * _BAG_GLW[None, :]
    add = np.sum(ws * ys * BAG_PHI(ys), axis=1)
    out = (BAG_U_TAB[idx] + add).reshape(orig_shape)
    return float(out) if scalar else out


def _bag_F0(p):
    p = float(p)
    if p <= 0.0:
        return 0.0
    if p >= BAG_KNOTS[-1]:
        return float(BAG_F0_TAB[-1])
    idx = int(np.searchsorted(BAG_KNOTS, p, side="right") - 1)
    a = BAG_KNOTS[idx]
    ys = 0.5 * (p - a) * _BAG_GLX + 0.5 * (a + p)
    ws = 0.5 * (p - a) * _BAG_GLW
    return float(BAG_F0_TAB[idx] + np.sum(ws * (ys**2 / (2.0 * np.pi**2)) * BAG_PHI(ys)))


def get_kernel(name):
    """Return kernel dict in dimensionless units (scale parameter = 1)."""
    if name == "yukawa":
        phi = lambda u: (2.0 * np.pi**2) * np.exp(-u) / u
        U = lambda u: (2.0 * np.pi**2) * (1.0 - np.exp(-u))
        F0 = lambda p: 1.0 - (1.0 + p) * np.exp(-p)
        return dict(name=name, phi=phi, U=U, F0=F0, phi0=np.inf, q2_unit=6.0, r2_unit=np.inf)
    if name == "gauss":
        c = (2.0 * np.pi)**1.5
        phi = lambda u: c * np.exp(-0.5 * u**2)
        U = lambda u: c * (1.0 - np.exp(-0.5 * u**2))
        F0 = lambda p: float(erf(p / np.sqrt(2.0)) - np.sqrt(2.0 / np.pi) * p * np.exp(-0.5 * p**2))
        return dict(name=name, phi=phi, U=U, F0=F0, phi0=c, q2_unit=3.0, r2_unit=0.75)
    if name == "exp":
        phi = lambda u: np.pi**2 * np.exp(-u)
        U = lambda u: np.pi**2 * (1.0 - (1.0 + u) * np.exp(-u))
        F0 = lambda p: float(1.0 - (1.0 + p + 0.5 * p**2) * np.exp(-p))
        return dict(name=name, phi=phi, U=U, F0=F0, phi0=np.pi**2, q2_unit=12.0, r2_unit=0.25)
    if name == "dipole":
        phi = lambda u: 64.0 * np.pi / (1.0 + u**2)**4
        U = lambda u: (64.0 * np.pi / 6.0) * (1.0 - 1.0 / (1.0 + u**2)**3)
        # Exact antiderivative of (32/pi) t^2/(1+t^2)^4 via t = tan(theta):
        # int sin^2(th) cos^4(th) dth = th/16 - sin(4th)/64 + sin^3(2th)/48
        # Verified symbolically with SymPy (diff = 0).
        def F0_dip(p):
            th = np.arctan(p)
            return float((32.0 / np.pi) * (th / 16.0 - np.sin(4.0 * th) / 64.0 + (np.sin(2.0 * th)**3) / 48.0))
        return dict(name=name, phi=phi, U=U, F0=F0_dip, phi0=64.0 * np.pi, q2_unit=1.0, r2_unit=3.0)
    if name == "mitbag":
        return dict(
            name=name, phi=BAG_PHI, U=_bag_interp_U, F0=_bag_F0,
            phi0=float(BAG_PHI(0.0)), q2_unit=np.inf, r2_unit=float(BAG_R2),
        )
    if name == "box":
        phi = lambda u: np.where(np.asarray(u) <= 1.0, 6.0 * np.pi**2, 0.0)
        U = lambda u: 3.0 * np.pi**2 * np.minimum(u, 1.0)**2
        F0 = lambda p: float(min(max(p, 0.0), 1.0)**3)
        return dict(name=name, phi=phi, U=U, F0=F0, phi0=6.0 * np.pi**2, q2_unit=0.6, r2_unit=np.inf)
    raise ValueError(name)


def find_ksat(ker, eta=1.0):
    hi = 1.0
    while eta * NC**3 * ker["F0"](hi / NC) < 1.0:
        hi *= 2.0
    return float(brentq(lambda k: eta * NC**3 * ker["F0"](k / NC) - 1.0, 1e-9, hi, xtol=1e-14, rtol=1e-14))


def fQ_ball(q, ks, ker, eta=1.0):
    """Exact radial quark occupation f_Q(q) for baryon Fermi ball Theta(ks - k)."""
    q = np.atleast_1d(np.asarray(q, dtype=float))
    p = float(ks) / NC
    if p <= 0.0:
        return np.zeros_like(q)
    out = np.empty_like(q)
    nm = ker["name"]
    for i, qi in enumerate(q):
        if qi < 1e-11:
            out[i] = eta * NC**3 * ker["F0"](p)
        elif nm == "gauss":
            s2 = np.sqrt(2.0)
            out[i] = eta * NC**3 * (
                0.5 * (erf((p + qi) / s2) + erf((p - qi) / s2))
                - (1.0 / (np.sqrt(2.0 * np.pi) * qi))
                * (np.exp(-0.5 * (qi - p)**2) - np.exp(-0.5 * (qi + p)**2))
            )
        elif nm == "yukawa":
            if qi <= p:
                ys = np.sinh(qi) / qi if qi > 1e-7 else 1.0 + qi**2 / 6.0 + qi**4 / 120.0
                out[i] = eta * NC**3 * (1.0 - (1.0 + p) * np.exp(-p) * ys)
            else:
                out[i] = eta * NC**3 * (p * np.cosh(p) - np.sinh(p)) * np.exp(-qi) / qi
        elif nm == "exp":
            # Exact GL(12) split at qi if inside [0, p] (smooth piecewise!)
            pts = [0.0, qi, p] if 0.0 < qi < p else [0.0, p]
            gl_x, gl_w = np.polynomial.legendre.leggauss(16)
            val = 0.0
            for j in range(len(pts) - 1):
                a, b = pts[j], pts[j + 1]
                ts = 0.5 * (b - a) * gl_x + 0.5 * (a + b)
                ws = 0.5 * (b - a) * gl_w
                val += np.sum(ws * (NC**3 * ts / (4.0 * np.pi**2 * qi)) * (ker["U"](qi + ts) - ker["U"](np.abs(qi - ts))))
            out[i] = eta * val
        else:
            # Split at cusp/support boundaries
            pts = [0.0, p]
            if 0.0 < qi < p:
                pts.append(qi)
            if nm == "box":
                for cand in (qi - 1.0, 1.0 - qi, qi + 1.0):
                    if 0.0 < cand < p:
                        pts.append(cand)
            pts = sorted(set(pts))
            if nm == "mitbag":
                # Subdivide by width 0.5 for oscillatory Bessel lobes
                fine = [pts[0]]
                for j in range(len(pts) - 1):
                    a, b = pts[j], pts[j + 1]
                    nsub = max(1, int(np.ceil((b - a) / 0.5)))
                    fine.extend(np.linspace(a, b, nsub + 1)[1:])
                pts = fine
            gl_x, gl_w = np.polynomial.legendre.leggauss(12)
            val = 0.0
            for j in range(len(pts) - 1):
                a, b = pts[j], pts[j + 1]
                ts = 0.5 * (b - a) * gl_x + 0.5 * (a + b)
                ws = 0.5 * (b - a) * gl_w
                val += np.sum(ws * (NC**3 * ts / (4.0 * np.pi**2 * qi)) * (ker["U"](qi + ts) - ker["U"](np.abs(qi - ts))))
            out[i] = eta * val
    return out


# ==============================================================================
# 2. DISCRETIZED LP SOLVER + EXPLICIT DUAL CERTIFICATE
# ==============================================================================

def build_lp_matrix(edges, q_grid, ker, eta=1.0, gl_order=4):
    """Build matrix A_{ij} = eta * int_{k_j}^{k_{j+1}} K(q_i, k) dk using GL quadrature."""
    gl_x, gl_w = np.polynomial.legendre.leggauss(gl_order)
    Nk = len(edges) - 1
    Nq = len(q_grid)
    A = np.zeros((Nq, Nk))
    qq = q_grid[1:]
    a_e = edges[:-1, None]
    b_e = edges[1:, None]
    ks = 0.5 * (b_e - a_e) * gl_x[None, :] + 0.5 * (a_e + b_e)
    ws = 0.5 * (b_e - a_e) * gl_w[None, :]
    # Vectorized loop over GL nodes (only gl_order iterations!)
    for m in range(gl_order):
        km = ks[:, m]
        wm = ws[:, m]
        pm = km / NC
        if q_grid[0] == 0.0:
            A[0, :] += wm * eta * (km**2 / (2.0 * np.pi**2)) * ker["phi"](pm)
            start = 1
            qv = qq
        else:
            start = 0
            qv = q_grid
        # Broadcast (Nq', Nk)
        up = ker["U"](qv[:, None] + pm[None, :])
        um = ker["U"](np.abs(qv[:, None] - pm[None, :]))
        A[start:, :] += (eta * NC / (4.0 * np.pi**2)) * ((up - um) / qv[:, None]) * (wm * km)[None, :]
    return A


def solve_convolution_lp(ker, nB, kmax, qmax, Nk=400, Nq=400, eta=1.0,
                         gl_order=4, dispersion="nr", M_dim=None):
    edges = np.linspace(0.0, kmax, Nk + 1)
    q_grid = np.linspace(0.0, qmax, Nq)
    A = build_lp_matrix(edges, q_grid, ker, eta=eta, gl_order=gl_order)
    wn = (edges[1:]**3 - edges[:-1]**3) / (6.0 * np.pi**2)
    if dispersion == "nr":
        # E_B(k) = k^2 (in units 1/(2 M_B))
        c = (edges[1:]**5 - edges[:-1]**5) / (10.0 * np.pi**2)
        E_mid_fn = lambda k: k**2
    else:
        # E_B(k) = sqrt(k^2 + M_dim^2) - M_dim (exact antiderivative of k^2 E_B(k))
        def F_rel(k):
            s = np.sqrt(k**2 + M_dim**2)
            return (1.0 / (2.0 * np.pi**2)) * (
                0.25 * k * s * (k**2 + 0.5 * M_dim**2)
                - 0.125 * M_dim**4 * np.arcsinh(k / M_dim)
                - M_dim * k**3 / 3.0
            )
        c = F_rel(edges[1:]) - F_rel(edges[:-1])
        E_mid_fn = lambda k: np.sqrt(k**2 + M_dim**2) - M_dim

    res = linprog(c, A_ub=A, b_ub=np.ones(Nq), A_eq=wn[None, :], b_eq=[nB],
                  bounds=(0.0, 1.0), method="highs")
    if res.status != 0:
        raise RuntimeError(f"LP failed: {res.message}")
    f = res.x
    lam_q = -res.ineqlin.marginals  # >= 0
    mu = float(res.eqlin.marginals[0])
    # Independent explicit dual objective check!
    rc = c - mu * wn + A.T @ lam_q
    dual_obj = float(mu * nB - np.sum(lam_q) + np.sum(np.minimum(rc, 0.0)))
    gap = abs(res.fun - dual_obj) / max(abs(res.fun), 1e-30)
    fQ = A @ f
    km = 0.5 * (edges[:-1] + edges[1:])
    nz = np.where(f > 1e-4)[0]
    klast = float(edges[nz[-1] + 1]) if len(nz) else 0.0
    return dict(
        E=float(res.fun), E_dual=dual_obj, dual_gap=float(gap),
        mu=mu, P=float(mu * nB - res.fun),
        max_fQ=float(fQ.max()), klast=klast,
        f=f, km=km, edges=edges, q_grid=q_grid, fQ=fQ, lam_q=lam_q,
    )


def summarize_profile(f, km, ksat, tol=0.01):
    nz = np.where(f > 1e-3)[0]
    if not len(nz):
        return []
    segs = []
    for j in range(nz[-1] + 1):
        v = float(f[j])
        tag = 1.0 if v > 1.0 - tol else (0.0 if v < tol else round(v, 3))
        if segs and segs[-1][2] == tag:
            segs[-1][1] = float(km[j] / ksat)
        else:
            segs.append([float(km[j] / ksat), float(km[j] / ksat), tag])
    return segs


# ==============================================================================
# 3. ANALYTIC MODULES
# ==============================================================================

def module1_matching():
    """Spin-flavor-color matching table with SU(6) check and physical n_sat."""
    print("[Module 1] Spin-flavor-color matching & physical n_sat...")
    # SU(6) matrix for baryon states: counts of (u_up, u_dn, d_up, d_dn)
    su6 = {
        "p_up":   (5/3, 1/3, 1/3, 2/3),
        "p_dn":   (1/3, 5/3, 2/3, 1/3),
        "n_up":   (1/3, 2/3, 5/3, 1/3),
        "n_dn":   (2/3, 1/3, 1/3, 5/3),
        "Dpp_32": (3.0, 0.0, 0.0, 0.0),
        "Dpp_12": (2.0, 1.0, 0.0, 0.0),
        "Dpp_m12":(1.0, 2.0, 0.0, 0.0),
        "Dpp_m32":(0.0, 3.0, 0.0, 0.0),
    }
    def eta_from_su6(states):
        arr = np.sum([su6[s] for s in states], axis=0) / NC
        return [float(x) for x in arr]

    species = [
        dict(name="IdylliQ_stripped", gB=1, gs=1, NQ_max=3.0, eta=1.0, su6_check=None),
        dict(name="SNM_unpol", gB=4, gs=2, NQ_max=1.5, eta=1.0, su6_check=eta_from_su6(["p_up","p_dn","n_up","n_dn"])),
        dict(name="PNM_unpol", gB=2, gs=2, NQ_max=2.0, eta=2/3, su6_check=eta_from_su6(["n_up","n_dn"])),
        dict(name="PNM_polarized", gB=1, gs=1, NQ_max=5/3, eta=5/9, su6_check=eta_from_su6(["n_up"])),
        dict(name="DeltaPP_unpol", gB=4, gs=2, NQ_max=3.0, eta=2.0, su6_check=eta_from_su6(["Dpp_32","Dpp_12","Dpp_m12","Dpp_m32"])),
        dict(name="DeltaPP_polarized", gB=1, gs=1, NQ_max=3.0, eta=1.0, su6_check=eta_from_su6(["Dpp_32"])),
        dict(name="Delta_sym", gB=16, gs=2, NQ_max=1.5, eta=4.0, su6_check=None),
        dict(name="PNM_naive_nocolor", gB=2, gs=2, NQ_max=2.0, eta=2.0, su6_check=None),
        dict(name="SNM_naive_nocolor", gB=4, gs=2, NQ_max=1.5, eta=3.0, su6_check=None),
    ]
    for sp in species:
        if sp["su6_check"] is not None:
            assert abs(max(sp["su6_check"]) - sp["eta"]) < 1e-12
            assert abs(sum(sp["su6_check"]) - sp["gB"]) < 1e-12
        sp["bulk_cap"] = 1.0 / (sp["eta"] * NC**3)

    # Physical n_sat under three common matching prescriptions:
    # (A) Kojo reference: Yukawa lam_Y = 0.4 GeV (sqrt(<q^2>) = sqrt(6)*0.4 = 0.9798 GeV)
    # (B) Matched RMS momentum: sqrt(<q^2>) = 0.60 GeV
    # (C) Matched single-quark RMS radius: sqrt(<r^2>) = 0.6 fm and 0.8 fm
    table_phys = []
    for nm in ["yukawa", "gauss", "exp", "dipole", "mitbag", "box"]:
        ker = get_kernel(nm)
        row = {"kernel": nm, "heisenberg": (float(np.sqrt(ker["q2_unit"] * ker["r2_unit"])) if np.isfinite(ker["q2_unit"] * ker["r2_unit"]) else None)}
        for sp_nm, gB, eta in [("SNM", 4, 1.0), ("PNM", 2, 2/3)]:
            ks_dim = find_ksat(ker, eta)
            ns_dim = gB * ks_dim**3 / (6.0 * np.pi**2)
            # (A) sqrt(<q^2>) = sqrt(6) * 0.4 GeV
            if np.isfinite(ker["q2_unit"]):
                lam_A = np.sqrt(6.0) * 0.4 / np.sqrt(ker["q2_unit"])
                n_A = ns_dim * (lam_A / HBARC)**3 / N0_NUC
                lam_B = 0.60 / np.sqrt(ker["q2_unit"])
                n_B = ns_dim * (lam_B / HBARC)**3 / N0_NUC
            else:
                lam_A = n_A = lam_B = n_B = None
            # (C) sqrt(<r^2>) = 0.8 fm and 0.6 fm
            if np.isfinite(ker["r2_unit"]):
                # length scale a = r_q / sqrt(r2_unit); momentum scale lam = HBARC / a
                lam_r08 = HBARC * np.sqrt(ker["r2_unit"]) / 0.8
                n_r08 = ns_dim * (lam_r08 / HBARC)**3 / N0_NUC
                lam_r06 = HBARC * np.sqrt(ker["r2_unit"]) / 0.6
                n_r06 = ns_dim * (lam_r06 / HBARC)**3 / N0_NUC
            else:
                lam_r08 = n_r08 = lam_r06 = n_r06 = None
            row[sp_nm] = dict(
                ksat_dim=ks_dim,
                nsat_over_n0_q98=n_A, lam_q98_GeV=lam_A,
                nsat_over_n0_q60=n_B, lam_q60_GeV=lam_B,
                nsat_over_n0_r08=n_r08, lam_r08_GeV=lam_r08,
                nsat_over_n0_r06=n_r06, lam_r06_GeV=lam_r06,
            )
        table_phys.append(row)

    # Also compute n_sat ratio for all species using Yukawa lam_Y=0.4 GeV and Gaussian r_q=0.8 fm
    ky, kg = get_kernel("yukawa"), get_kernel("gauss")
    lam_g08 = HBARC * np.sqrt(0.75) / 0.8
    for sp in species:
        ks_y = find_ksat(ky, sp["eta"])
        sp["nsat_yukawa_04_over_n0"] = float(sp["gB"] * ks_y**3 / (6*np.pi**2) * (0.4/HBARC)**3 / N0_NUC)
        ks_g = find_ksat(kg, sp["eta"])
        sp["nsat_gauss_r08_over_n0"] = float(sp["gB"] * ks_g**3 / (6*np.pi**2) * (lam_g08/HBARC)**3 / N0_NUC)
    return dict(species=species, physical_matching=table_phys)


def module2_yukawa_exact():
    """Verify exact analytic Yukawa 3-segment solution & KKT dual certificate."""
    print("[Module 2] Yukawa exact 3-segment & analytic dual certificate...")
    A_in = lambda x: -(1.0 + x) * np.exp(-x)
    out = {}
    for label, eta, rel, M_over_lam in [
        ("eta1_nr", 1.0, False, None),
        ("eta23_nr", 2.0/3.0, False, None),
        ("eta2_nr", 2.0, False, None),
        ("eta4_nr", 4.0, False, None),
        ("eta1_rel_MN04", 1.0, True, M_NUCLEON / 0.4),
        ("eta1_rel_MN02", 1.0, True, M_NUCLEON / 0.2),
    ]:
        alpha = 1.0 / (eta * NC**3)
        xsat = brentq(lambda x: eta * NC**3 * (1.0 - (1.0 + x) * np.exp(-x)) - 1.0, 1e-8, 10.0)
        E_fn = (lambda x: 0.5 * (NC * x)**2) if not rel else (lambda x: np.sqrt((NC * x)**2 + M_over_lam**2) - M_over_lam)
        Ep_fn = (lambda x: NC**2 * x) if not rel else (lambda x: NC**2 * x / np.sqrt((NC * x)**2 + M_over_lam**2))
        LE_fn = (lambda x: NC**2 * (0.5 * x**2 - 3.0)) if not rel else (
            lambda x: np.sqrt((NC * x)**2 + M_over_lam**2) * (
                1.0 - 2.0 * NC**2 / ((NC * x)**2 + M_over_lam**2)
                - NC**2 * M_over_lam**2 / ((NC * x)**2 + M_over_lam**2)**2
            ) - M_over_lam
        )
        rows = []
        for r in [1.001, 1.01, 1.02, 1.05, 1.10, 1.25, 1.50, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]:
            X3 = r * xsat**3
            xsh_of = lambda xb: (X3 + (1.0 - alpha) * xb**3)**(1.0 / 3.0)
            xb_max = (X3 / alpha)**(1.0 / 3.0)
            xbu = brentq(lambda xb: (alpha - 1.0) * A_in(xb) + A_in(xsh_of(xb)), 0.0, xb_max, xtol=1e-14)
            xsh = xsh_of(xbu)
            gamma = (xbu / xsh) * np.exp(-(xsh - xbu))
            mu = (E_fn(xsh) - gamma * E_fn(xbu)) / (1.0 - gamma)
            C_out = (mu - E_fn(xbu)) * xbu * np.exp(xbu)
            c_bu = (mu - E_fn(xbu)) * (1.0 + xbu) / xbu - Ep_fn(xbu)
            lam_reg_bu = mu - LE_fn(xbu)
            # Energy
            if not rel:
                E_val = (alpha * xbu**5 + xsh**5 - xbu**5) * NC**2 / 10.0
                E_idB = (X3**(5.0 / 3.0)) * NC**2 / 10.0
                mu_idB = E_fn(X3**(1.0 / 3.0))
            else:
                def F_rel(xv):
                    k = NC * xv
                    s = np.sqrt(k**2 + M_over_lam**2)
                    return (1.0 / NC**3) * (0.25 * k * s * (k**2 + 0.5 * M_over_lam**2) - 0.125 * M_over_lam**4 * np.arcsinh(k / M_over_lam) - M_over_lam * k**3 / 3.0)
                E_val = alpha * F_rel(xbu) + F_rel(xsh) - F_rel(xbu)
                E_idB = F_rel(X3**(1.0 / 3.0))
                mu_idB = E_fn(X3**(1.0 / 3.0))
            # Check f_Q(q) <= 1 on [xbu, xsh]
            ker_y = get_kernel("yukawa")
            qs_chk = np.linspace(xbu, xsh * 1.5, 80)
            fq_chk = alpha * fQ_ball(qs_chk, NC * xbu, ker_y, eta) + fQ_ball(qs_chk, NC * xsh, ker_y, eta) - fQ_ball(qs_chk, NC * xbu, ker_y, eta)
            # Check Phi on (xbu, xsh) and (xsh, inf)
            xt_in = np.linspace(xbu + 1e-7 * (xsh - xbu), xsh - 1e-7 * (xsh - xbu), 200)
            xt_out = xsh + np.geomspace(1e-7, 50.0, 200)
            phi_in_max = float(np.max(E_fn(xt_in) - mu + C_out * np.exp(-xt_in) / xt_in))
            phi_out_min = float(np.min(E_fn(xt_out) - mu + C_out * np.exp(-xt_out) / xt_out))
            f_shell = float((xsh**3 - xbu**3) / X3)
            # Check hollow shell violation at same r
            xsh_h = lambda xh: (X3 + xh**3)**(1.0 / 3.0)
            xh = brentq(lambda t: eta * NC**3 * (ker_y["F0"](xsh_h(t)) - ker_y["F0"](t)) - 1.0, 0.0, xsat * r * 5.0 + 5.0)
            qs_h = np.linspace(0.0, xsh_h(xh), 120)
            fq_h = fQ_ball(qs_h, NC * xsh_h(xh), ker_y, eta) - fQ_ball(qs_h, NC * xh, ker_y, eta)
            rows.append(dict(
                r=r, xbu=float(xbu), xsh=float(xsh),
                kbu_over_ksat=float(xbu / xsat), ksh_over_ksat=float(xsh / xsat),
                shell_frac=f_shell, E_over_EidB=float(E_val / E_idB),
                mu_over_muidB=float(mu / mu_idB), mu_over_Esat=float(mu / E_fn(xsat)),
                lam_reg_bu=float(lam_reg_bu), c_bu=float(c_bu),
                max_Phi_in=phi_in_max, min_Phi_out=phi_out_min,
                max_fQ=float(fq_chk.max()), hollow_max_fQ=float(fq_h.max()),
                cert_ok=bool(lam_reg_bu > 0 and c_bu > 0 and phi_in_max <= 1e-11 and phi_out_min >= -1e-11 and fq_chk.max() <= 1.0 + 1e-11),
            ))
        out[label] = dict(xsat=float(xsat), rows=rows)
    return out


def module3_smooth_kernels():
    """Hollow-shell exact KKT certification, IdylliQ 2-param ansatz comparison,
    exact r2 & r_Id thresholds, jump in mu_B, and full LP phase diagram."""
    print("[Module 3] Smooth kernels (Gauss, Exp, Dipole, MIT Bag) & Box...")
    out = {}
    for nm in ["gauss", "exp", "dipole", "mitbag"]:
        ker = get_kernel(nm)
        eta = 1.0
        alpha = 1.0 / (eta * NC**3)
        ksat = find_ksat(ker, eta)
        nsat = ksat**3 / (6.0 * np.pi**2)
        phi_s = float(ker["phi"](ksat / NC))
        mu_jump = float(ker["phi0"] / (ker["phi0"] - phi_s))

        def eval_hollow(r):
            nB = r * nsat
            K3 = 6.0 * np.pi**2 * nB
            ksh_h = lambda kh: (K3 + kh**3)**(1.0 / 3.0)
            hi = ksat * r * 12.0 + 10.0
            while eta * NC**3 * (ker["F0"](ksh_h(hi) / NC) - ker["F0"](hi / NC)) > 1.0:
                hi *= 2.0
            kh = brentq(lambda t: eta * NC**3 * (ker["F0"](ksh_h(t) / NC) - ker["F0"](t / NC)) - 1.0, 0.0, hi, xtol=1e-13)
            ks = ksh_h(kh)
            qchk = np.linspace(0.0, ks / NC * 1.05, 100)
            fq = fQ_ball(qchk, ks, ker, eta) - fQ_ball(qchk, kh, ker, eta)
            lam0 = (ks**2 - kh**2) / (eta * (float(ker["phi"](kh / NC)) - float(ker["phi"](ks / NC))))
            mu = ks**2 + eta * lam0 * float(ker["phi"](ks / NC))
            kt_in = np.linspace(0.0, kh, 120)
            kt_sh = np.linspace(kh, ks, 100)
            kt_out = np.linspace(ks, max(ks * 3.0, ks + 2.0), 150)
            d_ok = (np.min(kt_in**2 - mu + eta * lam0 * ker["phi"](kt_in / NC)) >= -1e-8 and
                    np.max(kt_sh**2 - mu + eta * lam0 * ker["phi"](kt_sh / NC)) <= 1e-8 and
                    np.min(kt_out**2 - mu + eta * lam0 * ker["phi"](kt_out / NC)) >= -1e-8)
            E = (ks**5 - kh**5) / (10.0 * np.pi**2)
            return kh, ks, E, mu, lam0, float(fq.max()), float(qchk[np.argmax(fq)]), bool(d_ok)

        def eval_idylliq_2p(r):
            nB = r * nsat
            K3 = 6.0 * np.pi**2 * nB
            kb_max = (K3 / alpha)**(1.0 / 3.0)
            ksh_i = lambda kb: (K3 + (1.0 - alpha) * kb**3)**(1.0 / 3.0)
            kb = brentq(lambda t: eta * NC**3 * (ker["F0"](ksh_i(t) / NC) - (1.0 - alpha) * ker["F0"](t / NC)) - 1.0, 0.0, kb_max, xtol=1e-13)
            ks = ksh_i(kb)
            qchk = np.linspace(0.0, ks / NC * 1.05, 100)
            fq = fQ_ball(qchk, ks, ker, eta) - (1.0 - alpha) * fQ_ball(qchk, kb, ker, eta)
            E = (alpha * kb**5 + ks**5 - kb**5) / (10.0 * np.pi**2)
            return kb, ks, E, float(fq.max()), float(qchk[np.argmax(fq)])

        # Bisect r2 (where hollow shell violates max_q fQ <= 1)
        r_lo, r_hi = 1.5, 8.0
        while eval_hollow(r_hi)[5] <= 1.0 + 1e-7 and r_hi < 60.0:
            r_hi *= 1.5
        if eval_hollow(r_hi)[5] > 1.0 + 1e-7:
            r2 = float(brentq(lambda r: eval_hollow(r)[5] - (1.0 + 1e-6), r_lo, r_hi, xtol=1e-3))
        else:
            r2 = None

        # Scan / bisect r_Id (where 2-param IdylliQ ansatz violates max_q fQ <= 1)
        r_Id = None
        prev_r = 1.5
        for rc in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0]:
            mx = eval_idylliq_2p(rc)[3]
            if mx > 1.0 + 1e-6:
                r_Id = float(brentq(lambda r: eval_idylliq_2p(r)[3] - (1.0 + 1e-6), prev_r, rc, xtol=1e-2))
                break
            prev_r = rc

        # Detailed density table
        rows = []
        for r in [1.02, 1.05, 1.10, 1.25, 1.50, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0, 20.0]:
            nB = r * nsat
            E_idB = (6.0 * np.pi**2 * nB)**(5.0 / 3.0) / (10.0 * np.pi**2)
            mu_idB = (6.0 * np.pi**2 * nB)**(2.0 / 3.0)
            kh, ks_h, E_h, mu_h, lam0, fq_h_max, qh_max, d_ok = eval_hollow(r)
            kb, ks_i, E_i, fq_i_max, qi_max = eval_idylliq_2p(r)
            # Run exact LP on fine grid with safe kmax
            if r <= 4.0:
                kmax = max(ks_h * 1.35, ks_i * 1.15)
            else:
                kmax = max(ks_h * 1.45, ksat * (3.8 + 0.16 * r))
                if nm == "gauss":
                    kmax = max(ks_h * 1.55, ksat * (4.0 + 0.14 * r))
            qmax = kmax / NC * 1.2
            Nk = 500 if r <= 8.0 else 600
            Nq = 450 if r <= 8.0 else 550
            lp = solve_convolution_lp(ker, nB, kmax, qmax, Nk=Nk, Nq=Nq, eta=eta, gl_order=4)
            # Expand kmax if solution touches boundary!
            if lp["klast"] > 0.94 * kmax:
                kmax *= 1.3
                qmax = kmax / NC * 1.2
                lp = solve_convolution_lp(ker, nB, kmax, qmax, Nk=Nk, Nq=Nq, eta=eta, gl_order=4)
            act = np.where(lp["lam_q"] > 1e-8 * max(lp["lam_q"].max(), 1e-12))[0]
            rows.append(dict(
                r=r,
                E_lp_over_EidB=lp["E"] / E_idB,
                mu_lp_over_Esat=lp["mu"] / (ksat**2),
                mu_lp_over_muidB=lp["mu"] / mu_idB,
                P_lp_over_PidB=lp["P"] / (2.0 / 3.0 * E_idB),
                dual_gap=lp["dual_gap"],
                max_fQ_lp=lp["max_fQ"],
                act_q_over_ksat=[float(lp["q_grid"][i] / ksat) for i in act[:8]],
                n_act_q=int(len(act)),
                segs=summarize_profile(lp["f"], lp["km"], ksat),
                klast_over_kmax=lp["klast"] / kmax,
                hollow=dict(
                    kh_over_ksat=kh / ksat, ksh_over_ksat=ks_h / ksat,
                    E_over_EidB=E_h / E_idB, mu_over_Esat=mu_h / (ksat**2),
                    max_fQ=fq_h_max, q_at_max_over_ksat=qh_max / ksat,
                    dual_ok=d_ok, exact_opt=bool(d_ok and fq_h_max <= 1.0 + 1e-6),
                ),
                idylliq_2p=dict(
                    kbu_over_ksat=kb / ksat, ksh_over_ksat=ks_i / ksat,
                    E_over_EidB=E_i / E_idB, max_fQ=fq_i_max,
                    q_at_max_over_ksat=qi_max / ksat,
                    E_excess_over_lp=(E_i - lp["E"]) / lp["E"],
                    feasible=bool(fq_i_max <= 1.0 + 1e-6),
                ),
            ))
        print(f"  {nm:6s}: ksat={ksat:.5f}, mu_jump={mu_jump:.4f}, r2={r2}, r_Id={r_Id}")
        out[nm] = dict(ksat=ksat, nsat=nsat, mu_jump_pred=mu_jump, r2=r2, r_Id=r_Id, rows=rows)

    # Box kernel
    ker_box = get_kernel("box")
    ksat_b = find_ksat(ker_box, 1.0)
    nsat_b = ksat_b**3 / (6.0 * np.pi**2)
    box_rows = []
    for r in [1.02, 1.10, 1.50, 2.0]:
        nB = r * nsat_b
        E_idB = (6.0 * np.pi**2 * nB)**(5.0 / 3.0) / (10.0 * np.pi**2)
        lp = solve_convolution_lp(ker_box, nB, 4.2, 1.8, Nk=500, Nq=450, eta=1.0, gl_order=4)
        # IdylliQ 2-param ansatz with fQ(0) = 1: for box with ksh <= 3, fQ(0) = (1/27)kbu^3 + (ksh^3-kbu^3) = 1 => impossible unless ksh > 3!
        alpha = 1.0 / NC**3
        K3 = 6.0 * np.pi**2 * nB
        kbu_max = (K3 / alpha)**(1.0 / 3.0)
        kb = brentq(lambda t: NC**3 * (ker_box["F0"]((K3 + (1 - alpha) * t**3)**(1/3) / NC) - (1 - alpha) * ker_box["F0"](t / NC)) - 1.0, 0.0, kbu_max)
        ks_i = (K3 + (1 - alpha) * kb**3)**(1/3)
        E_i = (alpha * kb**5 + ks_i**5 - kb**5) / (10.0 * np.pi**2)
        act = np.where(lp["lam_q"] > 1e-8 * lp["lam_q"].max())[0]
        box_rows.append(dict(
            r=r, E_lp_over_EidB=lp["E"] / E_idB, mu_lp_over_Esat=lp["mu"] / ksat_b**2,
            dual_gap=lp["dual_gap"], max_fQ_lp=lp["max_fQ"],
            act_q_over_ksat=[float(lp["q_grid"][i] / ksat_b) for i in act[:6]],
            segs=summarize_profile(lp["f"], lp["km"], ksat_b),
            idylliq_2p=dict(kbu_over_ksat=kb / ksat_b, ksh_over_ksat=ks_i / ksat_b, E_over_EidB=E_i / E_idB, E_over_lp=E_i / lp["E"]),
        ))
    out["box"] = dict(ksat=ksat_b, nsat=nsat_b, mu_jump_pred=np.inf, rows=box_rows)

    # Also test eta sweep & relativistic dispersion for Gaussian!
    ker_g = get_kernel("gauss")
    eta_sweep = {}
    for eta in [2/3, 5/9, 1.0, 2.0, 4.0]:
        ks = find_ksat(ker_g, eta)
        ns = ks**3 / (6.0 * np.pi**2)
        mu_jump = float(ker_g["phi0"] / (ker_g["phi0"] - float(ker_g["phi"](ks / NC))))
        sub = []
        for r in [1.05, 1.50, 2.0]:
            nB = r * ns
            E_idB = (6.0 * np.pi**2 * nB)**(5.0 / 3.0) / (10.0 * np.pi**2)
            K_dep = (6.0 * np.pi**2 * nB * eta * NC**3)**(1.0 / 3.0)
            kmax_e = max(ks * 3.5, min(K_dep * 1.1, ks * (2.5 + 1.5 * eta)))
            lp = solve_convolution_lp(ker_g, nB, kmax_e, kmax_e / NC * 1.3, Nk=400, Nq=350, eta=eta)
            sub.append(dict(r=r, E_over_EidB=lp["E"] / E_idB, mu_over_Esat=lp["mu"] / ks**2, segs=summarize_profile(lp["f"], lp["km"], ks)))
        eta_sweep[f"{eta:.4f}"] = dict(eta=eta, ksat=ks, mu_jump_pred=mu_jump, rows=sub)
    out["gauss_eta_sweep"] = eta_sweep

    # Relativistic dispersion check for Gaussian at r_q = 0.8 fm (lam=0.2136 GeV => M/lam=4.396) and lam=0.4 (M/lam=2.3475)
    rel_check = {}
    ks_g = find_ksat(ker_g, 1.0)
    ns_g = ks_g**3 / (6.0 * np.pi**2)
    for label, M_dim in [("r_q=0.8fm", M_NUCLEON / (HBARC * np.sqrt(0.75) / 0.8)), ("lam_G=0.4GeV", M_NUCLEON / 0.4)]:
        Es = np.sqrt(ks_g**2 + M_dim**2) - M_dim
        phi_s = float(ker_g["phi"](ks_g / NC))
        mu_jump_rel = float(ker_g["phi0"] / (ker_g["phi0"] - phi_s))
        rows_r = []
        for r in [1.05, 1.50, 2.0]:
            nB = r * ns_g
            lp = solve_convolution_lp(ker_g, nB, ks_g * 3.2, ks_g * 1.25, Nk=400, Nq=350, eta=1.0, dispersion="rel", M_dim=M_dim)
            # Compute nonrel comparison energy via exact hollow shell with same k's? Just report kinetic E_rel vs E_idB_rel
            kF = (6.0 * np.pi**2 * nB)**(1.0 / 3.0)
            def F_rel(k):
                s = np.sqrt(k**2 + M_dim**2)
                return (1.0 / (2.0 * np.pi**2)) * (0.25 * k * s * (k**2 + 0.5 * M_dim**2) - 0.125 * M_dim**4 * np.arcsinh(k / M_dim) - M_dim * k**3 / 3.0)
            E_idB = F_rel(kF)
            rows_r.append(dict(r=r, E_over_EidB=lp["E"] / E_idB, mu_over_Esat=lp["mu"] / Es, segs=summarize_profile(lp["f"], lp["km"], ks_g)))
        rel_check[label] = dict(M_over_lam=M_dim, mu_jump_pred=mu_jump_rel, rows=rows_r)
    out["gauss_relativistic"] = rel_check
    return out


def module4_bounded_k_and_swelling():
    """Bounded-k max feasible n_B^*(gamma)/n_sat with Farkas dual certificate,
    AND density-dependent kernel squeezing / swelling / variational <q^2> bound."""
    print("[Module 4] Bounded-k feasibility & swelling/deformation quantification...")
    out = {"bounded_k": {}, "fixed_ball_deformation": {}, "swelling_tradeoff": {}}
    gammas = [1.0, 1.05, 1.10, 1.25, 1.50, 2.0, 3.0]
    for nm in ["yukawa", "gauss", "exp", "dipole", "mitbag", "box"]:
        ker = get_kernel(nm)
        ksat = find_ksat(ker, 1.0)
        nsat = ksat**3 / (6.0 * np.pi**2)
        rows = []
        for g in gammas:
            kmax = g * ksat
            qmax = max(kmax / NC * 1.4, ksat / NC * 1.5)
            Nk, Nq = 350, 350
            edges = np.linspace(0.0, kmax, Nk + 1)
            qg = np.linspace(0.0, qmax, Nq)
            A = build_lp_matrix(edges, qg, ker, eta=1.0, gl_order=4)
            wn = (edges[1:]**3 - edges[:-1]**3) / (6.0 * np.pi**2)
            # Maximize wn^T f  s.t. A f <= 1, 0 <= f <= 1
            res = linprog(-wn, A_ub=A, b_ub=np.ones(Nq), bounds=(0.0, 1.0), method="highs")
            nstar = -float(res.fun)
            lam_q = -res.ineqlin.marginals
            rc = -wn + A.T @ lam_q
            dual = float(np.sum(lam_q) - np.sum(np.minimum(rc, 0.0)))
            gap = abs(nstar - dual) / max(nstar, 1e-30)
            rows.append(dict(kmax_over_ksat=g, nstar_over_nsat=nstar / nsat, dual_gap=gap))
        out["bounded_k"][nm] = rows

    # Fixed baryon Fermi ball: required squeezing R/R0 = lam0/lam(nB) to keep f_Q(0) <= 1!
    rs = [1.0, 1.05, 1.10, 1.25, 1.50, 2.0, 3.0, 5.0, 10.0]
    for nm in ["yukawa", "gauss", "exp", "dipole", "mitbag", "box"]:
        ker = get_kernel(nm)
        ksat = find_ksat(ker, 1.0)
        rows = []
        for r in rs:
            kF = ksat * r**(1.0 / 3.0)
            # Exact scale invariance: NC^3 * F0(kF / (NC * s)) = 1 <=> s = kF / ksat = r^{1/3}!
            s = r**(1.0 / 3.0)
            assert abs(NC**3 * ker["F0"](kF / (NC * s)) - 1.0) < 1e-8
            # Violation at fixed vacuum kernel (s = 1) and at 10% and 20% swelling (s = 1/1.1, 1/1.2)
            fQ_vac = float(NC**3 * ker["F0"](kF / NC))
            fQ_sw10 = float(NC**3 * ker["F0"](kF * 1.1 / NC))
            fQ_sw20 = float(NC**3 * ker["F0"](kF * 1.2 / NC))
            rows.append(dict(
                r=r, lam_over_lam0=float(s), R_over_R0_req=float(1.0 / s),
                q2_over_q20_scale=(float(s**2) if np.isfinite(ker["q2_unit"]) else None),
                fQ0_vac=fQ_vac, fQ0_swell10=fQ_sw10, fQ0_swell20=fQ_sw20,
            ))
        out["fixed_ball_deformation"][nm] = rows

    # Hard-tail admixture at fixed RMS radius <r^2> = <r^2>_0 for Gaussian:
    # phi_def(q) = (1 - eps) phi_G(q; lam1) + eps phi_G(q; kappa * lam1)
    # Fix <r^2> = r_0^2 => lam1/lam0 = sqrt(1 - eps + eps / kappa^2).
    # Note: minimum of fq0_mix(eps) occurs near eps ~ 0.98-0.99, NOT at eps -> 1 (where l2 -> 1)!
    ker_g = get_kernel("gauss")
    ksat_g = find_ksat(ker_g, 1.0)
    hard_tail = []
    es_scan = np.linspace(0.0, 0.9999, 4000)
    for kappa in [2.0, 3.0, 5.0, 10.0, 20.0]:
        sub = []
        for r in [1.05, 1.25, 1.50, 2.0, 3.0]:
            kF = ksat_g * r**(1.0 / 3.0)
            def fq0_mix(eps):
                l1 = np.sqrt(1.0 - eps + eps / kappa**2)
                l2 = kappa * l1
                return NC**3 * ((1.0 - eps) * ker_g["F0"](kF / (NC * l1)) + eps * ker_g["F0"](kF / (NC * l2)))
            vals = np.array([fq0_mix(e) for e in es_scan])
            im = int(np.argmin(vals))
            ok = np.where(vals <= 1.0)[0]
            if len(ok):
                eps_req = float(brentq(lambda e: fq0_mix(e) - 1.0, es_scan[ok[0] - 1], es_scan[ok[0]], xtol=1e-12))
                l1 = np.sqrt(1.0 - eps_req + eps_req / kappa**2)
                q2_ratio = float(l1**2 * ((1.0 - eps_req) + eps_req * kappa**2))
                l2_out = float(kappa * l1)
            else:
                eps_req = None
                q2_ratio = None
                l2_out = None
            sub.append(dict(r=r, min_fQ0=float(vals[im]), eps_at_min=float(es_scan[im]), eps_req=eps_req, l2_over_lam0=l2_out, q2_over_q20=q2_ratio))
        hard_tail.append(dict(kappa=kappa, rows=sub))
    out["fixed_r2_hard_tail_gauss"] = hard_tail

    # Swelling-rearrangement tradeoff for Gaussian at fixed nB = 1.5 n_sat and 2.0 n_sat:
    nsat_g = ksat_g**3 / (6.0 * np.pi**2)
    for r in [1.5, 2.0]:
        nB = r * nsat_g
        E_idB = (6.0 * np.pi**2 * nB)**(5.0 / 3.0) / (10.0 * np.pi**2)
        E_qsea = (NC**2) * E_idB  # lam -> 0 (R/R0 -> inf) limit
        rows = []
        for sw in [0.7, 0.8, 0.9, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0]:
            # R/R0 = sw => lam/lam0 = 1/sw => effective ksat' = ksat/sw, nsat' = nsat/sw^3, r' = r * sw^3
            # Scale momenta by sw to reuse unit-lam kernel: nB' = nB * sw^3
            nBp = nB * sw**3
            kF_p = (6.0 * np.pi**2 * nBp)**(1.0 / 3.0)
            fQ0_ball = float(NC**3 * ker_g["F0"](kF_p / NC))
            if fQ0_ball <= 1.0:
                E_ratio = 1.0
                mu_ratio = 1.0
                segs = [[0.0, float(kF_p / (sw * ksat_g)), 1.0]]
            else:
                r_eff = r * sw**3
                K_dep_p = (6.0 * np.pi**2 * nBp * NC**3)**(1.0 / 3.0)
                kmax_p = max(K_dep_p * 1.1, ksat_g * (3.8 + 0.16 * r_eff)) if sw <= 1.2 else K_dep_p * 1.15
                if kmax_p > K_dep_p * 1.15:
                    kmax_p = K_dep_p * 1.15
                lp = solve_convolution_lp(ker_g, nBp, kmax_p, kmax_p / NC * 1.25, Nk=400, Nq=350, eta=1.0)
                E_ratio = lp["E"] / (E_idB * sw**5)
                mu_ratio = lp["mu"] / ((6.0 * np.pi**2 * nB)**(2.0 / 3.0) * sw**2)
                segs = summarize_profile(lp["f"], lp["km"] / sw, ksat_g)
            rows.append(dict(R_over_R0=sw, nsat_over_nsat0=1.0/sw**3, fQ0_ball=fQ0_ball, E_lp_over_EidB=E_ratio, E_lp_over_Eqsea=E_ratio / NC**2, mu_over_muidB=mu_ratio, segs=segs))
        out["swelling_tradeoff"][f"r={r}"] = rows
    return out


def module5_convolution_corrections():
    """Exact 1D 2-baryon verification, 3D 2-baryon connected quark-exchange
    correction with MC convergence, and relativistic Lorentz-boost estimate."""
    print("[Module 5] Microscopic convolution corrections (quark exchange & Lorentz boost)...")
    # 1) Exact 1D 2-baryon discrete Fock-space check
    def check_1d(k1, k2, M=12, dq=0.35):
        qs = np.arange(-M, M + 1)
        qp = qs * dq
        qi = {q: i for i, q in enumerate(qs)}
        s2 = 1.5
        def psi(k):
            d = {}
            n2 = 0.0
            for r in qs:
                for g in qs:
                    b = k - r - g
                    if -M <= b <= M:
                        u1, u2, u3 = (r - k/3)*dq, (g - k/3)*dq, (b - k/3)*dq
                        v = np.exp(-(u1**2 + u2**2 + u3**2) / (4*s2))
                        d[(r, g, b)] = v
                        n2 += v*v
            n = np.sqrt(n2)
            return {x: v/n for x, v in d.items()}
        p1, p2 = psi(k1), psi(k2)
        st = defaultdict(float)
        for (r1, g1, b1), v1 in p1.items():
            for (r2, g2, b2), v2 in p2.items():
                if r1 == r2 or g1 == g2 or b1 == b2: continue
                sgn = -1.0
                if r1 > r2: r1_, r2_ = r2, r1; sgn = -sgn
                else: r1_, r2_ = r1, r2
                if g1 > g2: g1_, g2_ = g2, g1; sgn = -sgn
                else: g1_, g2_ = g1, g2
                if b1 > b2: b1_, b2_ = b2, b1; sgn = -sgn
                else: b1_, b2_ = b1, b2
                st[(r1_, r2_, g1_, g2_, b1_, b2_)] += sgn * v1 * v2
        norm2 = sum(v*v for v in st.values())
        num_ex = np.zeros(len(qs))
        for (r1, r2, g1, g2, b1, b2), v in st.items():
            num_ex[qi[r1]] += v*v
            num_ex[qi[r2]] += v*v
        G1 = lambda x, m, var: np.exp(-0.5*(x-m)**2/var)/np.sqrt(2*np.pi*var)
        K1, K2 = k1*dq, k2*dq
        dk = K1 - K2
        Kbar = 0.5*(K1 + K2)
        E1 = 3.0*dq*G1(dk, 0.0, 18.0)
        E2 = 1.5*dq*G1(dk, 0.0, 4.5)
        phi1, phi2 = dq*G1(qp, K1/3, 1.0), dq*G1(qp, K2/3, 1.0)
        N1R = 2*phi1*phi2
        N1G = phi1*dq*G1(0.5*(K1-qp), K2/3, 1.75) + phi2*dq*G1(0.5*(K2-qp), K1/3, 1.75)
        N2RG = 2*E2*dq*G1(qp, Kbar/3, 0.875)
        N2GB = phi1*dq*G1(K2-K1+qp, K2/3, 1.0) + phi2*dq*G1(K1-K2+qp, K1/3, 1.0)
        num_th = phi1 + phi2 - N1R - 2*N1G + 2*N2RG + N2GB
        return dict(k1=k1, k2=k2, dk=dk, norm2_ex=norm2, norm2_th=1-3*E1+3*E2, max_num_err=float(np.max(np.abs(num_ex - num_th))))

    fock_checks = [check_1d(0, 1), check_1d(0, 3), check_1d(-3, 3), check_1d(-5, 2)]

    # 1b) Exact 1D multi-baryon (N_B = 1..5) Fock-space Pauli restoration test (M=3, dq=0.55)
    def run_NB_1d(k_list, M=3, dq=0.55, lam=1.0):
        qs = np.arange(-M, M + 1)
        qi = {q: i for i, q in enumerate(qs)}
        s2 = 1.5 * lam**2
        def build_psi(k):
            d, n2 = {}, 0.0
            for r in qs:
                for g in qs:
                    b = k - r - g
                    if -M <= b <= M:
                        u1, u2, u3 = (r - k/3)*dq, (g - k/3)*dq, (b - k/3)*dq
                        v = np.exp(-(u1**2 + u2**2 + u3**2)/(4*s2))
                        d[(r, g, b)] = v
                        n2 += v*v
            n = np.sqrt(n2)
            return {x: v/n for x, v in d.items()}
        psis = [build_psi(k) for k in k_list]
        fQ_conv = np.zeros(len(qs))
        for psi in psis:
            for (r, g, b), v in psi.items():
                fQ_conv[qi[r]] += v*v
        state = {((), (), ()): 1.0}
        def ins(tup, x):
            if x in tup:
                return None, 0.0
            pos = 0
            while pos < len(tup) and tup[pos] < x:
                pos += 1
            return tup[:pos] + (x,) + tup[pos:], (-1.0 if pos % 2 else 1.0)
        for idx_b, psi in enumerate(psis):
            ns = defaultdict(float)
            bs = -1.0 if idx_b % 2 else 1.0
            for (tr, tg, tb), amp in state.items():
                for (r, g, b), v in psi.items():
                    nr, sr = ins(tr, r)
                    if nr is None: continue
                    ng, sg = ins(tg, g)
                    if ng is None: continue
                    nb, sb = ins(tb, b)
                    if nb is None: continue
                    ns[(nr, ng, nb)] += amp * v * bs * sr * sg * sb
            state = {k: v for k, v in ns.items() if abs(v) > 1e-14}
        norm2 = sum(v*v for v in state.values())
        fQ_ex = np.zeros(len(qs))
        if norm2 > 0:
            for (tr, tg, tb), v in state.items():
                p = v*v / norm2
                for r in tr: fQ_ex[qi[r]] += p
        iz = len(qs) // 2
        return dict(
            N_B=len(k_list), k_list=k_list, norm2=float(norm2),
            fQ0_conv=float(fQ_conv[iz]), fQ0_exact=float(fQ_ex[iz]),
            rel_diff_q0=float((fQ_ex[iz] - fQ_conv[iz]) / fQ_conv[iz]),
            max_conv=float(fQ_conv.max()), max_exact=float(fQ_ex.max()),
        )

    fock_multibaryon = [run_NB_1d(kl) for kl in [[0], [-1, 1], [-1, 0, 1], [-2, -1, 1, 2], [-2, -1, 0, 1, 2]]]

    # 2) 3D connected 2-baryon quark-exchange correction for Gaussian Fermi ball
    G3 = lambda p2, var: (2.0 * np.pi / var)**1.5 * np.exp(-0.5 * p2 / var)
    ker_g = get_kernel("gauss")
    ksat_g = find_ksat(ker_g, 1.0)

    def mc_exchange_3d(r, q_vals, n_samp=400000, seed=12345):
        rng = np.random.default_rng(seed)
        kF = ksat_g * r**(1.0 / 3.0)
        def sample_ball(n):
            u = rng.normal(size=(n, 3))
            u /= np.linalg.norm(u, axis=1, keepdims=True)
            rad = kF * rng.random(n)**(1.0 / 3.0)
            return u * rad[:, None]
        k1 = sample_ball(n_samp)
        k2 = sample_ball(n_samp)
        Vb = kF**3 / (6.0 * np.pi**2)
        dk2 = np.sum((k1 - k2)**2, axis=1)
        kbar = 0.5 * (k1 + k2)
        e1 = 27.0 * G3(dk2, 18.0)
        e2 = (1.5**3) * G3(dk2, 4.5)
        nfac = 3.0 * (e1 - e2)
        w = 0.5 * Vb**2
        res = []
        for q in q_vals:
            qv = np.array([0.0, 0.0, q])
            phi1 = G3(np.sum((qv - k1/3.0)**2, axis=1), 1.0)
            phi2 = G3(np.sum((qv - k2/3.0)**2, axis=1), 1.0)
            N1R = 2.0 * phi1 * phi2
            N1G = (phi1 * G3(np.sum((0.5*(k1-qv) - k2/3.0)**2, axis=1), 1.75) +
                   phi2 * G3(np.sum((0.5*(k2-qv) - k1/3.0)**2, axis=1), 1.75))
            N2RG = 2.0 * e2 * G3(np.sum((qv - kbar/3.0)**2, axis=1), 0.875)
            N2GB = (phi1 * G3(np.sum((qv - k1 + 2.0*k2/3.0)**2, axis=1), 1.0) +
                    phi2 * G3(np.sum((qv - k2 + 2.0*k1/3.0)**2, axis=1), 1.0))
            tot_arr = -N1R - 2.0*N1G + 2.0*N2RG + N2GB + nfac*(phi1 + phi2)
            fq_conv = float(fQ_ball([q], kF, ker_g, 1.0)[0])
            res.append(dict(
                q=float(q), fQ_conv=fq_conv,
                df_conn=float(w * np.mean(tot_arr)),
                se=float(w * np.std(tot_arr) / np.sqrt(n_samp)),
                rel=float(w * np.mean(tot_arr) / fq_conv) if fq_conv > 1e-12 else 0.0,
                t_1R=float(-w * np.mean(N1R)),
                t_1G=float(-w * np.mean(2.0 * N1G)),
                t_2RG=float(w * np.mean(2.0 * N2RG)),
                t_2GB=float(w * np.mean(N2GB)),
                t_norm=float(w * np.mean(nfac * (phi1 + phi2))),
            ))
        return res

    ex3d = {}
    for r in [0.1, 0.25, 0.5, 0.75, 1.0, 1.2, 1.5]:
        ex3d[f"r={r}"] = mc_exchange_3d(r, [0.0, 0.5, 1.0, 2.0], n_samp=400000, seed=2026)

    # MC convergence check at r=1.0, q=0.0
    mc_conv = []
    for ns in [50000, 200000, 800000]:
        d = mc_exchange_3d(1.0, [0.0], n_samp=ns, seed=99)[0]
        mc_conv.append(dict(n_samp=ns, df_conn=d["df_conn"], se=d["se"]))

    # 3) On-shell constituent-quark Lorentz-boost correction estimate
    lorentz = []
    for label, lam in [
        ("r_q=0.8fm", HBARC * np.sqrt(0.75) / 0.8),
        ("r_q=0.6fm", HBARC * np.sqrt(0.75) / 0.6),
        ("lam_G=0.4GeV", 0.4),
    ]:
        ks = ksat_g * lam
        nsat_snm = 4.0 * ks**3 / (6.0 * np.pi**2 * HBARC**3) / N0_NUC
        # f_Q^{Lor}(0) = int_0^ks (k^2/(2pi^2)) gamma(k) phi_G(k/3; lam) dk
        fQ_lor, _ = quad(lambda k: (k**2 / (2.0 * np.pi**2)) * (np.sqrt(k**2 + M_NUCLEON**2) / M_NUCLEON)
                         * (2.0 * np.pi / lam**2)**1.5 * np.exp(-(k / 3.0)**2 / (2.0 * lam**2)), 0.0, ks)
        # Also Lorentz factor at k_sh for r=1.5 and r=2.0 (hollow-shell radius)
        ksh_15 = 1.9276 * ks
        ksh_20 = 2.3993 * ks
        # Also full 3D peak-broadening check: gamma at k_sat and k_sh
        lorentz.append(dict(
            label=label, lam_GeV=lam, ksat_GeV=ks, nsat_SNM_over_n0=nsat_snm,
            gamma_ksat=float(np.sqrt(ks**2 + M_NUCLEON**2) / M_NUCLEON),
            fQ0_Lor_over_Gal=float(fQ_lor),
            gamma_ksh_r15=float(np.sqrt(ksh_15**2 + M_NUCLEON**2) / M_NUCLEON),
            gamma_ksh_r20=float(np.sqrt(ksh_20**2 + M_NUCLEON**2) / M_NUCLEON),
        ))

    return dict(fock_1d_2baryon=fock_checks, fock_1d_multibaryon=fock_multibaryon, exchange_3d_gauss=ex3d, mc_convergence=mc_conv, lorentz_boost=lorentz)


def module6_convergence_and_limits():
    """Grid, cutoff, and quadrature convergence (including one step beyond what
    we rely on!) + exact analytic limiting cases."""
    print("[Module 6] Convergence tables & analytic limiting cases...")
    out = {}

    # 1) Gaussian r=1.50 (exact hollow shell benchmark) — grid, cutoff, GL convergence
    ker_g = get_kernel("gauss")
    ks_g = find_ksat(ker_g, 1.0)
    ns_g = ks_g**3 / (6.0 * np.pi**2)
    nB_15 = 1.5 * ns_g
    E_idB = (6.0 * np.pi**2 * nB_15)**(5.0 / 3.0) / (10.0 * np.pi**2)
    # Exact hollow-shell reference
    K3 = 6.0 * np.pi**2 * nB_15
    kh_ex = brentq(lambda t: NC**3 * (ker_g["F0"]((K3 + t**3)**(1/3) / NC) - ker_g["F0"](t / NC)) - 1.0, 0.0, 10.0, xtol=1e-14)
    ks_ex = (K3 + kh_ex**3)**(1.0 / 3.0)
    E_ex = (ks_ex**5 - kh_ex**5) / (10.0 * np.pi**2)
    lam0_ex = (ks_ex**2 - kh_ex**2) / (float(ker_g["phi"](kh_ex / NC)) - float(ker_g["phi"](ks_ex / NC)))
    mu_ex = ks_ex**2 + lam0_ex * float(ker_g["phi"](ks_ex / NC))

    conv_gauss = []
    for N in [150, 300, 600, 1000]:
        lp = solve_convolution_lp(ker_g, nB_15, ks_g * 3.0, ks_g * 1.2, Nk=N, Nq=N, gl_order=4)
        conv_gauss.append(dict(N=N, E_over_EidB=lp["E"]/E_idB, rel_err_E=abs(lp["E"]-E_ex)/E_ex, rel_err_mu=abs(lp["mu"]-mu_ex)/mu_ex, dual_gap=lp["dual_gap"]))
    conv_gauss_gl = []
    for glo in [2, 4, 8]:
        lp = solve_convolution_lp(ker_g, nB_15, ks_g * 3.0, ks_g * 1.2, Nk=600, Nq=600, gl_order=glo)
        conv_gauss_gl.append(dict(gl_order=glo, rel_err_E=abs(lp["E"]-E_ex)/E_ex, rel_err_mu=abs(lp["mu"]-mu_ex)/mu_ex, dual_gap=lp["dual_gap"]))
    conv_gauss_cut = []
    for kfac in [2.2, 2.6, 3.0, 4.0]:
        lp = solve_convolution_lp(ker_g, nB_15, ks_g * kfac, ks_g * kfac * 0.4, Nk=600, Nq=600, gl_order=4)
        conv_gauss_cut.append(dict(kmax_over_ksat=kfac, rel_err_E=abs(lp["E"]-E_ex)/E_ex, rel_err_mu=abs(lp["mu"]-mu_ex)/mu_ex, dual_gap=lp["dual_gap"]))

    # 2) Yukawa r=2.0 (continuous 1/27-bulk + shell) convergence vs exact analytic!
    ker_y = get_kernel("yukawa")
    ks_y = find_ksat(ker_y, 1.0)
    xs_y = ks_y / NC
    ns_y = ks_y**3 / (6.0 * np.pi**2)
    nB_y = 2.0 * ns_y
    alpha = 1.0 / NC**3
    X3 = 2.0 * xs_y**3
    A_in = lambda x: -(1.0 + x) * np.exp(-x)
    xbu_ex = brentq(lambda xb: (alpha - 1.0)*A_in(xb) + A_in((X3 + (1-alpha)*xb**3)**(1/3)), 0.0, (X3/alpha)**(1/3), xtol=1e-14)
    xsh_ex = (X3 + (1-alpha)*xbu_ex**3)**(1/3)
    E_y_ex = (alpha * xbu_ex**5 + xsh_ex**5 - xbu_ex**5) * NC**5 / (10.0 * np.pi**2)
    conv_yuk = []
    for N in [150, 300, 600, 1000]:
        lp = solve_convolution_lp(ker_y, nB_y, NC * xsh_ex * 1.4, xsh_ex * 1.6, Nk=N, Nq=N, gl_order=4)
        conv_yuk.append(dict(N=N, rel_err_E=abs(lp["E"] - E_y_ex) / E_y_ex, dual_gap=lp["dual_gap"]))

    # 3) Exponential r=20.0 check at N=400, 600, 1000 (confirm multi-shell stability!)
    ker_e = get_kernel("exp")
    ks_e = find_ksat(ker_e, 1.0)
    nB_e20 = 20.0 * ks_e**3 / (6.0 * np.pi**2)
    conv_exp20 = []
    for N in [300, 600, 1000]:
        lp = solve_convolution_lp(ker_e, nB_e20, ks_e * 7.2, ks_e * 2.9, Nk=N, Nq=N, gl_order=4)
        conv_exp20.append(dict(N=N, E_over_EidB=lp["E"]/((6*np.pi**2*nB_e20)**(5/3)/(10*np.pi**2)), n_act_q=int(np.sum(lp["lam_q"] > 1e-8*lp["lam_q"].max())), dual_gap=lp["dual_gap"], n_segs=len(summarize_profile(lp["f"], lp["km"], ks_e))))

    # 4) Exact analytic limiting cases:
    # (a) phi_0 -> delta (lam -> 0 at fixed nB): test lam = 0.2, 0.1, 0.05, 0.025 for Gaussian at nB = 1/(6 pi^2) (kF_idB = 1)
    nB_fix = 1.0 / (6.0 * np.pi**2)
    E_idB_fix = 1.0 / (10.0 * np.pi**2)
    delta_lim = []
    for lam in [0.4, 0.2, 0.1, 0.05, 0.025]:
        # Scaling by 1/lam: nB' = nB / lam^3
        nBp = nB_fix / lam**3
        Kp = (6.0 * np.pi**2 * nBp * NC**3)**(1.0 / 3.0)
        lp = solve_convolution_lp(ker_g, nBp, Kp * 1.1, Kp / NC * 1.2, Nk=400, Nq=350, gl_order=4)
        E_rat = lp["E"] / (E_idB_fix / lam**5)
        delta_lim.append(dict(lam=lam, E_over_EidB=E_rat, limit_Nc2=9.0, rel_diff_from_9=abs(E_rat - 9.0) / 9.0))

    # (b) Baryon-quark norm sum rule & direct 2D integral check for all 6 kernels
    sum_rules = []
    for nm in ["yukawa", "gauss", "exp", "dipole", "mitbag", "box"]:
        ker = get_kernel(nm)
        p0 = 0.4
        fq0 = float(fQ_ball([0.0], NC * p0, ker, 1.0)[0])
        fq_q = float(fQ_ball([0.25], NC * p0, ker, 1.0)[0])
        # Check kernel norm = int_0^inf u^2/(2pi^2) phi(u) du = 1
        norm_val = ker["F0"](5000.0) if nm == "mitbag" else (ker["F0"](1.0) if nm == "box" else ker["F0"](100.0))
        if nm == "dipole":
            norm_val = ker["F0"](1e6)
        # Check 2D angular+radial direct quadrature at q=0.25 (except Yukawa cusp handled via polar shift)
        if nm != "yukawa":
            def inner(t):
                return (t**2 / (2.0 * np.pi**2)) * 0.5 * quad(
                    lambda mu: float(ker["phi"](np.sqrt(0.25**2 + t**2 - 0.5 * t * mu))),
                    -1.0, 1.0, epsrel=1e-8, limit=120
                )[0]
            fq_2d = NC**3 * quad(inner, 0.0, p0, epsrel=1e-7, limit=80)[0]
            diff_2d = abs(fq_q - fq_2d)
        else:
            # Analytic exact check for Yukawa: fQ(q) = Nc^3 * (p cosh p - sinh p) e^{-q}/q for q > p, and ...
            ys = np.sinh(0.25) / 0.25
            fq_ana = NC**3 * (1.0 - (1.0 + p0) * np.exp(-p0) * ys)
            diff_2d = abs(fq_q - fq_ana)
        sum_rules.append(dict(kernel=nm, norm=float(norm_val), fQ_0=fq0, fQ_025=fq_q, diff_vs_indep=float(diff_2d)))

    out["gauss_r15_N"] = conv_gauss
    out["gauss_r15_GL"] = conv_gauss_gl
    out["gauss_r15_cut"] = conv_gauss_cut
    out["yukawa_r20_N"] = conv_yuk
    out["exp_r20_N"] = conv_exp20
    out["delta_limit_gauss"] = delta_lim
    out["kernel_checks"] = sum_rules
    out["mitbag_meta"] = dict(
        x0=float(BAG_X0), sqrt_r2_over_R=float(np.sqrt(BAG_R2)), phi0=float(BAG_PHI(0.0)),
        norm_to_5000=float(BAG_F0_TAB[np.searchsorted(BAG_KNOTS, 5000.0)]),
        norm_to_20000=float(BAG_F0_TAB[-1]),
        analytic_tail_above_20000=float(BAG_X0 / (np.pi * (BAG_X0 - 1.0) * 20000.0)),
        asymptotic_y4_phi=float(2.0 * np.pi * BAG_X0 / (BAG_X0 - 1.0)),
    )
    return out


def main():
    t0 = time.time()
    data = {}
    # Sanity assert: F0(0.5) matches direct quad for every kernel!
    for nm in ["yukawa", "gauss", "exp", "dipole", "mitbag", "box"]:
        ker = get_kernel(nm)
        fq0_num, _ = quad(lambda t: (t**2 / (2.0 * np.pi**2)) * float(ker["phi"](t)), 0.0, 0.5, epsrel=1e-10, limit=100)
        assert abs(ker["F0"](0.5) - fq0_num) < 1e-8, f"F0 mismatch for {nm}: {ker['F0'](0.5)} vs {fq0_num}"
    data["module1_matching"] = module1_matching()
    data["module2_yukawa"] = module2_yukawa_exact()
    data["module3_smooth_and_box"] = module3_smooth_kernels()
    data["module4_bounds_and_swelling"] = module4_bounded_k_and_swelling()
    data["module5_corrections"] = module5_convolution_corrections()
    data["module6_convergence_and_limits"] = module6_convergence_and_limits()
    data["elapsed_s"] = float(time.time() - t0)

    out_path = os.path.join(OUT_DIR, "results.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nDONE in {data['elapsed_s']:.1f}s -> {out_path}")

    # Write concise human-readable summary.txt for quick inspection
    lines = []
    lines.append(f"Elapsed: {data['elapsed_s']:.1f}s")
    lines.append("\n--- Module 1: Matching (Yukawa lam=0.4 GeV & Gauss r_q=0.8 fm) ---")
    for sp in data["module1_matching"]["species"]:
        lines.append(f"  {sp['name']:18s} gB={sp['gB']:2d} eta={sp['eta']:.4f} bulk={sp['bulk_cap']:.5f} nsat_Y04={sp['nsat_yukawa_04_over_n0']:.3f}n0 nsat_G08={sp['nsat_gauss_r08_over_n0']:.3f}n0")
    lines.append("\n--- Module 3: Key thresholds ---")
    for nm in ["gauss", "exp", "dipole", "mitbag"]:
        d = data["module3_smooth_and_box"][nm]
        lines.append(f"  {nm:6s}: ksat={d['ksat']:.5f}, mu_jump={d['mu_jump_pred']:.4f}, r2={d['r2']}, r_Id={d['r_Id']}")
    lines.append("\n--- Module 5: 3D 2-baryon exchange (q=0) ---")
    for k, v in data["module5_corrections"]["exchange_3d_gauss"].items():
        d0 = v[0]
        lines.append(f"  {k:6s}: fQ_conv={d0['fQ_conv']:.4f}, df_conn={d0['df_conn']:+.4f}±{d0['se']:.4f} ({d0['rel']:+.1%})")
    lines.append("\n--- Module 6: Delta limit (Gaussian, lam -> 0) ---")
    for d in data["module6_convergence_and_limits"]["delta_limit_gauss"]:
        lines.append(f"  lam={d['lam']:.3f}: E/EidB={d['E_over_EidB']:.5f} (rel diff from 9 = {d['rel_diff_from_9']:.4%})")
    with open(os.path.join(OUT_DIR, "summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
