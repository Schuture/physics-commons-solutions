#!/usr/bin/env python3
"""
Rigorous analytical-certificate and numerical verification suite for PC-004715:
Continuous visible-band (400-700 nm) space compression (R >= 10, NA = 0.3)
in a passive flat dielectric spaceplate in air.

Self-contained: reads only materials_data.json in the same directory.
Outputs: theorems_and_bounds_results.json + printed verification tables.
"""
import json
import math
import os
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
MAT_DATA = json.load(open(os.path.join(HERE, "materials_data.json")))

WL_MIN = 0.40  # um
WL_MAX = 0.70  # um
K1 = 2.0 * math.pi / WL_MAX  # um^-1 (700 nm)
K2 = 2.0 * math.pi / WL_MIN  # um^-1 (400 nm)
NA_BENCH = 0.3
R_TARGET = 10.0


# ---------------------------------------------------------------------------
# Material dispersion evaluation (verified CC0 RefractiveIndex.INFO entries)
# ---------------------------------------------------------------------------
def eval_n(name, wl_um):
    wl = np.asarray(wl_um, dtype=np.float64)
    if name in MAT_DATA["formula_materials"]:
        m = MAT_DATA["formula_materials"][name]
        t = m["type"]
        if t == "const":
            return np.full_like(wl, float(m["n"]))
        c = m["c"]
        l2 = wl**2
        if t == "formula1":
            s = c[0]
            for i in range(1, len(c), 2):
                s = s + c[i] * l2 / (l2 - c[i + 1] ** 2)
            return np.sqrt(1.0 + s)
        elif t == "formula2":
            s = c[0]
            for i in range(1, len(c), 2):
                s = s + c[i] * l2 / (l2 - c[i + 1])
            return np.sqrt(1.0 + s)
        elif t == "formula4":
            s = c[0] + c[1] * wl ** c[2] / (l2 - c[3] ** c[4])
            if len(c) > 5:
                s = s + c[5] * wl ** c[6] / (l2 - c[7] ** c[8])
            for i in range(9, len(c), 2):
                s = s + c[i] * wl ** c[i + 1]
            return np.sqrt(s)
        elif t == "formula5":
            s = c[0]
            for i in range(1, len(c), 2):
                s = s + c[i] * wl ** c[i + 1]
            return s
        else:
            raise ValueError(f"Unknown formula type {t}")
    elif name in MAT_DATA["tabulated_materials"]:
        arr = np.array(MAT_DATA["tabulated_materials"][name]["data_w_n_k"], dtype=np.float64)
        return np.interp(wl, arr[:, 0], arr[:, 1])
    else:
        raise KeyError(name)


def eval_k(name, wl_um):
    wl = np.asarray(wl_um, dtype=np.float64)
    if name in MAT_DATA["tabulated_materials"]:
        arr = np.array(MAT_DATA["tabulated_materials"][name]["data_w_n_k"], dtype=np.float64)
        return np.interp(wl, arr[:, 0], arr[:, 2])
    return np.zeros_like(wl)


def delta_n(n):
    """Exact Prufer boundary offset arcsin((n-1)/(n+1)) for n >= 1."""
    return math.asin((n - 1.0) / (n + 1.0))


# ---------------------------------------------------------------------------
# Exact 1D TMM for lossless uniaxial layers (z-axis optic axis)
# ---------------------------------------------------------------------------
def tmm_1d(layers, k0, kpar, pol="TE"):
    """
    layers: list of (d, eps_par, eps_z)
    Returns (r, rp, t) for scalar or 1D-array k0, kpar (same shape).
    Exact ODE:
      TE: psi'' + (k0^2 eps_par - kpar^2) psi = 0
      TM: ((1/eps_par) psi')' + (k0^2 - kpar^2/eps_z) psi = 0
    """
    k0a = np.asarray(k0, dtype=np.float64)
    kpa = np.asarray(kpar, dtype=np.float64)
    kz0 = np.sqrt(k0a**2 - kpa**2)
    M00 = np.ones_like(k0a, dtype=np.complex128)
    M01 = np.zeros_like(M00)
    M10 = np.zeros_like(M00)
    M11 = np.ones_like(M00)
    for d, ep, ez in layers:
        p = 1.0 if pol == "TE" else 1.0 / ep
        q = (k0a**2 * ep - kpa**2) if pol == "TE" else (k0a**2 - kpa**2 / ez)
        kp = np.sqrt(q / p + 0j)
        arg = kp * d
        c = np.cos(arg)
        s = np.sin(arg)
        sk = np.where(np.abs(kp) < 1e-12, d, s / kp)
        a00, a01, a10, a11 = c, sk / p, -p * kp * s, c
        n00 = a00 * M00 + a01 * M10
        n01 = a00 * M01 + a01 * M11
        n10 = a10 * M00 + a11 * M10
        n11 = a10 * M01 + a11 * M11
        M00, M01, M10, M11 = n00, n01, n10, n11
    denom = 0.5 * ((M00 + M11) - 1j * (kz0 * M01 - M10 / kz0))
    t = 1.0 / denom
    r = 0.5 * ((M11 - M00) - 1j * (kz0 * M01 + M10 / kz0)) / denom
    rp = 0.5 * ((M00 - M11) - 1j * (kz0 * M01 + M10 / kz0)) / denom
    return r, rp, t


def verify_wigner_smith_and_theorems(seed=2026):
    """Verify exact dispersive uniaxial Wigner-Smith identities, Theorems 1-3."""
    rng = np.random.default_rng(seed)
    xi, wi = np.polynomial.legendre.leggauss(64)

    def ws_bulk(layers, dep_dk0, dez_dk0, k0, kpar, pol):
        r, rp, t = tmm_1d(layers, k0, kpar, pol)
        kz0 = math.sqrt(k0**2 - kpar**2)
        v1 = np.array([1.0 + r, 1j * kz0 * (1.0 - r)], dtype=np.complex128)
        v2 = np.array([t, -1j * kz0 * t], dtype=np.complex128)
        rhs_k0 = 0.0
        rhs_kp = 0.0
        for (d, ep, ez), dep, dez in zip(layers, dep_dk0, dez_dk0):
            p = 1.0 if pol == "TE" else 1.0 / ep
            q = (k0**2 * ep - kpar**2) if pol == "TE" else (k0**2 - kpar**2 / ez)
            kp = np.sqrt(q / p + 0j)
            z = 0.5 * d * (xi + 1.0)
            def layer_ints(v):
                a = v[0]
                b = v[1] * d if abs(kp) < 1e-12 else v[1] / (p * kp)
                if abs(kp) < 1e-12:
                    psi = a + b * (z / d)
                    psip = np.full_like(z, b / d, dtype=np.complex128)
                else:
                    psi = a * np.cos(kp * z) + b * np.sin(kp * z)
                    psip = -a * kp * np.sin(kp * z) + b * kp * np.cos(kp * z)
                return (
                    float(0.5 * d * np.sum(wi * np.abs(psi) ** 2)),
                    float(0.5 * d * np.sum(wi * np.abs(psip) ** 2)),
                )
            i1, ip1 = layer_ints(v1)
            i2, ip2 = layer_ints(v2)
            s = i1 + i2
            sp = ip1 + ip2
            if pol == "TE":
                rhs_k0 += (2.0 * k0 * ep + k0**2 * dep) * s
                rhs_kp += -2.0 * kpar * s
            else:
                rhs_k0 += (2.0 * k0 + (kpar**2 / ez**2) * dez) * s + (dep / ep**2) * sp
                rhs_kp += (-2.0 * kpar / ez) * s
            c = np.cos(kp * d)
            sn = np.sin(kp * d)
            sk = d if abs(kp) < 1e-12 else sn / kp
            Ml = np.array([[c, sk / p], [-p * kp * sn, c]], dtype=np.complex128)
            v1 = Ml @ v1
            v2 = Ml @ v2
        return r, rp, t, kz0, rhs_k0 / (4.0 * kz0), rhs_kp / (4.0 * kz0)

    # 1) Exact dispersive uniaxial Wigner-Smith check on 100 random stacks (TE + TM)
    max_ws_err_k0 = 0.0
    max_ws_err_kp = 0.0
    max_unitarity_err = 0.0
    min_ratio_margin = 1e9
    dk = 1e-6
    for trial in range(100):
        nl = int(rng.integers(3, 25))
        ds = rng.uniform(0.02, 0.25, nl)
        ep0 = rng.uniform(1.0, 6.5, nl)
        ez0 = rng.uniform(1.0, 6.5, nl)
        if trial < 20:  # include air gaps and high contrast
            ep0 = np.where(np.arange(nl) % 2 == 0, 6.8, 1.0)
            ez0 = ep0.copy()
        cp = np.where(ep0 > 1.05, rng.uniform(0.0, 0.02, nl), 0.0)
        cz = np.where(ez0 > 1.05, rng.uniform(0.0, 0.02, nl), 0.0)
        def mk(k):
            return [(float(d), float(e1 + c1 * k**2), float(e2 + c2 * k**2))
                    for d, e1, e2, c1, c2 in zip(ds, ep0, ez0, cp, cz)]
        k0 = float(rng.uniform(K1, K2))
        sinth = float(rng.uniform(0.05, 0.5))
        kpar = sinth * k0
        layers = mk(k0)
        dep = [2.0 * c1 * k0 for c1 in cp]
        dez = [2.0 * c2 * k0 for c2 in cz]
        nmin2 = min(min(ep for _, ep, _ in layers), min(ez for _, _, ez in layers))
        for pol in ("TE", "TM"):
            r, rp, t, kz0, rhs0, rhsp = ws_bulk(layers, dep, dez, k0, kpar, pol)
            max_unitarity_err = max(max_unitarity_err, abs(abs(r) ** 2 + abs(t) ** 2 - 1.0))
            _, _, tp = tmm_1d(mk(k0 + dk), k0 + dk, kpar, pol)
            _, _, tm = tmm_1d(mk(k0 - dk), k0 - dk, kpar, pol)
            dphi0 = float(np.angle(tp / tm)) / (2.0 * dk)
            _, _, tp = tmm_1d(layers, k0, kpar + dk, pol)
            _, _, tm = tmm_1d(layers, k0, kpar - dk, pol)
            dphip = float(np.angle(tp / tm)) / (2.0 * dk)
            lhs0 = dphi0 + (k0 / (2.0 * kz0**2)) * float(np.imag(r + rp))
            lhsp = dphip - (kpar / (2.0 * kz0**2)) * float(np.imag(r + rp))
            if abs(t) ** 2 > 1e-2:  # avoid ill-conditioned TMM propagation deep in stopband
                max_ws_err_k0 = max(max_ws_err_k0, abs(lhs0 - rhs0))
                max_ws_err_kp = max(max_ws_err_kp, abs(lhsp - rhsp))
            # Check exact ratio >= nmin2 * k0 / kpar
            ratio = rhs0 / (-rhsp)
            min_ratio_margin = min(min_ratio_margin, ratio - nmin2 * k0 / kpar)

    # 2) Theorem 1 (hyperbola monotonicity, air n_min=1) and Theorem 2 (n_min>1 with boundary bound)
    #    Test 600 stacks: random, Bragg, single-FP, coupled-FP, CROW, uniaxial, dispersive a-TiO2/SiO2
    th1_min_deriv = 1e9
    th2_min_margin = 1e9
    th3_max_hi_viol = -1e9
    th3_max_lo_viol = -1e9
    th3_sandwich_viol = -1e9
    k0s_full = np.linspace(0.01, 22.0, 2200)
    wl_vis = np.linspace(WL_MIN, WL_MAX, 301)
    k0_vis = 2.0 * np.pi / wl_vis[::-1]

    for trial in range(300):
        nl = int(rng.integers(3, 51))
        if trial < 50:  # Bragg / FP / coupled FP (quarter wave at 550 nm)
            nH = float(rng.uniform(2.3, 3.4))
            nL = float(rng.uniform(1.0, 1.5))
            ns = np.array([nH if i % 2 == 0 else nL for i in range(nl)])
            ds = 0.55 / (4.0 * ns)
            if trial < 20:
                ds[nl // 2] *= 2.0
            elif trial < 35:
                for idx in range(nl // 4, nl, max(4, nl // 3)):
                    ds[idx] *= 2.0
            ep = ns**2
            ez = ep.copy()
        elif trial < 100:  # subwavelength nanolayers
            nH, nL = 2.66, 1.0
            ns = np.array([nH if i % 2 == 0 else nL for i in range(nl)])
            ds = rng.uniform(0.002, 0.025, nl)
            ep = ns**2
            ez = ep.copy()
        elif trial < 150:  # uniaxial rutile-like (optic axis || z)
            ds = rng.uniform(0.02, 0.25, nl)
            ep = rng.choice([1.0, 2.55**2], size=nl)
            ez = np.where(ep > 1.5, 2.83**2, 1.0)
            nH, nL = 2.83, 1.0
        else:  # general random
            ds = rng.uniform(0.01, 0.25, nl)
            nL = float(rng.uniform(1.0, 1.5))
            nH = float(rng.uniform(2.0, 3.4))
            ns = rng.uniform(nL, nH, nl)
            ep = ns**2
            ez = ep.copy()
        L = float(np.sum(ds))
        layers_static = [(float(d), float(e1), float(e2)) for d, e1, e2 in zip(ds, ep, ez)]

        # Theorem 1: exact dphi/ds >= 0 along k0^2 - kpar^2 = kz0^2 (use finite-diff to avoid wrap aliasing)
        kz0_t = float(rng.uniform(K1 * math.sqrt(0.91), K2))
        s_t = float(rng.uniform(0.02, 0.5))
        k0_t = kz0_t / math.sqrt(1.0 - s_t**2)
        kp_t = k0_t * s_t
        h = 1e-6
        k0p = math.sqrt(kz0_t**2 + (kp_t + h) ** 2)
        k0m = math.sqrt(kz0_t**2 + (kp_t - h) ** 2)
        for pol in ("TE", "TM"):
            _, _, tp = tmm_1d(layers_static, k0p, kp_t + h, pol)
            _, _, tm = tmm_1d(layers_static, k0m, kp_t - h, pol)
            deriv = float(np.angle(tp / tm)) / (2.0 * h)
            th1_min_deriv = min(th1_min_deriv, deriv)

        # Theorem 2: n_min > 1 curve derivative check
        nmin = math.sqrt(float(min(np.min(ep), np.min(ez))))
        if nmin > 1.01:
            k0p2 = math.sqrt(k0_t**2 + ((kp_t + h) ** 2 - kp_t**2) / nmin**2)
            k0m2 = math.sqrt(k0_t**2 + ((kp_t - h) ** 2 - kp_t**2) / nmin**2)
            for pol in ("TE", "TM"):
                r, rp, _ = tmm_1d(layers_static, k0_t, kp_t, pol)
                _, _, tp = tmm_1d(layers_static, k0p2, kp_t + h, pol)
                _, _, tm = tmm_1d(layers_static, k0m2, kp_t - h, pol)
                deriv2 = float(np.angle(tp / tm)) / (k0p2 - k0m2)
                # exact lower bound: k0*(nmin^2-1)*Im(r+rp)/(2 kz0^2)
                bound_exact = k0_t * (nmin**2 - 1.0) * float(np.imag(r + rp)) / (2.0 * kz0_t**2)
                th2_min_margin = min(th2_min_margin, deriv2 - bound_exact)

        # Theorem 3: exact normal-incidence Sturm-Prufer phase sandwich
        if trial < 120:
            _, _, t_arr = tmm_1d(layers_static, k0s_full, np.zeros_like(k0s_full), "TE")
            phi = np.unwrap(np.angle(t_arr))
            phi -= round(phi[0] / (2.0 * math.pi)) * 2.0 * math.pi
            nH_p = math.sqrt(float(np.max(ep)))
            nL_p = math.sqrt(float(np.min(ep)))
            hi = nH_p * k0s_full * L + delta_n(nH_p)
            lo = nL_p * k0s_full * L - delta_n(nL_p)
            th3_max_hi_viol = max(th3_max_hi_viol, float(np.max(phi - hi)))
            th3_max_lo_viol = max(th3_max_lo_viol, float(np.max(lo - phi)))

            # Exact point-by-point Prufer check at 20 frequencies
            for k0_c in np.linspace(0.5, 16.0, 20):
                th_f = 0.0
                th_g = -0.5 * math.pi
                for d, e1, _ in layers_static:
                    nc = math.sqrt(e1)
                    kp_c = k0_c * nc
                    def step(th):
                        s0 = math.sin(th)
                        c0 = math.cos(th)
                        # Exact branch-preserving angle advance:
                        # y_new = c0 cos(kp d) + (s0/nc) sin(kp d)
                        # -y'_new/k0 = c0 nc sin(kp d) - s0 cos(kp d) -> Wait:
                        # y = rho cos th, y'/k0 = -rho sin th
                        # => y(d) = cos(kp d)*cos th - (sin(kp d)/nc)*sin th
                        # => -y'(d)/k0 = nc*sin(kp d)*cos th + cos(kp d)*sin th
                        # For small step, exact formula using phase of (y(d) - i y'(d)/k0):
                        # Split kp*d into steps <= 0.2 rad for unambiguous unwrap!
                        nseg = max(1, int(math.ceil(kp_c * d / 0.2)))
                        dd = kp_c * d / nseg
                        th_cur = th
                        for _ in range(nseg):
                            cs, sn = math.cos(dd), math.sin(dd)
                            re = cs * math.cos(th_cur) - (sn / nc) * math.sin(th_cur)
                            im = nc * sn * math.cos(th_cur) + cs * math.sin(th_cur)
                            dth = math.atan2(
                                im * math.cos(th_cur) - re * math.sin(th_cur),
                                re * math.cos(th_cur) + im * math.sin(th_cur),
                            )
                            th_cur += dth
                        return th_cur
                    th_f = step(th_f)
                    th_g = step(th_g)
                idx = int(np.argmin(np.abs(k0s_full - k0_c)))
                # exact check with tmm at k0_c
                _, _, t_c = tmm_1d(layers_static, np.array([k0_c]), np.array([0.0]), "TE")
                # align phi_c with branch closest to 0.5*(th_f + th_g + pi/2)
                phi_c = float(np.angle(t_c[0]))
                ref = 0.5 * (th_f + th_g + 0.5 * math.pi)
                phi_c += round((ref - phi_c) / (2.0 * math.pi)) * 2.0 * math.pi
                lo_s = min(th_f, th_g + 0.5 * math.pi)
                hi_s = max(th_f, th_g + 0.5 * math.pi)
                th3_sandwich_viol = max(th3_sandwich_viol, lo_s - phi_c, phi_c - hi_s)

    # 3) Also test Theorem 1 & 2 on a real dispersive a-TiO2/SiO2 21-layer Bragg stack!
    ds_disp = np.array([0.55 / (4 * (2.45 if i % 2 == 0 else 1.46)) for i in range(21)])
    def layers_disp(k0):
        wl = 2.0 * math.pi / k0
        nH = float(eval_n("a_TiO2_Jolivet", wl))
        nL = float(eval_n("SiO2", wl))
        return [(float(d), float(nH**2 if i % 2 == 0 else nL**2), float(nH**2 if i % 2 == 0 else nL**2))
                for i, d in enumerate(ds_disp)]
    disp_th1_min = 1e9
    disp_th2_min = 1e9
    for k0_c in np.linspace(K1 + 0.3, K2 - 0.1, 30):
        for s_c in (0.1, 0.2, 0.3):
            kp_c = k0_c * s_c
            kz0_c = k0_c * math.sqrt(1.0 - s_c**2)
            wl_c = 2.0 * math.pi / k0_c
            nmin = float(eval_n("SiO2", wl_c))
            h = 1e-5
            k0p1 = math.sqrt(kz0_c**2 + (kp_c + h) ** 2)
            k0m1 = math.sqrt(kz0_c**2 + (kp_c - h) ** 2)
            k0p2 = math.sqrt(k0_c**2 + ((kp_c + h) ** 2 - kp_c**2) / nmin**2)
            k0m2 = math.sqrt(k0_c**2 + ((kp_c - h) ** 2 - kp_c**2) / nmin**2)
            for pol in ("TE", "TM"):
                _, _, tp = tmm_1d(layers_disp(k0p1), k0p1, kp_c + h, pol)
                _, _, tm = tmm_1d(layers_disp(k0m1), k0m1, kp_c - h, pol)
                disp_th1_min = min(disp_th1_min, float(np.angle(tp / tm)) / (2.0 * h))
                r, rp, _ = tmm_1d(layers_disp(k0_c), k0_c, kp_c, pol)
                _, _, tp2 = tmm_1d(layers_disp(k0p2), k0p2, kp_c + h, pol)
                _, _, tm2 = tmm_1d(layers_disp(k0m2), k0m2, kp_c - h, pol)
                d2 = float(np.angle(tp2 / tm2)) / (k0p2 - k0m2)
                b2 = k0_c * (nmin**2 - 1.0) * float(np.imag(r + rp)) / (2.0 * kz0_c**2)
                disp_th2_min = min(disp_th2_min, d2 - b2)

    return {
        "wigner_smith_max_err_k0": max_ws_err_k0,
        "wigner_smith_max_err_kp": max_ws_err_kp,
        "max_unitarity_err": max_unitarity_err,
        "ws_min_ratio_margin_above_nmin2_cot": min_ratio_margin,
        "theorem1_min_dphi_dkpar_hyperbola": th1_min_deriv,
        "theorem2_min_margin_above_boundary_bound": th2_min_margin,
        "theorem3_max_phi_minus_hi": th3_max_hi_viol,
        "theorem3_max_lo_minus_phi": th3_max_lo_viol,
        "theorem3_prufer_sandwich_max_viol": th3_sandwich_viol,
        "dispersive_aTiO2_SiO2_th1_min_deriv": disp_th1_min,
        "dispersive_aTiO2_SiO2_th2_min_margin": disp_th2_min,
    }


# ---------------------------------------------------------------------------
# Characteristic curve solver for dispersive n_min(k0)
# dk_par^2 / dk_0 = 2 n_min(k0)^2 k0
# ---------------------------------------------------------------------------
def integrate_char_k0_start(k_end, s_end, mat_low):
    """Integrate backward along n_min(k)^2 k dk = kpar dkpar from (k_end, s_end*k_end) to kpar=0."""
    target_int = 0.5 * (s_end * k_end) ** 2
    if mat_low == "Air":
        return k_end * math.sqrt(1.0 - s_end**2)
    # 100-pt Gauss-Legendre bisection
    xi, wi = np.polynomial.legendre.leggauss(64)
    def integral(ka):
        u = 0.5 * (k_end - ka) * (xi + 1.0) + ka
        wl = 2.0 * np.pi / u
        n = eval_n(mat_low, wl)
        return float(0.5 * (k_end - ka) * np.sum(wi * (n**2) * u))
    lo, hi = 0.5 * k_end, k_end
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if integral(mid) > target_int:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def boundary_integral_bound(ka, kb, s_max, mat_low, T_min):
    """Upper bound on integral_ka^kb k*(n_min(k)^2 - 1)*sqrt(1 - T_min) / (k^2 (1 - s_max^2)) dk."""
    if mat_low == "Air":
        return 0.0
    r_max = math.sqrt(max(0.0, 1.0 - T_min))
    xi, wi = np.polynomial.legendre.leggauss(64)
    u = 0.5 * (kb - ka) * (xi + 1.0) + ka
    n = eval_n(mat_low, 2.0 * np.pi / u)
    integrand = (n**2 - 1.0) * r_max / (u * (1.0 - s_max**2))
    return float(0.5 * (kb - ka) * np.sum(wi * integrand))


def compute_R_max_asymptotic(mat_low, mat_high, NA=NA_BENCH):
    """
    Exact asymptotic (L -> infinity) upper bound R_max from Theorems 1/2 + 3.
    Also computes Shastri et al. (2022) Eq. (3) loose (vgx->c) and heuristic (vgx=c*sin(alpha_m)) bounds.
    """
    nH_400 = float(eval_n(mat_high, WL_MIN))
    nL_700 = float(eval_n(mat_low, WL_MAX))
    nL_400 = float(eval_n(mat_low, WL_MIN))
    nH_700 = float(eval_n(mat_high, WL_MAX))
    # Gamma factor from chaining characteristic hops across [K1, K2]
    # Exact infinitesimal ratio at k0 is gamma(k0) = (1 - sqrt(1 - NA^2)) / (1 - k_start(k0)/k0)
    # Using exact finite-hop chain from K2 backward to K1:
    hops = [K2]
    while hops[-1] > K1:
        k_prev = integrate_char_k0_start(hops[-1], NA, mat_low)
        if k_prev <= K1:
            hops.append(K1)
            break
        hops.append(k_prev)
    hops = hops[::-1]
    # Exact s_first for partial first hop [K1, hops[1]]
    xi, wi = np.polynomial.legendre.leggauss(64)
    def char_s_end(ka, kb):
        u = 0.5 * (kb - ka) * (xi + 1.0) + ka
        n = eval_n(mat_low, 2.0 * np.pi / u)
        kpar2 = float(0.5 * (kb - ka) * np.sum(wi * 2.0 * (n**2) * u))
        return math.sqrt(kpar2) / kb
    s_hops = [char_s_end(hops[i], hops[i + 1]) for i in range(len(hops) - 1)]
    # Summed required phase coefficient (divided by R*L):
    req_coeff = sum(hops[i + 1] * (1.0 - math.sqrt(1.0 - s_hops[i] ** 2)) for i in range(len(s_hops)))
    # Upper bound on phi_0(K2) - phi_0(K1) divided by L:
    sturm_coeff = nH_400 * K2 - nL_700 * K1
    R_max_exact = sturm_coeff / req_coeff

    # Simple closed-form bound (using constant nL_700 over [K1, K2]):
    # (nH_400*WL_MAX - nL_700*WL_MIN)/(WL_MAX - WL_MIN) * gamma_inf
    gamma_simple = (1.0 - math.sqrt(1.0 - NA**2 / nL_700**2)) / (1.0 - math.sqrt(1.0 - NA**2))
    R_max_simple = ((nH_400 * WL_MAX - nL_700 * WL_MIN) / (WL_MAX - WL_MIN)) * gamma_simple

    # Shastri et al. (2022) Eq. (3) comparison for [400, 700] nm:
    # df/fc = 2*(700-400)/(700+400) = 6/11
    df_fc = 2.0 * (WL_MAX - WL_MIN) / (WL_MAX + WL_MIN)
    # eta_max in Shastri (2022) with background air (n_b=1): (eps_max - eps_min)/1
    eps_max = max(nH_400, nH_700) ** 2
    eps_min = min(nL_400, nL_700) ** 2
    eta_max = eps_max - eps_min
    R_shastri_loose = (1.0 + eta_max / (2.0 * math.sqrt(3.0) * df_fc)) / NA
    R_shastri_heur = 1.0 + eta_max / (2.0 * math.sqrt(3.0) * df_fc)

    # Normal-dispersion check over [400, 700] nm:
    wl_chk = np.linspace(WL_MIN, WL_MAX, 301)
    dn_H = np.diff(eval_n(mat_high, wl_chk))
    dn_L = np.diff(eval_n(mat_low, wl_chk))
    normal_disp = bool(np.all(dn_H <= 1e-12) and np.all(dn_L <= 1e-12))

    # Max extinction k in [400, 700] nm
    k_ext_H = float(np.max(eval_k(mat_high, wl_chk)))
    k_ext_L = float(np.max(eval_k(mat_low, wl_chk)))

    return {
        "mat_low": mat_low,
        "mat_high": mat_high,
        "nL_700": round(nL_700, 4),
        "nL_400": round(nL_400, 4),
        "nH_700": round(nH_700, 4),
        "nH_400": round(nH_400, 4),
        "eta_max": round(eta_max, 4),
        "normal_dispersion": normal_disp,
        "max_k_high": k_ext_H,
        "max_k_low": k_ext_L,
        "n_hops": len(s_hops),
        "R_max_exact_chain": round(R_max_exact, 4),
        "R_max_simple_closed": round(R_max_simple, 4),
        "R_shastri2022_loose_vgx_c": round(R_shastri_loose, 4),
        "R_shastri2022_heuristic_vgx_csin": round(R_shastri_heur, 4),
    }


def L_max_multihop(mat_low, mat_high, R=R_TARGET, NA=NA_BENCH, dphi=math.pi / 2, T_min=0.5, anchored=True):
    """Exact finite-L upper bound from Theorem 1/2 + Theorem 3 multi-hop chain."""
    hops = [K2]
    while hops[-1] > K1:
        k_prev = integrate_char_k0_start(hops[-1], NA, mat_low)
        if k_prev <= K1:
            hops.append(K1)
            break
        hops.append(k_prev)
    hops = hops[::-1]
    xi, wi = np.polynomial.legendre.leggauss(64)
    def char_s_end(ka, kb):
        u = 0.5 * (kb - ka) * (xi + 1.0) + ka
        n = eval_n(mat_low, 2.0 * np.pi / u)
        kpar2 = float(0.5 * (kb - ka) * np.sum(wi * 2.0 * (n**2) * u))
        return math.sqrt(kpar2) / kb
    s_hops = [char_s_end(hops[i], hops[i + 1]) for i in range(len(hops) - 1)]
    req_coeff = sum(hops[i + 1] * (1.0 - math.sqrt(1.0 - s_hops[i] ** 2)) for i in range(len(s_hops)))
    nH_400 = float(eval_n(mat_high, WL_MIN))
    nL_700 = float(eval_n(mat_low, WL_MAX))
    sturm_coeff = nH_400 * K2 - nL_700 * K1
    if R * req_coeff <= sturm_coeff:
        return math.inf, len(s_hops), 0.0, 0.0
    m = len(s_hops)
    tol_term = (1.0 if anchored else 2.0) * m * dphi
    b_term = boundary_integral_bound(K1, K2, NA, mat_low, T_min)
    sturm_const = delta_n(nH_400) + delta_n(nL_700)
    L_max = (tol_term + b_term + sturm_const) / (R * req_coeff - sturm_coeff)
    return L_max, m, tol_term, b_term + sturm_const


def L_max_lp(mat_low, mat_high, R=R_TARGET, NA=NA_BENCH, dphi=math.pi / 2, T_min=0.5, anchored=True, Nk=120):
    """
    Cross-check and tighten finite-L bound via exact 1D LP over phi_0(k) on [K1, K2]
    incorporating ALL characteristic pairs (ka, 0) -> (kb, s*kb) for kb in [K1, K2], s in (0, NA],
    plus Theorem 3 bounds on phi_0(k) at ALL k in [K1, K2]!
    (Wait: also check full 1D phase monotonicity dphi_0/dk >= -r_max/(2k) at k in [K1, K2]!)
    """
    ks = np.linspace(K1, K2, Nk)
    wls = 2.0 * np.pi / ks
    nH = eval_n(mat_high, wls)
    nL = eval_n(mat_low, wls)
    r_max = math.sqrt(max(0.0, 1.0 - T_min))
    # Build constraints A_ub @ x <= b_ub where x = [phi_0(k_0..k_{Nk-1})] (and if not anchored, phi_off_0..Nk-1)
    # Wait: if anchored, x_i = phi_0(k_i), error e(k, s) in [-dphi, dphi], e(k, 0)=0.
    # For any pair (i, j) with j > i and k_i >= integrate_char_k0_start(k_j, NA, mat_low):
    #   phi_0(k_j) + RL*k_j*(sqrt(1-s^2)-1) + dphi - phi_0(k_i) >= -B(k_i, k_j, s)
    #   => phi_0(k_i) - phi_0(k_j) <= RL*k_j*(sqrt(1-s^2)-1) + dphi + B(k_i, k_j, s)
    # Exact characteristic s(k_i, k_j):
    xi, wi = np.polynomial.legendre.leggauss(32)
    def char_s_sq(i, j):
        ka, kb = ks[i], ks[j]
        u = 0.5 * (kb - ka) * (xi + 1.0) + ka
        n = eval_n(mat_low, 2.0 * np.pi / u)
        kpar2 = float(0.5 * (kb - ka) * np.sum(wi * 2.0 * (n**2) * u))
        return kpar2 / (kb**2)

    pairs = []
    for j in range(1, Nk):
        for i in range(j - 1, -1, -1):
            s2 = char_s_sq(i, j)
            if s2 <= NA**2 + 1e-12:
                s = math.sqrt(min(s2, NA**2))
                b = boundary_integral_bound(ks[i], ks[j], s, mat_low, T_min)
                # also include direct normal-incidence monotonicity if i == j-1
                pairs.append((i, j, 1.0 - math.sqrt(1.0 - s**2), b))
            else:
                break
    # Note: for pairs (i, j) with anchored=False, phi_off(k_i) - phi_off(k_j) <= -R*L*k_j*(1-sqrt(1-s^2)) + 2*dphi + b
    # and |phi_0(k_i) - phi_off(k_i)| <= dphi!
    tol_factor = 1.0 if anchored else 2.0
    n_vars = Nk if anchored else 2 * Nk
    # Precompute rows for pairs
    row_i = np.array([p[0] for p in pairs], dtype=int)
    row_j = np.array([p[1] for p in pairs], dtype=int)
    drop_fac = np.array([p[2] * ks[p[1]] for p in pairs], dtype=np.float64)
    b_fac = np.array([p[3] for p in pairs], dtype=np.float64)

    from scipy.sparse import lil_matrix
    # Static constraint matrix
    extra = 2 * Nk if not anchored else 0
    # Add normal-incidence Wigner-Smith lower bound: phi_0(i) - phi_0(i+1) <= r_max * ln(k_{i+1}/k_i)
    n_mono = Nk - 1
    A = lil_matrix((len(pairs) + n_mono + extra, n_vars))
    b_base = np.zeros(len(pairs) + n_mono + extra)
    for idx, (i, j, _, b) in enumerate(pairs):
        A[idx, i] = 1.0
        A[idx, j] = -1.0
        b_base[idx] = tol_factor * dphi + b
    off = len(pairs)
    for i in range(n_mono):
        # exact normal-incidence identity: dphi_0/dk >= -Im(r+r')/(2k) >= -r_max/k
        A[off + i, i] = 1.0
        A[off + i, i + 1] = -1.0
        b_base[off + i] = r_max * math.log(ks[i + 1] / ks[i])
    if not anchored:
        off2 = off + n_mono
        for i in range(Nk):
            # phi_0(i) - phi_true(i) <= dphi; phi_true(i) - phi_0(i) <= dphi
            A[off2 + 2 * i, i] = 1.0
            A[off2 + 2 * i, Nk + i] = -1.0
            b_base[off2 + 2 * i] = dphi
            A[off2 + 2 * i + 1, i] = -1.0
            A[off2 + 2 * i + 1, Nk + i] = 1.0
            b_base[off2 + 2 * i + 1] = dphi
    A_csc = A.tocsc()
    c_obj = np.zeros(n_vars)

    def feasible(L):
        b_ub = b_base.copy()
        b_ub[: len(pairs)] -= R * L * drop_fac
        bounds = []
        for i in range(Nk):
            lo = float(nL[i] * ks[i] * L - delta_n(float(nL[i])))
            hi = float(nH[i] * ks[i] * L + delta_n(float(nH[i])))
            bounds.append((lo, hi))
        if not anchored:
            for i in range(Nk):
                lo = float(nL[i] * ks[i] * L - delta_n(float(nL[i])))
                hi = float(nH[i] * ks[i] * L + delta_n(float(nH[i])))
                bounds[i] = (lo - dphi, hi + dphi)
            for i in range(Nk):
                lo = float(nL[i] * ks[i] * L - delta_n(float(nL[i])))
                hi = float(nH[i] * ks[i] * L + delta_n(float(nH[i])))
                bounds.append((lo, hi))
        res = linprog(c_obj, A_ub=A_csc, b_ub=b_ub, bounds=bounds, method="highs")
        return res.success

    # Bisection on L
    L_hi, _, _, _ = L_max_multihop(mat_low, mat_high, R, NA, dphi, T_min, anchored)
    lo, hi = 0.0, L_hi * 1.05
    if not math.isfinite(hi):
        return math.inf
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if feasible(mid):
            lo = mid
        else:
            hi = mid
    return hi


# ---------------------------------------------------------------------------
# Kronig-Penney maximum effective group index over a full passband covering [400, 700] nm
# ---------------------------------------------------------------------------
def kronig_penney_max_ng(nL, nH, n_lam=200, n_f=80):
    """
    Scan 1D binary periodic stack (nL, nH) with period Lambda and high-index fill fraction f.
    Find maximum average group index ng = (phi_Bloch(K2) - phi_Bloch(K1)) / (K2 - K1)
    such that the ENTIRE interval [K1, K2] lies inside a single propagating Bloch passband
    (|0.5*Tr(M_cell)| < 1).
    """
    k0s = np.linspace(K1, K2, 241)
    best_ng = 0.0
    best_params = None
    for f in np.linspace(0.05, 0.95, n_f):
        n_avg = f * nH + (1.0 - f) * nL
        # Passband m (m>=1) has rough condition n_avg * Lambda ~ m * 0.4..0.7
        # Scan Lambda in [0.05, 0.80] um
        for lam_p in np.linspace(0.05, 0.80, n_lam):
            dH = f * lam_p
            dL = (1.0 - f) * lam_p
            aH = nH * k0s * dH
            aL = nL * k0s * dL
            half_tr = np.cos(aH) * np.cos(aL) - 0.5 * (nH / nL + nL / nH) * np.sin(aH) * np.sin(aL)
            if np.all(np.abs(half_tr) < 0.999):
                # Compute exact unwrapped Bloch phase k_B * Lambda
                kb_lam = np.arccos(np.clip(half_tr, -1.0, 1.0))
                # Determine band index parity via derivative sign!
                # Better: compute exact sign using m00 + m11 and m01
                # On a single passband, k_B*Lambda sweeps monotonically between m*pi and (m+1)*pi!
                # Since half_tr stays strictly in (-1, 1), cos(k_B*Lambda) has NO turning points;
                # just check d(half_tr)/dk0 at each point? Easier: start at k=0 where k_B=0!
                pass
        # Faster accurate scan: track exact monotonic Bloch phase from k0=0!
    k_grid = np.linspace(0.001, K2, 600)
    idx1 = int(np.argmin(np.abs(k_grid - K1)))
    for f in np.linspace(0.05, 0.95, 61):
        for lam_p in np.linspace(0.06, 0.60, 160):
            dH = f * lam_p
            dL = (1.0 - f) * lam_p
            aH = nH * k_grid * dH
            aL = nL * k_grid * dL
            half_tr = np.cos(aH) * np.cos(aL) - 0.5 * (nH / nL + nL / nH) * np.sin(aH) * np.sin(aL)
            # Check entire [K1, K2] lies inside ONE passband
            if np.all(np.abs(half_tr[idx1:]) < 0.999):
                # Count how many gaps occurred below K1 (each gap contributes pi to Bloch phase)
                in_band = np.abs(half_tr[:idx1]) < 1.0
                # count transitions into band (where |half_tr| crosses 1)
                n_gaps = int(np.sum((~in_band[:-1]) & in_band[1:]))
                # Compute exact Bloch phase at K1 and K2 from parity of n_gaps!
                # In band m (0-indexed, after m gaps), k_B*Lambda goes from m*pi to (m+1)*pi
                phi1_mod = math.acos(float(np.clip(half_tr[idx1], -1, 1)))
                phi2_mod = math.acos(float(np.clip(half_tr[-1], -1, 1)))
                if n_gaps % 2 == 0:
                    kb1 = n_gaps * math.pi + phi1_mod
                    kb2 = n_gaps * math.pi + phi2_mod
                else:
                    kb1 = (n_gaps + 1) * math.pi - phi1_mod
                    kb2 = (n_gaps + 1) * math.pi - phi2_mod
                ng = (kb2 - kb1) / (lam_p * (k_grid[-1] - k_grid[idx1]))
                if ng > best_ng:
                    best_ng = ng
                    best_params = {"f_high": round(float(f), 4), "period_um": round(float(lam_p), 4),
                                   "band_index": n_gaps, "max_abs_half_tr": round(float(np.max(np.abs(half_tr[idx1:]))), 5)}
    return best_ng, best_params


def main():
    print("=== 1. Exact Theorem Verification (Wigner-Smith, Theorems 1-3) ===")
    ver = verify_wigner_smith_and_theorems()
    for k, v in ver.items():
        print(f"  {k}: {v:.3e}")

    print("\n=== 2. Asymptotic R_max Table (Class A, [400, 700] nm, NA=0.3) ===")
    pairs = [
        ("Air", "MgF2_o"),
        ("Air", "SiO2"),
        ("Air", "Al2O3_o"),
        ("Air", "HfO2"),
        ("Air", "Si3N4"),
        ("Air", "Ta2O5_Cheikh"),
        ("Air", "ZnS"),
        ("Air", "Diamond"),
        ("Air", "a_TiO2_Jolivet"),
        ("Air", "TiO2_Siefke"),
        ("Air", "4H_SiC_o"),
        ("Air", "anatase_TiO2_Jolivet"),
        ("Air", "4H_SiC_e"),
        ("Air", "TiO2_rutile_o"),
        ("Air", "TiO2_rutile_e"),
        ("MgF2_o", "a_TiO2_Jolivet"),
        ("SiO2", "Si3N4"),
        ("SiO2", "Ta2O5_Cheikh"),
        ("SiO2", "Diamond"),
        ("SiO2", "a_TiO2_Jolivet"),
        ("SiO2", "anatase_TiO2_Jolivet"),
        ("SiO2", "TiO2_rutile_e"),
    ]
    asym_table = []
    hdr = f"{'Low/High':28s} {'nL700':>6s} {'nH400':>6s} {'eta':>6s} {'R_exact':>8s} {'R_simp':>7s} {'Sh_c':>7s} {'Sh_heu':>7s} {'normD':>5s}"
    print(hdr)
    for lo, hi in pairs:
        row = compute_R_max_asymptotic(lo, hi, NA_BENCH)
        asym_table.append(row)
        print(f"{lo+'/'+hi:28s} {row['nL_700']:6.3f} {row['nH_400']:6.3f} {row['eta_max']:6.2f} "
              f"{row['R_max_exact_chain']:8.3f} {row['R_max_simple_closed']:7.3f} "
              f"{row['R_shastri2022_loose_vgx_c']:7.2f} {row['R_shastri2022_heuristic_vgx_csin']:7.2f} {str(row['normal_dispersion']):>5s}")

    # Critical index n_H(400) for R = 10 to evade Theorem 4
    n_crit_air = 10.0 - (10.0 - 1.0) * (WL_MIN / WL_MAX)
    nL_sio2 = float(eval_n("SiO2", WL_MAX))
    gamma_sio2 = (1.0 - math.sqrt(1.0 - NA_BENCH**2 / nL_sio2**2)) / (1.0 - math.sqrt(1.0 - NA_BENCH**2))
    n_crit_sio2 = (10.0 / gamma_sio2) - (10.0 / gamma_sio2 - nL_sio2) * (WL_MIN / WL_MAX)
    # Shastri critical n_H for R=10 (heuristic vgx = c*sin)
    df_fc = 2.0 * (WL_MAX - WL_MIN) / (WL_MAX + WL_MIN)
    n_crit_shastri_heur = math.sqrt(1.0 + 9.0 * 2.0 * math.sqrt(3.0) * df_fc)
    print(f"\nCritical n_H(400 nm) to evade R=10 bound:")
    print(f"  Theorem 4 (air gaps, exact): n_H >= {n_crit_air:.4f}")
    print(f"  Theorem 4 (SiO2 low, simple): n_H >= {n_crit_sio2:.4f}")
    print(f"  Shastri 2022 heur (vgx=c*sin, air): n_H >= {n_crit_shastri_heur:.4f} (eta >= {n_crit_shastri_heur**2-1:.3f})")

    print("\n=== 3. Exact Finite-L Upper Bounds L_max(um) & Empty-Air Threshold L_air(um) ===")
    lmax_table = []
    # Empty air error: max_{wl, sinth} (R-1)*L*k0*(1 - sqrt(1-sinth^2)) = 9*L*K2*(1-sqrt(0.91))
    air_slope = (R_TARGET - 1.0) * K2 * (1.0 - math.sqrt(1.0 - NA_BENCH**2))
    for mat_low, mat_high in [("Air", "a_TiO2_Jolivet"), ("Air", "anatase_TiO2_Jolivet"),
                              ("Air", "TiO2_rutile_e"), ("SiO2", "a_TiO2_Jolivet")]:
        for anchored in (True, False):
            for tol_name, dphi in [("pi/10", math.pi/10), ("pi/5 (lam/10)", math.pi/5),
                                   ("pi/4", math.pi/4), ("pi/2 (lam/4)", math.pi/2)]:
                for T_min in (0.5, 0.8, 0.9):
                    if mat_low == "Air" and T_min != 0.5:
                        continue  # air boundary term is identically 0!
                    Lm, m_h, tt, bt = L_max_multihop(mat_low, mat_high, R_TARGET, NA_BENCH, dphi, T_min, anchored)
                    L_air = (1.0 if anchored else 2.0) * dphi / air_slope
                    lmax_table.append({
                        "low": mat_low, "high": mat_high, "anchored": anchored,
                        "tol_name": tol_name, "dphi_rad": round(dphi, 4), "T_min": T_min,
                        "L_air_um": round(L_air, 4), "L_max_chain_um": round(Lm, 4),
                        "n_hops": m_h,
                    })
                    if T_min == 0.5:
                        print(f"  {mat_low:4s}/{mat_high:20s} anch={str(anchored):5s} tol={tol_name:13s} "
                              f"T>={T_min:.1f}: L_air={L_air:.3f} um, L_max_chain={Lm:.3f} um ({m_h} hops)")

    print("\n=== 4. LP Cross-Check & Mesh Convergence on L_max ===")
    lp_conv = []
    for mat_low, mat_high, anch in [("Air", "a_TiO2_Jolivet", True),
                                    ("Air", "a_TiO2_Jolivet", False),
                                    ("SiO2", "a_TiO2_Jolivet", True)]:
        row = {"low": mat_low, "high": mat_high, "anchored": anch, "dphi": "pi/2", "T_min": 0.5}
        for Nk in (60, 120, 240):
            val = L_max_lp(mat_low, mat_high, R_TARGET, NA_BENCH, math.pi / 2, 0.5, anch, Nk)
            row[f"Nk_{Nk}"] = round(val, 4)
        lp_conv.append(row)
        print(f"  {mat_low:4s}/{mat_high:15s} anch={str(anch):5s}: Nk=60 -> {row['Nk_60']:.4f}, Nk=120 -> {row['Nk_120']:.4f}, Nk=240 -> {row['Nk_240']:.4f} um")

    print("\n=== 5. Kronig-Penney Max Passband Group Index on [400, 700] nm ===")
    kp_results = {}
    for label, nL, nH in [
        ("a-TiO2/air (const nH=2.657)", 1.0, float(eval_n("a_TiO2_Jolivet", 0.40))),
        ("a-TiO2/SiO2 (nL=1.455, nH=2.657)", float(eval_n("SiO2", 0.70)), float(eval_n("a_TiO2_Jolivet", 0.40))),
        ("anatase-TiO2/air (nH=2.773)", 1.0, float(eval_n("anatase_TiO2_Jolivet", 0.40))),
    ]:
        ng, params = kronig_penney_max_ng(nL, nH)
        kp_results[label] = {"max_ng": round(ng, 4), "params": params}
        print(f"  {label}: max_ng = {ng:.4f}, params = {params}")

    print("\n=== 6. GaP Loss Control & Class B Bounds ===")
    wl_gap = np.array([0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70])
    n_gap = eval_n("GaP_Aspnes", wl_gap)
    k_gap = eval_k("GaP_Aspnes", wl_gap)
    alpha_gap = 4.0 * np.pi * k_gap / wl_gap  # um^-1
    L_T50_400 = math.log(2.0) / alpha_gap[0]
    print(f"  GaP at 400 nm: n={n_gap[0]:.3f}, k={k_gap[0]:.3f}, alpha={alpha_gap[0]:.2f} um^-1, single-pass T=0.5 at L={L_T50_400*1000:.1f} nm")
    # Class B bounds (Theorem 5 + Einstein causality):
    tan_th = NA_BENCH / math.sqrt(1.0 - NA_BENCH**2)
    sec_th = 1.0 / math.sqrt(1.0 - NA_BENCH**2)
    tau_einstein = math.sqrt(1.0 + (R_TARGET * tan_th) ** 2) - R_TARGET * (sec_th - 1.0)
    classB = {}
    for T_min in (0.5, 0.8, 0.9, 1.0):
        # 3D Bloch Wigner-Smith: c*tau_g/L >= n_min * sqrt((2*T_min-1)^2 + (R*tan_th)^2)
        sz_fac = max(0.0, 2.0 * T_min - 1.0)
        ws_air = math.sqrt(sz_fac**2 + (R_TARGET * tan_th) ** 2)
        ws_sio2 = float(eval_n("SiO2", WL_MAX)) * ws_air
        classB[f"Tmin_{T_min}"] = {"ws_air_c_tau_over_L": round(ws_air, 4), "ws_sio2_c_tau_over_L": round(ws_sio2, 4)}
        print(f"  Class B (R=10, NA=0.3, T>={T_min}): c*tau_g/L >= {ws_air:.3f} (air voids), {ws_sio2:.3f} (SiO2 matrix)")
    print(f"  Class B Einstein causality on-axis: c*tau_0/L >= {tau_einstein:.4f} (at R=10, NA=0.3); max_a < {WL_MIN/(1+NA_BENCH)*1000:.1f} nm")
    print(f"  Deeply subwavelength homogenization limit: a << {WL_MIN/float(eval_n('a_TiO2_Jolivet', WL_MIN))*1000:.1f} nm (a-TiO2)")

    # Siefke TiO2 loss check (realistic low-loss ALD film)
    wl_s = np.linspace(WL_MIN, WL_MAX, 301)
    k_s = eval_k("TiO2_Siefke", wl_s)
    alpha_s = 4.0 * np.pi * k_s / wl_s
    print(f"  Siefke a-TiO2 max k={np.max(k_s):.5f} at {wl_s[np.argmax(k_s)]*1000:.1f} nm => T=0.5 bulk thickness = {math.log(2)/np.max(alpha_s):.1f} um")

    # 7) Check Kramers-Kronig anomalous dispersion bound from in-band loss
    # For uniform medium with T >= T_min over [400, 700] nm: eps''(omega) <= n*ln(1/T_min)/(k0*L)
    kk_bounds = {}
    for L in (1.0, 5.0, 10.0, 50.0, 100.0):
        # k0*L at 550 nm
        k0L = 2.0 * math.pi / 0.55 * L
        eps_pp_max = 2.5 * math.log(2.0) / k0L
        kk_bounds[f"L_{L}um"] = {"eps_pp_max_T50_n2p5": round(eps_pp_max, 5)}
    print(f"  KK in-band loss cap (n=2.5, T>=0.5, 550 nm): eps'' <= {kk_bounds['L_10.0um']['eps_pp_max_T50_n2p5']} at L=10 um, {kk_bounds['L_100.0um']['eps_pp_max_T50_n2p5']} at L=100 um")

    # 8) Also compute Class A R_max vs NA (for figure) and vs wavelength band
    R_vs_NA = []
    for na in np.linspace(0.05, 0.80, 16):
        r_air = compute_R_max_asymptotic("Air", "a_TiO2_Jolivet", float(na))
        r_sio2 = compute_R_max_asymptotic("SiO2", "a_TiO2_Jolivet", float(na))
        R_vs_NA.append({
            "NA": round(float(na), 3),
            "air_aTiO2_exact": r_air["R_max_exact_chain"],
            "sio2_aTiO2_exact": r_sio2["R_max_exact_chain"],
            "air_aTiO2_shastri_loose": r_air["R_shastri2022_loose_vgx_c"],
            "air_aTiO2_shastri_heur": r_air["R_shastri2022_heuristic_vgx_csin"],
        })

    # 9) Class A effective-medium TM max R (subwavelength nanolayers of a-TiO2 / air)
    f_arr = np.linspace(0.0, 1.0, 1001)
    eH_mid = float(eval_n("a_TiO2_Jolivet", 0.55)) ** 2
    eL = 1.0
    e_par = f_arr * eH_mid + (1.0 - f_arr) * eL
    e_z = 1.0 / (f_arr / eH_mid + (1.0 - f_arr) / eL)
    R_tm_emt = np.sqrt(e_par) / e_z
    idx_best = int(np.argmax(R_tm_emt))
    emt_tm = {
        "f_opt": round(float(f_arr[idx_best]), 4),
        "n_o_550": round(float(math.sqrt(e_par[idx_best])), 4),
        "n_e_550": round(float(math.sqrt(e_z[idx_best])), 4),
        "R_tm_550": round(float(R_tm_emt[idx_best]), 4),
    }
    print(f"  TM subwavelength EMT optimum (a-TiO2/air at 550 nm): f={emt_tm['f_opt']}, n_o={emt_tm['n_o_550']}, n_e={emt_tm['n_e_550']}, R_eff={emt_tm['R_tm_550']}")

    out = {
        "verification": ver,
        "asymptotic_table": asym_table,
        "critical_nH_400": {
            "theorem4_air_exact": round(n_crit_air, 4),
            "theorem4_sio2_simple": round(n_crit_sio2, 4),
            "shastri2022_heur_air": round(n_crit_shastri_heur, 4),
        },
        "finite_L_table": lmax_table,
        "lp_convergence": lp_conv,
        "kronig_penney_max_ng": kp_results,
        "classB_bounds": {"einstein_c_tau0_over_L": round(tau_einstein, 4), "max_period_nm": round(WL_MIN/(1+NA_BENCH)*1000, 2), "homog_scale_nm": round(WL_MIN/float(eval_n("a_TiO2_Jolivet", WL_MIN))*1000, 2), "ws_bounds": classB},
        "loss_checks": {"GaP_L_T50_400nm_nm": round(L_T50_400 * 1000.0, 2), "GaP_alpha_400_inv_um": round(float(alpha_gap[0]), 3), "Siefke_aTiO2_max_k": round(float(np.max(k_s)), 6), "kk_eps_pp_caps": kk_bounds},
        "R_vs_NA": R_vs_NA,
        "emt_tm_aTiO2_air": emt_tm,
    }
    out_path = os.path.join(HERE, "theorems_and_bounds_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
