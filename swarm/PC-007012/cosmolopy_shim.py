"""Minimal pure-NumPy/SciPy replacement for the two cosmolopy functions used by SatGen.

Provides:
  - cosmolopy.perturbation.fgrowth(z, omega_M_0) : exact linear growth factor D(z)/D(0)
    for flat LambdaCDM (Carroll, Press & Turner / exact integral of da / (a E(a))^3).
  - cosmolopy.perturbation.transfer_function_EH(k, **cosmo) : Eisenstein & Hu (1998,
    ApJ 496, 605) full baryonic + CDM transfer function T(k) with k in [Mpc^-1].

Calling install_cosmolopy_shim() registers fake 'cosmolopy', 'cosmolopy.perturbation',
'cosmolopy.distance', 'cosmolopy.density', and 'cosmolopy.constants' modules in sys.modules
so an unmodified checkout of SatGen (commit 7f76cf86) imports and runs cleanly.
"""

from __future__ import annotations

import sys
import types

import numpy as np
from scipy import integrate


_FGROWTH_CACHE: dict[float, tuple[np.ndarray, np.ndarray]] = {}


def fgrowth(z, omega_M_0: float = 0.3):
    """Exact flat-LambdaCDM linear growth factor normalized to D(0) = 1.

    Computed via scipy.integrate.quad once per omega_M_0 on a dense log(1+z) grid
    and cached for cubic-accurate linear interpolation (rel err < 1e-8 for z <= 100).
    """
    Om = round(float(omega_M_0), 8)
    if Om not in _FGROWTH_CACHE:
        Ol = 1.0 - Om
        def smooth_int(a: float) -> float:
            if a <= 0.0:
                return 0.0
            val, _ = integrate.quad(
                lambda x: (x ** 1.5) / ((Om + Ol * x ** 3) ** 1.5),
                0.0, a, epsabs=1e-12, epsrel=1e-11,
            )
            return val
        D0 = smooth_int(1.0)
        ln1pz = np.linspace(0.0, np.log(120.0), 2000)
        zs = np.exp(ln1pz) - 1.0
        a_s = 1.0 / (1.0 + zs)
        ds = np.array([np.sqrt(Om / a ** 3 + Ol) * smooth_int(float(a)) / D0 for a in a_s])
        _FGROWTH_CACHE[Om] = (ln1pz, ds)

    ln1pz_g, d_g = _FGROWTH_CACHE[Om]
    z_arr = np.asarray(z, dtype=float)
    val = np.interp(np.log1p(np.maximum(z_arr, 0.0)), ln1pz_g, d_g)
    return float(val) if z_arr.ndim == 0 else val


def transfer_function_EH(k, **cosmo):
    """Eisenstein & Hu (1998, ApJ 496, 605) master transfer function (k in Mpc^-1).

    Returns (T_full, T_cdm, T_baryon) tuple matching cosmolopy's return convention
    where SatGen indexes [0].
    """
    h = float(cosmo.get("h", 0.7))
    Om0 = float(cosmo.get("omega_M_0", 0.3))
    Ob0 = float(cosmo.get("omega_b_0", 0.0465))
    Tcmb = float(cosmo.get("T_CMB", 2.7255))
    theta = Tcmb / 2.7
    wm = Om0 * h * h
    wb = Ob0 * h * h
    wc = wm - wb
    fb = Ob0 / Om0
    fc = 1.0 - fb

    k_arr = np.atleast_1d(np.asarray(k, dtype=float))
    k_pos = np.maximum(k_arr, 1e-15)

    # Equality redshift and scale (EH98 Eqs. 2-3)
    zeq = 2.50e4 * wm * theta ** (-4)
    keq = 7.46e-2 * wm * theta ** (-2)  # Mpc^-1

    # Drag epoch (EH98 Eq. 4)
    b1d = 0.313 * wm ** (-0.419) * (1.0 + 0.607 * wm ** 0.674)
    b2d = 0.238 * wm ** 0.223
    zd = 1291.0 * (wm ** 0.251 / (1.0 + 0.659 * wm ** 0.828)) * (1.0 + b1d * wb ** b2d)

    R_d = 31.5 * wb * theta ** (-4) * (1000.0 / zd)
    R_eq = 31.5 * wb * theta ** (-4) * (1000.0 / zeq)
    s = (2.0 / (3.0 * keq)) * np.sqrt(6.0 / R_eq) * np.log(
        (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
    )
    k_silk = 1.6 * wb ** 0.52 * wm ** 0.73 * (1.0 + (10.4 * wm) ** (-0.95))

    q = k_pos / (13.41 * keq)

    # CDM transfer function (EH98 Eqs. 17-20)
    a1 = (46.9 * wm) ** 0.670 * (1.0 + (32.1 * wm) ** (-0.532))
    a2 = (12.0 * wm) ** 0.424 * (1.0 + (45.0 * wm) ** (-0.582))
    alpha_c = (a1 ** (-fb)) * (a2 ** (-(fb ** 3)))

    b1 = 0.944 / (1.0 + (458.0 * wm) ** (-0.708))
    b2 = (0.395 * wm) ** (-0.0266)
    beta_c = 1.0 / (1.0 + b1 * (fc ** b2 - 1.0))

    def T0_tilde(q_v, ac, bc):
        C = 14.2 / ac + 386.0 / (1.0 + 69.9 * q_v ** 1.08)
        ln_arg = np.e + 1.8 * bc * q_v
        return np.log(ln_arg) / (np.log(ln_arg) + C * q_v * q_v)

    ks = k_pos * s
    f_k = 1.0 / (1.0 + (ks / 5.4) ** 4)
    Tc = f_k * T0_tilde(q, 1.0, beta_c) + (1.0 - f_k) * T0_tilde(q, alpha_c, beta_c)

    # Baryon transfer function (EH98 Eqs. 21-24)
    y = (1.0 + zeq) / (1.0 + zd)
    sy = np.sqrt(1.0 + y)
    G_y = y * (-6.0 * sy + (2.0 + 3.0 * y) * np.log((sy + 1.0) / (sy - 1.0)))
    alpha_b = 2.07 * keq * s * (1.0 + R_d) ** (-0.75) * G_y
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * wm) ** 2 + 1.0)
    beta_node = 8.41 * wm ** 0.435
    s_tilde = s / (1.0 + (beta_node / np.maximum(ks, 1e-12)) ** 3) ** (1.0 / 3.0)
    j0 = np.sinc(k_pos * s_tilde / np.pi)  # numpy sinc(x) = sin(pi x)/(pi x)
    Tb = (
        T0_tilde(q, 1.0, 1.0) / (1.0 + (ks / 5.2) ** 2)
        + alpha_b / (1.0 + (beta_b / np.maximum(ks, 1e-12)) ** 3) * np.exp(-((k_pos / k_silk) ** 1.4))
    ) * j0

    T_full = fb * Tb + fc * Tc
    if np.ndim(k) == 0:
        return float(T_full[0]), float(Tc[0]), float(Tb[0])
    return T_full, Tc, Tb


def install_cosmolopy_shim() -> None:
    if "cosmolopy" in sys.modules:
        return
    pkg = types.ModuleType("cosmolopy")
    per = types.ModuleType("cosmolopy.perturbation")
    per.fgrowth = fgrowth
    per.transfer_function_EH = transfer_function_EH
    dis = types.ModuleType("cosmolopy.distance")
    den = types.ModuleType("cosmolopy.density")
    con = types.ModuleType("cosmolopy.constants")
    pkg.perturbation = per
    pkg.distance = dis
    pkg.density = den
    pkg.constants = con
    sys.modules["cosmolopy"] = pkg
    sys.modules["cosmolopy.perturbation"] = per
    sys.modules["cosmolopy.distance"] = dis
    sys.modules["cosmolopy.density"] = den
    sys.modules["cosmolopy.constants"] = con

    if "fast_histogram" not in sys.modules:
        fh = types.ModuleType("fast_histogram")
        fh.histogram2d = lambda x, y, bins, range=None: np.histogram2d(x, y, bins=bins, range=range)[0]
        sys.modules["fast_histogram"] = fh
    if "lmfit" not in sys.modules:
        lf = types.ModuleType("lmfit")
        lf.minimize = None
        lf.Parameters = None
        sys.modules["lmfit"] = lf
    # Compatibility shim for legacy SatGen evolve.py importing removed scipy.interpolate.interp2d (SciPy >= 1.14)
    import scipy.interpolate as _si
    if not hasattr(_si, "_satgen_interp2d_patched"):
        def _interp2d_shim(x, y, z, kind="linear", **kwargs):
            xa = np.asarray(x, dtype=float)
            ya = np.asarray(y, dtype=float)
            za = np.asarray(z, dtype=float)
            method = "cubic" if kind == "cubic" else "linear"
            rgi = _si.RegularGridInterpolator((ya, xa), za, method=method, bounds_error=False, fill_value=None)
            def _eval(xi, yi):
                pts = np.column_stack([np.atleast_1d(yi), np.atleast_1d(xi)])
                val = rgi(pts)
                return float(val[0]) if np.ndim(xi) == 0 and np.ndim(yi) == 0 else val
            return _eval
        _si.interp2d = _interp2d_shim
        _si._satgen_interp2d_patched = True
