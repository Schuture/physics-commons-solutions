#!/usr/bin/env python3
"""
Publication-grade intrinsic efficiency benchmark for thin single-junction c-Si
under Collin & Giteau (2024) multi-resonant light trapping.

Self-contained: reads only local files in ./data/ (ASTM G173-03 AM1.5G,
Green 2008 300 K c-Si optical constants, Schinke et al. 2015 295 K c-Si
optical constants).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-001942/compute_benchmark.py
"""
import csv
import hashlib
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad, simpson
from scipy.special import expn

# Exact SI (2019 redefinition) physical constants
H = 6.62607015e-34       # J s
C = 2.99792458e8         # m / s
Q = 1.602176634e-19      # C
KB = 1.380649e-23        # J / K
EPS0 = 8.8541878128e-12  # F / m
EPS_SI = 11.7            # static relative permittivity of c-Si (standard)

# Light-trapping enhancement prefactors (excluding n^2)
F0_MR_HEX = 8.0 * np.pi / np.sqrt(3.0)       # 14.510394913873742
F0_MR_SQ = 4.0 * np.pi                        # 12.566370614359172
F0_MR_OBLIQUE_ALL = 2.0 * np.pi / np.sqrt(3.0)  # 3.6275987284684357
F0_MR_SQ_LOW = np.pi                          # 3.141592653589793
F0_MR_HEX_LOW = 4.0 * np.pi / (3.0 * np.sqrt(3.0))  # 2.4183991523122903
F0_ISO = 4.0                                  # 4.0 (Yablonovitch / isotropic bound)

# Radiative recombination low-injection coefficient (Nguyen et al. 2014, cited in Niewelt et al. 2022 Table 2)
B_LOW_NIEWELT = 4.76e-15  # cm^3 / s at 300 K
B_LOW_RICHTER = 4.73e-15  # cm^3 / s at 300 K (Richter et al. 2012)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_am15g(path=os.path.join(DATA_DIR, "ASTMG173.csv")):
    wl_nm, etr, glob, direct = [], [], [], []
    with open(path, newline="") as f:
        r = csv.reader(f)
        next(r)  # title
        next(r)  # header
        for row in r:
            wl_nm.append(float(row[0]))
            etr.append(float(row[1]))
            glob.append(float(row[2]))
            direct.append(float(row[3]))
    wl_m = np.array(wl_nm) * 1e-9
    g_wm3 = np.array(glob) * 1e9     # W / (m^2 m)
    d_wm3 = np.array(direct) * 1e9   # W / (m^2 m)
    pin_global = float(np.trapezoid(g_wm3, wl_m))
    pin_direct = float(np.trapezoid(d_wm3, wl_m))
    return wl_m, g_wm3, d_wm3, pin_global, pin_direct


def load_ri(filename):
    path = os.path.join(DATA_DIR, filename)
    rows, in_data = [], False
    with open(path) as f:
        for line in f:
            if "data: |" in line:
                in_data = True
                continue
            if in_data:
                s = line.strip()
                if not s or not (s[0].isdigit() or s[0] == "."):
                    break
                rows.append([float(x) for x in s.split()])
    arr = np.array(rows)
    lam_m = arr[:, 0] * 1e-6
    n = arr[:, 1]
    k = arr[:, 2]
    alpha_m = 4.0 * np.pi * k / lam_m
    return lam_m, n, k, alpha_m


def make_spectral_grid(wl_am, g_am, d_am, lam_si, n_si, a_si,
                       n_pts=8000, lam_min=280e-9, lam_max=1450e-9,
                       interp_mode="log_linear", grid_mode="uniform_lambda"):
    if grid_mode == "uniform_lambda":
        lam = np.linspace(lam_min, lam_max, n_pts)
    elif grid_mode == "uniform_energy":
        E_grid = np.linspace(H * C / lam_max, H * C / lam_min, n_pts)
        lam = (H * C / E_grid)[::-1]
    else:
        raise ValueError(f"Unknown grid_mode: {grid_mode}")

    n = np.interp(lam, lam_si, n_si)
    if interp_mode == "log_linear":
        alpha = np.exp(np.interp(lam, lam_si, np.log(a_si)))
    elif interp_mode == "linear":
        alpha = np.interp(lam, lam_si, a_si)
    else:
        raise ValueError(f"Unknown interp_mode: {interp_mode}")

    g_glob = np.interp(lam, wl_am, g_am, left=0.0, right=0.0)
    g_dir = np.interp(lam, wl_am, d_am, left=0.0, right=0.0)
    phi_glob = g_glob * lam / (H * C)
    phi_dir = g_dir * lam / (H * C)
    phi_diff = np.maximum(phi_glob - phi_dir, 0.0)
    return lam, n, alpha, phi_glob, phi_dir, phi_diff


def phi_bb_lambda(lam, T):
    """Equilibrium blackbody spectral photon radiance [photons / (m^2 s sr m)]."""
    E = H * C / lam
    return (2.0 * C / lam**4) / np.expm1(E / (KB * T))


# ---------------- Absorptance / emittance models ----------------

def A_single_pass(n, alpha, d):
    return -np.expm1(-alpha * d)


def A_double_pass(n, alpha, d):
    return -np.expm1(-2.0 * alpha * d)


def A_lambert_rat(n, alpha, d):
    x = 4.0 * n**2 * alpha * d
    return x / (1.0 + x)


def A_lambert_spec_exact(n, alpha, d):
    """Green (2002) exact Lambertian front + specular perfect rear mirror, ideal AR."""
    ad = alpha * d
    T2 = np.where(ad < 40.0, 2.0 * expn(3, 2.0 * ad), 0.0)
    Ri = 1.0 - 1.0 / (n**2)
    return (1.0 - T2) / (1.0 - Ri * T2)


def A_lambert_diff_exact(n, alpha, d):
    """Green (2002) exact Lambertian front + diffuse perfect rear mirror, ideal AR."""
    ad = alpha * d
    t = np.where(ad < 80.0, 2.0 * expn(3, ad), 0.0)
    t2 = t * t
    Ri = 1.0 - 1.0 / (n**2)
    return (1.0 - t2) / (1.0 - Ri * t2)


def A_ub_factor(F0):
    def fn(n, alpha, d):
        return -np.expm1(-F0 * n**2 * alpha * d)
    return fn


def A_bulk_dos_cap(n, alpha, d):
    """Hard energy-conservation + bulk-DOS cap (f_PR >= 0): min(1, 4 n^2 alpha d)."""
    return np.minimum(1.0, 4.0 * n**2 * alpha * d)


def make_A_step_bb(lam_cut=1200e-9):
    """Extreme LDOS-violating blackbody stress test: A_em = 1 for lambda <= lam_cut."""
    def fn(n, alpha, d):
        return (lam_global_ref <= lam_cut).astype(float)
    return fn


def A_cc_factor(F0):
    def fn(n, alpha, d):
        return np.tanh(0.5 * F0 * n**2 * alpha * d)
    return fn


def A_overcoupled_eq5(F0, eta_r=0.5):
    """Collin & Giteau (2024) Eq. (5) for finite radiative overlap factor eta_r."""
    def fn(n, alpha, d):
        eta_nr = (F0 * n**2 * alpha * d) / (2.0 * np.pi)
        # Stable form of 2*sinh(a)*sinh(b)/sinh(a+b) = (1-e^-2a)(1-e^-2b)/(1-e^-2(a+b))
        a = np.pi * eta_r
        b = np.pi * eta_nr
        num = (-np.expm1(-2.0 * a)) * (-np.expm1(-2.0 * b))
        den = -np.expm1(-2.0 * (a + b))
        return num / den
    return fn


def make_hemi_avg_oblique_s102(n_quad=128):
    """Hemispherical flux-weighted average of Collin-Giteau Eq. (S102):
    A(theta) = 1 - exp(-F_ub * alpha * d / (1 + sin(theta))^2).
    Let u = sin(theta) in [0, 1]; flux weight is 2 u du.
    """
    xg, wg = np.polynomial.legendre.leggauss(n_quad)
    u = 0.5 * (xg + 1.0)
    w = 2.0 * u * (0.5 * wg)  # sums to 1.0

    def fn(n, alpha, d):
        base = (F0_MR_HEX * n**2 * alpha * d)[:, None]
        denom = (1.0 + u[None, :])**2
        return (-np.expm1(-base / denom)) @ w
    return fn


def make_hemi_avg_planar_double_pass(n_quad=128):
    """Hemispherical flux-weighted average of planar double-pass with rear mirror:
    A(theta) = 1 - exp(-2 * alpha * d / cos(theta_int)), sin(theta_int) = sin(theta)/n.
    """
    xg, wg = np.polynomial.legendre.leggauss(n_quad)
    u = 0.5 * (xg + 1.0)
    w = 2.0 * u * (0.5 * wg)

    def fn(n, alpha, d):
        cos_int = np.sqrt(1.0 - (u[None, :] / n[:, None])**2)
        arg = 2.0 * (alpha * d)[:, None] / cos_int
        return (-np.expm1(-arg)) @ w
    return fn


# ---------------- BGN and Recombination models ----------------

def dEg_debye_huckel(n_cm3, p_cm3, T):
    """First-principles Debye-Huckel bandgap narrowing [eV]."""
    tot_m3 = (n_cm3 + p_cm3) * 1e6
    inv_lamD = np.sqrt(Q**2 * tot_m3 / (EPS0 * EPS_SI * KB * T))
    return (Q / (4.0 * np.pi * EPS0 * EPS_SI)) * inv_lamD


def carriers_from_V(V, ni0, T, bgn_scale=1.0, Nd_minus_Na=0.0):
    """
    Solve exactly for (n, p) [cm^-3] given quasi-Fermi splitting V [V]:
      n - p = Nd_minus_Na
      n * p = ni0^2 * exp((V + bgn_scale * dEg_DH(n, p, T)) / Vt)
    Uses bracketed root-finding in ln(p) or ln(n) — completely overflow-free.
    """
    Vt = KB * T / Q
    if bgn_scale == 0.0:
        prod = ni0**2 * np.exp(V / Vt)
        if Nd_minus_Na == 0.0:
            nc = ni0 * np.exp(V / (2.0 * Vt))
            return nc, nc
        nc = 0.5 * (Nd_minus_Na + np.sqrt(Nd_minus_Na**2 + 4.0 * prod))
        pc = prod / nc
        return nc, pc

    # Solve in terms of x = ln(n_exc) where n = 0.5*(D + sqrt(D^2 + 4*n_exc^2)), p = n - D
    # so n*p = n_exc^2 identically!
    D = Nd_minus_Na
    ln_ni = np.log(ni0)
    x_lo = ln_ni + V / (2.0 * Vt) - 0.1
    x_hi = min(np.log(2.0e18), x_lo + 2.0)

    def res(x):
        ne = np.exp(x)
        if D == 0.0:
            nc = pc = ne
        else:
            s = np.sqrt(D * D + 4.0 * ne * ne)
            nc = 0.5 * (s + D) if D >= 0 else 2.0 * ne * ne / (s - D)
            pc = nc - D
        return 2.0 * Vt * (x - ln_ni) - bgn_scale * dEg_debye_huckel(nc, pc, T) - V

    # Ensure bracket
    while res(x_lo) > 0:
        x_lo -= 1.0
    while res(x_hi) < 0:
        x_hi += 1.0
        if x_hi > np.log(1e19):
            raise RuntimeError(f"DH root exceeded Mott limit at V={V}")
    x_sol = brentq(res, x_lo, x_hi, xtol=1e-13, rtol=1e-13)
    ne = np.exp(x_sol)
    if D == 0.0:
        return ne, ne
    s = np.sqrt(D * D + 4.0 * ne * ne)
    nc = 0.5 * (s + D) if D >= 0 else 2.0 * ne * ne / (s - D)
    pc = nc - D
    return nc, pc


def j_aug_niewelt(n_cm, p_cm, d_m, ni0, Nd_minus_Na=0.0, scale=1.0):
    """Niewelt et al. (2022), Sol. Energy Mater. Sol. Cells 235, 111467, Eqs. (7)-(8), Table 2."""
    D = Nd_minus_Na
    n0 = 0.5 * (D + np.sqrt(D * D + 4.0 * ni0 * ni0))
    p0 = ni0 * ni0 / n0
    s = n_cm + p_cm
    denom = 1.0 + (s / 4.0e17)**2
    g_eeh = 1.0 + (4.38 - 1.0) / denom
    g_ehh = 1.0 + (4.88 - 1.0) / denom
    R_cm = (3.41e-31 * g_eeh * (n_cm**2 * p_cm - n0**2 * p0)
            + 1.17e-31 * g_ehh * (n_cm * p_cm**2 - n0 * p0**2))
    return scale * Q * (d_m * 100.0) * R_cm * 1e4  # A / m^2


def j_aug_richter2012(n_cm, p_cm, d_m, ni0, Nd_minus_Na=0.0):
    """Richter et al. (2012), Phys. Rev. B 86, 165202, Eq. (18) (benchmark check)."""
    D = Nd_minus_Na
    n0 = 0.5 * (D + np.sqrt(D * D + 4.0 * ni0 * ni0))
    p0 = ni0 * ni0 / n0
    dn = max(n_cm - n0, 0.0)
    g_eeh = 1.0 + 13.0 * (1.0 - np.tanh((n0 / 3.3e17)**0.66))
    g_ehh = 1.0 + 7.5 * (1.0 - np.tanh((p0 / 7.0e17)**0.63))
    R_cm = (n_cm * p_cm - ni0 * ni0) * (
        2.5e-31 * g_eeh * n0 + 8.5e-32 * g_ehh * p0 + 3.0e-29 * dn**0.92
    )
    return Q * (d_m * 100.0) * R_cm * 1e4


def j_aug_tiedje1984(n_cm, p_cm, d_m, ni0, Nd_minus_Na=0.0):
    """Tiedje et al. (1984) classic benchmark: C_amb = 3.88e-31 cm^6/s."""
    C_amb = 3.88e-31
    R_cm = 0.5 * C_amb * (n_cm * p_cm * (n_cm + p_cm) - 2.0 * ni0**3)
    return Q * (d_m * 100.0) * R_cm * 1e4


def alpha_fca_baker_finch(lam_m, n_cm, p_cm):
    """Baker-Finch et al. (2014), J. Appl. Phys. 116, 063106, Table I (lambda in cm -> alpha in m^-1)."""
    lam_cm = lam_m * 100.0
    a_cm = 1.68e-6 * n_cm * lam_cm**2.88 + 1.80e-9 * p_cm * lam_cm**2.18
    return a_cm * 100.0


def solve_single_d(lam, n, alpha, phi_sun, phi_0, d_m, T, ni0, Pin,
                   A_abs_fn, A_em_fn, aug_model="niewelt", bgn_scale=1.0,
                   rad_mode="kirchhoff", rad_scale=1.0, Nd_minus_Na=0.0,
                   aug_scale=1.0, use_bose_einstein=False, fca=False,
                   xtol_v=1e-11, xatol_mpp=1e-9, phi_diff=None,
                   A_diff_fn=None, quad_rule="trapezoid", bgn_in_rad=False):
    Vt = KB * T / Q
    integrate = np.trapezoid if quad_rule == "trapezoid" else simpson

    A_abs_bb = A_abs_fn(n, alpha, d_m)
    A_em_bb = A_em_fn(n, alpha, d_m)

    if phi_diff is not None and A_diff_fn is not None:
        A_diff_bb = A_diff_fn(n, alpha, d_m)
        Jsc_0 = Q * integrate(A_abs_bb * phi_sun + A_diff_bb * phi_diff, lam)
    else:
        Jsc_0 = Q * integrate(A_abs_bb * phi_sun, lam)

    # Equilibrium bulk van Roosbroeck-Shockley rate (for f_PR reporting & no-PR mode)
    R0_m3 = integrate(4.0 * np.pi * n**2 * alpha * phi_0, lam)
    J0_noPR = Q * d_m * R0_m3
    J0_rad_em = Q * np.pi * integrate(A_em_bb * phi_0, lam)

    if rad_mode == "kirchhoff":
        J0_rad = rad_scale * J0_rad_em
    elif rad_mode == "no_pr":
        J0_rad = J0_noPR
    elif rad_mode == "none":
        J0_rad = 0.0
    elif rad_mode == "bulk_B":
        # Fixed B_low * ni0^2 (without VRS integral)
        B = B_LOW_NIEWELT if aug_model == "niewelt" else B_LOW_RICHTER
        J0_rad = Q * (d_m * 100.0) * (B * ni0**2) * 1e4
    else:
        raise ValueError(rad_mode)

    def J_aug(nc, pc):
        if aug_model == "niewelt":
            return j_aug_niewelt(nc, pc, d_m, ni0, Nd_minus_Na, scale=aug_scale)
        elif aug_model == "richter":
            return j_aug_richter2012(nc, pc, d_m, ni0, Nd_minus_Na) * aug_scale
        elif aug_model == "tiedje":
            return j_aug_tiedje1984(nc, pc, d_m, ni0, Nd_minus_Na) * aug_scale
        else:
            raise ValueError(aug_model)

    def J_rad(V, nc, pc):
        if rad_mode == "none" or J0_rad == 0.0:
            return 0.0
        if fca:
            a_fca = alpha_fca_baker_finch(lam, nc, pc)
            a_tot = alpha + a_fca
            ratio = alpha / a_tot
            A_em_eff = ratio * A_em_fn(n, a_tot, d_m)
            # External emission + internal FCA parasitic reabsorption of emitted photons
            J_esc = rad_scale * Q * np.pi * integrate(A_em_eff * phi_0, lam) * np.expm1(V / Vt)
            f_esc_lam = np.minimum(1.0, (np.pi * A_em_eff) / np.maximum(4.0 * np.pi * n**2 * alpha * d_m, 1e-300))
            f_fca_lam = (1.0 - f_esc_lam) * (a_fca / a_tot)
            J_fca_lum = Q * d_m * integrate(4.0 * np.pi * n**2 * alpha * phi_0 * f_fca_lam, lam) * np.expm1(V / Vt)
            return J_esc + J_fca_lum
        if use_bose_einstein:
            E = H * C / lam
            # Strictly requires q*V < E_min = 0.855 eV
            phi_V = (2.0 * C / lam**4) / np.expm1((E - Q * V) / (KB * T))
            return rad_scale * Q * np.pi * integrate(A_em_bb * (phi_V - phi_0), lam)
        rad_bgn_fac = np.exp(bgn_scale * dEg_debye_huckel(nc, pc, T) / Vt) if (bgn_in_rad and bgn_scale > 0.0) else 1.0
        return rad_bgn_fac * J0_rad * np.expm1(V / Vt)

    def J_gen(nc, pc):
        if not fca:
            return Jsc_0
        a_fca = alpha_fca_baker_finch(lam, nc, pc)
        a_tot = alpha + a_fca
        A_bb = (alpha / a_tot) * A_abs_fn(n, a_tot, d_m)
        if phi_diff is not None and A_diff_fn is not None:
            A_df = (alpha / a_tot) * A_diff_fn(n, a_tot, d_m)
            return Q * integrate(A_bb * phi_sun + A_df * phi_diff, lam)
        return Q * integrate(A_bb * phi_sun, lam)

    def J_of_V(V):
        nc, pc = carriers_from_V(V, ni0, T, bgn_scale=bgn_scale, Nd_minus_Na=Nd_minus_Na)
        return J_gen(nc, pc) - J_rad(V, nc, pc) - J_aug(nc, pc)

    if use_bose_einstein:
        v_hi = 0.845
    else:
        v_hi = 0.70
        while v_hi < 0.96 and J_of_V(v_hi) > 0:
            v_hi += 0.02
    Voc = brentq(J_of_V, 0.3, v_hi, xtol=xtol_v, rtol=1e-13)
    res = minimize_scalar(lambda V: -V * J_of_V(V), bounds=(0.4, Voc),
                          method="bounded", options={"xatol": xatol_mpp})
    Vmpp = float(res.x)
    Jmpp = float(J_of_V(Vmpp))
    Pmpp = Vmpp * Jmpp

    nc_sc, pc_sc = carriers_from_V(0.0, ni0, T, bgn_scale=bgn_scale, Nd_minus_Na=Nd_minus_Na)
    Jsc = float(J_gen(nc_sc, pc_sc))
    nc_mpp, pc_mpp = carriers_from_V(Vmpp, ni0, T, bgn_scale=bgn_scale, Nd_minus_Na=Nd_minus_Na)
    nc_oc, pc_oc = carriers_from_V(Voc, ni0, T, bgn_scale=bgn_scale, Nd_minus_Na=Nd_minus_Na)
    Jrad_mpp = J_rad(Vmpp, nc_mpp, pc_mpp)
    Jaug_mpp = J_aug(nc_mpp, pc_mpp)
    Jrad_oc = J_rad(Voc, nc_oc, pc_oc)
    Jaug_oc = J_aug(nc_oc, pc_oc)
    f_pr = 1.0 - (J0_rad / J0_noPR) if rad_mode == "kirchhoff" else (0.0 if rad_mode == "no_pr" else 1.0)
    dEg_mpp_meV = bgn_scale * dEg_debye_huckel(nc_mpp, pc_mpp, T) * 1e3

    return {
        "d_um": d_m * 1e6,
        "eta_pct": 100.0 * Pmpp / Pin,
        "Jsc_mAcm2": Jsc * 0.1,
        "Voc_mV": Voc * 1e3,
        "FF_pct": 100.0 * Pmpp / (Voc * Jsc),
        "Vmpp_mV": Vmpp * 1e3,
        "Jmpp_mAcm2": Jmpp * 0.1,
        "n_mpp_cm3": float(nc_mpp),
        "n_oc_cm3": float(nc_oc),
        "dEg_mpp_meV": float(dEg_mpp_meV),
        "f_rad_mpp": float(Jrad_mpp / (Jrad_mpp + Jaug_mpp)),
        "f_rad_oc": float(Jrad_oc / (Jrad_oc + Jaug_oc)),
        "f_PR_eff": float(f_pr),
        "J0_rad_mAcm2": float(J0_rad * 0.1),
        "J0_noPR_mAcm2": float(J0_noPR * 0.1),
    }


def optimize_thickness(lam, n, alpha, phi_sun, phi_0, T, ni0, Pin,
                       A_abs_fn, A_em_fn, d_min_um=0.1, d_max_um=500.0,
                       n_d=120, refine=True, **kwargs):
    d_grid = np.geomspace(d_min_um, d_max_um, n_d)
    results = [solve_single_d(lam, n, alpha, phi_sun, phi_0, d_um * 1e-6, T, ni0, Pin,
                              A_abs_fn, A_em_fn, **kwargs) for d_um in d_grid]
    etas = np.array([r["eta_pct"] for r in results])
    idx = int(np.argmax(etas))
    best = results[idx]
    if refine and 0 < idx < len(d_grid) - 1:
        lo, hi = np.log(d_grid[idx - 1]), np.log(d_grid[idx + 1])
        opt = minimize_scalar(
            lambda ld: -solve_single_d(lam, n, alpha, phi_sun, phi_0, np.exp(ld) * 1e-6,
                                       T, ni0, Pin, A_abs_fn, A_em_fn, **kwargs)["eta_pct"],
            bounds=(lo, hi), method="bounded", options={"xatol": 1e-6}
        )
        best = solve_single_d(lam, n, alpha, phi_sun, phi_0, np.exp(opt.x) * 1e-6,
                              T, ni0, Pin, A_abs_fn, A_em_fn, **kwargs)
    return best, results


def main():
    t0 = time.time()
    print("=== PC-001942 Publication-Grade Benchmark Calculation ===")

    # Provenance checksums
    files = ["ASTMG173.csv", "Green-2008.yml", "Schinke-2015.yml"]
    checksums = {fn: sha256_file(os.path.join(DATA_DIR, fn)) for fn in files}
    print("Data SHA-256 checksums:", json.dumps(checksums, indent=2))

    wl_am, g_am, d_am, Pin_g, Pin_d = load_am15g()
    print(f"AM1.5G global irradiance = {Pin_g:.6f} W/m^2, direct = {Pin_d:.6f} W/m^2, diffuse = {Pin_g - Pin_d:.6f} W/m^2")
    lam_g, n_g, k_g, a_g = load_ri("Green-2008.yml")
    lam_s, n_s, k_s, a_s = load_ri("Schinke-2015.yml")

    # Primary grid at T=300 K, Green-2008, N=8000
    T300 = 300.0
    ni300 = 9.65e9  # Altermatt et al. 2003
    lam, n, alpha, phi_glob, phi_dir, phi_diff = make_spectral_grid(
        wl_am, g_am, d_am, lam_g, n_g, a_g, n_pts=8000
    )
    global lam_global_ref
    lam_global_ref = lam
    phi_0_300 = phi_bb_lambda(lam, T300)

    # Check VRS consistency
    R0_g_300 = np.trapezoid(4.0 * np.pi * n**2 * alpha * phi_0_300, lam) * 1e-6
    ni_vrs_300 = np.sqrt(R0_g_300 / B_LOW_NIEWELT)
    print(f"VRS check Green-2008 @ 300 K: B*ni^2 = {R0_g_300:.6e} cm^-3/s, implied ni = {ni_vrs_300:.5e} cm^-3 (vs Altermatt 9.65e9)")

    out = {
        "metadata": {
            "T_primary_K": T300,
            "ni0_300K_cm3": ni300,
            "ni0_vrs_Green2008_300K_cm3": float(ni_vrs_300),
            "R0_Green2008_300K_cm3s": float(R0_g_300),
            "Pin_AM15G_Wm2": Pin_g,
            "Pin_AM15D_Wm2": Pin_d,
            "Pin_diffuse_Wm2": Pin_g - Pin_d,
            "N_lambda_primary": 8000,
            "lambda_range_nm": [280.0, 1450.0],
            "F0_MR_hex": F0_MR_HEX,
            "F0_MR_sq": F0_MR_SQ,
            "F0_MR_oblique_all": F0_MR_OBLIQUE_ALL,
            "F0_MR_sq_low": F0_MR_SQ_LOW,
            "F0_MR_hex_low": F0_MR_HEX_LOW,
            "F0_iso": F0_ISO,
            "data_sha256": checksums,
        }
    }

    # ---- 1. Historical & literature benchmark validation (T = 298.15 K = 25 C) ----
    print("\n--- 1. Literature Benchmark Reproduction (T = 298.15 K) ---")
    T298 = 298.15
    ni298 = 8.3156e9  # consistent with Quokka3 / Couderc 2014 / Altermatt 2003
    phi_0_298 = phi_bb_lambda(lam, T298)
    lam_sc, n_sc, a_sc, phi_sc, _, _ = make_spectral_grid(
        wl_am, g_am, d_am, lam_s, n_s, a_s, n_pts=8000
    )
    phi_0_sc_298 = phi_bb_lambda(lam_sc, T298)

    benchmarks = [
        ("Tiedje_1984_Auger_ni1.45e10_300K", lam, n, alpha, phi_glob, phi_0_300, A_lambert_rat, A_lambert_rat, "tiedje", 0.0, "kirchhoff", 300.0, 1.45e10),
        ("Tiedje_1984_Auger_ni9.65e9_300K", lam, n, alpha, phi_glob, phi_0_300, A_lambert_rat, A_lambert_rat, "tiedje", 0.0, "kirchhoff", 300.0, 9.65e9),
        ("Richter_2013_rat_noBGN", lam, n, alpha, phi_glob, phi_0_298, A_lambert_rat, A_lambert_rat, "richter", 0.0, "kirchhoff", T298, ni298),
        ("Richter_2013_rat_DH_BGN", lam, n, alpha, phi_glob, phi_0_298, A_lambert_rat, A_lambert_rat, "richter", 1.0, "kirchhoff", T298, ni298),
        ("Schafer_Brendel_2018_Ldiff_DH", lam, n, alpha, phi_glob, phi_0_298, A_lambert_diff_exact, A_lambert_diff_exact, "richter", 1.0, "kirchhoff", T298, ni298),
        ("Niewelt_2022_Green08_Ldiff_DH", lam, n, alpha, phi_glob, phi_0_298, A_lambert_diff_exact, A_lambert_diff_exact, "niewelt", 1.0, "kirchhoff", T298, ni298),
        ("Niewelt_2022_Schinke15_Ldiff_DH", lam_sc, n_sc, a_sc, phi_sc, phi_0_sc_298, A_lambert_diff_exact, A_lambert_diff_exact, "niewelt", 1.0, "kirchhoff", T298, ni298),
        ("Niewelt_2022_Schinke15_Lspec_DH", lam_sc, n_sc, a_sc, phi_sc, phi_0_sc_298, A_lambert_spec_exact, A_lambert_spec_exact, "niewelt", 1.0, "kirchhoff", T298, ni298),
        ("Niewelt_2022_Schinke15_Lrat_DH", lam_sc, n_sc, a_sc, phi_sc, phi_0_sc_298, A_lambert_rat, A_lambert_rat, "niewelt", 1.0, "kirchhoff", T298, ni298),
    ]
    out["benchmarks_298K"] = {}
    for label, lm, nn, aa, ps, p0, Aabs, Aem, am, bgn, rm, Tb, nib in benchmarks:
        best, _ = optimize_thickness(lm, nn, aa, ps, p0, Tb, nib, Pin_g,
                                     Aabs, Aem, d_min_um=10, d_max_um=300, n_d=80,
                                     aug_model=am, bgn_scale=bgn, rad_mode=rm)
        out["benchmarks_298K"][label] = best
        print(f"  {label:33s}: eta={best['eta_pct']:6.3f}% d={best['d_um']:6.2f}um "
              f"Jsc={best['Jsc_mAcm2']:5.2f} Voc={best['Voc_mV']:6.2f}mV FF={best['FF_pct']:5.2f}%")

    # ---- 2. Main Light-Trapping Hierarchy at T = 300 K (Niewelt 2022 + DH BGN + Green 2008) ----
    print("\n--- 2. Main Light-Trapping & Angular Emittance Models (T = 300 K, Niewelt 2022 + DH BGN) ---")
    A_s102 = make_hemi_avg_oblique_s102(128)
    A_2p_hemi = make_hemi_avg_planar_double_pass(128)

    main_models = [
        # (name, A_abs_fn, A_em_fn, rad_mode, rad_scale, description)
        ("single_pass", A_single_pass, A_single_pass, "kirchhoff", 1.0, "1 - exp(-alpha d), planar ideal AR"),
        ("double_pass", A_double_pass, A_double_pass, "kirchhoff", 1.0, "1 - exp(-2 alpha d), rear mirror"),
        ("MR_hex_low_iso", A_ub_factor(F0_MR_HEX_LOW), A_ub_factor(F0_MR_HEX_LOW), "kirchhoff", 1.0, "Hex symmetric low-coupling 4pi/(3sqrt3) n^2"),
        ("MR_sq_low_iso", A_ub_factor(F0_MR_SQ_LOW), A_ub_factor(F0_MR_SQ_LOW), "kirchhoff", 1.0, "Square symmetric low-coupling pi n^2"),
        ("MR_oblique_all_iso", A_ub_factor(F0_MR_OBLIQUE_ALL), A_ub_factor(F0_MR_OBLIQUE_ALL), "kirchhoff", 1.0, "All-angle no-diffraction 2pi/sqrt3 n^2"),
        ("Lambert_rat", A_lambert_rat, A_lambert_rat, "kirchhoff", 1.0, "Rational Lambertian 4n^2 alpha d / (1 + 4n^2 alpha d)"),
        ("Lambert_spec_exact", A_lambert_spec_exact, A_lambert_spec_exact, "kirchhoff", 1.0, "Green 2002 exact Lambertian front + specular rear"),
        ("Lambert_diff_exact", A_lambert_diff_exact, A_lambert_diff_exact, "kirchhoff", 1.0, "Green 2002 exact Lambertian front + diffuse rear"),
        ("Iso_4n2_ub", A_ub_factor(F0_ISO), A_ub_factor(F0_ISO), "kirchhoff", 1.0, "Isotropic scattering upper bound 1 - exp(-4 n^2 alpha d)"),
        ("MR_cc_isoEm", A_cc_factor(F0_MR_HEX), A_cc_factor(F0_MR_HEX), "kirchhoff", 1.0, "Multi-resonant critical coupling tanh(F_ub alpha d / 2), iso em"),
        ("MR_cc_4n2Em", A_cc_factor(F0_MR_HEX), A_ub_factor(F0_ISO), "kirchhoff", 1.0, "Multi-resonant critical coupling, 4n^2 bulk-DOS-capped em"),
        ("MR_eta_r_0.5_isoEm", A_overcoupled_eq5(F0_MR_HEX, 0.5), A_overcoupled_eq5(F0_MR_HEX, 0.5), "kirchhoff", 1.0, "Collin-Giteau Eq.(5) eta_r=0.5, iso em"),
        ("MR_sq_ub_isoEm", A_ub_factor(F0_MR_SQ), A_ub_factor(F0_MR_SQ), "kirchhoff", 1.0, "Square lattice MR upper bound 4pi n^2, iso em"),
        ("MR_sq_ub_4n2Em", A_ub_factor(F0_MR_SQ), A_ub_factor(F0_ISO), "kirchhoff", 1.0, "Square lattice MR upper bound 4pi n^2, 4n^2 em"),
        # Primary Collin-Giteau hexagonal upper bound across ALL angular emittance models:
        ("MR_hex_E1_isoUb", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), "kirchhoff", 1.0, "E1: Isotropic A_ub emittance (F_em=14.51 n^2; violates sum rule)"),
        ("MR_hex_E2_4n2Cap", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_ISO), "kirchhoff", 1.0, "E2: Isotropic scattering bound 1-exp(-4n^2 alpha d) emittance"),
        ("MR_hex_E2b_min1_4n2", A_ub_factor(F0_MR_HEX), A_bulk_dos_cap, "kirchhoff", 1.0, "E2b: Hard bulk-DOS energy-conservation cap min(1, 4n^2 alpha d)"),
        ("MR_hex_E3_LdiffEm", A_ub_factor(F0_MR_HEX), A_lambert_diff_exact, "kirchhoff", 1.0, "E3: Exact Lambertian hemispherical emittance"),
        ("MR_hex_E3r_LratEm", A_ub_factor(F0_MR_HEX), A_lambert_rat, "kirchhoff", 1.0, "E3r: Rational Lambertian hemispherical emittance"),
        ("MR_hex_E4_S102Hemi", A_ub_factor(F0_MR_HEX), A_s102, "kirchhoff", 1.0, "E4: Oblique-falloff ansatz using CG24 Eq.(S102)"),
        ("MR_hex_E6_2pHemi", A_ub_factor(F0_MR_HEX), A_2p_hemi, "kirchhoff", 1.0, "E6: Planar double-pass hemispherical background emittance"),
        ("MR_hex_E7_noPR", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), "no_pr", 1.0, "E7: Bulk radiative rate with NO photon recycling (f_PR=0)"),
        ("MR_hex_E_BB1200", A_ub_factor(F0_MR_HEX), make_A_step_bb(1200e-9), "kirchhoff", 1.0, "Stress test: LDOS-violating step blackbody A_em=1 (lambda<=1200 nm)"),
        ("MR_hex_E0_pureAuger", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), "none", 0.0, "E0: Pure Auger ceiling (J_rad=0, theta_0->0 limit)"),
    ]

    out["main_300K"] = {}
    curve_models = {}
    for name, Aabs, Aem, rm, rs, desc in main_models:
        d_max = 1000.0 if name in ("single_pass", "double_pass") else 500.0
        best, curve = optimize_thickness(
            lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g,
            Aabs, Aem, d_min_um=0.1, d_max_um=d_max, n_d=140,
            aug_model="niewelt", bgn_scale=1.0, rad_mode=rm, rad_scale=rs
        )
        best["description"] = desc
        out["main_300K"][name] = best
        if name in ("double_pass", "Lambert_rat", "Lambert_diff_exact", "Iso_4n2_ub",
                    "MR_cc_isoEm", "MR_hex_E1_isoUb", "MR_hex_E2_4n2Cap",
                    "MR_hex_E6_2pHemi", "MR_hex_E7_noPR", "MR_hex_E0_pureAuger"):
            curve_models[name] = curve
        print(f"  {name:22s}: eta={best['eta_pct']:6.3f}% d={best['d_um']:7.3f}um "
              f"Jsc={best['Jsc_mAcm2']:5.2f} Voc={best['Voc_mV']:6.2f}mV FF={best['FF_pct']:5.2f}% "
              f"n_mpp={best['n_mpp_cm3']:.2e} dEg={best['dEg_mpp_meV']:4.2f}meV "
              f"frad={best['f_rad_mpp']:.3f} fPR={best['f_PR_eff']:+.3f}")

    # ---- 3. Angular cone sweep for E5: A_em = sin^2(theta_0) * A_ub ----
    print("\n--- 3. Angle-Selective Emission Cone Sweep (E5: A_em = sin^2(theta_0) * A_ub) ---")
    out["angle_cone_sweep"] = []
    for th_deg in [0.27, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 30.0, 45.0, 64.8, 90.0]:
        s2 = float(np.sin(np.deg2rad(th_deg))**2)
        best, _ = optimize_thickness(
            lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g,
            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX),
            d_min_um=0.1, d_max_um=100.0, n_d=120,
            aug_model="niewelt", bgn_scale=1.0, rad_mode="kirchhoff", rad_scale=s2
        )
        best["theta_0_deg"] = th_deg
        best["sin2_theta_0"] = s2
        out["angle_cone_sweep"].append(best)
        print(f"  theta_0={th_deg:5.2f} deg (sin^2={s2:.3e}): eta={best['eta_pct']:6.3f}% "
              f"d={best['d_um']:6.3f}um Voc={best['Voc_mV']:6.2f}mV FF={best['FF_pct']:5.2f}% frad={best['f_rad_mpp']:.4f}")

    # ---- 4. Comprehensive Sensitivity Analysis (for E1 & E2 at T=300 K) ----
    print("\n--- 4. Sensitivity Analysis (MR_hex E1 & E2) ---")
    sens = {}
    sens_cases = [
        # label, lm, nn, aa, ps, p0, T, ni, Pin, aug_m, aug_sc, bgn_sc, Nd_Na, fca, use_be, pdiff, Adiff
        ("no_BGN", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 0.0, 0.0, False, False, None, None),
        ("DH_0.88_SchenkMatch", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 0.88, 0.0, False, False, None, None),
        ("Richter_2012_Auger", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "richter", 1.0, 1.0, 0.0, False, False, None, None),
        ("Richter_2012_noBGN", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "richter", 1.0, 0.0, 0.0, False, False, None, None),
        ("Tiedje_1984_Auger", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "tiedje", 1.0, 1.0, 0.0, False, False, None, None),
        ("Niewelt_minus20pct", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 0.8, 1.0, 0.0, False, False, None, None),
        ("Niewelt_plus20pct", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.2, 1.0, 0.0, False, False, None, None),
        ("FCA_BakerFinch2014", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, True, False, None, None),
        ("Schinke_2015_at_300K", lam_sc, n_sc, a_sc, phi_sc, phi_bb_lambda(lam_sc, T300), T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("T_298.15K_25C", lam, n, alpha, phi_glob, phi_0_298, T298, ni298, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("ni0_VRS_9.641e9", lam, n, alpha, phi_glob, phi_0_300, T300, float(ni_vrs_300), Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("ni0_1.00e10", lam, n, alpha, phi_glob, phi_0_300, T300, 1.00e10, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("Pin_norm_1000Wm2", lam, n, alpha, phi_glob * (1000.0 / Pin_g), phi_0_300, T300, ni300, 1000.0, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("Bose_Einstein_rad", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, True, None, None),
        ("AM15D_direct_only", lam, n, alpha, phi_dir, phi_0_300, T300, ni300, Pin_d, "niewelt", 1.0, 1.0, 0.0, False, False, None, None),
        ("Dir_MR_plus_Diff_4n2", lam, n, alpha, phi_dir, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, phi_diff, A_ub_factor(F0_ISO)),
        ("Dir_MR_plus_Diff_Ldiff", lam, n, alpha, phi_dir, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, phi_diff, A_lambert_diff_exact),
        ("p_doped_1e16", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, -1.0e16, False, False, None, None),
        ("n_doped_1e16", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, +1.0e16, False, False, None, None),
        ("p_doped_1Ohmcm_1.5e16", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, -1.5e16, False, False, None, None),
        ("n_doped_1Ohmcm_4.9e15", lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g, "niewelt", 1.0, 1.0, +4.9e15, False, False, None, None),
    ]
    # Also cutoff 1200 nm sensitivity
    lam_1200, n_1200, a_1200, p_1200, _, _ = make_spectral_grid(
        wl_am, g_am, d_am, lam_g, n_g, a_g, n_pts=8000, lam_max=1200e-9
    )
    # Step check for Bose-Einstein safeguard: skip BE if Voc would exceed 0.844 V
    sens_cases.append(("cutoff_1200nm", lam_1200, n_1200, a_1200, p_1200, phi_bb_lambda(lam_1200, T300),
                       T300, ni300, Pin_g, "niewelt", 1.0, 1.0, 0.0, False, False, None, None))

    for (lbl, lm, nn, aa, ps, p0, T, ni, Pin, am, asc, bgn, NdNa, fca, ube, pdiff, Adiff) in sens_cases:
        sens[lbl] = {}
        for em_lbl, Aem in [("E1_isoUb", A_ub_factor(F0_MR_HEX)), ("E2_4n2Cap", A_ub_factor(F0_ISO))]:
            best, _ = optimize_thickness(
                lm, nn, aa, ps, p0, T, ni, Pin,
                A_ub_factor(F0_MR_HEX), Aem,
                d_min_um=1.0, d_max_um=100.0, n_d=100,
                aug_model=am, aug_scale=asc, bgn_scale=bgn,
                Nd_minus_Na=NdNa, fca=fca, use_bose_einstein=ube,
                phi_diff=pdiff, A_diff_fn=Adiff
            )
            sens[lbl][em_lbl] = best
        e1, e2 = sens[lbl]["E1_isoUb"], sens[lbl]["E2_4n2Cap"]
        print(f"  {lbl:24s} | E1: {e1['eta_pct']:6.3f}% ({e1['d_um']:5.2f}um) | E2: {e2['eta_pct']:6.3f}% ({e2['d_um']:5.2f}um)")
    # Rigid BGN edge-shift stress test on J_rad (no offsetting J_sc shift)
    sens["rigid_BGN_in_Jrad"] = {}
    for em_lbl, Aem in [("E1_isoUb", A_ub_factor(F0_MR_HEX)), ("E2_4n2Cap", A_ub_factor(F0_ISO))]:
        best, _ = optimize_thickness(
            lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g,
            A_ub_factor(F0_MR_HEX), Aem, d_min_um=1.0, d_max_um=100.0, n_d=100,
            aug_model="niewelt", bgn_scale=1.0, bgn_in_rad=True
        )
        sens["rigid_BGN_in_Jrad"][em_lbl] = best
    print(f"  {'rigid_BGN_in_Jrad':24s} | E1: {sens['rigid_BGN_in_Jrad']['E1_isoUb']['eta_pct']:6.3f}% ({sens['rigid_BGN_in_Jrad']['E1_isoUb']['d_um']:5.2f}um) | E2: {sens['rigid_BGN_in_Jrad']['E2_4n2Cap']['eta_pct']:6.3f}% ({sens['rigid_BGN_in_Jrad']['E2_4n2Cap']['d_um']:5.2f}um)")
    out["sensitivity"] = sens

    # ---- 4b. Check Collin & Giteau J_sc matching claim (12, 42, 100 um) ----
    print("\n--- 4b. Equal-Jsc Thickness Check (Collin & Giteau 2024 p. 7) ---")
    def jsc_of(Afn, d_um):
        return 0.1 * Q * np.trapezoid(Afn(n, alpha, d_um * 1e-6) * phi_glob, lam)
    jsc_L100 = jsc_of(A_lambert_rat, 100.0)
    jsc_Ldiff100 = jsc_of(A_lambert_diff_exact, 100.0)
    d_mr_match = brentq(lambda d: jsc_of(A_ub_factor(F0_MR_HEX), d) - jsc_L100, 1.0, 100.0)
    d_iso_match = brentq(lambda d: jsc_of(A_ub_factor(F0_ISO), d) - jsc_L100, 1.0, 100.0)
    d_mr_1200 = 0.1 * Q * np.trapezoid(A_ub_factor(F0_MR_HEX)(n_1200, a_1200, 12e-6) * p_1200, lam_1200)
    out["equal_jsc_check"] = {
        "Jsc_Lambert_rat_100um": float(jsc_L100),
        "Jsc_Lambert_diff_100um": float(jsc_Ldiff100),
        "d_MR_matching_L100_um": float(d_mr_match),
        "d_iso4n2_matching_L100_um": float(d_iso_match),
        "Jsc_MR_12um_1200nm": float(d_mr_1200),
    }
    print(f"  Jsc(L_rat, 100um) = {jsc_L100:.3f} mA/cm^2 (L_diff: {jsc_Ldiff100:.3f})")
    print(f"  Matched at d_MR = {d_mr_match:.2f} um, d_iso = {d_iso_match:.2f} um")

    # ---- 4c. Photon recycling crossover thickness for E1 (f_PR < 0 violation!) ----
    def fpr_E1(d_um):
        d = d_um * 1e-6
        J0_em = Q * np.pi * np.trapezoid(A_ub_factor(F0_MR_HEX)(n, alpha, d) * phi_0_300, lam)
        J0_no = Q * d * np.trapezoid(4.0 * np.pi * n**2 * alpha * phi_0_300, lam)
        return 1.0 - J0_em / J0_no
    d_cross_fpr0 = brentq(fpr_E1, 1.0, 200.0)
    out["E1_fPR_zero_crossover_um"] = float(d_cross_fpr0)
    out["E1_fPR_samples"] = {str(d): float(fpr_E1(d)) for d in [0.1, 1, 5, 10, 16, 30, 50, 100, 200]}
    print(f"  E1 f_PR = 0 crossover at d = {d_cross_fpr0:.2f} um; f_PR(1 um) = {fpr_E1(1.0):.3f}, f_PR(16 um) = {fpr_E1(16.0):.3f}")

    # ---- 4d. Check thin-film f_PR for E2 and E4 weak-absorption enhancement factor ----
    xg, wg = np.polynomial.legendre.leggauss(256)
    u = 0.5 * (xg + 1.0)
    w = 2.0 * u * (0.5 * wg)
    F0_S102_weak = float(np.sum(w * F0_MR_HEX / (1.0 + u)**2))
    F0_2p_hemi_weak = float(2.0 * 3.53**2 * (1.0 - np.sqrt(1.0 - 1.0 / 3.53**2)))
    out["weak_abs_hemispherical_factors"] = {
        "E1_F_em_over_n2": float(F0_MR_HEX),
        "E2_F_em_over_n2": float(F0_ISO),
        "E4_S102_F_em_over_n2": F0_S102_weak,
        "E4_S102_exact_formula": float((16.0 * np.pi / np.sqrt(3.0)) * (np.log(2.0) - 0.5)),
        "E6_2p_hemi_F_em_at_n353": F0_2p_hemi_weak,
        "E1_over_bulk_DOS_ratio": float(F0_MR_HEX / F0_ISO),
    }
    print(f"  Weak-abs F_em/n^2: E1={F0_MR_HEX:.4f}, E4(S102)={F0_S102_weak:.4f}, E2={F0_ISO:.4f}, ratio E1/E2={F0_MR_HEX/F0_ISO:.4f}")

    # ---- 5. Rigorous Quadrature & Grid Convergence Study ----
    print("\n--- 5. Quadrature & Grid Convergence Study (MR_hex E1 & E2 at fixed d=16.5 um + opt) ---")
    conv = {"wavelength": [], "angular_E4": [], "voltage_tol": [], "thickness_grid": []}
    d_fix = 16.5e-6
    for Nl in [500, 1000, 2000, 4000, 8000, 16000]:
        lm, nn, aa, ps, _, _ = make_spectral_grid(wl_am, g_am, d_am, lam_g, n_g, a_g, n_pts=Nl)
        p0 = phi_bb_lambda(lm, T300)
        r1 = solve_single_d(lm, nn, aa, ps, p0, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX))
        r2 = solve_single_d(lm, nn, aa, ps, p0, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_ISO))
        conv["wavelength"].append({"N_lambda": Nl, "grid": "uniform_lambda_loglinear",
                                   "E1_eta": r1["eta_pct"], "E1_Jsc": r1["Jsc_mAcm2"], "E1_Voc": r1["Voc_mV"],
                                   "E2_eta": r2["eta_pct"], "E2_Voc": r2["Voc_mV"]})
        print(f"  N_lam={Nl:5d} (loglin): E1 eta={r1['eta_pct']:.6f}% Jsc={r1['Jsc_mAcm2']:.5f} Voc={r1['Voc_mV']:.4f}mV | E2 eta={r2['eta_pct']:.6f}%")

    # Also Simpson & uniform-energy & linear-alpha checks at N=8000
    for tag, gm, im, qr in [
        ("uniform_lambda_simpson", "uniform_lambda", "log_linear", "simpson"),
        ("uniform_energy_trapezoid", "uniform_energy", "log_linear", "trapezoid"),
        ("uniform_lambda_linear_alpha", "uniform_lambda", "linear", "trapezoid"),
    ]:
        lm, nn, aa, ps, _, _ = make_spectral_grid(wl_am, g_am, d_am, lam_g, n_g, a_g, n_pts=8000,
                                                  interp_mode=im, grid_mode=gm)
        p0 = phi_bb_lambda(lm, T300)
        r1 = solve_single_d(lm, nn, aa, ps, p0, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), quad_rule=qr)
        r2 = solve_single_d(lm, nn, aa, ps, p0, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_ISO), quad_rule=qr)
        conv["wavelength"].append({"N_lambda": 8000, "grid": tag,
                                   "E1_eta": r1["eta_pct"], "E1_Jsc": r1["Jsc_mAcm2"], "E1_Voc": r1["Voc_mV"],
                                   "E2_eta": r2["eta_pct"], "E2_Voc": r2["Voc_mV"]})
        print(f"  N_lam= 8000 ({tag:27s}): E1 eta={r1['eta_pct']:.6f}% Jsc={r1['Jsc_mAcm2']:.5f} | E2 eta={r2['eta_pct']:.6f}%")

    # Angular quadrature convergence for E4
    for Nt in [16, 32, 64, 128, 256]:
        r4 = solve_single_d(lam, n, alpha, phi_glob, phi_0_300, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), make_hemi_avg_oblique_s102(Nt))
        conv["angular_E4"].append({"N_theta": Nt, "eta_pct": r4["eta_pct"], "Voc_mV": r4["Voc_mV"], "J0_rad": r4["J0_rad_mAcm2"]})
        print(f"  N_theta={Nt:3d} (E4): eta={r4['eta_pct']:.8f}% Voc={r4['Voc_mV']:.6f}mV J0={r4['J0_rad_mAcm2']:.8e}")

    # Voltage tolerance convergence
    for tol in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]:
        r1 = solve_single_d(lam, n, alpha, phi_glob, phi_0_300, d_fix, T300, ni300, Pin_g,
                            A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), xtol_v=tol, xatol_mpp=tol)
        conv["voltage_tol"].append({"tol_V": tol, "eta_pct": r1["eta_pct"], "Vmpp_mV": r1["Vmpp_mV"], "Voc_mV": r1["Voc_mV"]})

    # Independent brute-force V grid check
    v_bf = np.linspace(0.60, 0.80, 2001)
    Vt = KB * T300 / Q
    Jsc_bf = Q * np.trapezoid(A_ub_factor(F0_MR_HEX)(n, alpha, d_fix) * phi_glob, lam)
    J0_bf = Q * np.pi * np.trapezoid(A_ub_factor(F0_MR_HEX)(n, alpha, d_fix) * phi_0_300, lam)
    p_bf = []
    for V in v_bf:
        nc, pc = carriers_from_V(V, ni300, T300, 1.0)
        p_bf.append(V * (Jsc_bf - J0_bf * np.expm1(V / Vt) - j_aug_niewelt(nc, pc, d_fix, ni300)))
    eta_bf = 100.0 * float(np.max(p_bf)) / Pin_g
    vmpp_bf = float(v_bf[int(np.argmax(p_bf))]) * 1e3
    conv["brute_force_V_check"] = {"dV_V": 1e-4, "eta_pct": eta_bf, "Vmpp_mV": vmpp_bf}
    print(f"  Brute-force V check (dV=0.1mV): eta={eta_bf:.6f}%, Vmpp={vmpp_bf:.2f}mV")

    # Thickness grid convergence (with & without continuous refinement)
    for Nd in [50, 100, 200, 400]:
        b1, _ = optimize_thickness(lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g,
                                   A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX),
                                   d_min_um=0.1, d_max_um=500.0, n_d=Nd, refine=False)
        b1r, _ = optimize_thickness(lam, n, alpha, phi_glob, phi_0_300, T300, ni300, Pin_g,
                                    A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX),
                                    d_min_um=0.1, d_max_um=500.0, n_d=Nd, refine=True)
        conv["thickness_grid"].append({"N_d": Nd, "raw_d_um": b1["d_um"], "raw_eta": b1["eta_pct"],
                                       "refined_d_um": b1r["d_um"], "refined_eta": b1r["eta_pct"]})
        print(f"  N_d={Nd:3d}: raw ({b1['d_um']:.3f}um, {b1['eta_pct']:.6f}%) | refined ({b1r['d_um']:.4f}um, {b1r['eta_pct']:.6f}%)")

    # Fine-resolution check beyond primary: N_lambda=16000 + N_d=280 + refined
    lm16, n16, a16, p16, _, _ = make_spectral_grid(wl_am, g_am, d_am, lam_g, n_g, a_g, n_pts=16000)
    p0_16 = phi_bb_lambda(lm16, T300)
    b16_E1, _ = optimize_thickness(lm16, n16, a16, p16, p0_16, T300, ni300, Pin_g,
                                   A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX),
                                   d_min_um=0.1, d_max_um=500.0, n_d=280, refine=True)
    b16_E2, _ = optimize_thickness(lm16, n16, a16, p16, p0_16, T300, ni300, Pin_g,
                                   A_ub_factor(F0_MR_HEX), A_ub_factor(F0_ISO),
                                   d_min_um=0.1, d_max_um=500.0, n_d=280, refine=True)
    conv["finer_beyond_primary"] = {"N_lambda": 16000, "N_d": 280, "E1": b16_E1, "E2": b16_E2}
    print(f"  Finer (N_lam=16000, N_d=280): E1={b16_E1['eta_pct']:.6f}% @ {b16_E1['d_um']:.4f}um | E2={b16_E2['eta_pct']:.6f}% @ {b16_E2['d_um']:.4f}um")
    out["convergence"] = conv

    # ---- 6. Selected thickness table (0.1 to 500 um) for primary models ----
    sel_d = [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 12.0, 15.0, 16.0, 17.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0]
    out["selected_thickness_table"] = {}
    for name, Aabs, Aem, rm, rs in [
        ("Lambert_rat", A_lambert_rat, A_lambert_rat, "kirchhoff", 1.0),
        ("Lambert_diff_exact", A_lambert_diff_exact, A_lambert_diff_exact, "kirchhoff", 1.0),
        ("Iso_4n2_ub", A_ub_factor(F0_ISO), A_ub_factor(F0_ISO), "kirchhoff", 1.0),
        ("MR_cc_isoEm", A_cc_factor(F0_MR_HEX), A_cc_factor(F0_MR_HEX), "kirchhoff", 1.0),
        ("MR_hex_E1_isoUb", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), "kirchhoff", 1.0),
        ("MR_hex_E2_4n2Cap", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_ISO), "kirchhoff", 1.0),
        ("MR_hex_E0_pureAuger", A_ub_factor(F0_MR_HEX), A_ub_factor(F0_MR_HEX), "none", 0.0),
    ]:
        out["selected_thickness_table"][name] = [
            solve_single_d(lam, n, alpha, phi_glob, phi_0_300, d_um * 1e-6, T300, ni300, Pin_g,
                           Aabs, Aem, aug_model="niewelt", bgn_scale=1.0, rad_mode=rm, rad_scale=rs)
            for d_um in sel_d
        ]

    # Save JSON and CSV curves
    out_json = os.path.join(DATA_DIR, "results_all.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)

    out_csv = os.path.join(DATA_DIR, "curves_summary.csv")
    d_csv = np.geomspace(0.1, 500.0, 140)
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        cols = ["d_um"]
        for mname in curve_models:
            cols += [f"{mname}_eta", f"{mname}_Jsc", f"{mname}_Voc_mV", f"{mname}_FF", f"{mname}_frad", f"{mname}_fPR"]
        w.writerow(cols)
        for i, d_um in enumerate(d_csv):
            row = [f"{d_um:.6g}"]
            for mname, curve in curve_models.items():
                # Interpolate if curve max differed (double_pass went to 1000 um)
                r = solve_single_d(
                    lam, n, alpha, phi_glob, phi_0_300, d_um * 1e-6, T300, ni300, Pin_g,
                    dict((m[0], m[1]) for m in main_models)[mname],
                    dict((m[0], m[2]) for m in main_models)[mname],
                    aug_model="niewelt", bgn_scale=1.0,
                    rad_mode=dict((m[0], m[3]) for m in main_models)[mname],
                    rad_scale=dict((m[0], m[4]) for m in main_models)[mname],
                )
                row += [f"{r['eta_pct']:.5f}", f"{r['Jsc_mAcm2']:.4f}", f"{r['Voc_mV']:.3f}",
                        f"{r['FF_pct']:.4f}", f"{r['f_rad_mpp']:.5f}", f"{r['f_PR_eff']:.5f}"]
            w.writerow(row)

    # Generate publication-quality figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axes[0, 0]
    plot_specs = [
        ("MR_hex_E0_pureAuger", "MR UB, pure Auger ($J_{\\mathrm{rad}}=0$)", "#8b0000", "--"),
        ("MR_hex_E2_4n2Cap", "MR UB, E2 ($4n^2$-capped em.)", "#d62728", "-"),
        ("MR_hex_E1_isoUb", "MR UB, E1 (isotropic $A_{\\mathrm{ub}}$ em.)", "#ff7f0e", "-."),
        ("MR_cc_isoEm", "MR critical coupling ($\\tanh$)", "#9467bd", ":"),
        ("Iso_4n2_ub", "Isotropic UB ($1-e^{-4n^2\\alpha d}$)", "#2ca02c", "-"),
        ("Lambert_diff_exact", "Lambertian exact (Green 2002)", "#1f77b4", "-"),
        ("Lambert_rat", "Lambertian rational ($4n^2$)", "#1f77b4", "--"),
        ("double_pass", "Double-pass planar ($2\\alpha d$)", "#7f7f7f", "-"),
    ]
    data_csv = np.genfromtxt(out_csv, delimiter=",", names=True)
    d_p = data_csv["d_um"]
    for key, lbl, col, ls in plot_specs:
        ax.semilogx(d_p, data_csv[f"{key}_eta"], label=lbl, color=col, linestyle=ls, lw=1.7)
    ax.set_xlim(0.2, 500)
    ax.set_ylim(18, 32)
    ax.set_xlabel("Silicon thickness $d$ ($\\mu$m)")
    ax.set_ylabel("Max efficiency $\\eta_{\\max}$ (%)")
    ax.set_title("(a) Efficiency vs. thickness (300 K, Niewelt 2022 + DH BGN)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.2, loc="lower right")

    ax = axes[0, 1]
    for key, lbl, col, ls in plot_specs[:6]:
        ax.semilogx(d_p, data_csv[f"{key}_Voc_mV"], label=lbl, color=col, linestyle=ls, lw=1.7)
    ax.set_xlim(0.2, 500)
    ax.set_xlabel("Silicon thickness $d$ ($\\mu$m)")
    ax.set_ylabel("Open-circuit voltage $V_{\\mathrm{oc}}$ (mV)")
    ax.set_title("(b) $V_{\\mathrm{oc}}$ vs. thickness")
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[1, 0]
    for key, lbl, col, ls in [
        ("MR_hex_E1_isoUb", "E1 (isotropic $A_{\\mathrm{ub}}$ em.)", "#ff7f0e", "-."),
        ("MR_hex_E2_4n2Cap", "E2 ($4n^2$-capped em.)", "#d62728", "-"),
        ("MR_cc_isoEm", "MR CC (iso em.)", "#9467bd", ":"),
        ("Lambert_diff_exact", "Lambertian exact", "#1f77b4", "-"),
    ]:
        ax.semilogx(d_p, data_csv[f"{key}_fPR"], label=lbl, color=col, linestyle=ls, lw=1.7)
    ax.axhline(0.0, color="k", lw=1.0, ls="--")
    ax.set_xlim(0.2, 500)
    ax.set_ylim(-2.8, 1.0)
    ax.set_xlabel("Silicon thickness $d$ ($\\mu$m)")
    ax.set_ylabel("Effective photon recycling $f_{\\mathrm{PR}}$")
    ax.set_title("(c) Effective $f_{\\mathrm{PR}}$ (E1 < 0 violates bulk-DOS sum rule)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.5, loc="lower right")

    ax = axes[1, 1]
    ths = [x["theta_0_deg"] for x in out["angle_cone_sweep"]]
    etas_th = [x["eta_pct"] for x in out["angle_cone_sweep"]]
    dopts_th = [x["d_um"] for x in out["angle_cone_sweep"]]
    ax.semilogx(ths, etas_th, "o-", color="#d62728", lw=1.8, label="$\\eta_{\\max}$ (E5)")
    ax.axhline(out["main_300K"]["MR_hex_E2_4n2Cap"]["eta_pct"], color="#2ca02c", ls="--", lw=1.3, label="E2 ($4n^2$-capped)")
    ax.axhline(out["main_300K"]["MR_hex_E0_pureAuger"]["eta_pct"], color="#8b0000", ls=":", lw=1.3, label="E0 (pure Auger)")
    ax.set_xlabel("Emission cone half-angle $\\theta_0$ (deg)")
    ax.set_ylabel("Optimal efficiency $\\eta_{\\max}$ (%)")
    ax.set_title("(d) Angular emittance dependence ($A_{\\mathrm{em}}=\\sin^2\\theta_0\\,A_{\\mathrm{ub}}$)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.8, loc="lower left")

    fig.tight_layout()
    fig_path = os.path.join(BASE_DIR, "benchmark_plots.png")
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)

    print(f"\nSaved {out_json}, {out_csv}, and {fig_path}")
    print(f"Elapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
