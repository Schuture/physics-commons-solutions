"""Fast, complete head-to-head EFT analysis for SU(3) with N_f = 8 fundamental Dirac fermions.

Covers:
  - Part A: Benchmark reproduction (arXiv:2305.03665, 2401.00267, 2512.16863)
  - Part B: Exact parameter-free Linear Sigma EFT (1809.02624) sum-rule test (Tab. IX, VIII, + g6 check)
  - Part C: Head-to-head global fits on LSD-25 (25 pts) and LSD-29 (29 pts, all 9 finite-k^2 I=2 ensembles)
            plus FV-input sensitivity check and Delta profile likelihood
  - Part D: Full LSD-39 fits (including M_a0, F_a0; typo fixed at m_q=0.00500) with dynamical a_0
            (corrected Eq. 14 vs published typo Eq. 14!) and mdCFT / LSM-O1
  - Part E: Diagnostics proving WHY LSM-gen fails (F_S ablation, free kappa_S, g6 sigma^6, msig^2 sign,
            power-counting/loop-expansion ratios, and Golterman-Shamir 2407.15606 diagnostics)
  - Part F: Cross-action verification on LatKMI HISQ N_f=8 (1610.07011 + 2505.08658 v2 m_f=0.009)
            across 4 mass cutoffs m_f <= {0.02, 0.03, 0.04, 0.06} + asymmetric-error sensitivity
  - Part G: Predictions with propagated MC uncertainties for unmeasured discriminating observables:
            M_pi a^{I=0}, M_pi r^{I=2}, scalar form factor F_S^pi(q^2), <r^2>_S^pi, pole residue,
            and VMD / KSRF summary for F_V^pi(q^2) using arXiv:2609.35371.
  - Part H: Leave-one-mass-out stability check for dEFT(V_Delta), dChPT(Delta=4), and LSM-gen-O3.

Command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013772/run_analysis.py
"""
import json
import math
import pathlib
import time
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.stats import chi2 as chi2_dist

from data_nf8 import (
    NF, LSD_TAB9, LSD_TAB8_STAT, LSD_SCAT_ALL9, LSD_SCAT_LARGEST5,
    LATKMI_DATA, LATKMI_2026_S,
)

# ---------------------------------------------------------------------------
# Fast exact forward models
# ---------------------------------------------------------------------------

def solve_deft_r(am, y, Bpi, Delta, fpi2, r_f2, md2_fd2, nf=NF):
    """Solve Eq. (5) of arXiv:2305.03665 for r = F_d / f_d > 1."""
    fd2 = fpi2 / r_f2
    rhs = y * nf * r_f2 * (2.0 * Bpi * am) / (2.0 * fd2 * md2_fd2)
    if rhs <= 0.0:
        return 1.0
    p = 4.0 - Delta
    my = 4.0 - y

    def lhs(r):
        if abs(p) < 1e-6:
            return (r ** my) * math.log(r)
        return (r ** my) * (1.0 - r ** (-p)) / p

    hi = 2.0
    while lhs(hi) < rhs and hi < 1e12:
        hi *= 2.0
    if lhs(hi) < rhs:
        return float("nan")
    return brentq(lambda r: lhs(r) - rhs, 1.0, hi, xtol=1e-13, rtol=1e-13)


def deft_obs(am, y, Bpi, Delta, fpi2, r_f2, md2_fd2, nf=NF):
    if fpi2 <= 0 or r_f2 <= 0 or md2_fd2 <= 0 or Bpi <= 0 or y <= 0 or y >= 4.0 or Delta <= 0.0:
        return None
    r = solve_deft_r(am, y, Bpi, Delta, fpi2, r_f2, md2_fd2, nf=nf)
    if not math.isfinite(r):
        return None
    p = 4.0 - Delta
    Fpi = math.sqrt(fpi2) * r
    Mpi2 = 2.0 * Bpi * am * (r ** (y - 2.0))
    if Mpi2 <= 0:
        return None
    Fd2 = (fpi2 / r_f2) * (r ** 2)
    curv = (1.0 + (4.0 - y) * math.log(r)) if abs(p) < 1e-6 else (4.0 - y + (y - Delta) * (r ** (-p))) / p
    Md2 = Fd2 * md2_fd2 * curv
    if Md2 <= 0:
        return None
    Mpi, Md = math.sqrt(Mpi2), math.sqrt(Md2)
    FS = y * nf * Mpi2 * Fpi * math.sqrt(r_f2) / (2.0 * Md2)
    a2 = -(Mpi2 / (16.0 * math.pi * Fpi ** 2)) * (1.0 - (y - 2.0) ** 2 * r_f2 * Mpi2 / Md2)
    return Mpi, Fpi, Md, FS, a2, r


def _scalar_t0_I2(k2, Mpi, MS, yS, pref_invF2):
    Mpi2, MS2 = Mpi ** 2, MS ** 2
    if k2 < 1e-10 * MS2:
        x = 4.0 * k2 / MS2
        log_k2 = (4.0 / MS2) * (1.0 - 0.5 * x + x ** 2 / 3.0 - 0.25 * x ** 3)
    else:
        log_k2 = math.log(1.0 + 4.0 * k2 / MS2) / k2
    t2 = pref_invF2 * (2.0 * k2 - MS2 - 2.0 * Mpi2 * (yS - 2.0)) / (16.0 * math.pi)
    t3 = pref_invF2 * ((MS2 + (yS - 2.0) * Mpi2) ** 2 / (64.0 * math.pi)) * log_k2
    return t2 + t3


def deft_Mpi_kcotd(k2, Mpi, Fpi, Md, y, r_f2, l_a=0.0):
    Mpi2, Fpi2 = Mpi ** 2, Fpi ** 2
    s = 4.0 * (k2 + Mpi2)
    t0 = (2.0 * Mpi2 - s) / (32.0 * math.pi * Fpi2) + _scalar_t0_I2(k2, Mpi, Md, y, r_f2 / Fpi2)
    val = (Mpi / math.sqrt(Mpi2 + k2)) * t0
    if l_a != 0.0:
        val -= (Mpi2 / (16.0 * math.pi * Fpi2)) * (l_a * Mpi2 / (4.0 * math.pi * Fpi) ** 2)
    return val


def deft_a0_I0(Mpi, Fpi, Md, y, r_f2):
    Mpi2, Fpi2, Md2 = Mpi ** 2, Fpi ** 2, Md ** 2
    t1 = 7.0 * Mpi2 / (32.0 * math.pi * Fpi2)
    t2 = r_f2 * Mpi2 ** 2 * (Md2 * (5.0 * y ** 2 + 4.0 * y + 20.0) - 8.0 * Mpi2 * (y - 2.0) ** 2) / (
        32.0 * math.pi * Fpi2 * Md2 * (Md2 - 4.0 * Mpi2)
    )
    return t1 + t2


def deft_r_I2(Mpi, Fpi, Md, y, r_f2):
    # Exact tree-level M_pi r^{I=2} from t_0(k^2) [arXiv:2106.13534 eq:i2l0amp].
    # Note: arXiv:2106.13534 eq:rpp drops a factor of 2 in both dilaton terms in the numerator
    # (printing 1 + ... + .../2 instead of 1 + 2*... + ...).
    Mpi2, Fpi2, Md2 = Mpi ** 2, Fpi ** 2, Md ** 2
    eps = (y - 2.0) ** 2 * r_f2 * Mpi2 / Md2
    pref = 16.0 * math.pi * Fpi2 / Mpi2
    return -pref / (1.0 - eps) + 4.0 * pref * (
        1.0 + 2.0 * (y - 2.0) * r_f2 * Mpi2 / Md2 + (y - 2.0) ** 2 * r_f2 * Mpi2 ** 2 / Md2 ** 2
    ) / ((1.0 - eps) ** 2)


# Fast pure-Python real-root finder for cubic c3 u^3 + c2 u^2 + c1 u + c0 = 0 (c3 > 0)
def _cubic_global_min_pos(c3, c2, c1, c0, g6=0.0):
    """Find global minimum u > 0 of V(u) = (c3/4)u^4 + (c2/3)u^3 + (c1/2)u^2 + c0*u + (g6/6)u^6."""
    if g6 == 0.0:
        if c3 <= 0.0:
            return None
        # Analytical trigonometric/hyperbolic Cardano for depressed cubic
        b = c2 / c3
        c = c1 / c3
        d = c0 / c3
        p = c - b * b / 3.0
        q = 2.0 * b ** 3 / 27.0 - b * c / 3.0 + d
        disc = 0.25 * q * q + (p ** 3) / 27.0
        if disc > 0.0:
            sq = math.sqrt(disc)
            t1 = math.copysign(abs(-0.5 * q + sq) ** (1.0 / 3.0), -0.5 * q + sq)
            t2 = math.copysign(abs(-0.5 * q - sq) ** (1.0 / 3.0), -0.5 * q - sq)
            u = t1 + t2 - b / 3.0
            if u > 0.0 and (3.0 * c3 * u * u + 2.0 * c2 * u + c1) > 0.0:
                return u
            return None
        else:
            if abs(p) < 1e-18:
                u = -b / 3.0
                return u if u > 0.0 and (3.0 * c3 * u * u + 2.0 * c2 * u + c1) > 0.0 else None
            r = 2.0 * math.sqrt(-p / 3.0)
            arg = max(-1.0, min(1.0, 3.0 * q / (p * r)))
            phi = math.acos(arg) / 3.0
            best_u, best_V = None, float("inf")
            for k in (0, 1, 2):
                u = r * math.cos(phi - 2.0 * math.pi * k / 3.0) - b / 3.0
                if u > 0.0 and (3.0 * c3 * u * u + 2.0 * c2 * u + c1) > 0.0:
                    V = 0.25 * c3 * u ** 4 + (c2 / 3.0) * u ** 3 + 0.5 * c1 * u ** 2 + c0 * u
                    if V < best_V:
                        best_V, best_u = V, u
            return best_u
    else:
        # Quintic derivative V'(u) = g6 u^5 + c3 u^3 + c2 u^2 + c1 u + c0 = 0, g6 > 0
        if g6 <= 0.0:
            return None
        def Vp(u): return g6 * u ** 5 + c3 * u ** 3 + c2 * u ** 2 + c1 * u + c0
        def Vpp(u): return 5.0 * g6 * u ** 4 + 3.0 * c3 * u ** 2 + 2.0 * c2 * u + c1
        # Sample bracket grid up to large u; polish with 1D Newton/brentq (fast)
        grid = [0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.2, 1.6, 2.5, 5.0, 15.0]
        vals = [Vp(g) for g in grid]
        best_u, best_V = None, float("inf")
        for i in range(len(grid) - 1):
            if vals[i] <= 0.0 <= vals[i + 1]:
                u = brentq(Vp, grid[i], grid[i + 1], xtol=1e-9, rtol=1e-9, maxiter=40)
                if u > 0.0 and Vpp(u) > 0.0:
                    V = (g6 / 6.0) * u ** 6 + 0.25 * c3 * u ** 4 + (c2 / 3.0) * u ** 3 + 0.5 * c1 * u ** 2 + c0 * u
                    if V < best_V:
                        best_V, best_u = V, u
        return best_u


# Dimensionless scaling constants for O(1) LSM conditioning
_M0 = 0.005
_F0 = 0.08


def lsm_obs_scaled(am, lam, mu2, a0, a1, a2, a2pi, a3, a47=0.0, g6=0.0,
                   ma2_sc=None, bc2=0.0, b2c4=0.0, b2c5=0.0, b3c8=0.0,
                   use_typo_eq14=False, nf=NF):
    """Exact generalized Linear Sigma EFT (1809.02624) in O(1)-scaled variables:
       u = F / _F0, t = am / _M0, lam = m_sigma^2 / f^2, mu2 = m_sigma^2 / _F0^2,
       a0 = B*f*_M0 / _F0^3, a1 = B*(c2+c3)*_M0 / _F0,
       a2 = B^2*(4c4+c5+c6+2c7)*_M0^2 / _F0^2, a2pi = B^2*(c4+c7)*_M0^2 / _F0^2,
       a3 = B^3*(c8+c9)*_M0^3 / _F0^3, a47 = B^2*(c4+4c7)*_M0^2 / _F0^2,
       g6_pot = g6 * _F0^2 (optional D=6 term (g6/6)*sigma^6 in V_0).
       For dynamical a_0: ma2_sc = (m_a^2 / f^2), bc2 = B c2 _M0 / _F0,
       b2c4 = B^2 c4 _M0^2 / _F0^2, b2c5 = B^2 c5 _M0^2 / _F0^2, b3c8 = B^3 c8 _M0^3 / _F0^3.
    """
    t = am / _M0
    c3 = 0.5 * lam
    c2 = -6.0 * a1 * t
    c1 = -(0.5 * mu2 + 2.0 * a2 * t ** 2)
    c0 = -(2.0 * a0 * t + 2.0 * a3 * t ** 3)
    u = _cubic_global_min_pos(c3, c2, c1, c0, g6=g6)
    if u is None or u <= 0.0:
        return None
    F = u * _F0
    Fpi = math.sqrt(2.0 / nf) * F
    Mpi2_s = 2.0 * a0 * t / u + 2.0 * a1 * t * u + 8.0 * a2pi * t ** 2 + 2.0 * a3 * t ** 3 / u
    rhs_s = 2.0 * a0 * t / u + 6.0 * a1 * t * u + 2.0 * a2 * t ** 2 + 2.0 * a3 * t ** 3 / u
    Msig2_s = mu2 + 6.0 * a0 * t / u + 6.0 * a1 * t * u + 4.0 * a2 * t ** 2 + 6.0 * a3 * t ** 3 / u + 2.0 * g6 * u ** 4
    if Mpi2_s <= 0.0 or Msig2_s <= 0.0:
        return None
    Mpi2 = (_F0 ** 2) * Mpi2_s
    Msig2 = (_F0 ** 2) * Msig2_s
    FS_num_s = 2.0 * a0 * t / u + 6.0 * a1 * t * u + 4.0 * a2 * t ** 2 + 6.0 * a3 * t ** 3 / u
    FS = F * FS_num_s / Msig2_s
    ysig = (2.0 * a0 * t / u + 6.0 * a1 * t * u + 16.0 * a2pi * t ** 2 + 2.0 * a3 * t ** 3 / u) / Mpi2_s
    dA_cnt = 8.0 * a47 * t ** 2 / u ** 2
    out = {
        "u": u, "F": F, "F_pi": Fpi, "M_pi": math.sqrt(Mpi2), "M_sig": math.sqrt(Msig2),
        "F_S": FS, "ysig": ysig, "dA_cnt": dA_cnt, "M_a0": None, "F_a0": None, "yaS": None,
        "FS_num_s": FS_num_s,
    }
    if ma2_sc is not None:
        if ma2_sc <= 0.0:
            return None
        bc3 = a1 - bc2
        b2c7 = a2pi - b2c4
        b3c9 = a3 - b3c8
        b2c6 = a2 - 4.0 * b2c4 - b2c5 - 2.0 * b2c7
        if use_typo_eq14:
            # Published Eq. (14) of arXiv:1809.02624 (contains extra +rhs_s error!)
            Ma2_s = (ma2_sc * u ** 2 + 4.0 * a0 * t / u + 8.0 * bc2 * t * u
                     + 2.0 * (8.0 * b2c4 + b2c5 + b2c6 + 2.0 * b2c7) * t ** 2 + 4.0 * a3 * t ** 3 / u)
        else:
            # Corrected exact Eq. (14) (verified in SymPy + O(2 N_f^2) limit)
            Ma2_s = (ma2_sc * u ** 2 + 2.0 * a0 * t / u + 2.0 * (bc2 - 3.0 * bc3) * t * u
                     + 8.0 * b2c4 * t ** 2 + 2.0 * a3 * t ** 3 / u)
        if Ma2_s <= 0.0:
            return None
        Ma2 = (_F0 ** 2) * Ma2_s
        # F_{a0} in LSD normalization: sqrt(2) * Tr(T^2)=1 convention
        Fa0_num_s = (a0 * t + (bc2 + 3.0 * bc3) * t * u ** 2
                     + 2.0 * (2.0 * b2c4 + b2c5 + 2.0 * b2c7) * t ** 2 * u
                     + (b3c8 + 3.0 * b3c9) * t ** 3)
        yaS = (2.0 * a0 * t / u + 2.0 * (bc2 + 3.0 * bc3) * t * u
               + 8.0 * (b2c4 + 2.0 * b2c7) * t ** 2 + 2.0 * a3 * t ** 3 / u) / Mpi2_s
        out["M_a0"] = math.sqrt(Ma2)
        out["F_a0"] = _F0 * Fa0_num_s / Ma2_s
        out["yaS"] = yaS
        out["dA_cnt"] = 8.0 * (b2c4 + 4.0 * b2c7) * t ** 2 / u ** 2
    return out


def lsm_Mpi_kcotd(k2, obs, nf=NF):
    Mpi, Fpi, F, Msig, ysig = obs["M_pi"], obs["F_pi"], obs["F"], obs["M_sig"], obs["ysig"]
    s = 4.0 * (k2 + Mpi ** 2)
    t0 = (2.0 * Mpi ** 2 - s) / (32.0 * math.pi * Fpi ** 2) + (2.0 * obs["dA_cnt"]) / (32.0 * math.pi)
    t0 += _scalar_t0_I2(k2, Mpi, Msig, ysig, 1.0 / F ** 2)
    if obs["M_a0"] is not None:
        t0 += _scalar_t0_I2(k2, Mpi, obs["M_a0"], obs["yaS"], (nf - 2.0) / (2.0 * F ** 2))
    return (Mpi / math.sqrt(Mpi ** 2 + k2)) * t0


def lsm_a0_I0(obs, nf=NF):
    Mpi, Fpi, F, Msig, ysig = obs["M_pi"], obs["F_pi"], obs["F"], obs["M_sig"], obs["ysig"]
    Mpi2, Msig2 = Mpi ** 2, Msig ** 2
    M0 = 7.0 * Mpi2 / Fpi ** 2 + 5.0 * obs["dA_cnt"]
    M0 -= (1.0 / F ** 2) * (
        3.0 * (4.0 * Mpi2 + (ysig - 2.0) * Mpi2) ** 2 / (4.0 * Mpi2 - Msig2)
        - 2.0 * ((ysig - 2.0) * Mpi2) ** 2 / Msig2
    )
    if obs["M_a0"] is not None:
        Ma2, yaS = obs["M_a0"] ** 2, obs["yaS"]
        M0 -= ((nf - 2.0) / (2.0 * F ** 2)) * (
            3.0 * (4.0 * Mpi2 + (yaS - 2.0) * Mpi2) ** 2 / (4.0 * Mpi2 - Ma2)
            - 2.0 * ((yaS - 2.0) * Mpi2) ** 2 / Ma2
        )
    return M0 / (32.0 * math.pi)


# ---------------------------------------------------------------------------
# Optimization helpers
# ---------------------------------------------------------------------------

def multistart_lsq(res_fn, lo, hi, starts, max_nfev=600):
    lo_a, hi_a = np.asarray(lo, float), np.asarray(hi, float)
    best, best_c2 = None, float("inf")
    for s0 in starts:
        x0 = np.clip(np.asarray(s0, float), lo_a + 1e-11, hi_a - 1e-11)
        try:
            r = least_squares(res_fn, x0, bounds=(lo_a, hi_a), max_nfev=max_nfev,
                              ftol=1e-11, xtol=1e-11, gtol=1e-11)
            c2 = float(np.sum(r.fun ** 2))
            if np.isfinite(c2) and c2 < best_c2:
                best_c2, best = c2, r
        except Exception:
            continue
    return best, best_c2


def cov_from_res(res):
    if res is None:
        return None
    try:
        return np.linalg.pinv(res.jac.T @ res.jac)
    except Exception:
        return None


def errs_from_res(res):
    cov = cov_from_res(res)
    if cov is None:
        return None
    return np.sqrt(np.maximum(np.diag(cov), 0.0))


def aic(chi2, k):
    return chi2 + 2.0 * k


def pval(chi2, dof):
    return float(chi2_dist.sf(chi2, dof)) if dof > 0 else float("nan")


# ---------------------------------------------------------------------------
# Generic fit wrappers
# ---------------------------------------------------------------------------

def make_lsd_obs(tab):
    return tab["am"], [{k: tab[k][j] for k in ["M_pi", "F_pi", "M_sig", "F_S", "M_a0", "F_a0", "M_rho"]}
                       for j in range(len(tab["am"]))]


def fit_deft(ams, obs, scat=None, fix_d4=False, fix_y2=False, nlo_la=False,
             use_k2=True, use_fv_inputs=False, keys=("M_pi", "F_pi", "M_sig", "F_S"),
             n_starts=40, seed=10, fix_delta_val=None):
    def unpack(x):
        i = 0
        y = 2.0 if fix_y2 else x[i]
        if not fix_y2: i += 1
        Bpi = x[i]; i += 1
        if fix_delta_val is not None:
            D = fix_delta_val
        elif fix_d4:
            D = 4.0
        else:
            D = x[i]; i += 1
        fpi2, rf2, md2fd2 = x[i], x[i + 1], x[i + 2]; i += 3
        la = x[i] if nlo_la else 0.0
        return y, Bpi, D, fpi2, rf2, md2fd2, la

    def res(x):
        y, Bpi, D, fpi2, rf2, md2fd2, la = unpack(x)
        rv = []
        preds = {}
        for j, am in enumerate(ams):
            o = deft_obs(am, y, Bpi, D, fpi2, rf2, md2fd2)
            if o is None:
                return np.full(100, 1e6)
            preds[am] = o
            for k, val in [("M_pi", o[0]), ("F_pi", o[1]), ("M_sig", o[2]), ("F_S", o[3])]:
                if k in keys:
                    c, e = obs[j][k]
                    rv.append((val - c) / e)
        if scat is not None:
            for sr in scat:
                o = preds[sr["am"]]
                c, e = sr["Mpi_kcotd"]
                if use_fv_inputs:
                    val = deft_Mpi_kcotd(sr["k2"][0], sr["M_pi"][0], sr["F_pi"][0], o[2], y, rf2, l_a=la)
                elif use_k2:
                    val = deft_Mpi_kcotd(sr["k2"][0], o[0], o[1], o[2], y, rf2, l_a=la)
                else:
                    val = o[4] - (o[0] ** 2 / (16.0 * math.pi * o[1] ** 2)) * (la * o[0] ** 2 / (4.0 * math.pi * o[1]) ** 2)
                rv.append((val - c) / e)
        return np.array(rv, float)

    lo, hi, base = [], [], []
    if not fix_y2:
        lo.append(1.01); hi.append(3.95); base.append(2.09)
    lo.append(0.1); hi.append(20.0); base.append(2.45)
    if fix_delta_val is None and not fix_d4:
        lo.append(0.2); hi.append(8.0); base.append(3.1)
    lo += [1e-8, 0.001, 0.01]; hi += [0.05, 2.0, 50.0]; base += [6e-5, 0.10, 1.8]
    if nlo_la:
        lo.append(-10.0); hi.append(10.0); base.append(0.6)
    rng = np.random.default_rng(seed)
    starts = [base]
    for _ in range(n_starts):
        s = list(base)
        i = 0
        if not fix_y2:
            s[i] = rng.uniform(1.6, 2.7); i += 1
        s[i] = rng.uniform(1.0, 4.5); i += 1
        if fix_delta_val is None and not fix_d4:
            s[i] = rng.uniform(1.5, 5.5); i += 1
        s[i] = 10 ** rng.uniform(-6.5, -3.2); i += 1
        s[i] = rng.uniform(0.03, 0.35); i += 1
        s[i] = 10 ** rng.uniform(-0.8, 0.8); i += 1
        if nlo_la:
            s[i] = rng.uniform(-1.5, 2.0)
        starts.append(s)
    r, c2 = multistart_lsq(res, lo, hi, starts)
    return r, c2, unpack, len(res(r.x)), len(lo)


def fit_mdcft(ams, obs, scat=None, keys=("M_pi", "F_pi", "M_sig", "F_S"),
              use_kcotd_mode="Mpi_a0", use_nlo=(), n_starts=30, seed=42):
    has_s = scat is not None
    pnames = [f"C_{k}" for k in keys] + (["C_a"] if has_s else []) + ["gamma_star"] + [f"D_{k}" for k in use_nlo]

    def res(x):
        i = 0
        Cs = {k: x[i + idx] for idx, k in enumerate(keys)}; i += len(keys)
        Ca = x[i] if has_s else 0.0
        if has_s: i += 1
        gs = x[i]; i += 1
        Ds = {k: x[i + idx] for idx, k in enumerate(use_nlo)}
        p = 1.0 / (1.0 + gs)
        rv = []
        Mp = {}
        for j, am in enumerate(ams):
            for k in keys:
                val = Cs[k] * (am ** p) + Ds.get(k, 0.0) * am
                if k == "M_pi": Mp[am] = val
                c, e = obs[j][k]
                rv.append((val - c) / e)
        if has_s:
            for sr in scat:
                am = sr["am"]
                inv_a = Ca * (am ** p) + Ds.get("a", 0.0) * am
                if use_kcotd_mode == "kcotd":
                    c, e = sr["kcotd"]
                    rv.append((inv_a - c) / e)
                else:
                    c, e = sr["Mpi_kcotd"]
                    rv.append((Mp[am] / inv_a - c) / e)
        return np.array(rv, float)

    lo = [0.05] * len(keys) + ([-50.0] if has_s else []) + [0.0] + [-100.0] * len(use_nlo)
    hi = [20.0] * len(keys) + ([-0.1] if has_s else []) + [4.0] + [100.0] * len(use_nlo)
    rng = np.random.default_rng(seed)
    base = [2.1, 0.52, 3.0, 0.71, 3.9, 0.19][:len(keys)] + ([-5.9] if has_s else []) + [1.07] + [0.0] * len(use_nlo)
    starts = [base] + [[b * rng.uniform(0.6, 1.4) if b != 0 else rng.uniform(-5, 5) for b in base] for _ in range(n_starts)]
    r, c2 = multistart_lsq(res, lo, hi, starts)
    return r, c2, pnames, len(res(r.x))


def fit_lsm_dec(ams, obs, scat=None, keys=("M_pi", "F_pi", "M_sig", "F_S"),
                max_ord=3, allow_neg_mu2=False, use_g6=False, free_kappa_S=False,
                use_k2=True, n_starts=120, seed=7):
    has_s = scat is not None
    # Active parameter list
    pnames = ["log_lam", "mu2", "a0"]
    if max_ord >= 1:
        pnames += ["a1"]
    if max_ord >= 2:
        pnames += ["a2", "a2pi"]
    if max_ord >= 3:
        pnames += ["a3"]
    if max_ord >= 2 and has_s:
        pnames += ["a47"]
    if use_g6:
        pnames += ["g6"]
    if free_kappa_S:
        pnames += ["kappa_S"]

    def unpack(x):
        d = dict(zip(pnames, x))
        return d

    def res(x):
        d = unpack(x)
        lam = math.exp(d["log_lam"])
        mu2, a0 = d["mu2"], d["a0"]
        a1 = d.get("a1", 0.0)
        a2, a2pi = d.get("a2", 0.0), d.get("a2pi", 0.0)
        a3 = d.get("a3", 0.0)
        a47 = d.get("a47", 0.0)
        g6 = d.get("g6", 0.0)
        kap = d.get("kappa_S", 1.0)
        rv = []
        preds = {}
        for j, am in enumerate(ams):
            o = lsm_obs_scaled(am, lam, mu2, a0, a1, a2, a2pi, a3, a47=a47, g6=g6)
            if o is None:
                return np.full(100, 1e6)
            preds[am] = o
            for k in keys:
                c, e = obs[j][k]
                val = o[k] * (kap if k == "F_S" else 1.0)
                rv.append((val - c) / e)
        if has_s:
            for sr in scat:
                c, e = sr["Mpi_kcotd"]
                k2v = sr["k2"][0] if use_k2 else 0.0
                rv.append((lsm_Mpi_kcotd(k2v, preds[sr["am"]]) - c) / e)
        return np.array(rv, float)

    lo_m = {"log_lam": -10.0, "mu2": -50.0 if allow_neg_mu2 else 1e-8, "a0": 0.0,
            "a1": -50.0, "a2": -50.0, "a2pi": -50.0, "a3": -50.0, "a47": -50.0,
            "g6": 0.0, "kappa_S": 0.1}
    hi_m = {"log_lam": 10.0, "mu2": 50.0, "a0": 50.0,
            "a1": 50.0, "a2": 50.0, "a2pi": 50.0, "a3": 50.0, "a47": 50.0,
            "g6": 200.0, "kappa_S": 10.0}
    lo = [lo_m[k] for k in pnames]
    hi = [hi_m[k] for k in pnames]
    rng = np.random.default_rng(seed)
    starts = []
    for _ in range(n_starts):
        s_m = {
            "log_lam": rng.uniform(-2.0, 4.0),
            "mu2": rng.uniform(-3.0 if allow_neg_mu2 else 0.005, 5.0),
            "a0": rng.uniform(0.1, 8.0),
            "a1": rng.uniform(-3.0, 5.0),
            "a2": rng.uniform(-4.0, 6.0),
            "a2pi": rng.uniform(-2.0, 3.0),
            "a3": rng.uniform(-3.0, 3.0),
            "a47": rng.uniform(-2.0, 2.0),
            "g6": rng.uniform(0.01, 5.0),
            "kappa_S": rng.uniform(0.7, 2.5),
        }
        starts.append([s_m[k] for k in pnames])
    r, c2 = multistart_lsq(res, lo, hi, starts)
    return r, c2, pnames, len(res(r.x)), unpack


def fit_lsm_dyn(ams, obs, scat, keys=("M_pi", "F_pi", "M_sig", "F_S", "M_a0", "F_a0"),
                allow_neg_mu2=False, use_typo_eq14=False, max_ord=3, n_starts=200, seed=2026):
    pnames = ["log_lam", "mu2", "a0", "a1", "a2", "a2pi", "a3",
              "log_ma2", "bc2", "b2c4", "b2c5", "b3c8"]
    if max_ord == 0:
        pnames = ["log_lam", "mu2", "a0", "log_ma2"]

    def res(x):
        d = dict(zip(pnames, x))
        lam = math.exp(d["log_lam"])
        ma2_sc = math.exp(d["log_ma2"])
        rv = []
        preds = {}
        for j, am in enumerate(ams):
            o = lsm_obs_scaled(
                am, lam, d["mu2"], d["a0"],
                d.get("a1", 0.0), d.get("a2", 0.0), d.get("a2pi", 0.0), d.get("a3", 0.0),
                ma2_sc=ma2_sc, bc2=d.get("bc2", 0.0), b2c4=d.get("b2c4", 0.0),
                b2c5=d.get("b2c5", 0.0), b3c8=d.get("b3c8", 0.0),
                use_typo_eq14=use_typo_eq14,
            )
            if o is None:
                return np.full(100, 1e6)
            preds[am] = o
            for k in keys:
                c, e = obs[j][k]
                rv.append((o[k] - c) / e)
        if scat is not None:
            for sr in scat:
                c, e = sr["Mpi_kcotd"]
                rv.append((lsm_Mpi_kcotd(sr["k2"][0], preds[sr["am"]]) - c) / e)
        return np.array(rv, float)

    lo_m = {"log_lam": -10.0, "mu2": -50.0 if allow_neg_mu2 else 1e-8, "a0": 0.0,
            "a1": -50.0, "a2": -50.0, "a2pi": -50.0, "a3": -50.0,
            "log_ma2": -10.0, "bc2": -50.0, "b2c4": -50.0, "b2c5": -50.0, "b3c8": -50.0}
    hi_m = {"log_lam": 10.0, "mu2": 50.0, "a0": 50.0,
            "a1": 50.0, "a2": 50.0, "a2pi": 50.0, "a3": 50.0,
            "log_ma2": 10.0, "bc2": 50.0, "b2c4": 50.0, "b2c5": 50.0, "b3c8": 50.0}
    lo = [lo_m[k] for k in pnames]
    hi = [hi_m[k] for k in pnames]
    rng = np.random.default_rng(seed)
    starts = []
    for _ in range(n_starts):
        s_m = {
            "log_lam": rng.uniform(-1.0, 4.0),
            "mu2": rng.uniform(-2.0 if allow_neg_mu2 else 0.005, 3.0),
            "a0": rng.uniform(0.3, 4.0),
            "a1": rng.uniform(-2.5, 2.5),
            "a2": rng.uniform(-1.0, 6.0),
            "a2pi": rng.uniform(-1.0, 2.5),
            "a3": rng.uniform(-2.5, 1.5),
            "log_ma2": rng.uniform(0.5, 4.5),
            "bc2": rng.uniform(-3.0, 3.0),
            "b2c4": rng.uniform(-2.0, 2.0),
            "b2c5": rng.uniform(-3.0, 3.0),
            "b3c8": rng.uniform(-2.0, 2.0),
        }
        starts.append([s_m[k] for k in pnames])
    r, c2 = multistart_lsq(res, lo, hi, starts)
    return r, c2, pnames, len(res(r.x))


def test_lsm_sum_rule(ams, obs, label):
    xs, ys, es = [], [], []
    for j, am in enumerate(ams):
        Fpi, eFpi = obs[j]["F_pi"]
        Msig, eMsig = obs[j]["M_sig"]
        FS, eFS = obs[j]["F_S"]
        F, eF = 2.0 * Fpi, 2.0 * eFpi
        x = am / F
        y = Msig ** 2 * (1.0 - FS / F)
        ey = math.sqrt(
            (2.0 * Msig * (1.0 - FS / F) * eMsig) ** 2
            + (Msig ** 2 / F * eFS) ** 2
            + (Msig ** 2 * FS / F ** 2 * eF) ** 2
        )
        xs.append(x); ys.append(y); es.append(ey)
    xs, ys, es = np.array(xs), np.array(ys), np.array(es)
    W = np.diag(1.0 / es ** 2)
    X = np.vstack([np.ones_like(xs), xs]).T
    cov = np.linalg.inv(X.T @ W @ X)
    th = cov @ X.T @ W @ ys
    er = np.sqrt(np.diag(cov))
    c2_unc = float(np.sum(((ys - X @ th) / es) ** 2))
    b_con = float(np.sum(xs * ys / es ** 2) / np.sum(xs ** 2 / es ** 2)) if th[0] < 0 else float(th[1])
    a_con = 0.0 if th[0] < 0 else float(th[0])
    c2_con = float(np.sum(((ys - (a_con + b_con * xs)) / es) ** 2))
    # Also check Y = m_sig^2 + 4 Bf x + 2 g6 F^4!
    F4 = np.array([(2.0 * obs[j]["F_pi"][0]) ** 4 for j in range(len(ams))])
    X3 = np.vstack([np.ones_like(xs), xs, 2.0 * F4]).T
    cov3 = np.linalg.pinv(X3.T @ W @ X3)
    th3 = cov3 @ X3.T @ W @ ys
    er3 = np.sqrt(np.maximum(np.diag(cov3), 0.0))
    c2_g6 = float(np.sum(((ys - X3 @ th3) / es) ** 2))
    # Constrained m_sig^2 >= 0, g6 >= 0 fit:
    def _res_g6c(p): return (p[0] + p[1] * xs + 2.0 * p[2] * F4 - ys) / es
    r_g6c, c2_g6c = multistart_lsq(_res_g6c, [0.0, 0.0, 0.0], [1.0, 5.0, 1e4], [[0.0, 0.25, 0.0], [0.001, 0.2, 5.0]])
    print(f"  [{label}] unc: msig2={th[0]:.5f}({er[0]:.5f}), 4Bf={th[1]:.4f}({er[1]:.4f}), c2/dof={c2_unc:.2f}/3 | SSB(>=0): 4Bf={b_con:.4f}, c2/dof={c2_con:.2f}/3 (dc2={c2_con-c2_unc:.2f})")
    print(f"    +g6*sigma^6/6: unc msig2={th3[0]:.5f}({er3[0]:.5f}), g6={th3[2]:.1f}({er3[2]:.1f}), c2/dof={c2_g6:.2f}/2 | SSB+g6>=0: msig2={r_g6c.x[0]:.5f}, 4Bf={r_g6c.x[1]:.4f}, g6={r_g6c.x[2]:.2f}, c2/dof={c2_g6c:.2f}/2")
    return {
        "x": xs.tolist(), "y": ys.tolist(), "ey": es.tolist(), "F4": F4.tolist(),
        "unc": {"msig2": [float(th[0]), float(er[0])], "4Bf": [float(th[1]), float(er[1])], "chi2": c2_unc, "dof": 3},
        "ssb": {"msig2": a_con, "4Bf": b_con, "chi2": c2_con, "dof": 3, "dchi2": c2_con - c2_unc},
        "g6_unc": {"msig2": [float(th3[0]), float(er3[0])], "4Bf": [float(th3[1]), float(er3[1])], "g6": [float(th3[2]), float(er3[2])], "chi2": c2_g6, "dof": 2},
        "g6_ssb": {"msig2": float(r_g6c.x[0]), "4Bf": float(r_g6c.x[1]), "g6": float(r_g6c.x[2]), "chi2": c2_g6c, "dof": 2},
    }


def main():
    t_start = time.time()
    out = {}
    ams, obs = make_lsd_obs(LSD_TAB9)
    ams8, obs8 = make_lsd_obs(LSD_TAB8_STAT)

    # ---------------- PART A: BENCHMARKS ----------------
    print("=== PART A: PUBLISHED BENCHMARKS ===")
    bench = {}
    for name, kw, pub in [
        ("2305.03665_LO", dict(fix_d4=False, nlo_la=False, use_k2=False), "21.3/19, AIC=33.3"),
        ("2305.03665_NLO", dict(fix_d4=False, nlo_la=True, use_k2=False), "10.3/18, AIC=24.3"),
        ("2401.00267_V4", dict(fix_d4=True, nlo_la=False, use_k2=False), "26.7/20, AIC=36.7"),
        ("2512.16863_15pt", dict(fix_d4=False, nlo_la=False, keys=("M_pi","F_pi","M_sig")), "2.70/9, y=2.081, D=3.237, P=0.1050"),
    ]:
        scat_b = None if "15pt" in name else LSD_SCAT_LARGEST5
        r, c2, unp, n, k = fit_deft(ams, obs, scat=scat_b, **kw)
        e = errs_from_res(r)
        p = unp(r.x)
        bench[name] = {"chi2": c2, "dof": n - k, "AIC": aic(c2, k), "params": list(p), "errs": e.tolist()}
        print(f"  {name:18s}: {c2:.2f}/{n-k} AIC={aic(c2,k):.2f} (pub: {pub})  y={p[0]:.4f} D={p[2]:.4f} r2={p[4]:.4f} md2/fd2={p[5]:.4f} la={p[6]:.3f}")
    # mdCFT
    rc_a, c2_ca, pn_ca, n_ca = fit_mdcft(ams, obs, LSD_SCAT_LARGEST5, use_kcotd_mode="Mpi_a0")
    rc_k, c2_ck, pn_ck, n_ck = fit_mdcft(ams, obs, LSD_SCAT_LARGEST5, use_kcotd_mode="kcotd")
    bench["2305.03665_CFT_Mpia0"] = {"chi2": c2_ca, "dof": n_ca - 6, "AIC": aic(c2_ca, 6)}
    bench["2305.03665_CFT_kcotd"] = {"chi2": c2_ck, "dof": n_ck - 6, "AIC": aic(c2_ck, 6)}
    print(f"  mdCFT (Mpi*a0):     {c2_ca:.2f}/19 AIC={aic(c2_ca,6):.2f} | (kcotd): {c2_ck:.2f}/19 AIC={aic(c2_ck,6):.2f} (pub: 48.1/19, AIC=60.1)")
    out["benchmarks"] = bench

    # ---------------- PART B: EXACT LSM SUM RULE ----------------
    print("\n=== PART B: EXACT PARAMETER-FREE LSM SUM RULE ===")
    out["sum_rule_tab9"] = test_lsm_sum_rule(ams, obs, "LSD Tab IX stat+sys")
    out["sum_rule_tab8"] = test_lsm_sum_rule(ams8, obs8, "LSD Tab VIII stat-only")

    # ---------------- PART C: HEAD-TO-HEAD LSD-25 & LSD-29 ----------------
    for dtag, scat_d, uk2 in [("LSD25", LSD_SCAT_LARGEST5, False), ("LSD29", LSD_SCAT_ALL9, True)]:
        print(f"\n=== PART C: {dtag} (N={20+len(scat_d)}) ===")
        bk = {}
        for mname, kw in [
            ("dEFT_VDelta_LO",      dict(fix_d4=False, fix_y2=False, nlo_la=False)),
            ("dEFT_VDelta_NLO_la",  dict(fix_d4=False, fix_y2=False, nlo_la=True)),
            ("dChPT_Delta4_LO",     dict(fix_d4=True,  fix_y2=False, nlo_la=False)),
            ("dChPT_Delta4_NLO_la", dict(fix_d4=True,  fix_y2=False, nlo_la=True)),
            ("dEFT_VDelta_y2_LO",   dict(fix_d4=False, fix_y2=True,  nlo_la=False)),
            ("dChPT_D4_y2_LO",      dict(fix_d4=True,  fix_y2=True,  nlo_la=False)),
        ]:
            r, c2, unp, n, k = fit_deft(ams, obs, scat=scat_d, use_k2=uk2, **kw)
            e = errs_from_res(r)
            y, Bpi, D, fpi2, rf2, md2fd2, la = unp(r.x)
            b0 = md2fd2 / (4.0 * (4.0 - D)) if abs(4.0 - D) > 1e-6 else None
            bk[mname] = {
                "k": k, "N": n, "dof": n - k, "chi2": c2, "pval": pval(c2, n - k), "AIC": aic(c2, k),
                "params": {"y": y, "Bpi": Bpi, "Delta": D, "fpi2": fpi2, "fpi2_fd2": rf2, "md2_fd2": md2fd2, "l_a": la},
                "errs": e.tolist(), "x_raw": r.x.tolist(), "cov": cov_from_res(r).tolist(),
                "gs_Md2_16pi2Fd2": md2fd2 / (16.0 * math.pi ** 2), "b0": b0,
            }
            print(f"  {mname:24s}: {c2:6.2f}/{n-k:2d} (p={pval(c2,n-k):.3g}) AIC={aic(c2,k):6.2f}  y={y:.3f} D={D:.3f} r2={rf2:.4f} md2/fd2={md2fd2:.3f} la={la:.3f}")
        # mdCFT
        rc, c2c, pnc, nc = fit_mdcft(ams, obs, scat=scat_d, use_kcotd_mode="Mpi_a0")
        bk["mdCFT_LO_Mpia0"] = {"k": len(pnc), "N": nc, "dof": nc - len(pnc), "chi2": c2c, "pval": pval(c2c, nc - len(pnc)),
                                "AIC": aic(c2c, len(pnc)), "params": dict(zip(pnc, rc.x.tolist()))}
        print(f"  {'mdCFT_LO_Mpia0':24s}: {c2c:6.2f}/{nc-len(pnc):2d} (p={pval(c2c,nc-len(pnc)):.3g}) AIC={aic(c2c,len(pnc)):6.2f}  g*={rc.x[-1]:.3f}")
        rc2, c2c2, pnc2, nc2 = fit_mdcft(ams, obs, scat=scat_d, use_kcotd_mode="kcotd")
        bk["mdCFT_LO_kcotd"] = {"k": len(pnc2), "N": nc2, "dof": nc2 - len(pnc2), "chi2": c2c2, "pval": pval(c2c2, nc2 - len(pnc2)),
                                "AIC": aic(c2c2, len(pnc2)), "params": dict(zip(pnc2, rc2.x.tolist()))}
        print(f"  {'mdCFT_LO_kcotd':24s}: {c2c2:6.2f}/{nc2-len(pnc2):2d} (p={pval(c2c2,nc2-len(pnc2)):.3g}) AIC={aic(c2c2,len(pnc2)):6.2f}  g*={rc2.x[-1]:.3f}")
        # LSM variants
        for mname, kw in [
            ("LSM_O1_SSB",           dict(max_ord=0, allow_neg_mu2=False, n_starts=25)),
            ("LSM_gen_O1_SSB",       dict(max_ord=1, allow_neg_mu2=False, n_starts=30)),
            ("LSM_gen_O2_SSB",       dict(max_ord=2, allow_neg_mu2=False, n_starts=45)),
            ("LSM_gen_O3_SSB",       dict(max_ord=3, allow_neg_mu2=False, n_starts=60)),
            ("LSM_gen_O3_any_mu2",   dict(max_ord=3, allow_neg_mu2=True,  n_starts=60)),
            ("LSM_gen_O3_g6_SSB",    dict(max_ord=3, allow_neg_mu2=False, use_g6=True, n_starts=25)),
            ("LSM_gen_O3_freeKapS",  dict(max_ord=3, allow_neg_mu2=False, free_kappa_S=True, n_starts=45)),
        ]:
            rl, c2l, pnl, nl, unpl = fit_lsm_dec(ams, obs, scat=scat_d, use_k2=uk2, **kw)
            d = unpl(rl.x)
            bk[mname] = {"k": len(pnl), "N": nl, "dof": nl - len(pnl), "chi2": c2l, "pval": pval(c2l, nl - len(pnl)),
                         "AIC": aic(c2l, len(pnl)), "params": dict(zip(pnl, rl.x.tolist()))}
            extra = f" lam={math.exp(d['log_lam']):.2f} mu2={d['mu2']:.3f}" + (f" g6={d['g6']:.2f}" if "g6" in d else "") + (f" kapS={d['kappa_S']:.2f}" if "kappa_S" in d else "")
            print(f"  {mname:24s}: {c2l:6.2f}/{nl-len(pnl):2d} (p={pval(c2l,nl-len(pnl)):.3g}) AIC={aic(c2l,len(pnl)):6.2f}{extra}")
        out[dtag] = bk

    # Part C2: LSD-29 sensitivity using FV M_pi(L), F_pi(L) inside kcotd, and profile likelihood chi2(Delta)
    print("\n=== PART C2: LSD-29 FV-INPUT SENSITIVITY & PROFILE chi2(Delta) ===")
    fv_sens = {}
    for mname, fd4, nlo in [("dEFT_VDelta_LO", False, False), ("dEFT_VDelta_NLO_la", False, True),
                            ("dChPT_Delta4_LO", True, False), ("dChPT_Delta4_NLO_la", True, True)]:
        r, c2, unp, n, k = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, fix_d4=fd4, nlo_la=nlo, use_fv_inputs=True)
        fv_sens[mname] = {"chi2": c2, "dof": n - k, "AIC": aic(c2, k), "params": list(unp(r.x))}
        print(f"  {mname:22s} (FV inputs): {c2:.2f}/{n-k} AIC={aic(c2,k):.2f}  D={unp(r.x)[2]:.3f} y={unp(r.x)[0]:.3f} r2={unp(r.x)[4]:.4f} la={unp(r.x)[6]:.3f}")
    out["LSD29_fv_inputs"] = fv_sens

    # Profile chi2(Delta) for LSD-29 (LO) vs LSD-25 (LO) vs LSD-29 (NLO)
    prof_deltas = [1.5, 2.0, 2.5, 2.8, 3.0, 3.07, 3.2, 3.5, 3.8, 4.0, 4.2, 4.5, 5.0]
    prof = {"Delta": prof_deltas, "LSD25_LO": [], "LSD29_LO": [], "LSD29_NLO": []}
    for Dval in prof_deltas:
        _, c25, _, _, _ = fit_deft(ams, obs, scat=LSD_SCAT_LARGEST5, use_k2=False, fix_delta_val=Dval, n_starts=20)
        _, c29, _, _, _ = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, use_k2=True, fix_delta_val=Dval, n_starts=20)
        _, c29n, _, _, _ = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, use_k2=True, nlo_la=True, fix_delta_val=Dval, n_starts=20)
        prof["LSD25_LO"].append(c25)
        prof["LSD29_LO"].append(c29)
        prof["LSD29_NLO"].append(c29n)
    dchi2_D4_25 = prof["LSD25_LO"][prof_deltas.index(4.0)] - out["LSD25"]["dEFT_VDelta_LO"]["chi2"]
    dchi2_D4_29 = prof["LSD29_LO"][prof_deltas.index(4.0)] - out["LSD29"]["dEFT_VDelta_LO"]["chi2"]
    dchi2_D4_29n = prof["LSD29_NLO"][prof_deltas.index(4.0)] - out["LSD29"]["dEFT_VDelta_NLO_la"]["chi2"]
    print(f"  Profile dchi2(Delta=4): LSD25_LO={dchi2_D4_25:.2f} ({math.sqrt(dchi2_D4_25):.2f}s), LSD29_LO={dchi2_D4_29:.2f} ({math.sqrt(dchi2_D4_29):.2f}s), LSD29_NLO={dchi2_D4_29n:.2f} ({math.sqrt(dchi2_D4_29n):.2f}s)")
    out["profile_Delta"] = prof

    # ---------------- PART C3: F_S ABLATION (PINPOINT FAILURE!) ----------------
    print("\n=== PART C3: F_S ABLATION ON LSD (NO F_S) ===")
    abl = {}
    for label, ks, sc in [
        ("Spec_only_15pt", ("M_pi", "F_pi", "M_sig"), None),
        ("Spec+FS_20pt", ("M_pi", "F_pi", "M_sig", "F_S"), None),
        ("Spec+Scat9_24pt", ("M_pi", "F_pi", "M_sig"), LSD_SCAT_ALL9),
    ]:
        bk = {}
        r_d, c2_d, unp_d, n_d, k_d = fit_deft(ams, obs, scat=sc, keys=ks)
        r_4, c2_4, unp_4, n_4, k_4 = fit_deft(ams, obs, scat=sc, keys=ks, fix_d4=True)
        r_l, c2_l, pnl, n_l, _ = fit_lsm_dec(ams, obs, scat=sc, keys=ks, max_ord=3, allow_neg_mu2=False, n_starts=45)
        r_ln, c2_ln, pnln, n_ln, _ = fit_lsm_dec(ams, obs, scat=sc, keys=ks, max_ord=3, allow_neg_mu2=True, n_starts=45)
        bk["dEFT_VDelta"] = {"chi2": c2_d, "dof": n_d - k_d, "AIC": aic(c2_d, k_d)}
        bk["dChPT_Delta4"] = {"chi2": c2_4, "dof": n_4 - k_4, "AIC": aic(c2_4, k_4)}
        bk["LSM_O3_SSB"] = {"chi2": c2_l, "dof": n_l - len(pnl), "AIC": aic(c2_l, len(pnl)), "params": dict(zip(pnl, r_l.x.tolist()))}
        bk["LSM_O3_any_mu2"] = {"chi2": c2_ln, "dof": n_ln - len(pnln), "AIC": aic(c2_ln, len(pnln)), "params": dict(zip(pnln, r_ln.x.tolist()))}
        print(f"  {label:18s}: dEFT={c2_d:6.2f}/{n_d-k_d:2d}  dChPT={c2_4:6.2f}/{n_4-k_4:2d}  LSM-O3(SSB)={c2_l:6.2f}/{n_l-len(pnl):2d}  LSM-O3(any mu2)={c2_ln:6.2f}/{n_ln-len(pnln):2d}")
        # If Spec_only, compute OUT-OF-SAMPLE prediction error for F_S!
        if sc is None and "F_S" not in ks:
            dl = dict(zip(pnl, r_l.x.tolist()))
            dln = dict(zip(pnln, r_ln.x.tolist()))
            fs_c2_l, fs_c2_ln, fs_c2_d = 0.0, 0.0, 0.0
            for j, am in enumerate(ams):
                fs_lat, efs = obs[j]["F_S"]
                ol = lsm_obs_scaled(am, math.exp(dl["log_lam"]), dl["mu2"], dl["a0"], dl["a1"], dl["a2"], dl["a2pi"], dl["a3"])
                oln = lsm_obs_scaled(am, math.exp(dln["log_lam"]), dln["mu2"], dln["a0"], dln["a1"], dln["a2"], dln["a2pi"], dln["a3"])
                od = deft_obs(am, *unp_d(r_d.x)[:6])
                fs_c2_l += ((ol["F_S"] - fs_lat) / efs) ** 2
                fs_c2_ln += ((oln["F_S"] - fs_lat) / efs) ** 2
                fs_c2_d += ((od[3] - fs_lat) / efs) ** 2
            print(f"    OUT-OF-SAMPLE F_S chi2 (5 pts): dEFT={fs_c2_d:.2f}, LSM-O3(SSB)={fs_c2_l:.2f}, LSM-O3(any mu2)={fs_c2_ln:.2f}")
            bk["oos_FS_chi2"] = {"dEFT": fs_c2_d, "LSM_O3_SSB": fs_c2_l, "LSM_O3_any_mu2": fs_c2_ln}
        abl[label] = bk
    out["ablation"] = abl

    # ---------------- PART D: LSD-39 (WITH M_a0, F_a0!) ----------------
    print("\n=== PART D: LSD-39 (WITH M_a0, F_a0; N=39) ===")
    d39 = {}
    for mname, kw in [
        ("LSM_O1_dyn_SSB",         dict(max_ord=0, allow_neg_mu2=False, use_typo_eq14=False, n_starts=25)),
        ("LSM_gen_dyn_SSB_corr",   dict(max_ord=3, allow_neg_mu2=False, use_typo_eq14=False, n_starts=60)),
        ("LSM_gen_dyn_any_corr",   dict(max_ord=3, allow_neg_mu2=True,  use_typo_eq14=False, n_starts=60)),
        ("LSM_gen_dyn_SSB_typo14", dict(max_ord=3, allow_neg_mu2=False, use_typo_eq14=True,  n_starts=60)),
    ]:
        r, c2, pn, n = fit_lsm_dyn(ams, obs, LSD_SCAT_ALL9, **kw)
        d39[mname] = {"k": len(pn), "N": n, "dof": n - len(pn), "chi2": c2, "pval": pval(c2, n - len(pn)),
                      "AIC": aic(c2, len(pn)), "params": dict(zip(pn, r.x.tolist()))}
        print(f"  {mname:24s}: {c2:7.2f}/{n-len(pn):2d} (p={pval(c2,n-len(pn)):.3g}) AIC={aic(c2,len(pn)):7.2f}")
    rc39, c2c39, pnc39, nc39 = fit_mdcft(ams, obs, LSD_SCAT_ALL9, keys=("M_pi", "F_pi", "M_sig", "F_S", "M_a0", "F_a0"), use_kcotd_mode="Mpi_a0")
    d39["mdCFT_LO_Mpia0"] = {"k": len(pnc39), "N": nc39, "dof": nc39 - len(pnc39), "chi2": c2c39, "AIC": aic(c2c39, len(pnc39)),
                             "params": dict(zip(pnc39, rc39.x.tolist()))}
    print(f"  {'mdCFT_LO_Mpia0':24s}: {c2c39:7.2f}/{nc39-len(pnc39):2d} AIC={aic(c2c39,len(pnc39)):7.2f}  g*={rc39.x[-1]:.3f}")
    # Also check M_a0, F_a0 pulls for LSM_gen_dyn_SSB_corr!
    dd = d39["LSM_gen_dyn_SSB_corr"]["params"]
    print("  LSM_gen_dyn_SSB_corr pulls:")
    for j, am in enumerate(ams):
        o = lsm_obs_scaled(am, math.exp(dd["log_lam"]), dd["mu2"], dd["a0"], dd["a1"], dd["a2"], dd["a2pi"], dd["a3"],
                           ma2_sc=math.exp(dd["log_ma2"]), bc2=dd["bc2"], b2c4=dd["b2c4"], b2c5=dd["b2c5"], b3c8=dd["b3c8"])
        ps = [f"{k}:{(o[k]-obs[j][k][0])/obs[j][k][1]:+.2f}" for k in ("M_pi", "F_pi", "M_sig", "F_S", "M_a0", "F_a0")]
        print(f"    am={am:.5f}: " + " ".join(ps))
    out["LSD39"] = d39

    # ---------------- PART E: CROSS-ACTION LatKMI HISQ N_f=8 ----------------
    print("\n=== PART E: LatKMI HISQ N_f=8 (1610.07011 + 2505.08658 v2 m_f=0.009) ===")
    kmi = {}
    for mf_max in [0.02, 0.03, 0.04, 0.06]:
        sub = [d for d in LATKMI_DATA if d["am"] <= mf_max + 1e-9]
        amk = [d["am"] for d in sub]
        obk = [{"M_pi": d["M_pi"], "F_pi": d["F_pi"], "M_sig": d["M_sig"]} for d in sub]
        Nk = 3 * len(sub)
        kb = {}
        print(f"  -- Window m_f <= {mf_max:.3f} ({len(sub)} masses, N={Nk}) --")
        for mname, fd4, fy2 in [("dEFT_VDelta", False, False), ("dChPT_Delta4", True, False),
                                ("dEFT_y2", False, True), ("dChPT_D4_y2", True, True)]:
            k = 6 - int(fd4) - int(fy2)
            if Nk <= k:
                continue
            r, c2, unp, n, kk = fit_deft(amk, obk, scat=None, fix_d4=fd4, fix_y2=fy2, keys=("M_pi", "F_pi", "M_sig"))
            y, Bpi, D, fpi2, rf2, md2fd2, _ = unp(r.x)
            kb[mname] = {"k": kk, "dof": n - kk, "chi2": c2, "AIC": aic(c2, kk),
                         "y": y, "Delta": D, "fpi2_fd2": rf2, "md2_fd2": md2fd2}
            print(f"    {mname:16s}: {c2:6.2f}/{n-kk:2d} AIC={aic(c2,kk):6.2f}  y={y:.3f} D={D:.3f} r2={rf2:.4f} md2/fd2={md2fd2:.3f}")
        rck, c2ck, pnck, nck = fit_mdcft(amk, obk, None, keys=("M_pi", "F_pi", "M_sig"))
        kb["mdCFT_LO"] = {"k": 4, "dof": nck - 4, "chi2": c2ck, "AIC": aic(c2ck, 4), "gamma_star": float(rck.x[-1])}
        print(f"    {'mdCFT_LO':16s}: {c2ck:6.2f}/{nck-4:2d} AIC={aic(c2ck,4):6.2f}  g*={rck.x[-1]:.3f}")
        rok, c2ok, pnok, nok, _ = fit_lsm_dec(amk, obk, None, keys=("M_pi", "F_pi", "M_sig"), max_ord=0, n_starts=40)
        kb["LSM_O1_SSB"] = {"k": 3, "dof": nok - 3, "chi2": c2ok, "AIC": aic(c2ok, 3)}
        print(f"    {'LSM_O1_SSB':16s}: {c2ok:6.2f}/{nok-3:2d} AIC={aic(c2ok,3):6.2f}")
        if Nk > 7:
            rlk, c2lk, pnlk, nlk, _ = fit_lsm_dec(amk, obk, None, keys=("M_pi", "F_pi", "M_sig"), max_ord=3, allow_neg_mu2=False, n_starts=40)
            rlkn, c2lkn, pnlkn, nlkn, _ = fit_lsm_dec(amk, obk, None, keys=("M_pi", "F_pi", "M_sig"), max_ord=3, allow_neg_mu2=True, n_starts=40)
            kb["LSM_O3_SSB"] = {"k": 7, "dof": nlk - 7, "chi2": c2lk, "AIC": aic(c2lk, 7)}
            kb["LSM_O3_any_mu2"] = {"k": 7, "dof": nlkn - 7, "chi2": c2lkn, "AIC": aic(c2lkn, 7)}
            print(f"    {'LSM_O3_SSB':16s}: {c2lk:6.2f}/{nlk-7:2d} AIC={aic(c2lk,7):6.2f}")
            print(f"    {'LSM_O3_any_mu2':16s}: {c2lkn:6.2f}/{nlkn-7:2d} AIC={aic(c2lkn,7):6.2f}")
        kmi[f"mf_le_{mf_max:.3f}"] = kb
    # Stat-only M_sigma check on LatKMI m_f <= 0.03
    sub3 = [d for d in LATKMI_DATA if d["am"] <= 0.0301]
    am3 = [d["am"] for d in sub3]
    ob3_s = [{"M_pi": d["M_pi"], "F_pi": d["F_pi"], "M_sig": d["M_sig_stat"]} for d in sub3]
    _, c2_d_s, _, n_s, k_s = fit_deft(am3, ob3_s, keys=("M_pi", "F_pi", "M_sig"))
    _, c2_4_s, _, n_s4, k_s4 = fit_deft(am3, ob3_s, keys=("M_pi", "F_pi", "M_sig"), fix_d4=True)
    _, c2_l_s, pnl_s, n_sl, _ = fit_lsm_dec(am3, ob3_s, keys=("M_pi", "F_pi", "M_sig"), max_ord=3, n_starts=40)
    kmi["mf_le_0.030_stat_Msig"] = {"dEFT": [c2_d_s, n_s - k_s], "dChPT": [c2_4_s, n_s4 - k_s4], "LSM_O3_SSB": [c2_l_s, n_sl - len(pnl_s)]}
    print(f"  -- Sensitivity (m_f<=0.03, stat-only M_sig): dEFT={c2_d_s:.2f}/{n_s-k_s}, dChPT={c2_4_s:.2f}/{n_s4-k_s4}, LSM_O3_SSB={c2_l_s:.2f}/{n_sl-len(pnl_s)}")
    out["LatKMI"] = kmi

    # ---------------- PART F: LEAVE-ONE-MASS-OUT STABILITY ----------------
    print("\n=== PART F: LEAVE-ONE-MASS-OUT STABILITY (LSD-29) ===")
    lomo = []
    for drop_am in ams:
        am_s = [a for a in ams if abs(a - drop_am) > 1e-9]
        ob_s = [obs[j] for j, a in enumerate(ams) if abs(a - drop_am) > 1e-9]
        sc_s = [sr for sr in LSD_SCAT_ALL9 if abs(sr["am"] - drop_am) > 1e-9]
        _, c2_vd, unp_vd, n_vd, k_vd = fit_deft(am_s, ob_s, scat=sc_s, fix_d4=False, n_starts=15)
        _, c2_d4, unp_d4, n_d4, k_d4 = fit_deft(am_s, ob_s, scat=sc_s, fix_d4=True, n_starts=15)
        _, c2_lg, pnl_g, n_lg, _ = fit_lsm_dec(am_s, ob_s, scat=sc_s, max_ord=3, n_starts=35)
        lomo.append({
            "dropped_am": drop_am, "N": n_vd,
            "dEFT_chi2_dof": [c2_vd, n_vd - k_vd], "dChPT_chi2_dof": [c2_d4, n_d4 - k_d4],
            "LSM_O3_SSB_chi2_dof": [c2_lg, n_lg - len(pnl_g)],
        })
        print(f"  drop am={drop_am:.5f} (N={n_vd}): dEFT={c2_vd:.2f}/{n_vd-k_vd}  dChPT={c2_d4:.2f}/{n_d4-k_d4}  LSM-O3(SSB)={c2_lg:.2f}/{n_lg-len(pnl_g)}")
    out["LOMO_LSD29"] = lomo

    # ---------------- PART G: PREDICTIONS WITH MC ERRORS ----------------
    print("\n=== PART G: DISCRIMINATING PREDICTIONS (LSD-29 FITS, 400 MC SAMPLES) ===")
    p_vd = out["LSD29"]["dEFT_VDelta_LO"]
    p_d4 = out["LSD29"]["dChPT_Delta4_LO"]
    p_lg = out["LSD29"]["LSM_gen_O3_SSB"]["params"]

    rng = np.random.default_rng(202612)
    def mc_deft(entry, fix_d4=False, n_mc=400):
        mean = np.array(entry["x_raw"])
        cov = np.array(entry["cov"])
        draws = rng.multivariate_normal(mean, cov, size=n_mc)
        res_a0 = [[] for _ in ams]
        res_r2 = [[] for _ in ams]
        res_rS = [[] for _ in ams]
        for x in draws:
            if fix_d4:
                y, Bpi, fpi2, rf2, md2fd2 = x; D = 4.0
            else:
                y, Bpi, D, fpi2, rf2, md2fd2 = x
            if not (1.1 < y < 3.9 and Bpi > 0 and 0.5 < D < 6.0 and fpi2 > 0 and rf2 > 0 and md2fd2 > 0):
                continue
            for j, am in enumerate(ams):
                o = deft_obs(am, y, Bpi, D, fpi2, rf2, md2fd2)
                if o is None or abs(o[2] ** 2 - 4.0 * o[0] ** 2) < 1e-6:
                    continue
                res_a0[j].append(deft_a0_I0(o[0], o[1], o[2], y, rf2))
                res_r2[j].append(deft_r_I2(o[0], o[1], o[2], y, rf2))
                c = 0.5 * y * NF * rf2
                uu = (y - 2.0) * (o[0] ** 2 / o[2] ** 2)
                res_rS[j].append(6.0 * c * (1.0 + uu) / (1.0 + c * uu))
        return res_a0, res_r2, res_rS

    a0_vd, r2_vd, rS_vd = mc_deft(p_vd, fix_d4=False)
    a0_d4, r2_d4, rS_d4 = mc_deft(p_d4, fix_d4=True)

    preds = []
    for j, am in enumerate(ams):
        ol = lsm_obs_scaled(am, math.exp(p_lg["log_lam"]), p_lg["mu2"], p_lg["a0"],
                            p_lg["a1"], p_lg["a2"], p_lg["a2pi"], p_lg["a3"], a47=p_lg["a47"])
        # LSM scalar radius & F_S^pi(0)/M_pi^2
        t = am / _M0
        u = ol["u"]
        cnt_s = 2 * p_lg["a0"] * t / u + 2 * p_lg["a1"] * t * u + 16 * p_lg["a2pi"] * t ** 2 + 6 * p_lg["a3"] * t ** 3 / u
        FS0 = (_F0 ** 2) * cnt_s + (ol["F_S"] / ol["F"]) * (ol["ysig"] - 2.0) * ol["M_pi"] ** 2
        dFS0 = (ol["F_S"] / ol["F"]) * (1.0 + (ol["ysig"] - 2.0) * ol["M_pi"] ** 2 / ol["M_sig"] ** 2)
        rS_lsm = 6.0 * ol["M_sig"] ** 2 * dFS0 / FS0

        # dEFT central values
        ovd = deft_obs(am, p_vd["params"]["y"], p_vd["params"]["Bpi"], p_vd["params"]["Delta"],
                       p_vd["params"]["fpi2"], p_vd["params"]["fpi2_fd2"], p_vd["params"]["md2_fd2"])
        od4 = deft_obs(am, p_d4["params"]["y"], p_d4["params"]["Bpi"], 4.0,
                       p_d4["params"]["fpi2"], p_d4["params"]["fpi2_fd2"], p_d4["params"]["md2_fd2"])
        # Pole residue of F_S^pi(q^2) / (F_S M_sig^2): -g_{sig pi pi}(M_sig^2) = -(M_sig^2 + (y_sig - 2) M_pi^2) / F_d
        res_vd = -(ovd[2] ** 2 + (p_vd["params"]["y"] - 2.0) * ovd[0] ** 2) / (ovd[1] / math.sqrt(p_vd["params"]["fpi2_fd2"]))
        res_d4 = -(od4[2] ** 2 + (p_d4["params"]["y"] - 2.0) * od4[0] ** 2) / (od4[1] / math.sqrt(p_d4["params"]["fpi2_fd2"]))
        res_lg = -(ol["M_sig"] ** 2 + (ol["ysig"] - 2.0) * ol["M_pi"] ** 2) / ol["F"]

        def _iqr(arr):
            a = np.array(arr)
            return [float(np.median(a)), float(np.percentile(a, 16)), float(np.percentile(a, 84))] if len(a) else [None, None, None]

        row = {
            "am": am,
            "a0_I0_VDelta": [deft_a0_I0(ovd[0], ovd[1], ovd[2], p_vd["params"]["y"], p_vd["params"]["fpi2_fd2"]), *_iqr(a0_vd[j])[1:]],
            "a0_I0_dChPT":  [deft_a0_I0(od4[0], od4[1], od4[2], p_d4["params"]["y"], p_d4["params"]["fpi2_fd2"]), *_iqr(a0_d4[j])[1:]],
            "a0_I0_LSM_O3": lsm_a0_I0(ol),
            "r_I2_VDelta":  [deft_r_I2(ovd[0], ovd[1], ovd[2], p_vd["params"]["y"], p_vd["params"]["fpi2_fd2"]), *_iqr(r2_vd[j])[1:]],
            "r_I2_dChPT":   [deft_r_I2(od4[0], od4[1], od4[2], p_d4["params"]["y"], p_d4["params"]["fpi2_fd2"]), *_iqr(r2_d4[j])[1:]],
            "r2S_Ms2_VDelta": [6.0 * (0.5 * p_vd["params"]["y"] * NF * p_vd["params"]["fpi2_fd2"]) * (1 + (p_vd["params"]["y"] - 2) * ovd[0]**2 / ovd[2]**2) / (1 + (0.5 * p_vd["params"]["y"] * NF * p_vd["params"]["fpi2_fd2"]) * (p_vd["params"]["y"] - 2) * ovd[0]**2 / ovd[2]**2), *_iqr(rS_vd[j])[1:]],
            "r2S_Ms2_dChPT":  [6.0 * (0.5 * p_d4["params"]["y"] * NF * p_d4["params"]["fpi2_fd2"]) * (1 + (p_d4["params"]["y"] - 2) * od4[0]**2 / od4[2]**2) / (1 + (0.5 * p_d4["params"]["y"] * NF * p_d4["params"]["fpi2_fd2"]) * (p_d4["params"]["y"] - 2) * od4[0]**2 / od4[2]**2), *_iqr(rS_d4[j])[1:]],
            "r2S_Ms2_LSM_O3": rS_lsm,
            "FS0_Mpi2_LSM_O3": FS0 / ol["M_pi"] ** 2,
            "g_sigpipi_on_shell_VDelta": -res_vd,
            "g_sigpipi_on_shell_dChPT": -res_d4,
            "g_sigpipi_on_shell_LSM_O3": -res_lg,
            "r2V_VMD_lat": 6.0 / obs[j]["M_rho"][0] ** 2,
            "r2S_VDelta_lat": (6.0 * (0.5 * p_vd["params"]["y"] * NF * p_vd["params"]["fpi2_fd2"]) * (1 + (p_vd["params"]["y"] - 2) * ovd[0]**2 / ovd[2]**2) / (1 + (0.5 * p_vd["params"]["y"] * NF * p_vd["params"]["fpi2_fd2"]) * (p_vd["params"]["y"] - 2) * ovd[0]**2 / ovd[2]**2)) / ovd[2] ** 2,
        }
        preds.append(row)
        print(f"  am={am:.5f}: a0(I=0) Vd={row['a0_I0_VDelta'][0]:+.3f}[{row['a0_I0_VDelta'][1]:+.3f},{row['a0_I0_VDelta'][2]:+.3f}] d4={row['a0_I0_dChPT'][0]:+.3f} LSM={row['a0_I0_LSM_O3']:+.3f} | "
              f"r2S*Ms^2 Vd={row['r2S_Ms2_VDelta'][0]:.2f} LSM={rS_lsm:.2f} | g_spp Vd={-res_vd:.3f} LSM={-res_lg:.3f} | r2S/r2V_VMD={row['r2S_VDelta_lat']/row['r2V_VMD_lat']:.2f}")
    out["predictions"] = preds

    # Per-ensemble I=2 pulls
    print("\n=== PER-ENSEMBLE I=2 SCATTERING PULLS (pred - lat)/err ===")
    p_vn = out["LSD29"]["dEFT_VDelta_NLO_la"]["params"]
    scat_pulls = []
    for sr in LSD_SCAT_ALL9:
        am, k2 = sr["am"], sr["k2"][0]
        c, e = sr["Mpi_kcotd"]
        ovd = deft_obs(am, p_vd["params"]["y"], p_vd["params"]["Bpi"], p_vd["params"]["Delta"],
                       p_vd["params"]["fpi2"], p_vd["params"]["fpi2_fd2"], p_vd["params"]["md2_fd2"])
        ovn = deft_obs(am, p_vn["y"], p_vn["Bpi"], p_vn["Delta"], p_vn["fpi2"], p_vn["fpi2_fd2"], p_vn["md2_fd2"])
        od4 = deft_obs(am, p_d4["params"]["y"], p_d4["params"]["Bpi"], 4.0,
                       p_d4["params"]["fpi2"], p_d4["params"]["fpi2_fd2"], p_d4["params"]["md2_fd2"])
        ol = lsm_obs_scaled(am, math.exp(p_lg["log_lam"]), p_lg["mu2"], p_lg["a0"],
                            p_lg["a1"], p_lg["a2"], p_lg["a2pi"], p_lg["a3"], a47=p_lg["a47"])
        pvd = deft_Mpi_kcotd(k2, ovd[0], ovd[1], ovd[2], p_vd["params"]["y"], p_vd["params"]["fpi2_fd2"])
        pvn = deft_Mpi_kcotd(k2, ovn[0], ovn[1], ovn[2], p_vn["y"], p_vn["fpi2_fd2"], l_a=p_vn["l_a"])
        pd4 = deft_Mpi_kcotd(k2, od4[0], od4[1], od4[2], p_d4["params"]["y"], p_d4["params"]["fpi2_fd2"])
        plg = lsm_Mpi_kcotd(k2, ol)
        row = {"vol": sr["vol"], "am": am, "k2_Mpi2": sr["k2_Mpi2"][0], "lat": [c, e],
               "pull_Vd": (pvd - c) / e, "pull_VdNLO": (pvn - c) / e, "pull_d4": (pd4 - c) / e, "pull_LSM": (plg - c) / e}
        scat_pulls.append(row)
        print(f"  {sr['vol']:8s} am={am:.5f} k2/M2={sr['k2_Mpi2'][0]:.4f} lat={c:.4f}({e:.4f}) | Vd={row['pull_Vd']:+.2f} VdNLO={row['pull_VdNLO']:+.2f} d4={row['pull_d4']:+.2f} LSM={row['pull_LSM']:+.2f}")
    out["scattering_pulls"] = scat_pulls

    # Diagnostics
    print("\n=== POWER-COUNTING & CROSS-ACTION DIAGNOSTICS ===")
    diag = []
    for j, am in enumerate(ams):
        Mpi, Fpi, Msig, Mrho, Ma0 = obs[j]["M_pi"][0], obs[j]["F_pi"][0], obs[j]["M_sig"][0], obs[j]["M_rho"][0], obs[j]["M_a0"][0]
        eps = Mpi ** 2 / (4.0 * math.pi * Fpi) ** 2
        eps_Fd = Msig ** 2 / (4.0 * math.pi * Fpi / math.sqrt(p_vd["params"]["fpi2_fd2"])) ** 2
        row = {"am": am, "Mpi_Mrho": Mpi / Mrho, "Msig_Mrho": Msig / Mrho, "Ma0_Mrho": Ma0 / Mrho,
               "Mpi2_16pi2Fpi2": eps, "Nf_Mpi2_16pi2Fpi2": NF * eps, "Msig2_16pi2Fd2": eps_Fd,
               "Mpi2_Fpi2": Mpi ** 2 / Fpi ** 2, "Msig2_Fpi2": Msig ** 2 / Fpi ** 2}
        diag.append(row)
        print(f"  LSD   am={am:.5f}: Mpi/Mrho={Mpi/Mrho:.3f} Ms/Mrho={Msig/Mrho:.3f} Ma0/Mrho={Ma0/Mrho:.3f} Ms/Mpi={Msig/Mpi:.3f} Nf*eps_pi={NF*eps:.2f} eps_Fd={eps_Fd:.4f}")
    for d in LATKMI_DATA:
        Mpi, Fpi, Msig, Mrho, Ma0 = d["M_pi"][0], d["F_pi"][0], d["M_sig"][0], d["M_rho"][0], d["M_a0"][0]
        print(f"  KMI   am={d['am']:.5f}: Mpi/Mrho={Mpi/Mrho:.3f} Ms/Mrho={Msig/Mrho:.3f} Ma0/Mrho={Ma0/Mrho:.3f} Ms/Mpi={Msig/Mpi:.3f} Mpi2/Fpi2={Mpi**2/Fpi**2:.2f}")
    out["diagnostics"] = diag
    out["gs_2407_15606"] = {
        "LSD29_VDelta_LO": {"Delta": p_vd["params"]["Delta"], "4_minus_Delta": 4.0 - p_vd["params"]["Delta"],
                            "b0": p_vd["b0"], "Md2_16pi2Fd2_m0": p_vd["gs_Md2_16pi2Fd2"]},
        "LSD29_dChPT_LO": {"Md2_16pi2Fd2_m0": p_d4["gs_Md2_16pi2Fd2"], "md_over_fpi_chiral": math.sqrt(p_d4["params"]["md2_fd2"] / p_d4["params"]["fpi2_fd2"])},
        "LSD29_VDelta_chiral_md_over_fpi": math.sqrt(p_vd["params"]["md2_fd2"] / p_vd["params"]["fpi2_fd2"]),
    }

    # Check LatKMI 2026 S parameter & KSRF ratios summary
    out["latkmi_2026_summary"] = LATKMI_2026_S

    # Save JSON
    out_path = pathlib.Path(__file__).parent / "fit_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nDONE in {time.time() - t_start:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
