#!/usr/bin/env python3
"""Joint fits of alpha_s(M_Z) and effective alpha_0 parameters
from LEP/SLD/JADE/TOPAZ HEPData for thrust (tau=1-T), C-parameter, and Durham y_3
at NNLO O(alpha_s^3) using Weinzierl (2009, arXiv:0904.1077) tables and numerical
three-jet power corrections zeta_v(v) (Caola et al. 2022 / Nason-Zanderighi 2023/2025,
arXiv:2301.03607, 2501.18173).

Addresses PC-011666: repeats the joint C+T+y_3 extraction with separate alpha_0
parameters by observable (1-NP, 2-NP {CT, y_3}, 3-NP {C, T, y_3},
and controls) and by fit region. Wilks p-values are nominal and conditional on
the model and experimental covariance.

Scale names in the fit and output:
  dyn       one mu_R at the arithmetic midpoint in linear v (primary)
  dyn_edge  mu_R at each unshifted endpoint (placement in 2501.18173 Sec. 2.1)
  fixed     mu_R = scale_fac * Q
Both dynamical prescriptions use the same central bin selection.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

# Physical & QCD constants (n_f = 5 massless)
MZ = 91.1876
CA = 3.0
CF = 4.0 / 3.0
TR = 0.5
NF = 5
MU_I = 2.0
ZETA2 = math.pi ** 2 / 6.0
ZETA3 = 1.2020569031595942

BETA0 = (11.0 * CA - 4.0 * NF * TR) / 3.0                               # 23/3
BETA1 = (34.0 * CA**2 - 20.0 * CA * NF * TR - 12.0 * CF * NF * TR) / 3.0 # 116/3
# 3-loop beta_2 in MSbar: mu d(a)/d(ln mu) = -b0 a^2 - (b1/2) a^3 - (b2/4) a^4, a = as/(2pi)
BETA2 = (2857.0/54.0)*CA**3 - (1415.0/27.0)*CA**2*TR*NF - (205.0/9.0)*CF*CA*TR*NF \
        + 2.0*CF**2*TR*NF + (158.0/27.0)*CA*(TR*NF)**2 + (44.0/9.0)*CF*(TR*NF)**2
# Standard convention b2 = (2857/2 - 5033/18*nf + 325/54*nf^2) for mu^2 d(as)/d(mu^2) = -sum b_k (as/4pi)^{k+2}
BETA2_4PI = 2857.0/2.0 - (5033.0/18.0)*NF + (325.0/54.0)*NF**2
# Cross-check: for NF=5, BETA2_4PI = 1428.5 - 1398.056 + 150.463 = 180.907
BETA3_4PI = ((149753.0/6.0 + 3564.0*ZETA3)
             - (1078361.0/162.0 + 6508.0/27.0*ZETA3)*NF
             + (50065.0/162.0 + 6472.0/81.0*ZETA3)*NF**2
             + 1093.0/729.0*NF**3)

# Total hadronic cross-section ratio sigma_NNLO / sigma_0 = 1 + a*sigma1 + a^2*sigma2, a = as/(2pi)
SIGMA1 = 1.5 * CF  # 2.0
SIGMA2 = CF * ((123.0/8.0 - 11.0*ZETA3)*CA - 0.375*CF + (4.0*ZETA3 - 5.5)*NF*TR)

# Milan factor M (Smye 2001, exact closed form = eq. (4.3) of 2301.03607)
MILAN = (3.0 / 64.0) * ((128.0*math.pi*(1.0 + math.log(2.0)) - 35.0*math.pi**2)*CA
                        - 10.0*math.pi**2*TR*NF) / (11.0*CA - 4.0*TR*NF)
# CMW conversion constants K^(1), K^(2) (in expansion in as/(2*pi))
K1_CMW = CA * (67.0/18.0 - ZETA2) - (5.0/9.0)*NF
K2_CMW = (CA**2 * (245.0/24.0 - (67.0/9.0)*ZETA2 + (11.0/6.0)*ZETA3 + (11.0/5.0)*ZETA2**2)
          + CF*NF*(-55.0/24.0 + 2.0*ZETA3)
          + CA*NF*(-209.0/108.0 + (10.0/9.0)*ZETA2 - (7.0/3.0)*ZETA3)
          - NF**2/27.0
          + 0.5*BETA0*(CA*(808.0/27.0 - 28.0*ZETA3) - (224.0/54.0)*NF))

# Perturbative subtraction: (1/muI) int_0^muI dmu atilde(mu) = as + c2*as^2 + c3*as^3
# The subtraction is scale independent through O(as^3).
def alpha_s_run(mu, as_mz, nloops=3):
    """Vectorized RK4 integration of MSbar QCD beta function from MZ to mu (n_f=5)."""
    mu = np.asarray(mu, dtype=float)
    scalar = (mu.ndim == 0)
    m = np.maximum(np.atleast_1d(mu), 0.5)
    t_tot = 2.0 * np.log(m / MZ)
    nsteps = 16
    dt = t_tot / nsteps
    x = np.full_like(m, as_mz / (4.0 * math.pi), dtype=float)
    if nloops == 2:
        for _ in range(nsteps):
            k1 = -BETA0*x*x - BETA1*x**3
            x2 = x + 0.5*dt*k1; k2 = -BETA0*x2*x2 - BETA1*x2**3
            x3 = x + 0.5*dt*k2; k3 = -BETA0*x3*x3 - BETA1*x3**3
            x4 = x + dt*k3;     k4 = -BETA0*x4*x4 - BETA1*x4**3
            x = x + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
    elif nloops == 3:
        for _ in range(nsteps):
            k1 = -BETA0*x*x - BETA1*x**3 - BETA2_4PI*x**4
            x2 = x + 0.5*dt*k1; k2 = -BETA0*x2*x2 - BETA1*x2**3 - BETA2_4PI*x2**4
            x3 = x + 0.5*dt*k2; k3 = -BETA0*x3*x3 - BETA1*x3**3 - BETA2_4PI*x3**4
            x4 = x + dt*k3;     k4 = -BETA0*x4*x4 - BETA1*x4**3 - BETA2_4PI*x4**4
            x = x + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
    else:
        for _ in range(nsteps):
            k1 = -BETA0*x*x - BETA1*x**3 - BETA2_4PI*x**4 - BETA3_4PI*x**5
            x2 = x + 0.5*dt*k1; k2 = -BETA0*x2*x2 - BETA1*x2**3 - BETA2_4PI*x2**4 - BETA3_4PI*x2**5
            x3 = x + 0.5*dt*k2; k3 = -BETA0*x3*x3 - BETA1*x3**3 - BETA2_4PI*x3**4 - BETA3_4PI*x3**5
            x4 = x + dt*k3;     k4 = -BETA0*x4*x4 - BETA1*x4**3 - BETA2_4PI*x4**4 - BETA3_4PI*x4**5
            x = x + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
    out = 4.0 * math.pi * x
    return float(out[0]) if scalar else out


def h_np_factor(alpha0, as_muR, muR, Q, milan=MILAN, order=3, muI=MU_I):
    """Vectorized dispersive-model shift prefactor H_NP = M*(muI/Q)*(4 CF/pi^2)*[alpha0 - sub]."""
    a = np.asarray(as_muR, dtype=float) / (2.0 * math.pi)
    L = np.log(np.asarray(muR, dtype=float) / muI)
    sub_a = a
    if order >= 2:
        sub_a = sub_a + a**2 * (K1_CMW + BETA0 * (L + 1.0))
    if order >= 3:
        sub_a = sub_a + a**3 * (K2_CMW + 2.0*K1_CMW*BETA0*(L + 1.0)
                                + BETA0**2*(L**2 + 2.0*L + 2.0)
                                + 0.5*BETA1*(L + 1.0))
    sub = 2.0 * math.pi * sub_a
    return milan * (muI / Q) * (4.0 * CF / (math.pi**2)) * (alpha0 - sub)


class TheoryTable:
    """Cumulative fixed-order tables bar_Sigma_{A,B,C}(v) and zeta_v(v), kt_0(v) from
    Weinzierl (2009, arXiv:0904.1077) and compute_zeta_and_scale.py."""
    def __init__(self, weinz_json, zeta_json, interp_mode="pchip", mc_shift=None):
        self.obs_data = {}
        self.interp_mode = interp_mode
        for obs in ("T", "C", "y3"):
            rows = weinz_json[obs]["rows"]
            dx = weinz_json[obs]["bin_width"]
            xs = np.array([r["x"] for r in rows], dtype=float)
            xA = np.array([r["xA"] for r in rows], dtype=float)
            xB = np.array([r["xB"] for r in rows], dtype=float)
            xC = np.array([r["xC"] for r in rows], dtype=float)
            if mc_shift is not None:
                rng = mc_shift
                xA = xA + rng.normal(0, [r["xA_err"] for r in rows])
                xB = xB + rng.normal(0, [r["xB_err"] for r in rows])
                xC = xC + rng.normal(0, [r["xC_err"] for r in rows])

            if obs in ("T", "C"):
                # Coordinate is linear v = x; bin integral is (xA/x)*dx
                # Tabulated cumulative bar_Sigma at LEFT edge of bin k: sum_{j>=k} (xA_j/x_j)*dx
                # Bin k spans [x_k - dx/2, x_k + dx/2].
                edges = np.concatenate([[xs[0] - 0.5*dx], xs + 0.5*dx])
                dA = xA / xs
                dB = xB / xs
                dC = xC / xs
            else:
                # In ln(y_23), the integral is (y dA/dy) d(ln y) = xA dx.
                edges = np.concatenate([[xs[0] - 0.5*dx], xs + 0.5*dx])
                dA = xA
                dB = xB
                dC = xC

            # Exact reverse cumulative sum at edges[0..N]
            barA = np.concatenate([np.cumsum((dA * dx)[::-1])[::-1], [0.0]])
            barB = np.concatenate([np.cumsum((dB * dx)[::-1])[::-1], [0.0]])
            barC = np.concatenate([np.cumsum((dC * dx)[::-1])[::-1], [0.0]])

            if interp_mode == "cubic":
                f_bA = CubicSpline(edges, barA, bc_type="natural", extrapolate=True)
                f_bB = CubicSpline(edges, barB, bc_type="natural", extrapolate=True)
                f_bC = CubicSpline(edges, barC, bc_type="natural", extrapolate=True)
            else:
                f_bA = PchipInterpolator(edges, barA, extrapolate=True)
                f_bB = PchipInterpolator(edges, barB, extrapolate=True)
                f_bC = PchipInterpolator(edges, barC, extrapolate=True)
            f_dA = f_bA.derivative()

            # Zeta and dynamical scale
            zdat = zeta_json[obs]
            if obs in ("T", "C"):
                zx = np.array(zdat["x"], dtype=float)
                zv = np.array(zdat["zeta"], dtype=float)
                c2 = np.array(zdat["c2_lam001"], dtype=float)
                # Keep valid region below kinematic endpoint
                lim = 0.33 if obs == "T" else 0.74
                m = (zx > 0) & (zx < lim) & (zv != 0)
                f_z = PchipInterpolator(zx[m], zv[m], extrapolate=True)
                mc2 = m & (np.abs(c2) < 50.0)
                f_c2 = PchipInterpolator(zx[mc2], c2[mc2], extrapolate=True) if np.sum(mc2) > 4 else (lambda x: np.zeros_like(x))
            else:
                # y3: interpolate in ln(y) -> linear v = exp(ln_y)
                zx_ln = np.array(zdat["ln_y"], dtype=float)
                zv = np.array(zdat["zeta"], dtype=float)
                c2 = np.array(zdat["c2_lam001"], dtype=float)
                m = (zx_ln < -1.15) & (zx_ln > -9.5)
                f_z_ln = PchipInterpolator(zx_ln[m], zv[m], extrapolate=True)
                mc2 = m & (np.abs(c2) < 50.0)
                f_c2_ln = PchipInterpolator(zx_ln[mc2], c2[mc2], extrapolate=True) if np.sum(mc2) > 4 else (lambda x: np.zeros_like(x))
                f_z = lambda v, _f=f_z_ln: _f(np.log(np.maximum(v, 1e-6)))
                f_c2 = lambda v, _f=f_c2_ln: _f(np.log(np.maximum(v, 1e-6)))

            kt_a = zdat["kt_fit"]["a"]
            kt_b = zdat["kt_fit"]["b"]

            self.obs_data[obs] = {
                "edges": edges, "x_min": float(edges[0]), "x_max": float(edges[-1]),
                "barA": f_bA, "barB": f_bB, "barC": f_bC, "dA": f_dA,
                "zeta": f_z, "zeta_2j": float(zdat["zeta_2j"]),
                "c2": f_c2,
                "kt_a": kt_a, "kt_b": kt_b,
            }

    def mu0_over_Q(self, obs, v):
        d = self.obs_data[obs]
        return d["kt_a"] * np.power(np.maximum(v, 1e-6), d["kt_b"])

    def bar_sigma_pt(self, obs, v, Q, as_mz, scale_mode="dyn", scale_fac=1.0,
                     order=3, nloops=3, scale_v=None):
        """Evaluate a point cumulant. scale_v specifies the unshifted scale argument."""
        d = self.obs_data[obs]
        v = np.asarray(v, dtype=float)
        if scale_mode in ("dyn", "dyn_edge"):
            muR = scale_fac * Q * self.mu0_over_Q(obs, v if scale_v is None else scale_v)
        elif scale_mode == "fixed":
            muR = scale_fac * Q * np.ones_like(v)
        else:
            raise ValueError(f"Unknown scale mode {scale_mode}")
        muR = np.maximum(muR, 1.0)
        xR = muR / Q
        lx = np.log(xR)
        as_m = alpha_s_run(muR, as_mz, nloops=nloops)
        a = as_m / (2.0 * math.pi)
        coord = np.log(np.maximum(v, 1e-10)) if obs == "y3" else v
        coord = np.clip(coord, d["x_min"] + 1e-6, d["x_max"] - 1e-6)
        bA = d["barA"](coord)
        bB = d["barB"](coord)
        bC = d["barC"](coord)
        res = a * bA
        if order >= 2:
            res = res + a**2 * (bB + bA * (BETA0 * lx - SIGMA1))
        if order >= 3:
            res = res + a**3 * (bC + bB * (2.0*BETA0*lx - SIGMA1)
                                + bA * (0.5*BETA1*lx + BETA0**2*lx**2 - 2.0*BETA0*SIGMA1*lx + SIGMA1**2 - SIGMA2))
        return res, muR, as_m

    def predict_bins(self, obs, lo, hi, Q, as_mz, alpha0,
                     scale_mode="dyn", scale_fac=1.0, order=3,
                     zeta_mode="3j", np_scheme="a", use_recoil=True,
                     y3_milan=MILAN, np_err_sign=0.0):
        """Predict bin-averaged (1/sigma) dsigma/dx on [lo, hi] (where x=tau, C, or ln(y_3))."""
        d = self.obs_data[obs]
        lo = np.asarray(lo, dtype=float)
        hi = np.asarray(hi, dtype=float)
        v_lo = np.exp(lo) if obs == "y3" else lo
        v_hi = np.exp(hi) if obs == "y3" else hi
        width = hi - lo

        # Always difference two cumulants. Only the scale placement changes.
        # In particular, v_mid is arithmetic in y3 even for bins in ln(y3).
        v_mid = 0.5 * (v_lo + v_hi)
        sarg_lo, sarg_hi = (v_mid, v_mid) if scale_mode == "dyn" else (v_lo, v_hi)
        bS_lo, muR_lo, as_lo = self.bar_sigma_pt(obs, v_lo, Q, as_mz, scale_mode, scale_fac, order, scale_v=sarg_lo)
        bS_hi, muR_hi, as_hi = self.bar_sigma_pt(obs, v_hi, Q, as_mz, scale_mode, scale_fac, order, scale_v=sarg_hi)
        milan = y3_milan if obs == "y3" else MILAN

        def compute_dv(v, muR, as_m):
            if zeta_mode == "2j":
                z = np.full_like(v, d["zeta_2j"])
                c2 = np.zeros_like(v)
            elif zeta_mode == "none":
                return np.zeros_like(v), np.zeros_like(v)
            else:
                z = d["zeta"](v)
                c2 = d["c2"](v)
            hnp = h_np_factor(alpha0, as_m, muR, Q, milan=milan, order=order)
            if use_recoil and np_scheme != "d" and zeta_mode == "3j":
                # Our clipped K_2 approximation differs from K_1 in 2501.18173 Eq. (2.9).
                K = np.clip(c2 * hnp, -0.5, 0.5)
            else:
                K = np.zeros_like(v)
            dv = z * hnp * (1.0 + K)
            return dv, K

        dv_lo, K_lo = compute_dv(v_lo, muR_lo, as_lo)
        dv_hi, K_hi = compute_dv(v_hi, muR_hi, as_hi)

        if np_scheme in ("a", "d"):
            vlo_s = np.maximum(v_lo - dv_lo, 1e-5)
            vhi_s = np.maximum(v_hi - dv_hi, 1e-5)
            s_lo = self.bar_sigma_pt(obs, vlo_s, Q, as_mz, scale_mode, scale_fac, order, scale_v=sarg_lo)[0]
            s_hi = self.bar_sigma_pt(obs, vhi_s, Q, as_mz, scale_mode, scale_fac, order, scale_v=sarg_hi)[0]
            if np_err_sign != 0.0:
                s_lo = s_lo + np_err_sign * np.abs(s_lo - bS_lo) * np.abs(K_lo)
                s_hi = s_hi + np_err_sign * np.abs(s_hi - bS_hi) * np.abs(K_hi)
        elif np_scheme == "b":
            # Shift LO only: Sigma_LO(v-dv) + Sigma_NNLO(v) - Sigma_LO(v)
            def eval_lo(v_shift, as_m):
                a = as_m / (2.0 * math.pi)
                coord = np.log(np.maximum(v_shift, 1e-10)) if obs == "y3" else v_shift
                coord = np.clip(coord, d["x_min"] + 1e-6, d["x_max"] - 1e-6)
                return a * d["barA"](coord)
            s_lo = bS_lo + eval_lo(np.maximum(v_lo - dv_lo, 1e-5), as_lo) - eval_lo(v_lo, as_lo)
            s_hi = bS_hi + eval_lo(np.maximum(v_hi - dv_hi, 1e-5), as_hi) - eval_lo(v_hi, as_hi)
        elif np_scheme == "c":
            # Taylor expand LO: Sigma_NNLO(v) - dv * dSigma_LO/dv
            # The derivative of the LO reverse cumulant is a d(barA)/dv.
            # For y3 convert d/d(ln y) to (1/y) d/d(ln y) before using it as d/dy.
            def eval_t(v_orig, dv, as_m):
                a = as_m / (2.0 * math.pi)
                coord = np.log(np.maximum(v_orig, 1e-10)) if obs == "y3" else v_orig
                coord = np.clip(coord, d["x_min"] + 1e-6, d["x_max"] - 1e-6)
                dbar_dcoord = d["dA"](coord)
                dbar_dv = (dbar_dcoord / v_orig) if obs == "y3" else dbar_dcoord
                return -dv * a * dbar_dv
            s_lo = bS_lo + eval_t(v_lo, dv_lo, as_lo)
            s_hi = bS_hi + eval_t(v_hi, dv_hi, as_hi)
        else:
            raise ValueError(f"Unknown np_scheme {np_scheme}")

        return (s_lo - s_hi) / width


def fit_peak_powerlaws(hepdata):
    """Estimate v_peak(Q) = v0 * (91.2/Q)^a from HEPData spectra (following the functional form in 2501.18173 Sec. 2.3)."""
    peaks = {}
    for obs in ("T", "C", "y3"):
        qs, vs = [], []
        for sp in hepdata["spectra"]:
            if sp["obs"] != obs or sp["Q"] < 30.0:
                continue
            bs = sp["bins"]
            best = max(bs, key=lambda b: b["val"])
            v_p = math.exp(best["x"]) if obs == "y3" else best["x"]
            qs.append(sp["Q"]); vs.append(v_p)
        # Fit ln(v_p) = ln(v0) + a * ln(91.2 / Q)
        x = np.log(91.2 / np.array(qs))
        y = np.log(np.array(vs))
        a, lv0 = np.polyfit(x, y, 1)
        peaks[obs] = (float(math.exp(lv0)), float(a))
    return peaks


def select_dataset(hepdata, theory, peaks, C_ll=2.0, scale_mode="dyn", scale_fac=1.0,
                   mu_min_gev=4.0, obs_set=("C", "T", "y3"),
                   v_max_map=None, region="full",
                   q_min=0.0, q_max=999.0, exps=None, exclude_l3_206=False,
                   exclude_keys=None, cov_mode="block_MO", scale_cut_fac=None):
    """Build flattened bin list, data vector, and inverse covariance matrix."""
    if v_max_map is None:
        v_max_map = {"T": 0.30, "C": 0.60, "y3": 0.30}
    # Shape thresholds for separate and simultaneous region fits.
    split_map = {"T": 0.15, "C": 0.40, "y3": 0.08}
    cut_fac = scale_fac if scale_cut_fac is None else scale_cut_fac

    items = []
    for sp in hepdata["spectra"]:
        obs = sp["obs"]
        if obs not in obs_set:
            continue
        Q = sp["Q"]
        if Q < q_min or Q > q_max:
            continue
        if exps is not None and sp["exp"] not in exps:
            continue
        if exclude_l3_206 and sp["exp"] == "L3" and Q > 205.0:
            continue
        if exclude_keys is not None and (sp["exp"], obs, round(Q, 1)) in exclude_keys:
            continue

        v0, ap = peaks[obs]
        # For y_3, freeze lower limit at Z pole for Q > M_Z (2501.18173 Sec. 2.3)
        q_eff = min(Q, 91.2) if obs == "y3" else Q
        v_peak_q = v0 * (91.2 / q_eff) ** ap
        v_lo_ll = C_ll * v_peak_q
        # Enforce running scale mu_R(v) >= mu_min_gev
        if scale_mode in ("dyn", "dyn_edge"):
            d = theory.obs_data[obs]
            # cut_fac * Q * kt_a * v^kt_b >= mu_min_gev
            v_lo_sc = (mu_min_gev / (cut_fac * Q * d["kt_a"])) ** (1.0 / d["kt_b"])
        elif scale_mode == "fixed":
            v_lo_sc = 0.0 if (cut_fac * Q >= mu_min_gev) else 1.0
        else:
            raise ValueError(f"Unknown scale mode {scale_mode}")
        v_min = max(v_lo_ll, v_lo_sc)
        v_max = v_max_map[obs]

        if region == "lo":
            v_max = min(v_max, split_map[obs])
        elif region == "hi":
            v_min = max(v_min, split_map[obs])

        for b in sp["bins"]:
            xlo, xhi = b["lo"], b["hi"]
            xc = 0.5 * (xlo + xhi)
            vc = math.exp(xc) if obs == "y3" else xc
            vlo = math.exp(xlo) if obs == "y3" else xlo
            vhi = math.exp(xhi) if obs == "y3" else xhi
            # Keep bins fully inside [v_min, v_max] (check edge safety)
            if vlo >= v_min and vhi <= v_max:
                reg_tag = "lo" if vc < split_map[obs] else "hi"
                items.append({
                    "exp": sp["exp"], "obs": obs, "Q": Q,
                    "lo": xlo, "hi": xhi, "x": xc, "vc": vc,
                    "val": b["val"], "stat": b["stat"], "sys": b["sys"],
                    "reg": reg_tag,
                })

    # Each (obs, Q, exp) spectrum defines a covariance block.
    groups = {}
    for idx, it in enumerate(items):
        key = (it["obs"], it["Q"], it["exp"])
        groups.setdefault(key, []).append(idx)
    grp_list = []
    for (obs, Q, exp), idxs in sorted(groups.items()):
        grp_list.append({
            "obs": obs, "Q": Q, "exp": exp,
            "idxs": np.array(idxs, dtype=int),
            "lo": np.array([items[i]["lo"] for i in idxs], dtype=float),
            "hi": np.array([items[i]["hi"] for i in idxs], dtype=float),
            "reg": np.array([0 if items[i]["reg"] == "lo" else 1 for i in idxs], dtype=int),
        })

    n = len(items)
    y = np.array([it["val"] for it in items], dtype=float)
    stat = np.array([it["stat"] for it in items], dtype=float)
    sys_e = np.array([it["sys"] for it in items], dtype=float)

    V = np.diag(stat**2 + sys_e**2)
    if cov_mode == "block_MO":
        # Minimal-overlap systematic correlation within each (exp, obs, Q) spectrum
        for g in grp_list:
            ii = g["idxs"]
            s = sys_e[ii]
            mo = np.minimum(s[:, None]**2, s[None, :]**2)
            np.fill_diagonal(mo, s**2)
            V[np.ix_(ii, ii)] = np.diag(stat[ii]**2) + mo
    elif cov_mode == "exp_obs_MO":
        # MO across energies within each (exp, obs)
        eo = {}
        for idx, it in enumerate(items):
            eo.setdefault((it["exp"], it["obs"]), []).append(idx)
        for ii in eo.values():
            ii = np.array(ii, dtype=int)
            s = sys_e[ii]
            mo = np.minimum(s[:, None]**2, s[None, :]**2)
            np.fill_diagonal(mo, s**2)
            V[np.ix_(ii, ii)] = np.diag(stat[ii]**2) + mo
    elif cov_mode == "global_MO":
        mo = np.minimum(sys_e[:, None]**2, sys_e[None, :]**2)
        np.fill_diagonal(mo, sys_e**2)
        V = np.diag(stat**2) + mo
    elif cov_mode == "diag":
        pass
    elif cov_mode == "stat_only":
        V = np.diag(stat**2)
    else:
        raise ValueError(f"Unknown cov_mode {cov_mode}")

    # Ensure numerical stability via small jitter only if singular
    eigmin = np.linalg.eigvalsh(V)[0]
    if eigmin <= 0:
        V = V + np.eye(n) * (abs(eigmin) + 1e-18)
    # The Cholesky factor also supplies the whitening transform for checks.
    L = np.linalg.cholesky(V)
    Linv = np.linalg.inv(L)
    Vinv = Linv.T @ Linv
    return {"n": n, "items": items, "groups": grp_list, "y": y, "V": V, "chol": L, "Vinv": Vinv}


class FastModel:
    """Precomputed bin and scale arrays used in the objective function."""
    def __init__(self, dataset, theory, scale_mode="dyn", scale_fac=1.0, order=3,
                 zeta_mode="3j", np_scheme="a", use_recoil=True, y3_milan=MILAN, np_err_sign=0.0):
        self.dataset = dataset
        self.theory = theory
        self.order = order
        self.np_scheme = np_scheme
        self.np_err_sign = np_err_sign
        self.zeta_mode = zeta_mode
        self.n = dataset["n"]
        self.y = dataset["y"]
        self.Vinv = dataset["Vinv"]

        n = self.n
        self.obs_id = np.empty(n, dtype=int)  # 0=C, 1=T, 2=y3
        self.reg_id = np.empty(n, dtype=int)  # 0=lo, 1=hi
        self.Q = np.empty(n, dtype=float)
        self.lo = np.empty(n, dtype=float)
        self.hi = np.empty(n, dtype=float)
        self.v_lo = np.empty(n, dtype=float)
        self.v_hi = np.empty(n, dtype=float)
        self.width = np.empty(n, dtype=float)
        self.muR_lo = np.empty(n, dtype=float)
        self.muR_hi = np.empty(n, dtype=float)
        self.bA_lo = np.empty(n, dtype=float); self.bB_lo = np.empty(n, dtype=float); self.bC_lo = np.empty(n, dtype=float)
        self.bA_hi = np.empty(n, dtype=float); self.bB_hi = np.empty(n, dtype=float); self.bC_hi = np.empty(n, dtype=float)
        self.dA_lo = np.empty(n, dtype=float); self.dA_hi = np.empty(n, dtype=float)
        self.z_lo = np.empty(n, dtype=float); self.z_hi = np.empty(n, dtype=float)
        self.c2_lo = np.empty(n, dtype=float); self.c2_hi = np.empty(n, dtype=float)
        self.milan = np.empty(n, dtype=float)

        omap = {"C": 0, "T": 1, "y3": 2}
        for i, it in enumerate(dataset["items"]):
            obs = it["obs"]
            d = theory.obs_data[obs]
            self.obs_id[i] = omap[obs]
            self.reg_id[i] = 0 if it["reg"] == "lo" else 1
            Q = it["Q"]; lo = it["lo"]; hi = it["hi"]
            self.Q[i] = Q; self.lo[i] = lo; self.hi[i] = hi; self.width[i] = hi - lo
            vlo = math.exp(lo) if obs == "y3" else lo
            vhi = math.exp(hi) if obs == "y3" else hi
            self.v_lo[i] = vlo; self.v_hi[i] = vhi
            if scale_mode == "dyn":
                # Primary fit: one scale at the arithmetic midpoint in linear v.
                vmid = 0.5 * (vlo + vhi)
                mm = max(1.0, scale_fac * Q * d["kt_a"] * (max(vmid, 1e-6) ** d["kt_b"]))
                self.muR_lo[i] = mm
                self.muR_hi[i] = mm
            elif scale_mode == "dyn_edge":
                # Endpoint prescription of arXiv:2501.18173 Sec. 2.1.
                self.muR_lo[i] = max(1.0, scale_fac * Q * d["kt_a"] * (max(vlo, 1e-6) ** d["kt_b"]))
                self.muR_hi[i] = max(1.0, scale_fac * Q * d["kt_a"] * (max(vhi, 1e-6) ** d["kt_b"]))
            elif scale_mode == "fixed":
                self.muR_lo[i] = max(1.0, scale_fac * Q)
                self.muR_hi[i] = max(1.0, scale_fac * Q)
            else:
                raise ValueError(f"Unknown scale mode {scale_mode}")
            clo = float(np.clip(lo, d["x_min"] + 1e-6, d["x_max"] - 1e-6))
            chi = float(np.clip(hi, d["x_min"] + 1e-6, d["x_max"] - 1e-6))
            self.bA_lo[i] = float(d["barA"](clo)); self.bB_lo[i] = float(d["barB"](clo)); self.bC_lo[i] = float(d["barC"](clo))
            self.bA_hi[i] = float(d["barA"](chi)); self.bB_hi[i] = float(d["barB"](chi)); self.bC_hi[i] = float(d["barC"](chi))
            self.dA_lo[i] = float(d["dA"](clo)); self.dA_hi[i] = float(d["dA"](chi))
            if zeta_mode == "2j":
                self.z_lo[i] = d["zeta_2j"]; self.z_hi[i] = d["zeta_2j"]
                self.c2_lo[i] = 0.0; self.c2_hi[i] = 0.0
            elif zeta_mode == "none":
                self.z_lo[i] = 0.0; self.z_hi[i] = 0.0
                self.c2_lo[i] = 0.0; self.c2_hi[i] = 0.0
            else:
                self.z_lo[i] = float(d["zeta"](vlo)); self.z_hi[i] = float(d["zeta"](vhi))
                if use_recoil and np_scheme != "d":
                    self.c2_lo[i] = float(d["c2"](vlo)); self.c2_hi[i] = float(d["c2"](vhi))
                else:
                    self.c2_lo[i] = 0.0; self.c2_hi[i] = 0.0
            self.milan[i] = y3_milan if obs == "y3" else MILAN

        self.lx_lo = np.log(self.muR_lo / self.Q)
        self.lx_hi = np.log(self.muR_hi / self.Q)
        self.L_lo = np.log(self.muR_lo / MU_I)
        self.L_hi = np.log(self.muR_hi / MU_I)
        self.pref_lo = self.milan * (MU_I / self.Q) * (4.0 * CF / (math.pi**2))
        self.pref_hi = self.pref_lo
        self.t_tot_lo = 2.0 * np.log(self.muR_lo / MZ)
        self.t_tot_hi = 2.0 * np.log(self.muR_hi / MZ)
        # Precompute index masks per observable
        self.idx_obs = [np.where(self.obs_id == k)[0] for k in range(3)]
        self.obs_names = ("C", "T", "y3")
        # Precompute pure-linear-shift scale polynomials
        self.cB_lo = 2.0 * BETA0 * self.lx_lo - SIGMA1
        self.cB_hi = 2.0 * BETA0 * self.lx_hi - SIGMA1
        self.cA2_lo = BETA0 * self.lx_lo - SIGMA1
        self.cA2_hi = BETA0 * self.lx_hi - SIGMA1
        # The coefficient at O(a^3) includes -2*beta0*sigma1*ln(xR)
        # from the expansion of the normalized cross section.
        self.cA3_lo = (0.5 * BETA1 * self.lx_lo + BETA0**2 * self.lx_lo**2
                       - 2.0 * BETA0 * SIGMA1 * self.lx_lo + SIGMA1**2 - SIGMA2)
        self.cA3_hi = (0.5 * BETA1 * self.lx_hi + BETA0**2 * self.lx_hi**2
                       - 2.0 * BETA0 * SIGMA1 * self.lx_hi + SIGMA1**2 - SIGMA2)
        self.sub_c2_lo = K1_CMW + BETA0 * (self.L_lo + 1.0)
        self.sub_c2_hi = K1_CMW + BETA0 * (self.L_hi + 1.0)
        self.sub_c3_lo = K2_CMW + 2.0*K1_CMW*BETA0*(self.L_lo+1.0) + BETA0**2*(self.L_lo**2+2.0*self.L_lo+2.0) + 0.5*BETA1*(self.L_lo+1.0)
        self.sub_c3_hi = K2_CMW + 2.0*K1_CMW*BETA0*(self.L_hi+1.0) + BETA0**2*(self.L_hi**2+2.0*self.L_hi+2.0) + 0.5*BETA1*(self.L_hi+1.0)
        # Store the requested scale and recoil prescriptions.
        self.use_recoil = use_recoil
        self.scale_mode = scale_mode
        self.scale_fac = scale_fac
        # For profile and contour scans many alpha0 values use the very
        # same alpha_s. Cache just that pair of running-coupling arrays.
        self._run_key = None

    @staticmethod
    def _rk4_a(t_tot, as_mz, nloops=3):
        """Return a = alpha_s(mu)/(2*pi) from 3- or 4-loop RK4 (12 steps)."""
        dt = t_tot / 12.0
        x = np.full_like(t_tot, as_mz / (4.0 * math.pi))
        if nloops == 4:
            for _ in range(12):
                x2 = x * x; k1 = -BETA0*x2 - BETA1*x2*x - BETA2_4PI*x2*x2 - BETA3_4PI*x2*x2*x
                y = x + 0.5*dt*k1; y2 = y*y; k2 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2 - BETA3_4PI*y2*y2*y
                y = x + 0.5*dt*k2; y2 = y*y; k3 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2 - BETA3_4PI*y2*y2*y
                y = x + dt*k3;     y2 = y*y; k4 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2 - BETA3_4PI*y2*y2*y
                x = x + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
        else:
            for _ in range(12):
                x2 = x * x; k1 = -BETA0*x2 - BETA1*x2*x - BETA2_4PI*x2*x2
                y = x + 0.5*dt*k1; y2 = y*y; k2 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2
                y = x + 0.5*dt*k2; y2 = y*y; k3 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2
                y = x + dt*k3;     y2 = y*y; k4 = -BETA0*y2 - BETA1*y2*y - BETA2_4PI*y2*y2
                x = x + (dt / 6.0) * (k1 + 2.0*k2 + 2.0*k3 + k4)
        return 2.0 * x

    def predict(self, as_mz, a0_vec):
        """Vectorized prediction for all n bins; a0_vec has shape (n,)."""
        nl = getattr(self, "nloops", 3)
        key = (float(as_mz), nl)
        if self._run_key != key:
            self._a_lo = self._rk4_a(self.t_tot_lo, as_mz, nl)
            self._a_hi = (self._rk4_a(self.t_tot_hi, as_mz, nl)
                          if self.scale_mode == "dyn_edge" else self._a_lo)
            self._run_key = key
        a_lo, a_hi = self._a_lo, self._a_hi
        sub_lo = a_lo
        sub_hi = a_hi
        if self.order >= 2:
            sub_lo = sub_lo + a_lo*a_lo*self.sub_c2_lo
            sub_hi = sub_hi + a_hi*a_hi*self.sub_c2_hi
        if self.order >= 3:
            sub_lo = sub_lo + a_lo**3*self.sub_c3_lo
            sub_hi = sub_hi + a_hi**3*self.sub_c3_hi
        hnp_lo = self.pref_lo * (a0_vec - 2.0*math.pi*sub_lo)
        hnp_hi = self.pref_hi * (a0_vec - 2.0*math.pi*sub_hi)
        if self.zeta_mode == "none":
            dv_lo = np.zeros(self.n); dv_hi = np.zeros(self.n)
            K_lo = dv_lo; K_hi = dv_hi
        else:
            if self.use_recoil and self.np_scheme != "d" and self.zeta_mode == "3j":
                K_lo = np.clip(self.c2_lo * hnp_lo, -0.5, 0.5)
                K_hi = np.clip(self.c2_hi * hnp_hi, -0.5, 0.5)
            else:
                K_lo = 0.0; K_hi = 0.0
            dv_lo = self.z_lo * hnp_lo * (1.0 + K_lo)
            dv_hi = self.z_hi * hnp_hi * (1.0 + K_hi)

        # Evaluate shifted cumulative bar_Sigma for each observable
        def eval_pt(a, bA, bB, bC, cA2, cB, cA3):
            r = a * bA
            if self.order >= 2: r = r + a*a*(bB + bA*cA2)
            if self.order >= 3: r = r + a**3*(bC + bB*cB + bA*cA3)
            return r

        if self.np_scheme in ("a", "d"):
            vlo_s = np.maximum(self.v_lo - dv_lo, 1e-5)
            vhi_s = np.maximum(self.v_hi - dv_hi, 1e-5)
            bAs_lo = np.empty(self.n); bBs_lo = np.empty(self.n); bCs_lo = np.empty(self.n)
            bAs_hi = np.empty(self.n); bBs_hi = np.empty(self.n); bCs_hi = np.empty(self.n)
            for k, obs in enumerate(self.obs_names):
                ii = self.idx_obs[k]
                if len(ii) == 0: continue
                d = self.theory.obs_data[obs]
                cl = np.clip(np.log(vlo_s[ii]) if obs == "y3" else vlo_s[ii], d["x_min"]+1e-6, d["x_max"]-1e-6)
                ch = np.clip(np.log(vhi_s[ii]) if obs == "y3" else vhi_s[ii], d["x_min"]+1e-6, d["x_max"]-1e-6)
                bAs_lo[ii] = d["barA"](cl); bBs_lo[ii] = d["barB"](cl); bCs_lo[ii] = d["barC"](cl)
                bAs_hi[ii] = d["barA"](ch); bBs_hi[ii] = d["barB"](ch); bCs_hi[ii] = d["barC"](ch)
            s_lo = eval_pt(a_lo, bAs_lo, bBs_lo, bCs_lo, self.cA2_lo, self.cB_lo, self.cA3_lo)
            s_hi = eval_pt(a_hi, bAs_hi, bBs_hi, bCs_hi, self.cA2_hi, self.cB_hi, self.cA3_hi)
            if self.np_err_sign != 0.0:
                p_lo = eval_pt(a_lo, self.bA_lo, self.bB_lo, self.bC_lo, self.cA2_lo, self.cB_lo, self.cA3_lo)
                p_hi = eval_pt(a_hi, self.bA_hi, self.bB_hi, self.bC_hi, self.cA2_hi, self.cB_hi, self.cA3_hi)
                s_lo = s_lo + self.np_err_sign * np.abs(s_lo - p_lo) * np.abs(K_lo)
                s_hi = s_hi + self.np_err_sign * np.abs(s_hi - p_hi) * np.abs(K_hi)
        elif self.np_scheme == "b":
            vlo_s = np.maximum(self.v_lo - dv_lo, 1e-5)
            vhi_s = np.maximum(self.v_hi - dv_hi, 1e-5)
            bAs_lo = np.empty(self.n); bAs_hi = np.empty(self.n)
            for k, obs in enumerate(self.obs_names):
                ii = self.idx_obs[k]
                if len(ii) == 0: continue
                d = self.theory.obs_data[obs]
                cl = np.clip(np.log(vlo_s[ii]) if obs == "y3" else vlo_s[ii], d["x_min"]+1e-6, d["x_max"]-1e-6)
                ch = np.clip(np.log(vhi_s[ii]) if obs == "y3" else vhi_s[ii], d["x_min"]+1e-6, d["x_max"]-1e-6)
                bAs_lo[ii] = d["barA"](cl); bAs_hi[ii] = d["barA"](ch)
            s_lo = eval_pt(a_lo, self.bA_lo, self.bB_lo, self.bC_lo, self.cA2_lo, self.cB_lo, self.cA3_lo) + a_lo*(bAs_lo - self.bA_lo)
            s_hi = eval_pt(a_hi, self.bA_hi, self.bB_hi, self.bC_hi, self.cA2_hi, self.cB_hi, self.cA3_hi) + a_hi*(bAs_hi - self.bA_hi)
        elif self.np_scheme == "c":
            dbar_dv_lo = np.where(self.obs_id == 2, self.dA_lo / self.v_lo, self.dA_lo)
            dbar_dv_hi = np.where(self.obs_id == 2, self.dA_hi / self.v_hi, self.dA_hi)
            s_lo = eval_pt(a_lo, self.bA_lo, self.bB_lo, self.bC_lo, self.cA2_lo, self.cB_lo, self.cA3_lo) - dv_lo * a_lo * dbar_dv_lo
            s_hi = eval_pt(a_hi, self.bA_hi, self.bB_hi, self.bC_hi, self.cA2_hi, self.cB_hi, self.cA3_hi) - dv_hi * a_hi * dbar_dv_hi
        else:
            raise ValueError(f"Unknown np_scheme {self.np_scheme}")
        return (s_lo - s_hi) / self.width


def run_fit(dataset, theory, grouping,
            scale_mode="dyn", scale_fac=1.0, order=3,
            zeta_mode="3j", np_scheme="a", use_recoil=True,
            y3_milan=MILAN, np_err_sign=0.0,
            profile_errors=False, init_x=None, nloops=3, extra_starts=()):
    """Fit alpha_s(M_Z) and one alpha_0 per group defined in `grouping`."""
    n_np = len(set(grouping.values()))
    fm = FastModel(dataset, theory, scale_mode, scale_fac, order, zeta_mode, np_scheme, use_recoil, y3_milan, np_err_sign)
    fm.nloops = nloops
    n_data = fm.n
    y = fm.y
    Vinv = fm.Vinv

    # Map each bin i -> group index 0..n_np-1 once
    bin_gid = np.empty(n_data, dtype=int)
    omap_inv = ("C", "T", "y3")
    for i in range(n_data):
        obs = omap_inv[fm.obs_id[i]]
        reg_s = "lo" if fm.reg_id[i] == 0 else "hi"
        bin_gid[i] = grouping[(obs, reg_s)] if (obs, reg_s) in grouping else grouping[obs]

    def chi2_fn(theta):
        as_mz = theta[0]
        if as_mz < 0.08 or as_mz > 0.16:
            return 1e12
        a0s = theta[1:]
        if np.any(a0s < -1.0) or np.any(a0s > 2.5):
            return 1e12
        pred = fm.predict(as_mz, a0s[bin_gid])
        r = y - pred
        return float(r @ (Vinv @ r))

    def per_obs_chi2(theta):
        pred_all = fm.predict(theta[0], theta[1:][bin_gid])
        out = {}
        for k, obs in enumerate(("C", "T", "y3")):
            ii = fm.idx_obs[k]
            if len(ii) == 0: continue
            r = y[ii] - pred_all[ii]
            Vsub = dataset["V"][np.ix_(ii, ii)]
            c = float(r @ np.linalg.solve(Vsub, r))
            out[obs] = {"n": int(len(ii)), "chi2": c, "chi2_per_n": c / len(ii)}
        return out

    starts = [np.array([0.116] + [0.50] * n_np, dtype=float),
              np.array([0.120] + [0.55] * n_np, dtype=float)]
    if init_x is not None:
        starts.insert(0, np.asarray(init_x, dtype=float))
    starts.extend(np.asarray(x, dtype=float) for x in extra_starts)
    minima = []
    best_x = starts[0]; best_f = chi2_fn(best_x)
    for x0 in starts:
        res1 = minimize(chi2_fn, x0, method="Nelder-Mead",
                        options={"xatol": 1e-5, "fatol": 1e-4, "maxiter": 600 + 250*n_np})
        res2 = minimize(chi2_fn, res1.x, method="Powell",
                        options={"xtol": 1e-5, "ftol": 1e-5, "maxiter": 250})
        cand_x = res2.x if res2.fun <= res1.fun else res1.x
        cand_f = min(res1.fun, res2.fun)
        if extra_starts:
            minima.append({"initial": x0.tolist(), "solution": cand_x.tolist(),
                           "chi2": float(cand_f)})
        if cand_f < best_f:
            best_x, best_f = cand_x, cand_f

    # Central-difference Hessian for local covariance and correlations
    p = len(best_x)
    h = np.array([2e-4] + [3e-3] * n_np, dtype=float)
    H = np.zeros((p, p), dtype=float)
    for i in range(p):
        ei = np.zeros(p); ei[i] = h[i]
        fp = chi2_fn(best_x + ei); f_m = chi2_fn(best_x - ei)
        H[i, i] = (fp - 2.0 * best_f + f_m) / (h[i] ** 2)
        for j in range(i + 1, p):
            ej = np.zeros(p); ej[j] = h[j]
            fpp = chi2_fn(best_x + ei + ej)
            fpm = chi2_fn(best_x + ei - ej)
            fmp = chi2_fn(best_x - ei + ej)
            fmm = chi2_fn(best_x - ei - ej)
            val = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
            H[i, j] = H[j, i] = val
    # Covariance matrix for Delta chi2 = 1 is 2 * H^{-1}
    try:
        cov = 2.0 * np.linalg.inv(H)
        errs = np.sqrt(np.maximum(0.0, np.diag(cov)))
        corr = cov / np.outer(np.maximum(errs, 1e-12), np.maximum(errs, 1e-12))
    except np.linalg.LinAlgError:
        cov = np.full((p, p), np.nan)
        errs = np.full(p, np.nan)
        corr = np.full((p, p), np.nan)

    # Optional numerical profile Delta chi2 = 1 interval for alpha_s
    prof = None
    if profile_errors and np.isfinite(errs[0]) and errs[0] > 0:
        def prof_chi2(as_val):
            def sub(a0s):
                return chi2_fn(np.concatenate([[as_val], a0s]))
            rr = minimize(sub, best_x[1:], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 250})
            return rr.fun
        def bisect_side(sgn):
            step = errs[0]
            lo_a, hi_a = best_x[0], best_x[0] + sgn * 1.5 * step
            for _ in range(4):
                if prof_chi2(hi_a) - best_f >= 1.0:
                    break
                hi_a += sgn * 1.0 * step
            else:
                return float(hi_a - best_x[0])
            for _ in range(10):
                mid = 0.5 * (lo_a + hi_a)
                if prof_chi2(mid) - best_f >= 1.0:
                    hi_a = mid
                else:
                    lo_a = mid
            return float(0.5 * (lo_a + hi_a) - best_x[0])
        prof = {"minus": bisect_side(-1.0), "plus": bisect_side(+1.0)}

    dof = n_data - p
    return {
        "n_data": int(n_data),
        "n_params": int(p),
        "dof": int(dof),
        "chi2": float(best_f),
        "chi2_dof": float(best_f / dof) if dof > 0 else float("nan"),
        "alpha_s": float(best_x[0]),
        "alpha_s_err": float(errs[0]),
        "alpha_s_prof": prof,
        "alpha0": [float(v) for v in best_x[1:]],
        "alpha0_err": [float(v) for v in errs[1:]],
        "cov": cov.tolist(),
        "corr": corr.tolist(),
        "per_obs_chi2": per_obs_chi2(best_x),
        **({"start_checks": minima} if extra_starts else {}),
    }


def run_region_fit(dataset, theory, grouping, region, scale_mode="dyn", init_x=None):
    """Check multiple minima in the separate high-shape fits.

    For 1-NP use a common alpha0. For 2- and 3-NP the last parameter
    represents y3. Log each local solution so the choice can be checked.
    """
    extra = []
    if region == "hi":
        n = len(set(grouping.values()))
        for a, ct, y in [(0.115, 0.65, 0.25), (0.110, 0.73, -0.25),
                         (0.125, 0.30, 0.40)]:
            extra.append([a, ct] if n == 1 else [a] + [ct]*(n-1) + [y])
    return run_fit(dataset, theory, grouping, scale_mode=scale_mode,
                   init_x=init_x, extra_starts=extra)


def main():
    t_start = time.time()
    weinz = json.loads((Path(__file__).resolve().parents[1] / "data/weinzierl_nnlo.json").read_text())
    zeta = json.loads((Path(__file__).resolve().parents[1] / "data/zeta_and_scale.json").read_text())
    hep = json.loads((Path(__file__).resolve().parents[1] / "data/hepdata_cty3.json").read_text())
    out_path = (Path(__file__).resolve().parents[1] / "data/fit_results.json")

    print(f"Constants check: BETA0={BETA0:.4f}, BETA1={BETA1:.4f}, SIGMA1={SIGMA1:.4f}, SIGMA2={SIGMA2:.5f} (R2*4={1.4092*4:.5f})")
    print(f"MILAN(nf=5)={MILAN:.5f}, K1={K1_CMW:.5f}, K2={K2_CMW:.5f}")
    print(f"alpha_s_run(MZ=91.1876->45.6, 3L)={alpha_s_run(45.6, 0.118, 3):.6f}, 4L={alpha_s_run(45.6, 0.118, 4):.6f}")

    theory = TheoryTable(weinz, zeta, interp_mode="pchip")
    peaks = fit_peak_powerlaws(hep)
    print("Peak power-law fits v_peak(Q) = v0 * (91.2/Q)^a:", {k: (round(v[0], 5), round(v[1], 3)) for k, v in peaks.items()})

    # Shared dataset. Both dynamical prescriptions use the same lower-edge cut.
    ds_all = select_dataset(hep, theory, peaks, C_ll=2.0, cov_mode="block_MO")
    cnt_obs = {o: sum(1 for it in ds_all["items"] if it["obs"] == o) for o in ("C", "T", "y3")}
    print(f"\nPrimary dataset (C_ll=2.0, dyn scale, block_MO): {ds_all['n']} bins = {cnt_obs}")

    # =========================================================================
    # 1. BASELINE & UNIVERSALITY-CLASS FITS (primary setup)
    # =========================================================================
    results = {"meta": {"MILAN": MILAN, "K1": K1_CMW, "K2": K2_CMW, "SIGMA2": SIGMA2,
                        "primary_scale": "dyn: one mu0 at the arithmetic midpoint in linear v",
                        "endpoint_scale": "scale_var.dyn_edge_mu0: separate mu0 at each unshifted edge (2501.18173 Sec. 2.1)",
                        "summary_budget_bins": "midpoint with cuts reapplied at each scale",
                        "missing_values": "null denotes undefined errors, e.g. an unidentifiable alpha0 at zero shift",
                        "peaks": peaks, "primary_bins": cnt_obs, "primary_n": ds_all["n"]},
               "primary": {}, "scale_var": {}, "np_variations": {}, "range_and_region": {},
               "cov_models": {}, "energy_subsets": {}, "convergence": {}, "nz_exact_match": {}}

    print("\n=== 1. PRIMARY FITS (standard HEPData, midpoint mu_0, NNLO, zeta(v), block_MO) ===")
    ds_C = select_dataset(hep, theory, peaks, obs_set=("C",), cov_mode="block_MO")
    ds_T = select_dataset(hep, theory, peaks, obs_set=("T",), cov_mode="block_MO")
    ds_Y = select_dataset(hep, theory, peaks, obs_set=("y3",), cov_mode="block_MO")
    ds_CT = select_dataset(hep, theory, peaks, obs_set=("C", "T"), cov_mode="block_MO")

    specs = [
        ("C",             ds_C,   {"C": 0}),
        ("T",             ds_T,   {"T": 0}),
        ("y3",            ds_Y,   {"y3": 0}),
        ("CT_1NP",        ds_CT,  {"C": 0, "T": 0}),
        ("CT_2NP",        ds_CT,  {"C": 0, "T": 1}),
        ("CTy3_1NP",      ds_all, {"C": 0, "T": 0, "y3": 0}),
        ("CTy3_2NP_CT_y3",ds_all, {"C": 0, "T": 0, "y3": 1}),
        ("CTy3_2NP_Cy3_T",ds_all, {"C": 0, "T": 1, "y3": 0}),
        ("CTy3_2NP_Ty3_C",ds_all, {"C": 1, "T": 0, "y3": 0}),
        ("CTy3_3NP",      ds_all, {"C": 0, "T": 1, "y3": 2}),
    ]
    for name, ds, grp in specs:
        ix = None
        if name in ("CTy3_2NP_CT_y3", "CTy3_2NP_Cy3_T", "CTy3_2NP_Ty3_C"):
            p1 = results["primary"]["CTy3_1NP"]
            ix = [p1["alpha_s"], p1["alpha0"][0], p1["alpha0"][0]]
        elif name == "CTy3_3NP":
            p2 = results["primary"]["CTy3_2NP_CT_y3"]
            ix = [p2["alpha_s"], p2["alpha0"][0], p2["alpha0"][0], p2["alpha0"][1]]
        elif name == "CT_2NP":
            p1c = results["primary"]["CT_1NP"]
            ix = [p1c["alpha_s"], p1c["alpha0"][0], p1c["alpha0"][0]]
        r = run_fit(ds, theory, grp, profile_errors=True, init_x=ix)
        results["primary"][name] = r
        a0s = ", ".join(f"{v:.4f}±{e:.4f}" for v, e in zip(r["alpha0"], r["alpha0_err"]))
        pr = r["alpha_s_prof"]
        pstr = f"({pr['minus']:+.5f}/{pr['plus']:+.5f})" if pr else ""
        print(f"  {name:16s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} {pstr} | a0=[{a0s}] | chi2/dof={r['chi2']:.2f}/{r['dof']} ({r['chi2_dof']:.3f})")

    # Nested differences with asymptotic chi-square reference probabilities
    def wilks(r_null, r_alt):
        dchi2 = r_null["chi2"] - r_alt["chi2"]
        ddf = r_null["dof"] - r_alt["dof"]
        pval = float(chi2_dist.sf(max(0.0, dchi2), ddf))
        return {"dchi2": float(dchi2), "ddf": int(ddf), "p_value": pval,
                "sigma_equiv": float(math.sqrt(max(0.0, dchi2))) if ddf == 1 else None}

    p = results["primary"]
    free_chi2 = p["C"]["chi2"] + p["T"]["chi2"] + p["y3"]["chi2"]
    free_dof = p["C"]["dof"] + p["T"]["dof"] + p["y3"]["dof"]
    free_r = {"chi2": free_chi2, "dof": free_dof}
    tests = {
        "CTy3_1NP_vs_2NP_CT_y3": wilks(p["CTy3_1NP"], p["CTy3_2NP_CT_y3"]),
        "CTy3_2NP_CT_y3_vs_3NP": wilks(p["CTy3_2NP_CT_y3"], p["CTy3_3NP"]),
        "CTy3_1NP_vs_3NP":       wilks(p["CTy3_1NP"], p["CTy3_3NP"]),
        "CTy3_1NP_vs_2NP_Cy3_T": wilks(p["CTy3_1NP"], p["CTy3_2NP_Cy3_T"]),
        "CTy3_1NP_vs_2NP_Ty3_C": wilks(p["CTy3_1NP"], p["CTy3_2NP_Ty3_C"]),
        "CT_1NP_vs_CT_2NP":      wilks(p["CT_1NP"], p["CT_2NP"]),
        "CTy3_3NP_vs_free_as":   wilks(p["CTy3_3NP"], free_r),
        "CTy3_1NP_vs_free_as":   wilks(p["CTy3_1NP"], free_r),
    }
    # Pairwise alpha0 difference significance in 3NP
    r3 = p["CTy3_3NP"]; cov3 = np.array(r3["cov"])
    def pair_diff(i, j):
        d = r3["alpha0"][i] - r3["alpha0"][j]
        v = cov3[1+i, 1+i] + cov3[1+j, 1+j] - 2*cov3[1+i, 1+j]
        s = math.sqrt(max(0.0, v))
        return {"diff": float(d), "err": float(s), "z_score": float(d / s) if s > 0 else float("nan")}
    tests["a0_diff_C_minus_T_3NP"] = pair_diff(0, 1)
    tests["a0_diff_C_minus_y3_3NP"] = pair_diff(0, 2)
    tests["a0_diff_T_minus_y3_3NP"] = pair_diff(1, 2)
    results["wilks_tests"] = tests
    print("\n=== Wilks LR Tests ===")
    for k, v in tests.items():
        print(f"  {k:24s}: {v}")

    # =========================================================================
    # 2. SCALE VARIATIONS (mu_R = mu_0/2, 2*mu_0) & FIXED SCALE (Q/2, Q, 2Q)
    # =========================================================================
    print("\n=== 2. SCALE VARIATIONS ===")
    for fac in (0.5, 2.0):
        tag = f"mu0_x{fac}"
        results["scale_var"][tag] = {}
        ds_s = select_dataset(hep, theory, peaks, C_ll=2.0, scale_fac=fac, cov_mode="block_MO")
        for name, obs_set, grp in [
            ("C", ("C",), {"C": 0}),
            ("T", ("T",), {"T": 0}),
            ("y3", ("y3",), {"y3": 0}),
            ("CT_1NP", ("C", "T"), {"C": 0, "T": 0}),
            ("CT_2NP", ("C", "T"), {"C": 0, "T": 1}),
            ("CTy3_1NP", ("C", "T", "y3"), {"C": 0, "T": 0, "y3": 0}),
            ("CTy3_2NP_CT_y3", ("C", "T", "y3"), {"C": 0, "T": 0, "y3": 1}),
            ("CTy3_2NP_Cy3_T", ("C", "T", "y3"), {"C": 0, "T": 1, "y3": 0}),
            ("CTy3_2NP_Ty3_C", ("C", "T", "y3"), {"C": 1, "T": 0, "y3": 0}),
            ("CTy3_3NP", ("C", "T", "y3"), {"C": 0, "T": 1, "y3": 2}),
        ]:
            ds_sub = select_dataset(hep, theory, peaks, C_ll=2.0, scale_fac=fac, obs_set=obs_set, cov_mode="block_MO")
            ix = None
            if name in ("CTy3_2NP_CT_y3", "CTy3_2NP_Cy3_T", "CTy3_2NP_Ty3_C"):
                q1 = results["scale_var"][tag]["CTy3_1NP"]
                ix = [q1["alpha_s"], q1["alpha0"][0], q1["alpha0"][0]]
            elif name == "CTy3_3NP":
                q2 = results["scale_var"][tag]["CTy3_2NP_CT_y3"]
                ix = [q2["alpha_s"], q2["alpha0"][0], q2["alpha0"][0], q2["alpha0"][1]]
            elif name == "CT_2NP":
                qc = results["scale_var"][tag]["CT_1NP"]
                ix = [qc["alpha_s"], qc["alpha0"][0], qc["alpha0"][0]]
            r = run_fit(ds_sub, theory, grp, scale_fac=fac, init_x=ix)
            results["scale_var"][tag][name] = r
            print(f"  {tag} {name:15s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2']:.1f}/{r['dof']} ({r['chi2_dof']:.3f})")
        results["scale_var"][tag]["wilks_1vs2"] = wilks(results["scale_var"][tag]["CTy3_1NP"], results["scale_var"][tag]["CTy3_2NP_CT_y3"])
        results["scale_var"][tag]["wilks_2vs3"] = wilks(results["scale_var"][tag]["CTy3_2NP_CT_y3"], results["scale_var"][tag]["CTy3_3NP"])
        results["scale_var"][tag]["wilks_1vs3"] = wilks(results["scale_var"][tag]["CTy3_1NP"], results["scale_var"][tag]["CTy3_3NP"])
        # Repeat the joint fits on the primary bins at each scale.
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}), ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}), ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_all, theory, grp, scale_fac=fac)
            results["scale_var"][f"{tag}_fixedbins_{name}"] = r

    # Use the endpoint placement of arXiv:2501.18173 Sec. 2.1 on exactly
    # the primary bins. This changes both perturbative and subtraction scales.
    edge = results["scale_var"]["dyn_edge_mu0"] = {}
    for name, ds, grp in specs:
        r = run_fit(ds, theory, grp, scale_mode="dyn_edge", profile_errors=True)
        edge[name] = r
        print(f"  dyn_edge {name:15s}: as={r['alpha_s']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")
    edge["wilks_1vs2"] = wilks(edge["CTy3_1NP"], edge["CTy3_2NP_CT_y3"])
    edge["wilks_2vs3"] = wilks(edge["CTy3_2NP_CT_y3"], edge["CTy3_3NP"])
    edge["wilks_3vs_free_as"] = wilks(edge["CTy3_3NP"], {
        k: sum(edge[o][k] for o in ("C", "T", "y3")) for k in ("chi2", "dof")
    })

    # Fixed scales Q/4, Q/2, Q and 2Q, with individual fits and tests at Q/2.
    for xR in (0.25, 0.5, 1.0, 2.0):
        tag = f"fixed_Q_x{xR}"
        results["scale_var"][tag] = {}
        fixed_specs = [
            ("CTy3_1NP", ("C", "T", "y3"), {"C":0,"T":0,"y3":0}),
            ("CTy3_2NP_CT_y3", ("C", "T", "y3"), {"C":0,"T":0,"y3":1}),
            ("CTy3_3NP", ("C", "T", "y3"), {"C":0,"T":1,"y3":2}),
        ]
        if xR == 0.5:
            fixed_specs = [
                ("C", ("C",), {"C":0}), ("T", ("T",), {"T":0}), ("y3", ("y3",), {"y3":0}),
                ("CT_1NP", ("C","T"), {"C":0,"T":0}), ("CT_2NP", ("C","T"), {"C":0,"T":1}),
                ("CTy3_1NP", ("C","T","y3"), {"C":0,"T":0,"y3":0}),
                ("CTy3_2NP_CT_y3", ("C","T","y3"), {"C":0,"T":0,"y3":1}),
                ("CTy3_2NP_Cy3_T", ("C","T","y3"), {"C":0,"T":1,"y3":0}),
                ("CTy3_2NP_Ty3_C", ("C","T","y3"), {"C":1,"T":0,"y3":0}),
                ("CTy3_3NP", ("C","T","y3"), {"C":0,"T":1,"y3":2}),
            ]
        for name, obs_set, grp in fixed_specs:
            ds_f = {"C": ds_C, "T": ds_T, "y3": ds_Y}.get(name)
            if ds_f is None:
                ds_f = ds_CT if obs_set == ("C", "T") else ds_all
            ix = None
            if name in ("CTy3_2NP_CT_y3", "CTy3_2NP_Cy3_T", "CTy3_2NP_Ty3_C"):
                q1 = results["scale_var"][tag]["CTy3_1NP"]
                ix = [q1["alpha_s"], q1["alpha0"][0], q1["alpha0"][0]]
            elif name == "CTy3_3NP":
                q2 = results["scale_var"][tag]["CTy3_2NP_CT_y3"]
                ix = [q2["alpha_s"], q2["alpha0"][0], q2["alpha0"][0], q2["alpha0"][1]]
            r = run_fit(ds_f, theory, grp, scale_mode="fixed", scale_fac=xR, init_x=ix, profile_errors=(xR==0.5))
            results["scale_var"][tag][name] = r
            print(f"  {tag} {name:15s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2']:.1f}/{r['dof']} ({r['chi2_dof']:.3f})")
        results["scale_var"][tag]["wilks_1vs2"] = wilks(results["scale_var"][tag]["CTy3_1NP"], results["scale_var"][tag]["CTy3_2NP_CT_y3"])
        results["scale_var"][tag]["wilks_2vs3"] = wilks(results["scale_var"][tag]["CTy3_2NP_CT_y3"], results["scale_var"][tag]["CTy3_3NP"])
        results["scale_var"][tag]["wilks_1vs3"] = wilks(results["scale_var"][tag]["CTy3_1NP"], results["scale_var"][tag]["CTy3_3NP"])
    # Secondary fixed Q/2 NP checks (zeta_2j, scheme_d_noK, y3_milan_1, 4NP, 6NP)
    results["fixed_Q_half_checks"] = {}
    for tag, kw in [("zeta_2j", dict(zeta_mode="2j", use_recoil=False)),
                    ("scheme_d_noK", dict(np_scheme="d", use_recoil=False)),
                    ("y3_milan_1", dict(y3_milan=1.0))]:
        results["fixed_Q_half_checks"][tag] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}), ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}), ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_all, theory, grp, scale_mode="fixed", scale_fac=0.5, **kw)
            results["fixed_Q_half_checks"][tag][name] = r
            print(f"  Q/2 {tag:12s} {name:15s}: as={r['alpha_s']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")
    # ALEPH 91.2, fixed Q/2, standard scheme with the peak-based cuts
    ds_al91 = select_dataset(hep, theory, peaks, C_ll=2.0, scale_mode="fixed", scale_fac=0.5, q_min=90.0, q_max=92.0, exps=("ALEPH",))
    results["nz2023_aleph91"] = {}
    for name, obs_set, grp in [("C",("C",),{"C":0}),("T",("T",),{"T":0}),("y3",("y3",),{"y3":0}),
                               ("CT_1NP",("C","T"),{"C":0,"T":0}),("CTy3_1NP",("C","T","y3"),{"C":0,"T":0,"y3":0}),
                               ("CTy3_2NP_CT_y3",("C","T","y3"),{"C":0,"T":0,"y3":1}),("CTy3_3NP",("C","T","y3"),{"C":0,"T":1,"y3":2})]:
        dss = select_dataset(hep, theory, peaks, C_ll=2.0, scale_mode="fixed", scale_fac=0.5, obs_set=obs_set, q_min=90.0, q_max=92.0, exps=("ALEPH",))
        r = run_fit(dss, theory, grp, scale_mode="fixed", scale_fac=0.5)
        results["nz2023_aleph91"][name] = r
        print(f"  ALEPH91(Q/2) {name:15s} (n={dss['n']:2d}): as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2']:.2f}/{r['dof']}")

    # =========================================================================
    # 3. NP SCHEMES, ZETA(0) vs ZETA(v), ORDER (NLO vs NNLO), y3 MILAN CHECK
    # =========================================================================
    print("\n=== 3. NP SCHEME, ZETA(0), ORDER, & MILAN VARIATIONS ===")
    np_configs = [
        ("zeta_2j",          dict(zeta_mode="2j", np_scheme="a", use_recoil=False)),
        ("scheme_b",         dict(np_scheme="b")),
        ("scheme_c",         dict(np_scheme="c")),
        ("scheme_d_noK",     dict(np_scheme="d", use_recoil=False)),
        ("np_up",            dict(np_err_sign=+1.0)),
        ("np_dn",            dict(np_err_sign=-1.0)),
        ("NLO_Oas2",         dict(order=2)),
        ("y3_milan_1",       dict(y3_milan=1.0)),
        ("no_NP_pure_FO",    dict(zeta_mode="none")),
    ]
    for tag, kw in np_configs:
        results["np_variations"][tag] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}),
                          ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}),
                          ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            if tag == "no_NP_pure_FO" and name != "CTy3_1NP":
                continue
            r = run_fit(ds_all, theory, grp, **kw)
            results["np_variations"][tag][name] = r
            print(f"  {tag:14s} {name:15s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")

    # Single-obs zeta(0) check for comparison to 2501.18173 Table 7
    results["np_variations"]["zeta_2j_singles"] = {}
    for name, ds, grp in [("C", ds_C, {"C":0}), ("T", ds_T, {"T":0}), ("y3", ds_Y, {"y3":0})]:
        r = run_fit(ds, theory, grp, zeta_mode="2j", use_recoil=False)
        results["np_variations"]["zeta_2j_singles"][name] = r
        print(f"  zeta_2j        {name:15s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")

    # =========================================================================
    # 4. Fit ranges and separate and simultaneous region fits
    # =========================================================================
    print("\n=== 4. FIT-RANGE & REGION-SPLIT FITS ===")
    for cll in (1.5, 2.0, 3.0):
        ds_c = select_dataset(hep, theory, peaks, C_ll=cll, cov_mode="block_MO")
        results["range_and_region"][f"Cll_{cll}"] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}),
                          ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}),
                          ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_c, theory, grp)
            results["range_and_region"][f"Cll_{cll}"][name] = r
            print(f"  Cll={cll} {name:15s} (n={ds_c['n']}): as={r['alpha_s']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")

    # Separate region fits: lo (near-dijet) vs hi (hard 3-jet)
    for reg in ("lo", "hi"):
        ds_r = select_dataset(hep, theory, peaks, C_ll=2.0, region=reg, cov_mode="block_MO")
        results["range_and_region"][f"region_{reg}"] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}),
                          ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}),
                          ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_region_fit(ds_r, theory, grp, reg)
            results["range_and_region"][f"region_{reg}"][name] = r
            print(f"  reg={reg:2s} {name:15s} (n={ds_r['n']}): as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")

    # Each group has a low- and a high-region parameter.
    grp_4np = {("C","lo"):0, ("T","lo"):0, ("C","hi"):1, ("T","hi"):1, ("y3","lo"):2, ("y3","hi"):3}
    grp_6np = {("C","lo"):0, ("T","lo"):1, ("y3","lo"):2, ("C","hi"):3, ("T","hi"):4, ("y3","hi"):5}
    r2p = p["CTy3_2NP_CT_y3"]
    r3p = p["CTy3_3NP"]
    r4 = run_fit(ds_all, theory, grp_4np, init_x=[r2p["alpha_s"], r2p["alpha0"][0], r2p["alpha0"][0], r2p["alpha0"][1], r2p["alpha0"][1]])
    r6 = run_fit(ds_all, theory, grp_6np, init_x=[r3p["alpha_s"], r3p["alpha0"][0], r3p["alpha0"][1], r3p["alpha0"][2], r3p["alpha0"][0], r3p["alpha0"][1], r3p["alpha0"][2]])
    results["range_and_region"]["CTy3_4NP_class_x_region"] = r4
    results["range_and_region"]["CTy3_6NP_obs_x_region"] = r6
    print(f"  CTy3_4NP(cls×reg): as={r4['alpha_s']:.5f}±{r4['alpha_s_err']:.5f} | a0={[round(x,3) for x in r4['alpha0']]} | chi2/dof={r4['chi2']:.2f}/{r4['dof']} ({r4['chi2_dof']:.3f})")
    print(f"  CTy3_6NP(obs×reg): as={r6['alpha_s']:.5f}±{r6['alpha_s_err']:.5f} | a0={[round(x,3) for x in r6['alpha0']]} | chi2/dof={r6['chi2']:.2f}/{r6['dof']} ({r6['chi2_dof']:.3f})")
    results["wilks_tests"]["CTy3_2NP_vs_4NP_region"] = wilks(p["CTy3_2NP_CT_y3"], r4)
    results["wilks_tests"]["CTy3_3NP_vs_6NP_region"] = wilks(p["CTy3_3NP"], r6)

    # Upper limit variations
    for tag, vmax in [("tight_vmax", {"T":0.25, "C":0.50, "y3":0.20}), ("wide_vmax", {"T":0.32, "C":0.70, "y3":0.30})]:
        ds_v = select_dataset(hep, theory, peaks, C_ll=2.0, v_max_map=vmax, cov_mode="block_MO")
        results["range_and_region"][tag] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}), ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}), ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_v, theory, grp)
            results["range_and_region"][tag][name] = r
            print(f"  {tag:10s} {name:15s} (n={ds_v['n']}): as={r['alpha_s']:.5f} | chi2/dof={r['chi2_dof']:.3f}")

    # =========================================================================
    # 5. COVARIANCE MODEL SENSITIVITY
    # =========================================================================
    print("\n=== 5. COVARIANCE MODEL SENSITIVITY ===")
    for cm in ("block_MO", "exp_obs_MO", "global_MO", "diag", "stat_only"):
        ds_cm = select_dataset(hep, theory, peaks, C_ll=2.0, cov_mode=cm)
        results["cov_models"][cm] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}),
                          ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}),
                          ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_cm, theory, grp)
            results["cov_models"][cm][name] = r
            print(f"  cov={cm:10s} {name:15s}: as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")
        results["cov_models"][cm]["wilks_1vs2"] = wilks(results["cov_models"][cm]["CTy3_1NP"], results["cov_models"][cm]["CTy3_2NP_CT_y3"])
        results["cov_models"][cm]["wilks_2vs3"] = wilks(results["cov_models"][cm]["CTy3_2NP_CT_y3"], results["cov_models"][cm]["CTy3_3NP"])

    # =========================================================================
    # 6. ENERGY SUBSETS (including exclusion of L3 206.2)
    # =========================================================================
    print("\n=== 6. ENERGY & EXPERIMENT SUBSETS ===")
    subsets = [
        ("Z_pole_only", dict(q_min=90.0, q_max=92.0)),
        ("Q_lt_MZ",     dict(q_min=0.0,  q_max=89.0)),
        ("Q_ge_MZ",     dict(q_min=90.0, q_max=999.0)),
        ("ALEPH_only",  dict(exps=("ALEPH",))),
        ("excl_L3_206", dict(exclude_l3_206=True)),
        ("excl_JO35_y3",dict(exclude_keys={("JADE-OPAL", "y3", 35.0)})),
    ]
    for tag, kw in subsets:
        ds_e = select_dataset(hep, theory, peaks, C_ll=2.0, cov_mode="block_MO", **kw)
        results["energy_subsets"][tag] = {}
        for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}),
                          ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}),
                          ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
            r = run_fit(ds_e, theory, grp)
            results["energy_subsets"][tag][name] = r
            print(f"  {tag:12s} {name:15s} (n={ds_e['n']}): as={r['alpha_s']:.5f}±{r['alpha_s_err']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2/dof={r['chi2_dof']:.3f}")

    # =========================================================================
    # 7. NUMERICAL CONVERGENCE CHECKS (cubic vs pchip, Weinzierl MC error prop)
    # =========================================================================
    print("\n=== 7. INTERPOLATION & WEINZIERL MC ERROR CONVERGENCE ===")
    th_cub = TheoryTable(weinz, zeta, interp_mode="cubic")
    for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}), ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}), ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
        r = run_fit(ds_all, th_cub, grp)
        results["convergence"][f"cubic_{name}"] = r
        print(f"  cubic {name:15s}: as={r['alpha_s']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2={r['chi2']:.2f}")
    # 4-loop running vs 3-loop running check
    for name, grp in [("CTy3_1NP", {"C":0,"T":0,"y3":0}), ("CTy3_2NP_CT_y3", {"C":0,"T":0,"y3":1}), ("CTy3_3NP", {"C":0,"T":1,"y3":2})]:
        r = run_fit(ds_all, theory, grp, nloops=4)
        results["convergence"][f"run4L_{name}"] = r
        print(f"  run4L {name:15s}: as={r['alpha_s']:.5f} | a0={[round(x,3) for x in r['alpha0']]} | chi2={r['chi2']:.2f}")

    # Propagate Weinzierl MC errors via 40 Gaussian replicas
    rng = np.random.default_rng(2026)
    mc_1, mc_2, mc_3 = [], [], []
    for _ in range(40):
        th_r = TheoryTable(weinz, zeta, interp_mode="pchip", mc_shift=rng)
        mc_1.append(run_fit(ds_all, th_r, {"C":0,"T":0,"y3":0})["alpha_s"])
        mc_2.append(run_fit(ds_all, th_r, {"C":0,"T":0,"y3":1})["alpha_s"])
        mc_3.append(run_fit(ds_all, th_r, {"C":0,"T":1,"y3":2})["alpha_s"])
    results["convergence"]["weinzierl_mc_replicas"] = {
        "n_rep": 40,
        "CTy3_1NP_std": float(np.std(mc_1)), "CTy3_1NP_mean": float(np.mean(mc_1)),
        "CTy3_2NP_std": float(np.std(mc_2)), "CTy3_2NP_mean": float(np.mean(mc_2)),
        "CTy3_3NP_std": float(np.std(mc_3)), "CTy3_3NP_mean": float(np.mean(mc_3)),
    }
    print(f"  Weinzierl MC err (40 rep): 1NP std={np.std(mc_1):.6f}, 2NP std={np.std(mc_2):.6f}, 3NP std={np.std(mc_3):.6f}")

    # =========================================================================
    # 8. Experimental and scale errors, reapplying the running-scale cut
    # =========================================================================
    print("\n=== 8. TOTAL UNCERTAINTY COMPARISON (exp / scale / range / NP) ===")
    summary = {}
    for name in ("C", "T", "y3", "CT_1NP", "CT_2NP", "CTy3_1NP", "CTy3_2NP_CT_y3", "CTy3_3NP"):
        c0 = results["primary"][name]["alpha_s"]
        e_exp = results["primary"][name]["alpha_s_err"]
        s_dn = results["scale_var"]["mu0_x0.5"][name]["alpha_s"]
        s_up = results["scale_var"]["mu0_x2.0"][name]["alpha_s"]
        e_sc_lo = min(s_dn, s_up, c0) - c0
        e_sc_hi = max(s_dn, s_up, c0) - c0
        e_sc_sym = 0.5 * (max(s_dn, s_up, c0) - min(s_dn, s_up, c0))
        summary[name] = {
            "alpha_s": c0,
            "exp_err": e_exp,
            "scale_dn": float(s_dn - c0),
            "scale_up": float(s_up - c0),
            "scale_half_spread": float(e_sc_sym),
            "quad_exp_scale": float(math.sqrt(e_exp**2 + e_sc_sym**2)),
            "chi2_dof": results["primary"][name]["chi2_dof"],
            "dof": results["primary"][name]["dof"],
        }
        print(f"  {name:16s}: as={c0:.5f} ±{e_exp:.5f}(exp) [mu/2:{s_dn-c0:+.5f}, 2mu:{s_up-c0:+.5f}] quad={summary[name]['quad_exp_scale']:.5f} | chi2/dof={summary[name]['chi2_dof']:.3f}")
    results["summary_budget"] = summary

    # =========================================================================
    # 9. SAVE FAST 2D CONTOUR GRIDS FOR VISUALIZATION (dyn mu_0 and fixed Q/2)
    # =========================================================================
    as_grid = np.linspace(0.110, 0.125, 31)
    a0_grid = np.linspace(0.10, 0.90, 33)
    def eval_grid_fast(ds, scale_mode="dyn", scale_fac=1.0):
        fm = FastModel(ds, theory, scale_mode=scale_mode, scale_fac=scale_fac)
        g_chi = np.zeros((len(as_grid), len(a0_grid)))
        for ia, av in enumerate(as_grid):
            for ib, bv in enumerate(a0_grid):
                r = fm.y - fm.predict(float(av), np.full(fm.n, float(bv)))
                g_chi[ia, ib] = float(r @ (fm.Vinv @ r))
        return g_chi.tolist()
    results["contours"] = {
        "as_grid": as_grid.tolist(),
        "a0_grid": a0_grid.tolist(),
        "dyn_mu0": {
            "C": eval_grid_fast(ds_C, "dyn", 1.0),
            "T": eval_grid_fast(ds_T, "dyn", 1.0),
            "y3": eval_grid_fast(ds_Y, "dyn", 1.0),
            "CTy3_1NP": eval_grid_fast(ds_all, "dyn", 1.0),
        },
        "fixed_Q_half": {
            "C": eval_grid_fast(ds_C, "fixed", 0.5),
            "T": eval_grid_fast(ds_T, "fixed", 0.5),
            "y3": eval_grid_fast(ds_Y, "fixed", 0.5),
            "CTy3_1NP": eval_grid_fast(ds_all, "fixed", 0.5),
        },
    }

    # JSON has no NaN value. Null indicates undefined quantities for singular
    # fits such as the pure perturbative control with no alpha_0 dependence.
    def finite_json(obj):
        if isinstance(obj, dict):
            return {k: finite_json(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [finite_json(v) for v in obj]
        if isinstance(obj, float) and not math.isfinite(obj):
            return None
        return obj
    out_path.write_text(json.dumps(finite_json(results), indent=1, allow_nan=False))
    print(f"\nDONE in {time.time()-t_start:.1f}s -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
