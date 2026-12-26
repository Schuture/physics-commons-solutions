"""Self-contained loader for digitized Verza et al. (2024, arXiv:2401.14451v2) Fig. 4
and analytical excursion-peak multiplicity function (Eqs. 16-18 of arXiv:2401.14451v2).
"""
import json
import os
import numpy as np
from scipy import interpolate, special
import cosmology as cosmo

DATA_PATH = os.path.join(os.path.dirname(__file__), "data", "verza2024_fig4.json")


def load_verza_fig4():
    with open(DATA_PATH, "r") as f:
        return json.load(f)


def load_verza_lagrangian_spline(eta_sph):
    """Cubic spline of log10(dn/dR_L) vs R_L obtained by inverting Verza et al. (2024)
    Fig. 4 numerical B(S) Eulerian curve using the spherical map R_E = eta_sph * R_L.
    """
    v24 = load_verza_fig4()
    re_pts = np.asarray(v24["curve_M0_num"]["R_E"], dtype=np.float64)
    ldn_pts = np.asarray(v24["curve_M0_num"]["log10_dn_dRE"], dtype=np.float64)
    rl_pts = re_pts / eta_sph
    ldnl_pts = ldn_pts + np.log10(eta_sph)
    spl = interpolate.InterpolatedUnivariateSpline(rl_pts, ldnl_pts, k=3)
    return spl, float(rl_pts.min()), float(rl_pts.max())


def get_sigma_and_D(R_arr, pk_scale=1.0):
    """Exact S(R), dS/dR, and D = <(d delta / dS)^2> via arXiv:2401.14451 Appendix A."""
    R_arr = np.asarray(R_arr, dtype=np.float64)
    sig = np.zeros(len(R_arr))
    S = np.zeros(len(R_arr))
    dSdR = np.zeros(len(R_arr))
    D = np.zeros(len(R_arr))
    for i, R in enumerate(R_arr):
        eps = 1e-3 * R
        C00 = cosmo.C_cov(R, R, pk_scale=pk_scale)
        Cpp = cosmo.C_cov(R + eps, R + eps, pk_scale=pk_scale)
        Cmm = cosmo.C_cov(R - eps, R - eps, pk_scale=pk_scale)
        Cpm = cosmo.C_cov(R + eps, R - eps, pk_scale=pk_scale)
        dCdR12 = (Cpp - 2.0 * Cpm + Cmm) / (4.0 * eps**2)
        dsdr = (Cpp - Cmm) / (2.0 * eps)
        sig[i] = np.sqrt(C00)
        S[i] = C00
        dSdR[i] = dsdr
        D[i] = dCdR12 / dsdr**2
    return sig, S, dSdR, D


def dndRL_verza_eq16(RL_arr, delta_v=-0.623, alpha=None, beta=None, gamma=0.87, pk_scale=1.0):
    """Analytical excursion-peak Lagrangian VSF from arXiv:2401.14451 Eqs. (16)-(18)."""
    if alpha is None:
        alpha = 0.517 * abs(delta_v) - 0.089
    if beta is None:
        beta = 0.098 * abs(delta_v) + 0.103
    RL_arr = np.asarray(RL_arr, dtype=np.float64)
    sig, S, dSdR, D = get_sigma_and_D(RL_arr, pk_scale=pk_scale)
    Gdd = np.maximum(S * D - 0.25, 1e-8)
    B = alpha * (1.0 + (beta / sig)**gamma)
    dBdS = -0.5 * alpha * gamma * (beta / sig)**gamma / S
    dB = B / (2.0 * S) - dBdS
    arg = np.sqrt(S / (2.0 * Gdd)) * dB
    fS = (np.exp(-B**2 / (2.0 * S)) / np.sqrt(2.0 * np.pi * S)) * (
        np.sqrt(Gdd / (2.0 * np.pi * S)) * np.exp(-arg**2)
        + 0.5 * dB * (special.erf(arg) + 1.0)
    )
    fR = fS * np.abs(dSdR)
    return 3.0 / (4.0 * np.pi * RL_arr**3) * fR
