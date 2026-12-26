"""
Observational datasets and joint likelihoods for PC-000853.
Every datum is copied verbatim from an opened paper (exact arXiv ID + locator).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np


@dataclass(frozen=True)
class AsymDatum:
    name: str
    z: float
    val: float
    err_lo: float  # >= 0; if 0 -> hard lower bound at val (penalty only if model > val uses err_hi)
    err_hi: float  # >= 0; if 0 -> hard upper bound at val
    source: str
    kind: str = "x_HI"  # 'x_HI', 'log_ndot', 'tau_e', 'log_xifesc'


# ---------------------------------------------------------------------------
# 1. CMB Thomson optical depth tau_e
# ---------------------------------------------------------------------------
# Ilić, Tristram et al. (2025), arXiv:2504.13254 Eq. (6) & Table 2:
#   Planck PR4 flat-tau posterior averaged over 12 reionization models:
#   tau = 0.0576 +/- 0.0060 (stat) +/- 0.0006 (model) -> combined 0.00603
TAU_PLANCK_PR4 = AsymDatum(
    "PlanckPR4_tau", 0.0, 0.0576, 0.00603, 0.00603,
    "Ilic+25 arXiv:2504.13254 Eq.(6) (0.0576+/-0.0060+/-0.0006)", "tau_e"
)
# Planck 2018 PR3 as cited in Muñoz+24 (2404.07250 Table 1 footnote d):
TAU_PLANCK_PR3 = AsymDatum(
    "PlanckPR3_tau", 0.0, 0.054, 0.007, 0.007,
    "Planck18 VI as quoted in Munoz+24 arXiv:2404.07250 Table 1", "tau_e"
)


# ---------------------------------------------------------------------------
# 2. Neutral hydrogen fraction x_HI(z)
# ---------------------------------------------------------------------------
# Umeda et al. (2025), arXiv:2504.04683 Table 3 (581 JWST/NIRSpec galaxies, GP + DW)
XHI_UMEDA25: List[AsymDatum] = [
    AsymDatum("Umeda25_z5.0",  5.0, 0.00, 0.00, 0.12, "arXiv:2504.04683 Table 3"),
    AsymDatum("Umeda25_z5.8",  5.8, 0.25, 0.20, 0.10, "arXiv:2504.04683 Table 3"),
    AsymDatum("Umeda25_z7.0",  7.0, 0.65, 0.35, 0.27, "arXiv:2504.04683 Table 3"),
    AsymDatum("Umeda25_z8.6",  8.6, 1.00, 0.20, 0.00, "arXiv:2504.04683 Table 3"),
    AsymDatum("Umeda25_z10.4", 10.4, 1.00, 0.40, 0.00, "arXiv:2504.04683 Table 3"),
]

# Mason et al. (2025), arXiv:2501.11702 Conclusions (14 high-S/N prism DW)
# NOTE: potential partial overlap with Umeda+25 DJA/JADES sources; tracked explicitly.
XHI_MASON25: List[AsymDatum] = [
    AsymDatum("Mason25_z6.5", 6.5, 0.33, 0.27, 0.18, "arXiv:2501.11702 Sec.6 item 3"),
    AsymDatum("Mason25_z9.3", 9.3, 0.64, 0.23, 0.17, "arXiv:2501.11702 Sec.6 item 3"),
]

# Ďurovčíková et al. (2024), arXiv:2401.10328 Summary (18 QSO DW, ATON model)
XHI_DUROVCIKOVA24: List[AsymDatum] = [
    AsymDatum("Durovcikova24_z6.10", 6.10, 0.21, 0.07, 0.17, "arXiv:2401.10328 Sec.VI (ATON)"),
    AsymDatum("Durovcikova24_z6.46", 6.46, 0.21, 0.07, 0.33, "arXiv:2401.10328 Sec.VI (ATON)"),
    AsymDatum("Durovcikova24_z6.87", 6.87, 0.37, 0.17, 0.17, "arXiv:2401.10328 Sec.VI (ATON)"),
]

# Gaikwad et al. (2023), arXiv:2304.02038 Table 3 (XQR-30+ Lya forest, z=5.6..6.0)
XHI_GAIKWAD23: List[AsymDatum] = [
    AsymDatum("Gaikwad23_z5.4", 5.4, 0.00353, 0.00246, 0.01508, "arXiv:2304.02038 Table 3"),
    AsymDatum("Gaikwad23_z5.6", 5.6, 0.0163,  0.00834, 0.02544, "arXiv:2304.02038 Table 3"),
    AsymDatum("Gaikwad23_z5.8", 5.8, 0.0936,  0.0639,  0.0618,  "arXiv:2304.02038 Table 3"),
    AsymDatum("Gaikwad23_z6.0", 6.0, 0.1744,  0.1089,  0.0925,  "arXiv:2304.02038 Table 3"),
]

# Kundu, Lidz & Sun (2026), arXiv:2609.40363 Abstract/Sec.3 (JWST Lya fraction, Thesan model)
# Used as robustness check ONLY (overlaps Umeda+25/Mason+25 galaxy samples).
XHI_KUNDU26: List[AsymDatum] = [
    AsymDatum("Kundu26_z7",  7.0,  0.38, 0.38, 0.14, "arXiv:2609.40363 Abstract (Thesan)"),
    AsymDatum("Kundu26_z8",  8.0,  0.57, 0.57, 0.23, "arXiv:2609.40363 Abstract (Thesan)"),
    AsymDatum("Kundu26_z11", 11.0, 0.93, 0.17, 0.05, "arXiv:2609.40363 Sec.3 (X_Lya^25)"),
]

# Qin et al. (2025), arXiv:2412.00799 Table 2 & Abstract (comparison benchmark; overlaps XQR-30+)
QIN25_ZMID = (7.7, 0.1)
QIN25_ZEND = (5.44, 0.02)
QIN25_XHI_REF = [
    (5.51, 0.01), (5.78, 0.05), (6.05, 0.12), (6.34, 0.19),
    (6.63, 0.26), (7.26, 0.41), (8.68, 0.67), (9.48, 0.77), (10.34, 0.86),
]


# ---------------------------------------------------------------------------
# 3. Ionizing photon emissivity log10(n_dot_ion / [s^-1 cMpc^-3])
# ---------------------------------------------------------------------------
def _log10_asym(val: float, elo: float, ehi: float) -> Tuple[float, float, float]:
    lv = np.log10(val)
    return float(lv), float(lv - np.log10(val - elo)), float(np.log10(val + ehi) - lv)


# Cain, D'Aloisio & Muñoz (2025a), arXiv:2503.08778 Sec. 5 (RT + neutral-island corrected)
# n_dot_ion = 8.70 (+1.15/-2.55) e50 at z=5, 17.67 (+5.62/-8.29) e50 at z=6
_c5 = _log10_asym(8.70e50, 2.55e50, 1.15e50)
_c6 = _log10_asym(17.67e50, 8.29e50, 5.62e50)
NDOT_CAIN25A: List[AsymDatum] = [
    AsymDatum("Cain25a_z5.0", 5.0, _c5[0], _c5[1], _c5[2], "arXiv:2503.08778 Sec.5", "log_ndot"),
    AsymDatum("Cain25a_z6.0", 6.0, _c6[0], _c6[1], _c6[2], "arXiv:2503.08778 Sec.5", "log_ndot"),
]

# Gaikwad et al. (2023), arXiv:2304.02038 Table 3 (alternative emissivity set)
_g5 = _log10_asym(0.563e51, 0.207e51, 0.352e51)
_g6 = _log10_asym(0.701e51, 0.191e51, 0.357e51)
NDOT_GAIKWAD23: List[AsymDatum] = [
    AsymDatum("Gaikwad23_ndot_z5.0", 5.0, _g5[0], _g5[1], _g5[2], "arXiv:2304.02038 Table 3", "log_ndot"),
    AsymDatum("Gaikwad23_ndot_z6.0", 6.0, _g6[0], _g6[1], _g6[2], "arXiv:2304.02038 Table 3", "log_ndot"),
]

# Bosman & Davies (2024), arXiv:2409.08315 Abstract (for direct comparison check)
BD24_LOG_XIFESC_Z5_M11 = AsymDatum(
    "BD24_z5_M11", 5.0, 24.28, 0.20, 0.21, "arXiv:2409.08315 Abstract", "log_xifesc"
)
BD24_LOG_XIFESC_Z5_M17 = AsymDatum(
    "BD24_z5_M17", 5.0, 24.46, 0.20, 0.21, "arXiv:2409.08315 Abstract", "log_xifesc"
)


# ---------------------------------------------------------------------------
# 4. Mean free path lambda_mfp [pMpc] & Gamma_12 [10^-12 s^-1]
# ---------------------------------------------------------------------------
# Zhu et al. (2023), arXiv:2308.04614 Table 2 (68% errors, pMpc)
LAM_MFP_ZHU23_PMPC = [
    # (z, val, err_lo, err_hi)
    (5.08, 9.33, 1.80, 2.06),
    (5.31, 5.40, 1.40, 1.47),
    (5.65, 3.31, 1.34, 2.74),
    (5.93, 0.81, 0.48, 0.73),
]

# Davies et al. (2024), arXiv:2312.08464 Table 1 (Gamma_12 with TOTAL errors, lam_mfp in cMpc)
# Note: in Table 1, z=5.3 row has Gamma_12=0.503 +0.113/-0.074 (stat +0.024/-0.021)
GAMMA12_DAVIES24 = [
    # (z, val, stat_lo, stat_hi, tot_lo, tot_hi, lam_cMpc, lam_tot_lo, lam_tot_hi)
    (5.3, 0.503, 0.021, 0.024, 0.074, 0.113, 79.1, 52.3, 43.9),
    (5.4, 0.447, 0.024, 0.025, 0.069, 0.135, 29.0, 17.5, 6.9),
    (5.5, 0.381, 0.017, 0.019, 0.060, 0.104, 44.3, 31.7, 25.0),
    (5.6, 0.343, 0.021, 0.024, 0.055, 0.110, 23.5, 13.9, 6.9),
    (5.7, 0.255, 0.016, 0.019, 0.042, 0.084, 24.0, 15.1, 7.8),
    (5.8, 0.208, 0.019, 0.021, 0.036, 0.076, 15.9, 10.1, 6.5),
    (5.9, 0.185, 0.020, 0.021, 0.035, 0.063, 23.5, 17.8, 19.0),
    (6.0, 0.167, 0.029, 0.032, 0.037, 0.079, np.nan, np.nan, np.nan),
    (6.1, 0.147, 0.039, 0.055, 0.044, 0.097, np.nan, np.nan, np.nan),
]

# Gaikwad et al. (2023), arXiv:2304.02038 Table 3 (Gamma_12, lam_mfp in h^-1 cMpc)
GAMMA12_GAIKWAD23 = [
    # (z, G12, G_lo, G_hi, lam_hinv_cMpc, l_lo, l_hi)
    (4.90, 0.501, 0.232, 0.275, 50.119, 19.919, 33.058),
    (5.00, 0.557, 0.218, 0.376, 57.412, 21.104, 38.088),
    (5.10, 0.508, 0.192, 0.324, 46.452, 18.909, 31.173),
    (5.20, 0.502, 0.193, 0.292, 40.832, 15.713, 22.264),
    (5.30, 0.404, 0.147, 0.272, 34.041, 12.163, 18.440),
    (5.40, 0.372, 0.126, 0.217, 29.242, 10.187, 15.427),
    (5.50, 0.344, 0.130, 0.219, 28.907, 11.124, 10.904),
    (5.60, 0.319, 0.120, 0.194, 22.961, 7.826, 11.712),
    (5.70, 0.224, 0.112, 0.223, 16.596, 7.476, 9.707),
    (5.80, 0.178, 0.078, 0.194, 13.183, 5.769, 9.205),
    (5.90, 0.151, 0.079, 0.151, 10.471, 4.976, 9.027),
    (6.00, 0.145, 0.087, 0.157, 8.318,  4.052, 7.531),
]


# ---------------------------------------------------------------------------
# Split-normal chi^2 (vectorized over model predictions)
# ---------------------------------------------------------------------------
def datum_chi2(pred: np.ndarray | float, d: AsymDatum) -> np.ndarray:
    """
    Exact split-normal chi^2 with one-sided handling for boundary measurements
    (e.g. x_HI = 0.00 (+0.12/-0.00) or 1.00 (+0.00/-0.20)).
    """
    p = np.asarray(pred, dtype=float)
    diff = p - d.val
    if d.err_lo <= 0.0:
        return np.where(diff > 0.0, (diff / d.err_hi) ** 2, 0.0)
    if d.err_hi <= 0.0:
        return np.where(diff < 0.0, (diff / d.err_lo) ** 2, 0.0)
    sig = np.where(diff >= 0.0, d.err_hi, d.err_lo)
    return (diff / sig) ** 2


def datum_lognorm_const(d: AsymDatum) -> float:
    """Normalization constant -ln(Z) for split-normal (used for consistent log L)."""
    if d.err_lo <= 0.0:
        return float(-np.log(np.sqrt(0.5 * np.pi) * d.err_hi))
    if d.err_hi <= 0.0:
        return float(-np.log(np.sqrt(0.5 * np.pi) * d.err_lo))
    return float(-np.log(np.sqrt(0.5 * np.pi) * (d.err_lo + d.err_hi)))


@dataclass
class LikelihoodConfig:
    name: str
    tau: AsymDatum
    xhi_data: List[AsymDatum]
    ndot_data: List[AsymDatum]
    include_c_obs: bool = False
    c_obs_mean: float = 12.4
    c_obs_log_sig: float = 0.22  # ~factor 1.66 (Davies+24 alpha_lam / Gamma / mfp spread)

    @property
    def n_data(self) -> int:
        return 1 + len(self.xhi_data) + len(self.ndot_data) + (1 if self.include_c_obs else 0)

    def chi2_breakdown(
        self,
        tau_pred: np.ndarray,
        z_desc: np.ndarray,
        xHI_pred: np.ndarray,    # (..., nz)
        ndot_pred: np.ndarray,   # (..., nz)
        C_z6_pred: Optional[np.ndarray] = None,
    ) -> Dict[str, np.ndarray]:
        """Compute chi^2 breakdown (vectorized along leading axis)."""
        z_asc = z_desc[::-1]
        xHI_asc = xHI_pred[..., ::-1]
        ndot_asc = ndot_pred[..., ::-1]

        chi_tau = datum_chi2(tau_pred, self.tau)
        chi_xhi = np.zeros_like(chi_tau, dtype=float)
        for d in self.xhi_data:
            # linear interp along redshift axis
            idx = int(np.searchsorted(z_asc, d.z)) - 1
            idx = int(np.clip(idx, 0, len(z_asc) - 2))
            w = (d.z - z_asc[idx]) / (z_asc[idx + 1] - z_asc[idx])
            val = (1.0 - w) * xHI_asc[..., idx] + w * xHI_asc[..., idx + 1]
            chi_xhi = chi_xhi + datum_chi2(val, d)

        chi_ndot = np.zeros_like(chi_tau, dtype=float)
        for d in self.ndot_data:
            idx = int(np.searchsorted(z_asc, d.z)) - 1
            idx = int(np.clip(idx, 0, len(z_asc) - 2))
            w = (d.z - z_asc[idx]) / (z_asc[idx + 1] - z_asc[idx])
            nd = (1.0 - w) * ndot_asc[..., idx] + w * ndot_asc[..., idx + 1]
            lnd = np.log10(np.maximum(nd, 1e-100))
            chi_ndot = chi_ndot + datum_chi2(lnd, d)

        out = {"tau": chi_tau, "xHI": chi_xhi, "ndot": chi_ndot}
        tot = chi_tau + chi_xhi + chi_ndot
        if self.include_c_obs and C_z6_pred is not None:
            chi_c = ((np.log10(np.maximum(C_z6_pred, 1e-6)) - np.log10(self.c_obs_mean)) / self.c_obs_log_sig) ** 2
            out["C_obs"] = chi_c
            tot = tot + chi_c
        out["total"] = tot
        return out


# Standard likelihood suites
LIK_BASELINE = LikelihoodConfig(
    name="Baseline_PR4_Cain25a",
    tau=TAU_PLANCK_PR4,
    xhi_data=XHI_UMEDA25 + XHI_DUROVCIKOVA24 + XHI_GAIKWAD23,
    ndot_data=NDOT_CAIN25A,
)
# Note: Baseline excludes Mason+25 from primary to avoid potential JADES/DJA galaxy overlap
# with Umeda+25; Alt_Mason adds Mason+25 explicitly to test sensitivity!
LIK_ALT_GAIKWAD = LikelihoodConfig(
    name="AltA_Gaikwad23_ndot",
    tau=TAU_PLANCK_PR4,
    xhi_data=XHI_UMEDA25 + XHI_DUROVCIKOVA24 + XHI_GAIKWAD23,
    ndot_data=NDOT_GAIKWAD23,
)
LIK_ALT_PR3 = LikelihoodConfig(
    name="AltB_PlanckPR3",
    tau=TAU_PLANCK_PR3,
    xhi_data=XHI_UMEDA25 + XHI_DUROVCIKOVA24 + XHI_GAIKWAD23,
    ndot_data=NDOT_CAIN25A,
)
LIK_ALT_MASON_KUNDU = LikelihoodConfig(
    name="AltC_plus_Mason25_Kundu26",
    tau=TAU_PLANCK_PR4,
    xhi_data=XHI_UMEDA25 + XHI_MASON25 + XHI_DUROVCIKOVA24 + XHI_GAIKWAD23 + XHI_KUNDU26,
    ndot_data=NDOT_CAIN25A,
)
LIK_ALT_NO_NDOT = LikelihoodConfig(
    name="AltD_tau_xHI_only",
    tau=TAU_PLANCK_PR4,
    xhi_data=XHI_UMEDA25 + XHI_DUROVCIKOVA24 + XHI_GAIKWAD23,
    ndot_data=[],
)

ALL_LIKELIHOODS = [LIK_BASELINE, LIK_ALT_GAIKWAD, LIK_ALT_PR3, LIK_ALT_MASON_KUNDU, LIK_ALT_NO_NDOT]
