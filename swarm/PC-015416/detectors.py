"""Detector forward model for core-collapse / failed-supernova neutrinos.

Implements:
- Keil, Raffelt & Janka (2003) pinched Fermi-Dirac neutrino spectra.
- Adiabatic MSW flavor conversion (Dighe & Smirnov 2000) for Unosc, NMO, IMO.
- Official SNOwGLoBES cross-section tables (downloaded to ./.tmp/):
  * IBD: Strumia & Vissani (2003) [xs_ibd.dat]
  * nu_e - 40Ar CC: [xs_nue_Ar40.dat]
  (Falls back to analytic Strumia & Vissani 2003 if table missing.)
- Five detectors:
  * Super-Kamiokande (SK): 32 kt H2O IBD (matches O'Connor & Ott 2013 Table 1;
    22.5 kt fiducial is a pure scale factor 0.7031).
  * Hyper-Kamiokande (HK): 187 kt H2O IBD (single-tank fiducial).
  * JUNO: 20 kt liquid scintillator IBD (SNOwGLoBES 0.1429 mol p/g; sigma/E = 3%/sqrt(E)).
  * DUNE: 40 kt LArTPC nu_e-40Ar CC (86% efficiency per Walk+2020 arXiv:1910.12971).
  * IceCube: 5160 DOMs, Abbasi+2011 (arXiv:1108.0171) V_e^eff = 29.0 m^3/MeV * E_e+,
    R_bkg = 286 Hz/DOM * 5160 = 1.476e6 s^-1, deadtime eps = 0.87 / (1 + r_SN * 250 us).
"""
from __future__ import annotations
import os
from dataclasses import dataclass
from typing import Dict, Optional, Tuple
import numpy as np
from scipy.special import gammaln

KPC_CM = 3.085677581491367e21
ERG_TO_MEV = 624150.9074460763
N_A = 6.02214076e23
DELTA_NP = 1.29333236  # m_n - m_p [MeV]
M_E = 0.51099895       # MeV
E_TH_IBD = 1.806       # MeV

SIN2_TH12 = 0.307
SIN2_TH13 = 0.022

def _find_data_root() -> str:
    env = os.environ.get("PC015416_DATA_ROOT")
    if env and os.path.isdir(env):
        return os.path.abspath(env)
    here = os.path.dirname(os.path.abspath(__file__))
    for rel in (".tmp", os.path.join("..", ".tmp"), os.path.join("..", "..", ".tmp"), os.path.join("..", "..", "..", ".tmp")):
        cand = os.path.abspath(os.path.join(here, rel))
        if os.path.isfile(os.path.join(cand, "xs_ibd.dat")) or os.path.isdir(os.path.join(cand, "snewpy-models-ccsn")):
            return cand
    return os.path.abspath(os.path.join(here, "..", ".tmp"))


DATA_ROOT = _find_data_root()


def _load_snowglobes_xs(filename: str, col_idx: int) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    path = os.path.join(DATA_ROOT, filename)
    if not os.path.exists(path):
        return None
    arr = np.loadtxt(path)
    # Column 0: log10(E / GeV); xs columns: 10^-38 cm^2 / GeV
    E_mev = (10.0 ** arr[:, 0]) * 1e3
    sigma_cm2 = arr[:, col_idx] * (E_mev * 1e-3) * 1e-38
    return E_mev, sigma_cm2


_XS_IBD_TAB = _load_snowglobes_xs("xs_ibd.dat", 4)      # nu_e_bar
_XS_AR40_TAB = _load_snowglobes_xs("xs_nue_Ar40.dat", 1) # nu_e


def sigma_ibd_cm2(E_mev: np.ndarray) -> np.ndarray:
    """IBD total cross section [cm^2] from Strumia & Vissani (2003) / SNOwGLoBES."""
    E = np.asarray(E_mev, dtype=float)
    if _XS_IBD_TAB is not None:
        et, st = _XS_IBD_TAB
        out = np.interp(E, et, st, left=0.0, right=0.0)
        # Extrapolate slightly above 100 MeV using SV03 analytic formula if needed
        hi = E > et[-1]
        if np.any(hi):
            out[hi] = _sigma_ibd_sv03(E[hi])
        return np.where(E >= E_TH_IBD, out, 0.0)
    return _sigma_ibd_sv03(E)


def _sigma_ibd_sv03(E: np.ndarray) -> np.ndarray:
    out = np.zeros_like(E, dtype=float)
    m = E >= E_TH_IBD
    em = E[m]
    ee = em - DELTA_NP
    pe = np.sqrt(np.maximum(ee * ee - M_E * M_E, 0.0))
    le = np.log(em)
    out[m] = 1e-43 * pe * ee * (em ** (-0.07056 + 0.02018 * le - 0.001953 * le ** 3))
    return out


def sigma_nue_ar40_cm2(E_mev: np.ndarray) -> np.ndarray:
    """nu_e + 40Ar CC cross section [cm^2] from SNOwGLoBES xs_nue_Ar40.dat."""
    E = np.asarray(E_mev, dtype=float)
    if _XS_AR40_TAB is None:
        raise FileNotFoundError("Missing .tmp/xs_nue_Ar40.dat from SNOwGLoBES.")
    et, st = _XS_AR40_TAB
    out = np.interp(E, et, st, left=0.0, right=st[-1])
    return np.maximum(out, 0.0)


def pinched_pdf(E_mev: np.ndarray, e_avg: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    """Normalized Keil+2003 pinched spectrum f(E) [MeV^-1].
    E_mev: (NE,), e_avg/alpha: (NT,) -> returns (NT, NE).
    """
    E = np.asarray(E_mev, dtype=float)[None, :]
    ea = np.maximum(np.asarray(e_avg, dtype=float), 0.1)[:, None]
    al = np.clip(np.asarray(alpha, dtype=float), 0.0, 10.0)[:, None]
    ap1 = al + 1.0
    log_f = (
        ap1 * np.log(ap1)
        - gammaln(ap1)
        + al * np.log(np.maximum(E, 1e-12))
        - ap1 * np.log(ea)
        - ap1 * E / ea
    )
    return np.exp(np.clip(log_f, -700.0, 50.0))


def msw_survival(ordering: str) -> Tuple[float, float]:
    """Return (p, pbar) survival probabilities for (nu_e, nu_e_bar) in adiabatic MSW."""
    c12 = 1.0 - SIN2_TH12
    c13 = 1.0 - SIN2_TH13
    if ordering == "Unosc":
        return 1.0, 1.0
    if ordering == "NMO":
        return SIN2_TH13, c12 * c13
    if ordering == "IMO":
        return SIN2_TH12 * c13, SIN2_TH13
    raise ValueError(f"Unknown ordering: {ordering}")


@dataclass
class DetectorSpec:
    name: str
    channel: str  # 'IBD', 'Ar40', 'IceCube'
    n_targets: float
    eff: float
    e_pos_thresh: float  # positron/electron energy threshold [MeV]
    e_res_a: float       # sigma(E) = e_res_a * sqrt(E) + e_res_b * E [MeV]
    e_res_b: float
    r_bkg: float         # background rate [s^-1]
    has_energy: bool


DETECTORS: Dict[str, DetectorSpec] = {
    # 32 kt pure H2O (O'Connor & Ott 2013 Table 1 benchmark: 0.1111 mol p/g).
    "SK": DetectorSpec("SK", "IBD", 32.0e9 * 0.1111 * N_A, 1.00, 3.5, 0.397, 0.0349, 0.0, True),
    # 187 kt pure H2O fiducial single tank (Hyper-K design report).
    "HK": DetectorSpec("HK", "IBD", 187.0e9 * 0.1111 * N_A, 1.00, 3.5, 0.397, 0.0349, 0.0, True),
    # 20 kt LAB liquid scintillator (SNOwGLoBES scint20kt: 0.1429 mol p/g).
    "JUNO": DetectorSpec("JUNO", "IBD", 20.0e9 * 0.1429 * N_A, 1.00, 0.5, 0.030, 0.0, 0.0, True),
    # 40 kt LArTPC (SNOwGLoBES ar40kt: 0.0250 mol Ar/g, eff=0.86 per Walk+2020).
    "DUNE": DetectorSpec("DUNE", "Ar40", 40.0e9 * 0.0250 * N_A, 0.86, 5.0, 0.11, 0.02, 0.0, True),
    # IceCube: 5160 DOMs, rho_ice=0.92 g/cm^3 -> n_p = 0.92 * 0.1111 * N_A * 1e6 m^-3.
    # V_e^eff(E_e) = 0.163 m^3 * 178 MeV^-1 * E_e = 29.014 m^3/MeV * E_e (Abbasi+2011).
    "IceCube": DetectorSpec("IceCube", "IceCube", 5160.0 * 0.92e6 * 0.1111 * N_A, 0.87, 0.0, 0.0, 0.0, 286.0 * 5160.0, False),
}


def compute_differential_rate(
    model,
    det_name: str,
    ordering: str = "Unosc",
    d_kpc: float = 10.0,
    n_e: int = 400,
    e_max: float = 200.0,
) -> Dict[str, np.ndarray]:
    """Compute time-dependent differential event rate d^2N/(dt dE_true) [s^-1 MeV^-1],
    total rate R(t) [s^-1], and true mean detected energy <E_det>(t) [MeV].

    For IBD detectors, E_det is positron total energy E_e = E_nu - Delta.
    For DUNE Ar40, E_det is incoming neutrino energy E_nu (proxy; CC threshold applied).
    For IceCube, R(t) is deadtime-corrected total DOM excess hit rate [s^-1]
    (with Abbasi+2011 tau = 250 us non-paralyzable deadtime).
    """
    det = DETECTORS[det_name]
    E = np.linspace(0.5, e_max, n_e)  # MeV (uniform midpoint grid)
    dE = E[1] - E[0]
    area = 4.0 * np.pi * (d_kpc * KPC_CM) ** 2

    p, pbar = msw_survival(ordering)

    # Number spectrum d^2N_source / (dt dE) [s^-1 MeV^-1]
    def nflux(fl: str) -> np.ndarray:
        L_mev_s = np.maximum(model.L[fl], 0.0) * ERG_TO_MEV
        ea = np.maximum(model.E[fl], 0.1)
        return (L_mev_s / ea)[:, None] * pinched_pdf(E, ea, model.alpha[fl])

    fnux = nflux("nux")
    R_raw_out = None
    if det.channel in ("IBD", "IceCube"):
        phi = (pbar * nflux("nuebar") + (1.0 - pbar) * fnux) / area  # cm^-2 s^-1 MeV^-1
        xs = sigma_ibd_cm2(E)
        e_lep = np.maximum(E - DELTA_NP, 0.0)
        if det.channel == "IBD":
            vis = e_lep >= det.e_pos_thresh
            dRdE = det.eff * det.n_targets * phi * xs[None, :] * vis[None, :]
            R = np.sum(dRdE, axis=1) * dE
            E_det_axis = e_lep
        else:
            # IceCube: n_targets has N_DOM * n_p[m^-3]; multiply by V_e^eff[m^3].
            V_eff_m3 = (0.163 * 178.0) * e_lep  # 29.014 * E_e [m^3]
            dRdE = det.n_targets * phi * xs[None, :] * V_eff_m3[None, :]
            R_raw = np.sum(dRdE, axis=1) * dE
            r_dom = R_raw / 5160.0
            R = R_raw * 0.87 / (1.0 + r_dom * 250e-6)
            R_raw_out = R_raw
            E_det_axis = e_lep
    elif det.channel == "Ar40":
        phi = (p * nflux("nue") + (1.0 - p) * fnux) / area
        xs = sigma_nue_ar40_cm2(E)
        vis = E >= det.e_pos_thresh
        dRdE = det.eff * det.n_targets * phi * xs[None, :] * vis[None, :]
        R = np.sum(dRdE, axis=1) * dE
        E_det_axis = E
    else:
        raise ValueError(det.channel)

    with np.errstate(divide="ignore", invalid="ignore"):
        e_mean = np.sum(dRdE * E_det_axis[None, :], axis=1) * dE / np.maximum(R, 1e-30)
        e2_mean = np.sum(dRdE * (E_det_axis ** 2)[None, :], axis=1) * dE / np.maximum(R, 1e-30)
    e_mean = np.where(R > 1e-12, e_mean, 0.0)
    e_std = np.sqrt(np.maximum(e2_mean - e_mean ** 2, 0.0))

    out = {
        "t": model.t,
        "E_nu": E,
        "E_det": E_det_axis,
        "dE": dE,
        "dRdE": dRdE,
        "R": R,
        "E_mean": e_mean,
        "E_std": e_std,
    }
    if R_raw_out is not None:
        out["R_raw"] = R_raw_out
    return out


def apply_energy_resolution(dRdE: np.ndarray, E_det: np.ndarray, det_name: str,
                            E_obs: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Gaussian energy-resolution smearing matrix applied to (NT, NE) differential rates."""
    det = DETECTORS[det_name]
    if E_obs is None:
        E_obs = np.linspace(0.5, 90.0, 90)
    if not det.has_energy:
        return E_obs, dRdE
    dE_true = E_det[1] - E_det[0] if len(E_det) > 1 else 1.0
    # Use proper spacing for E_det (handles clamped threshold entries cleanly)
    widths = np.gradient(E_det)
    sig = det.e_res_a * np.sqrt(np.maximum(E_det, 0.5)) + det.e_res_b * np.maximum(E_det, 0.5)
    sig = np.maximum(sig, 0.25)
    # Kernel K[j, i] = P(E_obs[j] | E_true[i]) * width[i]
    diff = E_obs[:, None] - E_det[None, :]
    K = np.exp(-0.5 * (diff / sig[None, :]) ** 2) / (np.sqrt(2.0 * np.pi) * sig[None, :])
    dRdE_obs = (dRdE * widths[None, :]) @ K.T
    return E_obs, dRdE_obs
