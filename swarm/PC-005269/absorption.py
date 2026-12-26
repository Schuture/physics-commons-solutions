"""Vapour, absorption and uniform-slab calculations (SI, bar, Mb).

Saturation: NIST SRD 69, CAS 99-49-0, Stull fit, SI/bar version.
https://webbook.nist.gov/cgi/cbook.cgi?ID=C99490&Mask=4&Units=SI

Cross-section scale: M. A. Smialek et al., PCCP 14, 2056 (2012),
https://doi.org/10.1039/C2CP22847E Fig. 11 and Sections 3.3, 5.4.
The interpolation models the broad rise of the limonene spectrum.
The low-energy endpoint is the first datum of the MPI-Mainz file
https://www.uv-vis-spectral-atlas-mainz.org/uvvis_data/cross_sections/Terpenes/Limonene(C10H16)_Smialek(2012)_298K_116-285nm.txt
The broad maximum is an approximate Fig. 11 scale. The interpolation is
a scenario for sensitivity studies, with no claim of measured carvone data.
"""
import numpy as np
from dispersion import C_LIGHT, E_CHARGE, number_density

H_PLANCK = 6.62607015e-34
MB_TO_M2 = 1e-22                    # 10^6 * 10^-28 m^2
WAVELENGTH = 1770e-9
P_BAR, T_K, ETA = 0.50, 490., 0.005
DILUTE_BAR, DILUTE_K = 0.020, 404.
FORMAL_BAR, FORMAL_K = 0.50, 404.
NIST_A, NIST_B, NIST_C = 5.02972, 2348.261, -33.473
DIRECT_NM, DIRECT_CM2 = 116., 1.094888e-16
E_ANCHOR_EV = (H_PLANCK*C_LIGHT/(DIRECT_NM*1.e-9*E_CHARGE), 18., 19.)
SIGMA_ANCHOR_MB = (DIRECT_CM2*1.e18, 325., 325.)


def psat_bar(T):
    """Antoine correlation for carvone, only within NIST's stated range."""
    if not 330.6 <= T <= 500.7:
        raise ValueError('Carvone Antoine fit is valid from 330.6 to 500.7 K')
    return 10.**(NIST_A - NIST_B / (T + NIST_C))


def tsat_K(p):
    T = NIST_B / (NIST_A - np.log10(p)) - NIST_C
    psat_bar(T)    # range check
    return T


def photon_eV(q, lam=WAVELENGTH):
    return H_PLANCK * C_LIGHT * q / (lam * E_CHARGE)


def proxy_Mb(q):
    """Round the broad-band analogue estimate to tens of megabarns."""
    E = photon_eV(q)
    if not E_ANCHOR_EV[0] <= E <= E_ANCHOR_EV[-1]:
        raise ValueError('Outside the interval of the analogue model')
    if E >= E_ANCHOR_EV[1]:
        return SIGMA_ANCHOR_MB[1]
    return float(10 * np.rint(np.interp(E, E_ANCHOR_EV, SIGMA_ANCHOR_MB) / 10))


def mu(p_bar, T_K, eta, sigma_Mb):
    """Neutral-only *intensity* absorption coefficient in m^-1."""
    if (not 0 <= eta <= 1 or sigma_Mb < 0 or p_bar < 0 or T_K <= 0):
        raise ValueError('invalid optical-depth inputs')
    return (1. - eta) * number_density(p_bar, T_K) * sigma_Mb * MB_TO_M2


def sigma_for_length_Mb(p_bar, T_K, eta, length_m):
    return 1. / (length_m * mu(p_bar, T_K, eta, 1.))


def transfer(L, delta_k, mu_int):
    """Complex effective length at normal incidence in exit source phase.

    Returns (1-exp[-(mu_int/2+i*delta_k)*L])/(mu_int/2+i*delta_k).
    """
    D = 0.5 * mu_int + 1j * delta_k
    return L if D == 0 else -np.expm1(-D * L) / D


def slab_diagnostics(p, T, eta, sigma, dk_c, dk_a, length=0.0012):
    """Fixed exit, constant sources. R is a product of field magnitudes.

    R is relative to a matched source with the same loss and does
    not fix the sign of a particular interference signal.
    """
    mu_i = mu(p, T, eta, sigma)
    Lf = 2.0 / mu_i if mu_i > 0 else None
    c = transfer(length, dk_c, mu_i)
    a = transfer(length, dk_a, mu_i)
    l0 = transfer(length, 0, mu_i).real
    row = dict(sigma_Mb=sigma, mu_per_m=mu_i, L_mm=length*1e3,
               Leff_um=l0*1e6, matched_fraction_of_L2=(l0/length)**2,
               R_L=abs(c*a)/l0**2, phase_L_rad=np.angle(c * np.conj(a)))
    if Lf:
        row.update(Labs_um=0.5e6*Lf, Lfield_um=1e6*Lf,
                   L90_matched_um=-Lf*1e6*np.log1p(-np.sqrt(.9)),
                   ch_rad=dk_c*Lf, ach_rad=dk_a*Lf,
                   abs_slip_rad=abs(dk_a-dk_c)*Lf,
                   R_inf=1./np.hypot(1, dk_c*Lf)/np.hypot(1, dk_a*Lf),
                   matched_fraction_at_20mm=(transfer(.020, 0, mu_i).real/.020)**2)
    return row
