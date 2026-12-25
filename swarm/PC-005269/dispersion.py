"""Gas, plasma, and hollow-capillary waveguide dispersion models for PC-005269.

Sources directly opened in this work:
  - Carvone vapor: 1-term Sellmeier fit to Table II of Lohr et al.,
    arXiv:2610.05271 (50 mbar, 404 K: chi1 = 2.92e-5, 3.52e-5, 4.37e-5 at
    800, 400, 266.67 nm).
  - Argon (0 C, 101.325 kPa):
      * E. R. Peck and D. J. Fisher, JOSA 54, 1362 (1964) via refractiveindex.info
        Peck-0C.yml (0.4679 - 2.0587 um): n-1 = 6.7867e-5 + 3.0182943e-2/(144 - nu^2)
      * A. Bideau-Mehu et al., JQSRT 25, 395 (1981) via refractiveindex.info
        Bideau-Mehu.yml (0.1404 - 0.5677 um)
  - Fused silica capillary cladding (for 2610.05271 benchmark): standard values
    at 800, 400, 266.67 nm (1.4533, 1.4701, 1.5000).
  - High-frequency XUV response (q*omega > Ip): idealized n_XUV = 1 benchmark
    (clearly labeled), plus optional valence-electron Drude/Henke-like shift
    delta_n_XUV = -N * r_e * lam_q^2 * Z_eff / (2*pi) for sensitivity checking.
"""
import numpy as np
from scipy.special import jv, hankel1, jn_zeros
from scipy.optimize import root

C_LIGHT = 299792458.0
E_CHARGE = 1.602176634e-19
EPS0 = 8.8541878128e-12
M_ELECTRON = 9.1093837015e-31
K_BOLTZMANN = 1.380649e-23
R_E = E_CHARGE**2 / (4.0 * np.pi * EPS0 * M_ELECTRON * C_LIGHT**2)

# Carvone 1-term Sellmeier fitted to arXiv:2610.05271 Table II (p0 = 50 mbar, T0 = 404 K)
CARVONE_LAMS = np.array([800e-9, 400e-9, 800e-9 / 3.0])
CARVONE_CHI1 = np.array([2.92e-5, 3.52e-5, 4.37e-5])
_m_c, _b_c = np.polyfit(1.0 / CARVONE_LAMS**2, 1.0 / CARVONE_CHI1, 1)
CARVONE_S0 = 1.0 / _b_c
CARVONE_LAM0 = np.sqrt(-_m_c * CARVONE_S0)
CARVONE_P0_BAR = 0.050
CARVONE_T0_K = 404.0


def number_density(p_bar, T_K=404.0):
    """Ideal-gas molecular/atomic number density (m^-3)."""
    return (p_bar * 1e5) / (K_BOLTZMANN * T_K)


def plasma_freq_sq(n_e):
    """Plasma frequency squared omega_p^2 (rad^2/s^2) for electron density n_e (m^-3)."""
    return n_e * E_CHARGE**2 / (EPS0 * M_ELECTRON)


def n_minus_1_carvone(lam_m, p_bar=0.050, T_K=404.0, xuv_zeff=0.0):
    """Neutral refractive index offset n(lam)-1 for carvone vapor.

    Below 200 nm (XUV), defaults to 0.0 (n=1 reference) unless xuv_zeff > 0,
    in which case the high-frequency bound-electron tail -N r_e lam^2 Z_eff/(2pi) is used.
    """
    density_ratio = (p_bar / CARVONE_P0_BAR) * (CARVONE_T0_K / T_K)
    if lam_m > 200e-9:
        chi1 = density_ratio * CARVONE_S0 / (1.0 - (CARVONE_LAM0 / lam_m) ** 2)
        return 0.5 * chi1
    if xuv_zeff == 0.0:
        return 0.0
    N = number_density(p_bar, T_K)
    return -N * R_E * (lam_m**2) * xuv_zeff / (2.0 * np.pi)


def n_minus_1_argon(lam_m, p_bar=1.0, T_K=273.15, xuv_zeff=0.0):
    """Neutral refractive index offset n(lam)-1 for Argon gas.

    Uses Peck & Fisher (1964) for lam >= 0.47 um, Bideau-Mehu et al. (1981) for
    0.1404 <= lam < 0.47 um, and optional high-frequency tail for XUV.
    """
    lam_um = lam_m * 1e6
    nu2 = 1.0 / (lam_um**2)
    density_ratio = (p_bar / 1.01325) * (273.15 / T_K)
    if lam_um >= 0.47:
        n1_std = 6.7867e-5 + 3.0182943e-2 / (144.0 - nu2)
        return density_ratio * n1_std
    if lam_um >= 0.1404:
        # Formula 6 from Bideau-Mehu.yml (coefficients: 0 B1 C1 B2 C2 B3 C3)
        n1_std = (2.50141e-3 / (91.012 - nu2)
                  + 5.00283e-4 / (87.892 - nu2)
                  + 5.22343e-2 / (214.02 - nu2))
        return density_ratio * n1_std
    if xuv_zeff == 0.0:
        return 0.0
    N = number_density(p_bar, T_K)
    return -N * R_E * (lam_m**2) * xuv_zeff / (2.0 * np.pi)


def gas_wavevector(omega, p_bar, eta=0.0, gas='carvone', T_K=None, xuv_zeff=0.0):
    """Wavevector k(omega) = (omega/c)*[1 + (1-eta)*(n_neut-1) - wp^2/(2*omega^2)]."""
    if T_K is None:
        T_K = 404.0 if gas == 'carvone' else 273.15
    lam_m = 2.0 * np.pi * C_LIGHT / omega
    if gas == 'carvone':
        dn_neut = n_minus_1_carvone(lam_m, p_bar, T_K, xuv_zeff=xuv_zeff)
    elif gas == 'argon':
        dn_neut = n_minus_1_argon(lam_m, p_bar, T_K, xuv_zeff=xuv_zeff)
    else:
        raise ValueError(f"Unknown gas: {gas}")
    N = number_density(p_bar, T_K)
    wp2 = plasma_freq_sq(eta * N)
    return (omega / C_LIGHT) * (1.0 + (1.0 - eta) * dn_neut - wp2 / (2.0 * omega**2))


def capillary_mode_index(lam_m, a_m, mode_type, m_order, n_co, n_cl, exact=True):
    """Effective index N_mu of hollow capillary TE_{0,m+1} or TM_{0,m+1} mode.

    m_order = 0 corresponds to TE0/TM0 (first root of J1: u = 3.8317),
    m_order = 1 to TE1/TM1 (u = 7.0156), m_order = 2 to TM2 (u = 10.1735).
    """
    u = jn_zeros(1, m_order + 1)[m_order]
    k0 = 2.0 * np.pi / lam_m
    nu = n_cl / n_co
    lf = (1.0 if mode_type == 'TE' else nu**2) / np.sqrt(nu**2 - 1.0)
    N0 = n_co - (u**2) / (2.0 * (k0 * a_m) ** 2 * n_co) * (1.0 - 2j * lf / (k0 * a_m))
    if not exact:
        return N0

    def res(xy):
        N = xy[0] + 1j * xy[1]
        g_co = np.sqrt(n_co**2 - N**2 + 0j)
        g_cl = np.sqrt(n_cl**2 - N**2 + 0j)
        lhs = jv(1, k0 * a_m * g_co) / (jv(0, k0 * a_m * g_co) * g_co)
        rhs = hankel1(1, k0 * a_m * g_cl) / (hankel1(0, k0 * a_m * g_cl) * g_cl)
        if mode_type == 'TM':
            rhs *= (n_cl**2 / n_co**2)
        d = lhs - rhs
        return [d.real, d.imag]

    sol = root(res, [N0.real, N0.imag], tol=1e-14)
    return sol.x[0] + 1j * sol.x[1]


def verify_2610_table1():
    """Reproduce Table I coherence lengths of arXiv:2610.05271 (70 um silica capillary)."""
    a = 35e-6
    lam0 = 800e-9
    n_cl = {1: 1.4533, 2: 1.4701, 3: 1.5000}
    chi1 = {1: 2.92e-5, 2: 3.52e-5, 3: 4.37e-5}
    b1 = (2 * np.pi / lam0) * capillary_mode_index(lam0, a, 'TM', 0, np.sqrt(1 + chi1[1]), n_cl[1])
    b2 = (4 * np.pi / lam0) * capillary_mode_index(lam0 / 2, a, 'TE', 1, np.sqrt(1 + chi1[2]), n_cl[2])
    b3 = (6 * np.pi / lam0) * capillary_mode_index(lam0 / 3, a, 'TM', 2, np.sqrt(1 + chi1[3]), n_cl[3])
    return dict(
        dk_THG=(3 * b1 - b3).real,
        dk_FWM=(2 * b2 - b1 - b3).real,
        dk_SFG=(b1 + b2 - b3).real,
        Lc_THG_mm=np.pi / abs((3 * b1 - b3).real) * 1e3,
        Lc_FWM_mm=np.pi / abs((2 * b2 - b1 - b3).real) * 1e3,
        Lc_SFG_mm=np.pi / abs((b1 + b2 - b3).real) * 1e3,
        dk21=(b2 - 2 * b1).real,
        loss_TM0_dB_cm=20.0 * np.log10(np.e) * (2 * np.pi / lam0) * capillary_mode_index(lam0, a, 'TM', 0, np.sqrt(1 + chi1[1]), n_cl[1]).imag * 1e-2,
        loss_TE1_dB_cm=20.0 * np.log10(np.e) * (4 * np.pi / lam0) * capillary_mode_index(lam0 / 2, a, 'TE', 1, np.sqrt(1 + chi1[2]), n_cl[2]).imag * 1e-2,
        loss_TM2_dB_cm=20.0 * np.log10(np.e) * (6 * np.pi / lam0) * capillary_mode_index(lam0 / 3, a, 'TM', 2, np.sqrt(1 + chi1[3]), n_cl[3]).imag * 1e-2,
    )


def analytic_crossing_phase_mismatch(q, m, alpha, lam0, p_bar, eta=0.0, gas='carvone',
                                     w01=None, w02=None, N2_ch=None, N2_ach=None,
                                     xuv_zeff=0.0, T_K=None):
    """Exact photon-channel longitudinal phase mismatch Delta k_z for crossing (w, 2w) beams.

    Uses wave vectors K_z = (q k1 + N2 dk21) cos(alpha) + Gouy_drive,
    emitted mode k_qz = sqrt(k_q^2 - K_x^2) + Gouy_q, where
    K_x = (m k1 + dn2 dk21) sin(alpha) and m = dn1 + 2 dn2 = q (mod 2).
    """
    w1 = 2.0 * np.pi * C_LIGHT / lam0
    k1 = gas_wavevector(w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    k2 = gas_wavevector(2.0 * w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    kq = gas_wavevector(q * w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    dk21 = k2 - 2.0 * k1
    ca, sa = np.cos(alpha), np.sin(alpha)
    # Minimal |N2| parity assignment: even q -> N2_ch=0, N2_ach=+1; odd q -> N2_ch=+1, N2_ach=0
    if N2_ch is None:
        N2_ch = 0 if (q % 2 == 0) else 1
    if N2_ach is None:
        N2_ach = 1 if (q % 2 == 0) else 0
    Kx_0 = m * k1 * sa
    kqz_0 = np.sqrt(max(kq**2 - Kx_0**2, 1e-30))
    # Geometric + neutral + plasma terms (exact non-paraxial k_qz)
    dk_ch_pw = (q * k1 + N2_ch * dk21) * ca - kqz_0
    dk_ach_pw = (q * k1 + N2_ach * dk21) * ca - kqz_0
    # Wait: include exact transverse shift on kqz when dn2 = N2 (minimal-order)
    Kx_ch = (m * k1 + N2_ch * dk21) * sa
    Kx_ach = (m * k1 + N2_ach * dk21) * sa
    dk_ch = (q * k1 + N2_ch * dk21) * ca - np.sqrt(max(kq**2 - Kx_ch**2, 1e-30))
    dk_ach = (q * k1 + N2_ach * dk21) * ca - np.sqrt(max(kq**2 - Kx_ach**2, 1e-30))
    # Gouy phase mismatch at focus z=0 (z_Rj = pi w0j^2 / lam_j)
    dk_gouy_ch = 0.0
    dk_gouy_ach = 0.0
    dk_gouy_21 = 0.0
    if w01 is not None:
        w02_eff = w01 if w02 is None else w02
        zR1 = np.pi * w01**2 / lam0
        zR2 = np.pi * w02_eff**2 / (lam0 / 2.0)
        # Effective harmonic mode Rayleigh range zRq ~ zR1 (for w_q ~ w01/sqrt(q))
        zRq = zR1
        dk_gouy_ch = -(q - 2 * N2_ch) / zR1 - N2_ch / zR2 + 1.0 / zRq
        dk_gouy_ach = -(q - 2 * N2_ach) / zR1 - N2_ach / zR2 + 1.0 / zRq
        dk_gouy_21 = 2.0 / zR1 - 1.0 / zR2
    dk_ch_tot = dk_ch + dk_gouy_ch
    dk_ach_tot = dk_ach + dk_gouy_ach
    dk_slip = dk_ach_tot - dk_ch_tot
    return dict(
        k1=k1, k2=k2, kq=kq, dk21=dk21,
        dk_geom=q * k1 * (ca - np.sqrt(max(1.0 - (m / q)**2 * sa**2, 0.0))),
        dk_disp_q=q * k1 - kq,
        dk_gouy_ch=dk_gouy_ch, dk_gouy_21=dk_gouy_21,
        dk_ch=dk_ch_tot, dk_ach=dk_ach_tot, dk_slip=dk_slip,
        dk_ch_pw=dk_ch_pw, dk_ach_pw=dk_ach_pw,
        Lc_ch=np.pi / max(abs(dk_ch_tot), 1e-30),
        Lc_ach=np.pi / max(abs(dk_ach_tot), 1e-30),
        Lc_slip=np.pi / max(abs(dk_slip), 1e-30),
        theta_m=np.arcsin(np.clip(Kx_0 / kq, -1.0, 1.0)),
    )


if __name__ == '__main__':
    res = verify_2610_table1()
    print("arXiv:2610.05271 Table I check:", {k: round(v, 3) for k, v in res.items()})
    for lam in [1770e-9, 885e-9, 590e-9, 442.5e-9, 800e-9, 400e-9]:
        print(f"lam={lam*1e9:7.2f} nm: n-1(carvone 50mbar)={n_minus_1_carvone(lam):.4e}, n-1(Ar 1bar)={n_minus_1_argon(lam):.4e}")
