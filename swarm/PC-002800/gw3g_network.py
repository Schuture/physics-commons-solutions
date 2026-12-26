"""3G detector network geometry, official noise curves, ORFs, and cosmology.

Uses official Bilby ET_D_asd.txt (single 10 km triangular interferometer) and
CE_asd.txt (40 km L-shaped interferometer) stored in data/.
Network: CE-H (Hanford, 40 km), CE-L (Livingston, 40 km), and triangular ET
(Virgo site, 3 channels ET1, ET2, ET3 with 60-degree opening angle).
Cross-correlation SGWB baselines use ONLY inter-site pairs (CE-H--CE-L,
CE-H--ETk, CE-L--ETk) to avoid colocated ET noise correlations.
"""

from __future__ import annotations

import os
import numpy as np

# Physical constants (SI)
C_SI = 299792458.0
G_SI = 6.67430e-11
MSUN_SI = 1.988409870698051e30
MPC_SI = 3.0856775814913673e22
GPC_SI = 1e3 * MPC_SI
SEC_PER_YR = 365.25 * 86400.0
MTSUN_S = G_SI * MSUN_SI / C_SI**3  # G Msun / c^3 in seconds

# Planck 2018 flat LambdaCDM parameters (Aghanim+ 2020)
H0_KMS_MPC = 67.4
H0_SI = H0_KMS_MPC * 1e3 / MPC_SI
OMEGA_M = 0.315
OMEGA_L = 1.0 - OMEGA_M

# WGS84 ellipsoid parameters
_WGS84_A = 6378137.0
_WGS84_F = 1.0 / 298.257223563
_WGS84_E2 = _WGS84_F * (2.0 - _WGS84_F)


def _geodetic_to_ecef(lat_deg: float, lon_deg: float, elev_m: float) -> np.ndarray:
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    sl, cl = np.sin(lat), np.cos(lat)
    n_curv = _WGS84_A / np.sqrt(1.0 - _WGS84_E2 * sl * sl)
    x = (n_curv + elev_m) * cl * np.cos(lon)
    y = (n_curv + elev_m) * cl * np.sin(lon)
    z = (n_curv * (1.0 - _WGS84_E2) + elev_m) * sl
    return np.array([x, y, z], dtype=np.float64)


def _arm_unit_vector(lat_deg: float, lon_deg: float, az_deg: float, tilt_rad: float = 0.0) -> np.ndarray:
    """Azimuth measured counterclockwise from East (degrees North of East, Bilby convention)."""
    lat = np.deg2rad(lat_deg)
    lon = np.deg2rad(lon_deg)
    az = np.deg2rad(az_deg)
    sl, cl = np.sin(lat), np.cos(lat)
    so, co = np.sin(lon), np.cos(lon)
    east = np.array([-so, co, 0.0])
    north = np.array([-sl * co, -sl * so, cl])
    up = np.array([cl * co, cl * so, sl])
    horiz = np.cos(az) * east + np.sin(az) * north
    vec = np.cos(tilt_rad) * horiz + np.sin(tilt_rad) * up
    return vec / np.linalg.norm(vec)


class Detector:
    def __init__(
        self,
        name: str,
        site: str,
        vertex: np.ndarray,
        xarm: np.ndarray,
        yarm: np.ndarray,
        asd_freqs: np.ndarray,
        asd_vals: np.ndarray,
    ):
        self.name = name
        self.site = site
        self.vertex = vertex
        self.xarm = xarm
        self.yarm = yarm
        # Detector response tensor D = 1/2 (x x - y y)
        self.tensor = 0.5 * (np.outer(xarm, xarm) - np.outer(yarm, yarm))
        self.asd_freqs = asd_freqs
        self.asd_vals = asd_vals
        self._log_f = np.log(asd_freqs)
        self._log_asd = np.log(asd_vals)

    def psd(self, freqs: np.ndarray) -> np.ndarray:
        """One-sided strain PSD S_n(f) [Hz^-1] via log-log interpolation."""
        lf = np.log(np.clip(freqs, self.asd_freqs[0], self.asd_freqs[-1]))
        lasd = np.interp(lf, self._log_f, self._log_asd)
        return np.exp(2.0 * lasd)

    def asd(self, freqs: np.ndarray) -> np.ndarray:
        return np.sqrt(self.psd(freqs))

    def response_and_delay(self, ra: float, dec: float, psi: float):
        """Return (F_plus, F_cross, time_delay_s) for GW from sky (ra, dec) [rad].

        Source unit vector n_hat points FROM Earth TO source (propagation k = -n_hat).
        Delay tau = -(r . n_hat) / c, so h_I(f) = F_I h(f) exp(-2 pi i f tau_I).
        Using standard Anderson+ 2001 / LAL polarization basis.
        """
        cd, sd = np.cos(dec), np.sin(dec)
        ca, sa = np.cos(ra), np.sin(ra)
        n_hat = np.array([cd * ca, cd * sa, sd])
        # Basis orthogonal to n_hat (matching Anderson+ 2001: m = -e_phi, n = -e_theta)
        u_vec = np.array([sa, -ca, 0.0])  # points West-ish (wait: norm = 1)
        v_vec = np.array([-sd * ca, -sd * sa, cd])  # points North along meridian
        cp, sp = np.cos(psi), np.sin(psi)
        p_vec = cp * u_vec + sp * v_vec
        q_vec = -sp * u_vec + cp * v_vec
        e_plus = np.outer(p_vec, p_vec) - np.outer(q_vec, q_vec)
        e_cross = np.outer(p_vec, q_vec) + np.outer(q_vec, p_vec)
        f_plus = float(np.einsum("ij,ij->", self.tensor, e_plus))
        f_cross = float(np.einsum("ij,ij->", self.tensor, e_cross))
        tau = -float(np.dot(self.vertex, n_hat)) / C_SI
        return f_plus, f_cross, tau


def _build_default_data_dir() -> str:
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def build_3g_network(data_dir: str | None = None, include_et_all: bool = True) -> list[Detector]:
    """Construct CE-H (40km), CE-L (40km), and ET-10 triangle (ET1, ET2, ET3)."""
    if data_dir is None:
        data_dir = _build_default_data_dir()
    ce_tab = np.loadtxt(os.path.join(data_dir, "CE_asd.txt"))
    et_tab = np.loadtxt(os.path.join(data_dir, "ET_D_asd.txt"))

    # Hanford CE-40 (Bilby H1/CE coordinates)
    h_lat = 46.0 + 27.0 / 60.0 + 18.528 / 3600.0
    h_lon = -(119.0 + 24.0 / 60.0 + 27.5657 / 3600.0)
    h_elev = 142.554
    ce_h = Detector(
        "CE-H",
        "H",
        _geodetic_to_ecef(h_lat, h_lon, h_elev),
        _arm_unit_vector(h_lat, h_lon, 125.9994, -6.195e-4),
        _arm_unit_vector(h_lat, h_lon, 215.9994, 1.25e-5),
        ce_tab[:, 0],
        ce_tab[:, 1],
    )

    # Livingston CE-40 (Bilby L1 coordinates)
    l_lat = 30.0 + 33.0 / 60.0 + 46.4196 / 3600.0
    l_lon = -(90.0 + 46.0 / 60.0 + 27.2654 / 3600.0)
    l_elev = -6.574
    ce_l = Detector(
        "CE-L",
        "L",
        _geodetic_to_ecef(l_lat, l_lon, l_elev),
        _arm_unit_vector(l_lat, l_lon, 197.7165, -3.121e-4),
        _arm_unit_vector(l_lat, l_lon, 287.7165, -6.107e-4),
        ce_tab[:, 0],
        ce_tab[:, 1],
    )

    # ET-10 triangle at Virgo site (Bilby ET coordinates, L = 10 km)
    e_lat = 43.0 + 37.0 / 60.0 + 53.0921 / 3600.0
    e_lon = 10.0 + 30.0 / 60.0 + 16.1878 / 3600.0
    e_elev = 51.884
    v1 = _geodetic_to_ecef(e_lat, e_lon, e_elev)
    arm_len = 10000.0
    a1 = _arm_unit_vector(e_lat, e_lon, 70.5674)
    a2 = _arm_unit_vector(e_lat, e_lon, 130.5674)
    # Equilateral triangle vertices: v2 = v1 + L*a1, v3 = v1 + L*a2
    v2 = v1 + arm_len * a1
    v3 = v1 + arm_len * a2
    # ET1: at v1 along (a1, a2)
    # ET2: at v2 along (v3-v2)/L and (v1-v2)/L
    # ET3: at v3 along (v1-v3)/L and (v2-v3)/L
    u2, w2 = (v3 - v2) / arm_len, (v1 - v2) / arm_len
    u3, w3 = (v1 - v3) / arm_len, (v2 - v3) / arm_len
    et1 = Detector("ET1", "V", v1, a1, a2, et_tab[:, 0], et_tab[:, 1])
    et2 = Detector("ET2", "V", v2, u2, w2, et_tab[:, 0], et_tab[:, 1])
    et3 = Detector("ET3", "V", v3, u3, w3, et_tab[:, 0], et_tab[:, 1])
    if include_et_all:
        return [ce_h, ce_l, et1, et2, et3]
    return [ce_h, ce_l, et1]


def _spherical_bessel_j(n: int, x: np.ndarray) -> np.ndarray:
    """Accurate spherical Bessel functions j_0, j_1, j_2 for any x >= 0."""
    x = np.asarray(x, dtype=np.float64)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-3
    xs = x[small]
    xl = x[~small]
    if n == 0:
        out[small] = 1.0 - xs**2 / 6.0 + xs**4 / 120.0
        out[~small] = np.sin(xl) / xl
    elif n == 1:
        out[small] = xs / 3.0 - xs**3 / 30.0 + xs**5 / 840.0
        out[~small] = np.sin(xl) / xl**2 - np.cos(xl) / xl
    elif n == 2:
        out[small] = xs**2 / 15.0 - xs**4 / 210.0 + xs**6 / 7560.0
        out[~small] = (3.0 / xl**3 - 1.0 / xl) * np.sin(xl) - 3.0 / xl**2 * np.cos(xl)
    else:
        raise ValueError(f"Unsupported order {n}")
    return out


def overlap_reduction_function(det1: Detector, det2: Detector, freqs: np.ndarray) -> np.ndarray:
    """Exact analytic overlap reduction function gamma_IJ(f) (Flanagan 1993; Allen & Romano 1999).

    Normalized so gamma_II(0) = 1 for a 90-degree L-shaped interferometer,
    gamma_II(0) = sin^2(60 deg) = 3/4 for a 60-degree ET interferometer, and
    gamma_{ET1,ET2}(0) = -3/8 for colocated 60-degree triangle channels.
    """
    dx = det1.vertex - det2.vertex
    dist = float(np.linalg.norm(dx))
    d1, d2 = det1.tensor, det2.tensor
    # Contractions (Allen & Romano 1999 Eqs. 3.31-3.36)
    d1d2 = float(np.einsum("ij,ij->", d1, d2))
    if dist < 1e-9:
        return np.full_like(freqs, 2.0 * d1d2, dtype=np.float64)

    s = dx / dist
    d1s = d1 @ s
    d2s = d2 @ s
    sd1s = float(np.dot(s, d1s))
    sd2s = float(np.dot(s, d2s))
    d1sd2s = float(np.dot(d1s, d2s))

    alpha = 2.0 * np.pi * freqs * dist / C_SI
    j0 = _spherical_bessel_j(0, alpha)
    j1 = _spherical_bessel_j(1, alpha)
    j2 = _spherical_bessel_j(2, alpha)
    # Using Allen & Romano 1999 Eq. (3.32) with j0, j1/alpha, j2/alpha^2:
    # A(a) = (j0 - 2 j1/a + 2 j2/a^2) -> wait: compute exact coefficients via
    # Flanagan's (rho1, rho2, rho3) using Taylor-safe combinations!
    # We use the exact Flanagan (1993) / Allen & Romano (1999) tensor formula:
    # Gamma(a) = 5 * [ c1 * d1d2 + c2 * d1sd2s + c3 * sd1s*sd2s ]
    # where from isotropic integral of Lambda_{ab,cd}(n) exp(i a s.n):
    #   I0(a) = j0(a), I1(a) = j1(a)/a, I2(a) = j2(a)/a^2, I3(a) = j3(a)/a^3, I4(a) = j4(a)/a^4
    # Exact algebraic check at a -> 0: j0=1, j1/a=1/3, j2/a^2=1/15, j3/a^3=1/105, j4/a^4=1/945.
    # For traceless symmetric d1, d2:
    #   int (dOmega/4pi) d1_ab d2_cd Lambda_abcd e^{i a s.n}
    #   = (2/5) * (5/2) * ... Let's use the exact Allen & Romano (1999) Eq. (3.32):
    #   gamma(a) = 5/2 * (A(a) d1:d2 + B(a) d1s.d2s + C(a) (s.d1.s)(s.d2.s))
    #   WAIT: A(a) = 2/5 j0 - 4/7 j2 + 2/35 j4 ? No, verify directly via
    #   derivatives of j0(a)! Even simpler, use rho_1, rho_2, rho_3 from Flanagan (1993) Eq. (2.15):
    #   rho1 = (1/20)(j0 + 2 j2/7 ? ) -> derive EXACTLY in closed form:
    #   Let F(a) = int_{-1}^1 (1/2) e^{iax} dx = j0(a)
    #   x^2 -> -F''(a) = j0(a) - 2 j1(a)/a
    #   x^4 -> F''''(a) = j0(a) - 4 j1(a)/a + 8 j2(a)/a^2 ... WAIT: check carefully!
    #   Compute exact moments M_{2k}(a) = (1/2) int_{-1}^1 x^{2k} e^{iax} dx by stable series/recurrence!
    small = alpha < 0.2
    m0 = np.empty_like(alpha)
    m2 = np.empty_like(alpha)
    m4 = np.empty_like(alpha)

    if np.any(small):
        a2 = alpha[small] ** 2
        # M_{2k}(a) = sum_{n=0}^inf (-1)^n a^{2n} / ((2n)! (2n+2k+1))
        m0s = np.zeros_like(a2)
        m2s = np.zeros_like(a2)
        m4s = np.zeros_like(a2)
        term = np.ones_like(a2)
        for n in range(10):
            if n > 0:
                term = -term * a2 / ((2 * n - 1) * (2 * n))
            m0s += term / (2 * n + 1)
            m2s += term / (2 * n + 3)
            m4s += term / (2 * n + 5)
        m0[small], m2[small], m4[small] = m0s, m2s, m4s

    if np.any(~small):
        al = alpha[~small]
        sa, ca = np.sin(al), np.cos(al)
        m0l = sa / al
        # Integration by parts: M_k = (1/2)[x^k sin(ax)/a + k x^{k-1} cos(ax)/a^2]|_{-1}^1 - k(k-1)/a^2 M_{k-2}
        # For even k: M_k(a) = sin(a)/a + k cos(a)/a^2 - k(k-1)/a^2 M_{k-2}(a)
        m2l = m0l + 2.0 * ca / al**2 - 2.0 * m0l / al**2
        m4l = m0l + 4.0 * ca / al**2 - 12.0 * m2l / al**2
        m0[~small], m2[~small], m4[~small] = m0l, m2l, m4l

    # Exact isotropic sky average of Lambda_{ab,cd}(n) e^{i a s.n} for traceless symmetric d1, d2:
    # Lambda_{ab,cd}(n) = P_ac P_bd + P_ad P_bc - P_ab P_cd, P_ab = delta_ab - n_a n_b
    # Contracting with traceless symmetric d1^ab d2^cd gives:
    #   2 d1:d2 - 4 d1_ac d2_c^b n_a n_b + (d1_ab n_a n_b)(d2_cd n_c n_d)
    # Using isotropic averages <n_a n_b e^{ias.n}> = p1 delta_ab + q1 s_a s_b
    #   where p1 = (m0 - m2)/2, q1 = (3 m2 - m0)/2
    # and <n_a n_b n_c n_d e^{ias.n}> = p2 (d_ab d_cd + d_ac d_bd + d_ad d_bc)
    #   + q2 (6 sym d s s) + r2 s_a s_b s_c s_d
    # Solving the three scalar contractions (trace with d, s, and both) gives:
    #   p2 = (m0 - 2 m2 + m4) / 8
    #   q2 = (-m0 + 6 m2 - 5 m4) / 8
    #   r2 = (3 m0 - 30 m2 + 35 m4) / 8
    # Contracting with d1^ab d2^cd (traceless symmetric):
    #   <d1_ab d2_cd n_a n_b n_c n_d> = 2 p2 d1:d2 + 4 q2 d1s.d2s + r2 (s.d1.s)(s.d2.s)
    # Therefore total average normalized by 5/2 (since at a=0, avg = (2 - 4/3 + 2/15) d1:d2 = 4/5 d1:d2,
    # and we want gamma_II(0) = 2 d1:d2 = 1 for L-shaped detector):
    p1 = 0.5 * (m0 - m2)
    q1 = 0.5 * (3.0 * m2 - m0)
    p2 = (m0 - 2.0 * m2 + m4) / 8.0
    q2 = (-m0 + 6.0 * m2 - 5.0 * m4) / 8.0
    r2 = (3.0 * m0 - 30.0 * m2 + 35.0 * m4) / 8.0

    avg = (
        (2.0 * m0 - 4.0 * p1 + 2.0 * p2) * d1d2
        + (-4.0 * q1 + 4.0 * q2) * d1sd2s
        + r2 * sd1s * sd2s
    )
    return 2.5 * avg


def overlap_reduction_quadrature(
    det1: Detector, det2: Detector, freqs: np.ndarray, n_mu: int = 40, n_phi: int = 80
) -> np.ndarray:
    """Independent numerical sky-and-polarization quadrature for gamma_IJ(f)."""
    mus, ws = np.polynomial.legendre.leggauss(n_mu)
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    dphi = 2.0 * np.pi / n_phi
    out = np.zeros_like(freqs, dtype=np.float64)
    # Polarization average: <F1+ F2+ + F1x F2x>_psi = (F1+ F2+ + F1x F2x) at psi=0
    for mu, w in zip(mus, ws):
        dec = np.arcsin(mu)
        for ra in phis:
            f1p, f1x, t1 = det1.response_and_delay(ra, dec, 0.0)
            f2p, f2x, t2 = det2.response_and_delay(ra, dec, 0.0)
            amp = f1p * f2p + f1x * f2x
            phase = np.cos(2.0 * np.pi * freqs * (t1 - t2))
            out += (w * dphi / (4.0 * np.pi)) * amp * phase
    # Normalize so L-shape auto at f=0 is 1 (since <F+^2 + Fx^2>_sky = 2/5)
    return 2.5 * out


def omega_to_strain_factor(freqs: np.ndarray) -> np.ndarray:
    """Factor kappa_0(f) = 3 H0^2 / (10 pi^2 f^3) such that S_IJ^gw(f) = gamma_IJ(f) kappa_0(f) Omega_gw(f)."""
    return 3.0 * H0_SI**2 / (10.0 * np.pi**2 * freqs**3)


def inter_site_pairs(dets: list[Detector]) -> list[tuple[int, int]]:
    """Return index pairs (I, J) with I < J belonging to distinct geographical sites."""
    pairs = []
    for i in range(len(dets)):
        for j in range(i + 1, len(dets)):
            if dets[i].site != dets[j].site:
                pairs.append((i, j))
    return pairs


# --- Flat LambdaCDM cosmology helpers ---

def ez(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=np.float64)
    return np.sqrt(OMEGA_M * (1.0 + z) ** 3 + OMEGA_L)


def build_cosmology_interpolators(z_max: float = 10.0, n_grid: int = 2000):
    """Return dict of callable interpolators: dL_Gpc(z), z_of_dL_Gpc(dL), dVc_dz_Gpc3(z)."""
    z = np.linspace(0.0, z_max, n_grid)
    inv_e = 1.0 / ez(z)
    # Comoving distance in Gpc: (c / H0) int_0^z dz'/E(z')
    dc_gpc = np.zeros_like(z)
    dc_gpc[1:] = np.cumsum(0.5 * (inv_e[:-1] + inv_e[1:]) * np.diff(z)) * (C_SI / H0_SI) / GPC_SI
    dl_gpc = (1.0 + z) * dc_gpc
    dvc_dz_gpc3 = 4.0 * np.pi * (C_SI / H0_SI / GPC_SI) * dc_gpc**2 * inv_e
    return {
        "z_grid": z,
        "dc_gpc": dc_gpc,
        "dl_gpc": dl_gpc,
        "dvc_dz_gpc3": dvc_dz_gpc3,
        "dL_Gpc": lambda zv: np.interp(zv, z, dl_gpc),
        "z_of_dL_Gpc": lambda dl: np.interp(dl, dl_gpc, z),
        "dVc_dz_Gpc3": lambda zv: np.interp(zv, z, dvc_dz_gpc3),
    }


def omega_bns_newtonian(
    freqs: np.ndarray,
    z_grid: np.ndarray,
    rm_z: np.ndarray,
    mean_mc_53_msun: float,
    m_tot_mean_msun: float = 2.8,
) -> np.ndarray:
    """Astrophysical BNS SGWB Omega_BNS(f) [Phinney 2001; Zhong+ 2025 Eq. S15-S16].

    rm_z is the source-frame merger rate density R_m(z) in Gpc^-3 yr^-1.
    Includes sharp ISCO cutoff at f_ISCO / (1 + z) for consistency with inspiral waveforms.
    """
    rho_c_si = 3.0 * H0_SI**2 / (8.0 * np.pi * G_SI)
    rm_si = rm_z / (GPC_SI**3 * SEC_PER_YR)
    mc_si = (mean_mc_53_msun ** 0.6) * MSUN_SI
    e_z = ez(z_grid)
    f_isco_src = C_SI**3 / (6.0**1.5 * np.pi * G_SI * m_tot_mean_msun * MSUN_SI)
    # Vectorize over freqs
    f_src = freqs[:, None] * (1.0 + z_grid[None, :])
    dE_df = (
        (np.pi * G_SI) ** (2.0 / 3.0)
        * (mc_si ** (5.0 / 3.0))
        / 3.0
        * (f_src ** (-1.0 / 3.0))
        * (f_src <= f_isco_src)
    )
    integrand = (rm_si[None, :] / ((1.0 + z_grid[None, :]) * e_z[None, :])) * dE_df
    integral = np.trapezoid(integrand, z_grid, axis=1)
    # Note rho_c in energy units is rho_c_si * c^2
    return (freqs / (rho_c_si * C_SI**2 * H0_SI)) * integral
