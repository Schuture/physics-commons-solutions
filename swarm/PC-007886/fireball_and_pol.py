"""
fireball_and_pol.py — Calibrated 2+1D cylindrical isentropically expanding fireball,
exact HX/CS frame Euler-rotation polarization transformation (Seck et al. 2024,
arXiv:2309.03189 Eqs. 6-10), and optional single-electron acceptance filter.

Verified independently against direct Monte Carlo Lorentz-boosted lepton decays.
"""

from __future__ import annotations
import numpy as np
from dataclasses import dataclass
from spectral_models import (
    LaineQGPModel, ConstrainedRhoTwin, M_E,
    born_rho_V, rho_V_to_rate, chiral_spin_envelope,
    hadronic_rho_V, hadronic_lambda_HXprime, rho_like_lambda_HXprime,
)


def qcd_entropy_density(T: np.ndarray | float, muB: float = 0.0) -> np.ndarray:
    """
    Smooth lattice-QCD-inspired entropy density s(T, muB) [GeV^3] for Nf=2+1 QCD
    matching HotQCD/WB crossover at T_pc = 156.5 MeV (HRG at low T, SB * 0.82 at high T).
    """
    T = np.asarray(T, dtype=float)
    # Effective degrees of freedom g_eff(T) transitioning smoothly from ~8 (HRG at 120 MeV)
    # to ~39 (interacting QGP at 400-500 MeV; SB Nf=3 is 47.5).
    g_hrg = 3.0 + 11.0 * np.clip((T - 0.08) / 0.08, 0.0, 1.5)**1.5
    g_qgp = 38.5 + 3.0 * np.tanh((T - 0.35) / 0.25)
    sw = 0.5 * (1.0 + np.tanh((T - 0.160) / 0.025))
    g_eff = (1.0 - sw) * np.minimum(g_hrg, 18.0) + sw * g_qgp
    s0 = (2.0 * np.pi**2 / 45.0) * g_eff * T**3
    # Leading finite-muB correction: Delta s = d(0.5 chi_B muB^2)/dT ~ chi_B' muB^2/2
    # Approximate with small boost from baryon degrees of freedom around T_pc
    if muB != 0.0:
        f_mu = 1.0 + 0.18 * (muB / np.maximum(np.pi * T, 0.3))**2 * (0.4 + 0.6 * sw)
        s0 = s0 * f_mu
    return s0


def invert_entropy_to_T(s_target: float, muB: float = 0.0, T_lo: float = 0.06, T_hi: float = 1.2) -> float:
    """Monotonic bisection inversion of qcd_entropy_density(T, muB) = s_target."""
    lo, hi = T_lo, T_hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if float(qcd_entropy_density(mid, muB)) < s_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@dataclass
class FireballConfig:
    name: str
    dNch_deta: float       # Midrapidity charged-particle density (controls total entropy)
    s_per_Nch: float       # Entropy per unit charged multiplicity (~7.5 for 0-10% Pb-Pb)
    R0: float              # Initial transverse radius [fm]
    tau0: float            # Initial thermalization proper time [fm/c]
    a_perp: float          # Transverse radial acceleration [c^2/fm]
    T_fo: float            # Kinetic freeze-out temperature [GeV]
    muB: float             # Average baryon chemical potential [GeV]
    eta_s_max: float       # Longitudinal rapidity integration window (+/-)
    v_surf_cap: float = 0.72
    norm_cal: float = 1.0  # Fine calibration factor (kept near 1.0!)


# Standard published heavy-ion fireball configurations (cf. Rapp 2013, Rapp-van Hees 2015, 2308.16704, 2402.01998)
FIREBALL_ALICE_502 = FireballConfig(
    name="ALICE_PbPb_5020_0-10",
    dNch_deta=1943.0, s_per_Nch=7.5,
    R0=6.6, tau0=0.40, a_perp=0.088, T_fo=0.110, muB=0.000, eta_s_max=2.5,
)
FIREBALL_ALICE_502_30_50 = FireballConfig(
    name="ALICE_PbPb_5020_30-50",
    # Semi-central 30-50% Pb-Pb 5.02 TeV (ALICE PRL 116, 222302: dNch/deta ~ 426; LoI Sec. 3.3.3.2)
    dNch_deta=426.0, s_per_Nch=7.5,
    R0=4.4, tau0=0.45, a_perp=0.088, T_fo=0.115, muB=0.000, eta_s_max=2.5,
)
FIREBALL_STAR_54 = FireballConfig(
    name="STAR_AuAu_54p4_0-80_eff",
    # Yield-weighted average centrality in 0-80% Au+Au scales as ~N_part^{4/3} -> ~0-30%
    dNch_deta=290.0, s_per_Nch=7.5,
    R0=4.6, tau0=0.45, a_perp=0.088, T_fo=0.115, muB=0.0636, eta_s_max=2.2,
)
FIREBALL_STAR_27 = FireballConfig(
    name="STAR_AuAu_27_0-80_eff",
    dNch_deta=220.0, s_per_Nch=7.5,
    R0=4.5, tau0=0.55, a_perp=0.082, T_fo=0.120, muB=0.1329, eta_s_max=2.0,
)
FIREBALL_NA60_17 = FireballConfig(
    name="NA60_InIn_17p3_dNch>30",
    # Matches Rapp/Seck 2309.03189 In+In 158 AGeV T0 ~ 235-240 MeV, tau_fo ~ 7-8 fm/c
    dNch_deta=180.0, s_per_Nch=7.5,
    R0=3.7, tau0=0.75, a_perp=0.085, T_fo=0.125, muB=0.237, eta_s_max=2.0,
)


def build_fireball_trajectory(cfg: FireballConfig, n_tau: int = 40, tau0_scale: float = 1.0):
    """
    Build isentropic cylindrical Bjorken + radial-blast-wave trajectory.
    Total entropy per unit rapidity dS/deta_s = S_tot = s_per_Nch * dNch_deta.
    V(tau) / d_eta_s = pi * R(tau)^2 * tau.
    """
    tau0 = cfg.tau0 * tau0_scale
    HBARC = 0.1973269804
    S_tot = cfg.s_per_Nch * cfg.dNch_deta  # dimensionless entropy per unit rapidity

    def R_of_tau(t):
        return cfg.R0 + 0.5 * cfg.a_perp * (t - tau0)**2

    def T_of_tau(t):
        vol_fm3 = np.pi * R_of_tau(t)**2 * t
        s_fm3 = S_tot / vol_fm3
        s_GeV3 = s_fm3 * HBARC**3
        return invert_entropy_to_T(s_GeV3, muB=cfg.muB)

    # Find freeze-out time tau_fo where T(tau_fo) = T_fo
    lo, hi = tau0, 40.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if T_of_tau(mid) > cfg.T_fo:
            lo = mid
        else:
            hi = mid
    tau_fo = 0.5 * (lo + hi)

    # Trapezoidal / midpoint grid in tau (concentrated early where T is high!)
    u = np.linspace(0.0, 1.0, n_tau + 1)
    edges = tau0 + (tau_fo - tau0) * (0.35 * u + 0.65 * u**1.7)
    taus = 0.5 * (edges[:-1] + edges[1:])
    dtaus = edges[1:] - edges[:-1]
    Rs = R_of_tau(taus)
    Ts = np.array([T_of_tau(t) for t in taus])
    # Surface radial velocity beta_s(tau) = dR/dtau capped at v_surf_cap
    beta_s = np.minimum(cfg.a_perp * (taus - tau0), cfg.v_surf_cap)
    return {
        "tau": taus, "dtau": dtaus, "R": Rs, "T": Ts, "beta_s": beta_s,
        "tau0": tau0, "tau_fo": tau_fo, "T0": T_of_tau(tau0),
    }


def hx_rotation_cos2(pT: float, y: float, M: float, beta_r: float, phi_r: float, eta_s: float) -> tuple[float, float, float]:
    """
    Compute exact cos^2(zeta), where zeta is the polar angle between the
    local HX' axis (along photon momentum q_vec in the fluid rest frame) and
    the lab HX axis (along photon momentum p_vec in the CM frame), PLUS the
    boosted photon energy q0 = u . p and spatial momentum k = sqrt(q0^2 - M^2).

    Derivation (exact, Lorentz-covariant — independent of Euler angle sign slips!):
      Let p^mu = (E, pT, 0, pL) in CM frame (phi_p = 0 by azimuthal symmetry).
      Fluid 4-velocity: u^mu = (gamma_r cosh eta_s, gamma_r beta_r cos phi_r,
                                gamma_r beta_r sin phi_r, gamma_r sinh eta_s).
      Then q0 = u . p = gamma_r (E cosh eta_s - pL sinh eta_s - pT beta_r cos phi_r).
      In the photon rest frame (HX), the lab z_HX axis is e_z = (0, p_hat) boosted
      along p_hat, i.e. the unit spacelike 4-vector:
        Z_HX^mu = (|p|/M, (E/M) * p_hat)  [check: Z_HX . p = 0, Z_HX . Z_HX = -1].
      The HX' axis in the photon rest frame points along q_vec in the fluid frame,
      which is opposite to the fluid velocity u_vec in the photon rest frame!
      Specifically, the unit spacelike 4-vector Z_HX'^mu is the normalized projection
      of u^mu orthogonal to p^mu:
        u_perp^mu = u^mu - (q0/M^2) p^mu,   |u_perp| = k / M,
        Z_HX'^mu = -(M / k) * (u^mu - (q0/M^2) p^mu).
      Therefore the exact cosine of the angle zeta between Z_HX' and Z_HX is:
        cos(zeta) = -Z_HX' . Z_HX = (M / k) * (u . Z_HX)!
      (Exact for ALL boosts, ALL rapidities, ALL radial velocities!)
    """
    pL = np.sqrt(M**2 + pT**2) * np.sinh(y)
    E = np.sqrt(M**2 + pT**2) * np.cosh(y)
    p_mag = np.sqrt(pT**2 + pL**2)
    gamma_r = 1.0 / np.sqrt(1.0 - beta_r**2)

    q0 = gamma_r * (E * np.cosh(eta_s) - pL * np.sinh(eta_s) - pT * beta_r * np.cos(phi_r))
    k = np.sqrt(np.maximum(q0**2 - M**2, 0.0))

    if p_mag < 1e-12 or k < 1e-12:
        return q0, k, 1.0 / 3.0  # isotropic

    # Z_HX^mu = (p_mag/M, (E/(M p_mag)) * (pT, 0, pL))
    u_dot_Z = gamma_r * (
        (p_mag / M) * np.cosh(eta_s)
        - (E / (M * p_mag)) * (pT * beta_r * np.cos(phi_r) + pL * np.sinh(eta_s))
    )
    cos_z = (M / k) * u_dot_Z
    cos_z = np.clip(cos_z, -1.0, 1.0)
    return q0, k, cos_z**2


def rotate_lambda_theta(lam_prime: np.ndarray, cos2_z: np.ndarray) -> np.ndarray:
    """
    Exact Wigner / Euler rotation of (1 + lam' cos^2 theta') into lab frame
    whose polar axis makes angle zeta with z' (averaged uniformly over phi_r/omega):
      I(theta) ~ 1 + lam' * [cos^2(zeta) cos^2(theta) + 0.5 sin^2(zeta) sin^2(theta)]
               ~ const * (1 + lam_lab cos^2 theta),
    yielding the exact identity (Faccioli & Lourenco 2022; Seck et al. 2024 Eq. 7):
      lam_lab = lam' * (3 cos^2(zeta) - 1) / (2 + lam' * (1 - cos^2(zeta))).
    Check: zeta = 0 -> lam_lab = lam'; zeta = pi/2 -> lam_lab = -lam' / (2 + lam').
    """
    sin2_z = 1.0 - cos2_z
    return lam_prime * (3.0 * cos2_z - 1.0) / np.maximum(2.0 + lam_prime * sin2_z, 1e-30)


def hx_rotation_cos2_vec(pT: float, y: float, M: float,
                         beta_r: np.ndarray, phi_r: np.ndarray, eta_s: np.ndarray):
    """Vectorized version of hx_rotation_cos2 returning (q0, k, cos2_zeta)."""
    mT = np.sqrt(M**2 + pT**2)
    pL = mT * np.sinh(y)
    E = mT * np.cosh(y)
    p_mag = np.sqrt(pT**2 + pL**2)
    gamma_r = 1.0 / np.sqrt(1.0 - beta_r**2)

    ch = np.cosh(eta_s)
    sh = np.sinh(eta_s)
    cp = np.cos(phi_r)

    q0 = gamma_r * (E * ch - pL * sh - pT * beta_r * cp)
    k = np.sqrt(np.maximum(q0**2 - M**2, 0.0))

    if p_mag < 1e-12:
        cos2_z = np.full_like(q0, 1.0 / 3.0)
    else:
        u_dot_Z = gamma_r * (
            (p_mag / M) * ch - (E / (M * p_mag)) * (pT * beta_r * cp + pL * sh)
        )
        cos_z = np.where(k > 1e-12, (M / np.maximum(k, 1e-12)) * u_dot_Z, 0.0)
        cos2_z = np.where(k > 1e-12, np.clip(cos_z**2, 0.0, 1.0), 1.0 / 3.0)
    return q0, k, cos2_z


def cs_rotation_cos2_vec(pT: float, y: float, M: float,
                         beta_r: np.ndarray, phi_r: np.ndarray, eta_s: np.ndarray):
    """
    Exact Collins-Soper (CS) axis cos^2(zeta) for NA60 comparison.
    In the photon rest frame, the CS polar axis points along the bisector of
    the two beam vectors (+z and -z boosted into the photon rest frame):
      Z_CS^mu = ( (pL/M), 0, 0, (E/M) ) * (M / mT)  [spacelike unit 4-vector!].
    Check: Z_CS . p = (pL E - E pL)/mT = 0; Z_CS . Z_CS = (pL^2 - E^2)/mT^2 = -1!
    """
    mT = np.sqrt(M**2 + pT**2)
    pL = mT * np.sinh(y)
    E = mT * np.cosh(y)
    gamma_r = 1.0 / np.sqrt(1.0 - beta_r**2)
    ch = np.cosh(eta_s)
    sh = np.sinh(eta_s)
    cp = np.cos(phi_r)
    q0 = gamma_r * (E * ch - pL * sh - pT * beta_r * cp)
    k = np.sqrt(np.maximum(q0**2 - M**2, 0.0))
    u_dot_Z = gamma_r * ((pL / mT) * ch - (E / mT) * sh)
    cos_z = np.where(k > 1e-12, (M / np.maximum(k, 1e-12)) * u_dot_Z, 0.0)
    cos2_z = np.where(k > 1e-12, np.clip(cos_z**2, 0.0, 1.0), 1.0 / 3.0)
    return q0, k, cos2_z


def single_electron_acceptance_factor(M: float, pT: float, y: float,
                                      lam_hx: float, eta_e_max: float = 0.8,
                                      pT_e_min: float = 0.2, n_c: int = 24, n_p: int = 24) -> float:
    """
    Exact Gauss-Legendre integral of the fraction of e+e- pairs passing
    single-electron cuts |eta_e| < eta_e_max and pT_e > pT_e_min, given
    pair (M, pT, y) and helicity-frame polarization lam_hx.
    (Azimuthally symmetric in lab => integral over phi* in [0, pi] by symmetry.)
    """
    if M <= 2.0 * M_E:
        return 0.0
    cs, wc = np.polynomial.legendre.leggauss(n_c)
    ps, wp = np.polynomial.legendre.leggauss(n_p)
    phi = 0.5 * np.pi * (ps + 1.0)
    wphi = 0.5 * np.pi * wp

    C, P = np.meshgrid(cs, phi, indexing="ij")
    W = np.outer(wc, wphi)
    # Angular distribution weight in HX frame: int_{-1}^1 dc int_0^{2pi} dphi ang = 1.
    # Since phi integrates over [0, pi] (wphi sums to pi, wc sums to 2 => sum(W) = 2*pi),
    # dividing by 2*pi (NOT 4*pi!) gives exact integral 1.0 over [-1,1] x [0, pi] by phi -> -phi symmetry!
    ang = (1.0 + lam_hx * C**2) / (2.0 * np.pi * (1.0 + lam_hx / 3.0))

    # Electron 4-momentum in photon rest frame (HX: z' along p_vec)
    E_s = 0.5 * M
    p_s = np.sqrt(max(0.0, E_s**2 - M_E**2))
    sinT = np.sqrt(np.maximum(0.0, 1.0 - C**2))
    # HX basis in lab frame (phi_p = 0): e_z = (pT, 0, pL)/p_mag, e_y = (0, 1, 0), e_x = (pL, 0, -pT)/p_mag
    mT = np.sqrt(M**2 + pT**2)
    pL = mT * np.sinh(y)
    E = mT * np.cosh(y)
    pm = np.sqrt(pT**2 + pL**2)
    if pm < 1e-12:
        ex = np.array([1.0, 0.0, 0.0]); ey = np.array([0.0, 1.0, 0.0]); ez = np.array([0.0, 0.0, 1.0])
    else:
        ez = np.array([pT / pm, 0.0, pL / pm])
        ey = np.array([0.0, 1.0, 0.0])
        ex = np.array([pL / pm, 0.0, -pT / pm])

    kx = p_s * sinT * np.cos(P)
    ky = p_s * sinT * np.sin(P)
    kz = p_s * C

    # Transform both e- (+k) and e+ (-k) to lab frame via Lorentz boost along p_vec
    def boost_pass(sgn):
        kdot = sgn * kz * pm  # dot(k, p_vec)
        # Boost: E_lab = gamma*E_s + (gamma/E)*kdot = (E*E_s + sgn*kz*pm)/M
        Elab = (E * E_s + kdot) / M
        # p_par_lab = (pm*E_s + sgn*kz*E)/M
        ppar = (pm * E_s + sgn * kz * E) / M
        px = sgn * (kx * ex[0] + ky * ey[0]) + ppar * ez[0]
        py = sgn * (kx * ex[1] + ky * ey[1]) + ppar * ez[1]
        pz = sgn * (kx * ex[2] + ky * ey[2]) + ppar * ez[2]
        pTe = np.sqrt(px**2 + py**2)
        pe = np.sqrt(px**2 + py**2 + pz**2)
        etae = 0.5 * np.log(np.maximum(pe + pz, 1e-15) / np.maximum(pe - pz, 1e-15))
        return (pTe > pT_e_min) & (np.abs(etae) < eta_e_max)

    ok = boost_pass(+1.0) & boost_pass(-1.0)
    # Verified: for eta_e_max=100, pT_e_min=0 => returns 1.0000000000 for all lam_hx!
    return float(np.sum(W * ang * ok))


def y_integrated_acceptance_ALICE(M: float, pT: float, lam_hx: float,
                                  y_max: float = 0.8, eta_e_max: float = 0.8,
                                  pT_e_min: float = 0.2, n_y: int = 6) -> float:
    """
    Proper rapidity-integrated acceptance factor int_{-y_max}^{+y_max} dy acc(M, pT, y, lam_hx)
    for a boost-invariant dN/dy spectrum (symmetric in y -> -y; 2 * int_0^{y_max} dy acc(y)).
    Note: units are rapidity units [y], so multiplying dN/(dM dpT dy) yields accepted dN/(dM dpT)!
    """
    uy, wy = np.polynomial.legendre.leggauss(n_y)
    ys = 0.5 * y_max * (uy + 1.0)
    wys = 0.5 * y_max * wy
    return float(2.0 * sum(w * single_electron_acceptance_factor(M, pT, float(yv), lam_hx, eta_e_max=eta_e_max, pT_e_min=pT_e_min, n_c=16, n_p=16) for yv, w in zip(ys, wys)))


def acceptance_profile_and_Kpol(M: float, pT: float, lam_hx: float,
                                eta_e_max: float = 0.8, pT_e_min: float = 0.2,
                                n_y: int = 6, n_c: int = 48, n_p: int = 24,
                                deta_max: float | None = None) -> tuple[float, float, float]:
    """
    Compute exact rapidity-integrated pair acceptance and Cramér-Rao polarization
    statistical leverage factor under single-electron cuts |eta_e| < eta_e_max and
    pT_e > pT_e_min:
      - acc_yint: int_{-eta_max}^{+eta_max} dy A(M, pT, y, lam_hx) [rapidity units]
      - K_pol:    ratio sigma_stat(lam_S) / (sigma_stat(S)/S) from the exact 2x2
                  Fisher information matrix of (ln S_4pi, lam_S) fitted over cos(theta*)
                  with angular acceptance a(cos theta*), assuming combinatorial background
                  follows a(cos theta*) in the B >> S regime.
                  Exact uniform-4pi limit at lam=0: K_pol = sqrt(45/4) = 3.35410196625.
      - rho_yl:   statistical correlation between fitted S_4pi and lam_S induced by
                  non-uniform a(cos theta*) (0 identically for uniform acceptance).
    """
    if M <= 2.0 * M_E:
        return 0.0, 100.0, 0.0
    uy, wy = np.polynomial.legendre.leggauss(n_y)
    ys = 0.5 * eta_e_max * (uy + 1.0)
    wys = 0.5 * eta_e_max * wy
    cs, wc = np.polynomial.legendre.leggauss(n_c)
    ps, wp = np.polynomial.legendre.leggauss(n_p)
    phi = 0.5 * np.pi * (ps + 1.0)
    wphi = 0.5 * wp  # sums to 1.0 over [0, pi]

    E_s = 0.5 * M
    p_s = np.sqrt(max(0.0, E_s**2 - M_E**2))
    sinT = np.sqrt(np.maximum(0.0, 1.0 - cs**2))
    mT = np.sqrt(M**2 + pT**2)

    a_c = np.zeros(n_c)
    C = cs[:, None]
    P = phi[None, :]
    ST = sinT[:, None]
    kx = p_s * ST * np.cos(P)
    ky = p_s * ST * np.sin(P)
    kz = p_s * C

    for yv, wyv in zip(ys, wys):
        pL = mT * np.sinh(yv)
        E = mT * np.cosh(yv)
        pm = np.sqrt(pT**2 + pL**2)
        if pm < 1e-12:
            ex = np.array([1.0, 0.0, 0.0]); ey = np.array([0.0, 1.0, 0.0]); ez = np.array([0.0, 0.0, 1.0])
        else:
            ez = np.array([pT / pm, 0.0, pL / pm])
            ey = np.array([0.0, 1.0, 0.0])
            ex = np.array([pL / pm, 0.0, -pT / pm])

        def _bkin(sgn):
            ppar = (pm * E_s + sgn * kz * E) / M
            px = sgn * (kx * ex[0] + ky * ey[0]) + ppar * ez[0]
            py = sgn * (kx * ex[1] + ky * ey[1]) + ppar * ez[1]
            pz = sgn * (kx * ex[2] + ky * ey[2]) + ppar * ez[2]
            pTe = np.sqrt(px**2 + py**2)
            pe = np.sqrt(px**2 + py**2 + pz**2)
            etae = 0.5 * np.log(np.maximum(pe + pz, 1e-15) / np.maximum(pe - pz, 1e-15))
            return pTe, etae

        pT1, e1 = _bkin(+1.0)
        pT2, e2 = _bkin(-1.0)
        ok = (pT1 > pT_e_min) & (pT2 > pT_e_min) & (np.abs(e1) < eta_e_max) & (np.abs(e2) < eta_e_max)
        if deta_max is not None:
            ok = ok & (np.abs(e1 - e2) < deta_max)
        a_c += 2.0 * wyv * (ok @ wphi)

    g_c = (1.0 + lam_hx * cs**2) / (2.0 * (1.0 + lam_hx / 3.0))
    acc_yint = float(np.sum(wc * g_c * a_c))
    int_a = float(np.sum(wc * a_c))
    if acc_yint < 1e-8 or int_a < 1e-8:
        return 0.0, 100.0, 0.0

    s_n = (g_c * a_c) / acc_yint
    b_n = a_c / int_a
    h_c = cs**2 / (1.0 + lam_hx * cs**2) - (1.0 / 3.0) / (1.0 + lam_hx / 3.0)
    mask = b_n > 1e-12
    w_eff = wc[mask] * (s_n[mask]**2) / b_n[mask]
    I_aa = float(np.sum(w_eff))
    I_al = float(np.sum(w_eff * h_c[mask]))
    I_ll = float(np.sum(w_eff * h_c[mask]**2))
    det = I_aa * I_ll - I_al**2
    if det <= 1e-10:
        return acc_yint, 100.0, 0.0
    C_aa = I_ll / det
    C_ll = I_aa / det
    C_al = -I_al / det
    K_pol = min(float(np.sqrt(C_ll)), 100.0)
    rho_yl = float(np.clip(C_al / np.sqrt(C_aa * C_ll), -0.95, 0.95))
    return acc_yint, K_pol, rho_yl


class FireballCalculator:
    """
    Fast vectorized 2+1D fireball integrator yielding exact component-decomposed
    d^2N / (dM dpT dy) and polarization lambda_theta^{HX or CS}(M, pT) for:
      - QGP H0 (Ghisoiu-Laine NLO+LPM, or nlo/wexp/born variants)
      - QGP delta_H1* (lattice-constrained broad rho/omega-like above T_ch)
      - In-medium hadronic (Rapp-Wambach rho+omega+phi+4pi below T_sw)
      - Freeze-out vacuum rho (Cooper-Frye-like emission at T_fo)
    """

    def __init__(self, cfg: FireballConfig, qgp: LaineQGPModel, twin: ConstrainedRhoTwin,
                 n_tau: int = 36, n_r: int = 10, n_phi: int = 10, n_eta: int = 12,
                 tau0_scale: float = 1.0):
        self.cfg = cfg
        self.qgp = qgp
        self.twin = twin
        self.n_tau = n_tau
        self.n_r = n_r
        self.n_phi = n_phi
        self.n_eta = n_eta
        self.traj = build_fireball_trajectory(cfg, n_tau=n_tau, tau0_scale=tau0_scale)

        # Quadrature grids for (r/R, phi_r, eta_s)
        ur, wr = np.polynomial.legendre.leggauss(n_r)
        self.x_r = 0.5 * (ur + 1.0)             # in [0, 1]
        self.w_r = 0.5 * wr * (2.0 * self.x_r)  # integral 2 x dx = 1
        # Periodic midpoint rule on [0, pi] (exponentially convergent for even smooth f(cos phi_r)!)
        self.phi_r = (np.arange(n_phi) + 0.5) * (np.pi / n_phi)
        self.w_phi = np.full(n_phi, 1.0 / n_phi)  # normalized so sum = 1.0
        # Stretched Gauss-Legendre on [0, eta_s_max] concentrating resolution at eta_s=0
        # (thermal factor exp(-mT cosh(eta_s)/T) has width ~0.25 at freeze-out T=110 MeV!)
        # Note: symmetric in eta_s -> -eta_s at y=0, so integrate [0, eta_s_max] * 2.0!
        ue, we = np.polynomial.legendre.leggauss(n_eta)
        s = 0.5 * (ue + 1.0)        # in [0, 1]
        ds = 0.5 * we
        # Smooth map eta(s) = eta_s_max * (0.15*s + 0.85*s^2.5)
        self.eta_s = cfg.eta_s_max * (0.15 * s + 0.85 * s**2.5)
        deta_ds = cfg.eta_s_max * (0.15 + 0.85 * 2.5 * s**1.5)
        self.w_eta = 2.0 * ds * deta_ds  # factor 2.0 for [-eta_s_max, +eta_s_max] symmetry at y=0!

        # Precompute 3D broadcast arrays for (r, phi_r, eta_s)
        self.PHI, self.ETA = np.meshgrid(self.phi_r, self.eta_s, indexing="ij")
        self.W_PE = np.outer(self.w_phi, self.w_eta)  # (n_phi, n_eta)
        # Fully flattened (n_tau, n_r, n_phi, n_eta) cell arrays for fast 1-shot vectorization!
        T4 = np.broadcast_to(self.traj["T"][:, None, None, None], (n_tau, n_r, n_phi, n_eta))
        tau4 = np.broadcast_to(self.traj["tau"][:, None, None, None], (n_tau, n_r, n_phi, n_eta))
        dt4 = np.broadcast_to(self.traj["dtau"][:, None, None, None], (n_tau, n_r, n_phi, n_eta))
        R4 = np.broadcast_to(self.traj["R"][:, None, None, None], (n_tau, n_r, n_phi, n_eta))
        bs4 = np.broadcast_to(self.traj["beta_s"][:, None, None, None], (n_tau, n_r, n_phi, n_eta))
        xr4 = np.broadcast_to(self.x_r[None, :, None, None], (n_tau, n_r, n_phi, n_eta))
        wr4 = np.broadcast_to(self.w_r[None, :, None, None], (n_tau, n_r, n_phi, n_eta))
        self._T_f = T4.ravel()
        self._br_f = (bs4 * xr4).ravel()
        self._phi_f = np.broadcast_to(self.PHI[None, None, :, :], (n_tau, n_r, n_phi, n_eta)).ravel()
        self._eta_f = np.broadcast_to(self.ETA[None, None, :, :], (n_tau, n_r, n_phi, n_eta)).ravel()
        self._w_cell_f = (dt4 * tau4 * np.pi * R4**2 * wr4 * np.broadcast_to(self.W_PE[None, None, :, :], (n_tau, n_r, n_phi, n_eta))).ravel()
        self._it_f = np.broadcast_to(np.arange(n_tau)[:, None, None, None], (n_tau, n_r, n_phi, n_eta)).ravel()
        # Precompute freeze-out shell at exact T_fo (NOT T[-1] midpoint, which shifts with n_tau!)
        # Note: use exact T_fo = cfg.T_fo and exact tau_fo, R(tau_fo), beta_s(tau_fo)!
        tau_fo = float(self.traj["tau_fo"])
        R_fo = float(cfg.R0 + 0.5 * cfg.a_perp * (tau_fo - self.traj["tau0"])**2)
        bs_fo = float(min(cfg.a_perp * (tau_fo - self.traj["tau0"]), cfg.v_surf_cap))
        self._T_fo_exact = float(cfg.T_fo)
        self._br_fo = (bs_fo * self.x_r[:, None, None] * np.ones((1, n_phi, n_eta))).ravel()
        self._phi_fo = np.broadcast_to(self.PHI[None, :, :], (n_r, n_phi, n_eta)).ravel()
        self._eta_fo = np.broadcast_to(self.ETA[None, :, :], (n_r, n_phi, n_eta)).ravel()
        self._w_fo = (1.0 * tau_fo * np.pi * R_fo**2
                      * self.w_r[:, None, None] * self.W_PE[None, :, :]).ravel()

    def compute_point_components(self, M: float, pT: float, y: float = 0.0,
                                 T_sw: float = 0.160,
                                 qgp_variant: str = "full",
                                 c_L: float = 1.0,
                                 had_gam_scale: float = 1.0,
                                 include_H1: bool = False,
                                 m_star: float = 0.775, Gamma: float = 0.35,
                                 A_rho_frac: float = 0.5,
                                 T_max: float = 0.465,
                                 env_mode: str = "smooth",
                                 pol_mode: str = "isotropic_vec",
                                 frame: str = "HX",
                                 include_omega: bool = True,
                                 reg_smooth: float = 1e-4) -> dict:
        """
        Compute d^2N / (dM dpT dy) [GeV^-2] and yield-weighted lambda_theta
        separately for QGP H0, delta(H1-H0), hadronic, and freeze-out vacuum rho!

        Jacobian check (Eq. 9 of Seck et al. 2024):
          d^4q = M dM pT dpT dy dphi_p; integrating over phi_p gives factor 2*pi:
          dN / (dM dpT dy) = 2 pi M pT * int d^4x * dN / (d^4x d^4q).
        Cell volume element: d^4x = dtau * tau * (pi R^2) * (2 r/R d(r/R)) * d(eta_s).
        Polarization averaging follows Seck et al. (2024) Eqs. (7)-(8) with exact
        1 / (3 + lam_cell) weight!
        """
        pref_kin = 2.0 * np.pi * M * pT * self.cfg.norm_cal
        if abs(y) > 1e-12:
            raise ValueError("Stretched even eta_s quadrature requires y=0.0")
        rot_fn = hx_rotation_cos2_vec if frame == "HX" else cs_rotation_cos2_vec

        # Fully vectorized single-pass evaluation over all (tau, r, phi_r, eta_s) cells!
        T_all = self._T_f
        q0_all, k_all, c2_all = rot_fn(pT, y, M, self._br_f, self._phi_f, self._eta_f)
        wt_all = self._w_cell_f * pref_kin
        M_vec_full = np.full(len(T_all), M)

        is_qgp = T_all >= T_sw
        is_had = ~is_qgp

        # QGP H0 (and H1*)
        y_q0 = l_q0 = w_q0 = 0.0
        y_q1 = l_q1 = w_q1 = 0.0
        if np.any(is_qgp):
            Tq = T_all[is_qgp]; kq = k_all[is_qgp]; c2q = c2_all[is_qgp]; wtq = wt_all[is_qgp]
            Mq = M_vec_full[is_qgp]
            rate0 = self.qgp.rate_ee(Mq, kq, Tq, variant=qgp_variant)
            lam0_p = self.qgp.lambda_HXprime(Mq, kq, Tq, variant=qgp_variant, c_L=c_L)
            lam0 = rotate_lambda_theta(lam0_p, c2q)
            y_q0 = float(np.sum(wtq * rate0))
            w0_s = wtq * rate0 / (3.0 + lam0)
            w_q0 = float(np.sum(w0_s))
            l_q0 = float(np.sum(w0_s * lam0) / w_q0) if w_q0 > 0 else 0.0

            if include_H1:
                rate1 = rate0.copy()
                r_pk_all = np.zeros_like(rate0)
                itq = self._it_f[is_qgp]
                Ts_arr = self.traj["T"]
                # Loop only over distinct QGP tau-slices (~15 slices max) to query cached twin
                for it in np.unique(itq):
                    T_s = float(Ts_arr[it])
                    f_cs = float(chiral_spin_envelope(T_s, T_ch=0.155, T_max=T_max, mode=env_mode))
                    if f_cs <= 1e-4:
                        continue
                    sel = (itq == it)
                    ks = kq[sel]
                    drho = self.twin.eval_delta_rho_k(
                        M, ks, T_s, m_star=m_star, Gamma=Gamma, A_rho_frac=A_rho_frac,
                        include_omega=include_omega, reg_smooth=reg_smooth
                    )
                    drate = f_cs * rho_V_to_rate(drho, np.full_like(ks, M), ks, np.full_like(ks, T_s))
                    rate1[sel] = np.maximum(rate0[sel] + drate, 0.0)
                    sol = self.twin.solve(T_s, m_star, Gamma, A_rho_frac, include_omega=include_omega, reg_smooth=reg_smooth)
                    pk0 = float(np.interp(M, sol["w"], sol["peak_GeV2"], left=0.0, right=0.0))
                    r_pk_all[sel] = f_cs * rho_V_to_rate(np.full_like(ks, pk0), np.full_like(ks, M), ks, np.full_like(ks, T_s))
                r_bg = np.maximum(rate1 - r_pk_all, 0.0)
                lam_pk_p = rho_like_lambda_HXprime(Mq, kq, Tq, m_star=m_star, pol_mode=pol_mode)
                rT1 = r_bg * (1.0 + lam0_p) / (3.0 + lam0_p) + r_pk_all * (1.0 + lam_pk_p) / (3.0 + lam_pk_p)
                rL1 = r_bg * (1.0 - lam0_p) / (3.0 + lam0_p) + r_pk_all * (1.0 - lam_pk_p) / (3.0 + lam_pk_p)
                lam1_p = (rT1 - rL1) / np.maximum(rT1 + rL1, 1e-300)
                lam1 = rotate_lambda_theta(lam1_p, c2q)
                y_q1 = float(np.sum(wtq * rate1))
                w1_s = wtq * rate1 / (3.0 + lam1)
                w_q1 = float(np.sum(w1_s))
                l_q1 = float(np.sum(w1_s * lam1) / w_q1) if w_q1 > 0 else 0.0
            else:
                y_q1, l_q1, w_q1 = y_q0, l_q0, w_q0

        # Hadronic phase
        y_h = l_h = w_h = 0.0
        if np.any(is_had):
            Th = T_all[is_had]; kh = k_all[is_had]; c2h = c2_all[is_had]; wth = wt_all[is_had]
            Mh = M_vec_full[is_had]
            rho_h = hadronic_rho_V(Mh, kh, Th, muB=self.cfg.muB, gam_scale=had_gam_scale, include_4pi=True)
            rate_h = rho_V_to_rate(rho_h, Mh, kh, Th)
            lam_h_p = hadronic_lambda_HXprime(Mh, kh, Th, muB=self.cfg.muB)
            lam_h = rotate_lambda_theta(lam_h_p, c2h)
            y_h = float(np.sum(wth * rate_h))
            wh_s = wth * rate_h / (3.0 + lam_h)
            w_h = float(np.sum(wh_s))
            l_h = float(np.sum(wh_s * lam_h) / w_h) if w_h > 0 else 0.0

        # Freeze-out vacuum rho shell (evaluated at exact T_fo, tau_fo — independent of n_tau!)
        T_fo = self._T_fo_exact
        _, kf, _ = rot_fn(pT, y, M, self._br_fo, self._phi_fo, self._eta_fo)
        wtf = self._w_fo * pref_kin
        Mf = np.full(len(kf), M)
        rho_f = hadronic_rho_V(Mf, kf, np.full_like(kf, T_fo), muB=self.cfg.muB, vacuum_fo=True)
        rate_f = rho_V_to_rate(rho_f, Mf, kf, np.full_like(kf, T_fo))
        y_f = float(np.sum(wtf * rate_f))
        w_f = y_f / 3.0
        l_f = 0.0

        return {
            "y_q0": y_q0, "lam_q0": l_q0, "w_q0": w_q0,
            "y_q1": y_q1, "lam_q1": l_q1, "w_q1": w_q1,
            "y_had": y_h, "lam_had": l_h, "w_had": w_h,
            "y_fo": y_f, "lam_fo": l_f, "w_fo": w_f,
        }

    def compute_grid(self, Ms: np.ndarray, pTs: np.ndarray, **kwargs) -> dict:
        """Compute 2D (nM, npT) maps of component yields and polarizations."""
        nM, npT = len(Ms), len(pTs)
        keys = ["y_q0", "lam_q0", "w_q0", "y_q1", "lam_q1", "w_q1", "y_had", "lam_had", "w_had", "y_fo", "lam_fo", "w_fo"]
        out = {k: np.zeros((nM, npT)) for k in keys}
        for i, M in enumerate(Ms):
            for j, pT in enumerate(pTs):
                r = self.compute_point_components(float(M), float(pT), **kwargs)
                for k in keys:
                    out[k][i, j] = r[k]
        out["Ms"] = np.asarray(Ms, float)
        out["pTs"] = np.asarray(pTs, float)
        return out


def verify_euler_rotation_mc(n_mc: int = 200000, seed: int = 42) -> float:
    """
    Independent verification of hx_rotation_cos2 + rotate_lambda_theta against
    direct Monte Carlo 3D Lorentz boosting of e+e- decay angles!
    """
    rng = np.random.default_rng(seed)
    M, pT, y = 0.75, 1.4, 0.3
    beta_r, phi_r, eta_s = 0.55, 0.9, 0.7
    lam_p = 0.65

    q0, k, cos2_z = hx_rotation_cos2(pT, y, M, beta_r, phi_r, eta_s)
    lam_analytic = float(rotate_lambda_theta(np.array([lam_p]), np.array([cos2_z]))[0])

    # Build p^mu and u^mu in CM frame
    mT = np.sqrt(M**2 + pT**2)
    p = np.array([mT * np.cosh(y), pT, 0.0, mT * np.sinh(y)])
    gr = 1.0 / np.sqrt(1.0 - beta_r**2)
    u = np.array([gr * np.cosh(eta_s), gr * beta_r * np.cos(phi_r), gr * beta_r * np.sin(phi_r), gr * np.sinh(eta_s)])

    # Lorentz boost matrix from CM to photon rest frame
    def boost_to_rest(v4, p_frame):
        # boost vector beta = p_vec / E; transform v4 into rest frame of p_frame
        E = p_frame[0]; pv = p_frame[1:]; g = E / np.sqrt(E**2 - np.dot(pv, pv))
        bv = pv / E
        bdot = np.dot(v4[1:], bv)
        t_new = g * (v4[0] - bdot)
        x_new = v4[1:] + ((g - 1.0) * bdot / np.dot(bv, bv) - g * v4[0]) * bv
        return np.concatenate([[t_new], x_new])

    u_prf = boost_to_rest(u, p)
    z_hxp = -u_prf[1:] / np.linalg.norm(u_prf[1:])  # HX' axis in PRF
    z_hx = p[1:] / np.linalg.norm(p[1:])            # HX axis in PRF

    # Orthonormal basis around z_hxp
    tmp = np.array([1.0, 0.0, 0.0]) if abs(z_hxp[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x_hxp = np.cross(tmp, z_hxp); x_hxp /= np.linalg.norm(x_hxp)
    y_hxp = np.cross(z_hxp, x_hxp)

    # Sample cos(theta') from 1 + lam_p * cos^2(theta') via rejection sampling
    ct_all = rng.uniform(-1.0, 1.0, n_mc)
    wt = 1.0 + lam_p * ct_all**2
    phi = rng.uniform(0.0, 2.0 * np.pi, n_mc)
    st = np.sqrt(1.0 - ct_all**2)
    dirs = (st * np.cos(phi))[:, None] * x_hxp[None, :] + (st * np.sin(phi))[:, None] * y_hxp[None, :] + ct_all[:, None] * z_hxp[None, :]
    ct_hx = dirs @ z_hx
    # Moment estimator: <cos^2 theta> = (1/3 + lam/5) / (1 + lam/3) => lam = (15 <c^2> - 5) / (3 - 5 <c^2>)
    mc2 = float(np.sum(wt * ct_hx**2) / np.sum(wt))
    lam_mc = (15.0 * mc2 - 5.0) / (3.0 - 5.0 * mc2)
    return abs(lam_analytic - lam_mc), lam_analytic, lam_mc


if __name__ == "__main__":
    err, la, lm = verify_euler_rotation_mc()
    print(f"Euler-rotation MC check: analytic={la:+.5f}, MC={lm:+.5f}, |diff|={err:.5f}")
    qgp = LaineQGPModel()
    twin = ConstrainedRhoTwin(qgp)
    fb = FireballCalculator(FIREBALL_ALICE_502, qgp, twin, n_tau=24, n_r=6, n_phi=6, n_eta=8)
    print(f"ALICE 5.02 TeV fireball: T0={fb.traj['T0']*1000:.1f} MeV, tau_fo={fb.traj['tau_fo']:.2f} fm/c")
    for M, pT in [(0.3, 1.0), (0.775, 1.0), (0.775, 2.0), (1.3, 1.0)]:
        r = fb.compute_point_components(M, pT, include_H1=True, A_rho_frac=0.5, Gamma=0.35)
        print(f"M={M:.3f} pT={pT:.1f}: q0={r['y_q0']:.3e}(lam={r['lam_q0']:+.3f}) q1={r['y_q1']:.3e}(lam={r['lam_q1']:+.3f}) had={r['y_had']:.3e}(lam={r['lam_had']:+.3f}) fo={r['y_fo']:.3e}")
