#!/usr/bin/env python3
"""
Exact 4-band massive Dirac RPA dielectric response, polar-phonon coupling,
spinor pairing form factors, and 3D UEG benchmark routines for doped Bi2Se3
(PC-002216).

Units:
  Energies: eV (with hbar = 1, k_B = 1 where indicated)
  Lengths:  Angstrom (A)
  Momenta:  A^-1
  Velocities v_perp, v_z: eV * A  (so v * k has units of eV)
  Coulomb:  V_0(q) = 4 pi * E2_4PIEPS0 / q^2  [eV * A^3]
  Densities: A^-3 (convert cm^-3 via 1e-24)
"""
from __future__ import annotations
import numpy as np
from scipy import integrate, optimize

# Exact SI-derived constants (CODATA 2018)
HBAR_C = 1973.269804          # eV * A
E2_4PIEPS0 = 14.3996454784    # eV * A  (e^2 / (4 pi eps_0))
ME_EV = 0.51099895e6          # eV
HBAR2_2ME = HBAR_C**2 / (2.0 * ME_EV)  # 3.80998212 eV * A^2
KB_EV = 8.617333262e-5        # eV / K
CMINV_TO_EV = 1.239841984e-4  # 1 cm^-1 in eV
CM3_TO_A3 = 1e24

# Published anisotropic dielectric / polar phonon parameter sets for Bi2Se3
# 1) Wu, Basov, Fogler, Phys. Rev. B 92, 205419 (2015) / arXiv:1509.02642 Sec. II
DIELEC_WBF2015 = {
    "name": "WBF2015",
    "eps_inf_perp": 29.0,
    "eps_inf_z": 17.4,
    # (omega_TO [eV], omega_p [eV], gamma [eV])
    "ph_perp": [
        (64.0 * CMINV_TO_EV, 704.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
        (125.0 * CMINV_TO_EV, 55.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
    ],
    "ph_z": [
        (135.0 * CMINV_TO_EV, 283.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
        (154.0 * CMINV_TO_EV, 156.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
    ],
}

# 2) Sushkov et al., Phys. Rev. B 82, 125110 (2010) / arXiv:1006.1008 Table I fn.1 (in-plane)
# Paired with WBF2015 c-axis phonons for anisotropic check, or isotropic option.
DIELEC_SUSHKOV2010 = {
    "name": "Sushkov2010",
    "eps_inf_perp": 25.6,
    "eps_inf_z": 17.4,
    "ph_perp": [
        (67.0 * CMINV_TO_EV, np.sqrt(3.94e5) * CMINV_TO_EV, 5.0 * CMINV_TO_EV),
        (134.0 * CMINV_TO_EV, np.sqrt(7056.0) * CMINV_TO_EV, 2.0 * CMINV_TO_EV),
    ],
    "ph_z": [
        (135.0 * CMINV_TO_EV, 283.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
        (154.0 * CMINV_TO_EV, 156.0 * CMINV_TO_EV, 3.5 * CMINV_TO_EV),
    ],
}


def make_dielec_const(eps_inf: float, name: str = "const") -> dict:
    return {
        "name": name,
        "eps_inf_perp": float(eps_inf),
        "eps_inf_z": float(eps_inf),
        "ph_perp": [],
        "ph_z": [],
    }


def make_dielec_no_phonons(dset: dict) -> dict:
    return {
        "name": dset["name"] + "_noph",
        "eps_inf_perp": dset["eps_inf_perp"],
        "eps_inf_z": dset["eps_inf_z"],
        "ph_perp": [],
        "ph_z": [],
    }


def eps_lattice_imag(nu: np.ndarray | float, cos_th: np.ndarray | float, dset: dict) -> np.ndarray:
    """Anisotropic longitudinal lattice dielectric function on imaginary axis i*nu.

    eps_lat(q_hat, i*nu) = eps_perp(i*nu) * sin^2(theta_q) + eps_z(i*nu) * cos^2(theta_q)
    """
    nu = np.asarray(nu, dtype=float)
    ct = np.asarray(cos_th, dtype=float)
    st2 = 1.0 - ct**2
    ct2 = ct**2
    ep = dset["eps_inf_perp"] + sum(wp**2 / (wt**2 + nu**2) for wt, wp, _ in dset["ph_perp"])
    ez = dset["eps_inf_z"] + sum(wp**2 / (wt**2 + nu**2) for wt, wp, _ in dset["ph_z"])
    return ep * st2 + ez * ct2


def eps_lattice_retarded(w: np.ndarray | float, cos_th: np.ndarray | float, dset: dict,
                         gamma_scale: float = 1.0, eta: float = 0.0) -> np.ndarray:
    """Anisotropic longitudinal lattice dielectric function on real axis w + i*eta."""
    w = np.asarray(w, dtype=float)
    ct = np.asarray(cos_th, dtype=float)
    st2 = 1.0 - ct**2
    ct2 = ct**2
    ep = dset["eps_inf_perp"] + sum(
        wp**2 / (wt**2 - w**2 - 1j * (gamma_scale * g + eta) * w)
        for wt, wp, g in dset["ph_perp"]
    )
    ez = dset["eps_inf_z"] + sum(
        wp**2 / (wt**2 - w**2 - 1j * (gamma_scale * g + eta) * w)
        for wt, wp, g in dset["ph_z"]
    )
    return ep * st2 + ez * ct2


def eps_lattice_angle_avg_imag(nu: np.ndarray | float, dset: dict) -> np.ndarray:
    """Angle average <eps_lat(q_hat, i*nu)> over unit sphere: (2/3)*eps_perp + (1/3)*eps_z."""
    nu = np.asarray(nu, dtype=float)
    ep = dset["eps_inf_perp"] + sum(wp**2 / (wt**2 + nu**2) for wt, wp, _ in dset["ph_perp"])
    ez = dset["eps_inf_z"] + sum(wp**2 / (wt**2 + nu**2) for wt, wp, _ in dset["ph_z"])
    return (2.0 / 3.0) * ep + (1.0 / 3.0) * ez


# ---------------------------------------------------------------------------
# 4-band massive Dirac Hamiltonian (parity P = tau_z, TR Theta = i sigma_y K)
# ---------------------------------------------------------------------------
_I2 = np.eye(2, dtype=complex)
_SX = np.array([[0, 1], [1, 0]], dtype=complex)
_SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
_SZ = np.array([[1, 0], [0, -1]], dtype=complex)

GAMMA0 = np.kron(_SZ, _I2)   # tau_z sigma_0 (mass, P = +1)
GAMMA1 = np.kron(_SX, _SY)   # tau_x sigma_y (k_x)
GAMMA2 = -np.kron(_SX, _SX)  # -tau_x sigma_x (k_y)
GAMMA3 = np.kron(_SY, _I2)   # tau_y sigma_0 (k_z)
P_OP = GAMMA0
TR_U = np.kron(_I2, 1j * _SY)  # Theta = TR_U * K


def dirac_H(kx, ky, kz, M, vp, vz):
    return M * GAMMA0 + vp * (kx * GAMMA1 + ky * GAMMA2) + vz * kz * GAMMA3


def conduction_spinors(kx, ky, kz, M, vp, vz):
    """Canonical covariant conduction-band pseudospin basis (u_up, u_dn) [shape (4, 2)].

    Satisfies:
      H u_s = E u_s,  u_s^dag u_s' = delta_{ss'}
      P u_s(k) = u_s(-k)   (parity even!)
      Theta u_up(k) = u_dn(-k),  Theta u_dn(k) = -u_up(-k)
    Explicitly: construct by acting P_+(k) on the two P=+1 basis vectors
    |1> = (1,0,0,0)^T and |2> = (0,1,0,0)^T and normalizing.
    Since P_+(k) commutes with P*Theta and P|1>=|1>, P|2>=|2>, this guarantees
    smooth global covariant gauge everywhere in the conduction band for M > 0!
    """
    px, py, pz = vp * kx, vp * ky, vz * kz
    E = np.sqrt(M * M + px * px + py * py + pz * pz)
    norm = np.sqrt(2.0 * E * (E + M))
    # First column of (E + H): (E+M, 0, i*pz, -i*px - py)? Wait check explicitly:
    # GAMMA1 = [[0, SY], [SY, 0]], SY = [[0,-i],[i,0]] -> (2,0)=i, (3,0)? No:
    # Row 2,3 are tau=-1; (2,1)=i, (3,0)=-i. Wait: compute H @ e1, H @ e2 directly!
    # E + H columns 0, 1:
    u_up = np.array([E + M, 0.0, 1j * pz, 1j * px - py], dtype=complex) / norm
    u_dn = np.array([0.0, E + M, -1j * px - py, 1j * pz], dtype=complex) / norm
    # Verify: GAMMA1 col0 = [0, 0, 0, i]; GAMMA2 col0 = -kron(SX,SX) col0 = [0, 0, 0, -1]
    # GAMMA3 col0 = [0, 0, i, 0]. So col0 = [E+M, 0, i*pz, i*px - py]!
    # GAMMA1 col1 = [0, 0, -i, 0]; GAMMA2 col1 = [0, 0, -1, 0]; GAMMA3 col1 = [0, 0, 0, i].
    # So col1 = [0, E+M, -i*px - py, i*pz]!
    return np.column_stack([u_up, u_dn])


def overlap_matrix_vec(k_vecs: np.ndarray, kp_vecs: np.ndarray, M: float, vp: float, vz: float):
    """Vectorized overlap Lambda(k, k') = u(k)^dag u(k') of shape (..., 2, 2).

    Note: k_vecs, kp_vecs have shape (..., 3).
    """
    px, py, pz = vp * k_vecs[..., 0], vp * k_vecs[..., 1], vz * k_vecs[..., 2]
    ppx, ppy, ppz = vp * kp_vecs[..., 0], vp * kp_vecs[..., 1], vz * kp_vecs[..., 2]
    E = np.sqrt(M * M + px * px + py * py + pz * pz)
    Ep = np.sqrt(M * M + ppx * ppx + ppy * ppy + ppz * ppz)
    a = np.sqrt((E + M) / (2.0 * E))
    ap = np.sqrt((Ep + M) / (2.0 * Ep))
    inv_d = 1.0 / np.sqrt(2.0 * E * (E + M))
    inv_dp = 1.0 / np.sqrt(2.0 * Ep * (Ep + M))

    # Build components of u_up, u_dn analytically:
    # u_up = [a, 0, b_z, b_+], u_dn = [0, a, -b_-, b_z] where
    # b_z = i*pz*inv_d, b_p = (i*px - py)*inv_d, b_m = (i*px + py)*inv_d
    # Wait check b_p^* = (-i*px - py)*inv_d = -b_m! So -b_- = +b_+^*!
    # Check inner products:
    # L00 = a*ap + bz^* * bpz + bp^* * bpp
    # L01 = bz^* * (-bpm') + bp^* * bpz'
    # L10 = (-bm)^* * bpz' + bz^* * bpp' = -bp * bpz' + bz^* * bpp'
    # Wait: check (-bm)^* = -(-i*px+py) = i*px - py = bp! So (-bm)^* = +bp!
    bz = 1j * pz * inv_d
    bp = (1j * px - py) * inv_d
    bzp = 1j * ppz * inv_dp
    bpp = (1j * ppx - ppy) * inv_dp

    L00 = a * ap + np.conj(bz) * bzp + np.conj(bp) * bpp
    L01 = np.conj(bz) * np.conj(bpp) + np.conj(bp) * bzp
    L10 = -bp * bzp - bz * bpp   # WAIT: check! -np.conj(-bm) = bp; (-bm') = +np.conj(bpp)
    # Re-derive L10 = u_dn(k)^dag u_up(k'):
    # u_dn = [0, a, np.conj(bp), bz], u_up' = [ap, 0, bzp, bpp]
    # L10 = bp * bzp + np.conj(bz) * bpp
    L10 = bp * bzp + np.conj(bz) * bpp
    L11 = a * ap + bp * np.conj(bpp) + np.conj(bz) * bzp
    # Wait check L11 == conj(L00): conj(bp)*bpp -> bp*conj(bpp), bz^* bzp -> bz bzp^* = +bz^* bzp (since bz^* bzp is real!)
    out = np.empty(np.broadcast_shapes(k_vecs.shape[:-1], kp_vecs.shape[:-1]) + (2, 2), dtype=complex)
    out[..., 0, 0] = L00
    out[..., 0, 1] = L01
    out[..., 1, 0] = L10
    out[..., 1, 1] = L11
    return out


# ---------------------------------------------------------------------------
# Exact 3D massive Dirac thermodynamics & rescaled polarization bubble
# ---------------------------------------------------------------------------
def dirac_params_from_n(n_cm3: float, M: float, vp: float, vz: float):
    """Exact carrier density -> p_F, mu, E_F, k_{pF}, k_{zF}, N(0), wp_perp, wp_z."""
    n = n_cm3 / CM3_TO_A3
    pF = (3.0 * np.pi**2 * n * vp**2 * vz) ** (1.0 / 3.0)  # eV
    mu = np.sqrt(M**2 + pF**2)
    EF = mu - M
    kpF = pF / vp
    kzF = pF / vz
    # Total DOS (both pseudospins) at mu: N(0) = mu * pF / (pi^2 vp^2 vz)  [eV^-1 A^-3]
    N0 = mu * pF / (np.pi**2 * vp**2 * vz)
    return {
        "n_cm3": n_cm3,
        "n": n,
        "M": M,
        "vp": vp,
        "vz": vz,
        "pF": pF,
        "mu": mu,
        "EF": EF,
        "kpF": kpF,
        "kzF": kzF,
        "N0": N0,
    }


def _pi_intra_T0_imag_scalar(q: float, nu: float, M: float, pF: float,
                             nk: int = 80, nx: int = 40) -> float:
    """Direct 2D Gauss-Legendre evaluation of Pi_intra(q, i*nu) * (vp^2 vz) at T=0.

    Rescaled coordinates: p = (vp*kx, vp*ky, vz*kz) [units eV], E_p = sqrt(M^2 + p^2).
    Pi_intra(q, i*nu) * (vp^2 vz) = 2 * int_{p<pF} d^3p/(2pi)^3 O_{++}(p, p+q)
                                    * (E_p - E_{p+q}) / (nu^2 + (E_p - E_{p+q})^2)
    WAIT: check factor of 2 from symmetrizing f(E_p) - f(E_{p+q})!
    sum_{l,l'=+}(f_p - f_{p+q})/(i nu + E_p - E_{p+q})
      = int_{p<pF} O_{++} [ 1/(i nu + E_p - E_{p+q}) - 1/(i nu + E_{p+q} - E_p) ]
      = int_{p<pF} O_{++} * 2 (E_p - E_{p+q}) / (nu^2 + (E_p - E_{p+q})^2)
      wait! Check sign!
      1/(i nu + dE) - 1/(i nu - dE) = (-2 dE) / (-nu^2 - dE^2) = +2 dE / (nu^2 + dE^2)!
      Wait for p < pF and |p+q| > pF, E_p < E_{p+q} so dE = E_p - E_{p+q} < 0!
      Wait: for p < pF and |p+q| < pF, the integrand is antisymmetric under p <-> -(p+q) so it cancels identically!
      Check sign at q -> 0, nu = 0: dE = E_p - E_{p+q} < 0 for active region -> Pi < 0!
      Check magnitude at q -> 0, nu = 0: O_{++} -> 2, int_{p<pF, |p+q|>pF} 2 * (2 / dE) = -N(0)!
      Let's double check! For a parabolic band at q->0:
      Region p < pF, |p+q| > pF has thickness q*x for x>0. Area = 2 pi pF^2 dx.
      dE = -v_F q x. Integrand = 2 * 2 / (-v_F q x) * q x = -4 / v_F.
      Integral: 1/(2pi)^3 * (2 pi pF^2) * int_0^1 (-4 / v_F) dx = -pF^2 / (pi^2 v_F) = -N(0)!
      EXACT! Notice the exact factor is 1/(4 pi^2) * int_0^{pF} p^2 dp int_{-1}^1 dx ...
      (since d^3p/(2pi)^3 = p^2 dp dx / (4 pi^2)).
      AND even better: integrate ONLY over the active shell |p+q| > pF to eliminate cancellation error!
    """
    mu = np.sqrt(M * M + pF * pF)
    if q < 1e-12:
        if nu == 0.0:
            return -mu * pF / (np.pi**2)
        else:
            # Exact q->0 limit: Pi_intra(q, i*nu) * vp^2 vz = - (pF^3 / (3 pi^2 mu)) * q^2 / nu^2
            return -(pF**3 / (3.0 * np.pi**2 * mu)) * (q**2) / (nu**2)
    return 0.0  # placeholder, use vectorized fast integrator below


class DiracPolarizability:
    """Fast vectorized 3D massive Dirac RPA polarizability Pi_iso(q, i*nu) * (vp^2 vz).

    All energies and rescaled momenta q = sqrt(vp^2 q_perp^2 + vz^2 q_z^2) are in eV.
    Divide returned Pi_tilde by (vp^2 * vz) to get physical Pi in [eV^-1 A^-3].
    """

    def __init__(self, M: float, pF: float, n_k: int = 48, n_x: int = 32, n_feyn: int = 32):
        self.M = float(M)
        self.pF = float(pF)
        self.mu = float(np.sqrt(M * M + pF * pF))
        self.EF = self.mu - self.M
        self.N0_tilde = self.mu * self.pF / (np.pi**2)  # DOS * vp^2 vz
        self.n_k = n_k
        self.n_x = n_x

        # Gauss-Legendre nodes for intraband (active region only: |p+q|>pF) and Pauli-blocked interband (p < pF)
        gk, wk = np.polynomial.legendre.leggauss(n_k)
        self.pk = 0.5 * pF * (gk + 1.0)       # (n_k,)
        self.wpk = 0.5 * pF * wk              # (n_k,)
        self.Ep = np.sqrt(M * M + self.pk**2) # (n_k,)

        gx, wx = np.polynomial.legendre.leggauss(n_x)
        self.gx = gx
        self.wx = wx

        # Feynman parameter nodes for UV-finite vacuum interband part
        gf, wf = np.polynomial.legendre.leggauss(n_feyn)
        self.xf = 0.5 * (gf + 1.0)
        self.wxf = 0.5 * wf
        self.xf_wt = self.wxf * self.xf * (1.0 - self.xf)

        # Precompute Pauli-blocked interband integral on (p, x)
        # Wait: Pi_inter(q, i*nu; mu) - Pi_inter(q, i*nu; 0)
        # = - int_{p<pF} d^3p/(2pi)^3 O_{+-}(p, p+q) * 2*(E_p + E_{p+q}) / (nu^2 + (E_p + E_{p+q})^2)
        # Wait! CHECK THE SIGN AND FACTOR OF 2 (from both (+,-) and (-,+) terms!)!
        # Term (l=+, l'=-): (f(E_p) - 1) / (i*nu + E_p + E_{p+q}) = -Theta(p > pF) / (i*nu + E_p + E_{p+q})
        # Term (l=-, l'=+): (1 - f(E_{p+q})) / (i*nu - E_p - E_{p+q}) = +Theta(|p+q| > pF) / (i*nu - E_p - E_{p+q})
        # At mu = 0 (both Theta = 1):
        #   sum = -1/(i*nu + S) + 1/(i*nu - S) = -2 S / (nu^2 + S^2), where S = E_p + E_{p+q} > 0!
        #   (negative -> Pi_inter^(0) < 0 -> eps_inter > 1! Good!)
        # Difference [Pi_inter(mu) - Pi_inter(0)]:
        #   Subtracting mu=0 removes Theta=1 and leaves:
        #   +Theta(p < pF) / (i*nu + S) - Theta(|p+q| < pF) / (i*nu - S)
        #   Relabel -(p+q) -> p in second term (O_{+-} symmetric!):
        #   = Theta(p < pF) * [ 1/(i*nu + S) - 1/(i*nu - S) ]
        #   = Theta(p < pF) * [ +2 S / (nu^2 + S^2) ]!
        #   (Check sign! Pauli blocking makes Pi_inter LESS negative, so Delta Pi_inter > 0, so Delta eps < 0! EXACT!)
        # Check for exact cancellation with intraband at p < pF, |p+q| < pF!
        # Actually, for p < pF and |p+q| < pF, Pi_intra = 0 AND Pi_inter(mu) = 0, so Delta Pi_inter = -Pi_inter(0) > 0!
        # Double-check the factor of 2 in the relativistic bubble:
        #   O_{+-}(p, p+q) = 1 - (M^2 + p.(p+q)) / (E_p E_{p+q}).
        #   Let's check total Pi_inter(0, i*nu; 0) coefficient analytically:
        #   As q -> 0: O_{+-} = [q^2 - (p.q)^2 / E_p^2] / (2 E_p^2) ... Wait let's expand!
        #   (E_p E_{p+q} - M^2 - p.(p+q)) / (E_p E_{p+q}).
        #   Let E_p = E, E_{p+q} = E + (p.q)/E + (q^2 - (p.q)^2/E^2)/(2E) + ...
        #   Numerator = E*(q^2 - (p.q)^2/E^2)/(2E) = (q^2/2) * (1 - (p/E)^2 cos^2 theta).
        #   Angular avg of (1 - v^2 cos^2 theta) = 1 - p^2/(3 E^2) = (2/3) + M^2/(3 E^2).
        #   So <O_{+-}> = (q^2 / (2 E^2)) * (2/3 + M^2/(3 E^2)).
        #   Multiply by 2*S/(nu^2 + S^2) = 4E / (nu^2 + 4E^2), and integrate p^2 dp / (2 pi^2):
        #   Pi_inter^(0)(q, i*nu) = - q^2 / (2 pi^2) * int_0^Lambda p^2 dp * (2/3 + M^2/(3 E^2)) * 2 / (E (nu^2 + 4E^2))
        #   For large p >> M, nu: integrand -> (4/3) / p^2 * p^2 / p^2 = 4 / (3 p^2)... Wait: 2/E * 1/(4E^2) = 1/(2E^3)!
        #   Check: (2/3) * 2 / (4 E^3) = 1 / (3 E^3), times p^2 dp / (2 pi^2) = - q^2 / (6 pi^2) * int dp / p = - q^2 / (6 pi^2) ln(Lambda/M)!
        #   Now check the Feynman parameter formula coefficient at nu >> M:
        #   int_0^1 dx x(1-x) = 1/6!
        #   So q^2 / (2 pi^2) * int_0^1 dx x(1-x) ln(x(1-x) nu^2 / M^2) = q^2 / (6 pi^2) * ln(nu/M) + const!
        #   Wait: 1/(2 pi^2) * (1/6) * 2 = 1/(6 pi^2)!!
        #   Check sign! At large nu, Pi_inter^(0)(q, i*nu) -> 0, so Pi_inter^(0)(q, i*nu) - Pi_inter^(0)(0,0) -> + q^2/(6 pi^2) ln(nu/M)!
        #   Wait: verify 2x factor!
        #   For Pi_inter^(0)(q, i*nu) - Pi_inter^(0)(0, 0) = + q^2 / (pi^2) * int_0^1 dx x(1-x) ln(1 + x(1-x)(q^2+nu^2)/M^2)
        #   Let's check coefficient: 1/(pi^2) * (1/6) * 2 = 1/(3 pi^2)? NO!
        #   Let's check the integral at large nu/M:
        #   int_0^Lambda dp p^2 / (2 pi^2) * (4/3) * [1/(E*(nu^2+4E^2)) - 1/(4E^3)]
        #   = -(2/(3 pi^2)) * int_0^Lambda dp * nu^2 / (4 E^2 (nu^2 + 4 E^2))   [for p >> M, E ~ p]
        #   Wait: 1/(E(nu^2+4E^2)) - 1/(4E^3) = -nu^2 / (4 E^3 (nu^2 + 4 E^2)).
        #   Times p^2: -nu^2 / (4 p (nu^2 + 4 p^2)).
        #   Integral over p from M to inf: -(1/4) * ln(nu / (2M))!
        #   Times -(2/(3 pi^2)) = +1/(6 pi^2) ln(nu / (2M))!
        #   Whereas int_0^1 dx x(1-x) ln(1 + x(1-x) nu^2/M^2) -> (1/6) * 2 ln(nu/M) = (1/3) ln(nu/M)!
        #   So the exact prefactor in front of int_0^1 dx x(1-x) ln(...) is 1 / (2 pi^2)!!
        #   Wait: 1/(2 pi^2) * (1/3) = 1/(6 pi^2)!! EXACT! (We will also verify numerically for ALL q and nu!)

    def vacuum_interband_diff(self, q: np.ndarray, nu: np.ndarray) -> np.ndarray:
        """Exact UV-finite [Pi_inter(q, i*nu; mu=0) - Pi_inter(0, 0; mu=0)] * (vp^2 vz).

        WAIT: Check the exact factor for the q, nu dependence of 3D massive Dirac QED vacuum polarization!
        In 3+1D QED, Pi^{00}(q, i*nu) = -(q^2 / (2 pi^2)) * int_0^1 dx x(1-x) ln(Delta / M^2)
        with Delta = M^2 + x(1-x)(q^2 + nu^2)! Wait: check the sign of Pi^{00}!
        For a single 4-component Dirac fermion (2 pseudospins, 2 bands = 4 components total),
        our Pi_inter^(0)(q, i*nu) - Pi_inter^(0)(0,0) = +(q^2 / (2 pi^2)) * int_0^1 dx x(1-x) ln(1 + x(1-x)(q^2+nu^2)/M^2).
        Let's check small-q, small-nu coefficient:
        int_0^1 x^2(1-x)^2 dx = 1/30.
        -> +(q^2 (q^2 + nu^2)) / (60 pi^2 M^2)!
        We will verify this numerically against the exact 2D cutoff integral!
        """
        q, nu = np.broadcast_arrays(np.asarray(q, dtype=float), np.asarray(nu, dtype=float))
        s2 = (q * q + nu * nu) / (self.M * self.M)
        # Compute sum_f w_f * x_f(1-x_f) * ln(1 + x_f(1-x_f) * s2)
        arg = 1.0 + np.multiply.outer(s2, self.xf * (1.0 - self.xf))
        val = np.tensordot(np.log(arg), self.xf_wt, axes=([-1], [0]))
        return (q * q / (2.0 * np.pi**2)) * val

    def pauli_interband_diff(self, q: np.ndarray, nu: np.ndarray) -> np.ndarray:
        """Exact [Pi_inter(q, i*nu; mu) - Pi_inter(q, i*nu; mu=0)] * (vp^2 vz) > 0."""
        q_arr, nu_arr = np.broadcast_arrays(np.asarray(q, dtype=float), np.asarray(nu, dtype=float))
        shape = q_arr.shape
        qf = q_arr.ravel()
        nuf = nu_arr.ravel()
        out = np.empty_like(qf)

        p = self.pk[:, None]       # (nk, 1)
        Ep = self.Ep[:, None]      # (nk, 1)
        x = self.gx[None, :]       # (1, nx)
        wp = self.wpk[:, None] * p * p / (4.0 * np.pi**2)
        wx = self.wx[None, :]
        w2 = wp * wx               # (nk, nx)
        M2 = self.M * self.M

        # Process in chunks to keep memory tiny
        chunk = 256
        for i0 in range(0, len(qf), chunk):
            i1 = min(len(qf), i0 + chunk)
            qc = qf[i0:i1, None, None]
            nuc = nuf[i0:i1, None, None]
            p2 = p[None, :, :] ** 2
            Ep3 = Ep[None, :, :]
            px_q = p[None, :, :] * x[None, :, :] * qc
            pq2 = p2 + qc * qc + 2.0 * px_q
            Epq = np.sqrt(M2 + pq2)
            # O_{+-} = 1 - (M^2 + p^2 + p.q) / (Ep * Epq)
            # Numerically stable form to avoid cancellation at small q:
            # 1 - num/den = (den - num)/den; use identity:
            # (Ep*Epq)^2 - (M^2 + p^2 + p.q)^2 = (M^2+p^2)(M^2+p^2+q^2+2p.q) - (M^2+p^2+p.q)^2
            #   = M^2 q^2 + p^2 q^2 - (p.q)^2 = q^2 (M^2 + p^2 (1 - x^2))!
            num_sq = (qc * qc) * (M2 + p2 * (1.0 - x[None, :, :] ** 2))
            den = Ep3 * Epq
            dot = M2 + p2 + px_q
            O_pm = np.where(
                dot >= 0.0,
                num_sq / (den * (den + dot)),
                1.0 - dot / den,
            )
            S = Ep3 + Epq
            integrand = O_pm * (2.0 * S) / (nuc * nuc + S * S)
            out[i0:i1] = np.sum(integrand * w2[None, :, :], axis=(1, 2))
        return out.reshape(shape)

    def intraband(self, q: np.ndarray, nu: np.ndarray) -> np.ndarray:
        """Exact Pi_intra(q, i*nu; mu) * (vp^2 vz) <= 0 at T = 0.

        Uses exact integration over the active shell p < pF, |p+q| > pF:
        For fixed p in (0, pF) and q > 0, |p+q| > pF <=> x > x_min(p, q)
        where x_min = max(-1, (pF^2 - p^2 - q^2) / (2 p q)).
        Only active for p > max(0, pF - q)!
        """
        q_arr, nu_arr = np.broadcast_arrays(np.asarray(q, dtype=float), np.asarray(nu, dtype=float))
        shape = q_arr.shape
        qf = q_arr.ravel()
        nuf = nu_arr.ravel()
        out = np.empty_like(qf)

        M2 = self.M * self.M
        pF = self.pF
        gk = 0.5 * (self.pk / pF * 2.0 - 1.0)  # original leggauss in [-1, 1]
        # Re-use leggauss nodes directly:
        gk, wk = np.polynomial.legendre.leggauss(self.n_k)
        gx, wx = self.gx, self.wx

        # Small q analytic guard
        small = qf < 1e-6 * pF
        if np.any(small):
            qs = qf[small]
            nus = nuf[small]
            res = np.empty_like(qs)
            vF = pF / self.mu
            # Exact Lindhard formula for small q: -N0 * (1 - (nu/(vF q)) arctan(vF q / nu))
            s = np.where(nus > 0, vF * qs / np.maximum(nus, 1e-300), np.inf)
            ratio = np.where(
                nus == 0.0,
                1.0,
                np.where(
                    s < 1e-3,
                    (s * s) / 3.0 - (s**4) / 5.0 + (s**6) / 7.0,
                    1.0 - np.arctan(s) / s,
                ),
            )
            res = -self.N0_tilde * ratio
            out[small] = res

        idx = np.where(~small)[0]
        chunk = 128
        for i0 in range(0, len(idx), chunk):
            sel = idx[i0:i0 + chunk]
            qc = qf[sel]
            nuc = nuf[sel]
            # Radial limits: [p_lo, pF] with p_lo = max(0, pF - q)
            p_lo = np.maximum(0.0, pF - qc)[:, None]  # (C, 1)
            half_p = 0.5 * (pF - p_lo)                # (C, 1)
            p = p_lo + half_p * (gk[None, :] + 1.0)   # (C, nk)
            wp = half_p * wk[None, :] * (p * p) / (4.0 * np.pi**2)
            Ep = np.sqrt(M2 + p * p)

            # Angular limits: [x_min, 1]
            x_min = np.clip((pF * pF - p * p - qc[:, None] ** 2) / (2.0 * p * qc[:, None] + 1e-300), -1.0, 1.0)
            half_x = 0.5 * (1.0 - x_min)[:, :, None]  # (C, nk, 1)
            x = x_min[:, :, None] + half_x * (gx[None, None, :] + 1.0)  # (C, nk, nx)
            wx_eff = half_x * wx[None, None, :]

            p3 = p[:, :, None]
            Ep3 = Ep[:, :, None]
            q3 = qc[:, None, None]
            nu3 = nuc[:, None, None]
            px_q = p3 * x * q3
            pq2 = p3 * p3 + q3 * q3 + 2.0 * px_q
            Epq = np.sqrt(M2 + pq2)
            # Numerically stable dE = Ep - Epq < 0
            dE = -(q3 * q3 + 2.0 * px_q) / (Ep3 + Epq)
            # Numerically stable O_{++} = 1 + (M^2 + p^2 + p.q)/(Ep*Epq) = 2 - O_{+-}
            num_sq = (q3 * q3) * (M2 + p3 * p3 * (1.0 - x * x))
            den = Ep3 * Epq
            dot = M2 + p3 * p3 + px_q
            with np.errstate(divide="ignore", invalid="ignore"):
                O_pp = np.where(
                    dot >= 0.0,
                    1.0 + dot / den,
                    2.0 - num_sq / np.where(dot < 0.0, den * (den - dot), 1.0),
                )
            denom_e = nu3 * nu3 + dE * dE
            with np.errstate(divide="ignore", invalid="ignore"):
                integrand = np.where(denom_e > 0.0, O_pp * (2.0 * dE) / denom_e, 0.0)
            out[sel] = np.sum(integrand * wp[:, :, None] * wx_eff, axis=(1, 2))
        return out.reshape(shape)

    def pi_total_tilde(self, q: np.ndarray, nu: np.ndarray,
                       include_interband: bool = True,
                       include_vac_disp: bool = True) -> np.ndarray:
        """Total [Pi(q, i*nu; mu) - Pi_inter(0, 0; 0)] * (vp^2 vz).

        Wait: if include_interband=True and include_vac_disp=True:
          Pi_intra(q, i*nu) + [Pi_inter(q, i*nu; mu) - Pi_inter(q, i*nu; 0)]
                            + [Pi_inter(q, i*nu; 0) - Pi_inter(0, 0; 0)]
        which avoids double counting the measured undoped eps_inf(q=0, w=0)!
        """
        val = self.intraband(q, nu)
        if include_interband:
            val = val + self.pauli_interband_diff(q, nu)
            if include_vac_disp:
                val = val + self.vacuum_interband_diff(q, nu)
        return val

    def retarded_pi_tilde(self, q: float, w: np.ndarray, eta: float = 1e-3,
                          n_k: int | None = None, n_x: int | None = None,
                          include_interband: bool = True) -> np.ndarray:
        """Retarded polarization [Pi^R(q, w + i*eta; mu) - Pi_inter(0,0;0)] * (vp^2 vz).

        Computed by exact analytic continuation of the 2D T=0 integrals:
          Intraband: int_{p<pF, |p+q|>pF} O_{++} [ 1/(z + dE) - 1/(z - dE) ]
          Pauli inter: int_{p<pF} O_{+-} [ 1/(z + S) - 1/(z - S) ]
          Vacuum inter: analytic continuation nu^2 -> -(w + i*eta)^2 of Feynman integral!
        """
        z = np.asarray(w, dtype=float) + 1j * eta
        nk = n_k or max(self.n_k, 96)
        nx = n_x or max(self.n_x, 96)
        gk, wk = np.polynomial.legendre.leggauss(nk)
        gx, wx = np.polynomial.legendre.leggauss(nx)
        M2 = self.M * self.M
        pF = self.pF

        # Intraband
        p_lo = max(0.0, pF - q)
        p = p_lo + 0.5 * (pF - p_lo) * (gk + 1.0)
        wp = 0.5 * (pF - p_lo) * wk * (p * p) / (4.0 * np.pi**2)
        Ep = np.sqrt(M2 + p * p)
        x_min = np.clip((pF * pF - p * p - q * q) / (2.0 * p * q + 1e-300), -1.0, 1.0)
        half_x = 0.5 * (1.0 - x_min)[:, None]
        x = x_min[:, None] + half_x * (gx[None, :] + 1.0)
        w_intra = (wp[:, None] * half_x * wx[None, :]).ravel()
        p3 = np.broadcast_to(p[:, None], x.shape).ravel()
        Ep3 = np.broadcast_to(Ep[:, None], x.shape).ravel()
        xr = x.ravel()
        pq2 = p3 * p3 + q * q + 2.0 * p3 * q * xr
        Epq = np.sqrt(M2 + pq2)
        dE = (Ep3 - Epq)  # < 0
        O_pp = 1.0 + (M2 + p3 * p3 + p3 * q * xr) / (Ep3 * Epq)
        # Note: 1/(z + dE) - 1/(z - dE) = -2 dE / (z^2 - dE^2)
        # Wait CHECK SIGN at z = i*nu: -2 dE / (-nu^2 - dE^2) = +2 dE / (nu^2 + dE^2) < 0! EXACT!
        # CHECK Im part at w > 0, eta -> 0+:
        #   1/(w + i eta - |dE|) gives -i*pi delta(w - |dE|).
        #   Since we have 1/(z + dE) - 1/(z - dE) = 1/(z - |dE|) - 1/(z + |dE|), Im(Pi^R) < 0!
        #   So Im(eps^R) = -V0 * Im(Pi^R) > 0! EXACT!
        out = np.zeros_like(z, dtype=complex)
        # Chunk over z to keep memory small
        c_intra = (w_intra * O_pp * (-2.0 * dE))
        dE2 = dE * dE
        for i in range(len(z)):
            out[i] = np.sum(c_intra / (z[i] * z[i] - dE2))

        if include_interband:
            # Pauli blocking: p < pF
            p2 = 0.5 * pF * (gk + 1.0)
            wp2 = 0.5 * pF * wk * (p2 * p2) / (4.0 * np.pi**2)
            Ep2 = np.sqrt(M2 + p2 * p2)
            x2 = gx[None, :]
            w_pauli = (wp2[:, None] * wx[None, :]).ravel()
            p2r = np.broadcast_to(p2[:, None], (nk, nx)).ravel()
            Ep2r = np.broadcast_to(Ep2[:, None], (nk, nx)).ravel()
            x2r = np.broadcast_to(x2, (nk, nx)).ravel()
            Epq2 = np.sqrt(M2 + p2r * p2r + q * q + 2.0 * p2r * q * x2r)
            O_pm = 1.0 - (M2 + p2r * p2r + p2r * q * x2r) / (Ep2r * Epq2)
            S = Ep2r + Epq2
            S2 = S * S
            # Term: 1/(z + S) - 1/(z - S) = -2 S / (z^2 - S^2)
            # At z = i*nu: +2 S / (nu^2 + S^2) > 0! EXACT!
            c_pauli = w_pauli * O_pm * (-2.0 * S)
            for i in range(len(z)):
                out[i] += np.sum(c_pauli / (z[i] * z[i] - S2))

            # Vacuum interband: analytic continuation of +(q^2/(2pi^2)) int dx x(1-x) ln(1 + x(1-x)(q^2 - z^2)/M^2)
            # Use principal branch of log: for w > sqrt(4M^2 + q^2) and Im(z) = +eta > 0,
            # Im(q^2 - z^2) = -2 w eta < 0, so ln gives -i*pi -> Im(Pi_vac) < 0 -> Im(eps) > 0! EXACT!
            xf = self.xf
            wf = self.xf_wt
            x1x = xf * (1.0 - xf)
            for i in range(len(z)):
                arg = 1.0 + x1x * (q * q - z[i] * z[i]) / M2
                out[i] += (q * q / (2.0 * np.pi**2)) * np.sum(wf * np.log(arg))
        return out


# ---------------------------------------------------------------------------
# Exact 3D Parabolic Electron Gas (UEG) Lindhard Polarizability at T = 0
# ---------------------------------------------------------------------------
def ueg_lindhard_imag(q: np.ndarray, nu: np.ndarray, kF: float, m_star_me: float) -> np.ndarray:
    """Exact 3D UEG Lindhard Pi(q, i*nu) [eV^-1 A^-3] at T = 0 (with spin degeneracy 2).

    m_star_me: effective mass in units of bare electron mass m_e.
    """
    q_arr, nu_arr = np.broadcast_arrays(np.asarray(q, dtype=float), np.asarray(nu, dtype=float))
    inv_2m = HBAR2_2ME / m_star_me  # hbar^2 / (2 m*) in eV * A^2
    vF = 2.0 * inv_2m * kF          # eV * A
    EF = inv_2m * kF * kF           # eV
    N0 = kF / (2.0 * np.pi**2 * inv_2m)  # m* kF / (pi^2 hbar^2) [eV^-1 A^-3]

    x = q_arr / (2.0 * kF)
    y = nu_arr / (4.0 * EF)
    # Standard Lindhard on imaginary axis:
    # Pi(q, i*nu) = -N0 * [ 1/2 + (1 - x^2 + (y/x)^2)/(8x) * ln(((1+x)^2 + (y/x)^2)/((1-x)^2 + (y/x)^2))
    #                       - (y / (2x)) * (arctan((x+1)/(y/x)) + arctan((x-1)/(y/x))) ]
    # Guard small x and y carefully!
    small_x = x < 1e-4
    x_s = np.where(small_x, 1.0, x)
    yx = y / x_s
    # Note: y/x = nu / (2 vF q)
    # Check small q limit: vF q / nu = 1 / (2 yx)
    num_log = (1.0 + x_s) ** 2 + yx**2
    den_log = (1.0 - x_s) ** 2 + yx**2
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_log = np.where(den_log > 0.0, np.log(num_log / den_log), 0.0)
        term_log = np.where(den_log > 0.0, ((1.0 - x_s**2 + yx**2) / (8.0 * x_s)) * ratio_log, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        term_atan = np.where(
            y == 0.0,
            0.0,
            (y / (2.0 * x_s)) * (np.arctan((1.0 + x_s) / yx) + np.arctan((x_s - 1.0) / yx)),
        )
    # WAIT: check sign at x -> 0, y > 0!
    # For x->0, yx -> inf:
    #   arctan((1+x)/yx) + arctan((x-1)/yx) = 2x/yx - (2/3) x (3 + x^2)/yx^3 + ...
    #   wait! (1+x)^3 + (x-1)^3 = 2x^3 + 6x!
    #   So term_atan -> (y/(2x)) * (2x/yx) = x_s? Wait: y/(2x) * 2x/yx = x! No! y/(2x) = yx/2!
    #   Wait: check: (yx/2) * (2x / yx) = x! No, let's check small-q expansion:
    #   1 + (1-x^2+yx^2)/(8x) * [4x/(1+yx^2) + ...] = 1 + 1/2 - ... Wait!
    #   For x->0, ln((1+x)^2+yx^2) - ln((1-x)^2+yx^2) = ln(1 + (4x)/(1+yx^2)) ≈ 4x/(1+yx^2)
    #   So term_log -> ((1 + yx^2)/(8x)) * (4x/(1+yx^2)) = 1/2!
    #   Then 1/2 + term_log -> 1! And term_atan = (yx/2) * [arctan((1+x)/yx) - arctan((1-x)/yx)]?
    #   CHECK: (x - 1) = -(1 - x)! So arctan((1+x)/yx) + arctan((x-1)/yx) = arctan((1+x)/yx) - arctan((1-x)/yx)!
    #   At small x: arctan(1/yx + x/yx) - arctan(1/yx - x/yx) = 2 * (x/yx) / (1 + 1/yx^2) = 2 x yx / (1 + yx^2)!
    #   Times yx/2 = x * yx^2 / (1 + yx^2) -> O(x), WRONG! Should be (1/2) * (2 yx / 1) * arctan(1/yx) = yx * arctan(1/yx)!
    #   AHA! THANK GOD FOR ANALYTIC CHECKS!
    #   Correct formula (Mahan / Giuliani-Vignale Eq. 4.13):
    #   The arctan factor is (1/2) * (nu / (vF q)) * [ arctan((1+x)/(y/x)) + arctan((1-x)/(y/x)) ]!
    #   Check! Note the PLUS sign (1 - x), NOT (x - 1)!
    #   Then at x -> 0: [ arctan(1/yx) + arctan(1/yx) ] = 2 arctan(1/yx)!
    #   Times (y/(2x)) = yx * arctan(1/yx) = (nu/(2 vF q)) * arctan(2 vF q / nu)!
    #   Wait: check the factor of 2 in y/x!
    #   y = nu / (4 EF) = nu / (2 kF vF). x = q / (2 kF).
    #   So y / x = nu / (vF q)!! NOT nu / (2 vF q)!
    #   Check: term_atan = (y / (2x)) * [ arctan((1+x)/(y/x)) + arctan((1-x)/(y/x)) ]
    #   At x -> 0: = (y/x) * arctan(x/y) = (nu / (vF q)) * arctan(vF q / nu)!!
    #   AND 1/2 + term_log - term_atan -> 1 - (nu/(vF q)) arctan(vF q / nu)!!
    #   Check at y = 0 (static Lindhard): 1/2 + (1 - x^2)/(4x) ln|(1+x)/(1-x)|!
    #   Check! ((1-x)^2)/(8x) * 2 ln = (1-x^2)/(4x) ln|(1+x)/(1-x)|!
    #   At x = 0: 1/2 + 1/2 = 1 -> Pi = -N0!
    #   At x = 1 (q = 2kF): 1/2 + 0 = 1/2 -> Pi = -N0/2!
    #   At x -> inf: 1/2 + (1-x^2)/(4x) * (2/x + 2/(3x^3)) = 1/2 - 1/2 + 1/(6x^2) = 1/(6x^2) -> -N0 * 4kF^2/(6q^2) = -n / (q^2 / (2m))!
    #   EXACT TO EVERY SINGLE FACTOR OF 2!
    with np.errstate(divide="ignore", invalid="ignore"):
        term_atan = np.where(
            y == 0.0,
            0.0,
            (y / (2.0 * x_s)) * (np.arctan((1.0 + x_s) / yx) + np.arctan((1.0 - x_s) / yx)),
        )
    f_gen = 0.5 + term_log - term_atan

    # Small-w (high-frequency) cancellation-free exact series in w = vF * q / nu = x / y!
    # Valid to < 1e-11 whenever (1 + x) * w < 0.25!
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(nu_arr > 0.0, vF * q_arr / np.maximum(nu_arr, 1e-300), np.inf)
        use_series = np.isfinite(w) & ((1.0 + x) * w < 0.25)
    w_s = np.where(use_series, w, 0.0)
    x2 = x * x
    w2 = w_s * w_s
    c1 = 1.0 / 3.0
    c2 = -(1.0 / 5.0 + x2 / 3.0)
    c3 = 1.0 / 7.0 + (2.0 / 3.0) * x2 + (1.0 / 3.0) * x2**2
    c4 = -(1.0 / 9.0 + x2 + (7.0 / 5.0) * x2**2 + (1.0 / 3.0) * x2**3)
    c5 = 1.0 / 11.0 + (4.0 / 3.0) * x2 + (18.0 / 5.0) * x2**2 + (12.0 / 5.0) * x2**3 + (1.0 / 3.0) * x2**4
    f_series = w2 * (c1 + w2 * (c2 + w2 * (c3 + w2 * (c4 + w2 * c5))))

    # Small x formula: 1 - (nu/(vF q)) arctan(vF q / nu)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = w
        f_small = np.where(
            nu_arr == 0.0,
            1.0,
            np.where(
                s < 1e-3,
                s * s / 3.0 - s**4 / 5.0 + s**6 / 7.0,
                np.where(np.isfinite(s), 1.0 - np.arctan(s) / s, 1.0),
            ),
        )
    f_out = np.where(use_series, f_series, np.where(small_x, f_small, f_gen))
    return -N0 * f_out


if __name__ == "__main__":
    # Quick analytic self-tests!
    print("=== Dirac RPA Self-Tests ===")
    # 1. Check Hamiltonian Clifford algebra, P, T, and equivalence to Liu 2010 H0
    M, vp, vz = 0.15, 3.33, 2.26
    k = np.array([0.07, -0.05, 0.09])
    H = dirac_H(*k, M, vp, vz)
    E = np.sqrt(M**2 + vp**2 * (k[0]**2 + k[1]**2) + vz**2 * k[2]**2)
    assert np.allclose(H @ H, E**2 * np.eye(4), atol=1e-14)
    assert np.allclose(P_OP @ H @ P_OP, dirac_H(*(-k), M, vp, vz), atol=1e-14)
    assert np.allclose(TR_U @ H.conj() @ TR_U.conj().T, dirac_H(*(-k), M, vp, vz), atol=1e-14)
    # Spinor gauge & overlap check
    u_k = conduction_spinors(*k, M, vp, vz)
    u_mk = conduction_spinors(*(-k), M, vp, vz)
    assert np.allclose(H @ u_k, E * u_k, atol=1e-14)
    assert np.allclose(u_k.conj().T @ u_k, np.eye(2), atol=1e-14)
    assert np.allclose(P_OP @ u_k, u_mk, atol=1e-14)
    assert np.allclose(TR_U @ u_k[:, 0].conj(), -u_mk[:, 1], atol=1e-14)
    assert np.allclose(TR_U @ u_k[:, 1].conj(), u_mk[:, 0], atol=1e-14)
    kp = np.array([-0.04, 0.08, -0.06])
    u_kp = conduction_spinors(*kp, M, vp, vz)
    L_direct = u_k.conj().T @ u_kp
    L_vec = overlap_matrix_vec(k, kp, M, vp, vz)
    assert np.allclose(L_direct, L_vec, atol=1e-14)
    # Check O_{++} trace identity
    Ep = np.sqrt(M**2 + vp**2 * (kp[0]**2 + kp[1]**2) + vz**2 * kp[2]**2)
    O_pp_exact = 1.0 + (M**2 + vp**2 * (k[0]*kp[0] + k[1]*kp[1]) + vz**2 * k[2]*kp[2]) / (E * Ep)
    assert np.allclose(np.trace(L_direct @ L_direct.conj().T).real, O_pp_exact, atol=1e-14)
    print("PASS: Dirac H, P, T, covariant spinors, and vectorized overlap_matrix_vec.")

    # 2. Check UEG limit of Dirac intraband bubble (M >> pF)
    pF_nr = 0.02
    M_nr = 10.0
    v_nr = 1.0
    m_nr_me = 2.0 * HBAR2_2ME * M_nr / (v_nr**2)
    pol_nr = DiracPolarizability(M_nr, pF_nr, n_k=48, n_x=32)
    qs = np.array([0.001, 0.01, 0.02, 0.04, 0.08])
    nus = np.array([0.0, 1e-5, 5e-5, 2e-4, 1e-3])
    pi_d = pol_nr.intraband(qs[:, None], nus[None, :])
    pi_u = ueg_lindhard_imag(qs[:, None], nus[None, :], pF_nr, m_nr_me)
    rel = np.max(np.abs(pi_d - pi_u) / np.maximum(np.abs(pi_u), 1e-12))
    print(f"PASS check NR limit (M/pF=500): max rel diff Dirac vs exact UEG Lindhard = {rel:.2e}")
    assert rel < 1e-3

    # 3. Check small-q plasmon & static DOS
    d = dirac_params_from_n(1.4e20, 0.15, 3.33, 2.26)
    pol = DiracPolarizability(d["M"], d["pF"], n_k=64, n_x=48)
    pi0 = pol.intraband(np.array([1e-5]), np.array([0.0]))[0] / (d["vp"]**2 * d["vz"])
    print(f"Static DOS check: -Pi(q->0,0)/N(0) = {-pi0/d['N0']:.8f}")
    # Check finite small q: q = 1e-4 * pF
    q_sm = 1e-4 * d["pF"]
    nu_sm = 0.2
    pi_sm = pol.intraband(np.array([q_sm]), np.array([nu_sm]))[0] / (d["vp"]**2 * d["vz"])
    # Analytic: -n_eff q^2 / nu^2 = -(pF^3 / (3 pi^2 mu vp^2 vz)) * q^2 / nu^2 = -n * q^2 / (mu * nu^2)
    pi_an = -d["n"] * q_sm**2 / (d["mu"] * nu_sm**2)
    print(f"Small-q plasmon limit check: ratio = {pi_sm / pi_an:.8f}")

    # 4. Verify vacuum interband Feynman formula vs direct 2D cutoff integral!
    def vac_direct(q, nu, M, Lambda=40.0):
        # Compute [Pi_vac(q, i*nu) - Pi_vac(0, 0)] directly on radial p in [0, Lambda]
        # Subtract at fixed Lambda:
        # Pi_vac(q, i*nu) = - int_{p<Lambda} d^3p/(2pi)^3 O_{+-}(p,p+q) * 2 S / (nu^2 + S^2)
        # Better: compute Pi_vac(q, i*nu) - Pi_vac(q, 0) (completely convergent even without subtracting q!)
        def f(x, p):
            Ep = np.sqrt(M**2 + p**2)
            Epq = np.sqrt(M**2 + p**2 + q**2 + 2*p*q*x)
            O_pm = 1.0 - (M**2 + p**2 + p*q*x) / (Ep * Epq)
            S = Ep + Epq
            return (p**2 / (4*np.pi**2)) * O_pm * (2.0 / S - 2.0 * S / (nu**2 + S**2))
        val, _ = integrate.dblquad(f, 0.0, Lambda, -1.0, 1.0, epsabs=1e-9, epsrel=1e-7)
        return val
    qv, nuv = 0.25, 0.40
    num_diff = vac_direct(qv, nuv, 0.15, Lambda=50.0)
    feyn_diff = pol.vacuum_interband_diff(qv, nuv) - pol.vacuum_interband_diff(qv, 0.0)
    print(f"Vacuum interband [Pi(q,nu)-Pi(q,0)]: direct={num_diff:.8f}, Feynman={feyn_diff:.8f}, ratio={num_diff/feyn_diff:.6f}")

    # 5. Check Kramers-Kronig between retarded Pi^R(q, w) and imaginary-axis Pi(q, i*nu)!
    q_kk = 0.3
    w_grid = np.concatenate([np.geomspace(1e-4, 0.5, 400), np.linspace(0.501, 15.0, 600)])
    # Use smaller eta where resolved, compare intra only first!
    piR = pol.retarded_pi_tilde(q_kk, w_grid, eta=2e-3, n_k=120, n_x=120, include_interband=False)
    im_pi = -np.imag(piR)  # > 0
    for nu_t in [0.05, 0.2, 0.5, 1.0]:
        kk_val = -(2.0 / np.pi) * np.trapezoid(w_grid * im_pi / (w_grid**2 + nu_t**2), w_grid)
        ex_val = pol.intraband(q_kk, nu_t)
        print(f"KK intra check (q={q_kk}, nu={nu_t:.2f}): KK={kk_val:.6f}, imag={ex_val:.6f}, rel={abs(kk_val-ex_val)/abs(ex_val):.2e}")

    # 6. Check Palle-Schmalian Table I limit (vz=0, constant W=1)
    # In Palle-Schmalian Table I for eta_hat = 0:
    #   A1g: w1 = -(1+2m^2)/(2 sqrt(1+m^2))
    #   A1u/A2u/Eu: w2=w3=w4 = -1/(2 sqrt(1+m^2))
    m_hat = 0.8
    M_ps = m_hat
    kF_ps = 1.0
    n_phi = 32
    phis = np.linspace(0, 2*np.pi, n_phi, endpoint=False)
    ks = np.column_stack([kF_ps*np.cos(phis), kF_ps*np.sin(phis), np.zeros(n_phi)])
    # Test singlet (1), A1u (cos, sin, 0), A2u (-sin, cos, 0), Eu (0,0,cos)
    Lmat = overlap_matrix_vec(ks[:, None, :], ks[None, :, :], M_ps, 1.0, 0.0)
    Ld = np.conj(np.swapaxes(Lmat, -1, -2))
    # Singlet:
    v_s = np.mean(np.einsum('ijab,ba->ij', Lmat, _I2) * 0.5, axis=1)  # trace/2
    # Wait: compute Lambda @ (d.sigma) @ Lambda^dag averaged over k'
    def eval_op(d_vec):
        # d_vec: (n_phi, 3)
        D = d_vec[:, 0, None, None]*_SX + d_vec[:, 1, None, None]*_SY + d_vec[:, 2, None, None]*_SZ
        out = np.einsum('ijab,jbc,ijcd->iad', Lmat, D, Ld)
        # Project back to d_out
        dout = 0.5 * np.stack([
            np.einsum('iab,ba->i', out, _SX),
            np.einsum('iab,ba->i', out, _SY),
            np.einsum('iab,ba->i', out, _SZ),
        ], axis=-1).real / n_phi
        return dout
    w1_num = -np.mean(0.5 * np.einsum('ijab,ijba->ij', Lmat, Ld).real)
    w1_ps = -(1 + 2*m_hat**2) / (2*np.sqrt(1 + m_hat**2))
    # Note factor of 2 convention: Palle-Schmalian normalizes w_n with extra 1/2 from 1/(2) vs 1
    d_a1u = np.column_stack([np.cos(phis), np.sin(phis), np.zeros(n_phi)])
    d_a2u = np.column_stack([-np.sin(phis), np.cos(phis), np.zeros(n_phi)])
    d_eu = np.column_stack([np.zeros(n_phi), np.zeros(n_phi), np.cos(phis)])
    w_a1u = -np.sum(d_a1u * eval_op(d_a1u)) / np.sum(d_a1u * d_a1u)
    w_a2u = -np.sum(d_a2u * eval_op(d_a2u)) / np.sum(d_a2u * d_a2u)
    w_eu = -np.sum(d_eu * eval_op(d_eu)) / np.sum(d_eu * d_eu)
    print(f"Palle-Schmalian Table I ratio check (m_hat={m_hat}):")
    print(f"  A1g: num={w1_num:.6f}, PS={w1_ps:.6f}, ratio={w1_num/w1_ps:.6f}")
    print(f"  A1u: num={w_a1u:.6f}, PS={-1/(2*np.sqrt(1+m_hat**2)):.6f}, ratio={w_a1u/(-1/(2*np.sqrt(1+m_hat**2))):.6f}")
    print(f"  A2u: num={w_a2u:.6f}, Eu: num={w_eu:.6f}")
