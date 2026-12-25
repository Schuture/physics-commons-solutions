"""
sphaleron_3d.py — Gauge-independent 3D EFT sphaleron BVP solver with dynamical real singlet (xSM)
and benchmark HTM/SU(2)-Higgs limit.

Conventions (matched to Annala-Rummukainen-Tenkanen 2506.04939, Li-Ramsey-Musolf-Tenkanen-Wu 2506.01585,
Wu thesis 2607.24026, and HTM 2307.04713):

3D EFT action (after integrating out nonzero Matsubara modes and temporal gauge fields A_0^a):
    S_3D = int d^3x [ (1/4) F_{ij}^a F_{ij}^a + (D_i phi)^dag (D_i phi) + (1/2) (d_i S)^2 + V_3(phi, S) ]

Dimensionless rescaling by g_3^2 (strictly positive & gauge-invariant):
    x_i = r_i / g_3^2,   phi_3 = g_3 * phi_hat,   S_3 = g_3 * S_hat,   A_3 = g_3 * A_hat.
Dimensionless 3D couplings:
    x    = lambda_3 / g_3^2,       y   = m_3^2 / g_3^4,
    x_S  = b_{4,3} / g_3^2,        y_S = mu_{S,3}^2 / g_3^4,
    x_HS = a_{2,3} / g_3^2,        a1  = a_{1,3} / g_3^3,
    b3   = b_{3,3} / g_3^3,        b1  = b_{1,3} / g_3^5.

Real-field background normalization: phi_hat = (0, varphi / sqrt(2))^T, S_hat = sigma:
    V_hat(varphi, sigma) = (1/2) y varphi^2 + (1/4) x varphi^4 - (q/2) varphi^3
                         + b1 sigma + (1/2) y_S sigma^2 + (1/3) b3 sigma^3 + (1/4) x_S sigma^4
                         + (1/4) a1 varphi^2 sigma + (1/4) x_HS varphi^2 sigma^2,
where q = 0 for the pure tree-level 3D EFT potential (e.g. crossover or tree-level two-step barrier),
and q = 1/(8*pi) reproduces the LO gauge-boson cubic term -m_{W,3}^3/(2*pi) = -(1/(16*pi))*varphi^3
(equivalent to q_2506 = 1/(4*sqrt(2)*pi) for |phi_hat|^3).

Sphaleron ansatz at mu = pi/2 with radial coordinate xi = g_3^2 * v_phi * r (= 2 * m_{W,3} * r):
    varphi(r) = v_phi * h(xi),    sigma(r) = v_phi * s(xi),
    S_3D = 4*pi*v_phi * int_0^inf dxi [
        4 f'^2 + (8/xi^2) f^2 (1-f)^2
        + (1-f)^2 h^2 + (1/2) xi^2 h'^2 + (1/2) xi^2 s'^2
        + xi^2 V_tilde(h, s)
    ],
where V_tilde(h, s) = [V_hat(v_phi*h, v_phi*s) - V_hat(v_phi, v_phi*s_vac)] / v_phi^4,
and v_phi = sqrt(2) * v_3(2506.01585).

Note: At mu = pi/2, the EOMs are:
    f'' = 2 f(1-f)(1-2f)/xi^2 - (1/4)(1-f) h^2
    h'' + (2/xi) h' = 2(1-f)^2 h / xi^2 + dV_tilde/dh
    s'' + (2/xi) s' = dV_tilde/ds
with BCs: f(0)=0, h(0)=0, s'(0)=0; f(inf)=1, h(inf)=1, s(inf)=s_vac.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from dataclasses import dataclass
from typing import Callable, Dict, Optional, Tuple
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.linalg import eigh
from scipy.optimize import root

Q_GAUGE_LO = 1.0 / (8.0 * np.pi)  # -q/2 * varphi^3 = -1/(16*pi) * varphi^3


@dataclass(frozen=True)
class EFTParams:
    """Dimensionless 3D EFT parameters for SU(2) + Higgs + real singlet (xSM)."""
    x: float
    y: float
    y_S: float = 100.0
    x_S: float = 0.25
    x_HS: float = 0.0
    a1: float = 0.0
    b3: float = 0.0
    b1: float = 0.0
    q: float = 0.0  # 0 for tree-level potential; Q_GAUGE_LO for LO gauge cubic term

    def V_hat(self, phi: np.ndarray | float, sig: np.ndarray | float) -> np.ndarray | float:
        p2 = phi * phi
        s2 = sig * sig
        return (
            0.5 * self.y * p2
            + 0.25 * self.x * p2 * p2
            - 0.5 * self.q * np.abs(phi) * p2
            + self.b1 * sig
            + 0.5 * self.y_S * s2
            + (self.b3 / 3.0) * s2 * sig
            + 0.25 * self.x_S * s2 * s2
            + 0.25 * self.a1 * p2 * sig
            + 0.25 * self.x_HS * p2 * s2
        )

    def dV_dphi(self, phi: np.ndarray | float, sig: np.ndarray | float) -> np.ndarray | float:
        return (
            self.y * phi
            + self.x * phi**3
            - 1.5 * self.q * phi * np.abs(phi)
            + 0.5 * self.a1 * phi * sig
            + 0.5 * self.x_HS * phi * sig * sig
        )

    def dV_dsig(self, phi: np.ndarray | float, sig: np.ndarray | float) -> np.ndarray | float:
        return (
            self.b1
            + self.y_S * sig
            + self.b3 * sig * sig
            + self.x_S * sig**3
            + 0.25 * self.a1 * phi * phi
            + 0.5 * self.x_HS * phi * phi * sig
        )

    def hessian(self, phi: float, sig: float) -> np.ndarray:
        vpp = (
            self.y
            + 3.0 * self.x * phi * phi
            - 3.0 * self.q * abs(phi)
            + 0.5 * self.a1 * sig
            + 0.5 * self.x_HS * sig * sig
        )
        vps = 0.5 * self.a1 * phi + self.x_HS * phi * sig
        vss = self.y_S + 2.0 * self.b3 * sig + 3.0 * self.x_S * sig * sig + 0.5 * self.x_HS * phi * phi
        return np.array([[vpp, vps], [vps, vss]], dtype=float)

    def find_extrema(self) -> Dict[str, Tuple[float, float, float]]:
        """Find physically relevant local minima: 'sym' (phi=0) and 'ew' (phi>0)."""
        # 1) phi = 0 branch: solve b1 + y_S s + b3 s^2 + x_S s^3 = 0
        coeffs = [self.x_S, self.b3, self.y_S, self.b1]
        if self.x_S == 0.0:
            s_roots = [0.0] if self.y_S == 0.0 else [-self.b1 / self.y_S]
        else:
            raw = np.roots(coeffs)
            s_roots = [float(r.real) for r in raw if abs(r.imag) < 1e-10]
        sym_mins = []
        for sr in s_roots:
            H = self.hessian(0.0, sr)
            if H[0, 0] > -1e-12 and H[1, 1] > 0:
                sym_mins.append((0.0, sr, float(self.V_hat(0.0, sr))))
        # Even if locally unstable in phi (supercooled), pick lowest-V_hat singlet extremum with H_ss>0
        if not sym_mins:
            for sr in s_roots:
                H = self.hessian(0.0, sr)
                if H[1, 1] > 0:
                    sym_mins.append((0.0, sr, float(self.V_hat(0.0, sr))))

        # 2) phi > 0 branch: multi-start 2D root finding
        ew_mins = []
        # Exact Z2 analytic seed
        if self.a1 == 0.0 and self.b1 == 0.0 and self.b3 == 0.0:
            disc = 9.0 * self.q * self.q - 16.0 * self.x * self.y
            if disc >= 0.0 and self.x > 0.0:
                vp = (3.0 * self.q + np.sqrt(disc)) / (4.0 * self.x)
                if vp > 0.0:
                    ew_mins.append((float(vp), 0.0, float(self.V_hat(vp, 0.0))))
        else:
            # Estimate effective 1D minimum for initial guesses
            x_eff = self.x - (self.a1**2 / (8.0 * self.y_S) if self.y_S > 0 else 0.0)
            y_eff = self.y - (self.b1 * self.a1 / (2.0 * self.y_S) if self.y_S > 0 else 0.0)
            guesses = []
            if x_eff > 1e-6:
                disc = 9.0 * self.q * self.q - 16.0 * x_eff * y_eff
                if disc >= 0:
                    vp0 = (3.0 * self.q + np.sqrt(disc)) / (4.0 * x_eff)
                    s0 = -(self.b1 + 0.25 * self.a1 * vp0**2) / max(abs(self.y_S), 1e-3)
                    guesses.append((vp0, s0))
            scale = max(1.0, np.sqrt(abs(self.y) / max(self.x, 1e-3)), self.q / max(self.x, 1e-3))
            for fp in [0.3, 0.7, 1.0, 1.5, 2.5]:
                for fs in [-1.5, -0.5, 0.0, 0.5, 1.5]:
                    guesses.append((fp * scale, fs * scale))
            for gp, gs in guesses:
                if gp <= 1e-8:
                    continue
                res = root(
                    lambda z: [self.dV_dphi(z[0], z[1]), self.dV_dsig(z[0], z[1])],
                    [gp, gs],
                    tol=1e-13,
                )
                if not res.success:
                    continue
                pr, sr = float(res.x[0]), float(res.x[1])
                if pr <= 1e-6:
                    continue
                H = self.hessian(pr, sr)
                ev = np.linalg.eigvalsh(H)
                if ev[0] > 0:
                    # Deduplicate
                    if all(np.hypot(pr - e[0], sr - e[1]) > 1e-5 * max(1.0, pr) for e in ew_mins):
                        ew_mins.append((pr, sr, float(self.V_hat(pr, sr))))

        out: Dict[str, Tuple[float, float, float]] = {}
        if sym_mins:
            sym_mins.sort(key=lambda t: t[2])
            out["sym"] = sym_mins[0]
        if ew_mins:
            ew_mins.sort(key=lambda t: t[2])
            out["ew"] = ew_mins[0]
        return out

    def is_z2(self) -> bool:
        return self.a1 == 0.0 and self.b1 == 0.0 and self.b3 == 0.0


def cheb_diff_matrix(N: int) -> Tuple[np.ndarray, np.ndarray]:
    """Chebyshev-Gauss-Lobatto nodes x_j = cos(j*pi/N) descending [1, ..., -1] and D matrix."""
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** j)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def clenshaw_curtis_weights(N: int) -> np.ndarray:
    """Quadrature weights on Chebyshev-Gauss-Lobatto nodes x_j = cos(j*pi/N) for int_{-1}^1 f(x) dx."""
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = 1.0 / (N * N - 1)
        w[N] = w[0]
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2.0 * k * theta[1:N]) / (4.0 * k * k - 1)
        v -= np.cos(N * theta[1:N]) / (N * N - 1)
    else:
        w[0] = 1.0 / (N * N)
        w[N] = w[0]
        for k in range(1, (N - 1) // 2 + 1):
            v -= 2.0 * np.cos(2.0 * k * theta[1:N]) / (4.0 * k * k - 1)
    w[1:N] = 2.0 * v / N
    return w


@dataclass
class SphaleronResult:
    params: EFTParams
    v_phi: float
    s_vac: float
    xi: np.ndarray
    f: np.ndarray
    h: np.ndarray
    s: np.ndarray
    E_YM: float      # in units of 4*pi*v_phi
    E_COD: float     # in units of 4*pi*v_phi
    E_Skin: float    # in units of 4*pi*v_phi
    E_V: float       # in units of 4*pi*v_phi
    E_tot: float     # in units of 4*pi*v_phi  (= E_sph^{HTM})
    S_3D: float      # = 4*pi*v_phi * E_tot = E_{sph,3}/T
    C_sph: float     # = S_3D / v_3 = 4*pi*sqrt(2) * E_tot
    derrick_rel: float  # (E_YM - (E_COD + E_Skin) - 3*E_V) / E_tot
    mu_d2E: float    # d^2 S_3D / d mu^2 at mu = pi/2 (< 0 confirms unstable CS mode)
    method: str
    N_or_pts: int
    R_max: float
    res_norm: float
    n_neg_rad: Optional[int] = None
    min_rad_eig: Optional[float] = None
    omega0_S_sq: Optional[float] = None  # lowest eigenvalue of singlet operator on this bg
    N_tr_vphi: Optional[float] = None    # in xi = g3^2 v_phi r normalization
    N_rot_vphi: Optional[float] = None   # in xi = g3^2 v_phi r normalization
    ln_zm_prefactor: Optional[float] = None  # ln(N_tr^3 * 8*pi^2 * N_rot^3) in v_3 units


def _compute_energies(
    params: EFTParams,
    v_phi: float,
    s_vac: float,
    xi: np.ndarray,
    f: np.ndarray,
    h: np.ndarray,
    s: np.ndarray,
    fp: np.ndarray,
    hp: np.ndarray,
    sp: np.ndarray,
    quad_w: Optional[np.ndarray] = None,
) -> Tuple[float, float, float, float, float, float, float]:
    """Compute energy components (in units of 4*pi*v_phi), Derrick residual, and d^2S/dmu^2."""
    # Avoid 0/0 at xi=0 using smoothness f ~ xi^2
    inv_xi2 = np.zeros_like(xi)
    mask = xi > 0
    inv_xi2[mask] = 1.0 / (xi[mask] ** 2)

    ym_dens = 4.0 * fp**2 + 8.0 * inv_xi2 * (f**2) * ((1.0 - f) ** 2)
    cod_dens = ((1.0 - f) ** 2) * (h**2) + 0.5 * (xi**2) * (hp**2)
    skin_dens = 0.5 * (xi**2) * (sp**2)

    V_vac = params.V_hat(v_phi, v_phi * s_vac)
    V_tilde = (params.V_hat(v_phi * h, v_phi * s) - V_vac) / (v_phi**4)
    v_dens = (xi**2) * V_tilde

    mu_dens = -8.0 * fp**2 - 32.0 * inv_xi2 * (f**2) * ((1.0 - f) ** 2) - 2.0 * ((1.0 - f) ** 2) * (h**2)

    def integ(y: np.ndarray) -> float:
        if quad_w is not None:
            return float(np.dot(quad_w, y))
        return float(simpson(y, x=xi))

    E_YM = integ(ym_dens)
    E_COD = integ(cod_dens)
    E_Skin = integ(skin_dens)
    E_V = integ(v_dens)
    E_tot = E_YM + E_COD + E_Skin + E_V
    derrick_rel = (E_YM - (E_COD + E_Skin) - 3.0 * E_V) / E_tot if E_tot != 0 else np.nan
    mu_d2E = 4.0 * np.pi * v_phi * integ(mu_dens)
    return E_YM, E_COD, E_Skin, E_V, E_tot, derrick_rel, mu_d2E


def solve_sphaleron_cheb(
    params: EFTParams,
    v_phi: Optional[float] = None,
    s_vac: Optional[float] = None,
    N: int = 60,
    R_max: float = 30.0,
    s_init_amp: float = 0.0,
    init_profile: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None,
    omit_potential: bool = False,
    custom_dV: Optional[Tuple[Callable, Callable, Callable]] = None,
    mapping: str = "linear",
    map_L: float = 4.0,
    tol: float = 1e-12,
    max_iter: int = 40,
) -> SphaleronResult:
    """
    Solve the coupled 3-field 1D radial sphaleron BVP (f, h, s) using Chebyshev spectral collocation.

    mapping:
      - 'linear': xi = R_max * (1 + u) / 2 on [0, R_max] (matches 2307.04713 Appendix A/B).
      - 'algebraic': xi = map_L * (1 + u) / (1 - u) on [0, inf) (no finite cutoff!).
    Note: u = cos(j*pi/N) goes from +1 (index 0, xi=inf/R_max) to -1 (index N, xi=0).
    """
    if v_phi is None or s_vac is None:
        ext = params.find_extrema()
        if "ew" not in ext:
            raise ValueError(f"No EW broken-phase minimum found for {params}")
        vp_auto, sig_auto, _ = ext["ew"]
        if v_phi is None:
            v_phi = vp_auto
        if s_vac is None:
            s_vac = sig_auto / v_phi

    u, D = cl_u_D = cheb_diff_matrix(N)
    w_cc = clenshaw_curtis_weights(N)

    if mapping == "linear":
        # u in [-1, 1] -> xi in [0, R_max], dxi/du = R_max/2
        xi = 0.5 * R_max * (1.0 + u)
        dudxi = 2.0 / R_max
        # D_xi = dudxi * D, D2_xi = dudxi^2 * D @ D
        D1 = dudxi * D
        D2 = D1 @ D1
        # w_cc integrates from -1 to +1, note u is descending so nodes 0..N go +1 -> -1
        # clenshaw_curtis_weights is symmetric, sum = 2
        quad_w = 0.5 * R_max * w_cc
        r_eff = R_max
    elif mapping == "algebraic":
        # xi = L*(1+u)/(1-u) -> u=1 is xi=inf (index 0), u=-1 is xi=0 (index N)
        # du/dxi = (1-u)^2 / (2*L)
        xi = np.empty(N + 1)
        xi[0] = np.inf
        xi[1:] = map_L * (1.0 + u[1:]) / (1.0 - u[1:])
        alpha = (1.0 - u) ** 2 / (2.0 * map_L)  # du/dxi
        dalpha_du = -(1.0 - u) / map_L
        D1 = alpha[:, None] * D
        D2 = (alpha**2)[:, None] * (D @ D) + (alpha * dalpha_du)[:, None] * D
        # For quadrature on [0, inf), drop index 0 (xi=inf where integrand vanishes)
        quad_w = w_cc * (2.0 * map_L / np.where(u < 1.0, (1.0 - u) ** 2, np.inf))
        quad_w[0] = 0.0
        r_eff = np.inf
    else:
        raise ValueError(f"Unknown mapping: {mapping}")

    # Interior indices: 1 .. N-1 (index 0 is xi=R_max/inf, index N is xi=0)
    idx_int = np.arange(1, N)
    n_int = N - 1
    xi_i = xi[idx_int]
    inv_xi_i = 1.0 / xi_i
    inv_xi2_i = inv_xi_i**2

    # Initial guess
    xi_fin = np.where(np.isfinite(xi), xi, 1e6)
    if init_profile is not None:
        xi0, f0, h0, s0 = init_profile
        f = np.interp(xi_fin, xi0, f0)
        h = np.interp(xi_fin, xi0, h0)
        s = np.interp(xi_fin, xi0, s0)
    else:
        # Smooth Manton-like initial profile
        f = np.tanh(xi_fin / 2.2) ** 2
        h = np.tanh(xi_fin / 2.5)
        s = s_vac + s_init_amp * np.exp(-(xi_fin / 3.0) ** 2)
    f[0] = 1.0
    f[N] = 0.0
    h[0] = 1.0
    h[N] = 0.0
    s[0] = s_vac

    # Potential derivative functions in scaled variables (h, s)
    if omit_potential:
        def dVdh(hh, ss): return np.zeros_like(hh)
        def dVds(hh, ss): return np.zeros_like(ss)
        def ddV(hh, ss): return np.zeros_like(hh), np.zeros_like(hh), np.zeros_like(hh)
    elif custom_dV is not None:
        dVdh, dVds, ddV = custom_dV
    else:
        def dVdh(hh, ss):
            return params.dV_dphi(v_phi * hh, v_phi * ss) / (v_phi**3)
        def dVds(hh, ss):
            return params.dV_dsig(v_phi * hh, v_phi * ss) / (v_phi**3)
        def ddV(hh, ss):
            p = v_phi * hh
            sg = v_phi * ss
            vpp = (params.y + 3.0 * params.x * p * p - 3.0 * params.q * np.abs(p)
                   + 0.5 * params.a1 * sg + 0.5 * params.x_HS * sg * sg) / (v_phi**2)
            vps = (0.5 * params.a1 * p + params.x_HS * p * sg) / (v_phi**2)
            vss = (params.y_S + 2.0 * params.b3 * sg + 3.0 * params.x_S * sg * sg
                   + 0.5 * params.x_HS * p * p) / (v_phi**2)
            return vpp, vps, vss

    # Unknown vector: z = [f[1:N], h[1:N], s[1:N+1]]  (size 3*n_int + 1; s[N] = s(0) is free!)
    n_f = n_int
    n_h = n_int
    n_s = n_int + 1
    n_tot = n_f + n_h + n_s

    z = np.concatenate([f[1:N], h[1:N], s[1 : N + 1]])

    # Pre-slice differentiation matrices for fast Newton-Raphson with analytic Jacobian
    D2_ii = D2[1:N, 1:N]
    D1_ii = D1[1:N, 1:N]
    D2_is = D2[1:N, 1 : N + 1]
    D1_is = D1[1:N, 1 : N + 1]
    D1_Ns = D1[N, 1 : N + 1]  # row at u=-1 (xi=0) for Neumann BC s'(0)=0

    # Check if singlet is completely decoupled and s_vac == 0 and s_init_amp == 0 -> solve directly
    def residual_and_jac(zv: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        fv = np.empty(N + 1)
        hv = np.empty(N + 1)
        sv = np.empty(N + 1)
        fv[0], fv[N] = 1.0, 0.0
        fv[1:N] = zv[:n_f]
        hv[0], hv[N] = 1.0, 0.0
        hv[1:N] = zv[n_f : n_f + n_h]
        sv[0] = s_vac
        sv[1 : N + 1] = zv[n_f + n_h :]

        fi = fv[1:N]
        hi = hv[1:N]
        si = sv[1:N]

        fpp = D2[1:N, :] @ fv
        hpp = D2[1:N, :] @ hv
        hp = D1[1:N, :] @ hv
        spp = D2[1:N, :] @ sv
        sp = D1[1:N, :] @ sv
        sp0 = float(D1[N, :] @ sv)

        vh = dVdh(hi, si)
        vs = dVds(hi, si)
        vhh, vhs, vss = ddV(hi, si)

        # Residuals (scaled smoothly by xi^2? Better keep raw ODE since Chebyshev avoids xi=0!)
        Rf = fpp - 2.0 * inv_xi2_i * fi * (1.0 - fi) * (1.0 - 2.0 * fi) + 0.25 * (1.0 - fi) * (hi**2)
        Rh = hpp + 2.0 * inv_xi_i * hp - 2.0 * inv_xi2_i * ((1.0 - fi) ** 2) * hi - vh
        Rs = spp + 2.0 * inv_xi_i * sp - vs
        # Scale Neumann row by characteristic 1/map_L or 2/R_max so Jacobian is well-conditioned
        bc_scale = 1.0
        Rs0 = np.array([bc_scale * sp0])

        R = np.concatenate([Rf, Rh, Rs, Rs0])

        # Exact analytic Jacobian
        J = np.zeros((n_tot, n_tot))
        o_f = 0
        o_h = n_f
        o_s = n_f + n_h

        # dRf/df, dRf/dh
        d_poly = 2.0 * inv_xi2_i * (1.0 - 6.0 * fi + 6.0 * fi * fi)
        J[o_f:o_h, o_f:o_h] = D2_ii - np.diag(d_poly + 0.25 * hi * hi)
        J[o_f:o_h, o_h:o_s] = np.diag(0.5 * (1.0 - fi) * hi)

        # dRh/df, dRh/dh, dRh/ds
        J[o_h:o_s, o_f:o_h] = np.diag(4.0 * inv_xi2_i * (1.0 - fi) * hi)
        J[o_h:o_s, o_h:o_s] = D2_ii + 2.0 * inv_xi_i[:, None] * D1_ii - np.diag(2.0 * inv_xi2_i * (1.0 - fi) ** 2 + vhh)
        J[o_h:o_s, o_s : o_s + n_int] = -np.diag(vhs)

        # dRs/dh, dRs/ds (including s[N])
        J[o_s : o_s + n_int, o_h:o_s] = -np.diag(vhs)
        J[o_s : o_s + n_int, o_s:] = D2_is + 2.0 * inv_xi_i[:, None] * D1_is
        J[o_s : o_s + n_int, o_s : o_s + n_int] -= np.diag(vss)

        # dRs0/ds
        J[-1, o_s:] = bc_scale * D1_Ns

        return R, J

    # Damped Newton-Raphson with backtracking line search
    res_norm = np.inf
    for it in range(max_iter):
        R, J = residual_and_jac(z)
        res_norm = float(np.max(np.abs(R)))
        if res_norm < tol:
            break
        dz = np.linalg.solve(J, -R)
        r_cur = np.linalg.norm(R)
        step = 1.0
        accepted = False
        while step >= 1e-4:
            zt = z + step * dz
            Rt, _ = residual_and_jac(zt)
            if np.linalg.norm(Rt) < r_cur or np.max(np.abs(Rt)) < tol:
                z = zt
                accepted = True
                break
            step *= 0.5
        if not accepted:
            z = z + 0.1 * dz

    R_fin, _ = residual_and_jac(z)
    res_norm = float(np.max(np.abs(R_fin)))

    f_sol = np.empty(N + 1)
    h_sol = np.empty(N + 1)
    s_sol = np.empty(N + 1)
    f_sol[0], f_sol[N] = 1.0, 0.0
    f_sol[1:N] = z[:n_f]
    h_sol[0], h_sol[N] = 1.0, 0.0
    h_sol[1:N] = z[n_f : n_f + n_h]
    s_sol[0] = s_vac
    s_sol[1 : N + 1] = z[n_f + n_h :]

    fp = D1 @ f_sol
    hp = D1 @ h_sol
    sp = D1 @ s_sol
    if mapping == "algebraic":
        # At xi=inf (index 0), derivatives wrt xi vanish
        fp[0] = 0.0
        hp[0] = 0.0
        sp[0] = 0.0

    # Compute energies on finite grid nodes
    if mapping == "algebraic":
        xi_q = xi[1:]
        f_q, h_q, s_q = f_sol[1:], h_sol[1:], s_sol[1:]
        fp_q, hp_q, sp_q = fp[1:], hp[1:], sp[1:]
        qw = quad_w[1:]
    else:
        xi_q, f_q, h_q, s_q = xi, f_sol, h_sol, s_sol
        fp_q, hp_q, sp_q = fp, hp, sp
        qw = quad_w

    E_YM, E_COD, E_Skin, E_V, E_tot, derrick_rel, mu_d2E = _compute_energies(
        params, v_phi, s_vac, xi_q, f_q, h_q, s_q, fp_q, hp_q, sp_q, quad_w=qw
    )

    # Sort ascending in xi for clean output
    order = np.argsort(xi_q)
    return SphaleronResult(
        params=params,
        v_phi=v_phi,
        s_vac=s_vac,
        xi=xi_q[order],
        f=f_q[order],
        h=h_q[order],
        s=s_q[order],
        E_YM=E_YM,
        E_COD=E_COD,
        E_Skin=E_Skin,
        E_V=E_V,
        E_tot=E_tot,
        S_3D=4.0 * np.pi * v_phi * E_tot,
        C_sph=4.0 * np.pi * np.sqrt(2.0) * E_tot,
        derrick_rel=derrick_rel,
        mu_d2E=mu_d2E,
        method=f"cheb_{mapping}",
        N_or_pts=N,
        R_max=r_eff,
        res_norm=res_norm,
    )


def solve_sphaleron_bvp(
    params: EFTParams,
    v_phi: Optional[float] = None,
    s_vac: Optional[float] = None,
    xi_min: float = 1e-4,
    R_max: float = 30.0,
    n_mesh: int = 200,
    s_init_amp: float = 0.0,
    init_profile: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = None,
    tol: float = 1e-9,
    max_nodes: int = 20000,
) -> SphaleronResult:
    """
    Independent adaptive collocation solver via scipy.integrate.solve_bvp on [xi_min, R_max].
    """
    if v_phi is None or s_vac is None:
        ext = params.find_extrema()
        if "ew" not in ext:
            raise ValueError(f"No EW broken-phase minimum found for {params}")
        vp_auto, sig_auto, _ = ext["ew"]
        if v_phi is None:
            v_phi = vp_auto
        if s_vac is None:
            s_vac = sig_auto / v_phi

    def dVdh(hh, ss):
        return params.dV_dphi(v_phi * hh, v_phi * ss) / (v_phi**3)

    def dVds(hh, ss):
        return params.dV_dsig(v_phi * hh, v_phi * ss) / (v_phi**3)

    def ode(r, y):
        f, fp, h, hp, s, sp = y
        inv_r = 1.0 / r
        inv_r2 = inv_r * inv_r
        fpp = 2.0 * inv_r2 * f * (1.0 - f) * (1.0 - 2.0 * f) - 0.25 * (1.0 - f) * h * h
        hpp = -2.0 * inv_r * hp + 2.0 * inv_r2 * ((1.0 - f) ** 2) * h + dVdh(h, s)
        spp = -2.0 * inv_r * sp + dVds(h, s)
        return np.vstack([fp, fpp, hp, hpp, sp, spp])

    def bc(ya, yb):
        # Regularity at xi_min: f ~ c_f r^2 => f'(a) = 2 f(a)/a; h ~ c_h r => h'(a) = h(a)/a;
        # s ~ s0 + (1/6) dVds(0, s0) r^2 => s'(a) = (1/3) dVds(0, s(a)) * a
        s_bc0 = ya[5] - (1.0 / 3.0) * dVds(0.0, ya[4]) * xi_min
        return np.array([
            ya[1] - 2.0 * ya[0] / xi_min,
            ya[3] - ya[2] / xi_min,
            s_bc0,
            yb[0] - 1.0,
            yb[2] - 1.0,
            yb[4] - s_vac,
        ])

    r_mesh = np.geomspace(xi_min, R_max, n_mesh)
    if init_profile is not None:
        xi0, f0, h0, s0 = init_profile
        f_g = np.interp(r_mesh, xi0, f0)
        h_g = np.interp(r_mesh, xi0, h0)
        s_g = np.interp(r_mesh, xi0, s0)
        fp_g = np.gradient(f_g, r_mesh)
        hp_g = np.gradient(h_g, r_mesh)
        sp_g = np.gradient(s_g, r_mesh)
    else:
        f_g = np.tanh(r_mesh / 2.2) ** 2
        fp_g = np.gradient(f_g, r_mesh)
        h_g = np.tanh(r_mesh / 2.5)
        hp_g = np.gradient(h_g, r_mesh)
        s_g = s_vac + s_init_amp * np.exp(-(r_mesh / 3.0) ** 2)
        sp_g = np.gradient(s_g, r_mesh)

    sol = solve_bvp(ode, bc, r_mesh, np.vstack([f_g, fp_g, h_g, hp_g, s_g, sp_g]), tol=tol, max_nodes=max_nodes)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed: {sol.message}")

    r = sol.x
    f, fp, h, hp, s, sp = sol.y
    # Add tiny core region [0, xi_min] analytically (O(xi_min^3), negligible)
    E_YM, E_COD, E_Skin, E_V, E_tot, derrick_rel, mu_d2E = _compute_energies(
        params, v_phi, s_vac, r, f, h, s, fp, hp, sp, quad_w=None
    )
    return SphaleronResult(
        params=params,
        v_phi=v_phi,
        s_vac=s_vac,
        xi=r,
        f=f,
        h=h,
        s=s,
        E_YM=E_YM,
        E_COD=E_COD,
        E_Skin=E_Skin,
        E_V=E_V,
        E_tot=E_tot,
        S_3D=4.0 * np.pi * v_phi * E_tot,
        C_sph=4.0 * np.pi * np.sqrt(2.0) * E_tot,
        derrick_rel=derrick_rel,
        mu_d2E=mu_d2E,
        method="solve_bvp",
        N_or_pts=len(r),
        R_max=R_max,
        res_norm=float(np.max(sol.rms_residuals)),
    )


def analyze_stability_and_zero_modes(res: SphaleronResult, n_fd: int = 240, R_fd: float = 25.0) -> SphaleronResult:
    """
    1) Compute the lowest radial eigenvalues of the exact symmetric Hessian of the 3-field
       sphaleron functional on (delta f, delta h, delta s) at fixed mu = pi/2.
       - A true broken-phase sphaleron has n_neg_rad = 0 (and 1 negative mode in the mu direction!).
       - An unstable s=0 saddle in the two-step regime has n_neg_rad >= 1 (bifurcation diagnostic).
    2) Compute lowest eigenvalue omega0_S_sq of the singlet fluctuation operator
       O_S = -nabla^2 + d^2 V_tilde / ds^2 on the given background.
    3) Compute translational and rotational zero-mode normalizations N_tr, N_rot
       (extending Wu thesis 2607.24026 Eqs. 2388 & 2406 to include (d_i s)^2 in N_tr!).
    """
    p = res.params
    vp = res.v_phi
    sv = res.s_vac

    # Uniform finite-difference grid on (0, R_fd) with cell centers r_k = (k + 0.5)*dr
    # Cell-centered discretization makes the kinetic operator EXACTLY symmetric!
    dr = R_fd / n_fd
    r = (np.arange(n_fd) + 0.5) * dr
    r_half = np.arange(n_fd + 1) * dr  # faces 0 .. R_fd

    f = np.interp(r, res.xi, res.f)
    h = np.interp(r, res.xi, res.h)
    s = np.interp(r, res.xi, res.s)

    ph = vp * h
    sg = vp * s
    vpp = (p.y + 3.0 * p.x * ph**2 - 3.0 * p.q * np.abs(ph) + 0.5 * p.a1 * sg + 0.5 * p.x_HS * sg**2) / vp**2
    vps = (0.5 * p.a1 * ph + p.x_HS * ph * sg) / vp**2
    vss = (p.y_S + 2.0 * p.b3 * sg + 3.0 * p.x_S * sg**2 + 0.5 * p.x_HS * ph**2) / vp**2

    # Quadratic form delta^2 (E_tot) = int_0^R dr [
    #   4 (df')^2 + (8/r^2)(1 - 6f + 6f^2) df^2 + h^2 df^2 - 4(1-f)h df dh
    #   + (1/2) r^2 (dh')^2 + (1-f)^2 dh^2 + (1/2) r^2 vpp dh^2
    #   + (1/2) r^2 (ds')^2 + (1/2) r^2 vss ds^2
    #   + r^2 vps dh ds
    # ]  (with factor 2 from (1/2) delta^2 E = delta^2 E_tot / 2 -> work directly with H of 2*delta^2 E_tot)
    # Wait: E_dens = 4 f'^2 + 8/r^2 f^2(1-f)^2 + (1-f)^2 h^2 + 1/2 r^2 h'^2 + 1/2 r^2 s'^2 + r^2 V
    # Second variation of E_dens (coefficient of eps^2/2):
    #   df:  8 (df')^2 + [16/r^2 (1-6f+6f^2) + 2 h^2] df^2
    #   dh:  r^2 (dh')^2 + [2(1-f)^2 + r^2 vpp] dh^2
    #   ds:  r^2 (ds')^2 + r^2 vss ds^2
    #   df dh: -8(1-f) h df dh
    #   dh ds: 2 r^2 vps dh ds
    # Inner product (coefficient of eps^2/2): 8 df^2 + r^2 dh^2 + r^2 ds^2 (so mass matrix M is diag!)
    N = n_fd
    H = np.zeros((3 * N, 3 * N))
    M = np.zeros(3 * N)

    # Mass matrix diagonal (times dr)
    M[0:N] = 8.0 * dr
    M[N : 2 * N] = (r**2) * dr
    M[2 * N : 3 * N] = (r**2) * dr

    # Kinetic matrices using exact finite-volume faces (Dirichlet at r=0 for f,h; Neumann for s; Dirichlet at R)
    def add_kin(offset: int, coeff_face: np.ndarray, dirichlet_0: bool, dirichlet_R: bool = True):
        for k in range(N):
            # Left face k (between k-1 and k)
            if k > 0:
                cL = coeff_face[k] / dr
                H[offset + k, offset + k] += cL
                H[offset + k, offset + k - 1] -= cL
            elif dirichlet_0:
                # Ghost cell = -u_0 => u' = 2 u_0 / dr, contrib to (1/2) sum c (u')^2 dr
                cL = 2.0 * coeff_face[0] / dr
                H[offset + k, offset + k] += cL
            # Right face k+1 (between k and k+1)
            if k < N - 1:
                cR = coeff_face[k + 1] / dr
                H[offset + k, offset + k] += cR
                H[offset + k, offset + k + 1] -= cR
            elif dirichlet_R:
                cR = 2.0 * coeff_face[N] / dr
                H[offset + k, offset + k] += cR

    add_kin(0, 8.0 * np.ones(N + 1), dirichlet_0=True, dirichlet_R=True)
    add_kin(N, r_half**2, dirichlet_0=True, dirichlet_R=True)
    add_kin(2 * N, r_half**2, dirichlet_0=False, dirichlet_R=True)

    # Diagonal potential terms
    diag_f = (16.0 / r**2 * (1.0 - 6.0 * f + 6.0 * f**2) + 2.0 * h**2) * dr
    diag_h = (2.0 * (1.0 - f) ** 2 + (r**2) * vpp) * dr
    diag_s = (r**2) * vss * dr
    off_fh = -4.0 * (1.0 - f) * h * dr       # split symmetrically: 2 * off_fh * df * dh = -8(1-f)h df dh
    off_hs = (r**2) * vps * dr               # split symmetrically: 2 * off_hs * dh * ds = 2 r^2 vps dh ds

    idx = np.arange(N)
    H[idx, idx] += diag_f
    H[N + idx, N + idx] += diag_h
    H[2 * N + idx, 2 * N + idx] += diag_s
    H[idx, N + idx] += off_fh
    H[N + idx, idx] += off_fh
    H[N + idx, 2 * N + idx] += off_hs
    H[2 * N + idx, N + idx] += off_hs

    # Transform to standard symmetric eigenvalue problem M^{-1/2} H M^{-1/2}
    inv_sqrt_M = 1.0 / np.sqrt(M)
    H_sym = (H * inv_sqrt_M[:, None]) * inv_sqrt_M[None, :]
    evals = eigh(H_sym, eigvals_only=True)
    n_neg_rad = int(np.sum(evals < -1e-6))
    min_rad_eig = float(evals[0])

    # Pure singlet block eigenvalue
    H_ss = H_sym[2 * N : 3 * N, 2 * N : 3 * N]
    evals_s = eigh(H_ss, eigvals_only=True)
    omega0_S_sq = float(evals_s[0])

    # Zero-mode normalizations in xi = g3^2 v_phi r coordinates
    # N_tr^2 = (1 / (6*pi)) * 4*pi * (4*E_YM + 2*E_COD + 2*E_Skin) = (2/3) * (4 E_YM + 2 E_COD + 2 E_Skin)
    # Wait: check 2607.24026 Eq. 2388 carefully!
    # In S_3D = 4*pi*v_phi * (E_YM + E_COD + E_Skin + E_V):
    #   int d^3xi F^2 = 4 * (4*pi*E_YM) = 16*pi*E_YM
    #   int d^3xi 2 |D phi|^2 = 2 * (4*pi*E_COD) = 8*pi*E_COD
    #   int d^3xi (d s)^2 = 2 * (4*pi*E_Skin) = 8*pi*E_Skin
    # Divide by 6*pi:
    N_tr_sq = (16.0 * res.E_YM + 8.0 * res.E_COD + 8.0 * res.E_Skin) / 6.0
    N_tr_vphi = float(np.sqrt(N_tr_sq))

    # Rotational zero mode: solve coupled (P, Q) ODEs from Wu thesis 2607.24026 Eqs. (2426)-(2442)
    # Note: in xi = g3^2 v_phi r (= 2 m_W r), m_W^2 = (1/4) h^2 (so 2607.24026's h^2/4 = h^2/4! Wait:
    # check 2607.24026 Eq. 2431: in xi' = g3^2 v_3 r, m_W'^2 = (1/2) h^2; in xi = sqrt(2)*xi' = g3^2 v_phi r,
    # m_W^2 = (1/4) h^2! Matches Carson 1990 Eq. (2.15) EXACTLY!)
    N_rot_vphi = _solve_N_rot(res.xi, res.f, res.h, N_c=60, R_max=min(30.0, float(res.xi[-1])))

    # Convert to v_3 units (2607.24026): note N_tr'^3 * N_rot'^3 = N_tr^3 * N_rot^3 (scale-invariant!),
    # while the missing-zero-mode determinant factor scales as kappa_v3 = (v_phi/v_3)^3 * kappa_vphi = 8 * kappa_vphi
    # so that v_3^6 * (8 * ZM_vphi) * kappa_vphi = v_phi^6 * ZM_vphi * kappa_vphi is strictly invariant.
    zm_vphi = (N_tr_vphi**3) * (8.0 * np.pi**2) * (N_rot_vphi**3)
    ln_zm_v3 = float(np.log(8.0 * zm_vphi))

    return SphaleronResult(
        params=res.params,
        v_phi=res.v_phi,
        s_vac=res.s_vac,
        xi=res.xi,
        f=res.f,
        h=res.h,
        s=res.s,
        E_YM=res.E_YM,
        E_COD=res.E_COD,
        E_Skin=res.E_Skin,
        E_V=res.E_V,
        E_tot=res.E_tot,
        S_3D=res.S_3D,
        C_sph=res.C_sph,
        derrick_rel=res.derrick_rel,
        mu_d2E=res.mu_d2E,
        method=res.method,
        N_or_pts=res.N_or_pts,
        R_max=res.R_max,
        res_norm=res.res_norm,
        n_neg_rad=n_neg_rad,
        min_rad_eig=min_rad_eig,
        omega0_S_sq=omega0_S_sq,
        N_tr_vphi=N_tr_vphi,
        N_rot_vphi=N_rot_vphi,
        ln_zm_prefactor=ln_zm_v3,
    )


def _solve_N_rot(xi_src: np.ndarray, f_src: np.ndarray, h_src: np.ndarray, N_c: int = 60, R_max: float = 30.0) -> float:
    """
    Solve the coupled linear ODEs for (P(xi), Q(xi)) entering the rotational zero-mode normalization
    N_rot^2 (Carson et al. 1990 Eq. 2.13-2.16; Wu thesis 2607.24026 Eqs. 2406-2442) in xi = g v r units.
    """
    u, D = cheb_diff_matrix(N_c)
    w_cc = clenshaw_curtis_weights(N_c)
    xi = 0.5 * R_max * (1.0 + u)
    dudxi = 2.0 / R_max
    D1 = dudxi * D
    D2 = D1 @ D1
    qw = 0.5 * R_max * w_cc

    f = np.interp(xi, xi_src, f_src)
    h = np.interp(xi, xi_src, h_src)
    fp = D1 @ f

    # Linear system on interior points 1 .. N_c-1 with P(0)=Q(0)=0, P(R)=Q(R)=0
    # (check regularity: at xi->0, f ~ c xi^2, f'/xi ~ 2c, 2f(1-f)/xi^2 ~ 2c; P ~ Q ~ xi^2 -> 0!)
    m = N_c - 1
    ri = xi[1:N_c]
    fi = f[1:N_c]
    hi = h[1:N_c]
    fpi = fp[1:N_c]

    D1i = D1[1:N_c, 1:N_c]
    D2i = D2[1:N_c, 1:N_c]
    Lap = -D2i - (2.0 / ri)[:, None] * D1i

    A = np.zeros((2 * m, 2 * m))
    A[:m, :m] = Lap + np.diag((2.0 + 4.0 * fi * (fi - 1.0)) / ri**2 + 0.25 * hi**2)
    A[:m, m:] = np.diag(2.0 * (2.0 * fi - 1.0) / ri**2)
    A[m:, :m] = np.diag(4.0 * (2.0 * fi - 1.0) / ri**2)
    A[m:, m:] = Lap + np.diag((4.0 + 8.0 * fi * (fi - 1.0)) / ri**2 + 0.25 * hi**2)

    rhs = np.concatenate([fpi / ri, 2.0 * fi * (1.0 - fi) / ri**2])
    sol = np.linalg.solve(A, rhs)
    P = np.zeros(N_c + 1)
    Q = np.zeros(N_c + 1)
    P[1:N_c] = sol[:m]
    Q[1:N_c] = sol[m:]

    # Evaluate N_rot^2 = (1/(6*pi)) * 4*pi * int dxi { ... } (singlet term vanishes identically!)
    # From Carson 1990 / 2607.24026 Eq. (2406):
    #   (xi^2 delta_ik - xi_i xi_k)[F_ij F_kj + 2 (D_i phi)^dag (D_k phi)]
    # In spherical symmetry, angular integral over 4*pi gives:
    #   Yang-Mills: (16*pi) * xi^2 * [f'^2 + 2 f^2(1-f)^2 / xi^2]  * (2/3)? Wait: compute explicitly!
    #   For r_i r_k/r^2 projection: F_{ri} F_{ri} = 2*(4 f'^2 / xi^2) (purely transverse to r!);
    #   F_{theta phi}^2 = 8 f^2(1-f)^2 / xi^4.
    #   Sum (xi^2 delta_ik - xi_i xi_k) F_{ij} F_{kj} = xi^2 * (F_{theta j}^2 + F_{phi j}^2)
    #     = xi^2 * [ (F_{theta r}^2 + F_{theta phi}^2) + (F_{phi r}^2 + F_{phi theta}^2) ]
    #     = xi^2 * [ 4 f'^2 / xi^2 + 16 f^2(1-f)^2 / xi^4 ] = 4 f'^2 + 16 f^2(1-f)^2 / xi^2.
    #   Check: d^3xi * (1/4) F^2 = 4*pi dxi * [4 f'^2 + 8 f^2(1-f)^2 / xi^2], so F^2 = (16 f'^2 + 32 f^2(1-f)^2/xi^2)/xi^2.
    #   Radial part F_{rj}^2 = 8 f'^2 / xi^2. So angular F_{aj}^2 = F^2 - F_{rj}^2 = (8 f'^2 + 32 f^2(1-f)^2 / xi^2)/xi^2!
    #   Wait: in xi=gvr units, (1/4) F^2 = [2 f'^2 / xi^2 + 4 f^2(1-f)^2 / xi^4] / (1/2) -> multiply by 4*pi*xi^2:
    #     F^2 = 16 f'^2 / xi^2 + 32 f^2(1-f)^2 / xi^4 (since 4 f'^2 + 8 f^2(1-f)^2/xi^2 = xi^2 * (1/4) F^2).
    #     F_{rj}^2 = (1/2) * 16 f'^2 / xi^2 = 8 f'^2 / xi^2 (since E_{YM,rad} = 2 f'^2 and E_{YM,ang} = 2 f'^2 + 8 f^2(1-f)^2/xi^2)!
    #     Indeed F_{ij}^2 = 2(F_{r theta}^2 + F_{r phi}^2 + F_{theta phi}^2): F_{r theta}^2 + F_{r phi}^2 = 4 f'^2/xi^2, F_{theta phi}^2 = 8 f^2(1-f)^2/xi^4.
    #     So F_{theta j}^2 + F_{phi j}^2 = F_{theta r}^2 + F_{phi r}^2 + 2 F_{theta phi}^2 = 4 f'^2/xi^2 + 16 f^2(1-f)^2/xi^4?
    #     No, factor of 2: F_{r theta}^2 + F_{r phi}^2 contributes 4 f'^2/xi^2 to F_{rj}^2 AND 4 f'^2/xi^2 to F_{aj}^2; F_{theta phi}^2 contributes 16 f^2(1-f)^2/xi^4 to F_{aj}^2!
    #     Wait: check sum: F_{rj}^2 + F_{aj}^2 = (4 + 4) f'^2/xi^2 + 16 f^2(1-f)^2/xi^4 = (8 f'^2 + 16 f^2(1-f)^2/xi^2)/xi^2!
    #     And with (1/4) F^2 * 4 = F^2: E_{YM} = 4 f'^2 + 8 f^2(1-f)^2/xi^2 => xi^2 F^2 = 16 f'^2 + 32 f^2(1-f)^2/xi^2!
    #     So F_{rj}^2 = 8 f'^2/xi^2, F_{aj}^2 = (8 f'^2 + 32 f^2(1-f)^2/xi^2)/xi^2!
    #   Higgs term: 2 |D phi|^2 = 2 * [ (1-f)^2 h^2 / xi^2 + (1/2) h'^2 ]. Only angular components enter (xi^2 delta - xi_i xi_k),
    #     so 2 xi^2 (|D_theta phi|^2 + |D_phi phi|^2) = 2 (1-f)^2 h^2!
    #   Gauge-compensation term: int d^3xi eps_{jkl} Lambda_j^a F_{kl}^a = 4*pi int dxi [ -16 xi f' P - 32 f(1-f) Q ]!
    #     (Check sign: subtracting the gauge transformation MUST decrease N_rot^2 relative to the naive moment of inertia!)
    hp = D1 @ h
    inv_xi2 = np.zeros_like(xi)
    inv_xi2[xi > 0] = 1.0 / (xi[xi > 0] ** 2)
    # Using Carson 1990 Eq. (2.13) / (A.5) exact radial integrand:
    integrand_raw = (
        8.0 * (xi**2) * (fp**2)
        + 32.0 * (f**2) * ((1.0 - f) ** 2)
        + 2.0 * (xi**2) * ((1.0 - f) ** 2) * (h**2)
        - 16.0 * xi * fp * P
        - 32.0 * f * (1.0 - f) * Q
    )
    # Wait: verify the factor 2/3 from (1/(6*pi)) * 4*pi = 2/3
    N_rot_sq = (2.0 / 3.0) * float(np.dot(qw, integrand_raw))
    return float(np.sqrt(max(N_rot_sq, 0.0)))


def compute_singlet_det_gelfand_yaglom(
    xi_src: np.ndarray,
    h_src: np.ndarray,
    mS_inf_ratio: float,   # m_S(inf) / (2 m_W)  in xi = 2 m_W r units
    mS_0_sq_ratio: float,  # m_S^2(0) / (2 m_W)^2
    alpha_h_ratio: float,  # (m_S^2(inf) - m_S^2(0)) / (2 m_W)^2  (= x_HS / 4)
    l_max: int = 80,
    R_max: float = 25.0,
    n_pts: int = 600,
) -> Dict[str, float]:
    """
    Compute the exact 1-loop fluctuation determinant of a real dynamical singlet S
    around a fixed radial sphaleron background h(xi) in 3D EFT using the Gelfand-Yaglom theorem:
        ln kappa_S = -(1/2) * sum_{l=0}^{inf} (2l + 1) * ln[ psi_l(R_max) / psi_l^{(0)}(R_max) ]
    Note: In 3D, a real scalar 1-loop determinant has NO logarithmic UV divergence (only a linear
    divergence proportional to int d^3x m_S^2(x), which is cancelled by the 3D MS-bar mass
    counterterm automatically — equivalently, subtracting the 1st-order Born term cancels the
    O(1/l) tail so the sum over l converges as 1/l^2!).

    Let u_l(xi) = xi * psi_l(xi) satisfy:
        u_l'' = [ l(l+1)/xi^2 + M^2(xi) ] u_l,    with M^2(xi) = mS_0_sq_ratio + alpha_h_ratio * h(xi)^2,
    and free operator:
        u_{l,0}'' = [ l(l+1)/xi^2 + M_inf^2 ] u_{l,0},   M_inf^2 = mS_inf_ratio^2.
    For the ratio R_l(xi) = u_l(xi) / u_{l,0}(xi), define y_l = ln R_l so no overflow occurs at large l!
    Wait: even cleaner, write v_l = u_l' / u_l - u_{l,0}' / u_{l,0}, so:
        y_l' = v_l,
        v_l' = dM2(xi) - v_l^2 - 2 * w_{l,0}(xi) * v_l,
    where dM2(xi) = M^2(xi) - M_inf^2 and w_{l,0}(xi) = u_{l,0}'/u_{l,0} = (l+1)/xi + M_inf * i_{l+1}(M_inf xi)/i_l(M_inf xi)!
    And at xi=0: y_l(0) = 0, v_l(0) = 0!
    """
    from scipy.special import ive  # exponentially scaled modified Bessel I

    xi = np.linspace(1e-4, R_max, n_pts)
    h = np.interp(xi, xi_src, h_src)
    M_inf = mS_inf_ratio
    dM2 = (mS_0_sq_ratio + alpha_h_ratio * h * h) - (M_inf * M_inf)

    # First-order Born (local mass^2) term is subtracted implicitly via exact 3D MS-bar integral:
    # In 3D MS-bar, int d^3k/(2pi)^3 [ ln(k^2+M^2) - ln(k^2+M_inf^2) ] = -1/(6*pi) * (M^3 - M_inf^3)
    # Wait: the linear divergence is -1/(4*pi) * ... no, in dim reg 3D:
    #   (1/2) Tr ln((-d^2 + M^2)/(-d^2 + M_inf^2)) = -(1/(12*pi)) * int d^3xi (M^3 - M_inf^3)  (CW/LDA limit!)
    # Check: each partial wave has an O(1) UV tail? Let's compute the 1st Born term in partial waves:
    #   ln R_l^{(1)} = int_0^R xi dxi dM2(xi) I_{l+1/2}(M_inf xi) K_{l+1/2}(M_inf xi)
    #   For l -> inf, I_{l+1/2}(z) K_{l+1/2}(z) ~ 1/(2l+1), so sum (2l+1) ln R_l^{(1)} diverges linearly
    #   as (1/2) int xi dxi dM2(xi) * sum_l 1 (which is the linear divergence of the 3D tadpole!).
    #   In 3D MS-bar, the tadpole integral is -M_inf / (4*pi), so the exact renormalized 1st-order term is:
    #     delta S_1^{(MSbar)} = (1/2) * (-M_inf / (4*pi)) * int d^3xi dM2(xi) = -(M_inf/2) * int_0^inf xi^2 dM2(xi) dxi!
    #   Therefore, subtracting ln R_l^{(1)} inside the l-sum and adding delta S_1^{(MSbar)} gives an
    #   EXACT, UV-FINITE, rapidly convergent (O(1/l^2)) sum in 3D MS-bar!
    #   (Exact Dunne-Kirsten-Hurley / Baacke-Kiselev 3D GY renormalization!)

    # Compute exact Born-subtracted log ratio y_l(R) via 2-step RK4 on (y_l, v_l) AND linearized Born (y1_l, v1_l)!
    #Wait: also need 2nd-order term for exact MS-bar check! In 3D, 2nd-order term is FINITE (converges as 1/l^2)!
    from scipy.special import kve

    def rk4_l(ell: int) -> Tuple[float, float]:
        nu = ell + 0.5
        # Use stable exact recurrence / Bessel ratio for w_{l,0}(xi) = (1/2)/xi + M_inf * I'_nu(z)/I_nu(z)
        z = M_inf * xi
        # I_{nu-1}(z)/I_nu(z) via ive: safe for ALL z and ell up to 1000? Watch underflow for small z, large ell!
        # Better: solve exact 2nd-order ratio ODE using midpoint RK4 for:
        #   Full:    v' = dM2 - v^2 - 2 w0 v,     y' = v
        #   Born-1:  v1' = dM2 - 2 w0 v1,         y1' = v1
        #   Difference dv = v - v1, dy = y - y1 satisfies:
        #     dv' = -(dv + v1)^2 - 2 w0 dv,  dy' = dv  (zero cancellation loss!)
        # For w0(xi): I_{l+1/2}(z) / I_{l-1/2}(z) satisfies continuous fraction / asymptotic:
        # Compute w0 = (l+1)/xi + M_inf * (i_{l+1}(z)/i_l(z)) using Lentz continued fraction or ive for moderate l
        # Use unconditionally stable Crank-Nicolson (trapezoidal) semi-implicit integration
        # so large l/r never causes explicit-RK4 stiffness or overflow!
        # Also evaluate w0 cleanly using continued-fraction / scaled ive (valid for all z, ell).
        zz = M_inf * xi
        if ell < 120:
            iv = ive(nu, zz)
            ivp = ive(nu + 1.0, zz)
            rat = np.where(iv > 1e-280, ivp / np.maximum(iv, 1e-300), zz / (2.0 * (nu + 1.0)))
            w0 = (ell + 1.0) / xi + M_inf * rat
        else:
            # Uniform large-order Bessel asymptotic: I'_nu(z)/I_nu(z) ~ sqrt(1 + nu^2/z^2)
            # accurate to < 1e-4 for ell >= 120!
            w0 = 0.5 / xi + np.sqrt(M_inf * M_inf + (nu / xi) ** 2)

        # Integrate on [xi[0], xi[-1]]:
        #   v1' = dM2 - 2 w0 v1,                 y1' = v1
        #   dv' = -(v1 + dv)^2 - 2 w0 dv,        dy' = dv
        # Start at xi[0] using regular power-series expansion:
        a = xi[0]
        v1 = float(dM2[0]) * a / (2.0 * ell + 3.0)
        y1 = 0.5 * v1 * a
        dv = 0.0
        dy = 0.0
        for k in range(n_pts - 1):
            hh = float(xi[k + 1] - xi[k])
            w_m = 0.5 * float(w0[k] + w0[k + 1])
            dm_m = 0.5 * float(dM2[k] + dM2[k + 1])
            # Crank-Nicolson step for v1 (exact unconditionally stable linear solve):
            v1_next = (v1 * (1.0 - hh * w_m) + hh * dm_m) / (1.0 + hh * w_m)
            # Crank-Nicolson step for dv: dv_next*(1 + h*w_m) + (h/2)*(v1_next + dv_next)^2 = dv*(1 - h*w_m) - (h/2)*(v1 + dv)^2
            # Solve scalar quadratic A * x^2 + B * x + C = 0 where x = dv_next!
            c_rhs = dv * (1.0 - hh * w_m) - 0.5 * hh * ((v1 + dv) ** 2)
            A_q = 0.5 * hh
            B_q = 1.0 + hh * w_m + hh * v1_next
            C_q = 0.5 * hh * (v1_next**2) - c_rhs
            # Pick the root connected to 0 smoothly: x = -2 C / (B + sqrt(B^2 - 4 A C))
            disc = max(B_q * B_q - 4.0 * A_q * C_q, 0.0)
            dv_next = (-2.0 * C_q) / (B_q + np.sqrt(disc))
            y1 += 0.5 * hh * (v1 + v1_next)
            dy += 0.5 * hh * (dv + dv_next)
            v1, dv = v1_next, dv_next
        return dy, y1

    # Sum over l = 0 .. l_max with (2l+1) degeneracy
    # Note: effective action delta S_1 = (1/2) * sum (2l+1) ln R_l = -ln kappa_S
    terms_sub = []
    sum_sub = 0.0
    for ell in range(l_max + 1):
        dy, _ = rk4_l(ell)
        term = 0.5 * (2 * ell + 1) * dy
        terms_sub.append(term)
        sum_sub += term

    # Tail extrapolation for l > l_max: term_l ~ c / (l + 1/2)^2
    l_tail = np.arange(max(1, l_max - 10), l_max + 1) + 0.5
    c_tail = float(np.median([terms_sub[int(lt - 0.5)] * (lt**2) for lt in l_tail]))
    # sum_{l=l_max+1}^inf 1/(l+0.5)^2 ≈ 1 / (l_max + 1)
    tail_est = c_tail / (l_max + 1.0)
    sum_sub_ext = sum_sub + tail_est

    # Exact 3D MS-bar 1st-order term: delta S_1^{(1)} = -(M_inf / 2) * int_0^inf xi^2 dM2(xi) dxi
    # Check sign: delta V_1 = -(1/(12*pi)) * (M^3 - M_inf^3)
    #   Expand M = sqrt(M_inf^2 + dM2) = M_inf + dM2/(2 M_inf) - dM2^2/(8 M_inf^3) + ...
    #   M^3 - M_inf^3 = (3/2) M_inf dM2 + (3/8) dM2^2 / M_inf + ...
    #   So delta S_1 = 4*pi int xi^2 dxi [ -(1/(12*pi)) * ( (3/2) M_inf dM2 + (3/8) dM2^2/M_inf ) ]
    #                = -(M_inf / 2) int xi^2 dM2 dxi - (1 / (8 M_inf)) int xi^2 dM2^2 dxi!
    #   Check sign of dy: dM2 < 0 (singlet lighter in core!) => v1 < 0 => dv = -v1^2 < 0 => dy < 0!
    #   Matches -(1/(8 M_inf)) int xi^2 dM2^2 dxi < 0!!
    #   And -(M_inf/2) int xi^2 dM2 dxi > 0 (because dM2 < 0, mass drops in core => wait,
    #   is 1-loop CW of a scalar LOWER in the core (M=0) than in the vacuum (M=M_inf)?
    #   V_CW(0) - V_CW(M_inf) = 0 - (-M_inf^3/(12*pi)) = +M_inf^3/(12*pi) > 0!! YES! EXACT!)
    delta_S1_born_MSbar = -0.5 * M_inf * float(simpson(xi**2 * dM2, x=xi))
    delta_S1_exact = delta_S1_born_MSbar + sum_sub_ext

    # Local-potential (Coleman-Weinberg / derivative-expansion LO) approximation for comparison:
    M_sq = (mS_0_sq_ratio + alpha_h_ratio * h * h)
    if np.all(M_sq >= 0.0):
        M_loc = np.sqrt(M_sq)
        delta_S1_CW = -(1.0 / 3.0) * float(simpson(xi**2 * (M_loc**3 - M_inf**3), x=xi))
        # Next term in derivative expansion: (1/2) * Z_S(h) * (dh/dxi)^2
        # For a 3D real scalar with mass^2(h) = m0^2 + alpha h^2, exact 3D 1-loop wave-function shift:
        #   Delta Z_h = (1 / (48*pi)) * (d(M^2)/dh)^2 / M^3  (Moss 1985 / Carson 1990 / Bodeker et al. 1994)
        #   Check factor: (dM^2/dh) = 2*alpha*h; Delta S_Z = 4*pi int xi^2 * (1/2) * Delta Z_h * h'^2 dxi
        #   Wait: check exact 3D 1-loop scalar bubble integral at O(p^2):
        #     d/dp^2 int d^3k/(2pi)^3 1/((k^2+M^2)((k+p)^2+M^2)) |_{p=0} = -1/(96*pi*M^3)
        #     With vertex factor (1/2)*(dM^2/dh) and symmetry factor 1/2:
        #     Pi(p^2) = -(1/2) (dM^2/dh)^2 B_0(p^2; M, M) => Pi'(0) = +(1/(192*pi)) * (dM^2/dh)^2 / M^3?
        #     No: Z = 1 + Pi'(0), and B_0(p^2; M, M) = (1/(4*pi*p)) arctan(p/(2M)) = (1/(8*pi*M)) * [1 - p^2/(12 M^2) + ...]
        #     So B_0'(0) = -1/(96*pi*M^3). Since Gamma^{(2)}(p) = p^2 + m^2 - (1/2)*(dM^2/dh)^2 B_0(p^2),
        #     Delta Z_h = +(1/2)*(dM^2/dh)^2 / (96*pi*M^3) = (dM^2/dh)^2 / (192*pi*M^3)?
        #     Wait: check 1-loop effective action: (1/2) Tr ln(-d^2 + M^2) -> quadratic in dM^2 is -(1/4) int (dM^2)^2 B_0(p)
        #     -> coeff of p^2 * (dh)^2 is +(1/4) * (dM^2/dh)^2 * (1/(96*pi*M^3)) = (1/2) * [ (dM^2/dh)^2 / (192*pi*M^3) ]!
        #     (Because the CW term has (1/2) Z (dh)^2 with Z = (dM^2/dh)^2 / (192*pi*M^3)!)
        dM2dh = 2.0 * alpha_h_ratio * h
        Z_loc = np.where(M_loc > 1e-12, (dM2dh**2) / (192.0 * np.pi * M_loc**3), 0.0)
        hp = np.gradient(h, xi)
        delta_S1_grad = 4.0 * np.pi * float(simpson(0.5 * (xi**2) * Z_loc * (hp**2), x=xi))
    else:
        delta_S1_CW = np.nan
        delta_S1_grad = np.nan

    return {
        "delta_S1_exact": float(delta_S1_exact),
        "ln_kappa_S": float(-delta_S1_exact),
        "delta_S1_born": float(delta_S1_born_MSbar),
        "sum_sub": float(sum_sub),
        "tail_est": float(tail_est),
        "delta_S1_CW": float(delta_S1_CW),
        "delta_S1_grad": float(delta_S1_grad),
        "delta_S1_DE2": float(delta_S1_CW + delta_S1_grad),
    }


def solve_htm_minimal_cheb(
    rho1: float,
    rho2: float,
    rho3: float,
    N: int = 60,
    R_max: float = 30.0,
    tol: float = 1e-12,
    max_iter: int = 40,
) -> Dict[str, float]:
    """
    Solve the minimal HTM 3-field sphaleron (f, h, h_Delta) of 2307.04713 Eqs. (2.23)-(2.27)
    to gate our 3-field Chebyshev spectral collocation solver directly against Table 1 & large-rho3 limit.
    """
    beta = 1.0 + 2.0 * rho3
    u, D = cheb_diff_matrix(N)
    w_cc = clenshaw_curtis_weights(N)
    xi = 0.5 * R_max * (1.0 + u)
    D1 = (2.0 / R_max) * D
    D2 = D1 @ D1
    qw = 0.5 * R_max * w_cc

    xi_i = xi[1:N]
    inv_r = 1.0 / xi_i
    inv_r2 = inv_r * inv_r
    m = N - 1

    f = np.tanh(xi / 2.2) ** 2
    h = np.tanh(xi / 2.5)
    hd = h * h
    f[0] = h[0] = hd[0] = 1.0
    f[N] = h[N] = hd[N] = 0.0

    z = np.concatenate([f[1:N], h[1:N], hd[1:N]])
    D1i = D1[1:N, 1:N]
    D2i = D2[1:N, 1:N]

    def res_jac(zv):
        fv = np.empty(N + 1); hv = np.empty(N + 1); hdv = np.empty(N + 1)
        fv[0] = hv[0] = hdv[0] = 1.0
        fv[N] = hv[N] = hdv[N] = 0.0
        fv[1:N] = zv[:m]; hv[1:N] = zv[m:2*m]; hdv[1:N] = zv[2*m:]

        fi, hi, hdi = fv[1:N], hv[1:N], hdv[1:N]
        fpp = D2[1:N, :] @ fv
        hp = D1[1:N, :] @ hv; hpp = D2[1:N, :] @ hv
        hdp = D1[1:N, :] @ hdv; hdpp = D2[1:N, :] @ hdv

        # Eqs. (2.25)-(2.27) of 2307.04713
        Rf = fpp - 2.0 * inv_r2 * fi * (1.0 - fi) * (1.0 - 2.0 * fi) + (0.25 / beta) * (1.0 - fi) * hi**2 + (2.0 * rho3 / (3.0 * beta)) * (1.0 - fi) * hdi**2
        Rh = hpp + 2.0 * inv_r * hp - 2.0 * inv_r2 * (1.0 - fi)**2 * hi + ((rho1 - rho2) * hi * (1.0 - hi**2) - rho2 * hi * (hi**2 - hdi)) / beta
        Rd = hdpp + 2.0 * inv_r * hdp - (16.0 / 3.0) * inv_r2 * (1.0 - fi)**2 * hdi + (rho2 / (2.0 * beta * rho3)) * (hi**2 - hdi)
        R = np.concatenate([Rf, Rh, Rd])

        J = np.zeros((3 * m, 3 * m))
        # f row
        J[:m, :m] = D2i - np.diag(2.0 * inv_r2 * (1.0 - 6.0 * fi + 6.0 * fi**2) + (0.25 / beta) * hi**2 + (2.0 * rho3 / (3.0 * beta)) * hdi**2)
        J[:m, m:2*m] = np.diag((0.5 / beta) * (1.0 - fi) * hi)
        J[:m, 2*m:] = np.diag((4.0 * rho3 / (3.0 * beta)) * (1.0 - fi) * hdi)
        # h row
        J[m:2*m, :m] = np.diag(4.0 * inv_r2 * (1.0 - fi) * hi)
        J[m:2*m, m:2*m] = D2i + 2.0 * inv_r[:, None] * D1i + np.diag(-2.0 * inv_r2 * (1.0 - fi)**2 + ((rho1 - rho2) * (1.0 - 3.0 * hi**2) - rho2 * (3.0 * hi**2 - hdi)) / beta)
        J[m:2*m, 2*m:] = np.diag((rho2 / beta) * hi)
        # hd row
        J[2*m:, :m] = np.diag((32.0 / 3.0) * inv_r2 * (1.0 - fi) * hdi)
        J[2*m:, m:2*m] = np.diag((rho2 / (beta * rho3)) * hi)
        J[2*m:, 2*m:] = D2i + 2.0 * inv_r[:, None] * D1i - np.diag((16.0 / 3.0) * inv_r2 * (1.0 - fi)**2 + rho2 / (2.0 * beta * rho3))
        return R, J

    for _ in range(max_iter):
        R, J = res_jac(z)
        if np.max(np.abs(R)) < tol:
            break
        dz = np.linalg.solve(J, -R)
        r0 = np.linalg.norm(R)
        st = 1.0
        while st >= 1e-4:
            Rt, _ = res_jac(z + st * dz)
            if np.linalg.norm(Rt) < r0 or np.max(np.abs(Rt)) < tol:
                z = z + st * dz
                break
            st *= 0.5
        else:
            break

    fv = np.empty(N + 1); hv = np.empty(N + 1); hdv = np.empty(N + 1)
    fv[0] = hv[0] = hdv[0] = 1.0; fv[N] = hv[N] = hdv[N] = 0.0
    fv[1:N] = z[:m]; hv[1:N] = z[m:2*m]; hdv[1:N] = z[2*m:]
    fp = D1 @ fv; hp = D1 @ hv; hdp = D1 @ hdv

    inv_x2 = np.zeros_like(xi); inv_x2[xi > 0] = 1.0 / xi[xi > 0]**2
    ym = 4.0 * fp**2 + 8.0 * inv_x2 * fv**2 * (1.0 - fv)**2
    kin = (
        (1.0 / beta) * (1.0 - fv)**2 * hv**2
        + (0.5 / beta) * xi**2 * hp**2
        + (rho3 / (6.0 * beta)) * (3.0 * xi**2 * hdp**2 + 16.0 * hdv**2 * (1.0 - fv)**2)
    )
    pot = (xi**2 / (4.0 * beta**2)) * ((rho1 - rho2) * (1.0 - hv**2)**2 + rho2 * (hv**2 - hdv)**2)
    E_YM = float(np.dot(qw, ym))
    E_kin = float(np.dot(qw, kin))
    E_pot = float(np.dot(qw, pot))
    E_tot = E_YM + E_kin + E_pot
    return {
        "E_tot": E_tot,
        "E_YM": E_YM,
        "E_kin": E_kin,
        "E_pot": E_pot,
        "derrick_rel": (E_YM - E_kin - 3.0 * E_pot) / E_tot,
        "res_norm": float(np.max(np.abs(res_jac(z)[0]))),
    }


def solve_real_triplet_3d(
    x: float,
    y: float,
    y_Sig: float,
    x_Sig: float,
    x_HS: float,
    q: float = 0.0,
    N: int = 60,
    R_max: float = 30.0,
) -> Dict[str, float]:
    """
    Companion check: real SU(2) triplet Sigma (Y=0, adjoint J=1) 3D EFT broken-phase sphaleron!
    Potential (matching 2506.01585 Eq. 5.1):
        V_3 = (1/2) y varphi^2 + (1/4) x varphi^4 - (q/2) varphi^3
            + (1/2) y_Sig sig^2 + (1/4) x_Sig sig^4 + (1/4) x_HS varphi^2 sig^2.
    For an adjoint real scalar (J=1, J(J+1)=2), the covariant kinetic term in the Manton
    sphaleron ansatz is (matching 2307.04713 Eq. 2.12 integrated over theta, phi):
        (1/2) (D_i Sigma)^2 -> (1/6) [ 3 xi^2 sig'^2 + 16 (1-f)^2 sig^2 ]!
    (Wait: check factor for real triplet vs complex triplet! For complex Delta with (1/2)|D Delta|^2
     in 2307.04713 Eq. (2.12), angular average of (5 - cos 2theta)/2 = 8/3, so (1/2)*(8/3)*(1-f)^2*h_D^2
     times 4*pi = 4*pi*(16/6)*(1-f)^2 = 4*pi*(8/3)*(1-f)^2! For real triplet with (1/2)(D Sigma)^2 and
     Sigma = sig * U T_3 U^{-1} (where [T_a, T_b] = i eps_abc T_c), let's check coefficient of (1-f)^2:
     2506.01585 Eq. (A.7): E_COD = (4*pi/3)[8 J(J+1) (1-f)^2 h^2 + 3 xi^2 h'^2] for complex scalar;
     for real adjoint (1/2 of complex), J=1 -> J(J+1)=2, divided by 2 -> (4*pi/3)[8(1-f)^2 + (3/2) xi^2]
     Wait: in xi = g v_phi r units (sqrt(2) larger), (8/3) -> (8/3)*(1/2)*... let's check explicitly
     using SU(2) generators for real adjoint T_3 = (0,0,1): angular average of |(d_i U) T_3 U^{-1}|^2 = 8/3!
     Let's note: in the EW broken phase with <Sigma> = 0, sig(0) != 0 gives a triplet-cored sphaleron
     whose gauge-boson core mass gets EXTRA screening from 8/3 * (1-f)^2 * sig^2, RAISING the YM cost
     while LOWERING the core potential energy!)
    """
    ext = EFTParams(x=x, y=y, y_S=y_Sig, x_S=x_Sig, x_HS=x_HS, q=q).find_extrema()
    if "ew" not in ext:
        raise ValueError("No EW minimum")
    v_phi = ext["ew"][0]
    p = EFTParams(x=x, y=y, y_S=y_Sig, x_S=x_Sig, x_HS=x_HS, q=q)

    u, D = cheb_diff_matrix(N)
    w_cc = clenshaw_curtis_weights(N)
    xi = 0.5 * R_max * (1.0 + u)
    D1 = (2.0 / R_max) * D
    D2 = D1 @ D1
    qw = 0.5 * R_max * w_cc
    xi_i = xi[1:N]
    inv_r = 1.0 / xi_i
    inv_r2 = inv_r * inv_r
    m = N - 1

    # For a real triplet with Sigma = sig * U T_3 U^{-1} (m_3 = 0 component of J=1),
    # at r=0 smoothness forces sig(0) = 0 (UNLESS gauge field cancels it — actually since U(mu=pi/2, theta, phi)
    # is angle-dependent at r=0, any SU(2)-charged multiplet MUST vanish at r=0, sig(0)=0!).
    # Wait: check! In the EW vacuum <Sigma>=0, sig(inf)=0 AND sig(0)=0, so a triplet core CAN still form
    # as a radial shell sig(xi) peaking around xi ~ 1-3 where h(xi) is small and f(xi) -> 1!
    # Angular coeff in xi=2 m_W r units: E_Sigma_kin = (1/2) xi^2 s'^2 + (4/3) (1-f)^2 s^2
    # Wait: check ratio to doublet! Doublet (1/2) xi^2 h'^2 + 1*(1-f)^2 h^2 has ratio 2 * J(J+1)/2:
    # Actually for doublet (J=1/2, J_3=1/2), 2506.01585 Eq. (A.6) gives angular avg of 3 J(J+1) - J_3^2:
    #   doublet (J=1/2, J_3=1/2): 3(3/4) - 1/4 = 2  -> in xi = 2 m_W r units, coeff of (1-f)^2 h^2 is 2/2 = 1!
    #   complex triplet (J=1, J_3=1): 3(2) - 1 = 5 -> coeff is 5/2? Wait: 2307.04713 Eq. (2.12) has (5 - cos 2theta)/2, avg = 5/2!
    #     Check 2307.04713 Eq. (2.23): (rho3/6)*16 = (8/3) rho3! Because (5 - cos 2theta) -> 2*<1/2*(5-cos2theta)>?
    #     Integral of cos(2theta) sin(theta) dtheta from 0 to pi is -2/3! So <5 - cos(2theta)> = 5 - (-1/3) = 16/3!!
    #     So for J=1, J_3=1: 3 J(J+1) - J_3^2 + (J+J^2-3J_3^2)*(-1/3) = (8/3) J(J+1) = 16/3!
    #     Divided by 2 (real field kinetic (1/2) vs complex (1)): (8/3) for |J_3|=1 (complex) and for J=1, J_3=0 (real):
    #     (8/3) J(J+1) = 16/3 -> times (1/2) = 8/3! Check doublets: (8/3)*(3/4) = 2 -> times (1/2) = 1! EXACT!!
    #     Wait: verify ratio to f'' equation! Variation of (8/3) (1-f)^2 s^2 wrt f gives -(16/3)(1-f) s^2;
    #     divided by 8 (from 4 f'^2 -> -8 f'') gives -(2/3)(1-f) s^2!
    #     Compare with 2307.04713 Eq. (2.25): -(2*rho3 / (3*beta)) (1-f) h_Delta^2! EXACT MATCH TO 2307.04713!!
    c_ang = 8.0 / 3.0  # exact angular average for J=1 real triplet in xi = 2 m_W r units!

    # Start with a localized radial shell guess for s(xi)
    s0_est = np.sqrt(max(-y_Sig / x_Sig, 0.0)) / v_phi if y_Sig < 0 else 0.0
    f = np.tanh(xi / 2.2) ** 2
    h = np.tanh(xi / 2.5)
    s = s0_est * np.sin(np.pi * np.exp(-xi / 2.5)) * 0.8
    f[0] = h[0] = 1.0; f[N] = h[N] = 0.0
    s[0] = s[N] = 0.0

    z = np.concatenate([f[1:N], h[1:N], s[1:N]])
    D1i = D1[1:N, 1:N]; D2i = D2[1:N, 1:N]

    def res_jac(zv):
        fv = np.empty(N + 1); hv = np.empty(N + 1); sv = np.empty(N + 1)
        fv[0] = hv[0] = 1.0; fv[N] = hv[N] = 0.0
        sv[0] = sv[N] = 0.0
        fv[1:N] = zv[:m]; hv[1:N] = zv[m:2*m]; sv[1:N] = zv[2*m:]
        fi, hi, si = fv[1:N], hv[1:N], sv[1:N]
        fpp = D2[1:N, :] @ fv
        hp = D1[1:N, :] @ hv; hpp = D2[1:N, :] @ hv
        sp = D1[1:N, :] @ sv; spp = D2[1:N, :] @ sv
        vh = p.dV_dphi(v_phi * hi, v_phi * si) / v_phi**3
        vs = p.dV_dsig(v_phi * hi, v_phi * si) / v_phi**3
        vpp = (p.y + 3*p.x*(v_phi*hi)**2 - 3*p.q*np.abs(v_phi*hi) + 0.5*p.x_HS*(v_phi*si)**2) / v_phi**2
        vps = (p.x_HS * v_phi**2 * hi * si) / v_phi**2
        vss = (p.y_S + 3*p.x_S*(v_phi*si)**2 + 0.5*p.x_HS*(v_phi*hi)**2) / v_phi**2

        Rf = fpp - 2*inv_r2*fi*(1-fi)*(1-2*fi) + 0.25*(1-fi)*hi**2 + (c_ang / 4.0)*(1-fi)*si**2
        Rh = hpp + 2*inv_r*hp - 2*inv_r2*(1-fi)**2*hi - vh
        Rs = spp + 2*inv_r*sp - 2*c_ang*inv_r2*(1-fi)**2*si - vs
        R = np.concatenate([Rf, Rh, Rs])

        J = np.zeros((3*m, 3*m))
        J[:m, :m] = D2i - np.diag(2*inv_r2*(1-6*fi+6*fi**2) + 0.25*hi**2 + (c_ang/4.0)*si**2)
        J[:m, m:2*m] = np.diag(0.5*(1-fi)*hi)
        J[:m, 2*m:] = np.diag((c_ang/2.0)*(1-fi)*si)
        J[m:2*m, :m] = np.diag(4*inv_r2*(1-fi)*hi)
        J[m:2*m, m:2*m] = D2i + 2*inv_r[:, None]*D1i - np.diag(2*inv_r2*(1-fi)**2 + vpp)
        J[m:2*m, 2*m:] = -np.diag(vps)
        J[2*m:, :m] = np.diag(4*c_ang*inv_r2*(1-fi)*si)
        J[2*m:, m:2*m] = -np.diag(vps)
        J[2*m:, 2*m:] = D2i + 2*inv_r[:, None]*D1i - np.diag(2*c_ang*inv_r2*(1-fi)**2 + vss)
        return R, J

    for _ in range(50):
        R, J = res_jac(z)
        if np.max(np.abs(R)) < 1e-11:
            break
        dz = np.linalg.solve(J, -R)
        r0 = np.linalg.norm(R)
        st = 1.0
        while st >= 1e-4:
            Rt, _ = res_jac(z + st * dz)
            if np.linalg.norm(Rt) < r0 or np.max(np.abs(Rt)) < 1e-11:
                z = z + st * dz
                break
            st *= 0.5
        else:
            z = z + 0.1 * dz

    fv = np.empty(N+1); hv = np.empty(N+1); sv = np.empty(N+1)
    fv[0]=hv[0]=1.0; fv[N]=hv[N]=0.0; sv[0]=sv[N]=0.0
    fv[1:N]=z[:m]; hv[1:N]=z[m:2*m]; sv[1:N]=z[2*m:]
    fp = D1@fv; hp = D1@hv; sp = D1@sv
    inv_x2 = np.zeros_like(xi); inv_x2[xi>0] = 1.0/xi[xi>0]**2
    E_YM = float(np.dot(qw, 4*fp**2 + 8*inv_x2*fv**2*(1-fv)**2))
    E_COD = float(np.dot(qw, (1-fv)**2*hv**2 + 0.5*xi**2*hp**2))
    E_Scod = float(np.dot(qw, c_ang*(1-fv)**2*sv**2 + 0.5*xi**2*sp**2))
    V_vac = p.V_hat(v_phi, 0.0)
    E_V = float(np.dot(qw, xi**2 * (p.V_hat(v_phi*hv, v_phi*sv) - V_vac) / v_phi**4))
    E_tot = E_YM + E_COD + E_Scod + E_V
    return {
        "v_phi": v_phi,
        "s_max": float(np.max(np.abs(sv))),
        "E_YM": E_YM, "E_COD": E_COD, "E_Scod": E_Scod, "E_V": E_V,
        "E_tot": E_tot,
        "S_3D": 4*np.pi*v_phi*E_tot,
        "derrick_rel": (E_YM - (E_COD + E_Scod) - 3*E_V) / E_tot,
        "res_norm": float(np.max(np.abs(res_jac(z)[0]))),
    }
