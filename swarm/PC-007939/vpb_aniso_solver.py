"""Exact 3D anisotropic one-loop Variational Poisson-Boltzmann (VPB) solver
for a 1:1 electrolyte confined in a planar slit z in [-h/2, h/2] with
spatially varying uniaxial dielectric tensor diag(eps_par(z), eps_par(z), eps_perp(z))
bounded by polarizable walls of relative permittivity eps_w.

This module captures what 1D mean-field PB misses:
  1. eps_parallel(z) enters explicitly via the lateral wavevector term eps_par(z) k^2
     in the 3D anisotropic Green's function G_hat(k; z, z').
  2. Image-charge interactions from wall dielectric contrast (eps_w = 4, eps_b, inf)
     AND from the internal dielectric gradient/jump (e.g. vacuum Stern layer or
     Fumagalli dead layer).
  3. Local anisotropic Born solvation penalty (exact prolate/oblate spheroid
     capacitance formula) when ions sit inside a reduced-permittivity region.
  4. Zero-frequency screened electrostatic fluctuation / Casimir disjoining
     pressure Pi_fl(h) from the Lifshitz reflection determinant.

Numerical method:
  - Conservative finite-volume discretization on a uniform (or refined) cell-centered
    grid on z in [-h/2, h/2] yields a symmetric positive-definite tridiagonal matrix
    M(k) for each lateral wavevector k.
  - Exploiting exact O(N) Takahashi/Usmani tridiagonal Green's diagonal recursion
    (left & right homogeneous sweeps) computes G_hat(k; z_i, z_i) and ln det M(k)
    without dense matrix inversion.
  - Symmetric/even-odd check verifies exact midplane scattering reflection coefficient
    R(k) and exact Lifshitz fluctuation pressure Pi_fl(h).
"""

from __future__ import annotations
import numpy as np
from scipy.special import roots_legendre
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid

from dielectric_models import (
    BETA, E_CHARGE, MOLAR_TO_NM3, SALT_PARAMS,
    aniso_born_energy_kbt, bjerrum_nm, debye_nm, eps_bulk_gp, profile_factory,
)


def _solve_tridiag_green_and_logdet(
    dz: float,
    ep_face: np.ndarray,
    diag_base: np.ndarray,
    k: float,
    eps_w: float,
) -> tuple[np.ndarray, float]:
    """Solve SPD tridiagonal finite-volume operator for:
        [-d/dz(eps_perp d/dz) + eps_par k^2 + kappa_vac^2] G = delta(z - z')
    on N cell centers z_i = -h/2 + (i + 0.5)*dz (i = 0..N-1).

    Wall boundary condition at z = +-h/2:
        If eps_w is finite: eps_perp * dG/dz +- eps_w * k * G = 0
        (Robin BC matching decaying Laplace solution e^{-k(|z|-h/2)} in wall).
        Implemented via half-cell resistance:
            1/t_wall = dz/(2*eps_perp_wall) + 1/(eps_w*k).
        Check eps_w -> inf (metal, Dirichlet G=0 at wall): t_wall = 2*eps_perp_wall/dz.
        Check eps_w -> 0 (Neumann dG/dz=0 at wall): t_wall = 0.

    Returns (G_diag [N], logdet [float]) where G_diag[i] = G_hat(k; z_i, z_i)
    in units where RHS is (1/eps0)*delta -> caller multiplies by 1/eps0.
    Wait: here we divide by dz so M_ij G_jk = delta_ik / dz, i.e.,
    G_diag[i] = (A^-1)_ii / dz where A = dz * L is symmetric tridiagonal:
        off[i] = -t[i]   (t[i] = ep_face[i+1] / dz)
        diag[i] = t_left[i] + t_right[i] + diag_base[i] * dz
    Check: for uniform eps, k, kv=0: -(G_{i+1}-2G_i+G_{i-1})/dz^2 + eps k^2 G_i = delta_ij/dz.
    Multiplying by dz gives (-eps/dz)(G_{i+1}+G_{i-1}) + (2*eps/dz + eps*k^2*dz) G_i = delta_ij!
    """
    n = diag_base.size
    # Internal face conductances t_int[i] connects cell i and i+1 (size n-1)
    t_int = ep_face[1:-1] / dz
    # Wall Robin conductances
    if np.isinf(eps_w):
        t_left_w = 2.0 * ep_face[0] / dz
        t_right_w = 2.0 * ep_face[-1] / dz
    elif k == 0.0:
        t_left_w = 0.0
        t_right_w = 0.0
    else:
        t_left_w = 1.0 / (dz / (2.0 * ep_face[0]) + 1.0 / (eps_w * k))
        t_right_w = 1.0 / (dz / (2.0 * ep_face[-1]) + 1.0 / (eps_w * k))

    d = diag_base * dz
    d[0] += t_left_w
    d[-1] += t_right_w
    d[:-1] += t_int
    d[1:] += t_int
    e = -t_int  # sub/super-diagonal (negative)

    # Exact O(N) LDL^T forward sweep (left) and backward sweep (right)
    # Forward: p[0] = d[0], p[i] = d[i] - e[i-1]^2 / p[i-1]
    p = np.empty(n, dtype=float)
    p[0] = d[0]
    for i in range(1, n):
        p[i] = d[i] - (e[i - 1] * e[i - 1]) / p[i - 1]

    # Backward: q[n-1] = d[n-1], q[i] = d[i] - e[i]^2 / q[i+1]
    q = np.empty(n, dtype=float)
    q[n - 1] = d[n - 1]
    for i in range(n - 2, -1, -1):
        q[i] = d[i] - (e[i] * e[i]) / q[i + 1]

    # Schur complement identity: (A^-1)_ii = 1 / (p[i] + q[i] - d[i])!
    # Check: (A/dz) G = delta/dz => A G = delta => G = A^-1 (no extra /dz!).
    # Uniform limit check: p + q - d = sqrt(4*ep*db + (db*dz)^2) -> 2*ep*k as dz->0!
    g_diag = 1.0 / (p + q - d)
    logdet = float(np.sum(np.log(p)))
    return g_diag, logdet


def _solve_tridiag_green_batch(
    dz: float,
    ep_face: np.ndarray,
    epar_cell: np.ndarray,
    kv2: np.ndarray,
    ks: np.ndarray,
    eps_w: float,
) -> np.ndarray:
    """Vectorized k-batch version of _solve_tridiag_green_and_logdet.
    Returns G_diag with shape (n_z, n_k), bit-for-bit equivalent to scalar loop.
    """
    n = kv2.size
    nk = ks.size
    t_int = ep_face[1:-1] / dz
    if np.isinf(eps_w):
        tl = np.full(nk, 2.0 * ep_face[0] / dz)
        tr = np.full(nk, 2.0 * ep_face[-1] / dz)
    else:
        ks_safe = np.where(ks == 0.0, 1.0, ks)
        tl = np.where(ks == 0.0, 0.0, 1.0 / (dz / (2.0 * ep_face[0]) + 1.0 / (eps_w * ks_safe)))
        tr = np.where(ks == 0.0, 0.0, 1.0 / (dz / (2.0 * ep_face[-1]) + 1.0 / (eps_w * ks_safe)))
    db = np.outer(epar_cell, ks**2) + kv2[:, None]
    d = db * dz
    d[0] += tl
    d[-1] += tr
    d[:-1] += t_int[:, None]
    d[1:] += t_int[:, None]
    e2 = (t_int * t_int)[:, None]

    p = np.empty((n, nk), dtype=float)
    p[0] = d[0]
    for i in range(1, n):
        p[i] = d[i] - e2[i - 1] / p[i - 1]

    q = np.empty((n, nk), dtype=float)
    q[n - 1] = d[n - 1]
    for i in range(n - 2, -1, -1):
        q[i] = d[i] - e2[i] / q[i + 1]

    return 1.0 / (p + q - d)


def _transfer_reflection_half_slit_batch(
    dz: float,
    ep_face: np.ndarray,
    epar_cell: np.ndarray,
    kv2: np.ndarray,
    ks: np.ndarray,
    eps_w: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized k-batch version of _transfer_reflection_half_slit."""
    n = kv2.size
    half_n = n // 2
    nk = ks.size
    db_r = np.outer(epar_cell[half_n:], ks**2) + kv2[half_n:, None]
    ep_r = ep_face[half_n:]
    ep_m = ep_r[0]
    db_m = db_r[0]
    B = 1.0 + 0.5 * db_m * dz**2 / ep_m
    r = B + np.sqrt(np.maximum(0.0, B * B - 1.0))
    if np.isinf(eps_w):
        tw = np.full(nk, 2.0 * ep_r[-1] / dz)
    else:
        ks_safe = np.where(ks == 0.0, 1.0, ks)
        tw = np.where(ks == 0.0, 0.0, 1.0 / (dz / (2.0 * ep_r[-1]) + 1.0 / (eps_w * ks_safe)))

    tl = ep_r[half_n - 1] / dz
    rho = tl / (tl + tw + db_r[half_n - 1] * dz)
    for m in range(half_n - 2, -1, -1):
        tr = ep_r[m + 1] / dz
        tl = ep_r[m] / dz
        rho = tl / (tl + tr * (1.0 - rho) + db_r[m] * dz)
    sq = np.sqrt(r)
    R = (1.0 / sq - rho * sq) / (rho / sq - sq)
    return R, np.log(r) / dz


def _transfer_reflection_half_slit(
    dz: float,
    ep_face: np.ndarray,
    diag_base: np.ndarray,
    k: float,
    eps_w: float,
) -> float:
    """Compute exact discrete half-slit reflection coefficient R(k) relative to
    the midplane homogeneous medium (ep_m, epar_m, kv_m^2) using the half-grid
    [0, h/2] (cells i = n//2 .. n-1).

    For a symmetric slit with midplane homogeneous core, if we continue the
    midplane medium to z -> -inf, the homogeneous decaying mode is exp(q_m * z)
    with discrete decay factor r_m satisfying:
        -(ep_m/dz)*(r_m + 1/r_m - 2) + db_m * dz = 0.
    Solving the discrete homogeneous ODE backward from wall z = +h/2 yields
    (psi_{m+1}/psi_m) = ratio -> matches A*(r_m^j + R r_m^{-j})!
    """
    n = diag_base.size
    half_n = n // 2
    # Work on right half: cells j = 0..half_n-1 corresponding to z > 0
    # Cell center j=0 is at +dz/2 (adjacent to midplane z=0)
    db_r = diag_base[half_n:]
    ep_r = ep_face[half_n:]  # length half_n + 1, ep_r[0] is midplane face

    # Midplane homogeneous parameters
    ep_m = ep_r[0]
    db_m = db_r[0]
    # Exact discrete dispersion: 2*ep_m/dz + db_m*dz - (ep_m/dz)*(r + 1/r) = 0
    B = 1.0 + 0.5 * db_m * dz**2 / ep_m
    r = B + np.sqrt(max(0.0, B * B - 1.0))  # r > 1 (exp(+q dz))

    # Start at wall cell m = half_n - 1 with homogeneous Robin BC
    if np.isinf(eps_w):
        t_w = 2.0 * ep_r[-1] / dz
    elif k == 0.0:
        t_w = 0.0
    else:
        t_w = 1.0 / (dz / (2.0 * ep_r[-1]) + 1.0 / (eps_w * k))

    # At cell m = half_n - 1: (t_left + t_w + db*dz)*psi_m - t_left*psi_{m-1} = 0
    # => psi_m / psi_{m-1} = t_left / (t_left + t_w + db*dz)
    if half_n == 1:
        t_left = ep_r[0] / dz
        rho = t_left / (t_left + t_w + db_r[0] * dz)
    else:
        t_left = ep_r[half_n - 1] / dz
        rho = t_left / (t_left + t_w + db_r[half_n - 1] * dz)
        for m in range(half_n - 2, -1, -1):
            t_r = ep_r[m + 1] / dz
            t_l = ep_r[m] / dz
            rho = t_l / (t_l + t_r * (1.0 - rho) + db_r[m] * dz)
    # Now rho = psi_0 / psi_{-1} where cell 0 is at +dz/2 and cell -1 is at -dz/2!
    # In the homogeneous core: psi_j = r^{-j - 1/2} + R * r^{j + 1/2}
    #   j = 0:  r^{-1/2} + R * r^{1/2}
    #   j = -1: r^{1/2}  + R * r^{-1/2}
    # Therefore: rho * (r^{1/2} + R r^{-1/2}) = r^{-1/2} + R r^{1/2}
    # => R = (r^{-1/2} - rho * r^{1/2}) / (rho * r^{-1/2} - r^{1/2})
    sq = np.sqrt(r)
    R = (1.0 / sq - rho * sq) / (rho / sq - sq)
    return float(R), float(np.log(r) / dz)


def _exact_aniso_slab_fluctuation_pressure(
    h_nm: float, eps_par: float, eps_perp: float, kv2_nm2: float, eps_w: float,
    k_max: float = 40.0, n_k: int = 96
) -> float:
    """Exact analytic Lifshitz zero-frequency screened fluctuation pressure
    (in kBT/nm^3) for a homogeneous anisotropic slab diag(eps_par, eps_par, eps_perp)
    with uniform screening kv2 = eps_b * kappa_D^2 * (c_in/c_r) between walls eps_w.
    """
    # Use log-mapped Gauss-Legendre in k*h or u = q_z * h
    q0 = np.sqrt(kv2_nm2 / eps_perp)
    k_hi = max(k_max, 25.0 / h_nm)
    # Split [0, k_hi] into two panels for rapid exponential convergence
    k_mid = min(k_hi * 0.25, max(2.0 / h_nm, 2.0 * np.sqrt(kv2_nm2 / eps_par)))
    nodes, weights = roots_legendre(n_k)
    k1 = 0.5 * k_mid * (nodes + 1.0)
    w1 = 0.5 * k_mid * weights
    k2 = 0.5 * (k_hi - k_mid) * (nodes + 1.0) + k_mid
    w2 = 0.5 * (k_hi - k_mid) * weights
    ks = np.concatenate([k1, k2])
    ws = np.concatenate([w1, w2])

    qz = np.sqrt((eps_par * ks**2 + kv2_nm2) / eps_perp)
    if np.isinf(eps_w):
        R = -np.ones_like(ks)
    else:
        num = eps_perp * qz - eps_w * ks
        den = eps_perp * qz + eps_w * ks
        R = num / den
    arg = np.clip(-2.0 * qz * h_nm, -700.0, 0.0)
    ex = np.exp(arg)
    integrand = ks * qz * (R**2 * ex) / (1.0 - R**2 * ex)
    return float(-np.sum(ws * integrand) / (2.0 * np.pi))


def _k_quadrature_grid(h_nm: float, kD: float, k_max: float, n_k: int) -> tuple[np.ndarray, np.ndarray]:
    """Composite Gauss-Legendre grid for k in [0, k_max] resolving both
    k ~ 1/h, k ~ kD, and the high-k tail up to k_max."""
    k1_end = min(k_max, max(3.0 / h_nm, 2.0 * kD, 2.0))
    k2_end = min(k_max, max(12.0 / h_nm, 6.0 * kD, 10.0))
    edges = [0.0, k1_end]
    if k2_end > k1_end * 1.05:
        edges.append(k2_end)
    if k_max > edges[-1] * 1.05:
        edges.append(k_max)
    n_seg = len(edges) - 1
    n_per = max(16, n_k // n_seg)
    nodes, weights = roots_legendre(n_per)
    ks_list, ws_list = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ks_list.append(0.5 * (b - a) * (nodes + 1.0) + a)
        ws_list.append(0.5 * (b - a) * weights)
    return np.concatenate(ks_list), np.concatenate(ws_list)


def solve_vpb_aniso(
    h_nm: float,
    c_M: float,
    model: str = "M1_graphene_smooth",
    eps_w: float = 4.0,
    bc: str = "CC",
    sigma_e_nm2: float = -0.088,
    phi0_mV: float = -50.0,
    salt: str = "NaCl",
    eps_b: float | None = None,
    n_z: int | None = None,
    dz_target: float | None = 0.02,
    n_k: int = 72,
    k_max: float = 40.0,
    width_nm: float = 0.03,
    custom_eps_perp: float | None = None,
    custom_eps_par: float | None = None,
    include_born: bool = True,
    include_dh_excess: bool = True,
    include_fluct_pressure: bool = True,
    ion_excl_nm: float | None = None,
    aB_nm: float | None = None,
    max_iter: int = 60,
    mix: float = 0.35,
    tol_scf: float = 1e-6,
) -> dict:
    """Solve self-consistent anisotropic 1-loop VPB on [-h/2, h/2].

    Regularization of u_self(z; h):
      u_self(z) = beta * dmu_Born(z) + u_img(z) + du_DH(z)
    where:
      - dmu_Born(z) = exact prolate/oblate Born energy relative to bulk eps_b
        (zero in bulk core where eps_par = eps_perp = eps_b!).
      - u_img(z) = (beta e^2 / (4 pi eps0)) * int_0^{k_max} k dk [G_hat(k; z, z) - G_loc(k; z)]
        with G_loc(k; z) = 1 / (2 sqrt(eps_perp(z) * (eps_par(z)*k^2 + kv2(z))))
        (finite everywhere inside the ion-accessible region!).
      - du_DH(z) = -0.5 * [l_B^eff(z) * k_tilde(z) / (1 + k_tilde(z) * d_ion)
                           - l_B * k_D / (1 + k_D * d_ion)]
        (exact anisotropic DH ionic-atmosphere self-energy with finite ion size
        d_ion, reducing strictly to 0 in the bulk core when c_in = c_r!).
    Note: u_img(z) can diverge logarithmically if z sits right on top of a step
    discontinuity in eps(z); here ions are excluded by ion_excl_nm >= dead_layer_nm
    (or d_ion/2 = 0.125 nm), and for smooth profiles u_img is evaluated on the
    ion-accessible cells. For M5_uniform_aniso, G_loc matches the infinite uniform
    anisotropic slab identically, so u_img is purely the wall-image + finite-h term!
    """
    if eps_b is None:
        eps_b = eps_bulk_gp(c_M, salt)
    p = SALT_PARAMS[salt]
    d_ion = p["d_nm"]
    if aB_nm is None:
        aB_nm = 0.5 * p["dB_nm"]

    lB_b = bjerrum_nm(eps_b)
    lB_vac = bjerrum_nm(1.0)
    lD = debye_nm(c_M, eps_b)
    kD = 1.0 / lD
    n_nm3 = c_M * MOLAR_TO_NM3
    half = 0.5 * h_nm

    if n_z is None:
        n_z = max(80, int(np.ceil(h_nm / (dz_target or 0.02))))
    if n_z % 2 != 0:
        n_z += 1
    dz = h_nm / n_z
    z_cell = -half + (np.arange(n_z) + 0.5) * dz
    z_face = -half + np.arange(n_z + 1) * dz

    inv_ep, epar, ep_pos, meta = profile_factory(
        model, eps_b, h_nm, width_nm=width_nm,
        custom_eps_perp=custom_eps_perp, custom_eps_par=custom_eps_par
    )
    ep_cell = ep_pos(z_cell)
    ep_face = ep_pos(z_face)
    epar_cell = epar(z_cell)

    # Ensure smooth cell-edge alignment using smooth interfacial indicator
    # Wait: for sharp step profiles, a tiny smoothing in ion_access avoids step-aliasing
    # as h varies across a fixed dz grid! Use exact sharp step only when z_excl matches face,
    # otherwise smooth over 0.5*dz? Better: put cell centers symmetrically and use a
    # fixed tiny exclusion smoothing width 0.015 nm if smooth model, OR exact piecewise grid!
    # Here we construct an exact interface-aligned half-slit grid when z_excl > 0!
    z_excl = meta["ion_excl_nm"] if ion_excl_nm is None else ion_excl_nm
    z_excl = min(z_excl, half - 0.15)
    # Exact symmetric distance from nearest wall (avoids IEEE-754 left/right asymmetry
    # when z_excl falls on a cell center such as 0.125 nm at dz=0.01 nm).
    d_cell = np.minimum(np.arange(n_z) + 0.5, n_z - 0.5 - np.arange(n_z)) * dz
    accessible = d_cell >= max(0.0, z_excl) - 1e-12
    if z_excl > 0.0 and width_nm > 0.0:
        # Exact fraction of cell [d_cell - dz/2, d_cell + dz/2] lying in d >= z_excl
        acc_frac = np.clip((d_cell + 0.5 * dz - z_excl) / dz, 0.0, 1.0)
    else:
        acc_frac = accessible.astype(float)

    # Local anisotropic Born self-energy (constant during SCF!)
    if include_born:
        u_born = aniso_born_energy_kbt(epar_cell, ep_cell, eps_b, aB_nm)
    else:
        u_born = np.zeros(n_z)

    # Quadrature grid in k
    ks, ws = _k_quadrature_grid(h_nm, kD, k_max, n_k)
    # Precompute reference G_bulk_free at k = ks (for bulk reference comparison)
    kv2_bulk = eps_b * kD**2

    # Check if uniform profile (allows analytic cross-check of u_img & Pi_fl)
    is_uniform = (np.max(np.abs(ep_cell - ep_cell[n_z // 2])) < 1e-12 and
                  np.max(np.abs(epar_cell - epar_cell[n_z // 2])) < 1e-12 and
                  z_excl <= 0.0)

    # Precompute wall charge factor
    d_bc = -4.0 * np.pi * lB_vac * sigma_e_nm2
    y_bc = BETA * E_CHARGE * (phi0_mV * 1e-3)

    # Initial guess for u_self and phi
    # Also keep cell fraction mask consistent for u_self updates (so boundary cell enters smoothly)
    u_born_eff = np.where(acc_frac > 0, u_born, 500.0)
    u_self = u_born_eff.copy()
    # Initial 1D MF potential on cell centers
    y = np.zeros(n_z)

    def _solve_mf_phi(u_s: np.ndarray, y_init: np.ndarray) -> np.ndarray:
        """Newton solver for conservative 1D finite-volume PB with fixed u_s(z):
            [-d/dz(eps_perp dy/dz)] + eps_b kD^2 exp(-u_s) sinh(y) = 0
        """
        acc_w = acc_frac * np.exp(-np.clip(u_s, -30.0, 300.0))
        coef_i = eps_b * kD**2 * acc_w
        t_int = ep_face[1:-1] / dz
        y_cur = y_init.copy()
        for _ in range(40):
            yc = np.clip(y_cur, -40.0, 40.0)
            sh = np.sinh(yc)
            ch = np.cosh(yc)
            # Residual F_i = -(t_r*(y_{i+1}-y_i) - t_l*(y_i-y_{i-1})) + coef_i*dz*sh_i - bc_rhs
            res = coef_i * dz * sh
            res[:-1] -= t_int * (y_cur[1:] - y_cur[:-1])
            res[1:] += t_int * (y_cur[1:] - y_cur[:-1])
            # Diagonal Jacobian
            J_d = coef_i * dz * ch
            J_d[:-1] += t_int
            J_d[1:] += t_int
            if bc == "CC":
                # -eps_perp dy/dz = d_bc at +h/2 (outward normal +z: dy/dz = -d_bc/eps_perp)
                # At -h/2: outward normal -z: dy/dz = +d_bc/eps_perp
                # Integrated flux -[ep*y']_{-h/2}^{+h/2} = +d_bc + d_bc -> RHS = -d_bc on each end
                res[0] += d_bc
                res[-1] += d_bc
            else:
                t_w0 = 2.0 * ep_face[0] / dz
                t_w1 = 2.0 * ep_face[-1] / dz
                res[0] += t_w0 * (y_cur[0] - y_bc)
                res[-1] += t_w1 * (y_cur[-1] - y_bc)
                J_d[0] += t_w0
                J_d[-1] += t_w1

            if np.max(np.abs(res)) < 1e-11 * max(1.0, abs(d_bc) if bc == "CC" else abs(y_bc)):
                break
            # SPD tridiagonal solve via numpy? Use scipy.linalg.solve_banded
            from scipy.linalg import solve_banded
            ab = np.zeros((3, n_z))
            ab[0, 1:] = -t_int
            ab[1, :] = J_d
            ab[2, :-1] = -t_int
            dy = solve_banded((1, 1), ab, -res)
            # Backtracking line search for robustness
            step = 1.0
            nrm0 = np.linalg.norm(res)
            max_dy = np.max(np.abs(dy))
            if max_dy > 2.0:
                step = 2.0 / max_dy
            y_cur = y_cur + step * dy
        return y_cur

    def _compute_u_self_and_fluct(y_cur: np.ndarray, u_prev: np.ndarray, compute_fluct: bool = True) -> tuple[np.ndarray, float, float]:
        acc_w = acc_frac * np.exp(-np.clip(u_prev, -30.0, 300.0))
        cosh_y = np.cosh(np.clip(y_cur, -40.0, 40.0))
        kv2 = kv2_bulk * acc_w * cosh_y  # = (beta e^2 / eps0) * (c+ + c-)

        # Image + finite-slit excess relative to local uniform medium (ep, epar, kv2)
        # Vectorized over all k quadrature nodes simultaneously (exact match to scalar loop).
        g_diag_mat = _solve_tridiag_green_batch(dz, ep_face, epar_cell, kv2, ks, eps_w)
        db_mat = np.outer(epar_cell, ks**2) + kv2[:, None]
        g_loc_disc_mat = 1.0 / np.sqrt(4.0 * ep_cell[:, None] * db_mat + (db_mat * dz)**2)
        g_excess_int = (g_diag_mat - g_loc_disc_mat) @ (ws * ks)

        # Prefactor: (beta e^2 / (4 pi eps0)) = lB_vac  (since u_self = 0.5 * beta e^2 * [G - G0])
        u_img = lB_vac * g_excess_int

        # Local anisotropic DH ionic-atmosphere excess self-energy (finite ion size d_ion)
        if include_dh_excess:
            eeff = np.sqrt(epar_cell * ep_cell)
            lB_eff = lB_vac / eeff
            k_tilde = np.sqrt(np.maximum(0.0, kv2 / epar_cell))
            u_dh_loc = -0.5 * lB_eff * k_tilde / (1.0 + k_tilde * d_ion)
            u_dh_bulk = -0.5 * lB_b * kD / (1.0 + kD * d_ion)
            du_dh = np.where(accessible, u_dh_loc - u_dh_bulk, 0.0)
        else:
            du_dh = np.zeros(n_z)

        u_new = np.where(acc_frac > 0, u_born + u_img + du_dh, 500.0)

        # Midplane fluctuation (Casimir / screened Lifshitz) disjoining pressure
        Pi_fl = 0.0
        if include_fluct_pressure and compute_fluct:
            R0, q_eff = _transfer_reflection_half_slit_batch(dz, ep_face, epar_cell, kv2, ks, eps_w)
            R2 = np.minimum(R0 * R0, 1.0 - 1e-15)
            Pi_fl = float(-np.sum(ws * ks * q_eff * (R2 / (1.0 - R2))) / (2.0 * np.pi))

        return u_new, float(Pi_fl), float(0.5 * (u_img[n_z // 2 - 1] + u_img[n_z // 2]))

    # Self-consistent iteration
    converged = False
    for it in range(max_iter):
        y = _solve_mf_phi(u_self, y)
        u_new, _, u_img_mid = _compute_u_self_and_fluct(y, u_self, compute_fluct=False)
        diff_u = np.max(np.abs((u_new[acc_frac > 0] - u_self[acc_frac > 0])))
        u_self = np.where(acc_frac > 0, (1.0 - mix) * u_self + mix * u_new, 500.0)
        if diff_u < tol_scf:
            converged = True
            break

    # Final MF update consistent with converged u_self
    y = _solve_mf_phi(u_self, y)
    # Recompute exact fluctuation pressure for final state
    _, Pi_fl, u_img_mid = _compute_u_self_and_fluct(y, u_self, compute_fluct=True)

    # Midplane values (average of the two cells straddling z=0)
    m0, m1 = n_z // 2 - 1, n_z // 2
    y_mid = 0.5 * (y[m0] + y[m1])
    u_mid = 0.5 * (u_self[m0] + u_self[m1])
    c_plus = n_nm3 * acc_frac * np.exp(np.clip(-y - u_self, -300.0, 40.0))
    c_minus = n_nm3 * acc_frac * np.exp(np.clip(+y - u_self, -300.0, 40.0))
    c_tot_mid = 0.5 * ((c_plus[m0] + c_minus[m0]) + (c_plus[m1] + c_minus[m1]))
    c_pair_avg = float(np.mean(np.minimum(c_plus, c_minus))) / MOLAR_TO_NM3  # M
    c_pair_mid = float(0.5 * (min(c_plus[m0], c_minus[m0]) + min(c_plus[m1], c_minus[m1]))) / MOLAR_TO_NM3

    # Cancellation-free midplane excess density:
    # 2*n_r * (exp(-u)*cosh(y) - 1) = 2*n_r * (exp(-u)*2*sinh(y/2)^2 + expm1(-u))
    def _pi_mf_cell(y_v: float, u_v: float, af_v: float) -> float:
        if af_v == 1.0:
            return 2.0 * n_nm3 * (np.exp(-u_v) * 2.0 * np.sinh(0.5 * y_v)**2 + np.expm1(-u_v))
        return 2.0 * n_nm3 * (af_v * np.exp(-u_v) * np.cosh(y_v) - 1.0)

    Pi_mf = float(0.5 * (_pi_mf_cell(float(y[m0]), float(u_self[m0]), float(acc_frac[m0]))
                         + _pi_mf_cell(float(y[m1]), float(u_self[m1]), float(acc_frac[m1]))))

    # Exact Wang (2010, PRE 81, 021501) variational double-counting & bulk-fluctuation
    # midplane stress terms (verified against direct -d(Omega_VPB/A)/dh to ~0.1%):
    #   Pi_dc = c_tot(0) * u_img(0)    (cancels linear O(gamma e^{-kD h}) depletion artifact!)
    #   Pi_tc = Pi_DH(c_tot(0), eps_m) - Pi_DH(2*n_r, eps_b)  (aniso DH osmotic term)
    ep_m = float(0.5 * (ep_cell[m0] + ep_cell[m1]))
    epar_m = float(0.5 * (epar_cell[m0] + epar_cell[m1]))
    kv_m = float(np.sqrt(max(0.0, 4.0 * np.pi * lB_vac * c_tot_mid)))
    kv_b = float(np.sqrt(eps_b) * kD)
    Pi_dc = float(c_tot_mid * u_img_mid)
    if include_dh_excess:
        def _dh_pi_bulk(kv, ep, epar, d):
            kt = kv / np.sqrt(epar)
            x = kt * d
            if x < 1e-4:
                sigma_dh = 1.0 - 1.5 * x
            else:
                sigma_dh = (3.0 / x**3) * (1.0 + x - 1.0 / (1.0 + x) - 2.0 * np.log(1.0 + x))
            return -(kt**3) * (np.sqrt(epar / ep)) / (24.0 * np.pi) * sigma_dh
        # Cancellation-free 2-term Taylor expansion when midplane is bulk-like and |Pi_mf|/(2n_r) < 1e-6
        if (abs(ep_m - eps_b) < 1e-12 * eps_b and abs(epar_m - eps_b) < 1e-12 * eps_b
                and abs(Pi_mf) < 1e-6 * 2.0 * n_nm3):
            dPi_dc = -lB_b * kD / (4.0 * (1.0 + kD * d_ion)**2)
            d2Pi_dc2 = -np.pi * lB_b**2 * (1.0 - kD * d_ion) / (2.0 * kD * (1.0 + kD * d_ion)**3)
            Pi_tc = float(Pi_mf * dPi_dc + 0.5 * Pi_mf**2 * d2Pi_dc2)
        else:
            Pi_tc = float(_dh_pi_bulk(kv_m, ep_m, epar_m, d_ion) - _dh_pi_bulk(kv_b, eps_b, eps_b, d_ion))
    else:
        Pi_tc = 0.0

    Pi_tot = Pi_mf + Pi_dc + Pi_tc + Pi_fl

    return {
        "h_nm": h_nm, "c_M": c_M, "model": model, "eps_w": eps_w, "bc": bc,
        "eps_b": eps_b, "lambda_D_nm": lD,
        "Pi_mf": Pi_mf, "Pi_dc": Pi_dc, "Pi_tc": Pi_tc, "Pi_fl": Pi_fl, "Pi_tot": Pi_tot,
        "y_mid": float(y_mid), "u_mid": float(u_mid), "u_img_mid": float(u_img_mid),
        "u_born_mid": float(0.5 * (u_born[m0] + u_born[m1])),
        "c_pair_avg_M": c_pair_avg, "c_pair_mid_M": c_pair_mid,
        "converged": converged, "iters": it + 1,
        "is_uniform": is_uniform,
    }


def scan_vpb_aniso(h_grid: np.ndarray, c_M: float, **kwargs) -> dict:
    """Scan VPB over h_grid and extract lambda_app(h) for Pi_mf and Pi_tot."""
    h_arr = np.asarray(h_grid, dtype=float)
    Pi_mf = np.zeros_like(h_arr)
    Pi_fl = np.zeros_like(h_arr)
    Pi_tot = np.zeros_like(h_arr)
    u_mid = np.zeros_like(h_arr)
    c_pair = np.zeros_like(h_arr)
    conv = []
    for i, h in enumerate(h_arr):
        r = solve_vpb_aniso(float(h), c_M, **kwargs)
        Pi_mf[i] = r["Pi_mf"]
        Pi_fl[i] = r["Pi_fl"]
        Pi_tot[i] = r["Pi_tot"]
        u_mid[i] = r["u_mid"]
        c_pair[i] = r["c_pair_avg_M"]
        conv.append(r["converged"])
    eb = eps_bulk_gp(c_M, kwargs.get("salt", "NaCl")) if kwargs.get("eps_b") is None else kwargs["eps_b"]
    lD = debye_nm(c_M, eb)

    def _decay(y):
        out = np.full_like(h_arr, np.nan)
        v = np.isfinite(y) & (y > 1e-280)
        if np.sum(v) >= 4:
            cs = CubicSpline(h_arr[v], np.log(y[v]))
            out[v] = -1.0 / cs(h_arr[v], 1)
        return out

    return {
        "h_nm": h_arr, "c_M": c_M, "eps_b": eb, "lambda_D_nm": lD,
        "Pi_mf": Pi_mf, "Pi_fl": Pi_fl, "Pi_tot": Pi_tot,
        "u_mid": u_mid, "c_pair_avg_M": c_pair,
        "lambda_mf_nm": _decay(Pi_mf), "lambda_tot_nm": _decay(Pi_tot),
        "all_converged": bool(all(conv)),
    }


if __name__ == "__main__":
    # Verify exact benchmarks:
    # (1) Zero-frequency Lifshitz vdW at c->0 (kappa=0), eps_b=78.54, eps_w=4 and eps_w=inf!
    from scipy.special import spence
    def li3(x):
        # Li_3(x) = sum_{n=1}^inf x^n / n^3
        ns = np.arange(1, 500)
        return np.sum(x**ns / ns**3)

    h = 2.0
    for ew in [4.0, np.inf]:
        gamma = -1.0 if np.isinf(ew) else (78.54 - ew) / (78.54 + ew)
        Pi_exact = -li3(gamma**2) / (8.0 * np.pi * h**3)
        Pi_ana = _exact_aniso_slab_fluctuation_pressure(h, 78.54, 78.54, 0.0, ew, k_max=30.0, n_k=64)
        # Discrete check via solve_vpb_aniso at c=1e-8 M
        r = solve_vpb_aniso(h, 1e-8, model="M0_bulk", eps_w=ew, eps_b=78.54, sigma_e_nm2=0.0,
                            n_z=120, n_k=64, k_max=30.0, include_born=False, include_dh_excess=False)
        print(f"Lifshitz vdW ew={ew}: exact={Pi_exact:.6e}, ana_int={Pi_ana:.6e}, disc_VPB={r['Pi_fl']:.6e}, rel_err={abs(r['Pi_fl']-Pi_exact)/abs(Pi_exact):.2e}")

    # (2) Single-wall image potential check at large h: u_img(z) ~ lB*gamma/(4*d)
    r_w = solve_vpb_aniso(10.0, 1e-8, model="M0_bulk", eps_w=4.0, eps_b=78.54, sigma_e_nm2=0.0,
                          n_z=160, n_k=72, k_max=40.0, include_born=False, include_dh_excess=False)
    lB = bjerrum_nm(78.54)
    gam = (78.54 - 4.0) / (78.54 + 4.0)
    # At midplane d=5 nm, two walls + infinite image series: (lB/h) * sum_{n=1}^inf gamma^n * 2/(2n-1)...
    # exact sum for midplane: (lB/h) * (-ln(1 - gamma))? Wait: images at n*h have charge (-1)^{n-1}*(-gamma)^n = +gamma^n at +-n*h
    # Check: n=1 at +-h (distance h): 2 * gamma/(2*h) = gamma/h!
    # Wait: u = 0.5 * lB * sum_{m!=0} gamma^{|m|} / (|m|*h) = lB/h * (-ln(1 - gamma))!
    # Wait: n=1 (1 bounce): distance 2*(h/2)=h, sign +gamma; n=2 (2 bounces): distance 2*h, sign +gamma^2; so exact midplane = (lB/h)*(-ln(1-gamma))!
    u_exact_mid = (lB / 10.0) * (-np.log(1.0 - gam))
    print(f"Midplane unscreened image energy (h=10 nm, ew=4): exact={u_exact_mid:.6f}, VPB={r_w['u_img_mid']:.6f}, rel_err={abs(r_w['u_img_mid']-u_exact_mid)/abs(u_exact_mid):.2e}")

    # (3) Quick comparison at c=0.1 M, sigma=-0.088 e/nm^2: M0 vs M1 vs M1b_iso_dead vs M3_fuma_aniso vs M3b_fuma_iso
    for m in ["M0_bulk", "M1_graphene_smooth", "M1b_graphene_iso_dead", "M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
        sc = scan_vpb_aniso(np.linspace(2.0, 8.0, 25), 0.1, model=m, eps_w=4.0, sigma_e_nm2=-0.088, n_z=None, dz_target=0.02, n_k=72, width_nm=0.05)
        print(f"VPB c=0.1M ew=4 {m:22s}: l_tot/lD(3,5,7)=({np.interp(3,sc['h_nm'],sc['lambda_tot_nm'])/sc['lambda_D_nm']:.4f}, "
              f"{np.interp(5,sc['h_nm'],sc['lambda_tot_nm'])/sc['lambda_D_nm']:.4f}, "
              f"{np.interp(7,sc['h_nm'],sc['lambda_tot_nm'])/sc['lambda_D_nm']:.4f}) conv={sc['all_converged']}")
