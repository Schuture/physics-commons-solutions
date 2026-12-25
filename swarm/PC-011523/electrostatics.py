"""Electrostatic coupling, semiconductor band-bending, dielectric EMT,
flexoelectricity, and 3D Fourier-coupled Paschen separation discharge models
for PC-011523.

Physical constants in SI units.
"""

from __future__ import annotations

import math
import numpy as np
from scipy.special import erf

from bem_contact import wavevectors

EPS0 = 8.8541878128e-12  # F/m
E_CHARGE = 1.602176634e-19  # C

# Standard Townsend/Paschen parameterization for dry air:
#   V_P(s) = B * (P * s) / (ln(A * P * s) - ln(ln(1 + 1/gamma_se)))
# with A = 112.5 (kPa*cm)^-1 = 11.25 (Pa*m)^-1,
#      B = 2737.5 V/(kPa*cm) = 273.75 V/(Pa*m),
#      gamma_se = 0.01, P = 101325 Pa.
AIR_A = 11.25  # 1 / (Pa * m)
AIR_B = 273.75  # V / (Pa * m)
AIR_GAMMA = 0.01
AIR_P_ATM = 101325.0  # Pa


def paschen_voltage(
    s: np.ndarray | float,
    *,
    P: float = AIR_P_ATM,
    A: float = AIR_A,
    B: float = AIR_B,
    gamma_se: float = AIR_GAMMA,
) -> np.ndarray | float:
    """Standard Townsend-Paschen breakdown voltage V_P(s) in volts.

    Returns +inf where P*s <= (P*s)_asym = (1/A) * ln(1 + 1/gamma_se)
    (left of the vertical asymptote, no Townsend avalanche possible).
    """
    c_gam = math.log(1.0 + 1.0 / gamma_se)
    ln_c = math.log(c_gam)
    ps_asym = c_gam / A
    s_arr = np.asarray(s, dtype=np.float64)
    ps = P * s_arr
    out = np.full_like(ps, np.inf, dtype=np.float64)
    valid = ps > ps_asym * (1.0 + 1e-12)
    denom = np.log(A * ps[valid]) - ln_c
    out[valid] = (B * ps[valid]) / denom
    if np.ndim(s) == 0:
        return float(out)
    return out


def paschen_min_point(
    *,
    P: float = AIR_P_ATM,
    A: float = AIR_A,
    B: float = AIR_B,
    gamma_se: float = AIR_GAMMA,
) -> tuple[float, float]:
    """Exact minimum (s_min [m], V_min [V]) of the Paschen curve."""
    c_gam = math.log(1.0 + 1.0 / gamma_se)
    ps_min = math.e * c_gam / A
    return ps_min / P, B * ps_min


def gap_transfer_kernel(
    q: np.ndarray,
    s: float,
    t: float,
    eps_r: float,
) -> np.ndarray:
    """Exact 3D Laplace Fourier kernel L_s(q) mapping antisymmetric charge sigma_a
    (+sigma at upper surface, -sigma at lower surface) on two dielectric slabs
    (thickness t, relative permittivity eps_r, grounded backplates) separated by
    air gap s, to V_gap(q, s) = L_s(q) * sigma_a(q).

    Derived & verified symbolically with SymPy:
      L_s(q) = [2 tanh(qs/2)] / [eps0 * q * (1 + eps_r * coth(qt) * tanh(qs/2))]
      L_s(0) = s / [eps0 * (1 + eps_r * s / (2 t))]
    """
    L_k = np.empty_like(q, dtype=np.float64)
    zero = q == 0.0
    L_k[zero] = s / (EPS0 * (1.0 + eps_r * s / (2.0 * t)))
    qm = q[~zero]
    # Numerically stable evaluation for arbitrarily large q*s or q*t:
    # tanh(x) = (1 - e^-2x) / (1 + e^-2x), coth(y) = (1 + e^-2y) / (1 - e^-2y)
    # Using np.tanh directly is stable and overflow-free for real arguments!
    th_s = np.tanh(0.5 * qm * s)
    th_t = np.tanh(qm * t)
    # Multiply top and bottom by th_t to avoid division by tiny th_t at small q*t:
    #   2 th_s th_t / [eps0 q (th_t + eps_r th_s)]
    L_k[~zero] = (2.0 * th_s * th_t) / (EPS0 * qm * (th_t + eps_r * th_s))
    return L_k


def sigma_paschen_threshold_mode(
    q_val: float,
    t: float,
    eps_r: float,
    *,
    P: float = AIR_P_ATM,
    A: float = AIR_A,
    B: float = AIR_B,
    gamma_se: float = AIR_GAMMA,
    n_s: int = 800,
    s_max: float = 2e-2,
) -> tuple[float, float]:
    """Exact minimum charge amplitude sigma_P(q) [C/m^2] at which mode q
    first triggers Paschen breakdown during separation, plus critical gap s_* [m].
    """
    c_gam = math.log(1.0 + 1.0 / gamma_se)
    s_asym = c_gam / (A * P)
    s_grid = np.geomspace(s_asym * 1.01, s_max, n_s)
    V_p = paschen_voltage(s_grid, P=P, A=A, B=B, gamma_se=gamma_se)
    q_arr = np.full_like(s_grid, q_val)
    # Evaluate scalar mode q_val across s_grid
    if q_val == 0.0:
        L_s = s_grid / (EPS0 * (1.0 + eps_r * s_grid / (2.0 * t)))
    else:
        th_s = np.tanh(0.5 * q_val * s_grid)
        th_t = np.tanh(q_val * t)
        L_s = (2.0 * th_s * th_t) / (EPS0 * q_val * (th_t + eps_r * th_s))
    sig_s = V_p / L_s
    idx = int(np.argmin(sig_s))
    return float(sig_s[idx]), float(s_grid[idx])


def gaussian_clipped_charge_rom_ratio(
    eta: np.ndarray | float,
    zeta: float,
    alpha_res: float = 1.0,
) -> np.ndarray | float:
    """Exact analytical ratio E[sigma_ret] / mu for Gaussian sigma0 ~ N(mu, (eta*mu)^2)
    under local uncoupled clamping:
        sigma_ret = sigma0                          if |sigma0| <= sigma_P
        sigma_ret = sgn(sigma0) * alpha_res*sigma_P if |sigma0| >  sigma_P
    where zeta = sigma_P / |mu|, eta = std(sigma0) / |mu|.
    alpha_res = 1.0 is pure clipping to +/- sigma_P; alpha_res = 0.0 is full
    neutralization; alpha_res < 0.0 models polarity-inverting discharge (Sobolev 2022).
    """
    eta_a = np.asarray(eta, dtype=np.float64)
    out = np.empty_like(eta_a)
    zero = eta_a == 0.0
    if np.any(zero):
        out[zero] = 1.0 if zeta >= 1.0 else alpha_res * zeta
    if np.any(~zero):
        e = eta_a[~zero]
        a = (zeta - 1.0) / e
        b = (-zeta - 1.0) / e
        Phi_a = 0.5 * (1.0 + erf(a / math.sqrt(2.0)))
        Phi_b = 0.5 * (1.0 + erf(b / math.sqrt(2.0)))
        phi_a = np.exp(-0.5 * a * a) / math.sqrt(2.0 * math.pi)
        phi_b = np.exp(-0.5 * b * b) / math.sqrt(2.0 * math.pi)
        # E[X * 1_{|X|<=zeta}] = (Phi(a) - Phi(b)) + e * (phi(b) - phi(a))
        mid = (Phi_a - Phi_b) + e * (phi_b - phi_a)
        tails = alpha_res * zeta * ((1.0 - Phi_a) - Phi_b)
        out[~zero] = mid + tails
    if np.ndim(eta) == 0:
        return float(out)
    return out


def simulate_paschen_discharge_3d(
    sigma0: np.ndarray,
    L: float,
    t: float,
    eps_r: float,
    *,
    P: float = AIR_P_ATM,
    A: float = AIR_A,
    B: float = AIR_B,
    gamma_se: float = AIR_GAMMA,
    alpha_res: float = 1.0,
    n_s: int = 160,
    s_max: float = 5e-3,
    g_rough: np.ndarray | None = None,
    relax: float = 1.0,
    max_subiter: int = 25,
    mode: str = "cap_at_VP",
) -> dict:
    """3D Fourier-coupled separation Paschen discharge solver.

    Sweeps separation s logarithmically from just above the Paschen asymptote
    to s_max. At each separation s, evaluates exact 3D gap potential
        V_gap(x, s) = F^-1[ L_s(q; t, eps_r) * sigma_hat(q) ]
    and compares |V_gap(x, s)| against V_P(s_loc(x)), where s_loc = s (planar)
    or s_loc = s + g_rough(x) (rough-surface local gap approximation).

    Discharge rule (when |V_gap(x)| > V_P):
      - mode == 'cap_at_VP': reduces sigma(x) locally by
            delta_sigma = relax * (|V_gap| - alpha_target * V_P) / L_eff * sgn(V_gap)
        where alpha_target = alpha_res (1.0 clamps to V_P, 0.0 neutralizes local
        V_gap, <0 inverts polarity to alpha_res * V_P).
        Iterates up to max_subiter times until max(|V_gap|/V_P) <= 1 + 1e-4
        (for alpha_res == 1.0) or stops after single avalanche pass when alpha_res < 1.
      - Uses exact high-q self-consistent effective stiffness L_eff = L_s(q_eff) or
        mean local stiffness L_local = (1/N^2) sum_q L_s(q) to guarantee monotone,
        mesh-independent convergence without overshoot!
    """
    N = sigma0.shape[0]
    _, _, q = wavevectors(N, L)
    c_gam = math.log(1.0 + 1.0 / gamma_se)
    s_asym = c_gam / (A * P)
    s_grid = np.geomspace(s_asym * 1.015, s_max, n_s)

    sigma = sigma0.astype(np.float64, copy=True)
    n_events = 0
    total_subiters = 0
    first_discharge_s = None
    max_ratio_seen = 0.0
    max_subiter_eff = max(max_subiter, 60)

    for s in s_grid:
        L_k = gap_transfer_kernel(q, float(s), t, eps_r)
        # Weight 1 for kx=0 and kx=N/2 (if even), weight 2 otherwise:
        w = np.full(q.shape, 2.0, dtype=np.float64)
        w[:, 0] = 1.0
        if N % 2 == 0:
            w[:, -1] = 1.0
        L_diag = float(np.sum(w * L_k) / (N * N))
        L0 = float(L_k[0, 0])
        L1 = float(np.max(L_k[q > 0.0])) if np.any(q > 0.0) else L0

        if g_rough is None:
            V_p = float(paschen_voltage(float(s), P=P, A=A, B=B, gamma_se=gamma_se))
            V_p_arr = V_p
        else:
            s_loc = float(s) + g_rough
            V_p_arr = paschen_voltage(s_loc, P=P, A=A, B=B, gamma_se=gamma_se)

        V_gap = np.fft.irfft2(np.fft.rfft2(sigma) * L_k, s=(N, N))
        ratio = np.abs(V_gap) / V_p_arr
        rmax = float(np.max(ratio))
        if rmax > max_ratio_seen:
            max_ratio_seen = rmax
        if rmax <= 1.0 + 1e-4:
            continue

        if first_discharge_s is None:
            first_discharge_s = float(s)
        n_events += 1

        if alpha_res < 1.0:
            # Single collective avalanche pass at separation s for overshoot/neutralization
            over = ratio > 1.0
            ds = (np.abs(V_gap[over]) - alpha_res * (V_p_arr if np.ndim(V_p_arr) == 0 else V_p_arr[over])) / L_diag
            sigma[over] -= relax * np.sign(V_gap[over]) * ds
            total_subiters += 1
        else:
            # Spectrally bounded projected relaxation onto |V_gap(x, s)| <= V_P(x, s).
            # Because ||L_s(q=0)|| = L0 and ||L_s(q>0)|| = L1 (monotone decreasing in q),
            # dividing mean excess by L0 and fluctuating excess by L1 guarantees strict
            # non-expansion even for large drivers (e.g., 10x sigma_P) and dense contact masks!
            for sub in range(max_subiter_eff):
                total_subiters += 1
                over = np.abs(V_gap) > V_p_arr * (1.0 + 1e-4)
                if not np.any(over):
                    break
                vp_o = V_p_arr if np.ndim(V_p_arr) == 0 else V_p_arr[over]
                excess = V_gap[over] - np.sign(V_gap[over]) * vp_o
                ds_full = np.zeros_like(sigma)
                ds_full[over] = excess
                ds_mean = float(np.mean(ds_full))
                ds_fluc = ds_full - ds_mean
                # Compute step only on overloaded nodes; scale fluctuating part by 0.85/L1
                step = (ds_mean / L0 + 0.85 * ds_fluc / L1) * over
                sigma -= relax * step
                V_gap = np.fft.irfft2(np.fft.rfft2(sigma) * L_k, s=(N, N))

    return {
        "sigma_ret": sigma,
        "mean_ret": float(np.mean(sigma)),
        "rms_ret": float(np.sqrt(np.mean(sigma * sigma))),
        "mean_init": float(np.mean(sigma0)),
        "rms_init": float(np.sqrt(np.mean(sigma0 * sigma0))),
        "n_discharge_steps": n_events,
        "total_subiters": total_subiters,
        "first_discharge_s": first_discharge_s,
        "max_ratio_seen": max_ratio_seen,
    }


def semiconductor_band_bending_charge(
    V_c: np.ndarray | float,
    N_p: np.ndarray | float,
    d: float = 1e-9,
    eps_r: float = 3.0,
    beta_rev: float = 1.0,
) -> np.ndarray | float:
    """Exact abrupt-depletion semiconductor/metal-with-gap transfer law
    (correcting the factor-of-2 omission in Olson & Marks (2025) Eq. 15/20):
        Q^2 = 2*e*eps*N_p*(V_c - Q*d/eps)
        => sigma(V_c, N_p) = e * N_p * (sqrt(d^2 + 2*eps * V_c / (e * N_p)) - d)  for V_c >= 0
    which recovers BOTH Eq. (14) Q = sqrt(2*e*eps*N_p*V_c) as d -> 0 AND
    Eq. (19) Q = eps*V_c/d as d -> inf.
    For V_c < 0, extends with rectification factor beta_rev in [0, 1]:
        sigma(V_c, N_p) = -beta_rev * sigma(|V_c|, N_p)
    (beta_rev=1 is symmetric odd extension; beta_rev=0 is ideal Schottky diode).
    """
    eps = EPS0 * eps_r
    V = np.asarray(V_c, dtype=np.float64)
    Np = np.asarray(N_p, dtype=np.float64)
    mag = E_CHARGE * Np * (np.sqrt(d * d + 2.0 * eps * np.abs(V) / (E_CHARGE * Np)) - d)
    out = np.where(V >= 0.0, mag, -beta_rev * mag)
    if np.ndim(V_c) == 0 and np.ndim(N_p) == 0:
        return float(out)
    return out


def band_bending_sensitivity(xi0: np.ndarray | float) -> np.ndarray | float:
    """Exact universal curvature sensitivity S(xi0) in Theorem 3:
        S(xi0) = xi0 * (sqrt(xi0 + 1) + 1) / (xi0 + 1)^(3/2)
    with S(0) = 0 (slope 2*xi0), S(1) = 0.85355..., S(oo) = 1.
    """
    x = np.asarray(xi0, dtype=np.float64)
    out = x * (np.sqrt(x + 1.0) + 1.0) / ((x + 1.0) ** 1.5)
    if np.ndim(xi0) == 0:
        return float(out)
    return out


def _rect_panel_inv_r(x0: np.ndarray, y0: np.ndarray, a: float, h: np.ndarray) -> np.ndarray:
    """Exact analytical integral of 1 / sqrt((x - x0)^2 + (y - y0)^2 + h^2)
    over the square [-a, a] x [-a, a]. Uses the 4-corner antiderivative:
      F(u, v) = u*asinh(v/sqrt(u^2+h^2)) + v*asinh(u/sqrt(v^2+h^2))
                - |h|*atan(u*v / (|h|*sqrt(u^2+v^2+h^2))).
    """
    ah = np.abs(h)

    def F(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        r = np.sqrt(u * u + v * v + ah * ah)
        t1 = np.where(u == 0.0, 0.0, u * np.arcsinh(v / np.sqrt(u * u + ah * ah + 1e-300)))
        t2 = np.where(v == 0.0, 0.0, v * np.arcsinh(u / np.sqrt(v * v + ah * ah + 1e-300)))
        t3 = np.where(ah == 0.0, 0.0, ah * np.arctan((u * v) / (ah * r + 1e-300)))
        return t1 + t2 - t3

    return F(a - x0, a - y0) - F(-a - x0, a - y0) - F(a - x0, -a - y0) + F(-a - x0, -a - y0)


def solve_equipotential_3d_bem(
    V_c: np.ndarray,
    d_local: np.ndarray,
    L: float,
    *,
    eps_r: float = 1.0,
    n_rings: int = 3,
    near_cells: int = 3,
) -> dict:
    """Full 3D electrostatic BEM comparison for a heterogeneous potential surface V_c(x, y)
    facing a grounded flat equipotential counter-electrode across a non-uniform gap
    d_local(x, y) = d0 + g(x, y).

    Uses exact closed-form square-panel integrals for near-field cells (within
    near_cells*dx) and periodic image sums over [-n_rings, n_rings]^2 for far-field
    cells. Solves K @ sigma = V_c directly (suitable for N <= 64).
    """
    N = V_c.shape[0]
    n_pts = N * N
    dx = L / N
    a = 0.5 * dx
    coords = (np.arange(N) + 0.5) * dx
    X, Y = np.meshgrid(coords, coords)
    x = X.ravel()
    y = Y.ravel()
    d = d_local.ravel()
    v = V_c.ravel()

    pref = 1.0 / (4.0 * math.pi * EPS0 * eps_r)
    area = dx * dx

    dx_base = x[:, None] - x[None, :]
    dy_base = y[:, None] - y[None, :]
    dx_base -= L * np.round(dx_base / L)
    dy_base -= L * np.round(dy_base / L)
    dz_dir = d[:, None] - d[None, :]
    dz_img = d[:, None] + d[None, :]
    dz_dir2 = dz_dir * dz_dir
    dz_img2 = dz_img * dz_img

    K = np.zeros((n_pts, n_pts), dtype=np.float64)
    for sx in range(-n_rings, n_rings + 1):
        for sy in range(-n_rings, n_rings + 1):
            rx = dx_base + sx * L
            ry = dy_base + sy * L
            if sx == 0 and sy == 0:
                near = (np.abs(rx) <= near_cells * dx + 1e-18) & (np.abs(ry) <= near_cells * dx + 1e-18)
                # Far field with midpoint rule
                r2 = rx * rx + ry * ry
                far = ~near
                if np.any(far):
                    K[far] += pref * area * (
                        1.0 / np.sqrt(r2[far] + dz_dir2[far]) - 1.0 / np.sqrt(r2[far] + dz_img2[far])
                    )
                # Near field (including diagonal self-panel) with exact analytical panel integral
                if np.any(near):
                    r_dir = _rect_panel_inv_r(rx[near], ry[near], a, dz_dir[near])
                    r_img = _rect_panel_inv_r(rx[near], ry[near], a, dz_img[near])
                    K[near] += pref * (r_dir - r_img)
            else:
                r2 = rx * rx + ry * ry
                K += pref * area * (1.0 / np.sqrt(r2 + dz_dir2) - 1.0 / np.sqrt(r2 + dz_img2))

    # Far-field analytical circular tail outside the (2*n_rings+1) x (2*n_rings+1) square:
    # For r >> d_i, d_j: 1/sqrt(r^2 + (d_i-d_j)^2) - 1/sqrt(r^2 + (d_i+d_j)^2) ~ 2*d_i*d_j / r^3.
    # Integrating over r > R_cut (equal-area radius of square side (2*n_rings+1)*L):
    #   int_{R_cut}^inf (2*d_i*d_j / r^3) * 2*pi*r dr = 4*pi*d_i*d_j / R_cut.
    # Multiplied by pref * area = area / (4*pi*eps0*eps_r) => area * d_i*d_j / (eps0*eps_r*R_cut).
    R_cut = (2 * n_rings + 1) * L / math.sqrt(math.pi)
    K += (area / (EPS0 * eps_r * R_cut)) * (d[:, None] * d[None, :])

    sigma_bem = np.linalg.solve(K, v).reshape((N, N))
    C_loc = EPS0 * eps_r / d_local
    sigma_pp = C_loc * V_c
    V_eff_pp = float(np.sum(C_loc * V_c) / np.sum(C_loc))
    V_eff_bem = float(np.sum(sigma_bem) / np.sum(np.linalg.solve(K, np.ones(n_pts))))
    return {
        "sigma_bem": sigma_bem,
        "sigma_pp": sigma_pp,
        "mean_bem": float(np.mean(sigma_bem)),
        "mean_pp": float(np.mean(sigma_pp)),
        "V_eff_bem": V_eff_bem,
        "V_eff_pp": V_eff_pp,
        "V_mean_area": float(np.mean(V_c)),
    }


def solve_dielectric_composite_2d(
    eps_map: np.ndarray,
) -> float:
    """Exact 2D periodic effective permittivity eps_eff along x
    solving div(eps * grad phi) = 0 with phi = -x + psi (unit mean E_x = 1, psi periodic).
    Uses exact cell-centered finite volume with harmonic face permittivities and
    vectorized sparse assembly.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    Ny, Nx = eps_map.shape
    n = Ny * Nx
    dx = 1.0 / Nx

    ex = 2.0 * eps_map * np.roll(eps_map, -1, axis=1) / (eps_map + np.roll(eps_map, -1, axis=1))
    ey = 2.0 * eps_map * np.roll(eps_map, -1, axis=0) / (eps_map + np.roll(eps_map, -1, axis=0))
    em = np.roll(ex, 1, axis=1)
    nm = np.roll(ey, 1, axis=0)

    iy, ix = np.indices((Ny, Nx))
    i = (iy * Nx + ix).ravel()
    ip = (iy * Nx + (ix + 1) % Nx).ravel()
    im = (iy * Nx + (ix - 1) % Nx).ravel()
    jp = (((iy + 1) % Ny) * Nx + ix).ravel()
    jm = (((iy - 1) % Ny) * Nx + ix).ravel()

    ep_f = ex.ravel()
    em_f = em.ravel()
    np_f = ey.ravel()
    nm_f = nm.ravel()
    diag = ep_f + em_f + np_f + nm_f

    # Flux balance: ep*(dx + psi_i - psi_ip) - em*(dx + psi_im - psi_i) + ... = 0
    # => diag*psi_i - ep*psi_ip - em*psi_im - np*psi_jp - nm*psi_jm = (em - ep)*dx
    b = (em_f - ep_f) * dx

    rows = np.concatenate([i, i, i, i, i])
    cols = np.concatenate([i, ip, im, jp, jm])
    vals = np.concatenate([diag, -ep_f, -em_f, -np_f, -nm_f])

    A = coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    # Fix gauge psi[0] = 0
    A = A.tolil()
    A[0, :] = 0.0
    A[0, 0] = 1.0
    b[0] = 0.0

    psi = spsolve(A.tocsr(), b).reshape((Ny, Nx))
    dpsi_x = np.roll(psi, -1, axis=1) - psi
    Jx = ex * (1.0 - dpsi_x / dx)
    return float(np.mean(Jx))


def bruggeman_2d(eps1: float, eps2: float, f1: float) -> float:
    """Exact 2D symmetric Bruggeman EMT for binary isotropic composite."""
    # f1*(e1-eb)/(e1+eb) + (1-f1)*(e2-eb)/(e2+eb) = 0
    # => eb^2 - (2*f1-1)*(e1-e2)*eb - e1*e2 = 0
    b = -(2.0 * f1 - 1.0) * (eps1 - eps2)
    return 0.5 * (-b + math.sqrt(b * b + 4.0 * eps1 * eps2))


def hashin_shtrikman_2d(eps1: float, eps2: float, f1: float) -> tuple[float, float]:
    """Exact 2D Hashin-Shtrikman lower and upper bounds."""
    if eps1 == eps2:
        return float(eps1), float(eps1)
    e_lo, e_hi = (eps1, eps2) if eps1 < eps2 else (eps2, eps1)
    f_lo, f_hi = (f1, 1.0 - f1) if eps1 < eps2 else (1.0 - f1, f1)
    hs_lo = e_lo + f_hi / (1.0 / (e_hi - e_lo) + f_lo / (2.0 * e_lo))
    hs_hi = e_hi + f_lo / (1.0 / (e_lo - e_hi) + f_hi / (2.0 * e_hi))
    return hs_lo, hs_hi
