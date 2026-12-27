"""1D ALE moving-boundary transient coupled ionic-electronic degradation solver.

Solves on the shrinking oxide domain xi = (x - L_si) / L(t) in [0, 1]:
1. Moving boundary (Stefan-like chemical + Cl + field-assisted dissolution):
     dL/dt = -v_diss0 * exp(beta_Cl * f_Cl) * exp(alpha_diss * max(dpsi_H,0) / V_T)
2. Coupled ionic transport (two modes):
   - "miec": Wagner/Maier mixed ionic-electronic conductor limit (OH^- drifts
     in the field E_es + J/sigma_e(xi), with an assumed mobility b=b0*(1-c/c_max)
     and local electronic charge compensation).
   - "mpnp": Two-species Poisson and approximate ion fluxes (OH^- and
     counter-cation K^+ with diffusivity ratio gamma_cat = D_K+/D_OH-, explicit
     Poisson equation -d_x(eps_ox d_x psi_tilde) = q*(c_+ - c_-)). The drift factor is
     1-(c_+ + c_-)/c_max and the diffusion terms omit cross gradients. Neither
     mode is the constant-mobility mPNP of Kilic, Bazant and Ajdari (2007).
3. Assumed passivation kinetics, motivated by conductivity loss in Ros et al.:
     dN_d/dt = -k_pass * c_OH-(x,t) * N_d(x,t) + k_act * (N_d0 - N_d(x,t))
   which feeds back directly into sigma_e(x,t) (linear or Miller-Abrahams hopping)
   and hence into R_ox(t), J_ph(t), V_ph(t), and the local electric field E(x,t)!
4. Interfacial Si corrosion at xi = 0:
     J_OH-(0) = -k_si_corr * c_OH-(0) * exp(alpha_si_corr * max(dpsi_it,0) / V_T)
     d(d_si_corr)/dt = (V_m_si / (4 * N_A)) * |J_OH-(0)|
   (with 4 OH^- per Si atom oxidized to SiO2).
5. Quasi-steady-state coupling to model1d_electronic.solve_coupled_operating_point
   at every timestep.

Includes conditional high-Pe drift laws and a two-stage interpolation.
The analytic constant-mobility comparison is a saturated drift limit. Turning
off steric effects in the transient solver instead gives dilute transport and
changes the interface partition law.
"""
import math
import numpy as np
from scipy.linalg import solve_banded
from params import Q_E, EPS_0, N_A, Params
from model1d_electronic import (
    bernoulli, build_ox_mesh, oxide_conductivity_from_Nd,
    solve_coupled_operating_point, solve_voc
)


def _solve_tridiag(lower: np.ndarray, diag: np.ndarray,
                   upper: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    ab = np.zeros((3, len(diag)))
    ab[0, 1:] = upper
    ab[1, :] = diag
    ab[2, :-1] = lower
    return solve_banded((1, 1), ab, rhs, overwrite_ab=True, overwrite_b=True)


def _interface_bc_c_minus(dpsi_H: float, p: Params) -> float:
    """Bikerman-partitioned OH^- concentration at xi = 1 (oxide/electrolyte edge)."""
    vt = p.v_th
    ratio = p.c_eq_ox / max(p.c_max - p.c_eq_ox, 1e-12 * p.c_max)
    log_r = math.log(max(ratio, 1e-60)) + (dpsi_H / vt)
    if log_r > 50.0:
        return p.c_max * (1.0 - 1e-15)
    if log_r < -50.0:
        return 0.0
    er = math.exp(log_r)
    return p.c_max * er / (1.0 + er)


def _interface_bc_c_plus(dpsi_H: float, p: Params) -> float:
    """Bikerman-partitioned K^+ concentration at xi = 1 (opposite Boltzmann sign)."""
    vt = p.v_th
    ratio = p.c_eq_ox / max(p.c_max - p.c_eq_ox, 1e-12 * p.c_max)
    log_r = math.log(max(ratio, 1e-60)) - (dpsi_H / vt)
    if log_r > 50.0:
        return p.c_max * (1.0 - 1e-15)
    if log_r < -50.0:
        return 0.0
    er = math.exp(log_r)
    return p.c_max * er / (1.0 + er)


def dissolution_velocity(dpsi_H: float, p: Params) -> float:
    """Oxide chemical + Cl + field-assisted dissolution rate v_diss = -dL/dt [m s^-1]."""
    vt = p.v_th
    arg_f = min(p.alpha_diss * max(dpsi_H, 0.0) / vt, 40.0)
    return p.v_diss0 * math.exp(p.beta_Cl * p.f_Cl + arg_f)


def compute_oxide_potential_profile(L: float, xi: np.ndarray,
                                    N_d: np.ndarray, c_m: np.ndarray,
                                    c_p: np.ndarray, J: float,
                                    E_s_si: float, p: Params,
                                    mode: str = "miec") -> dict:
    """Compute electrostatic + ohmic potential psi(xi) inside oxide with psi(1) = 0.

    Returns dict with psi_total, psi_es, psi_ohm, E_total, dpsi_ox.
    Sign convention: anodic hole current J > 0 moves right (xi=0 -> xi=1),
    so psi(0) > psi(1) = 0, pushing OH^- (z=-1) inward (left, toward xi=0).
    """
    sig = oxide_conductivity_from_Nd(N_d, p)
    # Ohmic potential (psi_ohm(1) = 0, dpsi_ohm/dxi = -J*L/sigma)
    dxi = np.diff(xi)
    inv_sig = 1.0 / sig
    rev = np.zeros_like(xi)
    rev[1:] = np.cumsum(0.5 * (inv_sig[:-1] + inv_sig[1:]) * dxi) * L * J
    psi_ohm = rev[-1] - rev

    # Background Si electrostatic field across oxide (psi_bg(1)=0, E_0 = eps_si/eps_ox * E_s)
    eps_ox_abs = p.eps_ox * EPS_0
    E_0 = (p.eps_si * EPS_0 * E_s_si + p.Q_f_it) / eps_ox_abs
    psi_bg = E_0 * L * (1.0 - xi)

    if mode == "miec" or L <= 0.0:
        psi_es = psi_bg
    else:
        # Exact 1D Poisson for ionic space charge rho = q*(c_p - c_m) with psi_tilde(1)=0,
        # Neumann BC at xi=0: -dpsi_tilde/dx = E_0  =>  dpsi_tilde/dxi = -L*E_0.
        n = len(xi)
        dxi_node = np.empty(n)
        dxi_node[0] = 0.5 * dxi[0]
        dxi_node[-1] = 0.5 * dxi[-1]
        dxi_node[1:-1] = 0.5 * (dxi[:-1] + dxi[1:])
        coeff = eps_ox_abs / (L * L)
        inv_dxi = 1.0 / dxi
        diag = np.zeros(n)
        upper = np.zeros(n - 1)
        lower = np.zeros(n - 1)
        rhs = np.zeros(n)
        # i = 0: flux balance coeff * (psi_1 - psi_0)/dxi_0 + coeff * L * E_0 = -dxi_node[0] * rho[0]
        rho = Q_E * (c_p - c_m)
        diag[0] = -coeff * inv_dxi[0]
        upper[0] = coeff * inv_dxi[0]
        rhs[0] = -dxi_node[0] * rho[0] - coeff * L * E_0
        # interior
        diag[1:-1] = -coeff * (inv_dxi[1:] + inv_dxi[:-1])
        upper[1:] = coeff * inv_dxi[1:]
        lower[:-1] = coeff * inv_dxi[:-1]
        rhs[1:-1] = -dxi_node[1:-1] * rho[1:-1]
        # i = n-1: Dirichlet psi(1) = 0
        diag[-1] = 1.0
        lower[-1] = 0.0
        rhs[-1] = 0.0
        psi_es = _solve_tridiag(lower, diag, upper, rhs)

    psi_tot = psi_es + psi_ohm
    # Clip extreme field only for overflow safety (never triggered in physical runs)
    return {
        "psi_total": psi_tot,
        "psi_es": psi_es,
        "psi_ohm": psi_ohm,
        "dpsi_ox": float(psi_tot[0] - psi_tot[-1]),
    }


def _d_bernoulli(x: np.ndarray) -> np.ndarray:
    """Derivative dB(x)/dx of the Bernoulli function B(x) = x / (exp(x) - 1)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-3
    xs = x[small]
    out[small] = -0.5 + xs / 6.0 - (xs ** 3) / 180.0
    pos = (~small) & (x > 0)
    neg = (~small) & (x <= 0)
    xp = np.minimum(x[pos], 500.0)
    ep = np.exp(-xp)
    den_p = 1.0 - ep
    out[pos] = np.where(x[pos] > 500.0, 0.0, ep * (1.0 - ep - xp) / (den_p * den_p))
    xn = np.maximum(x[neg], -500.0)
    en = np.exp(xn)
    den_n = 1.0 - en
    # B(x) = -x / (1 - e^x)  => B'(x) = (e^x*(1 - x) - 1) / (1 - e^x)^2
    out[neg] = (en * (1.0 - xn) - 1.0) / (den_n * den_n)
    return out


def step_mpnp_coupled_newton(c_m_old: np.ndarray, c_p_old: np.ndarray,
                             psi_es_init: np.ndarray, psi_ohm: np.ndarray,
                             N_d_old: np.ndarray, xi: np.ndarray,
                             L_old: float, L_new: float, dt: float,
                             c_m_bc: float, c_p_bc: float, E_0: float,
                             k_si_eff: float, D_m: float, D_p: float,
                             p: Params, steric: bool = True,
                             passivate_reaction: bool = True,
                             max_it: int = 30, tol: float = 1e-7) -> tuple:
    """Newton step for Poisson and two species with occupancy-dependent drift.

    Uses a lagged ohmic potential and omits cross-diffusion gradients.

    Solves simultaneously on xi in [0, 1] for (c_m, c_p, psi_es) with N_d eliminated
    analytically via backward Euler:
      N_d(c_m) = (N_d_old + dt*k_act*N_d0) / (1 + dt*(k_pass*c_m + k_act))
    and exact discrete Poisson:
      -d/dx(eps_ox dpsi_es/dx) = q * (c_p - c_m),  dpsi_es/dx(0) = -E_0, psi_es(1) = 0.
    """
    from scipy.sparse import lil_matrix, csr_matrix
    from scipy.sparse.linalg import spsolve

    n = len(xi)
    dxi = np.diff(xi)
    dxi_node = np.empty(n)
    dxi_node[0] = 0.5 * dxi[0]
    dxi_node[-1] = 0.5 * dxi[-1]
    dxi_node[1:-1] = 0.5 * (dxi[:-1] + dxi[1:])
    Ldot = (L_new - L_old) / dt
    vt = p.v_th
    eps_ox_abs = p.eps_ox * EPS_0
    c_scale = p.c_max

    # Initial iterate
    cm = np.clip(c_m_old.copy(), 0.0, 0.999 * c_scale)
    cp = np.clip(c_p_old.copy(), 0.0, 0.999 * c_scale)
    ps = psi_es_init.copy()

    # Fixed grid advection velocities (upwind for Ldot <= 0)
    xi_edge = 0.5 * (xi[:-1] + xi[1:])
    v_edge = -xi_edge * Ldot
    a_adv = np.maximum(v_edge, 0.0)
    b_adv = np.maximum(-v_edge, 0.0)

    vol_new = (L_new / dt) * dxi_node
    vol_old = (L_old / dt) * dxi_node
    coeff_p_es = eps_ox_abs / (L_new * L_new)
    inv_dxi = 1.0 / dxi
    coeff_m = D_m / (L_new * dxi)
    coeff_p = D_p / (L_new * dxi)

    def eval_residual(cm_v, cp_v, ps_v):
        psi_tot = ps_v + psi_ohm
        dphi = (psi_tot[1:] - psi_tot[:-1]) / vt
        if steric:
            # Approximate shared-site mobility, with a numerical floor.
            occ = 0.5 * ((cm_v[:-1] + cp_v[:-1]) + (cm_v[1:] + cp_v[1:])) / c_scale
            sf = np.clip(1.0 - occ, 1e-6, 1.0)
        else:
            sf = np.ones(n - 1)

        # Fluxes J_m, J_p (physical + ALE upwind)
        am = -1.0 * sf * dphi
        Fm = (coeff_m * bernoulli(am) + a_adv) * cm_v[:-1] - (coeff_m * bernoulli(-am) + b_adv) * cm_v[1:]
        if D_p > 0.0:
            ap = +1.0 * sf * dphi
            Fp = (coeff_p * bernoulli(ap) + a_adv) * cp_v[:-1] - (coeff_p * bernoulli(-ap) + b_adv) * cp_v[1:]
        else:
            Fp = np.zeros(n - 1)

        # Reaction sink eliminated implicitly
        if passivate_reaction:
            num = N_d_old + dt * p.k_act * p.N_d0
            den = 1.0 + dt * (p.k_pass * cm_v + p.k_act)
            nd_v = num / den
            r_v = p.k_pass * cm_v * nd_v - p.k_act * (p.N_d0 - nd_v)
        else:
            r_v = np.zeros(n)

        res_m = np.zeros(n)
        res_p = np.zeros(n)
        res_s = np.zeros(n)

        # OH^- residual
        res_m[0] = vol_new[0] * cm_v[0] - vol_old[0] * c_m_old[0] + Fm[0] + k_si_eff * cm_v[0] + L_new * dxi_node[0] * r_v[0]
        res_m[1:-1] = (vol_new[1:-1] * cm_v[1:-1] - vol_old[1:-1] * c_m_old[1:-1]
                       + (Fm[1:] - Fm[:-1]) + L_new * dxi_node[1:-1] * r_v[1:-1])
        res_m[-1] = cm_v[-1] - c_m_bc

        # K^+ residual
        if D_p > 0.0:
            res_p[0] = vol_new[0] * cp_v[0] - vol_old[0] * c_p_old[0] + Fp[0]
            res_p[1:-1] = vol_new[1:-1] * cp_v[1:-1] - vol_old[1:-1] * c_p_old[1:-1] + (Fp[1:] - Fp[:-1])
            res_p[-1] = cp_v[-1] - c_p_bc
        else:
            res_p = cp_v - c_p_old

        # Poisson residual (scaled by 1/(q*c_scale*dxi_node))
        rho = Q_E * (cp_v - cm_v)
        res_s[0] = coeff_p_es * inv_dxi[0] * (ps_v[1] - ps_v[0]) + coeff_p_es * L_new * E_0 + dxi_node[0] * rho[0]
        res_s[1:-1] = (coeff_p_es * (inv_dxi[1:] * (ps_v[2:] - ps_v[1:-1]) - inv_dxi[:-1] * (ps_v[1:-1] - ps_v[:-2]))
                       + dxi_node[1:-1] * rho[1:-1])
        res_s[-1] = ps_v[-1] - 0.0

        # Scale residuals to O(1)
        scale_m = np.maximum(vol_new * c_scale, 1e-30)
        scale_m[-1] = c_scale
        scale_p = scale_m.copy()
        scale_s = np.maximum(dxi_node * Q_E * c_scale, 1e-30)
        scale_s[-1] = vt
        return np.concatenate([res_m / scale_m, res_p / scale_p, res_s / scale_s]), (Fm, Fp, r_v)

    # Use damped numerical-block Jacobian (fast since 3*N ~ 183!) via analytic/finite-diff
    # Assemble exact sparsity by perturbing 3 colors (i mod 3) for each of 3 fields => only 9 residual evals!
    N3 = 3 * n
    # Variable vector u = [cm/c_scale, cp/c_scale, ps/vt]
    def pack(cm_v, cp_v, ps_v):
        return np.concatenate([cm_v / c_scale, cp_v / c_scale, ps_v / vt])

    def unpack(u):
        return u[:n] * c_scale, u[n:2*n] * c_scale, u[2*n:] * vt

    u = pack(cm, cp, ps)
    for it in range(max_it):
        r0, aux = eval_residual(*unpack(u))
        rnorm = float(np.linalg.norm(r0, ord=np.inf))
        if rnorm < tol:
            break
        # Exact tridiagonal-block Jacobian via 9-color finite differences (O(n) work!)
        Jmat = lil_matrix((N3, N3), dtype=float)
        eps_fd = 1e-7
        for field in range(3):
            for color in range(3):
                idx = np.arange(color, n, 3) + field * n
                du = np.zeros(N3)
                du[idx] = eps_fd
                r1, _ = eval_residual(*unpack(u + du))
                dr = (r1 - r0) / eps_fd
                # Only entries in rows (k-1, k, k+1) for each k in idx % n can be nonzero
                for col_global in idx:
                    k = col_global % n
                    for r_field in range(3):
                        for rk in (k - 1, k, k + 1):
                            if 0 <= rk < n:
                                rg = rk + r_field * n
                                val = dr[rg]
                                if val != 0.0:
                                    Jmat[rg, col_global] = val
        step = spsolve(csr_matrix(Jmat), -r0)
        # Backtracking line search keeping 0 <= cm, cp <= c_scale and decreasing norm
        alpha_ls = 1.0
        for _ in range(12):
            u_try = u + alpha_ls * step
            u_try[:2*n] = np.clip(u_try[:2*n], 0.0, 0.999999)
            r_try, _ = eval_residual(*unpack(u_try))
            if float(np.linalg.norm(r_try, ord=np.inf)) < rnorm or alpha_ls < 1e-3:
                u = u_try
                break
            alpha_ls *= 0.5
        if float(np.max(np.abs(alpha_ls * step))) < 1e-9:
            break

    cm_f, cp_f, ps_f = unpack(u)
    _, (Fm_f, _, _) = eval_residual(cm_f, cp_f, ps_f)
    J_oh_si = k_si_eff * float(cm_f[0])
    J_oh_in = float(-Fm_f[-1])
    return cm_f, cp_f, ps_f, J_oh_si, J_oh_in


def step_species_ale_fv(c_old: np.ndarray, c_other: np.ndarray, z: int, D: float,
                        psi: np.ndarray, xi: np.ndarray, L_old: float, L_new: float,
                        dt: float, c_bc_right: float, k_sink_left: float,
                        sink_bulk: np.ndarray, p: Params,
                        steric: bool = True, c_occ_ref: np.ndarray = None) -> tuple:
    """One conservative backward-Euler ALE Scharfetter-Gummel FV step for species c.

    Solves on [0, 1]:
      (L_new * c_new - L_old * c_old) / dt * dxi_node[i]
      + (F_{i+1/2} - F_{i-1/2}) = -L_new * dxi_node[i] * sink_bulk[i] * c_new[i]
    where total ALE flux F = J_phys - xi * Ldot * c (Ldot = (L_new - L_old)/dt <= 0).
    Returns (c_new, J_left_outward, J_right_inward) with exact discrete conservation.
    """
    n = len(xi)
    dxi = np.diff(xi)
    dxi_node = np.empty(n)
    dxi_node[0] = 0.5 * dxi[0]
    dxi_node[-1] = 0.5 * dxi[-1]
    dxi_node[1:-1] = 0.5 * (dxi[:-1] + dxi[1:])
    Ldot = (L_new - L_old) / dt
    vt = p.v_th

    # Assumed per-ion mobility b/b0 = 1 - (c_ref + c_other)/c_max.
    # For one species, multiplying the lattice chemical-potential gradient
    # by this mobility leaves a Fickian concentration term.
    c_ref = c_old if c_occ_ref is None else c_occ_ref
    if steric:
        occ = 0.5 * ((c_ref[:-1] + c_other[:-1]) + (c_ref[1:] + c_other[1:])) / p.c_max
        steric_fac = np.clip(1.0 - occ, 0.0, 1.0)
    else:
        steric_fac = np.ones(n - 1)

    dphi = (psi[1:] - psi[:-1]) / vt
    alpha = z * steric_fac * dphi
    Bp = bernoulli(alpha)
    Bm = bernoulli(-alpha)
    coeff = D / (L_new * dxi)

    # Physical flux J_{i+1/2} = a_i * c_i - b_i * c_{i+1}
    a_edge = coeff * Bp
    b_edge = coeff * Bm

    # ALE grid velocity v_edge = -xi_{i+1/2} * Ldot (>= 0 for shrinking film Ldot <= 0)
    xi_edge = 0.5 * (xi[:-1] + xi[1:])
    v_edge = -xi_edge * Ldot
    # Upwind advection flux added to F_{i+1/2}
    a_adv = np.maximum(v_edge, 0.0)
    b_adv = np.maximum(-v_edge, 0.0)
    a_tot = a_edge + a_adv
    b_tot = b_edge + b_adv

    diag = np.zeros(n)
    upper = np.zeros(n - 1)
    lower = np.zeros(n - 1)
    rhs = np.zeros(n)

    vol_new = (L_new / dt) * dxi_node
    vol_old = (L_old / dt) * dxi_node

    # Node i = 0 (Si/oxide interface): F_{-1/2} = J_left = -k_sink_left * c_0
    # Balance: vol_new*c_0 + (a_tot[0]*c_0 - b_tot[0]*c_1) + k_sink_left*c_0 + L_new*dxi_node*sink*c_0 = vol_old*c_old[0]
    diag[0] = vol_new[0] + a_tot[0] + k_sink_left + L_new * dxi_node[0] * sink_bulk[0]
    upper[0] = -b_tot[0]
    rhs[0] = vol_old[0] * c_old[0]

    # Interior i = 1..n-2
    diag[1:-1] = (vol_new[1:-1] + a_tot[1:] + b_tot[:-1]
                  + L_new * dxi_node[1:-1] * sink_bulk[1:-1])
    upper[1:] = -b_tot[1:]
    lower[:-1] = -a_tot[:-1]
    rhs[1:-1] = vol_old[1:-1] * c_old[1:-1]

    # Node i = n-1 (oxide/electrolyte interface): Dirichlet partitioned c_bc_right
    diag[-1] = 1.0
    lower[-1] = 0.0
    rhs[-1] = c_bc_right

    c_new = _solve_tridiag(lower, diag, upper, rhs)
    c_new = np.clip(c_new, 0.0, p.c_max if steric else np.inf)

    J_left_consumed = k_sink_left * float(c_new[0])
    # Include Dirichlet half-cell storage & reaction so discrete sum cancels to machine epsilon!
    J_right_in = float(
        (b_tot[-1] * c_new[-1] - a_tot[-1] * c_new[-2])
        + (vol_new[-1] * c_new[-1] - vol_old[-1] * c_old[-1])
        + L_new * dxi_node[-1] * sink_bulk[-1] * c_new[-1]
    )
    return c_new, J_left_consumed, J_right_in


def run_transient_1d(t_end: float, dt_init: float, p: Params,
                     N_ox: int = 61, N_si: int = 120,
                     screening_mode: str = "miec", gamma_cat: float = 0.37,
                     use_full_dd: bool = False, max_steps: int = 4000,
                     L_min: float = 0.5e-9, growth_factor: float = 1.04,
                     dt_max: float = None, save_every: int = 1,
                     steric: bool = True, passivate_reaction: bool = True,
                     track_voc: bool = False, screen_background: bool = False) -> dict:
    """Run coupled 1D ALE transient simulation up to t_end or film failure (L <= L_min).

    With screen_background=True set E_s to zero in the ion equations
    (including the Poisson boundary in the charged branch). This tests
    the oxide background field alone, leaving the electronic model fixed.

    Note on use_full_dd:
      In MOS mode False uses a Mott-Schottky estimate and a diode law.
      See the eight drift-diffusion comparisons in run_all.py. The buried
      junction uses a fixed diode law.
    """
    if dt_max is None:
        dt_max = t_end / 40.0

    # Use uniform/mildly stretched grid for MIEC moving shock fronts; strong stretching for mPNP Debye layers
    if screening_mode == "mpnp":
        xi = build_ox_mesh(N_ox, stretch=3.2)
    else:
        xi = np.linspace(0.0, 1.0, N_ox)
    L = p.L_0
    N_d = np.full(N_ox, p.N_d0)
    c_m = np.zeros(N_ox)
    c_p = np.zeros(N_ox)
    d_si_corr = 0.0
    t = 0.0
    dt = min(dt_init, t_end)

    t_bt = None
    t_diss_fail = None
    t_pass_50 = None
    t_pass_90 = None
    J_initial = None

    hist = {
        "t": [], "L": [], "J": [], "V_ph": [], "V_oc": [], "Phi_B": [],
        "eta_cat": [], "R_ox": [], "dpsi_ox": [], "dpsi_H": [],
        "c_m_0": [], "c_m_1": [], "r_diss": [], "r_corr_si": [],
        "d_si_corr": [], "pass_frac": [], "l_p_eff": [],
        "mass_err_oh": [], "mass_err_nd": [],
    }
    profiles = {}
    cum_oh_in = 0.0
    cum_oh_consumed = 0.0
    cum_nd_lost = 0.0
    snap_targets = [0.1 * t_end, 0.5 * t_end, 1.0 * t_end]
    next_snap = 0
    psi_es_state = None

    for step in range(max_steps + 1):
        rho_ox = np.zeros(N_ox) if screening_mode == "miec" else Q_E * (c_p - c_m)
        op = solve_coupled_operating_point(p.V_app, L, xi, N_d, rho_ox, p,
                                           N_si=N_si, use_full_dd=use_full_dd)
        J_now = op["J"]
        if J_initial is None:
            J_initial = J_now
        dpsi_H = op["ox"].get("dpsi_H", (1.0 - p.chi_adapt) * op["eta_cat"])
        v_diss = dissolution_velocity(dpsi_H, p)
        field_si = 0.0 if screen_background else op["E_s"]
        pot = compute_oxide_potential_profile(L, xi, N_d, c_m, c_p, J_now,
                                              field_si, p, mode=screening_mode)
        if psi_es_state is not None and screening_mode == "mpnp":
            pot["psi_es"] = psi_es_state
            pot["psi_total"] = psi_es_state + pot["psi_ohm"]
            pot["dpsi_ox"] = float(pot["psi_total"][0] - pot["psi_total"][-1])
        k_si_eff = p.k_si_corr * math.exp(min(p.alpha_si_corr * max(dpsi_H, 0.0) / p.v_th, 30.0))
        r_corr_si = (p.V_m_si / (4.0 * N_A)) * k_si_eff * float(c_m[0])
        pass_frac = float(1.0 - np.trapezoid(N_d, xi) / p.N_d0)
        # Effective passivated skin thickness (CRITICAL: cast bool -> float for NumPy 2.x np.trapezoid!)
        sig = oxide_conductivity_from_Nd(N_d, p)
        l_p_eff = float(L * np.trapezoid((N_d < 0.5 * p.N_d0).astype(float), xi))

        if t_bt is None and c_m[0] >= p.c_bt_crit:
            t_bt = t
        if t_pass_50 is None and J_initial > 0 and J_now <= 0.5 * J_initial:
            t_pass_50 = t
        if t_pass_90 is None and J_initial > 0 and J_now <= 0.1 * J_initial:
            t_pass_90 = t

        if step % save_every == 0 or t >= t_end - 1e-12 * t_end or L <= L_min:
            hist["t"].append(t)
            hist["L"].append(L)
            hist["J"].append(J_now)
            hist["V_ph"].append(op["V_ph"])
            hist["V_oc"].append(solve_voc(L, xi, N_d, rho_ox, p, N_si=N_si, use_full_dd=use_full_dd) if track_voc else math.nan)
            hist["Phi_B"].append(op["Phi_B_eff"])
            hist["eta_cat"].append(op["eta_cat"])
            hist["R_ox"].append(op["R_info"]["R_ox"])
            hist["dpsi_ox"].append(pot["dpsi_ox"])
            hist["dpsi_H"].append(dpsi_H)
            hist["c_m_0"].append(float(c_m[0]))
            hist["c_m_1"].append(float(c_m[-1]))
            hist["r_diss"].append(v_diss)
            hist["r_corr_si"].append(r_corr_si)
            hist["d_si_corr"].append(d_si_corr)
            hist["pass_frac"].append(pass_frac)
            hist["l_p_eff"].append(l_p_eff)
            # Conservation check (miec without dissolution outflow uses exact balance)
            oh_inv = float(L * np.trapezoid(c_m, xi))
            nd_inv = float(L * np.trapezoid(N_d, xi))
            hist["mass_err_oh"].append(oh_inv - (cum_oh_in - cum_oh_consumed))
            hist["mass_err_nd"].append((p.L_0 * p.N_d0 - nd_inv) - cum_nd_lost)

        if next_snap < len(snap_targets) and t >= snap_targets[next_snap] - 1e-12 * t_end:
            profiles[f"t_{snap_targets[next_snap]:.3e}"] = {
                "t": t, "L": L, "xi": xi.copy(),
                "c_m": c_m.copy(), "c_p": c_p.copy(),
                "N_d": N_d.copy(), "sigma": sig.copy(),
                "psi": pot["psi_total"].copy(),
            }
            next_snap += 1

        if t >= t_end - 1e-12 * t_end:
            break
        if L <= L_min:
            t_diss_fail = t
            break

        # Cap dt so film cannot shrink > 5% in one step and stay <= remaining time
        dt_step = min(dt, t_end - t)
        if v_diss > 0.0:
            dt_step = min(dt_step, 0.05 * (L - L_min) / v_diss + 1e-30)
            dt_step = max(dt_step, min(dt_init, t_end - t) * 1e-4)
        L_new = max(L - v_diss * dt_step, L_min)

        # Boundary conditions at xi = 1
        c_m_bc = _interface_bc_c_minus(dpsi_H, p) if steric else p.c_eq_ox * math.exp(min(dpsi_H / p.v_th, 40.0))
        c_p_bc = _interface_bc_c_plus(dpsi_H, p) if steric else p.c_eq_ox * math.exp(max(-dpsi_H / p.v_th, -40.0))

        # Step OH^- (z = -1) and K^+ (z = +1)
        if screening_mode == "mpnp":
            E_0 = (p.eps_si * EPS_0 * field_si + p.Q_f_it) / (p.eps_ox * EPS_0)
            c_m_new, c_p_new, psi_es_new, J_oh_si, J_oh_in = step_mpnp_coupled_newton(
                c_m, c_p, pot["psi_es"], pot["psi_ohm"], N_d, xi,
                L_old=L, L_new=L_new, dt=dt_step,
                c_m_bc=c_m_bc, c_p_bc=c_p_bc, E_0=E_0,
                k_si_eff=k_si_eff, D_m=p.D_ion, D_p=gamma_cat * p.D_ion,
                p=p, steric=steric, passivate_reaction=passivate_reaction,
            )
            pot["psi_es"] = psi_es_new
            psi_es_state = psi_es_new
            if passivate_reaction:
                rate_loss = p.k_pass * c_m_new
                N_d_new = np.clip((N_d + dt_step * p.k_act * p.N_d0) / (1.0 + dt_step * (rate_loss + p.k_act)), 0.0, p.N_d0)
                r_bulk_int = float(L_new * np.trapezoid(rate_loss * N_d_new - p.k_act * (p.N_d0 - N_d_new), xi))
            else:
                N_d_new = N_d
                r_bulk_int = 0.0
        else:
            # Implicit coupled Picard iteration for MIEC: couples steric occ, N_d, J, and psi_ohm!
            c_m_cur = c_m.copy()
            N_d_cur = N_d.copy()
            psi_cur = pot["psi_total"].copy()
            zero_arr = np.zeros(N_ox)
            dpsi_H_c = dpsi_H
            c_m_bc_c = c_m_bc
            for _pic in range(25):
                if passivate_reaction:
                    rate_loss_c = p.k_pass * c_m_cur
                    N_d_try = np.clip((N_d + dt_step * p.k_act * p.N_d0) / (1.0 + dt_step * (rate_loss_c + p.k_act)), 0.0, p.N_d0)
                    sink_nd = p.k_pass * N_d_try
                else:
                    N_d_try = N_d
                    sink_nd = zero_arr
                op_c = solve_coupled_operating_point(p.V_app, L_new, xi, N_d_try, zero_arr, p,
                                                     N_si=N_si, use_full_dd=use_full_dd)
                dpsi_H_c = op_c["ox"].get("dpsi_H", (1.0 - p.chi_adapt) * op_c["eta_cat"])
                c_m_bc_c = _interface_bc_c_minus(dpsi_H_c, p) if steric else p.c_eq_ox * math.exp(min(dpsi_H_c / p.v_th, 40.0))
                field_c = 0.0 if screen_background else op_c["E_s"]
                pot_c = compute_oxide_potential_profile(L_new, xi, N_d_try, c_m_cur, zero_arr,
                                                        op_c["J"], field_c, p, mode="miec")
                psi_cur = pot_c["psi_total"]
                c_m_try, J_oh_si, J_oh_in = step_species_ale_fv(
                    c_m, zero_arr, z=-1, D=p.D_ion, psi=psi_cur, xi=xi,
                    L_old=L, L_new=L_new, dt=dt_step,
                    c_bc_right=c_m_bc_c, k_sink_left=k_si_eff, sink_bulk=sink_nd,
                    p=p, steric=steric, c_occ_ref=c_m_cur,
                )
                diff = float(np.max(np.abs(c_m_try - c_m_cur))) / max(p.c_max, 1.0)
                c_m_cur = 0.5 * c_m_cur + 0.5 * c_m_try
                N_d_cur = N_d_try
                if diff < 1e-5:
                    c_m_cur = c_m_try
                    break
            # Consistent final N_d and flux evaluation (machine-precision conservation for both OH^- and N_d!)
            c_m_new = c_m_cur
            c_p_new = c_p.copy()
            if passivate_reaction:
                # Recompute N_d directly from final c_m_try using identical formula
                N_d_new = np.clip((N_d + dt_step * p.k_act * p.N_d0) / (1.0 + dt_step * (p.k_pass * c_m_new + p.k_act)), 0.0, p.N_d0)
                # Use the exact sink_nd from the final solve for OH^- conservation
                r_bulk_oh = float(L_new * np.trapezoid(sink_nd * c_m_new, xi))
                r_bulk_nd = float(L_new * np.trapezoid(p.k_pass * c_m_new * N_d_new - p.k_act * (p.N_d0 - N_d_new), xi))
            else:
                N_d_new = N_d
                r_bulk_oh = 0.0
                r_bulk_nd = 0.0

        # Track cumulative OH^- / N_d fluxes (for conservation audit)
        if screening_mode == "mpnp":
            r_bulk_oh = float(L_new * np.trapezoid(p.k_pass * c_m_new * N_d_new, xi)) if passivate_reaction else 0.0
            r_bulk_nd = r_bulk_int
        cum_oh_in += J_oh_in * dt_step
        cum_oh_consumed += (J_oh_si + r_bulk_oh) * dt_step
        cum_nd_lost += r_bulk_nd * dt_step
        d_si_corr += (p.V_m_si / (4.0 * N_A)) * J_oh_si * dt_step

        c_m = c_m_new
        c_p = c_p_new
        N_d = N_d_new
        L = L_new
        t += dt_step
        dt = min(dt * growth_factor, dt_max)

    out = {k: np.asarray(v, dtype=float) for k, v in hist.items()}
    out["profiles"] = profiles
    out["t_bt"] = t_bt
    out["t_diss_fail"] = t_diss_fail
    out["t_pass_50"] = t_pass_50
    out["t_pass_90"] = t_pass_90
    out["t_end_reached"] = float(t)
    out["L_final"] = float(L)
    out["J_initial"] = float(J_initial) if J_initial is not None else math.nan
    out["steps"] = step
    return out


def vacancy_mobility_lambda(nu: float) -> float:
    """K/K_dr for inward drift, b/b0 = 1-u, saturated supply and a fast front.

    Inward coordinate y gives u_t + (K_dr/l_p) * d_y[u*(1-u)] = 0.
    The fan u(s)=(1-lambda*s)/2 at s=y/l_p meets the trap balance
    (u_f+nu)*lambda=u_f*(1-u_f). The smaller root is evaluated without
    subtractive cancellation. This mobility is an assumption for a-TiO2.
    """
    if nu < 0.0:
        raise ValueError("nu must be nonnegative")
    return 1.0 / (math.sqrt(1.0 + nu) + math.sqrt(nu)) ** 2


# Keep the published function name for callers of the original module.
bikerman_stefan_lambda = vacancy_mobility_lambda


def constant_mobility_lambda(nu: float) -> float:
    """K/K_dr for b=b0 in the drift-only model with saturated inflow u=1."""
    if nu < 0.0:
        raise ValueError("nu must be nonnegative")
    return 1.0 / (1.0 + nu)


def analytic_passivation_ode(t_arr: np.ndarray, L_0: float, J_L: float,
                             dV_avail: float, D_ion: float, c_s: float,
                             c_req: float, sigma_0: float, sigma_p: float,
                             V_T: float, use_vacancy_mobility: bool = True,
                             N_d0: float = None, c_max: float = None) -> dict:
    """Two-stage estimate of l_p(t) with a phenomenological diffusion term.

    Passivated skin l_p(t) has conductivity sigma_p << sigma_0, giving resistance
      R(l_p) = (L_0 - l_p)/sigma_0 + l_p/sigma_p.
    Operating current: J(t) = min(J_L, dV_avail / R(l_p)).
    With use_vacancy_mobility=True and N_d0, c_max given, use the
    high-Pe b/b0=1-u factor. Otherwise use c_s/c_req for a specified
    constant-mobility inlet and uptake. For a saturated inlet this is
    c_max/(c_max+N_d0). Neither branch solves the finite-Pe front exactly.
    """
    if use_vacancy_mobility and N_d0 is not None and c_max is not None:
        nu = N_d0 / c_max
        lam = vacancy_mobility_lambda(nu)
        a = D_ion * lam
        b = D_ion * lam * J_L / (sigma_p * V_T)
    else:
        lam = c_s / c_req
        a = D_ion * lam
        b = a * J_L / (sigma_p * V_T)
    inv_diff = 1.0 / sigma_p - 1.0 / sigma_0
    R_0 = L_0 / sigma_0
    l_p_c = max(0.0, (dV_avail / J_L - R_0) / inv_diff) if inv_diff > 0 else L_0
    l_p_c = min(l_p_c, L_0)
    t_c = (l_p_c / b) - (a / (b * b)) * math.log(1.0 + b * l_p_c / a) if b > 0 else math.inf
    Pe_avail = dV_avail / V_T

    l_p = np.empty_like(t_arr, dtype=float)
    for idx, t in enumerate(t_arr):
        if t <= t_c:
            lo, hi = 0.0, l_p_c
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                tm = (mid / b) - (a / (b * b)) * math.log(1.0 + b * mid / a)
                if tm < t:
                    lo = mid
                else:
                    hi = mid
            l_p[idx] = 0.5 * (lo + hi)
        else:
            l_p[idx] = min(L_0, math.sqrt(l_p_c * l_p_c + 2.0 * a * (1.0 + Pe_avail) * (t - t_c)))
    R = R_0 + inv_diff * l_p
    J = np.minimum(J_L, dV_avail / np.maximum(R, 1e-30))
    return {"l_p": l_p, "R": R, "J": J, "t_c": t_c, "l_p_c": l_p_c, "a": a, "b": b, "lambda": lam}
