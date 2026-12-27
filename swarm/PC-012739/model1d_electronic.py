"""1D coupled semiconductor / protective-oxide / catalyst / Helmholtz electronic model.

Solves:
1. Full 1D Poisson + Scharfetter-Gummel electron & hole drift-diffusion in n-Si
   (0 <= x <= L_si) with Beer-Lambert photogeneration and SRH recombination.
2. Model electrostatic and transport coupling through:
   - optional interfacial SiO_x tunneling layer (d_siox),
   - protective oxide a-TiO2 (thickness L) with spatially varying conductivity
     sigma_e(x) (from active Ti3+/V_O defect density N_d(x)) in parallel with
     direct WKB quantum tunneling across L, and electrostatic contribution from
     uncompensated oxide space charge rho_ox(x) supplied by the ion model,
   - ion-permeable / dense catalyst layer (Mills-Lin-Boettcher PRL 2014 limit
     parameter chi_adapt in [0, 1], plus a linearized finite-thickness screening
     formula chi_from_catalyst(L_cat, C_v_cat, eps_cat, lambda_ion_cat)),
   - Butler-Volmer OER kinetics at the catalyst / electrolyte interface.
3. Reference models for comparison:
   - Mott-Schottky depletion width, capacitance, and electric field,
   - Ideal Shockley / Schottky-barrier J-V and V_oc,
   - Dense and adaptive catalyst limits of the barrier-shift model,
   - Pure WKB tunneling vs pure Ohmic oxide resistance limit.
"""
import math
import numpy as np
from scipy.optimize import brentq
from params import Q_E, EPS_0, Params, default_params


def bernoulli(x: np.ndarray) -> np.ndarray:
    """Numerically stable Bernoulli function B(x) = x / (exp(x) - 1)."""
    x = np.asarray(x, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    out[small] = 1.0 - 0.5 * xs + xs * xs / 12.0 - (xs ** 4) / 720.0
    pos = (~small) & (x > 0)
    neg = (~small) & (x <= 0)
    xp = np.minimum(x[pos], 500.0)
    ep = np.exp(-xp)
    out[pos] = np.where(x[pos] > 500.0, 0.0, xp * ep / (1.0 - ep))
    xn = np.maximum(x[neg], -500.0)
    out[neg] = (-xn) / (1.0 - np.exp(xn))
    return out


def chi_from_catalyst(L_cat: float, C_v: float, eps_cat: float, lambda_ion: float) -> float:
    """Exact linearized Poisson-Boltzmann + redox-capacitance adaptive factor chi.

    Solves -eps psi'' + (eps/lambda_ion^2 + C_v) psi = C_v eta_cat on [0, L_cat]
    with psi'(0) = 0 and psi(L_cat) = 0, returning chi = 1 - psi(0)/eta_cat.
    Limits:
      L_cat -> 0            => chi -> 1 (bare oxide/Helmholtz)
      lambda_ion -> inf     => chi -> 1/cosh(sqrt(C_v/eps)*L_cat) -> 0 (buried metal)
      lambda_ion -> 0       => chi -> 1 (perfectly ion-screened adaptive catalyst)
      thick permeable film  => chi -> C_ion / (C_ion + C_v) where C_ion = eps/lambda_ion^2
    """
    if L_cat <= 0.0:
        return 1.0
    eps = eps_cat * EPS_0
    C_ion = 0.0 if math.isinf(lambda_ion) else eps / (lambda_ion * lambda_ion)
    denom = C_v + C_ion
    if denom <= 0.0:
        return 1.0
    kappa = math.sqrt(denom / eps)
    arg = kappa * L_cat
    sech = 0.0 if arg > 300.0 else 1.0 / math.cosh(arg)
    return 1.0 - (C_v / denom) * (1.0 - sech)


def oer_current(eta: float, p: Params) -> float:
    """Butler-Volmer OER current density [A m^-2] (positive = anodic water oxidation)."""
    vt = p.v_th
    ea = min(p.alpha_a_oer * eta / vt, 200.0)
    ec = max(-p.alpha_c_oer * eta / vt, -200.0)
    return p.J_0_oer * (math.exp(ea) - math.exp(ec))


def oer_overpotential(J: float, p: Params) -> float:
    """Exact inverse of Butler-Volmer OER kinetics: eta_cat(J) [V]."""
    if J == 0.0:
        return 0.0
    vt = p.v_th
    if J > 0.0:
        hi = max(vt * math.log(J / p.J_0_oer + 2.0) / p.alpha_a_oer + 0.05, 0.05)
        lo = 0.0
    else:
        lo = min(-vt * math.log(-J / p.J_0_oer + 2.0) / p.alpha_c_oer - 0.05, -0.05)
        hi = 0.0
    return brentq(lambda e: oer_current(e, p) - J, lo, hi, xtol=1e-13, rtol=1e-12)


def oxide_conductivity_from_Nd(N_d: np.ndarray, p: Params) -> np.ndarray:
    """Local electronic (hole-polaron) conductivity sigma_e(x) [S m^-1] from N_d(x)."""
    N_d = np.asarray(N_d, dtype=float)
    frac = np.clip(N_d / p.N_d0, 0.0, 1.0)
    sigma_min = p.sigma_e0 * p.sigma_p_ratio
    if p.hopping_mode == "linear":
        return sigma_min + (p.sigma_e0 - sigma_min) * frac
    elif p.hopping_mode == "miller_abrahams":
        safe = np.maximum(frac, 1e-12)
        arg = -p.gamma_ma * (safe ** (-1.0 / 3.0) - 1.0)
        hop = np.where(frac <= 1e-12, 0.0, safe * np.exp(np.maximum(arg, -100.0)))
        return sigma_min + (p.sigma_e0 - sigma_min) * hop
    raise ValueError(f"Unknown hopping_mode: {p.hopping_mode}")


def oxide_area_resistance(L: float, xi: np.ndarray, N_d: np.ndarray, p: Params) -> dict:
    """Effective oxide area resistance R_ox [ohm m^2] combining defect hopping || WKB tunneling.

    Also includes optional interfacial SiO_x tunneling resistance in series.
    Returns dict with R_hop, R_tun, R_siox, R_ox (total).
    """
    if L <= 0.0:
        R_ox_film = 0.0
        R_hop = 0.0
        R_tun = 0.0
    else:
        sig = oxide_conductivity_from_Nd(N_d, p)
        # Trapezoidal integral of 1 / sigma(xi) * L
        R_hop = float(L * np.trapezoid(1.0 / sig, xi))
        # Direct WKB tunneling parallel pathway (linearized near low bias)
        arg_ox = p.beta_tun_ox * L
        if arg_ox > 200.0:
            R_tun = math.inf
            R_ox_film = R_hop
        else:
            G_tun = p.A_tun_pref * math.exp(-arg_ox)
            R_tun = 1.0 / G_tun
            R_ox_film = 1.0 / (1.0 / R_hop + G_tun)
    if p.d_siox > 0.0:
        arg_s = p.beta_tun_siox * p.d_siox
        R_siox = (1.0 / p.A_tun_pref) * math.exp(min(arg_s, 200.0))
    else:
        R_siox = 0.0
    return {
        "R_hop": R_hop,
        "R_tun": R_tun,
        "R_siox": R_siox,
        "R_ox": R_ox_film + R_siox,
    }


def oxide_electrostatics(L: float, xi: np.ndarray, rho_ox: np.ndarray,
                         E_s_si: float, psi_ox_L: float, p: Params) -> dict:
    """Exact 1D Poisson solution across SiO_x + a-TiO2 given Si surface field E_s_si and psi(L).

    Uses coordinate xi = (x - L_si) / L in [0, 1].
    Equation: d/dx (eps_ox eps_0 dpsi/dx) = -rho_ox(x),
    BC at x = L_si: D(L_si^+) = D(L_si^-) + Q_f_it  =>  E(0) = (eps_si eps_0 E_s_si + Q_f_it) / (eps_ox eps_0)
    (with E = -dpsi/dx).
    Returns psi(xi), E(xi), dpsi_ox = psi(0) - psi(1), Q_ox = int rho_ox dx, psi_si_s, dpsi_siox.
    """
    eps_ox_abs = p.eps_ox * EPS_0
    E_0 = (p.eps_si * EPS_0 * E_s_si + p.Q_f_it) / eps_ox_abs
    if L <= 0.0:
        psi = np.full_like(xi, psi_ox_L)
        E = np.full_like(xi, E_0)
        Q_ox = 0.0
        dpsi_ox = 0.0
    else:
        # Cumulative integral of rho_ox from 0 to xi
        dxi = np.diff(xi)
        cum_rho = np.zeros_like(xi)
        cum_rho[1:] = np.cumsum(0.5 * (rho_ox[:-1] + rho_ox[1:]) * dxi) * L
        # dE/dx = rho_ox / eps_ox_abs  => E(xi) = E_0 + cum_rho / eps_ox_abs
        E = E_0 + cum_rho / eps_ox_abs
        Q_ox = float(cum_rho[-1])
        # dpsi/dxi = -L * E(xi); integrate backward from xi = 1 where psi(1) = psi_ox_L
        psi_rev = np.zeros_like(xi)
        psi_rev[1:] = np.cumsum(0.5 * (E[:-1] + E[1:]) * dxi) * L
        psi = psi_ox_L + (psi_rev[-1] - psi_rev)
        dpsi_ox = float(psi[0] - psi_ox_L)
    # Optional SiO_x layer between Si surface and oxide x = L_si
    if p.d_siox > 0.0:
        E_siox = (p.eps_si * EPS_0 * E_s_si) / (p.eps_siox * EPS_0)
        dpsi_siox = E_siox * p.d_siox
    else:
        dpsi_siox = 0.0
    psi_si_s = psi[0] + dpsi_siox
    return {
        "psi": psi,
        "E": E,
        "dpsi_ox": dpsi_ox,
        "dpsi_siox": dpsi_siox,
        "psi_si_s": psi_si_s,
        "Q_ox": Q_ox,
        "E_0": E_0,
        "E_L": float(E[-1]),
    }


def mott_schottky_analytical(psi_bi_minus_V: float, p: Params) -> dict:
    """Exact depletion approximation for n-Si (analytical benchmark)."""
    vt = p.v_th
    eps = p.eps_si * EPS_0
    band_bend = max(psi_bi_minus_V - vt, 0.0)
    W_d = math.sqrt(2.0 * eps * band_bend / (Q_E * p.N_D_si))
    E_s = Q_E * p.N_D_si * W_d / eps
    Q_sc = Q_E * p.N_D_si * W_d
    C_sc = eps / W_d if W_d > 0 else math.inf
    return {"W_d": W_d, "E_s": E_s, "Q_sc": Q_sc, "C_sc": C_sc, "band_bend": band_bend}


def build_si_mesh(N_si: int, L_si: float, stretch: float = 5.0) -> np.ndarray:
    """Non-uniform 1D mesh on [0, L_si], strongly refined near x = L_si (junction)."""
    s = np.linspace(0.0, 1.0, N_si)
    # sech^2(stretch * s) is smallest at s=1 => finest spacing at x = L_si!
    x = L_si * np.tanh(stretch * s) / math.tanh(stretch)
    x[0] = 0.0
    x[-1] = L_si
    return x


def build_ox_mesh(N_ox: int, stretch: float = 3.0) -> np.ndarray:
    """Non-uniform 1D mesh on xi in [0, 1], refined at both interfaces xi=0 and xi=1."""
    u = np.linspace(-1.0, 1.0, N_ox)
    xi = 0.5 * (1.0 + np.tanh(stretch * u) / math.tanh(stretch))
    xi[0] = 0.0
    xi[-1] = 1.0
    return xi


def solve_si_dd_1d(V_junc: float, Phi_B_eff: float, p: Params,
                   N_si: int = 160, max_iter: int = 80, tol: float = 1e-10,
                   use_generation: bool = True, psi_init: np.ndarray = None) -> dict:
    """Full 1D Poisson + Scharfetter-Gummel drift-diffusion solver for n-Si.

    Conventions (shifted so bulk electrolyte / reference energy is E_ref = 0):
      At back ohmic contact x = 0:
        E_Fn(0) = E_Fp(0) = -q * V_junc (quasi-Fermi levels relative to interface Fermi level)
        psi(0) = V_junc - (E_C_si - E_Fn_bulk)/q  => set gauge psi(0) = 0!
      Wait: simplest clean gauge INSIDE Si:
        psi(0) = 0 (neutral bulk n-Si back contact),
        E_Fn(0) = E_Fp(0) = 0,
        n(0) = N_D (quasi-neutral), p(0) = n_i^2 / N_D.
      At junction interface x = L_si (contacting catalyst with E_F_cat):
        psi(L_si) = V_junc - psi_bi0  where psi_bi0 = Phi_B_eff - V_n,
        with V_n = (E_C - E_F)_bulk / q = V_T * ln(N_C / N_D).
        Check sign:
          - At V_junc = 0 (equilibrium): psi(L_si) = -psi_bi0 < 0 (upward band bending for n-Si!).
          - Anodic reverse bias (V_junc < 0 in diode V_d convention, i.e., V_app > 0!):
            WAIT! Be super explicit: define diode forward bias V_d = (E_Fn(0) - E_F_cat)/q!
            In photoanode operation: V_d = V_ph = eta_cat - V_app > 0 (forward photovoltage!).
            Then psi(L_si) = V_d - psi_bi0!
            Check at V_d = +0.5 V, psi_bi0 = 0.65 V: band bending = 0.15 V (reduced by forward bias!).
            Check at V_d = -0.5 V (anodic reverse bias): band bending = 1.15 V (increased!).
      Interface carrier BCs (thermionic-recombination at x = L_si):
        n_eq_s = N_C * exp(-Phi_B_eff / V_T)
        p_eq_s = N_V * exp(-(E_g_si - Phi_B_eff) / V_T)
        J_n(L_si) = +q * S_n_it * (n(L_si) - n_eq_s)    (electron flux into catalyst = positive J_n)
        J_p(L_si) = -q * S_p_it * (p(L_si) - p_eq_s)    (WAIT: hole flux into catalyst is +J_p!)
      CHECK SIGN OF TOTAL CURRENT J (positive = anodic water oxidation = holes leaving Si to catalyst!):
        - Photogenerated holes move right (to L_si): J_p > 0!
          When p(L_si) > p_eq_s, holes transfer INTO catalyst => J_p(L_si) = +q * S_p_it * (p(L_si) - p_eq_s) > 0!
        - Dark majority electrons leak right (to L_si): electron particle flux > 0 => electric current J_n < 0!
          When n(L_si) > n_eq_s (forward bias V_d > 0!), electrons enter catalyst => J_n(L_si) = -q * S_n_it * (n(L_si) - n_eq_s) < 0!
        - Total current: J = J_p(x) + J_n(x) = J_photo - J_dark(V_d)!
      EXACT CONSISTENCY!

    Uses damped Gummel iteration (Newton-Poisson + exact Scharfetter-Gummel tridiagonal solves).
    """
    vt = p.v_th
    eps = p.eps_si * EPS_0
    n_i = p.n_i_si
    V_n = vt * math.log(p.N_C_si / p.N_D_si)
    psi_bi0 = Phi_B_eff - V_n
    psi_end = V_junc - psi_bi0  # V_junc = V_d (forward bias > 0)

    n_eq_s = p.N_C_si * math.exp(-Phi_B_eff / vt)
    p_eq_s = p.N_V_si * math.exp(-(p.E_g_si - Phi_B_eff) / vt)

    x = build_si_mesh(N_si, p.L_si, stretch=5.0)
    dx = np.diff(x)
    dx_node = np.empty(N_si)
    dx_node[0] = 0.5 * dx[0]
    dx_node[-1] = 0.5 * dx[-1]
    dx_node[1:-1] = 0.5 * (dx[:-1] + dx[1:])

    # Photogeneration profile: Beer-Lambert from front (x = L_si), normalized so q*int G dx = J_L
    if use_generation and p.J_L > 0.0:
        g_raw = np.exp(-p.alpha_abs * (p.L_si - x))
        g_int = float(np.trapezoid(g_raw, x))
        G = (p.J_L / (Q_E * g_int)) * g_raw
    else:
        G = np.zeros(N_si)

    # Initial guess for psi: depletion parabola if reverse/depleted, linear otherwise
    if psi_init is not None and len(psi_init) == N_si:
        psi = psi_init.copy()
        psi[0] = 0.0
        psi[-1] = psi_end
    else:
        bb = max(-psi_end, 0.0)
        W_g = min(math.sqrt(2.0 * eps * bb / (Q_E * p.N_D_si) + 1e-18), p.L_si)
        dist = p.L_si - x
        psi = np.where(dist < W_g, psi_end * (1.0 - dist / W_g) ** 2, 0.0)
        psi[0] = 0.0
        psi[-1] = psi_end

    # Initial carrier guess
    n = p.N_D_si * np.exp(np.clip(psi / vt, -60.0, 20.0))
    p_c = (n_i * n_i / p.N_D_si) * np.exp(np.clip((V_junc - psi) / vt, -20.0, 60.0))
    n[0] = p.N_D_si
    p_c[0] = n_i * n_i / p.N_D_si

    # Precompute tridiagonal solver helper (Thomas algorithm or scipy banded)
    from scipy.linalg import solve_banded

    def solve_tridiag(lower, diag, upper, rhs):
        ab = np.zeros((3, len(diag)))
        ab[0, 1:] = upper
        ab[1, :] = diag
        ab[2, :-1] = lower
        return solve_banded((1, 1), ab, rhs, overwrite_ab=True, overwrite_b=True)

    converged = False
    res_psi = 1.0
    # Compute SRH trap level at midgap: n1 = p1 = n_i
    for it in range(max_iter):
        # 1) Solve n continuity (Scharfetter-Gummel)
        # Equilibrium n(x) ~ exp(+psi/vt) => B(dphi)*n_{i+1} - B(-dphi)*n_i = 0!
        # J_n_{i+1/2}/q = cn[i] * (B(dphi)*n_{i+1} - B(-dphi)*n_i)
        # where dphi = (psi_{i+1} - psi_i) / vt.
        # Note: dJ_n/dx = q (R - G)
        dphi = (psi[1:] - psi[:-1]) / vt
        Bp = bernoulli(dphi)
        Bm = bernoulli(-dphi)
        cn = p.D_n_si / dx
        srh_den = p.tau_p_si * (n + n_i) + p.tau_n_si * (p_c + n_i)
        alpha_r = p_c / srh_den
        rhs_r = (n_i * n_i) / srh_den

        diag_n = np.zeros(N_si)
        upper_n = np.zeros(N_si - 1)
        lower_n = np.zeros(N_si - 1)
        rhs_n = np.zeros(N_si)

        # Back contact i = 0: Dirichlet n(0) = N_D
        diag_n[0] = 1.0
        rhs_n[0] = p.N_D_si

        # Interior i = 1..N-2: (J_n_{i+1/2} - J_n_{i-1/2})/q = dx_node[i] * (R_i - G_i)
        # cn[i]*(Bp[i]*n_{i+1} - Bm[i]*n_i) - cn[i-1]*(Bp[i-1]*n_i - Bm[i-1]*n_{i-1}) - dx_node*alpha_r*n_i = dx_node*(rhs_r_neg - G)
        diag_n[1:-1] = -(cn[1:] * Bm[1:] + cn[:-1] * Bp[:-1]) - dx_node[1:-1] * alpha_r[1:-1]
        upper_n[1:] = cn[1:] * Bp[1:]
        lower_n[:-1] = cn[:-1] * Bm[:-1]
        rhs_n[1:-1] = -dx_node[1:-1] * (G[1:-1] + rhs_r[1:-1])

        # Front interface i = N-1: J_n(L_si)/q = -S_n_it * (n[N-1] - n_eq_s)
        diag_n[-1] = -(p.S_n_it + cn[-1] * Bp[-1]) - dx_node[-1] * alpha_r[-1]
        lower_n[-1] = cn[-1] * Bm[-1]
        rhs_n[-1] = -p.S_n_it * n_eq_s - dx_node[-1] * (G[-1] + rhs_r[-1])

        n_new = np.maximum(solve_tridiag(lower_n, diag_n, upper_n, rhs_n), 1e-30)

        # 2) Solve p continuity (Scharfetter-Gummel)
        # Equilibrium p(x) ~ exp(-psi/vt) => B(-dphi)*p_{i+1} - B(dphi)*p_i = 0!
        # -J_p_{i+1/2}/q = cp[i] * (B(-dphi)*p_{i+1} - B(dphi)*p_i)
        # (-dJ_p/dx)/q = R - G
        cp = p.D_p_si / dx
        srh_den_p = p.tau_p_si * (n_new + n_i) + p.tau_n_si * (p_c + n_i)
        beta_rp = n_new / srh_den_p
        rhs_rp = (n_i * n_i) / srh_den_p

        diag_p = np.zeros(N_si)
        upper_p = np.zeros(N_si - 1)
        lower_p = np.zeros(N_si - 1)
        rhs_p = np.zeros(N_si)

        # Back contact i = 0: zero minority-hole flux (passivated back-surface field, J_p(0) = 0)
        # (-J_p_{1/2})/q = cp[0]*(Bm[0]*p_1 - Bp[0]*p_0) = dx_node[0]*(beta_rp*p_0 - rhs_rp - G_0)
        diag_p[0] = -cp[0] * Bp[0] - dx_node[0] * beta_rp[0]
        upper_p[0] = cp[0] * Bm[0]
        rhs_p[0] = -dx_node[0] * (G[0] + rhs_rp[0])

        # Interior: (-J_p_{i+1/2} + J_p_{i-1/2})/q = dx_node[i] * (R_i - G_i)
        diag_p[1:-1] = -(cp[1:] * Bp[1:] + cp[:-1] * Bm[:-1]) - dx_node[1:-1] * beta_rp[1:-1]
        upper_p[1:] = cp[1:] * Bm[1:]
        lower_p[:-1] = cp[:-1] * Bp[:-1]
        rhs_p[1:-1] = -dx_node[1:-1] * (G[1:-1] + rhs_rp[1:-1])

        # Front interface i = N-1: J_p(L_si)/q = +S_p_it * (p[N-1] - p_eq_s)
        diag_p[-1] = -(p.S_p_it + cp[-1] * Bm[-1]) - dx_node[-1] * beta_rp[-1]
        lower_p[-1] = cp[-1] * Bp[-1]
        rhs_p[-1] = -p.S_p_it * p_eq_s - dx_node[-1] * (G[-1] + rhs_rp[-1])

        p_new = np.maximum(solve_tridiag(lower_p, diag_p, upper_p, rhs_p), 1e-30)

        # 3) One damped Newton step for Poisson equation:
        # d/dx (eps dpsi/dx) = -q (p - n + N_D), linearized wrt dpsi using quasi-Fermi constancy:
        # dn/dpsi = +n/vt, dp/dpsi = -p/vt => d(p-n)/dpsi = -(p+n)/vt
        inv_dx = 1.0 / dx
        d_psi = np.zeros(N_si)
        u_psi = np.zeros(N_si - 1)
        l_psi = np.zeros(N_si - 1)
        r_psi = np.zeros(N_si)

        d_psi[0] = 1.0
        r_psi[0] = 0.0
        d_psi[-1] = 1.0
        r_psi[-1] = 0.0

        lap = eps * (inv_dx[1:] * (psi[2:] - psi[1:-1]) - inv_dx[:-1] * (psi[1:-1] - psi[:-2]))
        rho_int = Q_E * (p_new[1:-1] - n_new[1:-1] + p.N_D_si)
        f_int = lap + dx_node[1:-1] * rho_int
        # Jacobian df/dpsi
        d_psi[1:-1] = -eps * (inv_dx[1:] + inv_dx[:-1]) - dx_node[1:-1] * Q_E * (p_new[1:-1] + n_new[1:-1]) / vt
        u_psi[1:] = eps * inv_dx[1:]
        l_psi[:-1] = eps * inv_dx[:-1]
        r_psi[1:-1] = -f_int

        delta_psi = solve_tridiag(l_psi, d_psi, u_psi, r_psi)
        # Clamp max step to 5 V_T for rock-solid global convergence
        max_step = float(np.max(np.abs(delta_psi)))
        damp = min(1.0, 5.0 * vt / max(max_step, 1e-30))
        psi = psi + damp * delta_psi
        n = n_new
        p_c = p_new

        res_psi = max_step
        if res_psi < tol and it >= 3:
            converged = True
            break

    # Compute exact interface currents (positive = anodic holes leaving Si to catalyst)
    J_n_it = -Q_E * p.S_n_it * (float(n[-1]) - n_eq_s)
    J_p_it = +Q_E * p.S_p_it * (float(p_c[-1]) - p_eq_s)
    J_tot = J_p_it + J_n_it

    # Also compute midpoint current conservation diagnostic
    dphi = (psi[1:] - psi[:-1]) / vt
    Jn_edges = Q_E * (p.D_n_si / dx) * (bernoulli(dphi) * n[1:] - bernoulli(-dphi) * n[:-1])
    Jp_edges = -Q_E * (p.D_p_si / dx) * (bernoulli(-dphi) * p_c[1:] - bernoulli(dphi) * p_c[:-1])
    J_edges = Jn_edges + Jp_edges
    J_cons_err = float(np.max(np.abs(J_edges - J_tot)) / max(abs(J_tot), p.J_L, 1.0))

    # Surface electric field E_s = -dpsi/dx at x = L_si (positive = points left in depletion? Wait!)
    # Check sign: psi(L_si) < 0 = psi(0), so dpsi/dx < 0 => E_s = -dpsi/dx > 0 (points right, sweeping holes RIGHT toward L_si!).
    E_s = -(psi[-1] - psi[-2]) / dx[-1]
    Q_sc = float(Q_E * np.trapezoid(p_c - n + p.N_D_si, x))

    return {
        "x": x, "psi": psi, "n": n, "p": p_c,
        "J_n": J_n_it, "J_p": J_p_it, "J": J_tot,
        "E_s": float(E_s), "Q_sc": Q_sc,
        "band_bend": float(psi[0] - psi[-1]),
        "J_cons_err": J_cons_err,
        "iters": it + 1, "res_psi": res_psi, "converged": converged,
        "psi_bi0": psi_bi0,
    }


def solve_coupled_operating_point(V_app: float, L: float, xi: np.ndarray,
                                  N_d: np.ndarray, rho_ox: np.ndarray,
                                  p: Params, N_si: int = 160,
                                  use_full_dd: bool = True) -> dict:
    """Solve full coupled 1D Si + oxide + catalyst + Helmholtz operating point at V_app.

    Parameters
    ----------
    V_app : float
        Applied back-contact potential relative to E_OER^0 (1.23 V vs RHE) [V].
        Negative V_app means illumination-assisted operation below 1.23 V vs RHE;
        positive V_app means anodic bias above 1.23 V vs RHE.
    L : float
        Current protective oxide thickness [m].
    xi : ndarray
        Normalized oxide mesh on [0, 1] (xi=0: Si/oxide, xi=1: oxide/catalyst).
    N_d : ndarray
        Active electronic defect density N_d(xi) [m^-3] (sets hopping sigma_e(xi)).
    rho_ox : ndarray
        Net uncompensated space charge density in the oxide [C m^-3]
        (0 in the electroneutral-reaction MIEC limit; in two-species mPNP
        mode rho_ox = q * (c_plus - c_minus)).
    """
    R_info = oxide_area_resistance(L, xi, N_d, p)
    R_ox = R_info["R_ox"]
    rho_ox = np.asarray(rho_ox, dtype=float)

    # Cache last Si DD psi profile for fast continuation
    state = {"psi": None}

    def eval_given_J(J_guess: float) -> dict:
        eta_cat = oer_overpotential(J_guess, p)
        dV_ox_ohm = J_guess * R_ox
        # Exact circuit/quasi-Fermi balance:
        #   E_Fn(0) = -q*V_app, E_F_cat = -q*eta_cat, E_Fp(L_si) - E_F_cat = -q*J*R_ox
        #   => V_d = (E_Fn(0) - E_Fp(L_si))/q = eta_cat - V_app + J*R_ox!
        # Check: larger R_ox pushes diode into forward bias V_d -> V_oc, choking J -> (V_oc + V_app - eta)/R_ox!
        V_d = eta_cat - V_app + dV_ox_ohm

        if p.buried_junction:
            # Fixed homojunction: Phi_B_eff constant, oxide electrostatics computed for field/dissolution
            Phi_B_eff = p.Phi_B0
            if use_full_dd:
                vt = p.v_th
                J_si = p.J_L - p.J_0_buried * (math.exp(min(V_d / (p.n_id_buried * vt), 100.0)) - 1.0)
        # Note: in buried_junction=True, mott_schottky_analytical(0.85 - V_d, p)["E_s"]
        # serves as an unscreened depletion-field proxy (for a heavily doped p+ emitter
        # screening the depletion field from the oxide, psi_bg -> 0; sensitivity reported
        # in solution.md §5.2: MIEC t_bt shifts 231.2 h -> 431.2 h, J_min 2.058 -> 2.065 mA/cm2).
                V_bi_b = 0.85
                ms = mott_schottky_analytical(V_bi_b - V_d, p)
                E_s = ms["E_s"]
                Q_sc = ms["Q_sc"]
            else:
                vt = p.v_th
                J_si = p.J_L - p.J_0_buried * (math.exp(min(V_d / (p.n_id_buried * vt), 100.0)) - 1.0)
                ms = mott_schottky_analytical(0.85 - V_d, p)
                E_s = ms["E_s"]
                Q_sc = ms["Q_sc"]
            dpsi_H = (1.0 - p.chi_adapt) * eta_cat + Q_sc / p.C_H
            ox = oxide_electrostatics(L, xi, rho_ox, E_s, dpsi_H, p)
            # Supply the same partition voltage as in the neutral fast path.
            ox["dpsi_H"] = dpsi_H
            # In buried junction, ohmic IR drop adds directly to oxide potential drop (anodic: psi(0) > psi(L)!)
            # Check sign: anodic hole current flows from x=0 (Si) to x=L (catalyst) => psi(0) > psi(L) by +J*R_ox!
            ox["dpsi_ox_total"] = ox["dpsi_ox"] + dV_ox_ohm
            return {
                "J_si": J_si, "J_guess": J_guess, "V_d": V_d, "eta_cat": eta_cat,
                "dV_ox_ohm": dV_ox_ohm, "Phi_B_eff": Phi_B_eff, "E_s": E_s,
                "Q_sc": Q_sc, "ox": ox, "si": None,
            }

        # Non-buried MOS / adaptive junction: self-consistent barrier height Phi_B_eff
        Phi_B_eff = p.Phi_B0 + p.chi_adapt * eta_cat
        for _ in range(12):
            Phi_B_eff = float(np.clip(Phi_B_eff, 0.10, p.E_g_si + 0.30))
            if use_full_dd:
                si = solve_si_dd_1d(V_d, Phi_B_eff, p, N_si=N_si, max_iter=60,
                                    tol=1e-7, psi_init=state["psi"])
                state["psi"] = si["psi"]
                E_s = si["E_s"]
                Q_sc = si["Q_sc"]
                J_si = si["J"]
            else:
                vt = p.v_th
                V_n = vt * math.log(p.N_C_si / p.N_D_si)
                ms = mott_schottky_analytical(Phi_B_eff - V_n - V_d, p)
                E_s = ms["E_s"]
                Q_sc = ms["Q_sc"]
                J_0_sb = Q_E * p.S_n_it * p.N_C_si * math.exp(-Phi_B_eff / vt)
                J_si = p.J_L - J_0_sb * (math.exp(min(V_d / vt, 100.0)) - 1.0)
                si = None
            Q_tot = Q_sc + float(L * np.trapezoid(rho_ox, xi)) if L > 0 else Q_sc
            dpsi_H = (1.0 - p.chi_adapt) * eta_cat + Q_tot / p.C_H
            ox = oxide_electrostatics(L, xi, rho_ox, E_s, dpsi_H, p)
            Phi_new = p.Phi_B0 + p.chi_adapt * eta_cat - ox["dpsi_ox"] - ox["dpsi_siox"] - Q_tot / p.C_H
            Phi_new = float(np.clip(Phi_new, 0.10, p.E_g_si + 0.30))
            if abs(Phi_new - Phi_B_eff) < 1e-5:
                Phi_B_eff = Phi_new
                break
            Phi_B_eff = 0.5 * Phi_B_eff + 0.5 * Phi_new

        # Total electrostatic + ohmic voltage drop across oxide for ion drift
        # Note: for anodic hole current J > 0 flowing right, E_ohm = +J / sigma > 0 => psi(0) - psi(L) += +J*R_ox!
        ox["dpsi_ox_total"] = ox["dpsi_ox"] + dV_ox_ohm
        ox["dpsi_H"] = (1.0 - p.chi_adapt) * eta_cat + (Q_sc + ox["Q_ox"]) / p.C_H
        return {
            "J_si": J_si, "J_guess": J_guess, "V_d": V_d, "eta_cat": eta_cat,
            "dV_ox_ohm": dV_ox_ohm, "Phi_B_eff": Phi_B_eff, "E_s": E_s,
            "Q_sc": Q_sc, "ox": ox, "si": si,
        }

    if p.buried_junction and not use_full_dd and float(np.max(np.abs(rho_ox))) == 0.0:
        # Exact fast scalar path for neutral buried junction (identical equations, zero array overhead)
        vt = p.v_th
        J_L = p.J_L
        J_0_b = p.J_0_buried
        n_vt = p.n_id_buried * vt
        def res_fast(J_val: float) -> float:
            eta_c = oer_overpotential(J_val, p)
            V_d = eta_c - V_app + J_val * R_ox
            return (J_L - J_0_b * (math.exp(min(V_d / n_vt, 100.0)) - 1.0)) - J_val
        J_hi = max(J_L * 1.15, 50.0)
        J_lo = -10.0
        while res_fast(J_lo) < 0.0 and J_lo > -1e4:
            J_lo *= 5.0
        while res_fast(J_hi) > 0.0 and J_hi < 1e4:
            J_hi *= 2.0
        J_sol = brentq(res_fast, J_lo, J_hi, xtol=1e-9, rtol=1e-9, maxiter=100)
        eta_cat = oer_overpotential(J_sol, p)
        dV_ox_ohm = J_sol * R_ox
        V_d = eta_cat - V_app + dV_ox_ohm
        ms = mott_schottky_analytical(0.85 - V_d, p)
        ox = oxide_electrostatics(L, xi, rho_ox, ms["E_s"], (1.0 - p.chi_adapt) * eta_cat + ms["Q_sc"] / p.C_H, p)
        ox["dpsi_ox_total"] = ox["dpsi_ox"] + dV_ox_ohm
        ox["dpsi_H"] = (1.0 - p.chi_adapt) * eta_cat + ms["Q_sc"] / p.C_H
        return {
            "J_si": J_sol, "J_guess": J_sol, "J": J_sol, "V_d": V_d, "eta_cat": eta_cat,
            "dV_ox_ohm": dV_ox_ohm, "Phi_B_eff": p.Phi_B0, "E_s": ms["E_s"],
            "Q_sc": ms["Q_sc"], "ox": ox, "si": None, "R_info": R_info,
            "V_app": V_app, "V_ph": eta_cat - V_app,
        }

    # Find J such that f(J) = J_si(J) - J = 0 (strictly decreasing in J!)
    def residual(J_val: float) -> float:
        return eval_given_J(J_val)["J_si"] - J_val

    J_hi = max(p.J_L * 1.15, 50.0)
    J_lo = -10.0
    # Expand bracket gently if needed (e.g. strong reverse/dark cathodic current)
    r_hi = residual(J_hi)
    r_lo = residual(J_lo)
    while r_lo < 0.0 and J_lo > -1e4:
        J_lo *= 5.0
        r_lo = residual(J_lo)
    while r_hi > 0.0 and J_hi < 1e4:
        J_hi *= 2.0
        r_hi = residual(J_hi)

    if r_lo >= 0.0 and r_hi <= 0.0:
        J_sol = brentq(residual, J_lo, J_hi, xtol=1e-9, rtol=1e-9, maxiter=100)
    else:
        J_sol = J_lo if r_lo < 0 else J_hi

    res = eval_given_J(J_sol)
    res["J"] = J_sol
    res["R_info"] = R_info
    res["V_app"] = V_app
    # Photovoltage relative to dark OER equilibrium at same current:
    # V_ph = eta_cat(J) - V_app  (equals V_d - J*R_ox!)
    res["V_ph"] = res["eta_cat"] - V_app
    return res


def solve_voc(L: float, xi: np.ndarray, N_d: np.ndarray, rho_ox: np.ndarray,
              p: Params, N_si: int = 160, use_full_dd: bool = True) -> float:
    """Open-circuit photovoltage V_oc = -V_app(J=0) [V]."""
    def res_v(V_a: float) -> float:
        return solve_coupled_operating_point(V_a, L, xi, N_d, rho_ox, p,
                                             N_si=N_si, use_full_dd=use_full_dd)["J"]
    return -brentq(res_v, -1.2, 0.2, xtol=1e-7, maxiter=80)
