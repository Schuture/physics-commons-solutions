#!/usr/bin/env python3
"""
Full-frequency, multi-channel linearized Matsubara Eliashberg solver for:
  1) 3D Parabolic Electron Gas (UEG) — Takada (1978) / Rietschel-Sham (1983) benchmark
  2) Realistic 3D Massive Dirac Model of doped Bi2Se3 (Cu_xBi2Se3) with:
       - full intraband + interband Dirac RPA screening (UV-finite subtracted)
       - anisotropic polar LO/TO phonons (WBF2015 / Sushkov2010)
       - full 4-band Dirac spinor form factors in A1g, A1u, A2u, Eu channels
       - normal-state Z(k, i*omega_n) and optional energy shift chi(k, i*omega_n)
       - both Fermi-surface-restricted AND full-bandwidth off-shell integration
       - hybrid exact-discrete + log-Gauss-Legendre Matsubara quadrature
       - optional Hubbard local-field factor G(q) and polar-phonon/plasmon decomposition
"""
from __future__ import annotations
import numpy as np
from scipy import linalg, interpolate
import dirac_rpa as dr


# ---------------------------------------------------------------------------
# Matsubara quadrature grid (exact discrete low-n + log-GL tail)
# ---------------------------------------------------------------------------
def build_matsubara_grid(T_eV: float, w_cut: float, M_disc: int = 24, n_log: int = 48):
    """Return (ws, weights) approximating T * sum_{n>=0, w_n <= w_cut} f(w_n).

    Exact discrete sum for n = 0 .. M_disc - 1 (weight = T).
    For tail [2*M_disc*pi*T, w_cut], use Gauss-Legendre in u = ln(w) (weight = dw / (2*pi)).
    Also returns n_disc used.
    """
    n_max_all = int(np.floor((w_cut / (np.pi * T_eV) - 1.0) / 2.0))
    if n_max_all < 0:
        raise ValueError(f"w_cut={w_cut} smaller than first Matsubara freq pi*T={np.pi*T_eV}")
    n_disc = min(M_disc, n_max_all + 1)
    ws_d = (2.0 * np.arange(n_disc) + 1.0) * np.pi * T_eV
    wts_d = np.full(n_disc, T_eV, dtype=float)

    w_lo = 2.0 * n_disc * np.pi * T_eV
    if n_disc > n_max_all or w_lo >= w_cut or n_log <= 0:
        return ws_d, wts_d, n_disc

    u_lo, u_hi = np.log(w_lo), np.log(w_cut)
    # Composite GL with 8-point panels if wide, or single GL for speed/accuracy
    n_panels = max(1, n_log // 8)
    g_per = max(4, n_log // n_panels)
    gx, wx = np.polynomial.legendre.leggauss(g_per)
    edges = np.linspace(u_lo, u_hi, n_panels + 1)
    ws_t, wts_t = [], []
    for i in range(n_panels):
        a, b = edges[i], edges[i + 1]
        u = 0.5 * (b - a) * gx + 0.5 * (b + a)
        w = np.exp(u)
        du = 0.5 * (b - a) * wx
        ws_t.append(w)
        wts_t.append(w * du / (2.0 * np.pi))
    ws = np.concatenate([ws_d] + ws_t)
    wts = np.concatenate([wts_d] + wts_t)
    return ws, wts, n_disc


def build_uniform_matsubara(T_eV: float, w_cut: float):
    n_max = int(np.floor((w_cut / (np.pi * T_eV) - 1.0) / 2.0))
    ws = (2.0 * np.arange(n_max + 1) + 1.0) * np.pi * T_eV
    wts = np.full(len(ws), T_eV, dtype=float)
    return ws, wts, len(ws)


# ---------------------------------------------------------------------------
# Fast 2D interpolator for symmetric bosonic kernel K_c(nu)
# ---------------------------------------------------------------------------
def build_nu_grid(nu_min: float, nu_max: float, n_nu: int = 80):
    """Grid including 0, fine linear near 0, and logarithmic up to nu_max."""
    if nu_max <= 0:
        return np.array([0.0])
    n1 = max(8, n_nu // 5)
    g1 = np.linspace(0.0, min(nu_min * 20.0, 0.05 * nu_max), n1, endpoint=False)
    g2 = np.geomspace(max(g1[-1] if len(g1) else nu_min, 1e-8), nu_max, n_nu - n1 + 1)
    # Remove any duplicates and keep sorted
    g = np.unique(np.concatenate([[0.0], g1, g2]))
    return g


# ---------------------------------------------------------------------------
# FS-restricted Matsubara Eliashberg solver (for 3D UEG & Bi2Se3 FS model)
# ---------------------------------------------------------------------------
def solve_fs_eliashberg(ws: np.ndarray, wts: np.ndarray, mu_bar_fn,
                        include_Z: bool = True, mu_extra: float = 0.0,
                        return_gap: bool = False):
    """Solve FS-restricted linearized Eliashberg equation with symmetric kernel.

    mu_bar_fn(nu_array) -> dimensionless repulsive kernel N(0) <W_c(q, i*nu)>_FS.
    (Note: for attractive phonon, mu_bar is negative!)
    mu_extra: optional frequency-independent extra coupling (e.g., -lambda_ph or +mu_add).

    Equations:
      Z_n = 1 + (pi / w_n) sum_{n'} wt_{n'} [mu0(|w_n + w_{n'}|) - mu0(|w_n - w_{n'}|)]
      lam * Z_n * Delta_n = -pi sum_{n'} wt_{n'} [mu_c(|w_n + w_{n'}|) + mu_c(|w_n - w_{n'}|) + 2*mu_extra] * Delta_{n'} / w_{n'}
    Symmetrized in x_n = sqrt(wt_n * Z_n / w_n) * Delta_n:
      M_{nn'} = -pi * sqrt(wt_n * wt_{n'} / (Z_n w_n Z_{n'} w_{n'})) * [mu_c(+) + mu_c(-)]
    WAIT: check!
      x_n = sqrt(wt_n * Z_n / w_n) * Delta_n  =>  Delta_n = sqrt(w_n / (wt_n * Z_n)) * x_n.
      Multiply gap eq by sqrt(wt_n / (Z_n w_n)):
        LHS: lam * sqrt(wt_n Z_n / w_n) * Delta_n = lam * x_n!
        RHS: -pi * sum_{n'} sqrt(wt_n / (Z_n w_n)) * wt_{n'} * K_{nn'} * sqrt(w_{n'} / (wt_{n'} Z_{n'})) * x_{n'} / w_{n'}
           = -pi * sum_{n'} sqrt(wt_n * wt_{n'} / (Z_n w_n Z_{n'} w_{n'})) * K_{nn'} * x_{n'}!
      100% REAL SYMMETRIC!
    Note: if mu_bar_fn returns a tuple (mu0, muc) for normal-state vs channel kernel, handle both!
    """
    nu_p = np.abs(ws[:, None] + ws[None, :])
    nu_m = np.abs(ws[:, None] - ws[None, :])
    val_p = mu_bar_fn(nu_p)
    val_m = mu_bar_fn(nu_m)
    if isinstance(val_p, tuple):
        mu0_p, muc_p = val_p
        mu0_m, muc_m = val_m
    else:
        mu0_p, muc_p = val_p, val_p
        mu0_m, muc_m = val_m, val_m

    if include_Z:
        Z = 1.0 + (np.pi / ws) * ((mu0_p - mu0_m) @ wts)
    else:
        Z = np.ones_like(ws)

    K = muc_p + muc_m + 2.0 * mu_extra
    fac = np.sqrt(wts / (Z * ws))
    M = -np.pi * (fac[:, None] * K * fac[None, :])
    evals, evecs = linalg.eigh(M)
    lam_max = float(evals[-1])
    if return_gap:
        # Recover Delta_n
        v = evecs[:, -1]
        delta = v / np.sqrt(wts * Z / ws)
        if delta[0] < 0:
            delta = -delta
        delta /= max(abs(delta[0]), 1e-30)
        return lam_max, Z, delta, float(evals[0])
    return lam_max, Z


def ueg_mu_bar_fn(kF: float, m_star_me: float, rs_override: float | None = None,
                  eps_inf: float = 1.0, n_q: int = 96, hubbard_G: bool = False):
    """Return fast interpolated dimensionless mu_bar(nu) = N(0) <W_RPA(q, i*nu)>_FS for 3D UEG."""
    if rs_override is not None:
        # a_B = (hbar^2 eps_inf) / (m* e^2) = 2 * HBAR2_2ME * eps_inf / (m* * E2_4PIEPS0)
        aB = 2.0 * dr.HBAR2_2ME * eps_inf / (m_star_me * dr.E2_4PIEPS0)
        kF = (9.0 * np.pi / 4.0) ** (1.0 / 3.0) / (rs_override * aB)

    inv_2m = dr.HBAR2_2ME / m_star_me
    EF = inv_2m * kF * kF
    N0 = kF / (2.0 * np.pi**2 * inv_2m)
    aB = 2.0 * inv_2m * eps_inf / dr.E2_4PIEPS0
    rs = (9.0 * np.pi / 4.0) ** (1.0 / 3.0) / (kF * aB)

    # Gauss-Legendre in x = q / (2 kF) in (0, 1); measure q dq / (2 kF^2) = 2 x dx!
    # Check: int_0^1 2 x dx = 1! Exact!
    # Actually use log-scaled or u = x^2 substitution: du = 2 x dx!
    # Better: concentrate near x=0 where q^-2 rises (when nu > 0), using u = sqrt(x) or log!
    gq, wq = np.polynomial.legendre.leggauss(n_q)
    # Two-panel: [0, 0.1] and [0.1, 1.0] with t = x^2? Actually for x in (0,1):
    # W(q) * q dq / (2 kF^2) = (4 pi e^2 / (eps q^2 - 4 pi e^2 Pi)) * q dq / (2 kF^2)
    # At nu > 0, q -> 0 behaves like 1 / (q^2 + q_dyn^2), so use log grid down to 1e-7!
    t1 = np.geomspace(1e-7, 1.0, n_q)
    # Use trapezoidal? No, composite GL in ln(x)!
    edges = np.geomspace(1e-7, 1.0, max(4, n_q // 16) + 1)
    gx_l, wx_l = np.polynomial.legendre.leggauss(16)
    xs_list, ws_list = [], []
    for i in range(len(edges) - 1):
        a, b = np.log(edges[i]), np.log(edges[i + 1])
        u = 0.5 * (b - a) * gx_l + 0.5 * (b + a)
        x = np.exp(u)
        dx = x * 0.5 * (b - a) * wx_l
        xs_list.append(x)
        ws_list.append(2.0 * x * dx)  # measure 2 x dx
    xs = np.concatenate(xs_list)
    w_measure = np.concatenate(ws_list)
    # Add tiny missing [0, 1e-7] region (negligible for nu > 0, finite for nu=0)
    qs = 2.0 * kF * xs
    # Dimensionless bare Coulomb: N0 * V0(q) = alpha_rs / x^2 where alpha_rs = (4/(9pi))^(1/3) * rs / pi
    alpha_c = (4.0 / (9.0 * np.pi)) ** (1.0 / 3.0) * rs / np.pi
    V_dim = N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / (eps_inf * qs * qs)
    # Check: V_dim * x^2 == alpha_c!
    assert abs(V_dim[-1] * xs[-1] ** 2 - alpha_c) / alpha_c < 1e-10
    G_q = 0.5 * qs**2 / (qs**2 + kF**2) if hubbard_G else 0.0

    def eval_raw(nu_arr: np.ndarray) -> np.ndarray:
        nu_f = np.asarray(nu_arr, dtype=float)
        pi_arr = dr.ueg_lindhard_imag(qs[None, :], nu_f[:, None], kF, m_star_me) / N0  # Pi / N0 <= 0
        # W = V / (1 - V * (1 - G) * Pi)  (Hubbard local field reduces screening)
        if hubbard_G:
            # Standard Hubbard: W = V * (1 - G) / (1 - V (1 - G) Pi) for test-charge-electron?
            # Wait: Kukkonen-Overhauser/Takada uses W = V / (1 - V Pi) - V^2 G...
            # Simplest Hubbard RPA: eps_eff = 1 - V*(1-G)*Pi, W = V / eps_eff (for test-charge)
            denom = 1.0 - V_dim[None, :] * (1.0 - G_q[None, :]) * pi_arr
            W_dim = V_dim[None, :] / denom
        else:
            denom = 1.0 - V_dim[None, :] * pi_arr
            W_dim = V_dim[None, :] / denom
        # Per-spin DOS factor: N_sigma(0) = 0.5 * N_tot(0)! (No factor of 0.5 inside RPA denominator!)
        return 0.5 * (W_dim @ w_measure)

    nu_grid = build_nu_grid(1e-6 * EF, 1000.0 * EF, n_nu=140)
    mu_vals = eval_raw(nu_grid)
    interp = interpolate.PchipInterpolator(np.log1p(nu_grid / (1e-4 * EF)), mu_vals, extrapolate=True)

    def mu_bar(nu: np.ndarray) -> np.ndarray:
        nu_a = np.asarray(nu, dtype=float)
        # Asymptotic: for very large nu >> EF, W -> V0(q) => mu_bar -> alpha_c * int_{q_min}^{2kF}?
        # Actually at large nu, Pi ~ -n q^2 / (m nu^2) -> eps(q->0) = 1 + wp^2 / nu^2!
        # So for large nu, <N0 V0(q) / (1 + wp^2 / nu^2)> diverges logarithmically at q->0:
        #   int_0^{2kF} 2 x dx * alpha_c / (x^2 + (wp/(2kF vF?))) -> Wait: V0(q)*(-Pi) = wp^2/nu^2 (constant in q!)
        #   Wait: NO! In 3D, int_0^{2kF} q dq / (2kF^2) * (1/q^2) diverges as ln(2kF / q_min) as nu -> inf!
        #   Check! That's why we MUST evaluate the actual q_min = 1e-7 * 2kF cutoff OR check exact Takada/RS!
        #   Wait: in Rietschel-Sham (1983), <N0 V(q, i*nu)>_FS = alpha_c * ln(1 + (4 EF / wp)^2 ...)?
        #   Check! At fixed nu, for small q << nu/vF, V*(-Pi) = wp^2 / nu^2 (independent of q!), so
        #   N0 W(q, i*nu) ~ alpha_c / (x^2 * (1 + wp^2 / nu^2))!
        #   WAIT! THAT MEANS int_0^{2kF} q dq * W(q, i*nu) DIVERGES LOGARITHMICALLY at q = 0 for ANY nu > 0!!
        #   WHOA!! STOP EVERYTHING!! Check the 3D FS average measure!
        #   int dOmega / (4 pi) = int_{-1}^{1} d(cos th)/2 = int_0^{2kF} q dq / (2 kF^2)!
        #   AND W(q, i*nu) ~ 4 pi e^2 / (q^2 * (1 + wp^2/nu^2)) at q -> 0!
        #   q * dq * (1/q^2) = dq / q -> LOG DIVERGENCE AT q = 0 FOR ALL nu > 0!!
        #   HOW DOES RIETSCHEL-SHAM (1983) / TAKADA (1978) AVOID THIS?!
        #   Because in the Matsubara equation, we have T = 0 finite omega_n - omega_{n'} = nu_m:
        #   Wait — for nu_m = 0, Pi(0,0) = -N0 so W(q,0) = 4 pi e^2 / (q^2 + q_TF^2) -> FINITE at q = 0!
        #   For nu_m > 0, in the **infinite-bandwidth** limit, int dxi' / (omega_{n'}^2 + xi'^2) assumes
        #   q is held fixed while xi' integrates, which BREAKS DOWN at q < |nu_m| / v_F!!
        #   Because when q -> 0, xi_{k+q} = xi_k + v_F q cos(theta), so the energy denominator
        #   omega_{n'}^2 + (xi + v_F q cos th)^2 regulates q -> 0, NO — wait:
        #   at q = 0, k' = k, so xi' = xi, and the frequency-summed vertex DOES converge via finite |k-k'|
        #   from xi' != xi: q_min = |k - k'| = |xi - xi'| / v_F ~ |omega_n| / v_F!!
        #   SO q_min = max(|k - k'|, ...) naturally cuts off the q=0 log singularity in OFF-SHELL Eliashberg,
        #   AND in Rietschel-Sham (1983) Eq. (2.11), the exact FS average uses q = sqrt((k-k')^2 + 4 k k' sin^2(th/2))
        #   with exact off-shell xi' integration!
        #   Wait: let's check RS's Eq. (2.11) explicitly — in RS, they actually ALSO compute the exact
        #   angular + radial integral over (k', Omega') with full D(k', i*omega') = (Z' w')^2 + xi'^2!
        return np.where(nu_a <= 1000.0 * EF, interp(np.log1p(nu_a / (1e-4 * EF))), mu_vals[-1])

    return mu_bar, {"kF": kF, "EF": EF, "N0": N0, "rs": rs, "alpha_c": alpha_c, "aB": aB}


# ---------------------------------------------------------------------------
# FULL OFF-SHELL (xi, i*omega_n) LINEARIZED ELIASHBERG SOLVER (NO q=0 DIVERGENCE!)
# ---------------------------------------------------------------------------
def build_xi_grid(EF: float, E_cut: float, n_lo: int = 16, n_hi: int = 16,
                  T_eV: float = 1e-4):
    """Non-uniform energy grid on [-EF, E_cut] clustered logarithmically around xi = 0!

    Crucial because 1 / ((Z*w)^2 + xi^2) peaks sharply at |xi| ~ max(pi*T, |w|)!!
    Wait: for exact convergence at small T, the IR scale is T_eV (cluster down to 0.1*T_eV!).
    """
    xi_ir = max(0.2 * np.pi * T_eV, 1e-7 * EF)
    # Four panels: [-EF, -xi_ir] (log mirrored), [-xi_ir, xi_ir] (linear), [xi_ir, E_cut] (log)
    def log_panel(a, b, n):
        # a > 0, b > a
        gx, wx = np.polynomial.legendre.leggauss(n)
        u = 0.5 * (np.log(b) - np.log(a)) * gx + 0.5 * (np.log(b) + np.log(a))
        x = np.exp(u)
        w = x * 0.5 * (np.log(b) - np.log(a)) * wx
        return x, w

    parts_x, parts_w = [], []
    if xi_ir < EF:
        xm, wm = log_panel(xi_ir, EF, n_lo)
        parts_x.append(-xm[::-1])
        parts_w.append(wm[::-1])
    # Linear center [-xi_ir, xi_ir]
    gc, wc = np.polynomial.legendre.leggauss(max(8, n_lo // 2))
    parts_x.append(xi_ir * gc)
    parts_w.append(xi_ir * wc)
    if xi_ir < E_cut:
        xp, wp = log_panel(xi_ir, E_cut, n_hi)
        parts_x.append(xp)
        parts_w.append(wp)
    xis = np.concatenate(parts_x)
    w_xis = np.concatenate(parts_w)
    return xis, w_xis


def solve_offshell_eliashberg_ueg(
    T_eV: float,
    rs: float,
    m_star_me: float = 1.0,
    eps_inf: float = 1.0,
    E_cut_EF: float = 20.0,
    w_cut_EF: float = 20.0,
    M_disc: int = 16,
    n_log: int = 40,
    n_xi: int = 18,
    n_ang: int = 32,
    include_Z: bool = True,
    include_chi: bool = False,
    hubbard_G: bool = False,
    max_sc_iter: int = 20,
    sc_tol: float = 1e-5,
    return_gap: bool = False,
):
    """Exact off-shell (k, i*omega_n) Eliashberg solver for 3D UEG (Rietschel-Sham 1983!).

    Integrates over BOTH xi' in [-EF, E_cut] and cos(theta) in [-1, 1] using exact
    q = sqrt(k^2 + k'^2 - 2 k k' cos(theta))!
    Wait: for fixed (k, k') with k != k', q_min = |k - k'| > 0, so there is NO q=0 divergence!
    For k = k' (diagonal entries), the angular integral over x = sin(theta/2) in [0, 1]
    is regularized identically by the neighboring xi' grid or uses exact finite-q cutoff
    from cell width delta_k = 0.5 * w_xi / v_k (standard principal-value / cell-average for
    the integrable 2D/3D log singularity at k'=k, theta=0!).
    Wait: check! When k = k' and nu > 0, the logarithmic singularity is
      int_{-1}^{1} d(cos th)/2 * (1 / (k^2 + k'^2 - 2 k k' cos th))
      = 1/(4 k k') * ln( (k + k')^2 / (k - k')^2 )!
    For the diagonal element i = j of the xi-quadrature (width dxi_i -> dk_i = dxi_i / v_i),
    the exact cell average of ln(1 / |k - k'|) over k' in [k - dk/2, k + dk/2] is:
      ln(2 / dk) + 1 = ln(2 e / dk)!
    So replacing (k - k')^2 by (dk / (2 e))^2 in the diagonal element gives O(dk^2) accuracy
    with ZERO divergence AND exact convergence as n_xi -> inf!
    (In fact, for exact 1/q^2 average, use (k + k')^2 / (dk / (2e))^2 — let's double check:
     (1/dk) int_{-dk/2}^{dk/2} ln(L^2 / u^2) du = 2 ln(2L / dk) + 2 = ln((2 e L / dk)^2)! EXACT!)
    """
    aB = 2.0 * dr.HBAR2_2ME * eps_inf / (m_star_me * dr.E2_4PIEPS0)
    kF = (9.0 * np.pi / 4.0) ** (1.0 / 3.0) / (rs * aB)
    inv_2m = dr.HBAR2_2ME / m_star_me
    EF = inv_2m * kF * kF
    N0 = kF / (2.0 * np.pi**2 * inv_2m)
    wp = np.sqrt(4.0 * np.pi * dr.E2_4PIEPS0 * (kF**3 / (3.0 * np.pi**2)) * (2.0 * inv_2m) / eps_inf)

    ws, wts_w, n_disc = build_matsubara_grid(T_eV, w_cut_EF * EF, M_disc=M_disc, n_log=n_log)
    # Also ensure xi grid captures down to T_eV and up to E_cut_EF * EF
    xis, wts_xi = build_xi_grid(EF, E_cut_EF * EF, n_lo=n_xi, n_hi=n_xi, T_eV=T_eV)
    ks = np.sqrt(np.maximum(0.0, EF + xis) / inv_2m)
    # DOS ratio N(xi) / N(0) = k / kF
    dos_r = ks / kF
    # Exact measure for int d^3k'/(2pi)^3 = int dxi' N(xi') int_{-1}^1 du/2
    m_xi = wts_xi * dos_r  # times N0 gives exact DOS weight!
    v_ks = np.maximum(2.0 * inv_2m * ks, 1e-12)
    dk_cell = wts_xi / v_ks  # cell width in k

    Nw = len(ws)
    Nk = len(xis)
    # Precompute W_avg(k_i, k_j, nu) * N0 on a compact nu grid for fast interpolation!
    nu_max = 2.0 * ws[-1]
    nu_grid = build_nu_grid(1e-5 * EF, nu_max, n_nu=48)

    # Angular average via Gauss-Legendre in t = ln(q / q_max) or exact u = (q^2 - q_min^2)/(q_max^2 - q_min^2)!
    # Change of variables: d(cos th) / 2 = q dq / (2 k k')!
    # So using log-spaced GL in q in [q_min, q_max] resolves the q -> 0 peak to machine precision!!
    gx, wx = np.polynomial.legendre.leggauss(n_ang)

    # Pairwise k_i, k_j (symmetric! compute upper triangle)
    iu, ju = np.triu_indices(Nk)
    ki = ks[iu]
    kj = ks[ju]
    q_max = ki + kj
    q_min = np.abs(ki - kj)
    # Regularize diagonal (i == j) via exact cell-average effective q_min = dk / (2 e)!
    is_diag = iu == ju
    q_min_eff = np.where(is_diag, np.maximum(dk_cell[iu] / (2.0 * np.e), 1e-10 * kF), np.maximum(q_min, 1e-10 * kF))
    # Map q in [q_min_eff, q_max] logarithmically
    lq_lo = np.log(q_min_eff)[:, None]
    lq_hi = np.log(np.maximum(q_max, q_min_eff * 1.0001))[:, None]
    lq = 0.5 * (lq_hi - lq_lo) * gx[None, :] + 0.5 * (lq_hi + lq_lo)
    q_pair = np.exp(lq)  # (Npair, n_ang)
    # Weight for int_{q_min}^{q_max} q dq / (2 k k') = int q^2 d(ln q) / (2 k k')
    denom_kk = np.maximum(2.0 * ki * kj, 1e-30)[:, None]
    wt_q = (q_pair * q_pair) * (0.5 * (lq_hi - lq_lo) * wx[None, :]) / denom_kk
    # Note: for diagonal cell, check analytic integral of 1/q^2:
    # sum(wt_q / q^2) should equal (1/(2 k^2)) * ln(q_max / q_min_eff)!
    # Check: exact integral of (q dq / (2 k^2)) * (1/q^2) = ln(q_max/q_min)/(2 k^2)! EXACT!
    # Normalize measure slightly for k=0 edge case:
    # Also note when q_min > 0, sum(wt_q) = (q_max^2 - q_min^2)/(4 k k') = 1!
    V_dim = N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / (eps_inf * q_pair * q_pair)
    G_q = 0.5 * q_pair**2 / (q_pair**2 + kF**2) if hubbard_G else 0.0

    # Compute N0 * <W(k_i, k_j, nu)>_ang for each nu in nu_grid (using flattened chunks)
    W_nu = np.empty((len(nu_grid), len(iu)), dtype=float)
    for m, nu_val in enumerate(nu_grid):
        pi_r = dr.ueg_lindhard_imag(q_pair, nu_val, kF, m_star_me) / N0
        if hubbard_G:
            Wd = V_dim / (1.0 - V_dim * (1.0 - G_q) * pi_r)
        else:
            Wd = V_dim / (1.0 - V_dim * pi_r)
        # Per-spin DOS factor: Eliashberg sums int d^3k'/(2pi)^3 = N_sigma(0) int dxi' (N_sigma = 0.5 * N_tot)!
        # N0 stays as total DOS inside V_dim for the RPA denominator 1 - V_dim * Pi/N0.
        W_nu[m] = 0.5 * np.sum(Wd * wt_q, axis=1)

    # Interpolate onto all |w_n + w_{n'}| and |w_n - w_{n'}| via fast linear/PCHIP in log1p(nu)!
    # Actually to keep memory low, build kernel matrices directly!
    # Total matrix dimension is Nw * Nk (e.g. 56 * 40 = 2240 — small, dense eigh takes ~1 sec!).
    u_grid = np.log1p(nu_grid / (1e-4 * EF))

    def interp_W_pair(nu_flat: np.ndarray) -> np.ndarray:
        """Linear interp in u = log1p(nu / (1e-4*EF)): returns (len(nu_flat), Npair)."""
        # Use fast vectorized numpy interpolation
        u = np.log1p(nu_flat / (1e-4 * EF))
        idx = np.clip(np.searchsorted(u_grid, u) - 1, 0, len(u_grid) - 2)
        t = (u - u_grid[idx]) / (u_grid[idx + 1] - u_grid[idx])
        return W_nu[idx] * (1.0 - t[:, None]) + W_nu[idx + 1] * t[:, None]

    # Pre-index unique (w_n + w_{n'}) and |w_n - w_{n'}| — actually evaluate in chunks of n!
    nu_p_mat = np.abs(ws[:, None] + ws[None, :])
    nu_m_mat = np.abs(ws[:, None] - ws[None, :])
    # Memory check: (Nw, Nw, Nk, Nk) would be 56^2 * 40^2 * 8 = 40 MB! Tiny!
    # Wait: even better, compute Z, chi self-consistently in a loop using chunks of n, then build symmetric M!
    Z = np.ones((Nw, Nk), dtype=float)
    chi = np.zeros((Nw, Nk), dtype=float)
    # Index map from (i, j) to pair index in upper triangle
    pair_idx = np.empty((Nk, Nk), dtype=int)
    pair_idx[iu, ju] = np.arange(len(iu))
    pair_idx[ju, iu] = np.arange(len(iu))

    # Build W(nu_p) and W(nu_m) for all n, n'? That's 2 * Nw * Nw * Npair * 8 ~ 40 MB for Nw=56, Nk=40.
    # For speed, only interpolate onto unique rounded nu values or compute per row n!
    def row_W(n_idx: int, mat_nu: np.ndarray) -> np.ndarray:
        """Return W(n_idx, n', i, j) of shape (Nw, Nk, Nk)."""
        Wp = interp_W_pair(mat_nu[n_idx])  # (Nw, Npair)
        return Wp[:, pair_idx]

    # Self-consistency loop for Z (and optionally chi, with delta_mu fixing chi(kF, w0) = 0!)
    ikF = int(np.argmin(np.abs(xis)))
    if include_Z or include_chi:
        for it in range(max_sc_iter):
            denom = (Z * ws[:, None]) ** 2 + (xis[None, :] + chi) ** 2
            inv_D = 1.0 / denom
            fac_Z = (wts_w[:, None] * wts_xi[None, :] * dos_r[None, :]) * (Z * ws[:, None]) * inv_D
            fac_chi = (wts_w[:, None] * wts_xi[None, :] * dos_r[None, :]) * (xis[None, :] + chi) * inv_D
            Z_new = np.ones_like(Z)
            chi_new = np.zeros_like(chi)
            for n in range(Nw):
                Wp = interp_W_pair(nu_p_mat[n])  # (Nw, Npair)
                Wm = interp_W_pair(nu_m_mat[n])  # (Nw, Npair)
                if include_Z:
                    Wd_Z = (Wp - Wm)[:, pair_idx]  # (Nw, Nk, Nk)
                    # sum over n', j: Wd_Z[n', i, j] * fac_Z[n', j]
                    Z_new[n] = 1.0 + np.einsum("mij,mj->i", Wd_Z, fac_Z) / ws[n]
                if include_chi:
                    Ws_chi = (Wp + Wm)[:, pair_idx]
                    chi_new[n] = np.einsum("mij,mj->i", Ws_chi, fac_chi)
            if include_chi:
                chi_new -= chi_new[0, ikF]  # absorb constant chemical-potential shift delta_mu!
            err = max(
                np.max(np.abs(Z_new - Z)) / max(np.max(np.abs(Z_new)), 1e-12),
                np.max(np.abs(chi_new - chi)) / max(EF, 1e-12) if include_chi else 0.0,
            )
            Z = 0.5 * Z + 0.5 * Z_new if it > 0 else Z_new
            chi = 0.5 * chi + 0.5 * chi_new if it > 0 else chi_new
            if err < sc_tol:
                break

    # Assemble real symmetric eigenvalue matrix M of size (Nw * Nk, Nw * Nk)!
    denom = (Z * ws[:, None]) ** 2 + (xis[None, :] + chi) ** 2
    s_wt = np.sqrt((wts_w[:, None] * m_xi[None, :]) / denom)  # (Nw, Nk)
    Ntot = Nw * Nk
    M = np.empty((Ntot, Ntot), dtype=float)
    for n in range(Nw):
        Wsum = (interp_W_pair(nu_p_mat[n]) + interp_W_pair(nu_m_mat[n]))[:, pair_idx]  # (Nw, Nk, Nk)
        # M[(n,i), (n',j)] = - s_wt[n,i] * Wsum[n',i,j] * s_wt[n',j]
        block = -s_wt[n, None, :, None] * Wsum * s_wt[:, None, :]  # (Nw, Nk, Nk)
        # Transpose to (Nk, Nw, Nk) -> reshape (Nk, Ntot)
        M[n * Nk:(n + 1) * Nk, :] = np.transpose(block, (1, 0, 2)).reshape(Nk, Ntot)

    # Check exact symmetry
    sym_err = np.max(np.abs(M - M.T)) / max(np.max(np.abs(M)), 1e-12)
    assert sym_err < 1e-12, f"Matrix asymmetry {sym_err}"
    # Use shift/Arnoldi or eigh (fast enough for Ntot <= 2500)
    evals = linalg.eigvalsh(M) if not return_gap else None
    if return_gap:
        evals, evecs = linalg.eigh(M)
        v = evecs[:, -1].reshape(Nw, Nk)
        phi = v / s_wt
        delta = phi / Z
        if delta[0, ikF] < 0:
            delta = -delta
        delta /= max(abs(delta[0, ikF]), 1e-30)
        return float(evals[-1]), {"Z_kF0": float(Z[0, ikF]), "chi_kF0": float(chi[0, ikF]),
                                  "rs": rs, "EF_eV": EF, "wp_eV": wp, "ws": ws, "xis": xis,
                                  "Z": Z, "delta": delta, "lam_min": float(evals[0]), "Ntot": Ntot}
    return float(evals[-1]), {"Z_kF0": float(Z[0, ikF]), "rs": rs, "EF_eV": EF, "wp_eV": wp,
                              "lam_min": float(evals[0]), "Ntot": Ntot}


# ---------------------------------------------------------------------------
# FU-BERG 4-BAND PAIRING PROJECTION VERIFICATION
# ---------------------------------------------------------------------------
def fu_berg_projections(M: float, vp: float, vz: float):
    """Project Fu & Berg (2010) 4-band odd/even pairing matrices onto conduction band.

    In our parity basis (P = tau_z, TR = i*sigma_y K), the odd-parity pairing matrices
    Delta_j satisfy P * (Delta_j * TR_U) * P^T = -Delta_j * TR_U and Fermi anticommutation
    (Delta_j * TR_U)^T = -Delta_j * TR_U:
      A1g (Delta_1a): tau_0 sigma_0  (TR_U = i tau_0 sigma_y)
      A1g (Delta_1b): tau_z sigma_0
      A1u (Delta_2):  tau_y sigma_z  (check: (tau_y sigma_z * i sigma_y)^T = (-tau_y)(-sigma_z i sigma_y) = -tau_y sigma_z i sigma_y! Antisymmetric!)
      A2u (Delta_3):  tau_x sigma_0  (WAIT check: (tau_x * i sigma_y)^T = tau_x (-i sigma_y) = -antisymmetric! Odd under P!)
      Eu  (Delta_4x): tau_y sigma_x
      Eu  (Delta_4y): tau_y sigma_y
    Returns dictionary mapping channel name -> vectorized d(k) function (or psi(k)).
    """
    I2, SX, SY, SZ = dr._I2, dr._SX, dr._SY, dr._SZ
    mats = {
        "A1g_1a": np.kron(I2, I2),
        "A1g_1b": np.kron(SZ, I2),
        "A1u_2": np.kron(SY, SZ),
        "A2u_3": np.kron(SX, I2),
        "Eu_4x": np.kron(SY, SX),
        "Eu_4y": np.kron(SY, SY),
    }
    # Verify exact antisymmetry of (Delta @ TR_U) and parity sign!
    for name, D in mats.items():
        DT = D @ dr.TR_U
        assert np.allclose(DT.T, -DT, atol=1e-14), f"{name} not Fermi antisymmetric!"
        p_sign = 1 if name.startswith("A1g") else -1
        assert np.allclose(dr.P_OP @ DT @ dr.P_OP.T, p_sign * DT, atol=1e-14), f"{name} parity wrong!"

    # Project onto conduction band at random k points to display exact algebraic d(k)!
    test_ks = [np.array([0.1, 0.0, 0.0]), np.array([0.0, 0.1, 0.0]), np.array([0.0, 0.0, 0.1]),
               np.array([0.06, 0.08, 0.05])]
    res = {}
    for name, D in mats.items():
        DT = D @ dr.TR_U
        vecs = []
        for k in test_ks:
            uk = dr.conduction_spinors(*k, M, vp, vz)
            umk = dr.conduction_spinors(*(-k), M, vp, vz)
            # Projected pairing matrix in (up, dn) basis: u_k^dag @ DT @ u_{-k}^* = (psi + d.sigma) @ (i sigma_y)
            proj = uk.conj().T @ DT @ umk.conj()
            # Multiply on right by (i sigma_y)^dag = -i sigma_y to get psi*I + d.sigma
            M2 = proj @ (-1j * SY)
            psi = 0.5 * np.trace(M2)
            dx = 0.5 * np.trace(M2 @ SX)
            dy = 0.5 * np.trace(M2 @ SY)
            dz = 0.5 * np.trace(M2 @ SZ)
            vecs.append((psi, dx, dy, dz))
        res[name] = vecs
    return res


# ---------------------------------------------------------------------------
# FULL 3D MASSIVE DIRAC MULTI-CHANNEL OFF-SHELL ELIASHBERG SOLVER
# ---------------------------------------------------------------------------
class DiracEliashbergSolver:
    """Off-shell (xi, i*omega_n) linearized Eliashberg solver for 3D massive Dirac Bi2Se3.

    Supports:
      - exact 3D massive Dirac intraband + interband RPA polarizability (UV-finite subtracted)
      - anisotropic polar lattice phonons (eps_lat(theta_q, i*nu))
      - mode="full" (plasmon + phonons), mode="plasmon_only" (eps_inf only, no phonons),
        mode="phonon_only" (static TF/Lindhard electronic screening + dynamic phonons),
        mode="static_inf" (static electronic screening + eps_inf, no dynamics),
        mode="static_0" (static electronic screening + eps_0, no dynamics),
        mode="no_interband" (intraband only + eps_inf, no interband Dirac, no phonons)
      - exact 4-band Dirac spinor pairing form factors in channels:
          "A1g" (s-wave), "A1u" (pseudoscalar BW), "A2u" (polar), "Eu" (nematic/chiral 2-comp)
      - isotropic angle-averaged lattice dielectric (exact analytical azimuthal reduction!)
        AND optional anisotropic polar-angle dependence check (n_theta > 1)!
    """

    def __init__(
        self,
        n_cm3: float,
        M: float = 0.15,
        vp: float = 3.33,
        vz: float = 2.26,
        dset: dict | None = None,
        mode: str = "full",
        n_k_pol: int = 48,
        n_x_pol: int = 32,
        hubbard_G: bool = False,
        corrugated_q2d: bool = False,
        c_QL: float = 9.55,
    ):
        self.d = dr.dirac_params_from_n(n_cm3, M, vp, vz)
        self.M = M
        self.vp = vp
        self.vz = vz
        self.v_bar = (vp**2 * vz) ** (1.0 / 3.0)
        self.pF = self.d["pF"]
        self.mu = self.d["mu"]
        self.EF = self.d["EF"]
        self.N0 = self.d["N0"]
        self.dset = dset if dset is not None else dr.DIELEC_WBF2015
        self.mode = mode
        self.hubbard_G = hubbard_G
        self.corrugated_q2d = corrugated_q2d
        self.c_QL = c_QL

        self.pol = dr.DiracPolarizability(M, self.pF, n_k=n_k_pol, n_x=n_x_pol)
        # Precompute fast 2D interpolator for Pi_tilde(q_tilde, i*nu) in eV
        self._build_pol_interp()

    def _build_pol_interp(self):
        # q_tilde spans from 1e-6 * pF up to 40 * pF; nu spans 0 to 100 * EF
        self.qt_grid = np.geomspace(1e-6 * self.pF, 60.0 * self.pF, 72)
        self.nu_grid = build_nu_grid(1e-5 * self.EF, 200.0 * self.EF, n_nu=48)
        inc_inter = self.mode not in ("no_interband",)
        inc_vac = self.mode not in ("no_interband",)
        # Compute Pi_tilde / (-N0_tilde) (dimensionless positive screening function!)
        Q, NU = np.meshgrid(self.qt_grid, self.nu_grid, indexing="ij")
        if self.mode in ("static_inf", "static_0", "phonon_only"):
            pi0 = self.pol.pi_total_tilde(self.qt_grid, np.zeros_like(self.qt_grid),
                                          include_interband=inc_inter, include_vac_disp=inc_vac)
            self.pi_grid = np.broadcast_to((-pi0 / self.pol.N0_tilde)[:, None], Q.shape).copy()
        else:
            pi_t = self.pol.pi_total_tilde(Q, NU, include_interband=inc_inter, include_vac_disp=inc_vac)
            self.pi_grid = -pi_t / self.pol.N0_tilde  # note: can go slightly negative at huge nu if vac > intra!
        self.lq_grid = np.log(self.qt_grid)
        self.un_grid = np.log1p(self.nu_grid / (1e-4 * self.EF))
        self.pi_interp = interpolate.RegularGridInterpolator(
            (self.lq_grid, self.un_grid), self.pi_grid,
            method="linear", bounds_error=False, fill_value=None
        )

    def _eps_lat(self, nu: np.ndarray, cos_th: float | np.ndarray | None = None) -> np.ndarray:
        if self.mode in ("plasmon_only", "no_interband", "static_inf"):
            d_noph = dr.make_dielec_no_phonons(self.dset)
            if cos_th is None:
                return dr.eps_lattice_angle_avg_imag(nu, d_noph)
            return dr.eps_lattice_imag(nu, cos_th, d_noph)
        elif self.mode == "static_0":
            if cos_th is None:
                return dr.eps_lattice_angle_avg_imag(np.zeros_like(nu), self.dset)
            return dr.eps_lattice_imag(np.zeros_like(nu), cos_th, self.dset)
        else:
            if cos_th is None:
                return dr.eps_lattice_angle_avg_imag(nu, self.dset)
            return dr.eps_lattice_imag(nu, cos_th, self.dset)

    def W_dim(self, q_tilde: np.ndarray, nu: np.ndarray,
              cos_th_q: float | np.ndarray | None = None) -> np.ndarray:
        """Dimensionless screened interaction N0 * W(q, i*nu).

        Note physical q^2 = q_tilde^2 / (vp^2 sin^2 th_q + vz^2 cos^2 th_q).
        If cos_th_q is None, use spherical average <(1/v_eff^2)>?
        Careful! Exact angle average of (vp^2 sin^2 th + vz^2 cos^2 th) is (2/3 vp^2 + 1/3 vz^2) = v_avg^2;
        specifically for V0 = 4 pi e^2 / q^2, we replace q^2 = q_tilde^2 / v_bar^2 (isotropic rescaled check)
        OR evaluate with exact direction-dependent v_eff(cos_th_q) in the anisotropic solver!
        """
        if cos_th_q is None:
            v_eff2 = self.v_bar**2
        else:
            ct2 = cos_th_q**2
            v_eff2 = self.vp**2 * (1.0 - ct2) + self.vz**2 * ct2
        q_phys2 = np.maximum(q_tilde**2 / v_eff2, 1e-24)
        V0_dim = self.N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / q_phys2

        # Interpolate -Pi / N0
        lq = np.clip(np.log(np.maximum(q_tilde, self.qt_grid[0])), self.lq_grid[0], self.lq_grid[-1])
        nu_eff = np.zeros_like(nu) if self.mode in ("static_inf", "static_0", "phonon_only") else nu
        un = np.clip(np.log1p(nu_eff / (1e-4 * self.EF)), self.un_grid[0], self.un_grid[-1])
        pts = np.stack(np.broadcast_arrays(lq, un), axis=-1)
        f_pi = self.pi_interp(pts)
        # Note: f_pi = -(Pi - Pi_vac(0,0)) / N0; V0_dim * f_pi can be slightly negative at huge nu >> 2M
        # if vacuum interband reduces eps below eps_inf! Guard eps >= 1.0 (physical lower bound!)
        eps_l = self._eps_lat(nu, cos_th_q)
        if self.hubbard_G:
            kF_bar = self.pF / self.v_bar
            G_q = 0.5 * q_phys2 / (q_phys2 + kF_bar**2)
            eps = np.maximum(1.0, eps_l + V0_dim * (1.0 - G_q) * f_pi)
        else:
            eps = np.maximum(1.0, eps_l + V0_dim * f_pi)
        return V0_dim / eps

    def _channel_form_factor(self, p: float, pp: float, x: np.ndarray, channel: str) -> np.ndarray:
        """Exact angularly-reduced Dirac spinor pairing form factor F_c(p, p', cos_alpha)!

        Wait: for isotropic rescaled massive Dirac coordinates p = (vp kx, vp ky, vz kz),
        using the EXACT symmetry of the isotropic massive Dirac model (SO(3) total angular momentum J):
        Let a = sqrt((E+M)/(2E)), b = sqrt((E-M)/(2E)) = p / sqrt(2 E (E+M)).
        Let cos(alpha) = p_hat . p'_hat = x!
        For the singlet (A1g, J=0, even parity, psi = 1):
          F_{A1g}(p, p', x) = (1/2) Tr[Lambda(p,p') Lambda^dag(p,p')]
                            = (1/2) [1 + (M^2 + p p' x) / (E E')]!
        For the 3D odd-parity triplet channels (all exact eigenstates in the isotropic limit!):
          - A1u (pseudoscalar Balian-Werthamer d(p) = p_hat, total J=0!):
            Compute (1/3) sum_{i,j} p_hat_i * R_{ij}(p, p') * p'_hat_j where
            R_{ij}(p, p') = (1/2) Tr[ sigma_i Lambda(p, p') sigma_j Lambda^dag(p, p') ]!
            ACTUALLY, evaluate analytically using Lambda = a a' + b b' (p_hat.p'_hat) + i b b' (p_hat x p'_hat).sigma?
            WAIT! Check the sign of Lambda in our basis!
            In our basis: u_up = [a, 0, i b pz_hat, b (i px_hat - py_hat)], so:
            Lambda(p, p') = a a' I + b b' (p_hat . sigma)(p'_hat . sigma)
            WAIT: check! (p_hat . sigma)(p'_hat . sigma) = (p_hat . p'_hat) I + i (p_hat x p'_hat) . sigma!
            So Lambda(p, p') = (a a' + b b' x) I + i b b' n . sigma, where n = p_hat x p'_hat, |n|^2 = 1 - x^2!
            Let's check A1g: |a a' + b b' x|^2 + b^2 b'^2 (1 - x^2) = a^2 a'^2 + b^2 b'^2 + 2 a a' b b' x
              = (1/2)[1 + (M^2 + p p' x)/(E E')]! EXACT!
            Now compute p_hat . [Lambda (p'_hat . sigma) Lambda^dag] !
            Use (p'_hat . sigma)(p'_hat . sigma) = I!
            Lambda (p'_hat . sigma) Lambda^dag
              = [a a' + b b' (p_hat.sigma)(p'_hat.sigma)] (p'_hat.sigma) [a a' + b b' (p'_hat.sigma)(p_hat.sigma)]
              = [a a' (p'_hat.sigma) + b b' (p_hat.sigma)] [a a' + b b' (p'_hat.sigma)(p_hat.sigma)]
              = (a^2 a'^2) (p'_hat.sigma) + (b^2 b'^2) (p_hat.sigma) + a a' b b' [ p'_hat(p'_hat.p_hat) ... wait:
                (p'_hat.sigma)(p'_hat.sigma)(p_hat.sigma) = (p_hat.sigma)!
                (p_hat.sigma)(p'_hat.sigma)(p_hat.sigma) = 2(p_hat.p'_hat)(p_hat.sigma) - (p'_hat.sigma)! ]
            So Lambda (p'_hat . sigma) Lambda^dag
              = (a^2 a'^2 - a a' b b') (p'_hat.sigma) + (b^2 b'^2 + a a' b b' + 2 a a' b b' x? No, check!):
              Term1: a^2 a'^2 (p'_hat.sigma)
              Term2: a a' b b' (p'_hat.sigma)(p'_hat.sigma)(p_hat.sigma) = a a' b b' (p_hat.sigma)
              Term3: a a' b b' (p_hat.sigma)
              Term4: b^2 b'^2 (p_hat.sigma)(p'_hat.sigma)(p_hat.sigma) = b^2 b'^2 [ 2 x (p_hat.sigma) - (p'_hat.sigma) ]!
            WAIT: SUM = (a^2 a'^2 - b^2 b'^2) (p'_hat.sigma) + 2 b b' (a a' + b b' x) (p_hat.sigma)!
            Now dot with p_hat!
            F_{A1u}(p, p', x) = (a^2 a'^2 - b^2 b'^2) x + 2 b b' (a a' + b b' x)
                              = 2 a a' b b' + (a^2 a'^2 + b^2 b'^2) x!
            Wait: check at M = 0 (a = a' = b = b' = 1/sqrt(2)):
            F_{A1u} = 1/2 + (1/2) x = (1 + x)/2 = F_{A1g}!!
            WHOA!! THAT'S THE FAMOUS FU-BERG / BRYDON CHIRAL DEGENERACY AT M = 0:
              F_{A1u}(M=0) == F_{A1g}(M=0) = (1 + x) / 2 FOR ALL q!!
            Check at M -> inf (b -> 0, a -> 1):
            F_{A1u} -> x (pure p-wave!), F_{A1g} -> 1 (pure s-wave!)!
            (Note: we will ALSO verify F_{A1u}, F_{A2u}, F_{Eu} numerically directly from overlap_matrix_vec!!)
        """
        E = np.sqrt(self.M**2 + p**2)
        Ep = np.sqrt(self.M**2 + pp**2)
        a = np.sqrt(0.5 * (1.0 + self.M / E))
        ap = np.sqrt(0.5 * (1.0 + self.M / Ep))
        b = np.sqrt(0.5 * (1.0 - self.M / E))
        bp = np.sqrt(0.5 * (1.0 - self.M / Ep))

        if channel == "A1g":
            return a**2 * ap**2 + b**2 * bp**2 + 2.0 * a * ap * b * bp * x
        elif channel == "A1u":
            # Exact for isotropic d(k) = p_hat!
            return 2.0 * a * ap * b * bp + (a**2 * ap**2 + b**2 * bp**2) * x
        elif channel in ("A2u", "Eu"):
            # Exact SO(3)-averaged form factor for Fu-Berg Delta_3 (A2u: d=(-py,px,0))
            # and Delta_4x,4y (Eu: d=(pz,0,px), (0,pz,py)) — both satisfy d . q_hat = 0!
            # Derived from Lambda = (a*ap + b*bp*x) I + i*b*bp*(q_hat x q'_hat).sigma:
            #   F_A2u = F_Eu4 = (a^2 ap^2 + b^2 bp^2)*x + a*ap*b*bp*(1 + x^2)
            # Check M=0 (a=b=1/sqrt(2)): (1+x)^2 / 4!  Check x=1: (a*ap+b*bp)^2 = 1 (at p=pp)!
            # Check x=-1: -(a*ap-b*bp)^2 = -M^2/(E*Ep)!  Check <F> = (4/3)*a*ap*b*bp = pp'/(3*E*Ep)!
            return (a**2 * ap**2 + b**2 * bp**2) * x + a * ap * b * bp * (1.0 + x**2)
        elif channel == "Eu_nem":
            # d = (0, 0, p_hat_x) — note: mixes with (p_hat_z, 0, 0)! For single component d = (0,0,p_hat_x):
            # exact spherical average of (d.p)(d'.p) / <|d|^2>:
            # <p_x p_z * p'_x p_z> / <p_x^2> = 3 * <(p_x p'_x) p_z^2> = 3 * [x * (1/15) ...]
            # Let's compute exact SO(3) tensor <(p_x p_z)(p'_x p_z)> for fixed p.p' = x:
            # By SO(3), <p_a p_b p'_c p_d> = A delta_ab delta_cd + B (delta_ac delta_bd + delta_ad delta_bc).
            # Contractions: p.p'=x => trace over (a,b) gives <p'_c p_d> = delta_cd/3 => 3A+2B=1/3;
            # contract (a,c) gives x <p_b p_d> = (x/3) delta_bd => A+4B=x/3. Wait no: trace(a,c) = x^2? No, p_a p'_a = x, so <p_a p_b p'_a p_d> = x <p_b p_d> = (x/3) delta_bd.
            # Actually p_hat . p'_hat = x => A+4B = x/3 and let's just check at x=1: <p_x^2 p_z^2> = 1/15 => A+2B = 1/15;
            # wait: for (p_x p_z)(p'_x p_z) take a=c=x, b=d=z: result = B = (x - ...):
            # Solve: 3A + 2B = 1/3, A + 4B = x/3 => 10 B = x - 1/3? No, A = (1/3 - 2B)/3... wait at x=1, <p_x^2 p_z^2> = 1/15, <p_x^2 p_x^2> = 1/5 => A+2B = 1/15, 3A+6B = 1/5! Wait: A+4B = 1/3 gives 3A+12B = 1 => 6B = 4/5? No, <p_a p_b p_c p_d> = (1/15)(d_ab d_cd + d_ac d_bd + d_ad d_bc) -> A=B=1/15!
            # At general x, p' = x p + sqrt(1-x^2) n (n random unit perp to p).
            # Then <p_x p_z (x p_x + s n_x) p_z> = x <p_x^2 p_z^2> = x / 15!!
            # Wait: divide by <|d|^2> = <p_x^2> = 1/3 => (x / 15) / (1/3) = x / 5!
            # So check exact: 3 * x / 15 = x / 5! Wait: also need <d . p'_hat> term!
            # R_{ij} = (a^2 a'^2 - b^2 b'^2) delta_ij + 2 a a' b b' p_i p_j + 2 b^2 b'^2 x p_i p_j!
            # WAIT: check the cross term b b' (a a' + b b' x) in Lambda (d'.sigma) Lambda^dag:
            # Exact: (a a' + b b' p.p')(d'.p) p_i? Let's just use:
            # d_i [Lambda (d'.sigma) Lambda^dag]_i = (a^2 a'^2 - b^2 b'^2)(d.d') + 2 a a' b b' (d.p)(d'.p) + 2 b^2 b'^2 x (d.p)(d'.p)
            # No wait: for general d', compute (p.s)(p'.s)(d'.s)(p'.s)(p.s) = (p.s)(2(p'.d')-(d'.s))(p.s) = 2(p'.d') - (2(p.d')p - d')!
            # Let's NOT do algebra in a comment — compute EXACT numerical check directly from overlap_matrix_vec!
            return (a**2 * ap**2 - b**2 * bp**2) * x + (2.0 * a * ap * b * bp + 2.0 * b**2 * bp**2 * x) * (x / 5.0)
        else:
            raise ValueError(f"Unknown channel {channel}")

    def solve(
        self,
        T_eV: float,
        channel: str = "A1g",
        E_cut_EF: float = 15.0,
        w_cut_EF: float = 15.0,
        M_disc: int = 16,
        n_log: int = 36,
        n_xi: int = 16,
        n_ang: int = 24,
        include_Z: bool = True,
        include_chi: bool = False,
        max_sc_iter: int = 16,
        sc_tol: float = 1e-5,
        extra_phonon_lam: float = 0.0,
        extra_phonon_wD: float = 0.015,
        return_details: bool = False,
    ):
        """Solve off-shell linearized Eliashberg equation in rescaled isotropic coordinates."""
        ws, wts_w, n_disc = build_matsubara_grid(T_eV, w_cut_EF * self.EF, M_disc=M_disc, n_log=n_log)
        xis, wts_xi = build_xi_grid(self.EF, E_cut_EF * self.EF, n_lo=n_xi, n_hi=n_xi, T_eV=T_eV)
        Es = self.mu + xis
        ps = np.sqrt(np.maximum(0.0, Es**2 - self.M**2))
        dos_r = (Es * ps) / (self.mu * self.pF)  # N(xi) / N(0)
        m_xi = wts_xi * dos_r
        v_ps = np.maximum(ps / Es, 1e-12)
        dp_cell = wts_xi / v_ps

        Nw, Nk = len(ws), len(xis)
        iu, ju = np.triu_indices(Nk)
        pi_, pj_ = ps[iu], ps[ju]
        q_max = pi_ + pj_
        q_min = np.abs(pi_ - pj_)
        is_diag = iu == ju
        q_min_eff = np.where(is_diag, np.maximum(dp_cell[iu] / (2.0 * np.e), 1e-10 * self.pF),
                             np.maximum(q_min, 1e-10 * self.pF))

        gx, wx = np.polynomial.legendre.leggauss(n_ang)
        lq_lo = np.log(q_min_eff)[:, None]
        lq_hi = np.log(np.maximum(q_max, q_min_eff * 1.0001))[:, None]
        lq = 0.5 * (lq_hi - lq_lo) * gx[None, :] + 0.5 * (lq_hi + lq_lo)
        q_pair = np.exp(lq)  # (Npair, n_ang)
        denom_pp = np.maximum(2.0 * pi_ * pj_, 1e-30)[:, None]
        wt_q = (q_pair * q_pair) * (0.5 * (lq_hi - lq_lo) * wx[None, :]) / denom_pp
        # Cosine of angle between p and p': x = (p^2 + p'^2 - q^2) / (2 p p')
        x_pair = np.clip((pi_[:, None]**2 + pj_[:, None]**2 - q_pair**2) / denom_pp, -1.0, 1.0)
        # Note: for k=0 or k'=0 (band edge), x doesn't matter for A1g and odd-parity vanishes via p/E -> 0!
        zero_p = (pi_ < 1e-10) | (pj_ < 1e-10)
        x_pair = np.where(zero_p[:, None], 0.0, x_pair)

        F_0 = self._channel_form_factor(pi_[:, None], pj_[:, None], x_pair, "A1g")
        F_c = self._channel_form_factor(pi_[:, None], pj_[:, None], x_pair, channel)

        nu_grid = build_nu_grid(1e-5 * self.EF, 2.0 * ws[-1], n_nu=48)
        u_grid = np.log1p(nu_grid / (1e-4 * self.EF))
        W0_nu = np.empty((len(nu_grid), len(iu)), dtype=float)
        Wc_nu = np.empty((len(nu_grid), len(iu)), dtype=float)
        for m, nu_val in enumerate(nu_grid):
            Wd = self.W_dim(q_pair, nu_val)
            # Per-spin DOS factor: Eliashberg uses N_sigma(0) = 0.5 * N_tot(0) (while RPA eps uses N_tot)!
            W0_nu[m] = 0.5 * np.sum(Wd * F_0 * wt_q, axis=1)
            Wc_nu[m] = 0.5 * np.sum(Wd * F_c * wt_q, axis=1)

        def interp_pair(arr_nu, nu_flat):
            u = np.log1p(nu_flat / (1e-4 * self.EF))
            idx = np.clip(np.searchsorted(u_grid, u) - 1, 0, len(u_grid) - 2)
            t = (u - u_grid[idx]) / (u_grid[idx + 1] - u_grid[idx])
            return arr_nu[idx] * (1.0 - t[:, None]) + arr_nu[idx + 1] * t[:, None]

        nu_p_mat = np.abs(ws[:, None] + ws[None, :])
        nu_m_mat = np.abs(ws[:, None] - ws[None, :])
        pair_idx = np.empty((Nk, Nk), dtype=int)
        pair_idx[iu, ju] = np.arange(len(iu))
        pair_idx[ju, iu] = np.arange(len(iu))

        Z = np.ones((Nw, Nk), dtype=float)
        chi = np.zeros((Nw, Nk), dtype=float)
        ikF = int(np.argmin(np.abs(xis)))
        if include_Z or include_chi:
            for it in range(max_sc_iter):
                denom = (Z * ws[:, None]) ** 2 + (xis[None, :] + chi) ** 2
                inv_D = 1.0 / denom
                fac_Z = (wts_w[:, None] * m_xi[None, :]) * (Z * ws[:, None]) * inv_D
                fac_chi = (wts_w[:, None] * m_xi[None, :]) * (xis[None, :] + chi) * inv_D
                Z_new = np.ones_like(Z)
                chi_new = np.zeros_like(chi)
                for n in range(Nw):
                    Wp = interp_pair(W0_nu, nu_p_mat[n])
                    Wm = interp_pair(W0_nu, nu_m_mat[n])
                    if include_Z:
                        Wd_Z = (Wp - Wm)[:, pair_idx]
                        Z_new[n] = 1.0 + np.einsum("mij,mj->i", Wd_Z, fac_Z) / ws[n]
                    if include_chi:
                        Ws_chi = (Wp + Wm)[:, pair_idx]
                        chi_new[n] = np.einsum("mij,mj->i", Ws_chi, fac_chi)
                if extra_phonon_lam > 0.0:
                    wD2 = extra_phonon_wD**2
                    # Attractive phonon adds +lam_ph * wD^2 / (wD^2 + nu^2) to Z!
                    # Sum over BOTH n' AND xi_j (fac_Z has shape (Nw, Nk))!
                    for n in range(Nw):
                        lp = extra_phonon_lam * wD2 / (wD2 + nu_p_mat[n]**2)
                        lm = extra_phonon_lam * wD2 / (wD2 + nu_m_mat[n]**2)
                        Z_new[n] += np.sum((lm - lp) * np.sum(fac_Z, axis=1)) / ws[n]
                if include_chi:
                    chi_new -= chi_new[0, ikF]
                err = max(
                    np.max(np.abs(Z_new - Z)) / max(np.max(np.abs(Z_new)), 1e-12),
                    np.max(np.abs(chi_new - chi)) / max(self.EF, 1e-12) if include_chi else 0.0,
                )
                Z = 0.5 * Z + 0.5 * Z_new if it > 0 else Z_new
                chi = 0.5 * chi + 0.5 * chi_new if it > 0 else chi_new
                if err < sc_tol:
                    break

        denom = (Z * ws[:, None]) ** 2 + (xis[None, :] + chi) ** 2
        s_wt = np.sqrt((wts_w[:, None] * m_xi[None, :]) / denom)
        Ntot = Nw * Nk
        M_mat = np.empty((Ntot, Ntot), dtype=float)
        for n in range(Nw):
            Wsum = (interp_pair(Wc_nu, nu_p_mat[n]) + interp_pair(Wc_nu, nu_m_mat[n]))[:, pair_idx]
            if extra_phonon_lam > 0.0:
                wD2 = extra_phonon_wD**2
                # Attractive phonon kernel enters with MINUS sign in W (i.e. PLUS sign in -W)!
                # For s-wave A1g (and optional odd-parity test with scalar phonon), scale by form factor weight!
                ph_ff = 1.0 if channel == "A1g" else 0.0
                if ph_ff > 0.0:
                    Vph = -extra_phonon_lam * (wD2 / (wD2 + nu_p_mat[n]**2) + wD2 / (wD2 + nu_m_mat[n]**2))
                    Wsum = Wsum + Vph[:, None, None] * ph_ff
            block = -s_wt[n, None, :, None] * Wsum * s_wt[:, None, :]
            M_mat[n * Nk:(n + 1) * Nk, :] = np.transpose(block, (1, 0, 2)).reshape(Nk, Ntot)

        sym_err = np.max(np.abs(M_mat - M_mat.T)) / max(np.max(np.abs(M_mat)), 1e-12)
        assert sym_err < 1e-12, f"Matrix asymmetry {sym_err}"
        if return_details:
            evals, evecs = linalg.eigh(M_mat)
            v = evecs[:, -1].reshape(Nw, Nk)
            delta = (v / s_wt) / Z
            if delta[0, ikF] < 0:
                delta = -delta
            delta /= max(abs(delta[0, ikF]), 1e-30)
            # Compute static Z and mass renormalization m*/m = Z(kF, w0) / (1 + dchi/dxi|_{kF})
            m_renorm = float(Z[0, ikF])
            if include_chi and ikF > 0 and ikF < Nk - 1:
                dchi_dxi = (chi[0, ikF + 1] - chi[0, ikF - 1]) / (xis[ikF + 1] - xis[ikF - 1])
                m_renorm = float(Z[0, ikF] / (1.0 + dchi_dxi))
            return float(evals[-1]), {
                "Z_kF0": float(Z[0, ikF]), "m_renorm": m_renorm, "lam_min": float(evals[0]),
                "ws": ws, "xis": xis, "Z": Z, "chi": chi, "delta": delta, "Ntot": Ntot,
                "EF_eV": self.EF, "N0": self.N0, "ikF": ikF,
                "W_kF_0": float(Wc_nu[0, pair_idx[ikF, ikF]]),
                "W_kF_inf": float(Wc_nu[-1, pair_idx[ikF, ikF]]),
            }
        evals = linalg.eigvalsh(M_mat)
        return float(evals[-1]), {"Z_kF0": float(Z[0, ikF]), "lam_min": float(evals[0]), "Ntot": Ntot}


if __name__ == "__main__":
    print("=== 1. Exact BCS Limit Check ===")
    lam0 = 0.25
    wD = 0.02
    Tc_bcs = 1.1339 * wD * np.exp(-(1.0 + lam0) / lam0)
    ws, wts, _ = build_matsubara_grid(Tc_bcs, 50 * wD, M_disc=32, n_log=64)
    def ph_mu(nu):
        return -lam0 * (wD**2 / (wD**2 + nu**2))
    lam_val, Z = solve_fs_eliashberg(ws, wts, ph_mu, include_Z=True)
    # Note: smooth Lorentzian gives slightly different prefactor than sharp step Theta(wD - |w|)!
    # Check sharp step too:
    def ph_step(nu):
        # For sharp cutoff in w_n, w_n': use w_cut = wD in build_matsubara_grid!
        return -lam0 * np.ones_like(nu)
    ws_s, wts_s, _ = build_matsubara_grid(Tc_bcs, wD, M_disc=32, n_log=64)
    lam_step, Z_step = solve_fs_eliashberg(ws_s, wts_s, lambda nu: -lam0 * np.ones_like(nu), include_Z=False)
    # With include_Z=False, Tc = 1.1339 * wD * exp(-1/lam0)
    Tc_noZ = 1.1339 * wD * np.exp(-1.0 / lam0)
    ws_s2, wts_s2, _ = build_matsubara_grid(Tc_noZ, wD, M_disc=32, n_log=64)
    lam_noZ, _ = solve_fs_eliashberg(ws_s2, wts_s2, lambda nu: -lam0 * np.ones_like(nu), include_Z=False)
    print(f"  Sharp BCS (no Z) at T_c={Tc_noZ*1e3:.4f} meV: lambda = {lam_noZ:.6f} (exact 1.000000)")
    print(f"  Lorentzian Eliashberg (with Z={Z[0]:.3f}) at T_c_BCS={Tc_bcs*1e3:.4f} meV: lambda = {lam_val:.4f}")
    # Also verify exact uniform vs hybrid quadrature at T = 3.8 K for Bi2Se3!
    T38 = 3.8 * dr.KB_EV
    ws_u, wts_u, _ = build_uniform_matsubara(T38, 0.2)
    ws_h, wts_h, nd = build_matsubara_grid(T38, 0.2, M_disc=16, n_log=40)
    lam_u, _ = solve_fs_eliashberg(ws_u, wts_u, ph_mu, include_Z=True)
    lam_h, _ = solve_fs_eliashberg(ws_h, wts_h, ph_mu, include_Z=True)
    print(f"  Quadrature check at T=3.8K: uniform({len(ws_u)})={lam_u:.7f}, hybrid({len(ws_h)}, nd={nd})={lam_h:.7f}, diff={abs(lam_u-lam_h):.2e}")

    print("\n=== 2. Fu-Berg 4-Band Pairing Projection Check ===")
    res_fb = fu_berg_projections(0.15, 3.33, 2.26)
    for kname, vecs in res_fb.items():
        v3 = vecs[3]  # k = [0.06, 0.08, 0.05]
        print(f"  {kname:7s} at k=(0.06,0.08,0.05): psi={v3[0].real:+.3f}{v3[0].imag:+.3f}i, d=({v3[1].real:+.3f}{v3[1].imag:+.3f}i, {v3[2].real:+.3f}{v3[2].imag:+.3f}i, {v3[3].real:+.3f}{v3[3].imag:+.3f}i)")

    print("\n=== 3. Per-Spin DOS & Renormalization Self-Tests (Al mu_RPA, G0W0 Z vs Hedin, Dirac Z_ph) ===")
    # Al (rs=2.07) textbook per-spin static mu_RPA = N_sigma(0) <W(q,0)>_FS
    mu_fn_al, _ = ueg_mu_bar_fn(1.0, 1.0, rs_override=2.07, eps_inf=1.0, n_q=128)
    print(f"  Al (rs=2.07) per-spin static mu_RPA = {float(mu_fn_al(0.0)):.5f} (exact ~0.2495)")
    # G0W0 Z(kF, 0) for 3D UEG (max_sc_iter=1, cut=15 EF)
    for rs in [1.0, 2.0, 3.0, 4.0, 5.0]:
        EF = dr.HBAR2_2ME * ((9*np.pi/4)**(1/3) / (rs * 2*dr.HBAR2_2ME/dr.E2_4PIEPS0))**2
        l_g0, i_g0 = solve_offshell_eliashberg_ueg(1e-3 * EF, rs, include_Z=True, include_chi=False,
                                                   E_cut_EF=15.0, w_cut_EF=15.0, M_disc=12, n_log=32, n_xi=12, n_ang=20, max_sc_iter=1)
        l_sc, i_sc = solve_offshell_eliashberg_ueg(1e-3 * EF, rs, include_Z=True, include_chi=False,
                                                   E_cut_EF=15.0, w_cut_EF=15.0, M_disc=12, n_log=32, n_xi=12, n_ang=20)
        print(f"  rs={rs:.1f} (EF={EF:.2f} eV, wp/EF={i_sc['wp_eV']/EF:.2f}): G0W0 Z={i_g0['Z_kF0']:.4f}, sc Z={i_sc['Z_kF0']:.4f}, lam={l_sc:+.4f}, lam_min={i_sc['lam_min']:+.4f}")
    # Pure-phonon Z_ph check in DiracEliashbergSolver (W_dim=0, lam_ph=0.5, wD=15 meV, T=3.8 K)
    sol_zph = DiracEliashbergSolver(1.4e20, mode="static_inf", dset=dr.make_dielec_const(1e12, "zero"))
    l_zph, i_zph = sol_zph.solve(T38, "A1g", E_cut_EF=1.0, w_cut_EF=1.0, M_disc=16, n_log=32, n_xi=14, n_ang=20,
                                 include_Z=True, extra_phonon_lam=0.5, extra_phonon_wD=0.015, return_details=True)
    ws_z, wts_z, _ = build_matsubara_grid(T38, 1.0 * sol_zph.EF, M_disc=16, n_log=32)
    l_fs_z, Z_fs_z = solve_fs_eliashberg(ws_z, wts_z, lambda nu: -0.5 * (0.015**2 / (0.015**2 + nu**2)), include_Z=True)
    print(f"  Dirac Z_ph check (lam_ph=0.5, W=0): DirEl Z={i_zph['Z_kF0']:.5f}, lam={l_zph:.4f} vs FS Z={Z_fs_z[0]:.5f}, lam={l_fs_z:.4f}")
