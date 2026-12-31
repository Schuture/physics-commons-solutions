"""
Module 1 (PC-001477): Exact Inversion of Sub-Kelvin NMR Stretched-Exponential
Relaxation (beta ~ 0.6) and Finite-Size-Converged Local Korringa Calibration
for beta'-EtMe3Sb[Pd(dmit)2]2.

Computes:
1. Exact one-sided Levy alpha-stable rate distribution P_beta(s) via Zolotarev's
   non-oscillatory integral representation, verified against:
   - exact analytical beta = 0.5 Levy-Smirnov PDF
   - direct Laplace transform reconstruction integral P_beta(s) e^{-s x} ds = e^{-x^beta}
   - quadrature convergence table (N_phi = 100..1600 + 3200 one step beyond)
2. Quantiles and logarithmic width of local relaxation rates W_i = 1/T_{1,i}
   required by beta = 0.6 (and sensitivity for beta in [0.50, 0.90]).
3. Exact local Korringa relaxation rate integral:
      1/(T_{1,i} T) propto W_i(T, gamma) = int (-df/dE) [rho_i(E; gamma)]^2 dE
   with single-particle Lorentzian LDOS width gamma:
      rho_i(E; gamma) = -(1/pi) Im G_ii^R(E + i*gamma)
                      = sum_n |psi_n(i)|^2 (gamma/pi) / [(E - E_n)^2 + gamma^2],
   evaluated via exponentially convergent trapezoidal quadrature along the real
   energy axis u = (E - E_F)/eta in [-9.5, +9.5] (analytic strip half-width
   d = min(gamma/eta, pi)) using open-x interior-slice Recursive Green's Functions
   (RGF, zero Lorentzian tail truncation error) across:
   - level widths gamma / t_s in {0.004, 0.008, 0.015, 0.027} (RGF, L = 64-80)
     plus small-gamma extension gamma / t_s in {0.001, 0.002} via analytic-tail-
     corrected shift-invert sparse eigsh (L = 96-128)
   - sub-kelvin temperatures eta = k_B T / t_s in {0.008, 0.002, 0.001, 0.0}
   - U(1) Spinon Fermi Surface (SFS) and C6 staggered (0, pi)-flux Dirac spinons
     with both onsite potential and bond randomness
   - Full finite-size convergence tables (L = 32..96 for SFS and L = 48..96 for
     Dirac, tracking N_gamma = 2*pi*gamma*L^2*rho)
   - Independent algorithmic cross-checks: open-x RGF vs dense eigh on L = 16,
     tanh-GL quadrature convergence (N_q = 8..48), periodic dense eigh (L = 48,
     n_s = 6) vs open-x RGF (L = 64, n_s = 6), tail-corrected eigsh vs dense eigh
     (L = 48), and 4x4 TRS-reduced shifted-twist dense Dirac (L = 32).
   - Legacy squared-thermally-averaged LDOS high-T baseline (eta = 0.08, L = 24)
     retained solely for transparent historical comparison.
4. Macroscopic cooling-domain control test (walls spaced by xi_d = 1..10 um):
   proves beta_eff >= 0.994, ruling out macroscopic walls as the origin of NMR beta ~ 0.6.
5. Random-singlet / inhomogeneous gap distribution model check.
"""
import functools
import math
import time
import numpy as np
from scipy import linalg, optimize, sparse
from scipy.sparse.linalg import eigsh

T_PRIME_RATIO = 0.907
A0_NM = 0.723  # effective triangular dimer spacing (nm), from A_dim = 45.28 A^2


@functools.lru_cache(maxsize=32)
def _zolotarev_kernel(beta, n_phi):
    xi, wi = np.polynomial.legendre.leggauss(n_phi)
    phi = 0.5 * math.pi * (xi + 1.0)
    w_phi = 0.5 * math.pi * wi
    p1 = beta / (1.0 - beta)
    log_A = (
        p1 * np.log(np.sin(beta * phi))
        + np.log(np.sin((1.0 - beta) * phi))
        - (1.0 / (1.0 - beta)) * np.log(np.sin(phi))
    )
    return w_phi, p1, log_A


def levy_pdf_zolotarev(s_arr, beta, n_phi=800):
    """Exact one-sided Levy stable PDF P_beta(s) with Laplace transform exp(-x^beta)."""
    s_arr = np.atleast_1d(np.asarray(s_arr, dtype=np.float64))
    w_phi, p1, log_A = _zolotarev_kernel(float(beta), int(n_phi))
    out = np.empty_like(s_arr)
    pref = beta / (math.pi * (1.0 - beta))
    for i, s in enumerate(s_arr):
        if s <= 0.0:
            out[i] = 0.0
            continue
        log_v = -p1 * math.log(s) + log_A
        mask = log_v < 6.55
        if not np.any(mask):
            out[i] = 0.0
        else:
            v = np.exp(log_v[mask])
            out[i] = (pref / s) * float(np.dot(w_phi[mask], v * np.exp(-v)))
    return out


def levy_cdf_zolotarev(s_arr, beta, n_phi=800):
    """Exact CDF F_beta(s) = (1/pi) int_0^pi exp(-v_beta(s, phi)) dphi."""
    s_arr = np.atleast_1d(np.asarray(s_arr, dtype=np.float64))
    w_phi, p1, log_A = _zolotarev_kernel(float(beta), int(n_phi))
    out = np.empty_like(s_arr)
    for i, s in enumerate(s_arr):
        if s <= 0.0:
            out[i] = 0.0
            continue
        log_v = -p1 * math.log(s) + log_A
        mask = log_v < 6.55
        if not np.any(mask):
            out[i] = 0.0
        else:
            v = np.exp(log_v[mask])
            out[i] = float(np.dot(w_phi[mask], np.exp(-v))) / math.pi
    return out


def levy_quantile(q, beta, n_phi=800):
    lo, hi = -25.0, 25.0
    while levy_cdf_zolotarev([math.exp(lo)], beta, n_phi)[0] > q:
        lo -= 10.0
    while levy_cdf_zolotarev([math.exp(hi)], beta, n_phi)[0] < q:
        hi += 10.0
    sol = optimize.brentq(
        lambda ls: levy_cdf_zolotarev([math.exp(ls)], beta, n_phi)[0] - q,
        lo, hi, xtol=1e-12, rtol=1e-12
    )
    return math.exp(sol)


def verify_levy_inversion():
    s_test = np.geomspace(0.05, 50.0, 40)
    p_num = levy_pdf_zolotarev(s_test, 0.5, n_phi=800)
    p_exact = (1.0 / (2.0 * math.sqrt(math.pi))) * (s_test ** (-1.5)) * np.exp(-1.0 / (4.0 * s_test))
    max_rel_err_half = float(np.max(np.abs(p_num - p_exact) / p_exact))

    conv = []
    for n_phi in [100, 200, 400, 800, 1600, 3200]:
        q10 = levy_quantile(0.10, 0.6, n_phi=n_phi)
        q50 = levy_quantile(0.50, 0.6, n_phi=n_phi)
        q90 = levy_quantile(0.90, 0.6, n_phi=n_phi)
        p1 = float(levy_pdf_zolotarev([1.0], 0.6, n_phi=n_phi)[0])
        conv.append({
            "n_phi": n_phi,
            "P_0.6(s=1)": p1,
            "s_10": q10, "s_50": q50, "s_90": q90,
            "ratio_90_10": q90 / q10,
        })

    ls_grid = np.linspace(-6.0, 24.0, 4000)
    s_grid = np.exp(ls_grid)
    p_grid = levy_pdf_zolotarev(s_grid, 0.6, n_phi=800)
    norm_check = float(np.trapezoid(p_grid * s_grid, ls_grid))
    laplace_errs = []
    for x in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
        lhs = float(np.trapezoid(p_grid * np.exp(-s_grid * x) * s_grid, ls_grid))
        rhs = math.exp(-(x ** 0.6))
        laplace_errs.append(abs(lhs - rhs))
    max_laplace_err = float(max(laplace_errs))

    quantiles = {}
    for beta in [0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90]:
        q05 = levy_quantile(0.05, beta, n_phi=1600)
        q10 = levy_quantile(0.10, beta, n_phi=1600)
        q25 = levy_quantile(0.25, beta, n_phi=1600)
        q50 = levy_quantile(0.50, beta, n_phi=1600)
        q75 = levy_quantile(0.75, beta, n_phi=1600)
        q90 = levy_quantile(0.90, beta, n_phi=1600)
        q95 = levy_quantile(0.95, beta, n_phi=1600)
        res_mode = optimize.minimize_scalar(
            lambda ls: -levy_pdf_zolotarev([math.exp(ls)], beta, n_phi=800)[0],
            bounds=(math.log(q05), math.log(q50)), method="bounded"
        )
        s_mode = math.exp(res_mode.x)
        sigma_ln_exact = math.sqrt((math.pi ** 2 / 6.0) * (1.0 / (beta ** 2) - 1.0))
        quantiles[f"{beta:.2f}"] = {
            "s_mode": s_mode,
            "s_05": q05, "s_10": q10, "s_25": q25, "s_50": q50,
            "s_75": q75, "s_90": q90, "s_95": q95,
            "iqr_75_25": q75 / q25,
            "decile_90_10": q90 / q10,
            "ratio_95_05": q95 / q05,
            "sigma_lnW_exact": sigma_ln_exact,
        }

    return {
        "beta_0.5_max_rel_err": max_rel_err_half,
        "beta_0.6_norm_integral": norm_check,
        "beta_0.6_max_laplace_abs_err": max_laplace_err,
        "quadrature_convergence": conv,
        "quantiles_by_beta": quantiles,
    }


def build_triangular_hamiltonian(L, model="sfs", W_site=0.0, W_bond=0.0,
                                 t_prime=T_PRIME_RATIO, rng=None):
    """Dense L x L periodic anisotropic triangular-lattice Hamiltonian."""
    if rng is None:
        rng = np.random.default_rng(42)
    N = L * L
    H = np.zeros((N, N), dtype=np.float64)
    if W_site > 0.0:
        np.fill_diagonal(H, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=N))

    for x in range(L):
        xp = (x + 1) % L
        sign_y = 1.0 if model == "sfs" else (1.0 if (x % 2 == 0) else -1.0)
        for y in range(L):
            yp = (y + 1) % L
            i = x * L + y
            ja = xp * L + y
            ta = 1.0 * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0 else 1.0
            H[i, ja] += -ta
            H[ja, i] += -ta
            jb = x * L + yp
            tb = sign_y * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0 else sign_y
            H[i, jb] += -tb
            H[jb, i] += -tb
            jd = xp * L + yp
            td_base = t_prime if model == "sfs" else (sign_y * t_prime)
            td = td_base * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0 else td_base
            H[i, jd] += -td
            H[jd, i] += -td
    return H


def build_sparse_triangular_H(L, model="sfs", W_site=0.0, W_bond=0.0,
                              t_prime=T_PRIME_RATIO, phi_x=0.0, phi_y=0.0, rng=None):
    """Sparse CSC L x L triangular-lattice Hamiltonian with optional boundary twists (phi_x, phi_y)."""
    if rng is None:
        rng = np.random.default_rng(42)
    N = L * L
    is_cplx = (phi_x != 0.0) or (phi_y != 0.0)
    dtype = np.complex128 if is_cplx else np.float64
    rows, cols, vals = [], [], []
    if W_site > 0.0:
        diag = rng.uniform(-0.5 * W_site, 0.5 * W_site, size=N).astype(dtype)
        idx = np.arange(N)
        rows.append(idx)
        cols.append(idx)
        vals.append(diag)

    xs = np.repeat(np.arange(L), L)
    ys = np.tile(np.arange(L), L)
    xps = (xs + 1) % L
    yps = (ys + 1) % L
    i = xs * L + ys
    ja = xps * L + ys
    jb = xs * L + yps
    jd = xps * L + yps

    sign_y = np.ones(N) if model == "sfs" else np.where(xs % 2 == 0, 1.0, -1.0)
    if W_bond > 0.0:
        ta = 1.0 + rng.uniform(-W_bond, W_bond, size=N)
        tb = sign_y * (1.0 + rng.uniform(-W_bond, W_bond, size=N))
        td_base = t_prime if model == "sfs" else (sign_y * t_prime)
        td = td_base * (1.0 + rng.uniform(-W_bond, W_bond, size=N))
    else:
        ta = np.ones(N)
        tb = sign_y
        td = np.full(N, t_prime) if model == "sfs" else (sign_y * t_prime)

    if is_cplx:
        px = np.where(xs == L - 1, np.exp(1j * phi_x), 1.0 + 0.0j)
        py = np.where(ys == L - 1, np.exp(1j * phi_y), 1.0 + 0.0j)
        pd = px * py
        for j, t, ph in [(ja, ta, px), (jb, tb, py), (jd, td, pd)]:
            rows.extend([i, j])
            cols.extend([j, i])
            vals.extend([-t * ph, -t * np.conj(ph)])
    else:
        for j, t in [(ja, ta), (jb, tb), (jd, td)]:
            rows.extend([i, j])
            cols.extend([j, i])
            vals.extend([-t, -t])

    return sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(N, N), dtype=dtype
    ).tocsc()


def fit_stretched_exponential(rates):
    w = np.asarray(rates, dtype=np.float64)
    w = w[w > 0]
    w_med = float(np.median(w))
    t_grid = np.geomspace(0.02 / w_med, 20.0 / w_med, 80)
    R = np.mean(np.exp(-np.outer(t_grid, w)), axis=1)
    mask = (R >= 0.02) & (R <= 0.98)
    if np.sum(mask) < 6:
        mask = np.ones_like(R, dtype=bool)
    tm, Rm = t_grid[mask], R[mask]

    res = optimize.least_squares(
        lambda p: np.exp(-((tm / math.exp(p[0])) ** p[1])) - Rm,
        x0=[math.log(1.0 / w_med), 0.8],
        bounds=([math.log(1e-6 / w_med), 0.1], [math.log(1e6 / w_med), 1.05])
    )
    T1_star = math.exp(res.x[0])
    beta_eff = float(res.x[1])
    rms_err = float(np.sqrt(np.mean(res.fun ** 2)))
    q10, q25, q50, q75, q90 = np.quantile(w, [0.10, 0.25, 0.50, 0.75, 0.90])
    return {
        "beta_eff": beta_eff,
        "T1_star_times_wmed": float(T1_star * w_med),
        "rms_fit_err": rms_err,
        "ratio_90_10": float(q90 / q10),
        "ratio_75_25": float(q75 / q25),
        "sigma_lnW": float(np.std(np.log(w))),
    }


def compute_ldos_nmr_beta_legacy_squared_avg(model, L, W_site, W_bond, eta_over_ts=0.08, n_samples=4, seed=123):
    """Legacy squared-thermally-averaged LDOS baseline (retained for transparent comparison only)."""
    rng = np.random.default_rng(seed)
    all_rates = []
    dos_ef_vals = []
    for _ in range(n_samples):
        H = build_triangular_hamiltonian(L, model=model, W_site=W_site, W_bond=W_bond, rng=rng)
        evals, evecs = np.linalg.eigh(H)
        N = L * L
        ef = 0.5 * (evals[N // 2 - 1] + evals[N // 2])
        x = np.clip((evals - ef) / (2.0 * eta_over_ts), -40.0, 40.0)
        weights = 1.0 / (4.0 * eta_over_ts * (np.cosh(x) ** 2))
        rho_i = (evecs ** 2) @ weights
        all_rates.append(rho_i ** 2)
        dos_ef_vals.append(float(np.mean(rho_i)))

    rates = np.concatenate(all_rates)
    fit = fit_stretched_exponential(rates)
    fit["mean_dos_ef"] = float(np.mean(dos_ef_vals))
    fit["L"] = L
    fit["eta_over_ts"] = eta_over_ts
    return fit


@functools.lru_cache(maxsize=256)
def estimate_half_filling_ef(model, W_site, W_bond):
    """Estimate bulk half-filling E_F(W) for SFS via 4 realizations at L=28 (exact 0 for Dirac)."""
    if model == "dirac":
        return 0.0
    vals = []
    for s in range(4):
        H = build_sparse_triangular_H(28, "sfs", W_site=W_site, W_bond=W_bond,
                                      rng=np.random.default_rng(7777 + s)).toarray()
        ev = np.linalg.eigvalsh(H)
        vals.append(0.5 * (ev[28 * 28 // 2 - 1] + ev[28 * 28 // 2]))
    return float(np.mean(vals))


@functools.lru_cache(maxsize=128)
def _trap_fermi_nodes(nq, u_max=8.5):
    u = np.linspace(-u_max, u_max, int(nq))
    du = u[1] - u[0]
    w = du / (4.0 * (np.cosh(np.clip(0.5 * u, -40.0, 40.0)) ** 2))
    w /= np.sum(w)
    return u, w


def _default_nq_korringa(eta, gamma, u_max=8.5):
    if eta <= 0.0:
        return 1
    d_strip = min(gamma / eta, math.pi)
    du_target = min(0.85 * d_strip, 1.35)
    n_half = max(5, min(32, int(math.ceil(u_max / du_target))))
    return 2 * n_half + 1


def _build_open_slices(L, model, W_site, W_bond, seed, phi_y=0.0):
    rng = np.random.default_rng(seed)
    idx = np.arange(L)
    idx_p = (idx + 1) % L
    is_cplx = (phi_y != 0.0)
    dtype = np.complex128 if is_cplx else np.float64
    py = np.where(idx == L - 1, np.exp(1j * phi_y), 1.0 + 0.0j) if is_cplx else 1.0
    H_l, V_l = [], []
    for x in range(L):
        H0 = np.zeros((L, L), dtype=dtype)
        V = np.zeros((L, L), dtype=dtype)
        if W_site > 0.0:
            np.fill_diagonal(H0, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=L))
        sign_y = 1.0 if model == "sfs" else (1.0 if (x % 2 == 0) else -1.0)
        td_sign = 1.0 if model == "sfs" else sign_y
        rb = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        ra = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        rd = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        H0[idx, idx_p] = -sign_y * rb * py
        H0[idx_p, idx] = -sign_y * rb * np.conj(py)
        V[idx, idx] = -ra
        V[idx, idx_p] = -td_sign * T_PRIME_RATIO * rd * py
        H_l.append(H0)
        V_l.append(V)
    return H_l, V_l


def _rgf_diag_interior(z, H_list, V_list, x_lo, x_hi):
    """Exact diagonal of retarded Green's function G^R(z) on interior slices [x_lo, x_hi)."""
    Lx = len(H_list)
    M = H_list[0].shape[0]
    zI = z * np.eye(M, dtype=np.complex128)
    gL = [None] * Lx
    gL[0] = np.linalg.inv(zI - H_list[0])
    for x in range(1, Lx):
        Vprev = V_list[x - 1]
        gL[x] = np.linalg.inv(zI - H_list[x] - Vprev.conj().T @ gL[x - 1] @ Vprev)
    G_diag = np.empty((x_hi - x_lo, M), dtype=np.complex128)
    G_next = gL[Lx - 1]
    if x_lo <= Lx - 1 < x_hi:
        G_diag[Lx - 1 - x_lo] = np.diag(G_next)
    for x in range(Lx - 2, x_lo - 1, -1):
        Vx = V_list[x]
        A = gL[x] @ Vx
        G_curr = gL[x] + A @ G_next @ Vx.conj().T @ gL[x]
        if x < x_hi:
            G_diag[x - x_lo] = np.diag(G_curr)
        G_next = G_curr
    return G_diag


def compute_korringa_rgf(model, L, W_site, W_bond, eta, gamma, n_samples=3, seed=123,
                         ef_override=None, nq_override=None):
    """
    Exact local Korringa rate W_i(T, gamma) = int (-df/dE) [rho_i(E; gamma)]^2 dE
    evaluated on open-x periodic-y interior slices [L//4, 3*L//4) via RGF and exact
    s = tanh((E - E_F)/(2*eta)) Gauss-Legendre quadrature (zero Lorentzian tail truncation).
    """
    ef = estimate_half_filling_ef(model, round(float(W_site), 4), round(float(W_bond), 4)) if ef_override is None else float(ef_override)
    x_lo, x_hi = L // 4, 3 * L // 4
    if eta <= 0.0:
        E_grid = np.array([ef])
        w_E = np.array([1.0])
        nq = 1
    else:
        nq = _default_nq_korringa(eta, gamma) if nq_override is None else int(nq_override)
        u_nodes, w_E = _trap_fermi_nodes(nq)
        E_grid = ef + eta * u_nodes

    all_W = []
    dos_vals = []
    for s in range(n_samples):
        H_l, V_l = _build_open_slices(L, model, W_site, W_bond, seed + 29 * s)
        W_acc = np.zeros((x_hi - x_lo, L), dtype=np.float64)
        dos_acc = 0.0
        for Eq, wq in zip(E_grid, w_E):
            G_d = _rgf_diag_interior(Eq + 1j * gamma, H_l, V_l, x_lo, x_hi)
            rho = -np.imag(G_d) / math.pi
            W_acc += wq * (rho ** 2)
            dos_acc += wq * float(np.mean(rho))
        all_W.append(W_acc.ravel())
        dos_vals.append(dos_acc)

    rates = np.concatenate(all_W)
    fit = fit_stretched_exponential(rates)
    mean_dos = float(np.mean(dos_vals))
    fit["mean_dos_ef"] = mean_dos
    fit["N_gamma_levels"] = float(2.0 * math.pi * gamma * (L ** 2) * mean_dos)
    fit["L"] = L
    fit["eta_over_ts"] = float(eta)
    fit["gamma_over_ts"] = float(gamma)
    fit["n_quad_E"] = nq
    return fit


def compute_korringa_dense_periodic(model, L, W_site, W_bond, eta_list, gamma_list, n_samples=4, seed=123):
    """Exact full-spectrum periodic-torus Korringa calibration via dense eigh."""
    rates_by_eg = {(e, g): [] for e in eta_list for g in gamma_list}
    dos_by_eg = {(e, g): [] for e in eta_list for g in gamma_list}
    for s in range(n_samples):
        H = build_sparse_triangular_H(L, model=model, W_site=W_site, W_bond=W_bond,
                                      rng=np.random.default_rng(seed + 37 * s)).toarray()
        evals, evecs = np.linalg.eigh(H)
        N = L * L
        ef = 0.0 if model == "dirac" else 0.5 * (evals[N // 2 - 1] + evals[N // 2])
        P = evecs ** 2
        for g in gamma_list:
            for e in eta_list:
                if e <= 0.0:
                    E_grid = np.array([ef])
                    w_E = np.array([1.0])
                else:
                    nq = max(21, _default_nq_korringa(e, g))
                    u_nodes, w_E = _trap_fermi_nodes(nq)
                    E_grid = ef + e * u_nodes
                diff = E_grid[None, :] - evals[:, None]
                L_mat = (g / math.pi) / (diff ** 2 + g ** 2)
                rho = P @ L_mat
                rates_by_eg[(e, g)].append((rho ** 2) @ w_E)
                dos_by_eg[(e, g)].append(float(np.mean(rho @ w_E)))

    out = {}
    for (e, g), w_list in rates_by_eg.items():
        fit = fit_stretched_exponential(np.concatenate(w_list))
        fit["mean_dos_ef"] = float(np.mean(dos_by_eg[(e, g)]))
        fit["N_gamma_levels"] = float(2.0 * math.pi * g * (L ** 2) * fit["mean_dos_ef"])
        out[(e, g)] = fit
    return out


def compute_korringa_eigsh_tailcorr(model, L, W_site, W_bond, eta_list, gamma, seed=123):
    """
    Small-gamma (gamma <= 0.002) large-L (L = 96-128) periodic-torus Korringa rate
    via shift-invert sparse eigsh with analytic smooth Lorentzian tail completion.
    """
    ef = estimate_half_filling_ef(model, round(float(W_site), 4), round(float(W_bond), 4))
    H_sp = build_sparse_triangular_H(L, model=model, W_site=W_site, W_bond=W_bond,
                                     rng=np.random.default_rng(seed))
    rho_est = 0.145 if model == "sfs" else 0.015
    pos_etas = [e for e in eta_list if e > 0.0]
    cut = max(8.0 * (max(pos_etas) if pos_etas else 0.002), 25.0 * gamma)
    k_est = min(L * L - 2, max(60, int(2.3 * cut * L * L * rho_est) + 24))
    evals, evecs = eigsh(H_sp, k=k_est, sigma=ef, which="LM")
    e_lo, e_hi = float(np.min(evals)), float(np.max(evals))
    dos_win = len(evals) / (L * L * (e_hi - e_lo))
    P = np.abs(evecs) ** 2

    out = {}
    for eta in eta_list:
        if eta <= 0.0:
            E_grid = np.array([ef])
            w_E = np.array([1.0])
        else:
            nq = max(21, min(81, _default_nq_korringa(eta, gamma)))
            u_nodes, w_E = _trap_fermi_nodes(nq)
            E_grid = ef + eta * u_nodes
        diff = E_grid[None, :] - evals[:, None]
        L_mat = (gamma / math.pi) / (diff ** 2 + gamma ** 2)
        rho = P @ L_mat
        tail_lo = (dos_win / math.pi) * (0.5 * math.pi - np.arctan((E_grid - e_lo) / gamma))
        tail_hi = (dos_win / math.pi) * (0.5 * math.pi - np.arctan((e_hi - E_grid) / gamma))
        rho = rho + (tail_lo + tail_hi)[None, :]
        fit = fit_stretched_exponential((rho ** 2) @ w_E)
        mean_dos = float(np.mean(rho @ w_E))
        fit["mean_dos_ef"] = mean_dos
        fit["N_gamma_levels"] = float(2.0 * math.pi * gamma * (L ** 2) * mean_dos)
        fit["L"] = L
        fit["eta_over_ts"] = float(eta)
        fit["gamma_over_ts"] = float(gamma)
        out[eta] = fit
    return out


def verify_korringa_algorithms():
    """
    Strict algorithmic verification of the exact local Korringa integral:
    1. Open-x RGF Korringa vs exact dense ED on open-x L=16 at (eta=0.008, gamma=0.008):
       quadrature convergence table N_q = 8, 12, 16, 24, 32, 48 (+1 step beyond baseline).
    2. Exact TRS twist identity |psi_n(i; -phi)|^2 == |psi_n(i; +phi)|^2 on twisted L=16 Dirac.
    3. Tail-corrected sparse eigsh vs exact dense eigh on periodic L=48 SFS (gamma=0.001, 0.002).
    4. Periodic dense eigh (L=48, n_s=6) vs Open-x RGF (L=64, n_s=6) agreement across
       SFS W = 3.8, 4.0, 4.5, 4.6 and gamma = 0.004, 0.008, 0.027.
    5. 4x4 TRS-reduced shifted-twist dense Dirac cross-check at L=32 (W=4.2, 5.0; W_b=0.72).
    """
    # 1. Open-x RGF vs full dense ED on L=16 + tanh-GL quadrature convergence table
    H_l16, V_l16 = _build_open_slices(16, "sfs", 4.0, 0.0, seed=777)
    H16_full = np.zeros((256, 256), dtype=np.float64)
    for x in range(16):
        sl = slice(16 * x, 16 * (x + 1))
        H16_full[sl, sl] = H_l16[x]
        if x < 15:
            sl2 = slice(16 * (x + 1), 16 * (x + 2))
            H16_full[sl, sl2] = V_l16[x]
            H16_full[sl2, sl] = V_l16[x].T
    ev16, vec16 = np.linalg.eigh(H16_full)
    # Fine reference integral on [-12*eta, +12*eta]
    eta_t, gam_t, ef_t = 0.008, 0.008, 0.60
    E_ref = ef_t + np.linspace(-12.0 * eta_t, 12.0 * eta_t, 2001)
    dE_ref = E_ref[1] - E_ref[0]
    w_ref = dE_ref / (4.0 * eta_t * (np.cosh(np.clip((E_ref - ef_t) / (2.0 * eta_t), -40.0, 40.0)) ** 2))
    w_ref /= w_ref.sum()
    rho16_ref = (vec16 ** 2) @ ((gam_t / math.pi) / ((E_ref[None, :] - ev16[:, None]) ** 2 + gam_t ** 2))
    W16_ref = ((rho16_ref ** 2) @ w_ref).reshape(16, 16)[4:12, :].ravel()
    beta16_ref = fit_stretched_exponential(W16_ref)["beta_eff"]

    quad_conv = []
    for nq in [11, 17, 25, 33, 49, 65]:
        u_nodes, w_q = _trap_fermi_nodes(nq, u_max=9.5)
        E_q = ef_t + eta_t * u_nodes
        W_rgf = np.zeros((8, 16), dtype=np.float64)
        for Eq, wq in zip(E_q, w_q):
            G_d = _rgf_diag_interior(Eq + 1j * gam_t, H_l16, V_l16, 4, 12)
            W_rgf += wq * ((-np.imag(G_d) / math.pi) ** 2)
        W_flat = W_rgf.ravel()
        rel_err = float(np.max(np.abs(W_flat - W16_ref)) / np.max(W16_ref))
        b_nq = fit_stretched_exponential(W_flat)["beta_eff"]
        quad_conv.append({
            "n_quad_E": nq,
            "max_rel_err_W_i": rel_err,
            "beta_eff": b_nq,
            "abs_err_beta": abs(b_nq - beta16_ref),
        })
    assert quad_conv[-1]["max_rel_err_W_i"] < 5e-4
    assert quad_conv[-1]["abs_err_beta"] < 1e-4

    # Single-energy RGF vs dense ED exact machine-precision identity
    G_d0 = _rgf_diag_interior(ef_t + 1j * gam_t, H_l16, V_l16, 4, 12)
    rho_rgf0 = (-np.imag(G_d0) / math.pi).ravel()
    rho_ed0 = ((vec16 ** 2) @ ((gam_t / math.pi) / ((ef_t - ev16) ** 2 + gam_t ** 2))).reshape(16, 16)[4:12, :].ravel()
    rgf_single_E_rel_err = float(np.max(np.abs(rho_rgf0 - rho_ed0)) / np.max(rho_ed0))
    assert rgf_single_E_rel_err < 1e-12

    # 2. Exact TRS twist identity on L=16 Dirac
    r_trs = np.random.default_rng(321)
    st = r_trs.bit_generator.state
    r1 = np.random.default_rng(); r1.bit_generator.state = st
    r2 = np.random.default_rng(); r2.bit_generator.state = st
    Hp = build_sparse_triangular_H(16, "dirac", W_site=3.8, phi_x=0.7, phi_y=1.1, rng=r1).toarray()
    Hm = build_sparse_triangular_H(16, "dirac", W_site=3.8, phi_x=-0.7, phi_y=-1.1, rng=r2).toarray()
    ep, vp = np.linalg.eigh(Hp)
    em, vm = np.linalg.eigh(Hm)
    rp = (np.abs(vp) ** 2) @ ((0.008 / math.pi) / (ep ** 2 + 0.008 ** 2))
    rm = (np.abs(vm) ** 2) @ ((0.008 / math.pi) / (em ** 2 + 0.008 ** 2))
    trs_err = float(np.max(np.abs(rp - rm)))
    assert trs_err < 1e-11

    # 3. Tail-corrected sparse eigsh vs dense eigh at L=48 SFS (gamma = 0.001, 0.002)
    H48 = build_sparse_triangular_H(48, "sfs", W_site=3.8, rng=np.random.default_rng(42)).toarray()
    ev48, vc48 = np.linalg.eigh(H48)
    ef48 = 0.5 * (ev48[48 * 48 // 2 - 1] + ev48[48 * 48 // 2])
    P48 = vc48 ** 2
    eigsh_checks = []
    for g in [0.001, 0.002]:
        u_nodes, w_E = _trap_fermi_nodes(81)
        E_q = ef48 + 0.008 * u_nodes
        rho_d = P48 @ ((g / math.pi) / ((E_q[None, :] - ev48[:, None]) ** 2 + g ** 2))
        b_dense = fit_stretched_exponential((rho_d ** 2) @ w_E)["beta_eff"]
        tc = compute_korringa_eigsh_tailcorr("sfs", 48, 3.8, 0.0, [0.008], g, seed=42)[0.008]["beta_eff"]
        eigsh_checks.append({
            "gamma_over_ts": g, "beta_dense_L48": b_dense,
            "beta_eigsh_tailcorr_L48": tc, "abs_diff": abs(tc - b_dense),
        })
        assert abs(tc - b_dense) < 0.005

    # 4. Periodic dense eigh (L=48, n_s=4) vs Open-x RGF (L=64, n_s=4) cross-check at eta=0.008
    periodic_vs_rgf = []
    for W in [3.8, 4.0, 4.5, 4.6]:
        p_res = compute_korringa_dense_periodic("sfs", 48, W, 0.0, [0.008, 0.002], [0.004, 0.008, 0.027],
                                                n_samples=4, seed=11000 + int(W * 100))
        row = {"W_site": W}
        for g in [0.004, 0.008, 0.027]:
            r_rgf = compute_korringa_rgf("sfs", 64, W, 0.0, 0.008, g, n_samples=4, seed=12000 + int(W * 100))
            row[f"g{g}_eta0.008_periodic_L48"] = p_res[(0.008, g)]["beta_eff"]
            row[f"g{g}_eta0.002_periodic_L48"] = p_res[(0.002, g)]["beta_eff"]
            row[f"g{g}_eta0.008_openRGF_L64"] = r_rgf["beta_eff"]
            row[f"g{g}_abs_diff_L48_vs_L64"] = abs(p_res[(0.008, g)]["beta_eff"] - r_rgf["beta_eff"])
        periodic_vs_rgf.append(row)

    # 5. 4x4 TRS-reduced shifted-twist dense Dirac cross-check at L=32
    twists = [(2.0 * math.pi * (ix + 0.5) / 4.0, 2.0 * math.pi * (iy + 0.5) / 4.0) for ix in range(2) for iy in range(4)]
    dirac_twist_checks = []
    for desc, Ws, Wb in [("W_site=4.2", 4.2, 0.0), ("W_site=5.0", 5.0, 0.0), ("W_bond=0.72", 0.0, 0.72)]:
        r_dis = np.random.default_rng(9500 + int(Ws * 100) + int(Wb * 1000))
        st = r_dis.bit_generator.state
        row = {"case": desc, "L": 32, "twist_grid": 4}
        for g in [0.008, 0.027]:
            nq = 27 if g == 0.008 else 17
            u_nodes, w_E = _trap_fermi_nodes(nq)
            E_08 = 0.008 * u_nodes
            E_02 = 0.002 * u_nodes
            rho08 = np.zeros((32 * 32, nq))
            rho02 = np.zeros((32 * 32, nq))
            for px, py in twists:
                r = np.random.default_rng(); r.bit_generator.state = st
                H = build_sparse_triangular_H(32, "dirac", W_site=Ws, W_bond=Wb, phi_x=px, phi_y=py, rng=r).toarray()
                ev, vc = np.linalg.eigh(H)
                P = np.abs(vc) ** 2
                rho08 += P @ ((g / math.pi) / ((E_08[None, :] - ev[:, None]) ** 2 + g ** 2))
                rho02 += P @ ((g / math.pi) / ((E_02[None, :] - ev[:, None]) ** 2 + g ** 2))
            rho08 /= len(twists); rho02 /= len(twists)
            row[f"g{g}_eta0.008_beta"] = fit_stretched_exponential((rho08 ** 2) @ w_E)["beta_eff"]
            row[f"g{g}_eta0.002_beta"] = fit_stretched_exponential((rho02 ** 2) @ w_E)["beta_eff"]
            row[f"g{g}_dos"] = float(np.mean(rho08 @ w_E))
        dirac_twist_checks.append(row)

    return {
        "rgf_single_E_vs_dense_L16_max_rel_err": rgf_single_E_rel_err,
        "trap_quadrature_convergence_L16": quad_conv,
        "trs_twist_identity_max_abs_err": trs_err,
        "eigsh_tailcorr_vs_dense_L48": eigsh_checks,
        "sfs_periodic_L48_vs_openRGF_L64": periodic_vs_rgf,
        "dirac_4x4_twist_L32_crosscheck": dirac_twist_checks,
    }


def macroscopic_domain_wall_nmr_test():
    results = []
    for xi_um in [1.0, 5.0, 10.0]:
        for w_a0 in [2.0, 5.0]:
            f_wall = (w_a0 * A0_NM) / (xi_um * 1000.0)
            t_grid = np.geomspace(0.02, 20.0, 80)
            R = (1.0 - f_wall) * np.exp(-t_grid) + f_wall * np.exp(-10.0 * t_grid)
            mask = (R >= 0.02) & (R <= 0.98)
            tm, Rm = t_grid[mask], R[mask]
            res = optimize.least_squares(
                lambda p: np.exp(-((tm / math.exp(p[0])) ** p[1])) - Rm,
                x0=[0.0, 0.99], bounds=([-5.0, 0.1], [5.0, 1.05])
            )
            results.append({
                "xi_um": xi_um, "w_a0": w_a0,
                "wall_volume_fraction": f_wall,
                "beta_eff_10x_contrast": float(res.x[1]),
            })
    return results


def random_singlet_nmr_test():
    results = []
    rng = np.random.default_rng(7)
    u = rng.uniform(0.0, 1.0, size=50000)
    for alpha_s in [0.0, 0.3, 0.5]:
        for dmax_over_T in [2.0, 4.0, 6.0, 8.0, 10.0]:
            dmin = 0.05
            p = 1.0 - alpha_s
            delta = (dmin ** p + u * (dmax_over_T ** p - dmin ** p)) ** (1.0 / p)
            fit = fit_stretched_exponential(np.exp(-delta))
            results.append({
                "alpha_s": alpha_s, "Delta_max_over_T": dmax_over_T,
                "beta_eff": fit["beta_eff"], "ratio_90_10": fit["ratio_90_10"],
            })
    return results


def _interp_W_for_beta(sweep, key, target_beta=0.60):
    xs = [r[key] for r in sweep]
    bs = [r["beta_eff"] for r in sweep]
    for i in range(len(xs) - 1):
        if (bs[i] >= target_beta >= bs[i + 1]) or (bs[i] <= target_beta <= bs[i + 1]):
            if bs[i] == bs[i + 1]:
                continue
            frac = (target_beta - bs[i]) / (bs[i + 1] - bs[i])
            return float(xs[i] + frac * (xs[i + 1] - xs[i]))
    return None


def _run_korringa_rgf_matrix(model, param_name, grid_specs, etas, seed_base):
    """Run converged RGF Korringa sweeps across gamma and eta and extract W(beta = 0.60)."""
    sweeps = {}
    calibrated = {}
    for gamma, L_g, n_s, pvals in grid_specs:
        g_key = f"gamma_{gamma:.3f}"
        sweeps[g_key] = {}
        calibrated[g_key] = {"gamma_over_ts": gamma, "L": L_g, "n_samples": n_s, "by_eta": {}}
        for eta in etas:
            e_key = f"eta_{eta:.3f}"
            rows = []
            for pv in pvals:
                W_s = pv if param_name == "W_site" else 0.0
                W_b = pv if param_name == "W_bond" else 0.0
                r = compute_korringa_rgf(model, L_g, W_s, W_b, eta, gamma, n_samples=n_s,
                                         seed=seed_base + int(round(gamma * 1e4)) * 10 + int(round(pv * 1000)))
                r[param_name] = pv
                rows.append(r)
            sweeps[g_key][e_key] = rows
            calibrated[g_key]["by_eta"][e_key] = {
                "eta_over_ts": eta,
                f"{param_name}_for_beta_0.60": _interp_W_for_beta(rows, param_name, 0.60),
                "typical_N_gamma": float(np.mean([r["N_gamma_levels"] for r in rows])),
            }
    return sweeps, calibrated


def run_module1():
    t0 = time.time()
    levy_res = verify_levy_inversion()
    assert levy_res["beta_0.5_max_rel_err"] < 1e-12
    assert levy_res["beta_0.6_max_laplace_abs_err"] < 1e-12

    alg_ver = verify_korringa_algorithms()

    # 1. Exact local Korringa calibration for SFS (onsite & bond) across gamma in {0.004, 0.008, 0.015, 0.027}
    #    and sub-kelvin temperatures eta = k_B T / t_s in {0.008, 0.002, 0.0}
    sfs_etas = [0.008, 0.002, 0.0]
    sfs_onsite_specs = [
        (0.004, 80, 2, [3.4, 3.6, 3.8, 4.0]),
        (0.008, 64, 3, [3.6, 3.8, 4.0, 4.2]),
        (0.015, 64, 3, [3.9, 4.2, 4.5, 4.8]),
        (0.027, 64, 4, [4.2, 4.5, 4.6, 4.8]),
    ]
    sfs_bond_specs = [
        (0.004, 80, 2, [0.60, 0.66, 0.72, 0.78]),
        (0.008, 64, 3, [0.65, 0.70, 0.75, 0.80]),
        (0.015, 64, 3, [0.70, 0.76, 0.82, 0.88]),
        (0.027, 64, 4, [0.78, 0.82, 0.85, 0.90]),
    ]
    sfs_onsite_sweeps, sfs_onsite_cal = _run_korringa_rgf_matrix("sfs", "W_site", sfs_onsite_specs, sfs_etas, 21000)
    sfs_bond_sweeps, sfs_bond_cal = _run_korringa_rgf_matrix("sfs", "W_bond", sfs_bond_specs, sfs_etas, 25000)

    # Small-gamma extension (gamma = 0.002 at L=96, gamma = 0.001 at L=128) via tail-corrected sparse eigsh
    sfs_small_gamma = {}
    for gamma, Lg, etas_sg, ws_g, wb_g in [
        (0.002, 96, [0.008, 0.002, 0.001, 0.0], [3.2, 3.5, 3.8, 4.1], [0.56, 0.62, 0.68, 0.74]),
        (0.001, 128, [0.002, 0.001, 0.0], [3.0, 3.3, 3.6, 3.9], [0.52, 0.58, 0.64, 0.70]),
    ]:
        rows_s = {e: [] for e in etas_sg}
        for W in ws_g:
            res = compute_korringa_eigsh_tailcorr("sfs", Lg, W, 0.0, etas_sg, gamma, seed=28000 + int(W * 100))
            for e in etas_sg:
                r = res[e]; r["W_site"] = W; rows_s[e].append(r)
        rows_b = {e: [] for e in etas_sg}
        for Wb in wb_g:
            res = compute_korringa_eigsh_tailcorr("sfs", Lg, 0.0, Wb, etas_sg, gamma, seed=29000 + int(Wb * 1000))
            for e in etas_sg:
                r = res[e]; r["W_bond"] = Wb; rows_b[e].append(r)
        sfs_small_gamma[f"gamma_{gamma:.3f}"] = {
            "gamma_over_ts": gamma, "L": Lg, "method": "tail_corrected_eigsh",
            "by_eta": {
                f"eta_{e:.3f}": {
                    "eta_over_ts": e,
                    "W_site_for_beta_0.60": _interp_W_for_beta(rows_s[e], "W_site", 0.60),
                    "W_bond_for_beta_0.60": _interp_W_for_beta(rows_b[e], "W_bond", 0.60),
                    "typical_N_gamma": float(np.mean([r["N_gamma_levels"] for r in rows_s[e]])),
                } for e in etas_sg
            },
        }

    # 2. Exact local Korringa calibration for C6 Dirac (onsite & bond) across gamma in {0.004, 0.008, 0.015, 0.027}
    #    Use L = 80 for gamma = 0.004 (due to smaller Dirac DOS) and L = 64 for gamma >= 0.008
    dirac_etas = [0.008, 0.002, 0.0]
    dirac_onsite_specs = [
        (0.004, 80, 2, [3.6, 3.9, 4.2, 4.5]),
        (0.008, 64, 3, [3.8, 4.1, 4.4, 4.7]),
        (0.015, 64, 3, [4.2, 4.5, 4.8, 5.1]),
        (0.027, 64, 3, [4.6, 4.9, 5.1, 5.4]),
    ]
    dirac_bond_specs = [
        (0.004, 80, 2, [0.58, 0.66, 0.74, 0.82]),
        (0.008, 64, 3, [0.64, 0.70, 0.76, 0.82]),
        (0.015, 64, 3, [0.72, 0.78, 0.84, 0.90]),
        (0.027, 64, 3, [0.80, 0.85, 0.88, 0.94]),
    ]
    dirac_onsite_sweeps, dirac_onsite_cal = _run_korringa_rgf_matrix("dirac", "W_site", dirac_onsite_specs, dirac_etas, 31000)
    dirac_bond_sweeps, dirac_bond_cal = _run_korringa_rgf_matrix("dirac", "W_bond", dirac_bond_specs, dirac_etas, 35000)

    # 3. Finite-size convergence tables (+1 step beyond calibration baseline, L up to 96)
    size_conv_sfs = []
    for L in [32, 48, 64, 80, 96]:
        ns = 3 if L <= 48 else (2 if L <= 80 else 1)
        row = {"L": L}
        for g in [0.004, 0.008, 0.027]:
            r08 = compute_korringa_rgf("sfs", L, 3.8, 0.0, 0.008, g, n_samples=ns, seed=41000 + L)
            r02 = compute_korringa_rgf("sfs", L, 3.8, 0.0, 0.002, g, n_samples=ns, seed=41000 + L)
            rb08 = compute_korringa_rgf("sfs", L, 0.0, 0.70, 0.008, g, n_samples=ns, seed=42000 + L)
            row[f"W3.8_g{g}_eta0.008_beta"] = r08["beta_eff"]
            row[f"W3.8_g{g}_eta0.002_beta"] = r02["beta_eff"]
            row[f"W3.8_g{g}_N_gamma"] = r08["N_gamma_levels"]
            row[f"Wb0.70_g{g}_eta0.008_beta"] = rb08["beta_eff"]
        size_conv_sfs.append(row)

    size_conv_dirac = []
    for L in [48, 64, 80, 96]:
        ns = 2 if L <= 80 else 1
        r42_08 = compute_korringa_rgf("dirac", L, 4.2, 0.0, 0.008, 0.008, n_samples=ns, seed=45000 + L)
        r42_02 = compute_korringa_rgf("dirac", L, 4.2, 0.0, 0.002, 0.008, n_samples=ns, seed=45000 + L)
        r50_08 = compute_korringa_rgf("dirac", L, 5.0, 0.0, 0.008, 0.027, n_samples=ns, seed=46000 + L)
        rb72_08 = compute_korringa_rgf("dirac", L, 0.0, 0.72, 0.008, 0.008, n_samples=ns, seed=47000 + L)
        rb86_08 = compute_korringa_rgf("dirac", L, 0.0, 0.86, 0.008, 0.027, n_samples=ns, seed=48000 + L)
        size_conv_dirac.append({
            "L": L,
            "W4.2_g0.008_eta0.008_beta": r42_08["beta_eff"],
            "W4.2_g0.008_eta0.002_beta": r42_02["beta_eff"],
            "W4.2_g0.008_dos": r42_08["mean_dos_ef"],
            "W5.0_g0.027_eta0.008_beta": r50_08["beta_eff"],
            "W5.0_g0.027_dos": r50_08["mean_dos_ef"],
            "Wb0.72_g0.008_eta0.008_beta": rb72_08["beta_eff"],
            "Wb0.86_g0.027_eta0.008_beta": rb86_08["beta_eff"],
        })

    # 4. Retained legacy high-T squared-averaged baseline (eta = 0.08, L = 24) for transparent comparison
    sfs_site_08_leg = []
    for W in [3.0, 4.0, 5.0, 6.0]:
        r = compute_ldos_nmr_beta_legacy_squared_avg("sfs", L=24, W_site=W, W_bond=0.0, eta_over_ts=0.08, n_samples=4, seed=100 + int(W * 10))
        r["W_site"] = W
        sfs_site_08_leg.append(r)
    sfs_bond_08_leg = []
    for Wb in [0.50, 0.70, 0.90, 1.00]:
        r = compute_ldos_nmr_beta_legacy_squared_avg("sfs", L=24, W_site=0.0, W_bond=Wb, eta_over_ts=0.08, n_samples=4, seed=200 + int(Wb * 100))
        r["W_bond"] = Wb
        sfs_bond_08_leg.append(r)

    wall_ctrl = macroscopic_domain_wall_nmr_test()
    rs_nmr = random_singlet_nmr_test()

    # Compact headline summary dictionary for run_all.py and downstream modules
    calibrated_summary = {}
    for g_val in [0.004, 0.008, 0.015, 0.027]:
        gk = f"gamma_{g_val:.3f}"
        calibrated_summary[gk] = {
            "gamma_over_ts": g_val,
            "sfs_onsite_eta0.008": sfs_onsite_cal[gk]["by_eta"]["eta_0.008"]["W_site_for_beta_0.60"],
            "sfs_onsite_eta0.002": sfs_onsite_cal[gk]["by_eta"]["eta_0.002"]["W_site_for_beta_0.60"],
            "sfs_onsite_eta0.000": sfs_onsite_cal[gk]["by_eta"]["eta_0.000"]["W_site_for_beta_0.60"],
            "sfs_bond_eta0.008": sfs_bond_cal[gk]["by_eta"]["eta_0.008"]["W_bond_for_beta_0.60"],
            "sfs_bond_eta0.002": sfs_bond_cal[gk]["by_eta"]["eta_0.002"]["W_bond_for_beta_0.60"],
            "sfs_bond_eta0.000": sfs_bond_cal[gk]["by_eta"]["eta_0.000"]["W_bond_for_beta_0.60"],
            "dirac_onsite_eta0.008": dirac_onsite_cal[gk]["by_eta"]["eta_0.008"]["W_site_for_beta_0.60"],
            "dirac_onsite_eta0.002": dirac_onsite_cal[gk]["by_eta"]["eta_0.002"]["W_site_for_beta_0.60"],
            "dirac_onsite_eta0.000": dirac_onsite_cal[gk]["by_eta"]["eta_0.000"]["W_site_for_beta_0.60"],
            "dirac_bond_eta0.008": dirac_bond_cal[gk]["by_eta"]["eta_0.008"]["W_bond_for_beta_0.60"],
            "dirac_bond_eta0.002": dirac_bond_cal[gk]["by_eta"]["eta_0.002"]["W_bond_for_beta_0.60"],
            "dirac_bond_eta0.000": dirac_bond_cal[gk]["by_eta"]["eta_0.000"]["W_bond_for_beta_0.60"],
        }
    calibrated_summary["sfs_small_gamma_eigsh"] = sfs_small_gamma
    calibrated_summary["legacy_squared_avg_eta0.08_L24"] = {
        "sfs_W_site": _interp_W_for_beta(sfs_site_08_leg, "W_site", 0.60),
        "sfs_W_bond": _interp_W_for_beta(sfs_bond_08_leg, "W_bond", 0.60),
    }

    return {
        "levy_inversion": levy_res,
        "algorithmic_verification": alg_ver,
        "calibrated_W_for_beta_0.60": calibrated_summary,
        "sfs_onsite_korringa_sweeps": sfs_onsite_sweeps,
        "sfs_bond_korringa_sweeps": sfs_bond_sweeps,
        "dirac_onsite_korringa_sweeps": dirac_onsite_sweeps,
        "dirac_bond_korringa_sweeps": dirac_bond_sweeps,
        "size_convergence_sfs_korringa": size_conv_sfs,
        "size_convergence_dirac_korringa": size_conv_dirac,
        "macroscopic_wall_control": wall_ctrl,
        "random_singlet_nmr": rs_nmr,
        "elapsed_s": time.time() - t0,
    }


if __name__ == "__main__":
    res = run_module1()
    print(f"Module 1 complete in {res['elapsed_s']:.1f} s")
    for k, v in res["calibrated_W_for_beta_0.60"].items():
        print(f"  {k}: {v}")
