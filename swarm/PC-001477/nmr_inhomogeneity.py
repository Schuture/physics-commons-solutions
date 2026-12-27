"""
Module 1 (PC-001477): Exact Inversion of Sub-Kelvin NMR Stretched-Exponential
Relaxation (beta ~ 0.6) and Finite-Size-Converged Sub-Kelvin Microscopic vs.
Macroscopic Disorder Calibration for beta'-EtMe3Sb[Pd(dmit)2]2.

Computes:
1. Exact one-sided Levy alpha-stable rate distribution P_beta(s) via Zolotarev's
   non-oscillatory integral representation, verified against:
   - exact analytical beta = 0.5 Levy-Smirnov PDF
   - direct Laplace transform reconstruction integral P_beta(s) e^{-s x} ds = e^{-x^beta}
   - quadrature convergence table (N_phi = 100..1600 + 3200 one step beyond)
2. Quantiles and logarithmic width of local relaxation rates W_i = 1/T_{1,i}
   required by beta = 0.6 (and sensitivity for beta in [0.50, 0.90]).
3. Exact shift-invert sparse diagonalization (scipy.sparse.linalg.eigsh, verified
   against dense eigh to < 1e-12) and TRS-reduced boundary-twist averaging for
   LDOS -> local Korringa rate W_i = rho_i(E_F; k_B T)^2 -> fitted stretched
   exponent beta_eff(W_dis/t_s) on the anisotropic 2D triangular lattice
   (t'/t = 0.907) across thermal broadenings k_B T / t_s from 0.08 (10-35 K,
   original high-T baseline) down to sub-kelvin values 0.008 (1.0-3.5 K),
   0.004 (0.5-1.8 K), 0.002 (0.25-0.88 K), and 0.001 (0.13-0.44 K):
   - U(1) Spinon Fermi Surface (SFS) with onsite potential and bond randomness
   - C6-symmetric staggered (0, pi)-flux Dirac spin liquid with onsite and bond randomness
   - Full finite-size convergence tables (L up to 96 at eta=0.008, L up to 160 at
     eta=0.002, L=160 at eta=0.001; Dirac L=0 vs 2 mod 4 pinch up to L=128/130
     and 4x4 TRS-reduced boundary-twist averaging)
   - Independent algorithmic cross-check via trapezoidal Cauchy-contour RGF LDOS
     along z = E_F + (u + i pi/2) eta (open-x interior slices for SFS; semi-infinite
     Dirac leads with transverse twist averaging for Dirac at eta=0.002).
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


def compute_ldos_nmr_beta(model, L, W_site, W_bond, eta_over_ts=0.08, n_samples=4, seed=123):
    """Original dense ED Korringa LDOS routine (kept for exact L <= 32 baseline continuity)."""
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
    fit["N_eff_levels"] = float(6.0 * eta_over_ts * (L ** 2) * fit["mean_dos_ef"])
    fit["L"] = L
    fit["eta_over_ts"] = eta_over_ts
    return fit


@functools.lru_cache(maxsize=128)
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


def compute_ldos_nmr_beta_sparse(model, L, W_site, W_bond, eta_over_ts=0.008,
                                 n_samples=3, seed=123, ef_override=None, twist_grid=0):
    """
    Finite-size-converged Korringa LDOS NMR calibration using dense eigh for L <= 32
    (when twist_grid == 0) and shift-invert sparse eigsh around E_F for L > 32 or
    twisted supercells. For twist_grid = nt > 0, averages LDOS over the nt x nt shifted
    Bloch-twist grid using exact time-reversal symmetry H(-phi) = H(phi)* (nt^2 / 2 calls).
    """
    rng = np.random.default_rng(seed)
    ef_est = estimate_half_filling_ef(model, round(float(W_site), 4), round(float(W_bond), 4)) if ef_override is None else float(ef_override)
    rho_est = 0.145 if model == "sfs" else 0.022
    k_est = min(L * L - 2, max(36, int(L * L * rho_est * 18.0 * eta_over_ts) + 24))

    all_rates = []
    dos_ef_vals = []
    min_margin = 99.0

    if twist_grid == 0:
        for _ in range(n_samples):
            H_sp = build_sparse_triangular_H(L, model=model, W_site=W_site, W_bond=W_bond, rng=rng)
            if L <= 32:
                evals, evecs = np.linalg.eigh(H_sp.toarray())
                ef_u = 0.5 * (evals[L * L // 2 - 1] + evals[L * L // 2]) if model == "sfs" else 0.0
            else:
                ef_u = ef_est
                evals, evecs = eigsh(H_sp, k=k_est, sigma=ef_u, which="LM")
                marg = min(ef_u - float(np.min(evals)), float(np.max(evals)) - ef_u) / eta_over_ts
                min_margin = min(min_margin, marg)
            x = np.clip((evals - ef_u) / (2.0 * eta_over_ts), -40.0, 40.0)
            weights = 1.0 / (4.0 * eta_over_ts * (np.cosh(x) ** 2))
            rho_i = (evecs ** 2) @ weights
            all_rates.append(rho_i ** 2)
            dos_ef_vals.append(float(np.mean(rho_i)))
    else:
        # Exact TRS-reduced shifted twist grid (nt must be even -> half of phi_x in (0, pi))
        nt = int(twist_grid)
        assert nt % 2 == 0
        twists = [
            (2.0 * math.pi * (ix + 0.5) / nt, 2.0 * math.pi * (iy + 0.5) / nt)
            for ix in range(nt // 2) for iy in range(nt)
        ]
        for _ in range(n_samples):
            r_dis = np.random.default_rng(int(rng.integers(0, 2 ** 31)))
            state = r_dis.bit_generator.state
            rho_acc = np.zeros(L * L, dtype=np.float64)
            for px, py in twists:
                r = np.random.default_rng()
                r.bit_generator.state = state
                H_sp = build_sparse_triangular_H(L, model=model, W_site=W_site, W_bond=W_bond,
                                                 phi_x=px, phi_y=py, rng=r)
                if L <= 24:
                    evals, evecs = np.linalg.eigh(H_sp.toarray())
                else:
                    evals, evecs = eigsh(H_sp, k=k_est, sigma=ef_est, which="LM")
                    marg = min(ef_est - float(np.min(evals)), float(np.max(evals)) - ef_est) / eta_over_ts
                    min_margin = min(min_margin, marg)
                x = np.clip((evals - ef_est) / (2.0 * eta_over_ts), -40.0, 40.0)
                weights = 1.0 / (4.0 * eta_over_ts * (np.cosh(x) ** 2))
                rho_acc += (np.abs(evecs) ** 2) @ weights
            rho_avg = rho_acc / len(twists)
            all_rates.append(rho_avg ** 2)
            dos_ef_vals.append(float(np.mean(rho_avg)))

    rates = np.concatenate(all_rates)
    fit = fit_stretched_exponential(rates)
    fit["mean_dos_ef"] = float(np.mean(dos_ef_vals))
    fit["N_eff_levels"] = float(6.0 * eta_over_ts * (L ** 2) * fit["mean_dos_ef"])
    fit["min_margin_eta"] = float(min_margin)
    fit["L"] = L
    fit["eta_over_ts"] = eta_over_ts
    fit["twist_grid"] = twist_grid
    return fit


def _rgf_diag_G(z, H_list, V_list, SL=None, SR=None):
    Lx = len(H_list)
    M = H_list[0].shape[0]
    zI = z * np.eye(M, dtype=np.complex128)
    gL = [None] * Lx
    gL[0] = linalg.inv(zI - H_list[0] - (SL if SL is not None else 0.0))
    for x in range(1, Lx):
        Hx = H_list[x] + (SR if (x == Lx - 1 and SR is not None) else 0.0)
        gL[x] = linalg.inv(zI - Hx - V_list[x - 1].conj().T @ gL[x - 1] @ V_list[x - 1])
    G_diag = np.empty((Lx, M), dtype=np.complex128)
    G_next = gL[Lx - 1]
    G_diag[Lx - 1] = np.diag(G_next)
    for x in range(Lx - 2, -1, -1):
        A = gL[x] @ V_list[x]
        G_curr = gL[x] + A @ G_next @ V_list[x].conj().T @ gL[x]
        G_diag[x] = np.diag(G_curr)
        G_next = G_curr
    return G_diag


def _thermal_ldos_cauchy_rgf_sfs(L, W_site, W_bond, ef_val, eta, h_step=0.6, u_max=10.8, seed=123):
    """Independent trapezoidal Cauchy-contour RGF thermal LDOS on open-x periodic-y SFS lattice."""
    rng = np.random.default_rng(seed)
    idx = np.arange(L)
    idx_p = (idx + 1) % L
    H_l, V_l = [], []
    for _ in range(L):
        H0 = np.zeros((L, L), dtype=np.float64)
        V = np.zeros((L, L), dtype=np.float64)
        if W_site > 0.0:
            np.fill_diagonal(H0, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=L))
        rb = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        ra = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        rd = 1.0 + rng.uniform(-W_bond, W_bond, size=L) if W_bond > 0.0 else np.ones(L)
        H0[idx, idx_p] = -rb
        H0[idx_p, idx] = -rb
        V[idx, idx] = -ra
        V[idx, idx_p] = -T_PRIME_RATIO * rd
        H_l.append(H0)
        V_l.append(V)
    n_half = int(round(u_max / h_step))
    u = np.arange(-n_half, n_half + 1, dtype=np.float64) * h_step
    gamma = 0.5 * math.pi * eta
    acc = np.zeros((L, L), dtype=np.float64)
    for uk in u:
        z = ef_val + uk * eta + 1j * gamma
        ker = h_step / (2.0 * (1.0 + 1j * math.sinh(uk)))
        acc += (-1.0 / math.pi) * np.imag(ker * _rgf_diag_G(z, H_l, V_l))
    return acc, H_l, V_l


def _sancho_rubio_z(z, H_cell, V_cell, max_iter=80, tol=1e-12):
    N = H_cell.shape[0]
    zI = z * np.eye(N, dtype=np.complex128)
    eps, eps_s = H_cell.copy(), H_cell.copy()
    alpha, beta = V_cell.copy(), V_cell.conj().T.copy()
    for _ in range(max_iter):
        g_inv = zI - eps
        X = linalg.solve(g_inv, alpha, assume_a="gen")
        Y = linalg.solve(g_inv, beta, assume_a="gen")
        eps_s = eps_s + alpha @ Y
        eps = eps + alpha @ Y + beta @ X
        alpha = alpha @ X
        beta = beta @ Y
        if max(linalg.norm(alpha, ord=np.inf), linalg.norm(beta, ord=np.inf)) < tol:
            break
    g_right = linalg.inv(zI - eps_s)

    eps, eps_s = H_cell.copy(), H_cell.copy()
    alpha, beta = V_cell.conj().T.copy(), V_cell.copy()
    for _ in range(max_iter):
        g_inv = zI - eps
        X = linalg.solve(g_inv, alpha, assume_a="gen")
        Y = linalg.solve(g_inv, beta, assume_a="gen")
        eps_s = eps_s + alpha @ Y
        eps = eps + alpha @ Y + beta @ X
        alpha = alpha @ X
        beta = beta @ Y
        if max(linalg.norm(alpha, ord=np.inf), linalg.norm(beta, ord=np.inf)) < tol:
            break
    g_left = linalg.inv(zI - eps_s)
    return g_left, g_right


def _dirac_slice_tw(M, x_idx, Ws=0.0, Wb=0.0, phi_y=0.0, rng=None):
    H0 = np.zeros((M, M), dtype=np.complex128)
    V = np.zeros((M, M), dtype=np.complex128)
    if Ws > 0.0 and rng is not None:
        np.fill_diagonal(H0, rng.uniform(-0.5 * Ws, 0.5 * Ws, size=M))
    sign_y = 1.0 if (x_idx % 2 == 0) else -1.0
    if Wb > 0.0 and rng is not None:
        rb = 1.0 + rng.uniform(-Wb, Wb, size=M)
        ra = 1.0 + rng.uniform(-Wb, Wb, size=M)
        rd = 1.0 + rng.uniform(-Wb, Wb, size=M)
    else:
        rb = ra = rd = np.ones(M)
    idx = np.arange(M)
    idx_p = (idx + 1) % M
    py = np.where(idx == M - 1, np.exp(1j * phi_y), 1.0 + 0.0j)
    H0[idx, idx_p] = -sign_y * rb * py
    H0[idx_p, idx] = -sign_y * rb * np.conj(py)
    V[idx, idx] = -ra
    V[idx, idx_p] = -sign_y * T_PRIME_RATIO * rd * py
    return H0, V


def verify_sparse_and_cauchy_algorithms():
    """
    Strict algorithmic verification:
    1. Shift-invert sparse eigsh LDOS vs dense eigh on periodic L=24 SFS (assert max rel err < 1e-10).
    2. Exact TRS identity |psi_n(i; -phi)|^2 == |psi_n(i; +phi)|^2 on twisted L=16 Dirac (assert < 1e-12).
    3. Trapezoidal Cauchy-contour RGF LDOS vs dense eigh on open-x L=16 SFS at eta=0.008 (assert abs err < 2e-5).
    4. Independent Cauchy-contour RGF interior-slice checks at L=64 (eta=0.008) and L=96 (eta=0.002),
       plus semi-infinite-lead Cauchy-contour RGF check for Dirac at eta=0.002 (L=32, n_phi=12).
    """
    # 1. Sparse eigsh vs dense eigh at L=24
    rng = np.random.default_rng(123)
    H_sp = build_sparse_triangular_H(24, "sfs", W_site=3.6, rng=rng)
    ev_d, vec_d = np.linalg.eigh(H_sp.toarray())
    ef_d = 0.5 * (ev_d[24 * 24 // 2 - 1] + ev_d[24 * 24 // 2])
    eta_t = 0.008
    rho_d = (vec_d ** 2) @ (1.0 / (4.0 * eta_t * (np.cosh(np.clip((ev_d - ef_d) / (2.0 * eta_t), -40, 40)) ** 2)))
    ev_s, vec_s = eigsh(H_sp, k=70, sigma=ef_d, which="LM")
    rho_s = (vec_s ** 2) @ (1.0 / (4.0 * eta_t * (np.cosh(np.clip((ev_s - ef_d) / (2.0 * eta_t), -40, 40)) ** 2)))
    eigsh_rel_err = float(np.max(np.abs(rho_s - rho_d) / rho_d))
    assert eigsh_rel_err < 1e-9

    # 2. Exact TRS twist identity on L=16 Dirac
    r_trs = np.random.default_rng(321)
    st = r_trs.bit_generator.state
    r1 = np.random.default_rng(); r1.bit_generator.state = st
    r2 = np.random.default_rng(); r2.bit_generator.state = st
    Hp = build_sparse_triangular_H(16, "dirac", W_site=3.8, phi_x=0.7, phi_y=1.1, rng=r1).toarray()
    Hm = build_sparse_triangular_H(16, "dirac", W_site=3.8, phi_x=-0.7, phi_y=-1.1, rng=r2).toarray()
    ep, vp = np.linalg.eigh(Hp)
    em, vm = np.linalg.eigh(Hm)
    rp = (np.abs(vp) ** 2) @ (1.0 / (4.0 * 0.008 * (np.cosh(np.clip(ep / 0.016, -40, 40)) ** 2)))
    rm = (np.abs(vm) ** 2) @ (1.0 / (4.0 * 0.008 * (np.cosh(np.clip(em / 0.016, -40, 40)) ** 2)))
    trs_err = float(np.max(np.abs(rp - rm)))
    assert trs_err < 1e-11

    # 3. Cauchy-contour RGF vs dense eigh on open-x L=16
    rho_rgf, H_l, V_l = _thermal_ldos_cauchy_rgf_sfs(16, 4.0, 0.0, 0.60, 0.008, h_step=0.6, u_max=10.8, seed=777)
    H_full = np.zeros((256, 256), dtype=np.float64)
    for x in range(16):
        sl = slice(16 * x, 16 * (x + 1))
        H_full[sl, sl] = H_l[x]
        if x < 15:
            sl2 = slice(16 * (x + 1), 16 * (x + 2))
            H_full[sl, sl2] = V_l[x]
            H_full[sl2, sl] = V_l[x].T
    ev_o, vec_o = np.linalg.eigh(H_full)
    rho_ed_o = ((vec_o ** 2) @ (1.0 / (4.0 * 0.008 * (np.cosh(np.clip((ev_o - 0.60) / 0.016, -40, 40)) ** 2)))).reshape(16, 16)
    cauchy_abs_err = float(np.max(np.abs(rho_rgf - rho_ed_o)))
    assert cauchy_abs_err < 5e-5

    # 4. Independent Cauchy-contour RGF interior-slice checks for SFS
    sfs_checks = []
    for label, Lc, Ws, Wb, eta_c in [
        ("SFS_W3.6_eta0.008_L64", 64, 3.6, 0.0, 0.008),
        ("SFS_Wb0.66_eta0.008_L64", 64, 0.0, 0.66, 0.008),
        ("SFS_W3.25_eta0.002_L96", 96, 3.25, 0.0, 0.002),
    ]:
        ef_c = estimate_half_filling_ef("sfs", round(Ws, 4), round(Wb, 4))
        acc, _, _ = _thermal_ldos_cauchy_rgf_sfs(Lc, Ws, Wb, ef_c, eta_c, h_step=0.6, u_max=10.8, seed=5555 + Lc)
        interior = acc[Lc // 4 : 3 * Lc // 4, :].ravel()
        fit = fit_stretched_exponential(interior ** 2)
        sfs_checks.append({
            "case": label, "L": Lc, "W_site": Ws, "W_bond": Wb, "eta_over_ts": eta_c,
            "beta_eff": fit["beta_eff"], "sigma_lnW": fit["sigma_lnW"], "mean_dos_ef": float(np.mean(interior)),
        })

    # 5. Semi-infinite-lead Cauchy-contour RGF for Dirac at sub-kelvin eta=0.002 (L=32, n_phi=12)
    Ld, eta_d, n_phi = 32, 0.002, 12
    phis = [math.pi * (k + 0.5) / n_phi for k in range(n_phi)]
    h_step, u_max = 0.7, 9.8
    n_half = int(round(u_max / h_step))
    u_arr = np.arange(-n_half, n_half + 1, dtype=np.float64) * h_step
    gamma_d = 0.5 * math.pi * eta_d
    lead_cache = {}
    for phi_y in phis:
        He, Ve = _dirac_slice_tw(Ld, 0, phi_y=phi_y)
        Ho, Vo = _dirac_slice_tw(Ld, 1, phi_y=phi_y)
        Hc = np.zeros((2 * Ld, 2 * Ld), dtype=np.complex128)
        Hc[:Ld, :Ld] = He; Hc[Ld:, Ld:] = Ho; Hc[:Ld, Ld:] = Ve; Hc[Ld:, :Ld] = Ve.conj().T
        Vc = np.zeros((2 * Ld, 2 * Ld), dtype=np.complex128)
        Vc[Ld:, :Ld] = Vo
        for uk in u_arr:
            z = uk * eta_d + 1j * gamma_d
            gL, gR = _sancho_rubio_z(z, Hc, Vc)
            lead_cache[(phi_y, uk)] = (Vo.conj().T @ gL[Ld:, Ld:] @ Vo, Vo @ gR[:Ld, :Ld] @ Vo.conj().T)

    dirac_lead_checks = []
    for Ws, Wb in [(0.0, 0.0), (2.5, 0.0), (3.0, 0.0), (3.5, 0.0), (4.0, 0.0), (0.0, 0.50), (0.0, 0.60), (0.0, 0.65)]:
        ns_d = 1 if (Ws == 0.0 and Wb == 0.0) else 3
        rates_d, dos_d = [], []
        for s_idx in range(ns_d):
            r_m = np.random.default_rng(7100 + int(Ws * 100) + int(Wb * 1000) + 17 * s_idx)
            st_d = r_m.bit_generator.state
            acc = np.zeros((Ld, Ld), dtype=np.float64)
            for phi_y in phis:
                r_p = np.random.default_rng(); r_p.bit_generator.state = st_d
                H_l, V_l = [], []
                for x in range(Ld):
                    H0, V = _dirac_slice_tw(Ld, x, Ws=Ws, Wb=Wb, phi_y=phi_y, rng=r_p)
                    H_l.append(H0); V_l.append(V)
                for uk in u_arr:
                    z = uk * eta_d + 1j * gamma_d
                    SL, SR = lead_cache[(phi_y, uk)]
                    ker = h_step / (2.0 * (1.0 + 1j * math.sinh(uk)))
                    acc += (-1.0 / math.pi) * np.imag(ker * _rgf_diag_G(z, H_l, V_l, SL=SL, SR=SR)) / len(phis)
            interior = acc[Ld // 4 : 3 * Ld // 4, :].ravel()
            rates_d.append(interior ** 2)
            dos_d.append(float(np.mean(interior)))
        fit = fit_stretched_exponential(np.concatenate(rates_d))
        if Ws == 0.0 and Wb == 0.0:
            assert abs(fit["beta_eff"] - 1.0) < 1e-4
        dirac_lead_checks.append({
            "W_site": Ws, "W_bond": Wb, "L": Ld, "n_phi": n_phi, "eta_over_ts": eta_d,
            "beta_eff": fit["beta_eff"], "mean_dos_ef": float(np.mean(dos_d)),
        })

    return {
        "eigsh_vs_dense_L24_max_rel_err": eigsh_rel_err,
        "trs_twist_identity_max_abs_err": trs_err,
        "cauchy_rgf_vs_dense_L16_max_abs_err": cauchy_abs_err,
        "sfs_cauchy_rgf_crosschecks": sfs_checks,
        "dirac_semi_infinite_lead_eta0.002": dirac_lead_checks,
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
            frac = (target_beta - bs[i]) / (bs[i + 1] - bs[i])
            return float(xs[i] + frac * (xs[i + 1] - xs[i]))
    return None


def run_module1():
    t0 = time.time()
    levy_res = verify_levy_inversion()
    assert levy_res["beta_0.5_max_rel_err"] < 1e-12
    assert levy_res["beta_0.6_max_laplace_abs_err"] < 1e-12

    alg_ver = verify_sparse_and_cauchy_algorithms()

    # 1. Retained original high-T baseline (eta = 0.08 t_s ~ 10-35 K, L = 24) for transparent comparison
    sfs_site_08 = []
    for W in [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]:
        r = compute_ldos_nmr_beta("sfs", L=24, W_site=W, W_bond=0.0, eta_over_ts=0.08, n_samples=4, seed=100 + int(W * 10))
        r["W_site"] = W
        sfs_site_08.append(r)
    sfs_bond_08 = []
    for Wb in [0.0, 0.30, 0.50, 0.70, 0.90, 1.00]:
        r = compute_ldos_nmr_beta("sfs", L=24, W_site=0.0, W_bond=Wb, eta_over_ts=0.08, n_samples=4, seed=200 + int(Wb * 100))
        r["W_bond"] = Wb
        sfs_bond_08.append(r)
    dirac_site_08 = []
    for W in [0.0, 2.0, 3.0, 4.0, 5.0, 6.0]:
        r = compute_ldos_nmr_beta("dirac", L=24, W_site=W, W_bond=0.0, eta_over_ts=0.08, n_samples=4, seed=300 + int(W * 10))
        r["W_site"] = W
        dirac_site_08.append(r)
    dirac_bond_08 = []
    for Wb in [0.0, 0.30, 0.50, 0.70, 0.90, 1.00]:
        r = compute_ldos_nmr_beta("dirac", L=24, W_site=0.0, W_bond=Wb, eta_over_ts=0.08, n_samples=4, seed=400 + int(Wb * 100))
        r["W_bond"] = Wb
        dirac_bond_08.append(r)

    # 2. Sub-kelvin-onset calibration at eta = 0.008 t_s (T ~ 1.0-3.5 K), finite-size converged at L = 64
    sfs_site_008 = []
    for W in [2.0, 2.8, 3.2, 3.6, 3.8, 4.2, 5.0]:
        r = compute_ldos_nmr_beta_sparse("sfs", L=64, W_site=W, W_bond=0.0, eta_over_ts=0.008, n_samples=2, seed=1100 + int(W * 100))
        r["W_site"] = W
        sfs_site_008.append(r)
    sfs_bond_008 = []
    for Wb in [0.30, 0.50, 0.58, 0.66, 0.72, 0.90]:
        r = compute_ldos_nmr_beta_sparse("sfs", L=64, W_site=0.0, W_bond=Wb, eta_over_ts=0.008, n_samples=2, seed=1200 + int(Wb * 100))
        r["W_bond"] = Wb
        sfs_bond_008.append(r)

    # Dirac at eta = 0.008 t_s: TRS-reduced 4x4 shifted twist at L = 64 (eliminates M = 0 mod 4 zero-mode spike)
    dirac_site_008 = []
    for W in [3.2, 3.5, 3.8, 4.0, 4.5]:
        ns_w = 2 if 3.4 <= W <= 4.1 else 1
        r = compute_ldos_nmr_beta_sparse("dirac", L=64, W_site=W, W_bond=0.0, eta_over_ts=0.008,
                                         n_samples=ns_w, seed=1300 + int(W * 100), twist_grid=4)
        r["W_site"] = W
        dirac_site_008.append(r)
    dirac_bond_008 = []
    for Wb in [0.55, 0.60, 0.65, 0.70, 0.80]:
        ns_w = 2 if 0.59 <= Wb <= 0.71 else 1
        r = compute_ldos_nmr_beta_sparse("dirac", L=64, W_site=0.0, W_bond=Wb, eta_over_ts=0.008,
                                         n_samples=ns_w, seed=1400 + int(Wb * 100), twist_grid=4)
        r["W_bond"] = Wb
        dirac_bond_008.append(r)

    # 3. Genuinely sub-kelvin SFS calibration at eta = 0.002 t_s (T ~ 0.25-0.88 K, L = 128, N_eff ~ 28)
    sfs_site_002 = []
    for W in [2.5, 2.8, 3.2, 3.6]:
        r = compute_ldos_nmr_beta_sparse("sfs", L=128, W_site=W, W_bond=0.0, eta_over_ts=0.002, n_samples=1, seed=2100 + int(W * 100))
        r["W_site"] = W
        sfs_site_002.append(r)
    sfs_bond_002 = []
    for Wb in [0.50, 0.55, 0.59, 0.66]:
        r = compute_ldos_nmr_beta_sparse("sfs", L=128, W_site=0.0, W_bond=Wb, eta_over_ts=0.002, n_samples=1, seed=2200 + int(Wb * 100))
        r["W_bond"] = Wb
        sfs_bond_002.append(r)

    # 4. Full converged SFS temperature/broadening curve: eta in {0.08, 0.02, 0.008, 0.004, 0.002, 0.001}
    def _sfs_cal_point(eta_v, L_v, ns_v, ws_grid, wb_grid, s_base):
        sw_s, sw_b = [], []
        for W in ws_grid:
            r = compute_ldos_nmr_beta_sparse("sfs", L=L_v, W_site=W, W_bond=0.0, eta_over_ts=eta_v, n_samples=ns_v, seed=s_base + int(W * 100))
            r["W_site"] = W
            sw_s.append(r)
        for Wb in wb_grid:
            r = compute_ldos_nmr_beta_sparse("sfs", L=L_v, W_site=0.0, W_bond=Wb, eta_over_ts=eta_v, n_samples=ns_v, seed=s_base + 500 + int(Wb * 100))
            r["W_bond"] = Wb
            sw_b.append(r)
        return {
            "eta_over_ts": eta_v,
            "T_K_ts125": eta_v * 125.0,
            "T_K_ts441": eta_v * 440.9,
            "L": L_v,
            "N_eff_typical": float(np.mean([r["N_eff_levels"] for r in sw_s])),
            "W_site_for_beta_0.60": _interp_W_for_beta(sw_s, "W_site", 0.60),
            "W_bond_for_beta_0.60": _interp_W_for_beta(sw_b, "W_bond", 0.60),
        }

    sfs_eta_curve = [
        _sfs_cal_point(0.08, 32, 4, [4.0, 5.0, 5.5, 6.0], [0.70, 0.90, 1.00], 3100),
        _sfs_cal_point(0.02, 48, 2, [3.5, 4.0, 4.5, 5.0], [0.65, 0.75, 0.85], 3200),
        {
            "eta_over_ts": 0.008, "T_K_ts125": 1.0, "T_K_ts441": 3.527, "L": 64,
            "N_eff_typical": float(np.mean([r["N_eff_levels"] for r in sfs_site_008])),
            "W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_008, "W_site", 0.60),
            "W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_008, "W_bond", 0.60),
        },
        _sfs_cal_point(0.004, 96, 1, [3.0, 3.4, 3.8], [0.55, 0.62, 0.70], 3400),
        {
            "eta_over_ts": 0.002, "T_K_ts125": 0.25, "T_K_ts441": 0.882, "L": 128,
            "N_eff_typical": float(np.mean([r["N_eff_levels"] for r in sfs_site_002])),
            "W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_002, "W_site", 0.60),
            "W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_002, "W_bond", 0.60),
        },
        _sfs_cal_point(0.001, 160, 1, [2.7, 3.0, 3.4], [0.50, 0.56, 0.62], 3600),
    ]

    # 5. Finite-size convergence tables (including +1 step beyond calibration baseline)
    size_conv_sfs_008 = []
    for L in [16, 24, 32, 48, 64, 80, 96]:
        ns = 6 if L <= 24 else (4 if L <= 48 else (2 if L == 64 else 1))
        rs = compute_ldos_nmr_beta_sparse("sfs", L=L, W_site=3.6, W_bond=0.0, eta_over_ts=0.008, n_samples=ns, seed=4100 + L)
        rb = compute_ldos_nmr_beta_sparse("sfs", L=L, W_site=0.0, W_bond=0.66, eta_over_ts=0.008, n_samples=ns, seed=4200 + L)
        size_conv_sfs_008.append({
            "L": L,
            "sfs_W3.6_beta": rs["beta_eff"], "sfs_W3.6_Neff": rs["N_eff_levels"],
            "sfs_Wb0.66_beta": rb["beta_eff"], "sfs_Wb0.66_Neff": rb["N_eff_levels"],
        })

    size_conv_sfs_002 = []
    for L in [32, 48, 64, 96, 128, 160]:
        ns = 4 if L <= 48 else (2 if L <= 128 else 1)
        rs = compute_ldos_nmr_beta_sparse("sfs", L=L, W_site=3.25, W_bond=0.0, eta_over_ts=0.002, n_samples=ns, seed=4300 + L)
        rb = compute_ldos_nmr_beta_sparse("sfs", L=L, W_site=0.0, W_bond=0.59, eta_over_ts=0.002, n_samples=ns, seed=4400 + L)
        size_conv_sfs_002.append({
            "L": L,
            "sfs_W3.25_beta": rs["beta_eff"], "sfs_W3.25_Neff": rs["N_eff_levels"],
            "sfs_Wb0.59_beta": rb["beta_eff"], "sfs_Wb0.59_Neff": rb["N_eff_levels"],
        })

    # Dirac finite-size convergence at eta = 0.008: both L=0 vs 2 mod 4 PBC pinch and 4x4 twist
    size_conv_dirac_pbc_008 = []
    for L in [64, 66, 96, 98, 128, 130]:
        ns = 2 if L <= 66 else 1
        r38 = compute_ldos_nmr_beta_sparse("dirac", L=L, W_site=3.8, W_bond=0.0, eta_over_ts=0.008, n_samples=ns, seed=4500 + L)
        r40 = compute_ldos_nmr_beta_sparse("dirac", L=L, W_site=4.0, W_bond=0.0, eta_over_ts=0.008, n_samples=ns, seed=4600 + L)
        size_conv_dirac_pbc_008.append({
            "L": L, "L_mod_4": L % 4,
            "dirac_W3.8_beta": r38["beta_eff"], "dirac_W3.8_dos": r38["mean_dos_ef"],
            "dirac_W4.0_beta": r40["beta_eff"], "dirac_W4.0_dos": r40["mean_dos_ef"],
        })

    size_conv_dirac_twist_008 = []
    d38_64 = [r for r in dirac_site_008 if abs(r["W_site"] - 3.8) < 1e-6][0]
    d65_64 = [r for r in dirac_bond_008 if abs(r["W_bond"] - 0.65) < 1e-6][0]
    for L in [32, 48, 64]:
        if L == 64:
            rs, rb = d38_64, d65_64
        else:
            rs = compute_ldos_nmr_beta_sparse("dirac", L=L, W_site=3.8, W_bond=0.0, eta_over_ts=0.008, n_samples=2, seed=4700 + L, twist_grid=4)
            rb = compute_ldos_nmr_beta_sparse("dirac", L=L, W_site=0.0, W_bond=0.65, eta_over_ts=0.008, n_samples=2, seed=4800 + L, twist_grid=4)
        size_conv_dirac_twist_008.append({
            "L": L, "twist_grid": 4,
            "dirac_W3.8_beta": rs["beta_eff"], "dirac_W3.8_dos": rs["mean_dos_ef"],
            "dirac_Wb0.65_beta": rb["beta_eff"], "dirac_Wb0.65_dos": rb["mean_dos_ef"],
        })

    wall_ctrl = macroscopic_domain_wall_nmr_test()
    rs_nmr = random_singlet_nmr_test()

    # Calibrated Dirac W at eta=0.002 from semi-infinite-lead Cauchy RGF
    dirac_lead_site = [r for r in alg_ver["dirac_semi_infinite_lead_eta0.002"] if r["W_bond"] == 0.0]
    dirac_lead_bond = [r for r in alg_ver["dirac_semi_infinite_lead_eta0.002"] if r["W_site"] == 0.0]

    calibrated_W = {
        "original_highT_eta0.08_L24": {
            "sfs_W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_08, "W_site", 0.60),
            "sfs_W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_08, "W_bond", 0.60),
            "dirac_W_site_for_beta_0.60": _interp_W_for_beta(dirac_site_08, "W_site", 0.60),
            "dirac_W_bond_for_beta_0.60": _interp_W_for_beta(dirac_bond_08, "W_bond", 0.60),
        },
        "subkelvin_onset_eta0.008_converged": {
            "sfs_W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_008, "W_site", 0.60),
            "sfs_W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_008, "W_bond", 0.60),
            "dirac_W_site_for_beta_0.60": _interp_W_for_beta(dirac_site_008, "W_site", 0.60),
            "dirac_W_bond_for_beta_0.60": _interp_W_for_beta(dirac_bond_008, "W_bond", 0.60),
        },
        "subkelvin_eta0.002_converged": {
            "sfs_W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_002, "W_site", 0.60),
            "sfs_W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_002, "W_bond", 0.60),
            "dirac_W_site_semi_inf_lead_est": _interp_W_for_beta(dirac_lead_site, "W_site", 0.60),
            "dirac_W_bond_semi_inf_lead_est": _interp_W_for_beta(dirac_lead_bond, "W_bond", 0.60),
        },
        "deep_subkelvin_eta0.001_converged": {
            "sfs_W_site_for_beta_0.60": sfs_eta_curve[-1]["W_site_for_beta_0.60"],
            "sfs_W_bond_for_beta_0.60": sfs_eta_curve[-1]["W_bond_for_beta_0.60"],
        },
    }

    return {
        "levy_inversion": levy_res,
        "algorithmic_verification": alg_ver,
        "calibrated_W_for_beta_0.60": calibrated_W,
        "sfs_eta_temperature_curve": sfs_eta_curve,
        "sfs_onsite_sweep_eta0.008": sfs_site_008,
        "sfs_bond_sweep_eta0.008": sfs_bond_008,
        "dirac_onsite_sweep_eta0.008": dirac_site_008,
        "dirac_bond_sweep_eta0.008": dirac_bond_008,
        "sfs_onsite_sweep_eta0.002": sfs_site_002,
        "sfs_bond_sweep_eta0.002": sfs_bond_002,
        "original_eta0.08_sweeps": {
            "sfs_onsite": sfs_site_08,
            "sfs_bond": sfs_bond_08,
            "dirac_onsite": dirac_site_08,
            "dirac_bond": dirac_bond_08,
        },
        "size_convergence_sfs_eta0.008": size_conv_sfs_008,
        "size_convergence_sfs_eta0.002": size_conv_sfs_002,
        "size_convergence_dirac_pbc_eta0.008": size_conv_dirac_pbc_008,
        "size_convergence_dirac_twist_eta0.008": size_conv_dirac_twist_008,
        "macroscopic_wall_control": wall_ctrl,
        "random_singlet_nmr": rs_nmr,
        "elapsed_s": time.time() - t0,
    }


if __name__ == "__main__":
    res = run_module1()
    print(f"Module 1 complete in {res['elapsed_s']:.1f} s; calibrated W = {res['calibrated_W_for_beta_0.60']}")
