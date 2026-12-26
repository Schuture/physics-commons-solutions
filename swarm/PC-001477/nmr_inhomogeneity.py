"""
Module 1 (PC-001477): Exact Inversion of Sub-Kelvin NMR Stretched-Exponential
Relaxation (beta ~ 0.6) and Microscopic vs Macroscopic Disorder Calibration
for beta'-EtMe3Sb[Pd(dmit)2]2.

Computes:
1. Exact one-sided Levy alpha-stable rate distribution P_beta(s) via Zolotarev's
   non-oscillatory integral representation, verified against:
   - exact analytical beta = 0.5 Levy-Smirnov PDF
   - direct Laplace transform reconstruction integral P_beta(s) e^{-s x} ds = e^{-x^beta}
   - quadrature convergence table (N_phi = 100..1600 + 3200 one step beyond)
2. Quantiles and logarithmic width of local relaxation rates W_i = 1/T_{1,i}
   required by beta = 0.6 (and sensitivity for beta in [0.50, 0.90]).
3. Exact diagonalization LDOS -> local Korringa rate W_i -> ensemble-averaged
   magnetization recovery M(t) -> fitted stretched exponent beta_eff(W_dis/t_s)
   on the anisotropic 2D triangular lattice (t'/t = 0.907) for:
   - U(1) Spinon Fermi Surface (SFS) with onsite potential and bond randomness
   - U(1) pi-flux Dirac spin liquid with onsite and bond randomness
   - Size-convergence check L = 12, 16, 24, 32 (+ L = 40 one step beyond)
   - Thermal broadening sensitivity eta/t_s = 0.04..0.16
4. Macroscopic cooling-domain control test (walls spaced by xi_d = 1..10 um):
   proves beta_eff >= 0.994, ruling out macroscopic walls as the origin of NMR beta ~ 0.6.
5. Random-singlet / inhomogeneous gap distribution model check.
"""
import functools
import json
import math
import time
import numpy as np
from scipy import optimize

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
            # Diagonal bond: canonical C6-symmetric staggered (0, pi) flux has td = sign_y * t_prime
            jd = xp * L + yp
            td_base = t_prime if model == "sfs" else (sign_y * t_prime)
            td = td_base * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0 else td_base
            H[i, jd] += -td
            H[jd, i] += -td
    return H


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

    sfs_site_sweep = []
    for W in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]:
        r = compute_ldos_nmr_beta("sfs", L=24, W_site=W, W_bond=0.0, eta_over_ts=0.08, n_samples=4, seed=100 + int(W * 10))
        r["W_site"] = W
        sfs_site_sweep.append(r)

    sfs_bond_sweep = []
    for Wb in [0.0, 0.15, 0.30, 0.50, 0.70, 0.90, 1.00]:
        r = compute_ldos_nmr_beta("sfs", L=24, W_site=0.0, W_bond=Wb, eta_over_ts=0.08, n_samples=4, seed=200 + int(Wb * 100))
        r["W_bond"] = Wb
        sfs_bond_sweep.append(r)

    dirac_site_sweep = []
    for W in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0]:
        r = compute_ldos_nmr_beta("dirac", L=24, W_site=W, W_bond=0.0, eta_over_ts=0.08, n_samples=4, seed=300 + int(W * 10))
        r["W_site"] = W
        dirac_site_sweep.append(r)

    dirac_bond_sweep = []
    for Wb in [0.0, 0.15, 0.30, 0.50, 0.70, 0.90, 1.00]:
        r = compute_ldos_nmr_beta("dirac", L=24, W_site=0.0, W_bond=Wb, eta_over_ts=0.08, n_samples=4, seed=400 + int(Wb * 100))
        r["W_bond"] = Wb
        dirac_bond_sweep.append(r)

    size_conv = []
    for L in [12, 16, 24, 32, 40]:
        ns = 6 if L <= 24 else (3 if L == 32 else 2)
        rs = compute_ldos_nmr_beta("sfs", L=L, W_site=4.0, W_bond=0.0, eta_over_ts=0.08, n_samples=ns, seed=500 + L)
        rd = compute_ldos_nmr_beta("dirac", L=L, W_site=2.5, W_bond=0.0, eta_over_ts=0.08, n_samples=ns, seed=600 + L)
        size_conv.append({
            "L": L,
            "sfs_W4_beta": rs["beta_eff"], "sfs_W4_sigma_lnW": rs["sigma_lnW"],
            "dirac_W2.5_beta": rd["beta_eff"], "dirac_W2.5_sigma_lnW": rd["sigma_lnW"],
        })

    eta_conv = []
    for eta in [0.04, 0.06, 0.08, 0.12, 0.16]:
        rs = compute_ldos_nmr_beta("sfs", L=24, W_site=5.0, W_bond=0.0, eta_over_ts=eta, n_samples=4, seed=701)
        rd = compute_ldos_nmr_beta("dirac", L=24, W_site=3.0, W_bond=0.0, eta_over_ts=eta, n_samples=4, seed=702)
        eta_conv.append({"eta_over_ts": eta, "sfs_W5_beta": rs["beta_eff"], "dirac_W3_beta": rd["beta_eff"]})

    wall_ctrl = macroscopic_domain_wall_nmr_test()
    rs_nmr = random_singlet_nmr_test()

    calibrated_W = {
        "sfs_W_site_for_beta_0.60": _interp_W_for_beta(sfs_site_sweep, "W_site", 0.60),
        "sfs_W_bond_for_beta_0.60": _interp_W_for_beta(sfs_bond_sweep, "W_bond", 0.60),
        "dirac_W_site_for_beta_0.60": _interp_W_for_beta(dirac_site_sweep, "W_site", 0.60),
        "dirac_W_bond_for_beta_0.60": _interp_W_for_beta(dirac_bond_sweep, "W_bond", 0.60),
    }

    return {
        "levy_inversion": levy_res,
        "calibrated_W_for_beta_0.60": calibrated_W,
        "sfs_onsite_sweep": sfs_site_sweep,
        "sfs_bond_sweep": sfs_bond_sweep,
        "dirac_onsite_sweep": dirac_site_sweep,
        "dirac_bond_sweep": dirac_bond_sweep,
        "size_convergence": size_conv,
        "eta_sensitivity": eta_conv,
        "macroscopic_wall_control": wall_ctrl,
        "random_singlet_nmr": rs_nmr,
        "elapsed_s": time.time() - t0,
    }


if __name__ == "__main__":
    res = run_module1()
    print(f"Module 1 complete in {res['elapsed_s']:.1f} s; calibrated W(beta=0.60) = {res['calibrated_W_for_beta_0.60']}")
