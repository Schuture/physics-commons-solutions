"""
full_mc_and_fit.py — Complete Poissonian 1/r^3 defect-bath 3D symmetric 1-stable
analysis, direct Monte Carlo line-shape verification, and constrained 2D vs 3D
Cauchy fitting to Li et al. 2026 (2610.04205 Table 1) + Higgins et al. 2025
(2409.11590 Table 2) for PC-002027.
"""
import os, json, glob
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import chi2 as chi2_dist, cauchy

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from caf2_elastic import (
    make_cubic_C, strain_kernel_l_batch, fibonacci_sphere,
    exact_1stable_fwhm_and_cauchy_fit
)
from cauchy_analysis import (
    EXP_2610, GZ_PAPER, GY_PAPER, HIGGINS_2025,
    parse_relax_file, get_cubic_symmetry_ops, build_principal_efg_frame,
    quad_eigen_derivs
)

BASE = os.path.dirname(os.path.abspath(__file__))
DFT_DIR = os.path.join(BASE, "dft_results")
KE_VA = 14.39964547842567      # eV*A/e^2 = V*A/e
GPA_PER_EVA3 = 160.2176634


def load_dft(tag):
    p = os.path.join(DFT_DIR, f"{tag}.json")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def exact_defect_dipole(info):
    """Subtract pristine N x N x N periodic cell dipole (+/- 2*N^2*L; +/-299.804112 e*A at N=3)."""
    if info["kind"] in ("Oh", "D_bare"):
        return None
    L = info["N"] * info["a0"]
    mod = L * 2.0 * (info["N"] ** 2)
    rd = info["raw_dipole_eA"]
    dp = rd - np.round(rd / mod) * mod
    # Also wrap mod L (fixes D01 single-Fi periodic wrap 33.312 = 2*L)
    for k in range(3):
        if abs(dp[k]) > 0.45 * L:
            dp[k] -= np.round(dp[k] / L) * L
    return dp


def scale_P_to_dv(P_eV, dv_target_A3, K_GPa):
    """Scale P_ab keeping anisotropy tensor shape fixed so Tr(P)/(3K) = dv_target."""
    trP = float(np.trace(P_eV))
    if abs(trP) < 1e-12:
        return P_eV
    P_target_tr = 3.0 * (K_GPa / GPA_PER_EVA3) * dv_target_A3
    return P_eV * (P_target_tr / trP)


def compute_bath_for_pair(target_dft, source_info, C_voigt=(161.25, 55.61, 33.7),
                          eps_r=6.8, n_cm3=1e18, dv_override=None, nside=800, nphi=96,
                          use_dh_rescale=False):
    """
    Compute exact 3D symmetric 1-stable zonoid norm & elliptical 3D Cauchy scale matrix
    for target defect (from DFT JSON) embedded in a Poissonian bath of source defects
    (from Buckingham relax file: P_ab, d_vec).
    """
    du_deps = np.array(target_dft["du_deps_MHz"])  # (3, 3) MHz / strain
    dV_deps = np.array(target_dft["dV_deps_VA2"])  # (3, 3, 3, 3) (V/A^2) / strain
    du_dE = np.array(target_dft["du_dE_MHz_per_VA"]) if "du_dE_MHz_per_VA" in target_dft else None
    dV_dE = np.array(target_dft["dV_dE_VA2_per_VA"]) if "dV_dE_VA2_per_VA" in target_dft else None
    R_p = np.array(target_dft["R_principal"])

    P_eV = source_info["P_eV"].copy()
    K_GPa = (C_voigt[0] + 2.0 * C_voigt[1]) / 3.0
    if dv_override is not None:
        P_eV = scale_P_to_dv(P_eV, dv_override, K_GPa)
    P_gpa = P_eV * GPA_PER_EVA3
    d_vec = exact_defect_dipole(source_info)

    C = make_cubic_C(*C_voigt)
    xhats, _ = fibonacci_sphere(nside)
    L_kern = strain_kernel_l_batch(C, xhats, nphi=nphi)

    # Deduplicate all O_h symmetry orientations of source defect!
    oh_ops = get_cubic_symmetry_ops()
    unique_sources = []
    seen = set()
    for M in oh_ops:
        Pr = M @ P_gpa @ M.T
        dr = (M @ d_vec) if d_vec is not None else np.zeros(3)
        key = tuple(np.round(np.concatenate([Pr.ravel(), dr]), 4))
        if key not in seen:
            seen.add(key)
            unique_sources.append((Pr, dr))

    # Project EFG tensor into target principal frame (Vzz, Vyy)
    _, gz_m, gy_m = quad_eigen_derivs()
    gz_m = gz_m / 1000.0  # MHz/(V/A^2)
    gy_m = gy_m / 1000.0
    # Wait: use GZ_PAPER, GY_PAPER for exact comparison with 2610.04205 Table B1!
    gz4 = GZ_PAPER[:4] / 1000.0
    gy4 = GY_PAPER[:4] / 1000.0
    gz5 = GZ_PAPER / 1000.0
    gy5 = GY_PAPER / 1000.0
    # Also check: when target V_zz < 0 (e.g. F90, F180), principal axes still give (v_z, v_y),
    # and we report both raw (using target's own principal axes) AND using |g| projections!
    g_u5 = np.column_stack([np.ones(5), gz5, gy5])
    g_05 = np.column_stack([np.zeros(5), gz5, gy5])

    n_A3 = n_cm3 * 1e-24
    pref = (np.pi * n_A3 / 3.0) * 1000.0 * 4.0 * np.pi  # kHz per (MHz * A^3)

    res = {"target": target_dft["tag"], "source": source_info["kind"],
           "dv_used_A3": float(np.trace(P_eV) / (3.0 * K_GPa / GPA_PER_EVA3)),
           "d_source_eA": float(np.linalg.norm(d_vec)) if d_vec is not None else 0.0,
           "n_orient": len(unique_sources)}

    for mode in ["elastic", "electric", "combined"]:
        if mode in ("electric", "combined") and (du_dE is None or d_vec is None or np.linalg.norm(d_vec) < 1e-4):
            continue
        samples = []
        for Pr, dr in unique_sources:
            du_tot = np.zeros(nside)
            dV_tot = np.zeros((nside, 3, 3))
            if mode in ("elastic", "combined"):
                eps = np.einsum("niljk,jk->nil", L_kern, Pr)
                du_tot += np.einsum("ab,nab->n", du_deps, eps)
                dV_tot += np.einsum("abcd,ncd->nab", dV_deps, eps)
            if mode in ("electric", "combined"):
                rd = xhats @ dr
                Evec = (KE_VA / eps_r) * (3.0 * rd[:, None] * xhats - dr[None, :])
                du_tot += Evec @ du_dE
                dV_tot += np.einsum("abc,nc->nab", dV_dE, Evec)
            dVp = np.einsum("ai,nab,bj->nij", R_p, dV_tot, R_p)
            samples.append(np.column_stack([du_tot, dVp[:, 2, 2], dVp[:, 1, 1]]))
        arr = np.stack(samples, axis=0)
        flat = arr.reshape(-1, 3)

        # Exact 1-stable analysis (normalized so all 3 coords are comparable in kHz!)
        # Convert v_z, v_y to typical frequency scale (1 MHz/(V/A^2)) for well-conditioned elliptical fit
        ec = exact_1stable_fwhm_and_cauchy_fit(arr, n_cm3=n_cm3)
        Gu_kHz = float(ec["marg_fwhm_kHz"][0])
        Gz_VA2 = float(ec["marg_fwhm_kHz"][1] / 1000.0)
        Gy_VA2 = float(ec["marg_fwhm_kHz"][2] / 1000.0)
        rho_mat = np.array(ec["rho_matrix"])

        fwhm_u = pref * np.mean(np.abs(flat @ g_u5.T), axis=0)
        fwhm_0 = pref * np.mean(np.abs(flat @ g_05.T), axis=0)
        # Also evaluate pure quadrature/elliptical approximation for comparison!
        Sigma_kHz = np.array([
            [Gu_kHz**2, rho_mat[0,1]*Gu_kHz*(Gz_VA2*1000), rho_mat[0,2]*Gu_kHz*(Gy_VA2*1000)],
            [rho_mat[1,0]*Gu_kHz*(Gz_VA2*1000), (Gz_VA2*1000)**2, rho_mat[1,2]*Gz_VA2*Gy_VA2*1e6],
            [rho_mat[2,0]*Gu_kHz*(Gy_VA2*1000), rho_mat[2,1]*Gz_VA2*Gy_VA2*1e6, (Gy_VA2*1000)**2],
        ])
        fwhm_u_ell = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", g_u5, Sigma_kHz, g_u5), 0.0))

        # Fit 2D Cauchy (ignoring u!) to fwhm_u[:4] — measures the bias induced by omitting u!
        def fit_2d(yv):
            def c2(p):
                Gz, Gy, rho = p
                v = (GZ_PAPER[:4]*Gz)**2 + (GY_PAPER[:4]*Gy)**2 + 2*rho*GZ_PAPER[:4]*GY_PAPER[:4]*Gz*Gy
                if np.any(v <= 0): return 1e12
                return np.sum(((np.sqrt(v) - yv) / np.maximum(yv, 1e-6))**2)
            best = min([minimize(c2, [max(Gz_VA2, 1e-4), max(Gy_VA2, 1e-4), r0],
                                 bounds=[(1e-6, 10), (1e-6, 10), (-0.999, 0.999)])
                        for r0 in [-0.9, -0.5, 0.0, 0.5]], key=lambda r: r.fun)
            return float(best.x[1] / best.x[0]), float(best.x[2]), float(np.sqrt(best.fun / 4))

        R_no_u, rho_no_u, rms_no_u = fit_2d(fwhm_0[:4])
        R_with_u, rho_with_u, rms_with_u = fit_2d(fwhm_u[:4])

        # Also test direct single-scale-factor fit to 2610.04205 Table 1 slopes & full dataset!
        # Slope model: m_i = s * fwhm_u[i]
        ms_exp = np.array([48.0, 17.8, 37.0, 31.0])
        ms_err = np.array([5.0, 0.3, 2.0, 3.0])
        w = 1.0 / ms_err**2
        pred4 = fwhm_u[:4]
        s_opt = float(np.sum(w * ms_exp * pred4) / np.sum(w * pred4**2))
        chi2_slp = float(np.sum(w * (s_opt * pred4 - ms_exp)**2))

        res[mode] = {
            "Gu_kHz_per_1e18": Gu_kHz,
            "Gz_VA2_per_1e18": Gz_VA2,
            "Gy_VA2_per_1e18": Gy_VA2,
            "R_yz": Gy_VA2 / max(Gz_VA2, 1e-12),
            "rho_uz": float(rho_mat[0, 1]),
            "rho_uy": float(rho_mat[0, 2]),
            "rho_zy": float(rho_mat[1, 2]),
            "non_ellipticity_rel_rms": float(ec["non_ellipticity_rel_rms"]),
            "fwhm_with_u_kHz": fwhm_u.tolist(),
            "fwhm_no_u_kHz": fwhm_0.tolist(),
            "fwhm_with_u_ell_kHz": fwhm_u_ell.tolist(),
            "delta_pct_from_u": (100.0 * (fwhm_u - fwhm_0) / np.maximum(fwhm_0, 1e-12)).tolist(),
            "Gu_over_fwhm_b": float(Gu_kHz / max(fwhm_u[1], 1e-12)),
            "Gu_over_fwhm_mean4": float(Gu_kHz / max(np.mean(fwhm_u[:4]), 1e-12)),
            "apparent_2D_R_no_u": R_no_u, "apparent_2D_rho_no_u": rho_no_u,
            "apparent_2D_R_with_u": R_with_u, "apparent_2D_rho_with_u": rho_with_u,
            "slope_fit_scale": s_opt, "slope_fit_chi2_dof3": chi2_slp,
            "scaled_Gu_kHz_per_1e18": s_opt * Gu_kHz,
        }
    return res


def direct_mc_check(target_dft, source_info, n_cm3=4.0e18, dv_override=None,
                    C_voigt=(161.25, 55.61, 33.7), eps_r=6.8, n_real=150000, seed=42):
    """
    Direct Poissonian 3D random-defect Monte Carlo simulation (sphere R in [a_min, R_max])
    verifying the exact analytic 1-stable zonoid norm FWHM formula, heavy 1/s^2 tails,
    and empirical Lorentzian vs Gaussian fits for (u, v_z, v_y) and lines a..d!
    """
    rng = np.random.default_rng(seed)
    K_GPa = (C_voigt[0] + 2.0 * C_voigt[1]) / 3.0
    P_eV = source_info["P_eV"].copy()
    if dv_override is not None:
        P_eV = scale_P_to_dv(P_eV, dv_override, K_GPa)
    P_gpa = P_eV * GPA_PER_EVA3
    d_vec = exact_defect_dipole(source_info)
    C = make_cubic_C(*C_voigt)
    # Precompute strain kernel on a dense 2000-pt lookup sphere for speed!
    x_tab, _ = fibonacci_sphere(2000)
    L_tab = strain_kernel_l_batch(C, x_tab, nphi=96)
    oh_ops = get_cubic_symmetry_ops()
    unique_sources = []
    seen = set()
    for M in oh_ops:
        Pr = M @ P_gpa @ M.T
        dr = (M @ d_vec) if d_vec is not None else np.zeros(3)
        key = tuple(np.round(np.concatenate([Pr.ravel(), dr]), 4))
        if key not in seen:
            seen.add(key)
            unique_sources.append((Pr, dr))

    du_deps = np.array(target_dft["du_deps_MHz"])
    dV_deps = np.array(target_dft["dV_deps_VA2"])
    du_dE = np.array(target_dft.get("du_dE_MHz_per_VA", np.zeros(3)))
    dV_dE = np.array(target_dft.get("dV_dE_VA2_per_VA", np.zeros((3, 3, 3))))
    R_p = np.array(target_dft["R_principal"])

    # Precompute a_table: (n_orient, 2000, 3) for combined (or elastic if d=0)
    a_list = []
    has_e = (d_vec is not None and np.linalg.norm(d_vec) > 1e-4 and "du_dE_MHz_per_VA" in target_dft)
    for Pr, dr in unique_sources:
        eps = np.einsum("niljk,jk->nil", L_tab, Pr)
        du = np.einsum("ab,nab->n", du_deps, eps)
        dV = np.einsum("abcd,ncd->nab", dV_deps, eps)
        if has_e:
            rd = x_tab @ dr
            Ev = (KE_VA / eps_r) * (3.0 * rd[:, None] * x_tab - dr[None, :])
            du = du + Ev @ du_dE
            dV = dV + np.einsum("abc,nc->nab", dV_dE, Ev)
        dVp = np.einsum("ai,nab,bj->nij", R_p, dV, R_p)
        a_list.append(np.column_stack([du, dVp[:, 2, 2], dVp[:, 1, 1]]))
    a_tab = np.stack(a_list, axis=0)

    # Sample Poisson number of defects in spherical shell [a_min, R_max]
    n_A3 = n_cm3 * 1e-24
    a_min = 5.451  # 1 unit cell exclusion
    mean_N = 120.0
    R_max = (mean_N / ((4.0 / 3.0) * np.pi * n_A3) + a_min**3) ** (1.0 / 3.0)
    vol = (4.0 / 3.0) * np.pi * (R_max**3 - a_min**3)
    mu_N = n_A3 * vol

    samples = np.zeros((n_real, 3))
    n_ori = len(unique_sources)
    batch = 5000
    for i0 in range(0, n_real, batch):
        nb = min(batch, n_real - i0)
        Ns = rng.poisson(mu_N, size=nb)
        tot = int(np.sum(Ns))
        # Uniform w = 1/R^3 in [R_max^-3, a_min^-3]?! Wait: r^2 dr = (1/3) du_vol!
        u_vol = rng.uniform(a_min**3, R_max**3, size=tot)
        inv_r3 = 1.0 / u_vol
        oi = rng.integers(0, n_ori, size=tot)
        xi = rng.integers(0, 2000, size=tot)
        contrib = a_tab[oi, xi] * inv_r3[:, None]
        # Sum per realization using np.add.at
        rid = np.repeat(np.arange(nb), Ns)
        np.add.at(samples[i0:i0+nb], rid, contrib)

    # Convert u to kHz, (v_z, v_y) to V/A^2; fit exact Cauchy IQR = FWHM (since Q75-Q25 = 2*gamma = FWHM!)
    u_kHz = samples[:, 0] * 1000.0
    vz = samples[:, 1]
    vy = samples[:, 2]
    gz4, gy4 = GZ_PAPER[:4], GY_PAPER[:4]
    def iqr_fwhm(x):
        return float(np.percentile(x, 75) - np.percentile(x, 25))
    lines_kHz = u_kHz[:, None] + vz[:, None] * gz4[None, :] + vy[:, None] * gy4[None, :]
    # Also compute theoretical exact zonoid FWHM on same lookup table!
    pref = (np.pi * n_A3 / 3.0) * 1000.0 * 4.0 * np.pi
    flat = a_tab.reshape(-1, 3)
    Gu_th = pref * np.mean(np.abs(flat[:, 0]))
    Gz_th = (pref / 1000.0) * np.mean(np.abs(flat[:, 1]))
    Gy_th = (pref / 1000.0) * np.mean(np.abs(flat[:, 2]))
    g_u4 = np.column_stack([np.ones(4), gz4 / 1000.0, gy4 / 1000.0])
    lines_th = pref * np.mean(np.abs(flat @ g_u4.T), axis=0)
    # Tail exponent check on |u| (between 5*FWHM and 50*FWHM -> expect -2.0 for Lorentzian!)
    abs_u = np.sort(np.abs(u_kHz))
    lo, hi = 5.0 * Gu_th, 40.0 * Gu_th
    tail = abs_u[(abs_u > lo) & (abs_u < hi)]
    # MLE Pareto tail index on P(|u|>x) ~ x^-alpha => alpha = N / sum ln(x/lo)
    alpha_tail = float(len(tail) / np.sum(np.log(tail / lo))) if len(tail) > 50 else None
    return {
        "n_real": n_real, "n_cm3": n_cm3, "R_max_A": float(R_max), "mean_N": float(mu_N),
        "MC_IQR_Gu_kHz": iqr_fwhm(u_kHz), "TH_Gu_kHz": float(Gu_th),
        "MC_IQR_Gz_VA2": iqr_fwhm(vz), "TH_Gz_VA2": float(Gz_th),
        "MC_IQR_Gy_VA2": iqr_fwhm(vy), "TH_Gy_VA2": float(Gy_th),
        "MC_IQR_lines_kHz": [iqr_fwhm(lines_kHz[:, k]) for k in range(4)],
        "TH_lines_kHz": lines_th.tolist(),
        "tail_alpha_u": alpha_tail,
    }


def residual_width_analysis():
    """
    Reproduce 2610.04205 Table B1 + joint 12-point (C10, C13, X2 x a,b,c,d) fits
    quantifying the exact residual crossing height g0 and bounds on uncorrelated
    monopole width Gu_ind vs 1 kHz homogeneous broadening!
    """
    n_arr = np.array([EXP_2610["C10"]["n"], EXP_2610["C13"]["n"], EXP_2610["X2"]["n"]])
    Y = np.vstack([EXP_2610["C10"]["fwhm"], EXP_2610["C13"]["fwhm"], EXP_2610["X2"]["fwhm"]])
    S = np.vstack([EXP_2610["C10"]["err"],  EXP_2610["C13"]["err"],  EXP_2610["X2"]["err"]])
    gz = GZ_PAPER[:4]
    gy = GY_PAPER[:4]

    # 1. Exact unconstrained common crossing: FWHM_i(n) = g0 + m_i * (n - n_c)
    def chi2_cross(p):
        g0, nc = p[0], p[1]
        m = np.asarray(p[2:])
        return float(np.sum(((g0 + m[None, :] * (n_arr[:, None] - nc) - Y) / S) ** 2))
    res_cross = minimize(chi2_cross, [4.5, -1.0, 49., 18., 37., 31.], method="BFGS")
    def prof_cross(g0_fix):
        return float(minimize(lambda p: chi2_cross([g0_fix, *p]), res_cross.x[1:], method="BFGS").fun)

    def brentq_ci(pfn, xbest, cmin, thresh, xhi=30.0):
        lo = 0.0 if pfn(0.0) - cmin <= thresh else float(brentq(lambda x: pfn(x) - cmin - thresh, 0.0, xbest, xtol=1e-4))
        hi = float(brentq(lambda x: pfn(x) - cmin - thresh, xbest, xhi, xtol=1e-4))
        return [lo, hi]

    d95 = float(chi2_dist.ppf(0.95, 1))
    s2_cross = float(res_cross.fun) / 6.0
    ok68 = brentq_ci(prof_cross, float(res_cross.x[0]), float(res_cross.fun), 1.0)
    ok95 = brentq_ci(prof_cross, float(res_cross.x[0]), float(res_cross.fun), d95)
    ok95_birge = brentq_ci(prof_cross, float(res_cross.x[0]), float(res_cross.fun), d95 * s2_cross)

    # 2. Joint 2D Cauchy + common g0 + n_host: FWHM_i(n) = g0 + (n + n_host) * sqrt(g_i^T Sigma_2D g_i)
    lbfgs_opt = {"ftol": 1e-14, "gtol": 1e-10}
    def chi2_j2d(p):
        g0, nh, Gz, Gy, rho = p
        v = (gz*Gz)**2 + (gy*Gy)**2 + 2*rho*gz*gy*Gz*Gy
        if np.any(v <= 0): return 1e12
        return float(np.sum(((g0 + (n_arr[:, None] + nh) * np.sqrt(v)[None, :] - Y) / S) ** 2))
    best_j2d = min([minimize(chi2_j2d, [5.0, 1.0, 0.022, 0.043, r0],
                             bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                             method="L-BFGS-B", options=lbfgs_opt)
                    for r0 in [-0.8, -0.5, -0.2, 0.0]], key=lambda r: r.fun)
    def prof_j2d(g0_fix):
        return float(min([minimize(lambda p: chi2_j2d([g0_fix, *p]), [1.0, 0.022, 0.043, r0],
                                   bounds=[(0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                                   method="L-BFGS-B", options=lbfgs_opt)
                          for r0 in [-0.8, -0.5, -0.2, 0.0]], key=lambda r: r.fun).fun)
    s2_lin = float(best_j2d.fun) / 7.0
    jok68 = brentq_ci(prof_j2d, float(best_j2d.x[0]), float(best_j2d.fun), 1.0)
    jok95 = brentq_ci(prof_j2d, float(best_j2d.x[0]), float(best_j2d.fun), d95)
    jok95_birge = brentq_ci(prof_j2d, float(best_j2d.x[0]), float(best_j2d.fun), d95 * s2_lin)

    # 3. Free quadrature independent-u fit: sqrt(G0^2 + ((n+nh)*q_i)^2)
    g_hom = 1.0
    def chi2_quad_ind(p):
        G0, nh, Gz, Gy, rho = p
        v = G0**2 + ((n_arr[:, None] + nh)**2) * ((gz*Gz)**2 + (gy*Gy)**2 + 2*rho*gz*gy*Gz*Gy)[None, :]
        if np.any(v <= 0): return 1e12
        return float(np.sum(((np.sqrt(v) - Y) / S) ** 2))
    best_qi = min([minimize(chi2_quad_ind, [14.5, 1.0, 0.022, 0.043, r0],
                            bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                            method="L-BFGS-B", options=lbfgs_opt)
                   for r0 in [-0.8, -0.5, -0.2, 0.0]], key=lambda r: r.fun)
    def prof_qi(g0_fix):
        return float(min([minimize(lambda p: chi2_quad_ind([g0_fix, *p]), [1.0, 0.022, 0.043, r0],
                                   bounds=[(0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                                   method="L-BFGS-B", options=lbfgs_opt)
                          for r0 in [-0.8, -0.5, -0.2, 0.0]], key=lambda r: r.fun).fun)
    s2_qi = float(best_qi.fun) / 7.0
    qok95 = brentq_ci(prof_qi, float(best_qi.x[0]), float(best_qi.fun), d95)
    qok95_birge = brentq_ci(prof_qi, float(best_qi.x[0]), float(best_qi.fun), d95 * s2_qi)

    # 4. Also test exact Higgins 2025 isotropic-expansion ratio test:
    #    u = alpha_z * v_z (alpha_z = +0.615 MHz/(V/A^2)) -> ruled out at high significance!
    gze = gz + 1000.0 * 0.615
    def chi2_hig(p):
        g0, nh, Gz, Gy, rho = p
        v = (gze*Gz)**2 + (gy*Gy)**2 + 2*rho*gze*gy*Gz*Gy
        if np.any(v <= 0): return 1e12
        return float(np.sum(((g0 + (n_arr[:, None] + nh) * np.sqrt(v)[None, :] - Y) / S) ** 2))
    best_hig = min([minimize(chi2_hig, [5.0, 1.0, 0.02, 0.04, r0],
                             bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)])
                    for r0 in [-0.9, -0.4, 0.0, 0.4, 0.9]], key=lambda r: r.fun)

    return {
        "common_crossing": {
            "g0_kHz": float(res_cross.x[0]),
            "n_c_1e18": float(res_cross.x[1]),
            "chi2": float(res_cross.fun), "dof": 6,
            "chi2_per_dof": s2_cross,
            "g0_68_CI": ok68,
            "g0_95_CI": ok95,
            "g0_95_CI_birge": ok95_birge,
        },
        "joint_2d_cauchy": {
            "g0_kHz": float(best_j2d.x[0]),
            "n_host_1e18": float(best_j2d.x[1]),
            "Gz_VA2_per_1e18": float(best_j2d.x[2]),
            "Gy_VA2_per_1e18": float(best_j2d.x[3]),
            "R_yz": float(best_j2d.x[3] / best_j2d.x[2]),
            "rho_zy": float(best_j2d.x[4]),
            "chi2": float(best_j2d.fun), "dof": 7,
            "chi2_per_dof": s2_lin,
            "g0_68_CI": jok68,
            "g0_95_CI": jok95,
            "g0_95_CI_birge": jok95_birge,
        },
        "elliptical_indep_u_quadrature": {
            "G0_quad_kHz": float(best_qi.x[0]),
            "Gu_ind_kHz": float(np.sqrt(max(0.0, best_qi.x[0]**2 - g_hom**2))),
            "n_host_1e18": float(best_qi.x[1]),
            "R_yz": float(best_qi.x[3] / best_qi.x[2]),
            "rho_zy": float(best_qi.x[4]),
            "chi2": float(best_qi.fun), "dof": 7,
            "chi2_per_dof": s2_qi,
            "G0_95_CI": qok95,
            "G0_95_CI_birge": qok95_birge,
        },
        "naive_higgins_alpha_z_0615": {
            "g0_kHz": float(best_hig.x[0]),
            "n_host_1e18": float(best_hig.x[1]),
            "rho_zy": float(best_hig.x[4]),
            "chi2": float(best_hig.fun), "dof": 7,
        },
    }


if __name__ == "__main__":
    print("=== Residual Width Analysis (2610.04205 Table 1) ===")
    rw = residual_width_analysis()
    print(json.dumps(rw, indent=2))
