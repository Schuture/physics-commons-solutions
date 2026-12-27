"""
full_analysis.py — Complete PC-002027 analysis pipeline:
  1. Higgins et al. 2025 (2409.11590 Table 2) thermal-expansion validation across all DFT defects
  2. Exact 2C-SO-X2C convergence & relativistic (2C vs sf-X2C vs NR) summary
  3. Exact anisotropic cubic Green's function + screened electric-dipole 3D symmetric 1-stable
     bath predictions for (u, v_z, v_y) across target x source defect pairs, stiffness tensors,
     elastic-dipole scales, and dr^2 = 0.0097 vs 0.0105(13) fm^2
  4. Direct Poissonian 1/r^3 random-defect Monte Carlo verification (IQRs, Lorentzian 1/s^2 tails,
     and non-ellipticity gap vs 3D elliptical Cauchy)
  5. Constrained 2D vs 3D (elliptical & exact non-elliptical 1-stable) fits to Li et al. 2026
     (2610.04205 Table 1), plus blind prediction for transition e (1/2 -> 3/2)
  6. Profile-likelihood bounds on the monopole share of the ~5 kHz residual width
     (linear Lorentzian, quadrature, and Voigt Gaussian-monopole decompositions)

Writes results_pc002027.json in the script directory.
"""
import os, sys, json, glob
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.special import wofz
from scipy.stats import chi2 as chi2_dist, f as f_dist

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
from full_mc_and_fit import (
    DFT_DIR, BASE, KE_VA, GPA_PER_EVA3,
    load_dft, exact_defect_dipole, scale_P_to_dv
)

OUT_JSON = os.path.join(BASE, "results_pc002027.json")
DR2_GRID = [0.0092, 0.0097, 0.0105, 0.0118]  # 0.0097 (2612.12630); 0.0105(13) (Safronova/Beeks)
DR2_BASE = 0.0097

# CaF2 elastic stiffness tensors (C11, C12, C44) in GPa
STIFFNESS_SETS = {
    "exp_300K": (165.0, 47.0, 33.7),      # Zener A = 0.571
    "exp_150K": (170.0, 46.5, 34.8),      # Zener A = 0.564
    "buck_clamped": (161.265, 55.663, 55.662),  # Zener A = 1.053 (Cauchy relation)
    "buck_relaxed": (161.265, 55.663, 49.086),  # Zener A = 0.930 (Kleinman F-shift)
}

# Li et al. 2026 Table 1 arrays
N_ARR = np.array([EXP_2610["C10"]["n"], EXP_2610["C13"]["n"], EXP_2610["X2"]["n"]])  # 1e18 cm^-3
Y_EXP = np.vstack([EXP_2610["C10"]["fwhm"], EXP_2610["C13"]["fwhm"], EXP_2610["X2"]["fwhm"]])
S_EXP = np.vstack([EXP_2610["C10"]["err"],  EXP_2610["C13"]["err"],  EXP_2610["X2"]["err"]])
GZ4, GY4 = GZ_PAPER[:4], GY_PAPER[:4]
GZ5, GY5 = GZ_PAPER, GY_PAPER


def extract_iso(dft):
    if "iso" in dft:
        return dft["iso"]
    if "iso_from_diag" in dft:
        return dft["iso_from_diag"]
    if "du_deps_MHz" in dft:
        du = np.array(dft["du_deps_MHz"])
        dL = np.array(dft["dL_deps_MHz"])
        dS = np.array(dft["dS_deps_MHz"])
        dV = np.array(dft["dV_deps_VA2"])
        R_p = np.array(dft["R_principal"])
        du_e = float(np.trace(du) / 3.0)
        dL_e = float(np.trace(dL) / 3.0)
        dS_e = float(np.trace(dS) / 3.0)
        dV_e = (dV[:, :, 0, 0] + dV[:, :, 1, 1] + dV[:, :, 2, 2]) / 3.0
        dVp = R_p.T @ dV_e @ R_p
        dvz, dvy = float(dVp[2, 2]), float(dVp[1, 1])
        return {
            "du_dEpsV_MHz": du_e, "dL_dEpsV_MHz": dL_e, "dS_dEpsV_MHz": dS_e,
            "dVzz_dEpsV_VA2": dvz, "dVyy_dEpsV_VA2": dvy,
            "du_over_dVzz": float(du_e / dvz) if abs(dvz) > 1e-6 else None,
            "dVyy_over_dVzz": float(dvy / dvz) if abs(dvz) > 1e-6 else None,
        }
    return None


def compute_higgins_table(dfts):
    """Compare all loaded defects against Higgins et al. 2025 (2409.11590 Table 2)."""
    Qg = 3.11
    def vals(T):
        h = HIGGINS_2025[T]
        vz = h["QgVzz"] / Qg
        vy = -vz * (1.0 + h["eta"]) / 2.0
        return vz, vy, h["du_kHz"] / 1000.0
    exp_rows = {}
    for T1, T2 in [(150, 229), (229, 293), (150, 293)]:
        vz1, vy1, u1 = vals(T1); vz2, vy2, u2 = vals(T2)
        dvz, dvy, du = vz2 - vz1, vy2 - vy1, u2 - u1
        exp_rows[f"{T1}->{T2}K"] = {
            "dVzz_VA2": float(dvz), "dVyy_VA2": float(dvy), "du_MHz": float(du),
            "dVyy_over_dVzz": float(dvy / dvz), "du_over_dVzz": float(du / dvz),
            "dVzz_frac": float(dvz / vz1), "dVyy_frac": float(dvy / vy1),
        }
    # Thermal expansion dV/V = 3 * dL/L from 150 -> 293 K:
    #   a(150 K) ~ 5.451 A -> a(293 K) ~ 5.462 A => dL/L = 0.00202, dV/V = 0.00605
    #   mean alpha_L ~ 15.7e-6 K^-1 * 143 K = 0.00225 => dV/V = 0.00674
    #   vs 2610.04205 Sec. II literal text "dV/V ~ 0.0025" (actually ~ dL/L!)
    exp_rows["du_dEpsV_exp_dVV_00605"] = float(-0.776 / 0.00605)
    exp_rows["du_dEpsV_exp_dVV_00674"] = float(-0.776 / 0.00674)
    exp_rows["du_dEpsV_exp_dVV_0025_2610text"] = float(-0.776 / 0.0025)
    exp_rows["dVzz_dEpsV_exp_dVV_00605"] = float(-1.2627 / 0.00605)

    dft_rows = {}
    for tag, d in dfts.items():
        iso = extract_iso(d)
        if iso is None:
            continue
        Vz = d["Vzz"]
        dL, dS = iso["dL_dEpsV_MHz"], iso["dS_dEpsV_MHz"]
        # For Vzz < 0, report both raw du/dVzz and du/d|Vzz|!
        sgn = 1.0 if Vz >= 0 else -1.0
        du_dvz = iso["du_over_dVzz"]
        dft_rows[tag] = {
            "Vzz_VA2": float(Vz), "eta": float(d["eta"]),
            "du_dEpsV_MHz": float(iso["du_dEpsV_MHz"]),
            "dL_dEpsV_MHz": float(dL), "dS_dEpsV_MHz": float(dS),
            "dS_over_dL": float(dS / dL) if abs(dL) > 1e-6 else None,
            "dVzz_dEpsV_VA2": float(iso["dVzz_dEpsV_VA2"]),
            "dVzz_dEpsV_over_Vzz": float(iso["dVzz_dEpsV_VA2"] / Vz) if abs(Vz) > 0.5 else None,
            "du_over_dVzz": float(du_dvz) if (du_dvz is not None and abs(Vz) > 0.5) else None,
            "du_over_dabsVzz": float(sgn * du_dvz) if (du_dvz is not None and abs(Vz) > 0.5) else None,
            "dVyy_over_dVzz": float(iso["dVyy_over_dVzz"]) if abs(Vz) > 0.5 else None,
        }
    return {"experiment": exp_rows, "dft": dft_rows}


def make_source_kernel(C_voigt, nside=800, nphi=96):
    C = make_cubic_C(*C_voigt)
    xhats, _ = fibonacci_sphere(nside)
    L_kern = strain_kernel_l_batch(C, xhats, nphi=nphi)
    return xhats, L_kern


def unique_oh_sources(source_info, K_GPa, dv_override=None):
    P_eV = source_info["P_eV"].copy()
    if dv_override is not None:
        P_eV = scale_P_to_dv(P_eV, dv_override, K_GPa)
    P_gpa = P_eV * GPA_PER_EVA3
    d_vec = exact_defect_dipole(source_info)
    oh_ops = get_cubic_symmetry_ops()
    unique = []
    seen = set()
    for M in oh_ops:
        Pr = M @ P_gpa @ M.T
        dr = (M @ d_vec) if d_vec is not None else np.zeros(3)
        key = tuple(np.round(np.concatenate([Pr.ravel(), dr]), 4))
        if key not in seen:
            seen.add(key)
            unique.append((Pr, dr))
    dv_used = float(np.trace(P_eV) / (3.0 * K_GPa / GPA_PER_EVA3))
    d_norm = float(np.linalg.norm(d_vec)) if d_vec is not None else 0.0
    return unique, dv_used, d_norm


def fit_table1_with_zonoid(flat_samples, n_A3_unit=1e-6, label=""):
    """
    Fit Table 1 (12 pts: C10, C13, X2 x a,b,c,d) with:
      - exact 3D non-elliptical 1-stable zonoid norm (with u)
      - exact 2D non-elliptical 1-stable zonoid norm (u=0)
      - constrained 3D elliptical Cauchy (fixed ratios from flat_samples)
      - constrained 2D elliptical Cauchy (u=0, fixed ratios)
    leaving 3 free params: (g0, n_host, s). Also predicts line e (1/2 -> 3/2)!
    """
    pref = (np.pi * n_A3_unit / 3.0) * 1000.0 * 4.0 * np.pi  # kHz at n=1e18 cm^-3
    g_u5 = np.column_stack([np.ones(5), GZ5 / 1000.0, GY5 / 1000.0])
    g_05 = np.column_stack([np.zeros(5), GZ5 / 1000.0, GY5 / 1000.0])
    h_u5 = pref * np.mean(np.abs(flat_samples @ g_u5.T), axis=0)  # kHz / 1e18 cm^-3
    h_05 = pref * np.mean(np.abs(flat_samples @ g_05.T), axis=0)

    def fit_3p(h4):
        def c2(p):
            g0, nh, s = p
            pred = g0 + s * (N_ARR[:, None] + nh) * h4[None, :]
            return float(np.sum(((pred - Y_EXP) / S_EXP) ** 2))
        s0 = float(np.median(EXP_2610["X2"]["fwhm"] / np.maximum(4.8 * h4, 1e-9)))
        best = min([minimize(c2, [5.0, nh0, s0], bounds=[(0, 40), (0, 10), (1e-6, 1e6)])
                    for nh0 in [0.3, 1.0, 2.0]], key=lambda r: r.fun)
        return {"g0_kHz": float(best.x[0]), "n_host_1e18": float(best.x[1]),
                "scale_s": float(best.x[2]), "chi2": float(best.fun), "dof": 9}

    def fit_2p_fixed_s1(h4):
        def c2(p):
            g0, nh = p
            pred = g0 + (N_ARR[:, None] + nh) * h4[None, :]
            return float(np.sum(((pred - Y_EXP) / S_EXP) ** 2))
        best = min([minimize(c2, [5.0, nh0], bounds=[(0, 40), (0, 10)])
                    for nh0 in [0.3, 1.0, 2.0]], key=lambda r: r.fun)
        return {"g0_kHz": float(best.x[0]), "n_host_1e18": float(best.x[1]),
                "scale_s": 1.0, "chi2": float(best.fun), "dof": 10}

    f_3d = fit_3p(h_u5[:4])
    f_3d_s1 = fit_2p_fixed_s1(h_u5[:4])
    f_2d = fit_3p(h_05[:4])
    f_3d["pred_e_over_b"] = float(h_u5[4] / max(h_u5[1], 1e-12))
    f_2d["pred_e_over_b"] = float(h_05[4] / max(h_05[1], 1e-12))
    f_3d["pred_slope_e_kHz_1e18"] = float(f_3d["scale_s"] * h_u5[4])
    return {"exact_3D_1stable": f_3d, "exact_3D_1stable_fixed_s1": f_3d_s1,
            "exact_2D_1stable_no_u": f_2d,
            "dchi2_3d_minus_2d": float(f_3d["chi2"] - f_2d["chi2"])}


def analyze_pair(target_dft, source_info, xhats, L_kern, C_voigt, eps_r=6.8,
                 dv_override=None, dr2_fm2=DR2_BASE, fit_t1=True):
    du_scale = dr2_fm2 / DR2_BASE
    du_deps = np.array(target_dft["du_deps_MHz"]) * du_scale
    dV_deps = np.array(target_dft["dV_deps_VA2"])
    has_e_t = "du_dE_MHz_per_VA" in target_dft
    du_dE = np.array(target_dft["du_dE_MHz_per_VA"]) * du_scale if has_e_t else None
    dV_dE = np.array(target_dft["dV_dE_VA2_per_VA"]) if has_e_t else None
    R_p = np.array(target_dft["R_principal"])
    sgn_vz = 1.0 if target_dft["Vzz"] >= 0 else -1.0

    K_GPa = (C_voigt[0] + 2.0 * C_voigt[1]) / 3.0
    unique, dv_used, d_norm = unique_oh_sources(source_info, K_GPa, dv_override=dv_override)
    nside = xhats.shape[0]

    n_A3 = 1e-6  # n = 1e18 cm^-3
    pref = (np.pi * n_A3 / 3.0) * 1000.0 * 4.0 * np.pi
    g_u5 = np.column_stack([np.ones(5), GZ5 / 1000.0, GY5 / 1000.0])
    g_05 = np.column_stack([np.zeros(5), GZ5 / 1000.0, GY5 / 1000.0])
    # Also sign-aligned to |Vzz| > 0 (flips (vz, vy) together when Vzz < 0, keeping u unchanged!)
    g_u5_abs = np.column_stack([np.ones(5), sgn_vz * GZ5 / 1000.0, sgn_vz * GY5 / 1000.0])

    out = {
        "target": target_dft["tag"], "source": source_info["kind"],
        "target_Vzz": float(target_dft["Vzz"]), "target_eta": float(target_dft["eta"]),
        "dv_used_A3": dv_used, "d_source_eA": d_norm, "n_orient": len(unique),
        "dr2_fm2": dr2_fm2, "modes": {}
    }

    for mode in ["elastic", "electric", "combined"]:
        if mode in ("electric", "combined") and (du_dE is None or d_norm < 1e-4):
            continue
        samples = []
        for Pr, dr in unique:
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
        flat = np.stack(samples, axis=0).reshape(-1, 3)

        # Skip degenerate all-zero mode (e.g. F180 electric)
        if np.max(np.abs(flat)) < 1e-10:
            continue

        ec = exact_1stable_fwhm_and_cauchy_fit(flat[None, :, :], n_cm3=1e18)
        Gu_m = float(ec["marg_fwhm_kHz"][0])
        Gz_m = float(ec["marg_fwhm_kHz"][1] / 1000.0)
        Gy_m = float(ec["marg_fwhm_kHz"][2] / 1000.0)
        Gu_e = float(ec["ell_fwhm_kHz"][0])
        Gz_e = float(ec["ell_fwhm_kHz"][1] / 1000.0)
        Gy_e = float(ec["ell_fwhm_kHz"][2] / 1000.0)
        rho = np.array(ec["rho_matrix"])

        fwhm_u = pref * np.mean(np.abs(flat @ g_u5.T), axis=0)
        fwhm_u_abs = pref * np.mean(np.abs(flat @ g_u5_abs.T), axis=0)
        fwhm_0 = pref * np.mean(np.abs(flat @ g_05.T), axis=0)
        # Consistent elliptical Cauchy evaluation using ell_fwhm_kHz + rho
        S_ell = np.array([
            [Gu_e**2, rho[0,1]*Gu_e*(Gz_e*1000), rho[0,2]*Gu_e*(Gy_e*1000)],
            [rho[1,0]*Gu_e*(Gz_e*1000), (Gz_e*1000)**2, rho[1,2]*Gz_e*Gy_e*1e6],
            [rho[2,0]*Gu_e*(Gy_e*1000), rho[2,1]*Gz_e*Gy_e*1e6, (Gy_e*1000)**2],
        ])
        fwhm_u_ell = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", g_u5, S_ell, g_u5), 0.0))

        # Fit 2D Cauchy (omitting u!) to fwhm_0[:4] and fwhm_u[:4] to quantify u-induced bias
        def fit_2d(yv):
            def c2(p):
                Gz, Gy, r = p
                v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*r*GZ4*GY4*Gz*Gy
                if np.any(v <= 0): return 1e12
                return np.sum(((np.sqrt(v) - yv) / np.maximum(yv, 1e-9))**2)
            best = min([minimize(c2, [max(Gz_m, 1e-5), max(Gy_m, 1e-5), r0],
                                 bounds=[(1e-7, 100), (1e-7, 100), (-0.999, 0.999)])
                        for r0 in [-0.9, -0.5, 0.0, 0.5]], key=lambda z: z.fun)
            return float(best.x[1] / best.x[0]), float(best.x[2])
        R_0, rho_0 = fit_2d(fwhm_0[:4])
        R_u, rho_u = fit_2d(fwhm_u[:4])
        R_ua, rho_ua = fit_2d(fwhm_u_abs[:4])

        # Pure slope fit m_i = s * fwhm_u[i] vs Table 1 published slopes
        ms_exp = np.array([48.0, 17.8, 37.0, 31.0]); ms_err = np.array([5.0, 0.3, 2.0, 3.0])
        w = 1.0 / ms_err**2
        s_opt = float(np.sum(w * ms_exp * fwhm_u[:4]) / np.maximum(np.sum(w * fwhm_u[:4]**2), 1e-20))
        chi2_slp = float(np.sum(w * (s_opt * fwhm_u[:4] - ms_exp)**2))

        rec = {
            "Gu_marg_kHz": Gu_m, "Gz_marg_VA2": Gz_m, "Gy_marg_VA2": Gy_m,
            "Gu_ell_kHz": Gu_e, "Gz_ell_VA2": Gz_e, "Gy_ell_VA2": Gy_e,
            "R_yz_marg": Gy_m / max(Gz_m, 1e-12),
            "rho_uz_raw": float(rho[0, 1]), "rho_uy_raw": float(rho[0, 2]),
            "rho_uz_absVzz": float(sgn_vz * rho[0, 1]), "rho_uy_absVzz": float(sgn_vz * rho[0, 2]),
            "rho_zy": float(rho[1, 2]),
            "non_ellipticity_rel_rms": float(ec["non_ellipticity_rel_rms"]),
            "fwhm_no_u_kHz": fwhm_0.tolist(),
            "fwhm_with_u_kHz": fwhm_u.tolist(),
            "fwhm_with_u_absVzz_kHz": fwhm_u_abs.tolist(),
            "fwhm_with_u_ell_kHz": fwhm_u_ell.tolist(),
            "delta_pct_from_u": (100.0 * (fwhm_u - fwhm_0) / np.maximum(fwhm_0, 1e-12)).tolist(),
            "delta_pct_from_u_absVzz": (100.0 * (fwhm_u_abs - fwhm_0) / np.maximum(fwhm_0, 1e-12)).tolist(),
            "Gu_over_fwhm_b": float(Gu_m / max(fwhm_u[1], 1e-12)),
            "Gu_over_fwhm_mean4": float(Gu_m / max(np.mean(fwhm_u[:4]), 1e-12)),
            "Gu_over_fwhm_c": float(Gu_m / max(fwhm_u[2], 1e-12)),
            "apparent_2D_R_no_u": R_0, "apparent_2D_rho_no_u": rho_0,
            "apparent_2D_R_with_u": R_u, "apparent_2D_rho_with_u": rho_u,
            "apparent_2D_R_with_u_absVzz": R_ua, "apparent_2D_rho_with_u_absVzz": rho_ua,
            "slope_fit_scale": s_opt, "slope_fit_chi2_dof3": chi2_slp,
            "scaled_Gu_kHz_per_1e18": s_opt * Gu_m,
            "pred_e_over_b_with_u": float(fwhm_u[4] / max(fwhm_u[1], 1e-12)),
            "pred_e_over_b_no_u": float(fwhm_0[4] / max(fwhm_0[1], 1e-12)),
        }
        if fit_t1:
            rec["table1_fit"] = fit_table1_with_zonoid(flat)
        out["modes"][mode] = rec
    return out


def direct_mc_verify(target_dft, source_info, x_tab, L_tab, C_voigt, eps_r=6.8,
                     n_cm3=4.0e18, dv_override=None, n_real=200000, seed=2026):
    """Exact Poissonian 3D random-defect bath MC check of zonoid norm & Lorentzian 1/s^2 tails."""
    rng = np.random.default_rng(seed)
    K_GPa = (C_voigt[0] + 2.0 * C_voigt[1]) / 3.0
    unique, dv_used, d_norm = unique_oh_sources(source_info, K_GPa, dv_override=dv_override)
    du_deps = np.array(target_dft["du_deps_MHz"])
    dV_deps = np.array(target_dft["dV_deps_VA2"])
    has_e = ("du_dE_MHz_per_VA" in target_dft and d_norm > 1e-4)
    du_dE = np.array(target_dft.get("du_dE_MHz_per_VA", np.zeros(3)))
    dV_dE = np.array(target_dft.get("dV_dE_VA2_per_VA", np.zeros((3, 3, 3))))
    R_p = np.array(target_dft["R_principal"])
    nside = x_tab.shape[0]

    a_list = []
    for Pr, dr in unique:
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
    n_ori = len(unique)

    n_A3 = n_cm3 * 1e-24
    a_min = 5.451
    mean_N = 100.0
    R_max = (mean_N / ((4.0 / 3.0) * np.pi * n_A3) + a_min**3) ** (1.0 / 3.0)
    mu_N = n_A3 * (4.0 / 3.0) * np.pi * (R_max**3 - a_min**3)

    samples = np.zeros((n_real, 3))
    batch = 10000
    for i0 in range(0, n_real, batch):
        nb = min(batch, n_real - i0)
        Ns = rng.poisson(mu_N, size=nb)
        tot = int(np.sum(Ns))
        u_vol = rng.uniform(a_min**3, R_max**3, size=tot)
        inv_r3 = 1.0 / u_vol
        oi = rng.integers(0, n_ori, size=tot)
        xi = rng.integers(0, nside, size=tot)
        rid = np.repeat(np.arange(nb), Ns)
        np.add.at(samples[i0:i0 + nb], rid, a_tab[oi, xi] * inv_r3[:, None])

    u_kHz = samples[:, 0] * 1000.0
    vz, vy = samples[:, 1], samples[:, 2]
    lines_kHz = u_kHz[:, None] + vz[:, None] * GZ4[None, :] + vy[:, None] * GY4[None, :]
    iqr = lambda x: float(np.percentile(x, 75) - np.percentile(x, 25))

    pref = (np.pi * n_A3 / 3.0) * 1000.0 * 4.0 * np.pi
    flat = a_tab.reshape(-1, 3)
    Gu_th = float(pref * np.mean(np.abs(flat[:, 0])))
    Gz_th = float((pref / 1000.0) * np.mean(np.abs(flat[:, 1])))
    Gy_th = float((pref / 1000.0) * np.mean(np.abs(flat[:, 2])))
    g_u4 = np.column_stack([np.ones(4), GZ4 / 1000.0, GY4 / 1000.0])
    lines_th = (pref * np.mean(np.abs(flat @ g_u4.T), axis=0)).tolist()

    # Exact empirical Pareto tail index on |u| (expect alpha = 1.0 for P(|u|>x) ~ x^-1, PDF ~ x^-2!)
    abs_u = np.sort(np.abs(u_kHz))
    lo, hi = 5.0 * Gu_th, 50.0 * Gu_th
    tail = abs_u[(abs_u > lo) & (abs_u < hi)]
    # Censored Pareto MLE on [lo, hi]:
    #   L(a) = N ln a - a sum ln(x/lo) - N ln(1 - (lo/hi)^a)
    alpha_u = None
    if len(tail) > 100:
        s_log = float(np.mean(np.log(tail / lo)))
        r_lh = np.log(hi / lo)
        def neg_ll(a):
            a = float(a[0])
            return -np.log(a) + a * s_log + np.log(1.0 - np.exp(-a * r_lh))
        ra = minimize(neg_ll, [1.0], bounds=[(0.2, 4.0)])
        alpha_u = float(ra.x[0])

    # Exact finite-cutoff / asymmetric-kernel Lorentzian center shift (Stoneham 1969 / 1-stable location):
    #   delta_f_i = -(4*pi*n/3) * <a_i * ln|a_i|>  (nonzero even when <a_i> = 0!)
    ab_vals = flat @ g_u4.T  # (M, 4) in MHz*A^3
    shifts_th = (-(n_A3 / 3.0) * 4.0 * np.pi * 1000.0 * np.mean(
        ab_vals * np.log(np.maximum(np.abs(ab_vals), 1e-30)), axis=0
    )).tolist()
    shift_u_th = float(-(n_A3 / 3.0) * 4.0 * np.pi * 1000.0 * np.mean(
        flat[:, 0] * np.log(np.maximum(np.abs(flat[:, 0]), 1e-30))
    ))

    # Empirical PDF check of line b (5/2->3/2) vs Cauchy(0, gamma) AND Cauchy(shift_b, gamma)
    lb = lines_kHz[:, 1]
    gb_th = lines_th[1] / 2.0
    qs = np.linspace(-10 * gb_th, 10 * gb_th, 401)
    ecdf = np.searchsorted(np.sort(lb), qs) / len(lb)
    ccdf_0 = 0.5 + np.arctan(qs / gb_th) / np.pi
    ccdf_s = 0.5 + np.arctan((qs - shifts_th[1]) / gb_th) / np.pi
    max_cdf_err_0 = float(np.max(np.abs(ecdf - ccdf_0)))
    max_cdf_err_s = float(np.max(np.abs(ecdf - ccdf_s)))

    return {
        "target": target_dft["tag"], "source": source_info["kind"],
        "n_cm3": n_cm3, "n_real": n_real, "dv_used_A3": dv_used, "has_electric": has_e,
        "R_max_A": float(R_max), "mean_N": float(mu_N),
        "MC_IQR_Gu_kHz": iqr(u_kHz), "TH_Gu_kHz": Gu_th,
        "MC_IQR_Gz_VA2": iqr(vz), "TH_Gz_VA2": Gz_th,
        "MC_IQR_Gy_VA2": iqr(vy), "TH_Gy_VA2": Gy_th,
        "MC_IQR_lines_kHz": [iqr(lines_kHz[:, k]) for k in range(4)],
        "TH_lines_kHz": lines_th,
        "MC_med_u_kHz": float(np.median(u_kHz)), "TH_shift_u_kHz": shift_u_th,
        "MC_med_lines_kHz": [float(np.median(lines_kHz[:, k])) for k in range(4)],
        "TH_shift_lines_kHz": shifts_th,
        "tail_CCDF_alpha_u": alpha_u,  # expect 1.0 (PDF ~ 1/u^2!)
        "line_b_max_CDF_err_vs_Cauchy0": max_cdf_err_0,
        "line_b_max_CDF_err_vs_CauchyShifted": max_cdf_err_s,
        "n_tail_pts": int(len(tail)),
    }


def _build_holtsmark_lorentzian_fwhm():
    """
    Exact FWHM(fL, fH) for the convolution of a Lorentzian (FWHM fL) and a symmetric
    Holtsmark (alpha = 3/2)-stable distribution (FWHM fH), via cosine transform + spline.
    """
    def pdf_hl(x, fL, fH, c_h):
        val, _ = quad(lambda t: np.cos(x * t) * np.exp(-0.5 * fL * t - (c_h * fH * t) ** 1.5),
                      0.0, np.inf, limit=200, epsabs=1e-12, epsrel=1e-10)
        return val / np.pi
    p0 = pdf_hl(0.0, 0.0, 1.0, 1.0)
    xhm = brentq(lambda x: pdf_hl(x, 0.0, 1.0, 1.0) - 0.5 * p0, 0.1, 5.0, xtol=1e-10)
    c_h = 1.0 / (2.0 * xhm)
    u_grid = np.linspace(0.0, 1.0, 81)
    r_vals = []
    for u in u_grid:
        if u == 0.0 or u == 1.0:
            r_vals.append(1.0)
        else:
            p0u = pdf_hl(0.0, 1.0 - u, u, c_h)
            xh = brentq(lambda x: pdf_hl(x, 1.0 - u, u, c_h) - 0.5 * p0u, 0.05, 1.5, xtol=1e-10)
            r_vals.append(2.0 * xh)
    cs = CubicSpline(u_grid, r_vals)
    # Check off-knot spline accuracy at u = 0.37 (not a grid knot of 1/80)
    u_chk = 0.37
    p0m = pdf_hl(0.0, 1.0 - u_chk, u_chk, c_h)
    ex_chk = 2.0 * brentq(lambda x: pdf_hl(x, 1.0 - u_chk, u_chk, c_h) - 0.5 * p0m, 0.05, 1.5, xtol=1e-10)
    err_mid = abs(ex_chk - float(cs(u_chk)))
    ex_eq = float(cs(0.5))

    def fwhm_hl(fL, fH):
        tot = fL + fH
        u = np.where(tot > 0, fH / np.maximum(tot, 1e-30), 0.0)
        return tot * cs(u)

    return fwhm_hl, float(c_h), float(2.0 * ex_eq), float(err_mid)


def _voigt_fwhm_exact(fL, fG):
    """Exact Voigt FWHM (kHz) via the Faddeeva function wofz."""
    fL = np.asarray(fL, dtype=float)
    if fG < 1e-12:
        return fL.copy()
    sigma = fG / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    gamma = 0.5 * fL
    inv_s2 = 1.0 / (sigma * np.sqrt(2.0))
    out = np.empty_like(fL)
    for idx in np.ndindex(fL.shape):
        y = gamma[idx] * inv_s2
        v0 = float(np.real(wofz(1j * y)))
        hi = max(float(fL[idx]), float(fG)) * 2.0 + 1.0
        out[idx] = 2.0 * brentq(
            lambda x: float(np.real(wofz(x * inv_s2 + 1j * y))) - 0.5 * v0,
            0.0, hi, xtol=1e-12
        )
    return out


def _profile_1d_bounds(prof_fn, x_best, cmin, dof, x_grid, prof_vals):
    """Exact profile-likelihood CIs (nominal, Birge dispersion-rescaled, and F-test)."""
    dc = prof_vals - cmin
    s2 = cmin / dof
    d95_chi2 = float(chi2_dist.ppf(0.95, 1))
    f95 = float(f_dist.ppf(0.95, 1, dof))

    def interval(thresh):
        if dc[0] <= thresh:
            lo = float(x_grid[0])
        else:
            idx = np.where((x_grid <= x_best) & (dc > thresh))[0][-1]
            lo = float(brentq(lambda x: prof_fn(x) - cmin - thresh,
                              x_grid[idx], x_grid[idx + 1], xtol=1e-4))
        r_idx = np.where((x_grid >= x_best) & (dc > thresh))[0]
        if len(r_idx) == 0:
            hi = float(x_grid[-1])
        else:
            j = r_idx[0]
            hi = float(brentq(lambda x: prof_fn(x) - cmin - thresh,
                              x_grid[j - 1], x_grid[j], xtol=1e-4))
        return [lo, hi]

    return {
        "chi2_per_dof": float(s2),
        "birge_scale": float(np.sqrt(s2)),
        "chi2_at_0": float(prof_vals[0]),
        "dchi2_at_0": float(prof_vals[0] - cmin),
        "dchi2_at_0_rescaled": float((prof_vals[0] - cmin) / s2),
        "ci_68_nominal": interval(1.0),
        "ci_95_nominal": interval(d95_chi2),
        "ci_68_birge_rescaled": interval(s2 * 1.0),
        "ci_95_birge_rescaled": interval(s2 * d95_chi2),
        "ci_95_ftest": interval(s2 * f95),
    }


def residual_width_full():
    """
    Reproduce Table B1 + profile-likelihood bounds across linear, Voigt (Gaussian u),
    linear-hom+quadrature, and pure-quadrature models, with both nominal errors and
    Birge dispersion-rescaled uncertainties (sqrt(chi2/dof)) and exact F-test checks.
    """
    g_hom = 1.0
    # Table B1 per-dataset fits
    b1 = {}
    for nm, d in [("X2", EXP_2610["X2"]), ("C13", EXP_2610["C13"]), ("C10", EXP_2610["C10"])]:
        y, s = d["fwhm"], d["err"]
        def c2(p):
            Gz, Gy, rho = p
            v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
            if np.any(v <= 0): return 1e12
            return float(np.sum(((np.sqrt(v) - y) / s)**2))
        r = min([minimize(c2, [0.05, 0.08, r0], bounds=[(1e-5, 5), (1e-5, 5), (-0.999, 0.999)])
                 for r0 in [-0.9, -0.5, 0.0, 0.5]], key=lambda z: z.fun)
        b1[nm] = {"Gz": float(r.x[0]), "Gy": float(r.x[1]), "R": float(r.x[1]/r.x[0]),
                  "rho": float(r.x[2]), "chi2_dof1": float(r.fun)}

    # Profile scan grid covering 0..30 kHz (0.2 kHz spacing -> 151 pts)
    g_scan = np.linspace(0.0, 30.0, 151)

    # 0a. Unconstrained linear common crossing: FWHM_i(n) = g0 + m_i*(n - n_c), dof=6
    def chi2_cross(p):
        g0, nc = p[0], p[1]; m = np.asarray(p[2:])
        return float(np.sum(((g0 + m[None, :] * (N_ARR[:, None] - nc) - Y_EXP) / S_EXP) ** 2))
    rc = minimize(chi2_cross, [4.5, -1.0, 49., 18., 37., 31.], method="BFGS")
    def prof_cross(gf):
        return float(minimize(lambda p: chi2_cross([gf, *p]), rc.x[1:], method="BFGS").fun)
    cp = np.array([prof_cross(gf) for gf in g_scan])
    cc_bounds = _profile_1d_bounds(prof_cross, float(rc.x[0]), float(rc.fun), 6, g_scan, cp)

    # 0b. Unconstrained quadrature common crossing: sqrt(G0^2 + m_i^2*(n - n_c)^2), dof=6
    def chi2_cross_q(p):
        G0, nc = p[0], p[1]; m = np.asarray(p[2:])
        pred = np.sqrt(G0**2 + (m[None, :] * (N_ARR[:, None] - nc)) ** 2)
        return float(np.sum(((pred - Y_EXP) / S_EXP) ** 2))
    rcq = minimize(chi2_cross_q, [13.5, -1.0, 49., 18., 37., 31.], method="BFGS")
    def prof_cross_q(gf):
        return float(minimize(lambda p: chi2_cross_q([gf, *p]), rcq.x[1:], method="BFGS").fun)
    cpq = np.array([prof_cross_q(gf) for gf in g_scan])
    ccq_bounds = _profile_1d_bounds(prof_cross_q, float(rcq.x[0]), float(rcq.fun), 6, g_scan, cpq)

    # Helper for 4-parameter nuisance optimization (n_host, Gz, Gy, rho)
    def _opt_4p(loss_4p):
        best = None
        for r0 in [-0.8, -0.5, -0.2, 0.0]:
            r = minimize(loss_4p, [1.0, 0.022, 0.043, r0],
                         bounds=[(0.0, 10.0), (1e-4, 1.0), (1e-4, 1.0), (-0.999, 0.999)],
                         method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10})
            if best is None or r.fun < best.fun:
                best = r
        return best

    def _fit_and_profile_5p(chi2_5p, x0_init):
        best = None
        for r0 in [-0.8, -0.5, -0.2, 0.0]:
            r = minimize(chi2_5p, [x0_init, 1.0, 0.022, 0.043, r0],
                         bounds=[(0.0, 60.0), (0.0, 10.0), (1e-4, 1.0), (1e-4, 1.0), (-0.999, 0.999)],
                         method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10})
            if best is None or r.fun < best.fun:
                best = r
        def pfn(xv):
            return float(_opt_4p(lambda p: chi2_5p([xv, *p])).fun)
        pvals = np.array([pfn(xv) for xv in g_scan])
        bnds = _profile_1d_bounds(pfn, float(best.x[0]), float(best.fun), 7, g_scan, pvals)
        return best, pvals, bnds, pfn

    # 1. Joint 2D Cauchy + linear g0 (convolution of independent Lorentzian g0 with 2D Cauchy, dof=7)
    def chi2_j2d(p):
        g0, nh, Gz, Gy, rho = p
        v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
        if np.any(v <= 0): return 1e12
        return float(np.sum(((g0 + (N_ARR[:, None] + nh) * np.sqrt(v)[None, :] - Y_EXP) / S_EXP) ** 2))
    rj, jp, j_bnds, j_pfn = _fit_and_profile_5p(chi2_j2d, 5.0)
    chi2_j2d_at_hom = j_pfn(g_hom)

    # Standardized residuals for linear fit (diagnoses chi2/dof ~ 2.48)
    q_j4 = np.sqrt((GZ4*rj.x[2])**2 + (GY4*rj.x[3])**2 + 2*rj.x[4]*GZ4*GY4*rj.x[2]*rj.x[3])
    std_resid_lin = ((rj.x[0] + (N_ARR[:, None] + rj.x[1]) * q_j4[None, :] - Y_EXP) / S_EXP).tolist()

    # 2A. Free pure-quadrature model: sqrt(G0^2 + ((n+nh)*q_i)^2), dof=7
    def chi2_qi(p):
        G0, nh, Gz, Gy, rho = p
        v = G0**2 + ((N_ARR[:, None] + nh)**2) * ((GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy)[None, :]
        if np.any(v <= 0): return 1e12
        return float(np.sum(((np.sqrt(v) - Y_EXP) / S_EXP) ** 2))
    rqi, qip, qi_bnds, qi_pfn = _fit_and_profile_5p(chi2_qi, 14.5)
    chi2_qi_at_hom = qi_pfn(g_hom)
    sub_q = lambda x: float(np.sqrt(max(0.0, x**2 - g_hom**2)))

    # 2B. Linear Lorentzian g_hom=1 kHz + quadrature Gu_ind: 1.0 + sqrt(Gu_ind^2 + ((n+nh)*q_i)^2), dof=7
    def chi2_qh1(p):
        Gu, nh, Gz, Gy, rho = p
        v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
        if np.any(v <= 0): return 1e12
        pred = g_hom + np.sqrt(Gu**2 + ((N_ARR[:, None] + nh) * np.sqrt(v)[None, :]) ** 2)
        return float(np.sum(((pred - Y_EXP) / S_EXP) ** 2))
    rqh1, qh1p, qh1_bnds, _ = _fit_and_profile_5p(chi2_qh1, 13.5)

    # 3a. Exact Holtsmark (alpha = 3/2)-stable monopole + Lorentzian fL = g_hom + (n+nh)*q_i, dof=7
    fwhm_hl, c_holt, hl_eq11, hl_spline_err = _build_holtsmark_lorentzian_fwhm()
    def chi2_holt(p):
        Gh, nh, Gz, Gy, rho = p
        v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
        if np.any(v <= 0): return 1e12
        fL = g_hom + (N_ARR[:, None] + nh) * np.sqrt(v)[None, :]
        pred = fwhm_hl(fL, Gh)
        return float(np.sum(((pred - Y_EXP) / S_EXP) ** 2))
    rhl, hlp, hl_bnds, _ = _fit_and_profile_5p(chi2_holt, 7.5)

    # 3b. Olivero-Longbothum Voigt: f_L = g_hom + (n+nh)*q_i, f_G = Gu_gauss, dof=7
    def chi2_voigt(p):
        Gg, nh, Gz, Gy, rho = p
        v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
        if np.any(v <= 0): return 1e12
        fL = g_hom + (N_ARR[:, None] + nh) * np.sqrt(v)[None, :]
        fV = 0.5346 * fL + np.sqrt(0.2166 * fL**2 + Gg**2)
        return float(np.sum(((fV - Y_EXP) / S_EXP) ** 2))
    rvg, vgp, vg_bnds, _ = _fit_and_profile_5p(chi2_voigt, 10.0)
    # Verify Olivero-Longbothum against exact Faddeeva (wofz) Voigt FWHM at best fit
    q_vg = np.sqrt((GZ4*rvg.x[2])**2 + (GY4*rvg.x[3])**2 + 2*rvg.x[4]*GZ4*GY4*rvg.x[2]*rvg.x[3])
    fL_vg = g_hom + (N_ARR[:, None] + rvg.x[1]) * q_vg[None, :]
    fV_ol_best = 0.5346 * fL_vg + np.sqrt(0.2166 * fL_vg**2 + rvg.x[0]**2)
    fV_ex_best = _voigt_fwhm_exact(fL_vg, float(rvg.x[0]))
    voigt_exact_check = {
        "max_abs_fwhm_diff_kHz": float(np.max(np.abs(fV_ol_best - fV_ex_best))),
        "chi2_exact_at_OL_best": float(np.sum(((fV_ex_best - Y_EXP) / S_EXP) ** 2)),
    }

    # 4. Leave-one-point-out jackknife on linear & pure-quadrature joint 2D Cauchy (11 pts, dof=6)
    cryst_names = ["C10", "C13", "X2"]
    line_names = ["a", "b", "c", "d"]
    jackknife = {}
    for ic in range(3):
        for il in range(4):
            mask = np.ones((3, 4), dtype=bool)
            mask[ic, il] = False
            def _fit_m(mode_m):
                def _lm(p):
                    g, nh, Gz, Gy, rho = p
                    v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
                    if np.any(v <= 0): return 1e12
                    q = np.sqrt(v)
                    pred = (g + (N_ARR[:, None] + nh) * q[None, :]) if mode_m == "lin" else np.sqrt(g**2 + ((N_ARR[:, None] + nh) * q[None, :])**2)
                    return float(np.sum((((pred - Y_EXP) / S_EXP) ** 2)[mask]))
                return min([minimize(_lm, [8.0, 1.0, 0.022, 0.043, r0],
                                     bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                                     method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10})
                            for r0 in [-0.8, -0.5, -0.2, 0.0]], key=lambda z: z.fun)
            rjl = _fit_m("lin")
            rjq = _fit_m("quad")
            jackknife[f"drop_{cryst_names[ic]}_{line_names[il]}"] = {
                "linear_g0_kHz": float(rjl.x[0]), "linear_chi2_dof6": float(rjl.fun),
                "quad_G0_kHz": float(rjq.x[0]), "quad_chi2_dof6": float(rjq.fun),
                "dchi2_quad_minus_lin": float(rjq.fun - rjl.fun),
            }

    # 5. Parametric MC coverage check near boundary under nominal (1.00x) and overdispersed (1.55x) noise
    rng_cov = np.random.default_rng(2026)
    n_mc_cov = 200
    d95_c = float(chi2_dist.ppf(0.95, 1))
    f95_c = float(f_dist.ppf(0.95, 1, 7))
    coverage_mc = {}
    for mode_c, g_true in [("lin", 5.0), ("quad", 14.0)]:
        q_base = q_j4 if mode_c == "lin" else np.sqrt(
            (GZ4*rqi.x[2])**2 + (GY4*rqi.x[3])**2 + 2*rqi.x[4]*GZ4*GY4*rqi.x[2]*rqi.x[3]
        )
        nh_base = float(rj.x[1]) if mode_c == "lin" else float(rqi.x[1])
        Y_true = (g_true + (N_ARR[:, None] + nh_base) * q_base[None, :]) if mode_c == "lin" else np.sqrt(
            g_true**2 + ((N_ARR[:, None] + nh_base) * q_base[None, :]) ** 2
        )
        for nscale in [1.0, 1.55]:
            c_nom = c_birge = c_ft = 0
            for _ in range(n_mc_cov):
                Ys = Y_true + rng_cov.normal(0.0, S_EXP * nscale)
                def _loss_c(p, fg=None):
                    g, nh, Gz, Gy, rho = (fg, *p) if fg is not None else p
                    v = (GZ4*Gz)**2 + (GY4*Gy)**2 + 2*rho*GZ4*GY4*Gz*Gy
                    if np.any(v <= 0): return 1e12
                    q = np.sqrt(v)
                    pred = (g + (N_ARR[:, None] + nh) * q[None, :]) if mode_c == "lin" else np.sqrt(g**2 + ((N_ARR[:, None] + nh) * q[None, :])**2)
                    return float(np.sum(((pred - Ys) / S_EXP) ** 2))
                rf = minimize(_loss_c, [g_true, nh_base, 0.022, 0.043, -0.47],
                              bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                              method="L-BFGS-B", options={"ftol": 1e-12})
                rx = minimize(lambda p: _loss_c(p, g_true), [nh_base, 0.022, 0.043, -0.47],
                              bounds=[(0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)],
                              method="L-BFGS-B", options={"ftol": 1e-12})
                dc = max(0.0, float(rx.fun - rf.fun))
                s2_c = max(float(rf.fun) / 7.0, 1e-12)
                if dc <= d95_c: c_nom += 1
                if dc <= d95_c * s2_c: c_birge += 1
                if dc <= f95_c * s2_c: c_ft += 1
            coverage_mc[f"{mode_c}_g{int(g_true)}_noise{nscale:.2f}x"] = {
                "n_mc": n_mc_cov,
                "cov_95_nominal": float(c_nom / n_mc_cov),
                "cov_95_birge": float(c_birge / n_mc_cov),
                "cov_95_ftest": float(c_ft / n_mc_cov),
            }

    # (c) Naive Higgins isotropic u = +0.615 * v_z
    gze = GZ4 + 1000.0 * 0.615
    def chi2_hig(p):
        g0, nh, Gz, Gy, rho = p
        v = (gze*Gz)**2 + (GY4*Gy)**2 + 2*rho*gze*GY4*Gz*Gy
        if np.any(v <= 0): return 1e12
        return float(np.sum(((g0 + (N_ARR[:, None] + nh) * np.sqrt(v)[None, :] - Y_EXP) / S_EXP) ** 2))
    rhig = min([minimize(chi2_hig, [5.0, 1.0, 0.02, 0.04, r0],
                         bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)])
                for r0 in [-0.9, -0.4, 0.0, 0.4, 0.9]], key=lambda z: z.fun)

    # (d) Scan alpha_z = du/dv_z (free 2D (v_z, v_y) + fixed u = alpha_z * v_z)
    az_grid = np.linspace(-0.5, 0.7, 25)
    az_chi2 = []
    for az in az_grid:
        gz_t = GZ4 + 1000.0 * az
        def caz(p):
            g0, nh, Gz, Gy, rho = p
            v = (gz_t*Gz)**2 + (GY4*Gy)**2 + 2*rho*gz_t*GY4*Gz*Gy
            if np.any(v <= 0): return 1e12
            return float(np.sum(((g0 + (N_ARR[:, None] + nh) * np.sqrt(v)[None, :] - Y_EXP) / S_EXP) ** 2))
        rr = min([minimize(caz, [5.0, 1.0, 0.02, 0.04, r0],
                           bounds=[(0, 60), (0, 10), (1e-4, 1), (1e-4, 1), (-0.999, 0.999)])
                  for r0 in [-0.8, -0.3, 0.2, 0.7]], key=lambda z: z.fun)
        az_chi2.append(float(rr.fun))

    g0_med = float(rj.x[0])
    q5_j2d = np.sqrt((GZ5*rj.x[2])**2 + (GY5*rj.x[3])**2 + 2*rj.x[4]*GZ5*GY5*rj.x[2]*rj.x[3])
    e_over_b_j2d = float(q5_j2d[4] / q5_j2d[1])
    sub_lin = lambda ci: [max(0.0, ci[0] - g_hom), max(0.0, ci[1] - g_hom)]

    return {
        "table_B1": b1,
        "common_crossing": {
            "g0_kHz": float(rc.x[0]), "n_c_1e18": float(rc.x[1]),
            "chi2": float(rc.fun), "dof": 6,
            "g0_68_CI": cc_bounds["ci_68_nominal"],
            "g0_95_CI": cc_bounds["ci_95_nominal"],
            "g0_68_CI_birge": cc_bounds["ci_68_birge_rescaled"],
            "g0_95_CI_birge": cc_bounds["ci_95_birge_rescaled"],
            "g0_95_CI_ftest": cc_bounds["ci_95_ftest"],
            "profile_stats": cc_bounds,
        },
        "common_crossing_quadrature": {
            "G0_kHz": float(rcq.x[0]), "n_c_1e18": float(rcq.x[1]),
            "chi2": float(rcq.fun), "dof": 6,
            "G0_68_CI": ccq_bounds["ci_68_nominal"],
            "G0_95_CI": ccq_bounds["ci_95_nominal"],
            "G0_68_CI_birge": ccq_bounds["ci_68_birge_rescaled"],
            "G0_95_CI_birge": ccq_bounds["ci_95_birge_rescaled"],
            "G0_95_CI_ftest": ccq_bounds["ci_95_ftest"],
            "profile_stats": ccq_bounds,
        },
        "joint_2d_cauchy_linear_g0": {
            "g0_kHz": g0_med, "n_host_1e18": float(rj.x[1]),
            "Gz_VA2_per_1e18": float(rj.x[2]), "Gy_VA2_per_1e18": float(rj.x[3]),
            "R_yz": float(rj.x[3] / rj.x[2]), "rho_zy": float(rj.x[4]),
            "chi2": float(rj.fun), "dof": 7,
            "chi2_per_dof": j_bnds["chi2_per_dof"],
            "birge_scale": j_bnds["birge_scale"],
            "chi2_at_g0_1kHz": float(chi2_j2d_at_hom),
            "dchi2_at_Gu_ind_0": float(chi2_j2d_at_hom - rj.fun),
            "dchi2_at_Gu_ind_0_rescaled": float((chi2_j2d_at_hom - rj.fun) / j_bnds["chi2_per_dof"]),
            "pred_e_over_b": e_over_b_j2d,
            "standardized_residuals_C10_C13_X2_x_abcd": std_resid_lin,
            "g0_68_CI": j_bnds["ci_68_nominal"],
            "g0_95_CI": j_bnds["ci_95_nominal"],
            "g0_68_CI_birge": j_bnds["ci_68_birge_rescaled"],
            "g0_95_CI_birge": j_bnds["ci_95_birge_rescaled"],
            "g0_95_CI_ftest": j_bnds["ci_95_ftest"],
            "g_u_ind_linear_best_kHz": max(0.0, g0_med - g_hom),
            "g_u_ind_linear_68_CI": sub_lin(j_bnds["ci_68_nominal"]),
            "g_u_ind_linear_95_CI": sub_lin(j_bnds["ci_95_nominal"]),
            "g_u_ind_linear_68_CI_birge": sub_lin(j_bnds["ci_68_birge_rescaled"]),
            "g_u_ind_linear_95_CI_birge": sub_lin(j_bnds["ci_95_birge_rescaled"]),
            "g_u_ind_linear_95_CI_ftest": sub_lin(j_bnds["ci_95_ftest"]),
            "profile_stats": j_bnds,
        },
        "elliptical_indep_u_quadrature": {
            "G0_quad_kHz": float(rqi.x[0]),
            "Gu_ind_kHz": sub_q(float(rqi.x[0])),
            "n_host_1e18": float(rqi.x[1]),
            "Gz_VA2_per_1e18": float(rqi.x[2]), "Gy_VA2_per_1e18": float(rqi.x[3]),
            "R_yz": float(rqi.x[3] / rqi.x[2]), "rho_zy": float(rqi.x[4]),
            "chi2": float(rqi.fun), "dof": 7,
            "chi2_per_dof": qi_bnds["chi2_per_dof"],
            "birge_scale": qi_bnds["birge_scale"],
            "dchi2_vs_j2d": float(rqi.fun - rj.fun),
            "chi2_at_G0_1kHz": float(chi2_qi_at_hom),
            "dchi2_at_Gu_ind_0": float(chi2_qi_at_hom - rqi.fun),
            "dchi2_at_Gu_ind_0_rescaled": float((chi2_qi_at_hom - rqi.fun) / qi_bnds["chi2_per_dof"]),
            "G0_68_CI": qi_bnds["ci_68_nominal"],
            "G0_95_CI": qi_bnds["ci_95_nominal"],
            "G0_68_CI_birge": qi_bnds["ci_68_birge_rescaled"],
            "G0_95_CI_birge": qi_bnds["ci_95_birge_rescaled"],
            "G0_95_CI_ftest": qi_bnds["ci_95_ftest"],
            "Gu_ind_68_CI": [sub_q(x) for x in qi_bnds["ci_68_nominal"]],
            "Gu_ind_95_CI": [sub_q(x) for x in qi_bnds["ci_95_nominal"]],
            "Gu_ind_68_CI_birge": [sub_q(x) for x in qi_bnds["ci_68_birge_rescaled"]],
            "Gu_ind_95_CI_birge": [sub_q(x) for x in qi_bnds["ci_95_birge_rescaled"]],
            "Gu_ind_95_CI_ftest": [sub_q(x) for x in qi_bnds["ci_95_ftest"]],
            "profile_stats": qi_bnds,
        },
        "linear_hom1kHz_quadrature_u": {
            "Gu_ind_kHz": float(rqh1.x[0]),
            "n_host_1e18": float(rqh1.x[1]),
            "Gz_VA2_per_1e18": float(rqh1.x[2]), "Gy_VA2_per_1e18": float(rqh1.x[3]),
            "R_yz": float(rqh1.x[3] / rqh1.x[2]), "rho_zy": float(rqh1.x[4]),
            "chi2": float(rqh1.fun), "dof": 7,
            "chi2_per_dof": qh1_bnds["chi2_per_dof"],
            "birge_scale": qh1_bnds["birge_scale"],
            "dchi2_vs_j2d": float(rqh1.fun - rj.fun),
            "Gu_ind_68_CI": qh1_bnds["ci_68_nominal"],
            "Gu_ind_95_CI": qh1_bnds["ci_95_nominal"],
            "Gu_ind_68_CI_birge": qh1_bnds["ci_68_birge_rescaled"],
            "Gu_ind_95_CI_birge": qh1_bnds["ci_95_birge_rescaled"],
            "Gu_ind_95_CI_ftest": qh1_bnds["ci_95_ftest"],
            "profile_stats": qh1_bnds,
        },
        "holtsmark_alpha15_monopole_hom1kHz": {
            "Gu_holtsmark_kHz": float(rhl.x[0]), "n_host_1e18": float(rhl.x[1]),
            "Gz_VA2_per_1e18": float(rhl.x[2]), "Gy_VA2_per_1e18": float(rhl.x[3]),
            "R_yz": float(rhl.x[3] / rhl.x[2]), "rho_zy": float(rhl.x[4]),
            "chi2": float(rhl.fun), "dof": 7,
            "chi2_per_dof": hl_bnds["chi2_per_dof"],
            "birge_scale": hl_bnds["birge_scale"],
            "dchi2_vs_j2d": float(rhl.fun - rj.fun),
            "Gu_holtsmark_68_CI": hl_bnds["ci_68_nominal"],
            "Gu_holtsmark_95_CI": hl_bnds["ci_95_nominal"],
            "Gu_holtsmark_68_CI_birge": hl_bnds["ci_68_birge_rescaled"],
            "Gu_holtsmark_95_CI_birge": hl_bnds["ci_95_birge_rescaled"],
            "Gu_holtsmark_95_CI_ftest": hl_bnds["ci_95_ftest"],
            "c_holtsmark": c_holt,
            "fwhm_equal_widths_1_1": hl_eq11,
            "spline_max_err_mid": hl_spline_err,
            "profile_stats": hl_bnds,
        },
        "voigt_gauss_monopole_hom1kHz": {
            "Gu_gauss_kHz": float(rvg.x[0]), "n_host_1e18": float(rvg.x[1]),
            "Gz_VA2_per_1e18": float(rvg.x[2]), "Gy_VA2_per_1e18": float(rvg.x[3]),
            "R_yz": float(rvg.x[3] / rvg.x[2]), "rho_zy": float(rvg.x[4]),
            "chi2": float(rvg.fun), "dof": 7,
            "chi2_per_dof": vg_bnds["chi2_per_dof"],
            "birge_scale": vg_bnds["birge_scale"],
            "dchi2_vs_j2d": float(rvg.fun - rj.fun),
            "Gu_gauss_68_CI": vg_bnds["ci_68_nominal"],
            "Gu_gauss_95_CI": vg_bnds["ci_95_nominal"],
            "Gu_gauss_68_CI_birge": vg_bnds["ci_68_birge_rescaled"],
            "Gu_gauss_95_CI_birge": vg_bnds["ci_95_birge_rescaled"],
            "Gu_gauss_95_CI_ftest": vg_bnds["ci_95_ftest"],
            "exact_voigt_wofz_check": voigt_exact_check,
            "profile_stats": vg_bnds,
        },
        "jackknife_leave_one_out": jackknife,
        "parametric_coverage_mc": coverage_mc,
        "naive_higgins_alpha_z_0615": {
            "g0_kHz": float(rhig.x[0]), "n_host_1e18": float(rhig.x[1]),
            "rho_zy": float(rhig.x[4]), "chi2": float(rhig.fun), "dof": 7,
            "dchi2_vs_j2d": float(rhig.fun - rj.fun),
        },
        "alpha_z_scan": {"alpha_z_MHz_per_VA2": az_grid.tolist(), "chi2": az_chi2},
        "g0_profile": {
            "g0_kHz": g_scan.tolist(),
            "chi2_cross": cp.tolist(),
            "chi2_cross_quad": cpq.tolist(),
            "chi2_j2d": jp.tolist(),
            "chi2_holtsmark": hlp.tolist(),
            "chi2_quad_pure": qip.tolist(),
            "chi2_quad_hom1": qh1p.tolist(),
            "chi2_voigt": vgp.tolist(),
        },
    }


def main():
    # Load all available DFT JSONs (skip check_*.json which go into systematics_checks)
    dfts = {}
    systematics = {}
    for p in sorted(glob.glob(os.path.join(DFT_DIR, "*.json"))):
        bn = os.path.basename(p)
        with open(p) as f:
            d = json.load(f)
        if bn.startswith("check_"):
            systematics[bn[:-5]] = d
        else:
            dfts[d["tag"]] = d
    print(f"Loaded {len(dfts)} DFT JSONs: {list(dfts.keys())}")
    print(f"Loaded {len(systematics)} systematics JSONs: {list(systematics.keys())}")

    # Load Buckingham source defects (fail explicitly if any are missing)
    required_sources = ["Oh", "F90", "F90_sad", "F180", "vCa", "D211"]
    missing = [k for k in required_sources if not os.path.exists(os.path.join(BASE, f"relax_{k}_N3.out"))]
    if missing:
        raise FileNotFoundError(
            f"Missing Buckingham relaxation output(s) in {BASE}: "
            f"{[f'relax_{k}_N3.out' for k in missing]}. "
            f"Generate them with:\n"
            f"  g++ -O3 -std=c++17 buckingham.cpp -o buckingham\n"
            f"  for k in Oh F90 F90_sad F180 vCa D211; do ./buckingham relax $k 3 5.551928 > relax_${{k}}_N3.out; done"
        )
    sources = {kind: parse_relax_file(os.path.join(BASE, f"relax_{kind}_N3.out"))
               for kind in required_sources}
    print(f"Loaded {len(sources)} Buckingham sources: {list(sources.keys())}")

    # 1. Higgins 2025 comparison
    hig = compute_higgins_table(dfts)

    # 2. Residual width & Table B1 analysis
    rw = residual_width_full()

    # 3. Full target x source bath analysis (primary stiffness = exp_300K, raw P_ab & dv=3,6 A^3)
    primary_targets = [t for t in ["D211", "D211_K051", "D211_K026", "F90_sad", "F90", "F90_K051", "F180", "Oh"]
                       if t in dfts and "du_deps_MHz" in dfts[t]]
    primary_sources = [s for s in ["F90", "F90_sad", "F180", "D211", "vCa"] if s in sources]

    print("Precomputing anisotropic Green's function kernels...")
    xhats_300, L_300 = make_source_kernel(STIFFNESS_SETS["exp_300K"], nside=800, nphi=96)
    pair_results = {}
    for t in primary_targets:
        for s in primary_sources:
            key = f"{t}__{s}__rawP"
            pair_results[key] = analyze_pair(dfts[t], sources[s], xhats_300, L_300,
                                             STIFFNESS_SETS["exp_300K"], dv_override=None)
    # Also Gong-calibrated dv = 3.0 A^3 and intermediate dv = 6.0 A^3 for elastic/electric crossover
    for t in primary_targets:
        for s in ["F90", "D211", "F90_sad", "vCa"]:
            if s in sources:
                pair_results[f"{t}__{s}__dv3"] = analyze_pair(
                    dfts[t], sources[s], xhats_300, L_300, STIFFNESS_SETS["exp_300K"], dv_override=3.0
                )
        for s in ["F90", "vCa"]:
            if s in sources:
                pair_results[f"{t}__{s}__dv6"] = analyze_pair(
                    dfts[t], sources[s], xhats_300, L_300, STIFFNESS_SETS["exp_300K"], dv_override=6.0
                )

    # 4. Stiffness & dr^2 sensitivity on primary Site-2 candidates (D211, D211_K026, F90_sad) + Site-1 (F90)
    stiffness_sens = {}
    for sname, Cv in STIFFNESS_SETS.items():
        xh, Lk = make_source_kernel(Cv, nside=600, nphi=96)
        for t, s in [(t, "F90") for t in ["D211", "D211_K026", "D211_K051", "F90_sad", "F90"] if t in primary_targets] + \
                    ([("D211", "D211")] if "D211" in primary_targets else []):
            stiffness_sens[f"{sname}__{t}__{s}"] = analyze_pair(
                dfts[t], sources[s], xh, Lk, Cv, dv_override=None, fit_t1=False
            )

    dr2_sens = {}
    for dr2 in DR2_GRID:
        for t, s in [(t, "F90") for t in ["D211", "D211_K026", "D211_K051", "F90_sad", "F90"] if t in primary_targets] + \
                    ([("D211", "D211")] if "D211" in primary_targets else []):
            dr2_sens[f"dr2_{dr2:.4f}__{t}__{s}"] = analyze_pair(
                dfts[t], sources[s], xhats_300, L_300, STIFFNESS_SETS["exp_300K"],
                dv_override=None, dr2_fm2=dr2, fit_t1=True
            )

    # 5. Direct Poissonian 1/r^3 Monte Carlo verification on key pairs (n = 0.3, 0.8, 4.0e18 cm^-3)
    print("Running direct Poissonian Monte Carlo verifications (n_real=300000)...")
    x_mc, L_mc = make_source_kernel(STIFFNESS_SETS["exp_300K"], nside=2000, nphi=96)
    mc_checks = []
    mc_pairs = []
    if "D211" in primary_targets:
        mc_pairs += [("D211", "D211", 4.0e18), ("D211", "F90", 0.8e18)]
    if "D211_K026" in primary_targets:
        mc_pairs += [("D211_K026", "vCa", 4.0e18), ("D211_K026", "F90", 4.0e18)]
    if "D211_K051" in primary_targets:
        mc_pairs += [("D211_K051", "F90", 4.0e18)]
    if "F90_sad" in primary_targets:
        mc_pairs += [("F90_sad", "F90", 4.0e18)]
    if "F90" in primary_targets:
        mc_pairs += [("F90", "F90", 0.3e18)]
    for idx_m, (t, s, n_c) in enumerate(mc_pairs):
        mc_checks.append(direct_mc_verify(
            dfts[t], sources[s], x_mc, L_mc, STIFFNESS_SETS["exp_300K"],
            n_cm3=n_c, dv_override=None, n_real=300000, seed=2026 + idx_m
        ))
        print(f"  MC {t}+{s} n={n_c:.1e}: Gu MC={mc_checks[-1]['MC_IQR_Gu_kHz']:.3f} TH={mc_checks[-1]['TH_Gu_kHz']:.3f}, alpha_u={mc_checks[-1]['tail_CCDF_alpha_u']}", flush=True)

    # 5b. Basis-set propagation (D211_v3zFtz / D211 = 1.550x on u; Oh_v4z / Oh = 1.138x on u)
    basis_u_sens = {}
    for btag, u_fac in [("v2z_dz_1.00", 1.00), ("v4z_ratio_1.14", 305.04 / 268.13),
                        ("v3zFtz_ratio_1.55", 349.14 / 225.19), ("PBE0_ratio_1.045", 280.12 / 268.13)]:
        for t in [x for x in ["D211", "D211_K026", "D211_K051"] if x in primary_targets]:
            d_mod = dict(dfts[t])
            d_mod["du_deps_MHz"] = (np.array(dfts[t]["du_deps_MHz"]) * u_fac).tolist()
            if "du_dE_MHz_per_VA" in dfts[t]:
                d_mod["du_dE_MHz_per_VA"] = (np.array(dfts[t]["du_dE_MHz_per_VA"]) * u_fac).tolist()
            basis_u_sens[f"{btag}__{t}__F90"] = analyze_pair(
                d_mod, sources["F90"], xhats_300, L_300, STIFFNESS_SETS["exp_300K"],
                dv_override=None, fit_t1=True
            )

    # 5c. Mixed defect-bath & dielectric eps_r sensitivity on D211_K026
    mixed_and_epsr = {"mixtures": {}, "eps_r_sensitivity": {}}
    if "D211_K026" in primary_targets:
        t_d = dfts["D211_K026"]
        Cv300 = STIFFNESS_SETS["exp_300K"]
        K300 = (Cv300[0] + 2.0 * Cv300[1]) / 3.0
        du_d = np.array(t_d["du_deps_MHz"]); dV_d = np.array(t_d["dV_deps_VA2"])
        du_E = np.array(t_d["du_dE_MHz_per_VA"]); dV_E = np.array(t_d["dV_dE_VA2_per_VA"])
        Rp = np.array(t_d["R_principal"])
        pref_u = (np.pi * 1e-6 / 3.0) * 1000.0 * 4.0 * np.pi
        g_u5 = np.column_stack([np.ones(5), GZ5 / 1000.0, GY5 / 1000.0])
        g_05 = np.column_stack([np.zeros(5), GZ5 / 1000.0, GY5 / 1000.0])

        def _flat_src(sk, er=6.8):
            uniq, _, dn = unique_oh_sources(sources[sk], K300)
            samps = []
            for Pr, dr in uniq:
                eps = np.einsum("niljk,jk->nil", L_300, Pr)
                du = np.einsum("ab,nab->n", du_d, eps)
                dV = np.einsum("abcd,ncd->nab", dV_d, eps)
                if dn > 1e-4:
                    rd = xhats_300 @ dr
                    Ev = (KE_VA / er) * (3.0 * rd[:, None] * xhats_300 - dr[None, :])
                    du = du + Ev @ du_E
                    dV = dV + np.einsum("abc,nc->nab", dV_E, Ev)
                dVp = np.einsum("ai,nab,bj->nij", Rp, dV, Rp)
                samps.append(np.column_stack([du, dVp[:, 2, 2], dVp[:, 1, 1]]))
            return np.stack(samps, axis=0).reshape(-1, 3)

        fl_map = {sk: _flat_src(sk, 6.8) for sk in ["F90", "D211", "vCa"]}
        ks60, _ = fibonacci_sphere(60)
        for mname, ws in [("50F90_50D211", {"F90": 0.5, "D211": 0.5}),
                          ("50vCa_50F90", {"vCa": 0.5, "F90": 0.5}),
                          ("equal_F90_D211_vCa", {"F90": 1/3, "D211": 1/3, "vCa": 1/3})]:
            marg = sum(w * pref_u * np.mean(np.abs(fl_map[s]), axis=0) for s, w in ws.items())
            hu = sum(w * pref_u * np.mean(np.abs(fl_map[s] @ g_u5.T), axis=0) for s, w in ws.items())
            h0 = sum(w * pref_u * np.mean(np.abs(fl_map[s] @ g_05.T), axis=0) for s, w in ws.items())
            hex60 = sum(w * pref_u * np.mean(np.abs(fl_map[s] @ ks60.T), axis=0) for s, w in ws.items())
            sc = np.maximum(marg, 1e-12); kn = ks60 * sc[None, :]
            def _lmix(p):
                Lm = np.array([[np.exp(p[0]), 0, 0], [p[1], np.exp(p[2]), 0], [p[3], p[4], np.exp(p[5])]])
                pr = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", kn, Lm @ Lm.T, kn), 1e-30))
                return np.mean(((pr - hex60) / np.mean(hex60)) ** 2)
            pm = minimize(_lmix, np.zeros(6), method="BFGS").x
            Lm = np.array([[np.exp(pm[0]), 0, 0], [pm[1], np.exp(pm[2]), 0], [pm[3], pm[4], np.exp(pm[5])]])
            Sm = (Lm @ Lm.T) * np.outer(sc, sc)
            ge = np.sqrt(np.diag(Sm)); rm = Sm / np.outer(ge, ge)
            rb = min([minimize(lambda q: float(np.sum(((q[0] + q[2]*(N_ARR[:, None]+q[1])*hu[None, :4] - Y_EXP)/S_EXP)**2)),
                               [8.0, nh0, 1.0], bounds=[(0, 40), (0, 10), (1e-3, 100)]) for nh0 in [0.5, 1.0]], key=lambda z: z.fun)
            mixed_and_epsr["mixtures"][mname] = {
                "Gu_marg_kHz": float(marg[0]), "Gz_marg_VA2": float(marg[1] / 1000.0),
                "Gy_marg_VA2": float(marg[2] / 1000.0), "R_yz": float(marg[2] / marg[1]),
                "rho_uz": float(rm[0, 1]), "rho_uy": float(rm[0, 2]), "rho_zy": float(rm[1, 2]),
                "delta_pct_from_u": (100.0 * (hu - h0) / h0).tolist(),
                "pred_e_over_b": float(hu[4] / hu[1]),
                "table1_chi2_dof9": float(rb.fun), "table1_scale_s": float(rb.x[2]),
            }
        for sk in ["vCa", "F90"]:
            for er in [6.5, 6.8, 7.1]:
                fl_e = _flat_src(sk, er)
                ec_e = exact_1stable_fwhm_and_cauchy_fit(fl_e[None, :, :], n_cm3=1e18)
                re = ec_e["rho_matrix"]
                mixed_and_epsr["eps_r_sensitivity"][f"{sk}_epsr{er:.1f}"] = {
                    "Gu_marg_kHz": float(ec_e["marg_fwhm_kHz"][0]),
                    "R_yz": float(ec_e["marg_fwhm_kHz"][2] / ec_e["marg_fwhm_kHz"][1]),
                    "rho_uz": float(re[0, 1]), "rho_zy": float(re[1, 2]),
                }

    # 6. Collect convergence JSONs + static reference checks
    conv_summary = {}
    for tag, d in dfts.items():
        if tag not in primary_targets:
            conv_summary[tag] = {
                "kind": d["kind"], "basis": d.get("basis"), "H": d.get("half_cells"),
                "xc": d.get("xc"), "eps_amp": d.get("eps_amp"), "grids_level": d.get("grids_level"),
                "include_relaxed_pc_shell": d.get("include_relaxed_pc_shell"),
                "use_x2c": d.get("use_x2c", True), "sf_only": d.get("sf_only", False),
                "C4_mhz_fm2": d["eq"]["C4_mhz_fm2"], "L_mhz_fm2": d["eq"]["L_mhz_fm2"],
                "S_mhz_fm2": d["eq"]["S_mhz_fm2"], "Vzz": d["Vzz"], "eta": d["eta"],
                "iso": extract_iso(d),
            }

    payload = {
        "stiffness_sets_GPa": STIFFNESS_SETS,
        "buckingham_pure_caf2": {
            "a_eq_A": 5.551394, "E_fu_eV": -26.955171,
            "C11_GPa": 161.265, "C12_GPa": 55.663, "K_GPa": 90.864,
            "C44_clamped_GPa": 55.662, "C44_relaxed_GPa": 49.086,
            "Zener_A_relaxed": 0.9296, "d_uz_over_a_d_e_xy": -0.1281,
            "d_uz_over_a_d_gamma_xy": -0.06405,
            "kleinman_zeta_gamma_1xBuck": 0.2562,
            "kleinman_zeta_tensor": 0.5124,
        },
        "thf4_relativity_benchmark_dr2_00097": {
            "2C_SO_X2C_dL_MHz": -2.5117, "2C_SO_X2C_dS_MHz": -0.3173,
            "2C_SO_X2C_dL_plus_dS_MHz": -2.8290, "2C_SO_X2C_ddh_MHz": -2.6724,
            "2C_SO_X2C_Vzz_VA2": 51.670,
            "sf_X2C_ddh_MHz": -2.4680, "sf_X2C_naive_dL_MHz": -7.9468,
            "sf_X2C_Vzz_VA2": 55.690,
            "NR_dL_MHz": -0.3391, "NR_Vzz_VA2": 16.556,
        },
        "higgins_validation": hig,
        "residual_width_analysis": rw,
        "primary_pairs": pair_results,
        "stiffness_sensitivity": stiffness_sens,
        "dr2_sensitivity": dr2_sens,
        "basis_u_sensitivity": basis_u_sens,
        "mixed_bath_and_epsr_checks": mixed_and_epsr,
        "direct_mc_checks": mc_checks,
        "convergence_checks": conv_summary,
        "systematics_checks": systematics,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
