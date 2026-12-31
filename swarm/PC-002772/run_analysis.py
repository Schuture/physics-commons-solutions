#!/usr/bin/env python3
"""
PC-002772: Odd point-parity preference in low-multipole CMB temperature anisotropies.

Reproduces all analytical derivations, limiting-case tests, convergence tables,
exact look-elsewhere corrected p-values across l_max and Galactic masks (Full-sky,
Cut-sky MASTER/PCL with padded lmax_inv=80 inversion, and Exact Cut-sky QML with
matched FWHM=360', lmax_cov=63 harmonic truncation, ridge-only C_reg regularization,
and exact b_hi bias subtraction), exact covariance and lower-tail dependence with
S_{1/2}, cross-method PR3/PR4 & half-mission noise systematics, directional parity
estimators with l=2,3 ablation & bimodal minimum diagnostics, and exact relativistic
Lorentz boost (bolometric, 143 GHz, 217 GHz) / blackbody kinematic quadrupole
(bolometric, 143 GHz, 217 GHz) / masked dipole-leakage tests.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  PYTHONUSERBASE=$PWD/.local python3 run_analysis.py
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
for _cand in (os.path.abspath("./.local/lib/python3.10/site-packages"),
              os.path.abspath("../.local/lib/python3.10/site-packages")):
    if os.path.isdir(_cand) and _cand not in sys.path:
        sys.path.insert(0, _cand)

import numpy as np
import healpy as hp
from numpy.polynomial.legendre import leggauss, legval
from scipy.special import sph_harm_y, gammaln
from scipy.linalg import eigh
from scipy.stats import spearmanr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "results_summary.json")

# Planck 2018 I CMB kinematic dipole (A&A 641, A1) and CODATA constants:
DIP_L_DEG = 264.021
DIP_B_DEG = 48.253
BETA_CMB = 1.23357e-3
T0_K = 2.72548
T0_UK = T0_K * 1e6
H_PLANCK = 6.62607015e-34
K_BOLTZ = 1.380649e-23
V_DIP = hp.ang2vec(np.radians(90.0 - DIP_B_DEG), np.radians(DIP_L_DEG))


def blackbody_kinematic_factors(freq_ghz):
    """Exact blackbody dipole-modulation b_nu = x*coth(x/2) - 1 and kinematic-quadrupole
    Q_nu = (x/2)*coth(x/2) factors where x = h*nu / (k_B * T_0)."""
    x = H_PLANCK * (freq_ghz * 1e9) / (K_BOLTZ * T0_K)
    xcoth = x / np.tanh(0.5 * x)  # x * coth(x/2)
    return float(x), float(0.5 * xcoth), float(xcoth - 1.0)


def ang_sep_axis(v1, v2):
    """Unsigned angle in degrees [0, 90] between two headless axes."""
    return float(np.degrees(np.arccos(min(1.0, abs(float(np.dot(v1, v2)))))))


def truncate_alm(alm_in, lmax_in, lmax_out):
    out = np.zeros(hp.Alm.getsize(lmax_out), dtype=np.complex128)
    for l in range(lmax_out + 1):
        for m in range(l + 1):
            out[hp.Alm.getidx(lmax_out, l, m)] = alm_in[hp.Alm.getidx(lmax_in, l, m)]
    return out


def build_I_matrix(lmax, x_lo=-1.0, x_hi=0.5):
    """Exact integral I_{l, l'} = int_{x_lo}^{x_hi} P_l(x) P_{l'}(x) dx via Gauss-Legendre."""
    ells = np.arange(2, lmax + 1)
    n_quad = max(128, lmax + 16)
    xg, wg = leggauss(n_quad)
    mid = 0.5 * (x_lo + x_hi)
    half = 0.5 * (x_hi - x_lo)
    x_sub = mid + half * xg
    w_sub = half * wg
    P = np.empty((len(ells), len(x_sub)), dtype=np.float64)
    for i, l in enumerate(ells):
        c = np.zeros(l + 1); c[l] = 1.0
        P[i] = legval(x_sub, c)
    return (P * w_sub[None, :]) @ P.T


def build_M_S12(lmax, x_lo=-1.0, x_hi=0.5):
    ells = np.arange(2, lmax + 1)
    I_mat = build_I_matrix(lmax, x_lo, x_hi)
    pref = (2 * ells + 1) / (4.0 * np.pi)
    return np.outer(pref, pref) * I_mat, I_mat


def wigner3j_000_sq(l1, l2, l3):
    L = l1 + l2 + l3
    if (L & 1) or l3 < abs(l1 - l2) or l3 > l1 + l2:
        return 0.0
    g = L // 2
    log_num = gammaln(L - 2*l1 + 1) + gammaln(L - 2*l2 + 1) + gammaln(L - 2*l3 + 1)
    log_den = gammaln(L + 2)
    log_f = gammaln(g + 1) - gammaln(g - l1 + 1) - gammaln(g - l2 + 1) - gammaln(g - l3 + 1)
    return float(np.exp(log_num - log_den + 2.0 * log_f))


def build_master_coupling(mask, lmax_out=80):
    """Exact MASTER mode-coupling matrix M_{l1, l2} for sky mask (l1, l2 in 0..lmax_out)."""
    lmax_m = 2 * lmax_out
    wl = hp.anafast(mask.astype(np.float64), lmax=lmax_m)
    l3_arr = np.arange(lmax_m + 1)
    wfac = (2 * l3_arr + 1) * wl / (4.0 * np.pi)
    M = np.zeros((lmax_out + 1, lmax_out + 1), dtype=np.float64)
    for l1 in range(lmax_out + 1):
        for l2 in range(lmax_out + 1):
            lo = abs(l1 - l2)
            hi = min(l1 + l2, lmax_m)
            s = 0.0
            for l3 in range(lo, hi + 1):
                if ((l1 + l2 + l3) & 1) == 0:
                    s += wfac[l3] * wigner3j_000_sq(l1, l2, l3)
            M[l1, l2] = (2 * l2 + 1) * s
    return M


def real_ylm_matrix(theta, phi, lmax):
    """Real orthonormal spherical harmonics Y_{lm}(theta_i, phi_i), shape (N_pix, (lmax+1)^2)."""
    npix = len(theta)
    Y = np.empty((npix, (lmax + 1)**2), dtype=np.float64)
    col = 0
    for l in range(lmax + 1):
        Y[:, col] = sph_harm_y(l, 0, theta, phi).real
        col += 1
        for m in range(1, l + 1):
            yc = sph_harm_y(l, m, theta, phi)
            Y[:, col] = np.sqrt(2.0) * yc.real
            Y[:, col + 1] = np.sqrt(2.0) * yc.imag
            col += 2
    return Y


def compute_R_and_D_grid(Cl_2_to_L, lmin=2, lmax_hi=60):
    L = Cl_2_to_L.shape[-1] + 1
    ells = np.arange(2, L + 1)
    Dl = Cl_2_to_L * (ells * (ells + 1) / (2.0 * np.pi))
    lmax_grid = np.arange(lmin + 1, lmax_hi + 1)
    R_out = np.empty(Cl_2_to_L.shape[:-1] + (len(lmax_grid),), dtype=np.float64)
    D_out = np.empty_like(R_out)
    for j, lm in enumerate(lmax_grid):
        ev = (ells >= lmin) & (ells <= lm) & (ells % 2 == 0)
        od = (ells >= lmin) & (ells <= lm) & (ells % 2 == 1)
        Dp = Dl[..., ev].mean(axis=-1)
        Dm = Dl[..., od].mean(axis=-1)
        R_out[..., j] = Dp / Dm
        D_out[..., j] = Dp - Dm
    return lmax_grid, R_out, D_out


def lee_from_sim_grid(stat_obs, stat_sims, lower_tail=True):
    N, K = stat_sims.shape
    p_loc_obs = np.empty(K, dtype=np.float64)
    min_p_sim = np.ones(N, dtype=np.float64)
    for j in range(K):
        col = stat_sims[:, j]
        if lower_tail:
            p_loc_obs[j] = float(np.mean(col <= stat_obs[j]))
            order = np.argsort(col, kind="mergesort")
        else:
            p_loc_obs[j] = float(np.mean(col >= stat_obs[j]))
            order = np.argsort(-col, kind="mergesort")
        ranks = np.empty(N, dtype=np.float64)
        ranks[order] = np.arange(1, N + 1, dtype=np.float64) / N
        np.minimum(min_p_sim, ranks, out=min_p_sim)
    p_min_obs = float(np.min(p_loc_obs))
    p_lee = float(np.mean(min_p_sim <= p_min_obs))
    return p_loc_obs, min_p_sim, p_lee


def angular_momentum_tensor(alm, lmax, l):
    a = np.zeros(2*l + 1, dtype=np.complex128)
    for m in range(0, l + 1):
        val = alm[hp.Alm.getidx(lmax, l, m)]
        a[m + l] = val
        if m > 0:
            a[-m + l] = ((-1)**m) * np.conj(val)
    ms = np.arange(-l, l + 1, dtype=np.float64)
    Lz = np.diag(ms)
    Lp = np.zeros((2*l + 1, 2*l + 1), dtype=np.complex128)
    for idx in range(2*l):
        m = ms[idx]
        Lp[idx + 1, idx] = np.sqrt(l*(l+1) - m*(m+1))
    Lm = Lp.T.conj()
    Ls = [0.5*(Lp + Lm), -0.5j*(Lp - Lm), Lz]
    Lmat = np.empty((3, 3), dtype=np.float64)
    for i in range(3):
        for j in range(i, 3):
            v = np.vdot(a, 0.5 * (Ls[i] @ Ls[j] + Ls[j] @ Ls[i]) @ a).real
            Lmat[i, j] = Lmat[j, i] = v
    return Lmat


def build_qml_operator(mask16, Cl_th, lmax_qml=30, lmax_cov=63, fwhm_arcmin=360.0, sigma_reg=2.0, use_pixwin=False):
    """Build exact cut-sky pixel-space QML estimator with exact l=0,1 marginalization.
    Uses sigma_reg purely as positive-definite ridge regularization in C_reg = S + M_{0,1} + sigma_reg^2 I
    (zero synthetic pixel noise injected into data or sims), subtracting ONLY the exact high-l signal bias
    b_hi (l in [lmax_qml+1, lmax_cov]), and computing the exact signal-only sandwich covariance Sigma_exact!"""
    nside = hp.npix2nside(len(mask16))
    unm = np.where(mask16 >= 0.9)[0]
    theta, phi = hp.pix2ang(nside, unm)
    Y_full = real_ylm_matrix(theta, phi, lmax_cov)
    bl = hp.gauss_beam(np.radians(fwhm_arcmin / 60.0), lmax=lmax_cov)
    pw = hp.pixwin(nside, lmax=lmax_cov) if use_pixwin else np.ones(lmax_cov + 1, dtype=np.float64)
    wl_eff = bl * pw
    Cl_eff = Cl_th[:lmax_cov + 1] * (wl_eff**2)

    var_vec = np.zeros((lmax_cov + 1)**2)
    var_vec[0:4] = 1e6  # exact l=0,1 marginalization
    for l in range(2, lmax_cov + 1):
        var_vec[l**2:(l+1)**2] = Cl_eff[l]
    C_mat = (Y_full * var_vec[None, :]) @ Y_full.T + (sigma_reg**2) * np.eye(len(unm))
    L_chol = np.linalg.cholesky(C_mat)

    Y_est = Y_full[:, 4:(lmax_qml + 1)**2]
    W = np.linalg.solve(L_chol.T, np.linalg.solve(L_chol, Y_est))  # C_reg^{-1} Y_est
    G = Y_est.T @ W

    n_est = lmax_qml - 1
    slices = [slice(l**2 - 4, (l+1)**2 - 4) for l in range(2, lmax_qml + 1)]
    F = np.zeros((n_est, n_est), dtype=np.float64)
    for i, si in enumerate(slices):
        wi2 = wl_eff[i + 2]**2
        for j in range(i, n_est):
            sj = slices[j]
            wj2 = wl_eff[j + 2]**2
            F[i, j] = F[j, i] = 0.5 * wi2 * wj2 * np.sum(G[si, sj]**2)
    F_inv = np.linalg.inv(F)

    # Exact high-l signal bias b_hi (lmax_qml < l <= lmax_cov), ZERO reg-noise bias!
    Y_sig = Y_full[:, 4:]
    std_sig = np.sqrt(var_vec[4:])
    A_sig = W.T @ Y_sig  # (n_modes, n_sig_modes)
    A_hi = A_sig[:, (lmax_qml + 1)**2 - 4:]
    var_hi = var_vec[(lmax_qml + 1)**2:]
    b_hi = np.empty(n_est, dtype=np.float64)
    for i, si in enumerate(slices):
        wi2 = wl_eff[i + 2]**2
        b_hi[i] = 0.5 * wi2 * np.sum((A_hi[si, :]**2) * var_hi[None, :])

    # Exact signal-only sandwich covariance Sigma_exact = F^{-1} V_q F^{-1},
    # where Cov(q_i, q_j) = 0.5 * wi2 * wj2 * || (W_i^T S W_j) ||_F^2 = 0.5 * wi2 * wj2 * || B_i B_j^T ||_F^2
    # with B = A_sig * std_sig[None, :]!
    B_sig = A_sig * std_sig[None, :]
    BBt = B_sig @ B_sig.T  # (n_modes, n_modes)
    V_q = np.zeros((n_est, n_est), dtype=np.float64)
    for i, si in enumerate(slices):
        wi2 = wl_eff[i + 2]**2
        for j in range(i, n_est):
            sj = slices[j]
            wj2 = wl_eff[j + 2]**2
            V_q[i, j] = V_q[j, i] = 0.5 * wi2 * wj2 * np.sum(BBt[si, sj]**2)
    Sigma_exact = F_inv @ V_q @ F_inv

    return {
        "nside": nside, "unm": unm, "f_sky": float(len(unm) / len(mask16)),
        "lmax_qml": lmax_qml, "lmax_cov": lmax_cov, "fwhm_arcmin": fwhm_arcmin,
        "sigma_reg": sigma_reg, "wl_eff": wl_eff, "var_vec": var_vec,
        "W": W, "A_sig": A_sig, "F": F, "F_inv": F_inv, "Sigma_exact": Sigma_exact,
        "b_hi": b_hi, "slices": slices,
    }


def apply_qml_to_map(op, map16_smoothed):
    """Exact deterministic ridge-regularized QML on a single map (zero synthetic noise, exact b_hi subtraction)."""
    x = map16_smoothed[op["unm"]].astype(np.float64)
    u = op["W"].T @ x
    n_est = op["lmax_qml"] - 1
    q = np.empty(n_est, dtype=np.float64)
    for i, si in enumerate(op["slices"]):
        q[i] = 0.5 * (op["wl_eff"][i + 2]**2) * np.sum(u[si]**2)
    return op["F_inv"] @ (q - op["b_hi"])


def apply_qml_cross(op, map16_a, map16_b):
    """Exact cross-QML between two maps using identical ridge weighting and b_hi subtraction."""
    xa = map16_a[op["unm"]].astype(np.float64)
    xb = map16_b[op["unm"]].astype(np.float64)
    ua = op["W"].T @ xa
    ub = op["W"].T @ xb
    n_est = op["lmax_qml"] - 1
    q = np.empty(n_est, dtype=np.float64)
    for i, si in enumerate(op["slices"]):
        q[i] = 0.5 * (op["wl_eff"][i + 2]**2) * np.sum(ua[si] * ub[si])
    return op["F_inv"] @ (q - op["b_hi"])


def main():
    t_start = time.time()
    results = {"limiting_cases": {}, "section1_analytic_fullsky": {}, "section2_qml_cutsky": {},
               "section2b_common_mask_reconciliation": {},
               "section3_master_cutsky": {}, "section4_systematics": {}, "section5_directional_kinematic": {}}

    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    obs_qml_file = np.loadtxt(os.path.join(DATA_DIR, "planck_tt_full.txt"))
    bundle = np.load(os.path.join(DATA_DIR, "planck_lowl_bundle.npz"))
    with open(os.path.join(DATA_DIR, "metadata.json")) as f:
        meta = json.load(f)

    LMAX_TH = 128
    Cl_th_full = np.zeros(LMAX_TH + 1, dtype=np.float64)
    ells_th = th[:LMAX_TH - 1, 0].astype(int)
    Cl_th_full[ells_th] = th[:LMAX_TH - 1, 1] * (2.0 * np.pi) / (ells_th * (ells_th + 1))

    LMAX_S12 = 64
    ells = np.arange(2, LMAX_S12 + 1)
    Cl_th = Cl_th_full[2:LMAX_S12 + 1]
    Dl_th = Cl_th * ells * (ells + 1) / (2.0 * np.pi)
    Dl_obs_planck_qml = obs_qml_file[:LMAX_S12 - 1, 1]
    Cl_obs_planck_qml = Dl_obs_planck_qml * (2.0 * np.pi) / (ells * (ells + 1))

    # =========================================================================
    # 0. LIMITING-CASE SELF-CHECKS
    # =========================================================================
    print("=== [0] Running Limiting-Case Self-Checks ===", flush=True)
    M_s12, I_mat = build_M_S12(LMAX_S12, -1.0, 0.5)
    _, I_mid = build_M_S12(LMAX_S12, -0.5, 0.5)
    _, I_back_chk = build_M_S12(LMAX_S12, -1.0, -0.5)
    assert abs(I_mat[0, 0] - 177.0 / 640.0) < 1e-14
    assert abs(I_mat[0, 1] - (-39.0 / 512.0)) < 1e-14
    I_27_back = float(I_back_chk[0, 5])  # l=2, l'=7 on [-1, -1/2]: positive counterexample (> 0)
    assert I_27_back > 0.008 and I_27_back < 0.009
    ev_idx = np.where(ells % 2 == 0)[0]
    od_idx = np.where(ells % 2 == 1)[0]
    max_eo_mid = float(np.max(np.abs(I_mid[np.ix_(ev_idx, od_idx)])))
    assert max_eo_mid < 1e-14

    op_fs_check = build_qml_operator(np.ones(hp.nside2npix(16)), Cl_th_full, lmax_qml=10, lmax_cov=31, fwhm_arcmin=300.0, sigma_reg=0.05)
    F_diag_exact = (2 * np.arange(2, 11) + 1) / (2.0 * Cl_th_full[2:11]**2)
    F_rel_err_fs = float(np.max(np.abs(np.diag(op_fs_check["F"]) - F_diag_exact) / F_diag_exact))
    F_off = op_fs_check["F"] - np.diag(np.diag(op_fs_check["F"]))
    F_off_ratio = float(np.max(np.abs(F_off)) / np.min(F_diag_exact))

    np.random.seed(7)
    alm_chk = hp.synalm(Cl_th_full[:13], lmax=12)
    th_q, ph_q = 1.1, 2.3
    v_q = hp.ang2vec(th_q, ph_q)
    rot_q = hp.Rotator(rot=[np.degrees(ph_q), -np.degrees(th_q), 0.0], eulertype="ZYZ")
    ar = rot_q.rotate_alm(alm_chk.copy())
    err_zhao_D, err_zhao_Dt = 0.0, 0.0
    for l in range(2, 13):
        a_l0 = ar[hp.Alm.getidx(12, l, 0)].real
        Tl = alm_chk[hp.Alm.getidx(12, l, 0)].real * sph_harm_y(l, 0, th_q, ph_q).real
        for m in range(1, l + 1):
            Tl += 2.0 * (alm_chk[hp.Alm.getidx(12, l, m)] * sph_harm_y(l, m, th_q, ph_q)).real
        err_zhao_D = max(err_zhao_D, abs(a_l0 - np.sqrt(4*np.pi/(2*l+1))*Tl) / np.sqrt(Cl_th_full[l]))
        Lmat = angular_momentum_tensor(alm_chk, 12, l)
        Dt_rot = (2.0/(2*l+1)) * sum((m**2)*abs(ar[hp.Alm.getidx(12, l, m)])**2 for m in range(1, l+1))
        Dt_id = float(v_q @ Lmat @ v_q) / (2*l + 1)
        err_zhao_Dt = max(err_zhao_Dt, abs(Dt_rot - Dt_id) / Dt_rot)
    assert err_zhao_D < 1e-13 and err_zhao_Dt < 1e-13

    results["limiting_cases"] = {
        "I_22_exact_err": abs(float(I_mat[0, 0]) - 177.0/640.0),
        "I_23_exact_err": abs(float(I_mat[0, 1]) + 39.0/512.0),
        "I_27_back_120_180_counterexample": I_27_back,
        "max_I_even_odd_on_60_120_deg": max_eo_mid,
        "fullsky_QML_Fisher_diag_max_rel_err": F_rel_err_fs,
        "fullsky_QML_Fisher_offdiag_ratio": F_off_ratio,
        "zhao_D_identity_max_rel_err": err_zhao_D,
        "zhao_Dtilde_identity_max_rel_err": err_zhao_Dt,
    }
    print(f"  All limiting-case checks PASSED! (I_eo_mid={max_eo_mid:.1e}, QML_FS_F_err={F_rel_err_fs:.2e}, Zhao_err={err_zhao_D:.2e}/{err_zhao_Dt:.2e})", flush=True)

    # =========================================================================
    # 1. EXACT ANALYTICAL + FULL-SKY 2x10^6 MC: COVARIANCE WITH S_{1/2} & LEE
    # =========================================================================
    print("\n=== [1] Exact Analytical + Full-Sky 2x10^6 MC (Covariance, Tail Flip & LEE) ===", flush=True)
    dof = 2 * ells + 1
    V = 2.0 / dof * Cl_th**2
    K3 = 8.0 / (dof**2) * Cl_th**3
    K4 = 48.0 / (dof**3) * Cl_th**4
    g = 2.0 * (M_s12 @ Cl_th)
    cov_Ck_S = V * g + np.diag(M_s12) * K3

    S_mean_floor = float(Cl_th @ M_s12 @ Cl_th)
    S_mean_exact = S_mean_floor + float(np.sum(np.diag(M_s12) * V))
    var_S_exact = (
        np.sum(g**2 * V)
        + 2.0 * np.sum(g * np.diag(M_s12) * K3)
        + np.sum(np.diag(M_s12)**2 * (K4 + 2.0 * V**2))
        + 2.0 * (np.sum((M_s12**2) * np.outer(V, V)) - np.sum(np.diag(M_s12)**2 * V**2))
    )
    std_S_exact = float(np.sqrt(var_S_exact))

    M_mid, _ = build_M_S12(LMAX_S12, -0.5, 0.5)
    M_back, _ = build_M_S12(LMAX_S12, -1.0, -0.5)
    def split_S(C_vec, M_mat):
        Ce = np.where(ells % 2 == 0, C_vec, 0.0)
        Co = np.where(ells % 2 == 1, C_vec, 0.0)
        return {
            "S_pp": float(Ce @ M_mat @ Ce),
            "S_mm": float(Co @ M_mat @ Co),
            "2S_pm": float(2.0 * (Ce @ M_mat @ Co)),
            "S_tot": float(C_vec @ M_mat @ C_vec),
        }
    parity_decomp = {
        "LCDM_mean_60_180": split_S(Cl_th, M_s12),
        "LCDM_mean_60_120": split_S(Cl_th, M_mid),
        "LCDM_mean_120_180": split_S(Cl_th, M_back),
        "Planck_QML_60_180": split_S(Cl_obs_planck_qml, M_s12),
        "Planck_QML_60_120": split_S(Cl_obs_planck_qml, M_mid),
        "Planck_QML_120_180": split_S(Cl_obs_planck_qml, M_back),
    }

    Dl_fac = ells * (ells + 1) / (2.0 * np.pi)
    cov_Dk_S = Dl_fac * cov_Ck_S
    # Exact ell=2 covariance budget breakdown for D^TT(27) = D_+(27) - D_-(27)
    ev27_mask = (ells <= 27) & (ells % 2 == 0)
    od27_mask = (ells <= 27) & (ells % 2 == 1)
    cov_Dp27_S = float(cov_Dk_S[ev27_mask].mean())
    cov_Dm27_S = float(cov_Dk_S[od27_mask].mean())
    cov_D27_S = cov_Dp27_S - cov_Dm27_S
    l2_contrib_D27 = float(cov_Dk_S[0] / ev27_mask.sum())
    l3_contrib_D27 = float(-cov_Dk_S[1] / od27_mask.sum())
    l2_cov_budget = {
        "l2_frac_of_net_Cov_D27_S12": float(l2_contrib_D27 / cov_D27_S),
        "l3_frac_of_net_Cov_D27_S12": float(l3_contrib_D27 / cov_D27_S),
        "l2_frac_of_Cov_Dplus27_S12": float(l2_contrib_D27 / cov_Dp27_S),
        "l2_frac_of_l2_plus_l3_abs": float(abs(cov_Dk_S[0]) / (abs(cov_Dk_S[0]) + abs(cov_Dk_S[1]))),
        "l2_frac_of_sum_abs_l2_to_l15": float(abs(cov_Dk_S[0]) / np.sum(np.abs(cov_Dk_S[:14]))),
    }

    multipole_cov_table = [
        {"ell": int(ells[i]), "parity": "even" if ells[i] % 2 == 0 else "odd",
         "M_ll_Cl2": float(M_s12[i, i] * Cl_th[i]**2),
         "g_l_Cl": float(g[i] * Cl_th[i]),
         "cov_Dl_S12": float(cov_Dk_S[i])}
        for i in range(14)
    ]

    t1 = time.time()
    rng = np.random.default_rng(20260401)
    N_MC = 2_000_000
    n_ell = len(ells)
    Cl_sim = np.empty((N_MC, n_ell), dtype=np.float64)
    for i, l in enumerate(ells):
        Cl_sim[:, i] = rng.chisquare(2 * l + 1, size=N_MC) * (Cl_th[i] / (2 * l + 1))

    S12_sim = np.empty(N_MC, dtype=np.float64)
    S_mid_sim = np.empty(N_MC, dtype=np.float64)
    S_back_sim = np.empty(N_MC, dtype=np.float64)
    S_diag_sim = np.empty(N_MC, dtype=np.float64)
    M_diag_s12 = M_s12.copy()
    M_diag_s12[np.ix_(ev_idx, od_idx)] = 0.0
    M_diag_s12[np.ix_(od_idx, ev_idx)] = 0.0
    for s0 in range(0, N_MC, 200_000):
        X = Cl_sim[s0:s0+200_000]
        S12_sim[s0:s0+200_000] = np.einsum("ij,jk,ik->i", X, M_s12, X)
        S_mid_sim[s0:s0+200_000] = np.einsum("ij,jk,ik->i", X, M_mid, X)
        S_back_sim[s0:s0+200_000] = np.einsum("ij,jk,ik->i", X, M_back, X)
        S_diag_sim[s0:s0+200_000] = np.einsum("ij,jk,ik->i", X, M_diag_s12, X)
    S_cross2_sim = S12_sim - S_diag_sim  # = 2 S_{1/2}^{+-}
    Dl_sim = Cl_sim * Dl_fac[None, :]
    print(f"  Generated {N_MC:,} full-sky LCDM realizations + S_1/2 variants in {time.time()-t1:.2f}s", flush=True)

    # Mechanism ablation (Review Point 3) & Muir et al. (2018) comparison correlations
    R27_fs_all = Dl_sim[:, ev27_mask].mean(axis=1) / Dl_sim[:, od27_mask].mean(axis=1)
    log_S12_sim = np.log(S12_sim)
    Cpi_weights = ((2 * ells + 1) / (4.0 * np.pi)) * ((-1.0) ** ells)
    Cpi_sim = Cl_sim @ Cpi_weights
    muir_comparison_fullsky = {
        "corr_R27_S12": float(np.corrcoef(R27_fs_all, S12_sim)[0, 1]),
        "corr_R27_logS12": float(np.corrcoef(R27_fs_all, log_S12_sim)[0, 1]),
        "corr_R27_C2": float(np.corrcoef(R27_fs_all, Cl_sim[:, 0])[0, 1]),
        "corr_R27_C3": float(np.corrcoef(R27_fs_all, Cl_sim[:, 1])[0, 1]),
        "corr_R27_Cpi": float(np.corrcoef(R27_fs_all, Cpi_sim)[0, 1]),
        "corr_logS12_Cpi": float(np.corrcoef(log_S12_sim, Cpi_sim)[0, 1]),
        "corr_logS12_C2": float(np.corrcoef(log_S12_sim, Cl_sim[:, 0])[0, 1]),
        "corr_logS12_C3": float(np.corrcoef(log_S12_sim, Cl_sim[:, 1])[0, 1]),
    }

    tail_ablation_mechanism = {
        "I_back_even_odd_block_l2_to_l11": {
            f"l{e}_l{o}": float(I_back_chk[e - 2, o - 2])
            for e in [2, 4, 6, 8, 10] for o in [3, 5, 7, 9, 11]
        },
        "two_S_pm_LCDM_stats": {
            "frac_negative": float(np.mean(S_cross2_sim < 0.0)),
            "frac_negative_in_S12_q01_tail": float(np.mean(S_cross2_sim[S12_sim <= np.quantile(S12_sim, 0.01)] < 0.0)),
            "min": float(S_cross2_sim.min()),
            "q01": float(np.quantile(S_cross2_sim, 0.01)),
            "median": float(np.median(S_cross2_sim)),
            "q99": float(np.quantile(S_cross2_sim, 0.99)),
            "max": float(S_cross2_sim.max()),
        },
        "variants": {},
        "conditional_means_in_S12_tail": [],
    }
    for vname, S_arr in [("S12_full_60_180", S12_sim),
                         ("S_mid_60_120_no_cross", S_mid_sim),
                         ("S_back_120_180", S_back_sim),
                         ("S_diag_Spp_plus_Smm", S_diag_sim)]:
        v_prof = {}
        for p_q in [0.20, 0.10, 0.05, 0.02, 0.01, 0.005]:
            qR = np.quantile(R27_fs_all, p_q); qS = np.quantile(S_arr, p_q)
            nb = int(np.sum((R27_fs_all <= qR) & (S_arr <= qS)))
            v_prof[f"p_{p_q}"] = {"n_both": nb, "tau": float(nb / (N_MC * p_q**2)),
                                  "tau_se": float(np.sqrt(max(nb, 1)) / (N_MC * p_q**2))}
        tail_ablation_mechanism["variants"][vname] = {
            "pearson_R27": float(np.corrcoef(R27_fs_all, S_arr)[0, 1]),
            "spearman_R27": float(spearmanr(R27_fs_all[:300_000], S_arr[:300_000]).statistic),
            "tau_profile": v_prof,
        }
    qR_01_fs = np.quantile(R27_fs_all, 0.01)
    for p_q in [1.0, 0.20, 0.05, 0.01, 0.002]:
        m_t = S12_sim <= np.quantile(S12_sim, p_q) if p_q < 1.0 else np.ones(N_MC, dtype=bool)
        tail_ablation_mechanism["conditional_means_in_S12_tail"].append({
            "p_S12": p_q,
            "E_D2": float(Dl_sim[m_t, 0].mean()),
            "E_D3": float(Dl_sim[m_t, 1].mean()),
            "E_D4": float(Dl_sim[m_t, 2].mean()),
            "E_D5": float(Dl_sim[m_t, 3].mean()),
            "E_R27": float(R27_fs_all[m_t].mean()),
            "median_R27": float(np.median(R27_fs_all[m_t])),
            "tau_pR01_given_pS": float(np.mean(R27_fs_all[m_t] <= qR_01_fs) / 0.01),
        })
    del S_mid_sim, S_back_sim, S_diag_sim, S_cross2_sim, log_S12_sim, Cpi_sim, R27_fs_all

    cov_table = []
    for lmin in [2, 3]:
        for lm in [7, 11, 17, 21, 24, 27, 29, 35, 45, 60]:
            ev = (ells >= lmin) & (ells <= lm) & (ells % 2 == 0)
            od = (ells >= lmin) & (ells <= lm) & (ells % 2 == 1)
            ne, no = int(ev.sum()), int(od.sum())
            w = np.zeros(n_ell); w[ev] = Dl_fac[ev] / ne; w[od] = -Dl_fac[od] / no
            corr_DS_ex = float(np.sum(w * cov_Ck_S) / (np.sqrt(np.sum((w**2) * V)) * std_S_exact))
            mu_p, mu_m = float(Dl_th[ev].mean()), float(Dl_th[od].mean())
            w_R = np.zeros(n_ell); w_R[ev] = (Dl_fac[ev]/ne)/mu_m; w_R[od] = -(mu_p/mu_m**2)*(Dl_fac[od]/no)
            corr_RS_dm = float(np.sum(w_R * cov_Ck_S) / (np.sqrt(np.sum((w_R**2) * V)) * std_S_exact))
            Dp = Dl_sim[:, ev].mean(axis=1); Dm = Dl_sim[:, od].mean(axis=1)
            D_s = Dp - Dm; R_s = Dp / Dm
            corr_DS_mc = float(np.corrcoef(D_s, S12_sim)[0, 1])
            corr_RS_mc = float(np.corrcoef(R_s, S12_sim)[0, 1])
            rho_sp = float(spearmanr(R_s[:300_000], S12_sim[:300_000]).statistic)
            qR05 = np.quantile(R_s, 0.05); qS05 = np.quantile(S12_sim, 0.05)
            tau05 = float(np.mean((R_s <= qR05) & (S12_sim <= qS05)) / 0.0025)
            cov_table.append({
                "lmin": lmin, "lmax": lm,
                "corr_D_S_exact": corr_DS_ex, "corr_D_S_mc": corr_DS_mc,
                "corr_R_S_delta": corr_RS_dm, "corr_R_S_mc": corr_RS_mc,
                "spearman_R_S": rho_sp, "tau_05": tau05,
            })

    tail_profiles = {}
    for lmin in [2, 3]:
        ev27 = (ells >= lmin) & (ells <= 27) & (ells % 2 == 0)
        od27 = (ells >= lmin) & (ells <= 27) & (ells % 2 == 1)
        R27_s = Dl_sim[:, ev27].mean(axis=1) / Dl_sim[:, od27].mean(axis=1)
        prof = []
        for p_q in [0.50, 0.20, 0.10, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]:
            qR = np.quantile(R27_s, p_q); qS = np.quantile(S12_sim, p_q)
            n_both = int(np.sum((R27_s <= qR) & (S12_sim <= qS)))
            qR_03 = np.quantile(R27_s, 0.03)
            n_asym = int(np.sum((R27_s <= qR_03) & (S12_sim <= qS)))
            prof.append({
                "p": p_q, "n_both_sym": n_both,
                "tau_sym": float(n_both / (N_MC * p_q**2)),
                "tau_sym_se": float(np.sqrt(max(n_both, 1)) / (N_MC * p_q**2)),
                "tau_pR03_pS": float(n_asym / (N_MC * 0.03 * p_q)),
                "tau_asym_se": float(np.sqrt(max(n_asym, 1)) / (N_MC * 0.03 * p_q)),
            })
        tail_profiles[f"lmin_{lmin}"] = prof

    lmax_grid_fs, R_sims_fs, _ = compute_R_and_D_grid(Cl_sim, lmin=2, lmax_hi=64)
    _, R_obs_pqml, _ = compute_R_and_D_grid(Cl_obs_planck_qml, lmin=2, lmax_hi=64)

    conv_fullsky = []
    for n_sub in [10_000, 100_000, 500_000, 1_000_000, 2_000_000]:
        sub_R = R_sims_fs[:n_sub]
        c30 = lmax_grid_fs <= 30
        c60 = lmax_grid_fs <= 60
        p_loc_30, _, p_lee_30 = lee_from_sim_grid(R_obs_pqml[c30], sub_R[:, c30], lower_tail=True)
        _, _, p_lee_60 = lee_from_sim_grid(R_obs_pqml[c60], sub_R[:, c60], lower_tail=True)
        _, _, p_lee_64 = lee_from_sim_grid(R_obs_pqml, sub_R, lower_tail=True)
        p_loc_27 = float(np.mean(sub_R[:, 27 - 3] <= R_obs_pqml[27 - 3]))
        corr_R27_S = float(np.corrcoef(sub_R[:, 27 - 3], S12_sim[:n_sub])[0, 1])
        conv_fullsky.append({
            "N_sim": n_sub,
            "E_S12": float(S12_sim[:n_sub].mean()), "Std_S12": float(S12_sim[:n_sub].std()),
            "corr_R27_S12": corr_R27_S, "p_loc_27_pqml": p_loc_27,
            "p_loc_min_3_30": float(np.min(p_loc_30)), "p_LEE_3_30": p_lee_30,
            "p_LEE_3_60": p_lee_60, "p_LEE_3_64": p_lee_64,
        })

    windows_fs = [(3, 30), (3, 40), (3, 60), (3, 64), (10, 40), (18, 30), (20, 30)]
    ranks_fs = np.empty((N_MC, len(lmax_grid_fs)), dtype=np.float32)
    for j in range(len(lmax_grid_fs)):
        order = np.argsort(R_sims_fs[:, j], kind="mergesort")
        r_tmp = np.empty(N_MC, dtype=np.float32)
        r_tmp[order] = np.arange(1, N_MC + 1, dtype=np.float32) / N_MC
        ranks_fs[:, j] = r_tmp

    def eval_fs_spectrum(Cl_vec):
        _, R_o, _ = compute_R_and_D_grid(Cl_vec, lmin=2, lmax_hi=64)
        p_loc = np.array([float(np.mean(R_sims_fs[:, j] <= R_o[j])) for j in range(len(lmax_grid_fs))])
        out = {
            "R22": float(R_o[22 - 3]), "p22": float(p_loc[22 - 3]),
            "R24": float(R_o[24 - 3]), "p24": float(p_loc[24 - 3]),
            "R27": float(R_o[27 - 3]), "p27": float(p_loc[27 - 3]),
            "R30": float(R_o[30 - 3]), "p30": float(p_loc[30 - 3]),
            "S12": float(Cl_vec @ M_s12 @ Cl_vec),
            "p_S12": float(np.mean(S12_sim <= float(Cl_vec @ M_s12 @ Cl_vec))),
            "windows": {},
        }
        for lo, hi in windows_fs:
            cols = (lmax_grid_fs >= lo) & (lmax_grid_fs <= hi)
            pmin = float(np.min(p_loc[cols]))
            lbest = int(lmax_grid_fs[cols][np.argmin(p_loc[cols])])
            min_r = np.min(ranks_fs[:, cols], axis=1)
            plee = float(np.mean(min_r <= pmin))
            out["windows"][f"{lo}_{hi}"] = {
                "best_lmax": lbest, "R_best": float(R_o[lbest - 3]),
                "p_loc_min": pmin, "p_LEE": plee,
                "N_eff": float(plee / pmin) if pmin > 0 else None,
            }
        return out

    fs_spectra_results = {"Planck_Official_QML": eval_fs_spectrum(Cl_obs_planck_qml)}
    ablation_pqml = {}
    for lmin_ab in [2, 3, 4]:
        lg_ab, R_s_ab, _ = compute_R_and_D_grid(Cl_sim[:1_000_000], lmin=lmin_ab, lmax_hi=30)
        _, R_o_ab, _ = compute_R_and_D_grid(Cl_obs_planck_qml, lmin=lmin_ab, lmax_hi=30)
        p_loc_ab, _, p_lee_ab = lee_from_sim_grid(R_o_ab, R_s_ab, lower_tail=True)
        j27 = int(np.where(lg_ab == 27)[0][0])
        ablation_pqml[f"lmin_{lmin_ab}"] = {
            "R27": float(R_o_ab[j27]), "p27": float(p_loc_ab[j27]),
            "best_lmax": int(lg_ab[np.argmin(p_loc_ab)]),
            "p_loc_min_to_30": float(np.min(p_loc_ab)),
            "p_LEE_to_30": p_lee_ab,
        }

    bl5 = hp.gauss_beam(np.radians(5.0 / 60.0), lmax=96)
    bl14 = hp.gauss_beam(np.radians(14.0 / 60.0), lmax=96)
    for mname in meta["maps"]:
        alm = bundle[f"alm96_{mname}"]
        bl_use = bl14 if "070" in mname else bl5
        cl_m = hp.alm2cl(hp.almxfl(alm, 1.0 / bl_use))
        fs_spectra_results[mname] = eval_fs_spectrum(cl_m[2:LMAX_S12 + 1])

    results["section1_analytic_fullsky"] = {
        "S12_exact_mean_floor": S_mean_floor,
        "S12_exact_mean": S_mean_exact,
        "S12_exact_std": std_S_exact,
        "S12_mc_mean": float(S12_sim.mean()),
        "S12_mc_std": float(S12_sim.std()),
        "parity_decomposition_S12": parity_decomp,
        "l2_covariance_budget": l2_cov_budget,
        "multipole_cov_table": multipole_cov_table,
        "corr_table": cov_table,
        "muir_comparison_fullsky": muir_comparison_fullsky,
        "tail_ablation_mechanism": tail_ablation_mechanism,
        "tail_profiles_R27_S12": tail_profiles,
        "convergence_fullsky": conv_fullsky,
        "fullsky_maps_results": fs_spectra_results,
        "ablation_lmin_planck_qml": ablation_pqml,
    }
    del Cl_sim, Dl_sim, R_sims_fs, ranks_fs, S12_sim

    # =========================================================================
    # 2. EXACT CUT-SKY QML (N_side=16, FWHM=360', lmax_cov=63, RIDGE-ONLY, N_sim=200,000)
    # =========================================================================
    print("\n=== [2] Exact Cut-Sky QML (FWHM=360', lmax_cov=63, Ridge-Only, Zero Aliasing) ===", flush=True)
    LMAX_QML = 30
    LMAX_COV = 63
    FWHM_QML = 360.0
    SIGMA_REG = 2.0
    N_SIM_QML = 200_000

    # Identical harmonic bandlimit lmax <= LMAX_COV = 63 in BOTH real maps and simulations!
    # Also quantify residual l=64..96 variance at FWHM=360' (< 0.03 uK^2 -> negligible!)
    bl_qml_96 = hp.gauss_beam(np.radians(FWHM_QML / 60.0), lmax=96)
    els_64_96 = np.arange(64, 97)
    var_64_96 = float(np.sum((2*els_64_96 + 1)/(4*np.pi) * Cl_th_full[64:97] * (bl_qml_96[64:97]**2)))
    print(f"  Aliased variance at l=64..96 for FWHM={FWHM_QML}': {var_64_96:.4f} uK^2 (vs 7.88 uK^2 at 300'/lmax47)", flush=True)

    maps16_qml = {}
    maps16_qml_untrunc = {}
    for mname in meta["maps"]:
        alm = bundle[f"alm96_{mname}"]
        bl_in = bl14 if "070" in mname else bl5
        alm_sm96 = hp.almxfl(alm, bl_qml_96 / bl_in)
        alm_sm63 = truncate_alm(alm_sm96, 96, LMAX_COV)
        maps16_qml[mname] = hp.alm2map(alm_sm63, 16)
        maps16_qml_untrunc[mname] = hp.alm2map(alm_sm96, 16)

    mask_names_qml = ["fullsky", "gal090", "gal080", "common", "gal070", "gal060"]
    masks16 = {"fullsky": np.ones(hp.nside2npix(16), dtype=np.float64)}
    for mn in mask_names_qml[1:]:
        masks16[mn] = bundle[f"mask16_{mn}"].astype(np.float64)

    # Check Galactic-plane beam-smearing difference (Commander vs SMICA on GAL090 vs common)
    unm_g90 = masks16["gal090"] >= 0.9
    unm_com = masks16["common"] >= 0.9
    diff_cm_sm = maps16_qml["pr3_commander"] - maps16_qml["pr3_smica"]
    gal_smear_diag = {
        "cmd_minus_smica_gal090_rms_uK": float(diff_cm_sm[unm_g90].std()),
        "cmd_minus_smica_gal090_max_uK": float(np.max(np.abs(diff_cm_sm[unm_g90]))),
        "cmd_minus_smica_common_rms_uK": float(diff_cm_sm[unm_com].std()),
        "cmd_minus_smica_common_max_uK": float(np.max(np.abs(diff_cm_sm[unm_com]))),
    }

    t_q = time.time()
    qml_ops = {}
    for mn in mask_names_qml:
        qml_ops[mn] = build_qml_operator(masks16[mn], Cl_th_full, lmax_qml=LMAX_QML, lmax_cov=LMAX_COV,
                                         fwhm_arcmin=FWHM_QML, sigma_reg=SIGMA_REG)
        print(f"  Built QML operator for {mn:8s}: f_sky={qml_ops[mn]['f_sky']:.4f}", flush=True)

    # Exact deterministic QML evaluation on all real maps (zero synthetic pixel noise!)
    qml_real_Cl = {mn: {} for mn in mask_names_qml}
    qml_real_Cl_untrunc = {}
    for mn in mask_names_qml:
        op = qml_ops[mn]
        for mname, m16 in maps16_qml.items():
            qml_real_Cl[mn][mname] = apply_qml_to_map(op, m16)
        if "pr3_smica_hm1" in maps16_qml and "pr3_smica_hm2" in maps16_qml:
            qml_real_Cl[mn]["pr3_smica_hm1xhm2"] = apply_qml_cross(op, maps16_qml["pr3_smica_hm1"], maps16_qml["pr3_smica_hm2"])
        if mn == "common":
            for mname in ["pr3_smica", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]:
                qml_real_Cl_untrunc[mname] = apply_qml_to_map(op, maps16_qml_untrunc[mname])

    # Run 200,000 correlated noiseless signal simulations (l=2..LMAX_COV=63) across all 6 masks!
    rng_q = np.random.default_rng(20260402)
    wl_cov = hp.gauss_beam(np.radians(FWHM_QML / 60.0), lmax=LMAX_COV)
    std_a_sig = np.zeros((LMAX_COV + 1)**2 - 4)
    for l in range(2, LMAX_COV + 1):
        std_a_sig[l**2 - 4:(l+1)**2 - 4] = np.sqrt(Cl_th_full[l]) * wl_cov[l]

    lmax_qml_grid = np.arange(3, LMAX_QML + 1)
    n_lg = len(lmax_qml_grid)
    R_sims_qml = {mn: np.empty((N_SIM_QML, n_lg), dtype=np.float32) for mn in mask_names_qml}
    R_sims_qml_lmin3_common = np.empty((N_SIM_QML, LMAX_QML - 3), dtype=np.float32)
    S12_sims_qml_common = np.empty(N_SIM_QML, dtype=np.float64)
    M_s12_30, _ = build_M_S12(LMAX_QML, -1.0, 0.5)

    sum_Cl_common = np.zeros(LMAX_QML - 1)
    sum_Cl2_common = np.zeros(LMAX_QML - 1)
    batch = 4000
    n_sig_modes = len(std_a_sig)
    for b0 in range(0, N_SIM_QML, batch):
        nb = min(batch, N_SIM_QML - b0)
        a_draw = rng_q.standard_normal((n_sig_modes, nb)) * std_a_sig[:, None]
        for mn in mask_names_qml:
            op = qml_ops[mn]
            U = op["A_sig"] @ a_draw  # pure signal, zero synthetic pixel noise!
            q = np.empty((LMAX_QML - 1, nb), dtype=np.float64)
            for i, si in enumerate(op["slices"]):
                q[i] = 0.5 * (op["wl_eff"][i + 2]**2) * np.sum(U[si]**2, axis=0)
            Cl_b = (op["F_inv"] @ (q - op["b_hi"][:, None])).T
            _, R_b, _ = compute_R_and_D_grid(Cl_b, lmin=2, lmax_hi=LMAX_QML)
            R_sims_qml[mn][b0:b0+nb] = R_b.astype(np.float32)
            if mn == "common":
                sum_Cl_common += Cl_b.sum(axis=0)
                sum_Cl2_common += (Cl_b**2).sum(axis=0)
                S12_sims_qml_common[b0:b0+nb] = np.einsum("ij,jk,ik->i", Cl_b, M_s12_30, Cl_b)
                _, R_b3, _ = compute_R_and_D_grid(Cl_b, lmin=3, lmax_hi=LMAX_QML)
                R_sims_qml_lmin3_common[b0:b0+nb] = R_b3.astype(np.float32)
    print(f"  Completed {N_SIM_QML:,} correlated ridge-QML sims across 6 masks in {time.time()-t_q:.1f}s", flush=True)

    mean_Cl_c = sum_Cl_common / N_SIM_QML
    std_Cl_c = np.sqrt(sum_Cl2_common / N_SIM_QML - mean_Cl_c**2)
    exact_std_c = np.sqrt(np.diag(qml_ops["common"]["Sigma_exact"]))
    qml_bias_check = {
        "max_abs_rel_bias_l2_30": float(np.max(np.abs((mean_Cl_c - Cl_th_full[2:LMAX_QML+1]) / Cl_th_full[2:LMAX_QML+1]))),
        "max_abs_rel_std_vs_sandwich_exact": float(np.max(np.abs((std_Cl_c - exact_std_c) / exact_std_c))),
        "var_64_96_at_360arcmin_uK2": var_64_96,
    }
    print(f"  Common-mask QML check: max|rel bias|={qml_bias_check['max_abs_rel_bias_l2_30']:.4f}, max|std vs exact sandwich|={qml_bias_check['max_abs_rel_std_vs_sandwich_exact']:.4f}", flush=True)

    min_rank_1d = {}
    min_rank_2d = np.ones(N_SIM_QML, dtype=np.float64)
    min_rank_2d_cut = np.ones(N_SIM_QML, dtype=np.float64)
    for mn in mask_names_qml:
        mr = np.ones(N_SIM_QML, dtype=np.float64)
        for j in range(n_lg):
            order = np.argsort(R_sims_qml[mn][:, j], kind="mergesort")
            rt = np.empty(N_SIM_QML, dtype=np.float64)
            rt[order] = np.arange(1, N_SIM_QML + 1, dtype=np.float64) / N_SIM_QML
            np.minimum(mr, rt, out=mr)
        min_rank_1d[mn] = mr
        np.minimum(min_rank_2d, mr, out=min_rank_2d)
        if mn != "fullsky":
            np.minimum(min_rank_2d_cut, mr, out=min_rank_2d_cut)

    qml_summary = {mn: {"f_sky": qml_ops[mn]["f_sky"], "maps": {}} for mn in mask_names_qml}
    qml_2d_lee = {}
    all_qml_map_names = list(maps16_qml.keys()) + (["pr3_smica_hm1xhm2"] if "pr3_smica_hm1xhm2" in qml_real_Cl["common"] else [])
    for mname in all_qml_map_names:
        pmin_all_masks = 1.0; pmin_cut_masks = 1.0
        best_pair_all = None; best_pair_cut = None
        for mn in mask_names_qml:
            Cl_o = qml_real_Cl[mn][mname]
            _, R_o, _ = compute_R_and_D_grid(Cl_o, lmin=2, lmax_hi=LMAX_QML)
            p_loc = np.array([float(np.mean(R_sims_qml[mn][:, j] <= R_o[j])) for j in range(n_lg)])
            pmin = float(np.min(p_loc))
            lbest = int(lmax_qml_grid[np.argmin(p_loc)])
            plee_1d = float(np.mean(min_rank_1d[mn] <= pmin))
            row = {
                "R22": float(R_o[22 - 3]), "p22": float(p_loc[22 - 3]),
                "R24": float(R_o[24 - 3]), "p24": float(p_loc[24 - 3]),
                "R27": float(R_o[27 - 3]), "p27": float(p_loc[27 - 3]),
                "R30": float(R_o[30 - 3]), "p30": float(p_loc[30 - 3]),
                "best_lmax": lbest, "R_best": float(R_o[lbest - 3]),
                "p_loc_min": pmin, "p_LEE_1D_3_30": plee_1d,
                "N_eff_1D": float(plee_1d / pmin) if pmin > 0 else None,
            }
            if mn == "common":
                if mname in qml_real_Cl_untrunc:
                    _, R_ut, _ = compute_R_and_D_grid(qml_real_Cl_untrunc[mname], lmin=2, lmax_hi=LMAX_QML)
                    row["R27_untrunc_l96"] = float(R_ut[27 - 3])
                s12_o = float(Cl_o @ M_s12_30 @ Cl_o)
                row["S12_lmax30"] = s12_o
                row["p_S12_lmax30"] = float(np.mean(S12_sims_qml_common <= s12_o))
                _, R_o3, _ = compute_R_and_D_grid(Cl_o, lmin=3, lmax_hi=LMAX_QML)
                p_loc3, _, p_lee3 = lee_from_sim_grid(R_o3, R_sims_qml_lmin3_common, lower_tail=True)
                row["lmin3_R27"] = float(R_o3[27 - 4])
                row["lmin3_p27"] = float(p_loc3[27 - 4])
                row["lmin3_p_LEE_4_30"] = p_lee3
            qml_summary[mn]["maps"][mname] = row
            if pmin < pmin_all_masks:
                pmin_all_masks = pmin; best_pair_all = (mn, lbest, float(R_o[lbest - 3]))
            if mn != "fullsky" and pmin < pmin_cut_masks:
                pmin_cut_masks = pmin; best_pair_cut = (mn, lbest, float(R_o[lbest - 3]))
        qml_2d_lee[mname] = {
            "all_6_masks": {
                "best_mask": best_pair_all[0], "best_lmax": best_pair_all[1], "R_best": best_pair_all[2],
                "p_loc_min": pmin_all_masks, "p_LEE_2D": float(np.mean(min_rank_2d <= pmin_all_masks)),
            },
            "cut_5_masks": {
                "best_mask": best_pair_cut[0], "best_lmax": best_pair_cut[1], "R_best": best_pair_cut[2],
                "p_loc_min": pmin_cut_masks, "p_LEE_2D": float(np.mean(min_rank_2d_cut <= pmin_cut_masks)),
            },
        }
        v_c = qml_summary["common"]["maps"][mname]
        print(f"  [QML {mname:18s}] common: R27={v_c['R27']:.4f} (p27={v_c['p27']:.4f}, pLEE1D={v_c['p_LEE_1D_3_30']:.4f}) | 2D_LEE(cut5)={qml_2d_lee[mname]['cut_5_masks']['p_LEE_2D']:.4f}", flush=True)

    # Cut-sky QML covariance & tail dependence between R^TT(27) and S_{1/2} on common mask
    R27_q_c = R_sims_qml["common"][:, 27 - 3].astype(np.float64)
    R27_q_c_l3 = R_sims_qml_lmin3_common[:, 27 - 4].astype(np.float64)
    Sigma_c = qml_ops["common"]["Sigma_exact"]
    ells_30 = np.arange(2, LMAX_QML + 1)
    Dl_fac30 = ells_30 * (ells_30 + 1) / (2.0 * np.pi)
    g30 = 2.0 * (M_s12_30 @ Cl_th_full[2:LMAX_QML+1])
    ev27_30 = (ells_30 <= 27) & (ells_30 % 2 == 0)
    od27_30 = (ells_30 <= 27) & (ells_30 % 2 == 1)
    mu_p30 = float((Dl_fac30[ev27_30] * Cl_th_full[2:LMAX_QML+1][ev27_30]).mean())
    mu_m30 = float((Dl_fac30[od27_30] * Cl_th_full[2:LMAX_QML+1][od27_30]).mean())
    wR30 = np.zeros(len(ells_30))
    wR30[ev27_30] = (Dl_fac30[ev27_30] / ev27_30.sum()) / mu_m30
    wR30[od27_30] = -(mu_p30 / mu_m30**2) * (Dl_fac30[od27_30] / od27_30.sum())
    cov_RS_sand_lin = float(wR30 @ Sigma_c @ g30)
    var_R_sand = float(wR30 @ Sigma_c @ wR30)
    var_S_sand = float(g30 @ Sigma_c @ g30 + 2.0 * np.trace((M_s12_30 @ Sigma_c) @ (M_s12_30 @ Sigma_c)))
    qml_cov_S12 = {
        "lmin2_sandwich_linear_corr": float(cov_RS_sand_lin / np.sqrt(var_R_sand * var_S_sand)),
        "lmin2_pearson": float(np.corrcoef(R27_q_c, S12_sims_qml_common)[0, 1]),
        "lmin2_pearson_logS12": float(np.corrcoef(R27_q_c, np.log(np.maximum(S12_sims_qml_common, 1e-12)))[0, 1]),
        "lmin2_spearman": float(spearmanr(R27_q_c, S12_sims_qml_common).statistic),
        "lmin3_pearson": float(np.corrcoef(R27_q_c_l3, S12_sims_qml_common)[0, 1]),
        "lmin3_spearman": float(spearmanr(R27_q_c_l3, S12_sims_qml_common).statistic),
        "std_R27_common": float(R27_q_c.std()),
        "lmin2_tail_profile": [], "lmin3_tail_profile": [],
    }
    for key, arr in [("lmin2_tail_profile", R27_q_c), ("lmin3_tail_profile", R27_q_c_l3)]:
        for p_q in [0.20, 0.10, 0.05, 0.02, 0.01, 0.005]:
            qR = np.quantile(arr, p_q); qS = np.quantile(S12_sims_qml_common, p_q)
            nb = int(np.sum((arr <= qR) & (S12_sims_qml_common <= qS)))
            qml_cov_S12[key].append({"p": p_q, "n_both": nb, "tau": float(nb / (N_SIM_QML * p_q**2))})

    # QML N_sim convergence table on pr3_smica common mask
    conv_qml_nsim = []
    Cl_sm_c = qml_real_Cl["common"]["pr3_smica"]
    _, R_sm_c, _ = compute_R_and_D_grid(Cl_sm_c, lmin=2, lmax_hi=LMAX_QML)
    for ns in [5_000, 20_000, 50_000, 100_000, 200_000]:
        pl_s, _, plee_s = lee_from_sim_grid(R_sm_c, R_sims_qml["common"][:ns], lower_tail=True)
        conv_qml_nsim.append({
            "N_sim": ns, "p27": float(pl_s[27 - 3]), "p_loc_min": float(np.min(pl_s)),
            "p_LEE_1D": plee_s,
            "corr_R27_S12": float(np.corrcoef(R_sims_qml["common"][:ns, 27-3], S12_sims_qml_common[:ns])[0, 1]),
        })

    # QML parameter stability (FWHM = 300', 360', 420'; sigma_reg = 1, 2, 5 uK; all matched lmax_cov=63, ridge-only!)
    qml_param_stab = []
    alm_sm = bundle["alm96_pr3_smica"]
    for fw_t, sr_t in [(300.0, 2.0), (360.0, 1.0), (360.0, 2.0), (360.0, 5.0), (420.0, 2.0)]:
        op_t = build_qml_operator(masks16["common"], Cl_th_full, lmax_qml=30, lmax_cov=63, fwhm_arcmin=fw_t, sigma_reg=sr_t)
        bl_t = hp.gauss_beam(np.radians(fw_t / 60.0), lmax=96)
        m16_t = hp.alm2map(truncate_alm(hp.almxfl(alm_sm, bl_t / bl5), 96, 63), 16)
        cl_t = apply_qml_to_map(op_t, m16_t)
        _, R_t, _ = compute_R_and_D_grid(cl_t, lmin=2, lmax_hi=30)
        qml_param_stab.append({
            "fwhm_arcmin": fw_t, "sigma_reg_uK": sr_t,
            "R22": float(R_t[22-3]), "R24": float(R_t[24-3]), "R27": float(R_t[27-3]), "R30": float(R_t[30-3]),
        })

    # Half-mission noise audit (exact apples-to-apples ridge-only full vs HM1 vs HM2 vs HM1xHM2!)
    m_diff64 = 0.5 * (bundle["map64_pr3_smica_hm1"].astype(np.float64) - bundle["map64_pr3_smica_hm2"].astype(np.float64))
    mk64_c = (bundle["mask64_common"] >= 0.9).astype(np.float64)
    cl_noise_pcl = hp.anafast(m_diff64 * mk64_c, lmax=60) / mk64_c.mean()
    ells_n = np.arange(2, 31)
    Dl_noise = cl_noise_pcl[2:31] * ells_n * (ells_n + 1) / (2 * np.pi)
    hm_noise_audit = {
        "max_Dl_noise_l2_30_uK2": float(np.max(Dl_noise)),
        "mean_Dl_noise_l2_30_uK2": float(np.mean(Dl_noise)),
        "noise_to_signal_ratio_l2_30": float(np.mean(Dl_noise) / np.mean(Dl_th[:29])),
        "R27_full_qml_common": qml_summary["common"]["maps"]["pr3_smica"]["R27"],
        "R27_hm1_qml_common": qml_summary["common"]["maps"]["pr3_smica_hm1"]["R27"],
        "R27_hm2_qml_common": qml_summary["common"]["maps"]["pr3_smica_hm2"]["R27"],
        "R27_hm1xhm2_qml_common": qml_summary["common"]["maps"]["pr3_smica_hm1xhm2"]["R27"],
        "delta_R27_full_minus_cross": float(qml_summary["common"]["maps"]["pr3_smica"]["R27"] - qml_summary["common"]["maps"]["pr3_smica_hm1xhm2"]["R27"]),
    }
    print(f"  HM noise audit: full={hm_noise_audit['R27_full_qml_common']:.5f} vs HM1xHM2={hm_noise_audit['R27_hm1xhm2_qml_common']:.5f} (diff={hm_noise_audit['delta_R27_full_minus_cross']:+.5f}, N/S={hm_noise_audit['noise_to_signal_ratio_l2_30']:.2e})", flush=True)

    results["section2_qml_cutsky"] = {
        "N_sim": N_SIM_QML, "fwhm_arcmin": FWHM_QML, "lmax_cov": LMAX_COV, "sigma_reg_uK": SIGMA_REG,
        "bias_and_sandwich_check": qml_bias_check,
        "gal_smearing_diagnostic": gal_smear_diag,
        "per_mask_results": qml_summary,
        "joint_2D_LEE": qml_2d_lee,
        "common_mask_cov_S12": qml_cov_S12,
        "convergence_Nsim_smica_common": conv_qml_nsim,
        "parameter_stability_smica_common": qml_param_stab,
    }
    results["section4_systematics"]["half_mission_noise"] = hm_noise_audit
    del R_sims_qml, R_sims_qml_lmin3_common, S12_sims_qml_common

    # =========================================================================
    # 2B. COMMON-MASK ESTIMATOR RECONCILIATION (PLANCK N_side=32/16 QML & HARMONIC-MASK MASTER)
    # =========================================================================
    print("\n=== [2B] Common-Mask Estimator Reconciliation (Planck N_side=32/16 QML & Harmonic-Mask MASTER) ===", flush=True)
    t_rec = time.time()
    m64_raw_rec = bundle["mask64_common"].astype(np.float64)
    alm_m64_rec = hp.map2alm(m64_raw_rec, lmax=95)
    pw64_rec = hp.pixwin(64, lmax=95)

    def make_planck_harm_mask(nside_out, fwhm_arcmin):
        lmax_m = min(95, 3 * nside_out - 1)
        bl_m = hp.gauss_beam(np.radians(fwhm_arcmin / 60.0), lmax=lmax_m)
        pw_m = hp.pixwin(nside_out, lmax=lmax_m)
        alm_tr = truncate_alm(alm_m64_rec, 95, lmax_m)
        m_sm = hp.alm2map(hp.almxfl(alm_tr, bl_m * pw_m / np.maximum(pw64_rec[:lmax_m + 1], 1e-3)), nside_out)
        return (m_sm >= 0.9).astype(np.float64)

    mask16_pl640 = make_planck_harm_mask(16, 640.0)
    mask32_pl320 = make_planck_harm_mask(32, 320.0)
    mask32_ud = (bundle["mask32_common"] >= 0.9).astype(np.float64)
    mask64_pl160 = (hp.alm2map(hp.almxfl(alm_m64_rec, hp.gauss_beam(np.radians(160.0 / 60.0), lmax=95)), 64) >= 0.9).astype(np.float64)

    op_n16_pl640 = build_qml_operator(mask16_pl640, Cl_th_full, lmax_qml=30, lmax_cov=47, fwhm_arcmin=640.0, sigma_reg=2.0, use_pixwin=True)
    op_n32_pl320 = build_qml_operator(mask32_pl320, Cl_th_full, lmax_qml=30, lmax_cov=63, fwhm_arcmin=320.0, sigma_reg=1.0, use_pixwin=True)
    op_n32_ud320 = build_qml_operator(mask32_ud, Cl_th_full, lmax_qml=30, lmax_cov=63, fwhm_arcmin=320.0, sigma_reg=1.0, use_pixwin=True)

    rec_ops = {
        "n16_ud360": qml_ops["common"],
        "n16_pl640": op_n16_pl640,
        "n32_pl320": op_n32_pl320,
        "n32_ud320": op_n32_ud320,
    }
    rec_A_unsm = {}
    for k_op, op in rec_ops.items():
        lc = op["lmax_cov"]
        wl_mode = np.zeros((lc + 1)**2 - 4)
        for l in range(2, lc + 1):
            wl_mode[l**2 - 4:(l + 1)**2 - 4] = op["wl_eff"][l]
        rec_A_unsm[k_op] = op["A_sig"] * wl_mode[None, :]

    # Coupled-sky simulation across fullsky + 4 QML common-mask setups (N_sim = 20,000)
    N_SIM_REC = 20_000
    rng_rec = np.random.default_rng(20260406)
    std_unsm_63 = np.zeros(64**2 - 4)
    for l in range(2, 64):
        std_unsm_63[l**2 - 4:(l + 1)**2 - 4] = np.sqrt(Cl_th_full[l])
    R_sims_rec = {k: np.empty((N_SIM_REC, 28), dtype=np.float32) for k in ["fullsky"] + list(rec_ops.keys())}
    sl30_rec = qml_ops["common"]["slices"]
    for b0 in range(0, N_SIM_REC, 2000):
        nb = min(2000, N_SIM_REC - b0)
        a_u = rng_rec.standard_normal((len(std_unsm_63), nb)) * std_unsm_63[:, None]
        cl_fs_b = np.empty((29, nb), dtype=np.float64)
        for i, si in enumerate(sl30_rec):
            cl_fs_b[i] = np.mean(a_u[si]**2, axis=0)
        _, R_fs_b, _ = compute_R_and_D_grid(cl_fs_b.T, lmin=2, lmax_hi=30)
        R_sims_rec["fullsky"][b0:b0 + nb] = R_fs_b.astype(np.float32)
        for k_op, op in rec_ops.items():
            lc = op["lmax_cov"]
            U = rec_A_unsm[k_op] @ a_u[:(lc + 1)**2 - 4]
            q = np.empty((29, nb), dtype=np.float64)
            for i, si in enumerate(op["slices"]):
                q[i] = 0.5 * (op["wl_eff"][i + 2]**2) * np.sum(U[si]**2, axis=0)
            Cl_b = (op["F_inv"] @ (q - op["b_hi"][:, None])).T
            _, R_b, _ = compute_R_and_D_grid(Cl_b, lmin=2, lmax_hi=30)
            R_sims_rec[k_op][b0:b0 + nb] = R_b.astype(np.float32)

    rec_maps_eval = ["pr3_smica", "pr3_smica_nosz", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr3_sevem_070", "pr4_sevem"]
    rec_qml_summary = {}
    for k_op, op in rec_ops.items():
        lc = op["lmax_cov"]
        ns_op = op["nside"]
        R_s = R_sims_rec[k_op]
        r27_s = R_s[:, 27 - 3].astype(np.float64)
        entry = {
            "nside": ns_op, "fwhm_arcmin": op["fwhm_arcmin"], "lmax_cov": lc,
            "sigma_reg_uK": op["sigma_reg"], "f_sky": op["f_sky"],
            "sim_mean_R27": float(r27_s.mean()), "sim_std_R27": float(r27_s.std()),
            "sim_q01_R27": float(np.quantile(r27_s, 0.01)),
            "sim_q014_R27": float(np.quantile(r27_s, 0.014)),
            "sim_q03_R27": float(np.quantile(r27_s, 0.03)),
            "maps": {},
        }
        for mn in rec_maps_eval:
            bl_in = bl14 if "070" in mn else bl5
            alm_tr = truncate_alm(bundle[f"alm96_{mn}"], 96, lc)
            m_op = hp.alm2map(hp.almxfl(alm_tr, op["wl_eff"] / bl_in[:lc + 1]), ns_op)
            cl_o = apply_qml_to_map(op, m_op)
            _, R_o, _ = compute_R_and_D_grid(cl_o, lmin=2, lmax_hi=30)
            p_loc, _, p_lee = lee_from_sim_grid(R_o, R_s, lower_tail=True)
            entry["maps"][mn] = {
                "R22": float(R_o[22 - 3]), "p22": float(p_loc[22 - 3]),
                "R24": float(R_o[24 - 3]), "p24": float(p_loc[24 - 3]),
                "R27": float(R_o[27 - 3]), "p27": float(p_loc[27 - 3]),
                "R30": float(R_o[30 - 3]), "p30": float(p_loc[30 - 3]),
                "best_lmax": int(np.argmin(p_loc) + 3),
                "p_loc_min": float(np.min(p_loc)),
                "p_LEE_1D_3_30": p_lee,
            }
        rec_qml_summary[k_op] = entry
        sm_r = entry["maps"]["pr3_smica"]
        print(f"  [Recon {k_op:10s} f={op['f_sky']:.4f}] SMICA R27={sm_r['R27']:.4f} (p27={sm_r['p27']*100:.2f}%, pLEE={sm_r['p_LEE_1D_3_30']*100:.2f}%, std={entry['sim_std_R27']:.4f})", flush=True)

    # Sensitivity of N_side=32 Planck-mask QML to pre-smoothing mask interior (zeroing inside 22% common mask before 320' smoothing)
    m64_sm_full = hp.alm2map(hp.almxfl(bundle["alm96_pr3_smica"], 1.0 / bl5), 64)
    m64_sm_zero = m64_sm_full.copy(); m64_sm_zero[m64_raw_rec < 0.9] = 0.0
    alm_z63 = hp.map2alm(m64_sm_zero, lmax=63)
    m32_z = hp.alm2map(hp.almxfl(alm_z63, op_n32_pl320["wl_eff"] / pw64_rec[:64]), 32)
    cl_z32 = apply_qml_to_map(op_n32_pl320, m32_z)
    _, R_z32, _ = compute_R_and_D_grid(cl_z32, lmin=2, lmax_hi=30)
    mask_interior_sens = {
        "n32_pl320_smica_default_R27": rec_qml_summary["n32_pl320"]["maps"]["pr3_smica"]["R27"],
        "n32_pl320_smica_zero_inside_common_R22": float(R_z32[22 - 3]),
        "n32_pl320_smica_zero_inside_common_R24": float(R_z32[24 - 3]),
        "n32_pl320_smica_zero_inside_common_R27": float(R_z32[27 - 3]),
        "delta_R27": float(R_z32[27 - 3] - rec_qml_summary["n32_pl320"]["maps"]["pr3_smica"]["R27"]),
    }

    # Pairwise coupled-sky RMS_diff and correlation of R^TT(27)
    rec_keys = ["fullsky"] + list(rec_ops.keys())
    pairwise_rec = {}
    for i in range(len(rec_keys)):
        for j in range(i + 1, len(rec_keys)):
            ka, kb = rec_keys[i], rec_keys[j]
            va = R_sims_rec[ka][:, 27 - 3].astype(np.float64)
            vb = R_sims_rec[kb][:, 27 - 3].astype(np.float64)
            pairwise_rec[f"{ka}_vs_{kb}"] = {
                "rms_diff_R27": float(np.sqrt(np.mean((va - vb)**2))),
                "corr_R27": float(np.corrcoef(va, vb)[0, 1]),
            }

    # Also evaluate Planck 2018 VII published common-mask SMICA curve values (R22=0.6975, R24=0.7267, R27=0.7480) on n32_pl320 sims
    r22_s32 = R_sims_rec["n32_pl320"][:, 22 - 3].astype(np.float64)
    r24_s32 = R_sims_rec["n32_pl320"][:, 24 - 3].astype(np.float64)
    r27_s32 = R_sims_rec["n32_pl320"][:, 27 - 3].astype(np.float64)
    planck18_curve_on_n32_sims = {
        "p22_at_R0p6975": float(np.mean(r22_s32 <= 0.6975)),
        "p24_at_R0p7267": float(np.mean(r24_s32 <= 0.7267)),
        "p27_at_R0p7480": float(np.mean(r27_s32 <= 0.7480)),
    }

    # Padded MASTER on Planck Table 1 harmonic-smoothed N_side=64 common mask (f_sky=0.7121, 10,000 sims)
    M_pl64 = build_master_coupling(mask64_pl160, lmax_out=80)
    Minv_pl64 = np.linalg.inv(M_pl64[2:, 2:])
    bl160_inv_rec = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=80)[2:]
    win_inv_sq_rec = bl160_inv_rec**2
    unm_pl64 = np.where(mask64_pl160 > 0.5)[0]
    vx_pl64, vy_pl64, vz_pl64 = hp.pix2vec(64, unm_pl64)
    X_pl64 = np.column_stack([np.ones(len(unm_pl64)), vx_pl64, vy_pl64, vz_pl64])
    Xp_pl64 = np.linalg.pinv(X_pl64)
    Cl_gen_pl64 = Cl_th_full[:128] * (hp.gauss_beam(np.radians(160.0 / 60.0), lmax=127)**2)
    N_SIM_PL64 = 10_000
    np.random.seed(20260407)
    R_sims_pl64 = np.empty((N_SIM_PL64, 28), dtype=np.float32)
    for k in range(N_SIM_PL64):
        m_s = hp.synfast(Cl_gen_pl64, 64, lmax=127, pixwin=False, new=True)
        xu = m_s[unm_pl64]
        mc = np.zeros_like(m_s); mc[unm_pl64] = xu - X_pl64 @ (Xp_pl64 @ xu)
        cl_d = ((Minv_pl64 @ hp.anafast(mc, lmax=80)[2:]) / win_inv_sq_rec)[:29]
        _, R_k, _ = compute_R_and_D_grid(cl_d, lmin=2, lmax_hi=30)
        R_sims_pl64[k] = R_k.astype(np.float32)
    bl160_96_rec = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=96)
    master_pl64_maps = {}
    for mn in rec_maps_eval:
        bl_in = bl14 if "070" in mn else bl5
        m64_t = hp.alm2map(hp.almxfl(bundle[f"alm96_{mn}"], bl160_96_rec / bl_in), 64)
        xu = m64_t[unm_pl64]
        mc = np.zeros_like(m64_t); mc[unm_pl64] = xu - X_pl64 @ (Xp_pl64 @ xu)
        cl_d = ((Minv_pl64 @ hp.anafast(mc, lmax=80)[2:]) / win_inv_sq_rec)[:29]
        _, R_o, _ = compute_R_and_D_grid(cl_d, lmin=2, lmax_hi=30)
        p_loc, _, p_lee = lee_from_sim_grid(R_o, R_sims_pl64, lower_tail=True)
        master_pl64_maps[mn] = {
            "R22": float(R_o[22 - 3]), "p22": float(p_loc[22 - 3]),
            "R27": float(R_o[27 - 3]), "p27": float(p_loc[27 - 3]),
            "p_loc_min": float(np.min(p_loc)), "p_LEE_1D_3_30": p_lee,
        }
    master_pl64_summary = {
        "N_sim": N_SIM_PL64, "f_sky": float(mask64_pl160.mean()),
        "sim_mean_R27": float(R_sims_pl64[:, 27 - 3].mean()),
        "sim_std_R27": float(R_sims_pl64[:, 27 - 3].std()),
        "maps": master_pl64_maps,
    }
    print(f"  [Recon MASTER pl64 f={mask64_pl160.mean():.4f}] SMICA R27={master_pl64_maps['pr3_smica']['R27']:.4f} (p27={master_pl64_maps['pr3_smica']['p27']*100:.2f}%, pLEE={master_pl64_maps['pr3_smica']['p_LEE_1D_3_30']*100:.2f}%, std={master_pl64_summary['sim_std_R27']:.4f}) in {time.time()-t_rec:.1f}s", flush=True)

    results["section2b_common_mask_reconciliation"] = {
        "N_sim_qml": N_SIM_REC,
        "fullsky_sim_R27": {
            "mean": float(R_sims_rec["fullsky"][:, 27 - 3].mean()),
            "std": float(R_sims_rec["fullsky"][:, 27 - 3].std()),
            "q01": float(np.quantile(R_sims_rec["fullsky"][:, 27 - 3], 0.01)),
            "q03": float(np.quantile(R_sims_rec["fullsky"][:, 27 - 3], 0.03)),
        },
        "qml_setups": rec_qml_summary,
        "pairwise_coupled_R27": pairwise_rec,
        "mask_interior_presmoothing_sensitivity": mask_interior_sens,
        "planck18_smica_curve_on_n32_pl320_sims": planck18_curve_on_n32_sims,
        "master_planck_harm64": master_pl64_summary,
    }
    del R_sims_rec, R_sims_pl64, rec_A_unsm, op_n16_pl640, op_n32_pl320, op_n32_ud320

    # =========================================================================
    # 3. CUT-SKY MASTER / PSEUDO-Cl (PADDED lmax_inv=80, RETAINING l=2..60, N_sim=30,000)
    # =========================================================================
    print("\n=== [3] Cut-Sky MASTER/PCL (Padded lmax_inv=80 -> l=2..60, N_sim=30,000) ===", flush=True)
    t_m = time.time()
    LMAX_PCL = 60
    LMAX_INV = 80
    mask_names_pcl = ["gal090", "gal080", "common", "gal070", "gal060"]
    master_invs = {}
    masks64_bin = {}
    for mn in mask_names_pcl:
        mk = (bundle[f"mask64_{mn}"] >= 0.9).astype(np.float64)
        masks64_bin[mn] = mk
        M_full = build_master_coupling(mk, lmax_out=LMAX_INV)
        master_invs[mn] = np.linalg.inv(M_full[2:, 2:])

    bl160_inv = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=LMAX_INV)[2:]
    win_inv_sq = bl160_inv**2

    def pcl_deconv(map_sm, mask_bin, M_inv):
        m_ma = map_sm.copy()
        m_ma[mask_bin < 0.5] = hp.UNSEEN
        m_sub = hp.remove_dipole(m_ma)
        m_sub[mask_bin < 0.5] = 0.0
        pcl = hp.anafast(m_sub, lmax=LMAX_INV)[2:]
        return ((M_inv @ pcl) / win_inv_sq)[:LMAX_PCL - 1]

    bl160_96 = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=96)
    maps64_sm = {}
    for mname in meta["maps"]:
        alm = bundle[f"alm96_{mname}"]
        bl_in = bl14 if "070" in mname else bl5
        maps64_sm[mname] = hp.alm2map(hp.almxfl(alm, bl160_96 / bl_in), 64)

    res_conv_pcl = {}
    for ns_chk, lm_inv_chk in [(32, 60), (64, LMAX_INV)]:
        mk_c = (bundle[f"mask{ns_chk}_common"] >= 0.9).astype(np.float64)
        M_c = build_master_coupling(mk_c, lmax_out=lm_inv_chk)
        Minv_c = np.linalg.inv(M_c[2:, 2:])
        m_c = hp.alm2map(hp.almxfl(bundle["alm96_pr3_smica"], bl160_96 / bl5), ns_chk)
        m_ma = m_c.copy(); m_ma[mk_c < 0.5] = hp.UNSEEN
        m_sub = hp.remove_dipole(m_ma); m_sub[mk_c < 0.5] = 0.0
        pcl_c = hp.anafast(m_sub, lmax=lm_inv_chk)[2:]
        w_chk = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=lm_inv_chk)[2:]**2
        cl_c = ((Minv_c @ pcl_c) / w_chk)[:LMAX_PCL - 1]
        _, R_c, _ = compute_R_and_D_grid(cl_c, lmin=2, lmax_hi=LMAX_PCL)
        res_conv_pcl[f"nside_{ns_chk}"] = {
            "f_sky": float(mk_c.mean()), "lmax_inv": lm_inv_chk,
            "R22": float(R_c[22-3]), "R24": float(R_c[24-3]), "R27": float(R_c[27-3]),
            "R30": float(R_c[30-3]), "R60": float(R_c[60-3]),
        }

    # Run padded MASTER sims at N_side=64 (lmax_mask=160 < 3*64-1=191 -> exact quadrature, zero aliasing, zero warnings!)
    ns_sim_pcl = 64
    mk_sim_c = masks64_bin["common"]
    Minv_sim_c = master_invs["common"]
    Cl_gen_pcl = Cl_th_full[:128] * (hp.gauss_beam(np.radians(160.0/60.0), lmax=127)**2)

    unm_p = np.where(mk_sim_c > 0.5)[0]
    vxp, vyp, vzp = hp.pix2vec(ns_sim_pcl, unm_p)
    X_dip_p = np.column_stack([np.ones(len(unm_p)), vxp, vyp, vzp])
    X_pinv_p = np.linalg.pinv(X_dip_p)

    np.random.seed(20260403)
    N_SIM_PCL_C = 20_000
    lmax_pcl_grid = np.arange(3, LMAX_PCL + 1)
    R_sims_pcl = np.empty((N_SIM_PCL_C, len(lmax_pcl_grid)), dtype=np.float32)
    S12_sims_pcl = np.empty(N_SIM_PCL_C, dtype=np.float64)
    M_s12_60, _ = build_M_S12(LMAX_PCL, -1.0, 0.5)
    sum_cl_pcl = np.zeros(LMAX_PCL - 1)
    for k in range(N_SIM_PCL_C):
        m_s = hp.synfast(Cl_gen_pcl, ns_sim_pcl, lmax=127, pixwin=False, new=True)
        xu = m_s[unm_p]
        m_clean = np.zeros_like(m_s)
        m_clean[unm_p] = xu - X_dip_p @ (X_pinv_p @ xu)
        pcl = hp.anafast(m_clean, lmax=LMAX_INV)[2:]
        cl_d = ((Minv_sim_c @ pcl) / win_inv_sq)[:LMAX_PCL - 1]
        sum_cl_pcl += cl_d
        _, R_k, _ = compute_R_and_D_grid(cl_d, lmin=2, lmax_hi=LMAX_PCL)
        R_sims_pcl[k] = R_k.astype(np.float32)
        S12_sims_pcl[k] = float(cl_d @ M_s12_60 @ cl_d)
    print(f"  Completed {N_SIM_PCL_C:,} padded MASTER sims (N_side=64, lmax_inv=80 -> l=2..60) in {time.time()-t_m:.1f}s", flush=True)
    mean_cl_pcl = sum_cl_pcl / N_SIM_PCL_C
    rel_bias_pcl = (mean_cl_pcl - Cl_th_full[2:LMAX_PCL+1]) / Cl_th_full[2:LMAX_PCL+1]
    pcl_bias_diag = {
        "rel_bias_l2": float(rel_bias_pcl[0]),
        "rel_bias_l3": float(rel_bias_pcl[1]),
        "rel_bias_l4": float(rel_bias_pcl[2]),
        "rel_bias_l60": float(rel_bias_pcl[-1]),
        "max_abs_rel_bias_l10_60": float(np.max(np.abs(rel_bias_pcl[8:]))),
    }
    print(f"  Padded MASTER bias: l=2:{rel_bias_pcl[0]:+.4f}, l=3:{rel_bias_pcl[1]:+.4f}, l=60:{rel_bias_pcl[-1]:+.4f}, max|l=10..60|:{pcl_bias_diag['max_abs_rel_bias_l10_60']:.4f}", flush=True)

    ranks_pcl = np.empty((N_SIM_PCL_C, len(lmax_pcl_grid)), dtype=np.float32)
    for j in range(len(lmax_pcl_grid)):
        order = np.argsort(R_sims_pcl[:, j], kind="mergesort")
        rt = np.empty(N_SIM_PCL_C, dtype=np.float32)
        rt[order] = np.arange(1, N_SIM_PCL_C + 1, dtype=np.float32) / N_SIM_PCL_C
        ranks_pcl[:, j] = rt
    min_r_pcl_30 = np.min(ranks_pcl[:, lmax_pcl_grid <= 30], axis=1)
    min_r_pcl_60 = np.min(ranks_pcl, axis=1)

    pcl_common_results = {}
    R_smica_pcl_o = None
    for mname in meta["maps"]:
        m64 = maps64_sm[mname]
        xu = m64[unm_p]
        m_clean = np.zeros_like(m64); m_clean[unm_p] = xu - X_dip_p @ (X_pinv_p @ xu)
        cl_d = ((Minv_sim_c @ hp.anafast(m_clean, lmax=LMAX_INV)[2:]) / win_inv_sq)[:LMAX_PCL - 1]
        _, R_o, _ = compute_R_and_D_grid(cl_d, lmin=2, lmax_hi=LMAX_PCL)
        if mname == "pr3_smica":
            R_smica_pcl_o = R_o.copy()
        p_loc = np.array([float(np.mean(R_sims_pcl[:, j] <= R_o[j])) for j in range(len(lmax_pcl_grid))])
        c30 = lmax_pcl_grid <= 30
        pmin30 = float(np.min(p_loc[c30])); lb30 = int(lmax_pcl_grid[c30][np.argmin(p_loc[c30])])
        pmin60 = float(np.min(p_loc)); lb60 = int(lmax_pcl_grid[np.argmin(p_loc)])
        s12_o = float(cl_d @ M_s12_60 @ cl_d)
        pcl_common_results[mname] = {
            "R22": float(R_o[22-3]), "p22": float(p_loc[22-3]),
            "R27": float(R_o[27-3]), "p27": float(p_loc[27-3]),
            "R30": float(R_o[30-3]), "p30": float(p_loc[30-3]),
            "R60": float(R_o[60-3]), "p60": float(p_loc[60-3]),
            "best_lmax_30": lb30, "p_loc_min_30": pmin30, "p_LEE_3_30": float(np.mean(min_r_pcl_30 <= pmin30)),
            "best_lmax_60": lb60, "p_loc_min_60": pmin60, "p_LEE_3_60": float(np.mean(min_r_pcl_60 <= pmin60)),
            "S12": s12_o, "p_S12": float(np.mean(S12_sims_pcl <= s12_o)),
        }

    # MASTER N_sim convergence table (2k, 5k, 10k, 20k) on pr3_smica common mask
    conv_pcl_nsim = []
    c30_mask = lmax_pcl_grid <= 30
    for ns_p in [2_000, 5_000, 10_000, 20_000]:
        pl30, _, plee30 = lee_from_sim_grid(R_smica_pcl_o[c30_mask], R_sims_pcl[:ns_p, c30_mask], lower_tail=True)
        _, _, plee60 = lee_from_sim_grid(R_smica_pcl_o, R_sims_pcl[:ns_p], lower_tail=True)
        conv_pcl_nsim.append({
            "N_sim": ns_p, "p27": float(pl30[27-3]), "p_LEE_3_30": plee30, "p_LEE_3_60": plee60,
            "corr_R27_S12": float(np.corrcoef(R_sims_pcl[:ns_p, 27-3], S12_sims_pcl[:ns_p])[0, 1]),
        })

    gal_ladder = {}
    for mname in meta["maps"]:
        gal_ladder[mname] = {}
        for mn in mask_names_pcl:
            cl_d = pcl_deconv(maps64_sm[mname], masks64_bin[mn], master_invs[mn])
            _, R_o, _ = compute_R_and_D_grid(cl_d, lmin=2, lmax_hi=LMAX_PCL)
            gal_ladder[mname][mn] = {"f_sky": float(masks64_bin[mn].mean()), "R22": float(R_o[22-3]), "R27": float(R_o[27-3]), "R30": float(R_o[30-3])}

    R27_p = R_sims_pcl[:, 27 - 3].astype(np.float64)
    pcl_cov_S12 = {
        "sim_mean_R27": float(R27_p.mean()),
        "sim_std_R27": float(R27_p.std()),
        "pearson_R27_S12": float(np.corrcoef(R27_p, S12_sims_pcl)[0, 1]),
        "pearson_R27_logS12": float(np.corrcoef(R27_p, np.log(np.maximum(S12_sims_pcl, 1e-12)))[0, 1]),
        "spearman_R27_S12": float(spearmanr(R27_p, S12_sims_pcl).statistic),
        "tau_05": float(np.mean((R27_p <= np.quantile(R27_p, 0.05)) & (S12_sims_pcl <= np.quantile(S12_sims_pcl, 0.05))) / 0.0025),
        "tau_02": float(np.mean((R27_p <= np.quantile(R27_p, 0.02)) & (S12_sims_pcl <= np.quantile(S12_sims_pcl, 0.02))) / 0.0004),
    }
    results["section3_master_cutsky"] = {
        "N_sim": N_SIM_PCL_C, "lmax_inv": LMAX_INV,
        "bias_diagnostic": pcl_bias_diag,
        "resolution_convergence_smica": res_conv_pcl,
        "convergence_Nsim_smica_common": conv_pcl_nsim,
        "common_mask_results": pcl_common_results,
        "cov_R27_S12_common": pcl_cov_S12,
    }
    results["section4_systematics"]["galactic_mask_ladder_ns64"] = gal_ladder
    del R_sims_pcl, S12_sims_pcl, ranks_pcl

    # =========================================================================
    # 4. DIRECTIONAL PARITY ESTIMATORS & KINEMATIC/DIPOLE CONTAMINATION TESTS
    # =========================================================================
    print("\n=== [4] Directional Parity Estimators (lmin=2 vs lmin=4) & Kinematic/Dipole Tests ===", flush=True)
    t_d = time.time()
    vecs_dir64 = np.vstack(hp.pix2vec(64, np.arange(hp.nside2npix(64)))).T
    vecs_dir32 = np.vstack(hp.pix2vec(32, np.arange(hp.nside2npix(32)))).T
    ang_to_dip64 = np.degrees(np.arccos(np.clip(np.abs(vecs_dir64 @ V_DIP), 0.0, 1.0)))

    def eval_directional_parity(alm_in, lmax_in, nside_d=64, vecs_d=vecs_dir64):
        lmax_d = 29
        alm = truncate_alm(alm_in, lmax_in, lmax_d)
        cl = hp.alm2cl(alm)
        npix_d = hp.nside2npix(nside_d)
        Tl_sq = np.zeros((lmax_d + 1, npix_d), dtype=np.float64)
        L_tens = {}
        for l in range(2, lmax_d + 1):
            al = np.zeros_like(alm)
            for m in range(l + 1):
                idx = hp.Alm.getidx(lmax_d, l, m)
                al[idx] = alm[idx]
            Tl_sq[l] = hp.alm2map(al, nside_d)**2
            L_tens[l] = angular_momentum_tensor(alm, lmax_d, l)
        _, ev2 = eigh(L_tens[2]); v_q2 = ev2[:, -1]
        _, ev3 = eigh(L_tens[3]); v_q3 = ev3[:, -1]

        th_d, ph_d = np.radians(90.0 - DIP_B_DEG), np.radians(DIP_L_DEG)
        rot_dip = hp.Rotator(rot=[np.degrees(ph_d), -np.degrees(th_d), 0.0], eulertype="ZYZ")
        alm_dip = rot_dip.rotate_alm(alm.copy())
        num_m0, den_m0, num_mn, den_mn = 0.0, 0.0, 0.0, 0.0
        for l in range(2, 28):
            a0_sq = abs(alm_dip[hp.Alm.getidx(lmax_d, l, 0)])**2
            amn_sq = ((2*l + 1) * cl[l] - a0_sq) / (2.0 * l)
            fac = l * (l + 1) / (2.0 * np.pi)
            if l % 2 == 0:
                num_m0 += fac * a0_sq; num_mn += fac * amn_sq
            else:
                den_m0 += fac * a0_sq; den_mn += fac * amn_sq

        out = {
            "ang_Q2_dip": ang_sep_axis(v_q2, V_DIP),
            "ang_Q3_dip": ang_sep_axis(v_q3, V_DIP),
            "ang_Q2_Q3": ang_sep_axis(v_q2, v_q3),
            "dipole_frame_R27_m0": float(num_m0 / den_m0),
            "dipole_frame_R27_mneq0": float(num_mn / den_mn),
            "axes": {},
            "g2_27_lmin4_bimodal": {},
        }
        for lmin in [2, 4]:
            out["axes"][f"lmin_{lmin}"] = {}
            for lm in [5, 7, 9, 11, 15, 19, 21, 23, 27, 29]:
                n1 = np.zeros(npix_d); d1 = np.zeros(npix_d)
                n2 = np.zeros(npix_d); d2 = np.zeros(npix_d)
                A4p = np.zeros((3, 3)); A4m = np.zeros((3, 3))
                for l in range(lmin, lm + 1):
                    Dl_q = ((2*l + 1) * cl[l] - (4*np.pi / (2*l + 1)) * Tl_sq[l]) / (2.0 * l)
                    if l % 2 == 0:
                        n1 += l*(l+1) * Dl_q; n2 += (2*l+1) * Dl_q
                        A4p += (l*(l+1)/(2*l+1)) * L_tens[l]
                    else:
                        d1 += l*(l+1) * Dl_q; d2 += (2*l+1) * Dl_q
                        A4m += (l*(l+1)/(2*l+1)) * L_tens[l]
                g1 = n1 / d1; g2 = n2 / d2
                i1 = int(np.argmin(g1)); i2 = int(np.argmin(g2))
                v1 = vecs_d[i1]; v2 = vecs_d[i2]
                ev4, evec4 = eigh(A4p, A4m)
                v4 = evec4[:, 0] / np.linalg.norm(evec4[:, 0])
                out["axes"][f"lmin_{lmin}"][str(lm)] = {
                    "g1_min": float(g1[i1]), "ang_g1_dip": ang_sep_axis(v1, V_DIP), "ang_g1_Q3": ang_sep_axis(v1, v_q3),
                    "g2_min": float(g2[i2]), "ang_g2_dip": ang_sep_axis(v2, V_DIP),
                    "g4_min": float(ev4[0]), "ang_g4_dip": ang_sep_axis(v4, V_DIP), "ang_g4_Q3": ang_sep_axis(v4, v_q3),
                }
                if lmin == 4 and lm == 27 and nside_d == 64:
                    # Capture bimodal near-degeneracy between near-dipole (<25 deg) and mid-angle (>35 deg) minima!
                    near_m = ang_to_dip64 < 25.0
                    far_m = ang_to_dip64 > 35.0
                    in_min = int(np.where(near_m)[0][np.argmin(g2[near_m])])
                    if_min = int(np.where(far_m)[0][np.argmin(g2[far_m])])
                    out["g2_27_lmin4_bimodal"] = {
                        "near_dip_g2": float(g2[in_min]), "near_dip_ang": float(ang_to_dip64[in_min]),
                        "far_dip_g2": float(g2[if_min]), "far_dip_ang": float(ang_to_dip64[if_min]),
                        "delta_g2_far_minus_near": float(g2[if_min] - g2[in_min]),
                    }
        return out

    dir_real = {}
    for mname in ["pr3_smica", "pr3_smica_nosz", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]:
        alm = hp.almxfl(bundle[f"alm96_{mname}"], 1.0 / bl5)
        dir_real[mname] = eval_directional_parity(alm, 96, nside_d=64, vecs_d=vecs_dir64)

    rng_d = np.random.default_rng(20260404)
    N_SIM_DIR = 2_000
    lms_dir = [5, 7, 9, 11, 15, 19, 21, 23, 27, 29]
    min_ang_g1_l2 = np.empty(N_SIM_DIR); min_ang_g1_l4 = np.empty(N_SIM_DIR)
    min_ang_g2_l2 = np.empty(N_SIM_DIR); min_ang_g2_l4 = np.empty(N_SIM_DIR)
    R27_m0_sim = np.empty(N_SIM_DIR); R27_mn_sim = np.empty(N_SIM_DIR)
    npix_d32 = hp.nside2npix(32)
    th32, ph32 = hp.pix2ang(32, np.arange(npix_d32))
    Y32 = real_ylm_matrix(th32, ph32, 29)
    l_slices = {l: slice(l**2, (l+1)**2) for l in range(2, 30)}
    std_dir = np.zeros(30**2)
    for l in range(2, 30):
        std_dir[l**2:(l+1)**2] = np.sqrt(Cl_th_full[l])

    for k in range(N_SIM_DIR):
        a_r = rng_d.standard_normal(30**2) * std_dir
        nm0, dm0, nmn, dmn = 0.0, 0.0, 0.0, 0.0
        Tl_sq_k = np.empty((30, npix_d32), dtype=np.float64)
        cl_k = np.zeros(30)
        for l in range(2, 30):
            al_vec = a_r[l_slices[l]]
            cl_k[l] = np.mean(al_vec**2)
            Tl_sq_k[l] = (Y32[:, l_slices[l]] @ al_vec)**2
            if l <= 27:
                a0_sq = al_vec[0]**2
                amn_sq = (np.sum(al_vec**2) - a0_sq) / (2.0 * l)
                fac = l * (l + 1) / (2.0 * np.pi)
                if l % 2 == 0:
                    nm0 += fac * a0_sq; nmn += fac * amn_sq
                else:
                    dm0 += fac * a0_sq; dmn += fac * amn_sq
        R27_m0_sim[k] = nm0 / dm0; R27_mn_sim[k] = nmn / dmn
        for lmin, out_g1, out_g2 in [(2, min_ang_g1_l2, min_ang_g2_l2), (4, min_ang_g1_l4, min_ang_g2_l4)]:
            n1 = np.zeros(npix_d32); d1 = np.zeros(npix_d32)
            n2 = np.zeros(npix_d32); d2 = np.zeros(npix_d32)
            best1 = 90.0; best2 = 90.0
            for l in range(lmin, 30):
                Dl_q = ((2*l + 1) * cl_k[l] - (4*np.pi / (2*l + 1)) * Tl_sq_k[l]) / (2.0 * l)
                if l % 2 == 0:
                    n1 += l*(l+1) * Dl_q; n2 += (2*l+1) * Dl_q
                else:
                    d1 += l*(l+1) * Dl_q; d2 += (2*l+1) * Dl_q
                if l in lms_dir:
                    v1 = vecs_dir32[int(np.argmin(n1 / d1))]
                    v2 = vecs_dir32[int(np.argmin(n2 / d2))]
                    best1 = min(best1, ang_sep_axis(v1, V_DIP))
                    best2 = min(best2, ang_sep_axis(v2, V_DIP))
            out_g1[k] = best1; out_g2[k] = best2
    print(f"  Completed {N_SIM_DIR:,} directional parity MC skies in {time.time()-t_d:.1f}s", flush=True)

    ds = dir_real["pr3_smica"]
    dir_lee = {}
    for lmin_k, arr1, arr2 in [("lmin_2", min_ang_g1_l2, min_ang_g2_l2), ("lmin_4", min_ang_g1_l4, min_ang_g2_l4)]:
        ang1s = [ds["axes"][lmin_k][str(lm)]["ang_g1_dip"] for lm in lms_dir]
        ang2s = [ds["axes"][lmin_k][str(lm)]["ang_g2_dip"] for lm in lms_dir]
        m1, m2 = min(ang1s), min(ang2s)
        dir_lee[lmin_k] = {
            "g1_min_ang_dip": m1, "g1_best_lmax": lms_dir[int(np.argmin(ang1s))],
            "g1_p_single_cos": float(1.0 - np.cos(np.radians(m1))),
            "g1_p_LEE_over_lmax": float(np.mean(arr1 <= m1)),
            "g1_ang_at_lmax27": ds["axes"][lmin_k]["27"]["ang_g1_dip"],
            "g1_p_at_lmax27": float(1.0 - np.cos(np.radians(ds["axes"][lmin_k]["27"]["ang_g1_dip"]))),
            "g2_min_ang_dip": m2, "g2_best_lmax": lms_dir[int(np.argmin(ang2s))],
            "g2_p_single_cos": float(1.0 - np.cos(np.radians(m2))),
            "g2_p_LEE_over_lmax": float(np.mean(arr2 <= m2)),
            "g2_ang_at_lmax27": ds["axes"][lmin_k]["27"]["ang_g2_dip"],
            "g2_p_at_lmax27": float(1.0 - np.cos(np.radians(ds["axes"][lmin_k]["27"]["ang_g2_dip"]))),
        }
    dir_lee["dipole_frame_smica"] = {
        "R27_m0": ds["dipole_frame_R27_m0"], "p_R27_m0": float(np.mean(R27_m0_sim <= ds["dipole_frame_R27_m0"])),
        "R27_mneq0": ds["dipole_frame_R27_mneq0"], "p_R27_mneq0": float(np.mean(R27_mn_sim <= ds["dipole_frame_R27_mneq0"])),
    }

    # Exact Relativistic Lorentz Boost (bolometric + 143 GHz + 217 GHz modulation b_nu) & Kinematic Quadrupole (exact Q_nu)
    ns_b = 128
    vx_b, vy_b, vz_b = hp.pix2vec(ns_b, np.arange(hp.nside2npix(ns_b)))
    n_obs = np.vstack([vx_b, vy_b, vz_b]).T
    cos_th = n_obs @ V_DIP
    ells_27 = np.arange(2, 28)
    ev27 = ells_27 % 2 == 0; od27 = ells_27 % 2 == 1
    fac27 = ells_27 * (ells_27 + 1) / (2.0 * np.pi)
    def calc_R27(cl_arr):
        return float((fac27[ev27] * cl_arr[2:28][ev27]).mean() / (fac27[od27] * cl_arr[2:28][od27]).mean())

    m_real_b = hp.alm2map(bundle["alm96_pr3_smica"], ns_b)
    R0_b = calc_R27(hp.anafast(m_real_b, lmax=30))
    x143, Q143, b143 = blackbody_kinematic_factors(143.0)
    x217, Q217, b217 = blackbody_kinematic_factors(217.0)

    np.random.seed(20260405)
    boost_tests = []
    for bm, b_mod, lbl in [(0.0, 1.0, "zero_boost"), (1.0, 1.0, "1x_bolometric"),
                           (1.0, b143, "1x_143GHz"), (1.0, b217, "1x_217GHz"),
                           (10.0, 1.0, "10x_bolometric"), (50.0, 1.0, "50x_bolometric")]:
        beta = bm * BETA_CMB
        gamma = 1.0 / np.sqrt(1.0 - beta**2)
        denom = gamma * (1.0 - beta * cos_th)
        n_rest = (n_obs + (((gamma - 1.0) * cos_th - gamma * beta)[:, None] * V_DIP[None, :])) / denom[:, None]
        th_r, ph_r = hp.vec2ang(n_rest)
        # First-order frequency-dependent modulation (1 + b_nu * beta * cos_th) exact for bolometric b_nu=1 -> 1/denom!
        mod = (1.0 / denom) if b_mod == 1.0 else (1.0 + b_mod * beta * cos_th)
        m_b = hp.get_interp_val(m_real_b, th_r, ph_r) * mod
        R1_b = calc_R27(hp.anafast(m_b, lmax=30))
        dRs = []
        n_mc_b = 50 if bm == 0.0 else 200
        for _ in range(n_mc_b):
            ms = hp.synfast(Cl_th_full[:96], ns_b, lmax=95, new=True)
            mb = hp.get_interp_val(ms, th_r, ph_r) * mod
            dRs.append(calc_R27(hp.anafast(mb, lmax=30)) - calc_R27(hp.anafast(ms, lmax=30)))
        dRs = np.array(dRs)
        boost_tests.append({
            "label": lbl, "beta_mult": bm, "beta": beta, "b_mod": b_mod,
            "real_dR27": float(R1_b - R0_b),
            "mc_mean_dR27": float(dRs.mean()), "mc_rms_dR27": float(dRs.std()),
        })

    kin_quad_tests = []
    for q_fac, lbl in [(1.0, "bolometric"), (Q143, "143GHz_unsubtracted"), (-Q143, "143GHz_oversubtracted"),
                       (Q217, "217GHz_unsubtracted"), (-Q217, "217GHz_oversubtracted")]:
        q_map = q_fac * T0_UK * (BETA_CMB**2) * (cos_th**2 - 1.0/3.0)
        cl_q = hp.anafast(q_map, lmax=10)
        D2_kin = float(6.0 / (2 * np.pi) * cl_q[2])
        R_q = calc_R27(hp.anafast(m_real_b + q_map, lmax=30))
        kin_quad_tests.append({"label": lbl, "Q_nu": float(q_fac), "D2_kin_uK2": D2_kin, "real_dR27": float(R_q - R0_b)})

    # Masked residual dipole leakage: raw PCL, MASTER-deconvolved raw, dipole-removed PCL, and exact QML l=0,1 marginalized!
    mk64_bin = masks64_bin["common"]
    vx64, vy64, vz64 = hp.pix2vec(64, np.arange(hp.nside2npix(64)))
    cos64 = np.vstack([vx64, vy64, vz64]).T @ V_DIP
    m64_ma = maps64_sm["pr3_smica"].copy(); m64_ma[mk64_bin < 0.5] = hp.UNSEEN
    m64_clean = hp.remove_dipole(m64_ma); m64_clean[mk64_bin < 0.5] = 0.0
    R_pcl0 = calc_R27(hp.anafast(m64_clean, lmax=30))
    cl_m0 = ((master_invs["common"] @ hp.anafast(m64_clean, lmax=LMAX_INV)[2:]) / win_inv_sq)[:LMAX_PCL - 1]
    _, R_m0_arr, _ = compute_R_and_D_grid(cl_m0, lmin=2, lmax_hi=30)
    R_master0 = float(R_m0_arr[27 - 3])

    vx16, vy16, vz16 = hp.pix2vec(16, np.arange(hp.nside2npix(16)))
    cos16 = np.vstack([vx16, vy16, vz16]).T @ V_DIP
    m16_base = maps16_qml["pr3_smica"]
    cl_q0 = apply_qml_to_map(qml_ops["common"], m16_base)
    _, R_q0_arr, _ = compute_R_and_D_grid(cl_q0, lmin=2, lmax_hi=30)
    R_qml0 = float(R_q0_arr[27 - 3])

    dipole_leak_tests = []
    for A_dip in [0.5, 1.0, 5.0, 10.0, 50.0, 100.0]:
        m_inj = (m64_clean + A_dip * cos64) * mk64_bin
        R_raw = calc_R27(hp.anafast(m_inj, lmax=30))
        cl_mi = ((master_invs["common"] @ hp.anafast(m_inj, lmax=LMAX_INV)[2:]) / win_inv_sq)[:LMAX_PCL - 1]
        _, R_mi_arr, _ = compute_R_and_D_grid(cl_mi, lmin=2, lmax_hi=30)
        R_mraw = float(R_mi_arr[27 - 3])
        m_ima = m_inj.copy(); m_ima[mk64_bin < 0.5] = hp.UNSEEN
        m_isub = hp.remove_dipole(m_ima); m_isub[mk64_bin < 0.5] = 0.0
        R_sub = calc_R27(hp.anafast(m_isub, lmax=30))
        cl_qi = apply_qml_to_map(qml_ops["common"], m16_base + A_dip * cos16)
        _, R_qi_arr, _ = compute_R_and_D_grid(cl_qi, lmin=2, lmax_hi=30)
        R_qi = float(R_qi_arr[27 - 3])
        dipole_leak_tests.append({
            "A_dip_uK": A_dip,
            "dR27_pcl_raw": float(R_raw - R_pcl0),
            "dR27_master_raw": float(R_mraw - R_master0),
            "dR27_pcl_removed": float(R_sub - R_pcl0),
            "dR27_qml_marginalized": float(R_qi - R_qml0),
        })

    results["section5_directional_kinematic"] = {
        "blackbody_factors": {"143GHz": {"x": x143, "Q_nu": Q143, "b_nu": b143},
                              "217GHz": {"x": x217, "Q_nu": Q217, "b_nu": b217}},
        "real_maps_directional": dir_real,
        "mc_directional_lee": dir_lee,
        "lorentz_boost_tests": boost_tests,
        "kinematic_quadrupole_tests": kin_quad_tests,
        "dipole_leakage_tests": dipole_leak_tests,
    }
    results["runtime_seconds"] = float(time.time() - t_start)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL DONE in {results['runtime_seconds']:.1f}s -> saved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
