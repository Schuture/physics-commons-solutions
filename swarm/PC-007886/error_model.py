"""
error_model.py — Count- and correlated-systematics covariance model for ALICE 3
and consistent covariance propagation across all 1D and 2D dilepton observables.

Calibrated directly to:
  - ALICE 3 Letter of Intent (CERN-LHCC-2022-009, arXiv:2211.02491), Tables 2-4 &
    Sec. 3.3.3 (Figs. 53-60):
      * 1-year central (0-10%) benchmark: L_int = 5.6 nb^-1, |eta_e| < 0.8 (Sec. 3.3.3.1, Figs. 53-57)
      * 6-year central (0-10%) midrapidity benchmark: L_int = 35 nb^-1 (Table 2: 33.6 nb^-1),
        keeping the published Sec. 3.3.3.1 central |eta_e| < 0.8 acceptance & simulated S/B(M)
      * Author full-barrel extrapolation: |eta_e| < 1.75 (ALICE 3 barrel outer TOF+RICH
        coverage from Table 4 & Sec. 3.3.3.3; simulated in Sec. 3.3.3.2 Figs. 58-59 only for
        semi-central 30-50% v2), tested with both constant LoI S/B and MC-scaled S/B(M)
      * DCA_ee <= 1.2 sigma (76% prompt eff, 95% cc / 98% bb rejection), TOF+RICH PF1
      * 5% correlated pair tracking/matching/PID efficiency (+ 2.5% local bin residual)
      * 0.02% combinatorial R-factor bias (b * B / N_exc)
      * 10% light-flavor cocktail (eta/eta', omega, phi) & 15% residual heavy-flavor
  - ALICE Run 2 central Pb-Pb 5.02 TeV (arXiv:2308.16704, Sec. 3.3 & Fig. 5):
      * pT-dependence of combinatorial B/S (T_comb = 0.19 GeV)
  - Exact acceptance-weighted Cramér-Rao statistical precision for lambda_theta^HX(M, pT)
    including simultaneous (ln S, lambda) statistical correlation rho_yl.
"""

from __future__ import annotations
import numpy as np
from scipy import optimize
import fireball_and_pol as fp


# Contiguous non-overlapping mass bin widths covering [0.25, 1.575] GeV around
# Ms = [0.30, 0.40, 0.50, 0.60, 0.70, 0.775, 0.85, 0.95, 1.05, 1.20, 1.35, 1.50]
DEFAULT_DMS = np.array([0.10, 0.10, 0.10, 0.10, 0.0875, 0.075, 0.0875, 0.10, 0.125, 0.15, 0.15, 0.15])

# ALICE 3 LoI Fig. 53 right, Fig. 55 (PF1), Fig. 60 ratios on the 12-point Ms grid:
#   - Light-flavor cocktail / thermal excess (split by independent meson sources: eta/eta', omega, phi)
#   - Residual heavy-flavor (cc+bb after DCA_ee <= 1.2 sigma) / thermal excess (Fig. 60 right: 0.15 * ratio)
#   - pT-integrated raw S/B(M) with TOF+RICH prefilter PF1 (Fig. 55 left)
LOI_LF_ETA_RAT = np.array([0.85, 0.35, 0.14, 0.08, 0.05, 0.04, 0.03, 0.05, 0.02, 0.005, 0.002, 0.001])
LOI_LF_OM_RAT  = np.array([0.00, 0.00, 0.00, 0.00, 0.01, 1.35, 0.03, 0.01, 0.00, 0.00,  0.00,  0.00])
LOI_LF_PHI_RAT = np.array([0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.04, 0.65, 0.01,  0.00,  0.00])
LOI_HF_RAT_1D  = np.array([0.02, 0.03, 0.04, 0.05, 0.06, 0.06, 0.08, 0.10, 0.13, 0.19,  0.25,  0.32])
LOI_SB_1D_PF1  = np.array([1.3e-2, 9.0e-3, 7.0e-3, 6.8e-3, 8.2e-3, 2.2e-2, 5.2e-3, 4.3e-3, 1.0e-2, 4.6e-3, 4.9e-3, 5.2e-3])


def compute_acceptance_grids(Ms: np.ndarray, pTs: np.ndarray, l0: np.ndarray,
                             eta_e_max: float, pT_e_min: float = 0.2,
                             n_y: int = 6, n_c: int = 48, n_p: int = 24,
                             deta_max: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute (acc_yint, K_pol, rho_yl) matrices over the (Ms, pTs) grid."""
    nM, npT = len(Ms), len(pTs)
    acc_yint = np.zeros((nM, npT))
    K_pol = np.zeros((nM, npT))
    rho_yl = np.zeros((nM, npT))
    for i, M in enumerate(Ms):
        for j, pT in enumerate(pTs):
            acc_yint[i, j], K_pol[i, j], rho_yl[i, j] = fp.acceptance_profile_and_Kpol(
                float(M), float(pT), float(l0[i, j]),
                eta_e_max=eta_e_max, pT_e_min=pT_e_min, n_y=n_y, n_c=n_c, n_p=n_p,
                deta_max=deta_max,
            )
    return acc_yint, K_pol, rho_yl


def _make_corr_matrix(Ms: np.ndarray, pTs: np.ndarray, corr_regime: str,
                      f_glob: float, f_exp: float, f_loc: float,
                      lM: float, lP: float) -> np.ndarray:
    """
    Build positive-definite correlation matrix on the flattened (nM, npT) grid.
    Uses Ornstein-Uhlenbeck (exponential / Matern-1/2) kernel to avoid unphysical
    C^infty Gaussian high-frequency eigenvalue collapse on finite mass bins.
    """
    MM, PP = np.meshgrid(Ms, pTs, indexing="ij")
    mf, pf = MM.ravel(), PP.ravel()
    n = len(mf)
    if corr_regime == "uncorrelated":
        return np.eye(n)
    elif corr_regime == "blockM_corrpT":
        # Independent across mass bins, strongly correlated across pT within each mass bin
        K = (np.abs(mf[:, None] - mf[None, :]) < 1e-9).astype(float)
        return 0.85 * K + 0.15 * np.eye(n)
    elif corr_regime == "conservative":
        K = np.exp(-np.abs(mf[:, None] - mf[None, :]) / (0.65 * lM)
                   -np.abs(pf[:, None] - pf[None, :]) / (0.65 * lP))
        fg = 0.5 * f_glob
        fl = min(0.50, f_loc + 0.25)
        fe = max(0.0, 1.0 - fg - fl)
        return fg * np.ones((n, n)) + fe * K + fl * np.eye(n)
    elif corr_regime == "long_range":
        K = np.exp(-np.abs(mf[:, None] - mf[None, :]) / (2.0 * lM)
                   -np.abs(pf[:, None] - pf[None, :]) / (2.0 * lP))
        fg = min(0.75, f_glob + 0.20)
        fl = 0.5 * f_loc
        fe = max(0.0, 1.0 - fg - fl)
        return fg * np.ones((n, n)) + fe * K + fl * np.eye(n)
    elif corr_regime == "nominal":
        K = np.exp(-np.abs(mf[:, None] - mf[None, :]) / lM
                   -np.abs(pf[:, None] - pf[None, :]) / lP)
        return f_glob * np.ones((n, n)) + f_exp * K + f_loc * np.eye(n)
    else:
        raise ValueError(f"Unknown corr_regime: {corr_regime}")


def build_alice3_covariance(
    yt0: np.ndarray, l0: np.ndarray,
    Ms: np.ndarray, dMs: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
    acc_grids: tuple[np.ndarray, np.ndarray, np.ndarray],
    L_int_nb: float = 35.0,
    eps_pair: float = 0.55,
    sig_eff_corr: float = 0.05,
    sig_eff_loc: float = 0.025,
    b_bkg: float = 2e-4,
    sig_lf: float = 0.10,
    sig_hf: float = 0.15,
    sig_pol_acc: float = 0.03,
    sig_pol_lf: float = 0.05,
    sig_pol_hf: float = 0.10,
    dlam_bs: float = 0.30,
    T_comb: float = 0.19,
    corr_regime: str = "nominal",
    stat_scale: float = 1.0,
    syst_scale: float = 1.0,
    sb_scale: np.ndarray | float = 1.0,
    hf_rat_1d: np.ndarray | None = None,
    lf_scale: np.ndarray | float = 1.0,
    cent_frac: float = 0.10,
) -> dict:
    """
    Build the unified 2n x 2n (144 x 144) covariance matrix Sigma_2D = Sigma_stat + Sigma_syst
    on x = (Y_exc.ravel(), lambda_HX.ravel()) from expected counts, exact acceptance-weighted
    polarization Cramér-Rao leverage K_pol(M, pT), and correlated experimental systematics.
    """
    nM, npT = yt0.shape
    n = nM * npT
    assert nM == len(LOI_SB_1D_PF1), "ALICE 3 LoI lookup assumes standard 12-point Ms grid."

    # Pb-Pb inelastic cross section = 7.7 b = 7.7e9 nb; default 0-10% centrality => cent_frac = 0.10
    N_ev = L_int_nb * (cent_frac * 7.7e9)
    acc_yint, K_pol, rho_yl = acc_grids

    # Expected reconstructed thermal excess counts per (M, pT) bin
    N_exc = N_ev * yt0 * dMs[:, None] * dpTs[None, :] * acc_yint * eps_pair

    # Distribute residual LF cocktail (eta/eta', omega, phi), residual HF (cc+bb after DCA),
    # and combinatorial background B_comb across pT while matching ALICE 3 LoI 1D ratios exactly
    N_lf_eta = np.zeros((nM, npT))
    N_lf_om  = np.zeros((nM, npT))
    N_lf_phi = np.zeros((nM, npT))
    N_hf     = np.zeros((nM, npT))
    B_comb   = np.zeros((nM, npT))

    sb_1d_eff = LOI_SB_1D_PF1 * np.asarray(sb_scale, dtype=float)
    hf_1d_eff = LOI_HF_RAT_1D if hf_rat_1d is None else np.asarray(hf_rat_1d, dtype=float)
    lf_sc = np.broadcast_to(np.asarray(lf_scale, dtype=float), (nM,))

    for i, M in enumerate(Ms):
        N_exc_1d = float(np.sum(N_exc[i]))
        def _pT_w(Teff_p):
            w = pTs * np.exp(-np.sqrt(M**2 + pTs**2) / Teff_p) * dpTs * acc_yint[i]
            return w / np.maximum(np.sum(w), 1e-30)
        w_lf = _pT_w(0.26)
        w_hf = _pT_w(0.50)
        w_bg = _pT_w(T_comb)
        N_lf_eta[i] = LOI_LF_ETA_RAT[i] * lf_sc[i] * N_exc_1d * w_lf
        N_lf_om[i]  = LOI_LF_OM_RAT[i]  * lf_sc[i] * N_exc_1d * w_lf
        N_lf_phi[i] = LOI_LF_PHI_RAT[i] * lf_sc[i] * N_exc_1d * w_lf
        N_hf[i]     = hf_1d_eff[i]      * N_exc_1d * w_hf
        S_1d_i = N_exc_1d + float(np.sum(N_lf_eta[i] + N_lf_om[i] + N_lf_phi[i] + N_hf[i]))
        B_comb[i] = (S_1d_i / sb_1d_eff[i]) * w_bg

    N_lf = N_lf_eta + N_lf_om + N_lf_phi
    S_raw = N_exc + N_lf + N_hf
    f_exc = N_exc / np.maximum(S_raw, 1e-30)
    SB_2d = S_raw / np.maximum(B_comb, 1e-30)

    # 1. Statistical covariance (independent across bins, exact (Y, lam) correlation within bin)
    rel_stat_exc = stat_scale * np.sqrt(S_raw + 2.0 * B_comb) / np.maximum(N_exc, 1e-30)
    sig_y_stat = yt0 * rel_stat_exc
    sig_l_stat = K_pol * rel_stat_exc

    Sigma_stat = np.zeros((2 * n, 2 * n))
    for k in range(n):
        sy = float(sig_y_stat.ravel()[k])
        sl = float(sig_l_stat.ravel()[k])
        r_yl = float(rho_yl.ravel()[k])
        Sigma_stat[k, k] = sy**2
        Sigma_stat[n + k, n + k] = sl**2
        Sigma_stat[k, n + k] = Sigma_stat[n + k, k] = r_yl * sy * sl

    # 2. Correlated systematic covariance blocks
    Sigma_syst = np.zeros((2 * n, 2 * n))
    def Cmat(fg, fe, fl, lM, lP):
        return _make_corr_matrix(Ms, pTs, corr_regime, fg, fe, fl, lM, lP)

    # (a) Tracking/matching/PID pair efficiency: 5% correlated + 2.5% local bin residual
    dy_eff_c = ((sig_eff_corr / f_exc) * yt0).ravel()
    dy_eff_l = ((sig_eff_loc / f_exc) * yt0).ravel()
    Sigma_syst[:n, :n] += np.outer(dy_eff_c, dy_eff_c) * Cmat(0.50, 0.50, 0.0, 0.35, 1.20)
    Sigma_syst[:n, :n] += np.diag(dy_eff_l**2)

    # (b) Combinatorial background R-factor bias (yield + correlated polarization shift)
    dy_bkg = ((b_bkg * B_comb / np.maximum(N_exc, 1e-30)) * yt0).ravel()
    dl_bkg = ((b_bkg * B_comb / np.maximum(N_exc, 1e-30)) * dlam_bs).ravel()
    C_bkg = Cmat(0.40, 0.45, 0.15, 0.35, 1.00)
    Sigma_syst[:n, :n] += np.outer(dy_bkg, dy_bkg) * C_bkg
    Sigma_syst[n:, n:] += np.outer(dl_bkg, dl_bkg) * C_bkg
    Sigma_syst[:n, n:] += np.outer(dy_bkg, dl_bkg) * C_bkg
    Sigma_syst[n:, :n] += np.outer(dl_bkg, dy_bkg) * C_bkg

    # (c) Light-flavor cocktail subtraction (3 independent sources: eta/eta', omega, phi)
    for N_src, lM_s in [(N_lf_eta, 0.40), (N_lf_om, 0.15), (N_lf_phi, 0.15)]:
        frac_s = N_src / np.maximum(N_exc, 1e-30)
        dy_s = (sig_lf * frac_s * yt0).ravel()
        dl_s = (sig_lf * frac_s * l0).ravel()
        C_s = Cmat(0.55, 0.35, 0.10, lM_s, 1.50)
        Sigma_syst[:n, :n] += np.outer(dy_s, dy_s) * C_s
        Sigma_syst[n:, n:] += np.outer(dl_s, dl_s) * C_s
        Sigma_syst[:n, n:] += np.outer(dy_s, dl_s) * C_s
        Sigma_syst[n:, :n] += np.outer(dl_s, dy_s) * C_s
    dl_lf_pol = ((N_lf / np.maximum(N_exc, 1e-30)) * sig_pol_lf).ravel()
    Sigma_syst[n:, n:] += np.outer(dl_lf_pol, dl_lf_pol) * Cmat(0.35, 0.45, 0.20, 0.40, 1.20)

    # (d) Residual heavy-flavor subtraction (15% on N_hf after DCA_ee <= 1.2 sigma)
    frac_hf = N_hf / np.maximum(N_exc, 1e-30)
    dy_hf = (sig_hf * frac_hf * yt0).ravel()
    dl_hf = (sig_hf * frac_hf * l0).ravel()
    C_hf = Cmat(0.50, 0.40, 0.10, 0.50, 1.20)
    Sigma_syst[:n, :n] += np.outer(dy_hf, dy_hf) * C_hf
    Sigma_syst[n:, n:] += np.outer(dl_hf, dl_hf) * C_hf
    Sigma_syst[:n, n:] += np.outer(dy_hf, dl_hf) * C_hf
    Sigma_syst[n:, :n] += np.outer(dl_hf, dy_hf) * C_hf
    dl_hf_pol = (frac_hf * sig_pol_hf).ravel()
    Sigma_syst[n:, n:] += np.outer(dl_hf_pol, dl_hf_pol) * C_hf

    # (e) Polarization angular-acceptance / efficiency unfolding systematic
    dl_acc = np.full(n, sig_pol_acc)
    C_pa = Cmat(0.25, 0.45, 0.30, 0.35, 1.00)
    Sigma_syst[n:, n:] += np.outer(dl_acc, dl_acc) * C_pa

    Sigma_syst *= syst_scale**2
    Sigma_tot = 0.5 * ((Sigma_stat + Sigma_syst) + (Sigma_stat + Sigma_syst).T)

    return {
        "Sigma_tot": Sigma_tot,
        "Sigma_stat": Sigma_stat,
        "Sigma_syst": Sigma_syst,
        "N_ev": N_ev,
        "N_exc": N_exc,
        "S_raw": S_raw,
        "B_comb": B_comb,
        "SB_2d": SB_2d,
        "f_exc": f_exc,
        "K_pol": K_pol,
        "acc_yint": acc_yint,
        "sig_y_stat_rel": rel_stat_exc,
        "sig_y_syst_rel": np.sqrt(np.diag(Sigma_syst[:n, :n])).reshape(nM, npT) / np.maximum(yt0, 1e-30),
        "sig_y_tot_rel": np.sqrt(np.diag(Sigma_tot[:n, :n])).reshape(nM, npT) / np.maximum(yt0, 1e-30),
        "sig_l_stat": sig_l_stat,
        "sig_l_syst": np.sqrt(np.diag(Sigma_syst[n:, n:])).reshape(nM, npT),
        "sig_l_tot": np.sqrt(np.diag(Sigma_tot[n:, n:])).reshape(nM, npT),
    }


def build_inclusive_covariance(
    yt0_inc: np.ndarray, l0_inc: np.ndarray,
    yt0_exc: np.ndarray, em_exc: dict,
    Ms: np.ndarray, pTs: np.ndarray,
    sig_eff_corr: float = 0.05, sig_eff_loc: float = 0.025,
    b_bkg: float = 2e-4, sig_pol_acc: float = 0.03, dlam_bs: float = 0.30,
    corr_regime: str = "nominal",
) -> np.ndarray:
    """
    Consistent covariance for unsubtracted inclusive spectrum (ALICE Run 2-like cocktail
    without DCA charm rejection, where cocktail normalization alpha_cock is marginalized as
    a nuisance parameter rather than subtracted into Sigma_syst).
    Uses the same ALICE 3 count statistics, tracking/PID efficiency, combinatorial R-bias,
    and polarization unfolding systematics.
    """
    nM, npT = yt0_inc.shape
    n = nM * npT
    # Scale S_raw to inclusive yield ratio while keeping ALICE 3 combinatorial background B_comb
    scale_inc = yt0_inc / np.maximum(yt0_exc, 1e-30)
    S_inc = em_exc["N_exc"] * scale_inc
    B_comb = em_exc["B_comb"]
    rel_stat = np.sqrt(S_inc + 2.0 * B_comb) / np.maximum(S_inc, 1e-30)
    sig_y_stat = (yt0_inc * rel_stat).ravel()
    sig_l_stat = (em_exc["K_pol"] * rel_stat).ravel()

    Sigma = np.zeros((2 * n, 2 * n))
    Sigma[:n, :n] = np.diag(sig_y_stat**2)
    Sigma[n:, n:] = np.diag(sig_l_stat**2)

    def Cmat(fg, fe, fl, lM, lP):
        return _make_corr_matrix(Ms, pTs, corr_regime, fg, fe, fl, lM, lP)

    dy_eff_c = (sig_eff_corr * yt0_inc).ravel()
    dy_eff_l = (sig_eff_loc * yt0_inc).ravel()
    Sigma[:n, :n] += np.outer(dy_eff_c, dy_eff_c) * Cmat(0.50, 0.50, 0.0, 0.35, 1.20)
    Sigma[:n, :n] += np.diag(dy_eff_l**2)

    dy_bkg = ((b_bkg * B_comb / np.maximum(S_inc, 1e-30)) * yt0_inc).ravel()
    dl_bkg = ((b_bkg * B_comb / np.maximum(S_inc, 1e-30)) * dlam_bs).ravel()
    C_bkg = Cmat(0.40, 0.45, 0.15, 0.35, 1.00)
    Sigma[:n, :n] += np.outer(dy_bkg, dy_bkg) * C_bkg
    Sigma[n:, n:] += np.outer(dl_bkg, dl_bkg) * C_bkg
    Sigma[:n, n:] += np.outer(dy_bkg, dl_bkg) * C_bkg
    Sigma[n:, :n] += np.outer(dl_bkg, dy_bkg) * C_bkg

    dl_acc = np.full(n, sig_pol_acc)
    Sigma[n:, n:] += np.outer(dl_acc, dl_acc) * Cmat(0.25, 0.45, 0.30, 0.35, 1.00)
    return 0.5 * (Sigma + Sigma.T)


def build_scaled_fractional_covariance(em_ref: dict, yt_ref: np.ndarray, yt_target: np.ndarray) -> np.ndarray:
    """
    Transfer the exact dimensionless relative yield covariance and absolute polarization
    covariance of a reference detector benchmark (e.g. A3_6yr) to a different yield map
    yt_target (for fixed-detector-precision cross-energy or H0-variant ablations).
    """
    n = yt_ref.size
    ratio = (yt_target / np.maximum(yt_ref, 1e-30)).ravel()
    scale_vec = np.concatenate([ratio, np.ones(n)])
    S = em_ref["Sigma_tot"] * np.outer(scale_vec, scale_vec)
    return 0.5 * (S + S.T)


def build_current_run2like_covariance(yt0: np.ndarray, Ms: np.ndarray, pTs: np.ndarray,
                                      rel_stat: float = 0.20, rel_syst: float = 0.25) -> np.ndarray:
    """
    Run 2-like (ALICE/STAR current-era) correlated yield-only covariance matrix
    (~32% total per 2D bin, correlated across bins with exponential kernel).
    """
    n = yt0.size
    yf = yt0.ravel()
    C_sy = _make_corr_matrix(Ms, pTs, "nominal", 0.40, 0.40, 0.20, 0.35, 1.00)
    S = np.diag((rel_stat * yf)**2) + np.outer(rel_syst * yf, rel_syst * yf) * C_sy
    return 0.5 * (S + S.T)


def _slope_whitening_matrix(Ms: np.ndarray) -> np.ndarray:
    """Rank-(nM-1) orthonormal basis of the non-null range of D = -d/dM."""
    nM = len(Ms)
    D = np.zeros((nM, nM))
    for i in range(nM):
        e = np.zeros(nM); e[i] = 1.0
        D[:, i] = -np.gradient(e, Ms)
    _, svals, Vt = np.linalg.svd(D, full_matrices=False)
    return Vt[svals > 1e-10, :]


def extract_Teff_vs_M(y: np.ndarray, Ms: np.ndarray, pTs: np.ndarray,
                      pT_min: float = 0.4, pT_max: float = 1.9) -> np.ndarray:
    """Fit dN/(dM dpT)/(pT sqrt(mT)) ~ exp(-mT/T_eff) over pT in [0.4, 1.9] GeV."""
    mask = (pTs >= pT_min) & (pTs <= pT_max)
    Teff = np.zeros(len(Ms))
    for i, M in enumerate(Ms):
        mT = np.sqrt(M**2 + pTs[mask]**2)
        yy = y[i, mask] / (pTs[mask] * np.sqrt(mT))
        ok = yy > 0
        if np.sum(ok) >= 2:
            slope, _ = np.polyfit(mT[ok], np.log(yy[ok]), 1)
            Teff[i] = -1.0 / slope if slope < -1e-6 else np.nan
        else:
            Teff[i] = np.nan
    return Teff


def observable_from_2d(x: np.ndarray, obs_name: str,
                       Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
                       W_slope: np.ndarray | None = None,
                       m_mask: np.ndarray | None = None,
                       pt_mask: np.ndarray | None = None) -> np.ndarray:
    """Compute any derived 1D/2D observable deterministically from x = (y.ravel(), lam.ravel())."""
    nM, npT = len(Ms), len(pTs)
    n = nM * npT
    y = x[:n].reshape(nM, npT)
    l = x[n:].reshape(nM, npT)
    if m_mask is None:
        m_mask = np.ones(nM, dtype=bool)
    if pt_mask is None:
        pt_mask = np.ones(npT, dtype=bool)

    if obs_name == "dNdM":
        return np.sum(y[:, pt_mask] * dpTs[None, pt_mask], axis=1)[m_mask]
    elif obs_name == "dNdM_pol1d":
        y1d = np.sum(y[:, pt_mask] * dpTs[None, pt_mask], axis=1)[m_mask]
        w2 = (y / (3.0 + l)) * dpTs[None, :]
        l1d = (np.sum(w2[:, pt_mask] * l[:, pt_mask], axis=1) /
               np.maximum(np.sum(w2[:, pt_mask], axis=1), 1e-300))[m_mask]
        return np.concatenate([y1d, l1d])
    elif obs_name == "Teff":
        return extract_Teff_vs_M(y, Ms, pTs)[m_mask]
    elif obs_name == "slope_M":
        sub = np.log(np.maximum(y[np.ix_(m_mask, pt_mask)], 1e-300))
        Wu = _slope_whitening_matrix(Ms[m_mask]) if W_slope is None else W_slope
        return (Wu @ sub).ravel()
    elif obs_name == "ln_d2N_dMdpT":
        return np.log(np.maximum(y[np.ix_(m_mask, pt_mask)], 1e-300)).ravel()
    elif obs_name == "d2N_dMdpT":
        return y[np.ix_(m_mask, pt_mask)].ravel()
    elif obs_name == "lambda_HX":
        return l[np.ix_(m_mask, pt_mask)].ravel()
    elif obs_name == "combined_yield_pol":
        vy = y[np.ix_(m_mask, pt_mask)].ravel()
        vl = l[np.ix_(m_mask, pt_mask)].ravel()
        return np.concatenate([vy, vl])
    else:
        raise ValueError(f"Unknown obs_name: {obs_name}")


def propagate_observable_covariance(Sigma_2D: np.ndarray, x0: np.ndarray, obs_name: str,
                                    Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
                                    m_mask: np.ndarray | None = None,
                                    pt_mask: np.ndarray | None = None) -> np.ndarray:
    """Exact first-order Jacobian propagation C_obs = G @ Sigma_2D @ G^T."""
    n = len(Ms) * len(pTs)
    W_sl = _slope_whitening_matrix(Ms[m_mask] if m_mask is not None else Ms) if obs_name == "slope_M" else None
    f0 = observable_from_2d(x0, obs_name, Ms, pTs, dpTs, W_slope=W_sl, m_mask=m_mask, pt_mask=pt_mask)
    m = len(f0)
    G = np.zeros((m, 2 * n))
    for j in range(2 * n):
        eps = 1e-5 * max(abs(x0[j]), 1e-12) if j < n else 1e-5
        xp = x0.copy(); xm = x0.copy()
        xp[j] += eps; xm[j] -= eps
        G[:, j] = (
            observable_from_2d(xp, obs_name, Ms, pTs, dpTs, W_slope=W_sl, m_mask=m_mask, pt_mask=pt_mask)
            - observable_from_2d(xm, obs_name, Ms, pTs, dpTs, W_slope=W_sl, m_mask=m_mask, pt_mask=pt_mask)
        ) / (2.0 * eps)
    C = G @ Sigma_2D @ G.T
    return 0.5 * (C + C.T)


def _cholesky_equilibrated(cov: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Equilibrate covariance C = diag(d) @ R @ diag(d) so Cholesky operates on the
    unit-diagonal correlation matrix R (condition number O(10-100), avoiding unit-scale issues).
    Returns (d, L_R, cond_R) where whiten(v) = solve(L_R, v / d).
    """
    d = np.sqrt(np.maximum(np.diag(cov), 1e-300))
    R = cov / np.outer(d, d)
    R = 0.5 * (R + R.T)
    np.fill_diagonal(R, 1.0)
    # Add tiny jitter only if needed for numerical semidefiniteness
    jitter = 0.0
    for _ in range(6):
        try:
            L_R = np.linalg.cholesky(R + jitter * np.eye(len(d)))
            break
        except np.linalg.LinAlgError:
            jitter = 1e-12 if jitter == 0.0 else jitter * 10.0
    else:
        raise np.linalg.LinAlgError("Covariance matrix not positive definite.")
    cond_R = float(np.linalg.cond(R + jitter * np.eye(len(d))))
    return d, L_R, cond_R


def fisher_and_profile_cov(
    eval_fn, theta0: np.ndarray, priors: np.ndarray,
    mu_H1: np.ndarray, cov: np.ndarray,
    include_nuis: bool = True,
    bounds: list[tuple[float, float]] | None = None,
    n_restarts: int = 2,
    compute_kappa_req: bool = False,
) -> dict:
    """
    Full-covariance raw, linearized Fisher (Schur complement), and nonlinear
    profile-likelihood Delta chi^2, plus optional unified error-scale threshold
    kappa_req such that covariance kappa^2 * cov yields Fisher Delta chi^2 = 9 (3s) or 25 (5s).
    """
    d_scale, L_R, cond_R = _cholesky_equilibrated(cov)
    def whiten(v):
        return np.linalg.solve(L_R, v / d_scale[:, None] if v.ndim == 2 else v / d_scale)

    mu0 = eval_fn(theta0)
    diff = mu_H1 - mu0
    wd = whiten(diff)
    raw_dchi2 = float(np.dot(wd, wd))

    if not include_nuis:
        return {
            "raw_dchi2": raw_dchi2, "fisher_dchi2": raw_dchi2, "prof_dchi2": raw_dchi2,
            "eta_deg": 1.0, "eta_deg_prof": 1.0, "cond_corr": cond_R, "theta_best": theta0.tolist(),
        }

    p = len(theta0)
    J = np.zeros((len(mu0), p))
    steps = np.array([0.002 if i == 0 else 0.01 for i in range(p)])
    for k in range(p):
        tp = theta0.copy(); tm = theta0.copy()
        tp[k] += steps[k]; tm[k] -= steps[k]
        if bounds is not None:
            tp[k] = min(tp[k], bounds[k][1])
            tm[k] = max(tm[k], bounds[k][0])
        J[:, k] = (eval_fn(tp) - eval_fn(tm)) / (tp[k] - tm[k])

    WJ = whiten(J)
    P_inv = np.diag(1.0 / priors**2)
    I_tt = WJ.T @ WJ + P_inv
    I_ts = WJ.T @ wd
    dth_lin = np.linalg.solve(I_tt, I_ts)
    res_w = wd - WJ @ dth_lin
    fisher_dchi2 = float(np.dot(res_w, res_w) + np.sum((dth_lin / priors)**2))
    eta_deg = float(max(0.0, fisher_dchi2 / max(raw_dchi2, 1e-30)))

    # Nonlinear profile-likelihood optimization (with linear warm-start + optional random restarts)
    def obj(th):
        r = whiten(mu_H1 - eval_fn(th))
        pr_v = (th - theta0) / priors
        return float(np.dot(r, r) + np.dot(pr_v, pr_v))

    starts = [theta0.copy()]
    t_lin = theta0 + dth_lin
    if bounds is not None:
        t_lin = np.clip(t_lin, [b[0] for b in bounds], [b[1] for b in bounds])
    starts.append(t_lin)
    if n_restarts > 1:
        rng = np.random.default_rng(7886)
        for _ in range(n_restarts - 1):
            ts = theta0 + rng.normal(0.0, 0.5 * priors)
            if bounds is not None:
                ts = np.clip(ts, [b[0] for b in bounds], [b[1] for b in bounds])
            starts.append(ts)

    best_val = np.inf
    best_th = theta0.copy()
    for s in starts:
        rr = optimize.minimize(obj, s, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-11, "maxiter": 150})
        if rr.fun < best_val:
            best_val = float(rr.fun)
            best_th = rr.x.copy()

    out = {
        "raw_dchi2": raw_dchi2,
        "fisher_dchi2": fisher_dchi2,
        "prof_dchi2": best_val,
        "eta_deg": eta_deg,
        "eta_deg_prof": float(max(0.0, best_val / max(raw_dchi2, 1e-30))),
        "cond_corr": cond_R,
        "theta_best": best_th.tolist(),
    }

    if compute_kappa_req:
        def fish_at_kappa(kap: float) -> float:
            wdk = wd / kap
            WJk = WJ / kap
            Ittk = WJk.T @ WJk + P_inv
            Itsk = WJk.T @ wdk
            dthk = np.linalg.solve(Ittk, Itsk)
            rwk = wdk - WJk @ dthk
            return float(np.dot(rwk, rwk) + np.sum((dthk / priors)**2))

        for tgt, key in [(9.0, "kappa_req_3sig"), (25.0, "kappa_req_5sig")]:
            if fish_at_kappa(0.01) < tgt:
                out[key] = None
            elif fish_at_kappa(10.0) >= tgt:
                out[key] = 10.0
            else:
                out[key] = float(optimize.brentq(lambda k: fish_at_kappa(k) - tgt, 0.01, 10.0, xtol=2e-4))
    return out


# ------------------------------------------------------------------
# Extended First-Principles Checks:
#   1. Direct 2-body MC combinatorial pairing (B_MC, b_MC(cos theta*), K_pol_MC, dlam/deps)
#   2. Single-electron efficiency-tilt propagation & zero-kernel Physical Factor covariance
#   3. ALICE Run 4 (ITS3) benchmark (LoI Fig. 60)
#   4. Consistent pT-rebinning ladder (12x1 -> 12x2 -> 12x3 -> 12x6)
#   5. Paired correlated pseudo-experiment (toy MC) validation of profile likelihood q_0
# ------------------------------------------------------------------

def simulate_mc_combinatorial_bkg(
    Ms: np.ndarray, pTs: np.ndarray, l0: np.ndarray,
    eta_e_max: float = 0.80, pT_e_min: float = 0.20,
    n_pairs: int = 3000000, n_cbins: int = 16, seed: int = 7886,
    deta_max: float | None = None,
) -> dict:
    """
    Generate uncorrelated e+e- pairs from a realistic central Pb-Pb single-electron
    pT spectrum (Hagedorn pT/(1 + pT/0.45)^5.8 above pT_e_min, uniform |eta| < eta_e_max),
    boost each pair into its exact HX rest frame, and extract:
      - w_MC(M, pT): true kinematic combinatorial pT fractions inside each mass bin
      - Kpol_MC(M, pT): exact Cramér-Rao polarization leverage using true b_MC(cos theta*)
      - dlam_deps(M, pT): exact first-order polarization shift d(lam)/d(b*B/S) under WLS fit
    """
    import spectral_models as sm
    rng = np.random.default_rng(seed)
    p_grid = np.linspace(pT_e_min, 5.0, 2000)
    pdf = p_grid * (1.0 + p_grid / 0.45)**(-5.8)
    cdf = np.cumsum(pdf); cdf /= cdf[-1]

    pt1 = np.interp(rng.random(n_pairs), cdf, p_grid)
    pt2 = np.interp(rng.random(n_pairs), cdf, p_grid)
    eta1 = rng.uniform(-eta_e_max, eta_e_max, n_pairs)
    eta2 = rng.uniform(-eta_e_max, eta_e_max, n_pairs)
    phi1 = rng.uniform(0.0, 2.0 * np.pi, n_pairs)
    phi2 = rng.uniform(0.0, 2.0 * np.pi, n_pairs)

    px1 = pt1*np.cos(phi1); py1 = pt1*np.sin(phi1); pz1 = pt1*np.sinh(eta1); E1 = pt1*np.cosh(eta1)
    px2 = pt2*np.cos(phi2); py2 = pt2*np.sin(phi2); pz2 = pt2*np.sinh(eta2); E2 = pt2*np.cosh(eta2)
    E = E1 + E2; px = px1 + px2; py = py1 + py2; pz = pz1 + pz2
    pT_p = np.hypot(px, py)
    pm = np.sqrt(px**2 + py**2 + pz**2)
    M_p = np.sqrt(np.maximum(E**2 - pm**2, 0.0))

    ok = (M_p > 0.25) & (M_p < 1.575) & (pT_p > 0.15) & (pT_p < 3.00) & (pm > 1e-9)
    if deta_max is not None:
        ok = ok & (np.abs(eta1 - eta2) < deta_max)
    M_ok = M_p[ok]; pT_ok = pT_p[ok]
    p1p = px1[ok]*px[ok] + py1[ok]*py[ok] + pz1[ok]*pz[ok]
    c = np.clip(-(2.0 / M_ok**2) * (E1[ok]*pm[ok] - (E[ok]/pm[ok])*p1p), -1.0, 1.0)

    M_edges = np.array([0.25, 0.35, 0.45, 0.55, 0.65, 0.7375, 0.8125, 0.90, 1.00, 1.125, 1.275, 1.425, 1.575])
    pT_edges = np.array([0.15, 0.45, 0.80, 1.25, 1.75, 2.30, 3.00])
    c_edges = np.linspace(0.0, 1.0, n_cbins + 1)
    c_mids = 0.5 * (c_edges[:-1] + c_edges[1:])
    dc_half = c_edges[1] - c_edges[0]

    im = np.digitize(M_ok, M_edges) - 1
    ip = np.digitize(pT_ok, pT_edges) - 1
    ic = np.clip(np.digitize(np.abs(c), c_edges) - 1, 0, n_cbins - 1)
    v = (im >= 0) & (im < len(Ms)) & (ip >= 0) & (ip < len(pTs))
    hist = np.zeros((len(Ms), len(pTs), n_cbins))
    np.add.at(hist, (im[v], ip[v], ic[v]), 1.0)

    counts = np.sum(hist, axis=2)
    w_MC = counts / np.maximum(np.sum(counts, axis=1, keepdims=True), 1.0)
    Kpol_MC = np.zeros((len(Ms), len(pTs)))
    dlam_deps = np.zeros((len(Ms), len(pTs)))

    uy, wy = np.polynomial.legendre.leggauss(5)
    ys = 0.5 * eta_e_max * (uy + 1.0); wys = 0.5 * eta_e_max * wy
    ps, wp = np.polynomial.legendre.leggauss(16)
    phi = 0.5 * np.pi * (ps + 1.0); wphi = 0.5 * wp

    for i, M in enumerate(Ms):
        E_s = 0.5 * M
        p_s = np.sqrt(max(0.0, E_s**2 - sm.M_E**2))
        sinT = np.sqrt(np.maximum(0.0, 1.0 - c_mids**2))
        C = c_mids[:, None]; P = phi[None, :]; ST = sinT[:, None]
        kx = p_s*ST*np.cos(P); ky = p_s*ST*np.sin(P); kz = p_s*C
        for j, pT in enumerate(pTs):
            mT = np.sqrt(M**2 + pT**2)
            a_c = np.zeros(n_cbins)
            for yv, wyv in zip(ys, wys):
                pL = mT*np.sinh(yv); E0 = mT*np.cosh(yv); pm0 = np.sqrt(pT**2 + pL**2)
                ez = np.array([pT/pm0, 0.0, pL/pm0]); ey = np.array([0.0, 1.0, 0.0]); ex = np.array([pL/pm0, 0.0, -pT/pm0])
                def _bk(sgn):
                    ppar = (pm0*E_s + sgn*kz*E0)/M
                    px0 = sgn*(kx*ex[0]+ky*ey[0])+ppar*ez[0]
                    py0 = sgn*(kx*ex[1]+ky*ey[1])+ppar*ez[1]
                    pz0 = sgn*(kx*ex[2]+ky*ey[2])+ppar*ez[2]
                    pTe = np.sqrt(px0**2+py0**2); pe = np.sqrt(px0**2+py0**2+pz0**2)
                    etae = 0.5*np.log(np.maximum(pe+pz0, 1e-15)/np.maximum(pe-pz0, 1e-15))
                    return pTe, etae
                pT1, e1 = _bk(+1.0); pT2, e2 = _bk(-1.0)
                ok_ab = (pT1 > pT_e_min) & (pT2 > pT_e_min) & (np.abs(e1) < eta_e_max) & (np.abs(e2) < eta_e_max)
                if deta_max is not None:
                    ok_ab = ok_ab & (np.abs(e1 - e2) < deta_max)
                a_c += 2.0 * wyv * (ok_ab @ wphi)
            lam = float(l0[i, j])
            g_c = (1.0 + lam * c_mids**2) / (2.0 * (1.0 + lam / 3.0))
            acc_tot = float(2.0 * np.sum(g_c * a_c * dc_half))
            s_n = (g_c * a_c) / max(acc_tot, 1e-30)
            b_cnt = hist[i, j]
            if np.sum(b_cnt) < 50 or acc_tot < 1e-8:
                Kpol_MC[i, j] = 100.0
                dlam_deps[i, j] = 0.30
                continue
            b_n = b_cnt / (2.0 * np.sum(b_cnt) * dc_half)
            ok_c = (a_c > 1e-8) & (b_n > 1e-4 * np.max(b_n))
            h_c = c_mids**2 / (1.0 + lam * c_mids**2) - (1.0 / 3.0) / (1.0 + lam / 3.0)
            w = 2.0 * dc_half * (s_n[ok_c]**2) / b_n[ok_c]
            Iaa = float(np.sum(w)); Ial = float(np.sum(w * h_c[ok_c])); Ill = float(np.sum(w * h_c[ok_c]**2))
            det = Iaa * Ill - Ial**2
            if det > 1e-10:
                Kpol_MC[i, j] = min(float(np.sqrt(Iaa / det)), 100.0)
                rhs0 = float(2.0 * dc_half * np.sum(s_n[ok_c]))
                rhs1 = float(2.0 * dc_half * np.sum(s_n[ok_c] * h_c[ok_c]))
                dlam_deps[i, j] = float(np.clip((-Ial * rhs0 + Iaa * rhs1) / det, -2.0, 2.0))
            else:
                Kpol_MC[i, j] = 100.0
                dlam_deps[i, j] = 0.30

    return {"w_MC": w_MC, "Kpol_MC": Kpol_MC, "dlam_deps": dlam_deps, "counts": counts}


def single_e_efficiency_modes(Ms: np.ndarray, pTs: np.ndarray, l0: np.ndarray,
                              eta_e_max: float = 0.80, pT_e_min: float = 0.20) -> tuple[np.ndarray, np.ndarray]:
    """
    Propagate 4 independent single-electron efficiency systematic modes:
      0: global normalization (2.5% per e -> 5% per pair)
      1: linear pT slope      (2.0% per GeV)
      2: low-pT tracking drop (3.0% at pT_e = 0.2 GeV, decay scale 0.25 GeV)
      3: |eta_e| slope        (2.5% from eta=0 to edge)
    through exact 2-body pair acceptance to derive physical (dY/Y, dlam_HX) mode vectors.
    """
    import spectral_models as sm
    nM, npT = len(Ms), len(pTs)
    dY_modes = np.zeros((4, nM, npT))
    dL_modes = np.zeros((4, nM, npT))
    amps = [0.025, 0.020, 0.030, 0.025]

    uy, wy = np.polynomial.legendre.leggauss(5)
    ys = 0.5 * eta_e_max * (uy + 1.0); wys = 0.5 * eta_e_max * wy
    cs, wc = np.polynomial.legendre.leggauss(32)
    ps, wp = np.polynomial.legendre.leggauss(16)
    phi = 0.5 * np.pi * (ps + 1.0); wphi = 0.5 * wp
    C = cs[:, None]; P = phi[None, :]

    for i, M in enumerate(Ms):
        E_s = 0.5 * M
        p_s = np.sqrt(max(0.0, E_s**2 - sm.M_E**2))
        ST = np.sqrt(np.maximum(0.0, 1.0 - cs**2))[:, None]
        kx = p_s*ST*np.cos(P); ky = p_s*ST*np.sin(P); kz = p_s*C
        for j, pT in enumerate(pTs):
            lam = float(l0[i, j])
            mT = np.sqrt(M**2 + pT**2)
            g_c = (1.0 + lam * cs**2) / (2.0 * (1.0 + lam / 3.0))
            a_nom = np.zeros(32)
            a_pert = np.zeros((4, 32))
            for yv, wyv in zip(ys, wys):
                pL = mT*np.sinh(yv); E0 = mT*np.cosh(yv); pm0 = np.sqrt(pT**2 + pL**2)
                ez = np.array([pT/pm0, 0.0, pL/pm0]); ey = np.array([0.0, 1.0, 0.0]); ex = np.array([pL/pm0, 0.0, -pT/pm0])
                def _kin(sgn):
                    ppar = (pm0*E_s + sgn*kz*E0)/M
                    px0 = sgn*(kx*ex[0]+ky*ey[0])+ppar*ez[0]
                    py0 = sgn*(kx*ex[1]+ky*ey[1])+ppar*ez[1]
                    pz0 = sgn*(kx*ex[2]+ky*ey[2])+ppar*ez[2]
                    pTe = np.sqrt(px0**2+py0**2); pe = np.sqrt(px0**2+py0**2+pz0**2)
                    etae = 0.5*np.log(np.maximum(pe+pz0, 1e-15)/np.maximum(pe-pz0, 1e-15))
                    return pTe, np.abs(etae), (pTe > pT_e_min) & (np.abs(etae) < eta_e_max)
                pT1, ae1, ok1 = _kin(+1.0)
                pT2, ae2, ok2 = _kin(-1.0)
                ok = ok1 & ok2
                a_nom += 2.0 * wyv * (ok @ wphi)
                m_vals = [
                    np.ones_like(pT1) + np.ones_like(pT2),
                    (pT1 - 0.5) + (pT2 - 0.5),
                    np.exp(-(np.maximum(pT1, pT_e_min) - pT_e_min) / 0.25) + np.exp(-(np.maximum(pT2, pT_e_min) - pT_e_min) / 0.25),
                    (ae1 / eta_e_max) + (ae2 / eta_e_max),
                ]
                for km in range(4):
                    a_pert[km] += 2.0 * wyv * ((ok * (1.0 + amps[km] * m_vals[km])) @ wphi)
            m0 = float(np.sum(wc * a_nom * g_c))
            m0_a = float(np.sum(wc * a_nom))
            m2_a = float(np.sum(wc * a_nom * cs**2))
            m4_a = float(np.sum(wc * a_nom * cs**4))
            for km in range(4):
                m0_p = float(np.sum(wc * a_pert[km] * g_c))
                dY_modes[km, i, j] = (m0_p - m0) / max(m0, 1e-30)
                c2_p = float(np.sum(wc * a_pert[km] * g_c * cs**2)) / max(m0_p, 1e-30)
                den = m4_a - c2_p * m2_a
                lam_p = (c2_p * m0_a - m2_a) / den if abs(den) > 1e-12 else lam
                dL_modes[km, i, j] = np.clip(lam_p - lam, -0.5, 0.5)
    return dY_modes, dL_modes


def build_physical_factor_covariance(
    em_ref: dict, yt0: np.ndarray, l0: np.ndarray,
    Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
    mc_bkg: dict, dY_eff_modes: np.ndarray, dL_eff_modes: np.ndarray,
) -> np.ndarray:
    """
    Zero-kernel-parameter physical factor covariance model: builds Sigma_syst
    strictly as a sum of rank-1 physical experimental nuisance outer products
    (4 single-electron efficiency modes, 3 MC-derived combinatorial R-bias modes,
    LF eta/omega/phi norm+slope modes, residual HF norm+slope modes) plus a
    local uncorrelated bin-to-bin unfolding floor (2.5% yield, 0.02 polarization).
    """
    nM, npT = yt0.shape
    n = nM * npT
    Sig = em_ref["Sigma_stat"].copy()
    f_exc = em_ref["f_exc"]
    acc_yint = em_ref["acc_yint"]

    # 1) 4 physical single-electron efficiency modes (coupled Y & lambda) + local floor
    for km in range(4):
        v = np.concatenate([((dY_eff_modes[km] / f_exc) * yt0).ravel(), (dL_eff_modes[km] / f_exc).ravel()])
        Sig += np.outer(v, v)
    Sig[:n, :n] += np.diag(((0.025 / f_exc) * yt0).ravel()**2)
    Sig[n:, n:] += np.diag(np.full(n, 0.020**2))

    # 2) Combinatorial R-bias using MC-derived B_MC(M, pT) and exact dlam/deps
    B_mc = np.zeros_like(yt0)
    for i in range(nM):
        B_mc[i] = float(np.sum(em_ref["B_comb"][i])) * mc_bkg["w_MC"][i]
    dlam_bs = mc_bkg["dlam_deps"]
    MM, PP = np.meshgrid(Ms, pTs, indexing="ij")
    m_tilt = (MM - 0.85) / 0.50
    p_tilt = (PP - 1.20) / 1.00
    for amp_b, sh in [(1.5e-4, np.ones_like(MM)), (1.0e-4, m_tilt), (1.0e-4, p_tilt)]:
        fb = (amp_b * B_mc / np.maximum(em_ref["N_exc"], 1e-30)) * sh
        v = np.concatenate([(fb * yt0).ravel(), (fb * dlam_bs).ravel()])
        Sig += np.outer(v, v)
    fbu = 0.6e-4 * B_mc / np.maximum(em_ref["N_exc"], 1e-30)
    Sig[:n, :n] += np.diag((fbu * yt0).ravel()**2)
    Sig[n:, n:] += np.diag((fbu * np.abs(dlam_bs)).ravel()**2)

    # 3) LF cocktail (eta/eta', omega, phi): norm (8%) + pT-slope (6%) + local (3%)
    for rat_1d in [LOI_LF_ETA_RAT, LOI_LF_OM_RAT, LOI_LF_PHI_RAT]:
        N_src = np.zeros_like(yt0)
        for i, M in enumerate(Ms):
            w = pTs * np.exp(-np.sqrt(M**2 + pTs**2) / 0.26) * dpTs * acc_yint[i]
            N_src[i] = rat_1d[i] * float(np.sum(em_ref["N_exc"][i])) * w / np.maximum(np.sum(w), 1e-30)
        fs = N_src / np.maximum(em_ref["N_exc"], 1e-30)
        for a_s, sh in [(0.08, np.ones_like(MM)), (0.06, p_tilt)]:
            v = np.concatenate([(a_s * fs * sh * yt0).ravel(), (a_s * fs * sh * l0).ravel()])
            Sig += np.outer(v, v)
        Sig[:n, :n] += np.diag((0.03 * fs * yt0).ravel()**2)
        Sig[n:, n:] += np.diag((0.05 * fs).ravel()**2)

    # 4) Residual HF: norm (11%) + pT-slope (9%) + M-slope (5%) + local (3%)
    N_hf = np.zeros_like(yt0)
    for i, M in enumerate(Ms):
        w = pTs * np.exp(-np.sqrt(M**2 + pTs**2) / 0.50) * dpTs * acc_yint[i]
        N_hf[i] = LOI_HF_RAT_1D[i] * float(np.sum(em_ref["N_exc"][i])) * w / np.maximum(np.sum(w), 1e-30)
    fhf = N_hf / np.maximum(em_ref["N_exc"], 1e-30)
    for a_h, sh in [(0.11, np.ones_like(MM)), (0.09, p_tilt), (0.05, m_tilt)]:
        v = np.concatenate([(a_h * fhf * sh * yt0).ravel(), (a_h * fhf * sh * l0).ravel()])
        Sig += np.outer(v, v)
    Sig[:n, :n] += np.diag((0.03 * fhf * yt0).ravel()**2)
    Sig[n:, n:] += np.diag((0.10 * fhf).ravel()**2)

    return 0.5 * (Sig + Sig.T)


def build_its3_covariance(
    yt0: np.ndarray, l0: np.ndarray,
    Ms: np.ndarray, dMs: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
    acc_grids_08: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict:
    """
    ALICE Run 4 (ITS3) benchmark calibrated to ALICE 3 LoI Sec. 3.3.3.1, Sec. 3.3.3.3,
    Fig. 60, and Fig. 40 (L_int = 10 nb^-1):
    L_int = 10 nb^-1, |eta_e| < 0.8, 30% prompt DCA efficiency (eps_pair = 0.22),
    ITS3 residual heavy-flavor uncertainty from Fig. 60 right (up to 18% at M=1.5 GeV),
    and 2x lower S/B from larger inner-layer material budget.
    """
    its3_hf = np.array([0.03, 0.05, 0.07, 0.09, 0.11, 0.12, 0.17, 0.30, 0.43, 0.70, 0.97, 1.20])
    return build_alice3_covariance(
        yt0, l0, Ms, dMs, pTs, dpTs, acc_grids_08,
        L_int_nb=10.0, eps_pair=0.22,
        sig_eff_corr=0.06, sig_eff_loc=0.03, b_bkg=3e-4, sig_pol_acc=0.04,
        corr_regime="nominal", sb_scale=0.50, hf_rat_1d=its3_hf,
    )


def evaluate_rebinning_ladder(
    Sigma_2D: np.ndarray, g0: dict, g1: dict, get_H0_map, combine_fn,
    Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
    th0: np.ndarray, pr: np.ndarray, bnd: list,
) -> list[dict]:
    """
    Coarse-grain 6 pT bins monotonically (12x1 -> 12x2 -> 12x3 -> 12x6) from ONE
    underlying 144x144 Sigma_2D via exact Jacobian propagation, preserving exact
    yield sums and Seck Eq. 8 polarization weights.
    """
    nM, npT = len(Ms), len(pTs)
    n = nM * npT
    yt0, l0, _ = combine_fn(g0, use_H1=False)
    yt1, l1, _ = combine_fn(g1, use_H1=True)
    x0 = np.concatenate([yt0.ravel(), l0.ravel()])
    x1 = np.concatenate([yt1.ravel(), l1.ravel()])

    schemes = [
        ("12x1_1D",     [[0, 1, 2, 3, 4, 5]]),
        ("12x2_coarse", [[0, 1, 2], [3, 4, 5]]),
        ("12x3_mid",    [[0, 1], [2, 3], [4, 5]]),
        ("12x6_full",   [[0], [1], [2], [3], [4], [5]]),
    ]
    rows = []
    for label, pt_groups in schemes:
        ng = len(pt_groups)
        def _map(x, pt_groups=pt_groups, ng=ng):
            y = x[:n].reshape(nM, npT); l = x[n:].reshape(nM, npT)
            yr = np.zeros((nM, ng)); lr = np.zeros((nM, ng))
            for gi, cols in enumerate(pt_groups):
                dp_g = dpTs[cols]
                yr[:, gi] = np.sum(y[:, cols] * dp_g[None, :], axis=1) / np.sum(dp_g)
                w2 = (y[:, cols] / (3.0 + l[:, cols])) * dp_g[None, :]
                lr[:, gi] = np.sum(w2 * l[:, cols], axis=1) / np.maximum(np.sum(w2, axis=1), 1e-30)
            return yr.ravel(), lr.ravel()

        def _eval(use_pol: bool):
            f0y, f0l = _map(x0)
            f0 = np.concatenate([f0y, f0l]) if use_pol else f0y
            G = np.zeros((len(f0), 2 * n))
            for j in range(2 * n):
                eps = 1e-5 * max(abs(x0[j]), 1e-12) if j < n else 1e-5
                xp = x0.copy(); xm = x0.copy(); xp[j] += eps; xm[j] -= eps
                py, pl = _map(xp); my, ml = _map(xm)
                G[:, j] = ((np.concatenate([py, pl]) if use_pol else py) - (np.concatenate([my, ml]) if use_pol else my)) / (2.0 * eps)
            C_r = 0.5 * (G @ Sigma_2D @ G.T + (G @ Sigma_2D @ G.T).T)
            f1y, f1l = _map(x1)
            mu1 = np.concatenate([f1y, f1l]) if use_pol else f1y
            def _ef(th):
                mp = get_H0_map(th[0], th[3]); y, l, _ = combine_fn(mp, th[1], th[2], th[4])
                ry, rl = _map(np.concatenate([y.ravel(), l.ravel()]))
                return np.concatenate([ry, rl]) if use_pol else ry
            r = fisher_and_profile_cov(_ef, th0, pr, mu1, C_r, True, bnd, n_restarts=1)
            return r, np.sqrt(np.diag(C_r)), f0y

        ry, dy, f0y = _eval(use_pol=False)
        rc, dc, _ = _eval(use_pol=True)
        rows.append({
            "scheme": label,
            "n_bins": nM * ng,
            "n_pT_bins": ng,
            "med_rel_y_err": float(np.median(dy / f0y)),
            "med_pol_err": float(np.median(dc[len(f0y):])),
            "yield_fisher": ry["fisher_dchi2"],
            "yield_prof": ry["prof_dchi2"],
            "comb_fisher": rc["fisher_dchi2"],
            "comb_prof": rc["prof_dchi2"],
        })
    return rows


def run_paired_toy_mc_validation(
    Sigma_2D: np.ndarray, g0: dict, g1: dict, get_H0_map, combine_fn,
    Ms: np.ndarray, pTs: np.ndarray, dpTs: np.ndarray,
    th0: np.ndarray, pr: np.ndarray, bnd: list,
    n_toys: int = 400, seed: int = 2026,
) -> dict:
    """
    Paired correlated pseudo-experiment (toy MC) validation of the Cowan-Cranmer-
    Gross-Vitells profile-likelihood discovery test statistic q_0 under H0 and H1*
    on identical 144-D correlated draws from N(0, Sigma_2D) for dNdM, d2N_dMdpT,
    and combined_yield_pol.
    """
    n = len(Ms) * len(pTs)
    yt0, l0, _ = combine_fn(g0, use_H1=False)
    yt1, l1, _ = combine_fn(g1, use_H1=True)
    x0 = np.concatenate([yt0.ravel(), l0.ravel()])
    x1 = np.concatenate([yt1.ravel(), l1.ravel()])

    obs_toys = ["dNdM", "d2N_dMdpT", "combined_yield_pol"]
    prep = {}
    for obs in obs_toys:
        C = propagate_observable_covariance(Sigma_2D, x0, obs, Ms, pTs, dpTs)
        d_s, L_r, _ = _cholesky_equilibrated(C)
        mu0 = observable_from_2d(x0, obs, Ms, pTs, dpTs)
        mu1 = observable_from_2d(x1, obs, Ms, pTs, dpTs)
        def _ef(th, obs=obs):
            mp = get_H0_map(th[0], th[3]); y, l, _ = combine_fn(mp, th[1], th[2], th[4])
            return observable_from_2d(np.concatenate([y.ravel(), l.ravel()]), obs, Ms, pTs, dpTs)
        J = np.zeros((len(mu0), len(th0)))
        steps = np.array([0.002, 0.01, 0.01, 0.01, 0.01])
        for k in range(len(th0)):
            tp = th0.copy(); tm = th0.copy(); tp[k] += steps[k]; tm[k] -= steps[k]
            J[:, k] = (_ef(tp) - _ef(tm)) / (tp[k] - tm[k])
        WJ = np.linalg.solve(L_r, J / d_s[:, None])
        I_tt = WJ.T @ WJ + np.diag(1.0 / pr**2)
        wd_sig = np.linalg.solve(L_r, (mu1 - mu0) / d_s)
        prep[obs] = dict(d_s=d_s, L_r=L_r, mu0=mu0, ef=_ef, WJ=WJ, I_tt=I_tt, wd_sig=wd_sig, sig_n2=float(np.dot(wd_sig, wd_sig)))

    d6, L6, _ = _cholesky_equilibrated(Sigma_2D)
    rng = np.random.default_rng(seed)
    eps_2d = (rng.standard_normal((n_toys, 2 * n)) @ L6.T) * d6[None, :]

    def _q0_single(data_vec, pi):
        d_s, L_r, ef, wd_sig, sig_n2 = pi["d_s"], pi["L_r"], pi["ef"], pi["wd_sig"], pi["sig_n2"]
        wd0 = np.linalg.solve(L_r, (data_vec - pi["mu0"]) / d_s)
        dth0 = np.linalg.solve(pi["I_tt"], pi["WJ"].T @ wd0)
        s0 = np.clip(th0 + dth0, [b[0] for b in bnd], [b[1] for b in bnd])
        def obj0(th):
            r = np.linalg.solve(L_r, (data_vec - ef(th)) / d_s)
            pv = (th - th0) / pr
            return float(np.dot(r, r) + np.dot(pv, pv))
        r0 = optimize.minimize(obj0, s0, method="L-BFGS-B", bounds=bnd, options={"ftol": 1e-8, "maxiter": 60})
        def objf(th):
            r = np.linalg.solve(L_r, (data_vec - ef(th)) / d_s)
            ah = max(0.0, float(np.dot(r, wd_sig)) / sig_n2)
            ra_v = r - ah * wd_sig
            pv = (th - th0) / pr
            return float(np.dot(ra_v, ra_v) + np.dot(pv, pv))
        rf = optimize.minimize(objf, r0.x, method="L-BFGS-B", bounds=bnd, options={"ftol": 1e-8, "maxiter": 60})
        return max(0.0, float(r0.fun - rf.fun))

    q0_H0 = {o: np.zeros(n_toys) for o in obs_toys}
    q0_H1 = {o: np.zeros(n_toys) for o in obs_toys}
    for obs in obs_toys:
        pi = prep[obs]
        for t in range(n_toys):
            q0_H0[obs][t] = _q0_single(observable_from_2d(x0 + eps_2d[t], obs, Ms, pTs, dpTs), pi)
            q0_H1[obs][t] = _q0_single(observable_from_2d(x1 + eps_2d[t], obs, Ms, pTs, dpTs), pi)

    summary = {"n_toys": n_toys, "observables": {}}
    for obs in obs_toys:
        z1 = np.sqrt(q0_H1[obs])
        q16, q50, q84 = np.percentile(q0_H1[obs], [16, 50, 84])
        z16, z50, z84 = np.percentile(z1, [16, 50, 84])
        summary["observables"][obs] = {
            "H0_frac_pos": float(np.mean(q0_H0[obs] > 1e-6)),
            "H0_q95": float(np.percentile(q0_H0[obs], 95)),
            "H1_q0_p16": float(q16), "H1_q0_median": float(q50), "H1_q0_p84": float(q84),
            "H1_Z_p16": float(z16), "H1_Z_median": float(z50), "H1_Z_p84": float(z84),
            "H1_power_2sig": float(np.mean(z1 >= 2.0)),
            "H1_power_3sig": float(np.mean(z1 >= 3.0)),
            "q0_H0_samples": q0_H0[obs].tolist(),
            "q0_H1_samples": q0_H1[obs].tolist(),
        }
    summary["paired_win_comb_over_dNdM"] = float(np.mean(q0_H1["combined_yield_pol"] > q0_H1["dNdM"]))
    summary["paired_win_y2d_over_dNdM"] = float(np.mean(q0_H1["d2N_dMdpT"] > q0_H1["dNdM"]))
    return summary
