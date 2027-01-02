#!/usr/bin/env python3
"""Template-based polarized foreground cleaning for Planck PR4 HFI 100 and 143 GHz
using PR4 353 GHz (thermal dust) and PR4 30 GHz (synchrotron) as external templates.

For each target frequency nu in {100, 143} and split s in {rh1, rh2}:
  m_clean(p) = (m_nu(p) - alpha * m_353(p) - beta * m_30(p)) / (1 - alpha - beta)
where (alpha, beta) are fitted jointly on (Q, U) over the analysis mask by weighted
least squares (with inverse pixel variance weights, or uniform weights checked as sensitivity).
Note the (1 - alpha - beta) rescaling cancels the small CMB signal present in the 353 and 30 GHz
template maps (since CMB is identical in thermodynamic uK_CMB units across all frequencies!).
Follows the standard template-fitting method used in Planck low-ell analyses
(e.g. Pagano et al. 2020; Chiocchetta et al. 2021, 2012.00024 Sec. 2).

Cross-cleaning check: to avoid noise bias in (alpha, beta) from template noise,
fit (alpha, beta) using the *other* split of 353 and 30 GHz (or full split) and also
report dust-only vs dust+synch and mask variations!
"""
import numpy as np
import healpy as hp
import cmb_core as cc


def reconstruct_map_from_alm(npz_path, nside, w_t, w_p, lmax):
    d = np.load(npz_path)
    lm_in = int(d["lmax"])
    def trunc(alm):
        out = np.zeros(hp.Alm.getsize(lmax), dtype=np.complex128)
        for m in range(lmax + 1):
            idx_o = hp.Alm.getidx(lmax, np.arange(m, lmax + 1), m)
            idx_i = hp.Alm.getidx(lm_in, np.arange(m, lmax + 1), m)
            out[idx_o] = alm[idx_i]
        return out
    at = hp.almxfl(trunc(d["alm_t_dec"]), w_t)
    ae = hp.almxfl(trunc(d["alm_e_dec"]), w_p)
    ab = hp.almxfl(trunc(d["alm_b_dec"]), w_p)
    # Remove monopole and dipole
    for a in (at, ae, ab):
        a[hp.Alm.getidx(lmax, 0, 0)] = 0.0
        a[hp.Alm.getidx(lmax, 1, 0)] = 0.0
        a[hp.Alm.getidx(lmax, 1, 1)] = 0.0
    t, q, u = hp.alm2map([at, ae, ab], nside=nside, lmax=lmax, pol=True)
    return t, q, u


def fit_qu_templates(q_t, u_t, q_dust, u_dust, q_sync, u_sync, mask, w_pix=None, use_sync=True):
    """Fit Q,U_target = alpha * Q,U_dust + beta * Q,U_sync (+ const) on mask > 0.
    Wait: subtract mean? No, spin-2 Q,U have no monopole; fit linear alpha, beta only.
    Returns (alpha, beta, alpha_err, beta_err, rms_before, rms_after).
    """
    ok = mask > 0
    y = np.concatenate([q_t[ok], u_t[ok]])
    d = np.concatenate([q_dust[ok], u_dust[ok]])
    if use_sync:
        s = np.concatenate([q_sync[ok], u_sync[ok]])
        X = np.column_stack([d, s])
    else:
        X = d[:, None]
    if w_pix is None:
        wt = np.ones_like(y)
    else:
        w1 = w_pix[ok]
        wt = np.concatenate([w1, w1])
    sw = np.sqrt(wt)
    Xw = X * sw[:, None]
    yw = y * sw
    cov = np.linalg.inv(Xw.T @ Xw)
    coef = cov @ (Xw.T @ yw)
    res = y - X @ coef
    # Rough residual variance (ignores spatial correlation; quoted as formal only)
    dof = max(len(y) - X.shape[1], 1)
    s2 = np.sum(wt * res * res) / dof
    errs = np.sqrt(np.diag(cov) * s2)
    alpha = float(coef[0])
    beta = float(coef[1]) if use_sync else 0.0
    a_err = float(errs[0])
    b_err = float(errs[1]) if use_sync else 0.0
    rms_b = float(np.sqrt(np.mean(y ** 2)))
    rms_a = float(np.sqrt(np.mean(res ** 2)))
    return alpha, beta, a_err, b_err, rms_b, rms_a


def clean_pr4_qu(q_nu, u_nu, q_353, u_353, q_030, u_030, alpha, beta):
    """Apply foreground cleaning and divide by (1 - alpha - beta) to preserve unit CMB gain."""
    denom = 1.0 - alpha - beta
    return (q_nu - alpha * q_353 - beta * q_030) / denom, (u_nu - alpha * u_353 - beta * u_030) / denom


def load_npipe_e_tf(fits_path, lmax):
    """Load official Planck PR4/NPIPE large-scale E-mode amplitude transfer function k_l
    from a QuickPol-format FITS table (e.g. Bl_TEB_npipe6v20_100GHzx100GHz_only_E_tf_60fsky.fits).
    Returns float64 array of length lmax+1 with k_0 = k_1 = 1.0 and exact official values for l >= 2.
    """
    from astropy.io import fits
    with fits.open(fits_path) as hdul:
        e_tf = np.asarray(hdul[1].data["E"][:lmax + 1], dtype=np.float64).copy()
    e_tf[:2] = 1.0
    return e_tf


def effective_cleaned_e_tf(k_raw, alpha, beta):
    """Exact effective CMB E-mode amplitude transfer function of the template-cleaned PR4 map
        m_nu^{clean} = (m_nu - alpha * m_353 - beta * m_030) / (1 - alpha - beta).
    Per Planck Collaboration LVII (arXiv:2007.04997, Sec. 4.3 & Fig. 12), 353 GHz and 30 GHz
    are calibrated without a polarization prior and therefore suffer no CMB E-mode signal loss
    (k_l^{353} = k_l^{030} = 1), whereas 100 and 143 GHz carry amplitude response k_l^{(nu)}.
    Foreground polarization is unsuppressed (Sec. 4.3.1), so the CMB E-mode response after
    linear template removal is:
        k_l^{eff,(nu)} = (k_l^{(nu)} - alpha - beta) / (1 - alpha - beta).
    """
    denom = 1.0 - float(alpha) - float(beta)
    out = np.ones_like(k_raw, dtype=np.float64)
    out[2:] = (np.asarray(k_raw, dtype=np.float64)[2:] - float(alpha) - float(beta)) / denom
    return out
