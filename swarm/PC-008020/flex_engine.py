#!/usr/bin/env python3
"""
Self-contained FFT-accelerated self-consistent FLEX + linearized Eliashberg solver
for single-correlated-orbital multi-band models in 2D and 3D (PC-008020):
  - 1-band 2D Hubbard model
  - 2-orbital 2D/3D d-s model (Ni dx2-y2 + interstitial s / rare-earth beta)
  - 3-orbital 2D d-px-py Emery model (Ni/Cu dx2-y2 + O px, py)

Uses full double precision (complex128), exact analytical 1/(i*omega_n) tail
subtraction on midpoint imaginary-time grid tau_l = (l+0.5)*beta/Nw, exact
non-interacting Green's function subtraction for orbital occupancies, secant
chemical-potential update, and Anderson (DIIS) mixing for Sigma_dd.
"""
import numpy as np
from scipy import fft as sfft
from scipy.optimize import brentq


def make_wn_pos(Nw, beta):
    """Positive fermionic Matsubara frequencies omega_n = (2n+1)*pi/beta, n=0..Nw//2-1."""
    n = np.arange(Nw // 2, dtype=np.float64)
    return (2.0 * n + 1.0) * np.pi / beta


def fermi_pos_to_tau_real(G_pos, beta):
    """Transform G(k..., i*w_n) (positive frequencies) to real G(k..., tau_l)
    on midpoint grid tau_l = (l+0.5)*beta/Nw with exact 1/(i*w_n) tail subtraction.
    """
    Nw = 2 * G_pos.shape[-1]
    wn_pos = make_wn_pos(Nw, beta)
    dG_pos = G_pos - 1.0 / (1j * wn_pos)
    dG_full = np.concatenate([dG_pos, np.conj(dG_pos[..., ::-1])], axis=-1)
    n = np.fft.fftfreq(Nw, d=1.0 / Nw)
    l = np.arange(Nw, dtype=np.float64)
    phase_n = np.exp(-1j * np.pi * n / Nw)
    phase_l = np.exp(-1j * np.pi * (l + 0.5) / Nw)
    dG_tau = (1.0 / beta) * phase_l * sfft.fft(dG_full * phase_n, axis=-1, workers=1)
    return np.real(dG_tau) - 0.5


def fermi_tau_real_to_pos(F_tau, beta):
    """Inverse transform real F(k..., tau_l) to positive fermionic Matsubara frequencies."""
    Nw = F_tau.shape[-1]
    l = np.arange(Nw, dtype=np.float64)
    n_pos = np.arange(Nw // 2, dtype=np.float64)
    phase_l = np.exp(1j * np.pi * (l + 0.5) / Nw)
    phase_n = np.exp(1j * np.pi * n_pos / Nw)
    F_full = sfft.ifft(F_tau * phase_l, axis=-1, workers=1)
    return beta * phase_n * F_full[..., : Nw // 2]


def bose_tau_real_to_iv_real(B_tau, beta):
    """Transform real bosonic B(q..., tau_l) to real even bosonic Matsubara B(q..., i*nu_m)."""
    Nw = B_tau.shape[-1]
    m = np.fft.fftfreq(Nw, d=1.0 / Nw)
    phase_m = np.exp(1j * np.pi * m / Nw)
    return np.real(beta * phase_m * sfft.ifft(B_tau, axis=-1, workers=1))


def bose_iv_real_to_tau_real(B_iv, beta):
    """Transform real bosonic B(q..., i*nu_m) to real midpoint grid tau_l."""
    Nw = B_iv.shape[-1]
    m = np.fft.fftfreq(Nw, d=1.0 / Nw)
    phase_m = np.exp(-1j * np.pi * m / Nw)
    return np.real((1.0 / beta) * sfft.fft(B_iv * phase_m, axis=-1, workers=1))


def compute_chi0_dd(G_dd_pos, beta):
    """Bare particle-hole bubble chi0_dd(q, i*nu_m) = -(T/Nk) sum_{k,n} G_dd(k+q,w+v) G_dd(k,w)."""
    k_axes = tuple(range(G_dd_pos.ndim - 1))
    G_kt = fermi_pos_to_tau_real(G_dd_pos, beta)
    G_rt = np.real(sfft.ifftn(G_kt, axes=k_axes, workers=1))
    G_rev = G_rt[..., ::-1]
    for ax in k_axes:
        G_rev = np.roll(np.flip(G_rev, axis=ax), 1, axis=ax)
    chi0_rt = G_rt * G_rev
    chi0_qt = np.real(sfft.fftn(chi0_rt, axes=k_axes, workers=1))
    return bose_tau_real_to_iv_real(chi0_qt, beta)


def convolve_V_G_pos(V_qv, G_dd_pos, beta):
    """Dynamic self-energy Sigma_dyn(k, i*w_n) = (T/Nk) sum_{q,m} V(q,i*nu_m) G(k-q,i*w_n-i*nu_m)."""
    k_axes = tuple(range(G_dd_pos.ndim - 1))
    G_kt = fermi_pos_to_tau_real(G_dd_pos, beta)
    G_rt = np.real(sfft.ifftn(G_kt, axes=k_axes, workers=1))
    V_qt = bose_iv_real_to_tau_real(V_qv, beta)
    V_rt = np.real(sfft.ifftn(V_qt, axes=k_axes, workers=1))
    prod_kt = np.real(sfft.fftn(V_rt * G_rt, axes=k_axes, workers=1))
    return fermi_tau_real_to_pos(prod_kt, beta)


def solve_eliashberg_dwave(G_dd_pos, V_singlet_qv, beta, d_form_k, max_iter=80, tol=1e-6, enforce_d=True):
    """Leading even-frequency spin-singlet d_{x^2-y^2}-wave linearized Eliashberg eigenvalue."""
    k_axes = tuple(range(G_dd_pos.ndim - 1))
    Nw_half = G_dd_pos.shape[-1]
    Nw = 2 * Nw_half
    wn_pos = make_wn_pos(Nw, beta)
    absG2 = np.real(G_dd_pos * np.conj(G_dd_pos))

    V_qt = bose_iv_real_to_tau_real(V_singlet_qv, beta)
    V_rt = np.real(sfft.ifftn(V_qt, axes=k_axes, workers=1))

    n_full = np.fft.fftfreq(Nw, d=1.0 / Nw)
    l = np.arange(Nw, dtype=np.float64)
    phase_n_fwd = np.exp(-1j * np.pi * n_full / Nw)
    phase_l_fwd = np.exp(-1j * np.pi * (l + 0.5) / Nw)
    phase_l_inv = np.exp(1j * np.pi * (l + 0.5) / Nw)
    phase_n_inv = np.exp(1j * np.pi * np.arange(Nw_half, dtype=np.float64) / Nw)

    phi = (d_form_k[..., None] / (1.0 + (wn_pos / (4.0 * np.pi / beta)) ** 2)).astype(np.float64)
    phi /= np.linalg.norm(phi)

    lam = 0.0
    for _ in range(max_iter):
        F_pos = absG2 * phi
        F_full = np.concatenate([F_pos, F_pos[..., ::-1]], axis=-1)
        F_kt = np.real((1.0 / beta) * phase_l_fwd * sfft.fft(F_full * phase_n_fwd, axis=-1, workers=1))
        F_rt = np.real(sfft.ifftn(F_kt, axes=k_axes, workers=1))
        out_kt = np.real(sfft.fftn(-V_rt * F_rt, axes=k_axes, workers=1))
        out_full = sfft.ifft(out_kt * phase_l_inv, axis=-1, workers=1)
        phi_new = np.real(beta * phase_n_inv * out_full[..., :Nw_half])
        if enforce_d:
            phi_new = 0.5 * (phi_new - np.swapaxes(phi_new, 0, 1))
        lam_new = float(np.sum(phi * phi_new))
        norm = float(np.linalg.norm(phi_new))
        if norm < 1e-15:
            return 0.0, phi
        phi_next = phi_new / norm
        if abs(lam_new - lam) < tol and np.linalg.norm(phi_next - phi) < tol * 10:
            return lam_new, phi_next
        lam = lam_new
        phi = phi_next
    return lam, phi


def update_mu_secant(func, mu_init, target, tol=1e-7, max_steps=12):
    f0 = func(mu_init) - target
    if abs(f0) < tol:
        return mu_init
    dmu = np.clip(-f0 * 0.5, -0.15, 0.15)
    if abs(dmu) < 1e-4:
        dmu = 1e-3 if f0 < 0 else -1e-3
    mu1 = mu_init + dmu
    f1 = func(mu1) - target
    if abs(f1) < tol:
        return mu1
    m_prev, fp = mu_init, f0
    m_curr, fc = mu1, f1
    for _ in range(max_steps):
        if abs(fc - fp) < 1e-13:
            break
        step = np.clip(-fc * (m_curr - m_prev) / (fc - fp), -0.5, 0.5)
        m_next = m_curr + step
        fn = func(m_next) - target
        if abs(fn) < tol:
            return m_next
        m_prev, fp = m_curr, fc
        m_curr, fc = m_next, fn
    return brentq(lambda m: func(m) - target, mu_init - 2.0, mu_init + 2.0, xtol=tol)


def run_flex_generic(
    build_G_and_n,
    U,
    beta,
    target_n_tot,
    d_form_k,
    k_shape,
    Nw,
    max_iter=180,
    tol=1e-5,
    mix=0.22,
    diis_m=5,
    dc_mode="zero_static",
):
    """Self-consistent FLEX with Anderson acceleration (DIIS)."""
    Nw_half = Nw // 2
    Sigma = np.zeros((*k_shape, Nw_half), dtype=np.complex128)
    mu = brentq(lambda m: build_G_and_n(m, Sigma)[1] - target_n_tot, -60.0, 60.0, xtol=1e-9)
    G_dd, _, extra = build_G_and_n(mu, Sigma)
    nd_ref = extra["nd"]

    X_hist, R_hist = [], []
    alpha_S = 0.0
    diff = 1.0
    for it in range(max_iter):
        chi0 = compute_chi0_dd(G_dd, beta)
        chi0_max = float(np.max(chi0))
        alpha_S = U * chi0_max

        U_eff_s = U if alpha_S < 0.995 else 0.995 / chi0_max
        chi_s = chi0 / (1.0 - U_eff_s * chi0)
        chi_c = chi0 / (1.0 + U * chi0)
        V_eff = (U ** 2) * (1.5 * chi_s + 0.5 * chi_c - chi0)

        Sigma_dyn = convolve_V_G_pos(V_eff, G_dd, beta)
        if dc_mode == "hartree":
            Sigma_new = Sigma_dyn + U * 0.5 * extra["nd"]
        elif dc_mode == "hartree_diff":
            Sigma_new = Sigma_dyn + U * 0.5 * (extra["nd"] - nd_ref)
        else:
            Sigma_new = Sigma_dyn

        res = Sigma_new - Sigma
        diff = float(np.max(np.abs(res)))
        if diff < tol and alpha_S < 0.994:
            Sigma = Sigma_new
            break

        w_mix = mix if alpha_S < 0.96 else min(mix, 0.12)
        if diis_m > 0 and it >= 3 and alpha_S < 0.992:
            x_vec = np.concatenate([Sigma.real.ravel(), Sigma.imag.ravel()])
            r_vec = np.concatenate([res.real.ravel(), res.imag.ravel()])
            X_hist.append(x_vec)
            R_hist.append(r_vec)
            if len(X_hist) > diis_m:
                X_hist.pop(0)
                R_hist.pop(0)
            m = len(X_hist)
            if m >= 2:
                B = np.empty((m + 1, m + 1), dtype=np.float64)
                for i in range(m):
                    for j in range(i, m):
                        val = float(np.dot(R_hist[i], R_hist[j]))
                        B[i, j] = B[j, i] = val
                B[:m, m] = -1.0
                B[m, :m] = -1.0
                B[m, m] = 0.0
                rhs = np.zeros(m + 1, dtype=np.float64)
                rhs[m] = -1.0
                B[:m, :m] += 1e-12 * np.trace(B[:m, :m]) / m * np.eye(m)
                try:
                    c = np.linalg.solve(B, rhs)[:m]
                    if np.max(np.abs(c)) < 10.0:
                        x_acc = sum(c[i] * (X_hist[i] + w_mix * R_hist[i]) for i in range(m))
                        half = x_acc.size // 2
                        Sigma = (x_acc[:half] + 1j * x_acc[half:]).reshape(Sigma.shape)
                    else:
                        Sigma = Sigma + w_mix * res
                except np.linalg.LinAlgError:
                    Sigma = Sigma + w_mix * res
            else:
                Sigma = Sigma + w_mix * res
        else:
            X_hist.clear()
            R_hist.clear()
            Sigma = Sigma + w_mix * res

        mu = update_mu_secant(lambda m: build_G_and_n(m, Sigma)[1], mu, target_n_tot, tol=1e-7)
        G_dd, _, extra = build_G_and_n(mu, Sigma)

    chi0 = compute_chi0_dd(G_dd, beta)
    chi0_max = float(np.max(chi0))
    alpha_S = float(U * chi0_max)
    U_eff_s = U if alpha_S < 0.995 else 0.995 / chi0_max
    chi_s = chi0 / (1.0 - U_eff_s * chi0)
    chi_c = chi0 / (1.0 + U * chi0)
    V_singlet = U + (U ** 2) * (1.5 * chi_s - 0.5 * chi_c)
    lam_d, _ = solve_eliashberg_dwave(G_dd, V_singlet, beta, d_form_k, enforce_d=True)

    w0 = np.pi / beta
    im_sig0 = np.imag(Sigma[..., 0])
    nx, ny = k_shape[0], k_shape[1]
    if len(k_shape) == 2:
        Z_inv_AN = float(1.0 - im_sig0[nx // 2, 0] / w0)
        Z_inv_N = float(1.0 - im_sig0[nx // 4, ny // 4] / w0)
    else:
        Z_inv_AN = float(1.0 - im_sig0[nx // 2, 0, 0] / w0)
        Z_inv_N = float(1.0 - im_sig0[nx // 4, ny // 4, 0] / w0)

    chi_s_0 = chi_s[..., 0]
    q_idx = np.unravel_index(np.argmax(chi_s_0), chi_s_0.shape)
    q_max_pi = tuple(2.0 * idx / sh for idx, sh in zip(q_idx, k_shape))

    return dict(
        converged=(diff < tol and alpha_S < 0.994),
        diff=diff,
        iters=it + 1,
        mu=mu,
        alpha_S=alpha_S,
        chi0_max=chi0_max,
        chi_s_max=float(np.max(chi_s_0)),
        q_max_pi=q_max_pi,
        lam_d=lam_d,
        Z_inv_AN=Z_inv_AN,
        Z_inv_N=Z_inv_N,
        extra=extra,
        Sigma=Sigma,
        G_dd=G_dd,
    )
