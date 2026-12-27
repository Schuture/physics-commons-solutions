"""
Vacuum (n -> 0) polaron and bipolaron (two-body bound state) solver for the
exact three-mode polar SrTiO3 model in the self-consistent GV (= n->0 scGW)
framework, using direct W_mats_F + analytic F3_sym (zero IR nullspace!).

Computes:
  1. Single-polaron properties at n = 0 (fixed mu_eff <= 0, T -> 0):
       - E_pol = Re Sigma(0, 0)
       - Z_w = 1 - d Im Sigma(0, iw) / dw |_{w -> 0}
       - Z_k = 1 + d Re Sigma(k, 0) / d eps_k |_{k -> 0}
       - m_p* / m* = Z_w / Z_k
  2. Vacuum two-body bipolaron properties:
       - T_pair(mu_eff = 0): pairing-onset temperature as mu_eff -> 0^-
       - E_b = -2 mu_eff* at low T where lam(Q=0; T, mu_eff*) = 1
       - RMS pair size xi_pair from psi(k) = (1/beta) sum_m |G|^2 Phi
       - Exact bipolaron effective mass m_B from small-Q curvature of lam(Q; T, mu_eff)
         via BOTH exact O(Q^2) perturbation theory (including ell=1 odd-frequency
         p-wave mixing!) AND independent direct finite-Q (l=0,1,2) solve!
"""
import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs, gmres
from scipy.linalg import solve as lsolve
from scipy.interpolate import CubicSpline
from solver_core import (
    get_ir_basis,
    make_radial_grid,
    build_coulomb_log_matrix,
    delta_f3_nu,
    delta_f3_tau,
    f3_nu,
    fermi_dist,
    fermi_tau_ref,
    make_smooth_w_grid,
    build_lorentz_K,
    sig_dyn_pole_exact,
    MSTAR,
    EPS_INF,
    W_TO,
    W_LO,
    EH_K,
    EH_MEV,
    A0_CM,
    A0_NM,
)

ZETA_32 = 2.612375348685488


def build_vacuum_polaron(T_K=0.05, mu_eff_K=0.0, nk=260, lam=1e9, eps_ir=1e-12, tol=1e-8, max_iter=200, damping=0.5, include_fock=True, k_mu_ref_K=1.5):
    """
    Solve the exact n = 0 self-consistent Born (GV, Pi = 0, Sigma_x = 0) polaron
    Dyson equation at fixed mu_eff = mu - Re Sigma(0, 0) <= 0.
    Uses a fixed reference scale k_mu_ref_K (when not None) so the radial momentum
    grid does not shift when mu_eff varies during finite-difference derivatives.
    """
    T = T_K / EH_K
    beta = 1.0 / T
    mu_eff = mu_eff_K / EH_K
    ir = get_ir_basis(beta, lam=lam, eps=eps_ir)

    k_lo = np.sqrt(2.0 * MSTAR * W_LO)
    k_to = np.sqrt(2.0 * MSTAR * W_TO)
    k_mu_energy = max(abs(mu_eff), T) if k_mu_ref_K is None else max(float(k_mu_ref_K) / EH_K, T)
    k_mu = np.sqrt(2.0 * MSTAR * k_mu_energy)
    k_min = min(k_mu * 1e-2, 1e-4)
    k_max = max(25.0 * k_lo[-1], 4.0)
    scales = [(sc, 4.0, 0.45) for sc in k_lo] + [(k_to[0], 2.0, 0.5), (k_mu, 4.0, 0.45)]
    k, wk = make_radial_grid(scales, k_min=k_min, k_max=k_max, n_pts=nk)
    eps_k = k**2 / (2.0 * MSTAR)

    M0 = build_coulomb_log_matrix(k, k, wk, ell=0)
    M1 = build_coulomb_log_matrix(k, k, wk, ell=1)
    dF3_tF = delta_f3_tau(ir.tauF, beta, W_TO, W_LO)
    fac_tF = (4.0 * np.pi / EPS_INF) * dF3_tF[:, None]

    Sig_rel = np.zeros((len(ir.wF), nk), dtype=np.complex128)
    E_pol = 0.0
    hist_x, hist_f = [], []
    conv = False
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    from solver_core import fermi_dist
    n_val = 0.0
    for it in range(1, max_iter + 1):
        xi_ref = eps_k - mu_eff + Sig_rel[0].real
        G_w = 1.0 / (1j * ir.wF[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
        G_ref_w = 1.0 / (1j * ir.wF[:, None] - xi_ref[None, :])
        # Exact Fock exchange cancels the spurious +(1-F3(0)) V_C n_k inside Sig_dyn whenever f(mu_eff/T) > 0!
        n_k = fermi_dist(xi_ref, beta) + ir.mats_sum_F(G_w - G_ref_w)
        n_val = float((1.0 / np.pi**2) * np.sum(k**2 * wk * n_k))
        Sig_x = -(VC0 @ n_k) if include_fock else np.zeros(nk)
        G_tF = fermi_tau_ref(xi_ref, ir.tauF, beta) + ir.wF_to_tauF(G_w - G_ref_w)
        Sig_tF = -fac_tF * (G_tF @ M0.T)
        Sig_raw = Sig_x[None, :] + ir.tauF_to_wF(Sig_tF)
        E_pol_new = float(Sig_raw[0, 0].real)
        Sig_new = Sig_raw - E_pol_new

        x_cur = np.concatenate([Sig_rel.real.ravel(), Sig_rel.imag.ravel()])
        g_cur = np.concatenate([Sig_new.real.ravel(), Sig_new.imag.ravel()])
        f_cur = g_cur - x_cur
        res = float(np.max(np.abs(f_cur)))
        if res < tol and it >= 3:
            Sig_rel = Sig_new
            E_pol = E_pol_new
            conv = True
            break

        hist_x.append(x_cur)
        hist_f.append(f_cur)
        if len(hist_x) > 7:
            hist_x.pop(0)
            hist_f.pop(0)
        if len(hist_x) >= 2:
            dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(len(hist_f) - 1)])
            dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(len(hist_x) - 1)])
            try:
                gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                gamma = lsolve(gram, dF.T @ hist_f[-1], assume_a="pos")
                x_next = hist_x[-1] + damping * hist_f[-1] - (dX + damping * dF) @ gamma
            except np.linalg.LinAlgError:
                x_next = x_cur + damping * f_cur
        else:
            x_next = x_cur + damping * f_cur
        sz = Sig_rel.size
        Sig_rel = (x_next[:sz] + 1j * x_next[sz:]).reshape(Sig_rel.shape)
        E_pol = E_pol_new

    G_w = 1.0 / (1j * ir.wF[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
    w = ir.wF
    Z_w_0 = float(1.0 - Sig_rel[0, 0].imag / w[0])
    p_zw = np.polyfit(w[:5], 1.0 - Sig_rel[:5, 0].imag / w[:5], 2)
    Z_w_extrap = float(p_zw[2])

    # Momentum renormalization Z_k = 1 + d Re Sig_rel(k, iw0) / d eps_k at k -> 0
    m_fit = (k > 0) & (k < 0.25 * k_lo[0])
    p_zk = np.polyfit(eps_k[m_fit], Sig_rel[0, m_fit].real, 2)
    Z_k_0 = float(1.0 + p_zk[1])
    mp_ratio = Z_w_0 / Z_k_0
    mp_extrap = Z_w_extrap / Z_k_0

    # Also build exact direct Matsubara kernel FW_even and FW_odd!
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    VC1 = (4.0 * np.pi / EPS_INF) * M1
    FW_even = 0.5 * (f3_nu(w[:, None] - w[None, :]) + f3_nu(w[:, None] + w[None, :])) * ir.W_mats_F[None, :]
    FW_odd = 0.5 * (f3_nu(w[:, None] - w[None, :]) - f3_nu(w[:, None] + w[None, :])) * ir.W_mats_F[None, :]

    # Exact odd-frequency Matsubara sum weights W_mats_odd? Wait: for imag-odd S_1(w),
    # (1/beta) sum_{all m} f_odd(w_m) g_even(w_m) with f_odd = 0.5*(F3(w-w') - F3(w+w')):
    # Since F3(w-w') - F3(w+w') = O(1/w'^3) as w'->inf and S_1 = O(1/w'^3), W_mats_F is accurate to 1e-8!
    return {
        "T_K": T_K, "T": T, "beta": beta, "mu_eff_K": mu_eff_K, "mu_eff": mu_eff,
        "ir": ir, "k": k, "wk": wk, "eps_k": eps_k, "M0": M0, "M1": M1, "VC0": VC0, "VC1": VC1,
        "FW_even": FW_even, "FW_odd": FW_odd, "dF3_tF": dF3_tF,
        "Sig_rel": Sig_rel, "G_w": G_w, "E_pol": E_pol, "mu_phys": mu_eff + E_pol, "n_val": n_val,
        "Z_w_0": Z_w_0, "Z_w_extrap": Z_w_extrap,
        "Z_k_0": Z_k_0, "mp_ratio": mp_ratio, "mp_extrap": mp_extrap,
        "converged": conv, "iters": it, "res": res,
    }


def solve_vacuum_gap_and_mass(pol, mu_eff_override=None, tol=1e-7, compute_mass=True, use_bare=False):
    """
    Exact direct-Matsubara gap eigenvalue, RMS pair radius xi_pair, and
    bipolaron effective mass m_B (with full ell=1 odd-frequency mixing!).
    """
    ir = pol["ir"]
    w, k, wk, eps_k = ir.wF, pol["k"], pol["wk"], pol["eps_k"]
    mu_eff = pol["mu_eff"] if mu_eff_override is None else float(mu_eff_override)
    Sig_rel = np.zeros_like(pol["Sig_rel"]) if use_bare else pol["Sig_rel"]
    G_w = 1.0 / (1j * w[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
    P0 = (G_w * np.conj(G_w)).real
    Nw, Nk = P0.shape
    VC0, VC1 = pol["VC0"], pol["VC1"]
    FW_e, FW_o = pol["FW_even"], pol["FW_odd"]

    def apply_K0(Phi):
        return -(FW_e @ ((P0 * Phi) @ VC0.T))

    def apply_K1_imag(S1_im):
        # For purely imag S1 = i * S1_im: -(FW_o @ (i * S1_im @ VC1.T)) = -i * (FW_o @ (S1_im @ VC1.T))
        return -(FW_o @ (S1_im @ VC1.T))

    op = LinearOperator((Nw * Nk, Nw * Nk), matvec=lambda v: apply_K0(v.reshape(Nw, Nk)).ravel(), dtype=np.float64)
    v0 = (np.where(w < W_LO[-1], 1.0, -0.5)[:, None] / (1.0 + (k / 0.05)[None, :] ** 2)).ravel()
    vals, vecs = eigs(op, k=2, which="LR", v0=v0, tol=tol, maxiter=300, ncv=25)
    order = np.argsort(-vals.real)
    lam = float(vals[order[0]].real)
    Phi = vecs[:, order[0]].real.reshape(Nw, Nk)
    if Phi[0, 0] < 0:
        Phi = -Phi

    # Exact symmetric inner product using W_mats_F
    w_meas = (k**2 * wk) / (2.0 * np.pi**2)

    def inner(A, B):
        return float(np.sum(w_meas * (ir.W_mats_F @ (A * B))))

    norm = inner(Phi, P0 * Phi)
    # Pair wavefunction psi(k) = (1/beta) sum_m P0 * Phi
    psi_k = ir.W_mats_F @ (P0 * Phi)
    dpsi_dk = np.gradient(psi_k, k, edge_order=2)
    r2_avg = float(np.sum(k**2 * wk * dpsi_dk**2) / np.sum(k**2 * wk * psi_k**2))
    xi_pair_a0 = np.sqrt(r2_avg)

    out = {"lam": lam, "xi_pair_a0": xi_pair_a0, "xi_pair_nm": xi_pair_a0 * A0_NM, "Phi": Phi, "psi_k": psi_k}
    if not compute_mass:
        return out

    # d lam / d mu_eff (exact Hellmann-Feynman holding Sig_rel fixed)
    dP_dmu = -2.0 * G_w.real * P0
    dlam_dmu = lam * inner(Phi, dP_dmu * Phi) / norm

    # Exact derivatives dG/dk and d^2G/dk^2 via CubicSpline in k
    cs_r = CubicSpline(k, G_w.real, axis=1)
    cs_i = CubicSpline(k, G_w.imag, axis=1)
    Gp = cs_r(k, 1) + 1j * cs_i(k, 1)
    Gpp = cs_r(k, 2) + 1j * cs_i(k, 2)
    lap_G = Gpp + (2.0 / k[None, :]) * Gp

    P1_im = (Gp * np.conj(G_w)).imag  # P1 = i * P1_im (odd in w)
    P2_avg = (1.0 / 12.0) * (lap_G * np.conj(G_w)).real - (1.0 / 12.0) * (Gp * np.conj(Gp)).real

    dlam_Q2_dir = lam * inner(Phi, P2_avg * Phi) / norm

    # Exact odd-frequency p-wave mixing: (lam - K_1) Phi_1 = K_1[P_1 * Phi]
    # Note: K_1[i * R] = i * apply_K1_imag(R)!
    rhs_1_im = apply_K1_imag(P1_im * Phi)

    def mv_1(v):
        x = v.reshape(Nw, Nk)
        return (lam * x - apply_K1_imag(P0 * x)).ravel()

    op_1 = LinearOperator((Nw * Nk, Nw * Nk), matvec=mv_1, dtype=np.float64)
    sol_1_im, info_1 = gmres(op_1, rhs_1_im.ravel(), rtol=1e-7, maxiter=120)
    Phi_1_im = sol_1_im.reshape(Nw, Nk)

    # P_1 * Phi_1 = (i * P1_im) * (i * Phi_1_im) = -P1_im * Phi_1_im!
    dlam_Q2_ind = -(1.0 / 3.0) * lam * inner(Phi, P1_im * Phi_1_im) / norm
    dlam_Q2_tot = dlam_Q2_dir + dlam_Q2_ind

    # Note exact physical chemical potential shift: d mu_eff = Z_w * d mu_phys
    # (since E_pol shifts by (1 - Z_w) d mu_phys at fixed band bottom!).
    # So at fixed Sig_rel: m_B = Z_w * (dlam/dmu_eff) / (-4 * dlam/dQ^2).
    Z_w_use = 1.0 if use_bare else pol["Z_w_0"]
    mB_dir_eff = dlam_dmu / (-4.0 * dlam_Q2_dir)
    mB_tot_eff = dlam_dmu / (-4.0 * dlam_Q2_tot)
    mB_dir = Z_w_use * mB_dir_eff
    mB_tot = Z_w_use * mB_tot_eff

    out.update({
        "dlam_dmu": float(dlam_dmu),
        "dlam_dmu_phys_Zw": float(Z_w_use * dlam_dmu),
        "dlam_Q2_dir": float(dlam_Q2_dir),
        "dlam_Q2_ind": float(dlam_Q2_ind),
        "dlam_Q2_tot": float(dlam_Q2_tot),
        "mB_dir": float(mB_dir),
        "mB_tot": float(mB_tot),
        "mB_eff_unscaled": float(mB_tot_eff),
        "mB_over_2mstar": float(mB_tot / (2.0 * MSTAR)),
        "mB_over_2mp": float(mB_tot / (2.0 * MSTAR * pol["mp_ratio"])),
        "mB_over_2Zwm": float(mB_tot / (2.0 * MSTAR * Z_w_use)),
        "gmres_info": int(info_1),
    })
    return out


def verify_mB_direct_2d(pol, Q_val, n_theta=12, tol=1e-6):
    """
    Independent direct 2D (l = 0, 1, 2) finite-Q eigenvalue calculation of lam(Q)
    using exact direct Matsubara kernels FW_even, FW_odd (zero IR!).
    """
    ir = pol["ir"]
    w, k, wk = ir.wF, pol["k"], pol["wk"]
    Sig_rel, mu_eff = pol["Sig_rel"], pol["mu_eff"]
    Nw, Nk = len(w), len(k)
    xs, wxs = np.polynomial.legendre.leggauss(n_theta)
    P_leg = np.array([np.ones_like(xs), xs, 0.5 * (3.0 * xs**2 - 1.0)])

    cs_sr = CubicSpline(k, Sig_rel.real, axis=1, extrapolate=True)
    cs_si = CubicSpline(k, Sig_rel.imag, axis=1, extrapolate=True)
    P_kxw = np.empty((Nw, Nk, n_theta), dtype=np.complex128)
    for ix, x in enumerate(xs):
        kp = np.sqrt(np.maximum(k**2 + k * Q_val * x + 0.25 * Q_val**2, 1e-18))
        km = np.sqrt(np.maximum(k**2 - k * Q_val * x + 0.25 * Q_val**2, 1e-18))
        Sp = cs_sr(kp) + 1j * cs_si(kp)
        Sm = cs_sr(km) + 1j * cs_si(km)
        Gp = 1.0 / (1j * w[:, None] - (kp[None, :] ** 2 / (2.0 * MSTAR) - mu_eff + Sp))
        Gm = 1.0 / (-1j * w[:, None] - (km[None, :] ** 2 / (2.0 * MSTAR) - mu_eff + np.conj(Sm)))
        P_kxw[:, :, ix] = Gp * Gm

    # Build M2 accurately via Gauss-Legendre in angle for small/large r, exact Q_2 otherwise
    u_mat = (k[:, None] ** 2 + k[None, :] ** 2) / (2.0 * k[:, None] * k[None, :])
    I0_mat = pol["M0"] * (4.0 * np.pi**2 * k[:, None]) / (k[None, :] * wk[None, :])
    Q2 = 0.5 * (3.0 * u_mat**2 - 1.0) * I0_mat - 1.5 * u_mat
    sr = np.minimum(k[:, None] / k[None, :], k[None, :] / k[:, None]) < 0.15
    if np.any(sr):
        r = np.minimum(k[:, None], k[None, :])[sr] / np.maximum(k[:, None], k[None, :])[sr]
        xg, wg = np.polynomial.legendre.leggauss(24)
        p2g = 0.5 * (3.0 * xg**2 - 1.0)
        Q2[sr] = np.sum(wg[None, :] * p2g[None, :] * r[:, None] / (1.0 - 2.0 * r[:, None] * xg[None, :] + r[:, None] ** 2), axis=1)
    M2 = (1.0 / (4.0 * np.pi**2)) * (Q2 * (k[None, :] * wk[None, :])) / k[:, None]
    VCs = [pol["VC0"], pol["VC1"], (4.0 * np.pi / EPS_INF) * M2]
    FWs = [pol["FW_even"], pol["FW_odd"], pol["FW_even"]]

    P_mat = np.empty((3, 3, Nw, Nk), dtype=np.complex128)
    for l1 in range(3):
        for l2 in range(3):
            P_mat[l1, l2] = (0.5 * (2 * l1 + 1)) * np.sum(wxs[None, None, :] * (P_leg[l1] * P_leg[l2])[None, None, :] * P_kxw, axis=2)

    def matvec_Q(v):
        v3 = v.reshape(3, Nw, Nk)
        Phi = [v3[0], 1j * v3[1], v3[2]]
        out = np.empty_like(v3)
        for l in range(3):
            Sl = P_mat[l, 0] * Phi[0] + P_mat[l, 1] * Phi[1] + P_mat[l, 2] * Phi[2]
            if l in (0, 2):
                out[l] = -(FWs[l] @ (Sl.real @ VCs[l].T))
            else:
                out[l] = -(FWs[l] @ (Sl.imag @ VCs[l].T))
        return out.ravel()

    op = LinearOperator((3 * Nw * Nk, 3 * Nw * Nk), matvec=matvec_Q, dtype=np.float64)
    v0 = np.zeros((3, Nw, Nk))
    v0[0] = np.where(w < W_LO[-1], 1.0, -0.5)[:, None] / (1.0 + (k / 0.05)[None, :] ** 2)
    vals, _ = eigs(op, k=2, which="LR", v0=v0.ravel(), tol=tol, maxiter=300, ncv=25)
    return float(np.max(vals.real))


def make_fixed_bipolaron_kgrid(nk=340, k_mu_ref_K=1.5):
    """Build a mu_eff-independent radial momentum grid and Coulomb matrices for vacuum bipolaron runs."""
    k_lo = np.sqrt(2.0 * MSTAR * W_LO)
    k_to = np.sqrt(2.0 * MSTAR * W_TO)
    k_mu_ref = np.sqrt(2.0 * MSTAR * (float(k_mu_ref_K) / EH_K))
    k_min = min(k_mu_ref * 1e-2, 1e-4)
    k_max = max(25.0 * k_lo[-1], 4.0)
    scales = [(sc, 4.0, 0.45) for sc in k_lo] + [(k_to[0], 2.0, 0.5), (k_mu_ref, 4.0, 0.45)]
    k, wk = make_radial_grid(scales, k_min=k_min, k_max=k_max, n_pts=nk)
    M0 = build_coulomb_log_matrix(k, k, wk, ell=0)
    M1 = build_coulomb_log_matrix(k, k, wk, ell=1)
    return k, wk, M0, M1


def build_vacuum_polaron_direct(
    T_K,
    mu_eff_K,
    k,
    wk,
    M0,
    M1,
    w,
    W_mats,
    Ke,
    Ko,
    tol=1e-11,
    max_iter=100,
    include_fock=True,
):
    """
    Solve the vacuum (n -> 0) polaron Dyson equation directly in Matsubara frequency
    using exact analytic pole subtraction (G = G_ref + dG) and piecewise-analytic
    Lorentzian panels (Ke, Ko). Free of low-T sparse-IR tau ringing and supports exact T = 0.
    """
    beta = None if T_K == 0.0 else (EH_K / T_K)
    mu_eff = mu_eff_K / EH_K
    eps_k = k**2 / (2.0 * MSTAR)
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    VC1 = (4.0 * np.pi / EPS_INF) * M1
    Nw, Nk = len(w), len(k)
    Sig_rel = np.zeros((Nw, Nk), dtype=np.complex128)
    E_pol = 0.0
    hist_x, hist_f = [], []
    conv = False
    res = 1.0
    n_val = 0.0
    for it in range(1, max_iter + 1):
        xi_ref = eps_k - mu_eff + Sig_rel[0].real
        G_w = 1.0 / (1j * w[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
        G_ref_w = 1.0 / (1j * w[:, None] - xi_ref[None, :])
        dG = G_w - G_ref_w
        if beta is None:
            n_k = np.zeros(Nk)
        else:
            n_k = fermi_dist(xi_ref, beta) + (W_mats @ dG.real)
        n_val = float((1.0 / np.pi**2) * np.sum(k**2 * wk * n_k))
        Sig_x = -(VC0 @ n_k) if (include_fock and beta is not None) else np.zeros(Nk)
        S_ref = sig_dyn_pole_exact(w, xi_ref, beta) @ VC0.T
        Sig_dyn = S_ref - (Ke @ (dG.real @ VC0.T)) - 1j * (Ko @ (dG.imag @ VC0.T))
        Sig_raw = Sig_x[None, :] + Sig_dyn
        E_pol_new = float(Sig_raw[0, 0].real)
        Sig_new = Sig_raw - E_pol_new
        diff = Sig_new - Sig_rel
        res = float(np.max(np.abs(diff)))
        if res < tol and it >= 3:
            Sig_rel = Sig_new
            E_pol = E_pol_new
            conv = True
            break
        xc = np.concatenate([Sig_rel.real.ravel(), Sig_rel.imag.ravel()])
        fc = np.concatenate([diff.real.ravel(), diff.imag.ravel()])
        hist_x.append(xc)
        hist_f.append(fc)
        if len(hist_x) > 8:
            hist_x.pop(0)
            hist_f.pop(0)
        if len(hist_x) >= 2:
            dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(len(hist_f) - 1)])
            dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(len(hist_x) - 1)])
            gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
            gamma = lsolve(gram, dF.T @ hist_f[-1], assume_a="pos")
            xn = hist_x[-1] + 0.5 * hist_f[-1] - (dX + 0.5 * dF) @ gamma
        else:
            xn = xc + 0.5 * fc
        sz = Sig_rel.size
        Sig_rel = (xn[:sz] + 1j * xn[sz:]).reshape(Sig_rel.shape)
        E_pol = E_pol_new

    G_w = 1.0 / (1j * w[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
    Z_w_0 = float(1.0 - Sig_rel[0, 0].imag / w[0])
    k_lo = np.sqrt(2.0 * MSTAR * W_LO)
    m_fit = (k > 0) & (k < 0.25 * k_lo[0])
    Z_k_0 = float(1.0 + np.polyfit(eps_k[m_fit], Sig_rel[0, m_fit].real, 2)[1])
    FW_even = 0.5 * (f3_nu(w[:, None] - w[None, :]) + f3_nu(w[:, None] + w[None, :])) * W_mats[None, :]
    FW_odd = 0.5 * (f3_nu(w[:, None] - w[None, :]) - f3_nu(w[:, None] + w[None, :])) * W_mats[None, :]

    class _FreqAdapter:
        pass

    ir_d = _FreqAdapter()
    ir_d.wF = w
    ir_d.W_mats_F = W_mats
    return {
        "T_K": T_K, "mu_eff_K": mu_eff_K, "mu_eff": mu_eff,
        "ir": ir_d, "k": k, "wk": wk, "eps_k": eps_k, "M0": M0, "M1": M1, "VC0": VC0, "VC1": VC1,
        "FW_even": FW_even, "FW_odd": FW_odd,
        "Sig_rel": Sig_rel, "G_w": G_w, "E_pol": E_pol, "mu_phys": mu_eff + E_pol, "n_val": n_val,
        "Z_w_0": Z_w_0, "Z_k_0": Z_k_0, "mp_ratio": Z_w_0 / Z_k_0,
        "converged": conv, "iters": it, "res": res,
    }


def run_bipolaron_direct_at_T(T_K, nk=340, n_ex=45, h_K=0.02, do_2d=True, Q_t=0.001, n_theta=12, include_fock=True, k_mu_ref_K=1.5):
    """
    Find the two-body bipolaron bound state (lam(Q=0) = 1) on a FIXED momentum grid
    using the pole-subtracted direct-Lorentzian solver, and evaluate E_b, xi_pair,
    and m_B (fixed-Sig_rel, full finite-difference, and optional direct 2D check).
    """
    beta = None if T_K == 0.0 else (EH_K / T_K)
    k, wk, M0, M1 = make_fixed_bipolaron_kgrid(nk=nk, k_mu_ref_K=k_mu_ref_K)
    w, W_mats = make_smooth_w_grid(beta=beta, n_ex=n_ex, w_max=50000.0)
    Ke, Ko = build_lorentz_K(w, beta=beta)

    if T_K > 0.0:
        p0 = build_vacuum_polaron_direct(T_K, 0.0, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=include_fock)
        mu_phys_0 = p0["mu_phys"]
    else:
        me0_ref = -0.05
        p0 = build_vacuum_polaron_direct(0.0, me0_ref, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=False)
        mu_phys_0 = p0["mu_phys"] - (me0_ref / EH_K) / p0["Z_w_0"]

    def f_lam(me_K):
        p = build_vacuum_polaron_direct(T_K, me_K, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=include_fock)
        return solve_vacuum_gap_and_mass(p, compute_mass=False)["lam"] - 1.0

    me_star = float(brentq(f_lam, -3.5, -0.05, xtol=1e-5, maxiter=30))
    ps = build_vacuum_polaron_direct(T_K, me_star, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=include_fock)
    rs = solve_vacuum_gap_and_mass(ps, compute_mass=True)

    pp = build_vacuum_polaron_direct(T_K, me_star + h_K, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=include_fock)
    pm = build_vacuum_polaron_direct(T_K, me_star - h_K, k, wk, M0, M1, w, W_mats, Ke, Ko, include_fock=include_fock)
    lp = solve_vacuum_gap_and_mass(pp, compute_mass=False)["lam"]
    lm = solve_vacuum_gap_and_mass(pm, compute_mass=False)["lam"]
    dme_dmup = (2.0 * h_K / EH_K) / (pp["mu_phys"] - pm["mu_phys"])
    dlam_dmu_phys_fd = (lp - lm) / (pp["mu_phys"] - pm["mu_phys"])
    mB_fd = dlam_dmu_phys_fd / (-4.0 * rs["dlam_Q2_tot"])
    Eb_ex = 2.0 * (mu_phys_0 - ps["mu_phys"]) * EH_K
    Eb_Zw = -2.0 * me_star / ps["Z_w_0"]
    rec = {
        "T_K": float(T_K), "nk": int(nk), "n_ex": int(n_ex), "Nw": int(len(w)), "h_K": float(h_K),
        "include_fock": bool(include_fock), "conv": bool(ps["converged"]),
        "n_at_0_cm3": float(p0["n_val"] / A0_CM**3), "n_at_star_cm3": float(ps["n_val"] / A0_CM**3),
        "mu_eff_star_K": me_star, "Eb_exact_K": float(Eb_ex), "Eb_Zw_K": float(Eb_Zw),
        "xi_pair_nm": float(rs["xi_pair_nm"]), "E_pol_meV": float(ps["E_pol"] * EH_MEV),
        "Z_w": float(ps["Z_w_0"]), "Z_k": float(ps["Z_k_0"]), "mp_ratio": float(ps["mp_ratio"]),
        "dme_dmuphys_fd": float(dme_dmup),
        "dlam_Q2_dir": float(rs["dlam_Q2_dir"]), "dlam_Q2_ind": float(rs["dlam_Q2_ind"]),
        "dlam_Q2_tot": float(rs["dlam_Q2_tot"]),
        "mB_over_2mstar_Zw_pert": float(rs["mB_over_2mstar"]),
        "mB_over_2mstar_fd_pert": float(mB_fd / (2.0 * MSTAR)),
        "mB_over_2mp_Zw_pert": float(rs["mB_over_2mp"]),
        "mB_over_2mp_fd_pert": float(mB_fd / (2.0 * MSTAR * ps["mp_ratio"])),
        "TBEC_over_TF_Zw": float(0.218035 / rs["mB_over_2mstar"]),
        "TBEC_over_TFstar_Zw": float(0.218035 * ps["Z_w_0"] / rs["mB_over_2mstar"]),
        "TBEC_over_TF_fd": float(0.218035 / (mB_fd / (2.0 * MSTAR))),
        "TBEC_over_TFstar_fd": float(0.218035 * ps["Z_w_0"] / (mB_fd / (2.0 * MSTAR))),
        "Q_2d": float("nan"), "dlam_Q2_2d": float("nan"), "ratio_2d_pert": float("nan"),
        "mB_over_2mstar_Zw_2d": float("nan"), "mB_over_2mstar_fd_2d": float("nan"),
    }
    if do_2d:
        l0 = verify_mB_direct_2d(ps, 0.0, n_theta=n_theta, tol=1e-7)
        lQ = verify_mB_direct_2d(ps, Q_t, n_theta=n_theta, tol=1e-7)
        dlam_Q2_2d = (lQ - l0) / (Q_t**2)
        mB_Zw_2d = (ps["Z_w_0"] * rs["dlam_dmu"]) / (-4.0 * dlam_Q2_2d)
        mB_fd_2d = dlam_dmu_phys_fd / (-4.0 * dlam_Q2_2d)
        rec.update({
            "Q_2d": float(Q_t), "dlam_Q2_2d": float(dlam_Q2_2d),
            "ratio_2d_pert": float(dlam_Q2_2d / rs["dlam_Q2_tot"]),
            "mB_over_2mstar_Zw_2d": float(mB_Zw_2d / (2.0 * MSTAR)),
            "mB_over_2mstar_fd_2d": float(mB_fd_2d / (2.0 * MSTAR)),
        })
    return rec, ps, rs


if __name__ == "__main__":
    import time
    t0 = time.time()
    print("=== 1. Vacuum (n=0) SCBA Polaron & Bipolaron Scan (mu_eff = 0) ===")
    for T_K in [1.0, 0.7, 0.5, 0.35, 0.25]:
        pol = build_vacuum_polaron(T_K=T_K, mu_eff_K=0.0, nk=240, lam=1e9, eps_ir=1e-12)
        res = solve_vacuum_gap_and_mass(pol, compute_mass=False)
        print(
            f"  T={T_K:4.2f}K: E_pol={pol['E_pol']*EH_MEV:.2f}meV "
            f"Z_w={pol['Z_w_0']:.4f} (ext {pol['Z_w_extrap']:.4f}) Z_k={pol['Z_k_0']:.4f} "
            f"m_p*/m*={pol['mp_ratio']:.4f} | lam={res['lam']:.5f} xi={res['xi_pair_nm']:.2f}nm"
        )

    print("\n=== 2. Vacuum Two-Body Bound State (E_b = -2 mu_eff* where lam = 1) at T = 0.5 K, 0.25 K ===")
    for T_K in [0.5, 0.25]:
        pol0 = build_vacuum_polaron(T_K=T_K, mu_eff_K=-2.0, nk=240, lam=1e9, eps_ir=1e-12)
        def f_lam(me_K):
            pol_m = build_vacuum_polaron(T_K=T_K, mu_eff_K=me_K, nk=240, lam=1e9, eps_ir=1e-12)
            return solve_vacuum_gap_and_mass(pol_m, compute_mass=False)["lam"] - 1.0
        # Find where lam = 1
        me_grid = [-0.2, -0.5, -1.0, -2.0, -5.0, -10.0, -20.0]
        vals_m = []
        for me_K in me_grid:
            lv = f_lam(me_K)
            vals_m.append(lv)
            print(f"    T={T_K:.2f}K mu_eff={me_K:6.1f}K: lam={lv+1.0:.5f}")
            if lv < 0:
                break
        if len(vals_m) >= 2 and vals_m[0] > 0 > vals_m[-1]:
            me_star = brentq(f_lam, me_grid[-1], me_grid[-2], xtol=1e-3, maxiter=30)
            Eb_K = -2.0 * me_star
            pol_s = build_vacuum_polaron(T_K=T_K, mu_eff_K=me_star, nk=240, lam=1e9, eps_ir=1e-12)
            res_s = solve_vacuum_gap_and_mass(pol_s, compute_mass=True)
            # Direct 2D finite-Q verification!
            Q_t = 0.002
            lam0 = verify_mB_direct_2d(pol_s, 0.0, n_theta=10, tol=1e-6)
            lamQ = verify_mB_direct_2d(pol_s, Q_t, n_theta=10, tol=1e-6)
            dlam_Q2_2d = (lamQ - lam0) / (Q_t**2)
            mB_2d = res_s["dlam_dmu"] / (-4.0 * dlam_Q2_2d)
            print(f"  >>> T={T_K:.2f}K BOUND STATE: mu_eff*={me_star:.4f}K, E_b={Eb_K:.4f}K ({Eb_K*EH_MEV/EH_K:.4f}meV), xi={res_s['xi_pair_nm']:.2f}nm")
            print(f"      Z_w={pol_s['Z_w_0']:.4f}, Z_k={pol_s['Z_k_0']:.4f}, m_p*/m*={pol_s['mp_ratio']:.4f}")
            print(f"      dlam_Q2: dir={res_s['dlam_Q2_dir']:+.4e}, ind={res_s['dlam_Q2_ind']:+.4e}, tot={res_s['dlam_Q2_tot']:+.4e}, 2D_direct={dlam_Q2_2d:+.4e}")
            print(f"      m_B/(2m*)={res_s['mB_over_2mstar']:.4f} (dir={res_s['mB_dir']/(2*MSTAR):.4f}, 2D={mB_2d/(2*MSTAR):.4f})")
            print(f"      m_B/(2mp*)={res_s['mB_over_2mp']:.4f}, m_B/(2Zwm*)={res_s['mB_over_2Zwm']:.4f}")
            print(f"      T_BEC/T_F (bare) = {0.218035 / res_s['mB_over_2mstar']:.4f}, T_BEC/T_F* (Zw) = {0.218035 * pol_s['Z_w_0'] / res_s['mB_over_2mstar']:.4f}")
    print(f"Elapsed: {time.time()-t0:.1f}s")
