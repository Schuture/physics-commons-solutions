"""
Self-consistent finite-Delta Nambu-Gor'kov GV (= n->0 scGW) / GW0 solver and
Ward-identity-consistent conserving superfluid phase stiffness calculator.

Uses exact well-conditioned W_mats_F + analytic F3_even/F3_odd for all
anomalous (Phi) and ell=1 current-vertex (Sigma1_0, Sigma1_3, Sigma1_1)
convolutions (zero IR endpoint ringing!), and exact 1e-12 tauF convolution
for the normal self-energy SigN_w.

Conventions (Hartree a.u.):
  Phase twist Delta(r) = Delta exp(2 i q_s . r)  (grad theta = 2 q_s):
      Omega(q_s) = Omega(0) + (1/2) rho_s (grad theta)^2 = Omega(0) + 2 rho_s q_s^2
      j(q_s) = dOmega/dq_s = 4 rho_s q_s
  Clean Galilean-invariant limit at T = 0:   rho_s = n / (4 m*)
  Dilute Bose gas of pairs (n_B=n/2, m_B):   rho_s = n_B / m_B = n / (2 m_B)
  3D XY cubic lattice (spacing a):           k_B T_c^{XY} = 2.2018 * rho_s * a
"""
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve as lsolve
from scipy.sparse.linalg import LinearOperator, eigs
from solver_core import (
    PolarGWModel,
    compute_partial_fractions,
    make_radial_grid,
    build_coulomb_log_matrix,
    make_smooth_w_grid,
    build_lorentz_K,
    f3_nu,
    fermi_dist,
    fermi_tau_ref,
    MSTAR,
    EPS_INF,
    W_TO,
    W_LO,
    EH_K,
    EH_MEV,
    A0_CM,
    A0_NM,
)


def build_direct_kernels(model):
    """Build exact folded Matsubara convolution kernels FW_even, FW_odd, VC0, VC1."""
    w = model.ir.wF
    FW_even = 0.5 * (f3_nu(w[:, None] - w[None, :], model.w_to, model.w_lo)
                     + f3_nu(w[:, None] + w[None, :], model.w_to, model.w_lo)) * model.ir.W_mats_F[None, :]
    FW_odd = 0.5 * (f3_nu(w[:, None] - w[None, :], model.w_to, model.w_lo)
                    - f3_nu(w[:, None] + w[None, :], model.w_to, model.w_lo)) * model.ir.W_mats_F[None, :]
    if not model.include_phonons:
        FW_even = np.broadcast_to(model.ir.W_mats_F[None, :], (len(w), len(w))).copy()
        FW_odd = np.zeros((len(w), len(w)), dtype=np.float64)
    VC0 = (4.0 * np.pi / model.eps_inf) * model.M_coul_0
    VC1 = (4.0 * np.pi / model.eps_inf) * model.M_coul_1
    return FW_even, FW_odd, VC0, VC1


def solve_linearized_gap_direct(model, ns, tol=1e-6, return_vec=False, use_bare_G=False):
    """
    Exact direct-Matsubara linearized gap solver for GV (or bare G0V), zero IR nullspace!
    """
    FW_even, _, VC0, _ = build_direct_kernels(model)
    if use_bare_G or ns["method"] in ("G0W0", "G0V"):
        G_use = 1.0 / (1j * model.ir.wF[:, None] - (model.eps_k[None, :] - ns["mu0"]))
    else:
        G_use = ns["G_w"]
    absG2 = (G_use * np.conj(G_use)).real
    Nw, Nk = absG2.shape
    op = LinearOperator((Nw * Nk, Nw * Nk), matvec=lambda v: -(FW_even @ ((absG2 * v.reshape(Nw, Nk)) @ VC0.T)).ravel(), dtype=np.float64)
    v0 = (np.where(model.ir.wF < model.w_lo[-1], 1.0, -0.5)[:, None] / (1.0 + (model.k / max(model.kF, 0.05))[None, :] ** 2)).ravel()
    vals, vecs = eigs(op, k=2, which="LR", v0=v0, tol=tol, maxiter=300, ncv=25)
    order = np.argsort(-vals.real)
    lam = float(vals[order[0]].real)
    if return_vec:
        phi = vecs[:, order[0]].real.reshape(Nw, Nk)
        if phi[0, 0] < 0:
            phi = -phi
        return lam, phi
    return lam


def _nambu_G_from_sigma(wF, eps_k, mu_eff, SigN_rel, Phi_w):
    w_tilde = wF[:, None] - SigN_rel.imag
    xi_tilde = eps_k[None, :] - mu_eff + SigN_rel.real
    D = w_tilde**2 + xi_tilde**2 + Phi_w**2
    G_w = (-1j * w_tilde - xi_tilde) / D
    F_w = -Phi_w / D
    return G_w, F_w, w_tilde, xi_tilde, D


def nambu_density(model, G_w, xi_ref, phi_ref):
    """Exact well-conditioned density n_k using analytic BCS ref + W_mats_F."""
    wF = model.ir.wF
    E_ref = np.sqrt(xi_ref**2 + phi_ref**2)
    G_ref_w = (-1j * wF[:, None] - xi_ref[None, :]) / (wF[:, None] ** 2 + E_ref[None, :] ** 2)
    f_E = fermi_dist(E_ref, model.beta)
    ratio_x = np.where(E_ref > 0, xi_ref / E_ref, 0.0)
    n_ref = 0.5 * (1.0 - ratio_x * (1.0 - 2.0 * f_E))
    n_k = n_ref + model.ir.mats_sum_F(G_w - G_ref_w)
    n_val = float((1.0 / np.pi**2) * np.sum(model.k**2 * model.wk * n_k))
    return n_val, n_k


def nambu_G_tauF(model, G_w, xi_ref, phi_ref):
    wF = model.ir.wF
    E_ref = np.sqrt(xi_ref**2 + phi_ref**2)
    G_ref_w = (-1j * wF[:, None] - xi_ref[None, :]) / (wF[:, None] ** 2 + E_ref[None, :] ** 2)
    g_p = fermi_tau_ref(E_ref, model.ir.tauF, model.beta)
    g_m = fermi_tau_ref(-E_ref, model.ir.tauF, model.beta)
    rx = np.where(E_ref > 0, xi_ref / E_ref, 0.0)[None, :]
    G_ref_tF = 0.5 * (1.0 + rx) * g_p + 0.5 * (1.0 - rx) * g_m
    return G_ref_tF + model.ir.wF_to_tauF(G_w - G_ref_w)


def solve_nambu_state(
    model,
    ns_init=None,
    phi_init=None,
    tol=1e-7,
    max_iter=120,
    damping=0.35,
    fix_mu_eff=None,
    update_SigN=True,
    verbose=False,
):
    """
    Solve self-consistent finite-Delta Nambu-Gor'kov GV (= n->0 scGW) equations
    at fixed density model.n (or fixed mu_eff if provided).
    Works in gauge-pinned coordinates SigN_rel = SigN - Re SigN(0, 0), mu_eff = mu - Re SigN(0, 0).
    """
    wF = model.ir.wF
    FW_even, FW_odd, VC0, VC1 = build_direct_kernels(model)
    fac_tF = (4.0 * np.pi / model.eps_inf) * model.dF3_tauF[:, None]

    if ns_init is None:
        ns_init = model.solve_normal_state(method="GV", tol=min(tol, 1e-7), damping=0.5)

    s0_init = float(ns_init["Sigma_w"][0, 0].real)
    SigN_rel = ns_init["Sigma_w"] - s0_init
    mu_eff = float(ns_init["mu"] - s0_init) if fix_mu_eff is None else float(fix_mu_eff)

    if phi_init is None:
        lam_lin, phi_vec = solve_linearized_gap_direct(model, ns_init, tol=1e-5, return_vec=True)
        if lam_lin <= 1.0:
            if verbose:
                print(f"  [nambu] T={model.T_K:.4f} K: lam_lin={lam_lin:.4f} <= 1 (normal state)")
            Phi_w = np.zeros_like(SigN_rel.real)
        else:
            # Seed with physical low-frequency amplitude Phi(0,0) ~ 5 * sqrt(lam_lin-1) * max(T, EF)
            # (normalized to phi_vec[0,0], NOT max|phi_vec|, because Pinf ~ -20 * Phi(0,0)!)
            amp0 = max(np.sqrt(max(lam_lin - 1.0, 1e-3)) * max(model.T, abs(model.EF), 1e-6) * 5.0, 1e-6)
            p0_ref = max(abs(float(phi_vec[0, 0])), 1e-12)
            Phi_w = amp0 * (phi_vec / p0_ref) * np.sign(float(phi_vec[0, 0]) + 1e-30)
    else:
        Phi_w = np.asarray(phi_init, dtype=np.float64).copy()

    def fit_mu_nambu(SigR, Phi, me_guess):
        sig0_k = SigR[0].real
        phi0_k = Phi[0]
        if fix_mu_eff is not None:
            xi_ref = model.eps_k - fix_mu_eff + sig0_k
            G_w, F_w, _, _, _ = _nambu_G_from_sigma(wF, model.eps_k, fix_mu_eff, SigR, Phi)
            n_val, n_k = nambu_density(model, G_w, xi_ref, phi0_k)
            return fix_mu_eff, G_w, F_w, xi_ref, phi0_k, n_k, n_val

        def res(me):
            xi_r = model.eps_k - me + sig0_k
            Gw, _, _, _, _ = _nambu_G_from_sigma(wF, model.eps_k, me, SigR, Phi)
            nv, _ = nambu_density(model, Gw, xi_r, phi0_k)
            return nv - model.n

        step = max(abs(model.EF), model.T, float(np.max(np.abs(Phi[0]))) * 0.5, 1e-6)
        a, b = me_guess - 2.0 * step, me_guess + 2.0 * step
        fa, fb = res(a), res(b)
        for _ in range(80):
            if fa <= 0.0 <= fb:
                break
            if fa > 0.0:
                a -= step
                fa = res(a)
            if fb < 0.0:
                b += step
                fb = res(b)
            step *= 1.6
            if a < -0.5 or b > 0.5:
                break
        me_sol = brentq(res, a, b, xtol=1e-13, rtol=1e-12, maxiter=200) if (fa <= 0.0 <= fb) else me_guess
        xi_ref = model.eps_k - me_sol + sig0_k
        G_w, F_w, _, _, _ = _nambu_G_from_sigma(wF, model.eps_k, me_sol, SigR, Phi)
        n_val, n_k = nambu_density(model, G_w, xi_ref, phi0_k)
        return me_sol, G_w, F_w, xi_ref, phi0_k, n_k, n_val

    # Decoupled nested solver:
    # - Outer loop: Phi_new = FW_even @ (F_w @ VC0.T) with its OWN Anderson acceleration
    #   (zero interference from SigN!).
    # - Inner loop: at fixed Phi_w, converge (SigN_rel, mu_eff) with its OWN SigN-only
    #   Anderson acceleration (handles the stiff w~1e-4 Ha, k->0 mode cleanly in 2-5 iters!).
    def converge_SigN(SigR_init, Phi_fixed, me_init, inner_tol, max_in=40):
        SR = SigR_init
        me = me_init
        hx, hf = [], []
        s0_l = s0_init
        for i_in in range(1, max_in + 1):
            me, Gw, Fw, xr, p0k, nk_, nv = fit_mu_nambu(SR, Phi_fixed, me)
            Sx = -(VC0 @ nk_)
            GtF = nambu_G_tauF(model, Gw, xr, p0k)
            Sn = Sx[None, :] + model.ir.tauF_to_wF(-fac_tF * (GtF @ model.M_coul_0.T))
            s0_l = float(Sn[0, 0].real)
            Snr = Sn - s0_l
            me_n, _, _, _, _, _, _ = fit_mu_nambu(Snr, Phi_fixed, me)
            xc = np.concatenate([(SR - me).real.ravel(), (SR - me).imag.ravel()])
            gc = np.concatenate([(Snr - me_n).real.ravel(), (Snr - me_n).imag.ravel()])
            fc = gc - xc
            rs = float(np.max(np.abs(fc)))
            if rs < inner_tol:
                me, Gw, Fw, xr, p0k, nk_, nv = fit_mu_nambu(Snr, Phi_fixed, me_n)
                Sx = -(VC0 @ nk_)
                return Snr, s0_l, me, Gw, Fw, xr, p0k, nk_, nv, Sx, rs, i_in
            hx.append(xc)
            hf.append(fc)
            if len(hx) > 7:
                hx.pop(0)
                hf.pop(0)
            if len(hx) >= 2:
                dF = np.column_stack([hf[j + 1] - hf[j] for j in range(len(hf) - 1)])
                dX = np.column_stack([hx[j + 1] - hx[j] for j in range(len(hx) - 1)])
                try:
                    gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                    gamma = lsolve(gram, dF.T @ hf[-1], assume_a="pos")
                    xn = hx[-1] + 0.5 * hf[-1] - (dX + 0.5 * dF) @ gamma
                except Exception:
                    xn = xc + 0.05 * fc
            else:
                xn = xc + 0.05 * fc
            sz = SR.size
            Stmp = (xn[:sz] + 1j * xn[sz:]).reshape(SR.shape) + me_n
            SR = Stmp - float(Stmp[0, 0].real)
            me = me_n
        me, Gw, Fw, xr, p0k, nk_, nv = fit_mu_nambu(SR, Phi_fixed, me)
        Sx = -(VC0 @ nk_)
        return SR, s0_l, me, Gw, Fw, xr, p0k, nk_, nv, Sx, rs, max_in

    hist_px, hist_pf = [], []
    m_and_p = 6
    converged = False
    res_norm = 1.0
    s0_abs = s0_init

    for it in range(1, max_iter + 1):
        if update_SigN:
            in_tol = max(tol * 0.5, 1e-8) if it > 1 else max(tol, 1e-7)
            SigN_rel, s0_abs, mu_eff, G_w, F_w, xi_ref, phi0_k, n_k, n_val, Sig_x, res_sig, n_in = converge_SigN(
                SigN_rel, Phi_w, mu_eff, inner_tol=in_tol, max_in=45
            )
        else:
            mu_eff, G_w, F_w, xi_ref, phi0_k, n_k, n_val = fit_mu_nambu(SigN_rel, Phi_w, mu_eff)
            Sig_x = -(VC0 @ n_k)
            res_sig, n_in = 0.0, 0
        # Anomalous self-energy (exact direct FW_even, zero IR error!)
        # Do NOT flip sign of Phi_new: flipping converts the repulsive lam=-1 mode into a fake fixed point!
        Phi_new = FW_even @ (F_w @ VC0.T)
        if np.max(np.abs(Phi_new)) < 1e-16:
            Phi_new = np.zeros_like(Phi_new)

        res_phi = float(np.max(np.abs(Phi_new - Phi_w)))
        res_norm = max(res_sig, res_phi)
        pmax = max(float(np.max(np.abs(Phi_new))), 1e-12)
        rel_phi = res_phi / pmax
        if verbose and (it <= 8 or it % 5 == 0):
            print(f"    it={it:3d} (in={n_in:2d}): res_sig={res_sig:.2e} res_phi={res_phi:.2e} (rel={rel_phi:.2e}) Phi0={Phi_new[0,0]*EH_K:.4f}K Pinf={Phi_new[-1,0]*EH_K:.4f}K me={mu_eff*EH_K:+.4f}K")
        if res_sig < max(tol, 1e-7) and rel_phi < max(tol, 1e-6) and it >= 3:
            Phi_w = Phi_new
            if update_SigN:
                SigN_rel, s0_abs, mu_eff, G_w, F_w, xi_ref, phi0_k, n_k, n_val, Sig_x, res_sig, _ = converge_SigN(
                    SigN_rel, Phi_w, mu_eff, inner_tol=min(tol, 1e-8), max_in=45
                )
            else:
                mu_eff, G_w, F_w, xi_ref, phi0_k, n_k, n_val = fit_mu_nambu(SigN_rel, Phi_w, mu_eff)
                Sig_x = -(VC0 @ n_k)
            converged = True
            break

        # Use pure damping until close (prevents Anderson jumping onto the trivial Phi=0 fixed point!);
        # then enable safeguarded Anderson on Phi alone for rapid 1e-7 convergence!
        if rel_phi < 0.08 and pmax > 1e-10:
            xc = Phi_w.ravel()
            fc = (Phi_new - Phi_w).ravel()
            hist_px.append(xc)
            hist_pf.append(fc)
            if len(hist_px) > m_and_p + 1:
                hist_px.pop(0)
                hist_pf.pop(0)
            if len(hist_px) >= 2:
                dF = np.column_stack([hist_pf[j + 1] - hist_pf[j] for j in range(len(hist_pf) - 1)])
                dX = np.column_stack([hist_px[j + 1] - hist_px[j] for j in range(len(hist_px) - 1)])
                try:
                    gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                    gamma = lsolve(gram, dF.T @ hist_pf[-1], assume_a="pos")
                    xn = hist_px[-1] + damping * hist_pf[-1] - (dX + damping * dF) @ gamma
                    Phi_tmp = xn.reshape(Phi_w.shape)
                    p0_n = float(Phi_new[0, 0])
                    p0_t = float(Phi_tmp[0, 0])
                    if (
                        np.max(np.abs(Phi_tmp)) < 0.5 * pmax
                        or np.max(np.abs(Phi_tmp)) > 2.0 * pmax
                        or (p0_n > 0 and not (0.4 * p0_n < p0_t < 2.2 * p0_n))
                    ):
                        raise ValueError("Anderson overshoot/collapse on Phi")
                    Phi_w = Phi_tmp
                except Exception:
                    Phi_w = (1.0 - damping) * Phi_w + damping * Phi_new
                    hist_px.clear()
                    hist_pf.clear()
            else:
                Phi_w = (1.0 - damping) * Phi_w + damping * Phi_new
        else:
            Phi_w = (1.0 - damping) * Phi_w + damping * Phi_new
            hist_px.clear()
            hist_pf.clear()

    w_tilde = wF[:, None] - SigN_rel.imag
    Z_w = w_tilde / wF[:, None]
    xi_tilde = model.eps_k[None, :] - mu_eff + SigN_rel.real
    Delta_w = Phi_w / Z_w
    E0_k = np.sqrt(xi_tilde[0] ** 2 + Phi_w[0] ** 2) / Z_w[0]
    gap_min = float(np.min(E0_k))
    k_gap_min = float(model.k[np.argmin(E0_k)])

    # Condensate pair wavefunction and RMS coherence length xi_pair
    dpsi_dk = np.gradient(model.ir.mats_sum_F(-F_w), model.k, edge_order=2)
    psi_k = model.ir.mats_sum_F(-F_w)
    pnorm = float(np.sum(model.k**2 * model.wk * psi_k**2))
    xi_pair_nm = float(np.sqrt(np.sum(model.k**2 * model.wk * dpsi_dk**2) / pnorm) * A0_NM) if pnorm > 1e-30 else float("inf")

    # Find node frequency of Phi_w(k=0, w)
    phi0_w = Phi_w[:, 0]
    sign_ch = np.where(phi0_w[:-1] * phi0_w[1:] < 0)[0]
    w_node_meV = float(wF[sign_ch[0]] * EH_MEV) if len(sign_ch) > 0 else float("nan")

    # Independent tauF self-consistency check for Phi_w (catches any sign or cusp error!)
    E_ref0 = np.sqrt(xi_tilde[0] ** 2 + Phi_w[0] ** 2)
    F_ref_w = -Phi_w[0][None, :] / (wF[:, None] ** 2 + E_ref0[None, :] ** 2)
    # 1/(iw-E) - 1/(iw+E) = -2E/(w^2+E^2), so -Phi/(w^2+E^2) = +Phi/(2E) * (1/(iw-E) - 1/(iw+E))!
    g_p0 = fermi_tau_ref(E_ref0, model.ir.tauF, model.beta)
    g_m0 = fermi_tau_ref(-E_ref0, model.ir.tauF, model.beta)
    F_ref_tF = np.where(E_ref0 > 0, +Phi_w[0] / (2.0 * E_ref0), 0.0)[None, :] * (g_p0 - g_m0)
    F_tF = F_ref_tF + model.ir.wF_to_tauF(F_w - F_ref_w)
    F_sum_ref = np.where(E_ref0 > 0, -Phi_w[0] / (2.0 * E_ref0) * np.tanh(np.clip(0.5 * model.beta * E_ref0, 0.0, 350.0)), 0.0)
    Phi_x = (F_sum_ref + model.ir.mats_sum_F(F_w - F_ref_w)) @ VC0.T
    Phi_tauF = Phi_x[None, :] + model.ir.tauF_to_wF(+fac_tF * (F_tF @ model.M_coul_0.T))
    phi_scale = max(float(np.max(np.abs(Phi_w))), 1e-30)
    phi_tauF_rel_err = float(np.max(np.abs(Phi_tauF - Phi_w)) / phi_scale) if np.max(np.abs(Phi_w)) > 1e-14 else 0.0

    # Renormalized quasiparticle mass Z_k and m_p*/m* from Sig_dyn = SigN_rel - (Sig_x - Sig_x[0])
    # Exclude k < 2.5*kF where Hartree-Fock exchange has a step/kink so we measure the smooth polaronic mass!
    k_lo0 = np.sqrt(2.0 * model.mstar * model.w_lo[0])
    m_fit = (model.k > max(2.5 * model.kF, 1e-4)) & (model.k < 0.25 * k_lo0)
    if np.sum(m_fit) < 4:
        m_fit = (model.k > 0) & (model.k < 0.5 * k_lo0)
    if np.sum(m_fit) < 4:
        m_fit = np.arange(len(model.k)) < min(12, len(model.k))
    Sig_dyn_0 = SigN_rel[0].real - (Sig_x - Sig_x[0])
    Z_k = float(1.0 + np.polyfit(model.eps_k[m_fit], Sig_dyn_0[m_fit], 2)[1])
    Z_k_tot = float(1.0 + np.polyfit(model.eps_k[m_fit], SigN_rel[0, m_fit].real, 2)[1])
    Z_0 = float(Z_w[0, 0])
    Z_kF = float(np.interp(model.kF, model.k, Z_w[0])) if model.kF > 0 else Z_0

    return {
        "method": "GV", "SigN_rel": SigN_rel, "SigN_w": SigN_rel + s0_abs, "s0_abs": s0_abs,
        "Sig_x": Sig_x, "Phi_w": Phi_w, "Z_w": Z_w, "Delta_w": Delta_w,
        "xi_tilde": xi_tilde, "G_w": G_w, "F_w": F_w, "n_k": n_k, "n_val": n_val,
        "mu_eff": mu_eff, "mu": mu_eff + s0_abs,
        "mu_kF": float(mu_eff - np.interp(model.kF, model.k, SigN_rel[0].real)) if model.kF > 0 else mu_eff,
        "gap_min": gap_min, "k_gap_min": k_gap_min, "xi_pair_nm": xi_pair_nm,
        "w_node_meV": w_node_meV,
        "Z_0": Z_0, "Z_kF": Z_kF, "Z_k": Z_k, "Z_k_tot": Z_k_tot, "mp_ratio": Z_0 / Z_k,
        "Delta_0": float(Delta_w[0, 0]),
        "Delta_kF": float(np.interp(model.kF, model.k, Delta_w[0])) if model.kF > 0 else float(Delta_w[0, 0]),
        "Phi_0": float(Phi_w[0, 0]),
        "Phi_inf": float(Phi_w[-1, 0]),
        "phi_tauF_rel_err": phi_tauF_rel_err,
        "converged": converged, "iters": it, "res": res_norm,
        "FW_even": FW_even, "FW_odd": FW_odd, "VC0": VC0, "VC1": VC1,
    }


def _apply_nambu_vertex_prod(G_w, F_w, V0, V3, V1):
    """G_hat * (V0 tau_0 + V3 tau_3 + V1 tau_1) * G_hat via exact Pauli algebra."""
    a, b, c = G_w.real, G_w.imag, F_w
    a2, b2, c2 = a * a, b * b, c * c
    iab2 = 2j * a * b
    ibc2 = 2j * b * c
    ac2 = 2.0 * a * c
    M0 = ((a2 - b2 + c2) * V0 + iab2 * V3 + ibc2 * V1).real
    M3 = 1j * (iab2 * V0 + (a2 - b2 - c2) * V3 + ac2 * V1).imag
    M1 = 1j * (ibc2 * V0 + ac2 * V3 + (c2 - a2 - b2) * V1).imag
    return M0, M3, M1


def _rho_from_G1_0(model, G1_0, sc):
    """
    rho_s = (1/4) [n/m* + (1/(3 pi^2 m*)) int dk k^3 (1/beta) sum_m G1_0(k, iw_m)].
    Subtracts the analytic bare-BCS reference G1_0_ref = (k/m*) (E_ref^2 - w^2)/(w^2 + E_ref^2)^2
    whose exact sum is (k/m*) * f'(E_ref), eliminating high-k/high-w quadrature error!
    """
    w = model.ir.wF
    xi_r = sc["xi_tilde"][0]
    phi_r = sc["Phi_w"][0]
    E_r = np.sqrt(xi_r**2 + phi_r**2)
    v_b = model.k / model.mstar
    G1_ref = v_b[None, :] * (E_r[None, :] ** 2 - w[:, None] ** 2) / ((w[:, None] ** 2 + E_r[None, :] ** 2) ** 2)
    xe = np.clip(0.5 * model.beta * E_r, 0.0, 350.0)
    sum_ref = v_b * (-0.25 * model.beta / (np.cosh(xe) ** 2))
    sum_G1_0 = sum_ref + model.ir.mats_sum_F(G1_0 - G1_ref)
    para = float((1.0 / (3.0 * np.pi**2 * model.mstar)) * np.sum(model.k**3 * model.wk * sum_G1_0))
    dia = model.n / model.mstar
    return 0.25 * (dia + para), 0.25 * dia, 0.25 * para


def _G1_0_tauF(model, G1_0, sc):
    """High-accuracy tauF transform of G1_0 using analytic bare-BCS ref subtraction."""
    w = model.ir.wF
    xi_r = sc["xi_tilde"][0]
    phi_r = sc["Phi_w"][0]
    E_r = np.sqrt(xi_r**2 + phi_r**2)
    v_b = model.k / model.mstar
    G1_ref = v_b[None, :] * (E_r[None, :] ** 2 - w[:, None] ** 2) / ((w[:, None] ** 2 + E_r[None, :] ** 2) ** 2)
    # Exact FT of (E^2 - w^2)/(w^2 + E^2)^2 = d/dE (E/(w^2 + E^2)):
    # Since F[E/(w^2+E^2)](tau) = -0.5*(G0(E, tau) - G0(-E, tau)),
    # d/dE [G0(E, tau)] = (beta*f(E) - tau)*G0(E, tau)
    fE = fermi_dist(E_r, model.beta)[None, :]
    g_p = fermi_tau_ref(E_r, model.ir.tauF, model.beta)
    g_m = fermi_tau_ref(-E_r, model.ir.tauF, model.beta)
    t = model.ir.tauF[:, None]
    dg_p = (model.beta * fE - t) * g_p
    dg_m = -(model.beta * (1.0 - fE) - t) * g_m
    G1_ref_tF = v_b[None, :] * (+0.5 * (dg_p - dg_m))
    return G1_ref_tF + model.ir.wF_to_tauF(G1_0 - G1_ref)


def compute_phase_stiffness(model, sc, tol=1e-8, max_iter=150, damping=0.5):
    """
    Compute mean-field superfluid phase stiffness rho_s (Hartree a.u.,
    f = (1/2) rho_s (grad theta)^2) using exact tauF convolutions for all
    ell=1 current vertices (zero w'=w cusp error at high k!) and exact
    analytic BCS-ref subtraction for rho_s.
    """
    G_w, F_w = sc["G_w"], sc["F_w"]
    _, _, _, VC1 = sc["FW_even"], sc["FW_odd"], sc["VC0"], sc["VC1"]
    fac_tF = (4.0 * np.pi / model.eps_inf) * model.dF3_tauF[:, None]
    k = model.k
    v_bare = k / model.mstar

    # 1. Bare BCS reference (Yosida function normalized to n_bcs of xi_b!)
    xi_b = model.eps_k - max(sc["mu_eff"], 0.0)
    E_b = np.sqrt(xi_b**2 + sc["gap_min"] ** 2)
    xb = np.clip(0.5 * model.beta * E_b, 0.0, 350.0)
    fprime_b = -0.25 * model.beta / (np.cosh(xb) ** 2)
    n_b_k = 0.5 * (1.0 - np.where(E_b > 0, xi_b / E_b, 0.0) * np.tanh(xb))
    n_b = float((1.0 / np.pi**2) * np.sum(k**2 * model.wk * n_b_k))
    Y_bcs = -(1.0 / (3.0 * np.pi**2 * model.mstar * max(n_b / model.mstar, 1e-30))) * np.sum(
        k**3 * model.wk * (k / model.mstar) * fprime_b
    )
    rho_bare_bcs = 0.25 * (model.n / model.mstar) * np.clip(1.0 - float(Y_bcs), 0.0, 1.0)

    # 2. Bubble (no vertex correction)
    V0_bare = np.broadcast_to(v_bare[None, :], G_w.shape)
    zc = np.zeros_like(G_w)
    G1_0_b, _, _ = _apply_nambu_vertex_prod(G_w, F_w, V0_bare, zc, zc)
    rho_bubble, rho_dia, para_bub = _rho_from_G1_0(model, G1_0_b, sc)

    # Precompute sum_ref for static S1_0_x
    w = model.ir.wF
    xi_r, phi_r = sc["xi_tilde"][0], sc["Phi_w"][0]
    E_r = np.sqrt(xi_r**2 + phi_r**2)
    G1_ref = v_bare[None, :] * (E_r[None, :] ** 2 - w[:, None] ** 2) / ((w[:, None] ** 2 + E_r[None, :] ** 2) ** 2)
    xe = np.clip(0.5 * model.beta * E_r, 0.0, 350.0)
    sum_ref = v_bare * (-0.25 * model.beta / (np.cosh(xe) ** 2))

    def solve_ladder(use_3=True, use_1=True):
        """
        Exact linear GMRES solve of the Bethe-Salpeter vertex equation
        (I - K) S1 = K[v_bare], eliminating Anderson divergence at large gap!
        """
        from scipy.sparse.linalg import gmres

        def apply_K(S0_in, S3_in, S1_in):
            G1_0, G1_3, G1_1 = _apply_nambu_vertex_prod(G_w, F_w, S0_in, S3_in, S1_in)
            sum_G1_0 = sum_ref + model.ir.mats_sum_F(G1_0 - G1_ref) if (S0_in is V0_bare) else model.ir.mats_sum_F(G1_0)
            S0_out = -(sum_G1_0 @ VC1.T)[None, :]
            if S0_in is V0_bare:
                G1_0_tF = _G1_0_tauF(model, G1_0, sc)
            else:
                G1_0_tF = model.ir.wF_to_tauF(G1_0)
            S0_out = S0_out + model.ir.tauF_to_wF(-fac_tF * (G1_0_tF @ model.M_coul_1.T)).real
            if use_3:
                G1_3_tF = model.ir.wF_to_tauF(G1_3)
                S3_out = model.ir.tauF_to_wF(-fac_tF * (G1_3_tF @ model.M_coul_1.T)).imag
            else:
                S3_out = np.zeros_like(G_w.real)
            if use_1:
                G1_1_tF = model.ir.wF_to_tauF(G1_1)
                S1_out = model.ir.tauF_to_wF(+fac_tF * (G1_1_tF @ model.M_coul_1.T)).imag
            else:
                S1_out = np.zeros_like(G_w.real)
            return S0_out, S3_out, S1_out

        zr = np.zeros_like(G_w.real)
        zc_l = np.zeros_like(G_w)
        b0, b3, b1 = apply_K(V0_bare, zc_l, zc_l)
        sz = G_w.size
        ncomp = 1 + int(use_3) + int(use_1)
        b_vec = np.concatenate([b0.ravel()] + ([b3.ravel()] if use_3 else []) + ([b1.ravel()] if use_1 else []))
        b_norm = max(float(np.linalg.norm(b_vec)), 1e-30)

        it_count = [0]
        def matvec(v):
            it_count[0] += 1
            S0_i = v[:sz].reshape(G_w.shape)
            off = sz
            S3_i = 1j * v[off:off + sz].reshape(G_w.shape) if use_3 else zc_l
            if use_3:
                off += sz
            S1_i = 1j * v[off:off + sz].reshape(G_w.shape) if use_1 else zc_l
            K0, K3, K1 = apply_K(S0_i, S3_i, S1_i)
            parts = [(S0_i - K0).ravel()]
            if use_3:
                parts.append((S3_i.imag - K3).ravel())
            if use_1:
                parts.append((S1_i.imag - K1).ravel())
            return np.concatenate(parts)

        op = LinearOperator((ncomp * sz, ncomp * sz), matvec=matvec, dtype=np.float64)
        sol, info = gmres(op, b_vec, rtol=tol, atol=0.0, restart=30, maxiter=max(10, max_iter // 10))
        res_v = float(np.linalg.norm(b_vec - op.matvec(sol)) / b_norm)
        S1_0 = sol[:sz].reshape(G_w.shape)
        off = sz
        S1_3 = 1j * sol[off:off + sz].reshape(G_w.shape) if use_3 else zc_l
        if use_3:
            off += sz
        S1_1 = 1j * sol[off:off + sz].reshape(G_w.shape) if use_1 else zc_l
        G1_0, _, _ = _apply_nambu_vertex_prod(G_w, F_w, V0_bare + S1_0, S1_3, S1_1)
        rho, _, para = _rho_from_G1_0(model, G1_0, sc)
        return rho, para, (info == 0), int(it_count[0]), res_v, (S1_0, S1_3, S1_1)

    rho_v0, _, conv_v0, it_v0, _, _ = solve_ladder(use_3=False, use_1=False)
    rho_v03, _, conv_v03, it_v03, _, _ = solve_ladder(use_3=True, use_1=False)
    rho_lad, _, conv_lad, it_lad, res_lad, S1_lad = solve_ladder(use_3=True, use_1=True)

    ratio_v = (v_bare[None, :] + S1_lad[0]) / v_bare[None, :]
    return {
        "rho_dia": float(rho_dia),
        "rho_bare_bcs": float(rho_bare_bcs),
        "rho_bubble": float(rho_bubble),
        "rho_v0": float(rho_v0),
        "rho_v03": float(rho_v03),
        "rho_ladder": float(rho_lad),
        "rho_bub_ratio": float(rho_bubble / rho_dia) if rho_dia > 0 else 0.0,
        "rho_v0_ratio": float(rho_v0 / rho_dia) if rho_dia > 0 else 0.0,
        "rho_v03_ratio": float(rho_v03 / rho_dia) if rho_dia > 0 else 0.0,
        "rho_lad_ratio": float(rho_lad / rho_dia) if rho_dia > 0 else 0.0,
        "conv_ladder": bool(conv_lad),
        "iters_ladder": int(it_lad),
        "res_ladder": float(res_lad),
        "v_ratio_0": float(ratio_v[0, 0]),
        "v_ratio_kF": float(np.interp(model.kF, k, ratio_v[0])) if model.kF > 0 else float(ratio_v[0, 0]),
    }


def compute_normal_ward_check(model, ns):
    """Exact normal-state Ward identity check: rho_ladder(Phi=0) MUST equal 0!"""
    FW_even, FW_odd, VC0, VC1 = build_direct_kernels(model)
    s0 = float(ns["Sigma_w"][0, 0].real)
    SigN_rel = ns["Sigma_w"] - s0
    mu_eff = float(ns["mu"] - s0)
    sc_fake = {
        "G_w": ns["G_w"],
        "F_w": np.zeros_like(ns["G_w"].real),
        "xi_tilde": model.eps_k[None, :] - mu_eff + SigN_rel.real,
        "Phi_w": np.zeros_like(ns["G_w"].real),
        "mu_eff": mu_eff,
        "gap_min": 0.0,
        "FW_even": FW_even, "FW_odd": FW_odd, "VC0": VC0, "VC1": VC1,
    }
    return compute_phase_stiffness(model, sc_fake, tol=1e-9, max_iter=200, damping=0.5)


def sig_dyn_bcs_ref_exact(w, xi_r, phi_r, beta, w_to=W_TO, w_lo=W_LO):
    """Exact analytic -(1/beta) sum_{m'} dF3(w - w_{m'}) * G_ref(iw_{m'}) for BCS G_ref."""
    C = compute_partial_fractions(w_to, w_lo)
    E_r = np.sqrt(xi_r**2 + phi_r**2)
    rx = np.where(E_r > 0, xi_r / E_r, 0.0)
    u2 = 0.5 * (1.0 + rx)
    v2 = 0.5 * (1.0 - rx)
    fE = fermi_dist(E_r, beta)
    out = np.zeros((len(w), len(xi_r)), dtype=np.complex128)
    for cj, wL in zip(C, w_lo):
        nB = 0.0 if beta * wL > 700 else 1.0 / np.expm1(beta * wL)
        t1p = (1.0 + nB - fE)[None, :] / (1j * w[:, None] - (E_r[None, :] + wL))
        t2p = (nB + fE)[None, :] / (1j * w[:, None] - (E_r[None, :] - wL))
        t1m = (nB + fE)[None, :] / (1j * w[:, None] - (-E_r[None, :] + wL))
        t2m = (1.0 + nB - fE)[None, :] / (1j * w[:, None] - (-E_r[None, :] - wL))
        out += 0.5 * cj * wL * (u2[None, :] * (t1p + t2p) + v2[None, :] * (t1m + t2m))
    return out


def sig_dyn_G1ref_exact_03(w, xi_r, E_r, beta, w_to=W_TO, w_lo=W_LO):
    """Exact analytic L[G1_0_unit_ref] (real-even) and L[G1_3_unit_ref].imag (odd)."""
    C = compute_partial_fractions(w_to, w_lo)
    fE = fermi_dist(E_r, beta)
    xe = np.clip(0.5 * beta * E_r, 0.0, 350.0)
    fpE = -0.25 * beta / (np.cosh(xe) ** 2)
    rx = np.where(E_r > 0, xi_r / E_r, 0.0)
    out0 = np.zeros((len(w), len(E_r)), dtype=np.complex128)
    out3 = np.zeros((len(w), len(E_r)), dtype=np.complex128)
    for cj, wL in zip(C, w_lo):
        nB = 0.0 if beta * wL > 700 else 1.0 / np.expm1(beta * wL)
        d1p = 1j * w[:, None] - (E_r[None, :] + wL)
        d2p = 1j * w[:, None] - (E_r[None, :] - wL)
        dhp = (-fpE[None, :] / d1p + (1.0 + nB - fE)[None, :] / (d1p * d1p)
               + fpE[None, :] / d2p + (nB + fE)[None, :] / (d2p * d2p))
        d1m = 1j * w[:, None] - (-E_r[None, :] + wL)
        d2m = 1j * w[:, None] - (-E_r[None, :] - wL)
        dhm = (-fpE[None, :] / d1m + (nB + fE)[None, :] / (d1m * d1m)
               + fpE[None, :] / d2m + (1.0 + nB - fE)[None, :] / (d2m * d2m))
        out0 += 0.25 * cj * wL * (dhp + dhm)
        out3 += 0.25 * cj * wL * rx[None, :] * (dhp - dhm)
    return out0.real, out3.imag


def solve_nambu_stiffness_direct(
    n_cm3,
    T_K,
    nk=240,
    n_ex=75,
    w_max=50000.0,
    update_SigN=False,
    phi_init=None,
    w_prev=None,
    k_prev=None,
    tol=1e-7,
    compute_v03=False,
):
    """
    Pole-subtracted direct-Lorentzian Nambu-Gor'kov and Ward-consistent phase-stiffness
    solver. Extends cleanly to T = 0.15 K (both frozen-SigN and full self-consistent
    Nambu-Gor'kov) without sparse-IR low-T tau ringing.
    """
    from scipy.sparse.linalg import gmres

    n = float(n_cm3) * (A0_CM**3)
    T = float(T_K) / EH_K
    beta = 1.0 / T
    kF = (3.0 * np.pi**2 * n) ** (1.0 / 3.0)
    EF = kF**2 / (2.0 * MSTAR)
    k_lo = np.sqrt(2.0 * MSTAR * W_LO)
    k_to = np.sqrt(2.0 * MSTAR * W_TO)
    k_T = np.sqrt(2.0 * MSTAR * T)
    k_ref_max = max(kF, k_lo[-1], k_T, 0.05)
    k_min = min(kF * 1e-2, k_T * 1e-2, 1e-4)
    k_max = max(k_ref_max * 40.0, 20.0 * k_lo[-1], 6.0 * kF)
    k_scales = [(sc, 3.0, 0.45) for sc in k_lo] + [
        (k_to[0], 2.0, 0.5), (k_T, 2.0, 0.6), (kF, 5.0, 0.35), (2.0 * kF, 2.0, 0.4)
    ]
    k, wk = make_radial_grid(k_scales, k_min=k_min, k_max=k_max, n_pts=nk)
    eps_k = k**2 / (2.0 * MSTAR)
    M0 = build_coulomb_log_matrix(k, k, wk, ell=0)
    M1 = build_coulomb_log_matrix(k, k, wk, ell=1)
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    VC1 = (4.0 * np.pi / EPS_INF) * M1

    w, W_mats = make_smooth_w_grid(beta, n_ex=n_ex, w_max=w_max)
    Ke, Ko = build_lorentz_K(w, beta)
    FW_even = 0.5 * (f3_nu(w[:, None] - w[None, :]) + f3_nu(w[:, None] + w[None, :])) * W_mats[None, :]
    Nw, Nk = len(w), len(k)

    def nambu_n(G_w, xi_ref, phi_ref):
        E_ref = np.sqrt(xi_ref**2 + phi_ref**2)
        G_ref = (-1j * w[:, None] - xi_ref[None, :]) / (w[:, None]**2 + E_ref[None, :]**2)
        fE = fermi_dist(E_ref, beta)
        rx = np.where(E_ref > 0, xi_ref / E_ref, 0.0)
        n_ref = 0.5 * (1.0 - rx * (1.0 - 2.0 * fE))
        n_k = n_ref + (W_mats @ (G_w.real - G_ref.real))
        return float((1.0 / np.pi**2) * np.sum(k**2 * wk * n_k)), n_k

    def fit_mu(SigR, Phi, me_g):
        sig0 = SigR[0].real
        phi0 = Phi[0]
        def res(me):
            xr = eps_k - me + sig0
            Gw, _, _, _, _ = _nambu_G_from_sigma(w, eps_k, me, SigR, Phi)
            return nambu_n(Gw, xr, phi0)[0] - n
        step = max(abs(EF), T, float(np.max(np.abs(phi0))) * 0.5, 1e-6)
        a, b = me_g - 2.0 * step, me_g + 2.0 * step
        fa, fb = res(a), res(b)
        for _ in range(60):
            if fa <= 0.0 <= fb:
                break
            if fa > 0.0:
                a -= step
                fa = res(a)
            if fb < 0.0:
                b += step
                fb = res(b)
            step *= 1.6
        me = float(brentq(res, a, b, xtol=1e-13, rtol=1e-12, maxiter=200))
        xr = eps_k - me + sig0
        Gw, Fw, _, _, _ = _nambu_G_from_sigma(w, eps_k, me, SigR, Phi)
        nv, nk_ = nambu_n(Gw, xr, phi0)
        return me, Gw, Fw, xr, phi0, nk_, nv

    def sig_dyn_from_G(Gw, xr, p0k):
        E_ref = np.sqrt(xr**2 + p0k**2)
        G_ref = (-1j * w[:, None] - xr[None, :]) / (w[:, None]**2 + E_ref[None, :]**2)
        dG = Gw - G_ref
        S_ref = sig_dyn_bcs_ref_exact(w, xr, p0k, beta) @ VC0.T
        S_d = -(Ke @ (dG.real @ VC0.T)) - 1j * (Ko @ (dG.imag @ VC0.T))
        return S_ref + S_d

    def converge_SigN(SigR_in, Phi_fix, me_in, in_tol=1e-9, max_in=45):
        SR = SigR_in.copy()
        me = me_in
        hx, hf = [], []
        rs = 1.0
        s0 = 0.0
        for it in range(1, max_in + 1):
            me, Gw, Fw, xr, p0k, nk_, nv = fit_mu(SR, Phi_fix, me)
            Sx = -(VC0 @ nk_)
            Sn = Sx[None, :] + sig_dyn_from_G(Gw, xr, p0k)
            s0 = float(Sn[0, 0].real)
            Snr = Sn - s0
            me_n, _, _, _, _, _, _ = fit_mu(Snr, Phi_fix, me)
            xc = np.concatenate([(SR - me).real.ravel(), (SR - me).imag.ravel()])
            gc = np.concatenate([(Snr - me_n).real.ravel(), (Snr - me_n).imag.ravel()])
            fc = gc - xc
            rs = float(np.max(np.abs(fc)))
            if rs < in_tol and it >= 3:
                me, Gw, Fw, xr, p0k, nk_, nv = fit_mu(Snr, Phi_fix, me_n)
                return Snr, s0, me, Gw, Fw, nk_, rs, it
            hx.append(xc)
            hf.append(fc)
            if len(hx) > 7:
                hx.pop(0)
                hf.pop(0)
            if len(hx) >= 2:
                dF = np.column_stack([hf[j + 1] - hf[j] for j in range(len(hf) - 1)])
                dX = np.column_stack([hx[j + 1] - hx[j] for j in range(len(hx) - 1)])
                gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                gamma = lsolve(gram, dF.T @ hf[-1], assume_a="pos")
                xn = hx[-1] + 0.5 * hf[-1] - (dX + 0.5 * dF) @ gamma
            else:
                xn = xc + 0.5 * fc
            sz = SR.size
            Stmp = (xn[:sz] + 1j * xn[sz:]).reshape(SR.shape) + me_n
            SR = Stmp - float(Stmp[0, 0].real)
            me = me_n
        me, Gw, Fw, xr, p0k, nk_, nv = fit_mu(SR, Phi_fix, me)
        return SR, s0, me, Gw, Fw, nk_, rs, max_in

    SigN_rel, s0_abs, mu_eff, G_w, F_w, n_k, res_ns, it_ns = converge_SigN(
        np.zeros((Nw, Nk), dtype=np.complex128), np.zeros((Nw, Nk)), EF, in_tol=1e-9
    )
    Z_kF = float(1.0 - np.interp(kF, k, SigN_rel[0].imag) / w[0])

    if isinstance(phi_init, str) and phi_init == "NORMAL":
        Phi_w = np.zeros((Nw, Nk))
        sc_conv = True
    else:
        if phi_init is None:
            Phi_w = (2.0 / EH_K) * np.where(w < 0.5 * W_LO[0], 1.0, -15.0)[:, None] / (1.0 + (k / 0.05)[None, :]**2)
        else:
            Phi_tmp_w = np.empty((Nw, phi_init.shape[1]))
            lwp, lwn = np.log(w_prev), np.log(w)
            for j in range(phi_init.shape[1]):
                Phi_tmp_w[:, j] = np.interp(lwn, lwp, phi_init[:, j])
            if k_prev is not None and (len(k_prev) != Nk or np.max(np.abs(k_prev - k)) > 1e-12):
                Phi_w = np.empty((Nw, Nk))
                lkp, lkn = np.log(k_prev), np.log(k)
                for i in range(Nw):
                    Phi_w[i] = np.interp(lkn, lkp, Phi_tmp_w[i])
            else:
                Phi_w = Phi_tmp_w
        hx, hf = [], []
        sc_conv = False
        for it in range(1, 150):
            if update_SigN:
                SigN_rel, s0_abs, mu_eff, G_w, F_w, n_k, res_sig, _ = converge_SigN(SigN_rel, Phi_w, mu_eff, in_tol=1e-8)
            else:
                mu_eff, G_w, F_w, _, _, n_k, _ = fit_mu(SigN_rel, Phi_w, mu_eff)
                res_sig = 0.0
            Phi_new = FW_even @ (F_w @ VC0.T)
            res_phi = float(np.max(np.abs(Phi_new - Phi_w)))
            pmax = max(float(np.max(np.abs(Phi_new))), 1e-12)
            rel_phi = res_phi / pmax
            if res_sig < 1e-7 and rel_phi < tol and it >= 3:
                Phi_w = Phi_new
                if update_SigN:
                    SigN_rel, s0_abs, mu_eff, G_w, F_w, n_k, res_sig, _ = converge_SigN(SigN_rel, Phi_w, mu_eff, in_tol=1e-9)
                else:
                    mu_eff, G_w, F_w, _, _, n_k, _ = fit_mu(SigN_rel, Phi_w, mu_eff)
                sc_conv = True
                break
            if rel_phi < 0.08 and pmax > 1e-10:
                xc = Phi_w.ravel()
                fc = (Phi_new - Phi_w).ravel()
                hx.append(xc)
                hf.append(fc)
                if len(hx) > 7:
                    hx.pop(0)
                    hf.pop(0)
                if len(hx) >= 2:
                    dF = np.column_stack([hf[j + 1] - hf[j] for j in range(len(hf) - 1)])
                    dX = np.column_stack([hx[j + 1] - hx[j] for j in range(len(hx) - 1)])
                    try:
                        gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                        gamma = lsolve(gram, dF.T @ hf[-1], assume_a="pos")
                        Phi_tmp = (hx[-1] + 0.35 * hf[-1] - (dX + 0.35 * dF) @ gamma).reshape(Phi_w.shape)
                        if 0.5 * pmax < np.max(np.abs(Phi_tmp)) < 2.0 * pmax:
                            Phi_w = Phi_tmp
                        else:
                            raise ValueError()
                    except Exception:
                        Phi_w = 0.65 * Phi_w + 0.35 * Phi_new
                        hx.clear()
                        hf.clear()
                else:
                    Phi_w = 0.65 * Phi_w + 0.35 * Phi_new
            else:
                Phi_w = 0.65 * Phi_w + 0.35 * Phi_new
                hx.clear()
                hf.clear()

    v_bare = k / MSTAR
    V0_bare = np.broadcast_to(v_bare[None, :], G_w.shape)
    zc = np.zeros_like(G_w)
    xi_r = eps_k - mu_eff + SigN_rel[0].real
    phi_r = Phi_w[0]
    E_r = np.sqrt(xi_r**2 + phi_r**2)
    G1_unit_ref = (E_r[None, :]**2 - w[:, None]**2) / ((w[:, None]**2 + E_r[None, :]**2)**2)
    G1_3_unit_im_ref = (2.0 * xi_r[None, :] * w[:, None]) / ((w[:, None]**2 + E_r[None, :]**2)**2)
    sum_unit_ref = -0.25 * beta / (np.cosh(np.clip(0.5 * beta * E_r, 0.0, 350.0))**2)
    S0_unit_exact, S3_unit_exact = sig_dyn_G1ref_exact_03(w, xi_r, E_r, beta)

    def rho_from_G1_0(G1_0, c_asymp):
        s_g = c_asymp * sum_unit_ref + (W_mats @ (G1_0 - c_asymp[None, :] * G1_unit_ref))
        para = float((1.0 / (3.0 * np.pi**2 * MSTAR)) * np.sum(k**3 * wk * s_g))
        dia = n / MSTAR
        return 0.25 * (dia + para), 0.25 * dia

    G1_0_b, _, _ = _apply_nambu_vertex_prod(G_w, F_w, V0_bare, zc, zc)
    rho_bub, rho_dia = rho_from_G1_0(G1_0_b, v_bare)

    def apply_K(S0_in, S3_in, S1_in):
        G1_0, G1_3, G1_1 = _apply_nambu_vertex_prod(G_w, F_w, S0_in, S3_in, S1_in)
        c_hi = S0_in[-1, :]
        dG1_0 = G1_0 - c_hi[None, :] * G1_unit_ref
        dG1_3_im = G1_3.imag - c_hi[None, :] * G1_3_unit_im_ref
        s0 = c_hi * sum_unit_ref + (W_mats @ dG1_0)
        S0_out = -(s0 @ VC1.T)[None, :] + (S0_unit_exact * c_hi[None, :]) @ VC1.T - (Ke @ (dG1_0 @ VC1.T))
        S3_out = (S3_unit_exact * c_hi[None, :]) @ VC1.T - (Ko @ (dG1_3_im @ VC1.T))
        S1_out = +(Ko @ (G1_1.imag @ VC1.T))
        return S0_out, S3_out, S1_out

    b0, b3, b1 = apply_K(V0_bare, zc, zc)
    sz = G_w.size
    b_vec = np.concatenate([b0.ravel(), b3.ravel(), b1.ravel()])
    b_norm = max(float(np.linalg.norm(b_vec)), 1e-30)

    def mv(v):
        S0_i = v[:sz].reshape(G_w.shape)
        S3_i = 1j * v[sz:2 * sz].reshape(G_w.shape)
        S1_i = 1j * v[2 * sz:].reshape(G_w.shape)
        K0, K3, K1 = apply_K(S0_i, S3_i, S1_i)
        return np.concatenate([(S0_i - K0).ravel(), (S3_i.imag - K3).ravel(), (S1_i.imag - K1).ravel()])

    op = LinearOperator((3 * sz, 3 * sz), matvec=mv, dtype=np.float64)
    sol, info = gmres(op, b_vec, rtol=1e-9, atol=0.0, restart=40, maxiter=40)
    res_lad = float(np.linalg.norm(b_vec - op.matvec(sol)) / b_norm)
    S1_0 = sol[:sz].reshape(G_w.shape)
    S1_3 = 1j * sol[sz:2 * sz].reshape(G_w.shape)
    S1_1 = 1j * sol[2 * sz:].reshape(G_w.shape)
    G1_0_l, _, _ = _apply_nambu_vertex_prod(G_w, F_w, V0_bare + S1_0, S1_3, S1_1)
    rho_lad, _ = rho_from_G1_0(G1_0_l, v_bare + S1_0[-1, :])

    rho_v03 = float("nan")
    if compute_v03:
        b2_vec = np.concatenate([b0.ravel(), b3.ravel()])
        def mv2(v):
            S0_i = v[:sz].reshape(G_w.shape)
            S3_i = 1j * v[sz:].reshape(G_w.shape)
            K0, K3, _ = apply_K(S0_i, S3_i, zc)
            return np.concatenate([(S0_i - K0).ravel(), (S3_i.imag - K3).ravel()])
        op2 = LinearOperator((2 * sz, 2 * sz), matvec=mv2, dtype=np.float64)
        sol2, _ = gmres(op2, b2_vec, rtol=1e-9, atol=0.0, restart=40, maxiter=40)
        S1_0_2 = sol2[:sz].reshape(G_w.shape)
        S1_3_2 = 1j * sol2[sz:].reshape(G_w.shape)
        G1_0_2, _, _ = _apply_nambu_vertex_prod(G_w, F_w, V0_bare + S1_0_2, S1_3_2, zc)
        rho_v03, _ = rho_from_G1_0(G1_0_2, v_bare + S1_0_2[-1, :])

    Z_0 = float(1.0 - SigN_rel[0, 0].imag / w[0])
    Delta_0 = float(Phi_w[0, 0] / Z_0) * EH_K
    psi_k = W_mats @ (-F_w)
    dpsi_dk = np.gradient(psi_k, k, edge_order=2)
    pnorm = float(np.sum(k**2 * wk * psi_k**2))
    xi_nm = float(np.sqrt(np.sum(k**2 * wk * dpsi_dk**2) / pnorm) * A0_NM) if pnorm > 1e-30 else float("nan")
    xi_b = eps_k - max(mu_eff, 0.0)
    E0_k = np.sqrt(xi_r**2 + phi_r**2) / (1.0 - SigN_rel[0].imag / w[0])
    gap_min = float(np.min(E0_k))
    E_b = np.sqrt(xi_b**2 + gap_min**2)
    xb = np.clip(0.5 * beta * E_b, 0.0, 350.0)
    n_b = float((1.0 / np.pi**2) * np.sum(k**2 * wk * 0.5 * (1.0 - np.where(E_b > 0, xi_b / E_b, 0.0) * np.tanh(xb))))
    Y_bcs = -(1.0 / (3.0 * np.pi**2 * MSTAR * max(n_b / MSTAR, 1e-30))) * np.sum(
        k**3 * wk * (k / MSTAR) * (-0.25 * beta / (np.cosh(xb)**2))
    )
    dB_nm = ((0.5 * n_cm3) ** (-1.0 / 3.0)) * 1e7
    rho_dia_Knm = 0.25 * (n / MSTAR) * EH_K / A0_NM
    rho_lad_Knm = (rho_lad / rho_dia) * rho_dia_Knm
    out_dict = {
        "n_cm3": float(n_cm3), "T_K": float(T_K), "nk": int(nk), "n_ex": int(n_ex), "Nw": int(Nw),
        "mode": "full_Nambu_GV" if update_SigN else "frozen_SigN",
        "Z_kF": Z_kF, "mu_eff_K": float(mu_eff * EH_K), "Delta_0_K": float(Delta_0), "xi_pair_nm": xi_nm,
        "rho_bcs_ratio": float(1.0 - Y_bcs), "rho_bub_ratio": float(rho_bub / rho_dia),
        "rho_lad_ratio": float(rho_lad / rho_dia),
        "inv_rho_lad_ratio": float(rho_dia / rho_lad) if rho_lad > 1e-12 else float("nan"),
        "rho_lad_Knm": float(rho_lad_Knm),
        "Txy_dB_K": float(2.2018 * rho_lad_Knm * dB_nm),
        "Txy_xi_K": float(2.2018 * rho_lad_Knm * np.sqrt(np.pi) * xi_nm) if np.isfinite(xi_nm) else float("nan"),
        "conv_ladder": bool(info == 0), "res_ladder": res_lad, "sc_conv": bool(sc_conv),
        "_w": w, "_k": k, "_Phi": Phi_w,
    }
    if compute_v03:
        out_dict["rho_v03_ratio"] = float(rho_v03 / rho_dia)
        out_dict["tau1_rel_diff"] = float(abs(rho_lad - rho_v03) / abs(rho_lad)) if abs(rho_lad) > 1e-30 else float("nan")
    return out_dict
