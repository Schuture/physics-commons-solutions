#!/usr/bin/env python3
"""Full-bandwidth isotropic variable-DOS dynamical Eliashberg solver.

Solves the coupled normal-state Dyson equation (Z, chi, mu_F with particle-number
conservation) and linearized anomalous Eliashberg equation on sparse-IR Matsubara
and imaginary-time grids, using exact bare-Coulomb subtraction for asymptotic accuracy.

Supports comparing at fixed (N(e), alpha2F(w), W_C(e,e',i*nu)):
  - ph_only      : W_C = 0
  - stat_no_chi  : W_C(0) in pairing only (Z_C = 0, chi_C = 0)  [standard DFT-Eliashberg]
  - stat_w_chi   : W_C(0) in pairing + chi_C^{stat} (V_eff = 0)
  - dyn_pair     : W_C(i*nu) in pairing only (Z_C = 0, chi_C = 0)
  - dyn_pair_Z   : W_C(i*nu) in pairing + Z_C (chi_C = 0)       [Davydov 2020 level]
  - dyn_G0W0     : W_C(i*nu) in pairing + Z_C + chi_C (one-shot G0W0, V_eff = 0)
  - dyn_full     : W_C(i*nu) in pairing + Z_C + chi_C (self-consistent GW0, V_eff = 0)
  - dyn_chi_sub  : W_C(i*nu) in pairing + Z_C + (chi_C[W(iw)] - chi_C[W(0)]) [V_eff = Sigma_C^{stat}]
  - dyn_qp_disp  : W_C(i*nu) in pairing + Z_C + (chi_C(e,iw) - chi_C(e,0) + (Z_C(e,0)-1)*e)
                   [on-shell V_eff = Re Sigma_C^{lin}(e, w=e), exact DFT dispersion E_QP^el(e)=e, m*_el=1]
  - dyn_chi_qp   : W_C(i*nu) in pairing + Z_C + (chi_C(e,iw) - chi_C(e,0))
                   [off-shell V_eff = chi_C(e,0); sets d(chi_C-V_eff)/de=0, inflating m*_el=Z_C>1
                   and collapsing onto dyn_pair_Z (does NOT preserve DFT dispersion)]
  - dyn_chi_lda  : custom static V_eff(e) (e.g., crystal local LDA <nk|v_xc^LDA|nk>)
  - stat_w_chi_lda: static W_C(0) in pairing + (chi_C^{stat} - V_eff(e)) [matched static baseline for dyn_chi_lda]
  - dyn_chi_mstar: parametric on-shell subtraction enforcing m*_el = mstar_el_target
  - mu_star      : constant-mu* static baseline (for reproducing published Tc)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs
import sparse_ir

HA_TO_K = 315775.024804
HA_TO_EV = 27.211386245988
_GLOBAL_SVE_CACHE = {}


def build_energy_grid(e_min_eV, e_max_eV, n_fine=60, n_coarse=60, ef_win_eV=1.0):
    """Build composite Gauss-Legendre energy grid in eV (relative to E_F=0),
    densely sampling [-ef_win_eV, +ef_win_eV] around the Fermi level and van Hove peak.
    Returns (e_Ha, w_Ha) where integral = sum w_Ha * f(e_Ha).
    """
    segs = []
    if e_min_eV < -ef_win_eV:
        segs.append((e_min_eV, -ef_win_eV, n_coarse // 2))
    segs.append((-ef_win_eV, 0.0, n_fine // 2))
    segs.append((0.0, ef_win_eV, n_fine - n_fine // 2))
    if e_max_eV > ef_win_eV:
        segs.append((ef_win_eV, e_max_eV, n_coarse - n_coarse // 2))

    es, ws = [], []
    for a, b, n in segs:
        if n <= 0 or b <= a:
            continue
        x, w = np.polynomial.legendre.leggauss(n)
        es.append(0.5 * (b - a) * x + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(es) / HA_TO_EV, np.concatenate(ws) / HA_TO_EV


def build_ph_kernel(w_meV, a2f, nu_Ha):
    """Compute lambda(i*nu_m) = int_0^inf dw a2F(w) * 2w / (nu_m^2 + w^2)."""
    w_Ha = w_meV * 1e-3 / HA_TO_EV
    m = w_Ha > 1e-7
    w = w_Ha[m]
    f = a2f[m]
    # Trapezoid weights
    dw = np.empty_like(w)
    dw[0] = 0.5 * (w[1] - w[0])
    dw[-1] = 0.5 * (w[-1] - w[-2])
    dw[1:-1] = 0.5 * (w[2:] - w[:-2])
    num = 2.0 * w * f * dw  # (Nw_ph,)
    denom = nu_Ha[:, None] ** 2 + w[None, :] ** 2
    return np.sum(num[None, :] / denom, axis=1)


def interp_2d_kernel(e_src_eV, W_src_Ha, e_dst_eV):
    """Bilinearly interpolate symmetric kernel W(e, e') from e_src_eV onto e_dst_eV."""
    from scipy.interpolate import RegularGridInterpolator
    # Clamp slightly out-of-range energies to boundary values
    ec = np.clip(e_dst_eV, e_src_eV[0], e_src_eV[-1])
    if W_src_Ha.ndim == 2:
        rgi = RegularGridInterpolator((e_src_eV, e_src_eV), W_src_Ha, bounds_error=False, fill_value=0.0)
        ee1, ee2 = np.meshgrid(ec, ec, indexing="ij")
        out = rgi(np.stack([ee1, ee2], axis=-1))
        return 0.5 * (out + out.T)
    else:
        Nw = W_src_Ha.shape[0]
        out = np.empty((Nw, len(ec), len(ec)), dtype=float)
        ee1, ee2 = np.meshgrid(ec, ec, indexing="ij")
        pts = np.stack([ee1, ee2], axis=-1)
        for i in range(Nw):
            rgi = RegularGridInterpolator((e_src_eV, e_src_eV), W_src_Ha[i], bounds_error=False, fill_value=0.0)
            M = rgi(pts)
            out[i] = 0.5 * (M + M.T)
        return out


class FullBandwidthEliashberg:
    def __init__(self, e_Ha, w_Ha, N_spin_Ha, w_ph_meV, a2f,
                 W_func, V_inst_mat, N_F_Ha=None, n_elec_spin=None,
                 wmax_ir=4.0, eps_ir=1e-10, veff_custom=None, mstar_el_target=None,
                 qsgw_onshell_data=None):
        """
        e_Ha, w_Ha: energy grid (relative to bare E_F=0) and quadrature weights in Ha.
        N_spin_Ha: DOS per spin in states/Ha/spin/cell on e_Ha.
        W_func(nu_Ha): callable returning W_C(e_a, e_b, i*nu_m) in Ha on (len(nu_Ha), Ne, Ne).
        V_inst_mat: instantaneous bare Coulomb V(e_a, e_b) in Ha on (Ne, Ne).
            (Note: W_func(nu) - V_inst_mat must decay as 1/nu^2!)
        N_F_Ha: DOS at E_F per spin in states/Ha/spin/cell (default: interp at 0).
        n_elec_spin: target electrons per spin in the grid window (default: integral up to 0).
        veff_custom: optional static subtraction array (Ne,) in Ha.
        """
        self.e = np.asarray(e_Ha, dtype=float)
        self.w = np.asarray(w_Ha, dtype=float)
        self.N = np.asarray(N_spin_Ha, dtype=float)
        self.wtN = self.w * self.N  # integration weight including DOS
        self.Ne = len(self.e)
        self.N_F = float(np.interp(0.0, self.e, self.N)) if N_F_Ha is None else float(N_F_Ha)
        if n_elec_spin is None:
            # Exact integral up to e=0 (using smooth step at T=0)
            self.n_elec = float(np.sum(self.wtN[self.e <= 0.0]))
        else:
            self.n_elec = float(n_elec_spin)
        self.w_ph_meV = np.asarray(w_ph_meV, dtype=float)
        self.a2f = np.asarray(a2f, dtype=float)
        self.W_func = W_func
        self.V_inst = np.asarray(V_inst_mat, dtype=float)
        self.W_stat = np.asarray(W_func(np.array([0.0]))[0], dtype=float)
        self.wmax_ir = wmax_ir
        self.eps_ir = eps_ir
        self.veff_custom = veff_custom
        self.mstar_el_target = mstar_el_target
        self.qsgw_onshell_data = qsgw_onshell_data
        self._sve_cache = {}

    def _build_ir(self, T_K):
        beta = HA_TO_K / T_K
        lam_need = beta * self.wmax_ir
        lam_key = 10.0 ** (np.ceil(np.log10(max(lam_need, 10.0)) * 2.0) / 2.0)
        if lam_key not in _GLOBAL_SVE_CACHE:
            _GLOBAL_SVE_CACHE[lam_key] = sparse_ir.compute_sve(sparse_ir.LogisticKernel(lam_key), eps=self.eps_ir)
        sve = _GLOBAL_SVE_CACHE[lam_key]
        wmax_use = lam_key / beta
        bF = sparse_ir.FiniteTempBasis("F", beta=beta, wmax=wmax_use, eps=self.eps_ir, sve_result=sve)
        bB = sparse_ir.FiniteTempBasis("B", beta=beta, wmax=wmax_use, eps=self.eps_ir, sve_result=sve)
        smpl_wF = sparse_ir.MatsubaraSampling(bF, positive_only=True)
        smpl_wB = sparse_ir.MatsubaraSampling(bB, positive_only=True)
        smpl_tF = sparse_ir.TauSampling(bF)
        tau = smpl_tF.sampling_points
        uB_tau = bB.u(tau)        # (NB, Ntau)
        uF_beta = bF.u(beta)      # (NF,)
        uF_0 = bF.u(0.0)          # (NF,)
        wnF = smpl_wF.sampling_points * np.pi / beta
        wnB = smpl_wB.sampling_points * np.pi / beta
        return {
            "beta": beta, "T": 1.0 / beta,
            "bF": bF, "bB": bB,
            "smpl_wF": smpl_wF, "smpl_wB": smpl_wB, "smpl_tF": smpl_tF,
            "tau": tau, "uB_tau": uB_tau,
            "uF_beta": uF_beta, "uF_0": uF_0,
            "wnF": wnF, "wnB": wnB,
            "trim": int(2 * bF.size // 3),
        }

    def _f_to_tau(self, ir, g_iw):
        g_l = ir["smpl_wF"].fit(g_iw, axis=0)
        return ir["smpl_tF"].evaluate(g_l, axis=0).real

    def _tau_to_f(self, ir, g_tau, trim=False):
        g_l = ir["smpl_tF"].fit(g_tau, axis=0)
        if trim:
            g_l[ir["trim"]:] = 0.0
        return ir["smpl_wF"].evaluate(g_l, axis=0)

    def _b_to_tauF(self, ir, w_iw):
        # w_iw: (NwB, ...) real even bosonic -> (Ntau, ...)
        w_l = ir["smpl_wB"].fit(w_iw, axis=0)
        return np.tensordot(ir["uB_tau"].T, w_l, axes=([1], [0])).real

    def _kernels_tau(self, ir, mode, wc_mu_star_Ha=None, mu_star_val=None):
        """Return (W_dyn_tau [Ntau, Ne, Ne] or None, lam_tau [Ntau] or None, W_inst [Ne, Ne] or None)."""
        lam_iw = build_ph_kernel(self.w_ph_meV, self.a2f, ir["wnB"])
        Wph_tau = -self._b_to_tauF(ir, lam_iw) / self.N_F  # (Ntau,)

        if mode == "ph_only":
            return None, Wph_tau, None
        if mode == "mu_star":
            # Static constant mu*/N_F matrix
            W_ms = np.full((self.Ne, self.Ne), mu_star_val / self.N_F, dtype=float)
            return None, Wph_tau, W_ms
        if mode == "stat":
            return None, Wph_tau, self.W_stat
        if mode == "dyn":
            dWC_iw = self.W_func(ir["wnB"]) - self.V_inst[None, :, :]
            dWC_tau = self._b_to_tauF(ir, dWC_iw)
            return dWC_tau, Wph_tau, self.V_inst
        raise ValueError(mode)

    def _calc_n_e(self, ir, G_iw, chi_ref, mu_F):
        """Exact particle number per spin using analytic reference G_ref = (iw - (e - mu_F + chi_ref))^-1."""
        wnF = ir["wnF"][:, None]
        xi_ref = self.e - mu_F + chi_ref
        G_ref = 1.0 / (1j * wnF - xi_ref[None, :])
        dG_iw = G_iw - G_ref
        dG_tau = self._f_to_tau(ir, dG_iw)
        dG_l = ir["smpl_tF"].fit(dG_tau, axis=0)
        dn = -(ir["uF_beta"] @ dG_l).real
        f_ref = 1.0 / (np.exp(np.clip(ir["beta"] * xi_ref, -500, 500)) + 1.0)
        n_e = np.clip(f_ref + dn, 0.0, 1.0)
        return n_e

    def _find_mu(self, ir, Sigma, chi_ref, mu_guess=0.0):
        """Solve int N(e) n(e; mu) de = n_elec for mu_F at fixed Sigma."""
        wnF = ir["wnF"][:, None]
        def resid(mu):
            G = 1.0 / (1j * wnF - (self.e - mu)[None, :] - Sigma)
            n_e = self._calc_n_e(ir, G, chi_ref, mu)
            return float(np.sum(self.wtN * n_e)) - self.n_elec
        # Bracket around mu_guess
        lo, hi = mu_guess - 0.05, mu_guess + 0.05
        f_lo, f_hi = resid(lo), resid(hi)
        for _ in range(12):
            if f_lo < 0 < f_hi:
                break
            if f_lo >= 0:
                lo -= 0.1
                f_lo = resid(lo)
            if f_hi <= 0:
                hi += 0.1
                f_hi = resid(hi)
        # Handle extreme shift safely by widening bracket to [-2, +2] Ha
        if f_lo * f_hi > 0:
            lo, hi = -2.0, 2.0
            f_lo, f_hi = resid(lo), resid(hi)
        mu = brentq(resid, lo, hi, xtol=1e-9, maxiter=60)
        G = 1.0 / (1j * wnF - (self.e - mu)[None, :] - Sigma)
        n_e = self._calc_n_e(ir, G, chi_ref, mu)
        return float(mu), G, n_e

    def _sigma_from_G(self, ir, G_iw, n_e, Wph_tau, dWC_tau, W_inst, keep_chi=True):
        """Compute Sigma(e, i*wn) = -T sum_e' w' N(e') sum_n' G(e', iw') W(e,e', iw-iw')."""
        G_tau = self._f_to_tau(ir, G_iw)       # (Ntau, Ne)
        # Phonon part (isotropic in e!):
        g_int_tau = G_tau @ self.wtN           # (Ntau,)
        GWph_tau = (g_int_tau * Wph_tau)[:, None]  # (Ntau, 1)
        Sigma = -np.broadcast_to(self._tau_to_f(ir, GWph_tau), G_iw.shape).copy()

        # Dynamical Coulomb part (W_C(iw) - V_inst):
        if dWC_tau is not None:
            Gw_tau = G_tau * self.wtN[None, :]  # (Ntau, Ne)
            # (Ntau, Ne, Ne) @ (Ntau, Ne) -> (Ntau, Ne)
            GWC_tau = np.einsum("tab,tb->ta", dWC_tau, Gw_tau)
            Sigma = Sigma - self._tau_to_f(ir, GWC_tau)

        # Instantaneous Coulomb part (-int de' N(e') n(e') W_inst(e, e')):
        if W_inst is not None:
            sig_inst = -(W_inst @ (self.wtN * n_e))
            Sigma = Sigma + sig_inst[None, :]

        if not keep_chi:
            Sigma = 1j * Sigma.imag
        return Sigma

    def _apply_S_step(self, ir, G, n_e, Wph_tau, use_dWC, use_inst, keep_chi, norm_mode, W_stat_mat):
        S_new = self._sigma_from_G(ir, G, n_e, Wph_tau, use_dWC, use_inst, keep_chi=keep_chi)
        if norm_mode == "dyn_chi_sub":
            sig_c_stat = -(W_stat_mat @ (self.wtN * n_e))
            S_new = (S_new.real - sig_c_stat[None, :]) + 1j * S_new.imag
        elif norm_mode == "dyn_chi_qp":
            S_ph = self._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
            chi_c = S_new.real - S_ph.real
            w1, w2 = ir["wnF"][0], ir["wnF"][1]
            chi_c_0 = chi_c[0] - (chi_c[1] - chi_c[0]) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
            S_new = (S_ph.real + (chi_c - chi_c_0[None, :])) + 1j * S_new.imag
        elif norm_mode in ("dyn_qp_disp", "dyn_chi_mstar"):
            S_ph = self._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
            chi_c = S_new.real - S_ph.real
            im_c = S_new.imag - S_ph.imag
            w1, w2 = ir["wnF"][0], ir["wnF"][1]
            chi_c_0 = chi_c[0] - (chi_c[1] - chi_c[0]) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
            s1 = im_c[0] / w1
            s2 = im_c[1] / w2
            dSw_c_e = s1 - (s2 - s1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)  # = 1 - Z_C(e,0) <= 0
            Z_c_e = 1.0 - dSw_c_e
            alpha = 1.0 if norm_mode == "dyn_qp_disp" else float(self.mstar_el_target)
            shift = ((Z_c_e / alpha) - 1.0) * self.e
            S_new = (S_ph.real + (chi_c - chi_c_0[None, :]) + shift[None, :]) + 1j * S_new.imag
        elif norm_mode == "dyn_qsgw_sc":
            if self.qsgw_onshell_data is None:
                raise ValueError("qsgw_onshell_data required for dyn_qsgw_sc")
            S_ph = self._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
            chi_c = S_new.real - S_ph.real
            im_c = S_new.imag - S_ph.imag
            w1, w2 = ir["wnF"][0], ir["wnF"][1]
            chi_c_0 = chi_c[0] - (chi_c[1] - chi_c[0]) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
            dSw_c_sc = (im_c[0] / w1) - (im_c[1] / w2 - im_c[0] / w1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
            ratio = np.clip(dSw_c_sc / np.minimum(self.qsgw_onshell_data["dSw_pole"], -1e-6), 0.2, 2.0)
            nl_shift = (self.qsgw_onshell_data["sig_w0"] - self.qsgw_onshell_data["sig_onshell"]) * ratio
            S_new = (S_ph.real + (chi_c - chi_c_0[None, :]) + nl_shift[None, :]) + 1j * S_new.imag
        elif norm_mode in ("dyn_chi_lda", "stat_w_chi_lda"):
            if self.veff_custom is None:
                raise ValueError("veff_custom required for dyn_chi_lda / stat_w_chi_lda")
            S_new = (S_new.real - self.veff_custom[None, :]) + 1j * S_new.imag
        if norm_mode == "dyn_Z":
            S_ph = self._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
            S_new = S_ph.real + 1j * S_new.imag
        return S_new

    def solve_normal(self, ir, norm_mode, Wph_tau, dWC_tau, W_inst,
                     W_stat_mat=None, max_iter=120, tol=1e-8, mix=0.35):
        """Solve normal-state self-energy and chemical potential mu_F.
        norm_mode in {'ph', 'stat_no_chi', 'stat_w_chi', 'dyn_G0W0', 'dyn_Z',
                      'dyn_full', 'dyn_chi_sub', 'dyn_chi_qp', 'dyn_chi_lda', 'dyn_chi_sub_G0'}
        """
        wnF = ir["wnF"][:, None]
        if norm_mode in ("ph", "stat_no_chi"):
            keep_chi, one_shot, use_dWC, use_inst = True, False, None, None
        elif norm_mode in ("stat_w_chi", "stat_w_chi_lda"):
            keep_chi, one_shot, use_dWC, use_inst = True, False, None, W_stat_mat
        elif norm_mode == "dyn_Z":
            keep_chi, one_shot, use_dWC, use_inst = False, False, dWC_tau, W_inst
        elif norm_mode == "dyn_G0W0":
            keep_chi, one_shot, use_dWC, use_inst = True, True, dWC_tau, W_inst
        elif norm_mode in ("dyn_full", "dyn_chi_sub", "dyn_chi_qp", "dyn_qp_disp", "dyn_chi_mstar", "dyn_qsgw_sc", "dyn_chi_lda"):
            keep_chi, one_shot, use_dWC, use_inst = True, False, dWC_tau, W_inst
        else:
            raise ValueError(norm_mode)

        Sigma = np.zeros((len(ir["wnF"]), self.Ne), dtype=complex)
        chi_ref = np.zeros(self.Ne, dtype=float)
        mu_F, G, n_e = self._find_mu(ir, Sigma, chi_ref, mu_guess=0.0)
        err = 0.0
        # Anderson acceleration (m=4) handles stiff narrow-band chi_C feedback cleanly
        m_aa = 4
        hist_x, hist_f = [], []
        for it in range(max_iter):
            S_new = self._apply_S_step(ir, G, n_e, Wph_tau, use_dWC, use_inst, keep_chi, norm_mode, W_stat_mat)
            if one_shot:
                Sigma = S_new
                chi_ref = Sigma[-1].real.copy()
                mu_F, G, n_e = self._find_mu(ir, Sigma, chi_ref, mu_guess=mu_F)
                break
            f_vec = (S_new - Sigma).reshape(-1)
            err = float(np.max(np.abs(f_vec)))
            if err < tol:
                Sigma = S_new
                chi_ref = Sigma[-1].real.copy()
                mu_F, G, n_e = self._find_mu(ir, Sigma, chi_ref, mu_guess=mu_F)
                break
            x_vec = Sigma.reshape(-1)
            hist_x.append(x_vec.copy())
            hist_f.append(f_vec.copy())
            if len(hist_x) > m_aa + 1:
                hist_x.pop(0)
                hist_f.pop(0)
            beta_aa = mix if it < 60 else 0.15
            if len(hist_x) >= 2:
                # Solve min || dF * c - f_k ||_2 with tiny Tikhonov regularization
                k_aa = len(hist_x) - 1
                dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(k_aa)])
                dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(k_aa)])
                # Real least-squares representation for complex vectors
                A_r = np.vstack([dF.real, dF.imag])
                b_r = np.concatenate([f_vec.real, f_vec.imag])
                # Regularized normal equations
                ATA = A_r.T @ A_r + 1e-12 * np.trace(A_r.T @ A_r + 1e-30) * np.eye(k_aa)
                try:
                    c = np.linalg.solve(ATA, A_r.T @ b_r)
                    x_next = (x_vec + beta_aa * f_vec) - (dX + beta_aa * dF) @ c
                    Sigma_cand = x_next.reshape(Sigma.shape)
                    if np.all(np.isfinite(Sigma_cand)) and np.max(np.abs(Sigma_cand - Sigma)) < 5.0:
                        Sigma = Sigma_cand
                    else:
                        Sigma = Sigma + beta_aa * (S_new - Sigma)
                except np.linalg.LinAlgError:
                    Sigma = Sigma + beta_aa * (S_new - Sigma)
            else:
                Sigma = Sigma + beta_aa * (S_new - Sigma)
            chi_ref = Sigma[-1].real.copy()
            mu_F, G, n_e = self._find_mu(ir, Sigma, chi_ref, mu_guess=mu_F)

        # Diagnostics at E_F (e=0), iw -> 0
        w1, w2 = ir["wnF"][0], ir["wnF"][1]
        s1 = np.interp(0.0, self.e, Sigma[0].imag) / w1
        s2 = np.interp(0.0, self.e, Sigma[1].imag) / w2
        dSw = float(s1 - (s2 - s1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2))
        c0 = Sigma[0].real - (Sigma[1].real - Sigma[0].real) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
        # Slope around e = 0 using closest bracket spanning +-0.02 eV
        dw_e = 0.02 / HA_TO_EV
        c_hi = np.interp(dw_e, self.e, c0)
        c_lo = np.interp(-dw_e, self.e, c0)
        dSe = float((c_hi - c_lo) / (2.0 * dw_e))
        # Also report static mu = N_F * W(0,0,0) and phonon Z
        S_ph_only = self._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
        sp1 = np.interp(0.0, self.e, S_ph_only[0].imag) / w1
        sp2 = np.interp(0.0, self.e, S_ph_only[1].imag) / w2
        dSw_ph = float(sp1 - (sp2 - sp1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2))
        dSw_c = dSw - dSw_ph
        info = {
            "mu_F_eV": float(mu_F * HA_TO_EV),
            "dSw": dSw,
            "dSw_ph": dSw_ph,
            "dSw_c": dSw_c,
            "dSe": dSe,
            "z": 1.0 / (1.0 - dSw),
            "z_c": 1.0 / (1.0 - dSw_c),
            "mstar_el": (1.0 - dSw_c) / (1.0 + dSe),
            "mstar_ratio": (1.0 - dSw) / (1.0 + dSe),
            "n_norm_iter": it + 1,
            "norm_err": err,
            "n_elec_err": float(np.sum(self.wtN * n_e) - self.n_elec),
            "NwF": len(ir["wnF"]),
            "NwB": len(ir["wnB"]),
        }
        return Sigma, G, mu_F, info

    def max_eigenvalue(self, T_K, pair_mode, norm_mode, mu_star_val=None,
                       use_arnoldi=True, n_iter=200, tol=1e-7, alpha=0.15):
        ir = self._build_ir(T_K)
        dWC_tau, Wph_tau, W_inst = self._kernels_tau(ir, pair_mode, mu_star_val=mu_star_val)
        # For norm_mode that needs dynamical or static W:
        if norm_mode in ("dyn_Z", "dyn_G0W0", "dyn_full", "dyn_chi_sub", "dyn_chi_qp", "dyn_qp_disp", "dyn_chi_mstar", "dyn_qsgw_sc", "dyn_chi_lda") and dWC_tau is None:
            dWC_tau_n, _, W_inst_n = self._kernels_tau(ir, "dyn")
        else:
            dWC_tau_n, W_inst_n = dWC_tau, W_inst
        Sigma, G, mu_F, info = self.solve_normal(ir, norm_mode, Wph_tau, dWC_tau_n, W_inst_n,
                                                 W_stat_mat=self.W_stat)
        inv_Theta = (np.abs(G) ** 2)  # (NwF, Ne)

        # Linear operator K[phi]
        NwF = len(ir["wnF"])
        shape = (NwF, self.Ne)
        dim = NwF * self.Ne

        def matvec(v):
            phi = v.reshape(shape)
            F_iw = phi * inv_Theta
            F_tau = self._f_to_tau(ir, F_iw.astype(complex))
            # Phonon part
            f_int_tau = F_tau @ self.wtN
            Kphi = -np.broadcast_to(self._tau_to_f(ir, (f_int_tau * Wph_tau)[:, None], trim=True).real, shape).copy()
            # Dynamical Coulomb part
            if dWC_tau is not None:
                Fw_tau = F_tau * self.wtN[None, :]
                KWC_tau = np.einsum("tab,tb->ta", dWC_tau, Fw_tau)
                Kphi -= self._tau_to_f(ir, KWC_tau, trim=True).real
            # Instantaneous Coulomb part
            if W_inst is not None:
                F_l = ir["smpl_tF"].fit(F_tau, axis=0)
                F0 = (ir["uF_0"] @ F_l).real
                Kphi -= (W_inst @ (self.wtN * F0))[None, :]
            return Kphi.reshape(-1)

        if use_arnoldi:
            # Find largest real eigenvalue using ARPACK (handles large negative Coulomb eigs cleanly!)
            op = LinearOperator((dim, dim), matvec=matvec, dtype=float)
            v0 = np.exp(-((self.e[None, :] / (0.2 / HA_TO_EV)) ** 2) - (ir["wnF"][:, None] / (0.2 / HA_TO_EV)) ** 2).reshape(-1)
            vals, _ = eigs(op, k=2, which="LR", v0=v0, tol=1e-6, maxiter=400)
            eig = float(np.max(vals.real))
            info["eig_imag"] = float(vals[np.argmax(vals.real)].imag)
            info["eig"] = eig
            return eig, info
        else:
            phi = np.exp(-((self.e[None, :] / (0.2 / HA_TO_EV)) ** 2) - (ir["wnF"][:, None] / (0.2 / HA_TO_EV)) ** 2)
            phi /= np.linalg.norm(phi)
            eig_old = 0.0
            for it in range(n_iter):
                Kphi = matvec(phi.reshape(-1)).reshape(shape)
                eig = float(np.sum(phi * Kphi) / np.sum(phi * phi))
                phi_new = phi + alpha * Kphi
                phi = phi_new / np.linalg.norm(phi_new)
                if it > 15 and abs(eig - eig_old) < tol:
                    break
                eig_old = eig
            info["eig"] = eig
            info["n_eig_iter"] = it + 1
            return eig, info

    def find_tc(self, pair_mode, norm_mode, mu_star_val=None, T_lo=5.0, T_hi=400.0,
                tol_K=0.05, use_arnoldi=True, alpha=0.1):
        """Find critical temperature T_c where max_eigenvalue(T) == 1 via monotone log-T bracketing + brentq."""
        f = lambda T: self.max_eigenvalue(T, pair_mode, norm_mode, mu_star_val=mu_star_val,
                                          use_arnoldi=use_arnoldi, alpha=alpha)[0] - 1.0
        lo, hi = float(T_lo), float(T_hi)
        v_lo, v_hi = None, None
        # Narrow bracket from geometric midpoint outward/inward to avoid cold-T evaluations unless needed
        for _ in range(8):
            mid = float(np.sqrt(lo * hi))
            vm = f(mid)
            if vm > 0.0:
                lo, v_lo = mid, vm
                if v_hi is not None:
                    break
                if hi / lo < 2.2:
                    v_hi = f(hi)
                    if v_hi >= 0.0:
                        return float(T_hi), {"above": T_hi, "eig_hi": float(v_hi + 1.0)}
                    break
            else:
                hi, v_hi = mid, vm
                if v_lo is not None:
                    break
                if hi / lo < 2.2:
                    v_lo = f(lo)
                    if v_lo <= 0.0:
                        return 0.0, {"below": T_lo, "eig_lo": float(v_lo + 1.0)}
                    break
        if v_lo is None:
            v_lo = f(lo)
            if v_lo <= 0.0:
                return 0.0, {"below": T_lo, "eig_lo": float(v_lo + 1.0)}
        if v_hi is None:
            v_hi = f(hi)
            if v_hi >= 0.0:
                return float(T_hi), {"above": T_hi, "eig_hi": float(v_hi + 1.0)}
        tc = brentq(f, lo, hi, xtol=tol_K, maxiter=40)
        _, info = self.max_eigenvalue(tc, pair_mode, norm_mode, mu_star_val=mu_star_val,
                                      use_arnoldi=use_arnoldi, alpha=alpha)
        return float(tc), info
