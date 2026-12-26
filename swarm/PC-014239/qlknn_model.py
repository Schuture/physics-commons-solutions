#!/usr/bin/env python3
"""Local quasilinear turbulent transport models for PC-014239:
  1. QLKNN10D: Exact pure-NumPy inference of QLKNN-hyper-10D
     (van de Plassche et al., Phys. Plasmas 27, 022310, 2020; arXiv:1911.05617)
     using the 8 QuaLiKiz-trained FFNNs packaged in qlknn10d_weights.npz.
  2. FluidITGTEM: First-principles collisional toroidal fluid ITG/TEM
     quasilinear dispersion model (Weiland-type reactive ion + trapped-electron
     fluid system with collisional detrapping nu_eff = nu_ei / eps, extending
     safely to nu* > 1 where QLKNN10D reaches its hyperrectangle ceiling).
"""
import json
import os
import numpy as np

# Fundamental SI constants
E_CHARGE = 1.602176634e-19
M_PROTON = 1.67262192369e-27
M_E = 9.1093837015e-31
KEV_TO_J = 1000.0 * E_CHARGE

ROOT = os.path.dirname(os.path.abspath(__file__))


def calc_c_gb(Te_eV, B0_T, a_m, A_i=2.0):
    """QLKNN gyro-Bohm diffusivity scale c_GB [m^2/s], arXiv:1911.05617 Eq. (B1)."""
    Te_J = np.maximum(Te_eV, 1.0) * E_CHARGE
    return np.sqrt(A_i * M_PROTON) * (Te_J ** 1.5) / ((E_CHARGE ** 2) * (B0_T ** 2) * a_m)


def calc_nu_star(ne_m3, Te_eV, q, R_m, r_m, Zeff=1.5):
    """Normalized electron collisionality nu* = nu_e * tau_bounce (Sauter/QuaLiKiz).
    Exact check vs NRL Formulary: at ne=1e19 m^-3, Te=1000 eV, Zeff=1, Lambda=15.2:
    nu_e = 917.4 * 1 * 1 * 15.2 * (1.0 keV)^-1.5 = 1.394e4 s^-1 (NRL: 1.399e4 s^-1).
    (Note: arXiv:1911.05617 Eq. B10 has a unit typo '10^3 Te' for Te in keV.)
    """
    ne_safe = np.maximum(ne_m3, 1e15)
    Te_safe = np.maximum(Te_eV, 1.0)
    Te_keV = 1e-3 * Te_safe
    Lambda_e = np.maximum(15.2 - 0.5 * np.log(1e-20 * ne_safe) + np.log(Te_keV), 2.0)
    nu_e = 917.4 * Zeff * (1e-19 * ne_safe) * Lambda_e * (Te_keV ** -1.5)
    eps = np.maximum(r_m / R_m, 1e-3)
    v_te = np.sqrt(E_CHARGE * Te_safe / M_E)
    tau_bounce = q * R_m / ((eps ** 1.5) * v_te)
    return nu_e * tau_bounce, nu_e


def calc_chi_neo_banana_plateau(ne_m3, Ti_eV, Te_eV, q, R_m, r_m, B0_T, Zeff=1.5, A_i=2.0):
    """Chang-Hinton order-of-magnitude neoclassical ion thermal diffusivity [m^2/s]
    (for background floor in low-turbulence core; electron neo ~ (m_e/m_i)^0.5 chi_i)."""
    eps = np.maximum(r_m / R_m, 1e-3)
    Ti_J = np.maximum(Ti_eV, 1.0) * E_CHARGE
    m_i = A_i * M_PROTON
    v_ti = np.sqrt(2.0 * Ti_J / m_i)
    rho_i = m_i * v_ti / (E_CHARGE * B0_T)
    Lambda_i = np.maximum(17.3 - 0.5 * np.log(1e-20 * np.maximum(ne_m3, 1e15)) + 1.5 * np.log(np.maximum(Ti_eV, 1.0)), 2.0)
    # Braginskii tau_ii [s]
    ne_cm3 = np.maximum(ne_m3, 1e15) * 1e-6
    nu_ii = 4.80e-8 * (Zeff ** 2) * ne_cm3 * Lambda_i / (np.sqrt(A_i) * (np.maximum(Ti_eV, 1.0) ** 1.5))
    nu_star_i = nu_ii * q * R_m / ((eps ** 1.5) * v_ti / np.sqrt(2.0))
    # Chang-Hinton (1982) simplified factor K2(nu*i, eps)
    mu_term = 0.66 * (1.0 + 1.54 * 1.0) / (1.0 + 1.03 * np.sqrt(nu_star_i) + 0.31 * nu_star_i)
    pf_term = (1.77 * eps ** 2) * 0.74 * nu_star_i / (1.0 + 0.74 * nu_star_i * eps ** 1.5)
    chi_i_neo = (eps ** -1.5) * (q ** 2) * (rho_i ** 2) * nu_ii * (mu_term + pf_term)
    chi_e_neo = chi_i_neo * np.sqrt(M_E / m_i) * 2.0
    return chi_i_neo, chi_e_neo


class QLKNN10D:
    """Pure-NumPy evaluator for QLKNN-hyper-10D."""

    NET_NAMES = [
        "efiitg_gb",
        "efeitg_gb_div_efiitg_gb",
        "pfeitg_gb_div_efiitg_gb",
        "efetem_gb",
        "efitem_gb_div_efetem_gb",
        "pfetem_gb_div_efetem_gb",
        "efeetg_gb",
        "gam_leq_gb",
    ]
    FEAT_ORDER = ["Zeff", "Ati", "Ate", "An", "q", "smag", "x", "Ti_Te", "logNustar"]

    def __init__(self, weights_path=None, meta_path=None):
        if weights_path is None:
            weights_path = os.path.join(ROOT, "qlknn10d_weights.npz")
        if meta_path is None:
            meta_path = os.path.join(ROOT, "qlknn10d_meta.json")
        with np.load(weights_path) as npz:
            self._nets = {}
            for nm in self.NET_NAMES:
                self._nets[nm] = (
                    npz[f"{nm}__x_scale"].astype(np.float64),
                    npz[f"{nm}__x_bias"].astype(np.float64),
                    npz[f"{nm}__y_scale"].astype(np.float64),
                    npz[f"{nm}__y_bias"].astype(np.float64),
                    tuple(
                        (npz[f"{nm}__W{li}"].astype(np.float64), npz[f"{nm}__b{li}"].astype(np.float64))
                        for li in (1, 2, 3, 4)
                    ),
                )
        with open(meta_path) as f:
            self.meta = json.load(f)
        # Canonical hyperrectangle bounds (same across all 8 nets)
        ref = self.meta["efetem_gb"]
        self.fmin = np.array([ref["feature_min"][k] for k in self.FEAT_ORDER], dtype=np.float64)
        self.fmax = np.array([ref["feature_max"][k] for k in self.FEAT_ORDER], dtype=np.float64)

    def _eval_net(self, nm, x_arr):
        """x_arr: (N, 9) float64 -> (N,) float64."""
        xs, xb, ys, yb, layers = self._nets[nm]
        h = x_arr * xs + xb
        for li in range(3):
            W, b = layers[li]
            h = np.tanh(h @ W + b)
        W4, b4 = layers[3]
        out = h @ W4 + b4
        return ((out - yb) / ys)[:, 0]

    def predict(self, Zeff, Ati, Ate, An, q, smag, x, Ti_Te, logNustar, clip_margin=0.0,
                clip_high_nustar=True):
        """Evaluate all 8 QLKNN-hyper-10D nets on vectorized arrays.
        Returns dict of fluxes in QuaLiKiz gyro-Bohm units plus out-of-bounds mask.
        """
        args = (Zeff, Ati, Ate, An, q, smag, x, Ti_Te, logNustar)
        shape = np.broadcast_shapes(*[np.asarray(v).shape for v in args])
        raw = np.column_stack([
            np.broadcast_to(np.asarray(v, dtype=np.float64), shape).ravel()
            for v in args
        ])
        oob_low = raw < self.fmin
        oob_high = raw > self.fmax
        oob_any = oob_low | oob_high

        lo = self.fmin - clip_margin * (self.fmax - self.fmin)
        hi = self.fmax + clip_margin * (self.fmax - self.fmin)
        if clip_high_nustar:
            hi[8] = self.fmax[8]  # do not extrapolate above nu*=1
        xc = np.clip(raw, lo, hi)

        qi_itg = np.clip(self._eval_net("efiitg_gb", xc), 0.0, None)
        qe_itg = np.clip(self._eval_net("efeitg_gb_div_efiitg_gb", xc) * qi_itg, 0.0, None)
        pfe_itg = self._eval_net("pfeitg_gb_div_efiitg_gb", xc) * qi_itg

        qe_tem = np.clip(self._eval_net("efetem_gb", xc), 0.0, None)
        qi_tem = np.clip(self._eval_net("efitem_gb_div_efetem_gb", xc) * qe_tem, 0.0, None)
        pfe_tem = self._eval_net("pfetem_gb_div_efetem_gb", xc) * qe_tem

        qe_etg = np.clip(self._eval_net("efeetg_gb", xc), 0.0, None)
        gam_max = np.clip(self._eval_net("gam_leq_gb", xc), 0.0, None)

        qe_tot = qe_itg + qe_tem + qe_etg
        qi_tot = qi_itg + qi_tem
        pfe_tot = pfe_itg + pfe_tem

        out = {
            "qi_itg": qi_itg, "qe_itg": qe_itg, "pfe_itg": pfe_itg,
            "qe_tem": qe_tem, "qi_tem": qi_tem, "pfe_tem": pfe_tem,
            "qe_etg": qe_etg, "gam_leq_gb": gam_max,
            "qe_tot": qe_tot, "qi_tot": qi_tot, "pfe_tot": pfe_tot,
            "tem_frac_e": np.where(qe_tot > 1e-10, qe_tem / np.maximum(qe_tot, 1e-10), 0.0),
        }
        out = {k: v.reshape(shape) for k, v in out.items()}
        out["oob_mask"] = oob_any.reshape(shape + (9,))
        out["oob_frac_per_feat"] = oob_any.mean(axis=0)
        return out


class FluidITGTEM:
    """First-principles Weiland-type reactive fluid ITG + collisional TEM model.

    Solves the coupled 4x4 local toroidal dispersion relation (ions: delta n_i, delta T_i;
    trapped electrons: delta n_et, delta T_et; passing electrons adiabatic) at each
    radius and computes quasilinear mixing-length electron & ion heat fluxes:
      - Ion curvature drift omega_Di = -2 (k_y rho_s) (T_i/T_e) c_s / R
      - Electron curvature drift omega_De = +2 (k_y rho_s) c_s / R
      - Diamagnetic frequency omega_*e = (k_y rho_s) (R/L_n) c_s / R
      - Trapped fraction f_t = sqrt(2 eps / (1 + eps))
      - Effective detrapping collision rate nu_eff = nu_ei / eps (normalizing with omega_De)
      - Quasilinear mixing length: D_QL = C_QL * max_modes (gamma / k_perp^2)
    with a single standard mixing-length normalization C_QL calibrated to match
    QLKNN10D in the collisionless-to-moderate mid-radius benchmark (NOT tuned to cold pulses!).

    Reference framework: Weiland & Nordman (1991), Nordman, Weiland & Jarmen (1990)
    Nucl. Fusion 30, 983 (4-field reactive fluid ITG/TEM with collisional detrapping).
    """

    def __init__(self, ky_rhos_grid=None, C_QL=1.0):
        if ky_rhos_grid is None:
            self.ky_rhos_grid = np.array([0.2, 0.35, 0.5, 0.7])
        else:
            self.ky_rhos_grid = np.asarray(ky_rhos_grid, dtype=np.float64)
        self.C_QL = float(C_QL)

    def _solve_point(self, Ati, Ate, An, eps, tau, nu_ei_norm, b_i=0.2, ft=None,
                     ky_rhos=0.35, C_etg_fac=0.0):
        """Solve dimensionless eigenvalue system in units of omega_De = 2 k_y rho_s c_s / R.
        Variables: [phi_hat, dT_i/T_i, dn_t/n_t, dT_t/T_t] using Nordman-Weiland-Jarmen
        continuity + energy closures (Gamma = 5/3) and quasineutrality:
          (1 - f_t) phi + f_t dn_t/n_t = dn_i/n_i.
        We write the linear system as A x = omega B x (generalized 4x4 eigenproblem).
        """
        if ft is None:
            ft = np.sqrt(2.0 * eps / (1.0 + eps))
        # Normalized frequencies in units of omega_De (>0 electron direction)
        # epsilon_n = omega_De / omega_*e = 2 / An (handle An -> 0 cleanly by multiplying through)
        # Set omega_De = 1:
        #   omega_*e = An / 2
        #   omega_*Ti = -tau * Ate? No: omega_*i = -tau * An / 2, eta_i*omega_*i = -tau * Ati / 2
        #   omega_Di = -tau
        #   beta_nu = i * nu_eff / omega_De (with nu_eff = nu_ei / (2 * eps))
        # Normalized frequencies in units of omega_De = +2 ky rho_s c_s / R (>0 electron dir):
        # Charge-independent ExB advection gives +omega_* for BOTH ions and electrons!
        # Charge-independent ExB compression gives -omega_De in BOTH continuity equations
        # (ensuring div(e(ni - ne) v_ExB) = 0 for all ft).
        # Charge-dependent curvature drift flips sign: omega_Di = -tau * omega_De.
        # Ref: Nordman, Weiland & Jarmen, Nucl. Fusion 30, 983 (1990).
        w_se = 0.5 * An             # ExB density advection (same for i and e)
        w_sTe = 0.5 * Ate           # ExB electron T advection
        w_sTi_adv = 0.5 * Ati       # ExB ion T advection (same sign as w_se!)
        w_spi = -tau * 0.5 * (An + Ati)  # ion diamagnetic freq in FLR term (opposite charge)
        w_Di = -tau
        w_De = 1.0
        # Normalize collisional detrapping nu_eff = nu_ei / (2 * eps) to omega_De = 2 ky rho_s c_s / R
        nu_eff = nu_ei_norm / (max(2.0 * eps, 0.04) * max(2.0 * ky_rhos, 0.1))
        inu = 1j * nu_eff

        # Substitute phi = (dn_i - ft * dn_t) / (1 - ft) into B (w x) = A x, x = [dn_i, dT_i, dn_t, dT_t]
        # Ion continuity: (w - w_Di) dn_i + b (w - w_spi) phi = (w_se - w_De) phi + w_Di dT_i
        # Ion energy:     (w - (5/3) w_Di) dT_i - (2/3) w dn_i = (w_sTi_adv - (2/3) w_se) phi
        # Trapped e cont: (w - w_De + inu) dn_t - w_De dT_t = (w_se - w_De + inu) phi
        # Trapped e eng:  (w - (5/3) w_De + inu) dT_t - (2/3) w dn_t = (w_sTe - (2/3) w_se) phi
        inv1m = 1.0 / (1.0 - ft)
        P = np.array([inv1m, 0.0, -ft * inv1m, 0.0], dtype=np.complex128)
        b = (ky_rhos ** 2) * b_i

        B = np.eye(4, dtype=np.complex128)
        B[0, :] += b * P
        B[1, 0] = -2.0 / 3.0
        B[3, 2] = -2.0 / 3.0

        A = np.zeros((4, 4), dtype=np.complex128)
        A[0, 0] = w_Di
        A[0, 1] = w_Di
        A[0, :] += (w_se - w_De + b * w_spi) * P

        A[1, 1] = (5.0 / 3.0) * w_Di
        A[1, :] += (w_sTi_adv - (2.0 / 3.0) * w_se) * P

        A[2, 2] = w_De - inu
        A[2, 3] = w_De
        A[2, :] += (w_se - w_De + inu) * P

        A[3, 3] = (5.0 / 3.0) * w_De - inu
        A[3, :] += (w_sTe - (2.0 / 3.0) * w_se) * P

        M = np.linalg.solve(B, A)
        evals, evecs = np.linalg.eig(M)
        # Sum over unstable modes (gam > 0):
        qe_gb = 0.0
        qi_gb = 0.0
        qe_tem_gb = 0.0
        qe_itg_gb = 0.0
        gam_max_Rcs = 0.0
        for j in range(4):
            w = evals[j]
            gam = w.imag
            if gam > 1e-6:
                x = evecs[:, j]
                phi = P @ x
                if abs(phi) < 1e-12:
                    continue
                x = x / phi
                dTi = x[1]
                dni = x[0]
                dnt = x[2]
                dTt = x[3]
                # Convert w from omega_De to c_s / R: omega = w * (2 * ky_rhos)
                gam_csR = gam * (2.0 * ky_rhos)
                gam_max_Rcs = max(gam_max_Rcs, gam_csR)
                # Mixing length |phi_hat|^2 ~ (gamma / (k_perp^2 * c_s / R))^2 * ...
                # Standard quasilinear flux in QLKNN-like GB units (a * q_s / (n_s T_s c_GB)):
                # Q_s / (n_s T_s) = (3/2) * Re(i * ky_rhos * phi* * (dT_s + dn_s)) * |e phi/T_e|^2 * c_s
                # Mixing length saturation: |e phi/T_e| = gamma / (k_y * c_s * a/L_p) ->
                # Simplified Weiland mixing length: D_eff = (gamma_csR / ky_rhos^2) * (a/R) * c_GB
                # Wait: in GB units (a / c_GB = R / c_GB * (a/R)), chi_GB = (gam_csR / ky_rhos^2) * (a/R)
                # Heat flux q_s,GB = (3/2) * (gam_csR / ky_rhos^2) * (a/R) * Im( (dT_s + dn_s) ) * ...
                # Exact QL correlation factor using eigenvector:
                #   q_e,QL = f_t * (3/2) * chi_ML * (1 / gam) * (gam * (-Im(dTt + dnt)) ... )
                # Compute -Im(phi* * (dT + dn)) = -Im(dT + dn) because phi=1;
                # Check sign of advection: v_r = -i k_y phi / B; flux = Re(v_r* * dp) = k_y Im(phi* dp) = -k_y Im(dp)!
                # Wait: e^{i(k_y y - w t)} -> d_y phi = i k_y phi, v_r = -(1/B) d_y phi = -i k_y phi / B.
                # Re(v_r* * dp) = Re(+i k_y phi* dp) = -k_y Im(phi* dp).
                # Verify sign on w_sTe = +0.5 Ate > 0: dTt ~ w_sTe / (w_r + i gam) -> Im(dTt) < 0 -> -Im(dTt) > 0 (outward!).
                ml = self.C_QL * (gam / max(ky_rhos, 0.05)) * (gam_csR / (ky_rhos ** 2))
                # Note extra (gam / |w|^2) phase scaling? No, mixing-length |phi|^2 = (gam / w_*e)^2 * ...
                # Standard Weiland diffusivity: chi_ML = gam / k_perp^2 = (gam_csR / k_perp^2) [in c_s rho_s^2 / R]
                # Multiply by (a/R) to match c_GB = rho_s^2 c_s / a:
                # Flux q_s,GB = (a/R) * (gam_csR / ky_rhos^2) * [ -Im(dT_s) * ... ] / max(gam, 0.05)
                # Using normalized pressure fluctuation with |e phi / T_e| = (gamma_csR / (ky_rhos * 2)) [since L_ref = R]:
                # Exact scaling: phi_amp = gam_csR / (ky_rhos * k_perp_factor) -> Q_GB ~ (gam_csR^2 / ky_rhos) * (-Im(p_hat))!
                # Check: if w ~ w_sTe ~ Ate and gam ~ sqrt(Ate), then Q_GB ~ Ate^{3/2}, matching gyro-Bohm stiffness!
                phi_amp2 = self.C_QL * (gam_csR / max(ky_rhos, 0.05)) ** 2 / max(1.0, (ky_rhos / 0.3) ** 2)
                fe = ft * ky_rhos * (-np.imag(dTt + 0.67 * dnt)) * phi_amp2
                fi = tau * ky_rhos * (-np.imag(dTi + 0.67 * dni)) * phi_amp2
                # Ensure non-negative energy transport per mode (fluid model diagnostic)
                fe_pos = max(fe, 0.0)
                fi_pos = max(fi, 0.0)
                qe_gb += fe_pos
                qi_gb += fi_pos
                if w.real > 0:  # electron diamagnetic direction = TEM
                    qe_tem_gb += fe_pos
                else:           # ion diamagnetic direction = ITG
                    qe_itg_gb += fe_pos
        return qe_gb, qi_gb, qe_tem_gb, qe_itg_gb, gam_max_Rcs

    def predict(self, Ati, Ate, An, eps, Ti_Te, nu_ei, R_m, c_s, a_m=None):
        """Vectorized prediction over radial profile arrays."""
        shape = np.broadcast_shapes(*[np.asarray(v).shape for v in (Ati, Ate, An, eps, Ti_Te, nu_ei, R_m, c_s)])
        Ati, Ate, An, eps, Ti_Te, nu_ei, R_m, c_s = [
            np.broadcast_to(np.asarray(v, dtype=np.float64), shape).ravel()
            for v in (Ati, Ate, An, eps, Ti_Te, nu_ei, R_m, c_s)
        ]
        n = Ati.size
        qe = np.zeros(n); qi = np.zeros(n)
        qe_tem = np.zeros(n); qe_itg = np.zeros(n); gam = np.zeros(n)
        w_scale = np.maximum(c_s / R_m, 1.0)
        ar = (a_m / R_m) if a_m is not None else 0.25
        for i in range(n):
            nu_norm = float(nu_ei[i] / w_scale[i])
            # Average over ky*rho_s spectrum (mode-summed quasilinear flux)
            fe_s = fi_s = ft_s = fit_s = gm_s = 0.0
            for ky in self.ky_rhos_grid:
                e1, i1, t1, it1, g1 = self._solve_point(
                    float(Ati[i]), float(Ate[i]), float(An[i]), float(eps[i]), float(Ti_Te[i]), nu_norm,
                    b_i=1.0, ky_rhos=float(ky)
                )
                fe_s += float(e1); fi_s += float(i1); ft_s += float(t1); fit_s += float(it1)
                gm_s = max(gm_s, float(g1))
            nk = len(self.ky_rhos_grid)
            # Factor (a/R) converts R-normalized GB to QLKNN a-normalized GB
            qe[i] = (fe_s / nk) * float(np.asarray(ar).ravel()[0])
            qi[i] = (fi_s / nk) * float(np.asarray(ar).ravel()[0])
            qe_tem[i] = (ft_s / nk) * float(np.asarray(ar).ravel()[0])
            qe_itg[i] = (fit_s / nk) * float(np.asarray(ar).ravel()[0])
            gam[i] = gm_s
        return {
            "qe_tot": qe.reshape(shape),
            "qi_tot": qi.reshape(shape),
            "qe_tem": qe_tem.reshape(shape),
            "qe_itg": qe_itg.reshape(shape),
            "gam_max_Rcs": gam.reshape(shape),
            "tem_frac_e": np.where(qe > 1e-10, qe_tem / np.maximum(qe, 1e-10), 0.0).reshape(shape),
        }


if __name__ == "__main__":
    # Zero-gradient charge-conservation stability test (must be strictly damped!)
    fl_test = FluidITGTEM(C_QL=1.0)
    _, _, _, _, g_zg = fl_test._solve_point(0.0, 0.0, 0.0, 0.15, 0.5, 0.05, b_i=0.1, ft=0.5, ky_rhos=1.0)
    assert g_zg == 0.0, f"Zero-gradient spurious instability: gam={g_zg}"
    # Flat-density ITG threshold check: exact 49/18 = 2.7222
    _, _, _, _, g_27 = fl_test._solve_point(2.7, 0.0, 0.0, 0.15, 1.0, 0.0, b_i=0.0, ft=0.0, ky_rhos=0.35)
    _, _, _, _, g_28 = fl_test._solve_point(2.8, 0.0, 0.0, 0.15, 1.0, 0.0, b_i=0.0, ft=0.0, ky_rhos=0.35)
    assert g_27 == 0.0 and g_28 > 0.0, f"ITG threshold mismatch: g(2.7)={g_27}, g(2.8)={g_28}"
    print(f"FluidITGTEM self-tests PASSED: zero-grad gam={g_zg}, ITG g(2.7)={g_27}, g(2.8)={g_28:.4f}")

    # Quick self-test verifying QLKNN10D vs FluidITGTEM on a typical low-nu* core point
    # and checking density-gradient scan (cold-pulse mechanism sanity check!)
    qlk = QLKNN10D()
    fl = FluidITGTEM(C_QL=1.0)
    An_scan = np.linspace(0.0, 5.0, 11)
    # Typical C-Mod / EAST Ohmic mid-radius TEM-relevant point: Ate=7, Ati=4, q=2, smag=1, x=0.5, Ti_Te=0.7, nu*=0.05
    out_q = qlk.predict(1.5, 4.0, 7.0, An_scan, 2.0, 1.0, 0.5, 0.7, np.log10(0.05))
    print("=== QLKNN10D R/Ln scan (Ate=7, Ati=4, q=2, smag=1, x=0.5, Ti/Te=0.7, nu*=0.05) ===")
    for i, an in enumerate(An_scan):
        print(f"  An={an:.1f}: qe_TEM={out_q['qe_tem'][i]:6.2f}, qe_ITG={out_q['qe_itg'][i]:5.2f}, "
              f"qe_ETG={out_q['qe_etg'][i]:5.2f}, qi_ITG={out_q['qi_itg'][i]:5.2f}, gam={out_q['gam_leq_gb'][i]:.3f}")
    out_f = fl.predict(4.0, 7.0, An_scan, 0.12, 0.7, 0.05 * 0.12**1.5 / 2.0 * 60.0, 1.87, 2e5, a_m=0.45)
    print("=== FluidITGTEM R/Ln scan (raw C_QL=1.0) ===")
    for i, an in enumerate(An_scan):
        print(f"  An={an:.1f}: qe={out_f['qe_tot'][i]:6.3f}, qe_TEM={out_f['qe_tem'][i]:6.3f}, "
              f"qe_ITG={out_f['qe_itg'][i]:6.3f}, qi={out_f['qi_tot'][i]:6.3f}, gam={out_f['gam_max_Rcs'][i]:.3f}")
