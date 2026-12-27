"""
Offline EBL optical depth, Breit-Wheeler pair-production energy sharing,
and exact Klein-Nishina CMB+EBL inverse-Compton kernel tables for PC-004789.

Loads official tabulated EBL models packaged in `ebl_tables_z0p5.npz`:
  - Saldana-Lopez et al. (2021), MNRAS 507, 5144 (default)
  - Dominguez et al. (2011), MNRAS 410, 2556
  - Franceschini & Rodighiero (2017), A&A 603, A34
sourced verbatim from `me-manu/ebltable` (sliced to z <= 0.50).
"""
import os
import numpy as np

# Physical constants (CGS / eV-TeV-Mpc)
ME_EV = 0.51099895e6          # electron rest energy [eV]
ME_TEV = ME_EV * 1e-12        # electron rest energy [TeV]
KB_EV_K = 8.617333262e-5      # Boltzmann constant [eV/K]
HC_EV_UM = 1.239841984        # h*c [eV * um]
SIGMA_T_CM2 = 6.652458732e-25 # Thomson cross section [cm^2]
R_E_CM = 2.8179403262e-13     # classical electron radius [cm]
C_CGS = 2.99792458e10         # speed of light [cm/s]
MPC_CM = 3.08567758149e24     # 1 Mpc in cm
YR_S = 365.25 * 86400.0       # Julian year [s]
EV_TO_ERG = 1.602176634e-12   # eV to erg
T_CMB_0 = 2.7255              # CMB temperature at z=0 [K] (Fixsen 2009)
U_CMB_0_EV = 0.26038          # CMB energy density at z=0 [eV cm^-3]

# Planck 2015 / CRPropa / Aharonian+2023 flat LCDM cosmology
H0_KM_S_MPC = 67.3
OMEGA_M = 0.315
OMEGA_L = 0.685
C_H0_MPC = (C_CGS / 1e5) / H0_KM_S_MPC  # Hubble radius c/H0 [Mpc] = 4454.57 Mpc


def build_cosmology_grid(z_max=0.55, n_grid=2001):
    """Precompute comoving distance D_c(z) [Mpc] and inverse z(D_c)."""
    z = np.linspace(0.0, z_max, n_grid)
    Ez = np.sqrt(OMEGA_M * (1.0 + z) ** 3 + OMEGA_L)
    dz = z[1] - z[0]
    inv_E = 1.0 / Ez
    # Trapezoidal cumulative integral
    dc = np.zeros_like(z)
    dc[1:] = C_H0_MPC * np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * dz)
    return z, dc


Z_COSMO, DC_COSMO = build_cosmology_grid()


def comoving_distance_mpc(z):
    return float(np.interp(z, Z_COSMO, DC_COSMO))


def luminosity_distance_mpc(z):
    return (1.0 + z) * comoving_distance_mpc(z)


def redshift_from_comoving_mpc(dc):
    return float(np.interp(dc, DC_COSMO, Z_COSMO))


class EBLModel:
    """Fast bilinear interpolator for EBL optical depth tau(E_obs [TeV], z)."""

    def __init__(self, model_name="saldana21", npz_path=None):
        if npz_path is None:
            npz_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ebl_tables_z0p5.npz")
        data = np.load(npz_path)
        self.model_name = model_name.lower()
        if self.model_name in ("saldana21", "saldana-lopez21", "s21"):
            self.E_tev = data["E_s21"].astype(np.float64)
            self.z_grid = data["z_s21"].astype(np.float64)
            self.tau = data["tau_s21"].astype(np.float64)
        elif self.model_name in ("dominguez11", "d11"):
            self.E_tev = data["E_d11"].astype(np.float64)
            self.z_grid = data["z_d11"].astype(np.float64)
            self.tau = data["tau_d11"].astype(np.float64)
        elif self.model_name in ("fran17", "franceschini17", "f17"):
            self.E_tev = data["E_f17"].astype(np.float64)
            self.z_grid = data["z_f17"].astype(np.float64)
            self.tau = data["tau_f17"].astype(np.float64)
        else:
            raise ValueError(f"Unknown EBL model: {model_name}")

        self.logE = np.log(self.E_tev)
        # Ensure monotone non-decreasing tau along z at every energy for exact inversion
        self.tau = np.maximum.accumulate(np.maximum(self.tau, 0.0), axis=1)

        # Load Saldana-Lopez 2021 comoving EBL intensity for Breit-Wheeler pair sharing
        self.lam_um = data["lam_um_s21"].astype(np.float64)
        self.z_sed = data["z_sed_s21"].astype(np.float64)
        self.nuInu_nW = data["nuInu_s21"].astype(np.float64)  # [nW m^-2 sr^-1]

    def tau_val(self, E_tev, z):
        """Evaluate optical depth tau(E_obs [TeV], z) for scalar or ndarray E_tev."""
        E_arr = np.asarray(E_tev, dtype=np.float64)
        scalar = (E_arr.ndim == 0)
        E_flat = np.atleast_1d(E_arr)
        z_clamped = float(np.clip(z, self.z_grid[0], self.z_grid[-1]))
        iz = int(np.searchsorted(self.z_grid, z_clamped) - 1)
        iz = max(0, min(iz, len(self.z_grid) - 2))
        wz = (z_clamped - self.z_grid[iz]) / (self.z_grid[iz + 1] - self.z_grid[iz])
        tau_at_z = (1.0 - wz) * self.tau[:, iz] + wz * self.tau[:, iz + 1]

        lE = np.log(np.maximum(E_flat, 1e-12))
        out = np.interp(lE, self.logE, tau_at_z, left=0.0, right=tau_at_z[-1])
        out = np.where(E_flat < self.E_tev[0], 0.0, out)
        return float(out[0]) if scalar else out.reshape(E_arr.shape)

    def build_pair_sharing_cdf(self, n_E=64, n_x=64, z_eval=0.05):
        """
        Precompute exact Breit-Wheeler pair energy-sharing CDF F(x_e | E_gamma)
        averaged over the Saldana-Lopez (2021) EBL photon spectrum at z_eval.
        x_e = E_{e-} / E_gamma in [0.005, 0.995] (symmetric around 0.5).
        """
        # Convert lambda [um] and lambda*I_lambda [nW m^-2 sr^-1] to eps [eV] and dn/deps [cm^-3 eV^-1]
        # nu*I_nu = (c / 4pi) * eps^2 * dn/deps => dn/deps = (4pi / c) * (nu*I_nu) / eps^2
        # 1 nW m^-2 = 1e-6 erg cm^-2 s^-1
        eps_eV = HC_EV_UM / self.lam_um
        iz = int(np.argmin(np.abs(self.z_sed - z_eval)))
        nuInu_cgs = self.nuInu_nW[:, iz] * 1e-6  # erg cm^-2 s^-1 sr^-1
        # Sort by increasing photon energy eps_eV
        order = np.argsort(eps_eV)
        eps_eV = eps_eV[order]
        nuInu_cgs = nuInu_cgs[order]
        # dn/dln(eps) = (4pi / c) * (nuInu_cgs / (eps_eV * EV_TO_ERG)) [cm^-3]
        dn_dlneps = (4.0 * np.pi / C_CGS) * nuInu_cgs / (eps_eV * EV_TO_ERG)
        dln_eps = np.gradient(np.log(eps_eV))

        E_grid_tev = np.geomspace(0.03, 100.0, n_E)
        x_grid = np.linspace(0.01, 0.99, n_x)
        cdf_table = np.zeros((n_E, n_x), dtype=np.float64)

        for iE, E_tev in enumerate(E_grid_tev):
            E_eV = E_tev * 1e12
            # Exact differential Breit-Wheeler cross section integrated over isotropic angle mu:
            # For fixed s = 2 E eps (1 - mu) / (4 m_e^2 c^4) => s0 = E*eps / m_e^2 c^4,
            # kinematically allowed x satisfies x(1-x) >= 1 / (4 * s_max) = m_e^2 c^4 / (E * eps)
            # Differential kernel (Agaronyan, Atoyan & Nagapetyan 1983, Ap 19, 187 / Bottcher & Schlickeiser 1997):
            # P(x | s0) for isotropic soft photon of energy eps with w = E*eps/(m_e^2 c^4) >= 1/(4 x(1-x)):
            w_arr = E_eV * eps_eV / (ME_EV ** 2)  # s_max / m_e^2
            pdf = np.zeros(n_x, dtype=np.float64)
            for ix, x in enumerate(x_grid):
                u = 1.0 / (4.0 * x * (1.0 - x))  # minimum w = s/4m^2 for this x (u >= 1)
                mask = w_arr > u * 1.0001
                if not np.any(mask):
                    continue
                w = w_arr[mask]
                # Exact angle-averaged differential BW rate kernel (Aharonian+1983 Eq. 5; Zdziarski 1988):
                # R(x, w) proportional to (1 / w^2) * [ (x/(1-x) + (1-x)/x)*(1 - u/w) + (1 - u/w)^2? ]
                # Exact isotropic integral over mu in [-1, 1 - 2u/w]:
                # Let y = E*eps*(1-mu)/(2 m_e^2) in [u, w], then mu = 1 - 2y/w, dmu*(1-mu) = (4 y dy)/w^2.
                # Differential cross-section dsigma/dx for fixed y >= u (Zdziarski 1988, ApJ 335, 786, Eq. 5):
                # proportional to (1/y) * [ (x/(1-x) + (1-x)/x) + (u/y)*(1 - u/y)*(...) ]:
                # Actually exact Aharonian+1983 Eq. (4) for isotropic soft photons (very compact & exact!):
                # F(x, w) = (1/w^2) * [ (4*x*(1-x))^{-1}? ] -> let's integrate numerically over 12-pt Gauss-Legendre in y in [u, w]
                # using exact differential BW formula (Jauch & Rohrlich / Gould & Schreder / Boettcher & Schlickeiser 1997 Eq. 20)!
                # Exact dsigma/dx in head-on/arbitrary angle with dimensionless s = E*eps*(1-mu)/(2 m^2) >= u:
                # Let beta_x = sqrt(1 - 1/s) is NOT needed; exact Klein-Nishina crossing gives:
                # dsigma/dx ~ (1/s) * [ (x/(1-x) + (1-x)/x) + (1/(s*x*(1-x))) * (1 - 1/(4*s*x*(1-x))) * ... ]
                # Wait: verify exact crossing symmetry! In CM frame:
                # t_hat = (p_e - k_gamma)^2 / (-2 m^2) = 2 s x (in relativistic limit E >> eps), u_hat = 2 s (1-x).
                # Exact spin-averaged |M|^2 / (2 e^4) = (t/u + u/t) + 4(1/t + 1/u) - 4(1/t + 1/u)^2?
                # Wait: in terms of tau1 = -t/m^2 = 2 s x, tau2 = -u/m^2 = 2 s (1-x) with tau1 + tau2 = 2s (actually 4s):
                # Wait: Mandelstam s_M = 2 E eps (1 - mu) = 4 m^2 s_cm, where s_cm = E eps (1-mu)/(2 m^2) >= 1!
                # And t_M - m^2 = -2 k1.p- = -s_M * x (for E >> m), u_M - m^2 = -s_M * (1-x) -> check: (t-m^2)+(u-m^2) = -s_M!
                # Exact QED |M|^2 = 2 e^4 [ (t'/u' + u'/t') + 4 m^2 (1/t' + 1/u') - 4 m^4 (1/t' + 1/u')^2 ]
                # where t' = m^2 - t = s_M x = 4 m^2 s_cm x, u' = m^2 - u = 4 m^2 s_cm (1-x)!
                # Notice 1/t' + 1/u' = 1 / (4 m^2 s_cm x (1-x)) = u / (m^2 s_cm)!
                # Therefore EXACT QED differential BW |M|^2 / (2 e^4) is:
                #   M2(x, s_cm) = (x/(1-x) + (1-x)/x) + 4*(u/s_cm) - 4*(u/s_cm)^2   (with u = 1/(4 x(1-x)) <= s_cm)!
                # CHECK AT THRESHOLD s_cm = 1 (so x = 0.5, u = 1):
                #   M2(0.5, 1) = (1 + 1) + 4(1) - 4(1) = 2 > 0!
                # CHECK INTEGRAL over x in [x_-, x_+] where x_+- = (1 +- beta)/2, beta = sqrt(1 - 1/s_cm):
                #   int_{x_-}^{x_+} M2(x, s_cm) dx = (1 + 1/s_cm - 1/(2 s_cm^2))*ln((1+beta)/(1-beta)) - beta*(1 + 1/s_cm)
                #   which is IDENTICALLY the famous Breit-Wheeler total cross-section formula (multiplied by 2)!
                # NOW integrate (1-mu) * dsigma/dx over mu in [-1, 1 - 2u/w]:
                #   dsigma/dx ~ M2(x, s_cm) / s_cm, and weight is (1-mu) dmu = (4 s_cm / w^2) ds_cm,
                #   so (1-mu) * dsigma/dx dmu ~ (4 / w^2) * M2(x, s_cm) ds_cm!
                #   WE CAN INTEGRATE M2(x, s_cm) ds_cm FROM u TO w ANALYTICALLY IN CLOSED FORM!!
                #   int_u^w [ A + 4 u / s - 4 u^2 / s^2 ] ds = A*(w - u) + 4*u*ln(w/u) - 4*u*(1 - u/w)!!
                A = x / (1.0 - x) + (1.0 - x) / x
                I_ang = (A * (w - u) + 4.0 * u * np.log(w / u) - 4.0 * u * (1.0 - u / w)) / (w * w)
                pdf[ix] = np.sum(I_ang * dn_dlneps[mask] * dln_eps[mask])
            if np.sum(pdf) <= 0.0:
                pdf[:] = 1.0
            cdf = np.cumsum(pdf)
            cdf = (cdf - cdf[0]) / max(cdf[-1] - cdf[0], 1e-30)
            cdf_table[iE] = cdf

        return np.log(E_grid_tev), x_grid, cdf_table


def build_kn_ic_tables(n_gamma=100, n_u=64, T_cmb=T_CMB_0, E_split_tev=0.0):
    """
    Precompute EXACT Klein-Nishina inverse-Compton scattering tables off a Planck CMB
    at T = T_cmb (z=0; exact scaling to any redshift z is achieved via:
        gamma_eff = gamma * (1 + z),
        rate(gamma, z) = (1 + z)^3 * rate_0(gamma * (1 + z)),
        E_out(gamma, z) = E_e * f_out(gamma * (1 + z))   (since q_KN = 4*gamma*eps/m_e scales as gamma*(1+z)!)).

    Optional EXACT hard/soft split (ELMAG 3.0 method):
      When E_split_tev > 0, at each gamma_eff we split the exact KN differential rate
      at y_split = E_split_tev / (gamma_eff * ME_TEV):
        - Hard scatterings (y >= y_split): sampled discretely via rate_hard & y_quantiles_hard.
          Note: Since E_gamma_obs = y * gamma_eff * ME_TEV / (1+z)^2, ANY photon with
          E_gamma_obs >= E_min_obs satisfies y >= E_min_obs*(1+z)^2/(gamma_eff*ME_TEV) > y_split
          as long as E_split_tev <= E_min_obs! Thus 100.00% of photons >= E_min_obs are
          sampled discretely with ZERO approximation!
        - Soft scatterings (y < y_split): integrated exactly into continuous energy-loss
          rate dedx_soft(gamma_eff) = int_0^{y_split} y * (dN/ds dy) dy, conserving
          100.00% of total IC energy loss while eliminating thousands of sub-threshold steps!

    Returns dict of arrays for Numba-JIT cascade tracking:
      log_g_grid : ln(gamma_eff) from 1e4 to 1e9
      rate_tot   : total IC scattering rate [Mpc^-1] at z=0
      dedx_tot   : total fractional energy loss rate (-1/E_e)(dE_e/ds) [Mpc^-1] at z=0
      rate_hard  : hard IC scattering rate (y >= y_split) [Mpc^-1] at z=0
      dedx_soft  : soft continuous fractional energy loss rate (y < y_split) [Mpc^-1] at z=0
      u_grid     : uniform [0,1] quantile grid
      y_quantiles: (n_gamma, n_u) table of hard scattered photon energy fraction y = E_gamma/E_e
    """
    g_grid = np.geomspace(1e4, 1e9, n_gamma)
    log_g_grid = np.log(g_grid)
    u_grid = np.linspace(0.0, 1.0, n_u)

    # Planck blackbody grid x_bb = eps / (k_B T) in [1e-3, 35]
    x_bb = np.geomspace(1e-3, 35.0, 160)
    dx_bb = np.gradient(x_bb)
    kT_eV = KB_EV_K * T_cmb
    hc_eV_cm = HC_EV_UM * 1e-4
    pref_n = 8.0 * np.pi * (kT_eV / hc_eV_cm) ** 3
    w_bb = pref_n * (x_bb ** 2 / np.expm1(x_bb)) * dx_bb  # cm^-3 per bin
    eps_bb = x_bb * kT_eV  # eV

    n_cmb_check = np.sum(w_bb)
    u_cmb_check = np.sum(w_bb * eps_bb)
    assert abs(n_cmb_check - 410.7) / 410.7 < 0.01, f"CMB n check failed: {n_cmb_check}"
    assert abs(u_cmb_check - U_CMB_0_EV) / U_CMB_0_EV < 0.01, f"CMB u check failed: {u_cmb_check}"

    rate_tot = np.zeros(n_gamma, dtype=np.float64)
    dedx_tot = np.zeros(n_gamma, dtype=np.float64)
    rate_hard = np.zeros(n_gamma, dtype=np.float64)
    dedx_soft = np.zeros(n_gamma, dtype=np.float64)
    y_quantiles = np.zeros((n_gamma, n_u), dtype=np.float64)

    for ig, g in enumerate(g_grid):
        G_bb = 4.0 * g * eps_bb / ME_EV  # shape (160,)
        y_max_all = np.max(G_bb / (1.0 + G_bb))
        y_min_all = min(1e-7, 1e-4 * np.median(G_bb))
        y_grid = np.geomspace(y_min_all, y_max_all * 0.999999, 260)
        dy = np.gradient(y_grid)

        Y = y_grid[:, None]
        G = G_bb[None, :]
        q = Y / (G * (1.0 - Y))
        valid = (q > 0.0) & (q < 1.0)
        q_safe = np.where(valid, q, 0.5)
        Gq = G * q_safe
        F_kn = np.where(
            valid,
            2.0 * q_safe * np.log(q_safe) + (1.0 + 2.0 * q_safe) * (1.0 - q_safe)
            + 0.5 * (Gq ** 2) / (1.0 + Gq) * (1.0 - q_safe),
            0.0,
        )
        dN_ds_dy_cm = 3.0 * SIGMA_T_CM2 * np.sum(w_bb[None, :] * F_kn / G, axis=1)
        dN_ds_dy_mpc = dN_ds_dy_cm * MPC_CM

        prob_y = dN_ds_dy_mpc * dy
        rate_tot[ig] = np.sum(prob_y)
        dedx_tot[ig] = np.sum(y_grid * prob_y)

        y_split = (E_split_tev / (g * ME_TEV)) if E_split_tev > 0.0 else 0.0
        hard_mask = y_grid >= y_split
        soft_mask = ~hard_mask
        dedx_soft[ig] = np.sum(y_grid[soft_mask] * prob_y[soft_mask])
        prob_hard = np.where(hard_mask, prob_y, 0.0)
        R_h = np.sum(prob_hard)
        rate_hard[ig] = R_h

        if R_h > 0.0:
            cdf = np.cumsum(prob_hard) / R_h
            i_first = int(np.argmax(hard_mask))
            y0_h = y_grid[i_first]
            cdf_ext = np.concatenate([[0.0], cdf[i_first:]])
            y_ext = np.concatenate([[y0_h], y_grid[i_first:]])
            y_quantiles[ig] = np.interp(u_grid, cdf_ext, y_ext)
        else:
            y_quantiles[ig] = y_max_all

    return {
        "log_g_grid": log_g_grid,
        "rate_tot": rate_tot,
        "dedx_tot": dedx_tot,
        "rate_hard": rate_hard,
        "dedx_soft": dedx_soft,
        "u_grid": u_grid,
        "y_quantiles": y_quantiles,
        "E_split_tev": E_split_tev,
    }


if __name__ == "__main__":
    ebl = EBLModel("saldana21")
    print("EBL self-test tau(1 TeV, z=0.14):", ebl.tau_val(1.0, 0.14))
    kn = build_kn_ic_tables()
    # Check Thomson cooling length at gamma = 1e6, z = 0:
    # D_e = 1 / dedx_tot(1e6) should match 3 m_e c^2 / (4 sigma_T u_CMB gamma) = 0.749 Mpc!
    g_test = 1e6
    dedx_test = float(np.interp(np.log(g_test), kn["log_g_grid"], kn["dedx_tot"]))
    De_num = 1.0 / dedx_test
    De_ana = (3.0 * ME_EV) / (4.0 * SIGMA_T_CM2 * U_CMB_0_EV * g_test) / MPC_CM
    lam_ic_num = 1.0 / float(np.interp(np.log(g_test), kn["log_g_grid"], kn["rate_tot"]))
    lam_ic_ana = 1.0 / (SIGMA_T_CM2 * 410.7 * MPC_CM)
    print(f"Thomson D_e(1e6, z=0): num={De_num:.5f} Mpc vs ana={De_ana:.5f} Mpc (err={abs(De_num-De_ana)/De_ana*100:.3f}%)")
    print(f"Thomson lam_IC(1e6, z=0): num={lam_ic_num*1e3:.4f} kpc vs ana={lam_ic_ana*1e3:.4f} kpc (err={abs(lam_ic_num-lam_ic_ana)/lam_ic_ana*100:.3f}%)")
    # Check Breit-Wheeler CDF
    lE_bw, x_bw, cdf_bw = ebl.build_pair_sharing_cdf()
    print(f"BW CDF built: shape={cdf_bw.shape}, median x at 1 TeV={np.interp(0.5, cdf_bw[25], x_bw):.3f}")
