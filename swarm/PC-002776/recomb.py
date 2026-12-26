"""Cosmological background, Peebles/Recfast 3-level-atom recombination, photon drag,
and coupled baryon temperature ODE in super-comoving coordinates (2312.11448 / 1805.05315).
"""
import math
import numpy as np

# Physical constants (CGS)
C_LIGHT = 2.99792458e10      # cm/s
K_B = 1.380649e-16           # erg/K
M_P = 1.67262192369e-24      # g
M_E = 9.1093837015e-28       # g
H_PLANCK = 6.62607015e-27    # erg s
SIGMA_T = 6.6524587321e-25   # cm^2
A_RAD = 7.56573325003e-15    # erg cm^-3 K^-4
G_NEWTON = 6.67430e-8        # cm^3 g^-1 s^-2
EV_TO_ERG = 1.602176634e-12
MPC_TO_CM = 3.08567758149e24
KPC_TO_CM = 3.08567758149e21

# Atomic hydrogen constants (Recfast)
E_ION_H = 13.598434 * EV_TO_ERG
E_LYA = 10.2042698 * EV_TO_ERG      # 3/4 * E_ion (accurate 121.5682 nm)
LAMBDA_LYA = 1.215682e-5            # cm
NU_LYA = C_LIGHT / LAMBDA_LYA
LAMBDA_2S = 8.22458                 # s^-1
CHI_HE1 = 24.587387 * EV_TO_ERG     # He I ionization energy


class CosmoBg:
    """Flat LambdaCDM background + super-comoving conversions (2312.11448 Eqs. 9-13)."""
    def __init__(self, h=0.67, omb_h2=0.0224, omc_h2=0.120, Yp=0.24, T0=2.7255, Neff=3.046):
        self.h = h
        self.H0 = 100.0 * h * 1e5 / MPC_TO_CM   # s^-1
        self.omb_h2 = omb_h2
        self.omc_h2 = omc_h2
        self.omm_h2 = omb_h2 + omc_h2
        self.Om = self.omm_h2 / h**2
        self.Ob = omb_h2 / h**2
        self.T0 = T0
        self.rho_g0 = A_RAD * T0**4             # erg/cm^3
        # Radiation energy density including massless neutrinos
        omr_g_h2 = (self.rho_g0 / C_LIGHT**2) / (3.0 * (100e5 / MPC_TO_CM)**2 / (8.0 * math.pi * G_NEWTON))
        self.omr_h2 = omr_g_h2 * (1.0 + 0.22710731766 * Neff)
        self.Or = self.omr_h2 / h**2
        self.OL = 1.0 - self.Om - self.Or
        self.Hm = self.H0 * math.sqrt(self.Om)  # matter-dom scale factor H(a) a^(3/2)
        self.Yp = Yp
        self.fHe = Yp / (4.0 * (1.0 - Yp))
        rho_c0 = 3.0 * self.H0**2 / (8.0 * math.pi * G_NEWTON)
        self.rho_b0 = self.Ob * rho_c0          # g/cm^3
        self.nH0 = (1.0 - Yp) * self.rho_b0 / M_P  # cm^-3
        # Photon drag prefactor: alpha_phys(z) = alpha_pre * x_e * (1+z)^4
        # Eq. (5) of 2312.11448 with c restored: (4/3) n_e sigma_T rho_g / (rho_b c)
        self.alpha_pre = (4.0 / 3.0) * (1.0 - Yp) * SIGMA_T * self.rho_g0 / (M_P * C_LIGHT)
        self.alpha_dim_pre = self.alpha_pre / self.Hm  # ~4.60e-6
        # Compton cooling prefactor in dT_b/dt = ... + comp_pre * (x_e / (1+fHe+x_e)) * (1+z)^4 * (Tg - Tb)
        self.comp_pre = (8.0 * SIGMA_T * self.rho_g0) / (3.0 * M_E * C_LIGHT)

    def H(self, z):
        zp1 = 1.0 + z
        return self.H0 * math.sqrt(self.Or * zp1**4 + self.Om * zp1**3 + self.OL)

    def H_tilde_ratio(self, z):
        """H_tilde(z) / H_m = a^(3/2) H(z) / H_m."""
        zp1 = 1.0 + z
        return math.sqrt(self.OL / (self.Om * zp1**3) + 1.0 + (self.Or / self.Om) * zp1)

    def dtau_dz(self, z):
        """d(tau)/dz < 0, where dtau = H_m * a^(-3/2) dt = -(H_m / (a^(3/2) H(z))) dln(1+z)."""
        return -1.0 / ((1.0 + z) * self.H_tilde_ratio(z))

    def alpha_dim(self, z, xe):
        """Dimensionless Compton drag alpha_tilde(z) / H_m."""
        return self.alpha_dim_pre * xe * (1.0 + z)**2.5

    def gamma_dim(self, z, xe):
        """Total linear velocity damping rate gamma(tau) = (alpha_tilde + H_tilde/2)/H_m."""
        return self.alpha_dim(z, xe) + 0.5 * self.H_tilde_ratio(z)

    def x_He_saha(self, z):
        """Singly ionized helium fraction n_HeII / n_H via Saha equilibrium (negligible below z~1800)."""
        if z < 1200.0:
            return 0.0
        T = self.T0 * (1.0 + z)
        nH = self.nH0 * (1.0 + z)**3
        # Approximate total electron fraction ~ 1 + x_He
        lam3 = (H_PLANCK**2 / (2.0 * math.pi * M_E * K_B * T))**1.5
        s = (4.0 / (nH * lam3)) * math.exp(-CHI_HE1 / (K_B * T)) if CHI_HE1 / (K_B * T) < 500 else 0.0
        if s <= 0.0:
            return 0.0
        # Solve x_He * (1 + x_He) / (fHe - x_He) = s
        b = 1.0 + s
        disc = max(0.0, b * b + 4.0 * s * self.fHe)
        return 0.5 * (-b + math.sqrt(disc))

    def peebles_rhs(self, z, xeH, Tb):
        """dx_eH / dt (s^-1) using Recfast-calibrated effective 3-level atom (F=1.14)."""
        Tg = self.T0 * (1.0 + z)
        nH = self.nH0 * (1.0 + z)**3
        xHe = self.x_He_saha(z)
        xe = max(xeH + xHe, 1e-12)
        t4 = max(Tb, 1.0) / 1e4
        # Pequignot et al. (1991) Case B coeff with Recfast fudge F=1.14
        aB = 1.14 * 4.309e-13 * (t4**(-0.6166)) / (1.0 + 0.6703 * (t4**0.5300))
        # Photoionization rate beta_B(Tb) (standard Recfast uses Tb in prefactor & Boltzmann factor)
        lam3 = (H_PLANCK**2 / (2.0 * math.pi * M_E * K_B * max(Tb, 1.0)))**1.5
        E_ion2 = E_ION_H - E_LYA
        arg = E_ion2 / (K_B * max(Tb, 1.0))
        betaB = aB * (1.0 / lam3) * math.exp(-arg) if arg < 500 else 0.0
        # Lyman-alpha Boltzmann factor from 2s/2p to 1s
        arg_lya = E_LYA / (K_B * max(Tb, 1.0))
        beta_boltz = math.exp(-arg_lya) if arg_lya < 500 else 0.0
        # Sobolev escape rate K_H * n_H * (1 - x_eH)
        Hz = self.H(z)
        K_H = (LAMBDA_LYA**3) / (8.0 * math.pi * Hz)
        n1s = max(nH * (1.0 - xeH), 1e-30)
        C_peebles = (1.0 + K_H * LAMBDA_2S * n1s) / (1.0 + K_H * (LAMBDA_2S + betaB) * n1s)
        # Note: in Recfast, beta_a in numerator uses beta_B * exp(-E_lya/kT) * (1 - x_eH)
        # Wait: exact detailed balance: n_e n_p alpha_B - n_1s * 4 * beta_B * exp(-E_lya/kT)
        # Check Saha: n_e n_p / n_1s = (1/lam3) exp(-E_ion/kT) -> factor 4?
        # g_2s=2, g_1s=2, g_e=2, g_p=1 -> (g_e g_p / g_1s) = 1; (g_2s/g_1s)=1 in Peebles Eq. (17):
        # dx_e/dt = C * (beta_B * exp(-h nu_a / kT) * (1-x_e) - alpha_B * n_H * x_e * x_eH)
        # Wait: check Recfast exact eq: g_2/g_1 = 4 for n=2 (2s+2p), beta_B already divides by 4 or not?
        # In Recfast: beta_B = alpha_B * (2pi m_e kT / h^2)^(3/2) * exp(-h nu_2s_c / kT) (factor 1 for 2s!),
        # and detailed balance for 2s: n_2s/n_1s = exp(-h nu_a/kT) (g_2s=g_1s=1),
        # so n_e n_p alpha_B - n_1s beta_B exp(-h nu_a/kT) = 0 at exact Saha! Check:
        # (n_e n_p / n_1s)_eq = (beta_B / alpha_B) * exp(-E_lya/kT) = (1/lam3) * exp(-E_ion/kT).
        # With spin weights: (g_e g_p / g_H1s) = (2*1)/2 = 1 -> EXACT (factor 1, NOT 4)!
        rate = C_peebles * (betaB * beta_boltz * (1.0 - xeH) - aB * nH * xe * xeH)
        return rate

    def step_recomb_thermal(self, z0, z1, xeH0, Tb0, eps_sc_avg):
        """Integrate (xeH, Tb) from z0 to z1 with constant super-comoving heating eps_sc_avg
        (sum of viscous + Ohmic dimensionless dissipation rates <nu|w|^2 + eta|j|^2> * u0^2).
        eps_sc_avg must be in physical super-comoving units (cm^2 s^-3):
            Gamma_phys(z) = a^(-11/2) * rho_b0 * eps_sc_avg.
        Returns (xeH1, Tb1, z_mid, xe_mid, gamma_avg).
        Uses sub-stepped stiff-safe RK2 / semi-implicit Compton update.
        """
        n_sub = max(8, int(abs(z0 - z1) / 2.0) + 1)
        zs = np.linspace(z0, z1, n_sub + 1)
        xeH = xeH0
        Tb = Tb0
        gamma_sum = 0.0
        tau_sum = 0.0
        for i in range(n_sub):
            za, zb = zs[i], zs[i + 1]
            zm = 0.5 * (za + zb)
            Hz = self.H(zm)
            dt = (za - zb) / ((1.0 + zm) * Hz)  # positive physical dt (s)
            dtau = dt * self.Hm * (1.0 + zm)**1.5
            xHe = self.x_He_saha(zm)
            xe = max(xeH + xHe, 1e-12)
            # Semi-implicit temperature update (exact for stiff Compton drag!)
            Tg_a = self.T0 * (1.0 + za)
            Tg_b = self.T0 * (1.0 + zb)
            Tg_m = 0.5 * (Tg_a + Tg_b)
            nH = self.nH0 * (1.0 + zm)**3
            denom = 1.0 + self.fHe + xe
            a_comp = self.comp_pre * (xe / denom) * (1.0 + zm)**4
            # Gamma_phys = (1+z)^(11/2) * rho_b0 * eps_sc_avg; 2 Gamma / (3 kB nH denom)
            # Note rho_b0 / nH0 = M_P / (1 - Yp)
            heat_K_s = (2.0 * eps_sc_avg * (1.0 + zm)**2.5 * M_P) / (3.0 * K_B * (1.0 - self.Yp) * denom)
            # Exact update for Tb using T_g(t) ≈ Tg_a + (Tg_b - Tg_a)*t/dt (eliminates step lag at high z!)
            lam = 2.0 * Hz + a_comp
            ex = math.exp(-lam * dt) if lam * dt < 500 else 0.0
            dTg_dt = (Tg_b - Tg_a) / dt
            c0 = a_comp * Tg_a + heat_K_s
            c1 = a_comp * dTg_dt
            if lam * dt < 1e-4:
                Tb_new = Tb * ex + (c0 + 0.5 * c1 * dt) * dt
            else:
                # integral_0^dt exp(-lam(dt-s)) (c0 + c1 s) ds
                # = (c0/lam)(1-ex) + (c1/lam^2)(lam*dt - 1 + ex)
                Tb_new = Tb * ex + (c0 / lam) * (1.0 - ex) + (c1 / (lam * lam)) * (lam * dt - 1.0 + ex)
            Tb_m = 0.5 * (Tb + Tb_new)
            # Semi-implicit ionization update: dx/dt = P(x) - D(x) * x
            # Use midpoint Newton/implicit step on xeH to handle high-z Saha stiffness
            def f_xe(x):
                return self.peebles_rhs(zm, x, Tb_m)
            # 2-step implicit Euler via secant/numerical derivative (super stable!)
            x_cur = xeH
            for _ in range(4):
                fv = f_xe(x_cur)
                eps_x = max(1e-8, 1e-5 * abs(x_cur) + 1e-9)
                fp = (f_xe(min(1.0, x_cur + eps_x)) - fv) / (min(1.0, x_cur + eps_x) - x_cur + 1e-30)
                dx = (x_cur - xeH - dt * fv) / (1.0 - dt * fp)
                x_cur = min(1.0, max(1e-10, x_cur - dx))
                if abs(dx) < 1e-11:
                    break
            # Accumulate average gamma over dtau
            xe_m = 0.5 * (xeH + x_cur) + xHe
            gamma_sum += self.gamma_dim(zm, xe_m) * dtau
            tau_sum += dtau
            xeH = x_cur
            Tb = Tb_new
        gamma_avg = gamma_sum / tau_sum if tau_sum > 0 else self.gamma_dim(0.5*(z0+z1), xeH + self.x_He_saha(0.5*(z0+z1)))
        return xeH, Tb, gamma_avg

    def build_tau_z_table(self, z_start=3000.0, z_end=100.0, n_pts=4001):
        """Precompute monotonic mapping tau(z) with tau(z_start)=0."""
        zs = np.linspace(z_start, z_end, n_pts)
        taus = np.zeros(n_pts)
        for i in range(1, n_pts):
            zm = 0.5 * (zs[i-1] + zs[i])
            taus[i] = taus[i-1] + (zs[i-1] - zs[i]) / ((1.0 + zm) * self.H_tilde_ratio(zm))
        return taus, zs

    def standard_history(self, z_start=3000.0, z_end=100.0, n_pts=1001):
        """Compute unheated standard recombination history (xeH, xe, Tb, gamma_dim)."""
        zs = np.linspace(z_start, z_end, n_pts)
        xeH = np.zeros(n_pts); xe = np.zeros(n_pts); Tb = np.zeros(n_pts)
        xeH[0] = 0.999999
        Tb[0] = self.T0 * (1.0 + z_start)
        xe[0] = xeH[0] + self.x_He_saha(z_start)
        for i in range(1, n_pts):
            xeH[i], Tb[i], _ = self.step_recomb_thermal(zs[i-1], zs[i], xeH[i-1], Tb[i-1], 0.0)
            xe[i] = xeH[i] + self.x_He_saha(zs[i])
        return zs, xeH, xe, Tb


if __name__ == "__main__":
    bg = CosmoBg()
    zs, xeH, xe, Tb = bg.standard_history(3000.0, 100.0, 581)
    taus, zs_t = bg.build_tau_z_table(3000.0, 100.0)
    print(f"Hm = {bg.Hm:.4e} s^-1, tau_tot(3000->100) = {taus[-1]:.5f}, dt_tilde = {taus[-1]/bg.Hm:.4e} s")
    print(f"alpha_dim_pre = {bg.alpha_dim_pre:.4e} (1805.05315 Eq.33: 4.6e-6)")
    print(f"rho_b0 = {bg.rho_b0:.4e} g/cm^3, rho_g0 = {bg.rho_g0:.4e} erg/cm^3, fHe = {bg.fHe:.5f}")
    for zq in [3000, 2000, 1500, 1200, 1100, 1000, 800, 600, 300, 100]:
        idx = int(np.argmin(np.abs(zs - zq)))
        Tg = bg.T0 * (1.0 + zs[idx])
        print(f"z={zs[idx]:6.1f} | x_eH={xeH[idx]:.5e} | x_e={xe[idx]:.5e} | Tb/Tg={Tb[idx]/Tg:.4f} | alpha_dim={bg.alpha_dim(zs[idx], xe[idx]):.4e}")
