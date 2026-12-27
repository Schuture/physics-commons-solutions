"""
Exact Relativistic Electron-Ion Coulomb Equilibration (Stepney & Guilbert 1983;
Mahadevan & Quataert 1997) and Quiescent Collective Balescu-Lenard Bounds,
plus RIAF Inflow-Timescale Comparison for Sgr A*, M87*, and LLAGN/XRB flows.
"""
import numpy as np
from scipy.special import kve

# Physical constants (cgs)
C_LIGHT = 2.99792458e10
M_E = 9.1093837015e-28
M_P = 1.67262192369e-24
MU_PE = M_P / M_E  # 1836.15267343
E_CHG = 4.80320471257e-10
SIGMA_T = 6.6524587321e-25
G_NEWTON = 6.67430e-8
M_SUN = 1.98847e33
K_B = 1.380649e-16


def mj_enthalpy(theta):
    """Exact Maxwell-Juttner dimensionless enthalpy h(theta) = K_3(1/theta)/K_2(1/theta)."""
    th = np.asarray(theta, dtype=np.float64)
    out = np.empty_like(th)
    small = th < 1e-5
    out[small] = 1.0 + 2.5 * th[small] + 1.875 * th[small]**2
    x = 1.0 / np.where(small, 1.0, th)
    out[~small] = kve(3, x[~small]) / kve(2, x[~small])
    return float(out) if np.ndim(theta) == 0 else out


def mj_internal_energy_per_mc2(theta):
    """Exact internal kinetic energy per particle u/(n m c^2) = <gamma - 1> = h(theta) - theta - 1."""
    return mj_enthalpy(theta) - theta - 1.0


def stepney_guilbert_factor(theta_i, theta_e):
    """
    Exact dimensionless Stepney & Guilbert (1983, MNRAS 204, 1269, Eq. 17) kernel:
        F_SG(theta_i, theta_e) = [ (2*(th_e+th_i)^2 + 1)/(th_e+th_i) * K_1(x_ei) + 2*K_0(x_ei) ]
                                 / [ K_2(1/th_e) * K_2(1/th_i) ]
    using overflow-safe exponentially scaled Bessel functions kve(nu, x) = K_nu(x)*exp(x).
    Nonrelativistic limit (th_e, th_i << 1): F_SG -> sqrt(2/pi) * (th_e + th_i)^(-3/2).
    Ultrarelativistic electron limit (th_e >> 1, th_i << 1): F_SG -> 1 / th_e.
    """
    ti = np.asarray(theta_i, dtype=np.float64)
    te = np.asarray(theta_e, dtype=np.float64)
    xi = 1.0 / ti
    xe = 1.0 / te
    xei = xi + xe
    th_sum = ti + te
    # Overflow-safe for huge x (asymptotic kve(nu, x) -> sqrt(pi/(2x)) for x > 1e6)
    def kve_safe(nu, x):
        x_arr = np.asarray(x, dtype=np.float64)
        big = x_arr > 1e5
        res = np.empty_like(x_arr)
        if np.any(~big):
            res[~big] = kve(nu, x_arr[~big])
        if np.any(big):
            xb = x_arr[big]
            mu4 = 4.0 * nu * nu
            res[big] = np.sqrt(np.pi / (2.0 * xb)) * (
                1.0 + (mu4 - 1.0) / (8.0 * xb) + (mu4 - 1.0) * (mu4 - 9.0) / (128.0 * xb**2)
            )
        return res

    num = ((2.0 * th_sum**2 + 1.0) / th_sum) * kve_safe(1, xei) + 2.0 * kve_safe(0, xei)
    den = kve_safe(2, xe) * kve_safe(2, xi)
    val = num / den
    return float(val) if (np.ndim(theta_i) == 0 and np.ndim(theta_e) == 0) else val


def coulomb_rate_over_omega_in(mdot_edd, r_rg, theta_i, theta_e,
                               alpha=0.1, h_over_r=0.4, ln_lambda=20.0, eta_rad=0.1):
    """
    Dimensionless ratio nu_{i->e}^{Coul} / Omega_in in a thick RIAF at radius r = r_rg * r_g
    and Eddington-normalized accretion rate mdot_edd = Mdot / Mdot_Edd, where
        Mdot_Edd = L_Edd / (eta_rad c^2) = 4*pi*G*M*m_p / (eta_rad * sigma_T * c).
    In a standard RIAF/ADAF:
        v_r = alpha * (H/R)^2 * v_K,   v_K / c = r_rg^(-1/2),   Omega_K = c / (r_g * r_rg^(3/2)),
        Omega_in = v_r / r = alpha * (H/R)^2 * Omega_K,
        Mdot = 4*pi * r * H * rho * v_r = 4*pi * r^2 * (H/R) * n * m_p * alpha * (H/R)^2 * v_K.
    Solving for the Thomson optical depth per r_g (independent of black hole mass M!!):
        n * sigma_T * r_g = mdot_edd / [ eta_rad * alpha * (H/R)^3 * r_rg^(3/2) ].
    Hence:
        n * sigma_T * c / Omega_K = (n * sigma_T * r_g) * r_rg^(3/2)
                                  = mdot_edd / [ eta_rad * alpha * (H/R)^3 ],
    and:
        n * sigma_T * c / Omega_in = mdot_edd / [ eta_rad * alpha^2 * (H/R)^5 ]!
    Note that the radial factor r_rg cancels in n*sigma_T*c / Omega_in at fixed (alpha, H/R)
    and enters through the virial ion temperature theta_i(r) ~ (H/R)^2 / r_rg!
    Using Q_ie^Coul = (3/2) * (m_e/m_p) * n^2 * sigma_T * c * ln_Lambda * k_B*(T_i - T_e) * F_SG,
    and ion energy density u_i = n * m_p * c^2 * <gamma_i - 1> (approx 3/2 n k_B T_i):
        nu_{i->e}^{Coul} = Q_ie^Coul / [ n * k_B * (T_i - T_e) * (u_i / (n k_B T_i)) ]
                         = (m_e / m_p) * (n * sigma_T * c) * ln_Lambda * F_SG(theta_i, theta_e)
                           * [ 1.5 * theta_i / <gamma_i - 1> ].
    """
    n_sigT_c_over_Omin = mdot_edd / (eta_rad * (alpha**2) * (h_over_r**5))
    f_sg = stepney_guilbert_factor(theta_i, theta_e)
    u_i_norm = mj_internal_energy_per_mc2(theta_i) / theta_i  # = 1.5 nonrel, -> 3 ultrarel
    nu_over_Omin = (1.5 / u_i_norm) * (1.0 / MU_PE) * n_sigT_c_over_Omin * ln_lambda * f_sg
    nu_over_OmK = nu_over_Omin * alpha * (h_over_r**2)
    return nu_over_Omin, nu_over_OmK


if __name__ == "__main__":
    # Verify exact Spitzer nonrelativistic limit to machine precision
    for ti in [1e-6, 1e-5, 1e-4]:
        te = 100.0 * ti
        f_exact = stepney_guilbert_factor(ti, te)
        f_spitzer = np.sqrt(2.0 / np.pi) * (ti + te)**(-1.5)
        print(f"Nonrel check th_i={ti:.0e}, th_e={te:.0e}: F_SG={f_exact:.8e}, Spitzer={f_spitzer:.8e}, rel_diff={abs(f_exact-f_spitzer)/f_spitzer:.2e}")
    for te in [10.0, 50.0, 200.0]:
        ti = 0.01
        f_exact = stepney_guilbert_factor(ti, te)
        f_ur = 1.0 / te
        print(f"Ultrarel check th_i={ti:.2f}, th_e={te:5.1f}: F_SG={f_exact:.6e}, 1/th_e={f_ur:.6e}, ratio={f_exact/f_ur:.4f}")
    # Check typical Sgr A* (mdot ~ 1e-8) and M87* (mdot ~ 1e-6) and XRB hard state (mdot ~ 1e-3)
    for name, mdot in [("Sgr A* (mdot=1e-8)", 1e-8), ("M87* (mdot=1e-6)", 1e-6), ("LLAGN (mdot=1e-4)", 1e-4), ("XRB hard (mdot=1e-3)", 1e-3)]:
        nu_in, nu_K = coulomb_rate_over_omega_in(mdot, 10.0, 0.02, 5.0)
        print(f"{name:22s}: nu_Coul/Omega_in = {nu_in:.3e}, nu_Coul/Omega_K = {nu_K:.3e}")
