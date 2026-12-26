"""Inner-crust benchmark parameters taken directly from opened sources:
  - Seveso et al. (2016), arXiv:1408.4298, Table 1 (tab:negele; Negele-Vautherin 5 zones,
    Donati & Pizzochero 2004/2006 xi and E_p for beta=1 unpolarized and beta=3 polarized gaps)
  - Link & Levin (2022), arXiv:2208.11494 (citing Wlazlowski et al. 2016 DFT benchmark:
    rho = 3e13-7e13 g/cm^3, E_p ~ +4 MeV repulsive, force ~ 1 MeV/fm, range ~ 4 fm)
  - Larson & Link (1999), arXiv:astro-ph/9810441 (weak/strong T_q formulas, Lambda=3, l=50 fm)
  - Fujiwara et al. (2023/2024), arXiv:2308.16066 (T_q = 3.8e8 K at omega_0 = 1e20 s^-1)
"""
import numpy as np

# Fundamental constants (CODATA / exact)
HBAR_C = 197.3269804          # MeV fm
M_N = 939.5654205             # MeV
M_N_G = 1.674927498e-24       # g
K_B_MEV = 8.617333262e-11     # MeV / K
HBAR_S = 6.582119569e-22      # MeV s
HBAR2_2M = HBAR_C**2 / (2.0 * M_N)  # 20.721248 MeV fm^2
C_CM_S = 2.99792458e10        # cm / s


def negele_zones():
    """Return list of dicts for the 5 Negele-Vautherin inner-crust zones from arXiv:1408.4298 Table 1."""
    # f_free: approximate free-neutron fraction (approximate; total rho quoted in Seveso Table 1)
    # Note: we also expose entrainment/free-fraction scaling explicitly in sensitivity checks!
    raw = [
        # id, rho (g/cm3), A, Z, R_ws (fm), R_N (fm), xi_b1, xi_b3, Ep_b1, Ep_b3, f_free_approx
        (1, 1.5e12, 320, 40, 44.0, 6.0, 6.7, 20.0, +2.63, +0.21, 0.55),
        (2, 9.6e12, 1100, 50, 35.5, 6.7, 4.4, 13.0, +1.55, +0.29, 0.85),
        (3, 3.4e13, 1800, 50, 27.0, 7.3, 5.2, 15.4, -5.21, -2.74, 0.91),
        (4, 7.8e13, 1500, 40, 19.4, 6.7, 11.3, 33.5, -5.06, -0.72, 0.93),
        (5, 1.3e14, 982, 32, 13.8, 5.2, 38.8, 116.4, -0.35, -0.02, 0.95),
    ]
    out = []
    for z_id, rho, A, Z, Rws, Rn, xi1, xi3, Ep1, Ep3, f_free in raw:
        for beta, xi, Ep in [(1, xi1, Ep1), (3, xi3, Ep3)]:
            out.append(dict(
                name=f"NV-Z{z_id}-b{beta}",
                zone=z_id, beta=beta, rho=rho, A=A, Z=Z,
                R_ws=Rws, R_N=Rn, xi=xi, Ep_MeV=Ep,
                kind="IP" if Ep > 0 else "NP",
                f_free=f_free,
                # Simple cubic lattice cell side b_z = 2 R_ws (BCC unit cell side)
                b_z=2.0 * Rws,
                b_perp=2.0 * Rws,
                # Effective interaction range: benchmark xi_p = sqrt(xi^2 + R_N^2) vs xi
                xi_p=np.sqrt(xi**2 + Rn**2),
                xi_p_bare=xi,
                Lambda=3.0,
            ))
    return out


def wlazlowski_benchmarks():
    """TDDFT repulsive benchmarks from Link & Levin (2022) arXiv:2208.11494 citing Wlazlowski et al. (2016):
    average baryon density n_b = 0.02 - 0.04 fm^-3 (3e13 - 7e13 g/cm^3), repulsive E_p ~ +4 MeV,
    force ~ 1 MeV/fm over range ~ 4 fm.
    """
    return [
        dict(name="DFT-0.02", zone=3, beta=0, rho=3.4e13, n_b=0.02, R_ws=27.0, R_N=7.3, xi=4.0,
             Ep_MeV=+4.0, kind="IP", f_free=0.90, b_z=54.0, b_perp=54.0, xi_p=4.0, xi_p_bare=4.0, Lambda=3.0),
        dict(name="DFT-0.04", zone=4, beta=0, rho=6.7e13, n_b=0.04, R_ws=20.5, R_N=6.7, xi=4.0,
             Ep_MeV=+4.0, kind="IP", f_free=0.93, b_z=41.0, b_perp=41.0, xi_p=4.0, xi_p_bare=4.0, Lambda=3.0),
    ]


def derived_scales(p, use_bare_xi=False, Lambda_override=None, f_free_override=None, b_perp_factor=1.0):
    """Compute exact dimensionless parameters and physical energy/temperature/frequency scales."""
    Lam = p["Lambda"] if Lambda_override is None else Lambda_override
    ff = p["f_free"] if f_free_override is None else f_free_override
    n_s = p.get("n_b", (p["rho"] / M_N_G) * 1e-39) * ff  # fm^-3
    b_z = p["b_z"]
    b_perp = p["b_perp"] * b_perp_factor
    xi_p = p["xi_p_bare"] if use_bare_xi else p["xi_p"]
    Ep = abs(p["Ep_MeV"])

    # eps_v = rho_s kappa^2 Lambda / (4 pi) = (pi/2) n_s Lambda (hbar^2 / (2 m_n))
    eps_v = 0.5 * np.pi * n_s * Lam * HBAR2_2M        # MeV / fm
    E_star = eps_v * xi_p**2 / b_z                    # MeV
    gamma = Ep / E_star                               # dimensionless pinning-to-tension ratio
    hw_OmegaK = 0.5 * Lam * HBAR2_2M / b_z**2         # MeV
    Omega_K = hw_OmegaK / HBAR_S                      # s^-1
    T_OmegaK = hw_OmegaK / K_B_MEV                    # K
    T_K = 0.5 * (np.pi**2) * T_OmegaK                 # K: strong-pinning T_q = hbar*w_K/(2*k_B) at k=pi/b_z
    T_0K = (np.pi / 2.0) * T_OmegaK                   # K: Affleck T_0 for k=pi/b_z (= T_K / pi)
    Lambda_Q = np.pi * n_s * b_z * xi_p**2            # dimensionless inverse hbar: S_E/hbar = Lambda_Q * S_t
    # Sanity check: E_star / hw_OmegaK == Lambda_Q
    assert abs(E_star / hw_OmegaK - Lambda_Q) / Lambda_Q < 1e-12
    sigma_z = np.sqrt(p["xi"]**2 + p["R_N"]**2) / b_z
    b_perp_over_xip = b_perp / xi_p
    # Critical lag scale (for f_M = f_0 = Ep / (b_z xi_p)) at r_p = 10 km = 1e19 fm
    r_p_fm = 1e19
    # rho_s * kappa = pi * hbar * n_s
    # omega_0 = f_0 / (pi * hbar * n_s * r_p) = Ep / (pi * n_s * b_z * xi_p * r_p * hbar)
    omega_0_rad_s = Ep / (Lambda_Q * HBAR_S * (r_p_fm / xi_p))
    return dict(
        n_s=n_s, eps_v=eps_v, E_star=E_star, gamma=gamma,
        hw_OmegaK=hw_OmegaK, Omega_K=Omega_K, T_OmegaK=T_OmegaK,
        T_K=T_K, T_0K=T_0K, Lambda_Q=Lambda_Q,
        sigma_z=min(sigma_z, 0.5), sigma_z_raw=sigma_z,
        b_perp=b_perp, b_perp_over_xip=b_perp_over_xip,
        xi_p=xi_p, omega_0_rad_s=omega_0_rad_s,
    )


if __name__ == "__main__":
    print(f"{'Name':10s} {'kind':>4} {'n_s':>6} {'eps_v':>6} {'xip':>5} {'b/xip':>6} {'sigz':>5} {'gamma':>8} {'LamQ':>7} {'T_K(K)':>9} {'T_0K(K)':>9} {'w0(r/s)':>9}")
    for p in negele_zones() + wlazlowski_benchmarks():
        s = derived_scales(p)
        print(f"{p['name']:10s} {p['kind']:>4} {s['n_s']:6.4f} {s['eps_v']:6.3f} {s['xi_p']:5.1f} "
              f"{s['b_perp_over_xip']:6.2f} {s['sigma_z_raw']:5.2f} {s['gamma']:8.4g} {s['Lambda_Q']:7.1f} "
              f"{s['T_K']:9.2e} {s['T_0K']:9.2e} {s['omega_0_rad_s']:9.2e}")
    print("\nSame with bare xi_p = xi:")
    for p in negele_zones()[:8]:
        s = derived_scales(p, use_bare_xi=True)
        xip_s = f"xip={s['xi_p']:.1f}"
        bx_s = f"b/xip={s['b_perp_over_xip']:.1f}"
        print(f"{p['name']:10s} {p['kind']:>4} {xip_s:>9} {bx_s:>10} "
              f"gamma={s['gamma']:8.4g} LamQ={s['Lambda_Q']:7.1f} T_0K={s['T_0K']:8.2e}")
