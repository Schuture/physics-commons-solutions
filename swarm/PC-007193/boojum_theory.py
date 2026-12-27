#!/usr/bin/env python3
"""Analytical boojum scaling, exact 1D radial CFL vortex ODE, and neutron-star estimates for PC-007193."""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import minimize_scalar

# 1. Exact 1D radial vortex ODE solver (solve_bvp, no unscaled L-BFGS-B stiffness):
#    Free energy per unit z: T = 2*pi * int_0^R r dr [ (1/(2 g_s^2))(da8/dr / r)^2 + K_Phi sum_c (f_c'^2 + q_c^2/r^2 f_c^2)
#                                                    + V - V_bulk ]
#    Note: for pure CFL (K0=0, eps=0) with mPhi2=-1, lam1=lam2=0.5: vPhi = 0.5, xi_Phi = 1/sqrt(2), lam_C = 1/(g_s*0.5) = 2/g_s.
#    Bogomolny ratio kappa_GL = lam_C / xi_Phi = 2*sqrt(2) / g_s => kappa_GL = 1/sqrt(2) at g_s = 4.0!

def solve_1d_cfl(gs=1.5, n1=1, n2=0, n3=0, R=30.0, Nr=600, lam1=0.5, lam2=0.5, KPhi=1.0):
    vP = np.sqrt(1.0 / (2.0 * (3 * lam1 + lam2)))
    is_ab = (n1 == n2 == n3)
    t8_1 = 1.0 / np.sqrt(3.0)
    t8_2 = -0.5 / np.sqrt(3.0)
    a8_inf = 0.0 if is_ab else -2.0 / np.sqrt(3.0)
    Vbulk = -3.0 * vP**2 + (9.0 * lam1 + 3.0 * lam2) * vP**4
    r_min = 0.005
    r_grid = np.geomspace(r_min, R, max(200, Nr))

    if is_ab:
        def ode_ab(r, y):
            f, fp = y
            fpp = -fp / r + f / (r * r) + (-1.0 + 2.0 * (3 * lam1 + lam2) * f * f) * f / KPhi
            return np.vstack([fp, fpp])

        def bc_ab(ya, yb):
            return np.array([ya[0] - r_min * ya[1], yb[0] - vP])

        y0 = np.vstack([vP * np.tanh(r_grid / 1.0), vP / (np.cosh(r_grid / 1.0)**2)])
        sol = solve_bvp(ode_ab, bc_ab, r_grid, y0, tol=1e-9, max_nodes=20000)
        r = sol.x
        F1 = sol.y[0]; F1p = sol.y[1]
        integrand = r * (3.0 * KPhi * (F1p**2 + (F1 / r)**2) - 3.0 * F1**2 + (9 * lam1 + 3 * lam2) * F1**4 - Vbulk)
        T = 2.0 * np.pi * np.trapezoid(integrand, r)
        tail_coeff = 6.0 * np.pi * KPhi * vP**2
        return T, tail_coeff, 0.0, float(F1[0]), float(F1[0]), bool(sol.success)

    def ode_na(r, y):
        f1, f1p, f2, f2p, a8, a8p = y
        S2 = f1 * f1 + 2.0 * f2 * f2
        q1 = n1 + t8_1 * a8
        q2 = n2 + t8_2 * a8
        f1pp = -f1p / r + (q1 * q1 / (r * r)) * f1 + (-1.0 + 2.0 * lam1 * S2 + 2.0 * lam2 * f1 * f1) * f1 / KPhi
        f2pp = -f2p / r + (q2 * q2 / (r * r)) * f2 + (-1.0 + 2.0 * lam1 * S2 + 2.0 * lam2 * f2 * f2) * f2 / KPhi
        a8pp = a8p / r + 2.0 * gs * gs * KPhi * (q1 * t8_1 * f1 * f1 + 2.0 * q2 * t8_2 * f2 * f2)
        return np.vstack([f1p, f1pp, f2p, f2pp, a8p, a8pp])

    def bc_na(ya, yb):
        return np.array([
            ya[0] - r_min * ya[1],
            ya[3],
            2.0 * ya[4] - r_min * ya[5],
            yb[0] - vP,
            yb[2] - vP,
            yb[5],
        ])

    y0 = np.vstack([
        vP * np.tanh(r_grid / 1.0),
        vP / np.cosh(r_grid / 1.0)**2,
        vP * (0.6 + 0.4 * np.tanh(r_grid / 1.5)),
        vP * 0.4 / (1.5 * np.cosh(r_grid / 1.5)**2),
        a8_inf * (1.0 - np.exp(-r_grid**2 / 4.0)),
        a8_inf * (r_grid / 2.0) * np.exp(-r_grid**2 / 4.0),
    ])
    sol = solve_bvp(ode_na, bc_na, r_grid, y0, tol=1e-9, max_nodes=40000)
    r = sol.x
    F1, F1p, F2, F2p, A8, A8p = sol.y
    S2 = F1 * F1 + 2.0 * F2 * F2
    S4 = F1**4 + 2.0 * F2**4
    q1 = n1 + t8_1 * A8
    q2 = n2 + t8_2 * A8
    integrand = r * (
        (A8p * A8p) / (2.0 * gs * gs * r * r)
        + KPhi * (F1p**2 + (q1 * F1 / r)**2 + 2.0 * F2p**2 + 2.0 * (q2 * F2 / r)**2)
        - S2 + lam1 * S2 * S2 + lam2 * S4 - Vbulk
    )
    T = 2.0 * np.pi * np.trapezoid(integrand, r)
    phi8 = 2.0 * np.pi * A8[-1] / gs
    tail_coeff = (2.0 * np.pi / 3.0) * KPhi * vP**2
    return T, tail_coeff, float(phi8), float(F1[0]), float(F2[0]), bool(sol.success)

print("=== 1D Radial Pure-CFL Vortex Tensions (R=30, lam1=lam2=0.5, vPhi=0.5, xi=0.707) ===")
for gs in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
    Tna, tc_na, p8, f10, f20, ok1 = solve_1d_cfl(gs, 1, 0, 0, R=30.0, Nr=600)
    Tab, tc_ab, _, _, _, ok2 = solve_1d_cfl(gs, 1, 1, 1, R=30.0, Nr=600)
    lamC = 2.0 / gs
    kappa = lamC / (1.0/np.sqrt(2.0))
    print(f"  gs={gs:3.1f} lamC={lamC:4.2f} kappaGL={kappa:4.2f} | T_NA={Tna:8.4f} (3*T_NA={3*Tna:8.4f}) | T_Ab={Tab:8.4f} | T_Ab/(3*T_NA)={Tab/(3*Tna):.4f} | g2(0)={f20:.4f} | p8_exact={-4*np.pi/(np.sqrt(3)*gs):.5f} num={p8:.5f}")

# Check exact core-energy excess E_core = T_NA - (2pi/3) vP^2 ln(R/xi)
print("\n=== Core-energy check: T_NA(R) - (2pi/3)*KPhi*vP^2 * ln(R) vs R ===")
for R in [15.0, 25.0, 40.0, 60.0]:
    Tna, tc, p8, _, _, _ = solve_1d_cfl(1.5, 1, 0, 0, R=R, Nr=int(R*20))
    print(f"  R={R:4.1f}: T_NA={Tna:.6f}, tc*ln(R)={tc*np.log(R):.6f}, T_NA - tc*ln(R) = {Tna - tc*np.log(R):.6f}")

# 2. Exact Nambu-Goto compact 3->3 boojum coefficient (Cipriani-Vinci-Nitta 2012 model):
#    3 non-Abelian vortices bending from y(0)=y0 (core cutoff) to y(H)=y_max (= R_v = d_v/sqrt(3))
#    Total energy (subtracting 3 straight vortices at y = y_max):
#      dE_booj = int_0^H dz [ 3 T_core (sqrt(1 + (dy/dz)^2) - 1) + 3 k_global ln(y_max / y(z)) ]
#    (Factor 3 in global interaction: 3 pairs (12),(23),(31), each with pairwise Global coeff 2*pi*(vP^2/3) = k_global,
#     since for a triplet at distance y, |grad(sum th_c/3)|^2 ~ 3*(1/9)*sum + 2*(1/9)*sum_{i<j}, giving 3*k_global*ln(d_v/y)!)
#    Wait! Check exact coefficient of 3 vortices at equilateral triangle of side s = sqrt(3) y:
#      At r >> y: combined winding = 3*(1/3) = 1 => E = 9 * (2pi/3) vP^2 ln(L/y) = 6pi vP^2 ln(L/y).
#      At y < r < L (far from individual cores): each vortex has (2pi/3) vP^2 ln(y/xi) => 3 * (2pi/3) vP^2 ln(y/xi).
#      Subtract 3 straight vortices at y = y_max:
#        dE_int(y) = [6pi vP^2 ln(L/y) + 2pi vP^2 ln(y/xi)] - [6pi vP^2 ln(L/y_max) + 2pi vP^2 ln(y_max/xi)]
#                  = 4pi vP^2 ln(y_max / y) !
#      Check! Each pair (i,j) contributes 2*(2pi/3) vP^2 ln(y_max/y) = (4pi/3) vP^2 ln(y_max/y), times 3 pairs = 4pi vP^2 ln(y_max/y)!
#    Use Beltrami (first integral) since L has no explicit z dependence!
#      H_B = y' dL/dy' - L = -3 T_core / sqrt(1 + y'^2) - 4pi vP^2 ln(y_max / y) = const = -3 T_core (at y=y_max where y'=0)!
#      => 3 T_core (1 - 1/sqrt(1 + y'^2)) = 4pi vP^2 ln(y_max / y) !
#    Define dimensionless ratio eta = (4pi vP^2) / (3 T_core) and u = y / y_max in [u_min, 1]!
#      Then sqrt(1 + y'^2) = 1 / (1 - eta ln(1/u))!
#      WAIT: that requires 1 - eta ln(1/u) > 0, i.e., for small u, the global repulsion dominates core tension
#      and curves the vortex until y' -> inf (a cusp where vortices run almost horizontally along the interface at z=0,
#      hitting the cutoff u_* = exp(-1/eta)!!).
#    Integrate analytically!
#      dE_booj / y_max = 3 T_core * int_{u_*}^{1} du * [ (sqrt(1+y'^2)-1) + eta ln(1/u) ] / y'
#      Since 1 - 1/sqrt(1+y'^2) = eta ln(1/u), let s(u) = eta ln(1/u) in [0, 1):
#        sqrt(1+y'^2) = 1/(1-s),  y' = sqrt(s(2-s)) / (1-s),
#        integrand = [ s/(1-s) + s ] * (1-s) / sqrt(s(2-s)) = s(2-s) / sqrt(s(2-s)) = sqrt(s(2-s)) !
#      OMG! EXACT CLOSED-FORM INTEGRAL!!
#        dE_booj / y_max = 3 T_core * int_{u_min}^{1} sqrt(eta ln(1/u) * (2 - eta ln(1/u))) du !
#        With y_max = d_v / sqrt(3): dE_booj = sqrt(3) T_core d_v * I(eta)!
from scipy.integrate import quad
print("\n=== Exact Beltrami Nambu-Goto Compact 3->3 Boojum Energy Coefficient ===")
print("  dE_booj(d_v) = alpha_booj * T_core * d_v  (exact scaling linear in d_v!)")
for eta in [0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 1.5]:
    u_min = max(1e-8, np.exp(-1.0 / eta))
    I_eta, _ = quad(lambda u: np.sqrt(max(0.0, eta*np.log(1.0/u)*(2.0 - eta*np.log(1.0/u)))), u_min, 1.0, limit=200)
    H_eta, _ = quad(lambda u: (1.0 - eta*np.log(1.0/u)) / np.sqrt(max(1e-16, eta*np.log(1.0/u)*(2.0 - eta*np.log(1.0/u)))), u_min, 1.0, limit=200)
    alpha = np.sqrt(3.0) * I_eta
    H_over_dv = H_eta / np.sqrt(3.0)
    print(f"  eta={eta:4.2f}: u_min={u_min:.3e}, H/d_v={H_over_dv:.4f}, alpha_booj = dE_booj/(T_core d_v) = {alpha:.4f}")

# 3. Quantitative neutron star comparison:
#    Parameters: mu_q = 450 MeV, Delta = 50 MeV, alpha_s = 0.7 -> g_s = sqrt(4 pi alpha_s) = 2.97,
#    alpha_em = 1/137 -> sin^2(theta_Q) = (4/3)*alpha_em/alpha_s = 0.0139.
#    Superfluid stiffness K_Phi v_Phi^2 ~ mu_q^2 / (9 pi^2) (weak-coupling Son-Stephanov / Iida-Baym: f_H^2 ~ mu_q^2/(4pi^2))
#    Actually Iida-Baym: rho_s = mu_q^2 / (3 pi^2) per flavor-pair -> v_s = 1/(2 mu_B r), E/L = (pi n_B / (4 mu_B)) ln(d_v/xi)
#    n_B = (2 mu_q^3) / (3 pi^2) * 3 / 3 = mu_q^3 / pi^2 => (pi/4)(mu_q^3/pi^2)/(3 mu_q) = mu_q^2 / (12 pi) ~ 5.4e3 MeV^2!
#    Wait: for NA vortex, (1/9) of Abelian => (1/9) * (9 * mu_q^2/(12 pi))? Check:
#      L_z / N_B = 1/2 => v = 1/(2 mu_B r) => rho_B = n_B * mu_B => E/L = int 2pi r dr (1/2) rho_B v^2 = (pi n_B / (4 mu_B)) ln(d_v/xi)
#      With n_B = (1/3) * 3*3 * (mu_q^3 / (3 pi^2)) = mu_q^3 / pi^2 and mu_B = 3 mu_q:
#      k_NA = pi * (mu_q^3 / pi^2) / (12 mu_q) = mu_q^2 / (12 pi)!
#    Check ratio of planar color-flux sheet energy vs compact 3->3 boojum energy at NS vortex spacing d_v!
print("\n=== Realistic Neutron-Star Scale Comparison (hbar=c=1) ===")
mu_q = 450.0   # MeV
Delta = 50.0   # MeV
alpha_s = 0.7
gs = np.sqrt(4.0 * np.pi * alpha_s)
xi = 1.0 / (2.0 * Delta)   # ~ 1/(100 MeV) ~ 2 fm (BCS coherence length ~ v_F/(pi Delta))
xi_fm = 197.3 / (np.pi * Delta)
lamC_fm = 197.3 / np.sqrt(2.0 * alpha_s / np.pi * mu_q**2) # gluon Meissner mass m_M ~ sqrt(g_s^2 mu_q^2 / (3 pi^2)) ~ sqrt(2 alpha_s / pi) mu_q
m_M = np.sqrt(gs**2 * mu_q**2 / (3.0 * np.pi**2))
lamC_MeVinv = 1.0 / m_M
# Check 2pi * KPhi * vPhi^2 / 3 = k_NA = mu_q^2 / (12 pi) => sqrt(KPhi) vPhi = sqrt(mu_q^2 / (8 pi^2)) = mu_q / (2 sqrt(2) pi)
vP_eff = mu_q / (2.0 * np.sqrt(2.0) * np.pi)
# Check m_A = g_s * vP_eff = gs * mu_q / (2 sqrt(2) pi) ~ 0.33 * mu_q (matches weak-coupling Meissner mass 0.3-0.5 mu_q up to O(1) factor!)
# Sheet energy for 3 vortices (r,g,b) at spacing d_v under strict color-flux exclusion (BC-D)
# in the sharp-interface London (strongly type-II, xi << lam_C) approximation:
#   E_sheet^London(d_v) = 3 * (Phi_8^2 / (4 pi lamC)) ln(d_v / xi) = (4 pi vP_eff / gs) ln(d_v / xi)
# (Finite-kappa_GL condensate suppression near the interface reduces the prefactor by an O(1) factor
# without altering the ln(d_v/xi) scaling; see planar_gl_sheet.py.)
c_sheet = 4.0 * np.pi * vP_eff / gs  # MeV (sharp London approximation, GL m_A)
# Compact 3->3 boojum energy (using T_core ~ 2*pi*vP_eff^2 * (1/3) * 1.5 + Phi_8^2/(8*pi*lamC^2)):
T_core_est = (mu_q**2 / (12.0 * np.pi)) * 2.0  # MeV^2 (order of magnitude core + magnetic energy per unit length)
# Exact numerator: 4*pi*v_{Phi,eff}^2 = 4*pi*(mu_q^2 / (8*pi^2)) = mu_q^2 / (2*pi) = 6 * k_NA
eta_ns = (mu_q**2 / (2.0 * np.pi)) / (3.0 * T_core_est)  # = 1.000
u_min = np.exp(-1.0 / eta_ns)
I_ns, _ = quad(lambda u: np.sqrt(max(0.0, eta_ns*np.log(1.0/u)*(2.0 - eta_ns*np.log(1.0/u)))), u_min, 1.0, limit=200)
alpha_ns = np.sqrt(3.0) * I_ns

print(f"  mu_q={mu_q} MeV, Delta={Delta} MeV, alpha_s={alpha_s}, gs={gs:.3f}")
print(f"  xi_BCS ~ {xi_fm:.2f} fm, lam_C ~ {197.3*lamC_MeVinv:.2f} fm, m_M ~ {m_M:.1f} MeV")
print(f"  c_sheet_London (per triplet, GL m_A={gs*vP_eff:.1f} MeV) = {c_sheet:.1f} MeV, c_sheet_London (weak m_M={m_M:.1f} MeV) = {(4*np.pi/gs**2)*m_M:.1f} MeV")
print(f"  eta_ns = {eta_ns:.3f}, alpha_booj = {alpha_ns:.4f}, T_core_est = {T_core_est:.0f} MeV^2")
for P_ms in [1.0, 10.0, 100.0, 1000.0]:
    Omega = 2*np.pi / (P_ms * 1e-3)  # rad/s
    # Feynman-Onsager vortex area density n_v = 2 Omega / kappa_had, kappa_had = h/(2 m_n) = pi hbar / m_n
    hbar = 1.0545718e-27  # erg s
    c = 2.99792458e10     # cm/s
    m_n = 939.565e6 * 1.6021766e-12 / c**2  # g
    kappa_had = np.pi * hbar / m_n  # cm^2/s
    n_v = 2.0 * Omega / kappa_had
    d_v_cm = 1.0 / np.sqrt(n_v)
    d_v_fm = d_v_cm * 1e13
    d_v_MeVinv = d_v_fm / 197.3
    ln_ratio = np.log(d_v_fm / xi_fm)
    E_sheet = c_sheet * ln_ratio # MeV (sharp London approximation)
    E_booj = alpha_ns * T_core_est * d_v_MeVinv # MeV
    print(f"  P={P_ms:6.1f} ms: d_v={d_v_cm:.2e} cm ({d_v_fm:.2e} fm), ln(d_v/xi)={ln_ratio:4.1f} | E_sheet_London={E_sheet:.1f} MeV | E_booj_compact={E_booj:.2e} MeV | ratio={E_booj/E_sheet:.2e}")
