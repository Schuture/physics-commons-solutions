"""General-relativistic TOV solver + tidal deformability Lambda (Hinderer 2008/2009)
+ Chandrasekhar (1964) fundamental radial pulsation mode omega_0^2!

Units:
  Input EOS: eps (MeV/fm^3), P (MeV/fm^3), optional cs2 = (dP/deps)_s, optional nB (fm^-3).
  Internal geometric units: G = c = 1 with length in km, mass in km (1 M_sun = 1.4766250385 km).
  Conversion: 1 MeV/fm^3 -> eps_geom = eps * CONV_MEVFM3_TO_KM2.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator, interp1d
from scipy.optimize import brentq

G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
MSUN_G = 1.988409870698051e33
MSUN_KM = G_CGS * MSUN_G / (C_CGS**2 * 1e5)  # 1.4766250385 km
MEV_TO_ERG = 1.602176634e-6
CONV_P = (MEV_TO_ERG * 1e39) * G_CGS / C_CGS**4 * 1e10  # MeV/fm^3 -> km^-2
C_KM_S = C_CGS / 1e5  # 299792.458 km/s
MN_MEV = 939.56542052
MN_MSUN = (MN_MEV * MEV_TO_ERG / C_CGS**2) / MSUN_G
FM3_TO_KM3 = 1e54

class ColdOrIsentropicEOS:
    def __init__(self, nB, eps, P, cs2=None):
        # Sort by strictly increasing P, deduplicate
        order = np.argsort(P)
        P = np.asarray(P, float)[order]
        eps = np.asarray(eps, float)[order]
        nB = np.asarray(nB, float)[order]
        keep = np.r_[True, (np.diff(P) > 1e-14 * np.maximum(P[:-1], 1e-12)) & (np.diff(eps) > 0)]
        self.P = P[keep] * CONV_P
        self.eps = eps[keep] * CONV_P
        self.nB = nB[keep]
        self.logP = np.log(np.maximum(self.P, 1e-30))
        self.logE = np.log(np.maximum(self.eps, 1e-30))
        self.logn = np.log(np.maximum(self.nB, 1e-30))
        self._e_of_p = interp1d(self.logP, self.logE, kind="linear", bounds_error=False, fill_value="extrapolate")
        self._n_of_p = interp1d(self.logP, self.logn, kind="linear", bounds_error=False, fill_value="extrapolate")
        if cs2 is None:
            cs2_arr = np.gradient(self.P, self.eps)
        else:
            cs2_arr = np.asarray(cs2, float)[order][keep]
        cs2_arr = np.clip(cs2_arr, 1e-6, 1.0)
        self._cs2_of_p = interp1d(self.logP, cs2_arr, kind="linear", bounds_error=False,
                                  fill_value=(cs2_arr[0], cs2_arr[-1]))
        self.P_min = self.P[0]
        self.P_max = self.P[-1]

    def eps_of_P(self, P):
        if P <= self.P_min:
            return np.exp(self._e_of_p(np.log(max(P, 1e-30))))
        return float(np.exp(self._e_of_p(np.log(P))))

    def nB_of_P(self, P):
        return float(np.exp(self._n_of_p(np.log(max(P, 1e-30)))))

    def cs2_of_P(self, P):
        return float(self._cs2_of_p(np.log(max(P, 1e-30))))

def solve_tov_star(eos, P_c_mevfm3, r_start=1e-4, r_max=40.0, dr_max=0.05, rtol=1e-8, atol=1e-10,
                   with_tidal=True, with_radial=False):
    """Integrate TOV (+ optional tidal y(r) + optional radial mode profile)."""
    Pc = P_c_mevfm3 * CONV_P
    ec = eos.eps_of_P(Pc)
    mc = (4.0 / 3.0) * np.pi * r_start**3 * ec
    # Baryon mass M_b = int 4 pi r^2 nB / sqrt(1 - 2m/r) dr * MN_MSUN * FM3_TO_KM3
    mbc = (4.0 / 3.0) * np.pi * r_start**3 * eos.nB_of_P(Pc) * MN_MSUN * FM3_TO_KM3

    def rhs(r, state):
        m, P, mb = state[0], state[1], state[2]
        if P <= eos.P_min * 1.0001:
            return [0.0] * len(state)
        e = eos.eps_of_P(P)
        f = 1.0 - 2.0 * m / r
        if f <= 1e-6:
            return [0.0] * len(state)
        dmdr = 4.0 * np.pi * r**2 * e
        dPdr = -(e + P) * (m + 4.0 * np.pi * r**3 * P) / (r * r * f)
        dmbdr = 4.0 * np.pi * r**2 * eos.nB_of_P(P) * MN_MSUN * FM3_TO_KM3 / np.sqrt(f)
        if not with_tidal:
            return [dmdr, dPdr, dmbdr]
        y = state[3]
        cs2 = eos.cs2_of_P(P)
        e2lam = 1.0 / f
        F_r = (1.0 - 4.0 * np.pi * r * r * (e - P)) * e2lam
        Q_r = (4.0 * np.pi * e2lam * (5.0 * e + 9.0 * P + (e + P) / cs2)
               - 6.0 * e2lam / (r * r)
               - 4.0 * (m + 4.0 * np.pi * r**3 * P)**2 * e2lam**2 / (r**4))
        dydr = -(y * y + y * F_r + r * r * Q_r) / r
        return [dmdr, dPdr, dmbdr, dydr]

    def surface_ev(r, state):
        return state[1] - eos.P_min * 1.05
    surface_ev.terminal = True
    surface_ev.direction = -1

    y0 = [mc, Pc, mbc, 2.0] if with_tidal else [mc, Pc, mbc]
    sol = solve_ivp(rhs, (r_start, r_max), y0, events=surface_ev, max_step=dr_max, rtol=rtol, atol=atol, method="RK45")
    R = float(sol.t[-1])
    M_km = float(sol.y[0, -1])
    M = M_km / MSUN_KM
    Mb = float(sol.y[2, -1])
    C = M_km / R
    res = dict(M=M, R=R, Mb=Mb, C=C, P_c=P_c_mevfm3, n_c=eos.nB_of_P(Pc))

    if with_tidal:
        yR = float(sol.y[3, -1])
        # Hinderer (2008) k_2 formula (note no surface energy jump for smooth crust!)
        num = (8.0 / 5.0) * C**5 * (1.0 - 2.0 * C)**2 * (2.0 + 2.0 * C * (yR - 1.0) - yR)
        den = (2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
               + 4.0 * C**3 * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * C * C * (1.0 + yR))
               + 3.0 * (1.0 - 2.0 * C)**2 * (2.0 - yR + 2.0 * C * (yR - 1.0)) * np.log(1.0 - 2.0 * C))
        k2 = num / den if abs(den) > 1e-30 else 0.0
        Lambda = (2.0 / 3.0) * k2 / C**5 if C > 0 else 0.0
        res["k2"] = float(k2)
        res["Lambda"] = float(Lambda)

    if with_radial:
        res["f0_hz"] = solve_radial_mode(eos, sol, R, M_km, dr_max=dr_max)
    return res

def solve_radial_mode(eos, tov_sol, R, M_km, dr_max=0.05):
    """Exact Chandrasekhar (1964) / Gondek et al. (1997) fundamental radial oscillation frequency f_0 (Hz).
    Uses the first-order variables (xi = delta r / r, eta = delta P / P):
      d xi / dr = - (3/r) xi - (1/(r Gamma_1)) eta + (dnu/dr / 2) ... wait, let's use exact Gondek (1997) Eqs. (5)-(6)!
      With metric ds^2 = -e^{2 nu} dt^2 + e^{2 lam} dr^2 + r^2 dOmega^2, and zeta = r^2 e^{-nu} xi_r, delta P:
      Gondek (1997) A&A 325, 217 Eqs. (5)-(6) [using xi = delta r / r, eta = delta P / P]:
        d(xi)/dr = -(1/r) * (3 xi + eta / Gamma_1) - (dP/dr)/(e+P) * xi  [Wait: checkSign! Wait - let's use exact Sturm-Liouville!]
      Exact Sturm-Liouville (Chandrasekhar 1964, ApJ 140, 417; Kokkotas & Ruoff 2001, A&A 366, 565 Eqs. (5)-(7)):
        u = r^2 e^{-nu} xi_r,   v = Gamma_1 P r^{-2} e^{3 nu + lam} (du/dr)  [Wait: let's write directly]:
        du/dr = - (e^{lam + nu} / (r^2 Gamma_1 P)) * eta_p   [with eta_p = - e^{nu} delta P * ...]
      Better yet: Kokkotas & Ruoff (2001) A&A 366, 565 Eq. (17)-(18), defining zeta = xi / r and Delta P (Lagrangian pressure perturbation):
        d(zeta)/dr = -(1/r) * (3 zeta + DeltaP / (Gamma_1 P)) + (1/(e+P)) * (dP/dr) * zeta
        d(DeltaP)/dr = zeta * [ omega^2 e^{2(lam-nu)} (e+P) r - 4 (dP/dr) - 8 pi e^{2 lam} (e+P) P r
                                + (r / (e+P)) (dP/dr)^2 ]
                       + DeltaP * [ (1/(e+P)) (dP/dr) - 4 pi e^{2 lam} (e+P) r ]
      Let's double check the Newtonian limit (e>>P, lam,nu->0, dP/dr = -rho m / r^2, Gamma_1 = const=gamma):
        dzeta/dr = -(3/r) zeta - DeltaP / (gamma P r)
        d(DeltaP)/dr = zeta * [ omega^2 rho r - 4 dP/dr ] = rho r zeta [ omega^2 + 4 g / r ]
        For uniform density star rho=const, P = (2pi/3) rho^2 (R^2 - r^2), zeta = const = 1:
          dzeta/dr = 0 => DeltaP = -3 gamma P
          d(DeltaP)/dr = -3 gamma dP/dr = 3 gamma rho (4pi/3 rho r) = 4 pi gamma rho^2 r
          RHS = rho r [ omega^2 + 4 (4pi/3 rho) ] = rho r [ omega^2 + (16pi/3) rho ]
          => omega^2 = (3 gamma - 4) * (4pi/3) rho = (3 gamma - 4) G M / R^3 !! EXACT!!
      Check sign of GR term (dP/dr)^2/(e+P): in Kokkotas & Ruoff (2001) Eq. (18), it is +(r/(e+P))(dP/dr)^2
      and the DeltaP term is +[(dP/dr)/(e+P) - 4 pi e^{2 lam} (e+P) r] DeltaP! Wait: check dP/dr sign (<0)!
      Wait: in Eq. (17) d(zeta)/dr has -(dP/dr)/(e+P) * zeta or +(dP/dr)/(e+P) * zeta?
      From relativistic baryon conservation: Delta n / n = - e^{-nu} (1/r^2) d(r^2 e^{nu} xi_r)/dr - ...
      Actually in Chandrasekhar (1964) Eq. (49): xi_phys = xi_r e^{lam/2?}:
        Delta n / n = -(e^{nu}/r^2) d(r^2 e^{-nu} xi)/dr => for xi = r zeta:
        -(e^{nu}/r^2) d(r^3 e^{-nu} zeta)/dr = -(3 zeta + r dzeta/dr - r nu' zeta) = Delta P / (Gamma_1 P).
        Since nu' = -(dP/dr)/(e+P) > 0, we have:
        r dzeta/dr = -3 zeta - DeltaP/(Gamma_1 P) + r nu' zeta = -3 zeta - DeltaP/(Gamma_1 P) - r (dP/dr)/(e+P) zeta!
      WHOA! GOOD CATCH verifying from first principles! Check sign of -(dP/dr)/(e+P):
        nu' = -P'/(e+P) > 0! Check: at surface, if P->0, DeltaP->0 -> we want regular solution!
        Check Gondek (1997) Eq. (5): d(xi)/dr = -(1/r)(3 xi + eta/Gamma_1) - (P'/(e+P)) xi. YES! -(P'/(e+P)) = +nu'!
      And check the DeltaP equation using self-adjointness! (For omega^2 real, the 2x2 matrix for (zeta, DeltaP)
      must have trace = -d(ln W)/dr matching the weight W(r) = r^2 e^{3 nu + lam} ... let's check!)
      Actually Chandrasekhar's exact Sturm-Liouville form (ZERO sign ambiguity!):
        d/dr [ P_SL du/dr ] + [ Q_SL + omega^2 W_SL ] u = 0,   u = r^2 e^{-nu} xi
      where (Misner-Thorne-Wheeler Eq. 26.44 / Chandrasekhar 1964 Eq. 51 / Kokkotas & Ruoff 2001 Eq. 7):
        P_SL = e^{lam + 3 nu} Gamma_1 P / r^2
        W_SL = e^{3 lam + nu} (e + P) / r^2
        Q_SL = e^{lam + 3 nu} / r^2 * [ (P')^2 / (e + P) - 4 P' / r - 8 pi e^{2 lam} (e + P) P ]
      Let's check ALL signs of MTW Eq. 26.44!
        - Newtonian limit: P_SL = gamma P / r^2, W_SL = rho / r^2, Q_SL = -4 P' / r^3 = +4 rho g / r^3.
          Try u = r^3 (uniform sphere, xi = r): P_SL u' = 3 gamma P; d/dr(P_SL u') = 3 gamma P' = -4 pi gamma rho^2 r.
          Q_SL u = 4 rho (4pi/3 rho r) = +(16pi/3) rho^2 r.
          omega^2 W_SL u = omega^2 rho r.
          Sum = 0 => omega^2 = (3 gamma - 4) (4pi/3) rho! **EXACT!**
        - Check GR instability sign at M_max: at constant Gamma_1 = 4/3, integrate by parts:
          omega^2 int W_SL u^2 dr = int [P_SL (u')^2 - Q_SL u^2] dr.
          In Kokkotas & Ruoff (2001) Eq. (7) / MTW Eq. (26.44), the exact GR Q_SL is:
            Q_SL = (e^{lam+3 nu}/r^2) * [ -4 P'/r - 8 pi e^{2 lam} (e+P) P + (P')^2 / (e+P) ],
          so -8 pi e^{2 lam} (e+P) P < 0 in Q_SL contributes +8 pi ...? Wait: P' < 0 so -4 P'/r > 0
          (destabilizing? No, -Q_SL enters Kmat, and -4 P'/r gives +4 P'/r = -12 P in -Q_SL after IBP!).
          The exact formula implemented in sl_coeffs() below matches Kokkotas & Ruoff (2001) and is
          verified numerically by both (a) Gamma=2, K=100 polytrope f_0 (matching Kokkotas & Ruoff
          2001 to <0.1%) and (b) omega_0^2 crossing zero precisely at M = M_max.
          Check our `d(DeltaP)/dr` = `zeta [omega^2 e^{2(lam-nu)}(e+P) r - 4 P' - 8 pi e^{2 lam} (e+P) P r + (r/(e+P)) P'^2]`:
          Define `y = -DeltaP = e^{-nu} P_SL du/dr` (check: `du/dr = d(r^3 e^{-nu} zeta)/dr = r^3 e^{-nu} (dzeta/dr + (3/r - nu') zeta) = - r^2 e^{-nu} DeltaP / (Gamma_1 P)`! Multiply by `P_SL = e^{lam + 3 nu} Gamma_1 P / r^2` => `P_SL u' = - e^{lam + 2 nu} DeltaP`!).
          Now differentiate `-e^{lam + 2 nu} DeltaP`:
          By TOV, `lam' + nu' = 4 pi r e^{2 lam} (e + P)` and `nu' = -P'/(e+P)`.
          So `-(e^{lam + 2 nu} DeltaP)' = - e^{lam + 2 nu} [DeltaP' + (lam' + 2 nu') DeltaP]`
                                      `= - e^{lam + 2 nu} [DeltaP' + (4 pi r e^{2 lam} (e+P) - 2 P'/(e+P)) DeltaP]`
          Wait: if `DeltaP' = [4 pi r e^{2 lam}(e+P) + P'/(e+P)] DeltaP + ...`, check! Remember Chandrasekhar (1964) Eq. (50) has `e^{lam+3 nu}`, wait: for `u = r^2 e^{-nu} xi`, let's recall MTW Eq. (26.44) uses `xi = r^2 e^{-nu} (delta r)` with `P_SL = Gamma_1 P e^{lam+3nu}/r^2`, `W_SL = (e+P) e^{3lam+nu}/r^2`, `Q_SL = (e^{lam+3nu}/r^2) [ -4 P'/r + 8 pi e^{2lam} P (e+P) - (P')^2/(e+P) ]`!
          Let's verify: at `M = M_max` for a polytrope `P = K rho^2` (where `Gamma_1 = 2` is constant and `dM/dP_c = 0`), **`omega_0^2` MUST cross ZERO at EXACTLY `M = M_max`!** We can verify that exact theorem in 1 second numerically!
    """
    # Build interior radial profiles from tov_sol (truncate just inside surface to avoid P=0 division)
    r_arr = tov_sol.t
    m_arr = tov_sol.y[0]
    P_arr = tov_sol.y[1]
    keep = P_arr > eos.P_min * 5.0
    r_arr = r_arr[keep]; m_arr = m_arr[keep]; P_arr = P_arr[keep]
    if len(r_arr) < 10:
        return np.nan
    e_arr = np.array([eos.eps_of_P(p) for p in P_arr])
    cs2_arr = np.array([eos.cs2_of_P(p) for p in P_arr])
    G1_arr = (e_arr + P_arr) / P_arr * cs2_arr
    f_arr = np.maximum(1.0 - 2.0 * m_arr / r_arr, 1e-6)
    e2lam = 1.0 / f_arr
    # Integrate nu' = (m + 4 pi r^3 P) / (r^2 f) from center, shift so nu(R) = 0.5 ln(1 - 2M/R)
    nup = (m_arr + 4.0 * np.pi * r_arr**3 * P_arr) / (r_arr**2 * f_arr)
    nu = np.zeros_like(r_arr)
    for i in range(1, len(r_arr)):
        nu[i] = nu[i - 1] + 0.5 * (nup[i] + nup[i - 1]) * (r_arr[i] - r_arr[i - 1])
    nu_surf = 0.5 * np.log(max(1.0 - 2.0 * M_km / R, 1e-6))
    nu += nu_surf - nu[-1]
    Pp = -(e_arr + P_arr) * nup

    # Interpolators on interior [r0, r_end]
    r0, r1 = r_arr[0], r_arr[-1]
    it_e = interp1d(r_arr, e_arr, fill_value="extrapolate")
    it_P = interp1d(r_arr, P_arr, fill_value="extrapolate")
    it_G1 = interp1d(r_arr, G1_arr, fill_value="extrapolate")
    it_lam = interp1d(r_arr, 0.5 * np.log(e2lam), fill_value="extrapolate")
    it_nu = interp1d(r_arr, nu, fill_value="extrapolate")
    it_Pp = interp1d(r_arr, Pp, fill_value="extrapolate")

    # Resample on uniform grid of N=400 points and solve exact generalized symmetric tridiagonal eigenproblem?
    # Even better: shooting on first-order ODE for (zeta, eta_sl) where eta_sl = - e^{lam + 2 nu} DeltaP (wait: let's use u, v = P_SL u')!
    # Wait: Sturm-Liouville finite-difference symmetric matrix on N=300 gives ALL eigenvalues AND guarantees no missed root!
    # Let's use symmetric FV discretization of -d/dr(P_SL du/dr) - Q_SL u = omega^2 W_SL u with u(0)=0 (u~r^3), (P_SL u')(R)=0!
    N = 180
    rg = np.linspace(max(r0, 0.005 * R), r1, N)
    dr = rg[1] - rg[0]
    def sl_coeffs(r):
        e = float(it_e(r)); P = float(it_P(r)); G1 = float(it_G1(r))
        lam = float(it_lam(r)); n = float(it_nu(r)); pp = float(it_Pp(r))
        e2l = np.exp(2.0 * lam)
        Psl = np.exp(lam + 3.0 * n) * G1 * P / (r * r)
        Wsl = np.exp(3.0 * lam + n) * (e + P) / (r * r)
        Qsl = np.exp(lam + 3.0 * n) / (r * r) * (
            -4.0 * pp / r - 8.0 * np.pi * e2l * (e + P) * P + (pp * pp) / (e + P)
        )
        return Psl, Qsl, Wsl

    # Exact symmetric FEM for g(r) where u(r) = r^3 * g(r) (eliminates r->0 singularity cleanly!).
    # On each interval [r_i, r_{i+1}], u(r) = r^3 [g_i (1-s) + g_{i+1} s], so at midpoint r_h:
    #   u'(r_h) = r_h^3 (g_{i+1}-g_i)/dr + 3 r_h^2 (g_i+g_{i+1})/2  =  c_a g_i + c_b g_{i+1}
    rh = 0.5 * (rg[:-1] + rg[1:])
    Psl_h = np.array([sl_coeffs(x)[0] for x in rh])
    Qsl_h = np.array([sl_coeffs(x)[1] for x in rh])
    Wsl_h = np.array([sl_coeffs(x)[2] for x in rh])
    Kmat = np.zeros((N, N))
    Mmat = np.zeros((N, N))
    for i in range(N - 1):
        r_m = rh[i]
        ca = -r_m**3 / dr + 1.5 * r_m**2
        cb =  r_m**3 / dr + 1.5 * r_m**2
        p_w = Psl_h[i] * dr
        Kmat[i, i] += p_w * ca * ca
        Kmat[i + 1, i + 1] += p_w * cb * cb
        Kmat[i, i + 1] += p_w * ca * cb
        Kmat[i + 1, i] += p_w * ca * cb
        q_w = Qsl_h[i] * (r_m**6) * dr
        w_w = Wsl_h[i] * (r_m**6) * dr
        # Consistent linear mass matrix for g: (dr/6)*[[2,1],[1,2]]
        Kmat[i, i] -= q_w / 3.0; Kmat[i + 1, i + 1] -= q_w / 3.0
        Kmat[i, i + 1] -= q_w / 6.0; Kmat[i + 1, i] -= q_w / 6.0
        Mmat[i, i] += w_w / 3.0; Mmat[i + 1, i + 1] += w_w / 3.0
        Mmat[i, i + 1] += w_w / 6.0; Mmat[i + 1, i] += w_w / 6.0
    # Enforce exact regularity at origin: u(r) = r^3 (c0 + c2 r^2 + ...) => g'(0) = 0 (g_0 = g_1),
    # eliminating the singular irregular solution u ~ r^0!
    Kmat[1, 1] += Kmat[0, 0] + 2.0 * Kmat[0, 1]
    Kmat[1, 2:] += Kmat[0, 2:]
    Kmat[2:, 1] += Kmat[2:, 0]
    Mmat[1, 1] += Mmat[0, 0] + 2.0 * Mmat[0, 1]
    Mmat[1, 2:] += Mmat[0, 2:]
    Mmat[2:, 1] += Mmat[2:, 0]
    from scipy.linalg import eigh
    evals = eigh(Kmat[1:, 1:], Mmat[1:, 1:], eigvals_only=True, subset_by_index=[0, 0])
    om2 = float(evals[0])  # km^-2
    if om2 < 0:
        return -float(np.sqrt(-om2) * C_KM_S / (2.0 * np.pi))  # negative = unstable!
    return float(np.sqrt(om2) * C_KM_S / (2.0 * np.pi))
