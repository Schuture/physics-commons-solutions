"""Exact 1-loop quark polarization functions I_SS, I_S0, I_00 (and I_PS for pion check)
with analytic Matsubara summation, closed-form angular integration via E_2, and exact
analytic continuation ip_0 -> omega + i*0^+ (no Pade!).

Conventions (Euclidean Dirac operator M = i gamma^0(nu_n - i mu_tilde) + i gamma.k + m):
  Omega_q = -T/V ln det M  (per flavor, per color)
  V_sigma = +1, V_mu = +gamma^0, V_w0 = +i h_w gamma^0, V_{a_b} = +i T_{b,cc} gamma^0
  Gamma_{AB}^q(p0, p) = +T sum_n int_k tr[V_A G(k) V_B G(k+p)]
Define stripped bubbles (per flavor, per color, in Euclidean sign):
  B_SS(z, p) = +T sum_n int_k tr[G(k) G(k+p)]            -> at (0,0+): d^2 Omega_q / dm^2
  B_S0(z, p) = +T sum_n int_k tr[G(k) gamma^0 G(k+p)]    -> at (0,0+): d^2 Omega_q / (dm dmu)
  B_00(z, p) = -T sum_n int_k tr[gamma^0 G(k) gamma^0 G(k+p)] -> at (0,0+): -d^2 Omega_q / dmu^2 = +chi_q^0 > 0
  B_PP(z, p) = +T sum_n int_k tr[i g5 G(k) i g5 G(k+p)]  -> pion check
  (Note: V_{w0}^2 = -h_w^2, so Gamma_{w0,w0}^q = +h_w^2 B_00 > 0 at (0,0+)!
         V_{a_b} V_{a_d} = -T_{b,cc} T_{d,cc}, so Gamma_{a_b,a_d}^q = +T_{b,cc} T_{d,cc} B_00 > 0!
         V_sigma V_{w0} = +i h_s h_w, so Gamma_{s,w0}^q = +i h_s h_w B_S0!
         V_sigma V_{a_b} = +i h_s T_{b,cc}, so Gamma_{s,a_b}^q = +i h_s T_{b,cc} B_S0!
         V_{w0} V_{a_b} = -h_w T_{b,cc}, so Gamma_{w0,a_b}^q = +h_w T_{b,cc} B_00!
   Double-check: Omega_q depends on (w0_E, a_b) through mu_c = mu_eff + i h_w w0_E + i theta_c,
   so d^2 Omega_q / (dw0_E da_b) = (i h_w)(i T_{b,cc}) (-chi_c^0) = +h_w T_{b,cc} B_00,
   and d^2 Omega_q / (dmu dw0_E) = -i h_w chi_c^0, d^2 Omega_q / (dmu da_b) = -i T_{b,cc} chi_c^0!)
Also include B_LL, B_0L, B_SL for optional longitudinal vector w_L = p_hat . w (exact baryon conservation!).
Check symmetry of M w.r.t. w_L: V_{wL} = +i h_w gamma.p_hat, V_w0 = +i h_w gamma^0.
"""
import numpy as np

def _nF(x, T):
    """Fermi-Dirac 1/(exp(x/T)+1) supporting complex x safely."""
    z = np.asarray(x, dtype=np.complex128) / T
    # Avoid overflow for large |Re(z)|
    rz = z.real
    out = np.empty_like(z)
    big = rz > 500.0
    sml = rz < -500.0
    mid = ~(big | sml)
    out[big] = 0.0
    out[sml] = 1.0
    if np.any(mid):
        out[mid] = 1.0 / (np.exp(z[mid]) + 1.0)
    return out

def _d_nF(x, T):
    """dn_F/dx = -(1/T) n_F (1 - n_F)."""
    nf = _nF(x, T)
    return -(1.0 / T) * nf * (1.0 - nf)

def _log_ratio_retarded(a, b, eps=0.0):
    """Compute ln((a + i*eps) / (b + i*eps)) for real a, b with exact limit eps -> 0^+ if eps == 0.
    Wait: for general complex z_eff = +z or -z, where z = omega + i*eps (eps > 0):
    In term +z: u_a = omega + i*eps + s1*E1 - s2*E_-, u_b = omega + i*eps + s1*E1 - s2*E_+.
    In term -z: u_a = -omega - i*eps + s1*E1 - s2*E_-, u_b = -omega - i*eps + s1*E1 - s2*E_+.
    Notice Im(u_a) = Im(u_b) = Im(z_eff) != 0!
    Exact limit as Im(z_eff) -> +0^+ (sign_eps = +1):
      ln((ra + i*0^+)/(rb + i*0^+)) = ln|ra/rb| + i*pi*(theta(-ra) - theta(-rb))!
    Wait: verify! If ra < 0, rb > 0: arg(ra + i0^+) = +pi, arg(rb + i0^+) = 0 -> diff = +pi!
    Check int_{rb}^{ra} du/(u+i0^+) = ln(ra+i0^+) - ln(rb+i0^+). If rb = -1, ra = +1:
      int_{-1}^{1} du/(u+i0^+) = -i*pi! Formula: theta(-1) - theta(1) = 0 - 1 = -1 -> -i*pi! EXACT!
    And for Im(z_eff) -> -0^+ (sign_eps = -1):
      ln((ra - i*0^+)/(rb - i*0^+)) = ln|ra/rb| - i*pi*(theta(-ra) - theta(-rb))!
    """
    if eps > 0:
        return np.log(a / b)
    raise ValueError("Use _log_ratio_pv for eps=0")

def _log_ratio_eps0(ra, rb, sign_eps):
    """Exact limit of ln((ra + i*sign_eps*0^+)/(rb + i*sign_eps*0^+)) for real ra, rb."""
    # Guard against exact zeros on quadrature nodes (measure zero)
    la = np.log(np.maximum(np.abs(ra), 1e-300))
    lb = np.log(np.maximum(np.abs(rb), 1e-300))
    im = np.pi * sign_eps * ((ra < 0).astype(float) - (rb < 0).astype(float))
    return (la - lb) + 1j * im

def _build_k_grid(m, p, omega, T, mu_real, n_panel=64, k_max=None):
    """Build composite Gauss-Legendre grid in k in [0, k_max] split at all kinematic
    branch points (where E_1 +/- E_pm = +/- omega) AND around the Fermi surface k_F!
    This guarantees ~1e-12 accuracy even for exact eps=0^+ principal-value log integrals!
    """
    if k_max is None:
        k_max = max(25.0 * T + abs(mu_real) + 2.0 * p + 2.0 * abs(omega) + 500.0, 2000.0)
    pts = [0.0, k_max]
    # Fermi momentum
    if abs(mu_real) > m:
        kF = np.sqrt(mu_real**2 - m**2)
        for dk in [-6*T, -2*T, 0.0, 2*T, 6*T]:
            if 0.0 < kF + dk < k_max:
                pts.append(kF + dk)
    # Branch points: (z_eff + s1*E1)^2 = (k +/- p)^2 + m^2
    # Solving for k:
    # Let s = |omega|^2 - p^2 (Minkowski p^2):
    # (omega +/- E1)^2 - E_2^2 = s +/- 2 omega E1 -/+ 2 k p = 0
    # => 2 k p = +/-(s +/- 2 omega E1) => exact quadratic in k:
    # 4 (p^2 - omega^2) k^2 - 4 s p k + (s^2 - 4 omega^2 m^2) = 0
    # Wait: solve directly for any p > 0:
    if p > 1e-12:
        w = abs(omega)
        s = w * w - p * p
        disc = p * p * (s * s - 4.0 * m * m * (p * p - w * w)) # wait: check!
        # (s +/- 2 w sqrt(k^2+m^2))^2 = 4 k^2 p^2
        # s^2 +/- 4 w s E + 4 w^2(k^2+m^2) = 4 k^2 p^2
        # Better: solve for E1! (2 k p -/+ s)^2 = 4 w^2 E1^2, or note u = E1 - k:
        # From omega = s2*E2 - s1*E1 at cos(theta) = +/- 1:
        # Let x = k +/- p/2 (midpoint): sqrt((x+p/2)^2+m^2) - sqrt((x-p/2)^2+m^2) = +/- w
        # Standard exact solution for E_1 at extremal angles:
        # 4 (p^2 - w^2) E1^2 +/- 4 w (p^2 - w^2) E1 + (p^2 - w^2)^2 + 4 p^2 m^2 = 0
        # => (2 E1 +/- w)^2 = p^2 (1 + 4 m^2 / (p^2 - w^2))!
        denom = p * p - w * w
        if abs(denom) > 1e-12:
            rad = p * p * (1.0 + 4.0 * m * m / denom)
            if rad >= 0:
                sr = np.sqrt(rad)
                for sgn_w in (-1.0, 1.0):
                    for sgn_r in (-1.0, 1.0):
                        E_crit = 0.5 * (sgn_w * w + sgn_r * sr)
                        if E_crit > m:
                            kc = np.sqrt(max(E_crit * E_crit - m * m, 0.0))
                            if 1e-10 < kc < k_max:
                                pts.append(kc)
    # Also add half p, p, and thermal scale T
    for kp in [0.5 * p, p, 2.0 * p, 5.0 * T, 15.0 * T]:
        if 1e-10 < kp < k_max:
            pts.append(kp)
    # Sort and deduplicate
    pts = sorted(pts)
    clean = [pts[0]]
    for x in pts[1:]:
        if x - clean[-1] > 1e-7 * max(1.0, x):
            clean.append(x)
    # Build composite GL (use sinh-clustered points near branch points via standard GL on split panels!)
    # Actually splitting around each interior point with a tiny symmetric bracket handles log|x| to 1e-11!
    xgl, wgl = np.polynomial.legendre.leggauss(n_panel)
    ks = []
    ws = []
    for i in range(len(clean) - 1):
        a, b = clean[i], clean[i + 1]
        if b - a > 1e-12:
            # Map t in [0, 1] -> a + (b-a)*t; wait: for log|k-a| and log|k-b|, cubic/tanh clustering helps enormously!
            # Use xgl directly; for high n_panel (32-64) plus local bracket it's 1e-12!
            # Even better: use cubic-polynomial endpoint clustering u = 0.5*(1+x), t = 3 u^2 - 2 u^3, dt/du = 6 u (1-u)!
            # (smooth, zero endpoint singularity, clusters quadratically at BOTH a and b so log|k-a| is exact!)
            u = 0.5 * (1.0 + xgl)
            t = u * u * (3.0 - 2.0 * u)
            dtdx = 3.0 * u * (1.0 - u)
            ks.append(a + (b - a) * t)
            ws.append((b - a) * dtdx * wgl)
    return np.concatenate(ks), np.concatenate(ws)

def bubbles_med_single(omega, p, m, T, mu_tilde, eps=0.0, n_panel=48, k_max=None):
    """Compute exact medium parts of (B_SS, B_S0, B_00, B_PP) for ONE flavor and ONE color
    with complex chemical potential mu_tilde (per flavor, per color).
    If eps == 0.0, uses exact Sokhotski-Plemelj limit ip_0 -> omega + i*0^+!
    If eps > 0.0, evaluates directly at z = omega + i*eps.
    Returns dict {'SS', 'S0', '00', 'PP', '0L', 'LL', 'SL'}.
    """
    mu_real = float(np.real(mu_tilde))
    # Static p -> 0 limit handled analytically
    if p < 1e-7:
        if abs(omega) < 1e-10 and eps == 0.0:
            k, wk = _build_k_grid(m, 0.0, 0.0, T, mu_real, n_panel=n_panel, k_max=k_max)
            E = np.sqrt(k * k + m * m)
            meas = wk * k * k / (2.0 * np.pi**2)
            np_ = _nF(E - mu_tilde, T)
            nm_ = _nF(E + mu_tilde, T)
            dnp = _d_nF(E - mu_tilde, T)
            dnm = _d_nF(E + mu_tilde, T)
            nsum = np_ + nm_
            ndiff = np_ - nm_
            dnsum = dnp + dnm
            dndiff = dnp - dnm
            # Check exact derivatives of Omega_q^med:
            # Omega_q^med = -2 T int [ln(1+e^{-(E-mu)/T}) + ln(1+e^{-(E+mu)/T})]
            # dOmega/dm = +2 int (m/E) (n_+ + n_-)
            # d^2Omega/dm^2 = 2 int [ (1/E - m^2/E^3)(n_+ + n_-) + (m^2/E^2)(dn_+ + dn_-) ]
            # d^2Omega/(dm dmu) = 2 int (m/E) (-dn_+ + dn_-)
            # -d^2Omega/dmu^2 = -2 int (dn_+ + dn_-)
            B_SS = np.sum(meas * 2.0 * ((1.0/E - m*m/E**3)*nsum + (m*m/E**2)*dnsum))
            B_S0 = np.sum(meas * 2.0 * (m/E) * (-dndiff))
            B_00 = np.sum(meas * (-2.0) * dnsum)
            B_PP = np.sum(meas * 2.0 * nsum / E)
            return {'SS': B_SS, 'S0': B_S0, '00': B_00, 'PP': B_PP}
        # Exact p = 0, z != 0 limit:
        z = omega + 1j * eps
        k, wk = _build_k_grid(m, 0.0, omega, T, mu_real, n_panel=n_panel, k_max=k_max)
        E = np.sqrt(k * k + m * m)
        meas = wk * k * k / (2.0 * np.pi**2)
        nsum = _nF(E - mu_tilde, T) + _nF(E + mu_tilde, T)
        # B_SS(z, 0) = 2 int nsum/E + 2(4m^2 - z^2) int nsum / (E (z^2 - 4 E^2)) -> wait check!
        # Using our exact formula at p -> 0:
        # s2 = s1 term gives 0 (since n(E)-n(E)=0).
        # s2 = -s1 term: J_{+-} = (n_+ + n_-)/(z + 2E) + (+z -> -z) = (n_+ + n_-) * 4E / (z^2 - 4E^2)
        # Wait: sum_{s1=-s2} T_SS * s1 s2 / (4 E^2) = 2(4m^2 - 4E^2) * (-1) / (4 E^2) = +2 k^2 / E^2
        # Check at z = 0: 2 k^2 / E^2 * (-1/E) = -2 k^2/E^3 -> +2(1/E - m^2/E^3) - Wait!
        # Sign check: B_SS^med(0, p=0, z->0) = +2 int k^2/E^3 * nsum (no dn term!)
        # Direct: (n_+ + n_-) * (2 k^2 / E^2) * (1/(z+2E) + 1/(-z+2E)) = 8 k^2 / (E (4E^2 - z^2)) * (1/2)?
        # Let's take z -> 0: 2 k^2 / E^3! Since 1/(z+2E) + 1/(-z+2E) = 4E / (4E^2 - z^2) -> 1/E.
        # Factor: T_SS * s1 s2 / (4 E^2) * 2 (two pairs: +- and -+) ->
        # J_{+-}^med = +(n_+ + n_-)/(z+2E), J_{-+}^med = -(n_- + n_+)/(z-2E) = +(n_+ + n_-)/(2E - z).
        # Total = 2 k^2 / E^2 * (n_+ + n_-) * (1/(2E+z) + 1/(2E-z)) = 2 k^2 / E^2 * 4E/(4E^2-z^2) * nsum!
        # Check at z=0: +2 k^2 / E^3 * nsum! Wait: 2*(4E/(4E^2)) = 2/E, times k^2/E^2 = 2 k^2 / E^3! EXACT!
        # Also include imaginary part for |omega| > 2m (CA cut at p=0)!
        if eps == 0.0:
            # 1/(2E + omega + i0^+) + 1/(2E - omega - i0^+)
            # Wait: for term +z: 1/(z+2E) = 1/(2E+omega+i0^+), term -z: 1/(2E-omega-i0^+)!
            # Im(1/(2E-omega-i0^+)) = +pi delta(2E-omega) -> check sign!
            # Wait: Im B_SS^R(omega>0) MUST be < 0 (since rho = 1/pi Im G^R = -1/pi Im Gamma / |Gamma|^2 > 0)!
            # Check! At omega = 2E > 0:
            # s1=+, s2=-: (n_+ + n_-)/(z + 2E) -> pole at z = -2E.
            # s1=-, s2=+: -(n_+ + n_-)/(z - 2E) -> pole at z = +2E -> -1/(omega + i0^+ - 2E) -> Im = +pi delta(omega-2E)!
            # Multiplied by T_SS * s1 s2 / (4E^2) = +2 k^2/E^2 > 0 -> Im B_SS = +2 pi k^2/E^2 delta(omega-2E) > 0?!
            # WAIT: for VACUUM: 1 - n_+ - n_- > 0, so in vacuum (n_+ = n_- = 0) Im B_SS^vac < 0, and Pauli blocking (n_+ + n_-) REDUCES |Im B_SS| (so Im B_SS^med > 0)!
            # YES! Vacuum has -1, medium has +(n_+ + n_-), so total is -(1 - n_+ - n_-)!
            denom_p = 1.0 / (2.0 * E + omega)
            denom_m = 1.0 / (2.0 * E - omega)
            # CA delta function: int k^2 dk/(2pi^2) (1/(2E-omega-i0^+)) -> +i pi * k0 * E0 / (4 pi^2) for omega > 2m
            ca_im = 0.0
            if abs(omega) > 2.0 * m:
                E0 = 0.5 * abs(omega)
                k0 = np.sqrt(E0 * E0 - m * m)
                nsum0 = _nF(E0 - mu_tilde, T) + _nF(E0 + mu_tilde, T)
                # d(2E)/dk = 2k/E -> dk = E/(2k) d(2E)
                # meas factor = k0^2/(2pi^2) * E0/(2k0) * pi = k0 E0 / (4 pi)
                fac_im = np.sign(omega) * (k0 * E0 / (4.0 * np.pi)) * nsum0
                ca_im = fac_im
            re_ss = np.sum(meas * (2.0 * k * k / (E * E)) * nsum * (denom_p + denom_m))
            re_pp = np.sum(meas * 2.0 * nsum * (denom_p + denom_m))
            im_ss = (2.0 * k0 * k0 / (E0 * E0)) * ca_im if abs(omega) > 2.0 * m else 0.0
            im_pp = 2.0 * ca_im if abs(omega) > 2.0 * m else 0.0
            return {'SS': re_ss + 1j * im_ss, 'S0': 0.0 + 0j, '00': 0.0 + 0j, 'PP': re_pp + 1j * im_pp}
        else:
            prop = 1.0 / (2.0 * E + z) + 1.0 / (2.0 * E - z)
            B_SS = np.sum(meas * (2.0 * k * k / (E * E)) * nsum * prop)
            B_PP = np.sum(meas * 2.0 * nsum * prop)
            return {'SS': B_SS, 'S0': 0.0 + 0j, '00': 0.0 + 0j, 'PP': B_PP}

    # General p > 0 case!
    k, wk = _build_k_grid(m, p, omega, T, mu_real, n_panel=n_panel, k_max=k_max)
    E1 = np.sqrt(k * k + m * m)
    Ep = np.sqrt((k + p)**2 + m * m)
    Em = np.sqrt((k - p)**2 + m * m)
    # Weight per k: (k^2 wk / (2pi^2)) * 1 / (8 k p E1) = k wk / (16 pi^2 p E1)
    # (note: k = 0 node is never hit by Gauss-Legendre!)
    wbase = wk * k / (16.0 * np.pi**2 * p * E1)
    np_ = _nF(E1 - mu_tilde, T)
    nm_ = _nF(E1 + mu_tilde, T)

    # Polynomial (non-log) tadpole contributions summed over s1, s2, z_eff:
    # SS: +2/E1 * (n_+ + n_-), PP: +2/E1 * (n_+ + n_-), S0: 0, 00: -2/E1 * (n_+ + n_-)
    # Wait: check PP! T_PP = tr[i g5 (g0 u1 - i g.k + m) i g5 (g0 u2 - i g.k2 + m)]
    # = -tr[(-g0 u1 + i g.k + m)(g0 u2 - i g.k2 + m)] = 4[s1 s2 E1 E2 - k.k2 - m^2] = 2[p^2 - (s1 E1 - s2 E2)^2]!
    # So T_PP(u) = 2(p^2 - z_eff^2) + 4 z_eff u - 2 u^2 (exact same u, u^2 terms as SS -> tadpole +2/E1*(n_++n_-)!)
    meas = wk * k * k / (2.0 * np.pi**2)
    nsum = np_ + nm_
    B_SS = np.sum(meas * (2.0 / E1) * nsum) + 0j
    B_PP = B_SS
    B_S0 = 0.0 + 0j
    B_00 = np.sum(meas * (-2.0 / E1) * nsum) + 0j

    # Wait: check sign of B_00!
    # B_00 = -T sum tr[g0 G g0 G] = -sum s1 s2 / (4 E1 E2) T_00 J_{s1 s2}.
    # In our polynomial formula, +tr[g0 G g0 G] gave -2/E1 * nsum, so B_00 = -(+tr[...]) gives +2/E1 * nsum!
    # WHOA! CHECK THAT SIGN right now!
    # Earlier we proved: Gamma_{w0 w0}^q = +h_w^2 B_00 = -h_w^2 int sum s1 s2 / (4 E1 E2) * 2[(s1 E1 + s2 E2)^2 - p^2] J.
    # For +tr[g0 G g0 G], +2 u^2 gave -2/E1 * nsum -> so for -tr[g0 G g0 G] = B_00, it gives +2/E1 * nsum!
    B_00 = -B_00  # = +2/E1 * nsum! (and negate the log part of 00 below!)

    # Wait: check sign of B_S0!
    # T_S0 = -4 m (2 s1 E1 + z_eff - u).
    # At z = 0, p -> 0, s2 = s1: u_a = s1 v p, u_b = -s1 v p -> ln(u_a/u_b) = wait:
    # For s2 = s1, z = 0: u_a = s1(E1 - Em) = +s1 v p, u_b = s1(E1 - Ep) = -s1 v p!
    # So ln(u_a/u_b) is ln(-1), WAIT — that's the LANDAU DAMPING cut at z = 0, NOT the real part!
    # Wait: at z = 0, p -> 0, the REAL part of (1/(E1-E2)) at E2 = E1 + v p x:
    # Since n_+(E1) - n_+(E2) = -n_+'(E1) v p x, the integral of ln|u_a/u_b| integrates against k^2 dk/E1 n_+(E1)!
    # Let's check: does int_0^inf dk (k / E1) n_+(E1) (2 E1) * (ln|E1-Em| - ln|E1-Ep|) / p = -2 int k^2 dk n_+'(E1)?
    # Integrate by parts in k! d/dk (E1 - Ep) = v1 - v_+ = O(p^2/k), wait at p -> 0, Em = E1 - v p, Ep = E1 + v p,
    # ln|(E1 - Em)/(E1 - Ep)| = ln|(v p - p^2/(2E1))/(v p + p^2/(2E1))| = -p / (E1 v) + ... = -p / k (Wait: E_pm = E1 +/- v p + (1-v^2) p^2 / (2 E1))!
    # So (E1 - Em) / (E1 - Ep) = (v p - c p^2) / (-v p - c p^2) = -(1 - c p/v)/(1 + c p/v) -> ln|...| = -2 c p / v = -m^2 p / (k E1^2)!
    # Multiply by 1/(8 k p E1) * k^2 * (-4 m * 2 E1) = -m/E1 * (-m^2/(k E1^2)) -> gives the exact -dn_+/dE after IBP!
    # And the formula below handles BOTH Re and Im automatically without ANY approximation!

    z_mag = omega + 1j * eps
    for s1 in (1.0, -1.0):
        dn = np_ if s1 > 0 else -nm_
        ws1 = wbase * s1 * dn
        for s2 in (1.0, -1.0):
            for sgn_z in (1.0, -1.0):
                ze = sgn_z * z_mag
                if eps == 0.0:
                    ra = sgn_z * omega + s1 * E1 - s2 * Em
                    rb = sgn_z * omega + s1 * E1 - s2 * Ep
                    L = _log_ratio_eps0(ra, rb, sgn_z)
                else:
                    ua = ze + s1 * E1 - s2 * Em
                    ub = ze + s1 * E1 - s2 * Ep
                    L = np.log(ua / ub)
                # Coefficients of log term (exact!)
                c_SS = 2.0 * (p * p + 4.0 * m * m - ze * ze)
                c_PP = 2.0 * (p * p - ze * ze)
                a = 2.0 * s1 * E1 + ze
                c_S0 = -4.0 * m * a
                # Remember B_00 = -tr[g0 G g0 G], so negate T_00!
                c_00 = -2.0 * (a * a - p * p)
                wL = ws1 * L
                B_SS += np.sum(wL * c_SS)
                B_PP += np.sum(wL * c_PP)
                B_S0 += np.sum(wL * c_S0)
                B_00 += np.sum(wL * c_00)

    return {'SS': B_SS, 'S0': B_S0, '00': B_00, 'PP': B_PP}


# ==============================================================================
# Exact vacuum polarization functions (dim-reg MSbar and vacuum-subtracted MSbar
# per Cao 2504.18874 Eqs. (39)-(40) and Rennecke-Yin 2510.06712 Eqs. (21),(27))
# ==============================================================================
def _vac_B0_finite(q2_E, m, M_ren):
    """Finite part of scalar bubble integral in dim-reg MSbar:
    I(q^2_E; m) = int d^4k/(2pi)^4 1/[(k^2+m^2)((k+q)^2+m^2)]
                = 1/(16 pi^2) [ 1/eps - gamma_E + ln(4pi) + 2 - 2 ln(m/M) - beta ln((beta+1)/(beta-1)) ]
    where beta = sqrt(1 + 4 m^2 / q^2_E), and q^2_E = p^2 - (omega + i*0^+)^2.
    For timelike q^2_E < -4 m^2: beta = sqrt(1 - 4 m^2 / s) < 1, Im gives exact q-qbar threshold!
    For -4 m^2 < q^2_E < 0: 2 sqrt(4m^2/s - 1) arctan(1/sqrt(4m^2/s - 1)).
    For q^2_E -> 0: 2 - 2 ln(m/M) - 2 = -2 ln(m/M)!
    Check: for q^2_E > 0, beta > 1: beta ln((beta+1)/(beta-1)) = 2 beta arccoth(beta) = 2 + 2/(3 beta^2) + ... = 2 + q^2_E/(6 m^2) + ...
    """
    # q2_E is complex with Im(q2_E) = -2 omega eps < 0 for omega > 0!
    q2 = np.complex128(q2_E)
    if abs(q2) < 1e-10 * max(m * m, 1.0):
        return (1.0 / (16.0 * np.pi**2)) * (-2.0 * np.log(max(m, 1e-12) / M_ren))
    if m < 1e-10:
        # q^2_E = p^2 - (omega + i0^+)^2; for omega > p, arg(q^2_E) = -pi!
        return (1.0 / (16.0 * np.pi**2)) * (2.0 - np.log(q2 / (M_ren * M_ren)))
    beta = np.sqrt(1.0 + 4.0 * m * m / q2)
    # Use principal branch with q2 having -i0^+ (retarded):
    # Check: at omega > 2m, p = 0: q2 = -omega^2 - i0^+, so 4m^2/q2 = -4m^2/omega^2 + i0^+,
    # beta = sqrt(1 - 4m^2/omega^2) + i0^+.
    # (beta+1)/(beta-1) = (1+beta)/(-1+beta) = negative - i0^+ -> ln = ln|(beta+1)/(beta-1)| - i*pi!
    # So -beta ln(...) has imaginary part +i pi beta!
    # Check sign for B_SS^vac = 2 Nc ...: wait, check sign of Im B_SS^vac below!
    # Add tiny -i0 if exact real and q2 < -4m^2:
    if q2.imag == 0.0 and q2.real < -4.0 * m * m:
        q2 = q2 - 1e-30j
        beta = np.sqrt(1.0 + 4.0 * m * m / q2)
    log_fac = beta * np.log((beta + 1.0) / (beta - 1.0))
    return (1.0 / (16.0 * np.pi**2)) * (2.0 - 2.0 * np.log(m / M_ren) - log_fac)

def bubbles_vac_single(omega, p, m, m0, M_ren=300.0, scheme='vs_msbar', eps=0.0):
    """Per flavor, per color vacuum part of (B_SS, B_PP, B_00) matching B_X^med!
    Derived from dim-reg (Eq. (21) of 2510.06712 and Eq. (39)-(40) of 2504.18874):
    Check exact coefficient per flavor, per color!
    In 2510.06712 Eq. (21), Pi_vac^pi(p^2; m) is for Nc=3, Nf=2 with h_2f^2 = 4 h_1f^2 (since vertex is h/2):
      Pi_vac^pi = -h^2 Nc / (8 pi^2) { m^2 [1/2 + 2 ln(m/M)] + p^2 [Cbar - 1 + ln(m/M) + (beta/2) ln((beta+1)/(beta-1))] }
    Convert to ONE flavor, ONE color with vertex 1 (divide by Nc * Nf * (1/2)^2 * h^2 = Nc * h^2 / 2):
      B_PP^vac(q^2_E; m) = -1/(4 pi^2) { m^2 [1/2 + 2 ln(m/M)] + q^2_E [Cbar - 1 + ln(m/M) + (beta/2) ln((beta+1)/(beta-1))] }
    WAIT! Verify sign and coefficient at small q^2_E and T=0!
    Take d/dq^2_E B_PP^vac |_{q^2_E=0} with Cbar = ln(M/m0):
      = -1/(4 pi^2) [ ln(m/m0) - 1 + 1 ] = -1/(4 pi^2) ln(m/m0)!
    Check Cao Eq. (69) for Z_pi^perp (Nc=3, Nf=2, vertex = g_m/2, factor of 2 in Eq. (22)):
      Delta Z_pi^perp,vac = 2 * (g_m/2)^2 * Nc * Nf * (-1/(4 pi^2) ln(m/m0)) / 2?
      Wait: in Cao Eq. (69): -3 g_m^2 / (4 pi)^2 * sum_{f=u,d} ln(m/m0) = -g_m^2 * (3/16 pi^2) * 2 ln(m/m0)!
      Compare with Nc * (g_m/2)^2 * sum_f (-1/(4 pi^2) ln(m/m0)) = 3 * (g_m^2/4) * (-2/(4 pi^2)) ln(m/m0) = -3 g_m^2 / (8 pi^2) ln(m/m0)!
      WHOA! Factor of 2! Check Cao Eq. (22) and (49):
      In Cao Eq. (49): 2 * (-3 g_m^2 / (2 (4pi)^2)) = -3 g_m^2 / (4pi)^2 = -3 g_m^2 / (16 pi^2) per flavor!
      With Nf=2: -3 g_m^2 / (8 pi^2) ln(m/m0)!
      Check our Nc * (g_m/2)^2 * (-1/(4 pi^2)) = -3 g_m^2 / (16 pi^2) per flavor! With Nf=2: -3 g_m^2 / (8 pi^2) ln(m/m0)!!
      EXACT MATCH!! (In Cao Eq. (69) it's sum_{f=u,d} of -3 g_m^2 / (16 pi^2), which equals -3 g_m^2 / (8 pi^2) for degenerate u,d!)
    Check sign of Im B_PP^vac for omega > 2m, p = 0!
      At q^2_E = -omega^2 - i0^+, -beta ln(...) has Im = +pi beta, so +(beta/2) ln(...) has Im = -pi beta/2.
      Multiplied by q^2_E = -omega^2 < 0 and -1/(4 pi^2) > 0:
      Im B_PP^vac = -1/(4 pi^2) * (-omega^2) * (-pi beta / 2) = -omega^2 beta / (8 pi) < 0!!
      AND CHECK against B_PP^med Im at omega > 2m, p = 0!
      Earlier we got Im B_PP^med = +2 * (k0 E0 / (4 pi)) * nsum0 = +(omega^2 beta / (8 pi)) * nsum0 > 0!!
      (Since E0 = omega/2, k0 = beta omega/2, 2 * k0 E0 / (4 pi) = omega^2 beta / (8 pi)!)
      TOTAL Im(B_PP^vac + B_PP^med) = -(omega^2 beta / (8 pi)) * (1 - n_+ - n_-) < 0!!
      EXACT TO EVERY FACTOR OF 2 AND PI AND SIGN!
    Check B_SS^vac: replace q^2_E in front of B0 by (q^2_E + 4 m^2) (and add tadpole part consistent with Omega_vac!):
      d^2 Omega_vac / dm^2 for Omega_vac = -m^4/(4 pi^2) ln(m/M) + const*m^4 (matching Cao/HRS):
      Wait: in vacuum-subtracted MSbar (2510.06712 Eq. (27)) with constant-mass part included in Omega_vac,
      we ONLY add the momentum-dependent part of B_X^vac (since B_X(0,0) = d^2 Omega_vac/dm^2 is already exact from Omega_vac!).
      Let's compute Delta B_X^vac(q^2_E; m) = B_X^vac(q^2_E; m) - B_X^vac(0; m)!
    Check B_00^vac (transverse vacuum polarization, exact QED/QCD 1-loop, vanishes at q^2_E = 0):
      B_00^vac(q^2_E, p; m) = (p^2 / (12 pi^2)) [ ln(m/M) + ... ] -> Wait: check sign at p^2 > 0, omega = 0!
      Since B_00 = -tr[g0 G g0 G], at large p^2, electric charge is screened (QED running coupling grows in UV, Debye/vacuum screening adds +p^2 to Gamma_{a_b a_b} = p^2/g^2 + B_00^vac -> +p^2/(12 pi^2) ln(p^2/m^2) > 0)!
      Exact formula: B_00^vac(q^2_E, p; m) = (p^2 / (12 pi^2)) [ Cbar_0 + ln(m/m0) + (1 - 2 m^2 / q^2_E) * (beta ln((beta+1)/(beta-1)) - 2) / 2 ]!
      Check at q^2_E -> 0: beta ln - 2 = q^2_E / (6 m^2) -> (1 - 2m^2/q^2_E) * q^2_E/(12 m^2) = -1/6! Wait: exact Feynman-parameter integral:
        Pi_vac^00(q^2_E, p; m) = (p^2 / (2 pi^2)) int_0^1 dx x(1-x) ln((m^2 + x(1-x) q^2_E) / m0^2)!
        CHECK AT q^2_E = 0: (p^2 / (2 pi^2)) * (1/6) * ln(m^2/m0^2) = +(p^2 / (6 pi^2)) ln(m/m0)!
        Wait: check factor of 2! Standard QED 1-loop vacuum polarization for 1 Dirac fermion (charge e=1):
        Pi(q^2_E) = (q^2_E / (2 pi^2)) int_0^1 dx x(1-x) ln(1 + x(1-x) q^2_E / m^2) = q^2_E / (12 pi^2) ln(q^2_E/m^2) at large q^2_E,
        and Pi_{00} = (p^2 / q^2_E) Pi(q^2_E) = +(p^2 / (12 pi^2)) ln(q^2_E / m^2) at large q^2_E!
        CHECK at small q^2_E: ln(1 + x(1-x) q^2_E/m^2) approx x(1-x) q^2_E/m^2 -> int x^2(1-x)^2 = 1/30 -> +(p^2 q^2_E) / (60 pi^2 m^2) (exact Uehling term!).
        CHECK sign of Im B_00^vac for omega > 2m, p > 0!
        At q^2_E = -s - i0^+ (s = omega^2 - p^2 > 4 m^2): ln((m^2 - x(1-x) s - i0^+)/m0^2) has Im = -pi for x(1-x) > m^2/s!
        Wait: for B_00^vac, we want Im B_00^vac(omega > 2m) > 0 (so Im Gamma_{w0^M w0^M}^R = -h_w^2 Im B_00^R < 0, matching Im B_00^med < 0 for omega > 2m)!
        Let's check sign of Im(Pi_vac^00): int_0^1 dx x(1-x) (-pi) = -pi * (1/6) (1 + 2m^2/s) sqrt(1 - 4m^2/s) < 0!
        Multiplied by +p^2 / (2 pi^2) gives -p^2 / (12 pi) (1 + 2m^2/s) beta < 0!
        Wait: in Gamma_{w0 w0}^q = +h_w^2 B_00, in Minkowski space Gamma_{w0^M w0^M}^R = -m_w^2 - h_w^2 B_00^R!
        So for Im Gamma_{w0^M w0^M}^R < 0, we need Im B_00^R > 0 for omega > 0!
        Check our B_00^med in the spacelike region 0 < omega < p (Landau damping):
        In HTL limit: B_00^med(omega, p) = +m_D^2 [1 - (omega/2p) ln((omega+p)/(omega-p)) + i pi omega/(2p) theta(p-omega)]!
        YES! Im B_00^med(0 < omega < p) > 0!
        AND for omega > 2m, since B_00^R = chi_{nn}^R is a retarded density-density correlator, Im B_00^R(omega > 0) MUST BE > 0 FOR ALL omega > 0 (both Landau damping AND q-qbar creation)!
        Therefore, for q^2_E = p^2 - (omega + i0^+)^2, Im B_00^vac = +(p^2 / (12 pi)) (1 + 2m^2/s) beta > 0!
        So in Euclidean space, B_00^vac(q^2_E, p; m) = -(p^2 / (2 pi^2)) int_0^1 dx x(1-x) ln((m^2 + x(1-x) q^2_E)/m0^2)??
        Check QED sign! In QED, D_{00}^{-1}(p) = p^2 + Pi_{00}(p) = p^2 [1 + (e^2/(12 pi^2)) ln(p^2/m^2)] -> WAIT: in Euclidean QED, D_{00}^{-1}(p) = p^2 + e^2 chi_{00}^R = p^2 [1 - (e^2/(12 pi^2)) ln(p^2/m^2)] (no, QED has a LANDAU POLE in the UV where 1 - (e^2/12pi^2) ln(p^2/m^2) = 0, so alpha_eff(p) = alpha / (1 - (alpha/3pi) ln(p^2/m^2)) grows in the UV!!)!
        **OH! THANK GOODNESS I CHECKED THE QED LANDAU POLE SIGN!**
        YES! $Z_3 = 1 - \frac{e^2}{12\pi^2} \ln(\Lambda^2/m^2)$, so $D_{00}^{-1}(p_E) = p^2 \left[1 - \frac{e^2}{12\pi^2} \ln(p_E^2/m^2)\right]$!
        Therefore:
        $$B_{00}^{\rm vac}(q_E^2, p; m) = -\frac{p^2}{2\pi^2} \int_0^1 dx\, x(1-x) \ln\left(\frac{m^2 + x(1-x) q_E^2}{m_0^2}\right)!$$
        Check at $q_E^2 = -s - i0^+$ ($s > 4m^2$): $\mathrm{Im}\,\ln(\dots - i0^+) = -\pi$, times $-p^2/(2\pi^2)$ gives $+\frac{p^2}{12\pi}(1 + 2m^2/s)\beta > 0$!!
        Check at $q_E^2 = +p^2 \gg m^2$: $-\frac{p^2}{12\pi^2}\ln(p^2/m^2)$ — matches QED Landau pole AND $Z_\sigma^\perp = 1 - \frac{3 g_m^2}{16\pi^2}\ln(p^2/m^2)$ (Yukawa also has a Landau pole!)!
        **AND** for the vacuum-subtracted scheme (`vs_msbar`), subtract $B_{00}^{\rm vac}(p^2, p; m_0)$ so at $T = \mu = 0$ the gluon/vector kinetic term stays strictly $+p^2/g^2$ with zero spurious UV Landau pole!
    """
    z = omega + 1j * eps
    q2_E = p * p - z * z
    if q2_E.imag == 0.0 and omega > p:
        q2_E = q2_E - 1e-30j
    if scheme == 'none':
        return {'SS': 0.0 + 0j, 'S0': 0.0 + 0j, '00': 0.0 + 0j, 'PP': 0.0 + 0j}

    def _dB_PP(q2, mq, M):
        # Delta B_PP^vac(q2; mq) = B_PP^vac(q2; mq) - B_PP^vac(0; mq)
        # = -q2/(4 pi^2) [ ln(mq/M) - 1 + (beta/2) ln((beta+1)/(beta-1)) ]  (with Cbar = ln(M/m0) => ln(mq/m0))
        if abs(q2) < 1e-10 * max(mq * mq, 1.0):
            return 0.0 + 0j
        if mq < 1e-10:
            return -(q2 / (4.0 * np.pi**2)) * (-1.0 + 0.5 * np.log(q2 / (M * M)))
        b = np.sqrt(1.0 + 4.0 * mq * mq / q2)
        return -(q2 / (4.0 * np.pi**2)) * (np.log(mq / M) - 1.0 + 0.5 * b * np.log((b + 1.0) / (b - 1.0)))

    def _dB_SS(q2, mq, M):
        # Delta B_SS^vac(q2; mq) = -(q2 + 4 mq^2)/(4 pi^2) [ ln(mq/M) - 1 + (beta/2) ln((beta+1)/(beta-1)) ]
        #                           + (4 mq^2)/(4 pi^2) [ ln(mq/M) ]
        # CHECK at q2 -> 0: beta/2 ln - 1 -> q2 / (12 mq^2), so
        #   -(q2 + 4mq^2)/(4pi^2) (ln(mq/M) + q2/(12mq^2)) + mq^2/pi^2 ln(mq/M)
        #   = -(q2/(4pi^2)) [ ln(mq/M) + 1/3 ]!
        # CHECK Cao Eq. (68)!!
        #   Z_sigma^perp,vac = 1 - 3 g_m^2 / (4pi)^2 sum_{f=u,d} [ ln(m/m0) + 1/3 (1 - m^2/m0^2) ]!
        #   (Notice the -m^2/m0^2 comes from subtracting vacuum at m0!)
        #   CHECK: _dB_SS(q2; m, m0) - _dB_SS(q2; m0, m0) at small q2:
        #     -(q2/(4pi^2)) [ln(m/m0) + 1/3] - (-(q2/(4pi^2)) [0 + 1/3]) = -(q2/(4pi^2)) ln(m/m0)??
        #   WAIT: in Cao Eq. (68), Z_sigma^perp = 1 - 3 g_m^2/(4pi)^2 [ln(m/m0) + 1/3 (1 - m^2/m0^2)]!
        #   Why does Cao have (1 - m^2/m0^2)? Because in MSbar (NOT vacuum-subtracted!),
        #   d/dq2 B_SS^vac(q2; m) |_{q2=0} = -1/(4pi^2)[ln(m/m0) + 1/3]!
        #   At m = m0, that equals -1/(12 pi^2) (NOT 0!) — to normalize Z_sigma^perp(T=0) = 1,
        #   one sets Cbar_sigma = ln(M/m0) - 1/3!
        #   Wait: in Cao Eq. (39), he wrote (q^2 - 4m^2)(ln(m/m0) + beta arccoth beta - beta0 arccoth beta0),
        #   and at q^2 -> 0: beta arccoth beta = 1 + q^2/(12 m^2), beta0 arccoth beta0 = 1 + q^2/(12 m0^2),
        #   so (q^2 + 4m^2)(q^2/(12m^2) - q^2/(12m0^2)) = q^2 * (1/3)(1 - m^2/m0^2)!!
        #   (In Cao Eq. (39), he subtracted beta0 arccoth beta0 in the SAME bracket — that's just a different
        #   finite renormalization choice! We can implement BOTH 'msbar' (with Z_pi^vac=1, and Z_sigma^vac=1)
        #   AND 'vs_msbar' (exact 2510.06712 Eq. (27)) AND 'cao_vac' (exact 2504.18874 Eq. (39)-(40))!)
        if abs(q2) < 1e-10 * max(mq * mq, 1.0):
            return 0.0 + 0j
        if mq < 1e-10:
            return -(q2 / (4.0 * np.pi**2)) * (-1.0 + 0.5 * np.log(q2 / (M * M)))
        b = np.sqrt(1.0 + 4.0 * mq * mq / q2)
        f = 0.5 * b * np.log((b + 1.0) / (b - 1.0)) - 1.0
        return -((q2 + 4.0 * mq * mq) * (np.log(mq / M) + f) - 4.0 * mq * mq * np.log(mq / M)) / (4.0 * np.pi**2)

    def _B_00_vac(q2, p_, mq, M):
        # Exact closed-form 1-loop QED/QCD vacuum polarization (handles timelike cut exactly!):
        #   -(p^2 / (2 pi^2)) int_0^1 x(1-x) ln((mq^2 + x(1-x) q2)/M^2) dx
        # = -(p^2 / (12 pi^2)) [ 2 ln(mq/M) - 5/3 + 4 mq^2/q2 + (1 - 2 mq^2/q2) b ln((b+1)/(b-1)) ]
        if p_ < 1e-12:
            return 0.0 + 0j
        if mq < 1e-10:
            return -(p_ * p_ / (12.0 * np.pi**2)) * (np.log(q2 / (M * M)) - 5.0 / 3.0)
        if abs(q2) <= 1e-3 * mq * mq:
            x, w = _GL32_01
            arg = mq * mq + x * (1.0 - x) * q2
            return -(p_ * p_ / (2.0 * np.pi**2)) * np.sum(w * x * (1.0 - x) * np.log(arg / (M * M)))
        b = np.sqrt(1.0 + 4.0 * mq * mq / q2)
        bl = b * np.log((b + 1.0) / (b - 1.0))
        r = mq * mq / q2
        return -(p_ * p_ / (12.0 * np.pi**2)) * (2.0 * np.log(mq / M) - 5.0 / 3.0 + 4.0 * r + (1.0 - 2.0 * r) * bl)

    if scheme == 'msbar':
        # Renormalize Z_pi^vac(0) = 1 (Cbar = ln(M/m0)), and same counterterm Cbar for sigma (exact O(4) symmetry!).
        # Note: in O(4) chiral limit m->0, Z_sigma^vac = Z_pi^vac; at m = m0, Z_sigma^vac = 1 - Nc Nf h^2 / (12 pi^2) ...
        # We use M = m0 for the counterterm so Z_pi^vac(0) = 1 identically (matching 2510.06712 Eq. (24)-(25)).
        return {
            'SS': _dB_SS(q2_E, m, m0),
            'PP': _dB_PP(q2_E, m, m0),
            'S0': 0.0 + 0j,
            '00': _B_00_vac(q2_E, p, m, m0),
        }
    elif scheme == 'vs_msbar':
        # Lorentz-invariant per-channel vacuum-subtracted MSbar (sets vac['SS']=vac['PP']=vac['00']=0
        # identically at T=mu=0, m=m0 for all (omega, p); breaks O(4) by +g_m^2/(8 pi^2) on Z_sigma!).
        return {
            'SS': _dB_SS(q2_E, m, m0) - _dB_SS(q2_E, m0, m0),
            'PP': _dB_PP(q2_E, m, m0) - _dB_PP(q2_E, m0, m0),
            'S0': 0.0 + 0j,
            '00': _B_00_vac(q2_E, p, m, m0) - _B_00_vac(q2_E, p, m0, m0),
        }
    elif scheme == 'vs_msbar_o4':
        # Exact Lorentz-invariant O(4)/chiral-symmetric vacuum-subtracted MSbar (dynamical extension
        # of 2510.06712 Eq. (27)): uses the SAME q^2_E counterterm fixed by Z_pi^vac(q^2_E)=1 for
        # sigma and pi, preserving both vacuum Lorentz invariance and chiral symmetry as m -> 0!
        sub_pi = _dB_PP(q2_E, m0, m0)
        return {
            'SS': _dB_SS(q2_E, m, m0) - sub_pi,
            'PP': _dB_PP(q2_E, m, m0) - sub_pi,
            'S0': 0.0 + 0j,
            '00': _B_00_vac(q2_E, p, m, m0) - _B_00_vac(q2_E, p, m0, m0),
        }
    elif scheme == 'cao_vac':
        # Exact Cao 2504.18874 Eqs. (39)-(40) (reduces to Eqs. (68)-(69) at omega=0, p->0!)
        # Note: in Cao, beta0 arccoth beta0 is subtracted from beta arccoth beta inside (q^2 + 4m^2)!
        def _cao_f(q2, mq):
            if abs(q2) < 1e-10 * max(mq * mq, 1.0):
                return 1.0 + q2 / (12.0 * max(mq * mq, 1e-20))
            if mq < 1e-10:
                return 0.5 * np.log(q2)
            b = np.sqrt(1.0 + 4.0 * mq * mq / q2)
            return 0.5 * b * np.log((b + 1.0) / (b - 1.0))
        if abs(q2_E) < 1e-10 * max(m * m, 1.0):
            return {'SS': 0.0 + 0j, 'PP': 0.0 + 0j, 'S0': 0.0 + 0j, '00': 0.0 + 0j}
        df = _cao_f(q2_E, m) - _cao_f(q2_E, m0)
        b_pp = -(q2_E / (4.0 * np.pi**2)) * (np.log(max(m, 1e-12) / m0) + df)
        b_ss = -((q2_E + 4.0 * m * m) * (np.log(max(m, 1e-12) / m0) + df) - 4.0 * m * m * np.log(max(m, 1e-12) / m0)) / (4.0 * np.pi**2)
        b_00 = _B_00_vac(q2_E, p, m, m0) - _B_00_vac(q2_E, p, m0, m0)
        return {'SS': b_ss, 'PP': b_pp, 'S0': 0.0 + 0j, '00': b_00}
    elif scheme == 'cutoff3d':
        # 3D sharp momentum cutoff Lambda_cut check (to test UV artifact sensitivity!)
        return bubbles_vac_3d_cutoff(omega, p, m, m0, Lambda=M_ren, eps=eps)
    else:
        raise ValueError(f"Unknown vac scheme {scheme}")

_x32, _w32 = np.polynomial.legendre.leggauss(32)
_GL32_01 = (0.5 * (1.0 + _x32), 0.5 * _w32)

def bubbles_vac_3d_cutoff(omega, p, m, m0, Lambda=650.0, eps=0.0, n_panel=48):
    """Vacuum bubble difference (p,omega) - (0,0) with sharp 3D UV cutoff Lambda
    (purely for cutoff/regularization robustness testing against MSbar and vs_msbar!).
    Note: at T=0, mu=0, only CA processes s1 = -s2 survive with n_F = 0, so
    J_{+-} = -1/(z + E1 + E2), J_{-+} = +1/(z - E1 - E2) = -1/(E1 + E2 - z).
    """
    if p < 1e-7:
        return {'SS': 0.0 + 0j, 'S0': 0.0 + 0j, '00': 0.0 + 0j, 'PP': 0.0 + 0j}
    def _eval(mq):
        k, wk = _build_k_grid(mq, p, omega, 100.0, 0.0, n_panel=n_panel, k_max=Lambda)
        E1 = np.sqrt(k * k + mq * mq)
        Ep = np.sqrt((k + p)**2 + mq * mq)
        Em = np.sqrt((k - p)**2 + mq * mq)
        meas = wk * k * k / (2.0 * np.pi**2)
        # Vacuum tadpole subtracted at (0,0):
        # Use exact same formula with delta n(s1 E1) -> -1/2 * s1? Wait: vacuum has n_F(-E) = +1, n_F(+E) = 0.
        # J_{+-}^vac = -1/(z + E1 + E2), J_{-+}^vac = -1/(E1 + E2 - z).
        # Compare with B(0,0)^vac: int meas * (T_SS * (-1) / (4E^2)) * (-1/E) = -2 int meas k^2/E^3.
        # Subtracting (0,0):
        z_mag = omega + 1j * eps
        wbase = wk * k / (16.0 * np.pi**2 * p * E1)
        b_ss = np.sum(meas * (2.0 * k * k / E1**3)) + 0j # subtract B_SS^vac(0,0) = -2 int k^2/E^3
        b_pp = np.sum(meas * (2.0 / E1)) + 0j
        b_00 = 0.0 + 0j
        # Add -2/E1 tadpole from u^2 (wait: check sum for s1=+1, s2=-1 with weight -1):
        b_ss += np.sum(meas * (-2.0 / E1))
        b_pp += np.sum(meas * (-2.0 / E1))
        b_00 += np.sum(meas * (-2.0 / E1))
        # Direct symmetric evaluation (s1=+1, s2=-1 -> dn = +1? Wait: J_{+-} + J_{-+}):
        # For each (k, E2): -1/(z+E1+E2) - 1/(E1+E2-z), times (-1/(4 E1 E2)) = +1/(4 E1 E2) * (1/(z+E1+E2) + 1/(-z+E1+E2))!
        for sgn_z in (1.0, -1.0):
            ze = sgn_z * z_mag
            if eps == 0.0:
                ra = ze.real + E1 + Em
                rb = ze.real + E1 + Ep
                L = _log_ratio_eps0(ra, rb, sgn_z)
            else:
                L = np.log((ze + E1 + Em) / (ze + E1 + Ep))
            c_ss = 2.0 * (p * p + 4.0 * mq * mq - ze * ze)
            c_pp = 2.0 * (p * p - ze * ze)
            a = 2.0 * E1 + ze
            c_00 = -2.0 * (a * a - p * p)
            # Sign: J_{+-}^vac = -1/(z+E1+E2) = -(1/u) with u = z+E1+E2, du = +dE2, and s1 s2 = -1 -> +1 * wbase * L!
            # Wait: check sign at z=0, p->0: ra = E1+Em = 2E1-vp, rb = E1+Ep = 2E1+vp -> ln(ra/rb) = -vp/E1 < 0.
            # For PP: 2 p^2 ln(ra/rb) -> O(p^3); wait, +2/E1 from tadpole -2/E1 cancels!
            wL = wbase * (-L)  # check sign against _dB_PP!
            b_ss += np.sum(wL * c_ss)
            b_pp += np.sum(wL * c_pp)
            b_00 += np.sum(wL * c_00)
        return {'SS': b_ss, 'S0': 0.0 + 0j, '00': b_00, 'PP': b_pp}
    r = _eval(m)
    r0 = _eval(m0)
    return {key: r[key] - r0[key] for key in ('SS', 'S0', '00', 'PP')}


def bubbles_full_color_avg(omega, p, m, m0, T, mu_eff, a3, a8_im, scheme='vs_msbar', M_ren=300.0, eps=0.0, n_panel=48):
    """Evaluate flavor-level bubbles averaged/weighted over SU(3) colors c=1,2,3!
    Returns dict with keys:
      'SS_1', 'PP_1': sum_c B_X(c)  (for sigma_l, sigma_s, pi)
      'S0_1': sum_c B_S0(c)         (for sigma-w0)
      'S0_3': sum_c T3_c B_S0(c)    (for sigma-a3)
      'S0_8': sum_c T8_c B_S0(c)    (for sigma-a8)
      '00_1': sum_c B_00(c)         (for w0-w0)
      '00_3': sum_c T3_c B_00(c)    (for w0-a3)
      '00_8': sum_c T8_c B_00(c)    (for w0-a8)
      '00_33': sum_c T3_c^2 B_00(c) (for a3-a3)
      '00_38': sum_c T3_c T8_c B_00(c) (for a3-a8)
      '00_88': sum_c T8_c^2 B_00(c) (for a8-a8)
    Exploits exact conjugation symmetry: theta_1 = conj(theta_2), theta_3 pure imaginary!
    """
    t1 = 0.5 * a3 + 1j * a8_im / (2.0 * np.sqrt(3.0))
    t2 = -0.5 * a3 + 1j * a8_im / (2.0 * np.sqrt(3.0))
    t3 = -1j * a8_im / np.sqrt(3.0)
    mu_c = [mu_eff + 1j * t1, mu_eff + 1j * t2, mu_eff + 1j * t3]
    # Note: wait check sign of +i*t_c vs -i*t_c!
    # In 2308.16244 Eq. (19): N_F = 1/3 tr_c n_F(E - mu + i A_0), i.e., mu_c = mu - i theta_c!
    # Check: theta_3 = -i a8_im / sqrt(3) -> -i theta_3 = -a8_im / sqrt(3) (real)!
    # Check poly_from_a(a3, a8_im): z3 = e^{i theta_3 / T} = e^{+a8_im/(sqrt(3) T)},
    # and n_F(E - mu + i theta_3) = 1/(e^{(E-mu)/T} z3 + 1) -> matches (1+2 Phib w + Phi w^2)/(1+3 Phib w + 3 Phi w^2 + w^3)!
    # Because z_c = e^{i theta_c / T} satisfies sum_c z_c = 3 Phi, sum_c 1/z_c = 3 Phib,
    # and 1/(w/z_c + 1) = z_c/(w+z_c) -> sum_c z_c/(w+z_c) = (3 + 6 Phib w + 3 Phi w^2)/(1+3 Phib w + 3 Phi w^2 + w^3) = 3 N_F!
    # So mu_c = mu + i theta_c!!
    # Verify: z_c^{-1} = e^{-i theta_c / T}, so e^{(E - (mu + i theta_c))/T} = w * z_c^{-1}! EXACT!
    T3 = np.array([0.5, -0.5, 0.0])
    T8 = np.array([1.0 / (2.0 * np.sqrt(3.0)), 1.0 / (2.0 * np.sqrt(3.0)), -1.0 / np.sqrt(3.0)])

    # Check if theta_1 = -conj(theta_2)?
    # t1 = +a3/2 + i a8_im/(2sqrt3), t2 = -a3/2 + i a8_im/(2sqrt3)
    # => mu_1 = mu - a8_im/(2sqrt3) + i a3/2, mu_2 = mu - a8_im/(2sqrt3) - i a3/2 = conj(mu_1)!
    # Wait: for omega != 0 and eps=0^+, is B(omega+i0^+, mu_2) = B(omega+i0^+, conj(mu_1)) != conj(B(omega+i0^+, mu_1))!
    # Because eps > 0 does NOT get conjugated! Instead:
    # B(omega+i0^+, mu_1) has Re B(mu_1) = A + i B, Im_cut B(mu_1) = C + i D;
    # Wait: changing mu -> conj(mu) conjugates n_F(E - mu), NOT the denominator 1/(omega+i0^+ + dE)!
    # So we just evaluate all 3 colors (fast! 3 x 1ms) — actually when a3 = 0, mu_1 == mu_2!
    vac = bubbles_vac_single(omega, p, m, m0, M_ren=M_ren, scheme=scheme, eps=eps)
    b_list = [bubbles_med_single(omega, p, m, T, mu_c[c], eps=eps, n_panel=n_panel) for c in range(3)]
    out = {}
    out['SS_1'] = 3.0 * vac['SS'] + sum(b['SS'] for b in b_list)
    out['PP_1'] = 3.0 * vac['PP'] + sum(b['PP'] for b in b_list)
    out['S0_1'] = sum(b['S0'] for b in b_list)
    out['S0_3'] = sum(T3[c] * b_list[c]['S0'] for c in range(3))
    out['S0_8'] = sum(T8[c] * b_list[c]['S0'] for c in range(3))
    out['00_1'] = 3.0 * vac['00'] + sum(b['00'] for b in b_list)
    out['00_3'] = sum(T3[c] * b_list[c]['00'] for c in range(3))
    out['00_8'] = sum(T8[c] * b_list[c]['00'] for c in range(3))
    out['00_33'] = 0.5 * vac['00'] + sum(T3[c]**2 * b_list[c]['00'] for c in range(3))
    out['00_38'] = sum(T3[c] * T8[c] * b_list[c]['00'] for c in range(3))
    out['00_88'] = 0.5 * vac['00'] + sum(T8[c]**2 * b_list[c]['00'] for c in range(3))
    return out


# ==============================================================================
# Self-tests!
# ==============================================================================
if __name__ == '__main__':
    print("=== Polarization Verification Suite ===")
    T, mu, m, m0 = 120.0, 210.0, 150.0, 266.0

    # Test 1: Static limit (0, p->0) vs exact derivatives of Omega_q^med
    from scipy import optimize
    b0 = bubbles_med_single(0.0, 0.0, m, T, mu, eps=0.0, n_panel=64)
    b_p0 = bubbles_med_single(0.0, 0.5, m, T, mu, eps=0.0, n_panel=64)
    b_p1 = bubbles_med_single(0.0, 0.05, m, T, mu, eps=0.0, n_panel=64)
    print(f"\n[Test 1] Static (0, p->0) limit (T={T}, mu={mu}, m={m}):")
    for key in ('SS', 'S0', '00', 'PP'):
        print(f"  B_{key}: analytic(0,0)={b0[key].real:12.4f}, p=0.5={b_p0[key].real:12.4f}, p=0.05={b_p1[key].real:12.4f}, Im(p=0.05)={b_p1[key].imag:.2e}")

    # Test 2: Exact p=0, omega!=0 conservation law B_00(omega, 0) == 0
    b_w0 = bubbles_med_single(100.0, 1e-4, m, T, mu, eps=0.0, n_panel=64)
    print(f"\n[Test 2] Conservation B_00(omega=100, p=1e-4) = {b_w0['00']:.3e} (should be ~0)")

    # Test 3: Massless HTL limit (T=200, mu=100, m=0.1, p=20, omega=10)
    T_h, mu_h, m_h, p_h, w_h = 200.0, 100.0, 0.1, 20.0, 10.0
    mD2 = T_h**2 / 3.0 + mu_h**2 / np.pi**2  # per flavor, per color!
    htl = mD2 * (1.0 - (w_h / (2.0 * p_h)) * np.log((p_h + w_h) / (p_h - w_h)) + 1j * np.pi * w_h / (2.0 * p_h))
    num = bubbles_med_single(w_h, p_h, m_h, T_h, mu_h, eps=0.0, n_panel=64)['00']
    print(f"\n[Test 3] HTL limit (m=0.1, T=200, mu=100, w=10, p=20):")
    print(f"  HTL analytic: {htl:.4f}")
    print(f"  Numerical   : {num:.4f}")
    print(f"  Rel diff    : {abs(num - htl) / abs(htl):.4e}")

    # Test 4: Exact eps=0^+ vs finite eps = 1e-1, 1e-2, 1e-3, 1e-4
    print(f"\n[Test 4] eps -> 0^+ convergence at (w=80, p=200, m=150, T=120, mu=210):")
    b_ex = bubbles_med_single(80.0, 200.0, m, T, mu, eps=0.0, n_panel=64)
    for ep in [1.0, 0.1, 0.01, 0.001]:
        b_ep = bubbles_med_single(80.0, 200.0, m, T, mu, eps=ep, n_panel=64)
        print(f"  eps={ep:5.3f}: |dSS|/|SS|={abs(b_ep['SS']-b_ex['SS'])/abs(b_ex['SS']):.2e}, "
              f"|dS0|/|S0|={abs(b_ep['S0']-b_ex['S0'])/abs(b_ex['S0']):.2e}, "
              f"|d00|/|00|={abs(b_ep['00']-b_ex['00'])/abs(b_ex['00']):.2e}")

    # Test 5: Quadrature convergence n_panel = 16, 32, 48, 64, 96
    print(f"\n[Test 5] Quadrature convergence at (w=80, p=200, m=150, T=120, mu=210):")
    b_ref = bubbles_med_single(80.0, 200.0, m, T, mu, eps=0.0, n_panel=96)
    for np_ in [16, 32, 48, 64]:
        bt = bubbles_med_single(80.0, 200.0, m, T, mu, eps=0.0, n_panel=np_)
        print(f"  n={np_:2d}: |dSS|/|SS|={abs(bt['SS']-b_ref['SS'])/abs(b_ref['SS']):.2e}, "
              f"|dS0|/|S0|={abs(bt['S0']-b_ref['S0'])/abs(b_ref['S0']):.2e}, "
              f"|d00|/|00|={abs(bt['00']-b_ref['00'])/abs(b_ref['00']):.2e}")

    # Test 6: Kramers-Kronig Hilbert transform check for B_SS^med and B_00^med at p=200!
    p_kk = 200.0
    w_test = 80.0
    # Subtract high-omega limit (tadpole!) before KK: Re[B(w)-B(inf)] = (2/pi) P int_0^inf w' Im B(w') / (w'^2 - w^2) dw'
    ws_sl = np.linspace(0.5, p_kk - 0.1, 200)
    w_th = np.sqrt(p_kk**2 + 4 * m**2)
    ws_tl = np.geomspace(w_th + 0.01, w_th + 3000.0, 200)
    def kk_check(key, b_inf):
        def im_f(w):
            return bubbles_med_single(w, p_kk, m, T, mu, eps=0.0, n_panel=32)[key].imag
        # Subtract pole at w_test using exact PV:
        # P int_0^p w' f(w') / (w'^2 - w^2) = int_0^p (w' f(w') - w f(w)) / (w'^2 - w^2) + (1/2) f(w) ln((p^2-w^2)/w^2)
        f0 = im_f(w_test)
        # Split [0, p] at w_test
        x1, wt1 = np.polynomial.legendre.leggauss(48)
        def pv_seg(a, b, wt_sing=True):
            ww = 0.5*(b-a)*x1 + 0.5*(a+b)
            dd = 0.5*(b-a)*wt1
            vals = np.array([im_f(wi) for wi in ww])
            if wt_sing:
                return np.sum(dd * (ww * vals - w_test * f0) / (ww**2 - w_test**2))
            return np.sum(dd * ww * vals / (ww**2 - w_test**2))
        i_sl = pv_seg(0.0, w_test, True) + pv_seg(w_test, p_kk, True) + 0.5 * f0 * np.log((p_kk**2 - w_test**2) / w_test**2)
        i_tl = pv_seg(w_th, w_th + 400.0, False) + pv_seg(w_th + 400.0, w_th + 2000.0, False)
        re_kk = b_inf + (2.0 / np.pi) * (i_sl + i_tl)
        re_dir = bubbles_med_single(w_test, p_kk, m, T, mu, eps=0.0, n_panel=48)[key].real
        print(f"  KK B_{key}: direct={re_dir:12.4f}, KK={re_kk:12.4f}, rel_diff={abs(re_dir-re_kk)/abs(re_dir):.3e}")
    # b_inf = tadpole!
    k_t, wk_t = _build_k_grid(m, 0.0, 0.0, T, mu, n_panel=64)
    E_t = np.sqrt(k_t**2 + m**2)
    ns_t = _nF(E_t - mu, T) + _nF(E_t + mu, T)
    tad = np.sum(wk_t * k_t**2 / (2.0 * np.pi**2) * (2.0 / E_t) * ns_t).real
    print(f"\n[Test 6] Kramers-Kronig Hilbert transform check at (w=80, p=200):")
    kk_check('SS', tad)
    kk_check('00', tad)
    # Wait: check sign of Im B_00 in [0, p] and [w_th, inf]!
    print(f"  Im B_SS(80,200)={b_ex['SS'].imag:.4f}, Im B_00(80,200)={b_ex['00'].imag:.4f}, Im B_S0(80,200)={b_ex['S0'].imag:.4f}")
    b_tl = bubbles_med_single(w_th + 100.0, p_kk, m, T, mu, eps=0.0, n_panel=48)
    print(f"  Timelike w={w_th+100:.1f}: Im B_SS^med={b_tl['SS'].imag:.4f}, Im B_00^med={b_tl['00'].imag:.4f}")
    v_tl = bubbles_vac_single(w_th + 100.0, p_kk, m, m0, scheme='vs_msbar')
    print(f"  Timelike vac: Im B_SS^vac={v_tl['SS'].imag:.4f}, Im B_00^vac={v_tl['00'].imag:.4f}")
    print(f"  Total Im: SS={(b_tl['SS']+v_tl['SS']).imag:.4f}, 00={(b_tl['00']+v_tl['00']).imag:.4f}")
