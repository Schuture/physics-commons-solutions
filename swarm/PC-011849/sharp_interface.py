"""
Exact 1D flat-interface profiles, binodals (phi_-, phi_+), pseudodensity psi(phi),
and Cates-Nardini nonequilibrium Ostwald tensions (sigma_D, sigma_B, sigma_cw)
for Active Model B(+) with parameters (r, u, kappa, lam, nu, zeta):
  d_t phi = -div J
  J = -grad [ r*phi + u*phi^3 - kappa*lap(phi) + lam*|grad phi|^2 + (nu/2)*lap(phi^2) ]
      + zeta * lap(phi) * grad(phi)

Checks:
1. 1D flat-interface ODE reduction:
   (nu/2)*(phi^2)'' = nu*(phi')^2 + nu*phi*phi''
   -zeta*phi''*phi' = -d_x [ (zeta/2)*(phi')^2 ]
   => mu(x) = r*phi + u*phi^3 - K(phi)*phi'' + lam_tilde*(phi')^2 = mu_0 = const
   where K(phi) = kappa - nu*phi, lam_tilde = lam + nu - zeta/2.
2. Exact pseudodensity psi(phi) satisfying:
   K*psi'' = -(2*lam_tilde + K')*psi' = -(2*lam + nu - zeta)*psi' = -b*psi'
   with b = 2*lam + nu - zeta.
   Check: d/dx [ K*psi'*(phi')^2 ] = psi' * (phi') * [ 2*K*phi'' + K'*(phi')^2 ] + K*psi''*(phi')^3
     = psi'*phi' * [ 2*K*phi'' - 2*lam_tilde*(phi')^2 ]
     = 2*psi'*phi' * [ f'(phi) - mu_0 ] = 2 * d/dx [ g(phi) - mu_0*psi(phi) ] !
   Therefore:
     (1/2) * K(phi) * psi'(phi) * (phi')^2 = g(phi) - g(phi_1) - mu_0*(psi(phi) - psi(phi_1)) =: W(phi)
   so (phi')^2 = 2*W(phi) / (K(phi)*psi'(phi)).
   Wait: check sign of W(phi) and psi'(phi)! We require K(phi) > 0 and psi'(phi) > 0 on [phi_1, phi_2].
   For Model B (lam=nu=zeta=0, r=-1, u=1, kappa=1):
     psi(phi) = phi, psi'=1, K=1, mu_0=0, phi_1=-1, phi_2=+1,
     g(phi) = (1/4)*phi^4 - (1/2)*phi^2,
     W(phi) = (1/4)*(phi^2 - 1)^2,
     (phi')^2 = (1/2)*(phi^2 - 1)^2 => phi' = (1/sqrt(2))*(1 - phi^2),
     phi(x) = tanh(x / sqrt(2)).
     sigma_eq = int_{-1}^{1} phi' dphi = (1/sqrt(2)) * int_{-1}^1 (1 - phi^2) dphi = 2*sqrt(2)/3.
3. Exact 2D/d-D sharp-interface Ostwald tension (Tjhung-Nardini-Cates PRX 2018; Cates-Nardini RoPP 2025):
   For a spherical droplet of radius R (centered at r=0) in phase phi_1 (gas) with interior phi_2 (liquid),
   phi(r) = varphi(r - R) + O(1/R), varphi(-inf) = phi_2 (inside), varphi(+inf) = phi_1 (outside).
   Wait: let's track signs carefully! Let z = r - R so varphi' < 0 (if phi_2 > phi_1), or let
   phi(r) = phi_flat(R - r) so varphi' > 0 as we go from outside (phi_1, z=-inf) to inside (phi_2, z=+inf).
   In spherical/circular coords:
     lap(phi) = phi''(r) + ((d-1)/r) phi'(r).
   With z = R - r (d/dr = -d/dz, lap = d_zz - ((d-1)/(R-z)) d_z):
     mu_lam = f'(phi) - K(phi)*phi'' + K(phi)*((d-1)/R)*phi' + lam_tilde*(phi')^2 + (zeta/2)*(phi')^2 + O(1/R^2)
     J_r = -d_r mu_lam + zeta * lap(phi) * d_r phi
         = +d_z [ f'(phi) - K(phi)*phi'' + lam_tilde*(phi')^2 + (zeta/2)*(phi')^2 + K(phi)*((d-1)/R)*phi' ]
           - zeta * [ phi'' - ((d-1)/R)*phi' ] * phi'
         = +d_z [ f'(phi) - K(phi)*phi'' + lam_tilde*(phi')^2 + K(phi)*((d-1)/R)*phi' ]
           + zeta * ((d-1)/R) * (phi')^2 + O(1/R^2) !
   Since in the interface layer J_r = O(1/R^2), integrate J_r from z to +inf (inside, where phi -> phi_2, phi' -> 0):
     mu_flat_like(z) + K(phi)*((d-1)/R)*phi' - zeta*((d-1)/R) * int_z^{+inf} (phi')^2 dz' = mu_in + O(1/R^2)
   where mu_in = f'(phi_in) is the chemical potential just inside the droplet, and at z = -inf (outside):
     mu_flat_like(-inf) - zeta*((d-1)/R) * int_{-inf}^{+inf} (phi')^2 dz' = mu_in + O(1/R^2)
   (Wait: more precisely, integrate multiplied by psi'(phi) * phi'(z) dz from -inf to +inf!)
   Let's check the identity with psi'(phi) * phi'(z):
     int_{-inf}^{+inf} psi'(phi)*phi' * [ f'(phi) - K(phi)*phi'' + lam_tilde*(phi')^2 ] dz
       = [ g(phi) - (1/2)*K*psi'*(phi')^2 ]_{-inf}^{+inf} = g(phi_2) - g(phi_1).
   Meanwhile, integrating [ mu_in - K*((d-1)/R)*phi' + zeta*((d-1)/R) * int_z^{+inf} (phi')^2 dz' ] * psi'*phi' dz:
     Wait! Integrate the zeta term by parts!
       int_{-inf}^{+inf} d(psi)/dz * [ int_z^{+inf} (phi')^2 dz' ] dz
       = [ psi(z) * int_z^{+inf} (phi')^2 dz' ]_{-inf}^{+inf} + int_{-inf}^{+inf} psi(z) * (phi')^2 dz
       = -psi(phi_1) * int (phi')^2 dz + int psi(phi) * (phi')^2 dz
       = int_{-inf}^{+inf} [ psi(phi) - psi(phi_1) ] * (phi')^2 dz !
     WAIT: Check the boundary! At z = +inf (droplet interior, phi_2), int_z^{+inf} = 0.
     Wait, in RoPP 2025, mu_out is at z = -inf (outside, phi_1) and mu_in is at z = +inf (inside, phi_2)!
     Let's put mu_out (at z = -inf, i.e. phi_1) as the integration anchor instead:
     mu_flat_like(z) + K(phi)*((d-1)/R)*phi' + zeta*((d-1)/R) * int_{-inf}^z (phi')^2 dz' = mu_out + O(1/R^2).
     Multiply by psi'(phi)*phi' dz and integrate from -inf to +inf:
       g(phi_2) - g(phi_1) + ((d-1)/R) * int K*psi'*(phi')^2 dz
       + zeta*((d-1)/R) * int [ psi(phi_2) - psi(phi) ] * (phi')^2 dz = mu_out * (psi(phi_2) - psi(phi_1)) !
     Using g(phi_2) - g(phi_1) = mu_0 * (psi(phi_2) - psi(phi_1)):
       (mu_out - mu_0) * (psi(phi_2) - psi(phi_1))
         = ((d-1)/R) * int_{-inf}^{+inf} [ K(phi)*psi'(phi) - zeta*(psi(phi) - psi(phi_2)) ] * (phi')^2 dz !
     EXACT MATCH WITH CATES & NARDINI RoPP 2025 Eq. (21)!!
     (Wait: check the sign of phi_1 vs phi_2 in RoPP 2025! For Model B, phi_2 > phi_1, psi(phi) = phi,
      mu_out - mu_0 = +(d-1)*sigma_eq / (R * Delta_phi) > 0 for a liquid droplet in vapour!
      And for zeta > 0, psi(phi) - psi(phi_2) < 0, so -zeta*(psi - psi_2) > 0 => sigma_D > sigma_eq!
      And for a vapour bubble in liquid, swap phi_1 <-> phi_2: z = r - R, psi(phi_1) replaces psi(phi_2)
      and the sign of K is the same while psi(phi) - psi(phi_1) > 0, so -zeta*(psi - psi_1) < 0 => sigma_B < sigma_eq!
      Check: for zeta > 0 and lam > 0, Tjhung-Nardini-Cates PRX 2018 found BUBBLES (sigma_B < 0)!!
      And for zeta < 0 and lam < 0, YMP found DROPLETS (sigma_D < 0)!!
      Wait: verify! For zeta < 0, -zeta*(psi - psi_2) < 0 => sigma_D decreases! EXACT MATCH!!)
"""
import numpy as np
from scipy import integrate, optimize

def psi_and_deriv(phi, kappa=1.0, lam=0.0, nu=0.0, zeta=0.0):
    b = 2.0 * lam + nu - zeta
    if abs(nu) < 1e-14:
        # K = kappa, psi'' = -(b/kappa)*psi' => psi' = exp(-b*phi/kappa)
        if abs(b) < 1e-14:
            return phi, np.ones_like(phi) if np.ndim(phi) else 1.0
        s = b / kappa
        # Shift by phi=0 so overflow is avoided
        psi = (1.0 - np.exp(-s * phi)) / s
        dpsi = np.exp(-s * phi)
        return psi, dpsi
    else:
        y = kappa - nu * phi
        if np.any(np.asarray(y) <= 0):
            raise ValueError(f"K(phi) = kappa - nu*phi <= 0 encountered (min y={np.min(y)})")
        a = b / nu
        # psi' = (y/kappa)^a > 0 normalized so psi'(0) = 1
        dpsi = (y / kappa) ** a
        if abs(a + 1.0) < 1e-14:
            psi = -(kappa / nu) * np.log(y / kappa)
        else:
            psi = -(kappa / (nu * (a + 1.0))) * ((y / kappa) ** (a + 1.0) - 1.0)
        return psi, dpsi

def g_func(phi, r=-1.0, u=1.0, kappa=1.0, lam=0.0, nu=0.0, zeta=0.0):
    # g(phi) = int_0^phi (r*s + u*s^3) * psi'(s) ds
    # Use high-order Gauss-Legendre or exact antiderivative
    if np.ndim(phi) == 0:
        val, _ = integrate.quad(lambda s: (r*s + u*s**3) * psi_and_deriv(s, kappa, lam, nu, zeta)[1],
                                0.0, float(phi), epsabs=1e-13, epsrel=1e-13, limit=200)
        return val
    return np.array([g_func(float(p), r, u, kappa, lam, nu, zeta) for p in phi])

def solve_binodals(r=-1.0, u=1.0, kappa=1.0, lam=0.0, nu=0.0, zeta=0.0):
    # Need f'(phi_1) = f'(phi_2) = mu_0 and g(phi_2) - g(phi_1) = mu_0 * (psi(phi_2) - psi(phi_1))
    # phi_1 in (-sqrt(-r/u)*..., -sqrt(-r/(3u))), phi_2 in (sqrt(-r/(3u)), ...)
    # Given mu_0 in (f'(+sqrt(-r/(3u))), f'(-sqrt(-r/(3u)))), solve cubic r*phi + u*phi^3 = mu_0
    p_spin = np.sqrt(-r / (3.0 * u))
    mu_min = r * p_spin + u * p_spin**3   # negative
    mu_max = -mu_min                      # positive

    def phi_roots(mu0):
        roots = np.roots([u, 0.0, r, -mu0])
        real_roots = np.sort(roots[np.abs(roots.imag) < 1e-10].real)
        return real_roots[0], real_roots[-1]

    # Restrict mu0 so K(phi_2) = kappa - nu*phi_2 > 0
    def residual(mu0):
        p1, p2 = phi_roots(mu0)
        if nu > 0 and kappa - nu * p2 <= 1e-8:
            return np.nan
        if nu < 0 and kappa - nu * p1 <= 1e-8:
            return np.nan
        psi1, _ = psi_and_deriv(p1, kappa, lam, nu, zeta)
        psi2, _ = psi_and_deriv(p2, kappa, lam, nu, zeta)
        g1 = g_func(p1, r, u, kappa, lam, nu, zeta)
        g2 = g_func(p2, r, u, kappa, lam, nu, zeta)
        return (g2 - g1) - mu0 * (psi2 - psi1)

    # Bracket mu0 avoiding K<=0
    lo, hi = mu_min * (1 - 1e-6), mu_max * (1 - 1e-6)
    if nu > 0:
        pmax = kappa / nu - 1e-4
        if pmax > p_spin:
            hi = min(hi, r * pmax + u * pmax**3)
    elif nu < 0:
        pmin = kappa / nu + 1e-4
        if pmin < -p_spin:
            lo = max(lo, r * pmin + u * pmin**3)

    # Scan for sign change
    mus = np.linspace(lo, hi, 201)
    vals = [residual(m) for m in mus]
    for i in range(len(mus) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i] * vals[i+1] <= 0:
            mu0 = optimize.brentq(residual, mus[i], mus[i+1], xtol=1e-14, rtol=1e-14)
            p1, p2 = phi_roots(mu0)
            return p1, p2, mu0
    raise RuntimeError(f"Could not bracket binodals for lam={lam}, nu={nu}, zeta={zeta}")

def compute_tensions(r=-1.0, u=1.0, kappa=1.0, lam=0.0, nu=0.0, zeta=0.0):
    p1, p2, mu0 = solve_binodals(r, u, kappa, lam, nu, zeta)
    psi1, _ = psi_and_deriv(p1, kappa, lam, nu, zeta)
    psi2, _ = psi_and_deriv(p2, kappa, lam, nu, zeta)
    g1 = g_func(p1, r, u, kappa, lam, nu, zeta)

    def W_func(phi):
        psi, _ = psi_and_deriv(phi, kappa, lam, nu, zeta)
        g = g_func(phi, r, u, kappa, lam, nu, zeta)
        return (g - g1) - mu0 * (psi - psi1)

    def phi_prime(phi):
        K = kappa - nu * phi
        _, dpsi = psi_and_deriv(phi, kappa, lam, nu, zeta)
        W = W_func(phi)
        return np.sqrt(max(0.0, 2.0 * W / (K * dpsi)))

    def integrand_D(phi):
        K = kappa - nu * phi
        psi, dpsi = psi_and_deriv(phi, kappa, lam, nu, zeta)
        return (K * dpsi - zeta * (psi - psi2)) * phi_prime(phi)

    def integrand_B(phi):
        K = kappa - nu * phi
        psi, dpsi = psi_and_deriv(phi, kappa, lam, nu, zeta)
        return (K * dpsi - zeta * (psi - psi1)) * phi_prime(phi)

    def integrand_eq(phi):
        K = kappa - nu * phi
        _, dpsi = psi_and_deriv(phi, kappa, lam, nu, zeta)
        return K * dpsi * phi_prime(phi)

    def integrand_j2(phi):
        return phi_prime(phi)

    # Integrate on [p1, p2] using Gauss-Legendre avoiding endpoints (W vanishes quadratically)
    eps = 1e-9
    sigD_int, _ = integrate.quad(integrand_D, p1 + eps, p2 - eps, epsabs=1e-11, epsrel=1e-11, limit=200)
    sigB_int, _ = integrate.quad(integrand_B, p1 + eps, p2 - eps, epsabs=1e-11, epsrel=1e-11, limit=200)
    sig0_int, _ = integrate.quad(integrand_eq, p1 + eps, p2 - eps, epsabs=1e-11, epsrel=1e-11, limit=200)
    j2_int, _ = integrate.quad(integrand_j2, p1 + eps, p2 - eps, epsabs=1e-11, epsrel=1e-11, limit=200)

    dphi = p2 - p1
    dpsi = psi2 - psi1
    sigma_D = (dphi / dpsi) * sigD_int
    sigma_B = (dphi / dpsi) * sigB_int
    sigma_0 = (dphi / dpsi) * sig0_int
    sigma_cw = 0.5 * (sigma_D + sigma_B)
    # Droplet area fraction at global phi_0 = 0
    if p2 > abs(p1):
        minor = "drop(+)"
        A_minor = -p1 / dphi
    elif abs(p1) > p2:
        minor = "bub(-)"
        A_minor = p2 / dphi
    else:
        minor = "sym"
        A_minor = 0.5
    # Verify exact identity: sigma_D - sigma_B = dphi * zeta * int (phi')^2 dz = dphi * zeta * j2_int
    id_err = abs((sigma_D - sigma_B) - dphi * zeta * j2_int)
    # Also compute f''(phi_1) and f''(phi_2) and predicted LSW prefactor coefficient C_LSW = sigma_ne / (dphi^2 * f''_bath)
    fpp1 = r + 3 * u * p1**2
    fpp2 = r + 3 * u * p2**2
    # Wait: in Cates-Nardini Eq. (19): R_dot = ((d-1)*M*sigma_ne / (R*dphi^2)) * (1/R_s - 1/R)
    # In 2D (d=2), standard 1-drop rate in bath at phi_1 + eps is:
    #   Delta phi_out = (d-1)*sigma_D / (R * dphi * f''(phi_1))
    #   Wait: check! mu_out - mu_0 = f''(phi_1) * delta_out = (d-1)*sigma_D / (R * dphi) !
    #   Flux J_r = -D_1 * d_r delta = -M * f''(phi_1) * d_r delta, so J_r * R = M * (mu_inf - mu_out) / ln(R_out/R)
    #   Thus R_dot = M * (mu_inf - mu_out) / (dphi * R * ln(R_out/R))
    #              = (M * sigma_D / (dphi^2 * R * ln(R_out/R))) * (1/R_s - 1/R)
    #   (In 3D, no ln factor; in 2D there is 1/ln(R_out/R)!)
    return dict(p1=p1, p2=p2, mu0=mu0, dphi=dphi, dpsi=dpsi,
                sigma_0=sigma_0, sigma_D=sigma_D, sigma_B=sigma_B, sigma_cw=sigma_cw,
                sigma_D_norm=sigma_D / (dphi**2), sigma_B_norm=sigma_B / (dphi**2),
                fpp1=fpp1, fpp2=fpp2, A_minor=A_minor, minor=minor,
                j2_int=j2_int, id_err=id_err, b=2*lam+nu-zeta, alpha=lam+nu-0.5*zeta)

if __name__ == "__main__":
    cases = [
        ("MB (passive)",              0.0,  0.0,  0.0),
        ("AMB  YMP lam=0.5",          0.5,  0.0,  0.0),
        ("AMB  YMP lam=1.0",          1.0,  0.0,  0.0),
        ("AMB  YMP lam=2.0",          2.0,  0.0,  0.0),
        ("AMB+ YMP lam=0, xi=-1",     0.0,  0.0, -1.0),
        ("AMB+ YMP lam=0, xi=-2",     0.0,  0.0, -2.0),
        ("AMB+ YMP lam=0, xi=-3",     0.0,  0.0, -3.0),
        ("AMB+ YMP lam=2, xi=-2",     2.0,  0.0, -2.0),
        ("AMB+ YMP lam=2, xi=-3",     2.0,  0.0, -3.0),
        ("AMB+ YMP lam=-4,xi=-1(uPS)",-4.0, 0.0, -1.0),
        ("AMB+ YMP lam=-4,xi=-2(uPS)",-4.0, 0.0, -2.0),
        ("AMB  BM  lam=0.5,nu=0.5",   0.5,  0.5,  0.0),
        ("AMB  BM  lam=1.0,nu=0.5",   1.0,  0.5,  0.0),
        ("AMB  BM  lam=1.5,nu=0.5",   1.5,  0.5,  0.0),
        ("AMB  BM  lam=2.0,nu=0.5",   2.0,  0.5,  0.0),
        ("AMB+ BM  lam=-0.5,z=1",    -0.5,  0.5,  1.0),
        ("AMB+ BM  lam=-1.0,z=1",    -1.0,  0.5,  1.0),
        ("AMB+ BM  lam=-1.5,z=1",    -1.5,  0.5,  1.0),
        ("AMB+ BM  lam=-2.0,z=1",    -2.0,  0.5,  1.0),
        ("AMB+ BM  lam=0.5,z=1",      0.5,  0.5,  1.0),
        ("AMB+ BM  lam=1.0,z=1",      1.0,  0.5,  1.0),
        ("AMB+ BM  lam=2.0,z=1",      2.0,  0.5,  1.0),
        ("AMB+ TNC lam=1,z=4(rev)",   1.0,  0.0,  4.0),
    ]

    hdr = f"{'Case':28s} {'p1':>7s} {'p2':>7s} {'mu0':>7s} {'A_min':>6s} {'typ':>7s} {'sigD':>8s} {'sigB':>8s} {'sigCW':>8s} {'sD/dp2':>7s} {'sB/dp2':>7s} {'id_err':>8s}"
    print(hdr)
    print("-" * len(hdr))
    for name, lam, nu, zeta in cases:
        try:
            res = compute_tensions(lam=lam, nu=nu, zeta=zeta)
            print(f"{name:28s} {res['p1']:7.4f} {res['p2']:7.4f} {res['mu0']:7.4f} {res['A_minor']:6.3f} {res['minor']:>7s} "
                  f"{res['sigma_D']:8.4f} {res['sigma_B']:8.4f} {res['sigma_cw']:8.4f} "
                  f"{res['sigma_D_norm']:7.4f} {res['sigma_B_norm']:7.4f} {res['id_err']:8.1e}")
        except Exception as e:
            print(f"{name:28s} ERROR: {e}")
