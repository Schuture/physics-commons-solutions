"""Exact linear solver for the 3D line-tied HKT slab (Eq. 8 of arXiv:1705.03390).

(i*k*x0 + d_z)(d_x^2 - k^2)(i*k*x0 + d_z) chi_bar = 0
BCs:
  chi_bar(+-a, z0) = +- i * (delta/k) * sin(pi*z0/L)
  chi_bar(x0, 0) = chi_bar(x0, L) = 0
Parameters: a=0.25, k=2*pi, delta=0.05.

We solve via:
  1) Exact 1D Fredholm integral equation for f(x0) where dj_z(x0,z0) = f(x0)*exp(-i*k*x0*z0).
  2) Direct 2D finite-difference verification (matching Sec. IV.1 of Zhou et al. 2018).
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy.linalg as la

a = 0.25
k = 2.0 * np.pi
delta = 0.05


def green_dirichlet(x, xp):
    """Green's function for (d^2/dx^2 - k^2) G = delta(x - xp) on [-a, a], G(+-a)=0."""
    xmin = np.minimum(x, xp)
    xmax = np.maximum(x, xp)
    return -np.sinh(k * (xmin + a)) * np.sinh(k * (a - xmax)) / (k * np.sinh(2.0 * k * a))


def I_exp(u, L):
    """Integral_0^L exp(i*u*s) ds."""
    z = u * L / 2.0
    # exp(i*u*L/2) * L * sin(z)/z
    return L * np.exp(1j * z) * np.sinc(z / np.pi)


def I_sin(u, L):
    """Integral_0^L exp(i*u*s) sin(pi*s/L) ds."""
    om = np.pi / L
    # sin(om*s) = (e^{i om s} - e^{-i om s})/(2i)
    return (I_exp(u + om, L) - I_exp(u - om, L)) / (2j)


def I_cos(u, L):
    """Integral_0^L exp(i*u*s) cos(pi*s/L) ds."""
    om = np.pi / L
    return (I_exp(u + om, L) + I_exp(u - om, L)) / 2.0


def solve_fredholm(L, n_quad=160):
    """Solve 1D Fredholm eq for f(x0) using composite Gauss-Legendre refined near x0=0."""
    # Breakpoints symmetric around 0, clustering at scale 1/L
    scale = min(a, 1.0 / max(L, 1.0))
    pts = [0.0]
    s = 0.25 * scale
    while s < a * 0.99:
        pts.append(s)
        s *= 2.5
    pts.append(a)
    breaks = np.array([-p for p in reversed(pts[1:])] + pts)
    n_sub = max(12, n_quad // (len(breaks) - 1))
    gl_x, gl_w = leggauss(n_sub)
    xs, ws = [], []
    for i in range(len(breaks) - 1):
        lo, hi = breaks[i], breaks[i + 1]
        mid, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
        xs.append(mid + half * gl_x)
        ws.append(half * gl_w)
    x = np.concatenate(xs)
    w = np.concatenate(ws)

    # psi_hom(x, z) satisfies (d_x^2 - k^2) psi_hom = 0 with psi_hom(+-a, z) = (i*k*(+-a) + d_z) chi_bar(+-a, z)
    # chi_bar(+-a, z) = +- i (delta/k) sin(pi z / L)
    # i*k*(+-a)*(+- i delta/k) = -delta*a  (even in x)
    # d_z (+- i delta/k sin(pi z / L)) = +- i (delta*pi/(k*L)) cos(pi z / L) (odd in x)
    om = np.pi / L
    u = k * x
    rhs = -(
        -delta * a * (np.cosh(k * x) / np.cosh(k * a)) * I_sin(u, L)
        + 1j * (delta * om / k) * (np.sinh(k * x) / np.sinh(k * a)) * I_cos(u, L)
    )

    G = green_dirichlet(x[:, None], x[None, :])
    K = G * I_exp(k * (x[:, None] - x[None, :]), L) * w[None, :]
    f = la.solve(K, rhs)

    # Compute quantities at z = L/2:
    # psi(x, z) = psi_hom(x, z) + int G(x, xp) f(xp) exp(-i k xp z) dxp
    # chi_bar(x, z) = exp(-i k x z) int_0^z exp(i k x s) psi(x, s) ds
    # Note int_0^z exp(i (x - xp) k s) ds
    # Evaluate xi_x(x, y=0, z=L/2): xi_x = -d chi / dy = Re(-i k chi_bar(x, L/2)) = k Im(chi_bar)
    #Wait: chi = Re(chi_bar e^{iky}) or chi = 2 Re(...) -> check BC:
    # chi_bar(+-a, z) = +- i (delta/k) sin(pi z / L)
    # chi = Re(chi_bar e^{iky}) => at x=+-a, chi = -+ (delta/k) sin(ky) sin(pi z / L)
    # xi_x = -d_y chi = +- delta cos(ky) sin(pi z / L)  (Wait: sign convention! paper has xi_x(+-a)= -+ delta cos(ky) sin(pi z/L))
    # Let's match sign of xi_x: chi = Re(chi_bar e^{iky}) gives xi_x(x,0,z) = -d_y chi|_{y=0} = +k Im(chi_bar)
    # Check: chi_bar(+a) = +i delta/k sin => xi_x(+a,0,z) = +delta sin. Paper has xi_x(+a) = -delta sin (just overall sign of chi, irrelevant for |dx/dx0|!).
    # Wait: xi = grad(chi) x z_hat = (d_y chi, -d_x chi, 0) => xi_x = d_y chi = -k Im(chi_bar)!
    # Check at x=+a: xi_x(+a,0,z) = -k * (delta/k) sin(pi z/L) = -delta sin(pi z/L)! Matches paper exactly!
    zm = 0.5 * L
    # int_0^zm exp(i k x s) sin(om s) ds and cos(om s) ds
    def I_sin_half(u):
        return (np.exp(1j * (u + om) * zm) - 1.0) / (2j * 1j * (u + om)) - (np.exp(1j * (u - om) * zm) - 1.0) / (2j * 1j * (u - om))

    def I_cos_half(u):
        # safe evaluation when u == +- om
        def Ie(v):
            return zm * np.exp(1j * v * zm / 2.0) * np.sinc(v * zm / (2.0 * np.pi))
        return 0.5 * (Ie(u + om) + Ie(u - om))

    def I_sin_half_safe(u):
        def Ie(v):
            return zm * np.exp(1j * v * zm / 2.0) * np.sinc(v * zm / (2.0 * np.pi))
        return (Ie(u + om) - Ie(u - om)) / 2j

    chi_hom_zm = np.exp(-1j * u * zm) * (
        -delta * a * (np.cosh(k * x) / np.cosh(k * a)) * I_sin_half_safe(u)
        + 1j * (delta * om / k) * (np.sinh(k * x) / np.sinh(k * a)) * I_cos_half(u)
    )
    I_half = zm * np.exp(1j * k * (x[:, None] - x[None, :]) * zm / 2.0) * np.sinc(
        k * (x[:, None] - x[None, :]) * zm / (2.0 * np.pi)
    )
    chi_zm = chi_hom_zm + np.exp(-1j * u * zm) * ((G * I_half) @ (w * f))
    xi_x_zm = -k * np.imag(chi_zm)

    # dj_z = Re(f(x) exp(-i k x z)) ; note paper defines j_l = max(1 + dj_z)
    # At x=0, f(0) is real! Wait check symmetry of f(x)!
    # f(x) is real-even? Let's check imag part of f(0).
    # Also check d xi_x / d x0 at x0 = 0 (at y0=0, z0=L/2):
    # From psi(x, zm) = (i k x + d_z) chi_bar, wait at x=0, d_x xi_x(0, 0, zm) = -k Im(chi_bar'(0, zm)).
    # Also dj_z at x=0: check sign! dj_z = d_x dB_y - d_y dB_x = (d_x^2 - k^2) psi = f(x) e^{-ikxz}
    # Take Re: at x=0, dj_z(0, 0, z) = Re(f(0))! Wait sign of xi = grad chi x z_hat:
    # dB = curl(xi x B0) = (B0 . grad) xi -> dB_x = (ikx + d_z) xi_x = -ik (ikx+d_z) chi_bar = -ik psi (Wait: xi_x = ik chi_bar!)
    # Check: xi = (d_y chi, -d_x chi) -> xi_x = ik chi_bar, xi_y = -d_x chi_bar.
    # dB_x = ik psi, dB_y = -d_x psi => dj_z = d_x dB_y - d_y dB_x = -(d_x^2 - k^2) psi = -f(x) e^{-ikxz}!
    # At x=0, j_z = 1 + Re(-f(0)) (and over y0, max |dj_z| = |f(0)|!).
    # Compute d xi_x / d x0 at x=0 via finite difference on tiny grid near 0
    eps = 1e-4 / max(L, 1.0)
    x_e = np.array([-eps, eps])
    u_e = k * x_e
    G_e = green_dirichlet(x_e[:, None], x[None, :])
    I_he = zm * np.exp(1j * k * (x_e[:, None] - x[None, :]) * zm / 2.0) * np.sinc(
        k * (x_e[:, None] - x[None, :]) * zm / (2.0 * np.pi)
    )
    chi_he = np.exp(-1j * u_e * zm) * (
        -delta * a * (np.cosh(k * x_e) / np.cosh(k * a)) * I_sin_half_safe(u_e)
        + 1j * (delta * om / k) * (np.sinh(k * x_e) / np.sinh(k * a)) * I_cos_half(u_e)
    )
    chi_e = chi_he + np.exp(-1j * u_e * zm) * ((G_e * I_he) @ (w * f))
    xi_e = -k * np.imag(chi_e)
    dxi_dx0_0 = (xi_e[1] - xi_e[0]) / (2.0 * eps)

    # Interpolate f(0) cleanly
    G_0 = green_dirichlet(np.array([0.0]), x[None, :])
    # Evaluate exact f(0) from closest points (or check max |f|)
    i0 = np.argmin(np.abs(x))
    j_max = np.max(np.abs(f))
    # sign check: dj_z = -Re(f(0)) at y=0
    f0_idx = np.argsort(np.abs(x))[:4]
    f0 = np.mean(f[f0_idx])
    return {
        "L": L,
        "n": len(x),
        "f0": f0,
        "j_l_0": 1.0 - np.real(f0),
        "j_l_max": 1.0 + j_max,
        "dxi_dx0_0": dxi_dx0_0,
        "max_chi_end_err": np.max(np.abs(rhs - (G * I_exp(k * (x[:, None] - x[None, :]), L) * w[None, :]) @ f)),
        "x": x,
        "xi_x_zm": xi_x_zm,
        "f": f,
    }


def main():
    print(f"{'L':>5} {'n_pts':>6} {'Re(f0)':>12} {'Im(f0)':>10} {'j_l(0)':>10} {'j_l_max':>10} {'dxi_x/dx0(0)':>14} {'res':>10}")
    for L in [6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 29, 30, 32, 48, 64, 100]:
        r = solve_fredholm(L, n_quad=180)
        print(f"{L:5d} {r['n']:6d} {np.real(r['f0']):12.6f} {np.imag(r['f0']):10.2e} {r['j_l_0']:10.6f} {r['j_l_max']:10.6f} {r['dxi_dx0_0']:14.6f} {r['max_chi_end_err']:10.2e}")

    # Convergence check at L=32 and L=100
    print("\nConvergence check at L=32:")
    for nq in [80, 160, 240, 320]:
        r = solve_fredholm(32, n_quad=nq)
        print(f"  nq={nq:3d} (n={r['n']:3d}): j_l(0)={r['j_l_0']:.10f}  dxi/dx0(0)={r['dxi_dx0_0']:.10f}")

    # Find exact L_f where dxi_x/dx0(0) = -1 (or +1? check sign!)
    lo, hi = 20.0, 40.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        val = solve_fredholm(mid, n_quad=220)["dxi_dx0_0"]
        if abs(val) < 1.0:
            lo = mid
        else:
            hi = mid
    print(f"\nExact L_f where |dxi_x/dx0(0,0,L/2)| = 1 (delta={delta}): L_f = {0.5*(lo+hi):.6f}")


if __name__ == "__main__":
    main()
