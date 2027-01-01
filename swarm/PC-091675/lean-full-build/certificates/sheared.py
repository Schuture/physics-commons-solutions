"""Certified opposite drifts for Landreman (arXiv:2609.26742v3), Section 3 (certifies Theorem 3.6 of the paper).

The parameters are eps=2, S=lambda=1. Each of two implementations must
certify every comparison. The divisions by the minor-radius variable k
have been cancelled analytically, so a box including k=0 is harmless.
All interval endpoints and comparison thresholds are rational or enclosed
by Arb from exact integers. No sampling, ODE discretization or quadrature.
"""
from flint import arb, acb, ctx

ctx.prec = 160


def interval(a, b, d):
    """Closed hull of balls containing a/d and b/d."""
    return (arb(a) / d).union(arb(b) / d)


f0 = 1 / (2 * (arb(2).sqrt() + 1).sqrt())


def coordinates(k, sign, zeta, angle):
    """chi = -sign*pi/2 + angle. x,y below denote Landreman's X,Y."""
    u, v = -sign * angle.sin(), -sign * angle.cos()
    x, y = k * u, k * v
    c = (1 - y*y).sqrt()
    nu = (2*zeta).sin()
    a = nu.cosh()
    xi = (nu.tanh()*y/c).atan() - (x/(a*a-y*y).sqrt()).asin()
    return u, v, x, y, c, nu, xi


def on_surface(k, sign, zeta, angle, h):
    """Differentiate the flux-surface formula for the scalar strength."""
    u, v, x, y, c, nu, xi = coordinates(k, sign, zeta, angle)
    dn = 2 * (2*zeta).cos()
    a, b = nu.cosh(), nu.sinh()
    t = (a*a-k*k).sqrt()
    sx, cx = xi.sin(), xi.cos()
    sigma = 1 + xi
    H = (4*sigma*sigma+4).sqrt()
    G = (H+dn)/2
    V = cx*cx + b*b
    f2 = V/(4*G) + x*x
    f = f2.sqrt()
    # Suffix c denotes (1/k) times the chi derivative. Suffix z is the
    # zeta derivative. Use the implicit formula (3.11) for sigma.
    sc = (-v - (sx*a*y/c + cx*b)*u)/t
    sz = (-sx*b*c + cx*a*y)*dn/t
    gc = 2*sigma*sc/H
    gz = 2*sigma*sz/H - 2*nu
    vc = -2*sx*cx*sc
    vz = -2*sx*cx*sz + 2*a*b*dn
    fc = ((vc - V*gc/G)/(4*G) + 2*u*y)/(2*f)
    fz = (vz - V*gz/G)/(8*G*f)
    # bz = B.grad(zeta), beta_c = B.r_chi / k, beta_z = B.r_zeta.
    bz = t/(2*G)
    if not bz > 0:
        raise ArithmeticError("uncertified toroidal velocity")
    shared = G/(H*H) * (c*k*sc + bz*sz)
    beta_c = sc*shared + u*x/c
    beta_z = sz*shared + t/2
    jac = G/(H*t*c)
    rate = c/bz
    along = fz + rate*k*fc
    radial = (2*h/f - 1) * (beta_c*fz - beta_z*fc)/(jac*f2)
    return rate, f-f0, along, radial


def cartesian(k, sign, zeta, angle, h):
    """Use the complex Cartesian components and differentiate in x,y,z."""
    u, v, x, y, c, nu, xi = coordinates(k, sign, zeta, angle)
    sigma = 1 + xi
    root = (sigma*sigma + 1).sqrt()
    a, b = (root-1).sqrt(), (root+1).sqrt()
    cz, sz = zeta.cos(), zeta.sin()
    w = acb(a*cz, b*sz)
    K = acb(b*cz, -a*sz)
    i = acb(0, 1)
    r = acb(c, y)  # exp(-i z)
    arg = acb(xi, nu)  # w*K - 1
    sn, cs = arg.sin(), arg.cos()
    horizontal = i*r*cs/(2*K)
    bx, by = horizontal.real, horizontal.imag
    f2 = bx*bx + by*by + x*x
    f = f2.sqrt()
    bzeta = (-a*sz*bx + b*cz*by)/(b*b*cz*cz + a*a*sz*sz)
    if not bzeta > 0:
        raise ArithmeticError("uncertified toroidal velocity")
    gk, gf = [], []
    for dw, dz in ((acb(1), 0), (i, 0), (acb(0), 1)):
        dK = w.conjugate()*dw.conjugate()/K
        dq = dw*K + w*dK
        dB = i*r/(2*K) * (-sn*dq - cs*(dK/K + i*dz))
        dX = -(r*(cs*dq - i*dz*sn)).real
        gk.append(u*dX - dz*c*v)
        gf.append((bx*dB.real + by*dB.imag + x*dX)/f)
    sx, sy, sz = gk
    fx, fy, fz = gf
    transverse = ((sy*x-sz*by)*fx + (sz*bx-sx*x)*fy + (sx*by-sy*bx)*fz)/f2
    along = (bx*fx + by*fy + x*fz)/bzeta
    return c/bzeta, f-f0, along, (2*h/f - 1)*transverse


def verify():
    h = f0 + interval(1, 2, 1000)
    counts = {"total": 0, "central": 0, "sides": 0, "edge": 0}
    for sign in (-1, 1):
        for i in range(10):
            k = interval(i, i+1, 500)
            for j in range(-32, 32):
                zeta = interval(j, j+1, 400)
                # Enclose solutions with |angle(0)| <= 1/100 using 0 < rate < 6.
                l, r = min(0, 6*j)-4, max(0, 6*(j+1))+4
                for m in range(5):
                    angle = interval(5*l + (r-l)*m, 5*l + (r-l)*(m+1), 2000)
                    box = (k, sign, zeta, angle, h)
                    results = [fn(*box) for fn in (on_surface, cartesian)]
                    if any(not a.overlaps(b) for a, b in zip(*results)):
                        raise ArithmeticError(("disjoint enclosures", sign, i, j, m))
                    center = -8 <= j < 8
                    edge = j in (-32, 31)
                    for rate, delta, along, drift in results:
                        ok = (0 < rate < 5 and 1 < 10*sign*drift < 5)
                        if center:
                            ok = ok and 2000*delta < 1
                        else:
                            ok = ok and (50*along > 1 if j >= 8 else -50*along > 1)
                        if edge:
                            ok = ok and 250*delta > 1
                        if not ok:
                            raise ArithmeticError((sign, i, j, m, results))
                    counts["total"] += 1
                    counts["central" if center else "sides"] += 1
                    counts["edge"] += int(edge)
    if list(counts.values()) != [6400, 1600, 4800, 200]:
        raise ArithmeticError(counts)
    print("PASS 160-bit Arb enclosures in surface and Cartesian formulas")
    print("PASS 6400 boxes, positive B.grad(zeta), 0 < dchi/dzeta < 5")
    print("PASS 1600 central boxes, f - f0 < 1/2000")
    print("PASS 4800 side boxes, sign(zeta) df/dzeta > 1/50 along the line")
    print("PASS 200 edge boxes, f - f0 > 1/250")
    print("PASS 6400 boxes, 1/10 < sign (e/mu) D_k < 1/2")


if __name__ == "__main__":
    verify()
