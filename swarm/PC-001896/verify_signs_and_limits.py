#!/usr/bin/env python3
"""Independent analytic checks for PC-001896.

These include scalar sign and fixed-interaction derivative tests. They do
not establish conservation of the truncated theory or convergence of the
many-variable kernel. The box is separately tested in point_check.py.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit, polygamma

ALPHA = (4.0 / (9.0 * np.pi)) ** (1.0 / 3.0)


def chi0_T0(q, nu):
    x = 0.5 * q
    u = abs(nu) / (2.0 * q) if q > 1e-12 else 1e30
    if q < 1e-8:
        return 1.0 if abs(nu) < 1e-12 else 0.0
    if u < 1e-12:
        if abs(x - 1.0) < 1e-12:
            return 0.5
        return 0.5 + (1.0 - x * x) / (4.0 * x) * np.log(abs((1.0 + x) / (1.0 - x)))
    t1 = (1.0 - x * x + u * u) / (8.0 * x) * np.log(((x + 1.0) ** 2 + u * u) / ((x - 1.0) ** 2 + u * u))
    t2 = 0.5 * u * (np.arctan((1.0 + x) / u) + np.arctan((1.0 - x) / u))
    return 0.5 + t1 - t2


def chi0_quad(q, nu, n_pts=80):
    cuts = sorted(set([0.0, 1.0] + ([0.5 * q] if 0.0 < 0.5 * q < 1.0 else [])))
    px, wx = np.polynomial.legendre.leggauss(n_pts)
    tot = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        p = 0.5 * (b - a) * px + 0.5 * (b + a)
        w = 0.5 * (b - a) * wx
        dp = q * q + 2.0 * p * q
        dm = q * q - 2.0 * p * q
        ang = np.log((nu * nu + dp * dp) / (nu * nu + dm * dm)) / (2.0 * p * q)
        tot += np.sum(w * p * p * ang)
    return tot


def I_Omega_closed(k, kp, c, l, z1, z2):
    a = z1 - l * l
    b = z2 - l * l
    u = 2.0 * l * k
    v = 2.0 * l * kp
    if u < 1e-12:
        return 4.0 * np.pi / (a * b) if v < 1e-12 else (2.0 * np.pi / (a * v)) * np.log((b + v) / (b - v))
    if v < 1e-12:
        return (2.0 * np.pi / (b * u)) * np.log((a + u) / (a - u))
    d = z1 - z2
    kdotkp = k * kp * c
    q2 = max(0.0, k * k + kp * kp - 2.0 * kdotkp)
    qa = d * d - 4.0 * l * l * q2
    qb = 2.0 * d * b - 8.0 * l * l * (kdotkp - kp * kp)
    qc = b * b - 4.0 * l * l * kp * kp
    if abs(qa) < 1e-14 * (abs(qb) + abs(qc) + 1e-30):
        I_f = 4.0 * np.pi * (1.0 / qc if abs(qb) < 1e-14 else np.log((qb + qc) / qc) / qb)
    else:
        disc = np.sqrt(qb * qb - 4.0 * qa * qc + 0j)
        r1 = (-qb + disc) / (2.0 * qa)
        r2 = (-qb - disc) / (2.0 * qa)
        if abs(r1 - r2) < 1e-9 * (1.0 + abs(r1)):
            rm = 0.5 * (r1 + r2)
            I_f = -4.0 * np.pi / (qa * rm * (1.0 - rm))
        else:
            I_f = 4.0 * np.pi * (np.log((1.0 - r1) / (-r1)) - np.log((1.0 - r2) / (-r2))) / (qa * (r1 - r2))
    if z1.imag * z2.imag < 0.0:
        x0 = -z2.imag / (z1.imag - z2.imag)
        Cx0 = x0 * z1.real + (1.0 - x0) * z2.real - l * l
        Dx0 = 2.0 * l * np.sqrt(max(0.0, x0 * x0 * k * k + (1.0 - x0) ** 2 * kp * kp + 2.0 * x0 * (1.0 - x0) * kdotkp))
        if abs(Cx0) < Dx0:
            negR = (a * a - u * u) * (b * b - v * v) - (a * b - u * v * c) ** 2
            I_f += 4.0 * np.pi ** 2 / np.sqrt(negR + 0j)
    return I_f


def I_Omega_scaled(k, kp, c, l, z1, z2):
    # Algebraically rescaled form used by the batched triangle routine.
    a, b, u, v = z1-l*l, z2-l*l, 2*k*l, 2*kp*l
    ra, rb = np.sqrt(a*a-u*u+0j), np.sqrt(b*b-v*v+0j)
    if ra.imag*a.imag < 0:
        ra = -ra
    if rb.imag*b.imag < 0:
        rb = -rb
    z = (a*b-u*v*c)/(ra*rb)
    if abs(z-1) < 1.e-4:
        h = z-1
        val = 1+h*(-1/3+h*(2/15-2*h/35))
    else:
        r = np.sqrt(z*z-1+0j)
        if z.real < 0:
            r = -r
        val = np.log(z+r)/r
    return (4*np.pi/(ra*rb))*val


def I_Omega_quad(k, kp, c, l, z1, z2):
    a = z1 - l * l
    b = z2 - l * l
    u = 2.0 * l * k
    v = 2.0 * l * kp
    s0 = np.sqrt(max(0.0, 1.0 - c * c))

    def f(cc):
        A = a + u * cc
        B = b + v * c * cc
        D = -v * s0 * np.sqrt(max(0.0, 1.0 - cc * cc))
        s = np.sqrt(B * B - D * D + 0j)
        if abs(B + s) < abs(B - s):
            s = -s
        return 2.0 * np.pi / (A * s)

    pts = [p for p in [-a.real / u if u > 0 else 9.0, -b.real / (v * c) if abs(v * c) > 0 else 9.0] if -1 < p < 1]
    re = quad(lambda x: f(x).real, -1, 1, points=pts, epsabs=1e-10, epsrel=1e-11, limit=200)[0]
    im = quad(lambda x: f(x).imag, -1, 1, points=pts, epsabs=1e-10, epsrel=1e-11, limit=200)[0]
    return re + 1j * im


def azim_exact(A, B):
    s = np.sqrt(A * A - B * B + 0j)
    if abs(A + s) < abs(A - s):
        s = -s
    return 1.0 / s


def main():
    max_l = max(abs(chi0_T0(q, nu) - chi0_quad(q, nu)) for q, nu in [(0.05, 0.2), (0.5, 1.0), (1.5, 0.3), (2.0, 2.0), (3.5, 5.0)])
    print(f"[1] Lindhard dynamic max err: {max_l:.2e}")
    assert max_l < 1e-13

    cases = [
        (1.00, 1.00, 0.30, 0.80, 0.05j, 0.15j),
        (1.00, 1.00, 0.30, 0.80, 0.05j, -0.15j),
        (1.13, 2.31, 0.574, 1.43, -1.452 + 0.034j, -0.923 - 0.016j),
        (1.62, 2.33, 0.999, 2.08, -1.025 - 0.709j, -1.081 - 0.054j),
        (1.00, 1.00, -0.999, 1.00, 0.005j, -0.005j),
        (1.00, 1.00, 1.00, 0.80, 0.05j, 0.05j),
        (1.00, 1.00, 1.00, 0.80, 0.05j, -0.15j),
        (0.98, 1.03, 1.00, 0.05, 0.04+0.031j, -0.06-0.031j),
    ]
    max_io = max(abs(algorithm(*a) - I_Omega_quad(*a))/abs(I_Omega_quad(*a))
                 for algorithm in (I_Omega_closed,I_Omega_scaled) for a in cases)
    print(f"[2] Both triangle formulas vs adaptive quad max rel err: {max_io:.2e}")
    assert max_io < 1e-11

    phi = np.linspace(0, 2.0 * np.pi, 2000, endpoint=False)
    max_az = max(abs(azim_exact(A, B) - np.mean(1.0 / (A + B * np.cos(phi))))
                 for A, B in [(0.3 + 0.2j, -1.5), (-0.3 + 0.2j, -1.5), (-0.05j, -2.0), (2.5 + 0.1j, 0.8)])
    print(f"[3] Azimuthal exact integral max err: {max_az:.2e}")
    assert max_az < 1e-14

    T = 1.0
    U = 0.2
    ws = (2 * np.arange(-1000, 1000) + 1) * np.pi * T
    G = 1.0 / (1j * ws)
    w0 = ws[1000]
    chi0_0 = -T * np.sum(G * G)
    sig_ex = U ** 2 / (4j * w0)
    sig_diag = (+2.0 - 1.0) * U ** 2 * T * chi0_0 * (1.0 / (1j * w0))
    print(f"[4] Hubbard atom: chi0={chi0_0.real:.6f} (exact 0.25), Sig2 rel err={abs(sig_ex-sig_diag)/abs(sig_ex):.2e}")
    assert abs(sig_ex - sig_diag) / abs(sig_ex) < 1e-3

    dw = 1e-5
    for name, Wf in [
        ("Holstein", lambda nu: -0.2 * 0.6 / (nu * nu + 0.09)),
        ("Plasmon", lambda nu: 0.2 * (1.0 - 0.7 * 0.09 / (nu * nu + 0.09))),
    ]:
        sp = -T * np.sum(Wf(w0 - ws) / (1j * (ws + dw)))
        sm = -T * np.sum(Wf(w0 - ws) / (1j * (ws - dw)))
        dSig = -(sp - sm) / (2j * dw)
        Lam = -T * np.sum(Wf(w0 - ws) * G * G)
        print(f"[5] Fixed-transfer derivative ({name}): -dSig/diw={dSig.real:.8f}, Lam={Lam.real:.8f}, diff={abs(dSig-Lam):.2e}")
        assert abs(dSig - Lam) < 1e-10

    # Static 3D U limit: -T sum GG(q, w, w) -> finite-T Lindhard chi0(q, 0; T) (with p <= 4.5)
    T2 = 0.05
    M = 2000
    ws2 = (2 * np.arange(-M, M) + 1) * np.pi * T2
    cuts = [0.0, 0.5, 0.7, 1.0, 1.3, 2.0, 2.5, 4.5]
    gx, gw = np.polynomial.legendre.leggauss(32)
    ps, wps = [], []
    for a, b in zip(cuts[:-1], cuts[1:]):
        ps.append(0.5 * (b - a) * gx + 0.5 * (b + a))
        wps.append(0.5 * (b - a) * gw)
    p = np.concatenate(ps)
    wp = np.concatenate(wps)
    q = 1.0
    z2 = 1j * ws2[:, None] + 1.0
    G1 = 1.0 / (1j * ws2[:, None] - (p[None, :] ** 2 - 1.0))
    ang = np.log((z2 - (p[None, :] - q) ** 2) / (z2 - (p[None, :] + q) ** 2)) / (2.0 * p[None, :] * q)
    val = -T2 * np.sum(wp[None, :] * p[None, :] ** 2 * G1 * ang)
    # Tail of -G1 G2 through 1/omega^4 after summing both signs.
    # The angular integral uses dc (not dc/2) in this normalized check.
    h = 2*np.pi*T2
    tail2 = 2*T2*polygamma(1,M+.5)/h**2
    tail4 = 2*T2*polygamma(3,M+.5)/(6*h**4)
    xi = p*p-1.
    second = 3*xi**2 + 3*xi*q*q + q**4 + 4*p*p*q*q/3
    corrected = val.real + 2*np.sum(wp*p*p*(tail2-tail4*second))
    # Independent Fermi-function form, split at the angular logarithm.
    def integrand(x):
        return x*expit((1-x*x)/T2)*np.log((q+2*x)/abs(q-2*x))/q
    ref_T = quad(integrand,0,4.5,points=[q/2,1.],epsabs=1.e-12,epsrel=1.e-12)[0]
    ref_0 = chi0_T0(q, 0.0)
    print(f"[6] 3D static-U q=1.0: -T sum GG={val.real:.6f}, with tail={corrected:.8f}, "
          f"finite-T chi0={ref_T:.8f} (T=0: {ref_0:.5f})")
    assert abs(corrected-ref_T)<1.e-6

    # Exact UEG scaling check
    wp_1 = 4.0 * np.sqrt(ALPHA * 1.0 / (3.0 * np.pi))
    qtf_1 = np.sqrt(4.0 * ALPHA * 1.0 / np.pi)
    assert abs(wp_1 ** 2 / qtf_1 ** 2 - 4.0 / 3.0) < 1e-14
    print(f"[7] Exact 3D ratio wp^2/qTF^2 = {wp_1**2/qtf_1**2:.15f} (exact vF^2/3 = 4/3)")
    # 1/(2 k^2) * H_n at p=k and the corrected off-diagonal moment.
    maxerr = 0.
    for nc in (4, 5, 12, 24, 48):
        c, v = np.polynomial.legendre.leggauss(nc)
        k = 1.05
        gl = np.dot(v/2,1/(2*k*k*(1-c)))
        harmonic = np.sum(1/np.arange(1,nc+1))/(2*k*k)
        maxerr = max(maxerr,abs(gl-harmonic))
        for p in (k-1.e-6,k+.05,3.15):
            L = np.log((k+p)/abs(k-p))/(2*k*p)
            q2 = (k-p)**2+2*k*p*(1-c)
            # h(c)=1+q^2(1-c), with h(1)=1 and exact mean L+1.
            raw = np.dot(v/2,(1+q2*(1-c))/q2)
            corrected = raw + (L-np.dot(v/2,1/q2))
            maxerr = max(maxerr,abs(corrected-L-1))
    # Test the actual polar weights, including the corner at c1=c2=1.
    # For h=1+q1^2(1-c1)+q2^2(1-c2)+q1^2 q2^2 g(c1)g(c2)
    # either choice of g below gives exact mean L1*L2+L2+L1+1/9.
    smooth=[]
    for nc in (24,48):
        u,v=np.polynomial.legendre.leggauss(nc)
        theta=np.pi*(1+u)/2
        c=np.r_[np.cos(theta),1.]
        dw=np.pi*v*np.sin(theta)/4
        def polar_leg(k,p):
            L=np.log((k+p)/abs(k-p))/(2*k*p)
            q2=(k-p)**2+2*k*p*(1-c)
            wt=dw/q2[:-1]
            return q2,np.r_[wt,L-wt.sum()],L
        a,wa,la=polar_leg(1.,1.-1e-7)
        err_at_order=0.
        for kp in (1.,1.03):
            b,wb,lb=polar_leg(kp,1.-1e-7)
            f=1+np.add.outer(a*(1-c),b*(1-c))
            exact=la*lb+la+lb+1/9
            # g(1)=0. The last term has no forward subtraction.
            g=c*(1-c)
            h=f+np.outer(a*g,b*g)
            maxerr=max(maxerr,abs(wa@h@wb-exact))
            # g(1)=1. Off the singular radius, q^2(1)=(k-p)^2 is
            # nonzero. The subtracted quadrature of q^2 c^2/q^2
            # contains an extra endpoint weight times (k-p)^2.
            h=f+np.outer(a*c*c,b*c*c)
            difference=wa@h@wb-exact
            correction=(1/3+wa[-1]*a[-1])*(1/3+wb[-1]*b[-1])-1/9
            maxerr=max(maxerr,abs(difference-correction))
            err_at_order=max(err_at_order,abs(difference))
        smooth.append(err_at_order)
    print(f"[8] Diagonal harmonic-number relation and forward subtraction: {maxerr:.2e}")
    assert maxerr < 2.e-11
    print(f"    Two-leg smooth remainder, 24 to 48: {smooth[0]:.3g} to {smooth[1]:.3g}")
    assert smooth[1]<smooth[0]/100 and smooth[1]<2.e-9

    # Check the integrated radial moment against direct integration, including
    # a split at its logarithmic singularity.
    err = []
    for k in (.09,.9774,1.,2.9,4.14):
        K = 4.5
        exact = K/2+(K*K-k*k)*np.log((K+k)/(K-k))/(4*k)
        direct = quad(lambda p:p*np.log((p+k)/abs(p-k))/(2*k),0,K,
                      points=[k],epsabs=2.e-11,epsrel=2.e-11)[0]
        err.append(abs(direct-exact))
    print(f"[9] Radial log moment vs adaptive integration: {max(err):.2e}")
    assert max(err) < 1.e-9
    print("ALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
