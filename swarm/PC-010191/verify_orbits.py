#!/usr/bin/env python3
"""Independent checks in (y, lambda) of the pendulum-orbit calculation.

The optional --mesh check projects a backward RK4 solution with no elliptic
functions. The main orbit data use quadrature in energy and orbital phase.
"""
import argparse
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import ellipk
from collisionless import PATH, trapped


def bottom(V, B=1.):
    """Launch the peak centre at the minimum, stop at the first turn."""
    def flow(t, z):
        return z[1]/B, np.pi*V*np.sin(2*np.pi*z[0])/B

    def turn(t, z):
        return z[1]

    turn.direction = -1
    turn.terminal = True
    sol = solve_ivp(flow, (0., 2.), (0.5, B), events=turn, method="DOP853",
                    max_step=.02, rtol=5.e-13, atol=2.e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    y, lam = sol.y
    e = lam**2 + V*np.cos(2*np.pi*y)
    drift = abs(e-(B**2-V)).max()
    first = float(sol.t_events[0][0]) if sol.t_events[0].size else np.inf
    return first, lam[-1], drift


def reversed_integral(V, B, sigma):
    """Integrate the fraction of launch positions at each given |lambda|.

    Substitute lambda=sqrt(2V)*sin(angle) to smooth the cold fraction at the end.
    """
    a = np.sqrt(2*V)
    def integrand(angle):
        lam = a*np.sin(angle)
        pair = sum(np.exp(-.5*((lam-sign*B)/sigma)**2) for sign in (-1, 1))
        return (pair/(sigma*np.sqrt(2*np.pi)) * (1-2*angle/np.pi)*a*np.cos(angle))
    return quad(integrand, 0, np.pi/2, epsabs=1.e-14, epsrel=2.e-13)[0]


def rk4_profile(V, B, sigma, L, ny=256, nl=512, nstep=100):
    """Integrate from tau=1 back to tau=0, then sample g(lambda0)."""
    # Simultaneous inversion gives h(-lambda)=h(lambda). Use lambda>=0.
    x = ((np.arange(ny)[:, None]+0.5)/ny-0.5)
    p = np.arange(nl//2+1)[None, :]*(2*L/nl)
    dt = -1./nstep

    def velocity(y, lam):
        return lam/B, np.pi*V/B*np.sin(2*np.pi*y)

    for _ in range(nstep):
        a, b = velocity(x, p)
        c, d = velocity(x+.5*dt*a, p+.5*dt*b)
        e, f = velocity(x+.5*dt*c, p+.5*dt*d)
        h, j = velocity(x+dt*e, p+dt*f)
        x = x+(dt/6)*(a+2*c+2*e+h)
        p = p+(dt/6)*(b+2*d+2*f+j)
    g = sum(np.exp(-.5*((p-s*B)/sigma)**2) for s in (-1, 1))/(2*np.sqrt(2*np.pi)*sigma)
    h = g.mean(axis=0)
    return np.r_[h[:0:-1], h[:-1]]


def verify(mesh=False):
    largest_drift = 0.
    with np.load(PATH) as d:
        B, sig, L = float(d["B"]), float(d["sigma"]), float(d["L"])
        for width in (0.05, 0.1, 0.2):
            probs = [trapped(v, width) for v in (0.4, 0.5, 0.6)]
            check = [reversed_integral(v, B, width) for v in (0.4, 0.5, 0.6)]
            np.testing.assert_allclose(probs, check, rtol=5.e-12, atol=5.e-14)
            print(f"  sigma={width:g}  trapped at V=0.4, 0.5, 0.6:",
                  " ".join(f"{p:.8g}" for p in probs))
        for i, V in enumerate(d["V"]):
            frac = reversed_integral(V, B, sig)
            np.testing.assert_allclose(frac, d["fraction"][i], rtol=5.e-12, atol=5.e-14)
            turn, last, drift = bottom(V, B)
            largest_drift = max(largest_drift, drift)
            # The strengths used above threshold all turn before tau=2.
            if 2*V > B**2:
                expected = B*ellipk(B**2/(2*V))/(np.pi*np.sqrt(2*V))
                np.testing.assert_allclose(turn, expected, atol=2.e-10, rtol=0)
            elif not np.isinf(turn) or last <= 0:
                raise ArithmeticError(f"spurious turn at V0={V}")
            if 2*V == B**2:
                np.testing.assert_allclose(last, B/np.cosh(2*np.pi), atol=3.e-10, rtol=0)
            print(f"V={V:.2f} trapped={frac:.8g}  centre turn by 2 = "
                  + (f"{turn:.7f}" if np.isfinite(turn) else "no"))
            if mesh and V in (0.4, 0.5, 0.6):
                h = rk4_profile(V, B, sig, L)
                F = np.fft.rfft(np.fft.ifftshift(h)).real*(2*L/len(h))
                t = np.flatnonzero(d["tau"] == 1.)[0]
                ref = d["F"][i, -1, :, t].sum(axis=0)
                err = np.max(abs(F[:len(ref)]-ref))
                print(f"  maximum signed spectral error (RK4, tau=1, k<=200): {err:.3g}")
                if err > 2.e-5:
                    raise ArithmeticError("mesh comparison out of tolerance")
    print(f"max centre-orbit energy drift {largest_drift:.2g}")
    if largest_drift > 1.e-10:
        raise ArithmeticError("centre energy drift")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", action="store_true", help="also test spectra by RK4")
    verify(parser.parse_args().mesh)
