#!/usr/bin/env python3
"""Check the two Hankel orders, principal planes and units on an analytic field."""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
from scipy.special import jv
import analyze_spectra as analysis


def main():
    # Cover all Bessel arguments used in the focused calculations, including 0.
    x = np.r_[0., np.geomspace(1.e-10, .5, 150), np.linspace(.5, 400., 8000)]
    for order, got in zip((0, 2), analysis.bessel02(x)):
        err = np.max(np.abs(got - jv(order, x)))
        print(f"J{order} maximum absolute difference from direct evaluation {err:.3g}")
        assert err < 2.e-14

    # A finite number of cycles, no taper, a Fourier bin exactly at q=1.
    n, cycles = 128, 5
    wavelength, w = 2.e-6, 2.5e-6
    dt = cycles * wavelength / (analysis.C0 * n)
    signal = np.cos(2*np.pi*cycles*np.arange(n)/n)
    omega = 2*np.pi*analysis.C0/wavelength
    scale = analysis.EPS0*omega**2/(4*np.pi**3*analysis.C0) * (np.pi*w**2*n*dt/2)**2
    # Set ex=exp(-u^2), eplus=0.4*u^2*ex on the half grid, u = r/w.
    # Choose integer-grid E_phi so that the centering average is exact here.
    for nr in (500, 1000):
        dr = 5*w/nr
        u = (np.arange(nr) + .5)*dr/w
        ex = np.exp(-u**2)
        plus = .4*u**2*ex
        ep = np.empty(nr+1)
        ep[0] = -1
        for i in range(nr):
            ep[i+1] = 2*(plus[i] - ex[i]) - ep[i]
        f = analysis.compute_farfield(np.outer(signal, ex+plus), np.outer(signal, ep),
                                     dt, dr, n_theta=91, use_window=False, nfft=n, q_max=1.1)
        iw = np.argmin(abs(f["q"]-1))
        np.testing.assert_allclose(f["q"][iw], 1, rtol=1.e-14)
        th = np.deg2rad(f["theta_deg"])
        # Apart from the common prefactor pi*w^2 the Hankel transforms are
        # exp(-b) and .4*b*exp(-b), b=(k_perp w/2)^2.
        b = (np.pi*w*np.sin(th)/wavelength)**2
        p = (1-.4*b)**2*np.exp(-2*b)
        s = (1+.4*b)**2*np.exp(-2*b)*np.cos(th)**2
        errs = [np.max(np.abs(f[k][iw]/scale - target))
                for k, target in (("S_H",p), ("S_E",s), ("S_avg",.5*(p+s)))]
        print(f"dr/w={dr/w:g}, max error relative to analytic axis, p, s, mean", *errs)
        assert max(errs) < .2*(dr/w)**2
    print("Analytic transform checks passed.")


if __name__ == "__main__":
    main()
