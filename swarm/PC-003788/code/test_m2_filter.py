#!/usr/bin/env python3
"""Angular selection, emitter leakage, and a matched constant-amplitude wave.

Uses the production matrix and phase convention. All tests are synthetic.
The emitter example has zero input tensor and nonzero filtered power.
"""
import numpy as np
from scipy.special import sph_harm_y
from extract_spectrum import analyze_arrays, ray_dirs, transfer_matrix


def rotated_scalar():
    """A scalar quadrupole on the same angular grid as the small 3D runs.

    The polar axis of Y_lm is the wavevector (x). The quadrature itself
    has z as its polar axis. The product with Y_62 contains cos(8 phi_z),
    indistinguishable from 1 at eight equally spaced azimuths.
    """
    powers = {}
    for q in (8, 9, 12):
        mu, w = np.polynomial.legendre.leggauss(q)
        phi = np.arange(q)*2*np.pi/q
        nx = ray_dirs(mu, phi)[..., 0]
        # Unit test of the linear projection, irrespective of redshift units.
        tags = np.cos(2*np.pi*np.arange(4)/4)[:,None,None,None,None]
        z = tags*np.ones((1,4,4,1,1)) * (.5*(3*nx**2-1))
        sk = dict(nox=4, noy=4, noz=4, nmu=q, nphi=q, L=2*np.pi, R=1.,
                  tau_r=2., mus=mu, wmu=w, phis=phi, z=z, stats={})
        out = analyze_arrays(sk, 1., 1., 1., use_div_z=False, all_m=False)
        powers[q] = out["shell_m2"][1]
    np.testing.assert_allclose(powers[8], 4719*np.pi/35840, rtol=1.e-13)
    assert max(powers[9],powers[12]) < 1.e-29
    print("Rotated scalar quadrupole, P1", powers)


def check():
    mu, weight = np.polynomial.legendre.leggauss(64)
    phi = np.arange(32)*2*np.pi/32
    M, P = np.meshgrid(mu, phi, indexing="ij")
    W = weight[:, None] * (2*np.pi/len(phi))
    S = 1-M*M
    ls = np.arange(3, 7)
    kL = 5.
    cs = 1/np.sqrt(3.)
    local = S*np.cos(2*P)
    nonwave = (np.expm1(1j*(M-cs)*kL)/(1j*(M-cs)) + M + M**2
               + np.sqrt(S)*M*np.cos(P) + local)
    emitter = local*np.exp(1j*kL*M)

    def proj(z, m=2, levels=ls):
        return np.array([np.sum(W*np.conj(sph_harm_y(l, m, np.arccos(M), P))*z)
                         for l in levels])

    leak = max(np.max(abs(proj(nonwave,m))) for m in (-2, 2))
    projected_emitter = np.linalg.norm(proj(emitter))
    assert leak < 1.e-12
    assert abs(proj(local, levels=[2])[0]) > 1.
    assert projected_emitter > 0.1
    print(f"Unit scalar, vector and local quadrupole, maximum leakage {leak:.3e}")
    print(f"Emitter quadrupole at kL=5, norm of four m=2 coefficients {projected_emitter:.8f}")

    # An independent radial quadrature for both polarizations.
    x, wx = np.polynomial.legendre.leggauss(40)
    def wave(s):
        return sum(v*kL/2*np.exp(1j*(M+s)*(t+1)*kL/2) for t,v in zip(x,wx))
    A = np.array([0.8-0.3j, 0.8+0.3j])
    B = np.array([0.3+0.2j, -0.1-0.45j])
    z = 100*nonwave
    for j, s in enumerate((1,-1)):
        z += .5*S*(A[j]*np.cos(2*P)+B[j]*np.sin(2*P))*wave(s)
    ap, am = proj(z), proj(z, -2)
    design = transfer_matrix(kL, ls, mu, weight, phi)
    coefs = np.linalg.lstsq(design, np.stack([(ap+am)/2, (am-ap)/(2j)], axis=1), rcond=None)[0]
    truth = np.stack([A, B], axis=1)
    np.testing.assert_allclose(coefs, truth, rtol=0., atol=2.e-12)
    print(f"Matched wave, maximum coefficient error {np.max(abs(coefs-truth)):.3e}")


if __name__ == "__main__":
    check()
    rotated_scalar()
