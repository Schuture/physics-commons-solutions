#!/usr/bin/env python3
"""Independent finite-grid check of P, T and the two residual conventions.

No production extractor, FFT, complex spherical harmonics or SVD fit is
used here. The finite angular rule is intentionally retained. This checks
what the original free-wave calculation reports, not its physical validity.
"""
import itertools
import json
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from runtime import ARCHIVE


def read(name):
    return json.loads((ARCHIVE/name).read_text())


ells = np.arange(3, 7)
norms = np.sqrt((2*ells+1)/(4*np.pi*(ells-1)*ells*(ells+1)*(ells+2)))
derivatives = [Legendre.basis(l).deriv(2) for l in ells]


def polar(mu):
    # N_l2 * P_l''(mu). The remaining (1-mu**2) and azimuthal dependence
    # will be supplied by the two quadratic transverse components of n.
    return np.stack([c*f(mu) for c,f in zip(norms,derivatives)])


def matrix(kL, mu, w, b1_model=None):
    # Direct integration of the radial phase in x=k*chi and exact azimuthal
    # integration. The latter is also exact on all posted uniform phi grids
    # for a template aligned with the polar axis (orders 0 and 4).
    x, v = leggauss(24)
    x = kL*(x+1)/2
    weights = np.pi/2 * w * (1-mu**2)**2
    phases = mu[:,None,None]+np.array([1.,-1.])[None,:,None]
    terms = np.exp(1j*phases*x)
    if b1_model is not None:
        # B1 only. This test changes the model fitted to a recorded sky.
        # The original phases are normalized to h'_s(eta_r)/k.
        eta_r, eta_e = 4., np.cbrt(28.)
        k = kL/(eta_r-eta_e)
        eta = eta_r-x/k
        terms *= 1+(eta**3-eta_e**3)/(3*eta_e**3)
        if b1_model == "free_radiation":
            sk = np.array([1.,-1.])[:,None]*k
            terms *= eta_r/eta*(1/eta+1j*sk)/(1/eta_r+1j*sk)
        else:
            assert b1_model == "constant"
    line = terms @ (v*kL/2)
    return (polar(mu)*weights) @ line


def measure(z, L, distance, a, H, b1_model=None):
    shape = z.shape[:3]
    q, nphi = z.shape[3:]
    assert nphi == q and q >= 8
    mu, w = leggauss(q)
    azimuth = np.arange(nphi)*2*np.pi/nphi
    az, m = np.meshgrid(azimuth, mu)
    rho = np.sqrt(1-m**2)
    rays = np.stack([rho*np.cos(az), rho*np.sin(az), m]).reshape(3,-1)
    weights = np.repeat(w, nphi)*(2*np.pi/nphi)
    Z = z.reshape(-1,q*nphi)
    mono = Z.mean(0) @ weights/(4*np.pi)
    Z = (Z-mono)/(1+mono)
    X = np.indices(shape).reshape(3,-1) / np.array(shape)[:,None]
    bins = {}
    max_signal = 0.
    # Signed tag frequencies, omitting the Nyquist component.
    ranges = [range(-((n-1)//2), (n-1)//2+1) for n in shape]
    for wave in itertools.product(*ranges):
        radius = np.linalg.norm(wave)
        j = int(np.floor(radius+.5))
        if j < 1 or j > min(6,shape[0]//2-1):
            continue
        khat = np.asarray(wave)/radius
        e = np.cross([0,0,1] if abs(khat[2]) < .9 else [1,0,0],khat)
        e /= np.linalg.norm(e)
        u,v = e @ rays, np.cross(khat,e) @ rays
        # Direct sum over the initial tags. At each direction the cosine
        # and sine combinations of Y_l,2 lead to these real polynomials.
        fk = np.exp(-2j*np.pi*(np.array(wave) @ X)) @ Z / Z.shape[0]
        transverse = np.stack([u*u-v*v,2*u*v],axis=1)
        b = (polar(khat @ rays)*(weights*fk)) @ transverse
        k = 2*np.pi*radius/L
        M = matrix(k*distance,mu,w,b1_model)
        Q, R = np.linalg.qr(M)
        c = np.linalg.solve(R, Q.conj().T @ b)
        T = 2*k*k*np.sum(abs(c.sum(axis=0))**2)/(12*a*a*H*H)
        signal = np.linalg.norm(b,axis=0)
        residual = np.linalg.norm(b-M@c,axis=0)
        max_signal = max(max_signal, max(signal))
        bins.setdefault(str(j),[]).append((T, signal, residual))

    assert set(bins) == {str(j) for j in range(1, min(6,shape[0]//2-1)+1)}
    for j, rows in bins.items():
        T, signal, residual = zip(*rows)
        s, d = np.ravel(signal), np.ravel(residual)
        cut = s > 1.e-6*max_signal
        values = {"P": 2*(s@s), "T": sum(T), "active_count": int(cut.sum()),
                  "pooled_relative_residual": np.sqrt((d@d)/(s@s))}
        if cut.any():
            values["mean_relative_residual"] = np.mean(d[cut]/s[cut])
        yield j, values


def b1_ray_fits():
    """Refit the actual fine-step chart N rays with each B1 model in Sec. 5.2."""
    name = "B1_0.05_N_q16_dt0.06_dl0.03"
    reference = read("b1_response.json")["B1_0.05"]["bins"]["1"]
    with np.load(ARCHIVE/"skies"/(name+".npz"), allow_pickle=False) as raw:
        z, L = raw["z"], float(raw["L"])
    rows = []
    for model,key in ((None,"original_on_affine_sky"),
                      ("constant","affine_constant_amplitude"),
                      ("free_radiation","affine_free_radiation")):
        fits = dict(measure(z,L,4.-np.cbrt(28.),4.,1./16.,model))
        T = fits["1"]["T"]
        rows.append((T, 100*(T/reference["omega_reference"]-1)))
        np.testing.assert_allclose(T,reference[key]["template_power"],rtol=1.e-4,atol=0.)
    return rows


def main():
    skies = read("sky_audit.json")
    checked = set()
    for label, summary in skies.items():
        if label.startswith(("2d128_sync","3d32_sync","quad64_")):
            a, H, distance = [summary[k] for k in ("a","H","L_com")]
        elif label.startswith(("B1_", "B2_", "scalar_")):
            a, H, distance = 4., 1./16., 4.-28**(1/3)
        elif label.startswith("A_"):
            a, H, distance = 1., 1., 2.5
        else:
            raise ValueError("Unrecognized sky: "+label)
        with np.load(ARCHIVE/"skies"/(label+".npz"), allow_pickle=False) as raw:
            z, L = raw["z"], float(raw["L"])
        errors = []
        for j, values in measure(z,L,distance,a,H):
            if not values["active_count"]:
                assert j not in summary["mean_relative_residual"]
                assert j not in summary["active_count"]
            for field, val in values.items():
                reference = summary[field].get(j, 0)
                err = abs(val/reference-1) if reference else abs(val)
                errors.append(err)
                np.testing.assert_allclose(val, reference, rtol=1.e-7, atol=0.,
                                           err_msg=f"{label} {j} {field}")
        print(f"{label:22s} direct sums vs archive, max relative difference {max(errors):.3g}")
        checked.add(label)
    assert {"A_N", "B1_0.05_N", "B2_0.01_N", "2d128_sync", "3d32_sync"} <= checked
    assert checked == set(skies)
    print("B1 chart N, q=16, bin 1, all rays at epsilon=0.05")
    for label,(T,bias) in zip(("original","W","W plus free expansion"),b1_ray_fits()):
        print(f"{label:22s} T1 {T:.9e}, signed bias {bias:+.6f}%")


if __name__ == "__main__":
    main()
