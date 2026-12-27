"""Check finite-reference roots using a different Hankel integral and direct azimuth.

The evolved S(r) and its interpolation convention are shared with the scan.
The LL audit does not invoke the production LL or F_g evaluation routines.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import j1

HERE = Path(__file__).resolve().parent


def transform_by_parts(d, xb, ell):
    """Use d[r J1(lr)]/dr = l r J0(lr), integrating to the negligible S tail."""
    y = math.log(0.01/xb)
    j = np.searchsorted(d["Ys"], y)
    t = (y-d["Ys"][j-1])/(d["Ys"][j]-d["Ys"][j-1])
    r = d["r"]
    s = (1.-t)*d["S_au10"][j-1] + t*d["S_au10"][j]
    log_r = np.log(r)
    cs = CubicSpline(log_r, np.log(np.maximum(1.e-30,
                     -np.log(np.maximum(1.e-30, s)))), bc_type="natural")
    end = r[np.flatnonzero(s <= 1.e-14)[0]]
    # Split at each spline knot and keep panels at most half a Bessel period.
    nb = int(math.ceil(end*np.max(ell)/np.pi))
    cuts = np.unique(np.r_[np.linspace(0., end, nb+1), r[r < end]])
    z, w = np.polynomial.legendre.leggauss(12)
    half = np.diff(cuts)[:, None]/2
    rv = (cuts[:-1, None]+half*(1.+z)).ravel()
    dr = (half*w).ravel()
    v = np.log(rv)
    slope = cs(np.maximum(v, log_r[0]), 1)
    log_neg_log = cs(np.maximum(v, log_r[0])) + slope*np.minimum(v-log_r[0], 0.)
    a = np.exp(log_neg_log)
    # -r S'(r) = S(r) * [-ln S(r)] * d ln[-ln S(r)] / d ln r.
    integrand = dr*np.exp(-a)*a*slope
    edge = end*math.exp(-math.exp(cs(math.log(end))))*j1(ell*end)
    return (edge+j1(np.outer(ell, rv))@integrand)/(2.*np.pi*ell)


def vector_heights(d, xb, q2, L, angles):
    """Single log radial panel, linear xi rule, two Cartesian components."""
    x, wx = np.polynomial.legendre.leggauss(144)
    span = math.log(L/0.001)
    ell = 0.001*np.exp((1.+x)*span/2.)
    f = transform_by_parts(d, xb, ell)
    if np.any(f <= 0):
        raise ValueError("Nonpositive audit transform")
    w_l = (span/2.)*wx*ell**2*f
    z, wz = np.polynomial.legendre.leggauss(28)
    phi = np.pi*(1.+z)/2.
    lx = ell[:, None]*np.cos(phi)
    ly = ell[:, None]*np.sin(phi)
    weight = np.pi*w_l[:, None]*wz
    nodes, w = np.polynomial.legendre.leggauss(52)
    theta = np.asarray(angles)[:, None, None]
    h = np.zeros(len(angles))
    for xi, wi in zip(0.75+0.25*nodes, w/4.):
        k = math.sqrt(q2)*(1.-xi)*theta/(2.*xi)
        p2 = (k-lx)**2 + ly**2
        den = xi*k**2+(1.-xi)*p2
        square = (k/den - (k-lx)/p2)**2 + (ly/p2)**2
        h += wi*(1.-xi)/xi * np.sum(weight * k**2*p2*square, axis=(1, 2))
    return h


def full_refinement(d, row, ref):
    # The finite-angle check uses the original full-dipole routine at higher orders.
    from nec_cgc_parton import extended_transforms, nec_full_dipole
    xb = row["xB"]
    tab = extended_transforms(d, xb, fine=True)["au10"]
    def height(a):
        return nec_full_dipole(row["Q2"], xb, row["sqrt_s"]**2, [a], tab,
                               n_z=72, n_l=32, n_phi=32, l_max=200., split=True)[0]
    top = height(ref)
    new = brentq(lambda a: height(a)/top-.5, 1.e-5, ref)
    old = row["au10_checks"]["full_dipole"][str(ref)]["theta"]
    return {"refined": new, "nominal": old, "relative_change": new/old-1.}


def audit():
    raw = json.loads((HERE/"nec_cgc_parton_results.json").read_text())
    with np.load(HERE/"rcbk_dipoles.npz") as z:
        d = dict(z)
    checks = []
    # Include the largest finite-reference cutoff shift and largest full/LL difference.
    for sqs, xb, q2 in ((318., 3.e-3, 100.), (140., 1.e-3, 10.),
                        (3464., 1.e-5, 100.), (3464., 1.e-6, 10.)):
        row = next(r for r in raw["kinematic_scan"] if
                   (r["sqrt_s"], r["xB"], r["Q2"]) == (sqs, xb, q2))
        out = dict(sqrt_s=sqs, xB=xb, Q2=q2, LL={}, full={})
        for key in ("25", "200", "400"):
            refs = row["by_cut"][key]
            angles = [theta for a in refs for theta in (float(a), refs[a]["au10"]["theta"])]
            h = vector_heights(d, xb, q2, float(key), angles)
            out["LL"][key] = {a: dict(
                H_reference=float(h[2*i]),
                H_ref_relative_difference=float(h[2*i]/refs[a]["au10"]["H_ref"]-1.),
                root_residual=float(h[2*i+1]/h[2*i]-.5)) for i, a in enumerate(refs)}
        for ref in (0.5, 1.3):
            out["full"][str(ref)] = full_refinement(d, row, ref)
        checks.append(out)
    items = [v for r in checks for lim in r["LL"].values() for v in lim.values()]
    return dict(
        max_abs_residual=max(abs(r["root_residual"]) for r in items),
        max_relative_height_change=max(abs(r["H_ref_relative_difference"]) for r in items),
        max_relative_full_root_change=max(abs(f["relative_change"]) for r in checks for f in r["full"].values()),
        checks=checks)


if __name__ == "__main__":
    result = audit()
    print({k: v for k, v in result.items() if k != "checks"})
    (HERE/"angle_audit.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
