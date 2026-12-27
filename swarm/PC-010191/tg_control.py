#!/usr/bin/env python3
"""Finite-ring free-fermion control for PC-010191. Use --run to regenerate.

The tridiagonal Fourier Hamiltonian avoids a time split. Point samples of the
Liouville profile are evaluated independently on the fermion momentum grid.
The band comparison instead uses the continuous characteristic function from
collisionless.py at the same k values as the direct discrete quantum sum.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.ndimage import gaussian_filter1d
from scipy.special import ellipk, ellipkinc, ellipj, roots_legendre
from collisionless import B, SIG, gaussian, PATH as ORBITS
from compute_summary import power_law_fit, band

PATH = Path(__file__).resolve().parent / "data" / "review" / "tg_control.npz"
ELLS = (40, 80, 160, 320, 640)
TRAPS = (0.4, 0.5, 0.6, 0.9, 1.)
TIMES = (1., 2.)
A = .7
SMOOTH = .08


def quantum(ell, V, cutoff):
    """Unit-normalized probabilities on p_j=2 pi j/ell for a periodic gas."""
    dp = 2*np.pi/ell
    jmax = int(np.ceil(cutoff/dp))
    p = dp*np.arange(-jmax, jmax+1)
    n0 = A*(np.exp(-0.5*((p-B)/SIG)**2)+np.exp(-0.5*((p+B)/SIG)**2))
    energies, S = eigh_tridiagonal(p*p, np.full(len(p)-1, V/2))
    use = n0 > 1.e-16
    q = []
    for tau in TIMES:
        t = tau*ell/(2*B)
        phase = np.exp(-1j*energies*t)
        evolved = (S*phase) @ S[use].T
        q.append((np.abs(evolved)**2 @ n0[use])/np.sum(n0[use]))
    np.testing.assert_allclose(np.sum(q, axis=1), 1., atol=3.e-12, rtol=0.)
    return p, np.asarray(q), float(n0.sum())


def euler_samples(lam, V, order):
    """Backtrack (theta, lambda) by the incomplete elliptic integral.

    Split positive theta at the separatrix and cluster points there. Pair
    +/-theta, then use inversion symmetry to obtain the negative rapidities.
    The output h(lambda) has continuum normalization before sampling.
    """
    a = np.sqrt(2*V)
    x = lam[lam >= 0][:, None]
    if len(x)*2-1 != len(lam):
        raise ValueError("need symmetric odd grid")
    z, w = roots_legendre(order)
    z = (z+1)*.5
    theta_star = np.arccos(np.minimum(1., x/a))
    full = np.zeros((len(TIMES), len(x)))
    # The interval vanishes for the trapped branch if lambda>=a.
    for librating in (True, False):
        length = theta_star if librating else np.pi/2-theta_star
        theta = theta_star + (-1 if librating else 1)*length*z**3
        weights = (1.5/np.pi)*length*z**2*w
        p = np.hypot(x, a*np.sin(theta))
        b = np.maximum(a, p)
        m = np.minimum((np.minimum(p, a)/b)**2, np.nextafter(1., 0.))
        K = ellipk(m)
        if librating:
            # sin(theta)=sqrt(m)*sn(u), lambda=p*cn(u)
            u = ellipkinc(np.arccos(np.clip(x/p, 0, 1)), m)
            u[x[:, 0] == 0] = K[x[:, 0] == 0]
        else:
            u = ellipkinc(theta, m)
        for j, t in enumerate(TIMES):
            for sign in (-1, 1):
                back = (sign*u - np.pi*b*t/B + K) % (2*K) - K
                orig = p*ellipj(back, m)[1 if librating else 2]
                full[j] += np.sum(weights*gaussian(orig), axis=1)
    return np.concatenate((full[:, :0:-1], full), axis=1)


def generate():
    data = {"tau": TIMES, "ell": ELLS, "V": TRAPS, "cutoffs": (2.8, 3.4),
            "orders": (256, 512)}
    for ell, V in [(ell, 1.) for ell in ELLS]+[(ELLS[-1], v) for v in TRAPS[:-1]]:
        tag = f"ell{ell}_V{V}_"
        print("evolving", tag, flush=True)
        p, q, n = quantum(ell, V, data["cutoffs"][-1])
        small_p, small_q, _ = quantum(ell, V, data["cutoffs"][0])
        pad = (len(p)-len(small_p))//2
        data[tag+"p"] = p
        data[tag+"N"] = n
        data[tag+"q"] = q
        data[tag+"q_low"] = np.pad(small_q, ((0, 0), (pad, pad)))
        if V == 1.:
            data[tag+"h_low"] = euler_samples(p, V, data["orders"][0])
            data[tag+"h"] = euler_samples(p, V, data["orders"][-1])
    PATH.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(PATH, **data)


def errors(p, q, h):
    # Normalize the sampled continuum separately. This retains momentum-grid
    # sampling effects at small ell even when the angular integral is resolved.
    h = h/h.sum(axis=1, keepdims=True)
    delta = p[1]-p[0]
    smooth = lambda x: gaussian_filter1d(x, SMOOTH/delta, axis=1, mode="constant", truncate=8)
    rel = lambda a, b: np.linalg.norm(a-b, axis=1)/np.linalg.norm(b, axis=1)
    return np.array([rel(q, h), rel(smooth(q), smooth(h))]).T


def summarize():
    errs = []
    drift = []
    with np.load(PATH) as data, np.load(ORBITS) as cl:
        print("V0=1   ell  expected N   (raw, smoothed)*2   sampled classical mass before renormalization")
        for ell in ELLS:
            tag = f"ell{ell}_V1.0_"
            p, q, h = [data[tag+k] for k in ("p", "q", "h")]
            e = errors(p, q, h)
            errs.append(e)
            drift.append(np.max(abs(e-errors(p, q, data[tag+"h_low"]))))
            print(f"{ell:5d}  {float(data[tag+'N']):.5f}", " ".join(f"{x:.5g}" for x in e.flat),
                  " ".join(f"{x:.7g}" for x in h.sum(axis=1)*2*np.pi/ell))
        errs = np.asarray(errs)
        for j, t in enumerate(TIMES):
            raw = power_law_fit(ELLS, errs[:, j, 0])
            sm = power_law_fit(ELLS[1:], errs[1:, j, 1])
            print(f"t={t}: raw fit 40..640 %.4f (se %.4f), sm fit 80..640 %.4f (se %.4f)" %
                  (raw[0], raw[1], sm[0], sm[1]))
        print("max change in reported errors on angular refinement", max(drift))
        cutoff_errors = [np.max(np.sum(abs(data[f]-data[f+"_low"]), axis=1))
                         for f in data if f.endswith("_q")]
        print("max L1 change of probabilities on cutoff refinement", max(cutoff_errors))
        print("ell=640   V0    B[80:160] (quantum, Euler) for tau=1,2")
        k = cl["k"]
        for v in TRAPS:
            i = np.flatnonzero(cl["V"] == v)[0]
            p, q = data[f"ell640_V{v}_p"], data[f"ell640_V{v}_q"]
            Fq = np.abs(q @ np.cos(p[:, None]*k[None, :]))
            line = []
            for j, t in enumerate(TIMES):
                ti = np.flatnonzero(cl["tau"] == t)[0]
                fc = abs(cl["F"][i, -1, :, ti].sum(axis=0))
                line.extend([band(k, Fq[j], 80, 160)[0], band(k, fc/fc[0], 80, 160)[0]])
            print(f"{v:.2f} " + " ".join(f"{x:.5g}" for x in line))
    return errs, max(drift), max(cutoff_errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="recompute archived profiles")
    if parser.parse_args().run:
        generate()
    summarize()
