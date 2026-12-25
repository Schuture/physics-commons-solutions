#!/usr/bin/env python3
"""
Reproducible exact-diagonalization and analytic benchmark suite for Part (ii) of PC-015866:
Small-x asymptotics of W(x) for x = R_{nu,mu_0} = min_{mu != nu} |lambda_nu - lambda_mu| / |I^{(sigma)}_{mu,nu}|,
where I^{(sigma)}_{mu,nu} = sum_r A_{mu,r} |A_{nu,r}|^sigma A_{nu,r} for the d-dimensional Anderson model
with uniform box disorder eps_r in [-W/2, W/2] and nearest-neighbor hopping J = 1.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 part2_resonance_ed.py [--out part2_summary.json]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import json
import time
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def R_over_t_2site(c, sigma):
    if c <= 0.0 or c >= 1.0:
        return np.inf
    denom = (1.0 - c * c) * abs(((1.0 + c) * 0.5) ** (0.5 * sigma) - ((1.0 - c) * 0.5) ** (0.5 * sigma))
    return np.inf if denom == 0.0 else 4.0 / denom


def kappa_sigma(sigma):
    cs = np.concatenate([np.linspace(1e-6, 0.99, 4000), 1.0 - np.logspace(-2, -10, 4000)])
    vals = np.array([R_over_t_2site(c, sigma) for c in cs])
    idx = int(np.argmin(vals))
    lo, hi = cs[max(0, idx - 2)], cs[min(len(cs) - 1, idx + 2)]
    res = minimize_scalar(lambda c: R_over_t_2site(c, sigma), bounds=(lo, hi), method="bounded")
    return float(res.fun)


def K_sigma(sigma):
    val, _ = quad(lambda th: abs(np.cos(th) ** sigma - np.sin(th) ** sigma), 0.0, np.pi / 4, epsrel=1e-10)
    return float(val)


def inv_mu_1d(W):
    """Exact (1/W) int_{-W/2}^{W/2} d eps0 / mu(eps0) for W > 2e."""
    def mu_e(e):
        a, b = 0.5 * W + e, 0.5 * W - e
        t1 = a * np.log(a) if a > 0 else 0.0
        t2 = b * np.log(b) if b > 0 else 0.0
        return (t1 + t2 - W) / W
    if W <= 2.0 * np.e:
        return None
    val, _ = quad(lambda e: 1.0 / mu_e(e), -0.5 * W, 0.5 * W, epsrel=1e-8)
    return float(val / W)


def build_H(d, L, W, rng, bc="periodic"):
    N = L ** d
    H = np.diag(rng.uniform(-0.5 * W, 0.5 * W, size=N))
    if d == 1:
        for i in range(L - 1):
            H[i, i + 1] = H[i + 1, i] = -1.0
        if bc == "periodic" and L > 2:
            H[0, L - 1] = H[L - 1, 0] = -1.0
    elif d == 2:
        for x in range(L):
            for y in range(L):
                i = x * L + y
                for dx, dy in ((1, 0), (0, 1)):
                    nx, ny = x + dx, y + dy
                    if bc == "periodic":
                        nx %= L; ny %= L
                        j = nx * L + ny
                        if j != i:
                            H[i, j] = H[j, i] = -1.0
                    elif 0 <= nx < L and 0 <= ny < L:
                        j = nx * L + ny
                        H[i, j] = H[j, i] = -1.0
    elif d == 3:
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    i = (x * L + y) * L + z
                    for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                        nx, ny, nz = x + dx, y + dy, z + dz
                        if bc == "periodic":
                            nx %= L; ny %= L; nz %= L
                            j = (nx * L + ny) * L + nz
                            if j != i:
                                H[i, j] = H[j, i] = -1.0
                        elif 0 <= nx < L and 0 <= ny < L and 0 <= nz < L:
                            j = (nx * L + ny) * L + nz
                            H[i, j] = H[j, i] = -1.0
    return H


def sample_pair_W(d, L, W, sigmas, nreal, edges, bc="periodic", seed=100, r_cut=None):
    rng = np.random.default_rng(seed)
    res = {s: [] for s in sigmas}
    iprs = {s: [] for s in sigmas}
    pns = []
    for _ in range(nreal):
        H = build_H(d, L, W, rng, bc)
        ev, ec = eigh(H)
        aa = np.abs(ec)
        A2 = ec * ec
        pns.append(float(np.mean(1.0 / np.sum(A2 * A2, axis=0))))
        dl = np.abs(ev[:, None] - ev[None, :])
        mask_cut = None
        if r_cut is not None:
            peak = np.argmax(A2, axis=0)
            pc = np.array(np.unravel_index(peak, (L,) * d))
            dp = np.abs(pc[:, :, None] - pc[:, None, :])
            if bc == "periodic":
                dp = np.minimum(dp, L - dp)
            mask_cut = np.sqrt(np.sum(dp * dp, axis=0)) > r_cut
        for s in sigmas:
            B = (ec * A2) if s == 2.0 else ((aa ** s) * ec)
            ipr = np.sum(A2 * A2, axis=0) if s == 2.0 else np.sum(aa ** (s + 2.0), axis=0)
            iprs[s].append(float(np.mean(ipr)))
            I = ec.T @ B
            with np.errstate(divide="ignore", invalid="ignore"):
                R = np.where(np.abs(I) > 1e-300, dl / np.abs(I), np.inf)
            np.fill_diagonal(R, np.inf)
            if mask_cut is not None:
                R = np.where(mask_cut, np.inf, R)
            res[s].append(np.min(R, axis=0))
    widths = np.diff(edges)
    out = {
        "d": d, "L": L, "W": W, "bc": bc, "nreal": nreal, "r_cut": r_cut,
        "mean_PN": float(np.mean(pns)), "edges": edges.tolist(), "sigmas": {}
    }
    for s in sigmas:
        xs = np.concatenate(res[s])
        h, _ = np.histogram(xs, bins=edges)
        dens = h / (len(xs) * widths)
        err = np.sqrt(h) / (len(xs) * widths)
        out["sigmas"][str(s)] = {
            "N_modes": int(len(xs)),
            "min_x": float(xs.min()),
            "K_sigma": K_sigma(s),
            "kappa_sigma": kappa_sigma(s),
            "mean_IPR": float(np.mean(iprs[s])),
            "counts": h.tolist(),
            "dens": dens.tolist(),
            "err": err.tolist(),
        }
    return out


def sample_plaquette_2x2(W=4.0, n_total=2000000, seed=12345):
    rng = np.random.default_rng(seed)
    H0 = np.array([[0, -1, -1, 0], [-1, 0, 0, -1], [-1, 0, 0, -1], [0, -1, -1, 0]], dtype=float)
    bs = 50000
    rmins = []
    for start in range(0, n_total, bs):
        m = min(bs, n_total - start)
        eps = rng.uniform(-0.5 * W, 0.5 * W, size=(m, 4))
        H = np.broadcast_to(H0, (m, 4, 4)).copy()
        idx = np.arange(4)
        H[:, idx, idx] = eps
        ev, ec = np.linalg.eigh(H)
        I = np.einsum("mki,mkj->mij", ec, ec ** 3)
        dl = np.abs(ev[:, :, None] - ev[:, None, :])
        with np.errstate(divide="ignore", invalid="ignore"):
            R = np.where(np.abs(I) > 1e-300, dl / np.abs(I), np.inf)
        R[:, idx, idx] = np.inf
        rmins.append(np.min(R, axis=1).ravel())
    xs = np.concatenate(rmins)
    edges = np.array([1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0])
    h, _ = np.histogram(xs, bins=edges)
    w = np.diff(edges)
    return {
        "W": W, "N_modes": int(len(xs)), "min_x": float(xs.min()),
        "edges": edges.tolist(), "counts": h.tolist(),
        "dens": (h / (len(xs) * w)).tolist(),
        "err": (np.sqrt(h) / (len(xs) * w)).tolist(),
    }


def sample_3d_local_pair_vs_triplet(W=25.0, L=8, K=10, nreal=40, n_per_real=250, seed=9200):
    rng = np.random.default_rng(seed)
    N = L ** 3
    rp, rt = [], []
    for _ in range(nreal):
        H = build_H(3, L, W, rng, "periodic")
        ev, ec = eigh(H)
        A2 = ec * ec
        O2 = A2.T @ A2
        np.fill_diagonal(O2, -1.0)
        for nu in rng.choice(N, size=n_per_real, replace=False):
            partners = np.argpartition(O2[:, nu], -K)[-K:]
            Anu, enu = ec[:, nu], ev[nu]
            Ap, ep = ec[:, partners], ev[partners]
            Ip = np.abs(Ap.T @ (Anu ** 3))
            dp = np.abs(enu - ep)
            rp.append(float(np.min(np.where(Ip > 1e-300, dp / Ip, np.inf))))
            best_t = np.inf
            for a in range(K):
                Aa, ea = Ap[:, a], ep[a]
                Ab, eb = Ap[:, a + 1:], ep[a + 1:]
                if Ab.shape[1] == 0:
                    continue
                I1 = np.abs((Anu * Anu * Aa) @ Ab); d1 = np.abs(ea + eb - 2.0 * enu)
                I2 = np.abs((Anu * Aa) @ (Ab * Ab)); d2 = np.abs(enu + ea - 2.0 * eb)
                I3 = np.abs((Anu * Aa * Aa) @ Ab); d3 = np.abs(enu + eb - 2.0 * ea)
                best_t = min(
                    best_t,
                    float(np.min(np.where(I1 > 1e-300, d1 / I1, np.inf))),
                    float(np.min(np.where(I2 > 1e-300, d2 / I2, np.inf))),
                    float(np.min(np.where(I3 > 1e-300, d3 / I3, np.inf))),
                )
            rt.append(best_t)
    edges = np.array([3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0])
    w = np.diff(edges)
    out = {"W": W, "L": L, "K": K, "N_modes": len(rp), "edges": edges.tolist()}
    for nm, arr in [("pair_loc", rp), ("triplet_loc", rt)]:
        a = np.array(arr)
        h, _ = np.histogram(a, bins=edges)
        out[nm] = {
            "min_x": float(a.min()), "counts": h.tolist(),
            "dens": (h / (len(a) * w)).tolist(),
            "err": (np.sqrt(h) / (len(a) * w)).tolist(),
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="part2_summary.json")
    args = ap.parse_args()
    t0 = time.time()
    summary = {}

    # 1. Exact 2-site constants K_sigma and kappa_sigma
    summary["two_site_constants"] = {
        str(s): {"K_sigma": K_sigma(s), "kappa_sigma": kappa_sigma(s)}
        for s in [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 50.0]
    }

    # 2. Exact hard gap in 1D L=3 fixed BC vs soft vanishing in 2x2 plaquette
    e_gap = np.array([1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0])
    summary["1d_L3_fixed_gap"] = sample_pair_W(1, 3, 4.0, [2.0], 50000, e_gap, bc="fixed", seed=101)
    summary["plaquette_2x2"] = sample_plaquette_2x2(4.0, 2000000, seed=12345)

    # 3. 1D Blackwell renewal + IPR_{sigma/2+1} test across W and sigma
    e_1 = np.array([3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1])
    sigs = [0.5, 1.0, 2.0, 4.0, 6.0, 10.0]
    summary["1d_W20_sigma"] = sample_pair_W(1, 150, 20.0, sigs, 400, e_1, seed=1010)
    summary["1d_W20_sigma"]["inv_mu"] = inv_mu_1d(20.0)
    summary["1d_W40_sigma"] = sample_pair_W(1, 150, 40.0, sigs, 400, e_1, seed=1040)
    summary["1d_W40_sigma"]["inv_mu"] = inv_mu_1d(40.0)

    # 4. 2D and 3D sigma-law checks
    summary["2d_W30_sigma"] = sample_pair_W(2, 24, 30.0, sigs, 30, e_1, seed=2020)
    summary["3d_W50_sigma"] = sample_pair_W(3, 10, 50.0, sigs, 20, e_1, seed=3030)

    # 5. L-convergence for 1D (W=10), 2D (W=30), and 3D (W=60)
    e_23 = np.array([3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1])
    summary["1d_W10_Lconv"] = {
        str(L): sample_pair_W(1, L, 10.0, [2.0], nr, e_23, seed=4000 + L)
        for L, nr in [(20, 4000), (40, 2000), (80, 1000), (160, 500)]
    }
    summary["2d_W30_Lconv"] = {
        str(L): sample_pair_W(2, L, 30.0, [2.0], nr, e_23, seed=5000 + L)
        for L, nr in [(12, 80), (18, 40), (24, 30), (32, 16)]
    }
    summary["3d_W60_Lconv"] = {
        str(L): sample_pair_W(3, L, 60.0, [2.0], nr, e_23, seed=8000 + L)
        for L, nr in [(6, 60), (8, 30), (10, 20), (12, 16), (14, 6)]
    }

    # 6. 3D packet-radius cutoff r_cut and local pair vs local triplet
    summary["3d_W25_rcut"] = {
        str(rc): sample_pair_W(3, 10, 25.0, [2.0], 16, e_1, seed=9100, r_cut=rc)
        for rc in [2.0, 3.0, 4.0, 5.0, 6.0, None]
    }
    summary["3d_W25_local_pair_vs_triplet"] = sample_3d_local_pair_vs_triplet(25.0, 8, 10, 40, 250, seed=9200)

    # 7. Weak-W 1D turnover for sigma=2 vs sigma=6,10
    summary["1d_weakW"] = {
        f"W{int(W)}_L{L}": sample_pair_W(1, L, W, [2.0, 6.0, 10.0], nr, e_1, seed=6000 + L + int(W * 10))
        for W, L, nr in [(2.0, 250, 40), (2.0, 500, 15), (4.0, 400, 15), (10.0, 120, 300), (15.0, 120, 300), (40.0, 120, 400)]
    }

    summary["elapsed_s"] = round(time.time() - t0, 2)
    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {args.out} in {summary['elapsed_s']}s")


if __name__ == "__main__":
    main()
