#!/usr/bin/env python3
"""Compare the independent orbit/DCT implementation with the posted FFT solver.

Requires results_review.json (regenerate with review_points.py). No numerical
answers are built into this test. Use --live for a short direct solver rerun.
"""
import argparse

from review_points import contour, direct, load, save
from reduced_kernel import Kernel


def compare(row, live=False):
    fs = contour(row["hartree"], **row["pair_grid"])
    kernel = Kernel(fs)
    static_error = max(abs(kernel.static(int(m)) - ev)
                       for m, ev in row["lam0_by_m"].items())
    ref = list(row["g0"].values()) + [row["four_g0_over_n"]]
    ref += row["temperatures"] + row["extra_temperatures"]
    if row["n"] == 20:
        ref += [row["g0_cap220"], row["four_g0_over_n_cap220"]]
    if live:
        ref = [direct(fs), direct(fs, T=1.0, cap=280)]
    checks = []
    for x in ref:
        val = kernel.solve(T=x["T_K"], g=x["g"], m=x["m"], cap=x["cap"],
                           cutoff=x["target"])
        assert val["Nh"] == x["Nh"] and 2 * val["M_odd"] == x["M"]
        assert abs(val["Lambda_actual_over_O0"] - x["Lambda_actual_over_O0"]) < 1.e-10
        checks.append(dict(reference=x["mu_Z"], reduced=val["mu_Z"],
                           difference=abs(val["mu_Z"] - x["mu_Z"]),
                           residual=val["residual"]))
    delta = max(c["difference"] for c in checks)
    maxres = max(c["residual"] for c in checks)
    assert static_error < 1.e-9 and delta < 1.e-6
    return dict(n=row["n"], D0=row["D0"], ne=row["ne"], comparisons=len(checks),
                max_abs_static=static_error, max_abs_dynamic=delta, max_residual=maxres)


def check_geometry():
    """Check the trial-state limits and reversal identity away from r=1."""
    import numpy as np
    from swmc_hartree import chiral_analytic_Bk2 as curvature
    for n in (4, 9, 20, 40):
        assert abs(curvature(n, 1.) - (n*n - 1)/6) < 1.e-10
        r = np.array([.1, .5, .95, .99999])
        np.testing.assert_allclose(curvature(n, r), curvature(n, 1./r), rtol=1.e-12)
        assert curvature(n, 0.) == 0.
    np.testing.assert_allclose(curvature(200, [.1, .5, .8]),
                               curvature(None, [.1, .5, .8]), rtol=1.e-12)


def check_symmetries_and_dense(row):
    """Verify H(k) C3/reflection symmetries and an unprojected dense Eliashberg kernel."""
    import math
    import numpy as np
    from swmc_hartree import G0_PH, HBAR_VS, build_H_batch
    from reduced_kernel import K_TO_EV

    rng = np.random.default_rng(13944)
    w_c3 = np.exp(2j * math.pi / 3.0)
    ca, sa = math.cos(2.0 * math.pi / 3.0), math.sin(2.0 * math.pi / 3.0)
    for n in (4, 9, 20, 40):
        u = rng.normal(scale=0.05, size=n)
        u -= u.mean()
        kx = rng.uniform(-0.5, 0.5, size=8)
        ky = rng.uniform(-0.5, 0.5, size=8)
        H = build_H_batch(kx, ky, n, u)
        assert np.max(np.abs(H - H.conj().transpose(0, 2, 1))) < 1.e-14
        assert np.max(np.abs(build_H_batch(kx, -ky, n, u) - H.conj())) < 1.e-14
        dc3 = np.array([w_c3**(-l) if s == 0 else w_c3**(-l - 1)
                        for l in range(n) for s in (0, 1)], dtype=np.complex128)
        H3 = build_H_batch(ca * kx - sa * ky, sa * kx + ca * ky, n, u)
        assert np.max(np.abs(dc3[None, :, None] * H * dc3.conj()[None, None, :] - H3)) < 1.e-13

    # Brute-force unprojected dense (Nh*N) x (Nh*N) kernel at n=4, T=1.0 K, cap=20
    fs = contour(row["hartree"], **row["pair_grid"])
    t = 1.0 * K_TO_EV
    N, Nh = fs["n_pts"], 20
    wn = (2.0 * np.arange(Nh) + 1.0) * math.pi * t
    kx, ky, w, dl, pidx = fs["kx"], fs["ky"], fs["wk"], fs["delta_eV"], fs["pair_idx"]
    wq2 = (HBAR_VS * 1.e-3 * np.hypot(kx[:, None] - kx[None, :], ky[:, None] - ky[None, :]))**2
    F = fs["u_p"].conj() @ fs["u_p"].T
    P = F * F[pidx[:, None], pidx[None, :]]
    absF2 = np.abs(F)**2
    amat = lambda nu: np.ones((N, N)) if nu == 0.0 else wq2 / (wq2 + nu * nu)
    Z = np.ones((Nh, N))
    for a in range(Nh):
        acc = sum(((amat(wn[a] - wn[b]) - amat(wn[a] + wn[b])) * absF2) @ (G0_PH * w)
                  for b in range(Nh))
        Z[a] = 1.0 + (math.pi * t / wn[a]) * acc
    zw = Z * wn[:, None]
    sq = np.sqrt(math.pi * t * w[None, :] * zw / (zw**2 + dl[None, :]**2))
    K = np.zeros((Nh * N, Nh * N), dtype=np.complex128)
    for a in range(Nh):
        for b in range(Nh):
            Am, Ap = amat(wn[a] - wn[b]), amat(wn[a] + wn[b])
            V = 0.5 * G0_PH * ((Am + Ap) * P - (Am[:, pidx] + Ap[:, pidx]) * P[:, pidx])
            K[a*N:(a+1)*N, b*N:(b+1)*N] = sq[a, :, None] * V * sq[b, None, :]
    assert np.max(np.abs(K - K.conj().T)) < 1.e-13
    bf = float(np.linalg.eigvalsh(0.5 * (K + K.conj().T))[-1])
    k = Kernel(fs)
    rk = max(k.solve(T=1.0, g=G0_PH, m=m, cap=20)["mu_Z"] for m in (0, 1, -1))
    assert abs(bf - rk) < 1.e-12


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--live", action="store_true",
                   help="run both solvers now at n=9, two temperatures")
    args = p.parse_args()
    check_geometry()
    data = load("results_review.json")
    check_symmetries_and_dense(next(r for r in data["table"] if r["n"] == 4))
    if args.live:
        print(compare(next(r for r in data["table"] if r["n"] == 9), live=True))
        return
    checks = []
    for r in data["table"] + data["density"] + [data["audit"]]:
        checks.append(compare(r))
        print(checks[-1], flush=True)
    summary = {k: max(x[k] for x in checks)
               for k in ("max_abs_static", "max_abs_dynamic", "max_residual")}
    summary["comparisons"] = sum(x["comparisons"] for x in checks)
    print(summary)
    save("results_reduction.json", dict(summary=summary, points=checks))


if __name__ == "__main__":
    main()
