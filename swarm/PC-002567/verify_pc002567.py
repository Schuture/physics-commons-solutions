"""Small-lattice, normalization, WHAM and scaling checks for PC-002567."""
import argparse
import csv
import itertools
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sym_gilt import (
    build_diluted_clock_sym, build_diluted_xy_sym, build_blume_capel_sym,
    sym_gilttnr_step, sym_extract_cft,
)
from analyze_umbrella_ext import load_umb, solve_wham
from xy_barriers import chain_wham
from refit import trend_with_log
from scipy.special import iv


def z2x2_from_tensor(T):
    """Direct contraction for the small discrete cases in this test."""
    if T.shape[0] > 10:
        raise ValueError("Use z2x2_from_sym for large tensors")
    return float(np.einsum("aebf,cfde,bgah,dhcg->", T, T, T, T).real)


def z2x2_from_sym(A):
    """Trace of a two-site transfer matrix squared on the small torus.

    A dense row contraction fits in memory for these checks (leg size <= 33).
    Contract the two vertical bonds first. With K[r,l,s,t] equal to
    sum_{p,q} T[p,r,q,l] T[q,s,p,t], glue right legs to left legs across
    the two rows. This avoids enumerating a large dictionary of pair blocks.
    """
    T = A.to_dense()
    K = np.tensordot(T, T, axes=([0, 2], [2, 0]))
    return float(np.einsum("abcd,badc->", K, K).real)


def z2x2_brute_clock(beta, mu, p, phantom=True):
    """Exact brute-force 2x2 periodic torus sum over (eta_i, k_i) for small p."""
    # 4 sites in 2x2 periodic lattice: (0,0)=0, (1,0)=1, (0,1)=2, (1,1)=3
    # Each site connects to 2 distinct neighbors, each counted TWICE (wrap-around):
    # horizontal bonds: (0,1), (1,0), (2,3), (3,2) -> 4 bonds!
    # vertical bonds:   (0,2), (2,0), (1,3), (3,1) -> 4 bonds!
    # Total 8 bonds (4 sites * 4 half-bonds / 2 = 8 bonds on 2x2 periodic torus!).
    bonds = [(0, 1), (0, 1), (2, 3), (2, 3), (0, 2), (0, 2), (1, 3), (1, 3)]
    ang = 2.0 * np.pi * np.arange(p) / p
    cos_m = np.cos(ang[:, None] - ang[None, :])
    Z = 0.0
    for etas in itertools.product((0, 1), repeat=4):
        n_occ = sum(etas)
        occ_sites = [i for i in range(4) if etas[i] == 1]
        emp_mult = (p ** (4 - n_occ)) if phantom else 1.0
        ebase = np.exp(beta * mu * n_occ) * emp_mult
        if n_occ == 0:
            Z += ebase
            continue
        for ks in itertools.product(range(p), repeat=n_occ):
            k_full = [0, 0, 0, 0]
            for idx, s in enumerate(occ_sites):
                k_full[s] = ks[idx]
            E = 0.0
            for i, j in bonds:
                if etas[i] and etas[j]:
                    E -= cos_m[k_full[i], k_full[j]]
            Z += ebase * np.exp(-beta * E)
    return float(Z)


def z2x2_brute_bc(beta, D):
    bonds = [(0, 1), (0, 1), (2, 3), (2, 3), (0, 2), (0, 2), (1, 3), (1, 3)]
    Z = 0.0
    for ss in itertools.product((-1, 0, 1), repeat=4):
        E = sum(-ss[i] * ss[j] for i, j in bonds) + D * sum(s * s for s in ss)
        Z += np.exp(-beta * E)
    return float(Z)


def xy_2x2_weights(T, D):
    """Unnormalized weights of n=0,...,4 on the normalized-angle torus."""
    z = np.exp(-D/T)
    bessel = iv(np.arange(33), 2/T)
    cycle = bessel[0]**4 + 2*np.sum(bessel[1:]**4)
    return np.array([1, 4*z, (2+4*bessel[0])*z**2, 4*bessel[0]**2*z**3, cycle*z**4])


def test_tensors():
    print("[1] Exact 2x2 torus partition functions (brute force vs sym_gilt tensors):")
    for p, beta, mu in [(2, 1.4, -0.8), (5, 1.8, -0.9)]:
        Zb = z2x2_brute_clock(beta, mu, p, phantom=True)
        At = build_diluted_clock_sym(beta, mu, p, phantom=True).to_dense()
        Zt = z2x2_from_tensor(At)
        rel = abs(Zt - Zb) / Zb
        print(f"  p={p} beta={beta} mu={mu}: brute={Zb:.12e} tnr={Zt:.12e} rel_err={rel:.2e}")
        assert rel < 1e-12, f"Mismatch p={p}: {rel}"
        row = z2x2_from_sym(build_diluted_clock_sym(beta, mu, p, phantom=True))
        assert abs(row/Zb - 1) < 1e-12

    # Exact Blume-Capel equivalence: Z_clock(p=2, beta, mu) = 2^4 * Z_BC(beta, D = -mu + ln(2)/beta)
    beta, D = 1.0 / 0.60858, 1.96582
    mu_eq = -D + np.log(2.0) / beta
    Z_bc_brute = z2x2_brute_bc(beta, D)
    Z_bc_tnr = z2x2_from_tensor(build_blume_capel_sym(beta, D).to_dense())
    Z_p2_tnr = z2x2_from_tensor(build_diluted_clock_sym(beta, mu_eq, 2, phantom=True).to_dense())
    rel1 = abs(Z_bc_tnr - Z_bc_brute) / Z_bc_brute
    rel2 = abs(Z_p2_tnr / 16.0 - Z_bc_brute) / Z_bc_brute
    print(f"  BC equivalence: brute={Z_bc_brute:.12e} bc_tnr={Z_bc_tnr:.12e} (rel={rel1:.2e}) p2/16={Z_p2_tnr/16:.12e} (rel={rel2:.2e})")
    assert rel1 < 1e-12 and rel2 < 1e-12

    # Exact phantom-spin shift identity on p=8: Z_phantom(mu) = p^4 * Z_nophantom(mu - ln(p)/beta)
    beta, mu, p = 2.0, -0.7, 8
    Zp = z2x2_from_tensor(build_diluted_clock_sym(beta, mu, p, phantom=True).to_dense())
    Znp = z2x2_from_tensor(build_diluted_clock_sym(beta, mu - np.log(p) / beta, p, phantom=False).to_dense())
    rel_ph = abs(Zp - (p ** 4) * Znp) / Zp
    print(f"  p=8 phantom shift: rel_err={rel_ph:.2e}")
    assert rel_ph < 1e-12

    # Cutoff U(1) tensor vs the normalized p=32 angular quadrature.
    beta, mu = 1.5, -0.5
    Zxy = z2x2_from_sym(build_diluted_xy_sym(beta, mu, n_max=10))
    Zp32 = z2x2_from_sym(build_diluted_clock_sym(beta, mu, 32, phantom=True)) / (32.0 ** 4)
    rel_xy = abs(Zxy - Zp32) / Zxy
    print(f"  U(1) XY vs p=32/32^4: xy={Zxy:.12e} p32={Zp32:.12e} rel_err={rel_xy:.2e}")
    assert rel_xy < 1e-12

    # For normalized angle integrals, there are 4 adjacent and 2 diagonal
    # occupied pairs on a 2x2 torus. An occupied triple forms a two-edge
    # path. All four occupied sites form one cycle, so the Fourier index
    # on every edge is identical. Each edge is doubled by the periodicity.
    print("[2] Vector Blume-Capel weight from occupied sites only vs XY tensor:")
    T, D = 0.420, 1.15
    Z_vector = xy_2x2_weights(T, D).sum()
    xy = z2x2_from_sym(build_diluted_xy_sym(1/T, -D, n_max=10))
    err = abs(xy/Z_vector - 1)
    print(f"  T={T} D={D}, vector Z={Z_vector:.12g} XY Z(mu=-D)={xy:.12g} rel_err={err:.3g}")
    assert err < 1e-9
    print("  Gaussian lower locking thresholds for reference:")
    for p in (5, 6, 7, 8, 12):
        dh_1 = 2.0 / (p * p)
        bups_1 = (p * p) / (8.0 * np.pi)
        print(f"  p={p:2d}: Delta_h(T_1)={dh_1:.5f}, beta*Upsilon(T_1)={bups_1:.4f} (upper BKT: Delta_h=0.125, beta*Upsilon={2/np.pi:.4f})")


def test_wham_exact():
    print("[3] Synthetic 2-window WHAM recovery test (exact known bimodal log Z):")
    rng = np.random.default_rng(42)
    n_occ = np.arange(0, 101, dtype=float)
    true_lZ = np.log(np.exp(-0.5 * ((n_occ - 25.0) / 8.0) ** 2) + 0.5 * np.exp(-0.5 * ((n_occ - 75.0) / 8.0) ** 2))
    beta, mu_ref = 2.0, 0.0
    wins = [
        {"w": 0, "lo": 0, "hi": 60, "mu": 0.0},
        {"w": 1, "lo": 40, "hi": 100, "mu": 0.02},
    ]
    C = np.zeros((2, len(n_occ)))
    for w, wi in enumerate(wins):
        m = (n_occ >= wi["lo"]) & (n_occ <= wi["hi"])
        lw = true_lZ + beta * (wi["mu"] - mu_ref) * n_occ
        pr = np.zeros_like(n_occ)
        pr[m] = np.exp(lw[m] - lw[m].max())
        pr /= pr.sum()
        C[w] = rng.multinomial(2000000, pr)
    rec_lZ, _, err, ov = solve_wham(C, wins, n_occ, beta, mu_ref)
    chain_lZ, chain_ov, residual = chain_wham(C, wins, n_occ, beta, mu_ref)
    assert chain_ov == min(ov) and residual < 1e-9
    np.testing.assert_allclose(rec_lZ, chain_lZ, rtol=0, atol=1e-8)
    rec_lZ -= rec_lZ[25]
    ref = true_lZ - true_lZ[25]
    mask = (n_occ >= 15) & (n_occ <= 85)
    max_d = float(np.max(np.abs(rec_lZ[mask] - ref[mask])))
    dF_err = abs((rec_lZ[75] - rec_lZ[50]) - (ref[75] - ref[50]))
    print(f"  wham_err={err:.2e}, ov_min={min(ov)}, max|rec-true| on [15,85]={max_d:.4f}, |dF_err|={dF_err:.4f}")
    assert max_d < 0.05 and dF_err < 0.03


def test_fss_algebra():
    print("[4] Exact FSS exponent check for chi_rho = -d^2 f / dmu^2|_T (d=2):")
    d = 2.0
    # Blume-Capel exact: Delta_h=3/40, Delta_t=1/5, Delta_g=6/5
    yt_bc, yg_bc = d - 1.0 / 5.0, d - 6.0 / 5.0
    print(f"  BC tricritical: 2*y_t-d={2*yt_bc-d:.3f} (exact 8/5=1.600), y_t+y_g-d={yt_bc+yg_bc-d:.3f}, 2*y_g-d={2*yg_bc-d:.3f}, y_g={yg_bc:.3f}")
    # arXiv:2609.13110 proposal: Delta_t=0 => y_t=2, Delta_g=0.24 => y_g=1.76
    yt_p, yg_p = d - 0.0, d - 0.24
    print(f"  2609.13110 (Delta_t=0, Delta_g=0.24): bulk b^2*L^{2*yt_p-d:.2f}, cross 2b*L^{yt_p+yg_p-d:.2f}, pure-g L^{2*yg_p-d:.2f}")
    np.testing.assert_allclose([2*yt_p-d, yt_p+yg_p-d, 2*yg_p-d], [2, 1.76, 1.52])
    np.testing.assert_allclose([2*yt_bc-d, yt_bc+yg_bc-d, 2*yg_bc-d], [1.6, 0.6, -0.4])
    print(f"  If pure-g = 1.76 => Delta_g = {(d-1.76)/2:.3f}; if Delta_g = 0.21 => pure-g 2-2*Delta_g = {d-2*0.21:.3f}")


def test_bc_tnr_smoke():
    print("[5] Blume-Capel tricritical Z_2 Gilt-TNR smoke test (chi=24, it=3):")
    beta = 1.0 / 0.60858
    A = build_blume_capel_sym(beta, 1.96582)
    lf = 0.0
    for it in range(1, 4):
        A, lf, _, _ = sym_gilttnr_step(A, lf, chi=24, gilt_eps=6e-5)
    _, c, chi_inv, _, q_low = sym_extract_cft(A, lf, beta, 4 ** 3)
    dt = q_low[(0, 1)][1]
    dh = q_low[(1, 1)][0]
    dg = q_low[(0, 1)][2]
    print(f"  it=3 (L=8): c={c:.4f} (exact 0.700), chi_inv={chi_inv:.4f}, dt={dt:.4f} (0.200), dh={dh:.4f} (0.075), dg={dg:.4f} (1.200)")
    assert abs(c - 0.7) < 0.02 and abs(dt - 0.2) < 0.01 and abs(dh - 0.075) < 0.005



def test_barrier_refits():
    """Independent weighted-design-matrix check of the barrier fits."""
    root = Path(__file__).resolve().parent
    data = json.loads((root / "summary_results.json").read_text())
    rows = sorted((r for r in data["mc_runs"].values()
                   if (r["p"], r["T"]) == (8, 0.455) and r["ov_min"] >= 500),
                  key=lambda r: r["L"])
    L, F, E = np.array([(r["L"], r["dF"], r["dF_err"]) for r in rows]).T
    assert L.tolist() == [16, 24, 32, 48, 64, 96]
    with (root / "finite_size_fits.csv").open() as src:
        saved = {(int(r["Lmin"]), r["model"]): r for r in csv.DictReader(src)
                 if int(r["p"]) == 8 and float(r["T"]) == 0.455}
    claims = json.loads((root / "result.json").read_text())["barrier_test"]["rows"]
    assert len(claims) == len(L)-1
    print("[6] Weighted-design check of p=8, T=0.455 cutoff table:")
    for cut in L[:-1]:
        use = L >= cut
        n = int(use.sum())
        stats = [cut, n, n-2]
        for key, z in [("linear", L), ("log", np.log(L))]:
            X = np.column_stack((np.ones(n), z[use])) / E[use, None]
            y = F[use]/E[use]
            ab, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
            assert rank == 2
            se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)))
            chi2 = np.linalg.norm(y-X@ab)**2
            expected = saved[int(cut), key]
            assert int(expected["dof"]) == n-2
            fields = ["intercept", "se_intercept", "slope", "se_slope", "chi2"]
            np.testing.assert_allclose([ab[0], se[0], ab[1], se[1], chi2],
                                       [float(expected[k]) for k in fields], atol=1e-8, rtol=1e-8)
            stats.extend((ab[1], se[1], chi2))
        row = claims[len(L)-n]
        np.testing.assert_allclose(stats[:3], row[:3], rtol=0, atol=0)
        np.testing.assert_allclose(np.r_[stats[3:5],stats[6:8]],
                                   np.r_[row[3:5],row[6:8]], rtol=0, atol=5.01e-6)
        np.testing.assert_allclose([stats[5],stats[8]], [row[5],row[8]],
                                   rtol=0, atol=5.01e-5)
        print(f"  Lmin={cut:.0f}, s={stats[3]:+.6f}, q={stats[6]:+.6f}, dof={n-2}")
    y = F/E
    X = np.column_stack((np.ones_like(L), L, np.log(L))) / E[:, None]
    coeff, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    assert rank == 3
    cov = np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    corr = cov[1, 2]/(se[1]*se[2])
    chi2 = np.linalg.norm(y-X@coeff)**2
    joint = trend_with_log(rows)
    np.testing.assert_allclose(
        [*coeff, se[1], se[2], corr, chi2, len(L)-rank],
        [joint[k] for k in ("intercept", "s", "q", "se_s", "se_q", "corr", "chi2", "dof")],
        rtol=1e-10, atol=1e-12)
    print(f"  Both terms, s={coeff[1]:+.6f} +/- {se[1]:.6f}, corr(s,q)={corr:.4f}")


def test_xy_samplers():
    """Optional direct test of both C++ samplers against the exact 2x2 density."""
    print("[7] XY equilibrium density on a 2x2 torus, T=0.420 and D=1.15:")
    root = Path(__file__).resolve().parent
    T, D, R = 0.42, 1.15, 16
    n = np.arange(5)
    exact = xy_2x2_weights(T, D)
    target = np.average(n/4, weights=exact)
    print(f"  Normalized-angle prediction {target:.9f}")
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as work:
        env = dict(os.environ, TMPDIR=work)
        def run(cmd):
            return subprocess.check_output(cmd, cwd=work, env=env, text=True)

        for program, flags in [("mc_umbrella", []), ("xy_ramp", ["-DXY_TINY_TORUS"])]:
            run(["g++", "-O3", "-std=c++17", *flags, str(root / (program+".cpp")),
                 "-o", program])
        vacancies = np.array(run(["./xy_ramp", str(R)]).splitlines(), dtype=float)
        ramp = 1 - vacancies / (4*100000)
        umbrella = []
        prefix = str(Path(work) / "torus")
        for rep in range(1, R+1):
            # One unrestricted window. Warm-up tunes its chemical potential.
            run(["./mc_umbrella", "0", "2", str(T), str(-D), "0", "1", "1",
                 "10000", "100000", "1", str(4211000 + rep), prefix])
            hdr, windows, C, _, _ = load_umb(prefix)
            assert hdr["L"] == 2 and C.shape == (1, 5) and C.sum() == 100000
            # Reweight the actual production field back to the reference.
            weights = C[0] * np.exp((-D - windows[0]["mu"]) * n / T)
            umbrella.append(np.average(n/4, weights=weights))
        for name, values in [("umbrella", umbrella), ("local", ramp)]:
            assert len(values) == R
            est, se = np.mean(values), np.std(values, ddof=1)/np.sqrt(R)
            print(f"  {name:8s}  {est:.7f} +/- {se:.7f}  ({R} independent runs)")
            assert abs(est-target) < 5*se and abs(est-target) < 0.02


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samplers", action="store_true",
                        help="compile and test both Monte Carlo codes on the 2x2 torus")
    args = parser.parse_args()
    test_tensors()
    test_wham_exact()
    test_fss_algebra()
    test_bc_tnr_smoke()
    test_barrier_refits()
    if args.samplers:
        test_xy_samplers()
    print("Small-system and implementation checks passed.")
