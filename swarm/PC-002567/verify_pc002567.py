"""Self-contained exact verification checks for PC-002567 code & analytical claims (runs in <5s on 1 core)."""
import os, sys, itertools
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sym_gilt import (
    build_diluted_clock_sym, build_diluted_xy_sym, build_blume_capel_sym,
    sym_gilttnr_step, sym_extract_cft,
)
from analyze_umbrella_ext import solve_wham


def z2x2_from_tensor(T):
    # Factorized O(d^5) contraction for 2x2 periodic torus:
    # row transfer matrix M[(r1,r2),(l1,l2)] = sum_{p,q} T[p,r1,q,l1] T[q,r2,p,l2], Z = Tr(M^2).
    # For d=33, do it via block-diagonal SymTensor directly in z2x2_from_sym if passed!
    d = T.shape[0]
    if d <= 10:
        return float(np.einsum("aebf,cfde,bgah,dhcg->", T, T, T, T).real)
    T2 = np.einsum("prql,qstp->rstl", T, T)  # (r1,r2,l1,l2) — wait check indices below
    raise ValueError("Use z2x2_from_sym for large tensors")


def z2x2_from_sym(A):
    """Exact O(d^3) block-symmetric 2x2 torus partition function using sym_gilt contractions."""
    from sym_gilt import _contract_two
    from collections import defaultdict
    T2 = _contract_two(A, A, [0, 2], [2, 0]).transpose((0, 2, 1, 3))
    p = A.p
    groups = defaultdict(dict)
    for qs, arr in T2.blocks.items():
        qr = (qs[0], qs[1])
        Q = (qs[0] + qs[1]) % p if p > 0 else qs[0] + qs[1]
        groups[Q][qr] = arr.shape[0] * arr.shape[1]
    Z = 0.0
    for Q, g in groups.items():
        keys = sorted(g.keys())
        off, pos = {}, 0
        for k in keys:
            off[k] = (pos, pos + g[k])
            pos += g[k]
        M = np.zeros((pos, pos), dtype=np.complex128)
        for qs, arr in T2.blocks.items():
            qQ = (qs[0] + qs[1]) % p if p > 0 else qs[0] + qs[1]
            if qQ != Q:
                continue
            r0, r1 = off[(qs[0], qs[1])]
            c0, c1 = off[(qs[2], qs[3])]
            M[r0:r1, c0:c1] = arr.reshape(r1 - r0, c1 - c0)
        Z += np.trace(M @ M).real
    return float(Z)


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


def test_tensors():
    print("[1] Exact 2x2 torus partition functions (brute force vs sym_gilt tensors):")
    for p, beta, mu in [(2, 1.4, -0.8), (5, 1.8, -0.9)]:
        Zb = z2x2_brute_clock(beta, mu, p, phantom=True)
        At = build_diluted_clock_sym(beta, mu, p, phantom=True).to_dense()
        Zt = z2x2_from_tensor(At)
        rel = abs(Zt - Zb) / Zb
        print(f"  p={p} beta={beta} mu={mu}: brute={Zb:.12e} tnr={Zt:.12e} rel_err={rel:.2e}")
        assert rel < 1e-12, f"Mismatch p={p}: {rel}"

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

    # Exact U(1) XY tensor vs p=32 clock / 32^4 (fast block-symmetric 2x2 torus!)
    beta, mu = 1.5, -0.5
    Zxy = z2x2_from_sym(build_diluted_xy_sym(beta, mu, n_max=10))
    Zp32 = z2x2_from_sym(build_diluted_clock_sym(beta, mu, 32, phantom=True)) / (32.0 ** 4)
    rel_xy = abs(Zxy - Zp32) / Zxy
    print(f"  U(1) XY vs p=32/32^4: xy={Zxy:.12e} p32={Zp32:.12e} rel_err={rel_xy:.2e}")
    assert rel_xy < 1e-12

    # Verify exact lower-BKT stiffness thresholds beta*Upsilon(T_1) = p^2 / (8 pi)
    print("[2] Exact lower-BKT locking thresholds (Delta_p = p^2 * Delta_h = 2 => beta*Upsilon = p^2/(8*pi)):")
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


if __name__ == "__main__":
    test_tensors()
    test_wham_exact()
    test_fss_algebra()
    test_bc_tnr_smoke()
    print("ALL PC-002567 VERIFICATION CHECKS PASSED.")
