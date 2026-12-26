#!/usr/bin/env python3
"""
PC-006687: Accuracy, momentum range, and regulator dependence of the quadratic
threshold truncation M_N^2 K_{df,3}^{lab} = (c_A K_A + c_B K_B) / Lambda_EFT^2
for chiral EFT three-neutron contributions:
  - N2LO V_{c1}^(3) alone (unregulated, nonlocal f_R, local super-Gaussian)
  - N2LO V_{c3}^(3) alone (pure O(p^4), crossover momentum with V_{c1}^(3))
  - Total N2LO V_{2pi}^(3) = V_{c1}^(3) + V_{c3}^(3) (set 1 RS & set 2 BM)
  - N3LO long-range V_{2pi}^(3)(N3LO c_1,c_3) + V_{2pi}^(4) + V_{2pi-1pi}^(4)
  - Sample-size convergence (N_cfg = 50, 100, 200, 400)
  - O(p^4) residual scaling check as p_rms -> 0
  - Perturbative free-state energy shifts in Schaaf & Sharpe (2512.24508) boxes
    (M_N L = 20, 80/3, 40) comparing exact vs quadratic V_{2pi}^(3).
"""

import itertools
import json
import os
import numpy as np

M_N = 0.938918
M_PI = 0.13803
F_PI = 0.0924
G_A = 1.29

S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def sdot(v):
    return v[0] * SX + v[1] * SY + v[2] * SZ


def kron3(a, b, c):
    return np.kron(np.kron(a, b), c)


def perm_sign(p):
    inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
    return 1 if inv % 2 == 0 else -1


PERMS = list(itertools.permutations(range(3)))
INV_PERMS = [[p.index(i) for i in range(3)] for p in PERMS]
SGN_PERMS = [perm_sign(p) for p in PERMS]


def Abar_KA(P_out, K_in):
    M = np.zeros((8, 8), dtype=complex)
    for po, ipo, so in zip(PERMS, INV_PERMS, SGN_PERMS):
        p0 = P_out[po[0]]
        sp0 = sdot(p0)
        for pi, ipi, si in zip(PERMS, INV_PERMS, SGN_PERMS):
            k0 = K_in[pi[0]]
            T = kron3(sp0 @ sdot(k0), S0, S0).reshape(2, 2, 2, 2, 2, 2)
            M += so * si * np.transpose(T, ipo + [3 + x for x in ipi]).reshape(8, 8)
    return M


def A123_sum6(op_fn, P_out, K_in):
    """Apply A_123 to sum_{perm in S_3} op_fn(P_perm, K_perm)."""
    M = np.zeros((8, 8), dtype=complex)
    for pi, ipi, si in zip(PERMS, INV_PERMS, SGN_PERMS):
        Ki = [K_in[pi[i]] for i in range(3)]
        S = np.zeros((8, 8), dtype=complex)
        for pm, ipm in zip(PERMS, INV_PERMS):
            Pp = [P_out[pm[i]] for i in range(3)]
            Kp = [Ki[pm[i]] for i in range(3)]
            T = op_fn(Pp, Kp).reshape(2, 2, 2, 2, 2, 2)
            S += np.transpose(T, ipm + [3 + x for x in ipm]).reshape(8, 8)
        T2 = S.reshape(2, 2, 2, 2, 2, 2)
        M += si * np.transpose(T2, [0, 1, 2] + [3 + x for x in ipi]).reshape(8, 8)
    return M


def f_nonlocal(P, K, lam):
    """Hebeler-Schwenk (0911.0483 eq. reg) regulator: exp(-((p^2+3/4 q^2)/lam^2)^2)."""
    kp2 = 0.5 * sum(v @ v for v in K)
    pp2 = 0.5 * sum(v @ v for v in P)
    return np.exp(-((kp2 / lam**2) ** 2)) * np.exp(-((pp2 / lam**2) ** 2))


def A_loop(q):
    if q < 1e-8:
        return 1.0 / (4.0 * M_PI) - q**2 / (48.0 * M_PI**3)
    return np.arctan(q / (2.0 * M_PI)) / (2.0 * q)


def V_c1_op(P, K, c1, reg="none", lam=0.5):
    q1 = P[0] - K[0]
    q3 = P[2] - K[2]
    q1s, q3s = q1 @ q1, q3 @ q3
    pref = (G_A**2 / (8.0 * F_PI**4)) * (-4.0 * c1 * M_PI**2)
    f = 1.0
    if reg == "nonlocal":
        f = f_nonlocal(P, K, lam)
    elif reg == "local_n2":
        f = np.exp(-((q1s / lam**2) ** 2) - ((q3s / lam**2) ** 2))
    elif reg == "local_n1":
        f = np.exp(-(q1s + q3s) / lam**2)
    return (pref * f / ((q1s + M_PI**2) * (q3s + M_PI**2))) * kron3(sdot(q1), S0, sdot(q3))


def V_c3_op(P, K, c3, reg="none", lam=0.5):
    q1 = P[0] - K[0]
    q3 = P[2] - K[2]
    q1s, q3s = q1 @ q1, q3 @ q3
    pref = (G_A**2 / (8.0 * F_PI**4)) * (2.0 * c3 * (q1 @ q3))
    f = 1.0
    if reg == "nonlocal":
        f = f_nonlocal(P, K, lam)
    elif reg == "local_n2":
        f = np.exp(-((q1s / lam**2) ** 2) - ((q3s / lam**2) ** 2))
    return (pref * f / ((q1s + M_PI**2) * (q3s + M_PI**2))) * kron3(sdot(q1), S0, sdot(q3))


def V_n3lo_2pi_2pi1pi_op(P, K, c1, c3):
    """Exact N3LO 2PE (c1_bar, c3_bar, diag 20) + 2pi-1pi (F1..F7) in 3n (tau_i.tau_j = 1)."""
    q1 = P[0] - K[0]
    q2 = P[1] - K[1]
    q3 = P[2] - K[2]
    q1s, q2s, q3s = q1 @ q1, q2 @ q2, q3 @ q3
    q1m, q2m, q3m = np.sqrt(q1s), np.sqrt(q2s), np.sqrt(q3s)
    q13 = q1 @ q3
    A1 = A_loop(q1m)
    A2 = A_loop(q2m)

    # Shifted LECs (0712.1967 eq. corrections_c)
    c1b = c1 - G_A**2 * M_PI / (64.0 * np.pi * F_PI**2)
    c3b = c3 + G_A**4 * M_PI / (16.0 * np.pi * F_PI**2)

    s1q1 = sdot(q1)
    s2q1 = sdot(q1)
    s2q3 = sdot(q3)
    s3q3 = sdot(q3)
    den13 = (q1s + M_PI**2) * (q3s + M_PI**2)

    # V_2pi^(3)(c1b, c3b) + V_2pi^(4) diag (20)
    sc_2pi = (G_A**2 / (8.0 * F_PI**4)) * (-4.0 * c1b * M_PI**2 + 2.0 * c3b * q13)
    br20 = (
        M_PI * (M_PI**2 + 3.0 * q1s + 3.0 * q3s + 4.0 * q13)
        + (2.0 * M_PI**2 + q1s + q3s + 2.0 * q13) * (3.0 * M_PI**2 + 3.0 * q1s + 3.0 * q3s + 4.0 * q13) * A2
    )
    sc_2pi += (G_A**4 / (256.0 * np.pi * F_PI**6)) * br20
    M = (sc_2pi / den13) * kron3(s1q1, S0, s3q3)

    # V_{2pi-1pi}^(4) (0712.1967): guard q1 -> 0 smoothly
    def F1_tot(q1s_v, A1_v):
        if q1s_v < 1e-10:
            # Taylor limit: (2M - (8M^2+q^2)(1/(4M) - q^2/(48M^3)))/q^2 -> (-1/4 + 8/48)/M = -1/(12 M)
            t_g6 = -(G_A**6 / (256.0 * np.pi * F_PI**6)) * (1.0 / (4.0 * M_PI) - 1.0 / (12.0 * M_PI))
            t_g4 = (G_A**4 / (256.0 * np.pi * F_PI**6)) * (1.0 / (3.0 * M_PI))
            return t_g6 + t_g4
        t_g6 = -(G_A**6 / (256.0 * np.pi * F_PI**6)) * (
            M_PI / (4.0 * M_PI**2 + q1s_v) + 2.0 * M_PI / q1s_v - (8.0 * M_PI**2 + q1s_v) / q1s_v * A1_v
        )
        t_g4 = (G_A**4 / (256.0 * np.pi * F_PI**6)) * (
            M_PI / q1s_v + (q1s_v - 4.0 * M_PI**2) / q1s_v * A1_v
        )
        return t_g6 + t_g4

    F2 = (G_A**4 / (128.0 * np.pi * F_PI**6)) * (M_PI + (q1s + 2.0 * M_PI**2) * A1)
    F3 = (
        -(G_A**6 / (256.0 * np.pi * F_PI**6)) * (3.0 * M_PI + (8.0 * M_PI**2 + 3.0 * q1s) * A1)
        + (G_A**4 / (256.0 * np.pi * F_PI**6)) * (M_PI + (q1s + 4.0 * M_PI**2) * A1)
    )
    F4 = -(G_A**6 / (128.0 * np.pi * F_PI**6)) * A1
    F5 = -q1s * F4
    F6 = (G_A**4 / (64.0 * np.pi * F_PI**6)) * (M_PI + (q1s + 2.0 * M_PI**2) * A1)
    F7 = 0.5 * F6
    F1 = F1_tot(q1s, A1)

    den3 = q3s + M_PI**2
    op_2p1p = (
        ((F1 * q13 + F2 + F6) * kron3(S0, s2q1, s3q3))
        + ((F3 + F7) * kron3(S0, s2q3, s3q3))
        + (F4 * q13 * kron3(s1q1, S0, s3q3))
        + (F5 * kron3(sdot(q3), S0, s3q3))
    ) / den3
    return M + op_2p1p


def random_cm_config(rng, p_rms):
    """Generate a random on-shell equal-kinetic-energy 3n CM-frame configuration with given p_rms."""
    uP = [rng.normal(size=3), rng.normal(size=3)]
    uP.append(-(uP[0] + uP[1]))
    uK = [rng.normal(size=3), rng.normal(size=3)]
    uK.append(-(uK[0] + uK[1]))
    sP = p_rms / np.sqrt(sum(v @ v for v in uP) / 3.0)
    sK = p_rms / np.sqrt(sum(v @ v for v in uK) / 3.0)
    return [sP * v for v in uP], [sK * v for v in uK]


def eval_curve(p_ratios, N_cfg, seed=101):
    """Evaluate relative truncation errors across p_rms / M_pi."""
    rng = np.random.default_rng(seed)
    c1_n2, c3_n2 = -0.74, -3.61   # RKE set 1 N2LO
    c1_bm, c3_bm = -0.81, -4.69   # RKE set 2 BM
    c1_n3, c3_n3 = -1.07, -5.32   # RKE set 1 N3LO

    # Exact quadratic coeff of V_c1^(3) (in A_123 V space): -(g_A^2 c1 / (2 F_pi^4 M_pi^2)) * K_A
    def q_c1_coeff(c1):
        return -(G_A**2 * c1) / (2.0 * F_PI**4 * M_PI**2)

    # Exact quadratic coeff of N3LO 2PE+2pi1pi (in A_123 V space, note ring excluded here for exact momentum func):
    c1b = c1_n3 - G_A**2 * M_PI / (64.0 * np.pi * F_PI**2)
    q_n3_coeff = (
        -(G_A**2 * c1b) / (2.0 * F_PI**4 * M_PI**2)
        + (G_A**4 / (256.0 * np.pi * F_PI**6)) * (2.5 / M_PI)
        - (9.0 * G_A**4 / (256.0 * np.pi * F_PI**6 * M_PI))
    )

    channels = [
        "c1_unreg", "c1_nl450", "c1_nl500", "c1_nl600", "c1_loc500_n2", "c1_loc500_n1",
        "V2pi_N2LO_RS", "V2pi_N2LO_BM", "V_N3LO_2pi_2pi1pi",
    ]
    rows = []
    for pr in p_ratios:
        p_rms = pr * M_PI
        errs = {ch: [] for ch in channels}
        c3_over_c1 = []
        c3_over_c1_exact = []
        # Also record mean Frobenius norm ratios |M_exact| / |M_quad|
        ratios = {ch: [] for ch in channels}
        for _ in range(N_cfg):
            P, K = random_cm_config(rng, p_rms)
            KA = Abar_KA(P, K)
            M_c1_q = q_c1_coeff(c1_n2) * KA
            M_c1_bm_q = q_c1_coeff(c1_bm) * KA
            M_n3_q = q_n3_coeff * KA

            M_c1_u = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "none"), P, K)
            M_c1_nl450 = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "nonlocal", 0.45), P, K)
            M_c1_nl500 = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "nonlocal", 0.50), P, K)
            M_c1_nl600 = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "nonlocal", 0.60), P, K)
            M_c1_l2 = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "local_n2", 0.50), P, K)
            M_c1_l1 = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "local_n1", 0.50), P, K)
            M_c3_u = A123_sum6(lambda p, k: V_c3_op(p, k, c3_n2, "none"), P, K)
            M_c1_bm = M_c1_u * (c1_bm / c1_n2)
            M_c3_bm = M_c3_u * (c3_bm / c3_n2)
            M_n3 = A123_sum6(lambda p, k: V_n3lo_2pi_2pi1pi_op(p, k, c1_n3, c3_n3), P, K)

            pairs = {
                "c1_unreg": (M_c1_u, M_c1_q),
                "c1_nl450": (M_c1_nl450, M_c1_q),
                "c1_nl500": (M_c1_nl500, M_c1_q),
                "c1_nl600": (M_c1_nl600, M_c1_q),
                "c1_loc500_n2": (M_c1_l2, M_c1_q),
                "c1_loc500_n1": (M_c1_l1, M_c1_q),
                "V2pi_N2LO_RS": (M_c1_u + M_c3_u, M_c1_q),
                "V2pi_N2LO_BM": (M_c1_bm + M_c3_bm, M_c1_bm_q),
                "V_N3LO_2pi_2pi1pi": (M_n3, M_n3_q),
            }
            for ch, (Me, Mq) in pairs.items():
                ne = float(np.linalg.norm(Me))
                nq = float(np.linalg.norm(Mq))
                if ne > 1e-30:
                    errs[ch].append(float(np.linalg.norm(Me - Mq) / ne))
                    ratios[ch].append(ne / nq)
            nc1 = float(np.linalg.norm(M_c1_u))
            nc3 = float(np.linalg.norm(M_c3_u))
            if nc1 > 1e-30:
                c3_over_c1_exact.append(nc3 / nc1)
                c3_over_c1.append(nc3 / float(np.linalg.norm(M_c1_q)))

        row = {"p_rms_over_Mpi": float(pr), "p_rms_MeV": float(p_rms * 1000.0)}
        row["c3_over_c1_exact_mean"] = float(np.mean(c3_over_c1_exact))
        row["c3_over_c1_quad_mean"] = float(np.mean(c3_over_c1))
        for ch in channels:
            arr = np.array(errs[ch])
            row[ch] = {
                "rel_err_mean": float(np.mean(arr)),
                "rel_err_median": float(np.median(arr)),
                "rel_err_p95": float(np.percentile(arr, 95)),
                "norm_exact_over_quad_mean": float(np.mean(ratios[ch])),
            }
        rows.append(row)
    return rows


def find_threshold_momenta(rows, key, targets=(0.01, 0.05, 0.10, 0.20, 0.50)):
    xs = np.array([r["p_rms_over_Mpi"] for r in rows])
    ys = np.array([r[key]["rel_err_mean"] for r in rows])
    out = {}
    for t in targets:
        idx = np.where(ys >= t)[0]
        if len(idx) == 0:
            out[f"{int(t*100)}pct"] = f">{xs[-1]:.2f}"
        elif idx[0] == 0:
            out[f"{int(t*100)}pct"] = f"<{xs[0]:.2f}"
        else:
            i = idx[0]
            # log-linear interpolation
            x0, x1, y0, y1 = xs[i - 1], xs[i], ys[i - 1], ys[i]
            xp = x0 + (t - y0) * (x1 - x0) / (y1 - y0)
            out[f"{int(t*100)}pct"] = round(float(xp), 4)
    return out


def box_free_shifts():
    """Perturbative free-state energy shifts in 2512.24508 boxes (M_N L = 20, 80/3, 40).

    For a normalized Slater determinant |Psi> = (1/sqrt(6)) A_123 |p1,p2,p3> in volume L^3
    with symmetric V^{full} = sum_6 v, <Psi|V^{full}|Psi> = A_123[V^{full}]/L^6 = Abar[v]/L^6
    (no 1/6 factor).
    """
    c1_n2, c3_n2 = -0.74, -3.61
    c1_n3, c3_n3 = -1.07, -5.32
    states = [
        ("nP2=1_lowest_3p0482", [[0., 0., 1.], [0., 0., 0.], [0., 0., 0.]]),
        ("nP2=1_cluster_3p1446", [[0., 0., 1.], [1., 0., 0.], [-1., 0., 0.]]),
    ]
    out = []
    for MNL in [20.0, 80.0 / 3.0, 40.0]:
        L = MNL / M_N
        pu = 2.0 * np.pi / L
        for sname, kints in states:
            ks_lab = [np.array(v) * pu for v in kints]
            pcm = sum(ks_lab) / 3.0
            ks = [v - pcm for v in ks_lab]
            p_rms = float(np.sqrt(sum(v @ v for v in ks) / 3.0))
            KA = Abar_KA(ks, ks)
            M_c1_q = -(G_A**2 * c1_n2) / (2.0 * F_PI**4 * M_PI**2) * KA
            M_c1_e = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "none"), ks, ks)
            M_c3_e = A123_sum6(lambda p, k: V_c3_op(p, k, c3_n2, "none"), ks, ks)
            M_c1_nl = A123_sum6(lambda p, k: V_c1_op(p, k, c1_n2, "nonlocal", 0.50), ks, ks)
            M_c3_nl = A123_sum6(lambda p, k: V_c3_op(p, k, c3_n2, "nonlocal", 0.50), ks, ks)
            M_n3_e = A123_sum6(lambda p, k: V_n3lo_2pi_2pi1pi_op(p, k, c1_n3, c3_n3), ks, ks)
            fac = 1000.0 / (L**6)  # MeV (exact Slater-determinant expectation value, no 1/6)
            out.append({
                "state": sname,
                "M_N_L": MNL,
                "L_fm": L * 0.1973269804,
                "p_unit_GeV": pu,
                "p_rms_over_Mpi": p_rms / M_PI,
                "max_eig_dE_MeV": {
                    "c1_quad_N2LO": float(np.max(np.abs(np.linalg.eigvalsh(M_c1_q))) * fac),
                    "c1_exact_N2LO": float(np.max(np.abs(np.linalg.eigvalsh(M_c1_e))) * fac),
                    "c3_exact_N2LO": float(np.max(np.abs(np.linalg.eigvalsh(M_c3_e))) * fac),
                    "V2pi_exact_N2LO": float(np.max(np.abs(np.linalg.eigvalsh(M_c1_e + M_c3_e))) * fac),
                    "V2pi_nl500_N2LO": float(np.max(np.abs(np.linalg.eigvalsh(M_c1_nl + M_c3_nl))) * fac),
                    "V_N3LO_2pi_2pi1pi": float(np.max(np.abs(np.linalg.eigvalsh(M_n3_e))) * fac),
                },
            })
    return out


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    print("1. Sample-size convergence check at p_rms = 0.25 M_pi and 0.50 M_pi...")
    ncfg_conv = []
    for ncfg in [50, 100, 200, 400]:
        rs = eval_curve([0.25, 0.50], N_cfg=ncfg, seed=101)
        ncfg_conv.append({
            "N_cfg": ncfg,
            "p0p25_c1_mean": rs[0]["c1_unreg"]["rel_err_mean"],
            "p0p25_V2pi_mean": rs[0]["V2pi_N2LO_RS"]["rel_err_mean"],
            "p0p50_c1_mean": rs[1]["c1_unreg"]["rel_err_mean"],
            "p0p50_V2pi_mean": rs[1]["V2pi_N2LO_RS"]["rel_err_mean"],
        })
        print(f"   N_cfg={ncfg:3d}: p=0.25Mpi V2pi err={rs[0]['V2pi_N2LO_RS']['rel_err_mean']:.5f}, p=0.50Mpi V2pi err={rs[1]['V2pi_N2LO_RS']['rel_err_mean']:.5f}")

    print("2. Full momentum sweep p_rms/M_pi in [0.02, 2.6] (N_cfg=200)...")
    p_ratios = [0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.70, 1.00, 1.50, 2.00, 2.60]
    curve = eval_curve(p_ratios, N_cfg=200, seed=2026)

    print("   p/Mpi | c1_unreg | c1_nl500 | c1_loc_n2| V2pi_RS  | V2pi_BM  | N3LO_LR  | c3/c1_ex")
    for r in curve:
        print(
            f"   {r['p_rms_over_Mpi']:5.2f} | {r['c1_unreg']['rel_err_mean']:8.4f} | "
            f"{r['c1_nl500']['rel_err_mean']:8.4f} | {r['c1_loc500_n2']['rel_err_mean']:8.4f} | "
            f"{r['V2pi_N2LO_RS']['rel_err_mean']:8.4f} | {r['V2pi_N2LO_BM']['rel_err_mean']:8.4f} | "
            f"{r['V_N3LO_2pi_2pi1pi']['rel_err_mean']:8.4f} | {r['c3_over_c1_exact_mean']:8.3f}"
        )

    thresholds = {
        ch: find_threshold_momenta(curve, ch)
        for ch in ["c1_unreg", "c1_nl450", "c1_nl500", "c1_nl600", "c1_loc500_n2", "c1_loc500_n1",
                   "V2pi_N2LO_RS", "V2pi_N2LO_BM", "V_N3LO_2pi_2pi1pi"]
    }
    print("\nBreakdown momenta p_rms / M_pi (mean relative Frobenius error):")
    for ch, th in thresholds.items():
        print(f"   {ch:18s}: {th}")

    # Verify O(p^2) relative error scaling (i.e. |M_ex - M_q| ~ p^4, |M_ex| ~ p^2 => rel_err ~ p^2!)
    scaling_check = []
    for r in curve[:5]:
        pr = r["p_rms_over_Mpi"]
        scaling_check.append({
            "p_rms_over_Mpi": pr,
            "c1_err_over_p2": r["c1_unreg"]["rel_err_mean"] / pr**2,
            "V2pi_err_over_p2": r["V2pi_N2LO_RS"]["rel_err_mean"] / pr**2,
            "N3LO_err_over_p2": r["V_N3LO_2pi_2pi1pi"]["rel_err_mean"] / pr**2,
        })
    print("\nO(p^2) scaling check of relative error (should approach constant as p -> 0):")
    for s in scaling_check:
        print(f"   p={s['p_rms_over_Mpi']:.2f} Mpi: c1/p^2={s['c1_err_over_p2']:.3f}, V2pi/p^2={s['V2pi_err_over_p2']:.3f}, N3LO/p^2={s['N3LO_err_over_p2']:.3f}")

    print("\n3. Perturbative free-state shifts in 2512.24508 boxes (n_P^2=1 states):")
    boxes = box_free_shifts()
    for b in boxes:
        print(f"   {b['state']:21s} M_N L={b['M_N_L']:5.2f} (L={b['L_fm']:.2f} fm, p_rms={b['p_rms_over_Mpi']:.2f} Mpi): { {k: round(v, 5) for k, v in b['max_eig_dE_MeV'].items()} }")

    out_path = os.path.join(out_dir, "truncation_results.json")
    with open(out_path, "w") as f:
        json.dump({
            "sample_size_convergence": ncfg_conv,
            "curve_N200": curve,
            "breakdown_thresholds_p_over_Mpi": thresholds,
            "rel_err_over_p2_scaling": scaling_check,
            "box_free_shifts_nP1": boxes,
        }, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
