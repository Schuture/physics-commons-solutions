#!/usr/bin/env python3
"""Compress full STAT+SYS SN Ia likelihoods via exact Chebyshev interpolation of g(z)=5 log10(D_M(z)/z).

Because the SN likelihood analytically marginalizes over the constant offset M_B,
  chi2_marg = (B g - d)^T Q (B g - d) = g^T M g - 2 g^T v + c0,
where Q = C^-1 - (C^-1 1)(C^-1 1)^T / (1^T C^-1 1) uses the FULL exact N_SN x N_SN
STAT+SYS covariance matrix with zero statistical approximation, and B is the barycentric
Chebyshev interpolation matrix from G nodes on [0, z_max_sn] to the exact SN redshifts z_hd.
Since g(z) = 5 log10(D_M(z)/(z Mpc)) is smooth on [0, 2.3], G=40 achieves <1e-11 mag error.
"""
import os
import sys
import numpy as np
import pandas as pd


def chebyshev_nodes_and_interp(z_eval, z_min, z_max, n_nodes):
    """Chebyshev-Lobatto nodes on [z_min, z_max] and exact barycentric interpolation matrix B."""
    j = np.arange(n_nodes)
    x_nodes = np.cos(np.pi * j / (n_nodes - 1))  # descending in [-1, 1]
    z_nodes = 0.5 * (z_max - z_min) * x_nodes + 0.5 * (z_max + z_min)
    # Ascending order for clarity
    z_nodes = z_nodes[::-1]
    x_nodes = x_nodes[::-1]
    w_bary = (-1.0) ** j
    w_bary[0] *= 0.5
    w_bary[-1] *= 0.5
    w_bary = w_bary[::-1]

    x_eval = 2.0 * (z_eval - z_min) / (z_max - z_min) - 1.0
    diff = x_eval[:, None] - x_nodes[None, :]
    B = np.zeros((len(z_eval), n_nodes), dtype=np.float64)
    exact = np.abs(diff) < 1e-15
    any_exact = exact.any(axis=1)
    B[any_exact] = exact[any_exact].astype(np.float64)
    if not np.all(any_exact):
        d = diff[~any_exact]
        tmp = w_bary[None, :] / d
        B[~any_exact] = tmp / np.sum(tmp, axis=1, keepdims=True)
    return z_nodes, B


def reduce_from_invcov(name, z_hd, z_hel, mu_obs, inv_cov, n_nodes=40):
    z_min = 0.0
    z_max = float(np.max(z_hd)) + 0.02
    # d_i = mu_obs_i - 5 log10((1 + z_hel_i) * z_hd_i)
    d = mu_obs - 5.0 * np.log10((1.0 + z_hel) * z_hd)
    z_nodes, B = chebyshev_nodes_and_interp(z_hd, z_min, z_max, n_nodes)

    ones = np.ones(len(d), dtype=np.float64)
    ic_1 = inv_cov @ ones
    S11 = float(ones @ ic_1)
    ic_B = inv_cov @ B
    ic_d = inv_cov @ d
    s_B = ic_1 @ B       # (G,)
    s_d = float(ic_1 @ d)

    M = B.T @ ic_B - np.outer(s_B, s_B) / S11
    M = 0.5 * (M + M.T)
    v = B.T @ ic_d - s_B * (s_d / S11)
    c0 = float(d @ ic_d - (s_d * s_d) / S11)

    # Sanity check against direct full-matrix chi2 on 3 smooth test cosmologies (LCDM-like, steep CPL, wavy)
    rng = np.random.default_rng(42)
    max_err = 0.0
    for Om, w0, wa, amp in [(0.30, -1.0, 0.0, 0.0), (0.32, -0.7, -1.0, 0.0), (0.28, -0.8, -1.5, 0.3)]:
        def g_test(zz):
            # smooth integral of 1/E(z) with GL64
            x, wt = np.polynomial.legendre.leggauss(64)
            z_q = 0.5 * zz[:, None] * (x[None, :] + 1.0)
            a_q = 1.0 / (1.0 + z_q)
            f_de = a_q ** (-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a_q))
            if amp != 0.0:
                f_de = f_de * (1.0 + amp * np.sin(2.5 * z_q) * (1.0 - a_q))
            E = np.sqrt(Om * (1.0 + z_q) ** 3 + (1.0 - Om) * np.maximum(f_de, 1e-6))
            dm_over_z = (299792.458 / 68.0) * 0.5 * np.sum(wt[None, :] / E, axis=1)
            return 5.0 * np.log10(dm_over_z)

        g_sn = g_test(z_hd)
        g_nd = g_test(z_nodes)
        delta = g_sn - d
        cd = inv_cov @ delta
        b1 = float(ones @ cd)
        chi2_full = float(delta @ cd - b1 * b1 / S11)
        chi2_red = float(g_nd @ M @ g_nd - 2.0 * g_nd @ v + c0)
        err = abs(chi2_full - chi2_red)
        max_err = max(max_err, err)
    print(f"[{name}] N_SN={len(d)}, G={n_nodes}, z_range=[{z_hd.min():.5f}, {z_hd.max():.5f}], "
          f"S11={S11:.3f}, max |dchi2_full-red|={max_err:.3e}")
    return dict(z_nodes=z_nodes, M=M, v=v, c0=np.array(c0), n_sn=np.array(len(d)), max_err=np.array(max_err))


def main():
    raw_dir = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-015119/data"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-015119/data"
    n_nodes = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    os.makedirs(out_dir, exist_ok=True)

    # 1. Union3 (22 bins)
    u3 = pd.read_csv(
        os.path.join(raw_dir, "union3_lcparam.txt"), sep=r"\s+", comment="#",
        names=["name", "zcmb", "zhel", "dz", "mb", "dmb", "x1", "dx1", "c", "dc",
               "m3", "dm3", "cms", "cmc", "csc", "set", "ra", "dec", "bc"]
    )
    u3_raw = np.loadtxt(os.path.join(raw_dir, "union3_cov.txt"))
    n = int(u3_raw[0])
    u3_cov = u3_raw[1:].reshape(n, n)
    u3_cov = 0.5 * (u3_cov + u3_cov.T)
    u3_inv = np.linalg.inv(u3_cov)
    res_u3 = reduce_from_invcov("Union3", u3["zcmb"].values, u3["zhel"].values, u3["mb"].values, u3_inv, n_nodes)
    np.savez_compressed(os.path.join(out_dir, f"sn_union3_G{n_nodes}.npz"), **res_u3)

    # 2. Pantheon+ (zHD > 0.01, 1590 SNe, matching Cobaya/DESI DR2 uncalibrated SN likelihood)
    pp = pd.read_csv(os.path.join(raw_dir, "pantheonplus.dat"), sep=r"\s+")
    with open(os.path.join(raw_dir, "pantheonplus_cov.txt")) as f:
        n_pp = int(f.readline())
        pp_cov = np.fromfile(f, sep=" ").reshape(n_pp, n_pp)
    mask_pp = pp["zHD"].values > 0.01
    pp_cov_s = pp_cov[np.ix_(mask_pp, mask_pp)]
    pp_cov_s = 0.5 * (pp_cov_s + pp_cov_s.T)
    pp_inv = np.linalg.inv(pp_cov_s)
    res_pp = reduce_from_invcov(
        "Pantheon+", pp.loc[mask_pp, "zHD"].values, pp.loc[mask_pp, "zHEL"].values,
        pp.loc[mask_pp, "m_b_corr"].values, pp_inv, n_nodes
    )
    np.savez_compressed(os.path.join(out_dir, f"sn_pantheonplus_G{n_nodes}.npz"), **res_pp)

    # 3. DESY5 (1829 SNe, cov = covsys + diag(MUERR_FINAL^2))
    d5 = pd.read_csv(os.path.join(raw_dir, "desy5_hd.csv"))
    with open(os.path.join(raw_dir, "desy5_covsys.txt")) as f:
        n_d5 = int(f.readline())
        d5_cov = np.fromfile(f, sep=" ").reshape(n_d5, n_d5)
    d5_cov = d5_cov + np.diag(d5["MUERR_FINAL"].values ** 2)
    d5_cov = 0.5 * (d5_cov + d5_cov.T)
    d5_inv = np.linalg.inv(d5_cov)
    res_d5 = reduce_from_invcov(
        "DESY5", d5["zHD"].values, d5["zHEL"].values, d5["MU"].values, d5_inv, n_nodes
    )
    np.savez_compressed(os.path.join(out_dir, f"sn_desy5_G{n_nodes}.npz"), **res_d5)

    # 4. DES-Dovekie (1820 SNe, covtot_inv_000.npz stores upper triangle of inverse STAT+SYS cov)
    dv = pd.read_csv(os.path.join(raw_dir, "dovekie_hd.csv"))
    d = np.load(os.path.join(raw_dir, "dovekie_covtot_inv.npz"))
    n_dv = int(d["nsn"][0])
    dv_inv = np.zeros((n_dv, n_dv), dtype=np.float64)
    dv_inv[np.triu_indices(n_dv)] = d["cov"].astype(np.float64)
    i_lo = np.tril_indices(n_dv, -1)
    dv_inv[i_lo] = dv_inv.T[i_lo]
    res_dv = reduce_from_invcov(
        "DES-Dovekie", dv["zHD"].values, dv["zHEL"].values, dv["MU"].values, dv_inv, n_nodes
    )
    np.savez_compressed(os.path.join(out_dir, f"sn_dovekie_G{n_nodes}.npz"), **res_dv)


if __name__ == "__main__":
    main()
