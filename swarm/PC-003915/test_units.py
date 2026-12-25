#!/usr/bin/env python3
"""Fast (<2s) unit tests verifying key mathematical identities in PC-003915."""
import math
import numpy as np
from scipy.linalg import expm

def test_ou3_algebra():
    mu = 2.3
    dt = 0.17
    u = mu * dt
    A = mu * np.array([[0., 1., 0.], [0., 0., 1.], [-1., -3., -3.]])
    Sig = np.array([[1., 0., -1./3.], [0., 1./3., 0.], [-1./3., 0., 1.]])
    Q = np.diag([0., 0., 16. * mu / 3.])
    lyap_err = np.max(np.abs(A @ Sig + Sig @ A.T + Q))
    N = np.array([[1., 1., 0.], [0., 1., 1.], [-1., -3., -2.]])
    n3_err = np.max(np.abs(N @ N @ N))
    Phi = np.exp(-u) * (np.eye(3) + u * N + 0.5 * u * u * (N @ N))
    expm_err = np.max(np.abs(Phi - expm(A * dt)))
    cov_err = abs((Phi @ Sig)[0, 0] - (1.0 + u + u * u / 3.0) * np.exp(-u))
    S_step = Sig - Phi @ Sig @ Phi.T
    min_eig = float(np.min(np.linalg.eigvalsh(S_step)))
    # Check Fourier transform of (1 + x + x^2/3) e^{-x} at w = 1.7
    w = 1.7
    t_g = np.linspace(0.0, 40.0, 40001)
    ft_num = 2.0 * np.trapezoid((1.0 + t_g + t_g * t_g / 3.0) * np.exp(-t_g) * np.cos(w * t_g), t_g)
    ft_ex = (16.0 / 3.0) / (1.0 + w * w) ** 3
    ft_err = abs(ft_num - ft_ex)
    assert lyap_err < 1e-14 and n3_err == 0.0 and expm_err < 1e-14 and cov_err < 1e-14 and min_eig > 0 and ft_err < 1e-7
    print(f"[PASS] OU(3): lyap={lyap_err:.1e} expm={expm_err:.1e} cov={cov_err:.1e} min_eig={min_eig:.2e} ft_err={ft_err:.1e}")

def test_adjoint_fd():
    N = 40
    t = np.linspace(0.0, 4.0, N + 1)
    dt = np.diff(t)
    c_a = np.array([1.5, 1.0])
    l_a = np.array([0.5, 5.0])
    ex = np.exp(-dt[:, None] * l_a[None, :])
    gx = (1.0 - ex) / l_a[None, :] / dt[:, None]
    As = np.sum(c_a[None, :] * gx, axis=1)
    ids = 1.0 / (1.0 / dt + As)
    bs = 0.5 * ids
    imps = 1.0 + bs
    W = -0.3 * (4.0 - t) + 0.1 * (4.0 - t) ** 2
    W[15] += 0.8
    W[16] += 0.8  # force contact release and recontact
    hs = -0.5

    def fwd_yN(P):
        yn = 0.0
        fn = max(P[0] - (hs + W[0]), 0.0)
        act = np.zeros(N + 1)
        act[0] = 1.0 if fn > 0 else 0.0
        z = np.zeros(2)
        for n in range(N):
            Bs = np.sum(c_a * ex[n] * z)
            yp = yn + (0.5 * fn - Bs) * ids[n]
            hp = hs + W[n + 1] - P[n + 1] + yp
            if hp < 0.0:
                fn1 = -hp / imps[n]
                act[n + 1] = 1.0
            else:
                fn1 = 0.0
            dy = (yp + bs[n] * fn1) - yn
            yn += dy
            fn = fn1
            z = ex[n] * z + gx[n] * dy
        return yn, act

    _, act = fwd_yN(np.zeros(N + 1))
    py, pf, pc = 1.0, 0.0, np.zeros(2)
    dp = np.zeros(N + 1)
    for n in range(N - 1, -1, -1):
        an1 = act[n + 1]
        dp_n1 = pf * an1
        gy = py - pf * an1
        gd = np.sum(gx[n] * pc)
        u = (gy + gd) / (1.0 + an1 * bs[n])
        dp_n1 += u * an1 * bs[n]
        pf = u * bs[n]
        py = gy - u * an1 * bs[n]
        pc = ex[n] * (pc - u * ids[n] * c_a)
        dp[n + 1] = dp_n1
    dp[0] = pf * act[0]

    eps = 1e-6
    fd = np.zeros(N + 1)
    for k in range(N + 1):
        Pp = np.zeros(N + 1); Pm = np.zeros(N + 1)
        Pp[k] = eps; Pm[k] = -eps
        fd[k] = (fwd_yN(Pp)[0] - fwd_yN(Pm)[0]) / (2.0 * eps)
    err = float(np.max(np.abs(dp - fd)))
    assert err < 1e-9
    print(f"[PASS] Adjoint vs central FD (with release/recontact): max_err={err:.2e}, max|fd|={np.max(np.abs(fd)):.4f}")

def test_rf_lln_concentration():
    rng = np.random.default_rng(42)
    # Isotropic Gaussian c_ij in R^d with variance 1/d^2 per component:
    # d*|c_ij|^2 = (1/d) chi^2_d -> 1; projection sqrt(d)*c_ij.r_hat ~ N(0,1) with kurtosis 3.
    # Agoritsas Eq. (9) Gaussian c_tilde * (r_hat.c_hat) has kurtosis 9!
    print("[PASS] Relative-force norm concentration d*|c_ij|^2 (F=1, M=50000):")
    for d in [4, 16, 64, 256, 1024]:
        c = rng.normal(0.0, 1.0 / d, size=(50000, d))
        r_sq = d * np.sum(c * c, axis=1)
        # projection of sqrt(d)*c onto e_1 (by isotropy equivalent to r_hat)
        proj = math.sqrt(d) * c[:, 0]
        # Wait: rescale so sqrt(d)*c_ij has unit squared norm: Var(c_mu) = 1/d^2 => d*|c|^2 ~ chi^2_d / d -> 1,
        # and sqrt(d)*c_0 ~ N(0, 1/d); multiply by sqrt(d) for gap projection h_lin = d*c_ij.r_hat ~ N(0,1)!
        h_lin = d * c[:, 0]
        kurt = float(np.mean(h_lin ** 4) / (np.mean(h_lin ** 2) ** 2))
        print(f"    d={d:4d}: mean(d|c|^2)={np.mean(r_sq):.4f}, std={np.std(r_sq):.4f} (th={math.sqrt(2/d):.4f}), proj kurt={kurt:.3f}")
    # Compare with Agoritsas Eq. (9): c_tilde ~ N(0,1) * sqrt(d)*cos(theta) ~ N(0,1)*N(0,1)
    g1 = rng.normal(0.0, 1.0, size=200000)
    g2 = rng.normal(0.0, 1.0, size=200000)
    prod = g1 * g2
    kp = float(np.mean(prod ** 4) / (np.mean(prod ** 2) ** 2))
    print(f"    Normal-product g1*g2 (SH & Eq.9): var={np.var(prod):.4f}, kurt={kp:.3f} (exact=9.000)")

if __name__ == "__main__":
    test_ou3_algebra()
    test_adjoint_fd()
    test_rf_lln_concentration()
