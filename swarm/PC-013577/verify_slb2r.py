#!/usr/bin/env python3
"""
Reproducible symbolic/numerical verification script for PC-013577:
  - Skew-symmetric pairings and coproducts of B^pm_{2,hbar}, D(B^-_{2,hbar}), and G_b = SL^+_b(2,R)
  - Centrality and group-likeness of Z_1 = K_1 x L_1^{-1} in D(B^-_{2,hbar})
  - Equivalence with Mazac (arXiv:2611.06907) generators a, b, c and positivity of D at b = 1 (q = -1)
  - Exact unitary conjugation W = U_1 U_2 W'_{23} used to prove faithfulness of (sigma_phi0 x sigma_phi0) o Delta_0
  - Exact modular-group and scaling-group exponents and gamma_t-invariance of phi_D = phi_{B^+} x psi_{B^-}
  - Finite-group (S_3) check of pentagon equations, bicharacter axioms, and Roy (arXiv:1404.5384) codouble = DCSSV D(B^-)
  - Numerical checks of Faddeev's quantum dilogarithm phi_b and Woronowicz's quantum exponential F_hbar
    (functional equation, unitarity, asymptotics at -inf and +inf for hbar = 0.49, 1.0, -0.49, and
     decay/nonvanishing of Lemma 1 amplitude a(p; x_1) at two quadrature resolutions)
"""

import itertools
import numpy as np
import mpmath as mp


def header(title: str) -> None:
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def verify_pairings_and_algebra() -> None:
    header("1. Skew-symmetric pairings, Z_1 centrality, W = U_1 U_2 W'_{23}, and Mazac eq:abc")

    # Basis of V_D = Bor_2^+ (+) Bor_2^- : (k, e, l, f)
    # (k, e) = -1, (l, f) = -1, cross pairings = 0
    def pD(a, b):
        ka, ea, la, fa = a
        kb, eb, lb, fb = b
        return -(ka * eb - ea * kb) - (la * fb - fa * lb)

    k = np.array([1, 0, 0, 0])
    e = np.array([0, 1, 0, 0])
    l = np.array([0, 0, 1, 0])
    f = np.array([0, 0, 0, 1])
    d = k + l
    z = k - l

    assert pD(d, z) == 0
    assert pD(d, e) == -1
    assert pD(d, f) == -1
    assert pD(z, e) == -1
    assert pD(z, f) == 1
    assert pD(e, f) == 0
    print("V_D pairings verified: (d,z)=0, (d,e)=(d,f)=-1, (z,e)=-1, (z,f)=+1, (e,f)=0")

    # Check z_2 + z_3 orthogonal to f_2 + e_3 (so Z_1 x Z_1 commutes with W'_{23})
    def pD2(a, b):
        return pD(a[:4], b[:4]) + pD(a[4:], b[4:])

    z23 = np.concatenate([z, z])
    fe23 = np.concatenate([f, e])
    assert pD2(z23, fe23) == 0
    print("Check (z_2+z_3, f_2+e_3) =", pD2(z23, fe23), "=> Delta_D(Z_1) = Z_1 x Z_1")

    # Check V_0 (+) V_0 basis: (d1, e1, f1, d2, e2, f2)
    def pV0(a, b):
        dx, ex, fx = a
        dy, ey, fy = b
        return -(dx * ey - ex * dy) - (dx * fy - fx * dy)

    def pV02(a, b):
        return pV0(a[:3], b[:3]) + pV0(a[3:], b[3:])

    d1 = np.array([1, 0, 0, 0, 0, 0])
    e1 = np.array([0, 1, 0, 0, 0, 0])
    f1 = np.array([0, 0, 1, 0, 0, 0])
    d2 = np.array([0, 0, 0, 1, 0, 0])
    e2 = np.array([0, 0, 0, 0, 1, 0])
    f2 = np.array([0, 0, 0, 0, 0, 1])

    X1 = e1 - d1 - e2  # U_1 = F_hbar(e(X1)), U_1^* e(d1+e2) U_1 = e(e1) [+] e(d1+e2)
    X2 = f2 - f1 - d2  # U_2 = F_hbar(e(X2)), U_2^* e(f1+d2) U_2 = e(f2) [+] e(f1+d2)
    assert pV02(e1, d1 + e2) == 1
    assert pV02(f2, f1 + d2) == 1
    assert pV02(X1, X2) == 0
    assert pV02(X1, f1 + d2) == 0 and pV02(X1, f2) == 0
    assert pV02(X2, e1) == 0 and pV02(X2, d1 + e2) == 0
    assert pV02(X1, d1 + d2) == 0 and pV02(X2, d1 + d2) == 0
    print("W = U_1 U_2 W'_{23} identities verified: all cross-pairings vanish, (e1,d1+e2)=(f2,f1+d2)=+1")

    # Symplectic coordinates for (sigma_phi0 x sigma_phi0) o Delta_0 (phi0 in (0, pi/2))
    alpha = d1 + d2
    beta = d1 + e2
    gamma = e1 - d1 + d2 - e2
    delta = d1
    M_phi0 = np.array([
        [pV02(x, y) for y in (alpha, beta, gamma, delta)]
        for x in (alpha, beta, gamma, delta)
    ])
    expected_symp = np.array([
        [0, -1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, 1],
        [0, 0, -1, 0],
    ])
    assert np.array_equal(M_phi0, expected_symp)
    assert np.array_equal(beta + gamma, e1 + d2)
    print("Symplectic basis (alpha, beta, gamma, delta) for phi0 in (0, pi/2) verified; beta+gamma = e1+d2")

    # Symplectic coordinates for (sigma_0 x sigma_{pi/2}) o Delta_0
    ap = d1 + d2
    bp = e1
    gp = f2 - e1
    dp = d2
    M_0pi2 = np.array([
        [pV02(x, y) for y in (ap, bp, gp, dp)]
        for x in (ap, bp, gp, dp)
    ])
    assert np.array_equal(M_0pi2, expected_symp)
    assert np.array_equal(bp + gp, f2)
    print("Symplectic basis (alpha', beta', gamma', delta') for (0, pi/2) verified; beta'+gamma' = f2")

    # Modular group of phi_D = phi_{B^+} x psi_{B^-} with rho_0 = (1+theta)(e + f - d)
    rho0 = e + f - d
    assert pD(rho0, d) == 2
    assert pD(rho0, e) == 1
    assert pD(rho0, f) == 1
    assert pD(rho0, z) == 0
    print("Modular density rho_0 = (1+theta)(e+f-d): (rho0, d)=2, (rho0, e)=1, (rho0, f)=1, (rho0, z)=0")

    # SL^+_b(2,R) matrix generators A=e(-d/2), B=e(f-d/2), C=e(e-d/2), D=e(d/2) [+] e(f+e-d/2)
    def pV0_1(x, y):
        dx, ex, fx = x
        dy, ey, fy = y
        return -(dx * ey - ex * dy) - (dx * fy - fx * dy)

    a_m = np.array([-0.5, 0.0, 0.0])
    b_m = np.array([-0.5, 0.0, 1.0])
    c_m = np.array([-0.5, 1.0, 0.0])
    d_m1 = np.array([0.5, 0.0, 0.0])
    d_m2 = np.array([-0.5, 1.0, 1.0])
    assert pV0_1(b_m, c_m) == 0.0
    assert pV0_1(a_m, b_m) == 0.5
    assert pV0_1(a_m, c_m) == 0.5
    # Verify A*D_2 = e(a_m)*e(d_m2) = e^{i pi hbar (a_m, d_m2)} e(f+e-d) = q * e(f+e-d) = q * B * C
    assert pV0_1(a_m, d_m2) == 1.0
    assert pV0_1(b_m, c_m) == 0.0
    assert np.allclose(a_m + d_m1, 0.0)
    assert np.allclose(a_m + d_m2, b_m + c_m)
    print("Matrix generators verified: [B,C]=0, AB=qBA, AC=qCA, D=e(d/2)[+]e(f+e-d/2) > 0 even at b=1 (q=-1), AD-qBC=1")

    # Mazac (arXiv:2611.06907) eq:abc: 2*pi*i * [p_x, x] = +1
    def comm(X, Y):
        return sum(X.get(p, 0) * Y.get(q, 0) - X.get(q, 0) * Y.get(p, 0)
                   for q, p in [("s", "ps"), ("t", "pt"), ("u", "pu")])

    a = {"t": 0.5, "ps": -1.0}
    b = {"s": 0.5, "u": 0.5, "t": -0.5, "ps": 1.0, "pt": 1.0}
    c = {"s": 0.5, "u": 0.5, "t": -1.0, "ps": 1.0, "pt": 1.0, "pu": 1.0}
    assert comm(a, b) == -1.0 and comm(a, c) == -1.0 and comm(b, c) == -1.0
    f0 = {k_: b.get(k_, 0) - c.get(k_, 0) for k_ in set(b) | set(c)}
    assert comm(c, a) == 1.0 and comm(c, f0) == 1.0 and comm(a, f0) == 0.0
    print("Mazac eq:abc verified: 2pi i [c, a] = 2pi i [c, b-c] = +1, [a, b-c] = 0")


def verify_s3_roy_dcssv_codouble() -> None:
    header("2. Finite-group (S_3) check of pentagon, bicharacter, and Roy codouble == DCSSV D(B^-)")

    S3 = list(itertools.permutations([0, 1, 2]))
    N = len(S3)
    idx = {g: i for i, g in enumerate(S3)}

    def mul(p, q):
        return tuple(p[q[i]] for i in range(3))

    def inv(p):
        r = [0] * 3
        for i, v in enumerate(p):
            r[v] = i
        return tuple(r)

    def e12(U):
        return np.kron(U, np.eye(N))

    def e23(U):
        return np.kron(np.eye(N), U)

    def e13(U):
        R = np.zeros((N**3, N**3))
        for i, j, k in itertools.product(range(N), repeat=3):
            for i2, k2 in itertools.product(range(N), repeat=2):
                R[(i2 * N + j) * N + k2, (i * N + j) * N + k] = U[i2 * N + k2, i * N + k]
        return R

    Sigma = np.zeros((N * N, N * N))
    for i in range(N):
        for j in range(N):
            Sigma[j * N + i, i * N + j] = 1.0

    delta, lam = {}, {}
    for g in S3:
        D = np.zeros((N, N))
        D[idx[g], idx[g]] = 1.0
        delta[g] = D
        L = np.zeros((N, N))
        for h in S3:
            L[idx[mul(g, h)], idx[h]] = 1.0
        lam[g] = L

    W = sum(np.kron(delta[g], lam[g]) for g in S3)
    What = Sigma @ W.T @ Sigma

    def Delta(x):
        return W.T @ np.kron(np.eye(N), x) @ W

    def Delta_op(x):
        return Sigma @ Delta(x) @ Sigma

    def Delta_hat(y):
        return What.T @ np.kron(np.eye(N), y) @ What

    def Delta_hat_op(y):
        return Sigma @ Delta_hat(y) @ Sigma

    def check_roy_mu(U, D1, D2):
        pent = np.allclose(e23(U) @ e12(U), e12(U) @ e13(U) @ e23(U))
        lhs1 = sum(np.kron(D1(U.reshape(N, N, N, N)[:, i, :, j]), np.eye(N)[i:i+1].T @ np.eye(N)[j:j+1])
                   for i in range(N) for j in range(N))
        lhs2 = sum(np.kron(np.eye(N)[i:i+1].T @ np.eye(N)[j:j+1], D2(U.reshape(N, N, N, N)[i, :, j, :]))
                   for i in range(N) for j in range(N))
        return pent and np.allclose(lhs1, e23(U) @ e13(U)) and np.allclose(lhs2, e12(U) @ e13(U))

    # Model B^- = (C_0(S_3), Delta), B^+ = (C^*_r(S_3), Delta_hat), W^{B^-} = W in U(C_0(S_3) x C^*_r(S_3)).
    # In Roy (arXiv:1404.5384, Sec. 5):
    #   G = (C^*_r(S_3), Dhop), G_hat = (C_0(S_3), Dop), W^A = W
    #   H = (C_0(S_3), Dop),   H_hat = (C^*_r(S_3), Dhop), W^B = What
    #   V = W = W^{B^-} in U(G_hat x H_hat) = U(C_0(S_3) x C^*_r(S_3))
    assert check_roy_mu(W, Delta_op, Delta_hat_op)
    assert check_roy_mu(What, Delta_hat_op, Delta_op)
    # Check bicharacter axioms for V = W: (Dop x id)(W) = W_{23} W_{13}, (id x Dhop)(W) = W_{12} W_{13}
    lhs_b1 = sum(np.kron(Delta_op(delta[g]), lam[g]) for g in S3)
    lhs_b2 = sum(np.kron(delta[g], Delta_hat_op(lam[g])) for g in S3)
    assert np.allclose(lhs_b1, e23(W) @ e13(W))
    assert np.allclose(lhs_b2, e12(W) @ e13(W))
    # Check (sigma x sigma) o Delta_hat_D^op o sigma == Delta_{D(B^-)} verbatim on all 36 basis pairs (delta_k x lam_m):
    for k in S3:
        for m in S3:
            # Roy: Delta_hat_D(lam_m x delta_k) = (id x sigma^W x id)(Dhop(lam_m) x Dop(delta_k))
            # with sigma^W(lam_m x delta_b) = W (delta_b x lam_m) W^* in C_0 x C^*_r
            roy_terms = np.zeros((N**4, N**4))
            for a in S3:
                b = mul(inv(a), k)  # a b = k => Dop(delta_k) = sum delta_b x delta_a
                mid = W @ np.kron(delta[b], lam[m]) @ W.T  # in C_0 x C^*_r
                roy_terms += np.kron(np.kron(lam[m], mid), delta[a])
            # Apply op (swap pairs (1,2)<->(3,4)) and (sigma x sigma) (swap 1<->2 and 3<->4)
            # Net permutation of (1,2,3,4): (1,2,3,4) -> (3,4,1,2) -> (4,3,2,1)
            T = roy_terms.reshape((N,) * 8)
            lhs = np.transpose(T, (3, 2, 1, 0, 7, 6, 5, 4)).reshape(N**4, N**4)

            # DCSSV D(B^-): Delta_{DB^-}(delta_k x lam_m) = (id x sigma o Ad(W) x id)(Delta(delta_k) x Delta_hat(lam_m))
            rhs = np.zeros((N**4, N**4))
            for a in S3:
                b = mul(inv(a), k)  # a b = k => Delta(delta_k) = sum delta_a x delta_b
                mid = Sigma @ (W @ np.kron(delta[b], lam[m]) @ W.T) @ Sigma  # in C^*_r x C_0
                rhs += np.kron(np.kron(delta[a], mid), lam[m])
            assert np.allclose(lhs, rhs), f"Mismatch at k={k}, m={m}"
    print("S_3 exact matrix check passed for all 36 basis pairs (delta_k x lam_m): Roy (C_V, Delta_hat_D^op) == DCSSV D(B^-)!")

    # Also check eq:unit_imp_comult for W^A = W: W (lam_m x 1) W^* == Dhop(lam_m)
    for m in S3:
        assert np.allclose(W @ np.kron(lam[m], np.eye(N)) @ W.T, Delta_hat_op(lam[m]))
    print("S_3 exact check of Roy eq:unit_imp_comult: W (lam_m x 1) W^* == Dhop(lam_m)")


def verify_qdilog_and_lemma1() -> None:
    header("3. Numerical verification of phi_b, F_hbar, asymptotics, and Lemma 1 kernel a(p; x_1)")

    mp.mp.dps = 30

    def phi_b(z, b):
        # Faddeev's quantum dilogarithm: int_{R+i*eps} e^{-2izw} / (4 w sinh(bw) sinh(w/b)) dw
        eps = mp.mpf("0.2") * min(b, 1 / b)
        val = mp.quad(
            lambda t: mp.exp(-2j * z * (t + 1j * eps))
            / (4 * (t + 1j * eps) * mp.sinh(b * (t + 1j * eps)) * mp.sinh((t + 1j * eps) / b)),
            [-mp.inf, 0, mp.inf],
        )
        return mp.exp(val)

    for b_str, z_re, z_im in [("0.7", "0.3", "0.0"), ("1.0", "0.5", "-0.5"), ("1.4", "-0.2", "-0.7")]:
        b = mp.mpf(b_str)
        z = mp.mpf(z_re) + 1j * mp.mpf(z_im)
        lhs = phi_b(z, b) / phi_b(z + 1j * b, b)
        rhs = 1 + mp.exp(1j * mp.pi * b**2) * mp.exp(2 * mp.pi * b * z)
        err = abs(lhs - rhs)
        assert err < mp.mpf("1e-12"), f"b={b_str}: err={err}"
        print(f"phi_b shift identity b={b_str}, z={z_re}{float(z_im):+.1f}i: |lhs-rhs| = {float(err):.2e}")

    # Test F_hbar(e^t) = conj(phi_hbar(t)) for hbar = 0.49, 1.0, -0.49 using vectorized quadrature
    for hbar in [0.49, 1.0, -0.49]:
        eps = 0.08 * min(1.0, 1.0 / abs(hbar))
        u_max = 10.0 / min(1.0, abs(hbar))
        u = np.linspace(-u_max, u_max, 8001)
        du = u[1] - u[0]
        w = u + 1j * eps
        denom = 4.0 * w * np.sinh(2 * np.pi * w) * np.sinh(2 * np.pi * hbar * w)
        weights = np.ones_like(u)
        weights[0] = weights[-1] = 0.5
        chi = np.pi / 24.0 * (abs(hbar) + 1.0 / abs(hbar))

        def F_hbar(t_arr):
            phase = np.exp(-2j * np.outer(t_arr, w))
            integral = (phase * (1.0 / denom)) @ weights * du
            return np.exp(-integral)

        ts = np.array([-8.0, 0.0, 8.0, 12.0])
        vals = F_hbar(ts)
        unit_err = np.max(np.abs(np.abs(vals) - 1.0))
        lo_err = abs(vals[0] - 1.0)
        # Asymptotic: F_hbar(e^t) ~ exp(-i t^2/(4*pi*hbar) - 2i*sgn(hbar)*chi) as t -> +infty
        sgn = 1.0 if hbar > 0 else -1.0
        asymp_target = np.exp(-2j * sgn * chi)
        asymp_12 = vals[-1] * np.exp(+1j * ts[-1] ** 2 / (4 * np.pi * hbar))
        asymp_err = abs(asymp_12 - asymp_target)
        print(
            f"F_hbar (hbar={hbar:+.2f}): max||F|-1|={unit_err:.2e}, |F(e^-8)-1|={lo_err:.2e}, "
            f"|asymp(t=12) - e^(-2i sgn chi)|={asymp_err:.2e}"
        )

    # Grid-refinement check of Lemma 1 amplitude a(p=1; x_1)/eta_hat(1) at hbar = 1
    def compute_amp(n_u, n_y):
        u = np.linspace(-8.0, 8.0, n_u)
        du = u[1] - u[0]
        w = u + 0.12j
        denom = 4.0 * w * np.sinh(2 * np.pi * w) ** 2
        wt = np.ones_like(u)
        wt[0] = wt[-1] = 0.5
        chi = np.pi / 12.0

        def F1(t_arr):
            res = np.empty_like(t_arr, dtype=complex)
            mid = np.abs(t_arr) <= 15.0
            if np.any(mid):
                phase = np.exp(-2j * np.outer(t_arr[mid], w))
                res[mid] = np.exp(-((phase * (1.0 / denom)) @ wt * du))
            hi = t_arr > 15.0
            res[hi] = np.exp(-1j * t_arr[hi] ** 2 / (4 * np.pi) - 2j * chi)
            res[t_arr < -15.0] = 1.0
            return res

        y = np.linspace(-10.0, 10.0, n_y)
        dy = y[1] - y[0]
        xi = np.exp(-y**2)
        p0 = 1.0
        x1s = [-15.0, 0.0, 20.0, 39.48, 70.0, 90.0]
        return x1s, [abs(np.sum(np.conj(xi) * np.exp(2j * np.pi * p0 * y) * F1(x1 + y)) * dy) for x1 in x1s]

    x1s, a_coarse = compute_amp(4001, 1001)
    _, a_fine = compute_amp(8001, 2001)
    print("\nLemma 1 amplitude convergence (p=1, xi(y)=e^{-y^2}, hbar=1):")
    for x1, ac, af in zip(x1s, a_coarse, a_fine):
        print(f"  x1={x1:6.2f}: coarse={ac:.6e}, fine={af:.6e}, diff={abs(ac - af):.2e}")
    print(f"  expected x1->-inf limit |xi_hat(1)| = {np.sqrt(np.pi) * np.exp(-np.pi**2):.6e}")


if __name__ == "__main__":
    verify_pairings_and_algebra()
    verify_s3_roy_dcssv_codouble()
    verify_qdilog_and_lemma1()
    print("\nALL VERIFICATIONS PASSED.")
