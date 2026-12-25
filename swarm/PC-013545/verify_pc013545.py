"""Comprehensive verification script for submission/PC-013545/solution.md.

Tests Theorems 1-5 on single CPU core (no GPU):
  1. Theorem 1: D-dimensional multi-commutator weighted inverse estimate
     (D = 1, 2, 3, Fubini numbers F_D, principal submatrices + diagonal D >= 0,
     and D = 2 approximate-PGD product matrix F_k bound).
  2. Theorem 2: Exact BKM-CKG identity, Cauchy-Schwarz lower bound on B_theta,
     and D = 2 stretched-exponential truncation bound (r = c_0 s^{1/D}).
  3. Theorem 4: Disordered 2D XXZ model (AHLW26 form bound, uniform-in-beta
     clustering check, exact inclusion-exclusion polymer identity, Kotecky-Preiss
     convergence + Ursell subset-DP check, uniform-in-beta cluster-expansion
     expectation accuracy at beta = 1, 3, 10, 30, and end-to-end single-qubit
     Pauli learning via projected gradient descent).
  4. Theorem 5: Exact commuting Pauli Hamiltonian learning on a 2D toric code
     patch (verifying non-commuting boundary restrictions yet [M_B, H_in] = 0,
     exact recovery, lambda_min bound, integral log-error bound, and simulated
     single-qubit Pauli tomography) plus 2D Ising below T_c.
"""
import itertools
import math
import numpy as np
from scipy.linalg import expm, logm

# ---------------------------------------------------------------------------
# Basic Pauli utilities
# ---------------------------------------------------------------------------
I2 = np.array([[1, 0], [0, 1]], dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
PM = {'I': I2, 'X': X2, 'Y': Y2, 'Z': Z2}
N_op = np.array([[0, 0], [0, 1]], dtype=complex)       # (I - Z)/2
Sp = np.array([[0, 0], [1, 0]], dtype=complex)         # |1><0|
Sm = np.array([[0, 1], [0, 0]], dtype=complex)         # |0><1|


def kron_pauli(n, spec):
    res = np.array([[1.0]], dtype=complex)
    for i in range(n):
        res = np.kron(res, PM[spec.get(i, 'I')])
    return res


def bkm_inner_mat(H, beta, ops):
    """Exact BKM covariance matrix B[a,b] = B_theta(ops[a], ops[b])."""
    evals, U = np.linalg.eigh(H)
    evals = evals - evals.min()
    w = np.exp(-beta * evals)
    p = w / w.sum()
    diff = beta * (evals[None, :] - evals[:, None])
    p_diff = p[:, None] - p[None, :]
    K = np.empty_like(diff)
    sm = np.abs(diff) < 1e-9
    K[~sm] = p_diff[~sm] / diff[~sm]
    p_avg = 0.5 * (p[:, None] + p[None, :])
    K[sm] = p_avg[sm] * (1.0 - diff[sm]**2 / 24.0)
    t_ops = []
    for O in ops:
        Oe = U.conj().T @ O @ U
        mean = np.sum(p * np.diag(Oe)).real
        t_ops.append(Oe - mean * np.eye(len(p)))
    m = len(ops)
    B = np.zeros((m, m))
    for a in range(m):
        for b in range(a, m):
            val = np.sum(K * (t_ops[a] * t_ops[b].T)).real
            B[a, b] = B[b, a] = val
    return B, evals, U, p, K


def fubini(k):
    """Ordered Bell (Fubini) numbers F_0=1, F_1=1, F_2=3, F_3=13, ..."""
    F = [1]
    for m in range(1, k + 1):
        F.append(sum(math.comb(m, j) * F[m - j] for j in range(1, m + 1)))
    return F


def ad_multi(X_list, S, M):
    out = M
    for g in S:
        xg = X_list[g]
        out = xg[:, None] * out - out * xg[None, :]
    return out


# ---------------------------------------------------------------------------
# TEST 1: Theorem 1 (D-dimensional multi-commutator inverse & F_k stability)
# ---------------------------------------------------------------------------
def test_theorem_1():
    print("\n=== TEST 1: Theorem 1 (Z^D Multi-Commutator Inverse & PGD Stability) ===")
    F = fubini(5)
    assert F == [1, 1, 3, 13, 75, 541], f"Unexpected Fubini numbers: {F}"
    print(f"Fubini numbers F_0..F_5 = {F}")

    rng = np.random.default_rng(13545)
    # Build lattices for D=1, 2, 3 with multiplicity nu=2 per site
    configs = [
        (1, [(i,) for i in range(18)] * 2, 2),
        (2, [(x, y) for x in range(5) for y in range(5)] * 2, 2),
        (3, [(x, y, z) for x in range(3) for y in range(3) for z in range(2)] * 2, 2),
    ]
    for D, coords_list, nu in configs:
        coords = np.array(coords_list, dtype=float)
        m = len(coords)
        # Exponentially decaying SPD matrix (plus small random symmetric perturbation)
        dists = np.sum(np.abs(coords[:, None, :] - coords[None, :, :]), axis=2)
        A = np.exp(-0.9 * dists) * (0.6 + 0.4 * rng.uniform(-1, 1, size=(m, m)))
        A = 0.5 * (A + A.T)
        # Symmetrized random noise kept small so min_eig stays nice
        evals = np.linalg.eigvalsh(A)
        shift = max(0.0, 0.4 - evals[0])
        A += shift * np.eye(m)
        alpha = np.linalg.eigvalsh(A)[0]

        # Test both full matrix (S=all, Dmat=0) and random submatrix + diag >= 0
        for case in ("full", "sub_diag"):
            if case == "full":
                S_idx = np.arange(m)
                D_diag = np.zeros(m)
            else:
                S_idx = np.sort(rng.choice(m, size=int(0.75 * m), replace=False))
                D_diag = rng.uniform(0.0, 2.0, size=len(S_idx))
            B = A[np.ix_(S_idx, S_idx)] + np.diag(D_diag)
            Bc = coords[S_idx]
            X_list = [Bc[:, g] for g in range(D)]

            # Compute M_S using full A (verifying monotonicity M_S(B) <= M_S(A))
            R = 1.0
            for k in range(1, D + 1):
                for Sset in itertools.combinations(range(D), k):
                    prod_full = np.ones((m, m))
                    for g in Sset:
                        prod_full *= np.abs(coords[:, g:g+1] - coords[None, :, g])
                    M_S_full = np.max(np.sum(np.abs(A) * prod_full, axis=1))
                    prod_B = np.ones((len(S_idx), len(S_idx)))
                    for g in Sset:
                        prod_B *= np.abs(Bc[:, g:g+1] - Bc[None, :, g])
                    M_S_B = np.max(np.sum(np.abs(B) * prod_B, axis=1))
                    assert M_S_B <= M_S_full + 1e-12
                    R = max(R, (M_S_full / alpha) ** (1.0 / k))

            Y_list = [x / R for x in X_list]
            Binv = np.linalg.inv(B)
            # Check induction hypothesis ||ad_{Y_S}(B^{-1})||_2 <= F_|S| / alpha
            max_ratio = 0.0
            for k in range(0, D + 1):
                for Sset in itertools.combinations(range(D), k):
                    nrm = np.linalg.norm(ad_multi(Y_list, Sset, Binv), ord=2)
                    bnd = F[k] / alpha
                    assert nrm <= bnd * (1.0 + 1e-11), f"D={D} S={Sset}: {nrm} > {bnd}"
                    max_ratio = max(max_ratio, nrm / bnd)

            # Check weighted inverse bound
            inf_norm = np.max(np.sum(np.abs(Binv), axis=1))
            thm1_bound = (2.0 * F[D] * math.sqrt(nu * (3.0 * R) ** D)) / alpha
            assert inf_norm <= thm1_bound * (1.0 + 1e-11)

            # Also check exact D_w u bound for column a=0
            u = Binv[:, 0]
            w_vec = np.prod(1.0 + np.abs(Bc - Bc[0]) / R, axis=1)
            dw_u = np.linalg.norm(w_vec * u)
            assert dw_u <= (2.0 * F[D] / alpha) * (1.0 + 1e-11)
            assert np.sum(w_vec ** -2) <= nu * (3.0 * R) ** D * (1.0 + 1e-11)

            print(f"  D={D} {case:8s}: alpha={alpha:.3f}, R={R:.3f}, "
                  f"max(ad/bnd)={max_ratio:.3f}, ||B^-1||_inf={inf_norm:.3f} <= {thm1_bound:.2f}")

    # Test D=2 approximate-PGD product matrix F_k = G_1 ... G_k bound
    D = 2
    coords = np.array([(x, y) for x in range(5) for y in range(5)], dtype=float)
    m = len(coords)
    dists = np.sum(np.abs(coords[:, None, :] - coords[None, :, :]), axis=2)
    A0 = np.exp(-1.1 * dists)
    alpha0 = np.linalg.eigvalsh(A0)[0]
    M0 = np.max(np.sum(np.abs(A0), axis=1))
    r_star = 1.0
    for k in range(1, D + 1):
        for Sset in itertools.combinations(range(D), k):
            prod = np.ones((m, m))
            for g in Sset:
                prod *= np.abs(coords[:, g:g+1] - coords[None, :, g])
            MT = np.max(np.sum(np.abs(A0) * prod, axis=1))
            r_star = max(r_star, (MT / M0) ** (1.0 / k))
    step = 1.0 / M0
    q_beta = 1.0 - alpha0 / M0
    Fk = np.eye(m)
    max_fk_ratio = 0.0
    for k in range(1, 16):
        Dt = np.diag(rng.uniform(0.0, 1.0, size=m))
        Gk = Dt @ (np.eye(m) - step * A0)
        Fk = Gk @ Fk
        fk_inf = np.max(np.sum(np.abs(Fk), axis=1))
        Rk = r_star * k
        fk_bnd = (2 ** D) * math.sqrt(1 * (3.0 * Rk) ** D) * (q_beta ** max(0, k - D))
        assert fk_inf <= fk_bnd * (1.0 + 1e-11), f"k={k}: {fk_inf} > {fk_bnd}"
        max_fk_ratio = max(max_fk_ratio, fk_inf / fk_bnd)
    print(f"  D=2 PGD F_k check (k=1..15): q_beta={q_beta:.4f}, r_*={r_star:.3f}, "
          f"max(||F_k||_inf/bnd)={max_fk_ratio:.4f}")

    # Test (Z/5Z)^2 periodic torus with unitary twisted derivations tilde_delta_gamma
    L = 5
    D = 2
    t_coords = np.array([(x, y) for x in range(L) for y in range(L)] * 2, dtype=float)
    mt = len(t_coords)
    tdiff = np.abs(t_coords[:, None, :] - t_coords[None, :, :])
    tdper = np.minimum(tdiff, L - tdiff)
    tdists = np.sum(tdper, axis=2)
    At = np.exp(-0.9 * tdists) * (0.6 + 0.4 * rng.uniform(-1, 1, size=(mt, mt)))
    At = 0.5 * (At + At.T)
    ev_t = np.linalg.eigvalsh(At)
    At += max(0.0, 0.4 - ev_t[0]) * np.eye(mt)
    alpha_t = float(np.linalg.eigvalsh(At)[0])
    S_t = np.sort(rng.choice(mt, size=int(0.8 * mt), replace=False))
    Bt = At[np.ix_(S_t, S_t)] + np.diag(rng.uniform(0.0, 1.5, size=len(S_t)))
    Btc = t_coords[S_t]
    Rt = 1.0
    for k in range(1, D + 1):
        for Sset in itertools.combinations(range(D), k):
            prod = np.ones((mt, mt))
            for g in Sset:
                prod *= tdper[:, :, g]
            MT = float(np.max(np.sum(np.abs(At) * prod, axis=1)))
            Rt = max(Rt, (MT / alpha_t) ** (1.0 / k))
    ph = [np.exp(2j * math.pi * Btc[:, g] / L) for g in range(D)]
    def U_conj(g, M):
        return ph[g][:, None] * M * ph[g].conj()[None, :]
    def tdelta(Sset, M, scale=Rt):
        out = M.astype(complex)
        for g in Sset:
            out = (L / (2.0 * math.pi * scale)) * (U_conj(g, out) - out)
        return out
    # Verify twisted Leibniz identity on (Z/5Z)^2
    Btinv = np.linalg.inv(Bt)
    lhs = tdelta((0, 1), Bt @ Btinv)
    rhs = (U_conj(0, U_conj(1, Bt)) @ tdelta((0, 1), Btinv)
           + U_conj(1, tdelta((0,), Bt)) @ tdelta((1,), Btinv)
           + U_conj(0, tdelta((1,), Bt)) @ tdelta((0,), Btinv)
           + tdelta((0, 1), Bt) @ Btinv)
    leib_res = float(np.max(np.abs(lhs - rhs)))
    assert leib_res < 1e-12
    # Verify ||tilde_delta_T(B^-1)||_2 <= F_|T| / alpha and (1+pi)R inverse bound
    max_t_ratio = 0.0
    for k in range(0, D + 1):
        for Sset in itertools.combinations(range(D), k):
            nrm = float(np.linalg.norm(tdelta(Sset, Btinv), ord=2))
            bnd = F[k] / alpha_t
            assert nrm <= bnd * (1.0 + 1e-11), f"Torus S={Sset}: {nrm} > {bnd}"
            max_t_ratio = max(max_t_ratio, nrm / bnd)
    t_inf = float(np.max(np.sum(np.abs(Btinv), axis=1)))
    t_bnd = (2.0 * F[D] * math.sqrt(2 * ((1.0 + math.pi) * Rt) ** D)) / alpha_t
    assert t_inf <= t_bnd * (1.0 + 1e-11)
    # Verify torus PGD product matrix F_k with (1+pi)r_*
    At0 = np.exp(-1.1 * tdists)
    alpha_t0 = float(np.linalg.eigvalsh(At0)[0])
    M0_t = float(np.max(np.sum(np.abs(At0), axis=1)))
    rstar_t = 1.0
    for k in range(1, D + 1):
        for Sset in itertools.combinations(range(D), k):
            prod = np.ones((mt, mt))
            for g in Sset:
                prod *= tdper[:, :, g]
            rstar_t = max(rstar_t, (float(np.max(np.sum(np.abs(At0) * prod, axis=1))) / M0_t) ** (1.0 / k))
    qt = 1.0 - alpha_t0 / M0_t
    Fkt = np.eye(mt)
    max_fkt_ratio = 0.0
    for k in range(1, 16):
        Dt = np.diag(rng.uniform(0.0, 1.0, size=mt))
        Fkt = (Dt @ (np.eye(mt) - (1.0 / M0_t) * At0)) @ Fkt
        fkt_bnd = (2 ** D) * math.sqrt(2 * ((1.0 + math.pi) * rstar_t * k) ** D) * (qt ** max(0, k - D))
        max_fkt_ratio = max(max_fkt_ratio, float(np.max(np.sum(np.abs(Fkt), axis=1))) / fkt_bnd)
    assert max_fkt_ratio <= 1.0 + 1e-11
    print(f"  (Z/5Z)^2 torus twisted-deriv check: Leibniz={leib_res:.2e}, R={Rt:.3f}, "
          f"max(td/bnd)={max_t_ratio:.3f}, ||B^-1||_inf={t_inf:.3f} <= {t_bnd:.2f}, "
          f"PGD max_ratio={max_fkt_ratio:.4f}")
    print("  TEST 1 PASSED.")


# ---------------------------------------------------------------------------
# TEST 2: Theorem 2 (Exact BKM-CKG identity & CS lower bound)
# ---------------------------------------------------------------------------
def build_ckg_apply(H, beta, couplings):
    evals, U = np.linalg.eigh(H)
    d = len(evals)
    dE = evals[:, None] - evals[None, :]
    c_gauss = lambda x: (beta ** 2 / (2.0 * np.pi)) ** 0.25 * np.exp(-0.25 * beta ** 2 * x ** 2)
    gamma = lambda om: np.exp(-beta * np.maximum(om + 0.5 / beta, 0.0))
    B_coeff = 0.5j * np.tanh(0.25 * beta * dE)

    # Split omega grid at the corner -0.5/beta using Gauss-Legendre on two panels
    # so the CKG integral achieves machine-precision detailed balance (||L[rho]|| < 1e-13).
    corner = -0.5 / beta
    span = float(evals.max() - evals.min()) + 12.0 / beta
    n_sub = 80
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_sub)
    # Use a couple subintervals around corner matching Gaussian width 1/beta
    pts = [-span, corner - 4.0 / beta, corner, corner + 4.0 / beta, span]
    pts = sorted(set(p for p in pts if -span <= p <= span))
    omegas = []
    weights = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12:
            continue
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        omegas.append(mid + half * gl_x)
        weights.append(half * gl_w)
    omegas = np.concatenate(omegas)
    weights = np.concatenate(weights)

    jumps = []
    B_total = np.zeros((d, d), dtype=complex)
    for A in couplings:
        Ae = U.conj().T @ A @ U
        Q_a = np.zeros((d, d), dtype=complex)
        for om, wt in zip(omegas, weights):
            w = gamma(om) * wt
            if w < 1e-22:
                continue
            J = Ae * c_gauss(dE - om)
            if np.max(np.abs(J)) < 1e-15:
                continue
            Q_a += w * (J.conj().T @ J)
            jumps.append((w, J))
        B_total += B_coeff * Q_a

    p = np.exp(-beta * (evals - evals.min()))
    p /= p.sum()
    rho = U @ np.diag(p) @ U.conj().T

    def apply_L(X):
        Xe = U.conj().T @ X @ U
        out = -1j * (B_total @ Xe - Xe @ B_total)
        for w, J in jumps:
            JdJ = J.conj().T @ J
            out += w * (J @ Xe @ J.conj().T - 0.5 * (JdJ @ Xe + Xe @ JdJ))
        return U @ out @ U.conj().T

    def apply_Lstar(O):
        Oe = U.conj().T @ O @ U
        out = 1j * (B_total @ Oe - Oe @ B_total)
        for w, J in jumps:
            JdJ = J.conj().T @ J
            out += w * (J.conj().T @ Oe @ J - 0.5 * (JdJ @ Oe + Oe @ JdJ))
        return U @ out @ U.conj().T

    return rho, apply_L, apply_Lstar, evals, U, p


def test_theorem_2():
    print("\n=== TEST 2: Theorem 2 (Exact BKM-CKG Identity & CS Bound) ===")
    couplings = [kron_pauli(2, {0: p}) for p in 'XYZ'] + [kron_pauli(2, {1: p}) for p in 'XYZ']
    models = [
        ("2-qubit TFIM",
         [kron_pauli(2, {0: 'X'}), kron_pauli(2, {1: 'X'}),
          kron_pauli(2, {0: 'Z'}), kron_pauli(2, {1: 'Z'}),
          kron_pauli(2, {0: 'Z', 1: 'Z'})],
         np.array([-0.6, -0.4, 0.2, -0.3, -0.9])),
        ("2-qubit XXZ",
         [kron_pauli(2, {0: 'Z'}), kron_pauli(2, {1: 'Z'}),
          kron_pauli(2, {0: 'X', 1: 'X'}) + kron_pauli(2, {0: 'Y', 1: 'Y'}),
          kron_pauli(2, {0: 'Z', 1: 'Z'})],
         np.array([-0.75, -0.85, 0.15, -0.10])),
    ]
    for mname, terms, theta in models:
        H = sum(t * P for t, P in zip(theta, terms))
        v = np.linspace(0.3, -0.5, len(terms))
        v /= np.linalg.norm(v)
        W = sum(vi * P for vi, P in zip(v, terms))
        for beta in [1.0, 2.5, 4.0]:
            # Rescaled parameters beta_t = 2*beta, H_t = H/2 (as in Theorem 2 proof)
            beta_t = 2.0 * beta
            H_t = 0.5 * H
            rho, apply_L, apply_Lstar, evals, U, p = build_ckg_apply(H_t, beta_t, couplings)
            stat_err = np.linalg.norm(apply_L(rho))
            assert stat_err < 1e-12, f"||L[rho]|| = {stat_err}"

            # Compute exact B_theta(W, W), B_theta(W, -L*[W]), B_theta(-L*[W], -L*[W])
            Q = -apply_Lstar(W)
            # Check Q is Hermitian and centered
            assert np.max(np.abs(Q - Q.conj().T)) < 1e-12
            assert abs(np.trace(rho @ Q)) < 1e-12

            Bmat, *_ = bkm_inner_mat(H, beta, [W, Q])
            b_ww, b_wq, b_qq = Bmat[0, 0], Bmat[0, 1], Bmat[1, 1]
            # Finite-difference check of lim_{t->0+} -Tr(L_{H/2 + tW, 2beta}[rho] * tW) / t^2
            # = 2*beta * B_theta(W, -L_{H/2, 2beta}*[W])
            eps = 1e-6
            _, Lp, *_ = build_ckg_apply(H_t + eps * W, beta_t, couplings)
            lhs = -np.trace(Lp(rho) @ (eps * W)).real / (eps ** 2)
            rhs = 2.0 * beta * b_wq
            rel = abs(lhs - rhs) / abs(rhs)
            assert rel < 1e-5, f"{mname} beta={beta}: rel_err={rel}"
            # Cauchy-Schwarz check
            assert b_wq ** 2 <= b_ww * b_qq * (1.0 + 1e-12)
            assert b_ww >= (b_wq ** 2) / b_qq * (1.0 - 1e-12)
            print(f"  {mname:13s} beta={beta:.1f}: ||L[rho]||={stat_err:.1e}, "
                  f"FD_rel={rel:.2e}, B(W,W)={b_ww:.4e}, CS_lb={b_wq**2/b_qq:.4e}")

    # Verify the D=2 r = c_0 s^{1/D} exponent inequality from Theorem 2
    for D in [1, 2, 3]:
        C2, xi, R = 1.5, 2.0, 1
        c0 = min(0.1, 1.0 / (14.0 * (4.0 * C2 * xi + 1.0) ** (1.0 / D)))
        s0 = max(1, math.ceil(((2 * R + 1) / c0) ** D))
        for s in [s0 + 1, 2 * s0, 10 * s0]:
            ell = math.floor(c0 * (s ** (1.0 / D)))
            vol_sum = (2 * R + 4 * ell + 1) ** D + (2 * R + 6 * ell + 1) ** D
            dist_lb = s - 5 * ell
            assert dist_lb >= 0.5 * s
            assert C2 * vol_sum <= s / (4.0 * xi)
            assert C2 * vol_sum - dist_lb / xi <= -s / (4.0 * xi)
        print(f"  Scaling check D={D}: c0={c0:.4f}, s0={s0}, net exponent <= -s/(4*xi) OK")
    print("  TEST 2 PASSED.")


# ---------------------------------------------------------------------------
# TEST 3: Theorem 4 (2D disordered XXZ, AHLW26 polymer expansion & PGD learning)
# ---------------------------------------------------------------------------
def grid_edges(Lx, Ly):
    edges = []
    for x in range(Lx):
        for y in range(Ly):
            i = x * Ly + y
            if x + 1 < Lx:
                edges.append((i, (x + 1) * Ly + y))
            if y + 1 < Ly:
                edges.append((i, x * Ly + (y + 1)))
    return edges


def kron_local_dict(n, ops_dict):
    res = np.array([[1.0]], dtype=complex)
    for i in range(n):
        res = np.kron(res, ops_dict.get(i, I2))
    return res


def xxz_components(n, edges, c_vec, Jp_vec, Jz_vec):
    """Build rescaled H_tilde = 2*H = sum_x h_x + sum_e v_e (and shifted v_e^sh <= 0).
    In Pauli form: H = const + sum_x h_x_pauli Z_x + sum_e [Jp (XX+YY) + Jz ZZ].
    """
    D = 2
    h_terms = [2.0 * c_vec[x] * kron_local_dict(n, {x: N_op}) for x in range(n)]
    v_edges = []
    a_bound = 0.0
    for e_idx, (x, y) in enumerate(edges):
        xy_hop = kron_local_dict(n, {x: Sp, y: Sm}) + kron_local_dict(n, {x: Sm, y: Sp})
        nn_int = kron_local_dict(n, {x: N_op, y: N_op})
        ve = 4.0 * Jp_vec[e_idx] * xy_hop + 8.0 * Jz_vec[e_idx] * nn_int
        v_edges.append(ve)
        a_bound = max(a_bound, 4.0 * (abs(Jp_vec[e_idx]) + abs(Jz_vec[e_idx])))
    # Check relative form bound per edge: |<ve>| <= a_edge * <Nx + Ny>
    for e_idx, (x, y) in enumerate(edges):
        Nxy = kron_local_dict(n, {x: N_op}) + kron_local_dict(n, {y: N_op})
        # Restrict to 2-qubit subspace to check exact operator inequality
        ve2 = 4.0 * Jp_vec[e_idx] * (np.kron(Sp, Sm) + np.kron(Sm, Sp)) + 8.0 * Jz_vec[e_idx] * np.kron(N_op, N_op)
        N2 = np.kron(N_op, I2) + np.kron(I2, N_op)
        a_e = 4.0 * (abs(Jp_vec[e_idx]) + abs(Jz_vec[e_idx]))
        assert np.linalg.eigvalsh(a_e * N2 - ve2)[0] >= -1e-13
        assert np.linalg.eigvalsh(a_e * N2 + ve2)[0] >= -1e-13
    # Shifted v_e^sh <= 0
    a_tilde = a_bound
    h_mult = np.zeros(n)
    v_sh = []
    for e_idx, (x, y) in enumerate(edges):
        Nxy = kron_local_dict(n, {x: N_op}) + kron_local_dict(n, {y: N_op})
        # Use unshifted h_z >= N_z since 2*c_z >= 1
        Hxy0 = h_terms[x] + h_terms[y]
        v_s = v_edges[e_idx] - a_tilde * Hxy0
        assert np.linalg.eigvalsh(v_s)[-1] <= 1e-12
        v_sh.append(v_s)
        h_mult[x] += a_tilde
        h_mult[y] += a_tilde
    h_sh = [(1.0 + h_mult[x]) * h_terms[x] for x in range(n)]
    H_total = sum(h_sh) + sum(v_sh)
    H_orig = sum(h_terms) + sum(v_edges)
    assert np.max(np.abs(H_total - H_orig)) < 1e-12
    return h_sh, v_sh, H_total


def ursell_coeff(adj):
    """Exact Ursell function sum_{G conn} (-1)^{|E(G)|} by O(3^l) subset DP."""
    l = len(adj)
    if l == 1:
        return 1.0
    # a[mask] = 1 if induced subgraph on mask has NO edges, else 0
    no_edge = [True] * (1 << l)
    for mask in range(1, 1 << l):
        # check lowest bit against rest
        lb = mask & -mask
        i = lb.bit_length() - 1
        rest = mask ^ lb
        no_edge[mask] = no_edge[rest] and ((adj[i] & rest) == 0)
    # Wait: Ursell is sum_{G <= G_inc connected} (-1)^{|E(G)|}!
    # So a(U) = sum_{G <= G_inc[U]} (-1)^{|E(G)|} = (1 - 1)^{|E(G_inc[U])|} = 1 iff no edges!
    c = [0.0] * (1 << l)
    for mask in range(1, 1 << l):
        if mask & (mask - 1) == 0:
            c[mask] = 1.0
            continue
        lb = mask & -mask
        val = 1.0 if no_edge[mask] else 0.0
        # iterate proper subsets sub of mask containing lb
        sub = (mask - 1) & mask
        while sub > 0:
            if (sub & lb) and no_edge[mask ^ sub]:
                val -= c[sub]
            sub = (sub - 1) & mask
        c[mask] = val
    return c[(1 << l) - 1]


def polymer_expectation_xxz(n, edges, h_sh, v_sh, beta, pauli_op, pauli_sites, K_max):
    """Exact AHLW26 polymer-model cluster expansion truncated at total size <= K_max.
    Polymers are nonempty subsets I of edge indices {0..|E|-1} whose edge-graph is connected
    (unmarked: disjoint from pauli_sites; marked: I union pauli_sites connected).
    Returns exact truncated estimate of Tr(pauli_op * rho_beta).
    """
    m_e = len(edges)
    # Precompute on-site Z_x^0 and diagonal H_x^0
    hx_diag = np.array([np.diag(h).real for h in h_sh])  # (n, 2^n) too big if done globally -> per qubit
    site_e1 = []
    for x in range(n):
        # eigenvalue of h_sh[x] on |1> (|0> has 0)
        d_x = np.diag(h_sh[x]).real
        site_e1.append(float(d_x.max()))
    site_e1 = np.array(site_e1)
    Z0_site = 1.0 + np.exp(-beta * site_e1)

    # Extract 2-qubit matrix of each v_sh[e]
    v_2q = []
    for e_idx, (x, y) in enumerate(edges):
        # Project v_sh[e] onto sites (x, y) by taking 0 on all other sites
        idx = []
        for sxy in range(4):
            sx, sy = (sxy >> 1) & 1, sxy & 1
            full = (sx << (n - 1 - x)) | (sy << (n - 1 - y))
            idx.append(full)
        v_2q.append(v_sh[e_idx][np.ix_(idx, idx)])

    pauli_set = set(pauli_sites)
    # 2^|Y|-dim operator for pauli_op on pauli_sites (ordered)
    Y_list = sorted(pauli_set)
    # Build small matrix on Y_list
    Y_dim = 1 << len(Y_list)
    idx_Y = []
    for s in range(Y_dim):
        full = 0
        for b, q in enumerate(Y_list):
            bit = (s >> (len(Y_list) - 1 - b)) & 1
            full |= (bit << (n - 1 - q))
        idx_Y.append(full)
    O_Y = pauli_op[np.ix_(idx_Y, idx_Y)]
    # rho_Y^0
    e_Y = np.array([sum(site_e1[q] * ((s >> (len(Y_list) - 1 - b)) & 1)
                        for b, q in enumerate(Y_list)) for s in range(Y_dim)])
    w_Y = np.exp(-beta * e_Y)
    mu0 = float(np.sum(np.diag(O_Y).real * w_Y) / np.sum(w_Y))

    def edge_union_sites(I_tup):
        s = set()
        for e in I_tup:
            s.add(edges[e][0])
            s.add(edges[e][1])
        return s

    def is_connected_edges(I_tup, extra_sites=None):
        verts = edge_union_sites(I_tup)
        if extra_sites:
            verts |= extra_sites
        if not verts:
            return True
        adj_v = {v: set() for v in verts}
        for e in I_tup:
            x, y = edges[e]
            adj_v[x].add(y)
            adj_v[y].add(x)
        # extra_sites (pauli_sites) form a clique (connected)
        if extra_sites:
            el = list(extra_sites)
            for i in range(len(el)):
                for j in range(i + 1, len(el)):
                    adj_v[el[i]].add(el[j])
                    adj_v[el[j]].add(el[i])
        start = next(iter(verts))
        seen = {start}
        stack = [start]
        while stack:
            u = stack.pop()
            for w in adj_v[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return len(seen) == len(verts)

    def eval_polymer_weights(I_tup, marked):
        sites = sorted(edge_union_sites(I_tup) | (pauli_set if marked else set()))
        pos = {q: b for b, q in enumerate(sites)}
        ns = len(sites)
        dim = 1 << ns
        # Build H0_sites diagonal
        H0_d = np.zeros(dim)
        for s in range(dim):
            val = 0.0
            for b, q in enumerate(sites):
                if (s >> (ns - 1 - b)) & 1:
                    val += site_e1[q]
            H0_d[s] = val
        Z0_s = float(np.sum(np.exp(-beta * H0_d)))
        # Build local edge matrices
        v_loc = []
        for e in I_tup:
            x, y = edges[e]
            px, py = pos[x], pos[y]
            mat = np.zeros((dim, dim), dtype=complex)
            vm = v_2q[e]
            for s in range(dim):
                bx = (s >> (ns - 1 - px)) & 1
                by = (s >> (ns - 1 - py)) & 1
                r_xy = (bx << 1) | by
                base = s & ~((1 << (ns - 1 - px)) | (1 << (ns - 1 - py)))
                for c_xy in range(4):
                    nx_b, ny_b = (c_xy >> 1) & 1, c_xy & 1
                    col = base | (nx_b << (ns - 1 - px)) | (ny_b << (ns - 1 - py))
                    mat[s, col] = vm[r_xy, c_xy]
            v_loc.append(mat)
        # Inclusion-exclusion T_I
        TI = np.zeros((dim, dim), dtype=complex)
        k_e = len(I_tup)
        for mask in range(1 << k_e):
            sgn = -1.0 if ((k_e - mask.bit_count()) % 2) else 1.0
            H_M = np.diag(H0_d).astype(complex)
            for j in range(k_e):
                if (mask >> j) & 1:
                    H_M += v_loc[j]
            ev, U = np.linalg.eigh(H_M)
            # exp(-beta * H_M) (stable for all beta > 0 since H_M >= 0!)
            expM = (U * np.exp(-beta * ev)[None, :]) @ U.conj().T
            TI += sgn * expM
        if not marked:
            return float(np.trace(TI).real / Z0_s), 0.0
        # Embed O_Y on sites
        O_loc = np.zeros((dim, dim), dtype=complex)
        pY = [pos[q] for q in Y_list]
        y_clear = 0
        for p in pY:
            y_clear |= (1 << (ns - 1 - p))
        for s in range(dim):
            r_y = 0
            for p in pY:
                r_y = (r_y << 1) | ((s >> (ns - 1 - p)) & 1)
            base = s & ~y_clear
            for c_y in range(Y_dim):
                col = base
                for b, p in enumerate(pY):
                    col |= (((c_y >> (len(pY) - 1 - b)) & 1) << (ns - 1 - p))
                O_loc[s, col] = O_Y[r_y, c_y]
        u0 = float(np.trace(TI).real / Z0_s)
        u1 = float(np.trace(O_loc @ TI).real / Z0_s)
        # Derivative of (u0 + lam*u1)/(1 + lam*mu0) at lam=0 is u1 - u0*mu0
        return u0, u1 - u0 * mu0

    # Enumerate all polymers with size <= K_max
    unmarked = []  # (I_tup, sites, size, w0)
    marked = []    # (I_tup, sites_union_Y, size, w0, w1)
    for k_e in range(1, min(m_e, K_max) + 1):
        for I_tup in itertools.combinations(range(m_e), k_e):
            vs = edge_union_sites(I_tup)
            if (vs & pauli_set) == set() and is_connected_edges(I_tup):
                w0, _ = eval_polymer_weights(I_tup, False)
                unmarked.append((I_tup, frozenset(vs), k_e, w0))
            if k_e <= K_max and is_connected_edges(I_tup, pauli_set):
                w0, w1 = eval_polymer_weights(I_tup, True)
                marked.append((I_tup, frozenset(vs | pauli_set), k_e, w0, w1))

    # Build combined polymer list: indices 0..len(marked)-1 are marked, rest unmarked
    polys = [(True, x[2], x[3], x[4], x[1]) for x in marked] + \
            [(False, x[2], x[3], 0.0, x[1]) for x in unmarked]
    np_tot = len(polys)
    n_mk = len(marked)

    # Incompatibility bitmasks: two unmarked incompatible iff sites overlap;
    # unmarked & marked incompatible iff sites overlap; two marked always incompatible.
    incomp = [0] * np_tot
    for i in range(np_tot):
        mi, _, _, _, si = polys[i]
        mask = 0
        for j in range(np_tot):
            mj, _, _, _, sj = polys[j]
            if (mi and mj) or (len(si & sj) > 0):
                mask |= (1 << j)
        incomp[i] = mask

    # Exact enumeration of ordered tuples (i_1, ..., i_l) with at least one marked
    # and sum size <= K_max, using canonical sorted multiset + permutation factor l!/prod(m_c!)
    est_deriv = mu0
    total_clusters = 0

    def dfs_multiset(cur_list, cur_size, min_idx, has_mk, conn_mask):
        nonlocal est_deriv, total_clusters
        if has_mk:
            # check if cur_list is connected (already guaranteed by growth from marked?
            # we start with canonical nondecreasing, so check connectivity explicitly)
            l = len(cur_list)
            seen = 1
            stack = [0]
            while stack:
                u = stack.pop()
                for v in range(l):
                    if not ((seen >> v) & 1) and ((incomp[cur_list[u]] >> cur_list[v]) & 1):
                        seen |= (1 << v)
                        stack.append(v)
            if seen == (1 << l) - 1:
                total_clusters += 1
                adj = [0] * l
                for u in range(l):
                    for v in range(l):
                        if u != v and ((incomp[cur_list[u]] >> cur_list[v]) & 1):
                            adj[u] |= (1 << v)
                phi = ursell_coeff(adj)
                if phi != 0.0:
                    # multiplicity factor: 1 / prod(count!)
                    mult = 1.0
                    run = 1
                    for t in range(1, l):
                        if cur_list[t] == cur_list[t - 1]:
                            run += 1
                            mult *= run
                        else:
                            run = 1
                    # derivative of prod_i (w0_i + lam * w1_i) at lam = 0
                    prod_w0 = 1.0
                    deriv = 0.0
                    for idx_p in cur_list:
                        prod_w0 *= polys[idx_p][2]
                    # handle possible w0 == 0 safely
                    for t in range(l):
                        if polys[cur_list[t]][3] == 0.0:
                            continue
                        term = polys[cur_list[t]][3]
                        for s in range(l):
                            if s != t:
                                term *= polys[cur_list[s]][2]
                        deriv += term
                    est_deriv += (phi / mult) * deriv
        # extend with next polymer >= min_idx
        for nxt in range(min_idx, np_tot):
            sz = polys[nxt][1]
            if cur_size + sz <= K_max:
                cur_list.append(nxt)
                dfs_multiset(cur_list, cur_size + sz, nxt,
                             has_mk or (nxt < n_mk), conn_mask | incomp[nxt])
                cur_list.pop()

    dfs_multiset([], 0, 0, False, 0)
    return est_deriv, total_clusters, len(unmarked), len(marked)


def test_theorem_4():
    print("\n=== TEST 3: Theorem 4 (2D Disordered XXZ, AHLW26 Polymer Expansion & PGD) ===")
    # 2x3 lattice, n=6, 7 edges
    Lx, Ly = 2, 3
    n = Lx * Ly
    edges = grid_edges(Lx, Ly)
    c_vec = np.array([0.65, 0.80, 0.55, 0.90, 0.72, 0.60])
    Jp_vec = np.array([0.015, -0.012, 0.018, -0.010, 0.014, -0.016, 0.011])
    Jz_vec = np.array([-0.012, 0.010, -0.015, 0.008, -0.011, 0.013, -0.009])
    h_sh, v_sh, H = xxz_components(n, edges, c_vec, Jp_vec, Jz_vec)

    # Check exact inclusion-exclusion identity for Z_Lambda / Z_Lambda^0 on 2x2 (4 edges)
    e4 = grid_edges(2, 2)
    h4, v4, H4 = xxz_components(4, e4, c_vec[:4], Jp_vec[:4], Jz_vec[:4])
    beta_chk = 3.0
    Z_exact = np.sum(np.exp(-beta_chk * np.linalg.eigvalsh(H4)))
    H0_4 = sum(h4)
    Z0_exact = np.sum(np.exp(-beta_chk * np.linalg.eigvalsh(H0_4)))
    ie_sum = 0.0
    for k_e in range(len(e4) + 1):
        for I_tup in itertools.combinations(range(len(e4)), k_e):
            # TI
            TI = np.zeros((16, 16), dtype=complex)
            for mask in range(1 << k_e):
                sgn = -1.0 if ((k_e - mask.bit_count()) % 2) else 1.0
                HM = H0_4.copy()
                for j in range(k_e):
                    if (mask >> j) & 1:
                        HM += v4[I_tup[j]]
                TI += sgn * expm(-beta_chk * HM)
            ie_sum += np.trace(TI).real / Z0_exact
    ie_err = abs(ie_sum - Z_exact / Z0_exact)
    assert ie_err < 1e-12
    print(f"  2x2 Inclusion-exclusion Z/Z0 identity error (beta=3): {ie_err:.2e}")

    # Check uniform-in-beta cluster expansion accuracy on 2x2 XXZ at beta = 1, 3, 10, 30!
    obs_list = [
        ("Z_0", kron_pauli(4, {0: 'Z'}), [0]),
        ("X_0X_1", kron_pauli(4, {0: 'X', 1: 'X'}), [0, 1]),
        ("Z_0Z_1", kron_pauli(4, {0: 'Z', 1: 'Z'}), [0, 1]),
    ]
    evals4, U4 = np.linalg.eigh(H4)
    for beta in [1.0, 3.0, 10.0, 30.0]:
        p4 = np.exp(-beta * (evals4 - evals4.min()))
        p4 /= p4.sum()
        rho4 = (U4 * p4[None, :]) @ U4.conj().T
        errs = {}
        for K in [1, 2, 3]:
            max_e = 0.0
            for oname, op, sites in obs_list:
                exact_v = float(np.trace(rho4 @ op).real)
                est_v, ncl, nun, nmk = polymer_expectation_xxz(4, e4, h4, v4, beta, op, sites, K)
                max_e = max(max_e, abs(est_v - exact_v))
            errs[K] = max_e
        print(f"  2x2 XXZ cluster-exp max|err| beta={beta:4.1f}: "
              f"K=1:{errs[1]:.2e}, K=2:{errs[2]:.2e}, K=3:{errs[3]:.2e}")
        assert errs[3] < 1e-3

    # Verify Ursell function on K_3, P_3, K_4
    assert ursell_coeff([0]) == 1.0
    assert ursell_coeff([0b10, 0b01]) == -1.0
    assert ursell_coeff([0b110, 0b101, 0b011]) == 2.0  # K_3: 1 - 3 + 3 - 1? Wait: 3 trees - 1 K3 = +2!
    assert ursell_coeff([0b010, 0b101, 0b010]) == 1.0  # P_3: 1 tree = +1
    assert ursell_coeff([0b1110, 0b1101, 0b1011, 0b0111]) == -6.0  # K_4: (-1)^3 * 3! = -6!
    print("  Ursell DP verified on K_1, K_2, P_3, K_3, K_4.")

    # Verify Kotecky-Preiss majorant on |lam| <= 0.26 and eta_0 = (zeta/100)*(p/8)^K bound
    D_kp = 2
    C0_kp = 8 * D_kp
    p_req = (64.0 * math.sqrt(math.e) * C0_kp) ** -2
    assert p_req < math.exp(-2.0)  # ensures alpha = 0.5*log(1/p) >= 1
    mobius_026 = (1.0 + 2.0 * 0.26) / (1.0 - 2.0 * 0.26)
    assert mobius_026 <= 4.0
    ru_kp = C0_kp * math.sqrt(math.e * p_req)
    rm_kp = 2.0 * C0_kp * math.sqrt(math.e * p_req)
    kp_un = 8.0 * ru_kp / (1.0 - ru_kp)   # for w_maj_un = 2 * p^s, |V(g0) u Y| <= 4 s(g0)
    kp_mk = 4.0 * rm_kp / (1.0 - rm_kp)   # for w_maj_mk = 4 * p^s
    assert kp_un <= 0.25 and kp_mk <= 0.25
    # Verify eta_0 suppresses 8^k for k <= K with zero K! loss
    zeta_t, K_t = 1e-3, 10
    eta0_t = (zeta_t / 100.0) * ((p_req / 8.0) ** K_t)
    assert max(12.0 * (8.0 ** k) * eta0_t / (p_req ** k) for k in range(1, K_t + 1)) <= 0.03 * zeta_t / 0.25 + 1e-18
    assert 12.0 * (8.0 ** K_t) * eta0_t / (p_req ** K_t) <= (3.0 / 25.0) * zeta_t + 1e-18
    print(f"  KP check (D=2, p_req={p_req:.2e}, |lam|<=0.26): mob={mobius_026:.3f}<=4, "
          f"kp_un={kp_un:.4f}<=0.25, kp_mk={kp_mk:.4f}<=0.25, "
          f"12*8^K*eta0/p^K={(12.0*(8.0**K_t)*eta0_t/(p_req**K_t)):.2e}<=0.12*zeta")

    # Verify BKM Hessian uniformity on 2x2 vs 2x3 XXZ (strong field)
    for (lx, ly) in [(2, 2), (2, 3)]:
        nn = lx * ly
        es = grid_edges(lx, ly)
        cs = c_vec[:nn]
        jps = Jp_vec[:len(es)]
        jzs = Jz_vec[:len(es)]
        # Build Pauli-basis terms (Z_x, X_x X_y + Y_x Y_y, Z_x Z_y)
        terms = [kron_pauli(nn, {x: 'Z'}) for x in range(nn)] + \
                [kron_pauli(nn, {x: 'X', y: 'X'}) + kron_pauli(nn, {x: 'Y', y: 'Y'}) for x, y in es] + \
                [kron_pauli(nn, {x: 'Z', y: 'Z'}) for x, y in es]
        th = np.concatenate([-cs, 2.0 * jps, 2.0 * jzs])  # in H_tilde = 2*H (shift const ignored)
        # Re-check: H_tilde = const + sum(-c_x - 2 sum J_z) Z_x + 2 Jp (XX+YY) + 2 Jz ZZ
        hz = np.array([-cs[x] - 2.0 * sum(jzs[ei] for ei, (u, v) in enumerate(es) if u == x or v == x)
                       for x in range(nn)])
        th = np.concatenate([hz, 2.0 * jps, 2.0 * jzs])
        Hm = sum(t * P for t, P in zip(th, terms))
        for beta in [1.0, 2.0]:
            B, *_ = bkm_inner_mat(Hm, beta, terms)
            ev = np.linalg.eigvalsh(B)
            Binv = np.max(np.sum(np.abs(np.linalg.inv(B)), axis=1))
            print(f"  XXZ {lx}x{ly} beta={beta:.1f}: min_eig(B)={ev[0]:.4f}, ||B^-1||_inf={Binv:.2f}")

    # End-to-end single-qubit Pauli learning via PGD on 2x2 XXZ at beta = 1.5
    rng = np.random.default_rng(2026)
    e_s = grid_edges(2, 2)
    terms_s = [kron_pauli(4, {x: 'Z'}) for x in range(4)] + \
              [kron_pauli(4, {x: 'X', y: 'X'}) + kron_pauli(4, {x: 'Y', y: 'Y'}) for x, y in e_s] + \
              [kron_pauli(4, {x: 'Z', y: 'Z'}) for x, y in e_s]
    # True parameters in Pauli box [-1, -0.5]^4 x [-0.04, 0.04]^8
    theta_true = np.array([-0.62, -0.78, -0.57, -0.84, 0.025, -0.020, 0.030, -0.018,
                           -0.022, 0.019, -0.025, 0.015])
    H_true = sum(t * P for t, P in zip(theta_true, terms_s))
    beta_l = 1.5
    ev_t, U_t = np.linalg.eigh(H_true)
    pt = np.exp(-beta_l * (ev_t - ev_t.min()))
    pt /= pt.sum()
    rho_true = (U_t * pt[None, :]) @ U_t.conj().T

    # Simulate single-qubit Pauli measurements in ONLY 3 bases: Z^4, X^4, Y^4!
    N_per_basis = 200000
    mu_hat = np.zeros(len(terms_s))
    for basis_name, b_op, idx_list in [
        ('Z', Z2, list(range(4)) + list(range(8, 12))),
        ('X', X2, list(range(4, 8))),
        ('Y', Y2, list(range(4, 8))),
    ]:
        # Born probabilities in single-qubit product basis
        rot = np.eye(1, dtype=complex)
        if basis_name == 'Z':
            u1 = I2
        elif basis_name == 'X':
            u1 = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)
        else:
            u1 = np.array([[1, -1j], [1, 1j]], dtype=complex) / math.sqrt(2)
        for _ in range(4):
            rot = np.kron(rot, u1)
        probs = np.real(np.diag(rot @ rho_true @ rot.conj().T))
        probs = np.maximum(probs, 0.0)
        probs /= probs.sum()
        counts = rng.multinomial(N_per_basis, probs)
        emp = counts / N_per_basis
        bits = np.array([[1 - 2 * ((s >> (3 - q)) & 1) for s in range(16)] for q in range(4)])
        if basis_name == 'Z':
            for x in range(4):
                mu_hat[x] = float(emp @ bits[x])
            for ei, (x, y) in enumerate(e_s):
                mu_hat[8 + ei] = float(emp @ (bits[x] * bits[y]))
        else:
            for ei, (x, y) in enumerate(e_s):
                mu_hat[4 + ei] += float(emp @ (bits[x] * bits[y]))

    mu_true = np.array([np.trace(rho_true @ P).real for P in terms_s])
    mu_err = np.max(np.abs(mu_hat - mu_true))

    # Run PGD using cluster-expansion oracle (K=2) on box [-1, -0.5]^4 x [-0.04, 0.04]^8!
    lo = np.array([-1.0] * 4 + [-0.04] * 8)
    hi = np.array([-0.5] * 4 + [0.04] * 8)
    theta_cur = 0.5 * (lo + hi)
    step_pgd = 0.25 / (beta_l ** 2)
    def mu_from_cluster(th, K=2):
        # Map Pauli params of H = sum th_x Z_x + sum th_p (XX+YY) + sum th_z ZZ
        # to c_x, Jp, Jz in xxz_components (where H_tilde = 2*H):
        #   2*c_x*N_x = c_x*(I - Z_x)
        #   4*Jp*(Sp*Sm + Sm*Sp) = 2*Jp*(XX + YY)  => Jp = th_p
        #   8*Jz*N_x*N_y = 2*Jz*(I - Z_x - Z_y + ZZ) => Jz = th_z
        #   Z_x coeff in 2*H is 2*th_x = -c_x - 2*sum_{y~x} Jz => c_x = -2*th_x - 2*sum Jz
        jp = th[4:8]
        jz = th[8:12]
        cx = np.array([-2.0 * th[x] - 2.0 * sum(jz[ei] for ei, (u, v) in enumerate(e_s) if u == x or v == x)
                       for x in range(4)])
        h_s, v_s, _ = xxz_components(4, e_s, cx, jp, jz)
        out = np.zeros(12)
        for x in range(4):
            out[x], *_ = polymer_expectation_xxz(4, e_s, h_s, v_s, 0.5 * beta_l, terms_s[x], [x], K)
        for ei, (x, y) in enumerate(e_s):
            out[4 + ei], *_ = polymer_expectation_xxz(4, e_s, h_s, v_s, 0.5 * beta_l, terms_s[4 + ei], [x, y], K)
            out[8 + ei], *_ = polymer_expectation_xxz(4, e_s, h_s, v_s, 0.5 * beta_l, terms_s[8 + ei], [x, y], K)
        return out

    # Sanity-check exact parameter mapping against H_true
    jp0, jz0 = theta_true[4:8], theta_true[8:12]
    cx0 = np.array([-2.0 * theta_true[x] - 2.0 * sum(jz0[ei] for ei, (u, v) in enumerate(e_s) if u == x or v == x)
                    for x in range(4)])
    _, _, H_chk = xxz_components(4, e_s, cx0, jp0, jz0)
    H_diff = H_chk - 2.0 * H_true
    assert np.max(np.abs(H_diff - H_diff[0, 0] * np.eye(16))) < 1e-12

    mu_cl_true = mu_from_cluster(theta_true, K=2)
    print(f"  Cluster-exp (K=2) vs exact at theta_true: max_err={np.max(np.abs(mu_cl_true - mu_true)):.4e}")
    # Check 120 PGD steps (step = 0.4 / beta_l^2, K=2)
    step_pgd = 0.4 / (beta_l ** 2)
    for it in range(120):
        g = beta_l * (mu_hat - mu_from_cluster(theta_cur, K=2))
        theta_cur = np.clip(theta_cur - step_pgd * g, lo, hi)
    param_err = float(np.max(np.abs(theta_cur - theta_true)))
    print(f"  2x2 XXZ E2E learning (beta=1.5, 3 Pauli bases, N={3*N_per_basis}): "
          f"||mu_hat-mu||_inf={mu_err:.4e}, ||theta_hat-theta||_inf={param_err:.4e}")
    assert param_err < 0.05
    print("  TEST 3 PASSED.")


# ---------------------------------------------------------------------------
# TEST 4: Theorem 5 (Commuting Pauli: 2D toric code patch + 2D Ising < T_c)
# ---------------------------------------------------------------------------
def test_theorem_5():
    print("\n=== TEST 4: Theorem 5 (Commuting Pauli: Toric Code Patch & 2D Ising < T_c) ===")
    # Build a 10-qubit 2D toric-code patch with 2 stars and 3 plaquettes (mutually commuting!)
    # Layout: 2 adjacent horizontal plaquettes sharing edge 4, plus top/bottom/side edges:
    #   --0--   --1--
    #   |   |   |   |
    #   2   3   4   5
    #   |   |   |   |
    #   --6--   --7--
    #   Wait: let's define an explicit 3x2 grid of 7 edges? Better: 10 edges of two 4-cycles sharing edge 3,
    #   plus two stars at the two shared central vertices (top shared vertex touches 0,1,3,8; bottom touches 6,7,3,9)!
    # Qubits: 0=TL, 1=TR, 2=L, 3=M, 4=R, 5=BL, 6=BR, 7=top_ext, 8=bot_ext
    # Plaquette L: Z_0 Z_2 Z_3 Z_5
    # Plaquette R: Z_1 Z_3 Z_4 Z_6
    # Star Top:    X_0 X_1 X_3 X_7
    # Star Bot:    X_3 X_5 X_6 X_8
    # Check pairwise commutativity:
    #   Plaq L & Star Top share {0, 3} (even=2 -> commute!)
    #   Plaq R & Star Top share {1, 3} (even=2 -> commute!)
    #   Plaq L & Star Bot share {3, 5} (even=2 -> commute!)
    #   Plaq R & Star Bot share {3, 6} (even=2 -> commute!)
    # Add two extra boundary Z-checks touching {0, 7} and {1, 7}? No, add star on outer qubit 2: X_2 X_9 (shares 2 with Plaq L -> wait, odd!).
    # Add commuting boundary Z_9 on extra qubit 9 coupled to Star Top -> Star Top' = X_0 X_1 X_3 X_7, Plaq U = Z_0 Z_7 Z_9!
    # Check: Plaq U shares {0, 7} with Star Top (2 -> commute!), {} with Star Bot, {0} with Plaq L (both Z -> commute!).
    # Add Plaq D = Z_5 Z_8 Z_9 (shares {5,8} with Star Bot -> commute!, {9} with Plaq U -> Z!).
    # Notice: target term P_0 = Plaq L = Z_0 Z_2 Z_3 Z_5 (A = {0,2,3,5}).
    #   I_0 = {Plaq L, Plaq R (shares 3), Star Top (shares 0,3), Star Bot (shares 3,5), Plaq U (shares 0), Plaq D (shares 5)}
    #   B = {1, 4, 6, 7, 8, 9} (so A u B = all 10 qubits -> shrink! Drop Plaq U, Plaq D so C is nonempty!)
    # Better: 10 qubits with target A = {0, 1, 2}, and C nonempty:
    #   P_0 (target): Z_0 Z_1 Z_2 Z_3? Let's make a clean 3x3 strip of 10 qubits:
    #   Terms on 10 qubits:
    #     P_0 = Z_0 Z_1 Z_2 Z_3 (plaquette 0; A = {0,1,2,3})
    #     P_1 = X_0 X_1 X_4 X_5 (star touching 0,1; adds 4,5 to B)
    #     P_2 = X_2 X_3 X_6 X_7 (star touching 2,3; adds 6,7 to B)
    #     P_3 = Z_4 Z_5 Z_8 Z_9 (plaquette in B u C! shares {4,5} with P_1 -> commutes! adds 8,9 to C!)
    #     P_4 = Z_6 Z_7 Z_8 Z_9 (plaquette in B u C! shares {6,7} with P_2 -> commutes!)
    #     P_5 = X_4 X_6 X_8 (extra term on B u C? wait shares {4,8} with P_3 (2), {6,8} with P_4 (2), {} with P_0 -> commutes!)
    #     Check boundary restrictions on B = {4,5,6,7}!!
    #       P_1|_B = X_4 X_5, P_2|_B = X_6 X_7, P_3|_B = Z_4 Z_5, P_4|_B = Z_6 Z_7, P_5|_B = X_4 X_6!
    #       Notice P_1|_B and P_3|_B commute, BUT P_5|_B = X_4 X_6 ANTICOMMUTES with P_3|_B = Z_4 Z_5 (shares 4 -> 1!)!
    #       AND P_1|_B = X_4 X_5 ANTICOMMUTES with P_6|_B where P_6 = Z_4 Z_6 Z_8 (shares 4 with P_1, 8 with P_5? wait)!
    #     Even better: P_3 = Z_4 Z_6 Z_8 Z_9? Check overlap with P_1 = X_0 X_1 X_4 X_5: shares ONLY {4} (anticommutes)!
    #     So add qubit 5 to P_3? Use P_3 = Z_4 Z_5 Z_8 Z_9, P_4 = Z_6 Z_7 Z_8 Z_9, P_5 = X_4 X_6 Z_8? No, P_5 = X_4 X_6 X_8 X_9 (shares {4,8,9}=3 with P_3 -> odd).
    #     Just add P_5 = Z_5 Z_7 Z_8 (no, keep X/Z): P_5 = X_4 X_5 X_6 X_7 (commutes with P_3, P_4, P_0, P_1, P_2).
    #     To make RESTRICTED boundary terms ANTICOMMUTE on B:
    #     P_3 = Z_4 Z_6 X_5 X_7? No, CSS: P_3 = Z_4 Z_5 Z_8 Z_9 (shares {4,5} with P_1 -> comm),
    #     add qubit 8 in X: P_5 = X_4 X_8 (shares {4} with P_3 -> no).
    #     Simple non-CSS commuting toric-like: P_3 = Z_4 Z_8, P_4 = Z_5 Z_8 (wait: shares 1 with P_1 -> no).
    #     Use P_3 = Z_4 Z_5 Z_8 Z_9, P_4 = Z_4 Z_6 Z_8 (Wait: shares 1 with P_1 -> make P_5 = Z_4 Z_6 X_8! Wait: shares {4} with P_1!).
    #     Of course! In B u C, P_3 = Z_4 Z_5 Z_8, P_4 = Z_4 Z_6 Z_8 -> to commute with P_1 = X_0 X_1 X_4 X_5, P_5 must hit {4,5} evenly -> P_5 = Z_4 Z_5 Z_6 Z_7 Z_9!
    #     For boundary-restriction anticommutation on B = {4,5,6,7}: take P_3 = Z_4 Z_5 Z_8 Z_9 and P_4 = X_4 X_8! Wait: P_4 hits P_1 in X -> commutes! Hits P_3 in {4, 8} (2 sites -> commutes!)!
    #     BOOM!! CHECK P_4|_B = X_4 AND P_3|_B = Z_4 Z_5: THEY ANTICOMMUTE ({X_4, Z_4 Z_5} = 0)!!
    n = 10
    specs = [
        {0: 'Z', 1: 'Z', 2: 'Z', 3: 'Z'},  # P_0 (target, A = {0,1,2,3})
        {0: 'X', 1: 'X', 4: 'X', 5: 'X'},  # P_1 (in I_0, adds {4,5} to B)
        {2: 'X', 3: 'X', 6: 'X', 7: 'X'},  # P_2 (in I_0, adds {6,7} to B)
        {4: 'Z', 5: 'Z', 8: 'Z', 9: 'Z'},  # P_3 (in B_0, acts on B u C)
        {4: 'X', 8: 'X'},                  # P_4 (in B_0, acts on B u C; P_4|_B = X_4 anticommutes with P_3|_B = Z_4 Z_5!)
        {6: 'Z', 7: 'Z', 9: 'Z'},          # P_5 (in B_0, acts on B u C)
        {8: 'Z', 9: 'Z'},                  # P_6 (wait: shares 8 with P_4 -> anticomm! change to Z_9)
    ]
    specs[6] = {9: 'Z'}  # commutes with ALL P_0..P_5! In O_0 (purely on C = {8, 9})!
    P_ops = [kron_pauli(n, s) for s in specs]
    # Verify global pairwise commutativity
    for i in range(len(P_ops)):
        for j in range(i + 1, len(P_ops)):
            assert np.max(np.abs(P_ops[i] @ P_ops[j] - P_ops[j] @ P_ops[i])) < 1e-13, f"P_{i}, P_{j} don't commute!"
    # Verify boundary restrictions P_3|_B and P_4|_B DO anticommute!
    P3_B = kron_pauli(4, {0: 'Z', 1: 'Z'})
    P4_B = kron_pauli(4, {0: 'X'})
    anticomm_err = np.max(np.abs(P3_B @ P4_B + P4_B @ P3_B))
    assert anticomm_err < 1e-13
    print(f"  Verified P_3|_B and P_4|_B strictly anticommute on B (||{{., .}}|| = {anticomm_err:.1e})!")

    h_true = np.array([0.73, -0.82, 0.55, 0.91, -0.64, 0.48, -0.77])
    H = sum(h * P for h, P in zip(h_true, P_ops))
    # Partition for P_0: A={0,1,2,3}, B={4,5,6,7}, C={8,9}
    H_in = h_true[0] * P_ops[0] + h_true[1] * P_ops[1] + h_true[2] * P_ops[2]
    H_bdry = h_true[3] * P_ops[3] + h_true[4] * P_ops[4] + h_true[5] * P_ops[5]
    H_out = h_true[6] * P_ops[6]
    AB = list(range(8))
    P0_AB = kron_pauli(8, {0: 'Z', 1: 'Z', 2: 'Z', 3: 'Z'})
    H_in_AB = (h_true[0] * kron_pauli(8, {0: 'Z', 1: 'Z', 2: 'Z', 3: 'Z'}) +
               h_true[1] * kron_pauli(8, {0: 'X', 1: 'X', 4: 'X', 5: 'X'}) +
               h_true[2] * kron_pauli(8, {2: 'X', 3: 'X', 6: 'X', 7: 'X'}))

    for beta in [0.5, 1.5, 3.0]:
        ev, U = np.linalg.eigh(H)
        w = np.exp(-beta * (ev - ev.min()))
        p = w / w.sum()
        rho = (U * p[None, :]) @ U.conj().T
        # Partial trace over C = {8, 9} (last 2 qubits)
        rho_AB = np.trace(rho.reshape(256, 4, 256, 4), axis1=1, axis2=3)
        # Check exact M_B commutation with H_in_AB
        evb, Ub = np.linalg.eigh(H_bdry + H_out)
        eb_mat = (Ub * np.exp(-beta * (evb - evb.min()))[None, :]) @ Ub.conj().T
        M_B = np.trace(eb_mat.reshape(256, 4, 256, 4), axis1=1, axis2=3)
        comm_err = np.max(np.abs(M_B @ H_in_AB - H_in_AB @ M_B))
        assert comm_err < 1e-12
        # Check exact parameter recovery
        log_rho = logm(rho_AB)
        h0_rec = -np.trace(P0_AB @ log_rho).real / (beta * 256.0)
        rec_err = abs(h0_rec - h_true[0])
        assert rec_err < 1e-12
        # Check lambda_min lower bound
        lmin = float(np.linalg.eigvalsh(rho_AB)[0])
        norm_in = np.sum(np.abs(h_true[:3]))
        norm_bd = np.sum(np.abs(h_true[3:6]))
        lmin_bnd = (2.0 ** -8) * math.exp(-2.0 * beta * (norm_in + norm_bd))
        assert lmin >= lmin_bnd * (1.0 - 1e-12)
        print(f"  Toric-like beta={beta:.1f}: [M_B,H_in]={comm_err:.1e}, "
              f"|h0_rec-h0|={rec_err:.1e}, lmin={lmin:.2e} >= {lmin_bnd:.2e}")

    # Test integral representation bound ||log A - log B|| <= (2/lmin) ||A - B||
    rng = np.random.default_rng(7)
    M0 = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    B0 = 0.5 * (M0 + M0.conj().T)
    B0 = B0 - (np.linalg.eigvalsh(B0)[0] - 0.1) * np.eye(8)
    lmin0 = float(np.linalg.eigvalsh(B0)[0])
    dM = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    dM = 0.5 * (dM + dM.conj().T)
    dM *= (0.4 * lmin0 / np.linalg.norm(dM, ord=2))
    A0 = B0 + dM
    log_diff = np.linalg.norm(logm(A0) - logm(B0), ord=2)
    log_bnd = (2.0 / lmin0) * np.linalg.norm(dM, ord=2)
    assert log_diff <= log_bnd
    print(f"  Log-perturbation check: ||log A - log B||_2={log_diff:.4f} <= {log_bnd:.4f}")

    # Simulated 2D classical Ising tomography below T_c (beta=1.5 > beta_c=0.4407) on 3x3 torus!
    Lx, Ly = 3, 3
    nn = Lx * Ly
    edges = []
    for x in range(Lx):
        for y in range(Ly):
            i = x * Ly + y
            edges.append((i, ((x + 1) % Lx) * Ly + y))
            edges.append((i, x * Ly + ((y + 1) % Ly)))
    # Build diagonal probabilities
    states = np.arange(1 << nn)
    bits = np.array([1 - 2 * ((states >> (nn - 1 - i)) & 1) for i in range(nn)], dtype=float)
    J_true = rng.uniform(-1.0, 1.0, size=len(edges))
    h_fields = rng.uniform(-0.5, 0.5, size=nn)
    E_diag = -sum(h_fields[i] * bits[i] for i in range(nn)) - sum(J_true[ei] * bits[u] * bits[v] for ei, (u, v) in enumerate(edges))
    beta_is = 1.5
    probs = np.exp(-beta_is * (E_diag - E_diag.min()))
    probs /= probs.sum()
    # Target edge e0 = (0, 1): A = {0, 1}, B = all other neighbors of 0 and 1
    e0 = edges[0]
    A_s = set(e0)
    B_s = set()
    for (u, v) in edges:
        if u in A_s or v in A_s:
            B_s.add(u)
            B_s.add(v)
    B_s -= A_s
    patch = sorted(A_s | B_s)  # size 7 on 3x3 (leaves 2 sites in C!)
    # Check exact parameter recovery from marginal on patch
    ps = len(patch)
    marg = np.zeros(1 << ps)
    for st in range(1 << nn):
        idx_p = 0
        for q in patch:
            idx_p = (idx_p << 1) | ((st >> (nn - 1 - q)) & 1)
        marg[idx_p] += probs[st]
    # Single-qubit Z-basis samples -> empirical marginal
    N_samp = 500000
    counts = rng.multinomial(N_samp, marg)
    emp = np.maximum(counts / N_samp, 0.5 / N_samp)
    # Parity of e0 inside patch
    pos = {q: b for b, q in enumerate(patch)}
    par0 = np.array([(1 - 2 * ((s >> (ps - 1 - pos[e0[0]])) & 1)) *
                     (1 - 2 * ((s >> (ps - 1 - pos[e0[1]])) & 1)) for s in range(1 << ps)])
    J0_exact = float(np.sum(par0 * np.log(marg)) / (beta_is * (1 << ps)))
    J0_hat = float(np.sum(par0 * np.log(emp)) / (beta_is * (1 << ps)))
    assert abs(J0_exact - J_true[0]) < 1e-12
    print(f"  2D Ising 3x3 torus (beta=1.5 > beta_c, |A u B|={ps}): "
          f"|J0_exact-J0|={abs(J0_exact-J_true[0]):.1e}, |J0_hat-J0|={abs(J0_hat-J_true[0]):.4f} (N={N_samp})")
    print("  TEST 4 PASSED.")


if __name__ == "__main__":
    test_theorem_1()
    test_theorem_2()
    test_theorem_4()
    test_theorem_5()
    print("\nALL VERIFICATIONS PASSED!")
