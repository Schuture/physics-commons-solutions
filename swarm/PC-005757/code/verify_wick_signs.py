#!/usr/bin/env python3
"""Grassmann signs and selected convention checks in isospin symmetry.

This is a toy Wilson calculation with one seeded SU(3) link background.
The independent charged-operator check concerns a specified SU(2) identity.
No collaboration's action, stochastic estimator or code is being reproduced.
"""
import json
from pathlib import Path
import itertools
import numpy as np
from scipy import linalg


# ----------------------------------------------------------------------
# 1. Exact symbolic Grassmann Wick-contraction sign engine
# ----------------------------------------------------------------------
def grassmann_perm_sign(order):
    """Sign of permutation mapping [0,1,...,n-1] to order."""
    inv = 0
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            if order[i] > order[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def wick_sign_of_pairing(pairs):
    """Exact sign of <psi_bar(0) psi(1) psi_bar(2) psi(3) psi_bar(4) psi(5)>
    for a pairing given as list of (psi_idx, psi_bar_idx) = propagator G(psi, psi_bar).

    Standard Grassmann rule:
      <psi(a) psi_bar(b)> = +G(a, b)
    Reorder fields to [a0, b0, a1, b1, a2, b2] -> sign = sgn(perm).
    Each closed fermion loop contributes a trace AND the exact Grassmann sign (-1).
    Here the sign is computed directly by reordering the fields.
    """
    seq = []
    for a, b in pairs:
        seq.extend([a, b])
    return grassmann_perm_sign(seq)


def test_exact_grassmann_signs():
    print("=== 1. EXACT GRASSMANN WICK CONTRACTION SIGNS ===")
    # Fields in correlator < (psib_0 G0 psi_1)(z) (psib_2 G1 psi_3)(y) (psib_4 G2 psi_5)(x) >
    # Note: psib_0 at z, psi_1 at z, psib_2 at y, psi_3 at y, psib_4 at x, psi_5 at x
    # Contraction Connected I:  G(x,z) G(z,y) G(y,x) = (5,0), (1,2), (3,4)
    s_c1 = wick_sign_of_pairing([(5, 0), (1, 2), (3, 4)])
    # Contraction Connected II: G(x,y) G(y,z) G(z,x) = (5,2), (3,0), (1,4)
    s_c2 = wick_sign_of_pairing([(5, 2), (3, 0), (1, 4)])
    # Contraction V-disc I (loop at y): G(y,y) * G(x,z) G(z,x) = (3,2), (5,0), (1,4)
    s_d1 = wick_sign_of_pairing([(3, 2), (5, 0), (1, 4)])
    # Contraction V-disc II (loop at z): G(z,z) * G(x,y) G(y,x) = (1,0), (5,2), (3,4)
    s_d2 = wick_sign_of_pairing([(1, 0), (5, 2), (3, 4)])
    # Contraction P-disc (loop at x): G(x,x) * G(z,y) G(y,z) = (5,4), (1,2), (3,0)
    s_p = wick_sign_of_pairing([(5, 4), (1, 2), (3, 0)])
    # Fully disconnected: G(z,z) G(y,y) G(x,x) = (1,0), (3,2), (5,4)
    s_f = wick_sign_of_pairing([(1, 0), (3, 2), (5, 4)])
    print(f"  Connected I  (1 loop):  {s_c1:+d} * Tr[G(x,z) g_mu G(z,y) g_nu G(y,x) g_5]")
    print(f"  Connected II (1 loop):  {s_c2:+d} * Tr[G(x,y) g_nu G(y,z) g_mu G(z,x) g_5]")
    print(f"  V-disc I     (2 loops): {s_d1:+d} * Tr[G(y,y) g_nu] Tr[G(x,z) g_mu G(z,x) g_5]")
    print(f"  V-disc II    (2 loops): {s_d2:+d} * Tr[G(z,z) g_mu] Tr[G(x,y) g_nu G(y,x) g_5]")
    print(f"  P-disc       (2 loops): {s_p:+d} * Tr[G(x,x) g_5]  Tr[G(z,y) g_nu G(y,z) g_mu]")
    print(f"  Fully disc   (3 loops): {s_f:+d} * Tr[G(z,z) g_mu] Tr[G(y,y) g_nu] Tr[G(x,x) g_5]")
    assert s_c1 == s_c2 == -1
    assert s_d1 == s_d2 == s_p == +1
    assert s_f == -1

    # Flavor/charge factors for P_pi = (1/sqrt(2)) (ubar g5 u - dbar g5 d), J = sum_f Q_f psib_f g psi_f
    Q = {"u": 2 / 3, "d": -1 / 3, "s": -1 / 3, "c": 2 / 3}
    c_pi = {"u": 1 / np.sqrt(2), "d": -1 / np.sqrt(2), "s": 0.0, "c": 0.0}
    q_conn = sum(c_pi[f] * Q[f] ** 2 for f in Q)
    q_disc_l = sum(c_pi[f] * Q[f] for f in ("u", "d")) * (Q["u"] + Q["d"])
    q_disc_s = sum(c_pi[f] * Q[f] for f in ("u", "d")) * Q["s"]
    q_disc_c = sum(c_pi[f] * Q[f] for f in ("u", "d")) * Q["c"]
    q_pdisc = sum(c_pi[f] for f in ("u", "d"))  # cancels in isoQCD!
    print(f"  Charge factors (P=tau3/sqrt(2)): Q_conn={q_conn:+.6f} (=sqrt(2)/6), "
          f"Q_disc(l)={q_disc_l:+.6f}, Q_disc(s)={q_disc_s:+.6f}, Q_disc(c)={q_disc_c:+.6f}, "
          f"Q_pdisc={q_pdisc:+.6f}")
    print(f"  Ratio Q_disc(l)/Q_conn = {q_disc_l/q_conn:+.6f} (= +1), "
          f"Q_disc(s)/Q_conn = {q_disc_s/q_conn:+.6f} (= -1), "
          f"Q_disc(c)/Q_conn = {q_disc_c/q_conn:+.6f} (= +2)")
    # With P^dag = -P (Euclidean: (psib g5 psi)^dag = -psib g5 psi):
    print("  Including P^dag = -P (Euclidean): Connected has +sqrt(2)/6 * (C_I + C_II) = +sqrt(2)/3 Re[...],")
    print("    V-disc has -sqrt(2)/6 * (D_I + D_II) with D_I = Tr[(G_l - G_s + 2 G_c)(y,y) g_nu] Tr[G_l(x,z) g_mu G_l(z,x) g_5].")
    # For P proportional to tau3 with no 1/sqrt(2), the combined connected coefficient on Re(c1) is +2/3, and the light vector-loop coefficient on each assignment is -1/3.
    assert np.isclose(q_conn, np.sqrt(2) / 6)
    assert np.isclose(q_disc_l, np.sqrt(2) / 6)
    assert np.isclose(q_disc_s, -np.sqrt(2) / 6)
    assert np.isclose(q_disc_c, np.sqrt(2) / 3)
    assert np.isclose(q_pdisc, 0.0)


# ----------------------------------------------------------------------
# 2. Build Euclidean gamma matrices (chiral / Dirac) and SU(3) Wilson Dirac matrix
# ----------------------------------------------------------------------
def euclidean_gammas(convention="hermitian"):
    s0 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    # Chiral Euclidean basis: gamma_mu^\dag = gamma_mu, {g_mu, g_nu} = 2 delta_{mu,nu}
    g0 = np.block([[0 * s0, s0], [s0, 0 * s0]])
    g1 = np.block([[0 * s0, -1j * sx], [1j * sx, 0 * s0]])
    g2 = np.block([[0 * s0, -1j * sy], [1j * sy, 0 * s0]])
    g3 = np.block([[0 * s0, -1j * sz], [1j * sz, 0 * s0]])
    g = [g0, g1, g2, g3]
    g5 = g0 @ g1 @ g2 @ g3
    assert np.allclose(g5, g5.conj().T) and np.allclose(g5 @ g5, np.eye(4))
    for mu in range(4):
        assert np.allclose(g[mu], g[mu].conj().T)
        assert np.allclose(g[mu] @ g5 + g5 @ g[mu], 0)
        for nu in range(4):
            assert np.allclose(g[mu] @ g[nu] + g[nu] @ g[mu], 2 * (mu == nu) * np.eye(4))
    if convention == "antihermitian":
        g = [1j * gm for gm in g]
    return g, g5


def random_su3(rng):
    z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    q, _ = linalg.qr(z)
    det = np.linalg.det(q)
    q /= det ** (1 / 3)
    return q


def build_wilson_dirac(dims, U, mass, g, r=1.0):
    """Build full dense Wilson Dirac matrix on dims=(Lt, Lx, Ly, Lz) with antiperiodic t BCs."""
    Lt, Lx, Ly, Lz = dims
    V = Lt * Lx * Ly * Lz
    N = V * 12

    def idx(t, x, y, z):
        return (((t % Lt) * Lx + (x % Lx)) * Ly + (y % Ly)) * Lz + (z % Lz)

    D = np.zeros((N, N), dtype=complex)
    I12 = np.eye(12, dtype=complex)
    I4 = np.eye(4, dtype=complex)
    for t in range(Lt):
        for x in range(Lx):
            for y in range(Ly):
                for z in range(Lz):
                    s = idx(t, x, y, z)
                    D[12 * s:12 * (s + 1), 12 * s:12 * (s + 1)] += (mass + 4.0 * r) * I12
                    coords = [t, x, y, z]
                    for mu in range(4):
                        c_p = list(coords)
                        c_p[mu] += 1
                        bc_p = -1.0 if (mu == 0 and coords[0] == Lt - 1) else 1.0
                        sp = idx(*c_p)
                        U_mu = U[s, mu]
                        D[12 * s:12 * (s + 1), 12 * sp:12 * (sp + 1)] += \
                            -0.5 * bc_p * np.kron(r * I4 - g[mu], U_mu)

                        c_m = list(coords)
                        c_m[mu] -= 1
                        bc_m = -1.0 if (mu == 0 and coords[0] == 0) else 1.0
                        sm = idx(*c_m)
                        U_mu_m = U[sm, mu].conj().T
                        D[12 * s:12 * (s + 1), 12 * sm:12 * (sm + 1)] += \
                            -0.5 * bc_m * np.kron(r * I4 + g[mu], U_mu_m)
    return D


def site_slice(G, s1, s2):
    return G[12 * s1:12 * (s1 + 1), 12 * s2:12 * (s2 + 1)]


def compute_neutral_pi0_3pt(Gs, g, g5, x, y, z, mu, nu, P_dag_sign=-1.0):
    """Exact Wick contractions for < J_mu(z) J_nu(y) P^dag(x) >
    with P = (1/sqrt(2)) (ubar g5 u - dbar g5 d), P^dag = P_dag_sign * P.
    Returns (conn_I, conn_II, disc_l, disc_s, disc_c).
    """
    Gl, Gs_q, Gc = Gs["l"], Gs["s"], Gs["c"]
    gm = np.kron(g[mu], np.eye(3))
    gn = np.kron(g[nu], np.eye(3))
    g5c = np.kron(g5, np.eye(3))

    # Connected: - (sqrt(2)/6) * [ Tr(G(x,z) gm G(z,y) gn G(y,x) g5) + (z,mu <-> y,nu) ] * P_dag_sign
    pref_c = -P_dag_sign * (np.sqrt(2) / 6.0)
    c1 = pref_c * np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, y) @ gn @ site_slice(Gl, y, x) @ g5c)
    c2 = pref_c * np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, z) @ gm @ site_slice(Gl, z, x) @ g5c)

    # V-disconnected: + P_dag_sign * Tr[G_f(y,y) gn] Tr[G_l(x,z) gm G_l(z,x) g5] + (y,nu <-> z,mu)
    def vdisc_flavor(Gf, qf):
        pref = P_dag_sign * (1.0 / np.sqrt(2)) * qf  # (Q_u - Q_d) = 1
        d1 = np.trace(site_slice(Gf, y, y) @ gn) * np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, x) @ g5c)
        d2 = np.trace(site_slice(Gf, z, z) @ gm) * np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, x) @ g5c)
        return pref * (d1 + d2)

    dl = vdisc_flavor(Gl, 2 / 3 - 1 / 3)   # Q_u + Q_d = +1/3
    ds = vdisc_flavor(Gs_q, -1 / 3)        # Q_s = -1/3
    dc = vdisc_flavor(Gc, +2 / 3)          # Q_c = +2/3
    return c1, c2, dl, ds, dc


def charged_correlator(Gs, g, g5, x, y, z, mu, nu, plus, same_charge=False):
    """Independent SU(2) check in the physical basis, for equal u,d propagators.

    Form 48x48 operators in flavor x spin x color. Sum the two choices of
    isoscalar current position, using an off-diagonal pion and the opposite
    charge for the other current. The overall source factor is chosen to
    match P0_dag = -tau3*gamma5/sqrt(2) after replacing tau3/2 and tau3 by
    T_- and T_+ (or conversely), which have the same pair trace. All Wick
    weights are generated from the operators and the six field pairings.
    This does not simulate a twisted-mass action or fix charged-field phases
    in any particular lattice implementation.
    """
    sites = (z, y, x)
    spin = [np.kron(matrix, np.eye(3)) for matrix in (g[mu], g[nu], g5)]
    props = [Gs[f] for f in ("l", "l", "s", "c")]
    blocks = {(i, j): linalg.block_diag(*(site_slice(G, si, sj) for G in props))
              for i, si in enumerate(sites) for j, sj in enumerate(sites)}
    # S is the isoscalar projection of the electromagnetic charge.
    em = np.diag([2/3, -1/3, -1/3, 2/3])
    swap = np.eye(4)[[1, 0, 2, 3]]
    S = (em + swap @ em @ swap.T) / 2
    T = np.zeros((4, 4))
    T[0, 1] = 1
    pion = T if plus else T.T
    current = pion if same_charge else pion.T
    result = np.zeros(4, dtype=complex)  # connected, vector loops l,s,c
    for flavors in [(S, current), (current, S)]:
        vertices = [np.kron(F, gamma) for F, gamma in
                    zip((*flavors, -pion/np.sqrt(2)), spin)]
        edge = {(i, j): vertices[i] @ B for (i, j), B in blocks.items()}
        for perm in itertools.permutations(range(3)):
            # psi at site i contracts with psi_bar at site perm[i].
            sign = wick_sign_of_pairing([(2*i + 1, 2*j) for i, j in enumerate(perm)])
            fixed = [i for i, j in enumerate(perm) if i == j]
            if not fixed:
                # One cycle. Start from z for both orientations.
                j = perm[0]
                k = perm[j]
                result[0] += sign * np.trace(edge[0, j] @ edge[j, k] @ edge[k, 0])
            elif len(fixed) == 1 and fixed[0] != 2:
                # Two cycles. Keep each flavor of the isolated loop separate.
                i = fixed[0]
                other = 1 - i
                paired = np.trace(edge[other, 2] @ edge[2, other])
                diagonal = np.diag(edge[i, i]).reshape(4, 12).sum(axis=1)
                result[1:] += sign * paired * np.array([diagonal[:2].sum(), *diagonal[2:]])
            else:
                # The pion is alone. Its off-diagonal flavor trace must vanish.
                assert np.trace(edge[2, 2]) == 0
    return result


def check_charged_rotation(Gs, g, g5):
    """Two charged assignments at each of three site/index choices."""
    examples = [(0, 5, 11, 1, 2), (8, 16, 29, 3, 1), (1, 20, 9, 2, 0)]
    max_diff = 0.0
    max_relative = 0.0
    max_forbidden = 0.0
    min_signal = np.inf
    samples = []

    def pairs(values):
        return [[float(v.real), float(v.imag)] for v in values]

    for args in examples:
        c1, c2, dl, ds, dc = compute_neutral_pi0_3pt(Gs, g, g5, *args)
        neutral = np.array([c1 + c2, dl, ds, dc])
        min_signal = min(min_signal, float(np.min(np.abs(neutral))))
        assert np.all(np.abs(neutral) > 1e-16)
        sample = {"x_y_z_mu_nu": args, "neutral": pairs(neutral)}
        for plus in [True, False]:
            charged = charged_correlator(Gs, g, g5, *args, plus=plus)
            sample["pion_Tplus" if plus else "pion_Tminus"] = pairs(charged)
            difference = np.abs(charged - neutral)
            max_diff = max(max_diff, float(difference.max()))
            max_relative = max(max_relative, float(np.max(difference/np.abs(neutral))))
            np.testing.assert_allclose(charged, neutral, rtol=1e-10, atol=0.0)
            forbidden = charged_correlator(Gs, g, g5, *args, plus=plus, same_charge=True)
            max_forbidden = max(max_forbidden, float(np.max(np.abs(forbidden))))
            assert np.all(forbidden == 0)
        samples.append(sample)
    print(f"  {len(examples)} choices, both charges, four components: max absolute residual "
          f"{max_diff:.3e}, max relative residual {max_relative:.3e}, smallest signal {min_signal:.3e}")
    print("  Same-charge control: every component vanishes.")
    return {"site_index_choices_x_y_z_mu_nu": examples, "charges_per_choice": 2,
            "components": ["connected", "isolated light", "isolated strange", "isolated charm"],
            "components_re_im_by_sample": samples,
            "max_absolute_residual": max_diff, "max_relative_residual": max_relative,
            "min_abs_neutral_component": min_signal, "same_charge_control_max_abs": max_forbidden,
            "scope": "Equal u,d Wilson propagators, specified physical-basis operators only."}


def main():
    test_exact_grassmann_signs()

    print("\n=== 2. NUMERICAL SU(3) WILSON-FERMION VERIFICATION (2^3 x 4) ===")
    seed = 20261225
    rng = np.random.default_rng(seed)
    dims = (4, 2, 2, 2)
    V = int(np.prod(dims))
    U = np.zeros((V, 4, 3, 3), dtype=complex)
    for s in range(V):
        for mu in range(4):
            U[s, mu] = random_su3(rng)

    g, g5 = euclidean_gammas("hermitian")
    masses = {"l": 0.15, "s": 0.30, "c": 0.80}
    Ds = {f: build_wilson_dirac(dims, U, m, g) for f, m in masses.items()}
    Gs = {f: linalg.inv(D) for f, D in Ds.items()}

    # Verify exact gamma_5-Hermiticity: D^dag = g5 D g5 and G^dag = g5 G g5
    G5_full = np.kron(np.eye(V), np.kron(g5, np.eye(3)))
    max_hermiticity = 0.0
    for f in masses:
        err_D = np.max(np.abs(Ds[f].conj().T - G5_full @ Ds[f] @ G5_full))
        err_G = np.max(np.abs(Gs[f].conj().T - G5_full @ Gs[f] @ G5_full))
        max_hermiticity = max(max_hermiticity, err_D, err_G)
        assert err_D < 1e-12 and err_G < 1e-11, (f, err_D, err_G)
    print(f"  gamma_5-Hermiticity for l, s, c: max err {max_hermiticity:.3e}")

    # Verify split-even / one-end resolvent identity (Lin 2025 Suppl. A.6 vs BMW 2025 App. B.1)
    # D_l^-1 - D_s^-1 = (m_s - m_l) D_l^-1 D_s^-1 = (m_s - m_l) D_l^-1 g5 (D_s^-1)^dag g5
    dm = masses["s"] - masses["l"]
    lhs = Gs["l"] - Gs["s"]
    rhs_lin = dm * Gs["l"] @ G5_full @ Gs["s"].conj().T @ G5_full
    rhs_bmw = dm * Gs["s"] @ Gs["l"]
    err_lin = np.max(np.abs(lhs - rhs_lin))
    err_bmw = np.max(np.abs(lhs - rhs_bmw))
    print(f"  Resolvent identity (Lin A.6): max |LHS - RHS| = {err_lin:.3e}")
    print(f"  Resolvent identity (BMW B.1):  max |LHS - RHS| = {err_bmw:.3e}")
    assert err_lin < 1e-11 and err_bmw < 1e-11

    # Verify vector loop L_V^(l-s)(y) exact equality between direct, Lin A.6, and BMW B.1
    y, x, z = 5, 0, 11
    mu, nu = 1, 2
    g5c = np.kron(g5, np.eye(3))
    gn = np.kron(g[nu], np.eye(3))
    lv_direct = np.trace(gn @ (site_slice(Gs["l"], y, y) - site_slice(Gs["s"], y, y)))
    lv_lin = dm * sum(
        np.trace(gn @ site_slice(Gs["l"], y, w) @ g5c @ site_slice(Gs["s"], y, w).conj().T @ g5c)
        for w in range(V)
    )
    lv_bmw = dm * sum(
        np.trace(site_slice(Gs["l"], w, y) @ gn @ site_slice(Gs["s"], y, w))
        for w in range(V)
    )
    # Both are sums over a complete site basis, without stochastic sampling.
    print(f"  L_V^(l-s) direct={lv_direct:.10f}")
    print(f"  |direct - Lin A.6| = {abs(lv_direct - lv_lin):.3e}")
    print(f"  |direct - BMW B.1|  = {abs(lv_direct - lv_bmw):.3e}")
    assert abs(lv_direct - lv_lin) < 1e-11 and abs(lv_direct - lv_bmw) < 1e-11

    # Scope control. Artificially insert a projector on the time slice of y
    # between the propagators. This is a different matrix product. No claim
    # is made about the source support used in any published implementation.
    spatial_volume = int(np.prod(dims[1:]))
    time_y = y // spatial_volume
    lv_slices = [
        dm * sum(
            np.trace(gn @ site_slice(Gs["l"], y, w) @ site_slice(Gs["s"], w, y))
            for w in range(t * spatial_volume, (t + 1) * spatial_volume)
        )
        for t in range(dims[0])
    ]
    slice_error = abs(lv_slices[time_y] - lv_direct)
    assert abs(sum(lv_slices) - lv_direct) < 1e-11
    assert slice_error > 1e-6
    print(f"  Control with a single intermediate time slice: absolute change {slice_error:.3e}")

    # Compare to independently contracted charged operators.
    c1, c2, dl, ds, dc = compute_neutral_pi0_3pt(Gs, g, g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    conn_m = c1 + c2
    print("\n=== 3. PHYSICAL-BASIS CHARGED CORRELATORS IN EXACT ISOSPIN ===")
    charged_test = check_charged_rotation(Gs, g, g5)

    # Verify SU(3) cancellation when m_s = m_l
    Gs_su3 = {"l": Gs["l"], "s": Gs["l"], "c": Gs["l"]}
    _, _, dl3, ds3, dc3 = compute_neutral_pi0_3pt(Gs_su3, g, g5, x, y, z, mu, nu)
    print("\n=== 4. SU(3) FLAVOR CANCELLATION CHECK (m_s = m_l) ===")
    print(f"  |disc_l + disc_s| = {abs(dl3 + ds3):.3e} (expect 0)")
    assert abs(dl3 + ds3) < 1e-14

    # Test common rephasings of the fixed-site correlators.
    print("\n=== 5. COMMON PHASES IN THE FIXED-SITE CORRELATOR RATIO ===")
    r_base = (dl + ds + dc) / conn_m
    # (a) P^dag = +P instead of -P
    c1a, c2a, dla, dsa, dca = compute_neutral_pi0_3pt(Gs, g, g5, x, y, z, mu, nu, P_dag_sign=+1.0)
    r_a = (dla + dsa + dca) / (c1a + c2a)
    # (b) gamma_5 -> -gamma_5
    c1b, c2b, dlb, dsb, dcb = compute_neutral_pi0_3pt(Gs, g, -g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_b = (dlb + dsb + dcb) / (c1b + c2b)
    # (c) Multiply both current insertions by i, keeping the propagators fixed.
    ga, g5a = euclidean_gammas("antihermitian")
    c1c, c2c, dlc, dsc, dcc = compute_neutral_pi0_3pt(Gs, ga, g5a, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_c = (dlc + dsc + dcc) / (c1c + c2c)
    # (d) J_mu -> -J_mu
    c1d, c2d, dld, dsd, dcd = compute_neutral_pi0_3pt(Gs, [-gm for gm in g], g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_d = (dld + dsd + dcd) / (c1d + c2d)
    phase_errors = {}
    for lbl, r in [("P^dag=+P", r_a), ("g5->-g5", r_b), ("J_mu->iJ_mu", r_c), ("J_mu->-J_mu", r_d)]:
        print(f"  {lbl:14s}: |ratio - base| = {abs(r - r_base):.3e}  (sign ratio = {(r / r_base).real:+.1f})")
        phase_errors[lbl] = float(abs(r - r_base))
        assert abs(r - r_base) < 1e-12

    # 6. Check gamma5 Hermiticity and trace orderings.
    print("\n=== 6. AUDIT OF WRITTEN gamma_5-HERMITICITY EXPRESSIONS ===")
    gm = np.kron(g[mu], np.eye(3))
    g5c = np.kron(g5, np.eye(3))
    # Neutral connected trace: Tr[G_l(x,z) g_mu G_l(z,y) g_nu G_l(y,x) g_5]
    tr_mainz_c1 = np.trace(site_slice(Gs["l"], x, z) @ gm @ site_slice(Gs["l"], z, y) @ gn @ site_slice(Gs["l"], y, x) @ g5c)
    # Mainz 2016 Eqs. (27)-(28) sequential rewrite uses nu at z and mu at y:
    #   Tr[G(x,z) g_nu G(z,y) g_mu G(y,x) g_5] = Tr[g_nu g5 G^dag(y,z) g5 g_mu G(y,x) g5 G(x,z)]
    tr_m16_direct = np.trace(site_slice(Gs["l"], x, z) @ gn @ site_slice(Gs["l"], z, y) @ gm @ site_slice(Gs["l"], y, x) @ g5c)
    tr_m16_c1 = np.trace(gn @ g5c @ site_slice(Gs["l"], y, z).conj().T @ g5c @ gm @ site_slice(Gs["l"], y, x) @ g5c @ site_slice(Gs["l"], x, z))
    print(f"  Mainz 2016 Eqs.(27)-(28) vs direct (nu@z,mu@y): diff = {abs(tr_m16_c1 - tr_m16_direct):.3e}")
    assert abs(tr_m16_c1 - tr_m16_direct) < 1e-11
    # Reverse orientation by gamma5 Hermiticity:
    tr_mainz_c2 = np.trace(site_slice(Gs["l"], x, y) @ gn @ site_slice(Gs["l"], y, z) @ gm @ site_slice(Gs["l"], z, x) @ g5c)
    # For Hermitian Euclidean gamma matrices c2 == c1* here.
    print(f"  Single-config |c2 - c1*| = {abs(tr_mainz_c2 - np.conj(tr_mainz_c1)):.3e}, |c2 - c1| = {abs(tr_mainz_c2 - tr_mainz_c1):.3e}")
    # Trace identity: [Tr(G(x,z) gm G(z,y) gn G(y,x) g5)]^* = Tr(g5 G^dag(y,x) gn G^dag(z,y) gm G^dag(x,z))
    # = Tr(g5 g5 G(x,y) g5 gn g5 G(y,z) g5 gm g5 G(z,x) g5) = (+1)(-1)(-1) Tr(G(x,y) gn G(y,z) gm G(z,x) g5) = +c2!!
    assert abs(tr_mainz_c2 - np.conj(tr_mainz_c1)) < 1e-11
    print("  Reversed orientations give c1 + c2 = 2 Re[c1].")

    # Check V-disc reality: Tr[G(y,y) gn]^* = Tr[gn g5 G(y,y) g5] = -Tr[G(y,y) gn] (PURELY IMAGINARY!)
    # and Tr[G(x,z) gm G(z,x) g5]^* = Tr[g5 g5 G(x,z) g5 gm g5 G(z,x) g5] = -Tr[G(x,z) gm G(z,x) g5] (PURELY IMAGINARY!)
    tr_v = np.trace(site_slice(Gs["l"], y, y) @ gn)
    tr_vp = np.trace(site_slice(Gs["l"], x, z) @ gm @ site_slice(Gs["l"], z, x) @ g5c)
    print(f"  V-loop real part = {tr_v.real:.3e}, PV-loop real part = {tr_vp.real:.3e}")
    print(f"  Product (i*a)*(i*b) = -ab: imaginary part = {(tr_v * tr_vp).imag:.3e}")
    assert abs(tr_v.real) < 1e-12 and abs(tr_vp.real) < 1e-12 and abs((tr_v * tr_vp).imag) < 1e-12

    # Distinguish anticommuting through the vector vertex from crossing G^dagger.
    # The latter is not justified by the gamma-matrix anticommutator.
    Y = site_slice(Gs["l"], y, x)
    Z = site_slice(Gs["l"], z, x)
    V = site_slice(Gs["l"], z, y)
    pv = np.trace(gn @ Y @ g5c @ site_slice(Gs["l"], x, y))
    pv_right = np.trace(gn @ Y @ Y.conj().T @ g5c)
    pv_cross_vertex = np.trace(gn @ g5c @ Y @ Y.conj().T)
    pv_cross_prop = np.trace(gn @ Y @ g5c @ Y.conj().T)
    c_right = np.trace(gm @ V @ gn @ Y @ Z.conj().T @ g5c)
    c_cross_vertex = np.trace(gm @ g5c @ V @ gn @ Y @ Z.conj().T)
    c_cross_prop = np.trace(gm @ V @ gn @ Y @ g5c @ Z.conj().T)
    trace_test = {}
    for label, direct, right, vertex, prop in [
            ("PV", pv, pv_right, pv_cross_vertex, pv_cross_prop),
            ("connected_orientation", tr_mainz_c1, c_right, c_cross_vertex, c_cross_prop)]:
        assert abs(direct) > 1e-16
        assert abs(right/direct - 1) < 1e-10 and abs(vertex/direct + 1) < 1e-10
        assert min(abs(prop/direct - 1), abs(prop/direct + 1)) > 1e-3
        print(f"  {label}: gamma5-Hermiticity residual={abs(right-direct):.3e}, "
              f"crossing vertex ratio={vertex/direct:.5g}, crossing propagator ratio={prop/direct:.5g}")
        trace_test[label] = {"direct_re_im": [float(direct.real), float(direct.imag)],
                             "gamma5_hermiticity_residual": float(abs(right-direct)),
                             "cross_vertex_ratio_re_im": [float((vertex/direct).real), float((vertex/direct).imag)],
                             "cross_propagator_ratio_re_im": [float((prop/direct).real), float((prop/direct).imag)]}
    results = {"seed": seed, "dimensions_txyz": dims, "bare_Wilson_masses": masses,
               "positions_indices_x_y_z_mu_nu": [x, y, z, mu, nu],
               "gamma5_hermiticity_max_abs": float(max_hermiticity),
               "resolvent_max_abs": {"one_end": float(err_lin), "reverse_order": float(err_bmw)},
               "vector_loop_re_im": [float(lv_direct.real), float(lv_direct.imag)],
               "loop_residuals": [float(abs(lv_direct-lv_lin)), float(abs(lv_direct-lv_bmw))],
               "intermediate_time_control": {
                   "t_y": time_y, "terms_re_im": [[float(z.real), float(z.imag)] for z in lv_slices],
                   "abs_change_same_time_only": float(slice_error),
                   "scope": "Artificial restriction of the intermediate sum in this Wilson test only."},
               "charged_SU2_check": charged_test, "light_strange_degenerate_residual": float(abs(dl3+ds3)),
               "correlator_ratio_absolute_changes": phase_errors,
               "sequential_trace_residual": float(abs(tr_m16_c1 - tr_m16_direct)),
               "reversed_orientation_residual": float(abs(tr_mainz_c2 - np.conj(tr_mainz_c1))),
               "PV_times_V_imaginary_part": float((tr_v*tr_vp).imag),
               "trace_ordering_examples": trace_test}
    output = Path(__file__).resolve().parents[1] / "data" / "wick_checks.json"
    output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print("\nListed Wick and convention checks passed. Saved data/wick_checks.json.")


if __name__ == "__main__":
    main()
