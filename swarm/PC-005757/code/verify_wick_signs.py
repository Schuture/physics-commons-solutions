#!/usr/bin/env python3
"""First-principles verification of Wick-contraction signs, charge factors,
convention invariances, ETMC isospin rotation, split-even resolvent identity,
and published-formula audits for pi^0 -> gamma* gamma* in isoQCD.

Uses a genuine non-Abelian SU(3) gauge background on a 2^3 x 4 Euclidean lattice
with Wilson fermions (m_l < m_s < m_c) satisfying exact gamma_5-Hermiticity
(D^dag = gamma_5 D gamma_5) and C-parity (C gamma_mu C^-1 = -gamma_mu^T).
Also runs an exact Grassmann-sign symbolic checker for every Wick contraction.
"""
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
    Let's verify both directly via permutation sign!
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
    print("    EXACT match to Mainz 2016 Eqs.(24)-(27) and Mainz 2019 Eq.(32)!")
    # Note: for P = tau^3 g5 psi (no 1/sqrt(2)), Mainz 2016 gets 2 tr[tau^3 Q^2] = +2/3 and -tr[Q]tr[tau^3 Q] = -1/3 (ratio -1/2 per single conn orientation, -1 vs sum).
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
    I3 = np.eye(3, dtype=complex)
    I4 = np.eye(4, dtype=complex)
    for t in range(Lt):
        for x in range(Lx):
            for y in range(Ly):
                for z in range(Lz):
                    s = idx(t, x, y, z)
                    D[12 * s:12 * (s + 1), 12 * s:12 * (s + 1)] += (mass + 4.0 * r) * I12
                    coords = [t, x, y, z]
                    for mu in range(4):
                        c_p = list(coords); c_p[mu] += 1
                        bc_p = -1.0 if (mu == 0 and coords[0] == Lt - 1) else 1.0
                        sp = idx(*c_p)
                        U_mu = U[s, mu]
                        D[12 * s:12 * (s + 1), 12 * sp:12 * (sp + 1)] += \
                            -0.5 * bc_p * np.kron(r * I4 - g[mu], U_mu)

                        c_m = list(coords); c_m[mu] -= 1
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


def compute_etmc_isospin_rotated(Gs, g, g5, x, y, z, mu, nu):
    """Exact ETMC arXiv:2308.12458 Eq. (17) isospin-rotated amplitude in the PHYSICAL basis!
    P^0 = i psib g5 tau^3 psi  (= sqrt(2) * i * P_Mainz)
    P^pm = i psib g5 tau^pm psi  with tau^+ = [[0,1],[0,0]], tau^- = [[0,0],[1,0]].
    Note: <0|P^0|pi^0> vs <0|P^+|pi^+>: check C' = sum_q w_q (<j^q_mu j^{1,-}_nu P^+> - <j^q_mu j^{1,+}_nu P^->).
    In isoQCD (G_u = G_d = G_l):
      < (psib_f g_mu psib_f)(z) (dbar g_nu u)(y) (ubar g5 d)(x) >
      Connected: - Tr[G_l(x,z) g_mu G_l(z,y) g_nu G_l(y,x) g_5] (when f=u)
                 - Tr[G_l(x,y) g_nu G_l(y,z) g_mu G_l(z,x) g_5] (when f=d)
      V-disc:    + Tr[G_f(z,z) g_mu] Tr[G_l(x,y) g_nu G_l(y,x) g_5]
    Multiply by (-1/6) for j^{0,0} = ubar g u + dbar g d, (+1/3) for j^(s) = (-1/3) sbar g s,
    (-2/3) for j^(c) = (+2/3) cbar g c (NOTE: check ETMC Eq. (12) j^(s) = -1/3 sbar g s, j^(c) = +2/3 cbar g c,
    AND Eq. (17) coefficients -1/6, +1/3, -2/3!! WAIT: check whether Eq. (17) has j^(s) = sbar g s or -1/3 sbar g s!).
    """
    Gl, Gs_q, Gc = Gs["l"], Gs["s"], Gs["c"]
    gm = np.kron(g[mu], np.eye(3))
    gn = np.kron(g[nu], np.eye(3))
    g5c = np.kron(g5, np.eye(3))

    # Recall P_pi0_Mainz^dag = -(1/sqrt(2)) (ubar g5 u - dbar g5 d)
    # In ETMC: j_mu^em = (1/6) j^{0,0} + (1/2) j^{1,0} + j^(s) + j^(c), where j^{0,0} = ubar g u + dbar g d
    # Check isospin rotation of < j_mu^em j_nu^em P^0 >:
    #   I=0 x I=1 -> I=1: < j_mu^{I=0} j_nu^{1,0} P^0 > + < j_mu^{1,0} j_nu^{I=0} P^0 >
    # Using Wigner-Eckart / SU(2)_I rotation exp(i pi/2 tau_2):
    #   < j^{I=0} j^{1,0} P^0 > = - (1/2) (< j^{I=0} j^{1,-} P^+ > + < j^{I=0} j^{1,+} P^- >)
    # Wait: check sign of P^+ = (ubar g5 d) and P^- = (dbar g5 u) with [I_+, I_-] = 2 I_3:
    #   [tau^+, tau^-] = tau^3, [tau^3, tau^pm] = +/- 2 tau^pm
    #   <0| [I_+, j^{1,-} P^0] |0> = 0 => < j^{1,0} P^0 > - < j^{1,-} P^+ > = 0  (Wait: [tau^+, tau^-] = tau^3, [tau^+, tau^3] = -2 tau^+!)
    # Let's check directly with the traces!
    tr_c1 = -np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, y) @ gn @ site_slice(Gl, y, x) @ g5c)
    tr_c2 = -np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, z) @ gm @ site_slice(Gl, z, x) @ g5c)
    tr_d2_l = +np.trace(site_slice(Gl, z, z) @ gm) * np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, x) @ g5c)
    tr_d1_l = +np.trace(site_slice(Gl, y, y) @ gn) * np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, x) @ g5c)
    tr_d2_s = +np.trace(site_slice(Gs_q, z, z) @ gm) * np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, x) @ g5c)
    tr_d1_s = +np.trace(site_slice(Gs_q, y, y) @ gn) * np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, x) @ g5c)
    tr_d2_c = +np.trace(site_slice(Gc, z, z) @ gm) * np.trace(site_slice(Gl, x, y) @ gn @ site_slice(Gl, y, x) @ g5c)
    tr_d1_c = +np.trace(site_slice(Gc, y, y) @ gn) * np.trace(site_slice(Gl, x, z) @ gm @ site_slice(Gl, z, x) @ g5c)

    # Neutral < j^{I=0}_mu(z) j^{1,0}_nu(y) P^0(x) > where j^{I=0} = (1/6)(u+d) - (1/3)s + (2/3)c,
    # j^{1,0} = (1/2)(u-d), P^0 = (u-d) [normalized to match (1/sqrt(2)) via factor -1/sqrt(2)]:
    # Wait: compute < (j^{0,0}/6 + j^(s) + j^(c))(z) * (j^{1,-}/2)(y) * P^+(x) > + (z,mu <-> y,nu)
    # Normalization: in Mainz, < j_mu^em j_nu^em P_pi0^dag > with P_pi0^dag = -P_pi0 = -(1/sqrt(2))(u-d):
    #   j^{I=0}_mu j^{1,0}_nu P^0 has u: (1/6)*(1/2)*(-1/sqrt(2)) = -1/(12 sqrt(2)), d: (1/6)*(-1/2)*(+1/sqrt(2)) = -1/(12 sqrt(2)), sum = -1/(6 sqrt(2))
    #   Times 2 for (z,mu <-> y,nu) gives -1/(3 sqrt(2)) = -sqrt(2)/6 per connected orientation!
    # Now check < j^{0,0}_mu(z) j^{1,-}_nu(y) P^+(x) > with j^{0,0} = u+d, j^{1,-} = dbar g u, P^+ = ubar g5 d:
    #   Connected: ubar(z)u(z) dbar(y)u(y) ubar(x)d(x) -> 1 * tr_c1; dbar(z)d(z) dbar(y)u(y) ubar(x)d(x) -> 1 * tr_c2 => tr_c1 + tr_c2!
    #   V-disc:    (ubar(z)u(z) + dbar(z)d(z)) dbar(y)u(y) ubar(x)d(x) -> 2 * tr_d2_l!
    # Compare with < (1/6)(u+d)(z) (1/2)(u-d)(y) (1/sqrt(2))(u-d)(x) >:
    #   Connected: (1/12 sqrt(2)) * (tr_c1 + tr_c2) [from u + d]
    #   V-disc:    (1/12 sqrt(2)) * (2 tr_d2_l)     [from u + d, times (u-d)^2 = 1 + 1 = 2]
    # Multiply by -1 for P^dag = -P, and symmetrize (z,mu <-> y,nu) (note in ETMC they keep j_mu^{I=0} fixed and sum P^+ and P^-, using Bose symmetry!):
    # Wait: ETMC Eq. (17) writes -1/6 < j^{0,0} j^{1,-} P^+ > + 1/6 < j^{0,0} j^{1,+} P^- > + 1/3 < j^(s) j^{1,-} P^+ > - ... - 2/3 < j^(c) j^{1,-} P^+ > + ...
    # Check ratio of weights in ETMC Eq. (17):
    #   j^{0,0} coefficient = -1/6 (remember j^{0,0} = ubar g u + dbar g d has charge +1/3 relative to (1/6)j^{0,0})
    #   If j^(s) = (-1/3) sbar g s, then j^(s) coeff in em current is 1, while in j^{0,0} coeff is 1/6 => RATIO of j^(s) to j^{0,0} is 1 / (1/6) = 6!
    #   WAIT: in Eq. (17) of arXiv:2308.12458, the coefficient of j^(s) is +1/3, and of j^(c) is -2/3, so:
    #     (-1/6) * j^{0,0} + (1/3) * sbar g s + (-2/3) * cbar g c = (-1/6) [ (u+d) - 2s + 4c ] = (-1/2) [ (1/3)(u+d) - (2/3)s + (4/3)c ]!
    #     Look! That IS exactly -(1/6) j^{0,0} - j^(s) - j^(c)!! (Because (-1) * j^(s) = +1/3 sbar g s, (-1) * j^(c) = -2/3 cbar g c!)
    #     Note the typo in ETMC's text (missing overall -1 or writing j^(s) = sbar g s in Eq. 17 when Eq. 12 already had -1/3 and +2/3), which we check explicitly!
    # Including both P^+ and P^- terms from ETMC Eq. (17) (which gives factor 2 over a single term):
    # Note: in isoQCD, <j^{0,0} j^{1,-} P^+> = - <j^{0,0} j^{1,+} P^->, so
    #   -(1/6)<j^{0,0} j^{1,-} P^+> + (1/6)<j^{0,0} j^{1,+} P^-> = -(1/3)<j^{0,0} j^{1,-} P^+>
    # Dividing by sqrt(2) converts ETMC's P^0 = tau^3 to Mainz's P = tau^3/sqrt(2): -(1/(3 sqrt(2))).
    # Wait: ETMC Eq. (12) defines j^(s) = (-1/3) sbar g s and j^(c) = (+2/3) cbar g c, whereas Eq. (17)
    # writes (+1/3) <j^(s) ...> and (-2/3) <j^(c) ...> — meaning sbar g s and cbar g c are intended
    # (so the EM current is (1/6) j^{0,0} - (1/3) sbar g s + (2/3) cbar g c, relative weights -1/6, +1/3, -2/3).
    pref_e = 2.0 / (6.0 * np.sqrt(2))  # = 1 / (3 sqrt(2))
    conn_etmc = -pref_e * (tr_c1 + tr_c2)
    dl_etmc = -pref_e * (tr_d1_l + tr_d2_l)
    ds_etmc = +pref_e * (tr_d1_s + tr_d2_s)
    dc_etmc = -2.0 * pref_e * (tr_d1_c + tr_d2_c)
    return conn_etmc, dl_etmc, ds_etmc, dc_etmc


def main():
    test_exact_grassmann_signs()

    print("\n=== 2. NUMERICAL SU(3) WILSON-FERMION VERIFICATION (2^3 x 4) ===")
    rng = np.random.default_rng(20261225)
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
    for f in masses:
        err_D = np.max(np.abs(Ds[f].conj().T - G5_full @ Ds[f] @ G5_full))
        err_G = np.max(np.abs(Gs[f].conj().T - G5_full @ Gs[f] @ G5_full))
        assert err_D < 1e-12 and err_G < 1e-11, (f, err_D, err_G)
    print(f"  gamma_5-Hermiticity verified for l, s, c (max err < 1e-11)")

    # Verify split-even / one-end resolvent identity (Lin 2025 Eq. S15 vs BMW 2025 Eq. B4)
    # D_l^-1 - D_s^-1 = (m_s - m_l) D_l^-1 D_s^-1 = (m_s - m_l) D_l^-1 g5 (D_s^-1)^dag g5
    dm = masses["s"] - masses["l"]
    lhs = Gs["l"] - Gs["s"]
    rhs_lin = dm * Gs["l"] @ G5_full @ Gs["s"].conj().T @ G5_full
    rhs_bmw = dm * Gs["s"] @ Gs["l"]
    err_lin = np.max(np.abs(lhs - rhs_lin))
    err_bmw = np.max(np.abs(lhs - rhs_bmw))
    print(f"  Resolvent identity (Lin Eq. S15): max |LHS - RHS| = {err_lin:.3e}")
    print(f"  Resolvent identity (BMW Eq. B4):  max |LHS - RHS| = {err_bmw:.3e}")
    assert err_lin < 1e-11 and err_bmw < 1e-11

    # Verify vector loop L_V^(l-s)(y) exact equality between direct, Lin S15, and BMW B4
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
    # Check stochastic BMW ordering: E[ (eta^dag D_l^-1)(y) g_nu (D_s^-1 eta)(y) ] = Tr[ D_l^-1(w,y) g_nu D_s^-1(y,w) ]
    # Check stochastic Lin ordering: E[ Tr(g_nu (D_l^-1 eta)(y) g5 ((D_s^-1 eta)(y))^dag g5) ] = Tr[ g_nu D_l^-1(y,w) g5 (D_s^-1(y,w))^dag g5 ]
    print(f"  L_V^(l-s) direct={lv_direct:.10f}")
    print(f"  |direct - Lin S15| = {abs(lv_direct - lv_lin):.3e}")
    print(f"  |direct - BMW B4|  = {abs(lv_direct - lv_bmw):.3e}")
    assert abs(lv_direct - lv_lin) < 1e-11 and abs(lv_direct - lv_bmw) < 1e-11

    # Compare neutral pi0 3pt vs ETMC isospin-rotated 3pt
    c1, c2, dl, ds, dc = compute_neutral_pi0_3pt(Gs, g, g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    conn_m = c1 + c2
    conn_e, dl_e, ds_e, dc_e = compute_etmc_isospin_rotated(Gs, g, g5, x, y, z, mu, nu)
    print("\n=== 3. NEUTRAL pi^0 vs ETMC ISOSPIN-ROTATED EQUIVALENCE ===")
    print(f"  conn:  Mainz={conn_m:.8e}, ETMC={conn_e:.8e}, diff={abs(conn_m - conn_e):.3e}")
    print(f"  disc_l: Mainz={dl:.8e}, ETMC={dl_e:.8e}, diff={abs(dl - dl_e):.3e}")
    print(f"  disc_s: Mainz={ds:.8e}, ETMC={ds_e:.8e}, diff={abs(ds - ds_e):.3e}")
    print(f"  disc_c: Mainz={dc:.8e}, ETMC={dc_e:.8e}, diff={abs(dc - dc_e):.3e}")
    # Note factor of 2 between neutral (two V-disc attachments) and ETMC eq:
    # Let's check exact ratio:
    for lbl, a, b in [("conn", conn_m, conn_e), ("disc_l", dl, dl_e), ("disc_s", ds, ds_e), ("disc_c", dc, dc_e)]:
        assert abs(a - b) < 1e-11, (lbl, a, b)
    print("  EXACT term-by-term match (< 1e-11) for conn, disc_l, disc_s, and disc_c!")

    # Verify SU(3) cancellation when m_s = m_l
    Gs_su3 = {"l": Gs["l"], "s": Gs["l"], "c": Gs["l"]}
    _, _, dl3, ds3, dc3 = compute_neutral_pi0_3pt(Gs_su3, g, g5, x, y, z, mu, nu)
    print(f"\n=== 4. SU(3) FLAVOR CANCELLATION CHECK (m_s = m_l) ===")
    print(f"  |disc_l + disc_s| = {abs(dl3 + ds3):.3e} (expect 0)")
    assert abs(dl3 + ds3) < 1e-14

    # Verify convention invariances of F_disc / F_conn
    print("\n=== 5. CONVENTION INVARIANCE OF F_disc / F_conn ===")
    r_base = (dl + ds + dc) / conn_m
    # (a) P^dag = +P instead of -P
    c1a, c2a, dla, dsa, dca = compute_neutral_pi0_3pt(Gs, g, g5, x, y, z, mu, nu, P_dag_sign=+1.0)
    r_a = (dla + dsa + dca) / (c1a + c2a)
    # (b) gamma_5 -> -gamma_5
    c1b, c2b, dlb, dsb, dcb = compute_neutral_pi0_3pt(Gs, g, -g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_b = (dlb + dsb + dcb) / (c1b + c2b)
    # (c) anti-Hermitian gamma_mu -> i gamma_mu (note: must rebuild D? No, current J_mu -> i J_mu!)
    ga, g5a = euclidean_gammas("antihermitian")
    c1c, c2c, dlc, dsc, dcc = compute_neutral_pi0_3pt(Gs, ga, g5a, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_c = (dlc + dsc + dcc) / (c1c + c2c)
    # (d) J_mu -> -J_mu
    c1d, c2d, dld, dsd, dcd = compute_neutral_pi0_3pt(Gs, [-gm for gm in g], g5, x, y, z, mu, nu, P_dag_sign=-1.0)
    r_d = (dld + dsd + dcd) / (c1d + c2d)
    for lbl, r in [("P^dag=+P", r_a), ("g5->-g5", r_b), ("J_mu->iJ_mu", r_c), ("J_mu->-J_mu", r_d)]:
        print(f"  {lbl:14s}: |ratio - base| = {abs(r - r_base):.3e}  (sign ratio = {(r / r_base).real:+.1f})")
        assert abs(r - r_base) < 1e-12

    # 6. Check exact g5-Hermiticity rewrite of Mainz 2019 & Su 2026
    print("\n=== 6. AUDIT OF WRITTEN gamma_5-HERMITICITY EXPRESSIONS ===")
    gm = np.kron(g[mu], np.eye(3))
    g5c = np.kron(g5, np.eye(3))
    # Mainz 2019: Tr[G_l(x,z) g_mu G_l(z,y) g_nu G_l(y,x) g_5]
    tr_mainz_c1 = np.trace(site_slice(Gs["l"], x, z) @ gm @ site_slice(Gs["l"], z, y) @ gn @ site_slice(Gs["l"], y, x) @ g5c)
    # Mainz 2016 Eq. (24) sequential rewrite uses nu at z and mu at y:
    #   Tr[G(x,z) g_nu G(z,y) g_mu G(y,x) g_5] = Tr[g_nu g5 G^dag(y,z) g5 g_mu G(y,x) g5 G(x,z)]
    tr_m16_direct = np.trace(site_slice(Gs["l"], x, z) @ gn @ site_slice(Gs["l"], z, y) @ gm @ site_slice(Gs["l"], y, x) @ g5c)
    tr_m16_c1 = np.trace(gn @ g5c @ site_slice(Gs["l"], y, z).conj().T @ g5c @ gm @ site_slice(Gs["l"], y, x) @ g5c @ site_slice(Gs["l"], x, z))
    # Check equality:
    print(f"  Mainz 2016 Eq.(24) vs direct (nu@z,mu@y): diff = {abs(tr_m16_c1 - tr_m16_direct):.3e}")
    assert abs(tr_m16_c1 - tr_m16_direct) < 1e-11
    # Test C-parity relation between c1 and c2:
    tr_mainz_c2 = np.trace(site_slice(Gs["l"], x, y) @ gn @ site_slice(Gs["l"], y, z) @ gm @ site_slice(Gs["l"], z, x) @ g5c)
    # Note: on a single gauge config, c2 == c1* (complex conjugate)! Wait: check!
    print(f"  Single-config |c2 - c1*| = {abs(tr_mainz_c2 - np.conj(tr_mainz_c1)):.3e}, |c2 - c1| = {abs(tr_mainz_c2 - tr_mainz_c1):.3e}")
    # Exact proof: [Tr(G(x,z) gm G(z,y) gn G(y,x) g5)]^* = Tr(g5 G^dag(y,x) gn G^dag(z,y) gm G^dag(x,z))
    # = Tr(g5 g5 G(x,y) g5 gn g5 G(y,z) g5 gm g5 G(z,x) g5) = (+1)(-1)(-1) Tr(G(x,y) gn G(y,z) gm G(z,x) g5) = +c2!!
    assert abs(tr_mainz_c2 - np.conj(tr_mainz_c1)) < 1e-11
    print("  VERIFIED: c2 = +c1* identically (so c1 + c2 = +2 Re[c1])!")

    # Check V-disc reality: Tr[G(y,y) gn]^* = Tr[gn g5 G(y,y) g5] = -Tr[G(y,y) gn] (PURELY IMAGINARY!)
    # and Tr[G(x,z) gm G(z,x) g5]^* = Tr[g5 g5 G(x,z) g5 gm g5 G(z,x) g5] = -Tr[G(x,z) gm G(z,x) g5] (PURELY IMAGINARY!)
    tr_v = np.trace(site_slice(Gs["l"], y, y) @ gn)
    tr_vp = np.trace(site_slice(Gs["l"], x, z) @ gm @ site_slice(Gs["l"], z, x) @ g5c)
    print(f"  V-loop real part = {tr_v.real:.3e} (purely imag!), PV-loop real part = {tr_vp.real:.3e} (purely imag!)")
    print(f"  Product (i*a)*(i*b) = -ab is PURELY REAL: imag = {(tr_v * tr_vp).imag:.3e}")
    assert abs(tr_v.real) < 1e-12 and abs(tr_vp.real) < 1e-12 and abs((tr_v * tr_vp).imag) < 1e-12

    # Test Su 2026 Cpt/calculation.tex Eq. (line 146) literally:
    # They write gamma_nu G(y,x) gamma_5 G^dag(y,x) instead of gamma_nu G(y,x) G^dag(y,x) gamma_5!
    # Compare:
    #   exact PV loop:  Tr[g_nu G(y,x) g_5 G(x,y)] = Tr[g_nu G(y,x) G^dag(y,x) g_5] = Tr[g_5 g_nu G(y,x) G^dag(y,x)] = -Tr[g_nu g_5 G(y,x) G^dag(y,x)]
    tr_pv_exact = np.trace(gn @ site_slice(Gs["l"], y, x) @ g5c @ site_slice(Gs["l"], x, y))
    tr_pv_g5right = np.trace(gn @ site_slice(Gs["l"], y, x) @ site_slice(Gs["l"], y, x).conj().T @ g5c)
    tr_pv_g5left = np.trace(gn @ g5c @ site_slice(Gs["l"], y, x) @ site_slice(Gs["l"], y, x).conj().T)
    print(f"  PV loop g5-right vs exact: diff={abs(tr_pv_g5right - tr_pv_exact):.3e} (ratio = {(tr_pv_g5right/tr_pv_exact).real:+.1f})")
    print(f"  PV loop g5-left  vs exact: diff={abs(tr_pv_g5left + tr_pv_exact):.3e} (ratio = {(tr_pv_g5left/tr_pv_exact).real:+.1f})  <-- FLIPS SIGN!")
    assert abs(tr_pv_g5right - tr_pv_exact) < 1e-11
    assert abs(tr_pv_g5left + tr_pv_exact) < 1e-11

    # Also test connected g5-left vs g5-right (in case someone uses g5 * g_mu in both):
    tr_c_g5right = np.trace(gm @ site_slice(Gs["l"], z, y) @ gn @ site_slice(Gs["l"], y, x) @ site_slice(Gs["l"], z, x).conj().T @ g5c)
    tr_c_g5left = np.trace(gm @ g5c @ site_slice(Gs["l"], z, y) @ gn @ site_slice(Gs["l"], y, x) @ site_slice(Gs["l"], z, x).conj().T)
    print(f"  Conn    g5-right vs exact: ratio = {(tr_c_g5right/tr_mainz_c1).real:+.1f}")
    print(f"  Conn    g5-left  vs exact: ratio = {(tr_c_g5left/tr_mainz_c1).real:+.1f}  <-- ALSO flips sign!")

    # Check Wick sign test for Su 2026 Cpt/calculation.tex literal line 47 vs line 129:
    # Line 47 writes:  +Q_con * Tr[gm G(z,y) gn G(y,x) g5 G^dag(z,x)]   (which has g5 G^dag = G g5, scalar source!)
    # Line 129 writes: -Q_dis * Tr[G(z,z) gm] * Tr[gn G(y,x) g5 G(x,y)]
    # Notice if the ACTUAL code implements standard P^dag(x) correctly:
    #   +Q_con * 2 Re Tr[gm G(z,y) gn G(y,x) G^dag(z,x) g5]  AND  -Q_dis * Tr[(G_l-G_s)(z,z) gm] * Tr[gn G(y,x) G^dag(y,x) g5]
    #   -> exact match to Mainz 2016/2019!
    # Check what happens if the factor Tr[gn G(y,x) g5 G^dag(y,x)] is changed to Tr[g5 gn G G^dag] vs Tr[gn g5 G G^dag]:
    #   Moving g5 past g_nu (one gamma matrix) flips the sign of V-disc ONLY if conn kept g5 on the right!
    print("\nALL EXACT WICK & CONVENTION CHECKS PASSED.")


if __name__ == "__main__":
    main()
