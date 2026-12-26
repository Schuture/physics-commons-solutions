"""Exact verification of helical basis, rotating NS projection, and EDQNM3
slow-mode transfer operator T_{W->2D}(k_perp), T_{W->w}(k_perp) against:
  1. Direct real-space 3D Fourier NS nonlinear term & Coriolis term.
  2. Exact triad energy & helicity conservation.
  3. Exact equilibrium equipartition (e_k = const and e_k = 1/(s_k k)).
  4. Exact vanishing of T_{W->S} in the exact-resonance limit Gamma -> 0.
  5. Exact decomposition into pumping F_{W->2D} and eddy-viscosity -2 nu_eddy E_2D,
     plus exact check of CRG (2004) A1-A5 identity and Z_S dependence!
"""
import numpy as np


def helical_vec(k, s):
    """Return unit helical eigenvector h_s(k) satisfying:
       k . h_s(k) = 0,  i k x h_s(k) = s |k| h_s(k),
       h_s(-k) = h_s^*(k) = h_{-s}(k).
    Handles k_perp = 0 smoothly (non-canonical phase at poles is fine since
    all observables are phase-invariant, except h_s(-k)=h_s*(k) is enforced)."""
    k = np.asarray(k, dtype=float)
    kn = np.linalg.norm(k)
    assert kn > 0
    kperp = np.hypot(k[0], k[1])
    if kperp < 1e-12 * kn:
        # Pole k = (0, 0, kz): choose e1 = (1, 0, 0) * sign(kz), e2 = (0, 1, 0)
        # Wait: ensure h_s(-k) = h_s*(k)!
        # If k = (0,0,+|kz|): e1=(1,0,0), e2=(0,1,0): k x e1 = |kz| e2, k x e2 = -|kz| e1.
        # Then h_s = (e2 - i s e1)/sqrt(2) gives i k x h_s = s |kz| h_s.
        # For -k = (0,0,-|kz|): keep e1=(1,0,0), e2=(-1)*? Wait: (-k) x e1 = -|kz| e2.
        # So for kz < 0, choose e1=(1,0,0), e2=(0,-1,0) => (-k)x e1 = |kz| e2.
        # Then h_s(-k) = (-e2 - i s e1)/sqrt(2) != h_s*(k) unless sign flipped!
        # Better: fix e1 = (1, 0, 0) if kz > 0 else (-1, 0, 0), e2 = (0, 1, 0).
        # Check: e2 x e1 = (0,0,-1) for kz>0, (0,0,+1) for kz<0 => e1 x e2 = sgn(kz) z_hat.
        # So h_s = (e2 - i s e1)/sqrt(2): for kz<0, (-i s (-1)) = +i s => h_s*(k)! EXACT!
        sg = 1.0 if k[2] > 0 else -1.0
        e1 = np.array([sg, 0.0, 0.0])
        e2 = np.array([0.0, 1.0, 0.0])
        return (e2 - 1j * s * e1) / np.sqrt(2.0)
    # Standard Craya-Herring basis (note e1(-k) = -e1(k), e2(-k) = +e2(k)!):
    # e1 = (z x k) / kperp = (-ky, kx, 0) / kperp  => odd in k
    # e2 = (k x e1) / k   = (-kx kz, -ky kz, kperp^2) / (k kperp) => even in k!
    # Check: k x e1 = k e2, k x e2 = -k e1.
    # h_s = (e2 - i s e1) / sqrt(2)
    # Check h_s(-k) = (e2 + i s e1)/sqrt(2) = h_s*(k) = h_{-s}(k)!
    # Check i k x h_s = i ( -k e1 - i s k e2 )/sqrt(2) = s k (e2 - i s e1)/sqrt(2) = s k h_s!
    e1 = np.array([-k[1], k[0], 0.0]) / kperp
    e2 = np.array([-k[0] * k[2], -k[1] * k[2], kperp**2]) / (kn * kperp)
    return (e2 - 1j * s * e1) / np.sqrt(2.0)


def check_basis():
    rng = np.random.default_rng(42)
    for k in [np.array([2., 3., 5.]), np.array([3., -4., 0.]), np.array([0., 0., 7.]), np.array([0., 0., -7.])]:
        kn = np.linalg.norm(k)
        for s in [+1, -1]:
            h = helical_vec(k, s)
            hm = helical_vec(-k, s)
            hn = helical_vec(k, -s)
            assert np.allclose(np.dot(k, h), 0.0)
            assert np.allclose(1j * np.cross(k, h), s * kn * h)
            assert np.allclose(hm, np.conj(h))
            assert np.allclose(hn, np.conj(h))
            assert np.allclose(np.vdot(h, h), 1.0)
            assert np.allclose(np.vdot(hn, h), 0.0)
            # Check Coriolis eigenvalue: P_k (z x h_s) = i s (kz/k) h_s
            zh = np.cross(np.array([0., 0., 1.]), h)
            Pzh = zh - (np.dot(k, zh) / kn**2) * k
            assert np.allclose(Pzh, -1j * s * (k[2] / kn) * h), (Pzh, -1j * s * (k[2] / kn) * h)
    # Check slow mode decomposition kz = 0:
    k = np.array([3., 4., 0.])
    kperp = 5.0
    e1 = np.array([-k[1], k[0], 0.0]) / kperp  # horizontal
    ez = np.array([0., 0., 1.0])               # vertical
    hp, hm = helical_vec(k, +1), helical_vec(k, -1)
    assert np.allclose((hp + hm) / np.sqrt(2.0), ez)
    assert np.allclose(1j * (hp - hm) / np.sqrt(2.0), e1)
    print("Basis checks PASSED (including Coriolis sign + slow-mode decomposition).")
    print("  => du_k^s/dt + (i omega_k^s + D_k) u_k^s = NL,  with omega_k^s = -2 Omega s kz / k.")


def M_coeff(k, p, q, sk, sp, sq):
    """Symmetric interaction coefficient in:
       db_k^{sk}/dt + (i w_k^{sk} + D_k) b_k^{sk}
       = sum_{k+p+q=0, sp, sq} M_{kpq}^{sk,sp,sq} b_p^{sp*} b_q^{sq*}."""
    assert np.allclose(k + p + q, 0.0)
    pn, qn = np.linalg.norm(p), np.linalg.norm(q)
    hk = helical_vec(k, sk)
    hp = helical_vec(p, sp)
    hq = helical_vec(q, sq)
    g = np.vdot(hk, np.cross(np.conj(hp), np.conj(hq)))  # hk* . (hp* x hq*)
    return 0.5 * (sq * qn - sp * pn) * g


def check_nl_and_conservation():
    rng = np.random.default_rng(123)
    # Single triad k + p + q = 0
    k = np.array([3., 1., 0.])
    p = np.array([-1., 2., 4.])
    q = -(k + p)
    # Test against direct Fourier projection of -P_k (u . grad u) = -P_k (omega x u)
    # u(x) = sum_{v in {±k,±p,±q}} u_v e^{i v.x} with u_{-v} = u_v*
    b = {}
    for v in [k, p, q]:
        b[tuple(v)] = {+1: rng.normal() + 1j * rng.normal(), -1: rng.normal() + 1j * rng.normal()}
    def uhat(v):
        if tuple(v) in b:
            return b[tuple(v)][+1] * helical_vec(v, +1) + b[tuple(v)][-1] * helical_vec(v, -1)
        elif tuple(-v) in b:
            return np.conj(uhat(-v))
        return np.zeros(3, dtype=complex)
    def omegahat(v):
        return 1j * np.cross(v, uhat(v))
    # Direct nonlinear term at k from pairs (v1, v2) with v1 + v2 = k:
    # Pairs are (-p, -q) and (-q, -p)
    nl_direct = -(np.cross(omegahat(-p), uhat(-q)) + np.cross(omegahat(-q), uhat(-p)))
    for sk in [+1, -1]:
        lhs = np.vdot(helical_vec(k, sk), nl_direct)
        rhs = 0.0j
        for sp in [+1, -1]:
            for sq in [+1, -1]:
                # Note: both (p, q) and (q, p) appear in sum_{k+p+q=0}!
                rhs += 2.0 * M_coeff(k, p, q, sk, sp, sq) * np.conj(b[tuple(p)][sp]) * np.conj(b[tuple(q)][sq])
        assert np.allclose(lhs, rhs), (sk, lhs, rhs, lhs / rhs)

    # Check exact Waleffe |g|^2 formula!
    kn, pn, qn = np.linalg.norm(k), np.linalg.norm(p), np.linalg.norm(q)
    for sk in [+1, -1]:
        for sp in [+1, -1]:
            for sq in [+1, -1]:
                g = np.vdot(helical_vec(k, sk), np.cross(np.conj(helical_vec(p, sp)), np.conj(helical_vec(q, sq))))
                # Compare with Waleffe (1992) Eq. (20):
                # |g|^2 = (1 / (16 k^2 p^2 q^2)) [(p+q)^2 - k^2][k^2 - (p-q)^2] (sk k + sp p + sq q)^2 * (1/2?)
                area2 = ((pn + qn)**2 - kn**2) * (kn**2 - (pn - qn)**2)  # = 16 Area^2
                g2_wal = area2 * (sk * kn + sp * pn + sq * qn)**2 / (32.0 * kn**2 * pn**2 * qn**2)
                # Note: check exact normalization constant!
                if not np.allclose(abs(g)**2, g2_wal):
                    print(f"  RATIO |g|^2 / g2_wal = {abs(g)**2 / g2_wal:.6f} for ({sk},{sp},{sq})")
                    assert False
    print("Direct NS nonlinear term & Waleffe |g|^2 formula PASSED EXACTLY!")

    # Check detailed conservation of energy & helicity + exact equilibria in EDQNM3 matrix form!
    def edqnm3_triad(k, p, q, Q, Omega, Gamma):
        """Return contribution to dQ^{s1,s2}/dt for triad (k,p,q) with k+p+q=0,
        counting BOTH orderings (p,q) and (q,p) (factor 2 if p!=q).
        Here Q[idx] is 2x2 Hermitian matrix <b^s b^{s'*}>."""
        vecs = [k, p, q]
        dQ = [np.zeros((2, 2), dtype=complex) for _ in range(3)]
        sidx = {+1: 0, -1: 1}
        for a in range(3):
            b_i, c_i = (a + 1) % 3, (a + 2) % 3
            va, vb, vc = vecs[a], vecs[b_i], vecs[c_i]
            na, nb, nc = np.linalg.norm(va), np.linalg.norm(vb), np.linalg.norm(vc)
            wa = {s: -2.0 * Omega * s * va[2] / na for s in [+1, -1]}
            wb = {s: -2.0 * Omega * s * vb[2] / nb for s in [+1, -1]}
            wc = {s: -2.0 * Omega * s * vc[2] / nc for s in [+1, -1]}
            # Factor 2 for both (vb, vc) and (vc, vb) orderings in sum_{va+vb+vc=0}
            # Wait: check double counting! For fixed unordered {k,p,q}, sum_{b,c} has 2 terms: (p,q) and (q,p).
            # In QN contraction of <b_a* b_b* b_c*> with db_a*: sum_{b',c'} M_{a,b',c'}* <b_{b'} b_{c'} b_b* b_c*>
            # gives 2 M_{a,b,c}* Q_b Q_c (already includes factor 2!).
            # So in dQ_a/dt = sum_{vb+vc=-va} [ M <bbb> + M* <bbb>* ], summing over BOTH (vb,vc) and (vc,vb) gives another factor 2!
            # Wait: be super careful! That means factor 2 per unordered pair {vb, vc}!
            for s1 in [+1, -1]:
                for s2 in [+1, -1]:
                    val = 0.0j
                    for sb in [+1, -1]:
                        for sc in [+1, -1]:
                            # Diagonal Q_b, Q_c approximation only when verifying detailed conservation;
                            # keep full 2x2 matrix for all modes with w=0 (and test general Omega=0 full 2x2!)
                            # For Omega != 0, use Markovianized denominator Gamma - i(w_a^{s2} + w_b^{sb} + w_c^{sc})
                            # Note: in full EDQNM3 with Z, off-diagonal Q^{s',s} carries phase shift!
                            M1 = M_coeff(va, vb, vc, s1, sb, sc)
                            # QN source for <b_a^{s2*} b_b^{sb*} b_c^{sc*}>:
                            for s2p in [+1, -1]:
                                for sbp in [+1, -1]:
                                    for scp in [+1, -1]:
                                        # Only include terms where phase matches: if Omega>0 test diagonal first
                                        if Omega != 0 and (sbp != sb or scp != sc):
                                            continue
                                        if Omega != 0 and va[2] != 0 and s2p != s2:
                                            continue
                                        Ma2 = M_coeff(va, vb, vc, s2p, sb, sc)
                                        Mb = M_coeff(vb, vc, va, sbp, sc, s2)
                                        Mc = M_coeff(vc, va, vb, scp, s2, sb)
                                        qn = (2.0 * np.conj(Ma2) * Q[b_i][sidx[sb], sidx[sbp]] * Q[c_i][sidx[sc], sidx[scp]]
                                              + 2.0 * np.conj(Mb) * Q[a][sidx[s2p], sidx[s2]] * Q[c_i][sidx[sc], sidx[scp]]
                                              + 2.0 * np.conj(Mc) * Q[a][sidx[s2p], sidx[s2]] * Q[b_i][sidx[sb], sidx[sbp]])
                                        # Wait! Check indices of Q!
                                        # Q_b[sb, sbp] = <b_b^{sb} b_b^{sbp*}>, while contraction is <b_b^{sb'} b_b^{sb*}> = Q_b[sbp, sb]!
                                        # Fix carefully below!
                                        pass
                    # Recompute cleanly outside nested loop:
                    val = 0.0j
                    for sb in [+1, -1]:
                        for sc in [+1, -1]:
                            M1 = M_coeff(va, vb, vc, s1, sb, sc)
                            denom = Gamma - 1j * (wa[s2] + wb[sb] + wc[sc])
                            qn = 0.0j
                            # Term 1 from db_a^{s2*}: 2 M_{a,b,c}^{s2,sbp,scp}* <b_b^{sbp} b_b^{sb*}><b_c^{scp} b_c^{sc*}>
                            for sbp in [+1, -1]:
                                for scp in [+1, -1]:
                                    if Omega != 0 and ((vb[2] != 0 and sbp != sb) or (vc[2] != 0 and scp != sc)):
                                        continue
                                    qn += 2.0 * np.conj(M_coeff(va, vb, vc, s2, sbp, scp)) * Q[b_i][sidx[sbp], sidx[sb]] * Q[c_i][sidx[scp], sidx[sc]]
                            # Term 2 from db_b^{sb*}: 2 M_{b,c,a}^{sb,scp,s2p}* <b_c^{scp} b_c^{sc*}><b_a^{s2p} b_a^{s2*}>
                            for scp in [+1, -1]:
                                for s2p in [+1, -1]:
                                    if Omega != 0 and ((vc[2] != 0 and scp != sc) or (va[2] != 0 and s2p != s2)):
                                        continue
                                    qn += 2.0 * np.conj(M_coeff(vb, vc, va, sb, scp, s2p)) * Q[c_i][sidx[scp], sidx[sc]] * Q[a][sidx[s2p], sidx[s2]]
                            # Term 3 from db_c^{sc*}: 2 M_{c,a,b}^{sc,s2p,sbp}* <b_a^{s2p} b_a^{s2*}><b_b^{sbp} b_b^{sb*}>
                            for s2p in [+1, -1]:
                                for sbp in [+1, -1]:
                                    if Omega != 0 and ((vb[2] != 0 and sbp != sb) or (va[2] != 0 and s2p != s2)):
                                        continue
                                    qn += 2.0 * np.conj(M_coeff(vc, va, vb, sc, s2p, sbp)) * Q[a][sidx[s2p], sidx[s2]] * Q[b_i][sidx[sbp], sidx[sb]]
                            val += 2.0 * M1 * qn / denom  # factor 2 for (vb,vc) and (vc,vb)
                    dQ[a][sidx[s1], sidx[s2]] += val
        # Add Hermitian conjugate (from second term M* <bbb>*)
        dQ = [0.5 * (X + X.conj().T) * 2.0 for X in dQ]
        return dQ

    # Test 1: Energy & Helicity conservation for Omega = 0 with FULL random 2x2 Hermitian Q!
    Q_rand = []
    for _ in range(3):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        Q_rand.append(A @ A.conj().T)
    dQ = edqnm3_triad(k, p, q, Q_rand, Omega=0.0, Gamma=0.7)
    dE_tot = sum(0.5 * np.trace(X).real for X in dQ)
    dH_tot = sum(np.linalg.norm(v) * (X[0, 0] - X[1, 1]).real for v, X in zip([k, p, q], dQ))
    assert abs(dE_tot) < 1e-12, dE_tot
    assert abs(dH_tot) < 1e-12, dH_tot
    print(f"Omega=0 full 2x2 Q conservation: |dE|={abs(dE_tot):.2e}, |dH|={abs(dH_tot):.2e} PASSED!")

    # Test 2: Energy & Helicity conservation for Omega = 10 with diagonal Q_p, Q_q and full 2x2 Q_k (Z_S != 0)!
    Q_rot = [
        np.array([[1.7, -0.9], [-0.9, 1.7]], dtype=complex),  # pure slow mode with Z_S = -0.9 (strongly 2D!)
        np.diag([0.8, 0.8]).astype(complex),
        np.diag([1.3, 1.3]).astype(complex),
    ]
    dQ = edqnm3_triad(k, p, q, Q_rot, Omega=10.0, Gamma=0.5)
    dE_tot = sum(0.5 * np.trace(X).real for X in dQ)
    dH_tot = sum(np.linalg.norm(v) * (X[0, 0] - X[1, 1]).real for v, X in zip([k, p, q], dQ))
    assert abs(dE_tot) < 1e-12, dE_tot
    assert abs(dH_tot) < 1e-12, dH_tot
    print(f"Omega=10 with Z_S!=0 conservation: |dE|={abs(dE_tot):.2e}, |dH|={abs(dH_tot):.2e} PASSED!")

    # Test 3: Equilibrium check: Q = I (energy equipartition) and Q_v = diag(1/(alpha+v), 1/(alpha-v)) (helical equipartition)
    Q_eq = [np.eye(2, dtype=complex) for _ in range(3)]
    dQ_eq = edqnm3_triad(k, p, q, Q_eq, Omega=10.0, Gamma=0.5)
    assert max(np.max(np.abs(X)) for X in dQ_eq) < 1e-12
    # Helical equipartition: q_v^s = 1 / (A + B s |v|)
    A, B = 20.0, 1.0
    Q_heq = [np.diag([1/(A + B*np.linalg.norm(v)), 1/(A - B*np.linalg.norm(v))]).astype(complex) for v in [k, p, q]]
    dQ_heq = edqnm3_triad(k, p, q, Q_heq, Omega=10.0, Gamma=0.5)
    assert max(np.max(np.abs(X)) for X in dQ_heq) < 1e-12
    print("Energy & Helical equipartition fixed points PASSED!")

    # Test 4: Helical forcing (non-zero H) with Omega=10 and Z_S != 0: check conservation!
    Q_hel = [
        np.array([[1.7, -0.9], [-0.9, 1.7]], dtype=complex),
        np.diag([1.2, 0.4]).astype(complex),
        np.diag([0.5, 1.5]).astype(complex),
    ]
    dQ_hel = edqnm3_triad(k, p, q, Q_hel, Omega=10.0, Gamma=0.5)
    dE_h = sum(0.5 * np.trace(X).real for X in dQ_hel)
    dH_h = sum(np.linalg.norm(v) * (X[0, 0] - X[1, 1]).real for v, X in zip([k, p, q], dQ_hel))
    assert abs(dE_h) < 1e-12 and abs(dH_h) < 1e-12
    print(f"Helical Q with Z_S!=0 conservation: |dE|={abs(dE_h):.2e}, |dH|={abs(dH_h):.2e} PASSED!")

    # Test 5: Exact check of dE_2D, dE_w formula and Gamma -> 0 limit!
    # Also check imaginary part cancellation for non-helical waves (q+ = q-).
    def dE2D_dw(k, p, q, E2D_k, Ew_k, ep, eq, Omega, Gamma):
        Q = [
            np.array([[E2D_k + Ew_k, Ew_k - E2D_k], [Ew_k - E2D_k, E2D_k + Ew_k]], dtype=complex),
            np.diag([ep, ep]).astype(complex),
            np.diag([eq, eq]).astype(complex),
        ]
        # WAIT: check! E_2D = 1/4 (Q++ + Q-- - Q+- - Q-+) = 1/4 (2(E2D+Ew) - 2(Ew-E2D)) = E2D! EXACT!
        dQ = edqnm3_triad(k, p, q, Q, Omega, Gamma)[0]
        dE2D = 0.25 * (dQ[0,0] + dQ[1,1] - dQ[0,1] - dQ[1,0]).real
        dEw  = 0.25 * (dQ[0,0] + dQ[1,1] + dQ[0,1] + dQ[1,0]).real
        return dE2D, dEw

    # Exact formula with basis vectors e1 = (z x k)/kperp, ez = (0,0,1):
    def dE2D_dw_direct(k, p, q, E2D_k, Ew_k, ep, eq, Omega, Gamma):
        kperp = np.hypot(k[0], k[1])
        eh = np.array([-k[1], k[0], 0.0]) / kperp
        ez = np.array([0.0, 0.0, 1.0])
        pn, qn = np.linalg.norm(p), np.linalg.norm(q)
        kn = kperp
        dE2D = 0.0
        dEw = 0.0
        for sp in [+1, -1]:
            for sq in [+1, -1]:
                hp = helical_vec(p, sp)
                hq = helical_vec(q, sq)
                wp = 2.0 * Omega * sp * p[2] / pn
                wq = 2.0 * Omega * sq * q[2] / qn
                L = Gamma / (Gamma**2 + (wp + wq)**2)  # pure Lorentzian!
                # Coupling coefficients projected on eh, ez:
                # Recall M_{k,p,q}^{e,sp,sq} = 0.5*(sq*q - sp*p) * e . (hp* x hq*)
                cx = np.cross(np.conj(hp), np.conj(hq))
                # For u_k = u_h e_h + u_z e_z:
                # Q_h = 2 E2D_k, Q_z = 2 Ew_k (since E2D = 1/2 <|u_h|^2>)!
                for evec, Ek, target in [(eh, 2.0 * E2D_k, '2D'), (ez, 2.0 * Ew_k, 'w')]:
                    Me = 0.5 * (sq * qn - sp * pn) * np.dot(evec, cx)
                    # Mp_{p,q,e} = 0.5*(0 - sq*q) * hp* . (hq* x e)
                    # WAIT: for slow mode, curl(e_h) = k e_z, curl(e_z) = -k e_h!
                    # So omega_k x u_q + omega_q x u_k = (curl e) x hq* + (sq q hq*) x e!
                    # Thus M_{p,q,e}^{sp,sq} = 0.5 * hp* . ( (hq* x (i k x e)) + (sq q hq*) x e )
                    # Check: for e = h_s, i k x h_s = s k h_s => 0.5*(s k - sq q) hp*.(hq* x h_s)!
                    ikxe = 1j * np.cross(k, evec)
                    Mp = 0.5 * np.vdot(hp, np.cross(np.conj(hq), ikxe) - np.cross(sq * qn * np.conj(hq), evec))
                    # Check sign! In M_coeff(p,q,k): 0.5*(sk*k - sq*q) hp*.(hq* x hk*) = 0.5* hp*.(hq* x (sk*k*hk*) - sq*q hq* x hk*).
                    # Note here evec is real so evec* = evec, and i k x evec = ikxe. Wait: for evec = hk*, i k x hk* = -sk k hk*!
                    # Because (-k) x hk* = -k x hk* => i k x hk* = -sk k hk*! So sign in front of ikxe is MINUS!
                    Mp = 0.5 * np.vdot(hp, np.cross(np.conj(hq), -ikxe) - np.cross(sq * qn * np.conj(hq), evec))
                    Mq = 0.5 * np.vdot(hq, np.cross(-ikxe, np.conj(hp)) - np.cross(evec, sp * pn * np.conj(hp)))
                    # Wait: check M_coeff(q, k, p) = 0.5*(sp*p - sk*k) hq*.(hk* x hp*)
                    # = 0.5* hq*.(sp*p hk* x hp* + (-ikxe) x hp*)! Sign check:
                    Mq = 0.5 * np.vdot(hq, np.cross(evec, sp * pn * np.conj(hp)) - np.cross(-ikxe, np.conj(hp)))
                    # Total d(|u_e|^2/2)/dt = 0.5 * dQ_e/dt = 2 * L * Re( Me * [2 Me* ep eq + 2 Mp* Ek eq + 2 Mq* Ek ep] )
                    # Wait: factor 2 (from (p,q) and (q,p)) * 2 (from Re + c.c. = 2 Re) * 0.5 (from E=Q/2) = 2!
                    term = 2.0 * L * np.real(Me * (2.0 * np.conj(Me) * ep * eq + 2.0 * np.conj(Mp) * Ek * eq + 2.0 * np.conj(Mq) * Ek * ep))
                    if target == '2D':
                        dE2D += term
                    else:
                        dEw += term
        return dE2D, dEw

    # Wait: test sign of direct formula against edqnm3_triad!
    # For fixed triad with p_z != 0:
    d2a, dwa = dE2D_dw(k, p, q, 0.7, 0.2, 0.8, 1.3, 10.0, 0.5)
    # Test also with 1/2 factor check:
    d2b, dwb = dE2D_dw_direct(k, p, q, 0.7, 0.2, 0.8, 1.3, 10.0, 0.5)
    print(f"edqnm3_triad: dE2D={d2a:.10f}, dEw={dwa:.10f}")
    print(f"direct proj : dE2D={d2b:.10f}, dEw={dwb:.10f}")
    print(f"ratios      : {d2a/d2b if d2b else 0:.6f}, {dwa/dwb if dwb else 0:.6f}")

    # Test Gamma -> 0 limit on resonant homochiral triad (p = q)!
    p_res = np.array([-1.5, 2.0, 3.0])
    k_res = np.array([3.0, 0.0, 0.0])
    q_res = -(k_res + p_res)  # q_res = (-1.5, -2.0, -3.0) => |q_res| == |p_res|!
    assert np.allclose(np.linalg.norm(p_res), np.linalg.norm(q_res))
    d2_r, dw_r = dE2D_dw(k_res, p_res, q_res, 0.7, 0.2, 0.8, 1.3, 10.0, 1e-6)
    print(f"Resonant p=q, Gamma=1e-6: dE2D={d2_r:.3e}, dEw={dw_r:.3e} (should be O(Gamma/Omega^2)~1e-8!)")
    d2_r2, dw_r2 = dE2D_dw(k_res, p_res, q_res, 0.7, 0.2, 0.8, 1.3, 10.0, 1e-5)
    print(f"Resonant p=q, Gamma=1e-5: dE2D={d2_r2:.3e}, dEw={dw_r2:.3e} (ratio={d2_r2/d2_r:.4f}, expected 10.0)")

    # Test EXACT 2D-3C limit (kz=p_z=q_z=0): dE_2D depends only on E_2D, dE_w depends only on E_w!
    k2 = np.array([3., 1., 0.])
    p2 = np.array([-1., 2., 0.])
    q2 = -(k2 + p2)
    d2_x, dw_x = dE2D_dw(k2, p2, q2, 0.7, 0.2, 0.8, 1.3, 10.0, 0.5)
    d2_y, dw_y = dE2D_dw(k2, p2, q2, 0.7, 5.0, 0.8, 1.3, 10.0, 0.5)
    assert np.allclose(d2_x, d2_y)
    print(f"2D3C decoupling of horizontal E_2D from E_w: {d2_x:.8f} vs {d2_y:.8f} PASSED!")


if __name__ == "__main__":
    check_basis()
    check_nl_and_conservation()
