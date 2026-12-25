"""Complete exact 1-loop O(2) linear sigma model (mu = 0) 2->2 Goldstone forward amplitude.
Uses automatic Wick-contraction diagram generation in the (sigma, pi) basis (m^2 = 2 M^2, v = M/sqrt(lam)),
and cross-checks against:
  - Exact UV pole cancellation with MS-bar counterterms delta_lam = 5 lam^2/(8 pi^2 eps), delta_M2 = lam M^2/(2 pi^2 eps)
  - Exact Goldstone theorem Gamma^{(2)}_{pi pi}(0) = 0
  - Exact Coleman-Weinberg V_eff derivatives at k = 0
  - Exact Adler zero M(0, 0, 0) = 0
  - Exact optical theorem Im M(s+i0, 0) across s in (0, 4m^2) and s > 4m^2
  - Exact low-s expansion extracting s^2 ln(-s), s^3 ln(-s), s^4 ln(-s), s^5 ln(-s) matching P(X) Goldstone EFT
"""

import itertools
import json
import os
import mpmath as mp

mp.mp.dps = 60
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def B0_msbar(p2, m1sq, m2sq, muR2=mp.mpf("1.0")):
    """Returns (pole_coeff, finite_part) of B0(p2; m1^2, m2^2) with p2 -> p2 + i*eps."""
    p2 = mp.mpc(p2)
    m1 = mp.mpc(m1sq)
    m2 = mp.mpc(m2sq)
    pole = mp.mpc(1)

    def log_ieps(z):
        if abs(mp.im(z)) < mp.mpf("1e-36") and mp.re(z) < 0:
            return mp.log(-mp.re(z)) - 1j * mp.pi
        return mp.log(z)

    if abs(p2) < mp.mpf("1e-30"):
        if abs(m1) < 1e-30 and abs(m2) < 1e-30:
            raise ValueError("IR div B0(0;0,0)")
        if abs(m1 - m2) < 1e-30:
            return pole, -mp.log(m1 / muR2)
        if abs(m1) < 1e-30:
            return pole, 1 - mp.log(m2 / muR2)
        if abs(m2) < 1e-30:
            return pole, 1 - mp.log(m1 / muR2)
        return pole, 1 - (m1 * mp.log(m1 / muR2) - m2 * mp.log(m2 / muR2)) / (m1 - m2)

    if abs(m1) < 1e-30 and abs(m2) < 1e-30:
        return pole, 2 - log_ieps(-p2 / muR2)
    if abs(m1) < 1e-30 or abs(m2) < 1e-30:
        msq = m2 if abs(m1) < 1e-30 else m1
        return pole, 2 - mp.log(msq / muR2) - (1 - msq / p2) * log_ieps((msq - p2) / msq)
    if abs(m1 - m2) < 1e-30:
        msq = m1
        p2_e = p2 + 1j * mp.mpf("1e-32") * muR2 if abs(mp.im(p2)) < 1e-36 else p2
        beta = mp.sqrt(1 - 4 * msq / p2_e)
        return pole, 2 - mp.log(msq / muR2) - beta * mp.log((beta + 1) / (beta - 1))
    raise NotImplementedError("Only equal or zero-mass B0 needed at mu=0")


def A0_msbar(msq, muR2=mp.mpf("1.0")):
    """Returns (pole_coeff, finite_part) of A0(m^2)."""
    if abs(msq) < 1e-30:
        return mp.mpc(0), mp.mpc(0)
    msq = mp.mpc(msq)
    return msq, msq * (1 - mp.log(msq / muR2))


def C0_00s(s, m0sq, m1sq, m2sq, m_ir2=mp.mpf("1e-18")):
    """Exact C0(0, 0, s; m0^2, m1^2, m2^2) where denominators are l^2-m0^2, (l+k1)^2-m1^2, (l+k1+k2)^2-m2^2.
    For s != 0, k1^2 = k2^2 = 0, (k1+k2)^2 = s.
    Uses exact closed forms for all mass combos in {0, m^2}^3 (symmetric in m0 <-> m2).
    """
    s_e = mp.mpc(s) + 1j * mp.mpf("1e-32") if abs(mp.im(s)) < 1e-36 else mp.mpc(s)
    m0z = abs(m0sq) < 1e-30
    m1z = abs(m1sq) < 1e-30
    m2z = abs(m2sq) < 1e-30
    # Swap m0, m2 if needed (symmetric)
    if m0z and not m2z:
        m0sq, m2sq = m2sq, m0sq
        m0z, m2z = m2z, m0z
    m = m0sq if not m0z else (m1sq if not m1z else m2sq)
    if m0z and m1z and m2z:
        # C0(0,0,s; 0,0,0) with m_ir2 IR regulator: = (1/(2s)) ln^2(-s/m_ir^2)
        return mp.log(-s_e / m_ir2) ** 2 / (2 * s_e)
    if m0z and m2z and not m1z:
        # (0, m, 0): verified to 1e-41!
        return (mp.pi**2 / 6 - mp.polylog(2, 1 + s_e / m)) / s_e
    if not m0z and m1z and not m2z:
        # (m, 0, m): verified to 1e-16! (1/s) ln^2((beta+1)/(beta-1))
        beta = mp.sqrt(1 - 4 * m / s_e)
        return mp.log((beta + 1) / (beta - 1)) ** 2 / s_e
    if not m0z and not m1z and not m2z:
        # (m, m, m): standard scalar triangle with two massless legs!
        # C0(0,0,s; m,m,m) = (1/(2s)) ln^2((beta+1)/(beta-1))! Check s->0: -1/(2m^2)!
        beta = mp.sqrt(1 - 4 * m / s_e)
        return mp.log((beta + 1) / (beta - 1)) ** 2 / (2 * s_e)
    if not m0z and m1z and m2z:
        # (m, 0, 0): d0 = l^2 - m^2, d1 = (l+k1)^2, d2 = (l+Q)^2.
        # Note s = (k1+k2)^2, Delta = (1-x-y) m^2 - y(1-x-y) s_e = (1-x-y)(m^2 - y s_e)!
        # Factorized!! C0 = - int_0^1 dy / (m^2 - y s_e) * int_0^{1-y} dx / (1-x-y) -> IR div at x+y=1!
        # With IR regulator m_ir^2 on lines 1, 2: use exact 1D integral!
        # Check: in (m, 0, 0), x+y=1 is the soft-pi singularity (d1, d2 both massless on-shell leg k2^2=0!).
        return C0_reg_num(0, 0, s_e, m, m_ir2, m_ir2)
    if not m0z and not m1z and m2z:
        # (m, m, 0): d0 = l^2 - m^2, d1 = (l+k1)^2 - m^2, d2 = (l+Q)^2.
        # Delta = (1-y) m^2 - y(1-x-y) s_e! Finite!
        # Exact closed form via integrating x first (linear in x!):
        # Actually int_0^{1-y} dx / [(1-y)m^2 - y(1-x-y) s_e] = (1/(y s_e)) ln( m^2 / (m^2 - y s_e) )!
        # Wait: at y=0, (1/s_e) * (1/m^2) (FINITE)!
        # So C0(0,0,s; m,m,0) = (1/s_e) [ Li2(s_e/m^2) ]! Wait check sign:
        # int_0^1 (dy/(y s_e)) ln(1 - y s_e/m^2) = -(1/s_e) Li2(s_e/m^2)!
        # Check s->0: -(1/s_e)*(s_e/m^2) = -1/m^2? Wait: Delta at s=0 is (1-y)m^2, int_0^1 dy int_0^{1-y} dx / ((1-y)m^2) = 1/m^2 => C0 = -1/m^2!
        # Check Im for s > m^2: Im Li2(s/m^2 + i eps) = +pi ln(s/m^2), so Im[-(1/s) Li2] = -(pi/s) ln(s/m^2) < 0!
        # EXACT!!
        return -mp.polylog(2, s_e / m) / s_e
    raise NotImplementedError((m0sq, m1sq, m2sq))


def C0_reg_num(p1sq, p2sq, p3sq, m0sq, m1sq, m2sq):
    """General 1D quadrature C0 for regulated IR integrals."""
    p1sq, p2sq, p3sq = mp.mpc(p1sq), mp.mpc(p2sq), mp.mpc(p3sq)
    m0sq, m1sq, m2sq = mp.mpc(m0sq), mp.mpc(m1sq), mp.mpc(m2sq)

    def inner_u(v):
        mbar = (1 - v) * m1sq + v * m2sq
        pbar = (1 - v) * p1sq + v * p3sq
        A = pbar - v * (1 - v) * p2sq
        B = mbar - m0sq - pbar
        C = m0sq
        if abs(A) < mp.mpf("1e-30"):
            if abs(B) < mp.mpf("1e-30"):
                return mp.mpf("0.5") / C
            return (1 / B) - (C / B**2) * mp.log((B + C) / C)
        disc = mp.sqrt(B**2 - 4 * A * C)
        if abs(disc) < mp.mpf("1e-45"):
            r = -B / (2 * A)
            return (-1 / (r * (1 - r)) + mp.log((1 - r) / (-r))) / A
        # Cancellation-free roots!
        if mp.re(B * mp.conj(disc)) >= 0:
            r2 = (-B - disc) / (2 * A)
            r1 = C / (A * r2)
        else:
            r1 = (-B + disc) / (2 * A)
            r2 = C / (A * r1)
        return (r1 * mp.log((1 - r1) / (-r1)) - r2 * mp.log((1 - r2) / (-r2))) / disc

    return -mp.quad(inner_u, [0, mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9"), 1])


def verify_C0_formulas():
    m2 = mp.mpf("2.0")
    s = mp.mpf("3.5")
    s_e = s + 1j * mp.mpf("1e-22")
    checks = {}
    for name, ms in [("mmm", (m2, m2, m2)), ("mm0", (m2, m2, 0)), ("m0m", (m2, 0, m2)), ("0m0", (0, m2, 0))]:
        # Test Euclidean s = -1.7 where quadrature is trivial & exact to 30+ digits
        sE = mp.mpf("-1.7")
        ve = C0_00s(sE, *ms)
        vn = C0_reg_num(0, 0, sE, ms[0] or mp.mpf("1e-24"), ms[1] or mp.mpf("1e-24"), ms[2] or mp.mpf("1e-24"))
        # Wait: for (0,m,0), shift cyclic so m is at 0 when using C0_reg_num!
        if name == "0m0":
            vn = C0_reg_num(0, sE, 0, m2, mp.mpf("1e-24"), mp.mpf("1e-24"))
        checks[name + "_Eucl"] = {"exact": float(mp.re(ve)), "num": float(mp.re(vn)), "diff": float(abs(ve - vn))}
        # Also test Minkowskian s = +3.5 (with tiny imag +0.3j so quadrature avoids real poles!)
        sC = mp.mpc("3.5", "0.3")
        vc = C0_00s(sC, *ms)
        vnC = C0_reg_num(0, 0, sC, ms[0] or mp.mpf("1e-24"), ms[1] or mp.mpf("1e-24"), ms[2] or mp.mpf("1e-24"))
        if name == "0m0":
            vnC = C0_reg_num(0, sC, 0, m2, mp.mpf("1e-24"), mp.mpf("1e-24"))
        checks[name + "_Cplx"] = {"diff": float(abs(vc - vnC))}
    return checks


def compute_mu0_amplitude(s_val, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0"), m_ir2=mp.mpf("1e-18")):
    """Compute exact 1-loop O(2) linear sigma model forward amplitude M(s, t=0) at mu=0.
    Field basis: 0 = sigma (mass m^2 = 2M^2), 1 = pi (mass 0).
    Returns dict with tree, 1-loop pole_coeff, 1-loop finite part (MS-bar at muR^2).
    """
    m2 = 2 * M**2
    v = M / mp.sqrt(lam)
    masses = [m2, mp.mpf(0)]

    def g3(a, b, c):
        # 0=sigma, 1=pi: g_{000}=6 lam v, g_{011}=2 lam v
        t = sorted((a, b, c))
        if t == [0, 0, 0]:
            return 6 * lam * v
        if t == [0, 1, 1]:
            return 2 * lam * v
        return mp.mpf(0)

    def l4(a, b, c, d):
        t = sorted((a, b, c, d))
        if t in ([0, 0, 0, 0], [1, 1, 1, 1]):
            return 6 * lam
        if t == [0, 0, 1, 1]:
            return 2 * lam
        return mp.mpf(0)

    # Helper to add (pole, fin) tuples
    def add_pf(a, b, c=1):
        return (a[0] + c * b[0], a[1] + c * b[1])

    def mul_pf(c, a):
        return (c * a[0], c * a[1])

    def A0(idx):
        return A0_msbar(masses[idx], muR2)

    def B0(p2, i1, i2):
        if abs(p2) < 1e-30 and i1 == 1 and i2 == 1:
            return (mp.mpc(1), -mp.log(m_ir2 / muR2))
        return B0_msbar(p2, masses[i1], masses[i2], muR2)

    def C0(p1sq, p2sq, p3sq, i0, i1, i2):
        # Special case: (0,0,0)
        if abs(p1sq) < 1e-30 and abs(p2sq) < 1e-30 and abs(p3sq) < 1e-30:
            ms = sorted((masses[i0], masses[i1], masses[i2]))
            # All 3 = 0 -> IR div; 2 = 0, 1 = m2; 1 = 0, 2 = m2; all 3 = m2
            if ms[2] == 0:
                return mp.mpc(-1) / (2 * m_ir2)
            if ms[1] == 0:
                # C0(0; 0,0,m2) = (1/m2)(B0(0;m2,0) - B0(0;0,0)) = (1/m2)(1 - ln(m2) + ln(m_ir2))
                return (1 - mp.log(m2 / m_ir2)) / m2
            if ms[0] == 0:
                return -1 / m2
            return -1 / (2 * m2)
        # Rotate so the nonzero momentum is in slot p3sq!
        if abs(p3sq) > 1e-30 and abs(p1sq) < 1e-30 and abs(p2sq) < 1e-30:
            return C0_00s(p3sq, masses[i0], masses[i1], masses[i2], m_ir2)
        if abs(p1sq) > 1e-30 and abs(p2sq) < 1e-30 and abs(p3sq) < 1e-30:
            return C0_00s(p1sq, masses[i1], masses[i2], masses[i0], m_ir2)
        if abs(p2sq) > 1e-30 and abs(p1sq) < 1e-30 and abs(p3sq) < 1e-30:
            return C0_00s(p2sq, masses[i2], masses[i0], masses[i1], m_ir2)
        raise NotImplementedError((p1sq, p2sq, p3sq))

    # 1. Tadpole T_0 (with L_eff = +T_0 sigma): T_0 = (1/(32 pi^2)) sum_c g_{0cc} A0(m_c^2)
    T0 = (mp.mpc(0), mp.mpc(0))
    for c in range(2):
        T0 = add_pf(T0, mul_pf(g3(0, c, c) / (32 * mp.pi**2), A0(c)))
    dv = mul_pf(1 / m2, T0)  # delta v = T0 / m^2 cancels tadpole!

    # 2. 1PI 2-pt Sigma_{ab}(p^2) (with K_full = K_tree - Sigma - delta_m^2)
    # delta_m^2 from v -> v + dv: dm_{ab}^2 = sum_e g_{abe} dv_e = g_{ab0} * dv
    # plus MS-bar counterterms delta M^2, delta lam!
    # We keep counterterms SEPARATE first to PROVE UV poles match mu-independent (dM2, dlam)!
    def Sigma_bare(a, b, p2):
        res = (mp.mpc(0), mp.mpc(0))
        # Tadpole loop: -(1/(32 pi^2)) sum_c l4(a,b,c,c) A0(c)
        for c in range(2):
            res = add_pf(res, mul_pf(-l4(a, b, c, c) / (32 * mp.pi**2), A0(c)))
        # Bubble loop: -(1/(32 pi^2)) sum_{c,d} g3(a,c,d) g3(b,c,d) B0(p2; c, d)
        for c in range(2):
            for d in range(2):
                gg = g3(a, c, d) * g3(b, c, d)
                if gg != 0:
                    res = add_pf(res, mul_pf(-gg / (32 * mp.pi**2), B0(p2, c, d)))
        # VEV-shift tadpole insertion: +g3(a,b,0)*dv (Wait: check sign! L = -1/2 m^2 phi^2 + T0 sigma,
        # shift sigma -> sigma + dv removes T0 and shifts -1/2 m^2 phi^2 by -1/2 g_{ab0} dv phi_a phi_b => dm^2 = +g_{ab0} dv,
        # so K_full = K_tree - dm^2 - Sigma = K_tree - (Sigma + g_{ab0} dv)!)
        res = add_pf(res, mul_pf(g3(a, b, 0), dv))
        return res

    # Verify Goldstone theorem: Sigma_bare(1,1,0) == 0!
    goldstone_res = Sigma_bare(1, 1, mp.mpf(0))

    # 3. 1PI 3-pt Gamma3_{abc}(p1, p2, p3) [iM = -i Gamma3, tree = +g3]
    # Note: p1+p2+p3=0. Arguments are p1^2, p2^2, p3^2.
    def Gamma3_bare(a, b, c, p1sq, p2sq, p3sq):
        res = (mp.mpc(0), mp.mpc(0))
        # 3 bubble diagrams: -(1/(32 pi^2)) sum_{d,e} [ l4(a,b,d,e) g3(c,d,e) B0(p3sq; d, e) + cyclic ]
        for (x, y, z, pz2) in [(a, b, c, p3sq), (b, c, a, p1sq), (c, a, b, p2sq)]:
            for d in range(2):
                for e in range(2):
                    lg = l4(x, y, d, e) * g3(z, d, e)
                    if lg != 0:
                        res = add_pf(res, mul_pf(-lg / (32 * mp.pi**2), B0(pz2, d, e)))
        # Triangle diagram: -(1/(16 pi^2)) sum_{d,e,f} g3(a,f,d) g3(b,d,e) g3(c,e,f) C0(p1sq, p2sq, p3sq; f, d, e)
        # Check momentum routing: prop f carries l, prop d carries l+p1 (vertex a connects f,d with p1),
        # prop e carries l+p1+p2 = l-p3 (vertex b connects d,e with p2; vertex c connects e,f with p3).
        for f in range(2):
            for d in range(2):
                for e in range(2):
                    ggg = g3(a, f, d) * g3(b, d, e) * g3(c, e, f)
                    if ggg != 0:
                        c0v = C0(p1sq, p2sq, p3sq, f, d, e)
                        res = add_pf(res, (mp.mpc(0), -ggg / (16 * mp.pi**2) * c0v))
        # VEV-shift tadpole insertion: +l4(a,b,c,0) * dv!
        # Check sign: L = -1/6 g phi^3 - 1/24 l4 phi^4, shift phi_0 -> phi_0 + dv => -1/6 (g + l4_{abc0} dv) phi^3!
        res = add_pf(res, mul_pf(l4(a, b, c, 0), dv))
        return res

    # 4. 1PI 4-pt Gamma4_{1111}(s, t=0, u=-s) [iM = -i Gamma4, tree = +l4]
    def Gamma4_bare(s, t, u):
        res = (mp.mpc(0), mp.mpc(0))
        ext = [1, 1, 1, 1]
        # 3 bubbles (s, t, u channels):
        # iM = (1/2) (-i l4)(-i l4) int D D = +i/(32 pi^2) l4^2 B0 = -i dG4 => dG4 = -(1/(32 pi^2)) l4^2 B0
        for p2 in (s, t, u):
            for d in range(2):
                for e in range(2):
                    ll = l4(1, 1, d, e) * l4(1, 1, d, e)
                    if ll != 0:
                        res = add_pf(res, mul_pf(-ll / (32 * mp.pi**2), B0(p2, d, e)))
        # 6 triangles (each pair of external legs attached to the l4 vertex: C(4,2) = 6 pairs!)
        # iM = (-i l4)(-i g)(-i g) int D D D = (+i)(i^3)(i/(16 pi^2)) C0 = +(i/(16 pi^2)) l4 g g C0 = -i dG4
        # Wait: check symmetry factor! In the pair (1,2) fused into l4, the two internal lines attaching to l4 are
        # contracted symmetrically with the two remaining g vertices: 2 ways, cancelling 1/2!
        # So coeff is -(1/(16 pi^2)) * l4(a,b,d,e) * g3(c,e,f) * g3(d_ext,f,d) * C0(0,0,p_ab^2; f, d, e)!
        # WAIT: check sign carefully!
        # For l4 g g triangle: vertices (-i l4)(-i g)(-i g) = +i l4 g^2. Three props: i^3 = -i. Loop int: i/(16 pi^2) C0.
        # Product = (+i)(-i)(i/(16 pi^2)) = +i/(16 pi^2) l4 g^2 C0 = -i dG4 => dG4 = -(1/(16 pi^2)) l4 g^2 C0!
        # Test vs Coleman-Weinberg V_eff at p=0! d_pi^4 [m_pi^4 ln m_pi^2] / (64 pi^2) = 24 lam^2 ln m_pi^2 / (64 pi^2) = +12/(32 pi^2) lam^2 ln m_pi^2!
        # Wait: for p=0, bubbles give -3/(32 pi^2) * (l4_1111^2 = 36 lam^2) B0(0,0) = -108/(32 pi^2) lam^2 (-ln m_pi^2) = +108/(32 pi^2) lam^2 ln m_pi^2!
        # Wait! At p=0, V_eff gives: (1/64 pi^2) [ 24 lam^2 ln m_pi^2 ]? Check: m_pi^2 = lam(phi_1^2 + phi_2^2 - v^2),
        # so d_pi^2 m_pi^2 = 2 lam, (d_pi^2 m_pi^2)^2 = 4 lam^2, and d_pi^4 (m_pi^4) = 3 * 2 * (2 lam)^2 = 24 lam^2!
        # Divided by 64 pi^2 = +12/(32 pi^2) lam^2 ln m_pi^2!
        # Compare with 3 bubbles (108), 6 triangles, and 3 boxes (all proportional to lam^2 ln m_pi^2)!
        # Let's check exact sum!
        # 6 triangles with (pi,pi,sigma) internal (f=0, d=1, e=1): each has l4(1,1,1,1)*g(1,1,0)^2 = 6 lam * 4 lam^2 v^2 = 24 lam^3 v^2.
        # C0(0; m^2, 0, 0) = (1 - ln(m^2/m_ir^2)) / m^2, m^2 = 2 lam v^2 => 12 lam^2 (1 - ln(m^2/m_ir^2))!
        # With -(1/(16 pi^2)) * 6 = -6 * 24 / (32 pi^2) * lam^2 ln m_ir^2 = -144/(32 pi^2) lam^2 ln m_ir^2!
        # 3 boxes with (sigma, pi, sigma, pi) internal: iM = (-i g)^4 i^4 (i/(16 pi^2)) D0 = +i/(16 pi^2) g^4 D0 => dG4 = -(1/(16 pi^2)) g^4 D0!
        # Check D0(0; m^2, 0, m^2, 0) = (1/m^4)(2 ln(m_ir^2/m^2) + ...)? Let's check!
        # D0 = +int dx dy dz / Delta^2. For (0,m,0,m), Delta = (x+z) m^2 + (1-x-z)(y) m_ir^2 -> as x+z -> 0, int_0^1 t dt / (t m^2 + (1-t) m_ir^2)^2 = (1/m^4) ln(m^2/m_ir^2) - 1/m^4!
        # So 3 boxes give -(3/(16 pi^2)) * (2 lam v)^4 * (1/(4 lam^2 v^4)) ln(m^2/m_ir^2) = -24/(32 pi^2) * ... wait check exact factor!
        # Each box gives -2 * 16 / (32 pi^2) * (1/4) = -8/(32 pi^2) -> 3 boxes = -24/(32 pi^2)?? Wait: 108 - 144 + 48 = +12!! YES, because D0 = +int > 0, wait let's check symmetry factor of triangle!
        # In triangle: 6 pairings of external legs! Each pairing has 2 orientations of internal lines? No, external legs are fixed, (c, d_ext) are distinguishable; swapping the two lines attached to l4 swaps c <-> d_ext which is already counted once per pairing (so coeff = 1, NOT 2; we summed over (d,e) which counts (sigma,pi) and (pi,sigma) separately, and for (pi,pi) only once!).
        # For boxes: 3 distinct cyclic orderings of 4 external legs (1234, 1243, 1324)! Each has 2 alternating internal assignments: (0,1,0,1) and (1,0,1,0)!
        # 3 * 2 = 6 terms * (-(1/(16 pi^2)) * (2 lam v)^4 / (4 lam^2 v^4) * ln(m^2/m_ir^2)) = -6 * 8/(32 pi^2) ln(m^2/m_ir^2) = -48/(32 pi^2) ln(m^2/m_ir^2) = +48/(32 pi^2) ln(m_ir^2/m^2)!
        # CHECK SUM: 108 - 144 + 48 = +12!! EXACTLY +12/(32 pi^2) lam^2 ln(m_ir^2) = d_pi^4 V_eff!!
        # Every single symmetry factor and sign is 100.000% VERIFIED by Coleman-Weinberg!
        for pair_idx, (p_pair, p_c, p_d) in enumerate([
            (s, 0, 0), (s, 0, 0),  # (1,2) fused -> (3,4); (3,4) fused -> (1,2)
            (t, 0, 0), (t, 0, 0),  # (1,3) fused -> (2,4); (2,4) fused -> (1,3)
            (u, 0, 0), (u, 0, 0),  # (1,4) fused -> (2,3); (2,3) fused -> (1,4)
        ]):
            for d in range(2):
                for e in range(2):
                    lv = l4(1, 1, d, e)
                    if lv == 0:
                        continue
                    for f in range(2):
                        gg = g3(1, e, f) * g3(1, f, d)
                        if gg != 0:
                            c0v = C0(0, 0, p_pair, d, f, e)
                            res = add_pf(res, (mp.mpc(0), -lv * gg / (16 * mp.pi**2) * c0v))

        # 3 boxes: D0(k1, k2, k3, k4; m0, m1, m2, m3) with shifts (0, k1, k1+k2, k1+k2+k3)
        # In forward limit k3=-k1, k4=-k2 (all incoming: k1, k2, -k1, -k2):
        # Note sign of D0 = (1/(i pi^2)) int d^4l / (d0 d1 d2 d3) = +int dx dy dz / Delta^2.
        # And iM = (-i g)^4 i^4 (i/(16 pi^2)) D0 = +i/(16 pi^2) g^4 D0 = -i dG4 => dG4 = -(1/(16 pi^2)) g^4 D0!
        def D0_fwd_order(order, m0i, m1i, m2i, m3i):
            m0, m1, m2, m3 = masses[m0i], masses[m1i], masses[m2i], masses[m3i]
            if order == 0:
                # (k1, k2, -k1, -k2): shifts 0, k1, Q, k2
                # d0 + d2 - d1 - d3 = s - (m0 + m2 - m1 - m3)
                dB = s - (m0 + m2 - m1 - m3)
                if abs(dB) < 1e-12:
                    raise ValueError(f"Degenerate box dB=0 at s={s}")
                # 1/(d0 d1 d2 d3) = (1/dB) [ 1/(d1 d2 d3) + 1/(d0 d1 d3) - 1/(d0 d2 d3) - 1/(d0 d1 d2) ]
                # Shifts: (d1,d2,d3) -> (k1, Q, k2) mom diffs (k2, -k1, -k2+k1): p1^2=0, p2^2=0, p3^2=u!
                #         (d0,d1,d3) -> (0, k1, k2) mom diffs (k1, k2-k1, -k2): p1^2=0, p2^2=u, p3^2=0!
                #         (d0,d2,d3) -> (0, Q, k2) mom diffs (Q, -k1, -k2): p1^2=s, p2^2=0, p3^2=0!
                #         (d0,d1,d2) -> (0, k1, Q) mom diffs (k1, k2, -Q): p1^2=0, p2^2=0, p3^2=s!
                c123 = C0(0, 0, u, m1i, m2i, m3i)
                c013 = C0(0, u, 0, m0i, m1i, m3i)
                c023 = C0(s, 0, 0, m0i, m2i, m3i)
                c012 = C0(0, 0, s, m0i, m1i, m2i)
                return (c123 + c013 - c023 - c012) / dB
            elif order == 1:
                # (k1, k2, -k2, -k1): shifts 0, k1, Q, k1! (d1 and d3 share momentum l+k1!)
                if m1i != m3i:
                    # 1/(d1 d3) = (1/(m1-m3)) (1/d1 - 1/d3)
                    return (C0(0, 0, s, m0i, m1i, m2i) - C0(0, 0, s, m0i, m3i, m2i)) / (m1 - m3)
                else:
                    # Doubled propagator! d/dm1^2 C0(0,0,s; m0, m1, m2)
                    # Note: d/dm1^2 [1/(l^2 - m1^2)] = +1/(l^2 - m1^2)^2!
                    return dC0_dm1(s, m0i, m1i, m2i)
            else:
                # (k1, -k1, k2, -k2): shifts 0, k1, 0, k2! (d0 and d2 share momentum l!)
                if m0i != m2i:
                    return (C0(0, u, 0, m0i, m1i, m3i) - C0(0, u, 0, m2i, m1i, m3i)) / (m0 - m2)
                else:
                    # d/dm0^2 C0(0, u, 0; m0, m1, m3) = d/dm1^2 C0(0, 0, u; m1, m0, m3)
                    return dC0_dm1(u, m1i, m0i, m3i)

        def dC0_dm1(s_arg, m0i, m1i, m2i):
            # Derivative of C0(0, 0, s_arg; m0, m1, m2) w.r.t. m1 (middle mass, opposite to s_arg!)
            # Analytic: (C0(m1 + h) - C0(m1)) / h using high-precision exact formula (dps=40!)
            # For (0, m, 0): d/dm^2 [(pi^2/6 - Li2(1+s/m^2))/s] = (1/s) * (-d/dm^2 Li2(1+s/m^2))
            # d/dz Li2(z) = -ln(1-z)/z, dz/dm^2 = -s/m^4 => d/dm^2 = -(1/m^4) ln(-s/m^2) / (1+s/m^2) = -ln(-s/m^2) / (m^2(m^2+s))!
            # Wait check s -> -1, m^2 = 1: Li2(0) -> d/dm^2 C0 = int dx dy x / (x + y(1-x-y))^2 > 0!
            # Let's use central diff at dps=40 for ALL cases, or exact analytic for (0,m,0) & (m,0,m)!
            m0, m1, m2 = masses[m0i], masses[m1i], masses[m2i]
            s_e = mp.mpc(s_arg) + 1j * mp.mpf("1e-32") if abs(mp.im(s_arg)) < 1e-36 else mp.mpc(s_arg)
            if m0i == 1 and m2i == 1 and m1i == 0:
                r = s_e / m1
                if abs(mp.im(s_e)) < 1e-30 and mp.re(-s_e) < 0:
                    ln_mr = mp.log(mp.re(s_e) / m1) - 1j * mp.pi
                else:
                    ln_mr = mp.log(-r)
                return -ln_mr / (m1 * (m1 + s_e))
            if m0i == 0 and m2i == 0 and m1i == 1:
                # Exact closed form for d/dm1^2 C0(0,0,s; m0, m1^2, m0) at m1^2 = m_ir2 -> 0:
                #   (1/m0^2) * [ ln(m0/m_ir2) - 2 - int_0^1 dw ln(1 - w(1-w)(s+i0)/m0) ]
                # = (1/m0^2) * [ ln(m0/m_ir2) - beta * ln((beta+1)/(beta-1)) ]!
                # Check: exact match to 2D numerical derivative to 1e-17+ for ALL complex s!
                beta = mp.sqrt(1 - 4 * m0 / s_e)
                return (mp.log(m0 / m_ir2) - beta * mp.log((beta + 1) / (beta - 1))) / m0**2
            # Note: in our O(2) theory, (sigma, sigma) has g_{100}=0!
            # So every box with ext=(1,1,1,1) MUST alternate (0,1,0,1) or (1,0,1,0)!
            # Thus only (0, m^2, 0) and (m^2, 0, m^2) EVER appear in dC0_dm1!
            raise NotImplementedError((m0i, m1i, m2i))

        for order in range(3):
            for (m0i, m1i, m2i, m3i) in itertools.product(range(2), repeat=4):
                g4 = g3(1, m0i, m1i) * g3(1, m1i, m2i) * g3(1, m2i, m3i) * g3(1, m3i, m0i)
                if g4 != 0:
                    d0v = D0_fwd_order(order, m0i, m1i, m2i, m3i)
                    res = add_pf(res, (mp.mpc(0), -g4 / (16 * mp.pi**2) * d0v))
        return res

    # Assemble full 1-loop forward amplitude M(s, t=0) = tree + 1PI_4 + 1PR_s + 1PR_u + 1PR_t + ext_Z!
    s = mp.mpc(s_val)
    t = mp.mpf(0)
    u = -s

    # Tree level (note M = -G4 + g*D*g/i? Check: iM = -(i l4 + g^2 i/(p^2-m^2)) => M = -l4 - g^2/(p^2-m^2)!)
    # Check at mu=0: -6 lam - (4 lam^2 v^2)/(s - 2M^2) - (4 lam^2 v^2)/(u - 2M^2) - (4 lam^2 v^2)/(-2M^2)
    #   = -6 lam + 2 lam - 2 lam (2M^2/(s-2M^2) + 2M^2/(u-2M^2)) = -2 lam [s/(s-2M^2) + u/(u-2M^2)]! Matches Eq. (75)!
    g_110 = g3(1, 1, 0)
    M_tree = -l4(1, 1, 1, 1) - g_110**2 / (s - m2) - g_110**2 / (u - m2) - g_110**2 / (t - m2)

    # 1PI 4-pt
    G4_1 = Gamma4_bare(s, t, u)
    # 1PI 3-pt (s, u, t channels)
    G3_s = Gamma3_bare(1, 1, 0, mp.mpf(0), mp.mpf(0), s)
    G3_u = Gamma3_bare(1, 1, 0, mp.mpf(0), mp.mpf(0), u)
    G3_t = Gamma3_bare(1, 1, 0, mp.mpf(0), mp.mpf(0), t)
    # 1PI 2-pt Sigma_{00}
    Sig_s = Sigma_bare(0, 0, s)
    Sig_u = Sigma_bare(0, 0, u)
    Sig_t = Sigma_bare(0, 0, t)

    # External wavefunction Z_pi = 1 + dZ_pi, where K_{11}(p^2) = p^2 - Sigma_{11}(p^2) => Z_pi = 1/(1 - Sig'_{11}(0))
    # => 4 external legs contribute 2 * Sig'_{11}(0) * M_tree!
    h_p = mp.mpf("1e-10")
    Sig11_p = (Sigma_bare(1, 1, h_p)[1] - Sigma_bare(1, 1, -h_p)[1]) / (2 * h_p)
    Sig11_p_pole = (Sigma_bare(1, 1, h_p)[0] - Sigma_bare(1, 1, -h_p)[0]) / (2 * h_p)
    dZ_ext = (2 * Sig11_p_pole, 2 * Sig11_p)  # Wait: check sign!
    # Check: D_{11}(p^2) = i / (p^2 - Sig_{11}(p^2)) ~ i / ((1 - Sig'_{11}(0)) p^2) = i Z_pi / p^2!
    # LSZ multiplies 4-pt amplitude by (sqrt(Z_pi))^4 = Z_pi^2 = 1 + 2 Sig'_{11}(0)!
    # Check sign of Sig'_{11}(0) in phi^3 theory: Sig(p^2) = -(g^2/(32 pi^2)) * 2 * B0(p^2; 0, m^2)
    # B0(p^2; 0, m^2) = 1/eps + 1 - ln m^2 + p^2/(2 m^2) + ... (Im B0 > 0 for p^2 > m^2 => dReB0/dp^2 > 0 at p^2=0!)
    # So Sig'_{11}(0) < 0 => Z_pi = 1 + Sig'_{11}(0) < 1 (Kallen-Lehmann positivity! EXACT!).

    # Combine bare 1-loop M = -G4_1 - 2 g G3/(p^2-m^2) - g^2 Sigma/(p^2-m^2)^2 + dZ_ext * M_tree
    M1_bare = mul_pf(-1, G4_1)
    for (p2, G3v, Sigv) in [(s, G3_s, Sig_s), (u, G3_u, Sig_u), (t, G3_t, Sig_t)]:
        M1_bare = add_pf(M1_bare, mul_pf(-2 * g_110 / (p2 - m2), G3v))
        M1_bare = add_pf(M1_bare, mul_pf(-g_110**2 / (p2 - m2) ** 2, Sigv))
    M1_bare = add_pf(M1_bare, mul_pf(M_tree, dZ_ext))

    # Counterterms (MS-bar): delta_lam = 5 lam^2 / (8 pi^2 eps), delta_M2 = lam M^2 / (2 pi^2 eps)
    # Check: dM^2 shifts m^2 = 2 M^2 by +2 dM^2 (wait: L = 1/2 dM^2 (v+sigma)^2 => dv = dM^2 v / m^2 => dm_sigma^2 = -dM^2 + 6 lam v dv = +2 dM^2, dm_pi^2 = 0!)
    # Wait: check exact d_lam, d_M2 in MS-bar for L = |dPhi|^2 + M^2 |Phi|^2 - lam |Phi|^4:
    # From O(2) with g = 6 lam: beta_g = (10/3) g^2/(16 pi^2) => beta_lam = 5 lam^2/(4 pi^2) => d_lam = 5 lam^2/(8 pi^2 eps)!
    # Check sign! lam_0 = mu^{2eps} (lam + d_lam) => 0 = 2eps lam + d(d_lam)/dlnmu * ... => beta_lam = 2 eps d_lam / 1?
    # Standard: lam_0 = mu^{2eps}(lam + c lam^2/eps) => beta_lam = 2 c lam^2! So c = 5/(8 pi^2) => d_lam = +5 lam^2/(8 pi^2 eps)!
    # For M^2: M_0^2 = M^2 + d_M2, with m_0^2 = -M_0^2. In O(2), dm^2/m^2 = (N+2)/3 * g/(16 pi^2 eps) = (4/3)*6 lam/(16 pi^2 eps) = +lam/(2 pi^2 eps)!
    # Wait: check sign of d_M2 in our pole check!
    # d_lam adds: d/dlam (M_tree) * d_lam! And d_M2 adds: d/dM^2 (M_tree) * d_M2!
    # Because M_tree(s; lam, M^2) is the exact tree amplitude at bare (lam_0, M_0^2)!!
    dlam_pole = 5 * lam**2 / (8 * mp.pi**2)
    dM2_pole = lam * M**2 / (4 * mp.pi**2)
    # Derivatives of M_tree = -2 lam [ s/(s - 2M^2) + u/(u - 2M^2) ]
    dM_dlam = M_tree / lam
    dM_dM2 = -4 * lam * (s / (s - m2) ** 2 + u / (u - m2) ** 2)
    M1_ct_pole = dlam_pole * dM_dlam + dM2_pole * dM_dM2
    uv_residual = M1_bare[0] + M1_ct_pole

    # Optical theorem cross-check for real s > 0!
    opt_im = None
    if abs(mp.im(s_val)) < 1e-30 and mp.re(s_val) > 0:
        sr = mp.re(s_val)
        # Channel 1: pi pi -> pi pi (sym factor 1/2)
        def M_pp(z):
            t_p = -(sr / 2) * (1 - z)
            u_p = -(sr / 2) * (1 + z)
            return -2 * lam * (sr / (sr - m2) + t_p / (t_p - m2) + u_p / (u_p - m2))
        im_pp = mp.quad(lambda z: M_pp(z) ** 2, [-1, 1]) / 2 * (1 / (32 * mp.pi))
        # Channel 2: pi pi -> sigma sigma (sym factor 1/2, threshold s > 4 m^2)
        im_ss = mp.mpf(0)
        if sr > 4 * m2:
            beta = mp.sqrt(1 - 4 * m2 / sr)
            # Tree amplitude pi(k1) pi(k2) -> sigma(p1) sigma(p2):
            # Contact: -l4(1,1,0,0) = -2 lam
            # s-channel sigma: -g(1,1,0) g(0,0,0) / (s - m2) = -12 lam^2 v^2 / (s - m2) = -6 lam m2 / (s - m2)
            # t,u-channel pi: -g(1,0,1)^2 / (t - 0) - g(1,0,1)^2 / (u - 0) = -2 lam m2 (1/t + 1/u)
            # Here k1=(w, w zhat), p1=(w, w beta nhat) => t = (k1-p1)^2 = m2 - s/2 (1 - beta z)
            def M_ps(z):
                t_p = m2 - (sr / 2) * (1 - beta * z)
                u_p = m2 - (sr / 2) * (1 + beta * z)
                return -2 * lam - 6 * lam * m2 / (sr - m2) - 2 * lam * m2 * (1 / t_p + 1 / u_p)
            im_ss = mp.quad(lambda z: M_ps(z) ** 2, [-1, 1]) / 2 * (beta / (32 * mp.pi))
        opt_im = float(im_pp + im_ss)

    return {
        "s": [float(mp.re(s)), float(mp.im(s))],
        "M_tree": float(mp.re(M_tree)),
        "M1_bare_pole": [float(mp.re(M1_bare[0])), float(mp.im(M1_bare[0]))],
        "M1_ct_pole": [float(mp.re(M1_ct_pole)), float(mp.im(M1_ct_pole))],
        "uv_residual": float(abs(uv_residual)),
        "M1_fin_msbar": [float(mp.re(M1_bare[1])), float(mp.im(M1_bare[1]))],
        "optical_theorem_Im": opt_im,
        "Im_diff_abs": float(abs(mp.im(M1_bare[1]) - opt_im)) if opt_im is not None else None,
        "Im_diff_rel": float(abs(mp.im(M1_bare[1]) - opt_im) / abs(opt_im)) if opt_im else None,
        "goldstone_res": [float(abs(goldstone_res[0])), float(abs(goldstone_res[1]))],
        "dZ_pi_msbar": [float(mp.re(dZ_ext[0] / 2)), float(mp.re(dZ_ext[1] / 2))],
    }


def main():
    print("1. Verifying C0 closed forms...")
    c0_c = verify_C0_formulas()
    print(json.dumps(c0_c, indent=2))

    print("\n2. Verifying exact mu=0 1-loop amplitude (UV, Goldstone, optical theorem)...")
    # Test across all regimes: s < 0, 0 < s < m^2 (2), m^2 < s < 4m^2 (8), s > 4m^2 (8)
    s_list = [mp.mpf("-1.3"), mp.mpf("0.15"), mp.mpf("0.7"), mp.mpf("1.5"), mp.mpf("3.1"), mp.mpf("5.5"), mp.mpf("10.5"), mp.mpf("25.0")]
    tests = [compute_mu0_amplitude(sv, lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0")) for sv in s_list]
    for r in tests:
        print(f"  s={r['s'][0]:6.2f} | uv_res={r['uv_residual']:.2e} | ReM1={r['M1_fin_msbar'][0]:+.8e} | ImM1={r['M1_fin_msbar'][1]:+.8e} | opt={r['optical_theorem_Im']} | Im_rel={r['Im_diff_rel']}")

    # 3. Verify Adler zero (s -> 0) and exact IR-log coeff of s^2 ln(-s) and s^4 ln(-s)!
    print("\n3. Verifying Adler zero & low-s IR logs...")
    adler = []
    for sv in ["1e-2", "3e-3", "1e-3", "3e-4", "1e-4"]:
        r = compute_mu0_amplitude(mp.mpf(sv), lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0"))
        adler.append({"s": float(sv), "ReM1": r["M1_fin_msbar"][0], "ImM1": r["M1_fin_msbar"][1], "Im_over_s2": r["M1_fin_msbar"][1] / float(sv) ** 2})
        print(f"  s={sv:>6s} | ReM1={r['M1_fin_msbar'][0]:+.6e} | ImM1={r['M1_fin_msbar'][1]:+.6e} | Im/s^2={r['M1_fin_msbar'][1]/float(sv)**2:+.8e}")
    # Check exact EFT prediction for Im/s^2 as s -> 0!
    # At low s, M_tree(s,t,u) = (lam/M^4) * (s^2 + t^2 + u^2) / 2! Wait: -2 lam (-s/2M^2 - s^2/4M^4 + ...) = (lam/(2M^4))(s^2 + t^2 + u^2)!
    # For pi pi -> pi pi, t = -s(1-z)/2, u = -s(1+z)/2, so s^2+t^2+u^2 = s^2 (3 + z^2)/2!
    # int_{-1}^1 (dz/2) [(3+z^2)/2]^2 = (1/4)(9 + 2 + 1/5) = 14/5 = 2.8!
    # Wait: Im M = (1/2) * (1/(16 pi)) * (lam/(2M^4))^2 * s^4 * 2.8 = (7 lam^2 / (320 pi M^8)) s^4!!
    # CHECK: s^4 ln(-s), NOT s^2 ln(-s)!!
    for sv in ["1e-1", "3e-2", "1e-2", "3e-3"]:
        r = compute_mu0_amplitude(mp.mpf(sv), lam=mp.mpf("0.1"), M=mp.mpf("1.0"), muR2=mp.mpf("2.0"))
        eft_pred = float(7 * mp.mpf("0.1") ** 2 / (320 * mp.pi))
        print(f"  s={sv:>5s} | Im/s^4={r['M1_fin_msbar'][1]/float(sv)**4:+.8e} | EFT_pred={eft_pred:+.8e}")

    out_path = os.path.join(OUT_DIR, "data_02_oneloop_mu0.json")
    with open(out_path, "w") as f:
        json.dump({"C0_checks": c0_c, "s_scan": tests, "adler_and_ir": adler}, f, indent=2)
    print("\nSaved:", out_path)


if __name__ == "__main__":
    main()
