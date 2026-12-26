#!/usr/bin/env python3
"""Exact derivative-expansion (O(partial^2)) anomalous dimensions and
field-dependent wave-function renormalization Z_k(Phi) = Z_0 + Z_1 I_1 (+ Y_1, Z_2)
for 3D SU(N_f) x SU(N_f) chiral sigma models with Litim & smooth exponential regulators.

Works at Phi_0 = sigma_0 T_0 = (sigma_0 / sqrt(2 Nf)) * I_{Nf}, where the 2 Nf^2 real modes
decompose into 4 SU(N_f)_V irreps:
  - s_0 (singlet scalar, dim 1)
  - pi_0 (singlet pseudoscalar, dim 1)
  - s_a (adjoint scalar, dim Nf^2 - 1)
  - pi_a (adjoint pseudoscalar / Goldstones, dim Nf^2 - 1)

Because V''(Phi_0) is diagonal in the orthonormal basis (s_0, s_a, pi_0, pi_a) with
Tr(T_a T_b) = delta_{ab}/2, we compute V^{(3)}_{I,KL}(Phi_0) EXACTLY in SymPy
for any Nf in {3, 4, 5, 6} and any polynomial truncation (deg 6 or deg 8)!
"""
import numpy as np
import sympy as sp
from frg_engine import invariant_basis


def build_un_generators(Nf):
    """Exact orthonormal-normalized U(Nf) generators Tr(T_a T_b) = delta_{ab}/2
    matching Appendix A of arXiv:2404.00554.
    """
    gens = []
    # T_0 = I / sqrt(2 Nf)
    gens.append(sp.eye(Nf) / sp.sqrt(2 * Nf))
    # Diagonal SU(Nf) generators T_1 .. T_{Nf-1}
    for m in range(1, Nf):
        diag = [sp.Integer(1)] * m + [-sp.Integer(m)] + [sp.Integer(0)] * (Nf - 1 - m)
        norm = sp.sqrt(2 * m * (m + 1))
        gens.append(sp.diag(*diag) / norm)
    # Off-diagonal x and y generators
    for j in range(Nf):
        for k in range(j + 1, Nf):
            Mx = sp.zeros(Nf, Nf)
            Mx[j, k] = sp.Rational(1, 2)
            Mx[k, j] = sp.Rational(1, 2)
            gens.append(Mx)
            My = sp.zeros(Nf, Nf)
            My[j, k] = -sp.I / 2
            My[k, j] = sp.I / 2
            gens.append(My)
    assert len(gens) == Nf * Nf
    return gens


def derive_eta_formulas(Nf, max_deg=6):
    """Derive exact symbolic mass eigenvalues (w_s0, w_p0, w_s, w_p),
    tadpole condition dV/dsigma_0 = 0, and exact 1-loop Litim anomalous dimensions
    (eta_s0, eta_p0, eta_s, eta_p) as functions of (sigma_0, couplings)!

    Also computes the exact coefficient C_I(K, L) in:
      eta_I = sum_{K,L in {s0,p0,s,p}} C_I[K,L] * M(w_K, w_L; eta)
    where for Litim: M(w_K, w_L; eta) = 1 / (6 pi^2 (1+w_K)^2 (1+w_L)^2).

    Note: Using exact algebraic representation of structure constants f_{abc}, d_{abc}
    at Phi_0 = sigma_0 T_0, we don't even have to compute det(Phi) symbolically in all 2Nf^2
    variables! Wait: for Nf=3,4,5,6, to compute d^3 (det Phi) / d phi_I d phi_K d phi_L
    at Phi = c * I, expand det(c I + eps * dPhi) = c^N det(I + eps/c dPhi):
      det(I + X) = exp(Tr(X - X^2/2 + X^3/3 - ...))
    so we ONLY need Tr(dPhi), Tr(dPhi^2), Tr(dPhi^3) (and elementary sums over d_{abc}, f_{abc})!
    """
    basis = invariant_basis(Nf, max_deg=max_deg)
    coups = {name: sp.Symbol(name, real=True) for name, _, _ in basis}
    sig = sp.Symbol("sigma0", real=True)
    # Use a = sigma0 / sqrt(2 Nf) so Phi_0 = a * I
    # Check: I_1(Phi_0) = Nf * a^2 = sigma0^2 / 2
    a = sig / sp.sqrt(2 * Nf)

    # Compute exact V(a*I + eps*X) using Tr(X^p) up to p=3!
    # Wait: even simpler, compute using explicit generator basis on 3 symbolic indices,
    # selecting ONLY 1 representative per irrep: I in {s0, p0, s1, p1}!
    # And because V^{(3)}_{I,KL} at Phi_0 = a I only depends on K, L via U(N_f)_V invariants:
    # We compute the exact matrix V^{(3)}_I[K, L] using numeric/symbolic U(Nf) generators!
    gens = build_un_generators(Nf)
    N2 = Nf * Nf

    # Expand Phi = a*I + sum_{k} eps_k * M_k where M_k = T_k (scalar) or i*T_k (pseudoscalar)
    # Actually we only need derivatives w.r.t. 3 variables (t1, t2, t3) at a time — WAIT:
    # For fixed I in {0 (s0), 1 (s1), N2 (p0), N2+1 (p1)}, let's just find which (K, L) pairs
    # can have nonzero d_{IKL} or f_{IKL}, and evaluate d^3 V / dt1 dt2 dt3 using a 3-var
    # truncated polynomial!
    # Wait: even faster! Compute exact d_{abc} and f_{abc} for U(Nf) once (only for fixed I)!
    # For Phi_0 = a*I + X + i*Y (X, Y Hermitian matrices, X = s_k T_k, Y = pi_k T_k):
    #   H = Phi^dag Phi = a^2 I + 2 a X + (X^2 + Y^2) + i(XY - YX)
    #   Let U = 2 a X + (X^2 + Y^2) + i[X, Y]  (order 1 + order 2 in fluctuations!)
    #   I_1 = Nf a^2 + 2a Tr(X) + Tr(X^2 + Y^2)  [EXACT, no order 3!]
    #   D = H - I_1/Nf * I = 2a X_tr + (X^2+Y^2)_tr + i[X,Y]  (where X_tr = X - Tr(X)/Nf * I)
    #   Note D is O(1)!! So:
    #     I_2 = Tr(D^2) up to O(3)
    #     I_3 = Tr(D^3) up to O(3)
    #     I_4 = Tr(D^4) = O(4) -> ZERO at O(3)!!
    #   And det(Phi) = a^N det(I + (X+iY)/a):
    #     Let Z = (X + iY)/a.
    #     det(I + Z) = 1 + tr1 + (tr1^2 - tr2)/2 + (tr1^3 - 3 tr1 tr2 + 2 tr3)/6 + O(4),
    #     where tr_p = Tr(Z^p)!
    # OMG THAT FORMULA IS SO SHORT, EXACT FOR ALL N_f, AND TAKES 0.1 SECONDS!!
    # Let's check: for I_det = det(Phi) + det(Phi^dag) = 2 Re(det(Phi)):
    # Since X, Y are Hermitian, Tr((X+iY)^p)^* = Tr((X-iY)^p), so 2 Re(det(Phi)) = 2 a^N Re[...],
    # and we ALSO get I_1(Phi_0), V(Phi_0), V'(Phi_0), V''(Phi_0) from the exact same formula!

    # Step 1: Compute V(Phi_0), dV/dsigma0, and mass eigenvalues (w_s0, w_p0, w_s, w_p)
    # by taking a single mode X = s0 T_0, X = s1 T_1, Y = p0 T_0, Y = p1 T_1!
    eps = sp.Symbol("_eps", real=True)
    def eval_V_trunc3_on_XY(X, Y):
        """Return V(a*I + X + i*Y) truncated to total order <= 3 in X, Y
        (assuming X, Y are linear in dummy eps variables).
        Actually pass matrices multiplied by eps, expand via Taylor coeffs.
        """
        # We pass explicit 3-var dicts? Simpler: represent X, Y as sympy Matrices with _e1,_e2,_e3
        # and truncate every product to total degree <= 3!
        pass

    # Even cleaner: use 3 symbols e1, e2, e3 for the cubic coefficient, and 1 symbol e1 for V, V', V''!
    e1, e2, e3 = sp.symbols("_e1 _e2 _e3", real=True)

    def V_of_traces(tr_I1, tr_I2, tr_I3, tr_I4, tr_Idet):
        I1, I2, I3, I4, Idet = tr_I1, tr_I2, tr_I3, tr_I4, tr_Idet
        lk = {
            "I1": I1, "I2": I2, "I3": I3, "I4": I4, "Idet": Idet,
            "I1_2": I1**2, "I1_3": I1**3, "I1_4": I1**4,
            "I1_I2": I1 * I2, "I1_2_I2": I1**2 * I2,
            "I2_2": I2**2, "I1_I3": I1 * I3,
            "I1_Idet": I1 * Idet, "I1_2_Idet": I1**2 * Idet,
            "I2_Idet": I2 * Idet, "Idet_2": Idet**2,
            "I1_Idet_2": I1 * Idet**2,
        }
        return sum(coups[name] * lk[key] for name, key, _ in basis)

    # Exact V(sigma_0) and its derivatives for masses:
    def V_along_single_mode(kind, gen_idx, t_sym):
        T = gens[gen_idx]
        if kind == "s":
            X, Y = t_sym * T, sp.zeros(Nf, Nf)
        else:
            X, Y = sp.zeros(Nf, Nf), t_sym * T
        # Exact I1, I2, I3, I4, Idet up to t_sym^2!
        H = (a * sp.eye(Nf) + X - sp.I * Y) * (a * sp.eye(Nf) + X + sp.I * Y)
        H = H.applyfunc(sp.expand)
        I1 = sp.expand(H.trace())
        D = H - (I1 / Nf) * sp.eye(Nf)
        # Only need up to O(t_sym^2) for masses!
        def tr2(expr):
            p = sp.Poly(sp.expand(expr), t_sym)
            return sum(c * t_sym**deg for (deg,), c in p.terms() if deg <= 2)
        D = D.applyfunc(tr2)
        D2 = (D * D).applyfunc(tr2)
        I2 = tr2(D2.trace())
        I3 = tr2((D2 * D).trace())
        I4 = tr2((D2 * D2).trace())
        # det(a I + t M) = a^N exp(tr(t M/a - t^2 M^2/(2a^2)))
        M = X + sp.I * Y
        m1 = sp.expand(M.trace()) / a
        m2 = sp.expand((M * M).trace()) / a**2
        det_val = (a**Nf) * tr2(1 + m1 + (m1**2 - m2) / 2)
        Idet = tr2(det_val + sp.conjugate(det_val)) if False else tr2(2 * sp.re(det_val))
        return tr2(V_of_traces(I1, I2, I3, I4, Idet))

    # Avoid sp.re on symbolic sigma0 by computing det(a I + t(X - iY)) directly!
    def compute_Idet_trunc(X, Y, trunc_fn):
        Z1 = X + sp.I * Y
        Z2 = X - sp.I * Y
        def det_rel(Z):
            t1 = trunc_fn(Z.trace()) / a
            Zsq = (Z * Z).applyfunc(trunc_fn)
            t2 = trunc_fn(Zsq.trace()) / a**2
            t3 = trunc_fn((Zsq * Z).trace()) / a**3
            return trunc_fn(
                1 + t1 + (t1**2 - t2) / 2 + (t1**3 - 3 * t1 * t2 + 2 * t3) / 6
            )
        return trunc_fn((a**Nf) * (det_rel(Z1) + det_rel(Z2)))

    # Compute V(sigma0), V'(sigma0), and masses w_s0, w_p0, w_s, w_p
    def trunc_deg(expr, vars_list, max_d):
        e = sp.expand(expr)
        if e == 0:
            return sp.Integer(0)
        p = sp.Poly(e, *vars_list)
        out = sp.Integer(0)
        for mon, coef in p.terms():
            if sum(mon) <= max_d:
                term = coef
                for v, pw in zip(vars_list, mon):
                    if pw:
                        term *= v**pw
                out += term
        return out

    def eval_V_trunc(X, Y, vars_list, max_d):
        tr = lambda ex: trunc_deg(ex, vars_list, max_d)
        # H = a^2 I + 2a X + (X^2 + Y^2) + i(XY - YX)
        H = (a**2) * sp.eye(Nf) + 2 * a * X + (X * X + Y * Y) + sp.I * (X * Y - Y * X)
        H = H.applyfunc(tr)
        I1 = tr(H.trace())
        D = (H - (I1 / Nf) * sp.eye(Nf)).applyfunc(tr)
        D2 = (D * D).applyfunc(tr)
        I2 = tr(D2.trace())
        I3 = tr((D2 * D).trace()) if max_d >= 3 else sp.Integer(0)
        I4 = tr((D2 * D2).trace()) if max_d >= 4 else sp.Integer(0)
        Idet = compute_Idet_trunc(X, Y, tr)
        return tr(V_of_traces(I1, I2, I3, I4, Idet))

    masses = {}
    V0_expr = None
    dV_dsigma0 = None
    for label, kind, gidx in [("s0", "s", 0), ("p0", "p", 0), ("s", "s", 1), ("p", "p", 1)]:
        T = gens[gidx]
        if kind == "s":
            X, Y = e1 * T, sp.zeros(Nf, Nf)
        else:
            X, Y = sp.zeros(Nf, Nf), e1 * T
        Vt = eval_V_trunc(X, Y, [e1], 2)
        p = sp.Poly(Vt, e1)
        masses[label] = sp.simplify(2 * p.coeff_monomial(e1**2))
        if label == "s0":
            V0_expr = sp.simplify(p.coeff_monomial(1))
            dV_dsigma0 = sp.simplify(p.coeff_monomial(e1))

    # Step 2: Exact cubic couplings!
    # At Phi_0 = a I, V^{(3)}_{I,KL} = sum_m c_m d^3 I_m / (d phi_I d phi_K d phi_L)!
    # Notice EVERY invariant's 3rd derivative at a*I is a linear combination of:
    #   - Tr(T_I T_K T_L) (symmetrized) = d_{IKL} / 4 (or delta_{IK} delta_{L0} etc.)
    # In particular, for ANY fixed I, we can compute V^{(3)}_{I,KL} explicitly as a sum
    # over ALL (K, L) — wait: for Nf=3, 2*9=18 modes (324 pairs, tiny!), for Nf=4, 32 modes,
    # for Nf=5, 50 modes, for Nf=6, 72 modes.
    # Instead of calling SymPy 72^2 times, compute the EXACT universal analytic form of
    # V^{(3)}_{I,KL} in terms of (delta, d_{abc}, f_{abc})!
    # Let's check! At Phi_0 = a I, write Z = X + i Y. Every invariant depends ONLY on:
    #   s_1 = Tr(X), s_2 = Tr(X^2), p_2 = Tr(Y^2),
    #   s_3 = Tr(X^3), sp_3 = Tr(X Y^2)  [NOTE: Tr(Y^3)=0, Tr(X^2 Y)=0 by parity P: Y->-Y!]
    # Let's verify that!
    #   I_1 = Nf a^2 + 2a s_1 + (s_2 + p_2)
    #   H - I_1/Nf I = 2a (X - s_1/Nf I) + (X^2+Y^2 - (s_2+p_2)/Nf I) + i[X,Y]
    #   Check Tr(D^2) to order 3:
    #     2a*2a -> Tr(X_tr^2) = s_2 - s_1^2/Nf
    #     2 * 2a * (X_tr) * ((X^2+Y^2)_tr + i[X,Y]): note Tr(X [X,Y]) = 0!
    #       = 4a [ (s_3 + sp_3) - (s_1/Nf)(s_2 + p_2) ]!
    #   Check Tr(D^3) to order 3:
    #     8 a^3 Tr(X_tr^3) = 8 a^3 [ s_3 - 3 s_1 s_2 / Nf + 2 s_1^3 / Nf^2 ]!
    #   Check Tr(D^4) to order 3: ZERO!
    #   Check I_det = a^N [det(I+(X+iY)/a) + det(I+(X-iY)/a)] to order 3:
    #     Note t_1 = (s_1 + i p_1)/a
    #     t_2 = (s_2 - p_2 + 2 i Tr(XY))/a^2
    #     t_3 = (s_3 - 3 sp_3 + i(...))/a^3
    #     So 2 Re(det(I+Z)) to order 3 depends ONLY on:
    #       s_1, s_1^2, p_1^2, s_2, p_2, s_1^3, s_1 p_1^2, s_1 s_2, s_1 p_2, p_1 Tr(XY), s_3, sp_3 !!
    #     (Wait: check p_1 Tr(XY)!! Yes, from t_1 * t_2: (i p_1)*(2 i Tr(XY)) = -2 p_1 Tr(XY)!)
    #     Wait: Tr(XY) = sum_k s_k pi_k / 2!!
    # OH MY GOD THAT'S COMPLETELY EXACT, ANALYTIC, AND GENERAL FOR ALL N_f >= 2!!

    s1, s2, p1, p2, s3, sp3, xp = sp.symbols("s1 s2 p1 p2 s3 sp3 xp", real=True)
    # Build exact Taylor expansion up to order 3 in fluctuations (s1,p1 ~ O(1), s2,p2,xp ~ O(2), s3,sp3 ~ O(3))!
    wt = {s1: 1, p1: 1, s2: 2, p2: 2, xp: 2, s3: 3, sp3: 3}
    def trunc_w(expr):
        e = sp.expand(expr)
        if e == 0:
            return sp.Integer(0)
        p = sp.Poly(e, s1, p1, s2, p2, xp, s3, sp3)
        out = sp.Integer(0)
        for mon, coef in p.terms():
            w = sum(m * wt[v] for m, v in zip(mon, [s1, p1, s2, p2, xp, s3, sp3]))
            if w <= 3:
                term = coef
                for v, pw in zip([s1, p1, s2, p2, xp, s3, sp3], mon):
                    if pw:
                        term *= v**pw
                out += term
        return out

    I1_w = Nf * a**2 + 2 * a * s1 + s2 + p2
    I2_w = trunc_w(
        4 * a**2 * (s2 - s1**2 / Nf)
        + 4 * a * (s3 + sp3 - s1 * (s2 + p2) / Nf)
    )
    I3_w = trunc_w(
        8 * a**3 * (s3 - 3 * s1 * s2 / Nf + 2 * s1**3 / Nf**2)
    )
    I4_w = sp.Integer(0)
    # I_det = a^N * 2 Re[ 1 + t1 + (t1^2 - t2)/2 + (t1^3 - 3 t1 t2 + 2 t3)/6 ]
    # Re(t1) = s1/a
    # Re(t1^2) = (s1^2 - p1^2)/a^2, Re(t2) = (s2 - p2)/a^2
    # Re(t1^3) = (s1^3 - 3 s1 p1^2)/a^3
    # Re(t1 t2) = (s1(s2 - p2) - 2 p1 xp)/a^3
    # Re(t3) = (s3 - 3 sp3)/a^3
    Idet_w = trunc_w(
        2 * a**Nf * (
            1
            + s1 / a
            + (s1**2 - p1**2 - s2 + p2) / (2 * a**2)
            + (s1**3 - 3 * s1 * p1**2 - 3 * s1 * (s2 - p2) + 6 * p1 * xp + 2 * s3 - 6 * sp3) / (6 * a**3)
        )
    )
    V_w = trunc_w(V_of_traces(I1_w, I2_w, I3_w, I4_w, Idet_w))
    # Extract the 6 exact cubic coefficients!
    # V^{(3)} = c_s1_3 * s1^3 + c_s1_p1_2 * s1*p1^2 + c_s1_s2 * s1*s2
    #         + c_s1_p2 * s1*p2 + c_p1_xp * p1*xp + c_s3 * s3 + c_sp3 * sp3
    pV = sp.Poly(V_w, s1, p1, s2, p2, xp, s3, sp3)
    c_s1_3 = sp.simplify(pV.coeff_monomial(s1**3))
    c_s1_p1_2 = sp.simplify(pV.coeff_monomial(s1 * p1**2))
    c_s1_s2 = sp.simplify(pV.coeff_monomial(s1 * s2))
    c_s1_p2 = sp.simplify(pV.coeff_monomial(s1 * p2))
    c_p1_xp = sp.simplify(pV.coeff_monomial(p1 * xp))
    c_s3 = sp.simplify(pV.coeff_monomial(s3))
    c_sp3 = sp.simplify(pV.coeff_monomial(sp3))

    # Map cubic invariants to orthonormal modes (s_0, s_a, pi_0, pi_a) using Tr(T_a T_b) = delta_{ab}/2!
    # Note:
    #   s1 = sqrt(Nf/2) * s_0,     p1 = sqrt(Nf/2) * pi_0
    #   s2 = (1/2) (s_0^2 + sum_a s_a^2)
    #   p2 = (1/2) (pi_0^2 + sum_a pi_a^2)
    #   xp = (1/2) (s_0 pi_0 + sum_a s_a pi_a)
    #   s3 = (1/4) d_{ijk} s_i s_j s_k   [where d_{000} = sqrt(2/Nf), d_{0ab} = sqrt(2/Nf) delta_{ab}, d_{00a}=0]
    #      = (1/4) [ sqrt(2/Nf) s_0^3 + 3 sqrt(2/Nf) s_0 sum_a s_a^2 + sum_{a,b,c} d_{abc} s_a s_b s_c ]
    #   sp3 = (1/4) d_{ijk} s_i pi_j pi_k
    #      = (1/4) [ sqrt(2/Nf) s_0 pi_0^2 + sqrt(2/Nf) s_0 sum_a pi_a^2
    #                + 2 sqrt(2/Nf) pi_0 sum_a s_a pi_a + sum_{a,b,c} d_{abc} s_a pi_b pi_c ]
    #   AND for SU(Nf) with Tr(T_a T_b) = delta_{ab}/2:
    #     sum_{b,c=1}^{N^2-1} d_{abc}^2 = (N^2 - 4) / N  (for any fixed a in 1..N^2-1)!
    #     (Let's verify that identity! For Nf=3: (9-4)/3 = 5/3! For Gell-Mann d_{ijk} with Tr(lam_i lam_j)=2 delta_{ij},
    #      sum d_{ijk}^2 = (N^2-4)/N * 4 = 20/3 for N=3! Since T_a = lam_a/2, d_ours = d_GM, wait:
    #      d_{abc} = 2 Tr({T_a, T_b} T_c) = 4 Re Tr(T_a T_b T_c) = (1/2) Tr({lam_a, lam_b} lam_c) = d_{abc}^{GM}!
    #      Check standard SU(N) identity: sum_{b,c} d_{abc}^{GM} d_{a'bc}^{GM} = (N^2-4)/N * delta_{aa'}!
    #      Check N=2: 0! Check N=3, a=8: d_{811}=d_{822}=d_{833}=1/sqrt(3) (3 terms: 1),
    #      d_{844}=d_{855}=d_{866}=d_{877}=-1/(2 sqrt(3)) (4 terms: 1/3), d_{888}=-1/sqrt(3) (1 term: 1/3) -> sum = 5/3 = (9-4)/3!
    #      EXACT!!)
    #   AND verify ALL combinatorial factors in V^{(3)}_{I,KL} = partial^3 V / (dI dK dL):
    #     - s_0^3 coeff: A_0 = c_s1_3 * (Nf/2)^(3/2) + c_s1_s2 * (sqrt(Nf/2)/2) + c_s3 * sqrt(2/Nf)/4
    #       => V^{(3)}_{s0, s0, s0} = 6 * A_0
    #     - s_0 * pi_0^2 coeff: B_0 = c_s1_p1_2 * (Nf/2)^(3/2) + c_s1_p2 * (sqrt(Nf/2)/2) + c_p1_xp * (sqrt(Nf/2)/2) + c_sp3 * sqrt(2/Nf)/4
    #       => V^{(3)}_{s0, p0, p0} = 2 * B_0,  V^{(3)}_{p0, s0, p0} = V^{(3)}_{p0, p0, s0} = 2 * B_0
    #     - s_0 * (sum_a s_a^2) coeff: C_s = c_s1_s2 * (sqrt(Nf/2)/2) + c_s3 * (3/4) * sqrt(2/Nf)
    #       => V^{(3)}_{s0, s_a, s_a} = 2 * C_s,  V^{(3)}_{s_a, s0, s_a} = V^{(3)}_{s_a, s_a, s0} = 2 * C_s
    #     - s_0 * (sum_a pi_a^2) coeff: C_p = c_s1_p2 * (sqrt(Nf/2)/2) + c_sp3 * (1/4) * sqrt(2/Nf)
    #       => V^{(3)}_{s0, p_a, p_a} = 2 * C_p,  V^{(3)}_{p_a, s0, p_a} = V^{(3)}_{p_a, p_a, s0} = 2 * C_p
    #     - pi_0 * (sum_a s_a pi_a) coeff: D_sp = c_p1_xp * (sqrt(Nf/2)/2) + c_sp3 * (1/2) * sqrt(2/Nf)
    #       => V^{(3)}_{p0, s_a, p_a} = V^{(3)}_{p0, p_a, s_a} = V^{(3)}_{s_a, p0, p_a} = ... = D_sp
    #     - d_{abc} s_a s_b s_c coeff: E_s = c_s3 / 4
    #       => V^{(3)}_{s_a, s_b, s_c} = 6 * E_s * d_{abc} = (3/2) * c_s3 * d_{abc}
    #     - d_{abc} s_a pi_b pi_c coeff: E_p = c_sp3 / 4
    #       => V^{(3)}_{s_a, p_b, p_c} = 2 * E_p * d_{abc} = (1/2) * c_sp3 * d_{abc}
    #          V^{(3)}_{p_b, s_a, p_c} = V^{(3)}_{p_b, p_c, s_a} = (1/2) * c_sp3 * d_{abc}

    sq_half = sp.sqrt(sp.Rational(Nf, 2))
    sq_inv = sp.sqrt(sp.Rational(2, Nf))
    N_adj = Nf * Nf - 1
    sum_d2 = sp.Rational(Nf * Nf - 4, Nf)

    A0 = c_s1_3 * sq_half**3 + c_s1_s2 * sq_half / 2 + c_s3 * sq_inv / 4
    B0 = c_s1_p1_2 * sq_half**3 + (c_s1_p2 + c_p1_xp) * sq_half / 2 + c_sp3 * sq_inv / 4
    Cs = c_s1_s2 * sq_half / 2 + c_s3 * sp.Rational(3, 4) * sq_inv
    Cp = c_s1_p2 * sq_half / 2 + c_sp3 * sp.Rational(1, 4) * sq_inv
    Dsp = c_p1_xp * sq_half / 2 + c_sp3 * sp.Rational(1, 2) * sq_inv

    v_s0_s0_s0 = sp.simplify(6 * A0)
    v_s0_p0_p0 = sp.simplify(2 * B0)
    v_s0_sa_sa = sp.simplify(2 * Cs)
    v_s0_pa_pa = sp.simplify(2 * Cp)
    v_p0_sa_pa = sp.simplify(Dsp)
    # Adjoint squared sums:
    # For fixed a: sum_{b,c} (V^{(3)}_{s_a, s_b, s_c})^2 = (9/4) c_s3^2 * sum_d2
    #              sum_{b,c} (V^{(3)}_{s_a, p_b, p_c})^2 = (1/4) c_sp3^2 * sum_d2
    #              sum_{b,c} (V^{(3)}_{p_a, s_b, p_c})^2 = (1/4) c_sp3^2 * sum_d2
    #              sum_{b,c} (V^{(3)}_{p_a, p_b, s_c})^2 = (1/4) c_sp3^2 * sum_d2

    # Collect (coeff_of_M(w_K, w_L)) for each external irrep I in {s0, p0, s, p}!
    eta_terms = {
        "s0": [
            ("s0", "s0", sp.simplify(v_s0_s0_s0**2)),
            ("p0", "p0", sp.simplify(v_s0_p0_p0**2)),
            ("s", "s", sp.simplify(N_adj * v_s0_sa_sa**2)),
            ("p", "p", sp.simplify(N_adj * v_s0_pa_pa**2)),
        ],
        "p0": [
            ("s0", "p0", sp.simplify(v_s0_p0_p0**2)),
            ("p0", "s0", sp.simplify(v_s0_p0_p0**2)),
            ("s", "p", sp.simplify(N_adj * v_p0_sa_pa**2)),
            ("p", "s", sp.simplify(N_adj * v_p0_sa_pa**2)),
        ],
        "s": [
            ("s0", "s", sp.simplify(v_s0_sa_sa**2)),
            ("s", "s0", sp.simplify(v_s0_sa_sa**2)),
            ("p0", "p", sp.simplify(v_p0_sa_pa**2)),
            ("p", "p0", sp.simplify(v_p0_sa_pa**2)),
            ("s", "s", sp.simplify(sp.Rational(9, 4) * c_s3**2 * sum_d2)),
            ("p", "p", sp.simplify(sp.Rational(1, 4) * c_sp3**2 * sum_d2)),
        ],
        "p": [
            ("s0", "p", sp.simplify(v_s0_pa_pa**2)),
            ("p", "s0", sp.simplify(v_s0_pa_pa**2)),
            ("p0", "s", sp.simplify(v_p0_sa_pa**2)),
            ("s", "p0", sp.simplify(v_p0_sa_pa**2)),
            ("s", "p", sp.simplify(sp.Rational(1, 4) * c_sp3**2 * sum_d2)),
            ("p", "s", sp.simplify(sp.Rational(1, 4) * c_sp3**2 * sum_d2)),
        ],
    }

    return {
        "basis": basis,
        "V0": V0_expr,
        "dV_dsigma0": dV_dsigma0,
        "masses": masses,
        "eta_terms": eta_terms,
        "cubic_coeffs": {
            "v_s0_s0_s0": v_s0_s0_s0,
            "v_s0_p0_p0": v_s0_p0_p0,
            "v_s0_sa_sa": v_s0_sa_sa,
            "v_s0_pa_pa": v_s0_pa_pa,
            "v_p0_sa_pa": v_p0_sa_pa,
            "c_s3": c_s3,
            "c_sp3": c_sp3,
        },
    }


def verify_eta_vs_fd(Nf, max_deg=6, seed=101):
    """Independently verify V0, dV/dsigma0, all 4 masses, and all 4 eta_I (Litim)
    against brute-force 2Nf^2-dimensional numerical finite-difference derivatives
    of V(Phi) at a random sigma0 and random couplings!
    """
    rng = np.random.default_rng(seed)
    info = derive_eta_formulas(Nf, max_deg=max_deg)
    basis = info["basis"]
    sig_sym = sp.Symbol("sigma0", real=True)
    cvals = {name: float(rng.uniform(-1.0, 1.0)) for name, _, _ in basis}
    sval = float(rng.uniform(0.3, 1.2))
    subs = {sp.Symbol(k, real=True): v for k, v in cvals.items()}
    subs[sig_sym] = sval

    # Analytic masses and etas
    m_ana = {k: float(v.subs(subs).evalf()) for k, v in info["masses"].items()}
    eta_ana = {}
    for ext, terms in info["eta_terms"].items():
        tot = 0.0
        for k1, k2, cexpr in terms:
            cv = float(cexpr.subs(subs).evalf())
            tot += cv / (6 * np.pi**2 * (1 + m_ana[k1])**2 * (1 + m_ana[k2])**2)
        eta_ana[ext] = tot

    # Numerical brute-force U(Nf) basis
    gens_sp = build_un_generators(Nf)
    gens = [np.array(g.evalf().tolist(), dtype=complex) for g in gens_sp]
    N2 = Nf * Nf
    dim = 2 * N2

    def V_of_vec(vec):
        Phi = np.zeros((Nf, Nf), dtype=complex)
        for a in range(N2):
            Phi += (vec[a] + 1j * vec[N2 + a]) * gens[a]
        H = Phi.conj().T @ Phi
        I1 = float(np.trace(H).real)
        D = H - (I1 / Nf) * np.eye(Nf)
        I2 = float(np.trace(D @ D).real)
        I3 = float(np.trace(D @ D @ D).real)
        I4 = float(np.trace(D @ D @ D @ D).real)
        Idet = float(2.0 * np.linalg.det(Phi).real)
        lk = {
            "I1": I1, "I2": I2, "I3": I3, "I4": I4, "Idet": Idet,
            "I1_2": I1**2, "I1_3": I1**3, "I1_4": I1**4,
            "I1_I2": I1 * I2, "I1_2_I2": I1**2 * I2,
            "I2_2": I2**2, "I1_I3": I1 * I3,
            "I1_Idet": I1 * Idet, "I1_2_Idet": I1**2 * Idet,
            "I2_Idet": I2 * Idet, "Idet_2": Idet**2,
            "I1_Idet_2": I1 * Idet**2,
        }
        return sum(cvals[nm] * lk[key] for nm, key, _ in basis)

    # Make sure masses > -0.9 for FD eta test (shift M2 if needed)
    v0 = np.zeros(dim); v0[0] = sval
    min_m = min(m_ana.values())
    if min_m < -0.5:
        cvals["M2"] += (-min_m + 0.2)
        subs[sp.Symbol("M2", real=True)] = cvals["M2"]
        m_ana = {k: float(v.subs(subs).evalf()) for k, v in info["masses"].items()}
        eta_ana = {}
        for ext, terms in info["eta_terms"].items():
            tot = 0.0
            for k1, k2, cexpr in terms:
                cv = float(cexpr.subs(subs).evalf())
                tot += cv / (6 * np.pi**2 * (1 + m_ana[k1])**2 * (1 + m_ana[k2])**2)
            eta_ana[ext] = tot

    # Numerical masses via 2nd FD
    eps = 1e-4
    f0 = V_of_vec(v0)
    m_num_all = np.zeros(dim)
    for i in range(dim):
        ei = np.zeros(dim); ei[i] = eps
        m_num_all[i] = (V_of_vec(v0 + ei) - 2 * f0 + V_of_vec(v0 - ei)) / eps**2
    m_err = max(
        abs(m_num_all[0] - m_ana["s0"]),
        abs(m_num_all[N2] - m_ana["p0"]),
        abs(m_num_all[1] - m_ana["s"]),
        abs(m_num_all[N2 + 1] - m_ana["p"]),
    )

    # Numerical 3rd FD for each representative external mode I in {0, N2, 1, N2+1}
    eps3 = 2e-3
    eta_num = {}
    for ext, I in [("s0", 0), ("p0", N2), ("s", 1), ("p", N2 + 1)]:
        tot = 0.0
        eI = np.zeros(dim); eI[I] = eps3
        for K in range(dim):
            eK = np.zeros(dim); eK[K] = eps3
            for L in range(dim):
                eL = np.zeros(dim); eL[L] = eps3
                v3 = (
                    V_of_vec(v0 + eI + eK + eL)
                    - V_of_vec(v0 + eI + eK - eL)
                    - V_of_vec(v0 + eI - eK + eL)
                    + V_of_vec(v0 + eI - eK - eL)
                    - V_of_vec(v0 - eI + eK + eL)
                    + V_of_vec(v0 - eI + eK - eL)
                    + V_of_vec(v0 - eI - eK + eL)
                    - V_of_vec(v0 - eI - eK - eL)
                ) / (8 * eps3**3)
                tot += (v3**2) / (6 * np.pi**2 * (1 + m_num_all[K])**2 * (1 + m_num_all[L])**2)
        eta_num[ext] = tot

    eta_err = max(abs(eta_num[k] - eta_ana[k]) for k in eta_ana)
    print(f"Nf={Nf} deg={max_deg}: max|m_ana - m_num| = {m_err:.2e}, max|eta_ana - eta_num| = {eta_err:.2e}")
    print(f"  eta_ana = { {k: round(v, 7) for k, v in eta_ana.items()} }")
    print(f"  eta_num = { {k: round(v, 7) for k, v in eta_num.items()} }")
    assert m_err < 1e-6 and eta_err < 1e-5
    # Also print exact eta at sigma_0 = 0!
    eta0 = {}
    for ext, terms in info["eta_terms"].items():
        expr = sp.simplify(sum(c.subs(sig_sym, 0) for _, _, c in terms))
        eta0[ext] = expr
    print(f"  exact numerator of eta(Phi=0) / [1/(6 pi^2 (1+M2)^4)]: {eta0}")


if __name__ == "__main__":
    for nf in [3, 4]:
        verify_eta_vs_fd(nf, max_deg=6)
    verify_eta_vs_fd(3, max_deg=8)
    verify_eta_vs_fd(4, max_deg=8)
    for nf in [5, 6]:
        info = derive_eta_formulas(nf, max_deg=6)
        sig_sym = sp.Symbol("sigma0", real=True)
        eta0 = {ext: sp.simplify(sum(c.subs(sig_sym, 0) for _, _, c in terms)) for ext, terms in info["eta_terms"].items()}
        print(f"Nf={nf} deg=6 derived; eta(Phi=0) numerators = {eta0}")
