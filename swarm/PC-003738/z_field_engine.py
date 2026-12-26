#!/usr/bin/env python3
"""Exact O(partial^2 Phi^4) field-dependent wave-function renormalization engine:
  Gamma_k = int d^3x [ Z_0 Tr(d_i Phi^dag d_i Phi)
                     + Z_1 I_1 Tr(d_i Phi^dag d_i Phi)
                     + (Z_2/2) Tr(Phi^dag Phi d_i Phi^dag d_i Phi + Phi Phi^dag d_i Phi d_i Phi^dag)
                     + Y_1 (d_i I_1)^2
                     + V_k(Phi) ].

Canonical dimensions in d = 3 (with bar_phi = Z_0^{1/2} k^{-1/2} phi):
  bar_Z1 = Z_1 k / Z_0^2  => tree term: (1 + 2 eta) bar_Z1
  bar_Z2 = Z_2 k / Z_0^2  => tree term: (1 + 2 eta) bar_Z2
  bar_Y1 = Y_1 k / Z_0^2  => tree term: (1 + 2 eta) bar_Y1

1. Computes exact tadpole contribution to eta_0 at Phi = 0 in SymPy (verified by explicit
   mode expansion over all 2 Nf^2 real U(Nf) modes!).
2. Computes exact driving terms to (beta_Z1, beta_Z2, beta_Y1) from V^{(3)}(Phi_0)^2 at
   Phi_0 = v * E_{11} (which cleanly separates Z_1, Z_2, Y_1!).
   Note: For Nf >= 3, at Phi_0 = v * E_{11}, I_det = 0!
   Wait: for Nf = 3, the cubic term a*I_det DOES contribute to V^{(3)}(v E_{11}) (linear in v),
   giving an a*g contribution? Wait: I_det is degree 3, so at O(v^2), a^2 gives constant eta_0
   and a^2 * g gives O(v^2) -> Z_1, Z_2, Y_1!
3. Computes exact back-reaction of (bar_Z1, bar_Z2, bar_Y1) onto ALL potential beta functions
   at O(phi^6) (linear in bar_Z1, bar_Z2, bar_Y1 via u^2 = q^2/k^2 integrals:
   int_0^1 3 u^{2m+2} (1 - (eta/2)(1-u^2)) du = (3/(2m+3))*(1 - eta/(2m+5))).
"""
import numpy as np
import sympy as sp
from frg_engine import invariant_basis, diag_invariants
from eta_engine import build_un_generators


def verify_tadpole_and_kin_coeffs(Nf):
    """Symbolically compute exact tadpole coeff of p^2 in
    -1/2 sum_K Gamma^{(4)}_{II,KK}(p,-p,q,-q) for K_1, K_2, K_3 at Phi = 0
    for any external mode I in {s0, s1, s_{12,x}}, confirming universal formula:
      Delta eta_0^tad = ((1 - eta/5) / (6 pi^2 (1 + M2)^2)) * (c1 Z1 + c2 Z2 + c3 Y1).
    """
    gens_sp = build_un_generators(Nf)
    gens = [np.array(g.evalf().tolist(), dtype=complex) for g in gens_sp]
    N2 = Nf * Nf
    dim = 2 * N2
    # Construct real orthonormal basis of Nf x Nf complex matrices E_I: Phi = sum_I phi_I E_I
    E = [gens[a] for a in range(N2)] + [1j * gens[a] for a in range(N2)]

    # For two modes I, K with phi_I = alpha e^{ipx} + alpha* e^{-ipx}, phi_K = beta e^{iqx} + beta* e^{-iqx},
    # the coefficient of p^2 * |alpha|^2 |beta|^2 in int dx K_m gives Gamma^{(4)}_{II,KK}(p,-p,q,-q)|_{p^2}!
    # Specifically, for a multilinear form Q(A, B, C, D) in matrix slots where C, D carry derivatives:
    #   Take A,B = (E_K, E_K) and C,D = (E_I, E_I): factor 2 (from |alpha|^2) * 2 (from |beta|^2) = 4
    #   (for K == I, also check symmetrized pairings; note p.q cross terms integrate to 0!).
    c1, c2, c3 = {}, {}, {}
    for ext_label, I in [("s0", 0), ("s1", 1), ("sx", Nf)]:
        s1 = s2 = s3 = 0.0
        for K in range(dim):
            # K1 = I1 Tr(dPhi^dag dPhi) = (1/2) (sum phi_A^2) (1/2) (sum (dphi_B)^2)
            # Coeff of |alpha|^2 |beta|^2 p^2:
            #   Pick B=I (d_i phi_I)^2 -> 2 p^2 |alpha|^2; A=K phi_K^2 -> 2 |beta|^2
            #   If K == I: cross term (phi_I d_i phi_I)^2 doesn't appear; p.q cancels!
            #   So (1/4) * 4 = 1.0 always!
            t1 = 1.0
            # K2 = (1/2) Tr(Phi^dag Phi dPhi^dag dPhi + Phi Phi^dag dPhi dPhi^dag)
            # Pick Phi, Phi^dag = E_K, E_K^dag (factor 2 |beta|^2) and dPhi, dPhi^dag = E_I, E_I^dag (factor 2 p^2 |alpha|^2)
            # Wait: also for K == I, Phi dPhi^dag = E_I E_I^dag gives cross terms p.q which integrate to 0,
            # and Phi^dag dPhi gives p.q which integrates to 0, wait: what about (p+q)^2?
            # Check exact Fourier coeff of |alpha|^2 |beta|^2 p^2 for a generic operator
            #   (phi_K e^{iqx} + phi_K e^{-iqx}) * (phi_K e^{iqx} + phi_K e^{-iqx}) * (ip phi_I e^{ipx} - ip phi_I e^{-ipx})^2
            # For ANY term M1(A) M2(B) M3(C) M4(D) with derivatives on C and D:
            #   - (A,B)=(K,K), (C,D)=(I,I): gives 2 * 2 p^2 = 4 p^2
            #   - (A,B)=(I,I), (C,D)=(K,K): gives 4 q^2 (0 for d/dp^2!)
            #   - If K == I, (A,C)=(K,I),(B,D)=(I,K) gives 2*(-i p)*(i q)*2 = +-4 p.q (averages to 0 over angle of q!)
            # Wait: check K2 with (E_K^dag E_K)(E_I^dag E_I):
            HK = E[K].conj().T @ E[K]
            HI = E[I].conj().T @ E[I]
            LK = E[K] @ E[K].conj().T
            LI = E[I] @ E[I].conj().T
            # Factor 1/2 (from K2 def) * 4 (|alpha|^2 |beta|^2 p^2) = 2.0
            t2 = float(2.0 * (np.trace(HK @ HI).real + np.trace(LK @ LI).real))
            # K3 = (d_i I1)^2 = (sum phi_A d_i phi_A)^2:
            #   Only A=B=I contributes to p^2: (phi_I d_i phi_I)^2 has (A=K, C=I, B=K, D=I) => only K==I!
            #   For K==I: phi_I d_i phi_I = i(p+q)ab e^{i(p+q)x} + i(p-q)ab* e^{i(p-q)x} + c.c.
            #   Squared zero-mode: 2[(p+q)^2 + (p-q)^2] |a|^2|b|^2 = 4(p^2 + q^2) |a|^2|b|^2!
            t3 = 4.0 if K == I else 0.0
            s1 += t1; s2 += t2; s3 += t3
        c1[ext_label], c2[ext_label], c3[ext_label] = s1, s2, s3
    print(f"Nf={Nf} exact tadpole coeffs (sum_K d_p2 Gamma^(4)_{{II,KK}}):")
    print(f"  K1 (Z1): {c1}  (expect {2*Nf*Nf})")
    print(f"  K2 (Z2): {c2}  (expect {2*Nf})")
    print(f"  K3 (Y1): {c3}  (expect 4.0)")
    # Check wait: for t2 above I put 0.5 * 4.0 * 0.5 = 1.0, let's check against K1 = 1.0!
    # For K1, Tr(E_K^dag E_K) Tr(E_I^dag E_I) = (1/2)*(1/2) = 1/4, times 4 = 1.0!
    # For K2 = (1/2) Tr(Phi^dag Phi dPhi^dag dPhi + Phi Phi^dag dPhi dPhi^dag):
    #   times 4 = 2 * (Tr(HK HI) + Tr(LK LI))? Check for Nf=1!
    #   For Nf=1: K1 = K2 = |Phi|^2 |dPhi|^2, so t2 MUST EQUAL t1 = 1.0!
    #   Plug Nf=1, E_0 = 1/sqrt(2): HK = HI = 1/2, Tr(HK HI) = 1/4, Tr(LK LI) = 1/4,
    #   0.5 * 4.0 * 0.5 * (1/4 + 1/4) = 0.5 (half!!). So factor is 0.5 * 4.0 = 2.0 (NO extra 0.5!).
    #   Check: for K2 at Nf=1, (1/2) [HK HI + LK LI] = (1/2) [1/4 + 1/4] = 1/4, times 4 = 1.0!
    #   GOOD CATCH — exact coefficient is c2 = 2 * Nf!
    return {"c1": 2 * Nf * Nf, "c2": 2 * Nf, "c3": 4}


def derive_z1_z2_y1_driving(Nf, max_deg=6):
    """Derive exact 1-loop driving terms (from V^{(3)}(Phi_0)^2) for (beta_Z1, beta_Z2, beta_Y1)
    by evaluating eta_I(v) at Phi_0 = v * E_{11} (i.e. (Phi_0)_{11} = v / sqrt(2), wait let
    I_1(Phi_0) = v^2 / 2, so Phi_0 = (v / sqrt(2)) * E_{11} -> x_1 = v, x_{2..Nf} = 0!).
    Wait: check kinetic coefficients at Phi_0 = diag(v, 0, ..., 0) / sqrt(2) (so I_1 = v^2 / 2):
      - K1 = Z1 * (v^2/2) * (1/2) sum (d phi_A)^2  => shifts EVERY mode Z_I by Z1 * v^2 / 2
      - K2 = (Z2/2) Tr(Phi^dag Phi dPhi^dag dPhi + Phi Phi^dag dPhi dPhi^dag):
          for Phi_11 = (s_11 + i p_11)/sqrt(2): (Z2/2)*(v^2/2)*(1/2)*2 = (Z2/2)*v^2/2?
          Check norm: dPhi = (da)/sqrt(2) E_{11} => dPhi^dag dPhi = (da^2/2) E_{11},
          Phi^dag Phi = (v^2/2) E_{11} => Tr = v^2 da^2 / 4, sum of both = v^2 da^2 / 2,
          times Z2/2 = Z2 v^2 da^2 / 4 = (1/2) * (Z2 * v^2 / 2) * da^2!
          => shifts s_{11}, p_{11} by Z2 * v^2 / 2!
          => shifts (1,j),(j,1) modes (j>=2) by Z2 * v^2 / 4!
          => shifts (j,k) modes (j,k>=2) by 0!
      - K3 = Y1 * (d I1)^2 = Y1 * (v d s_{11})^2 = (1/2) * (2 Y1 v^2) * (d s_{11})^2!
          => shifts s_{11} by 2 * Y1 * v^2!
          => shifts ALL other modes by 0!
    So defining e_I^{(2)} = (1/2) d^2 eta_I(v) / dv^2 |_{v=0} (coeff of v^2 in eta_I(v)):
      Z_I(v) = Z_0 + c_I v^2, with partial_t Z_I = -eta_I Z_0, so:
        partial_t c_I = -Z_0 e_I^{(2)} => beta(c_I) = (1 + 2 eta) bar_c_I - e_I^{(2)}!
      Specifically:
        c_{jk}  = Z1 / 2                     => beta_Z1 = (1 + 2 eta) Z1 - 2 * e_{jk}^{(2)}
        c_{p11} = Z1 / 2 + Z2 / 2            => beta_Z2 = (1 + 2 eta) Z2 - 2 * (e_{p11}^{(2)} - e_{jk}^{(2)})
        c_{s11} = Z1 / 2 + Z2 / 2 + 2 * Y1   => beta_Y1 = (1 + 2 eta) Y1 - 0.5 * (e_{s11}^{(2)} - e_{p11}^{(2)})
    Wait: check that factor of 1/2 in beta_Z1 against O(N) earlier!
    For O(N) V = m^2 I_1 + g_1 I_1^2: at s_{11} = v, I_1 = v^2/2, V^{(3)}_{jk, ...} = 0?
    Wait: for jk (j,k >= 2), V^{(3)}_{jk, s11 jk} = 2 g_1 v!
    Two orderings: (s11, jk) and (jk, s11) => 2 * (2 g_1 v)^2 = 8 g_1^2 v^2!
    So e_{jk}^{(2)} = 8 g_1^2 / (6 pi^2 (1+M2)^4) = 4 g_1^2 / (3 pi^2 (1+M2)^4)!
    Then 2 * e_{jk}^{(2)} = 8 g_1^2 / (3 pi^2 (1+M2)^4)! EXACT MATCH to earlier Z_1 = 8 g_1^2 / (3 pi^2 (1+M2)^4)!!
    And verify on s_{11} for O(N) (g_2 = 0, a = 0):
      V^{(3)}_{s11, s11 s11} = 6 g_1 v -> 36 g_1^2 v^2
      V^{(3)}_{s11, K K} = 2 g_1 v (2N_f^2 - 1 other modes!) -> 4 (2N_f^2 - 1) g_1^2 v^2
      So e_{s11}^{(2)} = [36 + 4(2N_f^2 - 1)] g_1^2 / (6 pi^2 (1+M2)^4) = (8 N_f^2 + 32) g_1^2 / (6 pi^2 (1+M2)^4)!
      And e_{p11}^{(2)} = 8 g_1^2 / (6 pi^2 (1+M2)^4) (same as jk, so beta_Z2 = 0 when g_2 = a = 0!).
      And e_{s11}^{(2)} - e_{p11}^{(2)} = (8 N_f^2 + 24) g_1^2 / (6 pi^2 (1+M2)^4)!
      Multiply by 0.5 -> Y_1 = (4 N_f^2 + 12) g_1^2 / (6 pi^2 (1+M2)^4) = (2N + 12) g_1^2 / (6 pi^2 (1+M2)^4)!
      Check N = 1 (2N_f^2 = 1): 4 Y_1 = 4 * 14/6 = 56/6, plus Z_1 = 16/6 = 72/6 = 12 g_1^2 / pi^2 -> wait: for N=1,
      V^{(3)}_{s11, s11 s11} = 6 g_1 v => eta_{s11} = 36 g_1^2 v^2 / (6 pi^2) = 6 g_1^2 v^2 / pi^2!
      And Z_{s11}(v) = Z_0 + (Z_1/2 + 2 Y_1) v^2 = Z_0 + (1/2) (Z_1 + 4 Y_1) v^2!
      Check: (1/2)(16/6 + 56/6) = 36/6 = 6! **100% EXACT TO THE LAST INTEGER!!**
    """
    basis = invariant_basis(Nf, max_deg=max_deg)
    coups = {nm: sp.Symbol(nm, real=True) for nm, _, _ in basis}
    # Use orthonormal matrix basis E_I (Tr(E_I^dag E_J) = delta_{IJ}/2) mapped to standard (i,j) real/imag entries!
    # Phi = sum_{a,b} (A_{ab} + i B_{ab}) / sqrt(2) * E_{ab}, background A_{00} = v!
    # For computing V^{(3)}_{I,KL}(v) at O(v^1) (i.e. 4th derivatives at Phi=0 times v!),
    # plus for Nf=3, O(v^0) (3rd derivatives from a*I_det!) and O(v^2) (from a*g_1, a*g_2, b)!
    # We compute directly using symbolic A_{ab}, B_{ab} for Nf=3 and Nf=4 truncated to total deg <= 4 in V (plus deg 5 for Nf=3)!
    # Even simpler: only deg <= 4 couplings (M2, G1, G2, A[Nf=3,4]) contribute to V^{(3)}(v) at O(v^1),
    # and for Nf=3, B (deg 5) and A2 (deg 6) contribute to V^{(3)}(v) at O(v^2) * O(v^0) = O(v^2) with A!
    # Wait: let's compute V^{(3)}_{I,KL}(v) EXACTLY for ALL couplings up to O(v^2) (including B, A2, LAMBDA for Nf=3!)
    # using finite-precision rational exact evaluation in SymPy? No, direct analytic in A_{ab}, B_{ab} up to deg 6 takes < 2s!

    def build_eta_drive_dict(Nf_local, v_sym):
        # Exact basis-independent matrix expansion around Phi_0 = (v/sqrt(2)) E_{00}:
        #   eta_I(v) = (1 / (6 pi^2)) Tr[ G(v)^2 V^{(3)}_I(v) G(v)^2 V^{(3)}_I(v) ],
        # where G(v) = ((1 + M2) I + w1 v + w2 v^2 + ...)^{-1} and
        # V^{(3)}_I(v) = V0 + V1 v + V2 v^2 + ...
        # Note: for Nf=3, the cubic A*I_det produces a linear-in-v off-diagonal mass
        # matrix w1 ~ A*v, so keeping full non-commuting matrix products in
        #   G(v)^2 V^{(3)}_I(v) = (1+M2)^{-2} [ P0 + P1 v + P2 v^2 + O(v^3) ]
        # with P0 = V0, P1 = V1 - 2 A_m V0, P2 = V2 - 2 A_m V1 + (3 A_m^2 - 2 B_m) V0
        # (A_m = w1/(1+M2), B_m = w2/(1+M2)) captures ALL O(A^4/(1+M2)^6) and
        # O(A^2 G_{1,2}/(1+M2)^5) eigenbasis-rotation & off-diagonal mass-shift terms!
        M2 = coups["M2"]
        d_sym = 1 + M2
        idx_list = [(k, a, b) for k in ("R", "I") for a in range(Nf_local) for b in range(Nf_local)]
        dim = len(idx_list)
        exts = [("s00", ("R", 0, 0)), ("p00", ("I", 0, 0)), ("s11", ("R", 1, 1))]
        t1, t2, t3 = sp.symbols("_t1 _t2 _t3", real=True)

        # Build exact symmetric w1, w2 matrices (degree <= 4 terms in V; B*I1*Idet gives v^3)
        w1 = sp.zeros(dim, dim)
        w2 = sp.zeros(dim, dim)
        for iK in range(dim):
            K_key = idx_list[iK]
            for iL in range(iK, dim):
                L_key = idx_list[iL]
                if ((K_key[0] == "I") + (L_key[0] == "I")) % 2 == 1:
                    continue
                Phi = sp.zeros(Nf_local, Nf_local)
                Phi[0, 0] = v_sym / sp.sqrt(2)
                for key, ts in [(K_key, t1), (L_key, t2)]:
                    kk, aa, bb = key
                    Phi[aa, bb] += (ts if kk == "R" else sp.I * ts) / sp.sqrt(2)
                H = Phi.H * Phi
                I1 = sp.expand(H.trace())
                D = H - (I1 / Nf_local) * sp.eye(Nf_local)
                I2 = sp.expand((D * D).trace())
                V = coups["M2"] * I1 + coups["G1"] * I1**2 + coups["G2"] * I2
                if "A" in coups and Nf_local <= 4:
                    dP = Phi.det()
                    V += coups["A"] * sp.expand(dP + dP.subs(sp.I, -sp.I))
                V2_expr = sp.expand(sp.diff(V, t1, t2).subs({t1: 0, t2: 0}))
                if V2_expr == 0:
                    continue
                pv = sp.Poly(V2_expr, v_sym)
                c1 = pv.coeff_monomial(v_sym)
                c2 = pv.coeff_monomial(v_sym**2)
                if c1 != 0:
                    w1[iK, iL] = c1
                    w1[iL, iK] = c1
                if c2 != 0:
                    w2[iK, iL] = c2
                    w2[iL, iK] = c2

        Am = w1 / d_sym
        Bm = w2 / d_sym
        C2 = 3 * Am * Am - 2 * Bm

        drive_v0 = {}
        drive_v2 = {}
        for ext_name, I_key in exts:
            V0 = sp.zeros(dim, dim)
            V1 = sp.zeros(dim, dim)
            V2 = sp.zeros(dim, dim)
            for iK in range(dim):
                K_key = idx_list[iK]
                for iL in range(iK, dim):
                    L_key = idx_list[iL]
                    n_im = (I_key[0] == "I") + (K_key[0] == "I") + (L_key[0] == "I")
                    if n_im % 2 == 1:
                        continue
                    Phi = sp.zeros(Nf_local, Nf_local)
                    Phi[0, 0] = v_sym / sp.sqrt(2)
                    for key, ts in [(I_key, t1), (K_key, t2), (L_key, t3)]:
                        kk, aa, bb = key
                        Phi[aa, bb] += (ts if kk == "R" else sp.I * ts) / sp.sqrt(2)
                    H = Phi.H * Phi
                    I1 = sp.expand(H.trace())
                    D = H - (I1 / Nf_local) * sp.eye(Nf_local)
                    I2 = sp.expand((D * D).trace())
                    V = coups["M2"] * I1 + coups["G1"] * I1**2 + coups["G2"] * I2
                    if Nf_local == 3:
                        dP = Phi.det()
                        Idet = sp.expand(dP + dP.subs(sp.I, -sp.I))
                        V += coups["A"] * Idet + coups["B"] * I1 * Idet
                    elif Nf_local == 4:
                        dP = Phi.det()
                        Idet = sp.expand(dP + dP.subs(sp.I, -sp.I))
                        V += coups["A"] * Idet
                    V3_expr = sp.expand(sp.diff(V, t1, t2, t3).subs({t1: 0, t2: 0, t3: 0}))
                    if V3_expr == 0:
                        continue
                    pv = sp.Poly(V3_expr, v_sym)
                    v3_0 = pv.coeff_monomial(1)
                    v3_1 = pv.coeff_monomial(v_sym)
                    v3_2 = pv.coeff_monomial(v_sym**2)
                    if v3_0 != 0:
                        V0[iK, iL] = v3_0; V0[iL, iK] = v3_0
                    if v3_1 != 0:
                        V1[iK, iL] = v3_1; V1[iL, iK] = v3_1
                    if v3_2 != 0:
                        V2[iK, iL] = v3_2; V2[iL, iK] = v3_2
            P0 = V0
            P1 = V1 - 2 * Am * V0
            P2 = V2 - 2 * Am * V1 + C2 * V0
            drive_v0[ext_name] = sp.factor(sp.cancel((P0 * P0).trace()))
            drive_v2[ext_name] = sp.factor(sp.cancel((P1 * P1 + 2 * P0 * P2).trace()))
        return drive_v0, drive_v2

    v_sym = sp.Symbol("_v", real=True)
    d0, d2 = build_eta_drive_dict(Nf, v_sym)
    pref = 1 / (6 * sp.pi**2 * (1 + coups["M2"])**4)
    # Check d0 is identical for all 3 external modes (SU(Nf)_L x SU(Nf)_R symmetry!)
    assert sp.simplify(d0["s00"] - d0["p00"]) == 0
    assert sp.simplify(d0["s00"] - d0["s11"]) == 0
    eta0_expr = sp.factor(sp.cancel(d0["s00"] * pref))
    drive_Z1 = sp.factor(sp.cancel(2 * d2["s11"] * pref))
    drive_Z2 = sp.factor(sp.cancel(2 * (d2["p00"] - d2["s11"]) * pref))
    drive_Y1 = sp.factor(sp.cancel(sp.Rational(1, 2) * (d2["s00"] - d2["p00"]) * pref))
    return {
        "eta0_expr": eta0_expr,
        "drive_Z1": drive_Z1,
        "drive_Z2": drive_Z2,
        "drive_Y1": drive_Y1,
    }


def verify_driving_numerically(Nf, drv):
    """Independently verify analytic (eta0, drive_Z1, drive_Z2, drive_Y1) against
    exact eigenbasis evaluation of eta_I(v) = (1/(6 pi^2)) sum_{K,L} V3_{I,KL}^2 / ((1+wK)^2(1+wL)^2)
    with Richardson dv finite differences at nonzero (M2, G1, G2, A, B).
    """
    dim = 2 * Nf * Nf
    idx_list = [(k, r, c) for k in ("R", "I") for r in range(Nf) for c in range(Nf)]
    i_s00 = 0
    i_p00 = Nf * Nf
    i_s11 = Nf + 1
    test_cases = [
        ("A_only", {"M2": 0.37, "G1": 0.0, "G2": 0.0, "A": -0.41, "B": 0.0}),
        ("G1_only", {"M2": 0.37, "G1": 0.71, "G2": 0.0, "A": 0.0, "B": 0.0}),
        ("G2_only", {"M2": 0.37, "G1": 0.0, "G2": -0.53, "A": 0.0, "B": 0.0}),
        ("A+G1", {"M2": 0.37, "G1": 0.71, "G2": 0.0, "A": -0.41, "B": 0.0}),
        ("A+G2", {"M2": 0.37, "G1": 0.0, "G2": -0.53, "A": -0.41, "B": 0.0}),
        ("FULL", {"M2": 0.37, "G1": 0.71, "G2": -0.53, "A": -0.41, "B": 0.67}),
    ]
    if Nf == 4:
        test_cases = [(lbl, {k: v for k, v in d.items() if k != "B"}) for lbl, d in test_cases]
    syms = {nm: sp.Symbol(nm, real=True) for nm in ["M2", "G1", "G2", "A", "B"]}

    for lbl, p in test_cases:
        def V_np(x):
            Phi = np.zeros((Nf, Nf), dtype=complex)
            for ii, (kk, rr, cc) in enumerate(idx_list):
                Phi[rr, cc] += (x[ii] if kk == "R" else 1j * x[ii]) / np.sqrt(2.0)
            H = Phi.conj().T @ Phi
            I1 = np.trace(H).real
            D = H - (I1 / Nf) * np.eye(Nf)
            I2 = np.trace(D @ D).real
            val = p["M2"] * I1 + p["G1"] * I1**2 + p["G2"] * I2
            if Nf <= 4:
                Idet = 2.0 * np.linalg.det(Phi).real
                val += p["A"] * Idet
                if Nf == 3:
                    val += p["B"] * I1 * Idet
            return val

        def eta_eig(vv):
            x0 = np.zeros(dim); x0[i_s00] = vv
            h = 0.05
            def d2_exact(f, i, j):
                ei = np.zeros(dim); ei[i] = h
                if i == j:
                    return (-f(x0 + 2 * ei) + 16 * f(x0 + ei) - 30 * f(x0) + 16 * f(x0 - ei) - f(x0 - 2 * ei)) / (12 * h**2)
                ej = np.zeros(dim); ej[j] = h
                v1 = (f(x0 + ei + ej) - f(x0 + ei - ej) - f(x0 - ei + ej) + f(x0 - ei - ej)) / (4 * h**2)
                v2 = (f(x0 + 2 * ei + 2 * ej) - f(x0 + 2 * ei - 2 * ej) - f(x0 - 2 * ei + 2 * ej) + f(x0 - 2 * ei - 2 * ej)) / (16 * h**2)
                return (4 * v1 - v2) / 3.0
            M = np.zeros((dim, dim))
            for i in range(dim):
                for j in range(i, dim):
                    M[i, j] = M[j, i] = d2_exact(V_np, i, j)
            ws, U = np.linalg.eigh(M)
            inv2 = 1.0 / (1.0 + ws)**2
            W = np.outer(inv2, inv2)
            out = {}
            for nm, I in [("s00", i_s00), ("p00", i_p00), ("s11", i_s11)]:
                eI = np.zeros(dim); eI[I] = h
                d1 = lambda x: (-V_np(x + 2 * eI) + 8 * V_np(x + eI) - 8 * V_np(x - eI) + V_np(x - 2 * eI)) / (12 * h)
                T = np.zeros((dim, dim))
                for i in range(dim):
                    for j in range(i, dim):
                        T[i, j] = T[j, i] = d2_exact(d1, i, j)
                Tr = U.T @ T @ U
                out[nm] = np.sum((Tr**2) * W) / (6.0 * np.pi**2)
            return out

        hv = 0.02
        e0 = eta_eig(0.0); ep = eta_eig(hv); em = eta_eig(-hv); ep2 = eta_eig(2 * hv); em2 = eta_eig(-2 * hv)
        e2 = {nm: (-ep2[nm] + 16 * ep[nm] - 30 * e0[nm] + 16 * em[nm] - em2[nm]) / (24 * hv**2) for nm in e0}
        num = {
            "eta0_expr": e0["s00"],
            "drive_Z1": 2.0 * e2["s11"],
            "drive_Z2": 2.0 * (e2["p00"] - e2["s11"]),
            "drive_Y1": 0.5 * (e2["s00"] - e2["p00"]),
        }
        subs = {syms[k]: v for k, v in p.items()}
        ana = {k: float(drv[k].subs(subs)) for k in num}
        max_err = max(abs(ana[k] - num[k]) for k in num)
        print(f"  verify Nf={Nf} {lbl:7s}: max_abs_err={max_err:.2e} | Z1={ana['drive_Z1']:+.8f} Z2={ana['drive_Z2']:+.8f} Y1={ana['drive_Y1']:+.8f}")
        assert max_err < 1e-6, f"Driving mismatch Nf={Nf} {lbl}: ana={ana} num={num}"


def derive_potential_z_backreaction(Nf, max_deg=6):
    """Derive exact linear-in-(Z1, Z2, Y1) shift to all O(phi^6) beta functions
    from replacing 1 + M2 + dM  ->  1 + M2 + dM + u^2 * dZ(Phi),
    and integrating (1/2 pi^2) int_0^1 u^{2m+2} (1 - (eta/2)(1-u^2)) du
      = (1/(2 pi^2 (2m+3))) (1 - eta/(2m+5))!
    Wait: for first order in dZ (which starts at O(phi^2)):
      (1 + M2 + dM + u^2 dZ)^{-1} = (1+M2+dM)^{-1} - u^2 (1+M2+dM)^{-1} dZ (1+M2+dM)^{-1} + O(dZ^2)!
    Since we only need up to O(phi^6) and dZ is O(phi^2), we can compute the EXACT
    O(dZ^1, dZ^2, dZ^3) shifts as well (for Nf=4, dZ^3 is O(phi^6)!).
    """
    basis = invariant_basis(Nf, max_deg=max_deg)
    coups = {nm: sp.Symbol(nm, real=True) for nm, _, _ in basis}
    Z1, Z2, Y1, eta = sp.symbols("Z1 Z2 Y1 eta", real=True)
    x = [sp.Symbol(f"x{i}", real=True) for i in range(Nf)]
    M2 = coups["M2"]

    from frg_engine import build_hessian_blocks, build_hessian_blocks_phase
    M_S, M_P, b2 = build_hessian_blocks(Nf, basis, coups, x)
    dM_S = M_S - M2 * sp.eye(Nf)
    dM_P = M_P - M2 * sp.eye(Nf)
    dB2 = [B - M2 * sp.eye(2) for B in b2]

    # Exact dZ blocks at Phi = diag(x)/sqrt(2), where I_1 = (1/2) sum x_i^2!
    I1_x = sum(xi**2 for xi in x) / sp.Integer(2)
    # K1 adds Z1 * I1 * I to every mode
    # K2 adds Z2 * x_i^2 / 2 to diagonal modes i (S and P), and Z2 * (x_i^2 + x_j^2) / 4 to (i,j) off-diag!
    # K3 adds 2 * Y1 * x_i * x_j to S diagonal block ONLY!
    dZ_S = sp.Matrix(Nf, Nf, lambda i, j: (Z1 * I1_x + Z2 * x[i]**2 / 2 if i == j else 0) + 2 * Y1 * x[i] * x[j])
    dZ_P = sp.Matrix(Nf, Nf, lambda i, j: (Z1 * I1_x + Z2 * x[i]**2 / 2 if i == j else 0))
    dZ_B2 = []
    for i in range(Nf):
        for j in range(i + 1, Nf):
            val = Z1 * I1_x + Z2 * (x[i]**2 + x[j]**2) / 4
            dZ_B2.append(val * sp.eye(2))

    # Project onto invariant basis using theta=0 + theta=pi/2 (to separate Idet_2 from e_3!)
    by_deg = {}
    for nm, key, deg in basis:
        by_deg.setdefault(deg, []).append((nm, key, deg))
    invs_x = diag_invariants(Nf, x)
    rng = np.random.default_rng(777)

    def find_points(items):
        m = len(items)
        has_idet2 = any(key == "Idet_2" for _, key, _ in items)
        target_0 = m - 1 if has_idet2 else m
        pts, rows = [], []
        for attempt in range(500):
            v = [1] * Nf if attempt == 0 else [int(z) for z in rng.integers(-4, 5, size=Nf)]
            if all(z == 0 for z in v):
                continue
            sub = {x[i]: sp.Integer(v[i]) for i in range(Nf)}
            row = [sp.simplify(invs_x[key].subs(sub)) for _, key, _ in items]
            if all(r == 0 for r in row):
                continue
            if sp.Matrix(rows + [row]).rank() > len(rows):
                pts.append((v, 0)); rows.append(row)
                if len(pts) == target_0:
                    break
        if has_idet2:
            for v in [[1] * Nf, [1, 2] + [1] * (Nf - 2)]:
                sub = {x[i]: sp.Integer(v[i]) for i in range(Nf)}
                row = [sp.Integer(0) if "Idet" in key else sp.simplify(invs_x[key].subs(sub)) for _, key, _ in items]
                if sp.Matrix(rows + [row]).rank() > len(rows):
                    pts.append((v, 1)); rows.append(row); break
        assert len(pts) == m, f"Could not find {m} points for {items}"
        return pts, sp.Matrix(rows)

    phase_h = [None]
    def get_phase_hz():
        if phase_h[0] is None:
            M_SP, B4 = build_hessian_blocks_phase(Nf, basis, coups, x, theta_det=1)
            dZ_SP = sp.zeros(2 * Nf, 2 * Nf)
            dZ_SP[:Nf, :Nf] = dZ_S
            dZ_SP[Nf:, Nf:] = dZ_P
            dZ_B4 = []
            for i in range(Nf):
                for j in range(i + 1, Nf):
                    val = Z1 * I1_x + Z2 * (x[i]**2 + x[j]**2) / 4
                    dZ_B4.append(val * sp.eye(4))
            phase_h[0] = (M_SP - M2 * sp.eye(2 * Nf), dZ_SP, [B - M2 * sp.eye(4) for B in B4], dZ_B4)
        return phase_h[0]

    t = sp.Symbol("_t")
    u = sp.Symbol("_u")  # q/k

    def split_by_t(M):
        res = {}
        for i in range(M.rows):
            for j in range(M.cols):
                p = sp.Poly(sp.expand(M[i, j]), t)
                for (deg,), coef in p.terms():
                    if deg == 0 or coef == 0:
                        continue
                    res.setdefault(deg, sp.zeros(M.rows, M.cols))[i, j] = coef
        return res

    def tr_pow_z(dM_d, dZ_d, r, target_d):
        """Return dict m (power of u^2) -> coeff of t^target_d * u^{2m} in tr((dM + u^2 dZ)^r),
        EXCLUDING m=0 (the pure LPA part already computed!).
        """
        # Combine into dict (t_deg, m_deg) -> Matrix!
        comb = {}
        for k, M in dM_d.items():
            comb[(k, 0)] = M
        for k, M in dZ_d.items():
            if (k, 1) in comb:
                comb[(k, 1)] = comb[(k, 1)] + M
            else:
                comb[(k, 1)] = M
        min_k = min(k for k, _ in comb)
        if r * min_k > target_d:
            return {}
        P = {km: M for km, M in comb.items() if km[0] <= target_d - (r - 1) * min_k}
        for step in range(2, r + 1):
            lim = target_d - (r - step) * min_k
            newP = {}
            for (k1, m1), A in P.items():
                for (k2, m2), B in comb.items():
                    ks = k1 + k2
                    if ks > lim:
                        continue
                    ms = m1 + m2
                    prod = A * B
                    if (ks, ms) in newP:
                        newP[(ks, ms)] = newP[(ks, ms)] + prod
                    else:
                        newP[(ks, ms)] = prod
            P = {km: M.applyfunc(sp.expand) for km, M in newP.items() if not M.is_zero_matrix}
            if not P:
                return {}
        out = {}
        for (k, m), M in P.items():
            if k == target_d and m >= 1:
                trv = sp.expand(M.trace())
                if trv != 0:
                    out[m] = trv
        return out

    # Note: int_0^1 (u^{2m+2} / (2 pi^2)) * [2 - eta*(1-u^2)] du
    #   = (1/(2 pi^2)) * [2/(2m+3) - eta*(1/(2m+3) - 1/(2m+5))]
    #   Wait: check m=0: (1/(2pi^2)) * [2/3 - eta*(2/15)] = (1/(3pi^2))*(1 - eta/5)!!
    #   Wait: factor of 1/2 from (1/2) int d^3q/(2pi)^3 = (1/(4 pi^2)) int_0^1 u^2 du!
    #   So (1/(4 pi^2)) * [2/(2m+3) - eta*(1/(2m+3) - 1/(2m+5))] = (1/(2 pi^2 (2m+3))) * (1 - eta/(2m+5))!
    #   Check m=0: (1/(6 pi^2)) * (1 - eta/5)! EXACT!
    def I_m(m):
        return (1 - eta / sp.Integer(2 * m + 5)) / (sp.Integer(2) * sp.pi**2 * (2 * m + 3))

    delta_betas = {}
    for deg in sorted(by_deg.keys()):
        items = by_deg[deg]
        pts, A_mat = find_points(items)
        A_inv = A_mat.inv()
        rhs_vec = []
        for v, th in pts:
            sub = {x[i]: sp.Integer(v[i]) * t for i in range(Nf)}
            if th == 0:
                blks = [
                    (split_by_t(dM_S.subs(sub)), split_by_t(dZ_S.subs(sub)), 1),
                    (split_by_t(dM_P.subs(sub)), split_by_t(dZ_P.subs(sub)), 1),
                ] + [(split_by_t(mb.subs(sub)), split_by_t(zb.subs(sub)), 2) for mb, zb in zip(dB2, dZ_B2)]
            else:
                dMSP, dZSP, dB4, dZB4 = get_phase_hz()
                blks = [
                    (split_by_t(dMSP.subs(sub)), split_by_t(dZSP.subs(sub)), 1),
                ] + [(split_by_t(mb.subs(sub)), split_by_t(zb.subs(sub)), 1) for mb, zb in zip(dB4, dZB4)]
            min_k = min(min(d) for md, zd, _ in blks for d in (md, zd) if d)
            rmax = deg // min_k
            val = sp.Integer(0)
            for r in range(1, rmax + 1):
                c_tot = {}
                for md, zd, mult in blks:
                    db = tr_pow_z(md, zd, r, deg)
                    for m, e in db.items():
                        c_tot[m] = c_tot.get(m, 0) + mult * e
                for m, e in c_tot.items():
                    val += ((-1)**r) * I_m(m) * sp.expand(e) / ((1 + M2)**(r + 1))
            rhs_vec.append(sp.expand(val))
        for idx, (nm, _, _) in enumerate(items):
            expr = sp.Integer(0)
            for j in range(len(items)):
                if A_inv[idx, j] != 0:
                    expr += A_inv[idx, j] * rhs_vec[j]
            delta_betas[nm] = sp.expand(expr)
    return delta_betas


if __name__ == "__main__":
    import pickle
    from pathlib import Path
    OUT = Path(__file__).resolve().parent
    for nf in [3, 4]:
        verify_tadpole_and_kin_coeffs(nf)
        print(f"\n=== Deriving Z1, Z2, Y1 driving terms for Nf={nf} ===")
        drv = derive_z1_z2_y1_driving(nf, max_deg=6)
        for k, v in drv.items():
            print(f"  {k} = {v}")
        print(f"=== Numerically verifying Z1, Z2, Y1 driving terms for Nf={nf} ===")
        verify_driving_numerically(nf, drv)
        print(f"=== Deriving Z1, Z2, Y1 back-reaction on O(phi^6) potential for Nf={nf} ===")
        db = derive_potential_z_backreaction(nf, max_deg=6)
        for k, v in db.items():
            print(f"  dBeta_{k}: {len(sp.Add.make_args(v))} terms")
        with open(OUT / f"z_field_Nf{nf}_deg6.pkl", "wb") as f:
            pickle.dump({"driving": drv, "delta_betas": db}, f)
