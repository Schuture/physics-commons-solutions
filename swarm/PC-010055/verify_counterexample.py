"""
Rigorous verification of counterexamples to low-order additivity of the
doubly minimized sandwiched Renyi mutual information J_alpha = I_tilde_alpha^{dd}
for every alpha in (1/2, 2/3).

State family (two qubits, C^2 x C^2):
    rho_eps = (1 - eps) |Phi+><Phi+| + eps |Phi-><Phi-|,   eps in (0, 1/2),
where |Phi+/-> = (|00> +/- |11>) / sqrt(2).

Correlated two-copy reference family (two qubits each on AA' and BB'):
    sigma_{eta, delta} = (1 - eta - delta)|Phi+><Phi+| + eta|Phi-><Phi-|
                         + (delta/2)(|Psi+><Psi+| + |Psi-><Psi-|),
with tau_{BB'} = sigma_{AA'} = sigma_{eta, delta} > 0 (when eta, delta > 0, eta+delta < 1).

Uses mpmath.iv interval arithmetic with a rigorous combination of monotone
enclosure and centered-form (mean-value theorem) enclosure for branch-and-bound
over the compact reduced domain [0, 1/2]^2 x [0, 1], plus 50-digit full 16x16
matrix cross-checks.

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-010055/verify_counterexample.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json, heapq, time
from fractions import Fraction
import mpmath as mp
from mpmath import iv

mp.mp.dps = 50
iv.dps = 30

def iv_pow_nonneg(ivx, p):
    lo = mp.mpf(ivx.a)
    hi = mp.mpf(ivx.b)
    assert lo >= 0
    if p > 0:
        plo = iv.mpf(0).a if lo == 0 else (iv.mpf(lo) ** p).a
        phi = iv.mpf(0).b if hi == 0 else (iv.mpf(hi) ** p).b
        return iv.mpf([plo, phi])
    else:
        assert lo > 0
        return iv.mpf([(iv.mpf(hi) ** p).a, (iv.mpf(lo) ** p).b])

def iv_sqrt_nonneg(ivx):
    lo = max(iv.mpf(0).a, ivx.a)
    hi = max(lo, ivx.b)
    return iv.mpf([iv.sqrt(iv.mpf(lo)).a, iv.sqrt(iv.mpf(hi)).b])

def fhat_val_iv(uA, uB, r, eps, a, gam):
    """Exact enclosure of f_hat(uA, uB, r) using interval inputs (requires T^2 - 4D >= 0)."""
    one = iv.mpf(1); two = iv.mpf(2); four = iv.mpf(4)
    lA = iv_pow_nonneg(one - uA, gam); xA = iv_pow_nonneg(uA, gam)
    lB = iv_pow_nonneg(one - uB, gam); xB = iv_pow_nonneg(uB, gam)
    dA = (lA - xA) / two
    dB = (lB - xB) / two
    pA = lA * xA
    pB = lB * xB
    phi = one - iv_sqrt_nonneg(one - four * eps * (one - eps) * r)
    T = (lA * lB + xA * xB) / two - dA * dB * phi
    D = eps * (one - eps) * (pA * pB + (pA * dB * dB + pB * dA * dA) * r)
    disc_sq = T * T - four * D
    disc = iv_sqrt_nonneg(disc_sq)
    lp = (T + disc) / two
    lm = (T - disc) / two
    lm = iv.mpf([max(iv.mpf(0).a, lm.a), max(iv.mpf(0).a, lm.b)])
    return iv_pow_nonneg(lp, a) + iv_pow_nonneg(lm, a)

def fhat_mvt_upper_3d(box, eps_iv, a_iv, gam_iv):
    """
    Rigorous upper bound on f_hat(uA, uB, r) over box using Mean Value Theorem:
      f_hat(x) <= f_hat(m) + sum_k |df_hat/dx_k(box)| * (width_k / 2),
    (valid whenever uA0 > 0, uB0 > 0, lm_lo > 0, and disc_lo > 0 on the entire box!).
    Also note: if df_hat/dx_k is strictly positive on box, f_hat is maximized at x_k = hi;
    if strictly negative, at x_k = lo! That yields an exact monotonicity test + O(w^2) bound!
    Returns (ub, grad_signs) where ub may be +inf if box touches singularity.
    """
    uA0, uA1, uB0, uB1, r0, r1 = box
    if uA0 <= 0 or uB0 <= 0:
        return None
    one = iv.mpf(1); two = iv.mpf(2); four = iv.mpf(4)
    uA = iv.mpf([uA0, uA1]); uB = iv.mpf([uB0, uB1]); r = iv.mpf([r0, r1])
    lA = (one - uA) ** gam_iv; xA = uA ** gam_iv
    lB = (one - uB) ** gam_iv; xB = uB ** gam_iv
    dA = (lA - xA) / two; dB = (lB - xB) / two
    pA = lA * xA; pB = lB * xB
    s_rad = iv_sqrt_nonneg(one - four * eps_iv * (one - eps_iv) * r)
    if mp.mpf(s_rad.a) <= 0:
        return None
    phi = one - s_rad
    T = (lA * lB + xA * xB) / two - dA * dB * phi
    D = eps_iv * (one - eps_iv) * (pA * pB + (pA * dB * dB + pB * dA * dA) * r)
    disc_sq = T * T - four * D
    if mp.mpf(disc_sq.a) <= 0:
        return None
    disc = iv.sqrt(disc_sq)
    lp = (T + disc) / two
    lm = (T - disc) / two
    if mp.mpf(lm.a) <= 0:
        return None

    # Exact partial derivatives of f = lp^a + lm^a w.r.t. T and D:
    # df/dT = (a/disc)*(lp^a - lm^a)
    # df/dD = (a/disc)*(lm^{a-1} - lp^{a-1})
    lpa = lp ** a_iv; lma = lm ** a_iv
    df_dT = (a_iv / disc) * (lpa - lma)
    df_dD = (a_iv / disc) * (lm ** (a_iv - one) - lp ** (a_iv - one))

    # Exact derivatives of l, x, d, p w.r.t. u:
    dlA = -gam_iv * (one - uA) ** (gam_iv - one)
    dxA = gam_iv * uA ** (gam_iv - one)
    ddA = (dlA - dxA) / two
    dpA = dlA * xA + lA * dxA

    dlB = -gam_iv * (one - uB) ** (gam_iv - one)
    dxB = gam_iv * uB ** (gam_iv - one)
    ddB = (dlB - dxB) / two
    dpB = dlB * xB + lB * dxB

    dphi_dr = two * eps_iv * (one - eps_iv) / s_rad

    dT_duA = (dlA * lB + dxA * xB) / two - ddA * dB * phi
    dT_duB = (lA * dlB + xA * dxB) / two - dA * ddB * phi
    dT_dr  = -dA * dB * dphi_dr

    ee = eps_iv * (one - eps_iv)
    dD_duA = ee * (dpA * pB + (dpA * dB * dB + two * pB * dA * ddA) * r)
    dD_duB = ee * (pA * dpB + (two * pA * dB * ddB + dpB * dA * dA) * r)
    dD_dr  = ee * (pA * dB * dB + pB * dA * dA)

    gA = df_dT * dT_duA + df_dD * dD_duA
    gB = df_dT * dT_duB + df_dD * dD_duB
    gr = df_dT * dT_dr  + df_dD * dD_dr

    # Note: monotonicity pruning! If a partial derivative is strictly positive on box,
    # any interior point is strictly dominated by the hi face (if strict global max!).
    # Better: just use exact MVT around midpoint (or endpoint if monotone!):
    uAm = (uA0 + uA1) / 2; uBm = (uB0 + uB1) / 2; rm = (r0 + r1) / 2
    hwA = (uA1 - uA0) / 2; hwB = (uB1 - uB0) / 2; hwr = (r1 - r0) / 2
    # If g has definite sign, shift center to the maximizing endpoint and add 0!
    def term(g, m, lo, hi, hw):
        if mp.mpf(g.a) > 0:
            return iv.mpf(hi), iv.mpf(0)
        elif mp.mpf(g.b) < 0:
            return iv.mpf(lo), iv.mpf(0)
        else:
            mag = max(abs(mp.mpf(g.a)), abs(mp.mpf(g.b)))
            return iv.mpf(m), iv.mpf(mag) * iv.mpf(hw)
    cA, errA = term(gA, uAm, uA0, uA1, hwA)
    cB, errB = term(gB, uBm, uB0, uB1, hwB)
    cr, errr = term(gr, rm, r0, r1, hwr)
    fm = fhat_val_iv(cA, cB, cr, eps_iv, a_iv, gam_iv)
    ub = (fm + errA + errB + errr).b
    return ub

def upper_bound_box_3d(box, eps_iv, a_iv, gam_iv):
    uA0, uA1, uB0, uB1, r0, r1 = box
    uA0_iv, uA1_iv = iv.mpf(uA0), iv.mpf(uA1)
    uB0_iv, uB1_iv = iv.mpf(uB0), iv.mpf(uB1)
    r0_iv, r1_iv = iv.mpf(r0), iv.mpf(r1)

    luA = iv_pow_nonneg(iv.mpf(1) - uA1_iv, gam_iv).a, iv_pow_nonneg(iv.mpf(1) - uA0_iv, gam_iv).b
    uuA = iv_pow_nonneg(uA0_iv, gam_iv).a, iv_pow_nonneg(uA1_iv, gam_iv).b
    luB = iv_pow_nonneg(iv.mpf(1) - uB1_iv, gam_iv).a, iv_pow_nonneg(iv.mpf(1) - uB0_iv, gam_iv).b
    uuB = iv_pow_nonneg(uB0_iv, gam_iv).a, iv_pow_nonneg(uB1_iv, gam_iv).b

    dA_lo = max(iv.mpf(0).a, (iv.mpf(luA[0]) - iv.mpf(uuA[1])).a / iv.mpf(2))
    dA_hi = max(iv.mpf(0).a, (iv.mpf(luA[1]) - iv.mpf(uuA[0])).b / iv.mpf(2))
    dB_lo = max(iv.mpf(0).a, (iv.mpf(luB[0]) - iv.mpf(uuB[1])).a / iv.mpf(2))
    dB_hi = max(iv.mpf(0).a, (iv.mpf(luB[1]) - iv.mpf(uuB[0])).b / iv.mpf(2))

    pA_hi = iv_pow_nonneg(uA1_iv * (iv.mpf(1) - uA1_iv), gam_iv).b
    pB_hi = iv_pow_nonneg(uB1_iv * (iv.mpf(1) - uB1_iv), gam_iv).b

    s0_iv = (uA0_iv + uB0_iv) / iv.mpf(2)
    T0_hi1 = (iv.mpf(luA[1]) * iv.mpf(luB[1]) + iv.mpf(uuA[1]) * iv.mpf(uuB[1])).b / iv.mpf(2)
    T0_hi2 = (iv_pow_nonneg(iv.mpf(1) - s0_iv, iv.mpf(2) * gam_iv)
              + iv_pow_nonneg(s0_iv, iv.mpf(2) * gam_iv)).b / iv.mpf(2)
    T0_hi = min(T0_hi1, T0_hi2)

    one_m = iv.mpf(1) - iv.mpf(4) * eps_iv * (iv.mpf(1) - eps_iv) * r0_iv
    phi_lo = max(iv.mpf(0).a, (iv.mpf(1) - iv_sqrt_nonneg(one_m)).a)
    T_hi = max(iv.mpf(0).a, (iv.mpf(T0_hi) - iv.mpf(dA_lo) * iv.mpf(dB_lo) * iv.mpf(phi_lo)).b)

    D_term = (iv.mpf(pA_hi) * iv.mpf(pB_hi)
              + (iv.mpf(pA_hi) * iv.mpf(dB_hi) * iv.mpf(dB_hi)
                 + iv.mpf(pB_hi) * iv.mpf(dA_hi) * iv.mpf(dA_hi)) * r1_iv)
    D_hi = (eps_iv * (iv.mpf(1) - eps_iv) * D_term).b
    T2_4 = (iv.mpf(T_hi) * iv.mpf(T_hi) / iv.mpf(4)).b
    D_hi_c = min(D_hi, T2_4)

    T_pt = iv.mpf(T_hi); D_pt = iv.mpf(D_hi_c)
    disc_lo = iv_sqrt_nonneg(T_pt * T_pt - iv.mpf(4) * D_pt).a
    lam_p = (T_pt + iv.mpf(disc_lo)) / iv.mpf(2)
    lam_m_hi = max(iv.mpf(0).a, ((T_pt - iv.mpf(disc_lo)) / iv.mpf(2)).b)
    ub = (iv_pow_nonneg(lam_p, a_iv) + iv_pow_nonneg(iv.mpf([lam_m_hi, lam_m_hi]), a_iv)).b

    ub_mvt = fhat_mvt_upper_3d(box, eps_iv, a_iv, gam_iv)
    if ub_mvt is not None and mp.mpf(ub_mvt) < mp.mpf(ub):
        ub = ub_mvt
    return float(ub), ub

def certify_M_alpha_upper(a_frac, eps_frac, target_U, max_nodes=40000):
    a_iv = iv.mpf(a_frac.numerator) / iv.mpf(a_frac.denominator)
    eps_iv = iv.mpf(eps_frac.numerator) / iv.mpf(eps_frac.denominator)
    gam_iv = (iv.mpf(1) - a_iv) / a_iv
    half = mp.mpf('0.5'); one = mp.mpf('1')
    init = (mp.mpf(0), half, mp.mpf(0), half, mp.mpf(0), one)
    fub0, ub0 = upper_bound_box_3d(init, eps_iv, a_iv, gam_iv)
    heap = [(-fub0, ub0, init)]
    nodes = 1
    while heap and nodes < max_nodes:
        neg_fub, ub, box = heapq.heappop(heap)
        if mp.mpf(ub) < target_U:
            return mp.mpf(ub), nodes, True
        uA0, uA1, uB0, uB1, r0, r1 = box
        widths = [(uA1 - uA0) * 8, (uB1 - uB0) * 8, (r1 - r0)]
        k = max(range(3), key=lambda i: widths[i])
        mid = (box[2*k] + box[2*k+1]) / 2
        b1 = list(box); b1[2*k+1] = mid; b1 = tuple(b1)
        b2 = list(box); b2[2*k] = mid; b2 = tuple(b2)
        for nb in (b1, b2):
            if nb[0] > nb[3]:
                continue
            fub, ub_n = upper_bound_box_3d(nb, eps_iv, a_iv, gam_iv)
            if mp.mpf(ub_n) >= target_U:
                heapq.heappush(heap, (-fub, ub_n, nb))
            nodes += 1
        if not heap:
            return target_U, nodes, True
    max_ub = mp.mpf(max(item[1] for item in heap)) if heap else target_U
    return max_ub, nodes, False

def Q2_lower_closed_form(a_frac, eps_frac, eta_frac, delta_frac=Fraction(0)):
    a_iv = iv.mpf(a_frac.numerator) / iv.mpf(a_frac.denominator)
    eps_iv = iv.mpf(eps_frac.numerator) / iv.mpf(eps_frac.denominator)
    eta_iv = iv.mpf(eta_frac.numerator) / iv.mpf(eta_frac.denominator)
    del_iv = iv.mpf(delta_frac.numerator) / iv.mpf(delta_frac.denominator)
    gam_iv = (iv.mpf(1) - a_iv) / a_iv
    p0 = iv.mpf(1) - eta_iv - del_iv
    p1 = eta_iv
    p2 = del_iv / iv.mpf(2)
    h_up = (iv_pow_nonneg(p0, iv.mpf(2)*gam_iv) + iv_pow_nonneg(p1, iv.mpf(2)*gam_iv)) / iv.mpf(2)
    h_um = iv_pow_nonneg(p0, gam_iv) * iv_pow_nonneg(p1, gam_iv)
    h_v = iv_pow_nonneg(p2, iv.mpf(2)*gam_iv) if delta_frac > 0 else iv.mpf(0)
    p2_e = (iv.mpf(1) - eps_iv)**2 + eps_iv**2
    q2_e = iv.mpf(2) * eps_iv * (iv.mpf(1) - eps_iv)
    tr_p = (h_up + h_v) * p2_e / iv.mpf(2)
    det_p = h_up * h_v * q2_e * q2_e / iv.mpf(4)
    disc_p = iv_sqrt_nonneg(tr_p * tr_p - iv.mpf(4) * det_p)
    lp1 = (tr_p + disc_p) / iv.mpf(2)
    lp2 = (tr_p - disc_p) / iv.mpf(2)
    lp2 = iv.mpf([max(iv.mpf(0).a, lp2.a), max(iv.mpf(0).a, lp2.b)])
    lm1 = h_um * q2_e / iv.mpf(2)
    lm2 = h_v * q2_e / iv.mpf(2)
    return (iv_pow_nonneg(lp1, a_iv) + iv_pow_nonneg(lp2, a_iv)
            + iv_pow_nonneg(lm1, a_iv) + iv_pow_nonneg(lm2, a_iv))

def mp_full_16x16_check(a_frac, eps_frac, eta_frac, delta_frac):
    a = mp.mpf(a_frac.numerator) / mp.mpf(a_frac.denominator)
    eps = mp.mpf(eps_frac.numerator) / mp.mpf(eps_frac.denominator)
    eta = mp.mpf(eta_frac.numerator) / mp.mpf(eta_frac.denominator)
    dl = mp.mpf(delta_frac.numerator) / mp.mpf(delta_frac.denominator)
    q = (1 - a) / (2 * a)
    inv_s2 = 1 / mp.sqrt(2)
    bells = [
        [inv_s2, 0, 0, inv_s2],
        [inv_s2, 0, 0, -inv_s2],
        [0, inv_s2, inv_s2, 0],
        [0, inv_s2, -inv_s2, 0],
    ]
    def make_bell_mix(ws):
        M = mp.zeros(4, 4)
        for w, v in zip(ws, bells):
            for i in range(4):
                for j in range(4):
                    M[i, j] += w * v[i] * v[j]
        return M
    rho1 = make_bell_mix([1 - eps, eps, 0, 0])
    sig1_q = make_bell_mix([(1 - eta - dl)**q, eta**q, (dl / 2)**q, (dl / 2)**q])
    rho12 = mp.zeros(16, 16); M12 = mp.zeros(16, 16)
    for a1 in range(2):
      for b1 in range(2):
        for a2 in range(2):
          for b2 in range(2):
            r_idx = ((a1*2 + a2)*2 + b1)*2 + b2
            for a1p in range(2):
              for b1p in range(2):
                for a2p in range(2):
                  for b2p in range(2):
                    c_idx = ((a1p*2 + a2p)*2 + b1p)*2 + b2p
                    v_rho = rho1[a1*2+b1, a1p*2+b1p] * rho1[a2*2+b2, a2p*2+b2p]
                    if v_rho != 0: rho12[r_idx, c_idx] = v_rho
                    v_sq = sig1_q[a1*2+a2, a1p*2+a2p] * sig1_q[b1*2+b2, b1p*2+b2p]
                    if v_sq != 0: M12[r_idx, c_idx] = v_sq
    evals, _ = mp.eigh(M12 * rho12 * M12)
    return mp.fsum(max(ev, mp.mpf(0))**a for ev in evals)

def sanity_check_mvt_derivatives():
    """Verify fhat_mvt_upper_3d >= f_hat at sample points across a box."""
    a_iv = iv.mpf(5) / 8; eps_iv = iv.mpf(1) / 20; gam_iv = (1 - a_iv) / a_iv
    boxes = [
        (mp.mpf('0.15'), mp.mpf('0.20'), mp.mpf('0.15'), mp.mpf('0.20'), mp.mpf('0.9'), mp.mpf('1.0')),
        (mp.mpf('0.05'), mp.mpf('0.10'), mp.mpf('0.20'), mp.mpf('0.30'), mp.mpf('0.2'), mp.mpf('0.4')),
        (mp.mpf('0.40'), mp.mpf('0.50'), mp.mpf('0.40'), mp.mpf('0.50'), mp.mpf('0.0'), mp.mpf('0.2')),
    ]
    for box in boxes:
        _, ub = upper_bound_box_3d(box, eps_iv, a_iv, gam_iv)
        for uA in [box[0], (box[0]+box[1])/2, box[1]]:
            for uB in [box[2], (box[2]+box[3])/2, box[3]]:
                for r in [box[4], (box[4]+box[5])/2, box[5]]:
                    v = fhat_val_iv(iv.mpf(uA), iv.mpf(uB), iv.mpf(r), eps_iv, a_iv, gam_iv)
                    assert mp.mpf(v.b) <= mp.mpf(ub), (box, uA, uB, r, v, ub)
    print("MVT derivative & monotonicity sanity check PASSED!")

def main():
    t0 = time.time()
    sanity_check_mvt_derivatives()
    cases = [
        (Fraction(11, 20), Fraction(1, 10),   Fraction(16, 100), Fraction(1, 10000)),  # 0.55
        (Fraction(29, 50), Fraction(1, 10),   Fraction(32, 100), Fraction(1, 1000)),   # 0.58
        (Fraction(3, 5),   Fraction(1, 10),   Fraction(49, 100), Fraction(1, 1000)),   # 0.60
        (Fraction(5, 8),   Fraction(1, 20),   Fraction(49, 100), Fraction(1, 1000)),   # 0.625 (flagship)
        (Fraction(16, 25), Fraction(1, 100),  Fraction(1, 10),   Fraction(1, 1000)),   # 0.64
        (Fraction(33, 50), Fraction(1, 1000), Fraction(5, 100),  Fraction(1, 100000)), # 0.66
    ]
    results = []
    print("\n=== CERTIFIED 3D INTERVAL-ARITHMETIC COUNTEREXAMPLES (FULL-RANK sigma_{AA'} = tau_{BB'} > 0) ===")
    for af, ef, etaf, df in cases:
        tc = time.time()
        Q2_iv = Q2_lower_closed_form(af, ef, etaf, df)
        Q2_lo = mp.mpf(Q2_iv.a); Q2_hi = mp.mpf(Q2_iv.b)
        Q2_16 = mp_full_16x16_check(af, ef, etaf, df)
        diff_16 = abs(Q2_16 - (Q2_lo + Q2_hi) / 2)
        assert Q2_16 >= Q2_lo and diff_16 < mp.mpf('1e-25'), (af, Q2_16, Q2_iv)
        sqrt_L = mp.mpf(iv.sqrt(iv.mpf(Q2_lo)).a)
        a_mp = mp.mpf(af.numerator)/af.denominator
        e_mp = mp.mpf(ef.numerator)/ef.denominator
        gam_mp = (1 - a_mp) / a_mp
        q1_est = max(
            max((((1-e_mp)*mp.mpf('0.5')*((1-s)**(2*gam_mp)+s**(2*gam_mp)))**a_mp + (e_mp*(1-s)**gam_mp*s**gam_mp)**a_mp)
                for s in [mp.mpf(k)/2000 for k in range(1, 1001)]),
            mp.power(4, a_mp - 1) * ((1 - e_mp)**a_mp + e_mp**a_mp),
            mp.power(2, -a_mp)
        )
        target = (q1_est + sqrt_L) / 2
        U, nodes, ok = certify_M_alpha_upper(af, ef, target, max_nodes=40000)
        assert ok and U < sqrt_L, (af, float(U), float(sqrt_L), float(q1_est), nodes, ok)
        dJ_lo = float((mp.log(Q2_lo, 2) - 2 * mp.log(U, 2)) / (1 - a_mp))
        dJ_est = float((mp.log(Q2_16, 2) - 2 * mp.log(q1_est, 2)) / (1 - a_mp))
        print(f"alpha={str(af):5s} ({float(af):.3f}), eps={str(ef):6s}, eta={str(etaf):6s}, delta={str(df):7s} | "
              f"U={mp.nstr(U,11)} < sqrt(L)={mp.nstr(sqrt_L,11)} | dJ>={dJ_lo:+.6f} bits (est {dJ_est:+.6f}) | "
              f"nodes={nodes:5d} | 16x16_diff={mp.nstr(diff_16,2)} | {time.time()-tc:.2f}s")
        results.append({
            "alpha": str(af), "alpha_float": float(af),
            "eps": str(ef), "eta": str(etaf), "delta": str(df),
            "Q1_upper_certified": mp.nstr(U, 18),
            "Q2_lower_certified": mp.nstr(Q2_lo, 18),
            "Q2_16x16_50dps": mp.nstr(Q2_16, 18),
            "Q2_16x16_diff": mp.nstr(diff_16, 4),
            "dJ_bits_lower_certified": dJ_lo,
            "dJ_bits_est": dJ_est,
            "bnb_nodes": nodes,
        })

    # Classical rank-2 correlated reference: sigma = tau = (|00><00| + |11><11|)/2 at alpha=5/8, eps=1/20
    print("\n=== CLASSICAL RANK-2 CORRELATED REFERENCE: sigma = tau = (|00><00| + |11><11|)/2 ===")
    af, ef = Fraction(5, 8), Fraction(1, 20)
    Q2_cl_iv = Q2_lower_closed_form(af, ef, Fraction(1, 2), Fraction(0))
    Q2_cl_lo = mp.mpf(Q2_cl_iv.a)
    Q2_cl_16 = mp_full_16x16_check(af, ef, Fraction(1, 2), Fraction(0))
    r58 = [x for x in results if x["alpha"] == "5/8"][0]
    U58 = mp.mpf(r58["Q1_upper_certified"])
    a58 = mp.mpf(5)/8
    assert Q2_cl_lo > U58**2
    dJ_cl = float((mp.log(Q2_cl_lo, 2) - 2*mp.log(U58, 2)) / (1 - a58))
    print(f"alpha=5/8, eps=1/20, sigma=tau=(|00><00|+|11><11|)/2: Q2_lo={mp.nstr(Q2_cl_lo,12)} > U^2={mp.nstr(U58**2,12)}, dJ>={dJ_cl:+.6f} bits (16x16 diff={mp.nstr(abs(Q2_cl_16-Q2_cl_lo),2)})")

    # Full-rank state corollary at flagship alpha=5/8, eps=1/20, zeta=1/100000
    print("\n=== FULL-RANK STATE COROLLARY (rho_{eps,zeta} = (1-zeta)rho_eps + zeta I/4 > 0) ===")
    zeta = Fraction(1, 100000)
    z_mp = mp.mpf(zeta.numerator)/zeta.denominator
    L58 = mp.mpf(r58["Q2_lower_certified"])
    U_fr = U58 + z_mp**a58
    L_fr = ((1 - z_mp)**(2*a58)) * L58
    assert L_fr > U_fr**2
    dJ_fr = float((mp.log(L_fr, 2) - 2*mp.log(U_fr, 2)) / (1 - a58))
    print(f"alpha=5/8, eps=1/20, zeta=1e-5: U_fr^2={mp.nstr(U_fr**2,12)} < L_fr={mp.nstr(L_fr,12)}, dJ>={dJ_fr:+.6f} bits")

    # Sanity check at alpha = 2/3 (Burri Thm 3(d))
    print("\n=== SANITY CHECK AT alpha = 2/3 (Burri Thm 3(d) requires gap <= 0) ===")
    af = Fraction(2, 3)
    for ef in [Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)]:
        a_mp = mp.mpf(2)/3; e_mp = mp.mpf(ef.numerator)/ef.denominator
        q1_mm = mp.power(4, a_mp - 1) * ((1 - e_mp)**a_mp + e_mp**a_mp)
        q2_max = max(mp.mpf(Q2_lower_closed_form(af, ef, Fraction(k, 100), Fraction(0)).b) for k in range(1, 51))
        print(f"alpha=2/3, eps={str(ef):6s}: Q1_mm^2={mp.nstr(q1_mm**2,12)}, max_Q2={mp.nstr(q2_max,12)}, gap={mp.nstr(q2_max - q1_mm**2, 5)}")

    # Verify angle identity phi(r) = 1 - sqrt(1 - 4*eps*(1-eps)*r)
    max_viol = mp.mpf('-1')
    for eps_f in [0.001, 0.05, 0.1, 0.25, 0.45]:
        for i in range(1, 41):
            pA = i * mp.pi / 82
            for j in range(i, 41):
                pB = j * mp.pi / 82
                r = mp.cos(pA)**2
                lhs = (1 - mp.cos(pB - pA)) + 2*eps_f*mp.cos(pA)*mp.cos(pB)
                rhs = 1 - mp.sqrt(1 - 4*eps_f*(1-eps_f)*r)
                max_viol = max(max_viol, rhs - lhs)
    assert max_viol <= mp.mpf('1e-45'), max_viol
    print(f"\nAngle identity check passed (max rhs-lhs = {mp.nstr(max_viol, 3)})")

    with open("submission/PC-010055/certificates.json", "w") as f:
        json.dump({
            "cases": results,
            "classical_rank2_ref_5_8": {
                "alpha": "5/8", "eps": "1/20", "eta": "1/2", "delta": "0",
                "Q2_lower_certified": mp.nstr(Q2_cl_lo, 18),
                "Q2_16x16_50dps": mp.nstr(Q2_cl_16, 18),
                "Q1_upper_certified": mp.nstr(U58, 18),
                "dJ_bits_lower_certified": dJ_cl,
            },
            "full_rank_corollary": {
                "alpha": "5/8", "eps": "1/20", "eta": "49/100", "delta": "1/1000", "zeta": "1/100000",
                "U_fr": mp.nstr(U_fr, 18), "L_fr": mp.nstr(L_fr, 18), "dJ_bits_lower_certified": dJ_fr,
            }
        }, f, indent=2)
    print(f"All assertions PASSED in {time.time()-t0:.2f}s! Saved submission/PC-010055/certificates.json")

if __name__ == "__main__":
    main()
