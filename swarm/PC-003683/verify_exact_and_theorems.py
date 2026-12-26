#!/usr/bin/env python3
"""
High-precision numerical checks of formulas used in the analytic bounds:
  1. Modified identity & q-deformed crossing inputs (arXiv:2210.07272, (1.9)-(1.10), (1.12), App. A, B, F).
  2. Exact large-N U(N) fundamental boson & fermion S-matrices (arXiv:1404.6373 §3.2-3.3, §4.4-4.5, §4.8-4.10, §6.3, §7.2-7.3),
     including unitarity, Bose-Fermi duality, threshold-to-fermion duality, analyticity, bound-state pole/residue,
     and finite-N unitarity residual.
  3. Trigonometric crossing factors for Type I U(N)_k (and phase shifts for SU(N)_k, Type II).
  4. Exact closed-form dual optimality kernels K(s; m_B^2, lam) (Theorem 1) and K_inf(s; lam) (Theorem 2).

Run with:
  python3 verify_exact_and_theorems.py
"""
import json
import os
import mpmath as mp

mp.mp.dps = 50
M = mp.mpf(1)  # Set particle mass m = c_B = |c_F| = 1


def H_M(s, m=M):
    """One-loop scalar bubble H^M in section 2.3, for s off the physical cut."""
    if s == 0:
        return 1 / (8 * mp.pi * m)
    sq = mp.sqrt(s)
    if abs(sq) < m:
        # Avoid cancellation in the logarithm as the two arguments coalesce.
        return mp.atanh(sq / (2 * m)) / (4 * mp.pi * sq)
    z = (mp.mpf('0.5') + m / sq) / (-mp.mpf('0.5') + m / sq)
    return mp.log(z) / (8 * mp.pi * sq)


def T_boson_singlet(s, lam, b4t, m=M):
    """
    Regular (non-AB, non-delta) singlet amplitude W_1(sqrt(s)) = (sin(pi*lam)/(pi*lam)) * j^M(sqrt(s))
    from section 2.3, where b4t = 2*pi*lam^2*m - b4.
    Valid for all lam in (-1, 1) (with smooth lam->0 limit) and all s in C \\ [4m^2, inf).
    """
    lam = mp.mpf(lam)
    if lam == 0:
        b4 = -b4t
        return -b4 / (1 + b4 * H_M(s, m))
    sq = mp.sqrt(s)
    a = 4 * mp.pi * lam * sq
    arg = a * H_M(s, m)
    # Numerically stable equivalent of ((a+b4t) + (b4t-a)*exp(2*arg)) / ((a+b4t) - (b4t-a)*exp(2*arg)):
    # Divide num and den by exp(arg): (b4t*cosh(arg) - a*sinh(arg)) / (a*cosh(arg) - b4t*sinh(arg))
    if sq == 0:
        hm0 = 1 / (8 * mp.pi * m)
        return 4 * mp.sin(mp.pi * lam) * b4t / (4 * mp.pi * lam * (1 - b4t * hm0))
    return 4 * sq * mp.sin(mp.pi * lam) * (b4t * mp.cosh(arg) - a * mp.sinh(arg)) / (a * mp.cosh(arg) - b4t * mp.sinh(arg))


def T_boson_inf(s, lam, m=M):
    """Critical boson (b4 -> +inf, b4t -> -inf) = dual massive fermion singlet amplitude."""
    lam = mp.mpf(lam)
    if lam == 0:
        return -1 / H_M(s, m)
    sq = mp.sqrt(s)
    arg = 4 * mp.pi * lam * sq * H_M(s, m)
    if sq == 0:
        return -8 * mp.pi * m * mp.sin(mp.pi * lam) / (mp.pi * lam)
    return -4 * sq * mp.sin(mp.pi * lam) * mp.cosh(arg) / mp.sinh(arg)


def S0_singlet(s, lam, T_val):
    """m=0 partial wave S_I^{(0)}(s) = cos(pi*lam) + i*T(s)/(4*sqrt(s))."""
    return mp.cos(mp.pi * mp.mpf(lam)) + 1j * T_val / (4 * mp.sqrt(s))


def b4t_for_pole(sB, lam, m=M):
    """b4_tilde fixing the singlet bound-state pole at s = sB in (0, 4m^2).
    Note: b4t = 2*pi*lam^2*m - b4 -> -b4 = +1/H_M(sB) as lam -> 0 (matching lim lam->0 a*coth(a*H_M))."""
    lam = mp.mpf(lam)
    if lam == 0:
        return 1 / H_M(sB, m)
    sq = mp.sqrt(sB)
    arg = 4 * mp.pi * lam * sq * H_M(sB, m)
    return 4 * mp.pi * lam * sq * mp.cosh(arg) / mp.sinh(arg)


def exact_gB2(sB, lam, m=M):
    """
    Exact singlet bound-state coupling g_B^2 = -Res_{s=sB} T_boson_singlet(s) > 0.
    Uses mpmath differentiation of the denominator at fixed pole parameter.
    """
    sB = mp.mpf(sB)
    lam = mp.mpf(lam)
    if lam == 0:
        dH = mp.diff(lambda s: H_M(s, m), sB)
        return 1 / dH
    b4t = b4t_for_pole(sB, lam, m)
    sq = mp.sqrt(sB)
    a = 4 * mp.pi * lam * sq
    arg = a * H_M(sB, m)
    num = 4 * sq * mp.sin(mp.pi * lam) * (b4t * mp.cosh(arg) - a * mp.sinh(arg))
    den_fn = lambda s: (4 * mp.pi * lam * mp.sqrt(s) * mp.cosh(4 * mp.pi * lam * mp.sqrt(s) * H_M(s, m))
                        - b4t * mp.sinh(4 * mp.pi * lam * mp.sqrt(s) * H_M(s, m)))
    dden = mp.diff(den_fn, sB)
    return -num / dden


def K_kernel(s, b4t, lam, m=M):
    """Exact dual optimality kernel for Theorem 1 (double zero at s = sB, K/S_*^* > 0 on s > 4m^2)."""
    lam = mp.mpf(lam)
    if lam == 0:
        # b4t = +1/H_M(sB), so 1 - b4t*H_M(s) = 1 - H_M(s)/H_M(sB) vanishes at s = sB!
        return (1 - b4t * H_M(s, m)) ** 2
    sq = mp.sqrt(s)
    arg = 4 * mp.pi * lam * sq * H_M(s, m)
    sh_over_a = H_M(s, m) if sq == 0 else mp.sinh(arg) / (4 * mp.pi * lam * sq)
    bracket = mp.cosh(arg) - b4t * sh_over_a
    return (mp.pi * lam / mp.sin(mp.pi * lam)) * bracket ** 2


def K_inf(s, lam, m=M):
    """Exact decaying dual optimality kernel for Theorem 2 (K_inf = O(1/s) at infinity)."""
    lam = mp.mpf(lam)
    if lam == 0:
        return H_M(s, m) ** 2
    sq = mp.sqrt(s)
    arg = 4 * mp.pi * lam * sq * H_M(s, m)
    sh_over_a = H_M(s, m) if sq == 0 else mp.sinh(arg) / (4 * mp.pi * lam * sq)
    return (mp.pi * lam / mp.sin(mp.pi * lam)) * sh_over_a ** 2


def qnum(n, kappa):
    return mp.sin(mp.pi * n / kappa) / mp.sin(mp.pi / kappa)


def j_eucl(q, b4t, lam):
    """Euclidean j(q) from 1404.6373, eqs. (4.14)-(4.15), at unit mass."""
    q = mp.mpf(q)
    lam = mp.mpf(lam)
    if q == 0:
        return b4t / (1 - b4t / (8 * mp.pi))
    if lam == 0:
        return b4t / (1 - b4t * mp.atan(q / 2) / (4 * mp.pi * q))
    a = 4 * mp.pi * lam * q
    # The exponential in (4.15) is exp(2 i ang). The trigonometric
    # numerator and denominator each contain the HALF angle of this phase.
    ang = lam * mp.atan(q / 2)
    return a * (b4t * mp.cos(ang) + a * mp.sin(ang)) / (a * mp.cos(ang) - b4t * mp.sin(ang))


def j_exponential(q, b4t, lam):
    """Direct evaluation of (4.15) for q > 0, lambda != 0.

    The denominator cancels to order q near zero. Keep guard digits here
    to compare the independent evaluations down to q = 1e-12.
    """
    with mp.extradps(20):
        h = mp.atan(q / 2) / (4 * mp.pi * q)
        ia = 4j * mp.pi * lam * q
        left = b4t + ia
        right = (b4t - ia) * mp.exp(2 * ia * h)
        return ia * (left + right) / (left - right)


def kernel_integrals(lam, b4t, sB, s_star):
    """Cut integrals using sqrt(x) = 2 coth(u) on the upper lip.

    Write v=tanh(u), w=sech(u). Then |dx/du|=8w^2/v^3,
    alpha=lambda*(u+i*pi/2) and sqrt(4-x-i0)=-2i*w/v.
    Evaluating the lip directly avoids an i*epsilon regulator near threshold.
    """
    norm = 1 / mp.sincpi(lam)

    def integrand(u, what):
        v, w = mp.tanh(u), mp.sech(u)
        z = u + 0.5j * mp.pi
        h = (mp.sinh(lam * z) / lam if lam else z) / (8 * mp.pi)
        if what == "lower":
            # K_inf = norm * (v*h)^2.
            return 8 * norm * w**2 * v * (h**2).imag / (4 - s_star * v**2)
        K = norm * (mp.cosh(lam * z) - b4t * v * h)**2
        if what == "pole":
            return 8 * w**2 * v**3 * K.imag / (4 - sB * v**2)**3
        return -16 * w**3 * K.real / (4 - sB * v**2)**2

    def integral(what):
        return mp.quad(lambda u: integrand(u, what), [0, 1, mp.inf]) / mp.pi

    return integral("pole"), integral("null"), integral("lower") if lam >= 0 else None


def main():
    out = {}

    # 1. Exact unitarity |S_I^{(0)}(s)| == 1 for s > 4m^2
    max_unit_err = mp.mpf(0)
    for lam in [mp.mpf('0.0'), mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75'), mp.mpf('0.9'), mp.mpf('-0.4')]:
        for b4t in [mp.mpf('-10'), mp.mpf('0'), mp.mpf('10'), mp.mpf('20')]:
            for sv in [4.0001, 4.5, 6.0, 10.0, 100.0, 1e6]:
                s = mp.mpc(sv, mp.mpf('1e-45'))
                S0 = S0_singlet(s, lam, T_boson_singlet(s, lam, b4t))
                max_unit_err = max(max_unit_err, abs(abs(S0) - 1))
        for sv in [4.0001, 4.5, 6.0, 10.0, 100.0, 1e6]:
            s = mp.mpc(sv, mp.mpf('1e-45'))
            S0 = S0_singlet(s, lam, T_boson_inf(s, lam))
            max_unit_err = max(max_unit_err, abs(abs(S0) - 1))
    out['max_unitarity_err_50dps'] = float(max_unit_err)
    print(f"[1] Max ||S_I^(0)(s+i0)| - 1| = {mp.nstr(max_unit_err, 4)}")

    # 2. Critical Bose-Fermi relation, with both signs of the coupling.
    # Using exact analytic continuation q = sqrt(-t) -> -i*sqrt(s + i*0):
    # Use sgn(m_F) = sgn(lam_F), so lam_B = lam_F - sgn(m_F).
    max_bf_err = mp.mpf(0)
    for lamF in [sign * mp.mpf(x) for sign in (-1, 1) for x in ('0.1', '0.2', '0.5', '0.8', '0.9')]:
        lamB = lamF - mp.sign(lamF)
        for sv in [4.5, 9.0, 25.0, 100.0]:
            s = mp.mpc(sv, mp.mpf('1e-45'))
            sq = mp.sqrt(s)
            SB0 = S0_singlet(s, lamB, T_boson_inf(s, lamB))
            q_eps = -1j * sq
            ln_val = mp.log((1 + 1j * q_eps / 2) / (1 - 1j * q_eps / 2))
            E_F = mp.exp((lamF - mp.sign(lamF)) * ln_val)
            SF0 = mp.cos(mp.pi * lamF) + 1j * mp.sin(mp.pi * lamF) * (1 + E_F) / (1 - E_F)
            max_bf_err = max(max_bf_err, abs(SB0 + SF0))
    out['max_bose_fermi_duality_err_50dps'] = float(max_bf_err)
    print(f"[2] Max |S_S^B(lam_B, b4=inf) + S_S^F(lam_F)| = {mp.nstr(max_bf_err, 4)}")

    # 3. Exact threshold-to-fermion duality: T_*(s; b4t=8*pi*lam, lam) == -T_inf(s; 1 - lam)
    max_thresh_err = mp.mpf(0)
    for lam in [mp.mpf('0.05'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75'), mp.mpf('0.95')]:
        for sv in [mp.mpf('-5'), mp.mpf('-0.5'), mp.mpf('0.5'), mp.mpf('4') / 3, mp.mpf('2'), mp.mpf('3.5'), mp.mpc('10', '1e-45')]:
            err = abs(T_boson_singlet(sv, lam, 8 * mp.pi * lam) + T_boson_inf(sv, 1 - lam))
            max_thresh_err = max(max_thresh_err, err)
    out['max_thresh_duality_err_50dps'] = float(max_thresh_err)
    print(f"[3] Max |T_thresh(s; lam) + T_inf(s; 1-lam)| = {mp.nstr(max_thresh_err, 4)}")

    # 4. Exact analyticity in C \ [4m^2, inf): no left-hand cut, winding=0, Cauchy check
    max_lhc_err = mp.mpf(0)
    max_cauchy_err = mp.mpf(0)
    max_wind_err = mp.mpf(0)
    s0 = mp.mpf(2)
    s_of_rho = lambda r: 4 - (4 - s0) * ((1 - r) / (1 + r)) ** 2
    for lam in [mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75')]:
        sB = mp.mpf('2.0')
        b4t = b4t_for_pole(sB, lam)
        for sv in [-10, -1, -0.1]:
            tp = T_boson_singlet(mp.mpc(sv, mp.mpf('1e-45')), lam, b4t)
            tm = T_boson_singlet(mp.mpc(sv, -mp.mpf('1e-45')), lam, b4t)
            max_lhc_err = max(max_lhc_err, abs(tp - tm), abs(tp.imag))
        F = lambda r: (s_of_rho(r) - sB) * T_boson_singlet(s_of_rho(r), lam, b4t) / mp.sqrt(4 - s_of_rho(r))
        Npts, R = 600, mp.mpf('0.8')
        phis = [2 * mp.pi * k / Npts for k in range(Npts)]
        vals = [F(R * mp.exp(1j * ph)) for ph in phis]
        wind = sum(mp.arg(vals[(k + 1) % Npts] / vals[k]) for k in range(Npts)) / (2 * mp.pi)
        max_wind_err = max(max_wind_err, abs(wind))
        r_test = mp.mpf('0.2')
        cauchy = sum(vals[k] * (R * mp.exp(1j * phis[k])) / (R * mp.exp(1j * phis[k]) - r_test) for k in range(Npts)) / Npts
        max_cauchy_err = max(max_cauchy_err, abs(F(r_test) - cauchy))
    out['analyticity'] = {
        'max_lhc_disc_and_imag': float(max_lhc_err),
        'max_abs_winding': float(max_wind_err),
        'max_cauchy_err': float(max_cauchy_err),
    }
    print(f"[4] LHC disc={mp.nstr(max_lhc_err, 3)}, |winding|={mp.nstr(max_wind_err, 3)}, Cauchy err={mp.nstr(max_cauchy_err, 3)}")

    # 5. Exact critical b4 couplings and exact bound-state coupling g_B^2 table (plus lambda=0.5 closed form!)
    crit_checks = []
    for lam in [mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75')]:
        b4_0 = 2 * mp.pi * lam ** 2 - b4t_for_pole(mp.mpf('1e-16'), lam)
        b4_4 = 2 * mp.pi * lam ** 2 - b4t_for_pole(mp.mpf(4) - mp.mpf('1e-16'), lam)
        with mp.workdps(60):
            lam60 = mp.mpf(str(float(lam)))
            b4_4_tight = 2 * mp.pi * lam60 ** 2 - b4t_for_pole(mp.mpf(4) - mp.mpf('1e-30'), lam60)
            ex4_60 = -2 * mp.pi * lam60 * (4 - lam60)
        crit_checks.append({
            'lam': float(lam),
            'b4_mB0': float(b4_0), 'b4_mB0_exact': float(-2 * mp.pi * (4 - lam ** 2)),
            'b4_mB2': float(b4_4), 'b4_mB2_exact': float(-2 * mp.pi * lam * (4 - lam)),
            'b4_sB4_m1e30_abs_err': float(abs(b4_4_tight - ex4_60)),
        })
    out['critical_b4'] = crit_checks

    exact_gB2_table = {}
    for lam_f in [0.0, 0.05, 0.1, 0.12, 0.15, 0.2, 0.25, 0.35, 0.5, 0.75, 0.9]:
        lam = mp.mpf(str(lam_f))
        row = {}
        for sB_f in [0.5, 1.0, 2.0, 3.0, 3.5]:
            sB = mp.mpf(str(sB_f))
            g2 = exact_gB2(sB, lam)
            row[str(sB_f)] = float(g2)
            if lam_f == 0.5:
                closed = 16 * (4 - sB) * (2 + mp.sqrt(4 - sB))
                assert abs(g2 - closed) < mp.mpf('1e-44'), f"lam=0.5 mismatch at sB={sB_f}"
        exact_gB2_table[str(lam_f)] = row
    out['exact_gB2_table'] = exact_gB2_table
    print(f"[5] Exact g_B^2 table verified (lam=0.5 matches 16(4-sB)(2+sqrt(4-sB)) to <1e-44). g_B^2(lam=0.5, sB=2) = {exact_gB2_table['0.5']['2.0']:.10f}")

    # 6. Exact finite-(N, k) q-deformed crossing of relativistic Aharonov-Bohm terms
    # Type I U(N)_k: nu_s = -1/kappa, nu_a = +1/kappa, nu_Adj = 0, nu_I = lam = N/kappa
    # SU(N)_k: nu_Adj = -1/(N*kappa), nu_I = lam - 1/(N*kappa)
    # Type II U(N)_k: nu_Adj = +1/(|k|*kappa), nu_I = lam + 1/(|k|*kappa)
    ab_checks = []
    for N, k in [(3, 5), (5, 7), (10, 10), (20, 60), (50, 50), (100, 100)]:
        kap = abs(k) + N
        lam = mp.mpf(N) / kap
        c_Is = qnum(N + 1, kap) / qnum(2, kap)
        c_Ia = qnum(N - 1, kap) / qnum(2, kap)
        c_As = 1 / qnum(2, kap)
        c_Aa = -1 / qnum(2, kap)
        sk = mp.sin(mp.pi / kap)
        I_sing = (c_Is + c_Ia) * sk
        I_reg = (c_Ia - c_Is) * sk
        A_sing = (c_As + c_Aa) * sk
        A_reg = (c_Aa - c_As) * sk
        ab_checks.append({
            'N': N, 'k': k, 'kappa': kap, 'lam': float(lam),
            'I_sing_err': float(abs(I_sing - mp.sin(mp.pi * lam))),
            'I_reg_err': float(abs(I_reg + mp.cos(mp.pi * lam) * mp.tan(mp.pi / kap))),
            'A_sing_err': float(abs(A_sing)),
            'A_reg_err': float(abs(A_reg + mp.tan(mp.pi / kap))),
            'SUN_nuI_shift': float(mp.mpf(-1) / (N * kap)),
            'TypeII_nuI_shift': float(mp.mpf(1) / (abs(k) * kap)),
        })
    out['q_crossing_AB_checks'] = ab_checks
    max_ab_err = max(max(r['I_sing_err'], r['I_reg_err'], r['A_sing_err'], r['A_reg_err']) for r in ab_checks)
    print(f"[6] Max finite-(N,k) q-deformed AB crossing error (Type I U(N)_k) = {max_ab_err:.3e}")

    # 7. Verification of Theorem 1 kernel K(s; sB, lam) and Theorem 2 kernel K_inf(s; lam)
    th1_checks = []
    th2_checks = []
    sB = mp.mpf(2)
    s_star = mp.mpf(4) / 3
    for lam_f in [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, -0.4]:
        lam = mp.mpf(str(lam_f))
        b4t = b4t_for_pole(sB, lam)
        k0 = abs(K_kernel(sB, b4t, lam))
        k1 = abs(mp.diff(lambda s: K_kernel(s, b4t, lam), sB, 1))
        c = mp.diff(lambda s: K_kernel(s, b4t, lam), sB, 2) / 2
        # Check K(s+i0)/S_*^* > 0 on s > 4
        min_pos, max_ph = mp.inf, mp.mpf(0)
        for sv in [4.0001, 4.2, 5.0, 10.0, 100.0, 1e5]:
            s = mp.mpc(sv, mp.mpf('1e-45'))
            S0 = S0_singlet(s, lam, T_boson_singlet(s, lam, b4t))
            rat = K_kernel(s, b4t, lam) / mp.conj(S0)
            min_pos = min(min_pos, rat.real)
            max_ph = max(max_ph, abs(rat.imag / rat.real))
        # Check Cauchy identity on dT = 1/(sB - s):
        # Res_{s=sB} [K(s)/(sB-s)/(s-sB)^2] = -c, and UHP contour gives c = (1/pi) int_4^inf Im(K(s+i0))/(s-sB)^3 ds
        rhs_c, null_sq, rhs2 = kernel_integrals(lam, b4t, sB, s_star)
        assert abs(c - rhs_c) < mp.mpf('1e-40') and abs(null_sq) < mp.mpf('1e-40')
        pred_inf = mp.mpf(1) if lam == 0 else (mp.pi * lam / 2) / mp.tan(mp.pi * lam / 2)
        k_inf_val = K_kernel(mp.mpc('1e14', '1e-10'), b4t, lam).real
        th1_checks.append({
            'lam': lam_f, 'K_at_sB': float(k0), 'Kp_at_sB': float(k1),
            'c': float(c), 'cauchy_rhs': float(rhs_c),
            'cauchy_rel_err': float(abs(c - rhs_c) / abs(c)),
            'null_sqrt_err': float(abs(null_sq)),
            'min_K_over_Sconj': float(min_pos), 'max_phase_err': float(max_ph),
            'K_inf_num': float(k_inf_val), 'K_inf_exact': float(pred_inf),
        })
        if lam_f >= 0:
            # Theorem 2 kernel check
            min_pos2, max_ph2 = mp.inf, mp.mpf(0)
            for sv in [4.0001, 4.2, 5.0, 10.0, 100.0, 1e5]:
                s = mp.mpc(sv, mp.mpf('1e-45'))
                S0 = S0_singlet(s, lam, T_boson_inf(s, lam))
                rat = K_inf(s, lam) / mp.conj(S0)
                min_pos2 = min(min_pos2, rat.real)
                max_ph2 = max(max_ph2, abs(rat.imag / rat.real))
            lhs2 = K_inf(s_star, lam)
            assert abs(lhs2 - rhs2) < mp.mpf('1e-40')
            th2_checks.append({
                'lam': lam_f, 'K_inf_at_4_3': float(lhs2), 'cauchy_rhs': float(rhs2),
                'cauchy_rel_err': float(abs(lhs2 - rhs2) / lhs2),
                'min_K_over_Sconj': float(min_pos2), 'max_phase_err': float(max_ph2),
                'T_inf_at_4_3': float(T_boson_inf(s_star, lam).real),
                'T_thresh_at_4_3': float(-T_boson_inf(s_star, 1 - lam).real),
                'T_inf_at_2': float(T_boson_inf(mp.mpf(2), lam).real),
                'T_thresh_at_2': float(-T_boson_inf(mp.mpf(2), 1 - lam).real),
            })
    out['theorem1_kernel_checks'] = th1_checks
    out['theorem2_kernel_checks'] = th2_checks
    print("[7] Theorem 1 kernel checks (lam=0.0, 0.25, 0.5, 0.75):")
    for r in th1_checks:
        if r['lam'] in (0.0, 0.25, 0.5, 0.75):
            print(f"    lam={r['lam']:4.2f}: c={r['c']:.6f}, cauchy_err={r['cauchy_rel_err']:.2e}, min(K/S*)={r['min_K_over_Sconj']:.4f}, ph={r['max_phase_err']:.2e}, null_sq={r['null_sqrt_err']:.2e}")
    print("    Theorem 2 kernel checks (lam=0.0, 0.25, 0.5, 0.75):")
    for r in th2_checks:
        if r['lam'] in (0.0, 0.25, 0.5, 0.75):
            print(f"    lam={r['lam']:4.2f}: K_inf(4/3)={r['K_inf_at_4_3']:.6f}, cauchy_err={r['cauchy_rel_err']:.2e}, ph={r['max_phase_err']:.2e}, [T_inf, T_thresh](4/3)=[{r['T_inf_at_4_3']:.4f}, {r['T_thresh_at_4_3']:.4f}]")

    # 8. Adjoint diagnostic from inserting the leading large-N amplitude at finite N
    finN_res = []
    spacelike = []
    for lam_f in [0.0, 0.25, 0.5, 0.75]:
        lam = mp.mpf(str(lam_f))
        b4t = b4t_for_pole(mp.mpf(2), lam)
        j0 = j_eucl(0, b4t, lam)
        qs = list(map(mp.mpf, ['0', '1e-12', '0.1', '1', '10']))
        err = max(abs(mp.sincpi(lam) * j_eucl(q, b4t, lam)
                      - T_boson_singlet(-q**2, lam, b4t)) for q in qs)
        limit_err = abs(j_eucl(mp.mpf('1e-12'), b4t, lam) - j0)
        assert err < mp.mpf('1e-40') and limit_err < mp.mpf('1e-20')
        spacelike.append({'lam': lam_f, 'max_abs_err': float(err),
                          'abs_j_1e-12_minus_j0': float(limit_err)})
        if lam:
            exp_err = max(abs(j_eucl(q, b4t, lam) - j_exponential(q, b4t, lam)) for q in qs[1:])
            assert exp_err < mp.mpf('1e-40')
            spacelike[-1]['max_abs_err_exponential'] = float(exp_err)
        for N_r in [10, 20, 50, 100]:
            viol = mp.sqrt(1 + (j0 / (8 * N_r)) ** 2) - 1
            finN_res.append({'lam': lam_f, 'N': N_r, 'j0': float(j0), 'viol_Adj_4plus': float(viol), 'N2_times_viol': float(viol * N_r ** 2)})
    out['exact_1404_finite_N_Adj_residual'] = finN_res
    out['spacelike_j_checks'] = spacelike
    print(f"[8] Leading-amplitude diagnostic |S_Adj(4^+)|-1 at lam=0.5, N=100: { [r['viol_Adj_4plus'] for r in finN_res if r['lam']==0.5 and r['N']==100][0]:.3e} (O(1/N^2))")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'exact_verification.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == '__main__':
    main()
