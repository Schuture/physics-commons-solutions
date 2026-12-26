#!/usr/bin/env python3
"""Independent numerical checks, without the intersection engine.

Compute analytically regularized pentabox interval periods by endpoint
subtraction. Check a finite difference DE, a fixed-sign twisted period
relation, and the leading pole. Also check one double-box Euler period
and count entries of the supplied four-dimensional ancillary file.
"""
import json
from pathlib import Path
import re
import mpmath as mp

HERE = Path(__file__).resolve().parent

mp.mp.dps = 45


def make_seed1_v():
    # A real example near Seed 1 with v4 < r_p < 0 < r_m.
    return [mp.mpf("-3.1"), mp.mpf("-8.9"), mp.mpf("-3.5"), mp.mpf("-6.1"), mp.mpf("-0.45")]


def ghlp_atilde_3x3_mp(vs, eps_val):
    """Central differences of the GHLP 59-61 dlog block at the chosen point."""
    data = json.load(open(HERE / "ref_data/ghlp_pentabox_top.json"))
    block = data["block_3x3"]
    v1, v2, v3, v4, v5 = vs
    def Delta_fn(v):
        a, b, c, d, e = v
        return (a**2*(b - e)**2 + (b*c + d*(-c + e))**2
                + 2*a*(-(b**2*c) + d*(c - e)*e + b*(d*e + c*(d + e))))
    def logW_fn(v):
        D = Delta_fn(v)
        sq = mp.sqrt(D)
        lw = {}
        for k in range(5):
            vv = [v[(i + k) % 5] for i in range(5)]
            lw[1 + k] = mp.log(abs(vv[0]))
            lw[16 + k] = mp.log(abs(vv[3] - vv[0] - vv[1]))
            P = vv[0]*vv[1] - vv[1]*vv[2] + vv[2]*vv[3] - vv[0]*vv[4] - vv[3]*vv[4]
            lw[26 + k] = mp.log(abs((P - sq) / (P + sq)))
        lw[31] = mp.log(sq)
        return lw
    # Differentiate the logarithms away from their zeros and poles.
    h = mp.mpf("1e-15")
    dA_list = []
    for m in range(5):
        vp = list(vs); vp[m] += h
        vm = list(vs); vm[m] -= h
        lwp, lwm = logW_fn(vp), logW_fn(vm)
        dlw = {k: (lwp[k] - lwm[k]) / (2 * h) for k in lwp}
        M = mp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                es = re.sub(r"Log\[W\[(\d+)\]\]", r"LW[\1]", block[i][j])
                M[i, j] = eval(es, {"__builtins__": {}}, {"LW": dlw})
        dA_list.append(M)
    return dA_list


def pentabox_1d_integrands(vs):
    """Return (r_p, r_m, v4, |K|) using mpmath."""
    v1, v2, v3, v4, v5 = vs
    # Exact symbolic formula for mu11(z9) = -(v1*v2/Delta) * (A_q z9^2 + B_q z9 + C_q)
    # (derived in 03/05: A_q = v1+v2-v4, B_q = -v1*v2+v1*v5+v2*v3-v3*v4-v4*v5, C_q = -v3*v4*v5)
    A_q = v1 + v2 - v4
    B_q = -v1 * v2 + v1 * v5 + v2 * v3 - v3 * v4 - v4 * v5
    C_q = -v3 * v4 * v5
    Delta = B_q**2 - 4 * A_q * C_q
    sq = mp.sqrt(Delta)
    # Note: for Seed 1 (A_q < 0), r_p = (-B_q + sq)/(2*A_q) = -24/7 and r_m = (-B_q - sq)/(2*A_q) = +3/7
    # matching Res_{r_p}(I_60) = -16 and Res_{r_m}(I_60) = +16!
    r_p = (-B_q + sq) / (2 * A_q)
    r_m = (-B_q - sq) / (2 * A_q)
    # Reconstruct |K| from the quadratic fiber rather than using
    # the explicit factorization from 08_pentabox_match.py.
    s12, s23, s34, s45, s51 = v1, v2, v3, v4, v5
    s13 = v4 - v1 - v2; s24 = v5 - v2 - v3; s14 = v2 - v4 - v5; s123 = v4
    Gp = mp.matrix([
        [0, s12/2, s13/2, s14/2],
        [s12/2, 0, s23/2, s24/2],
        [s13/2, s23/2, 0, s34/2],
        [s14/2, s24/2, s34/2, 0],
    ])
    # Compute coeff of z10^2, z10*z11, z11^2 and z9=1 value directly via Gp^{-1}!
    Gpi = Gp**-1
    def q_eval(z9v, z10v, z11v):
        u1 = mp.matrix([0, -s12/2, (s12-s123)/2, (-z9v+s123)/2])
        u2 = mp.matrix([-z10v/2, (-z11v+z10v-s12)/2, (z11v+s12-s123)/2, s123/2])
        m11 = (u1.T * Gpi * u1)[0, 0]
        m22 = (u2.T * Gpi * u2)[0, 0]
        m12 = (u1.T * Gpi * u2)[0, 0]
        return m11 * m22 - m12**2
    # At fixed z9v, det_mu is quadratic in (z10, z11); compute Delta_in(z9v) numerically!
    def Del_in_fn(z9v):
        c = q_eval(z9v, 0, 0)
        gp0 = (q_eval(z9v, 1, 0) - q_eval(z9v, -1, 0)) / 4
        gp1 = (q_eval(z9v, 0, 1) - q_eval(z9v, 0, -1)) / 4
        a00 = (q_eval(z9v, 1, 0) + q_eval(z9v, -1, 0) - 2*c) / 2
        a11 = (q_eval(z9v, 0, 1) + q_eval(z9v, 0, -1) - 2*c) / 2
        a01 = (q_eval(z9v, 1, 1) - q_eval(z9v, 1, -1) - q_eval(z9v, -1, 1) + q_eval(z9v, -1, -1)) / 8
        A = mp.matrix([[a00, a01], [a01, a11]])
        g = mp.matrix([gp0, gp1])
        xs = -(A**-1) * g
        return c + (g.T * xs)[0, 0]
    # Extract K_eps_base = abs(Del_in(z9v) / [z9v*(z9v-r_p)*(z9v-r_m)/(z9v-v4)]) at generic z9v = 1.37!
    zt = mp.mpf("1.37")
    K_eps_base = abs(Del_in_fn(zt) / (zt * (zt - r_p) * (zt - r_m) / (zt - v4)))
    return r_p, r_m, v4, K_eps_base


def regularized_interval_integral(a, b, alpha_a, alpha_b, u_rest, phi_rest_a, phi_rest_b, a_res_phi, b_res_phi):
    """
    Use local antiderivatives for the endpoint poles of a regularized interval.
      int_a^b (z - a)^{alpha_a} (b - z)^{alpha_b} u_rest(z) phi(z) dz
    The remaining integrals converge for Re(alpha_a), Re(alpha_b) > -1.
    phi_rest_a(z) = phi(z) - a_res_phi/(z-a),  phi_rest_b(z) = phi(z) - b_res_phi/(z-b).
    """
    L = b - a
    ha_0 = L**alpha_b * u_rest(a)
    hb_0 = L**alpha_a * u_rest(b)
    def left_integrand(t):
        # z = a + (L/2)*t^2, d = (L/2)*t^2 = z - a (never cancels!)
        d = (L / 2) * t**2
        z = a + d
        dz_dt = L * t
        u_mid = (L - d)**alpha_b * u_rest(z)
        pole_part = a_res_phi * (u_mid - ha_0) / d if a_res_phi != 0 else mp.mpf(0)
        return dz_dt * d**alpha_a * (u_mid * phi_rest_a(z) + pole_part)
    def right_integrand(t):
        d = (L / 2) * t**2
        z = b - d
        dz_dt = L * t
        u_mid = (L - d)**alpha_a * u_rest(z)
        pole_part = (-b_res_phi) * (u_mid - hb_0) / d if b_res_phi != 0 else mp.mpf(0)
        return dz_dt * d**alpha_b * (u_mid * phi_rest_b(z) + pole_part)
    sub_a = ha_0 * a_res_phi * (L / 2)**alpha_a / alpha_a
    sub_b = hb_0 * (-b_res_phi) * (L / 2)**alpha_b / alpha_b
    I_left = mp.quad(left_integrand, [0, 1]) + sub_a
    I_right = mp.quad(right_integrand, [0, 1]) + sub_b
    return I_left + I_right


def eval_periods(v_vec, eps_v):
    r_p, r_m, v4, K_base = pentabox_1d_integrands(v_vec)
    # Verify strict real ordering: v4 < r_p < 0 < r_m
    assert v4 < r_p < 0 < r_m, f"Bad ordering: {v4}, {r_p}, {r_m}"
    pts = [v4, r_p, mp.mpf(0), r_m]
    exps = [eps_v, -eps_v, -eps_v, -eps_v]  # power of |z - p_k|
    # Universal residue vectors of (I_59, I_60, I_61) at (0, r_p, r_m, v4):
    res_map = {
        "I59": {0: mp.mpf(0), 1: mp.mpf(4), 2: mp.mpf(4), 3: mp.mpf(-8)},
        "I60": {0: mp.mpf(0), 1: mp.mpf(-16), 2: mp.mpf(16), 3: mp.mpf(0)},
        "I61": {0: mp.mpf(-8), 1: mp.mpf(4), 2: mp.mpf(4), 3: mp.mpf(0)},
    }
    # Map pts index [v4, r_p, 0, r_m] -> canonical key [3, 1, 0, 2]
    pk_to_key = [3, 1, 0, 2]
    # Canonical dlog 1-forms e_K(z) = sum_i r_{K,i} / (z - pts[i])
    def make_phi_excl(name, excl_i):
        rm = res_map[name]
        return lambda z: sum(rm[pk_to_key[i]] / (z - pts[i]) for i in range(4) if i != excl_i)
    names = ["I59", "I60", "I61"]

    # The weight is |Delta_in|**(-eps), with branch chosen on each interval.
    # Since |Del_in(z)| = K_base * |z*(z-r_p)*(z-r_m)/(z-v4)|, the prefactor is K_base**(-eps_v)!
    pref = K_base**(-eps_v)
    Pi = mp.zeros(3, 3)
    for a in range(3):
        za, zb = pts[a], pts[a + 1]
        def u_rest(z, a=a):
            val = pref
            for i in range(4):
                if i not in (a, a + 1):
                    val *= abs(z - pts[i])**exps[i]
            return val
        for K in range(3):
            ra = res_map[names[K]][pk_to_key[a]]
            rb = res_map[names[K]][pk_to_key[a + 1]]
            Pi[a, K] = regularized_interval_integral(
                za, zb, exps[a], exps[a + 1], u_rest,
                make_phi_excl(names[K], a), make_phi_excl(names[K], a + 1), ra, rb,
            )
    return Pi


def trig_matrix(eps):
    """Adjacent intervals with real loading as in Sec. 5.3."""
    ex = [eps, -eps, -eps, -eps]
    S = mp.zeros(3, 3)
    for a in range(3):
        S[a, a] = mp.cot(mp.pi * ex[a]) + mp.cot(mp.pi * ex[a + 1])
        if a < 2:
            S[a, a+1] = S[a+1, a] = -1/mp.sin(mp.pi*ex[a+1])
    return S


def verify_pentabox_euler_periods_and_de():
    """Finite-difference and twisted period checks, working at 45 decimal digits."""
    vs = make_seed1_v()
    eps = mp.mpf(1)/7
    Pi0 = eval_periods(vs, eps)
    # 1. Check canonical DE dPi/dv_m = eps * Pi * (dAtilde/dv_m)^T at FINITE eps = 1/7!
    #    (Row a is a fixed twisted cycle Gamma_a, col K is master I_K -> d_m I_K = eps * sum_J A_{KJ} I_J => d_m Pi = eps * Pi * A^T!)
    dA_ghlp = ghlp_atilde_3x3_mp(vs, eps)
    h = mp.mpf("1e-10")
    de_errs = []
    for m in range(5):
        vp = list(vs); vp[m] += h
        vm = list(vs); vm[m] -= h
        dPi_num = (eval_periods(vp, eps) - eval_periods(vm, eps)) / (2 * h)
        dPi_pred = eps * Pi0 * dA_ghlp[m].T
        err = max(abs(dPi_num[i, j] - dPi_pred[i, j]) / max(1, abs(dPi_pred[i, j])) for i in range(3) for j in range(3))
        print(f"  Euler-period DE check (finite eps=1/7) v_{m+1}: max rel err = {mp.nstr(err, 5)}")
        assert err < mp.mpf("1e-16"), f"Euler period DE mismatch at v_{m+1}: {err}"
        de_errs.append(float(err))

    # A fixed convention, with no sign fit or choice of off-diagonal entries.
    Pi_m = eval_periods(vs, -eps)
    C_trbr = -Pi0.T * (trig_matrix(eps)**-1) * Pi_m / mp.pi
    C_exp = (32 / eps) * mp.matrix([[1, 0, -1], [0, -16, 0], [-1, 0, -3]])
    trbr_err = max(abs(x) for x in C_trbr-C_exp)
    print(f"  Twisted period relation, max absolute error = {mp.nstr(trbr_err, 5)}")
    assert trbr_err < mp.mpf("1e-20"), f"TRBR failed: {C_trbr}"

    # 3. The leading pole comes from the two endpoints of every interval.
    eps_sm = mp.mpf("1e-5")
    Pi_sm = eval_periods(vs, eps_sm)
    # For residues ra, rb this gives ra/alpha_a - rb/alpha_b.
    exp_sm = mp.matrix([[-4, -16, 4], [-4, 16, -12], [4, 16, 12]])
    sm_err = max(abs(eps_sm * Pi_sm[i, j] - exp_sm[i, j]) for i in range(3) for j in range(3))
    print(f"  Leading 1/eps pole check (eps=1e-5): max |eps*Pi - exp| = {mp.nstr(sm_err, 5)}")
    assert sm_err < mp.mpf("1e-3")
    return {"de_rel_errs_eps_1_7": de_errs, "trbr_max_err": float(trbr_err), "small_eps_pole_err": float(sm_err)}


def verify_4pt_euler_periods_and_de():
    """Double-box period after the inner beta integral and u=s/z9.

    For z9>s and Q=(z9-s)(z8-z8star), z8star=s*(z9+t)/(z9-s),
    integrate z8 from 0 to z8star by beta continuation. The mean is
    z8star/2. Omit a common beta factor independent of s and t.
    """
    s0, t0 = mp.mpf("2.3"), mp.mpf("3.7")
    eps = mp.mpf(1)/7
    def eval_4pt_Pi_acc(s, t):
        # Total s-power from change of variable z9 = s/u is s^(-1-eps + eps + 1) = s^0 = 1!
        pref = (t * (s + t) / s**2)**eps
        f1 = t * pref * mp.quad(lambda u: u**(2*eps) * (1 - u)**eps * (s + t*u)**(-1 - 2*eps), [0, mp.mpf("0.5"), 1])
        # Split f2 at 0.5 and substitute 1-u = w^(1/eps) on [0.5, 1] -> (1-u)^(eps-1) du = (1/eps) dw (C^infinity smooth!!)!
        i2_l = mp.quad(lambda u: u**(2*eps) * (1 - u)**(eps - 1) * (s + t*u)**(-2*eps), [0, mp.mpf("0.5")])
        wmax = mp.mpf("0.5")**eps
        i2_r = (1 / eps) * mp.quad(lambda w: (1 - w**(1/eps))**(2*eps) * (s + t*(1 - w**(1/eps)))**(-2*eps), [0, wmax])
        f2 = mp.mpf("0.5") * pref * (i2_l + i2_r)
        return mp.matrix([f1, f2])

    Pi0 = eval_4pt_Pi_acc(s0, t0)
    h = mp.mpf("1e-12")
    dPs = (eval_4pt_Pi_acc(s0 + h, t0) - eval_4pt_Pi_acc(s0 - h, t0)) / (2 * h)
    dPt = (eval_4pt_Pi_acc(s0, t0 + h) - eval_4pt_Pi_acc(s0, t0 - h)) / (2 * h)
    As = eps * mp.matrix([[-2*t0/(s0*(s0+t0)), -2*t0/(s0*(s0+t0))], [-1/(s0+t0), -(3*s0+2*t0)/(s0*(s0+t0))]])
    At = eps * mp.matrix([[-2*s0/(t0*(s0+t0)), 2/(s0+t0)], [s0/(t0*(s0+t0)), s0/(t0*(s0+t0))]])
    err_s = max(abs(dPs[i] - (As * Pi0)[i]) / abs(Pi0[i]) for i in range(2))
    err_t = max(abs(dPt[i] - (At * Pi0)[i]) / abs(Pi0[i]) for i in range(2))
    print(f"  4-pt double-box 2D Euler-period DE (finite eps=1/7): err_s={mp.nstr(err_s,5)}, err_t={mp.nstr(err_t,5)}")
    assert err_s < mp.mpf("1e-18") and err_t < mp.mpf("1e-18")
    return {"err_s": float(err_s), "err_t": float(err_t)}


def verify_bourjaily_2610_10672_counts():
    """Verify exact master counts & structure directly from Bourjaily's ancillary two_loop_masters.m."""
    import base64, struct, zlib
    raw_m = open(HERE / "ref_data/two_loop_masters.m").read()
    names = ["mu11", "mu12", "mu22"]
    assert all(name not in raw_m for name in names)
    m = re.search(r'stored`masterNumeratorDataC="1:([^"]+)"', raw_m)
    assert m is not None
    data = zlib.decompress(base64.b64decode(m.group(1)))
    assert all(name.encode() not in data for name in names)
    pos = 4
    def read():
        nonlocal pos
        tag = data[pos:pos + 1]; pos += 1
        if tag == b"i": v = struct.unpack_from("<i", data, pos)[0]; pos += 4; return v
        if tag == b"I": v = struct.unpack_from("<q", data, pos)[0]; pos += 8; return v
        if tag == b"s":
            n = struct.unpack_from("<I", data, pos)[0]; pos += 4
            s_ = data[pos:pos + n].decode("latin1"); pos += n; return s_
        if tag == b"S":
            n = struct.unpack_from("<I", data, pos)[0]; pos += 4
            s_ = data[pos:pos + n].decode("latin1"); pos += n; return ("STR", s_)
        if tag == b"f":
            n = struct.unpack_from("<I", data, pos)[0]; pos += 4
            h_ = read(); args = [read() for _ in range(n)]
            return [h_] + args if h_ == "List" else (h_, tuple(args))
        if tag == b"b": v = data[pos]; pos += 1; return ("BYTE", v)
        if tag == b"r": v = struct.unpack_from("<d", data, pos)[0]; pos += 8; return v
        if tag == b"n":
            n = struct.unpack_from("<I", data, pos)[0]; pos += 4
            s_ = data[pos:pos + n].decode("latin1"); pos += n; return ("BIGINT", int(s_))
        if tag == b"C":
            n = struct.unpack_from("<I", data, pos)[0]; pos += 4
            s_ = data[pos:pos + n].decode("latin1"); pos += n; return ("RAW", s_)
        if tag == b"h": v = struct.unpack_from("<h", data, pos)[0]; pos += 2; return v
        if tag == b"d": v = struct.unpack_from("<d", data, pos)[0]; pos += 8; return v
        raise ValueError(f"Unknown tag {tag!r}")
    n_obj = read()[1:]
    n_313 = n_413 = 0
    for entry in n_obj:
        if isinstance(entry, list) and len(entry) == 3: k, val = entry[1], entry[2]
        elif isinstance(entry, tuple) and entry[0] == "Rule": k, val = entry[1]
        else: continue
        topo = k[1][1:]
        lens = [len(x) - 1 for x in k[2][1:]]
        if topo == [3, 1, 3] and lens == [1, 1, 0, 1, 1, 0]:
            n_313 = len(val) - 1
        elif topo == [4, 1, 3] and lens == [1, 1, 1, 0, 1, 1, 0]:
            n_413 = len(val) - 1
    assert n_313 == 8 and n_413 == 4
    print(f"  Bourjaily 2610.10672 verified: {n_313} [3,1,3] 4-pt masters, {n_413} [4,1,3] 5-pt masters (no literal mu11, mu12 or mu22).")
    return {"n_313_4pt": n_313, "n_413_5pt": n_413, "literal_mu_names_searched": names, "literal_matches": 0}


def main():
    print("=== INDEPENDENT CHECK 1: 5-PT PENTABOX EULER PERIODS, DE & TRBR (finite eps=1/7) ===")
    r_pb = verify_pentabox_euler_periods_and_de()
    print("=== INDEPENDENT CHECK 2: 4-PT DOUBLE-BOX EULER PERIODS & DE (finite eps=1/7) ===")
    r_4pt = verify_4pt_euler_periods_and_de()
    print("=== INDEPENDENT CHECK 3: BOURJAILY 2610.10672 ANCILLARY STRUCTURE ===")
    r_b = verify_bourjaily_2610_10672_counts()
    out = {"status": "ALL_PASS", "pentabox_euler_check": r_pb, "four_pt_euler_check": r_4pt, "bourjaily_2610_10672": r_b}
    json.dump(out, open(HERE / "out_07_independent_checks.json", "w"), indent=2)
    print("\nSaved out_07_independent_checks.json")


if __name__ == "__main__":
    main()
