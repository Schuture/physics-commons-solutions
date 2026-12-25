#!/usr/bin/env python3
"""
Standalone symbolic and numerical verification for PC-008150:
All-order renormalization constraints for a 2D reflection-symmetric Malthusian flock
with directional angular diffusion (both anisotropic two-gradient structures T_1 and T_2).

Runs on 1 CPU core. Reproduces every theorem, identity, beta function, limiting case,
higher-loop check, and literature cross-check reported in solution.md, and writes
verification output to results_data.json in the same directory.
"""
import json
import math
import os
import sys
import numpy as np
import sympy as sp
from scipy import integrate, special

def section(title):
    print(f"\n{'='*72}\n{title}\n{'='*72}", flush=True)

def main():
    out = {}

    # ------------------------------------------------------------------
    # 1. Symmetries, operator basis, commutator, divergence condition
    # ------------------------------------------------------------------
    section("1. Symmetries, operator algebra, and total-divergence condition")
    x, y, t, eps = sp.symbols("x y t eps", real=True)
    th = sp.Function("theta")(t, x, y)
    psi_fn = sp.Function("psi")
    f_test = sp.Function("f")(x, y)
    Dpar, Dperp = sp.symbols("D_par D_perp", real=True)

    rot_op = lambda u: y * sp.diff(u, x) - x * sp.diff(u, y)
    def make_O(u):
        return {
            "O_t": sp.diff(u, t),
            "O_lam": sp.cos(u) * sp.diff(u, x) + sp.sin(u) * sp.diff(u, y),
            "O_iso": sp.diff(u, x, x) + sp.diff(u, y, y),
            "O_T1": sp.cos(2 * u) * (sp.diff(u, x, x) - sp.diff(u, y, y)) + 2 * sp.sin(2 * u) * sp.diff(u, x, y),
            "O_T2": sp.sin(2 * u) * (sp.diff(u, x) ** 2 - sp.diff(u, y) ** 2) - 2 * sp.cos(2 * u) * sp.diff(u, x) * sp.diff(u, y),
        }

    O0 = make_O(th)
    Oeps = make_O(th + eps * (1 + rot_op(th)))
    for k in O0:
        var_O = sp.diff(Oeps[k], eps).subs(eps, 0)
        assert sp.simplify(sp.expand(var_O - rot_op(O0[k]))) == 0, f"SO(2) failed for {k}"
        ex = O0[k].subs(th, -psi_fn(t, x, -y)).doit()
        assert sp.simplify(ex.subs(y, -y) + O0[k].subs(th, psi_fn(t, x, y)).doit()) == 0, f"Z2 failed for {k}"

    dpar = lambda u: sp.cos(th) * sp.diff(u, x) + sp.sin(th) * sp.diff(u, y)
    dperp = lambda u: -sp.sin(th) * sp.diff(u, x) + sp.cos(th) * sp.diff(u, y)
    assert sp.simplify(sp.expand_trig(dpar(dpar(th)) - (sp.Rational(1, 2) * O0["O_iso"] + sp.Rational(1, 2) * O0["O_T1"] - sp.Rational(1, 2) * O0["O_T2"]))) == 0
    assert sp.simplify(sp.expand_trig(dperp(dperp(th)) - (sp.Rational(1, 2) * O0["O_iso"] - sp.Rational(1, 2) * O0["O_T1"] + sp.Rational(1, 2) * O0["O_T2"]))) == 0
    assert sp.simplify(sp.expand_trig(dpar(th) * dperp(th) + sp.Rational(1, 2) * O0["O_T2"])) == 0
    assert sp.simplify(sp.expand(dpar(dperp(f_test)) - dperp(dpar(f_test)) + dpar(th) * dpar(f_test) + dperp(th) * dperp(f_test))) == 0

    div_T1 = (sp.diff(sp.cos(2 * th) * sp.diff(th, x) + sp.sin(2 * th) * sp.diff(th, y), x)
              + sp.diff(sp.sin(2 * th) * sp.diff(th, x) - sp.cos(2 * th) * sp.diff(th, y), y))
    assert sp.simplify(sp.expand_trig(div_T1 - (O0["O_T1"] - 2 * O0["O_T2"]))) == 0

    J1 = Dpar * dpar(th) * sp.cos(th) - Dperp * dperp(th) * sp.sin(th)
    J2 = Dpar * dpar(th) * sp.sin(th) + Dperp * dperp(th) * sp.cos(th)
    div_J = sp.diff(J1, x) + sp.diff(J2, y)
    assert sp.simplify(sp.expand_trig(div_J - ((Dpar + Dperp) / 2 * O0["O_iso"] + (Dpar - Dperp) / 2 * O0["O_T1"] - (Dpar - Dperp) * O0["O_T2"]))) == 0
    print("All SO(2), Z_2, directional-derivative, commutator, and total-divergence identities verified = 0.")
    out["section1_symmetries"] = "PASS"

    # ------------------------------------------------------------------
    # 2. Bare vertices, master Ward identity, injectivity lemma
    # ------------------------------------------------------------------
    section("2. Bare vertices, master Ward identity, and polynomial injectivity lemma")
    gam, lam, kap, kapa, ga, Del, m = sp.symbols("gamma lambda kappa kappa_a g_a Delta m", positive=True)
    Dx, Dy = sp.symbols("D_x D_y", positive=True)

    def bare_vertex(n):
        eps_list = sp.symbols(f"e1:{n+1}")
        qs = [(sp.Symbol(f"Q{b}x", real=True), sp.Symbol(f"Q{b}y", real=True)) for b in range(1, n + 1)]
        nus = [sp.Symbol(f"NU{b}", real=True) for b in range(1, n + 1)]
        th0 = sum(eps_list)
        th_t = sum(-sp.I * nus[b] * eps_list[b] for b in range(n))
        th_x = sum(sp.I * qs[b][0] * eps_list[b] for b in range(n))
        th_y = sum(sp.I * qs[b][1] * eps_list[b] for b in range(n))
        th_xx = sum(-qs[b][0] ** 2 * eps_list[b] for b in range(n))
        th_yy = sum(-qs[b][1] ** 2 * eps_list[b] for b in range(n))
        th_xy = sum(-qs[b][0] * qs[b][1] * eps_list[b] for b in range(n))
        E = (gam * th_t + m * th0
             + lam * (sp.cos(th0) * th_x + sp.sin(th0) * th_y)
             - kap * (th_xx + th_yy)
             - kapa * (sp.cos(2 * th0) * (th_xx - th_yy) + 2 * sp.sin(2 * th0) * th_xy)
             - ga * (sp.sin(2 * th0) * (th_x ** 2 - th_y ** 2) - 2 * sp.cos(2 * th0) * th_x * th_y))
        ex = E
        for e in eps_list:
            ex = sp.diff(ex, e).subs(e, 0)
        return sp.expand(ex), nus, qs

    V_cache = {n: bare_vertex(n) for n in range(1, 6)}
    assert sp.simplify(V_cache[1][0].subs({V_cache[1][1][0]: 0, V_cache[1][2][0][0]: 0, V_cache[1][2][0][1]: 0}) - m) == 0
    R_op = lambda ex, pairs: sum(qy * sp.diff(ex, qx) - qx * sp.diff(ex, qy) for qx, qy in pairs)
    for n in range(1, 5):
        vn, nun, qn = V_cache[n]
        vnp1, nunp1, qnp1 = V_cache[n + 1]
        subs_d = {nunp1[b]: nun[b] for b in range(n)}
        for b in range(n):
            subs_d[qnp1[b][0]] = qn[b][0]
            subs_d[qnp1[b][1]] = qn[b][1]
        subs_d[nunp1[n]] = 0
        subs_d[qnp1[n][0]] = 0
        subs_d[qnp1[n][1]] = 0
        diff = sp.simplify(vnp1.subs(subs_d) - R_op(vn, qn))
        assert diff == 0, f"Bare Ward failed at n={n}: {diff}"
    print("Bare Ward identity Gamma_0^(1,n+1)(...,0) = R_tot Gamma_0^(1,n) verified for n=1..4 (and Gamma_0^(1,1)(0;0) = m).")

    # Recovery of arXiv:2606.20552 Eq. (21)/(43) (recursion / vr in v3) in isotropic limit
    for n in range(1, 5):
        vn, nun, qn = V_cache[n]
        vnp1, nunp1, qnp1 = V_cache[n + 1]
        vn_iso = vn.subs({kap: 0, kapa: 0, ga: 0, gam: 0, m: 0})
        vnp1_iso = vnp1.subs({kap: 0, kapa: 0, ga: 0, gam: 0, m: 0})
        # Express in terms of k = -sum q_b
        kx_s, ky_s = sp.symbols("kx_s ky_s", real=True)
        vn_k = sp.simplify(vn_iso.subs(qn[0][0], -kx_s - sum(q[0] for q in qn[1:])).subs(qn[0][1], -ky_s - sum(q[1] for q in qn[1:])))
        vnp1_k = sp.simplify(vnp1_iso.subs(qnp1[0][0], -kx_s - sum(q[0] for q in qnp1[1:])).subs(qnp1[0][1], -ky_s - sum(q[1] for q in qnp1[1:])))
        assert sp.simplify(vnp1_k - (ky_s * sp.diff(vn_k, kx_s) - kx_s * sp.diff(vn_k, ky_s))) == 0
    print("Isotropic limit reproduces arXiv:2606.20552 recursion for n=1..4 (V_{n+1} = Gamma^(1,n) up to k -> -k).")

    # Polynomial injectivity check for d_ext = 2, n = 2 (dimension of kernel of q_2 -> 0)
    Q1x, Q1y, Q2x, Q2y = sp.symbols("Q1x Q1y Q2x Q2y", real=True)
    # Most general homogeneous degree-2 polynomial in (Q1x, Q1y, Q2x, Q2y)
    # symmetric under (Q1 <-> Q2) and Z_2-even under (y -> -y, sign flip -1 since m+n=3 is odd => odd in y!):
    # Since m=1, n=2 => m+n=3 is odd, Gamma^(1,2) must be ODD in y!
    # Monomials of degree 2 odd in y: {Q1x Q1y, Q2x Q2y, Q1x Q2y, Q1y Q2x}.
    # Symmetric pairs: Q1x Q1y + Q2x Q2y, and Q1x Q2y + Q1y Q2x (2D space!).
    a_c, b_c = sp.symbols("a_c b_c")
    poly_12 = a_c * (Q1x * Q1y + Q2x * Q2y) + b_c * (Q1x * Q2y + Q1y * Q2x)
    ker_12 = poly_12.subs({Q2x: 0, Q2y: 0})
    assert sp.simplify(ker_12) == a_c * Q1x * Q1y
    # So kernel (a_c = 0) is 1-dimensional, spanned by Q1x*Q2y + Q1y*Q2x (the T_2 term)!
    # Check n=3, d_ext=2: degree-2 monomials symmetric in (Q1, Q2, Q3) and EVEN in y (since m+n=4 is even):
    # Basis: (Q1x^2+Q2x^2+Q3x^2), (Q1y^2+Q2y^2+Q3y^2), (Q1x Q2x+Q1x Q3x+Q2x Q3x), (Q1y Q2y+Q1y Q3y+Q2y Q3y).
    Q3x, Q3y = sp.symbols("Q3x Q3y", real=True)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4")
    poly_13 = (c1 * (Q1x**2 + Q2x**2 + Q3x**2) + c2 * (Q1y**2 + Q2y**2 + Q3y**2)
               + c3 * (Q1x*Q2x + Q1x*Q3x + Q2x*Q3x) + c4 * (Q1y*Q2y + Q1y*Q3y + Q2y*Q3y))
    sol_k13 = sp.solve(sp.Poly(poly_13.subs({Q3x: 0, Q3y: 0}), Q1x, Q1y, Q2x, Q2y).coeffs(), [c1, c2, c3, c4])
    assert sol_k13 == {c1: 0, c2: 0, c3: 0, c4: 0}
    print("Injectivity lemma verified: ker(q_n->0) has dim 1 at (d_ext=2, n=2) [T_2] and dim 0 at (d_ext=2, n=3).")
    out["section2_ward_and_injectivity"] = "PASS"

    # ------------------------------------------------------------------
    # 3. Exact symbolic 1-loop 2-point and 3-point vertices
    # ------------------------------------------------------------------
    section("3. Exact symbolic 1-loop 2-point and 3-point vertices + Ward identities")
    lx, ly, q1x, q1y, q2x, q2y, qw = sp.symbols("lx ly q1x q1y q2x q2y qw", real=True)
    th_ang = sp.symbols("th_ang", real=True)

    def Vfunc(qlist, lam_zero=False):
        n = len(qlist)
        expr, nus, qs = V_cache[n]
        subs_d = {}
        for b, (nb, qbx, qby) in enumerate(qlist):
            subs_d[nus[b]] = nb
            subs_d[qs[b][0]] = qbx
            subs_d[qs[b][1]] = qby
        if lam_zero:
            subs_d[lam] = 0
        subs_d[kap] = (Dx + Dy) / 2
        subs_d[kapa] = (Dx - Dy) / 2
        return expr.subs(subs_d)

    Om = lambda qx, qy: Dx * qx**2 + Dy * qy**2 + m
    def avg_angle(expr):
        z_a = sp.Symbol("z_a")
        ex = sp.expand(expr.subs({sp.cos(th_ang): (z_a + 1 / z_a) / 2, sp.sin(th_ang): (z_a - 1 / z_a) / (2 * sp.I)}))
        return sp.simplify(ex.coeff(z_a, 0))

    def uv_log(expr_l):
        ex = expr_l.subs(m, 0).subs({lx: sp.cos(th_ang) / sp.sqrt(Dx), ly: sp.sin(th_ang) / sp.sqrt(Dy)})
        num, den = sp.fraction(sp.together(ex))
        den_s = sp.simplify(sp.trigsimp(den))
        return sp.factor(avg_angle(num / den_s) / (2 * sp.pi * sp.sqrt(Dx * Dy)))

    # Frequency integrals (verified with shift nu' = nu - lam*lx/gam)
    I_GC = lambda lxv, lyv, qx, qy, qwv: Del / (gam * Om(lxv, lyv) * (Om(lxv + qx, lyv + qy) + Om(lxv, lyv) - sp.I * gam * qwv + sp.I * lam * qx))
    I_GGC = lambda O1, O2, O0, qax, qbx: Del / (gam * O0 * (O1 + O0 + sp.I * lam * (qax + qbx)) * (O2 + O0 + sp.I * lam * qbx))
    def I_GGcC(O1, O2, O0, q1xv, q2xv):
        A1 = O1 + sp.I * lam * q1xv
        A2 = O2 + sp.I * lam * q2xv
        return Del * (A1 + A2 + 2 * O0) / (O0 * gam * (A1 + A2) * (A1 + O0) * (A2 + O0))

    # 3a. Noise 2-pt Gamma^(2,0)(0,0)
    v12_0 = Vfunc([(0, lx, ly), (0, -lx, -ly)], lam_zero=True)
    log_20 = uv_log(-sp.Rational(1, 2) * v12_0**2 * Del**2 / (gam * Om(lx, ly)**3))
    dDel_log = sp.factor(-log_20 / 2)

    # 3b. Response 2-pt Gamma^(1,1)(-q; q)
    tad_11 = sp.Rational(1, 2) * Vfunc([(qw, q1x, q1y), (0, lx, ly), (0, -lx, -ly)]) * Del / (gam * Om(lx, ly))
    bub_11 = -Vfunc([(0, lx + q1x, ly + q1y), (0, -lx, -ly)]) * Vfunc([(qw, q1x, q1y), (0, lx, ly)]) * I_GC(lx, ly, q1x, q1y, qw)
    D_11 = tad_11 + bub_11

    # Exact mass cancellation identity (rotation derivative)
    mass_0 = sp.simplify(D_11.subs({qw: 0, q1x: 0, q1y: 0, lam: 0}))
    Rl = lambda u: ly * sp.diff(u, lx) - lx * sp.diff(u, ly)
    assert sp.simplify(mass_0 - 2 * Del * (Dx - Dy + ga) / gam * Rl(lx * ly / Om(lx, ly))) == 0
    print("Exact pointwise mass identity mass_0 = (2 Delta g_nd / gamma) R_l(lx ly / Om(l)) verified = 0.")

    dgam_log = sp.factor(uv_log(sp.diff(D_11, qw).subs({qw: 0, q1x: 0, q1y: 0, lam: 0})) / (-sp.I))
    dlam_log = sp.factor(uv_log(sp.diff(sp.diff(D_11, q1x).subs({qw: 0, q1x: 0, q1y: 0}), lam).subs(lam, 0) / sp.I) * lam)
    dDx_log = uv_log(sp.Rational(1, 2) * sp.diff(D_11, q1x, 2).subs({qw: 0, q1x: 0, q1y: 0, lam: 0}))
    dDy_log = uv_log(sp.Rational(1, 2) * sp.diff(D_11, q1y, 2).subs({qw: 0, q1x: 0, q1y: 0, lam: 0}))

    # 3c. 3-pt Gamma^(1,2)(-q1-q2; q1, q2) (all 5 topologies)
    D_tad = sp.Rational(1, 2) * Vfunc([(0, q1x, q1y), (0, q2x, q2y), (0, lx, ly), (0, -lx, -ly)]) * Del / (gam * Om(lx, ly))
    def D2b(qa, qb):
        return -Vfunc([(0, qa[0], qa[1]), (0, lx + qb[0], ly + qb[1]), (0, -lx, -ly)]) * Vfunc([(0, qb[0], qb[1]), (0, lx, ly)]) * I_GC(lx, ly, qb[0], qb[1], 0)
    D_2c = -Vfunc([(0, lx + q1x + q2x, ly + q1y + q2y), (0, -lx, -ly)]) * Vfunc([(0, q1x, q1y), (0, q2x, q2y), (0, lx, ly)]) * I_GC(lx, ly, q1x + q2x, q1y + q2y, 0)
    def D3a(qa, qb):
        return (+Vfunc([(0, lx + qa[0] + qb[0], ly + qa[1] + qb[1]), (0, -lx, -ly)])
                * Vfunc([(0, qa[0], qa[1]), (0, lx + qb[0], ly + qb[1])])
                * Vfunc([(0, qb[0], qb[1]), (0, lx, ly)])
                * I_GGC(Om(lx + qa[0] + qb[0], ly + qa[1] + qb[1]), Om(lx + qb[0], ly + qb[1]), Om(lx, ly), qa[0], qb[0]))
    D_3b = (+Vfunc([(0, lx + q1x, ly + q1y), (0, q2x - lx, q2y - ly)])
            * Vfunc([(0, q1x, q1y), (0, lx, ly)])
            * Vfunc([(0, q2x, q2y), (0, -lx, -ly)])
            * I_GGcC(Om(lx + q1x, ly + q1y), Om(q2x - lx, q2y - ly), Om(lx, ly), q1x, q2x))
    diags_12 = [D_tad, D2b((q1x, q1y), (q2x, q2y)), D2b((q2x, q2y), (q1x, q1y)), D_2c,
                D3a((q1x, q1y), (q2x, q2y)), D3a((q2x, q2y), (q1x, q1y)), D_3b]

    c12_q1xq1y = sp.factor(sum(uv_log(sp.diff(d, q1x, q1y).subs({q1x: 0, q1y: 0, q2x: 0, q2y: 0, lam: 0})) for d in diags_12))
    c12_q2xq2y = sp.factor(sum(uv_log(sp.diff(d, q2x, q2y).subs({q1x: 0, q1y: 0, q2x: 0, q2y: 0, lam: 0})) for d in diags_12))
    c12_q1xq2y = sp.factor(sum(uv_log(sp.diff(d, q1x, q2y).subs({q1x: 0, q1y: 0, q2x: 0, q2y: 0, lam: 0})) for d in diags_12))
    c12_q1yq2x = sp.factor(sum(uv_log(sp.diff(d, q1y, q2x).subs({q1x: 0, q1y: 0, q2x: 0, q2y: 0, lam: 0})) for d in diags_12))
    c12_lam = sp.factor(sum(uv_log(sp.diff(sp.diff(d.subs({q2x: 0, q2y: 0}), q1y).subs({q1x: 0, q1y: 0}), lam).subs(lam, 0) / sp.I) for d in diags_12) * lam)

    assert sp.simplify(c12_q1xq1y - 2 * (dDx_log - dDy_log)) == 0
    assert sp.simplify(c12_q2xq2y - 2 * (dDx_log - dDy_log)) == 0
    assert sp.simplify(c12_q1xq2y - c12_q1yq2x) == 0
    assert sp.simplify(c12_lam - dlam_log) == 0
    dga_log = sp.factor(-c12_q1xq2y / 2)

    # Check exact formulas
    expected = {
        "dDelta": Del**2 * (Dx - Dy + ga)**2 / (4 * sp.pi * gam * Dx**sp.Rational(3, 2) * Dy**sp.Rational(3, 2)),
        "dgamma": Del * (Dx - Dy) * (Dx - Dy + ga) / (8 * sp.pi * Dx**sp.Rational(3, 2) * Dy**sp.Rational(3, 2)),
        "dDx": Del * (Dx**2 - 6 * Dx * Dy + 3 * Dx * ga + 5 * Dy**2 - 3 * Dy * ga + 2 * ga**2) / (8 * sp.pi * gam * sp.sqrt(Dx) * Dy**sp.Rational(3, 2)),
        "dDy": Del * (5 * Dx**2 - 6 * Dx * Dy + 3 * Dx * ga + Dy**2 - 3 * Dy * ga + 2 * ga**2) / (8 * sp.pi * gam * Dx**sp.Rational(3, 2) * sp.sqrt(Dy)),
        "dg_a": -Del * ga / (sp.pi * gam * sp.sqrt(Dx * Dy)),
        "dlam": -Del * lam * (3 * Dx - Dy + ga) / (8 * sp.pi * gam * Dx**sp.Rational(3, 2) * sp.sqrt(Dy)),
        "dlam_phys": -Del * lam * (Dx + Dy + ga) / (8 * sp.pi * gam * sp.sqrt(Dx) * Dy**sp.Rational(3, 2)),
    }
    assert sp.simplify(dDel_log - expected["dDelta"]) == 0
    assert sp.simplify(dgam_log - expected["dgamma"]) == 0
    assert sp.simplify(dDx_log - expected["dDx"]) == 0
    assert sp.simplify(dDy_log - expected["dDy"]) == 0
    assert sp.simplify(dga_log - expected["dg_a"]) == 0
    assert sp.simplify(dlam_log - expected["dlam"]) == 0
    assert sp.simplify((dlam_log - lam * dgam_log / gam) - expected["dlam_phys"]) == 0

    # Verify exact 1-loop conservation of Delta / (gamma * kappa) where kappa = (Dx+Dy)/2!
    dkap_log = sp.factor((dDx_log + dDy_log) / 2)
    assert sp.simplify(dDel_log / Del - dgam_log / gam - dkap_log / ((Dx + Dy) / 2)) == 0
    # Verify exact 1-loop invariance of g_nd = Dx - Dy + g_a = 0!
    assert sp.simplify((dDx_log - dDy_log + dga_log).subs(ga, Dy - Dx)) == 0
    # Verify exact 1-loop flow of (u, d, w) using Dx = t, Dy = 1/t (so sqrt(Dx*Dy) = 1, d = t - 1/t, sqrt(d^2+4) = t + 1/t)
    u_s, t_s, w_s = sp.symbols("u t w", positive=True)
    d_expr = t_s - 1 / t_s
    p_expr = t_s + 1 / t_s
    subs_udw = {Del: 4 * sp.pi * gam * u_s, Dx: t_s, Dy: 1 / t_s, ga: w_s}
    du_ds = sp.simplify((u_s * (dDel_log / Del - dgam_log / gam - sp.Rational(1, 2) * (dDx_log / Dx + dDy_log / Dy))).subs(subs_udw))
    dd_ds = sp.simplify((p_expr / 2 * (dDx_log / Dx - dDy_log / Dy)).subs(subs_udw))
    dw_ds = sp.simplify((w_s * (dga_log / ga - sp.Rational(1, 2) * (dDx_log / Dx + dDy_log / Dy))).subs(subs_udw))
    assert sp.simplify(du_ds - (-d_expr**2 * u_s**2)) == 0
    assert sp.simplify(dd_ds - (-d_expr * (d_expr**2 + 4) * u_s)) == 0
    assert sp.simplify(dw_ds - (-sp.Rational(1, 2) * u_s * w_s * (3 * d_expr**2 + 3 * d_expr * w_s + 2 * w_s**2 + 8))) == 0
    d_s = sp.Symbol("d", real=True)
    disc_w = sp.simplify((3 * d_s)**2 - 4 * 2 * (3 * d_s**2 + 8))
    assert sp.simplify(disc_w - (-15 * d_s**2 - 64)) == 0
    # Also verify exact algebraic relation u / sqrt(d^2+4) = Delta / (8 pi gamma kappa)
    assert sp.simplify((u_s / p_expr).subs(u_s, Del / (4 * sp.pi * gam * sp.sqrt(Dx * Dy))).subs({Dx: t_s, Dy: 1 / t_s}) - (Del / (4 * sp.pi * gam * (Dx + Dy))).subs({Dx: t_s, Dy: 1 / t_s})) == 0

    print("All 6 symbolic 1-loop beta functions, 3-pt Ward identities, d(Delta/(gamma*kappa))/ds=0,")
    print("d(g_nd)/ds|_{g_nd=0}=0, and exact (u, d, w) flow verified = 0!")
    out["section3_beta_functions"] = {k: str(v) for k, v in expected.items()}
    out["section3_udw_flow"] = {"du_ds": "-d^2 u^2", "dd_ds": "-d (d^2 + 4) u", "dw_ds": "-(1/2) u w (3 d^2 + 3 d w + 2 w^2 + 8)", "w_quad_discriminant": "-15 d^2 - 64 < 0"}

    # Check JE (2608.05851) sharp-cutoff FP
    mu_y_s, mu_3_s = sp.symbols("mu_y_s mu_3_s", real=True)
    r_s = sp.Symbol("r_s", real=True)
    mu_y_r = 1 / (2 * (2 * r_s**2 + 3 * r_s + 5))
    lb2_r = sp.Rational(4, 5) + sp.Rational(16, 5) * mu_y_r
    f3_r = -sp.Rational(3, 4) * r_s * mu_y_r + sp.Rational(1, 32) * lb2_r * (23 * r_s * mu_y_r + 7 * mu_y_r)
    poly_je = sp.factor(sp.numer(sp.together(f3_r)))
    je_roots = [float(v.evalf()) for v in sp.nroots(poly_je) if abs(sp.im(v)) < 1e-10]
    r_je = je_roots[0]
    my_je = float(mu_y_r.subs(r_s, r_je))
    m3_je = r_je * my_je
    lb_je = math.sqrt(0.8 + 3.2 * my_je)
    out["je_sharp_fp"] = {"lambda_star": lb_je, "mu_x_star": 0.0, "mu_y_star": my_je, "mu_3_star": m3_je, "g_nd_star": -my_je - m3_je}
    print(f"JE sharp-cutoff FP: lambda*={lb_je:.5f}, mu_y*={my_je:.5f}, mu_3*={m3_je:+.5f}, g_nd*={-my_je-m3_je:+.5f}")

    # ------------------------------------------------------------------
    # 4. Independent (1/2) Tr ln S^(2) numerical verification
    #    (2-pt, 3-pt, 4-pt UV logs; noise 3-pt convergence; O(lam^2) anisotropy; T1-only finite g_a)
    # ------------------------------------------------------------------
    section("4. Independent (1/2) Tr ln S^(2) checks: 2-pt, 3-pt, 4-pt, noise, O(lam^2), T1-only")

    def build_V_fn(n):
        eps_list = sp.symbols(f"e1:{n+1}")
        qs = [(sp.Symbol(f"Q{b}x"), sp.Symbol(f"Q{b}y")) for b in range(1, n + 1)]
        th0 = sum(eps_list)
        th_x = sum(sp.I * qs[b][0] * eps_list[b] for b in range(n))
        th_y = sum(sp.I * qs[b][1] * eps_list[b] for b in range(n))
        th_xx = sum(-qs[b][0] ** 2 * eps_list[b] for b in range(n))
        th_yy = sum(-qs[b][1] ** 2 * eps_list[b] for b in range(n))
        th_xy = sum(-qs[b][0] * qs[b][1] * eps_list[b] for b in range(n))
        E = (lam * (sp.cos(th0) * th_x + sp.sin(th0) * th_y)
             - (Dx + Dy) / 2 * (th_xx + th_yy)
             - (Dx - Dy) / 2 * (sp.cos(2 * th0) * (th_xx - th_yy) + 2 * sp.sin(2 * th0) * th_xy)
             - ga * (sp.sin(2 * th0) * (th_x ** 2 - th_y ** 2) - 2 * sp.cos(2 * th0) * th_x * th_y))
        ex = E
        for e in eps_list:
            ex = sp.diff(ex, e).subs(e, 0)
        return sp.lambdify((lam, Dx, Dy, ga, *[c for pair in qs for c in pair]), sp.expand(ex), "numpy")

    V_fn = {n: build_V_fn(n) for n in range(1, 6)}
    def V_num(pars, qlist):
        args = [pars["lam"], pars["Dx"], pars["Dy"], pars["ga"]]
        for qx, qy in qlist:
            args.extend([qx, qy])
        return V_fn[len(qlist)](*args)

    def tr_ln_1loop(pars, ext_phi, ext_th, l_vec, nu_pts=80):
        modes = [(0, p) for p in ext_phi] + [(1, q) for q in ext_th]
        N_ext = len(modes)
        dim_s = 1 << N_ext
        full_mask = dim_s - 1
        shifts = [tuple(sum(modes[i][1][c] for i in range(N_ext) if (s >> i) & 1) for c in range(3)) for s in range(dim_s)]
        gam_v, lam_v, Dx_v, Dy_v, Del_v, m_v = pars["gam"], pars["lam"], pars["Dx"], pars["Dy"], pars["Del"], pars["m"]
        lx_v, ly_v = l_vec
        nu_scale = (Dx_v * lx_v**2 + Dy_v * ly_v**2 + m_v) / gam_v
        us = (np.arange(nu_pts) + 0.5) * np.pi / nu_pts - np.pi / 2
        du = np.pi / nu_pts
        nus = nu_scale * np.tan(us) + lam_v * lx_v / gam_v
        weights = nu_scale / (np.cos(us)**2) * du / (2 * np.pi)

        M_lookup = {}
        for bmask in range(1, dim_s):
            phi_in = [i for i in range(N_ext) if ((bmask >> i) & 1) and modes[i][0] == 0]
            if len(phi_in) > 1:
                continue
            th_in = [modes[i][1][1:] for i in range(N_ext) if ((bmask >> i) & 1) and modes[i][0] == 1]
            for s_col in range(dim_s):
                if s_col & bmask:
                    continue
                s_row = s_col | bmask
                kc = (lx_v + shifts[s_col][1], ly_v + shifts[s_col][2])
                kr = (lx_v + shifts[s_row][1], ly_v + shifts[s_row][2])
                if len(phi_in) == 0:
                    M_lookup.setdefault((s_col, bmask), []).append((0, 1, V_num(pars, [kc] + th_in)))
                    M_lookup.setdefault((s_col, bmask), []).append((1, 0, V_num(pars, [(-kr[0], -kr[1])] + th_in)))
                else:
                    M_lookup.setdefault((s_col, bmask), []).append((1, 1, V_num(pars, [(-kr[0], -kr[1]), kc] + th_in)))

        G0_arr = []
        for dw, dkx, dky in shifts:
            kx_s, ky_s = lx_v + dkx, ly_v + dky
            om_s = Dx_v * kx_s**2 + Dy_v * ky_s**2 + m_v
            w_s = nus + dw
            Ap = -1j * gam_v * w_s + 1j * lam_v * kx_s + om_s
            Am = 1j * gam_v * w_s - 1j * lam_v * kx_s + om_s
            G0_arr.append(((0.0 * Ap, 1.0 / Am), (1.0 / Ap, 2.0 * Del_v / (Ap * Am))))

        total_nu = np.zeros(nu_pts, dtype=np.complex128)
        dp = {0: {(0, 0): np.ones(nu_pts, dtype=np.complex128), (1, 1): np.ones(nu_pts, dtype=np.complex128)}}
        for k in range(1, N_ext + 1):
            new_dp = {}
            for prev_mask, state_dict in dp.items():
                rem = full_mask ^ prev_mask
                b = rem
                while b:
                    if (prev_mask, b) in M_lookup:
                        next_mask = prev_mask | b
                        G_next = G0_arr[next_mask]
                        nd = new_dp.setdefault(next_mask, {})
                        for (a_start, a_prev), vec in state_dict.items():
                            for (a_m, c_m, val) in M_lookup[(prev_mask, b)]:
                                if c_m != a_prev:
                                    continue
                                for a_out in (0, 1):
                                    if k == 1 and next_mask == full_mask and a_out != a_m:
                                        continue
                                    if a_m == 0 and a_out == 0:
                                        continue
                                    key = (a_start, a_out)
                                    contrib = vec * val * G_next[a_out][a_m]
                                    nd[key] = nd[key] + contrib if key in nd else contrib
                    b = (b - 1) & rem
            dp = new_dp
            if full_mask in dp:
                tr_k = np.zeros(nu_pts, dtype=np.complex128)
                for a in (0, 1):
                    if (a, a) in dp[full_mask]:
                        tr_k += dp[full_mask][(a, a)]
                total_nu += ((-1) ** (k - 1)) / (2.0 * k) * tr_k
        return complex(np.dot(weights, total_nu))

    def shell_uv(pars, ext_phi, ext_th, r_uv=200.0, n_th=64, nu_pts=100):
        ths = np.linspace(0, 2 * np.pi, n_th, endpoint=False)
        s = sum(tr_ln_1loop(pars, ext_phi, ext_th, (r_uv * np.cos(thv), r_uv * np.sin(thv)), nu_pts=nu_pts) for thv in ths)
        return r_uv * (s / n_th) * (r_uv / (2 * np.pi))

    pars = {"gam": 1.1, "lam": 0.7, "Dx": 1.7, "Dy": 0.9, "ga": 1.3, "Del": 0.8, "m": 0.5}
    dx, dy, gav, Dv, gv, lv = pars["Dx"], pars["Dy"], pars["ga"], pars["Del"], pars["gam"], pars["lam"]
    ana = {
        "dDelta": Dv**2 * (dx - dy + gav)**2 / (4 * np.pi * gv * dx**1.5 * dy**1.5),
        "dgamma": Dv * (dx - dy) * (dx - dy + gav) / (8 * np.pi * dx**1.5 * dy**1.5),
        "dlam": -Dv * lv * (3 * dx - dy + gav) / (8 * np.pi * dx**1.5 * np.sqrt(dy) * gv),
        "dDx": Dv * (dx**2 - 6 * dx * dy + 3 * dx * gav + 5 * dy**2 - 3 * dy * gav + 2 * gav**2) / (8 * np.pi * np.sqrt(dx) * dy**1.5 * gv),
        "dDy": Dv * (5 * dx**2 - 6 * dx * dy + 3 * dx * gav + dy**2 - 3 * dy * gav + 2 * gav**2) / (8 * np.pi * dx**1.5 * np.sqrt(dy) * gv),
        "dg_a": -Dv * gav / (np.pi * np.sqrt(dx * dy) * gv),
    }

    mass_shell = shell_uv(pars, [(0.0, 0.0, 0.0)], [(0.0, 0.0, 0.0)], r_uv=3.0, n_th=64, nu_pts=80) / 3.0
    g20 = shell_uv(pars, [(0.0, 0.0, 0.0), (0.0, 0.0, 0.0)], [])
    dDel_tr = -g20.real / 2
    hw, hq, h2 = 1e-4, 1e-4, 1e-2
    dgam_tr = ((shell_uv(pars, [(-hw, 0.0, 0.0)], [(hw, 0.0, 0.0)]) - shell_uv(pars, [(hw, 0.0, 0.0)], [(-hw, 0.0, 0.0)])) / (2 * hw) / (-1j)).real
    g0_11 = shell_uv(pars, [(0.0, 0.0, 0.0)], [(0.0, 0.0, 0.0)])
    dlam_tr = ((shell_uv(pars, [(0.0, -hq, 0.0)], [(0.0, hq, 0.0)]) - shell_uv(pars, [(0.0, hq, 0.0)], [(0.0, -hq, 0.0)])) / (2 * hq) / 1j).real
    dDx_tr = ((shell_uv(pars, [(0.0, -h2, 0.0)], [(0.0, h2, 0.0)]) + shell_uv(pars, [(0.0, h2, 0.0)], [(0.0, -h2, 0.0)]) - 2 * g0_11) / (2 * h2**2)).real
    dDy_tr = ((shell_uv(pars, [(0.0, 0.0, -h2)], [(0.0, 0.0, h2)]) + shell_uv(pars, [(0.0, 0.0, h2)], [(0.0, 0.0, -h2)]) - 2 * g0_11) / (2 * h2**2)).real
    c12_12 = ((shell_uv(pars, [(0.0, -h2, -h2)], [(0.0, h2, 0.0), (0.0, 0.0, h2)])
               - shell_uv(pars, [(0.0, -h2, h2)], [(0.0, h2, 0.0), (0.0, 0.0, -h2)])
               - shell_uv(pars, [(0.0, h2, -h2)], [(0.0, -h2, 0.0), (0.0, 0.0, h2)])
               + shell_uv(pars, [(0.0, h2, h2)], [(0.0, -h2, 0.0), (0.0, 0.0, -h2)])) / (4 * h2**2)).real
    dga_tr = -c12_12 / 2
    c12_11 = ((shell_uv(pars, [(0.0, -h2, -h2)], [(0.0, h2, h2), (0.0, 0.0, 0.0)])
               - shell_uv(pars, [(0.0, -h2, h2)], [(0.0, h2, -h2), (0.0, 0.0, 0.0)])
               - shell_uv(pars, [(0.0, h2, -h2)], [(0.0, -h2, h2), (0.0, 0.0, 0.0)])
               + shell_uv(pars, [(0.0, h2, h2)], [(0.0, -h2, -h2), (0.0, 0.0, 0.0)])) / (4 * h2**2)).real
    # 4-pt checks
    g0_13 = shell_uv(pars, [(0.0, 0.0, 0.0)], [(0.0, 0.0, 0.0)] * 3)
    c13_x2 = ((shell_uv(pars, [(0.0, -h2, 0.0)], [(0.0, h2, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)])
               + shell_uv(pars, [(0.0, h2, 0.0)], [(0.0, -h2, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]) - 2 * g0_13) / (2 * h2**2)).real
    c13_y2 = ((shell_uv(pars, [(0.0, 0.0, -h2)], [(0.0, 0.0, h2), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)])
               + shell_uv(pars, [(0.0, 0.0, h2)], [(0.0, 0.0, -h2), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]) - 2 * g0_13) / (2 * h2**2)).real
    c13_xx = ((shell_uv(pars, [(0.0, -2 * h2, 0.0)], [(0.0, h2, 0.0), (0.0, h2, 0.0), (0.0, 0.0, 0.0)])
               - 2 * shell_uv(pars, [(0.0, 0.0, 0.0)], [(0.0, h2, 0.0), (0.0, -h2, 0.0), (0.0, 0.0, 0.0)])
               + shell_uv(pars, [(0.0, 2 * h2, 0.0)], [(0.0, -h2, 0.0), (0.0, -h2, 0.0), (0.0, 0.0, 0.0)])) / (4 * h2**2)).real
    c13_yy = ((shell_uv(pars, [(0.0, 0.0, -2 * h2)], [(0.0, 0.0, h2), (0.0, 0.0, h2), (0.0, 0.0, 0.0)])
               - 2 * shell_uv(pars, [(0.0, 0.0, 0.0)], [(0.0, 0.0, h2), (0.0, 0.0, -h2), (0.0, 0.0, 0.0)])
               + shell_uv(pars, [(0.0, 0.0, 2 * h2)], [(0.0, 0.0, -h2), (0.0, 0.0, -h2), (0.0, 0.0, 0.0)])) / (4 * h2**2)).real
    c13_lam = ((shell_uv(pars, [(0.0, -hq, 0.0)], [(0.0, hq, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)])
                - shell_uv(pars, [(0.0, hq, 0.0)], [(0.0, -hq, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)])) / (2 * hq) / 1j).real

    checks_trln = {
        "mass_shell_r3": abs(mass_shell),
        "dDelta": (dDel_tr, ana["dDelta"], abs(dDel_tr - ana["dDelta"]) / abs(ana["dDelta"])),
        "dgamma": (dgam_tr, ana["dgamma"], abs(dgam_tr - ana["dgamma"]) / abs(ana["dgamma"])),
        "dlam": (dlam_tr, ana["dlam"], abs(dlam_tr - ana["dlam"]) / abs(ana["dlam"])),
        "dDx": (dDx_tr, ana["dDx"], abs(dDx_tr - ana["dDx"]) / abs(ana["dDx"])),
        "dDy": (dDy_tr, ana["dDy"], abs(dDy_tr - ana["dDy"]) / abs(ana["dDy"])),
        "dg_a": (dga_tr, ana["dg_a"], abs(dga_tr - ana["dg_a"]) / abs(ana["dg_a"])),
        "G12_q1xq1y": (c12_11, 2 * (ana["dDx"] - ana["dDy"]), abs(c12_11 - 2 * (ana["dDx"] - ana["dDy"])) / abs(2 * (ana["dDx"] - ana["dDy"]))),
        "G13_q1x2": (c13_x2, -2 * (ana["dDx"] - ana["dDy"]), abs(c13_x2 + 2 * (ana["dDx"] - ana["dDy"])) / abs(2 * (ana["dDx"] - ana["dDy"]))),
        "G13_q1y2": (c13_y2, +2 * (ana["dDx"] - ana["dDy"]), abs(c13_y2 - 2 * (ana["dDx"] - ana["dDy"])) / abs(2 * (ana["dDx"] - ana["dDy"]))),
        "G13_q1xq2x": (c13_xx, 4 * ana["dg_a"], abs(c13_xx - 4 * ana["dg_a"]) / abs(4 * ana["dg_a"])),
        "G13_q1yq2y": (c13_yy, -4 * ana["dg_a"], abs(c13_yy + 4 * ana["dg_a"]) / abs(4 * ana["dg_a"])),
        "G13_lam": (c13_lam, -ana["dlam"], abs(c13_lam + ana["dlam"]) / abs(ana["dlam"])),
    }
    print(f"  mass on circular shell r=3: |val| = {checks_trln['mass_shell_r3']:.2e}")
    for k, v in checks_trln.items():
        if k == "mass_shell_r3":
            continue
        assert v[2] < 2e-4, f"Mismatch in {k}: {v}"
        print(f"  {k:12s}: TrLn={v[0]:+.8f}, ana={v[1]:+.8f}, rel_err={v[2]:.2e}")
    out["section4_trln_uv_checks"] = {k: (v if isinstance(v, float) else {"trln": v[0], "ana": v[1], "rel_err": v[2]}) for k, v in checks_trln.items()}

    # Noise 3-pt finite-q Ward convergence (2,0) -> (2,1)
    def int_disk(p_d, ext_phi, ext_th, Lam=20.0, n_r=40, n_th=32, nu_pts=60):
        ts = (np.arange(n_r) + 0.5) / n_r
        rs = Lam * ts**2
        drs = 2 * Lam * ts / n_r
        ths = np.linspace(0, 2 * np.pi, n_th, endpoint=False)
        tot = 0.0j
        for rv, dr in zip(rs, drs):
            tot += (sum(tr_ln_1loop(p_d, ext_phi, ext_th, (rv * np.cos(tv), rv * np.sin(tv)), nu_pts=nu_pts) for tv in ths) / n_th) * rv * dr / (2 * np.pi)
        return tot
    def rot_disk(p_d, ext_phi, ext_th, Lam=20.0, eps_a=1e-6, **kw):
        rl = lambda lst, a: [(w, np.cos(a)*kx + np.sin(a)*ky, -np.sin(a)*kx + np.cos(a)*ky) for (w, kx, ky) in lst]
        return (int_disk(p_d, rl(ext_phi, eps_a), rl(ext_th, eps_a), Lam, **kw) - int_disk(p_d, rl(ext_phi, -eps_a), rl(ext_th, -eps_a), Lam, **kw)) / (2 * eps_a)

    p1 = (0.37, 0.31, -0.23)
    p2 = (-p1[0], -p1[1], -p1[2])
    noise_conv = []
    for Lam in [5.0, 10.0, 20.0]:
        lhs = int_disk(pars, [p1, p2], [(0.0, 0.0, 0.0)], Lam=Lam)
        rhs = rot_disk(pars, [p1, p2], [], Lam=Lam)
        noise_conv.append({"Lam": Lam, "lhs": lhs.real, "rhs": rhs.real, "abs_diff": abs(lhs - rhs)})
        print(f"  Noise Ward (2,0)->(2,1) Lam={Lam:4.0f}: |diff| = {abs(lhs - rhs):.2e}")
    out["section4_noise_ward_convergence"] = noise_conv

    # O(lam^2) induced anisotropy in isotropic bare model (Dx=Dy=1, g_a=0, lam=1, m=0.5)
    p_iso = {"gam": 1.0, "lam": 1.0, "Dx": 1.0, "Dy": 1.0, "ga": 0.0, "Del": 1.0, "m": 0.5}
    rho_ly2 = 3 * p_iso["Del"] * (p_iso["lam"] / 2)**2 / (8 * np.pi * p_iso["m"] * np.sqrt(p_iso["Dx"] * p_iso["Dy"]))
    g0_i = int_disk(p_iso, [(0.0, 0.0, 0.0)], [(0.0, 0.0, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
    dDx_i = ((int_disk(p_iso, [(0.0, -h2, 0.0)], [(0.0, h2, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              + int_disk(p_iso, [(0.0, h2, 0.0)], [(0.0, -h2, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60) - 2 * g0_i) / (2 * h2**2)).real
    dDy_i = ((int_disk(p_iso, [(0.0, 0.0, -h2)], [(0.0, 0.0, h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              + int_disk(p_iso, [(0.0, 0.0, h2)], [(0.0, 0.0, -h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60) - 2 * g0_i) / (2 * h2**2)).real
    f11_i = ((int_disk(p_iso, [(0.0, -h2, -h2)], [(0.0, h2, h2), (0.0, 0.0, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              - int_disk(p_iso, [(0.0, -h2, h2)], [(0.0, h2, -h2), (0.0, 0.0, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              - int_disk(p_iso, [(0.0, h2, -h2)], [(0.0, -h2, h2), (0.0, 0.0, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              + int_disk(p_iso, [(0.0, h2, h2)], [(0.0, -h2, -h2), (0.0, 0.0, 0.0)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)) / (4 * h2**2)).real
    f12_i = ((int_disk(p_iso, [(0.0, -h2, -h2)], [(0.0, h2, 0.0), (0.0, 0.0, h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              - int_disk(p_iso, [(0.0, -h2, h2)], [(0.0, h2, 0.0), (0.0, 0.0, -h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              - int_disk(p_iso, [(0.0, h2, -h2)], [(0.0, -h2, 0.0), (0.0, 0.0, h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)
              + int_disk(p_iso, [(0.0, h2, h2)], [(0.0, -h2, 0.0), (0.0, 0.0, -h2)], Lam=30.0, n_r=60, n_th=32, nu_pts=60)) / (4 * h2**2)).real
    out["section4_iso_lam2_anisotropy"] = {
        "dDx": dDx_i, "dDy": dDy_i, "analytic_rho_ly2": rho_ly2,
        "G12_q1xq1y": f11_i, "G12_q1xq2y": f12_i, "induced_ga": -f12_i / 2,
        "induced_g_nd": dDx_i - dDy_i - f12_i / 2,
    }
    print(f"  Isotropic O(lam^2): dDx={dDx_i:+.2e}, dDy={dDy_i:+.7f} (ana {rho_ly2:+.7f}), G12_11={f11_i:+.7f}, G12_12={f12_i:+.7f}, g_nd={dDx_i-dDy_i-f12_i/2:+.2e}")

    # T1-only finite g_a generation check
    p_t1 = {"gam": 1.0, "lam": 0.0, "Dx": 1.7, "Dy": 0.9, "ga": 0.0, "Del": 1.0, "m": 0.5}
    f12_t1 = ((int_disk(p_t1, [(0.0, -h2, -h2)], [(0.0, h2, 0.0), (0.0, 0.0, h2)], Lam=25.0, n_r=50, n_th=32, nu_pts=60)
               - int_disk(p_t1, [(0.0, -h2, h2)], [(0.0, h2, 0.0), (0.0, 0.0, -h2)], Lam=25.0, n_r=50, n_th=32, nu_pts=60)
               - int_disk(p_t1, [(0.0, h2, -h2)], [(0.0, -h2, 0.0), (0.0, 0.0, h2)], Lam=25.0, n_r=50, n_th=32, nu_pts=60)
               + int_disk(p_t1, [(0.0, h2, h2)], [(0.0, -h2, 0.0), (0.0, 0.0, -h2)], Lam=25.0, n_r=50, n_th=32, nu_pts=60)) / (4 * h2**2)).real
    out["section4_T1_only_finite_ga"] = {"G12_q1xq2y": f12_t1, "induced_ga_finite": -f12_t1 / 2}
    print(f"  T1-only finite g_a: G12_q1xq2y={f12_t1:+.8f}, induced finite g_a={-f12_t1/2:+.8f}")

    # ------------------------------------------------------------------
    # 5. Higher-loop all-orders-in-u exact checks:
    #    (a) O(kappa_a^2) on g_nd = 0: K_iso * F = -d_z[G_zb * d_zb(zb*F)]
    #    (b) O(g_a^2) at kappa_a = 0, lam = 0: 2-loop c_2 and 3-loop gamma + Poisson k-space W_3 check
    #    (c) Exact d-dim cancellation N1(d) - K1(d) = 0 for all d
    # ------------------------------------------------------------------
    section("5. Higher-loop checks: O(kappa_a^2) on g_nd=0 & O(g_a^2) 2-loop/3-loop + k-space Poisson check")
    z, zb = sp.symbols("z zb", positive=True)
    G_f = sp.Function("G")(z, zb)
    C_f = sp.Function("C")(z, zb)
    F_f = sp.Function("F")(z, zb)
    subF = lambda ex: (ex.subs(sp.diff(F_f, z, zb), (4 * sp.diff(C_f, z, zb) + 16 * sp.diff(C_f, z) * sp.diff(C_f, zb)) * F_f)
                         .subs(sp.diff(F_f, z), 4 * sp.diff(C_f, z) * F_f)
                         .subs(sp.diff(F_f, zb), 4 * sp.diff(C_f, zb) * F_f))
    c_dbe2_ka = -4 * sp.diff(C_f, z) * sp.diff(G_f, zb) - sp.diff(G_f, z, zb)
    c_e2_ka = (16 * sp.diff(C_f, z) * sp.diff(C_f, zb) * sp.diff(G_f, zb)
               + 4 * sp.diff(C_f, zb) * sp.diff(G_f, z, zb)
               + 4 * sp.diff(G_f, zb) * sp.diff(C_f, z, zb))
    assert sp.simplify(subF((c_dbe2_ka - zb * c_e2_ka) * F_f + sp.diff(sp.diff(G_f, zb) * sp.diff(zb * F_f, zb), z))) == 0
    print("O(kappa_a^2) g_nd=0 exact identity K_iso*F = -d_z[G_zb * d_zb(zb*F)] verified = 0 (all u).")

    # d-dim 1-loop cancellation at kappa_a = 0, g_a != 0
    d_sym = sp.Symbol("d")
    N1_d = 4 * (1 / (d_sym * (d_sym + 2))) * (d_sym * (d_sym + 2) / 8)
    K1_d = 2 * (1 / d_sym) * (d_sym / 2) - 4 * (1 / (d_sym * (d_sym + 2))) * (d_sym * (d_sym + 2) / 8)
    assert sp.simplify(N1_d - K1_d) == 0
    print("Exact d-dim 1-loop cancellation N1(d) - K1(d) = 0 verified for all d.")

    # O(g_a^2) Cartesian Wick calculation (exact 1/8u normalization verified!)
    a1, a2, bx1, by1, bx2, by2, c2_s = sp.symbols("a1 a2 bx1 by1 bx2 by2 c2")
    C0_s, C_s, Cx, Cy, Cxx, Cxy, Cyy, G_s, Gx, Gy, Cxx0 = sp.symbols("C0 C Cx Cy Cxx Cxy Cyy G Gx Gy Cxx0")
    Q = (a1**2 * C0_s + a2**2 * C0_s + 2 * a1 * a2 * C_s
         + 2 * a1 * (-bx2 * Cx - by2 * Cy) + 2 * a2 * (bx1 * Cx + by1 * Cy)
         + (bx1**2 + by1**2 + bx2**2 + by2**2) * Cxx0
         + 2 * (-bx1 * bx2 * Cxx - (bx1 * by2 + by1 * bx2) * Cxy - by1 * by2 * Cyy)
         + 2 * c2_s * (a1 * G_s + bx1 * Gx + by1 * Gy))
    Z = sp.exp(sp.Rational(1, 2) * Q)
    def avg_term(a1v, a2v, gx1p, gy1p, gx2p, gy2p, pphi2):
        ex = Z
        for _ in range(gx1p): ex = sp.diff(ex, bx1)
        for _ in range(gy1p): ex = sp.diff(ex, by1)
        for _ in range(gx2p): ex = sp.diff(ex, bx2)
        for _ in range(gy2p): ex = sp.diff(ex, by2)
        for _ in range(pphi2): ex = sp.diff(ex, c2_s)
        return sp.simplify(ex.subs({a1: a1v, a2: a2v, bx1: 0, by1: 0, bx2: 0, by2: 0, c2_s: 0}) / sp.exp(-4 * (C0_s - C_s)))

    def avg_V1V2(pphi2, e2v, d2x):
        tot = 0
        for sgn in [+1, -1]:
            a1v, a2v = sgn * 2 * sp.I, -sgn * 2 * sp.I
            p1l = [(2, 0, 1), (0, 2, -1), (1, 1, -2 * sgn * sp.I)]
            p2l = [(2, 0, 1), (0, 2, -1), (1, 1, 2 * sgn * sp.I)]
            if d2x:
                p2l += [(1, 0, 2 * d2x), (0, 1, 2 * sgn * sp.I * d2x)]
            sub = sum(c1 * c2v * avg_term(a1v, a2v, x1p, y1p, x2p, y2p, pphi2)
                      for (x1p, y1p, c1) in p1l for (x2p, y2p, c2v) in p2l)
            tot += (-sgn * sp.I / 2) * (sgn * sp.I / 2) * sp.exp(a2v * e2v) * sub
        return sp.simplify(tot)

    s_s, u_s = sp.symbols("s u", positive=True)
    subs_cart = {
        G_s: sp.exp(-s_s) / sp.pi, Gx: -2 * sp.sqrt(s_s) * sp.exp(-s_s) / sp.pi, Gy: 0,
        Cx: -2 * u_s / sp.sqrt(s_s) * (1 - sp.exp(-s_s)), Cy: 0,
        Cxx: 2 * u_s / s_s * (1 - sp.exp(-s_s)) - 4 * u_s * sp.exp(-s_s),
        Cyy: -2 * u_s / s_s * (1 - sp.exp(-s_s)), Cxy: 0,
    }
    e2s, d2xs = sp.symbols("e2s d2xs")
    N_c = sp.simplify(avg_V1V2(0, 0, 0).subs(subs_cart) / (8 * u_s))
    d_e2 = sp.diff(avg_V1V2(1, e2s, 0), e2s).subs(e2s, 0)
    d_d2x = sp.diff(avg_V1V2(1, 0, d2xs), d2xs).subs(d2xs, 0)
    G_c = sp.simplify((sp.pi / 8) * d_e2.subs(subs_cart))
    K_c = sp.simplify((sp.pi / 4) * (sp.Rational(1, 2) * s_s * d_e2 - sp.sqrt(s_s) * d_d2x).subs(subs_cart))
    D_c = sp.simplify(N_c - G_c - K_c)

    h_fn = lambda v: np.log(v) + special.exp1(v)
    def series_int(ex, ord_m, h_use=None):
        hf = h_fn if h_use is None else h_use
        cs = [sp.lambdify(s_s, sp.simplify(ex.diff(u_s, n).subs(u_s, 0) / math.factorial(n)), "numpy") for n in range(ord_m + 1)]
        fn = lambda v: sum(cs[n](v) * ((-4.0 * hf(v)) ** (ord_m - n)) / math.factorial(ord_m - n) for n in range(ord_m + 1))
        return integrate.quad(fn, 1e-13, 60.0, limit=300, epsabs=1e-13, epsrel=1e-11)[0]

    h_r_fn = lambda v: special.exp1(v)
    N1 = series_int(N_c, 1); G1 = series_int(G_c, 1); K1 = series_int(K_c, 1)
    D1 = series_int(D_c, 1); D2 = series_int(D_c, 2)
    G2 = series_int(G_c, 2); G3 = series_int(G_c, 3)
    D2_r = series_int(D_c, 2, h_use=h_r_fn)
    G3_r = series_int(G_c, 3, h_use=h_r_fn)
    c2_ana = 16.0 * (1.0 / 3.0 - math.log(4.0 / 3.0))
    c2_r_ana = 16.0 * (1.0 / 12.0 - math.log(4.0 / 3.0))
    g3_ana = 32.0 * math.log(256.0 / 243.0)
    g3_r_ana = 96.0 * math.log(8.0 / 9.0)
    assert abs(N1 - 1.0) < 1e-10 and abs(K1 - 1.0) < 1e-10 and abs(G1) < 1e-10
    assert abs(D1) < 1e-10 and abs(D2 - c2_ana) < 1e-9 and abs(D2_r - c2_r_ana) < 1e-9
    assert abs(G2) < 1e-10 and abs(G3 - g3_ana) < 1e-9 and abs(G3_r - g3_r_ana) < 1e-9
    # Verify exact antiderivatives for D_c[u^1] and G_c[u^2]
    assert sp.simplify(D_c.diff(u_s).subs(u_s, 0) - sp.diff(2 * s_s * sp.exp(-2 * s_s), s_s)) == 0
    assert sp.simplify(G_c.diff(u_s, 2).subs(u_s, 0) / 2 - sp.diff(8 * (sp.exp(-2 * s_s) - sp.exp(-3 * s_s)), s_s)) == 0

    # Exact Poisson 2-loop momentum-space check of W_3 = -16 ln(4/3)
    def phi_int_exact(yv):
        p1v = 2 * np.pi / abs(1.0 - yv**2)
        p2v = 2 * np.pi / np.sqrt((2 + 2 * yv**2)**2 - (2 * yv)**2)
        return -0.5 * ((1.0 - yv**2) / (1.0 + yv**2) * p1v + (2 * yv**2) / (1.0 + yv**2) * p2v)
    r_lo, _ = integrate.quad(lambda yv: yv * phi_int_exact(yv), 0, 1.0 - 1e-12, limit=200)
    r_hi, _ = integrate.quad(lambda yv: yv * phi_int_exact(yv), 1.0 + 1e-12, np.inf, limit=300)
    w3_kspace = (16.0 / np.pi) * (r_lo + r_hi)
    w3_ana = -16.0 * math.log(4.0 / 3.0)
    assert abs(w3_kspace - w3_ana) < 1e-9

    print(f"  1-loop: N1={N1:+.10f}, G1={G1:+.2e}, K1={K1:+.10f}, D1={D1:+.2e}")
    print(f"  2-loop (t-fixed): D2={D2:+.12f} (exact 16*(1/3-ln(4/3))={c2_ana:+.12f}, diff={D2-c2_ana:+.2e}), G2={G2:+.2e}")
    print(f"  2-loop (r-fixed): D2_r={D2_r:+.12f} (exact 16*(1/12-ln(4/3))={c2_r_ana:+.12f}, diff={D2_r-c2_r_ana:+.2e})")
    print(f"  3-loop (t-fixed): G3={G3:+.12f} (exact 32*ln(256/243)={g3_ana:+.12f}, diff={G3-g3_ana:+.2e})")
    print(f"  3-loop (r-fixed): G3_r={G3_r:+.12f} (exact 96*ln(8/9)={g3_r_ana:+.12f}, diff={G3_r-g3_r_ana:+.2e})")
    print(f"  2-loop k-space Poisson W_3={w3_kspace:+.12f} (exact -16*ln(4/3)={w3_ana:+.12f}, diff={w3_kspace-w3_ana:+.2e})")
    out["section5_higher_loop"] = {
        "O_ka2_gnd0_total_deriv": "PASS",
        "d_dim_N1_minus_K1": "0 for all d",
        "T2_1loop": {"N1": N1, "G1": G1, "K1": K1, "D1": D1},
        "T2_2loop": {"c2_t_num": D2, "c2_t_exact": c2_ana, "c2_r_num": D2_r, "c2_r_exact": c2_r_ana, "G2": G2, "W3_kspace": w3_kspace, "W3_exact": w3_ana},
        "T2_3loop": {"G3_t_num": G3, "G3_t_exact": g3_ana, "G3_r_num": G3_r, "G3_r_exact": g3_r_ana},
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL CHECKS PASSED. Saved {out_path}")

if __name__ == "__main__":
    main()
