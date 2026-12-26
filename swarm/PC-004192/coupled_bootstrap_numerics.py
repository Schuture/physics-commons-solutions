"""Reproducible numerical cutting-plane SDP/LP suite for the coupled 10D N=(1,0)
tree-level dispersive bootstrap (CLARABEL, 1 core, <2 GB RAM).

Runs four systems in D=10 with sampled impact-parameter rows and
leading asymptotic sign checks. All objectives are floating-point diagnostics.
  1. Pure hhhh benchmark (reproducing arXiv:2606.09980 Eq. (37): g0*M^2/(8piG) >= -7.08).
  2. Common-function ansatz f(s;t,u)=f(s;u,t) (M1=0, M2(t,u)=Mgghh=f, Mhhhh=f+cyc).
  3. Pure gggg with M1=0 (exact 3-channel reduction a_1, a_e, a_o) at N=4 and N=32.
  4. Coupled gggg + gghh(ij) + hhhh (2x2 singlet PSD block, n_H=1, + gh channel) at N=32,
     both M1=0 and M1 free (Y coefficient eliminated), plus direct bound_G_over_Y / feas_G8 infeasibility checks
     within the reduced system. No X_0 or fixed heterotic ratios are imposed.

Outputs:
  bootstrap_results.json
  dual_certs.npz
"""

from functools import cache, lru_cache
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma, jv
import sympy as sp


# ---------------------------------------------------------------------------
# Shared kernels
# ---------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent


def PJ_vec(J, xs, D=10):
    xs = np.asarray(xs, dtype=float)
    if J == 0:
        return np.ones_like(xs)
    if J == 1:
        return xs.copy()
    lam = (D - 3) / 2.0
    pm1 = np.ones_like(xs)
    p0 = xs.copy()
    for k in range(1, J):
        p1 = (2.0 * (k + lam) * xs * p0 - k * pm1) / (k + 2.0 * lam)
        pm1, p0 = p0, p1
    return p0


def series_mul(a, b, deg):
    c = np.zeros(deg + 1)
    for i in range(min(len(a), deg + 1)):
        for j in range(min(len(b), deg + 1 - i)):
            c[i + j] += a[i] * b[j]
    return c


def pow_inv_1_plus_u(k, deg):
    out = np.zeros(deg + 1)
    val = 1.0
    for r in range(deg + 1):
        out[r] = val
        val *= -(k + r) / (r + 1)
    return out


@lru_cache(maxsize=24000)
def build_fwd(m2, J, max_k, max_r, D=10):
    inv_m2 = 1.0 / m2
    pj_u = np.zeros(max_r + 1)
    nu = (D - 2) / 2.0
    val = 1.0
    pj_u[0] = 1.0
    for r in range(1, min(J, max_r) + 1):
        val *= (J - r + 1) * (J + D - 3 + r - 1) * inv_m2 / ((nu + r - 1) * r)
        pj_u[r] = val
    F_su = np.zeros((max_k + 1, max_r + 1))
    F_tu = np.zeros((max_k + 1, max_r + 1))
    for k in range(max_k + 1):
        pref = inv_m2 ** k
        F_su[k] = pref * pj_u
        pi = pow_inv_1_plus_u(k + 1, max_r)
        F_tu[k] = ((-1.0) ** k) * pref * series_mul(
            np.array([pi[r] * (inv_m2 ** r) for r in range(max_r + 1)]), pj_u, max_r
        )
    return F_su, F_tu, F_su + F_tu


def hh_moment(m2, k, r, pj_u):
    """Coefficient of u^r in Eq. (24) of arXiv:2606.09980.

    With z=m^2 and a=k/2, the kernel relative to the dm^2/m^2
    measure is z^(-k) P [(1+u/z)^(-a) + (1+u/z)^(-a-1)].
    In particular k=2, r=0 gives 2/z^2.
    """
    if k < 2 or k % 2:
        raise ValueError("k must be even and positive")
    a = k // 2
    pm = pow_inv_1_plus_u(a, r) + pow_inv_1_plus_u(a + 1, r)
    return sum(pm[i] * pj_u[r-i] / m2**i for i in range(r+1)) / m2**k


@cache
def make_quad_full(p_max=1.0, n_gl=150):
    x, w = leggauss(n_gl)
    y = 0.5 * (x + 1.0)
    dy = 0.5 * w
    return p_max * (1.0 - y ** 2), 2.0 * p_max * y * dy


@lru_cache(maxsize=4000)
def grid_PJ(m2, J, D, order):
    # Shared 150-point grid. These samples and build_fwd outputs are read-only.
    ps, _ = make_quad_full(1.0, order)
    return PJ_vec(J, 1.0 - 2.0 * ps**2 / m2, D)


def bessel_g(bp, D=10):
    nu = (D - 4) / 2.0
    bp = np.asarray(bp, dtype=float)
    g = np.ones_like(bp)
    nz = bp >= 1e-10
    g[nz] = gamma(nu + 1) * jv(nu, bp[nz]) / (0.5 * bp[nz]) ** nu
    return g


def build_wp_basis(k_max, n_gl=150):
    ps, ws = make_quad_full(1.0, n_gl)
    k_list = list(range(1, k_max + 1))
    M_raw = np.array([ps ** (k + 0.5) for k in k_list])
    W_sqrt = np.sqrt(ws)
    Q, R_qr = np.linalg.qr((M_raw * W_sqrt[None, :]).T)
    wt_mat = (Q * W_sqrt[:, None]).T
    T = np.linalg.inv(R_qr.T)
    lhs_G1 = T @ np.array([1.0 / (k - 0.5) for k in k_list])
    lhs_c0 = T @ np.array([1.0 / (k + 1.5) for k in k_list])
    one_k = wt_mat @ np.ones_like(ps)
    return ps, ws, k_list, wt_mat, T, lhs_G1, lhs_c0, one_k


def nrm(v):
    mx = np.max(np.abs(v))
    return v / mx if mx > 1e-14 else None


@cache
def invert_so_n(N):
    a1, a2, a3, a4, a5, a6 = sp.symbols("a1:7")
    m1st, m1su, m1tu, m2st, m2su, m2tu = sp.symbols("m1st m1su m1tu m2st m2su m2tu")
    nV = sp.Rational(N * (N - 1), 2)
    sol = sp.solve([
        sp.Rational(N - 1, 2) * (m1st + m1su) + sp.Rational(1, 2) * m1tu + nV * m2tu + m2st + m2su - a1,
        sp.Rational(N - 2, 4) * (m1st + m1su) + sp.Rational(1, 2) * m1tu + m2st + m2su - a2,
        sp.Rational(1, 2) * m1tu + m2st + m2su - a3,
        -m1tu + m2st + m2su - a4,
        sp.Rational(N - 2, 4) * (m1su - m1st) + m2st - m2su - a5,
        m2st - m2su - a6,
    ], [m1st, m1su, m1tu, m2st, m2su, m2tu])
    As = [a1, a2, a3, a4, a5, a6]
    return {
        nm: np.array([float(sp.expand(sol[sym]).coeff(a)) for a in As])
        for sym, nm in [
            (m1st, "m1_st"), (m1su, "m1_su"), (m1tu, "m1_tu"),
            (m2st, "m2_st"), (m2su, "m2_su"), (m2tu, "m2_tu"),
        ]
    }


def reduced_double_trace(N):
    """Return (m2_st, m2_su, m2_tu) per unit channel density when M1=0.

    The color labels are zero-based as in invert_so_n. At even spin
    a_1 = 2 m2_st + nV m2_tu, a_e = 2 m2_st. At odd spin
    a_o = m2_st - m2_su with m2_st = -m2_su.
    """
    nV = N * (N-1) // 2
    return {0: (0., 0., 1/nV), 1: (.5, .5, -1/nV), 4: (.5, -.5, 0.)}


def solve_cutting_plane(ny, Aeq, beq, c_obj, eval_pt_fn, eval_bessel_fn,
                        mono_cons_fn=None, eliminate_equalities=False, D=10,
                        tol_oos=5e-7, max_iter=30, tol_sol=1e-8):
    import cvxpy as cp  # Only the solve needs the optimization package.

    # Reuse the same mass/spin and Bessel rows at successive cuts.
    # The cache belongs to this optimization and is released on return.
    eval_pt_fn = cache(eval_pt_fn)
    eval_bessel_fn = cache(eval_bessel_fn)
    rs = np.maximum(np.max(np.abs(Aeq), axis=1), 1.0)
    Aeq_s = Aeq / rs[:, None]
    beq_s = beq / rs

    scalar_cons = []
    psd_cons = []

    def add_pt(m2, J):
        sc_list, p_tup = eval_pt_fn(m2, J)
        for w in sc_list:
            nw = nrm(w)
            if nw is not None:
                scalar_cons.append(nw)
        if p_tup is not None:
            w11, w12, w22 = p_tup
            mx = max(np.max(np.abs(w11)), np.max(np.abs(w12)), np.max(np.abs(w22)))
            if mx > 1e-14:
                psd_cons.append((w11 / mx, w12 / mx, w22 / mx))

    for m2 in [1.0, 1.1, 1.3, 1.7, 2.5, 4.5, 10.0, 40.0, 300.0]:
        for J in [0, 2, 4, 6, 10, 16, 26, 44]:
            add_pt(m2, J)
        for J in [1, 3, 5, 7, 11, 17, 27, 45]:
            add_pt(m2, J)
    for b in np.concatenate([np.linspace(0.0, 20.0, 35), np.linspace(21.0, 120.0, 30), np.linspace(130.0, 1500.0, 20)]):
        for par in [0, 1]:
            sc_list = eval_bessel_fn(b, par)
            for w in sc_list:
                nw = nrm(w)
                if nw is not None:
                    scalar_cons.append(nw)

    oos_pts = [
        (m2, J)
        for m2 in list(np.linspace(1.0, 2.0, 20)) + list(np.geomspace(2.2, 1e2, 20)) + list(np.geomspace(1.2e2, 1e4, 10))
        for J in list(range(0, 52, 2)) + [80, 140, 240, 400] + list(range(1, 53, 2)) + [81, 141, 241, 401]
    ]
    oos_b = list(np.concatenate([np.linspace(0.0, 20.0, 60), np.linspace(21.0, 200.0, 60), np.linspace(220.0, 5000.0, 60)]))

    # If a g0 scan fails, retry with the linear equalities in Aeq
    # enforced by an affine parameterization of the search space.
    # Keep the original row scaling for checking candidate vectors.
    if eliminate_equalities:
        left, sv, vt = np.linalg.svd(Aeq_s, full_matrices=True)
        rank = np.count_nonzero(sv > 1e-12 * sv[0])
        base = vt[:rank].T @ ((left[:, :rank].T @ beq_s) / sv[:rank])
        directions = vt[rank:].T
        if (np.max(abs(Aeq_s @ base - beq_s)) > 1e-11 or
                np.max(abs(Aeq_s @ directions)) > 1e-11):
            raise ValueError("Inconsistent equality parameterization")
    for it in range(max_iter):
        if eliminate_equalities:
            y = base + directions @ cp.Variable(directions.shape[1])
            cons = [np.array(scalar_cons) @ y >= 0]
        else:
            y = cp.Variable(ny)
            cons = [Aeq_s @ y == beq_s, np.array(scalar_cons) @ y >= 0]
        if mono_cons_fn is not None:
            cons.extend(mono_cons_fn(y))
        if psd_cons:
            W11 = np.array([p[0] for p in psd_cons])
            W12 = np.array([p[1] for p in psd_cons])
            W22 = np.array([p[2] for p in psd_cons])
            a = W11 @ y
            b = W12 @ y
            c = W22 @ y
            cons.extend([a >= 0, c >= 0, cp.SOC(a + c, cp.vstack([2.0 * b, a - c]))])
        prob = cp.Problem(cp.Minimize(c_obj @ y), cons)
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol_sol, tol_gap_rel=tol_sol, tol_feas=tol_sol, max_iter=500)
        except Exception as e:
            return {"status": f"ERR: {e}", "val": None, "y": None, "it": it, "oos_min": None}
        if prob.status not in ["optimal", "optimal_inaccurate"]:
            return {"status": prob.status, "val": None, "y": None, "it": it, "oos_min": None}
        yv = np.array(y.value, dtype=float)
        worst = 1e9
        worst_info = None
        new_s = []
        new_p = []
        for (m2, J) in oos_pts:
            sc_list, p_tup = eval_pt_fn(m2, J)
            for idx_w, w in enumerate(sc_list):
                nw = nrm(w)
                if nw is not None:
                    val = float(nw @ yv)
                    if val < worst:
                        worst = val
                        worst_info = ("pt", m2, J, idx_w)
                    if val < -tol_oos:
                        new_s.append((val, nw))
            if p_tup is not None:
                w11, w12, w22 = p_tup
                mx = max(np.max(np.abs(w11)), np.max(np.abs(w12)), np.max(np.abs(w22)))
                if mx > 1e-14:
                    av = float((w11 / mx) @ yv)
                    bv = float((w12 / mx) @ yv)
                    cv = float((w22 / mx) @ yv)
                    lm = 0.5 * ((av + cv) - math.sqrt((av - cv) ** 2 + 4 * bv * bv))
                    if lm < worst:
                        worst = lm
                        worst_info = ("psd", m2, J)
                    if lm < -tol_oos:
                        new_p.append((lm, (w11 / mx, w12 / mx, w22 / mx)))
        for b in oos_b:
            for par in [0, 1]:
                for idx_w, w in enumerate(eval_bessel_fn(b, par)):
                    nw = nrm(w)
                    if nw is not None:
                        val = float(nw @ yv)
                        if val < worst:
                            worst = val
                            worst_info = ("b", float(b), par, idx_w)
                        if val < -tol_oos:
                            new_s.append((val, nw))
        if worst >= -tol_oos:
            eq_res = float(np.max(np.abs(Aeq_s @ yv - beq_s)))
            return {"status": prob.status, "val": float(prob.value), "y": yv, "it": it,
                    "oos_min": worst, "worst_info": worst_info, "eq_res": eq_res}
        new_s.sort(key=lambda t: t[0])
        new_p.sort(key=lambda t: t[0])
        for _, nw in new_s[:10]:
            scalar_cons.append(nw)
        for _, pw in new_p[:5]:
            psd_cons.append(pw)
    eq_res = float(np.max(np.abs(Aeq_s @ yv - beq_s)))
    return {"status": f"MAX_ITER({prob.status})", "val": float(prob.value), "y": yv,
            "it": max_iter, "oos_min": worst, "worst_info": worst_info, "eq_res": eq_res}


# ---------------------------------------------------------------------------
# System 1: Pure hhhh benchmark (2606.09980 Eq. (37))
# ---------------------------------------------------------------------------

def run_hhhh_benchmark(k_max, n_max, D=10):
    ps, ws, k_list, wt_mat, T, lhs_G1, lhs_c0, one_k = build_wp_basis(k_max)
    lhs_G = 2.0 * lhs_G1  # Eq. (29): -(2/u) 8*pi*G + g_0 = (2/p^2) 8*pi*G + g_0
    # Null constraints X_{n,l} from 2606.09980 Eq. (32): n = 4..n_max, l = 1..floor((n-1)/3)
    nulls = [(n, l) for n in range(4, n_max + 1) for l in range(1, (n - 1) // 3 + 1)]
    K = len(k_list)
    ny = K + len(nulls)

    def x_nl_vec(m2, J):
        # X_{n,l} = Res_{u=0} (1/u) [ (1/(m^{2(n-l+1)} u^l) - 1/(u^{n-l} m^{2l+2})) - (m^2 -> -m^2 - u) ] m^2 P_J(1+2u/m^2)
        out = np.zeros(len(nulls))
        if not nulls:
            return out
        max_deg = max(n - l for n, l in nulls) + 1
        inv_m2 = 1.0 / m2
        nu = (D - 2) / 2.0
        pj_u = np.zeros(max_deg + 1)
        val = 1.0
        pj_u[0] = 1.0
        for r in range(1, min(J, max_deg) + 1):
            val *= (J - r + 1) * (J + D - 3 + r - 1) * inv_m2 / ((nu + r - 1) * r)
            pj_u[r] = val
        for idx_n, (n, l) in enumerate(nulls):
            a_p = n - l + 1
            b_p = l + 1
            # Term 1: m2^{-a_p} * u^{-l} * m2 * P_J -> coeff of u^l in P_J * m2^{1 - a_p}
            t1 = (inv_m2 ** (a_p - 1)) * pj_u[l]
            # Term 2: -m2^{-b_p} * u^{-(n-l)} * m2 * P_J
            t2 = -(inv_m2 ** (b_p - 1)) * pj_u[n - l]
            # Term 3: -(-m2 - u)^{-a_p} * u^{-l} * m2 * P_J = -(-1)^{a_p} m2^{1-a_p} (1+u/m2)^{-a_p} * u^{-l} * P_J
            pi_a = pow_inv_1_plus_u(a_p, l)
            sa = series_mul(np.array([pi_a[r] * (inv_m2 ** r) for r in range(l + 1)]), pj_u[:l + 1], l)
            t3 = -((-1.0) ** a_p) * (inv_m2 ** (a_p - 1)) * sa[l]
            # Term 4: +(-m2 - u)^{-b_p} * u^{-(n-l)} * m2 * P_J
            pi_b = pow_inv_1_plus_u(b_p, n - l)
            sb = series_mul(np.array([pi_b[r] * (inv_m2 ** r) for r in range(n - l + 1)]), pj_u[:n - l + 1], n - l)
            t4 = ((-1.0) ** b_p) * (inv_m2 ** (b_p - 1)) * sb[n - l]
            out[idx_n] = t1 + t2 + t3 + t4
        return out

    Aeq = np.zeros((1, ny))
    Aeq[0, :K] = lhs_c0
    beq = np.array([1.0])
    c_obj = np.zeros(ny)
    c_obj[:K] = lhs_G

    def eval_pt(m2, J):
        if J % 2 != 0:
            return [], None
        uv = -(ps ** 2)
        pj = grid_PJ(m2, J, D, len(ps))
        w = np.zeros(ny)
        w[:K] = wt_mat @ (((2 * m2 + uv) / (m2 + uv)) * pj - 2.0 * (uv * uv) / (m2 * m2 - uv * uv))
        w[K:] = x_nl_vec(m2, J)
        return [w], None

    def eval_bessel(b, par):
        if par != 0:
            return []
        w = np.zeros(ny)
        w[:K] = 2.0 * (wt_mat @ bessel_g(b * ps, D))
        return [w]

    res = solve_cutting_plane(ny, Aeq, beq, c_obj, eval_pt, eval_bessel,
                              mono_cons_fn=lambda y: [(T.T @ y[:K])[0] >= 0], D=D)
    val = -res["val"] if res["val"] is not None else None
    print(f"  [hhhh] k={k_max} n={n_max} nulls={len(nulls)}: {res['status']} objective={val:+.4f} it={res['it']} OOS={res['oos_min']:.2e}")
    return {
        "meta": {"system": "hhhh", "D": D, "k_max": k_max, "n_max": n_max, "n_nulls": len(nulls),
                 "status": res["status"], "bound": val, "it": res["it"], "oos_min": res["oos_min"], "eq_res": res.get("eq_res")},
        "cert": {"y": res["y"], "T": T, "lhs_G": lhs_G, "lhs_c0": lhs_c0, "nulls": np.array(nulls, dtype=int)},
    }


# ---------------------------------------------------------------------------
# System 2: Common-function ansatz f(s;t,u) = f(s;u,t)
# ---------------------------------------------------------------------------

def run_f_stu(k_max, n_max, D=10):
    ps, ws, k_list, wt_mat, T, lhs_G1, lhs_c0, one_k = build_wp_basis(k_max)
    K = len(k_list)
    Bh = [(a, b) for d in range(n_max + 1) for b in range(d // 2 + 1) for a in [d - 2 * b]]
    hk_pairs = [(k, r) for k in range(1, n_max + 1) for r in range(n_max + 1 - k)]
    kk_pairs = [(k, r) for k in range(1, n_max + 1) for r in range(n_max + 1 - k)]
    ny = K + len(hk_pairs) + len(kk_pairs)
    o_h = K
    o_k = K + len(hk_pairs)

    C_eq = np.zeros((len(Bh), ny))
    for i, (a, b) in enumerate(Bh):
        if a == 0 and b == 0:
            C_eq[i, :K] += lhs_c0
        for hi, (k, rr) in enumerate(hk_pairs):
            j = k - a
            if 0 <= j <= b and 2 * b - j == rr:
                C_eq[i, o_h + hi] += ((-1) ** b) * math.comb(b, j)
        for ki, (k, rr) in enumerate(kk_pairs):
            j = k - b
            if 0 <= j <= b and a + b - j == rr:
                C_eq[i, o_k + ki] += ((-1) ** b) * math.comb(b, j)
    nz_rows = [i for i in range(len(Bh)) if np.max(np.abs(C_eq[i])) > 1e-14]
    Aeq = C_eq[nz_rows]
    beq = np.zeros(len(Aeq))
    beq[0] = 1.0
    c_obj = np.zeros(ny)
    c_obj[:K] = lhs_G1

    def eval_pt(m2, J):
        uv = -(ps ** 2)
        pj = grid_PJ(m2, J, D, len(ps))
        fs, ft, fst = build_fwd(m2, J, n_max, n_max, D)
        if J % 2 == 0:
            rs = np.zeros(ny)
            rt = np.zeros(ny)
            rs[:K] = wt_mat @ (-uv / (m2 - uv))
            rt[:K] = wt_mat @ (((2 * m2 + uv) * pj + uv) / (m2 + uv))
            for hi, (k, rr) in enumerate(hk_pairs):
                rs[o_h + hi] = fs[k, rr]
                rt[o_h + hi] = ft[k, rr]
            for ki, (k, rr) in enumerate(kk_pairs):
                rt[o_k + ki] = fst[k, rr]
            return [rs, rt], None
        else:
            rt = np.zeros(ny)
            rt[:K] = wt_mat @ (((2 * m2 + uv) * pj - uv) / (m2 + uv))
            for hi, (k, rr) in enumerate(hk_pairs):
                rt[o_h + hi] = -ft[k, rr]
            for ki, (k, rr) in enumerate(kk_pairs):
                rt[o_k + ki] = fst[k, rr]
            return [rt], None

    def eval_bessel(b, par):
        rt = np.zeros(ny)
        rt[:K] = 2.0 * (wt_mat @ bessel_g(b * ps, D))
        return [rt]

    res = solve_cutting_plane(ny, Aeq, beq, c_obj, eval_pt, eval_bessel,
                              mono_cons_fn=lambda y: [(T.T @ y[:K])[0] >= 0], D=D)
    val = -res["val"] if res["val"] is not None else None
    print(f"  [f_stu] k={k_max} n={n_max}: {res['status']} objective={val:+.4f} it={res['it']} OOS={res['oos_min']:.2e}" if val is not None else f"  [f_stu] k={k_max} n={n_max}: {res['status']}")
    return {
        "meta": {"system": "f_stu", "D": D, "k_max": k_max, "n_max": n_max,
                 "status": res["status"], "bound": val, "it": res["it"], "oos_min": res["oos_min"], "eq_res": res.get("eq_res")},
        "cert": {"y": res["y"], "T": T, "lhs_G1": lhs_G1, "lhs_c0": lhs_c0,
                 "hk_pairs": np.array(hk_pairs, dtype=int), "kk_pairs": np.array(kk_pairs, dtype=int)},
    }


# ---------------------------------------------------------------------------
# Systems 3 & 4: Pure gggg (M1=0) and Coupled gggg + gghh + hhhh
# ---------------------------------------------------------------------------

def run_coupled(N, k_max, n_max, include_cpld=False, M1_zero=True, mode="min_g02", D=10, n_H=1):
    invN = invert_so_n(N)
    reduced = reduced_double_trace(N)
    nV = N * (N - 1) // 2
    ps, ws, k_list, wt_mat, T, lhs_G1, lhs_c0, one_k = build_wp_basis(k_max)
    # Scalar hhhh = f(s;t,u) + cyclic with f ~ -H/s. Its pole row
    # has H/p^2. The separate Eq. (15) pure-hhhh benchmark has 2H/p^2.
    lhs_G_hh = lhs_G1
    K = len(k_list)

    idx = 0
    def alloc(n):
        nonlocal idx
        s = slice(idx, idx + n)
        idx += n
        return s

    sl_u1m = alloc(K) if not M1_zero else None
    uk1 = [(k, r) for k in range(n_max + 1) for r in range(n_max + 1 - k)] if not M1_zero else []
    vk1 = [(k, r) for k in range(n_max + 1) for r in range(n_max + 1 - k)] if not M1_zero else []
    sl_u1 = alloc(len(uk1)) if not M1_zero else None
    sl_v1 = alloc(len(vk1)) if not M1_zero else None

    sl_v2m = alloc(K)
    uk2 = [(k, r) for k in range(n_max + 1) for r in range(n_max + 1 - k)]
    vk2 = [(k, r) for k in range(1, n_max + 1) for r in range(n_max + 1 - k)]
    sl_u2 = alloc(len(uk2))
    sl_v2 = alloc(len(vk2))

    if include_cpld:
        sl_k0gh = alloc(K)
        hkgh = [(k, r) for k in range(1, n_max + 1) for r in range(n_max + 1 - k)]
        kkgh = [(k, r) for k in range(1, n_max + 1) for r in range(n_max + 1 - k)]
        sl_hgh = alloc(len(hkgh))
        sl_kgh = alloc(len(kkgh))
        sl_c0hh = alloc(K)
        ckhh = [(k, r) for k in range(2, n_max + 1, 2) for r in range(n_max + 1 - k)]
        sl_chh = alloc(len(ckhh))
    else:
        sl_k0gh = sl_hgh = sl_kgh = sl_c0hh = sl_chh = None
        hkgh = kkgh = ckhh = []

    ny = idx
    eq_rows = []
    eq_rhs = []

    y_row = None
    if not M1_zero:
        y_row = np.zeros(ny)
        y_row[sl_u1m] = lhs_G1
        for d in range(n_max + 1):
            for a in range(d // 2 + 1):
                b = d - a
                row = np.zeros(ny)
                terms = [(a, b)] if a == b else [(a, b), (b, a)]
                for (p1, p2) in terms:
                    if (p1, p2) in uk1:
                        row[sl_u1.start + uk1.index((p1, p2))] += 1.0
                    for j in range(p2 + 1):
                        kk, rr = p1 + j, p2 - j
                        if (kk, rr) in vk1:
                            row[sl_v1.start + vk1.index((kk, rr))] += ((-1) ** p2) * math.comb(p2, j)
                eq_rows.append(row)
                eq_rhs.append(0.0)

    g02_idx = len(eq_rows)
    for d in range(n_max + 1):
        for a in range(d // 2 + 1):
            b = d - a
            row = np.zeros(ny)
            terms = [(a, b)] if a == b else [(a, b), (b, a)]
            for (p1, p2) in terms:
                if (p1, p2) in uk2:
                    row[sl_u2.start + uk2.index((p1, p2))] += 1.0
                for j in range(p2 + 1):
                    kk, rr = p1 + j, p2 - j
                    if (kk, rr) in vk2:
                        row[sl_v2.start + vk2.index((kk, rr))] += ((-1) ** p2) * math.comb(p2, j)
            eq_rows.append(row)
            eq_rhs.append(0.0)

    if include_cpld:
        Bh = [(a, b) for d in range(n_max + 1) for b in range(d // 2 + 1) for a in [d - 2 * b]]
        for (a, b) in Bh:
            row = np.zeros(ny)
            if a == 0 and b == 0:
                row[sl_k0gh] += lhs_c0
            for hi, (k, rr) in enumerate(hkgh):
                j = k - a
                if 0 <= j <= b and 2 * b - j == rr:
                    row[sl_hgh.start + hi] += ((-1) ** b) * math.comb(b, j)
            for ki, (k, rr) in enumerate(kkgh):
                j = k - b
                if 0 <= j <= b and a + b - j == rr:
                    row[sl_kgh.start + ki] += ((-1) ** b) * math.comb(b, j)
            if np.max(np.abs(row)) > 1e-14:
                eq_rows.append(row)
                eq_rhs.append(0.0)

        def pmul(A, B):
            C = {}
            for (i1, j1), v1 in A.items():
                for (i2, j2), v2 in B.items():
                    C[(i1 + i2, j1 + j2)] = C.get((i1 + i2, j1 + j2), 0.0) + v1 * v2
            return C

        def ppow(A, n):
            R = {(0, 0): 1.0}
            for _ in range(n):
                R = pmul(R, A)
            return R

        e2 = {(2, 0): 2.0, (1, 1): 2.0, (0, 2): 2.0}
        e3 = {(2, 1): -1.0, (1, 2): -1.0}
        for q in range(n_max // 3 + 1):
            for p in range((n_max - 3 * q) // 2 + 1):
                P = pmul(ppow(e2, p), ppow(e3, q))
                row = np.zeros(ny)
                if p == 0 and q == 0:
                    row[sl_c0hh] += lhs_c0
                for (kk, rr) in ckhh:
                    m = kk // 2
                    val_kr = 0.0
                    for (ii, jj), cv in P.items():
                        if ii + jj - 2 * m != rr:
                            continue
                        p_s = m - ii
                        if p_s >= 0:
                            val_kr += cv * (((-1) ** p_s) * math.comb(m + p_s - 1, p_s) if m > 0 else (1.0 if p_s == 0 else 0.0))
                        alpha = ii - m - 1
                        if m - 1 >= 0:
                            cb = 1.0
                            for qi in range(m - 1):
                                cb *= (alpha - qi) / (qi + 1)
                            val_kr += cv * ((-1) ** (m - 1)) * cb * ((-1) ** (ii - m - 1))
                    if abs(val_kr) > 1e-14:
                        row[sl_chh.start + ckhh.index((kk, rr))] += val_kr
                if np.max(np.abs(row)) > 1e-14:
                    eq_rows.append(row)
                    eq_rhs.append(0.0)

    # Restrict the numerical ansatz to cancel the forward subtraction in D.
    for r in range(1, n_max + 1):
        ev = np.zeros(ny)
        ev[sl_u2.start + uk2.index((0, r))] = 1.0
        eq_rows.append(ev)
        eq_rhs.append(0.0)
    ev0 = np.zeros(ny)
    ev0[sl_u2.start + uk2.index((0, 0))] = 1.0
    ev0[sl_v2m] = -one_k
    eq_rows.append(ev0)
    eq_rhs.append(0.0)

    G_row = np.zeros(ny)
    G_row[sl_v2m] += lhs_G1
    if include_cpld:
        G_row[sl_k0gh] += lhs_G1
        G_row[sl_c0hh] += lhs_G_hh

    if mode == "min_g02":
        if not M1_zero:
            eq_rows.append(y_row)
            eq_rhs.append(0.0)
        eq_rhs[g02_idx] = 1.0
        c_obj = G_row.copy()
    elif mode == "bound_G_over_Y":
        assert not M1_zero
        eq_rows.append(G_row)
        eq_rhs.append(-1.0)
        c_obj = y_row.copy()
    elif mode == "feas_G8":
        if not M1_zero:
            eq_rows.append(y_row)
            eq_rhs.append(0.0)
        eq_rows.append(G_row)
        eq_rhs.append(-1.0)
        c_obj = np.zeros(ny)
    else:
        raise ValueError(mode)

    Aeq = np.array(eq_rows)
    beq = np.array(eq_rhs)

    def eval_pt(m2, J):
        uv = -(ps ** 2)
        pj = grid_PJ(m2, J, D, len(ps))
        fs, ft, fst = build_fwd(m2, J, n_max, n_max, D)
        par = 1.0 if (J % 2 == 0) else -1.0
        if M1_zero:
            Rs = (0, 1) if J % 2 == 0 else (4,)
        else:
            Rs = range(4) if J % 2 == 0 else range(4, 6)
        wR = {}
        for R in Rs:
            w = np.zeros(ny)
            if M1_zero:
                m2st, m2su, m2tu = reduced[R]
            else:
                m1st, m1su, m1tu = invN["m1_st"][R], invN["m1_su"][R], invN["m1_tu"][R]
                w[sl_u1m] = wt_mat @ ((m1su - par * m1tu) * m2 * pj)
                for ii, (k, rr) in enumerate(uk1):
                    w[sl_u1.start + ii] = m1su * fs[k, rr] + par * m1tu * ft[k, rr]
                for ii, (k, rr) in enumerate(vk1):
                    w[sl_v1.start + ii] = m1st * fst[k, rr]
                m2st, m2su, m2tu = invN["m2_st"][R], invN["m2_su"][R], invN["m2_tu"][R]
            w[sl_v2m] = wt_mat @ (m2st * ((2 * m2 + uv) / (m2 + uv)) * pj - m2su * m2 / (m2 + uv) - par * m2tu * m2 / (m2 - uv))
            for ii, (k, rr) in enumerate(uk2):
                w[sl_u2.start + ii] = m2su * fs[k, rr] + par * m2tu * ft[k, rr]
            for ii, (k, rr) in enumerate(vk2):
                w[sl_v2.start + ii] = m2st * fst[k, rr]
            wR[R] = w
        if not include_cpld:
            return list(wR.values()), None
        sc_out = [w for R, w in wR.items() if R != 0]
        if J % 2 == 0:
            fac12 = 0.5 / math.sqrt(nV * n_H)
            w12 = np.zeros(ny)
            w12[sl_k0gh] = fac12 * (wt_mat @ (-uv / (m2 - uv)))
            for ii, (k, rr) in enumerate(hkgh):
                w12[sl_hgh.start + ii] = fac12 * fs[k, rr]
            whh = np.zeros(ny)
            whh[sl_c0hh] = wt_mat @ (((2 * m2 + uv) / (m2 + uv)) * pj - 2.0 * (uv * uv) / (m2 * m2 - uv * uv))
            for ii, (k, rr) in enumerate(ckhh):
                whh[sl_chh.start + ii] = hh_moment(m2, k, rr, fs[0])
            wgh = np.zeros(ny)
            wgh[sl_k0gh] = wt_mat @ (((2 * m2 + uv) * pj + uv) / (m2 + uv))
            for ii, (k, rr) in enumerate(hkgh):
                wgh[sl_hgh.start + ii] = ft[k, rr]
            for ii, (k, rr) in enumerate(kkgh):
                wgh[sl_kgh.start + ii] = fst[k, rr]
            sc_out.append(wgh)
            return sc_out, (wR[0], w12, whh)
        else:
            wgh = np.zeros(ny)
            wgh[sl_k0gh] = wt_mat @ (((2 * m2 + uv) * pj - uv) / (m2 + uv))
            for ii, (k, rr) in enumerate(hkgh):
                wgh[sl_hgh.start + ii] = -ft[k, rr]
            for ii, (k, rr) in enumerate(kkgh):
                wgh[sl_kgh.start + ii] = fst[k, rr]
            sc_out.append(wgh)
            return sc_out, None

    def eval_bessel(b, parity):
        g = bessel_g(b * ps, D)
        gk = wt_mat @ g
        par = 1.0 if parity == 0 else -1.0
        nu = (D - 2) / 2.0
        pjr = np.zeros(n_max + 1)
        val = 1.0
        pjr[0] = 1.0
        for r in range(1, n_max + 1):
            val *= (b * b / 4.0) / ((nu + r - 1) * r)
            pjr[r] = val
        out = []
        if M1_zero:
            w = np.zeros(ny)
            w[sl_v2m] = gk
            out.append(w)
        else:
            Rs = range(4) if parity == 0 else range(4, 6)
            for R in Rs:
                w = np.zeros(ny)
                m1st, m1su, m1tu = invN["m1_st"][R], invN["m1_su"][R], invN["m1_tu"][R]
                wm2 = np.zeros(ny)
                wm2[sl_u1m] = (m1su - par * m1tu) * gk
                out.append(wm2)
                for r in range(n_max + 1):
                    w[sl_u1.start + uk1.index((0, r))] = (m1su + par * m1tu) * pjr[r]
                    w[sl_v1.start + vk1.index((0, r))] = 2.0 * m1st * pjr[r]
                w[sl_v2m] = 2.0 * invN["m2_st"][R] * gk
                out.append(w)
        if include_cpld:
            if parity == 0:
                whh = np.zeros(ny)
                whh[sl_c0hh] = 2.0 * gk
                out.append(whh)
            wgh = np.zeros(ny)
            wgh[sl_k0gh] = 2.0 * gk
            out.append(wgh)
        return out

    def mono_fn(y):
        cs = [(T.T @ y[sl_v2m])[0] >= 0]
        if not M1_zero:
            # Theorem 1 is imposed here, not inferred from the solver status.
            cs.append(y[sl_u1m] == 0)
        if include_cpld:
            cs.append((T.T @ y[sl_k0gh])[0] >= 0)
            cs.append((T.T @ y[sl_c0hh])[0] >= 0)
        return cs

    res = solve_cutting_plane(ny, Aeq, beq, c_obj, eval_pt, eval_bessel,
                              mono_cons_fn=mono_fn, D=D, max_iter=20)
    # If a g0 scan produced no candidate and no definite infeasibility
    # report, repeat in affine coordinates. Keep both solver statuses.
    retry = None
    if mode == "min_g02" and res["y"] is None and res["status"] != "infeasible":
        retry = {"status": res["status"], "it": res["it"]}
        res = solve_cutting_plane(ny, Aeq, beq, c_obj, eval_pt, eval_bessel,
                                  mono_cons_fn=mono_fn, eliminate_equalities=True,
                                  D=D, max_iter=20)
    val = (float(res["val"]) if mode == "bound_G_over_Y" else (-float(res["val"]) if mode == "min_g02" else 1.0)) if res["val"] is not None else None
    tag = f"N={N} k={k_max} n={n_max} cpld={include_cpld} M1=0:{M1_zero} [{mode}]"
    if val is not None:
        print(f"  [{tag}] {res['status']} val={val:+.4f} it={res['it']} OOS={res['oos_min']:.2e}")
    else:
        print(f"  [{tag}] {res['status']} it={res['it']}")
    return {
        "meta": {"system": "coupled" if include_cpld else "gggg", "N": N, "D": D, "k_max": k_max, "n_max": n_max,
                 "M1_zero": M1_zero, "mode": mode, "n_H": n_H, "status": res["status"],
                 "C_pole_weight": 1 if include_cpld else None,
                 "affine_equalities": retry is not None, "before_retry": retry,
                 "bound": val, "it": res["it"], "oos_min": res["oos_min"], "eq_res": res.get("eq_res")},
        "cert": {"y": res["y"], "T": T, "lhs_G1": lhs_G1, "lhs_c0": lhs_c0, "one_k": one_k,
                 "uk1": np.array(uk1, dtype=int) if uk1 else np.zeros((0, 2), dtype=int),
                 "vk1": np.array(vk1, dtype=int) if vk1 else np.zeros((0, 2), dtype=int),
                 "uk2": np.array(uk2, dtype=int), "vk2": np.array(vk2, dtype=int),
                 "hkgh": np.array(hkgh, dtype=int) if hkgh else np.zeros((0, 2), dtype=int),
                 "kkgh": np.array(kkgh, dtype=int) if kkgh else np.zeros((0, 2), dtype=int),
                 "ckhh": np.array(ckhh, dtype=int) if ckhh else np.zeros((0, 2), dtype=int)},
    }


def main():
    results = {"hhhh": [], "f_stu": [], "gggg_M1zero": [], "coupled_M1zero": [], "coupled_M1free": [], "infeas_checks": []}
    certs = {}

    print("=== 1. Pure hhhh benchmark (compare 2606.09980 Eq. (37): -7.08) ===")
    for km, nm in [(3, 4), (4, 5), (5, 7), (6, 7), (7, 8)]:
        r = run_hhhh_benchmark(km, nm)
        results["hhhh"].append(r["meta"])
        if r["cert"]["y"] is not None:
            for key, arr in r["cert"].items():
                certs[f"hhhh_k{km}_n{nm}__{key}"] = arr

    print("\n=== 2. Common-function ansatz f(s;t,u) = f(s;u,t) (lower objective on c0/H) ===")
    for km, nm in [(4, 3), (5, 4), (6, 4), (6, 5), (7, 5), (8, 5), (8, 6)]:
        r = run_f_stu(km, nm)
        results["f_stu"].append(r["meta"])
        if r["cert"]["y"] is not None and (km, nm) in [(7, 5), (8, 6)]:
            for key, arr in r["cert"].items():
                certs[f"fstu_k{km}_n{nm}__{key}"] = arr

    print("\n=== 3. Pure gggg (M1=0, 3-channel reduction) N=4 and N=32 ===")
    for Nv in [4, 32]:
        for km, nm in [(3, 2), (4, 3), (5, 4), (6, 4), (6, 5)]:
            r = run_coupled(Nv, km, nm, include_cpld=False, M1_zero=True, mode="min_g02")
            results["gggg_M1zero"].append(r["meta"])
            if r["cert"]["y"] is not None and (km, nm) == (6, 5):
                for key, arr in r["cert"].items():
                    certs[f"gggg_N{Nv}_M1z_k{km}_n{nm}__{key}"] = arr

    print("\n=== 4a. Coupled gggg + gghh(ij) + hhhh (M1=0, 2x2 singlet, N=32) ===")
    for km, nm in [(4, 3), (5, 4), (6, 4), (6, 5)]:
        r = run_coupled(32, km, nm, include_cpld=True, M1_zero=True, mode="min_g02")
        results["coupled_M1zero"].append(r["meta"])
        if r["cert"]["y"] is not None and (km, nm) in [(6, 4), (6, 5)]:
            for key, arr in r["cert"].items():
                certs[f"cpld_N32_M1z_k{km}_n{nm}__{key}"] = arr

    print("\n=== 4b. Coupled gggg + gghh(ij) + hhhh (M1 free, Y coefficient eliminated, N=32) ===")
    for cpld in [False, True]:
        for km, nm in [(6, 4)]:
            r = run_coupled(32, km, nm, include_cpld=cpld, M1_zero=False, mode="min_g02")
            results["coupled_M1free"].append(r["meta"])
            if r["cert"]["y"] is not None:
                tag = "cpld" if cpld else "gggg"
                for key, arr in r["cert"].items():
                    certs[f"{tag}_N32_M1free_k{km}_n{nm}__{key}"] = arr

    print("\n=== 5. Direct upper-bound / feas_G8 checks (reduced system, with Theorem 1 imposed when M1 is free) ===")
    for cpld in [False, True]:
        for m1z, mode in [(False, "bound_G_over_Y"), (True, "feas_G8")]:
            for km, nm in [(3, 2), (4, 3), (5, 4), (6, 4)]:
                r = run_coupled(32, km, nm, include_cpld=cpld, M1_zero=m1z, mode=mode)
                results["infeas_checks"].append(r["meta"])

    with open(HERE / "bootstrap_results.json", "w") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(HERE / "dual_certs.npz", **certs)
    print("\nWrote bootstrap_results.json and dual_certs.npz")


if __name__ == "__main__":
    main()
