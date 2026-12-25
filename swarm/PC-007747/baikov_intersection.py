#!/usr/bin/env python3
"""
baikov_intersection.py
Exact symbolic and rational-arithmetic engine for univariate and recursive
multivariate twisted intersection numbers (Mastrolia-Mizera 1810.03818;
Frellesvig-Gasparotto-Laporta-Mandal-Mastrolia-Mizera 1901.11510, 1907.02000,
2008.04823), plus exact critical-point localization cross-checks (Mizera
1711.00469) for dlog forms.

Conventions:
  - Twist function u(z) = prod_I B_I(z)^{gamma_I}, with omega = d log u = sum_i omega_i dz_i.
  - Left forms  phi_L in H^r(X, nabla_{+omega}),  nabla_{+omega} = d + omega wedge.
  - Right forms phi_R in H^r(X, nabla_{-omega}),  nabla_{-omega} = d - omega wedge.
  - Pairing <phi_L | phi_R>_omega is exact in all parameters (kinematics, eps).
  - Satisfies:
      (1) Left IBP:  <nabla_{+omega} xi | phi_R>_omega = 0
      (2) Right IBP: <phi_L | nabla_{-omega} eta>_omega = 0
      (3) Symmetry:  <phi_R | phi_L>_{-omega} = (-1)^r <phi_L | phi_R>_omega
      (4) Critical-point localization for dlog forms (d = 0 on boundary):
          <phi_L | phi_R>_omega = sum_{z* : omega(z*)=0} (phi_L_hat * phi_R_hat / det(Hess(log u)))|_{z*}
"""
import sympy as sp


def _series_poly(expr, z, p, order):
    """
    Return list of coefficients [c_{min_pow}, ..., c_{max_pow}] and min_pow
    for Laurent expansion of rational function expr in variable z around z = p
    (if p == sp.oo, expand in w = 1/z around w = 0, INCLUDING the 1-form Jacobian -dw/w^2
    ONLY when caller transforms the 1-form).
    Here this expands a scalar rational function f(z) around z = p (finite).
    """
    if p is sp.oo:
        w = sp.Dummy("w_inf")
        f_w = sp.cancel(expr.subs(z, 1 / w))
        return _series_poly(f_w, w, 0, order)
    f_t = sp.cancel(expr.subs(z, p + z))
    num, den = sp.fraction(f_t)
    num_p = sp.Poly(sp.expand(num), z)
    den_p = sp.Poly(sp.expand(den), z)
    # Factor out lowest power of z from num and den
    num_terms = num_p.all_coeffs()[::-1]  # ascending powers
    den_terms = den_p.all_coeffs()[::-1]
    n0 = next((i for i, c in enumerate(num_terms) if c != 0), None)
    if n0 is None:
        return {}, 0
    d0 = next(i for i, c in enumerate(den_terms) if c != 0)
    min_pow = n0 - d0
    num_s = [sp.simplify(c) for c in num_terms[n0:]]
    den_s = [sp.simplify(c) for c in den_terms[d0:]]
    # Compute power series num_s / den_s up to index `order` (relative to min_pow)
    d_lead = den_s[0]
    q = []
    for k in range(order + 1):
        rhs = num_s[k] if k < len(num_s) else sp.Integer(0)
        for j in range(1, min(k + 1, len(den_s))):
            rhs = rhs - den_s[j] * q[k - j]
        q.append(sp.cancel(rhs / d_lead))
    return {min_pow + k: q[k] for k in range(len(q)) if q[k] != 0}, min_pow


def _find_poles_1d(exprs, z):
    """Find all distinct finite poles (as algebraic/SymPy expressions) of a list of rational functions in z."""
    den_prod = sp.Integer(1)
    for e in exprs:
        if e == 0:
            continue
        _, d = sp.fraction(sp.cancel(e))
        den_prod = sp.lcm(den_prod, d) if den_prod != 1 else d
    if den_prod == 1 or z not in den_prod.free_symbols:
        return []
    poly = sp.Poly(sp.expand(den_prod), z)
    # Factor over QQ (or extension if coefficients contain radicals/symbols)
    _, factors = sp.factor_list(poly)
    poles = []
    for fac, _ in factors:
        if fac.degree() == 1:
            a, b = fac.all_coeffs()
            r = sp.cancel(-b / a)
            if r not in poles:
                poles.append(r)
        else:
            # Handle quadratic (or higher) irreducible factor cleanly via sp.roots
            # Use RootOf / symbolic roots if rational/quadratic
            roots = sp.roots(fac.as_expr(), z)
            if sum(roots.values()) == fac.degree():
                for r in roots:
                    r_s = sp.simplify(r)
                    if r_s not in poles:
                        poles.append(r_s)
            else:
                # Fallback: symbolic CRootOf (rare for Baikov polynomials)
                for k in range(fac.degree()):
                    poles.append(sp.CRootOf(fac, k))
    return poles


def _laurent_dict(expr, z, p, max_pow, is_one_form=False):
    """
    Compute Laurent series dictionary {power: coeff} for scalar f(z) (or 1-form f(z) dz)
    around finite z = p or z = oo (w = 1/z, dz = -dw/w^2) up to and including power max_pow.
    Returns (dict, min_pow). If identically zero, returns ({}, None).
    """
    if p is sp.oo:
        w = sp.Dummy("w_inf")
        f = expr.subs(z, 1 / w) * (-1 / w**2) if is_one_form else expr.subs(z, 1 / w)
        return _laurent_dict(sp.cancel(f), w, 0, max_pow, is_one_form=False)
    t = sp.Dummy("t_loc")
    f = sp.cancel(expr.subs(z, p + t))
    if f == 0:
        return {}, None
    num, den = sp.fraction(f)
    # Use Poly in t; avoid heavy sp.simplify on rational coeff expressions
    num_p = sp.Poly(sp.expand(num), t)
    den_p = sp.Poly(sp.expand(den), t)
    num_asc = num_p.all_coeffs()[::-1]
    den_asc = den_p.all_coeffs()[::-1]
    n0 = next((i for i, c in enumerate(num_asc) if sp.cancel(c) != 0), None)
    if n0 is None:
        return {}, None
    d0 = next(i for i, c in enumerate(den_asc) if sp.cancel(c) != 0)
    min_pow = n0 - d0
    if max_pow < min_pow:
        return {}, min_pow
    n_terms = max_pow - min_pow + 1
    d_lead = den_asc[d0]
    q = []
    out = {}
    for k in range(n_terms):
        rhs = num_asc[n0 + k] if (n0 + k) < len(num_asc) else sp.Integer(0)
        for j in range(1, min(k + 1, len(den_asc) - d0)):
            c_den = den_asc[d0 + j]
            if c_den != 0 and q[k - j] != 0:
                rhs = rhs - c_den * q[k - j]
        val = sp.cancel(rhs / d_lead)
        q.append(val)
        if val != 0:
            out[min_pow + k] = val
    return out, min_pow


def _matrix_laurent_dict(mat, z, p, max_pow, is_one_form=False):
    """Laurent series of a SymPy Matrix as dict {power: Matrix} up to max_pow."""
    rows, cols = mat.shape
    dicts = {}
    min_pow = None
    for i in range(rows):
        for j in range(cols):
            if mat[i, j] == 0:
                continue
            d, mp = _laurent_dict(mat[i, j], z, p, max_pow, is_one_form=is_one_form)
            if mp is not None:
                min_pow = mp if min_pow is None else min(min_pow, mp)
                dicts[(i, j)] = d
    if min_pow is None:
        return {}, None
    out = {}
    for k in range(min_pow, max_pow + 1):
        M = sp.zeros(rows, cols)
        nz = False
        for (i, j), d in dicts.items():
            if k in d:
                M[i, j] = d[k]
                nz = True
        if nz:
            out[k] = M
    return out, min_pow


def _local_solve_ode_mat(Omega_mat, phiL_mat, C_mat, phiR_mat, z, p):
    """
    Compute Res_{z=p} (psi_p(z)^T * C_mat(z) * phiR_mat(z)) where psi_p solves
        (d/dz + Omega_mat^T) psi_p = phiL_mat
    Here:
      - Omega_mat: n x n connection matrix (dz coefficient), row c -> col a in nabla e_c = sum_a Omega_{ca} e_a
      - phiL_mat:  n x mL (each column is a left vector)
      - phiR_mat:  n x mR (each column is a right vector)
      - C_mat:     n x n inner intersection matrix
    Returns mL x mR Matrix of residue contributions at p.
    Assumes Omega_mat has at most simple poles at p (true for Fuchsian/canonical/dlog systems;
    handles higher-order poles automatically too? Raises cleanly if order < -1!).
    """
    n, mL = phiL_mat.shape
    _, mR = phiR_mat.shape
    if n == 0 or mL == 0 or mR == 0:
        return sp.zeros(mL, mR)

    # First find min powers of phiL, phiR, C, Omega (transforming 1-forms at oo!)
    # Use a quick initial expansion at max_pow = 2 to determine leading powers
    def min_power_of(M, is_1f):
        if p is sp.oo:
            w = sp.Dummy("w_inf")
            M_t = M.subs(z, 1 / w) * (-1 / w**2) if is_1f else M.subs(z, 1 / w)
            var = w
            pt = 0
        else:
            M_t = M
            var = z
            pt = p
        mp_all = None
        t = sp.Dummy("t_loc")
        for i in range(M_t.rows):
            for j in range(M_t.cols):
                val = M_t[i, j]
                if val == 0:
                    continue
                val = sp.cancel(val.subs(var, pt + t))
                if val == 0:
                    continue
                num, den = sp.fraction(val)
                na = sp.Poly(sp.expand(num), t).all_coeffs()[::-1]
                da = sp.Poly(sp.expand(den), t).all_coeffs()[::-1]
                n0 = next((k for k, c in enumerate(na) if sp.cancel(c) != 0), None)
                if n0 is None:
                    continue
                d0 = next(k for k, c in enumerate(da) if sp.cancel(c) != 0)
                mp = n0 - d0
                mp_all = mp if mp_all is None else min(mp_all, mp)
        return mp_all

    # Compute G = C_mat * phiR_mat (n x mR 1-form)
    G_mat = C_mat * phiR_mat
    mp_O = min_power_of(Omega_mat, True)
    mp_L = min_power_of(phiL_mat, True)
    mp_G = min_power_of(G_mat, True)
    if mp_L is None or mp_G is None:
        return sp.zeros(mL, mR)
    if mp_O is None:
        mp_O = 0
    if mp_O < -1:
        raise NotImplementedError(f"Non-Fuchsian pole of order {-mp_O} in Omega at p={p}")

    # psi solves psi' + Omega^T psi = phiL (in local coordinate t with dt!).
    # Wait: if Omega has simple pole Omega_{-1}/t + ..., then psi starts at k_min = mp_L + 1
    # (since psi' has power k_min - 1 and Omega_{-1}/t * psi has power k_min - 1!).
    # We need psi up to k_max = -1 - mp_G so that psi * G reaches t^{-1}!
    k_min = mp_L + 1
    k_max = -1 - mp_G
    if k_max < k_min:
        return sp.zeros(mL, mR)

    O_dict, _ = _matrix_laurent_dict(Omega_mat, z, p, max(0, k_max - k_min - 1), is_one_form=True)
    L_dict, _ = _matrix_laurent_dict(phiL_mat, z, p, k_max - 1, is_one_form=True)
    G_dict, _ = _matrix_laurent_dict(G_mat, z, p, -1 - k_min, is_one_form=True)

    O_m1 = O_dict.get(-1, sp.zeros(n, n)).T
    I_n = sp.eye(n)
    psi = {}
    for k in range(k_min, k_max + 1):
        rhs = L_dict.get(k - 1, sp.zeros(n, mL))
        for j in range(k_min, k):
            m = k - 1 - j  # >= 0
            if m in O_dict:
                rhs = rhs - O_dict[m].T * psi[j]
        # Solve (k*I + O_m1) * psi[k] = rhs
        A = k * I_n + O_m1
        if n == 1:
            det_a = sp.cancel(A[0, 0])
            if det_a == 0:
                raise ValueError(f"Resonant eigenvalue at p={p}, k={k} (regulate eps/exponent!)")
            psi[k] = rhs / det_a
        else:
            sol = A.LUsolve(rhs)
            psi[k] = sol.applyfunc(sp.cancel)

    # Residue = sum_{k=k_min}^{k_max} psi[k]^T * G[-1-k]
    res = sp.zeros(mL, mR)
    for k in range(k_min, k_max + 1):
        if (-1 - k) in G_dict:
            res = res + psi[k].T * G_dict[-1 - k]
    return res.applyfunc(sp.cancel)


def intersection_matrix_1d(omega_hat, phiL_list, phiR_list, z, extra_poles=None):
    """Exact mL x mR matrix of univariate intersection numbers <phiL_i | phiR_j>_omega."""
    mL, mR = len(phiL_list), len(phiR_list)
    poles = _find_poles_1d([omega_hat] + list(phiL_list) + list(phiR_list), z)
    if extra_poles:
        for ep in extra_poles:
            if ep not in poles:
                poles.append(ep)
    poles.append(sp.oo)

    Om = sp.Matrix([[sp.cancel(omega_hat)]])
    PL = sp.Matrix([list(phiL_list)])  # 1 x mL
    PR = sp.Matrix([list(phiR_list)])  # 1 x mR
    C1 = sp.Matrix([[sp.Integer(1)]])
    total = sp.zeros(mL, mR)
    for p in poles:
        total = total + _local_solve_ode_mat(Om, PL, C1, PR, z, p)
    return total.applyfunc(sp.cancel)


def intersection_matrix_multivar(omega_hats, z_vars, bases_L, bases_R, phiL_list, phiR_list,
                                 factor_poles_fn=None):
    """
    Exact recursive multivariate intersection matrix <phiL_i | phiR_j>_omega.
    Variables are ordered inner -> outer: z_vars = [z_1, ..., z_r].
    - bases_L: list of length r-1; bases_L[k] is a basis of H^{k+1}(fiber_k, nabla_{+omega}).
    - bases_R: list of length r-1; bases_R[k] is a basis of H^{k+1}(fiber_k, nabla_{-omega}).
    - phiL_list, phiR_list: lists of rational functions (coefficients of dz_1 ^ ... ^ dz_r).
    Uses exact fibration recursion (Frellesvig et al. 1907.02000).
    """
    r = len(z_vars)
    if r == 1:
        return intersection_matrix_1d(omega_hats[0], phiL_list, phiR_list, z_vars[0])

    # Inner (r-1) variables
    z_in = z_vars[:-1]
    z_out = z_vars[-1]
    w_in = omega_hats[:-1]
    w_out = omega_hats[-1]
    e_basis = bases_L[-1]  # basis of H^{r-1}(F, nabla_{+w_in}), len n
    h_basis = bases_R[-1]  # basis of H^{r-1}(F, nabla_{-w_in}), len n
    n = len(e_basis)
    assert len(h_basis) == n

    sub_bL = bases_L[:-1]
    sub_bR = bases_R[:-1]

    # Inner intersection matrix C_{ab}(z_out) = <e_a | h_b>_{w_in}
    C_in = intersection_matrix_multivar(w_in, z_in, sub_bL, sub_bR, e_basis, h_basis)
    C_inv = C_in.inv().applyfunc(sp.cancel)

    # Connection matrix Omega_{ca}(z_out): nabla_{z_out, +w} e_c = sum_a Omega_{ca} e_a
    # Compute <nabla_{z_out, +w} e_c | h_b>_{w_in}
    nab_e = [sp.cancel(sp.diff(ec, z_out) + w_out * ec) for ec in e_basis]
    M_nab = intersection_matrix_multivar(w_in, z_in, sub_bL, sub_bR, nab_e, h_basis)
    Omega = (M_nab * C_inv).applyfunc(sp.cancel)

    # Project phiL onto e_basis: phiL_mat (n x mL), col i = C_inv^T * <phiL_i | h_basis>
    P_L_raw = intersection_matrix_multivar(w_in, z_in, sub_bL, sub_bR, phiL_list, h_basis)  # mL x n
    phiL_mat = (C_inv.T * P_L_raw.T).applyfunc(sp.cancel)  # n x mL

    # Project phiR onto h_basis: phiR_mat (n x mR), col j = C_inv * <e_basis | phiR_j>
    P_R_raw = intersection_matrix_multivar(w_in, z_in, sub_bL, sub_bR, e_basis, phiR_list)  # n x mR
    phiR_mat = (C_inv * P_R_raw).applyfunc(sp.cancel)  # n x mR

    # Collect all poles in z_out
    exprs = []
    for M in (Omega, C_in, phiL_mat, phiR_mat):
        for v in M:
            if v != 0:
                exprs.append(v)
    if factor_poles_fn is not None:
        poles = factor_poles_fn(exprs, z_out)
    else:
        poles = _find_poles_1d(exprs, z_out)
    poles.append(sp.oo)

    total = sp.zeros(len(phiL_list), len(phiR_list))
    for p in poles:
        total = total + _local_solve_ode_mat(Omega, phiL_mat, C_in, phiR_mat, z_out, p)
    return total.applyfunc(sp.cancel)


def critical_point_localization(log_u_grad, z_vars, phiL_list, phiR_list, crit_pts):
    """
    Exact Mizera (1711.00469) critical-point localization formula for dlog forms
    (and asymptotic eps->inf check for general forms):
        <phiL | phiR>_omega = (-1)^r * sum_{z* in crit_pts} (phiL * phiR / det(Hess(log u)))|_{z*}
    Note: check global sign (-1)^r on 1D Beta function:
      log u = a log z + b log(1-z), Hess = -a/z^2 - b/(1-z)^2 < 0,
      (-1)^1 * phiL*phiR/Hess = (a+b)/(ab) > 0! EXACT!
    """
    r = len(z_vars)
    H = sp.Matrix([[sp.diff(g, zv) for zv in z_vars] for g in log_u_grad])
    mL, mR = len(phiL_list), len(phiR_list)
    res = sp.zeros(mL, mR)
    for pt in crit_pts:
        subs_map = dict(zip(z_vars, pt))
        H_pt = H.subs(subs_map)
        dh = sp.expand(sp.radsimp(H_pt.det()))
        assert dh != 0, f"Degenerate critical point {pt}"
        lv = [f.subs(subs_map) for f in phiL_list]
        rv = [f.subs(subs_map) for f in phiR_list]
        for i in range(mL):
            for j in range(mR):
                res[i, j] += (-1)**r * lv[i] * rv[j] / dh
    return res


def _self_test():
    # Test 1: 1D Beta function u = z^a * (1-z)^b
    z, a, b = sp.symbols("z a b")
    w = a / z - b / (1 - z)
    phi = 1 / (z * (1 - z))
    M = intersection_matrix_1d(w, [phi], [phi], z)
    assert sp.simplify(M[0, 0] - (1 / a + 1 / b)) == 0
    # Symmetry
    M_sym = intersection_matrix_1d(-w, [phi], [phi], z)
    assert sp.simplify(M_sym[0, 0] + M[0, 0]) == 0
    # Left IBP: nabla_{+w}(1) = w
    M_ibp = intersection_matrix_1d(w, [w], [phi], z)
    assert M_ibp[0, 0] == 0
    # Localization check
    crit = [(a / (a + b),)]
    M_loc = critical_point_localization([w], [z], [phi], [phi], crit)
    assert sp.simplify(M_loc[0, 0] - M[0, 0]) == 0

    # Test 2: 2D Appell F1 / Selberg-like twist u = x^a * y^b * (1-x)^c * (1-y)^d * (1-x-y)^e
    # Wait: dim H^2 = 2! Let's check for Appell F1: u = x^a * (1-x)^b * y^c * (1-y)^d * (1-x*y)^e (dim = 3)
    # Simpler: u = x^a * y^b * (1 - x - y)^c (dim H^2 = 1, Dirichlet integral!)
    # Basis: 1 / (x * y * (1 - x - y))
    # Exact localization: crit point x* = a/(a+b+c), y* = b/(a+b+c),
    # <phi|phi> = 1/(ab) + 1/(bc) + 1/(ca) = (a+b+c)/(abc)!
    x, y, c = sp.symbols("x y c")
    wx = a / x - c / (1 - x - y)
    wy = b / y - c / (1 - x - y)
    phi2 = 1 / (x * y * (1 - x - y))
    e1 = [1 / (x * (1 - x - y))]
    M2 = intersection_matrix_multivar([wx, wy], [x, y], [e1], [e1], [phi2], [phi2])
    expected2 = 1 / (a * b) + 1 / (b * c) + 1 / (c * a)
    assert sp.simplify(M2[0, 0] - expected2) == 0
    crit2 = [(a / (a + b + c), b / (a + b + c))]
    M2_loc = critical_point_localization([wx, wy], [x, y], [phi2], [phi2], crit2)
    assert sp.simplify(M2_loc[0, 0] - M2[0, 0]) == 0
    # Check 2D symmetry <phiR | phiL>_{-w} = (-1)^2 <phiL | phiR>_w
    M2_sym = intersection_matrix_multivar([-wx, -wy], [x, y], [e1], [e1], [phi2], [phi2])
    assert sp.simplify(M2_sym[0, 0] - M2[0, 0]) == 0

    # Test 3: 3D Dirichlet u = x^a * y^b * t^c * (1 - x - y - t)^d (dim H^3 = 1)
    # Use fixed rational exponents to test speed + exactness!
    t = sp.Symbol("t")
    av, bv, cv, dv = sp.Rational(1, 3), sp.Rational(2, 5), sp.Rational(3, 7), sp.Rational(5, 11)
    w3x = av / x - dv / (1 - x - y - t)
    w3y = bv / y - dv / (1 - x - y - t)
    w3t = cv / t - dv / (1 - x - y - t)
    phi3 = 1 / (x * y * t * (1 - x - y - t))
    b1 = [1 / (x * (1 - x - y - t))]
    b2 = [1 / (x * y * (1 - x - y - t))]
    M3 = intersection_matrix_multivar([w3x, w3y, w3t], [x, y, t], [b1, b2], [b1, b2], [phi3], [phi3])
    expected3 = (av + bv + cv + dv) / (av * bv * cv * dv)
    assert sp.simplify(M3[0, 0] - expected3) == 0

    print("baikov_intersection.py self-tests PASS (1D Beta, 2D Dirichlet, 3D Dirichlet).")


if __name__ == "__main__":
    _self_test()
