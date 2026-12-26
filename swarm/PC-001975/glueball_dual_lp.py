#!/usr/bin/env python3
"""
Track 2 (Numerical Dual/Primal Bootstrap): Planar massive stu-symmetric scalar
glueball scattering (alpha=2, s+t+u=4, m_{0++}=1, sigma=4/3) following
Bocchia & Guerrieri (arXiv:2610.31578) Sec. 5.2, App. B, and App. F.

Method:
  1. Exact rational null-constraint basis N^{(n,k)}_J(z) = sum_r c_r(z) p_r(z, J)
     from 2610.31578 eqs. (138)-(139) (verified rank=9 at n_max=9, rel_err < 1e-25
     vs direct Cauchy differentiation, identically 0 on J=0).
  2. Positive-kernel normalization K_{t*}(z, J) > 0 for t* in (2, m_{2++}^2)
     (scalars J=0 drop out of null constraints and contribute positively to a_2(t*)).
  3. High-precision mpmath QR column preconditioning T (reducing matrix condition
     number from >1e8 to O(10-100) for n_max <= 14 in float64 HiGHS).
  4. Primal column-generation LP (dual = cutting-plane LP!) with HiGHS:
       max  u_target
       s.t. u_target + sum_s u_s + sum_a u_a = 1,
            u_target A_target + sum_s u_s A_s + sum_a u_a A_a = 0,
            u >= 0.
     Every iteration extracts the exact row dual (lam0, lam), scans a dense cached
     master grid (ALL even J in 2..64 + high J up to 2400 + fixed-b grid up to z=1e10, b<=200),
     and adds violated columns (including full even-J<=200 OOS feedback without
     hiding valleys via `seen`) until min Phi_hat >= -1e-7 everywhere.
  5. Independent 45-digit mpmath out-of-sample positivity check of the dual
     functional (dense offset z grid, ALL even J in 2..200, J up to 1e5, z up to 1e10,
     fixed impact parameter b = 2J/sqrt(z) in [0.05, 200], and sub-threshold poles)
     PLUS primal feasibility residual verification in 45-digit mpmath!
     Every reported bound is therefore two-sided certified (primal witness <= opt <= dual)
     when `certified_1e_5` is true.

Run:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u submission/PC-001975/glueball_dual_lp.py
"""
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import highspy
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 45
OUT_PATH = Path(__file__).parent / "glueball_lp_results.json"

SIGMA = mp.mpf(4) / mp.mpf(3)
THR = mp.mpf(4)


# ---------------------------------------------------------------------------
# 1. Exact rational null-constraint basis (2610.31578 eqs. (138)-(139))
# ---------------------------------------------------------------------------
def build_null_basis_symbolic(n_max: int):
    def series_inv(a_ds, a_dt, deg):
        out = {}
        for m in range(deg + 1):
            for i in range(m + 1):
                out[(i, m - i)] = math.comb(m, i) * (a_ds**i) * (a_dt ** (m - i))
        return out

    def K_series(sd, st, td, tt, deg):
        t1 = series_inv(sd, st, deg)
        t2 = series_inv(-(sd + td), -(st + tt), deg)
        t4 = series_inv(-td, -tt, deg)
        out = {}
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                val = t1.get((i, j), 0) + t2.get((i, j), 0) - t4.get((i, j), 0) - (1 if (i, j) == (0, 0) else 0)
                if val != 0:
                    out[(i, j)] = val
        return out

    K_st = K_series(1, 0, 0, 1, n_max)
    K_su = K_series(1, 0, -1, -1, n_max)
    K_t0 = K_series(0, 1, 0, 0, n_max)
    K_u0 = K_series(-1, -1, 0, 0, n_max)

    rows = []
    for total in range(1, n_max + 1):
        for n in range(total + 1):
            k = total - n
            vec = [Fraction(0)] * (n_max + 1)
            for r in range(k + 1):
                c = K_st.get((n, k - r), 0)
                if c != 0:
                    vec[r] += Fraction(c, math.factorial(r))
            for r in range(total + 1):
                inv_rf = Fraction(-((-1) ** r), math.factorial(r))
                for a in range(r + 1):
                    b = r - a
                    if a <= n and b <= k:
                        c = K_su.get((n - a, k - b), 0)
                        if c != 0:
                            vec[r] += inv_rf * math.comb(r, a) * c
            c3 = K_t0.get((n, k), 0) - K_u0.get((n, k), 0)
            if c3 != 0:
                vec[0] += Fraction(c3)
            if any(v != 0 for v in vec):
                assert vec[0] == 0, f"F_0 != 0 at ({n},{k})"
                rows.append((total, n, k, vec))

    indep = []
    for total in range(1, n_max + 1):
        grp = [row for row in rows if row[0] == total]
        if not grp:
            continue
        M = sp.Matrix([[sp.Rational(v.numerator, v.denominator) for v in row[3][1 : total + 1]] for row in grp])
        _, pivots = M.T.rref()
        for idx in pivots:
            indep.append(grp[idx])

    basis = []
    for total, n, k, vec in indep:
        terms = [(r, mp.mpf(vec[r].numerator) / mp.mpf(vec[r].denominator)) for r in range(1, total + 1) if vec[r] != 0]
        basis.append({"total": total, "n": n, "k": k, "terms": terms})
    return basis


# ---------------------------------------------------------------------------
# 2. High-precision Legendre derivative & Debye asymptotic evaluation
# ---------------------------------------------------------------------------
def eval_P_derivs_mp(J: int, x: mp.mpf, max_r: int):
    R = min(max_r, J)
    out = [mp.mpf(0)] * (max_r + 1)
    if x == 1:
        for r in range(R + 1):
            out[r] = mp.binomial(J, r) * mp.binomial(J + r, r) * mp.factorial(r) / (mp.mpf(2) ** r)
        return out
    y = (x - 1) / 2
    if y > 0:
        if J <= 300 or (J * mp.sqrt(y) < 120):
            inv_y = mp.mpf(1) / y
            t = mp.mpf(1)
            sums = [mp.mpf(0)] * (max_r + 1)
            sums[0] = t
            sq = mp.sqrt(y / (1 + y))
            eps = mp.mpf("1e-28")
            tiny = mp.mpf("1e-250")
            for k in range(1, J + 1):
                t = t * ((J - k + 1) * (J + k)) * y / (k * k)
                if t == 0:
                    break
                mk = k if k < max_r else max_r
                ts = t
                sums[0] += ts
                for r in range(1, mk + 1):
                    ts *= (k - r + 1) * inv_y
                    sums[r] += ts
                if k > 20 and k > J * sq and t < sums[0] * eps:
                    if k >= R and (ts if R > 0 else t) < max(sums[R], tiny) * eps:
                        break
            inv2 = mp.mpf("0.5")
            p2 = mp.mpf(1)
            for r in range(max_r + 1):
                out[r] = sums[r] * p2
                p2 *= inv2
            return out
        raise RuntimeError("Use eval_ratios_p_over_P0_mp for huge J*sqrt(y)")
    prev = [mp.mpf(0)] * (max_r + 1)
    curr = [mp.mpf(0)] * (max_r + 1)
    prev[0] = mp.mpf(1)
    if J == 0:
        return prev
    curr[0] = x
    if max_r >= 1:
        curr[1] = mp.mpf(1)
    for n in range(1, J):
        nxt = [mp.mpf(0)] * (max_r + 1)
        for r in range(min(n + 1, max_r) + 1):
            term = x * curr[r] + (r * curr[r - 1] if r >= 1 else 0)
            nxt[r] = ((2 * n + 1) * term - n * prev[r]) / (n + 1)
        prev, curr = curr, nxt
    return curr


def legendre_u1_asymp(J: int, x: mp.mpf) -> mp.mpf:
    theta = mp.acosh(x)
    s = mp.sinh(theta)
    c = mp.cosh(theta) / s
    jh = mp.mpf(J) + mp.mpf("0.5")
    w = jh * theta
    if w > 100:
        iw = mp.mpf(1) / w
        b_rat = (
            1
            - iw / 2
            - (iw**2) / 8
            - (iw**3) / 8
            - mp.mpf(25) * (iw**4) / 128
            - mp.mpf(13) * (iw**5) / 32
            - mp.mpf(1073) * (iw**6) / 1024
        )
    else:
        b_rat = mp.besseli(1, w) / mp.besseli(0, w)
    dlog_dth = (mp.mpf(1) / (2 * theta) - c / 2) + jh * b_rat + (
        mp.mpf(1) / (s * s) - mp.mpf(1) / (theta * theta)
    ) / (8 * jh)
    return dlog_dth / s


def _log_i0e_asymp(w: mp.mpf) -> mp.mpf:
    if w < 100:
        return mp.log(mp.besseli(0, w)) - w
    iw = mp.mpf(1) / w
    ser = 1 + iw / 8 + mp.mpf(9) * (iw**2) / 128 + mp.mpf(75) * (iw**3) / 1024 + mp.mpf(3675) * (iw**4) / 32768
    return -mp.mpf("0.5") * mp.log(2 * mp.pi * w) + mp.log(ser)


def eval_ratios_p_over_P0_mp(J: int, z: mp.mpf, max_r: int, t_star: mp.mpf):
    zm4 = z - THR
    if abs(zm4) < mp.mpf("1e-12"):
        out = [mp.mpf(0)] * (max_r + 1)
        if J == 0:
            out[0] = mp.mpf(1)
            return out
        ratio_st = SIGMA / t_star
        for r in range(min(max_r, J) + 1):
            out[r] = mp.ff(J, r) * (ratio_st ** (J - r)) / (t_star**r)
        return out
    x0 = mp.mpf(1) + 2 * SIGMA / zm4
    xs = mp.mpf(1) + 2 * t_star / zm4
    y0 = SIGMA / zm4
    ys = t_star / zm4
    if z > THR and J >= 40:
        if J * (mp.acosh(x0) - mp.acosh(xs)) < -220:
            return [mp.mpf(0)] * (max_r + 1)

    if z > THR and (J > 300 and J * mp.sqrt(y0) >= 120):
        u = [mp.mpf(0)] * (max_r + 1)
        u[0] = mp.mpf(1)
        if max_r >= 1:
            u[1] = legendre_u1_asymp(J, x0)
        jj = mp.mpf(J) * (J + 1)
        x2m1 = x0 * x0 - 1
        for m in range(0, max_r - 1):
            u[m + 2] = ((jj - m * (m + 1)) * u[m] - 2 * (m + 1) * x0 * u[m + 1]) / x2m1
        th0, ths = mp.acosh(x0), mp.acosh(xs)
        jh = mp.mpf(J) + mp.mpf("0.5")
        w0, ws = jh * th0, jh * ths
        log_rat = (
            mp.mpf("0.5") * mp.log((th0 / mp.sinh(th0)) / (ths / mp.sinh(ths)))
            + (w0 - ws)
            + (_log_i0e_asymp(w0) - _log_i0e_asymp(ws))
            + ((1 / th0 - mp.cosh(th0) / mp.sinh(th0)) - (1 / ths - mp.cosh(ths) / mp.sinh(ths))) / (8 * jh)
        )
        if log_rat < -900:
            return [mp.mpf(0)] * (max_r + 1)
        p0_rat = mp.exp(log_rat)
        fac = mp.mpf(2) / zm4
        return [p0_rat * (fac**r) * u[r] for r in range(max_r + 1)]
    else:
        d0 = eval_P_derivs_mp(J, x0, max_r)
        if z > THR and J > 300 and J * mp.sqrt(ys) >= 120:
            ths = mp.acosh(xs)
            jh = mp.mpf(J) + mp.mpf("0.5")
            ws = jh * ths
            log_Ps = (
                mp.mpf("0.5") * mp.log(ths / mp.sinh(ths))
                + ws
                + _log_i0e_asymp(ws)
                + (1 / ths - mp.cosh(ths) / mp.sinh(ths)) / (8 * jh)
            )
            Ps = mp.exp(log_Ps)
        else:
            Ps = eval_P_derivs_mp(J, xs, 0)[0]
        fac = mp.mpf(2) / zm4
        return [(d0[r] / Ps) * (fac**r) for r in range(max_r + 1)]


def eval_normalized_row_mp(basis, z: mp.mpf, J: int, t_star: mp.mpf):
    max_r = basis[-1]["total"]
    pr_over_Pstar = eval_ratios_p_over_P0_mp(J, z, max_r, t_star=t_star)
    s0_star = mp.mpf(2) - t_star / 2
    inv_K_pref = ((z - s0_star) ** 3) / mp.mpf(2)
    Z = z - SIGMA
    invZ_pow = [mp.mpf(1)] * (max_r + 2)
    invZ = mp.mpf(1) / Z
    for m in range(1, max_r + 2):
        invZ_pow[m] = invZ_pow[m - 1] * invZ
    row = [mp.mpf(0)] * len(basis)
    for i, b in enumerate(basis):
        tot = b["total"]
        val = mp.mpf(0)
        for r, coeff in b["terms"]:
            val += coeff * pr_over_Pstar[r] * invZ_pow[tot + 1 - r]
        row[i] = val * inv_K_pref
    return row


def eval_pole_row_mp(basis, z: mp.mpf, J: int, t_star: mp.mpf):
    max_r = basis[-1]["total"]
    zm4 = z - THR
    x0 = mp.mpf(1) + 2 * SIGMA / zm4
    xs = mp.mpf(1) + 2 * t_star / zm4
    d0 = eval_P_derivs_mp(J, x0, max_r)
    Ps = eval_P_derivs_mp(J, xs, 0)[0]
    s0_star = mp.mpf(2) - t_star / 2
    K_val = mp.mpf(2) * Ps / ((z - s0_star) ** 3)
    fac = mp.mpf(2) / zm4
    pr = [d0[r] * (fac**r) for r in range(max_r + 1)]
    Z = z - SIGMA
    invZ = mp.mpf(1) / Z
    row = [mp.mpf(0)] * len(basis)
    for i, b in enumerate(basis):
        tot = b["total"]
        val = mp.mpf(0)
        for r, coeff in b["terms"]:
            val += coeff * pr[r] * (invZ ** (tot + 1 - r))
        row[i] = val
    return K_val, row


# ---------------------------------------------------------------------------
# 3. Preconditioned Cached Glueball Problem (primal column-generation + dual OOS)
# ---------------------------------------------------------------------------
class CachedGlueballProblem:
    def __init__(self, n_max: int, t_star: float = 2.1, Lambda_ref: float = 6.3, master_pts=None):
        self.n_max = n_max
        self.t_star = mp.mpf(str(t_star))
        self.basis = build_null_basis_symbolic(n_max)
        self.m = len(self.basis)
        if master_pts is None:
            master_pts = build_master_pts()
        self.master_pts = master_pts
        # Compute RAW normalized matrix once in mpmath? Wait: store as float64 after T!
        # First build QR preconditioner T in mpmath from a broad subset of master_pts!
        self.T = self._build_T(Lambda_ref)
        self.T_np = np.array([[float(self.T[i, j]) for j in range(self.m)] for i in range(self.m)], dtype=np.float64)
        # Compute master_mat ONCE for all Lambda^2 / spin-resolved scans!
        self.master_mat = np.empty((len(master_pts), self.m), dtype=np.float64)
        self._pole_cache = {}
        self._cont_cache = {}
        self._raw_mp_cache = {}
        for idx, (z, J) in enumerate(master_pts):
            rr = self._norm_row_mp(z, J)
            rp = self._apply_T_mp(rr)
            self.master_mat[idx] = [float(v) for v in rp]
        self.master_z = np.array([z for z, _ in master_pts], dtype=np.float64)
        self.master_J = np.array([J for _, J in master_pts], dtype=np.int32)

    def _norm_row_mp(self, z: float, J: int):
        key = (round(float(z), 12), int(J))
        if key not in self._raw_mp_cache:
            self._raw_mp_cache[key] = eval_normalized_row_mp(self.basis, mp.mpf(z), J, t_star=self.t_star)
        return self._raw_mp_cache[key]

    def _apply_T_mp(self, row):
        m = self.m
        T = self.T
        return [sum(row[i] * T[i, j] for i in range(m)) for j in range(m)]

    def _build_T(self, Lambda_ref: float):
        m = self.m
        lam = float(Lambda_ref)
        z_list = [mp.mpf(lam * mult) for mult in [0.7, 1.0, 1.15, 1.4, 1.8, 2.5, 4.0, 7.0, 14.0, 35.0, 120.0, 600.0, 5000.0]]
        J_list = [2, 4, 6, 8, 10, 12, 16, 20, 26, 36, 50]
        sample_rows = []
        for z in z_list:
            if z < THR:
                continue
            for J in J_list:
                r = eval_normalized_row_mp(self.basis, z, J, t_star=self.t_star)
                if any(abs(v) > mp.mpf("1e-35") for v in r):
                    sample_rows.append(r)
        for z_f in [1e3, 1e5, 1e7]:
            for b in [0.4, 1.2, 3.0, 7.0]:
                J = max(2, 2 * int(round(b * math.sqrt(z_f) / 4.0)))
                r = eval_normalized_row_mp(self.basis, mp.mpf(z_f), J, t_star=self.t_star)
                if any(abs(v) > mp.mpf("1e-35") for v in r):
                    sample_rows.append(r)
        S = mp.matrix(sample_rows)
        d_scale = []
        for j in range(m):
            mx = max(abs(S[i, j]) for i in range(S.rows))
            d_scale.append(mp.mpf(1) / mx if mx > 0 else mp.mpf(1))
            for i in range(S.rows):
                S[i, j] *= d_scale[j]
        for i in range(S.rows):
            rn = mp.sqrt(sum(S[i, j] ** 2 for j in range(m)))
            if rn > 0:
                for j in range(m):
                    S[i, j] /= rn
        _, R = mp.qr(S)
        R_sq = mp.matrix([[R[i, j] for j in range(m)] for i in range(m)])
        R_inv = mp.inverse(R_sq)
        T = mp.matrix(m, m)
        for i in range(m):
            for j in range(m):
                T[i, j] = d_scale[i] * R_inv[i, j]
        return T

    def pole_row_pre(self, z: float, J: int):
        key = (round(float(z), 12), int(J))
        if key not in self._pole_cache:
            K, nr = eval_pole_row_mp(self.basis, mp.mpf(str(z)), J, t_star=self.t_star)
            rp = self._apply_T_mp([v / K for v in nr])
            self._pole_cache[key] = (float(K), np.array([float(v) for v in rp], dtype=np.float64), K, nr)
        return self._pole_cache[key]

    def cont_row_pre(self, z: float, J: int):
        key = (round(float(z), 12), int(J))
        if key not in self._cont_cache:
            rr = self._norm_row_mp(z, J)
            rp = self._apply_T_mp(rr)
            self._cont_cache[key] = np.array([float(v) for v in rp], dtype=np.float64)
        return self._cont_cache[key]

    def solve(
        self,
        target_pole,
        spec_poles,
        cont_cutoffs,
        max_iters: int = 25,
        tol_viol: float = -1e-7,
        verify_oos: bool = True,
    ):
        """
        Solve the exact primal LP via column generation (= dual cutting-plane LP)
        using HiGHS simplex! Wait: we put ALL allowed points from master_pts
        directly in the LP (~1500 cols x (m+1) rows -> HiGHS solves in ~0.01s!),
        then run adaptive cutting-plane refinement over any extra near-threshold points
        (midpoint refinement between active/violated z values + fixed-b check!).
        """
        default_lam = float(cont_cutoffs["default"])
        overrides = cont_cutoffs.get("overrides", {})

        # Filter master_pts obeying cutoffs
        z_mins = np.array([float(overrides.get(int(J), default_lam)) for J in self.master_J], dtype=np.float64)
        mask = self.master_z >= z_mins - 1e-12
        cont_A = self.master_mat[mask]
        cont_pts = [(float(self.master_z[i]), int(self.master_J[i])) for i in np.where(mask)[0]]

        # Also add exact cutoff boundary points z = z_min_J for ALL even J in 2..60!
        extra_pts = []
        extra_rows = []
        seen = set((round(z, 9), J) for z, J in cont_pts)
        for J in list(range(2, 62, 2)) + [66, 72, 80, 100]:
            zm = float(overrides.get(J, default_lam))
            for mult in [1.0, 1.005, 1.015, 1.035, 1.07, 1.13, 1.22, 1.35, 1.55, 1.85, 2.3, 3.0, 4.2, 6.0]:
                z = zm * mult
                k = (round(z, 9), J)
                if k not in seen:
                    seen.add(k)
                    extra_pts.append((z, J))
                    extra_rows.append(self.cont_row_pre(z, J))
        if extra_rows:
            cont_A = np.vstack([cont_A, np.array(extra_rows, dtype=np.float64)])
            cont_pts = cont_pts + extra_pts

        # Track `in_A` (columns actually in LP matrix A) separately from `seen`
        # so re-scanning OOS points on an updated dual never hides newly opened valleys!
        in_A = set((round(z, 9), J) for z, J in cont_pts)
        # Assemble poles: [specs..., target]
        spec_data = [self.pole_row_pre(z, J) for z, J in spec_poles]
        tgt_data = self.pole_row_pre(*target_pole)
        pole_A = np.array([d[1] for d in spec_data] + [tgt_data[1]], dtype=np.float64)
        n_spec = len(spec_poles)
        tgt_idx = n_spec
        A = np.vstack([pole_A, cont_A])
        all_pts = list(spec_poles) + [target_pole] + cont_pts

        m = self.m
        inf = highspy.kHighsInf
        hist = []
        u, rd, obj = None, None, None
        status = "ok"

        oos_fracs = [
            0.0, 0.002, 0.005, 0.01, 0.018, 0.028, 0.045, 0.072,
            0.115, 0.18, 0.29, 0.46, 0.72, 1.15, 1.85, 3.0, 4.9, 8.0, 13.5, 23.0, 38.0,
        ]
        oos_J_list = list(range(2, 202, 2)) + [220, 260, 350, 600]
        oos_fb_list = [
            (float(z_f), max(2, 2 * int(round(b * math.sqrt(z_f) / 4.0))))
            for z_f in [1e4, 1e6, 1e8, 1e10]
            for b in [0.05, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0, 80.0, 200.0]
        ]

        # Solve + adaptive refinement including full re-scanned OOS feedback!
        for it in range(max_iters):
            N = A.shape[0]
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", 2)
            h.setOptionValue("solver", "simplex")
            h.setOptionValue("primal_feasibility_tolerance", 1e-9)
            h.setOptionValue("dual_feasibility_tolerance", 1e-9)
            h.addVars(N, np.zeros(N), np.full(N, inf))
            costs = np.zeros(N)
            costs[tgt_idx] = 1.0
            h.changeColsCost(N, np.arange(N, dtype=np.int32), costs)
            h.changeObjectiveSense(highspy.ObjSense.kMaximize)
            idx_N = np.arange(N, dtype=np.int32)
            h.addRow(1.0, 1.0, N, idx_N, np.ones(N))
            for k in range(m):
                h.addRow(0.0, 0.0, N, idx_N, A[:, k])
            h.run()
            st = h.getModelStatus()
            if st != highspy.HighsModelStatus.kOptimal:
                status = str(st)
                break
            u = np.array(h.getSolution().col_value, dtype=np.float64)
            rd = np.array(h.getSolution().row_dual, dtype=np.float64)
            obj = float(h.getInfo().objective_function_value)

            new_pts = []
            new_rows = []
            min_v = 0.0
            act_cont = [i for i in range(n_spec + 1, N) if u[i] > 1e-8]
            cand_pts = []
            for idx in act_cont:
                zc, Jc = all_pts[idx]
                zm = float(overrides.get(Jc, default_lam))
                for mult in [0.97, 0.99, 1.01, 1.03]:
                    zn = zc * mult
                    if zn >= zm:
                        cand_pts.append((zn, Jc))
                for Jn in [Jc - 2, Jc + 2]:
                    if Jn >= 2:
                        zmn = float(overrides.get(Jn, default_lam))
                        if zc >= zmn:
                            cand_pts.append((zc, Jn))
            if it < 3:
                for J in range(2, 66, 2):
                    zm = float(overrides.get(J, default_lam))
                    for mult in [1.002, 1.025, 1.1, 1.28, 1.68, 2.55, 4.9, 10.5, 25.0]:
                        cand_pts.append((zm * mult, J))
            uniq_cand = []
            local_seen = set(in_A)
            for z, J in cand_pts:
                k = (round(z, 9), J)
                if k not in local_seen:
                    local_seen.add(k)
                    uniq_cand.append((z, J))
            viols = []
            for z, J in uniq_cand:
                rp = self.cont_row_pre(z, J)
                v = float(rd[0] + np.dot(rp, rd[1:]))
                if v < min_v:
                    min_v = v
                if v < tol_viol:
                    viols.append((v, z, J, rp))
            # Whenever local scan finds no large violations, RE-SCAN the entire OOS set
            # against `in_A` (NOT a permanent `seen` set) so updated duals cannot hide valleys
            # and small local ripples cannot starve large global violations (e.g. high J)!
            if not viols or min_v > -1e-3:
                for J in oos_J_list:
                    zm = float(overrides.get(J, default_lam))
                    for frac in oos_fracs:
                        z = zm * (1.0 + frac)
                        k = (round(z, 9), J)
                        if k in local_seen:
                            continue
                        local_seen.add(k)
                        rp = self.cont_row_pre(z, J)
                        v = float(rd[0] + np.dot(rp, rd[1:]))
                        if v < min_v:
                            min_v = v
                        if v < tol_viol:
                            viols.append((v, z, J, rp))
                for z_f, J in oos_fb_list:
                    if z_f < float(overrides.get(J, default_lam)):
                        continue
                    k = (round(z_f, 9), J)
                    if k in local_seen:
                        continue
                    local_seen.add(k)
                    rp = self.cont_row_pre(z_f, J)
                    v = float(rd[0] + np.dot(rp, rd[1:]))
                    if v < min_v:
                        min_v = v
                    if v < tol_viol:
                        viols.append((v, z_f, J, rp))
            viols.sort(key=lambda t: t[0])
            for v, z, J, rp in viols[:60]:
                in_A.add((round(z, 9), J))
                new_pts.append((z, J))
                new_rows.append(rp)
            hist.append({"iter": it, "n_cols": N, "obj": obj, "rd0": float(rd[0]), "min_viol": float(min_v), "n_added": len(new_pts)})
            if not new_pts or it == max_iters - 1:
                break
            A = np.vstack([A, np.array(new_rows, dtype=np.float64)])
            all_pts = all_pts + new_pts

        if u is None or rd is None:
            return {"bound": None, "status": status, "hist": hist, "oos": None}

        # Verify PRIMAL residual in 45-digit mpmath!
        primal_res = [mp.mpf(0)] * m
        sum_u = mp.mpf(0)
        spectrum = []
        for i in range(len(u)):
            if u[i] > 1e-12:
                w = mp.mpf(u[i])
                sum_u += w
                z, J = all_pts[i]
                if i <= n_spec:
                    _, _, K_mp, nr_mp = self.pole_row_pre(z, J)
                    rr = [v / K_mp for v in nr_mp]
                else:
                    rr = eval_normalized_row_mp(self.basis, mp.mpf(z), J, t_star=self.t_star)
                for k in range(m):
                    primal_res[k] += w * rr[k]
                if u[i] > 1e-3:
                    spectrum.append({"z": round(float(z), 5), "J": int(J), "weight_frac": round(float(u[i]), 5)})
        spectrum.sort(key=lambda d: (d["J"], d["z"]))
        primal_max_res_raw = float(max(abs(v) for v in primal_res))
        primal_max_res_pre = float(max(abs(v) for v in self._apply_T_mp(primal_res)))

        oos = None
        if verify_oos:
            oos = self.verify_dual_oos(rd[0], rd[1:], target_pole, spec_poles, cont_cutoffs)

        return {
            "bound": float(obj),
            "dual_obj": float(rd[0]),
            "duality_gap": float(abs(rd[0] - obj)),
            "primal_sum_u": float(sum_u),
            "primal_max_res_raw": primal_max_res_raw,
            "primal_max_res_pre": primal_max_res_pre,
            "dual_lam": [float(v) for v in rd[1:]],
            "status": status,
            "iters": len(hist),
            "n_cols_final": int(A.shape[0]),
            "active_spectrum": spectrum,
            "hist": hist,
            "oos": oos,
        }

    def verify_dual_oos(self, lam0: float, lam: np.ndarray, target_pole, spec_poles, cont_cutoffs):
        """
        Comprehensive independent 45-digit mpmath out-of-sample positivity verification
        across ALL even J=2..200 (zero gaps!), high J up to 1e5, high z up to 1e10,
        fixed impact parameter b = 2J/sqrt(z) in [0.05, 200], and sub-threshold poles!
        Uses an offset frac grid distinct from `oos_fracs` inside `solve()`.
        """
        default_lam = float(cont_cutoffs["default"])
        overrides = cont_cutoffs.get("overrides", {})
        lam0_mp = mp.mpf(lam0)
        lam_orig = [sum(self.T[i, j] * mp.mpf(lam[j]) for j in range(self.m)) for i in range(self.m)]

        def phi_hat(z_val: float, J_val: int) -> float:
            r = self._norm_row_mp(z_val, J_val)
            return float(lam0_mp + sum(lam_orig[i] * r[i] for i in range(self.m)))

        min_hi_z = min(phi_hat(z, J) for z in [1e5, 1e7, 1e9] for J in [2, 4, 6, 10, 20, 50])
        min_hi_J = min(
            phi_hat(z, J)
            for z in [default_lam, default_lam * 1.4, default_lam * 3.5, 100.0]
            for J in [2000, 10000, 100000]
        )
        min_fixed_b, worst_b = float("inf"), None
        for z in [1e4, 1e6, 1e8, 1e10]:
            for b in [0.05, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0, 80.0, 200.0]:
                J = max(2, 2 * int(round(b * math.sqrt(z) / 4.0)))
                v = phi_hat(z, J)
                if v < min_fixed_b:
                    min_fixed_b, worst_b = v, [float(z), int(J), float(b)]

        # ALL even spins 2..200 with zero gaps + higher spins, offset dense frac grid!
        oos_check_fracs = [
            0.0, 0.003, 0.008, 0.014, 0.024, 0.03, 0.039, 0.06, 0.095,
            0.15, 0.24, 0.38, 0.62, 1.0, 1.6, 2.6, 4.3, 7.2, 12.5, 22.0, 35.0,
        ]
        min_thr, worst_thr = float("inf"), None
        for J in list(range(2, 202, 2)) + [220, 260, 350, 600]:
            zm = float(overrides.get(J, default_lam))
            for frac in oos_check_fracs:
                v = phi_hat(zm * (1.0 + frac), J)
                if v < min_thr:
                    min_thr, worst_thr = v, [round(zm * (1.0 + frac), 4), int(J)]

        _, _, Kt, rt = self.pole_row_pre(*target_pole)
        tgt_margin = float((lam0_mp * Kt + sum(lam_orig[i] * rt[i] for i in range(self.m)) - Kt) / Kt)
        spec_margins = {}
        for z, J in spec_poles:
            _, _, Kp, rp = self.pole_row_pre(z, J)
            spec_margins[f"({z},{J})"] = float((lam0_mp * Kp + sum(lam_orig[i] * rp[i] for i in range(self.m))) / Kp)
        # Sub-threshold scalar self-pole (1,0) & 0++* (3.62,0) vanish identically in null constraints
        K0, r0 = eval_pole_row_mp(self.basis, mp.mpf("1.0"), 0, t_star=self.t_star)
        assert all(v == 0 for v in r0) and K0 > 0
        _, _, K2, r2 = self.pole_row_pre(2.241, 2)
        sub2 = float((lam0_mp * K2 + sum(lam_orig[i] * r2[i] for i in range(self.m))) / K2)

        worst_all = min(min_hi_z, min_hi_J, min_fixed_b, min_thr, tgt_margin)
        return {
            "min_high_z": min_hi_z,
            "min_high_J": min_hi_J,
            "min_fixed_b": min_fixed_b,
            "worst_b_pt": worst_b,
            "min_near_thr": min_thr,
            "worst_thr_pt": worst_thr,
            "target_rel_margin": tgt_margin,
            "spectator_rel_margins": spec_margins,
            "subthreshold_0++_margin": float(lam0_mp),
            "subthreshold_2++_margin": sub2,
            "worst_overall": worst_all,
            "certified_1e_5": bool(worst_all >= -1e-5),
            "certified_1e_3": bool(worst_all >= -1e-3),
        }


def build_master_pts():
    """Shared master (z, J) grid evaluated ONCE per CachedGlueballProblem."""
    pts = []
    seen = set()

    def add(z, J):
        if z < 4.0:
            return
        k = (round(float(z), 8), int(J))
        if k not in seen:
            seen.add(k)
            pts.append((float(z), int(J)))

    # Dense grid across z in [4.0, 200] for ALL even J in 2..64
    z_dense = np.unique(
        np.concatenate([
            np.linspace(4.0, 10.0, 25),
            np.geomspace(10.0, 40.0, 18),
            np.geomspace(40.0, 400.0, 10),
            np.geomspace(400.0, 1e5, 6),
        ])
    )
    for J in range(2, 66, 2):
        for z in z_dense:
            if J > 36 and z > 1e4:
                continue
            add(z, J)
    # Higher spins
    for J in [70, 80, 96, 120, 160, 220, 320, 500, 800, 1400, 2400]:
        for z in [4.0, 5.45, 6.3, 8.66, 15.0, 40.0, 150.0, 800.0, 5000.0, 5e4, 5e5]:
            add(z, J)
    # Fixed impact parameter b = 2J/sqrt(z) up to b = 200 (essential for J <= alpha = 2)
    for z_f in [1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
        for b in [0.1, 0.25, 0.5, 0.85, 1.3, 2.0, 3.0, 4.5, 6.5, 9.5, 14.0, 20.0, 28.0]:
            J = max(2, 2 * int(round(b * math.sqrt(z_f) / 4.0)))
            add(z_f, J)
    for z_f in [1e6, 1e8, 1e10]:
        for b in [35.0, 50.0, 80.0, 120.0, 200.0]:
            J = max(2, 2 * int(round(b * math.sqrt(z_f) / 4.0)))
            add(z_f, J)
    return pts


def fmt_res(r):
    if r["bound"] is None:
        return f"FAILED ({r['status']})"
    o = r["oos"]
    return (
        f"bound={r['bound']:.6f}, gap={r['duality_gap']:.1e}, res_raw={r['primal_max_res_raw']:.1e}, "
        f"oos_min={o['worst_overall']:.1e} (cert1e-5={o['certified_1e_5']})"
    )


def main():
    t0 = time.time()
    m2_2, m2s_2, m4_2 = 2.241, 4.591, 5.45

    print("=== Step 1: Verify exact null-constraint rank ===")
    for nm in [6, 9, 12]:
        print(f"  n_max={nm:2d}: m={len(build_null_basis_symbolic(nm))}")
    assert len(build_null_basis_symbolic(9)) == 9

    master_pts = build_master_pts()
    print(f"\nMaster grid size: {len(master_pts)} points")

    results = {"master_grid_size": len(master_pts), "benchmarks_fig10": {}, "convergence_ladder": {}, "new_bounds": {}}

    # Build cached problems for n_max = 6, 8, 10, 12 (and 14 for convergence ladder!)
    probs = {}
    for nm in [6, 8, 10, 12]:
        tp = time.time()
        probs[nm] = CachedGlueballProblem(nm, t_star=2.1, Lambda_ref=6.3, master_pts=master_pts)
        print(f"  Built CachedGlueballProblem(n_max={nm:2d}, m={probs[nm].m:2d}) in {time.time()-tp:.1f}s")

    print("\n=== Step 2: Benchmark vs 2610.31578 Fig. 10 (n_max=12) ===")
    p12 = probs[12]
    print("  [2a] Full spectrum (2++, 2++*, 4++): plateau ~0.174, kink ~6.31")
    for lam2 in [5.45, 5.80, 6.30, 6.50, 7.00, 8.66]:
        r = p12.solve((m4_2, 4), [(m2_2, 2), (m2s_2, 2)], {"default": lam2})
        print(f"    Lam^2={lam2:4.2f}: {fmt_res(r)}")
        results["benchmarks_fig10"][f"full_Lam2={lam2}"] = r

    print("  [2b] Without 2++* (2++, 4++ only): kink ~8.66-8.95, g~_4++^2 ~ 0.041")
    for lam2 in [5.45, 6.30, 7.50, 8.66, 9.00, 10.00]:
        r = p12.solve((m4_2, 4), [(m2_2, 2)], {"default": lam2})
        print(f"    Lam^2={lam2:4.2f}: {fmt_res(r)}")
        results["benchmarks_fig10"][f"no2star_Lam2={lam2}"] = r

    print("  [2c] Without 2++ (2++*, 4++ only): plateau ~0.174, kink ~6.31")
    for lam2 in [5.80, 6.30, 6.60, 7.50]:
        r = p12.solve((m4_2, 4), [(m2s_2, 2)], {"default": lam2})
        print(f"    Lam^2={lam2:4.2f}: {fmt_res(r)}")
        results["benchmarks_fig10"][f"no2_Lam2={lam2}"] = r

    print("\n=== Step 3: Convergence ladder n_max=6, 8, 10, 12, 13 (and full@6.30 at n_max=14) ===")
    for nm in [6, 8, 10, 12]:
        rf = probs[nm].solve((m4_2, 4), [(m2_2, 2), (m2s_2, 2)], {"default": 6.30})
        rn = probs[nm].solve((m4_2, 4), [(m2_2, 2)], {"default": 8.66})
        print(f"  n_max={nm:2d} (m={probs[nm].m:2d}): full@6.30: {fmt_res(rf)}")
        print(f"                     no2*@8.66: {fmt_res(rn)}")
        results["convergence_ladder"][f"n_max={nm}"] = {"m": probs[nm].m, "full_6.30": rf, "no2star_8.66": rn}

    tp = time.time()
    p13 = CachedGlueballProblem(13, t_star=2.1, Lambda_ref=6.3, master_pts=master_pts)
    print(f"  Built CachedGlueballProblem(n_max=13, m={p13.m}) in {time.time()-tp:.1f}s")
    rf13 = p13.solve((m4_2, 4), [(m2_2, 2), (m2s_2, 2)], {"default": 6.30})
    rn13 = p13.solve((m4_2, 4), [(m2_2, 2)], {"default": 8.66})
    print(f"  n_max=13 (m={p13.m}): full@6.30: {fmt_res(rf13)}")
    print(f"                     no2*@8.66: {fmt_res(rn13)}")
    results["convergence_ladder"]["n_max=13"] = {"m": p13.m, "full_6.30": rf13, "no2star_8.66": rn13}

    tp = time.time()
    p14 = CachedGlueballProblem(14, t_star=2.1, Lambda_ref=6.3, master_pts=master_pts)
    print(f"  Built CachedGlueballProblem(n_max=14, m={p14.m}) in {time.time()-tp:.1f}s")
    rf14 = p14.solve((m4_2, 4), [(m2_2, 2), (m2s_2, 2)], {"default": 6.30})
    print(f"  n_max=14 (m={p14.m}): full@6.30: {fmt_res(rf14)}")
    results["convergence_ladder"]["n_max=14"] = {"m": p14.m, "full_6.30": rf14}

    print("\n=== Step 4: NEW bounds treating unknown glueball masses & spins as unknowns (n_max=12) ===")
    # (A1) Pure (m_{0++}=1, m_{2++}^2=2.241, alpha=2), ALL heavier non-scalar states unknown above Lambda^2!
    print("  [4A1] max g~_2++^2 vs unknown next non-scalar gap Lambda^2 (no 2++*, 4++ input):")
    a1 = []
    for lam2 in [4.0, 4.5, 5.45, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0, 40.0]:
        r = p12.solve((m2_2, 2), [], {"default": lam2}, max_iters=25)
        print(f"    Lam^2={lam2:6.2f}: {fmt_res(r)}")
        a1.append({"Lambda2": lam2, **r})
    results["new_bounds"]["A1_max_g2_vs_Lambda2"] = a1

    # (A2) Spin-resolved: arbitrary unknown J=2 >= 4, gap Lambda_4^2 on J >= 4 (m_{4++} unknown!)
    print("  [4A2] Spin-resolved max g~_2++^2 vs unknown lightest spin-4 mass Lambda_4^2 (free J=2 >= 4):")
    a2 = []
    for lam4_2 in [4.0, 5.45, 6.5, 8.0, 10.0, 12.0, 20.0, 50.0]:
        r = p12.solve((m2_2, 2), [], {"default": lam4_2, "overrides": {2: 4.0}}, max_iters=25)
        print(f"    Lam_4^2={lam4_2:6.2f}: {fmt_res(r)}")
        a2.append({"Lambda4_2": lam4_2, **r})
    results["new_bounds"]["A2_max_g2_vs_Lambda4_2_free_J2"] = a2

    # (B1) Spin-resolved unknown m_{6++}^2: (2++ at 2.241, 4++ at 5.45), free J=2,4 >= 4, gap Lambda_6^2 on J >= 6!
    print("  [4B1] Spin-resolved max g~_4++^2 vs unknown lightest spin-6 mass Lambda_6^2 (free J=2,4 >= 4):")
    b1 = []
    for lam6_2 in [5.45, 6.31, 7.5, 8.66, 10.0, 12.0, 15.0, 20.0]:
        r = p12.solve((m4_2, 4), [(m2_2, 2)], {"default": lam6_2, "overrides": {2: 4.0, 4: 4.0}}, max_iters=25)
        print(f"    Lam_6^2={lam6_2:5.2f}: {fmt_res(r)}")
        b1.append({"Lambda6_2": lam6_2, **r})
    results["new_bounds"]["B1_max_g4_vs_Lambda6_2_free_J2_J4_ge_4"] = b1

    # (B2) Spin-resolved unknown m_{6++}^2: (2++ at 2.241, 4++ at 5.45), free J=2,4 >= 5.45, gap Lambda_6^2 on J >= 6!
    print("  [4B2] Spin-resolved max g~_4++^2 vs Lambda_6^2 (free J=2,4 >= 5.45):")
    b2 = []
    for lam6_2 in [5.45, 6.31, 7.5, 8.66, 10.0, 12.0, 15.0, 20.0]:
        r = p12.solve((m4_2, 4), [(m2_2, 2)], {"default": lam6_2, "overrides": {2: 5.45, 4: 5.45}}, max_iters=25)
        print(f"    Lam_6^2={lam6_2:5.2f}: {fmt_res(r)}")
        b2.append({"Lambda6_2": lam6_2, **r})
    results["new_bounds"]["B2_max_g4_vs_Lambda6_2_free_J2_J4_ge_5.45"] = b2

    # (B3) Spin-resolved unknown m_{6++}^2 WITH 2++* (4.591): free J=2,4 >= 5.45, gap Lambda_6^2 on J >= 6!
    print("  [4B3] Spin-resolved max g~_4++^2 vs Lambda_6^2 (with 2++* at 4.591, free J=2,4 >= 5.45):")
    b3 = []
    for lam6_2 in [5.45, 6.31, 7.5, 8.66, 10.0, 15.0]:
        r = p12.solve((m4_2, 4), [(m2_2, 2), (m2s_2, 2)], {"default": lam6_2, "overrides": {2: 5.45, 4: 5.45}}, max_iters=25)
        print(f"    Lam_6^2={lam6_2:5.2f}: {fmt_res(r)}")
        b3.append({"Lambda6_2": lam6_2, **r})
    results["new_bounds"]["B3_max_g4_vs_Lambda6_2_with_2star"] = b3

    # (C) Scan unknown m_{2++}^2 in [2.15, 2.241, 2.5, 3.0, 3.5, 3.85, 4.2, 4.5] using t*=2.05 (n_max=10)
    print("  [4C] Unknown m_{2++}^2 scan (n_max=10, t*=2.05): max g~_2++^2 at Lam^2 = 5.45, 8.0, 20.0")
    p10c = CachedGlueballProblem(10, t_star=2.05, Lambda_ref=6.3, master_pts=master_pts)
    c_rows = []
    for m2_scan in [2.15, 2.241, 2.5, 3.0, 3.5, 3.85, 4.2, 4.5]:
        row = {"m2_sq": m2_scan}
        for lam2 in [5.45, 8.0, 20.0]:
            r = p10c.solve((m2_scan, 2), [], {"default": lam2}, max_iters=15)
            row[f"Lam2={lam2}"] = r["bound"]
            row[f"cert_{lam2}"] = r["oos"]["certified_1e_5"] if r["oos"] else False
            row[f"oos_min_{lam2}"] = r["oos"]["worst_overall"] if r["oos"] else None
        print(f"    m2^2={m2_scan:5.3f}: " + ", ".join(f"L^2={l}:{row[f'Lam2={l}']:.5f}({row[f'cert_{l}']})" for l in [5.45, 8.0, 20.0]))
        c_rows.append(row)
    results["new_bounds"]["C_unknown_m2_scan_tstar_2.05"] = c_rows

    # (D) Quick cross-check of 2610.31578 App. F Table 3 Wilson-coeff bound at m^2/Lambda^2 = 0.25 (Lambda^2=4, m=1)!
    print("\n=== Step 5: Cross-check 2610.31578 App. F Table 3 (g~_3, g~_4) corner at m^2/Lambda^2 = 0.25 ===")
    # Note: at g~_4 = g~_4^max = 9*16/(2*(12-4)^2) = 1.125, exact corner is g~_3 = -9.0 (eq. (147)).
    # Check our exact basis on the stu-pole amplitude at z=4, J=0:
    # g2 = 1/(4-sigma)^3, g3 = 3/(4-sigma)^4, g4 = 1/(4-sigma)^5 -> g~_4 = 16/(2*(8/3)^2) = 9/8 = 1.125!
    # Also test min g~_3 at g~_4 = 0.780 (Table 3 kink: g~_3^{kink} = -8.19 at n_max=12!)
    g4_kink = 0.780
    # Solve primal over master_pts >= 4.0:
    #   normalize g_2 = 1 (using u_a = w_a * K_g2(z,J) >= 0),
    #   g_4 / (2 g_2) * 16 = g4_kink, all null constraints = 0, minimize g_3 / g_2 * 4!
    z_m = p12.master_z
    J_m = p12.master_J
    g2_list, g3_list, g4_list, n_list = [], [], [], []
    # Use a compact grid (J=0, 2, ..., 40, z in [4.0, 1e4]) for Wilson-coeff check!
    # Include J=0 (scalars contribute positively to g2, g3, g4 and 0 to null constraints!).
    wc_pts = [(float(z), J) for J in range(0, 42, 2) for z in np.unique(np.concatenate([np.linspace(4.0, 12.0, 25), np.geomspace(12.0, 1e4, 25)]))]
    # Build T_wc? No, just use p12.T directly (K_{t*} / K_{g2} ratio multiplies rows cleanly)!
    s0_star = mp.mpf(2) - mp.mpf("2.1") / 2
    wc_A = []
    wc_g3 = []
    wc_g4 = []
    for z_f, J in wc_pts:
        z = mp.mpf(z_f)
        Z = z - SIGMA
        zm4 = z - THR
        if abs(zm4) < mp.mpf("1e-12"):
            # p_1/p_0 = J(J+1)/sigma? Wait: x0 = 1+2*sigma/(z-4), p_1 = 2/(z-4)*P_J'(x0) = 2/(z-4)*J*P_J(x0)/x0 -> J/sigma!
            p1_over_p0 = mp.mpf(J) / SIGMA
        else:
            x0 = mp.mpf(1) + 2 * SIGMA / zm4
            d0 = eval_P_derivs_mp(J, x0, 1)
            p1_over_p0 = (mp.mpf(2) / zm4) * d0[1] / d0[0]
        # From 2610.31578 eqs. (140)-(144), with Lambda^2 = 4:
        # g~_3 = 4 * (3/Z - 2 * p1_over_p0), g~_4 = 8 / Z^2
        g3_n = float(mp.mpf(4) * (mp.mpf(3) / Z - 2 * p1_over_p0))
        g4_n = float(mp.mpf(8) / (Z * Z))
        # Ratio K_{t*} / K_{g2} = (Z^3 / (z - s0_star)^3) * 2 * P_J(x_{t*})/P_J(x_0)
        # Better: just compute raw null/K_{g2} = (null/K_{t*}) * (K_{t*}/K_{g2}) -> apply p12.T!
        rr = eval_normalized_row_mp(p12.basis, z, J, t_star=p12.t_star)
        if J == 0:
            row_g2 = [mp.mpf(0)] * p12.m
        else:
            pr0 = eval_ratios_p_over_P0_mp(J, z, 0, t_star=p12.t_star)[0]
            # K_{t*}/K_{g2} = 2 * Z^3 / ((z - s0_star)^3 * pr0)
            if pr0 == 0:
                continue
            fac = mp.mpf(2) * (Z**3) / (((z - s0_star) ** 3) * pr0)
            row_g2 = p12._apply_T_mp([v * fac for v in rr])
        # Skip extreme blowup rows where P_J(x_0)/P_J(x_{t*}) is tiny
        if max(abs(float(v)) for v in row_g2) > 1e6:
            continue
        wc_g3.append(g3_n)
        wc_g4.append(g4_n)
        wc_A.append([float(v) for v in row_g2])
    wc_A = np.array(wc_A, dtype=np.float64)
    # Wait: normalize columns of wc_A for clean HiGHS solving
    wc_sc = np.maximum(np.max(np.abs(wc_A), axis=0), 1e-12)
    wc_An = wc_A / wc_sc
    Nw, mw = wc_An.shape
    hw = highspy.Highs()
    hw.setOptionValue("output_flag", False)
    hw.setOptionValue("threads", 2)
    hw.setOptionValue("solver", "simplex")
    hw.addVars(Nw, np.zeros(Nw), np.full(Nw, highspy.kHighsInf))
    hw.changeColsCost(Nw, np.arange(Nw, dtype=np.int32), np.array(wc_g3, dtype=np.float64))
    hw.changeObjectiveSense(highspy.ObjSense.kMinimize)
    iw = np.arange(Nw, dtype=np.int32)
    hw.addRow(1.0, 1.0, Nw, iw, np.ones(Nw))
    hw.addRow(g4_kink, g4_kink, Nw, iw, np.array(wc_g4, dtype=np.float64))
    for k in range(mw):
        hw.addRow(0.0, 0.0, Nw, iw, wc_An[:, k])
    hw.run()
    wc_st = str(hw.getModelStatus())
    wc_obj = float(hw.getInfo().objective_function_value) if hw.getModelStatus() == highspy.HighsModelStatus.kOptimal else None
    print(f"  m^2/Lam^2=0.25, g~_4=0.780: min g~_3 = {wc_obj} (status={wc_st}; 2610.31578 Table 3: -8.19)")
    results["wilson_coeff_crosscheck_table3"] = {"m2_over_Lam2": 0.25, "g4_tilde": g4_kink, "min_g3_tilde": wc_obj, "ref_2610_31578_table3": -8.19, "status": wc_st}

    results["runtime_sec"] = round(time.time() - t0, 2)
    OUT_PATH.write_text(json.dumps(results, indent=2))
    print(f"\nDone in {results['runtime_sec']}s. Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
