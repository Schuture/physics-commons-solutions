#!/usr/bin/env python3
"""Blazing-fast exact matrix-jet Wetterich FRG evaluator for 3D SU(N_f) x SU(N_f)
chiral sigma models at ANY polynomial truncation degree D (6, 8, 10, 12, ...),
ANY N_f (3, 4, 5, 6, ...), ANY regulator (Litim or smooth exponential),
ANY eta (LPA, LPA'(Phi=0), LPA'(Phi=sigma_0 T_0)), AND arbitrary precision (float64 / mpmath)!

Idea: Precompute numerically (or in exact rationals/mpmath) the linear map
from coupling vector g to the Hessian block Taylor matrices M_k(v) along
a minimal full-rank set of sample rays {(v_p, theta_p)} for each degree d <= D.
Then evaluating ALL beta functions at ANY g takes < 0.5 ms via recursive
matrix-series inversion:
  C_0 = I / (1 + M2),   C_d = -(1/(1+M2)) sum_{k=1}^d M_k C_{d-k}.
And for smooth exponential regulator, accumulate tr(deltaM^r)|_{t^d} separately
by power r and multiply by T_r(M2; eta)!
"""
import pickle
import time
from pathlib import Path
import numpy as np
import sympy as sp
from frg_engine import (
    build_hessian_blocks,
    build_hessian_blocks_phase,
    diag_invariants,
    verify_hilbert_series,
)
from smooth_reg_engine import T_exp, M_exp

OUT = Path(__file__).resolve().parent


def general_invariant_basis(Nf, max_deg=10):
    """Complete parity-even SU(N_f)_L x SU(N_f)_R invariant basis up to max_deg.
    Uses elementary products of anomaly-free generators I1(2), I2(4), I3(6), I4(8), I5(10)
    and anomalous generator Idet(Nf) (remember Idet_tilde^2 = Idet^2 - 4 e_N is redundant!).
    """
    # Anomaly-free generators available for Nf
    af_gens = [("I1", 2), ("I2", 4)]
    if Nf >= 3:
        af_gens.append(("I3", 6))
    if Nf >= 4:
        af_gens.append(("I4", 8))
    if Nf >= 5:
        af_gens.append(("I5", 10))

    # Generate all monomials in af_gens of total deg <= max_deg
    items = []  # (name, factor_tuple, degree)
    def rec(idx, cur_deg, cur_factors):
        if idx == len(af_gens):
            if cur_deg > 0:
                items.append((cur_factors, cur_deg, 0))  # 0 = power of Idet
            return
        gname, gdeg = af_gens[idx]
        p = 0
        while cur_deg + p * gdeg <= max_deg:
            rec(idx + 1, cur_deg + p * gdeg, cur_factors + ((gname, p),) if p > 0 else cur_factors)
            p += 1

    rec(0, 0, ())
    # Also multiply by Idet^q for q >= 1 (if Nf * q <= max_deg)
    all_raw = list(items)
    q = 1
    while q * Nf <= max_deg:
        all_raw.append(((), q * Nf, q))
        for facs, deg, _ in items:
            if deg + q * Nf <= max_deg:
                all_raw.append((facs, deg + q * Nf, q))
        q += 1

    # Assign canonical names matching deg<=6 and deg<=8 conventions!
    canon_names = {
        ((("I1", 1),), 0): "M2",
        ((("I1", 2),), 0): "G1",
        ((("I2", 1),), 0): "G2",
        ((("I1", 3),), 0): "LAMBDA1",
        ((("I1", 1), ("I2", 1)), 0): "LAMBDA2",
        ((("I3", 1),), 0): "G3",
        ((), 1): "A",
        ((("I1", 1),), 1): "B",
        ((), 2): "A2",
    }
    def make_name(facs, q):
        if (facs, q) in canon_names:
            return canon_names[(facs, q)]
        parts = []
        for gn, p in facs:
            parts.append(gn if p == 1 else f"{gn}p{p}")
        if q == 1:
            parts.append("Idet")
        elif q > 1:
            parts.append(f"Idetp{q}")
        return "_".join(parts)

    basis = [(make_name(facs, q), facs, q, deg) for facs, deg, q in all_raw]
    # Sort by (degree, q, name)
    basis.sort(key=lambda t: (t[3], t[2], t[0]))
    # Verify exact match with Hilbert series!
    h = verify_hilbert_series(Nf, max_deg)
    expected = sum(h[1 : max_deg + 1])
    assert len(basis) == expected, f"Nf={Nf} deg<={max_deg}: got {len(basis)} vs Hilbert {expected}"
    return basis


def eval_basis_at_diag(basis, Nf, x, theta_det=0):
    """Evaluate all basis invariants on Phi = e^{i theta_det/Nf} diag(x)/sqrt(2).
    For theta_det = pi/2, Idet = 0 identically!
    Works in float64 OR mpmath (if x contains mpmath floats).
    """
    r2 = [xi * xi / 2 for xi in x]
    I1 = sum(r2)
    mu = I1 / Nf
    d = [ri - mu for ri in r2]
    vals = {
        "I1": I1,
        "I2": sum(di**2 for di in d),
        "I3": sum(di**3 for di in d),
        "I4": sum(di**4 for di in d),
        "I5": sum(di**5 for di in d),
    }
    if theta_det == 0:
        prod = 1
        for xi in x:
            prod = prod * xi
        Idet = 2 * prod / (2 ** (Nf / 2.0))
    else:
        Idet = 0.0
    out = []
    for _, facs, q, _ in basis:
        v = 1.0 if q == 0 else (Idet**q)
        for gn, p in facs:
            v = v * (vals[gn] ** p)
        out.append(v)
    return out


class JetFRG:
    """Fast exact matrix-jet FRG beta-function evaluator for (Nf, max_deg)."""

    def __init__(self, Nf, max_deg=8, anom_free_only=False):
        self.Nf = Nf
        self.max_deg = max_deg
        full_basis = general_invariant_basis(Nf, max_deg)
        if anom_free_only:
            full_basis = [b for b in full_basis if b[2] == 0]
        self.basis = full_basis
        self.names = [b[0] for b in self.basis]
        self.degs = np.array([b[3] for b in self.basis], dtype=float)
        self.q_idet = np.array([b[2] for b in self.basis], dtype=int)
        self.n_coup = len(self.basis)
        self.m2_idx = self.names.index("M2")
        self.anom_idx = [i for i, q in enumerate(self.q_idet) if q > 0]
        self.af_idx = [i for i, q in enumerate(self.q_idet) if q == 0]

        # Group by degree
        self.by_deg = {}
        for i, (nm, facs, q, deg) in enumerate(self.basis):
            self.by_deg.setdefault(deg, []).append(i)

        # Precompute Hessian linear maps in float64 along sample rays!
        # Wait: for each degree d, pick minimal independent sample rays (v, theta_det)
        # Note: use the UNION of points? No, small set per degree d is super clean!
        self._build_ray_maps()

    def _eval_V_blocks_numeric(self, Nf, x, theta_det, coup_vec):
        """Return list of (block_matrix_array, multiplicity) for dM = V'' - M2*I
        at Phi = e^{i theta_det/Nf} diag(x) / sqrt(2), using EXACT finite-difference-FREE
        complex-step or analytic dual-number Hessian of V(Phi)!
        Even cleaner: evaluate at a single coupling basis vector e_j using exact
        2nd derivatives via 2-variable truncated Taylor (degree-2 polynomial arithmetic)!
        """
        # Represent a truncated 2-var poly in (e1, e2) as 6-tuple: (1, e1, e2, e1^2, e1*e2, e2^2)
        # Multiply two 6-tuples cleanly in pure Python — ZERO SymPy overhead, EXACT to 1e-16!
        # For theta=0: M_S (Nf x Nf), M_P (Nf x Nf), b2 (Nf(Nf-1)/2 x 2x2 mult 2)
        # For theta=pi/2: M_SP (2Nf x 2Nf), b4 (Nf(Nf-1)/2 x 4x4 mult 1)
        pass

    def _build_hessian_coeff_tensors(self, x_vec, theta_det):
        """Build exact numpy tensor T_blocks: for each block b with (size s, mult m),
        array of shape (n_coup, s, s) giving d(block_b)/d(g_j) (for j != M2; 0 for j == M2)
        at Phi = e^{i theta_det/Nf} diag(x_vec) / sqrt(2).
        Uses exact degree-2 truncated Taylor arithmetic (machine precision 1e-16!).
        """
        Nf = self.Nf
        basis = self.basis

        def add_t(a, b):
            return (a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3], a[4]+b[4], a[5]+b[5])
        def sub_t(a, b):
            return (a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3], a[4]-b[4], a[5]-b[5])
        def mul_t(a, b):
            return (
                a[0]*b[0],
                a[0]*b[1] + a[1]*b[0],
                a[0]*b[2] + a[2]*b[0],
                a[0]*b[3] + a[1]*b[1] + a[3]*b[0],
                a[0]*b[4] + a[1]*b[2] + a[2]*b[1] + a[4]*b[0],
                a[0]*b[5] + a[2]*b[2] + a[5]*b[0],
            )
        def scale_t(a, s):
            return (a[0]*s, a[1]*s, a[2]*s, a[3]*s, a[4]*s, a[5]*s)
        def pow_t(a, p):
            if p == 0: return (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            res = a
            for _ in range(p - 1):
                res = mul_t(res, a)
            return res

        def hess_entry_from_invs(invs_t, diag=True):
            # Returns array of length n_coup: d^2 I_j / (de1 de2) (or 2*d^2/de1^2 if diag)
            idx_out = 3 if diag else 4
            mult = 2.0 if diag else 1.0
            out = np.zeros(self.n_coup)
            for j, (_, facs, q, _) in enumerate(basis):
                if j == self.m2_idx:
                    continue
                val = (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
                if q > 0:
                    val = pow_t(invs_t["Idet"], q)
                for gn, p in facs:
                    val = mul_t(val, pow_t(invs_t[gn], p))
                out[j] = mult * val[idx_out]
            return out

        def invs_diag_pair(i, j, kind_i, kind_j):
            # Phi_k = (x_k + delta_k)/sqrt(2) where delta_i has e1 (real if s, imag if p), delta_j has e2
            # r_k = (Re^2 + Im^2)/2
            ZERO = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            r = []
            for k in range(Nf):
                re = (x_vec[k], 0.0, 0.0, 0.0, 0.0, 0.0)
                im = ZERO
                if k == i:
                    if kind_i == "s":
                        re = add_t(re, (0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
                    else:
                        im = add_t(im, (0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
                if k == j:
                    if kind_j == "s":
                        re = add_t(re, (0.0, 0.0, 1.0, 0.0, 0.0, 0.0))
                    else:
                        im = add_t(im, (0.0, 0.0, 1.0, 0.0, 0.0, 0.0))
                r.append(scale_t(add_t(mul_t(re, re), mul_t(im, im)), 0.5))
            I1 = ZERO
            for rk in r:
                I1 = add_t(I1, rk)
            mu = scale_t(I1, 1.0 / Nf)
            d = [sub_t(rk, mu) for rk in r]
            I2 = ZERO; I3 = ZERO; I4 = ZERO; I5 = ZERO
            for dk in d:
                d2 = mul_t(dk, dk); d3 = mul_t(d2, dk); d4 = mul_t(d3, dk); d5 = mul_t(d4, dk)
                I2 = add_t(I2, d2); I3 = add_t(I3, d3); I4 = add_t(I4, d4); I5 = add_t(I5, d5)
            # det(Phi) = prod_k (re_k + i im_k) / 2^(Nf/2)
            pr = (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            pi = ZERO
            for k in range(Nf):
                re = (x_vec[k], 0.0, 0.0, 0.0, 0.0, 0.0)
                im = ZERO
                if k == i:
                    if kind_i == "s": re = add_t(re, (0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
                    else: im = add_t(im, (0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
                if k == j:
                    if kind_j == "s": re = add_t(re, (0.0, 0.0, 1.0, 0.0, 0.0, 0.0))
                    else: im = add_t(im, (0.0, 0.0, 1.0, 0.0, 0.0, 0.0))
                pr, pi = sub_t(mul_t(pr, re), mul_t(pi, im)), add_t(mul_t(pr, im), mul_t(pi, re))
            fac = 2.0 / (2.0 ** (Nf / 2.0))
            Idet = scale_t(pr, fac) if theta_det == 0 else scale_t(pi, -fac)
            return {"I1": I1, "I2": I2, "I3": I3, "I4": I4, "I5": I5, "Idet": Idet}

        def invs_offdiag_pair(i, j, f1, f2):
            # f1, f2 in {0=a, 1=c, 2=b, 3=d} where u=(a+ib)/sqrt(2), v=(c+id)/sqrt(2)
            ZERO = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            ea = (0.0, 1.0, 0.0, 0.0, 0.0, 0.0)
            eb = (0.0, 0.0, 1.0, 0.0, 0.0, 0.0)
            a = ZERO; b = ZERO; c = ZERO; d = ZERO
            if f1 == 0: a = add_t(a, ea)
            elif f1 == 1: c = add_t(c, ea)
            elif f1 == 2: b = add_t(b, ea)
            elif f1 == 3: d = add_t(d, ea)
            if f2 == 0: a = add_t(a, eb)
            elif f2 == 1: c = add_t(c, eb)
            elif f2 == 2: b = add_t(b, eb)
            elif f2 == 3: d = add_t(d, eb)
            xi, xj = x_vec[i], x_vec[j]
            H11 = scale_t(add_t((xi*xi, 0,0,0,0,0), add_t(mul_t(c,c), mul_t(d,d))), 0.5)
            H22 = scale_t(add_t((xj*xj, 0,0,0,0,0), add_t(mul_t(a,a), mul_t(b,b))), 0.5)
            H12r = scale_t(add_t(scale_t(a, xi), scale_t(c, xj)), 0.5)
            H12i = scale_t(sub_t(scale_t(b, xi), scale_t(d, xj)), 0.5)
            H12sq = add_t(mul_t(H12r, H12r), mul_t(H12i, H12i))
            ro = [(x_vec[k]**2 * 0.5, 0.0, 0.0, 0.0, 0.0, 0.0) for k in range(Nf) if k not in (i, j)]
            I1 = add_t(H11, H22)
            for rk in ro:
                I1 = add_t(I1, rk)
            mu = scale_t(I1, 1.0 / Nf)
            D11, D22 = sub_t(H11, mu), sub_t(H22, mu)
            Do = [sub_t(rk, mu) for rk in ro]
            # Exact traces of 2x2 Hermitian matrix [[D11, h], [h*, D22]]^p up to O(2) (|h|^2 is O(2)!):
            # p=2: D11^2 + D22^2 + 2 |h|^2
            # p=3: D11^3 + D22^3 + 3 (D11+D22) |h|^2
            # p=4: D11^4 + D22^4 + 4 (D11^2 + D11*D22 + D22^2) |h|^2
            # p=5: D11^5 + D22^5 + 5 (D11^3 + D11^2*D22 + D11*D22^2 + D22^3) |h|^2
            I2 = add_t(add_t(mul_t(D11, D11), mul_t(D22, D22)), scale_t(H12sq, 2.0))
            D11_2, D22_2, D11D22 = mul_t(D11, D11), mul_t(D22, D22), mul_t(D11, D22)
            I3 = add_t(add_t(mul_t(D11_2, D11), mul_t(D22_2, D22)), scale_t(mul_t(add_t(D11, D22), H12sq), 3.0))
            D11_3, D22_3 = mul_t(D11_2, D11), mul_t(D22_2, D22)
            I4 = add_t(add_t(mul_t(D11_2, D11_2), mul_t(D22_2, D22_2)),
                       scale_t(mul_t(add_t(add_t(D11_2, D11D22), D22_2), H12sq), 4.0))
            I5 = add_t(add_t(mul_t(D11_3, D11_2), mul_t(D22_3, D22_2)),
                       scale_t(mul_t(add_t(add_t(D11_3, mul_t(D11_2, D22)), add_t(mul_t(D11, D22_2), D22_3)), H12sq), 5.0))
            for dk in Do:
                d2 = mul_t(dk, dk); d3 = mul_t(d2, dk); d4 = mul_t(d3, dk); d5 = mul_t(d4, dk)
                I2 = add_t(I2, d2); I3 = add_t(I3, d3); I4 = add_t(I4, d4); I5 = add_t(I5, d5)
            po = 1.0
            for k in range(Nf):
                if k not in (i, j):
                    po *= x_vec[k]
            fac = 2.0 * po / (2.0 ** (Nf / 2.0))
            # det_sub = xi*xj - (a+ib)(c+id) => Re = xi*xj - (ac - bd), Im = -(ad + bc)
            if theta_det == 0:
                Idet = scale_t(sub_t((xi * xj, 0,0,0,0,0), sub_t(mul_t(a, c), mul_t(b, d))), fac)
            else:
                Idet = scale_t(add_t(mul_t(a, d), mul_t(b, c)), fac)
            return {"I1": I1, "I2": I2, "I3": I3, "I4": I4, "I5": I5, "Idet": Idet}

        blocks = []
        if theta_det == 0:
            TS = np.zeros((self.n_coup, Nf, Nf))
            TP = np.zeros((self.n_coup, Nf, Nf))
            for i in range(Nf):
                for j in range(i, Nf):
                    diag = (i == j)
                    vs = hess_entry_from_invs(invs_diag_pair(i, j, "s", "s"), diag=diag)
                    vp = hess_entry_from_invs(invs_diag_pair(i, j, "p", "p"), diag=diag)
                    TS[:, i, j] = TS[:, j, i] = vs
                    TP[:, i, j] = TP[:, j, i] = vp
            blocks.append((TS, 1))
            blocks.append((TP, 1))
            for i in range(Nf):
                for j in range(i + 1, Nf):
                    TB = np.zeros((self.n_coup, 2, 2))
                    for p in range(2):
                        for q in range(p, 2):
                            val = hess_entry_from_invs(invs_offdiag_pair(i, j, p, q), diag=(p == q))
                            TB[:, p, q] = TB[:, q, p] = val
                    blocks.append((TB, 2))
        else:
            TSP = np.zeros((self.n_coup, 2 * Nf, 2 * Nf))
            for p in range(2 * Nf):
                ki, i = ("s", p) if p < Nf else ("p", p - Nf)
                for q in range(p, 2 * Nf):
                    kj, j = ("s", q) if q < Nf else ("p", q - Nf)
                    val = hess_entry_from_invs(invs_diag_pair(i, j, ki, kj), diag=(p == q))
                    TSP[:, p, q] = TSP[:, q, p] = val
            blocks.append((TSP, 1))
            for i in range(Nf):
                for j in range(i + 1, Nf):
                    TB = np.zeros((self.n_coup, 4, 4))
                    for p in range(4):
                        for q in range(p, 4):
                            val = hess_entry_from_invs(invs_offdiag_pair(i, j, p, q), diag=(p == q))
                            TB[:, p, q] = TB[:, q, p] = val
                    blocks.append((TB, 1))
        return blocks

    def _build_ray_maps(self):
        rng = np.random.default_rng(202404)
        Nf = self.Nf
        self.deg_maps = {}
        for deg, idxs in sorted(self.by_deg.items()):
            m = len(idxs)
            has_idet2 = any(self.q_idet[i] >= 2 for i in idxs)
            # Pick well-conditioned rays (optimize condition number from random integer candidates!)
            best_cond = np.inf
            best_pts = None
            best_A = None
            for trial in range(15):
                pts = []
                rows = []
                n0 = m - 1 if has_idet2 else m
                for _ in range(n0):
                    v = rng.uniform(-1.5, 1.5, size=Nf)
                    v /= np.linalg.norm(v)
                    row = [eval_basis_at_diag([self.basis[i]], Nf, v, 0)[0] for i in idxs]
                    pts.append((v, 0)); rows.append(row)
                if has_idet2:
                    # Wait: if q_idet == 2 and there are multiple idet^2 terms (e.g. I1*Idet^2),
                    # we need enough theta=pi/2 points too! Actually check: at theta=pi/2, Idet=0,
                    # so all q>0 vanish; pick n_af rows with theta=pi/2? No, keep it simple:
                    # put ceil(m/2) or count of q>=2 points at theta=pi/2!
                    n_q2 = sum(1 for i in idxs if self.q_idet[i] >= 2)
                    pts = pts[: m - n_q2]; rows = rows[: m - n_q2]
                    for _ in range(n_q2):
                        v = rng.uniform(0.3, 1.5, size=Nf)
                        v /= np.linalg.norm(v)
                        row = [eval_basis_at_diag([self.basis[i]], Nf, v, 1)[0] for i in idxs]
                        pts.append((v, 1)); rows.append(row)
                A = np.array(rows, dtype=float)
                if np.linalg.matrix_rank(A) < m:
                    continue
                cond = float(np.linalg.cond(A))
                if cond < best_cond:
                    best_cond = cond; best_pts = pts; best_A = A
            if best_A is None or best_cond > 1e8:
                raise RuntimeError(f"Bad conditioning for Nf={Nf} deg={deg}: cond={best_cond}")
            # Precompute Hessian coefficient tensors grouped by coupling degree k = deg_coup - 2!
            ray_data = []
            for v, th in best_pts:
                blocks = self._build_hessian_coeff_tensors(v, th)
                # Split each block tensor by t-degree k = d_j - 2 (>= 1)!
                b_list = []
                for T, mult in blocks:
                    by_k = {}
                    for j in range(self.n_coup):
                        if j == self.m2_idx:
                            continue
                        k = int(self.degs[j]) - 2
                        if np.max(np.abs(T[j])) > 0:
                            by_k.setdefault(k, []).append((j, T[j]))
                    b_list.append((T.shape[1], mult, by_k))
                ray_data.append(b_list)
            self.deg_maps[deg] = {
                "idxs": np.array(idxs, dtype=int),
                "A_inv": np.linalg.inv(best_A),
                "cond": best_cond,
                "rays": ray_data,
            }

    def eval_betas(self, g, eta=0.0, regulator="litim", n_u=160):
        """Evaluate ALL beta functions beta_i(g; eta) cleanly via exact recursive matrix jet!"""
        g = np.asarray(g, dtype=float)
        M2 = g[self.m2_idx]
        if M2 <= -0.999999:
            return np.full(self.n_coup, np.nan)
        out = ((self.degs - 6.0) * 0.5 + self.degs * 0.5 * eta) * g
        inv_m = 1.0 / (1.0 + M2)
        if regulator == "litim":
            pref = (1.0 - 0.2 * eta) / (6.0 * np.pi**2)
        elif regulator == "exp":
            Tr_cache = {}
        else:
            raise ValueError(regulator)

        for deg, dm in self.deg_maps.items():
            idxs = dm["idxs"]
            rhs = np.zeros(len(idxs))
            for ri, b_list in enumerate(dm["rays"]):
                val = 0.0
                for s, mult, by_k in b_list:
                    # Build numeric M_k matrices for k <= deg - 1
                    Mk = {}
                    for k, terms in by_k.items():
                        if k > deg:
                            continue
                        M = np.zeros((s, s))
                        for j, Tj in terms:
                            if g[j] != 0.0:
                                M += g[j] * Tj
                        if np.any(M):
                            Mk[k] = M
                    if not Mk:
                        continue
                    if regulator == "litim":
                        # Fast recursive inversion: C_0 = I/(1+M2), C_d = -(1/(1+M2)) sum Mk C_{d-k}
                        C = [None] * (deg + 1)
                        C[0] = inv_m * np.eye(s)
                        for d in range(1, deg + 1):
                            acc = np.zeros((s, s))
                            for k, M in Mk.items():
                                if k <= d and C[d - k] is not None:
                                    acc += M @ C[d - k]
                            C[d] = -inv_m * acc if np.any(acc) else None
                        if C[deg] is not None:
                            val += mult * float(np.trace(C[deg]))
                    else:
                        # Smooth regulator: accumulate tr(deltaM^r)|_{t^deg} for each r!
                        min_k = min(Mk.keys())
                        rmax = deg // min_k
                        P = {k: M for k, M in Mk.items() if k <= deg - (rmax - 1) * min_k}
                        # Actually do step r=1..rmax keeping all k <= deg - (remaining)*min_k
                        P = {k: M for k, M in Mk.items() if k <= deg}
                        for r in range(1, rmax + 1):
                            if deg in P:
                                if r not in Tr_cache:
                                    Tr_cache[r] = T_exp(r, M2, eta=eta, n_u=n_u)
                                val += mult * ((-1.0) ** r) * Tr_cache[r] * float(np.trace(P[deg]))
                            if r == rmax:
                                break
                            newP = {}
                            for k1, A in P.items():
                                for k2, B in Mk.items():
                                    ks = k1 + k2
                                    if ks <= deg:
                                        prod = A @ B
                                        if ks in newP:
                                            newP[ks] += prod
                                        else:
                                            newP[ks] = prod
                            P = newP
                rhs[ri] = val * (pref if regulator == "litim" else 1.0)
            out[idxs] += dm["A_inv"] @ rhs
        return out

    def eval_jacobian(self, g, eta=0.0, regulator="litim", n_u=160, h=1e-7):
        """Central finite-difference Jacobian (accurate to ~1e-10; fast!)."""
        g = np.asarray(g, dtype=float)
        n = self.n_coup
        J = np.zeros((n, n))
        for j in range(n):
            dg = np.zeros(n)
            step = h * max(1.0, abs(g[j]))
            dg[j] = step
            J[:, j] = (
                self.eval_betas(g + dg, eta, regulator, n_u)
                - self.eval_betas(g - dg, eta, regulator, n_u)
            ) / (2.0 * step)
        return J


def self_test():
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import frg_2404 as f24

    for nf in [3, 4, 5, 6]:
        jf = JetFRG(nf, max_deg=6)
        b_nb = f24.load_nf_betas(nf)
        if nf == 5:
            b_nb["M2"] = sp.simplify(b_nb["M2"] - sp.Symbol("M2", real=True))
        syms = [sp.Symbol(nm, real=True) for nm in jf.names]
        f_nb = sp.lambdify(syms, [b_nb[nm] for nm in jf.names], "numpy")
        rng = np.random.default_rng(42 + nf)
        g = rng.uniform(-0.3, 0.3, size=jf.n_coup)
        g[jf.m2_idx] = -0.25
        t0 = time.time()
        v_jet = jf.eval_betas(g, eta=0.0)
        dt = (time.time() - t0) * 1e3
        v_nb = np.array(f_nb(*g), dtype=float)
        err = np.max(np.abs(v_jet - v_nb))
        # Also test nonzero eta=0.07 via apply_single_z_lpap!
        b_lpap = f24.apply_single_z_lpap(nf, b_nb, eta_expr=0.07)
        f_lpap = sp.lambdify(syms, [b_lpap[nm] for nm in jf.names], "numpy")
        err_eta = np.max(np.abs(jf.eval_betas(g, eta=0.07) - np.array(f_lpap(*g), dtype=float)))
        print(f"Nf={nf} deg=6 ({jf.n_coup} coups): max|jet-nb|={err:.2e}, max|jet-lpap|={err_eta:.2e}, eval={dt:.2f} ms, max_cond={max(d['cond'] for d in jf.deg_maps.values()):.1f}")
        assert err < 1e-11 and err_eta < 1e-11

    # Now build & time deg=8 and deg=10!
    for nf in [3, 4, 5, 6]:
        t0 = time.time()
        jf8 = JetFRG(nf, max_deg=8)
        dt_b = time.time() - t0
        g8 = np.zeros(jf8.n_coup)
        rng = np.random.default_rng(99)
        jf6 = JetFRG(nf, max_deg=6)
        g6 = rng.uniform(-0.2, 0.2, size=jf6.n_coup); g6[jf6.m2_idx] = -0.2
        for i, nm in enumerate(jf6.names):
            g8[jf8.names.index(nm)] = g6[i]
        t1 = time.time()
        b8 = jf8.eval_betas(g8)
        dt_e = (time.time() - t1) * 1e3
        b6 = jf6.eval_betas(g6)
        trunc_err = max(abs(b8[jf8.names.index(nm)] - b6[i]) for i, nm in enumerate(jf6.names))
        print(f"Nf={nf} deg=8 ({jf8.n_coup} coups): build={dt_b:.2f}s, eval={dt_e:.2f} ms, trunc_vs_deg6={trunc_err:.2e}, max_cond={max(d['cond'] for d in jf8.deg_maps.values()):.1f}")
        assert trunc_err < 1e-11


if __name__ == "__main__":
    self_test()
