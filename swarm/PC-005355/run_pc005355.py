"""Self-contained, zero-warning reproduction script for PC-005355:
Physical reality versus truncation artifact of the three-flavor anomalous fixed point A^3_{1*}
(Fejos & Hatsuda, PRD 110, 016021 (2024), arXiv:2404.00554v3).

Reproduces every number in results_pc005355.json from the exact pickled Wetterich equations
(which can themselves be regenerated from scratch via derive_nf3_fast.py and
compute_nf3_eta_formulas.py; Nf_3.nb is bundled under ./data/Nf_3.nb).

Run (1 CPU core):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005355/run_pc005355.py
"""

from __future__ import annotations

import json
import math
import pathlib
import pickle
import sys
import time
from typing import Callable, Dict, List, Tuple

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, root

DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(DIR))
import frg_2404

C3 = 4  # Exact sum_{a,b} (d^3 I_det / dphi_alpha dphi_a dphi_b)^2 at Phi = 0 (all 18 modes)


# ---------------- Fast exact compiled evaluator ----------------

class ExactTruncatedSystem:
    def __init__(self, pkl_path: pathlib.Path):
        with open(pkl_path, "rb") as f:
            data = pickle.load(f)
        self.basis: List[Tuple[str, int, Tuple[int, int, int, int]]] = data["basis"]
        self.inv_names: List[str] = data["inv_names"]
        self.loop_terms = data["loop_terms"]
        self.names = [nm for nm, _, _ in self.basis]
        self.degs = np.array([deg for _, deg, _ in self.basis], dtype=float)
        self.n = len(self.names)
        self.idx = {nm: i for i, nm in enumerate(self.names)}
        assert self.idx["M2"] == 0
        self.non_m2_to_all = [self.idx[nm] for nm in self.inv_names]

        inv_pi2 = 1.0 / (math.pi ** 2)
        self.terms = []
        self.terms_exact = []
        self.max_k = 0
        for nm, _, _ in self.basis:
            oi = self.idx[nm]
            for (k, tup), frac in self.loop_terms[nm].items():
                if frac == 0:
                    continue
                atup = tuple(self.non_m2_to_all[ci] for ci in tup)
                self.terms.append((oi, k, float(frac) * inv_pi2, atup))
                self.terms_exact.append((oi, k, frac, atup))
                if k > self.max_k:
                    self.max_k = k

    def eval_beta_jac(
        self,
        g: np.ndarray,
        eta: float = 0.0,
        deta_dg: np.ndarray | None = None,
        L_vals: np.ndarray | None = None,
        dL_dm2: np.ndarray | None = None,
        dL_deta: np.ndarray | None = None,
    ) -> Tuple[np.ndarray, np.ndarray]:
        n = self.n
        d = 1.0 + g[0]
        if L_vals is None:
            fac_eta = 1.0 - 0.2 * eta
            ks = np.arange(self.max_k + 2)
            inv_d = d ** (-ks)
            L_k = fac_eta * inv_d[1:]
            dL_m = -np.arange(1, self.max_k + 2) * fac_eta * inv_d[1:] / d
            dL_e = -0.2 * inv_d[1:]
        else:
            L_k, dL_m, dL_e = L_vals, dL_dm2, dL_deta

        d_eff = (0.5 * self.degs - 3.0) + 0.5 * self.degs * eta
        beta = d_eff * g
        J = np.diag(d_eff)
        if deta_dg is not None:
            J = J + np.outer(0.5 * self.degs * g, deta_dg)

        loop_deta = np.zeros(n) if deta_dg is not None else None
        for oi, k, cf, atup in self.terms:
            prod = 1.0
            for j in atup:
                prod *= g[j]
            lk = L_k[k]
            beta[oi] += cf * prod * lk
            J[oi, 0] += cf * prod * dL_m[k]
            if loop_deta is not None:
                loop_deta[oi] += cf * prod * dL_e[k]
            ln = len(atup)
            for pos in range(ln):
                ps = cf * lk
                for pos2 in range(ln):
                    if pos2 != pos:
                        ps *= g[atup[pos2]]
                J[oi, atup[pos]] += ps
        if deta_dg is not None:
            J = J + np.outer(loop_deta, deta_dg)
        return beta, J

    def eval_beta_jac_mp(self, g_mp, eta_fn_mp=None, dps: int = 50):
        mp.mp.dps = dps
        n = self.n
        d = mp.mpf(1) + g_mp[0]
        if eta_fn_mp is None:
            eta = mp.mpf(0)
            deta = [mp.mpf(0)] * n
        else:
            eta, deta = eta_fn_mp(g_mp)
        fac = mp.mpf(1) - eta / 5
        inv_d = [d ** (-p) for p in range(self.max_k + 3)]
        L_k = [fac * inv_d[k + 1] for k in range(self.max_k + 1)]
        dL_m = [-(k + 1) * fac * inv_d[k + 2] for k in range(self.max_k + 1)]
        dL_e = [-inv_d[k + 1] / 5 for k in range(self.max_k + 1)]

        pi2 = mp.pi ** 2
        beta = [((mp.mpf(int(self.degs[i])) / 2 - 3) + mp.mpf(int(self.degs[i])) * eta / 2) * g_mp[i] for i in range(n)]
        J = mp.zeros(n, n)
        for i in range(n):
            J[i, i] = (mp.mpf(int(self.degs[i])) / 2 - 3) + mp.mpf(int(self.degs[i])) * eta / 2
            for j in range(n):
                J[i, j] += mp.mpf(int(self.degs[i])) * g_mp[i] * deta[j] / 2
        loop_de = [mp.mpf(0)] * n
        for oi, k, frac, atup in self.terms_exact:
            cf = mp.mpf(frac.numerator) / (mp.mpf(frac.denominator) * pi2)
            prod = mp.mpf(1)
            for j in atup:
                prod *= g_mp[j]
            beta[oi] += cf * prod * L_k[k]
            J[oi, 0] += cf * prod * dL_m[k]
            loop_de[oi] += cf * prod * dL_e[k]
            ln = len(atup)
            for pos in range(ln):
                ps = cf * L_k[k]
                for pos2 in range(ln):
                    if pos2 != pos:
                        ps *= g_mp[atup[pos2]]
                J[oi, atup[pos]] += ps
        for i in range(n):
            for j in range(n):
                J[i, j] += loop_de[i] * deta[j]
        return beta, J

    def polish_mp(self, g_init: np.ndarray, eta_fn_mp=None, dps: int = 50, max_it: int = 40):
        mp.mp.dps = dps
        g = [mp.mpf(float(v)) for v in g_init]
        for _ in range(max_it):
            b, J = self.eval_beta_jac_mp(g, eta_fn_mp=eta_fn_mp, dps=dps)
            if max(abs(v) for v in b) < mp.mpf(10) ** (-(dps - 10)):
                break
            dg = mp.lu_solve(J, mp.matrix([-v for v in b]))
            g = [g[i] + dg[i] for i in range(self.n)]
        b, J = self.eval_beta_jac_mp(g, eta_fn_mp=eta_fn_mp, dps=dps)
        res = float(max(abs(v) for v in b))
        evs_mp = mp.eig(J)[0]
        evs = sorted([complex(float(e.real), float(e.imag)) for e in evs_mp], key=lambda z: (round(z.real, 10), z.imag))
        return np.array([float(v) for v in g]), res, evs, [str(mp.nstr(v, 22)) for v in g], g


def make_eta0_fn(xi: float = 1.0):
    pref = xi * C3 / (6.0 * math.pi ** 2)

    def fn(g: np.ndarray, a_idx: int):
        d = 1.0 + g[0]
        a = g[a_idx]
        eta = pref * a * a / (d ** 4)
        deta = np.zeros_like(g)
        deta[0] = -4.0 * eta / d
        deta[a_idx] = 2.0 * pref * a / (d ** 4)
        return eta, deta

    return fn


def make_eta0_mp(a_idx: int, xi: int = 1):
    def fn(g_mp):
        pref = mp.mpf(xi) * mp.mpf(C3) / (6 * mp.pi ** 2)
        d = mp.mpf(1) + g_mp[0]
        a = g_mp[a_idx]
        eta = pref * a * a / (d ** 4)
        deta = [mp.mpf(0)] * len(g_mp)
        deta[0] = -4 * eta / d
        deta[a_idx] = 2 * pref * a / (d ** 4)
        return eta, deta

    return fn


def check_boundedness_nf3(sys_obj: ExactTruncatedSystem, g: np.ndarray, top_deg: int, n_grid: int = 80) -> Dict:
    """Exact Autonne-Takagi/SVD reduction to real diagonal matrices on S^2 (I_1 = 1)."""
    top_terms = [(sys_obj.idx[nm], tup) for nm, deg, tup in sys_obj.basis if deg == top_deg]

    def invs_diag(r1, r2, r3):
        s1, s2, s3 = r1 * r1, r2 * r2, r3 * r3
        I1 = s1 + s2 + s3
        m = I1 / 3.0
        d1, d2, d3 = s1 - m, s2 - m, s3 - m
        return (I1, d1 * d1 + d2 * d2 + d3 * d3, d1 ** 3 + d2 ** 3 + d3 ** 3, 2.0 * r1 * r2 * r3)

    def v_top(th, ph):
        iv = invs_diag(math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th))
        return sum(g[ci] * (iv[0] ** t[0]) * (iv[1] ** t[1]) * (iv[2] ** t[2]) * (iv[3] ** t[3]) for ci, t in top_terms)

    best_v, best_a = 1e99, (0.0, 0.0)
    for it in range(n_grid + 1):
        th = math.pi * it / n_grid
        for ip in range(n_grid // 2 + 1):
            ph = 0.5 * math.pi * ip / (n_grid // 2)
            v = v_top(th, ph)
            if v < best_v:
                best_v, best_a = v, (th, ph)
    res = minimize(lambda x: v_top(x[0], x[1]), best_a, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-12})
    return {"bounded_from_below": bool(res.fun > 0), "V_top_min_on_S2": float(res.fun), "min_angles": [float(res.x[0]), float(res.x[1])]}


def continue_homotopy(
    g_start: np.ndarray,
    beta_jac_param: Callable[[np.ndarray, float], Tuple[np.ndarray, np.ndarray]],
    max_steps: int = 400,
    ds_max: float = 0.05,
    keep_full_history: bool = False,
    m2_min_fn: Callable[[float], float] | float = -0.99,
):
    g = g_start.copy()
    s = 0.0
    n = len(g)
    get_m2_min = m2_min_fn if callable(m2_min_fn) else (lambda _s: float(m2_min_fn))

    def dbeta_ds(gv, sv):
        eps = 1e-7
        sp_ = min(1.0, sv + eps)
        sm_ = max(0.0, sv - eps)
        bp, _ = beta_jac_param(gv, sp_)
        bm, _ = beta_jac_param(gv, sm_)
        return (bp - bm) / (sp_ - sm_)

    _, J0 = beta_jac_param(g, 0.0)
    dg_ds = np.linalg.solve(J0, -dbeta_ds(g, 0.0))
    t_vec = np.concatenate([dg_ds, [1.0]])
    t_vec /= np.linalg.norm(t_vec)
    ds = ds_max
    evs0 = np.linalg.eigvals(J0)
    history = [{"s": 0.0, "g": g.copy(), "evs": evs0}]
    max_s = 0.0
    turned_back = False

    for _ in range(max_steps):
        x_cur = np.concatenate([g, [s]])
        x_pred = x_cur + ds * t_vec
        if x_pred[-1] > 1.0:
            g_try = g + (1.0 - s) / max(abs(t_vec[-1]), 1e-6) * t_vec[:-1]
            sol = root(lambda z: beta_jac_param(z, 1.0)[0], g_try, jac=lambda z: beta_jac_param(z, 1.0)[1], method="hybr", tol=1e-12)
            b1, J1 = beta_jac_param(sol.x, 1.0)
            if np.all(np.isfinite(sol.x)) and float(np.max(np.abs(b1))) < 1e-9 and sol.x[0] > get_m2_min(1.0):
                history.append({"s": 1.0, "g": sol.x.copy(), "evs": np.linalg.eigvals(J1)})
                return {"reached_1": True, "max_s": 1.0, "turned_back": turned_back, "g_final": sol.x.copy(), "history": history}
            ds *= 0.5
            if ds < 1e-5:
                break
            continue

        def aug_res_jac(x):
            gv, sv = x[:-1], float(x[-1])
            if gv[0] <= get_m2_min(sv) - 0.009 or not np.all(np.isfinite(gv)):
                return np.ones(n + 1) * 1e6, np.eye(n + 1)
            bv, Jv = beta_jac_param(gv, sv)
            if not (np.all(np.isfinite(bv)) and np.all(np.isfinite(Jv))):
                return np.ones(n + 1) * 1e6, np.eye(n + 1)
            F = np.concatenate([bv, [float(np.dot(t_vec, x - x_pred))]])
            JF = np.zeros((n + 1, n + 1))
            JF[:n, :n] = Jv
            JF[:n, n] = dbeta_ds(gv, sv)
            JF[n, :] = t_vec
            return F, JF

        sol = root(lambda x: aug_res_jac(x)[0], x_pred, jac=lambda x: aug_res_jac(x)[1], method="hybr", tol=1e-11)
        x_new = sol.x
        F_new, JF_new = aug_res_jac(x_new)
        if not np.all(np.isfinite(x_new)) or float(np.max(np.abs(F_new))) > 1e-8 or x_new[0] <= get_m2_min(float(x_new[-1])) or np.max(np.abs(x_new[:-1])) > 100.0:
            ds *= 0.5
            if ds < 1e-5:
                break
            continue

        rhs = np.zeros(n + 1)
        rhs[-1] = 1.0
        t_new = np.linalg.solve(JF_new, rhs)
        t_new /= np.linalg.norm(t_new)
        if float(np.dot(t_new, t_vec)) < 0:
            t_new = -t_new
        if t_new[-1] < 0 and not turned_back:
            turned_back = True
        g, s, t_vec = x_new[:-1], float(x_new[-1]), t_new
        max_s = max(max_s, s)
        _, J_cur = beta_jac_param(g, s)
        history.append({"s": s, "g": g.copy(), "evs": np.linalg.eigvals(J_cur)})
        if s < -0.02:
            break
        ds = min(ds_max, ds * 1.15)
    return {"reached_1": False, "max_s": max_s, "turned_back": turned_back, "g_final": g.copy(), "history": history}


def make_smooth_reg(kind: str, n_quad: int):
    """Overflow-free smooth regulator threshold & eta quadrature (zero RuntimeWarnings)."""
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    t = 0.5 * (nodes + 1.0)
    wt = 0.5 * weights
    if kind == "exp":
        y = 4.0 * (t / (1.0 - t)) ** 2
        w = wt * (8.0 * t / (1.0 - t) ** 3)
        r = np.zeros_like(y); dr = np.zeros_like(y); d2r = np.zeros_like(y)
        sm = y < 1e-4
        md = (~sm) & (y <= 180.0)
        r[sm] = 1.0 - y[sm] / 2.0 + y[sm] ** 2 / 12.0
        dr[sm] = -0.5 + y[sm] / 6.0 - y[sm] ** 3 / 180.0
        d2r[sm] = 1.0 / 6.0 - y[sm] ** 2 / 60.0
        ym = y[md]; ey = np.exp(ym); em1 = np.expm1(ym)
        r[md] = ym / em1
        dr[md] = (em1 - ym * ey) / (em1 * em1)
        d2r[md] = ey * (ym * (ey + 1.0) - 2.0 * em1) / (em1 ** 3)
    elif kind == "exp_pow2":
        y = 2.0 * (t / (1.0 - t)) ** 2
        w = wt * (4.0 * t / (1.0 - t) ** 3)
        y2 = y * y
        r = np.zeros_like(y); dr = np.zeros_like(y); d2r = np.zeros_like(y)
        md = y2 <= 180.0
        ym = y[md]; y2m = y2[md]; ey = np.exp(y2m); em1 = np.expm1(y2m)
        r[md] = ym / em1
        dr[md] = (em1 - 2.0 * y2m * ey) / (em1 * em1)
        d2r[md] = 2.0 * ym * ey * (2.0 * y2m * (ey + 1.0) - 3.0 * em1) / (em1 ** 3)
    elif kind == "alg":
        y = 4.0 * (t / (1.0 - t)) ** 2
        w = wt * (8.0 * t / (1.0 - t) ** 3)
        r = 1.0 / y; dr = -1.0 / (y * y); d2r = 2.0 / (y ** 3)
    elif kind == "alg2":
        y = 3.0 * (t / (1.0 - t)) ** 2
        w = wt * (6.0 * t / (1.0 - t) ** 3)
        r = 1.0 / (y * y); dr = -2.0 / (y ** 3); d2r = 6.0 / (y ** 4)
    else:
        raise ValueError(kind)

    sqrt_y = np.sqrt(y); y32 = y * sqrt_y
    f0_num = 2.0 * r - 2.0 * y * dr; f1_num = r
    df0_num = -2.0 * y * d2r; df1_num = dr
    pref = 0.75 * w * sqrt_y

    def eval_L(m2: float, eta: float, max_k: int):
        # Index j in 0..max_k stores L_j = (3/4) int y^{1/2} tdr / (y + r + m2)^{j+1} dy,
        # matching Litim L_k = (1 - eta/5)/(1 + m2)^{k+1} and ExactTruncatedSystem.eval_beta_jac!
        G = 1.0 / (y + r + m2)
        tdr = f0_num - eta * f1_num
        ks = np.arange(1, max_k + 2)
        Gp = G[None, :] ** ks[:, None]
        L_k = (Gp * (tdr * pref)[None, :]).sum(axis=1)
        dL_m = -(ks[:, None] * (Gp * G[None, :]) * (tdr * pref)[None, :]).sum(axis=1)
        dL_e = -(Gp * (f1_num * pref)[None, :]).sum(axis=1)
        return L_k, dL_m, dL_e

    def eval_J0_J1(m2: float):
        G = 1.0 / (y + r + m2)
        dG = -(1.0 + dr) * G * G
        f0 = f0_num * G * G; f1 = f1_num * G * G
        df0 = df0_num * G * G + 2.0 * f0_num * G * dG
        df1 = df1_num * G * G + 2.0 * f1_num * G * dG
        return float(np.sum(w * y32 * df0 * dG)), float(np.sum(w * y32 * df1 * dG))

    return eval_L, eval_J0_J1, -float(np.min(y + r))


def verify_litim_eta_coeff():
    m1_sq, m2_sq, eta_val = 0.3, 0.7, 0.15
    c_ref = 1.0 / (6.0 * math.pi ** 2 * (1.0 + m1_sq) ** 2 * (1.0 + m2_sq) ** 2)
    ratios = {}
    for eps in [0.05, 0.01, 0.002, 0.001]:
        def sig(z):
            return 1.0 / (1.0 + np.exp(-np.clip(z, -500.0, 500.0)))
        def integrand(y):
            s = sig((1.0 - y) / eps)
            ds = -s * (1.0 - s) / eps
            d2s = s * (1.0 - s) * (1.0 - 2.0 * s) / (eps * eps)
            r = (1.0 - y) * s
            dr = -s + (1.0 - y) * ds
            d2r = -2.0 * ds + (1.0 - y) * d2s
            g1 = 1.0 / (y + r + m1_sq); g2 = 1.0 / (y + r + m2_sq)
            dg1 = -(1.0 + dr) * g1 * g1; dg2 = -(1.0 + dr) * g2 * g2
            tdr = (2.0 - eta_val) * r - 2.0 * y * dr
            dtdr = -eta_val * dr - 2.0 * y * d2r
            df1 = dtdr * g1 * g1 + 2.0 * tdr * g1 * dg1
            return (y ** 1.5) * df1 * dg2
        v1, _ = integrate.quad(integrand, max(0.0, 1.0 - 30 * eps), 1.0 + 30 * eps, epsabs=1e-13, epsrel=1e-11, limit=200)
        v2, _ = integrate.quad(integrand, 0.0, max(0.0, 1.0 - 30 * eps), epsabs=1e-13, epsrel=1e-11, limit=200)
        ratios[str(eps)] = float(((v1 + v2) / (6.0 * math.pi ** 2)) / c_ref)
    return ratios


def classify_o6(sys6: ExactTruncatedSystem, g: np.ndarray):
    b, J = sys6.eval_beta_jac(g)
    ev_full = sorted([complex(z) for z in np.linalg.eigvals(J)], key=lambda z: (z.real, z.imag))
    Jrr, Jrm, Jmr, Jmm = J[:5, :5], J[:5, 5:], J[5:, :5], J[5:, 5:]
    ev_mm = sorted([complex(z) for z in np.linalg.eigvals(Jmm)], key=lambda z: (z.real, z.imag))
    if np.linalg.matrix_rank(Jmm) == 4 and np.linalg.cond(Jmm) < 1e12:
        Jred = Jrr - Jrm @ np.linalg.solve(Jmm, Jmr)
        ev_red = sorted([complex(z) for z in np.linalg.eigvals(Jred)], key=lambda z: (z.real, z.imag))
        rd_red = int(sum(z.real < 0 for z in ev_red))
        cx_red = int(sum(abs(z.imag) > 1e-8 for z in ev_red))
        cond_mm = float(np.linalg.cond(Jmm))
        shift = float(np.linalg.norm(Jred - Jrr))
    else:
        ev_red, rd_red, cx_red, cond_mm, shift = [], -1, -1, float("inf"), float("nan")
    return {
        "g": g.tolist(), "res": float(np.max(np.abs(b))),
        "rd_red": rd_red, "cx_red": cx_red,
        "rd_full": int(sum(z.real < 0 for z in ev_full)),
        "cx_full": int(sum(abs(z.imag) > 1e-8 for z in ev_full)),
        "ev_red": [[z.real, z.imag] for z in ev_red],
        "ev_full": [[z.real, z.imag] for z in ev_full],
        "ev_mm": [[z.real, z.imag] for z in ev_mm],
        "cond_mm": cond_mm, "schur_shift_norm": shift,
    }


def main():
    t0 = time.time()
    out: Dict = {"meta": {"C3_exact": C3}}

    # 0. Verify O(Phi^6) vs bundled data/Nf_3.nb identically + Litim eta kernel check
    sys6 = ExactTruncatedSystem(DIR / "nf3_o6_exact.pkl")
    b_ref = frg_2404.load_nf_betas(3, src_dir=DIR / "data")
    syms6 = {nm: sp.Symbol(nm, real=True) for nm in sys6.names}
    for nm, deg, _ in sys6.basis:
        expr = (sp.Rational(deg, 2) - 3) * syms6[nm]
        for (k, tup), frac in sys6.loop_terms[nm].items():
            if frac == 0:
                continue
            mon = sp.Integer(1)
            for ci in tup:
                mon *= syms6[sys6.inv_names[ci]]
            expr += sp.Rational(frac.numerator, frac.denominator) * mon / (sp.pi ** 2 * (1 + syms6["M2"]) ** (k + 1))
        assert sp.cancel(expr - b_ref[nm]) == 0, f"Mismatch vs Nf_3.nb in {nm}"
    out["meta"]["nf3_nb_exact_match"] = True
    out["meta"]["litim_eta_coeff_smooth_step_ratios"] = verify_litim_eta_coeff()
    print(f"[{time.time()-t0:.1f}s] Exact Nf_3.nb match PASSED; Litim eta eps=1e-3 ratio={out['meta']['litim_eta_coeff_smooth_step_ratios']['0.001']:.8f}")

    # 1. Exhaustive O(Phi^6) LPA search (1000 starts) & 5D vs 9D audit
    a_idx6, b_idx6 = sys6.idx["A"], sys6.idx["B"]
    rng = np.random.default_rng(12345)
    fps6 = []
    def add_fp6(arr, g):
        if not np.all(np.isfinite(g)) or g[0] <= -0.99 or np.max(np.abs(g)) > 50.0:
            return
        if np.max(np.abs(g[:5])) < 1e-6:
            gc = np.zeros_like(g)
        else:
            gc = g.copy()
        if gc[a_idx6] > 1e-8 or (abs(gc[a_idx6]) <= 1e-8 and gc[b_idx6] > 1e-8):
            gc[a_idx6] = -gc[a_idx6]; gc[b_idx6] = -gc[b_idx6]
        if any(np.linalg.norm(gc - x) < 1e-5 for x in arr):
            return
        arr.append(gc)

    for s5 in [
        [-0.31496, 0.43763, 0, 0, 0], [-0.38262, 0.59725, -0.62042, 0, 0],
        [-0.01786, 0.091631, -0.14148, -0.11900, 0.39087],
        [-0.41126, 0.73099, -0.88199, -0.46585, -0.91131], [0, 0, 0, 0, 0],
    ]:
        sol = root(lambda x: sys6.eval_beta_jac(x)[0], s5 + [0.5, -0.5, 0.1, 1.0],
                   jac=lambda x: sys6.eval_beta_jac(x)[1], method="hybr", tol=1e-12)
        if np.max(np.abs(sys6.eval_beta_jac(sol.x)[0])) < 1e-10:
            add_fp6(fps6, sol.x)
    for i in range(1000):
        hi = (0.8, 2.5, 3.0, 0.5, 4.0, 3.0, 3.0, 2.0, 4.0) if i < 500 else (1.5, 5.0, 8.0, 6.0, 10.0, 8.0, 10.0, 8.0, 10.0)
        lo = (-0.85, -1.5, -3.0, -2.5, -4.0, -2.0, -3.0, -2.0, -3.0) if i < 500 else (-0.9, -4.0, -8.0, -6.0, -10.0, -8.0, -10.0, -8.0, -10.0)
        g0 = np.array([rng.uniform(l, h) for l, h in zip(lo, hi)])
        sol = root(lambda x: sys6.eval_beta_jac(x)[0], g0, jac=lambda x: sys6.eval_beta_jac(x)[1], method="hybr", tol=1e-11)
        if np.all(np.isfinite(sol.x)) and sol.x[0] > -0.99 and np.max(np.abs(sys6.eval_beta_jac(sol.x)[0])) < 1e-10:
            add_fp6(fps6, sol.x)

    fp6_info = []
    by_lbl = {}
    for idx, g in enumerate(fps6):
        inf = classify_o6(sys6, g)
        inf["boundedness"] = check_boundedness_nf3(sys6, g, 6)
        lbl = f"FP_{idx}"
        if np.max(np.abs(g)) < 1e-6: lbl = "Gaussian"
        elif abs(g[0] + 0.31496) < 1e-3 and abs(g[2]) < 1e-5: lbl = "O(18)"
        elif abs(g[0] + 0.38262) < 1e-3 and abs(g[3]) < 1e-5: lbl = "C~3_2"
        elif abs(g[0] + 0.01786) < 1e-3 and abs(g[3] + 0.11900) < 1e-3: lbl = "A3_4"
        elif abs(g[0] + 0.41126) < 1e-3 and abs(g[3] + 0.46585) < 1e-3: lbl = "A3_1*"
        elif abs(g[0] + 0.03242) < 1e-3 and abs(g[3] + 1.51808) < 1e-3: lbl = "FP_8"
        elif abs(g[0] - 0.37351) < 1e-3 and abs(g[3] + 4.06874) < 1e-3: lbl = "FP_10"
        inf["label"] = lbl
        fp6_info.append(inf)
        by_lbl[lbl] = g
    out["o6_lpa_fps"] = fp6_info

    # 50-digit mpmath polish for A3_1* LPA
    g_a3_lpa, r_mp, ev_mp, gs_mp, _ = sys6.polish_mp(by_lbl["A3_1*"], dps=50)
    out["a3_1star_o6_lpa_mp50"] = {"g_str": gs_mp, "res": r_mp, "ev_full": [[z.real, z.imag] for z in ev_mp]}
    print(f"[{time.time()-t0:.1f}s] O(Phi^6) LPA: {len(fp6_info)} distinct FPs; A3_1* mp50 res={r_mp:.2e}")

    # 2. O(Phi^6) LPA' (Phi = 0) homotopy + 1000-start search
    def bj_lpap6(g, xi):
        eta, deta = make_eta0_fn(xi)(g, a_idx6)
        return sys6.eval_beta_jac(g, eta=eta, deta_dg=deta)

    lpap_tracks = {}
    for inf in fp6_info:
        if abs(inf["g"][a_idx6]) < 1e-7:
            continue
        g0 = np.array(inf["g"])
        lbl = inf["label"]
        tr = continue_homotopy(g0, bj_lpap6, keep_full_history=(lbl == "A3_1*"))
        if tr["reached_1"]:
            gf = tr["g_final"]
            ef, def_ = make_eta0_fn(1.0)(gf, a_idx6)
            _, Jf = sys6.eval_beta_jac(gf, eta=ef, deta_dg=def_)
            evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
            Jrr, Jrm, Jmr, Jmm = Jf[:5, :5], Jf[:5, 5:], Jf[5:, :5], Jf[5:, 5:]
            evr = sorted([complex(z) for z in np.linalg.eigvals(Jrr - Jrm @ np.linalg.solve(Jmm, Jmr))], key=lambda z: (z.real, z.imag))
            lpap_tracks[lbl] = {
                "reached_1": True, "eta": float(ef), "g": gf.tolist(),
                "rd_full": int(sum(z.real < 0 for z in evf)), "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
                "rd_red": int(sum(z.real < 0 for z in evr)), "cx_red": int(sum(abs(z.imag) > 1e-7 for z in evr)),
                "ev_full": [[z.real, z.imag] for z in evf], "ev_red": [[z.real, z.imag] for z in evr],
                "boundedness": check_boundedness_nf3(sys6, gf, 6),
            }
            if lbl == "A3_1*":
                lpap_tracks["A3_1*_curve"] = [
                    {"xi": float(h["s"]), "m2": float(h["g"][0]), "A": float(h["g"][3]),
                     "eta": float(make_eta0_fn(h["s"])(h["g"], a_idx6)[0]),
                     "evs": sorted([[float(z.real), float(z.imag)] for z in h["evs"]])}
                    for h in tr["history"]
                ]
        else:
            lpap_tracks[lbl] = {"reached_1": False, "max_xi": float(tr["max_s"]), "turned_back": bool(tr["turned_back"])}
    out["o6_lpap_phi0_tracks"] = lpap_tracks

    # Fresh 1000-start search in LPA' (Phi=0)
    rng2 = np.random.default_rng(777)
    lpap_all = []
    for _ in range(1000):
        g0 = np.array([
            rng2.uniform(-0.85, 0.8), rng2.uniform(-2.0, 3.0), rng2.uniform(-4.0, 4.0),
            rng2.uniform(-3.0, 0.5), rng2.uniform(-5.0, 5.0),
            rng2.uniform(-3.0, 3.0), rng2.uniform(-4.0, 4.0), rng2.uniform(-3.0, 3.0), rng2.uniform(-4.0, 5.0),
        ])
        sol = root(lambda z: bj_lpap6(z, 1.0)[0], g0, jac=lambda z: bj_lpap6(z, 1.0)[1], method="hybr", tol=1e-11)
        gf = sol.x
        if not np.all(np.isfinite(gf)) or gf[0] <= -0.99 or np.max(np.abs(gf)) > 50.0:
            continue
        bf, Jf = bj_lpap6(gf, 1.0)
        if float(np.max(np.abs(bf))) > 1e-10:
            continue
        gc = np.zeros_like(gf) if np.max(np.abs(gf[:5])) < 1e-6 else gf.copy()
        if gc[a_idx6] > 1e-8 or (abs(gc[a_idx6]) <= 1e-8 and gc[b_idx6] > 1e-8):
            gc[a_idx6] = -gc[a_idx6]; gc[b_idx6] = -gc[b_idx6]
        if any(np.linalg.norm(gc - x["g"]) < 1e-5 for x in lpap_all):
            continue
        ef = float(make_eta0_fn(1.0)(gc, a_idx6)[0])
        evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
        Jrr, Jrm, Jmr, Jmm = Jf[:5, :5], Jf[:5, 5:], Jf[5:, :5], Jf[5:, 5:]
        if np.linalg.matrix_rank(Jmm) == 4 and np.linalg.cond(Jmm) < 1e12:
            evr = np.linalg.eigvals(Jrr - Jrm @ np.linalg.solve(Jmm, Jmr))
            rdr, cxr = int(sum(evr.real < 0)), int(sum(abs(evr.imag) > 1e-7))
        else:
            rdr, cxr = -1, -1
        lpap_all.append({
            "g": gc.tolist(), "eta": ef,
            "rd_full": int(sum(z.real < 0 for z in evf)), "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
            "rd_red": rdr, "cx_red": cxr, "ev_full": [[z.real, z.imag] for z in evf],
            "boundedness": check_boundedness_nf3(sys6, gc, 6),
        })
    out["o6_lpap_phi0_all_fps"] = lpap_all

    # 50-digit mpmath polish for A3_1* LPA' and LPAP_8 (the RD_full=1, eta=0.5581 FP)
    g_a3_lpap, r_lp, ev_lp, gs_lp, gmp_lp = sys6.polish_mp(lpap_tracks["A3_1*"]["g"], eta_fn_mp=make_eta0_mp(a_idx6, 1), dps=50)
    eta_lp_mp = float(make_eta0_mp(a_idx6, 1)(gmp_lp)[0])
    out["a3_1star_o6_lpap_mp50"] = {"g_str": gs_lp, "eta": str(mp.nstr(make_eta0_mp(a_idx6, 1)(gmp_lp)[0], 22)), "res": r_lp, "ev_full": [[z.real, z.imag] for z in ev_lp]}

    lpap8_g = np.array([x["g"] for x in lpap_all if x["rd_full"] == 1 and abs(x["eta"] - 0.5581) < 0.01][0])
    g_lp8, r_lp8, ev_lp8, gs_lp8, gmp_lp8 = sys6.polish_mp(lpap8_g, eta_fn_mp=make_eta0_mp(a_idx6, 1), dps=50)
    tr_lp8_rev = continue_homotopy(g_lp8, lambda g, s: bj_lpap6(g, 1.0 - s))
    out["lpap8_audit"] = {
        "g_str_mp50": gs_lp8, "eta": str(mp.nstr(make_eta0_mp(a_idx6, 1)(gmp_lp8)[0], 22)), "res_mp50": r_lp8,
        "ev_full": [[z.real, z.imag] for z in ev_lp8],
        "back_to_lpa_reached": tr_lp8_rev["reached_1"],
        "min_xi": float(1.0 - tr_lp8_rev["max_s"]), "turned_back": bool(tr_lp8_rev["turned_back"]),
    }
    print(f"[{time.time()-t0:.1f}s] O(Phi^6) LPA'(Phi=0): {len(lpap_all)} FPs; A3_1* eta={eta_lp_mp:.6f} (res={r_lp:.2e}); LPAP_8 min_xi={out['lpap8_audit']['min_xi']:.5f}")

    # 3. O(Phi^6) LPA' at nontrivial minimum Phi = sigma_0 * T_0 (fast exact polynomial roots!)
    with open(DIR / "nf3_eta_sigma_o6.pkl", "rb") as f:
        ed = pickle.load(f)
    sig_sym = sp.Symbol("sig", real=True)
    syms_l = [sp.Symbol(nm, real=True) for nm in sys6.names]
    all_v = syms_l + [sig_sym]
    f_V0 = sp.lambdify(all_v, ed["V0"], "numpy")
    f_dV = sp.lambdify(all_v, ed["dV0_dsig"], "numpy")
    dV_poly = sp.Poly(sp.expand(ed["dV0_dsig"]), sig_sym)
    dV_coeffs_fns = [sp.lambdify(syms_l, dV_poly.coeff_monomial(sig_sym ** p), "numpy") for p in range(dV_poly.degree(), -1, -1)]
    f_m = {r: sp.lambdify(all_v, ed["masses"][r], "numpy") for r in ["s0", "s8", "p0", "p8"]}
    f_num = {r: {pair: sp.lambdify(all_v, ex, "numpy") for pair, ex in ed["eta_sums"][r].items()} for r in ["s0", "s8", "p0", "p8"]}
    pref_eta = 1.0 / (6.0 * math.pi ** 2)

    def find_sigma0(g):
        cs = np.array([float(fn(*g)) for fn in dV_coeffs_fns])
        rts = np.roots(cs)
        real_pos = [float(z.real) for z in rts if abs(z.imag) < 1e-9 and z.real > 1e-8]
        best_s, best_v = 0.0, 0.0
        for r_ in real_pos:
            v_ = float(f_V0(*g, r_))
            if v_ < best_v:
                best_v, best_s = v_, r_
        return best_s

    def eval_etas_sig(g, sv):
        ms = {r: float(f_m[r](*g, sv)) for r in ["s0", "s8", "p0", "p8"]}
        ets = {}
        for r in ["s0", "s8", "p0", "p8"]:
            s_ = 0.0
            for (ra, rb), fn in f_num[r].items():
                da, db = 1.0 + ms[ra], 1.0 + ms[rb]
                if da <= 0 or db <= 0:
                    return ms, {rr: float("nan") for rr in ["s0", "s8", "p0", "p8"]}
                s_ += float(fn(*g, sv)) / (da * da * db * db)
            ets[r] = pref_eta * s_
        return ms, ets

    s0_lpa = find_sigma0(g_a3_lpa)
    ms0, ets0 = eval_etas_sig(g_a3_lpa, s0_lpa)
    _, ep_ = eval_etas_sig(g_a3_lpa, 1e-6)
    _, em_ = eval_etas_sig(g_a3_lpa, -1e-6)
    deta_ds = {r: (ep_[r] - em_[r]) / 2e-6 for r in ["s0", "s8", "p0", "p8"]}
    sig_out = {
        "at_A3_1*_LPA": {
            "sigma0": s0_lpa, "V0_min": float(f_V0(*g_a3_lpa, s0_lpa)), "masses": ms0, "etas": ets0,
            "eta_avg": float((ets0["s0"] + ets0["p0"] + 8 * ets0["s8"] + 8 * ets0["p8"]) / 18.0),
            "deta_dsig_at_0": deta_ds,
            "z_det_ratio_check": float((deta_ds["s0"] - deta_ds["p0"]) / (deta_ds["s8"] - deta_ds["p8"])),
            "est_delta_Z_s0_at_sigma0": float(-deta_ds["s0"] * s0_lpa),
        }
    }
    for conv in ["p8", "s0", "p0", "s8", "avg"]:
        def bj_sig(g, xi):
            ms, ets = eval_etas_sig(g, find_sigma0(g))
            if any(not math.isfinite(v) for v in ets.values()):
                return np.ones(sys6.n) * 1e6, np.eye(sys6.n)
            pick = lambda e: (e["s0"] + e["p0"] + 8 * e["s8"] + 8 * e["p8"]) / 18.0 if conv == "avg" else e[conv]
            eta = xi * pick(ets)
            deta = np.zeros(sys6.n)
            h = 1e-6
            for j in range(sys6.n):
                gp = g.copy(); gp[j] += h; gm = g.copy(); gm[j] -= h
                _, ep = eval_etas_sig(gp, find_sigma0(gp))
                _, em = eval_etas_sig(gm, find_sigma0(gm))
                if any(not math.isfinite(v) for v in ep.values()) or any(not math.isfinite(v) for v in em.values()):
                    return np.ones(sys6.n) * 1e6, np.eye(sys6.n)
                deta[j] = xi * (pick(ep) - pick(em)) / (2.0 * h)
            return sys6.eval_beta_jac(g, eta=eta, deta_dg=deta)

        g_cur = g_a3_lpa.copy(); ok = True; max_xi = 0.0
        for xi in np.linspace(0.0, 1.0, 26)[1:]:
            sol = root(lambda z: bj_sig(z, xi)[0], g_cur, jac=lambda z: bj_sig(z, xi)[1], method="hybr", tol=1e-10)
            if not np.all(np.isfinite(sol.x)) or sol.x[0] <= -0.99 or np.max(np.abs(bj_sig(sol.x, xi)[0])) > 1e-7:
                ok = False; break
            g_cur = sol.x; max_xi = float(xi)
        if ok:
            _, Jf = bj_sig(g_cur, 1.0)
            s0f = find_sigma0(g_cur); msf, etsf = eval_etas_sig(g_cur, s0f)
            ef = (etsf["s0"] + etsf["p0"] + 8 * etsf["s8"] + 8 * etsf["p8"]) / 18.0 if conv == "avg" else etsf[conv]
            evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
            sig_out[conv] = {
                "reached_1": True, "sigma0": s0f, "eta": float(ef), "masses": msf, "etas_all": etsf,
                "g": g_cur.tolist(), "rd_full": int(sum(z.real < 0 for z in evf)),
                "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
                "ev_full": [[z.real, z.imag] for z in evf],
                "boundedness": check_boundedness_nf3(sys6, g_cur, 6),
            }
        else:
            sig_out[conv] = {"reached_1": False, "max_xi": max_xi}
    out["lpap_sigma0"] = sig_out
    print(f"[{time.time()-t0:.1f}s] LPA'@sigma0 done (sigma0={s0_lpa:.5f}, z_det_ratio={sig_out['at_A3_1*_LPA']['z_det_ratio_check']:.6f})")

    # 4. Smooth regulators (exp, exp_pow2, alg, alg2) with quadrature convergence (80,120,220,360,500)
    # Note: Litim has a hard pole at m2=-1, so for {exp_pow2, alg, alg2} (whose poles lie below -1.5),
    # we continue from the smooth `exp` solution (pole at -1) via pseudo-arclength continuation!
    # Also run explicit scipy.integrate.quad cross-check for alg L_1(m2=-0.3, eta=0).
    eL_alg_chk, _, _ = make_smooth_reg("alg", 220)
    L_alg_chk = float(eL_alg_chk(-0.3, 0.0, 6)[0][1])
    q_alg_chk, _ = integrate.quad(lambda y: 3.0 * y ** (-0.5) / (y + 1.0 / y - 0.3) ** 2, 0.0, np.inf, epsabs=1e-13, epsrel=1e-12)
    assert abs(L_alg_chk - q_alg_chk) / q_alg_chk < 1e-11
    out["meta"]["smooth_quad_check_alg_L1_m03"] = {"eval_L1": L_alg_chk, "quad": float(q_alg_chk), "rel_err": float(abs(L_alg_chk - q_alg_chk) / q_alg_chk)}

    reg_out = {}
    exp_sols = {}
    for kind in ["exp", "exp_pow2", "alg", "alg2"]:
        L_by_n = {}
        for nq in [80, 120, 220, 360, 500]:
            eL, eJ, mpole = make_smooth_reg(kind, nq)
            L_by_n[nq] = (eL(0.0, 0.1, 6)[0], eJ(0.0))
        qconv = {f"{a}_vs_{b}": float(np.max(np.abs(L_by_n[a][0] - L_by_n[b][0]))) for a, b in [(80, 120), (120, 220), (220, 360), (360, 500)]}
        eL, eJ, mpole = make_smooth_reg(kind, 220)
        eL360, _, _ = make_smooth_reg(kind, 360)
        eL500, _, _ = make_smooth_reg(kind, 500)
        eL_src, eJ_src, mp_src = make_smooth_reg("exp", 220)
        kout = {"m2_pole": mpole, "quad_conv": qconv}
        for mode, use_lpap in [("LPA", False), ("LPA'_Phi0", True)]:
            if kind == "exp":
                g0 = g_a3_lpa if not use_lpap else g_a3_lpap
                mp_lim = max(-0.99, mpole + 0.02)
                def bj_r(g, s):
                    m2, a = float(g[0]), float(g[a_idx6])
                    if (s < 1.0 and m2 <= -0.999) or (m2 <= mpole + 0.02):
                        return np.ones(sys6.n) * 1e6, np.eye(sys6.n)
                    ks = np.arange(1, sys6.max_k + 2); d = 1.0 + m2
                    if use_lpap:
                        J0, J1 = eJ(m2); S = C3 * a * a / (6.0 * math.pi ** 2)
                        eta = (1.0 - s) * (S / (d ** 4) if s < 1.0 else 0.0) + s * (S * J0 / (1.0 + S * J1))
                    else:
                        eta = 0.0
                    fe = 1.0 - 0.2 * eta
                    L_li = fe * (d ** (-ks)) if s < 1.0 else np.zeros_like(ks, dtype=float)
                    dLm_li = -ks * fe * (d ** (-(ks + 1))) if s < 1.0 else np.zeros_like(ks, dtype=float)
                    dLe_li = -0.2 * (d ** (-ks)) if s < 1.0 else np.zeros_like(ks, dtype=float)
                    L_sm, dLm_sm, dLe_sm = eL(m2, eta, sys6.max_k)
                    L = (1.0 - s) * L_li + s * L_sm
                    dLm = (1.0 - s) * dLm_li + s * dLm_sm
                    dLe = (1.0 - s) * dLe_li + s * dLe_sm
                    if use_lpap:
                        deta = np.zeros(sys6.n); eps = 1e-7
                        for jj in (0, a_idx6):
                            gp = g.copy(); gp[jj] += eps; gm = g.copy(); gm[jj] -= eps
                            J0p, J1p = eJ(float(gp[0])); Sp = C3 * gp[a_idx6] ** 2 / (6.0 * math.pi ** 2)
                            ep = (1.0 - s) * (Sp / ((1.0 + gp[0]) ** 4) if s < 1.0 else 0.0) + s * (Sp * J0p / (1.0 + Sp * J1p))
                            J0m, J1m = eJ(float(gm[0])); Sm = C3 * gm[a_idx6] ** 2 / (6.0 * math.pi ** 2)
                            em = (1.0 - s) * (Sm / ((1.0 + gm[0]) ** 4) if s < 1.0 else 0.0) + s * (Sm * J0m / (1.0 + Sm * J1m))
                            deta[jj] = (ep - em) / (2.0 * eps)
                        return sys6.eval_beta_jac(g, eta=eta, deta_dg=deta, L_vals=L, dL_dm2=dLm, dL_deta=dLe)
                    return sys6.eval_beta_jac(g, eta=0.0, L_vals=L, dL_dm2=dLm, dL_deta=dLe)
                tr = continue_homotopy(g0, bj_r, m2_min_fn=mp_lim, ds_max=0.04)
            else:
                g0 = exp_sols[mode]
                mp_both = max(mpole, mp_src)
                def bj_r(g, s):
                    m2, a = float(g[0]), float(g[a_idx6])
                    if m2 <= mp_both + 0.02:
                        return np.ones(sys6.n) * 1e6, np.eye(sys6.n)
                    if use_lpap:
                        J0s, J1s = eJ_src(m2); J0d, J1d = eJ(m2)
                        S = C3 * a * a / (6.0 * math.pi ** 2)
                        eta = (1.0 - s) * (S * J0s / (1.0 + S * J1s)) + s * (S * J0d / (1.0 + S * J1d))
                    else:
                        eta = 0.0
                    Ls, dLms, dLes = eL_src(m2, eta, sys6.max_k)
                    Ld, dLmd, dLed = eL(m2, eta, sys6.max_k)
                    L = (1.0 - s) * Ls + s * Ld
                    dLm = (1.0 - s) * dLms + s * dLmd
                    dLe = (1.0 - s) * dLes + s * dLed
                    if use_lpap:
                        deta = np.zeros(sys6.n); eps = 1e-7
                        for jj in (0, a_idx6):
                            gp = g.copy(); gp[jj] += eps; gm = g.copy(); gm[jj] -= eps
                            Sp = C3 * gp[a_idx6] ** 2 / (6.0 * math.pi ** 2); Sm = C3 * gm[a_idx6] ** 2 / (6.0 * math.pi ** 2)
                            j0sp, j1sp = eJ_src(float(gp[0])); j0dp, j1dp = eJ(float(gp[0]))
                            j0sm, j1sm = eJ_src(float(gm[0])); j0dm, j1dm = eJ(float(gm[0]))
                            ep = (1.0 - s) * (Sp * j0sp / (1.0 + Sp * j1sp)) + s * (Sp * j0dp / (1.0 + Sp * j1dp))
                            em = (1.0 - s) * (Sm * j0sm / (1.0 + Sm * j1sm)) + s * (Sm * j0dm / (1.0 + Sm * j1dm))
                            deta[jj] = (ep - em) / (2.0 * eps)
                        return sys6.eval_beta_jac(g, eta=eta, deta_dg=deta, L_vals=L, dL_dm2=dLm, dL_deta=dLe)
                    return sys6.eval_beta_jac(g, eta=0.0, L_vals=L, dL_dm2=dLm, dL_deta=dLe)
                tr = continue_homotopy(g0, bj_r, m2_min_fn=mp_both + 0.02, ds_max=0.04)

            if tr["reached_1"]:
                g_cur = tr["g_final"]
                if kind == "exp":
                    exp_sols[mode] = g_cur.copy()
                _, Jf = bj_r(g_cur, 1.0)
                evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
                Jrr, Jrm, Jmr, Jmm = Jf[:5, :5], Jf[:5, 5:], Jf[5:, :5], Jf[5:, 5:]
                evr = np.linalg.eigvals(Jrr - Jrm @ np.linalg.solve(Jmm, Jmr))
                eta_v = 0.0
                if use_lpap:
                    J0, J1 = eJ(float(g_cur[0])); S = C3 * g_cur[a_idx6] ** 2 / (6.0 * math.pi ** 2)
                    eta_v = float(S * J0 / (1.0 + S * J1))
                L360, _, _ = eL360(float(g_cur[0]), eta_v, sys6.max_k)
                L500, _, _ = eL500(float(g_cur[0]), eta_v, sys6.max_k)
                res_360 = float(np.max(np.abs(sys6.eval_beta_jac(g_cur, eta=eta_v, L_vals=L360, dL_dm2=np.zeros_like(L360), dL_deta=np.zeros_like(L360))[0])))
                res_500 = float(np.max(np.abs(sys6.eval_beta_jac(g_cur, eta=eta_v, L_vals=L500, dL_dm2=np.zeros_like(L500), dL_deta=np.zeros_like(L500))[0])))
                kout[mode] = {
                    "reached_1": True, "eta": eta_v, "g": g_cur.tolist(),
                    "rd_full": int(sum(z.real < 0 for z in evf)), "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
                    "rd_red": int(sum(evr.real < 0)), "cx_red": int(sum(abs(evr.imag) > 1e-7)),
                    "ev_full": [[z.real, z.imag] for z in evf],
                    "ev_red": sorted([[float(z.real), float(z.imag)] for z in evr]),
                    "boundedness": check_boundedness_nf3(sys6, g_cur, 6),
                    "res_at_nquad360": res_360, "res_at_nquad500": res_500,
                }
            else:
                kout[mode] = {"reached_1": False, "max_s": float(tr["max_s"]), "turned_back": bool(tr["turned_back"]), "m2_at_stop": float(tr["g_final"][0])}
        reg_out[kind] = kout
    out["smooth_regulators"] = reg_out
    print(f"[{time.time()-t0:.1f}s] Smooth regulators done (zero warnings!)")

    # 5. O(Phi^8) (16 couplings) & O(Phi^10) (27 couplings) + saddle-node merger proof + controls
    ho_out = {}
    for order, fname in [(8, "nf3_o8_exact.pkl"), (10, "nf3_o10_exact.pkl")]:
        sys_h = ExactTruncatedSystem(DIR / fname)
        new_mask = np.array([1.0 if deg <= 6 else 0.0 for deg in sys_h.degs])
        a_idx_h = sys_h.idx["A"]

        def make_bj_h(use_lpap: bool):
            def bj(g, s):
                eta, deta = (make_eta0_fn(1.0)(g, a_idx_h) if use_lpap else (0.0, None))
                b, J = sys_h.eval_beta_jac(g, eta=eta, deta_dg=deta)
                d_eff = (0.5 * sys_h.degs - 3.0) + 0.5 * sys_h.degs * eta
                w = new_mask + (1.0 - new_mask) * s
                b_o = d_eff * g + w * (b - d_eff * g)
                J_o = np.diag(d_eff) + w[:, None] * (J - np.diag(d_eff))
                if use_lpap and deta is not None:
                    J_o = J_o + np.outer((1.0 - w) * 0.5 * sys_h.degs * g, deta)
                return b_o, J_o
            return bj

        r_ord = {}
        for lbl, g6, use_lpap in [
            ("O(18)", by_lbl["O(18)"], False),
            ("C~3_2", by_lbl["C~3_2"], False),
            ("FP_8", by_lbl["FP_8"], False),
            ("A3_1*", g_a3_lpa, False),
            ("A3_1*_LPAP", g_a3_lpap, True),
            ("LPAP_8", g_lp8, True),
        ]:
            g0 = np.zeros(sys_h.n)
            for nm in sys6.names:
                g0[sys_h.idx[nm]] = g6[sys6.idx[nm]]
            tr = continue_homotopy(g0, make_bj_h(use_lpap), ds_max=0.05)
            if tr["reached_1"]:
                gf = tr["g_final"]
                eta, deta = (make_eta0_fn(1.0)(gf, a_idx_h) if use_lpap else (0.0, None))
                _, Jf = sys_h.eval_beta_jac(gf, eta=eta, deta_dg=deta)
                evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
                r_ord[lbl] = {
                    "reached_1": True, "eta": float(eta), "g": gf.tolist(), "names": sys_h.names,
                    "rd_full": int(sum(z.real < 0 for z in evf)), "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
                    "ev_full": [[z.real, z.imag] for z in evf],
                    "boundedness": check_boundedness_nf3(sys_h, gf, order, n_grid=60),
                }
            else:
                h_max = max(tr["history"], key=lambda h: h["s"])
                h_end = tr["history"][-1]
                ev_min = min(h_max["evs"], key=lambda z: abs(z))
                rec = {
                    "reached_1": False, "max_s": float(tr["max_s"]), "turned_back": bool(tr["turned_back"]),
                    "s_end": float(h_end["s"]), "g_at_max_s": h_max["g"].tolist(), "g_end": h_end["g"].tolist(),
                    "ev_closest_zero_at_max_s": [float(ev_min.real), float(ev_min.imag)],
                }
                if lbl in ("A3_1*", "A3_1*_LPAP", "FP_8"):
                    rec["arch_curve"] = [
                        {"s": float(h["s"]), "m2": float(h["g"][0]), "g2": float(h["g"][2]),
                         "min_re_ev": float(min(z.real for z in h["evs"])),
                         "min_abs_re_ev": float(min(abs(z.real) for z in h["evs"]))}
                        for h in tr["history"]
                    ]
                r_ord[lbl] = rec

        if order == 8:
            # Record exact saddle-node merger distance between A3_1* and FP_8
            r_ord["saddle_node_merger_check"] = {
                "sc_diff": abs(r_ord["A3_1*"]["max_s"] - r_ord["FP_8"]["max_s"]),
                "g_max_dist": float(np.linalg.norm(np.array(r_ord["A3_1*"]["g_at_max_s"]) - np.array(r_ord["FP_8"]["g_at_max_s"]))),
                "g_end_A3_1*_to_FP_8_dist": float(np.linalg.norm(np.array(r_ord["A3_1*"]["g_end"][:9]) - by_lbl["FP_8"])),
                "g_end_FP_8_to_A3_1*_dist": float(np.linalg.norm(np.array(r_ord["FP_8"]["g_end"][:9]) - g_a3_lpa)),
            }
            # Isolate deg-7 vs deg-8
            for tag, allow in [("only_deg7", {7}), ("only_deg8", {8})]:
                mask_d = np.array([1.0 if (deg <= 6 or deg not in allow) else 0.0 for deg in sys_h.degs])
                def bj_d(g, s):
                    b, J = sys_h.eval_beta_jac(g)
                    de = 0.5 * sys_h.degs - 3.0
                    w = mask_d + (1.0 - mask_d) * s
                    return de * g + w * (b - de * g), np.diag(de) + w[:, None] * (J - np.diag(de))
                g0 = np.zeros(sys_h.n)
                for nm in sys6.names:
                    g0[sys_h.idx[nm]] = g_a3_lpa[sys6.idx[nm]]
                trd = continue_homotopy(g0, bj_d)
                r_ord[f"A3_1*_{tag}"] = {"reached_1": trd["reached_1"], "max_s": float(trd["max_s"]), "turned_back": bool(trd["turned_back"])}

            # Direct 400-start search in O(Phi^8) LPA & LPA' (Phi=0)
            for mode, use_lpap, ref6 in [("LPA", False, g_a3_lpa), ("LPA'_Phi0", True, g_a3_lpap)]:
                rng_h = np.random.default_rng(2026 if not use_lpap else 2027)
                base = np.zeros(sys_h.n)
                for nm in sys6.names:
                    base[sys_h.idx[nm]] = ref6[sys6.idx[nm]]
                fh = []
                for tr_i in range(400):
                    sc = 0.3 if tr_i < 150 else (1.0 if tr_i < 300 else 2.5)
                    g0 = base + rng_h.normal(0.0, sc, size=sys_h.n)
                    g0[0] = np.clip(g0[0], -0.88, 0.5)
                    def bj1(g):
                        eta, deta = (make_eta0_fn(1.0)(g, a_idx_h) if use_lpap else (0.0, None))
                        return sys_h.eval_beta_jac(g, eta=eta, deta_dg=deta)
                    sol = root(lambda z: bj1(z)[0], g0, jac=lambda z: bj1(z)[1], method="hybr", tol=1e-11)
                    gf = sol.x
                    if not np.all(np.isfinite(gf)) or gf[0] <= -0.99 or np.max(np.abs(gf)) > 100.0:
                        continue
                    bf, Jf = bj1(gf)
                    if float(np.max(np.abs(bf))) > 1e-9 or np.max(np.abs(gf[:5])) < 1e-5:
                        continue
                    gc = gf.copy()
                    if gc[a_idx_h] > 1e-8 or (abs(gc[a_idx_h]) <= 1e-8 and gc[sys_h.idx["B"]] > 1e-8):
                        for nm, _, (_, _, _, ad) in sys_h.basis:
                            if ad % 2 == 1:
                                gc[sys_h.idx[nm]] = -gc[sys_h.idx[nm]]
                    if any(np.linalg.norm(gc - x["g"]) < 1e-4 for x in fh):
                        continue
                    evf = sorted([complex(z) for z in np.linalg.eigvals(Jf)], key=lambda z: (z.real, z.imag))
                    bnd = check_boundedness_nf3(sys_h, gc, 8, n_grid=40)
                    fh.append({
                        "g": gc.tolist(), "dist6": float(np.linalg.norm(gc[:9] - base[:9])),
                        "eta": float(make_eta0_fn(1.0)(gc, a_idx_h)[0]) if use_lpap else 0.0,
                        "rd_full": int(sum(z.real < 0 for z in evf)), "cx_full": int(sum(abs(z.imag) > 1e-7 for z in evf)),
                        "V8_min": bnd["V_top_min_on_S2"],
                    })
                fh.sort(key=lambda x: x["dist6"])
                r_ord[f"direct_search_{mode}_count"] = len(fh)
                r_ord[f"direct_search_{mode}_closest5"] = fh[:5]
        ho_out[f"O{order}"] = r_ord
        print(f"[{time.time()-t0:.1f}s] O(Phi^{order}) audit complete")
    out["higher_order_audit"] = ho_out

    # 6. Direct RK45 RG-flow spiral verification at A3_1* (O(Phi^6) LPA)
    _, J = sys6.eval_beta_jac(g_a3_lpa)
    evals, evecs = np.linalg.eig(J)
    idx_cx = [i for i, z in enumerate(evals) if z.real < 0 and abs(z.imag) > 1e-6]
    lam = evals[idx_cx[0]]
    u = np.real(evecs[:, idx_cx[0]]); u /= np.linalg.norm(u)
    T_per = 2.0 * math.pi / abs(lam.imag)
    tau_end = 2.0 * T_per
    eps0 = 1e-6
    sol_sp = solve_ivp(lambda tau, g: -sys6.eval_beta_jac(g)[0], (0.0, tau_end), g_a3_lpa + eps0 * u,
                       method="RK45", rtol=1e-12, atol=1e-14, max_step=0.02)
    amp_ratio = float(np.linalg.norm(sol_sp.y[:, -1] - g_a3_lpa) / eps0)
    pred_ratio = math.exp(-lam.real * tau_end)

    # Adiabatic-surface failure test (start on 5D irrelevant mode 12.721+2.363i!)
    Jrr, Jrm, Jmr, Jmm = J[:5, :5], J[:5, 5:], J[5:, :5], J[5:, 5:]
    evr, evcr = np.linalg.eig(Jrr - Jrm @ np.linalg.solve(Jmm, Jmr))
    ir_i = [i for i, z in enumerate(evr) if z.real > 0 and abs(z.imag) > 1e-6][0]
    du5 = np.real(evcr[:, ir_i]); du5 /= np.linalg.norm(du5)
    dm4 = -np.linalg.solve(Jmm, Jmr @ du5)
    sol_ad = solve_ivp(lambda tau, g: -sys6.eval_beta_jac(g)[0], (0.0, 12.0),
                       g_a3_lpa + 1e-5 * np.concatenate([du5, dm4]), method="RK45", rtol=1e-11, atol=1e-13, max_step=0.05)
    L_ev = np.linalg.inv(evecs)
    amp_ad = np.abs(L_ev[idx_cx[0]] @ (sol_ad.y - g_a3_lpa[:, None]))
    # Store compact trajectory for plotting (m2, g2, proj_u, proj_w)
    w_vec = np.imag(evecs[:, idx_cx[0]]); w_vec /= np.linalg.norm(w_vec)
    # Gram-Schmidt for clean 2D plane coords
    w_vec = w_vec - np.dot(w_vec, u) * u; w_vec /= np.linalg.norm(w_vec)
    dg_sp = sol_sp.y - g_a3_lpa[:, None]
    out["spiral_rk4"] = {
        "omega_cx_rel": [float(lam.real), float(abs(lam.imag))],
        "period_dt": float(T_per),
        "growth_per_period": float(math.exp(-lam.real * T_per)),
        "rk45_2per_amp_ratio": amp_ratio,
        "linear_pred_2per": float(pred_ratio),
        "rel_err_2per": float(abs(amp_ratio - pred_ratio) / pred_ratio),
        "adiabatic_seed_ev5d": [float(evr[ir_i].real), float(evr[ir_i].imag)],
        "adiabatic_proj_tau0": float(amp_ad[0]),
        "adiabatic_proj_tau12": float(amp_ad[-1]),
        "spiral_trace": {
            "tau": sol_sp.t[::4].tolist(),
            "c_u": (u @ dg_sp[:, ::4] / eps0).tolist(),
            "c_w": (w_vec @ dg_sp[:, ::4] / eps0).tolist(),
        },
        "adiabatic_trace": {
            "tau": sol_ad.t[::4].tolist(),
            "amp_rel_cx": amp_ad[::4].tolist(),
        },
    }

    with open(DIR / "results_pc005355.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"[{time.time()-t0:.1f}s] ALL DONE! Saved {DIR / 'results_pc005355.json'}")


if __name__ == "__main__":
    main()
