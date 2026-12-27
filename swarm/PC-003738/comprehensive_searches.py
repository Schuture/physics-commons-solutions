#!/usr/bin/env python3
"""Comprehensive multi-start Sobol fixed-point searches for PC-003738 (Nf = 3, 4),
explicitly testing known-point recovery and covering:
  1. O(Phi^6) Litim LPA          (Nf = 3, 4; 2048 starts/Nf: 1024 moderate + 1024 wide)
  2. O(Phi^6) Litim LPA'(zero)   (Nf = 3;    1024 starts:     512 moderate +  512 wide)
  3. O(Phi^6) Litim LPA'(min)    (Nf = 3, 4; 1024 starts/Nf:  512 moderate +  512 wide,
                                  fixing the broken Z2 sign-flip at fixed +sigma0 T0)
  4. O(Phi^6) Smooth-exp LPA     (Nf = 3, 4;  512 starts/Nf:  256 moderate +  256 wide)
  5. O(Phi^8) Litim LPA (FULL 16D incl. all axial-breaking couplings!)
                                 (Nf = 3, 4; 1024 starts/Nf:  256 small-hi + 512 mod + 256 wide)
  6. O(Phi^8) Litim LPA'(min) & LPA'(zero) (FULL 16D incl. all axial-breaking couplings!)
                                 (Nf = 3, 4;  256 starts/Nf for min + 256 starts Nf=3 zero)

Every nontrivial fixed point is polished directly against JetFRG, audited in full coupling
space (RD_full, block-triangular RD_af/RD_an when U(1)_A-restored, global top-degree
boundedness V_top_min on I_1 = 1), and checked against all previously known fixed points.

Supports --only <task> to run individual tasks or run all sequentially; outputs
comprehensive_searches.json (merging partial results safely if run in stages).
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import brentq, root
from scipy.stats import qmc

import frg_2404 as f24
from eta_engine import derive_eta_formulas
from jet_frg import JetFRG
from run_parts2345 import KEY_TO_JET, fmt_ev, solve_fp_homotopy, v_top_min
from smooth_reg_engine import T_exp

OUT = Path(__file__).resolve().parent


class FastJet:
    """Exact batched NumPy evaluator for JetFRG (Litim and smooth-exp regulators).
    Uses the exact same ray maps and Hessian coefficient tensors as JetFRG, verified
    to match JetFRG.eval_betas to < 1e-12 relative error.
    """

    def __init__(self, jf: JetFRG):
        self.jf = jf
        self.n_coup = jf.n_coup
        self.m2_idx = jf.m2_idx
        self.degs = jf.degs
        self.deg_groups = []
        for deg, dm in jf.deg_maps.items():
            idxs = dm["idxs"]
            A_inv = dm["A_inv"]
            n_rays = len(dm["rays"])
            by_s = {}
            for ri, b_list in enumerate(dm["rays"]):
                for s, mult, by_k in b_list:
                    by_s.setdefault(s, []).append((ri, mult, by_k))
            s_batches = []
            for s, items in by_s.items():
                nb = len(items)
                ray_ids = np.array([it[0] for it in items], dtype=int)
                mults = np.array([it[1] for it in items], dtype=float)
                ks = sorted({k for it in items for k in it[2].keys() if k <= deg})
                k_tensors = {}
                for k in ks:
                    js = sorted({j for it in items for (j, _) in it[2].get(k, [])})
                    T = np.zeros((nb, s, s, len(js)), dtype=float)
                    jpos = {j: p for p, j in enumerate(js)}
                    for bi, (_, _, by_k) in enumerate(items):
                        for j, Tj in by_k.get(k, []):
                            T[bi, :, :, jpos[j]] = Tj
                    k_tensors[k] = (np.array(js, dtype=int), T.reshape(nb * s * s, len(js)))
                eye_b = np.broadcast_to(np.eye(s), (nb, s, s)).copy()
                s_batches.append((s, nb, ray_ids, mults, k_tensors, eye_b))
            self.deg_groups.append((deg, idxs, A_inv, n_rays, s_batches))

    def eval_betas(self, g, eta=0.0, regulator="litim", n_u=120):
        g = np.asarray(g, dtype=float)
        M2 = g[self.m2_idx]
        if M2 <= -0.999999:
            return np.full(self.n_coup, np.nan)
        out = ((self.degs - 6.0) * 0.5 + self.degs * 0.5 * eta) * g
        inv_m = 1.0 / (1.0 + M2)
        if regulator == "litim":
            pref = (1.0 - 0.2 * eta) / (6.0 * np.pi**2)
            for deg, idxs, A_inv, n_rays, s_batches in self.deg_groups:
                rhs = np.zeros(n_rays)
                for s, nb, ray_ids, mults, k_tensors, eye_b in s_batches:
                    Mk = {}
                    for k, (js, Tmat) in k_tensors.items():
                        gj = g[js]
                        if np.any(gj):
                            Mk[k] = (Tmat @ gj).reshape(nb, s, s)
                    if not Mk:
                        continue
                    C = [None] * (deg + 1)
                    C[0] = inv_m * eye_b
                    for d in range(1, deg + 1):
                        acc = None
                        for k, M in Mk.items():
                            if k <= d and C[d - k] is not None:
                                prod = M @ C[d - k]
                                acc = prod if acc is None else (acc + prod)
                        if acc is not None:
                            C[d] = -inv_m * acc
                    if C[deg] is not None:
                        trs = np.trace(C[deg], axis1=1, axis2=2) * mults
                        np.add.at(rhs, ray_ids, trs)
                out[idxs] += A_inv @ (rhs * pref)
            return out
        elif regulator == "exp":
            Tr_cache = {}
            for deg, idxs, A_inv, n_rays, s_batches in self.deg_groups:
                rhs = np.zeros(n_rays)
                for s, nb, ray_ids, mults, k_tensors, _ in s_batches:
                    Mk = {}
                    for k, (js, Tmat) in k_tensors.items():
                        gj = g[js]
                        if np.any(gj):
                            Mk[k] = (Tmat @ gj).reshape(nb, s, s)
                    if not Mk:
                        continue
                    min_k = min(Mk.keys())
                    rmax = deg // min_k
                    P = {k: M for k, M in Mk.items() if k <= deg}
                    for r in range(1, rmax + 1):
                        if deg in P:
                            if r not in Tr_cache:
                                Tr_cache[r] = T_exp(r, M2, eta=eta, n_u=n_u)
                            trs = ((-1.0) ** r) * Tr_cache[r] * np.trace(P[deg], axis1=1, axis2=2) * mults
                            np.add.at(rhs, ray_ids, trs)
                        if r == rmax:
                            break
                        newP = {}
                        for k1, A in P.items():
                            for k2, B in Mk.items():
                                ks = k1 + k2
                                if ks <= deg:
                                    prod = A @ B
                                    if ks in newP:
                                        newP[ks] = newP[ks] + prod
                                    else:
                                        newP[ks] = prod
                        P = newP
                out[idxs] += A_inv @ rhs
            return out
        else:
            raise ValueError(regulator)


def build_fast_eta_litim(jf: JetFRG):
    """Vectorized exact Litim eta_pi evaluator (mode='zero' or 'min' at +sigma0 T0)."""
    nf = jf.Nf
    info = derive_eta_formulas(nf, max_deg=min(jf.max_deg, 8))
    sig_sym = sp.Symbol("sigma0", real=True)
    eta_names = [nm for nm, _, _ in info["basis"]]
    eta_keys = [key for _, key, _ in info["basis"]]
    idx_map = []
    for nm, key in zip(eta_names, eta_keys):
        if nm in jf.names:
            idx_map.append(jf.names.index(nm))
        else:
            jnm = KEY_TO_JET[key]
            if jnm not in jf.names:
                jnm = "I1_Idet" if key == "I1_Idet" else jnm
            idx_map.append(jf.names.index(jnm))
    syms = [sp.Symbol(nm, real=True) for nm in eta_names]
    f_dV = sp.lambdify([sig_sym] + syms, info["dV_dsigma0"], "numpy")
    f_m = {k: sp.lambdify([sig_sym] + syms, v, "numpy") for k, v in info["masses"].items()}
    f_c = {
        ext: [(k1, k2, sp.lambdify([sig_sym] + syms, ce, "numpy")) for k1, k2, ce in terms]
        for ext, terms in info["eta_terms"].items()
    }
    ss_pos = np.linspace(0.05, 4.0, 80)
    ss_neg = np.concatenate([np.linspace(1e-4, 0.5, 40), np.linspace(0.5, 6.0, 110)])

    def find_sigma0(g, args):
        ss = ss_pos if g[jf.m2_idx] >= 0.0 else ss_neg
        vals = np.asarray(f_dV(ss, *args), dtype=float)
        cond = (vals[:-1] < 0.0) & (vals[1:] > 0.0)
        if not np.any(cond):
            return 0.0
        i = int(np.argmax(cond))
        return float(brentq(lambda s: float(f_dV(s, *args)), ss[i], ss[i + 1], xtol=1e-13))

    def eval_eta(g, mode="min", irrep="p"):
        args = [float(g[i]) for i in idx_map]
        sig0 = 0.0 if mode == "zero" else find_sigma0(g, args)
        ms = {k: float(f_m[k](sig0, *args)) for k in ("s0", "p0", "s", "p")}
        if any(v <= -0.998 for v in ms.values()):
            return np.nan, sig0, ms
        tot = 0.0
        for k1, k2, cf in f_c[irrep]:
            cv = float(cf(sig0, *args))
            if cv != 0.0:
                tot += cv / (6.0 * np.pi**2 * (1.0 + ms[k1]) ** 2 * (1.0 + ms[k2]) ** 2)
        return float(tot), float(sig0), ms

    return eval_eta


def build_symbolic_deg6_litim(nf: int, jf: JetFRG):
    """Exact closed-form symbolic Litim beta evaluator for O(Phi^6) (matching JetFRG to <1e-13),
    supporting arbitrary eta via exact tree + loop scaling.
    """
    b_lpa = f24.load_nf_betas(nf)
    eta_sym = sp.Symbol("eta", real=True)
    b_lpap = f24.apply_single_z_lpap(nf, b_lpa, eta_expr=eta_sym)
    syms = [sp.Symbol(nm, real=True) for nm in jf.names]
    exprs_lpa = [b_lpa[nm] for nm in jf.names]
    exprs_lpap = [b_lpap[nm] for nm in jf.names]
    J_lpa = sp.Matrix(exprs_lpa).jacobian(syms)
    fb_lpa = sp.lambdify(syms, exprs_lpa, "numpy")
    fJ_lpa = sp.lambdify(syms, J_lpa, "numpy")
    fb_lpap = sp.lambdify(syms + [eta_sym], exprs_lpap, "numpy")
    return fb_lpa, fJ_lpa, fb_lpap


def canonicalize_z2_vec(jf: JetFRG, z: np.ndarray, sign_target: float = -1.0) -> np.ndarray:
    """Canonicalize exact Z2 reflection symmetry (Idet -> -Idet) ONLY when symmetry holds
    (LPA and LPA'(zero); NEVER for LPA'(min) at fixed +sigma0 T0!).
    Matches arXiv:2404.00554 sign convention (A <= 0) when sign_target = -1.
    """
    zc = np.array(z, dtype=float, copy=True)
    odd_anom = [i for i in jf.anom_idx if jf.q_idet[i] % 2 == 1]
    if not odd_anom:
        return zc
    # Determine leading nonzero odd-Idet coupling (prefer A, then B, then remaining odd_anom)
    lead_val = 0.0
    for nm in ("A", "B"):
        if nm in jf.names:
            idx = jf.names.index(nm)
            if idx in odd_anom and abs(zc[idx]) > 1e-6:
                lead_val = zc[idx]
                break
    if lead_val == 0.0:
        for idx in odd_anom:
            if abs(zc[idx]) > 1e-6:
                lead_val = zc[idx]
                break
    if lead_val * sign_target < 0.0:
        for idx in odd_anom:
            zc[idx] = -zc[idx]
    return zc


def is_nontrivial_fp(jf: JetFRG, g: np.ndarray) -> bool:
    """Distinguish genuine nontrivial FPs from exact Gaussian and marginal-only Gaussian-like points."""
    rel_idxs = [i for i, d in enumerate(jf.degs) if d < 6]
    return float(np.linalg.norm(g[rel_idxs])) > 1e-4


def polish_and_audit(jf: JetFRG, fj: FastJet, ef_fast, g_init: np.ndarray,
                     mode: str = "lpa", regulator: str = "litim") -> dict:
    """Polish candidate root with FastJet (matching JetFRG to <1e-13) and compute
    full stability spectrum (incl. block-triangular af/an split for U(1)_A-restored FPs)
    plus global top-degree boundedness V_top_min on I_1 = 1.
    """
    n = jf.n_coup

    def eval_res(g):
        if g[jf.m2_idx] <= -0.998 or np.max(np.abs(g)) > 250.0:
            return np.full(n, 1e4)
        if mode == "lpa":
            ev = 0.0
        else:
            ev, _, _ = ef_fast(g, mode=mode, irrep="p")
            if not np.isfinite(ev) or abs(ev) > 2.5:
                return np.full(n, 1e4)
        return fj.eval_betas(g, eta=ev, regulator=regulator, n_u=120)

    g = np.array(g_init, dtype=float)
    ok = False
    for meth in ("hybr", "lm"):
        opts = {"maxfev": 1500} if meth == "hybr" else {}
        sol = root(eval_res, g, method=meth, tol=1e-12, options=opts)
        r = float(np.max(np.abs(eval_res(sol.x))))
        if r < 1e-7 and sol.x[jf.m2_idx] > -0.998:
            g = sol.x
            ok = True
            break
    if not ok:
        return {"ok": False}

    if mode == "lpa":
        eta_v, sig0, ms = 0.0, 0.0, {}
    else:
        eta_v, sig0, ms = ef_fast(g, mode=mode, irrep="p")

    # Cross-check residual directly on original JetFRG!
    res_jet = float(np.max(np.abs(jf.eval_betas(g, eta=eta_v, regulator=regulator, n_u=120))))

    h = 1e-7
    J_tot = np.zeros((n, n))
    J_fix = np.zeros((n, n))
    for j in range(n):
        dg = np.zeros(n)
        st = h * max(1.0, abs(g[j]))
        dg[j] = st
        J_tot[:, j] = (eval_res(g + dg) - eval_res(g - dg)) / (2.0 * st)
        J_fix[:, j] = (
            fj.eval_betas(g + dg, eta=eta_v, regulator=regulator, n_u=120)
            - fj.eval_betas(g - dg, eta=eta_v, regulator=regulator, n_u=120)
        ) / (2.0 * st)

    ev_tot = np.linalg.eigvals(J_tot)
    ev_tot = ev_tot[np.argsort(ev_tot.real)]
    ev_fix = np.linalg.eigvals(J_fix)
    ev_fix = ev_fix[np.argsort(ev_fix.real)]
    rd_tot = int(np.sum(ev_tot.real < -1e-6))
    rd_fix = int(np.sum(ev_fix.real < -1e-6))

    is_rest = all(abs(g[i]) < 1e-6 for i in jf.anom_idx) if jf.anom_idx else True
    rd_af = rd_an = None
    af_eigs, an_eigs = [], []
    if is_rest and jf.anom_idx:
        # Note: at U(1)_A-restored FPs, J_fix[anom, af] == 0 ALWAYS (U(1)_A cannot generate
        # axial breaking); J_fix[af, anom] can be nonzero when I_det^2 (q=2) contains e_{Nf}.
        # Thus J_fix is block upper-triangular and eigenvalues split EXACTLY!
        lower_cross = float(np.max(np.abs(J_fix[np.ix_(jf.anom_idx, jf.af_idx)])))
        if lower_cross < 1e-5:
            ea = np.linalg.eigvals(J_fix[np.ix_(jf.af_idx, jf.af_idx)])
            ea = ea[np.argsort(ea.real)]
            en = np.linalg.eigvals(J_fix[np.ix_(jf.anom_idx, jf.anom_idx)])
            en = en[np.argsort(en.real)]
            rd_af = int(np.sum(ea.real < -1e-6))
            rd_an = int(np.sum(en.real < -1e-6))
            af_eigs = [[float(z.real), float(z.imag)] for z in ea]
            an_eigs = [[float(z.real), float(z.imag)] for z in en]

    vmin, _, _ = v_top_min(jf, g)
    return {
        "ok": True,
        "res_jet": res_jet,
        "couplings": {jf.names[i]: float(g[i]) for i in range(n)},
        "g_vec": g.tolist(),
        "eta": float(eta_v),
        "sigma0": float(sig0),
        "masses_min": ms,
        "restored": bool(is_rest),
        "rd_full": rd_tot,
        "rd_fixed_eta": rd_fix,
        "rd_af": rd_af,
        "rd_an": rd_an,
        "eigs_full": [[float(z.real), float(z.imag)] for z in ev_tot],
        "af_eigs": af_eigs,
        "an_eigs": an_eigs,
        "v_top_min": float(vmin),
        "v_top_bounded": bool(vmin > 0.0),
        "v_top_deg": jf.max_deg,
    }


def match_known_points(jf: JetFRG, found_fps: list[dict], known_dict: dict[str, np.ndarray],
                       z2_invariant: bool = True, tol: float = 1e-3) -> dict:
    """Compute exact min L2 distance from each known FP to the found nontrivial FP list."""
    vecs = [np.array(d["g_vec"], dtype=float) for d in found_fps]
    rec = {}
    for lbl, kv in known_dict.items():
        k1 = canonicalize_z2_vec(jf, kv, -1.0) if z2_invariant else kv
        best_d = 1e9
        best_idx = None
        for idx, v in enumerate(vecs):
            v1 = canonicalize_z2_vec(jf, v, -1.0) if z2_invariant else v
            d = float(np.linalg.norm(v1 - k1))
            if d < best_d:
                best_d = d
                best_idx = idx
        rec[lbl] = {
            "recovered": bool(best_d < tol),
            "min_dist": best_d,
            "matched_idx": best_idx if best_d < tol else None,
        }
    return rec


def make_box_bounds(jf: JetFRG, spec: dict) -> tuple[np.ndarray, np.ndarray]:
    lo = np.zeros(jf.n_coup)
    hi = np.zeros(jf.n_coup)
    for i, nm in enumerate(jf.names):
        deg = int(jf.degs[i])
        if nm in spec:
            lo[i], hi[i] = spec[nm]
        elif f"deg{deg}" in spec:
            lo[i], hi[i] = spec[f"deg{deg}"]
        else:
            lo[i], hi[i] = spec["default"]
    return lo, hi


def run_sobol_search(
    tag: str,
    jf: JetFRG,
    fj: FastJet,
    ef_fast,
    box_specs: list[tuple[str, int, dict]],
    mode: str,
    regulator: str,
    seed_base: int,
    known_dict: dict[str, np.ndarray],
    sym_deg6=None,
    maxfev: int = 500,
    max_abs_g: float = 80.0,
    max_eta: float = 1.5,
) -> dict:
    t0 = time.time()
    n = jf.n_coup
    z2_inv = (mode != "min")
    raw_found: list[np.ndarray] = []
    n_starts_total = 0
    n_conv_total = 0
    box_meta = []

    if sym_deg6 is not None:
        fb_lpa, fJ_lpa, fb_lpap = sym_deg6
    else:
        fb_lpa = fJ_lpa = fb_lpap = None

    for bi, (bname, n_starts, spec) in enumerate(box_specs):
        lo, hi = make_box_bounds(jf, spec)
        sampler = qmc.Sobol(d=n, scramble=True, seed=seed_base + bi)
        pts = qmc.scale(sampler.random(n_starts), lo, hi)
        b_conv = 0
        for g0 in pts:
            if mode == "lpa" and regulator == "litim" and fb_lpa is not None:
                def f_wrap(z):
                    if z[jf.m2_idx] <= -0.995 or np.max(np.abs(z)) > 150.0:
                        return np.full(n, 1e4)
                    return np.asarray(fb_lpa(*z), dtype=float)

                def J_wrap(z):
                    if z[jf.m2_idx] <= -0.995 or np.max(np.abs(z)) > 150.0:
                        return np.eye(n) * 1e4
                    return np.asarray(fJ_lpa(*z), dtype=float)

                sol = root(f_wrap, g0, jac=J_wrap, method="hybr", tol=1e-11, options={"maxfev": maxfev})
                res_fn = f_wrap
            elif mode in ("zero", "min") and regulator == "litim" and fb_lpap is not None:
                def f_wrap(z):
                    if z[jf.m2_idx] <= -0.99 or np.max(np.abs(z)) > 120.0:
                        return np.full(n, 1e4)
                    ev, _, _ = ef_fast(z, mode=mode, irrep="p")
                    if not np.isfinite(ev) or abs(ev) > max_eta:
                        return np.full(n, 1e4)
                    return np.asarray(fb_lpap(*z, ev), dtype=float)

                sol = root(f_wrap, g0, method="hybr", tol=1e-10, options={"maxfev": maxfev})
                res_fn = f_wrap
            else:
                def f_wrap(z):
                    if z[jf.m2_idx] <= -0.99 or np.max(np.abs(z)) > 120.0:
                        return np.full(n, 1e4)
                    if mode == "lpa":
                        ev = 0.0
                    else:
                        ev, _, _ = ef_fast(z, mode=mode, irrep="p")
                        if not np.isfinite(ev) or abs(ev) > max_eta:
                            return np.full(n, 1e4)
                    return fj.eval_betas(z, eta=ev, regulator=regulator, n_u=120)

                sol = root(f_wrap, g0, method="hybr", tol=1e-10, options={"maxfev": maxfev})
                res_fn = f_wrap

            if not sol.success:
                continue
            z = sol.x
            if z[jf.m2_idx] <= -0.99 or np.max(np.abs(z)) > max_abs_g:
                continue
            if float(np.max(np.abs(res_fn(z)))) > 1e-7:
                continue
            b_conv += 1
            zc = canonicalize_z2_vec(jf, z, -1.0) if z2_inv else z.copy()
            if any(np.linalg.norm(zc - u) < 1e-4 for u in raw_found):
                continue
            raw_found.append(zc)
        n_starts_total += n_starts
        n_conv_total += b_conv
        box_meta.append({
            "name": bname,
            "n_starts": n_starts,
            "n_converged": b_conv,
            "seed": seed_base + bi,
            "lo": {jf.names[i]: float(lo[i]) for i in range(n)},
            "hi": {jf.names[i]: float(hi[i]) for i in range(n)},
        })

    # Separate trivial/marginal-Gaussian from nontrivial, polish nontrivial with exact FastJet+JetFRG!
    n_trivial = 0
    nontrivial_fps = []
    for z in raw_found:
        if not is_nontrivial_fp(jf, z):
            n_trivial += 1
            continue
        r = polish_and_audit(jf, fj, ef_fast, z, mode=mode, regulator=regulator)
        if not r["ok"]:
            continue
        gv = np.array(r["g_vec"], dtype=float)
        if z2_inv:
            gv = canonicalize_z2_vec(jf, gv, -1.0)
            r["g_vec"] = gv.tolist()
            r["couplings"] = {jf.names[i]: float(gv[i]) for i in range(n)}
        if any(np.linalg.norm(gv - np.array(u["g_vec"])) < 1e-4 for u in nontrivial_fps):
            continue
        nontrivial_fps.append(r)

    # Sort cleanly by (RD_full, not v_top_bounded, M2)
    nontrivial_fps.sort(key=lambda d: (d["rd_full"], not d["v_top_bounded"], d["couplings"]["M2"]))
    rec = match_known_points(jf, nontrivial_fps, known_dict, z2_invariant=z2_inv)
    n_rec = sum(1 for v in rec.values() if v["recovered"])
    dt = time.time() - t0

    print(
        f"\n=== [{tag}] Nf={jf.Nf} deg={jf.max_deg} mode={mode} reg={regulator} "
        f"({n_starts_total} starts, {n_conv_total} conv, {len(nontrivial_fps)} nontrivial, "
        f"{n_trivial} Gaussian/marginal-only, {dt:.1f}s) ==="
    )
    print(f"  Known-point recovery: {n_rec}/{len(known_dict)}")
    for lbl, rv in rec.items():
        print(f"    {lbl:14s}: recovered={rv['recovered']} (min_dist={rv['min_dist']:.2e})")

    # Build reverse label map
    idx_to_lbl = {}
    for lbl, rv in rec.items():
        if rv["matched_idx"] is not None:
            idx_to_lbl[rv["matched_idx"]] = lbl

    n_1rd = 0
    n_1rd_bnd = 0
    n_anom_nt = 0
    for i, d in enumerate(nontrivial_fps):
        c = d["couplings"]
        if not d["restored"]:
            n_anom_nt += 1
        if d["rd_full"] == 1:
            n_1rd += 1
            if d["v_top_bounded"]:
                n_1rd_bnd += 1
        lbl = idx_to_lbl.get(i, "NEW_ANOM" if not d["restored"] else "NEW_AF")
        d["matched_label"] = lbl
        flag = " ***1-RD***" if d["rd_full"] == 1 else ""
        print(
            f"  #{i:2d} [{lbl:14s}]: M2={c['M2']:+.4f} G1={c['G1']:+.4f} G2={c['G2']:+.4f} "
            f"A={c.get('A', 0.0):+.4f} | eta={d['eta']:.4f} | RD={d['rd_full']}"
            f"(af={d['rd_af']},an={d['rd_an']}) | V{jf.max_deg}={d['v_top_min']:+.3e} "
            f"| res={d['res_jet']:.1e}{flag} | ev={fmt_ev(d['eigs_full'], 4)}"
        )

    return {
        "tag": tag,
        "Nf": jf.Nf,
        "max_deg": jf.max_deg,
        "n_coup": n,
        "names": jf.names,
        "mode": mode,
        "regulator": regulator,
        "z2_canonicalized": z2_inv,
        "elapsed_s": round(dt, 2),
        "n_starts": n_starts_total,
        "n_converged": n_conv_total,
        "n_trivial_or_marginal_only": n_trivial,
        "n_nontrivial": len(nontrivial_fps),
        "n_axial_breaking_nontrivial": n_anom_nt,
        "n_rd1": n_1rd,
        "n_rd1_bounded": n_1rd_bnd,
        "boxes": box_meta,
        "known_recovery": rec,
        "nontrivial_fps": nontrivial_fps,
    }


def load_known_deg6(audit, master, nf: int, mode: str, regulator: str, jf: JetFRG) -> dict[str, np.ndarray]:
    known = {}
    if regulator == "litim" and mode == "lpa":
        for lbl, d in audit[f"Nf{nf}"].items():
            known[lbl] = np.array([d["couplings"][nm] for nm in jf.names], dtype=float)
    elif regulator == "litim" and mode in ("zero", "min"):
        for lbl, d in master["part1_lpap6"][f"Nf{nf}"][mode].items():
            if d["ok"]:
                known[lbl] = np.array([d["couplings"][nm] for nm in jf.names], dtype=float)
        # Also include FP#7 for Nf=3
        if nf == 3:
            fup = json.loads((OUT / "followup_critical_checks.json").read_text())
            if mode == "min":
                known["FP#7"] = np.array(fup["fp7_audit"]["fp7_deg6"]["g_vec"], dtype=float)
            elif mode == "zero" and fup["fp7_audit"]["zero"]["ok"]:
                known["FP#7_zero"] = np.array(fup["fp7_audit"]["zero"]["g_vec"], dtype=float)
    elif regulator == "exp" and mode == "lpa":
        for lbl, d in master["part2_exp6"][f"Nf{nf}"]["lpa"].items():
            if d["ok"]:
                known[lbl] = np.array([d["couplings"][nm] for nm in jf.names], dtype=float)
    return known


def load_known_deg8(master, deg8_af, nf: int, mode: str, jf: JetFRG) -> dict[str, np.ndarray]:
    known = {}
    # From Part 3 direct O(Phi^8) solutions (nontrivial distinct ones)
    part3 = master["part3_deg8"][f"Nf{nf}"][mode]
    seen_vecs = []
    for lbl, d in part3.items():
        if not d["ok"]:
            continue
        v = np.array([d["couplings"][nm] for nm in jf.names], dtype=float)
        if not is_nontrivial_fp(jf, v):
            continue
        vc = canonicalize_z2_vec(jf, v, -1.0) if mode != "min" else v
        if any(np.linalg.norm(vc - u) < 1e-4 for u in seen_vecs):
            continue
        seen_vecs.append(vc)
        tag_lbl = lbl if lbl.startswith("O(") else f"deg8_{lbl}"
        known[tag_lbl] = v
    # For Nf=4 mode=min, also include O(32) solved cleanly in O(N) subspace!
    if nf == 4 and mode == "min" and "O(32)" not in known:
        g0 = np.array(master["part3_deg8"]["Nf4"]["lpa"]["O(32)"]["g_vec"], dtype=float)
        ef = build_fast_eta_litim(jf)
        idx_on = [jf.names.index(x) for x in ("M2", "G1", "LAMBDA1", "I1p4")]
        u = np.array([g0[i] for i in idx_on])
        for xi in np.linspace(0.0, 1.0, 11):
            def rxi(uu):
                g = np.zeros(jf.n_coup)
                for ii, val in zip(idx_on, uu):
                    g[ii] = val
                ev, _, _ = ef(g, mode="min", irrep="p")
                return jf.eval_betas(g, eta=xi * ev, regulator="litim")[idx_on]
            sol = root(rxi, u, method="hybr", tol=1e-13)
            if sol.success:
                u = sol.x
        g_sol = np.zeros(jf.n_coup)
        for ii, val in zip(idx_on, u):
            g_sol[ii] = val
        known["O(32)"] = g_sol
    # Also include the previously audited anomaly-free G2!=0 O(Phi^8) roots (LPA)
    if mode == "lpa":
        for idx, item in enumerate(deg8_af[f"Nf{nf}"]):
            r = item["lpa"]
            v = np.array([r["couplings"][nm] for nm in jf.names], dtype=float)
            known[f"AF_g2_{idx}"] = v
    return known


def verify_fastjet():
    for nf, deg in [(3, 6), (4, 6), (3, 8), (4, 8)]:
        jf = JetFRG(nf, deg)
        fj = FastJet(jf)
        rng = np.random.default_rng(1000 + 10 * nf + deg)
        g = rng.uniform(-0.25, 0.25, size=jf.n_coup)
        g[0] = -0.28
        b_lit_ref = jf.eval_betas(g, eta=0.05, regulator="litim")
        b_lit_fast = fj.eval_betas(g, eta=0.05, regulator="litim")
        rel_lit = np.max(np.abs(b_lit_ref - b_lit_fast)) / max(1.0, np.max(np.abs(b_lit_ref)))
        assert rel_lit < 1e-12, f"FastJet litim mismatch Nf={nf} deg={deg}: {rel_lit}"
        if deg == 6:
            b_exp_ref = jf.eval_betas(g, eta=0.0, regulator="exp", n_u=120)
            b_exp_fast = fj.eval_betas(g, eta=0.0, regulator="exp", n_u=120)
            rel_exp = np.max(np.abs(b_exp_ref - b_exp_fast)) / max(1.0, np.max(np.abs(b_exp_ref)))
            assert rel_exp < 1e-12, f"FastJet exp mismatch Nf={nf} deg={deg}: {rel_exp}"
    print("FastJet self-test PASSED (<1e-12 rel err vs JetFRG for Litim deg6/8 & exp deg6).")


def run_task(task_name: str, audit, master, deg8_af) -> dict:
    # Box definitions
    box_deg6_mod = {
        "M2": (-0.85, 0.5), "G1": (-0.5, 2.5), "G2": (-4.0, 2.5),
        "A": (-4.5, 4.5), "B": (-6.0, 6.0), "default": (-4.0, 4.0),
    }
    box_deg6_wide = {
        "M2": (-0.85, 0.6), "G1": (-1.0, 3.0), "G2": (-8.0, 4.0),
        "A": (-6.0, 6.0), "B": (-22.0, 22.0), "default": (-16.0, 16.0),
    }
    box_deg8_smallhi = {
        "M2": (-0.75, 0.2), "G1": (-0.2, 1.5), "G2": (-2.0, 1.2),
        "A": (-2.0, 2.0), "deg5": (-2.5, 2.5), "deg6": (-2.5, 2.5),
        "deg7": (-0.5, 0.5), "deg8": (-0.5, 0.5), "default": (-1.0, 1.0),
    }
    box_deg8_mod = {
        "M2": (-0.85, 0.4), "G1": (-0.5, 2.0), "G2": (-2.5, 2.0),
        "A": (-3.0, 3.0), "deg5": (-4.0, 4.0), "deg6": (-3.5, 3.5),
        "deg7": (-2.0, 2.0), "deg8": (-2.0, 2.0), "default": (-2.0, 2.0),
    }
    box_deg8_wide = {
        "M2": (-0.85, 0.5), "G1": (-0.5, 2.5), "G2": (-4.0, 2.5),
        "A": (-5.0, 5.0), "deg5": (-8.0, 8.0), "deg6": (-8.0, 8.0),
        "deg7": (-5.0, 5.0), "deg8": (-5.0, 5.0), "default": (-5.0, 5.0),
    }

    if task_name in ("deg6_litim_lpa_Nf3", "deg6_litim_lpa_Nf4"):
        nf = 3 if task_name.endswith("3") else 4
        jf = JetFRG(nf, 6)
        fj = FastJet(jf)
        sym = build_symbolic_deg6_litim(nf, jf)
        known = load_known_deg6(audit, master, nf, "lpa", "litim", jf)
        return run_sobol_search(
            task_name, jf, fj, None,
            [("moderate", 1024, box_deg6_mod), ("wide", 1024, box_deg6_wide)],
            mode="lpa", regulator="litim", seed_base=31000 + 100 * nf,
            known_dict=known, sym_deg6=sym, maxfev=350,
        )

    if task_name == "deg6_litim_lpap_zero_Nf3":
        jf = JetFRG(3, 6)
        fj = FastJet(jf)
        ef = build_fast_eta_litim(jf)
        sym = build_symbolic_deg6_litim(3, jf)
        known = load_known_deg6(audit, master, 3, "zero", "litim", jf)
        return run_sobol_search(
            task_name, jf, fj, ef,
            [("moderate", 512, box_deg6_mod), ("wide", 512, box_deg6_wide)],
            mode="zero", regulator="litim", seed_base=32000,
            known_dict=known, sym_deg6=sym, maxfev=500,
        )

    if task_name in ("deg6_litim_lpap_min_Nf3", "deg6_litim_lpap_min_Nf4"):
        nf = 3 if task_name.endswith("3") else 4
        jf = JetFRG(nf, 6)
        fj = FastJet(jf)
        ef = build_fast_eta_litim(jf)
        sym = build_symbolic_deg6_litim(nf, jf)
        known = load_known_deg6(audit, master, nf, "min", "litim", jf)
        return run_sobol_search(
            task_name, jf, fj, ef,
            [("moderate", 512, box_deg6_mod), ("wide", 512, box_deg6_wide)],
            mode="min", regulator="litim", seed_base=33000 + 100 * nf,
            known_dict=known, sym_deg6=sym, maxfev=600,
        )

    if task_name in ("deg6_exp_lpa_Nf3", "deg6_exp_lpa_Nf4"):
        nf = 3 if task_name.endswith("3") else 4
        jf = JetFRG(nf, 6)
        fj = FastJet(jf)
        known = load_known_deg6(audit, master, nf, "lpa", "exp", jf)
        return run_sobol_search(
            task_name, jf, fj, None,
            [("moderate", 256, box_deg6_mod), ("wide", 256, box_deg6_wide)],
            mode="lpa", regulator="exp", seed_base=34000 + 100 * nf,
            known_dict=known, sym_deg6=None, maxfev=450,
        )

    if task_name in ("deg8_litim_lpa_Nf3", "deg8_litim_lpa_Nf4"):
        nf = 3 if task_name.endswith("3") else 4
        jf = JetFRG(nf, 8)
        fj = FastJet(jf)
        known = load_known_deg8(master, deg8_af, nf, "lpa", jf)
        return run_sobol_search(
            task_name, jf, fj, None,
            [
                ("small_high_deg", 256, box_deg8_smallhi),
                ("moderate", 512, box_deg8_mod),
                ("wide", 256, box_deg8_wide),
            ],
            mode="lpa", regulator="litim", seed_base=35000 + 100 * nf,
            known_dict=known, sym_deg6=None, maxfev=650, max_abs_g=100.0,
        )

    if task_name in ("deg8_litim_lpap_min_Nf3", "deg8_litim_lpap_min_Nf4"):
        nf = 3 if task_name.endswith("3") else 4
        jf = JetFRG(nf, 8)
        fj = FastJet(jf)
        ef = build_fast_eta_litim(jf)
        known = load_known_deg8(master, deg8_af, nf, "min", jf)
        return run_sobol_search(
            task_name, jf, fj, ef,
            [("small_high_deg", 128, box_deg8_smallhi), ("moderate", 128, box_deg8_mod)],
            mode="min", regulator="litim", seed_base=36000 + 100 * nf,
            known_dict=known, sym_deg6=None, maxfev=600, max_abs_g=100.0,
        )

    if task_name == "deg8_litim_lpap_zero_Nf3":
        jf = JetFRG(3, 8)
        fj = FastJet(jf)
        ef = build_fast_eta_litim(jf)
        known = load_known_deg8(master, deg8_af, 3, "zero", jf)
        return run_sobol_search(
            task_name, jf, fj, ef,
            [("small_high_deg", 128, box_deg8_smallhi), ("moderate", 128, box_deg8_mod)],
            mode="zero", regulator="litim", seed_base=37000,
            known_dict=known, sym_deg6=None, maxfev=600, max_abs_g=100.0,
        )

    raise ValueError(f"Unknown task: {task_name}")


ALL_TASKS = [
    "deg6_litim_lpa_Nf3",
    "deg6_litim_lpa_Nf4",
    "deg6_litim_lpap_zero_Nf3",
    "deg6_litim_lpap_min_Nf3",
    "deg6_litim_lpap_min_Nf4",
    "deg6_exp_lpa_Nf3",
    "deg6_exp_lpa_Nf4",
    "deg8_litim_lpa_Nf3",
    "deg8_litim_lpa_Nf4",
    "deg8_litim_lpap_min_Nf3",
    "deg8_litim_lpap_min_Nf4",
    "deg8_litim_lpap_zero_Nf3",
]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tasks", nargs="+", default=None, help="Subset of tasks to run")
    parser.add_argument("--out", default="comprehensive_searches.json", help="Output JSON filename inside script dir")
    args = parser.parse_args()

    verify_fastjet()
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    master = json.loads((OUT / "master_beyond_lpa_v2.json").read_text())
    deg8_af = json.loads((OUT / "deg8_g2_audit.json").read_text())

    tasks = args.tasks if args.tasks else ALL_TASKS
    out_path = OUT / args.out
    data = json.loads(out_path.read_text()) if out_path.exists() else {}

    t0 = time.time()
    for tk in tasks:
        data[tk] = run_task(tk, audit, master, deg8_af)
        out_path.write_text(json.dumps(data, indent=2))
    print(f"\nSaved {len(data)} task(s) to {out_path} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
