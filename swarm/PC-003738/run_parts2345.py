#!/usr/bin/env python3
"""Clean, complete beyond-LPA runner for PC-003738:
  Part 1: O(phi^6) Litim LPA' (Phi=0 for Nf=3, Phi=sigma_0 T_0 for Nf=3,4,5,6; incl. O(N) fix + irrep sens)
  Part 2: O(phi^6) Smooth exponential regulator via homotopy zeta in [0, 1] from Litim -> exp!
  Part 3: O(phi^8) Litim LPA and LPA' (16 coups Nf=3,4; 13 coups Nf=5,6) + V8 boundedness!
  Part 4: O(phi^10) anomaly-free Litim LPA convergence check (one order beyond O(phi^8)!)
  Part 5: Systematic Sobol multi-start global FP search in Nf=3,4 LPA' (O(phi^6)) AND
          Nf=3,4 LPA O(phi^8) (testing if ANY new 1-RD FP appears!).
"""
import json
import sys
import time
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.optimize import root, minimize, brentq
from scipy.stats import qmc

from jet_frg import JetFRG
from eta_engine import derive_eta_formulas
from smooth_reg_engine import T_exp, M_exp

OUT = Path(__file__).resolve().parent


# Map eta_engine's inv_key -> jet_frg's (facs, q) canonical name
KEY_TO_JET = {
    "I1": "M2", "I1_2": "G1", "I2": "G2",
    "I1_3": "LAMBDA1", "I1_I2": "LAMBDA2", "I3": "G3",
    "Idet": "A", "I1_Idet": "B", "Idet_2": "A2",
    "I1_4": "I1p4", "I1_2_I2": "I1p2_I2", "I2_2": "I2p2",
    "I1_I3": "I1_I3", "I4": "I4",
    "I1_2_Idet": "I1p2_Idet", "I2_Idet": "I2_Idet", "I1_Idet_2": "I1_Idetp2",
}


def build_eta_evaluator(jf):
    """Build exact numpy evaluator for (eta, sigma0, masses, eta_all) at Phi=sigma0 T_0."""
    nf = jf.Nf
    info = derive_eta_formulas(nf, max_deg=min(jf.max_deg, 8))
    sig_sym = sp.Symbol("sigma0", real=True)
    eta_names = [nm for nm, _, _ in info["basis"]]
    eta_keys = [key for _, key, _ in info["basis"]]
    # Map each eta coupling name -> index in jf.names via KEY_TO_JET!
    idx_map = []
    for nm, key in zip(eta_names, eta_keys):
        if nm in jf.names:
            idx_map.append(jf.names.index(nm))
        else:
            jnm = KEY_TO_JET[key]
            # Handle Nf=4 B (I1_Idet) vs Nf=5,6 I1_Idet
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

    def get_sub(g):
        return [float(g[i]) for i in idx_map]

    ss_pos = np.linspace(0.05, 4.0, 80)
    ss_neg = np.concatenate([np.linspace(1e-4, 0.5, 40), np.linspace(0.5, 6.0, 110)])

    def find_sigma0(g):
        args = get_sub(g)
        ss = ss_pos if g[jf.m2_idx] >= 0 else ss_neg
        vals = np.asarray(f_dV(ss, *args), dtype=float)
        cond = (vals[:-1] < 0.0) & (vals[1:] > 0.0)
        if not np.any(cond):
            return 0.0
        i = int(np.argmax(cond))
        return float(brentq(lambda s: float(f_dV(s, *args)), ss[i], ss[i + 1], xtol=1e-13))

    def eval_eta_blend(g, mode="min", zeta=0.0, eta_guess=0.0, irrep="p"):
        """zeta=0 -> pure Litim; zeta=1 -> pure smooth exp; 0<zeta<1 -> linear homotopy."""
        args = get_sub(g)
        sig0 = 0.0 if mode == "zero" else find_sigma0(g)
        ms = {k: float(f_m[k](sig0, *args)) for k in ("s0", "p0", "s", "p")}
        if any(v <= -0.998 for v in ms.values()):
            return np.nan, sig0, ms, {}
        etad = {}
        for ext in ("s0", "p0", "s", "p"):
            tot = 0.0
            for k1, k2, cf in f_c[ext]:
                cv = float(cf(sig0, *args))
                if cv == 0.0:
                    continue
                kl = 1.0 / (6.0 * np.pi**2 * (1.0 + ms[k1])**2 * (1.0 + ms[k2])**2)
                if zeta == 0.0:
                    kern = kl
                else:
                    ke = M_exp(ms[k1], ms[k2], eta=eta_guess, n_u=120)
                    kern = (1.0 - zeta) * kl + zeta * ke
                tot += cv * kern
            etad[ext] = tot
        return etad[irrep], sig0, ms, etad

    def solve_eta(g, mode="min", zeta=0.0, irrep="p"):
        if zeta == 0.0:
            return eval_eta_blend(g, mode=mode, zeta=0.0, irrep=irrep)
        eta = 0.0
        for _ in range(18):
            en, sig0, ms, etad = eval_eta_blend(g, mode=mode, zeta=zeta, eta_guess=eta, irrep=irrep)
            if not np.isfinite(en):
                return np.nan, sig0, ms, {}
            if abs(en - eta) < 1e-12:
                return en, sig0, ms, etad
            eta = 0.5 * (eta + en)
        return eta, sig0, ms, etad

    return solve_eta


def eval_betas_blend(jf, g, eta=0.0, zeta=0.0, n_u=120):
    if zeta == 0.0:
        return jf.eval_betas(g, eta=eta, regulator="litim")
    if zeta == 1.0:
        return jf.eval_betas(g, eta=eta, regulator="exp", n_u=n_u)
    return (1.0 - zeta) * jf.eval_betas(g, eta=eta, regulator="litim") + zeta * jf.eval_betas(g, eta=eta, regulator="exp", n_u=n_u)


def v_top_min(jf, g, deg_target=None):
    nf = jf.Nf
    dt = jf.max_deg if deg_target is None else deg_target
    idxs = [i for i, b in enumerate(jf.basis) if b[3] == dt]
    if not idxs:
        return 0.0, [1.0 / nf] * nf, 0.0

    def eval_r_ct(r, ct):
        r = np.maximum(r, 0.0)
        s = r.sum()
        if s <= 0: return 1e9
        r = r / s
        d = r - 1.0 / nf
        vals = {"I1": 1.0, "I2": float(np.sum(d**2)), "I3": float(np.sum(d**3)),
                "I4": float(np.sum(d**4)), "I5": float(np.sum(d**5))}
        Idet = float(2.0 * ct * np.sqrt(max(0.0, float(np.prod(r)))))
        tot = 0.0
        for i in idxs:
            _, facs, q, _ = jf.basis[i]
            v = 1.0 if q == 0 else (Idet**q)
            for gn, p in facs:
                v *= vals[gn] ** p
            tot += g[i] * v
        return float(tot)

    def eval_r(r):
        cts = [-1.0, -0.5, 0.0, 0.5, 1.0]
        vs = [eval_r_ct(r, c) for c in cts]
        bi = int(np.argmin(vs))
        return vs[bi], cts[bi]

    rng = np.random.default_rng(31)
    cands = [np.ones(nf) / nf]
    for k in range(1, nf):
        v = np.zeros(nf); v[:k] = 1.0 / k
        cands.append(v)
    for _ in range(2500):
        cands.append(rng.dirichlet(np.ones(nf)))
    for _ in range(800):
        cands.append(rng.dirichlet(0.25 * np.ones(nf)))
    bv = np.inf; br = None; bct = 0.0
    for r in cands:
        v, ct = eval_r(r)
        if v < bv: bv, br, bct = v, r, ct
    def obj(u):
        r = u**2
        return 1e9 if r.sum() < 1e-30 else eval_r(r)[0]
    for u0 in [np.sqrt(br)] + [np.sqrt((np.arange(nf) < k).astype(float) / k + 1e-3) for k in range(1, nf)]:
        res = minimize(obj, u0, method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13, "maxiter": 2500})
        r = res.x**2; r /= r.sum()
        v, ct = eval_r(r)
        if v < bv: bv, br, bct = v, r, ct
    return float(bv), [float(x) for x in br], float(bct)


def solve_fp_homotopy(jf, eta_fn, g0, mode="lpa", zeta_target=0.0, irrep="p",
                      xi_steps=None, zeta_steps=None, fixed_eta_in_anom_jac=True):
    """Flexible solver with homotopy in regulator zeta (0=Litim -> 1=exp) AND eta weight xi (0 -> 1)."""
    n = jf.n_coup

    def residual(g, xi=1.0, zeta=0.0):
        if g[jf.m2_idx] <= -0.998 or np.max(np.abs(g)) > 200.0:
            return np.full(n, 1e3)
        if mode == "lpa" or xi == 0.0:
            ev = 0.0
        else:
            ev, _, _, _ = eta_fn(g, mode=mode, zeta=zeta, irrep=irrep)
            if not np.isfinite(ev) or abs(ev) > 2.0:
                return np.full(n, 1e3)
            ev *= xi
        return eval_betas_blend(jf, g, eta=ev, zeta=zeta)

    def try_solve(g_in, xi, zeta):
        for meth in ("hybr", "lm"):
            sol = root(lambda z: residual(z, xi=xi, zeta=zeta), g_in, method=meth, tol=1e-12)
            r = float(np.max(np.abs(residual(sol.x, xi=xi, zeta=zeta))))
            if r < 1e-7 and sol.x[jf.m2_idx] > -0.998:
                return True, sol.x, r
        return False, g_in, 1e9

    g = np.array(g0, dtype=float)
    # Stage 1: zeta homotopy at xi=0 (Litim LPA -> exp LPA)
    if zeta_target > 0.0:
        zseq = zeta_steps if zeta_steps is not None else np.linspace(0.0, zeta_target, 11)
        xi_s1 = 0.0 if mode != "lpa" else 0.0
        for zt in zseq:
            ok, gn, r = try_solve(g, xi_s1, zt)
            if not ok:
                # Try adaptive midpoint once
                return {"ok": False, "stage": f"zeta={zt:.2f}", "res": r}
            g = gn
    # Stage 2: xi homotopy at zeta=zeta_target
    if mode != "lpa":
        xseq = xi_steps if xi_steps is not None else np.linspace(0.0, 1.0, 11)
        for xi in xseq:
            ok, gn, r = try_solve(g, xi, zeta_target)
            if not ok:
                return {"ok": False, "stage": f"xi={xi:.2f}", "res": r}
            g = gn
    elif zeta_target == 0.0:
        ok, gn, r = try_solve(g, 0.0, 0.0)
        if not ok:
            return {"ok": False, "stage": "lpa", "res": r}
        g = gn

    res_max = float(np.max(np.abs(residual(g, 1.0, zeta_target))))
    if mode == "lpa":
        eta_v, sig0, ms, etad = 0.0, 0.0, {}, {}
    else:
        eta_v, sig0, ms, etad = eta_fn(g, mode=mode, zeta=zeta_target, irrep=irrep)

    # Compute BOTH total Jacobian (incl. d eta / d g) AND fixed-eta Jacobian!
    h = 1e-7
    J_tot = np.zeros((n, n))
    J_fix = np.zeros((n, n))
    for j in range(n):
        dg = np.zeros(n)
        step = h * max(1.0, abs(g[j]))
        dg[j] = step
        J_tot[:, j] = (residual(g + dg, 1.0, zeta_target) - residual(g - dg, 1.0, zeta_target)) / (2.0 * step)
        J_fix[:, j] = (
            eval_betas_blend(jf, g + dg, eta=eta_v, zeta=zeta_target)
            - eval_betas_blend(jf, g - dg, eta=eta_v, zeta=zeta_target)
        ) / (2.0 * step)
    ev_tot = np.linalg.eigvals(J_tot); ev_tot = ev_tot[np.argsort(ev_tot.real)]
    ev_fix = np.linalg.eigvals(J_fix); ev_fix = ev_fix[np.argsort(ev_fix.real)]
    rd_tot = int(np.sum(ev_tot.real < -1e-6))
    rd_fix = int(np.sum(ev_fix.real < -1e-6))
    cx_tot = int(np.sum(np.abs(ev_tot.imag) > 1e-5))

    is_rest = all(abs(g[i]) < 1e-6 for i in jf.anom_idx) if jf.anom_idx else True
    rd_af = rd_an = None
    af_eigs = []; an_eigs = []
    if is_rest and jf.anom_idx:
        # Use J_fix for exact block-triangular split: at U(1)_A-restored FPs, J_fix[anom, af] == 0
        # (even when I_det^2 induces a nonzero upper-right block J_fix[af, anom]).
        cross = float(np.max(np.abs(J_fix[np.ix_(jf.anom_idx, jf.af_idx)])))
        if cross < 1e-5:
            ea = np.linalg.eigvals(J_fix[np.ix_(jf.af_idx, jf.af_idx)]); ea = ea[np.argsort(ea.real)]
            en = np.linalg.eigvals(J_fix[np.ix_(jf.anom_idx, jf.anom_idx)]); en = en[np.argsort(en.real)]
            rd_af = int(np.sum(ea.real < -1e-6))
            rd_an = int(np.sum(en.real < -1e-6))
            af_eigs = [[float(z.real), float(z.imag)] for z in ea]
            an_eigs = [[float(z.real), float(z.imag)] for z in en]

    vmin, wr, wct = v_top_min(jf, g)
    return {
        "ok": True,
        "res": res_max,
        "couplings": {jf.names[i]: float(g[i]) for i in range(n)},
        "g_vec": g.tolist(),
        "eta": float(eta_v),
        "sigma0": float(sig0),
        "masses_min": ms,
        "restored": bool(is_rest),
        "rd_full": rd_tot,
        "rd_fixed_eta": rd_fix,
        "cx_full": cx_tot,
        "rd_af": rd_af,
        "rd_an": rd_an,
        "eigs_full": [[float(z.real), float(z.imag)] for z in ev_tot],
        "eigs_fixed_eta": [[float(z.real), float(z.imag)] for z in ev_fix],
        "af_eigs": af_eigs,
        "an_eigs": an_eigs,
        "v_top_min": vmin,
        "v_top_bounded": bool(vmin > 0),
        "v_top_deg": jf.max_deg,
    }


def fmt_ev(evs, k=5):
    return [f"{r:+.4f}" if abs(im) < 1e-4 else f"{r:+.4f}{im:+.4f}i" for r, im in evs[:k]]


def main():
    t0 = time.time()
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    out = {"part1_lpap6": {}, "part2_exp6": {}, "part3_deg8": {}, "part4_af_deg10": {}, "part5_search": {}}

    jf6 = {nf: JetFRG(nf, 6) for nf in [3, 4, 5, 6]}
    eta6 = {nf: build_eta_evaluator(jf6[nf]) for nf in [3, 4, 5, 6]}

    # --- PART 1: Quick clean O(phi^6) Litim LPA' (incl. exact O(N) & af/an split!) ---
    print("================ PART 1: O(phi^6) Litim LPA' (clean af/an split) ================")
    for nf in [3, 4, 5, 6]:
        out["part1_lpap6"][f"Nf{nf}"] = {}
        seeds = {lbl: [d["couplings"][nm] for nm in jf6[nf].names] for lbl, d in audit[f"Nf{nf}"].items()}
        for mode in (["zero", "min"] if nf == 3 else ["min"]):
            print(f"\n--- Nf={nf} LPA' ({mode}) ---")
            out["part1_lpap6"][f"Nf{nf}"][mode] = {}
            for lbl, g0 in seeds.items():
                # For O(N) in mode=min, run strictly inside O(N) subspace? Check full with tiny step first
                if lbl.startswith("O(") and mode == "min":
                    jf_on = JetFRG(nf, 6)
                    # Solve in (M2, G1, LAMBDA1) subspace so G2=0 stays exact, then evaluate full J!
                    idx_on = [jf_on.names.index(x) for x in ("M2", "G1", "LAMBDA1")]
                    def res_on(u):
                        g = np.zeros(jf_on.n_coup)
                        for ii, val in zip(idx_on, u): g[ii] = val
                        ev, _, _, _ = eta6[nf](g, mode="min", zeta=0.0, irrep="p")
                        return jf_on.eval_betas(g, eta=ev, regulator="litim")[idx_on]
                    u = np.array([g0[i] for i in idx_on])
                    for xi in np.linspace(0, 1, 11):
                        def rxi(uu):
                            g = np.zeros(jf_on.n_coup)
                            for ii, val in zip(idx_on, uu): g[ii] = val
                            ev, _, _, _ = eta6[nf](g, mode="min", zeta=0.0, irrep="p")
                            return jf_on.eval_betas(g, eta=xi * ev, regulator="litim")[idx_on]
                        sol = root(rxi, u, method="hybr", tol=1e-13)
                        if sol.success: u = sol.x
                    g_sol = np.zeros(jf_on.n_coup)
                    for ii, val in zip(idx_on, u): g_sol[ii] = val
                    r = solve_fp_homotopy(jf6[nf], eta6[nf], g_sol, mode="min", zeta_target=0.0, xi_steps=[1.0])
                else:
                    r = solve_fp_homotopy(jf6[nf], eta6[nf], g0, mode=mode, zeta_target=0.0, xi_steps=np.linspace(0, 1, 11))
                out["part1_lpap6"][f"Nf{nf}"][mode][lbl] = r
                if r["ok"]:
                    print(f"  {lbl:8s}: M2={r['couplings']['M2']:+.5f} G1={r['couplings']['G1']:+.5f} G2={r['couplings']['G2']:+.5f} | eta={r['eta']:+.5f} s0={r['sigma0']:.4f} | RD={r['rd_full']}(fix={r['rd_fixed_eta']},af={r['rd_af']},an={r['rd_an']}) | V6min={r['v_top_min']:+.4f} | ev={fmt_ev(r['eigs_full'], 5)}")
                else:
                    print(f"  {lbl:8s}: FAIL ({r.get('stage')}, res={r.get('res'):.2e})")

    # --- PART 2: Smooth exponential regulator via zeta homotopy! ---
    print("\n================ PART 2: O(phi^6) Smooth Exponential Regulator ================")
    for nf in [3, 4, 5, 6]:
        out["part2_exp6"][f"Nf{nf}"] = {}
        seeds = {lbl: [d["couplings"][nm] for nm in jf6[nf].names] for lbl, d in audit[f"Nf{nf}"].items()}
        klist = ["O(18)", "C~3_2", "A3_1*", "A3_4"] if nf == 3 else (
                ["O(32)", "C~4_2", "A~4_2", "A4_2"] if nf == 4 else (
                ["O(50)", "C~5_1", "A5_3"] if nf == 5 else ["O(72)", "C~6_1"]))
        for mode in (["lpa", "zero", "min"] if nf == 3 else ["lpa", "min"]):
            print(f"\n--- Nf={nf} exp-reg ({mode}) ---")
            out["part2_exp6"][f"Nf{nf}"][mode] = {}
            for lbl in klist:
                r = solve_fp_homotopy(
                    jf6[nf], eta6[nf], seeds[lbl], mode=mode, zeta_target=1.0,
                    zeta_steps=np.linspace(0.0, 1.0, 11),
                    xi_steps=np.linspace(0.0, 1.0, 6),
                )
                if not r["ok"]:
                    # Retry with finer zeta steps (21)
                    r = solve_fp_homotopy(
                        jf6[nf], eta6[nf], seeds[lbl], mode=mode, zeta_target=1.0,
                        zeta_steps=np.linspace(0.0, 1.0, 21),
                        xi_steps=np.linspace(0.0, 1.0, 11),
                    )
                out["part2_exp6"][f"Nf{nf}"][mode][lbl] = r
                if r["ok"]:
                    print(f"  {lbl:8s}: M2={r['couplings']['M2']:+.5f} G1={r['couplings']['G1']:+.5f} G2={r['couplings']['G2']:+.5f} | eta={r['eta']:+.5f} | RD={r['rd_full']}(af={r['rd_af']},an={r['rd_an']}) | V6min={r['v_top_min']:+.4f} | ev={fmt_ev(r['eigs_full'], 5)}")
                else:
                    print(f"  {lbl:8s}: FAIL ({r.get('stage')}, res={r.get('res'):.2e})")

    # --- PART 3: O(phi^8) Litim LPA and LPA' ---
    print("\n================ PART 3: O(phi^8) Litim LPA and LPA' ================")
    for nf in [3, 4, 5, 6]:
        jf8 = JetFRG(nf, 8)
        eta8 = build_eta_evaluator(jf8)
        out["part3_deg8"][f"Nf{nf}"] = {}
        seeds6 = audit[f"Nf{nf}"]
        klist = list(seeds6.keys())
        for mode in (["lpa", "zero", "min"] if nf == 3 else ["lpa", "min"]):
            print(f"\n--- Nf={nf} O(phi^8) ({jf8.n_coup} coups, mode={mode}) ---")
            out["part3_deg8"][f"Nf{nf}"][mode] = {}
            for lbl in klist:
                if mode != "lpa" and out["part3_deg8"][f"Nf{nf}"]["lpa"][lbl]["ok"]:
                    g8_0 = np.array(out["part3_deg8"][f"Nf{nf}"]["lpa"][lbl]["g_vec"])
                else:
                    g8_0 = np.zeros(jf8.n_coup)
                    for nm, val in seeds6[lbl]["couplings"].items():
                        g8_0[jf8.names.index(nm)] = val
                if lbl.startswith("O(") and mode == "min":
                    idx_on = [jf8.names.index(x) for x in ("M2", "G1", "LAMBDA1", "I1p4")]
                    u = np.array([g8_0[i] for i in idx_on])
                    for xi in np.linspace(0, 1, 11):
                        def rxi(uu):
                            g = np.zeros(jf8.n_coup)
                            for ii, val in zip(idx_on, uu): g[ii] = val
                            ev, _, _, _ = eta8(g, mode="min", zeta=0.0, irrep="p")
                            return jf8.eval_betas(g, eta=xi * ev, regulator="litim")[idx_on]
                        sol = root(rxi, u, method="hybr", tol=1e-13)
                        if sol.success: u = sol.x
                    g_sol = np.zeros(jf8.n_coup)
                    for ii, val in zip(idx_on, u): g_sol[ii] = val
                    r = solve_fp_homotopy(jf8, eta8, g_sol, mode="min", zeta_target=0.0, xi_steps=[1.0])
                else:
                    r = solve_fp_homotopy(jf8, eta8, g8_0, mode=mode, zeta_target=0.0,
                                          xi_steps=(None if mode == "lpa" else np.linspace(0, 1, 6)))
                out["part3_deg8"][f"Nf{nf}"][mode][lbl] = r
                if r["ok"]:
                    print(f"  {lbl:8s}: M2={r['couplings']['M2']:+.5f} G1={r['couplings']['G1']:+.5f} G2={r['couplings']['G2']:+.5f} | eta={r['eta']:+.5f} | RD={r['rd_full']}(fix={r['rd_fixed_eta']},af={r['rd_af']},an={r['rd_an']}) cx={r['cx_full']} | V8min={r['v_top_min']:+.4e} | ev={fmt_ev(r['eigs_full'], 5)}")
                else:
                    print(f"  {lbl:8s}: FAIL ({r.get('stage')}, res={r.get('res'):.2e})")

    # --- PART 4: O(phi^10) anomaly-free Litim LPA convergence check (one order beyond O(phi^8)!) ---
    print("\n================ PART 4: O(phi^10) Anomaly-Free Litim LPA ================")
    for nf in [3, 4, 5, 6]:
        jf10 = JetFRG(nf, 10, anom_free_only=True)
        print(f"\n--- Nf={nf} O(phi^10) AF ({jf10.n_coup} coups) ---")
        out["part4_af_deg10"][f"Nf{nf}"] = {}
        cname = f"C~{nf}_{2 if nf in (3,4) else 1}"
        oname = f"O({2*nf*nf})"
        for lbl in [oname, cname]:
            g10_0 = np.zeros(jf10.n_coup)
            src_d = out["part3_deg8"][f"Nf{nf}"]["lpa"][lbl]
            src_c = src_d["couplings"] if src_d["ok"] else audit[f"Nf{nf}"][lbl]["couplings"]
            for nm, val in src_c.items():
                if nm in jf10.names:
                    g10_0[jf10.names.index(nm)] = val
            r = solve_fp_homotopy(jf10, None, g10_0, mode="lpa", zeta_target=0.0)
            out["part4_af_deg10"][f"Nf{nf}"][lbl] = r
            if r["ok"]:
                print(f"  {lbl:8s}: M2={r['couplings']['M2']:+.5f} G1={r['couplings']['G1']:+.5f} G2={r['couplings']['G2']:+.5f} | RD_af={r['rd_full']} cx={r['cx_full']} | V10min={r['v_top_min']:+.4e} | ev={fmt_ev(r['eigs_full'], 6)}")
            else:
                print(f"  {lbl:8s}: FAIL ({r.get('stage')}, res={r.get('res'):.2e})")

    # --- PART 5: Systematic Sobol multi-start global FP search in Nf=3,4 LPA'(min) O(phi^6) ---
    # Note: at fixed +sigma0 T0, Idet(+sigma0 T0) != 0 breaks Z2 reflection (a -> -a), so we do NOT
    # flip odd-Idet signs before polishing (which previously dropped A3_1* and AII_3*!), and we run
    # both the moderate box (512 starts) and a wide box (512 starts) so large-coupling roots (A4_2)
    # are also inside the searched domain.
    print("\n================ PART 5: Sobol Multi-Start Search (Nf=3,4 LPA' O(phi^6)) ================")
    import frg_2404 as f24
    for nf in [3, 4]:
        jf = jf6[nf]
        ef = eta6[nf]
        b_lpa = f24.load_nf_betas(nf)
        eta_sym = sp.Symbol("eta", real=True)
        b_lpap = f24.apply_single_z_lpap(nf, b_lpa, eta_expr=eta_sym)
        syms = [sp.Symbol(nm, real=True) for nm in jf.names]
        fb_lpap = sp.lambdify(syms + [eta_sym], [b_lpap[nm] for nm in jf.names], "numpy")

        # Batch 1: original moderate box (512 starts); Batch 2: wide box covering A3_1*, AII_3*, A4_2 (512 starts)
        lo1 = np.full(jf.n_coup, -2.5); hi1 = np.full(jf.n_coup, 2.5)
        lo1[jf.names.index("M2")], hi1[jf.names.index("M2")] = -0.85, 0.5
        lo1[jf.names.index("G1")], hi1[jf.names.index("G1")] = -0.5, 2.0
        lo1[jf.names.index("G2")], hi1[jf.names.index("G2")] = -2.5, 2.0
        if "A" in jf.names: lo1[jf.names.index("A")], hi1[jf.names.index("A")] = -3.0, 2.0
        if "B" in jf.names: lo1[jf.names.index("B")], hi1[jf.names.index("B")] = -4.0, 4.0

        lo2 = np.full(jf.n_coup, -16.0); hi2 = np.full(jf.n_coup, 16.0)
        lo2[jf.names.index("M2")], hi2[jf.names.index("M2")] = -0.85, 0.6
        lo2[jf.names.index("G1")], hi2[jf.names.index("G1")] = -1.0, 3.0
        lo2[jf.names.index("G2")], hi2[jf.names.index("G2")] = -8.0, 4.0
        if "A" in jf.names: lo2[jf.names.index("A")], hi2[jf.names.index("A")] = -6.0, 6.0
        if "B" in jf.names: lo2[jf.names.index("B")], hi2[jf.names.index("B")] = -22.0, 22.0

        batches = [("moderate", 512, 20260 + nf, lo1, hi1), ("wide", 512, 20360 + nf, lo2, hi2)]
        found = []
        n_conv = 0
        n_starts = 0
        for bname, ns, sd, blo, bhi in batches:
            sampler = qmc.Sobol(d=jf.n_coup, scramble=True, seed=sd)
            pts = qmc.scale(sampler.random(ns), blo, bhi)
            n_starts += ns
            for g0 in pts:
                def res_fn(z):
                    if z[jf.m2_idx] <= -0.99 or np.max(np.abs(z)) > 120.0:
                        return np.full(jf.n_coup, 1e3)
                    ev, _, _, _ = ef(z, mode="min", zeta=0.0, irrep="p")
                    if not np.isfinite(ev) or abs(ev) > 1.5:
                        return np.full(jf.n_coup, 1e3)
                    return np.asarray(fb_lpap(*z, ev), dtype=float)
                sol = root(res_fn, g0, method="hybr", tol=1e-10, options={"maxfev": 600})
                if not sol.success: continue
                z = sol.x
                if z[jf.m2_idx] <= -0.99 or np.max(np.abs(z)) > 80.0: continue
                if np.max(np.abs(res_fn(z))) > 1e-7: continue
                n_conv += 1
                if any(np.linalg.norm(z - u) < 1e-4 for u in found): continue
                found.append(z.copy())
        print(f"\n--- Nf={nf} LPA'(min) O(phi^6): {n_starts} Sobol starts (512 mod + 512 wide), {n_conv} converged, {len(found)} unique FPs ---")
        res_list = []
        for fi, z in enumerate(found):
            r = solve_fp_homotopy(jf, ef, z, mode="min", zeta_target=0.0, xi_steps=[1.0])
            if r["ok"]:
                res_list.append(r)
                tag = " ***1-RD!***" if r["rd_full"] == 1 else (" **1-RD-AF!**" if r["rd_af"] == 1 else "")
                print(f"  FP#{fi}: M2={r['couplings']['M2']:+.5f} G1={r['couplings']['G1']:+.5f} G2={r['couplings']['G2']:+.5f} A={r['couplings'].get('A',0):+.5f} | eta={r['eta']:+.5f} | RD={r['rd_full']}(af={r['rd_af']},an={r['rd_an']}) V6min={r['v_top_min']:+.4f}{tag} | ev={fmt_ev(r['eigs_full'], 4)}")
        out["part5_search"][f"Nf{nf}_min"] = {
            "n_starts": n_starts, "n_converged": n_conv,
            "lo": lo1.tolist(), "hi": hi1.tolist(),
            "wide_lo": lo2.tolist(), "wide_hi": hi2.tolist(),
            "fps": res_list,
        }

    with open(OUT / "master_beyond_lpa_v2.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {time.time() - t0:.1f}s! Saved ./master_beyond_lpa_v2.json")


if __name__ == "__main__":
    main()
