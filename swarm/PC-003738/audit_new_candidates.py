#!/usr/bin/env python3
"""Rigorous audit of newly discovered candidate fixed points from comprehensive_searches.py:
  1. Smooth-exponential O(Phi^6) Nf=4 near-pole RD_full=1 roots:
     - exp_Nf4_#0: M2=-0.9799, A=0, RD_full=1 (af=0, an=1), V6=+0.0472
     - exp_Nf4_#1: M2=-0.9708, A=-0.1445, RD_full=1, V6=+0.0558
     Tests:
       (a) Quadrature convergence (n_u=120, 300, 600 vs exact scipy.integrate.quad)
       (b) Regulator homotopy zeta: 1 -> 0 (exp -> Litim)
       (c) Smooth-exp LPA'(min) homotopy xi: 0 -> 1 (checking sigma0, masses, eta_pi)
       (d) Smooth-exp O(Phi^8) homotopy xi_8: 0 -> 1 (checking truncation survival)
  2. Bounded new O(Phi^8) Litim LPA roots:
     - Nf=3 deg8 #2 (axial-breaking, V8=+0.7155, RD=4) -> backward xi_8: 1->0 & LPA'(min)
     - Nf=4 deg8 #1 (anomaly-free, V8=+0.0409, RD=4) -> backward xi_8: 1->0 & LPA'(min)
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import root

from comprehensive_searches import FastJet, polish_and_audit, build_fast_eta_litim
from followup_critical_checks import eval_betas_deg_homotopy
from jet_frg import JetFRG
from run_parts2345 import build_eta_evaluator, fmt_ev, v_top_min
from smooth_reg_engine import T_exp, exp_reg_dot_terms

OUT = Path(__file__).resolve().parent


def T_exp_quad(r: int, M2: float, eta: float = 0.0) -> float:
    def integrand(u):
        y = u * u
        yr, m2y2rp, p, _, _ = exp_reg_dot_terms(y)
        return 2.0 * u * u * (-eta * yr + m2y2rp) / ((p + M2) ** (r + 1))

    val, _ = quad(integrand, 0.0, 9.0, epsabs=1e-13, epsrel=1e-12, limit=400)
    return float(val / (8.0 * np.pi**2))


def eval_betas_exp_quad(jf: JetFRG, g: np.ndarray, eta: float = 0.0) -> np.ndarray:
    """Exact adaptive-quadrature smooth-exp beta evaluation (zero fixed-grid bias)."""
    g = np.asarray(g, dtype=float)
    M2 = g[jf.m2_idx]
    out = ((jf.degs - 6.0) * 0.5 + jf.degs * 0.5 * eta) * g
    Tr_cache = {}
    for deg, dm in jf.deg_maps.items():
        idxs = dm["idxs"]
        rhs = np.zeros(len(idxs))
        for ri, b_list in enumerate(dm["rays"]):
            val = 0.0
            for s, mult, by_k in b_list:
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
                min_k = min(Mk.keys())
                rmax = deg // min_k
                P = {k: M for k, M in Mk.items() if k <= deg}
                for r in range(1, rmax + 1):
                    if deg in P:
                        if r not in Tr_cache:
                            Tr_cache[r] = T_exp_quad(r, M2, eta=eta)
                        val += mult * ((-1.0) ** r) * Tr_cache[r] * float(np.trace(P[deg]))
                    if r == rmax:
                        break
                    newP = {}
                    for k1, A in P.items():
                        for k2, B in Mk.items():
                            ks = k1 + k2
                            if ks <= deg:
                                prod = A @ B
                                newP[ks] = newP[ks] + prod if ks in newP else prod
                    P = newP
            rhs[ri] = val
        out[idxs] += dm["A_inv"] @ rhs
    return out


def audit_exp_nf4_candidates():
    p6 = json.loads((OUT / "_part_deg6.json").read_text()) if (OUT / "_part_deg6.json").exists() else json.loads((OUT / "comprehensive_searches.json").read_text())
    fps = p6["deg6_exp_lpa_Nf4"]["nontrivial_fps"]
    cands = [(f"exp_Nf4_rd1_{i}", d) for i, d in enumerate(fps) if d["rd_full"] == 1]

    jf6 = JetFRG(4, 6)
    fj6 = FastJet(jf6)
    ef6 = build_eta_evaluator(jf6)

    jf8 = JetFRG(4, 8)
    fj8 = FastJet(jf8)

    out = {}
    for cname, d in cands:
        print(f"\n================ AUDITING {cname} (M2={d['couplings']['M2']:+.6f}, A={d['couplings']['A']:+.6f}) ================")
        g0 = np.array(d["g_vec"], dtype=float)
        res = {"seed_deg6": d}

        # (a) Quadrature convergence check: n_u=120 vs 300 vs 600 vs exact adaptive quad!
        quad_checks = {}
        for nu in (120, 300, 600):
            r_nu = float(np.max(np.abs(fj6.eval_betas(g0, eta=0.0, regulator="exp", n_u=nu))))
            sol = root(lambda z: fj6.eval_betas(z, eta=0.0, regulator="exp", n_u=nu), g0, method="hybr", tol=1e-13)
            g_nu = sol.x
            r_post = float(np.max(np.abs(fj6.eval_betas(g_nu, eta=0.0, regulator="exp", n_u=nu))))
            quad_checks[f"n_u={nu}"] = {
                "res_at_g0": r_nu,
                "res_polished": r_post,
                "M2": float(g_nu[0]),
                "A": float(g_nu[jf6.names.index("A")]),
                "shift_from_g0": float(np.linalg.norm(g_nu - g0)),
            }
            print(f"  [quad n_u={nu:3d}] res(g0)={r_nu:.2e}, polished M2={g_nu[0]:+.8f}, shift={np.linalg.norm(g_nu-g0):.2e}, res={r_post:.2e}")
        # Exact adaptive quad residual at n_u=600 polished root + polish with quad
        g_ref = root(lambda z: fj6.eval_betas(z, eta=0.0, regulator="exp", n_u=600), g0, method="hybr", tol=1e-13).x
        r_quad_at_600 = float(np.max(np.abs(eval_betas_exp_quad(jf6, g_ref, 0.0))))
        sol_q = root(lambda z: eval_betas_exp_quad(jf6, z, 0.0), g_ref, method="hybr", tol=1e-12)
        gq = sol_q.x
        rq = float(np.max(np.abs(eval_betas_exp_quad(jf6, gq, 0.0))))
        # Recompute Jacobian with n_u=600 at gq
        J = np.zeros((jf6.n_coup, jf6.n_coup))
        for j in range(jf6.n_coup):
            dg = np.zeros(jf6.n_coup); st = 1e-7 * max(1.0, abs(gq[j])); dg[j] = st
            J[:, j] = (fj6.eval_betas(gq + dg, 0.0, "exp", 600) - fj6.eval_betas(gq - dg, 0.0, "exp", 600)) / (2.0 * st)
        evq = np.linalg.eigvals(J); evq = evq[np.argsort(evq.real)]
        quad_checks["adaptive_quad"] = {
            "res_at_nu600": r_quad_at_600,
            "res_polished": rq,
            "M2": float(gq[0]),
            "G1": float(gq[jf6.names.index("G1")]),
            "G2": float(gq[jf6.names.index("G2")]),
            "A": float(gq[jf6.names.index("A")]),
            "g_vec": gq.tolist(),
            "rd_full": int(np.sum(evq.real < -1e-6)),
            "eigs_full": [[float(z.real), float(z.imag)] for z in evq],
            "nu_eff": float(-1.0 / evq[0].real) if evq[0].real < 0 else None,
        }
        print(f"  [adaptive quad] res(nu600)={r_quad_at_600:.2e}, res_pol={rq:.2e}, M2={gq[0]:+.8f}, RD={quad_checks['adaptive_quad']['rd_full']}, nu_eff={quad_checks['adaptive_quad']['nu_eff']:.5f}, ev={fmt_ev(quad_checks['adaptive_quad']['eigs_full'], 5)}")
        res["quad_checks"] = quad_checks

        # (b) Backward regulator homotopy zeta: 1 -> 0 (exp -> Litim) with continuity guard!
        g_cur = gq.copy()
        zt = 1.0
        step = 0.005
        traj_zeta = []
        lost_zeta = None
        while zt > 1e-12:
            zn = max(0.0, zt - step)
            def r_z(z):
                if z[0] <= -0.9995 or np.max(np.abs(z)) > 150.0:
                    return np.full(jf6.n_coup, 1e4)
                return (1.0 - zn) * fj6.eval_betas(z, 0.0, "litim") + zn * fj6.eval_betas(z, 0.0, "exp", 400)
            sol = root(r_z, g_cur, method="hybr", tol=1e-11)
            rm = float(np.max(np.abs(r_z(sol.x))))
            jump = float(np.linalg.norm(sol.x - g_cur))
            if rm < 1e-6 and sol.x[0] > -0.9995 and jump < 0.2:
                zt = zn
                g_cur = sol.x
                traj_zeta.append({"zeta": float(zt), "M2": float(g_cur[0]), "G1": float(g_cur[1]), "A": float(g_cur[jf6.names.index("A")])})
                step = min(0.02, step * 1.2)
            else:
                step *= 0.5
                if step < 1e-4:
                    lost_zeta = float(zt)
                    break
        if lost_zeta is not None:
            print(f"  [zeta homotopy exp->Litim] LOST/POLE-FOLD at zeta={lost_zeta:.4f} (last M2={g_cur[0]:+.6f}, G1={g_cur[1]:+.5f})")
            res["zeta_to_litim"] = {"ok": False, "lost_at_zeta": lost_zeta, "last_M2": float(g_cur[0]), "n_steps": len(traj_zeta)}
        else:
            print(f"  [zeta homotopy exp->Litim] REACHED Litim! M2={g_cur[0]:+.6f} G1={g_cur[1]:+.5f} A={g_cur[jf6.names.index('A')]:+.5f}")
            res["zeta_to_litim"] = {"ok": True, "litim_g": g_cur.tolist(), "M2": float(g_cur[0])}

        # (c) Smooth-exp LPA'(min): evaluate eta_pi directly at gq first, then try xi: 0 -> 1!
        eta0_val, sig0_val, ms0, etad0 = ef6(gq, mode="min", zeta=1.0, irrep="p")
        print(f"  [exp LPA'(min) at LPA point] sigma0={sig0_val:.6f}, eta_p={eta0_val}, masses={ {k: round(v, 5) for k, v in ms0.items()} }")
        g_cur = gq.copy()
        xi = 0.0
        step = 0.05
        lost_xi = None
        while xi < 1.0 - 1e-12:
            xn = min(1.0, xi + step)
            def r_xi(z):
                if z[0] <= -0.999 or np.max(np.abs(z)) > 150.0:
                    return np.full(jf6.n_coup, 1e4)
                ev, _, _, _ = ef6(z, mode="min", zeta=1.0, irrep="p")
                if not np.isfinite(ev) or abs(ev) > 5.0:
                    return np.full(jf6.n_coup, 1e4)
                return fj6.eval_betas(z, eta=xn * ev, regulator="exp", n_u=300)
            sol = root(r_xi, g_cur, method="hybr", tol=1e-10)
            rm = float(np.max(np.abs(r_xi(sol.x))))
            if rm < 1e-6 and sol.x[0] > -0.999:
                xi = xn
                g_cur = sol.x
                step = min(0.1, step * 1.2)
            else:
                step *= 0.5
                if step < 5e-4:
                    lost_xi = float(xi)
                    break
        if lost_xi is not None:
            ev_last, s_last, ms_last, _ = ef6(g_cur, mode="min", zeta=1.0, irrep="p")
            print(f"  [exp LPA'(min) homotopy] LOST at xi={lost_xi:.4f} (last M2={g_cur[0]:+.6f}, eta={ev_last})")
            res["exp_lpap_min"] = {"ok": False, "eta_at_lpa": float(eta0_val) if np.isfinite(eta0_val) else None, "sigma0_at_lpa": float(sig0_val), "masses_at_lpa": ms0, "lost_at_xi": lost_xi, "last_eta": float(ev_last) if np.isfinite(ev_last) else None}
        else:
            ev_f, s_f, ms_f, _ = ef6(g_cur, mode="min", zeta=1.0, irrep="p")
            # compute Jacobian
            def r_full(z):
                ev, _, _, _ = ef6(z, mode="min", zeta=1.0, irrep="p")
                return fj6.eval_betas(z, eta=ev, regulator="exp", n_u=300)
            Jm = np.zeros((jf6.n_coup, jf6.n_coup))
            for j in range(jf6.n_coup):
                dg = np.zeros(jf6.n_coup); st = 1e-7 * max(1.0, abs(g_cur[j])); dg[j] = st
                Jm[:, j] = (r_full(g_cur + dg) - r_full(g_cur - dg)) / (2.0 * st)
            evm = np.linalg.eigvals(Jm); evm = evm[np.argsort(evm.real)]
            v6m, _, _ = v_top_min(jf6, g_cur)
            print(f"  [exp LPA'(min) OK] M2={g_cur[0]:+.6f}, eta={ev_f:+.5f}, s0={s_f:.5f}, RD={int(np.sum(evm.real<-1e-6))}, V6={v6m:+.4f}, masses={ {k: round(v,4) for k,v in ms_f.items()} }, ev={fmt_ev([[z.real,z.imag] for z in evm], 4)}")
            res["exp_lpap_min"] = {
                "ok": True, "M2": float(g_cur[0]), "eta": float(ev_f), "sigma0": float(s_f),
                "masses": ms_f, "rd_full": int(np.sum(evm.real < -1e-6)), "v_top_min": float(v6m),
                "eigs_full": [[float(z.real), float(z.imag)] for z in evm],
            }

        # (d) Smooth-exp O(Phi^8) homotopy xi_8: 0 -> 1 with continuity guard!
        g8 = np.zeros(jf8.n_coup)
        for i, nm in enumerate(jf6.names):
            g8[jf8.names.index(nm)] = gq[i]
        hi_mask = jf8.degs > 6
        canon_fac = (jf8.degs - 6.0) * 0.5
        xh = 0.0
        step = 0.005
        lost_x8 = None
        while xh < 1.0 - 1e-12:
            xn = min(1.0, xh + step)
            def r8(z):
                if z[0] <= -0.9995 or np.max(np.abs(z)) > 200.0:
                    return np.full(jf8.n_coup, 1e4)
                bf = fj8.eval_betas(z, eta=0.0, regulator="exp", n_u=300)
                if xn == 1.0:
                    return bf
                out_b = bf.copy()
                c_hi = canon_fac[hi_mask] * z[hi_mask]
                out_b[hi_mask] = c_hi + xn * (bf[hi_mask] - c_hi)
                return out_b
            sol = root(r8, g8, method="hybr", tol=1e-10)
            rm = float(np.max(np.abs(r8(sol.x))))
            jump = float(np.linalg.norm(sol.x - g8))
            if rm < 1e-6 and sol.x[0] > -0.9995 and jump < 0.4:
                xh = xn
                g8 = sol.x
                step = min(0.05, step * 1.2)
            else:
                step *= 0.5
                if step < 1e-4:
                    lost_x8 = float(xh)
                    break
        if lost_x8 is not None:
            print(f"  [exp O(Phi^8) homotopy] LOST at xi_8={lost_x8:.4f} (last M2={g8[0]:+.6f})")
            res["exp_deg8"] = {"ok": False, "lost_at_xi8": lost_x8, "last_M2": float(g8[0])}
        else:
            J8 = np.zeros((jf8.n_coup, jf8.n_coup))
            for j in range(jf8.n_coup):
                dg = np.zeros(jf8.n_coup); st = 1e-7 * max(1.0, abs(g8[j])); dg[j] = st
                J8[:, j] = (fj8.eval_betas(g8 + dg, 0.0, "exp", 300) - fj8.eval_betas(g8 - dg, 0.0, "exp", 300)) / (2.0 * st)
            ev8 = np.linalg.eigvals(J8); ev8 = ev8[np.argsort(ev8.real)]
            v8, _, _ = v_top_min(jf8, g8)
            print(f"  [exp O(Phi^8) OK] M2={g8[0]:+.6f}, G1={g8[1]:+.5f}, A={g8[jf8.names.index('A')]:+.5f}, RD={int(np.sum(ev8.real<-1e-6))}, V8={v8:+.3e}, ev={fmt_ev([[z.real,z.imag] for z in ev8], 5)}")
            res["exp_deg8"] = {
                "ok": True, "M2": float(g8[0]), "A": float(g8[jf8.names.index("A")]),
                "rd_full": int(np.sum(ev8.real < -1e-6)), "v_top_min": float(v8),
                "eigs_full": [[float(z.real), float(z.imag)] for z in ev8],
            }
        out[cname] = res
    return out


def audit_bounded_deg8_new():
    out = {}
    for nf, pfile, idx in [(3, "_part_deg8_nf3.json", 2), (4, "_part_deg8_nf4.json", 1)]:
        p = OUT / pfile if (OUT / pfile).exists() else OUT / "comprehensive_searches.json"
        if not p.exists():
            continue
        data = json.loads(p.read_text())
        key = f"deg8_litim_lpa_Nf{nf}"
        if key not in data:
            continue
        fp = data[key]["nontrivial_fps"][idx]
        jf8 = JetFRG(nf, 8)
        fj8 = FastJet(jf8)
        ef8 = build_fast_eta_litim(jf8)
        g8 = np.array(fp["g_vec"], dtype=float)
        print(f"\n=== Bounded new O(Phi^8) Nf={nf} #{idx}: M2={fp['couplings']['M2']:+.5f}, A={fp['couplings']['A']:+.5f}, RD={fp['rd_full']}, V8={fp['v_top_min']:+.4f} ===")
        # Backward homotopy xi_8: 1 -> 0 to O(Phi^6)
        hi_mask = jf8.degs > 6
        canon_fac = (jf8.degs - 6.0) * 0.5
        g_cur = g8.copy()
        xh = 1.0; step = 0.05; lost = None
        while xh > 1e-12:
            xn = max(0.0, xh - step)
            def r8(z):
                if z[0] <= -0.995 or np.max(np.abs(z)) > 200.0:
                    return np.full(jf8.n_coup, 1e4)
                bf = fj8.eval_betas(z, 0.0, "litim")
                out_b = bf.copy()
                c_hi = canon_fac[hi_mask] * z[hi_mask]
                out_b[hi_mask] = c_hi + xn * (bf[hi_mask] - c_hi)
                return out_b
            sol = root(r8, g_cur, method="hybr", tol=1e-11)
            if float(np.max(np.abs(r8(sol.x)))) < 1e-6 and sol.x[0] > -0.995:
                xh = xn; g_cur = sol.x; step = min(0.1, step * 1.2)
            else:
                step *= 0.5
                if step < 2e-4:
                    lost = float(xh); break
        if lost is not None:
            print(f"  Backward xi_8 -> 0 LOST at xi_8={lost:.4f} (truncation-induced O(Phi^8) branch!)")
            back = {"ok": False, "lost_at_xi8": lost}
        else:
            print(f"  Backward xi_8 -> 0 REACHED O(Phi^6): M2={g_cur[0]:+.5f} G1={g_cur[1]:+.5f} G2={g_cur[2]:+.5f} A={g_cur[jf8.names.index('A')]:+.5f}")
            back = {"ok": True, "M2": float(g_cur[0]), "G1": float(g_cur[jf8.names.index("G1")]), "G2": float(g_cur[jf8.names.index("G2")]), "A": float(g_cur[jf8.names.index("A")])}
        # Also LPA'(min) continuation
        r_min = polish_and_audit(jf8, fj8, ef8, g8, mode="min", regulator="litim")
        if r_min["ok"]:
            print(f"  LPA'(min): M2={r_min['couplings']['M2']:+.5f} eta={r_min['eta']:+.5f} RD={r_min['rd_full']} V8={r_min['v_top_min']:+.4f}")
        else:
            print("  LPA'(min): direct polish failed")
        out[f"Nf{nf}_fp{idx}"] = {"lpa": fp, "backward_to_deg6": back, "lpap_min": r_min}
    return out


def main():
    t0 = time.time()
    out = {
        "exp_nf4_rd1_audit": audit_exp_nf4_candidates(),
        "bounded_deg8_new_audit": audit_bounded_deg8_new(),
    }
    (OUT / "audit_new_candidates.json").write_text(json.dumps(out, indent=2))
    print(f"\nSaved audit_new_candidates.json in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
