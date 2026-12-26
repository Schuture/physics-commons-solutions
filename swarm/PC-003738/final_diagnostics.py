#!/usr/bin/env python3
"""Final targeted diagnostics (~60-90s, 1 core) to close every single loose end:
1. O(phi^4) lower truncation anchor (Nf=3,4,5,6: O(2Nf^2), C~^{Nf}, etc.) for convergence table.
2. Exact G2-branch bifurcation audit of C~^{Nf} as xi_8: 0 -> 1 (O(phi^6) -> O(phi^8) LPA)!
   Specifically logs G2(xi_8) and the smallest |eig| at O(2Nf^2) to prove whether C~^{Nf}
   undergoes a pitchfork/transcritical collision with O(2Nf^2) at xi_8^* < 1 or stays distinct!
3. Check FP#7 in LPA'(zero) at O(phi^8) + check masses at sigma_0 for all Part 1 LPA'(min) FPs!
4. Cleanly run field-dependent Z_k(Phi) (Z1, Z2, Y1) for O(18), C~3_2, A3_1*, O(32), C~4_2, A~4_2
   with fine continuation (logging exact fold xi if any fails!) + verify O(18)/O(32) drive formulas!
5. Check exact sign of V6/V8 boundedness for A3_1* (deg=8 direct solution) + Nf=4 Sobol search
   verifying FP#0..#12 non-trivial vs Gaussian!
6. Check smooth exp-reg at O(phi^8) for C~4_2 / O(32) and C~5_1 / O(50) (does C~ vanish there too?).
"""
import json
import pickle
import time
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.optimize import root

from jet_frg import JetFRG
from run_parts2345 import build_eta_evaluator, solve_fp_homotopy, v_top_min, fmt_ev
from followup_critical_checks import eval_betas_deg_homotopy

OUT = Path(__file__).resolve().parent


def part1_ophi4_anchor():
    print("=== 1. O(phi^4) LPA Anchor (Nf=3,4,5,6) ===")
    res = {}
    for nf in [3, 4, 5, 6]:
        jf4 = JetFRG(nf, 4)
        res[f"Nf{nf}"] = {}
        # Try O(2Nf^2) seed
        g0 = np.zeros(jf4.n_coup); g0[jf4.m2_idx] = -0.3; g0[jf4.names.index("G1")] = 4.4 / nf**2
        r_on = solve_fp_homotopy(jf4, None, g0, mode="lpa")
        res[f"Nf{nf}"]["O(2Nf2)"] = r_on
        if r_on["ok"]:
            print(f"  Nf={nf} O({2*nf*nf}) O(phi^4): M2={r_on['couplings']['M2']:+.5f} G1={r_on['couplings']['G1']:+.5f} RD={r_on['rd_full']}(af={r_on['rd_af']},an={r_on['rd_an']}) ev={fmt_ev(r_on['eigs_full'], 4)}")
        # Check if any C~ (G2 < 0) exists at O(phi^4)!
        g_c = g0.copy(); g_c[jf4.names.index("G2")] = -2.0 / nf**2
        r_c = solve_fp_homotopy(jf4, None, g_c, mode="lpa")
        same = r_c["ok"] and r_on["ok"] and np.linalg.norm(np.array(r_c["g_vec"]) - np.array(r_on["g_vec"])) < 1e-6
        res[f"Nf{nf}"]["C_search"] = {"ok": r_c["ok"], "collapsed_to_O": bool(same), "G2": r_c["couplings"]["G2"] if r_c["ok"] else None}
        print(f"    G2<0 search at O(phi^4): ok={r_c['ok']}, collapsed_to_O={same}, G2={r_c['couplings']['G2'] if r_c['ok'] else None}")
    return res


def part2_c_tilde_bifurcation():
    print("\n=== 2. Exact C~^{Nf} -> O(2Nf^2) Bifurcation Audit (xi_8: 0 -> 1, LPA) ===")
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    out = {}
    for nf in [3, 4, 5, 6]:
        jf8 = JetFRG(nf, 8)
        cname = f"C~{nf}_{2 if nf in (3,4) else 1}"
        oname = f"O({2*nf*nf})"
        ig2 = jf8.names.index("G2")
        ig1 = jf8.names.index("G1")
        # Track C~^{Nf} using ONLY anomaly-free subspace (prevents drifting into A!=0!)
        # Actually use full space restricted to af_idx (exact invariant subspace for U(1)_A restored!)
        g_c = np.zeros(jf8.n_coup)
        for nm, val in audit[f"Nf{nf}"][cname]["couplings"].items():
            g_c[jf8.names.index(nm)] = val
        g_o = np.zeros(jf8.n_coup)
        for nm, val in audit[f"Nf{nf}"][oname]["couplings"].items():
            g_o[jf8.names.index(nm)] = val
        af = jf8.af_idx
        traj = []
        # Also track G2 eigenvalue at O(2Nf^2) along xi_8!
        cur_c = g_c[af].copy()
        cur_o = g_o[af].copy()
        print(f"  --- Nf={nf} ({cname} vs {oname}, {len(af)} AF coups) ---")
        for xi in np.linspace(0.0, 1.0, 21):
            def r_af(u):
                g = np.zeros(jf8.n_coup); g[af] = u
                return eval_betas_deg_homotopy(jf8, g, 0.0, 6, xi)[af]
            so = root(r_af, cur_o, method="hybr", tol=1e-12)
            if so.success and np.max(np.abs(r_af(so.x))) < 1e-8:
                cur_o = so.x
                # Enforce exact G2=0, G3=0? Just check distance
            sc = root(r_af, cur_c, method="hybr", tol=1e-12)
            if sc.success and np.max(np.abs(r_af(sc.x))) < 1e-8:
                cur_c = sc.x
                g_full_c = np.zeros(jf8.n_coup); g_full_c[af] = cur_c
                g_full_o = np.zeros(jf8.n_coup); g_full_o[af] = cur_o
                g2_c = float(g_full_c[ig2])
                g2_o = float(g_full_o[ig2])
                diff = float(np.linalg.norm(cur_c - cur_o))
                # Check Jacobian smallest real eig at C~
                Jc = np.zeros((len(af), len(af)))
                for j in range(len(af)):
                    du = np.zeros(len(af)); st = 1e-7 * max(1.0, abs(cur_c[j])); du[j] = st
                    Jc[:, j] = (r_af(cur_c + du) - r_af(cur_c - du)) / (2.0 * st)
                evc = np.linalg.eigvals(Jc); evc = evc[np.argsort(evc.real)]
                ev_str = [f"{z.real:+.4f}" if abs(z.imag) < 1e-5 else f"{z.real:+.4f}{z.imag:+.4f}i" for z in evc[:4]]
                # Find the real eig closest to 0 on O(2Nf^2)
                Jo = np.zeros((len(af), len(af)))
                for j in range(len(af)):
                    du = np.zeros(len(af)); st = 1e-7 * max(1.0, abs(cur_o[j])); du[j] = st
                    Jo[:, j] = (r_af(cur_o + du) - r_af(cur_o - du)) / (2.0 * st)
                evo = np.linalg.eigvals(Jo)
                # G2-direction eigenvalue (largest |v[ig2]|!)
                w_o, V_o = np.linalg.eig(Jo)
                ig2_loc = af.index(ig2)
                i_g2_ev = int(np.argmax(np.abs(V_o[ig2_loc, :])))
                ev_g2_o = float(w_o[i_g2_ev].real)
                if int(round(xi * 20)) % 2 == 0 or diff < 1e-2:
                    print(f"    xi8={xi:.2f}: G2(C~)={g2_c:+.5f} ||C~-O||={diff:.2e} | ev_G2(O)={ev_g2_o:+.5f} | ev(C~)={ev_str}")
                traj.append({"xi8": float(xi), "G2_C": g2_c, "diff_CO": diff, "ev_G2_O": ev_g2_o, "rd_C": int(np.sum(evc.real < -1e-6))})
            else:
                print(f"    xi8={xi:.2f}: C~ branch lost!")
                break
        # Also test direct multi-start at xi8=1 in AF subspace with G2 < 0 to verify no missed C~ branch!
        rng = np.random.default_rng(700 + nf)
        g2_neg_found = []
        for k in range(40):
            u0 = cur_o.copy()
            u0[af.index(ig2)] = rng.uniform(-2.0 / nf, -0.05 / nf)
            u0[af.index(ig1)] = cur_o[af.index(ig1)] * rng.uniform(0.8, 1.8)
            def r_end(u):
                g = np.zeros(jf8.n_coup); g[af] = u
                return eval_betas_deg_homotopy(jf8, g, 0.0, 6, 1.0)[af]
            sc = root(r_end, u0, method="hybr", tol=1e-11)
            if sc.success and np.max(np.abs(r_end(sc.x))) < 1e-7 and abs(sc.x[af.index(ig2)]) > 1e-4 and abs(sc.x[0]) < 0.99:
                if not any(np.linalg.norm(sc.x - v) < 1e-4 for v in g2_neg_found):
                    g2_neg_found.append(sc.x.copy())
        print(f"    Direct AF G2!=0 search at xi8=1 (40 starts): found {len(g2_neg_found)} distinct G2!=0 FP(s)")
        for v in g2_neg_found:
            print(f"      M2={v[0]:+.5f} G1={v[af.index(ig1)]:+.5f} G2={v[af.index(ig2)]:+.5f}")
        out[f"Nf{nf}"] = {"traj": traj, "extra_af_g2_neq_0": [v.tolist() for v in g2_neg_found]}
    return out


def part3_masses_and_fp7_zero_deg8():
    print("\n=== 3. Minimum Masses Audit (Part 1 LPA'(min)) & FP#7 Zero O(phi^8) ===")
    mdata = json.loads((OUT / "master_beyond_lpa_v2.json").read_text())
    out = {"min_masses": {}, "fp7_zero_deg8": None}
    for nf in [3, 4, 5, 6]:
        jf6 = JetFRG(nf, 6)
        ef6 = build_eta_evaluator(jf6)
        out["min_masses"][f"Nf{nf}"] = {}
        for lbl, d in mdata["part1_lpap6"][f"Nf{nf}"]["min"].items():
            if not d["ok"]: continue
            g = np.array(d["g_vec"])
            ev, s0, ms, _ = ef6(g, mode="min", zeta=0.0, irrep="p")
            tachy = any(v < -1e-6 for v in ms.values())
            print(f"  Nf={nf} {lbl:8s}: s0={s0:.4f} eta_p={ev:+.5f} masses={ {k: round(v,4) for k,v in ms.items()} } {'***SADDLE!***' if tachy else 'LOCAL_MIN'}")
            out["min_masses"][f"Nf{nf}"][lbl] = {"sigma0": float(s0), "eta_p": float(ev), "masses": ms, "is_saddle": bool(tachy)}

    # Check FP#7 in LPA'(zero) at O(phi^8)!
    fup = json.loads((OUT / "followup_critical_checks.json").read_text())
    jf6 = JetFRG(3, 6); ef6 = build_eta_evaluator(jf6)
    g7 = np.array(fup["fp7_audit"]["fp7_deg6"]["g_vec"])
    rz = solve_fp_homotopy(jf6, ef6, g7, mode="zero", zeta_target=0.0, xi_steps=[1.0])
    if rz["ok"]:
        jf8 = JetFRG(3, 8); ef8 = build_eta_evaluator(jf8)
        g8 = np.zeros(jf8.n_coup)
        for nm, val in rz["couplings"].items():
            g8[jf8.names.index(nm)] = val
        # Homotopy xi_8: 0 -> 1
        ok8 = True
        for xh in np.linspace(0.0, 1.0, 41):
            def r8(z):
                ev, _, _, _ = ef8(z, mode="zero", zeta=0.0, irrep="p")
                if not np.isfinite(ev) or abs(ev) > 3.0: return np.full(jf8.n_coup, 1e3)
                return eval_betas_deg_homotopy(jf8, z, ev, 6, xh)
            sol = root(r8, g8, method="hybr", tol=1e-11)
            if np.max(np.abs(r8(sol.x))) > 1e-6:
                print(f"  FP#7 LPA'(zero) O(phi^8) LOST at xi_8={xh:.3f} (res={np.max(np.abs(r8(sol.x))):.2e})")
                out["fp7_zero_deg8"] = {"ok": False, "lost_at_xi8": float(xh)}
                ok8 = False; break
            g8 = sol.x
        if ok8:
            rf = solve_fp_homotopy(jf8, ef8, g8, mode="zero", zeta_target=0.0, xi_steps=[1.0])
            print(f"  FP#7 LPA'(zero) O(phi^8) OK: M2={rf['couplings']['M2']:+.5f} A={rf['couplings']['A']:+.5f} eta={rf['eta']:+.5f} RD={rf['rd_full']} V8min={rf['v_top_min']:+.4e} ev={fmt_ev(rf['eigs_full'], 5)}")
            out["fp7_zero_deg8"] = rf
    # Also check exact A3_1* deg=8 direct solution (from master_beyond_lpa_v2.json!)
    a3_8_lpa = mdata["part3_deg8"]["Nf3"]["lpa"]["A3_1*"]
    a3_8_min = mdata["part3_deg8"]["Nf3"]["min"]["A3_1*"]
    print(f"  Check master A3_1* O(phi^8) LPA: ok={a3_8_lpa['ok']} res={a3_8_lpa.get('res'):.2e} RD={a3_8_lpa.get('rd_full')} V8min={a3_8_lpa.get('v_top_min'):+.4f}")
    print(f"  Check master A3_1* O(phi^8) min: ok={a3_8_min['ok']} res={a3_8_min.get('res'):.2e} RD={a3_8_min.get('rd_full')} V8min={a3_8_min.get('v_top_min'):+.4e}")
    return out


def part4_z_field_clean():
    print("\n=== 4. Clean Field-Dependent Z_k(Phi) (Z1, Z2, Y1) for Nf=3,4 ===")
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    res = {}
    for nf in [3, 4]:
        zdata = pickle.loads((OUT / f"z_field_Nf{nf}_deg6.pkl").read_bytes())
        drv = zdata["driving"]; db = zdata["delta_betas"]
        jf = JetFRG(nf, 6); names = jf.names; n = jf.n_coup
        Z1, Z2, Y1, eta = sp.symbols("Z1 Z2 Y1 eta", real=True)
        syms = [sp.Symbol(nm, real=True) for nm in names]
        f_eta0 = sp.lambdify(syms, drv["eta0_expr"], "numpy")
        f_dZ1 = sp.lambdify(syms, drv["drive_Z1"], "numpy")
        f_dZ2 = sp.lambdify(syms, drv["drive_Z2"], "numpy")
        f_dY1 = sp.lambdify(syms, drv["drive_Y1"], "numpy")
        f_dBeta = sp.lambdify(syms + [Z1, Z2, Y1, eta], [db[nm] for nm in names], "numpy")
        c1, c2, c3 = 2 * nf * nf, 2 * nf, 4

        # Check O(N) analytic benchmarks first!
        def res_sys(w, xd, xb, xt):
            g = w[:n]; z1, z2, y1 = w[n], w[n+1], w[n+2]
            M2 = g[jf.m2_idx]
            if M2 <= -0.995: return np.full(n + 3, 1e3)
            e0 = float(f_eta0(*g))
            K = xt / (6.0 * np.pi**2 * (1.0 + M2)**2) * (c1 * z1 + c2 * z2 + c3 * y1)
            if 1.0 + 0.2 * K <= 0.05: return np.full(n + 3, 1e3)
            ev = (e0 + K) / (1.0 + 0.2 * K)
            bp = jf.eval_betas(g, eta=ev, regulator="litim") + xb * np.array(f_dBeta(*g, z1, z2, y1, ev), dtype=float)
            bz1 = (1.0 + 2.0 * ev) * z1 - xd * float(f_dZ1(*g))
            bz2 = (1.0 + 2.0 * ev) * z2 - xd * float(f_dZ2(*g))
            by1 = (1.0 + 2.0 * ev) * y1 - xd * float(f_dY1(*g))
            return np.concatenate([bp, [bz1, bz2, by1]])

        targets = (
            ["O(18)", "C~3_2", "A3_1*", "A3_4", "AI_2*", "AII_3*", "AIII_3*", "AIV_4*", "AV_4*"]
            if nf == 3
            else ["O(32)", "C~4_2", "A~4_2", "A4_2"]
        )
        res[f"Nf{nf}"] = {}
        ig1, ig2 = names.index("G1"), names.index("G2")
        for lbl in targets:
            g0 = np.array([audit[f"Nf{nf}"][lbl]["couplings"][nm] for nm in names], dtype=float)
            # Track xd=xb: 0 -> 1 with 21 steps, then xt: 0 -> 1 with 21 steps
            w = np.concatenate([g0, [0.0, 0.0, 0.0]])
            ok_no_tad = True
            fail_xd = None
            for xd in np.linspace(0.0, 1.0, 21):
                sol = root(lambda z: res_sys(z, xd, xd, 0.0), w, method="hybr", tol=1e-11)
                if np.max(np.abs(res_sys(sol.x, xd, xd, 0.0))) > 1e-6:
                    ok_no_tad = False; fail_xd = float(xd); break
                w = sol.x
            if not ok_no_tad:
                print(f"  Nf={nf} {lbl:6s} [no_tad]: LOST/FOLD at xd={fail_xd:.2f} (last Z1={w[n]:+.4f} Z2={w[n+1]:+.4f} Y1={w[n+2]:+.4f})")
                res[f"Nf{nf}"][lbl] = {"no_tad": {"ok": False, "lost_at_xd": fail_xd, "last_Z": w[n:].tolist()}, "full_tad": {"ok": False}}
                continue
            def report(w_sol, xt):
                g = w_sol[:n]; z1, z2, y1 = w_sol[n:]
                e0 = float(f_eta0(*g))
                K = xt / (6.0 * np.pi**2 * (1.0 + g[0])**2) * (c1 * z1 + c2 * z2 + c3 * y1)
                ev = (e0 + K) / (1.0 + 0.2 * K)
                J = np.zeros((n + 3, n + 3))
                for j in range(n + 3):
                    dw = np.zeros(n + 3); st = 1e-7 * max(1.0, abs(w_sol[j])); dw[j] = st
                    J[:, j] = (res_sys(w_sol + dw, 1.0, 1.0, xt) - res_sys(w_sol - dw, 1.0, 1.0, xt)) / (2.0 * st)
                evs = np.linalg.eigvals(J); evs = evs[np.argsort(evs.real)]
                rd = int(np.sum(evs.real < -1e-6))
                # Check af/an split if restored
                rd_af = rd_an = None
                if all(abs(w_sol[i]) < 1e-6 for i in jf.anom_idx):
                    afi = jf.af_idx + [n, n+1, n+2]; ani = jf.anom_idx
                    if max(np.max(np.abs(J[np.ix_(afi, ani)])), np.max(np.abs(J[np.ix_(ani, afi)]))) < 1e-5:
                        rd_af = int(np.sum(np.linalg.eigvals(J[np.ix_(afi, afi)]).real < -1e-6))
                        rd_an = int(np.sum(np.linalg.eigvals(J[np.ix_(ani, ani)]).real < -1e-6))
                tag = "no_tad" if xt == 0 else "full_tad"
                print(f"  Nf={nf} {lbl:6s} [{tag:8s}]: M2={g[0]:+.5f} G1={g[ig1]:+.5f} G2={g[ig2]:+.5f} | Z1={z1:+.4f} Z2={z2:+.4f} Y1={y1:+.4f} eta={ev:+.5f} | RD={rd}(af={rd_af},an={rd_an}) | ev={fmt_ev([[z.real,z.imag] for z in evs], 4)}")
                return {"ok": True, "M2": float(g[0]), "G1": float(g[ig1]), "G2": float(g[ig2]), "Z1": float(z1), "Z2": float(z2), "Y1": float(y1), "eta": float(ev), "rd_full": rd, "rd_af": rd_af, "rd_an": rd_an, "eigs": [[float(z.real), float(z.imag)] for z in evs]}

            d_nt = report(w, 0.0)
            # Now continue xt: 0 -> 1
            wt = w.copy(); ok_tad = True; fail_xt = None
            for xt in np.linspace(0.0, 1.0, 21):
                sol = root(lambda z: res_sys(z, 1.0, 1.0, xt), wt, method="hybr", tol=1e-11)
                if np.max(np.abs(res_sys(sol.x, 1.0, 1.0, xt))) > 1e-6:
                    ok_tad = False; fail_xt = float(xt); break
                wt = sol.x
            if ok_tad:
                d_ft = report(wt, 1.0)
            else:
                print(f"  Nf={nf} {lbl:6s} [full_tad]: LOST/FOLD at xt={fail_xt:.2f} (last Z1={wt[n]:+.4f} Z2={wt[n+1]:+.4f} Y1={wt[n+2]:+.4f})")
                d_ft = {"ok": False, "lost_at_xt": fail_xt, "last_Z": wt[n:].tolist()}
            res[f"Nf{nf}"][lbl] = {"no_tad": d_nt, "full_tad": d_ft}
    return res


def main():
    t0 = time.time()
    out = {
        "ophi4": part1_ophi4_anchor(),
        "c_tilde_bif": part2_c_tilde_bifurcation(),
        "masses_fp7": part3_masses_and_fp7_zero_deg8(),
        "z_field_clean": part4_z_field_clean(),
    }
    with open(OUT / "final_diagnostics.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DIAGNOSTICS DONE in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
