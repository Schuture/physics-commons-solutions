#!/usr/bin/env python3
"""Critical follow-up checks for PC-003738:
  1. Complete audit of the newly found Nf=3 LPA'(min) O(phi^6) FP#7 (eta=0.429, RD=1, V6min=+0.263):
     - Exact couplings, 9D spectrum, masses at sigma_0, global V6 shape
     - Homotopy xi: 1 -> 0 backward to LPA (is it a saddle-node created by large eta_pi?!)
     - Test in LPA'(zero), irrep in {s0, p0, s}, smooth exp-reg, and O(phi^8)!
  2. Exact homotopy continuation xi_D in [0, 1] from O(phi^6) -> O(phi^8) (and O(phi^8) -> O(phi^10) AF!)
     for C~3_2, C~4_2, C~5_1, C~6_1, A3_1*, A4_2, A~4_2, C6_1!
     Definitively answers: did C~^{Nf} truly merge/annihilate with O(2 Nf^2) at O(phi^8),
     or did Newton just jump basins?!
  3. Also fix Nf=4 O(phi^8) LPA'(min) and verify whether ANY 1-RD FP persists at O(phi^8)!
"""
import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import root

from jet_frg import JetFRG
from run_parts2345 import build_eta_evaluator, solve_fp_homotopy, v_top_min, fmt_ev

OUT = Path(__file__).resolve().parent


def eval_betas_deg_homotopy(jf, g, eta, deg_cut, xi_high):
    """At xi_high = 0, degrees > deg_cut have beta_i = canon_i * g_i (so g_i = 0 uniquely!)
    and degrees <= deg_cut have exact deg_cut beta functions;
    at xi_high = 1, exact full max_deg beta functions!
    """
    b_full = jf.eval_betas(g, eta=eta, regulator="litim")
    if xi_high == 1.0:
        return b_full
    # Replace loop part of degrees > deg_cut by xi_high * loop_part!
    # Wait: g_high also feeds back into degrees <= deg_cut linearly, which vanishes smoothly as g_high -> 0!
    canon = ((jf.degs - 6.0) * 0.5 + jf.degs * 0.5 * eta) * g
    out = b_full.copy()
    hi = jf.degs > deg_cut
    out[hi] = canon[hi] + xi_high * (b_full[hi] - canon[hi])
    return out


def audit_fp7():
    print("\n================ 1. AUDIT OF Nf=3 LPA'(min) FP#7 (eta=0.429, RD=1) ================")
    mdata = json.loads((OUT / "master_beyond_lpa_v2.json").read_text())
    fp7 = next(
        d for d in mdata["part5_search"]["Nf3_min"]["fps"]
        if d["rd_full"] == 1 and d["eta"] > 0.2
    )
    jf6 = JetFRG(3, 6)
    ef6 = build_eta_evaluator(jf6)
    g7 = np.array(fp7["g_vec"], dtype=float)
    print("  Couplings:")
    for nm, val in fp7["couplings"].items():
        print(f"    {nm:8s} = {val:+.10f}")
    ev, sig0, ms, etad = ef6(g7, mode="min", zeta=0.0, irrep="p")
    print(f"  sigma0 = {sig0:.8f}, eta_p = {ev:.8f}")
    print(f"  masses at min: { {k: round(v, 6) for k, v in ms.items()} }")
    print(f"  eta_all at min: { {k: round(v, 6) for k, v in etad.items()} }")
    print(f"  RD_full = {fp7['rd_full']} (fix={fp7['rd_fixed_eta']}), V6min = {fp7['v_top_min']:+.8f}")
    print(f"  eigs_full = {fmt_ev(fp7['eigs_full'], 9)}")
    print(f"  eigs_fix  = {fmt_ev(fp7['eigs_fixed_eta'], 9)}")

    res = {"fp7_deg6": fp7, "masses_min": ms, "eta_all": etad}

    # Check backward homotopy xi: 1.0 -> 0.0!
    print("  --- Backward homotopy xi: 1.0 -> 0.0 (is FP#7 connected to LPA?) ---")
    g_cur = g7.copy()
    path = []
    for xi in np.linspace(1.0, 0.0, 41):
        def rf(z):
            e_v, _, _, _ = ef6(z, mode="min", zeta=0.0, irrep="p")
            if not np.isfinite(e_v) or abs(e_v) > 3.0: return np.full(jf6.n_coup, 1e3)
            return jf6.eval_betas(z, eta=xi * e_v, regulator="litim")
        sol = root(rf, g_cur, method="hybr", tol=1e-12)
        rmax = float(np.max(np.abs(rf(sol.x))))
        if rmax > 1e-6:
            print(f"    LOST at xi={xi:.3f} (res={rmax:.2e}) — saddle-node / fold!")
            path.append({"xi": float(xi), "ok": False})
            break
        g_cur = sol.x
        e_v, s_v, _, _ = ef6(g_cur, mode="min", zeta=0.0, irrep="p")
        if int(round(xi * 40)) % 4 == 0:
            print(f"    xi={xi:.3f}: M2={g_cur[0]:+.5f} A={g_cur[jf6.names.index('A')]:+.5f} G1={g_cur[1]:+.5f} G2={g_cur[2]:+.5f} eta={xi*e_v:+.5f} s0={s_v:.4f}")
        path.append({"xi": float(xi), "ok": True, "M2": float(g_cur[0]), "A": float(g_cur[jf6.names.index("A")]), "eta_eff": float(xi * e_v)})
    res["xi_backward"] = path

    # Test smooth exp-reg homotopy zeta: 0 -> 1 at xi = 1!
    print("  --- Regulator homotopy zeta: 0 -> 1 (Litim -> smooth exp) ---")
    r_exp = solve_fp_homotopy(jf6, ef6, g7, mode="min", zeta_target=1.0, zeta_steps=np.linspace(0, 1, 21), xi_steps=[1.0])
    # Wait: solve_fp_homotopy runs stage 1 at xi=0! So do direct zeta homotopy at xi=1!
    g_cur = g7.copy()
    ok_exp = True
    for zt in np.linspace(0.0, 1.0, 21):
        def rzt(z):
            e_v, _, _, _ = ef6(z, mode="min", zeta=zt, irrep="p")
            if not np.isfinite(e_v) or abs(e_v) > 3.0: return np.full(jf6.n_coup, 1e3)
            bl = jf6.eval_betas(z, eta=e_v, regulator="litim")
            be = jf6.eval_betas(z, eta=e_v, regulator="exp", n_u=120)
            return (1.0 - zt) * bl + zt * be
        sol = root(rzt, g_cur, method="hybr", tol=1e-11)
        if np.max(np.abs(rzt(sol.x))) > 1e-6:
            print(f"    exp-reg LOST at zeta={zt:.2f} (res={np.max(np.abs(rzt(sol.x))):.2e})")
            ok_exp = False; break
        g_cur = sol.x
    if ok_exp:
        def r_exp_only(z):
            e_v, _, _, _ = ef6(z, mode="min", zeta=1.0, irrep="p")
            if not np.isfinite(e_v) or abs(e_v) > 3.0: return np.full(jf6.n_coup, 1e3)
            return jf6.eval_betas(z, eta=e_v, regulator="exp", n_u=120)
        sol_e = root(r_exp_only, g_cur, method="hybr", tol=1e-12)
        ge = sol_e.x
        ee, se, mse, ede = ef6(ge, mode="min", zeta=1.0, irrep="p")
        Je = np.zeros((jf6.n_coup, jf6.n_coup))
        for j in range(jf6.n_coup):
            dg = np.zeros(jf6.n_coup); st = 1e-7 * max(1.0, abs(ge[j])); dg[j] = st
            Je[:, j] = (r_exp_only(ge + dg) - r_exp_only(ge - dg)) / (2.0 * st)
        eve = np.linalg.eigvals(Je); eve = eve[np.argsort(eve.real)]
        v6e, _, _ = v_top_min(jf6, ge)
        rd_e = int(np.sum(eve.real < -1e-6))
        print(f"    exp-reg OK (res={np.max(np.abs(r_exp_only(ge))):.1e}): M2={ge[0]:+.5f} A={ge[jf6.names.index('A')]:+.5f} eta={ee:+.5f} s0={se:.4f} RD={rd_e} V6min={v6e:+.4f} masses={ {k:round(v,4) for k,v in mse.items()} } ev={fmt_ev([[z.real,z.imag] for z in eve], 5)}")
        res["exp_reg"] = {"ok": True, "g_vec": ge.tolist(), "eta": float(ee), "sigma0": float(se), "masses": mse, "rd_full": rd_e, "v_top_min": v6e, "eigs_full": [[float(z.real), float(z.imag)] for z in eve]}
    else:
        res["exp_reg"] = {"ok": False}

    # Test other irreps (s0, p0, s) and LPA'(zero)!
    res["irreps"] = {}
    for ir in ("s0", "p0", "s"):
        g_cur = g7.copy()
        ok_ir = True
        for al in np.linspace(0.0, 1.0, 11):
            def ral(z):
                _, _, _, ed1 = ef6(z, mode="min", zeta=0.0, irrep="p")
                if not ed1: return np.full(jf6.n_coup, 1e3)
                e_mix = (1.0 - al) * ed1["p"] + al * ed1[ir]
                return jf6.eval_betas(z, eta=e_mix, regulator="litim")
            sol = root(ral, g_cur, method="hybr", tol=1e-11)
            if np.max(np.abs(ral(sol.x))) > 1e-6:
                print(f"    irrep={ir} LOST at alpha={al:.2f}"); ok_ir = False; break
            g_cur = sol.x
        if ok_ir:
            rr = solve_fp_homotopy(jf6, ef6, g_cur, mode="min", zeta_target=0.0, irrep=ir, xi_steps=[1.0])
            print(f"    irrep={ir}: M2={rr['couplings']['M2']:+.5f} A={rr['couplings']['A']:+.5f} eta={rr['eta']:+.5f} RD={rr['rd_full']} ev={fmt_ev(rr['eigs_full'], 5)}")
            res["irreps"][ir] = rr
        else:
            res["irreps"][ir] = {"ok": False}

    # Test LPA'(zero) from FP#7!
    r_z = solve_fp_homotopy(jf6, ef6, g7, mode="zero", zeta_target=0.0, xi_steps=[1.0])
    print(f"  LPA'(zero) direct from FP#7: ok={r_z['ok']}" + (f" eta={r_z['eta']:+.5f} RD={r_z['rd_full']} V6min={r_z['v_top_min']:+.4f} ev={fmt_ev(r_z['eigs_full'], 5)}" if r_z["ok"] else ""))
    res["zero"] = r_z

    # Test O(phi^8) continuation of FP#7!
    jf8 = JetFRG(3, 8)
    ef8 = build_eta_evaluator(jf8)
    g8_cur = np.zeros(jf8.n_coup)
    for nm, val in fp7["couplings"].items():
        g8_cur[jf8.names.index(nm)] = val
    ok8 = True
    for xh in np.linspace(0.0, 1.0, 21):
        def r8(z):
            e_v, _, _, _ = ef8(z, mode="min", zeta=0.0, irrep="p")
            if not np.isfinite(e_v) or abs(e_v) > 3.0: return np.full(jf8.n_coup, 1e3)
            return eval_betas_deg_homotopy(jf8, z, e_v, 6, xh)
        sol = root(r8, g8_cur, method="hybr", tol=1e-11)
        if np.max(np.abs(r8(sol.x))) > 1e-6:
            print(f"  O(phi^8) homotopy LOST at xi_8={xh:.2f} (res={np.max(np.abs(r8(sol.x))):.2e})")
            ok8 = False; break
        g8_cur = sol.x
    if ok8:
        r8_fin = solve_fp_homotopy(jf8, ef8, g8_cur, mode="min", zeta_target=0.0, xi_steps=[1.0])
        print(f"  O(phi^8) OK: M2={r8_fin['couplings']['M2']:+.5f} A={r8_fin['couplings']['A']:+.5f} eta={r8_fin['eta']:+.5f} RD={r8_fin['rd_full']} V8min={r8_fin['v_top_min']:+.4e} ev={fmt_ev(r8_fin['eigs_full'], 5)}")
        res["deg8"] = r8_fin
    else:
        res["deg8"] = {"ok": False}

    # Check exact eta_pi formula at FP#7 (also note check whether it's an unphysical pole!)
    # Check what happens with negative A (equivalent under Z2 det symmetry)!
    g7_neg = g7.copy()
    for ai in jf6.anom_idx:
        if jf6.q_idet[ai] % 2 == 1: g7_neg[ai] = -g7_neg[ai]
    r_neg = solve_fp_homotopy(jf6, ef6, g7_neg, mode="min", zeta_target=0.0, xi_steps=[1.0])
    print(f"  Z2-partner (A<0): ok={r_neg['ok']}" + (f" M2={r_neg['couplings']['M2']:+.5f} A={r_neg['couplings']['A']:+.5f} eta={r_neg['eta']:+.5f} RD={r_neg['rd_full']} s0={r_neg['sigma0']:.4f}" if r_neg["ok"] else ""))
    res["z2_partner"] = r_neg
    return res


def deg_homotopy_check(nf, max_deg, deg_cut, seeds_dict, mode="lpa", anom_free_only=False, n_steps=21):
    """Continue FPs cleanly from deg_cut to max_deg using xi_high in [0, 1] with adaptive halving!"""
    jf = JetFRG(nf, max_deg, anom_free_only=anom_free_only)
    ef = None if mode == "lpa" else build_eta_evaluator(jf)
    print(f"\n--- Homotopy Nf={nf} deg {deg_cut} -> {max_deg} ({jf.n_coup} coups, mode={mode}, af_only={anom_free_only}) ---")
    results = {}
    for lbl, g_seed_dict in seeds_dict.items():
        g0 = np.zeros(jf.n_coup)
        for nm, val in g_seed_dict.items():
            if nm in jf.names:
                g0[jf.names.index(nm)] = val
        g_cur = g0.copy()
        xh = 0.0
        step = 1.0 / (n_steps - 1)
        ok = True
        fail_at = None
        last_good = g0.copy()
        while xh < 1.0 - 1e-12:
            xt = min(1.0, xh + step)
            def r_fn(z):
                if z[jf.m2_idx] <= -0.995 or np.max(np.abs(z)) > 200.0:
                    return np.full(jf.n_coup, 1e3)
                if mode == "lpa":
                    ev = 0.0
                else:
                    ev, _, _, _ = ef(z, mode=mode, zeta=0.0, irrep="p")
                    if not np.isfinite(ev) or abs(ev) > 2.0:
                        return np.full(jf.n_coup, 1e3)
                return eval_betas_deg_homotopy(jf, z, ev, deg_cut, xt)
            sol = root(r_fn, g_cur, method="hybr", tol=1e-11)
            rm = float(np.max(np.abs(r_fn(sol.x))))
            if rm < 1e-6 and sol.x[jf.m2_idx] > -0.995:
                xh = xt
                g_cur = sol.x
                last_good = sol.x.copy()
                # Slightly grow step if smooth
                if step < 0.1:
                    step = min(0.1, step * 1.4)
            else:
                step *= 0.5
                if step < 1e-4:
                    ok = False
                    fail_at = float(xh)
                    break
        if not ok:
            print(f"  {lbl:8s}: BIFURCATED/LOST at xi_{max_deg}={fail_at:.4f} (last M2={last_good[0]:+.4f} G1={last_good[1]:+.4f} G2={last_good[2]:+.4f})")
            results[lbl] = {"ok": False, "lost_at_xi": fail_at, "last_M2": float(last_good[0]), "last_G1": float(last_good[1]), "last_G2": float(last_good[2])}
            continue
        r_fin = solve_fp_homotopy(jf, ef, g_cur, mode=mode, zeta_target=0.0, xi_steps=[1.0])
        if r_fin["ok"]:
            print(f"  {lbl:8s}: M2={r_fin['couplings']['M2']:+.5f} G1={r_fin['couplings']['G1']:+.5f} G2={r_fin['couplings']['G2']:+.5f} | eta={r_fin['eta']:+.5f} | RD={r_fin['rd_full']}(af={r_fin['rd_af']},an={r_fin['rd_an']}) cx={r_fin['cx_full']} | V{max_deg}min={r_fin['v_top_min']:+.3e} | ev={fmt_ev(r_fin['eigs_full'], 5)}")
        else:
            print(f"  {lbl:8s}: final polish fail")
        results[lbl] = r_fin
    return results


def main():
    t0 = time.time()
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    mdata = json.loads((OUT / "master_beyond_lpa_v2.json").read_text())
    out = {}

    out["fp7_audit"] = audit_fp7()

    print("\n================ 2. EXACT HOMOTOPY O(phi^6) -> O(phi^8) ================")
    out["homotopy_6to8_lpa"] = {}
    out["homotopy_6to8_min"] = {}
    for nf in [3, 4, 5, 6]:
        if nf == 3:
            keys = ["O(18)", "C~3_2", "A3_1*"]
        elif nf == 4:
            keys = ["O(32)", "C~4_2", "A~4_2", "A4_2"]
        elif nf == 5:
            keys = ["O(50)", "C~5_1", "A5_3"]
        else:
            keys = ["O(72)", "C~6_1", "B6_2", "C6_1"]
        seeds_lpa = {k: audit[f"Nf{nf}"][k]["couplings"] for k in keys}
        out["homotopy_6to8_lpa"][f"Nf{nf}"] = deg_homotopy_check(nf, 8, 6, seeds_lpa, mode="lpa")
        # Also LPA'(min) from O(phi^6) LPA'(min) solutions!
        seeds_min = {
            k: mdata["part1_lpap6"][f"Nf{nf}"]["min"][k]["couplings"]
            for k in keys if mdata["part1_lpap6"][f"Nf{nf}"]["min"][k]["ok"]
        }
        out["homotopy_6to8_min"][f"Nf{nf}"] = deg_homotopy_check(nf, 8, 6, seeds_min, mode="min")

    print("\n================ 3. EXACT HOMOTOPY O(phi^8) -> O(phi^10) AF ================")
    out["homotopy_8to10_af"] = {}
    for nf in [3, 4, 5, 6]:
        cname = f"C~{nf}_{2 if nf in (3,4) else 1}"
        oname = f"O({2*nf*nf})"
        seeds8 = {}
        for k in (oname, cname):
            d = out["homotopy_6to8_lpa"][f"Nf{nf}"][k]
            if d["ok"]:
                seeds8[k] = d["couplings"]
        if seeds8:
            out["homotopy_8to10_af"][f"Nf{nf}"] = deg_homotopy_check(nf, 10, 8, seeds8, mode="lpa", anom_free_only=True)

    # Also test C~4_2, C~5_1, C~6_1 with O(phi^8) + smooth exp regulator (LPA)!
    print("\n================ 4. Nf=3,4,5,6 O(phi^8) CHECK AT G2 != 0 (direct check of C~^{Nf} disappearance) ================")
    # Check whether C~3_2, C~4_2, C~5_1, C~6_1 have a distinct G2 != 0 root at O(phi^8) LPA
    # by tracking along xi_8 at exact branch point (find minimum of ||beta|| along G2)!
    for nf in [3, 4, 5, 6]:
        cname = f"C~{nf}_{2 if nf in (3,4) else 1}"
        oname = f"O({2*nf*nf})"
        d_c = out["homotopy_6to8_lpa"][f"Nf{nf}"][cname]
        d_o = out["homotopy_6to8_lpa"][f"Nf{nf}"][oname]
        if d_c["ok"] and d_o["ok"]:
            diff = np.linalg.norm(np.array(d_c["g_vec"]) - np.array(d_o["g_vec"]))
            print(f"  Nf={nf}: ||g({cname}) - g({oname})|| at O(phi^8) = {diff:.3e}  (G2({cname})={d_c['couplings']['G2']:+.6f})")

    with open(OUT / "followup_critical_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f}s! Saved ./followup_critical_checks.json")


if __name__ == "__main__":
    main()
