"""Audit Stage-1 EROT sum inputs, steady-run stationarity, and Stage-2 alpha_c shift across all 13 DNS runs.

Evaluates the full 2x2 factorial Stage-1 input decomposition of 'EROT sum'
(Lorentzian, canonical additive Gamma_{kpq} = eta_k + eta_p + eta_q, lambda = 0.36):
  1. [DNS_S]       : measured DNS E_W, measured DNS E_2D and E_w in the eddy-viscosity
                     term, and measured DNS total 3D energy spectrum E(k) = E_W(k)+E_S(k) in eta_0(k).
  2. [DNS_S_EW]    : measured DNS E_W, E_2D, E_w, with wave-only E_W(k) in eta_0(k).
  3. [SC]          : measured DNS E_W, self-consistent E_2D^{SC}, E_w^{SC} solved from
                     F_e / [2 (D_S + nu_e)], and measured DNS total E(k) in eta_0(k).
  4. [SC_W]        : strictly zero slow-mode input — measured DNS E_W only, with
                     eta_0(k) computed from wave-only spectrum E_W(k) = E(k) - E_S(k).
  5. [SC_iter]     : strictly zero slow-mode input — measured DNS E_W only, with
                     eta_0(k) iterated to a fixed point of E(k) = E_W(k) + E_S^{SC}(k).

Also computes:
  - Quantitative stationarity diagnostics (5-block SE of P_{W->S}/eps and secular
    growth fraction (dE_S/dt)/P_{W->S}) across all 13 DNS runs.
  - Measured-(8,2)-rate diagnostic across the 8 steady k_f=8 runs.
  - [SC+TSS] decomposition of the [SC] vs [DNS_S] gap on Om20_aS0p5.
  - Wave-only multi-closure comparison (LD, EDQ, EROT sum/max, EROT_g, SWP gau)
    across all 9 steady runs confirming invariance of the closure ranking.
  - Stage-2 pure-wave alpha_c check at Omega=20 explaining why Stage 2 runs away
    at alpha_S=0.5 while Stage 1 [SC] remains linearly stable.
"""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)

from test_kernels import eval_with_kernel
from compare_all_dns import metrics, self_consistent
import rbwke_closed as rc


STEADY_9 = [
    "dns_N64_Om10_aS1.json",
    "dns_pilot_N64_Om20_aS1.json",
    "dns_N64_Om20_aS2.json",
    "dns_N64_Om20_aS4.json",
    "dns_N64_Om20_aS0p5.json",
    "dns_N64_Om20_aAll0p5.json",
    "dns_N64_Om40_aS1.json",
    "dns_N64_Om80_aS2.json",
    "dns_N96_Om26p2_kf12_aS1.json",
]

CONVERGENCE_2 = [
    "dns_N64_Om20_aS1_dt0p002.json",
    "dns_N96_Om20_aS1.json",
]

NONSTEADY_2 = [
    "dns_N64_Om80_aS1.json",
    "dns_N64_Om20_hypo4.json",
]

ALL_13 = STEADY_9 + CONVERGENCE_2 + NONSTEADY_2


def stationarity_stats(d):
    ts = d["ts"]
    t = np.array(ts["t"], dtype=float)
    es = np.array(ts["E_S"], dtype=float)
    pws = np.array(ts["P_WS"], dtype=float) / d["eps_inj"]
    slope = float(np.polyfit(t, es, 1)[0])
    growth_frac = slope / max(d["P_WS"], 1e-12)
    nblk = 5
    bmeans = [float(np.mean(b)) for b in np.array_split(pws, nblk)]
    se = float(np.std(bmeans, ddof=1) / np.sqrt(nblk))
    return se, growth_frac


def eval_erot_variants(d, iter_tol=1e-6, max_iter=12):
    eps = d["eps_inj"]
    kmax = d["kmax"]
    kps = np.arange(1, kmax + 1, dtype=float)
    d2 = np.array(d["TW2D_k"][1:kmax + 1])
    dw = np.array(d["TWw_k"][1:kmax + 1])
    pws_dns = d["P_WS"]

    # Sanity check: Ek_3d == E_W + E_S
    ek_tot = np.array(d["Ek_3d"], dtype=float)
    es_k = np.array(d["E2D_k"], dtype=float) + np.array(d["Ew_k"], dtype=float)
    assert abs(float(np.sum(ek_tot)) - (d["E_S"] + d["E_W"])) < 1e-6
    ek_w = np.maximum(ek_tot - es_k, 0.0)

    def pack_dnss(r):
        m2 = metrics(d2, r["T_2D"], kps)
        mw = metrics(dw, r["T_w"], kps)
        return {
            "P2D_e": m2["sum_t"] / eps,
            "Pw_e": mw["sum_t"] / eps,
            "PWS_e": (m2["sum_t"] + mw["sum_t"]) / eps,
            "rat_2D": m2["ratio"],
            "rat_w": mw["ratio"],
            "rat_S": (m2["sum_t"] + mw["sum_t"]) / pws_dns,
            "cos2D": m2["cos"],
            "cosw": mw["cos"],
            "kpk_2D": m2["kpk_t"],
        }

    def pack_sc(unst, ac, p2, pw, t2, tw, e2, ew):
        if unst:
            return {"unstable": True, "alpha_c": ac}
        m2s = metrics(d2, t2, kps)
        mws = metrics(dw, tw, kps)
        return {
            "unstable": False,
            "alpha_c": ac,
            "P2D_e": p2 / eps,
            "Pw_e": pw / eps,
            "PWS_e": (p2 + pw) / eps,
            "rat_S": (p2 + pw) / pws_dns,
            "cos2D": m2s["cos"],
            "cosw": mws["cos"],
            "kpk_2D": m2s["kpk_t"],
            "E2D": float(np.sum(e2)),
            "Ew": float(np.sum(ew)),
        }

    # 1 & 3: [DNS_S] and [SC] using measured total Ek_3d in eta_0
    r_tot = eval_with_kernel(d, closure="edqnm_rot_lin", kernel="lorentz", combine="sum")
    dns_s_out = pack_dnss(r_tot)
    sc_tot_out = pack_sc(*self_consistent(d, r_tot))

    # 2 & 4: [DNS_S_EW] and [SC_W] using wave-only Ek_W in eta_0
    d_w = dict(d)
    d_w["Ek_3d"] = ek_w.tolist()
    r_w = eval_with_kernel(d_w, closure="edqnm_rot_lin", kernel="lorentz", combine="sum")
    dns_s_ew_out = pack_dnss(r_w)
    sc_w_tuple = self_consistent(d_w, r_w)
    sc_w_out = pack_sc(*sc_w_tuple)

    # 5: [SC_iter] fixed-point Ek = Ek_W + E_S^{SC} in eta_0 (direct Picard with damped fallback)
    if sc_w_tuple[0]:
        sc_iter_out = {"unstable": True, "alpha_c": sc_w_tuple[1], "n_iter": 0}
    else:
        ek_cur = ek_w.copy()
        ek_cur[1:kmax + 1] += sc_w_tuple[6] + sc_w_tuple[7]
        sc_it_tuple = sc_w_tuple
        n_it = 0
        prev_res = float("inf")
        for it in range(1, max_iter + 1):
            n_it = it
            d_it = dict(d)
            d_it["Ek_3d"] = ek_cur.tolist()
            r_it = eval_with_kernel(d_it, closure="edqnm_rot_lin", kernel="lorentz", combine="sum")
            sc_it_tuple = self_consistent(d_it, r_it)
            if sc_it_tuple[0]:
                break
            ek_new = ek_w.copy()
            ek_new[1:kmax + 1] += sc_it_tuple[6] + sc_it_tuple[7]
            res = float(np.max(np.abs(ek_new - ek_cur)))
            if res < iter_tol:
                ek_cur = ek_new
                break
            ek_cur = ek_new if res < prev_res else 0.5 * (ek_cur + ek_new)
            prev_res = res
        sc_iter_out = pack_sc(*sc_it_tuple)
        sc_iter_out["n_iter"] = n_it

    # Optional: measured-(8,2)-rate diagnostic for k_f=8 runs
    meas82_out = None
    if d["params"]["kf"] == 8.0 and "8_2" in d["corr"]:
        p = d["params"]
        v = d["corr"]["8_2"]
        ct = np.array(v["c_tau"])
        t = np.arange(len(ct)) * v["dt_diag"]
        m = (np.arange(len(ct)) > 0) & (ct >= 0.15)
        ee = float(-np.sum(t[m] * np.log(ct[m])) / np.sum(t[m] ** 2))
        gg = float(np.sqrt(-np.sum(t[m] ** 2 * np.log(ct[m])) / np.sum(t[m] ** 4)))
        rmse = float(np.sqrt(np.mean((ct[m] - np.exp(-ee * t[m])) ** 2)))
        rmsg = float(np.sqrt(np.mean((ct[m] - np.exp(-gg ** 2 * t[m] ** 2)) ** 2)))
        k2_82 = 68.0
        D82 = p["nu"] * k2_82 + p["nu_h"] * (k2_82 ** p["p_h"]) + p["alpha_all"]
        eta_nl82 = max(ee - D82, 0.0)

        def eta_meas(px, py, pz, pm, pperp, p=p, enl=eta_nl82):
            k2 = pm * pm
            D = p["nu"] * k2 + p["nu_h"] * (k2 ** p["p_h"]) + p["alpha_all"] + np.where(pz == 0, p["alpha_S"], 0.0)
            if p["alpha_H"] > 0:
                D = D + np.where((pm > 0) & (pm <= p.get("k_hypo", 2.5)), p["alpha_H"] / np.where(k2 > 0, k2, 1.0), 0.0)
            return D + np.where(pz != 0, enl, 0.0)

        rm = eval_with_kernel(d, kernel="lorentz", combine="sum", eta_override_func=eta_meas)
        m2m = metrics(d2, rm["T_2D"], kps)
        mwm = metrics(dw, rm["T_w"], kps)
        meas82_out = {
            "eta_e_82": ee,
            "eta_nl_82": eta_nl82,
            "rms_exp": rmse,
            "rms_gau": rmsg,
            "gau_over_exp": rmsg / rmse,
            "rat_2D": m2m["ratio"],
            "rat_w": mwm["ratio"],
            "rat_S": (m2m["sum_t"] + mwm["sum_t"]) / pws_dns,
            "cos2D": m2m["cos"],
            "cosw": mwm["cos"],
        }

    se_pws, growth_frac = stationarity_stats(d)
    extra = {}
    if d["_fn"] == "dns_N64_Om20_aS0p5.json":
        p = d["params"]
        D_S = p["nu"] * kps**2 + p["nu_h"] * (kps**(2 * p["p_h"])) + p["alpha_all"] + p["alpha_S"]
        TSS2 = np.array(d["TSS_2D_k"][1:kmax + 1])
        TSSw = np.array(d["TSS_w_k"][1:kmax + 1])
        E2_tss = np.maximum((r_tot["F_2D"] + TSS2) / (2.0 * (D_S + r_tot["nu_2D"])), 0.0)
        Ew_tss = np.maximum((r_tot["F_w"] + TSSw) / (2.0 * (D_S + r_tot["nu_w"])), 0.0)
        T2_tss = r_tot["F_2D"] - 2.0 * r_tot["nu_2D"] * E2_tss
        Tw_tss = r_tot["F_w"] - 2.0 * r_tot["nu_w"] * Ew_tss
        extra["SC_plus_TSS"] = {
            "E2D": float(E2_tss.sum()),
            "Ew": float(Ew_tss.sum()),
            "P2D_e": float(T2_tss.sum() / eps),
            "Pw_e": float(Tw_tss.sum() / eps),
            "PWS_e": float((T2_tss.sum() + Tw_tss.sum()) / eps),
            "rat_S": float((T2_tss.sum() + Tw_tss.sum()) / pws_dns),
            "D_S_plus_nu2D_k6": float(D_S[5] + r_tot["nu_2D"][5]),
            "min_nu2D": float(r_tot["nu_2D"].min()),
        }

    return {
        "group": "steady_9" if d["_fn"] in STEADY_9 else ("convergence_2" if d["_fn"] in CONVERGENCE_2 else "nonsteady_2"),
        "params": {k: d["params"][k] for k in ["N", "Omega", "kf", "alpha_S", "alpha_all", "alpha_H", "dt"]},
        "Ro": d["Ro"],
        "E_W": d["E_W"],
        "E_S": d["E_S"],
        "E_S_frac": d["E_S_frac"],
        "E_S_k1_frac_of_S": d["E_S_k1_frac_of_S"],
        "budget_err_S": d["budget_err_S"],
        "budget_err_tot": d["budget_err_tot"],
        "se_PWS_5blk": se_pws,
        "dES_dt_over_PWS": growth_frac,
        "stat_PWS_h1_h2": d["stat_PWS_h1_h2"],
        "stat_ES_h1_h2": d["stat_ES_h1_h2"],
        "sum_abs_TSS2D_frac": float(np.sum(np.abs(d["TSS_2D_k"]))) / eps,
        "DNS": {
            "P2D_e": d["P_W2D_frac"],
            "Pw_e": d["P_Ww_frac"],
            "PWS_e": d["P_WS_frac"],
            "kpk_2D": int(np.argmax(d2) + 1),
        },
        "DNS_S": dns_s_out,
        "DNS_S_EW": dns_s_ew_out,
        "SC_Etot": sc_tot_out,
        "SC_EW": sc_w_out,
        "SC_iter": sc_iter_out,
        "meas82": meas82_out,
        **extra,
    }


def wave_only_multi_closure_steady_9():
    """Verify closure ranking across all 9 steady runs with wave-only damping inputs."""
    models = [
        ("LD sum",      dict(closure="linear_damp", kernel="lorentz", combine="sum")),
        ("EDQ sum",     dict(closure="edqnm_std", kernel="lorentz", combine="sum")),
        ("EROT sum",    dict(closure="edqnm_rot_lin", kernel="lorentz", combine="sum")),
        ("EROT max",    dict(closure="edqnm_rot_lin", kernel="lorentz", combine="max")),
        ("EROT_g sum",  dict(closure="edqnm_rot_lin", kernel="gauss", combine="sum")),
        ("SWP gau sum", dict(closure="sweeping", kernel="gauss", combine="sum")),
    ]
    per_run = {}
    summary = {nm: {"min": None, "max": None, "unstable_runs": []} for nm, _ in models}
    for fn in STEADY_9:
        d = json.load(open(os.path.join(DATA, fn)))
        dw = dict(d)
        ek_w = np.maximum(np.array(d["Ek_3d"], dtype=float) - np.array(d["E2D_k"], dtype=float) - np.array(d["Ew_k"], dtype=float), 0.0)
        dw["Ek_3d"] = ek_w.tolist()
        dw["E_S"] = 0.0
        per_run[fn] = {}
        for nm, kw in models:
            r = eval_with_kernel(dw, **kw)
            unst, ac, p2sc, pwsc, *_ = self_consistent(dw, r)
            per_run[fn][nm] = {
                "DNS_S_EW_rat_S": float((r["T_2D"].sum() + r["T_w"].sum()) / d["P_WS"]),
                "DNS_S_EW_rat_w": float(r["T_w"].sum() / d["P_Ww"]),
                "SC_W_unstable": unst,
                "SC_W_alpha_c": float(ac),
                "SC_W_rat_S": None if unst else float((p2sc + pwsc) / d["P_WS"]),
            }
            if unst:
                summary[nm]["unstable_runs"].append(fn)
    for nm in summary:
        vals = [per_run[fn][nm]["SC_W_rat_S"] for fn in STEADY_9 if not per_run[fn][nm]["SC_W_unstable"]]
        summary[nm]["min"] = round(min(vals), 4)
        summary[nm]["max"] = round(max(vals), 4)
    return {"per_run": per_run, "summary": summary}


def diagnose_stage2_aS0p5_alpha_c():
    """Compare Stage-1 alpha_c on DNS EW_pz vs Stage-2 pure-wave equilibrium EW_pz at Omega=20."""
    d05 = json.load(open(os.path.join(DATA, "dns_N64_Om20_aS0p5.json")))
    kmax = d05["kmax"]
    r_noslow = rc.run_closed(
        kmax=kmax, Omega=20.0, kf=8.0, alpha_S=100.0, closure="edqnm_rot_lin",
        combine="sum", kernel="lorentz", Nphi=8, dt=0.04, tmax=12.0, verbose=False,
    )
    EW_st2 = np.array(r_noslow["EW_pz"])
    ek_st2 = np.zeros(kmax + 1)
    for ip in range(kmax + 1):
        for iz in range(1, kmax + 1):
            km = int(round(np.hypot(ip, iz)))
            if km <= kmax:
                ek_st2[km] += EW_st2[ip, iz]
    d_st2 = dict(d05)
    d_st2["EW_pz"] = r_noslow["EW_pz"]
    d_st2["Ek_3d"] = ek_st2.tolist()
    r_chk = eval_with_kernel(d_st2, closure="edqnm_rot_lin", kernel="lorentz", combine="sum")
    _, ac_st2, *_ = self_consistent(d_st2, r_chk)
    kz1_st2 = float(100.0 * EW_st2[:, 1].sum() / EW_st2.sum())
    kz1_dns = float(100.0 * np.array(d05["EW_pz"])[:, 1].sum() / np.array(d05["EW_pz"]).sum())
    return {
        "dns_EW": float(d05["E_W"]),
        "dns_kz1_pct": kz1_dns,
        "stage2_pure_wave_EW": float(EW_st2.sum()),
        "stage2_pure_wave_kz1_pct": kz1_st2,
        "stage2_pure_wave_min_nu2D": float(r_chk["nu_2D"].min()),
        "stage2_pure_wave_alpha_c": float(ac_st2),
    }


def main():
    t0 = time.time()
    out = {"runs": {}, "summary_steady_9": {}}
    print(f"{'Run':30s} | {'grp':11s} | {'bErrS':>7s} {'bErrT':>7s} | {'dES/PWS':>7s} | {'DNS_S':>6s} {'DNS_EW':>6s} {'SC(Etot)':>8s} {'SC(EW)':>8s} {'SC(iter)':>8s} | {'meas82':>6s}")
    for fn in ALL_13:
        d = json.load(open(os.path.join(DATA, fn)))
        d["_fn"] = fn
        r = eval_erot_variants(d)
        out["runs"][fn] = r
        sc_e = "UNST" if r["SC_Etot"]["unstable"] else f"{r['SC_Etot']['rat_S']:.4f}"
        sc_w = "UNST" if r["SC_EW"]["unstable"] else f"{r['SC_EW']['rat_S']:.4f}"
        sc_i = "UNST" if r["SC_iter"]["unstable"] else f"{r['SC_iter']['rat_S']:.4f}"
        m82 = "---" if r["meas82"] is None else f"{r['meas82']['rat_S']:.4f}"
        print(f"{fn:30s} | {r['group']:11s} | {r['budget_err_S']:+7.4f} {r['budget_err_tot']:+7.4f} | {r['dES_dt_over_PWS']:+7.4f} | "
              f"{r['DNS_S']['rat_S']:6.4f} {r['DNS_S_EW']['rat_S']:6.4f} {sc_e:>8s} {sc_w:>8s} {sc_i:>8s} | {m82:>6s}", flush=True)

    s9 = [out["runs"][fn] for fn in STEADY_9]
    s8 = [out["runs"][fn] for fn in STEADY_9 if fn != "dns_N64_Om20_aS0p5.json"]

    def rng(vals):
        return [round(min(vals), 4), round(max(vals), 4)]

    out["summary_steady_9"] = {
        "n_runs": len(s9),
        "max_abs_bErrS": round(max(abs(r["budget_err_S"]) for r in s9), 4),
        "max_abs_bErrT": round(max(abs(r["budget_err_tot"]) for r in s9), 4),
        "max_abs_dES_dt_over_PWS": round(max(abs(r["dES_dt_over_PWS"]) for r in s9), 4),
        "max_ES_k1_frac": round(max(r["E_S_k1_frac_of_S"] for r in s9), 4),
        "DNS_S_rat_S": rng([r["DNS_S"]["rat_S"] for r in s9]),
        "DNS_S_EW_rat_S": rng([r["DNS_S_EW"]["rat_S"] for r in s9]),
        "DNS_S_cos2D": rng([r["DNS_S"]["cos2D"] for r in s9]),
        "DNS_S_cosw": rng([r["DNS_S"]["cosw"] for r in s9]),
        "SC_Etot_rat_S": rng([r["SC_Etot"]["rat_S"] for r in s9]),
        "SC_Etot_cos2D": rng([r["SC_Etot"]["cos2D"] for r in s9]),
        "SC_Etot_cosw": rng([r["SC_Etot"]["cosw"] for r in s9]),
        "SC_EW_rat_S": rng([r["SC_EW"]["rat_S"] for r in s9]),
        "SC_EW_cos2D": rng([r["SC_EW"]["cos2D"] for r in s9]),
        "SC_EW_cosw": rng([r["SC_EW"]["cosw"] for r in s9]),
        "SC_iter_rat_S": rng([r["SC_iter"]["rat_S"] for r in s9]),
        "SC_iter_cos2D": rng([r["SC_iter"]["cos2D"] for r in s9]),
        "SC_iter_cosw": rng([r["SC_iter"]["cosw"] for r in s9]),
        "SC_Etot_rat_S_excl_aS0p5": rng([r["SC_Etot"]["rat_S"] for r in s8]),
        "meas82_rat_S_8_kf8": rng([r["meas82"]["rat_S"] for r in s9 if r["meas82"] is not None]),
    }

    out["wave_only_multi_closure_steady_9"] = wave_only_multi_closure_steady_9()
    out["stage2_Om20_aS0p5_diagnosis"] = diagnose_stage2_aS0p5_alpha_c()

    out_fp = os.path.join(DATA, "stage1_input_audit.json")
    with open(out_fp, "w") as f:
        json.dump(out, f, indent=1)
    print("\nSummary across 9 steady runs:")
    for k, v in out["summary_steady_9"].items():
        print(f"  {k}: {v}")
    print("\nWave-only multi-closure [SC_W] summary across all 9 steady runs:")
    for nm, v in out["wave_only_multi_closure_steady_9"]["summary"].items():
        print(f"  {nm:12s}: min={v['min']:.4f}, max={v['max']:.4f}, UNST={v['unstable_runs']}")
    print("\nStage-2 Om20_aS0p5 alpha_c diagnosis:")
    for k, v in out["stage2_Om20_aS0p5_diagnosis"].items():
        print(f"  {k}: {v}")
    print(f"Saved {out_fp} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
