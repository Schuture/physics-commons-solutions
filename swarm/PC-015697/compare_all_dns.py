"""Comprehensive benchmark of parameter-free RB-WKE broadening closures across
ALL completed DNS runs:
  - [DNS_S]: evaluated using measured DNS wave spectrum E_W(k_perp, |k_z|),
    measured DNS slow-mode spectra E_2D(k_perp) and E_w(k_perp) in the linear
    eddy-viscosity term, and measured DNS total 3D energy spectrum
    E(k) = E_W(k) + E_S(k) ('Ek_3d') in the eddy damping rate eta_0(k).
  - [SC]: self-consistent steady slow-mode closure solving E_2D^{SC}, E_w^{SC}
    from F_e / [2 (D_S + nu_e)] (no E_2D, E_w input in the eddy-viscosity term),
    while still using measured DNS E_W for the wave-wave transfer and measured
    DNS total 3D energy spectrum E(k) = E_W(k) + E_S(k) in eta_0(k).
    (For truly zero slow-mode input in eta_0(k), see check_stage1_inputs.py.)

Also computes the exact critical friction alpha_c = max_{k_perp}[-nu_2D - nu k^2 - nu_h k^8 - alpha_all].
"""
import sys, json, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
import numpy as np
from test_kernels import eval_with_kernel


def metrics(dns_arr, th_arr, kps):
    sd = float(np.sum(dns_arr))
    st = float(np.sum(th_arr))
    den = float(np.linalg.norm(dns_arr) * np.linalg.norm(th_arr))
    cos = float(np.dot(dns_arr, th_arr) / den) if den > 0 else 0.0
    pos_d = np.maximum(dns_arr, 0.0)
    pos_t = np.maximum(th_arr, 0.0)
    kbar_d = float(np.sum(kps * pos_d) / np.sum(pos_d)) if np.sum(pos_d) > 0 else 0.0
    kbar_t = float(np.sum(kps * pos_t) / np.sum(pos_t)) if np.sum(pos_t) > 0 else 0.0
    kpk_d = int(kps[int(np.argmax(dns_arr))])
    kpk_t = int(kps[int(np.argmax(th_arr))])
    return dict(sum_d=sd, sum_t=st, ratio=(st / sd if abs(sd) > 1e-12 else 0.0),
                cos=cos, kbar_d=kbar_d, kbar_t=kbar_t, kpk_d=kpk_d, kpk_t=kpk_t)


def self_consistent(d, r):
    """Exact steady-state slow-mode closure ignoring TSS_S:
       E_2D^{SC}(k) = F_{W->2D}(k) / [2 (D_S(k) + nu_2D(k))]
       E_w^{SC}(k)  = F_{W->w}(k)  / [2 (D_S(k) + nu_w(k))].
    Returns (unstable_flag, alpha_c_2D, P2D_sc, Pw_sc, T2D_sc, Tw_sc, E2D_sc, Ew_sc)."""
    p = d["params"]
    kmax = d["kmax"]
    kps = np.arange(1, kmax + 1, dtype=float)
    D_visc = p["nu"] * kps**2 + p["nu_h"] * (kps**(2 * p["p_h"])) + p["alpha_all"]
    D_S = D_visc + p["alpha_S"]
    if p["alpha_H"] > 0:
        D_S = D_S + np.where(kps <= p.get("k_hypo", 2.5), p["alpha_H"] / kps**2, 0.0)
    eff_2D = D_S + r["nu_2D"]
    eff_w = D_S + r["nu_w"]
    # Critical uniform alpha_S needed for stability of 2D modes:
    alpha_c = float(np.max(-r["nu_2D"] - D_visc))
    unst = bool(np.any(eff_2D <= 0.0) or np.any(eff_w <= 0.0))
    if unst:
        return True, alpha_c, None, None, None, None, None, None
    E2D_sc = r["F_2D"] / (2.0 * eff_2D)
    Ew_sc = r["F_w"] / (2.0 * eff_w)
    T2D_sc = r["F_2D"] - 2.0 * r["nu_2D"] * E2D_sc
    Tw_sc = r["F_w"] - 2.0 * r["nu_w"] * Ew_sc
    return False, alpha_c, float(np.sum(T2D_sc)), float(np.sum(Tw_sc)), T2D_sc, Tw_sc, E2D_sc, Ew_sc


def main():
    t0 = time.time()
    # Accept filenames as CLI args or default to standard suite
    if len(sys.argv) > 1:
        files = sys.argv[1:]
    else:
        files = [
            os.path.join(DATA, "dns_N64_Om10_aS1.json"),
            os.path.join(DATA, "dns_pilot_N64_Om20_aS1.json"),
            os.path.join(DATA, "dns_N64_Om20_aS1_dt0p002.json"),
            os.path.join(DATA, "dns_N96_Om20_aS1.json"),
            os.path.join(DATA, "dns_N64_Om20_aS2.json"),
            os.path.join(DATA, "dns_N64_Om20_aS4.json"),
            os.path.join(DATA, "dns_N64_Om20_aS0p5.json"),
            os.path.join(DATA, "dns_N64_Om20_aAll0p5.json"),
            os.path.join(DATA, "dns_N64_Om40_aS1.json"),
            os.path.join(DATA, "dns_N64_Om80_aS1.json"),
            os.path.join(DATA, "dns_N64_Om80_aS2.json"),
            os.path.join(DATA, "dns_N64_Om20_hypo4.json"),
            os.path.join(DATA, "dns_N96_Om26p2_kf12_aS1.json"),
        ]
    models = [
        ("exact_res",   dict(closure="const", kernel="lorentz", combine="sum", eta_override_func=lambda px,py,pz,pm,pp: np.full_like(pm, 1e-3))),
        ("LD sum",      dict(closure="linear_damp", kernel="lorentz", combine="sum")),
        ("EDQ sum",     dict(closure="edqnm_std", kernel="lorentz", combine="sum")),
        ("EDQ l2",      dict(closure="edqnm_std", kernel="lorentz", combine="l2")),
        ("EDQ max",     dict(closure="edqnm_std", kernel="lorentz", combine="max")),
        ("EROT sum",    dict(closure="edqnm_rot_lin", kernel="lorentz", combine="sum")),
        ("EROT l2",     dict(closure="edqnm_rot_lin", kernel="lorentz", combine="l2")),
        ("EROT max",    dict(closure="edqnm_rot_lin", kernel="lorentz", combine="max")),
        ("EROT_g sum",  dict(closure="edqnm_rot_lin", kernel="gauss", combine="sum")),
        ("SWP gau sum", dict(closure="sweeping", kernel="gauss", combine="sum")),
        ("SWP lor sum", dict(closure="sweeping", kernel="lorentz", combine="sum")),
        ("WT sum",      dict(closure="wt_galtier", kernel="lorentz", combine="sum")),
    ]
    out_all = {}
    for fp in files:
        if not os.path.exists(fp):
            continue
        d = json.load(open(fp))
        p = d["params"]
        eps = d["eps_inj"]
        kmax = d["kmax"]
        kps = np.arange(1, kmax + 1, dtype=float)
        d2 = np.array(d["TW2D_k"][1:kmax + 1])
        dw = np.array(d["TWw_k"][1:kmax + 1])
        tag = os.path.basename(fp)
        print(f"\n=== {tag} | Om={p['Omega']} Ro={d['Ro']:.3f} aS={p['alpha_S']} aAll={p['alpha_all']} aH={p['alpha_H']} | bErrS={d['budget_err_S']:+.4f} bErrT={d['budget_err_tot']:+.4f} ===")
        print(f"  DNS          | P2D/e={d['P_W2D_frac']:+.4f} (kpk={int(kps[np.argmax(d2)]):2d}) | Pw/e={d['P_Ww_frac']:+.4f} | PWS/e={d['P_WS_frac']:+.4f} | E2D={sum(d['E2D_k']):.4f} Ew={sum(d['Ew_k']):.4f}")
        res_run = {"params": p, "Ro": d["Ro"], "eps_inj": eps, "DNS": dict(P2D=d["P_W2D_frac"], Pw=d["P_Ww_frac"], PWS=d["P_WS_frac"], kpk=int(kps[np.argmax(d2)])), "models": {}}
        for nm, kw in models:
            r = eval_with_kernel(d, **kw)
            m2 = metrics(d2, r["T_2D"], kps)
            mw = metrics(dw, r["T_w"], kps)
            unst, ac, p2sc, pwsc, t2sc, twsc, e2sc, ewsc = self_consistent(d, r)
            sc_str = f"UNST(ac={ac:.3f})" if unst else f"SC {p2sc/eps:+.4f}/{pwsc/eps:+.4f}/{(p2sc+pwsc)/eps:+.4f} (rat={(p2sc+pwsc)/d['P_WS']:.2f}, c2={metrics(d2,t2sc,kps)['cos']:.3f}, cw={metrics(dw,twsc,kps)['cos']:.3f}, ac={ac:.3f})"
            print(f"  {nm:12s} | {m2['sum_t']/eps:+.4f} ({m2['ratio']:4.2f}, c={m2['cos']:5.3f}, k={m2['kpk_t']:2d}) | {mw['sum_t']/eps:+.4f} ({mw['ratio']:4.2f}, c={mw['cos']:5.3f}) | {(m2['sum_t']+mw['sum_t'])/eps:+.4f} | {sc_str}")
            res_run["models"][nm] = {
                "P2D_e": m2["sum_t"] / eps, "Pw_e": mw["sum_t"] / eps,
                "PWS_e": (m2["sum_t"] + mw["sum_t"]) / eps,
                "rat_2D": m2["ratio"], "rat_w": mw["ratio"], "rat_S": (m2["sum_t"] + mw["sum_t"]) / d["P_WS"],
                "cos2D": m2["cos"], "cosw": mw["cos"], "kpk_2D": m2["kpk_t"],
                "kbar_2D": m2["kbar_t"], "kbar_w": mw["kbar_t"],
                "alpha_c": ac, "sc_unstable": unst,
                "sc_P2D_e": None if unst else p2sc / eps,
                "sc_Pw_e": None if unst else pwsc / eps,
                "sc_PWS_e": None if unst else (p2sc + pwsc) / eps,
                "sc_cos2D": None if unst else metrics(d2, t2sc, kps)["cos"],
                "sc_cosw": None if unst else metrics(dw, twsc, kps)["cos"],
                "sc_kpk_2D": None if unst else int(kps[int(np.argmax(t2sc))]),
                "sc_E2D": None if unst else float(np.sum(e2sc)),
                "sc_Ew": None if unst else float(np.sum(ewsc)),
                "F_2D": r["F_2D"].tolist(), "nu_2D": r["nu_2D"].tolist(),
                "F_w": r["F_w"].tolist(), "nu_w": r["nu_w"].tolist(),
                "T_2D": r["T_2D"].tolist(), "T_w": r["T_w"].tolist(),
            }
        out_all[tag] = res_run
    out_fp = os.path.join(DATA, "all_dns_closure_comparison.json")
    with open(out_fp, "w") as f:
        json.dump(out_all, f, indent=1)
    print(f"\nSaved {out_fp} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
