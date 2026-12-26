"""Production benchmark, convergence, and ablation suite for PC-006686.

Saves checkpointed results stage-by-stage to submission/PC-006686/data/benchmarks.json.
Runs single-core on <=1 CPU core, <500 MB RAM.
"""

import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from kinematics import build_JP_channels, qcotd_schaaf_sharpe
from kernels import project_K_Q_to_JP, eval_Xuu_from_JP, antisymmetrize_3n
from observables import solve_JP_point, solve_JP_extrap, make_on_shell_triad

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
OUT_PATH = os.path.join(DATA_DIR, "benchmarks.json")


def _to_json(obj):
    if isinstance(obj, (np.floating, float)):
        return float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.complexfloating, complex)):
        return {"re": float(obj.real), "im": float(obj.imag)}
    if isinstance(obj, np.ndarray):
        return [_to_json(x) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _to_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_json(x) for x in obj]
    return obj


def _save(results):
    with open(OUT_PATH, "w") as f:
        json.dump(_to_json(results), f, indent=2)


def _jp_lbl(J, P):
    return f"{int(2*J)}/2{'+' if P > 0 else '-'}"


def _rel_diff(a, b):
    return float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), 1e-30))


def stage_1_conv_nx_and_nsub():
    print("[1/7] Convergence in n_x (G), n_x_K (K_df,3), and n_sub (H(k) subthreshold tail) ...", flush=True)
    E = 3.10
    # 1a. n_x convergence for G (lmax=1, Wigner ON, eps=2e-3, n_phys=80, n_sub=20)
    nx_list = [12, 20, 28, 36]
    conv_nx_G = {}
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        mats = []
        for nx in nx_list:
            o = solve_JP_point(E, 2e-3, J, P, lmax=1, n_phys=80, n_sub=20, n_x=nx,
                               ext_p=[0.10], ext_k=[0.14], check_unitarity=True)
            mats.append(o["D_ext"])
        ref = mats[-1]
        conv_nx_G[lbl] = [
            {"n_x": nx, "rel_vs_max": _rel_diff(m, ref), "D00": complex(m[0, 0]), "max_abs": float(np.max(np.abs(m)))}
            for nx, m in zip(nx_list, mats)
        ]

    # 1b. n_x_K convergence for K_B
    nxk_list = [8, 12, 16, 24]
    conv_nx_K = {}
    for (J, P) in [(0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        mats = [project_K_Q_to_JP(E, 0.14, 0.35, J, P, kind="B", lmax=1, include_wigner=True, n_x=nxk)
                for nxk in nxk_list]
        ref = mats[-1]
        conv_nx_K[lbl] = [
            {"n_x_K": nxk, "rel_vs_max": _rel_diff(m, ref), "max_abs": float(np.max(np.abs(m)))}
            for nxk, m in zip(nxk_list, mats)
        ]

    # 1c. n_sub convergence for the smooth H(k) subthreshold virtual-state tail
    nsub_list = [16, 24, 36, 48]
    conv_nsub = {}
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        mats = []
        for ns in nsub_list:
            o = solve_JP_point(E, 2e-3, J, P, lmax=1, n_phys=100, n_sub=ns, n_x=16,
                               ext_p=[0.10], ext_k=[0.10], check_unitarity=False)
            mats.append(o["D_ext"])
        ref = mats[-1]
        conv_nsub[lbl] = [
            {"n_sub": ns, "rel_vs_max": _rel_diff(m, ref), "D00": complex(m[0, 0]), "max_abs": float(np.max(np.abs(m)))}
            for ns, m in zip(nsub_list, mats)
        ]

    print("  n_x_G (1/2+):", [(r["n_x"], f"{r['rel_vs_max']:.2e}") for r in conv_nx_G["1/2+"]], flush=True)
    print("  n_sub (1/2+):", [(r["n_sub"], f"{r['rel_vs_max']:.2e}") for r in conv_nsub["1/2+"]], flush=True)
    return {"conv_nx_G": conv_nx_G, "conv_nx_K": conv_nx_K, "conv_nsub": conv_nsub}


def stage_2_conv_nphys_eps():
    print("[2/7] Convergence in n_phys and eps -> 0 extrapolation (1/2+, 1/2-, 3/2+, 3/2-) ...", flush=True)
    E = 3.10
    conv_nphys = {}
    conv_eps = {}
    # Fixed eps convergence in n_phys (with one grid beyond what is relied on!)
    configs = [
        (0.5, +1, 1e-3, [100, 160, 220, 280], [8e-3, 4e-3, 2e-3, 1e-3, 5e-4]),
        (0.5, -1, 1e-3, [100, 160, 220, 280], [8e-3, 4e-3, 2e-3, 1e-3, 5e-4]),
        (1.5, +1, 2e-3, [80, 120, 160, 220],  [8e-3, 4e-3, 2e-3, 1e-3]),
        (1.5, -1, 2e-3, [80, 120, 160, 220],  [8e-3, 4e-3, 2e-3, 1e-3]),
    ]
    for (J, P, ep_fix, np_list, ep_list) in configs:
        lbl = _jp_lbl(J, P)
        # Fixed eps, sweep n_phys
        mats_np = []
        uDs_np = []
        for n_p in np_list:
            o = solve_JP_point(E, ep_fix, J, P, lmax=1, n_phys=n_p, n_sub=24, n_x=16,
                               ext_p=[0.10], ext_k=[0.10], check_unitarity=True)
            mats_np.append(o["D_ext"])
            uDs_np.append(o["D_unitarity_rel"])
        ref = mats_np[-1]
        conv_nphys[lbl] = {
            "eps_fixed": ep_fix,
            "rows": [
                {"n_phys": n_p, "rel_vs_max": _rel_diff(m, ref), "D00": complex(m[0, 0]),
                 "max_abs": float(np.max(np.abs(m))), "D_unitarity_rel": u}
                for n_p, m, u in zip(np_list, mats_np, uDs_np)
            ],
        }
        # Sweep eps (scaling n_phys gently; 1/2± up to 260 at 5e-4, 3/2± up to 200 at 1e-3)
        mats_ep = []
        uDs_ep = []
        n_used = []
        for ep in ep_list:
            n_cap = 260 if J == 0.5 else 200
            n_p = max(100, min(n_cap, int(round(0.18 / ep))))
            n_p += n_p % 2
            o = solve_JP_point(E, ep, J, P, lmax=1, n_phys=n_p, n_sub=24, n_x=16,
                               ext_p=[0.10], ext_k=[0.10], check_unitarity=True)
            mats_ep.append(o["D_ext"])
            uDs_ep.append(o["D_unitarity_rel"])
            n_used.append(n_p)
        es = np.array(ep_list)
        ys_00 = np.array([m[0, 0] for m in mats_ep])
        extrap_deg = {}
        for d in range(1, min(4, len(ep_list) - 1) + 1):
            # Fit last d+1 points for local stability, plus global fit over all points
            sl = slice(len(ep_list) - (d + 1), None)
            cr = np.polyfit(es[sl], ys_00[sl].real, d)[-1]
            ci = np.polyfit(es[sl], ys_00[sl].imag, d)[-1]
            extrap_deg[f"deg{d}_local"] = complex(cr + 1j * ci)
            cr_g = np.polyfit(es, ys_00.real, d)[-1]
            ci_g = np.polyfit(es, ys_00.imag, d)[-1]
            extrap_deg[f"deg{d}_all"] = complex(cr_g + 1j * ci_g)
        # Also full-matrix deg2 vs deg3 relative spread
        def _fit_mat(d):
            sl = slice(len(ep_list) - (d + 1), None)
            out_m = np.zeros_like(mats_ep[0])
            st = np.stack([m for m in mats_ep[sl]], axis=0)
            for r in range(out_m.shape[0]):
                for c in range(out_m.shape[1]):
                    out_m[r, c] = (np.polyfit(es[sl], st[:, r, c].real, d)[-1]
                                   + 1j * np.polyfit(es[sl], st[:, r, c].imag, d)[-1])
            return out_m
        m2 = _fit_mat(2)
        m3 = _fit_mat(3)
        conv_eps[lbl] = {
            "eps_list": ep_list,
            "n_phys_used": n_used,
            "D00_list": [complex(z) for z in ys_00],
            "D_unitarity_rels": uDs_ep,
            "extrap_D00": extrap_deg,
            "full_mat_deg2_vs_deg3_rel": _rel_diff(m2, m3),
            "full_mat_deg3_max_abs": float(np.max(np.abs(m3))),
        }
        rels_s = [f"{r['rel_vs_max']:.2e}" for r in conv_nphys[lbl]["rows"]]
        print(f"  {lbl}: n_phys rel_vs_max={rels_s} "
              f"eps deg2_vs_deg3={conv_eps[lbl]['full_mat_deg2_vs_deg3_rel']:.2e}", flush=True)
    return {"conv_nphys": conv_nphys, "conv_eps": conv_eps}


def stage_3_conv_Jmax():
    print("[3/7] Partial-wave J_max convergence (1/2..7/2) for antisymmetrized M_3 ...", flush=True)
    E = 3.10
    pv = make_on_shell_triad(E, 0.10, [0.2, -0.5, 0.8], [0.7, 0.6, -0.1])
    kv = make_on_shell_triad(E, 0.14, [-0.6, 0.3, 0.7], [-0.2, 0.9, 0.3])
    u_mags = sorted({round(float(np.linalg.norm(v)), 12) for v in pv} |
                    {round(float(np.linalg.norm(v)), 12) for v in kv})
    idx_map = {m: i for i, m in enumerate(u_mags)}
    J_vals = [0.5, 1.5, 2.5, 3.5]
    pw_D = {}
    pw_M3 = {}
    for J in J_vals:
        for P in (+1, -1):
            o = solve_JP_point(E, 2e-3, J, P, lmax=1, n_phys=90, n_sub=20, n_x=16,
                               c_A=5.0, c_B=3.0, n_x_K=8, ext_p=u_mags, ext_k=u_mags,
                               check_unitarity=True)
            pw_D[(J, P)] = (o["D_ext"], o["n_chan"])
            pw_M3[(J, P)] = (o["M3_ext"], o["n_chan"])
    def _eval_up_to(pw_src, Jmax):
        sub = {jp: val for jp, val in pw_src.items() if jp[0] <= Jmax + 1e-9}
        def uu(ps_, ap_, ks_, ak_):
            ip = idx_map[round(float(np.linalg.norm(ps_)), 12)]
            ik = idx_map[round(float(np.linalg.norm(ks_)), 12)]
            d = {jp: mat[ip*nc:(ip+1)*nc, ik*nc:(ik+1)*nc] for jp, (mat, nc) in sub.items()}
            return eval_Xuu_from_JP(E, d, ps_, ap_, ks_, ak_, m_n=1.0, lmax=1, include_wigner=True)
        return antisymmetrize_3n(uu, pv, kv)

    M_D_list = [_eval_up_to(pw_D, Jm) for Jm in J_vals]
    M_3_list = [_eval_up_to(pw_M3, Jm) for Jm in J_vals]
    ref_D = M_D_list[-1]
    ref_3 = M_3_list[-1]
    rows = []
    for Jm, MD, M3 in zip(J_vals, M_D_list, M_3_list):
        rows.append({
            "J_max": Jm,
            "max_abs_M3_K0": float(np.max(np.abs(MD))),
            "rel_vs_7_2_K0": _rel_diff(MD, ref_D),
            "max_abs_M3_c53": float(np.max(np.abs(M3))),
            "rel_vs_7_2_c53": _rel_diff(M3, ref_3),
            "max_abs_M3df_diff": float(np.max(np.abs(M3 - MD))),
        })
    print("  J_max K0 rel_vs_7/2:", [(r["J_max"], f"{r['rel_vs_7_2_K0']:.2e}") for r in rows], flush=True)
    return {"triad_p_mag": 0.10, "triad_k_mag": 0.14, "u_mags": u_mags, "rows": rows,
            "M3_ref_K0_00": complex(ref_D[0, 0]), "M3_ref_c53_00": complex(ref_3[0, 0])}


def stage_4_E_scan():
    print("[4/7] Production energy scan E*/M_N in {3.02, 3.05, 3.10, 3.14} across J^P ...", flush=True)
    E_list = [3.02, 3.05, 3.10, 3.14]
    JPs = [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1), (2.5, +1)]
    out = {}
    for E in E_list:
        e_key = f"{E:.2f}"
        out[e_key] = {}
        ep_list = [4e-3, 2e-3, 1e-3]
        for (J, P) in JPs:
            lbl = _jp_lbl(J, P)
            # Fixed reference momentum (0.05, 0.05) clean across ALL E* >= 3.02 (below exchange cut!)
            res_ex = solve_JP_extrap(
                E, J, P, ext_p=[0.05], ext_k=[0.05],
                eps_list=ep_list, n_phys_base=110, n_sub=24, n_x=16, lmax=1,
                c_A=0.0, c_B=1.0 if (P == -1 and J <= 1.5) else 0.0, n_x_K=8,
            )
            # Also get alpha_K and M3df_unit at finest eps for exact Mobius K_df sweep
            fin = solve_JP_point(
                E, ep_list[-1], J, P, lmax=1, n_phys=140, n_sub=24, n_x=16,
                c_A=0.0, c_B=1.0 if (P == -1 and J <= 1.5) else 0.0, n_x_K=8,
                ext_p=[0.05], ext_k=[0.05], check_unitarity=True,
            )
            rec = {
                "D00_extrap": complex(res_ex["D_extrap"][0, 0]),
                "D_extrap_max_abs": float(np.max(np.abs(res_ex["D_extrap"]))),
                "D_extrap_rel_err": res_ex["D_extrap_rel"],
                "D_unitarity_rel_finest": fin["D_unitarity_rel"],
                "T_unitarity_rel_finest": fin["T_unitarity_rel"],
                "n_chan": fin["n_chan"],
                "D_by_eps": [complex(m[0, 0]) for m in res_ex["D_ext_list"]],
            }
            if P == -1 and J <= 1.5:
                rec["alpha_K_cB1"] = complex(fin["alpha_K"])
                rec["M3df_unit_00"] = complex(fin["M3df_unit_ext"][0, 0])
                rec["M3df_unit_max_abs"] = float(np.max(np.abs(fin["M3df_unit_ext"])))
                rec["M3df_cB1_extrap_00"] = complex(res_ex["M3df_extrap"][0, 0])
            out[e_key][lbl] = rec
            print(f"  E*={e_key} {lbl}: D00={rec['D00_extrap']:.3e} (err={rec['D_extrap_rel_err']:.2e}, uD={rec['D_unitarity_rel_finest']:.2e})", flush=True)
    return out


def stage_5_Kdf_scan():
    print("[5/7] Short-range K_{df,3} scan (c_A, c_B) in 1/2- and 3/2- at E*=3.10 ...", flush=True)
    E = 3.10
    Lambda_EFT = 0.15
    c_effs = [0.0, 1.0, -1.0, 5.0, -5.0, 25.0, -25.0, 100.0, -100.0, 1000.0, -1000.0]
    res = {}
    for (J, P) in [(0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        res[lbl] = {}
        for pm, km in [(0.05, 0.05), (0.10, 0.14), (0.25, 0.25)]:
            pkey = f"p={pm},k={km}"
            o = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                               c_A=0.0, c_B=1.0, n_x_K=8, Lambda_EFT=Lambda_EFT,
                               ext_p=[pm], ext_k=[km], check_unitarity=True)
            alpha_K = o["alpha_K"]
            U = o["M3df_unit_ext"]
            D = o["D_ext"]
            # Check exact Mobius rescaling vs direct solve at c_B=100!
            o_chk = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                                   c_A=0.0, c_B=100.0, n_x_K=8, Lambda_EFT=Lambda_EFT,
                                   ext_p=[pm], ext_k=[km], check_unitarity=True)
            coeff_100 = 100.0 / (Lambda_EFT ** 2)
            Mdf_mob_100 = (coeff_100 / (1.0 + coeff_100 * alpha_K)) * U
            mob_err = _rel_diff(Mdf_mob_100, o_chk["M3df_ext"])
            rows = []
            for ce in c_effs:
                coeff = ce / (Lambda_EFT ** 2)
                ts = 0.0 if ce == 0.0 else coeff / (1.0 + coeff * alpha_K)
                Mdf = ts * U
                rows.append({
                    "c_eff": ce,
                    "t_scalar": complex(ts),
                    "M3df_max_abs": float(np.max(np.abs(Mdf))),
                    "M3df_over_D_max": float(np.max(np.abs(Mdf)) / max(float(np.max(np.abs(D))), 1e-30)),
                    "M3df_00": complex(Mdf[0, 0]),
                    "M3_00": complex(D[0, 0] + Mdf[0, 0]),
                })
            res[lbl][pkey] = {
                "alpha_K": complex(alpha_K),
                "D_max_abs": float(np.max(np.abs(D))),
                "D_00": complex(D[0, 0]),
                "mobius_vs_direct_c100_rel": mob_err,
                "D_unitarity_rel": o["D_unitarity_rel"],
                "T_unitarity_rel_c100": o_chk["T_unitarity_rel"],
                "rows": rows,
            }
            print(f"  {lbl} {pkey}: |D|={np.max(np.abs(D)):.3e}, |M3df(c=100)|/|D|={rows[7]['M3df_over_D_max']:.3e}, mob_err={mob_err:.2e}", flush=True)
    return res


def stage_6_ablations():
    print("[6/7] Ablations: Wigner ON/OFF, lmax=0 vs 1, cutoff eps_H & K_df retuning ...", flush=True)
    E = 3.10
    # 6a. Wigner ON vs OFF
    wigner_ab = {}
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        on = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                            include_wigner=True, ext_p=[0.10], ext_k=[0.10], check_unitarity=True)
        off = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                             include_wigner=False, ext_p=[0.10], ext_k=[0.10], check_unitarity=True)
        wigner_ab[lbl] = {
            "D00_on": complex(on["D_ext"][0, 0]),
            "D00_off": complex(off["D_ext"][0, 0]),
            "rel_diff_full": _rel_diff(on["D_ext"], off["D_ext"]),
            "rel_diff_D00": float(abs(on["D_ext"][0, 0] - off["D_ext"][0, 0]) / abs(on["D_ext"][0, 0])),
        }

    # 6b. lmax = 0 vs lmax = 1 (P-wave effect on shared S-wave subblock!)
    lmax_ab = {}
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1), (2.5, +1)]:
        lbl = _jp_lbl(J, P)
        o1 = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                            include_wigner=True, ext_p=[0.10], ext_k=[0.10], check_unitarity=False)
        ch0 = build_JP_channels(J, P, lmax=0)
        if len(ch0) > 0:
            o0 = solve_JP_point(E, 1e-3, J, P, lmax=0, n_phys=160, n_sub=24, n_x=16,
                                include_wigner=True, ext_p=[0.10], ext_k=[0.10], check_unitarity=False)
            # Match shared channel index
            idx1 = o1["chans"].index(ch0[0])
            d1_s = o1["D_ext"][idx1, idx1]
            d0_s = o0["D_ext"][0, 0]
            lmax_ab[lbl] = {
                "shared_chan": list(ch0[0]),
                "D_lmax0": complex(d0_s),
                "D_lmax1_shared": complex(d1_s),
                "rel_shift_shared": float(abs(d1_s - d0_s) / abs(d1_s)),
                "D_lmax1_max_abs": float(np.max(np.abs(o1["D_ext"]))),
            }
        else:
            lmax_ab[lbl] = {
                "shared_chan": None,
                "D_lmax0": None,
                "D_lmax1_max_abs": float(np.max(np.abs(o1["D_ext"]))),
                "D_lmax1_00": complex(o1["D_ext"][0, 0]),
            }

    # 6c. Smooth cutoff eps_H in {0.0, 0.5, 1.0} and hard cutoff H=1 + K_df retuning test!
    cutoff_ab = {}
    ext_list = [0.05, 0.10, 0.14]
    for (J, P) in [(0.5, +1), (0.5, -1), (1.5, -1)]:
        lbl = _jp_lbl(J, P)
        runs = {}
        for tag, eh, ic in [("epsH=0.0", 0.0, True), ("epsH=0.5", 0.5, True),
                            ("epsH=1.0", 1.0, True), ("hard_H=1", 0.0, False)]:
            o = solve_JP_point(
                E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=28 if ic else 0, n_x=16,
                eps_H=eh, include_cutoff=ic, c_A=0.0, c_B=1.0 if P == -1 else 0.0, n_x_K=8,
                ext_p=ext_list, ext_k=ext_list, check_unitarity=True,
            )
            runs[tag] = {
                "D_ext": o["D_ext"],
                "nc": o["n_chan"],
                "uD": o["D_unitarity_rel"],
                "alpha_K": o.get("alpha_K", None),
                "U": o.get("M3df_unit_ext", None),
            }
        ref = runs["epsH=0.0"]["D_ext"]
        nc = runs["epsH=0.0"]["nc"]
        summary = {}
        for tag, r in runs.items():
            summary[tag] = {
                "rel_vs_epsH0": _rel_diff(r["D_ext"], ref),
                "D_00_p05": complex(r["D_ext"][0, 0]),
                "D_00_p10": complex(r["D_ext"][nc, nc]),
                "D_00_p14": complex(r["D_ext"][2*nc, 2*nc]),
                "D_unitarity_rel": r["uD"],
            }
        # In 1/2- and 3/2-, solve for complex-free real c_eff(eps_H) minimizing || (D(eps_H) + M3df(c)) - D(0) ||
        # at p=k=0.10 (and evaluate residual across (0.05, 0.10, 0.14)!)
        retune = {}
        if P == -1:
            for tag in ["epsH=0.5", "epsH=1.0"]:
                dD = runs[tag]["D_ext"] - ref
                U = runs[tag]["U"]
                aK = runs[tag]["alpha_K"]
                # Minimize over real t_s (or real c_eff) via 1D golden/grid search on [ -1e5, 1e5 ]
                idx10 = slice(nc, 2*nc)
                dD10 = dD[idx10, idx10]
                U10 = U[idx10, idx10]
                # Exact linear least squares for complex t_opt at p=k=0.10:
                t_opt = -np.vdot(U10, dD10) / np.vdot(U10, U10)
                # Convert t_opt to nearest real c_eff: t = coeff / (1 + coeff * aK) -> coeff = t / (1 - t * aK)
                coeff_opt = t_opt / (1.0 - t_opt * aK)
                c_real = float((coeff_opt * 0.15**2).real)
                coeff_r = c_real / (0.15**2)
                Mdf_r = (coeff_r / (1.0 + coeff_r * aK)) * U
                retune[tag] = {
                    "c_eff_fit_real": c_real,
                    "c_eff_fit_imag_over_real": float(abs(coeff_opt.imag) / max(abs(coeff_opt.real), 1e-30)),
                    "rel_before_p10": float(np.linalg.norm(dD10) / np.linalg.norm(ref[idx10, idx10])),
                    "rel_after_p10": float(np.linalg.norm(dD10 + Mdf_r[idx10, idx10]) / np.linalg.norm(ref[idx10, idx10])),
                    "rel_before_all3": float(np.linalg.norm(dD) / np.linalg.norm(ref)),
                    "rel_after_all3": float(np.linalg.norm(dD + Mdf_r) / np.linalg.norm(ref)),
                }
        cutoff_ab[lbl] = {"summary": summary, "retune_Kdf": retune}
        print(f"  cutoff {lbl}: " + ", ".join(f"{k}={v['rel_vs_epsH0']:.3e}" for k, v in summary.items()), flush=True)
    return {"wigner_ablation": wigner_ab, "lmax_ablation": lmax_ab, "cutoff_ablation": cutoff_ab}


def stage_7_full_M3_examples():
    print("[7/7] Sample full antisymmetrized M_3(p_vecs | k_vecs) at E*=3.10 ...", flush=True)
    E = 3.10
    pv = make_on_shell_triad(E, 0.10, [0.2, -0.5, 0.8], [0.7, 0.6, -0.1])
    kv = make_on_shell_triad(E, 0.14, [-0.6, 0.3, 0.7], [-0.2, 0.9, 0.3])
    u_mags = sorted({round(float(np.linalg.norm(v)), 12) for v in pv} |
                    {round(float(np.linalg.norm(v)), 12) for v in kv})
    idx_map = {m: i for i, m in enumerate(u_mags)}
    JPs = [(0.5, +1), (0.5, -1), (1.5, +1), (1.5, -1), (2.5, +1), (2.5, -1)]
    out_M3 = {}
    base_pw = {}
    unit_pw = {}
    for (J, P) in JPs:
        o = solve_JP_point(E, 1e-3, J, P, lmax=1, n_phys=160, n_sub=24, n_x=16,
                           c_A=0.0, c_B=1.0 if (P == -1 and J <= 1.5) else 0.0, n_x_K=8,
                           ext_p=u_mags, ext_k=u_mags, check_unitarity=True)
        base_pw[(J, P)] = (o["D_ext"], o["n_chan"])
        if P == -1 and J <= 1.5:
            unit_pw[(J, P)] = (o["alpha_K"], o["M3df_unit_ext"], o["n_chan"])

    def _reconstruct(cA, cB):
        pw = {}
        for jp, (Dmat, nc) in base_pw.items():
            J, P = jp
            if jp in unit_pw:
                ce = (3.0 * cA + cB) if abs(J - 0.5) < 1e-9 else cB
                if ce != 0.0:
                    aK, U, _ = unit_pw[jp]
                    coeff = ce / (0.15**2)
                    Mmat = Dmat + (coeff / (1.0 + coeff * aK)) * U
                else:
                    Mmat = Dmat
            else:
                Mmat = Dmat
            pw[jp] = (Mmat, nc)
        def uu(ps_, ap_, ks_, ak_):
            ip = idx_map[round(float(np.linalg.norm(ps_)), 12)]
            ik = idx_map[round(float(np.linalg.norm(ks_)), 12)]
            d = {jp: mat[ip*nc:(ip+1)*nc, ik*nc:(ik+1)*nc] for jp, (mat, nc) in pw.items()}
            return eval_Xuu_from_JP(E, d, ps_, ap_, ks_, ak_, m_n=1.0, lmax=1, include_wigner=True)
        return antisymmetrize_3n(uu, pv, kv)

    M0 = _reconstruct(0.0, 0.0)
    for cA, cB in [(0.0, 0.0), (5.0, 0.0), (0.0, 5.0), (0.0, 100.0)]:
        M = _reconstruct(cA, cB)
        out_M3[f"c=({cA},{cB})"] = {
            "frob_norm": float(np.linalg.norm(M)),
            "max_abs": float(np.max(np.abs(M))),
            "df_frob_norm": float(np.linalg.norm(M - M0)),
            "df_rel_shift": float(np.linalg.norm(M - M0) / max(float(np.linalg.norm(M0)), 1e-30)),
            "M_00": complex(M[0, 0]),
        }
    print("  M_3 shifts:", {k: f"{v['df_rel_shift']:.3e}" for k, v in out_M3.items()}, flush=True)
    return {"p_vecs": [list(v) for v in pv], "k_vecs": [list(v) for v in kv], "cases": out_M3}


def main():
    t_start = time.time()
    results = {}
    for name, fn in [
        ("conv_nx_and_nsub", stage_1_conv_nx_and_nsub),
        ("conv_nphys_and_eps", stage_2_conv_nphys_eps),
        ("conv_Jmax", stage_3_conv_Jmax),
        ("E_scan", stage_4_E_scan),
        ("Kdf_scan", stage_5_Kdf_scan),
        ("ablations", stage_6_ablations),
        ("full_M3_examples", stage_7_full_M3_examples),
    ]:
        t0 = time.time()
        results[name] = fn()
        results[name]["_elapsed_s"] = round(time.time() - t0, 2)
        _save(results)
    results["_total_elapsed_s"] = round(time.time() - t_start, 2)
    _save(results)
    print(f"\nALL BENCHMARKS COMPLETE in {results['_total_elapsed_s']:.1f} s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
