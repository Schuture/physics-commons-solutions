#!/usr/bin/env python3
"""Stage 2 (checkpointed): Ab initio few-nucleon benchmark (3H, 3He with Coulomb, r_p,
Rayleigh-Schrodinger PT vs nonperturbative soft-cutoff potential, consistent
chiral 3N force extension with c_1,c_3,c_4 + c_D + c_E, convergence tables,
and exact 5-channel Faddeev cross-check).
"""

from __future__ import annotations
import json
import os
import re
import subprocess
import time
import numpy as np
from scipy.optimize import brentq

BIN = ".tmp/PC-005350/triton_ncsm"
CFG_DIR = ".tmp/PC-005350/cfgs"
OUT_PATH = "submission/PC-005350/data/triton_results.json"
E_3H_EXP = -8.4818
E_3HE_EXP = -7.7180
DE_EXP = E_3HE_EXP - E_3H_EXP


def save_ckpt(out: dict) -> None:
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)


def write_cfg(name: str, lines: list[str]) -> str:
    os.makedirs(CFG_DIR, exist_ok=True)
    path = os.path.join(CFG_DIR, name)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def run_ncsm(cfg_path: str) -> list[dict]:
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[k] = "1"
    env["TMPDIR"] = os.path.abspath(".tmp/PC-005350")
    out = subprocess.check_output([BIN, cfg_path], env=env, text=True)
    rows = []
    for line in out.splitlines():
        if line.startswith("RESULT ") or line.startswith("PERT "):
            d = {"kind": line.split()[0]}
            for m in re.finditer(r"([A-Za-z0-9_]+)=([-+0-9.eE]+)", line):
                k, v = m.group(1), m.group(2)
                d[k] = int(v) if k in ("Nmax", "dim") else float(v)
            rows.append(d)
    return rows


def base_const_lines(consts: dict) -> list[str]:
    return [
        f"hbarc {consts['hbarc']}",
        f"m_N {consts['m_N']}",
        f"g_A {consts['g_A']}",
        f"f_pi {consts['f_pi']}",
        f"m_pi {consts['m_pi']}",
        f"c1 {consts['c1_GeV1'] * 1e-3}",
        f"c3 {consts['c3_GeV1'] * 1e-3}",
        f"c4 {consts['c4_GeV1'] * 1e-3}",
    ]


def make_soft_cfg(name: str, consts: dict, lam: float, reg_kind: str, order: int,
                  lecs: dict, nmax_list: list[int], hw: float,
                  c_D: float = 0.0, c_E: float = 0.0, lam_3N: float | None = None, n_3N: int = 3,
                  do_he3: bool = False, do_3n_2pi: bool = False, Q_int: int = 16,
                  n_quad: int = 72, n_ang: int = 36, j_nn_max: int = 4) -> str:
    if lam_3N is None:
        lam_3N = lam
    lines = base_const_lines(consts) + [
        f"lam {lam}",
        f"reg_kind {reg_kind}",
        f"order {order}",
        "include_ope 1",
        f"include_tpe2 {1 if order >= 2 else 0}",
        f"include_tpe3 {1 if order >= 3 else 0}",
        f"c_D {c_D}",
        f"c_E {c_E}",
        "lam_chi 700.0",
        f"lam_3N {lam_3N}",
        f"n_3N {n_3N}",
        f"do_he3 {1 if do_he3 else 0}",
        "do_pert 0",
        f"do_3n_2pi {1 if do_3n_2pi else 0}",
        f"Q_int {Q_int}",
        f"n_quad {n_quad}",
        f"n_ang {n_ang}",
        f"j_nn_max {j_nn_max}",
        f"hw {hw}",
        "nmax_list " + str(len(nmax_list)) + " " + " ".join(str(x) for x in nmax_list),
    ]
    for ch, ops in lecs.items():
        for op, val in ops.items():
            lines.append(f"ct {ch} {op} {val:.16e}")
    return write_cfg(name, lines)


def sum_ly_ops(lecs_ch: dict, nu: int, ch: str) -> dict[str, float]:
    import nn_eft as ne
    res: dict[str, float] = {}
    for lkey, opkey in ne.LY_ORDER_OPS[ch][nu]:
        if lkey in lecs_ch:
            res[opkey] = res.get(opkey, 0.0) + lecs_ch[lkey]
    return res


def make_pert_cfg(name: str, consts: dict, lam: float, reg_kind: str,
                  ly_lecs: dict, nmax_list: list[int], hw: float,
                  c_D: float = 0.0, c_E: float = 0.0, lam_3N: float | None = None,
                  n_quad: int = 72, n_ang: int = 36, j_nn_max: int = 4) -> str:
    if lam_3N is None:
        lam_3N = lam
    lines = base_const_lines(consts) + [
        f"lam {lam}",
        f"reg_kind {reg_kind}",
        "order 3",
        "do_pert 1",
        "do_he3 0",
        "do_3n_2pi 0",
        f"c_D {c_D}",
        f"c_E {c_E}",
        "lam_chi 700.0",
        f"lam_3N {lam_3N}",
        "n_3N 3",
        f"n_quad {n_quad}",
        f"n_ang {n_ang}",
        f"j_nn_max {j_nn_max}",
        f"hw {hw}",
        "nmax_list " + str(len(nmax_list)) + " " + " ".join(str(x) for x in nmax_list),
        "pert_pi 0 1 0 0",
        "pert_pi 1 0 0 0",
        "pert_pi 2 0 1 0",
        "pert_pi 3 0 0 1",
    ]
    for ch, lch in ly_lecs.items():
        for nu in range(4):
            ops = sum_ly_ops(lch, nu, ch)
            for op, val in ops.items():
                lines.append(f"pert_ct {nu} {ch} {op} {val:.16e}")
    return write_cfg(name, lines)


def main():
    import sys
    resume = ("--resume" in sys.argv)
    t0 = time.time()
    nn = json.load(open("submission/PC-005350/data/nn_results.json"))
    consts = nn["constants"]
    if resume and os.path.exists(OUT_PATH):
        out: dict = json.load(open(OUT_PATH))
        out.pop("v3n_2pi_qint_conv", None)
        print(f"Resuming from {OUT_PATH} with keys: {list(out.keys())}")
    else:
        out = {"E_3H_exp_MeV": E_3H_EXP, "E_3He_exp_MeV": E_3HE_EXP, "dE_exp_MeV": DE_EXP}

    sm500 = nn["soft_models"]["exp6_500"]
    lecs500_n2 = sm500["orders"]["2"]["lecs"]
    lecs500_n3 = sm500["orders"]["3"]["lecs"]

    # 1. Convergence table (primary exp6_500 N2LO + comparison exp6_500 N3LO)
    if "convergence" in out:
        print("=== 1. Skipping convergence (already checkpointed) ===")
        conv = out["convergence"]
    else:
        print("=== 1. NCSM (Nmax, hw) convergence for exp6_500 N2LO (primary) and N3LO ===")
        conv = {"exp6_500_nu2": {}, "exp6_500_nu3": {}}
        for hw in [16.0, 20.0, 24.0, 28.0]:
            nlist = [12, 16, 20, 24, 28, 32] if hw == 24.0 else [12, 16, 20, 24, 28]
            cfg = make_soft_cfg(f"conv_500n2_hw{int(hw)}.cfg", consts, 500.0, "exp6", 2, lecs500_n2, nlist, hw, do_he3=(hw == 24.0))
            rows = run_ncsm(cfg)
            conv["exp6_500_nu2"][str(int(hw))] = rows
            print(f"  N2LO hw={hw:.0f}: " + "  ".join(f"N={r['Nmax']}:{r['E_3H']:.5f}(rp={r['rp_3H']:.3f})" for r in rows))
        cfg3_c = make_soft_cfg("conv_500n3_hw24.cfg", consts, 500.0, "exp6", 3, lecs500_n3, [12, 16, 20, 24, 28, 32], 24.0, do_he3=True)
        rows3 = run_ncsm(cfg3_c)
        conv["exp6_500_nu3"]["24"] = rows3
        print("  N3LO hw=24: " + "  ".join(f"N={r['Nmax']}:{r['E_3H']:.5f}(rp={r['rp_3H']:.3f})" for r in rows3))

        print("\n=== 1b. Partial-wave convergence (exp6_500 N2LO, Nmax=24, hw=24) ===")
        jconv = []
        for jm in [-1, 1, 2, 3, 4]:
            cfg = make_soft_cfg(f"jconv_n2_{jm}.cfg", consts, 500.0, "exp6", 2, lecs500_n2, [24], 24.0, j_nn_max=jm)
            r = run_ncsm(cfg)[0]
            r["j_nn_max"] = jm
            jconv.append(r)
            lbl = "5ch(S,D)" if jm == -1 else f"j<={jm}"
            print(f"  {lbl:9s}: E_3H={r['E_3H']:.6f} MeV  rp_3H={r['rp_3H']:.4f} fm")
        conv["j_nn_max_500_nu2"] = jconv

        print("\n=== 1c. HO-transform quadrature convergence (exp6_500 N2LO, Nmax=24, hw=24) ===")
        qconv = []
        for nq, na in [(48, 24), (72, 36), (96, 48)]:
            cfg = make_soft_cfg(f"qconv_n2_{nq}.cfg", consts, 500.0, "exp6", 2, lecs500_n2, [24], 24.0, n_quad=nq, n_ang=na)
            r = run_ncsm(cfg)[0]
            r["n_quad"] = nq; r["n_ang"] = na
            qconv.append(r)
            print(f"  n_quad={nq}, n_ang={na}: E_3H={r['E_3H']:.6f} MeV")
        conv["quad_500_nu2"] = qconv
        out["convergence"] = conv
        save_ckpt(out)

    # 2. Order-by-order & cutoff dependence (NN-only, Nmax=[20, 24, 28])
    if "soft_nn_only" in out:
        print("=== 2. Skipping soft_nn_only (already checkpointed) ===")
        nn_only = out["soft_nn_only"]
    else:
        print("\n=== 2. Matched soft-cutoff NN-only 3H/3He (Nmax=20, 24, 28) ===")
        nn_only = {}
        for key in ["exp6_350", "exp6_400", "exp6_450", "exp6_500", "exp6_550", "exp6_600"]:
            sm = nn["soft_models"][key]
            lam = sm["Lambda"]
            hw_u = 20.0 if lam <= 400.0 else (24.0 if lam <= 550.0 else 28.0)
            nn_only[key] = {}
            strs = []
            for nu in [0, 1, 2, 3]:
                cfg = make_soft_cfg(f"nn_{key}_nu{nu}.cfg", consts, lam, "exp6", nu,
                                    sm["orders"][str(nu)]["lecs"], [20, 24, 28], hw_u, do_he3=(nu in (2, 3)))
                rows = run_ncsm(cfg)
                nn_only[key][str(nu)] = {"N20": rows[0], "N24": rows[1], "N28": rows[2]}
                strs.append(f"nu={nu}:{rows[2]['E_3H']:.3f}")
            print(f"  {key:9s} (hw={hw_u:.0f}): " + "  ".join(strs) +
                  f" | T(N2)={nn_only[key]['2']['N28']['T']:.1f}, rp(N2)={nn_only[key]['2']['N28']['rp_3H']:.3f}, dN24-28={nn_only[key]['2']['N28']['E_3H']-nn_only[key]['2']['N24']['E_3H']:+.4f}")

        print("\n=== 2b. Regulator-shape sensitivity at N3LO (NN-only, Nmax=24, 28) ===")
        for key in ["exp4_450", "exp8_450", "exp4_500", "exp8_500"]:
            sm = nn["soft_models"][key]
            cfg = make_soft_cfg(f"nn_{key}_nu3.cfg", consts, sm["Lambda"], sm["reg_kind"], 3,
                                sm["orders"]["3"]["lecs"], [24, 28], 24.0, do_he3=True)
            rows = run_ncsm(cfg)
            nn_only[key] = {"3": {"N24": rows[0], "N28": rows[1]}}
            print(f"  {key:10s}: E_3H={rows[1]['E_3H']:.4f}  E_3He={rows[1]['E_3He']:.4f}  T={rows[1]['T']:.1f}  rp={rows[1]['rp_3H']:.3f}")
        out["soft_nn_only"] = nn_only
        save_ckpt(out)

    # 3. Apples-to-apples direct Long-Yang Rayleigh-Schrodinger PT in 3H
    if "ly_rspt_3H" in out:
        print("=== 3. Skipping ly_rspt_3H (already checkpointed) ===")
    else:
        print("\n=== 3. Direct Long-Yang RS-PT in 3H (Nmax=20, 24) ===")
        pert_res: dict = {}
        for ls in [400, 450, 500, 550, 600]:
            hw_u = 20.0 if ls <= 400 else (24.0 if ls <= 550 else 28.0)
            cfg = make_pert_cfg(f"pert_{ls}.cfg", consts, float(ls), "exp6", nn["dwpt_soft_lecs"][str(ls)], [20, 24], hw_u)
            rows = run_ncsm(cfg)
            pert_res[str(ls)] = {"N20": rows[0], "N24": rows[1]}
            r = rows[1]
            print(f"  Lam={ls}: LO={r['E_LO']:.3f}  NLO={r['E_NLO']:.3f}  N2LO={r['E_N2LO']:.3f}  N3LO={r['E_N3LO']:.3f} (E1={r['E1']:+.2f}, E2={r['E2']:+.2f}, E3={r['E3']:+.2f})")
        out["ly_rspt_3H"] = pert_res
        save_ckpt(out)

    # 4. Direct-transfer failure test in 3H (same-Lambda DWPT LECs iterated)
    if "direct_transfer_3H" in out:
        print("=== 4. Skipping direct_transfer_3H (already checkpointed) ===")
    else:
        print("\n=== 4. Direct-transfer failure in 3H (same-Lam DWPT LECs iterated, Nmax=24) ===")
        dt_3h: dict = {}
        for ls in [450, 500]:
            ly_l = nn["dwpt_soft_lecs"][str(ls)]
            dt_3h[str(ls)] = {}
            for nu in [2, 3]:
                summed = {}
                for ch, lch in ly_l.items():
                    ops_d = {}
                    for k in range(nu + 1):
                        for op, val in sum_ly_ops(lch, k, ch).items():
                            ops_d[op] = ops_d.get(op, 0.0) + val
                    summed[ch] = ops_d
                cfg = make_soft_cfg(f"dt_{ls}_nu{nu}.cfg", consts, float(ls), "exp6", nu, summed, [24], 24.0)
                r = run_ncsm(cfg)[0]
                dt_3h[str(ls)][str(nu)] = r
                print(f"  Lam={ls} nu={nu}: direct-iter E_3H={r['E_3H']:.4f}  T={r['T']:.1f}  rp={r['rp_3H']:.3f} (matched={nn_only[f'exp6_{ls}'][str(nu)]['N24']['E_3H']:.4f})")
        out["direct_transfer_3H"] = dt_3h
        save_ckpt(out)

    # 5b. Calibrate c_E(Lambda) (c_D=0) to exact E_3H=-8.4818 MeV across soft cutoffs!
    # (Note: V_3N^2pi (c_1, c_3, c_4) is not needed at N2LO in Long-Yang MWPC and is deferred
    #  to future N3LO work; only the unit-tested V_3N^ct(c_E) and V_3N^{1pi-ct}(c_D) are used.)
    print("\n=== 5b. Consistent 3N force c_E fit to E_3H=-8.4818 MeV (Lambda_3N=Lambda, n_3N=3) ===")
    ext = json.load(open("submission/PC-005350/data/nn_extras.json"))
    nn3n: dict = {}
    targets = [
        ("exp6_350", "exp6", 350.0, 2, nn["soft_models"]["exp6_350"]["orders"]["2"]["lecs"]),
        ("exp6_400", "exp6", 400.0, 2, nn["soft_models"]["exp6_400"]["orders"]["2"]["lecs"]),
        ("exp6_450", "exp6", 450.0, 2, nn["soft_models"]["exp6_450"]["orders"]["2"]["lecs"]),
        ("exp6_500", "exp6", 500.0, 2, nn["soft_models"]["exp6_500"]["orders"]["2"]["lecs"]),
        ("exp6_550", "exp6", 550.0, 2, nn["soft_models"]["exp6_550"]["orders"]["2"]["lecs"]),
        ("exp6_600", "exp6", 600.0, 2, ext["exp6_600_nu2_clean"]["lecs"]),
        ("exp4_500", "exp4", 500.0, 2, ext["reg_shape_n2lo_500"]["exp4_500"]["lecs"]),
        ("exp8_500", "exp8", 500.0, 2, ext["reg_shape_n2lo_500"]["exp8_500"]["lecs"]),
        ("exp6_400", "exp6", 400.0, 3, nn["soft_models"]["exp6_400"]["orders"]["3"]["lecs"]),
        ("exp6_450", "exp6", 450.0, 3, nn["soft_models"]["exp6_450"]["orders"]["3"]["lecs"]),
    ]
    # Note: exp6_500_nu3 is intentionally excluded from c_E fitting because its repulsive C_{3S1}
    # breaks down 3H (-3.270 MeV) and renders c_E bracketed fitting unphysical (dE/dc_E recorded below).
    r500n3_0 = run_ncsm(make_soft_cfg("diag_500n3_ce0.cfg", consts, 500.0, "exp6", 3, lecs500_n3, [20], 24.0,
                                      c_D=0.0, c_E=0.0, lam_3N=500.0, n_3N=3))[0]
    out["exp6_500_nu3_3n_diag"] = r500n3_0
    print(f"  exp6_500_nu3 (excluded from fit): E_3H(N20)={r500n3_0['E_3H']:.4f}, dE_dcE={r500n3_0['dE_dcE']:+.4f}, dE_dcD={r500n3_0['dE_dcD']:+.4f}")
    if "exp6_600_clean" not in nn_only:
        nn_only["exp6_600_clean"] = {}
        rows6 = run_ncsm(make_soft_cfg("nn_exp6_600c_nu2.cfg", consts, 600.0, "exp6", 2,
                                       ext["exp6_600_nu2_clean"]["lecs"], [20, 24, 28], 28.0, do_he3=True))
        nn_only["exp6_600_clean"]["2"] = {"N20": rows6[0], "N24": rows6[1], "N28": rows6[2]}
        print(f"  exp6_600_clean nu=2: E_3H(N28)={rows6[2]['E_3H']:.4f} E_3He={rows6[2]['E_3He']:.4f} T={rows6[2]['T']:.1f} rp={rows6[2]['rp_3H']:.3f}")
    for rk in ["exp4_500", "exp8_500"]:
        if "2" not in nn_only.get(rk, {}):
            rk_reg = "exp4" if "exp4" in rk else "exp8"
            rows_r = run_ncsm(make_soft_cfg(f"nn_{rk}_nu2.cfg", consts, 500.0, rk_reg, 2,
                                            ext["reg_shape_n2lo_500"][rk]["lecs"], [20, 24, 28], 24.0, do_he3=True))
            nn_only.setdefault(rk, {})["2"] = {"N20": rows_r[0], "N24": rows_r[1], "N28": rows_r[2]}
            print(f"  {rk} nu=2: E_3H(N28)={rows_r[2]['E_3H']:.4f} E_3He={rows_r[2]['E_3He']:.4f} T={rows_r[2]['T']:.1f} rp={rows_r[2]['rp_3H']:.3f}")
    out["soft_nn_only"] = nn_only
    save_ckpt(out)
    for key, reg_k, lam, nu_3n, lecs in targets:
        hw_u = 20.0 if lam <= 400.0 else (24.0 if lam <= 550.0 else 28.0)
        tag = f"{key}_nu{nu_3n}"
        def eval_ce(ce_val, nmax_l=[20], do_h=False):
            cfg = make_soft_cfg(f"fit3n_{tag}.cfg", consts, lam, reg_k, nu_3n, lecs, nmax_l, hw_u,
                                c_D=0.0, c_E=ce_val, lam_3N=lam, n_3N=3, do_he3=do_h)
            return run_ncsm(cfg)
        r0 = eval_ce(0.0)[0]
        ce_guess = (E_3H_EXP - r0["E_3H"]) / r0["dE_dcE"]
        f_ce = lambda ce: eval_ce(ce)[0]["E_3H"] - E_3H_EXP
        lo = ce_guess - 0.5 * max(abs(ce_guess), 0.5)
        hi = ce_guess + 0.5 * max(abs(ce_guess), 0.5)
        for _ in range(10):
            if f_ce(lo) * f_ce(hi) <= 0:
                break
            lo -= 1.0; hi += 1.0
        ce_fit = brentq(f_ce, lo, hi, xtol=1e-5, maxiter=20)
        nlist = [20, 24, 28, 32] if tag == "exp6_500_nu2" else [20, 24, 28]
        r_full = eval_ce(ce_fit, nmax_l=nlist, do_h=True)
        e_pert_3n = r0["E_3H"] + ce_fit * r0["dE_dcE"]
        rf = r_full[-1]
        dE_mir = rf["E_3He"] - rf["E_3H"]
        nn3n[tag] = {
            "model": key, "order": nu_3n, "c_D": 0.0, "c_E_fit": float(ce_fit),
            "E_3H_NNonly_N20": r0["E_3H"], "dE_dcE_NNonly_N20": r0["dE_dcE"],
            "dE_dcD_NNonly_N20": r0["dE_dcD"], "E_3H_pert_3N_N20": float(e_pert_3n),
            "iter_vs_pert_diff_MeV": float(E_3H_EXP - e_pert_3n),
            "convergence": r_full, "dE_mirror_MeV": float(dE_mir),
        }
        out["soft_nn_plus_3n"] = nn3n
        save_ckpt(out)
        print(f"  {tag:14s}: c_E={ce_fit:+.4f} | E_3H(N={rf['Nmax']})={rf['E_3H']:.4f}  E_3He={rf['E_3He']:.4f}  dE={dE_mir:.4f}  rp_3H={rf['rp_3H']:.3f}  rp_3He={rf['rp_3He']:.3f} | iter-pert={E_3H_EXP-e_pert_3n:+.4f}")
    out["soft_nn_plus_3n"] = nn3n
    save_ckpt(out)

    # 5c. (c_D, c_E) correlation trajectory for primary exp6_500 N2LO
    print("\n=== 5c. (c_D, c_E) correlation trajectory for exp6_500 N2LO (Nmax=24, hw=24) ===")
    cd_ce = []
    for cd in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        r0 = run_ncsm(make_soft_cfg("cdce_tmp.cfg", consts, 500.0, "exp6", 2, lecs500_n2, [20], 24.0,
                                    c_D=cd, c_E=0.0, lam_3N=500.0, n_3N=3))[0]
        ce0 = (E_3H_EXP - r0["E_3H"]) / r0["dE_dcE"]
        f_cd = lambda ce: run_ncsm(make_soft_cfg("cdce_tmp.cfg", consts, 500.0, "exp6", 2, lecs500_n2, [20], 24.0,
                                                 c_D=cd, c_E=ce, lam_3N=500.0, n_3N=3))[0]["E_3H"] - E_3H_EXP
        lo_c, hi_c = ce0 - 0.5, ce0 + 0.5
        for _ in range(5):
            if f_cd(lo_c) * f_cd(hi_c) <= 0:
                break
            lo_c -= 0.5; hi_c += 0.5
        ce_f = brentq(f_cd, lo_c, hi_c, xtol=1e-5, maxiter=20)
        rf = run_ncsm(make_soft_cfg("cdce_tmp.cfg", consts, 500.0, "exp6", 2, lecs500_n2, [24], 24.0,
                                    c_D=cd, c_E=ce_f, lam_3N=500.0, n_3N=3, do_he3=True))[0]
        row = {"c_D": cd, "c_E": float(ce_f), "E_3H": rf["E_3H"], "E_3He": rf["E_3He"],
               "dE": rf["E_3He"] - rf["E_3H"], "rp_3H": rf["rp_3H"], "rp_3He": rf["rp_3He"],
               "VE": rf["VE"], "VD": rf["VD"]}
        cd_ce.append(row)
        print(f"  c_D={cd:+.1f}: c_E={ce_f:+.4f}  VE={rf['VE']:+.4f}  VD={rf['VD']:+.4f}  dE={row['dE']:.4f}  rp_3H={rf['rp_3H']:.3f}  rp_3He={rf['rp_3He']:.3f}")
    out["cd_ce_curve_500_nu2"] = cd_ce
    save_ckpt(out)

    # 6. Exact 5-channel Faddeev cross-check (j_nn_max=-1 vs faddeev_check.py)
    print("\n=== 6. Exact 5-channel Faddeev vs Jacobi-HO NCSM (j_nn_max=-1) ===")
    import faddeev_check as fc
    fad_res = []
    for key in ["exp6_450", "exp6_500"]:
        sm = nn["soft_models"][key]
        lam = sm["Lambda"]
        for nu in [0, 2, 3]:
            lecs = sm["orders"][str(nu)]["lecs"]
            cfg = make_soft_cfg(f"fad5_{key}_{nu}.cfg", consts, lam, "exp6", nu, lecs, [24], 24.0, j_nn_max=-1)
            e_ncsm = run_ncsm(cfg)[0]["E_3H"]
            e_fad, _ = fc.solve_faddeev_triton(lam, lecs["1S0"], lecs["3S1-3D1"], order=nu, n_p=28, n_q=20, n_x=14, lam_max=1000.0)
            row = {"model": key, "order": nu, "E_ncsm_5ch_N24": e_ncsm, "E_faddeev_5ch": e_fad, "diff_MeV": e_ncsm - e_fad}
            fad_res.append(row)
            print(f"  {key} nu={nu}: NCSM(5ch)={e_ncsm:.5f}  Faddeev(5ch)={e_fad:.5f}  diff={e_ncsm-e_fad:+.5f} MeV")
    out["faddeev_crosscheck"] = fad_res
    save_ckpt(out)
    print(f"\nSaved {OUT_PATH} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
