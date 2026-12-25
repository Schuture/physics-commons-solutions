#!/usr/bin/env python3
"""Parse calc_1overN output logs in data/, print convergence tables, q->0 fit
sensitivity, N=1 extrapolations (strict 1/N, resummed ratio, Pade [0/1],
experimental c0), Pippard pair size, BEC4/BCS3 checks, and write data/results.json.
"""
import json, os, re, sys
import numpy as np


def parse_log(path):
    txt = open(path).read()
    m_cfg = re.search(r"CONFIG:.*", txt)
    cfg = m_cfg.group(0)
    m = re.search(r"N=inf: D=([0-9.eE+-]+) n0=([0-9.eE+-]+) kF=([0-9.eE+-]+) xi0=([0-9.eE+-]+) c0=([0-9.eE+-]+)", txt)
    D, n0, kF, xi0, c0 = map(float, m.groups())
    m = re.search(r"THERMO.*?: f1=([0-9.eE+-]+) df1/dmu=([0-9.eE+-]+).*df1/dD=([0-9.eE+-]+).*M11=([0-9.eE+-]+) dD1=([0-9.eE+-]+)", txt)
    f1, df1_dmu, df1_dD, M11, dD1 = map(float, m.groups())
    m_ia = re.search(r"inv_a=([0-9.eE+-]+)", cfg)
    inv_a = float(m_ia.group(1))
    T = []
    for mt in re.finditer(r"T q=([0-9.]+): P=([0-9.eE+-]+) \(Px=([0-9.eE+-]+) Py=([0-9.eE+-]+).*?\) gap=([0-9.eE+-]+) chiT1=([0-9.eE+-]+) chiT1/q2=([0-9.eE+-]+) chiT0/q2=([0-9.eE+-]+)", txt):
        T.append(tuple(map(float, mt.groups())))
    L = []
    for ml in re.finditer(r"L q=([0-9.]+): dir=([0-9.eE+-]+).*?gap=([0-9.eE+-]+) chi1=([0-9.eE+-]+) chi0=([0-9.eE+-]+) r0=([0-9.eE+-]+)", txt):
        L.append(tuple(map(float, ml.groups())))
    return dict(cfg=cfg, inv_a=inv_a, D=D, n0=n0, kF=kF, xi0=xi0, c0=c0,
                f1=f1, df1_dmu=df1_dmu, df1_dD=df1_dD, M11=M11, dD1=dD1,
                T=np.array(T), L=np.array(L))


def fit_q0(q, y, mode="lin_q2"):
    if len(q) == 1:
        return float(y[0]), 0.0
    q2 = q * q
    if mode == "lin_q2":
        A = np.vstack([np.ones_like(q2), q2]).T
    elif mode == "quad_q2":
        A = np.vstack([np.ones_like(q2), q2, q2 * q2]).T
    elif mode == "log_q2":
        A = np.vstack([np.ones_like(q2), q2, q2 * np.log(q)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(coef[0]), float(coef[1])


def extract_unitary(d, qmax_fit=0.21, mode="lin_q2", dD1_override=None):
    c0, n0, xi0 = d["c0"], d["n0"], d["xi0"]
    c0_1 = -d["f1"]
    n1_over_n0 = c0_1 / c0
    chi0_0 = -1.5 * n0
    chi0_1_exact = -3.75 * c0_1

    Tm = d["T"][d["T"][:, 0] > 0]
    L0 = d["L"][d["L"][:, 0] == 0][0]
    Lm = d["L"][d["L"][:, 0] > 0]
    qT, qL = Tm[:, 0], Lm[:, 0]

    # Optional dD1 sensitivity override:
    dD1_scale = 1.0 if dD1_override is None else (dD1_override / d["dD1"])
    chiT0_q2 = Tm[:, 7]
    P_q2 = Tm[:, 1] / qT**2
    gapT_q2 = (Tm[:, 4] / qT**2) * dD1_scale
    chiT1_q2 = P_q2 + gapT_q2

    chi0_q2 = (Lm[:, 4] - L0[4]) / qL**2
    dirL_q2 = (Lm[:, 1] - L0[1]) / qL**2
    gapL_q2 = ((Lm[:, 2] - L0[2]) / qL**2) * dD1_scale
    chi1_q2 = dirL_q2 + gapL_q2

    mT, mL = qT <= qmax_fit, qL <= qmax_fit
    cT0, _ = fit_q0(qT[mT], chiT0_q2[mT], mode=mode)
    cT1, _ = fit_q0(qT[mT], chiT1_q2[mT], mode=mode)
    cL0, _ = fit_q0(qL[mL], chi0_q2[mL], mode=mode)
    cL1, _ = fit_q0(qL[mL], chi1_q2[mL], mode=mode)

    c1_0, c1_1 = -0.5 * cL0, -0.5 * cL1
    c2_0, c2_1 = cT0 / 3.0, cT1 / 3.0
    lamVW_0 = (8.0 / 3.0) * cL0 / (-chi0_0)
    lamVW_1 = lamVW_0 * (cL1 / cL0 - n1_over_n0)
    lamT_0 = (8.0 / 3.0) * (-cT0) / n0
    lamT_1 = lamT_0 * (cT1 / cT0 - n1_over_n0)
    gam_0 = lamVW_0 - (4.0 / 3.0) * lamT_0
    gam_1 = lamVW_1 - (4.0 / 3.0) * lamT_1

    lamVW_res = -(64.0 / 45.0) * (c1_0 + c1_1) / (c0 + c0_1)
    lamT_res = -(16.0 / 5.0) * (c2_0 + c2_1) / (c0 + c0_1)
    gam_res = lamVW_res - (4.0 / 3.0) * lamT_res

    pade = lambda a0, a1: a0 / (1.0 - a1 / a0)
    xi_dsr = xi0 * (1.0 + n1_over_n0)**(-2.0 / 3.0)
    # Experimental c0 = 0.168(3) (Ku et al. 2012, cited in Beane et al. 2025 Eq. (2.5))
    c0_exp = 0.168
    gam_exp_c0 = (64.0 / 45.0) * (3.0 * (c2_0 + c2_1) - (c1_0 + c1_1)) / c0_exp
    # Pippard pair size xi_p * k_F from HPZ Eq. (3.1): n_s(q)/n = 1 - (pi^2/30)(xi_p k_F)^2 (q/k_F)^2
    # while n_s(q)/n = 1 + chi_T(q)/n = 1 - (3/4)(lambda_T/xi)(q/k_F)^2
    xip_0 = float(np.sqrt((30.0 / np.pi**2) * (0.75 * lamT_0 / xi0)))
    xip_res = float(np.sqrt((30.0 / np.pi**2) * (0.75 * lamT_res / xi_dsr)))

    return dict(
        cfg=d["cfg"], n0=n0, xi0=xi0, xi_dsr=xi_dsr, c0_0=c0, c0_1=c0_1,
        c0_ratio=n1_over_n0, dD1=d["dD1"] if dD1_override is None else dD1_override,
        P0=float(d["T"][d["T"][:, 0] == 0][0, 1]),
        Py0=float(d["T"][d["T"][:, 0] == 0][0, 3]),
        chi1_0=float(L0[3]), chi1_0_exact=chi0_1_exact,
        chi1_0_rel_err=float(abs(L0[3] - chi0_1_exact) / abs(chi0_1_exact)),
        c1_0=c1_0, c1_1=c1_1, c1_ratio=c1_1 / c1_0,
        c2_0=c2_0, c2_1=c2_1, c2_ratio=c2_1 / c2_0,
        lamVW_0=lamVW_0, lamVW_1=lamVW_1, lamVW_strict=lamVW_0 + lamVW_1,
        lamVW_resum=lamVW_res, lamVW_pade=pade(lamVW_0, lamVW_1),
        lamT_0=lamT_0, lamT_1=lamT_1, lamT_strict=lamT_0 + lamT_1,
        lamT_resum=lamT_res, lamT_pade=pade(lamT_0, lamT_1),
        gam_0=gam_0, gam_1=gam_1, gam_strict=gam_0 + gam_1,
        gam_resum=gam_res, gam_pade=pade(gam_0, gam_1),
        gam_diff_pade=pade(lamVW_0, lamVW_1) - (4.0 / 3.0) * pade(lamT_0, lamT_1),
        gam_exp_c0=gam_exp_c0,
        xip_kF_0=xip_0, xip_kF_resum=xip_res,
        q_table={
            f"{qT[i]:.3f}": dict(
                P_q2=float(P_q2[i]), gapT_q2=float(gapT_q2[i]),
                chiT1_q2=float(chiT1_q2[i]), chiT0_q2=float(chiT0_q2[i]),
                dirL_q2=float(dirL_q2[i]), gapL_q2=float(gapL_q2[i]),
                chi1_q2=float(chi1_q2[i]), chi0_q2=float(chi0_q2[i]),
            ) for i in range(len(qT))
        }
    )


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ddir = os.path.join(base, "data")
    out = {"unitary": {}, "fit_sensitivity": {}, "dD1_sensitivity": {}, "controls": {}}

    uni_files = [("G1B", "uni_g1b.log"), ("G2", "uni_g2.log"), ("G3", "uni_g3.log"), ("G4", "uni_g4.log")]
    print("=== UNITARY CONVERGENCE TABLE (q -> 0 via lin_q2, q <= 0.20) ===")
    print(f"{'Grid':>4s} {'P(0)':>10s} {'chi1(0)err':>10s} {'c1^(1)':>10s} {'c2^(1)':>10s} "
          f"{'lamVW^(1)':>10s} {'lamT^(1)':>10s} {'gam^(1)':>10s} {'gam_str':>9s} {'gam_res':>9s}")
    for lbl, fn in uni_files:
        p = os.path.join(ddir, fn)
        if not os.path.exists(p):
            continue
        d = parse_log(p)
        res = extract_unitary(d, qmax_fit=0.21, mode="lin_q2")
        out["unitary"][lbl] = res
        print(f"{lbl:>4s} {res['P0']:+10.2e} {res['chi1_0_rel_err']*100:9.3f}% {res['c1_1']:+10.6f} "
              f"{res['c2_1']:+10.6f} {res['lamVW_1']:+10.6f} {res['lamT_1']:+10.6f} "
              f"{res['gam_1']:+10.6f} {res['gam_strict']:+9.5f} {res['gam_resum']:+9.5f}")

    # Matched q=0.10 comparison across all available grids
    print("\n=== MATCHED q = 0.100 COMPARISON ACROSS GRIDS ===")
    print(f"{'Grid':>4s} {'P/q2':>11s} {'chiT1/q2':>11s} {'dirL_q2':>11s} {'chi1_q2':>11s} {'chi1(0)':>11s}")
    for lbl, _ in uni_files:
        if lbl not in out["unitary"]:
            continue
        r = out["unitary"][lbl]
        qt = r["q_table"]["0.100"]
        print(f"{lbl:>4s} {qt['P_q2']:+11.7f} {qt['chiT1_q2']:+11.7f} {qt['dirL_q2']:+11.7f} "
              f"{qt['chi1_q2']:+11.7f} {r['chi1_0']:+11.7f}")

    # Fit-model sensitivity on G2 and G3
    print("\n=== q -> 0 FIT SENSITIVITY (G2 & G3) ===")
    for lbl, fn in [("G2", "uni_g2.log"), ("G3", "uni_g3.log")]:
        d = parse_log(os.path.join(ddir, fn))
        tests = [("q<=0.20 lin_q2", 0.21, "lin_q2"), ("q<=0.20 quad_q2", 0.21, "quad_q2")]
        if lbl == "G2":
            tests += [("q<=0.15 lin_q2", 0.16, "lin_q2"), ("q<=0.30 lin_q2", 0.31, "lin_q2"),
                      ("q<=0.30 quad_q2", 0.31, "quad_q2"), ("q<=0.30 log_q2", 0.31, "log_q2")]
        else:
            tests += [("q<=0.10 lin_q2", 0.11, "lin_q2")]
        out["fit_sensitivity"][lbl] = {}
        for tname, qm, md in tests:
            r = extract_unitary(d, qmax_fit=qm, mode=md)
            out["fit_sensitivity"][lbl][tname] = dict(
                c1_1=r["c1_1"], c2_1=r["c2_1"], lamVW_1=r["lamVW_1"],
                lamT_1=r["lamT_1"], gam_1=r["gam_1"], gam_resum=r["gam_resum"]
            )
            print(f"  {lbl} {tname:16s}: c1^(1)={r['c1_1']:+.6f}  c2^(1)={r['c2_1']:+.6f}  "
                  f"gam^(1)={r['gam_1']:+.6f}  gam_res={r['gam_resum']:+.6f}")

    # dD1 Kmax sensitivity on G3 and G4 (exact values from verify_bloch_and_df1.py Check 1, 80x80x40 grid)
    print("\n=== dD1 Kmax SENSITIVITY ON G3 & G4 (verify_bloch_and_df1.py 80x80x40) ===")
    d3 = parse_log(os.path.join(ddir, "uni_g3.log"))
    for tag, val in [("G3_raw", d3["dD1"]), ("G3_Kmax40", 0.3397996), ("G3_Kmax60", 0.3404449), ("G3_Kmax80", 0.3385520), ("G3_Kmax120", 0.3415311)]:
        r = extract_unitary(d3, qmax_fit=0.21, mode="lin_q2", dD1_override=val)
        out["dD1_sensitivity"][tag] = dict(dD1=val, c1_1=r["c1_1"], c2_1=r["c2_1"], lamVW_1=r["lamVW_1"], lamT_1=r["lamT_1"], gam_1=r["gam_1"], gam_resum=r["gam_resum"])
        print(f"  {tag:12s} (dD1={val:+.6f}): c1^(1)={r['c1_1']:+.6f}  c2^(1)={r['c2_1']:+.6f}  gam^(1)={r['gam_1']:+.6f}  gam_res={r['gam_resum']:+.6f}")
    if os.path.exists(os.path.join(ddir, "uni_g4.log")):
        d4 = parse_log(os.path.join(ddir, "uni_g4.log"))
        for tag, val in [("G4_raw", d4["dD1"]), ("G4_Kmax120", 0.3415311)]:
            r = extract_unitary(d4, qmax_fit=0.21, mode="lin_q2", dD1_override=val)
            out["dD1_sensitivity"][tag] = dict(dD1=val, c1_1=r["c1_1"], c2_1=r["c2_1"], lamVW_1=r["lamVW_1"], lamT_1=r["lamT_1"], gam_1=r["gam_1"], gam_resum=r["gam_resum"])
            print(f"  {tag:12s} (dD1={val:+.6f}): c1^(1)={r['c1_1']:+.6f}  c2^(1)={r['c2_1']:+.6f}  gam^(1)={r['gam_1']:+.6f}  gam_res={r['gam_resum']:+.6f}")

    # Summary of G3 (relied-upon)
    g3 = out["unitary"]["G3"]
    print("\n=== RELIED-UPON G3 SUMMARY ===")
    print(f"  c0(N) = {g3['c0_0']:.6f} + {g3['c0_1']:+.6f}/N  (xi_DSR = {g3['xi_dsr']:.5f}, Pippard xi_p kF: {g3['xip_kF_0']:.3f} -> {g3['xip_kF_resum']:.3f})")
    print(f"  c1_MV = {g3['c1_0']:+.6f} + {g3['c1_1']:+.6f}/N  (ratio {g3['c1_ratio']:+.4f})")
    print(f"  c2_MV = {g3['c2_0']:+.6f} + {g3['c2_1']:+.6f}/N  (ratio {g3['c2_ratio']:+.4f})")
    print(f"  lamVW = {g3['lamVW_0']:.6f} + {g3['lamVW_1']:+.6f}/N | strict={g3['lamVW_strict']:+.5f} resum={g3['lamVW_resum']:+.5f} Pade[0/1]={g3['lamVW_pade']:+.5f}")
    print(f"  lamT  = {g3['lamT_0']:.6f} + {g3['lamT_1']:+.6f}/N | strict={g3['lamT_strict']:+.5f} resum={g3['lamT_resum']:+.5f} Pade[0/1]={g3['lamT_pade']:+.5f}")
    print(f"  gamma = {g3['gam_0']:+.6f} + {g3['gam_1']:+.6f}/N | strict={g3['gam_strict']:+.5f} resum={g3['gam_resum']:+.5f} Pade[0/1]={g3['gam_pade']:+.5f} diffPade={g3['gam_diff_pade']:+.5f} exp_c0={g3['gam_exp_c0']:+.5f}")

    # Controls: BEC4 and BCS3 (using exact non-scale-invariant n1/n0 from verify_bloch_and_df1.py!)
    print("\n=== BEC4 & BCS3 CONTROLS (exact finite-diff n1/n0) ===")
    for lbl, fn, n1_n0_exact, chi1_0_exact in [
        ("BEC4_fine", "bec_fine.log", 1.74956, -1.041953),
        ("BCS3_fine", "bcs_fine.log", 0.49872, -0.105606),
    ]:
        p = os.path.join(ddir, fn)
        if not os.path.exists(p):
            continue
        d = parse_log(p)
        Tm = d["T"][d["T"][:, 0] > 0]
        L0 = d["L"][d["L"][:, 0] == 0][0]
        lamT0_q05 = (8.0 / 3.0) * (-Tm[0, 7]) / d["n0"]
        chiT_ratio_q05 = Tm[0, 6] / Tm[0, 7]
        lamT1_q05 = lamT0_q05 * (chiT_ratio_q05 - n1_n0_exact)
        lamT_res_q05 = lamT0_q05 * (1.0 + chiT_ratio_q05) / (1.0 + n1_n0_exact)
        c_rec = dict(
            inv_a=d["inv_a"], inv_kFa=d["inv_a"] / d["kF"], D=d["D"], n0=d["n0"],
            f1=d["f1"], dD1=d["dD1"], P0=float(d["T"][0, 1]),
            chi1_0=float(L0[3]), chi1_0_exact=chi1_0_exact,
            chi1_0_rel_err=float(abs(L0[3] - chi1_0_exact) / abs(chi1_0_exact)),
            lamT0_q05=float(lamT0_q05), lamT1_q05=float(lamT1_q05),
            lamT_res_q05=float(lamT_res_q05), n1_over_n0_exact=n1_n0_exact,
            chiT_ratio_q05=float(chiT_ratio_q05),
        )
        out["controls"][lbl] = c_rec
        print(f"  {lbl} (1/kFa={c_rec['inv_kFa']:+.4f}): P(0)={c_rec['P0']:+.2e}  "
              f"chi1(0)={c_rec['chi1_0']:+.6f} (exact {chi1_0_exact:+.6f}, err {c_rec['chi1_0_rel_err']*100:.2f}%)  "
              f"lamT0={lamT0_q05:.5f}, lamT1={lamT1_q05:+.5f}, lamT_res={lamT_res_q05:.5f}")

    out_path = os.path.join(ddir, "results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
