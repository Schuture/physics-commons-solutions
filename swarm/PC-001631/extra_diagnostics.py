#!/usr/bin/env python3
"""Additional diagnostics: KTH/Torroja tau_max, exact C0'(eps) closure, global ut(x) fit,
and Coles delta_99 crossover Re_delta."""
import json
import re
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
DATA = HERE / "data"
OUT = HERE / "outputs"


def parse_tbl(path: Path, is_kth: bool):
    cols, rows = None, []
    key = "y/\\delta_{99}" if is_kth else "y/d99"
    with open(path) as f:
        for line in f:
            if line.startswith("%") and key in line and "y+" in line:
                cols = line.lstrip("%").split()
            elif not line.startswith("%") and line.strip():
                rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return {c: a[:, i] for i, c in enumerate(cols)}


def main():
    out = {"tau_near_wall_check": [], "C0p_closure_check": [], "global_ut_fit": []}
    for r in [2540, 3030, 3630, 4060]:
        d = parse_tbl(DATA / f"kth_vel_{r}_dns.prof", True)
        Y = d["y/\\delta_{99}"]
        tau = d["dU+/dy+"] - d["uv+"]
        i = int(np.argmin(np.abs(Y - 0.02)))
        im = int(np.argmax(tau))
        out["tau_near_wall_check"].append(
            dict(source="KTH", Re_theta=r, tau_max=float(tau[im]), Y_at_max=float(Y[im]), tau_at_Y002=float(tau[i]))
        )
    for r in [4000, 4500, 5000, 5500, 6000, 6500]:
        d = parse_tbl(DATA / f"Re_theta.{r}.prof", False)
        Y = d["y/d99"]
        tau = d["dumdy"] - d["uv"]
        i = int(np.argmin(np.abs(Y - 0.02)))
        im = int(np.argmax(tau))
        out["tau_near_wall_check"].append(
            dict(source="Torroja-hi", Re_theta=r, tau_max=float(tau[im]), Y_at_max=float(Y[im]), tau_at_Y002=float(tau[i]))
        )

    xd = np.loadtxt(DATA / "tbl.xdata", comments="%")
    x, ut, Ui, Ret, Retau, Cf, H = [xd[:, j] for j in range(7)]
    nu = 1.0 / 3500.0
    d99 = Retau * nu / ut
    th = Ret * nu / Ui
    ds = H * th
    Uip = Ui / ut
    Ds = ds * Uip
    eps = 1.0 / Uip
    kap = 0.384
    ReDs = Ds * ut / nu
    C0_Ds = Uip - np.log(ReDs) / kap

    s = json.loads((OUT / "summary.json").read_text())
    cn_map = {r["Re_theta"]: r["cn"] for r in s["all_13_profiles"] if r["source"] == "Torroja-hi"}

    for R0 in [4500, 5000, 5500, 6000]:
        i = int(np.argmin(np.abs(Ret - R0)))
        hw = 1600
        i0, i1 = max(0, i - hw), min(len(x) - 1, i + hw)
        c0p = float(np.polyfit(eps[i0:i1], C0_Ds[i0:i1], 1)[0])
        gp = float(np.polyfit(eps[i0:i1], ((1.0 - 1.0 / H) * Uip)[i0:i1], 1)[0])
        utp = float(np.polyfit(x[i0:i1], ut[i0:i1], 1)[0])
        b_xd = float(-d99[i] * (utp / ut[i]) * Uip[i] ** 2)
        G = float((1.0 - 1.0 / H[i]) * Uip[i])
        cn = cn_map[R0]
        I1 = float(Ds[i] / d99[i])
        ep = float(eps[i])
        A_cn = kap - (G + cn) * ep * (kap - ep)
        A_exact = A_cn + c0p * kap * ep**2
        out["C0p_closure_check"].append(
            dict(
                Re_theta=R0,
                hw=hw,
                C0_Delta_s=float(C0_Ds[i]),
                C0p=c0p,
                Gp=gp,
                A_cn=float(A_cn),
                C0p_term=float(c0p * kap * ep**2),
                beta_inf_xdata=b_xd,
                beta_inf_Acn=float(1.0 / (I1 * A_cn)),
                beta_inf_Acn_C0p=float(1.0 / (I1 * A_exact)),
            )
        )

    m = (Ret >= 4200) & (Ret <= 6400)
    p_ut = np.polyfit(np.log(x[m]), np.log(ut[m]), 2)
    dlnut_dx = (2.0 * p_ut[0] * np.log(x[m]) + p_ut[1]) / x[m]
    b_glob = -d99[m] * dlnut_dx * Uip[m] ** 2
    for R0 in [4500, 5000, 5500, 6000]:
        j = int(np.argmin(np.abs(Ret[m] - R0)))
        out["global_ut_fit"].append(dict(Re_theta=R0, beta_inf_global_logpoly2=float(b_glob[j])))

    Pi = 0.55
    Cw = 2.0 * Pi / kap
    C0_c = 4.17 + Cw
    I1_d = (1.0 + Pi) / kap
    Ui_cross = 100.0 * Cw
    lnRe_td_cross = kap * (Ui_cross - C0_c)
    out["coles_delta99_crossover"] = {
        "kappa": kap,
        "Pi": Pi,
        "Cw": float(Cw),
        "I1_delta": float(I1_d),
        "Uinf_plus_cross": float(Ui_cross),
        "log10_Re_tau_delta_cross": float(lnRe_td_cross / np.log(10.0)),
        "log10_Re_Delta_s_cross": float((lnRe_td_cross + np.log(I1_d)) / np.log(10.0)),
        "log10_Re_delta_cross": float((lnRe_td_cross + np.log(Ui_cross)) / np.log(10.0)),
    }

    (OUT / "extra_diagnostics.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
