#!/usr/bin/env python3
"""Analysis and summary script for PC-013976 (1D stationary ARW avalanche extent).

Run python3 analyze_arw.py [data_dir] [out_json].
Defaults are relative to this script. The input is the archived histogram
and per-chain summaries. Model fits are implemented in extent_fits.py.
"""
import json
import math
import os
import sys
from pathlib import Path
from extent_fits import FRACTIONS, W_GRID, fit_models

HERE = Path(__file__).resolve().parent
import numpy as np
from scipy.optimize import curve_fit


def load_ccdf(lines, prefix, maxk):
    arr = np.zeros(maxk + 1, dtype=np.int64)
    for l in lines:
        if l.startswith(prefix + " "):
            ps = l.split()
            k = int(ps[1])
            if 0 <= k <= maxk:
                arr[k] = int(ps[2])
    tot = arr.sum()
    if tot == 0:
        return np.zeros(maxk + 1)
    return np.cumsum(arr[::-1])[::-1] / tot


def parse_dat(path):
    lines = Path(path).read_text().splitlines()
    hdr0 = dict(x.split("=") for x in lines[0].split()[1:])
    hdr1 = dict(x.split("=") for x in lines[1].split()[1:])
    hdr2 = dict(x.split("=") for x in lines[2].split()[1:])
    n = int(hdr0["n"])
    M = int(hdr0["M"])
    T = int(hdr0["T"])
    fl = {}
    for tok in [l for l in lines if l.startswith("# fracs")][0].split()[2:]:
        ps = tok.split(":")
        if ps[0] == "mmin":
            fl["mmin"] = {"m": int(ps[1]), "p": float(ps[2]), "se": float(ps[3])}
        elif ps[0] == "max":
            fl["max"] = {
                "m": int(ps[1]), "p": float(ps[2]), "se": float(ps[3]),
                "ex": float(ps[4]), "jmp": float(ps[5]),
            }
        else:
            fl[ps[0]] = {
                "m": int(ps[1]), "p": float(ps[2]), "se": float(ps[3]),
                "t0": float(ps[4]), "ex": float(ps[5]), "jmp": float(ps[6]),
            }
    fixsub = {}
    fs_lines = [l for l in lines if l.startswith("# fixsub")]
    if fs_lines:
        for tok in fs_lines[0].split()[2:]:
            d = dict(kv.split("=") for kv in tok.split(":"))
            fixsub[int(d["L"])] = {"rho": float(d["rho"]), "var": float(d["var"]), "se": float(d["se"])}
    prof = [float(x) for x in [l for l in lines if l.startswith("# prof")][0].split()[2:]]
    ed_lines = [l for l in lines if l.startswith("# edge")]
    edge = [float(x) for x in ed_lines[0].split()[2:]] if ed_lines else []
    pcp = np.array([list(map(float, tok.split(",")))
                    for tok in [l for l in lines if l.startswith("# per_chain_p")][0].split()[2:]])
    acs = [list(map(float, l.split()[1:])) for l in lines if l.startswith("AC ")]
    acs = np.array(acs) if acs else None
    tau_occ = None
    if acs is not None and len(acs) > 1:
        tau_occ = 0.5
        for k in range(1, len(acs)):
            if acs[k, 4] <= 0:
                break
            tau_occ += float(acs[k, 4])
    x0 = int(hdr0["x0"])
    m_max = max(x0 - 1, n - x0)
    r_cnt = np.zeros(m_max + 1, dtype=np.int64)
    for l in lines:
        if l.startswith("R "):
            ps = l.split()
            r_cnt[int(ps[1])] = int(ps[2])
    tot = M * T
    r_ccdf = np.cumsum(r_cnt[::-1])[::-1] / tot
    dl_ccdf = load_ccdf(lines, "DL", x0 - 1)
    dr_ccdf = load_ccdf(lines, "DR", n - x0)
    a_ccdf = load_ccdf(lines, "A", n)
    return {
        "n": n, "x0": x0, "lambda": float(hdr0["lambda"]), "lam_mode": int(hdr0.get("lam_mode", -1)),
        "M": M, "T": T, "elapsed": float(hdr0["elapsed"]),
        "seed": int(hdr0["seed"]),
        "rho": float(hdr1["rho"]), "se_rho": float(hdr1["se_rho"]),
        "var_occ": float(hdr1["var_occ"]), "se_var": float(hdr1["se_var"]),
        "av_jmp": float(hdr1["av_jmp"]), "se_jmp": float(hdr1["se_jmp"]),
        "exact_jmp": float(hdr1["exact_jmp"]),
        "av_ex": float(hdr1["av_ex"]), "se_ex": float(hdr1["se_ex"]),
        "p_ex_pos": float(hdr1["p_ex_pos"]), "e_ex_pos": float(hdr1["e_ex_pos"]),
        "mean_R": float(hdr1["mean_R"]), "mean_A": float(hdr1["mean_A"]),
        "mean_dL": float(hdr1.get("mean_dL", 0.0)), "mean_dR": float(hdr1.get("mean_dR", 0.0)),
        "init_jmp_per_M": float(hdr2["init_jmp_per_M"]),
        "ex_l": float(hdr2["ex_l"]), "ex_r": float(hdr2["ex_r"]),
        "t0_pmax": float(hdr2["t0_pmax"]),
        "fracs": fl, "fixsub": fixsub, "prof": prof, "edge": edge,
        "pcp": pcp, "acs": acs, "tau_occ": tau_occ,
        "r_cnt": r_cnt, "r_ccdf": r_ccdf,
        "dl_ccdf": dl_ccdf, "dr_ccdf": dr_ccdf, "a_ccdf": a_ccdf,
        "p_r0": float(r_cnt[0]) / tot,
        "p_An": float(a_ccdf[n]),
        "p_dRm": (float(0.5 * (dl_ccdf[m_max] + dr_ccdf[m_max])) if (n % 2 == 1 and len(dl_ccdf) > m_max and len(dr_ccdf) > m_max)
                  else float(dr_ccdf[m_max]) if len(dr_ccdf) > m_max else 0.0),
    }


def wls_loglog(ns, ys, ses):
    x = np.log(np.asarray(ns, float))
    y = np.log(np.asarray(ys, float))
    w = (np.asarray(ys, float) / np.asarray(ses, float)) ** 2
    X = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    b = cov @ (X.T @ (w * y))
    chi2 = float(np.sum(w * (y - X @ b) ** 2))
    return float(b[0]), float(math.sqrt(cov[0, 0])), float(b[1]), chi2, len(x) - 2


def ols_loglog(ns, ys):
    x = np.log(np.asarray(ns, float))
    y = np.log(np.asarray(ys, float))
    m, c = np.polyfit(x, y, 1)
    return float(m), float(c)


def verify_extent_data(row):
    """Check thresholds, pooled counts, and the reported SE of the chain mean."""
    n, M, T = row["n"], row["M"], row["T"]
    assert row["x0"] == (n + 1) // 2 and row["r_cnt"].sum() == M * T
    keys = [a for a in row["fracs"] if a != "mmin"]
    assert row["pcp"].shape == (M, len(keys))
    for j, a in enumerate(keys):
        obs = row["fracs"][a]
        m = n // 2 if a == "max" else int(a.replace(".", "")) * n // 100
        assert obs["m"] == m
        pooled = row["r_ccdf"][m]
        series = row["pcp"][:, j]
        # Recover integer hit totals to eliminate rounding of per-chain fractions.
        hits = np.rint(series * T)
        assert np.max(np.abs(hits / T - series)) < 1.e-9
        assert hits.sum() == row["r_cnt"][m:].sum()
        se = hits.std(ddof=1) / (T * np.sqrt(M))
        assert abs(obs["p"] - pooled) < 5.1e-11 and abs(obs["se"] - se) < 5.1e-11
    assert row["fracs"]["mmin"]["m"] == (n-1)//2


def series_sensitivity(rows):
    """Vary the size window without pooling different lambda or a values."""
    n = np.array([r["n"] for r in rows])
    p = np.array([r["fracs"]["0.25"]["p"] for r in rows])
    s = np.array([r["fracs"]["0.25"]["se"] for r in rows])
    results = {}
    for name, sl in [("ge201", slice(1,None)), ("ge401", slice(2,None)),
                     ("omit_largest", slice(None,-1))]:
        fits = fit_models(n[sl], p[sl], s[sl])
        results[name] = dict(ns=n[sl].tolist(), **fits)
    return results


def analyze_series(tag, ns, data_dir):
    rows = [parse_dat(os.path.join(data_dir, f"prod_{tag}_n{n}.dat")) for n in ns]
    for row in rows:
        verify_extent_data(row)
    ns_a = np.array(ns, float)
    print(f"\n==================== {tag} (n={ns}) ====================")
    # 1. Exactness checks
    print("Conservation diagnostics (R=0 predictor uses the two central bins):")
    for r in rows:
        z_j = (r["av_jmp"] - r["exact_jmp"]) / r["se_jmp"] if r["se_jmp"] > 0 else 0.0
        z_e = (r["av_ex"] - 1.0) / r["se_ex"] if r["se_ex"] > 0 else 0.0
        rho_mid = 0.5 * (r["prof"][9] + r["prof"][10])
        pr0_pred = (r["lambda"] / (1.0 + r["lambda"])) * (1.0 - rho_mid)
        prod_max = r["fracs"]["max"]["p"] * r["fracs"]["max"]["ex"]
        print(f"  n={r['n']:5d} M={r['M']:2d} T={r['T']:4d} | jmp_z={z_j:+.2f} ex={r['av_ex']:.5f}(z={z_e:+.2f}) "
              f"exL/R={r['ex_l']:.4f}/{r['ex_r']:.4f} dL/dR={r['mean_dL']:.1f}/{r['mean_dR']:.1f} "
              f"P(R=0)={r['p_r0']:.4f}(pred={pr0_pred:.4f}) Pmax*Eex={prod_max:.5f} tau_o={r['tau_occ']:.2f}")

    # 2. P(R_n >= floor(a*n)) table & fits
    frac_keys = ["0.05", "0.10", "0.15", "0.20", "0.25", "0.30", "0.35", "0.40", "0.45", "0.48", "max"]
    print("\nP(R_n >= floor(a*n)) pairwise exponents:")
    fits, pairwise = {}, {}
    for a in frac_keys:
        ps = [r["fracs"][a]["p"] for r in rows]
        ses = [r["fracs"][a]["se"] for r in rows]
        pair = []
        pairwise[a] = []
        for i in range(len(ns) - 1):
            s = -math.log(ps[i + 1] / ps[i]) / math.log(ns[i + 1] / ns[i])
            se = math.sqrt((ses[i] / ps[i]) ** 2 + (ses[i + 1] / ps[i + 1]) ** 2) / math.log(ns[i + 1] / ns[i])
            pairwise[a].append(dict(n1=ns[i], n2=ns[i+1], slope=s, se=se))
            pair.append(f"{s:.3f}({se:.3f})")
        print(f"  a={a:>4}: P_maxN={ps[-1]:.5f}({ses[-1]:.5f}) | " + " ".join(pair))
        if a in (*FRACTIONS, "max"):
            fits[a] = fit_models(ns, ps, ses, detailed=(a == "0.25"))

    print("\nP-scale varied-w fits, shifted logs and matched reciprocal fits:")
    for a, f in fits.items():
        pf, pl, shift = f["pade_free"], f["log_corrected"], f["polylog"]
        lo, hi = f["mult_beta_range"]
        print(f"  a={a:>4}: beta(w)={lo:.4f}..{hi:.4f} "
              f"| shifted chi2={shift['chi2']:.3f} ({shift['status']}) "
              f"| 1/P power beta={pf['beta']:.4f} (chi2={pf['chi2']:.3f}/{pf['dof']}) "
              f"log k={pl['k']:.4f} (chi2={pl['chi2']:.3f}/{pl['dof']})")
        if a == "0.25":
            for w, fit in f["mult_free_beta"].items():
                print(f"    w={w} beta={fit['beta']:.5f} se={fit['se']:.5f} "
                      f"C={fit['C']:.5f} b={fit['b']:.5f} chi2={fit['chi2']:.4f}/{fit['dof']}")

    # 3. Whole-box variance and P times the standard deviation
    vars_ = np.array([r["var_occ"] for r in rows])
    vses = np.array([r["se_var"] for r in rows])
    sds = np.sqrt(vars_)
    b_v, be_v, _, chi_v, dof_v = wls_loglog(ns_a, vars_, vses)
    mask8 = ns_a >= 801
    b_v8, be_v8, _, chi_v8, dof_v8 = (wls_loglog(ns_a[mask8], vars_[mask8], vses[mask8])
                                      if mask8.sum() >= 3 else (float("nan"), float("nan"), 0.0, 0.0, 0))
    print(f"\nVariance exponent alpha = dlog(std)/dlog(n): all={b_v/2:.4f}({be_v/2:.4f}) [c2={chi_v:.2f}/{dof_v}]"
          f" | n>=801: {b_v8/2:.4f}({be_v8/2:.4f}) [c2={chi_v8:.2f}/{dof_v8}]")
    print("P(R>=an) * std(|sigma|) (rigorous lower bound at max/boundary ~ 1/(4+1/sd)):")
    for r, sd in zip(rows, sds):
        vals = " ".join(f"{a}:{r['fracs'][a]['p']*sd:.4f}" for a in ("0.10", "0.20", "0.25", "0.35", "0.45", "max"))
        print(f"  n={r['n']:5d} sd={sd:.3f}: {vals}  | 1/(4+1/sd)={1/(4+1/sd):.4f}")

    # 4. rho(n) finite-size scaling
    rhos = np.array([r["rho"] for r in rows])
    rses = np.array([r["se_rho"] for r in rows])
    p_75, c_75 = curve_fit(lambda x, rc, A, B: rc - A * x ** -0.75 - B * x ** -1.0,
                           ns_a, rhos, sigma=rses, absolute_sigma=True)
    chi_75 = float(np.sum(((rhos - (p_75[0] - p_75[1] * ns_a ** -0.75 - p_75[2] * ns_a ** -1.0)) / rses) ** 2))
    p_p1, c_p1 = curve_fit(lambda x, rc, A, w: rc - A * x ** -w,
                           ns_a, rhos, p0=[rhos[-1] + 0.003, 1.0, 0.65],
                           sigma=rses, absolute_sigma=True, maxfev=50000)
    chi_p1 = float(np.sum(((rhos - (p_p1[0] - p_p1[1] * ns_a ** -p_p1[2])) / rses) ** 2))
    rho_fits = {
        "fixed_0.75_plus_1": {"rc": float(p_75[0]), "se_rc": float(math.sqrt(c_75[0, 0])),
                              "A": float(p_75[1]), "B": float(p_75[2]), "chi2": chi_75, "dof": len(ns) - 3},
        "pure_free_w": {"rc": float(p_p1[0]), "se_rc": float(math.sqrt(c_p1[0, 0])),
                        "w": float(p_p1[2]), "se_w": float(math.sqrt(c_p1[2, 2])),
                        "chi2": chi_p1, "dof": len(ns) - 3},
    }
    print(f"\nDensity rho(n) fits:")
    print(f"  0.75 + 1/n : rc={p_75[0]:.6f}({math.sqrt(c_75[0,0]):.6f}) A={p_75[1]:.3f} B={p_75[2]:.3f} chi2={chi_75:.2f}/{len(ns)-3}")
    if len(ns) >= 5:
        p_fw, c_fw = curve_fit(lambda x, rc, A, B, w: rc - A * x ** -w - B * x ** -1.0,
                               ns_a, rhos, p0=[rhos[-1] + 0.003, 3.0, -3.0, 0.75],
                               sigma=rses, absolute_sigma=True, maxfev=50000)
        chi_fw = float(np.sum(((rhos - (p_fw[0] - p_fw[1] * ns_a ** -p_fw[3] - p_fw[2] * ns_a ** -1.0)) / rses) ** 2))
        rho_fits["free_w_plus_1"] = {
            "rc": float(p_fw[0]), "se_rc": float(math.sqrt(c_fw[0, 0])),
            "w": float(p_fw[3]), "se_w": float(math.sqrt(c_fw[3, 3])),
            "A": float(p_fw[1]), "B": float(p_fw[2]), "chi2": chi_fw, "dof": len(ns) - 4,
        }
        print(f"  free w+1/n : rc={p_fw[0]:.6f}({math.sqrt(c_fw[0,0]):.6f}) w={p_fw[3]:.4f}({math.sqrt(c_fw[3,3]):.4f}) chi2={chi_fw:.2f}/{len(ns)-4}")
    print(f"  pure free w: rc={p_p1[0]:.6f}({math.sqrt(c_p1[0,0]):.6f}) w={p_p1[2]:.4f}({math.sqrt(c_p1[2,2]):.4f}) chi2={chi_p1:.2f}/{len(ns)-3}")

    # 5. Cross-observable exponents: E[ex|max], E[jmp|max]/n^2, E[R]/n, P(A=n), P(dR=max), tau_occ
    ex_m = [r["fracs"]["max"]["ex"] for r in rows]
    jm_m = [r["fracs"]["max"]["jmp"] / (r["n"] ** 2) for r in rows]
    jm_25 = [r["fracs"]["0.25"]["jmp"] / (r["n"] ** 2) for r in rows]
    er_n = [r["mean_R"] / r["n"] for r in rows]
    p_An = [r["p_An"] for r in rows]
    p_dRm = [r["p_dRm"] for r in rows]
    taus = [r["tau_occ"] for r in rows]
    cross = {
        "beta_ex_max_all": ols_loglog(ns, ex_m)[0],
        "beta_ex_max_ge801": ols_loglog(ns[3:], ex_m[3:])[0] if len(ns) >= 6 else None,
        "Ds_minus_2_max_all": ols_loglog(ns, jm_m)[0],
        "Ds_minus_2_max_ge801": ols_loglog(ns[3:], jm_m[3:])[0] if len(ns) >= 6 else None,
        "Ds_minus_2_025_ge801": ols_loglog(ns[3:], jm_25[3:])[0] if len(ns) >= 6 else None,
        "beta_meanR_all": -ols_loglog(ns, er_n)[0],
        "beta_meanR_ge801": -ols_loglog(ns[3:], er_n[3:])[0] if len(ns) >= 6 else None,
        "beta_P_An_all": -ols_loglog(ns, p_An)[0],
        "beta_P_dRm_all": -ols_loglog(ns, p_dRm)[0],
        "gamma_tau_occ_all": ols_loglog(ns, taus)[0],
    }
    print(f"\nCross-observable exponents (all | n>=801):")
    for k, v in cross.items():
        if v is not None:
            print(f"  {k:24s}: {v:.4f}")

    # 6. Descriptive shape of the normalized tail at the largest n
    rmax = rows[-1]
    nL = rmax["n"]
    mm = len(rmax["r_ccdf"]) - 1
    pmax = float(rmax["r_ccdf"][mm])
    ms = np.arange(max(10, int(0.025 * nL)), mm + 1, max(10, mm // 80))
    us = 2.0 * ms / nL
    gs = np.array([rmax["r_ccdf"][int(m)] / pmax for m in ms])
    pg, _ = curve_fit(lambda u, b, c, th: (u ** -b) * (1.0 + c * np.maximum(0.0, 1.0 - u) ** th),
                      us, gs, p0=[0.25, 0.85, 0.5], bounds=([0, 0, 0.05], [1, 10, 2]))
    pred = (us ** -pg[0]) * (1.0 + pg[1] * np.maximum(0.0, 1.0 - us) ** pg[2])
    rms_g = float(np.sqrt(np.mean((pred / gs - 1.0) ** 2)))
    gfit = {"n": nL, "shape_exponent": float(pg[0]), "c": float(pg[1]), "theta": float(pg[2]), "rms_rel": rms_g}
    print(f"\nNormalized tail at n={nL}: shape exponent={pg[0]:.4f} c={pg[1]:.4f} theta={pg[2]:.4f} rms_rel={rms_g:.4f}")

    # Descriptive comparison only. I_L contains one site in addition to J_m.
    th_checks = []
    for L, fs in sorted(rmax["fixsub"].items()):
        # centered J_m has length 2m-1 <= L; pick m = L // 2 so |J_m| = L - 1 <= L
        m = L // 2
        if m <= (nL-1)//2:
            p_emp = float(rmax["r_ccdf"][m])
            lb = 1.0 / (4.0 * math.sqrt(fs["var"]) + 3.0)
            th_checks.append({"L": L, "m": m, "p_emp": p_emp, "var_L": fs["var"], "se_var_L": fs["se"], "plug_in_bound": lb, "ratio": p_emp / lb})

    return {
        "tag": tag, "lambda": rows[0]["lambda"], "ns": ns,
        "rows_compact": [
            {
                "n": r["n"], "M": r["M"], "T": r["T"], "seed": r["seed"],
                "z_jmp": (r["av_jmp"] - r["exact_jmp"]) / r["se_jmp"],
                "z_ex": (r["av_ex"] - 1.) / r["se_ex"],
                "ex_l": r["ex_l"], "ex_r": r["ex_r"],
                "jump_share_025": r["fracs"]["0.25"]["p"] * r["fracs"]["0.25"]["jmp"] / r["av_jmp"],
                "rho": r["rho"], "se_rho": r["se_rho"],
                "var_occ": r["var_occ"], "se_var": r["se_var"],
                "av_jmp": r["av_jmp"], "se_jmp": r["se_jmp"], "exact_jmp": r["exact_jmp"],
                "av_ex": r["av_ex"], "se_ex": r["se_ex"], "p_ex_pos": r["p_ex_pos"],
                "mean_R": r["mean_R"], "mean_A": r["mean_A"], "p_An": r["p_An"],
                "p_dRm": r["p_dRm"], "p_r0": r["p_r0"], "tau_occ": r["tau_occ"],
                "P": {a: [r["fracs"][a]["m"], r["fracs"][a]["p"], r["fracs"][a]["se"]] for a in frac_keys},
                "Eex_max": r["fracs"]["max"]["ex"], "Ejmp_max": r["fracs"]["max"]["jmp"],
                "Ejmp_025": r["fracs"]["0.25"]["jmp"],
            }
            for r in rows
        ],
        "fits": fits,
        "sensitivity_025": series_sensitivity(rows),
        "pairwise": pairwise,
        "bulk_at_largest_n": [
            {"m": m, "p": float(rmax["r_ccdf"][m]),
             "m_quarter_times_p": m**0.25 * float(rmax["r_ccdf"][m])}
            for m in sorted({16, 32, 64, 128, 256, 512, 1024, 2048, nL // 4, 3 * nL // 8, mm}) if m <= mm
        ],
        "alpha_var_all": [b_v / 2, be_v / 2, chi_v, dof_v],
        "alpha_var_ge801": [b_v8 / 2, be_v8 / 2, chi_v8, dof_v8],
        "rho_fits": rho_fits,
        "cross_exponents": cross,
        "g_fit": gfit,
        "theorem_checks": th_checks,
    }


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else HERE / "data"
    out_json = sys.argv[2] if len(sys.argv) > 2 else HERE / "data_summary.json"
    summary = {
        "methods": {
            "n_threshold": "floor(a*n) for fixed a. max means the largest site distance.",
            "data": "P and SE from # fracs (checked against R and # per_chain_p).",
            "response": "P uses s, 1/P uses s/P^2, log(P) uses s/P. Natural logarithms.",
            "se": "Conditional local SE of the exponent at fixed model and weights.",
            "dof": "Nominal size count minus fitted parameters. Null at shifted-log limits.",
            "mult_free_beta": "P=C*n^(-beta)*(1+b*n^(-w)), with b signed. Grid points fit separately.",
            "grid_w": W_GRID,
            "pade": "1/P=c1+c2*n^beta",
            "log_corrected": "1/P=c1+c2*(log n)^k",
            "polylog": "C/(log n+c0)^k uncapped. A=P(n_min) on the curve. See extent_fits.py.",
            "sensitivity_025": "a=0.25. Same data, windows varied separately.",
        },
        "series": {}, "even_check": [], "lam2_check": [], "sweep": []
    }

    series_specs = [
        ("lam1o3", [101, 201, 401, 801, 1601, 3201, 6401]),
        ("lam1", [101, 201, 401, 801, 1601, 3201, 6401, 12801]),
        ("lam01", [101, 201, 401, 801, 1601, 3201]),
    ]
    for tag, ns in series_specs:
        summary["series"][tag] = analyze_series(tag, ns, data_dir)

    for label, keys in (("quarter", ["0.25"]), ("six_fractions", FRACTIONS)):
        vals = [f for ser in summary["series"].values() for a in keys
                for f in ser["fits"][a]["mult_free_beta"].values()]
        betas = [v["beta"] for v in vals]
        pade = [ser["fits"][a]["pade_free"]["beta"] for ser in summary["series"].values() for a in keys]
        summary["range_" + label] = dict(mult=[min(betas),max(betas)],
                                         mult_and_pade=[min(betas+pade),max(betas+pade)])

    # Even vs odd check at lambda = 1/3
    even_ns = [100, 200, 400, 800, 1600]
    if all(os.path.exists(os.path.join(data_dir, f"prod_even_lam1o3_n{n}.dat")) for n in even_ns):
        print("\n==================== EVEN vs ODD (lam=1/3) ====================")
        for ne in even_ns:
            re = parse_dat(os.path.join(data_dir, f"prod_even_lam1o3_n{ne}.dat"))
            ro = parse_dat(os.path.join(data_dir, f"prod_lam1o3_n{ne+1}.dat"))
            verify_extent_data(re)
            d25 = re["fracs"]["0.25"]["p"] - ro["fracs"]["0.25"]["p"]
            z25 = d25 / math.sqrt(re["fracs"]["0.25"]["se"] ** 2 + ro["fracs"]["0.25"]["se"] ** 2)
            drho = re["rho"] - ro["rho"]
            print(f"  n={ne:4d} vs {ne+1:4d}: P25={re['fracs']['0.25']['p']:.5f} vs {ro['fracs']['0.25']['p']:.5f} (z={z25:+.2f}) "
                  f"| rho={re['rho']:.5f} vs {ro['rho']:.5f} (diff={drho:+.5f}) | var={re['var_occ']:.2f} vs {ro['var_occ']:.2f}")
            summary["even_check"].append({
                "n_even": ne, "n_odd": ne + 1,
                "p25_even": re["fracs"]["0.25"]["p"], "p25_odd": ro["fracs"]["0.25"]["p"], "z25": z25,
                "rho_even": re["rho"], "rho_odd": ro["rho"],
                "var_even": re["var_occ"], "var_odd": ro["var_occ"],
            })

    # lam=2.0 check
    for n in [1601, 3201]:
        p = os.path.join(data_dir, f"prod_lam2_n{n}.dat")
        if os.path.exists(p):
            r = parse_dat(p)
            verify_extent_data(r)
            sd = math.sqrt(r["var_occ"])
            print(f"\nlam=2.0 n={n}: rho={r['rho']:.6f} var={r['var_occ']:.3f} P25={r['fracs']['0.25']['p']:.5f} "
                  f"Pmax={r['fracs']['max']['p']:.5f} P25*sd={r['fracs']['0.25']['p']*sd:.4f} Pmax*sd={r['fracs']['max']['p']*sd:.4f}")
            summary["lam2_check"].append({
                "n": n, "rho": r["rho"], "se_rho": r["se_rho"], "var_occ": r["var_occ"],
                "p25": r["fracs"]["0.25"]["p"], "se25": r["fracs"]["0.25"]["se"],
                "pmax": r["fracs"]["max"]["p"], "semax": r["fracs"]["max"]["se"],
                "p25_sd": r["fracs"]["0.25"]["p"] * sd, "pmax_sd": r["fracs"]["max"]["p"] * sd,
            })

    # Lambda sweep summary (n=801 across 0.05..4.0)
    sw_lams = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0]
    sw_avail = [lam for lam in sw_lams if os.path.exists(os.path.join(data_dir, f"sw_lam{lam}_n801.dat"))]
    if sw_avail:
        print("\n==================== LAMBDA SWEEP (n=801) ====================")
        for lam in sw_avail:
            r = parse_dat(os.path.join(data_dir, f"sw_lam{lam}_n801.dat"))
            verify_extent_data(r)
            sd = math.sqrt(r["var_occ"])
            print(f"  lam={lam:4.2f}: rho={r['rho']:.5f} 1-rho={1-r['rho']:.5f} sd={sd:.3f} "
                  f"P25={r['fracs']['0.25']['p']:.4f} Pmax={r['fracs']['max']['p']:.4f} "
                  f"Pex*sd={r['p_ex_pos']*sd:.3f} P25*sd={r['fracs']['0.25']['p']*sd:.3f}")
            summary["sweep"].append({
                "lambda": lam, "n": 801, "rho": r["rho"], "var_occ": r["var_occ"],
                "p25": r["fracs"]["0.25"]["p"], "pmax": r["fracs"]["max"]["p"],
                "p_ex_pos": r["p_ex_pos"], "mean_R": r["mean_R"],
                "pex_sd": r["p_ex_pos"] * sd, "p25_sd": r["fracs"]["0.25"]["p"] * sd,
            })

    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nWrote {out_json}")


if __name__ == "__main__":
    main()
