#!/usr/bin/env python3
"""Summarize exact DMFE runs, convergence tables, sum rules, and fits for PC-005690."""
import glob
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import brentq, curve_fit


def f(q, p, s, lam):
    return lam * q**p + (1.0 - lam) * q**s


def fp(q, p, s, lam):
    return lam * p * q**(p - 1) + (1.0 - lam) * s * q**(s - 1)


def fpp(q, p, s, lam):
    a = lam * p * (p - 1) * q**(p - 2) if p >= 2 else 0.0
    b = (1.0 - lam) * s * (s - 1) * q**(s - 2) if s >= 2 else 0.0
    return a + b


def load_dat(path):
    if not os.path.exists(path):
        return None
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [float(x) for x in line.split()]
            if len(vals) >= 7:
                rows.append(vals[:7])
    return np.array(rows) if rows else None


def load_prof(path):
    if not os.path.exists(path):
        return None, None
    with open(path) as fh:
        hdr = fh.readline().strip()
    t = float(hdr.split("t=")[1].rstrip("]"))
    return t, np.loadtxt(path)


def fit_plateau_or_power(arr, tmin=1e3):
    """Fit y(t) = y_inf + A * t^{-B} for t >= tmin; also pure power law A * t^{-B}."""
    m = arr[:, 0] >= tmin
    if m.sum() < 5:
        return None
    t = arr[m, 0]
    y = arr[m, 1]
    res = {"t_min": float(t[0]), "t_max": float(t[-1]), "y_last": float(y[-1])}
    # Pure power law on log-log
    if np.all(y > 0):
        sl, ic = np.polyfit(np.log(t), np.log(y), 1)
        pred = np.exp(ic) * t**sl
        res["pl_exp"] = float(-sl)
        res["pl_rmse"] = float(np.sqrt(np.mean((y - pred) ** 2)))
    try:
        popt, _ = curve_fit(
            lambda x, yinf, A, B: yinf + A * x**(-B),
            t,
            y,
            p0=[y[-1], y[0] - y[-1], 0.3],
            bounds=([-5.0, -10.0, 0.02], [2.0, 10.0, 3.0]),
            maxfev=10000,
        )
        pred = popt[0] + popt[1] * t**(-popt[2])
        res["plat_yinf"] = float(popt[0])
        res["plat_A"] = float(popt[1])
        res["plat_B"] = float(popt[2])
        res["plat_rmse"] = float(np.sqrt(np.mean((y - pred) ** 2)))
    except Exception:
        pass
    return res


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-005690/data"
    runs_dir = os.path.join(data_dir, "runs")
    prof_dir = os.path.join(data_dir, "profiles")
    out = {"runs": {}, "profiles": {}, "fits": {}}

    # Summarize every .dat file in runs/
    print("=== RUN ENDPOINTS ===")
    print(f"{'tag':22s} {'t_end':>9s} {'C0':>10s} {'R0':>11s} {'mu':>10s} {'E':>11s} {'F0':>10s} {'dV':>10s}")
    for fn in sorted(glob.glob(os.path.join(runs_dir, "*.dat"))):
        tag = os.path.splitext(os.path.basename(fn))[0]
        arr = load_dat(fn)
        if arr is None:
            continue
        last = arr[-1]
        rec = {
            "t": float(last[0]),
            "C0": float(last[1]),
            "R0": float(last[2]),
            "mu": float(last[3]),
            "E": float(last[4]),
            "F0": float(last[5]),
            "dV": float(last[6]),
            "n_rows": int(len(arr)),
        }
        out["runs"][tag] = rec
        print(
            f"{tag:22s} {rec['t']:9.2e} {rec['C0']:10.6f} {rec['R0']:11.4e} "
            f"{rec['mu']:10.6f} {rec['E']:11.6f} {rec['F0']:10.6f} {rec['dV']:10.2e}"
        )

        # Fit C0, R0, E for long runs (t >= 1e4)
        if rec["t"] >= 9e3 and len(arr) >= 10:
            tmin = 1e3 if rec["t"] >= 9e4 else 2e2
            fc = fit_plateau_or_power(arr[:, [0, 1]], tmin=tmin)
            fr = fit_plateau_or_power(arr[:, [0, 2]], tmin=tmin)
            fe = fit_plateau_or_power(arr[:, [0, 4]], tmin=tmin)
            out["fits"][tag] = {"C0": fc, "R0": fr, "E": fe}

    # Print benchmark power-law exponents
    print("\n=== BENCHMARK EXPONENTS (t >= 200) ===")
    for tag in ["bench_p2_inf", "bench_p2_Tc", "bench_p3_inf", "bench_p25_inf", "bench_p34_inf"]:
        arr = load_dat(os.path.join(runs_dir, f"{tag}.dat"))
        if arr is None:
            continue
        m = arr[:, 0] >= 200
        if m.sum() >= 4:
            slC = -np.polyfit(np.log(arr[m, 0]), np.log(arr[m, 1]), 1)[0]
            slR = -np.polyfit(np.log(arr[m, 0]), np.log(arr[m, 2]), 1)[0]
            print(f"  {tag:16s}: C0 ~ t^-{slC:.4f}, R0 ~ t^-{slR:.4f}, max|dV|={np.max(np.abs(arr[:,6])):.2e}")

    # Print plateau vs power-law fits for key finite-T runs
    print("\n=== PLATEAU VS POWER-LAW FITS ===")
    for tag in sorted(out["fits"].keys()):
        if tag.startswith("bench_") or "_N" in tag:
            continue
        fc = out["fits"][tag]["C0"]
        fr = out["fits"][tag]["R0"]
        fe = out["fits"][tag]["E"]
        if not (fc and fr and fe):
            continue
        c_inf = fc.get("plat_yinf", float("nan"))
        c_B = fc.get("plat_B", float("nan"))
        c_rm = fc.get("plat_rmse", float("nan"))
        c_pr = fc.get("pl_rmse", float("nan"))
        c_pe = fc.get("pl_exp", float("nan"))
        r_inf = fr.get("plat_yinf", float("nan"))
        e_inf = fe.get("plat_yinf", float("nan"))
        print(
            f"  {tag:18s}: C0_pl_exp={c_pe:.3f} (rmse={c_pr:.2e}) | "
            f"C0_inf={c_inf:.4f} B={c_B:.3f} (rmse={c_rm:.2e}) | "
            f"R0_inf={r_inf:.3e} | E_inf={e_inf:.6f}"
        )

    # Profile diagnostics: M1 marginality equation X_mg*C1*fp(C1) = beta*q0*fp(q0), M2 dE, Delta_mem
    print("\n=== PROFILE DIAGNOSTICS (M1, M2, Delta_mem) ===")
    prof_specs = [
        ("p23_106_1e6_profile.txt", 2, 3, 0.5, 1.06, -1.550000),
        ("p23_T1.06_profile.txt", 2, 3, 0.5, 1.06, -1.550000),
        ("p23_T1.10_profile.txt", 2, 3, 0.5, 1.10, -1.550000),
        ("p23_T1.15_profile.txt", 2, 3, 0.5, 1.15, -1.550000),
        ("p23_T1.20_profile.txt", 2, 3, 0.5, 1.20, -1.550000),
        ("p25_096_256_profile.txt", 2, 5, 0.5, 0.96, -1.701385),
        ("hi25_T0.96_profile.txt", 2, 5, 0.5, 0.96, -1.701385),
        ("hi25_T0.98_profile.txt", 2, 5, 0.5, 0.98, -1.701385),
        ("hi25_T1.00_profile.txt", 2, 5, 0.5, 1.00, -1.701385),
        ("sc25_T0.85_profile.txt", 2, 5, 0.5, 0.85, -1.701385),
        ("sc25_T0.90_profile.txt", 2, 5, 0.5, 0.90, -1.701385),
        ("p25l02_T0.88_profile.txt", 2, 5, 0.2, 0.88, -1.759955),
        ("sc34_T0.805971_profile.txt", 3, 4, 0.5, 0.805971, -1.690476),
        ("sc34_T0.82_profile.txt", 3, 4, 0.5, 0.82, -1.690476),
        ("sc34_T0.835521_profile.txt", 3, 4, 0.5, 0.835521, -1.690476),
        ("sc34_T0.845_profile.txt", 3, 4, 0.5, 0.845, -1.690476),
        ("p34l75_T0.86_profile.txt", 3, 4, 0.75, 0.86, -1.664234),
        ("p34l75_T0.8834_profile.txt", 3, 4, 0.75, 0.8834, -1.664234),
    ]
    print(f"{'profile':26s} {'t':>7s} {'q0':>7s} {'R0':>9s} {'Dmem':>8s} {'Dmem/q0':>7s} {'C1_M1':>7s} {'CmidX':>7s} {'chiM1':>7s} {'chi':>7s} {'dE_M2':>9s} {'maxX':>6s}")
    for fn, p, s, l, T, EW in prof_specs:
        t, a = load_prof(os.path.join(prof_dir, fn))
        if a is None:
            continue
        th, tp, C, R, F, X = a.T
        q0 = float(C[0])
        r0 = float(R[0])
        chi = float(-F[0])
        beta = 1.0 / T
        Dmem = (q0 - r0) - beta * chi * fp(q0, p, s, l)
        fp1 = fp(1.0, p, s, l)
        fpp1 = fpp(1.0, p, s, l)
        Xmg = math.sqrt(fpp1) / fp1 - 1.0 / math.sqrt(fpp1)
        qcl = math.sqrt(1.0 - fp1 / fpp1)
        c1 = float(brentq(lambda c: Xmg * c * fp(c, p, s, l) - beta * q0 * fp(q0, p, s, l), q0, 1.5))
        chiM1 = 1.0 / math.sqrt(fpp1) + Xmg * (1.0 - c1)
        dE_M2 = beta * f(q0, p, s, l) - Xmg * f(c1, p, s, l)
        m = (tp < 0.05 * t) & (X > -1.0) & (X < 10.0)
        idx = int(np.searchsorted(X[m], 0.5 * Xmg)) if m.any() else 0
        Cmid = float(C[m][min(idx, int(m.sum()) - 1)]) if m.any() else float("nan")
        maxX = float(np.max(X[m])) if m.any() else float("nan")
        rec = {
            "t": t, "N": int(len(a)), "q0": q0, "R0": r0, "chi": chi,
            "Dmem": float(Dmem), "Dmem_over_q0": float(Dmem / q0),
            "C1_M1": c1, "Cmid_X": Cmid, "chi_M1": float(chiM1),
            "dE_M2": float(dE_M2), "X_mg": float(Xmg), "q_cl": float(qcl),
            "maxX": maxX,
        }
        out["profiles"][fn] = rec
        print(
            f"{fn:26s} {t:7.1e} {q0:7.4f} {r0:9.2e} {Dmem:8.5f} {Dmem/q0:7.4f} "
            f"{c1:7.4f} {Cmid:7.4f} {chiM1:7.4f} {chi:7.4f} {dE_M2:9.6f} {maxX:6.3f}"
        )

    summary_path = os.path.join(data_dir, "summary.json")
    with open(summary_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nWrote {summary_path}")


if __name__ == "__main__":
    main()
