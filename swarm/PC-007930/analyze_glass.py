#!/usr/bin/env python3
"""Quantitative analysis of PC-007930 2D swap-equilibrated soft-sphere glass dataset."""
import os, re, glob, json
import numpy as np
from scipy.ndimage import gaussian_filter1d

ROOT = os.environ.get("PC007930_DATA_ROOT", os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "glass_data")
OUT_DIR = os.path.join(ROOT, "analysis_out")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_lines(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as f:
        for line in f:
            tok = line.split()[0] if line.strip() else ""
            if tok not in ("PREP", "AQS", "DYN"):
                continue
            d = {"kind": tok}
            for k, v in re.findall(r"(\w+)=([^\s]+)", line):
                try:
                    d[k] = float(v.rstrip("s"))
                except ValueError:
                    d[k] = v
            d.pop("elapsed", None)
            rows.append(d)
    return rows


def curve_stats(path, gpk_cap=0.17, smooth_sigma=0.0):
    a = np.loadtxt(path)
    g, s = a[:, 0], a[:, 1]
    mG = (g >= 0.005) & (g <= 0.035)
    G = float(np.polyfit(g[mG], s[mG], 1)[0])
    sc = gaussian_filter1d(s, smooth_sigma) if smooth_sigma > 0 else s
    mpk = g <= gpk_cap
    ip = int(np.argmax(sc[mpk]))
    spk, gpk = float(sc[ip]), float(g[ip])
    smin = float(sc[ip:].min())
    dsig = spk - smin
    s10, s90 = spk - 0.1 * dsig, spk - 0.9 * dsig
    i10 = ip + int(np.argmax(sc[ip:] <= s10))
    i90 = ip + int(np.argmax(sc[ip:] <= s90))
    return {"G": G, "spk": spk, "gpk": gpk, "smin": smin, "dsig": dsig,
            "dg1090": float(g[i90] - g[i10]), "g": g, "s": s}


def match_curve(N, T_str, gd_str, sd):
    return os.path.join(DATA_DIR, "curves", f"N{N}_T{T_str}_gd{gd_str}_s{sd}.txt")


def main():
    out = {}
    prep = parse_lines(os.path.join(DATA_DIR, "01_prep.txt"))
    aqs = parse_lines(os.path.join(DATA_DIR, "02_aqs.txt"))
    t0 = parse_lines(os.path.join(DATA_DIR, "03_T0_fss.txt"))
    t3e3 = parse_lines(os.path.join(DATA_DIR, "04_N1024_Tsweep.txt"))
    t3e4 = parse_lines(os.path.join(DATA_DIR, "05_N1024_gd3e-4_Tsweep.txt"))
    t2e2_big = parse_lines(os.path.join(DATA_DIR, "06_N2048_4096_T2e-2.txt"))

    print("=== 1. PREP SUMMARY (fixed Tp=0.045) ===")
    for N in [1024, 2048, 4096, 8192]:
        sub = [r for r in prep if int(r["N"]) == N]
        if not sub:
            continue
        psi_max = max(r["psi6_g"] for r in sub)
        eq_diff = [r["U_eq"] - r["U_is"] for r in sub]
        uis = [r["U_is"] for r in sub]
        print(f"N={N:4d} (n={len(sub)}): U_is={np.mean(uis):.4f} (range {min(uis):.4f}..{max(uis):.4f}), "
              f"U_eq-U_is={np.mean(eq_diff):.4f}+/-{np.std(eq_diff):.4f}, max_psi6_g={psi_max:.4f}")
    out["prep"] = prep

    print("\n=== 2. AQS REFERENCE ===")
    aqs_sum = []
    for N in [1024, 2048]:
        sub = [r for r in aqs if int(r["N"]) == N]
        rec = {
            "N": N, "L": float(np.sqrt(N)), "n": len(sub),
            "spk": float(np.mean([r["spk"] for r in sub])),
            "spk_se": float(np.std([r["spk"] for r in sub], ddof=1) / np.sqrt(len(sub))),
            "dsig": float(np.mean([r["dsig"] for r in sub])),
            "dsig_se": float(np.std([r["dsig"] for r in sub], ddof=1) / np.sqrt(len(sub))),
            "max_step_drop": float(np.mean([r["max_step_drop"] for r in sub])),
            "pr_drp": float(np.mean([r["pr_drp"] for r in sub])),
            "pr_drp_se": float(np.std([r["pr_drp"] for r in sub], ddof=1) / np.sqrt(len(sub))),
            "xi_drp": float(np.mean([r["xi_drp"] for r in sub])),
            "xi_drp_se": float(np.std([r["xi_drp"] for r in sub], ddof=1) / np.sqrt(len(sub))),
        }
        aqs_sum.append(rec)
        print(f"AQS N={N:4d} (n={len(sub)}): spk={rec['spk']:.4f}({rec['spk_se']:.4f}) "
              f"dsig={rec['dsig']:.4f}({rec['dsig_se']:.4f}) max_step={rec['max_step_drop']:.4f} "
              f"pr_drp={rec['pr_drp']:.4f}({rec['pr_drp_se']:.4f}) xi_drp={rec['xi_drp']:.2f}({rec['xi_drp_se']:.2f})")
    out["aqs"] = aqs_sum

    print("\n=== 3. T=0 FINITE-RATE FSS (N=1024..8192) ===")
    fss_rows = []
    for gd_str, gd in [("1e-2", 1e-2), ("3e-3", 3e-3), ("1e-3", 1e-3), ("3e-4", 3e-4)]:
        for N in [1024, 2048, 4096, 8192]:
            sub = [r for r in t0 if int(r["N"]) == N and abs(r["gdot"] - gd) < 1e-9]
            if not sub:
                continue
            cms = [curve_stats(match_curve(N, "0", gd_str, int(r["seed"]))) for r in sub]
            g_end = min(c["g"][-1] for c in cms)
            gg = np.linspace(0.01, g_end, 200)
            mat = np.array([np.interp(gg, c["g"], c["s"]) for c in cms])
            mcur = mat.mean(axis=0)
            cc = float(np.max(-np.diff(mcur) / np.diff(gg)))
            cd = float(N * np.max(mat.var(axis=0))) if len(cms) > 1 else None
            rec = {
                "T": 0.0, "gdot": gd, "N": N, "L": float(np.sqrt(N)), "n": len(sub),
                "G": float(np.mean([c["G"] for c in cms])),
                "spk": float(np.mean([c["spk"] for c in cms])),
                "gpk": float(np.mean([c["gpk"] for c in cms])),
                "dsig": float(np.mean([c["dsig"] for c in cms])),
                "dg1090": float(np.mean([c["dg1090"] for c in cms])),
                "chi_con": cc, "chi_dis": cd,
                "pr_dump": float(np.mean([r["pr_dump"] for r in sub])),
                "pr_dump_se": float(np.std([r["pr_dump"] for r in sub], ddof=1) / np.sqrt(len(sub))) if len(sub) > 1 else None,
                "xi_dump": float(np.mean([r["xi_dump"] for r in sub])),
                "xi_dump_se": float(np.std([r["xi_dump"] for r in sub], ddof=1) / np.sqrt(len(sub))) if len(sub) > 1 else None,
            }
            fss_rows.append(rec)
            cd_s = "n/a" if cd is None else f"{cd:.1f}"
            pr_se = "n/a" if rec['pr_dump_se'] is None else f"{rec['pr_dump_se']:.4f}"
            xi_se = "n/a" if rec['xi_dump_se'] is None else f"{rec['xi_dump_se']:.2f}"
            print(f"gd={gd_str:>4s} N={N:4d} (n={len(sub)}): spk={rec['spk']:.4f} dsig={rec['dsig']:.4f} "
                  f"dg={rec['dg1090']:.4f} cc={cc:5.2f} cd={cd_s:>5} "
                  f"pr_dump={rec['pr_dump']:.4f}({pr_se}) xi_dump={rec['xi_dump']:.2f}({xi_se})")
    out["T0_fss"] = fss_rows

    print("\n=== 4. PAIRED FINITE-T AT gdot=3e-3 (N=1024 n=6, N=2048 n=4, N=4096 n=2) ===")
    t_3e3 = []
    # Ensemble-averaged curves for N=1024
    gg = np.linspace(0.005, 0.235, 230)
    base1024 = np.array([np.interp(gg, *np.loadtxt(match_curve(1024, "0", "3e-3", sd))[:, :2].T) for sd in range(1, 7)])
    for T_str in ["0", "3e-3", "1e-2", "2e-2", "3e-2"]:
        T = float(T_str)
        sds = list(range(1, 7))
        cms = [curve_stats(match_curve(1024, T_str, "3e-3", sd), smooth_sigma=3.0) for sd in sds]
        if T == 0:
            sub = sorted([r for r in t0 if int(r["N"]) == 1024 and abs(r["gdot"] - 3e-3) < 1e-9], key=lambda r: r["seed"])
        else:
            sub = sorted([r for r in t3e3 if abs(r["T"] - T) < 1e-9], key=lambda r: r["seed"])
        mat = np.array([np.interp(gg, *np.loadtxt(match_curve(1024, T_str, "3e-3", sd))[:, :2].T) for sd in sds])
        m = gaussian_filter1d(mat.mean(axis=0), 2.0)
        ip = int(np.argmax(m[gg < 0.16]))
        diffs = base1024[:, ip] - mat[:, ip]
        mG = (gg >= 0.01) & (gg <= 0.04)
        G = float(np.polyfit(gg[mG], m[mG], 1)[0])
        rec = {
            "N": 1024, "T": T, "gdot": 3e-3, "n": 6, "G": G,
            "ens_pk": float(m[ip]), "ens_gpk": float(gg[ip]),
            "ens_dsig": float(m[ip] - m[ip:].min()),
            "pair_diff_pk": float(diffs.mean()), "pair_diff_se": float(diffs.std(ddof=1) / np.sqrt(6)),
            "pr_dump": float(np.mean([r["pr_dump"] for r in sub])),
            "pr_dump_se": float(np.std([r["pr_dump"] for r in sub], ddof=1) / np.sqrt(6)),
            "xi_dump": float(np.mean([r["xi_dump"] for r in sub])),
            "xi_dump_se": float(np.std([r["xi_dump"] for r in sub], ddof=1) / np.sqrt(6)),
        }
        t_3e3.append(rec)
        print(f"N=1024 T={T_str:>4s}: G={G:.3f} ens_pk={rec['ens_pk']:.4f}@{rec['ens_gpk']:.4f} ens_dsig={rec['ens_dsig']:.4f} "
              f"pair_d={rec['pair_diff_pk']:+.4f}({rec['pair_diff_se']:.4f}) pr_dump={rec['pr_dump']:.4f}({rec['pr_dump_se']:.4f}) xi_dump={rec['xi_dump']:.2f}")
    # N=2048 and N=4096 at T=2e-2 vs T=0
    for N, n_sd in [(2048, 4), (4096, 2)]:
        sub0 = [r for r in t0 if int(r["N"]) == N and abs(r["gdot"] - 3e-3) < 1e-9][:n_sd]
        subT = [r for r in t2e2_big if int(r["N"]) == N]
        if subT:
            mat0 = np.array([np.interp(gg, *np.loadtxt(match_curve(N, "0", "3e-3", sd))[:, :2].T) for sd in range(1, n_sd + 1)])
            matT = np.array([np.interp(gg, *np.loadtxt(match_curve(N, "2e-2", "3e-3", sd))[:, :2].T) for sd in range(1, n_sd + 1)])
            m0 = gaussian_filter1d(mat0.mean(axis=0), 2.0)
            mT = gaussian_filter1d(matT.mean(axis=0), 2.0)
            print(f"N={N:4d} (n={n_sd}) T=0 vs 2e-2: ens_pk={m0[gg<0.16].max():.4f} vs {mT[gg<0.16].max():.4f} | "
                  f"pr_dump={np.mean([r['pr_dump'] for r in sub0]):.4f} vs {np.mean([r['pr_dump'] for r in subT]):.4f} | "
                  f"xi_dump={np.mean([r['xi_dump'] for r in sub0]):.2f} vs {np.mean([r['xi_dump'] for r in subT]):.2f}")
            t_3e3.append({
                "N": N, "T": 0.0, "gdot": 3e-3, "n": n_sd, "ens_pk": float(m0[gg<0.16].max()),
                "pr_dump": float(np.mean([r["pr_dump"] for r in sub0])), "xi_dump": float(np.mean([r["xi_dump"] for r in sub0])),
            })
            t_3e3.append({
                "N": N, "T": 2e-2, "gdot": 3e-3, "n": n_sd, "ens_pk": float(mT[gg<0.16].max()),
                "pr_dump": float(np.mean([r["pr_dump"] for r in subT])), "xi_dump": float(np.mean([r["xi_dump"] for r in subT])),
            })
    out["paired_gd3e-3"] = t_3e3

    print("\n=== 5. PAIRED FINITE-T AT SLOW RATE gdot=3e-4 (N=1024, s1..s4) ===")
    t_3e4_out = []
    if t3e4:
        gg4 = np.linspace(0.005, 0.165, 160)
        b4 = np.array([np.interp(gg4, *np.loadtxt(match_curve(1024, "0", "3e-4", sd))[:, :2].T) for sd in range(1, 5)])
        for T_str in ["0", "5e-3", "1.5e-2", "3e-2"]:
            T = float(T_str)
            if T == 0:
                sub = [r for r in t0 if int(r["N"]) == 1024 and abs(r["gdot"] - 3e-4) < 1e-9 and int(r["seed"]) <= 4]
            else:
                sub = [r for r in t3e4 if abs(r["T"] - T) < 1e-9 and abs(r.get("dt", 0.001) - (0.002 if T == 5e-3 else 0.001)) < 1e-6]
            if len(sub) < 4:
                continue
            mat = np.array([np.interp(gg4, *np.loadtxt(match_curve(1024, T_str, "3e-4", sd))[:, :2].T) for sd in range(1, 5)])
            m = gaussian_filter1d(mat.mean(axis=0), 2.0)
            ip = int(np.argmax(m[gg4 < 0.13]))
            mG = (gg4 >= 0.01) & (gg4 <= 0.04)
            G = float(np.polyfit(gg4[mG], m[mG], 1)[0])
            diffs = b4[:, ip] - mat[:, ip]
            cms = [curve_stats(match_curve(1024, T_str, "3e-4", sd), gpk_cap=0.13, smooth_sigma=3.0) for sd in range(1, 5)]
            rec = {
                "N": 1024, "T": T, "gdot": 3e-4, "n": 4, "G": G,
                "ens_pk": float(m[ip]), "ens_gpk": float(gg4[ip]),
                "ens_dsig": float(m[ip] - m[ip:].min()),
                "sm_spk": float(np.mean([c["spk"] for c in cms])),
                "sm_dsig": float(np.mean([c["dsig"] for c in cms])),
                "pair_diff_pk": float(diffs.mean()), "pair_diff_se": float(diffs.std(ddof=1) / np.sqrt(4)),
                "pr_drop": float(np.mean([r["pr_drop"] for r in sub])),
                "pr_dump": float(np.mean([r["pr_dump"] for r in sub])),
                "pr_dump_se": float(np.std([r["pr_dump"] for r in sub], ddof=1) / np.sqrt(4)),
                "xi_dump": float(np.mean([r["xi_dump"] for r in sub])),
            }
            t_3e4_out.append(rec)
            print(f"N=1024 T={T_str:>6s}: G={G:.3f} ens_pk={rec['ens_pk']:.4f}@{rec['ens_gpk']:.4f} ens_dsig={rec['ens_dsig']:.4f} "
                  f"pair_d={rec['pair_diff_pk']:+.4f}({rec['pair_diff_se']:.4f}) pr_drop={rec['pr_drop']:.4f} pr_dump={rec['pr_dump']:.4f}({rec['pr_dump_se']:.4f}) xi_dump={rec['xi_dump']:.2f}")
        # Check dt=0.001 vs 0.0005 on s1 at T=3e-2, gd=3e-4
        c1 = curve_stats(match_curve(1024, "3e-2", "3e-4", 1), gpk_cap=0.13, smooth_sigma=3.0)
        p5 = os.path.join(DATA_DIR, "curves", "N1024_T3e-2_gd3e-4_dt5e-4_s1.txt")
        if os.path.exists(p5):
            c2 = curve_stats(p5, gpk_cap=0.13, smooth_sigma=3.0)
            print(f"dt check s1 T=3e-2 gd=3e-4: dt=0.001 G={c1['G']:.3f} pk={c1['spk']:.4f} vs dt=0.0005 G={c2['G']:.3f} pk={c2['spk']:.4f}")
    out["paired_gd3e-4"] = t_3e4_out

    with open(os.path.join(OUT_DIR, "glass_summary.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {os.path.join(OUT_DIR, 'glass_summary.json')}")


if __name__ == "__main__":
    main()
