#!/usr/bin/env python3
"""Parse all PC-001365 simulation outputs, compute multi-seed summaries,
KWW/Arrhenius/parabolic fits, g(r) discrepancy checks, dual-start convergence,
and exact CPU cost per independent configuration.
"""
import glob
import math
import os
import re
import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def parse_eqcheck(path):
    rows = []
    pat = re.compile(
        r"EQCHECK (\w+) N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=([\d.]+) seed=(\d+) "
        r"\| U=([-\d.]+)\+-([\d.]+) P=([-\d.]+)\+-([\d.]+) Q=([+\-\d.]+)\+-([\d.]+) "
        r"\| accL=([\d.]+) acc121=([\d.]+) accK180=([\d.]+) \| eb_diff=([\deE+.-]+) gerr=([\deE+.-]+)"
    )
    for line in open(path):
        m = pat.search(line)
        if m:
            rows.append({
                "mode": m.group(1), "N": int(m.group(2)), "T": float(m.group(3)),
                "mu": float(m.group(5)), "p": float(m.group(6)),
                "U": float(m.group(8)), "seU": float(m.group(9)),
                "P": float(m.group(10)), "seP": float(m.group(11)),
                "Q": float(m.group(12)), "seQ": float(m.group(13)),
                "accL": float(m.group(14)), "acc121": float(m.group(15)), "accK180": float(m.group(16)),
                "eb_diff": float(m.group(17)), "gerr": float(m.group(18)),
            })
    return rows


def parse_dyn_log(paths):
    rows = []
    p1 = re.compile(
        r"DYN (\w+) N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=\(([\d.]+),([\d.]+)\) seed=(\d+) run=(\d+) ([\d.]+)s \(([\d.]+) ms/step\) "
        r"\| U=\(([-\d.]+),([-\d.]+),([-\d.]+)\) Q=([+\-\d.]+) accL=([\d.]+) acc121=([\d.]+) accK180=([\d.]+) gerr=([\deE+.-]+)"
    )
    p2 = re.compile(
        r"TAU\(u\): Fscm=([-\d.]+) Fss=([-\d.]+) P1u=([-\d.]+) P2u=([-\d.]+) P2b=([-\d.]+) P1n=([-\d.]+) P2n=([-\d.]+) "
        r"\| CPU_s/u=([\d.]+) \| end: MSDcm=([\d.]+) Fscm=([-\d.]+) Fss=([-\d.]+) P1u=([-\d.]+) P2u=([-\d.]+) P1n=([-\d.]+) P2n=([-\d.]+)"
    )
    for path in paths:
        if not os.path.exists(path):
            continue
        cur = None
        for line in open(path):
            m1 = p1.search(line)
            if m1:
                cur = {
                    "mode": m1.group(1), "N": int(m1.group(2)), "T": float(m1.group(3)),
                    "mu": float(m1.group(5)), "p121": float(m1.group(6)), "pk180": float(m1.group(7)),
                    "seed": int(m1.group(8)), "run": int(m1.group(9)), "sec": float(m1.group(10)),
                    "ms_step": float(m1.group(11)),
                    "U0": float(m1.group(12)), "Umid": float(m1.group(13)), "Uend": float(m1.group(14)),
                    "Q": float(m1.group(15)), "accL": float(m1.group(16)),
                    "acc121": float(m1.group(17)), "accK180": float(m1.group(18)),
                    "gerr": float(m1.group(19)),
                }
                continue
            m2 = p2.search(line)
            if m2 and cur is not None:
                cur.update({
                    "tau_Fscm": float(m2.group(1)), "tau_Fss": float(m2.group(2)),
                    "tau_P1u": float(m2.group(3)), "tau_P2u": float(m2.group(4)),
                    "tau_P2b": float(m2.group(5)), "tau_P1n": float(m2.group(6)),
                    "tau_P2n": float(m2.group(7)), "cpu_s_u": float(m2.group(8)),
                    "end_MSDcm": float(m2.group(9)), "end_Fscm": float(m2.group(10)),
                    "end_Fss": float(m2.group(11)), "end_P1u": float(m2.group(12)),
                    "end_P2u": float(m2.group(13)), "end_P1n": float(m2.group(14)),
                    "end_P2n": float(m2.group(15)),
                })
                rows.append(cur)
                cur = None
    return rows


def fit_kww_tau(path, col_idx, name=""):
    """Fit C(t) = exp(-(t/tau)^beta) on tail region (0.05 < C < 0.96) to estimate tau(C=1/e)
    even when simulation only decays partially (e.g. LOCAL at low T). Also returns direct 1/e crossing."""
    arr = np.loadtxt(path)
    t = arr[:, 0]
    y = arr[:, col_idx]
    # Direct 1/e crossing
    e1 = math.exp(-1.0)
    tau_dir = None
    for i in range(1, len(t)):
        if y[i] <= e1 and y[i - 1] > e1:
            tau_dir = t[i - 1] + (t[i] - t[i - 1]) * (y[i - 1] - e1) / (y[i - 1] - y[i])
            break
    # Stretched exp linear fit in log(-log(y)) vs log(t) for 0.15 < y < 0.92 and t > t_max*0.15
    mask = (y > 0.15) & (y < 0.92) & (t > t[-1] * 0.15)
    if np.sum(mask) >= 3:
        x = np.log(t[mask])
        z = np.log(-np.log(y[mask]))
        b, a = np.polyfit(x, z, 1)
        if 0.25 <= b <= 1.2:
            tau_kww = math.exp(-a / b)
            return tau_dir, tau_kww, b
    return tau_dir, None, None


def compare_gr(f1, f2):
    a = np.loadtxt(f1)
    b = np.loadtxt(f2)
    r = a[:, 0]
    res = {}
    for k, name in [(1, "g_cm"), (2, "g_site"), (3, "g1_u"), (4, "g2_u")]:
        diff = a[:, k] - b[:, k]
        res[name] = (float(np.sqrt(np.mean(diff ** 2))), float(np.max(np.abs(diff))))
    return res


def main():
    print("=== 1. EQCHECK ===")
    l1 = os.path.join(D, "lane1.log")
    if os.path.exists(l1):
        for r in parse_eqcheck(l1):
            print(f"  {r['mode']:5s} N={r['N']} T={r['T']:.2f} mu={r['mu']:.1f}: "
                  f"U={r['U']:.4f}±{r['seU']:.4f} P={r['P']:.4f}±{r['seP']:.4f} Q={r['Q']:+.4f}±{r['seQ']:.4f} "
                  f"acc121={r['acc121']:.4f} accK180={r['accK180']:.4f} diff={r['eb_diff']:.1e} gerr={r['gerr']:.1e}")
        for tag, f1, f2 in [
            ("N216 T0.70 mu=0", "eq_local_216_T070.gr", "eq_knsf_216_T070.gr"),
            ("N108 T0.70 mu=1", "eq_local_108_mu1.gr", "eq_knsf_108_mu1.gr"),
        ]:
            p1, p2 = os.path.join(D, f1), os.path.join(D, f2)
            if os.path.exists(p1) and os.path.exists(p2):
                res = compare_gr(p1, p2)
                print(f"  g(r) diff [{tag}]: " + ", ".join(f"{k}: rmse={v[0]:.4f} max={v[1]:.4f}" for k, v in res.items()))

    print("\n=== 2. DUAL-START EQUILIBRATION ===")
    for fn in sorted(glob.glob(os.path.join(D, "dual_*.csv"))):
        txt = open(fn).readlines()[1:]
        iso = [l.strip().split(",") for l in txt if l.startswith("isotropic")]
        pol = [l.strip().split(",") for l in txt if l.startswith("polarized")]
        if iso and pol:
            print(f"  {os.path.basename(fn)}:")
            print(f"    iso: t=0 U={iso[0][2]} P1u={iso[0][4]} P2u={iso[0][5]} P1n={iso[0][6]} P2n={iso[0][7]} "
                  f"-> end U={iso[-1][2]} Q={iso[-1][3]} P1u={iso[-1][4]} P2u={iso[-1][5]} P1n={iso[-1][6]} P2n={iso[-1][7]}")
            print(f"    pol: t=0 U={pol[0][2]} P1u={pol[0][4]} P2u={pol[0][5]} P1n={pol[0][6]} P2n={pol[0][7]} "
                  f"-> end U={pol[-1][2]} Q={pol[-1][3]} P1u={pol[-1][4]} P2u={pol[-1][5]} P1n={pol[-1][6]} P2n={pol[-1][7]}")

    print("\n=== 3. DYNAMICS SUMMARY (multi-seed) ===")
    rows = parse_dyn_log([os.path.join(D, "lane2.log"), os.path.join(D, "lane3.log")])
    # Group pure N=108 by (mode, T)
    groups = {}
    for r in rows:
        if r["N"] == 108 and r["mu"] == 0.0 and (r["mode"] != "knsf" or (abs(r["p121"] - 0.25) < 1e-3 and abs(r["pk180"] - 0.25) < 1e-3)):
            groups.setdefault((r["mode"], r["T"]), []).append(r)

    def mean_pos(rs, key):
        vs = [r[key] for r in rs if r[key] > 0]
        if not vs:
            return float("nan"), 0
        return float(np.mean(vs)), len(vs)

    print("  Pure LW-OTP N=108 rho=0.3212 (1.09 g/mL):")
    for T in sorted({k[1] for k in groups}, reverse=True):
        for mode in ["md", "local", "knsf"]:
            rs = groups.get((mode, T), [])
            if not rs:
                continue
            tfc, _ = mean_pos(rs, "tau_Fscm")
            tfs, _ = mean_pos(rs, "tau_Fss")
            t1u, _ = mean_pos(rs, "tau_P1u")
            t2u, _ = mean_pos(rs, "tau_P2u")
            t2b, _ = mean_pos(rs, "tau_P2b")
            t1n, _ = mean_pos(rs, "tau_P1n")
            t2n, _ = mean_pos(rs, "tau_P2n")
            cpu = float(np.mean([r["cpu_s_u"] for r in rs]))
            a121 = float(np.mean([r["acc121"] for r in rs]))
            ak = float(np.mean([r["accK180"] for r in rs]))
            U = float(np.mean([r["Umid"] for r in rs]))
            Q = float(np.mean([r["Q"] for r in rs]))
            em = float(np.mean([r["end_MSDcm"] for r in rs]))
            efc = float(np.mean([r["end_Fscm"] for r in rs]))
            e1u = float(np.mean([r["end_P1u"] for r in rs]))
            e2u = float(np.mean([r["end_P2u"] for r in rs]))
            e2n = float(np.mean([r["end_P2n"] for r in rs]))
            print(f"    T={T:.2f} {mode:5s} (n={len(rs)}) U={U:.3f} Q={Q:+.3f} acc=({a121:.4f},{ak:.4f}) "
                  f"CPU/u={cpu:.5f}s | tau: Fscm={tfc:.1f} Fss={tfs:.1f} P1u={t1u:.1f} P2u={t2u:.1f} P2b={t2b:.1f} P1n={t1n:.1f} P2n={t2n:.1f} "
                  f"| end: MSD={em:.3f} Fscm={efc:.3f} P1u={e1u:.3f} P2u={e2u:.3f} P2n={e2n:.3f}")

    print("\n=== 4. p_flip ABLATION (T=0.48, N=108) ===")
    for r in rows:
        if r["N"] == 108 and r["seed"] == 311:
            print(f"  p=({r['p121']:.3f},{r['pk180']:.3f}) CPU/u={r['cpu_s_u']:.5f}s acc=({r['acc121']:.4f},{r['accK180']:.4f}) "
                  f"tau: Fscm={r['tau_Fscm']:.1f} P1u={r['tau_P1u']:.1f} P2u={r['tau_P2u']:.1f} P1n={r['tau_P1n']:.1f} P2n={r['tau_P2n']:.1f} "
                  f"end: MSD={r['end_MSDcm']:.4f} Fscm={r['end_Fscm']:.3f} P1u={r['end_P1u']:.3f} P2u={r['end_P2u']:.3f} P2n={r['end_P2n']:.3f}")

    print("\n=== 5. DIPOLAR SWEEP (T=0.48, N=108) ===")
    for r in rows:
        if r["seed"] == 501:
            print(f"  mu={r['mu']:.1f} {r['mode']:5s} U={r['Umid']:.3f} Q={r['Q']:+.3f} acc=({r['acc121']:.4f},{r['accK180']:.4f}) "
                  f"tau: Fscm={r['tau_Fscm']:.1f} P1u={r['tau_P1u']:.1f} P2u={r['tau_P2u']:.1f} P1n={r['tau_P1n']:.1f} P2n={r['tau_P2n']:.1f} "
                  f"end: MSD={r['end_MSDcm']:.4f} Fscm={r['end_Fscm']:.3f} P1u={r['end_P1u']:.3f} P2u={r['end_P2u']:.3f} P2n={r['end_P2n']:.3f}")

    print("\n=== 6. FINITE-SIZE CONVERGENCE (N=216, 324) ===")
    for r in rows:
        if r["N"] in (216, 324):
            print(f"  N={r['N']} T={r['T']:.2f} {r['mode']:5s} U={r['Umid']:.3f} Q={r['Q']:+.3f} acc=({r['acc121']:.4f},{r['accK180']:.4f}) "
                  f"CPU/u={r['cpu_s_u']:.5f}s | tau: Fscm={r['tau_Fscm']:.1f} P1u={r['tau_P1u']:.1f} P2u={r['tau_P2u']:.1f} P1n={r['tau_P1n']:.1f} P2n={r['tau_P2n']:.1f} "
                  f"| end: MSD={r['end_MSDcm']:.4f} Fscm={r['end_Fscm']:.3f} P1u={r['end_P1u']:.3f} P2u={r['end_P2u']:.3f} P2n={r['end_P2n']:.3f}")

    print("\n=== 7. ACCEPTANCE ARRHENIUS FIT (KNSF N=108, mu=0) ===")
    invT, lacc = [], []
    for T in sorted({k[1] for k in groups}):
        rs = groups.get(("knsf", T), [])
        if rs:
            a = float(np.mean([0.5 * (r["acc121"] + r["accK180"]) for r in rs]))
            if a > 0:
                invT.append(1.0 / T)
                lacc.append(math.log(a))
                print(f"  T={T:.2f} (1/T={1/T:.3f}) -> acc={a:.5f}")
    if len(invT) >= 3:
        m, b = np.polyfit(invT, lacc, 1)
        print(f"  Fit: acc(T) = {math.exp(b):.4f} * exp({m:.4f}/T)  => Ea = {-m:.4f} epsilon")
        for Tpred in [0.405, 0.35, 0.30, 0.25]:
            print(f"    predicted acc(T={Tpred:.3f}) = {math.exp(b + m/Tpred):.5f}")

    print("\n=== 8. KWW / EFFECTIVE RATIO AT LOW T (seed 1 & 2 local vs knsf) ===")
    for T_str in ["0.70", "0.55", "0.48", "0.42", "0.36", "0.32"]:
        for seed, sfx in [(301, "s1"), (402, "s2")]:
            fl = os.path.join(D, f"dyn_local_108_T{T_str}_{sfx}.dat")
            fk = os.path.join(D, f"dyn_knsf_108_T{T_str}_{sfx}.dat")
            if os.path.exists(fl) and os.path.exists(fk):
                tl_fc, tl_fc_k, bl_fc = fit_kww_tau(fl, 2)
                tk_fc, tk_fc_k, bk_fc = fit_kww_tau(fk, 2)
                tl_1u, tl_1u_k, bl_1u = fit_kww_tau(fl, 4)
                tk_1u, tk_1u_k, bk_1u = fit_kww_tau(fk, 4)
                tl_2u, tl_2u_k, bl_2u = fit_kww_tau(fl, 5)
                tk_2u, tk_2u_k, bk_2u = fit_kww_tau(fk, 5)
                tl_1n, tl_1n_k, bl_1n = fit_kww_tau(fl, 7)
                tk_1n, tk_1n_k, bk_1n = fit_kww_tau(fk, 7)
                tl_2n, tl_2n_k, bl_2n = fit_kww_tau(fl, 8)
                tk_2n, tk_2n_k, bk_2n = fit_kww_tau(fk, 8)
                print(f"  T={T_str} {sfx}: "
                      f"Fscm(dir/kww) L={tl_fc}/{tl_fc_k and round(tl_fc_k)} K={tk_fc}/{tk_fc_k and round(tk_fc_k)} | "
                      f"P1u L={tl_1u and round(tl_1u)}/{tl_1u_k and round(tl_1u_k)} K={tk_1u and round(tk_1u)} | "
                      f"P2u L={tl_2u and round(tl_2u)}/{tl_2u_k and round(tl_2u_k)} K={tk_2u and round(tk_2u)} | "
                      f"P2n L={tl_2n and round(tl_2n)}/{tl_2n_k and round(tl_2n_k)} K={tk_2n and round(tk_2n)}/{tk_2n_k and round(tk_2n_k)}")


if __name__ == "__main__":
    main()
