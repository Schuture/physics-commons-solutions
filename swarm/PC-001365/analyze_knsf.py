#!/usr/bin/env python3
"""Parse all PC-001365 simulation outputs (revised single-move-family KNSF-MC
with relabeling-free Fss_phys and collective Fcoh_s/Fcoh_c), compute multi-seed
summaries, Arrhenius fits, late-time MSDcm slopes, g(r) checks, dual-start
convergence, and same-hardware CPU-second comparisons against rigid-body MD.
"""
import csv
import glob
import math
import os
import re
import numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
E1 = math.exp(-1.0)


def parse_eqcheck(paths):
    rows = []
    pat_old = re.compile(
        r"EQCHECK (\w+) N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=([\d.]+) seed=(\d+) "
        r"\| U=([-\d.]+)\+-([\d.]+) P=([-\d.]+)\+-([\d.]+) Q=([+\-\d.]+)\+-([\d.]+) "
        r"\| accL=([\d.]+) acc121=([\d.]+) accK180=([\d.]+) \| eb_diff=([\deE+.-]+) gerr=([\deE+.-]+)"
    )
    pat_new = re.compile(
        r"EQCHECK (\w+) N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=([\d.]+) seed=(\d+) "
        r"\| U=([-\d.]+)\+-([\d.]+) P=([-\d.]+)\+-([\d.]+) Q=([+\-\d.]+)\+-([\d.]+) "
        r"\| accL=([\d.]+) accFlip=([\d.]+) \| eb_diff=([\deE+.-]+) gerr=([\deE+.-]+)"
    )
    for path in paths:
        if not os.path.exists(path):
            continue
        for line in open(path):
            m = pat_new.search(line)
            if m:
                rows.append({
                    "mode": m.group(1), "N": int(m.group(2)), "T": float(m.group(3)),
                    "mu": float(m.group(5)), "p": float(m.group(6)), "seed": int(m.group(7)),
                    "U": float(m.group(8)), "seU": float(m.group(9)),
                    "P": float(m.group(10)), "seP": float(m.group(11)),
                    "Q": float(m.group(12)), "seQ": float(m.group(13)),
                    "accL": float(m.group(14)), "accFlip": float(m.group(15)),
                    "eb_diff": float(m.group(16)), "gerr": float(m.group(17)),
                })
                continue
            m = pat_old.search(line)
            if m:
                rows.append({
                    "mode": m.group(1), "N": int(m.group(2)), "T": float(m.group(3)),
                    "mu": float(m.group(5)), "p": float(m.group(6)), "seed": int(m.group(7)),
                    "U": float(m.group(8)), "seU": float(m.group(9)),
                    "P": float(m.group(10)), "seP": float(m.group(11)),
                    "Q": float(m.group(12)), "seQ": float(m.group(13)),
                    "accL": float(m.group(14)), "accFlip": 0.5 * (float(m.group(15)) + float(m.group(16))),
                    "eb_diff": float(m.group(17)), "gerr": float(m.group(18)),
                })
    return rows


def parse_rev_dyn(paths):
    rows = []
    p1 = re.compile(
        r"DYN (\w+) N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=([\d.]+) seed=(\d+) run=(\d+) ([\d.]+)s \(([\d.]+) ms/step\) "
        r"\| U=\(([-\d.]+),([-\d.]+),([-\d.]+)\) Q=([+\-\d.]+) accL=([\d.]+) accFlip=([\d.]+) gerr=([\deE+.-]+)"
    )
    p2 = re.compile(
        r"TAU\(u\): Fscm=([-\d.]+) Fss_phys=([-\d.]+) Fcoh_s=([-\d.]+) Fcoh_c=([-\d.]+) "
        r"P1u=([-\d.]+) P2u=([-\d.]+) P2b=([-\d.]+) P2n=([-\d.]+) "
        r"\| CPU_s/u=([\d.]+) \| end: MSDcm=([\d.]+) Fscm=([-\d.]+) Fss_phys=([-\d.]+) "
        r"Fcoh_s=([-\d.]+) Fcoh_c=([-\d.]+) P1u=([-\d.]+) P2u=([-\d.]+) P2n=([-\d.]+) "
        r"\| diag_Fss_lbl=([-\d.]+)"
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
                    "mu": float(m1.group(5)), "p": float(m1.group(6)),
                    "seed": int(m1.group(7)), "run": int(m1.group(8)), "sec": float(m1.group(9)),
                    "ms_step": float(m1.group(10)),
                    "U0": float(m1.group(11)), "Umid": float(m1.group(12)), "Uend": float(m1.group(13)),
                    "Q": float(m1.group(14)), "accL": float(m1.group(15)),
                    "accFlip": float(m1.group(16)), "gerr": float(m1.group(17)),
                    "source": os.path.basename(path),
                }
                continue
            m2 = p2.search(line)
            if m2 and cur is not None:
                cur.update({
                    "tau_Fscm": float(m2.group(1)), "tau_Fss": float(m2.group(2)),
                    "tau_Fcoh_s": float(m2.group(3)), "tau_Fcoh_c": float(m2.group(4)),
                    "tau_P1u": float(m2.group(5)), "tau_P2u": float(m2.group(6)),
                    "tau_P2b": float(m2.group(7)), "tau_P2n": float(m2.group(8)),
                    "cpu_s_u": float(m2.group(9)),
                    "end_MSDcm": float(m2.group(10)), "end_Fscm": float(m2.group(11)),
                    "end_Fss": float(m2.group(12)), "end_Fcoh_s": float(m2.group(13)),
                    "end_Fcoh_c": float(m2.group(14)), "end_P1u": float(m2.group(15)),
                    "end_P2u": float(m2.group(16)), "end_P2n": float(m2.group(17)),
                    "diag_Fss_lbl": float(m2.group(18)),
                })
                rows.append(cur)
                cur = None
    return rows


def parse_legacy_local_dyn(paths):
    """Parse LOCAL-only rows from lane2.log/lane3.log (zero flips -> Fss_phys == Fss identically)."""
    rows = []
    p1 = re.compile(
        r"DYN local N=(\d+) T=([\d.]+) rho=([\d.]+) mu=([\d.]+) p=\(0\.00,0\.00\) seed=(\d+) run=(\d+) ([\d.]+)s \(([\d.]+) ms/step\) "
        r"\| U=\(([-\d.]+),([-\d.]+),([-\d.]+)\) Q=([+\-\d.]+) accL=([\d.]+) acc121=0\.0000 accK180=0\.0000 gerr=([\deE+.-]+)"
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
                    "mode": "local", "N": int(m1.group(1)), "T": float(m1.group(2)),
                    "mu": float(m1.group(4)), "p": 0.0,
                    "seed": int(m1.group(5)), "run": int(m1.group(6)), "sec": float(m1.group(7)),
                    "ms_step": float(m1.group(8)),
                    "U0": float(m1.group(9)), "Umid": float(m1.group(10)), "Uend": float(m1.group(11)),
                    "Q": float(m1.group(12)), "accL": float(m1.group(13)),
                    "accFlip": 0.0, "gerr": float(m1.group(14)),
                    "source": os.path.basename(path),
                }
                continue
            m2 = p2.search(line)
            if m2 and cur is not None:
                cur.update({
                    "tau_Fscm": float(m2.group(1)), "tau_Fss": float(m2.group(2)),
                    "tau_Fcoh_s": -1.0, "tau_Fcoh_c": -1.0,
                    "tau_P1u": float(m2.group(3)), "tau_P2u": float(m2.group(4)),
                    "tau_P2b": float(m2.group(5)), "tau_P2n": float(m2.group(7)),
                    "cpu_s_u": float(m2.group(8)),
                    "end_MSDcm": float(m2.group(9)), "end_Fscm": float(m2.group(10)),
                    "end_Fss": float(m2.group(11)), "end_Fcoh_s": float("nan"),
                    "end_Fcoh_c": float("nan"), "end_P1u": float(m2.group(12)),
                    "end_P2u": float(m2.group(13)), "end_P2n": float(m2.group(15)),
                    "diag_Fss_lbl": float(m2.group(2)),
                })
                rows.append(cur)
                cur = None
    return rows


def load_dat(path):
    """Load .dat file as dict of column_name -> 1D numpy array."""
    with open(path) as f:
        header = f.readline().lstrip("#").strip().split()
    arr = np.loadtxt(path)
    return {name: arr[:, i] for i, name in enumerate(header)}


def crossing_1e(t, y):
    for i in range(1, len(t)):
        if y[i] <= E1 and y[i - 1] > E1:
            return float(t[i - 1] + (t[i] - t[i - 1]) * (y[i - 1] - E1) / (y[i - 1] - y[i]))
    return None


def exp_est(t, y):
    c = float(y[-1])
    if c <= 0.0 or c >= 1.0:
        return None
    return float(-t[-1] / math.log(c))


def late_msd_slope(path):
    """Late-time dMSDcm/dt slope over the second half of lag range (last - mid)/(t_last - t_mid)."""
    d = load_dat(path)
    t, m = d["t_units"], d["MSDcm"]
    mid = len(t) // 2
    return float((m[-1] - m[mid]) / (t[-1] - t[mid]))


def compare_gr(f1, f2):
    a = np.loadtxt(f1)
    b = np.loadtxt(f2)
    r = a[:, 0]
    res = {}
    for k, name, rmin in [(1, "g_cm", 0.0), (2, "g_site", 0.0), (3, "g1_u(r>=1.4)", 1.4), (4, "g2_u(r>=1.4)", 1.4)]:
        mask = r >= rmin
        diff = a[mask, k] - b[mask, k]
        res[name] = (float(np.sqrt(np.mean(diff ** 2))), float(np.max(np.abs(diff))))
    return res


def fit_arrhenius(Ts, vals, sign=1.0):
    """Fit y = A * exp(sign * E / T) in log space, returning (A, E, R2)."""
    x = np.array([1.0 / T for T in Ts])
    y = np.array([math.log(v) for v in vals])
    m, b = np.polyfit(x, y, 1)
    yhat = m * x + b
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return math.exp(b), sign * m, r2


def main():
    print("=== 1. EQCHECK ===")
    for r in parse_eqcheck([
        os.path.join(D, "lane1.log"),
        os.path.join(D, "lane1b.log"),
        os.path.join(D, "rev_w3_c1.log"),
        os.path.join(D, "rev_w3_c2.log"),
    ]):
        print(f"  {r['mode']:5s} N={r['N']} T={r['T']:.2f} mu={r['mu']:.1f} seed={r['seed']}: "
              f"U={r['U']:.4f}±{r['seU']:.4f} P={r['P']:.4f}±{r['seP']:.4f} Q={r['Q']:+.4f}±{r['seQ']:.4f} "
              f"accFlip={r['accFlip']:.4f} diff={r['eb_diff']:.1e} gerr={r['gerr']:.1e}")
    for tag, f1, f2 in [
        ("N216 T0.70 mu=0", "eq_local_216_T070.gr", "eq_knsf_216_T070.gr"),
        ("N108 T0.70 mu=1", "eq_local_108_mu1.gr", "eq_knsf_108_mu1.gr"),
        ("N108 T0.70 mu=0 rev", "eq_local_108_T070_rev.gr", "eq_knsf_108_T070_rev.gr"),
        ("N108 T0.70 mu=1 rev", "eq_local_108_mu1_rev.gr", "eq_knsf_108_mu1_rev.gr"),
    ]:
        p1, p2 = os.path.join(D, f1), os.path.join(D, f2)
        if os.path.exists(p1) and os.path.exists(p2):
            res = compare_gr(p1, p2)
            print(f"  g(r) diff [{tag}]: " + ", ".join(f"{k}: rmse={v[0]:.4f} max={v[1]:.4f}" for k, v in res.items()))

    print("\n=== 2. DUAL-START EQUILIBRATION (C2-invariant observables only) ===")
    for fn in sorted(glob.glob(os.path.join(D, "dual_*.csv"))):
        with open(fn) as f:
            rows = list(csv.DictReader(f))
        iso = [r for r in rows if r["start"] == "isotropic"]
        pol = [r for r in rows if r["start"] == "polarized"]
        if iso and pol:
            print(f"  {os.path.basename(fn)}:")
            print(f"    iso: end U={float(iso[-1]['U']):.4f} Q={float(iso[-1]['Q']):+.4f} "
                  f"P1uz={float(iso[-1]['P1uz']):+.4f} P2uz={float(iso[-1]['P2uz']):+.4f} P2nx={float(iso[-1]['P2nx']):+.4f}")
            print(f"    pol: end U={float(pol[-1]['U']):.4f} Q={float(pol[-1]['Q']):+.4f} "
                  f"P1uz={float(pol[-1]['P1uz']):+.4f} P2uz={float(pol[-1]['P2uz']):+.4f} P2nx={float(pol[-1]['P2nx']):+.4f}")

    rev_rows = parse_rev_dyn([
        os.path.join(D, "rev_w1_c1.log"),
        os.path.join(D, "rev_w1_c2.log"),
        os.path.join(D, "rev_w2_c1.log"),
        os.path.join(D, "rev_w2_c2.log"),
        os.path.join(D, "rev_w3_c1.log"),
        os.path.join(D, "rev_w3_c2.log"),
    ])
    leg_local = parse_legacy_local_dyn([os.path.join(D, "lane2.log"), os.path.join(D, "lane3.log")])

    # Merge local rows: prefer revised runs when (N, T, mu, seed) matches
    rev_local_keys = {(r["N"], r["T"], r["mu"], r["seed"]) for r in rev_rows if r["mode"] == "local"}
    all_rows = list(rev_rows) + [
        r for r in leg_local if (r["N"], r["T"], r["mu"], r["seed"]) not in rev_local_keys
    ]

    print("\n=== 3. PURE LW-OTP N=108 DYNAMICS SUMMARY (MULTI-SEED) ===")
    groups = {}
    for r in all_rows:
        if r["N"] == 108 and r["mu"] == 0.0 and r["seed"] not in (311, 501):
            if r["mode"] != "knsf" or abs(r["p"] - 0.50) < 1e-3:
                groups.setdefault((r["mode"], r["T"]), []).append(r)

    def mpos(rs, k):
        vs = [r[k] for r in rs if r[k] > 0]
        return (float(np.mean(vs)), len(vs)) if vs else (float("nan"), 0)

    for T in sorted({k[1] for k in groups}, reverse=True):
        for mode in ["md", "local", "knsf"]:
            rs = groups.get((mode, T), [])
            if not rs:
                continue
            tfs, nfs = mpos(rs, "tau_Fss")
            tfcs, nfcs = mpos(rs, "tau_Fcoh_s")
            t1u, n1u = mpos(rs, "tau_P1u")
            t2u, n2u = mpos(rs, "tau_P2u")
            tlbl, _ = mpos(rs, "diag_Fss_lbl")
            cpu = float(np.mean([r["cpu_s_u"] for r in rs]))
            af = float(np.mean([r["accFlip"] for r in rs]))
            e2n = float(np.mean([r["end_P2n"] for r in rs]))
            efsp = float(np.mean([r["end_Fss"] for r in rs]))
            efcs = float(np.nanmean([r["end_Fcoh_s"] for r in rs])) if any(not math.isnan(r["end_Fcoh_s"]) for r in rs) else float("nan")
            print(f"  T={T:.2f} {mode:5s} (n={len(rs)}) acc={af:.4f} CPU/u={cpu:.5f}s | "
                  f"tau: Fss_phys={tfs:.1f}({nfs}) Fcoh_s={tfcs:.1f}({nfcs}) P1u={t1u:.1f}({n1u}) P2u={t2u:.1f}({n2u}) "
                  f"[diag_lbl={tlbl:.1f}] | end: Fss={efsp:.3f} Fcoh_s={efcs:.3f} P2n={e2n:.3f}")

    print("\n=== 4. LATE-TIME COM-SUBTRACTED dMSDcm/dsw (KNSF vs LOCAL, N=108) ===")
    for T_str in ["1.20", "0.90", "0.70", "0.55", "0.48", "0.42", "0.36", "0.32"]:
        ls, ks, l2n, k2n = [], [], [], []
        for sfx in ["s1", "s2", "s3"]:
            fl = os.path.join(D, f"dyn_local_108_T{T_str}_{sfx}.dat")
            fk = os.path.join(D, f"dyn_knsf_108_T{T_str}_{sfx}.dat")
            if os.path.exists(fl):
                ls.append(late_msd_slope(fl))
                l2n.append(load_dat(fl)["P2n"][-1])
            if os.path.exists(fk):
                ks.append(late_msd_slope(fk))
                k2n.append(load_dat(fk)["P2n"][-1])
        if ls and ks:
            ml, mk = float(np.mean(ls)), float(np.mean(ks))
            rat = mk / ml
            # For T=0.42 KNSF ran 64k vs LOCAL 48k, compare P2n at matched lag ~41920
            p2n_l = float(np.mean(l2n))
            p2n_k = float(np.mean(k2n))
            if T_str == "0.42":
                # Interpolate KNSF P2n at t=41920 (LOCAL t_max)
                vals = []
                for sfx in ["s1", "s2", "s3"]:
                    fk = os.path.join(D, f"dyn_knsf_108_T0.42_{sfx}.dat")
                    if os.path.exists(fk):
                        d = load_dat(fk)
                        vals.append(float(np.interp(41920.0, d["t_units"], d["P2n"])))
                p2n_k = float(np.mean(vals))
            p2n_rat = (1.0 - p2n_k) / (1.0 - p2n_l) if p2n_l < 1.0 else float("nan")
            print(f"  T={T_str}: LOCAL={ml:.2e} KNSF={mk:.2e} | ratio={rat:.2f}x (per loc={2*rat:.2f}x) | "
                  f"matched-lag P2n L={p2n_l:.3f} K={p2n_k:.3f} ((1-P2n) ratio={p2n_rat:.2f}x)")

    print("\n=== 5. WALL-CLOCK CPU-SECOND COMPARISON: MD vs KNSF (N=108, SAME HARDWARE) ===")
    md_files = {
        "1.20": ["dyn_md_108_T1.20.dat"],
        "0.90": ["dyn_md_108_T0.90.dat"],
        "0.70": ["dyn_md_108_T0.70.dat"],
        "0.55": ["dyn_md_108_T0.55_long.dat"],
        "0.48": ["dyn_md_108_T0.48_long.dat", "dyn_md_108_T0.48_s2.dat"],
        "0.42": ["dyn_md_108_T0.42_long.dat", "dyn_md_108_T0.42_s2.dat", "dyn_md_108_T0.42_s3.dat"],
    }
    for T_str in ["1.20", "0.90", "0.70", "0.55", "0.48", "0.42"]:
        T = float(T_str)
        m_rs = groups.get(("md", T), [])
        k_rs = groups.get(("knsf", T), [])
        if not m_rs or not k_rs:
            continue
        m_cpu = float(np.mean([r["cpu_s_u"] for r in m_rs]))
        k_cpu = float(np.mean([r["cpu_s_u"] for r in k_rs]))
        # Curve-averaged multi-seed trajectories (removes single-seed crossing threshold artifacts)
        m_dats = [load_dat(os.path.join(D, fn)) for fn in md_files[T_str] if os.path.exists(os.path.join(D, fn))]
        k_dats = [load_dat(os.path.join(D, f"dyn_knsf_108_T{T_str}_{sfx}.dat"))
                  for sfx in ["s1", "s2", "s3"] if os.path.exists(os.path.join(D, f"dyn_knsf_108_T{T_str}_{sfx}.dat"))]
        print(f"  T={T_str} (MD n={len(m_dats)}, CPU/u={m_cpu:.4f}s | KNSF n={len(k_dats)}, CPU/sw={k_cpu*1000:.2f}ms):")
        for col in ["Fss_phys", "Fcoh_s", "P1u", "P2u"]:
            mt = m_dats[0]["t_units"]
            my = np.mean([d[col] for d in m_dats], axis=0)
            kt = k_dats[0]["t_units"]
            ky = np.mean([d[col] for d in k_dats], axis=0)
            m_tau = crossing_1e(mt, my)
            m_star = ""
            if m_tau is None:
                m_tau = exp_est(mt, my); m_star = "*"
            k_tau = crossing_1e(kt, ky)
            k_star = ""
            if k_tau is None:
                k_tau = exp_est(kt, ky); k_star = "*"
            ms_s = m_tau * m_cpu if m_tau else float("nan")
            ks_s = k_tau * k_cpu if k_tau else float("nan")
            sp = ms_s / ks_s if (ms_s and ks_s) else float("nan")
            print(f"    {col:8s}: MD={ms_s:6.2f}s{m_star:1s} (tau={m_tau:7.1f}u) | KNSF={ks_s:6.2f}s{k_star:1s} (tau={k_tau:7.1f}sw) | speedup={sp:5.2f}x")
        # Also print MSDcm per run-s and per lag-s
        m_msd_run = float(np.mean([r["end_MSDcm"] / r["sec"] for r in m_rs]))
        k_msd_run = float(np.mean([r["end_MSDcm"] / r["sec"] for r in k_rs]))
        m_msd_lag = float(np.mean([d["MSDcm"][-1] / (d["t_units"][-1] * m_cpu) for d in m_dats]))
        k_msd_lag = float(np.mean([d["MSDcm"][-1] / (d["t_units"][-1] * k_cpu) for d in k_dats]))
        print(f"    MSDcm/s : MD run={m_msd_run:.2e} lag={m_msd_lag:.2e} | KNSF run={k_msd_run:.2e} lag={k_msd_lag:.2e}")

    print("\n=== 6. ARRHENIUS FITS (KNSF N=108, mu=0) ===")
    Ts_all = sorted({k[1] for k in groups if k[0] == "knsf"})
    accs = [float(np.mean([r["accFlip"] for r in groups[("knsf", T)]])) for T in Ts_all]
    A, E, R2 = fit_arrhenius(Ts_all, accs, sign=-1.0)
    print(f"  accFlip(T) [T=0.32..1.20]: {A:.4f} * exp(-{E:.4f}/T), R^2={R2:.4f}")
    for col, label in [("tau_P1u", "tau_P1u"), ("tau_P2u", "tau_P2u"), ("tau_Fss", "tau_Fss_phys")]:
        ts_c, vs_c = [], []
        for T in Ts_all:
            if T < 0.41:
                continue
            v, cnt = mpos(groups[("knsf", T)], col)
            if cnt > 0:
                ts_c.append(T); vs_c.append(v)
        if len(ts_c) >= 3:
            A, E, R2 = fit_arrhenius(ts_c, vs_c, sign=+1.0)
            print(f"  {label:12s} [T={min(ts_c):.2f}..{max(ts_c):.2f}]: {A:.2f} * exp(+{E:.4f}/T) sw, R^2={R2:.4f}")

    print("\n=== 7. p_flip ABLATION (T=0.48, N=108, seed=311) ===")
    for r in sorted([r for r in rev_rows if r["seed"] == 311], key=lambda x: x["p"]):
        print(f"  p={r['p']:.2f} CPU/sw={r['ms_step']:.2f}ms acc={r['accFlip']:.4f} | "
              f"tau: Fss_phys={r['tau_Fss']:.1f} Fcoh_s={r['tau_Fcoh_s']:.1f} P1u={r['tau_P1u']:.1f} P2u={r['tau_P2u']:.1f} | "
              f"end: MSD={r['end_MSDcm']:.4f} Fss={r['end_Fss']:.3f} P2n={r['end_P2n']:.3f}")

    print("\n=== 8. DIPOLAR SWEEP (T=0.48, N=108, seed=501) ===")
    for mu in [0.0, 0.5, 1.0, 1.5, 2.0]:
        for mode in ["local", "knsf"]:
            rs = [r for r in all_rows if r["seed"] == 501 and abs(r["mu"] - mu) < 1e-3 and r["mode"] == mode]
            for r in rs:
                print(f"  mu={mu:.1f} {mode:5s} acc={r['accFlip']:.4f} Umid={r['Umid']:.3f} | "
                      f"tau: Fss_phys={r['tau_Fss']:.1f} P1u={r['tau_P1u']:.1f} P2u={r['tau_P2u']:.1f} | "
                      f"end: MSD={r['end_MSDcm']:.4f} Fss={r['end_Fss']:.3f} P1u={r['end_P1u']:.3f} P2u={r['end_P2u']:.3f} P2n={r['end_P2n']:.3f}")

    print("\n=== 9. FINITE-SIZE CONVERGENCE (KNSF p=0.50, mu=0) ===")
    for T in [0.70, 0.48]:
        rows_T = []
        for Nsz in [108, 216, 324]:
            if Nsz == 108:
                rs = groups.get(("knsf", T), [])
                if rs:
                    rows_T.append((Nsz, float(np.mean([r["ms_step"] for r in rs])),
                                   float(np.mean([r["accFlip"] for r in rs])),
                                   float(np.mean([r["Umid"] for r in rs])),
                                   float(np.mean([r["Q"] for r in rs])),
                                   mpos(rs, "tau_Fss")[0], mpos(rs, "tau_Fcoh_s")[0],
                                   mpos(rs, "tau_P1u")[0], mpos(rs, "tau_P2u")[0],
                                   max(r["gerr"] for r in rs)))
            else:
                rs = [r for r in rev_rows if r["N"] == Nsz and abs(r["T"] - T) < 1e-3 and r["mode"] == "knsf"]
                if rs:
                    r = rs[0]
                    rows_T.append((Nsz, r["ms_step"], r["accFlip"], r["Umid"], r["Q"],
                                   r["tau_Fss"], r["tau_Fcoh_s"], r["tau_P1u"], r["tau_P2u"], r["gerr"]))
        for row in rows_T:
            print(f"  T={T:.2f} N={row[0]:3d} CPU/sw={row[1]:.2f}ms acc={row[2]:.4f} Umid={row[3]:.2f} Q={row[4]:+.3f} | "
                  f"tau: Fss_phys={row[5]:.1f} Fcoh_s={row[6]:.1f} P1u={row[7]:.1f} P2u={row[8]:.1f} gerr={row[9]:.1e}")


if __name__ == "__main__":
    main()
