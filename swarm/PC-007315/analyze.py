#!/usr/bin/env python3
"""Bootstrap analysis of per-instance equilibrium two-time correlations for:
1. Random (3,3)-regular 3-XORSAT (parametric collapse, residual vs Glauber, chi4,
   and Pica Ciamarra arXiv:2610.16168-style single-clock mismatch Delta log10 h).
2. Random ER q=4 coloring at T=0 and T=0.30 (plateau mismatch for Glauber at T=0
   and parametric collapse across edge_hb, kempe_small, and unrestricted kempe).
"""
import os, sys, json
import numpy as np

def load_dump(path):
    meta = {}
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("# "):
                if "=" in line:
                    for tok in line[2:].split():
                        if "=" in tok:
                            k, v = tok.split("=", 1)
                            try:
                                meta[k] = float(v)
                            except ValueError:
                                meta[k] = v
                continue
            rows.append([float(x) for x in line.split()])
    arr = np.array(rows, dtype=float)
    # Reshape to (n_inst, nt, ncols)
    inst_ids = np.unique(arr[:, 0])
    n_inst = len(inst_ids)
    times = np.unique(arr[:, 1])
    nt = len(times)
    data = arr.reshape(n_inst, nt, arr.shape[1])
    return meta, times, data

def mono_envelope(y):
    """Non-increasing envelope from left to right for clean inversion of relaxation curves."""
    return np.minimum.accumulate(y)

def interp_at_ref(x_curve, y_curve, x_targets):
    """Interpolate y as function of decreasing x_curve using monotonic envelope of x."""
    xm = mono_envelope(x_curve)
    # reverse so xm increasing
    xr = xm[::-1]
    yr = y_curve[::-1]
    out = np.full(len(x_targets), np.nan)
    for i, xt in enumerate(x_targets):
        if xr[0] <= xt <= xr[-1]:
            out[i] = np.interp(xt, xr, yr)
    return out

def extract_clock(times, ref_curve, algo_curve, targets_t):
    """Given reference curve C_ref(t) and algo curve C_algo(t), extract h(t) = C_ref^{-1}(C_algo(t))."""
    rm = mono_envelope(ref_curve)
    logt = np.log10(np.maximum(times, 1.0))
    # Only use t >= 1
    mask = times >= 1
    rm_m = rm[mask][::-1]
    lt_m = logt[mask][::-1]
    h = np.full(len(targets_t), np.nan)
    for i, tv in enumerate(targets_t):
        idx = int(np.argmin(np.abs(times - tv)))
        val = algo_curve[idx]
        if rm_m[0] <= val <= rm_m[-1]:
            h[i] = np.interp(val, rm_m, lt_m)
    return h

def bootstrap_xorsat(ref_tuple, algo_tuples, q_targets, n_boot=500, seed=0):
    rng = np.random.default_rng(seed)
    meta_r, times_r, data_r = ref_tuple
    N = int(meta_r["N"])
    nr = data_r.shape[0]
    # columns in xorsat dump: 0:inst 1:t 2:Q 3:Cs 4:Qd2 5:Ccl 6:Cadj 7:E
    def stats(data):
        m = data.mean(axis=0)
        Q = m[:, 2]
        chi4 = N * (np.mean(data[:, :, 2] ** 2, axis=0) - Q ** 2)
        return Q, m[:, 3], m[:, 4], m[:, 5], m[:, 6], chi4, m[:, 7]

    results = {}
    Qr, Csr, Qd2r, Cclr, Cadjr, x4r, Er = stats(data_r)
    # Bootstrap reference curves
    ref_b = {k: [] for k in ("Qd2", "Cs", "Cadj", "Ccl", "chi4")}
    ref_raw_Q = np.zeros((n_boot, len(times_r)))
    ref_raw_Qd2 = np.zeros((n_boot, len(times_r)))
    ref_raw_Cs = np.zeros((n_boot, len(times_r)))
    for b in range(n_boot):
        idx = rng.integers(0, nr, size=nr)
        Qb, Csb, Qd2b, Cclb, Cadjb, x4b, _ = stats(data_r[idx])
        ref_raw_Q[b] = Qb; ref_raw_Qd2[b] = Qd2b; ref_raw_Cs[b] = Csb
        ref_b["Qd2"].append(interp_at_ref(Qb, Qd2b, q_targets))
        ref_b["Cs"].append(interp_at_ref(Qb, Csb, q_targets))
        ref_b["Cadj"].append(interp_at_ref(Qb, Cadjb, q_targets))
        ref_b["Ccl"].append(interp_at_ref(Qb, Cclb, q_targets))
        ref_b["chi4"].append(interp_at_ref(Qb, x4b, q_targets))
    for k in ref_b: ref_b[k] = np.array(ref_b[k])

    for name, (meta_a, times_a, data_a) in algo_tuples:
        na = data_a.shape[0]
        Qa, Csa, Qd2a, Ccla, Cadja, x4a, Ea = stats(data_a)
        # Times corresponding to Q in [0.9, 0.8, 0.7, 0.6, 0.5] on algo curve
        t_eval = []
        q_eval = []
        qm_a = mono_envelope(Qa)
        for qt in [0.90, 0.85, 0.80, 0.70, 0.60, 0.50]:
            if qm_a[-1] <= qt <= qm_a[0]:
                # pick closest grid point with t >= 1
                sub = np.where(times_a >= 1)[0]
                j = sub[int(np.argmin(np.abs(qm_a[sub] - qt)))]
                t_eval.append(times_a[j]); q_eval.append(qt)
        h_Q = extract_clock(times_r, Qr, Qa, t_eval)
        h_Qd2 = extract_clock(times_r, Qd2r, Qd2a, t_eval)
        h_Cs = extract_clock(times_r, Csr, Csa, t_eval)
        dlog_Qd2 = h_Qd2 - h_Q
        dlog_Cs = h_Cs - h_Q

        res_a = {"Q_targets": q_targets, "t_eval": t_eval, "q_eval": q_eval,
                 "tau08": float(np.interp(0.80, mono_envelope(Qa)[::-1], times_a[::-1])) if mono_envelope(Qa)[-1]<=0.80 else None,
                 "tau05": float(np.interp(0.50, mono_envelope(Qa)[::-1], times_a[::-1])) if mono_envelope(Qa)[-1]<=0.50 else None,
                 "E0": float(Ea[0]), "E_end": float(Ea[-1]),
                 "Qd2": {}, "Cs": {}, "Cadj": {}, "Ccl": {}, "chi4": {},
                 "dlog_Qd2": {}, "dlog_Cs": {}}

        ab = {k: [] for k in ("Qd2", "Cs", "Cadj", "Ccl", "chi4")}
        dl2_b, dls_b = [], []
        for b in range(n_boot):
            idx = rng.integers(0, na, size=na)
            Qb, Csb, Qd2b, Cclb, Cadjb, x4b, _ = stats(data_a[idx])
            ab["Qd2"].append(interp_at_ref(Qb, Qd2b, q_targets))
            ab["Cs"].append(interp_at_ref(Qb, Csb, q_targets))
            ab["Cadj"].append(interp_at_ref(Qb, Cadjb, q_targets))
            ab["Ccl"].append(interp_at_ref(Qb, Cclb, q_targets))
            ab["chi4"].append(interp_at_ref(Qb, x4b, q_targets))
            if len(t_eval):
                hqb = extract_clock(times_r, ref_raw_Q[b], Qb, t_eval)
                h2b = extract_clock(times_r, ref_raw_Qd2[b], Qd2b, t_eval)
                hsb = extract_clock(times_r, ref_raw_Cs[b], Csb, t_eval)
                dl2_b.append(h2b - hqb)
                dls_b.append(hsb - hqb)
        for k, val_vec in (("Qd2", Qd2a), ("Cs", Csa), ("Cadj", Cadja), ("Ccl", Ccla), ("chi4", x4a)):
            arr_a = np.array(ab[k])
            pt = interp_at_ref(Qa, val_vec, q_targets)
            diff = arr_a - ref_b[k]
            res_a[k] = {
                "mean": [None if np.isnan(x) else float(x) for x in pt],
                "se": [None if np.all(np.isnan(arr_a[:, i])) else float(np.nanstd(arr_a[:, i])) for i in range(len(q_targets))],
                "diff_mean": [None if np.all(np.isnan(diff[:, i])) else float(np.nanmean(diff[:, i])) for i in range(len(q_targets))],
                "diff_se": [None if np.all(np.isnan(diff[:, i])) else float(np.nanstd(diff[:, i])) for i in range(len(q_targets))],
            }
        if len(t_eval):
            dl2_b = np.array(dl2_b); dls_b = np.array(dls_b)
            res_a["dlog_Qd2"] = {
                "mean": [None if np.isnan(x) else float(x) for x in dlog_Qd2],
                "se": [None if np.all(np.isnan(dl2_b[:, i])) else float(np.nanstd(dl2_b[:, i])) for i in range(len(t_eval))],
            }
            res_a["dlog_Cs"] = {
                "mean": [None if np.isnan(x) else float(x) for x in dlog_Cs],
                "se": [None if np.all(np.isnan(dls_b[:, i])) else float(np.nanstd(dls_b[:, i])) for i in range(len(t_eval))],
            }
        results[name] = res_a
    return results

def analyze_coloring(ref_tuple, algo_tuples, qm_targets, n_boot=500, seed=1):
    rng = np.random.default_rng(seed)
    meta_r, times_r, data_r = ref_tuple
    nr = data_r.shape[0]
    # cols: 0:inst 1:t 2:QM 3:Q2 4:Q3 5:Qs 6:Ce 7:E 8:cl_work
    def stats(d):
        m = d.mean(axis=0)
        return m[:, 2], m[:, 3], m[:, 4], m[:, 5], m[:, 6], m[:, 7], m[:, 8]
    results = {}
    for name, (meta_a, times_a, data_a) in algo_tuples:
        na = data_a.shape[0]
        QM, Q2, Q3, Qs, Ce, E, cl = stats(data_a)
        b_q2, b_q3, b_ce = [], [], []
        for b in range(n_boot):
            idx = rng.integers(0, na, size=na)
            qmb, q2b, q3b, _, ceb, _, _ = stats(data_a[idx])
            b_q2.append(interp_at_ref(qmb, q2b, qm_targets))
            b_q3.append(interp_at_ref(qmb, q3b, qm_targets))
            b_ce.append(interp_at_ref(qmb, ceb, qm_targets))
        b_q2 = np.array(b_q2); b_q3 = np.array(b_q3); b_ce = np.array(b_ce)
        results[name] = {
            "QM_10": float(QM[int(np.argmin(np.abs(times_a-10)))]),
            "QM_100": float(QM[int(np.argmin(np.abs(times_a-100)))]),
            "QM_1000": float(QM[int(np.argmin(np.abs(times_a-1000)))]),
            "QM_end": float(QM[-1]),
            "E_end": float(E[-1]),
            "cl_end": float(cl[-1]),
            "Q2": [None if np.isnan(x) else float(x) for x in interp_at_ref(QM, Q2, qm_targets)],
            "Q2_se": [None if np.all(np.isnan(b_q2[:,i])) else float(np.nanstd(b_q2[:,i])) for i in range(len(qm_targets))],
            "Q3": [None if np.isnan(x) else float(x) for x in interp_at_ref(QM, Q3, qm_targets)],
            "Q3_se": [None if np.all(np.isnan(b_q3[:,i])) else float(np.nanstd(b_q3[:,i])) for i in range(len(qm_targets))],
            "Ce": [None if np.isnan(x) else float(x) for x in interp_at_ref(QM, Ce, qm_targets)],
            "Ce_se": [None if np.all(np.isnan(b_ce[:,i])) else float(np.nanstd(b_ce[:,i])) for i in range(len(qm_targets))],
        }
    return results

if __name__ == "__main__":
    ddir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-007315/data"
    out_json = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-007315/summary.json"
    summary = {}

    # 1. Main (3,3)-regular 3-XORSAT at T=0.30, N=1500
    algos_30 = ["clause3", "glauber", "ichiki", "clause2", "block_cl", "block_cl_ST", "block2cl"]
    avail = [(a, load_dump(os.path.join(ddir, f"x30_1500_{a}.dump")))
             for a in algos_30 if os.path.exists(os.path.join(ddir, f"x30_1500_{a}.dump"))]
    if avail:
        ref = dict(avail)["glauber"]
        qt = [0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30]
        res = bootstrap_xorsat(ref, avail, qt, n_boot=500, seed=10)
        summary["xorsat_T030_N1500"] = res
        print("=== (3,3)-reg 3-XORSAT T=0.30 N=1500 ===")
        for a, r in res.items():
            print(f"  {a:12s}: tau08={r['tau08']} tau05={r['tau05']} E0={r['E0']:.5f} E_end={r['E_end']:.5f}")
        print("  Q_d2(Q) [diff vs glauber +/- SE]:")
        for i, qv in enumerate(qt):
            line = f"    Q={qv:.2f}:"
            for a, r in res.items():
                m = r["Qd2"]["mean"][i]; dm = r["Qd2"]["diff_mean"][i]; ds = r["Qd2"]["diff_se"][i]
                if m is not None: line += f" {a[:4]}={m:.4f}({dm:+.4f}±{ds:.4f})"
            print(line)
        print("  C_s(Q) [diff vs glauber +/- SE]:")
        for i, qv in enumerate(qt):
            line = f"    Q={qv:.2f}:"
            for a, r in res.items():
                m = r["Cs"]["mean"][i]; dm = r["Cs"]["diff_mean"][i]; ds = r["Cs"]["diff_se"][i]
                if m is not None: line += f" {a[:4]}={m:.4f}({dm:+.4f}±{ds:.4f})"
            print(line)
        print("  chi4(Q):")
        for i, qv in enumerate(qt):
            line = f"    Q={qv:.2f}:"
            for a, r in res.items():
                m = r["chi4"]["mean"][i]; se = r["chi4"]["se"][i]
                if m is not None: line += f" {a[:4]}={m:.1f}±{se:.1f}"
            print(line)
        print("  Clock mismatch dlog10_h(Qd2 - Q) [2610.16168 metric]:")
        for a, r in res.items():
            if a == "glauber" or not r["dlog_Qd2"]: continue
            pairs = [f"Q={q:.2f}:{m:+.4f}±{s:.4f}" for q, m, s in zip(r["q_eval"], r["dlog_Qd2"]["mean"], r["dlog_Qd2"]["se"]) if m is not None]
            print(f"    {a:12s}: " + "  ".join(pairs))

    # 2. FSS at T=0.30 across N=500, 1500, 4500, 12000
    fss = {}
    for N, al in [(500, ["glauber", "block2cl"]), (1500, ["glauber", "block_cl_ST", "block2cl"]),
                  (4500, ["glauber", "block_cl_ST", "block2cl"]), (12000, ["glauber", "block_cl_ST", "block2cl"])]:
        av = [(a, load_dump(os.path.join(ddir, f"x30_{N}_{a}.dump")))
              for a in al if os.path.exists(os.path.join(ddir, f"x30_{N}_{a}.dump"))]
        if av and "glauber" in dict(av):
            fss[str(N)] = bootstrap_xorsat(dict(av)["glauber"], av, [0.90, 0.80, 0.70, 0.60, 0.50, 0.30], n_boot=300, seed=N)
    if fss:
        summary["xorsat_T030_FSS"] = fss
        print("\n=== (3,3)-reg 3-XORSAT T=0.30 FSS ===")
        for N_s, res in fss.items():
            print(f"  N={N_s}:")
            for a, r in res.items():
                print(f"    {a:12s}: tau08={r['tau08']} tau05={r['tau05']} Qd2(0.8,0.7,0.5)={[r['Qd2']['mean'][i] for i in (1,2,4)]} chi4(0.8,0.7,0.5)={[r['chi4']['mean'][i] for i in (1,2,4)]}")

    # 3. Deeper plateau T=0.28, N=1500
    av28 = [(a, load_dump(os.path.join(ddir, f"x28_1500_{a}.dump")))
            for a in ["glauber", "block_cl", "block_cl_ST", "block2cl"]
            if os.path.exists(os.path.join(ddir, f"x28_1500_{a}.dump"))]
    if av28 and "glauber" in dict(av28):
        res28 = bootstrap_xorsat(dict(av28)["glauber"], av28, [0.95, 0.90, 0.85, 0.80, 0.70, 0.50, 0.30], n_boot=400, seed=28)
        summary["xorsat_T028_N1500"] = res28
        print("\n=== (3,3)-reg 3-XORSAT T=0.28 N=1500 ===")
        for a, r in res28.items():
            print(f"  {a:12s}: tau08={r['tau08']} tau05={r['tau05']} E0={r['E0']:.5f} E_end={r['E_end']:.5f}")
            print(f"    Qd2={r['Qd2']['mean']}  Cs={r['Cs']['mean']}")

    # 4. ER q=4 coloring T=0 (c=8.0, 8.4) and T=0.30 (c=10.0)
    for tag, prefix, al, qmt in [
        ("col_q4_c80_T0_N2000", "c80_2000", ["glauber", "edge_hb", "kempe_small", "kempe"], [0.65, 0.60, 0.55, 0.50, 0.45, 0.40]),
        ("col_q4_c80_T0_N4000", "c80_4000", ["glauber", "kempe_small", "kempe"], [0.65, 0.60, 0.55, 0.50, 0.45]),
        ("col_q4_c84_T0_N2000", "c84_2000", ["glauber", "kempe_small", "kempe"], [0.70, 0.65, 0.60, 0.55]),
        ("col_q4_c100_T030_N2000", "c100_2000", ["glauber", "edge_hb", "kempe"], [0.70, 0.60, 0.55, 0.50]),
    ]:
        av = [(a, load_dump(os.path.join(ddir, f"{prefix}_{a}.dump")))
              for a in al if os.path.exists(os.path.join(ddir, f"{prefix}_{a}.dump"))]
        if av:
            res = analyze_coloring(av[0][1], av, qmt, n_boot=400, seed=42)
            summary[tag] = res
            print(f"\n=== {tag} ===")
            for a, r in res.items():
                print(f"  {a:12s}: QM(10,100,1000,end)=({r['QM_10']:.4f},{r['QM_100']:.4f},{r['QM_1000']:.4f},{r['QM_end']:.4f}) E_end={r['E_end']:.5f} cl={r['cl_end']:.1f}")
                print(f"    Q2({qmt})={r['Q2']}")
                print(f"    Q3({qmt})={r['Q3']}")
                if "T030" in tag:
                    print(f"    Ce({qmt})={r['Ce']}")

    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_json}")
