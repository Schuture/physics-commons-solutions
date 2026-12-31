"""Reproducible analysis of Round-2 matched-IC, long-horizon, and dispersion-shell results."""
from __future__ import annotations
import json
import pathlib
import numpy as np

DIR = pathlib.Path(__file__).parent
R2_JSON = DIR / "results_round2_revision.json"
REV_JSON = DIR / "results_conv_revised.json"


def boot_mean(x, n_boot=4000, seed=42):
    x = np.asarray(x, dtype=np.float64)
    m = float(np.mean(x))
    if len(x) < 2:
        return m, m, m
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    lo, hi = np.percentile(np.mean(x[idx], axis=1), [2.5, 97.5])
    return m, float(lo), float(hi)


def boot_ratio(ca, ta, cb, tb, n_boot=4000, seed=43):
    ca, ta, cb, tb = map(lambda v: np.asarray(v, dtype=np.float64), (ca, ta, cb, tb))
    pa, pb = float(np.sum(ca) / np.sum(ta)), float(np.sum(cb) / np.sum(tb))
    if pb <= 0:
        return None, None, None
    r = pa / pb
    if len(ca) < 2:
        return r, r, r
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(ca), size=(n_boot, len(ca)))
    pab = np.sum(ca[idx], axis=1) / np.sum(ta[idx], axis=1)
    pbb = np.sum(cb[idx], axis=1) / np.sum(tb[idx], axis=1)
    ok = pbb > 0
    if not np.any(ok):
        return r, None, None
    lo, hi = np.percentile(pab[ok] / pbb[ok], [2.5, 97.5])
    return r, float(lo), float(hi)


def main():
    d = json.loads(R2_JSON.read_text())
    by = {c["name"]: c for c in d["cases"]}
    print("Loaded Round-2 cases:", list(by.keys()))

    # 1. Summary per case and window
    for name, c in by.items():
        cfg = c["config"]
        print(f"\n=== {name} ({cfg['Nx']}x{cfg['Ny']}, kc={cfg['k_init_cut']}, T={cfg['T_end_tp']}Tp, n={c['n_real_stable']}) ===")
        print(f"  dH_max={c['dH_rel_max']:.2e}, dPx_max={c['dPx_rel_max']:.2e}, slp_med={c['max_slope_med']:.2f}, slp_max={c['max_slope_max']:.2f}")
        for lbl in ("15-45", "15-25", "25-35", "35-45", "45-55", "55-65", "65-75", "75-85", "85-100", "45-75", "70-100", "45-100"):
            if lbl not in c["windows"]:
                continue
            w = c["windows"][lbl]
            d21 = w["diffs"]["O2_minus_M1"]["d_lam40"]
            d31 = w["diffs"]["M3_minus_M1"]["d_lam40"]
            d32 = w["diffs"]["M3_minus_O2"]["d_lam40"]
            r14 = w["diffs"]["M3_minus_O2"]["ratios_H_ci"]["1.40"]
            r16 = w["diffs"]["M3_minus_O2"]["ratios_H_ci"]["1.60"]
            r20 = w["diffs"]["M3_minus_O2"]["ratios_H_ci"]["2.00"]
            rc = w["diffs"]["M3_minus_O2"]["ratios_C_ci"]["1.25"]
            h3 = w["models"]["M3"]["spatial_H_exc"]["2.00"]
            h2 = w["models"]["O2"]["spatial_H_exc"]["2.00"]
            c3 = w["models"]["M3"]["spatial_C_exc"]["1.25"]
            c2 = w["models"]["O2"]["spatial_C_exc"]["1.25"]
            print(
                f"  WIN {lbl:6s}: O2-M1={d21[0]:+.4f}[{d21[1]:+.4f},{d21[2]:+.4f}] M3-M1={d31[0]:+.4f} "
                f"M3-O2={d32[0]:+.4f}[{d32[1]:+.4f},{d32[2]:+.4f}] | "
                f"H1.4={r14[0]:.3f}[{r14[1]:.3f},{r14[2]:.3f}] H1.6={r16[0]:.3f}[{r16[1]:.3f},{r16[2]:.3f}] "
                f"H2.0={r20[0] if r20[0] else -1:.3f}({h3['count']}/{h2['count']},tot={h3['total']}) "
                f"C1.25={rc[0] if rc[0] else -1:.2f}({c3['count']}/{c2['count']})"
            )
        for lbl, fs in c["disp_filter"].items():
            on = fs["on_shell_M3_minus_M1"]
            off = fs["off_shell_M3_minus_M1"]
            ex = fs.get("off_shell_M3_minus_win_O2_M1", [float("nan")] * 3)
            print(
                f"  DISP {lbl:6s}: raw(M3-M1)={fs['raw_M3_minus_M1'][0]:+.4f} = "
                f"off={off[0]:+.4f}[{off[1]:+.4f},{off[2]:+.4f}] + on={on[0]:+.4f}[{on[1]:+.4f},{on[2]:+.4f}] | "
                f"off_beyond_O2={ex[0]:+.4f}[{ex[1]:+.4f},{ex[2]:+.4f}] | "
                f"C1.25 M3 raw={fs['M3']['C125_raw']['count']} filt={fs['M3']['C125_filt']['count']} (M1 filt={fs['M1']['C125_filt']['count']})"
            )
            if "O2_control" in fs:
                print("    O2_control:", fs["O2_control"])

    # 2. Exact paired cross-grid / cross-cutoff comparisons on shared real_idx!
    pairs = [
        ("Matched_ObsS1_256x128_kc3p0_T100", "Matched_ObsS1_192x96_kc3p0_T100", "256x128 minus 192x96 (kc=3.0)"),
        ("Matched_ObsS1_320x160_kc3p0_T45", "Matched_ObsS1_256x128_kc3p0_T100", "320x160 minus 256x128 (IDENTICAL IC, kc=3.0)"),
        ("Matched_ObsS1_256x128_kc3p5_T45", "Matched_ObsS1_256x128_kc3p0_T100", "kc=3.5 minus kc=3.0 (256x128, shared core)"),
    ]
    print("\n================ EXACT PAIRED MATCHED-IC DIFFERENCES ================")
    for na, nb, label in pairs:
        if na not in by or nb not in by:
            continue
        ca, cb = by[na], by[nb]
        common_wins = [lbl for lbl in ("15-45", "45-75", "70-100", "45-100") if lbl in ca["per_real_windows"] and lbl in cb["per_real_windows"]]
        print(f"\n--- {label} ---")
        for lbl in common_wins:
            ma = {r["real_idx"]: r for r in ca["per_real_windows"][lbl]}
            mb = {r["real_idx"]: r for r in cb["per_real_windows"][lbl]}
            ids = sorted(set(ma) & set(mb))
            if not ids:
                continue
            d32_a = np.array([ma[i]["l4_M3"] - ma[i]["l4_O2"] for i in ids])
            d32_b = np.array([mb[i]["l4_M3"] - mb[i]["l4_O2"] for i in ids])
            d31_a = np.array([ma[i]["l4_M3"] - ma[i]["l4_M1"] for i in ids])
            d31_b = np.array([mb[i]["l4_M3"] - mb[i]["l4_M1"] for i in ids])
            d21_a = np.array([ma[i]["l4_O2"] - ma[i]["l4_M1"] for i in ids])
            d21_b = np.array([mb[i]["l4_O2"] - mb[i]["l4_M1"] for i in ids])
            l3_a = np.array([ma[i]["l3_M3"] for i in ids])
            l3_b = np.array([mb[i]["l3_M3"] for i in ids])
            dd32 = boot_mean(d32_a - d32_b, seed=901)
            dd31 = boot_mean(d31_a - d31_b, seed=902)
            dd21 = boot_mean(d21_a - d21_b, seed=903)
            ddl3 = boot_mean(l3_a - l3_b, seed=904)
            print(
                f"  WIN {lbl:6s} (n_shared={len(ids)}): "
                f"d(M3-O2)={dd32[0]:+.4f}[{dd32[1]:+.4f},{dd32[2]:+.4f}] | "
                f"d(M3-M1)={dd31[0]:+.4f}[{dd31[1]:+.4f},{dd31[2]:+.4f}] | "
                f"d(O2-M1)={dd21[0]:+.4f}[{dd21[1]:+.4f},{dd21[2]:+.4f}] | "
                f"d(l3_M3)={ddl3[0]:+.4f}[{ddl3[1]:+.4f},{ddl3[2]:+.4f}]"
            )
            # Also report matched-subset values for A and B individually!
            m_a = boot_mean(d32_a, seed=911)
            m_b = boot_mean(d32_b, seed=912)
            print(f"    Matched-subset M3-O2: A={m_a[0]:+.4f}[{m_a[1]:+.4f},{m_a[2]:+.4f}] vs B={m_b[0]:+.4f}[{m_b[1]:+.4f},{m_b[2]:+.4f}]")


if __name__ == "__main__":
    main()
