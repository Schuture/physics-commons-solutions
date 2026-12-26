#!/usr/bin/env python3
"""Follow-up verification script for PC-003787:
  1. True F3 ghost-gradient bisections (all-ever-bounced & mixed->collapse) at N=128, 256, 512.
  2. F1 sub-Hubble shear check at rel_expand_stop=0.15 (separating bounce entry from recollapse).
  3. F3_flagship_phoenix stop-time censoring check (rel_expand_stop=0.8, 1.5, 2.5, 4.0)
     and interface-caustic profile dump at t=187.4.

Usage: OMP_NUM_THREADS=1 python3 submission/PC-003787/run_followup_checks.py
"""
import csv
import json
import math
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent.parent / ".tmp" / "pc003787"
WORK.mkdir(parents=True, exist_ok=True)
BIN = WORK / "gh1d_bounce"
LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2

BASE = ["--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
        "--phi0", "0.8", "--r0", "30.0", "--lam", str(LAM), "--cfl", "0.35", "--c_dyn", "0.02", "--eps_ko", "0.1",
        "--dt_max", "0.5", "--t_max", "2000", "--H_crunch_stop", "500", "--max_steps", "200000"]


def ekpx_Ec0():
    s0 = 0.5 * (1.0 + math.tanh(0.8 / 0.5))
    V0p = -0.1 * math.exp(-3.2) * s0 + 0.51 * 0.1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
    pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-3.2) * 16.0 / 10.0)
    return (0.5 * pd0 * pd0 + V0p) / 30.0


def run_one(tag, extra, wl=None):
    oj = WORK / f"_fu_{tag}.json"
    cmd = [str(BIN)] + BASE + extra + ["--summary_json", str(oj), "--quiet"]
    if wl is not None:
        cmd += ["--snapshot_worldline_csv", str(wl)]
    subprocess.run(cmd, check=True)
    d = json.load(open(oj))
    oj.unlink()
    return d


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def main():
    rows = []

    # 1. F3 ghost-gradient all-ever-bounced bisection + large-f3 analytic fraction test
    for N in [128, 256, 512]:
        lo, hi = (0.40, 0.60) if N < 512 else (0.515, 0.525)
        for it in range(10):
            mid = 0.5 * (lo + hi)
            d = run_one(f"f3a_{N}_{it}", ["--N", str(N), "--k1", "0.0316", "--f3", f"{mid:.12g}", "--rel_expand_stop", "1.5"])
            if d["n_ever_bounced"] == N:
                lo = mid
            else:
                hi = mid
        rows.append({"kind": "F3_all_ever_bounced", "N": N, "val_lo": lo, "val_hi": hi,
                     "s_i_mid": LAM_FAC * (0.5 * (lo + hi)) ** 2, "last_Hn": d["max_H_adm_norm"]})
        print(f"F3_all_ever N={N}: [{lo:.6f}, {hi:.6f}] s_i~{LAM_FAC*(0.5*(lo+hi))**2:.4f}")

    # Large-f3 mixed-phoenix fraction vs local Bianchi-I prediction (2/pi)*arcsin(1/(f3*sqrt(LAM_FAC)))
    f3_sweep = [(256, v) for v in [0.55, 0.65, 0.75, 0.80, 0.85, 1.00, 1.25, 1.50, 2.00, 2.50, 4.00]]
    f3_sweep += [(512, v) for v in [0.80, 1.00, 1.50]]
    for N, f3v in f3_sweep:
        d = run_one(f"f3lg_{N}_{f3v}", ["--N", str(N), "--k1", "0.0316", "--f3", f"{f3v:.6g}", "--rel_expand_stop", "0.8"])
        arg = 1.0 / (f3v * math.sqrt(LAM_FAC))
        pred_frac = 1.0 if arg >= 1.0 else (2.0 / math.pi) * math.asin(arg)
        rows.append({"kind": "F3_large_f3_frac", "N": N, "f3_val": f3v, "s_i_max": LAM_FAC * f3v * f3v,
                     "outcome": d["outcome"], "stop_reason": d["stop_reason"],
                     "n_bounced_now": d["n_bounced_now"], "n_ever_bounced": d["n_ever_bounced"],
                     "bounced_frac": d["bounced_frac"], "analytic_local_frac": pred_frac,
                     "last_Hn": d["max_H_adm_norm"], "max_H0_norm": d["max_H0_norm"],
                     "max_ko_cfl": d["max_ko_cfl"]})
        print(f"F3_large N={N} f3={f3v:.2f} (s_i={LAM_FAC*f3v*f3v:.3f}): {d['outcome']:15s} bf={d['bounced_frac']:.3f} ne/N={d['n_ever_bounced']/N:.3f} pred={pred_frac:.3f} Hn={d['max_H_adm_norm']:.2e}")

    # 2. F1 sub-Hubble shear check at rel_expand_stop=0.15
    Ec0 = ekpx_Ec0()
    for sr in [0.55, 0.85, 1.05, 1.20]:
        s_sh = math.sqrt(2.0 * sr * Ec0 / LAM_FAC)
        wl = WORK / f"_fu_wl_f1_{sr}.csv"
        d = run_one(f"f1_{sr}", ["--N", "256", "--k1", "0.80", "--f1", "0.03",
                                 "--s_shear", f"{s_sh:.14g}", "--rel_expand_stop", "0.15"], wl=wl)
        wrows = list(csv.DictReader(open(wl)))
        s1 = [float(r["sig_s1"]) for r in wrows]
        pk = [float(r["sig_pk"]) for r in wrows]
        rows.append({"kind": "F1_rel015", "N": 256, "sig_r_bg": sr, "outcome": d["outcome"],
                     "n_bounced_now": d["n_bounced_now"], "n_ever_bounced": d["n_ever_bounced"],
                     "sig_s1_mean": sum(s1) / len(s1), "sig_s1_max": max(s1),
                     "sig_pk_mean": sum(pk) / len(pk), "sig_pk_max": max(pk),
                     "first_tb": d["first_tb"], "last_tb": d["last_tb"],
                     "H_min": d["H_min_glob"], "last_Hn": d["max_H_adm_norm"]})
        print(f"F1 rel=0.15 sr={sr:.2f}: nb={d['n_bounced_now']}/256 ne={d['n_ever_bounced']}/256 s1_mean={sum(s1)/len(s1):.3f} s1_max={max(s1):.3f}")

    # 3. F3_flagship_phoenix censoring check
    s025 = math.sqrt(2.0 * 0.25 * Ec0 / LAM_FAC)
    for rel in [0.8, 1.5, 2.5, 4.0]:
        wl = WORK / f"_fu_wl_ph_{rel}.csv"
        d = run_one(f"ph_{rel}", ["--N", "256", "--k1", "0.0316", "--s_shear", f"{s025:.14g}",
                                  "--f2", "0.008", "--rel_expand_stop", str(rel)], wl=wl)
        wrows = list(csv.DictReader(open(wl)))
        exp = [r for r in wrows if int(r["bounced_end"]) == 1]
        trn = [r for r in wrows if int(r["bounced_end"]) == 0 and float(r["t_bounce"]) > 0]
        nev = [r for r in wrows if float(r["t_bounce"]) < 0]
        rows.append({"kind": "phoenix_censoring", "N": 256, "rel_expand_stop": rel,
                     "t_end": d["t_end"], "n_expand": len(exp), "n_turnaround": len(trn), "n_never": len(nev),
                     "s1_ever_max": max(float(r["sig_s1"]) for r in wrows if float(r["t_bounce"]) > 0 and int(r["has_s1"])),
                     "s1_nev_min": min((float(r["sig_s1"]) for r in nev if int(r["has_s1"])), default=""),
                     "pk_ever_max": max(float(r["sig_pk"]) for r in wrows if float(r["t_bounce"]) > 0),
                     "pk_nev_min": min((float(r["sig_pk"]) for r in nev), default=""),
                     "H_min": d["H_min_glob"], "last_Hn": d["max_H_adm_norm"], "stop_reason": d["stop_reason"]})
        print(f"phoenix rel={rel}: t={d['t_end']:.1f} exp={len(exp)} trn={len(trn)} nev={len(nev)} Hmin={d['H_min_glob']:.1f}")

    write_csv(ROOT / "probe_G_followup.csv", rows)
    print(f"Wrote {len(rows)} rows -> {ROOT / 'probe_G_followup.csv'}")


if __name__ == "__main__":
    main()
