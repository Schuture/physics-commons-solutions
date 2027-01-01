#!/usr/bin/env python3
"""Stage 2B (continued): Lighter envelopes (n_env=3e11, 1e11), extended 0.50 kyr matched-leakage
runs, 72x28 resolution checks, hollow-sheath snapshot, and unified summary CSV builder."""
import subprocess, csv, os, time
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
os.makedirs(DATA, exist_ok=True)
ENV = dict(os.environ)
ENV.setdefault("OMP_NUM_THREADS", "2")
RHD = os.path.join(BASE, "rhd2d")

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try: d[k] = float(v)
            except ValueError: d[k] = v
    return d

def run_rhd(args):
    p = subprocess.run([RHD] + args, env=ENV, capture_output=True, text=True, check=True)
    return parse_kv(p.stdout.strip())

def summarize_ts(ts_path):
    d = np.loadtxt(ts_path, delimiter=",", skiprows=1)
    t = d[:, 0]; Rp = d[:, 1]; R15 = d[:, 2]; Req = d[:, 3]
    N_p = d[:, 4]; Mdot = d[:, 5]; MFp = d[:, 7]; fbrk = d[:, 8]
    def avg_win(t0, t1):
        m = (t >= t0 - 1e-6) & (t <= t1 + 1e-6)
        if np.sum(m) < 2: return float(Mdot[-1])
        return float(np.trapz(Mdot[m], t[m]) / (t[m][-1] - t[m][0]))
    idx = np.where(Rp >= 250.0)[0]
    tbrk = float(t[idx[0]]) if len(idx) else -1.0
    return {
        "t_end_kyr": float(t[-1]),
        "R_p_au": float(Rp[-1]),
        "R_15_au": float(R15[-1]),
        "R_eq_au": float(Req[-1]),
        "f_brk_end": float(fbrk[-1]),
        "f_brk_max": float(np.max(fbrk)),
        "t_break_kyr": tbrk,
        "N_HI_pole": float(N_p[-1]),
        "MF_pole": float(MFp[-1]),
        "Mdot_avg_0_025": avg_win(0.0, min(0.25, float(t[-1]))),
        "Mdot_avg_025_050": avg_win(0.25, float(t[-1])) if float(t[-1]) > 0.30 else float("nan"),
        "Mdot_end": float(Mdot[-1]),
    }

# Full catalog of extended (0.50 kyr), 72x28 resolution, and 0.25 kyr reference runs
RUNS = [
    # (case, Nr, Nt, tend, n_mid, n_env, lya_lbl, extra_args, ts_name, note)
    # --- Dense n_env = 1e12 (0.25 kyr fastjet controls) ---
    ("ne1e12_fastjet",       48, 20, 0.25, "1e13", "1e12", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e12_fastjet.csv", "trapped_ram_crushed"),
    ("ne1e12_fastjet_lya",   48, 20, 0.25, "1e13", "1e12", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e12_fastjet_lya.csv", "trapped_ram_crushed"),
    # --- Intermediate n_env = 3e11 (0.50 kyr extended + 72x28 EUV + 0.25 kyr controls) ---
    ("ne3e11_euv_050",       48, 20, 0.50, "3e12", "3e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","0"], "rhd_ne3e11_euv_050.csv", "trapped_to_050kyr"),
    ("ne3e11_euv_72x28_050", 72, 28, 0.50, "3e12", "3e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","0"], "rhd_ne3e11_euv_72x28_050.csv", "trapped_72x28_to_050kyr"),
    ("ne3e11_lya_l05_050",   48, 20, 0.50, "3e12", "3e11", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","0"], "rhd_ne3e11_lya_l05_050.csv", "pole_trapped_offaxis_brk"),
    ("ne3e11_lya_l10_050",   48, 20, 0.50, "3e12", "3e11", "cal_leak1.0", ["--euv","1","--lya_mode","2","--lya_leak","1.0","--jet_mdot","0"], "rhd_ne3e11_lya_l10_050.csv", "pole_brk_031kyr"),
    ("ne3e11_lya_f50_025",   48, 20, 0.25, "3e12", "3e11", "fixed50",     ["--euv","1","--lya_mode","1","--lya_MF","50","--jet_mdot","0"], "rhd_ne3e11_lya_f50.csv", "premature_pole_brk_0044kyr"),
    ("ne3e11_fastjet_025",   48, 20, 0.25, "3e12", "3e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne3e11_fastjet.csv", "trapped_shocked_pileup"),
    ("ne3e11_fastjet_l05_025",48,20, 0.25, "3e12", "3e11", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne3e11_fastjet_lya.csv", "pole_trapped_offaxis_020"),
    # --- Marginal n_env = 1e11 (full 0.50 kyr matched-leakage suite + 72x28 resolution suite) ---
    ("ne1e11_euv_050",       48, 20, 0.50, "1e12", "1e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","0"], "rhd_ne1e11_euv_050.csv", "euv_breaks_out_026kyr"),
    ("ne1e11_euv_72x28_050", 72, 28, 0.50, "1e12", "1e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","0"], "rhd_ne1e11_euv_72x28_050.csv", "euv_breaks_out_024kyr_72x28"),
    ("ne1e11_lya_l05_050",   48, 20, 0.50, "1e12", "1e11", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","0"], "rhd_ne1e11_lya_l05_050.csv", "early_brk_eq_rebound"),
    ("ne1e11_lya_l05_72x28_050",72,28,0.50,"1e12", "1e11", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","0"], "rhd_ne1e11_lya_l05_72x28_050.csv", "early_brk_eq_rebound_72x28"),
    ("ne1e11_lya_l10_050",   48, 20, 0.50, "1e12", "1e11", "cal_leak1.0", ["--euv","1","--lya_mode","2","--lya_leak","1.0","--jet_mdot","0"], "rhd_ne1e11_lya_l10_050.csv", "early_brk_eq_rebound"),
    ("ne1e11_lya_l10_72x28_050",72,28,0.50,"1e12", "1e11", "cal_leak1.0", ["--euv","1","--lya_mode","2","--lya_leak","1.0","--jet_mdot","0"], "rhd_ne1e11_lya_l10_72x28_050.csv", "early_brk_eq_rebound_72x28"),
    ("ne1e11_lya_f50_025",   48, 20, 0.25, "1e12", "1e11", "fixed50",     ["--euv","1","--lya_mode","1","--lya_MF","50","--jet_mdot","0"], "rhd_ne1e11_lya_f50.csv", "false_equatorial_blowout"),
    ("ne1e11_jet3e5_v400_025",48,20, 0.25, "1e12", "1e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","3e-5","--jet_v","400"], "rhd_ne1e11_jet3e5.csv", "core_self_trapped_sheath_500au"),
    ("ne1e11_fastjet_050",   48, 20, 0.50, "1e12", "1e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e11_fastjet_050.csv", "tenuous_jet_oscillatory_acc"),
    ("ne1e11_fastjet_72x28_035",72,28,0.35,"1e12", "1e11", "off",         ["--euv","1","--lya_mode","0","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e11_fastjet_72x28_035.csv", "tenuous_jet_72x28"),
    ("ne1e11_fastjet_l05_050",48,20, 0.50, "1e12", "1e11", "cal_leak0.5", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e11_fastjet_l05_050.csv", "synergy_sustained_suppression"),
    ("ne1e11_fastjet_l05_72x28_025",72,28,0.25,"1e12","1e11","cal_leak0.5",["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e11_fastjet_l05_72x28_025.csv", "synergy_72x28_check"),
    ("ne1e11_fastjet_l10_050",48,20, 0.50, "1e12", "1e11", "cal_leak1.0", ["--euv","1","--lya_mode","2","--lya_leak","1.0","--jet_mdot","1e-5","--jet_v","1000"], "rhd_ne1e11_fastjet_l10_050.csv", "synergy_sustained_matched_l10"),
]

if __name__ == "__main__":
    t0 = time.time()
    print("=== Stage 2B (continued): Hollow-sheath snapshot & extended/resolution n_env suite ===", flush=True)
    # 1. Hollow-sheath 2D snapshot at n_env = 1e12
    run_rhd(["--mode", "disk", "--Nr", "48", "--Nt", "20", "--r_in_au", "2.0", "--r_out_au", "500",
             "--t_end_kyr", "0.25", "--M_star", "60", "--n_mid_1au", "1e13", "--n_env_1au", "1e12",
             "--eps_ff", "0.5", "--euv", "1", "--lya_mode", "0", "--jet_mdot", "3e-4", "--jet_v", "400",
             "--max_steps", "600000", "--dump_final", os.path.join(DATA, "snap_jet3e4.csv")])

    rows = []
    for case, Nr, Nt, tend, nmid, nenv, lya_lbl, extra, ts_name, note in RUNS:
        ts_path = os.path.join(DATA, ts_name)
        args = ["--mode", "disk", "--Nr", str(Nr), "--Nt", str(Nt), "--r_in_au", "2.0",
                "--r_out_au", "500", "--t_end_kyr", str(tend), "--M_star", "60",
                "--n_mid_1au", nmid, "--n_env_1au", nenv, "--eps_ff", "0.5",
                "--T_neut", "1000", "--T_HII", "15000", "--fH2", "1e-5",
                "--max_steps", "4000000", "--dump_ts", ts_path] + extra
        r = run_rhd(args)
        ts = summarize_ts(ts_path)
        row = {
            "case": case, "Nr": Nr, "Nt": Nt, "t_end_kyr": tend,
            "n_env_1au": float(nenv), "n_mid_1au": float(nmid), "lya": lya_lbl,
            "jet_mdot": r["jet_mdot"], "jet_v_kms": r["jet_v"],
            "R_p_au": ts["R_p_au"], "R_15_au": ts["R_15_au"], "R_eq_au": ts["R_eq_au"],
            "f_brk_end": ts["f_brk_end"], "f_brk_max": ts["f_brk_max"],
            "t_break_kyr": r["t_break_kyr"], "N_HI_pole": r["N_HI_pole"],
            "MF_pole": r["MF_pole"], "M_acc_msun": r["M_acc_msun"],
            "Mdot_avg_0_025": ts["Mdot_avg_0_025"], "Mdot_avg_025_050": ts["Mdot_avg_025_050"],
            "Mdot_end": r["Mdot_final"], "note": note,
        }
        rows.append(row)
        print(f"  {case:28s}: tbrk={row['t_break_kyr']:6.4f} Rp={row['R_p_au']:5.1f} Macc={row['M_acc_msun']:.5f} Mdot={row['Mdot_end']:.2e} ({r['dt_s']:.1f}s)", flush=True)

    out_csv = os.path.join(DATA, "rhd_nenv_scan.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"Saved {len(rows)} rows to {out_csv} in {time.time()-t0:.1f}s", flush=True)
