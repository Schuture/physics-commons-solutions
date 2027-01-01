#!/usr/bin/env python3
"""Stage 2B (fixed: unbound jet v_jet=400 km/s > v_esc(2 au)=231 km/s, plus bound 100 km/s control!)."""
import subprocess, csv, os, time

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
os.makedirs(DATA, exist_ok=True)
ENV = dict(os.environ)
ENV.setdefault("OMP_NUM_THREADS", "2")
RHD = os.path.join(BASE, "rhd2d")

def run(cmd):
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True, check=True)
    return p.stdout.strip()

def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try: d[k] = float(v)
            except ValueError: d[k] = v
    return d

def write_csv(path, rows):
    if not rows: return
    keys = []
    for r in rows:
        for k in r.keys():
            if k not in keys: keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader(); w.writerows(rows)

t0 = time.time()
rows = []

print("=== 1. Spitzer D-type Convergence (Nr=40, 80, 160) ===")
for Nr in [40, 80, 160]:
    ts_path = os.path.join(DATA, f"spitzer_Nr{Nr}.csv")
    out = run([RHD, "--mode", "spitzer", "--Nr", str(Nr), "--Nt", "4",
               "--t_end_kyr", "50.0", "--spitzer_n0", "1e4", "--Q_lyc", "1e49",
               "--T_neut", "1000", "--T_HII", "15000", "--dump_ts", ts_path])
    r = parse_kv(out); r["case"] = f"spitzer_Nr{Nr}"; rows.append(r)
    print(f"  Spitzer Nr={Nr}: R_ion={r['R_ion_pole']:.4f} pc ({r['dt_s']:.2f}s)")

print("=== 2. Trapped-HII Pop III Disk Controls (M*=60, n_mid=1e13, n_env=1e12, r=[2,500] au, 0.25 kyr) ===")
# Note: v_esc(2 au, 60 Msun) = 230.6 km/s. Unbound jet uses v_jet=400 km/s (1.73 v_esc),
# consistent with 2602.02953's v_jet = 0.3 v_K(R_*); bound control uses v_jet=100 km/s (0.43 v_esc).
base_args = ["--mode", "disk", "--Nr", "48", "--Nt", "20", "--r_in_au", "2.0",
             "--r_out_au", "500", "--t_end_kyr", "0.25", "--M_star", "60",
             "--n_mid_1au", "1e13", "--n_env_1au", "1e12", "--eps_ff", "0.5",
             "--T_neut", "1000", "--T_HII", "15000", "--fH2", "1e-5",
             "--max_steps", "600000"]

cases_60 = [
    ("no_fb",             ["--euv","0","--lya_mode","0","--jet_mdot","0"]),
    ("euv_only",          ["--euv","1","--lya_mode","0","--jet_mdot","0"]),
    ("lya_fixed50",       ["--euv","1","--lya_mode","1","--lya_MF","50","--jet_mdot","0"]),
    ("lya_2a_cal_leak1",  ["--euv","1","--lya_mode","2","--lya_leak","1.0","--jet_mdot","0"]),
    ("lya_2a_cal_leak05", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","0"]),
    # Bound jet failure control (v_jet=100 < v_esc=231 km/s)
    ("jet_1e-4_v100_bnd", ["--euv","1","--lya_mode","0","--jet_mdot","1e-4","--jet_v","100"]),
    # Unbound jet sweep (v_jet=400 > v_esc=231 km/s) WITHOUT LyA
    ("jet_3e-6_v400",     ["--euv","1","--lya_mode","0","--jet_mdot","3e-6","--jet_v","400"]),
    ("jet_1e-5_v400",     ["--euv","1","--lya_mode","0","--jet_mdot","1e-5","--jet_v","400"]),
    ("jet_3e-5_v400",     ["--euv","1","--lya_mode","0","--jet_mdot","3e-5","--jet_v","400"]),
    ("jet_1e-4_v400",     ["--euv","1","--lya_mode","0","--jet_mdot","1e-4","--jet_v","400"]),
    ("jet_3e-4_v400",     ["--euv","1","--lya_mode","0","--jet_mdot","3e-4","--jet_v","400"]),
    # Unbound jet sweep WITH 2A-calibrated LyA (leak=0.5)
    ("jet_3e-6_v400_lya", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","3e-6","--jet_v","400"]),
    ("jet_1e-5_v400_lya", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-5","--jet_v","400"]),
    ("jet_3e-5_v400_lya", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","3e-5","--jet_v","400"]),
    ("jet_1e-4_v400_lya", ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","1e-4","--jet_v","400"]),
    # Jet-only (EUV OFF) control
    ("jet_3e-5_no_euv",   ["--euv","0","--lya_mode","0","--jet_mdot","3e-5","--jet_v","400"]),
    # Naive fixed MF=50 synergy comparison
    ("jet_1e-5_lya_f50",  ["--euv","1","--lya_mode","1","--lya_MF","50","--jet_mdot","1e-5","--jet_v","400"]),
]
for name, extra in cases_60:
    ts = os.path.join(DATA, f"rhd_M60_{name}.csv")
    out = run([RHD] + base_args + ["--dump_ts", ts] + extra)
    r = parse_kv(out); r["case"] = f"M60_{name}"; rows.append(r)
    print(f"  {name:18s}: t={r['t_kyr']:.3f} R_p={r['R_ion_pole']:6.2f} max={r['max_R_ion_pole']:6.2f} tbrk={r['t_break_kyr']:6.3f} Np={r['N_HI_pole']:.2e} Macc={r['M_acc_msun']:.4f} Mdot={r['Mdot_final']:.2e} ({r['dt_s']:.1f}s)")

print("=== 3. Grid & r_in Convergence (euv_only vs jet_3e-5_v400_lya) ===")
for tag, extra in [
    ("euv_only",       ["--euv","1","--lya_mode","0","--jet_mdot","0"]),
    ("jet_3e-5_v400",  ["--euv","1","--lya_mode","2","--lya_leak","0.5","--jet_mdot","3e-5","--jet_v","400"]),
]:
    for Nr, Nt, rin in [(36,16,2.0), (48,20,2.0), (72,28,2.0), (48,20,1.0), (48,20,4.0)]:
        out = run([RHD, "--mode", "disk", "--Nr", str(Nr), "--Nt", str(Nt), "--r_in_au", str(rin),
                   "--r_out_au", "500", "--t_end_kyr", "0.25", "--M_star", "60",
                   "--n_mid_1au", "1e13", "--n_env_1au", "1e12", "--eps_ff", "0.5",
                   "--T_neut", "1000", "--T_HII", "15000", "--fH2", "1e-5",
                   "--max_steps", "1000000"] + extra)
        r = parse_kv(out); r["case"] = f"conv_{tag}_{Nr}x{Nt}_rin{rin}"; rows.append(r)
        print(f"  CONV {tag:14s} {Nr}x{Nt} rin={rin}: t={r['t_kyr']:.3f} R_p={r['R_ion_pole']:6.2f} tbrk={r['t_break_kyr']:6.3f} Np={r['N_HI_pole']:.2e} Macc={r['M_acc_msun']:.4f} ({r['dt_s']:.1f}s)")

write_csv(os.path.join(DATA, "rhd_2b_summary.csv"), rows)
print(f"=== ALL STAGE 2B COMPLETE in {time.time()-t0:.1f}s ===")
