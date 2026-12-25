#!/usr/bin/env python3
"""Fast convergence & hot-vs-cold check for PC-004476 (runs in ~90s)."""
import csv, json, math, os, re, subprocess
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "mol_flip_mc")
OUT = os.path.join(HERE, "data")
TMP = os.path.join(OUT, "_work")
os.makedirs(TMP, exist_ok=True)

def run_mc(args):
    out = subprocess.check_output(f"{BIN} {args}", shell=True, text=True, timeout=120)
    d = {}
    for line in out.splitlines():
        if line.startswith("SUMMARY "):
            for m in re.finditer(r"(?:^|\s)([A-Za-z0-9_]+)=([^\s]+)", line[8:]):
                k, v = m.group(1), m.group(2)
                try: d[k] = float(v)
                except ValueError: d[k] = v
    return d

def interp_tau(dyn_csv, col, thresh=math.e ** -1):
    rows = list(csv.DictReader(open(dyn_csv)))
    for i in range(1, len(rows)):
        y0, y1 = float(rows[i-1][col]), float(rows[i][col])
        if y0 >= thresh and y1 < thresh:
            t0, t1 = float(rows[i-1]["lag"]), float(rows[i]["lag"])
            if y0 != y1:
                return math.exp(math.log(t0) + (y0 - thresh)/(y0 - y1)*(math.log(t1) - math.log(t0))), False, float(rows[-1][col])
            return t0, False, float(rows[-1][col])
    return float(rows[-1]["lag"]), True, float(rows[-1][col])

tet_base = "--model tetra --rho 1.20 --bond_d 0.95 --sigma 0.90,0.97,1.03,1.10 --q_atom 7.0 --q_cm 4.5 --delta_r 0.08 --delta_rot 0.20"
conv = {"finite_size": [], "p_flip_robustness": [], "envelope_matching": [], "hot_vs_cold_tetra": {}}

# 1. 2x larger system size: tetra M=128 (N=512) at T=1.4 (and tri_flex M=160, diatomic M=250 at T=1.3)
for lbl, cmd in [
    ("tetra_M128_local", f"{tet_base} --M 128 --T 1.4 --flip_group A4 --p_flip 0.0 --eq 1000 --prod 3500 --sample 250 --seed 501 --dyn --hot_T 4.0 --pre_hot 300"),
    ("tetra_M128_A4",    f"{tet_base} --M 128 --T 1.4 --flip_group A4 --p_flip 0.2 --eq 1000 --prod 3500 --sample 250 --seed 501 --dyn --hot_T 4.0 --pre_hot 300"),
    ("tri_M160_local",   "--model tri_flex --M 160 --rho 1.20 --T 1.3 --sigma 0.90,1.00,1.10 --l0 0.98,0.90 --kb 100,140 --k_theta 30 --theta0_deg 65 --intra_wca 1 --p_flip 0.0 --q_atom 7.4 --q_cm 5.1 --delta_r 0.10 --eq 1000 --prod 3500 --sample 250 --seed 503 --dyn --hot_T 4.0 --pre_hot 300"),
    ("tri_M160_affine",  "--model tri_flex --M 160 --rho 1.20 --T 1.3 --sigma 0.90,1.00,1.10 --l0 0.98,0.90 --kb 100,140 --k_theta 30 --theta0_deg 65 --intra_wca 1 --tri_mode affine --p_flip 0.2 --q_atom 7.4 --q_cm 5.1 --delta_r 0.10 --eq 1000 --prod 3500 --sample 250 --seed 503 --dyn --hot_T 4.0 --pre_hot 300"),
]:
    pref = os.path.join(TMP, f"fs_{lbl}")
    d = run_mc(f"{cmd} --out {pref}")
    d["label"] = lbl
    d["tau_a"], d["cens_a"], d["end_a"] = interp_tau(pref + ".dyn.csv", "Fs_atom")
    d["tau_cm"], d["cens_cm"], d["end_cm"] = interp_tau(pref + ".dyn.csv", "Fs_cm")
    d["tau_c2"], d["cens_c2"], d["end_c2"] = interp_tau(pref + ".dyn.csv", "C2")
    conv["finite_size"].append(d)
    print(f"FS {lbl:18s}: u={d['u']:.4f} P={d['P']:.2f} Q6={d['Q6']:.3f} fR={d['fR']:.4f} af={d['acc_flip']:.4f} ta={d['tau_a']:.0f}{'*' if d['cens_a'] else ''} end_a={d['end_a']:.3f} t={d['wall_prod']:.1f}s", flush=True)

# 2. Envelope-matching demonstration (tri_flex rho=1.0, T=0.8)
for lbl, l0 in [("matched_0.95_0.80", "0.95,0.80"), ("mismatched_0.80_0.95", "0.80,0.95")]:
    d = run_mc(f"--model tri_flex --M 100 --rho 1.00 --T 0.8 --sigma 0.90,1.00,1.10 --l0 {l0} --kb 100,150 --k_theta 30 --theta0_deg 105 --tri_mode affine --p_flip 0.2 --eq 1000 --prod 3000 --sample 200 --seed 701")
    d["label"] = lbl
    conv["envelope_matching"].append(d)
    print(f"ENV {lbl:22s}: u={d['u']:.4f} P={d['P']:.2f} ra={d['ra']:.4f} rc={d['rc']:.4f} af={d['acc_flip']:.4f}", flush=True)

# 3. Hot vs Cold replica equilibration check (tetra T=1.1, M=64)
cold_pref = os.path.join(TMP, "cold_seed_tet")
cold_prep = run_mc(f"{tet_base} --M 64 --T 0.8 --flip_group A4 --p_flip 0.3 --eq 1500 --prod 3000 --sample 500 --seed 801 --save_final --hot_T 4.0 --pre_hot 300 --out {cold_pref}")
hot_pref = os.path.join(TMP, "hot_seed_tet")
hot_prep = run_mc(f"{tet_base} --M 64 --T 4.0 --flip_group A4 --p_flip 0.2 --eq 400 --prod 400 --sample 200 --seed 802 --save_final --out {hot_pref}")
conv["hot_vs_cold_tetra"]["prep"] = {"cold_T0.8_u": cold_prep["u"], "hot_T4.0_u": hot_prep["u"]}
for start_lbl, cfg in [("hot", hot_pref + ".cfg"), ("cold", cold_pref + ".cfg")]:
    for alg_lbl, pf in [("local", 0.0), ("A4", 0.2)]:
        pref = os.path.join(OUT, f"hvc_tetra_{start_lbl}_{alg_lbl}")
        d = run_mc(f"{tet_base} --M 64 --T 1.1 --flip_group A4 --p_flip {pf} --init_file {cfg} --eq 0 --prod 6000 --sample 250 --seed 810 --dyn --out {pref}")
        ts = list(csv.DictReader(open(pref + ".ts.csv")))
        u_early = float(np.mean([float(r["u"]) for r in ts[:4]]))
        u_late = float(np.mean([float(r["u"]) for r in ts[-8:]]))
        u_late_se = float(np.std([float(r["u"]) for r in ts[-8:]], ddof=1) / math.sqrt(8))
        t_a, c_a, end_a = interp_tau(pref + ".dyn.csv", "Fs_atom")
        t_cm, c_cm, end_cm = interp_tau(pref + ".dyn.csv", "Fs_cm")
        t_c2, c_c2, end_c2 = interp_tau(pref + ".dyn.csv", "C2")
        conv["hot_vs_cold_tetra"][f"{start_lbl}_{alg_lbl}"] = {
            "u_early": u_early, "u_late": u_late, "u_late_se": u_late_se,
            "P": d["P"], "fR": d["fR"], "Q6": d["Q6"], "acc_flip": d["acc_flip"],
            "tau_a": t_a, "cens_a": c_a, "end_a": end_a,
            "tau_cm": t_cm, "cens_cm": c_cm, "end_cm": end_cm,
            "tau_c2": t_c2, "cens_c2": c_c2, "end_c2": end_c2,
            "drift_end": d["drift_end"],
        }
        print(f"HVC {start_lbl:4s} {alg_lbl:5s}: u_early={u_early:.4f} -> u_late={u_late:.4f}+-{u_late_se:.4f} P={d['P']:.2f} fR={d['fR']:.4f} af={d['acc_flip']:.4f} ta={t_a:.0f}{'*' if c_a else ''} end_a={end_a:.3f} end_cm={end_cm:.3f} end_c2={end_c2:.3f}", flush=True)

with open(os.path.join(OUT, "convergence.json"), "w") as f:
    json.dump(conv, f, indent=2)
print("FAST_CONV_DONE", flush=True)
