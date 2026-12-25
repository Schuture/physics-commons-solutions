#!/usr/bin/env python3
"""
Stage 1 (N=288, 1 CPU core): Establish exact 77 K Gibbs free-energy curves
G_FL(P), G_harm(P), G_qharm(P), ZPE(P), S_vib(P) for:
  - Ih (crystalline reference)
  - aLDA (annealed LDA, T_ann=165 K, 80 ps, verify f_ice < 0.08)
  - eHDA_045 (aLDA -> 1.5 GPa -> 0.45 GPa annealed at 145 K, 80 ps)
  - eHDA_020 (aLDA -> 1.5 GPa -> 0.20 GPa annealed at 135 K, 80 ps)
  - uHDA (aLDA -> 1.5 GPa unannealed)
  - MDA_rest (sheared aLDA at gdot=5e-3 ps^-1, gtot=4.0, rested 120 ps at P)
across P = [0.0001, 0.15, 0.25, 0.35, 0.45, 0.60, 0.80] GPa.
"""
import json, math, os, re, struct, subprocess, time
import numpy as np
from scipy.linalg import eigvalsh

os.environ["OMP_NUM_THREADS"] = "1"
WORK = os.path.abspath(".tmp/mda-ice/stage1")
os.makedirs(WORK, exist_ok=True)
BIN = os.path.abspath(".tmp/mda-ice/mlbop_mda")
DATA_OUT = os.path.abspath("submission/PC-007424/data")
os.makedirs(DATA_OUT, exist_ok=True)

KB_EV = 8.617333262145e-5
HBAR = 6.582119569e-4
EV_KJ = 96.4853321233
M_H2O = 18.01528
ACC = 9648.533212331
GPA_EVA3 = 1.0 / 160.21766208
R_KJ = 8.314462618e-3

def run_cmd(args):
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, check=True)
    line = p.stdout.strip().splitlines()[-1]
    print(line, flush=True)
    return line

def parse_kv(line):
    d = {}
    for tok in re.findall(r'([A-Za-z0-9_]+)=([-+0-9.eE]+)', line):
        d[tok[0]] = float(tok[1])
    return d

def hess_thermo(hess_path, T=77.0, P=0.0001):
    with open(hess_path, "rb") as f:
        N, dim = struct.unpack("ii", f.read(8))
        vol, pe = struct.unpack("dd", f.read(16))
        H = np.frombuffer(f.read(), dtype=np.float64).reshape(dim, dim)
    ev = eigvalsh(H)
    n_neg = int(np.sum(ev[3:] < -1e-6))
    pos = np.maximum(ev[3:], 1e-10)
    om = np.sqrt(pos * ACC / M_H2O)
    kBT = KB_EV * T
    Lam2 = 2.0 * math.pi * HBAR * HBAR * ACC / (M_H2O * KB_EV * T)
    Lam = math.sqrt(Lam2)
    x = HBAR * om / kBT
    pv = P * GPA_EVA3 * vol * EV_KJ / N
    F_h = (pe + kBT * np.sum(np.log(x)) - kBT * math.log(vol * (N ** 1.5) / (Lam ** 3))) * EV_KJ / N
    F_qh = (pe + np.sum(0.5 * HBAR * om + kBT * np.log1p(-np.exp(-x))) - kBT * math.log(vol * (N ** 1.5) / (Lam ** 3))) * EV_KJ / N
    zpe = 0.5 * np.sum(HBAR * om) * EV_KJ / N
    U_is = pe * EV_KJ / N
    # Vibrational entropies (J / mol / K)
    Sv_cl = (U_is + (3.0 * (N - 1) / N) * R_KJ * T - F_h) * 1000.0 / T
    Sv_q = float(np.sum(x / np.expm1(np.minimum(x, 500.0)) - np.log1p(-np.exp(-x)))) * 8.314462618 / N
    os.remove(hess_path) # keep scratch clean
    return {
        "n_neg": n_neg, "G_harm": float(F_h + pv), "G_qharm": float(F_qh + pv),
        "F_harm": float(F_h), "F_qharm": float(F_qh), "ZPE": float(zpe),
        "Sv_cl": float(Sv_cl), "Sv_q": float(Sv_q),
        "w_min_cm1": float(om[0] * 5.308837), "w_med_cm1": float(np.median(om) * 5.308837),
        "w_max_cm1": float(om[-1] * 5.308837),
    }

def eval_point(cfg, P, tag):
    hp = os.path.join(WORK, f"{tag}.hess")
    line = run_cmd([
        "--mode", "eval_gibbs", "--in", cfg, "--T", 77.0, "--P", P,
        "--nptps", 15.0, "--eqst", 600, "--prodst", 1600, "--kein", 25.0,
        "--seed", 42, "--hess", hp
    ])
    rec = parse_kv(line)
    rec.update(hess_thermo(hp, 77.0, P))
    rec["P"] = P
    rec["tag"] = tag
    return rec

def main():
    t0 = time.time()
    out = {"N": 288, "T": 77.0, "curves": {}}
    P_up = [0.0001, 0.15, 0.25, 0.35, 0.45, 0.60, 0.80]

    # 1. Prepare initial references at 0.1 MPa (aLDA, Ih) and 0.45 / 0.20 / 0.80 GPa (eHDA, uHDA)
    print("=== 1. Preparing Ih, aLDA (165 K), uHDA, eHDA_045, eHDA_020 ===", flush=True)
    c_ih0 = os.path.join(WORK, "ih_0.cfg")
    run_cmd(["--mode", "prep_ih", "--nx", 4, "--ny", 3, "--nz", 3, "--T", 77.0, "--P", 0.0001, "--ps", 20.0, "--seed", 11, "--out", c_ih0])

    c_lda0 = os.path.join(WORK, "alda_0.cfg")
    run_cmd(["--mode", "prep_alda", "--nx", 4, "--ny", 3, "--nz", 3, "--Tann", 165.0, "--annps", 80.0, "--coolps", 60.0, "--P", 0.0001, "--seed", 22, "--out", c_lda0])

    c_uhda8 = os.path.join(WORK, "uhda_0.8.cfg")
    run_cmd(["--mode", "prep_hda", "--in", c_lda0, "--Pmax", 1.5, "--Tann", 0.0, "--P", 0.80, "--seed", 33, "--out", c_uhda8])

    c_ehda45_8 = os.path.join(WORK, "ehda45_0.8.cfg")
    run_cmd(["--mode", "prep_hda", "--in", c_lda0, "--Pmax", 1.5, "--Tann", 145.0, "--Pann", 0.45, "--annps", 80.0, "--P", 0.80, "--seed", 44, "--out", c_ehda45_8])

    c_ehda20_8 = os.path.join(WORK, "ehda20_0.8.cfg")
    run_cmd(["--mode", "prep_hda", "--in", c_lda0, "--Pmax", 1.5, "--Tann", 135.0, "--Pann", 0.20, "--annps", 80.0, "--P", 0.80, "--seed", 55, "--out", c_ehda20_8])

    # 2. Sweep P for Ih, aLDA (up), uHDA (down), eHDA_045 (down), eHDA_020 (down)
    def sweep_chain(name, start_cfg, P_list, ramp_ps=25.0, eq_ps=15.0):
        print(f"\n=== Sweeping {name} ===", flush=True)
        cur_cfg = start_cfg
        cur_P = P_list[0]
        rows = []
        for i, P in enumerate(P_list):
            if i == 0:
                cfg_p = cur_cfg
            else:
                cfg_p = os.path.join(WORK, f"{name}_{P:.4f}.cfg")
                run_cmd(["--mode", "ramp_p", "--in", cur_cfg, "--P0", cur_P, "--P1", P, "--T", 77.0, "--rampps", ramp_ps, "--eqps", eq_ps, "--seed", 100 + i, "--out", cfg_p])
            rec = eval_point(cfg_p, P, f"{name}_{P:.4f}")
            rows.append(rec)
            cur_cfg, cur_P = cfg_p, P
            out["curves"][name] = rows
            with open(os.path.join(DATA_OUT, "stage1_n288.json"), "w") as f:
                json.dump(out, f, indent=2)
        return rows

    sweep_chain("Ih", c_ih0, P_up)
    sweep_chain("aLDA", c_lda0, P_up)
    P_dn = list(reversed(P_up))
    sweep_chain("uHDA", c_uhda8, P_dn)
    sweep_chain("eHDA_045", c_ehda45_8, P_dn)
    sweep_chain("eHDA_020", c_ehda20_8, P_dn)

    # 3. Direct sheared-then-rested MDA at key pressures (especially around LDA-HDA crossover!)
    print("\n=== Preparing & evaluating MDA_rest (sheared aLDA, gdot=5e-3, gtot=4.0, rest=120 ps) ===", flush=True)
    mda_rows = []
    for P in [0.0001, 0.15, 0.25, 0.35, 0.45, 0.60]:
        start_c = c_lda0 if P == 0.0001 else os.path.join(WORK, f"aLDA_{P:.4f}.cfg")
        out_c = os.path.join(WORK, f"MDA_{P:.4f}.cfg")
        run_cmd([
            "--mode", "shear_rest", "--in", start_c, "--P", P, "--T", 77.0,
            "--gdot", 5e-3, "--gtot", 4.0, "--restps", 120.0, "--seed", 300 + int(P * 100),
            "--out", out_c
        ])
        rec = eval_point(out_c, P, f"MDA_{P:.4f}")
        mda_rows.append(rec)
        out["curves"]["MDA_rest"] = mda_rows
        with open(os.path.join(DATA_OUT, "stage1_n288.json"), "w") as f:
            json.dump(out, f, indent=2)

    out["runtime_sec"] = time.time() - t0
    with open(os.path.join(DATA_OUT, "stage1_n288.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE stage1 in {out['runtime_sec']:.1f} s", flush=True)

if __name__ == "__main__":
    main()
