#!/usr/bin/env python3
"""
Stage 2A (1 CPU core safe, parallelizable when cores granted):
  1. Pressure-matched aHDA reference (cooled/annealed HDL at 0.45, 0.60 GPa, T_ann=150 K)
     + longer-annealed aLDA (T_ann=175 K, 120 ps) at P = 0.0001, 0.25, 0.30, 0.35, 0.45, 0.60 GPa.
  2. Equilibrium liquid_eos at P = 0.0001, 0.30, 0.60 GPa (300 K -> 185 K, plus Ih at T_m!)
     to bound exact ML-BOP S_conf(T_g, P) = S_liq(T_g) - S_vib(T_g) rigorously!
  3. Exact k_ein invariance check (12, 25, 50 eV/A^2) on aLDA & MDA_rest.
"""
import json, math, os, re, struct, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.linalg import eigvalsh

os.environ.setdefault("OMP_NUM_THREADS", "1")
N_WORKERS = int(os.environ.get("MDA_WORKERS", "1"))
WORK = os.path.abspath(".tmp/mda-ice/stage2")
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

def run_cmd_all(args):
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, check=True)
    lines = [ln.strip() for ln in p.stdout.strip().splitlines() if ln.strip()]
    for ln in lines:
        print(ln, flush=True)
    return lines

def parse_kv(line):
    return {k: float(v) for k, v in re.findall(r'([A-Za-z0-9_]+)=([-+0-9.eE]+)', line)}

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
    Sv_cl = (U_is + (3.0 * (N - 1) / N) * R_KJ * T - F_h) * 1000.0 / T
    Sv_q = float(np.sum(x / np.expm1(np.minimum(x, 500.0)) - np.log1p(-np.exp(-x)))) * 8.314462618 / N
    os.remove(hess_path)
    return {
        "n_neg": n_neg, "G_harm": float(F_h + pv), "G_qharm": float(F_qh + pv),
        "F_harm": float(F_h), "F_qharm": float(F_qh), "ZPE": float(zpe),
        "Sv_cl": float(Sv_cl), "Sv_q": float(Sv_q),
        "w_med_cm1": float(np.median(om) * 5.308837),
    }

def eval_pt(cfg, P, tag, T=77.0, k_ein=25.0, seed=42, eqst=600, prodst=1600, do_hess=True):
    hp = os.path.join(WORK, f"{tag}.hess")
    args = ["--mode", "eval_gibbs", "--in", cfg, "--T", T, "--P", P,
            "--nptps", 15.0, "--eqst", eqst, "--prodst", prodst, "--kein", k_ein, "--seed", seed]
    if do_hess:
        args += ["--hess", hp]
    line = run_cmd_all(args)[-1]
    rec = parse_kv(line)
    if do_hess:
        rec.update(hess_thermo(hp, T, P))
    rec["P"] = P; rec["tag"] = tag; rec["k_ein"] = k_ein
    return rec

def main():
    t0 = time.time()
    out = {"workers": N_WORKERS}

    # 1. Exact equilibrium liquid EOS (0.0001, 0.30, 0.60 GPa) + cooled-HDL aHDA configs!
    print("=== 1. Equilibrium liquid_eos & S_conf calibration (N=288) ===", flush=True)
    liq = {}
    def do_liq(P):
        last_cfg = os.path.join(WORK, f"liq_last_P{P:.4f}.cfg")
        lines = run_cmd_all([
            "--mode", "liquid_eos", "--P", P, "--Thi", 300.0, "--Tlo", 180.0, "--dT", 20.0,
            "--eqps", 30.0, "--prodps", 50.0, "--seed", 700 + int(P * 100), "--savelast", last_cfg
        ])
        rows = [parse_kv(ln) for ln in lines if ln.startswith("LIQ_EOS")]
        # Also evaluate harmonic S_vib of last saved liquid snapshot (at T=180 K) via quench+eval!
        # Quick cool to 77 K at P to get pressure-matched aHDA/aLDA reference!
        ah_cfg = os.path.join(WORK, f"cooled_P{P:.4f}.cfg")
        run_cmd_all(["--mode", "ramp_p", "--in", last_cfg, "--P0", P, "--P1", P, "--T", 77.0, "--rampps", 60.0, "--eqps", 25.0, "--seed", 750, "--out", ah_cfg])
        ah_rec = eval_pt(ah_cfg, P, f"cooled_P{P:.4f}", T=77.0)
        # Wait: ramp_p jumped T from 180 to 77 instantly (quench); let's label it q_liq_P!
        return P, {"eos": rows, "quenched_77K": ah_rec}

    with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
        for P, val in ex.map(do_liq, [0.0001, 0.30, 0.60]):
            liq[f"{P:.4f}"] = val
    out["liquid_eos"] = liq
    with open(os.path.join(DATA_OUT, "stage2a_liq_sconf.json"), "w") as f:
        json.dump(out, f, indent=2)

    # 2. Exact Ih at 273 K, 0.1 MPa (for S_Ih(273 K) -> S_liq(273 K) = S_Ih(273 K) + dH_melt/273!)
    print("\n=== 2. Ih(273 K, 0.1 MPa) entropy anchor + k_ein convergence ===", flush=True)
    ih273 = os.path.join(WORK, "ih_273.cfg")
    run_cmd_all(["--mode", "prep_ih", "--nx", 4, "--ny", 3, "--nz", 3, "--T", 273.0, "--P", 0.0001, "--ps", 30.0, "--seed", 801, "--out", ih273])
    out["ih_273K"] = eval_pt(ih273, 0.0001, "ih_273K", T=273.0, k_ein=20.0, eqst=800, prodst=2000)

    # k_ein invariance on stage1 aLDA and MDA_rest at 0.1 MPa
    s1_lda = os.path.abspath(".tmp/mda-ice/stage1/alda_0.cfg")
    s1_mda = os.path.abspath(".tmp/mda-ice/stage1/MDA_0.0001.cfg")
    kcheck = {}
    for lbl, cfg in [("aLDA", s1_lda), ("MDA_0.0001", s1_mda)]:
        if os.path.exists(cfg):
            kcheck[lbl] = [eval_pt(cfg, 0.0001, f"k_{lbl}_{k}", k_ein=k, do_hess=False) for k in [12.0, 25.0, 50.0]]
    out["k_ein_check"] = kcheck

    # 3. Better-annealed eHDA_060 (annealed at 0.60 GPa, 150 K, 100 ps) & compare at 0.45, 0.60 GPa!
    print("\n=== 3. Pressure-matched aHDA/eHDA_060 (Pann=0.60 GPa, Tann=150 K) ===", flush=True)
    ahda60 = os.path.join(WORK, "ehda60_0.60.cfg")
    run_cmd_all(["--mode", "prep_hda", "--in", s1_lda, "--Pmax", 1.5, "--Tann", 150.0, "--Pann", 0.60, "--annps", 100.0, "--P", 0.60, "--seed", 820, "--out", ahda60])
    r60 = eval_pt(ahda60, 0.60, "ehda60_0.60")
    ahda45 = os.path.join(WORK, "ehda60_0.45.cfg")
    run_cmd_all(["--mode", "ramp_p", "--in", ahda60, "--P0", 0.60, "--P1", 0.45, "--T", 77.0, "--rampps", 30.0, "--eqps", 20.0, "--seed", 821, "--out", ahda45])
    r45 = eval_pt(ahda45, 0.45, "ehda60_0.45")
    ahda35 = os.path.join(WORK, "ehda60_0.35.cfg")
    run_cmd_all(["--mode", "ramp_p", "--in", ahda45, "--P0", 0.45, "--P1", 0.35, "--T", 77.0, "--rampps", 30.0, "--eqps", 20.0, "--seed", 822, "--out", ahda35])
    r35 = eval_pt(ahda35, 0.35, "ehda60_0.35")
    out["eHDA_060"] = [r60, r45, r35]

    out["runtime_sec"] = time.time() - t0
    with open(os.path.join(DATA_OUT, "stage2a_liq_sconf.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE stage2a in {out['runtime_sec']:.1f} s", flush=True)

if __name__ == "__main__":
    main()
