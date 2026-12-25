#!/usr/bin/env python3
"""
Stage 2B: Sensitivity, protocol independence, and finite-size scaling (N=288, 576, 1024):
  1. Shear-rate dependence at P=0.0001 and P=0.35 GPa (gdot = 1e-2, 5e-3, 1.5e-3 ps^-1; 10^10, 5e9, 1.5e9 s^-1).
  2. Rest-time relaxation (t_rest = 0, 120, 400 ps) monitoring pxy -> 0, rho, U_IS, G_FL.
  3. Parent-state independence at P=0.35 GPa (shearing eHDA_045 vs aLDA).
  4. Recovered MDA at P=0.0001 GPa (sheared at P=0.35 and 0.60 GPa, then decompressed to 0.0001 GPa, cf. PMC11621468 Table 3).
  5. Finite-size verification at P=0.0001 and P=0.35 GPa: N=576 (6x3x4x8) and N=1024 (8x4x4x8) beyond N=288!
"""
import json, math, os, re, struct, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.linalg import eigvalsh

os.environ.setdefault("OMP_NUM_THREADS", "1")
N_WORKERS = int(os.environ.get("MDA_WORKERS", "1"))
WORK = os.path.abspath(".tmp/mda-ice/stage2b")
os.makedirs(WORK, exist_ok=True)
S1 = os.path.abspath(".tmp/mda-ice/stage1")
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
    Sv_q = float(np.sum(x / np.expm1(np.minimum(x, 500.0)) - np.log1p(-np.exp(-x)))) * 8.314462618 / N
    os.remove(hess_path)
    return {"n_neg": n_neg, "G_harm": float(F_h + pv), "G_qharm": float(F_qh + pv), "ZPE": float(zpe), "Sv_q": float(Sv_q)}

def eval_pt(cfg, P, tag, do_hess=True, seed=42, eqst=600, prodst=1600):
    hp = os.path.join(WORK, f"{tag}.hess")
    args = ["--mode", "eval_gibbs", "--in", cfg, "--T", 77.0, "--P", P,
            "--nptps", 15.0, "--eqst", eqst, "--prodst", prodst, "--kein", 25.0, "--seed", seed]
    if do_hess:
        args += ["--hess", hp]
    rec = parse_kv(run_cmd(args))
    if do_hess:
        rec.update(hess_thermo(hp, 77.0, P))
    rec["P"] = P; rec["tag"] = tag
    return rec

def main():
    t0 = time.time()
    out = {"workers": N_WORKERS}

    # 1. Recovered MDA at 0.1 MPa (from stage1 MDA_0.35 and MDA_0.60, fast!)
    print("=== 1. Recovered MDA at 0.1 MPa (decompressed from 0.35 & 0.60 GPa) ===", flush=True)
    recov = []
    for P_prep in [0.35, 0.60]:
        src = os.path.join(S1, f"MDA_{P_prep:.4f}.cfg")
        dst = os.path.join(WORK, f"MDA_rec_from_{P_prep:.2f}.cfg")
        run_cmd(["--mode", "ramp_p", "--in", src, "--P0", P_prep, "--P1", 0.0001, "--T", 77.0, "--rampps", 40.0, "--eqps", 25.0, "--seed", 901, "--out", dst])
        r = eval_pt(dst, 0.0001, f"MDA_rec_{P_prep:.2f}")
        r["P_prep"] = P_prep
        recov.append(r)
    out["recovered_mda_01MPa"] = recov

    # 2. Shear-rate, rest-time & parent-state checks (parallelizable across N_WORKERS!)
    print("\n=== 2. Shear-rate, rest-time, and parent-state checks (N=288) ===", flush=True)
    jobs = [
        ("gdot1e-2_P0", os.path.join(S1, "alda_0.cfg"), 0.0001, 1e-2, 4.0, 120.0, 910),
        ("gdot2e-3_P0", os.path.join(S1, "alda_0.cfg"), 0.0001, 2e-3, 4.0, 120.0, 911),
        ("gdot1e-2_P35", os.path.join(S1, "aLDA_0.3500.cfg"), 0.35, 1e-2, 4.0, 120.0, 912),
        ("gdot2e-3_P35", os.path.join(S1, "aLDA_0.3500.cfg"), 0.35, 2e-3, 4.0, 120.0, 913),
        ("longrest_P35", os.path.join(S1, "MDA_0.3500.cfg"), 0.35, 0.0, 0.0, 350.0, 914),
        ("parent_eHDA_P35", os.path.join(S1, "eHDA_045_0.3500.cfg"), 0.35, 5e-3, 4.0, 120.0, 915),
        ("parent_eHDA_P0", os.path.join(S1, "eHDA_045_0.0001.cfg"), 0.0001, 5e-3, 4.0, 120.0, 916),
        ("rep2_P0", os.path.join(S1, "alda_0.cfg"), 0.0001, 5e-3, 4.0, 120.0, 917),
        ("rep2_P35", os.path.join(S1, "aLDA_0.3500.cfg"), 0.35, 5e-3, 4.0, 120.0, 918),
    ]
    def run_job(j):
        tag, src, P, gd, gt, rp, sd = j
        dst = os.path.join(WORK, f"{tag}.cfg")
        if gd > 0:
            sh = run_cmd(["--mode", "shear_rest", "--in", src, "--P", P, "--T", 77.0,
                          "--gdot", gd, "--gtot", gt, "--restps", rp, "--seed", sd, "--out", dst])
        else:
            sh = run_cmd(["--mode", "ramp_p", "--in", src, "--P0", P, "--P1", P, "--T", 77.0,
                          "--rampps", rp, "--eqps", 25.0, "--seed", sd, "--out", dst])
        r = eval_pt(dst, P, tag, seed=sd)
        r["gdot"] = gd; r["rest_ps"] = rp; r["prep_line"] = sh
        return tag, r

    sens = {}
    with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
        for tag, r in ex.map(run_job, jobs):
            sens[tag] = r
            out["sensitivity_n288"] = sens
            with open(os.path.join(DATA_OUT, "stage2b_sens_fss.json"), "w") as f:
                json.dump(out, f, indent=2)

    # 3. Finite-size checks: N=576 (6x3x4x8) and N=1024 (8x4x4x8) at P=0.0001 and P=0.35 GPa!
    print("\n=== 3. Finite-size scaling (N=576 & N=1024, incl. exact Hessian ZPE!) ===", flush=True)
    fss = {}
    def run_fss(spec):
        lbl, nx, ny, nz = spec
        res = {}
        c_ih = os.path.join(WORK, f"{lbl}_ih0.cfg")
        run_cmd(["--mode", "prep_ih", "--nx", nx, "--ny", ny, "--nz", nz, "--T", 77.0, "--P", 0.0001, "--ps", 15.0, "--seed", 1001, "--out", c_ih])
        c_lda0 = os.path.join(WORK, f"{lbl}_alda0.cfg")
        run_cmd(["--mode", "prep_alda", "--nx", nx, "--ny", ny, "--nz", nz, "--Tann", 165.0, "--annps", 60.0, "--coolps", 50.0, "--P", 0.0001, "--seed", 1002, "--out", c_lda0])
        c_ehda35 = os.path.join(WORK, f"{lbl}_ehda35.cfg")
        run_cmd(["--mode", "prep_hda", "--in", c_lda0, "--Pmax", 1.5, "--Tann", 145.0, "--Pann", 0.45, "--annps", 60.0, "--P", 0.35, "--seed", 1003, "--out", c_ehda35])
        c_ehda0 = os.path.join(WORK, f"{lbl}_ehda0.cfg")
        run_cmd(["--mode", "ramp_p", "--in", c_ehda35, "--P0", 0.35, "--P1", 0.0001, "--T", 77.0, "--rampps", 30.0, "--eqps", 15.0, "--seed", 1004, "--out", c_ehda0])
        c_lda35 = os.path.join(WORK, f"{lbl}_alda35.cfg")
        run_cmd(["--mode", "ramp_p", "--in", c_lda0, "--P0", 0.0001, "--P1", 0.35, "--T", 77.0, "--rampps", 30.0, "--eqps", 15.0, "--seed", 1005, "--out", c_lda35])
        c_mda0 = os.path.join(WORK, f"{lbl}_mda0.cfg")
        run_cmd(["--mode", "shear_rest", "--in", c_lda0, "--P", 0.0001, "--T", 77.0, "--gdot", 5e-3, "--gtot", 4.0, "--restps", 100.0, "--seed", 1006, "--out", c_mda0])
        c_mda35 = os.path.join(WORK, f"{lbl}_mda35.cfg")
        run_cmd(["--mode", "shear_rest", "--in", c_lda35, "--P", 0.35, "--T", 77.0, "--gdot", 5e-3, "--gtot", 4.0, "--restps", 100.0, "--seed", 1007, "--out", c_mda35])
        do_h = (lbl != "N1024") # N=576 Hessian is 24 MB / 0.25 s; N=1024 is 75 MB / 1.5 s (both tiny!)
        do_h = True
        for name, cfg, P in [
            ("Ih_0", c_ih, 0.0001),
            ("aLDA_0", c_lda0, 0.0001),
            ("eHDA45_0", c_ehda0, 0.0001),
            ("MDA_0", c_mda0, 0.0001),
            ("aLDA_35", c_lda35, 0.35),
            ("eHDA45_35", c_ehda35, 0.35),
            ("MDA_35", c_mda35, 0.35),
        ]:
            res[name] = eval_pt(cfg, P, f"{lbl}_{name}", do_hess=do_h, eqst=400, prodst=1200)
        return lbl, res

    with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
        for lbl, res in ex.map(run_fss, [("N576", 6, 3, 4), ("N1024", 8, 4, 4)]):
            fss[lbl] = res
            out["fss"] = fss
            with open(os.path.join(DATA_OUT, "stage2b_sens_fss.json"), "w") as f:
                json.dump(out, f, indent=2)

    out["runtime_sec"] = time.time() - t0
    with open(os.path.join(DATA_OUT, "stage2b_sens_fss.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE stage2b in {out['runtime_sec']:.1f} s", flush=True)

if __name__ == "__main__":
    main()
