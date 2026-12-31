#!/usr/bin/env python3
"""Reproducible driver for the 70Zn and 66-78Zn mechanism-separation study (PC-002912).

Separates two effects entangled in the 70Zn (N=40) ng0 -> ng2 jump:
  (A) Configurational unfreezing of the closed N=40 nu(p3/2, f5/2, p1/2) subshell
      (comparing frozen 70Zn ng0 [D=19] against already-active nu(pf) neutrons in
      66Zn ng0 [D=6093], 68Zn ng0 [D=906/640], same-nucleus 68Zn blk_ng0 -> blk_ng2
      [D=640 -> 116560], frozen-pf + active nu g9/2 in 72Zn ng2 [D=411/266] vs
      unfrozen 72Zn blk_ng4 [D=65948], 70Zn blk_ng4 [D=493350], and N=40 isotone
      68Ni ng2 -> ng4 -> full [D=267 -> 7899 -> 23884]).
  (B) Exact 3x3 M1-operator partition M = M_P + M_{N_pf} + M_{N_g9} on identical
      wavefunctions (including bare-gs q_s=1.0 and NL=200 convergence checks).

Usage:
  python3 code/run_zn70_separation.py --fast          # Small-space tests (~5 min, 2 cores)
  python3 code/run_zn70_separation.py --all           # Full 18-run separation & robustness suite
  python3 code/run_zn70_separation.py --only ID1,ID2  # Run a specific subset of run IDs
  python3 code/run_zn70_separation.py --summarize DIR # Re-analyze existing output dir
"""
import argparse, json, os, subprocess, sys, time

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CPP  = os.path.join(BASE, "code", "sm_lsf.cpp")
SNT  = os.path.join(BASE, "snt", "jun45.snt")

sys.path.insert(0, os.path.join(BASE, "code"))
import analyze_pc002912 as an

M_CORE = "tot,diag,sf,p,n,orb:8,orbs:5+6+7,orbs:1+2+3+4+5+6+7,orbs:1+2+3+4+8"
M_3X3  = "tot,p,n,orb:8,orbs:5+6+7,orbs:1+2+3+4+5+6+7,orbs:1+2+3+4+8"
M_FULL_ACT = "tot,diag,sf,p,n,l,s,orb:1,orb:2,orb:4,orb:5,orb:6,orb:7,orb:8,orbs:5+6+7,orbs:1+2+3+4+5+6+7,orbs:1+2+3+4+8"
M_FULL_BLK = "tot,diag,sf,p,n,l,s,orb:1,orb:2,orb:5,orb:6,orb:7,orb:8,orbs:5+6+7,orbs:1+2+3+4+5+6+7,orbs:1+2+3+4+8"
M_NI   = "tot,diag,sf,orb:8,orbs:5+6+7"

# (run_id, np, nn, extra_args, R, nlsf, gsq, modes, is_fast)
SPECS = [
    ("sep_zn70_act_ng0",       2, 12, ["--max_n", "8:0"],                   32, 100, 0.70, M_FULL_ACT, True),
    ("sep_zn70_act_ng1",       2, 12, ["--max_n", "8:1"],                   32, 100, 0.70, M_FULL_ACT, True),
    ("sep_zn68_act_ng0",       2, 10, ["--max_n", "8:0"],                   32, 100, 0.70, M_FULL_ACT, True),
    ("sep_zn68_blk_ng0",       2, 10, ["--max_p", "4:0", "--max_n", "8:0"], 32, 100, 0.70, M_FULL_BLK, True),
    ("sep_zn72_act_ng2",       2, 14, ["--max_n", "8:2"],                   32, 100, 0.70, M_FULL_ACT, True),
    ("sep_zn72_blk_ng2",       2, 14, ["--max_p", "4:0", "--max_n", "8:2"], 32, 100, 0.70, M_FULL_BLK, True),
    ("sep_zn66_act_ng0",       2,  8, ["--max_n", "8:0"],                   16, 100, 0.70, M_CORE,     True),
    ("sep_zn78_act",           2, 20, [],                                   32, 100, 0.70, M_CORE,     True),
    ("sep_zn70_blk_ng2",       2, 12, ["--max_p", "4:0", "--max_n", "8:2"], 16, 100, 0.70, M_FULL_BLK, False),
    ("sep_zn70_act_ng2",       2, 12, ["--max_n", "8:2"],                   16, 100, 0.70, M_FULL_ACT, False),
    ("sep_zn70_blk_ng2_bare",  2, 12, ["--max_p", "4:0", "--max_n", "8:2"],  8, 100, 1.00, M_3X3,      False),
    ("sep_zn70_blk_ng2_NL200", 2, 12, ["--max_p", "4:0", "--max_n", "8:2"],  8, 200, 0.70, M_3X3,      False),
    ("sep_zn70_blk_ng4",       2, 12, ["--max_p", "4:0", "--max_n", "8:4"],  2,  80, 0.70, M_3X3,      False),
    ("sep_zn72_blk_ng4",       2, 14, ["--max_p", "4:0", "--max_n", "8:4"],  6, 100, 0.70, M_CORE,     False),
    ("sep_zn68_blk_ng2",       2, 10, ["--max_p", "4:0", "--max_n", "8:2"],  6, 100, 0.70, M_CORE,     False),
    ("sep_ni68_ng2",           0, 12, ["--max_n", "8:2"],                   16, 100, 0.70, M_NI,       True),
    ("sep_ni68_ng4",           0, 12, ["--max_n", "8:4"],                   16, 100, 0.70, M_NI,       False),
    ("sep_ni68_full",          0, 12, [],                                   16, 100, 0.70, M_NI,       False),
]

def compile_bin(bin_path):
    if not os.path.exists(bin_path) or os.path.getmtime(CPP) > os.path.getmtime(bin_path):
        cmd = ["g++", "-O3", "-march=native", "-fopenmp", CPP, "-o", bin_path, "-llapack", "-lblas", "-lm"]
        print("[BUILD]", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)

def summarize(out_dir, merge_json=None):
    loaded = {}
    print("| Run | Ex | <n_g9> | B[0.1,2] (sem) | P% | Npf% | Ng9% | I(P,Npf)% | I(P,Ng9)% | I(Npf,Ng9)% | excl8% | net_Ng9_op% | TB(excl8->tot) | R2 |")
    print("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for rid, *_ in SPECS:
        pref = os.path.join(out_dir, rid)
        if not os.path.exists(pref + "_ftlm_sr_T.tsv"):
            continue
        r = an.load_ftlm_run(pref, T=1.5)
        loaded[rid] = r
        if "op_3x3_ng9" not in r:
            continue
        sp = r["spec"]["tot"]; th = r["thermo"]; b3 = r["op_3x3_ng9"]
        occ8 = th["occs"].get("occ_8", 0.0)
        tb_e = "--" if b3["excl8_TB"] is None else f"{b3['excl8_TB']:.2f}"
        tb_t = "--" if sp["TB"] is None else f"{sp['TB']:.2f}"
        r2_t = "--" if sp["r2"] is None else f"{sp['r2']:.2f}"
        print(f"| `{rid}` | {th['Ex']:.2f} | {occ8:.2f} | {sp['B012']:.4f} ({sp['B012_sem']:.4f}) | {b3['P_pct']:.1f} | {b3['Npf_pct']:.1f} | {b3['Ng_pct']:.1f} | {b3['I_P_Npf_pct']:+.1f} | {b3['I_P_Ng_pct']:+.1f} | {b3['I_Npf_Ng_pct']:+.1f} | {b3['excl8_pct']:.1f} | {b3['net_ng9_op_pct']:+.1f} | {tb_e}->{tb_t} | {r2_t} |")
    if merge_json and loaded:
        payload = json.load(open(merge_json))
        payload["runs"].update(loaded)
        payload["n_ftlm_runs"] = len(payload["runs"])
        with open(merge_json, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"\nMerged {len(loaded)} separation runs into {merge_json} (total runs: {payload['n_ftlm_runs']})")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="Run only the fast small-space separation checks")
    ap.add_argument("--all", action="store_true", help="Run all 18 separation and robustness runs")
    ap.add_argument("--only", default=None, help="Comma-separated subset of run IDs to execute")
    ap.add_argument("--out-dir", default="./.tmp/zn70_separation", help="Directory for raw FTLM outputs")
    ap.add_argument("--threads", type=int, default=2, help="OpenMP threads (default: 2)")
    ap.add_argument("--summarize", default=None, help="Summarize existing directory without running sm_lsf")
    ap.add_argument("--merge-json", default=None, help="Optional results_summary.json path to merge runs into")
    args = ap.parse_args()

    if args.summarize:
        summarize(args.summarize, args.merge_json)
        return

    os.makedirs(args.out_dir, exist_ok=True)
    bin_path = os.path.join(args.out_dir, "sm_lsf")
    compile_bin(bin_path)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["OPENBLAS_NUM_THREADS"] = "1"

    only_set = set(args.only.split(",")) if args.only else None
    t0 = time.time()
    for rid, np_, nn_, extra, R, nlsf, gsq, modes, is_fast in SPECS:
        if only_set is not None and rid not in only_set:
            continue
        if only_set is None and args.fast and not is_fast:
            continue
        pref = os.path.join(args.out_dir, rid)
        if os.path.exists(pref + "_ftlm_sr_T.tsv"):
            print(f"[SKIP] {rid} already exists", flush=True)
            continue
        cmd = [bin_path, "--snt", SNT, "--np", str(np_), "--nn", str(nn_),
               "--twoM", "0", "--par", "1", "--ftlm", str(R), "--nlsf", str(nlsf),
               "--gs_quench", f"{gsq:.2f}", "--modes", modes, "--out", pref] + extra
        print(f"[RUN] {rid} (R={R}, NL={nlsf}, qs={gsq:.2f})", flush=True)
        subprocess.run(cmd, env=env, check=True)
    print(f"\nCompleted in {time.time() - t0:.1f}s\n")
    summarize(args.out_dir, args.merge_json)

if __name__ == "__main__":
    main()
