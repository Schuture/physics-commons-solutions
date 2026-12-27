#!/usr/bin/env python3
"""Verify residual distance to exact jamming, backbone Z_nr, f_rat, and Q6 for LS and EP endpoints
at N=64 (seeds 1..5) by polishing strictly overlap-free with exact CALiPPSO (s_max=0.005).
"""
import csv, os, subprocess, sys, time
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from verify_and_slp import load_config, verify_packing, run_slp, steinhardt_q6, pairwise_mic_distances
import numpy as np

TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
OP_BIN = os.environ.get("OP_BIN", os.path.join(TMP_BASE, "bin", "other_protocols"))
CFG_DIR = os.path.join(TMP_BASE, "cfgs")
os.makedirs(CFG_DIR, exist_ok=True)
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=TMP_BASE)

def full_q6(pos, k_nn=12):
    """Nearest-neighbor Q6 (works even when ctol leaves backbone empty)."""
    diff, dist = pairwise_mic_distances(pos)
    N = pos.shape[0]
    contacts = []
    for i in range(N):
        idx = np.argsort(dist[i])[:k_nn]
        for j in idx:
            if i < j:
                contacts.append((int(i), int(j), diff[i, j], float(dist[i, j])))
    return steinhardt_q6(pos, contacts)

def check_one(mode, extra, label, N=64, seeds=(1,2,3,4,5)):
    print(f"\n=== Polish check: {label} (N={N}) ===")
    rows = []
    for s in seeds:
        f = os.path.join(CFG_DIR, f"pol_{label}_{s}.txt")
        cmd = [OP_BIN, "--mode", mode, "--N", str(N), "--seed", str(s), "--out", f] + extra
        out = subprocess.check_output(cmd, env=ENV, text=True, stderr=subprocess.STDOUT, timeout=60)
        kv = dict(tok.split("=", 1) for tok in [l for l in out.splitlines() if l.startswith("RESULT ")][-1].split()[1:])
        pos, R, dim, nf = load_config(f)
        os.remove(f)
        D0 = float(kv["D"])
        phi0 = float(kv["phi"])
        Q6_raw, q6_raw = full_q6(pos, 12)
        _, ver = run_slp(pos, dim=3, s_max=None, rcut_fac=2.2, max_iter=300)
        dphi = ver["phi"] - phi0
        print(f"  s={s}: phi_raw={phi0:.8f} (P={kv.get('P','-')}) -> phi_pol={ver['phi']:.8f} "
              f"(dphi={dphi:+.3e}, jam={int(ver['jammed_lp'])}, f_rat={ver['f_rat']:.4f}, dZ={ver['dZ']:+.4f}, "
              f"Q6_pol={ver['Q6']:.4f}, Q6_12nn={Q6_raw:.4f})")
        rows.append({"label": label, "N": N, "seed": s, "phi_raw": f"{phi0:.10f}", "P": kv.get("P", ""),
                     "phi_pol": f"{ver['phi']:.10f}", "dphi": f"{dphi:+.6e}",
                     "jam_pol": int(ver["jammed_lp"]), "f_rat": f"{ver['f_rat']:.6f}",
                     "dZ": f"{ver['dZ']:+.6f}", "Q6_pol": f"{ver['Q6']:.6f}", "Q6_12nn": f"{Q6_raw:.6f}"})
    return rows

def main():
    all_rows = []
    all_rows += check_one("ep", ["--theta", "0.9", "--tau", "2", "--max-outer", "4000"], "ep_tau2")
    all_rows += check_one("ep", ["--theta", "0.9", "--tau", "5", "--max-outer", "4000"], "ep_tau5")
    all_rows += check_one("ls", ["--gamma", "1.0", "--vmode", "gauss"], "ls_g1")
    all_rows += check_one("ls", ["--gamma", "10.0", "--vmode", "gauss"], "ls_g10")
    all_rows += check_one("ls", ["--gamma", "100.0", "--vmode", "gauss"], "ls_g100")
    out_csv = os.path.join(SCRIPT_DIR, "data", "polish_check.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {out_csv}")

if __name__ == "__main__":
    main()
