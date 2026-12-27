#!/usr/bin/env python3
"""Transfer converged physical-window weights W_0, W_1, W_2 (and M-mapped W_3)
from a smaller box (e.g., L_src=16) to larger boxes (L_dst=20, 24, 28, 32, 40, 48).
Because windows r=(1.5,2.5),(2.8,3.8),(4.2,5.2) are FIXED in lattice units,
W_0, W_1, W_2 are volume-independent (only eta_i shifts by ~log(V_dst/V_src) at the
interface to full volume ens=3!).
"""
import argparse, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

def transfer_ee(src_cfg, L_src, L_dst, out_cfg, tag_dst, M_hi=18000.0, rho_S=3.08, eta3_shift=None, mode="raw"):
    V_src = L_src**3
    V_dst = L_dst**3
    lines_out = ["# full_vol r_in r_out o_lo o_hi rbar_lo rbar_hi w_file eta n_bins w_lo w_hi\n"]
    with open(src_cfg) as f:
        rows = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    etas = []
    for i, row in enumerate(rows):
        toks = row.split()
        fv = int(toks[0]); ri, ro = float(toks[1]), float(toks[2])
        ol, oh = float(toks[3]), float(toks[4])
        rlo, rhi = float(toks[5]), float(toks[6])
        wf = toks[7]; eta = float(toks[8])
        nb = int(toks[9]); wl, wh = float(toks[10]), float(toks[11])
        # Load weight nodes
        arr = np.loadtxt(wf)
        o_nodes, w_nodes = arr[:, 0], arr[:, 1]
        new_wf = f"data/W_{tag_dst}_{i}.txt"
        new_wf_abs = os.path.join(HERE, new_wf)
        if fv == 0:
            # Fixed physical window! Rescale only the rbar_hi safeguard to fixed physical M!
            new_rlo = -1e30 if rlo < -1e20 else rho_S + (rlo - rho_S) * V_src / V_dst
            new_rhi = rho_S + (rhi - rho_S) * V_src / V_dst
            np.savetxt(new_wf_abs, np.column_stack([o_nodes, w_nodes]), fmt="%.8f %.10f")
            lines_out.append(f"0 {ri:.2f} {ro:.2f} {ol} {oh} {new_rlo} {new_rhi:.6f} {new_wf} {eta:.6f} {nb} {wl:.4f} {wh:.4f}\n")
        else:
            # Full-volume ensemble: map rbar -> M = V*(rbar - rho_S) -> rbar_dst!
            if mode == "smeared1":
                rho_S_sm = 1.158
                new_rlo = rho_S + (rlo - rho_S) * V_src / V_dst
                new_rhi = rho_S + (M_hi / V_dst)
                new_o = rho_S_sm + (o_nodes - rho_S_sm) * V_src / V_dst
                new_wl = rho_S_sm + (wl - rho_S_sm) * V_src / V_dst
                new_wh = rho_S_sm + (wh - rho_S_sm) * V_src / V_dst
                np.savetxt(new_wf_abs, np.column_stack([new_o, w_nodes]), fmt="%.8f %.10f")
                d_eta = eta3_shift if eta3_shift is not None else math.log(V_dst / V_src)
                lines_out.append(f"1 0 0 -1e30 1e30 {new_rlo:.6f} {new_rhi:.6f} {new_wf} {eta + d_eta:.6f} {nb} {new_wl:.4f} {new_wh:.4f}\n")
            else:
                M_lo_src = (ol - rho_S) * V_src
                new_ol = rho_S + M_lo_src / V_dst
                new_oh = rho_S + M_hi / V_dst
                new_o = rho_S + (o_nodes - rho_S) * V_src / V_dst
                new_wl = float(new_o[0]); new_wh = float(new_o[-1])
                np.savetxt(new_wf_abs, np.column_stack([new_o, w_nodes]), fmt="%.8f %.10f")
                # When moving from L_src to L_dst, full-volume bubble entropy gains +log(V_dst/V_src)
                # (Wait: in joint pi(U,Phi,i,x0), x0 runs over V sites for BOTH i=2 and i=3,
                # so the probability that the bubble falls inside x0 drops by 1/V_dst,
                # meaning Z_3/Z_2 grows by V_dst/V_src -> eta_3 increases by +log(V_dst/V_src) to keep visits balanced!)
                d_eta = eta3_shift if eta3_shift is not None else math.log(V_dst / V_src)
                lines_out.append(f"1 0 0 {new_ol:.6f} {new_oh:.6f} -1e30 1e30 {new_wf} {eta + d_eta:.6f} {nb} {new_wl:.6f} {new_wh:.6f}\n")
    with open(out_cfg, "w") as f:
        f.writelines(lines_out)
    print(f"Transferred {src_cfg} (L={L_src}) -> {out_cfg} (L={L_dst}, d_eta={math.log(V_dst/V_src):.3f})")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True)
    ap.add_argument("--Lsrc", type=int, required=True)
    ap.add_argument("--Ldst", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--Mhi", type=float, default=18000.0)
    ap.add_argument("--rhoS", type=float, default=3.08)
    ap.add_argument("--mode", default="raw")
    a = ap.parse_args()
    transfer_ee(a.src, a.Lsrc, a.Ldst, a.out, a.tag, a.Mhi, a.rhoS, mode=a.mode)
