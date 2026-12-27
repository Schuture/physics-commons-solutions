#!/usr/bin/env python3
"""Parse epm_tissue outputs (flow curves, variance decomposition, histograms, space-time correlations)."""
import glob
import os
import re
import numpy as np


def parse_result_line(line):
    d = {}
    for tok in line.strip().split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                d[k] = float(v)
                if k in ("model", "L", "seed", "n_pl"):
                    d[k] = int(round(d[k]))
            except ValueError:
                d[k] = v
    return d


def parse_results_file(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("RESULT "):
                rows.append(parse_result_line(line))
    return rows


def parse_corr_file(path):
    meta = {}
    lagstat = []
    hlag = {}
    h1 = []
    px = []
    mac = []
    c0 = {}
    cr = {}
    with open(path) as f:
        for line in f:
            if line.startswith("# "):
                for tok in line[2:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
            elif line.startswith("lagstat "):
                p = line.split()
                lagstat.append(dict(steps=int(p[1]), wdt=float(p[2]), cnt=int(p[3]),
                                    D_to=float(p[4]), D_pl=float(p[5]), C=float(p[6]), D_tot=float(p[7]),
                                    rho=float(p[8]), k_to=float(p[9]), k_pl=float(p[10]), k_tot=float(p[11])))
            elif line.startswith("hlag "):
                p = line.split()
                l = int(p[1])
                hlag.setdefault(l, []).append([float(x) for x in p[2:]])
            elif line.startswith("h1 "):
                p = line.split()
                h1.append([float(x) for x in p[1:]])
            elif line.startswith("px "):
                p = line.split()
                px.append([float(x) for x in p[1:]])
            elif line.startswith("mac "):
                p = line.split()
                mac.append(dict(tl=int(p[1]), dt=float(p[2]),
                                c_to_pl=float(p[3]), c_pl_to=float(p[4]),
                                c_to_to=float(p[5]), c_pl_pl=float(p[6])))
            elif line.startswith("c0 "):
                p = line.split()
                c0[(p[1], int(p[2]))] = (float(p[3]), float(p[4]), float(p[5]), float(p[6]), float(p[7]))
            elif line.startswith("cr "):
                p = line.split()
                cr.setdefault((p[1], int(p[2])), []).append([int(p[3])] + [float(x) for x in p[4:]])
    for k in hlag:
        hlag[k] = np.array(hlag[k])
    for k in cr:
        cr[k] = np.array(cr[k])
    return dict(meta=meta, lagstat=lagstat, hlag=hlag,
                h1=np.array(h1) if h1 else None,
                px=np.array(px) if px else None,
                mac=mac, c0=c0, cr=cr)


def parse_lag_file(path):
    """Parse --lag_out file (summary, energy, waittime, and xlag multi-lag table)."""
    meta, summary, energy, waittime = {}, {}, {}, {}
    xlags = []
    with open(path) as f:
        for line in f:
            if line.startswith("# model="):
                for tok in line[2:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
            elif line.startswith("summary "):
                for tok in line.split()[1:]:
                    k, v = tok.split("=", 1); summary[k] = float(v)
            elif line.startswith("energy "):
                for tok in line.split()[1:]:
                    k, v = tok.split("=", 1); energy[k] = float(v)
            elif line.startswith("waittime "):
                for tok in line.split()[1:]:
                    k, v = tok.split("=", 1); waittime[k] = float(v)
            elif line.startswith("xlag "):
                p = line.split()
                xlags.append(dict(
                    steps=int(p[1]), wdt=float(p[2]), cnt=int(p[3]),
                    Dto_xy_raw=float(p[4]), Dto_xy_c=float(p[5]),
                    Dto_xx_c=float(p[6]), Dto_pi_c=float(p[7]),
                    Dpl_xy_raw=float(p[8]), Dpl_xy_c=float(p[9]),
                    Dpl_xx_c=float(p[10]), Dpl_pi_c=float(p[11]),
                    C_xy_c=float(p[12]), Dtot_xy_c=float(p[13]), rho_c=float(p[14]),
                    Dex_xy_c=float(p[15]), Drod_xy_c=float(p[16]), Crod_ex_c=float(p[17]),
                    F_ex=float(p[18]), F_pl=float(p[19]),
                    Csxy=float(p[20]), Csxx=float(p[21]), CPi=float(p[22]),
                ))
    return dict(meta=meta, summary=summary, energy=energy, waittime=waittime, xlags=xlags)


def agg_by(rows, keys):
    groups = {}
    for r in rows:
        gk = tuple(r[k] for k in keys)
        groups.setdefault(gk, []).append(r)
    out = []
    for gk, rs in sorted(groups.items()):
        rec = {k: v for k, v in zip(keys, gk)}
        rec["n_seeds"] = len(rs)
        for col in ("sigma", "Gamma", "gdot_pl", "kd_eff", "ka_eff", "mean_Pi",
                    "D_to_xy", "D_pl_xy", "C_xy", "D_tot_xy", "C_pi", "C_xx",
                    "rho_step", "mac_rho0", "kurt_to", "kurt_pl", "kurt_tot"):
            vals = np.array([x[col] for x in rs])
            rec[col] = float(vals.mean())
            if len(vals) > 1:
                rec["sem_" + col] = float(vals.std(ddof=1) / np.sqrt(len(vals)))
            else:
                rec["sem_" + col] = float(rs[0].get("sem_" + col, 0.0))
        out.append(rec)
    return out


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1].endswith(".dat"):
        d = parse_corr_file(sys.argv[1])
        print("META:", d["meta"])
        print("\nLAGSTAT:")
        for r in d["lagstat"]:
            print(f"  wdt={r['wdt']:8.3f}: D_to={r['D_to']:.4e} D_pl={r['D_pl']:.4e} C={r['C']:+.4e} "
                  f"D_tot={r['D_tot']:.4e} rho={r['rho']:+.4f} kurt=({r['k_to']:.1f},{r['k_pl']:.1f},{r['k_tot']:.1f})")
        print("\nMAC TIME CORR:")
        for r in d["mac"]:
            print(f"  tl={r['tl']:2d} dt={r['dt']:5.2f}: to_pl={r['c_to_pl']:+.3e} pl_to={r['c_pl_to']:+.3e} "
                  f"to_to={r['c_to_to']:+.3e} pl_pl={r['c_pl_pl']:+.3e}")
        print("\nSPATIAL c0 (r=0, (1,0), (0,1), (1,1)):")
        for name in ("cto_pl", "cpl_to", "ediv_pl", "eap_pl", "epl_pl", "epl_ap"):
            for tl in (0, 1, 2):
                if (name, tl) in d["c0"]:
                    dt, v0, v10, v01, v11 = d["c0"][(name, tl)]
                    print(f"  {name:7s} tl={tl} dt={dt:4.2f}: r0={v0:+.3e} (1,0)={v10:+.3e} (0,1)={v01:+.3e} (1,1)={v11:+.3e}")
    elif len(sys.argv) > 1:
        rows = parse_results_file(sys.argv[1])
        for rec in agg_by(rows, ["model", "L", "k", "gdot", "dt", "d_div", "d_iso"]):
            print(f"m={rec['model']:2d} L={rec['L']:3d} k={rec['k']:.1e} gd={rec['gdot']:.2e} dt={rec['dt']:.3f} "
                  f"dd={rec['d_div']:.2f} n={rec['n_seeds']} | sig={rec['sigma']:.5f}+-{rec['sem_sigma']:.5f} "
                  f"Gam={rec['Gamma']:.3e} D_to={rec['D_to_xy']:.3e} D_pl={rec['D_pl_xy']:.3e} "
                  f"C={rec['C_xy']:+.3e} rho={rec['rho_step']:+.4f} kurt_to={rec['kurt_to']:.1f}")
