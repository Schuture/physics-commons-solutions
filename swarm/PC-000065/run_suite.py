#!/usr/bin/env python3
"""
Master runner & analysis pipeline for PC-000065:
  Stage A: Pure-FFC 2-flavor suite (validation, non-separable, BNS n_ebar > n_e) + exact LP bounds
  Stage B: Pure-FFC 3-flavor suite (2503.18145 Cross1-3 + BNS demuonized 2610.36486 morphology) + Birkhoff B_3 bounds
  Stage C: Full multi-energy omega != 0 suite (NO & IO: NC, DC, NS_DC_asym, hidden crossing NS_HC, BNS_sym, BNS_disk_inv)
  Stage D: Full convergence & cross-scheme verification (Nr, Nv, NE, L, CFL, WENO5 vs FD4, seed, omega=0 theorem check)

All intermediate large CSVs go to $TMPDIR/pc000065_runs (or ./.tmp/pc000065_runs);
compact summary tables & profiles go to results/.
Uses up to min(3, available CPU cores) OpenMP threads (overridable via --threads).
"""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
BIN = ROOT / "qke_1d"
TMP = Path(os.environ.get("TMPDIR", str(ROOT / ".tmp"))) / "pc000065_runs"
RES = ROOT / "results"
THREADS = min(3, os.cpu_count() or 2)
TMP.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT))
import bounds_and_closures as bc


def run_cmd(args, out_prefix, skip_existing=False):
    meta_path = Path(str(out_prefix) + "_meta.json")
    if skip_existing and meta_path.exists():
        meta = json.loads(meta_path.read_text())
        print(f"  [cached] {out_prefix.name}", flush=True)
        return meta
    cmd = [str(BIN)] + [str(a) for a in args] + ["--out", str(out_prefix)]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        raise RuntimeError(f"FAILED {out_prefix}:\n{p.stderr}\n{p.stdout}")
    print(f"  [{dt:5.1f}s] {p.stdout.strip()}", flush=True)
    meta = json.loads(meta_path.read_text())
    meta["wall_s"] = round(dt, 2)
    return meta


def load_pv2(prefix):
    arr = np.loadtxt(str(prefix) + "_Pv.csv", delimiter=",", skiprows=1)
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]  # v, G, P_fin, P_win


def load_pv3(prefix):
    arr = np.loadtxt(str(prefix) + "_Pv3.csv", delimiter=",", skiprows=1)
    return arr[:, 0], arr[:, 1:4], arr[:, 4:13].reshape(-1, 3, 3)


def load_dist(prefix):
    arr = np.loadtxt(str(prefix) + "_dist.csv", delimiter=",", skiprows=1)
    v = np.unique(arr[:, 0])
    E = np.unique(arr[:, 1])
    Nv, NE = len(v), len(E)
    dE = arr[:NE, 2]
    dv = 2.0 / Nv
    def g(col): return arr[:, col].reshape(Nv, NE)
    return dict(v=v, dv=dv, E=E, dE=dE,
                fe0=g(3), feb0=g(4), fx0=g(5), fxb0=g(6),
                fe=g(7), feb=g(8), fx=g(9), fxb=g(10),
                fe_fin=g(11), feb_fin=g(12))


def eval_2f_case(name, ic, Ye_ref, P_qke=None, dist_qke=None, meta=None, extra_info=None):
    v, dv, E, dE = ic["v"], ic["dv"], ic["E"], ic["dE"]
    d_v, Ip, In, G = bc.crossing_depth(ic["fe"], ic["feb"], ic["fx"], ic["fxb"], dv, dE)
    o0 = bc.observables(ic["fe"], ic["feb"], v, dv, E, dE, Ye_ref=Ye_ref)
    b_pass = bc.compute_2f_bounds(ic, Ye_ref=Ye_ref, s_max=0.5)
    b_unit = bc.compute_2f_bounds(ic, Ye_ref=Ye_ref, s_max=1.0)
    # Also 3-flavor symmetric bound for reference against Akaho26 / MX / MB
    ic3_sym = dict(v=v, dv=dv, E=E, dE=dE,
                   fe=ic["fe"], feb=ic["feb"], fm=ic["fx"], fmb=ic["fxb"], ft=ic["fx"], ftb=ic["fxb"])
    b3_u = bc.compute_3f_bounds(ic3_sym, Ye_ref=Ye_ref, passive_floor=0.0) if (Ip > 0 and In > 0) else {"dQ_rel_min": 0.0, "dQ_rel_max": 0.0, "Ye_eq_min": o0["Ye_eq"], "Ye_eq_max": o0["Ye_eq"]}

    row = dict(name=name, Ye_ref=Ye_ref, dv_int=d_v, Ipos=Ip, Ineg=In,
               Ee0=o0["Ee"], Eeb0=o0["Eeb"], Qdot0=o0["Qdot"], Ye_eq0=o0["Ye_eq"],
               bounds_2f_pass=b_pass, bounds_2f_unit=b_unit, bounds_3f_unit=b3_u,
               closures={}, meta=meta or {})
    if extra_info:
        row.update(extra_info)

    def rec(tag, fe, feb, fx=None, fxb=None, extra=None):
        o = bc.observables(fe, feb, v, dv, E, dE, Ye_ref=Ye_ref)
        d = dict(dQ_rel=(o["Qdot"] - o0["Qdot"]) / o0["Qdot"],
                 Ye_eq=o["Ye_eq"], dYe=o["Ye_eq"] - o0["Ye_eq"],
                 Ee=o["Ee"], Eeb=o["Eeb"],
                 dEe_rel=(o["Ee"] - o0["Ee"]) / o0["Ee"],
                 dEeb_rel=(o["Eeb"] - o0["Eeb"]) / o0["Eeb"])
        if extra:
            d.update(extra)
        row["closures"][tag] = d

    if P_qke is not None:
        fe, feb, fx, fxb = bc.apply_2f_Pv(ic, P_qke)
        rec("QKE", fe, feb, fx, fxb, dict(P_min=float(P_qke.min()), P_max=float(P_qke.max())))
    elif dist_qke is not None:
        rec("QKE", dist_qke["fe"], dist_qke["feb"], dist_qke["fx"], dist_qke["fxb"])

    rec("Qiu25_MB", *bc.closure_qiu25_MB(ic))
    mx_tr = bc.closure_qiu25_MX(ic, use_trigger=True)
    rec("Qiu25_MX_trig", *mx_tr[:4], extra=dict(triggered=mx_tr[4]["triggered"], f_ELN=mx_tr[4]["f_ELN"]))
    mx_un = bc.closure_qiu25_MX(ic, use_trigger=False)
    rec("Qiu25_MX_untrig", *mx_un[:4], extra=dict(triggered=mx_tr[4]["triggered"], f_ELN=mx_un[4]["f_ELN"]))
    rec("Akaho26", *bc.closure_akaho26(ic))
    rec("XW_box", *bc.apply_2f_Pv(ic, bc.survival_box_2f(G, dv)))
    rec("XW_pow12", *bc.apply_2f_Pv(ic, bc.survival_pow12_2f(G, v, dv)))
    rec("GT26_fast", *bc.closure_GT26_fast(ic, symmetric_bns=False))
    rec("GT26_fast_sym", *bc.closure_GT26_fast(ic, symmetric_bns=True))
    # Also compute energy-integrated (angle-blind) XW_pow12_blind error for non-separable ablation!
    # Angle-integrated spectrum weighted by mean survival probability <P>
    if Ip > 0 and In > 0:
        Pp = bc.survival_pow12_2f(G, v, dv)
        Ge_abs = np.sum(ic["fe"] * dE[None, :], axis=1)
        P_eff_e = float(np.sum(Pp * Ge_abs * dv) / np.sum(Ge_abs * dv))
        Geb_abs = np.sum(ic["feb"] * dE[None, :], axis=1)
        P_eff_eb = float(np.sum(Pp * Geb_abs * dv) / np.sum(Geb_abs * dv))
        rec("Pow12_angle_avg",
            P_eff_e * ic["fe"] + (1 - P_eff_e) * ic["fx"],
            P_eff_eb * ic["feb"] + (1 - P_eff_eb) * ic["fxb"])
        # Energy-resolved diagnostic: effective P_eff(E) from QKE!
        if P_qke is not None:
            P_e_E = np.sum(P_qke[:, None] * ic["fe"] * dv, axis=0) / np.maximum(1e-30, np.sum(ic["fe"] * dv, axis=0))
            P_eb_E = np.sum(P_qke[:, None] * ic["feb"] * dv, axis=0) / np.maximum(1e-30, np.sum(ic["feb"] * dv, axis=0))
            row["Peff_E_span_nue"] = [float(P_e_E.min()), float(P_e_E.max())]
            row["Peff_E_span_nueb"] = [float(P_eb_E.min()), float(P_eb_E.max())]
            row["Peff_E_values"] = dict(E=E.tolist(), P_nue=P_e_E.tolist(), P_nueb=P_eb_E.tolist())
            row["Pv_profile"] = dict(v=v.tolist(), G=G.tolist(), P_qke=P_qke.tolist(),
                                     P_pow12=Pp.tolist(), P_box=bc.survival_box_2f(G, dv).tolist())
        # Smooth crossing-depth-interpolated overshoot check (no free params: compare vs XW_pow12)
        if "QKE" in row["closures"]:
            # Also save per-E survival for 2f-full
            pass
    else:
        rec("Pow12_angle_avg", ic["fe"], ic["feb"])
    return row


def cases_2f_pure():
    """Returns list of (name, dict of IC kwargs, Ye_ref, L, tend, Nr, Nv, mu)."""
    # Choose mu=630, L=2.0 (or scaled so L*mu*sqrt(I+I-) ~ 110, dr*mu*sqrt(I+I-) ~ 0.27)
    return [
        # Validation: 2608.06464 DC
        ("V_DC_pure",       dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(0,0,0)), 0.5, 2.0, 6.0, 400, 100, 630.0),
        # Non-separable CCSN (same n, T, sig2_0; increasing energy-narrowing beta)
        ("NS_DC_b1",        dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(1.0,1.0,1.0)), 0.5, 2.0, 6.0, 400, 100, 630.0),
        ("NS_DC_b2",        dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(2.0,2.0,2.0)), 0.5, 2.0, 6.0, 400, 100, 630.0),
        ("NS_DC_asym",      dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0)), 0.5, 2.0, 6.0, 400, 100, 630.0),
        # BNS negative-ELN regime (n_ebar > n_e)
        ("BNS_sym_115",     dict(n=(0.46,0.60,0.40), T=(6.0,7.5,9.0), sig2=(0.20,0.55,0.20), beta=(0,0,0)), 0.25, 2.0, 6.0, 400, 100, 630.0),
        ("BNS_disk_1",      dict(n=(0.42,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.25,0.55,0.20), beta=(0,0,0)), 0.25, 5.0, 15.0, 400, 100, 630.0),
        ("BNS_disk_1_ns",   dict(n=(0.42,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.25,0.55,0.20), beta=(0.5,2.0,0.0)), 0.25, 4.0, 12.0, 400, 100, 630.0),
        ("BNS_disk_2",      dict(n=(0.48,0.52,0.35), T=(4.5,5.5,7.5), sig2=(0.25,0.50,0.20), beta=(0,0,0)), 0.25, 2.5, 7.5, 400, 100, 630.0),
        ("BNS_disk_inv",    dict(n=(0.45,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.55,0.20,0.20), beta=(0,0,0)), 0.25, 1.5, 4.5, 400, 100, 630.0),
        ("BNS_disk_inv_ns", dict(n=(0.45,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0)), 0.25, 1.5, 4.5, 400, 100, 630.0),
        ("BNS_disk_deep",   dict(n=(0.45,0.55,0.35), T=(4.5,5.5,7.5), sig2=(0.20,0.55,0.20), beta=(0,0,0)), 0.25, 2.0, 6.0, 400, 100, 630.0),
        # Hidden crossing sanity test at omega = 0 (MUST show zero growth!)
        ("NS_HC_pure",      dict(n=(0.60,0.45,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(2.0,0.0,0.0)), 0.5, 4.0, 6.0, 200, 80, 63.0),
    ]


def ic_to_args(kw):
    n, T, s2, b = kw["n"], kw["T"], kw["sig2"], kw["beta"]
    return ["--ne", n[0], "--neb", n[1], "--nx", n[2],
            "--Te", T[0], "--Teb", T[1], "--Tx", T[2],
            "--sig2e", s2[0], "--sig2eb", s2[1], "--sig2x", s2[2],
            "--betae", b[0], "--betaeb", b[1], "--betax", b[2]]


def run_stage_A(skip_existing=False):
    print("\n=== STAGE A: 2-flavor pure-FFC (omega = 0) ===", flush=True)
    results = []
    for name, kw, ye_ref, L, tend, Nr, Nv, mu in cases_2f_pure():
        print(f"-> {name} (L={L}, tend={tend}, Nr={Nr}, Nv={Nv}, mu={mu})", flush=True)
        pref = TMP / f"A_{name}"
        args = ["--mode", "2f-pure", "--adv", "weno5", "--Nr", Nr, "--Nv", Nv, "--NE", 30,
                "--L", L, "--tend", tend, "--mu", mu, "--avg_window", tend / 3.0, "--threads", THREADS] + ic_to_args(kw)
        meta = run_cmd(args, pref, skip_existing=skip_existing)
        v, G, P_fin, P_win = load_pv2(pref)
        dv = 2.0 / Nv
        _, _, E, dE = bc.build_grids(Nv, 30)
        ic = bc.make_2f_ic(v, dv, E, dE, **kw)
        row = eval_2f_case(name, ic, ye_ref, P_qke=P_win, meta=meta)
        # Print one-line summary
        q = row["closures"]["QKE"]
        p12 = row["closures"]["XW_pow12"]
        mx_tr = row["closures"]["Qiu25_MX_trig"]
        mx_un = row["closures"]["Qiu25_MX_untrig"]
        mb = row["closures"]["Qiu25_MB"]
        ak = row["closures"]["Akaho26"]
        gt = row["closures"]["GT26_fast_sym"]
        print(f"   dv={row['dv_int']:.3f} P=[{q['P_min']:.3f},{q['P_max']:.3f}] "
              f"dQ(QKE={q['dQ_rel']:+.3f} pow12={p12['dQ_rel']:+.3f} ak={ak['dQ_rel']:+.3f} gt={gt['dQ_rel']:+.3f} "
              f"mx_tr={mx_tr['dQ_rel']:+.3f} mx_un={mx_un['dQ_rel']:+.3f} mb={mb['dQ_rel']:+.3f}) "
              f"Ye(QKE={q['Ye_eq']:.4f} pow12={p12['Ye_eq']:.4f} mx_tr={mx_tr['Ye_eq']:.4f} mx_un={mx_un['Ye_eq']:.4f}) "
              f"2f_unit=[{row['bounds_2f_unit']['dQ_rel_min']:+.3f},{row['bounds_2f_unit']['dQ_rel_max']:+.3f}]", flush=True)
        results.append(row)
    (RES / "stage_A_2f_pure.json").write_text(json.dumps(results, indent=2))
    print(f"Saved {RES / 'stage_A_2f_pure.json'}", flush=True)


def cases_3f_pure():
    # (name, n6, T6, sig2_6, beta6, Ye_ref, L, tend, Nr, Nv, mu)
    return [
        ("3F_Cross1",        (1.0,0.92,0.90,0.82,0.90,0.90), (6.0,7.5,8.5,8.8,9.5,9.5), (0.36,0.3136,0.2704,0.25,0.09,0.09), (0,)*6, 0.5, 4.0, 12.0, 300, 80, 100.0),
        ("3F_Cross2",        (1.0,0.92,0.80,0.90,0.90,0.90), (6.0,7.5,8.5,8.8,9.5,9.5), (0.36,0.2704,0.2025,0.25,0.09,0.09), (0,)*6, 0.5, 3.0, 9.0, 200, 60, 100.0),
        ("3F_Cross3",        (1.0,0.92,0.90,0.90,0.90,0.90), (6.0,7.5,8.5,8.8,9.5,9.5), (0.36,0.2809,0.2304,0.25,0.09,0.09), (0,)*6, 0.5, 3.0, 9.0, 200, 60, 100.0),
        # Non-separable version of Cross2
        ("3F_Cross2_ns",     (1.0,0.92,0.80,0.90,0.90,0.90), (6.0,7.5,8.5,8.8,9.5,9.5), (0.36,0.2704,0.2025,0.25,0.09,0.09), (2.0,0.5,1.0,0.5,0.0,0.0), 0.5, 3.0, 9.0, 200, 60, 100.0),
        # BNS demuonized (2610.36486 morphology: strong nu_mu excess -> crossings only in e-tau!)
        ("3F_BNS_demuon",    (0.45,0.55,0.65,0.25,0.35,0.35), (4.5,5.5,6.5,7.0,7.5,7.5), (0.55,0.20,0.35,0.25,0.20,0.20), (0,)*6, 0.25, 3.0, 9.0, 200, 60, 100.0),
        # BNS demuonized non-separable
        ("3F_BNS_demuon_ns", (0.45,0.55,0.65,0.25,0.35,0.35), (4.5,5.5,6.5,7.0,7.5,7.5), (0.55,0.20,0.35,0.25,0.20,0.20), (2.0,0.5,1.0,0.5,0.0,0.0), 0.25, 3.0, 9.0, 200, 60, 100.0),
        # BNS demuonized with crossings in ALL 3 sectors
        ("3F_BNS_2cross",    (0.45,0.55,0.42,0.40,0.35,0.35), (4.5,5.5,6.5,7.0,7.5,7.5), (0.55,0.20,0.28,0.22,0.20,0.20), (0,)*6, 0.25, 3.0, 9.0, 200, 60, 100.0),
    ]


def run_stage_B(skip_existing=False):
    print("\n=== STAGE B: 3-flavor pure-FFC (omega = 0, exact SU(3) adjoint) ===", flush=True)
    results = []
    for name, n6, T6, s6, b6, ye_ref, L, tend, Nr, Nv, mu in cases_3f_pure():
        print(f"-> {name} (L={L}, tend={tend}, Nr={Nr}, Nv={Nv}, mu={mu})", flush=True)
        pref = TMP / f"B_{name}"
        csv_s = lambda x: ",".join(str(v) for v in x)
        args = ["--mode", "3f-pure", "--adv", "weno5", "--Nr", Nr, "--Nv", Nv, "--NE", 30,
                "--L", L, "--tend", tend, "--mu", mu, "--avg_window", tend / 3.0, "--threads", THREADS,
                "--n3", csv_s(n6), "--T3", csv_s(T6), "--sig2_3", csv_s(s6), "--beta3", csv_s(b6)]
        meta = run_cmd(args, pref, skip_existing=skip_existing)
        v, g3, P_qke = load_pv3(pref)
        dv = 2.0 / Nv
        _, _, E, dE = bc.build_grids(Nv, 30)
        ic3 = bc.make_3f_ic(v, dv, E, dE, n6, T6, s6, b6)
        o0 = bc.observables(ic3["fe"], ic3["feb"], v, dv, E, dE, Ye_ref=ye_ref)
        b3_u = bc.compute_3f_bounds(ic3, Ye_ref=ye_ref, passive_floor=0.0)
        b3_e = bc.compute_3f_bounds(ic3, Ye_ref=ye_ref, passive_floor=1.0 / 3.0)

        # Pair crossing depths
        def dvp(x):
            ip = float(np.sum(x[x > 0]) * dv); im = float(np.sum(-x[x < 0]) * dv)
            return min(ip, im) / max(ip, im) if ip > 0 and im > 0 else 0.0
        dv_pairs = dict(em=dvp(g3[:,0]-g3[:,1]), et=dvp(g3[:,0]-g3[:,2]), mt=dvp(g3[:,1]-g3[:,2]))

        # Compare QKE vs LNZJY25_box, LNZJY25_pow12, 2f-reduction (mu=tau averaged), Akaho26, MB, MX
        row = dict(name=name, Ye_ref=ye_ref, dv_pairs=dv_pairs,
                   Ee0=o0["Ee"], Eeb0=o0["Eeb"], Qdot0=o0["Qdot"], Ye_eq0=o0["Ye_eq"],
                   bounds_3f_unit=b3_u, bounds_3f_eqfloor=b3_e, closures={}, meta=meta,
                   P_mean_3x3=np.mean(P_qke, axis=0).tolist())

        def rec3(tag, f6, extra=None):
            o = bc.observables(f6[0], f6[1], v, dv, E, dE, Ye_ref=ye_ref)
            d = dict(dQ_rel=(o["Qdot"]-o0["Qdot"])/o0["Qdot"], Ye_eq=o["Ye_eq"],
                     dYe=o["Ye_eq"]-o0["Ye_eq"], Ee=o["Ee"], Eeb=o["Eeb"])
            if extra:
                d.update(extra)
            row["closures"][tag] = d

        rec3("QKE_3f", bc.apply_3f_Pv(ic3, P_qke))
        P_box = bc.closure_lnzjy25_3f(ic3, use_pow12=False)
        P_p12 = bc.closure_lnzjy25_3f(ic3, use_pow12=True)
        rec3("LNZJY25_box", bc.apply_3f_Pv(ic3, P_box))
        rec3("LNZJY25_pow12", bc.apply_3f_Pv(ic3, P_p12))
        # RMS error in transition matrix P(v)
        row["P_rms_box"] = float(np.sqrt(np.mean((P_qke - P_box)**2)))
        row["P_rms_pow12"] = float(np.sqrt(np.mean((P_qke - P_p12)**2)))

        # 2-flavor-averaged reduction (fx = 0.5*(fm+ft))
        ic2_avg = dict(v=v, dv=dv, E=E, dE=dE, fe=ic3["fe"], feb=ic3["feb"],
                       fx=0.5*(ic3["fm"]+ic3["ft"]), fxb=0.5*(ic3["fmb"]+ic3["ftb"]))
        _, _, _, G2 = bc.crossing_depth(ic2_avg["fe"], ic2_avg["feb"], ic2_avg["fx"], ic2_avg["fxb"], dv, dE)
        rec3("Akaho26_2fAvg", bc.closure_akaho26(ic2_avg))
        rec3("XW_pow12_2fAvg", bc.apply_2f_Pv(ic2_avg, bc.survival_pow12_2f(G2, v, dv)))
        rec3("Qiu25_MB_2fAvg", bc.closure_qiu25_MB(ic2_avg))
        mx3_tr = bc.closure_qiu25_MX(ic2_avg, use_trigger=True)
        rec3("Qiu25_MX_trig_2fAvg", mx3_tr[:4], extra=dict(triggered=mx3_tr[4]["triggered"], f_ELN=mx3_tr[4]["f_ELN"]))
        mx3_un = bc.closure_qiu25_MX(ic2_avg, use_trigger=False)
        rec3("Qiu25_MX_untrig_2fAvg", mx3_un[:4], extra=dict(triggered=mx3_tr[4]["triggered"], f_ELN=mx3_un[4]["f_ELN"]))
        # Also e-tau only 2-flavor (ignoring mu!)
        _, _, _, Get = bc.crossing_depth(ic3["fe"], ic3["feb"], ic3["ft"], ic3["ftb"], dv, dE)
        ic2_et = dict(v=v, dv=dv, E=E, dE=dE, fe=ic3["fe"], feb=ic3["feb"], fx=ic3["ft"], fxb=ic3["ftb"])
        rec3("XW_pow12_etOnly", bc.apply_2f_Pv(ic2_et, bc.survival_pow12_2f(Get, v, dv)))

        # Save P_3x3 summary for 3F_BNS_demuon plotting/verification
        if "demuon" in name or "Cross1" in name:
            row["Pv3_avg_emu"] = dict(v=v.tolist(), Pee=P_qke[:,0,0].tolist(), Pem=P_qke[:,0,1].tolist(),
                                      Pet=P_qke[:,0,2].tolist(), Pmm=P_qke[:,1,1].tolist(), Ptt=P_qke[:,2,2].tolist())

        q = row["closures"]["QKE_3f"]
        bx = row["closures"]["LNZJY25_box"]
        p12 = row["closures"]["LNZJY25_pow12"]
        ak = row["closures"]["Akaho26_2fAvg"]
        print(f"   dv={dv_pairs} dQ(QKE={q['dQ_rel']:+.3f} box={bx['dQ_rel']:+.3f} p12={p12['dQ_rel']:+.3f} ak={ak['dQ_rel']:+.3f}) "
              f"Ye(QKE={q['Ye_eq']:.4f} box={bx['Ye_eq']:.4f} p12={p12['Ye_eq']:.4f}) "
              f"P_rms(box={row['P_rms_box']:.4f}, p12={row['P_rms_pow12']:.4f}) "
              f"B3=[{b3_u['dQ_rel_min']:+.3f},{b3_u['dQ_rel_max']:+.3f}]", flush=True)
        results.append(row)
    (RES / "stage_B_3f_pure.json").write_text(json.dumps(results, indent=2))
    print(f"Saved {RES / 'stage_B_3f_pure.json'}", flush=True)


def run_stage_C(skip_existing=False):
    print("\n=== STAGE C: Full multi-energy 2f-full (omega != 0, NO & IO) ===", flush=True)
    # (name, kw, Ye_ref, L, tend, Nr, Nv, NE, mu, dm2, mo)
    cases = [
        # 2608.06464 Table 1 NC validation (slow flavor conversion, NO vs IO)
        ("V_NC_NO",          dict(n=(0.60,0.44,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(0,0,0)), 0.5, 24.0, 32.0, 240, 60, 30, 63.0, 1e-3, "NO"),
        ("V_NC_IO",          dict(n=(0.60,0.44,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(0,0,0)), 0.5, 24.0, 32.0, 240, 60, 30, 63.0, 1e-3, "IO"),
        # 2608.06464 Table 1 DC validation (NO vs IO)
        ("V_DC_NO",          dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(0,0,0)), 0.5, 2.0,  6.0,  240, 60, 30, 630.0, 1e-3, "NO"),
        ("V_DC_IO",          dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(0,0,0)), 0.5, 2.0,  6.0,  240, 60, 30, 630.0, 1e-3, "IO"),
        # Non-separable asymmetric (with vacuum term: NO & IO)
        ("NS_DC_asym_NO",    dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0)), 0.5, 2.0, 6.0, 240, 60, 30, 630.0, 1e-3, "NO"),
        ("NS_DC_asym_IO",    dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0)), 0.5, 2.0, 6.0, 240, 60, 30, 630.0, 1e-3, "IO"),
        # Hidden energy-localized crossing (dv_int=0, max_dv(E)=0.78!)
        ("NS_HC_NO",         dict(n=(0.60,0.45,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(2.0,0.0,0.0)), 0.5, 24.0, 32.0, 240, 60, 30, 63.0, 1e-3, "NO"),
        ("NS_HC_IO",         dict(n=(0.60,0.45,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(2.0,0.0,0.0)), 0.5, 24.0, 32.0, 240, 60, 30, 63.0, 1e-3, "IO"),
        # BNS negative-ELN with vacuum term (NO & IO)
        ("BNS_sym_115_NO",   dict(n=(0.46,0.60,0.40), T=(6.0,7.5,9.0), sig2=(0.20,0.55,0.20), beta=(0,0,0)), 0.25, 2.0, 6.0, 240, 60, 30, 630.0, 1e-3, "NO"),
        ("BNS_disk_inv_NO",  dict(n=(0.45,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.55,0.20,0.20), beta=(0,0,0)), 0.25, 2.0, 6.0, 240, 60, 30, 630.0, 1e-3, "NO"),
        ("BNS_disk_inv_ns_NO", dict(n=(0.45,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0)), 0.25, 2.0, 6.0, 240, 60, 30, 630.0, 1e-3, "NO"),
    ]
    results = []
    for name, kw, ye_ref, L, tend, Nr, Nv, NE, mu, dm2, mo in cases:
        adv_c = "weno5" if mu <= 100.0 else "fd4"
        ko_c = "0.0" if adv_c == "weno5" else "0.5"
        print(f"-> {name} (adv={adv_c}, mu={mu}, mo={mo}, L={L}, tend={tend}, {Nr}x{Nv}x{NE})", flush=True)
        pref = TMP / f"C_{name}"
        args = ["--mode", "2f-full", "--adv", adv_c, "--eps_ko", ko_c, "--Nr", Nr, "--Nv", Nv, "--NE", NE,
                "--L", L, "--tend", tend, "--mu", mu, "--dm2", dm2, "--theta", 1e-3, "--mo", mo,
                "--avg_window", tend / 3.0, "--threads", THREADS] + ic_to_args(kw)
        meta = run_cmd(args, pref, skip_existing=skip_existing)
        d = load_dist(pref)
        ic = dict(v=d["v"], dv=d["dv"], E=d["E"], dE=d["dE"],
                  fe=d["fe0"], feb=d["feb0"], fx=d["fx0"], fxb=d["fxb0"])
        row = eval_2f_case(name, ic, ye_ref, dist_qke=d, meta=meta,
                           extra_info=dict(mu=mu, dm2=dm2, mo=mo))
        # Also evaluate GT26_slow for NC/HC cases!
        # Compute effective survival P_eff(E) = int dv (fe - fx0)/(fe0 - fx0) for diagnostics
        num_e = np.sum((d["fe"] - d["fx0"]) * d["dv"], axis=0)
        den_e = np.sum((d["fe0"] - d["fx0"]) * d["dv"], axis=0)
        num_eb = np.sum((d["feb"] - d["fxb0"]) * d["dv"], axis=0)
        den_eb = np.sum((d["feb0"] - d["fxb0"]) * d["dv"], axis=0)
        row["Peff_E"] = dict(E=d["E"].tolist(),
                             P_nue=np.where(np.abs(den_e) > 1e-12, num_e / den_e, np.nan).tolist(),
                             P_nueb=np.where(np.abs(den_eb) > 1e-12, num_eb / den_eb, np.nan).tolist())
        # Angle-integrated spectra for plotting
        row["spectra"] = dict(E=d["E"].tolist(),
                              S_e0=np.sum(d["fe0"]*d["dv"], axis=0).tolist(),
                              S_e=np.sum(d["fe"]*d["dv"], axis=0).tolist(),
                              S_eb0=np.sum(d["feb0"]*d["dv"], axis=0).tolist(),
                              S_eb=np.sum(d["feb"]*d["dv"], axis=0).tolist(),
                              S_x0=np.sum(d["fx0"]*d["dv"], axis=0).tolist())
        q = row["closures"]["QKE"]
        p12 = row["closures"]["XW_pow12"]
        print(f"   dv={row['dv_int']:.3f} <Ee>:{row['Ee0']:.2f}->{q['Ee']:.2f} <Eeb>:{row['Eeb0']:.2f}->{q['Eeb']:.2f} "
              f"dQ(QKE={q['dQ_rel']:+.3f} pow12={p12['dQ_rel']:+.3f}) Ye(QKE={q['Ye_eq']:.4f} pow12={p12['Ye_eq']:.4f}) "
              f"Lz_drift={meta['Lz_drift']:.2e} min_eig={meta['min_eig']:.2e}", flush=True)
        results.append(row)
    (RES / "stage_C_2f_full.json").write_text(json.dumps(results, indent=2))
    print(f"Saved {RES / 'stage_C_2f_full.json'}", flush=True)


def run_stage_D():
    print("\n=== STAGE D: Convergence, Cross-Scheme, Box-Size, Seed & Theorem Tests ===", flush=True)
    out = dict(conv_2f_pure=[], conv_3f_pure=[], conv_2f_full=[], theorem_test={}, quad_conv=[])
    dc_kw = dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(0,0,0))
    # 1. Pure 2f convergence on DC: Nr, Nv, L, CFL, scheme, seed
    ref_pref = TMP / "D_2fp_ref"
    ref_meta = run_cmd(["--mode","2f-pure","--adv","weno5","--Nr",800,"--Nv",150,"--NE",30,
                        "--L",2.0,"--tend",6.0,"--mu",630.0,"--avg_window",2.0,"--threads",THREADS] + ic_to_args(dc_kw), ref_pref)
    v_ref, G_ref, _, P_ref = load_pv2(ref_pref)
    dv_ref = 2.0 / 150; _, _, E_ref, dE_ref = bc.build_grids(150, 30)
    ic_ref = bc.make_2f_ic(v_ref, dv_ref, E_ref, dE_ref, **dc_kw)
    o0_ref = bc.observables(ic_ref["fe"], ic_ref["feb"], v_ref, dv_ref, E_ref, dE_ref, 0.5)

    configs_2fp = [
        ("Nr200_Nv100_weno5", "weno5", 0.0, 200, 100, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv100_weno5", "weno5", 0.0, 400, 100, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv150_weno5", "weno5", 0.0, 400, 150, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv225_weno5", "weno5", 0.0, 400, 225, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr800_Nv150_weno5", "weno5", 0.0, 800, 150, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv100_L4",    "weno5", 0.0, 800, 100, 4.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv100_t12",   "weno5", 0.0, 400, 100, 2.0, 12.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv100_halfdt","weno5", 0.0, 400, 100, 2.0, 6.0, 0.175, 0.4, 42, 1e-3),
        ("Nr400_Nv100_seed123","weno5",0.0, 400, 100, 2.0, 6.0, 0.35, 0.8, 123, 1e-3),
        ("Nr400_Nv100_amp1e5","weno5", 0.0, 400, 100, 2.0, 6.0, 0.35, 0.8, 42, 1e-5),
        ("Nr400_Nv100_fd4_k05","fd4",  0.5, 400, 100, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
        ("Nr400_Nv100_fd4_k10","fd4",  1.0, 400, 100, 2.0, 6.0, 0.35, 0.8, 42, 1e-3),
    ]
    # Also check BNS_disk_inv convergence (had P_min=0.385, avg_norm=0.409!)
    inv_kw = dict(n=(0.45,0.58,0.35), T=(4.5,5.5,7.5), sig2=(0.55,0.20,0.20), beta=(0,0,0))
    out["conv_BNS_disk_inv"] = []
    for tag, adv, ko, Nr, Nv in [("400_100_weno5","weno5",0.0,400,100), ("800_150_weno5","weno5",0.0,800,150), ("400_100_fd4_k05","fd4",0.5,400,100)]:
        pref = TMP / f"D_inv_{tag}"
        meta = run_cmd(["--mode","2f-pure","--adv",adv,"--eps_ko",ko,"--Nr",Nr,"--Nv",Nv,"--NE",30,
                        "--L",1.5,"--tend",4.5,"--mu",630.0,"--avg_window",1.5,"--threads",THREADS] + ic_to_args(inv_kw), pref)
        v, _, _, P = load_pv2(pref); dv = 2.0/Nv; _, _, E, dE = bc.build_grids(Nv, 30)
        ic = bc.make_2f_ic(v, dv, E, dE, **inv_kw)
        o0 = bc.observables(ic["fe"], ic["feb"], v, dv, E, dE, 0.25)
        fe, feb, _, _ = bc.apply_2f_Pv(ic, P); o = bc.observables(fe, feb, v, dv, E, dE, 0.25)
        out["conv_BNS_disk_inv"].append(dict(tag=tag, adv=adv, Nr=Nr, Nv=Nv, dQ_rel=(o["Qdot"]-o0["Qdot"])/o0["Qdot"],
                                             Ye_eq=o["Ye_eq"], P_min=float(P.min()), P_max=float(P.max()),
                                             Lz_drift=meta["Lz_drift"], min_norm=meta["min_norm"], max_norm=meta["max_norm"], avg_norm=meta["avg_norm"]))
    for tag, adv, ko, Nr, Nv, L, tend, cfl, cfl_h, seed, amp in configs_2fp:
        pref = TMP / f"D_2fp_{tag}"
        if tag == "Nr800_Nv150_weno5":
            meta, v, P = ref_meta, v_ref, P_ref
        else:
            meta = run_cmd(["--mode","2f-pure","--adv",adv,"--eps_ko",ko,"--Nr",Nr,"--Nv",Nv,"--NE",30,
                            "--L",L,"--tend",tend,"--mu",630.0,"--cfl",cfl,"--cfl_h",cfl_h,
                            "--seed",seed,"--seed_amp",amp,"--avg_window",2.0,"--threads",THREADS] + ic_to_args(dc_kw), pref)
            v, _, _, P = load_pv2(pref)
        dv = 2.0 / Nv; _, _, E, dE = bc.build_grids(Nv, 30)
        ic = bc.make_2f_ic(v, dv, E, dE, **dc_kw)
        o0 = bc.observables(ic["fe"], ic["feb"], v, dv, E, dE, 0.5)
        fe, feb, _, _ = bc.apply_2f_Pv(ic, P)
        o = bc.observables(fe, feb, v, dv, E, dE, 0.5)
        P_interp = np.interp(v_ref, v, P)
        rms = float(np.sqrt(np.mean((P_interp - P_ref)**2)))
        out["conv_2f_pure"].append(dict(
            tag=tag, adv=adv, ko=ko, Nr=Nr, Nv=Nv, L=L, dr=L/Nr, tend=tend, cfl=cfl, seed=seed, amp=amp,
            dQ_rel=(o["Qdot"]-o0["Qdot"])/o0["Qdot"], Ye_eq=o["Ye_eq"], Ee=o["Ee"], Eeb=o["Eeb"],
            P_min=float(P.min()), P_max=float(P.max()), P_rms_vs_ref=rms,
            Lz_drift=meta["Lz_drift"], min_norm=meta["min_norm"], max_norm=meta["max_norm"], avg_norm=meta["avg_norm"]
        ))

    # 2. Exact propagator theorem test: 2f-full(dm2=0) vs 2f-pure on NS_DC_asym!
    ns_kw = dict(n=(0.60,0.46,0.40), T=(6.0,7.5,9.0), sig2=(0.55,0.20,0.20), beta=(2.0,0.5,0.0))
    m_pf = run_cmd(["--mode","2f-full","--adv","weno5","--Nr",160,"--Nv",40,"--NE",20,
                    "--L",2.0,"--tend",3.0,"--mu",630.0,"--dm2",0.0,"--theta",0.0,"--mo","NO",
                    "--avg_window",0.0,"--threads",THREADS] + ic_to_args(ns_kw), TMP / "D_thm_full")
    m_pp = run_cmd(["--mode","2f-pure","--adv","weno5","--Nr",160,"--Nv",40,"--NE",20,
                    "--L",2.0,"--tend",3.0,"--mu",630.0,
                    "--avg_window",0.0,"--threads",THREADS] + ic_to_args(ns_kw), TMP / "D_thm_pure")
    # Also note seeds differ in RNG calls between 2f-full and 2f-pure, so compare spatial-averaged observables!
    df_t = load_dist(TMP / "D_thm_full")
    vp, _, P_fin_p, _ = load_pv2(TMP / "D_thm_pure")
    ic_t = bc.make_2f_ic(vp, 2.0/40, df_t["E"], df_t["dE"], **ns_kw)
    fe_p, feb_p, _, _ = bc.apply_2f_Pv(ic_t, P_fin_p)
    o_f = bc.observables(df_t["fe_fin"], df_t["feb_fin"], vp, 2.0/40, df_t["E"], df_t["dE"], 0.5)
    o_p = bc.observables(fe_p, feb_p, vp, 2.0/40, df_t["E"], df_t["dE"], 0.5)
    o_0 = bc.observables(ic_t["fe"], ic_t["feb"], vp, 2.0/40, df_t["E"], df_t["dE"], 0.5)
    # Check pointwise E-independence of effective P_eff(v, E) inside 2f-full(dm2=0)!
    num_ve = df_t["fe_fin"] - ic_t["fx"]
    den_ve = ic_t["fe"] - ic_t["fx"]
    mask = np.abs(den_ve) > 1e-4 * np.max(np.abs(den_ve))
    P_ve = np.where(mask, num_ve / np.where(mask, den_ve, 1.0), np.nan)
    P_v_std = []
    for iv in range(len(vp)):
        row_ok = P_ve[iv, mask[iv]]
        if len(row_ok) >= 3:
            P_v_std.append(float(np.std(row_ok)))
    out["theorem_test"] = dict(
        dQ_2f_full_dm2_0=(o_f["Qdot"]-o_0["Qdot"])/o_0["Qdot"],
        dQ_2f_pure=(o_p["Qdot"]-o_0["Qdot"])/o_0["Qdot"],
        Ye_2f_full_dm2_0=o_f["Ye_eq"], Ye_2f_pure=o_p["Ye_eq"],
        max_E_std_of_P_vE=float(np.max(P_v_std)) if P_v_std else None,
        median_E_std_of_P_vE=float(np.median(P_v_std)) if P_v_std else None,
        note="Identical-seed tiny differences arise solely from RNG ordering of perpendicular seed; E-independence check uses P_eff(v,E) spread within 2f-full(dm2=0)."
    )

    # 3. 3-flavor convergence on 3F_BNS_demuon
    csv_s = lambda x: ",".join(str(v) for v in x)
    n6 = (0.45,0.55,0.65,0.25,0.35,0.35); T6 = (4.5,5.5,6.5,7.0,7.5,7.5); s6 = (0.55,0.20,0.35,0.25,0.20,0.20)
    for tag, adv, ko, Nr, Nv in [("200_60_weno5","weno5",0,200,60), ("300_80_weno5","weno5",0,300,80),
                                  ("200_60_fd4_k05","fd4",0.5,200,60)]:
        pref = TMP / f"D_3f_{tag}"
        meta = run_cmd(["--mode","3f-pure","--adv",adv,"--eps_ko",ko,"--Nr",Nr,"--Nv",Nv,"--NE",30,
                        "--L",3.0,"--tend",9.0,"--mu",100.0,"--avg_window",3.0,"--threads",THREADS,
                        "--n3",csv_s(n6),"--T3",csv_s(T6),"--sig2_3",csv_s(s6)], pref)
        v, _, P = load_pv3(pref); dv = 2.0/Nv; _, _, E, dE = bc.build_grids(Nv, 30)
        ic3 = bc.make_3f_ic(v, dv, E, dE, n6, T6, s6)
        o0 = bc.observables(ic3["fe"], ic3["feb"], v, dv, E, dE, 0.25)
        f6 = bc.apply_3f_Pv(ic3, P); o = bc.observables(f6[0], f6[1], v, dv, E, dE, 0.25)
        out["conv_3f_pure"].append(dict(tag=tag, adv=adv, Nr=Nr, Nv=Nv, dQ_rel=(o["Qdot"]-o0["Qdot"])/o0["Qdot"],
                                        Ye_eq=o["Ye_eq"], dL=[meta["dLe"],meta["dLm"],meta["dLt"]],
                                        min_P=meta["min_P"], avg_tr2=meta["avg_tr2"], max_tr2=meta["max_tr2"]))

    # 4. 2f-full convergence on NS_HC_NO (energy-grid sensitivity NE=15,30,45 + spatial 240x60 vs 360x90)
    hc_kw = dict(n=(0.60,0.45,0.40), T=(6.0,7.5,9.0), sig2=(0.30,0.20,0.20), beta=(2.0,0.0,0.0))
    for tag, adv, ko, Nr, Nv, NE in [("240_60_15_fd4","fd4","0.5","240","60","15"), ("240_60_30_fd4","fd4","0.5","240","60","30"),
                                      ("240_60_45_fd4","fd4","0.5","240","60","45"), ("360_90_30_fd4","fd4","0.5","360","90","30")]:
        pref = TMP / f"D_hc_{tag}"
        meta = run_cmd(["--mode","2f-full","--adv",adv,"--eps_ko",ko,"--Nr",Nr,"--Nv",Nv,"--NE",NE,
                        "--L",24.0,"--tend",32.0,"--mu",63.0,"--dm2",1e-3,"--theta",1e-3,"--mo","NO",
                        "--avg_window",10.0,"--threads",THREADS] + ic_to_args(hc_kw), pref)
        d = load_dist(pref)
        o0 = bc.observables(d["fe0"], d["feb0"], d["v"], d["dv"], d["E"], d["dE"], 0.5)
        o = bc.observables(d["fe"], d["feb"], d["v"], d["dv"], d["E"], d["dE"], 0.5)
        out["conv_2f_full"].append(dict(tag=tag, Nr=int(Nr), Nv=int(Nv), NE=int(NE),
                                        dQ_rel=(o["Qdot"]-o0["Qdot"])/o0["Qdot"], Ye_eq=o["Ye_eq"],
                                        Ee=o["Ee"], Eeb=o["Eeb"], Lz_drift=meta["Lz_drift"], min_eig=meta["min_eig"]))

    # 5. Quadrature convergence of exact LP bounds (Nv, NE)
    for Nv_q, NE_q in [(75, 15), (150, 30), (300, 60), (600, 120)]:
        vq, dvq, Eq, dEq = bc.build_grids(Nv_q, NE_q)
        icq = bc.make_2f_ic(vq, dvq, Eq, dEq, **dc_kw)
        bq_p = bc.compute_2f_bounds(icq, 0.5, s_max=0.5)
        bq_u = bc.compute_2f_bounds(icq, 0.5, s_max=1.0)
        out["quad_conv"].append(dict(Nv=Nv_q, NE=NE_q, pass_max=bq_p["dQ_rel_max"], unit_max=bq_u["dQ_rel_max"],
                                     unit_Ye_max=bq_u["Ye_eq_max"], multiE_min=bq_u["dQ_rel_multiE_min"],
                                     multiE_max=bq_u["dQ_rel_multiE_max"]))

    (RES / "stage_D_convergence.json").write_text(json.dumps(out, indent=2))
    print(f"Saved {RES / 'stage_D_convergence.json'}", flush=True)


def main():
    global THREADS
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["A", "B", "C", "D", "all"])
    ap.add_argument("--skip-existing", action="store_true")
    ap.add_argument("--threads", type=int, default=THREADS)
    args = ap.parse_args()
    THREADS = max(1, args.threads)
    if args.stage in ("A", "all"): run_stage_A(args.skip_existing)
    if args.stage in ("B", "all"): run_stage_B(args.skip_existing)
    if args.stage in ("C", "all"): run_stage_C(args.skip_existing)
    if args.stage in ("D", "all"): run_stage_D()


if __name__ == "__main__":
    main()
