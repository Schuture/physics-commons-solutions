"""Suites 3, 4, 5: 2D/3D BZ check, 7-band CB1-CB2 Floquet resonance, KP-TDSE cross-check, and convergence tables."""
import json, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from params_theory import EV, init_mgo_params, compute_all_params
from run_suite12 import run_jobs, fit_eg_phase, fit_eg_spec, fmt

BIN_SBE = ".tmp/pc5953/mgo_sbe"
BIN_KP  = ".tmp/pc5953/kp_tdse"
OUT_DIR = "submission/PC-005953/data"
os.makedirs(OUT_DIR, exist_ok=True)

def run_kp_jobs(lines):
    out = subprocess.check_output([BIN_KP, "batch_stdin"], input="".join(lines).encode()).decode()
    res = []
    for blk in out.strip().split("JOB ")[1:]:
        rows = blk.strip().splitlines()
        pop = float(rows[0].split()[2])
        data = np.array([[float(x) for x in r.split()] for r in rows[1:]])
        res.append((pop, data))
    return res

def eval_sbe_general(nb, eg0_ev, vsp_ev, cb2_ev, deph_cb, F0, lam_nm, phi_deg,
                     dim, nk1, nk2, nk3, Nc=16, spc=128, T2_fs=2.0, eps=0.05, ntheta=4,
                     eg_lo_off=-0.4, eg_hi_off=0.8, eg_step=0.10, qmax_cap=28.0, use_inter=0):
    omega = 45.56335 / lam_nm
    phi = np.deg2rad(phi_deg)
    eg_w = eg0_ev / (omega * EV)
    qmin = max(2, int(np.floor(eg_w)) // 2 * 2)
    qmax = min(50, max(qmin + 12, int(np.ceil(qmax_cap / (omega * EV))) // 2 * 2))
    eg_grid = np.round(np.arange(eg0_ev + eg_lo_off, eg0_ev + eg_hi_off + 1e-9, eg_step), 4)
    if not np.any(np.abs(eg_grid - eg0_ev) < 1e-6):
        eg_grid = np.sort(np.append(eg_grid, eg0_ev))

    lines = [
        f"T {nb} {eg0_ev} {vsp_ev} {cb2_ev} 0 {deph_cb} {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 {dim} {nk1} {nk2} {nk3} {qmin} {qmax} 2 {ntheta} {use_inter}\n",
        f"T {nb} {eg0_ev} {vsp_ev} {cb2_ev} 4 {deph_cb} {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 {dim} {nk1} {nk2} {nk3} {qmin} {qmax} 2 {ntheta} 0\n",
    ]
    for eg in eg_grid:
        lines.append(f"T {nb} {eg0_ev} {vsp_ev} {cb2_ev} 3 {deph_cb} {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} {eg - eg0_ev:.6f} {dim} {nk1} {nk2} {nk3} {qmin} {qmax} 2 {ntheta} 0\n")
    res = run_jobs(lines)
    pop, df_f = res[0]
    df_a = res[1][1]
    mdfs = [r[1] for r in res[2:]]
    i0 = int(np.argmin(np.abs(eg_grid - eg0_ev)))
    df_u = mdfs[i0]
    ff = fit_eg_phase(df_f, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    fu = fit_eg_phase(df_u, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    fa = fit_eg_phase(df_a, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    A, B = df_f[:, 1], df_f[:, 2]
    mask = (B >= 1e-3 * np.max(B)) & (B / (A + 1e-30) >= 0.05) if np.max(B) > 0 else np.zeros(len(B), bool)
    dphi_fu = float(np.sqrt(np.mean(np.angle(np.exp(1j * (df_f[mask, 3] - df_u[mask, 3])))**2))) if np.sum(mask) > 0 else np.nan
    dphi_au = float(np.sqrt(np.mean(np.angle(np.exp(1j * (df_a[mask, 3] - df_u[mask, 3])))**2))) if np.sum(mask) > 0 else np.nan
    nb_tp = 7 if nb == 7 else 4
    p_tp = init_mgo_params(nb_tp, eg0_ev, vsp_ev, cb2_ev)
    tp = compute_all_params(F0, omega, phi, p_tp, nb_tp)
    return dict(
        nb=nb, eg0_ev=eg0_ev, vsp_ev=vsp_ev, cb2_ev=cb2_ev, deph_cb=deph_cb,
        F0=F0, lam_nm=lam_nm, omega_au=omega, phi_deg=phi_deg,
        dim=dim, nk=[nk1, nk2, nk3], Nc=Nc, spc=spc, T2_fs=T2_fs, eps=eps, ntheta=ntheta,
        pop_end=pop, fit_full=ff, fit_undr=fu, fit_adia=fa,
        rms_dphi_fu=dphi_fu, rms_dphi_au=dphi_au, params=tp
    )

def eval_kp_point(Npw, nb_act, F0, lam_nm, Nc=12, spc=128, T2_fs=2.0, eps=0.05, ntheta=4, Nk=32,
                  eg_lo_off=-0.4, eg_hi_off=0.8, eg_step=0.10):
    eg0_ev = 7.8
    omega = 45.56335 / lam_nm
    qmin = max(2, int(np.floor(eg0_ev / (omega * EV))) // 2 * 2)
    qmax = min(32, qmin + 16)
    eg_grid = np.round(np.arange(eg0_ev + eg_lo_off, eg0_ev + eg_hi_off + 1e-9, eg_step), 4)
    if not np.any(np.abs(eg_grid - eg0_ev) < 1e-6):
        eg_grid = np.sort(np.append(eg_grid, eg0_ev))
    lines = [
        f"{Npw} {nb_act} 0 {eg0_ev} {F0} {omega:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 {Nk} {qmin} {qmax} 2 {ntheta}\n",
        f"{Npw} {nb_act} 2 {eg0_ev} {F0} {omega:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 {Nk} {qmin} {qmax} 2 {ntheta}\n",
    ]
    for eg in eg_grid:
        lines.append(f"{Npw} {nb_act} 1 {eg0_ev} {F0} {omega:.8f} {eps} {Nc} {spc} {T2_fs} {eg - eg0_ev:.6f} {Nk} {qmin} {qmax} 2 {ntheta}\n")
    res = run_kp_jobs(lines)
    pop, df_f = res[0]
    df_a = res[1][1]
    mdfs = [r[1] for r in res[2:]]
    i0 = int(np.argmin(np.abs(eg_grid - eg0_ev)))
    df_u = mdfs[i0]
    ff = fit_eg_phase(df_f, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    fu = fit_eg_phase(df_u, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    fa = fit_eg_phase(df_a, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    A, B = df_f[:, 1], df_f[:, 2]
    mask = (B >= 1e-3 * np.max(B)) & (B / (A + 1e-30) >= 0.05) if np.max(B) > 0 else np.zeros(len(B), bool)
    dphi_fu = float(np.sqrt(np.mean(np.angle(np.exp(1j * (df_f[mask, 3] - df_u[mask, 3])))**2))) if np.sum(mask) > 0 else np.nan
    return dict(Npw=Npw, nb_act=nb_act, F0=F0, lam_nm=lam_nm, Nc=Nc, spc=spc, Nk=Nk,
                pop_end=pop, fit_full=ff, fit_undr=fu, fit_adia=fa, rms_dphi_fu=dphi_fu)

def main():
    t0 = time.time()
    # === Suite 3a: Full 2D (001) angle scan + Full 3D FCC BZ check ===
    print("=== Suite 3a: 2D (001) angle scan (3b 12x12) + 3D BZ check (4b 10x10x10) ===", flush=True)
    s3a = []
    for phi_deg in [0.0, 15.0, 30.0, 45.0]:
        for F0 in [0.009, 0.015, 0.021, 0.028]:
            rec = eval_sbe_general(3, 7.8, 1.90, 0.0, 0, F0, 1300, phi_deg, 2, 12, 12, 1,
                                   eg_lo_off=-0.2, eg_hi_off=0.4, eg_step=0.075, qmax_cap=22.0)
            s3a.append(rec)
            print("  2D " + fmt(rec), flush=True)
    for F0 in [0.009, 0.015, 0.021]:
        rec = eval_sbe_general(4, 7.8, 1.90, 0.0, 0, F0, 1300, 0.0, 3, 10, 10, 10,
                               eg_lo_off=-0.2, eg_hi_off=0.4, eg_step=0.10, qmax_cap=20.0)
        s3a.append(rec)
        print("  3D " + fmt(rec), flush=True)
    with open(f"{OUT_DIR}/suite3a_2d_3d.json", "w") as f:
        json.dump(s3a, f, indent=1)
    print(f"Suite 3a done in {time.time()-t0:.1f}s\n", flush=True)

    # === Suite 3b: 7-band MgO (CB1-CB2 Floquet resonance!) ===
    t1 = time.time()
    print("=== Suite 3b: 7-band MgO (CB2-CB1=1.27 eV at X) ===", flush=True)
    s3b = []
    for lam in [800, 1300]:
        for F0 in [0.009, 0.015, 0.022, 0.028]:
            rec = eval_sbe_general(7, 7.8, 1.90, 0.0, 0, F0, lam, 0.0, 1, 32, 1, 1,
                                   eg_lo_off=-0.3, eg_hi_off=0.6, eg_step=0.10, qmax_cap=22.0)
            s3b.append(rec)
            print("  7b " + fmt(rec), flush=True)
    # CB2-shift scan at 800 nm (hbar*omega = 1.55 eV), F0 = 0.020: tunes CB1-CB2 across 1-photon resonance!
    for cb2_ev in [-0.5, 0.0, 0.8, 4.0]:
        rec = eval_sbe_general(7, 7.8, 1.90, cb2_ev, 0, 0.020, 800, 0.0, 1, 32, 1, 1,
                               eg_lo_off=-0.3, eg_hi_off=0.6, eg_step=0.10, qmax_cap=22.0)
        s3b.append(rec)
        print(f"  7b cb2={cb2_ev:+.1f} " + fmt(rec), flush=True)
    # Also test deph_cb = 1 (dephase CB1-CB2 coherence too)
    rec = eval_sbe_general(7, 7.8, 1.90, 0.0, 1, 0.020, 800, 0.0, 1, 32, 1, 1,
                           eg_lo_off=-0.3, eg_hi_off=0.6, eg_step=0.10, qmax_cap=22.0)
    s3b.append(rec)
    print("  7b deph_cb=1 " + fmt(rec), flush=True)
    with open(f"{OUT_DIR}/suite3b_7band.json", "w") as f:
        json.dump(s3b, f, indent=1)
    print(f"Suite 3b done in {time.time()-t1:.1f}s\n", flush=True)

    # === Suite 5: Complete convergence & sensitivity tables (+ one size beyond!) ===
    t2 = time.time()
    print("=== Suite 5: Convergence tables (at lam=1300 nm, phi=0, F0=0.018 a.u.) ===", flush=True)
    s5 = dict(Nk=[], spc=[], T2=[], Nc=[], eps=[], ntheta=[], dim2_Nk=[], kp_Npw=[])
    base = dict(nb=2, eg0_ev=7.8, vsp_ev=1.90, cb2_ev=0.0, deph_cb=0, F0=0.018, lam_nm=1300, phi_deg=0.0,
                dim=1, nk1=64, nk2=1, nk3=1, Nc=16, spc=128, T2_fs=2.0, eps=0.05, ntheta=4,
                eg_lo_off=-0.3, eg_hi_off=0.5, eg_step=0.05, qmax_cap=24.0)
    for Nk in [32, 64, 128, 256]:
        kw = dict(base, nk1=Nk); r = eval_sbe_general(**kw); s5["Nk"].append(r); print(f"  Nk={Nk:3d}: " + fmt(r), flush=True)
    for spc in [64, 128, 256, 512]:
        kw = dict(base, spc=spc); r = eval_sbe_general(**kw); s5["spc"].append(r); print(f"  spc={spc:3d}: " + fmt(r), flush=True)
    for T2 in [1.5, 2.0, 3.0, 5.0]:
        kw = dict(base, T2_fs=T2); r = eval_sbe_general(**kw); s5["T2"].append(r); print(f"  T2={T2:3.1f}: " + fmt(r), flush=True)
    for Nc in [10, 12, 16, 24]:
        kw = dict(base, Nc=Nc); r = eval_sbe_general(**kw); s5["Nc"].append(r); print(f"  Nc={Nc:2d}: " + fmt(r), flush=True)
    for eps in [0.01, 0.02, 0.05, 0.08]:
        kw = dict(base, eps=eps); r = eval_sbe_general(**kw); s5["eps"].append(r); print(f"  eps={eps:.2f}: " + fmt(r), flush=True)
    for nth in [4, 8, 16]:
        kw = dict(base, ntheta=nth); r = eval_sbe_general(**kw); s5["ntheta"].append(r); print(f"  ntheta={nth:2d}: " + fmt(r), flush=True)
    for N2 in [8, 12, 16, 24]:
        kw = dict(base, nb=3, dim=2, nk1=N2, nk2=N2, eg_step=0.10)
        r = eval_sbe_general(**kw); s5["dim2_Nk"].append(r); print(f"  2D {N2}x{N2}: " + fmt(r), flush=True)
    with open(f"{OUT_DIR}/suite5_convergence.json", "w") as f:
        json.dump(s5, f, indent=1)
    print(f"Suite 5 done in {time.time()-t2:.1f}s\n", flush=True)

    # === Suite 4: Independent 1D Kronig-Penney plane-wave TDSE ===
    t3 = time.time()
    print("=== Suite 4: 1D Kronig-Penney plane-wave TDSE (Npw=21, plus Npw=31,41 conv) ===", flush=True)
    s4 = []
    for F0 in [0.008, 0.014, 0.020, 0.026]:
        r = eval_kp_point(21, 5, F0, 1300, Nc=12, spc=128, T2_fs=2.0, eps=0.05, ntheta=4, Nk=32,
                          eg_lo_off=-0.3, eg_hi_off=0.5, eg_step=0.10)
        s4.append(r)
        ff = r["fit_full"]
        print(f"  KP21 lam=1300 F={F0:.3f}: pop={r['pop_end']:.2e} P={ff.get('P',np.nan):.3f} sig0={ff.get('sigma_F0',np.nan):.3f} rmse={ff.get('rmse',np.nan):.3f} dPhi={r['rms_dphi_fu']:.3f}", flush=True)
    # Plane-wave convergence check at F0=0.014
    for Npw in [31, 41]:
        r = eval_kp_point(Npw, 5, 0.014, 1300, Nc=12, spc=128, T2_fs=2.0, eps=0.05, ntheta=4, Nk=32,
                          eg_lo_off=-0.3, eg_hi_off=0.5, eg_step=0.10)
        s4.append(r)
        ff = r["fit_full"]
        print(f"  KP{Npw} lam=1300 F=0.014: pop={r['pop_end']:.2e} P={ff.get('P',np.nan):.3f} dPhi={r['rms_dphi_fu']:.3f}", flush=True)
    with open(f"{OUT_DIR}/suite4_kp_tdse.json", "w") as f:
        json.dump(s4, f, indent=1)
    print(f"Suite 4 done in {time.time()-t3:.1f}s\n", flush=True)
    print(f"ALL Suites 3+4+5 finished in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
