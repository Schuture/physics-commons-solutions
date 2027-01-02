#!/usr/bin/env python3
"""
1.5D Oblique Compressible EBM-MHD Experiment Suite for PC-008983:
  1D-A: Pancaking & Lambda = A0^2 * alpha0 master threshold sweep (linearly polarized vs pre-polarized arc vs Parker spiral)
  1D-B: (eps0, beta0) polarization-diagnostic sweep with multi-wavelength carrier (k_pkt=4) & PDI seed noise
  1D-C: Early-stage non-constant-|B| spherical-polarization relaxation vs beta0 (localized 1.5D oblique packet)
  1D-D: Resolution, dt, and hyperdiffusion convergence table (Nx = 256 -> 512 -> 1024, CFL 0.35 -> 0.175)
Uses max 4 worker processes x 1 thread = 4 cores total.
"""
import subprocess, json, os, sys, time, math
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(SCRIPT_DIR, "ebm_mhd")
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
TMP_DIR = os.path.join(os.environ.get("TMPDIR", ".tmp"), "ebm_runs_1d")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

ONLY_CONV = "--only-convergence" in sys.argv
NWORKERS = 2
for arg in sys.argv[1:]:
    if arg.startswith("--workers="):
        NWORKERS = int(arg.split("=", 1)[1])

def run_one(task):
    tag, args = task
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    cmd = [BIN] + [str(a) for a in args]
    try:
        out = subprocess.check_output(cmd, env=env, text=True, stderr=subprocess.STDOUT)
        for line in out.splitlines():
            if line.startswith("SUMMARY: "):
                d = json.loads(line[len("SUMMARY: "):])
                d["tag"] = tag
                return d
    except subprocess.CalledProcessError as e:
        for line in e.output.splitlines():
            if line.startswith("SUMMARY: "):
                d = json.loads(line[len("SUMMARY: "):])
                d["tag"] = tag
                return d
        return {"tag": tag, "ok": False, "error": e.output[-200:]}
    return {"tag": tag, "ok": False, "error": "no summary"}

t0_all = time.time()

# ==========================================================
# 1D-A: Pancaking & Lambda = A0^2 * alpha0 Master Threshold
# ==========================================================
tasks_A = []
A0_list = [0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.70]
al_list = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0]
for A0 in A0_list:
    for al in al_list:
        a_end = max(12.0, min(32.0, 2.5 * al))
        tag = f"lin_A{A0:.2f}_al{al:.1f}"
        tasks_A.append((tag, [
            "--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--alpha0", al,
            "--beta0", 0.5, "--psi0", 0.0, "--a_dot", 0.1, "--a_end", a_end,
            "--ic", "lin_oblique", "--k_pkt", 1, "--A0", A0,
            "--nu4", 2e-4, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
        ]))

# Matched pre-polarized arc_oblique slice (A0=0.35, 0.50)
for A0 in [0.35, 0.50]:
    for al in al_list:
        a_end = max(12.0, min(32.0, 2.5 * al))
        tag = f"arc_A{A0:.2f}_al{al:.1f}"
        tasks_A.append((tag, [
            "--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--alpha0", al,
            "--beta0", 0.5, "--psi0", 0.0, "--a_dot", 0.1, "--a_end", a_end,
            "--ic", "arc_oblique", "--A0", A0,
            "--nu4", 2e-4, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
        ]))

# Parker spiral slice (psi0 = 10, 20, 30 deg at A0 = 0.35; nu4=5e-4 for clean cusp stability)
for psi0 in [10.0, 20.0, 30.0]:
    for al in [1.5, 2.0, 3.0, 4.0, 6.0, 8.0]:
        tag = f"parker_psi{psi0:.0f}_A0.35_al{al:.1f}"
        tasks_A.append((tag, [
            "--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--alpha0", al,
            "--beta0", 0.5, "--psi0", psi0, "--a_dot", 0.1, "--a_end", 16.0,
            "--ic", "lin_oblique", "--k_pkt", 1, "--A0", 0.35,
            "--nu4", 5e-4, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
        ]))

if not ONLY_CONV:
    print(f"Running 1D-A ({len(tasks_A)} runs on {NWORKERS} cores)...")
    with ProcessPoolExecutor(max_workers=NWORKERS) as ex:
        res_A = list(ex.map(run_one, tasks_A))
    df_A = pd.DataFrame(res_A)
    df_A["Lambda"] = df_A["A0"]**2 * df_A["alpha0"]
    df_A.to_csv(f"{OUT_DIR}/sweep_1d_pancaking.csv", index=False)
    print(f"  1D-A done in {time.time()-t0_all:.1f}s. OK={df_A['ok'].sum()}/{len(df_A)}")

# ==========================================================
# 1D-B: (eps0, beta0) Polarization-Diagnostic Sweep (non-reversing radial seed)
#   A0 = 0.50, alpha0 = 8.0 (Lambda = 2.0 < Lambda_crit^sin = 4.861)
#   k_pkt = 4 so carrier k_par0 = 4, eps0 = a_dot / 4.0; noise = 5e-4 seeds PDI!
#   const_beta = 0 (adiabatic beta(a) = beta0*a^(2/3)) AND controlled const_beta = 1 slice
# ==========================================================
t1 = time.time()
tasks_B = []
eps_list = [0.01, 0.02, 0.04, 0.08, 0.15, 0.30, 0.60, 1.0, 1.5, 2.0, 3.0]
beta_list = [0.05, 0.10, 0.25, 0.50, 1.0, 1.5, 2.5, 5.0]
for cb_mode in [0]:
    bl = beta_list
    el = eps_list
    for eps0 in el:
        for beta0 in bl:
            kp = 4
            a_dot = eps0 * kp # since kx_ob = 1 and k_pkt = 4 => k_par0 = 4, vA0 = 1
            tag = f"win_cb{cb_mode}_e{eps0:.3f}_b{beta0:.2f}"
            tasks_B.append((tag, [
                "--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--alpha0", 8.0,
                "--beta0", beta0, "--const_beta", cb_mode, "--psi0", 0.0,
                "--a_dot", a_dot, "--a_end", 12.0,
                "--ic", "lin_oblique", "--k_pkt", kp, "--A0", 0.50,
                "--noise", 5e-4, "--seed", 77,
                "--nu4", 5e-4, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
            ]))

if not ONLY_CONV:
    print(f"Running 1D-B ({len(tasks_B)} runs on {NWORKERS} cores)...")
    with ProcessPoolExecutor(max_workers=NWORKERS) as ex:
        res_B = list(ex.map(run_one, tasks_B))
    df_B = pd.DataFrame(res_B)
    df_B["eps0"] = df_B["a_dot"] / 4.0
    df_B["const_beta"] = df_B["tag"].apply(lambda s: int(s.split("_")[1][2:]))
    df_B.to_csv(f"{OUT_DIR}/sweep_1d_window.csv", index=False)
    print(f"  1D-B done in {time.time()-t1:.1f}s. OK={df_B['ok'].sum()}/{len(df_B)}")

# ==========================================================
# 1D-C: Early-Stage Non-Constant-|B| Relaxation (Localized 1.5D Packet)
#   Non-expanding (a_dot=0) AND expanding (a_dot=0.05) across beta0
#   Lx = 16*pi, wpar = 1.5, k_pkt = 2, A0 = 0.35, theta0 = 45 deg (alpha0=1) and 70 deg (alpha0=2.75)
# ==========================================================
t2 = time.time()
tasks_C = []
for th_label, al in [("th45", 1.0), ("th70", 2.7475)]:
    for beta0 in [0.05, 0.10, 0.25, 0.50, 1.0, 1.5, 2.0, 3.0, 5.0]:
        ts_path = f"{TMP_DIR}/relax_{th_label}_b{beta0:.2f}.csv"
        snap_path = f"{TMP_DIR}/relax_snap_{th_label}_b{beta0:.2f}.csv"
        tag = f"relax_{th_label}_b{beta0:.2f}"
        # Run until t = 12.0 (several Alfven times along p_hat; box is 16*pi ~ 50.3 long so radiated waves separate cleanly!)
        tasks_C.append((tag, [
            "--dim", 1, "--Nx", 1024, "--Lx", 16.0 * math.pi, "--kx_ob", 1.0, "--alpha0", al,
            "--beta0", beta0, "--a_dot", 0.0, "--t_end", 12.0,
            "--ic", "lin_oblique_pkt", "--k_pkt", 2, "--wpar", 1.5, "--A0", 0.35,
            "--nu4", 1e-4, "--cfl", 0.35, "--diag_every", 5, "--threads", 1,
            "--out_ts", ts_path, "--out_snap", snap_path
        ]))

if not ONLY_CONV:
    print(f"Running 1D-C ({len(tasks_C)} runs on {NWORKERS} cores)...")
    with ProcessPoolExecutor(max_workers=NWORKERS) as ex:
        res_C = list(ex.map(run_one, tasks_C))
    # Analyze core vs radiated wave separation in each final snapshot!
    relax_rows = []
    for r in res_C:
        tag = r["tag"]
        parts = tag.split("_")
        th_label = parts[1]
        beta0 = r["beta0"]
        al = r["alpha0"]
        th = math.atan(al)
        cth, sth = math.cos(th), math.sin(th)
        s2 = 0.5 * (5.0 / 3.0) * beta0
        disc = math.sqrt((1.0 + s2)**2 - 4.0 * s2 * cth**2)
        cf = math.sqrt(0.5 * (1.0 + s2 + disc))
        cs = math.sqrt(0.5 * (1.0 + s2 - disc))
        snap = pd.read_csv(f"{TMP_DIR}/relax_snap_{th_label}_b{beta0:.2f}.csv")
        L = 16.0 * math.pi
        xi = snap["xi"].values
        i_peak = int(np.argmax(snap["Bz"].values**2))
        xi_core = xi[i_peak]
        dxi = np.abs(((xi - xi_core + 0.5 * L) % L) - 0.5 * L)
        core_mask = dxi < 3.0
        Bmag = snap["Bmag"].values
        dBx = snap["Bx"].values - 1.0
        dBy = snap["By"].values
        dBz = snap["Bz"].values
        dB2 = dBx**2 + dBy**2 + dBz**2
        B_bg = np.median(Bmag[dxi > 10.0])
        dBmag_core = np.sqrt(np.mean((Bmag[core_mask] - B_bg)**2))
        dB_core = np.sqrt(np.mean(dB2[core_mask]))
        CB_core = dBmag_core / max(dB_core, 1e-12)
        xi0 = xi - 0.5 * L
        dBz0 = math.sqrt(2.0) * 0.35 * np.exp(-0.5 * (xi0 / 1.5)**2) * np.cos(2.0 * xi0)
        m0 = np.abs(xi0) < 3.0
        CB_init = np.sqrt(np.mean((np.sqrt(1.0 + dBz0[m0]**2) - 1.0)**2)) / np.sqrt(np.mean(dBz0[m0]**2))
        drho_core = np.sqrt(np.mean((snap["rho"].values[core_mask] - 1.0)**2))
        relax_rows.append({
            "tag": tag, "theta_deg": math.degrees(th), "alpha0": al, "beta0": beta0,
            "cs": cs, "vAcos": cth, "cf": cf,
            "sep_s": abs(cth - cs), "sep_f": abs(cf - cth),
            "CB_init": CB_init, "CB_core_t12": CB_core, "CB_ratio": CB_core / CB_init,
            "CB_global_t12": r["final_CB"], "drho_core_t12": drho_core
        })
    df_C = pd.DataFrame(relax_rows)
    df_C.to_csv(f"{OUT_DIR}/sweep_1d_relaxation.csv", index=False)
    print(f"  1D-C done in {time.time()-t2:.1f}s.")

# ==========================================================
# 1D-D: Rigorous Resolution, dt, and Hyperdiffusion Convergence Table
# ==========================================================
t3 = time.time()
conv_cases = [
    # (case_name, A0, alpha0, beta0, eps0, k_pkt, noise, a_end)
    ("optimal_sb",  0.50, 8.0, 0.50, 0.15, 4, 5e-4, 12.0),
    ("near_thresh", 0.35, 8.0, 0.50, 0.10, 1, 0.0,  16.0),
    ("pdi_lowbeta", 0.50, 8.0, 0.10, 0.02, 4, 5e-4, 12.0),
    ("high_beta",   0.50, 8.0, 5.00, 0.15, 4, 5e-4, 12.0),
    ("non_wkb",     0.50, 8.0, 0.50, 2.00, 4, 5e-4, 12.0),
]
tasks_D = []
for cname, A0, al, b0, eps0, kp, ns, a_end in conv_cases:
    a_dot = eps0 * kp
    # 1. Nx convergence: 256 -> 512 -> 1024 (one size beyond relied-upon 512!)
    for Nx in [256, 512, 1024]:
        tasks_D.append((f"{cname}_N{Nx}_cfl0.35_nu2e-4", [
            "--dim", 1, "--Nx", Nx, "--kx_ob", 1.0, "--alpha0", al,
            "--beta0", b0, "--a_dot", a_dot, "--a_end", a_end,
            "--ic", "lin_oblique", "--k_pkt", kp, "--A0", A0,
            "--noise", ns, "--seed", 77,
            "--nu4", 2e-4, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
        ]))
    # 2. dt/2 test at N=512 (cfl=0.175)
    tasks_D.append((f"{cname}_N512_cfl0.175_nu2e-4", [
        "--dim", 1, "--Nx", 512, "--kx_ob", 1.0, "--alpha0", al,
        "--beta0", b0, "--a_dot", a_dot, "--a_end", a_end,
        "--ic", "lin_oblique", "--k_pkt", kp, "--A0", A0,
        "--noise", ns, "--seed", 77,
        "--nu4", 2e-4, "--cfl", 0.175, "--diag_every", 20, "--threads", 1
    ]))
    # 3. nu4/4 test at N=1024 (nu4=5e-5)
    tasks_D.append((f"{cname}_N1024_cfl0.35_nu5e-5", [
        "--dim", 1, "--Nx", 1024, "--kx_ob", 1.0, "--alpha0", al,
        "--beta0", b0, "--a_dot", a_dot, "--a_end", a_end,
        "--ic", "lin_oblique", "--k_pkt", kp, "--A0", A0,
        "--noise", ns, "--seed", 77,
        "--nu4", 5e-5, "--cfl", 0.35, "--diag_every", 10, "--threads", 1
    ]))

# 4. Resolution, dt/2, and hyperdiffusivity convergence for Parker-spiral reversals and radial A0=0.50, alpha0=16
parker_conv_specs = [
    # Headline psi0=10, A0=0.35, alpha0=1.5: N=512 -> 1024 -> 2048 + dt/2 + nu4/4 + 4*nu4
    ("parker10_al1.5_N512_cfl0.35_nu5e-4",   512, 10.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    ("parker10_al1.5_N1024_cfl0.35_nu5e-4", 1024, 10.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    ("parker10_al1.5_N1024_cfl0.175_nu5e-4",1024, 10.0, 0.35, 1.5, 16.0, 5e-4,    0.175, 20),
    ("parker10_al1.5_N2048_cfl0.35_nu5e-4", 2048, 10.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    ("parker10_al1.5_N2048_cfl0.175_nu5e-4",2048, 10.0, 0.35, 1.5, 16.0, 5e-4,    0.175, 20),
    ("parker10_al1.5_N2048_cfl0.35_nu1.25e-4",2048,10.0,0.35, 1.5, 16.0, 1.25e-4, 0.35,  10),
    ("parker10_al1.5_N2048_cfl0.35_nu2e-3", 2048, 10.0, 0.35, 1.5, 16.0, 2e-3,    0.35,  10),
    # Cross-code psi0=10, A0=0.35, alpha0=3.0 and 6.0, plus psi0=5, alpha0=1.5
    ("parker10_al3.0_N512_cfl0.35_nu5e-4",   512, 10.0, 0.35, 3.0, 16.0, 5e-4,    0.35,  10),
    ("parker10_al3.0_N1024_cfl0.35_nu5e-4", 1024, 10.0, 0.35, 3.0, 16.0, 5e-4,    0.35,  10),
    ("parker10_al3.0_N2048_cfl0.35_nu5e-4", 2048, 10.0, 0.35, 3.0, 16.0, 5e-4,    0.35,  10),
    ("parker10_al6.0_N512_cfl0.35_nu5e-4",   512, 10.0, 0.35, 6.0, 16.0, 5e-4,    0.35,  10),
    ("parker10_al6.0_N1024_cfl0.35_nu5e-4", 1024, 10.0, 0.35, 6.0, 16.0, 5e-4,    0.35,  10),
    ("parker10_al6.0_N2048_cfl0.35_nu5e-4", 2048, 10.0, 0.35, 6.0, 16.0, 5e-4,    0.35,  10),
    ("parker5_al1.5_N512_cfl0.35_nu5e-4",    512,  5.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    ("parker5_al1.5_N1024_cfl0.35_nu5e-4",  1024,  5.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    ("parker5_al1.5_N2048_cfl0.35_nu5e-4",  2048,  5.0, 0.35, 1.5, 16.0, 5e-4,    0.35,  10),
    # Radial A0=0.50, alpha0=16 (Lambda=4.00) at beta0=0.5, eps0=0.1: N=512 -> 1024
    ("rad_A0.50_al16_N512_cfl0.35_nu2e-4",   512,  0.0, 0.50,16.0, 32.0, 2e-4,    0.35,  10),
    ("rad_A0.50_al16_N1024_cfl0.35_nu2e-4", 1024,  0.0, 0.50,16.0, 32.0, 2e-4,    0.35,  10),
    # Matched a_end=16 radial & large-angle Parker N=1024 reference points for Table 4.1
    ("rad_A0.35_al1.5_a16_N1024_cfl0.35_nu5e-4", 1024,  0.0, 0.35, 1.5, 16.0, 5e-4, 0.35, 10),
    ("parker20_al6.0_N1024_cfl0.35_nu5e-4",      1024, 20.0, 0.35, 6.0, 16.0, 5e-4, 0.35, 10),
    ("parker30_al6.0_N1024_cfl0.35_nu5e-4",      1024, 30.0, 0.35, 6.0, 16.0, 5e-4, 0.35, 10),
]
for tag, Nx, psi0, A0, al, a_end, nu4, cfl, de in parker_conv_specs:
    tasks_D.append((tag, [
        "--dim", 1, "--Nx", Nx, "--kx_ob", 1.0, "--alpha0", al,
        "--beta0", 0.50, "--psi0", psi0, "--a_dot", 0.10, "--a_end", a_end,
        "--ic", "lin_oblique", "--k_pkt", 1, "--A0", A0,
        "--nu4", nu4, "--cfl", cfl, "--diag_every", de, "--threads", 1
    ]))

print(f"Running 1D-D convergence suite ({len(tasks_D)} runs on {NWORKERS} cores)...")
with ProcessPoolExecutor(max_workers=NWORKERS) as ex:
    res_D = list(ex.map(run_one, tasks_D))
df_D = pd.DataFrame(res_D)
df_D.to_csv(f"{OUT_DIR}/convergence_1d.csv", index=False)
print(f"  1D-D done in {time.time()-t3:.1f}s. Total 1D suite time: {time.time()-t0_all:.1f}s.")
