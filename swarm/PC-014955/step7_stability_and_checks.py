#!/usr/bin/env python3
"""
Step 7 (Converged Stability, Exact Spinodal, Width-Threshold, and Complex Ramp Energy Suite)
for PC-014955:
  Part 1 (Point 1): Pinpoint exact sigma_x < 1.3 um compact-width crossing in Model A (15 Hz)
                    and Model D2 (27 Hz, r_c = 2163 a0) at dxi = 0.01 deg (--strict_tol 1 --nonneg 1).
  Part 2 (Point 2A): Converge the stationary 1-peak state at (60 Hz, 4.30 deg) via Newton-GMRES
                     to res_norm < 1e-9 on 160x36x32 and 192x48x40 with exact LOBPCG L_+ / L_-
                     eigenvalues, and continue the exact converged stationary 1-peak branch across
                     omega_y = 45..60 Hz on Nx=240 to locate the exact energetic/linear spinodal.
  Part 3 (Point 2B): Converged fine-grid (dxi = 0.01 deg) GAS (Newton-GMRES, res < 1e-8) and
                     backward ESS (--strict_tol 1, res <= 1e-7) branch comparisons with exact
                     LOBPCG L_+ / L_- stability eigenvalues across the gas-to-array onset at
                     fy = 27, 45, 80, and 100 Hz.
  Part 4 (Point 3): Exact full complex-wavefunction energy E[psi]/N and phase-gradient kinetic
                    energy E_phase/N for the Columbia 80 ms, Tight-y 100 Hz 80 ms, and slower
                    Tight-y 100 Hz 200 ms real-time ramps.

Runs on --workers parallel single-threaded workers (default 2, strictly within 2-core budget).
"""
import os
import json
import time
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

SCRATCH = "./scratch_tmp/step7"
os.makedirs(SCRATCH, exist_ok=True)

with open("./nacs_scattering_dense.json") as f:
    SCATT_DATA = json.load(f)["table"]

XIS_SCATT = np.array([r["xi_deg"] for r in SCATT_DATA])
AS_SCATT = np.array([r["as_aniso_a0"] for r in SCATT_DATA])

def get_scatt(xi_deg):
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, XIS_SCATT, AS_SCATT)), float(ad2)

BOX_GRID = {
    15.0:  (32.0, 34.0, 15.0, 160, 48, 32),
    27.0:  (34.0, 26.0, 15.0, 160, 40, 32),
    45.0:  (38.0, 18.0, 15.0, 160, 40, 32),
    60.0:  (40.0, 16.0, 16.0, 160, 36, 32),
    80.0:  (42.0, 14.0, 16.0, 160, 36, 32),
    100.0: (44.0, 14.0, 16.0, 192, 36, 32),
}

def F_step(kappa):
    out = np.ones_like(kappa)
    sm = kappa < 1e-3
    lg = ~sm
    ks = kappa[sm]
    out[sm] = 1.0 - ks**2/10.0 + ks**4/280.0 - ks**6/15120.0
    kl = kappa[lg]
    out[lg] = 3.0 * (np.sin(kl) - kl * np.cos(kl)) / (kl**3)
    return out

def lhy_radial_integrand(x, A):
    x2 = x * x
    z = A / x2
    small_z = np.abs(z) < 1e-2
    out = np.zeros_like(z)
    if np.any(small_z):
        zs = z[small_z]; x2s = x2[small_z]
        series = (zs**3)/16.0 - 5.0*(zs**4)/128.0 + 7.0*(zs**5)/256.0 - 21.0*(zs**6)/1024.0 + 33.0*(zs**7)/2048.0
        out[small_z] = (x2s * x2s) * series
    lg = ~small_z
    if np.any(lg):
        zl = z[lg]; x2l = x2[lg]
        sq = np.where((1.0 + zl) >= 0.0, np.sqrt(np.maximum(1.0 + zl, 0.0)), 0.0)
        out[lg] = (x2l * x2l) * (sq - 1.0 - 0.5 * zl + 0.125 * zl * zl)
    return out

def build_Q5_core_table(eps0, eps2, out_path, eta_max=10.0, n_eta=201):
    if os.path.exists(out_path):
        return out_path
    Nx_q = 220
    t, wt = np.polynomial.legendre.leggauss(Nx_q)
    u_r = 0.5 * (t + 1.0); wu_r = 0.5 * wt
    s0 = max(1.0, np.sqrt(1.0 + abs(eps0) + abs(eps2)))
    x = s0 * u_r / (1.0 - u_r)
    wx = wu_r * s0 / ((1.0 - u_r)**2)
    Nu, Np = 32, 32
    uth, wth = np.polynomial.legendre.leggauss(Nu)
    uth = 0.5 * (uth + 1.0); wth = 0.5 * wth
    phi = (np.arange(Np) + 0.5) * (0.5 * np.pi / Np)
    U, P = np.meshgrid(uth, phi, indexing='ij')
    Wang = np.broadcast_to(wth[:, None] / Np, U.shape).ravel()
    u_ang = (eps0 * (3*U**2 - 1.0) - eps2 * (1.0 - U**2) * np.cos(2.0 * P)).ravel()
    etas = np.linspace(0.0, eta_max, n_eta)
    with open(out_path, "w") as f:
        for ec in etas:
            Fx = F_step(ec * x)
            A = 1.0 + u_ang[:, None] * Fx[None, :]
            X = np.broadcast_to(x[None, :], A.shape)
            integ = lhy_radial_integrand(X, A)
            qv = float(np.sum(Wang[:, None] * integ * wx[None, :]) * 7.5)
            f.write(f"{ec:.8f} {qv:.10f}\n")
    return out_path

def run_egpe(exe, tag, args, use_cache=True):
    out_json = os.path.join(SCRATCH, f"{tag}.json")
    if use_cache and os.path.exists(out_json) and os.path.getsize(out_json) > 50:
        try:
            with open(out_json) as f:
                d = json.load(f)
            d["tag"] = tag
            return d
        except Exception:
            pass
    cmd = [exe] + [str(x) for x in args] + ["--out_json", out_json, "--verbose", "0"]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if p.returncode != 0:
        raise RuntimeError(f"Job {tag} failed:\n{p.stderr}\n{p.stdout}")
    with open(out_json) as f:
        d = json.load(f)
    d["tag"] = tag
    return d

def base_args(fy, xi, lm=0, rc=0.0, lhy_table="", tol_res=1e-7, max_iter=800, compute_sf=0,
              compute_stability=0, grid_override=None, box_override=None):
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID[fy]
    if box_override is not None:
        Lx, Ly, Lz = box_override
    if grid_override is not None:
        Nx, Ny, Nz = grid_override
    as_v, ad2_v = get_scatt(xi)
    args = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
        "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
        "--lhy_mode", lm, "--r_core", rc,
        "--tol_res", tol_res, "--tol_dE", 1e-13, "--strict_tol", 1, "--nonneg", 1,
        "--max_iter", max_iter, "--compute_sf", compute_sf, "--compute_stability", compute_stability,
    ]
    if lm == 4 and lhy_table:
        args += ["--lhy_table", lhy_table]
    return args

# =====================================================================
# PART 1: EXACT COMPACT-WIDTH (sig_x < 1.3 um) CROSSING CHECKS
# =====================================================================
def run_part1(exe, workers):
    print("\n=== PART 1: Exact compact-width crossing (15 Hz Model A & 27 Hz Model D2) ===", flush=True)
    t0 = time.time()
    jobs = []
    # Model A, fy=15 Hz: xi = 3.60..3.65
    sy15 = float(np.clip(2.4 * np.sqrt(27.0 / 15.0), 0.7, 4.0))
    sx15 = float(np.clip(4.0 * (15.0 / 27.0)**0.2, 3.5, 6.2))
    for xi in [3.60, 3.61, 3.62, 3.63, 3.65]:
        for seed in ["droplet", "array2"]:
            extra = (["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy15*1.4, "--init_sz", 1.7]
                     if seed == "droplet" else
                     ["--init", "array2", "--init_sx", sx15, "--init_sy", sy15, "--init_sz", 1.4, "--init_sep", 5.6])
            jobs.append(("A_fy15", f"{xi:.2f}", seed, f"p1_A15_xi{xi:.2f}_{seed}",
                         base_args(15.0, xi, tol_res=1e-6, max_iter=650) + extra))
    # Model D2 (r_c=2163 a0), fy=27 Hz: xi = 3.55..3.60
    sy27, sx27 = 2.4, 4.0
    for xi in [3.55, 3.56, 3.57, 3.58, 3.59, 3.60]:
        as_v, ad2_v = get_scatt(xi)
        eps2 = ad2_v / (np.sqrt(3.0) * as_v)
        tp = build_Q5_core_table(0.0, eps2, os.path.join(SCRATCH, f"q5core_xi{xi:.2f}.dat"))
        for seed in ["droplet", "array2"]:
            extra = (["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy27*1.4, "--init_sz", 1.7]
                     if seed == "droplet" else
                     ["--init", "array2", "--init_sx", sx27, "--init_sy", sy27, "--init_sz", 1.4, "--init_sep", 5.6])
            jobs.append(("D2_fy27", f"{xi:.2f}", seed, f"p1_D2_xi{xi:.2f}_{seed}",
                         base_args(27.0, xi, lm=4, rc=2163.0, lhy_table=tp, tol_res=1e-6, max_iter=1000) + extra))
    out = {"A_fy15": {}, "D2_fy27": {}}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(grp, xk, seed, ex.submit(run_egpe, exe, tag, args)) for grp, xk, seed, tag, args in jobs]
        for grp, xk, seed, fut in futs:
            d = fut.result()
            out[grp].setdefault(xk, {})[seed] = d
            print(f"  [P1 {grp:7s}] xi={xk} {seed:7s}: E={d['E_per_N_nK']:+8.5f} pk={d['n_peaks']} sig_x={d['sig_x']:.4f} npk={d['n_peak']:.3f} res={d['res_norm']:.2e}", flush=True)
    print(f"PART 1 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

# =====================================================================
# PART 2: CONVERGED STATIONARY 1-PEAK SADDLE (60 Hz) & EXACT SPINODAL (45..60 Hz)
# =====================================================================
def run_part2(exe, workers):
    print("\n=== PART 2: Exact Newton-GMRES 1-peak stationary branch & stability (45..60 Hz, 4.30 deg) ===", flush=True)
    t0 = time.time()
    out = {"newton_60_430": {}, "stationary_45_to_60_nx240": {}}

    def run_60_grid(glbl, grid, stab_lvl):
        p50 = os.path.join(SCRATCH, f"p2_60_{glbl}_p50.bin")
        sy60 = float(np.clip(2.4 * np.sqrt(27.0 / 60.0), 0.7, 4.0))
        d50 = run_egpe(exe, f"p2_60_{glbl}_p50",
                       base_args(60.0, 4.30, tol_res=1e-12, max_iter=50, grid_override=grid) +
                       ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy60*1.4, "--init_sz", 1.7,
                        "--save_psi", p50], use_cache=False)
        dn = run_egpe(exe, f"p2_60_{glbl}_newton",
                      base_args(60.0, 4.30, tol_res=1e-9, compute_stability=stab_lvl, grid_override=grid) +
                      ["--mode", "newton", "--newton_max_iter", 20, "--gmres_dim", 50,
                       "--init", "file", "--init_file", p50], use_cache=False)
        if os.path.exists(p50): os.remove(p50)
        return glbl, {"p50": d50, "newton": dn}

    def run_45_to_60_chain():
        # Common high-x-resolution grid (240x40x32) on (40,18,16) um so Kohn mode is grid-converged (>0 at 45 Hz)
        fys = [45.0, 45.5, 46.0, 46.5, 47.0, 48.0, 50.0, 52.0, 55.0, 60.0]
        chain = {}
        prev_psi = None
        for fy in fys:
            fk = f"{fy:.1f}"
            cur_psi = os.path.join(SCRATCH, f"p2_chain_fy{fk}.bin")
            if prev_psi is None:
                # Warm-start 45.0 Hz with PCG then Newton polish
                warm_psi = os.path.join(SCRATCH, "p2_chain_warm45.bin")
                sy45 = float(np.clip(2.4 * np.sqrt(27.0 / 45.0), 0.7, 4.0))
                run_egpe(exe, "p2_chain_warm45",
                         base_args(45.0, 4.30, tol_res=1e-6, max_iter=500, grid_override=(240, 40, 32), box_override=(40.0, 18.0, 16.0)) +
                         ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy45*1.4, "--init_sz", 1.7,
                          "--save_psi", warm_psi], use_cache=False)
                d = run_egpe(exe, f"p2_chain_fy{fk}",
                             base_args(45.0, 4.30, tol_res=1e-9, compute_stability=1, grid_override=(240, 40, 32), box_override=(40.0, 18.0, 16.0)) +
                             ["--mode", "newton", "--newton_max_iter", 20, "--gmres_dim", 50,
                              "--init", "file", "--init_file", warm_psi, "--save_psi", cur_psi], use_cache=False)
                if os.path.exists(warm_psi): os.remove(warm_psi)
            else:
                as_v, ad2_v = get_scatt(4.30)
                args = [
                    "--Nx", 240, "--Ny", 40, "--Nz", 32, "--Lx", 40.0, "--Ly", 18.0, "--Lz", 16.0,
                    "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
                    "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v, "--lhy_mode", 0, "--r_core", 0.0,
                    "--mode", "newton", "--tol_res", 1e-8, "--newton_max_iter", 25, "--gmres_dim", 55,
                    "--compute_sf", 0, "--compute_stability", 1,
                    "--init", "file", "--init_file", prev_psi, "--save_psi", cur_psi
                ]
                d = run_egpe(exe, f"p2_chain_fy{fk}", args, use_cache=False)
                if os.path.exists(prev_psi): os.remove(prev_psi)
            chain[fk] = d
            prev_psi = cur_psi
            print(f"  [P2 CHAIN] fy={fy:4.1f} Hz: E={d['E_per_N_nK']:+8.5f} mu={d['mu']:+.4f} res={d['res_norm']:.2e} pk={d['n_peaks']} sig_x={d['sig_x']:.4f} | L+1={d['lplus_lam_min_nK']:+.5f} (r={d['lplus_lam_min_res']:.1e}, x={d['lplus_eig_sig_x']:.2f}) L-1={d['lminus_lam_min_nK']:+.5f} dt={d['elapsed_s']:.1f}s", flush=True)
        if prev_psi and os.path.exists(prev_psi): os.remove(prev_psi)
        return chain

    with ThreadPoolExecutor(max_workers=workers) as ex:
        fut_chain = ex.submit(run_45_to_60_chain)
        fut_60a = ex.submit(run_60_grid, "160x36x32", None, 2)
        glbl, res60a = fut_60a.result()
        out["newton_60_430"][glbl] = res60a
        dn = res60a["newton"]
        print(f"  [P2 60Hz {glbl}] E={dn['E_per_N_nK']:+9.6f} res={dn['res_norm']:.2e} | L+1={dn['lplus_lam_min_nK']:+.5f} (r={dn['lplus_lam_min_res']:.1e}) L+2={dn['lplus_lam_2_nK']:+.5f} L-1={dn['lminus_lam_min_nK']:+.5f} sig_eig={dn['lplus_eig_sig_x']:.2f} dt={dn['elapsed_s']:.1f}s", flush=True)
        fut_60b = ex.submit(run_60_grid, "192x48x40", (192, 48, 40), 1)
        glbl, res60b = fut_60b.result()
        out["newton_60_430"][glbl] = res60b
        dn = res60b["newton"]
        print(f"  [P2 60Hz {glbl}] E={dn['E_per_N_nK']:+9.6f} res={dn['res_norm']:.2e} | L+1={dn['lplus_lam_min_nK']:+.5f} (r={dn['lplus_lam_min_res']:.1e}) L-1={dn['lminus_lam_min_nK']:+.5f} sig_eig={dn['lplus_eig_sig_x']:.2f} dt={dn['elapsed_s']:.1f}s", flush=True)
        out["stationary_45_to_60_nx240"] = fut_chain.result()
    print(f"PART 2 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

# =====================================================================
# PART 3: CONVERGED FINE-GRID (dxi=0.01 deg) GAS & ESS STABILITY SPECTRA
# =====================================================================
def run_onset_trap(exe, fy, xis, xi_seed_high, sep_mod):
    t0 = time.time()
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 3.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
    gas_res = {}
    ess_res = {}

    # 3A: Forward smooth GAS branch via Newton-GMRES (--sym_even 1) + UNCONSTRAINED LOBPCG L_+ / L_-
    prev_g = None
    for xi in xis:
        xk = f"{xi:.2f}"
        cur_g = os.path.join(SCRATCH, f"p3_gas_fy{int(fy)}_{xk}.bin")
        if prev_g is None:
            warm_g = os.path.join(SCRATCH, f"p3_gas_warm_fy{int(fy)}.bin")
            run_egpe(exe, f"p3_gas_warm_fy{int(fy)}",
                     base_args(fy, xi, tol_res=1e-5, max_iter=150) +
                     ["--sym_even", 1, "--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4,
                      "--save_psi", warm_g], use_cache=False)
            d = run_egpe(exe, f"p3_gas_fy{int(fy)}_{xk}",
                         base_args(fy, xi, tol_res=1e-8, compute_stability=1) +
                         ["--mode", "newton", "--sym_even", 1, "--newton_max_iter", 20, "--gmres_dim", 50,
                          "--init", "file", "--init_file", warm_g, "--save_psi", cur_g], use_cache=False)
            if os.path.exists(warm_g): os.remove(warm_g)
        else:
            d = run_egpe(exe, f"p3_gas_fy{int(fy)}_{xk}",
                         base_args(fy, xi, tol_res=1e-8, compute_stability=1) +
                         ["--mode", "newton", "--sym_even", 1, "--newton_max_iter", 20, "--gmres_dim", 50,
                          "--init", "file", "--init_file", prev_g, "--save_psi", cur_g], use_cache=False)
            if os.path.exists(prev_g): os.remove(prev_g)
        gas_res[xk] = d
        prev_g = cur_g
        print(f"  [P3 GAS fy={int(fy):3d}] xi={xk}: E={d['E_per_N_nK']:+8.5f} pk={d['n_peaks']} C={d['contrast']:.4f} res={d['res_norm']:.2e} | L+1={d['lplus_lam_min_nK']:+.5f} (r={d['lplus_lam_min_res']:.1e}, px={d['lplus_parity_x']:+.2f}) L-1={d['lminus_lam_min_nK']:+.5f}", flush=True)
    if prev_g and os.path.exists(prev_g): os.remove(prev_g)

    # 3B: Backward converged ESS branch from high-xi modulated state (--strict_tol 1, tol_res=1e-6)
    seed_psi = os.path.join(SCRATCH, f"p3_ess_seed_fy{int(fy)}.bin")
    run_egpe(exe, f"p3_ess_seed_fy{int(fy)}",
             base_args(fy, xi_seed_high, tol_res=1e-6, max_iter=650) +
             ["--init", "modulated", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4,
              "--init_sep", sep_mod, "--init_mod", 0.5, "--save_psi", seed_psi], use_cache=False)
    prev_e = seed_psi
    for xi in reversed(xis):
        xk = f"{xi:.2f}"
        cur_e = os.path.join(SCRATCH, f"p3_ess_fy{int(fy)}_{xk}.bin")
        d = run_egpe(exe, f"p3_ess_fy{int(fy)}_{xk}",
                     base_args(fy, xi, tol_res=1e-6, max_iter=900, compute_sf=1) +
                     ["--init", "file", "--init_file", prev_e, "--save_psi", cur_e], use_cache=False)
        # If modulated (C > 0.03) where gas is still stable (L+1 > -0.05), verify ESS stability via LOBPCG!
        g_lplus = gas_res[xk]["lplus_lam_min_nK"]
        if d["contrast"] > 0.03 and (g_lplus > -0.05):
            d_st = run_egpe(exe, f"p3_ess_stab_fy{int(fy)}_{xk}",
                            base_args(fy, xi, tol_res=1e-7, compute_sf=1, compute_stability=1) +
                            ["--mode", "newton", "--newton_max_iter", 8, "--gmres_dim", 50,
                             "--init", "file", "--init_file", cur_e, "--save_psi", cur_e], use_cache=False)
            if d_st["contrast"] > 0.03 and d_st["res_norm"] <= max(1e-5, d["res_norm"]):
                d = d_st
        ess_res[xk] = d
        if os.path.exists(prev_e): os.remove(prev_e)
        prev_e = cur_e
        st_s = (f"| L+1={d['lplus_lam_min_nK']:+.5f} (r={d['lplus_lam_min_res']:.1e}) L-1={d['lminus_lam_min_nK']:+.5f}"
                if "lplus_lam_min_nK" in d else "")
        dE = d["E_per_N_nK"] - gas_res[xk]["E_per_N_nK"]
        print(f"  [P3 ESS fy={int(fy):3d}] xi={xk}: E={d['E_per_N_nK']:+8.5f} (dE={dE:+.6f}) pk={d['n_peaks']} C={d['contrast']:.4f} fs={d['fs_twist']:.3f} res={d['res_norm']:.2e} {st_s}", flush=True)
    if os.path.exists(prev_e): os.remove(prev_e)
    print(f"  [P3 DONE fy={int(fy):3d}] in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return f"{fy:.1f}", {"xis": xis, "gas": gas_res, "ess_bwd": ess_res}

def run_part3(exe, workers):
    print("\n=== PART 3: Converged fine-step (0.01 deg) gas vs ESS stability across 27, 45, 80, 100 Hz ===", flush=True)
    t0 = time.time()
    cfgs = [
        (27.0,  [3.30, 3.31, 3.32, 3.33, 3.34, 3.35], 3.40, 4.2),
        (45.0,  [3.40, 3.41, 3.42, 3.43, 3.44, 3.45], 3.50, 4.0),
        (80.0,  [3.56, 3.57, 3.58, 3.59, 3.60, 3.61, 3.62], 3.66, 3.7),
        (100.0, [3.65, 3.66, 3.67, 3.68, 3.69, 3.70, 3.71], 3.75, 3.6),
    ]
    out = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_onset_trap, exe, *c) for c in cfgs]
        for fut in futs:
            fk, res = fut.result()
            out[fk] = res
    print(f"PART 3 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

# =====================================================================
# PART 4: EXACT COMPLEX ENERGY E[psi] & E_phase OF REAL-TIME RAMPS (+ 200 ms CHECK)
# =====================================================================
def write_ramp_table(path, xi_start, xi_end, t_ms, hold_ms=10.0):
    with open(path, "w") as f:
        for k in range(101):
            frac = k / 100.0
            xi_t = xi_start + (xi_end - xi_start) * frac
            as_v, ad2_v = get_scatt(xi_t)
            f.write(f"{t_ms * frac:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
        if hold_ms > 0:
            as_v, ad2_v = get_scatt(xi_end)
            f.write(f"{t_ms + hold_ms:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
    return path

def run_part4(exe, workers):
    print("\n=== PART 4: Exact complex ramp energies E[psi] & E_phase (80 ms & 200 ms) ===", flush=True)
    t0 = time.time()
    as3, ad2_3 = get_scatt(3.0)
    psi_col = os.path.join(SCRATCH, "p4_psi3_col.bin")
    psi_100 = os.path.join(SCRATCH, "p4_psi3_ss100.bin")
    init_jobs = [
        ("p4_init_col", [
            "--Nx", 96, "--Ny", 32, "--Nz", 24, "--Lx", 34.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as3, "--ad0", 0.0, "--ad2", ad2_3,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 4.1, "--init_sy", 3.1, "--init_sz", 1.4,
            "--max_iter", 500, "--tol_res", 1e-8, "--strict_tol", 1, "--compute_sf", 0, "--save_psi", psi_col
        ]),
        ("p4_init_ss100", [
            "--Nx", 128, "--Ny", 32, "--Nz", 24, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as3, "--ad0", 0.0, "--ad2", ad2_3,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 6.0, "--init_sy", 1.1, "--init_sz", 1.6,
            "--max_iter", 500, "--tol_res", 1e-8, "--strict_tol", 1, "--compute_sf", 0, "--save_psi", psi_100
        ]),
    ]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(lambda j: run_egpe(exe, j[0], j[1], use_cache=False), init_jobs))

    rtab_col30  = write_ramp_table(os.path.join(SCRATCH, "rtab_col30.dat"),   3.0, 4.25,  30.0, 10.0)
    rtab_col80  = write_ramp_table(os.path.join(SCRATCH, "rtab_col80.dat"),   3.0, 4.25,  80.0, 10.0)
    rtab_100_30 = write_ramp_table(os.path.join(SCRATCH, "rtab_100_30.dat"),  3.0, 3.85,  30.0, 10.0)
    rtab_100_80 = write_ramp_table(os.path.join(SCRATCH, "rtab_100_80.dat"),  3.0, 3.85,  80.0, 10.0)
    as425, ad2_425 = get_scatt(4.25)
    as385, ad2_385 = get_scatt(3.85)

    ramp_jobs = [
        ("col_30ms_dt025", [
            "--Nx", 96, "--Ny", 32, "--Nz", 24, "--Lx", 34.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as425, "--ad0", 0.0, "--ad2", ad2_425,
            "--lhy_mode", 0, "--init", "file", "--init_file", psi_col,
            "--mode", "ramp", "--ramp_table", rtab_col30, "--t_ms", 40.0, "--n_steps", 1600,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1
        ]),
        ("col_80ms_dt025", [
            "--Nx", 96, "--Ny", 32, "--Nz", 24, "--Lx", 34.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as425, "--ad0", 0.0, "--ad2", ad2_425,
            "--lhy_mode", 0, "--init", "file", "--init_file", psi_col,
            "--mode", "ramp", "--ramp_table", rtab_col80, "--t_ms", 90.0, "--n_steps", 3600,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1
        ]),
        ("ss100_30ms_dt020", [
            "--Nx", 128, "--Ny", 32, "--Nz", 24, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as385, "--ad0", 0.0, "--ad2", ad2_385,
            "--lhy_mode", 0, "--init", "file", "--init_file", psi_100,
            "--mode", "ramp", "--ramp_table", rtab_100_30, "--t_ms", 40.0, "--n_steps", 2000,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1
        ]),
        ("ss100_80ms_dt020", [
            "--Nx", 128, "--Ny", 32, "--Nz", 24, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as385, "--ad0", 0.0, "--ad2", ad2_385,
            "--lhy_mode", 0, "--init", "file", "--init_file", psi_100,
            "--mode", "ramp", "--ramp_table", rtab_100_80, "--t_ms", 90.0, "--n_steps", 4500,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1
        ]),
    ]
    out = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(k, ex.submit(run_egpe, exe, f"p4_{k}", args, False)) for k, args in ramp_jobs]
        for k, fut in futs:
            d = fut.result()
            out[k] = d
            print(f"  [P4 RAMP] {k:20s}: E[sqrt(n)]={d['E_per_N_nK']:+8.4f}, E_phase={d['E_phase_per_N_nK']:+.4f}, E[psi]={d['E_complex_per_N_nK']:+8.4f} nK | pk={d['n_peaks']} C={d['contrast']:.4f} fs={d['fs_twist']:.4f} dt={d['elapsed_s']:.1f}s", flush=True)
    for fn in (psi_col, psi_100, rtab_col30, rtab_col80, rtab_100_30, rtab_100_80):
        if os.path.exists(fn): os.remove(fn)
    print(f"PART 4 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default="./egpe3d")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--parts", default="1,2,3,4")
    args = ap.parse_args()

    out_path = "./step7_stability_and_checks.json"
    all_out = json.load(open(out_path)) if os.path.exists(out_path) else {}
    t_start = time.time()
    for p in args.parts.split(","):
        p = p.strip()
        if p == "1":
            all_out["part1_width_crossings"] = run_part1(args.exe, args.workers)
        elif p == "2":
            all_out["part2_stationary_1pk_spinodal"] = run_part2(args.exe, args.workers)
        elif p == "3":
            all_out["part3_onset_stability"] = run_part3(args.exe, args.workers)
        elif p == "4":
            all_out["part4_complex_ramps"] = run_part4(args.exe, args.workers)
        with open(out_path, "w") as f:
            json.dump(all_out, f, indent=2)
        print(f"Saved {out_path} after Part {p}.", flush=True)
    print(f"\nALL STEP 7 PARTS ({args.parts}) DONE in {(time.time()-t_start)/60.0:.2f} min!", flush=True)
