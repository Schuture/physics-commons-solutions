#!/usr/bin/env python3
"""
Step 4 (Production Run 2) for PC-014955 (UNCLIPPED BOXES, n_edge/n_peak < 1e-8):
  Part A: High-resolution forward/backward continuation (hysteresis) sweeps across the
          gas <-> supersolid transition at fy = 27, 45, 60, 100, 140 Hz (dxi=0.05 deg)
          to determine transition order (1st-order vs continuous) and tricritical crossover.
  Part B: 4-model finite-range shielding-core & LHY sensitivity comparison along
          Columbia trap (fy=27 Hz) and tight-y trap (fy=100 Hz) [compared against Model A
          from step3_phase_diagram_2d.json]:
            Model B:  Zero-range eGPE, Kwak cutoff Q5' (2608.19180)
            Model C:  Mean-field shielding-core cutoff V_dd*Theta(r - r_c), r_c=3200 a0, Re[Q5]
            Model D:  Consistent shielding-core eGPE (r_c=3200 a0 in BOTH V_dd and Q5_core(eta_c))
            Model D2: Consistent shielding-core eGPE with r_c=2163 a0 (= a_s(0)) [at fy=27]
  Part C: Direct comparison at Zhang et al. (2506.23820) trap family (20, fy, 80 Hz)
          for N=1200 and N=200 (testing equilibrium SS vs single-droplet ground state).
  Part D: Dipolar compensation detuning scan (a_d0 != 0) at xi=3.75 deg for fy=27 and 100 Hz.

Runs up to --workers parallel single-threaded workers (default 4, strictly within 4-core budget).
"""
import os
import sys
import json
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/step4", exist_ok=True)
EXE = "./egpe3d"

with open("./nacs_scattering_dense.json") as f:
    scatt_data = json.load(f)["table"]

def get_scatt(xi_deg):
    xis = np.array([r["xi_deg"] for r in scatt_data])
    as_a = np.array([r["as_aniso_a0"] for r in scatt_data])
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, xis, as_a)), float(ad2)

BOX_GRID_MAIN = {
    27.0:  (34.0, 26.0, 15.0, 160, 40, 32),
    45.0:  (38.0, 18.0, 15.0, 160, 40, 32),
    60.0:  (40.0, 16.0, 16.0, 160, 36, 32),
    80.0:  (42.0, 14.0, 16.0, 160, 36, 32),
    100.0: (44.0, 14.0, 16.0, 192, 36, 32),
    140.0: (46.0, 12.0, 16.0, 192, 36, 32),
}

BOX_GRID_ZHANG_1200 = {
    20.0:  (30.0, 30.0, 13.0, 144, 48, 32),
    40.0:  (32.0, 20.0, 13.0, 160, 40, 32),
    60.0:  (34.0, 16.0, 14.0, 160, 36, 32),
    100.0: (38.0, 12.0, 14.0, 160, 36, 32),
    140.0: (40.0, 12.0, 14.0, 192, 32, 32),
    180.0: (42.0, 12.0, 14.0, 192, 32, 32),
}

BOX_GRID_ZHANG_200 = {
    20.0:  (24.0, 24.0, 11.0, 128, 40, 32),
    60.0:  (26.0, 12.0, 11.0, 144, 32, 32),
    100.0: (28.0, 10.0, 11.0, 144, 32, 32),
    180.0: (32.0, 10.0, 12.0, 160, 32, 32),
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

def lhy_radial_integrand(x, A, mode="re"):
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
        stable = (1.0 + zl) >= 0.0
        if mode == "re":
            sq = np.where(stable, np.sqrt(np.maximum(1.0 + zl, 0.0)), 0.0)
            out[lg] = (x2l * x2l) * (sq - 1.0 - 0.5 * zl + 0.125 * zl * zl)
        else:
            out[lg] = np.where(stable, (x2l * x2l) * (np.sqrt(np.maximum(1.0 + zl, 0.0)) - 1.0 - 0.5 * zl + 0.125 * zl * zl), 0.0)
    return out

def build_Q5_core_table(eps0, eps2, out_path, eta_max=10.0, n_eta=201, mode="re"):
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
            integ = lhy_radial_integrand(X, A, mode=mode)
            qv = float(np.sum(Wang[:, None] * integ * wx[None, :]) * 7.5)
            f.write(f"{ec:.8f} {qv:.10f}\n")
    return out_path

def run_egpe(tag, args):
    out_json = f"./scratch_tmp/step4/{tag}.json"
    cmd = [EXE] + [str(x) for x in args] + ["--out_json", out_json, "--verbose", "0"]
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

def run_hysteresis_fy(cfg):
    fy, xi_min, xi_max, dxi = cfg
    t0 = time.time()
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID_MAIN[fy]
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 3.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
    xis = np.round(np.arange(xi_min, xi_max + 1e-6, dxi), 4).tolist()
    base = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0, "--ad0", 0.0,
        "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1
    ]
    fwd, bwd = [], []
    prev = None
    for i, xi in enumerate(xis):
        as_v, ad2_v = get_scatt(xi)
        psi_f = f"./scratch_tmp/step4/hyst_fy{int(fy)}_f{i}.bin"
        args = base + ["--as", as_v, "--ad2", ad2_v, "--save_psi", psi_f, "--max_iter", 500]
        if prev is None:
            args += ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]
        else:
            args += ["--init", "file", "--init_file", prev, "--noise", 0.001, "--seed", int(1000*xi + fy)]
        d = run_egpe(f"hyst_fy{int(fy)}_fwd_{xi:.3f}", args)
        d["xi_deg"] = xi
        fwd.append(d)
        prev = psi_f

    prev_b = f"./scratch_tmp/step4/hyst_fy{int(fy)}_f{len(xis)-1}.bin"
    for i in range(len(xis) - 1, -1, -1):
        xi = xis[i]
        as_v, ad2_v = get_scatt(xi)
        psi_b = f"./scratch_tmp/step4/hyst_fy{int(fy)}_b{i}.bin"
        args = base + ["--as", as_v, "--ad2", ad2_v, "--save_psi", psi_b, "--max_iter", 500,
                       "--init", "file", "--init_file", prev_b]
        d = run_egpe(f"hyst_fy{int(fy)}_bwd_{xi:.3f}", args)
        d["xi_deg"] = xi
        bwd.append(d)
        prev_b = psi_b
    bwd.reverse()

    for fn in os.listdir("./scratch_tmp/step4"):
        if fn.startswith(f"hyst_fy{int(fy)}_") and fn.endswith(".bin"):
            os.remove(os.path.join("./scratch_tmp/step4", fn))

    print(f"[Part A DONE] Hysteresis fy={fy} Hz ({len(xis)} pts) in {time.time()-t0:.1f}s", flush=True)
    return fy, {"xis": xis, "fwd": fwd, "bwd": bwd}

def run_core_model(cfg):
    model_name, fy, lm, rc, xi_list = cfg
    t0 = time.time()
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID_MAIN[fy]
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 3.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
    out = {f"{xi:.2f}": {} for xi in xi_list}

    tab_paths = {}
    for xi in xi_list:
        as_v, ad2_v = get_scatt(xi)
        eps2 = ad2_v / (np.sqrt(3.0) * as_v)
        if lm == 4:
            tp = f"./scratch_tmp/step4/q5core_{model_name}_fy{int(fy)}_xi{xi:.2f}.dat"
            build_Q5_core_table(0.0, eps2, tp, eta_max=10.0, n_eta=201, mode="re")
            tab_paths[xi] = tp

    def mk_base(xi):
        as_v, ad2_v = get_scatt(xi)
        extra = ["--lhy_mode", lm, "--r_core", rc]
        if lm == 4:
            extra += ["--lhy_table", tab_paths[xi]]
        return [
            "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
            "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0, "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
            "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1
        ] + extra

    prev_g = None
    for xi in xi_list:
        psi_g = f"./scratch_tmp/step4/core_{model_name}_fy{int(fy)}_xi{xi:.2f}_g.bin"
        ag = mk_base(xi) + ["--save_psi", psi_g, "--max_iter", 500]
        if prev_g is None:
            ag += ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]
        else:
            ag += ["--init", "file", "--init_file", prev_g, "--noise", 0.002, "--seed", int(100*xi+fy)]
        out[f"{xi:.2f}"]["gas_fwd"] = run_egpe(f"core_{model_name}_fy{int(fy)}_xi{xi:.2f}_gas", ag)
        prev_g = psi_g

    prev_d = None
    for xi in reversed([x for x in xi_list if x >= 3.30]):
        psi_d = f"./scratch_tmp/step4/core_{model_name}_fy{int(fy)}_xi{xi:.2f}_d.bin"
        ad = mk_base(xi) + ["--save_psi", psi_d, "--max_iter", 500]
        if prev_d is None:
            ad += ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0*1.4, "--init_sz", 1.7]
        else:
            ad += ["--init", "file", "--init_file", prev_d]
        out[f"{xi:.2f}"]["droplet"] = run_egpe(f"core_{model_name}_fy{int(fy)}_xi{xi:.2f}_drop", ad)
        prev_d = psi_d

    for xi in [x for x in xi_list if x >= 3.75]:
        aa = mk_base(xi) + ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4,
                            "--init_sep", 5.6, "--max_iter", 350]
        out[f"{xi:.2f}"]["array2"] = run_egpe(f"core_{model_name}_fy{int(fy)}_xi{xi:.2f}_a2", aa)

    for fn in os.listdir("./scratch_tmp/step4"):
        if fn.startswith(f"core_{model_name}_fy{int(fy)}_") and fn.endswith(".bin"):
            os.remove(os.path.join("./scratch_tmp/step4", fn))
    print(f"[Part B DONE] Model {model_name} fy={fy} Hz in {time.time()-t0:.1f}s", flush=True)
    return (model_name, fy), out

def run_zhang_slice(cfg):
    N_mol, fy, xi = cfg
    as_v, ad2_v = get_scatt(xi)
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID_ZHANG_1200[fy] if N_mol == 1200 else BOX_GRID_ZHANG_200[fy]
    sy0 = float(np.clip(2.0 * np.sqrt(40.0 / fy), 0.55, 3.0))
    sx0 = float(np.clip(3.6 * (fy / 40.0)**0.2, 2.8, 5.5))
    base = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", N_mol, "--fx", 20.0, "--fy", fy, "--fz", 80.0, "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
        "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1, "--max_iter", 450
    ]
    seeds = [
        ("gas",     ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1]),
        ("droplet", ["--init", "droplet", "--init_sx", 1.2, "--init_sy", sy0*1.4, "--init_sz", 1.3]),
        ("array2",  ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1, "--init_sep", 4.6]),
    ]
    branches = {}
    for seed, extra in seeds:
        branches[seed] = run_egpe(f"zhang_N{int(N_mol)}_fy{int(fy)}_xi{xi:.2f}_{seed}", base + extra)
    return (N_mol, fy, xi), branches

def run_ad0_point(cfg):
    fy, xi, ad0_v = cfg
    as_v, ad2_v = get_scatt(xi)
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID_MAIN[fy]
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 3.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
    base = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0, "--as", as_v, "--ad0", ad0_v, "--ad2", ad2_v,
        "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1, "--max_iter", 450
    ]
    branches = {}
    for seed, extra in [
        ("gas",     ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]),
        ("droplet", ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0*1.4, "--init_sz", 1.7]),
        ("array2",  ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4, "--init_sep", 5.6]),
    ]:
        branches[seed] = run_egpe(f"ad0_fy{int(fy)}_xi{xi:.2f}_ad0{int(ad0_v)}_{seed}", base + extra)
    return (fy, xi, ad0_v), branches

if __name__ == "__main__":
    n_workers = 4
    if "--workers" in sys.argv:
        n_workers = int(sys.argv[sys.argv.index("--workers") + 1])
    t_all = time.time()

    hyst_cfgs = [
        (27.0,  3.20, 3.60, 0.05),
        (45.0,  3.30, 3.70, 0.05),
        (80.0,  3.45, 3.85, 0.05),
        (100.0, 3.60, 4.00, 0.05),
    ]
    print(f"=== Running Part A: Fine Hysteresis Sweeps (4 traps) on {n_workers} cores ===", flush=True)
    hyst_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for fy, hr in ex.map(run_hysteresis_fy, hyst_cfgs):
            hyst_res[f"{fy:.1f}"] = hr

    xi_core_27  = [3.30, 3.50, 3.75, 3.90, 4.00, 4.15, 4.30]
    xi_core_100 = [3.50, 3.75, 4.00, 4.30]
    core_cfgs = [
        ("B_Q5p",          27.0, 1,    0.0, xi_core_27),
        ("C_MFcore3200",   27.0, 0, 3200.0, xi_core_27),
        ("D_FullCore3200", 27.0, 4, 3200.0, xi_core_27),
        ("D2_FullCore2163",27.0, 4, 2163.0, xi_core_27),
        ("B_Q5p",         100.0, 1,    0.0, xi_core_100),
        ("C_MFcore3200",  100.0, 0, 3200.0, xi_core_100),
        ("D_FullCore3200",100.0, 4, 3200.0, xi_core_100),
    ]
    print(f"=== Running Part B: Shielding-Core & LHY Model Comparison on {n_workers} cores ===", flush=True)
    core_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for (mname, fy), cr in ex.map(run_core_model, core_cfgs):
            core_res[f"{mname}_fy{int(fy)}"] = cr

    zhang_cfgs = [(1200, fy, 4.00) for fy in [20.0, 40.0, 60.0, 100.0, 180.0]] + \
                 [(200,  fy, 4.00) for fy in [20.0, 60.0, 100.0, 180.0]]
    print(f"=== Running Part C: Zhang et al. (2506.23820) Trap Family Slice on {n_workers} cores ===", flush=True)
    zhang_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for (Nm, fy, xi), br in ex.map(run_zhang_slice, zhang_cfgs):
            zhang_res[f"N{int(Nm)}_fy{int(fy)}_xi{xi:.2f}"] = br

    ad0_cfgs = [(fy, 3.75, ad0) for fy in [27.0, 100.0] for ad0 in [-1500.0, -750.0, 750.0, 1500.0]]
    print(f"=== Running Part D: Dipolar Compensation Detuning (a_d0) Scan on {n_workers} cores ===", flush=True)
    ad0_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for (fy, xi, ad0), br in ex.map(run_ad0_point, ad0_cfgs):
            ad0_res[f"fy{int(fy)}_ad0{int(ad0)}"] = br

    out_all = {"hysteresis": hyst_res, "core_models": core_res, "zhang_slice": zhang_res, "ad0_scan": ad0_res}
    with open("./step4_transition_and_core.json", "w") as f:
        json.dump(out_all, f, indent=2)
    print(f"\nALL STEP 4 DONE in {(time.time()-t_all)/60.0:.2f} min! Saved ./step4_transition_and_core.json")
