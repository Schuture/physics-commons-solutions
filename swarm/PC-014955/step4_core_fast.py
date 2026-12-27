#!/usr/bin/env python3
"""
Fast, targeted Step 4 Part B (Finite-Range Shielding-Core & LHY Model Comparison)
+ assembly of Part A hysteresis JSONs into ./step4_transition_and_core.json.
Runs on --workers (default 2) cores within the 4-core swarm budget.
"""
import os
import sys
import glob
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

BOX_GRID = {
    27.0:  (34.0, 26.0, 15.0, 160, 40, 32),
    100.0: (44.0, 14.0, 16.0, 160, 36, 32),
}

def run_core_model(cfg):
    model_name, fy, lm, rc, xi_list = cfg
    t0 = time.time()
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID[fy]
    sy0 = 2.4 if fy == 27.0 else 1.1
    sx0 = 4.0 if fy == 27.0 else 5.5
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

    # Forward gas continuation
    prev_g = None
    for xi in xi_list:
        psi_g = f"./scratch_tmp/step4/fc_{model_name}_fy{int(fy)}_xi{xi:.2f}_g.bin"
        ag = mk_base(xi) + ["--save_psi", psi_g, "--max_iter", 380]
        if prev_g is None:
            ag += ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]
        else:
            ag += ["--init", "file", "--init_file", prev_g, "--noise", 0.002, "--seed", int(100*xi+fy)]
        out[f"{xi:.2f}"]["gas_fwd"] = run_egpe(f"fc_{model_name}_fy{int(fy)}_xi{xi:.2f}_gas", ag)
        prev_g = psi_g

    # Backward single droplet continuation
    prev_d = None
    for xi in reversed(xi_list):
        psi_d = f"./scratch_tmp/step4/fc_{model_name}_fy{int(fy)}_xi{xi:.2f}_d.bin"
        ad = mk_base(xi) + ["--save_psi", psi_d, "--max_iter", 380]
        if prev_d is None:
            ad += ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0*1.4, "--init_sz", 1.7]
        else:
            ad += ["--init", "file", "--init_file", prev_d]
        out[f"{xi:.2f}"]["droplet"] = run_egpe(f"fc_{model_name}_fy{int(fy)}_xi{xi:.2f}_drop", ad)
        prev_d = psi_d

    # Explicit array2 at key crossing points for fy=27
    if fy == 27.0:
        for xi in [x for x in xi_list if x >= 3.75]:
            aa = mk_base(xi) + ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4,
                                "--init_sep", 5.6, "--max_iter", 280]
            out[f"{xi:.2f}"]["array2"] = run_egpe(f"fc_{model_name}_fy{int(fy)}_xi{xi:.2f}_a2", aa)

    for fn in os.listdir("./scratch_tmp/step4"):
        if fn.startswith(f"fc_{model_name}_fy{int(fy)}_") and fn.endswith(".bin"):
            os.remove(os.path.join("./scratch_tmp/step4", fn))
    print(f"[CORE DONE] {model_name} fy={fy:.0f} Hz in {time.time()-t0:.1f}s", flush=True)
    return (model_name, fy), out

if __name__ == "__main__":
    n_workers = 2
    if "--workers" in sys.argv:
        n_workers = int(sys.argv[sys.argv.index("--workers") + 1])
    t0 = time.time()

    xi_27 = [3.50, 3.75, 3.90, 4.00, 4.15]
    xi_100 = [3.75, 4.00]
    cfgs = [
        ("B_Q5p",          27.0, 1,    0.0, xi_27),
        ("C_MFcore3200",   27.0, 0, 3200.0, xi_27),
        ("D_FullCore3200", 27.0, 4, 3200.0, xi_27),
        ("D2_FullCore2163",27.0, 4, 2163.0, xi_27),
        ("B_Q5p",         100.0, 1,    0.0, xi_100),
        ("C_MFcore3200",  100.0, 0, 3200.0, xi_100),
        ("D_FullCore3200",100.0, 4, 3200.0, xi_100),
    ]
    print(f"Running fast 4-model shielding-core study ({len(cfgs)} configs) on {n_workers} workers...", flush=True)
    core_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for (mn, fy), cr in ex.map(run_core_model, cfgs):
            core_res[f"{mn}_fy{int(fy)}"] = cr

    # Collect Part A hysteresis JSONs already computed by step4
    hyst_res = {}
    for fy in [27.0, 45.0, 80.0, 100.0]:
        fs = sorted(glob.glob(f"./scratch_tmp/step4/hyst_fy{int(fy)}_fwd_*.json"))
        bs = sorted(glob.glob(f"./scratch_tmp/step4/hyst_fy{int(fy)}_bwd_*.json"))
        fmap = {float(os.path.basename(p).split("_")[-1].replace(".json", "")): json.load(open(p)) for p in fs}
        bmap = {float(os.path.basename(p).split("_")[-1].replace(".json", "")): json.load(open(p)) for p in bs}
        xis = sorted(set(fmap.keys()) & set(bmap.keys()))
        for x in xis:
            fmap[x]["xi_deg"] = x; bmap[x]["xi_deg"] = x
        hyst_res[f"{fy:.1f}"] = {"xis": xis, "fwd": [fmap[x] for x in xis], "bwd": [bmap[x] for x in xis]}

    # Merge zhang_slice & ad0_scan from step5b if ready
    zhang_res, ad0_res = {}, {}
    if os.path.exists("./step5b_ramps_zhang_ad0.json"):
        s5b = json.load(open("./step5b_ramps_zhang_ad0.json"))
        zhang_res = s5b.get("zhang_slice", {})
        ad0_res = s5b.get("ad0_scan", {})

    out_all = {"hysteresis": hyst_res, "core_models": core_res, "zhang_slice": zhang_res, "ad0_scan": ad0_res}
    with open("./step4_transition_and_core.json", "w") as f:
        json.dump(out_all, f, indent=2)
    print(f"ALL CORE MODELS + HYSTERESIS ASSEMBLED in {(time.time()-t0)/60.0:.2f} min!")
