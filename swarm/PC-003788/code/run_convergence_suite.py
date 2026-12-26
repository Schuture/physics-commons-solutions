#!/usr/bin/env python3
"""
Production convergence & multi-gauge comparison suite for PC-003788.
Runs full 3+1 BSSN Einstein-scalar evolutions (monodromy oscillon potential of Kou et al. 2112.07626)
from spectral-Newton initial data (H_res ~ 1e-14, M_i = 0)
across 4 independent admissible gauges:
  g0: synchronous / geodesic slicing (alpha=1, beta=0)
  g1: cosmological 1+log zero-shift (eta_L=0.5, beta=0)
  g2: radiation gauge (tau_R=0.5, beta=0)
  g3: cosmological 1+log + Gamma-driver shift (b_G=0.75, eta_G=1.0)
at resolutions N = 32, 48, 64, 96, 128.
Also runs:
  - Kreiss-Oliger sensitivity test (sigma_ko = 0.0 vs 0.05 at N=64)
  - Ray quadrature / step sensitivity test (q = 8, 12, 16, 20)
  - See run_3d_check.py for the separate 3D test.
Writes JSON to the scratch data folder. shell_gw_obs is a template diagnostic.
"""
import json, os, subprocess, sys, time
import numpy as np

from runtime import TMP, DAT, CODE, prepare
import extract_spectrum as es
import york_tt as yt

GAUGE_NAMES = {0: "sync", 1: "1+log", 2: "radiation", 3: "1+log+Gamma"}

def write_params(path, nx, ny, nz, L, g, dt, t_end, save_every, diag_every, sigma_ko=0.05, M_pot=0.1, alpha_pot=0.18, eta_L=0.5, tau_R=0.5):
    txt = f"""nx {nx}
ny {ny}
nz {nz}
L {L}
kappa 1.0
pot_type 0
mass 1.0
M_pot {M_pot}
alpha_pot {alpha_pot}
gauge_id {g}
eta_L {eta_L}
tau_R {tau_R}
b_G 0.75
eta_G 1.0
sigma_ko {sigma_ko}
t_end {t_end}
dt {dt}
save_every {save_every}
diag_every {diag_every}
"""
    with open(path, "w") as f:
        f.write(txt)

def read_diag_last(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            rows.append([float(x) for x in line.split()])
    arr = np.array(rows)
    return {
        "t_end": float(arr[-1, 1]),
        "H_l2_max": float(np.max(arr[:, 2])),
        "H_l2_end": float(arr[-1, 2]),
        "H_rel_end": float(arr[-1, 3]),
        "M_l2_max": float(np.max(arr[:, 4])),
        "M_l2_end": float(arr[-1, 4]),
        "G_l2_end": float(arr[-1, 5]),
        "rho_end": float(arr[-1, 6]),
        "K_end": float(arr[-1, 7]),
        "alp_min": float(np.min(arr[:, 8])),
        "alp_max": float(np.max(arr[:, 9])),
        "bet_max": float(np.max(arr[:, 10])),
        "chi_min": float(np.min(arr[:, 11])),
        "chi_max": float(np.max(arr[:, 12])),
    }

def run_one_gauge(nx, nz, L, g, dt, t_end, save_every, diag_every, init_bin, tag,
                  tau_r, R, nox, nmu, nphi, dt_tau, dlam, sigma_ko=0.05, snap_idx=-1,
                  M_pot=0.1, alpha_pot=0.18, keep_bin=False, sky_threads=1):
    pf = f"{TMP}/p_{tag}_g{g}.txt"
    ob = f"{TMP}/out_{tag}_g{g}.bin"
    df = f"{TMP}/diag_{tag}_g{g}.txt"
    sf = f"{TMP}/sky_{tag}_g{g}.bin"
    write_params(pf, nx, nx, nz, L, g, dt, t_end, save_every, diag_every,
                 sigma_ko=sigma_ko, M_pot=M_pot, alpha_pot=alpha_pot)
    t0 = time.time()
    subprocess.run([f"{TMP}/bssn_solver", pf, init_bin, ob, df], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    t_bssn = time.time() - t0
    diag = read_diag_last(df)
    yk = yt.compute_standard_and_york(ob, idx=snap_idx)
    t1 = time.time()
    env = {**os.environ, "OMP_NUM_THREADS": str(sky_threads)}
    subprocess.run([f"{TMP}/geodesic_clock", ob, "sky", sf,
                    str(tau_r), str(R), str(nox), str(nox), str(1 if nz == 1 else nox),
                    str(nmu), str(nphi), str(dt_tau), str(dlam)],
                   env=env, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    t_sky = time.time() - t1
    sk = es.load_sky(sf)
    # Historical proxy for comparison only. It uses slice quantities a_V, H_V
    # and an unweighted arithmetic z average, unlike z_mono in extract_spectrum.
    L_com = R / yk["a_V"] * (1.0 + 0.5 * float(np.mean(sk["z"])))
    spec = es.analyze_sky(sf, a_eff=yk["a_V"], H_eff=yk["H_V"], L_com=L_com)
    if not keep_bin and os.path.exists(ob):
        os.remove(ob)
    print(f"  {tag} {GAUGE_NAMES[g]} bssn={t_bssn:.1f}s sky={t_sky:.1f}s "
          f"H_end={diag['H_l2_end']:.2e} Om_At={yk['Om_At']:.3e} "
          f"m2={spec['shell_m2']} template={spec['shell_gw_obs']} "
          f"mean_fit_res={spec['shell_fit_res']}", flush=True)
    return {
        "gauge_id": g, "gauge": GAUGE_NAMES[g],
        "t_bssn_s": round(t_bssn, 2), "t_sky_s": round(t_sky, 2),
        "diag": diag, "york_and_std": {**yk, "bins": {str(k): v for k, v in yk["bins"].items()}},
        "sky_stats": sk["stats"],
        "z_mono": spec["z_mono"], "z_var_tot": spec["z_var_tot"],
        "shell_m2": {str(k): v for k, v in spec["shell_m2"].items()},
        "shell_gw_obs": {str(k): v for k, v in spec["shell_gw_obs"].items()},
        "shell_fit_res": {str(k): v for k, v in spec["shell_fit_res"].items()},
        "shell_fit_l2": {str(k): v for k, v in spec["shell_fit_l2"].items()},
        "sky_file": sf,
    }

def compare_skies(res_list, ref_idx=1):
    sk_ref = es.load_sky(res_list[ref_idx]["sky_file"])
    z_ref = sk_ref["z"]
    out = {}
    for r in res_list:
        sk = es.load_sky(r["sky_file"])
        dz = np.abs(sk["z"] - z_ref)
        dxr = np.max(np.linalg.norm(sk["tr_x"] - sk_ref["tr_x"], axis=-1))
        out[r["gauge"]] = {
            "max_dz": float(dz.max()),
            "rms_dz": float(np.sqrt(np.mean(dz**2))),
            "rel_rms_dz": float(np.sqrt(np.mean(dz**2)) / (np.sqrt(np.mean(z_ref**2)) + 1e-30)),
            "max_dXr": float(dxr),
        }
    return out

def run_2d_convergence():
    prepare()
    print("=== 2D Full-GR Convergence Suite: N = 32, 48, 64, 96, 128 ===")
    L = 16.0; t_end = 8.0; tau_r = 7.0; R = 4.0
    # Snapshot t = 7.0 -> index 35 out of 0..40 (dt_save = 0.2)
    configs = [
        (32,  0.04,    5,  20),
        (48,  0.025,   8,  32),
        (64,  0.02,   10,  40),
        (96,  0.0125, 16,  64),
        (128, 0.01,   20,  80),
    ]
    all_res = {}
    for nx, dt, se, de in configs:
        tag = f"conv2d_N{nx}"
        init_bin = f"{TMP}/init_{tag}.bin"
        subprocess.run([sys.executable, str(CODE / "init_data.py"),
                        "--nx", str(nx), "--ny", str(nx), "--nz", "1",
                        "--L", str(L), "--kappa", "1.0", "--pot_type", "0",
                        "--mass", "1.0", "--M_pot", "0.1", "--alpha_pot", "0.18",
                        "--mode", "twomode", "--amp", "0.10", "--phi0", "0.15",
                        "--out", init_bin],
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True)
        print(f"Running N={nx} (dt={dt}, se={se}) (4 gauges, serial)...", flush=True)
        res_list = [run_one_gauge(nx, 1, L, g, dt, t_end, se, de, init_bin, tag,
                                  tau_r, R, 8, 12, 12, 0.10, 0.05, 0.05, 35)
                    for g in range(4)]
        cmp = compare_skies(res_list, ref_idx=1)
        for r in res_list:
            del r["sky_file"]
        all_res[str(nx)] = {"runs": res_list, "sky_diff_vs_1pluslog": cmp}
        # Print quick summary line
        h_sync = res_list[0]["diag"]["H_l2_end"]
        h_1log = res_list[1]["diag"]["H_l2_end"]
        d_sync = cmp["sync"]["rms_dz"]
        d_rad  = cmp["radiation"]["rms_dz"]
        d_gam  = cmp["1+log+Gamma"]["rms_dz"]
        a_s = res_list[0]["york_and_std"]["bins"]["2"][1]
        a_r = res_list[2]["york_and_std"]["bins"]["2"][1]
        o_s = res_list[0]["shell_gw_obs"]["2"]
        o_1 = res_list[1]["shell_gw_obs"]["2"]
        print(f"  N={nx:3d}: H_l2(sync)={h_sync:.2e} H_l2(1+log)={h_1log:.2e} | "
              f"rms_dz: sync={d_sync:.2e} rad={d_rad:.2e} gam={d_gam:.2e} | "
              f"At(k=2) s/r={a_s/a_r:.2f}x | template(k=2) s/1+log={o_s/o_1:.6f}")
        with open(f"{DAT}/conv2d_results.json", "w") as f:
            json.dump(all_res, f, indent=2)
    print("CONV2D COMPLETE", flush=True)
    return all_res

def run_ko_and_quad_checks():
    prepare()
    print("=== KO=0 sensitivity check (N=64, g0 & g1) and ray-quadrature check ===")
    L = 16.0; t_end = 8.0; tau_r = 7.0; R = 4.0; nx = 64
    init_bin = f"{TMP}/init_conv2d_N64.bin"
    if not os.path.exists(init_bin):
        subprocess.run([sys.executable, str(CODE / "init_data.py"), "--nx", "64",
                        "--ny", "64", "--nz", "1", "--L", "16", "--mode", "twomode",
                        "--amp", "0.10", "--phi0", "0.15", "--out", init_bin], check=True)
    out = {}
    res_ko0 = [run_one_gauge(nx, 1, L, g, 0.02, t_end, 10, 40, init_bin, "ko0_N64",
                             tau_r, R, 8, 12, 12, 0.08, 0.04, 0.0, 35)
               for g in (0,1)]
    out["ko0_diff"] = compare_skies(res_ko0, ref_idx=1)
    for r in res_ko0:
        del r["sky_file"]
    out["ko0_runs"] = res_ko0
    # Save the 1+log evolution to compare the original quadratures.
    r_keep = run_one_gauge(nx, 1, L, 1, 0.02, t_end, 10, 40, init_bin, "quad_N64",
                           tau_r, R, 8, 12, 12, 0.08, 0.04, 0.05, 35, 0.1, 0.18, True, 1)
    ob = f"{TMP}/out_quad_N64_g1.bin"
    qres = {}
    for nm, dt_t, dl in [(8, 0.08, 0.04), (12, 0.08, 0.04), (16, 0.04, 0.02), (20, 0.04, 0.02)]:
        sf = f"{TMP}/sky_quad_{nm}.bin"
        subprocess.run([f"{TMP}/geodesic_clock", ob, "sky", sf,
                        str(tau_r), str(R), "8", "8", "1", str(nm), str(nm), str(dt_t), str(dl)],
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        sp = es.analyze_sky(sf, a_eff=r_keep["york_and_std"]["a_V"], H_eff=r_keep["york_and_std"]["H_V"],
                            L_com=R / r_keep["york_and_std"]["a_V"] * (1.0 + 0.5 * r_keep["z_mono"]))
        qres[str(nm)] = {"z_mono": sp["z_mono"], "shell_m2": sp["shell_m2"], "shell_gw_obs": sp["shell_gw_obs"],
                         "shell_fit_res": sp["shell_fit_res"], "shell_fit_l2": sp["shell_fit_l2"], "stats": sp["stats"]}
    if os.path.exists(ob):
        os.remove(ob)
    out["quad_conv"] = qres
    with open(f"{DAT}/ko_quad_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print("  KO=0 & quadrature checks saved.")

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "conv2d"):
        run_2d_convergence()
    if mode in ("all", "checks"):
        run_ko_and_quad_checks()
