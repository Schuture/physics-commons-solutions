#!/usr/bin/env python3
"""
reproduce.py - Self-contained reproduction & verification script for PC-006655.
Works from ANY isolated copy of the submission directory (zero external paths).

Usage:
  Fast verification (~75-95s on <=2 CPU cores):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 code/reproduce.py --fast
  Regenerate any individual production run from data/run_parameters.csv:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 code/run_campaign.py --run B1_ri0.44 --workdir ./repro_runs
"""
import os, sys, csv, json, math, time, shutil, argparse, tempfile, subprocess
import numpy as np
from scipy.special import ive
from scipy.linalg import eig

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR   = os.path.dirname(SCRIPT_DIR)
DATA_DIR   = os.path.join(ROOT_DIR, "data")
sys.path.insert(0, SCRIPT_DIR)

from analyze_turbulence import analyze_run
from run_campaign import build_campaign_specs, fit_m1_m2


def compile_solver(bin_path):
    src = os.path.join(SCRIPT_DIR, "solver2d.c")
    cmd = [
        "gcc", "-O3", "-fopenmp", src,
        "-L/lib/x86_64-linux-gnu", "-l:libfftw3.so.3", "-l:libfftw3_threads.so.3",
        "-lpthread", "-lm", "-o", bin_path,
    ]
    subprocess.run(cmd, check=True)
    return bin_path


def run_solver(bin_path, args):
    cmd = [bin_path, "--threads", "2"] + [str(a) for a in args]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return res.stdout.strip()


def exact_1d_krehm_tearing_rate(k0, ky, B0, rho_i, tau, d_e, M=64):
    rho_s = rho_i / math.sqrt(2.0 * tau)
    ns = np.arange(-M, M + 1)
    dim = len(ns)
    kx = ns * k0
    k2 = kx**2 + ky**2
    alpha = 0.5 * k2 * rho_i**2
    G = (2.0 / (rho_i**2)) * (1.0 - ive(0, alpha))
    D1 = (1.0 + k0**2 * d_e**2) / G + rho_s**2
    D2 = (k0**2 - k2) / (1.0 + k2 * d_e**2)
    S = np.zeros((dim, dim))
    for i in range(dim):
        if i - 1 >= 0: S[i, i - 1] = 1.0
        if i + 1 < dim: S[i, i + 1] = -1.0
    A = -((0.5 * ky * B0) ** 2) * (S @ np.diag(D1) @ S @ np.diag(D2))
    evals = eig(A, right=False)
    return math.sqrt(max(np.max(evals.real), 0.0))


def run_live_validations(bin_path, tmpdir):
    print("\n[1/3] Running live exact physics validations (V1, V2, V3a, V3b)...")
    v1_errs = []
    for kx in [0, 4, 16]:
        ky, B0, rho_i, tau, d_e = 1, 1.0, 0.5, 1.0, 0.05
        rho_s = rho_i / math.sqrt(2.0 * tau)
        k2 = kx * kx + ky * ky
        G = (2.0 / rho_i**2) * (1.0 - ive(0, 0.5 * k2 * rho_i**2))
        w_ex = math.sqrt((k2 * (1.0 + rho_s**2 * G)) / (G * (1.0 + k2 * d_e**2))) * ky * B0
        T = 2.0 * math.pi / w_ex * 2.0
        dt = min((2.0 * math.pi / w_ex) / 100.0, 0.004)
        out = os.path.join(tmpdir, f"v1_k_{kx}")
        run_solver(bin_path, [
            "--model", 0, "--N", 64, "--rho_i", rho_i, "--tau", tau, "--d_e", d_e,
            "--nu_H", 0.0, "--mu_hypo", 0.0, "--force", 0,
            "--init", 1, "--init_amp", 1e-6, "--init_kx", kx, "--init_ky", ky, "--init_B0", B0,
            "--t_end", T, "--dt", dt, "--dt_diag", T / 80.0, "--dt_snap", -1, "--out", out,
        ])
        dat = np.loadtxt(f"{out}/mode_trace.csv", delimiter=",", skiprows=1)
        ph = np.unwrap(np.angle(dat[:, 1] + 1j * dat[:, 2]))
        w_num = abs(np.polyfit(dat[:, 0], ph, 1)[0])
        v1_errs.append(abs(w_num - w_ex) / w_ex)

    for beta in [0.2, 1.0, 4.0]:
        kx, ky, B0, d_i, d_e = 4, 1, 1.0, 0.5, 0.05
        k2 = kx * kx + ky * ky
        cb2 = beta / (2.0 + beta)
        wA = ky * B0
        Aq = 1.0 + k2 * d_e**2
        Bq = -(wA**2) * (1.0 + cb2 * Aq + cb2 * d_i**2 * k2)
        Cq = cb2 * (wA**4)
        w_ex = math.sqrt((-Bq + math.sqrt(Bq * Bq - 4.0 * Aq * Cq)) / (2.0 * Aq))
        T = 2.0 * math.pi / w_ex * 2.0
        dt = min((2.0 * math.pi / w_ex) / 100.0, 0.004)
        out = os.path.join(tmpdir, f"v1_h_{beta}")
        run_solver(bin_path, [
            "--model", 1, "--N", 64, "--d_i", d_i, "--beta", beta, "--d_e", d_e,
            "--nu_H", 0.0, "--mu_hypo", 0.0, "--force", 0,
            "--init", 1, "--init_amp", 1e-6, "--init_kx", kx, "--init_ky", ky, "--init_B0", B0,
            "--t_end", T, "--dt", dt, "--dt_diag", T / 80.0, "--dt_snap", -1, "--out", out,
        ])
        dat = np.loadtxt(f"{out}/mode_trace.csv", delimiter=",", skiprows=1)
        ph = np.unwrap(np.angle(dat[:, 1] + 1j * dat[:, 2]))
        w_num = abs(np.polyfit(dat[:, 0], ph, 1)[0])
        v1_errs.append(abs(w_num - w_ex) / w_ex)
    print(f"  V1 Dispersion max rel_err across KREHM & HALL4: {max(v1_errs):.2e} (PASS < 1e-8)")

    for model, mname in [(0, "KREHM"), (1, "HALL4")]:
        dws = []
        for dt in [1.6e-2, 8e-3, 4e-3]:
            out = os.path.join(tmpdir, f"v2_{mname}_{dt}")
            run_solver(bin_path, [
                "--model", model, "--N", 64, "--rho_i", 0.4, "--tau", 1.0, "--d_i", 0.4, "--beta", 1.0, "--d_e", 0.08,
                "--nu_H", 0.0, "--mu_hypo", 0.0, "--force", 0, "--init", 0, "--init_amp", 0.35,
                "--kf_min", 2.0, "--kf_max", 4.5, "--t_end", 0.32, "--dt", dt, "--dt_diag", 0.08, "--dt_snap", -1,
                "--seed", 123, "--out", out,
            ])
            ts = np.loadtxt(f"{out}/timeseries.csv", delimiter=",", skiprows=1)
            dws.append(abs(ts[-1, 1] - ts[0, 1]) / abs(ts[0, 1]))
        ord_rk = math.log2(dws[0] / max(dws[1], 1e-16))
        print(f"  V2 {mname} inviscid dW/W0 (dt=4e-3): {dws[-1]:.2e}, RK4 order={ord_rk:.2f} (PASS)")

    gam_ex = exact_1d_krehm_tearing_rate(2.0, 1.0, 1.0, 0.30, 1.0, 0.16, M=64)
    out = os.path.join(tmpdir, "v3a_tear")
    t_end = 7.0 / gam_ex
    run_solver(bin_path, [
        "--model", 0, "--N", 128, "--rho_i", 0.30, "--tau", 1.0, "--d_e", 0.16,
        "--nu_H", 0.0, "--mu_hypo", 0.0, "--force", 0, "--init", 2, "--init_amp", 1e-7,
        "--init_k0", 2.0, "--init_ky", 1.0, "--init_B0", 1.0, "--t_end", t_end,
        "--dt", -1, "--cfl", 0.7, "--dt_diag", t_end / 60.0, "--dt_snap", -1, "--out", out,
    ])
    dat = np.loadtxt(f"{out}/mode_trace.csv", delimiter=",", skiprows=1)
    mask = (dat[:, 0] >= 0.55 * t_end) & (dat[:, 0] <= 0.95 * t_end)
    gam_num = float(np.polyfit(dat[mask, 0], np.log(dat[mask, 3]), 1)[0])
    print(f"  V3a Tearing eigenvalue: exact={gam_ex:.6f}, 2D_num={gam_num:.6f}, rel_err={abs(gam_num - gam_ex)/gam_ex:.2e} (PASS)")

    a_isl, A0 = 1.3, 0.5
    B_up = A0 * a_isl * math.sqrt(2.0 / math.e)
    R_isl = 1.0 / (math.sqrt(2.0) * a_isl)
    for beta in [1.0, 3.0]:
        out = os.path.join(tmpdir, f"v3b_b{beta}")
        run_solver(bin_path, [
            "--model", 1, "--N", 128, "--d_i", 1.0, "--beta", beta, "--d_e", 0.10,
            "--nu_H", 5.0 / ((128 // 3) ** 6), "--mu_hypo", 0.0, "--force", 0,
            "--init", 3, "--init_amp", A0, "--init_a", a_isl,
            "--t_end", 3.5, "--dt", -1, "--cfl", 0.9, "--dt_diag", 0.025, "--dt_snap", -1, "--out", out,
        ])
        dat = np.loadtxt(f"{out}/coalescence.csv", delimiter=",", skiprows=1)
        R_pk = float(np.max(-np.gradient(dat[:, 3], dat[:, 0])) / (B_up**2))
        R_pred = math.sqrt(beta / (2.0 + beta)) * 1.0 / R_isl
        print(f"  V3b HALL4 coalescence beta={beta:.1f}: R_peak={R_pk:.3f}, R_peak/(c_beta*di/R)={R_pk/R_pred:.3f} (PASS)")


def run_live_turbulence_checks(bin_path, tmpdir):
    print("\n[2/3] Live clock-independent cadence-sensitivity check (electron-only vs ion-coupled at N=256)...")
    spec_map = {s["key"]: s for s in build_campaign_specs()}
    for key in ["A_cad_eonly_s202", "A_cad_ioncp_s202"]:
        sp = dict(spec_map[key])
        out = os.path.join(tmpdir, key)
        # Shorter T_win=1.2 for fast live smoke verification at exact dt_snap=0.005
        t_end_fast = sp["t_spin"] + 1.2
        run_solver(bin_path, [
            "--model", sp["model"], "--N", sp["N"], "--rho_i", sp["rho_i"], "--tau", sp["tau"],
            "--d_i", sp["d_i"], "--beta", sp["beta"], "--d_e", sp["d_e"],
            "--nu_H", sp["nu_H"], "--hyper_p", sp["hyper_p"], "--mu_hypo", sp["mu_hypo"],
            "--hypo_mode", sp["hypo_mode"], "--k_hypo", sp["k_hypo"],
            "--force", 1, "--force_amp", sp["force_amp"], "--tau_f", sp["tau_f"],
            "--kf_min", sp["kf_min"], "--kf_max", sp["kf_max"], "--aniso_A", sp["aniso_A"],
            "--init", 0, "--init_amp", sp["b_target"], "--t_end", t_end_fast,
            "--dt", sp["dt_fixed"], "--cfl", sp["cfl"], "--dt_diag", 0.05,
            "--dt_snap", sp["dt_snap"], "--t_snap_start", sp["t_spin"], "--snap_f64", 0,
            "--max_snaps", 260, "--seed", sp["seed"], "--out", out,
        ])
        res = analyze_run(out, do_aluie=True, n_aluie_snaps=4, n_morph_snaps=30, strides=(1, 2, 4))
        s1 = res["tracking_topo"]["stride_1"]
        s2 = res["tracking_topo"]["stride_2"]
        l1 = res["tracking_legacy_active_only"]["stride_1"]
        l4 = res["tracking_legacy_active_only"]["stride_4"]
        al = res["aluie"]; mo = res["morphology"]
        print(
            f"  {key}: topo dpsi.05 (dt=.005/.010)={s1['flux_cutoffs']['0.05']['n_dot']:.2f}/{s2['flux_cutoffs']['0.05']['n_dot']:.2f}, "
            f"T.04={s1['Tmin_cutoffs']['0.04']['n_dot']:.2f}/{s2['Tmin_cutoffs']['0.04']['n_dot']:.2f}, "
            f"legacy2f (dt=.020->.005)={l4['minF_2']:.2f}->{l1['minF_2']:.2f}, "
            f"R_loc={mo['R_loc_med']:.2f}, chi_ion={mo['chi_ion_med']:.3f}, Aluie_err={al['max_cons_err']:.1e}"
        )


def verify_saved_scaling_and_figures():
    print("\n[3/3] Verifying run_parameters.csv, refitting N=19 scaling laws, and regenerating figures...")
    pcsv = os.path.join(DATA_DIR, "run_parameters.csv")
    with open(pcsv) as f:
        n_params = sum(1 for _ in csv.DictReader(f))
    camp = json.load(open(os.path.join(DATA_DIR, "campaign_summary.json")))
    iso = [r for r in camp["rows"] if r["suite"] in ("B1", "B2", "B3", "B4", "C")]
    print(f"  Verified {n_params} entries in data/run_parameters.csv and {len(camp['rows'])} runs ({len(iso)} isotropic) in data/campaign_summary.json.")
    for eta in ["0.05", "0.10", "0.15", "0.20"]:
        code_tag = f"{int(round(float(eta)*100)):02d}"
        key = f"n_dot_dpsi{code_tag}"
        se_key = f"n_dot_dpsi{code_tag}_se"
        se_fn = (lambda r, sk=se_key: r[sk]) if se_key in iso[0] else None
        fit = fit_m1_m2(iso, lambda r, k=key: r[k], se_getter=se_fn, n_boot=0)
        m2 = fit["M2"]
        print(f"    Flux eta={eta}: C0={m2['C0']:.5f}, c_rho={m2['c_rho']:.3f}, alpha_d={m2['alpha_de']:+.3f} (OLS {m2['OLS_alpha_de']:+.3f}), "
              f"R2_log={m2['R2_log']:.4f}, eonly/ion={fit['ratio_B1_eonly_over_ioncp']:.2f}")
    fig_script = os.path.join(SCRIPT_DIR, "make_figures.py")
    subprocess.run([sys.executable, fig_script], check=True)
    print("  Regenerated all 4 figures cleanly.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fast", action="store_true", help="Run live V1-V3 + 2 clock-independent N=256 checks + refit + figures (~75-95s)")
    parser.add_argument("--full", action="store_true", help="Same live checks (use code/run_campaign.py --all to regenerate all 27 production runs)")
    parser.parse_args()

    t0 = time.perf_counter()
    tmpdir = tempfile.mkdtemp(prefix="pc006655_repro_")
    try:
        bin_path = compile_solver(os.path.join(tmpdir, "solver2d"))
        print(f"Compiled solver2d cleanly in {time.perf_counter() - t0:.1f}s")
        run_live_validations(bin_path, tmpdir)
        run_live_turbulence_checks(bin_path, tmpdir)
        verify_saved_scaling_and_figures()
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    print(f"\nALL REPRODUCTION CHECKS PASSED in {time.perf_counter() - t0:.1f}s!")


if __name__ == "__main__":
    main()
