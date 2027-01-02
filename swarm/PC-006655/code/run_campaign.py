#!/usr/bin/env python3
"""
run_campaign.py - Complete, self-contained production campaign generator, analyzer,
and scaling-law refitter for PC-006655 (post-review clock-independent revision).

Every single simulation in data/runs_table.csv and data/campaign_summary.json is
defined explicitly in build_campaign_specs(), written verbatim to
data/run_parameters.csv (exact CLI parameters, snapshot interval, sampling window,
forcing amplitude, dissipation coefficients, and RNG seed), and can be regenerated
individually via:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
      python3 code/run_campaign.py --run B1_ri0.44 --workdir ./repro_runs
or in full via:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
      python3 code/run_campaign.py --all --workdir ./repro_runs --refit
"""
import os, sys, csv, json, math, time, glob, shutil, argparse, subprocess
import numpy as np
from scipy.optimize import minimize

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR   = os.path.dirname(SCRIPT_DIR)
DATA_DIR   = os.path.join(ROOT_DIR, "data")
sys.path.insert(0, SCRIPT_DIR)

from analyze_turbulence import analyze_run

PARAM_COLUMNS = [
    "key", "suite", "model", "model_name", "N",
    "rho_i", "tau", "d_i", "beta", "rho_star", "d_e", "aniso_A",
    "kf_min", "kf_max", "b_target", "force_amp", "tau_f",
    "nu_H", "hyper_p", "mu_hypo", "hypo_mode", "k_hypo",
    "dt_fixed", "cfl", "t_spin", "t_end", "dt_snap", "max_snaps", "seed",
]


def make_spec(
    key, suite, model, N, rho_i, d_i, beta, d_e,
    kf_min=3.5, kf_max=5.5, aniso_A=1.0, b_target=0.25,
    t_spin=1.8, T_win=1.8, dt_snap=0.005, seed=101,
    nu_H_override=None, mu_hypo_override=None, k_hypo_override=None,
    tau_f_override=None, force_amp_override=None,
    hypo_mode=0, cfl=1.5, dt_fixed=-1.0, tau=1.0,
):
    kf_mid = 0.5 * (kf_min + kf_max)
    lc_est = 1.0 / kf_mid
    rho_star = rho_i if model == 0 else math.sqrt(beta / (2.0 + beta)) * d_i
    gam = (b_target / lc_est) * math.sqrt(1.0 + (rho_star / lc_est) ** 2)
    tau_nl = 1.0 / gam
    k_diss = min(2.4 / d_e, 0.72 * (N // 3))
    nu_H = (1.5 * gam / (k_diss ** 6)) if nu_H_override is None else nu_H_override
    mu_hypo = (0.12 * gam) if mu_hypo_override is None else mu_hypo_override
    k_hypo = max(1.5, 0.45 * kf_min) if k_hypo_override is None else k_hypo_override
    tau_f = (0.08 * tau_nl) if tau_f_override is None else tau_f_override
    force_amp = (0.18 * math.sqrt(gam * (b_target ** 2) / tau_f)) if force_amp_override is None else force_amp_override
    t_end = t_spin + T_win
    max_snaps = int(round(T_win / dt_snap)) + 2
    return {
        "key": key,
        "suite": suite,
        "model": model,
        "model_name": "KREHM" if model == 0 else "HALL4",
        "N": N,
        "rho_i": rho_i,
        "tau": tau,
        "d_i": d_i,
        "beta": beta,
        "rho_star": rho_star,
        "d_e": d_e,
        "aniso_A": aniso_A,
        "kf_min": kf_min,
        "kf_max": kf_max,
        "b_target": b_target,
        "force_amp": force_amp,
        "tau_f": tau_f,
        "nu_H": nu_H,
        "hyper_p": 3,
        "mu_hypo": mu_hypo,
        "hypo_mode": hypo_mode,
        "k_hypo": k_hypo,
        "dt_fixed": dt_fixed,
        "cfl": cfl,
        "t_spin": t_spin,
        "t_end": t_end,
        "dt_snap": dt_snap,
        "max_snaps": max_snaps,
        "seed": seed,
    }


def build_campaign_specs():
    """
    27 completely reproducible production runs with clock-independent uniform
    physical snapshot cadence (dt_snap = 0.005, and 0.0025 on 16x cadence-refinement
    checks and fast high-k_f / high-b runs).
    """
    specs = []

    # Reference physical dissipation from B1_ri0.22 (N=384, ri=0.22, de=0.030)
    ref_b1 = make_spec("B1_ri0.22", "B1", 0, 384, 0.22, 0.28, 1.0, 0.030, t_spin=1.6, T_win=1.8, dt_snap=0.005, seed=105)
    nu_ref = ref_b1["nu_H"]
    mu_ref = ref_b1["mu_hypo"]

    # -------------------------------------------------------------------------
    # Suite A: Two-seed cadence sensitivity (s101 to 0.0025; s202 to 0.005) & 3-res grid convergence
    # -------------------------------------------------------------------------
    specs.append(make_spec("A_cad_eonly_s101", "A", 0, 256, 0.44,  0.28, 1.0, 0.035, t_spin=1.5, T_win=1.8, dt_snap=0.0025, seed=101))
    specs.append(make_spec("A_cad_ioncp_s101", "A", 0, 256, 0.014, 0.28, 1.0, 0.035, t_spin=1.8, T_win=1.8, dt_snap=0.0025, seed=101))
    specs.append(make_spec("A_cad_eonly_s202", "A", 0, 256, 0.44,  0.28, 1.0, 0.035, t_spin=1.5, T_win=2.0, dt_snap=0.005,  seed=202))
    specs.append(make_spec("A_cad_ioncp_s202", "A", 0, 256, 0.014, 0.28, 1.0, 0.035, t_spin=1.8, T_win=2.0, dt_snap=0.005,  seed=202))
    # Fixed-dissipation 3-resolution grid convergence around B1_ri0.22 (N=256, 384, 512, identical nu_H, mu_hypo, F_amp, seed=105)
    specs.append(make_spec("A_conv_N256", "A", 0, 256, 0.22, 0.28, 1.0, 0.030, t_spin=1.6, T_win=1.8, dt_snap=0.005, seed=105,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))
    specs.append(make_spec("A_conv_N512", "A", 0, 512, 0.22, 0.28, 1.0, 0.030, t_spin=1.6, T_win=1.2, dt_snap=0.005, seed=105,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))

    # -------------------------------------------------------------------------
    # Suite B1: KREHM rho_i transition scan (N=384, de=0.030, uniform dt_snap=0.005)
    # -------------------------------------------------------------------------
    b1_params = [
        ("B1_ri0.014",  0.014,  1.8, 2.0, 101),
        ("B1_ri0.0275", 0.0275, 1.8, 2.0, 102),
        ("B1_ri0.055",  0.055,  1.8, 2.0, 103),
        ("B1_ri0.11",   0.11,   1.8, 2.0, 104),
        ("B1_ri0.22",   0.22,   1.6, 1.8, 105),
        ("B1_ri0.44",   0.44,   1.4, 1.8, 106),
    ]
    for k, ri, tsp, twin, sd in b1_params:
        specs.append(make_spec(k, "B1", 0, 384, ri, 0.28, 1.0, 0.030, t_spin=tsp, T_win=twin, dt_snap=0.005, seed=sd))

    # -------------------------------------------------------------------------
    # Suite B2: KREHM correlation-length (k_f) scan (N=384, ri=0.22, de=0.030)
    # -------------------------------------------------------------------------
    specs.append(make_spec("B2_kf2.5",  "B2", 0, 384, 0.22, 0.28, 1.0, 0.030, kf_min=2.0, kf_max=3.0, t_spin=2.2, T_win=2.4, dt_snap=0.005,  seed=201))
    specs.append(make_spec("B2_kf7.0",  "B2", 0, 384, 0.22, 0.28, 1.0, 0.030, kf_min=6.0, kf_max=8.0, t_spin=1.2, T_win=1.2, dt_snap=0.005,  seed=202))
    specs.append(make_spec("B2_kf10.0", "B2", 0, 384, 0.22, 0.28, 1.0, 0.030, kf_min=9.0, kf_max=11.0, t_spin=0.9, T_win=0.9, dt_snap=0.0025, seed=203))

    # -------------------------------------------------------------------------
    # Suite B3: KREHM fixed-dissipation amplitude scan (N=384, ri=0.22, de=0.030, fixed physical nu_H & mu_hypo)
    # -------------------------------------------------------------------------
    specs.append(make_spec("B3fix_b0.12", "B3", 0, 384, 0.22, 0.28, 1.0, 0.030, b_target=0.12, t_spin=2.4, T_win=2.4, dt_snap=0.005,  seed=301,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))
    specs.append(make_spec("B3fix_b0.45", "B3", 0, 384, 0.22, 0.28, 1.0, 0.030, b_target=0.45, t_spin=1.0, T_win=1.1, dt_snap=0.0025, seed=302,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))

    # -------------------------------------------------------------------------
    # Suite B4: KREHM d_e scale-separation scan (N=384, ri=0.22, uniform dt_snap=0.005)
    # -------------------------------------------------------------------------
    specs.append(make_spec("B4_de0.060", "B4", 0, 384, 0.22, 0.28, 1.0, 0.060, t_spin=1.6, T_win=1.8, dt_snap=0.005, seed=401))
    specs.append(make_spec("B4_de0.020", "B4", 0, 384, 0.22, 0.28, 1.0, 0.020, t_spin=1.4, T_win=1.5, dt_snap=0.005, seed=402))

    # -------------------------------------------------------------------------
    # Suite B5: KREHM forcing anisotropy scan (N=384, ri=0.22, de=0.030, fixed nu_H & mu_hypo)
    # -------------------------------------------------------------------------
    specs.append(make_spec("B5_aniso2", "B5", 0, 384, 0.22, 0.28, 1.0, 0.030, aniso_A=2.0, t_spin=1.5, T_win=1.6, dt_snap=0.005, seed=501,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))
    specs.append(make_spec("B5_aniso4", "B5", 0, 384, 0.22, 0.28, 1.0, 0.030, aniso_A=4.0, t_spin=1.5, T_win=1.6, dt_snap=0.005, seed=502,
                           nu_H_override=nu_ref, mu_hypo_override=mu_ref))

    # -------------------------------------------------------------------------
    # Suite C: 4-field finite-beta HALL4 scan (N=256, d_i=0.30, d_e=0.034, uniform dt_snap=0.005)
    # -------------------------------------------------------------------------
    for idx, beta in enumerate([0.05, 0.20, 0.50, 1.00, 2.00, 5.00], start=1):
        specs.append(make_spec(f"C_hall4_b{beta:.2f}", "C", 1, 256, 0.0, 0.30, beta, 0.034,
                               t_spin=1.8, T_win=2.0, dt_snap=0.005, seed=600 + idx))

    return specs


def write_parameters_csv(specs, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=PARAM_COLUMNS)
        w.writeheader()
        for sp in specs:
            row = {}
            for c in PARAM_COLUMNS:
                v = sp[c]
                row[c] = f"{v:.8g}" if isinstance(v, float) else v
            w.writerow(row)


def compile_solver(bin_path):
    src = os.path.join(SCRIPT_DIR, "solver2d.c")
    os.makedirs(os.path.dirname(bin_path), exist_ok=True)
    cmd = [
        "gcc", "-O3", "-fopenmp", src,
        "-L/lib/x86_64-linux-gnu", "-l:libfftw3.so.3", "-l:libfftw3_threads.so.3",
        "-lpthread", "-lm", "-o", bin_path,
    ]
    subprocess.run(cmd, check=True)
    return bin_path


def run_one(sp, bin_path, workdir, keep_snaps=False, force=False):
    out_dir = os.path.join(workdir, sp["key"])
    ana_path = os.path.join(out_dir, "analysis.json")
    if os.path.exists(ana_path) and not force:
        print(f"[SKIP] {sp['key']} (analysis.json exists)", flush=True)
        return json.load(open(ana_path))

    os.makedirs(out_dir, exist_ok=True)
    cmd = [
        bin_path, "--threads", "2",
        "--model", str(sp["model"]),
        "--N", str(sp["N"]),
        "--rho_i", f"{sp['rho_i']:.10g}",
        "--tau", f"{sp['tau']:.10g}",
        "--d_i", f"{sp['d_i']:.10g}",
        "--beta", f"{sp['beta']:.10g}",
        "--d_e", f"{sp['d_e']:.10g}",
        "--nu_H", f"{sp['nu_H']:.10e}",
        "--hyper_p", str(sp["hyper_p"]),
        "--mu_hypo", f"{sp['mu_hypo']:.10e}",
        "--hypo_mode", str(sp["hypo_mode"]),
        "--k_hypo", f"{sp['k_hypo']:.10g}",
        "--force", "1",
        "--force_amp", f"{sp['force_amp']:.10e}",
        "--tau_f", f"{sp['tau_f']:.10e}",
        "--kf_min", f"{sp['kf_min']:.10g}",
        "--kf_max", f"{sp['kf_max']:.10g}",
        "--aniso_A", f"{sp['aniso_A']:.10g}",
        "--init", "0",
        "--init_amp", f"{sp['b_target']:.10g}",
        "--t_end", f"{sp['t_end']:.10g}",
        "--dt", f"{sp['dt_fixed']:.10g}",
        "--cfl", f"{sp['cfl']:.10g}",
        "--dt_diag", "0.05",
        "--dt_snap", f"{sp['dt_snap']:.10g}",
        "--t_snap_start", f"{sp['t_spin']:.10g}",
        "--snap_f64", "0",
        "--max_snaps", str(sp["max_snaps"]),
        "--seed", str(sp["seed"]),
        "--out", out_dir,
    ]
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    t_sim = time.perf_counter() - t0

    strides = (1, 2, 4, 8, 16) if sp["dt_snap"] <= 0.0026 else (1, 2, 4, 8)
    t1 = time.perf_counter()
    summary = analyze_run(out_dir, do_aluie=True, n_aluie_snaps=8, n_morph_snaps=60, strides=strides)
    t_ana = time.perf_counter() - t1

    # Save spec alongside analysis
    summary["params"] = sp
    with open(ana_path, "w") as f:
        json.dump(summary, f, indent=2)

    if not keep_snaps:
        for fp in glob.glob(os.path.join(out_dir, "snap_*.bin")):
            os.remove(fp)

    s1 = summary["tracking_topo"]["stride_1"]
    ss = summary["steady_state"]
    mo = summary["morphology"]
    print(
        f"[DONE] {sp['key']:17s} sim={t_sim:5.1f}s ana={t_ana:4.1f}s | "
        f"b={ss['b_rms']:.3f} lc={ss['lambda_c']:.3f} | "
        f"dpsi.05={s1['flux_cutoffs']['0.05']['n_dot']:5.2f} "
        f"dpsi.10={s1['flux_cutoffs']['0.10']['n_dot']:5.2f} "
        f"T.04={s1['Tmin_cutoffs']['0.04']['n_dot']:5.2f} "
        f"Rloc={mo['R_loc_med']:.2f} chi={mo['chi_ion_med']:.3f}",
        flush=True,
    )
    return summary


def fit_m1_m2(rows, getter, se_getter=None, n_boot=400, rng_seed=42):
    """Fit M1 (alpha_d=0) and M2 (with (lc/de)^alpha_d) across isotropic forced rows."""
    pts = []
    for r in rows:
        val = getter(r)
        if val is None or not np.isfinite(val) or val <= 0:
            continue
        se = se_getter(r) if se_getter is not None else 0.10 * val
        pts.append((r, val, max(se, 1e-6)))
    n = len(pts)
    if n < 5:
        return None
    y = np.array([math.log(p[1]) for p in pts])
    rel_se = np.array([p[2] / p[1] for p in pts])
    w = 1.0 / np.maximum(rel_se**2 + 0.05**2, 1e-4)
    b = np.array([p[0]["b_rms"] for p in pts])
    lc = np.array([p[0]["lc"] for p in pts])
    rs = np.array([p[0]["rho_star"] for p in pts])
    de = np.array([p[0]["d_e"] for p in pts])

    def loss_m1(p):
        lnC, cr = p
        pr = lnC + np.log(b) - 3.0 * np.log(lc) + 0.5 * np.log(1.0 + (cr * rs / lc) ** 2)
        return float(np.sum(w * (y - pr) ** 2))

    r1 = minimize(loss_m1, [-3.0, 0.8], bounds=[(-12, 5), (0.0, 20.0)])
    pr1 = r1.x[0] + np.log(b) - 3.0 * np.log(lc) + 0.5 * np.log(1.0 + (r1.x[1] * rs / lc) ** 2)
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    rss1 = float(np.sum((y - pr1) ** 2))
    r2_1 = 1.0 - rss1 / max(ss_tot, 1e-30)
    rmse1 = math.sqrt(rss1 / n)

    def loss_m2(p, ww=w, yy=y, bb=b, lcc=lc, rss=rs, dee=de):
        lnC, cr, ad = p
        pr = lnC + np.log(bb) - 3.0 * np.log(lcc) + 0.5 * np.log(1.0 + (cr * rss / lcc) ** 2) + ad * np.log(lcc / dee)
        return float(np.sum(ww * (yy - pr) ** 2))

    r2 = minimize(loss_m2, [r1.x[0], r1.x[1], 0.8], bounds=[(-12, 5), (0.0, 20.0), (-3.0, 4.0)])
    pr2 = r2.x[0] + np.log(b) - 3.0 * np.log(lc) + 0.5 * np.log(1.0 + (r2.x[1] * rs / lc) ** 2) + r2.x[2] * np.log(lc / de)
    rss2 = float(np.sum((y - pr2) ** 2))
    r2_2 = 1.0 - rss2 / max(ss_tot, 1e-30)
    rmse2 = math.sqrt(rss2 / n)
    f_stat = ((rss1 - rss2) / max(rss2 / max(n - 3, 1), 1e-30)) if rss1 > rss2 else 0.0

    # Also unweighted OLS M2 check
    w_one = np.ones(n)
    r2_ols = minimize(lambda p: loss_m2(p, ww=w_one), r2.x, bounds=[(-12, 5), (0.0, 20.0), (-3.0, 4.0)])

    # Bootstrap 95% CIs
    rng = np.random.default_rng(rng_seed)
    boot_C, boot_cr, boot_ad = [], [], []
    if n_boot > 0:
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            rb = minimize(
                lambda p: loss_m2(p, ww=w[idx], yy=y[idx], bb=b[idx], lcc=lc[idx], rss=rs[idx], dee=de[idx]),
                r2.x, bounds=[(-12, 5), (0.0, 20.0), (-3.0, 4.0)]
            )
            boot_C.append(math.exp(rb.x[0]))
            boot_cr.append(float(rb.x[1]))
            boot_ad.append(float(rb.x[2]))

    # Ratio B1_ri0.44 / B1_ri0.014 and B4_de0.020 / B4_de0.060
    vmap = {p[0]["key"]: p[1] for p in pts}
    eo_ic = vmap["B1_ri0.44"] / vmap["B1_ri0.014"] if ("B1_ri0.44" in vmap and "B1_ri0.014" in vmap) else None
    de_rat = vmap["B4_de0.020"] / vmap["B4_de0.060"] if ("B4_de0.020" in vmap and "B4_de0.060" in vmap) else None

    res = {
        "n_runs": n,
        "M1": {"C0": math.exp(r1.x[0]), "c_rho": float(r1.x[1]), "R2_log": r2_1, "RMSE_log": rmse1, "factor_err": math.exp(rmse1)},
        "M2": {
            "C0": math.exp(r2.x[0]), "c_rho": float(r2.x[1]), "alpha_de": float(r2.x[2]),
            "R2_log": r2_2, "RMSE_log": rmse2, "factor_err": math.exp(rmse2),
            "F_stat_vs_M1": float(f_stat), "sigma_vs_M1": math.sqrt(max(f_stat, 0.0)),
            "OLS_alpha_de": float(r2_ols.x[2]), "OLS_c_rho": float(r2_ols.x[1]),
        },
        "ratio_B1_eonly_over_ioncp": float(eo_ic) if eo_ic is not None else None,
        "ratio_B4_de020_over_de060": float(de_rat) if de_rat is not None else None,
    }
    if boot_C:
        res["M2"]["C0_ci95"] = [float(np.percentile(boot_C, 2.5)), float(np.percentile(boot_C, 97.5))]
        res["M2"]["c_rho_ci95"] = [float(np.percentile(boot_cr, 2.5)), float(np.percentile(boot_cr, 97.5))]
        res["M2"]["alpha_de_ci95"] = [float(np.percentile(boot_ad, 2.5)), float(np.percentile(boot_ad, 97.5))]
    return res


def aggregate_and_refit(specs, workdir):
    rows = []
    aluie_profiles = {}
    cadence_audit = {}

    for sp in specs:
        ana_path = os.path.join(workdir, sp["key"], "analysis.json")
        if not os.path.exists(ana_path):
            print(f"[WARN] missing {ana_path}", flush=True)
            continue
        ana = json.load(open(ana_path))
        ss = ana["steady_state"]
        mo = ana["morphology"]
        s1 = ana["tracking_topo"]["stride_1"]
        s2 = ana["tracking_topo"].get("stride_2")
        s4 = ana["tracking_topo"].get("stride_4")
        al = ana["aluie"]
        kh = ana["khan_increments"]
        rc = ana["rice_check"]

        # Extract peak forward Aluie metrics & sub-ion scale (~1.7/de) & low-k inverse Pi_B
        inv_Pi_B = inv_Pi_B_rec = fwd_Pi_tot = fwd_Pi_rec_frac = fwd_Pi_B_rec_frac = fwd_Pi_hall_rec_frac = fwd_conc = 0.0
        subion_Pi_rec_frac = subion_conc = 0.0
        if al and al["scales"]:
            scs = al["scales"]
            # Low-k inverse magnetic flux: min Pi_B among k_l <= 3.5
            lo_sc = [s for s in scs if s["k_l"] <= 3.5]
            if lo_sc:
                s_inv = min(lo_sc, key=lambda x: x["Pi_B"])
                inv_Pi_B = s_inv["Pi_B"]
                inv_Pi_B_rec = s_inv["Pi_B_rec"]
            # Peak forward total flux
            s_pk = max(scs, key=lambda x: x["Pi_tot"])
            fwd_Pi_tot = s_pk["Pi_tot"]
            fwd_Pi_rec_frac = s_pk["Pi_tot_rec"] / max(abs(s_pk["Pi_tot"]), 1e-30)
            fwd_Pi_B_rec_frac = s_pk["Pi_B_rec"] / max(abs(s_pk["Pi_B"]), 1e-30)
            fwd_Pi_hall_rec_frac = s_pk["Pi_B_hall_rec"] / max(abs(s_pk["Pi_B_hall"]), 1e-30)
            fwd_conc = fwd_Pi_rec_frac / max(al["f_area"], 1e-12)
            # Sub-ion scale nearest to 1.7 / d_e
            k_tgt = 1.7 / sp["d_e"]
            s_sub = min(scs, key=lambda x: abs(math.log(x["k_l"] / k_tgt)))
            subion_Pi_rec_frac = s_sub["Pi_tot_rec"] / max(abs(s_sub["Pi_tot"]), 1e-30)
            subion_conc = subion_Pi_rec_frac / max(al["f_area"], 1e-12)

            if sp["key"].startswith(("B1_", "B4_", "C_hall4_", "A_conv_")):
                aluie_profiles[sp["key"]] = al

        f05 = s1["flux_cutoffs"]["0.05"]
        f10 = s1["flux_cutoffs"]["0.10"]
        f15 = s1["flux_cutoffs"]["0.15"]
        f20 = s1["flux_cutoffs"]["0.20"]
        t02 = s1["Tmin_cutoffs"]["0.02"]
        t04 = s1["Tmin_cutoffs"]["0.04"]
        t06 = s1["Tmin_cutoffs"]["0.06"]
        t09 = s1["Tmin_cutoffs"]["0.09"]
        a06 = s1["alfven_cutoffs"]["0.06"]

        row = {
            "key": sp["key"],
            "suite": sp["suite"],
            "model": sp["model_name"],
            "N": sp["N"],
            "rho_i": sp["rho_i"],
            "d_i": sp["d_i"],
            "beta": sp["beta"],
            "rho_star": sp["rho_star"],
            "d_e": sp["d_e"],
            "aniso_A": sp["aniso_A"],
            "dt_snap": ana["dt_snap_actual"],
            "T_span": s1["T_span"],
            "lc": ss["lambda_c"],
            "lc_over_rhostar": ss["lambda_c"] / max(sp["rho_star"], 1e-12),
            "lc_over_de": ss["lambda_c"] / sp["d_e"],
            "b_rms": ss["b_rms"],
            "u_rms": ss["u_rms"],
            "j_rms": ss["j_rms"],
            "lambda_T": ss["lambda_T"],
            "n_active_all": s1["n_active_all"],
            # Primary flux-cutoff metrics (eta = 0.05)
            "n_births_dpsi05": f05["n_births"],
            "n_dot_dpsi05": f05["n_dot"],
            "n_dot_dpsi05_se": f05["n_dot_se"],
            "tau_dpsi05": f05["tau_life_mean"],
            "little_dpsi05": f05["little_ratio"],
            "flux_frac_dpsi05": f05["flux_frac"],
            # Additional flux cutoffs
            "n_dot_dpsi10": f10["n_dot"],
            "n_dot_dpsi10_se": f10["n_dot_se"],
            "n_dot_dpsi15": f15["n_dot"],
            "n_dot_dpsi20": f20["n_dot"],
            # Fixed physical cumulative active-time cutoffs
            "n_dot_T02": t02["n_dot"],
            "n_dot_T04": t04["n_dot"],
            "n_dot_T04_se": t04["n_dot_se"],
            "tau_T04": t04["tau_life_mean"],
            "flux_frac_T04": t04["flux_frac"],
            "n_dot_T06": t06["n_dot"],
            "n_dot_T09": t09["n_dot"],
            # Alfven-normalized cumulative active-time cutoff
            "n_dot_alf06": a06["n_dot"],
            "n_dot_alf06_se": a06["n_dot_se"],
            # Cadence stride-2 sensitivity checks
            "n_dot_dpsi05_s2": s2["flux_cutoffs"]["0.05"]["n_dot"] if s2 else None,
            "n_dot_dpsi10_s2": s2["flux_cutoffs"]["0.10"]["n_dot"] if s2 else None,
            "n_dot_T04_s2": s2["Tmin_cutoffs"]["0.04"]["n_dot"] if s2 else None,
            "n_dot_T06_s2": s2["Tmin_cutoffs"]["0.06"]["n_dot"] if s2 else None,
            # Debounced episode sensitivity
            "n_dot_dpsi05_deb": ana["tracking_debounce_0.04"]["flux_cutoffs"]["0.05"]["n_dot"],
            "n_dot_dpsi10_deb": ana["tracking_debounce_0.04"]["flux_cutoffs"]["0.10"]["n_dot"],
            "n_dot_T04_deb": ana["tracking_debounce_0.04"]["Tmin_cutoffs"]["0.04"]["n_dot"],
            # Threshold sensitivities
            "thresh_sens": ana["threshold_sensitivity"],
            # Legacy active-only 2-frame rate at stride 1 & stride 2
            "legacy_2f_s1": ana["tracking_legacy_active_only"]["stride_1"]["minF_2"],
            "legacy_2f_s2": ana["tracking_legacy_active_only"].get("stride_2", {}).get("minF_2"),
            # Morphology & regime
            "delta_cs": mo["delta_cs_med"],
            "L_cs": mo["L_cs_med"],
            "aspect": mo["aspect_med"],
            "bup_mean": mo["bup_mean"],
            "R_loc": mo["R_loc_med"],
            "chi_ion": mo["chi_ion_med"],
            "frac_eonly": mo["frac_eonly"],
            "rice_ratio": rc["ratio_to_rice"],
            "khan_lc_ratio": kh["ratio_bup_to_lc"] if kh else None,
            "khan_dcs_ratio": kh["ratio_bup_to_dcs"] if kh else None,
            # Aluie feedback
            "f_area": al["f_area"] if al else None,
            "f_area_allJ": al["f_area_allJ"] if al else None,
            "diss_J2_rec": al["diss_J2_rec_frac"] if al else None,
            "diss_hyp_rec": al["diss_hyp_rec_frac"] if al else None,
            "diss_J2_allJ": al["diss_J2_allJ_frac"] if al else None,
            "diss_hyp_allJ": al["diss_hyp_allJ_frac"] if al else None,
            "max_cons_err": al["max_cons_err"] if al else None,
            "inv_Pi_B": inv_Pi_B,
            "inv_Pi_B_rec": inv_Pi_B_rec,
            "fwd_Pi_tot": fwd_Pi_tot,
            "fwd_Pi_rec_frac": fwd_Pi_rec_frac,
            "fwd_Pi_B_rec_frac": fwd_Pi_B_rec_frac,
            "fwd_Pi_hall_rec_frac": fwd_Pi_hall_rec_frac,
            "fwd_conc": fwd_conc,
            "subion_Pi_rec_frac": subion_Pi_rec_frac,
            "subion_conc": subion_conc,
        }
        rows.append(row)

        if sp["suite"] == "A":
            cadence_audit[sp["key"]] = {
                "topo": ana["tracking_topo"],
                "legacy_active_only": ana["tracking_legacy_active_only"],
            }

    # Refit across N=19 independent isotropic forced runs (B1 + B2 + B3 + B4 + C)
    iso = [r for r in rows if r["suite"] in ("B1", "B2", "B3", "B4", "C")]
    const_blc = [r for r in rows if r["suite"] in ("B1", "B4", "C")]

    fits = {
        "n_iso_runs": len(iso),
        "n_const_blc_runs": len(const_blc),
        "flux_cutoffs": {
            "eta_0.05": fit_m1_m2(iso, lambda r: r["n_dot_dpsi05"], lambda r: r["n_dot_dpsi05_se"], n_boot=500),
            "eta_0.10": fit_m1_m2(iso, lambda r: r["n_dot_dpsi10"], lambda r: r["n_dot_dpsi10_se"], n_boot=500),
            "eta_0.15": fit_m1_m2(iso, lambda r: r["n_dot_dpsi15"], n_boot=200),
            "eta_0.20": fit_m1_m2(iso, lambda r: r["n_dot_dpsi20"], n_boot=200),
        },
        "flux_eta0.05_stride2": fit_m1_m2(iso, lambda r: r["n_dot_dpsi05_s2"], n_boot=200),
        "flux_eta0.10_stride2": fit_m1_m2(iso, lambda r: r["n_dot_dpsi10_s2"], n_boot=200),
        "flux_eta0.05_debounce": fit_m1_m2(iso, lambda r: r["n_dot_dpsi05_deb"], n_boot=200),
        "alfven_duration_0.06": fit_m1_m2(iso, lambda r: r["n_dot_alf06"], lambda r: r["n_dot_alf06_se"], n_boot=500),
        "fixed_Tmin_all19": {
            "T_0.02": fit_m1_m2(iso, lambda r: r["n_dot_T02"], n_boot=200),
            "T_0.04": fit_m1_m2(iso, lambda r: r["n_dot_T04"], lambda r: r["n_dot_T04_se"], n_boot=300),
            "T_0.06": fit_m1_m2(iso, lambda r: r["n_dot_T06"], n_boot=200),
            "T_0.09": fit_m1_m2(iso, lambda r: r["n_dot_T09"], n_boot=200),
        },
        "fixed_Tmin_const_blc": {
            "T_0.02": fit_m1_m2(const_blc, lambda r: r["n_dot_T02"], n_boot=200),
            "T_0.04": fit_m1_m2(const_blc, lambda r: r["n_dot_T04"], lambda r: r["n_dot_T04_se"], n_boot=300),
            "T_0.06": fit_m1_m2(const_blc, lambda r: r["n_dot_T06"], n_boot=200),
            "T_0.09": fit_m1_m2(const_blc, lambda r: r["n_dot_T09"], n_boot=200),
        },
        "fixed_T0.04_stride2": fit_m1_m2(const_blc, lambda r: r["n_dot_T04_s2"], n_boot=200),
        "threshold_sensitivity_dpsi05": {
            th: fit_m1_m2(iso, lambda r, th=th: r["thresh_sens"][th]["dpsi_0.05"], n_boot=0)
            for th in ("thJ_1.0", "thJ_2.0", "thE_0.5", "thE_2.0")
        },
        "threshold_sensitivity_dpsi10": {
            th: fit_m1_m2(iso, lambda r, th=th: r["thresh_sens"][th]["dpsi_0.10"], n_boot=0)
            for th in ("thJ_1.0", "thJ_2.0", "thE_0.5", "thE_2.0")
        },
    }

    # Fixed-dissipation amplitude exponent (B3fix_b0.12, B1_ri0.22, B3fix_b0.45)
    rmap = {r["key"]: r for r in rows}
    if all(k in rmap for k in ("B3fix_b0.12", "B1_ri0.22", "B3fix_b0.45")):
        b3 = [rmap["B3fix_b0.12"], rmap["B1_ri0.22"], rmap["B3fix_b0.45"]]
        bs = np.array([r["b_rms"] for r in b3])
        lcs = np.array([r["lc"] for r in b3])
        ys = np.array([r["n_dot_dpsi05"] for r in b3])
        m2 = fits["flux_cutoffs"]["eta_0.05"]["M2"]
        cr, ad = m2["c_rho"], m2["alpha_de"]
        y_corr = np.array([r["n_dot_dpsi05"] / ((1.0 / r["lc"]**3) * math.sqrt(1.0 + (cr * r["rho_star"] / r["lc"])**2) * (r["lc"] / r["d_e"])**ad) for r in b3])
        fits["fixed_dissipation_b_exponent_dpsi05"] = {
            "raw": float(np.polyfit(np.log(bs), np.log(ys), 1)[0]),
            "lc_corrected": float(np.polyfit(np.log(bs), np.log(y_corr), 1)[0]),
        }

    # Anisotropy comparison against M2 (dpsi_0.05)
    if fits["flux_cutoffs"]["eta_0.05"] and "B5_aniso2" in rmap and "B5_aniso4" in rmap:
        m2 = fits["flux_cutoffs"]["eta_0.05"]["M2"]
        aniso_cmp = {}
        for k in ("B5_aniso2", "B5_aniso4"):
            r = rmap[k]
            pred = m2["C0"] * (r["b_rms"] / r["lc"]**3) * math.sqrt(1.0 + (m2["c_rho"] * r["rho_star"] / r["lc"])**2) * (r["lc"] / r["d_e"])**m2["alpha_de"]
            aniso_cmp[k] = {"obs": r["n_dot_dpsi05"], "pred_M2": pred, "obs_over_pred": r["n_dot_dpsi05"] / pred}
        fits["anisotropy_B5_vs_M2_dpsi05"] = aniso_cmp

    # Save campaign_summary.json and runs_table.csv
    summary_out = {
        "campaign_note": "Revised production campaign: clock-independent uniform physical snapshot cadence, topological X-point track first-activation analysis (active time and full-|Ez| flux proxy accumulated across gaps, full Ez including direct magnetic forcing F_Psi), expanded-mask Aluie transfer and magnetic hyperdissipation shares, and two-seed cadence sensitivity audit.",
        "rows": rows,
        "scaling_fits": fits,
        "cadence_audit": cadence_audit,
        "aluie_profiles": aluie_profiles,
    }
    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "campaign_summary.json"), "w") as f:
        json.dump(summary_out, f, indent=2)

    csv_cols = [c for c in rows[0].keys() if c != "thresh_sens"] if rows else []
    with open(os.path.join(DATA_DIR, "runs_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=csv_cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r[c] for c in csv_cols})

    print(f"\n[REFIT COMPLETE] Saved {len(rows)} rows to data/campaign_summary.json and data/runs_table.csv.")
    for name, fobj in [
        ("Flux eta=0.05 (N=19)", fits["flux_cutoffs"]["eta_0.05"]),
        ("Flux eta=0.05 stride2", fits["flux_eta0.05_stride2"]),
        ("Flux eta=0.05 debounce", fits["flux_eta0.05_debounce"]),
        ("Flux eta=0.10 (N=19)", fits["flux_cutoffs"]["eta_0.10"]),
        ("Flux eta=0.10 stride2", fits["flux_eta0.10_stride2"]),
        ("Flux eta=0.15 (N=19)", fits["flux_cutoffs"]["eta_0.15"]),
        ("Flux eta=0.20 (N=19)", fits["flux_cutoffs"]["eta_0.20"]),
        ("Alfven cT=0.06 (N=19)", fits["alfven_duration_0.06"]),
        ("Fixed T>=0.02 (const b,lc)", fits["fixed_Tmin_const_blc"]["T_0.02"]),
        ("Fixed T>=0.04 (const b,lc)", fits["fixed_Tmin_const_blc"]["T_0.04"]),
        ("Fixed T>=0.04 stride2", fits["fixed_T0.04_stride2"]),
        ("Fixed T>=0.06 (const b,lc)", fits["fixed_Tmin_const_blc"]["T_0.06"]),
        ("Fixed T>=0.09 (const b,lc)", fits["fixed_Tmin_const_blc"]["T_0.09"]),
    ]:
        if fobj:
            m2 = fobj["M2"]
            print(f"  {name:27s}: C0={m2['C0']:.5f}, c_rho={m2['c_rho']:.3f}, alpha_d={m2['alpha_de']:+.3f} (OLS {m2['OLS_alpha_de']:+.3f}), "
                  f"R2={m2['R2_log']:.4f}, RMSE={m2['RMSE_log']:.4f}, eonly/ion={fobj['ratio_B1_eonly_over_ioncp'] or 0:.3f}, "
                  f"de02/de06={fobj['ratio_B4_de020_over_de060'] or 0:.2f}")
    return summary_out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-params", action="store_true", help="Only write data/run_parameters.csv")
    parser.add_argument("--all", action="store_true", help="Run all 27 production simulations")
    parser.add_argument("--suite", type=str, default=None, help="Run a single suite (A, B1, B2, B3, B4, B5, C)")
    parser.add_argument("--run", type=str, default=None, help="Run a single simulation by key")
    parser.add_argument("--refit", action="store_true", help="Aggregate analysis.json files into data/campaign_summary.json")
    parser.add_argument("--workdir", type=str, default="./repro_runs", help="Working directory for run outputs")
    parser.add_argument("--keep-snaps", action="store_true", help="Keep raw snap_*.bin files after analysis")
    parser.add_argument("--force", action="store_true", help="Re-run even if analysis.json already exists")
    args = parser.parse_args()

    specs = build_campaign_specs()
    write_parameters_csv(specs, os.path.join(DATA_DIR, "run_parameters.csv"))
    print(f"Wrote {len(specs)} run specifications to {os.path.join(DATA_DIR, 'run_parameters.csv')}", flush=True)
    if args.write_params:
        return

    os.makedirs(args.workdir, exist_ok=True)
    bin_path = compile_solver(os.path.join(args.workdir, "solver2d"))

    selected = []
    if args.all:
        selected = specs
    elif args.suite:
        selected = [s for s in specs if s["suite"] == args.suite]
    elif args.run:
        selected = [s for s in specs if s["key"] == args.run]

    t_start = time.perf_counter()
    for sp in selected:
        run_one(sp, bin_path, args.workdir, keep_snaps=args.keep_snaps, force=args.force)

    if args.refit:
        aggregate_and_refit(specs, args.workdir)
    print(f"Total elapsed: {time.perf_counter() - t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
