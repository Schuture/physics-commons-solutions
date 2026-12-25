"""Reproducible experiment suite for PC-011523:
When does a rule of mixtures predict the net triboelectric charge of a
heterogeneous multi-asperity contact?

Run with single-threaded BLAS to obey core budget:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011523/run_experiments.py
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.ndimage import label

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))

from bem_contact import (  # noqa: E402
    generate_correlated_random_field,
    generate_master_modes,
    generate_self_affine_surface,
    solve_contact_dense_bem,
    solve_contact_fft_bem,
    wavevectors,
    westergaard_exact,
)
from electrostatics import (  # noqa: E402
    AIR_A,
    AIR_B,
    AIR_GAMMA,
    AIR_P_ATM,
    EPS0,
    E_CHARGE,
    band_bending_sensitivity,
    bruggeman_2d,
    gap_transfer_kernel,
    gaussian_clipped_charge_rom_ratio,
    hashin_shtrikman_2d,
    paschen_min_point,
    paschen_voltage,
    semiconductor_band_bending_charge,
    sigma_paschen_threshold_mode,
    simulate_paschen_discharge_3d,
    solve_dielectric_composite_2d,
    solve_equipotential_3d_bem,
)


def save_json(name: str, obj: dict) -> None:
    path = DATA_DIR / name
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"[saved] {path} ({path.stat().st_size} bytes)", flush=True)


def exp0_validations() -> dict:
    print("=== EXP 0: SOLVER VALIDATIONS ===", flush=True)
    out = {}

    # 0a. Westergaard 1D periodic contact convergence (N = 64..1024)
    L = 100e-6
    E_star = 35.56e9  # glass-like E=64 GPa, nu=0.2 -> E/(2*(1-nu^2)) = 33.33 GPa (close)
    h0 = 0.2e-6
    p_star = math.pi * E_star * h0 / L
    p0 = 0.25 * p_star
    west = []
    for N in [64, 128, 256, 512, 1024]:
        x = np.arange(N) * (L / N)
        X, _ = np.meshgrid(x, x)
        z = h0 * np.cos(2.0 * math.pi * X / L)
        t0 = time.time()
        res = solve_contact_fft_bem(z, L, E_star, p0, tol_gap=1e-9, tol_force=1e-9, max_iter=2000)
        dt = time.time() - t0
        p_ex, a_ex = westergaard_exact(x, L, E_star, h0, p0)
        p_num = res["p"][0, :]
        l2 = float(np.sqrt(np.mean((p_num - p_ex) ** 2)) / np.sqrt(np.mean(p_ex**2)))
        linf = float(np.max(np.abs(p_num - p_ex)) / np.max(p_ex))
        west.append({
            "N": N, "iters": res["iters"], "time_s": round(dt, 3),
            "area_frac": res["area_frac"], "area_frac_exact": 2.0 * a_ex / L,
            "area_err": abs(res["area_frac"] - 2.0 * a_ex / L),
            "L2_rel": l2, "Linf_rel": linf, "gap_err": res["gap_err"], "force_err": res["force_err"],
        })
    out["westergaard"] = west

    # 0b. Hertz sphere-on-flat (well-resolved: L = 12 * a_H)
    R = 100e-6
    F = 0.5e-3
    a_h = (3.0 * F * R / (4.0 * E_star)) ** (1.0 / 3.0)
    pmax_h = 3.0 * F / (2.0 * math.pi * a_h * a_h)
    L_h = 12.0 * a_h
    p0_h = F / (L_h * L_h)
    hertz = []
    for N in [64, 128, 256, 512]:
        x = (np.arange(N) - N / 2 + 0.5) * (L_h / N)
        X, Y = np.meshgrid(x, x)
        z = -(X * X + Y * Y) / (2.0 * R)
        res = solve_contact_fft_bem(z, L_h, E_star, p0_h, tol_gap=1e-9, tol_force=1e-9, max_iter=1500)
        a_num = math.sqrt(res["area_frac"] * L_h * L_h / math.pi)
        pmax_num = float(np.max(res["p"]))
        hertz.append({
            "N": N, "a_num_um": a_num * 1e6, "a_exact_um": a_h * 1e6,
            "a_rel_err": a_num / a_h - 1.0,
            "pmax_num_GPa": pmax_num / 1e9, "pmax_exact_GPa": pmax_h / 1e9,
            "pmax_rel_err": pmax_num / pmax_h - 1.0,
            "gap_err": res["gap_err"],
        })
    out["hertz"] = hertz

    # 0c. Dense BEM vs FFT-BEM cross-check on 2D random fractal surface
    dense_chk = []
    for N in [16, 24]:
        z, _ = generate_self_affine_surface(
            N, L, H=0.8, q_low_idx=1, q_roll_idx=2, q_high_idx=6, target_hrms_slope=0.05, seed=42
        )
        p_t = 0.02 * E_star * 0.05
        r_fft = solve_contact_fft_bem(z, L, E_star, p_t, tol_gap=1e-11, tol_force=1e-11, max_iter=3000)
        p_den = solve_contact_dense_bem(z, L, E_star, p_t, tol=1e-11)
        dense_chk.append({
            "N": N,
            "area_fft": r_fft["area_frac"],
            "area_dense": float(np.mean(p_den > 0)),
            "Linf_rel_diff": float(np.max(np.abs(r_fft["p"] - p_den)) / np.max(p_den)),
            "L2_rel_diff": float(np.sqrt(np.mean((r_fft["p"] - p_den) ** 2)) / np.sqrt(np.mean(p_den**2))),
        })
    out["dense_vs_fft_bem"] = dense_chk

    # 0d. 2D dielectric FV solver checks (laminates + Keller duality on smooth periodic field)
    N_d = 64
    eps_par = np.where(np.indices((N_d, N_d))[0] < N_d // 2, 1.0, 100.0)
    eps_ser = np.where(np.indices((N_d, N_d))[1] < N_d // 2, 1.0, 100.0)
    e_par = solve_dielectric_composite_2d(eps_par)
    e_ser = solve_dielectric_composite_2d(eps_ser)
    # Exact Keller duality: eps_eff_x(e1, e2; chi) * eps_eff_z(e2, e1; chi) = e1 * e2
    # Use a smooth circular disk inclusion (no sharp 90 deg corners) and check N=32,64,128
    keller_conv = []
    for Nk in [32, 64, 128]:
        ck = (np.arange(Nk) + 0.5) / Nk - 0.5
        Xk, Yk = np.meshgrid(ck, ck)
        disk = (Xk * Xk + Yk * Yk) < (0.39894228**2)  # exact area fraction f = 0.5
        ea = solve_dielectric_composite_2d(np.where(disk, 100.0, 1.0))
        eb = solve_dielectric_composite_2d(np.where(disk, 1.0, 100.0).T)
        keller_conv.append({"N": Nk, "ea": ea, "eb": eb, "product": ea * eb, "rel_err": abs(ea * eb - 100.0) / 100.0})
    out["dielectric_fv"] = {
        "parallel_num": e_par, "parallel_exact": 50.5,
        "series_num": e_ser, "series_exact": 2.0 * 1.0 * 100.0 / 101.0,
        "keller_ea": keller_conv[-1]["ea"], "keller_eb": keller_conv[-1]["eb"],
        "keller_product": keller_conv[-1]["product"],
        "keller_exact": 100.0, "keller_rel_err": keller_conv[-1]["rel_err"],
        "keller_convergence": keller_conv,
    }

    # 0e. 3D equipotential BEM (with far-field tail) vs exact free-sheet Fourier law
    N_b = 32
    L_e = 100e-9
    xb = (np.arange(N_b) + 0.5) * L_e / N_b
    Xb, _ = np.meshgrid(xb, xb)
    q1 = 2.0 * math.pi / L_e
    Vc = 1.0 + 0.5 * np.cos(q1 * Xb)
    bem_chk = []
    for d_flat in [2e-9, 5e-9, 15e-9]:
        rb = solve_equipotential_3d_bem(Vc, np.full((N_b, N_b), d_flat), L_e, eps_r=1.0, n_rings=6, near_cells=3)
        sig_ex = EPS0 * (1.0 / d_flat + 0.5 * (2.0 * q1 / (1.0 - math.exp(-2.0 * q1 * d_flat))) * np.cos(q1 * Xb))
        l2 = float(np.sqrt(np.mean((rb["sigma_bem"] - sig_ex) ** 2)) / np.sqrt(np.mean(sig_ex**2)))
        bem_chk.append({
            "d_nm": d_flat * 1e9, "qd": q1 * d_flat,
            "L2_rel_err_vs_freesheet": l2,
            "mean_ratio": rb["mean_bem"] / (EPS0 / d_flat),
        })
    out["bem_3d_electrostatics"] = bem_chk

    # 0f. 3D Paschen solver exact single-mode check
    smin, vmin = paschen_min_point()
    t_slab = 100e-6
    er = 3.0
    sp0, s0_star = sigma_paschen_threshold_mode(0.0, t_slab, er)
    L_p = 200e-6
    N_p = 64
    xp = np.arange(N_p) * L_p / N_p
    Xp, _ = np.meshgrid(xp, xp)
    qv = 2.0 * math.pi / 50e-6
    spq, sq_star = sigma_paschen_threshold_mode(qv, t_slab, er)
    _, _, qp = wavevectors(N_p, L_p)
    p_chk = []
    for label_s, sig_in, ref_val, is_uni in [
        ("uniform_0.95", np.full((N_p, N_p), 0.95 * sp0), 0.95 * sp0, True),
        ("uniform_2.50", np.full((N_p, N_p), 2.50 * sp0), sp0, True),
        ("sin50um_0.95", 0.95 * spq * np.cos(qv * Xp), 0.95 * spq / math.sqrt(2.0), False),
        ("sin50um_2.00", 2.00 * spq * np.cos(qv * Xp), spq / math.sqrt(2.0), False),
    ]:
        rd = simulate_paschen_discharge_3d(sig_in, L_p, t_slab, er, alpha_res=1.0, n_s=250, s_max=1e-2)
        s_ver = np.geomspace(smin * 1.01, 1e-2, 400)
        sh = np.fft.rfft2(rd["sigma_ret"])
        max_r = 0.0
        for sv in s_ver:
            Vg = np.fft.irfft2(sh * gap_transfer_kernel(qp, float(sv), t_slab, er), s=(N_p, N_p))
            max_r = max(max_r, float(np.max(np.abs(Vg)) / paschen_voltage(float(sv))))
        p_chk.append({
            "case": label_s,
            "val_ret": rd["mean_ret"] if is_uni else rd["rms_ret"],
            "val_ref": ref_val,
            "ratio_to_ref": (rd["mean_ret"] if is_uni else rd["rms_ret"]) / ref_val,
            "final_max_Vg_over_Vp": max_r,
            "n_steps": rd["n_discharge_steps"],
        })
    out["paschen_solver"] = {
        "s_min_um": smin * 1e6, "V_min_V": vmin,
        "sigma_P_uniform_uCm2": sp0 * 1e6, "s_star_uniform_um": s0_star * 1e6,
        "sigma_P_sin50um_uCm2": spq * 1e6, "s_star_sin50um_um": sq_star * 1e6,
        "cases": p_chk,
    }

    # 0g. Exact Gaussian clipping formula vs 2e6 Monte Carlo samples
    rng = np.random.default_rng(123)
    zs = rng.standard_normal(2_000_000)
    mc_max_err = 0.0
    for eta in [0.1, 0.5, 1.0, 3.0, 8.0]:
        for zeta in [0.5, 1.5]:
            for ar in [1.0, 0.0, -0.3]:
                an = float(gaussian_clipped_charge_rom_ratio(eta, zeta, ar))
                xmc = 1.0 + eta * zs
                ymc = float(np.mean(np.where(np.abs(xmc) <= zeta, xmc, np.sign(xmc) * ar * zeta)))
                mc_max_err = max(mc_max_err, abs(an - ymc))
    out["gaussian_clip_mc_max_err"] = mc_max_err

    save_json("exp0_validations.json", out)
    return out


def exp1_contact_and_convergence() -> dict:
    print("=== EXP 1: FRACTAL CONTACT MESH CONVERGENCE & PERSSON SCALING ===", flush=True)
    L = 100e-6
    E_star = 33.333e9  # glass-glass E=64 GPa, nu=0.2 (Peng et al. 2026)
    H = 0.8
    h_prime = 0.05
    p0_dimless = 0.03
    p0 = p0_dimless * E_star * h_prime

    # 1a. True mesh refinement of the EXACT SAME 3 continuous surfaces across N = 128, 256, 512, 1024
    mesh_rows = []
    for seed in [10, 11, 12]:
        modes = generate_master_modes(q_high_max=32, seed=seed)
        row_s = {"seed": seed, "levels": []}
        for N in [128, 256, 512, 1024]:
            z, meta = generate_self_affine_surface(
                N, L, H=H, q_low_idx=1, q_roll_idx=4, q_high_idx=32,
                target_hrms_slope=h_prime, seed=seed, z_fixed_modes=modes,
            )
            t0 = time.time()
            res = solve_contact_fft_bem(z, L, E_star, p0, tol_gap=1e-8, tol_force=1e-8, max_iter=1500)
            dt = time.time() - t0
            pc = res["p"][res["mask"]]
            # Also compute charge-weighted quantities on the exact contact mask using a fixed smooth V_c
            x = np.arange(N) * (L / N)
            X, Y = np.meshgrid(x, x)
            Vc = 1.0 + 1.5 * np.sin(2.0 * math.pi * 2 * X / L) * np.cos(2.0 * math.pi * 2 * Y / L)
            Np = 1e22 * np.exp(0.8 * np.cos(2.0 * math.pi * 3 * X / L))
            sig_bb = semiconductor_band_bending_charge(np.maximum(Vc, 0.0), Np, d=1e-9, eps_r=3.0)
            vc_m = Vc[res["mask"]]
            np_m = Np[res["mask"]]
            c_rom = float(np.mean(sig_bb[res["mask"]]))
            p_rom = float(semiconductor_band_bending_charge(float(np.mean(vc_m)), float(np.mean(np_m)), d=1e-9, eps_r=3.0))
            row_s["levels"].append({
                "N": N, "time_s": round(dt, 3), "iters": res["iters"],
                "gap_err": res["gap_err"], "force_err": res["force_err"],
                "area_frac": res["area_frac"],
                "p_mean_over_Estar_hp": res["p_mean_contact"] / (E_star * h_prime),
                "p_std_over_p_mean": float(np.std(pc) / np.mean(pc)),
                "kappa_P": res["area_frac"] / p0_dimless,
                "bb_C_over_P": c_rom / p_rom,
                "g_rms_nm": float(np.std(res["g"])) * 1e9,
                "h_rms_nm": meta["h_rms"] * 1e9,
            })
            print(f"  seed={seed} N={N:4d} t={dt:5.2f}s A/A0={res['area_frac']:.5f} p_std/p_m={np.std(pc)/np.mean(pc):.4f} bb_C/P={c_rom/p_rom:.5f}", flush=True)
        mesh_rows.append(row_s)

    # 1b. Persson contact-area fraction scaling across H = 0.5, 0.7, 0.8 (N=256, M=8; plus N=512 check at H=0.8)
    persson_rows = []
    loads = [0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.25]
    for H_val in [0.5, 0.7, 0.8]:
        for pd in loads:
            af_list, k_list, pcv_list = [], [], []
            for m in range(8):
                z, _ = generate_self_affine_surface(
                    256, L, H=H_val, q_low_idx=1, q_roll_idx=4, q_high_idx=48,
                    target_hrms_slope=h_prime, seed=1000 + int(100 * H_val) + m,
                )
                r = solve_contact_fft_bem(z, L, E_star, pd * E_star * h_prime, tol_gap=1e-7, tol_force=1e-7, max_iter=1000)
                pc = r["p"][r["mask"]]
                af_list.append(r["area_frac"])
                k_list.append(r["area_frac"] / pd)
                pcv_list.append(float(np.std(pc) / np.mean(pc)))
            persson_rows.append({
                "H": H_val, "N": 256, "p0_dimless": pd,
                "area_mean": float(np.mean(af_list)), "area_se": float(np.std(af_list, ddof=1) / math.sqrt(len(af_list))),
                "kappa_mean": float(np.mean(k_list)), "kappa_se": float(np.std(k_list, ddof=1) / math.sqrt(len(k_list))),
                "p_cv_mean": float(np.mean(pcv_list)), "p_cv_se": float(np.std(pcv_list, ddof=1) / math.sqrt(len(pcv_list))),
            })

    # 1c. Bandwidth / magnification check at N=512 (q_high = 16, 32, 64, 128)
    bw_rows = []
    for qh in [16, 32, 64, 128]:
        z, _ = generate_self_affine_surface(
            512, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=qh,
            target_hrms_slope=h_prime, seed=200,
        )
        r = solve_contact_fft_bem(z, L, E_star, 0.03 * E_star * h_prime, tol_gap=1e-8, tol_force=1e-8, max_iter=1500)
        pc = r["p"][r["mask"]]
        bw_rows.append({
            "N": 512, "q_high": qh, "area_frac": r["area_frac"], "kappa_P": r["area_frac"] / 0.03,
            "p_cv": float(np.std(pc) / np.mean(pc)),
            "p_max_over_p_mean": float(np.max(pc) / np.mean(pc)),
        })

    # 1d. Contact pressure histogram (normalized p / p_mean_c) at N=512, H=0.8, p0_dimless=0.03
    z_h, _ = generate_self_affine_surface(512, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=64, target_hrms_slope=h_prime, seed=300)
    r_h = solve_contact_fft_bem(z_h, L, E_star, 0.03 * E_star * h_prime, tol_gap=1e-8, tol_force=1e-8, max_iter=1500)
    pnorm = r_h["p"][r_h["mask"]] / r_h["p_mean_contact"]
    hist, edges = np.histogram(pnorm, bins=np.linspace(0.0, 5.0, 26), density=True)

    out = {
        "params": {"L_m": L, "E_star_Pa": E_star, "H": H, "h_prime_rms": h_prime, "p0_dimless": p0_dimless},
        "mesh_convergence": mesh_rows,
        "persson_scaling": persson_rows,
        "bandwidth_check": bw_rows,
        "pressure_pdf_H08": {
            "bin_centers": (0.5 * (edges[:-1] + edges[1:])).tolist(),
            "pdf": hist.tolist(),
            "area_frac": r_h["area_frac"],
            "p_cv": float(np.std(pnorm)),
            "p99": float(np.quantile(pnorm, 0.99)),
        },
    }
    save_json("exp1_contact_and_convergence.json", out)
    return out


def exp2_equipotential_theorem2() -> dict:
    print("=== EXP 2: EQUIPOTENTIAL EFFECTIVE WORK FUNCTION & 3D BEM ===", flush=True)
    out = {}

    # 2a. Binary capacitance contrast sweep vs exact Theorem 2 formula
    ratios = [1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 300.0, 1000.0]
    bin_rows = []
    V1, V2 = 1.0, 0.0
    for f in [0.05, 0.2, 0.5, 0.8]:
        V_bar = f * V1 + (1.0 - f) * V2
        for r in ratios:
            C1, C2 = r, 1.0
            V_eff_ex = (f * C1 * V1 + (1.0 - f) * C2 * V2) / (f * C1 + (1.0 - f) * C2)
            shift_ex = (V_eff_ex - V_bar) / (V1 - V2)
            # Check numerically on 128x128 random binary grid
            fld = generate_correlated_random_field(128, 1.0, xi=0.05, seed=int(100 * f), kind="binary", binary_f=f)
            C_g = np.where(fld > 0, C1, C2)
            V_g = np.where(fld > 0, V1, V2)
            V_eff_num = float(np.sum(C_g * V_g) / np.sum(C_g))
            bin_rows.append({
                "f": f, "C1_over_C2": r, "V_eff": V_eff_ex, "V_bar": V_bar,
                "shift_exact": shift_ex,
                "shift_num_err": abs((V_eff_num - V_bar) / (V1 - V2) - shift_ex),
                "crossover_r": (1.0 - f) / f,
            })
    out["binary_capacitance_contrast"] = bin_rows

    # 2b. Full 3D BEM vs local capacitance-weighted PP vs area-weighted V_bar on rough fractal gaps
    L_e = 200e-9
    d0 = 1.0e-9
    N_b = 32
    bem_rows = []
    # Rough gap from fractal contact (scaled gap amplitude g_rms / d0)
    z_r, _ = generate_self_affine_surface(N_b, L_e, H=0.8, q_low_idx=1, q_roll_idx=2, q_high_idx=8, target_hrms_slope=0.05, seed=77)
    r_c = solve_contact_fft_bem(z_r, L_e, 33.33e9, 0.03 * 33.33e9 * 0.05, tol_gap=1e-9, tol_force=1e-9)
    g_base = r_c["g"]
    g_rms_base = float(np.std(g_base))

    for g_ratio in [0.0, 0.5, 2.0, 5.0]:
        g_use = (g_base / g_rms_base) * (g_ratio * d0) if g_ratio > 0 else np.zeros_like(g_base)
        d_loc = d0 + g_use
        for xi_nm in [5.0, 15.0, 40.0, 100.0]:
            # Correlated potential V_c (higher on contact peaks? Test BOTH uncorrelated & height-correlated!)
            vc_raw = generate_correlated_random_field(N_b, L_e, xi=xi_nm * 1e-9, seed=91, kind="gaussian")
            V_uncorr = 1.0 + 1.0 * vc_raw  # eta_V = 1
            res_u = solve_equipotential_3d_bem(V_uncorr, d_loc, L_e, eps_r=1.0, n_rings=4, near_cells=3)
            # Also anti-correlated with gap (peaks have higher V_c, e.g. different crystal face / oxide stripped)
            g_z = (g_use - np.mean(g_use)) / (np.std(g_use) if np.std(g_use) > 0 else 1.0)
            V_corr = 1.0 - 1.0 * g_z if g_ratio > 0 else V_uncorr
            res_c = solve_equipotential_3d_bem(V_corr, d_loc, L_e, eps_r=1.0, n_rings=4, near_cells=3)
            bem_rows.append({
                "N": N_b, "g_rms_over_d0": g_ratio, "xi_over_d_mean": (xi_nm * 1e-9) / float(np.mean(d_loc)),
                "uncorr_Veff_bem": res_u["V_eff_bem"], "uncorr_Veff_pp": res_u["V_eff_pp"],
                "uncorr_Varea": res_u["V_mean_area"],
                "uncorr_mean_bem_over_pp": res_u["mean_bem"] / res_u["mean_pp"],
                "corr_Veff_bem": res_c["V_eff_bem"], "corr_Veff_pp": res_c["V_eff_pp"],
                "corr_Varea": res_c["V_mean_area"],
                "corr_mean_bem_over_pp": res_c["mean_bem"] / res_c["mean_pp"],
            })
    out["rough_gap_3d_bem"] = bem_rows

    # 2c. Convergence check of 3D BEM (N=16, 24, 32, 48) on one correlated rough case
    conv_bem = []
    for N_c in [16, 24, 32, 48]:
        xc = (np.arange(N_c) + 0.5) * L_e / N_c
        Xc, Yc = np.meshgrid(xc, xc)
        d_c = d0 * (1.0 + 1.5 * (1.0 - np.cos(2.0 * math.pi * Xc / L_e)))
        V_c = 1.0 + 1.0 * np.cos(2.0 * math.pi * Xc / L_e)
        rc = solve_equipotential_3d_bem(V_c, d_c, L_e, eps_r=1.0, n_rings=5, near_cells=3)
        conv_bem.append({
            "N": N_c, "V_eff_bem": rc["V_eff_bem"], "V_eff_pp": rc["V_eff_pp"],
            "mean_bem_over_pp": rc["mean_bem"] / rc["mean_pp"],
        })
    out["bem_mesh_convergence"] = conv_bem

    save_json("exp2_equipotential_theorem2.json", out)
    return out


def exp3_band_bending_theorem3() -> dict:
    print("=== EXP 3: NONLINEAR BAND-BENDING (OLSON-MARKS EQ. 20) ===", flush=True)
    out = {}
    d = 1e-9
    eps_r = 3.0
    eps = EPS0 * eps_r
    rng = np.random.default_rng(2026)
    g1 = rng.standard_normal(400_000)
    g2 = rng.standard_normal(400_000)

    # 3a. Universal sensitivity S(xi0) analytical vs Monte Carlo (xi0 = 2*eps*V/(e*Np*d^2))
    xi_grid = np.logspace(-3, 4, 29)
    sens_rows = []
    Np0 = 1e22  # m^-3
    for xi0 in xi_grid:
        Vm = float(xi0 * E_CHARGE * Np0 * d * d / (2.0 * eps))
        # Small-contrast eta_V = 0.2 clipped-normal
        eta = 0.2
        V_s = np.maximum(Vm * (1.0 + eta * g1), 1e-12 * Vm)
        s_c = float(np.mean(semiconductor_band_bending_charge(V_s, Np0, d=d, eps_r=eps_r)))
        s_p = float(semiconductor_band_bending_charge(float(np.mean(V_s)), Np0, d=d, eps_r=eps_r))
        rel_err = (s_c - s_p) / s_p
        S_num = -8.0 * rel_err / (float(np.std(V_s) / np.mean(V_s)) ** 2)
        S_ex = float(band_bending_sensitivity(xi0))
        sens_rows.append({"xi0": float(xi0), "Vm_V": Vm, "S_exact": S_ex, "S_num_eta02": S_num, "rel_err_eta02": rel_err})
    out["sensitivity_curve"] = sens_rows

    # 3b. Correlation / null-mode verification (xi0 = 100, eta_V = eta_N = 0.25)
    xi0 = 100.0
    Vm = xi0 * E_CHARGE * Np0 * d * d / (2.0 * eps)
    eta_v = 0.25
    eta_n = 0.25
    corr_rows = []
    for rho in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        u1 = g1
        u2 = rho * g1 + math.sqrt(max(0.0, 1.0 - rho * rho)) * g2
        sig_l = math.sqrt(math.log(1.0 + eta_v * eta_v))
        V_s = Vm * np.exp(sig_l * u1 - 0.5 * sig_l * sig_l)
        N_s = Np0 * np.exp(sig_l * u2 - 0.5 * sig_l * sig_l)
        s_c = float(np.mean(semiconductor_band_bending_charge(V_s, N_s, d=d, eps_r=eps_r)))
        s_p = float(semiconductor_band_bending_charge(float(np.mean(V_s)), float(np.mean(N_s)), d=d, eps_r=eps_r))
        th = -0.125 * float(band_bending_sensitivity(xi0)) * (eta_v**2 + eta_n**2 - 2.0 * rho * eta_v * eta_n)
        corr_rows.append({"rho_VN": rho, "rel_err_num": (s_c - s_p) / s_p, "rel_err_taylor": th})
    out["correlation_null_mode"] = corr_rows

    # 3c. Extreme binary dopant contrast r = N1/N2 -> inf, revealing DOUBLE plateau:
    #     1 -> sqrt(f) (intermediate Schottky 1 << r << xi2) -> f (metallic phase-1 r >> xi2)
    bin_n = []
    xi_high = 1e6
    Vm_h = xi_high * E_CHARGE * Np0 * d * d / (2.0 * eps)
    for f in [0.1, 0.3, 0.5, 0.8]:
        for r in [1.0, 10.0, 100.0, 1e3, 1e4, 1e6, 1e8, 1e10]:
            N1, N2 = r * Np0, Np0
            sc = f * semiconductor_band_bending_charge(Vm_h, N1, d=d, eps_r=eps_r) + (1.0 - f) * semiconductor_band_bending_charge(Vm_h, N2, d=d, eps_r=eps_r)
            sp_ = semiconductor_band_bending_charge(Vm_h, f * N1 + (1.0 - f) * N2, d=d, eps_r=eps_r)
            bin_n.append({"f": f, "N1_over_N2": r, "C_over_P": float(sc / sp_), "asymp_sqrt_f": math.sqrt(f), "asymp_f": f})
    out["extreme_dopant_contrast"] = bin_n

    # 3d. Bipolar high-contrast diode rectification (beta_rev in {0, 0.25, 0.5, 1.0})
    bip_rows = []
    Vm_b = 1.0
    xi_b = 2.0 * eps * Vm_b / (E_CHARGE * Np0 * d * d)
    for beta in [0.0, 0.25, 0.5, 1.0]:
        for eta in [0.1, 0.3, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
            V_s = Vm_b * (1.0 + eta * g1)
            s_c = float(np.mean(semiconductor_band_bending_charge(V_s, Np0, d=d, eps_r=eps_r, beta_rev=beta)))
            s_p = float(semiconductor_band_bending_charge(float(np.mean(V_s)), Np0, d=d, eps_r=eps_r, beta_rev=beta))
            bip_rows.append({"beta_rev": beta, "eta_V": eta, "xi0": xi_b, "C_over_P": s_c / s_p})
    out["bipolar_rectification"] = bip_rows

    save_json("exp3_band_bending_theorem3.json", out)
    return out


def exp4_paschen_phase_diagram_theorem4() -> dict:
    print("=== EXP 4: 3D PASCHEN DISCHARGE PHASE DIAGRAM & ROUGH GLASS ===", flush=True)
    out = {}
    t_slab = 100e-6
    er = 3.0
    sp0, s0_star = sigma_paschen_threshold_mode(0.0, t_slab, er)
    out["params"] = {
        "t_slab_m": t_slab, "eps_r": er, "A": AIR_A, "B": AIR_B, "gamma_se": AIR_GAMMA, "P_atm_Pa": AIR_P_ATM,
        "sigma_P_uniform_uCm2": sp0 * 1e6, "s_star_uniform_um": s0_star * 1e6,
    }

    # 4a. Mode threshold curve sigma_P(lam) / sigma_P(0)
    mode_rows = []
    for lam_um in [1.0, 2.0, 5.0, 10.0, 20.0, 45.0, 100.0, 200.0, 500.0, 1000.0]:
        spq, sq = sigma_paschen_threshold_mode(2.0 * math.pi / (lam_um * 1e-6), t_slab, er)
        mode_rows.append({
            "lam_um": lam_um, "lam_over_sstar": lam_um * 1e-6 / s0_star,
            "sigma_P_over_sp0": spq / sp0, "s_star_um": sq * 1e6,
        })
    out["mode_threshold_curve"] = mode_rows

    # 4b. 2D Phase diagram in (eta, xi / s_star) for zeta = 1.5 (subcritical mean) and zeta = 0.5 (supercritical mean)
    L_p = 600e-6
    N_p = 128
    M_ens = 6
    etas = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    xis_um = [6.0, 15.0, 45.0, 100.0, 200.0]
    phase = []
    for zeta in [1.5, 0.5]:
        mu = sp0 / zeta
        for xi_um in xis_um:
            m_use = 24 if xi_um >= 100.0 else 8
            for eta in etas:
                r_list, rms_list = [], []
                for m in range(m_use):
                    if eta == 0.0:
                        sig0 = np.full((N_p, N_p), mu)
                    else:
                        g = generate_correlated_random_field(N_p, L_p, xi=xi_um * 1e-6, seed=3000 + m + int(10 * eta) + int(xi_um), kind="gaussian")
                        sig0 = mu * (1.0 + eta * g)
                    rd = simulate_paschen_discharge_3d(sig0, L_p, t_slab, er, alpha_res=1.0, n_s=120, s_max=5e-3)
                    r_list.append(rd["mean_ret"] / rd["mean_init"])
                    rms_list.append(rd["rms_ret"] / rd["rms_init"])
                an_inf = float(gaussian_clipped_charge_rom_ratio(eta, zeta, 1.0))
                phase.append({
                    "zeta": zeta, "xi_um": xi_um, "xi_over_sstar": xi_um * 1e-6 / s0_star, "eta": eta,
                    "M_ens": m_use,
                    "R_C_mean": float(np.mean(r_list)),
                    "R_C_se": float(np.std(r_list, ddof=1) / math.sqrt(m_use)) if m_use > 1 else 0.0,
                    "R_rms_mean": float(np.mean(rms_list)),
                    "R_C_analytic_local_inf": an_inf,
                })
            print(f"  phase zeta={zeta} xi={xi_um}um done", flush=True)
    out["phase_diagram"] = phase

    # 4c. Convergence check for 3D Paschen solver in N (64, 128, 256) and n_s (80, 160, 320)
    # Fixed smooth random field with xi = 45 um, zeta = 1.5, eta = 3.0
    pconv_N = []
    for N_t in [64, 128, 256]:
        # Evaluate the SAME physical Fourier modes at N_t = 64, 128, 256
        modes = generate_master_modes(24, seed=555)
        qx, qy, qt = wavevectors(N_t, L_p)
        xi_m = 45e-6
        filt = np.exp(-0.125 * (qt * xi_m) ** 2)
        zh = np.zeros_like(qt, dtype=np.complex128)
        fy = np.rint(np.fft.fftfreq(N_t, d=1.0 / N_t)).astype(int)
        fx = np.rint(np.fft.rfftfreq(N_t, d=1.0 / N_t)).astype(int)
        for iy_i, ky in enumerate(fy):
            for ix_i, kx in enumerate(fx):
                key = (int(ky), int(kx))
                if key in modes:
                    cr, ci = modes[key]
                    zh[iy_i, ix_i] = filt[iy_i, ix_i] * (cr + 1j * ci)
        fld = np.fft.irfft2(zh, s=(N_t, N_t)) * (N_t * N_t)
        fld = (fld - np.mean(fld)) / np.std(fld)
        sig0 = (sp0 / 1.5) * (1.0 + 3.0 * fld)
        rd = simulate_paschen_discharge_3d(sig0, L_p, t_slab, er, alpha_res=1.0, n_s=160, s_max=5e-3)
        pconv_N.append({"N": N_t, "n_s": 160, "R_C": rd["mean_ret"] / rd["mean_init"], "R_rms": rd["rms_ret"] / rd["rms_init"], "steps": rd["n_discharge_steps"]})

    pconv_ns = []
    # Re-use N=128 fixed field
    modes = generate_master_modes(24, seed=555)
    _, _, qt = wavevectors(128, L_p)
    filt = np.exp(-0.125 * (qt * 45e-6) ** 2)
    zh = np.zeros_like(qt, dtype=np.complex128)
    fy = np.rint(np.fft.fftfreq(128, d=1.0 / 128)).astype(int)
    fx = np.rint(np.fft.rfftfreq(128, d=1.0 / 128)).astype(int)
    for iy_i, ky in enumerate(fy):
        for ix_i, kx in enumerate(fx):
            if (int(ky), int(kx)) in modes:
                cr, ci = modes[(int(ky), int(kx))]
                zh[iy_i, ix_i] = filt[iy_i, ix_i] * (cr + 1j * ci)
    fld = np.fft.irfft2(zh, s=(128, 128)) * (128 * 128)
    fld = (fld - np.mean(fld)) / np.std(fld)
    sig0_128 = (sp0 / 1.5) * (1.0 + 3.0 * fld)
    for ns in [80, 160, 320, 640]:
        rd = simulate_paschen_discharge_3d(sig0_128, L_p, t_slab, er, alpha_res=1.0, n_s=ns, s_max=5e-3)
        pconv_ns.append({"N": 128, "n_s": ns, "R_C": rd["mean_ret"] / rd["mean_init"], "R_rms": rd["rms_ret"] / rd["rms_init"], "steps": rd["n_discharge_steps"]})
    out["convergence_N"] = pconv_N
    out["convergence_ns"] = pconv_ns

    # 4d. Binary high-contrast weakest-threshold clamping & Sobolev polarity inversion
    bin_clamp = []
    for alpha_res in [1.0, 0.5, 0.0, -0.3]:
        for kind in ["same_sign", "opposite_sign"]:
            for f in [0.2, 0.35, 0.5, 0.65, 0.8]:
                for gam in [0.5, 1.0, 2.0, 5.0, 10.0]:
                    s1 = gam * sp0
                    s2 = 0.2 * sp0 if kind == "same_sign" else -gam * sp0
                    c_rom = f * s1 + (1.0 - f) * s2
                    r1 = s1 if abs(s1) <= sp0 else alpha_res * math.copysign(sp0, s1)
                    r2 = s2 if abs(s2) <= sp0 else alpha_res * math.copysign(sp0, s2)
                    ret_ex = f * r1 + (1.0 - f) * r2
                    bin_clamp.append({
                        "alpha_res": alpha_res, "kind": kind, "f": f, "gamma": gam,
                        "C_RoM_over_sp0": c_rom / sp0, "ret_over_sp0": ret_ex / sp0,
                        "R_C": ret_ex / c_rom if abs(c_rom) > 1e-12 else None,
                    })
    out["binary_clamping"] = bin_clamp

    # 4e. Coupled rough glass-glass contact + rough-gap Paschen separation (Peng et al. 2026 slopes!)
    # Run BOTH weak driver (20 mV -> sigma_c ~ 1.04*sp0) AND strong driver (200 mV -> sigma_c ~ 10.4*sp0)
    # to cleanly separate contact-area reduction from gap-discharge suppression!
    L_g = 200e-6
    E_star_g = 64e9 / (2.0 * (1.0 - 0.2 * 0.2))  # 33.33 GPa
    p0_g = 100e6
    d0 = 1e-9
    rough_rows = []
    rough_rows_hi = []
    for hp in [0.005, 0.01, 0.02, 0.05, 0.09]:
        for vc_mean, target in [(2.0e-2, rough_rows), (2.0e-1, rough_rows_hi)]:
            q_init_l, q_ret_l, sig_c_ret_l, af_l, grms_l = [], [], [], [], []
            for m in range(5):
                z, _ = generate_self_affine_surface(256, L_g, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=32, target_hrms_slope=hp, seed=4000 + m)
                rc = solve_contact_fft_bem(z, L_g, E_star_g, p0_g, tol_gap=1e-7, tol_force=1e-7, max_iter=1000)
                vc_fld = vc_mean * (1.0 + 1.5 * generate_correlated_random_field(256, L_g, xi=25e-6, seed=4500 + m, kind="gaussian"))
                sig_contact = (EPS0 / d0) * vc_fld
                sig0 = np.where(rc["mask"], sig_contact, 0.0)
                rd = simulate_paschen_discharge_3d(sig0, L_g, t_slab, er, alpha_res=1.0, n_s=120, s_max=5e-3, g_rough=rc["g"])
                q_init_l.append(float(np.mean(sig0)))
                q_ret_l.append(rd["mean_ret"])
                sig_c_ret_l.append(rd["mean_ret"] / rc["area_frac"])
                af_l.append(rc["area_frac"])
                grms_l.append(float(np.std(rc["g"])) * 1e6)
            target.append({
                "h_prime_rms": hp,
                "vc_mean_V": vc_mean,
                "area_frac_mean": float(np.mean(af_l)),
                "g_rms_um": float(np.mean(grms_l)),
                "Q_init_over_A0_uCm2": float(np.mean(q_init_l)) * 1e6,
                "Q_ret_over_A0_uCm2": float(np.mean(q_ret_l)) * 1e6,
                "sigma_ret_per_Ar_uCm2": float(np.mean(sig_c_ret_l)) * 1e6,
                "retention_frac": float(np.mean(q_ret_l) / np.mean(q_init_l)),
            })
        print(f"  rough glass hp={hp:.3f}: lo_ret={rough_rows[-1]['retention_frac']:.4f} hi_ret={rough_rows_hi[-1]['retention_frac']:.4f}", flush=True)
    out["rough_glass_separation"] = rough_rows
    out["rough_glass_separation_high_driver"] = rough_rows_hi

    save_json("exp4_paschen_phase_diagram_theorem4.json", out)
    return out


def exp5_flexoelectric_theorem5() -> dict:
    print("=== EXP 5: FLEXOELECTRIC ROUGH CONTACT (PERSSON 2020 + OLSON & MARKS TABLE 4) ===", flush=True)
    out = {}
    L = 100e-6
    d0 = 1e-9
    t_slab = 100e-6
    er = 3.0
    sp0, _ = sigma_paschen_threshold_mode(0.0, t_slab, er)

    # Use Polyethylene-like polymer parameters from Olson & Marks (2025) Table 4:
    #   Y = 0.25 GPa, f = 273 V (assume nu = 0.42 -> kappa = 2*(4*0.42-1)*(1.42) = 1.9312)
    # Use Epoxy-like counter-surface (dissimilar) or biased delta_f = 50 V on Epoxy (Y=3.1 GPa, nu=0.35):
    nu_ep = 0.35
    Y_ep = 3.1e9
    E_star_ep = Y_ep / (2.0 * (1.0 - nu_ep * nu_ep))  # identical elastic solids, dissimilar f
    kappa_ep = 2.0 * (4.0 * nu_ep - 1.0) * (1.0 + nu_ep)
    df_mean = 20.0  # V (modest net flexovoltage contrast, e.g. Epoxy-like polymer pair)
    alpha0 = kappa_ep * df_mean / Y_ep  # V / Pa
    # Note: for p = 1 MPa, V_flex = alpha0 * p ~ 1.08 * 20 / 3.1e9 * 1e6 = 7.0 mV -> sigma = 62 uC/m^2!
    c0 = EPS0 / d0

    # 5a. Uniform alpha0: pre-discharge load conservation vs post-discharge roughness suppression
    p0_fix = 2.0e6  # 2 MPa nominal
    unif_rows = []
    for hp in [0.005, 0.01, 0.02, 0.04, 0.08]:
        q_pre_l, q_post_l, af_l, p_bar_l = [], [], [], []
        for m in range(6):
            z, _ = generate_self_affine_surface(256, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=32, target_hrms_slope=hp, seed=5000 + m)
            rc = solve_contact_fft_bem(z, L, E_star_ep, p0_fix, tol_gap=1e-7, tol_force=1e-7, max_iter=1000)
            sig_flex = c0 * alpha0 * rc["p"]  # zero outside contact since p == 0 there!
            q_pre = float(np.mean(sig_flex))
            rd = simulate_paschen_discharge_3d(sig_flex, L, t_slab, er, alpha_res=1.0, n_s=120, s_max=5e-3)
            q_pre_l.append(q_pre)
            q_post_l.append(rd["mean_ret"])
            af_l.append(rc["area_frac"])
            p_bar_l.append(rc["p_mean_contact"])
        q_exact = c0 * alpha0 * p0_fix
        unif_rows.append({
            "h_prime_rms": hp,
            "area_frac": float(np.mean(af_l)),
            "p_mean_contact_MPa": float(np.mean(p_bar_l)) / 1e6,
            "Q_pre_over_Q_exact": float(np.mean(q_pre_l)) / q_exact,
            "Q_pre_over_A0_uCm2": float(np.mean(q_pre_l)) * 1e6,
            "Q_post_over_A0_uCm2": float(np.mean(q_post_l)) * 1e6,
            "retention_frac": float(np.mean(q_post_l) / np.mean(q_pre_l)),
        })
    out["uniform_alpha_load_conservation"] = {
        "Y_Pa": Y_ep, "nu": nu_ep, "kappa": kappa_ep, "df_V": df_mean,
        "p0_MPa": p0_fix / 1e6, "Q_exact_over_A0_uCm2": c0 * alpha0 * p0_fix * 1e6,
        "sigma_P_uCm2": sp0 * 1e6, "rows": unif_rows,
    }

    # 5b. Spatially heterogeneous alpha_f(x) correlated with height z(x) -> exact covariance identity
    # Check both N=256 and N=512
    cov_rows = []
    for corr_sign in [-1.0, 0.0, 1.0]:
        z, _ = generate_self_affine_surface(512, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=32, target_hrms_slope=0.04, seed=5100)
        rc = solve_contact_fft_bem(z, L, E_star_ep, p0_fix, tol_gap=1e-8, tol_force=1e-8, max_iter=1500)
        z_std = (z - np.mean(z)) / np.std(z)
        indep = generate_correlated_random_field(512, L, xi=12e-6, seed=5200, kind="gaussian")
        alpha_fld = alpha0 * (1.0 + 1.0 * (z_std if corr_sign == 1.0 else (-z_std if corr_sign == -1.0 else indep)))
        m = rc["mask"]
        p_c = rc["p"][m]
        a_c = alpha_fld[m]
        c_rom = float(np.mean(c0 * a_c * p_c))
        p_rom = float(c0 * np.mean(a_c) * np.mean(p_c))
        cov_id = float(c0 * np.mean((a_c - np.mean(a_c)) * (p_c - np.mean(p_c))))
        cov_rows.append({
            "corr_with_height": corr_sign, "N": 512,
            "C_RoM_uCm2": c_rom * 1e6, "P_RoM_uCm2": p_rom * 1e6,
            "C_minus_P_uCm2": (c_rom - p_rom) * 1e6,
            "cov_identity_uCm2": cov_id * 1e6,
            "identity_err": abs((c_rom - p_rom) - cov_id) / max(abs(c_rom), 1e-30),
            "C_over_P": c_rom / p_rom,
            "rho_alpha_p": float(np.corrcoef(a_c, p_c)[0, 1]),
        })
    out["heterogeneous_alpha_covariance"] = cov_rows

    # 5c. Zero-parameter curvature-difference sign mosaic from two independent fractal surfaces z1, z2
    curv_rows = []
    for pd in [0.005, 0.01, 0.02, 0.04, 0.08]:
        nc_l, ratio_l, qabs_l = [], [], []
        for m in range(10):
            z1, _ = generate_self_affine_surface(256, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=24, target_hrms_slope=0.04 / math.sqrt(2.0), seed=6000 + 2 * m)
            z2, _ = generate_self_affine_surface(256, L, H=0.8, q_low_idx=1, q_roll_idx=4, q_high_idx=24, target_hrms_slope=0.04 / math.sqrt(2.0), seed=6001 + 2 * m)
            _, _, q = wavevectors(256, L)
            lap1 = np.fft.irfft2(-(q * q) * np.fft.rfft2(z1), s=(256, 256))
            lap2 = np.fft.irfft2(-(q * q) * np.fft.rfft2(z2), s=(256, 256))
            z_sum = z1 + z2
            rc = solve_contact_fft_bem(z_sum, L, E_star_ep, pd * E_star_ep * 0.04, tol_gap=1e-7, tol_force=1e-7, max_iter=1000)
            # Label discrete contact patches and assign patch curvature sign s_k = sgn(<lap(z1)-lap(z2)>_patch)
            labeled, n_patches = label(rc["mask"])
            q_patches = []
            for k in range(1, n_patches + 1):
                pm = labeled == k
                sgn_k = 1.0 if float(np.mean(lap1[pm] - lap2[pm])) >= 0.0 else -1.0
                q_patches.append(sgn_k * float(np.sum(rc["p"][pm])))
            qp_arr = np.asarray(q_patches)
            nc_l.append(n_patches)
            tot_abs = float(np.sum(np.abs(qp_arr)))
            ratio_l.append(abs(float(np.sum(qp_arr))) / tot_abs if tot_abs > 0 else 0.0)
            qabs_l.append(tot_abs)
        curv_rows.append({
            "p0_dimless": pd,
            "n_patches_mean": float(np.mean(nc_l)),
            "abs_Qnet_over_Qabs_mean": float(np.mean(ratio_l)),
            "abs_Qnet_over_Qabs_se": float(np.std(ratio_l, ddof=1) / math.sqrt(len(ratio_l))),
            "inv_sqrt_Nc_mean": float(np.mean(1.0 / np.sqrt(np.maximum(nc_l, 1)))),
        })
    out["curvature_sign_mosaic"] = curv_rows

    # 5d. Also note SrTiO3 sign sensitivity at nu = 1/4 from Persson (2020) Eq. 20
    out["persson_kappa_check"] = {
        "nu_0.20": 2.0 * (4 * 0.20 - 1.0) * 1.20,
        "nu_0.24_SrTiO3_like": 2.0 * (4 * 0.24 - 1.0) * 1.24,
        "nu_0.25_zero": 2.0 * (4 * 0.25 - 1.0) * 1.25,
        "nu_0.35_epoxy": 2.0 * (4 * 0.35 - 1.0) * 1.35,
        "nu_0.42_polyethylene": 2.0 * (4 * 0.42 - 1.0) * 1.42,
        "nu_0.50_rubber": 2.0 * (4 * 0.50 - 1.0) * 1.50,
    }

    save_json("exp5_flexoelectric_theorem5.json", out)
    return out


def exp6_dielectric_emt_theorem6() -> dict:
    print("=== EXP 6: 2D DIELECTRIC COMPOSITE EMT vs EXACT FV LAPLACE ===", flush=True)
    rows = []
    N_d = 64
    M_ens = 6
    for f in [0.1, 0.25, 0.5, 0.75, 0.9]:
        for r in [1.0, 3.0, 10.0, 30.0, 100.0]:
            ee_l = []
            for m in range(M_ens):
                fld = generate_correlated_random_field(N_d, 1.0, xi=0.06, seed=7000 + 100 * m + int(10 * f), kind="binary", binary_f=f)
                eps_m = np.where(fld > 0, r, 1.0)
                ee_l.append(solve_dielectric_composite_2d(eps_m))
            e_voigt = f * r + (1.0 - f) * 1.0
            e_reuss = 1.0 / (f / r + (1.0 - f) / 1.0)
            e_brug = bruggeman_2d(r, 1.0, f)
            hs_lo, hs_hi = hashin_shtrikman_2d(r, 1.0, f)
            rows.append({
                "f": f, "eps1_over_eps2": r,
                "eps_fv_mean": float(np.mean(ee_l)),
                "eps_fv_se": float(np.std(ee_l, ddof=1) / math.sqrt(M_ens)),
                "voigt_rom": e_voigt, "reuss": e_reuss,
                "bruggeman_2d": e_brug, "hs_lo": hs_lo, "hs_hi": hs_hi,
                "fv_in_HS": bool(hs_lo * 0.999 <= np.mean(ee_l) <= hs_hi * 1.001),
            })

    # Convergence check N = 32, 64, 128 on one fixed geometry (f=0.5, r=100)
    conv = []
    for N_c in [32, 64, 128]:
        fld = generate_correlated_random_field(N_c, 1.0, xi=0.08, seed=7777, kind="binary", binary_f=0.5)
        eps_m = np.where(fld > 0, 100.0, 1.0)
        conv.append({"N": N_c, "eps_eff": solve_dielectric_composite_2d(eps_m), "bruggeman_exact": 10.0})

    out = {"grid_N": N_d, "M_ens": M_ens, "rows": rows, "convergence_f05_r100": conv}
    save_json("exp6_dielectric_emt_theorem6.json", out)
    return out


def main() -> None:
    t_all = time.time()
    exp0_validations()
    exp1_contact_and_convergence()
    exp2_equipotential_theorem2()
    exp3_band_bending_theorem3()
    exp4_paschen_phase_diagram_theorem4()
    exp5_flexoelectric_theorem5()
    exp6_dielectric_emt_theorem6()
    print(f"ALL EXPERIMENTS COMPLETE in {time.time() - t_all:.1f} s", flush=True)


if __name__ == "__main__":
    main()
