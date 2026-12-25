#!/usr/bin/env python3
"""
Full converged computational suite for PC-008662:
  "When weld flaws make fatigue crack initiation negligible"

Produces:
  - results_summary.json  (all key numbers, theorems, convergence tables, benchmark comparisons)
  - fem_mk_curves.csv     (direct cracked-body P2 FEM Y_eff(a) and Mk(a) curves)
  - design_map_astar.csv  (full parameter map of f(a_i/a_t) and a_i*(eps)/a_t)
  - fig1_fem_and_williams.png
  - fig2_astar_vs_geometry_and_model.png
  - fig3_va_vs_ca_crossover.png
  - fig4_experimental_benchmarks.png

Run single-core:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008662/compute_maps_and_benchmarks.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import csv
import json
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import fem_weld_toe as fwt
import analytics_and_laws as al

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# 1. Build converged direct cracked-body P2 FEM library for Y_eff(a)
# ---------------------------------------------------------------------------

def compute_weld_Y_curve(name: str, T: float, ta: float, hw: float, Ha: float,
                         L: float, theta_deg: float, rho: float,
                         a_grid: np.ndarray, n_ref: int = 2, double_sided: bool = True):
    """Compute Y_eff(a) = K_I(a)/(sigma_nom*sqrt(pi*a)) directly via P2 FEM + domain J-integral."""
    E, nu = 206000.0, 0.30
    D = fwt.plane_strain_D(E, nu)
    ys_j = []
    ys_dent_flat = []
    for a in a_grid:
        cc, tt, fxc, fyc, trc, tipc, rbc, _ = fwt.build_weld_toe_cracked_mesh(
            T=T, L=L, ta=ta, hw=hw, Ha=Ha, theta_deg=theta_deg, rho=rho, a=float(a),
            n_ref=n_ref, double_sided=double_sided)
        uc = fwt.assemble_and_solve(cc, tt, D, fxc, fyc, trc)
        Kj = fwt.domain_j_integral(cc, tt, uc, D, E, nu, tipc, 0.35 * rbc, 0.65 * rbc)
        Ye = Kj / math.sqrt(math.pi * float(a))
        ys_j.append(Ye)
        xi = float(a) / (0.5 * T) if double_sided else float(a) / T
        ys_dent_flat.append(fwt.tada_dent_Y(xi) if double_sided else fwt.tada_sent_Y(xi))
    ys_j = np.array(ys_j, dtype=np.float64)
    ys_dent_flat = np.array(ys_dent_flat, dtype=np.float64)
    mk = ys_j / ys_dent_flat
    # Smooth uncracked K_t (use rho > 0)
    Kt = None
    if rho > 0.0:
        cu, tu, fxu, fyu, tru, tnodes, _, yp = fwt.build_weld_toe_uncracked_mesh(
            T=T, L=L, ta=ta, hw=hw, Ha=Ha, theta_deg=theta_deg, rho=rho, n_ref=3, double_sided=double_sided)
        uu = fwt.assemble_and_solve(cu, tu, D, fxu, fyu, tru)
        Kt = float(fwt.compute_node_stress_xx(cu, tu, uu, D, tnodes[:1])[0])
    return {
        "name": name, "T": T, "ta": ta, "hw": hw, "theta_deg": theta_deg, "rho": rho,
        "double_sided": double_sided, "Kt": Kt,
        "a": a_grid.tolist(), "Y_eff": ys_j.tolist(), "M_k": mk.tolist(),
    }


def make_Y_interp(geom_rec: dict, plate_T: float = None):
    """Natural cubic spline in log(a) -> log(Y_eff) with exact flat/notch asymptotes outside grid."""
    a_arr = np.array(geom_rec["a"], dtype=np.float64)
    y_arr = np.array(geom_rec["Y_eff"], dtype=np.float64)
    la = np.log(a_arr)
    ly = np.log(y_arr)
    cs = CubicSpline(la, ly, bc_type="natural")
    y0_lim = 1.1215 * geom_rec["Kt"] if geom_rec.get("Kt") is not None else None
    lam = al.williams_lambda(geom_rec["theta_deg"])

    def Y_fn(a):
        is_scalar = np.ndim(a) == 0
        arr = np.atleast_1d(np.asarray(a, dtype=np.float64))
        out = np.empty_like(arr)
        lo = arr <= a_arr[0]
        hi = arr >= a_arr[-1]
        mid = ~(lo | hi)
        if np.any(mid):
            out[mid] = np.exp(cs(np.log(arr[mid])))
        if np.any(lo):
            if y0_lim is not None:
                out[lo] = y_arr[0] + (y0_lim - y_arr[0]) * (1.0 - arr[lo] / a_arr[0])
            else:
                out[lo] = y_arr[0] * np.power(arr[lo] / a_arr[0], lam - 1.0)
        if np.any(hi):
            T_ = plate_T if plate_T is not None else geom_rec["T"]
            if geom_rec["double_sided"]:
                den_ = fwt.tada_dent_Y(a_arr[-1] / (0.5 * T_))
                out[hi] = y_arr[-1] * np.array([fwt.tada_dent_Y(min(float(x) / (0.5 * T_), 0.94)) / den_ for x in arr[hi]])
            else:
                den_ = fwt.tada_sent_Y(a_arr[-1] / T_)
                out[hi] = y_arr[-1] * np.array([fwt.tada_sent_Y(min(float(x) / T_, 0.94)) / den_ for x in arr[hi]])
        return float(out[0]) if is_scalar else out

    return Y_fn


def make_Y_single_bending_bracket(geom_rec: dict):
    """Upper-bound single-sided crack (bending allowed) bracketing Leonetti 2024:
    scales weld Y_DENT(a) by tada_sent(a/T) / tada_dent(a/T)."""
    base = make_Y_interp(geom_rec)
    T = geom_rec["T"]

    def Y_bend(a: float) -> float:
        xi_s = min(a / T, 0.85)
        xi_d = min(a / (0.5 * T), 0.85)
        return base(a) * (fwt.tada_sent_Y(xi_s) / fwt.tada_dent_Y(xi_d))

    return Y_bend


# ---------------------------------------------------------------------------
# 2. Monte Carlo cycle-by-cycle verification & Wheeler overload sensitivity
# ---------------------------------------------------------------------------

def mc_cycle_by_cycle(a_i: float, a_t: float, a_f: float, Y_fn, C_mm: float, m: float,
                      spectrum: al.StressSpectrum, model: str, dK_th_lc: float, dK_eff_th: float,
                      a0_eh: float, rng: np.random.Generator, batch: int = 20000,
                      max_cycles: int = 50_000_000, wheeler_gamma: float = 0.0,
                      sigma_y: float = 690.0):
    """Direct cycle-by-cycle crack growth simulation with optional Wheeler overload retardation."""
    a = a_i
    n = 0
    n_t = None
    sqrt_pi_1000 = math.sqrt(math.pi / 1000.0)
    a_ol = 0.0
    rp_ol = 0.0
    # Vectorized chunking when wheeler_gamma == 0 for fast exact check; loop when wheeler > 0
    while a < a_f and n < max_cycles:
        cyc = spectrum.sample_cycles(batch, m, rng)
        if wheeler_gamma <= 0.0:
            # Sub-block leapfrog: constant G(a), dK_th(a) over tiny da << 0.005*a
            idx = 0
            while idx < batch and a < a_f:
                Ye = Y_fn(a)
                lfac, dK_th = al.dk_th_model(model, a, a_i, dK_th_lc, dK_eff_th, a0_eh)
                G_a = Ye * sqrt_pi_1000 * math.sqrt(a) * lfac
                # Adaptive step count where da <= 0.01*a
                dK_max_est = G_a * spectrum.max_stress_exceedance(m, 1e-4)
                rate_est = C_mm * max(dK_max_est ** m - dK_th ** m, 1e-18)
                k_step = max(1, min(batch - idx, 500, int(0.01 * a / max(rate_est, 1e-25))))
                dK = G_a * cyc[idx:idx + k_step]
                if spectrum.law == "klesnil":
                    da_arr = C_mm * np.maximum(dK ** m - dK_th ** m, 0.0)
                elif spectrum.law == "step":
                    da_arr = np.where(dK > dK_th, C_mm * dK ** m, 0.0)
                else:
                    da_arr = C_mm * np.maximum(dK - dK_th, 0.0) ** m
                da_tot = float(np.sum(da_arr))
                if n_t is None and a + da_tot >= a_t:
                    # Find exact crossing cycle inside chunk
                    csum = np.cumsum(da_arr)
                    hit = int(np.searchsorted(csum, a_t - a))
                    n_t = n + hit + 1
                a += da_tot
                n += k_step
                idx += k_step
        else:
            # Wheeler plane-strain retardation: rp = (1/(3*pi))*(Kmax/sy)^2, R = 1/0.9 for R_load=0.1
            for ds in cyc:
                Ye = Y_fn(a)
                lfac, dK_th = al.dk_th_model(model, a, a_i, dK_th_lc, dK_eff_th, a0_eh)
                G_a = Ye * sqrt_pi_1000 * math.sqrt(a) * lfac
                dK = G_a * ds
                if dK <= dK_th:
                    n += 1
                    continue
                Kmax = dK / 0.9  # R = 0.1
                rp = (1.0 / (3.0 * math.pi)) * ((Kmax / sigma_y) ** 2) * 1000.0  # mm
                if a + rp >= a_ol + rp_ol:
                    phi_p = 1.0
                    a_ol = a
                    rp_ol = rp
                else:
                    phi_p = (rp / max(a_ol + rp_ol - a, 1e-12)) ** wheeler_gamma
                da = phi_p * C_mm * max(dK ** m - dK_th ** m, 0.0)
                a += da
                n += 1
                if n_t is None and a >= a_t:
                    n_t = n
                if a >= a_f:
                    break
    if n_t is None:
        return 1.0, float(n)
    return n_t / float(n), float(n)


# ---------------------------------------------------------------------------
# 3. Main computation
# ---------------------------------------------------------------------------

def load_fem_csv(path: str):
    geoms = {}
    with open(path, "r") as cf:
        for row in csv.DictReader(cf):
            gn = row["geom"]
            if gn not in geoms:
                geoms[gn] = {
                    "name": gn, "T": float(row["T_mm"]), "ta": float(row["ta_mm"]),
                    "hw": float(row["hw_mm"]), "theta_deg": float(row["theta_deg"]),
                    "rho": float(row["rho_mm"]), "double_sided": True,
                    "Kt": float(row["Kt"]) if row["Kt"] else None,
                    "a": [], "Y_eff": [], "M_k": [],
                }
            geoms[gn]["a"].append(float(row["a_mm"]))
            geoms[gn]["Y_eff"].append(float(row["Y_eff"]))
            geoms[gn]["M_k"].append(float(row["M_k"]))
    return geoms


def main():
    import sys
    recompute_fem = "--recompute-fem" in sys.argv
    t0 = time.time()
    summary = {"meta": {"problem": "PC-008662", "date": "2026-12-25", "solver": "P2 plane-strain FEM + domain J"}}

    # ---- Step A: Convergence study (n_ref = 1, 2, 3) & domain sensitivity ----
    cache_val = os.path.join(OUT_DIR, "fem_validation_cache.json")
    if (not recompute_fem) and os.path.exists(cache_val):
        print("[1/6] Loading cached FEM validation/convergence checks...")
        with open(cache_val) as vf:
            cached = json.load(vf)
        summary.update(cached)
        sent_val = cached["sent_validation"]
        williams_val = cached["williams_validation"]
    else:
        print("[1/6] Running P2 FEM convergence & domain checks...")
        E, nu = 206000.0, 0.30
        D = fwt.plane_strain_D(E, nu)
        conv_table = []
        # Check one size beyond n_ref=2 (which we use for production curves!) -> n_ref=3!
        for rho in [0.05, 0.5]:
            for a in [0.022, 0.1, 0.5]:
                row = {"rho_mm": rho, "a_mm": a}
                for nr in [1, 2, 3]:
                    cc, tt, fxc, fyc, trc, tipc, rbc, fp = fwt.build_weld_toe_cracked_mesh(
                        T=10.0, L=40.0, ta=20.0, hw=10.0, Ha=15.0, theta_deg=45.0, rho=rho, a=a, n_ref=nr, double_sided=True)
                    uc = fwt.assemble_and_solve(cc, tt, D, fxc, fyc, trc)
                    Kj1 = fwt.domain_j_integral(cc, tt, uc, D, E, nu, tipc, 0.15 * rbc, 0.40 * rbc)
                    Kj2 = fwt.domain_j_integral(cc, tt, uc, D, E, nu, tipc, 0.35 * rbc, 0.65 * rbc)
                    Kcod = fwt.cod_ki_pair_estimate(cc, uc, E, nu, tipc, fp)
                    den = math.sqrt(math.pi * a)
                    row[f"nref{nr}"] = {"nodes": int(len(cc)), "tris": int(len(tt)),
                                        "Y_J1": round(Kj1 / den, 6), "Y_J2": round(Kj2 / den, 6),
                                        "Y_COD": round(Kcod / den, 6)}
                conv_table.append(row)
        sent_val = []
        for a in [0.5, 1.0, 2.0, 3.0, 5.0]:
            cc, tt, fx, fy, tr, tip, rb, fl = fwt.build_cracked_plate_mesh(10.0, 40.0, a, n_ref=2, bc_bottom="free")
            u = fwt.assemble_and_solve(cc, tt, D, fx, fy, tr)
            den = math.sqrt(math.pi * a)
            Yj = fwt.domain_j_integral(cc, tt, u, D, E, nu, tip, 0.35 * rb, 0.65 * rb, sym_factor=2.0) / den
            Yc = fwt.cod_ki_estimate(cc, u, E, nu, tip, fl) / den
            Yt = fwt.tada_sent_Y(a / 10.0)
            sent_val.append({"a_over_T": a / 10.0, "Y_J": round(Yj, 6), "Y_COD": round(Yc, 6),
                             "Y_Tada": round(Yt, 6), "err_pct": round(100 * (Yj / Yt - 1), 4)})
        dent_val = []
        for a in [0.5, 1.0, 2.0, 3.0, 5.0]:
            cc, tt, fx, fy, tr, tip, rb, fl = fwt.build_cracked_plate_mesh(10.0, 40.0, a, n_ref=2, bc_bottom="symmetry")
            u = fwt.assemble_and_solve(cc, tt, D, fx, fy, tr)
            den = math.sqrt(math.pi * a)
            Yj = fwt.domain_j_integral(cc, tt, u, D, E, nu, tip, 0.35 * rb, 0.65 * rb, sym_factor=2.0) / den
            Yt = fwt.tada_dent_Y(a / 10.0)
            dent_val.append({"two_a_over_W": a / 10.0, "Y_J": round(Yj, 6), "Y_Tada": round(Yt, 6),
                             "err_pct": round(100 * (Yj / Yt - 1), 4)})
        williams_val = []
        for th in [20.0, 30.0, 45.0, 60.0]:
            as_w = np.array([0.002, 0.005, 0.01, 0.02, 0.05, 0.1])
            ks = []
            for a in as_w:
                cc, tt, fxc, fyc, trc, tipc, rbc, _ = fwt.build_weld_toe_cracked_mesh(
                    T=20.0, L=80.0, ta=20.0, hw=10.0, Ha=20.0, theta_deg=th, rho=0.0, a=float(a), n_ref=1, double_sided=True)
                uc = fwt.assemble_and_solve(cc, tt, D, fxc, fyc, trc)
                ks.append(fwt.domain_j_integral(cc, tt, uc, D, E, nu, tipc, 0.35 * rbc, 0.65 * rbc))
            sl = float(np.polyfit(np.log(as_w), np.log(ks), 1)[0])
            ex = al.williams_lambda(th) - 0.5
            williams_val.append({"theta_deg": th, "lam1": round(al.williams_lambda(th), 6),
                                 "p_m3": round(3.0 * ex, 5), "slope_FEM": round(sl, 5),
                                 "slope_exact": round(ex, 5), "err": round(sl - ex, 5)})
        # Uncracked Kt mesh convergence table (T=10, theta=45, rho=0.5)
        kt_conv = []
        for nr in [1, 2, 3, 4]:
            cu, tu, fxu, fyu, tru, tnodes, _, yp = fwt.build_weld_toe_uncracked_mesh(
                T=10.0, L=40.0, ta=20.0, hw=10.0, Ha=15.0, theta_deg=45.0, rho=0.5, n_ref=nr, double_sided=True)
            uu = fwt.assemble_and_solve(cu, tu, D, fxu, fyu, tru)
            sxx = fwt.compute_node_stress_xx(cu, tu, uu, D, tnodes)
            depth = yp - cu[tnodes, 1]
            kt_conv.append({"n_ref": nr, "nodes": int(len(cu)), "tris": int(len(tu)),
                            "Kt": round(float(sxx[0]), 5),
                            "Y_wf_0p1": round(fwt.wf_ki_from_profile(depth, sxx, 0.1, 10.0, "SENT") / math.sqrt(math.pi * 0.1), 5),
                            "Y_wf_0p5": round(fwt.wf_ki_from_profile(depth, sxx, 0.5, 10.0, "SENT") / math.sqrt(math.pi * 0.5), 5)})
        cached = {
            "fem_mesh_convergence": conv_table,
            "uncracked_kt_convergence": kt_conv,
            "sent_validation": sent_val,
            "dent_validation": dent_val,
            "williams_validation": williams_val,
            "critical_flank_angles_deg": {str(m): round(al.critical_flank_angle(m), 4)
                                          for m in [2.5, 2.8, 3.0, 3.2, 3.5, 4.0]},
        }
        with open(cache_val, "w") as vf:
            json.dump(cached, vf, indent=2)
        summary.update(cached)

    # ---- Step B: Build or load converged Y_eff(a) library for weld geometries (n_ref=2!) ----
    a_grid_10 = np.array([0.015, 0.022, 0.04, 0.07, 0.1, 0.15, 0.25, 0.4, 0.6, 1.0, 1.6, 2.5, 3.8])
    a_grid_25 = np.array([0.015, 0.022, 0.04, 0.07, 0.1, 0.2, 0.35, 0.6, 1.0, 1.8, 3.0, 5.0, 8.0, 10.0])
    mk_csv = os.path.join(OUT_DIR, "fem_mk_curves.csv")
    if (not recompute_fem) and os.path.exists(mk_csv):
        print("[2/6] Loading cached fem_mk_curves.csv...")
        geoms = load_fem_csv(mk_csv)
    else:
        print("[2/6] Building converged direct cracked-body P2 FEM weld-toe library (n_ref=2)...")
        geom_specs = [
            ("T25_th45_r0.05", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 0.05, a_grid_25),
            ("T25_th45_r0.15", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 0.15, a_grid_25),
            ("T25_th45_r0.50", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 0.50, a_grid_25),
            ("T25_th45_r1.00", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 1.00, a_grid_25),
            ("T25_th45_r2.00", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 2.00, a_grid_25),
            ("T25_th20_r0.50", 25.0, 25.0, 10.0, 25.0, 100.0, 20.0, 0.50, a_grid_25),
            ("T25_th30_r0.50", 25.0, 25.0, 10.0, 25.0, 100.0, 30.0, 0.50, a_grid_25),
            ("T25_th60_r0.50", 25.0, 25.0, 10.0, 25.0, 100.0, 60.0, 0.50, a_grid_25),
            ("T25_th45_r0.00", 25.0, 25.0, 10.0, 25.0, 100.0, 45.0, 0.00, a_grid_25),
            ("T10_th45_r0.15", 10.0, 20.0, 10.0, 15.0, 40.0, 45.0, 0.15, a_grid_10),
            ("T10_th45_r0.50", 10.0, 20.0, 10.0, 15.0, 40.0, 45.0, 0.50, a_grid_10),
            ("T10_th45_r1.00", 10.0, 20.0, 10.0, 15.0, 40.0, 45.0, 1.00, a_grid_10),
        ]
        geoms = {}
        with open(mk_csv, "w", newline="") as cf:
            wr = csv.writer(cf)
            wr.writerow(["geom", "T_mm", "ta_mm", "hw_mm", "theta_deg", "rho_mm", "Kt", "a_mm", "Y_eff", "M_k"])
            for spec in geom_specs:
                rec = compute_weld_Y_curve(*spec, n_ref=2, double_sided=True)
                geoms[rec["name"]] = rec
                print(f"  {rec['name']:15s}: Kt={rec['Kt'] if rec['Kt'] else float('nan'):6.3f}, "
                      f"Y(0.022)={rec['Y_eff'][1]:.3f}, Y(0.1)={rec['Y_eff'][4]:.3f}, Y(1.0)={rec['Y_eff'][9]:.3f}")
                for ai, yi, mki in zip(rec["a"], rec["Y_eff"], rec["M_k"]):
                    wr.writerow([rec["name"], rec["T"], rec["ta"], rec["hw"], rec["theta_deg"], rec["rho"],
                                 "" if rec["Kt"] is None else f"{rec['Kt']:.5f}",
                                 f"{ai:.5f}", f"{yi:.6f}", f"{mki:.6f}"])
    summary["weld_Kt"] = {k: (None if v["Kt"] is None else round(v["Kt"], 4)) for k, v in geoms.items()}

    # Also build exact Y_fn dict
    Y_fns = {k: make_Y_interp(v) for k, v in geoms.items()}
    Y_fns["FlatPlate_T25"] = lambda a: fwt.tada_dent_Y(min(a / 12.5, 0.90))
    Y_fns["FlatPlate_T10"] = lambda a: fwt.tada_dent_Y(min(a / 5.0, 0.90))

    # ---- Step C: Steel material parameter sets (from opened OA PDFs!) ----
    # S355 as-welded (R_eff=0.5, Braun 2022 Fig 10a + Tanaka-Akiniwa 2024 dK_eff_th=3.0, a_min=0.022, da2=0.186)
    MAT_SETS = {
        "as_welded_R05": dict(C_mm=1.0e-8, m=3.0, dK_th_lc=3.2, dK_eff_th=3.0, a0_eh=0.033,
                              a_min=0.022, da2=0.186, d_grain=0.004, dK_dR=1.17, k_ch=6.19),
        "yield_res_R07": dict(C_mm=1.2e-8, m=3.0, dK_th_lc=3.0, dK_eff_th=3.0, a0_eh=0.029,
                              a_min=0.022, da2=0.186, d_grain=0.004, dK_dR=1.17, k_ch=6.19),
        "applied_R01":   dict(C_mm=7.5e-9, m=3.0, dK_th_lc=4.6, dK_eff_th=3.0, a0_eh=0.068,
                              a_min=0.022, da2=0.186, d_grain=0.004, dK_dR=1.17, k_ch=6.19),
        "stress_rel_Rm1": dict(C_mm=3.5e-9, m=3.0, dK_th_lc=12.94, dK_eff_th=3.0, a0_eh=0.165,
                               a_min=0.022, da2=0.186, d_grain=0.004, dK_dR=1.17, k_ch=6.19),
    }

    # Stress spectra (CA, Leonetti 2024 Loc B & Loc C Weibull, plus shape sweep beta_w = 1.0, 2.0, 3.0)
    def make_spectrum(sp_name: str, dsig_eq: float, law: str = "klesnil") -> al.StressSpectrum:
        if sp_name == "CA":
            return al.StressSpectrum("CA", dsig_eq=dsig_eq, law=law)
        elif sp_name == "Weibull_LocB":
            return al.StressSpectrum("Weibull", dsig_eq=dsig_eq, beta_w=1.511, loc_ratio=8.390 / 32.20, law=law)
        elif sp_name == "Weibull_LocC":
            return al.StressSpectrum("Weibull", dsig_eq=dsig_eq, beta_w=1.329, loc_ratio=4.030 / 11.52, law=law)
        elif sp_name == "Rayleigh":
            return al.StressSpectrum("Weibull", dsig_eq=dsig_eq, beta_w=2.0, loc_ratio=0.0, law=law)
        elif sp_name == "Exponential":
            return al.StressSpectrum("Weibull", dsig_eq=dsig_eq, beta_w=1.0, loc_ratio=0.0, law=law)
        elif sp_name == "Weibull_b3":
            return al.StressSpectrum("Weibull", dsig_eq=dsig_eq, beta_w=3.0, loc_ratio=0.0, law=law)
        raise ValueError(sp_name)

    # ---- Step D: Compute comprehensive design map design_map_astar.csv ----
    print("[3/6] Computing full critical flaw-depth design map (design_map_astar.csv)...")
    rows = []
    # Sweep 1: Geometry (rho, theta) & a_t & model (CA, dsig=150 MPa, as_welded_R05, T=25, a_f=10 mm)
    base_mat = MAT_SETS["as_welded_R05"]
    models_all = ["paris", "el_haddad_k", "el_haddad_th", "tanaka_akiniwa", "chapetti"]
    geom_list_25 = ["FlatPlate_T25", "T25_th20_r0.50", "T25_th30_r0.50", "T25_th45_r0.00",
                    "T25_th45_r0.05", "T25_th45_r0.15", "T25_th45_r0.50", "T25_th45_r1.00",
                    "T25_th45_r2.00", "T25_th60_r0.50"]
    for gname in geom_list_25:
        for a_t in [0.1, 0.2, 0.5, 1.0]:
            for mod in models_all:
                sp = make_spectrum("CA", 150.0, "klesnil")
                f022, _, _, astars = al.compute_f_and_astar(
                    a_i=0.022, a_t=a_t, a_f=10.0, Y_eff_fn=Y_fns[gname],
                    spectrum=sp, model=mod, eps_list=(0.05, 0.10, 0.20), n_panels=80, T_plate=25.0, **base_mat)
                f050, _, _, _ = al.compute_f_and_astar(
                    a_i=0.5 * a_t, a_t=a_t, a_f=10.0, Y_eff_fn=Y_fns[gname],
                    spectrum=sp, model=mod, eps_list=(), n_panels=80, T_plate=25.0, **base_mat)
                rows.append({
                    "sweep": "geom_model", "geom": gname, "mat": "as_welded_R05",
                    "spectrum": "CA", "law": "klesnil", "dsig_eq": 150.0,
                    "a_t": a_t, "a_f": 10.0, "a_over_c": 0.0, "model": mod,
                    "f_at_0p022": round(f022, 6), "f_at_0p5at": round(f050, 6),
                    "astar_05": round(astars[0.05], 6), "rstar_05": round(astars[0.05] / a_t, 6),
                    "astar_10": round(astars[0.10], 6), "rstar_10": round(astars[0.10] / a_t, 6),
                    "astar_20": round(astars[0.20], 6), "rstar_20": round(astars[0.20] / a_t, 6),
                })

    # Sweep 2: Stress range & VA Weibull vs CA crossover (T25_th45_r0.50, a_t=0.2 & 0.5, all models)
    for sp_name in ["CA", "Exponential", "Weibull_LocC", "Weibull_LocB", "Rayleigh", "Weibull_b3"]:
        for dsig_eq in [30.0, 45.0, 60.0, 80.0, 100.0, 150.0, 250.0]:
            for mod in ["paris", "el_haddad_k", "tanaka_akiniwa", "chapetti"]:
                sp = make_spectrum(sp_name, dsig_eq, "klesnil")
                f022, _, _, astars = al.compute_f_and_astar(
                    a_i=0.022, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                    spectrum=sp, model=mod, eps_list=(0.05, 0.10, 0.20), n_panels=80, T_plate=25.0, **base_mat)
                f050, _, _, _ = al.compute_f_and_astar(
                    a_i=0.1, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                    spectrum=sp, model=mod, eps_list=(), n_panels=80, T_plate=25.0, **base_mat)
                rows.append({
                    "sweep": "spectrum_dsig", "geom": "T25_th45_r0.50", "mat": "as_welded_R05",
                    "spectrum": sp_name, "law": "klesnil", "dsig_eq": dsig_eq,
                    "a_t": 0.2, "a_f": 10.0, "a_over_c": 0.0, "model": mod,
                    "f_at_0p022": round(f022, 6), "f_at_0p5at": round(f050, 6),
                    "astar_05": round(astars[0.05], 6), "rstar_05": round(astars[0.05] / 0.2, 6),
                    "astar_10": round(astars[0.10], 6), "rstar_10": round(astars[0.10] / 0.2, 6),
                    "astar_20": round(astars[0.20], 6), "rstar_20": round(astars[0.20] / 0.2, 6),
                })

    # Sweep 3: Residual stress / R_eff & near-threshold growth-law form sensitivity (klesnil vs step vs eff_pow)
    for mat_name, mat_d in MAT_SETS.items():
        for sp_name in ["CA", "Weibull_LocB"]:
            for dsig_eq in [60.0, 100.0, 150.0, 250.0]:
                for law in ["klesnil", "step", "eff_pow"]:
                    if law != "klesnil" and mat_name not in ("as_welded_R05", "stress_rel_Rm1"):
                        continue
                    sp = make_spectrum(sp_name, dsig_eq, law)
                    f022, _, _, astars = al.compute_f_and_astar(
                        a_i=0.022, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                        spectrum=sp, model="tanaka_akiniwa", eps_list=(0.05, 0.10, 0.20),
                        n_panels=80, T_plate=25.0, **mat_d)
                    f050, _, _, _ = al.compute_f_and_astar(
                        a_i=0.1, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                        spectrum=sp, model="tanaka_akiniwa", eps_list=(),
                        n_panels=80, T_plate=25.0, **mat_d)
                    rows.append({
                        "sweep": "R_eff_and_law", "geom": "T25_th45_r0.50", "mat": mat_name,
                        "spectrum": sp_name, "law": law, "dsig_eq": dsig_eq,
                        "a_t": 0.2, "a_f": 10.0, "a_over_c": 0.0, "model": "tanaka_akiniwa",
                        "f_at_0p022": round(f022, 6), "f_at_0p5at": round(f050, 6),
                        "astar_05": round(astars[0.05], 6), "rstar_05": round(astars[0.05] / 0.2, 6),
                        "astar_10": round(astars[0.10], 6), "rstar_10": round(astars[0.10] / 0.2, 6),
                        "astar_20": round(astars[0.20], 6), "rstar_20": round(astars[0.20] / 0.2, 6),
                    })

    # Sweep 4: 3D semi-elliptical aspect ratio a/c in {0, 0.2, 0.5, 1.0}
    for ac in [0.0, 0.2, 0.5, 1.0]:
        for dsig_eq in [60.0, 100.0, 150.0]:
            for sp_name in ["CA", "Weibull_LocB"]:
                sp = make_spectrum(sp_name, dsig_eq, "klesnil")
                f022, _, _, astars = al.compute_f_and_astar(
                    a_i=0.022, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                    spectrum=sp, model="tanaka_akiniwa", eps_list=(0.05, 0.10, 0.20),
                    n_panels=80, a_over_c=ac, T_plate=25.0, **base_mat)
                f050, _, _, _ = al.compute_f_and_astar(
                    a_i=0.1, a_t=0.2, a_f=10.0, Y_eff_fn=Y_fns["T25_th45_r0.50"],
                    spectrum=sp, model="tanaka_akiniwa", eps_list=(),
                    n_panels=80, a_over_c=ac, T_plate=25.0, **base_mat)
                rows.append({
                    "sweep": "aspect_3D", "geom": "T25_th45_r0.50", "mat": "as_welded_R05",
                    "spectrum": sp_name, "law": "klesnil", "dsig_eq": dsig_eq,
                    "a_t": 0.2, "a_f": 10.0, "a_over_c": ac, "model": "tanaka_akiniwa",
                    "f_at_0p022": round(f022, 6), "f_at_0p5at": round(f050, 6),
                    "astar_05": round(astars[0.05], 6), "rstar_05": round(astars[0.05] / 0.2, 6),
                    "astar_10": round(astars[0.10], 6), "rstar_10": round(astars[0.10] / 0.2, 6),
                    "astar_20": round(astars[0.20], 6), "rstar_20": round(astars[0.20] / 0.2, 6),
                })

    with open(os.path.join(OUT_DIR, "design_map_astar.csv"), "w", newline="") as cf:
        wr = csv.DictWriter(cf, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print(f"  Saved {len(rows)} rows to design_map_astar.csv")

    # ---- Step E: Numerical convergence of ODE quadrature & Theorem 2 & MC check ----
    print("[4/6] Running quadrature, a_f sensitivity, Theorem 2, and Monte Carlo checks...")
    quad_conv = []
    sp_test = make_spectrum("Weibull_LocB", 80.0, "klesnil")
    for npan in [20, 40, 80, 160, 320]:
        f_v, np_, npo_, ast = al.compute_f_and_astar(
            0.05, 0.2, 10.0, Y_fns["T25_th45_r0.50"], spectrum=sp_test, model="tanaka_akiniwa",
            eps_list=(0.05,), n_panels=npan, T_plate=25.0, **base_mat)
        quad_conv.append({"n_panels": npan, "f_0p05": round(f_v, 8), "N_pre": round(np_, 2),
                          "N_post": round(npo_, 2), "astar_05": round(ast[0.05], 8)})
    summary["ode_quadrature_convergence"] = quad_conv

    # a_f/T sensitivity
    af_sens = []
    for af_frac in [0.2, 0.3, 0.4, 0.5]:
        af = af_frac * 25.0
        f_v, _, _, ast = al.compute_f_and_astar(
            0.05, 0.2, af, Y_fns["T25_th45_r0.50"], spectrum=make_spectrum("CA", 150.0),
            model="tanaka_akiniwa", eps_list=(0.05,), n_panels=120, T_plate=25.0, **base_mat)
        af_sens.append({"a_f_mm": af, "a_f_over_T": af_frac, "f_0p05": round(f_v, 6), "astar_05": round(ast[0.05], 6)})
    summary["af_sensitivity"] = af_sens

    # Analytical Theorem 2 vs Numerical Pure-Paris FEM check
    th2_check = []
    for gname, th_deg in [("FlatPlate_T25", 0.0), ("T25_th45_r0.00", 45.0), ("T25_th45_r0.50", 45.0)]:
        sp = make_spectrum("CA", 150.0)
        f_v, _, _, ast = al.compute_f_and_astar(
            0.05, 0.2, 10.0, Y_fns[gname], spectrum=sp, model="paris",
            eps_list=(0.05,), n_panels=120, T_plate=25.0, **base_mat)
        if th_deg == 0.0:
            f_an, rs_an = al.flat_plate_f_and_rstar(0.05 / 0.2, 0.2 / 10.0, 3.0, 0.05)
        else:
            f_an, rs_an = al.two_zone_williams_f_and_rstar(0.05 / 0.2, 0.2, 1.5, 10.0, th_deg, 3.0, 0.05)
        th2_check.append({"geom": gname, "f_FEM": round(f_v, 5), "rstar05_FEM": round(ast[0.05] / 0.2, 5),
                          "f_analytic": round(f_an, 5), "rstar05_analytic": round(rs_an, 5)})
    summary["theorem2_check"] = th2_check

    # Monte Carlo cycle-by-cycle check vs deterministic exceedance integral (Loc B Weibull, 10 seeds!)
    rng = np.random.default_rng(20261225)
    sp_mc = make_spectrum("Weibull_LocB", 100.0, "klesnil")
    f_det, np_det, npo_det, _ = al.compute_f_and_astar(
        0.05, 0.2, 4.0, Y_fns["T25_th45_r0.50"], spectrum=sp_mc, model="tanaka_akiniwa",
        eps_list=(), n_panels=120, T_plate=25.0, **base_mat)
    mc_fs, mc_ns = [], []
    for _ in range(10):
        fi, ni = mc_cycle_by_cycle(0.05, 0.2, 4.0, Y_fns["T25_th45_r0.50"], base_mat["C_mm"], 3.0,
                                   sp_mc, "tanaka_akiniwa", base_mat["dK_th_lc"], base_mat["dK_eff_th"],
                                   base_mat["a0_eh"], rng, batch=20000, max_cycles=10_000_000, wheeler_gamma=0.0)
        mc_fs.append(fi)
        mc_ns.append(ni)
    # Wheeler overload sensitivity (1 seed at gamma=0.5, 1.0, higher dsig=150 so fast)
    sp_wh = make_spectrum("Weibull_LocB", 150.0, "klesnil")
    f_wh0, np_wh0, npo_wh0, _ = al.compute_f_and_astar(
        0.05, 0.2, 4.0, Y_fns["T25_th45_r0.50"], spectrum=sp_wh, model="tanaka_akiniwa",
        eps_list=(), n_panels=100, T_plate=25.0, **base_mat)
    wh_res = [{"gamma": 0.0, "f": round(f_wh0, 5), "N_tot": round(np_wh0 + npo_wh0, 1)}]
    for gam in [0.5, 1.0]:
        f_g, n_g = mc_cycle_by_cycle(0.05, 0.2, 4.0, Y_fns["T25_th45_r0.50"], base_mat["C_mm"], 3.0,
                                     sp_wh, "tanaka_akiniwa", base_mat["dK_th_lc"], base_mat["dK_eff_th"],
                                     base_mat["a0_eh"], np.random.default_rng(42), batch=20000,
                                     max_cycles=3_000_000, wheeler_gamma=gam, sigma_y=690.0)
        wh_res.append({"gamma": gam, "f": round(f_g, 5), "N_tot": round(n_g, 1)})
    summary["mc_verification"] = {
        "spectrum": "Weibull_LocB dsig_eq=100 MPa (a_i=0.05, a_t=0.2, a_f=4.0)",
        "f_det": round(f_det, 6), "N_det": round(np_det + npo_det, 1),
        "f_mc_mean": round(float(np.mean(mc_fs)), 6), "f_mc_std": round(float(np.std(mc_fs, ddof=1)), 6),
        "N_mc_mean": round(float(np.mean(mc_ns)), 1), "N_mc_std": round(float(np.std(mc_ns, ddof=1)), 1),
        "rel_err_f_pct": round(100.0 * (np.mean(mc_fs) / f_det - 1.0), 3),
        "rel_err_N_pct": round(100.0 * (np.mean(mc_ns) / (np_det + npo_det) - 1.0), 3),
        "wheeler_sensitivity_dsig150": wh_res,
    }

    # ---- Step F: Blind / out-of-sample comparison to opened OA experiments ----
    print("[5/6] Comparing against Leonetti 2024, Braun 2022, Wang 2024, Tanaka-Akiniwa 2024...")
    # 1. Leonetti (2024) S690QL transverse attachment (T=10, ta=20, hw=10)
    # Blind params from Braun Fig. 10a/b bracket (NO fitting to Leonetti S-N!)
    leo_mat = dict(C_mm=7.5e-9, m=3.0, dK_th_lc=3.5, dK_eff_th=3.0, a0_eh=0.033,
                   a_min=0.022, da2=0.186, d_grain=0.004, dK_dR=1.17, k_ch=6.19)
    leo_tests = [
        ("TA-690-01", "CA", 150.0, 438113, None),
        ("TA-690-06a", "CA", 150.0, 938242, None),
        ("TA-690-02", "CA", 130.0, 645982, None),
        ("TA-690-05", "CA", 130.0, 2090231, None),
        ("TA-690-07", "CA", 130.0, 818309, 0.36),   # ACPD ~36% to few tenths mm!
        ("TA-690-04", "CA", 110.0, 2561018, None),
        ("TA-690-08", "Weibull_LocB", 71.0, 2187009, None),
        ("TA-690-09", "Weibull_LocB", 62.0, 3054793, None),
        ("TA-690-10", "Weibull_LocC", 50.0, 7911292, None),
    ]
    Y_leo_15 = Y_fns["T10_th45_r0.15"]
    Y_leo_d = Y_fns["T10_th45_r0.50"]
    Y_leo_b = make_Y_single_bending_bracket(geoms["T10_th45_r0.50"])
    leo_comp = []
    for tid, spn, ds, n_exp, f_exp in leo_tests:
        sp = make_spectrum(spn, ds, "klesnil")
        f_15, np_15, npo_15, ast_15 = al.compute_f_and_astar(
            0.022, 0.25, 4.5, Y_leo_15, spectrum=sp, model="tanaka_akiniwa",
            eps_list=(0.05,), n_panels=80, T_plate=10.0, **leo_mat)
        f_15p, np_15p, npo_15p, _ = al.compute_f_and_astar(
            0.022, 0.25, 4.5, Y_leo_15, spectrum=sp, model="paris",
            eps_list=(), n_panels=80, T_plate=10.0, **leo_mat)
        f_d, np_d, npo_d, ast_d = al.compute_f_and_astar(
            0.022, 0.25, 4.5, Y_leo_d, spectrum=sp, model="tanaka_akiniwa",
            eps_list=(0.05,), n_panels=80, T_plate=10.0, **leo_mat)
        f_b, np_b, npo_b, _ = al.compute_f_and_astar(
            0.022, 0.25, 4.5, Y_leo_b, spectrum=sp, model="tanaka_akiniwa",
            eps_list=(), n_panels=80, T_plate=10.0, **leo_mat)
        f_3d, np_3d, npo_3d, _ = al.compute_f_and_astar(
            0.022, 0.25, 4.5, Y_leo_d, spectrum=sp, model="tanaka_akiniwa",
            eps_list=(), n_panels=80, a_over_c=0.2, T_plate=10.0, **leo_mat)
        leo_comp.append({
            "specimen": tid, "load": spn, "dsig_eq": ds, "N_exp": n_exp, "f_exp_ACPD": f_exp,
            "N_pred_r015_TA": round(np_15 + npo_15, 0) if math.isfinite(np_15 + npo_15) else None,
            "f_r015_TA": round(f_15, 4),
            "N_pred_r015_Paris": round(np_15p + npo_15p, 0),
            "f_r015_Paris": round(f_15p, 4),
            "N_pred_2D_sym": round(np_d + npo_d, 0) if math.isfinite(np_d + npo_d) else None,
            "N_pred_2D_bend": round(np_b + npo_b, 0) if math.isfinite(np_b + npo_b) else None,
            "N_pred_3D_ac02": round(np_3d + npo_3d, 0) if math.isfinite(np_3d + npo_3d) else None,
            "f_grow_0p022_to_0p25_2D": round(f_d, 4),
            "f_grow_0p022_to_0p25_3D": round(f_3d, 4),
            "f_grow_0p022_to_0p25_bend": round(f_b, 4),
            "astar_05_r015_mm": round(ast_15[0.05], 4),
            "astar_05_mm": round(ast_d[0.05], 4),
        })
    summary["benchmark_leonetti_2024"] = leo_comp
    # Record implied m=3 dsig_eq of LocB/LocC when anchored to dsig_max at p_exc=1e-4 / 1e-5
    imp_eq = {}
    for spn, beta, loc, dmax in [("LocB_290", 1.511, 8.390 / 32.20, 290.0),
                                 ("LocC_260", 1.329, 4.030 / 11.52, 260.0)]:
        sp1 = al.StressSpectrum("Weibull", 1.0, beta, loc)
        imp_eq[spn] = {f"p_exc_{pe:.0e}": round(dmax / sp1.max_stress_exceedance(3.0, pe), 2)
                       for pe in (1e-4, 1e-5)}
    summary["leonetti_implied_m3_dsig_eq"] = imp_eq
    # Non-monotonic r*(a_t) check for T25_th45_r0.50 CA 150 MPa
    at_check = []
    for at_v in [0.05, 0.1, 0.2, 0.5, 1.0]:
        f1, _, _, ast_v = al.compute_f_and_astar(
            0.022, at_v, 10.0, Y_fns["T25_th45_r0.50"], spectrum=make_spectrum("CA", 150.0),
            model="tanaka_akiniwa", eps_list=(0.05,), n_panels=80, T_plate=25.0, **base_mat)
        at_check.append({"a_t": at_v, "f_0p022": round(f1, 5),
                         "astar_05": round(ast_v[0.05], 5), "rstar_05": round(ast_v[0.05] / at_v, 5)})
    summary["at_nonmonotonic_check"] = at_check

    # 2. Braun (2022) sharp-notch Kt-matched comparison (omega=135 deg, r=0.05 & 0.50 mm, a_sci=0.5 mm)
    # Note: Braun Table 1 Series 22/29 have r=0.05, omega=135 deg, Kt=6.55 -> matched by T25_th45_r0.05 (Kt=6.557)!
    #       Series 28 has r=0.50, omega=135 deg, Kt=3.10 -> matched by T25_th45_r0.50 (Kt=3.009)!
    #       Series 6 has r=0.15, omega=135 deg, Kt=5.64 (between r0.05 Kt=6.557 and r0.15 Kt=4.482).
    braun_comp = []
    for gname, lbl in [("T25_th45_r0.05", "Kt=6.56 proxy (vs S22/S29 Kt=6.55, r=0.05)"),
                       ("T25_th45_r0.15", "Kt=4.48 proxy (r=0.15)"),
                       ("T25_th45_r0.50", "Kt=3.01 proxy (vs S28 Kt=3.10, r=0.50)")]:
        for ds in [80.0, 120.0, 180.0]:
            f_v, np_, npo_, ast = al.compute_f_and_astar(
                0.022, 0.5, 6.0, Y_fns[gname], spectrum=make_spectrum("CA", ds),
                model="tanaka_akiniwa", eps_list=(0.05,), n_panels=80, T_plate=25.0, **base_mat)
            braun_comp.append({"series": lbl, "dsig_nom": ds, "f_grow_0p022_to_0p5": round(f_v, 4),
                               "N_tot": round(np_ + npo_, 0) if math.isfinite(np_ + npo_) else None,
                               "astar_05_mm": round(ast[0.05], 4)})
    summary["benchmark_braun_2022"] = braun_comp

    # 3. Wang et al. (2024) IJASC Table 3 (Q460C weld-root, note prose 0.43-0.54 vs Table 3 0.35-0.60!)
    wang_tbl3 = [
        ("FWJ1", 0.50, 0.70, 17000, 39600, 0.43), ("FWJ2", 0.50, 0.60, 19500, 42400, 0.46),
        ("FWJ3", 0.50, 0.50, 23300, 46600, 0.50), ("FWJ4", 0.50, 0.40, 29300, 53100, 0.55),
        ("FWJ5", 0.50, 0.30, 36900, 61400, 0.60), ("FWJ6", 0.40, 0.60, 38500, 98700, 0.39),
        ("FWJ7", 0.40, 0.50, 43600, 104600, 0.42), ("FWJ8", 0.40, 0.40, 56400, 118400, 0.48),
        ("FWJ9", 0.40, 0.30, 73500, 136700, 0.54), ("FWJ10", 0.40, 0.20, 92200, 156700, 0.59),
        ("FWJ11", 0.30, 0.60, 106200, 307800, 0.35), ("FWJ12", 0.30, 0.50, 121100, 325500, 0.37),
        ("FWJ13", 0.30, 0.40, 152100, 359600, 0.42), ("FWJ14", 0.30, 0.30, 195200, 406600, 0.48),
        ("FWJ15", 0.30, 0.20, 257100, 473300, 0.54),
    ]
    # Check qualitative R-ratio prediction on weld-toe (R_eff = sigma_min/sigma_max -> dK_th shift!)
    # Fixed dsig = 150 MPa, vary R_eff = -1, 0.1, 0.5, 0.7:
    wang_trend = []
    for mn in ["stress_rel_Rm1", "applied_R01", "as_welded_R05", "yield_res_R07"]:
        f_v, _, _, ast = al.compute_f_and_astar(
            0.022, 0.05, 10.0, Y_fns["T25_th45_r0.50"], spectrum=make_spectrum("CA", 150.0),
            model="tanaka_akiniwa", eps_list=(0.05,), n_panels=80, T_plate=25.0, **MAT_SETS[mn])
        wang_trend.append({"mat_R": mn, "dK_th_lc": MAT_SETS[mn]["dK_th_lc"],
                           "f_grow_0p022_to_0p05": round(f_v, 4), "astar_05_mm": round(ast[0.05], 4)})
    summary["benchmark_wang_2024_note"] = {
        "prose_range_p225": [0.43, 0.54], "table3_actual_range": [0.35, 0.60],
        "crack_location": "weld root (NOT weld toe), a_i ~ 0.05 mm optical microscope",
        "model_R_trend_at_fixed_dsig150": wang_trend,
        "table3_count": len(wang_tbl3),
    }

    # 4. Tanaka & Akiniwa (2024) smooth-specimen limit check (R=-1, dK_th_lc=12.94, dK_eff=3.0, dsig_w0=506 MPa)
    # Check K_I(a=0.022) at dsig=506 MPa on flat plate edge crack vs dK_eff_th=3.0
    dK_at_a1 = 1.1215 * 506.0 * math.sqrt(math.pi * 0.022 / 1000.0)
    # Note: Tanaka & Akiniwa use through-crack Y=1.0 -> 506*sqrt(pi*0.022/1000) = 4.21 MPa*sqrt(m) (> 3.0; ratio = 0.713 -> matches their 0.72!)
    dK_tc = 506.0 * math.sqrt(math.pi * 0.022 / 1000.0)
    summary["benchmark_tanaka_2024"] = {
        "a1_mm": 0.022, "dsig_w0_MPa": 506.0, "dsig_w01_MPa": 361.0,
        "ratio_w01_over_w0_paper": round(361.0 / 506.0, 4),
        "dK_through_crack_at_a1_w0": round(dK_tc, 4),
        "dK_eff_th_over_dK_tc": round(3.0 / dK_tc, 4),
        "dK_edge_crack_at_a1_w0": round(dK_at_a1, 4),
    }

    # Save JSON summary
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as jf:
        json.dump(summary, jf, indent=2)

    # ---- Step G: Generate 4 clean publication-quality figures ----
    print("[6/6] Generating 4 figures...")
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: FEM validation (SENT vs Tada, Williams exponents, Weld-toe Y_eff(a) for rho sweep)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    ax = axes[0]
    a_tada = np.linspace(0.01, 0.55, 100)
    ax.plot(a_tada, [fwt.tada_sent_Y(x) for x in a_tada], "k-", lw=1.6, label="Tada SENT exact")
    ax.plot([d["a_over_T"] for d in sent_val], [d["Y_J"] for d in sent_val], "o", ms=6, label="P2 FEM J-integral")
    ax.plot([d["a_over_T"] for d in sent_val], [d["Y_COD"] for d in sent_val], "x", ms=7, label="P2 FEM COD")
    ax.set_xlabel("$a / T$")
    ax.set_ylabel("$Y = K_I / (\\sigma_{\\mathrm{nom}}\\sqrt{\\pi a})$")
    ax.set_title("(a) Flat-plate SENT validation")
    ax.legend(fontsize=8)

    ax = axes[1]
    ths = np.linspace(0, 65, 100)
    ps = [3.0 * (al.williams_lambda(t) - 0.5) for t in ths]
    ax.plot(ths, ps, "b-", lw=1.8, label="$p = 3(\\lambda_1(\\theta)-1/2)$")
    ax.axhline(1.0, color="r", ls="--", lw=1.2, label="$p=1$ ($\\theta_c=18.05^\\circ$)")
    ax.fill_between(ths, 0, ps, where=np.array(ps) < 1.0, alpha=0.12, color="green", label="Integrable ($a_i\\to 0$ finite)")
    ax.plot([w["theta_deg"] for w in williams_val], [3.0 * w["slope_FEM"] for w in williams_val],
            "ks", ms=5.5, label="FEM cracked V-notch")
    ax.set_xlabel("Weld flank angle $\\theta$ (deg)")
    ax.set_ylabel("Exponent $p = m(\\lambda_1 - 1/2)$ ($m=3$)")
    ax.set_title("(b) Williams phase boundary")
    ax.legend(fontsize=7.5)

    ax = axes[2]
    for gname, lbl in [("T25_th45_r0.00", "$\\rho=0$ (sharp)"), ("T25_th45_r0.05", "$\\rho=0.05$ mm"),
                       ("T25_th45_r0.15", "$\\rho=0.15$ mm"), ("T25_th45_r0.50", "$\\rho=0.50$ mm"),
                       ("T25_th45_r2.00", "$\\rho=2.00$ mm")]:
        g = geoms[gname]
        ax.loglog(g["a"], g["Y_eff"], "-o", ms=3, lw=1.5, label=lbl)
    ax.loglog(a_grid_25, [fwt.tada_dent_Y(x / 12.5) for x in a_grid_25], "k--", lw=1.2, label="Flat plate")
    ax.set_xlabel("Crack depth $a$ (mm)")
    ax.set_ylabel("$Y_{\\mathrm{eff}}(a) = M_k Y$")
    ax.set_title("(c) P2 FEM weld toe ($T=25$, $\\theta=45^\\circ$)")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_fem_and_williams.png"))
    plt.close(fig)

    # Fig 2: r*(5%) = a_i*/a_t vs toe radius rho/a_t, flank angle theta, and short-crack model
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    ax = axes[0]
    rhos_p = [0.05, 0.15, 0.50, 1.00, 2.00]
    for mod, ls, lbl in [("paris", "-", "Pure Paris"), ("el_haddad_k", "--", "El Haddad ($K$-shift)"),
                         ("tanaka_akiniwa", "-.", "Tanaka–Akiniwa R-curve"), ("chapetti", ":", "Chapetti")]:
        vals = [next(r["rstar_05"] for r in rows if r["sweep"] == "geom_model"
                     and r["geom"] == f"T25_th45_r{rh:.2f}" and r["a_t"] == 0.2 and r["model"] == mod)
                for rh in rhos_p]
        ax.semilogx([rh / 0.2 for rh in rhos_p], vals, ls + "o", ms=4.5, lw=1.6, label=lbl)
    fp_val = next(r["rstar_05"] for r in rows if r["sweep"] == "geom_model"
                  and r["geom"] == "FlatPlate_T25" and r["a_t"] == 0.2 and r["model"] == "paris")
    ax.axhline(fp_val, color="gray", ls=":", lw=1.1, label=f"Flat plate ({fp_val:.3f})")
    ax.set_xlabel("$\\rho / a_t$ ($a_t=0.2$ mm, $\\theta=45^\\circ$)")
    ax.set_ylabel("$a_i^*(5\\%) / a_t$")
    ax.set_title("(a) Critical flaw ratio vs toe radius")
    ax.set_ylim(0.0, 1.02)
    ax.legend(fontsize=7.3)

    ax = axes[1]
    ths_p = [0, 20, 30, 45, 60]
    gn_th = ["FlatPlate_T25", "T25_th20_r0.50", "T25_th30_r0.50", "T25_th45_r0.50", "T25_th60_r0.50"]
    for a_t in [0.1, 0.2, 0.5, 1.0]:
        vals = [next(r["rstar_05"] for r in rows if r["sweep"] == "geom_model"
                     and r["geom"] == g and r["a_t"] == a_t and r["model"] == "tanaka_akiniwa")
                for g in gn_th]
        ax.plot(ths_p, vals, "-o", ms=4.5, lw=1.6, label=f"$a_t={a_t}$ mm")
    ax.axvline(18.05, color="r", ls="--", lw=1.0, label="$\\theta_c=18.05^\\circ$")
    ax.set_xlabel("Flank angle $\\theta$ (deg) ($\\rho=0.5$ mm)")
    ax.set_ylabel("$a_i^*(5\\%) / a_t$")
    ax.set_title("(b) Flank-angle & $a_t$ dependence (T–A)")
    ax.set_ylim(0.0, 1.02)
    ax.legend(fontsize=7.5)

    ax = axes[2]
    a_is = np.geomspace(0.022, 0.2, 40)
    for mod, lbl in [("paris", "Pure Paris"), ("el_haddad_k", "El Haddad"),
                     ("tanaka_akiniwa", "Tanaka–Akiniwa"), ("chapetti", "Chapetti")]:
        fs = [al.compute_f_and_astar(ai, 0.2, 10.0, Y_fns["T25_th45_r0.50"],
                                     spectrum=make_spectrum("CA", 80.0), model=mod,
                                     eps_list=(), n_panels=60, T_plate=25.0, **base_mat)[0]
              for ai in a_is]
        ax.plot(a_is / 0.2, fs, lw=1.6, label=lbl)
    ax.axhline(0.05, color="k", ls="--", lw=1.0, label="5% tolerance")
    ax.set_xlabel("$a_i / a_t$ ($a_t=0.2$ mm, $\\Delta\\sigma=80$ MPa)")
    ax.set_ylabel("Initiation fraction $f$")
    ax.set_title("(c) $f(a_i/a_t)$ near threshold ($R_{\\mathrm{eff}}=0.5$)")
    ax.set_ylim(0.0, 1.02)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_astar_vs_geometry_and_model.png"))
    plt.close(fig)

    # Fig 3: VA Weibull vs CA crossover & R_eff effect
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    dsigs = [30.0, 45.0, 60.0, 80.0, 100.0, 150.0, 250.0]
    ax = axes[0]
    for spn, lbl in [("CA", "CA"), ("Weibull_b3", "Weibull $\\beta=3.0$"),
                     ("Rayleigh", "Rayleigh $\\beta=2.0$"), ("Weibull_LocB", "Bridge Loc B ($\\beta=1.51$)"),
                     ("Weibull_LocC", "Bridge Loc C ($\\beta=1.33$)"), ("Exponential", "Exponential $\\beta=1.0$")]:
        vals = [next(r["rstar_05"] for r in rows if r["sweep"] == "spectrum_dsig"
                     and r["spectrum"] == spn and r["dsig_eq"] == ds and r["model"] == "tanaka_akiniwa")
                for ds in dsigs]
        ax.plot(dsigs, vals, "-o", ms=3.8, lw=1.5, label=lbl)
    ax.set_xlabel("$\\Delta\\sigma_{\\mathrm{eq},m}$ (MPa)")
    ax.set_ylabel("$a_i^*(5\\%) / a_t$ ($a_t=0.2$ mm)")
    ax.set_title("(a) VA vs CA crossover (T–A, $R_{\\mathrm{eff}}=0.5$)")
    ax.set_ylim(0.35, 1.02)
    ax.legend(fontsize=7.0)

    ax = axes[1]
    for spn, lbl in [("CA", "CA"), ("Weibull_LocB", "Bridge Loc B"), ("Exponential", "Exponential")]:
        vals = [next(r["f_at_0p022"] for r in rows if r["sweep"] == "spectrum_dsig"
                     and r["spectrum"] == spn and r["dsig_eq"] == ds and r["model"] == "tanaka_akiniwa")
                for ds in dsigs]
        ax.plot(dsigs, vals, "-o", ms=4.0, lw=1.6, label=lbl)
    ax.axhline(0.05, color="k", ls="--", lw=1.0)
    ax.set_xlabel("$\\Delta\\sigma_{\\mathrm{eq},m}$ (MPa)")
    ax.set_ylabel("$f(a_i=0.022\\,\\mathrm{mm},\\ a_t=0.2\\,\\mathrm{mm})$")
    ax.set_title("(b) Pre-$a_t$ life share vs spectrum")
    ax.set_ylim(0.0, 1.02)
    ax.legend(fontsize=8)

    ax = axes[2]
    ds_r = [60.0, 100.0, 150.0, 250.0]
    for mn, lbl in [("stress_rel_Rm1", "Stress-rel. $R=-1$ (CA)"),
                    ("applied_R01", "Applied $R=0.1$ (CA)"),
                    ("as_welded_R05", "As-welded $R=0.5$ (CA)"),
                    ("yield_res_R07", "Yield-res. $R=0.7$ (CA)")]:
        vals = [next(r["rstar_05"] for r in rows if r["sweep"] == "R_eff_and_law"
                     and r["mat"] == mn and r["spectrum"] == "CA" and r["law"] == "klesnil" and r["dsig_eq"] == ds)
                for ds in ds_r]
        ax.plot(ds_r, vals, "-o", ms=4.5, lw=1.6, label=lbl)
    vals_sr_va = [next(r["rstar_05"] for r in rows if r["sweep"] == "R_eff_and_law"
                       and r["mat"] == "stress_rel_Rm1" and r["spectrum"] == "Weibull_LocB"
                       and r["law"] == "klesnil" and r["dsig_eq"] == ds)
                  for ds in ds_r]
    ax.plot(ds_r, vals_sr_va, "--s", ms=4.5, lw=1.6, color="tab:blue", label="Stress-rel. $R=-1$ (Loc B)")
    ax.set_xlabel("$\\Delta\\sigma_{\\mathrm{eq},m}$ (MPa)")
    ax.set_ylabel("$a_i^*(5\\%) / a_t$ ($a_t=0.2$ mm)")
    ax.set_title("(c) $R_{\\mathrm{eff}}$ & Theorem 3 VA/CA crossing")
    ax.set_ylim(0.55, 1.03)
    ax.legend(fontsize=6.8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_va_vs_ca_crossover.png"))
    plt.close(fig)

    # Fig 4: Blind comparison vs Leonetti (2024) CA/VA + Wang (2024) R-ratio trend + 3D aspect ratio
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    ax = axes[0]
    n_exp15 = [d["N_exp"] for d in leo_comp if d["N_pred_r015_TA"] is not None]
    n_15ta = [d["N_pred_r015_TA"] for d in leo_comp if d["N_pred_r015_TA"] is not None]
    n_15pa = [d["N_pred_r015_Paris"] for d in leo_comp]
    n_exp = [d["N_exp"] for d in leo_comp if d["N_pred_2D_sym"] is not None]
    n_sym = [d["N_pred_2D_sym"] for d in leo_comp if d["N_pred_2D_sym"] is not None]
    ax.loglog([1e5, 3e7], [1e5, 3e7], "k-", lw=1.2, label="1:1")
    ax.loglog([1e5, 3e7], [3e5, 9e7], "k--", lw=0.8, alpha=0.6, label="×3 / ÷3")
    ax.loglog([1e5, 3e7], [1e5 / 3, 3e7 / 3], "k--", lw=0.8, alpha=0.6)
    ax.loglog(n_exp15, n_15ta, "o", ms=5.5, label="$\\rho=0.15$ mm, T–A")
    ax.loglog([d["N_exp"] for d in leo_comp], n_15pa, "^", ms=4.8, label="$\\rho=0.15$ mm, Paris")
    ax.loglog(n_exp, n_sym, "s", ms=4.5, label="$\\rho=0.50$ mm, T–A")
    ax.set_xlabel("Experimental $N_f$ (Leonetti 2024)")
    ax.set_ylabel("Predicted growth-only $N_f$")
    ax.set_title("(a) Blind S690QL CA+VA check")
    ax.legend(fontsize=7.0)

    ax = axes[1]
    ds_3d = [60.0, 100.0, 150.0]
    for ac in [0.0, 0.2, 0.5, 1.0]:
        vals = [next(r["rstar_05"] for r in rows if r["sweep"] == "aspect_3D"
                     and r["a_over_c"] == ac and r["spectrum"] == "Weibull_LocB" and r["dsig_eq"] == ds)
                for ds in ds_3d]
        ax.plot(ds_3d, vals, "-o", ms=4.5, lw=1.6, label=f"$a/c={ac}$")
    ax.set_xlabel("$\\Delta\\sigma_{\\mathrm{eq},m}$ (MPa, Bridge Loc B)")
    ax.set_ylabel("$a_i^*(5\\%) / a_t$ ($a_t=0.2$ mm)")
    ax.set_title("(b) 3D semi-elliptical bracket")
    ax.set_ylim(0.45, 1.02)
    ax.legend(fontsize=8)

    ax = axes[2]
    # Wang 2024 Table 3 actual data!
    for ds_r_w, lbl in [(0.50, "$\\Delta\\sigma/f_y=0.50$"), (0.40, "$\\Delta\\sigma/f_y=0.40$"), (0.30, "$\\Delta\\sigma/f_y=0.30$")]:
        sub = [w for w in wang_tbl3 if w[1] == ds_r_w]
        ax.plot([w[2] for w in sub], [w[5] for w in sub], "-o", ms=4.5, lw=1.6, label=lbl)
    ax.axhspan(0.43, 0.54, color="gray", alpha=0.18, label="Prose quote (0.43–0.54)")
    ax.set_xlabel("$\\sigma_{\\max} / f_{ys}$ (Wang 2024 Table 3)")
    ax.set_ylabel("$N_i / N_f$ (weld root, $a_i\\approx 0.05$ mm)")
    ax.set_title("(c) Q460C weld-root $R$ trend")
    ax.set_ylim(0.3, 0.65)
    ax.legend(fontsize=7.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_experimental_benchmarks.png"))
    plt.close(fig)

    print(f"Done in {time.time() - t0:.1f}s. Saved results_summary.json, CSVs, and 4 PNGs in {OUT_DIR}")


if __name__ == "__main__":
    main()
