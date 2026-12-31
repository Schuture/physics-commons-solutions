#!/usr/bin/env python3
"""
Master simulation, theory, convergence, cosmological-derivative, and
parameter-bias suite for PC-007003 (void-galaxy weak lensing).

Zero free profile-shape parameters fitted to target DeltaSigma(R).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
FIG = ROOT / "figures"
RES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT))
import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm


def predict_3d_void_profile(
    cosmo: cpk.Cosmology,
    R_E_target: float,
    Delta_E_th: float,
    z: float = 0.0,
    n_traj: int = 50000,
    n_steps: int = 40,
    mode: str = "spherical",
    include_2void: bool = True,
    seed: int = 42,
    window: str = "tophat",
    preserve_enclosed_mass: bool = True,
):
    """
    Parameter-free prediction of real-space void profile delta_vm(r) for 3D
    spherical voids with Eulerian enclosed density Delta_E(<R_v) = Delta_E_th.
    Uses self-consistent inversion mode ('spherical' or 'zeldovich') so the
    predicted profile reproduces Delta_E(<R_v) = Delta_E_th.
    """
    R_L = R_E_target * ((1.0 + Delta_E_th) ** (1.0 / 3.0))
    d_vL = vt.invert_delta_E_to_delta_L(Delta_E_th, Om0=cosmo.Om, z=z, mode=mode)

    rL = np.geomspace(max(0.05 * R_L, 0.3), max(5.5 * R_L, 80.0), 180)
    dL_ep, meta = vt.excursion_peak_langevin_profile(
        rL, cosmo, R_L=R_L, delta_v_L=d_vL, z=z, n_traj=n_traj, n_steps=n_steps,
        seed=seed, window=window, preserve_enclosed_mass=preserve_enclosed_mass,
    )
    rE, dE, DE = vt.map_lagrangian_to_eulerian_profile(rL, dL_ep, Om0=cosmo.Om, z=z, mode=mode)

    # Pure BBKS Gaussian profile (with consistent Lagrangian-to-Eulerian mapping) for comparison
    dL_bbks, bmeta = vt.bbks_lagrangian_profile(rL, cosmo, R_L=R_L, delta_v_L=d_vL, z=z, window="gaussian", add_curvature=True)
    rE_b, dE_b, DE_b = vt.map_lagrangian_to_eulerian_profile(rL, dL_bbks, Om0=cosmo.Om, z=z, mode=mode)

    # Cosmology-fixed 2-void linear clustering tail beyond void exclusion r > 2 R_v
    xi_lin = cosmo.xi_mm_lin(rE, z=z)
    if include_2void:
        ex_w = 0.5 * (1.0 + np.tanh((rE / R_E_target - 2.0) / 0.3))
        dE_tot = dE + ex_w * (meta["b_v_pbs"] * xi_lin)
    else:
        dE_tot = dE

    m_comp = float(np.trapezoid((rE**2) * dE, rE))
    Delta_E_at_Rv = float(np.interp(R_E_target, rE, DE))
    meta.update({
        "R_E_target": R_E_target, "Delta_E_th": Delta_E_th, "Delta_E_at_Rv": Delta_E_at_Rv,
        "mode": mode, "mass_comp_int": m_comp, "bbks_nu": bmeta["nu"],
    })
    return (rE, dE_tot, dE, DE), (rE_b, dE_b, DE_b), meta


def measure_ensemble(
    cosmo: cpk.Cosmology,
    N: int,
    L: float,
    steps: int,
    seeds: list[int],
    void_cfgs: list[tuple[float, float]],
    slab_cfg: tuple[float, float, float] | None = None,
    z_f: float = 0.0,
):
    r_edges = np.linspace(0.0, 56.0, 29)  # 2 h^-1 Mpc bins
    rm = 0.5 * (r_edges[:-1] + r_edges[1:])
    res_3d = {cfg: {"sums": np.zeros(len(rm)), "cnts": np.zeros(len(rm), dtype=np.int64), "n_voids": 0, "d_means": [], "prof_per_seed": []} for cfg in void_cfgs}
    res_slab = None
    if slab_cfg is not None:
        rp_edges = np.linspace(0.0, 36.0, 19)
        rl_edges = np.linspace(0.0, 72.0, 19)
        res_slab = {
            "rp_edges": rp_edges, "rl_edges": rl_edges,
            "prof_sum": np.zeros((18, 18)), "n_voids": 0, "n_boxes": 0, "d_means": [],
            "prof_u_sum": np.zeros((18, 18)), "n_voids_u": 0, "d_means_u": [],
            "Delta_chi_eff": float("nan"), "n_sl": 0, "N": N, "L": L,
        }

    t_tot = 0.0
    pk_ratios = []
    for sd in seeds:
        delta, dt = pm.run_pm(cosmo, N=N, L=L, z_i=49.0, z_f=z_f, n_steps=steps, seed=sd)
        t_tot += dt
        kc, pk = pm.measure_pk(delta, L, n_bins=16)
        pk_ratios.append((pk / cosmo.pk_lin(kc, z=z_f))[:6].tolist())
        for Rv, dth in void_cfgs:
            centers, dvals = pm.find_spherical_voids_3d(delta, L, R_v=Rv, delta_th=dth)
            if len(centers) > 0:
                ss, cc = pm.stack_3d_profile(delta, centers, L, r_edges)
                d = res_3d[(Rv, dth)]
                d["sums"] += ss
                d["cnts"] += cc
                d["n_voids"] += len(centers)
                d["d_means"].append(float(np.mean(dvals)))
                d["prof_per_seed"].append((ss / np.maximum(cc, 1)).tolist())
        if slab_cfg is not None:
            Rv2, dchi, dth2 = slab_cfg
            pr2, nv2, dm2 = pm.find_and_stack_slab_voids_2d(delta, L, R_v2d=Rv2, Delta_chi=dchi, delta_th2d=dth2, rp_edges=res_slab["rp_edges"], rl_edges=res_slab["rl_edges"])
            if nv2 > 0:
                res_slab["prof_sum"] += pr2 * nv2
                res_slab["n_voids"] += nv2
                res_slab["d_means"].append(dm2)
                res_slab["n_boxes"] += 1
            pru, nvu, dmu, dchi_eff, n_sl = pm.find_and_stack_slab_unconstrained_2d(
                delta, L, R_v2d=Rv2, Delta_chi=dchi, delta_th2d=dth2,
                rp_edges=res_slab["rp_edges"], rl_edges=res_slab["rl_edges"], max_per_slice=400, seed=77 + sd,
            )
            if nvu > 0:
                res_slab["prof_u_sum"] += pru * nvu
                res_slab["n_voids_u"] += nvu
                res_slab["d_means_u"].append(dmu)
                res_slab["Delta_chi_eff"] = float(dchi_eff)
                res_slab["n_sl"] = int(n_sl)

    out_3d = {}
    for cfg, d in res_3d.items():
        prof = d["sums"] / np.maximum(d["cnts"], 1)
        arr = np.array(d["prof_per_seed"]) if d["prof_per_seed"] else np.zeros((1, len(rm)))
        se = np.std(arr, axis=0, ddof=1) / math.sqrt(len(arr)) if len(arr) > 1 else np.zeros_like(prof)
        # Convert stacked delta(r) to thin-lens DeltaSigma(R)
        R_eval = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]) * cfg[0]
        _, _, ds_pm = vt.abel_deltasigma_thin(rm, prof, R_eval, cosmo.rho_m0_msun_h())
        out_3d[f"Rv{cfg[0]:.0f}_d{cfg[1]}"] = {
            "Rv": cfg[0], "delta_th": cfg[1], "n_voids": d["n_voids"],
            "mean_d_found": float(np.mean(d["d_means"])) if d["d_means"] else float("nan"),
            "r_mid": rm.tolist(), "delta_pm": prof.tolist(), "delta_pm_se": se.tolist(),
            "R_eval": R_eval.tolist(), "DS_pm": ds_pm.tolist(),
        }

    out_slab = None
    if res_slab is not None and res_slab["n_voids"] > 0:
        out_slab = {
            "N": res_slab["N"], "L": res_slab["L"], "dx": res_slab["L"] / res_slab["N"],
            "R_v2d": slab_cfg[0], "Delta_chi": slab_cfg[1], "Delta_chi_eff": res_slab["Delta_chi_eff"],
            "n_sl": res_slab["n_sl"], "delta_th2d": slab_cfg[2],
            "n_voids": res_slab["n_voids"], "mean_d2d": float(np.mean(res_slab["d_means"])),
            "n_voids_u": res_slab["n_voids_u"],
            "mean_d2d_u": float(np.mean(res_slab["d_means_u"])) if res_slab["d_means_u"] else float("nan"),
            "rp_edges": res_slab["rp_edges"].tolist(), "rl_edges": res_slab["rl_edges"].tolist(),
            "rp_mid": (0.5 * (res_slab["rp_edges"][:-1] + res_slab["rp_edges"][1:])).tolist(),
            "rl_mid": (0.5 * (res_slab["rl_edges"][:-1] + res_slab["rl_edges"][1:])).tolist(),
            "delta_2d3d_pm": (res_slab["prof_sum"] / res_slab["n_voids"]).tolist(),
            "delta_2d3d_pm_unconstr": (res_slab["prof_u_sum"] / max(res_slab["n_voids_u"], 1)).tolist(),
        }
    return out_3d, out_slab, float(t_tot), float(np.mean(pk_ratios))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pm-N", type=int, default=128)
    ap.add_argument("--pm-seeds", type=int, default=6)
    ap.add_argument("--do-256", action="store_true")
    ap.add_argument("--replot-only", action="store_true", help="Regenerate figures 1-3 from saved JSONs in results/")
    args = ap.parse_args()
    t_all = time.time()

    if args.replot_only:
        thin_bench = json.load(open(RES / "thin_lens_benchmark.json"))
        theory_vs_pm = json.load(open(RES / "theory_vs_pm.json"))
        slab_res = json.load(open(RES / "slab_2d_elongation.json"))
        derivs = json.load(open(RES / "cosmo_derivatives_and_bias.json"))
        ds0 = np.array(derivs["DS_fid"])
        _make_figs_123(thin_bench, theory_vs_pm, slab_res, derivs, ds0)
        print("Regenerated figures 1-3 from saved JSONs.")
        return

    c_fid = cpk.Cosmology(Om=0.3153, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.8111, M_nu=0.0)
    rho_m0 = c_fid.rho_m0_msun_h()

    # ---------- 1. Analytical & Thin-Lens Breakdown Checks ----------
    print("1. Running thin-lens breakdown & Boschetti+2024 App. A benchmark...", flush=True)
    r3 = np.geomspace(0.05, 450.0, 700)
    thin_bench = []
    for Rv in [5.0, 20.0, 50.0, 100.0, 150.0]:
        for zl, zs in [(0.48, 0.50), (0.48, 0.80), (0.48, 1.50)]:
            chi_l, chi_s = c_fid.chi(zl), c_fid.chi(zs)
            R_eval = np.array([0.4, 0.7, 1.0, 1.3]) * Rv
            d_oc = vt.ocvf_tanh_profile(r3, Rv, s=0.25, delta_c=-0.9)
            _, _, ds_th = vt.abel_deltasigma_thin(r3, d_oc, R_eval, rho_m0)
            _, _, _, ds_ex = vt.beyond_thin_lens_gamma_t(R_eval, lambda rp, rl, _Rv=Rv: vt.ocvf_tanh_profile(np.sqrt(rp**2 + rl**2), _Rv, 0.25, -0.9), c_fid, zl, zs, L_los=min(400.0, 0.99 * chi_s), n_chi=800)
            rel = (ds_ex / ds_th - 1.0) * 100.0
            thin_bench.append({
                "Rv": Rv, "z_l": zl, "z_s": zs,
                "Rv_over_chil": Rv / chi_l, "Rv_over_chils": Rv / (chi_s - chi_l),
                "max_abs_rel_pct": float(np.max(np.abs(rel))),
                "rel_pct_at_04_07_10_13": [float(x) for x in rel],
                "rel_pct_at_Rv": float(rel[2]),
            })
            if zl == 0.48 and zs in (0.50, 1.50):
                print(f"   Rv={Rv:5.1f} zl={zl} zs={zs}: Rv/dchi={Rv/(chi_s-chi_l):.2f} rel(Rv)={rel[2]:+6.2f}% max={np.max(np.abs(rel)):5.2f}%")

    # ---------- 2. Numerical Convergence Tables (theory, one step beyond!) ----------
    print("2. Running theory convergence tables...", flush=True)
    conv_ep = []
    for ntr, nst in [(10000, 40), (30000, 40), (100000, 40), (30000, 20), (30000, 80)]:
        (rE, dEt, dE, _), _, mt = predict_3d_void_profile(c_fid, 18.0, -0.5, z=0.0, n_traj=ntr, n_steps=nst, seed=42)
        R_ev = np.array([10.0, 18.0, 27.0])
        _, _, ds = vt.abel_deltasigma_thin(rE, dEt, R_ev, rho_m0)
        conv_ep.append({"n_traj": ntr, "n_steps": nst, "acc_frac": mt["acc_frac"], "b_v_pbs": mt["b_v_pbs"], "DS_18": float(ds[1]), "DS_10": float(ds[0]), "DS_27": float(ds[2])})
        print(f"   EP n_traj={ntr:6d} n_steps={nst:2d}: DS(18)={ds[1]:.4e} acc={mt['acc_frac']:.3f}")

    # Beyond-thin-lens n_chi convergence & 2D slab (nk_perp, nk_par) convergence
    conv_nchi = []
    R_chk = np.array([50.0])
    for nchi in [200, 400, 800, 1600]:
        _, _, _, ds_x = vt.beyond_thin_lens_gamma_t(R_chk, lambda rp, rl: vt.ocvf_tanh_profile(np.sqrt(rp**2 + rl**2), 50.0, 0.25, -0.9), c_fid, 0.48, 0.50, L_los=350.0, n_chi=nchi)
        conv_nchi.append({"n_chi": nchi, "DS_exact_50": float(ds_x[0])})

    conv_2d = []
    for nk in [120, 240, 480]:
        g23, _ = vt.projected_slab_2d_profile_3d(np.array([0.0, 12.0])[:, None], np.array([0.0, 20.0])[None, :], c_fid, 12.0, -0.45, 50.0, z=0.0, nk_perp=nk, nk_par=nk)
        conv_2d.append({"nk": nk, "d_0_0": float(g23[0, 0]), "d_0_20": float(g23[0, 1]), "d_12_0": float(g23[1, 0])})

    conv_2d_1lpt = []
    rp_e_c = np.linspace(0.0, 36.0, 19)
    rl_e_c = np.linspace(0.0, 72.0, 19)
    for nk_l, nq_l in [(120, 161), (200, 241), (320, 321)]:
        _, mt_l, ev_l = vt.projected_slab_2d_1lpt_profile_3d(
            np.array([0.0]), np.array([0.0]), c_fid, 12.0, -0.4605, 50.78125, z=0.0, add_curvature=False, nk=nk_l, nq=nq_l
        )
        g_l = vt.bin_slab_profile_area(ev_l, rp_e_c, rl_e_c)
        _, _, _, ds_l = vt.slab_grid_to_deltasigma(g_l, rp_e_c, rl_e_c, rho_m0)
        conv_2d_1lpt.append({
            "nk": nk_l, "nq": nq_l, "R_L_perp": mt_l["R_L_perp"], "Delta_chi_L": mt_l["Delta_chi_L"],
            "delta_vL": mt_l["delta_vL"], "Delta_E_got": mt_l["Delta_E_got"],
            "DS_12": float(ds_l[5]), "DS_20": float(ds_l[9]),
        })

    # ---------- 3. Multi-seed 2LPT+PM Validation (fiducial + convergence + 2nd cosmo!) ----------
    void_cfgs = [(15.0, -0.5), (18.0, -0.5), (22.0, -0.5), (15.0, -0.7)]
    slab_cfg = (12.0, 50.0, -0.35)
    seeds_fid = list(range(100, 100 + args.pm_seeds))
    print(f"3. Running {args.pm_seeds} PM boxes N={args.pm_N}^3 L=500 (fiducial)...", flush=True)
    pm_fid_3d, pm_fid_slab, dt_fid, pk_r_fid = measure_ensemble(c_fid, args.pm_N, 500.0, 25, seeds_fid, void_cfgs, slab_cfg=slab_cfg)
    print(f"   Done in {dt_fid:.1f}s | mean linear P/P_lin={pk_r_fid:.3f}")
    for k, v in pm_fid_3d.items():
        print(f"   {k}: {v['n_voids']} voids, mean_d={v['mean_d_found']:.3f}")

    # PM convergence runs (steps=15, 25, 40; L=1000; N=256^3 if requested!)
    pm_conv = [{"label": f"N{args.pm_N}_L500_st25_s{args.pm_seeds}", "N": args.pm_N, "L": 500.0, "steps": 25, "n_seeds": args.pm_seeds,
                "DS_18": pm_fid_3d["Rv18_d-0.5"]["DS_pm"][3], "n_voids_18": pm_fid_3d["Rv18_d-0.5"]["n_voids"], "d_min_18": pm_fid_3d["Rv18_d-0.5"]["delta_pm"][0]}]
    for stp in [15, 40]:
        o3, _, dt_c, _ = measure_ensemble(c_fid, args.pm_N, 500.0, stp, [100, 101], [(18.0, -0.5)])
        pm_conv.append({"label": f"N{args.pm_N}_L500_st{stp}_s2", "N": args.pm_N, "L": 500.0, "steps": stp, "n_seeds": 2,
                        "DS_18": o3["Rv18_d-0.5"]["DS_pm"][3], "n_voids_18": o3["Rv18_d-0.5"]["n_voids"], "d_min_18": o3["Rv18_d-0.5"]["delta_pm"][0]})
    # Box-size L=1000 check
    o3_L, _, dt_L, _ = measure_ensemble(c_fid, args.pm_N, 1000.0, 25, [100], [(18.0, -0.5)])
    pm_conv.append({"label": f"N{args.pm_N}_L1000_st25_s1", "N": args.pm_N, "L": 1000.0, "steps": 25, "n_seeds": 1,
                    "DS_18": o3_L["Rv18_d-0.5"]["DS_pm"][3], "n_voids_18": o3_L["Rv18_d-0.5"]["n_voids"], "d_min_18": o3_L["Rv18_d-0.5"]["delta_pm"][0]})
    if args.do_256:
        print("   Running 2x N=256^3 L=500 PM convergence boxes...", flush=True)
        pm_256_3d, pm_256_slab, dt_256, pk_r_256 = measure_ensemble(c_fid, 256, 500.0, 25, [100, 101], [(18.0, -0.5), (15.0, -0.7)], slab_cfg=slab_cfg)
        print(f"   N=256^3 done in {dt_256:.1f}s | mean linear P/P_lin={pk_r_256:.3f}")
        pm_conv.append({"label": "N256_L500_st25_s2", "N": 256, "L": 500.0, "steps": 25, "n_seeds": 2,
                        "DS_18": pm_256_3d["Rv18_d-0.5"]["DS_pm"][3], "n_voids_18": pm_256_3d["Rv18_d-0.5"]["n_voids"], "d_min_18": pm_256_3d["Rv18_d-0.5"]["delta_pm"][0]})
    else:
        pm_256_3d, pm_256_slab = None, None

    # Out-of-sample second cosmology (Om=0.25, sigma8=0.90) with ZERO nuisance refitting!
    print("4. Running out-of-sample cosmology Om=0.25, sigma8=0.90...", flush=True)
    c_alt = cpk.Cosmology(Om=0.25, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.90, M_nu=0.0)
    pm_alt_3d, _, dt_alt, _ = measure_ensemble(c_alt, args.pm_N, 500.0, 25, [200, 201, 202, 203], [(18.0, -0.5), (15.0, -0.7)])

    # ---------- 4. Compare Theory (Zero Free Params!) vs PM ----------
    theory_vs_pm = {}
    for label, cos, pm_set in [("fid", c_fid, pm_fid_3d), ("alt", c_alt, pm_alt_3d)]:
        for key, pd_d in pm_set.items():
            Rv = pd_d["Rv"]
            dth = pd_d["mean_d_found"]  # exact threshold mean of selected catalog (not fitted to profile!)
            (rE, dEt, dE_1v, _), (rEb, dEb, _), mt = predict_3d_void_profile(cos, Rv, dth, z=0.0, n_traj=50000, n_steps=40, mode="spherical", include_2void=True)
            (rEz, dEz, dEz_1v, _), _, mt_z = predict_3d_void_profile(cos, Rv, dth, z=0.0, n_traj=50000, n_steps=40, mode="zeldovich", include_2void=True)
            R_ev = np.array(pd_d["R_eval"])
            _, _, ds_ep_sph = vt.abel_deltasigma_thin(rE, dEt, R_ev, cos.rho_m0_msun_h())
            _, _, ds_ep_1v = vt.abel_deltasigma_thin(rE, dE_1v, R_ev, cos.rho_m0_msun_h())
            _, _, ds_ep_zel = vt.abel_deltasigma_thin(rEz, dEz, R_ev, cos.rho_m0_msun_h())
            _, _, ds_ep_zel_1v = vt.abel_deltasigma_thin(rEz, dEz_1v, R_ev, cos.rho_m0_msun_h())
            _, _, ds_bbks = vt.abel_deltasigma_thin(rEb, dEb, R_ev, cos.rho_m0_msun_h())
            ds_pm = np.array(pd_d["DS_pm"])
            # Fractional RMS error over R/Rv in [0.4, 1.5]
            m_in = R_ev <= 1.55 * Rv
            def rms_frac(a, b):
                return float(np.sqrt(np.mean(((a[m_in] - b[m_in]) / np.maximum(np.abs(b[m_in]), 1e-30)) ** 2)) * 100.0)
            theory_vs_pm[f"{label}_{key}"] = {
                "cosmo": label, "Rv": Rv, "mean_d_found": dth,
                "Delta_E_at_Rv_sph": mt["Delta_E_at_Rv"], "Delta_E_at_Rv_zel": mt_z["Delta_E_at_Rv"],
                "b_v_pbs": mt["b_v_pbs"], "b_v_pbs_zel": mt_z["b_v_pbs"],
                "R_eval": R_ev.tolist(), "DS_pm": ds_pm.tolist(),
                "DS_ep_sph_2v": ds_ep_sph.tolist(), "DS_ep_sph_1v": ds_ep_1v.tolist(),
                "DS_ep_zel_2v": ds_ep_zel.tolist(), "DS_ep_zel_1v": ds_ep_zel_1v.tolist(),
                "DS_bbks_sph": ds_bbks.tolist(),
                "r_mid_pm": pd_d["r_mid"], "delta_pm": pd_d["delta_pm"], "delta_pm_se": pd_d["delta_pm_se"],
                "rE_th": rE.tolist(), "dE_th_2v": dEt.tolist(), "dE_th_1v": dE_1v.tolist(),
                "rEz_th": rEz.tolist(), "dE_th_zel": dEz.tolist(), "dE_th_zel_1v": dEz_1v.tolist(),
                "rms_pct_ep_sph_2v": rms_frac(ds_ep_sph, ds_pm),
                "rms_pct_ep_sph_1v": rms_frac(ds_ep_1v, ds_pm),
                "rms_pct_ep_zel_2v": rms_frac(ds_ep_zel, ds_pm),
                "rms_pct_ep_zel_1v": rms_frac(ds_ep_zel_1v, ds_pm),
                "rms_pct_bbks_sph": rms_frac(ds_bbks, ds_pm),
            }
            print(f"   {label}_{key}: DE(Rv) sph={mt['Delta_E_at_Rv']:.4f} zel={mt_z['Delta_E_at_Rv']:.4f} (in={dth:.4f}) | RMS(<=1.5Rv) EP+sph+2v={rms_frac(ds_ep_sph,ds_pm):.1f}% (1v={rms_frac(ds_ep_1v,ds_pm):.1f}%) | Zel+2v={rms_frac(ds_ep_zel,ds_pm):.1f}% (1v={rms_frac(ds_ep_zel_1v,ds_pm):.1f}%) | BBKS={rms_frac(ds_bbks,ds_pm):.1f}%")

    # ---------- 5. 2D Projected Slab Voids: LOS Elongation & Same-Projection DeltaSigma(R) ----------
    slab_res = {}
    if pm_fid_slab is not None:
        from scipy.interpolate import RegularGridInterpolator
        rp_e = np.array(pm_fid_slab["rp_edges"])
        rl_e = np.array(pm_fid_slab["rl_edges"])
        rp_m = np.array(pm_fid_slab["rp_mid"])
        rl_m = np.array(pm_fid_slab["rl_mid"])
        d_pm23 = np.array(pm_fid_slab["delta_2d3d_pm"])
        d_pm23_u = np.array(pm_fid_slab["delta_2d3d_pm_unconstr"])
        dchi_eff_128 = pm_fid_slab["Delta_chi_eff"]
        dx_128 = pm_fid_slab["dx"]
        n_sl_128 = pm_fid_slab["n_sl"]

        # Original linear 2D-peak conditional profile evaluated at midpoints and on exact N=128^3 lattice
        d_th23, _ = vt.projected_slab_2d_profile_3d(rp_m[:, None], rl_m[None, :], c_fid, R_v2d=12.0, delta_v2d=pm_fid_slab["mean_d2d"], Delta_chi=50.0, z=0.0, nk_perp=240, nk_par=240, add_curvature=True)
        d_th23_lat = vt.bin_slab_profile_lattice(
            lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], c_fid, 12.0, pm_fid_slab["mean_d2d"], dchi_eff_128, z=0.0, nk_perp=240, nk_par=240, add_curvature=True)[0],
            rp_e, rl_e, dx=dx_128, n_sl=n_sl_128,
        )
        # Nonlinear exact-Jacobian 3D axisymmetric 1LPT for N=128^3 greedy (peak) and unconstrained (1pt)
        _, mt_1lpt_g128, ev_1lpt_g128 = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, c_fid, 12.0, pm_fid_slab["mean_d2d"], dchi_eff_128, z=0.0, add_curvature=True, nk=200, nq=241)
        d_1lpt_g128 = vt.bin_slab_profile_area(ev_1lpt_g128, rp_e, rl_e)
        _, mt_1lpt_u128, ev_1lpt_u128 = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, c_fid, 12.0, pm_fid_slab["mean_d2d_u"], dchi_eff_128, z=0.0, add_curvature=False, nk=200, nq=241)
        d_1lpt_u128 = vt.bin_slab_profile_area(ev_1lpt_u128, rp_e, rl_e)

        def axis_ratio(arr):
            d0 = float(arr[0, 0])
            half = 0.5 * d0
            rl_h = float(np.interp(half, arr[0, :], rl_m))
            rp_h = float(np.interp(half, arr[:, 0], rp_m))
            return rl_h / max(rp_h, 1e-6), rl_h, rp_h

        ar_pm, rl_pm, rp_pm = axis_ratio(d_pm23)
        ar_th, rl_th, rp_th = axis_ratio(d_th23)

        # Identical same-projection DeltaSigma(R) comparison on binned grids (R = 2, 4, ..., 34 h^-1 Mpc)
        R_sl, _, _, ds_pm_g128 = vt.slab_grid_to_deltasigma(d_pm23, rp_e, rl_e, rho_m0)
        _, _, _, ds_lin_mid_g128 = vt.slab_grid_to_deltasigma(d_th23, rp_e, rl_e, rho_m0)
        _, _, _, ds_lin_lat_g128 = vt.slab_grid_to_deltasigma(d_th23_lat, rp_e, rl_e, rho_m0)
        _, _, _, ds_1lpt_g128 = vt.slab_grid_to_deltasigma(d_1lpt_g128, rp_e, rl_e, rho_m0)
        _, _, _, ds_pm_u128 = vt.slab_grid_to_deltasigma(d_pm23_u, rp_e, rl_e, rho_m0)
        _, _, _, ds_1lpt_u128 = vt.slab_grid_to_deltasigma(d_1lpt_u128, rp_e, rl_e, rho_m0)

        m8_30 = (R_sl >= 8.0) & (R_sl <= 30.0)
        def _slab_err_stats(th, pm_v):
            rel = (th / pm_v - 1.0) * 100.0
            return {
                "rel_pct_all": rel.tolist(),
                "rms_8_30_pct": float(np.sqrt(np.mean((rel[m8_30]) ** 2))),
                "min_8_30_pct": float(np.min(rel[m8_30])),
                "max_8_30_pct": float(np.max(rel[m8_30])),
                "rel_at_4_pct": float(rel[np.argmin(np.abs(R_sl - 4.0))]),
                "rel_at_12_pct": float(rel[np.argmin(np.abs(R_sl - 12.0))]),
            }

        # Beyond-thin-lens elongation boost (linear peak profile, for continuity)
        R_ev2 = np.linspace(3.0, 30.0, 12)
        rp_fg = np.linspace(0.0, 45.0, 40)
        rl_fg = np.linspace(0.0, 120.0, 50)
        d_fg = vt.projected_slab_2d_profile_3d(rp_fg[:, None], rl_fg[None, :], c_fid, 12.0, pm_fid_slab["mean_d2d"], 50.0, z=0.0, nk_perp=200, nk_par=200)[0]
        interp_23 = RegularGridInterpolator((rp_fg, rl_fg), d_fg, bounds_error=False, fill_value=0.0)
        def interp_fn(rp_a, rl_a):
            pts = np.stack([np.clip(np.abs(rp_a), 0, 45.0), np.clip(np.abs(rl_a), 0, 120.0)], axis=-1)
            return interp_23(pts)
        _, _, _, ds_slab_exact = vt.beyond_thin_lens_gamma_t(R_ev2, interp_fn, c_fid, 0.48, 0.80, L_los=120.0, n_chi=500)
        interp_iso_1d = lambda r_a: np.interp(r_a, rp_fg, d_fg[:, 0], right=0.0)
        _, _, _, ds_iso_exact = vt.beyond_thin_lens_gamma_t(R_ev2, lambda rp_a, rl_a: interp_iso_1d(np.sqrt(rp_a**2 + rl_a**2)), c_fid, 0.48, 0.80, L_los=120.0, n_chi=500)
        slab_ratio = ds_slab_exact / np.where(np.abs(ds_iso_exact) > 1e-30, ds_iso_exact, 1e-30)

        slab_res = {
            "pm": pm_fid_slab, "d_th23": d_th23.tolist(), "d_th23_lattice": d_th23_lat.tolist(),
            "d_1lpt_g128": d_1lpt_g128.tolist(), "d_1lpt_u128": d_1lpt_u128.tolist(),
            "axis_ratio_pm": ar_pm, "rl_half_pm": rl_pm, "rp_half_pm": rp_pm,
            "axis_ratio_th": ar_th, "rl_half_th": rl_th, "rp_half_th": rp_th,
            "R_edges_slab": R_sl.tolist(),
            "DS_pm_g128": ds_pm_g128.tolist(), "DS_lin_mid_g128": ds_lin_mid_g128.tolist(),
            "DS_lin_lat_g128": ds_lin_lat_g128.tolist(), "DS_1lpt_g128": ds_1lpt_g128.tolist(),
            "DS_pm_u128": ds_pm_u128.tolist(), "DS_1lpt_u128": ds_1lpt_u128.tolist(),
            "err_g128_lin_mid": _slab_err_stats(ds_lin_mid_g128, ds_pm_g128),
            "err_g128_lin_lat": _slab_err_stats(ds_lin_lat_g128, ds_pm_g128),
            "err_g128_1lpt_pk": _slab_err_stats(ds_1lpt_g128, ds_pm_g128),
            "err_u128_1lpt_1pt": _slab_err_stats(ds_1lpt_u128, ds_pm_u128),
            "R_eval": R_ev2.tolist(), "DS_slab_exact": ds_slab_exact.tolist(), "DS_iso_same_transverse": ds_iso_exact.tolist(),
            "slab_over_iso_at_Rv": float(np.interp(12.0, R_ev2, slab_ratio)),
            "slab_over_iso_profile": slab_ratio.tolist(),
        }

        # N=256^3 (dx=1.95 h^-1 Mpc) 2D slab comparison (greedy & unconstrained)
        if pm_256_slab is not None:
            d_g256 = np.array(pm_256_slab["delta_2d3d_pm"])
            d_u256 = np.array(pm_256_slab["delta_2d3d_pm_unconstr"])
            dchi_256 = pm_256_slab["Delta_chi_eff"]
            dm_g256 = pm_256_slab["mean_d2d"]
            dm_u256 = pm_256_slab["mean_d2d_u"]

            d_lin_g256 = vt.bin_slab_profile_area(
                lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], c_fid, 12.0, dm_g256, dchi_256, z=0.0, nk_perp=240, nk_par=240, add_curvature=True)[0],
                rp_e, rl_e,
            )
            d_lin_u256 = vt.bin_slab_profile_area(
                lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], c_fid, 12.0, dm_u256, dchi_256, z=0.0, nk_perp=240, nk_par=240, add_curvature=False)[0],
                rp_e, rl_e,
            )
            _, mt_g256, ev_g256 = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, c_fid, 12.0, dm_g256, dchi_256, z=0.0, add_curvature=True, nk=200, nq=241)
            d_1lpt_g256 = vt.bin_slab_profile_area(ev_g256, rp_e, rl_e)
            _, mt_u256, ev_u256 = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, c_fid, 12.0, dm_u256, dchi_256, z=0.0, add_curvature=False, nk=200, nq=241)
            d_1lpt_u256 = vt.bin_slab_profile_area(ev_u256, rp_e, rl_e)

            _, _, _, ds_pm_g256 = vt.slab_grid_to_deltasigma(d_g256, rp_e, rl_e, rho_m0)
            _, _, _, ds_lin_g256 = vt.slab_grid_to_deltasigma(d_lin_g256, rp_e, rl_e, rho_m0)
            _, _, _, ds_1lpt_g256 = vt.slab_grid_to_deltasigma(d_1lpt_g256, rp_e, rl_e, rho_m0)
            _, _, _, ds_pm_u256 = vt.slab_grid_to_deltasigma(d_u256, rp_e, rl_e, rho_m0)
            _, _, _, ds_lin_u256 = vt.slab_grid_to_deltasigma(d_lin_u256, rp_e, rl_e, rho_m0)
            _, _, _, ds_1lpt_u256 = vt.slab_grid_to_deltasigma(d_1lpt_u256, rp_e, rl_e, rho_m0)

            # Nonlinear 1pt+1LPT elongation boost (z_l=0.48, z_s=0.80)
            d_fg_nl = ev_u256(rp_fg, rl_fg)
            ip_nl = RegularGridInterpolator((rp_fg, rl_fg), d_fg_nl, bounds_error=False, fill_value=0.0)
            def fn_nl(rp_a, rl_a):
                pts = np.stack([np.clip(np.abs(rp_a), 0, 45.0), np.clip(np.abs(rl_a), 0, 120.0)], axis=-1)
                return ip_nl(pts)
            _, _, _, ds_sl_nl = vt.beyond_thin_lens_gamma_t(R_ev2, fn_nl, c_fid, 0.48, 0.80, L_los=120.0, n_chi=500)
            _, _, _, ds_is_nl = vt.beyond_thin_lens_gamma_t(
                R_ev2, lambda rp_a, rl_a: np.interp(np.sqrt(rp_a**2 + rl_a**2), rp_fg, d_fg_nl[:, 0], right=0.0),
                c_fid, 0.48, 0.80, L_los=120.0, n_chi=500,
            )
            nl_ratio = ds_sl_nl / np.where(np.abs(ds_is_nl) > 1e-30, ds_is_nl, 1e-30)

            ar_g256, rl_g256, rp_g256 = axis_ratio(d_g256)
            ar_u256, rl_u256, rp_u256 = axis_ratio(d_u256)
            ar_1lpt_u, rl_1lpt_u, rp_1lpt_u = axis_ratio(d_1lpt_u256)

            slab_res["pm_256"] = pm_256_slab
            slab_res["n256"] = {
                "meta_1lpt_u256": mt_u256, "meta_1lpt_g256": mt_g256,
                "d_1lpt_u256": d_1lpt_u256.tolist(), "d_1lpt_g256": d_1lpt_g256.tolist(),
                "axis_ratio_pm_g256": ar_g256, "rl_half_pm_g256": rl_g256, "rp_half_pm_g256": rp_g256,
                "axis_ratio_pm_u256": ar_u256, "rl_half_pm_u256": rl_u256, "rp_half_pm_u256": rp_u256,
                "axis_ratio_1lpt_u256": ar_1lpt_u, "rl_half_1lpt_u256": rl_1lpt_u, "rp_half_1lpt_u256": rp_1lpt_u,
                "DS_pm_g256": ds_pm_g256.tolist(), "DS_lin_g256": ds_lin_g256.tolist(), "DS_1lpt_g256": ds_1lpt_g256.tolist(),
                "DS_pm_u256": ds_pm_u256.tolist(), "DS_lin_u256": ds_lin_u256.tolist(), "DS_1lpt_u256": ds_1lpt_u256.tolist(),
                "err_g256_lin_pk": _slab_err_stats(ds_lin_g256, ds_pm_g256),
                "err_g256_1lpt_pk": _slab_err_stats(ds_1lpt_g256, ds_pm_g256),
                "err_u256_lin_1pt": _slab_err_stats(ds_lin_u256, ds_pm_u256),
                "err_u256_1lpt_1pt": _slab_err_stats(ds_1lpt_u256, ds_pm_u256),
                "nl_slab_over_iso_at_Rv": float(np.interp(12.0, R_ev2, nl_ratio)),
                "nl_slab_over_iso_profile": nl_ratio.tolist(),
            }
            print(f"   N=256^3 2D slab DS RMS(8..30): Unconstr 1pt+1LPT={slab_res['n256']['err_u256_1lpt_1pt']['rms_8_30_pct']:.2f}% (Lin1pt={slab_res['n256']['err_u256_lin_1pt']['rms_8_30_pct']:.1f}%) | Greedy LinPk={slab_res['n256']['err_g256_lin_pk']['rms_8_30_pct']:.1f}%, 1LPT_pk={slab_res['n256']['err_g256_1lpt_pk']['rms_8_30_pct']:.1f}%")

        print(f"5. 2D slab N=128^3 greedy DS(8..30) LinLat RMS={slab_res['err_g128_lin_lat']['rms_8_30_pct']:.1f}% [{slab_res['err_g128_lin_lat']['min_8_30_pct']:+.1f}%, {slab_res['err_g128_lin_lat']['max_8_30_pct']:+.1f}%] (R=4: {slab_res['err_g128_lin_lat']['rel_at_4_pct']:+.1f}%) | AR PM={ar_pm:.2f} Th={ar_th:.2f}")

    # ---------- 6. Cosmological Derivatives (Om, sigma8, M_nu) & Parameter Bias ----------
    print("6. Computing cosmological derivatives (Om, sigma8, M_nu) & parameter biases...", flush=True)
    R_der = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]) * 18.0
    def ds_at(Om=0.3153, s8=0.8111, Mnu=0.0):
        # Hold primordial A_s fixed when varying M_nu (like Xu+2026 arXiv:2603.09278!)
        if Mnu > 0:
            c_t = cpk.Cosmology(Om=Om, sigma8=s8, M_nu=Mnu)
            c_t._norm = c_fid._norm
        else:
            c_t = cpk.Cosmology(Om=Om, sigma8=s8, M_nu=0.0)
        (rE, dEt, _, _), _, _ = predict_3d_void_profile(c_t, 18.0, -0.5, z=0.0, n_traj=60000, n_steps=40, seed=42)
        _, _, ds = vt.abel_deltasigma_thin(rE, dEt, R_der, c_t.rho_m0_msun_h())
        return ds

    ds0 = ds_at()
    dOm = 0.02
    ds8 = 0.03
    d_Om = (ds_at(Om=0.3153 + dOm) - ds_at(Om=0.3153 - dOm)) / (2.0 * dOm)
    d_s8 = (ds_at(s8=0.8111 + ds8) - ds_at(s8=0.8111 - ds8)) / (2.0 * ds8)
    ds_mnu04 = ds_at(Mnu=0.4)
    d_Mnu = (ds_mnu04 - ds0) / 0.4
    # Relative change for M_nu = 0 -> 0.4 eV (compare to Xu+2026 2603.09278!)
    mnu_rel_pct = (ds_mnu04 / ds0 - 1.0) * 100.0
    # Compute Fisher matrix with illustrative Stage-IV 5% fractional covariance on ds0 (to map thin-lens bias -> delta_Om, delta_sigma8)
    sig_vec = 0.05 * np.abs(ds0)
    J = np.vstack([d_Om / sig_vec, d_s8 / sig_vec])  # (2, nR)
    F = J @ J.T
    cov = np.linalg.inv(F)
    # Parameter bias if thin-lens approximation is used at Rv=50, zl=0.48, zs=0.50 (rel_pct from thin_bench)
    tb50 = [b for b in thin_bench if b["Rv"] == 50.0 and b["z_s"] == 0.50][0]
    bias_vec_thin = np.interp(R_der / 18.0, [0.4, 0.7, 1.0, 1.3], np.array(tb50["rel_pct_at_04_07_10_13"]) / 100.0) * ds0
    dpar_thin = cov @ (J @ (bias_vec_thin / sig_vec))
    # Bias if 2D slab void uses isotropic profile (scaling factor from slab_res)
    dpar_iso = [float("nan"), float("nan")]
    if slab_res:
        f_iso = 1.0 / slab_res["slab_over_iso_at_Rv"] - 1.0
        bias_vec_iso = f_iso * ds0
        dp_i = cov @ (J @ (bias_vec_iso / sig_vec))
        dpar_iso = [float(dp_i[0]), float(dp_i[1])]

    derivs = {
        "R_over_Rv": (R_der / 18.0).tolist(),
        "DS_fid": ds0.tolist(),
        "dDS_dOm": d_Om.tolist(),
        "dDS_dsigma8": d_s8.tolist(),
        "dDS_dMnu_per_eV": d_Mnu.tolist(),
        "Mnu_04_rel_pct": mnu_rel_pct.tolist(),
        "fisher_1sig_5pct_err": {"Om": float(math.sqrt(cov[0, 0])), "sigma8": float(math.sqrt(cov[1, 1]))},
        "bias_thinlens_Rv50_z048_050": {"dOm": float(dpar_thin[0]), "dsigma8": float(dpar_thin[1])},
        "bias_ignoring_2d_alignment": {"dOm": dpar_iso[0], "dsigma8": dpar_iso[1]},
    }
    print(f"   M_nu=0->0.4 eV shift in DS(R/Rv=0.4..1.5): {[round(float(x),2) for x in mnu_rel_pct[:6]]}%")
    print(f"   Thin-lens bias (Rv=50, 0.48->0.50): dOm={dpar_thin[0]:+.4f}, ds8={dpar_thin[1]:+.4f}")

    # Save JSONs & CSVs
    with open(RES / "thin_lens_benchmark.json", "w") as f:
        json.dump(thin_bench, f, indent=2)
    with open(RES / "convergence_tables.json", "w") as f:
        json.dump({"excursion_peak": conv_ep, "n_chi": conv_nchi, "slab_2d_nk": conv_2d, "slab_2d_1lpt": conv_2d_1lpt, "pm": pm_conv}, f, indent=2)
    with open(RES / "theory_vs_pm.json", "w") as f:
        json.dump(theory_vs_pm, f)
    if slab_res:
        with open(RES / "slab_2d_elongation.json", "w") as f:
            json.dump(slab_res, f)
    with open(RES / "cosmo_derivatives_and_bias.json", "w") as f:
        json.dump(derivs, f, indent=2)

    # ---------- 7. Figures ----------
    _make_figs_123(thin_bench, theory_vs_pm, slab_res, derivs, ds0)

    print(f"\nCompleted PC-007003 study in {time.time()-t_all:.1f}s.")


def _make_figs_123(thin_bench, theory_vs_pm, slab_res, derivs, ds0):
    # Fig 1: Theory vs PM 3D profile + DeltaSigma(R) (fiducial & out-of-sample alt cosmology!)
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    for k, col, lab in [("fid_Rv18_d-0.5", "#1f77b4", r"Fid ($\Omega_m=0.315, \sigma_8=0.811$)"), ("alt_Rv18_d-0.5", "#d62728", r"Alt ($\Omega_m=0.250, \sigma_8=0.900$)")]:
        d = theory_vs_pm[k]
        Rv = d["Rv"]
        axes[0].errorbar(np.array(d["r_mid_pm"]) / Rv, d["delta_pm"], yerr=d["delta_pm_se"], fmt="o", ms=3.5, color=col, alpha=0.8, label=f"PM {lab}")
        axes[0].plot(np.array(d["rE_th"]) / Rv, d["dE_th_2v"], "-", lw=2.0, color=col, label=f"EP+Sph+2v {lab}")
        axes[0].plot(np.array(d["rEz_th"]) / Rv, d["dE_th_zel"], "--", lw=1.2, color=col, alpha=0.65, label=f"EP+Zel+2v (consistent)")
        axes[1].plot(np.array(d["R_eval"]) / Rv, d["DS_pm"], "o", ms=5.0, color=col, label=f"PM {lab}")
        axes[1].plot(np.array(d["R_eval"]) / Rv, d["DS_ep_sph_2v"], "-", lw=2.0, color=col, label=f"EP+Sph+2v (RMS {d['rms_pct_ep_sph_2v']:.1f}%)")
        axes[1].plot(np.array(d["R_eval"]) / Rv, d["DS_bbks_sph"], ":", lw=1.5, color=col, alpha=0.8, label=f"BBKS+Sph ({d['rms_pct_bbks_sph']:.1f}%)")
    axes[0].axhline(0.0, color="k", lw=0.7, ls=":")
    axes[0].set_xlim(0, 3.0); axes[0].set_ylim(-1.05, 0.45)
    axes[0].set_xlabel(r"$r / R_v$"); axes[0].set_ylabel(r"$\delta_{\rm vm}(r)$")
    axes[0].set_title(r"3D Spherical Voids ($R_v=18\,h^{-1}\mathrm{Mpc}, \Delta_{\rm th}=-0.5$)")
    axes[0].legend(fontsize=6.8); axes[0].grid(True, alpha=0.25)
    axes[1].axhline(0.0, color="k", lw=0.7, ls=":")
    axes[1].set_xlabel(r"$R / R_v$"); axes[1].set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
    axes[1].set_title(r"Zero-Free-Parameter Lensing vs PM (RMS: $0.4\text{–}1.5\,R_v$)")
    axes[1].legend(fontsize=6.8); axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig1_3d_void_profile_and_deltasigma.png", dpi=180)
    plt.close(fig)

    # Fig 2: Beyond-thin-lens breakdown (2311.14586 App. A) + 2D slab LOS elongation & DeltaSigma(R) validation!
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))
    ax = axes[0, 0]
    for zs, col in [(0.50, "#d62728"), (0.80, "#ff7f0e"), (1.50, "#1f77b4")]:
        sub = [b for b in thin_bench if b["z_s"] == zs]
        ax.plot([b["Rv"] for b in sub], [b["max_abs_rel_pct"] for b in sub], "o-", color=col, lw=1.8, label=f"$z_l=0.48, z_s={zs:.2f}$")
    ax.axhline(5.0, color="k", ls="--", lw=1.0, label="5% threshold (2311.14586)")
    ax.set_yscale("log"); ax.set_xlabel(r"$R_v\,[h^{-1}\mathrm{Mpc}]$"); ax.set_ylabel(r"$\max|\Sigma_c\gamma_t / \Delta\Sigma_{\rm thin} - 1|$ [%]")
    ax.set_title("(a) Beyond-Thin-Lens Breakdown (OCVF App. A)")
    ax.legend(fontsize=8); ax.grid(True, alpha=0.25)

    ax = axes[0, 1]
    if slab_res:
        rp_m = np.array(slab_res["pm"]["rp_mid"])
        rl_m = np.array(slab_res["pm"]["rl_mid"])
        if "n256" in slab_res:
            d_pm_u = np.array(slab_res["pm_256"]["delta_2d3d_pm_unconstr"])
            d_th_u = np.array(slab_res["n256"]["d_1lpt_u256"])
            ax.plot(rl_m, d_pm_u[0, :], "o-", color="#d62728", ms=4, lw=1.7, label=rf"PM $N=256^3$ unconstr $r_\parallel$ (AR={slab_res['n256']['axis_ratio_pm_u256']:.2f})")
            ax.plot(rl_m, d_th_u[0, :], "--", color="#d62728", lw=1.6, label=rf"1pt+1LPT $r_\parallel$ (AR={slab_res['n256']['axis_ratio_1lpt_u256']:.2f})")
            ax.plot(rp_m, d_pm_u[:, 0], "s-", color="#1f77b4", ms=4, lw=1.7, label=r"PM $N=256^3$ unconstr $r_\perp$")
            ax.plot(rp_m, d_th_u[:, 0], "--", color="#1f77b4", lw=1.6, label=r"1pt+1LPT $r_\perp$")
        else:
            d_pm23 = np.array(slab_res["pm"]["delta_2d3d_pm"])
            d_th23 = np.array(slab_res["d_th23"])
            ax.plot(rl_m, d_pm23[0, :], "o-", color="#d62728", lw=1.8, label=r"PM $r_\parallel$ ($r_\perp\approx 1$)")
            ax.plot(rl_m, d_th23[0, :], "--", color="#d62728", lw=1.6, label=r"Theory $r_\parallel$ (AR=" + f"{slab_res['axis_ratio_th']:.2f})")
            ax.plot(rp_m, d_pm23[:, 0], "s-", color="#1f77b4", lw=1.8, label=r"PM $r_\perp$ ($r_\parallel\approx 2$)")
            ax.plot(rp_m, d_th23[:, 0], "--", color="#1f77b4", lw=1.6, label=r"Theory $r_\perp$ (PM AR=" + f"{slab_res['axis_ratio_pm']:.2f})")
        ax.axhline(0.0, color="k", lw=0.7, ls=":")
        ax.set_xlim(0, 60); ax.set_xlabel(r"Separation [$h^{-1}\mathrm{Mpc}$]"); ax.set_ylabel(r"$\delta_{\rm vm}^{\rm (2D)}(r_\perp, r_\parallel)$")
        ax.set_title(r"(b) 2D Slab Void LOS Elongation ($\Delta\chi\approx 50, R_{v,2\rm D}=12$)")
        ax.legend(fontsize=7.4); ax.grid(True, alpha=0.25)

    ax = axes[1, 0]
    if slab_res and "n256" in slab_res:
        R_sl = np.array(slab_res["R_edges_slab"])
        m_p = (R_sl >= 2.0) & (R_sl <= 32.0)
        n2 = slab_res["n256"]
        ax.axvspan(0.0, 8.0, color="#e6e6e6", alpha=0.55, zorder=0)
        ax.axvline(8.0, color="#888888", lw=0.9, ls="--", zorder=1)
        ax.plot(R_sl[m_p], np.array(n2["DS_pm_u256"])[m_p], "ko", ms=4.8, label=r"PM $N=256^3$ unconstr ($\Delta x=1.95$)")
        ax.plot(R_sl[m_p], np.array(n2["DS_1lpt_u256"])[m_p], "-", color="#1f77b4", lw=2.0, label=f"1pt+1LPT (RMS 8–30: {n2['err_u256_1lpt_1pt']['rms_8_30_pct']:.1f}%)")
        ax.plot(R_sl[m_p], np.array(n2["DS_lin_u256"])[m_p], ":", color="#d62728", lw=1.7, label=f"Linear 1pt (RMS 8–30: {n2['err_u256_lin_1pt']['rms_8_30_pct']:.1f}%)")
        ax.axhline(0.0, color="k", lw=0.7, ls=":")
        ax.set_xlim(0.0, 33.5)
        ymin, ymax = ax.get_ylim()
        ax.text(4.0, ymin + 0.08 * (ymax - ymin), "inner\ncore", ha="center", va="bottom", fontsize=7.2, color="#555555")
        ax.set_xlabel(r"$R\,[h^{-1}\mathrm{Mpc}]$"); ax.set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
        ax.set_title(r"(c) 2D Slab $\Delta\Sigma(R)$: Unconstrained (RMS: $R=8\text{–}30$)")
        ax.legend(fontsize=7.6); ax.grid(True, alpha=0.25)

    ax = axes[1, 1]
    if slab_res:
        R_sl = np.array(slab_res["R_edges_slab"])
        m_p = (R_sl >= 2.0) & (R_sl <= 32.0)
        ax.axvspan(0.0, 8.0, color="#e6e6e6", alpha=0.55, zorder=0)
        ax.axvline(8.0, color="#888888", lw=0.9, ls="--", zorder=1)
        ax.plot(R_sl[m_p], np.array(slab_res["DS_pm_g128"])[m_p], "o", ms=4.5, color="#7f7f7f", label=r"PM $N=128^3$ greedy ($\Delta x=3.91$)")
        ax.plot(R_sl[m_p], np.array(slab_res["DS_lin_lat_g128"])[m_p], "--", color="#7f7f7f", lw=1.4, label=f"Lin 2D-peak lat (RMS 8–30: {slab_res['err_g128_lin_lat']['rms_8_30_pct']:.1f}%)")
        if "n256" in slab_res:
            n2 = slab_res["n256"]
            ax.plot(R_sl[m_p], np.array(n2["DS_pm_g256"])[m_p], "ko", ms=4.8, label=r"PM $N=256^3$ greedy ($\Delta x=1.95$)")
            ax.plot(R_sl[m_p], np.array(n2["DS_lin_g256"])[m_p], ":", color="#d62728", lw=1.6, label=f"Lin 2D-peak (RMS 8–30: {n2['err_g256_lin_pk']['rms_8_30_pct']:.1f}%)")
            ax.plot(R_sl[m_p], np.array(n2["DS_1lpt_g256"])[m_p], "-", color="#1f77b4", lw=1.8, label=f"1LPT 2D-peak (RMS 8–30: {n2['err_g256_1lpt_pk']['rms_8_30_pct']:.1f}%)")
        ax.axhline(0.0, color="k", lw=0.7, ls=":")
        ax.set_xlim(0.0, 33.5)
        ymin, ymax = ax.get_ylim()
        ax.text(4.0, ymin + 0.08 * (ymax - ymin), "inner\ncore", ha="center", va="bottom", fontsize=7.2, color="#555555")
        ax.set_xlabel(r"$R\,[h^{-1}\mathrm{Mpc}]$"); ax.set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
        ax.set_title(r"(d) 2D Slab $\Delta\Sigma(R)$: Greedy & Resolution (RMS: $R=8\text{–}30$)")
        ax.legend(fontsize=7.1); ax.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG / "fig2_thinlens_and_2d_elongation.png", dpi=180)
    plt.close(fig)

    # Fig 3: Cosmological derivatives (dDeltaSigma / dOm, ds8, dMnu)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    rr = np.array(derivs["R_over_Rv"])
    axes[0].plot(rr, np.array(derivs["dDS_dOm"]) / np.abs(ds0) * 0.05 * 100, "o-", color="#1f77b4", lw=1.8, label=r"$\Delta\Omega_m = +0.05$")
    axes[0].plot(rr, np.array(derivs["dDS_dsigma8"]) / np.abs(ds0) * 0.05 * 100, "s-", color="#d62728", lw=1.8, label=r"$\Delta\sigma_8 = +0.05$")
    axes[0].plot(rr, derivs["Mnu_04_rel_pct"], "^-", color="#2ca02c", lw=1.8, label=r"$M_\nu: 0\to 0.4\,\mathrm{eV}$ (fixed $A_s$)")
    axes[0].axhline(0.0, color="k", lw=0.7, ls=":")
    axes[0].set_xlabel(r"$R / R_v$"); axes[0].set_ylabel(r"Relative shift in $\Delta\Sigma(R)$ [%]")
    axes[0].set_title(r"Cosmological Sensitivity ($R_v=18\,h^{-1}\mathrm{Mpc}$)")
    axes[0].legend(fontsize=8); axes[0].grid(True, alpha=0.25)

    # Right: 1-void vs 2-void vs Zeldovich ablation on fid_Rv18_d-0.5
    d18 = theory_vs_pm["fid_Rv18_d-0.5"]
    Re = np.array(d18["R_eval"]) / 18.0
    axes[1].plot(Re, d18["DS_pm"], "ko", ms=6, label="PM truth (spherical voids)")
    axes[1].plot(Re, d18["DS_ep_sph_2v"], "-", lw=2.0, color="#1f77b4", label=f"EP+Sph+2v ({d18['rms_pct_ep_sph_2v']:.1f}%)")
    axes[1].plot(Re, d18["DS_ep_sph_1v"], "--", lw=1.6, color="#ff7f0e", label=f"EP+Sph 1v only ({d18['rms_pct_ep_sph_1v']:.1f}%)")
    axes[1].plot(Re, d18["DS_ep_zel_2v"], "-.", lw=1.6, color="#9467bd", label=f"EP+Zel+2v ({d18['rms_pct_ep_zel_2v']:.1f}%)")
    axes[1].plot(Re, d18["DS_bbks_sph"], ":", lw=1.6, color="#d62728", label=f"BBKS+Sph ({d18['rms_pct_bbks_sph']:.1f}%)")
    axes[1].axhline(0.0, color="k", lw=0.7, ls=":")
    axes[1].set_xlabel(r"$R / R_v$"); axes[1].set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
    axes[1].set_title(r"Model-Component Ablation (0 Free Params; RMS $0.4\text{–}1.5\,R_v$)")
    axes[1].legend(fontsize=7.3); axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig3_cosmo_derivs_and_ablation.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
