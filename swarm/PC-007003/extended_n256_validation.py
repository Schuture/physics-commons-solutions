#!/usr/bin/env python3
"""
Extended N=256^3 (dx = 1.95 h^-1 Mpc) multi-geometry 2D slab and 3D validation
for PC-007003 across both fiducial (Om=0.3153, sigma8=0.8111) and out-of-sample
shifted (Om=0.25, sigma8=0.90) cosmologies.

Runs:
  1. 2x N=256^3 L=500 fiducial + 2x N=256^3 L=500 shifted cosmology (2 workers max).
  2. 3D unconstrained (Rv=18, delta<=-0.5) vs 1pt+Sph across both cosmologies,
     plus 3D greedy (Rv=18 d=-0.5, Rv=15 d=-0.7) vs EP+Sph and corrected EP+Zel
     at N=256^3.
  3. Three 2D projected-slab geometries with high statistics (max_per_slice=1000):
       - R_v2d=12, Delta_chi=50, delta_th=-0.35
       - R_v2d=18, Delta_chi=50, delta_th=-0.30
       - R_v2d=12, Delta_chi=100, delta_th=-0.25
     comparing unconstrained 1pt+1LPT vs Linear 1pt (with 2-box SE and axis ratios)
     and greedy stacks across both cosmologies.
  4. Beyond-thin-lens breakdown of elongated 2D slab voids (Delta_chi=50 and 100
     at R_v2d=12, z_l=0.48, z_s=0.50 vs 0.80).

Saves results/extended_n256_validation.json and figures/fig4_multigeom_2d_and_n256.png.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
FIG = ROOT / "figures"
RES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT))

import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm
import run_void_lensing_study as rvs


def _run_cosmo_ensemble(args):
    label, Om, sigma8, seeds, do_3d_greedy = args
    t0 = time.time()
    cosmo = cpk.Cosmology(Om=Om, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=sigma8, M_nu=0.0)
    N, L = 256, 500.0
    dx = L / N
    r_edges = np.linspace(0.0, 56.0, 29)
    rm = 0.5 * (r_edges[:-1] + r_edges[1:])

    rp_e50 = np.linspace(0.0, 36.0, 19); rl_e50 = np.linspace(0.0, 72.0, 19)
    rp_e18 = np.linspace(0.0, 54.0, 19); rl_e18 = np.linspace(0.0, 72.0, 19)
    rp_e100 = np.linspace(0.0, 36.0, 19); rl_e100 = np.linspace(0.0, 126.0, 22)

    kx, ky, kz = pm.k_grid(N, L)
    kr18 = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2) * 18.0
    W18 = np.ones_like(kr18)
    m18 = kr18 > 1e-3
    W18[m18] = 3.0 * (np.sin(kr18[m18]) - kr18[m18] * np.cos(kr18[m18])) / (kr18[m18] ** 3)

    slab_cfgs = {
        "R12_D50": (12.0, 50.0, -0.35, rp_e50, rl_e50),
        "R18_D50": (18.0, 50.0, -0.30, rp_e18, rl_e18),
        "R12_D100": (12.0, 100.0, -0.25, rp_e100, rl_e100),
    }
    res_sl = {
        k: {"u_seeds": [], "g_seeds": [], "g_sum": 0.0, "g_nv": 0, "g_dm": 0.0, "u_sum": 0.0, "u_nv": 0, "u_dm": 0.0, "dchi": 0.0}
        for k in slab_cfgs
    }
    res_3d_u = {"s": np.zeros(len(rm)), "c": np.zeros(len(rm), dtype=np.int64), "dm": [], "seeds": []}
    res_3d_g = {
        (18.0, -0.5): {"s": np.zeros(len(rm)), "c": np.zeros(len(rm), dtype=np.int64), "nv": 0, "dm": 0.0},
        (15.0, -0.7): {"s": np.zeros(len(rm)), "c": np.zeros(len(rm), dtype=np.int64), "nv": 0, "dm": 0.0},
    }

    for sd in seeds:
        delta, dt = pm.run_pm(cosmo, N=N, L=L, z_i=49.0, z_f=0.0, n_steps=25, seed=sd)
        # 3D unconstrained (Rv=18, delta <= -0.5)
        d_sm = np.fft.irfftn(np.fft.rfftn(delta, axes=(0, 1, 2)) * W18, s=(N, N, N), axes=(0, 1, 2))
        cand = np.argwhere(d_sm <= -0.5)
        pick = np.random.default_rng(123 + sd).choice(len(cand), size=min(2000, len(cand)), replace=False)
        c_u = (cand[pick] + 0.5) * dx
        res_3d_u["dm"].append(float(np.mean(d_sm[cand[pick, 0], cand[pick, 1], cand[pick, 2]])))
        su, cu = pm.stack_3d_profile(delta, c_u, L, r_edges)
        res_3d_u["s"] += su; res_3d_u["c"] += cu
        res_3d_u["seeds"].append((su / np.maximum(cu, 1)).tolist())

        if do_3d_greedy:
            for cfg in res_3d_g:
                cen, dv = pm.find_spherical_voids_3d(delta, L, R_v=cfg[0], delta_th=cfg[1])
                ss, cc = pm.stack_3d_profile(delta, cen, L, r_edges)
                res_3d_g[cfg]["s"] += ss; res_3d_g[cfg]["c"] += cc
                res_3d_g[cfg]["nv"] += len(cen); res_3d_g[cfg]["dm"] += float(np.sum(dv))

        for name, (Rv2, dchi, dth2, rpe, rle) in slab_cfgs.items():
            pg, ng, dmg = pm.find_and_stack_slab_voids_2d(delta, L, Rv2, dchi, dth2, rpe, rle)
            pu, nu, dmu, dchi_eff, _ = pm.find_and_stack_slab_unconstrained_2d(
                delta, L, Rv2, dchi, dth2, rpe, rle, max_per_slice=1000, seed=77 + sd
            )
            d = res_sl[name]
            d["g_sum"] = d["g_sum"] + pg * ng; d["g_nv"] += ng; d["g_dm"] += dmg * ng; d["g_seeds"].append(pg.tolist())
            d["u_sum"] = d["u_sum"] + pu * nu; d["u_nv"] += nu; d["u_dm"] += dmu * nu; d["u_seeds"].append(pu.tolist())
            d["dchi"] = float(dchi_eff)
        print(f"  [{label}] seed={sd} finished (PM {dt:.1f}s)", flush=True)

    out = {
        "label": label, "Om": Om, "sigma8": sigma8, "N": N, "L": L, "dx": dx, "seeds": seeds,
        "rm": rm.tolist(),
        "3d_u": {
            "mean_d": float(np.mean(res_3d_u["dm"])),
            "prof": (res_3d_u["s"] / np.maximum(res_3d_u["c"], 1)).tolist(),
            "seeds_prof": res_3d_u["seeds"],
        },
        "slabs": {
            name: {
                "Rv2": slab_cfgs[name][0], "dchi_nom": slab_cfgs[name][1], "dchi_eff": d["dchi"],
                "delta_th2d": slab_cfgs[name][2],
                "rp_edges": slab_cfgs[name][3].tolist(), "rl_edges": slab_cfgs[name][4].tolist(),
                "g_nv": d["g_nv"], "g_dm": d["g_dm"] / d["g_nv"], "g_prof": (d["g_sum"] / d["g_nv"]).tolist(),
                "u_nv": d["u_nv"], "u_dm": d["u_dm"] / d["u_nv"], "u_prof": (d["u_sum"] / d["u_nv"]).tolist(),
                "u_seeds_prof": d["u_seeds"],
            }
            for name, d in res_sl.items()
        },
        "elapsed_s": time.time() - t0,
    }
    if do_3d_greedy:
        out["3d_g"] = {
            f"Rv{int(k[0])}_d{k[1]}": {
                "Rv": k[0], "delta_th": k[1], "n_voids": v["nv"],
                "mean_d": v["dm"] / v["nv"], "prof": (v["s"] / np.maximum(v["c"], 1)).tolist(),
            }
            for k, v in res_3d_g.items()
        }
    return out


def _axis_ratio(arr: np.ndarray, rpm: np.ndarray, rlm: np.ndarray):
    half = 0.5 * float(arr[0, 0])
    rl_h = float(np.interp(half, arr[0, :], rlm))
    rp_h = float(np.interp(half, arr[:, 0], rpm))
    return rl_h / max(rp_h, 1e-6), rl_h, rp_h


def make_fig4(results: dict):
    """Generate Fig. 4 with explicit evaluation-band ranges and inner-core shading."""
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8))
    panel_specs = [
        (axes[0, 0], "R12_D50", r"(a) 2D Slab $R_{v,2\rm D}=12, \Delta\chi\approx 51$ (RMS: $R=8\text{–}30$)"),
        (axes[0, 1], "R18_D50", r"(b) 2D Slab $R_{v,2\rm D}=18, \Delta\chi\approx 51$ (RMS: $R=12\text{–}45$)"),
        (axes[1, 0], "R12_D100", r"(c) 2D Slab $R_{v,2\rm D}=12, \Delta\chi\approx 100$ (RMS: $R=8\text{–}30$)"),
    ]
    for ax, name, title in panel_specs:
        sv_ref = results["cosmo_runs"]["fid"]["slabs"][name]
        lo_ev, hi_ev = sv_ref["eval_mask_R_range"]
        ax.axvspan(0.0, lo_ev, color="#e6e6e6", alpha=0.55, zorder=0)
        ax.axvline(lo_ev, color="#888888", lw=0.9, ls="--", zorder=1)
        for lbl, col, lab in [("fid", "#1f77b4", "Fid"), ("alt", "#d62728", "Alt")]:
            sv = results["cosmo_runs"][lbl]["slabs"][name]
            R_sl = np.array(sv["R_edges_slab"])
            m_p = R_sl <= hi_ev + 0.1
            ax.errorbar(R_sl[m_p], np.array(sv["DS_pm_u"])[m_p], yerr=np.array(sv["DS_pm_u_se"])[m_p],
                        fmt="o", ms=4.3, color=col, alpha=0.85, label=f"PM {lab} $N=256^3$")
            ax.plot(R_sl[m_p], np.array(sv["DS_1lpt_u"])[m_p], "-", lw=1.9, color=col,
                    label=f"1pt+1LPT {lab} ({sv['unconstr_1lpt_rms_pct']:.1f}%)")
            ax.plot(R_sl[m_p], np.array(sv["DS_lin_u"])[m_p], ":", lw=1.3, color=col, alpha=0.75,
                    label=f"Lin 1pt {lab} ({sv['unconstr_lin_rms_pct']:.1f}%)")
        ax.axhline(0.0, color="k", lw=0.7, ls=":")
        ax.set_xlim(0.0, hi_ev + 1.5)
        ymin, ymax = ax.get_ylim()
        ax.text(0.5 * lo_ev, ymin + 0.08 * (ymax - ymin), "inner\ncore", ha="center", va="bottom",
                fontsize=7.2, color="#555555")
        ax.set_xlabel(r"$R\,[h^{-1}\mathrm{Mpc}]$"); ax.set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
        ax.set_title(title, fontsize=10.2); ax.legend(fontsize=6.7, ncol=2); ax.grid(True, alpha=0.25)

    ax = axes[1, 1]
    for lbl, col, lab in [("fid", "#1f77b4", "Fid"), ("alt", "#d62728", "Alt")]:
        u3 = results["cosmo_runs"][lbl]["unconstr_3d"]
        Re = np.array(u3["R_eval"]) / 18.0
        ax.plot(Re, u3["DS_pm"], "o", ms=5.0, color=col, label=f"PM 3D unconstr {lab} ($N=256^3$)")
        ax.plot(Re, u3["DS_1pt_sph"], "-", lw=2.0, color=col, label=f"1pt+Sph {lab} ({u3['rms_1pt_sph_le15_pct']:.1f}%)")
        ax.plot(Re, u3["DS_1pt_zel"], "--", lw=1.3, color=col, alpha=0.7, label=f"1pt+Zel {lab} ({u3['rms_1pt_zel_le15_pct']:.1f}%)")
    g18 = results["cosmo_runs"]["fid"]["greedy_3d"]["Rv18_d-0.5"]
    Re_g = np.array(g18["R_eval"]) / 18.0
    ax.plot(Re_g, g18["DS_pm"], "ks", ms=4.5, label=r"PM 3D greedy Fid ($N=256^3$)")
    ax.plot(Re_g, g18["DS_ep_sph_2v"], "k:", lw=1.6, label=f"EP+Sph+2v ({g18['rms_ep_sph_2v_pct']:.1f}%)")
    ax.axhline(0.0, color="k", lw=0.7, ls=":")
    ax.set_xlabel(r"$R / R_v$"); ax.set_ylabel(r"$\Delta\Sigma(R)\,[h\,M_\odot\,\mathrm{Mpc}^{-2}]$")
    ax.set_title(r"(d) $N=256^3$ 3D Unconstrained vs Greedy (RMS: $0.4\text{–}1.5\,R_v$)", fontsize=10.2)
    ax.legend(fontsize=6.7); ax.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG / "fig4_multigeom_2d_and_n256.png", dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replot-only", action="store_true", help="Regenerate Fig. 4 from saved results/extended_n256_validation.json")
    args = ap.parse_args()
    if args.replot_only:
        results = json.load(open(RES / "extended_n256_validation.json"))
        make_fig4(results)
        print("Regenerated figures/fig4_multigeom_2d_and_n256.png from saved JSON.")
        return

    t_all = time.time()
    print("Running 2x N=256^3 Fiducial & 2x N=256^3 Shifted Cosmology in parallel (2 workers)...", flush=True)
    jobs = [
        ("fid", 0.3153, 0.8111, [100, 101], True),
        ("alt", 0.25, 0.90, [200, 201], False),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        raw_fid, raw_alt = list(ex.map(_run_cosmo_ensemble, jobs))

    c_fid = cpk.Cosmology(Om=0.3153, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.8111, M_nu=0.0)
    c_alt = cpk.Cosmology(Om=0.25, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.90, M_nu=0.0)

    results = {"cosmo_runs": {}, "slab_beyond_thin_lens": {}}

    for raw, cos in [(raw_fid, c_fid), (raw_alt, c_alt)]:
        lbl = raw["label"]
        rho = cos.rho_m0_msun_h()
        rm = np.array(raw["rm"])

        # --- 3D unconstrained ---
        R_ev18 = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]) * 18.0
        m18 = R_ev18 <= 1.55 * 18.0
        _, _, ds_3u = vt.abel_deltasigma_thin(rm, np.array(raw["3d_u"]["prof"]), R_ev18, rho)
        md = raw["3d_u"]["mean_d"]
        RL = 18.0 * ((1.0 + md) ** (1.0 / 3.0))
        dvL_s = vt.invert_delta_E_to_delta_L(md, Om0=cos.Om, z=0.0, mode="spherical")
        dvL_z = vt.invert_delta_E_to_delta_L(md, Om0=cos.Om, z=0.0, mode="zeldovich")
        rL = np.geomspace(0.5, 95.0, 180)
        dL1s = dvL_s * cos.xi_cross_W(rL, RL, 0.0, "tophat") / cos.sigma_j_sq(RL, 0, 0.0, "tophat")
        dL1z = dvL_z * cos.xi_cross_W(rL, RL, 0.0, "tophat") / cos.sigma_j_sq(RL, 0, 0.0, "tophat")
        rE1s, dE1s, _ = vt.map_lagrangian_to_eulerian_profile(rL, dL1s, Om0=cos.Om, z=0.0, mode="spherical")
        rE1z, dE1z, _ = vt.map_lagrangian_to_eulerian_profile(rL, dL1z, Om0=cos.Om, z=0.0, mode="zeldovich")
        _, _, ds_1s = vt.abel_deltasigma_thin(rE1s, dE1s, R_ev18, rho)
        _, _, ds_1z = vt.abel_deltasigma_thin(rE1z, dE1z, R_ev18, rho)
        rf = lambda a, b, mask: float(np.sqrt(np.mean(((a[mask] - b[mask]) / np.abs(b[mask])) ** 2)) * 100.0)

        out_c = {
            "Om": cos.Om, "sigma8": cos.sigma8_target, "N": 256, "L": 500.0, "seeds": raw["seeds"],
            "unconstr_3d": {
                "mean_d": md, "R_eval": R_ev18.tolist(),
                "DS_pm": ds_3u.tolist(), "DS_1pt_sph": ds_1s.tolist(), "DS_1pt_zel": ds_1z.tolist(),
                "rms_1pt_sph_le15_pct": rf(ds_1s, ds_3u, m18), "rms_1pt_sph_le25_pct": rf(ds_1s, ds_3u, slice(None)),
                "rms_1pt_zel_le15_pct": rf(ds_1z, ds_3u, m18), "rms_1pt_zel_le25_pct": rf(ds_1z, ds_3u, slice(None)),
            },
            "slabs": {},
        }
        print(f"[{lbl}] 3D unconstr N=256 (mean_d={md:.4f}): 1pt+Sph={out_c['unconstr_3d']['rms_1pt_sph_le15_pct']:.2f}% (<=2.5Rv: {out_c['unconstr_3d']['rms_1pt_sph_le25_pct']:.2f}%) | 1pt+Zel={out_c['unconstr_3d']['rms_1pt_zel_le15_pct']:.2f}%")

        # --- 3D greedy at N=256^3 (fiducial) ---
        if "3d_g" in raw:
            out_c["greedy_3d"] = {}
            for key, gv in raw["3d_g"].items():
                Rv = gv["Rv"]; mdg = gv["mean_d"]
                R_ev = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]) * Rv
                mi = R_ev <= 1.55 * Rv
                _, _, ds_pm = vt.abel_deltasigma_thin(rm, np.array(gv["prof"]), R_ev, rho)
                (rEs, dEs2, dEs1, _), _, mts = rvs.predict_3d_void_profile(cos, Rv, mdg, mode="spherical", include_2void=True)
                (rEz, dEz2, dEz1, _), _, mtz = rvs.predict_3d_void_profile(cos, Rv, mdg, mode="zeldovich", include_2void=True)
                _, _, ds_s2 = vt.abel_deltasigma_thin(rEs, dEs2, R_ev, rho)
                _, _, ds_s1 = vt.abel_deltasigma_thin(rEs, dEs1, R_ev, rho)
                _, _, ds_z2 = vt.abel_deltasigma_thin(rEz, dEz2, R_ev, rho)
                _, _, ds_z1 = vt.abel_deltasigma_thin(rEz, dEz1, R_ev, rho)
                out_c["greedy_3d"][key] = {
                    "Rv": Rv, "n_voids": gv["n_voids"], "mean_d": mdg,
                    "Delta_E_at_Rv_sph": mts["Delta_E_at_Rv"], "Delta_E_at_Rv_zel": mtz["Delta_E_at_Rv"],
                    "R_eval": R_ev.tolist(), "DS_pm": ds_pm.tolist(),
                    "DS_ep_sph_2v": ds_s2.tolist(), "DS_ep_sph_1v": ds_s1.tolist(),
                    "DS_ep_zel_2v": ds_z2.tolist(), "DS_ep_zel_1v": ds_z1.tolist(),
                    "rms_ep_sph_2v_pct": rf(ds_s2, ds_pm, mi), "rms_ep_sph_1v_pct": rf(ds_s1, ds_pm, mi),
                    "rms_ep_zel_2v_pct": rf(ds_z2, ds_pm, mi), "rms_ep_zel_1v_pct": rf(ds_z1, ds_pm, mi),
                }
                print(f"[{lbl}] 3D greedy N=256 {key} (n={gv['n_voids']}, d={mdg:.4f}): EP+Sph2v={rf(ds_s2,ds_pm,mi):.2f}% (1v={rf(ds_s1,ds_pm,mi):.2f}%) | EP+Zel2v={rf(ds_z2,ds_pm,mi):.2f}% (1v={rf(ds_z1,ds_pm,mi):.2f}%)")

        # --- Multi-geometry 2D slabs ---
        for name, sv in raw["slabs"].items():
            Rv2 = sv["Rv2"]; dchi = sv["dchi_eff"]
            rpe = np.array(sv["rp_edges"]); rle = np.array(sv["rl_edges"])
            rpm = 0.5 * (rpe[:-1] + rpe[1:]); rlm = 0.5 * (rle[:-1] + rle[1:])
            pu = np.array(sv["u_prof"]); pg = np.array(sv["g_prof"])
            dmu = sv["u_dm"]; dmg = sv["g_dm"]

            _, mt_u, ev_u = vt.projected_slab_2d_1lpt_profile_3d(rpm, rlm, cos, Rv2, dmu, dchi, z=0.0, add_curvature=False, nk=200, nq=241)
            g_u_th = vt.bin_slab_profile_area(ev_u, rpe, rle)
            g_u_lin = vt.bin_slab_profile_area(
                lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], cos, Rv2, dmu, dchi, z=0.0, nk_perp=240, nk_par=240, add_curvature=False)[0],
                rpe, rle,
            )
            _, mt_g, ev_g = vt.projected_slab_2d_1lpt_profile_3d(rpm, rlm, cos, Rv2, dmg, dchi, z=0.0, add_curvature=True, nk=200, nq=241)
            g_g_th = vt.bin_slab_profile_area(ev_g, rpe, rle)
            g_g_lin = vt.bin_slab_profile_area(
                lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], cos, Rv2, dmg, dchi, z=0.0, nk_perp=240, nk_par=240, add_curvature=True)[0],
                rpe, rle,
            )

            R_sl, _, _, ds_pm_u = vt.slab_grid_to_deltasigma(pu, rpe, rle, rho)
            _, _, _, ds_1lpt_u = vt.slab_grid_to_deltasigma(g_u_th, rpe, rle, rho)
            _, _, _, ds_lin_u = vt.slab_grid_to_deltasigma(g_u_lin, rpe, rle, rho)
            _, _, _, ds_pm_g = vt.slab_grid_to_deltasigma(pg, rpe, rle, rho)
            _, _, _, ds_1lpt_g = vt.slab_grid_to_deltasigma(g_g_th, rpe, rle, rho)
            _, _, _, ds_lin_g = vt.slab_grid_to_deltasigma(g_g_lin, rpe, rle, rho)

            _, _, _, ds_s0 = vt.slab_grid_to_deltasigma(np.array(sv["u_seeds_prof"][0]), rpe, rle, rho)
            _, _, _, ds_s1 = vt.slab_grid_to_deltasigma(np.array(sv["u_seeds_prof"][1]), rpe, rle, rho)
            ds_u_se = 0.5 * np.abs(ds_s0 - ds_s1)

            # Standard evaluation band: R in [0.65 R_v2d, 2.55 R_v2d] (8-30 for Rv=12; 12-45 for Rv=18)
            m_r = (R_sl >= 0.65 * Rv2) & (R_sl <= 2.55 * Rv2)
            rel_u = (ds_1lpt_u / ds_pm_u - 1.0) * 100.0
            rel_ul = (ds_lin_u / ds_pm_u - 1.0) * 100.0
            rel_g = (ds_1lpt_g / ds_pm_g - 1.0) * 100.0
            rel_gl = (ds_lin_g / ds_pm_g - 1.0) * 100.0

            ar_pm_u = _axis_ratio(pu, rpm, rlm)
            ar_th_u = _axis_ratio(g_u_th, rpm, rlm)
            ar_pm_g = _axis_ratio(pg, rpm, rlm)

            out_c["slabs"][name] = {
                "Rv2": Rv2, "dchi_nom": sv["dchi_nom"], "dchi_eff": dchi, "delta_th2d": sv["delta_th2d"],
                "u_nv": sv["u_nv"], "u_dm": dmu, "g_nv": sv["g_nv"], "g_dm": dmg,
                "R_edges_slab": R_sl.tolist(), "eval_mask_R_range": [float(R_sl[m_r][0]), float(R_sl[m_r][-1])],
                "DS_pm_u": ds_pm_u.tolist(), "DS_pm_u_se": ds_u_se.tolist(),
                "DS_1lpt_u": ds_1lpt_u.tolist(), "DS_lin_u": ds_lin_u.tolist(),
                "DS_pm_g": ds_pm_g.tolist(), "DS_1lpt_g": ds_1lpt_g.tolist(), "DS_lin_g": ds_lin_g.tolist(),
                "unconstr_1lpt_rms_pct": float(np.sqrt(np.mean(rel_u[m_r] ** 2))),
                "unconstr_1lpt_range_pct": [float(np.min(rel_u[m_r])), float(np.max(rel_u[m_r]))],
                "unconstr_lin_rms_pct": float(np.sqrt(np.mean(rel_ul[m_r] ** 2))),
                "unconstr_box_se_mean_pct": float(np.mean(ds_u_se[m_r] / np.abs(ds_pm_u[m_r])) * 100.0),
                "greedy_1lpt_rms_pct": float(np.sqrt(np.mean(rel_g[m_r] ** 2))),
                "greedy_lin_rms_pct": float(np.sqrt(np.mean(rel_gl[m_r] ** 2))),
                "ar_pm_u": ar_pm_u[0], "rl_pm_u": ar_pm_u[1], "rp_pm_u": ar_pm_u[2],
                "ar_1lpt_u": ar_th_u[0], "rl_1lpt_u": ar_th_u[1], "rp_1lpt_u": ar_th_u[2],
                "ar_pm_g": ar_pm_g[0],
                "meta_1lpt_u": mt_u,
            }
            print(f"[{lbl}] Slab {name:8s} (d={dmu:.4f}): unconstr 1pt+1LPT={out_c['slabs'][name]['unconstr_1lpt_rms_pct']:.2f}% (SE~{out_c['slabs'][name]['unconstr_box_se_mean_pct']:.1f}%) vs Lin1pt={out_c['slabs'][name]['unconstr_lin_rms_pct']:.1f}% | AR PM={ar_pm_u[0]:.2f} vs Th={ar_th_u[0]:.2f} | greedy LinPk={out_c['slabs'][name]['greedy_lin_rms_pct']:.1f}% 1LPT={out_c['slabs'][name]['greedy_1lpt_rms_pct']:.1f}%")

        results["cosmo_runs"][lbl] = out_c

    # --- Beyond-thin-lens breakdown of elongated 2D slab voids (Delta_chi=50 & 100 at R_v2d=12) ---
    print("Computing beyond-thin-lens breakdown for elongated 2D slab voids (Delta_chi=50 & 100)...", flush=True)
    R_q = np.array([6.0, 12.0, 18.0, 24.0, 30.0])
    for name in ["R12_D50", "R12_D100"]:
        sv_f = results["cosmo_runs"]["fid"]["slabs"][name]
        dchi = sv_f["dchi_eff"]; dm = sv_f["u_dm"]
        L_los_max = 160.0 if name == "R12_D100" else 130.0
        _, _, ev = vt.projected_slab_2d_1lpt_profile_3d(np.array([0.0]), np.array([0.0]), c_fid, 12.0, dm, dchi, z=0.0, add_curvature=False, nk=200, nq=241)
        rp_fg = np.linspace(0.0, 50.0, 51)
        rl_fg = np.linspace(0.0, L_los_max, 81)
        d_fg = ev(rp_fg, rl_fg)
        ip = RegularGridInterpolator((rp_fg, rl_fg), d_fg, bounds_error=False, fill_value=0.0)
        def fn(rpa, rla, _ip=ip, _lm=L_los_max):
            m = (np.abs(rpa) <= 50.0) & (np.abs(rla) <= _lm)
            out = np.zeros_like(rpa, dtype=float)
            pts = np.stack([np.clip(np.abs(rpa), 0.0, 50.0), np.clip(np.abs(rla), 0.0, _lm)], axis=-1)
            out[m] = _ip(pts[m])
            return out
        sig_fg = 2.0 * c_fid.rho_m0_msun_h() * np.trapezoid(d_fg, rl_fg, axis=1)
        cum = np.concatenate([[0.0], cumulative_trapezoid(rp_fg * sig_fg, rp_fg)])
        sbar_fg = np.where(rp_fg > 0, 2.0 * cum / np.maximum(rp_fg**2, 1e-30), sig_fg)
        ds_thin = np.interp(R_q, rp_fg, sbar_fg - sig_fg)
        btl_out = {"dchi_eff": dchi, "mean_d2d": dm, "R_eval": R_q.tolist(), "DS_thin": ds_thin.tolist()}
        for zs in [0.50, 0.80]:
            _, _, _, ds_ex = vt.beyond_thin_lens_gamma_t(R_q, fn, c_fid, 0.48, zs, L_los=L_los_max, n_chi=700)
            rel = (ds_ex / ds_thin - 1.0) * 100.0
            btl_out[f"zs_{zs:.2f}"] = {"DS_exact": ds_ex.tolist(), "rel_pct": rel.tolist(), "rel_at_12_pct": float(rel[1])}
            print(f"  Slab BTL {name} (z_l=0.48, z_s={zs:.2f}): rel(R=6..30)={[round(float(x),2) for x in rel]}%")
        results["slab_beyond_thin_lens"][name] = btl_out

    with open(RES / "extended_n256_validation.json", "w") as f:
        json.dump(results, f, indent=2)

    make_fig4(results)
    print(f"Extended N=256^3 validation complete in {time.time()-t_all:.1f}s.")


if __name__ == "__main__":
    main()
