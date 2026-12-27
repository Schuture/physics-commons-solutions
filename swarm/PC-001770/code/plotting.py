"""Publication-quality diagnostic figures for PC-001770."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import distance_transform_edt

from cosmology_eor import EoRSimulator
from instrument_summaries import InstrumentConfig, InterferometerModel
from targets_topology import TARGET_NAMES

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

NICE_TARGET = {
    "edt_mean": r"$\mu_d$ [cMpc]",
    "edt_std": r"$\sigma_d$ [cMpc]",
    "edt_p_gt4p5": r"$P(d > 4.5\,{\rm cMpc})$",
    "edt_q75": r"$q_{75}(d)$ [cMpc]",
    "edt_q90": r"$q_{90}(d)$ [cMpc]",
    "edt_q95": r"$q_{95}(d)$ [cMpc]",
    "log_b0": r"$\ln(1 + b_0)$",
    "log_b1": r"$\ln(1 + b_1)$",
}


def make_fig1_lightcone_and_wedge(out_path: Path) -> None:
    sim = EoRSimulator(n_grid=64, box_len=192.0, z_center=7.5)
    rng = np.random.default_rng(31415)
    params = {"zeta": 35.0, "t_vir": 5.0e4, "r_mfp": 30.0}
    lc = sim.generate_lightcone(rng, params, generator="A", n_nodes=4)
    xh = lc["x_hii"]
    tb = lc["t_b"]
    mask = xh > 0.5
    edt = distance_transform_edt(mask, sampling=(sim.dx,) * 3)
    inst_mod = InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="moderate", t_int_hours=1000.0))
    inst_hor = InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="horizon", t_int_hours=1000.0))
    obs_mod_r, obs_mod_k = inst_mod.observe(tb, np.random.default_rng(11))
    obs_mod_w = np.fft.irfftn(obs_mod_k * inst_mod.wiener_k, s=(64, 64, 64), axes=(0, 1, 2))
    obs_hor_r, obs_hor_k = inst_hor.observe(tb, np.random.default_rng(11))
    obs_hor_w = np.fft.irfftn(obs_hor_k * inst_hor.wiener_k, s=(64, 64, 64), axes=(0, 1, 2))

    sl = 32  # x-slice showing transverse y vs LOS z (redshift evolution)
    ext = [sim.z_min, sim.z_max, 0, sim.box_len]
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.6))

    im0 = axes[0, 0].imshow(xh[sl].T, origin="lower", aspect="auto", extent=ext, cmap="RdYlBu_r", vmin=0, vmax=1)
    axes[0, 0].set_title(r"True $x_{\rm HII}$ lightcone slice ($y$--$z$)")
    axes[0, 0].set_ylabel(r"$y$ [cMpc]")
    fig.colorbar(im0, ax=axes[0, 0], fraction=0.046)

    im1 = axes[0, 1].imshow(edt[sl].T, origin="lower", aspect="auto", extent=ext, cmap="viridis")
    axes[0, 1].set_title(r"Exact 3D EDT $d(\mathbf{r})$ inside $x_{\rm HII} > 1/2$")
    fig.colorbar(im1, ax=axes[0, 1], fraction=0.046, label="cMpc")

    im2 = axes[0, 2].imshow(tb[sl].T, origin="lower", aspect="auto", extent=ext, cmap="inferno")
    axes[0, 2].set_title(r"True $\delta T_b$ [mK] ($T_S \gg T_{\rm CMB}$, +RSD)")
    fig.colorbar(im2, ax=axes[0, 2], fraction=0.046, label="mK")

    vmax_m = max(1.0, float(np.quantile(np.abs(obs_mod_w[sl]), 0.99)))
    im3 = axes[1, 0].imshow(obs_mod_w[sl].T, origin="lower", aspect="auto", extent=ext, cmap="coolwarm", vmin=-vmax_m, vmax=vmax_m)
    axes[1, 0].set_title(r"Observed + Wiener (moderate wedge, 1000 h)")
    axes[1, 0].set_xlabel("Redshift $z$")
    axes[1, 0].set_ylabel(r"$y$ [cMpc]")
    fig.colorbar(im3, ax=axes[1, 0], fraction=0.046, label="mK")

    vmax_h = max(0.2, float(np.quantile(np.abs(obs_hor_w[sl]), 0.99)))
    im4 = axes[1, 1].imshow(obs_hor_w[sl].T, origin="lower", aspect="auto", extent=ext, cmap="coolwarm", vmin=-vmax_h, vmax=vmax_h)
    axes[1, 1].set_title(r"Observed + Wiener (horizon wedge, 1000 h)")
    axes[1, 1].set_xlabel("Redshift $z$")
    fig.colorbar(im4, ax=axes[1, 1], fraction=0.046, label="mK")

    # Cylindrical Fourier plane showing both wedge boundaries
    kp = np.linspace(0, 0.85, 200)
    axes[1, 2].fill_between(kp, 0, inst_mod.wedge_m * kp + inst_mod.wedge_b, color="#f4a261", alpha=0.45, label=f"Moderate ($m={inst_mod.wedge_m:.2f}$, {100*inst_mod.surviving_frac:.1f}% survive)")
    axes[1, 2].fill_between(kp, inst_mod.wedge_m * kp + inst_mod.wedge_b, np.minimum(1.1, inst_hor.wedge_m * kp + inst_hor.wedge_b), color="#e76f51", alpha=0.35, label=f"Horizon ($m={inst_hor.wedge_m:.2f}$, {100*inst_hor.surviving_frac:.1f}% survive)")
    axes[1, 2].plot(kp, inst_mod.wedge_m * kp + inst_mod.wedge_b, color="#d66a00", lw=1.8)
    axes[1, 2].plot(kp, inst_hor.wedge_m * kp + inst_hor.wedge_b, color="#9e2a2b", lw=1.8, ls="--")
    axes[1, 2].axvline(inst_mod.k_perp_max, color="k", ls=":", lw=1.2, label=r"$B_{\max}=2$ km")
    axes[1, 2].set_xlim(0, 0.85)
    axes[1, 2].set_ylim(0, 1.08)
    axes[1, 2].set_xlabel(r"$k_\perp$ [cMpc$^{-1}$]")
    axes[1, 2].set_ylabel(r"$|k_\parallel|$ [cMpc$^{-1}$]")
    axes[1, 2].set_title(r"Matched EoR window $W(\mathbf{k})=1$")
    axes[1, 2].legend(loc="upper right", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def make_fig2_targets_vs_fion(gen_data: Dict[str, Dict[str, np.ndarray]], out_path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
    styles = {
        "A": ("#1f77b4", "o", 0.35, 14, "Gen A (excursion-set)"),
        "B1": ("#d62728", "^", 0.55, 22, "Gen B1 (inhom. recomb., OOD)"),
        "B2": ("#2ca02c", "s", 0.55, 20, "Gen B2 (halo spheres, OOD)"),
    }
    panels = [(0, "edt_mean"), (4, "edt_q90"), (6, "log_b0"), (7, "log_b1")]
    for ax, (idx, key) in zip(axes.ravel(), panels):
        for gname, (col, mk, al, sz, lbl) in styles.items():
            if gname not in gen_data:
                continue
            d = gen_data[gname]
            ax.scatter(d["f_ion"], d["Y"][:, idx], c=col, marker=mk, alpha=al, s=sz, label=lbl, edgecolors="none")
        ax.set_xlabel(r"Ionized mask fraction $f_{\rm ion} = \langle x_{\rm HII} > 1/2 \rangle$")
        ax.set_ylabel(NICE_TARGET[key])
        ax.grid(alpha=0.25)
    axes[0, 0].legend(loc="upper left", markerscale=1.4)
    fig.suptitle(r"Target diversity across Generators A, B1, and B2 ($N=64^3, L=192$ cMpc, $z_c=7.5$)", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def make_fig3_ablation_comparison(results_by_regime: Dict[str, Dict[str, dict]], out_path: Path, core4_by_regime: Dict[str, Dict[str, dict]] | None = None) -> None:
    order_l = ["PS1D", "PS2D", "PS2Dz", "PS_all", "MF", "BandWST", "PS1D+MF", "PS2D+MF", "PS_all+MF", "PS_all+MNG"]
    order_r = ["PS1D", "PS2D", "PS2Dz", "PS_all", "MF", "PS1D+MF", "PS2D+MF", "PS_all+MF", "PS1D+MNG", "PS_all+MNG"]
    regimes = [r for r in ["none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"] if r in results_by_regime]
    labels_reg = {
        "none_1000h": "No wedge, 1000 h",
        "moderate_1000h": "Moderate wedge, 1000 h",
        "horizon_1000h": "Horizon wedge, 1000 h",
        "moderate_100h": "Moderate wedge, 100 h",
    }
    colors = ["#2a9d8f", "#264653", "#e76f51", "#8d99ae"]
    w = 0.20

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 4.9))
    xl = np.arange(len(order_l))
    xr = np.arange(len(order_r))
    for ir, reg in enumerate(regimes):
        off = (ir - 0.5 * (len(regimes) - 1)) * w
        nrmse_vals = [results_by_regime[reg][k]["test_raw"]["mean_nrmse"] if k in results_by_regime[reg] else np.nan for k in order_l]
        axes[0].bar(xl + off, nrmse_vals, width=w, color=colors[ir], label=labels_reg[reg], alpha=0.92)
        src = core4_by_regime[reg] if (core4_by_regime and reg in core4_by_regime) else results_by_regime[reg]
        ncrps_vals = [src[k]["test_raw"]["mean_ncrps"] if k in src else np.nan for k in order_r]
        axes[1].bar(xr + off, ncrps_vals, width=w, color=colors[ir], label=labels_reg[reg], alpha=0.92)

    axes[0].set_ylabel(r"8D Mean nRMSE ($\overline{\mathrm{RMSE}/\sigma_y}$)")
    axes[0].set_title("8D targets: held-out accuracy (lower is better)")
    axes[0].set_xticks(xl)
    axes[0].set_xticklabels(order_l, rotation=36, ha="right")
    axes[1].set_ylabel("4D core mean nCRPS (proper score)")
    axes[1].set_title(r"4D core ($\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1)$): nCRPS")
    axes[1].set_xticks(xr)
    axes[1].set_xticklabels(order_r, rotation=36, ha="right")
    for ax in axes:
        ax.grid(axis="y", alpha=0.25)
    axes[0].legend(fontsize=8.0)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def make_fig4_pred_vs_true(
    Y_true: np.ndarray,
    ps_metrics: dict,
    mng_metrics: dict,
    title_suffix: str,
    out_path: Path,
    ps_label: str = "PS_all",
    ng_label: str = "PS_all+MNG",
) -> None:
    cols = [(0, "edt_mean"), (4, "edt_q90"), (6, "log_b0"), (7, "log_b1")]
    fig, axes = plt.subplots(2, 4, figsize=(14.4, 7.0))
    for r_idx, (lbl, met, col) in enumerate([(ps_label, ps_metrics, "#457b9d"), (ng_label, mng_metrics, "#d62728")]):
        mu = met["pred_mean"]
        sg = met["pred_sig68"]
        for c_idx, (ti, tkey) in enumerate(cols):
            ax = axes[r_idx, c_idx]
            yt = Y_true[:, ti]
            lo, hi = float(min(yt.min(), mu[:, ti].min())), float(max(yt.max(), mu[:, ti].max()))
            pad = 0.05 * (hi - lo + 1e-6)
            ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], "k--", lw=1.0, alpha=0.7)
            # Subsample error bars slightly for clarity if many points
            step = max(1, len(yt) // 160)
            ax.errorbar(yt[::step], mu[::step, ti], yerr=sg[::step, ti], fmt="o", ms=2.8, elinewidth=0.55, alpha=0.45, color=col)
            rmse = met["rmse"][ti]
            r2 = met["r2"][ti]
            cov68 = met["coverage"]["0.68"][ti]
            ax.set_title(f"{lbl}: {NICE_TARGET[tkey]}\nRMSE={rmse:.2f}, $R^2$={r2:.2f}, cov68={100*cov68:.0f}%", fontsize=9.2)
            ax.set_xlim(lo - pad, hi + pad)
            ax.set_ylim(lo - pad, hi + pad)
            if r_idx == 1:
                ax.set_xlabel("True")
            if c_idx == 0:
                ax.set_ylabel("Predicted mean $\\pm\\,\\sigma_{68}$")
            ax.grid(alpha=0.2)
    fig.suptitle(f"Held-out independent lightcones: {ps_label} vs {ng_label} ({title_suffix})", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def make_fig5_calibration(
    res_mod: Dict[str, dict],
    res_hor: Dict[str, dict],
    out_path: Path,
    n_test: int = 200,
    target_names: List[str] | None = None,
    ref_key: str = "PS_all",
    cmp_key: str = "PS_all+MNG",
    title_tag: str = "4D core",
) -> None:
    tnames = target_names if target_names is not None else TARGET_NAMES
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))
    a_ref = np.linspace(0, 1, 50)
    axes[0].plot(a_ref, a_ref, "k--", lw=1.2, label="Ideal")
    for lbl, met, col, ls in [
        (f"Mod {ref_key} (C={res_mod[ref_key]['test_raw']['tarp_c']:.3f})", res_mod[ref_key]["test_raw"], "#457b9d", "-"),
        (f"Mod {cmp_key} (C={res_mod[cmp_key]['test_raw']['tarp_c']:.3f})", res_mod[cmp_key]["test_raw"], "#d62728", "-"),
        (f"Hor {ref_key} (C={res_hor[ref_key]['test_raw']['tarp_c']:.3f})", res_hor[ref_key]["test_raw"], "#457b9d", "--"),
        (f"Hor {cmp_key} (C={res_hor[cmp_key]['test_raw']['tarp_c']:.3f})", res_hor[cmp_key]["test_raw"], "#d62728", "--"),
    ]:
        axes[0].plot(met["tarp_alphas"], met["tarp_ecp"], color=col, ls=ls, lw=1.8, label=lbl)
    axes[0].set_xlabel(r"Nominal credibility $\alpha$")
    axes[0].set_ylabel(r"TARP expected coverage $\varepsilon(\alpha)$")
    axes[0].set_title(f"Multivariate TARP ({title_tag})")
    axes[0].legend(fontsize=7.6)
    axes[0].grid(alpha=0.25)

    tx = np.arange(len(tnames))
    c68_ps = res_mod[ref_key]["test_raw"]["coverage"]["0.68"]
    c68_ng = res_mod[cmp_key]["test_raw"]["coverage"]["0.68"]
    c90_ps = res_mod[ref_key]["test_raw"]["coverage"]["0.90"]
    c90_ng = res_mod[cmp_key]["test_raw"]["coverage"]["0.90"]
    axes[1].plot(tx, c68_ps, "o-", color="#457b9d", label=f"{ref_key} 68%")
    axes[1].plot(tx, c68_ng, "s-", color="#d62728", label=f"{cmp_key} 68%")
    axes[1].plot(tx, c90_ps, "o--", color="#457b9d", alpha=0.65, label=f"{ref_key} 90%")
    axes[1].plot(tx, c90_ng, "s--", color="#d62728", alpha=0.65, label=f"{cmp_key} 90%")
    axes[1].axhline(0.6827, color="k", ls=":", lw=1.0)
    axes[1].axhline(0.90, color="k", ls=":", lw=1.0)
    axes[1].set_xticks(tx)
    axes[1].set_xticklabels([t.replace("edt_", "") for t in tnames], rotation=25, ha="right")
    axes[1].set_ylim(0.55, 1.02)
    axes[1].set_ylabel("Empirical coverage")
    axes[1].set_title("Marginal coverage (moderate wedge, 1000 h)")
    axes[1].legend(fontsize=7.5)
    axes[1].grid(alpha=0.25)

    ks_ps = res_mod[ref_key]["test_raw"]["ks_stats"]
    ks_ng = res_mod[cmp_key]["test_raw"]["ks_stats"]
    w = 0.36
    axes[2].bar(tx - w / 2, ks_ps, width=w, color="#457b9d", label=ref_key)
    axes[2].bar(tx + w / 2, ks_ng, width=w, color="#d62728", label=cmp_key)
    axes[2].axhline(1.358 / math.sqrt(float(n_test)), color="k", ls="--", lw=1.0, label=rf"$p=0.05$ ($N={n_test}$)")
    axes[2].set_xticks(tx)
    axes[2].set_xticklabels([t.replace("edt_", "") for t in tnames], rotation=25, ha="right")
    axes[2].set_ylabel("SBC PIT KS statistic (lower = more uniform)")
    axes[2].set_title("Marginal SBC uniformity check")
    axes[2].legend(fontsize=7.8)
    axes[2].grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def make_fig6_convergence_and_controls(
    conv_train: List[dict],
    control_summary: dict,
    out_path: Path,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))

    # Panel 1: training set size convergence
    ns = [r["n_train"] for r in conv_train]
    ps_nrmse = [r["PS2D_nrmse"] for r in conv_train]
    ng_nrmse = [r["MNG_nrmse"] for r in conv_train]
    axes[0].plot(ns, ps_nrmse, "o--", color="#8d99ae", lw=1.5, label="PS2D")
    if "PS_all_nrmse" in conv_train[0]:
        pa_nrmse = [r["PS_all_nrmse"] for r in conv_train]
        axes[0].plot(ns, pa_nrmse, "o-", color="#457b9d", lw=1.8, label="PS_all")
    axes[0].plot(ns, ng_nrmse, "s-", color="#d62728", lw=1.8, label="PS_all+MNG")
    axes[0].set_xlabel("Training lightcones $N_{\\rm train}$")
    axes[0].set_ylabel("Mean nRMSE on held-out test")
    axes[0].set_title("Training-size convergence (mod. wedge, 1000 h)")
    axes[0].legend()
    axes[0].grid(alpha=0.25)

    # Panel 2: Key controls (real, fixed-fion, phase-randomized surrogate, OOD B1, OOD B2)
    cats = [c for c in control_summary.keys() if not c.startswith("_")]
    x = np.arange(len(cats))
    w = 0.36
    ps_lbl = control_summary.get("_ps_label", "PS_all")
    ng_lbl = control_summary.get("_ng_label", "PS_all+MNG")
    v_ps = [control_summary[c][ps_lbl] for c in cats]
    v_ng = [control_summary[c][ng_lbl] for c in cats]
    axes[1].bar(x - w / 2, v_ps, width=w, color="#457b9d", label=ps_lbl)
    axes[1].bar(x + w / 2, v_ng, width=w, color="#d62728", label=ng_lbl)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(cats, rotation=28, ha="right", fontsize=8.5)
    axes[1].set_ylabel("Mean nRMSE (lower is better)")
    axes[1].set_title("Phase-randomization null & OOD checks")
    axes[1].legend()
    axes[1].grid(axis="y", alpha=0.25)

    # Panel 3: Relative RMSE gain (1 - RMSE_MNG/RMSE_PS) per target across regimes
    tx = np.arange(len(TARGET_NAMES))
    reg_gains = control_summary.get("_regime_gains", {})
    cols = {"none_1000h": "#2a9d8f", "moderate_1000h": "#d62728", "horizon_1000h": "#e76f51", "moderate_100h": "#6c757d"}
    for reg, gvec in reg_gains.items():
        axes[2].plot(tx, [100.0 * g for g in gvec], "o-", lw=1.7, color=cols.get(reg, "k"), label=reg)
    axes[2].axhline(0.0, color="k", ls="--", lw=1.0)
    axes[2].set_xticks(tx)
    axes[2].set_xticklabels([t.replace("edt_", "") for t in TARGET_NAMES], rotation=30, ha="right")
    axes[2].set_ylabel(f"RMSE reduction vs {ps_lbl} [%]")
    axes[2].set_title("Per-target gain across wedge & noise regimes")
    axes[2].legend(fontsize=7.6)
    axes[2].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
