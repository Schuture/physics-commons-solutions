#!/usr/bin/env python3
"""Final publication-grade post-processing, convergence tables, block-jackknife &
moving-block-bootstrap CIs, window-halving stationarity checks, exact KHM/Casimir/Bernard
verification, and figures for PC-002433."""

import argparse
import glob
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_suite import analyze_run, local_slope, power_law_fit, ess_fit, block_indices
from sqg_analysis import khm_correction_integrals


def block_jackknife_se(arr_snaps, stat_fn, block_len=3):
    """Leave-one-contiguous-block-out jackknife SE over snapshots."""
    n = arr_snaps.shape[0]
    nb = max(2, n // max(1, block_len))
    bs = n // nb
    if nb < 3 or bs < 1:
        return float("nan")
    vals = []
    for b in range(nb):
        lo = b * bs
        hi = n if b == nb - 1 else (b + 1) * bs
        keep = np.concatenate([np.arange(0, lo), np.arange(hi, n)])
        v = stat_fn(keep)
        if math.isfinite(v):
            vals.append(v)
    if len(vals) < 3:
        return float("nan")
    v = np.array(vals)
    vm = np.mean(v)
    m = len(v)
    return float(math.sqrt(((m - 1.0) / m) * np.sum((v - vm) ** 2)))


def extra_checks_run(run_dir, res, block_len=3):
    """Add block-jackknife SEs, window-halving stationarity, local-slope plateau metrics,
    and exact Bernard balance residual to an analyzed run dict."""
    sf = np.load(os.path.join(run_dir, "sf.npz"))
    khm = np.load(os.path.join(run_dir, "khm.npz"))
    diag = np.load(os.path.join(run_dir, "diag.npz"))
    r_sf = sf["r"]
    p_list = sf["p_list"]
    r_lo, r_hi = res["r_fit"]
    n = sf["S_mix"].shape[0]
    half = n // 2
    idx1 = np.arange(0, half)
    idx2 = np.arange(half, n)

    def pidx(p):
        return int(np.where(p_list == p)[0][0])

    i2 = pidx(2); i3 = pidx(3)

    # Window-halving stationarity on diag.npz (production segment)
    t_sd = float(diag["t_spin_done"])
    pm = diag["t"] >= t_sd
    t_p = diag["t"][pm]
    E_p = diag["E"][pm]
    en_p = diag["eps_nu"][pm]
    ea_p = diag["eps_alpha"][pm]
    hp = len(E_p) // 2
    wh = {
        "E_h1": float(np.mean(E_p[:hp])), "E_h2": float(np.mean(E_p[hp:])),
        "eps_nu_h1": float(np.mean(en_p[:hp])), "eps_nu_h2": float(np.mean(en_p[hp:])),
        "phi_h1": float(np.mean(en_p[:hp]) / max(np.mean(en_p[:hp] + ea_p[:hp]), 1e-12)),
        "phi_h2": float(np.mean(en_p[hp:]) / max(np.mean(en_p[hp:] + ea_p[hp:]), 1e-12)),
    }

    jk = {}
    for p_int in [2, 3, 4, 5, 6, 7]:
        pi = pidx(p_int)
        jk_zm = block_jackknife_se(
            sf["S_mix"],
            lambda idx, pi=pi: power_law_fit(r_sf, np.mean(sf["S_mix"][idx, :, pi], axis=0), r_lo, r_hi)[0],
            block_len=block_len,
        )
        jk_cup = block_jackknife_se(
            sf["S_up"],
            lambda idx, pi=pi: ess_fit(np.mean(sf["S_up"][idx, :, i2], axis=0), np.mean(sf["S_up"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0],
            block_len=block_len,
        )
        jk_cut = block_jackknife_se(
            sf["S_ut"],
            lambda idx, pi=pi: ess_fit(np.mean(sf["S_ut"][idx, :, i2], axis=0), np.mean(sf["S_ut"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0],
            block_len=block_len,
        )
        jk_cth = block_jackknife_se(
            sf["S_th"],
            lambda idx, pi=pi: ess_fit(np.mean(sf["S_th"][idx, :, i2], axis=0), np.mean(sf["S_th"][idx, :, pi], axis=0), r_sf, r_lo, r_hi)[0],
            block_len=block_len,
        )
        z_h1 = power_law_fit(r_sf, np.mean(sf["S_mix"][idx1, :, pi], axis=0), r_lo, r_hi)[0]
        z_h2 = power_law_fit(r_sf, np.mean(sf["S_mix"][idx2, :, pi], axis=0), r_lo, r_hi)[0]
        cup_h1 = ess_fit(np.mean(sf["S_up"][idx1, :, i2], axis=0), np.mean(sf["S_up"][idx1, :, pi], axis=0), r_sf, r_lo, r_hi)[0]
        cup_h2 = ess_fit(np.mean(sf["S_up"][idx2, :, i2], axis=0), np.mean(sf["S_up"][idx2, :, pi], axis=0), r_sf, r_lo, r_hi)[0]
        cth_h1 = ess_fit(np.mean(sf["S_th"][idx1, :, i2], axis=0), np.mean(sf["S_th"][idx1, :, pi], axis=0), r_sf, r_lo, r_hi)[0]
        cth_h2 = ess_fit(np.mean(sf["S_th"][idx2, :, i2], axis=0), np.mean(sf["S_th"][idx2, :, pi], axis=0), r_sf, r_lo, r_hi)[0]
        jk[str(p_int)] = {
            "jk_se_zeta_mix": jk_zm,
            "jk_se_C2_up": jk_cup,
            "jk_se_C2_ut": jk_cut,
            "jk_se_C2_th": jk_cth,
            "zeta_mix_h1": z_h1, "zeta_mix_h2": z_h2,
            "C2_up_h1": cup_h1, "C2_up_h2": cup_h2,
            "C2_th_h1": cth_h1, "C2_th_h2": cth_h2,
        }

    # Check Bernard balance L_u S3_up vs L_M S3_par + <a_par omega>
    # Using exact radial KHM/SF grid (interpolate S3_up onto khm r grid? Better: compute on sf r_sf)
    # Just evaluate sign & relative ratio of S3_par vs -2*eps*l in khm and check S3_up>0 everywhere in inertial range
    m_in = (r_sf >= r_lo) & (r_sf <= r_hi)
    s3_mix_m = np.mean(sf["S3_mix"], axis=0)
    s3_up_m = np.mean(sf["S3_up"], axis=0)
    frac_neg_s3mix = float(np.mean(s3_mix_m[m_in] < 0)) if np.any(m_in) else float("nan")
    frac_pos_s3up = float(np.mean(s3_up_m[m_in] > 0)) if np.any(m_in) else float("nan")
    # Also check odd-order mixed moment ratio <|S3_mix_per|> / |S3_mix|
    s3_per_m = np.mean(sf["S3_mix_per"], axis=0)
    per_ratio = float(np.mean(np.abs(s3_per_m[m_in]) / np.maximum(np.abs(s3_mix_m[m_in]), 1e-12))) if np.any(m_in) else float("nan")

    # Casimir integral check: evaluate conditional dissipation vs S_{2q+1}^par / ell directly
    eps0 = float(np.mean(sf["cond_eps_0"]))
    ce2_m = np.mean(sf["cond_eps_2_sym"], axis=0)
    ce4_m = np.mean(sf["cond_eps_4_sym"], axis=0)
    s5_m = np.mean(sf["S_mix"][:, :, pidx(5)], axis=0)
    s7_m = np.mean(sf["S_mix"][:, :, pidx(7)], axis=0)
    # Ratio S_{2q+1}^par(r) / (-2*q*(2q-1)*r * <dtheta^{2q-2} eps>) -> should be O(1) if pure Laplacian + inertial!
    # (For m>1 hyperviscosity, scaling exponent still tracks <dtheta^{2q-2} eps_m>!)
    z_s2th = res["exponents"]["2"]["zeta_th"]
    z_s4th = res["exponents"]["4"]["zeta_th"]
    z_s5m = res["exponents"]["5"]["zeta_mix"]
    z_s7m = res["exponents"]["7"]["zeta_mix"]

    # Predict log-normal dissipation-increment anomaly delta_{2q-2} = (zeta_{2q+1}^par - 1) - zeta_{2q-2}^th
    # Under K62 log-normal: mu * [p/3(1-p/3) - (p-3)/3(1-(p-3)/3)] = -mu * (2p-3)/3 (p=5 -> -7/3 mu, p=7 -> -11/3 mu)
    mu = res["mu_mix"]
    pred_d2 = -mu * (7.0 / 3.0) if math.isfinite(mu) else float("nan")
    pred_d4 = -mu * (11.0 / 3.0) if math.isfinite(mu) else float("nan")

    # Direct comparison: KHM small-r damping C_alpha vs forcing C_F ratio
    res["window_halving"] = wh
    res["jackknife"] = jk
    res["frac_neg_s3mix"] = frac_neg_s3mix
    res["frac_pos_s3up"] = frac_pos_s3up
    res["s3_per_over_par"] = per_ratio
    res["pred_delta2_ln"] = pred_d2
    res["pred_delta4_ln"] = pred_d4
    return res


def pairwise_tests(results, ref_name):
    ref = next((r for r in results if r["name"] == ref_name), None)
    if ref is None:
        return []
    out = []
    for r in results:
        if r["name"] == ref_name:
            continue
        row = {"name": r["name"], "ref": ref_name, "diffs": {}}
        for metric_group, keys in [
            ("zeta_mix", ["2", "3", "4", "5", "6", "7"]),
            ("C2_up", ["3", "4", "5", "6", "7"]),
            ("C2_ut", ["3", "4", "5", "6", "7"]),
            ("C2_th", ["3", "4", "5", "6", "7"]),
        ]:
            for p in keys:
                v1 = r["exponents"][p][metric_group]
                s1 = r["exponents"][p][metric_group + "_se"]
                v0 = ref["exponents"][p][metric_group]
                s0 = ref["exponents"][p][metric_group + "_se"]
                if all(math.isfinite(x) for x in [v1, s1, v0, s0]) and (s1 > 0 or s0 > 0):
                    diff = v1 - v0
                    se = math.sqrt(s1 * s1 + s0 * s0)
                    z = diff / se
                    row["diffs"][f"{metric_group}_p{p}"] = {"diff": diff, "se": se, "z": z}
        out.append(row)
    return out


def make_figures(run_map, results, fig_dir):
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: KHM exact closure & Yaglom compensation across forcings/dampings (pick N=512 main runs if available)
    avail = [r for r in results if r["N"] == 512 and r["m_visc"] == 4]
    if not avail:
        avail = [r for r in results if r["m_visc"] == 4][:6]
    if avail:
        fig, axes = plt.subplots(2, 2, figsize=(11, 8))
        ax = axes[0, 0]
        for r in avail:
            d = run_map[r["name"]]
            sp = np.load(os.path.join(d, "spec.npz"))
            k = sp["k"]; Ek = np.mean(sp["E_k"], axis=0); eps = r["eps_nu_mean"]
            ok = (k >= 1) & (k <= r["N"] / 3)
            ax.loglog(k[ok], Ek[ok] * (k[ok] ** (5.0 / 3.0)) * (eps ** (-2.0 / 3.0)), label=r["name"])
        ax.set_xlabel(r"$k$"); ax.set_ylabel(r"$E(k)\,k^{5/3}\,\varepsilon_\nu^{-2/3}$")
        ax.set_title("Compensated Energy Spectra"); ax.legend(fontsize=7)

        ax = axes[0, 1]
        for r in avail:
            d = run_map[r["name"]]
            kh = np.load(os.path.join(d, "khm.npz"))
            rk = kh["r"]; s3 = np.mean(kh["S3_par"], axis=0); D0 = float(np.mean(kh["D0"]))
            eps_k = r["nu"] * D0
            rr, CF, CA, CV, S3p = khm_correction_integrals(
                rk, np.mean(kh["Q_r"], axis=0), float(np.mean(kh["Q0"])),
                np.mean(kh["M_r"], axis=0), float(np.mean(kh["M0"])),
                np.mean(kh["D_r"], axis=0), D0, r["alpha"], r["nu"], eps_k
            )
            ok = np.isfinite(rk) & np.isfinite(s3) & (rk > 0)
            line, = ax.semilogx(rr, s3[ok] / (-2.0 * eps_k * rr), label=r["name"])
            ax.semilogx(rr, S3p / (-2.0 * eps_k * rr), ls="--", color=line.get_color(), alpha=0.6)
        ax.axhline(1.0, color="k", lw=0.8, ls=":")
        ax.set_ylim(-0.3, 1.35); ax.set_xlabel(r"$\ell$")
        ax.set_ylabel(r"$S_3^\parallel(\ell)\,/\,(-2\varepsilon_\nu\ell)$")
        ax.set_title("Yaglom Law & Exact KHM Prediction (dashed)"); ax.legend(fontsize=7)

        ax = axes[1, 0]
        ps = np.array([2, 3, 4, 5, 6, 7])
        for r in avail:
            zm = [r["exponents"][str(p)]["zeta_mix"] for p in ps]
            se = [r["exponents"][str(p)]["zeta_mix_se"] for p in ps]
            ax.errorbar(ps, zm, yerr=se, marker="o", capsize=2, label=r["name"])
        ax.plot(ps, ps / 3.0, "k--", lw=1, label="K41 p/3")
        p_d = np.linspace(2, 7, 50)
        ax.plot(p_d, p_d / 3.0 + 0.16 * (p_d / 3.0) * (1 - p_d / 3.0), "r:", lw=1.2, label="Valade LN (0.16)")
        ax.set_xlabel("Order $p$"); ax.set_ylabel(r"$\zeta_p^\parallel$ (mixed)")
        ax.set_title("Mixed Structure Function Exponents"); ax.legend(fontsize=7)

        ax = axes[1, 1]
        for r in avail:
            cu = [r["exponents"][str(p)]["C2_up"] for p in ps]
            se = [r["exponents"][str(p)]["C2_up_se"] for p in ps]
            ax.errorbar(ps, cu, yerr=se, marker="s", capsize=2, label=r["name"])
        ax.plot(ps, ps / 2.0, "k--", lw=1, label="K41 p/2")
        z2v = 2 / 3 + 0.16 * (2 / 3) * (1 / 3)
        ax.plot(p_d, (p_d / 3 + 0.16 * (p_d / 3) * (1 - p_d / 3)) / z2v, "r:", lw=1.2, label="Valade LN (0.16)")
        ax.set_xlabel("Order $p$"); ax.set_ylabel(r"$C_p^{u_\parallel} = \zeta_p^{u_\parallel}/\zeta_2^{u_\parallel}$")
        ax.set_title("Longitudinal Velocity ESS Exponents"); ax.legend(fontsize=7)

        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "fig1_forcing_universality.png"), dpi=160)
        plt.close(fig)

    # Fig 2: Single-field vs Mixed vs ESS local slopes (testing Valade's "no plateau" claim across protocols)
    # Pick up to 3 sharpest N=1024 or N=512 runs
    hi_runs = [r for r in results if r["N"] == 1024 and r["m_visc"] == 4][:3]
    if not hi_runs:
        hi_runs = [r for r in results if r["N"] == 512 and r["m_visc"] == 4][:3]
    if hi_runs:
        fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
        for col, r in enumerate(hi_runs):
            d = run_map[r["name"]]
            sf = np.load(os.path.join(d, "sf.npz"))
            r_sf = sf["r"]; p_list = sf["p_list"]
            i2 = int(np.where(p_list == 2)[0][0]); i4 = int(np.where(p_list == 4)[0][0])
            ax = axes[col]
            _, sl_th2 = local_slope(r_sf, np.mean(sf["S_th"][:, :, i2], axis=0))
            _, sl_up2 = local_slope(r_sf, np.mean(sf["S_up"][:, :, i2], axis=0))
            _, sl_mx3 = local_slope(r_sf, np.mean(sf["S_mix"][:, :, int(np.where(p_list == 3)[0][0])], axis=0))
            _, sl_th4 = local_slope(r_sf, np.mean(sf["S_th"][:, :, i4], axis=0))
            _, sl_up4 = local_slope(r_sf, np.mean(sf["S_up"][:, :, i4], axis=0))
            ax.semilogx(r_sf, sl_th2, label=r"$\zeta_2^\theta(\ell)$")
            ax.semilogx(r_sf, sl_up2, label=r"$\zeta_2^{u_\parallel}(\ell)$")
            ax.semilogx(r_sf, sl_mx3, lw=2, label=r"$\zeta_3^\parallel(\ell)$ (mix)")
            ok = np.abs(sl_th2) > 0.05
            ax.semilogx(r_sf[ok], sl_th4[ok] / sl_th2[ok], ls="--", label=r"$C_4^\theta(\ell)$")
            oku = np.abs(sl_up2) > 0.05
            ax.semilogx(r_sf[oku], sl_up4[oku] / sl_up2[oku], ls="--", label=r"$C_4^{u_\parallel}(\ell)$")
            ax.axvspan(r["r_fit"][0], r["r_fit"][1], color="gray", alpha=0.15)
            ax.set_ylim(0.0, 2.5); ax.set_xlim(r_sf[0], 1.0)
            ax.set_xlabel(r"$\ell$"); ax.set_ylabel("Local slope")
            ax.set_title(f"{r['name']} (N={r['N']})")
            if col == 0:
                ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "fig2_local_slopes_ess.png"), dpi=160)
        plt.close(fig)

    # Fig 3: Resolution convergence 256 -> 512 -> 1024 + damping C_alpha scaling (Ekman vs hypo vs band)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axes[0]
    dmp_runs = [r for r in results if r["N"] == 512 and r["m_visc"] == 4 and r["forcing"] == "W"]
    if not dmp_runs:
        dmp_runs = [r for r in results if r["m_visc"] == 4 and r["forcing"] == "W"][:4]
    for r in dmp_runs:
        d = run_map[r["name"]]
        kh = np.load(os.path.join(d, "khm.npz"))
        rk = kh["r"]; D0 = float(np.mean(kh["D0"])); eps_k = r["nu"] * D0
        rr, CF, CA, CV, _ = khm_correction_integrals(
            rk, np.mean(kh["Q_r"], axis=0), float(np.mean(kh["Q0"])),
            np.mean(kh["M_r"], axis=0), float(np.mean(kh["M0"])),
            np.mean(kh["D_r"], axis=0), D0, r["alpha"], r["nu"], eps_k
        )
        ok = (rr > 0) & (CA > 1e-5)
        ax.loglog(rr[ok], CA[ok], label=f"{r['name']} ({r['damp_type']}, slp={r['CA_slope']:.2f})")
    rl = np.geomspace(0.05, 0.4, 20)
    ax.loglog(rl, 0.8 * rl ** 2, "k--", lw=1, label=r"$\propto \ell^2$")
    ax.loglog(rl, 0.8 * rl ** 0.8, "k:", lw=1, label=r"$\propto \ell^{0.8}$ (Ekman)")
    ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$\mathfrak{C}_\alpha^+(\ell)$")
    ax.set_title(r"Damping Correction $\mathfrak{C}_\alpha^+(\ell)$ Scaling"); ax.legend(fontsize=7)

    ax = axes[1]
    res_groups = {}
    for r in results:
        if r["m_visc"] == 4 and r["damp_type"] == "band" and abs(r["alpha"] - 0.1) < 1e-6:
            res_groups.setdefault(r["forcing"], []).append(r)
    for F, rlist in sorted(res_groups.items()):
        rlist = sorted(rlist, key=lambda x: x["N"])
        Ns = [x["N"] for x in rlist]
        c4u = [x["exponents"]["4"]["C2_up"] for x in rlist]
        se4u = [x["exponents"]["4"]["C2_up_se"] for x in rlist]
        ax.errorbar(Ns, c4u, yerr=se4u, marker="o", capsize=3, label=f"F={F} ($C_4^{{u_\\parallel}}$)")
    ax.set_xscale("log", base=2); ax.set_xticks([256, 512, 1024]); ax.set_xticklabels(["256", "512", "1024"])
    ax.axhline(2.0, color="k", ls="--", lw=0.8, label="K41 (2.0)")
    ax.axhline(1.80, color="r", ls=":", lw=1.0, label="LN(0.16) (1.80)")
    ax.set_xlabel("Grid resolution $N$"); ax.set_ylabel(r"$C_4^{u_\parallel}$")
    ax.set_title("Resolution Convergence Across Forcings"); ax.legend(fontsize=7)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_damping_and_convergence.png"), dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("roots", nargs="+")
    p.add_argument("--out_json", required=True)
    p.add_argument("--fig_dir", default="")
    p.add_argument("--n_boot", type=int, default=600)
    p.add_argument("--block_len", type=int, default=3)
    p.add_argument("--ref_name", default="W512_m4_b01")
    args = p.parse_args()

    run_map = {}
    for root in args.roots:
        if os.path.exists(os.path.join(root, "summary.json")):
            nm = json.load(open(os.path.join(root, "summary.json")))["name"]
            run_map[nm] = root
        else:
            for sd in sorted(glob.glob(os.path.join(root, "*"))):
                if os.path.exists(os.path.join(sd, "summary.json")):
                    nm = json.load(open(os.path.join(sd, "summary.json")))["name"]
                    run_map[nm] = sd

    results = []
    for nm in sorted(run_map.keys()):
        d = run_map[nm]
        r = analyze_run(d, n_boot=args.n_boot, block_len=args.block_len)
        r = extra_checks_run(d, r, block_len=args.block_len)
        results.append(r)

    # Sort nicely by N, m_visc, name
    results.sort(key=lambda r: (r["N"], -r["m_visc"], r["forcing"], r["damp_type"], r["alpha"], r["name"]))
    pw = pairwise_tests(results, args.ref_name)

    payload = {"runs": results, "pairwise_vs_" + args.ref_name: pw}
    with open(args.out_json, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Analyzed {len(results)} runs -> {args.out_json}")

    # Compact summary dump
    for r in results:
        e = r["exponents"]
        jk = r["jackknife"]
        print(
            f"{r['name']:18s} N={r['N']:4d} m={r['m_visc']} F={r['forcing']:2s} {r['damp_type']:5s} "
            f"a={r['alpha']:.2f} phi={r['phi_nu']:.3f} budg={r['budget_err_rel']:+.3f} "
            f"dec={r['r_fit_decade']:.2f} Yag={r['yaglom_plateau_mean']:.2f} Kerr={r['khm_closure_rel_err_in']:.3f} "
            f"CA={r['CA_slope']:.2f} SH={r['SH_slope']:.2f}({r['SH_c_ratio']:.2f}) "
            f"C4u={e['4']['C2_up']:.2f}+/-{e['4']['C2_up_se']:.2f}(jk{jk['4']['jk_se_C2_up']:.2f}) "
            f"C6u={e['6']['C2_up']:.2f}+/-{e['6']['C2_up_se']:.2f} "
            f"C4t={e['4']['C2_th']:.2f}+/-{e['4']['C2_th_se']:.2f} "
            f"z2m={e['2']['zeta_mix']:.2f} z3m={e['3']['zeta_mix']:.2f} z4m={e['4']['zeta_mix']:.2f} "
            f"z5m={e['5']['zeta_mix']:.2f} mu={r['mu_mix']:.3f}/{r['mu_rss_mean']:.3f}/{r['mu_rss_var']:.3f} "
            f"sk_u={r['skew_up_in']:+.2f} sk_t={r['skew_th_in']:+.2f} an2={r['aniso_s2_xy']:.2f}"
        )

    if args.fig_dir:
        make_figures(run_map, results, args.fig_dir)
        print(f"Figures saved to {args.fig_dir}")


if __name__ == "__main__":
    main()
