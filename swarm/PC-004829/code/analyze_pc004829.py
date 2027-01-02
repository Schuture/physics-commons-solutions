#!/usr/bin/env python3
"""Analyze PC-004829 3D resistive-viscous MHD energy-partition matrix & generate figures."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_manifest(runs_dir):
    mp = runs_dir.parent / "runs_manifest.json"
    if mp.exists():
        return json.loads(mp.read_text())
    return {}


def load_run(runs_dir, tag, manifest=None):
    fp = runs_dir / f"{tag}.csv"
    if not fp.exists():
        return None
    with open(fp) as f:
        rows = list(csv.DictReader(f))
    if len(rows) < 2:
        return None
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}
    mp = runs_dir / f"{tag}.meta"
    meta = {}
    if mp.exists():
        for tok in mp.read_text().strip().split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                meta[k] = v
    elif manifest and tag in manifest:
        meta = dict(manifest[tag])
    d["meta"] = meta
    d["tag"] = tag
    return d


def summarize_run(d):
    m = d["meta"]
    t = d["t"]
    eb0, ek0, ei0 = d["EB"][0], d["EK"][0], d["Eint"][0]
    etot0 = eb0 + ek0 + ei0
    deb = d["EB"][-1] - eb0
    dek = d["EK"][-1] - ek0
    dei = d["Eint"][-1] - ei0
    ho = float(d["H_ohm"][-1])
    hv = float(d["H_visc"][-1])
    htot = ho + hv
    wb = float(d["W_bndy"][-1])
    det = float((d["Etot"][-1] - etot0) - wb)
    e_src = max(abs(-deb), wb, htot, 1e-12)
    out = {
        "tag": d["tag"],
        "geom": m.get("geom", "?"),
        "mode": m.get("mode", "?"),
        "nx": int(m.get("nx", 0)),
        "bg": float(m["bg"]) if "bg" in m else None,
        "beta": float(m.get("beta", 0)),
        "eta": float(m.get("eta", 0)),
        "nu": float(m.get("nu", 0)),
        "Pr_m": float(m.get("nu", 0)) / max(float(m.get("eta", 1)), 1e-30),
        "t_end": float(t[-1]),
        "EB0": float(eb0),
        "Ei0": float(ei0),
        "dEB": float(deb),
        "EK_end": float(dek),
        "EK_peak": float(np.max(d["EK"])),
        "dEint": float(dei),
        "H_ohm": ho,
        "H_visc": hv,
        "H_tot": htot,
        "adiab_work": float(dei - htot),
        "f_visc_heat": float(hv / htot) if htot > 0 else 0.0,
        "Hv_over_Ho": float(hv / ho) if ho > 0 else 0.0,
        "f_ohm_dEB": float(ho / (-deb)) if deb < 0 else float("nan"),
        "f_visc_dEB": float(hv / (-deb)) if deb < 0 else float("nan"),
        "f_ekpk_dEB": float(np.max(d["EK"]) / (-deb)) if deb < 0 else float("nan"),
        "E_wave_peak": float(np.max(d["E_wave_core"])),
        "E_wave_end": float(d["E_wave_core"][-1]),
        "W_bndy": wb,
        "Jmax_0": float(d["Jmax"][0]),
        "Jmax_peak": float(np.max(d["Jmax"])),
        "Phi_0": float(d["Phi_max"][0]),
        "Phi_peak": float(np.max(d["Phi_max"])),
        "P_ohm_0": float(d["P_ohm"][0]),
        "P_ohm_peak": float(np.max(d["P_ohm"])),
        "P_visc_peak": float(np.max(d["P_visc"])),
        "dEtot": det,
        "dEtot_rel": float(d["dEtot_rel"][-1]),
        "dEtot_over_H": float(abs(det) / max(htot, 1e-12)),
        "dEtot_over_src": float(abs(det) / max(e_src, 1e-12)),
        "divB_max": float(np.max(d["divB_max"])),
        "umax_peak": float(np.max(d["umax"])),
    }
    # Optional spatial & mechanism diagnostics (present in instrumented runs)
    if "H_ohm_core" in d:
        hoc = float(d["H_ohm_core"][-1])
        hvc = float(d["H_visc_core"][-1])
        horz = float(d["H_ohm_rz"][-1])
        hvrz = float(d["H_visc_rz"][-1])
        how = float(d["H_ohm_wall"][-1])
        hvw = float(d["H_visc_wall"][-1])
        hocs = float(d["H_ohm_cs"][-1])
        hvcs = float(d["H_visc_cs"][-1])
        hoex = float(d["H_ohm_exc"][-1])
        hvex = float(d["H_visc_exc"][-1])
        hop = float(d["H_ohm_par"][-1])
        hopc = float(d["H_ohm_par_core"][-1])
        hvcmp = float(d["H_visc_comp"][-1])
        hvvrt = float(d["H_visc_vort"][-1])
        out.update({
            "has_site_diag": True,
            "H_ohm_core": hoc,
            "H_visc_core": hvc,
            "f_visc_core": float(hvc / (hoc + hvc)) if (hoc + hvc) > 0 else 0.0,
            "frac_ohm_core": float(hoc / ho) if ho > 0 else 0.0,
            "frac_visc_core": float(hvc / hv) if hv > 0 else 0.0,
            "H_ohm_rz": horz,
            "H_visc_rz": hvrz,
            "f_visc_rz": float(hvrz / (horz + hvrz)) if (horz + hvrz) > 0 else 0.0,
            "H_ohm_wall": how,
            "H_visc_wall": hvw,
            "frac_ohm_wall": float(how / ho) if ho > 0 else 0.0,
            "frac_visc_wall": float(hvw / hv) if hv > 0 else 0.0,
            "H_ohm_cs": hocs,
            "H_visc_cs": hvcs,
            "f_visc_cs": float(hvcs / (hocs + hvcs)) if (hocs + hvcs) > 0 else 0.0,
            "H_ohm_exc": hoex,
            "H_visc_exc": hvex,
            "f_visc_exc": float(hvex / (hoex + hvex)) if (hoex + hvex) > 0 else 0.0,
            "H_ohm_par": hop,
            "H_ohm_par_core": hopc,
            "frac_ohm_par": float(hop / ho) if ho > 0 else 0.0,
            "H_visc_comp": hvcmp,
            "H_visc_vort": hvvrt,
            "frac_visc_comp": float(hvcmp / hv) if hv > 0 else 0.0,
        })
        if "H_visc_comp_core" in d:
            hvx = float(d["H_visc_cross"][-1])
            hvcmp_c = float(d["H_visc_comp_core"][-1])
            hvvrt_c = float(d["H_visc_vort_core"][-1])
            hvxc = float(d["H_visc_cross_core"][-1])
            out.update({
                "has_core_visc_part": True,
                "H_visc_cross": hvx,
                "H_visc_comp_core": hvcmp_c,
                "H_visc_vort_core": hvvrt_c,
                "H_visc_cross_core": hvxc,
                "frac_visc_comp_core": float(hvcmp_c / hvc) if hvc > 0 else 0.0,
                "frac_visc_vort_core": float(hvvrt_c / hvc) if hvc > 0 else 0.0,
                "frac_visc_cross_core": float(hvxc / hvc) if hvc > 0 else 0.0,
            })
        else:
            out["has_core_visc_part"] = False
    else:
        out["has_site_diag"] = False
        out["has_core_visc_part"] = False
    return out


def bootstrap_powerlaw(X, y, n_boot=5000, seed=42):
    rng = np.random.default_rng(seed)
    n = len(y)
    coefs = np.empty((n_boot, 3))
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        c, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        coefs[b] = c
    A_ci = [float(np.percentile(np.exp(coefs[:, 0]), 2.5)), float(np.percentile(np.exp(coefs[:, 0]), 97.5))]
    a_ci = [float(np.percentile(coefs[:, 1], 2.5)), float(np.percentile(coefs[:, 1], 97.5))]
    g_ci = [float(np.percentile(coefs[:, 2], 2.5)), float(np.percentile(coefs[:, 2], 97.5))]
    return A_ci, a_ci, g_ci


def load_profile(prof_dir, tag):
    fp = prof_dir / f"{tag}_prof.csv"
    if not fp.exists():
        return None
    with open(fp) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}


def main():
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs_dir", type=Path, default=root / "data/runs")
    ap.add_argument("--prof_dir", type=Path, default=root / "data/profiles")
    ap.add_argument("--out_dir", type=Path, default=root)
    args = ap.parse_args()

    runs_dir, prof_dir, out_dir = args.runs_dir, args.prof_dir, args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest(runs_dir)

    tags = sorted(p.stem for p in runs_dir.glob("*.csv"))
    data = {}
    rows = []
    by_tag = {}
    new_manifest = {}
    for tag in tags:
        d = load_run(runs_dir, tag, manifest)
        if d is not None:
            data[tag] = d
            s = summarize_run(d)
            rows.append(s)
            by_tag[tag] = s
            if d["meta"]:
                new_manifest[tag] = d["meta"]

    if new_manifest:
        (runs_dir.parent / "runs_manifest.json").write_text(json.dumps(new_manifest, indent=2))

    print(f"Loaded {len(rows)} runs from {runs_dir}")
    print(f"{'Tag':<28} {'nx':>3} {'b':>5} {'Pr':>5} {'dEB':>8} {'Ho':>7} {'Hv':>7} {'fv%':>6} {'fvc%':>6} {'fvcs%':>6} {'cmp%':>6} {'dE/S%':>6}")
    for r in rows:
        fvc = f"{100*r['f_visc_core']:5.1f}%" if r["has_site_diag"] else "    - "
        fvcs = f"{100*r['f_visc_cs']:5.1f}%" if r["has_site_diag"] else "    - "
        cmp_ = f"{100*r['frac_visc_comp']:5.1f}%" if r["has_site_diag"] else "    - "
        print(f"{r['tag']:<28} {r['nx']:3d} {r['beta']:5.2f} {r['Pr_m']:5.2f} {r['dEB']:+8.4f} {r['H_ohm']:7.4f} {r['H_visc']:7.4f} "
              f"{100*r['f_visc_heat']:5.1f}% {fvc} {fvcs} {cmp_} {100*r['dEtot_over_src']:5.2f}%")

    (out_dir / "summary_pc004829.json").write_text(json.dumps(rows, indent=2))

    # Power-law fit on 11 separator 48^3 relax runs
    sep_fit = [r for r in rows if r["tag"].startswith("sep_b") and r["nx"] == 48 and r["mode"] == "relax" and abs(r["eta"] - 0.005) < 1e-6]
    if len(sep_fit) >= 5:
        X = np.column_stack([np.ones(len(sep_fit)),
                             np.log([r["Pr_m"] for r in sep_fit]),
                             np.log([r["beta"] for r in sep_fit])])
        y = np.log([r["Hv_over_Ho"] for r in sep_fit])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ coef
        rmse = float(np.sqrt(np.mean((y - pred) ** 2)))
        c0, alpha, gamma = [float(v) for v in coef]
        A_ci, a_ci, g_ci = bootstrap_powerlaw(X, y)
        pr_star = {f"beta={b}": float(np.exp(-(c0 + gamma * np.log(b)) / alpha)) for b in [0.05, 0.2, 1.0, 4.0]}
        fit_info = {
            "model": "Hv/Ho = A * Pr_m^alpha * beta^gamma (domain-integrated, 11 separator 48^3 relax runs)",
            "n_runs": len(sep_fit),
            "runs": [r["tag"] for r in sep_fit],
            "A": float(np.exp(c0)),
            "A_ci95": A_ci,
            "alpha": alpha,
            "alpha_ci95": a_ci,
            "gamma": gamma,
            "gamma_ci95": g_ci,
            "log_rmse": rmse,
            "Pr_m_crossover": pr_star,
        }
        (out_dir / "scaling_fit.json").write_text(json.dumps(fit_info, indent=2))
        print("\nScaling fit:", json.dumps(fit_info, indent=2))

    # Control-subtracted comparison table (48^3 instrumented runs)
    ctrl_pairs = [
        ("Pr_m=10, beta=0.05 (48^3)", "ctrl_bg100_b005_p10",
         ["ctrl_bg100_b005_p10", "null_b005_p10", "qsl_b005_p10", "qsl_bg03_b005_p10", "sep_b005_p10"]),
        ("Pr_m=10, beta=4.0 (48^3)", "ctrl_bg100_b4_p10",
         ["ctrl_bg100_b4_p10", "null_b4_p10", "qsl_b4_p10", "qsl_bg03_b4_p10", "sep_b4_p10"]),
        ("Pr_m=1, beta=0.1 (48^3)", "ctrl_bg100_b01_p1",
         ["ctrl_bg100_b01_p1", "null_b01_p1", "sep_b01_p1", "qsl_bg03_b01", "qsl_bg10_b01", "qsl_bg30_b01"]),
        ("Pr_m=1, beta=0.05 (48^3)", "ctrl_bg100_b005_p1",
         ["ctrl_bg100_b005_p1", "null_b005_p1", "qsl_b005_p1", "qsl_bg03_b005_p1", "sep_b005_p1"]),
        ("Pr_m=1, beta=4.0 (48^3)", "ctrl_bg100_b4_p1",
         ["ctrl_bg100_b4_p1", "null_b4_p1", "qsl_b4_p1", "qsl_bg03_b4_p1", "sep_b4_p1"]),
    ]
    ctrl_summary = {}
    for label, base_tag, tags_grp in ctrl_pairs:
        if base_tag not in by_tag or not by_tag[base_tag]["has_site_diag"]:
            continue
        b = by_tag[base_tag]
        grp = []
        for t in tags_grp:
            if t not in by_tag or not by_tag[t]["has_site_diag"]:
                continue
            r = by_tag[t]
            dho = r["H_ohm"] - b["H_ohm"]
            dhv = r["H_visc"] - b["H_visc"]
            dhoc = r["H_ohm_core"] - b["H_ohm_core"]
            dhvc = r["H_visc_core"] - b["H_visc_core"]
            dfvc = float(dhvc / (dhoc + dhvc)) if (dhoc > 1e-4 and dhvc > 1e-4) else None
            entry = {
                "tag": t,
                "H_ohm": r["H_ohm"], "H_visc": r["H_visc"], "f_visc": r["f_visc_heat"],
                "H_ohm_core": r["H_ohm_core"], "H_visc_core": r["H_visc_core"], "f_visc_core": r["f_visc_core"],
                "dH_ohm_tot": dho, "dH_visc_tot": dhv,
                "dH_ohm_core": dhoc, "dH_visc_core": dhvc, "df_visc_core": dfvc,
                "f_visc_cs": r["f_visc_cs"], "frac_visc_comp": r["frac_visc_comp"],
                "H_visc_comp": r["H_visc_comp"], "H_visc_vort": r["H_visc_vort"],
                "H_visc_div_curl_sum": r["H_visc_comp"] + r["H_visc_vort"],
                "H_visc_div_curl_minus_stress": (r["H_visc_comp"] + r["H_visc_vort"]) - r["H_visc"],
                "Jmax_peak": r["Jmax_peak"], "Phi_peak": r["Phi_peak"],
            }
            if r.get("has_core_visc_part"):
                entry.update({
                    "H_visc_cross": r["H_visc_cross"],
                    "H_visc_comp_core": r["H_visc_comp_core"],
                    "H_visc_vort_core": r["H_visc_vort_core"],
                    "H_visc_cross_core": r["H_visc_cross_core"],
                    "frac_visc_comp_core": r["frac_visc_comp_core"],
                    "frac_visc_vort_core": r["frac_visc_vort_core"],
                    "frac_visc_cross_core": r["frac_visc_cross_core"],
                })
            grp.append(entry)
        ctrl_summary[label] = grp
    (out_dir / "control_comparison.json").write_text(json.dumps(ctrl_summary, indent=2))

    # =========================================================================
    # Figure 1: Beta & Pr_m partition WITH uniform-field control & cross-geom Pr_m=10
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # Panel (a): Separator beta scan at Pr_m=1 + ctrl_bg100 baseline
    ax = axes[0]
    bt = ["sep_b005_p1", "sep_b01_p1", "sep_b02_p1", "sep_b1_p1", "sep_b4_p1"]
    rb = [by_tag[t] for t in bt if t in by_tag]
    if rb:
        xs = [r["beta"] for r in rb]
        ax.semilogx(xs, [100 * r["f_visc_heat"] for r in rb], "o-", lw=2, ms=6, color="#d62728", label=r"Sep global $f_{\mathrm{visc}}$")
        rb_c = [r for r in rb if r["has_site_diag"]]
        if rb_c:
            ax.semilogx([r["beta"] for r in rb_c], [100 * r["f_visc_core"] for r in rb_c], "D--", lw=1.8, ms=5.5, color="#ff7f0e", label=r"Sep core $f_{\mathrm{visc,core}}$")
        cb = [by_tag[t] for t in ["ctrl_bg100_b005_p1", "ctrl_bg100_b01_p1", "ctrl_bg100_b4_p1"] if t in by_tag]
        if cb:
            ax.semilogx([r["beta"] for r in cb], [100 * r["f_visc_heat"] for r in cb], "s:", lw=1.8, ms=5.5, color="#555555", label=r"Control ($b_g=100$) global")
        ax.axhline(50, color="gray", ls=":", lw=1)
        ax.set_xlabel(r"Plasma $\beta$")
        ax.set_ylabel("Viscous heating fraction [%]")
        ax.set_title(r"(a) $\beta$ scan at $\mathrm{Pr}_m=1$ ($48^3$, $t=2$)")
        ax.set_ylim(10, 55)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.8, loc="upper right")

    # Panel (b): Hv/Ho vs Pr_m for sep + uniform control (NO misleading driven curve!)
    ax = axes[1]
    for beta_tag, lbl, col, mk in [("b005", r"Sep $\beta=0.05$", "#d62728", "o-"),
                                   ("b4", r"Sep $\beta=4.0$", "#1f77b4", "s--")]:
        pt = [t for t in [f"sep_{beta_tag}_p025", f"sep_{beta_tag}_p05", f"sep_{beta_tag}_p1", f"sep_{beta_tag}_p3", f"sep_{beta_tag}_p10"] if t in by_tag]
        rp = [by_tag[t] for t in pt]
        if rp:
            ax.loglog([r["Pr_m"] for r in rp], [r["Hv_over_Ho"] for r in rp], mk, lw=2, ms=6, color=col, label=lbl)
    for beta_tag, lbl, col, mk in [("b005", r"Control ($b_g=100$) $\beta=0.05$", "#444444", "^:"),
                                   ("b4", r"Control ($b_g=100$) $\beta=4.0$", "#999999", "v:")]:
        pt = [t for t in [f"ctrl_bg100_{beta_tag}_p1", f"ctrl_bg100_{beta_tag}_p10"] if t in by_tag]
        rp = [by_tag[t] for t in pt]
        if rp:
            ax.loglog([r["Pr_m"] for r in rp], [r["Hv_over_Ho"] for r in rp], mk, lw=1.8, ms=6, color=col, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label=r"$H_{\mathrm{visc}} = H_\Omega$")
    ax.set_xlabel(r"Magnetic Prandtl number $\mathrm{Pr}_m = \nu/\eta$")
    ax.set_ylabel(r"$H_{\mathrm{visc}} / H_\Omega$ (global)")
    ax.set_title(r"(b) Global $H_{\mathrm{visc}}/H_\Omega$ vs $\mathrm{Pr}_m$ ($48^3$)")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel (c): Cross-geometry Pr_m=10 at beta=0.05 vs beta=4.0 (48^3)
    ax = axes[2]
    g10 = [("Ctrl\n($b_g=100$)", "ctrl_bg100_b005_p10", "ctrl_bg100_b4_p10"),
           ("Null", "null_b005_p10", "null_b4_p10"),
           ("QSL\n($b_g=1$)", "qsl_b005_p10", "qsl_b4_p10"),
           ("QSL\n($b_g=0.3$)", "qsl_bg03_b005_p10", "qsl_bg03_b4_p10"),
           ("Sep", "sep_b005_p10", "sep_b4_p10")]
    g10 = [(l, a, b) for l, a, b in g10 if a in by_tag and b in by_tag]
    if g10:
        x = np.arange(len(g10))
        ax.bar(x - 0.18, [100 * by_tag[a]["f_visc_heat"] for _, a, _ in g10], 0.36, color="#d62728", label=r"$\beta=0.05$ (global)")
        ax.bar(x + 0.18, [100 * by_tag[b]["f_visc_heat"] for _, _, b in g10], 0.36, color="#1f77b4", label=r"$\beta=4.0$ (global)")
        ax.axhline(50, color="k", ls=":", lw=1.1)
        ax.set_xticks(x); ax.set_xticklabels([l for l, _, _ in g10], fontsize=8)
        ax.set_ylabel(r"Global $f_{\mathrm{visc}}$ [%]")
        ax.set_title(r"(c) $\mathrm{Pr}_m=10$: $\beta=0.05$ vs $\beta=4.0$ ($48^3$)")
        ax.set_ylim(0, 82)
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=7.8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_dir / "fig1_beta_prm_partition.png", dpi=150)
    plt.close(fig)

    # =========================================================================
    # Figure 2: Matched geometry comparison (beta=0.1, Pr_m=1, 48^3) + Ctrl(bg=100)
    # =========================================================================
    gtags = [("ctrl_bg100_b01_p1", "Ctrl\n($b_g=100$)"),
             ("null_b01_p1", "Null"), ("sep_b01_p1", "Sep"),
             ("qsl_bg03_b01", "QSL\n($b_g=0.3$)"), ("qsl_bg10_b01", "QSL\n($b_g=1.0$)"),
             ("qsl_bg30_b01", "QSL\n($b_g=3.0$)")]
    rg = [(lbl, by_tag[t]) for t, lbl in gtags if t in by_tag]
    if rg:
        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
        x = np.arange(len(rg))
        lbls = [a for a, _ in rg]
        # Panel (a): Core vs outer stacked bars for H_ohm and H_visc
        ho_c = [r["H_ohm_core"] if r["has_site_diag"] else r["H_ohm"] for _, r in rg]
        ho_o = [r["H_ohm"] - c for (_, r), c in zip(rg, ho_c)]
        hv_c = [r["H_visc_core"] if r["has_site_diag"] else r["H_visc"] for _, r in rg]
        hv_o = [r["H_visc"] - c for (_, r), c in zip(rg, hv_c)]
        axes[0].bar(x - 0.19, ho_c, 0.36, color="#1f77b4", label=r"$H_\Omega$ (core)")
        axes[0].bar(x - 0.19, ho_o, 0.36, bottom=ho_c, color="#aec7e8", label=r"$H_\Omega$ (outer)")
        axes[0].bar(x + 0.19, hv_c, 0.36, color="#d62728", label=r"$H_{\mathrm{visc}}$ (core)")
        axes[0].bar(x + 0.19, hv_o, 0.36, bottom=hv_c, color="#ff9896", label=r"$H_{\mathrm{visc}}$ (outer)")
        axes[0].set_xticks(x); axes[0].set_xticklabels(lbls, fontsize=8)
        axes[0].set_ylabel("Cumulative heat [code units]")
        axes[0].set_title(r"(a) Core vs outer heat ($\beta=0.1, \mathrm{Pr}_m=1$)")
        axes[0].legend(fontsize=7.2, ncol=2); axes[0].grid(axis="y", alpha=0.25)

        # Panel (b): Global, Core, and Current-Sheet f_visc
        axes[1].bar(x - 0.25, [100 * r["f_visc_heat"] for _, r in rg], 0.24, color="#9467bd", label="Global")
        if all(r["has_site_diag"] for _, r in rg):
            axes[1].bar(x, [100 * r["f_visc_core"] for _, r in rg], 0.24, color="#ff7f0e", label="Core $[-0.6,0.6]^3$")
            axes[1].bar(x + 0.25, [100 * r["f_visc_cs"] for _, r in rg], 0.24, color="#2ca02c", label=r"Mask $|J|\geq 0.5J_{\max}$")
        axes[1].axhline(50, color="gray", ls=":", lw=1)
        axes[1].set_xticks(x); axes[1].set_xticklabels(lbls, fontsize=8)
        axes[1].set_ylabel("Viscous heating fraction [%]")
        axes[1].set_title("(b) Viscous share by diagnostic mask")
        axes[1].set_ylim(0, 62)
        axes[1].legend(fontsize=7.2); axes[1].grid(axis="y", alpha=0.25)

        # Panel (c): Peak Phi_max vs t=0
        axes[2].bar(x, [r["Phi_peak"] * 1e2 for _, r in rg], 0.52, color="#2ca02c", alpha=0.85, label=r"Peak $\Phi_{\max}$")
        axes[2].plot(x, [r["Phi_0"] * 1e2 for _, r in rg], "ko--", ms=5, lw=1.2, label=r"$t=0$ baseline")
        axes[2].set_xticks(x); axes[2].set_xticklabels(lbls, fontsize=8)
        axes[2].set_ylabel(r"$\Phi_{\max}$ [$10^{-2}$ code units]")
        axes[2].set_title(r"(c) Parallel voltage $\max|\int E_\parallel dl|$")
        axes[2].legend(fontsize=7.5); axes[2].grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(out_dir / "fig2_geom_comparison.png", dpi=150)
        plt.close(fig)

    # =========================================================================
    # Figure 3: Time evolution including ctrl_bg100 baselines
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.0), sharex=True)
    tseries = [
        ("ctrl_bg100_b005_p1", r"Ctrl($b_g=100$) $\beta=0.05,\mathrm{Pr}_m=1$", "#555555", "--"),
        ("ctrl_bg100_b005_p10", r"Ctrl($b_g=100$) $\beta=0.05,\mathrm{Pr}_m=10$", "#111111", ":"),
        ("sep_b005_p1", r"Sep $\beta=0.05,\mathrm{Pr}_m=1$", "#1f77b4", "-"),
        ("sep_b005_p10", r"Sep $\beta=0.05,\mathrm{Pr}_m=10$", "#d62728", "-"),
        ("sep_b4_p1", r"Sep $\beta=4.0,\mathrm{Pr}_m=1$", "#17becf", "--"),
        ("null_b01_p1", r"Null $\beta=0.1,\mathrm{Pr}_m=1$", "#2ca02c", "-."),
        ("qsl_bg03_b01", r"QSL($b_g=0.3$) $\beta=0.1,\mathrm{Pr}_m=1$", "#ff7f0e", "-."),
    ]
    for tag, lbl, col, ls in tseries:
        if tag not in data:
            continue
        d = data[tag]
        axes[0, 0].plot(d["t"], d["P_ohm"], ls, color=col, lw=1.8, label=lbl)
        axes[0, 1].plot(d["t"], d["P_visc"], ls, color=col, lw=1.8, label=lbl)
        axes[1, 0].plot(d["t"], d["EK"], ls, color=col, lw=1.8, label=lbl)
        axes[1, 1].plot(d["t"], d["E_wave_core"], ls, color=col, lw=1.8, label=lbl)
    axes[0, 0].set_ylabel(r"$P_\Omega(t)$"); axes[0, 0].set_title("Ohmic heating rate")
    axes[0, 1].set_ylabel(r"$P_{\mathrm{visc}}(t)$"); axes[0, 1].set_title("Viscous heating rate")
    axes[1, 0].set_ylabel(r"$E_K(t)$"); axes[1, 0].set_title("Kinetic energy"); axes[1, 0].set_xlabel(r"$t / t_A$")
    axes[1, 1].set_ylabel(r"$E_{\mathrm{wave,core}}(t)$"); axes[1, 1].set_title("Cumulative core wave Poynting flux"); axes[1, 1].set_xlabel(r"$t / t_A$")
    for ax in axes.ravel():
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=7.2, loc="best")
    fig.tight_layout()
    fig.savefig(out_dir / "fig3_time_evolution.png", dpi=150)
    plt.close(fig)

    # =========================================================================
    # Figure 4: Convergence (sep_b005_p1, sep_b005_p10, ctrl_bg100)
    # =========================================================================
    ctags1 = [(32, "conv_sep_b005_p1_32"), (48, "sep_b005_p1"), (64, "conv_sep_b005_p1_64")]
    ctags10 = [(32, "sep_b005_p10_32"), (48, "sep_b005_p10"), (64, "conv_sep_b005_p10_64")]
    ctags_bg = [(32, "ctrl_bg100_b005_p10_32"), (48, "ctrl_bg100_b005_p10"), (64, "conv_ctrl_bg100_b005_p10_64")]
    ctags_bg1 = [(32, "ctrl_bg100_b005_p1_32"), (48, "ctrl_bg100_b005_p1"), (64, "conv_ctrl_bg100_b005_p1_64")]
    rc1 = [(n, by_tag[t]) for n, t in ctags1 if t in by_tag]
    rc10 = [(n, by_tag[t]) for n, t in ctags10 if t in by_tag]
    rcbg = [(n, by_tag[t]) for n, t in ctags_bg if t in by_tag]
    rcbg1 = [(n, by_tag[t]) for n, t in ctags_bg1 if t in by_tag]
    if len(rc1) >= 2:
        fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))
        ns1 = np.array([n for n, _ in rc1], dtype=float)
        axes[0].plot(ns1, [100 * r["f_visc_heat"] for _, r in rc1], "o-", lw=2, ms=6, color="#1f77b4", label=r"Sep $\beta=0.05,\mathrm{Pr}_m=1$")
        if len(rc10) >= 2:
            axes[0].plot([n for n, _ in rc10], [100 * r["f_visc_heat"] for _, r in rc10], "s--", lw=2, ms=6, color="#d62728", label=r"Sep $\beta=0.05,\mathrm{Pr}_m=10$")
        if len(rcbg) >= 2:
            axes[0].plot([n for n, _ in rcbg], [100 * r["f_visc_heat"] for _, r in rcbg], "^:", lw=1.8, ms=6, color="#444444", label=r"Ctrl($b_g=100$) $\mathrm{Pr}_m=10$")
        if len(rcbg1) >= 2:
            axes[0].plot([n for n, _ in rcbg1], [100 * r["f_visc_heat"] for _, r in rcbg1], "v:", lw=1.6, ms=5.5, color="#888888", label=r"Ctrl($b_g=100$) $\mathrm{Pr}_m=1$")
        axes[0].set_xlabel(r"Grid size $N$ ($N^3$ stretched)")
        axes[0].set_ylabel("Global viscous fraction [%]")
        axes[0].set_title("Grid convergence of heating partition")
        axes[0].grid(alpha=0.25); axes[0].set_ylim(25, 78); axes[0].legend(fontsize=7.4, loc="center right")

        axes[1].loglog(ns1, [abs(r["dEtot_rel"]) for _, r in rc1], "o-", lw=2, ms=6, color="#1f77b4", label=r"Sep $\mathrm{Pr}_m=1$")
        if len(rc10) >= 2:
            axes[1].loglog([n for n, _ in rc10], [abs(r["dEtot_rel"]) for _, r in rc10], "s--", lw=2, ms=6, color="#d62728", label=r"Sep $\mathrm{Pr}_m=10$")
        if len(rcbg) >= 2:
            axes[1].loglog([n for n, _ in rcbg], [abs(r["dEtot_rel"]) for _, r in rcbg], "^:", lw=1.8, ms=6, color="#444444", label=r"Ctrl($b_g=100$) $\mathrm{Pr}_m=10$")
        ref = abs(rc1[0][1]["dEtot_rel"]) * (ns1[0] / ns1) ** 2
        axes[1].loglog(ns1, ref, "k:", lw=1.2, label=r"$O(N^{-2})$ reference")
        axes[1].set_xlabel(r"Grid size $N$")
        axes[1].set_ylabel(r"Relative energy residual $|\Delta E_{\mathrm{tot}}|/E_{\mathrm{tot},0}$")
        axes[1].set_title("Total-energy residual convergence")
        axes[1].grid(alpha=0.25, which="both"); axes[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out_dir / "fig4_convergence.png", dpi=150)
        plt.close(fig)

    # =========================================================================
    # Figure 5: Spatial heating profiles, core differences vs control, & whole-domain div/curl indicators
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.5))
    # Panel (a): 1D z-profiles of normalized cumulative H_visc(z) (48^3 Pr_m=10 + 48^3 driven)
    ax = axes[0]
    pcurves = [
        ("ctrl_bg100_b005_p10", r"Ctrl($b_g=100$) relax", "#444444", "--"),
        ("sep_b005_p10", r"Sep relax", "#d62728", "-"),
        ("qsl_bg03_b005_p10", r"QSL($b_g=0.3$) relax", "#ff7f0e", "-"),
        ("null_b005_p10", r"Null relax", "#2ca02c", "-."),
        ("drv_b005_p1", r"Sep driven ($48^3$, $\mathrm{Pr}_m=1$)", "#9467bd", ":"),
    ]
    for tag, lbl, col, ls in pcurves:
        pr = load_profile(prof_dir, tag)
        if pr is None:
            continue
        zc = pr["zc"]
        hv_dens = pr["H_visc_per_z"]
        norm = np.sum(hv_dens * pr["dz"])
        if norm > 0:
            ax.plot(zc, hv_dens / norm, ls, color=col, lw=1.8, label=lbl)
    ax.axvspan(-0.6, 0.6, color="#eeeeee", alpha=0.7, zorder=0, label=r"Core $|z|\leq 0.6$")
    ax.set_xlabel(r"$z$")
    ax.set_ylabel(r"Normalized $dH_{\mathrm{visc}}/dz$ [$L^{-1}$]")
    ax.set_title(r"(a) Spatial localization of $H_{\mathrm{visc}}$ along $z$")
    ax.set_ylim(0, 0.98)
    ax.grid(alpha=0.25); ax.legend(fontsize=7.0, loc="upper center", ncol=2)

    # Panel (b): Core heat difference vs uniform-field control at Pr_m=10 (beta=0.05 vs beta=4.0, 48^3)
    ax = axes[1]
    ex_specs = [
        ("Null", "null_b005_p10", "null_b4_p10"),
        ("QSL\n($b_g=1$)", "qsl_b005_p10", "qsl_b4_p10"),
        ("QSL\n($b_g=0.3$)", "qsl_bg03_b005_p10", "qsl_bg03_b4_p10"),
        ("Sep", "sep_b005_p10", "sep_b4_p10"),
    ]
    if "ctrl_bg100_b005_p10" in by_tag and "ctrl_bg100_b4_p10" in by_tag:
        b05, b4 = by_tag["ctrl_bg100_b005_p10"], by_tag["ctrl_bg100_b4_p10"]
        ex_specs = [(l, a, b) for l, a, b in ex_specs if a in by_tag and b in by_tag]
        if ex_specs:
            x = np.arange(len(ex_specs))
            w = 0.20
            ax.bar(x - 1.5 * w, [by_tag[a]["H_ohm_core"] - b05["H_ohm_core"] for _, a, _ in ex_specs], w, color="#1f77b4", label=r"$\Delta H_{\Omega,c}$ ($\beta=0.05$)")
            ax.bar(x - 0.5 * w, [by_tag[a]["H_visc_core"] - b05["H_visc_core"] for _, a, _ in ex_specs], w, color="#d62728", label=r"$\Delta H_{\mathrm{visc},c}$ ($\beta=0.05$)")
            ax.bar(x + 0.5 * w, [by_tag[b]["H_ohm_core"] - b4["H_ohm_core"] for _, _, b in ex_specs], w, color="#aec7e8", label=r"$\Delta H_{\Omega,c}$ ($\beta=4.0$)")
            ax.bar(x + 1.5 * w, [by_tag[b]["H_visc_core"] - b4["H_visc_core"] for _, _, b in ex_specs], w, color="#ff9896", label=r"$\Delta H_{\mathrm{visc},c}$ ($\beta=4.0$)")
            ax.axhline(0, color="k", lw=0.8)
            ax.set_xticks(x); ax.set_xticklabels([l for l, _, _ in ex_specs], fontsize=8.2)
            ax.set_ylabel(r"Core heat diff. vs Ctrl($b_g=100$)")
            ax.set_title(r"(b) Core heat difference vs Ctrl ($\mathrm{Pr}_m=10$, $48^3$)")
            ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=7.0, ncol=2)

    # Panel (c): Exact 3-term regional core-cube partition of H_visc_core (Pr_m=10, 48^3)
    ax = axes[2]
    cv_specs = [
        ("Ctrl\n($b_g=100$)", "ctrl_bg100_b005_p10", "ctrl_bg100_b4_p10"),
        ("Null", "null_b005_p10", "null_b4_p10"),
        ("QSL\n($b_g=1$)", "qsl_b005_p10", "qsl_b4_p10"),
        ("QSL\n($b_g=0.3$)", "qsl_bg03_b005_p10", "qsl_bg03_b4_p10"),
        ("Sep", "sep_b005_p10", "sep_b4_p10"),
    ]
    cv_specs = [(l, a, b) for l, a, b in cv_specs if a in by_tag and b in by_tag and by_tag[a].get("has_core_visc_part")]
    if cv_specs:
        x = np.arange(len(cv_specs))
        bw = 0.35
        hvc05 = np.array([by_tag[a]["H_visc_core"] for _, a, _ in cv_specs])
        v05 = np.array([by_tag[a]["H_visc_vort_core"] for _, a, _ in cv_specs])
        c05 = np.array([by_tag[a]["H_visc_comp_core"] for _, a, _ in cv_specs])
        x05 = np.array([by_tag[a]["H_visc_cross_core"] for _, a, _ in cv_specs])
        hvc4 = np.array([by_tag[b]["H_visc_core"] for _, _, b in cv_specs])
        v4 = np.array([by_tag[b]["H_visc_vort_core"] for _, _, b in cv_specs])
        c4 = np.array([by_tag[b]["H_visc_comp_core"] for _, _, b in cv_specs])
        x4 = np.array([by_tag[b]["H_visc_cross_core"] for _, _, b in cv_specs])

        ax.bar(x - 0.19, v05, bw, color="#636363", label=r"Core curl $\int_c\mu|\nabla\times u|^2$ ($\beta=0.05$)")
        ax.bar(x - 0.19, c05, bw, bottom=v05, color="#d62728", label=r"Core div $\int_c\frac{4}{3}\mu(\nabla\cdot u)^2$ ($\beta=0.05$)")
        ax.bar(x + 0.19, v4, bw, color="#bdbdbd", label=r"Core curl ($\beta=4.0$)")
        ax.bar(x + 0.19, c4, bw, bottom=v4, color="#1f77b4", label=r"Core div ($\beta=4.0$)")

        # Exact signed cross/surface term (above v+c when >0, below 0 when <0)
        ax.bar(x - 0.19, np.maximum(x05, 0.0), bw, bottom=v05 + c05, color="#9467bd", hatch="///", edgecolor="#4a235a", lw=0.4,
               label=r"Core cross $H_{\mathrm{cross},c}$ (signed)")
        ax.bar(x - 0.19, np.minimum(x05, 0.0), bw, bottom=0.0, color="#9467bd", hatch="///", edgecolor="#4a235a", lw=0.4)
        ax.bar(x + 0.19, np.maximum(x4, 0.0), bw, bottom=v4 + c4, color="#c5b0d5", hatch="///", edgecolor="#4a235a", lw=0.4)
        ax.bar(x + 0.19, np.minimum(x4, 0.0), bw, bottom=0.0, color="#c5b0d5", hatch="///", edgecolor="#4a235a", lw=0.4)

        for xi, y05, y4 in zip(x, hvc05, hvc4):
            ax.hlines(y05, xi - 0.37, xi - 0.01, color="k", lw=2.0, zorder=5)
            ax.hlines(y4, xi + 0.01, xi + 0.37, color="k", lw=2.0, zorder=5)
        ax.plot(x - 0.19, hvc05, "ko", ms=3.8, zorder=6, label=r"Exact $H_{\mathrm{visc},c}$ ($\bullet\,0.05$, $\circ\,4.0$; = sum)")
        ax.plot(x + 0.19, hvc4, "ko", mfc="white", ms=3.8, mew=1.2, zorder=6)
        ax.axhline(0.0, color="k", lw=0.9)
        ax.set_xticks(x); ax.set_xticklabels([l for l, _, _ in cv_specs], fontsize=8)
        ax.set_ylabel(r"Core viscous heating in $[-0.6,0.6]^3$ [code units]")
        ax.set_title(r"(c) Exact 3-term core $H_{\mathrm{visc},c}$ partition ($\mathrm{Pr}_m=10$)", fontsize=10.3)
        ax.set_ylim(-0.0055, 0.0325)
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=6.2, ncol=1, loc="upper right", framealpha=0.93,
                  title=r"Closed regional sum ($H_{\mathrm{visc},c} \equiv$ sum)", title_fontsize=6.4)

    fig.tight_layout()
    fig.savefig(out_dir / "fig5_reconnection_separation.png", dpi=150)
    plt.close(fig)
    print(f"Wrote outputs and 5 figures to {out_dir}")


if __name__ == "__main__":
    main()
