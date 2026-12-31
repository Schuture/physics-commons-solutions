"""Generate 3 publication-quality figures for PC-014743 (PE-prior-corrected results):
  fig1_catalog_and_models.png   : GWTC5 (m1, chi_eff) + z distribution vs p_det calibration + m1 models
  fig2_fdet_bounds_and_fpbh.png : 8-model f_det 90/95% CL bounds, sigma/z_cut sweeps, f_PBH(95% CL) vs m_c
  fig3_sensitivity_and_mocks.png: Shape/PE-prior/boost/GWTC6_ext sensitivities, O1_O4a benchmark, 50-mock calibration
"""
from __future__ import annotations
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
import selection_and_models as sm
from hierarchical_inference import p_det_net

FIG_DIR = os.path.join(DIR, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.4,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1(cats, inf):
    g5 = cats["GWTC5"]
    m1 = np.array([e["m1"] for e in g5])
    chi = np.array([e["chi"] if e["chi"] is not None else np.nan for e in g5])
    z = np.array([e["z"] for e in g5])
    has_c = np.isfinite(chi)

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))

    # (a) GWTC5 (m1, chi_eff) scatter with notable events labeled
    ax = axes[0]
    sc = ax.scatter(m1[has_c], chi[has_c], c=z[has_c], cmap="viridis", s=22, alpha=0.82,
                    edgecolors="k", linewidths=0.25, vmin=0, vmax=1.1)
    cb = plt.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("Redshift $z$")
    b12 = inf["benchmarks"]["GWTC5_pop12g"]
    ax.axvline(b12["m_max1"], color="#C0392B", ls="--", lw=1.3,
               label=f"pop1+2g $m_{{\\max,1}}={b12['m_max1']:.1f}\\,M_\\odot$")
    ax.axvline(54.2, color="#2980B9", ls=":", lw=1.3, label="2607.01121 $m_{\\max,1}=54.2\\,M_\\odot$")
    ax.axhline(0.0, color="gray", lw=0.7, ls=":")
    for e in g5:
        if e["name"] in ("GW231123_135430", "GW190521", "GW231028_153006"):
            ax.annotate(e["name"].split("_")[0], (e["m1"], e["chi"]),
                        xytext=(-6, 7), textcoords="offset points", fontsize=7.0,
                        ha="right" if e["m1"] > 120 else "center",
                        arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4"))
    ax.set_xscale("log")
    ax.set_xlim(4.5, 175)
    ax.set_ylim(-0.6, 0.85)
    ax.set_xlabel(r"Primary mass $m_1\ [M_\odot]$")
    ax.set_ylabel(r"Effective spin $\chi_{\rm eff}$")
    ax.set_title(f"(a) GWTC-5 BBHs ($n={len(g5)}$, {int((~has_c).sum())} no-$\\chi_{{\\rm eff}}$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.88)

    # (b) Observed vs model-predicted z distribution for boost in {0.85, 1.00, 1.15}
    ax = axes[1]
    bins = np.linspace(0, 1.25, 22)
    ax.hist(z, bins=bins, density=True, color="#BDC3C7", edgecolor="0.4", lw=0.6, alpha=0.85,
            label="GWTC-5 obs. ($n=257$)")
    rng = np.random.default_rng(7)
    ns = 250000
    mm = np.exp(rng.uniform(np.log(5.0), np.log(200.0), ns))
    qq = rng.uniform(0.05, 1.0, ns)
    cc = rng.uniform(-1.0, 1.0, ns)
    zz = rng.uniform(0.002, 1.4, ns)
    vol = mm * np.log(200.0 / 5.0) * 0.95 * 2.0 * 1.398 / ns
    bpl = inf["benchmarks"]["GWTC5_PL2P"]
    pp = sm.abh_pl2p_pdf(mm, qq, cc, zz, {
        "alpha": bpl["alpha"], "m_min": 5.0, "delta_m": 3.5, "m_max": 200.0,
        "lam": bpl["lam"], "lam_low": 0.65, "mu_low": bpl["mu_low"], "sig_low": 1.8,
        "mu_high": bpl["mu_high"], "sig_high": bpl.get("sig_high", 4.5), "beta_q": 1.1,
        "kappa": bpl["kappa"], "mu_chi": bpl["mu_chi"], "sig_chi": bpl["sig_chi"],
    })
    for bst, col, ls in [(0.85, "#8E44AD", ":"), (1.00, "#C0392B", "-"), (1.15, "#2980B9", "--")]:
        pd = p_det_net(mm, qq, cc, zz, "GWTC5", boost=bst)
        w = pp * pd * vol
        h, edges = np.histogram(zz, bins=bins, weights=w, density=True)
        cen = 0.5 * (edges[:-1] + edges[1:])
        lbl = f"boost={bst:.2f} ($\\rho_{{\\rm eff}}={8/bst:.1f}$)"
        ax.plot(cen, h, color=col, ls=ls, lw=1.8, label=lbl)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel("Normalized PDF")
    ax.set_title(f"(b) Detection-weighted $p(z)$ ($\\kappa={bpl['kappa']:.2f}$)")
    ax.set_xlim(0, 1.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # (c) Marginalized primary-mass models (PL+2P vs pop1+2g vs PBH mc=20)
    ax = axes[2]
    mg = sm._M1_GRID
    p_pl_raw = sm._pl2p_m1_raw(mg, bpl["alpha"], 5.0, 3.5, 200.0, bpl["lam"], 0.65,
                               bpl["mu_low"], 1.8, bpl["mu_high"], bpl.get("sig_high", 4.5))
    p_pl = p_pl_raw / np.trapezoid(p_pl_raw, mg)
    g1 = sm._pl2p_m1_raw(mg, b12["alpha"], 5.0, 3.5, 200.0, b12.get("lam", 0.14), 0.72,
                         b12.get("mu_low", 9.7), 1.8, 33.5, 4.2) / (1.0 + np.exp(np.clip((mg - b12["m_max1"]) / 1.0, -60.0, 60.0)))
    p1 = g1 / np.trapezoid(g1, mg)
    mgc = np.linspace(5.0, b12["m_max1"], 48); dmg = float(mgc[1] - mgc[0])
    p1g = np.interp(mgc, mg, p1)
    M1, M2 = np.meshgrid(mgc, mgc, indexing="ij"); Q = M2 / M1; qmin_g = np.clip(5.0 / M1, 0.02, 0.999)
    valid = (M2 <= M1) & (M2 >= 5.0); diag = np.abs(M2 - M1) < 1e-9
    wp = np.where(valid, p1g[:, None] * (Q ** 1.1) / (M1 * np.maximum((1.0 - qmin_g ** 2.1) / 2.1, 1e-30)), 0.0) * dmg ** 2
    wp = np.where(diag, 0.5 * wp, wp)
    mf = 0.95 * (M1[valid] + M2[valid]); wv = wp[valid]
    pos = np.clip((mf - mg[0]) / sm._DM1_GRID, 0.0, len(mg) - 1.0001)
    ilo = pos.astype(int); fr = pos - ilo
    hist = np.bincount(ilo, weights=wv * (1 - fr), minlength=len(mg)) + np.bincount(ilo + 1, weights=wv * fr, minlength=len(mg))
    p2 = sm._GAUSS_K @ hist; p2 /= np.trapezoid(p2, mg)
    f2g = b12["f_2g"]
    qg = np.linspace(0.05, 1.0, 40)
    M1p, Qp = np.meshgrid(mg, qg, indexing="ij")
    p_pbh_m = np.trapezoid(sm.pbh_pdf(M1p, Qp, 0.0, 0.2, 20.0, 0.6, "zero", "early_2body", use_spin=False), qg, axis=1)
    p_pbh_m /= max(np.trapezoid(p_pbh_m, mg), 1e-30)

    ax.plot(mg, p_pl, color="#2C3E50", lw=1.8, label="PL+2P (PE-prior fit)")
    ax.plot(mg, (1 - f2g) * p1 + f2g * p2, color="#C0392B", lw=1.8, label=f"pop1+2g ($r_2={f2g:.2f}$)")
    ax.plot(mg, f2g * p2, color="#E67E22", ls="--", lw=1.3, label="pop2 (2g remnants)")
    ax.plot(mg, p_pbh_m, color="#16A085", ls="-.", lw=1.5, label=r"PBH ($m_c=20, \sigma=0.6$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(4.0, 170.0); ax.set_ylim(1e-5, 0.35)
    ax.set_xlabel(r"Primary mass $m_1\ [M_\odot]$")
    ax.set_ylabel(r"$p(m_1)\ [M_\odot^{-1}]$")
    ax.set_title("(c) Source-frame $m_1$ models")
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_catalog_and_models.png"))
    plt.close(fig)


def make_fig2(inf):
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))

    # (a) Core 8-model f_det 90% and 95% CL bounds
    ax = axes[0]
    cm = inf["core_matrix"]
    order = [
        ("PL+2P__zero__early_2body", "PL+2P | zero | 2body"),
        ("PL+2P__zero__halo_enhanced", "PL+2P | zero | halo"),
        ("PL+2P__acc__early_2body", "PL+2P | acc | 2body"),
        ("PL+2P__acc__halo_enhanced", "PL+2P | acc | halo"),
        ("pop1+2g__zero__early_2body", "1g+2g | zero | 2body"),
        ("pop1+2g__zero__halo_enhanced", "1g+2g | zero | halo"),
        ("pop1+2g__acc__early_2body", "1g+2g | acc | 2body"),
        ("pop1+2g__acc__halo_enhanced", "1g+2g | acc | halo"),
    ]
    ys = np.arange(len(order))[::-1]
    for y, (k, lbl) in zip(ys, order):
        r = cm[k]
        col = "#2980B9" if k.startswith("PL+2P") else "#C0392B"
        ax.plot([0, r["f_det_95"]], [y, y], color=col, lw=4.5, alpha=0.35, solid_capstyle="butt")
        ax.plot([0, r["f_det_90"]], [y, y], color=col, lw=4.5, alpha=0.82, solid_capstyle="butt")
        ax.plot(r["f_det_95"], y, marker="|", ms=11, mew=1.8, color=col)
        ax.text(r["f_det_95"] + 0.007, y, f"{r['f_det_95']:.3f} ($\\ln\\mathcal{{B}}={r['ln_B']:+.2f}$)",
                va="center", fontsize=6.9, color="0.15")
    ax.set_yticks(ys)
    ax.set_yticklabels([x[1] for x in order], fontsize=7.8)
    ax.set_xlabel(r"Detected PBH fraction $f_{\rm det}$ (90% dark, 95% light)")
    ax.set_xlim(0, max(cm[k]["f_det_95"] for k, _ in order) * 1.56 + 0.04)
    ax.set_title(r"(a) Core 8-model $f_{\rm det}$ bounds (QMC + bridge)")

    # (b) sigma and z_cut sweeps (pop1+2g, early_2body)
    ax = axes[1]
    sigs = sorted(inf["sigma_sweep"].keys(), key=float)
    sv = [float(s) for s in sigs]
    sf95 = [inf["sigma_sweep"][s]["f_det_95"] for s in sigs]
    slnb = [inf["sigma_sweep"][s]["ln_B"] for s in sigs]
    zcs = sorted(inf["zcut_sweep"].keys(), key=float)
    zv = [float(z) for z in zcs]
    zf95 = [inf["zcut_sweep"][z]["f_det_95"] for z in zcs]
    zlnb = [inf["zcut_sweep"][z]["ln_B"] for z in zcs]

    x_s = np.arange(len(sv))
    x_z = np.arange(len(zv)) + len(sv) + 0.6
    ax.bar(x_s, sf95, width=0.62, color="#16A085", alpha=0.85, edgecolor="k", lw=0.6, label=r"PBH-zero ($\sigma$ sweep)")
    ax.bar(x_z, zf95, width=0.62, color="#D35400", alpha=0.85, edgecolor="k", lw=0.6, label=r"PBH-acc ($z_{\rm cut}$ sweep)")
    for xi, f9, lb in zip(list(x_s) + list(x_z), sf95 + zf95, slnb + zlnb):
        ax.text(xi, f9 + 0.006, f"{f9:.3f}\n({lb:+.1f})", ha="center", va="bottom", fontsize=6.7)
    ax.set_xticks(list(x_s) + list(x_z))
    ax.set_xticklabels([f"$\\sigma={s}$" for s in sigs] + [f"$z_c={z}$" for z in zcs], fontsize=7.5, rotation=20)
    ax.set_ylabel(r"95% CL upper limit $f_{\rm det,95}$")
    ax.set_ylim(0, max(sf95 + zf95) * 1.32 + 0.04)
    ax.set_title(r"(b) PBH width $\sigma$ & $z_{\rm cut}$ sweeps ($\ln\mathcal{B}$ in parens)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # (c) Implied f_PBH (95% CL) vs m_c
    ax = axes[2]
    all_fp = []
    for zm, col, ls, lbl in [
        ("early_2body", "#2980B9", "-", r"early 2-body (unperturbed)"),
        ("halo_enhanced", "#C0392B", "--", r"halo-enhanced (2512.12227 surr., +50%)"),
    ]:
        rows = inf["fpbh_curves"][zm]
        mcs = [r["mc"] for r in rows]
        fps = [r["f_PBH_95"] for r in rows]
        all_fp.extend(fps)
        ax.plot(mcs, fps, color=col, ls=ls, lw=2.0, marker="o", ms=3.5, label=lbl)
    ax.axhline(1e-3, color="gray", ls=":", lw=1.0, label=r"2605.15749 order ($\sim 10^{-3}$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(min(all_fp) * 0.65, max(all_fp) * 1.85)
    ax.set_xlabel(r"Log-normal peak mass $m_c\ [M_\odot]$ ($\sigma=0.6$)")
    ax.set_ylabel(r"Implied $f_{\rm PBH,95}$ (DM fraction)")
    ax.set_title(r"(c) Implied $f_{\rm PBH}$ (95% CL, pop1+2g, PBH-zero)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_fdet_bounds_and_fpbh.png"))
    plt.close(fig)


def make_fig3(inf, mocks):
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))

    # (a) Sensitivity comparison: shape + PE prior + boost + GWTC6_ext + excl_GW231123
    ax = axes[0]
    items = []
    for sh, lbl in [("split_normal", "shape: split_normal"), ("mc_corr", "shape: mc_corr"),
                    ("gaussian", "shape: gaussian"), ("student_t5", "shape: student_t5")]:
        items.append((lbl, inf["shape_sensitivity"][sh]["f_det_95"], "#2980B9"))
    if "pe_prior_sensitivity" in inf:
        for pk, lbl in [("dL2", "prior: dL^2 (nocosmo)"), ("cosmo_flatchi", "prior: flat chi_eff"),
                        ("none", "prior: none (uncorr.)")]:
            if pk in inf["pe_prior_sensitivity"]:
                items.append((lbl, inf["pe_prior_sensitivity"][pk]["f_det_95"], "#C0392B"))
    for bk, lbl in [("0.85", "boost=0.85 (rho=9.4)"), ("1.15", "boost=1.15 (rho=7.0)")]:
        items.append((lbl, inf["boost_sweep"][bk]["f_det_95"], "#8E44AD"))
    if "seed_stability" in inf and "amax_1.0" in inf["seed_stability"]:
        items.append(("a_max=1.00 (seed 5/5)", inf["seed_stability"]["amax_1.0"]["zero"]["f_det_95"], "#2C3E50"))
    items.append(("excl. GW231123 (n=256)", inf["benchmarks"]["GWTC5_pop12g_excl_GW231123"]["f_det_95"], "#E67E22"))
    items.append(("GWTC6_ext (n=324)", inf["GWTC6_ext"]["f_det_95"], "#16A085"))
    ys = np.arange(len(items))[::-1]
    for y, (lbl, v, col) in zip(ys, items):
        ax.barh(y, v, height=0.66, color=col, alpha=0.82, edgecolor="k", lw=0.45)
        ax.text(v + 0.005, y, f"{v:.3f}", va="center", fontsize=7.0)
    ax.set_yticks(ys)
    ax.set_yticklabels([x[0] for x in items], fontsize=7.1)
    ax.set_xlabel(r"$f_{\rm det,95}$ (pop1+2g, PBH-zero, early 2-body)")
    ax.set_xlim(0, max(x[1] for x in items) * 1.28 + 0.03)
    ax.set_title("(a) Systematics, PE prior & catalog sensitivity")

    # (b) O1_O4a spinless benchmark vs 2605.15749 Table 2
    ax = axes[1]
    o4 = inf["benchmarks"]["O1_O4a_2605_15749"]
    labels = ["All (w/ GW200210)\nfree $m_{\\min}$", "Excl. GW200210\n$m_{\\min}=5\\,M_\\odot$"]
    ours = [o4["all_m2ge2_w200210_free_mmin"]["ln_B"], o4["excl_200210_mmin5"]["ln_B"]]
    ref = [30.5, 1.66]
    x = np.arange(2)
    w = 0.34
    ax.bar(x - w / 2, ours, width=w, color="#C0392B", alpha=0.85, edgecolor="k", lw=0.6, label="This work (PE-prior corr.)")
    ax.bar(x + w / 2, ref, width=w, color="#34495E", alpha=0.85, edgecolor="k", lw=0.6, label="2605.15749 Table 2 (PE)")
    for xi, o, r in zip(x, ours, ref):
        if o >= 0:
            ax.text(xi - w / 2, o + 0.7, f"{o:+.2f}", ha="center", va="bottom", fontsize=7.5)
        else:
            ax.text(xi - w / 2, o - 0.6, f"{o:+.2f}", ha="center", va="top", fontsize=7.5)
        ax.text(xi + w / 2, r + 0.7, f"{r:+.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel(r"$\ln\mathcal{B}_{\rm PBH+ABH\,vs\,ABH}$")
    ax.set_ylim(min(min(ours), 0) - 5.0, max(max(ours), max(ref)) * 1.22 + 3.0)
    ax.set_title("(b) O1–O4a spinless PL+2P benchmark")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # (c) 50-mock PE-prior calibration: median f_det & 95% CL upper limit vs f_true
    ax = axes[2]
    mr = mocks["results"]
    fks = ["f_true_0.00", "f_true_0.05", "f_true_0.15"]
    fvals = np.array([0.00, 0.05, 0.15])
    x = np.arange(3)
    modes = [
        ("full_pe_corrected", "full PE (div $\\pi_{\\rm PE}$)", "#16A085", -0.27),
        ("full_pe_uncorrected", "full PE (no div)", "#7F8C8D", -0.09),
        ("split_normal", "split_normal (div)", "#2980B9", +0.09),
        ("mc_corr", "mc_corr (div)", "#C0392B", +0.27),
    ]
    for mk, lbl, col, dx in modes:
        meds = [mr[fk][mk]["med_f_det_med"] for fk in fks]
        u95s = [mr[fk][mk]["med_f_det_95"] for fk in fks]
        ax.vlines(x + dx, meds, u95s, color=col, lw=2.2, alpha=0.75)
        ax.scatter(x + dx, meds, color=col, s=28, zorder=4, label=lbl, edgecolors="k", linewidths=0.35)
        ax.scatter(x + dx, u95s, color=col, marker="^", s=26, zorder=4)
    for xi, fv in zip(x, fvals):
        ax.plot([xi - 0.36, xi + 0.36], [fv, fv], color="k", ls="--", lw=1.1, label="$f_{\\rm true}$" if xi == 0 else None)
    ax.set_xticks(x); ax.set_xticklabels([f"$f_{{\\rm true}}={v:.2f}$" for v in fvals])
    ax.set_ylabel(r"Recovered median (circle) & $f_{\rm det,95}$ ($\triangle$)")
    ax.set_ylim(-0.01, max(mr["f_true_0.15"][m[0]]["med_f_det_95"] for m in modes) * 1.18 + 0.02)
    ax.set_title("(c) 50-mock PE-prior calibration ($n=257$)")
    ax.legend(loc="upper left", fontsize=6.6, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_sensitivity_and_mocks.png"))
    plt.close(fig)


def main():
    cats = json.load(open(os.path.join(DIR, "catalog_dedup.json")))
    inf = json.load(open(os.path.join(DIR, "inference_results.json")))
    mocks = json.load(open(os.path.join(DIR, "mock_validation.json")))
    make_fig1(cats, inf)
    make_fig2(inf)
    make_fig3(inf, mocks)
    print("Wrote fig1..fig3 to figs/")


if __name__ == "__main__":
    main()
