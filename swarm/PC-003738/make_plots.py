#!/usr/bin/env python3
"""Generate 3 publication-grade summary figures for PC-003738."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import root
import sympy as sp

import frg_2404 as f24

HERE = Path(__file__).resolve().parent


def make_fig1(audit):
    """Compare RD(red) [Schur complement, 2404.00554] vs RD(full) [full Jacobian]
    and sextic boundedness V6_min(I1=1) across Nf=3,4,5,6,10,20!
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))

    labels, rd_red, rd_full, bnd = [], [], [], []
    order = [
        ("Nf3", "O(18)"), ("Nf3", "C~3_2"), ("Nf3", "A3_1*"), ("Nf3", "A3_4"), ("Nf3", "AI_2*"),
        ("Nf4", "O(32)"), ("Nf4", "C~4_2"), ("Nf4", "A~4_2"), ("Nf4", "A4_2"),
        ("Nf5", "O(50)"), ("Nf5", "C~5_1"), ("Nf5", "A5_3"),
        ("Nf6", "O(72)"), ("Nf6", "C~6_1"), ("Nf6", "B6_2"), ("Nf6", "C6_1"),
        ("Nf10", "C~10_1"), ("Nf20", "C~20_1"),
    ]
    for nfk, lbl in order:
        d = audit[nfk][lbl]
        labels.append(f"{lbl}")
        rd_red.append(d["rd_red"])
        rd_full.append(d["rd_full"])
        bnd.append(d["v6_bounded"])

    x = np.arange(len(labels))
    w = 0.38
    ax1.bar(x - w/2, rd_red, width=w, color="#4C78A8", alpha=0.9, label="RD (reduced Schur, 2404.00554)")
    colors_full = ["#E45756" if f != r else "#54A24B" for f, r in zip(rd_full, rd_red)]
    ax1.bar(x + w/2, rd_full, width=w, color=colors_full, alpha=0.9, label="RD (full Jacobian; red = differs)")
    ax1.axhline(1.0, color="k", ls="--", lw=1.0, alpha=0.6, label="RD = 1 (generic 2nd order)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=50, ha="right", fontsize=8.2)
    ax1.set_ylabel("Number of relevant directions (Re ω < 0)")
    ax1.set_title("(a) O(Φ⁶) LPA: Schur Complement vs Full Jacobian")
    ax1.set_ylim(0, 6.2)
    ax1.legend(fontsize=7.8, loc="upper left")
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): Sextic boundedness V6_min(I1=1) (symlog)
    v6s = [audit[nfk][lbl]["v6_min"] for nfk, lbl in order]
    c_v6 = ["#54A24B" if v > 0 else "#E45756" for v in v6s]
    ax2.bar(x, v6s, color=c_v6, alpha=0.88, edgecolor="k", lw=0.4)
    ax2.axhline(0.0, color="k", lw=1.0)
    ax2.set_yscale("symlog", linthresh=0.02)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=50, ha="right", fontsize=8.2)
    ax2.set_ylabel("min_{I₁=1} V₆(Φ)  [symlog]")
    ax2.set_title("(b) Sextic Boundedness-From-Below (green > 0, red < 0)")
    ax2.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(HERE / "fig1_lpa_full_vs_red.png", dpi=180)
    plt.close(fig)


def make_fig2(lnf, audit):
    """(a) Asymptotic large-Nf scaling of spiral eigenvalue & min eig(J_mm) along C~^{Nf}_1.
       (b) Direct IR RG ODE spiral trajectory around C~6_1 (proving RD_full=3 dynamically!).
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))

    nfs = sorted([int(k) for k in lnf["Ctilde"].keys()])
    re_sp, im_sp, min_mm = [], [], []
    for nf in nfs:
        d = lnf["Ctilde"][str(nf)]
        cx = [z for z in d["ev_full"] if abs(z[1]) > 1e-6]
        re_sp.append(-cx[0][0])  # plot -Re(omega) > 0 for Nf >= 4
        im_sp.append(abs(cx[0][1]))
        min_mm.append(min(z[0] for z in d["ev_mm"]))

    mask_neg = [nf >= 4 for nf in nfs]
    nfs_n = np.array([nf for nf, m in zip(nfs, mask_neg) if m], dtype=float)
    re_n = np.array([r for r, m in zip(re_sp, mask_neg) if m])
    ax1.loglog(nfs_n, re_n, "o-", color="#E45756", label="-Re(ω_spiral)  [~ 15 / N_f²]")
    ax1.loglog(nfs, im_sp, "s-", color="#4C78A8", label="|Im(ω_spiral)|  [~ 7.75 / N_f]")
    ax1.loglog(nfs, min_mm, "^--", color="#54A24B", label="min Re eig(J_mm)  [~ N_f⁻⁴]")
    # Guide slopes
    ref = np.array([10.0, 1000.0])
    ax1.loglog(ref, 15.0 / ref**2, ":", color="#E45756", alpha=0.6)
    ax1.loglog(ref, 7.75 / ref, ":", color="#4C78A8", alpha=0.6)
    ax1.set_xlabel("N_f")
    ax1.set_ylabel("Eigenvalue magnitude")
    ax1.set_title("(a) C̃^{N_f} Full-Space Spiral & J_mm Collapse (N_f = 4..1000)")
    ax1.legend(fontsize=8.2)
    ax1.grid(True, which="both", alpha=0.25)

    # Panel (b): Direct IR flow around C~6_1
    b6 = f24.load_nf_betas(6)
    sp6 = f24.COUPLING_SPECS[6]
    names = sp6["relevant"] + sp6["marginal"]
    syms = [sp.Symbol(n, real=True) for n in names]
    exprs = [b6[n] for n in names]
    fb = sp.lambdify(syms, exprs, "numpy")
    fj = sp.lambdify(syms, sp.Matrix(exprs).jacobian(syms), "numpy")
    g0 = np.array([audit["Nf6"]["C~6_1"]["couplings"][n] for n in names], dtype=float)
    g0 = root(lambda z: fb(*z), g0, jac=lambda z: fj(*z), tol=1e-14).x
    J = np.array(fj(*g0), dtype=float)
    evals, evecs = np.linalg.eig(J)
    idx = [i for i, z in enumerate(evals) if z.real < -1e-6 and z.imag > 1e-4][0]
    lam = evals[idx]; v = evecs[:, idx]
    u0 = v.real / np.linalg.norm(v.real)
    eps = 1e-5
    s_eval = np.linspace(0.0, 5.0, 400)
    ivp = solve_ivp(lambda s, g: -np.array(fb(*g), dtype=float), (0.0, 5.0),
                    g0 + eps * u0, t_eval=s_eval, method="Radau", rtol=1e-11, atol=1e-14)
    dg = ivp.y.T - g0[None, :]
    lin = np.array([eps * np.real(np.exp(-lam * s) * (v / np.linalg.norm(v.real))) for s in s_eval])
    # Project onto (dG2, dG3) plane normalized by eps
    ig2, ig3 = names.index("G2"), names.index("G3")
    ax2.plot(dg[:, ig2] / eps, dg[:, ig3] / eps, "-", color="#E45756", lw=1.8, label="Nonlinear IR ODE (s = 0 → 5)")
    ax2.plot(lin[:, ig2] / eps, lin[:, ig3] / eps, "--", color="k", lw=1.0, alpha=0.8, label="Linear exp(-ω_spiral s)")
    ax2.plot(dg[0, ig2] / eps, dg[0, ig3] / eps, "go", ms=6, label="Start (s = 0)")
    ax2.plot(dg[-1, ig2] / eps, dg[-1, ig3] / eps, "rs", ms=6, label="End (s = 5, ×1.85)")
    ax2.set_xlabel("δḡ₂ / ε")
    ax2.set_ylabel("δḡ₃ / ε")
    ax2.set_title("(b) C̃⁶₁ Outward IR Spiral (ω = -0.1764 + 1.4230 i)")
    ax2.legend(fontsize=8.0, loc="best")
    ax2.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(HERE / "fig2_large_nf_and_ir_spiral.png", dpi=180)
    plt.close(fig)


def make_fig3(audit, master, fup):
    """Compare real part of the complex spiral eigenpair Re(omega_spiral) across
    Litim LPA, Litim LPA'(min), Smooth-exp LPA, Smooth-exp LPA'(min), and A3_1* LPA'(zero),
    plus FP#7 saddle-node curve!
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))

    def get_spiral_re(eigs):
        cx = [z for z in eigs if abs(z[1]) > 0.5]
        if not cx:
            return np.nan
        # pick one with smallest |Re| among large-Im (>1.0) pairs (for A3_1*, smallest Re with |Im|>2.5)
        cx_big = [z for z in cx if abs(z[1]) > 1.2]
        if not cx_big: cx_big = cx
        cx_big.sort(key=lambda z: z[0])
        return cx_big[0][0]

    cats = ["N_f=3\nA³₁*", "N_f=3\nC̃³₂", "N_f=4\nC̃⁴₂", "N_f=4\nÃ⁴₂", "N_f=5\nC̃⁵₁", "N_f=6\nC̃⁶₁"]
    keys = [("Nf3", "A3_1*"), ("Nf3", "C~3_2"), ("Nf4", "C~4_2"), ("Nf4", "A~4_2"), ("Nf5", "C~5_1"), ("Nf6", "C~6_1")]
    x = np.arange(len(cats))
    w = 0.2
    s_llpa = [get_spiral_re(audit[nf][k]["eigs_full"]) for nf, k in keys]
    s_lmin = [get_spiral_re(master["part1_lpap6"][nf]["min"][k]["eigs_full"]) for nf, k in keys]
    s_elpa = [get_spiral_re(master["part2_exp6"][nf]["lpa"][k]["eigs_full"]) for nf, k in keys]
    s_emin = [get_spiral_re(master["part2_exp6"][nf]["min"][k]["eigs_full"]) for nf, k in keys]

    ax1.bar(x - 1.5*w, s_llpa, width=w, color="#4C78A8", label="Litim LPA (O(Φ⁶))")
    ax1.bar(x - 0.5*w, s_lmin, width=w, color="#72B7B2", label="Litim LPA' (min)")
    ax1.bar(x + 0.5*w, s_elpa, width=w, color="#F58518", label="Smooth-exp LPA")
    ax1.bar(x + 1.5*w, s_emin, width=w, color="#E45756", label="Smooth-exp LPA' (min)")
    ax1.axhline(0.0, color="k", lw=1.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.8)
    ax1.set_ylabel("Re(ω_spiral)  [< 0 = relevant!]")
    ax1.set_title("(a) Regulator & LPA' Sensitivity of Spiral Mode")
    ax1.legend(fontsize=7.8, loc="upper right")
    ax1.grid(axis="y", alpha=0.25)

    # Panel (b): FP#7 backward xi homotopy showing saddle-node fold at xi=0.775!
    path = [p for p in fup["fp7_audit"]["xi_backward"] if p["ok"]]
    xis = [p["xi"] for p in path]
    etas = [p["eta_eff"] for p in path]
    m2s = [p["M2"] for p in path]
    ax2.plot(xis, etas, "o-", color="#E45756", ms=4.5, label="Effective η_eff = ξ η_π(σ₀)")
    ax2.plot(xis, [-m for m in m2s], "s--", color="#4C78A8", ms=4.0, label="-m̄²")
    ax2.axhline(0.2, color="gray", ls=":", lw=1.0, label="η = 1/5 (b becomes irrelevant)")
    ax2.axvline(0.775, color="k", ls="-.", lw=1.0, alpha=0.7, label="Fold (ξ ≈ 0.775)")
    ax2.set_xlabel("η-homotopy parameter ξ  (0 = LPA, 1 = LPA')")
    ax2.set_ylabel("Value")
    ax2.set_title("(b) N_f=3 Large-η FP#7 (RD=1) Fold Disappearance")
    ax2.set_xlim(0.65, 1.03)
    ax2.legend(fontsize=7.8, loc="upper left")
    ax2.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(HERE / "fig3_beyond_lpa_and_truncation.png", dpi=180)
    plt.close(fig)


def main():
    audit = json.loads((HERE / "lpa_2404_audit.json").read_text())
    lnf = json.loads((HERE / "large_nf_and_ir_flow.json").read_text())
    master = json.loads((HERE / "master_beyond_lpa_v2.json").read_text())
    fup = json.loads((HERE / "followup_critical_checks.json").read_text())
    make_fig1(audit)
    make_fig2(lnf, audit)
    make_fig3(audit, master, fup)
    print("Generated fig1, fig2, fig3 in", HERE)


if __name__ == "__main__":
    main()
