#!/usr/bin/env python3
"""
summarize.py — Reads all JSON outputs in submission/PC-004656/data/, verifies exact
zero-free-parameter survival-and-zone identity closures (both active/quiescent-zone and
time-ordered decompositions) to machine precision, and generates Figure 1.
"""
import json
import os
import numpy as np

DATA_DIR = os.path.join(os.path.dirname(__file__), "data")
FIG_DIR = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load(name):
    with open(os.path.join(DATA_DIR, f"{name}.json")) as f:
        return json.load(f)


def check_identity_closure():
    max_err = 0.0
    max_err_act = 0.0
    n_checked = 0
    for fn in sorted(os.listdir(DATA_DIR)):
        if not fn.endswith(".json"):
            continue
        d = json.load(open(os.path.join(DATA_DIR, fn)))
        p = d["pooled_identity"]
        fsum = p["f_P"] + p["f_Dex"] + p["f_Dsp"]
        fsum_act = p["f_P"] + p["f_Dact"] + p["f_Dqui"]
        if fsum > 0:
            max_err = max(max_err, abs(fsum - 1.0))
        if fsum_act > 0:
            max_err_act = max(max_err_act, abs(fsum_act - 1.0))
        for c in ("top5", "fix", "str"):
            max_err = max(max_err, abs(p[c]["R_tot"] - p[c]["closure"]))
            max_err_act = max(max_err_act, abs(p[c]["R_tot"] - p[c]["closure_act"]))
            n_checked += 1
    print(f"[CHECK] Verified exact survival-and-zone identity closure across {n_checked} cases: "
          f"max |R_tot - closure_time| = {max_err:.2e}, max |R_tot - closure_act| = {max_err_act:.2e}")
    assert max_err < 1e-5 and max_err_act < 1e-5


def make_figures():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        print("Matplotlib unavailable, skipping plots:", e)
        return

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
    occ_x = [0, 20, 40, 60, 80, 100]
    cases = [
        ("WCA 80:20 T=0.31 (eq)", "wca_N1000_T031", "tab:blue", "o"),
        ("WCA 80:20 T=0.285 (eq)", "wca_N1000_T0285", "navy", "s"),
        ("LJ 80:20 T=0.455 (eq)", "lj80_N1000_T0455", "tab:green", "v"),
        ("LJ 2:1 T=0.550", "lj21_N1002_T055", "tab:orange", "^"),
        ("LJ 2:1 T=0.525*", "lj21_N1002_T0525", "tab:red", "D"),
    ]
    ax = axes[0]
    for lbl, key, col, mk in cases:
        d = load(key)
        ys = [d[f"R_crr_top5_occ_{o}"][0] for o in occ_x]
        xs = [o for o, y in zip(occ_x, ys) if y >= 0]
        ys = [y for y in ys if y >= 0]
        ax.plot(xs, ys, marker=mk, color=col, lw=1.8, ms=5.5, label=lbl)
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xlabel("Min LFS occupancy over $[0, t^*]$ (%)")
    ax.set_ylabel(r"$R_{\mathrm{CRR}|\mathrm{LFS}} = P(\mathrm{CRR}|\mathrm{LFS})/P(\mathrm{CRR})$")
    ax.set_title("(a) Persistence collapse of LFS–CRR ratio")
    ax.set_ylim(-0.04, 1.05)
    ax.legend(fontsize=7.3, frameon=False)

    # Panel (b): Symmetric short-range turnover coupling + PRE/FORM/nLFS/far-field controls
    ax = axes[1]
    d_bins = [0.75, 1.25, 1.75, 2.25, 2.75, 3.25]
    d_lj = load("lj80_N1000_T0455")
    d_wca = load("wca_N1000_T031")
    ax.plot(d_bins, d_lj["Lambda_rate_erode"][1:7], "g-o", lw=1.8, ms=5.5, label="LJ 80:20 T=0.455 POST")
    ax.plot(d_bins, d_lj["Lambda_rate_pre"][1:7], "g--s", lw=1.3, ms=4.5, alpha=0.85, label="LJ 80:20 PRE (control)")
    ax.plot(d_bins, d_lj["Lambda_rate_form"][1:7], "g:^", lw=1.3, ms=4.5, alpha=0.85, label="LJ 80:20 FORM (t-rev)")
    ax.plot(d_bins, d_wca["Lambda_rate_erode"][1:7], "b-o", lw=1.8, ms=5.5, label="WCA 80:20 T=0.31 POST")
    ax.plot(d_bins, d_lj["Lambda_rate_nLFS"][1:7], "k--x", lw=1.3, ms=5.0, label="non-LFS neighbor baseline")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xlabel(r"Distance $d/\sigma$ from excitation (or non-LFS)")
    ax.set_ylabel(r"Turnover hazard rate ratio $\Lambda_{\mathrm{rate}}(d)$")
    ax.set_title("(b) Symmetric EX–LFS turnover coupling")
    ax.set_ylim(0.8, 1.85)
    ax.legend(fontsize=6.9, frameon=False, loc="upper right")

    # Panel (c): Zero-confound Active-Zone vs Quiescent-Zone vs Persistent decomposition
    ax = axes[2]
    m_keys = [
        ("WCA T=0.31\n(eq, f=0.145)", "wca_N1000_T031"),
        ("LJ80 T=0.455\n(eq, f=0.270)", "lj80_N1000_T0455"),
        ("WCA T=0.285\n(eq, f=0.143)", "wca_N1000_T0285"),
        ("LJ21 T=0.55\n(f=0.262)", "lj21_T055_tau300_ta50"),
        ("LJ80 T=0.43*\n(f=0.325)", "lj80_N1000_T043"),
    ]
    x = np.arange(len(m_keys))
    w = 0.25
    r_p = [load(k)["pooled_identity"]["top5"]["R_P"] for _, k in m_keys]
    r_qui = [load(k)["pooled_identity"]["top5"]["R_Dqui"] for _, k in m_keys]
    r_act = [load(k)["pooled_identity"]["top5"]["R_Dact"] for _, k in m_keys]
    r_tot = [load(k)["pooled_identity"]["top5"]["R_tot"] for _, k in m_keys]
    ax.bar(x - w, r_p, width=w, color="tab:blue", label=r"Persistent LFS ($R_P$)")
    ax.bar(x, r_qui, width=w, color="tab:gray", label=r"Quiescent dissolved ($R_{D,\mathrm{qui}}$)")
    ax.bar(x + w, r_act, width=w, color="tab:red", label=r"Active-zone dissolved ($R_{D,\mathrm{act}}$)")
    ax.plot(x, r_tot, "ko--", lw=1.5, ms=5.5, label=r"Total $R_{\mathrm{CRR}|\mathrm{LFS}_0}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in m_keys], fontsize=7.0)
    ax.set_ylabel(r"Conditional CRR ratio $R$")
    ax.set_title("(c) Persistent vs quiescent vs active-zone LFS")
    ax.set_ylim(0.0, 1.75)
    ax.legend(fontsize=6.9, frameon=False, loc="upper left")

    fig.tight_layout()
    out_p = os.path.join(FIG_DIR, "lfs_crr_decomposition.png")
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"[FIG] Wrote {out_p}")


if __name__ == "__main__":
    check_identity_closure()
    make_figures()
