#!/usr/bin/env python3
"""Generate publication-quality summary plots for PC-001896 (plasmon vertex corrections)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLS = [
    "model", "ref", "rs", "eta", "lam_ph", "ell", "T", "wp_EF", "qTF_kF",
    "Z_kF", "mstar_m", "lam0_fine", "lam0", "dlam_tri", "dlam_cr", "dlam_sig2",
    "dlam_sig2_Z", "dlam_sig2_chi", "dlam_tot", "lam_vc_vert", "lam_vc_full",
    "RV", "RV_vert", "Z2_kF", "dmu2", "ward_lhs", "ward_rhs", "ward_rel",
    "overlap", "nk", "nw", "nc", "nl", "np", "nm", "secs"
]

def load_rows(path):
    rows = []
    if not os.path.exists(path):
        return rows
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != len(COLS):
            continue
        d = {}
        for k, v in zip(COLS, parts):
            if k in ("model", "ref"):
                d[k] = v
            elif k in ("ell", "nk", "nw", "nc", "nl", "np", "nm"):
                d[k] = int(v)
            else:
                d[k] = float(v)
        rows.append(d)
    return rows

def main():
    rows = load_rows("all_results.dat")
    rpa_g0 = sorted([r for r in rows if r["model"] == "rpa" and r["ref"] == "g0"
                     and r["ell"] == 0 and abs(r["T"] - 0.01) < 1e-4 and r["nk"] == 12
                     and r["nm"] <= 50 and r["nw"] == 12], key=lambda x: x["rs"])
    # Include rs=0.5, 1.0, 2.0 from task-157 (nk=15, nm=108) if missing in nk=12
    have_rs = {round(r["rs"], 3) for r in rpa_g0}
    for r in rows:
        if (r["model"] == "rpa" and r["ref"] == "g0" and r["ell"] == 0
                and abs(r["T"] - 0.01) < 1e-4 and round(r["rs"], 3) not in have_rs and r["dlam_tri"] != 0):
            rpa_g0.append(r)
            have_rs.add(round(r["rs"], 3))
    rpa_g0.sort(key=lambda x: x["rs"])

    spp = sorted([r for r in rows if r["model"] == "spp_scan" and r["ref"] == "g0"
                  and r["dlam_tri"] != 0], key=lambda x: x["eta"])
    hol = sorted([r for r in rows if r["model"] == "holstein" and r["ref"] == "g0"
                  and r["dlam_tri"] != 0], key=lambda x: x["eta"])

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: 3D RPA lambda0 vs lambda_VC and components vs wp/EF
    ax = axes[0]
    wp = [r["wp_EF"] for r in rpa_g0]
    ax.plot(wp, [r["lam0"] for r in rpa_g0], "o-", color="#1f77b4", lw=2, label=r"1-loop ME $\lambda_0$")
    ax.plot(wp, [r["lam_vc_full"] for r in rpa_g0], "s-", color="#d62728", lw=2, label=r"Full VC $\lambda_{\mathrm{VC}}$")
    ax.plot(wp, [max(0.0, r["lam0"] + r["dlam_tot"]) for r in rpa_g0], "^--", color="#ff7f0e", lw=1.4, label=r"Pert. $\lambda_0 + \delta\lambda_{\mathrm{tot}}$")
    ax.axhline(1.0, color="k", ls=":", lw=1, alpha=0.6)
    ax.set_xlabel(r"$\hbar\omega_p / E_F = 0.941\,\sqrt{r_s^*}$")
    ax.set_ylabel(r"Leading $s$-wave eigenvalue $\lambda$")
    ax.set_title(r"(a) 3D RPA plasmon pairing ($T=0.01\,E_F$, $G_0W$)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.25)

    # Panel B: Vertex ratio R_V and fractional breakdown vs wp/EF
    ax = axes[1]
    ax.plot(wp, [r["RV"] for r in rpa_g0], "o-", color="k", lw=2, label=r"$R_V = |\delta\lambda_{\mathrm{tot}}|/\lambda_0$")
    ax.plot(wp, [-r["dlam_tri"]/r["lam0"] for r in rpa_g0], "s--", color="#2ca02c", label=r"$-\delta\lambda_{\mathrm{tri}}/\lambda_0$")
    ax.plot(wp, [-r["dlam_cr"]/r["lam0"] for r in rpa_g0], "^--", color="#9467bd", label=r"$-\delta\lambda_{\mathrm{cr}}/\lambda_0$")
    if spp:
        ax.plot([r["eta"] for r in spp], [r["RV"] for r in spp], "D:", color="#d62728", lw=1.5, label=r"SPP scan ($r_s^*=1$, var $\omega_0/E_F$)")
    if hol:
        ax.plot([r["eta"] for r in hol], [r["RV"] for r in hol], "v:", color="#17becf", lw=1.5, label=r"Holstein ($\lambda_{\mathrm{ph}}=0.5$)")
    ax.axhline(1.0, color="r", ls=":", lw=1, alpha=0.6)
    ax.set_xlabel(r"Boson ratio $\omega_B / E_F$")
    ax.set_ylabel(r"Relative 2nd-order correction")
    ax.set_title(r"(b) Breakdown of Migdal's theorem")
    ax.set_xlim(0, min(5.5, max(wp + [r["eta"] for r in spp]) + 0.2))
    ax.legend(fontsize=7.5, loc="best")
    ax.grid(alpha=0.25)

    # Panel C: Frequency-resolved pairing kernel collapse at rs*=2.0
    ax = axes[2]
    vc_path = "rpa2_test_vc.dat"
    if os.path.exists(vc_path):
        dat = np.loadtxt(vc_path)
        w = dat[:, 1]
        v1, vt, vc = dat[:, 2], dat[:, 3], dat[:, 4]
        ax.semilogx(w, v1, "o-", color="#1f77b4", lw=2, label=r"$V_1$ (RPA)")
        ax.semilogx(w, v1 + vt + vc, "s-", color="#d62728", lw=2, label=r"$V_1 + V_{\mathrm{tri}} + V_{\mathrm{cr}}$")
        ax.semilogx(w, vt, "^--", color="#2ca02c", lw=1.2, label=r"$V_{\mathrm{tri}}$")
        ax.semilogx(w, vc, "v--", color="#9467bd", lw=1.2, label=r"$V_{\mathrm{cr}}$")
        ax.axhline(0, color="k", lw=0.8, alpha=0.5)
        ax.set_xlabel(r"Matsubara frequency $\omega_n / E_F$")
        ax.set_ylabel(r"$s$-wave kernel $V(k_F,\omega_n; k_F,\omega_0)$")
        ax.set_title(r"(c) Retardation collapse ($r_s^*=2.0$, $\omega_p/E_F=1.33$)")
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig("fig_plasmon_vc.png", dpi=180)
    print("Saved fig_plasmon_vc.png")

if __name__ == "__main__":
    main()
