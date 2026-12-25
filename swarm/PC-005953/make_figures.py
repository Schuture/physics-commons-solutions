"""Generate publication-quality figures for PC-005953 in submission/PC-005953/."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deep_analysis import load_refined, roc_auc

OUT = "submission/PC-005953"
DATA = f"{OUT}/data"

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "legend.fontsize": 8.5, "figure.dpi": 180, "savefig.bbox": "tight",
})

def fig1_phase_diagram(rows):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), sharey=True)
    for ax, tag, title in [
        (axes[0], "MgO_phi0",  r"MgO $\varphi = 0^\circ$ ($\Gamma$–X)"),
        (axes[1], "MgO_phi45", r"MgO $\varphi = 45^\circ$ ($\Gamma$–K)"),
    ]:
        sub = [r for r in rows if r["tag"] == tag]
        lams = np.array(sorted(set(r["lam_nm"] for r in sub)))
        Fs = np.array(sorted(set(r["F0"] for r in sub)))
        Z = np.full((len(Fs), len(lams)), np.nan)
        Xi = np.full((len(Fs), len(lams)), np.nan)
        Fbl = np.full((len(Fs), len(lams)), np.nan)
        gK = np.full((len(Fs), len(lams)), np.nan)
        for r in sub:
            i = np.where(Fs == r["F0"])[0][0]
            j = np.where(lams == r["lam_nm"])[0][0]
            Z[i, j] = max(r["z"], 0.05)
            Xi[i, j] = r["Xi_AS_eff"]
            Fbl[i, j] = r["F_bloch"]
            gK[i, j] = r["gamma_K"]
        # Use pcolormesh on centered edges
        pcm = ax.pcolormesh(lams, Fs * 51.422, Z, norm=LogNorm(vmin=0.1, vmax=15.0),
                            cmap="RdYlBu_r", shading="nearest")
        # Mark smooth trajectory-avg AC-Stark contour chi_AS_eff = 0.0028 (representative onset)
        cs_xi = ax.contour(lams, Fs * 51.422, Xi, levels=[0.8, 1.5], colors="black", linewidths=[1.6, 1.0], linestyles=["-", "--"], alpha=0.85)
        # Also plot failing contours F_bloch = 3, 5
        cs_fb = ax.contour(lams, Fs * 51.422, Fbl, levels=[3.0, 5.0], colors="cyan", linewidths=1.3, linestyles=":")
        ax.clabel(cs_fb, fmt={3.0: r"$\mathcal{F}=3$", 5.0: "5"}, fontsize=8, inline=True)
        # Plot legend-proxy note via title/legend instead of crowded contour labels
        ax.plot([], [], "k-", lw=1.6, label=r"$\Xi_{\rm AS}^{\rm eff}=0.8$")
        ax.plot([], [], "k--", lw=1.0, label=r"$\Xi_{\rm AS}^{\rm eff}=1.5$")
        ax.plot([], [], "c:", lw=1.3, label=r"$\mathcal{F}=3,5$")
        if tag == "MgO_phi0":
            ax.legend(fontsize=7.2, loc="upper right", framealpha=0.85)
        # Highlight exact markers where |P-P0| > sigma_retrieval
        for r in sub:
            m = "x" if r["fail"] else "o"
            fc = "white" if not r["fail"] else "black"
            ax.scatter(r["lam_nm"], r["F0"] * 51.422, s=26, marker=m, color=fc, linewidths=1.0, zorder=5)
        ax.set_xlabel(r"Drive wavelength $\lambda$ (nm)")
        ax.set_title(title)
        ax.set_xticks(lams)
    axes[0].set_ylabel(r"Peak field $F_0$ (V/$\mathrm{\AA}$)")
    cb = fig.colorbar(pcm, ax=axes, shrink=0.92, pad=0.02)
    cb.set_label(r"$|P_{\rm full} - P_0| / \sigma_{\rm retrieval}$ ($\sigma_\Phi = 0.10$ rad)")
    fig.suptitle(r"Failure boundary of field-free band-gap reconstruction in rocksalt MgO ($E_{g0}=7.8$ eV)")
    fig.savefig(f"{OUT}/fig1_phase_diagram.png")
    plt.close(fig)

def fig2_collapse(rows):
    off = [r for r in rows if r["eg_over_w"] >= 5.5 and r["pop_end"] < 0.25 and r["phase_slip"] == 0]
    mp  = [r for r in rows if r["eg_over_w"] < 5.5 and r["pop_end"] < 0.25 and r["phase_slip"] == 0]
    hi  = [r for r in rows if r["eg_over_w"] >= 5.5 and r["pop_end"] >= 0.25 and r["phase_slip"] == 0]

    fig, axes = plt.subplots(2, 2, figsize=(10.2, 8.0))
    panels = [
        (axes[0,0], "dE_AS_eff_ev", r"$\Delta E_g^{\rm AS,eff}$ (eV)", r"(a) Trajectory-avg AC-Stark shift ($P_{\rm ad}$ & $P_{\rm full}$)"),
        (axes[0,1], "dE_kane_ev",   r"$\Delta E_g^{\rm Kane} = \frac{\eta_R^2 E_{g0}}{1-(\omega/E_{g0})^2} S(4\xi_F^2)$ (eV)", r"(b) Closed-form 4-variable Kane law"),
        (axes[1,0], "F_bloch",      r"Bloch/Floquet $\mathcal{F} = F_0 a / \omega$", r"(c) Floquet parameter (arXiv:2507.03791)"),
        (axes[1,1], "inv_gamma_K",  r"Inverse Keldysh parameter $1/\gamma_K$", r"(d) Inverse Keldysh parameter"),
    ]
    for ax, key, xl, title in panels:
        if key.startswith("dE_"):
            ax.scatter([r[key] for r in off], [r["dPa"] for r in off], s=18, alpha=0.55, color="#1f77b4", marker="^", label=r"Adiabatic-Stark $P_{\rm ad}-P_0$")
        ax.scatter([r[key] for r in off], [r["dP"] for r in off], s=26, alpha=0.85, color="#d62728", marker="o", label=r"$P_{\rm full}-P_0$ ($E_g/\omega \geq 5.5$)")
        ax.scatter([r[key] for r in mp],  [r["dP"] for r in mp],  s=30, alpha=0.85, color="#9467bd", marker="s", label=r"Low-order MP ($E_g/\omega < 5.5$)")
        ax.scatter([r[key] for r in hi],  [r["dP"] for r in hi],  s=26, alpha=0.7,  color="#ff7f0e", marker="D", label=r"High depletion ($f_c \geq 0.25$)")
        ax.scatter([r[key] for r in off], [r["dPu"] for r in off], s=10, alpha=0.65, color="#2ca02c", marker=".", label=r"Control $P_{\rm undr}-P_0$")
        if key == "dE_AS_eff_ev":
            xx = np.linspace(0, 0.14, 50)
            ax.plot(xx, xx, "k--", lw=1.3, label=r"$y = x$ (0 free params)")
        elif key == "dE_kane_ev":
            xx = np.linspace(0, 0.22, 50)
            ax.plot(xx, 0.62 * xx, "k--", lw=1.3, label=r"$y = 0.62\,x$ (NNN factor)")
        ax.axhline(0, color="gray", lw=0.6)
        ax.set_xlabel(xl)
        ax.set_ylabel(r"Retrieved gap bias $P - P_0$ (eV)")
        ax.set_title(title)
        ax.set_ylim(-0.12, 0.42)
        ax.grid(alpha=0.25)
    axes[0,0].legend(loc="upper left", frameon=True, fontsize=7.5)
    fig.subplots_adjust(hspace=0.40, wspace=0.24, top=0.90)
    fig.suptitle(r"Collapse of retrieved band-gap error across $(F_0, \omega, \varphi, E_{g0}, d_0)$ (186 points)")
    fig.savefig(f"{OUT}/fig2_collapse.png")
    plt.close(fig)

def fig3_mechanisms_roc(rows):
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # (a) Fixed F0 = 0.021 a.u., phi = 0 across wavelength
    ax = axes[0]
    sl = sorted([r for r in rows if r["tag"] == "MgO_phi0" and abs(r["F0"] - 0.021) < 1e-4], key=lambda x: x["lam_nm"])
    lams = [r["lam_nm"] for r in sl]
    ax.plot(lams, [r["dP"] for r in sl], "o-", color="#d62728", lw=1.8, label=r"$P_{\rm full} - P_0$")
    ax.plot(lams, [r["dPa"] for r in sl], "^--", color="#1f77b4", lw=1.5, label=r"$P_{\rm ad} - P_0$")
    ax.plot(lams, [r["dE_AS_eff_ev"] for r in sl], "k-", lw=1.4, label=r"$\Delta E_g^{\rm AS,eff}$ (0-param)")
    ax.plot(lams, [r["dE_AS0_ev"] for r in sl], "gray", ls=":", lw=1.4, label=r"$\Delta E_g^{\rm AS,0}$ ($\Gamma$-pt)")
    ax.plot(lams, [r["dPu"] for r in sl], "s-", color="#2ca02c", lw=1.2, label=r"$P_{\rm undr} - P_0$ (ctrl)")
    ax.set_xlabel(r"Wavelength $\lambda$ (nm) at fixed $F_0 = 1.08$ V/$\mathrm{\AA}$")
    ax.set_ylabel(r"Gap bias $P - P_0$ (eV)")
    ax.set_title(r"(a) Inverse-$\lambda$ suppression & MP resonance")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(alpha=0.25)

    # (b) ROC curves on off-resonant clean (N=129) for FULL failure |P-P0|>sig0
    ax = axes[1]
    off = [r for r in rows if r["eg_over_w"] >= 5.5 and r["pop_end"] < 0.25 and r["phase_slip"] == 0]
    y = np.array([r["fail"] for r in off])
    for key, lab, col, ls in [
        ("Xi_AS_eff", r"$\Xi_{\rm AS}^{\rm eff}$", "#d62728", "-"),
        ("Xi_kane",   r"$\Xi_{\rm Kane}$",         "#9467bd", "--"),
        ("Xi_AS0",    r"$\Xi_{\rm AS,0}$",         "#1f77b4", "-."),
        ("pop_end",   r"CB pop $f_c$",             "#ff7f0e", ":"),
        ("inv_gamma_K", r"$1/\gamma_K$",           "#2ca02c", "-."),
        ("F_bloch",   r"$\mathcal{F}=F_0a/\omega$","gray",    ":"),
    ]:
        s = np.array([r[key] for r in off])
        auc = roc_auc(y, s)
        thrs = np.sort(np.unique(s))[::-1]
        tpr = [np.mean(s[y==1] >= t) for t in thrs]
        fpr = [np.mean(s[y==0] >= t) for t in thrs]
        ax.plot([0]+fpr+[1], [0]+tpr+[1], color=col, ls=ls, lw=1.7, label=f"{lab} (AUC={auc:.3f})")
    ax.plot([0,1],[0,1], "k:", lw=0.8)
    ax.set_xlabel("False Positive Rate")
    ax.set_ylabel("True Positive Rate")
    ax.set_title(r"(b) ROC for $|P_{\rm full}-P_0|>\sigma_{\rm ret}$ ($N=129$)")
    ax.legend(fontsize=7.3, loc="lower right")
    ax.grid(alpha=0.25)

    # (c) Dressing-off control & interband-only check at lam=1300 nm, phi=0
    ax = axes[2]
    s13 = sorted([r for r in rows if r["tag"] == "MgO_phi0" and r["lam_nm"] == 1300], key=lambda x: x["F0"])
    Fva = [r["F_VA"] for r in s13]
    ax.plot(Fva, [r["dP"] for r in s13], "o-", color="#d62728", lw=1.8, label=r"$P_{\rm full} - P_0$")
    ax.plot(Fva, [r["dP_inter"] for r in s13], "v--", color="#ff7f0e", lw=1.5, label=r"$P_{\rm inter} - P_0$ (interband)")
    ax.plot(Fva, [r["dPa"] for r in s13], "^-.", color="#1f77b4", lw=1.4, label=r"$P_{\rm ad} - P_0$")
    ax.plot(Fva, [r["dPu"] for r in s13], "s-", color="#2ca02c", lw=1.6, label=r"$P_{\rm undr} - P_0$ (ctrl)")
    ax.fill_between(Fva, [-r["sig0"] for r in s13], [r["sig0"] for r in s13], color="gray", alpha=0.18, label=r"$\pm\sigma_{\rm retrieval}$")
    ax.set_xlabel(r"Peak field $F_0$ (V/$\mathrm{\AA}$) at $\lambda=1300$ nm")
    ax.set_ylabel(r"Gap bias $P - P_0$ (eV)")
    ax.set_title(r"(c) Dressing-off & interband controls")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{OUT}/fig3_mechanisms_and_control.png")
    plt.close(fig)

def fig4_multiband_conv():
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # (a) Converged 2D (001) (24x32) vs 1D (64) at 1300 nm (dPhi_FU & dPhi_AU)
    ax = axes[0]
    p2d = f"{DATA}/converged_2d_1300.json"
    p1d = f"{DATA}/suite1a_phi0_fine.json"
    if os.path.exists(p2d):
        s2d = json.load(open(p2d))
        for phi_d, col, mk in [(0.0, "#d62728", "o"), (45.0, "#1f77b4", "s")]:
            sub = sorted([r for r in s2d if abs(r["phi_deg"]-phi_d)<0.1], key=lambda x: x["F0"])
            if sub:
                ax.plot([r["F0"]*51.422 for r in sub], [r["rms_dphi_fu"] for r in sub], f"{mk}-", color=col, lw=1.6, label=rf"2D $24\times 32$ $\varphi={phi_d:.0f}^\circ$ (Full)")
                ax.plot([r["F0"]*51.422 for r in sub], [r["rms_dphi_au"] for r in sub], f"{mk}--", color=col, lw=1.1, alpha=0.75, label=rf"2D $24\times 32$ $\varphi={phi_d:.0f}^\circ$ (Adia)")
    if os.path.exists(p1d):
        s1d = sorted([r for r in json.load(open(p1d)) if r["lam_nm"]==1300 and 0.011<=r["F0"]<=0.026], key=lambda x: x["F0"])
        ax.plot([r["F0"]*51.422 for r in s1d], [r["rms_dphi_fu"] for r in s1d], "k^:", lw=1.3, label=r"1D $N_k=64$ $\varphi=0^\circ$ (Full)")
    ax.set_xlabel(r"Peak field $F_0$ (V/$\mathrm{\AA}$) at 1300 nm")
    ax.set_ylabel(r"RMS phase shift $|\Delta\Phi_{\rm full-undr}|$ (rad)")
    ax.set_title(r"(a) Converged 2D $(001)$ vs 1D")
    ax.legend(fontsize=7.0, loc="upper left")
    ax.grid(alpha=0.25)

    # (b) 7-band MgO CB1-CB2 shift scan (800 nm, F0=0.020) & KP-TDSE (nb_act=3)
    ax = axes[1]
    p3b = f"{DATA}/suite3b_7band.json"
    p7w = f"{DATA}/sevenband_wide.json"
    if os.path.exists(p3b):
        s3b = json.load(open(p3b))
        cb_pts = {}
        for r in s3b:
            if r["lam_nm"]==800 and abs(r["F0"]-0.020)<1e-4 and r["deph_cb"]==0:
                cb_pts[r["cb2_ev"]] = r["fit_full"]["P"] - 7.8
        if os.path.exists(p7w):
            for r in json.load(open(p7w)):
                if r["lam_nm"]==800 and abs(r["F0"]-0.020)<1e-4 and r["deph_cb"]==0:
                    cb_pts[r["cb2_ev"]] = r["fit_full"]["P"] - 7.8
        xs = sorted(cb_pts.keys())
        ys = [cb_pts[x] for x in xs]
        ax.plot([1.267 + x for x in xs], ys, "o-", color="#d62728", lw=1.8, label=r"7-band MgO (800 nm, $F_0=1.03$ V/$\mathrm{\AA}$)")
        ax.axvline(1.550, color="gray", ls=":", lw=1.2, label=r"$\Delta_{12}(X)=\hbar\omega_{800}$")
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xlabel(r"$\Delta_{12}(X) = \varepsilon_{\rm CB2}(X)-\varepsilon_{\rm CB1}(X)$ (eV)")
    ax.set_ylabel(r"Retrieved gap bias $P_{\rm full} - P_0$ (eV)")
    ax.set_title(r"(b) 7-band CB1–CB2 Floquet sign flip")
    ax.legend(fontsize=7.3, loc="lower right")
    ax.grid(alpha=0.25)

    # (c) Convergence of dP at lam=1300 nm, F0=0.018 a.u.
    ax = axes[2]
    p5 = f"{DATA}/suite5_convergence.json"
    if os.path.exists(p5):
        s5 = json.load(open(p5))
        series = [
            ("Nk", [r["nk"][0] for r in s5["Nk"]], [r["fit_full"]["P"]-7.8 for r in s5["Nk"]], "o-", "#1f77b4", r"$N_k$ (32–256)"),
            ("spc", [r["spc"] for r in s5["spc"]], [r["fit_full"]["P"]-7.8 for r in s5["spc"]], "s--", "#d62728", r"steps/cyc (64–512)"),
            ("Nc", [r["Nc"] for r in s5["Nc"]], [r["fit_full"]["P"]-7.8 for r in s5["Nc"]], "^-.", "#2ca02c", r"$N_c$ (10–24)"),
            ("eps", [r["eps"] for r in s5["eps"]], [r["fit_full"]["P"]-7.8 for r in s5["eps"]], "D:", "#9467bd", r"SH $\epsilon$ (0.01–0.08)"),
        ]
        for _, xs, ys, st, col, lab in series:
            ax.plot(np.arange(len(xs)), ys, st, color=col, lw=1.5, label=lab)
        ax.set_xticks([0, 1, 2, 3])
        ax.set_xticklabels(["Level 1", "Level 2", "Level 3", "Finest"])
    ax.set_ylabel(r"$P_{\rm full} - P_0$ (eV) at 1300 nm, $F_0=0.018$")
    ax.set_title(r"(c) Numerical convergence")
    ax.legend(fontsize=7.3, loc="lower right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{OUT}/fig4_multiband_kp_conv.png")
    plt.close(fig)

if __name__ == "__main__":
    rows = load_refined()
    fig1_phase_diagram(rows)
    fig2_collapse(rows)
    fig3_mechanisms_roc(rows)
    fig4_multiband_conv()
    print("Saved fig1..fig4 to", OUT)
