#!/usr/bin/env python3
"""Generate publication-quality diagnostic & result figures for PC-003806."""
import os, csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
FIGS = os.path.join(BASE, "figs")
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.5,
    "legend.fontsize": 7.4,
    "figure.dpi": 160,
})

def load_csv(name):
    p = os.path.join(DATA, name)
    if not os.path.exists(p): return []
    with open(p) as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        d = {}
        for k, v in r.items():
            try: d[k] = float(v)
            except Exception: d[k] = v
        out.append(d)
    return out

def is_conv(r):
    return abs(r.get("f_sum", 1.0) - 1.0) <= 0.05 and r.get("res", 0.0) <= 1e-5

# ---------- Fig 1: Benchmarks ----------
b1 = load_csv("bench_1d.csv")
fig, axes = plt.subplots(2, 2, figsize=(10.8, 8.2))

ax = axes[0, 0]
ts = [r for r in b1 if r["suite"] == "tau_sweep"]
if ts:
    x = [r["av_tau"] for r in ts]
    ax.loglog(x, [r["M_F"] for r in ts], "o-", label="FP2D (this work)")
    ax.loglog(x, [r["M_F_nebrin"] for r in ts], "s--", label="Nebrin+2025 Eq. (67)")
ax.set_xlabel(r"$a_v \tau_{\rm cl}$")
ax.set_ylabel(r"Force multiplier $M_F$")
ax.set_title(r"(a) Uniform Sphere Scaling ($p_d=0$, no recoil)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()

ax = axes[0, 1]
ps = [r for r in b1 if r["suite"] == "pd_sweep" and r["p_d"] > 0]
if ps:
    x = [r["p_d"] for r in ps]
    ax.loglog(x, [r["M_F"] for r in ps], "o-", label="FP2D (this work)")
    ax.loglog(x, [r["M_F_nebrin"] for r in ps], "s--", label="Nebrin+2025 Eq. (68)")
ax.axvline(4.374e-9, color="gray", ls=":", lw=1.5, label=r"Ceiling $A_{2\gamma}/3A_{{\rm Ly}\alpha}$")
ax.set_xlabel(r"Destruction probability $p_d$")
ax.set_ylabel(r"$M_F$")
ax.set_title(r"(b) Destruction Suppression ($\tau_{\rm cl}=10^{10}$, $T=10^3$ K)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()

ax = axes[1, 0]
fp_s = os.path.join(DATA, "fp_slab4.csv")
mc_s = os.path.join(DATA, "mc_slab4.csv")
if os.path.exists(fp_s) and os.path.exists(mc_s):
    d1 = np.loadtxt(fp_s, delimiter=",", skiprows=1)
    d2 = np.loadtxt(mc_s, delimiter=",", skiprows=1)
    ax.plot(d1[:,0], d1[:,2], "-", lw=2, label="FP2D slab (rms $|x|=3.86$)")
    ax.plot(d2[:,0], d2[:,1], "o", ms=3.2, alpha=0.8, label=r"MCRT1D $x_c=0$ (rms $|x|=3.96$)")
    ax.set_xlim(-10, 10)
    ax.set_ylim(0, 0.305)
ax.set_xlabel(r"Frequency shift $x = (\nu-\nu_0)/\Delta\nu_D$")
ax.set_ylabel(r"Normalized emergent flux $dF/dx$")
ax.set_title(r"(c) Neufeld Slab Spectrum ($\tau_0=10^4$, $T=10^3$ K)")
ax.grid(True, alpha=0.3)
ax.legend(loc="upper center", ncol=1, fontsize=7.2)

ax = axes[1, 1]
Q = 1e49; n0 = 1e4; T_i = 15000.0; aB = 2.59e-13 * (T_i/1e4)**-0.7
RS0 = (3*Q/(4*np.pi*n0*n0*aB))**(1/3)
pc = 3.085677581e18; yr = 3.15576e7
mu_i = 1.227 / 1.923
ci = math.sqrt(1.380649e-16 * T_i / (mu_i * 1.6735575e-24))
for Nr, mk, lbl in [(40, "^", "Nr=40 (-8.7%)"), (80, "o", "Nr=80 (-4.5%)"), (160, ".", "Nr=160 (-1.9%)")]:
    sp_p = os.path.join(DATA, f"spitzer_Nr{Nr}.csv")
    if os.path.exists(sp_p):
        sp = np.loadtxt(sp_p, delimiter=",", skiprows=1)
        ax.plot(sp[:,0], sp[:,1], mk, ms=3.5 if mk != "." else 4.2, alpha=0.85, label=f"RHD2D {lbl}")
t_grid = np.linspace(0, 50.0, 200)
R_an = RS0 * (1.0 + 1.75 * ci * t_grid*1e3*yr / RS0)**(4/7) / pc
ax.plot(t_grid, R_an, "k--", lw=1.6, label=r"Spitzer (1978), $\mu_i=0.638$")
ax.set_xlabel("Time [kyr]")
ax.set_ylabel(r"Ionization front radius $R_I$ [pc]")
ax.set_title("(d) RHD2D D-type Expansion Validation")
ax.grid(True, alpha=0.3)
ax.legend(loc="lower right")

fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig1_benchmarks.png"))
plt.close(fig)

# ---------- Fig 2: 2D Breakout Map (grid-converged BL) + Polar Slice ----------
g1 = load_csv("grid1_Mstar_NHI.csv")
if g1:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9))
    ax = axes[0]
    Ms_u = sorted(set(r["M*"] for r in g1))
    Np_t_u = sorted(set(r["Np_target"] for r in g1))
    Np_act_u = [np.median([r["Np"] for r in g1 if r["Np_target"] == nt]) for nt in Np_t_u]
    Z = np.full((len(Np_t_u), len(Ms_u)), np.nan)
    Z2604 = np.full_like(Z, np.nan)
    Z50 = np.full_like(Z, np.nan)
    for r in g1:
        if not is_conv(r): continue
        ii = Np_t_u.index(r["Np_target"]); jj = Ms_u.index(r["M*"])
        Z[ii, jj] = max(r["Edd_out"], 1e-4)
        Z50[ii, jj] = max(r["E50"], 1e-4)
        Z2604[ii, jj] = r["Edd_2604"]
    X_m, Y_n = np.meshgrid(Ms_u, np.log10(Np_act_u))
    pcm = ax.pcolormesh(X_m, Y_n, np.log10(Z), shading="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    fig.colorbar(pcm, ax=ax, label=r"$\log_{10}(\mathrm{Edd}_{\rm out})$ ($r>5$ au, pole)")
    ax.contour(X_m, Y_n, np.log10(Z), levels=[0.0], colors=["k"], linewidths=2.2)
    ax.contour(X_m, Y_n, np.log10(Z50), levels=[0.0], colors=["lime"], linewidths=1.6, linestyles=["--"])
    ax.contour(X_m, Y_n, np.log10(Z2604), levels=[0.0], colors=["gold"], linewidths=2.0, linestyles=[":"])
    ax.plot([], [], "k-", lw=2.2, label=r"2D FP (converged): $\mathrm{Edd}_{\rm out}=1$")
    ax.plot([], [], color="lime", ls="--", lw=1.6, label=r"2D FP (converged): $E_{50\,\rm au}=1$")
    ax.plot([], [], color="gold", ls=":", lw=2.0, label=r"Chen+2026 ($M_F=50$)")
    ax.set_xlabel(r"Protostellar mass $M_\star\ [M_\odot]$")
    ax.set_ylabel(r"Actual $\log_{10}(N_{\rm HI,pole}\ [\mathrm{cm}^{-2}])$")
    ax.set_title(r"(a) Grid-Converged Ly$\alpha$ Breakout Boundary ($\theta_c=20^\circ$)")
    ax.legend(loc="lower right", framealpha=0.92)

    ax = axes[1]
    mp = os.path.join(DATA, "map_M60_th20_N24.csv")
    if os.path.exists(mp):
        dm = np.loadtxt(mp, delimiter=",", skiprows=1)
        # Robustly infer (nr, nt) even with tightly clustered boundary-layer cells
        nt = 1
        while nt < len(dm) and dm[nt, 1] > dm[nt - 1, 1]:
            nt += 1
        nr = len(dm) // nt
        RR = dm[:nr*nt, 0].reshape(nr, nt)
        TT = dm[:nr*nt, 1].reshape(nr, nt)
        edd = np.clip(dm[:nr*nt, 8].reshape(nr, nt), 1e-4, 1e4)
        pcm2 = ax.pcolormesh(np.log10(RR), TT, np.log10(edd), shading="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
        fig.colorbar(pcm2, ax=ax, label=r"$\log_{10}(a_{{\rm Ly}\alpha}/g)$")
        ax.contour(np.log10(RR), TT, np.log10(edd), levels=[0.0], colors=["k"], linewidths=1.5)
        ax.axhline(20.0, color="cyan", ls="--", lw=1.6, label=r"Cavity wall $\theta_c=20^\circ$")
        ax.set_xlabel(r"$\log_{10}(r\ [\mathrm{au}])$")
        ax.set_ylabel(r"Polar angle $\theta$ [deg]")
        ax.set_title(r"(b) 2D Acceleration ($60\,M_\odot$, $N_{\rm HI,pole}=5.0\times 10^{23}$)")
        ax.legend(loc="upper right", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig2_breakout_map.png"))
    plt.close(fig)

# ---------- Fig 3: Ablation, Leakage, and MCRT Kinematics ----------
g3 = load_csv("grid3_ablation.csv")
g2 = load_csv("grid2_thetac_leakage.csv")
mc = load_csv("mcrt_2d_kinematics.csv")

fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5))
ax = axes[0]
if g3:
    for var, lbl, ls, mk in [
        ("full", "Full Nebrin+2025", "-", "o"),
        ("no_HI_coll", r"No H I $2p\to 2s$ coll.", "--", "s"),
        ("no_2p2s_no_H2", r"No $2p\to 2s$ / H$_2$", ":", "^"),
        ("recoil_off", "No atomic recoil", "-.", "x"),
        ("vout_50", r"$v_{\rm out}=50$ km/s", "-", "v"),
        ("vinfall_0.5", r"$v_{\rm in}=0.5\,v_{\rm ff}$", "--", "d"),
    ]:
        sub = sorted([r for r in g3 if r["variant"] == var and is_conv(r)], key=lambda q: q["Np"])
        if sub:
            ax.loglog([r["Np"] for r in sub], [max(r["E50"], 1e-4) for r in sub],
                      ls=ls, marker=mk, ms=4.6, lw=1.4, label=lbl)
    sub0 = sorted([r for r in g3 if r["variant"] == "full" and is_conv(r)], key=lambda q: q["Np"])
    if sub0:
        ax.loglog([r["Np"] for r in sub0], [r["Edd_2604"] for r in sub0], "k:", lw=1.8, label=r"Chen+2026 ($M_F=50$)")
ax.axhline(1.0, color="gray", ls="--", lw=1)
ax.set_xlabel(r"Actual $N_{\rm HI,pole}\ [\mathrm{cm}^{-2}]$")
ax.set_ylabel(r"Eddington ratio at 50 au ($E_{50}$)")
ax.set_title(r"(a) Microphysics Ablation ($60\,M_\odot$, $20^\circ$)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=6.9, loc="lower left")

ax = axes[1]
if g2:
    for thc in [10, 20, 30, 45]:
        sub = sorted([r for r in g2 if abs(r["thc"] - thc) < 0.1 and is_conv(r)], key=lambda q: q["Np"])
        if sub:
            omega_frac = 1.0 - math.cos(thc * math.pi / 180.0)
            beam = [(r["f_esc_pole"] / omega_frac) / max(r["f_esc"], 1e-30) for r in sub]
            ax.semilogx([r["Np"] for r in sub], beam, "o-", lw=1.5, label=rf"$\theta_c={thc}^\circ$")
ax.axhline(1.0, color="gray", ls=":")
ax.set_xlabel(r"Actual $N_{\rm HI,pole}\ [\mathrm{cm}^{-2}]$")
ax.set_ylabel(r"Polar beaming $(f_{\rm esc,pole}/\Omega_{\rm pole})/f_{\rm esc}$")
ax.set_title(r"(b) Anisotropic Polar Escape ($60\,M_\odot$)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()

ax = axes[2]
if mc:
    rot = sorted([r for r in mc if r["thc"]==20 and r["vout"]==0 and r["p_d"]==0 and r.get("suite","")=="" and r["N_phot"]==10000], key=lambda q: q["vrot"])
    outf = sorted([r for r in mc if r["thc"]==20 and r["vrot"]==0 and r["p_d"]==0 and r.get("suite","")=="" and r["N_phot"]==10000], key=lambda q: q["vout"])
    if rot:
        vr = [r["vrot"] for r in rot]
        ax.errorbar(vr, [r["M_F"] for r in rot], yerr=[r["se"] for r in rot], fmt="o-", lw=1.5, label=r"Keplerian $v_{\rm K}$(1 au)")
    if outf:
        vo = [r["vout"] for r in outf]
        ax.errorbar(vo, [r["M_F"] for r in outf], yerr=[r["se"] for r in outf], fmt="s--", lw=1.5, label=r"Polar outflow $v_{\rm out}$")
ax.set_xlabel("Velocity scale [km/s]")
ax.set_ylabel(r"2D MCRT total $M_F$")
ax.set_title(r"(c) Velocity Suppression (MCRT2D, $x_c=2.0$, $N_p=10^{17}$)")
ax.grid(True, alpha=0.3)
ax.legend()

fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig3_ablation_kinematics.png"))
plt.close(fig)

# ---------- Fig 4: Extended 0.50 kyr Stage 2B RHD2D + Matched-Leakage Comparison ----------
fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

def plot_ts(ax, fname, lbl, col, ls="-", col_idx=1, lw=1.7, alpha=1.0):
    p = os.path.join(DATA, fname)
    if os.path.exists(p):
        d = np.loadtxt(p, delimiter=",", skiprows=1)
        ax.plot(d[:,0], d[:,col_idx], color=col, ls=ls, lw=lw, alpha=alpha, label=lbl)

# (a) n_env = 3e11 over 0.50 kyr (true trapped EUV baseline!)
ax = axes[0, 0]
plot_ts(ax, "rhd_ne3e11_euv_050.csv", "EUV only 48x20 (trapped, 6.5 au)", "k", "-")
plot_ts(ax, "rhd_ne3e11_euv_72x28_050.csv", "EUV only 72x28 (trapped, 11.4 au)", "gray", "--", lw=1.4)
plot_ts(ax, "rhd_ne3e11_lya_l05_050.csv", r"2A-cal Ly$\alpha$ (leak=0.5, pole 4.7 au, $f_{\rm brk}=0.60$)", "tab:cyan", "-")
plot_ts(ax, "rhd_ne3e11_lya_l10_050.csv", r"2A-cal Ly$\alpha$ (leak=1.0, brk. 0.31 kyr)", "tab:blue", "-")
plot_ts(ax, "rhd_ne3e11_lya_f50.csv", r"Fixed $M_F=50$ (early brk. 0.044 kyr)", "goldenrod", "--")
ax.axhline(250.0, color="gray", ls=":", lw=1.1)
ax.set_yscale("log"); ax.set_ylim(1.6, 700); ax.set_xlim(0, 0.50)
ax.set_xlabel("Time [kyr]"); ax.set_ylabel(r"$R_{\rm ion,pole}$ [au]")
ax.set_title(r"(a) Intermediate Envelope ($n_{\rm env,1\,au}=3\times 10^{11}\,\mathrm{cm}^{-3}$, 0.50 kyr)")
ax.grid(True, which="both", alpha=0.3); ax.legend(loc="center right", fontsize=6.6)

# (b) n_env = 1e11 over 0.50 kyr (EUV breaks out at 0.24-0.26 kyr; LyA & fastjet accelerate!)
ax = axes[0, 1]
plot_ts(ax, "rhd_ne1e11_euv_050.csv", "EUV only 48x20 (brk. 0.26 kyr)", "k", "-")
plot_ts(ax, "rhd_ne1e11_euv_72x28_050.csv", "EUV only 72x28 (brk. 0.24 kyr)", "gray", "--", lw=1.5)
plot_ts(ax, "rhd_ne1e11_lya_l05_050.csv", r"Ly$\alpha$ cal. leak=0.5 (brk. 0.038 kyr)", "tab:cyan", "-")
plot_ts(ax, "rhd_ne1e11_lya_l10_050.csv", r"Ly$\alpha$ cal. leak=1.0 (brk. 0.038 kyr)", "tab:blue", "--")
plot_ts(ax, "rhd_ne1e11_fastjet_050.csv", r"Fast jet $10^{-5}@10^3$ (brk. 0.013 kyr)", "tab:green", "-.")
plot_ts(ax, "rhd_ne1e11_fastjet_l05_050.csv", r"Fast jet + Ly$\alpha$ leak=0.5 (brk. 0.013 kyr)", "tab:red", "-")
ax.axhline(250.0, color="gray", ls=":", lw=1.1, label="Breakout (250 au)")
ax.axhline(274.5, color="brown", ls="--", lw=0.9, label=r"$r_g=274.5$ au")
ax.set_yscale("log"); ax.set_ylim(1.6, 700); ax.set_xlim(0, 0.50)
ax.set_xlabel("Time [kyr]"); ax.set_ylabel(r"$R_{\rm ion,pole}$ [au]")
ax.set_title(r"(b) Marginal Envelope ($n_{\rm env,1\,au}=10^{11}\,\mathrm{cm}^{-3}$, 0.50 kyr)")
ax.grid(True, which="both", alpha=0.3); ax.legend(loc="lower right", fontsize=6.5)

# (c) snap_jet3e4.csv: Self-trapped neutral jet core + hollow ionized sheath!
ax = axes[1, 0]
sp_j = os.path.join(DATA, "snap_jet3e4.csv")
if os.path.exists(sp_j):
    dj = np.loadtxt(sp_j, delimiter=",", skiprows=1)
    r_j = np.unique(dj[:,0]); th_j = np.unique(dj[:,1])
    nr, nt = len(r_j), len(th_j)
    nH_j = np.clip(dj[:,3].reshape(nr, nt), 1e5, 1e14)
    xH_j = dj[:,7].reshape(nr, nt)
    RR, TT = np.meshgrid(r_j, th_j, indexing="ij")
    pcm = ax.pcolormesh(np.log10(RR), TT, np.log10(nH_j), shading="auto", cmap="viridis", vmin=6, vmax=13)
    fig.colorbar(pcm, ax=ax, label=r"$\log_{10}(n_{\rm H}\ [\mathrm{cm}^{-3}])$")
    ax.contour(np.log10(RR), TT, xH_j, levels=[0.5], colors=["white"], linewidths=1.9)
    ax.axhline(15.0, color="cyan", ls="--", lw=1.4, label=r"Jet boundary $\theta_j=15^\circ$")
    ax.plot([], [], color="white", lw=1.9, label=r"$x_{\rm HII}=0.5$ front (106 au sheath)")
    ax.set_xlabel(r"$\log_{10}(r\ [\mathrm{au}])$")
    ax.set_ylabel(r"Polar angle $\theta$ [deg]")
    ax.set_title(r"(c) Filled Jet Self-Trapping ($3\times 10^{-4}$, $n_{\rm env}=10^{12}$)")
    ax.legend(loc="lower right", fontsize=7.0, framealpha=0.85)

# (d) Accretion rate Mdot_in(t) over 0.50 kyr at n_env=1e11 (matched leakage!)
ax = axes[1, 1]
plot_ts(ax, "rhd_ne1e11_euv_050.csv", "EUV only (48x20)", "k", "-", col_idx=5)
plot_ts(ax, "rhd_ne1e11_euv_72x28_050.csv", "EUV only (72x28)", "gray", "--", col_idx=5, lw=1.3)
plot_ts(ax, "rhd_ne1e11_lya_l05_050.csv", r"Ly$\alpha$ cal. (leak=0.5)", "tab:cyan", "-", col_idx=5)
plot_ts(ax, "rhd_ne1e11_lya_l10_050.csv", r"Ly$\alpha$ cal. (leak=1.0)", "tab:blue", "--", col_idx=5)
plot_ts(ax, "rhd_ne1e11_fastjet_050.csv", r"Fast jet $10^{-5}@10^3$", "tab:green", "-.", col_idx=5)
plot_ts(ax, "rhd_ne1e11_fastjet_l05_050.csv", r"Fast jet + Ly$\alpha$ (leak=0.5)", "tab:red", "-", col_idx=5)
plot_ts(ax, "rhd_ne1e11_fastjet_l10_050.csv", r"Fast jet + Ly$\alpha$ (leak=1.0)", "darkred", ":", col_idx=5, lw=1.8)
ax.set_yscale("log"); ax.set_ylim(3e-9, 3e-4); ax.set_xlim(0, 0.50)
ax.set_xlabel("Time [kyr]"); ax.set_ylabel(r"$\dot{M}_{\rm in}\ [M_\odot\,\mathrm{yr}^{-1}]$")
ax.set_title(r"(d) Accretion Rate at $n_{\rm env}=10^{11}$ (Matched Leakage, 0.50 kyr)")
ax.grid(True, which="both", alpha=0.3); ax.legend(loc="lower left", ncol=2, fontsize=6.3, framealpha=0.9)

fig.tight_layout()
fig.savefig(os.path.join(FIGS, "fig4_rhd2b_synergy.png"))
plt.close(fig)
print("Figures generated in", FIGS)
