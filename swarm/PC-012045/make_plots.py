"""Generate summary figures for submission/PC-012045/solution.md."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

risb = json.load(open("submission/PC-012045/risb_results.json"))
ed_f = json.load(open("submission/PC-012045/ed_sigma_curves.json"))
ed_s = json.load(open("submission/PC-012045/ed_results.json"))

# Figure 1: 2D (U, J/U) Lifshitz phase boundary comparing DC schemes & models
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6), sharey=True)
for ax, model, title in zip(axes, ["Luo2023", "Sakakibara2024"], ["Luo et al. (PRL 2023)", "Sakakibara et al. (PRL 2024, Table 1)"]):
    styles = [("none", "o-", "#1f77b4", "dc = none (no HF sub.)"),
              ("hf_bare", "s--", "#2ca02c", "dc = hf_bare"),
              ("hf_sc", "^-.", "#d62728", "dc = hf_sc (pure dyn.)")]
    for dc, fmt, col, lab in styles:
        key = f"{model}__{dc}"
        if key not in risb["phase_diagram"]:
            continue
        if "uc_bisection" in risb and key in risb["uc_bisection"]:
            pts = [x for x in risb["uc_bisection"][key] if x.get("Uc") is not None]
            j_pts = [x["JU"] for x in pts]
            u_pts = [x["Uc"] for x in pts]
        else:
            rows = risb["phase_diagram"][key]
            jus = sorted(set(x["JU"] for x in rows))
            u_pts, j_pts = [], []
            for ju in jus:
                sub = [x for x in rows if x["JU"] == ju]
                for a, b in zip(sub[:-1], sub[1:]):
                    if a["eM_phys"] > 0 and b["eM_phys"] <= 0:
                        uc = a["U"] + (b["U"] - a["U"]) * a["eM_phys"] / (a["eM_phys"] - b["eM_phys"])
                        u_pts.append(uc); j_pts.append(ju)
                        break
        ax.plot(j_pts, u_pts, fmt, color=col, lw=2, ms=6, label=lab)
    # Mark published points: Ryee 2024 (3.7, 0.6/3.7) & Zhou 2026 cRPA (4.18, 0.63/4.18; 3.85, 0.63/3.85)
    ax.scatter([0.6/3.7], [3.7], s=90, marker="*", color="black", zorder=5, label="Ryee 2024 (U=3.7, J=0.6)")
    ax.scatter([0.63/4.18, 0.63/3.85], [4.18, 3.85], s=65, marker="D", color="purple", zorder=5, label="Zhou 2026 cRPA (30–90 GPa)")
    ax.axvline(0.20, color="gray", ls=":", lw=1.2, label="J/U = 0.20 (HF shift = 0)")
    ax.set_xlabel("Hund's ratio J / U")
    ax.set_title(title)
    ax.set_xlim(0.04, 0.26)
    ax.set_ylim(2.0, 5.5)
    if model == "Luo2023":
        ax.set_ylabel(r"Critical $U_c^\gamma$ (eV)  [above: $\gamma$ absent, below: $\gamma$ present]")
    ax.legend(fontsize=7.5, loc="upper left" if model == "Sakakibara2024" else "lower right")
fig.tight_layout()
fig.savefig("submission/PC-012045/fig1_phase_diagram.png")
plt.close(fig)

# Figure 2: Self-energy Re Sigma_l(iwn) from ED6(1212) at U=3.7, J=0.6 (dc=none vs hf_sc vs single-site)
fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharey=False)
pick = [
    ("ED-single(3,3) Luo U3.7 none", "Single-site ED(3,3), dc=none\n(γ present)"),
    ("ED6(1212) Luo U3.7 J0.6 none", "Dimer ED6(1,2,1,2), dc=none\n(γ absent)"),
    ("ED6(1212) Luo U3.7 J0.6 hf_sc", "Dimer ED6(1,2,1,2), dc=hf_sc\n(γ present)"),
]
by_lab = {x["label"]: x for x in ed_f}
for ax, (lab, ttl) in zip(axes, pick):
    d = by_lab[lab]
    wn = np.array(d["wn_30"])
    rs = np.array(d["re_sig_30"])
    for o, nm, col, mk in [(0, "x+", "#1f77b4", "o"), (1, "z+", "#2ca02c", "s"), (2, "x-", "#17becf", "^"), (3, "z-", "#d62728", "v")]:
        ax.plot(wn, rs[o], f"{mk}-", color=col, ms=3.5, lw=1.4, label=nm)
    ax.set_xlabel(r"Matsubara frequency $\omega_n$ (eV)")
    ax.set_title(ttl)
    if ax is axes[0]:
        ax.set_ylabel(r"$\mathrm{Re}\,\Sigma_l(i\omega_n)$ (eV)")
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("submission/PC-012045/fig2_self_energy.png")
plt.close(fig)

# Figure 3: Pressure trajectory (14.1 -> 90 GPa) & 3D I4/mmm interbilayer window
fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.2))
ax = axes[0]
for dc, col, mk, lab in [("none", "#1f77b4", "o", "Dimer RISB, dc=none"), ("hf_sc", "#d62728", "s", "Dimer RISB, dc=hf_sc")]:
    sub = [x for x in risb["pressure_trajectory"] if x["dc"] == dc]
    ax.plot([x["P"] for x in sub], [x["dimer_eM"] for x in sub], f"{mk}-", color=col, lw=2, label=lab)
sub0 = [x for x in risb["pressure_trajectory"] if x["dc"] == "none"]
ax.plot([x["P"] for x in sub0], [x["single_eM"] for x in sub0], "k--", lw=1.5, label="Single-site RISB, dc=none")
ax.axhline(0.0, color="gray", ls=":", lw=1.2)
ax.set_xlabel("Pressure P (GPa)")
ax.set_ylabel(r"$E_{z_+}^{\mathrm{phys}}(M) - \mu$ (eV)")
ax.set_title("cRPA pressure trajectory (Zhou et al. 2026 U(P), J=0.63 eV)")
ax.legend(fontsize=8)

ax = axes[1]
# Doping sweep
for U, dc, fmt, col, lab in [
    (3.7, "none", "o-", "#1f77b4", "U=3.7, dc=none"),
    (3.7, "hf_sc", "s--", "#d62728", "U=3.7, dc=hf_sc"),
    (4.18, "none", "^-", "#17becf", "U=4.18, dc=none"),
    (4.18, "hf_sc", "v--", "#ff7f0e", "U=4.18, dc=hf_sc"),
]:
    sub = [x for x in risb["doping_sweep"] if x["U"] == U and x["dc"] == dc]
    ax.plot([x["n_tot"] - 3.0 for x in sub], [x["eM_phys"] for x in sub], fmt, color=col, lw=1.8, ms=4.5, label=lab)
ax.axhline(0.0, color="gray", ls=":", lw=1.2)
ax.axvline(0.0, color="gray", ls=":", lw=1.0)
ax.set_xlabel(r"Doping $\delta = n - 3.0$ (e$^-$/dimer; $>0$: O-vac., $<0$: Sr)")
ax.set_ylabel(r"$E_{z_+}^{\mathrm{phys}}(M) - \mu$ (eV)")
ax.set_title("Doping / oxygen-vacancy sensitivity (Luo 2023)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("submission/PC-012045/fig3_pressure_doping.png")
plt.close(fig)

print("Generated fig1_phase_diagram.png, fig2_self_energy.png, fig3_pressure_doping.png")
