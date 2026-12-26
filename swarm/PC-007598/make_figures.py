#!/usr/bin/env python3
"""Generate publication-quality figures for PC-007598 (post-audit updated)."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
R = BASE / "results"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

cal = json.loads((R / "calibration_and_blind_val.json").read_text())
sc = json.loads((R / "self_consistent_results.json").read_text())
d3 = json.loads((R / "coupled_disk_transition.json").read_text())
profs = json.loads((R / "self_consistent_profiles.json").read_text())

Ms = np.array([r["M_Msun"] for r in sc])
mb = cal["mass_curves"]

# Figure 1: Blind Validation vs Agius+2024 + Coupled Self-Consistent Bounds
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2))

# Panel 1: 1-parameter blind calibration vs 2403.18895 (including fixed AK17_coll vs cons_sph!)
ax1.loglog(Ms, [r["agius_pr"] for r in mb], "ro-", lw=1.8, ms=5, label="Agius+24 PR ($c_{s,\\rm in}=23$)")
ax1.loglog(Ms, [r["PR_cs23"] for r in mb], "r--", lw=1.6, label="Model PR ($c_{s,\\rm in}=23$)")
ax1.loglog(Ms, [r["agius_pr_halo"] for r in mb], "s-", color="#990000", lw=1.6, ms=4.5, alpha=0.85, label="Agius+24 PR+halo")
ax1.loglog(Ms, [r["PR_cs23_halo"] for r in mb], ":", color="#990000", lw=1.8, label="Model PR+halo")
ax1.loglog(Ms, [r["agius_bhl"] for r in mb], "^-", color="#1f77b4", lw=1.4, ms=4.5, alpha=0.75, label="Agius+24 BHL")
ax1.loglog(Ms, [r["BHL"] for r in mb], "--", color="#1f77b4", lw=1.3, alpha=0.75, label="Model BHL")
ag_cons_m = [r["M_Msun"] for r in mb if r["agius_conservative_sph"] is not None]
ag_cons_f = [r["agius_conservative_sph"] for r in mb if r["agius_conservative_sph"] is not None]
ax1.loglog(ag_cons_m, ag_cons_f, "kv-", lw=1.4, ms=4.5, alpha=0.8, label="Agius+24 Cons. sph.")
ax1.loglog(Ms, [r["AK17_coll"] for r in mb], "k:", lw=1.7, label="Model AK17 coll. (fixed $U_{\\rm CMB}$)")
ax1.set_xlim(10, 1e4); ax1.set_ylim(5e-7, 1.5)
ax1.set_xlabel("Monochromatic PBH mass $M\\;[M_\\odot]$", fontsize=10)
ax1.set_ylabel("95% CL upper limit $f_{\\rm PBH}$", fontsize=10)
ax1.set_title("1-Parameter Blind Validation vs Agius+2024 (2403.18895)", fontsize=10, fontweight="bold")
ax1.legend(fontsize=6.9, loc="lower left", framealpha=0.92, ncol=2)
ax1.grid(True, which="both", alpha=0.25)

# Panel 2: Novel self-consistent coupled feedback + drag + E_min=100 eV + disk-vs-spherical bounds
ax2.loglog(Ms, [r["agius_pr_halo"] for r in mb], "k--", lw=1.5, label="Agius+24 PR+halo ($c_{s,\\rm in}=23$ fixed)")
ax2.loglog(ag_cons_m, ag_cons_f, "k:", lw=1.6, label="Agius+24 Cons. sph.")
ax2.fill_between(Ms, [r["f95_SC_fid_hot"] for r in sc], [r["f95_SC_hard_a06_100eV"] for r in sc],
                 color="#d62728", alpha=0.16, label="SC disk ($E_{\\min}=13.6\\text{–}100$ eV, $\\alpha=0.9\\text{–}0.6$)")
ax2.loglog(Ms, [r["f95_SC_fid_hot"] for r in sc], "o-", color="#d62728", lw=2.0, ms=4.5, label="SC disk, Edd-cap (no drag)")
ax2.loglog(Ms, [r["f95_SC_fid_drag_eddcap"] for r in sc], "s--", color="#8c1515", lw=1.5, ms=4.0, label="SC disk, Edd-cap + Compton drag")
ax2.loglog(Ms, [r["f95_SC_a09_E100"] for r in sc], "v-.", color="#9467bd", lw=1.4, ms=4.0, label="SC disk ($\\alpha=0.9, E_{\\min}=100$ eV)")
ax2.loglog(Ms, [r["f95_coupled_PR_heated_drag"] for r in d3], "s-", color="#2ca02c", lw=1.8, ms=4.5, label="Coupled disk↔sph (PR $r_B$, drag, $d=0.05$ pc)")
ax2.loglog(Ms, [r["f95_coupled_PR_heated_drag_d0914"] for r in d3], ":", color="#2ca02c", lw=1.5, label="Coupled (PR $r_B$, drag, $d=0.0914$ pc)")
ax2.loglog(Ms, [r["f95_SC_noCMBcool"] for r in sc], "^-.", color="#ff7f0e", lw=1.5, ms=4.2, label="SC PR *no* CMB Compton cool")
ax2.loglog(Ms, [r["f95_SC_PR_sph_brem"] for r in sc], "d-", color="#1f77b4", lw=1.5, ms=4.2, label="SC PR sph. brem. (fixed AK17)")
ax2.set_xlim(10, 1e4); ax2.set_ylim(1e-9, 1.5)
ax2.set_xlabel("Monochromatic PBH mass $M\\;[M_\\odot]$", fontsize=10)
ax2.set_ylabel("95% CL upper limit $f_{\\rm PBH}$", fontsize=10)
ax2.set_title("Self-Consistent $c_{s,\\rm in}(M,z,v_{\\rm rel})$, Drag & Disk Transition", fontsize=10, fontweight="bold")
ax2.legend(fontsize=6.4, loc="lower left", framealpha=0.92)
ax2.grid(True, which="both", alpha=0.25)
fig.tight_layout()
fig.savefig(FIGS / "fig_calibration_and_bounds.png", dpi=160)
plt.close(fig)

# Figure 2: Converged ionized-bubble c_{s,in}(z), t_th/t_flow(z), and c_{s,in} sweep
fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
for key, lbl, col in [("M30", "$30\\,M_\\odot$", "#1f77b4"), ("M100", "$100\\,M_\\odot$", "#2ca02c"), ("M1000", "$10^3\\,M_\\odot$", "#d62728")]:
    p = profs[key]
    z = np.array(p["z"])
    axes[0].semilogx(z, p["cs_in_kms"], "o-", color=col, lw=1.8, ms=3.5, label=lbl)
    axes[1].loglog(z, p["t_th_over_t_flow"], "o-", color=col, lw=1.8, ms=3.5, label=lbl)
axes[0].axhline(23.0, color="k", ls="--", lw=1.3, label="Fixed $c_{s,\\rm in}=23$ km/s (Agius+24)")
axes[0].axhline(8.95, color="#9467bd", ls="-.", lw=1.2, label="$E_{\\min}=100$ eV ($z=300$)")
axes[0].semilogx(np.array(profs["M1000"]["z"]), np.sqrt(2.7255*(1+np.array(profs["M1000"]["z"]))*1.3806e-16/(0.62*1.6726e-24))/1e5, ":", color="grey", lw=1.4, label="$c_s(T_{\\rm CMB})$")
axes[0].set_xlim(20, 1100); axes[0].set_ylim(0, 26)
axes[0].set_xlabel("Redshift $z$", fontsize=10)
axes[0].set_ylabel("Self-consistent $c_{s,\\rm in}$ [km/s]", fontsize=10)
axes[0].set_title("CMB-Thermostated Ionized Sound Speed", fontsize=10, fontweight="bold")
axes[0].legend(fontsize=7.2, loc="upper left", framealpha=0.9)
axes[0].grid(True, which="both", alpha=0.25)

axes[1].axhline(1.0, color="k", ls="--", lw=1.2, label="$t_{\\rm th} = t_{\\rm flow}$")
axes[1].axvspan(300, 1000, color="grey", alpha=0.14, label="Peak CMB sensitivity")
axes[1].set_xlim(20, 1100); axes[1].set_ylim(5e-3, 1e4)
axes[1].set_xlabel("Redshift $z$", fontsize=10)
axes[1].set_ylabel("$t_{\\rm th} / t_{\\rm flow}$ at $r_{B,\\rm eff}$", fontsize=10)
axes[1].set_title("Steady-State Equilibrium Validity", fontsize=10, fontweight="bold")
axes[1].legend(fontsize=7.6, loc="upper right", framealpha=0.9)
axes[1].grid(True, which="both", alpha=0.25)

cs_sw = cal["cs_sweep"]
cs_x = [r["cs_in_kms"] for r in cs_sw]
cs_y = [r["f95_model"] for r in cs_sw]
axes[2].loglog(cs_x, cs_y, "o-", color="#d62728", lw=2.0, ms=5, label="Model (1-param calib.)")
pub_pts = [(r["cs_in_kms"], r["f95_agius24"]) for r in cs_sw if r["f95_agius24"] is not None]
axes[2].loglog([p[0] for p in pub_pts], [p[1] for p in pub_pts], "ks", ms=6.5, label="Agius+24 Fig. 7 MCMC")
axes[2].axvline(6.19, color="#2ca02c", ls="--", lw=1.4, label="SC $c_{s,\\rm in}(z=300)\\approx 6.2$ km/s")
axes[2].set_xlabel("Ionized sound speed $c_{s,\\rm in}$ [km/s]", fontsize=10)
axes[2].set_ylabel("$f_{95}$ at $M=10^3\\,M_\\odot$", fontsize=10)
axes[2].set_title("4.3-Decade $c_{s,\\rm in}$ Sensitivity Check", fontsize=10, fontweight="bold")
axes[2].legend(fontsize=7.6, loc="upper left", framealpha=0.9)
axes[2].grid(True, which="both", alpha=0.25)
fig.tight_layout()
fig.savefig(FIGS / "fig_thermal_feedback_and_disk.png", dpi=160)
plt.close(fig)
print("Saved figures to", FIGS)
