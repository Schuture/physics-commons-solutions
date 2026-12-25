#!/usr/bin/env python3
"""
Post-analysis & publication figures for PC-007424 (ML-BOP Gibbs free energy of MDA vs LDA/HDA at 77 K).
"""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(FIG_DIR, exist_ok=True)

s1 = json.load(open(os.path.join(DATA_DIR, "stage1_n288.json")))
s2a_path = os.path.join(DATA_DIR, "stage2a_liq_sconf.json")
s2b_path = os.path.join(DATA_DIR, "stage2b_sens_fss.json")
s2a = json.load(open(s2a_path)) if os.path.exists(s2a_path) else {}
s2b = json.load(open(s2b_path)) if os.path.exists(s2b_path) else {}
s2c_path = os.path.join(DATA_DIR, "stage2c_n1024.json")
s2c = json.load(open(s2c_path)) if os.path.exists(s2c_path) else {}
ke_path = os.path.join(DATA_DIR, "k_ein_convergence.json")
ke_data = json.load(open(ke_path)) if os.path.exists(ke_path) else {}

T = 77.0
R_J = 8.314462618

# Combine Stage 1 + eHDA_060 (if present) for cleanest reference envelope!
by = {k: {round(r["P"], 4): r for r in vs} for k, vs in s1["curves"].items()}
if "eHDA_060" in s2a:
    by["eHDA_060"] = {round(r["P"], 4): r for r in s2a["eHDA_060"]}
if "liquid_eos" in s2a:
    by["q_liq"] = {round(float(pk), 4): v["quenched_77K"] for pk, v in s2a["liquid_eos"].items()}

# Build combined comparison table across P
all_P = sorted(by["MDA_rest"].keys())
ref_names = ["aLDA", "uHDA", "eHDA_045", "eHDA_020", "eHDA_060"]
summary = {"delta_table": [], "sconf_analysis": {}}

print("=== 1. FULL 77 K GIBBS / ZPE / ENTROPY MARGIN TABLE (N=288) ===")
for P in all_P:
    m = by["MDA_rest"][P]
    refs = {k: by[k][P] for k in ref_names if P in by.get(k, {})}
    # Strictly annealed/reference envelope (excl. q_liq unless compared separately)
    mk_H  = min(refs, key=lambda k: refs[k]["H_md"])
    mk_fl = min(refs, key=lambda k: refs[k]["G_FL"])
    mk_h  = min(refs, key=lambda k: refs[k]["G_harm"])
    mk_qh = min(refs, key=lambda k: refs[k]["G_qharm"])
    dH  = m["H_md"] - refs[mk_H]["H_md"]
    dFL = m["G_FL"] - refs[mk_fl]["G_FL"]
    dFL_se = math.hypot(m["F_se"], refs[mk_fl]["F_se"])
    dh  = m["G_harm"] - refs[mk_h]["G_harm"]
    dqh = m["G_qharm"] - refs[mk_qh]["G_qharm"]
    dZPE = m["ZPE"] - refs[mk_qh]["ZPE"]
    dSvq = m["Sv_q"] - refs[mk_qh]["Sv_q"]
    row = {
        "P": P, "rho_MDA": m["rho"], "pxy_MDA": m["pxy"], "f_ice_MDA": m["f_ice"], "Z_MDA": m["Z"],
        "min_ref_H": mk_H, "min_ref_FL": mk_fl, "min_ref_qh": mk_qh,
        "dH_md": dH, "dG_FL": dFL, "dG_FL_se": dFL_se, "dG_harm": dh, "dG_qharm": dqh,
        "dZPE": dZPE, "dSv_q": dSvq,
        "S_req_FL_JmolK": dFL * 1000.0 / T,
        "S_req_FL_se": dFL_se * 1000.0 / T,
        "S_req_qh_JmolK": dqh * 1000.0 / T,
        "dG_FL_vs_aLDA": m["G_FL"] - by["aLDA"][P]["G_FL"],
        "dG_FL_vs_eHDA45": m["G_FL"] - by["eHDA_045"][P]["G_FL"],
        "dG_FL_vs_uHDA": m["G_FL"] - by["uHDA"][P]["G_FL"],
    }
    if P in by.get("q_liq", {}):
        row["dG_FL_vs_qliq"] = m["G_FL"] - by["q_liq"][P]["G_FL"]
    summary["delta_table"].append(row)
    print(f"  P={P:6.4f} rhoM={m['rho']:.3f} | min={mk_fl:8s} dH={dH:+.3f} dG_FL={dFL:+.4f}±{dFL_se:.4f} dG_qh={dqh:+.4f} dZPE={dZPE:+.3f} dSvq={dSvq:+.2f} | Sreq_FL={row['S_req_FL_JmolK']:+6.2f} Sreq_qh={row['S_req_qh_JmolK']:+6.2f} J/molK")

# 2. Compute exact aLDA-eHDA_045 and aLDA-uHDA crossover pressures by linear interpolation
def find_cross(k1, k2, field="G_FL"):
    ps = sorted(set(by[k1]) & set(by[k2]))
    ds = [by[k1][p][field] - by[k2][p][field] for p in ps]
    for i in range(len(ps) - 1):
        if ds[i] * ds[i + 1] <= 0 and ds[i] != ds[i + 1]:
            frac = -ds[i] / (ds[i + 1] - ds[i])
            return ps[i] + frac * (ps[i + 1] - ps[i])
    return None

summary["crossovers_GPa"] = {
    "aLDA_eHDA045_FL": find_cross("aLDA", "eHDA_045", "G_FL"),
    "aLDA_eHDA045_qh": find_cross("aLDA", "eHDA_045", "G_qharm"),
    "aLDA_uHDA_FL": find_cross("aLDA", "uHDA", "G_FL"),
    "aLDA_uHDA_qh": find_cross("aLDA", "uHDA", "G_qharm"),
}
print("\n=== 2. CROSSOVER PRESSURES (GPa) ===", summary["crossovers_GPa"])

# 3. Equilibrium liquid S_conf(T, P) calibration via Ih(273K) entropy anchor & C_p/T integration!
if "liquid_eos" in s2a and "ih_273K" in s2a:
    print("\n=== 3. EQUILIBRIUM LIQUID ENTROPY & S_conf(T, P) BOUNDS ===")
    ih273 = s2a["ih_273K"]
    S_ih_273 = (ih273["H_md"] - ih273["G_FL"]) * 1000.0 / 273.0
    print(f"  Ih(273 K, 0.1 MPa): H={ih273['H_md']:.3f}, G_FL={ih273['G_FL']:.3f}, S_Ih={S_ih_273:.2f} J/molK (Sv_cl={ih273['Sv_cl']:.2f})")
    for pk, val in s2a["liquid_eos"].items():
        eos = sorted(val["eos"], key=lambda r: r["T"], reverse=True)
        q77 = val["quenched_77K"]
        print(f"  --- P = {pk} GPa (quenched 77K: rho={q77['rho']:.3f}, U_IS={q77['U_IS']:.3f}, G_FL={q77['G_FL']:.3f}, Sv_cl={q77['Sv_cl']:.2f}, Sv_q={q77['Sv_q']:.2f}) ---")
        Ts = np.array([r["T"] for r in eos])
        Hs = np.array([r["H"] for r in eos])
        Uis = np.array([r["U_IS"] for r in eos])
        D_arr = np.array([r["D"] for r in eos])
        fice = np.array([r["f_ice"] for r in eos])
        Cp_dH = np.gradient(Hs, Ts) * 1000.0 # J/mol/K from finite diff of H(T)
        # Anchor at 0.0001 GPa using S_liq(273) = S_Ih(273) + dH_melt/273
        S_liq = None
        if abs(float(pk) - 0.0001) < 1e-3:
            H_273 = float(np.interp(273.0, Ts[::-1], Hs[::-1]))
            dH_m = H_273 - ih273["H_md"]
            S_273 = S_ih_273 + dH_m * 1000.0 / 273.0
            # Integrate dH/T from 273 down to each T (trapezoid rule on 1/T!)
            S_arr = []
            for r in eos:
                # Integrate C_p/T using exact discrete ΔH / T_mid from closest point above
                pass
            S_arr = np.zeros(len(eos))
            idx273 = int(np.argmin(np.abs(Ts - 273.0)))
            S_arr[idx273] = S_273 + float(Hs[idx273] - H_273) * 1000.0 / (0.5 * (Ts[idx273] + 273.0))
            for i in range(idx273 + 1, len(eos)):
                S_arr[i] = S_arr[i - 1] + (Hs[i] - Hs[i - 1]) * 1000.0 / (0.5 * (Ts[i] + Ts[i - 1]))
            for i in range(idx273 - 1, -1, -1):
                S_arr[i] = S_arr[i + 1] + (Hs[i] - Hs[i + 1]) * 1000.0 / (0.5 * (Ts[i] + Ts[i + 1]))
            # Classical harmonic vibrational entropy at T: S_vib(T) = S_vib(77 K) + 3R ln(T/77)!
            Sv_77 = q77["Sv_cl"]
            Sv_T = Sv_77 + 3.0 * R_J * np.log(Ts / 77.0)
            S_conf = S_arr - Sv_T
            S_liq = S_arr
            summary["sconf_analysis"][pk] = {
                "dH_melt_273": float(dH_m), "S_ih_273": float(S_ih_273), "S_liq_273": float(S_273),
                "rows": [
                    {"T": float(Ts[i]), "rho": float(eos[i]["rho"]), "H": float(Hs[i]), "U_IS": float(Uis[i]),
                     "Cp_dH": float(Cp_dH[i]), "Cp_fl": float(eos[i]["Cp_fl"]), "D": float(D_arr[i]),
                     "f_ice": float(fice[i]), "S_liq": float(S_arr[i]), "Sv_cl_est": float(Sv_T[i]), "S_conf_est": float(S_conf[i])}
                    for i in range(len(eos))
                ],
            }
            for row in summary["sconf_analysis"][pk]["rows"]:
                print(f"    T={row['T']:5.1f}: rho={row['rho']:.3f} U_IS={row['U_IS']:.3f} Cp_dH={row['Cp_dH']:5.1f} D={row['D']:.2e} f_ice={row['f_ice']:.3f} | S_liq={row['S_liq']:5.2f} Sv_cl={row['Sv_cl_est']:5.2f} S_conf={row['S_conf_est']:5.2f} J/molK")
        else:
            # Store raw EOS + ΔS from 300 K down to T_lo (shows cooling entropy loss!)
            dS = np.zeros(len(eos))
            for i in range(1, len(eos)):
                dS[i] = dS[i - 1] + (Hs[i] - Hs[i - 1]) * 1000.0 / (0.5 * (Ts[i] + Ts[i - 1]))
            summary["sconf_analysis"][pk] = {
                "rows": [
                    {"T": float(Ts[i]), "rho": float(eos[i]["rho"]), "H": float(Hs[i]), "U_IS": float(Uis[i]),
                     "Cp_dH": float(Cp_dH[i]), "Cp_fl": float(eos[i]["Cp_fl"]), "D": float(D_arr[i]),
                     "f_ice": float(fice[i]), "dS_from_300K": float(dS[i])}
                    for i in range(len(eos))
                ],
                "quenched_Sv_cl": float(q77["Sv_cl"]),
            }
            for row in summary["sconf_analysis"][pk]["rows"]:
                print(f"    T={row['T']:5.1f}: rho={row['rho']:.3f} U_IS={row['U_IS']:.3f} Cp_dH={row['Cp_dH']:5.1f} D={row['D']:.2e} f_ice={row['f_ice']:.3f} dS(300->T)={row['dS_from_300K']:+6.2f} J/molK")

# 4. k_ein check, sensitivity, recovered MDA, and FSS tables
if "k_ein_check" in s2a:
    print("\n=== 4. k_ein CONVERGENCE ===")
    for lbl, rows in s2a["k_ein_check"].items():
        print(" ", lbl, [(r["k_ein"], round(r["G_FL"], 4), round(r["F_se"], 4), round(r["rmsd_max"], 3)) for r in rows])

if s2b:
    print("\n=== 5. RECOVERED MDA AT 0.1 MPa ===")
    for r in s2b.get("recovered_mda_01MPa", []):
        print(f"  from P={r['P_prep']:.2f}: rho={r['rho']:.4f} H={r['H_md']:.3f} G_FL={r['G_FL']:.4f} (vs aLDA {r['G_FL']-by['aLDA'][0.0001]['G_FL']:+.4f}, vs eHDA45 {r['G_FL']-by['eHDA_045'][0.0001]['G_FL']:+.4f}, vs uHDA {r['G_FL']-by['uHDA'][0.0001]['G_FL']:+.4f}) G_qh={r['G_qharm']:.4f}")
    print("\n=== 6. SENSITIVITY (N=288) ===")
    for tag, r in s2b.get("sensitivity_n288", {}).items():
        P = round(r["P"], 4)
        refs = {k: by[k][P] for k in ref_names if P in by.get(k, {})}
        mk = min(refs, key=lambda k: refs[k]["G_FL"])
        print(f"  {tag:18s}: P={P:.4f} rho={r['rho']:.4f} pxy={r['pxy']:+.3f} f_ice={r['f_ice']:.3f} U_IS={r['U_IS']:.3f} G_FL={r['G_FL']:.4f} (dG vs {mk}={r['G_FL']-refs[mk]['G_FL']:+.4f}) G_qh={r['G_qharm']:.4f}")
    print("\n=== 7. FINITE-SIZE SCALING (N=288, 576, 1024) ===")
    for lbl, res in s2b.get("fss", {}).items():
        print(f"  --- {lbl} ---")
        for nm, r in res.items():
            print(f"    {nm:12s}: P={r['P']:.4f} rho={r['rho']:.4f} U_IS={r['U_IS']:.3f} G_FL={r['G_FL']:.4f}±{r['F_se']:.4f} G_qh={r.get('G_qharm', float('nan')):.4f} ZPE={r.get('ZPE', float('nan')):.3f} f_ice={r['f_ice']:.3f}")
    if s2c:
        print(f"  --- N1024 (k_ein=12, stage2c) ---")
        for nm, r in s2c["rows"].items():
            print(f"    {nm:12s}: P={r['P']:.4f} rho={r['rho']:.4f} U_IS={r['U_IS']:.3f} G_FL={r['G_FL']:.4f}±{r['F_se']:.4f} G_qh={r.get('G_qharm', float('nan')):.4f} ZPE={r.get('ZPE', float('nan')):.3f} f_ice={r['f_ice']:.3f} n_neg={r['n_neg']}")
    if ke_data:
        print("\n=== 8. k_ein CONVERGENCE (3..50 eV/A^2, N=288, 0.1 MPa) ===")
        by_st = {}
        for r in ke_data["rows"]:
            by_st.setdefault(r["state"], []).append((r["k_ein"], r["G_FL"], r["F_se"], r["rmsd_max"]))
        for st, vals in by_st.items():
            print(f"  {st:5s}:", [(int(k), round(g, 4), round(se, 4), round(rm, 3)) for k, g, se, rm in vals])
        # ΔG(MDA0 - aLDA) across k_ein
        m_d = {r["k_ein"]: r["G_FL"] for r in ke_data["rows"] if r["state"] == "MDA0"}
        l_d = {r["k_ein"]: r["G_FL"] for r in ke_data["rows"] if r["state"] == "aLDA"}
        print("  dG(MDA0-aLDA):", [(int(k), round(m_d[k] - l_d[k], 4)) for k in sorted(m_d)])

with open(os.path.join(DATA_DIR, "analysis_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

# ---------------------------------------------------------------------------
# FIGURES
# ---------------------------------------------------------------------------
# Fig 1: Gibbs free energy (relative to aLDA) & Density vs P at 77 K
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.3))
Ps_all = sorted(by["aLDA"].keys())
for k, lbl, col, ls, mk in [
    ("aLDA", "aLDA (165 K, 80 ps)", "C0", "-", "o"),
    ("eHDA_045", "eHDA (0.45 GPa, 145 K)", "C2", "-", "s"),
    ("eHDA_020", "eHDA (0.20 GPa, 135 K)", "C4", "--", "^"),
    ("uHDA", "uHDA (1.5 GPa unann.)", "C3", ":", "v"),
    ("eHDA_060", "eHDA (0.60 GPa, 150 K)", "C5", "-.", "d"),
    ("MDA_rest", "MDA_rest (5e9 s⁻¹, 120 ps)", "C1", "-", "D"),
]:
    if k not in by: continue
    ps = sorted(by[k].keys())
    ax1.plot(ps, [by[k][p]["rho"] for p in ps], ls=ls, marker=mk, color=col, ms=4.5, label=lbl)
    ax2.plot(ps, [by[k][p]["G_FL"] - by["aLDA"][p]["G_FL"] for p in ps], ls=ls, marker=mk, color=col, ms=4.5, label=lbl)
    ax3.plot(ps, [by[k][p]["G_qharm"] - by["aLDA"][p]["G_qharm"] for p in ps], ls=ls, marker=mk, color=col, ms=4.5, label=lbl)
ax1.axhline(1.06, color="gray", ls=":", lw=1.0, label="Exp. MDA (1.06 g/cm³)")
ax1.set_xlabel("Pressure P (GPa)"); ax1.set_ylabel("Density ρ (g/cm³)")
ax1.set_title("ML-BOP 77 K density EOS"); ax1.legend(fontsize=6.8); ax1.grid(alpha=0.25)
ax2.axhline(0, color="k", lw=0.8)
ax2.set_xlabel("Pressure P (GPa)"); ax2.set_ylabel(r"$G_{\mathrm{FL}} - G_{\mathrm{FL}}^{\mathrm{aLDA}}$ (kJ/mol)")
ax2.set_title("Classical Gibbs (Frenkel-Ladd TI)"); ax2.legend(fontsize=6.8); ax2.grid(alpha=0.25)
ax3.axhline(0, color="k", lw=0.8)
ax3.set_xlabel("Pressure P (GPa)"); ax3.set_ylabel(r"$G_{\mathrm{qharm}} - G_{\mathrm{qharm}}^{\mathrm{aLDA}}$ (kJ/mol)")
ax3.set_title("Quantum harmonic Gibbs (incl. ZPE)"); ax3.legend(fontsize=6.8); ax3.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig1_gibbs_vs_pressure.png"), dpi=140)
plt.close()

# Fig 2: ΔG_basin = G_MDA - min_ref, required ΔS_req vs S_conf bounds, and ΔZPE/ΔS_vib
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.2))
dt = summary["delta_table"]
ps = [r["P"] for r in dt]
ax1.errorbar(ps, [r["dG_FL"] for r in dt], yerr=[r["dG_FL_se"] for r in dt], fmt="o-", color="C1", label=r"$\Delta G_{\mathrm{FL}}$ (classical TI)", capsize=3)
ax1.plot(ps, [r["dG_qharm"] for r in dt], "s--", color="C3", label=r"$\Delta G_{\mathrm{qharm}}$ (incl. ZPE)")
ax1.plot(ps, [r["dH_md"] for r in dt], "^:", color="C0", label=r"$\Delta H_{\mathrm{MD}}$ (enthalpy)")
ax1.axhline(0, color="k", lw=0.8)
ax1.set_xlabel("Pressure P (GPa)"); ax1.set_ylabel(r"$X_{\mathrm{MDA}} - \min_{\mathrm{LDA,HDA}} X$ (kJ/mol)")
ax1.set_title("Gap to best reference glass (77 K)"); ax1.legend(fontsize=7.5); ax1.grid(alpha=0.25)

ax2.errorbar(ps, [r["S_req_FL_JmolK"] for r in dt], yerr=[r["S_req_FL_se"] for r in dt], fmt="o-", color="C1", label=r"$\Delta S_{\mathrm{req}}$ (FL)", capsize=3)
ax2.plot(ps, [r["S_req_qh_JmolK"] for r in dt], "s--", color="C3", label=r"$\Delta S_{\mathrm{req}}$ (q-harm)")
ax2.axhline(18.91, color="k", ls=":", lw=1.2, label=r"$\Delta S_{\mathrm{melt}}$ (ML-BOP, 18.9)")
if "0.0001" in summary["sconf_analysis"]:
    sconf_rows = [r for r in summary["sconf_analysis"]["0.0001"]["rows"] if r["f_ice"] < 0.05]
    if sconf_rows:
        sconf_lo = min(r["S_conf_est"] for r in sconf_rows)
        ax2.axhline(sconf_lo, color="C2", ls="--", lw=1.4, label=f"ML-BOP $S_{{\\rm conf}}(T={int(sconf_rows[-1]['T'])}\\text{{K}})$ ({sconf_lo:.1f})")
ax2.set_xlabel("Pressure P (GPa)"); ax2.set_ylabel(r"Entropy margin $\Delta S_{\mathrm{req}}$ (J mol$^{-1}$ K$^{-1}$)")
ax2.set_title(r"Required $\Delta S_{\mathrm{conf}}$ for $G_{\mathrm{MDA}} < \min(G)$"); ax2.legend(fontsize=7.2); ax2.grid(alpha=0.25)

for k, lbl, col in [("aLDA", "aLDA", "C0"), ("eHDA_045", "eHDA_045", "C2"), ("uHDA", "uHDA", "C3"), ("MDA_rest", "MDA_rest", "C1")]:
    p_s = sorted(by[k].keys())
    ax3.plot(p_s, [by[k][p]["Sv_q"] for p in p_s], "o-", color=col, ms=4, label=lbl)
ax3.set_xlabel("Pressure P (GPa)"); ax3.set_ylabel(r"$S_{\mathrm{vib}}^{\mathrm{q}}(77\,\mathrm{K})$ (J mol$^{-1}$ K$^{-1}$)")
ax3.set_title("Quantum harmonic vibrational entropy"); ax3.legend(fontsize=7.5); ax3.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig2_entropy_bounds_and_zpe.png"), dpi=140)
plt.close()

# Fig 3: Protocol sensitivity (shear rate, rest, parent, recovered MDA) & FSS
if s2b:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.1))
    # Panel 1: Shear rate / rest / parent at P=0.0001 and P=0.35 GPa
    sens = s2b.get("sensitivity_n288", {})
    labels0, vals0 = ["stage1\n5e9/120ps"], [by["MDA_rest"][0.0001]["G_FL"] - by["aLDA"][0.0001]["G_FL"]]
    labels35, vals35 = ["stage1\n5e9/120ps"], [by["MDA_rest"][0.35]["G_FL"] - by["eHDA_045"][0.35]["G_FL"]]
    for k, l in [("gdot1e-2_P0", "1e10/120ps"), ("gdot2e-3_P0", "2e9/120ps"), ("parent_eHDA_P0", "from eHDA"), ("rep2_P0", "rep2")]:
        if k in sens: labels0.append(l); vals0.append(sens[k]["G_FL"] - by["aLDA"][0.0001]["G_FL"])
    for k, l in [("gdot1e-2_P35", "1e10/120ps"), ("gdot2e-3_P35", "2e9/120ps"), ("longrest_P35", "rest 470ps"), ("parent_eHDA_P35", "from eHDA"), ("rep2_P35", "rep2")]:
        if k in sens: labels35.append(l); vals35.append(sens[k]["G_FL"] - by["eHDA_045"][0.35]["G_FL"])
    x0 = np.arange(len(labels0))
    x35 = np.arange(len(labels35)) + len(labels0) + 0.8
    ax1.bar(x0, vals0, color="C0", alpha=0.85, label="P=0.1 MPa (vs aLDA)")
    ax1.bar(x35, vals35, color="C1", alpha=0.85, label="P=0.35 GPa (vs eHDA_045)")
    ax1.set_xticks(np.concatenate([x0, x35])); ax1.set_xticklabels(labels0 + labels35, fontsize=6.8, rotation=32, ha="right")
    ax1.axhline(0, color="k", lw=0.8); ax1.set_ylabel(r"$\Delta G_{\mathrm{FL}}$ (kJ/mol)")
    ax1.set_title("Shear-rate, rest-time & parent-state checks"); ax1.legend(fontsize=7.5); ax1.grid(alpha=0.25, axis="y")

    # Panel 2: Finite-size scaling N=288, 576, 1024
    fss = s2b.get("fss", {})
    Ns = [288]
    d0 = [by["MDA_rest"][0.0001]["G_FL"] - by["aLDA"][0.0001]["G_FL"]]
    d35 = [by["MDA_rest"][0.35]["G_FL"] - by["eHDA_045"][0.35]["G_FL"]]
    d35_l = [by["MDA_rest"][0.35]["G_FL"] - by["aLDA"][0.35]["G_FL"]]
    for lbl, Nv in [("N576", 576)]:
        if lbl in fss:
            Ns.append(Nv)
            r = fss[lbl]
            d0.append(r["MDA_0"]["G_FL"] - r["aLDA_0"]["G_FL"])
            d35.append(r["MDA_35"]["G_FL"] - r["eHDA45_35"]["G_FL"])
            d35_l.append(r["MDA_35"]["G_FL"] - r["aLDA_35"]["G_FL"])
    Ns_0 = list(Ns); d0_all = list(d0)
    if s2c and "MDA_0" in s2c["rows"] and "aLDA_0" in s2c["rows"]:
        Ns_0.append(1024)
        d0_all.append(s2c["rows"]["MDA_0"]["G_FL"] - s2c["rows"]["aLDA_0"]["G_FL"])
    ax2.plot(Ns_0, d0_all, "o-", color="C0", label="0.1 MPa: MDA − aLDA")
    ax2.plot(Ns, d35, "s-", color="C1", label="0.35 GPa: MDA − eHDA_045")
    ax2.plot(Ns, d35_l, "^--", color="C2", label="0.35 GPa: MDA − aLDA")
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_xticks(sorted(set(Ns_0))); ax2.set_xlabel("System size N (molecules)"); ax2.set_ylabel(r"$\Delta G_{\mathrm{FL}}$ (kJ/mol)")
    ax2.set_title("Finite-size scaling (N=288, 576, 1024)"); ax2.legend(fontsize=7.5); ax2.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_protocol_and_fss.png"), dpi=140)
    plt.close()

print("\nSaved analysis_summary.json and figures in", FIG_DIR)
