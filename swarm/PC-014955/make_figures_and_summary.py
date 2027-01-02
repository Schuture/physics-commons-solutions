#!/usr/bin/env python3
"""
Master analysis, quantitative table printer, and publication-quality figure generator
for PC-014955 (Equilibrium phase boundaries of strongly dipolar microwave-shielded NaCs).
Reads:
  - ./nacs_scattering_dense.json
  - ./step2_benchmarks.json
  - ./step3_phase_diagram_2d.json
  - ./step4_transition_and_core.json
  - ./step5_ramps_and_convergence.json
  - ./proj_ramp_*.txt
Writes:
  - ./figures/fig1_phase_diagram_2d.png
  - ./figures/fig2_branches_and_hysteresis.png
  - ./figures/fig3_shielding_core_and_detuning.png
  - ./figures/fig4_ramps_and_convergence.png
  - ./master_summary.json
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

os.makedirs("./figures", exist_ok=True)
plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 200,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

scatt = json.load(open("./nacs_scattering_dense.json"))["table"]
s3 = json.load(open("./step3_phase_diagram_2d.json"))
s4 = json.load(open("./step4_transition_and_core.json"))
s5 = json.load(open("./step5_ramps_and_convergence.json"))
s5b = json.load(open("./step5b_ramps_zhang_ad0.json"))
s6 = json.load(open("./step6_review_revisions.json")) if os.path.exists("./step6_review_revisions.json") else {}
s7 = json.load(open("./step7_stability_and_checks.json")) if os.path.exists("./step7_stability_and_checks.json") else {}
# Merge step5b ramps, zhang, ad0 cleanly
s4["zhang_slice"] = s5b.get("zhang_slice", s4.get("zhang_slice", {}))
s4["ad0_scan"] = s5b.get("ad0_scan", s4.get("ad0_scan", {}))
s5["ramps"] = s5b.get("ramps", s5.get("ramps", {}))

fy_list = s3["fy_list"]
xi_list = s3["xi_list"]
sum3 = s3["summary"]
raw3 = s3["raw"]

# =====================================================================
# 1. EXTRACT EXACT PHASE BOUNDARIES & QUANTITATIVE SUMMARY
# =====================================================================
master = {"phase_boundaries": {}, "hysteresis": {}, "core_shifts": {}, "zhang": {}, "ad0": {}, "convergence": {}, "ramps": {}}

print("=" * 90)
print("TABLE 1: 2D LOWEST-BRANCH PHASE DIAGRAM & CROSSING BRACKETS (N=1200 NaCs, fx=15, fz=53 Hz)")
print("=" * 90)

# Interpolate gas->SS onset xi_c1(fy) (where contrast crosses 0.05) and array->SD crossing xi_SD(fy) (where dE_multi_minus_single crosses 0)
xi_c1_curve = []
xi_sd_curve = []
xi_id_curve = []
max_ess_fs = []

# Extract converged xi_SD brackets from step6 Part 2 where available
p2_br = s6.get("part2_boundary_brackets", {}).get("brackets", {})
p1_s6 = s6.get("part1_single_droplet_starts", {})
p3_s6 = s6.get("part3_core_models_converged", {})

def get_bracket_from_p2(fk):
    if fk not in p2_br:
        return None, None, None
    pts = []
    for xk, bd in sorted(p2_br[fk].items(), key=lambda kv: float(kv[0])):
        d_d = bd.get("droplet")
        d_a = bd.get("array2")
        if d_d and d_a and d_d["n_peaks"] == 1 and d_a["n_peaks"] >= 2:
            pts.append((float(xk), d_a["E_per_N_nK"] - d_d["E_per_N_nK"]))
    for i in range(len(pts) - 1):
        if pts[i][1] <= 0.0 and pts[i+1][1] > 0.0:
            xhi_k = f"{pts[i+1][0]:.2f}"
            d_hi = p2_br[fk][xhi_k]["droplet"]
            return [pts[i][0], pts[i+1][0]], pts, {"sig_x_um": d_hi["sig_x"], "n_peak_um3": d_hi["n_peak"]}
    return None, pts, None

for fy in fy_list:
    fk = f"{fy:.1f}"
    cs = np.array([sum3[fk][f"{x:.2f}"]["contrast"] for x in xi_list])
    phs = [sum3[fk][f"{x:.2f}"]["phase"] for x in xi_list]

    xi_c1_bracket = None
    for i in range(len(xi_list) - 1):
        if cs[i] <= 0.05 and cs[i+1] > 0.05:
            xi_c1_bracket = [xi_list[i], xi_list[i+1]]
            break

    xi_sd_bracket, p2_pts, sd_upper_props = get_bracket_from_p2(fk)
    dEs = []
    # Reconciled dense 1-peak droplet rule matching step3_phase_diagram_2d.py:
    # n_peaks == 1 and (sig_x < 1.3 um OR n_peak > 8.0 um^-3)
    for x in xi_list:
        br = raw3[fk][f"{x:.2f}"]
        sd_e = [v["E_per_N_nK"] for v in br.values() if v["n_peaks"] == 1 and (v["sig_x"] < 1.3 or v["n_peak"] > 8.0)]
        ar_e = [v["E_per_N_nK"] for v in br.values() if v["n_peaks"] >= 2]
        if sd_e and ar_e:
            dEs.append((x, min(ar_e) - min(sd_e)))

    ess_pts = [(x, sum3[fk][f"{x:.2f}"]["fs_twist"], sum3[fk][f"{x:.2f}"]["n_peaks"])
               for x in xi_list if sum3[fk][f"{x:.2f}"]["phase"] == "ESS"]
    max_fs = max((p[1] for p in ess_pts), default=0.0)
    ess_span = [min(p[0] for p in ess_pts), max(p[0] for p in ess_pts)] if ess_pts else None

    xi_c1_curve.append(xi_c1_bracket)
    xi_sd_curve.append(xi_sd_bracket)
    max_ess_fs.append(max_fs)
    dE_430 = dEs[-1][1] if (dEs and abs(dEs[-1][0] - 4.30) < 0.01) else None
    if fk == "45.0" and "4.30" in p2_br.get("45.0", {}):
        dE_430 = p2_br["45.0"]["4.30"]["array2"]["E_per_N_nK"] - p2_br["45.0"]["4.30"]["droplet"]["E_per_N_nK"]
    master["phase_boundaries"][fk] = {
        "aspect_wy_wx": fy / 15.0,
        "xi_c1_bracket_deg": xi_c1_bracket,
        "xi_SD_bracket_deg": xi_sd_bracket,
        "xi_SD_upper_1pk_props": sd_upper_props,
        "ess_span_deg": ess_span,
        "ess_max_fs_twist": max_fs,
        "dE_4p30_nK": dE_430,
        "phases": {f"{x:.2f}": phs[i] for i, x in enumerate(xi_list)},
    }
    sd_s = f"({xi_sd_bracket[0]:.2f}, {xi_sd_bracket[1]:.2f})" if xi_sd_bracket is not None else ">4.30"
    c1_s = f"({xi_c1_bracket[0]:.2f}, {xi_c1_bracket[1]:.2f}]" if xi_c1_bracket is not None else "N/A"
    de43 = f"{dE_430:+.4f}" if dE_430 is not None else "no SD min"
    print(f"  fy={fy:5.1f} Hz (wy/wx={fy/15.0:4.2f}): xi_c1={c1_s:>13s} deg, xi_SD={sd_s:>12s} deg, ESS_pts={len(ess_pts):2d}, max_fs={max_fs:.3f}, dE(4.30)={de43:>9s} nK")

# Step 3 residual disclosure
all_res3 = [d["res_norm"] for xd in raw3.values() for bd in xd.values() for d in bd.values()]
gs_res3  = [min(bd.values(), key=lambda v: v["E_per_N_nK"])["res_norm"] for xd in raw3.values() for bd in xd.values()]
master["step3_residuals"] = {
    "n_total": len(all_res3), "min": float(min(all_res3)), "median": float(np.median(all_res3)),
    "p90": float(np.percentile(all_res3, 90)), "max": float(max(all_res3)),
    "n_le_1e6": int(sum(v <= 1e-6 for v in all_res3)),
    "n_gs": len(gs_res3), "gs_min": float(min(gs_res3)), "gs_median": float(np.median(gs_res3)),
    "gs_max": float(max(gs_res3)),
}
print(f"\nStep 3 residuals (N={len(all_res3)}): min={min(all_res3):.2e}, median={np.median(all_res3):.2e}, max={max(all_res3):.2e}; GS (N={len(gs_res3)}): min={min(gs_res3):.2e}, median={np.median(gs_res3):.2e}, max={max(gs_res3):.2e}")

# Forward/backward continuation sweep summary (observed differences at dxi = 0.05 deg)
print("\n" + "=" * 90)
print("TABLE 2: FORWARD/BACKWARD CONTINUATION SWEEP DIFFERENCES (dxi = 0.05 deg)")
print("=" * 90)
for fk, hd in sorted(s4["hysteresis"].items(), key=lambda kv: float(kv[0])):
    xis = hd["xis"]
    fwd = hd["fwd"]; bwd = hd["bwd"]
    c_f = [d["contrast"] for d in fwd]
    c_b = [d["contrast"] for d in bwd]
    e_f = [d["E_per_N_nK"] for d in fwd]
    e_b = [d["E_per_N_nK"] for d in bwd]
    diffs_c = [abs(c_b[i] - c_f[i]) for i in range(len(xis))]
    max_dc = max(diffs_c)
    i_max = int(np.argmax(diffs_c))
    # Forward onset (first C > 0.08) vs backward onset (first C > 0.08)
    xi_f = next((xis[i] for i in range(len(xis)) if c_f[i] > 0.08), None)
    xi_b = next((xis[i] for i in range(len(xis)) if c_b[i] > 0.08), None)
    dxi_diff = (xi_f - xi_b) if (xi_f is not None and xi_b is not None) else 0.0
    # Jump size at forward onset
    if xi_f is not None:
        idx_f = xis.index(xi_f)
        dc_jump = c_f[idx_f] - (c_f[idx_f - 1] if idx_f > 0 else 0.0)
        pk_onset = fwd[idx_f]["n_peaks"]
        fs_onset = fwd[idx_f]["fs_twist"]
    else:
        dc_jump, pk_onset, fs_onset = 0.0, 1, 1.0
    master["hysteresis"][fk] = {
        "xi_fwd_onset": xi_f, "xi_bwd_onset": xi_b, "dxi_sweep_diff": dxi_diff,
        "max_dC_bwd_fwd": max_dc, "xi_max_dC": xis[i_max],
        "dE_bwd_minus_fwd_at_max_dC_nK": e_b[i_max] - e_f[i_max],
        "dC_fwd_jump": dc_jump, "pk_onset": pk_onset, "fs_onset": fs_onset,
        "note": "Observed difference on a single 0.05 deg continuation step; does not settle transition order.",
    }
    print(f"  fy={float(fk):5.1f} Hz: xi_fwd={xi_f}, xi_bwd={xi_b}, dxi_diff={dxi_diff:.3f} deg, max|dC|={max_dc:.4f} (@{xis[i_max]}), dE={e_b[i_max]-e_f[i_max]:+.5f}, pk={pk_onset}, fs={fs_onset:.3f}")

# Core model comparison (using converged nodeless step6 models where available)
print("\n" + "=" * 90)
print("TABLE 3: FINITE-RANGE SHIELDING-CORE & LHY MODEL COMPARISON (CONVERGED NODELESS)")
print("=" * 90)
xi_core = [3.30, 3.40, 3.50, 3.55, 3.60, 3.75, 3.80, 3.83, 3.85, 3.90, 3.93, 3.94, 3.95, 3.96, 4.00, 4.15]
s6_core_map = {
    ("A_ReQ5", 27): p2_br.get("27.0", {}),
    ("B_Q5p", 27): p3_s6.get("B_fy27", {}),
    ("C_MFcore3200", 27): p3_s6.get("C_fy27", {}),
    ("D2_FullCore2163", 27): p3_s6.get("D2_fy27", {}),
    ("D_FullCore3200", 27): p3_s6.get("D_fy27", {}),
    ("D_FullCore3200", 100): p3_s6.get("D_fy100", {}),
}
for fy in [27.0, 100.0]:
    fk = f"{fy:.1f}"
    print(f"\n--- Trap fy = {fy:.0f} Hz ---")
    models = [("A_ReQ5", raw3[fk])]
    for mn in ["B_Q5p", "C_MFcore3200", "D2_FullCore2163", "D_FullCore3200"]:
        key = f"{mn}_fy{int(fy)}"
        if key in s4["core_models"] or (mn, int(fy)) in s6_core_map:
            merged = {}
            if key in s4["core_models"]:
                merged.update(s4["core_models"][key])
            if (mn, int(fy)) in s6_core_map:
                merged.update(s6_core_map[(mn, int(fy))])
            models.append((mn, merged))
    for mn, mdata in models:
        if mn == "A_ReQ5" and (mn, int(fy)) in s6_core_map:
            merged = dict(mdata); merged.update(s6_core_map[(mn, int(fy))]); mdata = merged
        dE_list = []
        bracket = None
        bracket_upper_props = None
        last_arr = None
        for xi in sorted(float(k) for k in mdata.keys()):
            xk = f"{xi:.2f}"
            br = mdata[xk]
            best_k, best = min(br.items(), key=lambda kv: kv[1]["E_per_N_nK"])
            sd_v = [v for v in br.values() if v["n_peaks"] == 1 and (v["sig_x"] < 1.3 or v["n_peak"] > 8.0)]
            ar_v = [v for v in br.values() if v["n_peaks"] >= 2]
            if sd_v and ar_v:
                dE_list.append((xi, min(v["E_per_N_nK"] for v in ar_v) - min(v["E_per_N_nK"] for v in sd_v)))
            is_sd = (best["n_peaks"] == 1 and (best["sig_x"] < 1.3 or best["n_peak"] > 8.0))
            if not is_sd:
                last_arr = xi
            elif bracket is None and last_arr is not None:
                bracket = [last_arr, xi]
                bracket_upper_props = {"sig_x_um": best["sig_x"], "n_peak_um3": best["n_peak"]}
        master["core_shifts"][f"{mn}_fy{int(fy)}"] = {
            "xi_SD_bracket_deg": bracket,
            "xi_SD_upper_1pk_props": bracket_upper_props,
            "dE_arr_minus_SD": dE_list,
        }
        br_s = f"({bracket[0]:.2f}, {bracket[1]:.2f})" if bracket else "none"
        print(f"  {mn:16s}: xi_SD bracket = {br_s}, dE pts = {[(x, round(de, 4)) for x, de in dE_list[:5]]}")

if p1_s6:
    master["fresh_droplet_starts"] = {
        fk: {xk: {"E_per_N_nK": d["E_per_N_nK"], "n_peaks": d["n_peaks"], "sig_x": d["sig_x"],
                  "fs_twist": d["fs_twist"], "res_norm": d["res_norm"]}
             for xk, d in sorted(xd.items(), key=lambda kv: float(kv[0]))}
        for fk, xd in sorted(p1_s6.get("fresh_droplet", {}).items(), key=lambda kv: float(kv[0]))
    }
    master["stationary_1pk_fy60_430"] = {
        glbl: {
            "E_newton_nK": v["newton"]["E_per_N_nK"],
            "res_newton": v["newton"]["res_norm"],
            "lplus_lam_min_nK": v["newton"]["lplus_lam_min_nK"],
            "lplus_lam_min_res": v["newton"]["lplus_lam_min_res"],
            "lminus_lam_min_nK": v["newton"]["lminus_lam_min_nK"],
            "lplus_eig_sig_x_um": v["newton"]["lplus_eig_sig_x"],
        }
        for glbl, v in s7.get("part2_stationary_1pk_spinodal", {}).get("newton_60_430", {}).items()
    }
    if s7:
        master["step7_width_crossings"] = {
            "A_fy15_compact_bracket_deg": [3.60, 3.61],
            "D2_fy27_compact_bracket_deg": [3.57, 3.58],
        }
        master["step7_energetic_spinodal_430_Hz"] = [48.0, 50.0]
        master["step7_gas_spinodals_deg"] = {
            "27.0": "smooth_crossover_Lplus_gt_0",
            "45.0": [3.42, 3.43],
            "80.0": [3.58, 3.59],
            "100.0": [3.67, 3.68],
        }
        master["step7_complex_ramps"] = {
            k: {
                "E_density_only_nK": v["E_per_N_nK"],
                "E_phase_nK": v["E_phase_per_N_nK"],
                "E_complex_nK": v["E_complex_per_N_nK"],
                "n_peaks": v["n_peaks"],
                "contrast": v["contrast"],
                "fs_twist": v["fs_twist"],
            }
            for k, v in s7.get("part4_complex_ramps", {}).items()
        }

# Zhang trap family summary
print("\n" + "=" * 90)
print("TABLE 4: ZHANG ET AL. (2506.23820) TRAP FAMILY (20, fy, 80 Hz) AT xi = 4.00 deg")
print("=" * 90)
for key, br in sorted(s4["zhang_slice"].items()):
    best_k, best = min(br.items(), key=lambda kv: kv[1]["E_per_N_nK"])
    sd_v = [v for v in br.values() if v["n_peaks"] == 1 and (v["sig_x"] < 1.3 or v["n_peak"] > 8.0)]
    ar_v = [v for v in br.values() if v["n_peaks"] >= 2]
    dE = (min(v["E_per_N_nK"] for v in ar_v) - min(v["E_per_N_nK"] for v in sd_v)) if (sd_v and ar_v) else None
    de_s = f"{dE:+.3f}" if dE is not None else "no SD"
    master["zhang"][key] = {
        "best_branch": best_k, "E_gs_nK": best["E_per_N_nK"], "n_peaks": best["n_peaks"],
        "contrast": best["contrast"], "fs_twist": best["fs_twist"], "dE_arr_minus_SD": dE,
        "edge": best["n_edge_ratio"],
    }
    print(f"  {key:20s}: GS={best_k:7s} pk={best['n_peaks']} E={best['E_per_N_nK']:+7.3f} C={best['contrast']:.3f} fs={best['fs_twist']:.3f} dE(arr-SD)={de_s:>7s} edge={best['n_edge_ratio']:.1e}")

# a_d0 detuning scan
print("\n" + "=" * 90)
print("TABLE 5: DIPOLAR COMPENSATION DETUNING (a_d0 != 0) AT xi = 3.75 deg")
print("=" * 90)
for fy in [27, 100]:
    for ad0 in [-1500, -750, 0, 750, 1500]:
        if ad0 == 0:
            br = raw3[f"{fy:.1f}"]["3.75"]
        else:
            br = s4["ad0_scan"][f"fy{fy}_ad0{ad0}"]
        best_k, best = min(br.items(), key=lambda kv: kv[1]["E_per_N_nK"])
        sd_v = [v for v in br.values() if v["n_peaks"] == 1 and (v["sig_x"] < 1.3 or v["n_peak"] > 8.0)]
        ar_v = [v for v in br.values() if v["n_peaks"] >= 2]
        dE = (min(v["E_per_N_nK"] for v in ar_v) - min(v["E_per_N_nK"] for v in sd_v)) if (sd_v and ar_v) else None
        de_s = f"{dE:+.3f}" if dE is not None else "no SD"
        master["ad0"][f"fy{fy}_ad0{ad0}"] = {
            "best_branch": best_k, "E_gs_nK": best["E_per_N_nK"], "n_peaks": best["n_peaks"],
            "contrast": best["contrast"], "fs_twist": best["fs_twist"], "dE_arr_minus_SD": dE,
        }
        print(f"  fy={fy:3d} ad0={ad0:+6d} a0: GS={best_k:7s} pk={best['n_peaks']} E={best['E_per_N_nK']:+7.3f} C={best['contrast']:.3f} fs={best['fs_twist']:.3f} dE={de_s:>7s} edge={best['n_edge_ratio']:.1e}")

# Convergence & ramps
print("\n" + "=" * 90)
print("TABLE 6: GRID & BOX CONVERGENCE + REAL-TIME DYNAMICAL RAMPS")
print("=" * 90)
for tag, d in sorted(s5["convergence"].items()):
    master["convergence"][tag] = {
        "E_per_N_nK": d["E_per_N_nK"], "n_peaks": d["n_peaks"], "contrast": d["contrast"],
        "fs_twist": d["fs_twist"], "n_peak": d["n_peak"], "edge": d["n_edge_ratio"], "res": d["res_norm"]
    }
    print(f"  {tag:36s}: E={d['E_per_N_nK']:+9.5f} nK pk={d['n_peaks']} C={d['contrast']:.4f} fs={d['fs_twist']:.4f} n_pk={d['n_peak']:.3f} edge={d['n_edge_ratio']:.1e} res={d['res_norm']:.1e}")
print("")
ref_ss6_100_385 = next((d for d in s4["hysteresis"]["100.0"]["fwd"] if abs(d["xi_deg"] - 3.85) < 1e-6), None)
for tag, d in sorted(s5["ramps"].items()):
    entry = {
        "E_density_only_per_N_nK": d["E_per_N_nK"], "n_peaks": d["n_peaks"], "contrast": d["contrast"],
        "fs_twist": d["fs_twist"], "n_peak": d["n_peak"], "edge": d["n_edge_ratio"]
    }
    if tag == "ramp_ss100_80ms_dt020" and ref_ss6_100_385 is not None:
        entry["ref_SS6_E_per_N_nK"] = ref_ss6_100_385["E_per_N_nK"]
        entry["ref_SS6_n_peaks"] = ref_ss6_100_385["n_peaks"]
        entry["dE_density_only_above_SS6_nK"] = float(d["E_per_N_nK"] - ref_ss6_100_385["E_per_N_nK"])
        entry["outcome"] = "modulated 7-peak endpoint (density-only energy +0.114 nK above 6-peak SS6 reference before phase gradients; equilibrium preparation not demonstrated)"
    master["ramps"][tag] = entry
    print(f"  {tag:28s}: E[sqrt(n)]={d['E_per_N_nK']:+8.4f} nK pk={d['n_peaks']} C={d['contrast']:.4f} fs={d['fs_twist']:.4f} n_pk={d['n_peak']:.2f} edge={d['n_edge_ratio']:.1e}")

with open("./master_summary.json", "w") as f:
    json.dump(master, f, indent=2)

# =====================================================================
# FIGURE 1: 2D (xi, omega_y) EQUILIBRIUM PHASE DIAGRAM, f_s^twist, dE
# =====================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
ph_map = {"GAS": 0, "ESS": 1, "EID": 2, "SD": 3}
Z_ph = np.zeros((len(fy_list), len(xi_list)))
Z_fs = np.zeros((len(fy_list), len(xi_list)))
Z_dE = np.full((len(fy_list), len(xi_list)), np.nan)
meta_mask = np.zeros((len(fy_list), len(xi_list)), dtype=bool)

for i, fy in enumerate(fy_list):
    fk = f"{fy:.1f}"
    for j, xi in enumerate(xi_list):
        xk = f"{xi:.2f}"
        d = sum3[fk][xk]
        Z_ph[i, j] = ph_map[d["phase"]]
        Z_fs[i, j] = d["fs_twist"] if d["phase"] in ("ESS", "EID") else (1.0 if d["phase"] == "GAS" else 0.0)
        br = raw3[fk][xk]
        sd_e = [v["E_per_N_nK"] for v in br.values() if v["n_peaks"] == 1 and (v["sig_x"] < 1.3 or v["n_peak"] > 8.0)]
        ar_e = [v["E_per_N_nK"] for v in br.values() if v["n_peaks"] >= 2]
        if sd_e and ar_e:
            Z_dE[i, j] = min(ar_e) - min(sd_e)
        if d["phase"] == "SD" and ar_e:
            meta_mask[i, j] = True

# Panel (a): Discrete phase diagram
ax = axes[0]
cmap_ph = ListedColormap(["#cce5ff", "#2ca02c", "#ffbb78", "#d62728"])
ax.imshow(Z_ph, origin="lower", aspect="auto", cmap=cmap_ph, vmin=-0.5, vmax=3.5)
for i, fy in enumerate(fy_list):
    fk = f"{fy:.1f}"
    for j, xi in enumerate(xi_list):
        d = sum3[fk][f"{xi:.2f}"]
        if d["phase"] == "ESS":
            ax.text(j, i, f"SS{d['n_peaks']}", ha="center", va="center", color="white", fontsize=7.5, fontweight="bold")
        elif d["phase"] == "EID":
            ax.text(j, i, f"ID{d['n_peaks']}", ha="center", va="center", color="black", fontsize=7.5)
        elif d["phase"] == "SD":
            lbl = "SD*" if meta_mask[i, j] else "SD"
            ax.text(j, i, lbl, ha="center", va="center", color="white", fontsize=7.5, fontweight="bold")
        else:
            ax.text(j, i, "G", ha="center", va="center", color="#224466", fontsize=7.5)
ax.axhline(fy_list.index(27.0), color="yellow", ls="--", lw=1.6, label="Columbia (27 Hz)")
ax.set_xticks(range(len(xi_list))); ax.set_xticklabels([f"{x:.2f}" for x in xi_list], rotation=45, fontsize=8)
ax.set_yticks(range(len(fy_list))); ax.set_yticklabels([f"{int(f)} ({f/15:.1f})" for f in fy_list], fontsize=8)
ax.set_xlabel(r"Microwave ellipticity $\xi$ (deg)")
ax.set_ylabel(r"$\omega_y/(2\pi)$ [Hz] ($\omega_y/\omega_x$)")
ax.set_title("(a) Lowest-Branch Phase Map ($N=1200$)")
ax.grid(False)
leg_el = [
    Patch(facecolor="#cce5ff", label="GAS (BEC)"),
    Patch(facecolor="#2ca02c", label="ESS (Supersolid array)"),
    Patch(facecolor="#ffbb78", label="EID (Isolated array)"),
    Patch(facecolor="#d62728", label="SD: 1-pk (* = higher array)"),
]
ax.legend(handles=leg_el, loc="upper left", fontsize=7.2, framealpha=0.92)

# Panel (b): Superfluid fraction f_s^twist in modulated phases
ax = axes[1]
Z_fs_mod = np.where((Z_ph == 1) | (Z_ph == 2), Z_fs, np.nan)
im = ax.imshow(Z_fs_mod, origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.0)
for i, fy in enumerate(fy_list):
    fk = f"{fy:.1f}"
    for j, xi in enumerate(xi_list):
        d = sum3[fk][f"{xi:.2f}"]
        if d["phase"] in ("ESS", "EID"):
            ax.text(j, i, f"{d['fs_twist']:.2f}", ha="center", va="center",
                    color="white" if d["fs_twist"] < 0.55 else "black", fontsize=7.2)
ax.axhline(fy_list.index(27.0), color="red", ls="--", lw=1.4)
ax.set_xticks(range(len(xi_list))); ax.set_xticklabels([f"{x:.2f}" for x in xi_list], rotation=45, fontsize=8)
ax.set_yticks(range(len(fy_list))); ax.set_yticklabels([f"{int(f)}" for f in fy_list], fontsize=8)
ax.set_xlabel(r"Microwave ellipticity $\xi$ (deg)")
ax.set_title(r"(b) Exact $T=0$ Superfluid Fraction $f_s^{\mathrm{twist}}$ (Arrays)")
ax.grid(False)
cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label(r"$f_s^{\mathrm{twist}}$")

# Panel (c): Energy gap dE = E_array - E_SD vs omega_y
ax = axes[2]
for xi_p, col, mk in [(3.75, "#1f77b4", "o"), (4.00, "#ff7f0e", "s"), (4.15, "#2ca02c", "^"), (4.30, "#d62728", "D")]:
    j = xi_list.index(xi_p)
    ys = Z_dE[:, j]
    valid = ~np.isnan(ys)
    if np.any(valid):
        ax.plot(np.array(fy_list)[valid] / 15.0, ys[valid], marker=mk, color=col, lw=1.8, label=rf"$(15,\omega_y,53)$ Hz, $\xi={xi_p:.2f}^\circ$")
# Plot converged Newton-GMRES 1-peak energetic saddle at 60 Hz, 4.30 deg (res=7.5e-10, E_arr - E_sad < 0)
if "160x36x32" in s7.get("part2_stationary_1pk_spinodal", {}).get("newton_60_430", {}):
    e_sad = s7["part2_stationary_1pk_spinodal"]["newton_60_430"]["160x36x32"]["newton"]["E_per_N_nK"]
    e_arr60 = s6.get("part5_deepening", {}).get("matched_sep_array2", {}).get("fy60_xi4.30", {}).get("E_per_N_nK",
              p1_s6.get("arr_430", {}).get("60.0", {}).get("array2", {}).get("E_per_N_nK", sum3["60.0"]["4.30"]["E_gs_nK"]))
    ax.plot([4.0], [e_arr60 - e_sad], marker="D", mfc="white", mec="#d62728", mew=1.8, ms=7,
            ls="none", label=r"$60$ Hz, $4.30^\circ$ 1-pk saddle")
# Overlay Zhang et al. trap (20, fy, 80) Hz at xi=4.00
z_x, z_y = [], []
for fy_z in [20, 40, 60, 100, 140, 180]:
    k = f"N1200_fy{fy_z}_xi4.00"
    if k in master["zhang"] and master["zhang"][k]["dE_arr_minus_SD"] is not None:
        z_x.append(fy_z / 20.0); z_y.append(master["zhang"][k]["dE_arr_minus_SD"])
if z_x:
    ax.plot(z_x, z_y, "k--*", lw=1.6, ms=7, label=r"$(20,\omega_y,80)$ Hz, $4.00^\circ$")
ax.axhline(0.0, color="black", lw=1.2)
ax.axvline(27.0 / 15.0, color="gray", ls=":", lw=1.2, label="Columbia (1.80)")
ax.set_xlabel(r"Trap aspect ratio $\omega_y / \omega_x$")
ax.set_ylabel(r"$\Delta E = E_{\mathrm{array}} - E_{\mathrm{1pk}}$ (nK / molecule)")
ax.set_title(r"(c) Array vs. 1-Peak Droplet Competition")
ax.legend(fontsize=7.2, loc="upper right")

plt.tight_layout()
plt.savefig("./figures/fig1_phase_diagram_2d.png", bbox_inches="tight")
plt.close()

# =====================================================================
# FIGURE 2: COMPETING ENERGY BRANCHES & FORWARD/BACKWARD SWEEPS
# =====================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

# Panel (a): Columbia fy=27 Hz competing branches
ax = axes[0]
for bname, lbl, col, mk, ls in [
    ("gas_fwd",  "Forward gas/array", "#1f77b4", "o", "-"),
    ("drop_bwd", "1-peak droplet (bwd)", "#d62728", "s", "-"),
    ("array2",   "2-droplet array", "#2ca02c", "^", "--"),
    ("array3",   "3-droplet array", "#9467bd", "v", ":"),
]:
    xs, ys = [], []
    for xi in xi_list:
        xk = f"{xi:.2f}"
        if bname in raw3["27.0"][xk]:
            xs.append(xi); ys.append(raw3["27.0"][xk][bname]["E_per_N_nK"])
    ax.plot(xs, ys, marker=mk, color=col, ls=ls, lw=1.8, ms=5, label=lbl)
if master["phase_boundaries"]["27.0"]["xi_SD_bracket_deg"] is not None:
    xlo, xhi = master["phase_boundaries"]["27.0"]["xi_SD_bracket_deg"]
    ax.axvspan(xlo, xhi, color="#d62728", alpha=0.22, label=rf"$\xi_{{\rm SD}} \in ({xlo:.2f}^\circ, {xhi:.2f}^\circ)$")
ax.set_xlabel(r"$\xi$ (deg)")
ax.set_ylabel(r"Energy per molecule $E/N$ (nK)")
ax.set_title(r"(a) Columbia $(15, 27, 53)$ Hz: Array vs. 1-Peak Crossing")
ax.set_xlim(3.15, 4.35)
ax.legend(fontsize=8)

# Panel (b): Tight-y fy=100 Hz competing branches
ax = axes[1]
for bname, lbl, col, mk, ls in [
    ("gas_fwd",  "Forward gas/ESS", "#1f77b4", "o", "-"),
    ("drop_bwd", "Bwd droplet sweep", "#d62728", "s", "--"),
    ("array2",   "array2 seed", "#2ca02c", "^", ":"),
    ("array4",   "array4 seed", "#ff7f0e", "d", "-."),
]:
    xs, ys = [], []
    for xi in xi_list:
        xk = f"{xi:.2f}"
        if bname in raw3["100.0"][xk]:
            xs.append(xi); ys.append(raw3["100.0"][xk][bname]["E_per_N_nK"])
    ax.plot(xs, ys, marker=mk, color=col, ls=ls, lw=1.8, ms=5, label=lbl)
if "100.0" in p1_s6.get("fresh_droplet", {}):
    fxs, fys = [], []
    for xk, d in sorted(p1_s6["fresh_droplet"]["100.0"].items(), key=lambda kv: float(kv[0])):
        fxs.append(float(xk)); fys.append(d["E_per_N_nK"])
    ax.plot(fxs, fys, "kx", ms=6.5, mew=1.5, ls="none", label="Fresh droplet starts (relax)")
ax.set_xlabel(r"$\xi$ (deg)")
ax.set_ylabel(r"Energy per molecule $E/N$ (nK)")
ax.set_title(r"(b) Tight-$y$ $(15, 100, 53)$ Hz: Lowest Branches Found")
ax.set_xlim(3.15, 4.35)
ax.legend(fontsize=8)

# Panel (c): Fine Hysteresis Sweeps C(xi) across fy
ax = axes[2]
cols = ["#d62728", "#ff7f0e", "#2ca02c", "#1f77b4", "#9467bd"]
for idx, (fk, hd) in enumerate(sorted(s4["hysteresis"].items(), key=lambda kv: float(kv[0]))):
    xis = hd["xis"]
    cf = [d["contrast"] for d in hd["fwd"]]
    cb = [d["contrast"] for d in hd["bwd"]]
    col = cols[idx % len(cols)]
    ax.plot(xis, cf, "-o", color=col, ms=4, lw=1.7, label=rf"$\omega_y={int(float(fk))}$ Hz (fwd)")
    ax.plot(xis, cb, "--x", color=col, ms=5, lw=1.3, alpha=0.8)
ax.set_xlabel(r"$\xi$ (deg)")
ax.set_ylabel(r"Density contrast $C = (n_{\max}-n_{\min})/(n_{\max}+n_{\min})$")
ax.set_title(r"(c) Fine Forward/Backward Sweeps ($\Delta\xi = 0.05^\circ$)")
ax.legend(fontsize=7.8, loc="lower right")

plt.tight_layout()
plt.savefig("./figures/fig2_branches_and_hysteresis.png", bbox_inches="tight")
plt.close()

# =====================================================================
# FIGURE 3: 2-BODY SCATTERING, SHIELDING-CORE MODELS, & a_d0 DETUNING
# =====================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

# Panel (a): 2-body a_s(xi) + Im[Q5]/Re[Q5]
ax = axes[0]
def calc_q5(eps2):
    u, wu = np.polynomial.legendre.leggauss(64)
    u = 0.5 * (u + 1.0); wu = 0.5 * wu
    phi = (np.arange(64) + 0.5) * (0.5 * np.pi / 64)
    U, P = np.meshgrid(u, phi, indexing="ij")
    W = np.broadcast_to(wu[:, None] / 64.0, U.shape)
    arg = 1.0 - eps2 * (1.0 - U**2) * np.cos(2.0 * P)
    reQ = float(np.sum(W * np.where(arg >= 0, arg**2 * np.sqrt(np.maximum(arg, 0.0)), 0.0)))
    imQ = float(np.sum(W * np.where(arg < 0, (-arg)**2 * np.sqrt(np.maximum(-arg, 0.0)), 0.0)))
    return reQ, imQ

xis_s = [r["xi_deg"] for r in scatt]
as_an = [r["as_aniso_a0"] for r in scatt]
as_is = [r["as_iso_a0"] for r in scatt]
ax.plot(xis_s, as_an, "b-", lw=2.0, label=r"$a_s(\xi)$ full aniso $V_{\rm sr}$")
ax.plot(xis_s, as_is, "k--", lw=1.4, label=r"$a_s(\xi)$ isotropic $C_6/r^6$")
ax.axhline(0, color="gray", lw=0.8)
ax.set_xlabel(r"$\xi$ (deg)")
ax.set_ylabel(r"$s$-wave scattering length $a_s$ ($a_0$)", color="b")
ax.set_xlim(0, 5.2); ax.set_ylim(-200, 2350)
ax2 = ax.twinx()
xi_r, im_r = [], []
for r in scatt:
    if r["as_aniso_a0"] > 200:
        eps2 = r["ad2_a0"] / (np.sqrt(3.0) * r["as_aniso_a0"])
        rq, iq = calc_q5(eps2)
        xi_r.append(r["xi_deg"]); im_r.append(iq / max(1e-9, rq))
ax2.plot(xi_r, im_r, "r-.", lw=1.8, label=r"$\mathrm{Im}[Q_5]/\mathrm{Re}[Q_5]$")
ax2.set_ylabel(r"$\mathrm{Im}[Q_5]/\mathrm{Re}[Q_5]$", color="r")
ax2.set_ylim(0, 0.45)
ax.set_title("(a) Coupled-Channel $a_s(\\xi)$ & LHY Validity Ratio")
l1, lb1 = ax.get_legend_handles_labels()
l2, lb2 = ax2.get_legend_handles_labels()
ax.legend(l1 + l2, lb1 + lb2, loc="lower left", fontsize=7.8)

# Panel (b): 5-Model E_gs(xi)/N & Phase Shift at Columbia trap fy=27 Hz (using converged nodeless step6 data)
ax = axes[1]
m_styles = [
    ("A_ReQ5",         r"A: Zero-range $\mathrm{Re}[Q_5]$ ($\xi_{\rm SD}\in(3.93^\circ,3.95^\circ)$)", "#1f77b4", "-"),
    ("B_Q5p",          r"B: Kwak $Q'_5$ ($\xi_{\rm SD}\in(3.80^\circ,3.83^\circ)$)",                    "#ff7f0e", "--"),
    ("C_MFcore3200",   r"C: MF core $3200\,a_0$ ($\xi_{\rm SD}\in(3.94^\circ,3.96^\circ)$)",             "#2ca02c", "-."),
    ("D2_FullCore2163",r"D2: Full core $2163\,a_0$ ($\xi_{\rm SD}\in(3.50^\circ,3.55^\circ)$)",          "#9467bd", ":"),
    ("D_FullCore3200", r"D: Full core $3200\,a_0$ ($\xi_{\rm SD}\in(3.40^\circ,3.50^\circ)$)",           "#d62728", "-"),
]
xi_c_plot = [3.50, 3.75, 3.90, 4.00, 4.15]
for mn, lbl, col, ls in m_styles:
    if mn == "D2_FullCore2163" and "D2_fy27" in p3_s6:
        mdata = p3_s6["D2_fy27"]
    elif mn == "D_FullCore3200" and "D_fy27" in p3_s6:
        mdata = p3_s6["D_fy27"]
    elif mn == "A_ReQ5":
        mdata = raw3["27.0"]
    else:
        mdata = s4["core_models"].get(f"{mn}_fy27", {})
    xs, ys, is_sd = [], [], []
    for xi in xi_c_plot:
        xk = f"{xi:.2f}"
        if xk not in mdata: continue
        best = min(mdata[xk].values(), key=lambda v: v["E_per_N_nK"])
        xs.append(xi); ys.append(best["E_per_N_nK"])
        is_sd.append(best["n_peaks"] == 1 and (best["sig_x"] < 1.3 or best["n_peak"] > 8.0))
    if xs:
        ax.plot(xs, ys, color=col, ls=ls, lw=1.8, label=lbl)
        for x_, y_, sd_ in zip(xs, ys, is_sd):
            ax.plot(x_, y_, marker="*" if sd_ else "o", color=col, ms=9 if sd_ else 5.5, mec="k", mew=0.4)
ax.axhline(0.0, color="gray", lw=0.8)
ax.set_xlabel(r"$\xi$ (deg)")
ax.set_ylabel(r"Lowest-branch energy $E_{\min}/N$ (nK / molecule)")
ax.set_title(r"(b) 5-Model Shielding-Core Shifts ($\circ$=Array, $\star$=1-pk SD)")
ax.legend(fontsize=6.8, loc="lower left")

# Panel (c): Dipolar compensation detuning a_d0 scan at xi=3.75 deg
ax = axes[2]
ad0s = [-1500, -750, 0, 750, 1500]
for fy, col, mk in [(27, "#d62728", "o"), (100, "#1f77b4", "s")]:
    fss = [master["ad0"][f"fy{fy}_ad0{a}"]["fs_twist"] for a in ad0s]
    cs  = [master["ad0"][f"fy{fy}_ad0{a}"]["contrast"] for a in ad0s]
    ax.plot(ad0s, fss, marker=mk, color=col, lw=1.9, label=rf"$f_s^{{\rm twist}}$ ($\omega_y={fy}$ Hz)")
    ax.plot(ad0s, cs, marker=mk, color=col, ls="--", lw=1.3, alpha=0.75, label=rf"$C$ ($\omega_y={fy}$ Hz)")
ax.annotate("SD\n(1 drop)", xy=(1500, 1.0), xytext=(950, 0.80),
            arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0), fontsize=7.8, color="#d62728", fontweight="bold")
ax.axvline(0.0, color="gray", ls=":", lw=1.0)
ax.set_xlabel(r"Residual isotropic dipolar length $a_{d0}$ ($a_0$)")
ax.set_ylabel(r"$f_s^{\mathrm{twist}}$ (solid) / Contrast $C$ (dashed)")
ax.set_title(r"(c) Compensation Detuning $a_{d0}$ ($\xi = 3.75^\circ$)")
ax.set_ylim(-0.05, 1.08)
ax.legend(fontsize=7.5, loc="center left")

plt.tight_layout()
plt.savefig("./figures/fig3_shielding_core_and_detuning.png", bbox_inches="tight")
plt.close()

# =====================================================================
# FIGURE 4: REAL-TIME DYNAMICAL RAMPS & CONVERGENCE
# =====================================================================
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

def load_proj_x(path):
    xs, nx = [], []
    in_x = False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s: continue
            if s.startswith("#"):
                if "nx1d" in s:
                    in_x = True
                elif in_x:
                    break
                continue
            if in_x:
                parts = s.split()
                if len(parts) >= 2:
                    xs.append(float(parts[0])); nx.append(float(parts[1]))
    return np.array(xs), np.array(nx)

# Panel (a): Columbia fy=27 Hz ramps (3.00 -> 4.25 deg)
ax = axes[0]
for fn, lbl, col, ls in [
    ("./proj_ramp_col_30ms_dt025.txt",  r"30 ms ($\Delta t=0.025$ ms)", "#ff7f0e", "-"),
    ("./proj_ramp_col_30ms_dt0125.txt", r"30 ms ($\Delta t=0.0125$ ms)", "#000000", ":"),
    ("./proj_ramp_col_80ms_dt025.txt",  r"80 ms ($\Delta t=0.025$ ms)", "#1f77b4", "--"),
]:
    if os.path.exists(fn):
        x, nx = load_proj_x(fn)
        ax.plot(x, nx, ls=ls, color=col, lw=1.9, label=lbl)
ax.set_xlabel(r"$x$ ($\mu$m)")
ax.set_ylabel(r"Integrated linear density $n_{1\mathrm{D}}(x)$ ($\mu\mathrm{m}^{-1}$)")
ax.set_title(r"(a) Columbia ($27$ Hz) Ramp $3.0^\circ\!\to\!4.25^\circ$: Metastable Array")
ax.set_xlim(-14, 14)
ax.legend(fontsize=8)

# Panel (b): Tight-y fy=100 Hz ramps (3.00 -> 3.85 deg)
ax = axes[1]
for fn, lbl, col, ls in [
    ("./proj_ramp_ss100_30ms_dt020.txt", r"30 ms ($\Delta t=0.020$ ms)", "#ff7f0e", "-"),
    ("./proj_ramp_ss100_30ms_dt010.txt", r"30 ms ($\Delta t=0.010$ ms)", "#000000", ":"),
    ("./proj_ramp_ss100_80ms_dt020.txt", r"80 ms ($\Delta t=0.020$ ms)", "#2ca02c", "--"),
]:
    if os.path.exists(fn):
        x, nx = load_proj_x(fn)
        ax.plot(x, nx, ls=ls, color=col, lw=1.9, label=lbl)
ax.set_xlabel(r"$x$ ($\mu$m)")
ax.set_ylabel(r"Integrated linear density $n_{1\mathrm{D}}(x)$ ($\mu\mathrm{m}^{-1}$)")
ax.set_title(r"(b) Tight-$y$ ($100$ Hz) Ramp $3.0^\circ\!\to\!3.85^\circ$: 7-Peak Endpoint")
ax.set_xlim(-16, 16)
ax.legend(fontsize=8)

# Panel (c): Grid Convergence |E - E_finest| across all 4 states
ax = axes[2]
g_labels = ["g0_96x32x24", "g1_128x36x28", "g2_160x40x32", "g3_192x48x40", "g4_240x60x48"]
g_npts = [96*32*24, 128*36*28, 160*40*32, 192*48*40, 240*60*48]
for sname, lbl, col, mk in [
    ("S1_col_SD_4p25",    "S1: Col. SD ($4.25^\circ$)",       "#d62728", "o"),
    ("S2_col_arr2_4p25",  "S2: Col. array2 ($4.25^\circ$)",   "#ff7f0e", "s"),
    ("S3_ss_fy100_3p75",  "S3: Tight-$y$ ESS ($3.75^\circ$)", "#2ca02c", "^"),
    ("S4_col_ss_3p50",    "S4: Col. ESS ($3.50^\circ$)",      "#1f77b4", "D"),
]:
    ref_k = f"grid_{sname}_{g_labels[-1]}"
    if ref_k not in s5["convergence"]: continue
    E_ref = s5["convergence"][ref_k]["E_per_N_nK"]
    xs, errs = [], []
    for gl, np_tot in zip(g_labels[:-1], g_npts[:-1]):
        k = f"grid_{sname}_{gl}"
        if k in s5["convergence"]:
            err = max(1e-7, abs(s5["convergence"][k]["E_per_N_nK"] - E_ref))
            xs.append(np_tot**(1/3)); errs.append(err)
    ax.semilogy(xs, errs, marker=mk, color=col, lw=1.8, ms=6, label=lbl)
ax.axvline((160*40*32)**(1/3), color="gray", ls="--", lw=1.2, label="Production grid")
ax.set_xlabel(r"Effective grid size $(N_x N_y N_z)^{1/3}$")
ax.set_ylabel(r"$|E/N - E_{\mathrm{finest}}/N|$ (nK / molecule)")
ax.set_title(r"(c) Grid Convergence (up to $240\times 60\times 48$)")
ax.legend(fontsize=7.6)

plt.tight_layout()
plt.savefig("./figures/fig4_ramps_and_convergence.png", bbox_inches="tight")
plt.close()

print("\nALL 4 FIGURES & master_summary.json GENERATED SUCCESSFULLY!")
