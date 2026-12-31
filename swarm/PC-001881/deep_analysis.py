#!/usr/bin/env python3
"""Deep statistical & quantitative analysis for PC-001881 (submission-ready tables & JSON)."""
import json
import math
from pathlib import Path
import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
OUT = BASE / "analysis"

def mean_sem(vals):
    a = np.asarray([v for v in vals if v is not None and math.isfinite(v)], dtype=float)
    if len(a) == 0:
        return dict(mean=None, sem=None, std=None, n=0)
    if len(a) == 1:
        return dict(mean=float(a[0]), sem=0.0, std=0.0, n=1)
    s = float(np.std(a, ddof=1))
    return dict(mean=float(np.mean(a)), sem=s / math.sqrt(len(a)), std=s, n=len(a))

def load_elastic(strict=True):
    recs = []
    for p in sorted(DATA.glob("elastic_*.jsonl")):
        if p.name == "elastic_N512.jsonl":
            continue
        for line in open(p):
            if line.strip():
                recs.append(json.loads(line))
    # Deduplicate by (N, state, seed, P_target, dphi_tag)
    uniq = {}
    for r in recs:
        k = (r["N"], r["state"], r["seed"], r.get("P_target"), r.get("dphi_tag"))
        if k not in uniq:
            uniq[k] = r
    recs = list(uniq.values())
    n_tot = len(recs)
    if strict:
        # Require converged force balance, positive SSS, and matched pressure within 5%
        clean = []
        for r in recs:
            if r["max_f"] > 1e-10:
                continue
            if r["N_sss"] < 1:
                continue
            if r.get("P_target") is not None:
                if abs(r["P"] - r["P_target"]) / r["P_target"] > 0.05:
                    continue
            clean.append(r)
        print(f"[ELASTIC] loaded {n_tot} unique records, kept {len(clean)} strict-clean (dropped {n_tot-len(clean)} unconverged/unmatched)")
        return clean, n_tot
    return recs, n_tot

def load_tsv(path):
    with open(path) as f:
        cols = f.readline().strip().split("\t")
    lines = [ln for ln in open(path).readlines()[1:] if ln.strip()]
    rows = []
    for ln in lines:
        toks = ln.split("\t")
        if len(toks) == len(cols):
            rows.append([float(x) for x in toks])
    arr = np.asarray(rows, dtype=float)
    return {c: arr[:, i] for i, c in enumerate(cols)}

def analyze_all():
    OUT.mkdir(parents=True, exist_ok=True)
    recs, n_tot = load_elastic(strict=True)
    results = {"n_elastic_total": n_tot, "n_elastic_clean": len(recs)}

    # 1. Rank-1 decomposition & spectral separation
    print("\n=== 1. RANK-1 ISOSTATIC DECOMPOSITION & EIGENVALUES ===")
    rank1 = {}
    for Pt in [1e-6, 1e-5, 1e-4, 1e-3]:
        sub = [r for r in recs if r.get("P_target") == Pt]
        iso = [r for r in sub if "ISO" in r["state"]]
        sj = [r for r in sub if "SJ" in r["state"]]
        entry = {}
        for lbl, grp in [("ISO", iso), ("SJ", sj)]:
            if not grp: continue
            entry[lbl] = {
                "n": len(grp),
                "dZ": mean_sem([r["dZ"] for r in grp]),
                "align_top_mu": mean_sem([r["align_top_mu"] for r in grp]),
                "l2_over_l1": mean_sem([r["evals_np"][4]/r["evals_np"][5] for r in grp]),
                "l1_over_tr": mean_sem([r["evals_np"][5]/sum(r["evals_np"]) for r in grp]),
                "Cvxz_over_c0mu": mean_sem([(-r["mod_Cnp"]["C_vol_xz"])/(r["c0"]*r["mu_xz"]) for r in grp if abs(r["mu_xz"]) > 0.05]),
                "neg_full_frac": mean_sem([1.0 if min(r["evals_full"]) < 0 else 0.0 for r in grp]),
                "res_np_max": float(max(r["res_np"] for r in grp)),
                "res_full_max": float(max(r["res_full"] for r in grp)),
            }
            e = entry[lbl]
            print(f"  P={Pt:.0e} {lbl:3s} n={e['n']:2d} dZ={e['dZ']['mean']:.3f} align={e['align_top_mu']['mean']:.5f}±{e['align_top_mu']['sem']:.5f} "
                  f"l2/l1={e['l2_over_l1']['mean']:.4f} l1/tr={e['l1_over_tr']['mean']:.4f} "
                  f"Cv/(c0*mu)={str(round(e['Cvxz_over_c0mu']['mean'],4)) if e['Cvxz_over_c0mu']['mean'] else 'nan'} "
                  f"neg_full={e['neg_full_frac']['mean']:.2f} max_res={e['res_full_max']:.1e}")
        rank1[f"{Pt:.0e}"] = entry
    results["rank1"] = rank1

    # 2. Protocol / strain dependence of M_f, c0, and bulk modulus B_np - c0
    print("\n=== 2. FORCE-MOMENT M_f, c0, AND BULK MODULUS ACROSS J-PLANE (P0=1e-4 & 1e-3) ===")
    mf_tab = {}
    for Pt in [1e-5, 1e-4, 1e-3]:
        for N in [512, 1024, 2048, 4096]:
            for st in ["EQ0_ISO", "EQ62_ISO", "EQ62_SJ", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"]:
                grp = [r for r in recs if r["N"] == N and r["state"] == st and r.get("P_target") == Pt]
                if not grp: continue
                k = f"N{N}_{st}_P{Pt:.0e}"
                d = {
                    "n": len(grp),
                    "phi_j": mean_sem([r["phi_j_exact"] for r in grp]),
                    "gamma_j": mean_sem([r["gamma_j_exact"] for r in grp]),
                    "dZ": mean_sem([r["dZ"] for r in grp]),
                    "mu_xz": mean_sem([r["mu_xz"] for r in grp]),
                    "N1_P": mean_sem([r["N1_P"] for r in grp]),
                    "N2_P": mean_sem([r["N2_P"] for r in grp]),
                    "R_A": mean_sem([r["R_A"] for r in grp]),
                    "f_NR": mean_sem([r["f_NR"] for r in grp]),
                    "Mf": mean_sem([r["f_moment"] for r in grp]),
                    "c0": mean_sem([r["c0"] for r in grp]),
                    "B_np": mean_sem([r["mod_Cnp"]["B"] for r in grp]),
                    "B_full": mean_sem([r["mod_Cfull"]["B"] for r in grp]),
                    "Gpar_np": mean_sem([r["mod_Cnp"]["G_par"] for r in grp]),
                    "Gpar_full": mean_sem([r["mod_Cfull"]["G_par"] for r in grp]),
                    "Gpar_C0": mean_sem([r["mod_C0"]["G_par"] for r in grp]),
                    "Gxy_np": mean_sem([r["mod_Cnp"]["G_xy"] for r in grp]),
                    "Gxy_full": mean_sem([r["mod_Cfull"]["G_xy"] for r in grp]),
                    "Gyz_np": mean_sem([r["mod_Cnp"]["G_yz"] for r in grp]),
                    "Gyz_full": mean_sem([r["mod_Cfull"]["G_yz"] for r in grp]),
                    "Gpxz_np": mean_sem([r["mod_Cnp"]["G_pure_xz"] for r in grp]),
                    "Gpxz_full": mean_sem([r["mod_Cfull"]["G_pure_xz"] for r in grp]),
                    "Cvxz_np": mean_sem([-r["mod_Cnp"]["C_vol_xz"] for r in grp]),
                    "Cvxz_full": mean_sem([-r["mod_Cfull"]["C_vol_xz"] for r in grp]),
                    "Gpar_minus_Gperp_np": mean_sem([r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]) for r in grp]),
                    "Gpar_minus_Gperp_full": mean_sem([r["mod_Cfull"]["G_par"] - 0.5*(r["mod_Cfull"]["G_xy"]+r["mod_Cfull"]["G_yz"]) for r in grp]),
                    "c_AI_eff": mean_sem([(r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]))/(r["mu_xz"]**2) for r in grp if abs(r["mu_xz"])>0.05]),
                    "Gvirt_par_dZ": mean_sem([r["mod_Cvirt"]["G_par"]/r["dZ"] for r in grp if r["dZ"]>0.02]),
                    "Gvirt_xy_dZ": mean_sem([r["mod_Cvirt"]["G_xy"]/r["dZ"] for r in grp if r["dZ"]>0.02]),
                    "Gvirt_yz_dZ": mean_sem([r["mod_Cvirt"]["G_yz"]/r["dZ"] for r in grp if r["dZ"]>0.02]),
                    "Bvirt_dZ": mean_sem([(r["mod_Cnp"]["B"]-r["c0"])/r["dZ"] for r in grp if r["dZ"]>0.02]),
                }
                mf_tab[k] = d
                if Pt in (1e-4, 1e-3):
                    print(f"  {k:<24} n={d['n']} phi={d['phi_j']['mean']:.4f} dZ={d['dZ']['mean']:.3f} mu={d['mu_xz']['mean']:.3f} "
                          f"Mf={d['Mf']['mean']:.4f}±{d['Mf']['sem']:.4f} c0={d['c0']['mean']:.4f}±{d['c0']['sem']:.4f} "
                          f"Gpar={d['Gpar_np']['mean']:.5f} Gxy={d['Gxy_np']['mean']:.5f} Gyz={d['Gyz_np']['mean']:.5f} "
                          f"dG={d['Gpar_minus_Gperp_np']['mean']:+.5f}")
    results["elastic_table"] = mf_tab

    # 2b. Pooled M_f, c0, B_np across N=512..4096 + Welch t-tests
    print("\n=== 2b. POOLED M_f, c0, B_np ACROSS N=512..4096 & WELCH t-TESTS ===")
    pooled_mf = {}
    for Pt in [1e-4, 1e-3]:
        p_entry = {}
        for st in ["EQ0_ISO", "EQ62_ISO", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2", "EQ62_SJ"]:
            grp = [r for r in recs if r["state"] == st and r.get("P_target") == Pt]
            if not grp: continue
            p_entry[st] = {
                "n": len(grp),
                "phi_j": mean_sem([r["phi_j_exact"] for r in grp]),
                "gamma_j": mean_sem([r["gamma_j_exact"] for r in grp]),
                "Mf": mean_sem([r["f_moment"] for r in grp]),
                "c0": mean_sem([r["c0"] for r in grp]),
                "B_np": mean_sem([r["mod_Cnp"]["B"] for r in grp]),
            }
            e = p_entry[st]
            print(f"  P={Pt:.0e} {st:<8} n={e['n']:2d} phi={e['phi_j']['mean']:.4f}±{e['phi_j']['sem']:.4f} "
                  f"gj={e['gamma_j']['mean']:.3f}±{e['gamma_j']['sem']:.3f} "
                  f"Mf={e['Mf']['mean']:.4f}±{e['Mf']['sem']:.4f} c0={e['c0']['mean']:.4f}±{e['c0']['sem']:.4f} "
                  f"Bnp={e['B_np']['mean']:.4f}±{e['B_np']['sem']:.4f}")
        wt = {}
        for a, b in [("EQ0_ISO", "EQ64_ISO"), ("EQ64_SJ2", "EQ64_ISO"), ("EQ64_SJ1", "EQ64_ISO")]:
            xa = [r["f_moment"] for r in recs if r["state"] == a and r.get("P_target") == Pt]
            xb = [r["f_moment"] for r in recs if r["state"] == b and r.get("P_target") == Pt]
            if len(xa) >= 2 and len(xb) >= 2:
                t_val, p_val = stats.ttest_ind(xa, xb, equal_var=False)
                wt[f"{a}_vs_{b}"] = {"t": float(t_val), "p": float(p_val)}
                print(f"  Welch P={Pt:.0e} {a} vs {b}: t={t_val:+.2f} sigma (p={p_val:.4g})")
        p_entry["welch_Mf"] = wt
        pooled_mf[f"{Pt:.0e}"] = p_entry
    # Per-non-rattler bulk modulus linear fit B_full/rho_r vs dZ (direct comparison with Pan-Meng-Jin Fig. 8A: 0.146 + 0.0897 dZ at phi_j=0.69)
    b_pmj = {}
    for st in ["EQ0_ISO", "EQ62_ISO", "EQ64_ISO", "EQ64_SJ1", "EQ64_SJ2"]:
        g = [r for r in recs if r["state"] == st and r["dZ"] > 0.005]
        if len(g) >= 5:
            dZ_g = np.array([r["dZ"] for r in g])
            rho_g = np.array([r["f_NR"] * r["phi"] / 0.611592 for r in g])
            B_g = np.array([r["mod_Cfull"]["B"] for r in g]) / rho_g
            cf = np.polyfit(dZ_g, B_g, 1)
            b_pmj[st] = {"n": len(g), "intercept": float(cf[1]), "slope": float(cf[0])}
            print(f"  B_full/rho_r {st:<8} (n={len(g):2d}): {cf[1]:.4f} + {cf[0]:.4f} * dZ")
    pooled_mf["B_full_over_rho_vs_dZ"] = b_pmj
    results["pooled_mf"] = pooled_mf

    # 3. Fit c_AI_eff(dZ) = c0 - a * dZ across ALL clean SJ records (abs(mu_xz) > 0.08, dZ > 0)
    print("\n=== 3. ANISOTROPY INVERSION FIT: (G_par - G_perp)_np / mu^2 = c_AI(dZ) ===")
    sj_all = [r for r in recs if "SJ" in r["state"] and abs(r["mu_xz"]) > 0.08 and r["dZ"] > 0.01]
    dZ_a = np.array([r["dZ"] for r in sj_all])
    cAI_a = np.array([(r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]))/(r["mu_xz"]**2) for r in sj_all])
    c0_a = np.array([r["c0"] for r in sj_all])
    # Fit c_AI - c0 = -a * dZ (zero-intercept) and free linear fit c_AI = A - a * dZ
    a_fixed = -np.sum((cAI_a - c0_a) * dZ_a) / np.sum(dZ_a**2)
    coef_free = np.polyfit(dZ_a, cAI_a, 1) # [slope, intercept]
    # Standard error of slope
    res_f = cAI_a - (coef_free[0]*dZ_a + coef_free[1])
    se_slope = math.sqrt(np.sum(res_f**2) / (len(dZ_a)-2) / np.sum((dZ_a - dZ_a.mean())**2))
    dZ_cross = -coef_free[1] / coef_free[0]
    # Also fit G_virt_trans / dZ across ISO vs SJ
    iso_dZ = [r for r in recs if "ISO" in r["state"] and r["dZ"] > 0.03]
    sj_dZ = [r for r in recs if "SJ" in r["state"] and r["dZ"] > 0.03]
    print(f"  n_SJ={len(sj_all)}: free fit c_AI(dZ) = {coef_free[1]:.4f} + ({coef_free[0]:.4f} ± {se_slope:.4f}) * dZ  => zero-crossing dZ* = {dZ_cross:.3f}")
    print(f"  zero-intercept (c_AI - c0) = -a * dZ: a = {a_fixed:.4f} (mean c0 = {c0_a.mean():.4f} => dZ* = {c0_a.mean()/a_fixed:.3f})")
    cAI_full_a = np.array([(r["mod_Cfull"]["G_par"] - 0.5*(r["mod_Cfull"]["G_xy"]+r["mod_Cfull"]["G_yz"]))/(r["mu_xz"]**2) for r in sj_all])
    coef_full = np.polyfit(dZ_a, cAI_full_a, 1)
    res_full_f = cAI_full_a - (coef_full[0]*dZ_a + coef_full[1])
    se_full = math.sqrt(np.sum(res_full_f**2) / (len(dZ_a)-2) / np.sum((dZ_a - dZ_a.mean())**2))
    dZ_cross_full = -coef_full[1] / coef_full[0]
    print(f"  n_SJ={len(sj_all)}: full fit c_AI^full(dZ) = {coef_full[1]:.4f} + ({coef_full[0]:.4f} ± {se_full:.4f}) * dZ  => zero-crossing dZ* = {dZ_cross_full:.3f}")
    # Pan-Meng-Jin (arXiv:2208.08793) comparison: OLS slopes vs mu^2 at fixed P0, and G_par - G_ISO normalized by rho_r
    pmj_cmp = {}
    dZ_ols, s_pp_np, s_pi_fu_rho = [], [], []
    for Pt in [1e-5, 1e-4, 1e-3]:
        g_all = [r for r in recs if r.get("P_target") == Pt and r["dZ"] > 0.01]
        g_sj = [r for r in g_all if "SJ" in r["state"] and abs(r["mu_xz"]) > 0.08]
        g_iso = [r for r in g_all if "ISO" in r["state"]]
        if g_sj and g_iso:
            giso_fu_rho = np.mean([(r["mod_Cfull"]["G_par"]+r["mod_Cfull"]["G_xy"]+r["mod_Cfull"]["G_yz"])/(3.0*(r["f_NR"]*r["phi"]/0.611592)) for r in g_iso])
            x = np.array([r["mu_xz"]**2 for r in g_sj])
            y_pp = np.array([r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]) for r in g_sj])
            y_pi = np.array([r["mod_Cfull"]["G_par"]/(r["f_NR"]*r["phi"]/0.611592) - giso_fu_rho for r in g_sj])
            sl_pp = float(np.sum(x*y_pp)/np.sum(x**2))
            sl_pi = float(np.sum(x*y_pi)/np.sum(x**2))
            dZm = float(np.mean([r["dZ"] for r in g_sj]))
            dZ_ols.append(dZm); s_pp_np.append(sl_pp); s_pi_fu_rho.append(sl_pi)
            pmj_cmp[f"{Pt:.0e}"] = {"dZ": dZm, "ols_Gpar_minus_Gperp_np": sl_pp, "ols_Gpar_minus_Giso_full_over_rho": sl_pi}
            print(f"  PMJ-style OLS @ P={Pt:.0e} (dZ={dZm:.3f}): (Gpar-Gperp)_np vs mu^2 = {sl_pp:+.4f}, (Gpar-Giso)_full/rho vs mu^2 = {sl_pi:+.4f}")
    if len(dZ_ols) >= 2:
        cf_pp = np.polyfit(dZ_ols, s_pp_np, 1)
        cf_pi = np.polyfit(dZ_ols, s_pi_fu_rho, 1)
        pmj_cmp["fit_ols_par_perp_np"] = {"intercept": float(cf_pp[1]), "slope": float(cf_pp[0])}
        pmj_cmp["fit_ols_par_iso_full_rho"] = {"intercept": float(cf_pi[1]), "slope": float(cf_pi[0])}
        print(f"  PMJ-style OLS linear fits: (Gpar-Gperp)_np: {cf_pp[1]:.4f}{cf_pp[0]:+.4f}*dZ | (Gpar-Giso)_full/rho: {cf_pi[1]:.4f}{cf_pi[0]:+.4f}*dZ")
    # Also check correlation of (Gvirt_par - Gvirt_perp)/dZ with mu^2 and R_A
    dv_a = np.array([(r["mod_Cvirt"]["G_par"] - 0.5*(r["mod_Cvirt"]["G_xy"]+r["mod_Cvirt"]["G_yz"]))/r["dZ"] for r in sj_all])
    mu_a = np.array([abs(r["mu_xz"]) for r in sj_all])
    ra_a = np.array([r["R_A"] for r in sj_all])
    pmj_cmp["dvirt_corr_mu2"] = float(np.corrcoef(mu_a**2, dv_a)[0, 1])
    pmj_cmp["dvirt_corr_RA"] = float(np.corrcoef(ra_a, dv_a)[0, 1])
    print(f"  corr((Gvirt_par-Gvirt_perp)/dZ, mu^2) = {pmj_cmp['dvirt_corr_mu2']:+.3f}, with R_A = {pmj_cmp['dvirt_corr_RA']:+.3f}")
    # Also fit per-group c_AI_eff at each P0
    cAI_by_P = {}
    for Pt in [1e-5, 1e-4, 1e-3]:
        g = [r for r in sj_all if r.get("P_target") == Pt]
        if g:
            cAI_by_P[f"{Pt:.0e}"] = {
                "dZ": mean_sem([r["dZ"] for r in g]),
                "cAI": mean_sem([(r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]))/(r["mu_xz"]**2) for r in g]),
                "cAI_minus_c0": mean_sem([(r["mod_Cnp"]["G_par"] - 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]))/(r["mu_xz"]**2) - r["c0"] for r in g]),
                "cAI_full": mean_sem([(r["mod_Cfull"]["G_par"] - 0.5*(r["mod_Cfull"]["G_xy"]+r["mod_Cfull"]["G_yz"]))/(r["mu_xz"]**2) for r in g]),
                "Gpar_lt_Gperp_frac": mean_sem([1.0 if r["mod_Cnp"]["G_par"] < 0.5*(r["mod_Cnp"]["G_xy"]+r["mod_Cnp"]["G_yz"]) else 0.0 for r in g]),
            }
            c = cAI_by_P[f"{Pt:.0e}"]
            print(f"  P={Pt:.0e} (dZ={c['dZ']['mean']:.3f}, n={c['cAI']['n']:2d}): cAI={c['cAI']['mean']:+.4f}±{c['cAI']['sem']:.4f}, cAI-c0={c['cAI_minus_c0']['mean']:+.4f}±{c['cAI_minus_c0']['sem']:.4f}, frac(Gpar<Gperp)={c['Gpar_lt_Gperp_frac']['mean']:.2f}")
    # Also B_np - c0 = b * dZ
    all_dZ = [r for r in recs if r["dZ"] > 0.03]
    b_iso = mean_sem([(r["mod_Cnp"]["B"]-r["c0"])/r["dZ"] for r in iso_dZ])
    b_sj = mean_sem([(r["mod_Cnp"]["B"]-r["c0"])/r["dZ"] for r in sj_dZ])
    Gvirt_iso = mean_sem([(r["mod_Cvirt"]["G_par"]+r["mod_Cvirt"]["G_xy"]+r["mod_Cvirt"]["G_yz"])/(3*r["dZ"]) for r in iso_dZ])
    Gvirt_sj_trans = mean_sem([0.5*(r["mod_Cvirt"]["G_xy"]+r["mod_Cvirt"]["G_yz"])/r["dZ"] for r in sj_dZ])
    Gvirt_sj_par = mean_sem([r["mod_Cvirt"]["G_par"]/r["dZ"] for r in sj_dZ])
    print(f"  (B-c0)/dZ: ISO={b_iso['mean']:.4f}±{b_iso['sem']:.4f} (n={b_iso['n']}), SJ={b_sj['mean']:.4f}±{b_sj['sem']:.4f} (n={b_sj['n']})")
    print(f"  G_virt/dZ: ISO={Gvirt_iso['mean']:.4f}±{Gvirt_iso['sem']:.4f}, SJ_trans={Gvirt_sj_trans['mean']:.4f}±{Gvirt_sj_trans['sem']:.4f}, SJ_par={Gvirt_sj_par['mean']:.4f}±{Gvirt_sj_par['sem']:.4f}")
    # Finite-size residual shear stress scaling for ISO states: sqrt(<mu_xz^2>) vs N^-1/2
    print("\n=== 4. ISO RESIDUAL ANISOTROPY sqrt(<mu_xz^2>) * sqrt(N) ===")
    iso_fs = {}
    for N in [512, 1024, 2048, 4096]:
        g = [r for r in recs if r["N"] == N and "ISO" in r["state"] and r.get("P_target") == 1e-4]
        if g:
            rms = math.sqrt(np.mean([r["mu_xz"]**2 for r in g]))
            iso_fs[str(N)] = {"n": len(g), "rms_mu_xz": rms, "rms_times_sqrtN": rms * math.sqrt(N)}
            print(f"  N={N:4d} (n={len(g):2d}): rms(mu_xz)={rms:.4f}, rms*sqrt(N)={rms*math.sqrt(N):.3f}")
    results["cAI_fit"] = {"intercept": float(coef_free[1]), "slope": float(coef_free[0]), "se_slope": se_slope, "dZ_cross": float(dZ_cross), "a_zero_int": float(a_fixed), "intercept_full": float(coef_full[1]), "slope_full": float(coef_full[0]), "se_slope_full": se_full, "dZ_cross_full": float(dZ_cross_full), "n_SJ": len(sj_all), "by_P": cAI_by_P, "pmj_comparison": pmj_cmp}
    results["bulk_virt"] = {"b_iso": b_iso, "b_sj": b_sj, "Gvirt_iso": Gvirt_iso, "Gvirt_sj_trans": Gvirt_sj_trans, "Gvirt_sj_par": Gvirt_sj_par}
    results["iso_residual_fs"] = iso_fs

    # 5. Nonlinear shear analysis
    print("\n=== 5. NONLINEAR SHEAR CURVES SUMMARY ===")
    shear_files = sorted((DATA / "shear").glob("*.tsv"))
    by_key = {}
    conv_files = {}
    for p in shear_files:
        if p.stem.startswith("CONV_"):
            conv_files[p.stem] = p
            continue
        toks = p.stem.split("_")
        d = toks[-1]
        N = int(toks[0][1:])
        st = "_".join(toks[1:3])
        seed = int(toks[3][1:])
        Pt = toks[4]
        arr = load_tsv(p)
        if len(arr["gamma"]) < 10:
            continue
        g, P, sd, md, mxz, Z, RA, c0 = arr["gamma"], arr["P"], arr["s_dir"], arr["mu_dir"], arr["mu_xz"], arr["Z_NR"], arr["R_A"], arr["c0"]
        G_init = (sd[1]-sd[0])/g[1]
        dP_init = (P[1]-P[0])/g[1]
        m_pre = g <= 0.5
        imin = int(np.argmin(P[m_pre]))
        Pmin_ratio = float(P[m_pre][imin] / P[0]) if P[0] > 0 else float("nan")
        # Unjamming window
        p_thr = min(1e-9, 1e-4 * P[0]) if P[0] > 0 else 1e-9
        iu = np.where((g <= 0.6) & (P < p_thr))[0]
        unjam = 1.0 if len(iu) > 0 else 0.0
        g_unj = float(g[iu[0]]) if len(iu) > 0 else float("nan")
        # First point where P drops below 0.5*P0 (or unjams) -> check rank-1 slope prediction!
        p_half = np.where((g <= 0.2) & (P < 0.5 * P[0]))[0]
        g_half = float(g[p_half[0]]) if len(p_half) > 0 else float("nan")
        g_pred = float(P[0] / (c0[0] * abs(mxz[0]))) if (c0[0] > 0 and abs(mxz[0]) > 0.03) else float("nan")
        g_rej = float("nan")
        if len(iu) > 0:
            ir = np.where((g > g_unj) & (P > max(1e-7, 1e-2 * P[0])))[0]
            if len(ir) > 0:
                g_rej = float(g[ir[0]])
        # Peak stress & mu
        ip_s = int(np.argmax(sd[m_pre]))
        s_peak, g_s_peak = float(sd[m_pre][ip_s]), float(g[m_pre][ip_s])
        m_pm = m_pre & (P > 1e-7)
        mu_peak, g_mu_peak = (float(md[m_pm].max()), float(g[m_pm][int(np.argmax(md[m_pm]))])) if np.any(m_pm) else (float("nan"), float("nan"))
        # Steady state (g >= 0.55)
        m_ss = g >= 0.55
        m_ss_j = m_ss & (P > 1e-7)
        P_ss = float(np.mean(P[m_ss])) if np.any(m_ss) else float("nan")
        s_ss = float(np.mean(sd[m_ss])) if np.any(m_ss) else float("nan")
        mu_ss = float(s_ss / P_ss) if (np.any(m_ss) and P_ss > 1e-8) else float("nan")
        Z_ss = float(np.mean(Z[m_ss_j])) if np.any(m_ss_j) else float("nan")
        # Memory decay of mu_xz on transverse shear
        g_mem = float("nan")
        if d in ("xy", "yz") and abs(mxz[0]) > 0.03:
            mj = P > 1e-7
            if np.any(mj):
                rat = mxz[mj] / mxz[0]
                ix = np.where(rat <= 1.0/math.e)[0]
                if len(ix) > 0:
                    g_mem = float(g[mj][ix[0]])
        # Exact g_j from jstate json if exists
        jf = DATA / "jstate" / f"N{N}_{st}_s{seed}.json"
        gj_prep = json.loads(jf.read_text()).get("gamma_j", 0.0) if jf.exists() else float("nan")
        # Softening fit of dmu or mu in [3e-4, 2e-2]
        alpha_soft = float("nan")
        if d in ("xy", "yz") or ("ISO" in st and d in ("fwd", "rev")):
            ms = (g >= 1e-4) & (g <= 2e-2) & (md > 1e-5) & (P > 1e-7)
            if np.sum(ms) >= 5:
                alpha_soft = float(np.polyfit(np.log(g[ms]), np.log(md[ms]), 1)[0])
        elif d == "fwd":
            dm = md - md[0]
            ms = (g >= 1e-4) & (g <= 2e-2) & (dm > 1e-5) & (P > 1e-7)
            if np.sum(ms) >= 5:
                alpha_soft = float(np.polyfit(np.log(g[ms]), np.log(dm[ms]), 1)[0])
        # Hardening exponents: mu ~ s^beta and dZ ~ s^nu where P rises cleanly above 2*P0 up to g_s_peak (or g<=0.5)
        beta_h = float("nan"); nu_h = float("nan")
        if np.max(P[m_pre]) > 3.0 * P[0]:
            mh = (g <= 0.45) & (P > 2.0 * P[0]) & (sd > 0) & (arr["dZ"] > 0.02)
            if np.sum(mh) >= 6:
                beta_h = float(np.polyfit(np.log(sd[mh]), np.log(md[mh]), 1)[0])
                nu_h = float(np.polyfit(np.log(sd[mh]), np.log(arr["dZ"][mh]), 1)[0])
        rec = dict(seed=seed, P0=P[0], mu0=md[0], gj_prep=gj_prep, G_init=G_init, dP_init=dP_init,
                   Pmin_ratio=Pmin_ratio, unjam=unjam, g_unj=g_unj, g_half=g_half, g_pred=g_pred,
                   g_rej=g_rej, g_rej_over_gj=(g_rej/gj_prep if (math.isfinite(g_rej) and gj_prep>0.01) else float("nan")),
                   s_peak=s_peak, g_s_peak=g_s_peak, mu_peak=mu_peak, g_mu_peak=g_mu_peak,
                   P_ss=P_ss, s_ss=s_ss, mu_ss=mu_ss, Z_ss=Z_ss, g_mem=g_mem,
                   alpha_soft=alpha_soft, beta_h=beta_h, nu_h=nu_h,
                   n_unconv=float(np.sum(arr["steps"] < 0)),
                   n_unconv_ss=float(np.sum(m_ss & (arr["steps"] < 0))),
                   n_ss=float(np.sum(m_ss)),
                   g_end=float(g[-1]))
        by_key.setdefault((N, st, Pt, d), []).append(rec)

    shear_tab = {}
    bad_starts = 0
    tot_ss_rows = 0; tot_ss_unc = 0
    for key in sorted(by_key.keys()):
        rs = by_key[key]
        N, st, Pt, d = key
        Pt_val = float(Pt[1:])
        for r in rs:
            if abs(r["P0"] - Pt_val) / Pt_val > 0.25:
                bad_starts += 1
            tot_ss_rows += int(r["n_ss"]); tot_ss_unc += int(r["n_unconv_ss"])
        s = {k: mean_sem([r[k] for r in rs]) for k in rs[0].keys() if k != "seed"}
        shear_tab[f"N{N}_{st}_{Pt}_{d}"] = s
        fmt = lambda x, f=".3f": (f"{x:{f}}" if x is not None else "  nan")
        print(f"  {N:4d} {st:<8} {Pt:<5} {d:<4} n={len(rs)} G0={fmt(s['G_init']['mean'],'.4f')} dP0={fmt(s['dP_init']['mean'],'+.4f')} "
              f"Pmin={fmt(s['Pmin_ratio']['mean'],'.3f')} u={fmt(s['unjam']['mean'],'.2f')} gunj={fmt(s['g_unj']['mean'],'.4f')} "
              f"gpred={fmt(s['g_pred']['mean'],'.4f')} grej={fmt(s['g_rej']['mean'],'.3f')} grej/gj={fmt(s['g_rej_over_gj']['mean'],'.2f')} "
              f"spk={fmt(s['s_peak']['mean'],'.2e')} mpk={fmt(s['mu_peak']['mean'],'.3f')} Pss={fmt(s['P_ss']['mean'],'.2e')} "
              f"muss={fmt(s['mu_ss']['mean'],'.3f')} Zss={fmt(s['Z_ss']['mean'],'.3f')} gmem={fmt(s['g_mem']['mean'],'.3f')} "
              f"uss={int(sum(r['n_unconv_ss'] for r in rs))}/{int(sum(r['n_ss'] for r in rs))}")
    print(f"  [AUDIT] unjammed/mismatched starts (>25% from P_target): {bad_starts} | steady-state unconverged rows: {tot_ss_unc}/{tot_ss_rows}")
    results["shear_table"] = shear_tab
    results["shear_audit"] = {"bad_starts": bad_starts, "ss_unconv": tot_ss_unc, "ss_total": tot_ss_rows}

    # 5b. Per-seed reverse-shear unjamming scaling table
    print("\n=== 5b. PER-SEED REVERSE-SHEAR UNJAMMING SCALING (SJ, rev) ===")
    rev_rows = []
    for key in sorted(by_key.keys()):
        N, st, Pt, d = key
        if "SJ" not in st or d != "rev":
            continue
        for r in sorted(by_key[key], key=lambda x: x["seed"]):
            rat_u = r["g_unj"] / r["g_pred"] if (math.isfinite(r["g_unj"]) and math.isfinite(r["g_pred"]) and r["g_pred"] > 0) else float("nan")
            row = dict(N=N, state=st, seed=r["seed"], Pt=Pt, gj=r["gj_prep"], P0=r["P0"],
                       g_pred=r["g_pred"], g_half=r["g_half"], g_unj=r["g_unj"],
                       g_unj_over_pred=rat_u, g_rej=r["g_rej"], g_rej_over_gj=r["g_rej_over_gj"])
            rev_rows.append(row)
            print(f"  N{N} {st:<8} s{r['seed']} {Pt:<5} gj={r['gj_prep']:.4f} P0={r['P0']:.2e} "
                  f"gpred={r['g_pred']:.5f} ghalf={r['g_half']:.5f} gunj={r['g_unj']:.5f} "
                  f"rat={rat_u:.2f} grej={r['g_rej']:.3f} grej/gj={r['g_rej_over_gj']:.2f}")
    results["rev_unjam_table"] = rev_rows

    # 5c. Pan-Meng-Jin shear-then-decompress comparison dataset (if present)
    pmj_f = DATA / "pmj_compare.jsonl"
    if pmj_f.exists():
        print("\n=== 5c. PAN-MENG-JIN SHEAR-THEN-DECOMPRESS PROTOCOL COMPARISON ===")
        precs = [json.loads(ln) for ln in open(pmj_f) if ln.strip()]
        pmj_sum = {}
        for Pt in [1e-5, 1e-4, 1e-3]:
            g = [r for r in precs if r["P_target"] == Pt and r["max_f"] < 1e-10 and abs(r["P"] - Pt)/Pt < 0.05 and abs(r["mu_xz"]) > 0.08]
            if not g: continue
            x = np.array([r["mu_xz"]**2 for r in g])
            y_pp_np = np.array([r["Gpar_np"] - r["Gperp_np"] for r in g])
            y_pp_fu = np.array([r["Gpar_full"] - r["Gperp_full"] for r in g])
            y_pi_fu_rho = np.array([r["Gpar_full"]/r["rho_r"] - r["Giso_full_rho"] for r in g])
            pmj_sum[f"{Pt:.0e}"] = {
                "n": len(g),
                "dZ": mean_sem([r["dZ"] for r in g]),
                "mu": mean_sem([abs(r["mu_xz"]) for r in g]),
                "cAI_pp_np": mean_sem([(r["Gpar_np"]-r["Gperp_np"])/r["mu_xz"]**2 for r in g]),
                "cAI_pp_full": mean_sem([(r["Gpar_full"]-r["Gperp_full"])/r["mu_xz"]**2 for r in g]),
                "ols_pp_np": float(np.sum(x*y_pp_np)/np.sum(x**2)),
                "ols_pp_full": float(np.sum(x*y_pp_fu)/np.sum(x**2)),
                "ols_pi_full_rho": float(np.sum(x*y_pi_fu_rho)/np.sum(x**2)),
                "inv_frac": float(np.mean([1.0 if r["Gpar_np"] < r["Gperp_np"] else 0.0 for r in g])),
                "Gvp_dZ": mean_sem([r["Gvirt_par"]/r["dZ"] for r in g]),
                "Gvt_dZ": mean_sem([r["Gvirt_perp"]/r["dZ"] for r in g]),
            }
            s = pmj_sum[f"{Pt:.0e}"]
            print(f"  PMJ-decomp P={Pt:.0e} (n={s['n']:2d}, dZ={s['dZ']['mean']:.3f}, mu={s['mu']['mean']:.3f}): "
                  f"cAI_pp_np={s['cAI_pp_np']['mean']:+.4f}±{s['cAI_pp_np']['sem']:.4f} "
                  f"ols_pp_np={s['ols_pp_np']:+.4f} ols_pi_full/rho={s['ols_pi_full_rho']:+.4f} "
                  f"inv={s['inv_frac']:.2f} Gvp/dZ={s['Gvp_dZ']['mean']:.4f} Gvt/dZ={s['Gvt_dZ']['mean']:.4f}")
        g3_pmj = [r for r in precs if r["P_target"] == 1e-3 and r["max_f"] < 1e-10 and abs(r["P"]-1e-3)/1e-3 < 0.05]
        g3_sj = [r for r in recs if "SJ" in r["state"] and r.get("P_target") == 1e-3 and abs(r["mu_xz"]) > 0.08]
        g3_iso = [r for r in recs if "ISO" in r["state"] and r.get("P_target") == 1e-3]
        if g3_pmj and g3_sj and g3_iso:
            pre_cmp = {
                "ISO_Gpre": mean_sem([(r["mod_Cpre"]["G_par"]+r["mod_Cpre"]["G_xy"]+r["mod_Cpre"]["G_yz"])/3.0 for r in g3_iso]),
                "SJ_Gpar_pre": mean_sem([r["mod_Cpre"]["G_par"] for r in g3_sj]),
                "SJ_Gperp_pre": mean_sem([0.5*(r["mod_Cpre"]["G_xy"]+r["mod_Cpre"]["G_yz"]) for r in g3_sj]),
                "PMJ_Gpar_pre": mean_sem([r["Gpar_full"]-r["Gpar_np"] for r in g3_pmj]),
                "PMJ_Gperp_pre": mean_sem([r["Gperp_full"]-r["Gperp_np"] for r in g3_pmj]),
                "ISO_Gfull": mean_sem([(r["mod_Cfull"]["G_par"]+r["mod_Cfull"]["G_xy"]+r["mod_Cfull"]["G_yz"])/3.0 for r in g3_iso]),
                "SJ_Gpar_full": mean_sem([r["mod_Cfull"]["G_par"] for r in g3_sj]),
                "PMJ_Gpar_full": mean_sem([r["Gpar_full"] for r in g3_pmj]),
            }
            print(f"  Pre-stress @ P=1e-3: ISO G_pre={pre_cmp['ISO_Gpre']['mean']:+.5f} (G_full={pre_cmp['ISO_Gfull']['mean']:.5f}) | "
                  f"SJ-comp Gpar_pre={pre_cmp['SJ_Gpar_pre']['mean']:+.5f}, Gperp_pre={pre_cmp['SJ_Gperp_pre']['mean']:+.5f} (Gpar_full={pre_cmp['SJ_Gpar_full']['mean']:.5f}) | "
                  f"PMJ-dec Gpar_pre={pre_cmp['PMJ_Gpar_pre']['mean']:+.5f}, Gperp_pre={pre_cmp['PMJ_Gperp_pre']['mean']:+.5f} (Gpar_full={pre_cmp['PMJ_Gpar_full']['mean']:.5f})")
            pmj_sum["prestress_P1e-3"] = pre_cmp
        g_svd = [r for r in precs if "svd_par_off" in r]
        if g_svd:
            po = [r["svd_par_off"] for r in g_svd]; to = [r["svd_tr_off"] for r in g_svd]
            t_rel, p_rel = stats.ttest_rel(to, po)
            pmj_sum["svd_split"] = {
                "par_d": mean_sem([r["svd_par_d"] for r in g_svd]),
                "par_off": mean_sem(po),
                "tr_d": mean_sem([r["svd_tr_d"] for r in g_svd]),
                "tr_off": mean_sem(to),
                "paired_t": float(t_rel), "paired_p": float(p_rel),
            }
            sv = pmj_sum["svd_split"]
            print(f"  PMJ-decomp SVD (n={len(g_svd)}): par={sv['par_d']['mean']:.4f}+{sv['par_off']['mean']:.4f} | "
                  f"trans={sv['tr_d']['mean']:.4f}+{sv['tr_off']['mean']:.4f} | paired t={t_rel:+.2f} sigma (p={p_rel:.4g})")
        results["pmj_decompress_protocol"] = pmj_sum

    # 6. Convergence checks
    print("\n=== 6. NUMERICAL CONVERGENCE CHECKS ===")
    conv = {}
    ref_f = DATA / "shear" / "N512_EQ64_SJ1_s1001_P1e-4_fwd.tsv"
    ref_r = DATA / "shear" / "N512_EQ64_SJ1_s1001_P1e-4_rev.tsv"
    for label, p_ref, p_cmp in [
        ("fwd_dg005_ft12", ref_f, DATA / "shear" / "CONV_dg005_ft12_fwd.tsv"),
        ("fwd_dg010_ft13", ref_f, DATA / "shear" / "CONV_dg010_ft13_fwd.tsv"),
        ("rev_dg005_ft12", ref_r, DATA / "shear" / "CONV_dg005_ft12_rev.tsv"),
        ("fwd_g16", ref_f, DATA / "shear" / "CONV_g16_fwd.tsv"),
        ("rev_g16", ref_r, DATA / "shear" / "CONV_g16_rev.tsv"),
    ]:
        if p_ref.exists() and p_cmp.exists():
            a, b = load_tsv(p_ref), load_tsv(p_cmp)
            # Compare at g <= 0.25 common points (for dg005/ft13) or steady state (for g16)
            if "g16" in label:
                m1 = (b["gamma"] >= 0.55) & (b["gamma"] <= 0.85)
                m2 = b["gamma"] >= 0.90
                conv[label] = {
                    "P_055_085": float(np.mean(b["P"][m1])), "P_090_160": float(np.mean(b["P"][m2])),
                    "mu_055_085": float(np.mean(b["s_dir"][m1])/np.mean(b["P"][m1])),
                    "mu_090_160": float(np.mean(b["s_dir"][m2])/np.mean(b["P"][m2])),
                    "Z_055_085": float(np.mean(b["Z_NR"][m1])), "Z_090_160": float(np.mean(b["Z_NR"][m2])),
                }
                print(f"  {label}: P(0.55-0.85)={conv[label]['P_055_085']:.3e} vs P(0.90-1.60)={conv[label]['P_090_160']:.3e}, "
                      f"mu={conv[label]['mu_055_085']:.3f} vs {conv[label]['mu_090_160']:.3f}, Z={conv[label]['Z_055_085']:.3f} vs {conv[label]['Z_090_160']:.3f}")
            else:
                m = a["gamma"] <= 0.25
                s_cmp = np.interp(a["gamma"][m], b["gamma"], b["s_dir"])
                P_cmp = np.interp(a["gamma"][m], b["gamma"], b["P"])
                # Compare peak stress & peak mu
                mp_a = a["gamma"] <= 0.25
                mp_b = b["gamma"] <= 0.25
                iu_b = np.where((b["gamma"] <= 0.25) & (b["P"] < 1e-9))[0]
                ir_b = np.where((b["gamma"] > (b["gamma"][iu_b[0]] if len(iu_b) else 1.0)) & (b["P"] > 1e-7))[0] if len(iu_b) else []
                conv[label] = {
                    "s_peak_ref": float(a["s_dir"][mp_a].max()), "s_peak_cmp": float(b["s_dir"][mp_b].max()),
                    "P_mean_ref": float(np.mean(a["P"][mp_a])), "P_mean_cmp": float(np.mean(b["P"][mp_b])),
                    "max_rel_P_g1e3": float(np.max(np.abs(a["P"][a["gamma"]<=1e-3] - np.interp(a["gamma"][a["gamma"]<=1e-3], b["gamma"], b["P"])) / np.maximum(a["P"][a["gamma"]<=1e-3], 1e-12))),
                    "g_unj_cmp": float(b["gamma"][iu_b[0]]) if len(iu_b) else None,
                    "g_rej_cmp": float(b["gamma"][ir_b[0]]) if len(ir_b) else None,
                }
                print(f"  {label}: s_pk={conv[label]['s_peak_ref']:.3e} vs {conv[label]['s_peak_cmp']:.3e}, "
                      f"P_mean={conv[label]['P_mean_ref']:.3e} vs {conv[label]['P_mean_cmp']:.3e}, "
                      f"max_rel_P(g<=1e-3)={conv[label]['max_rel_P_g1e3']:.2e}, gunj={conv[label]['g_unj_cmp']}, grej={conv[label]['g_rej_cmp']}")
    # FD elastic cross-check
    fd_p = DATA / "conv_fd_elastic_N512_SJ1.txt"
    cs_p = DATA / "matched" / "N512_EQ64_SJ1_s1001_P1e-4.cs"
    if fd_p.exists() and cs_p.exists():
        import sys; sys.path.insert(0, str(BASE))
        from elastic_exact import compute_tensor
        er = compute_tensor(cs_p)
        lines = fd_p.read_text().splitlines()[1:]
        C_fd = np.array([[float(x) for x in ln.split()] for ln in lines])
        diff = er["C_cauchy_v"] - C_fd
        conv["fd_elastic_N512_SJ1"] = {"max_abs_diff": float(np.max(np.abs(diff))), "max_rel_diff": float(np.max(np.abs(diff))/np.max(np.abs(C_fd)))}
        print(f"  fd_elastic_N512_SJ1: max_abs={conv['fd_elastic_N512_SJ1']['max_abs_diff']:.2e}, max_rel={conv['fd_elastic_N512_SJ1']['max_rel_diff']:.2e}")
    results["convergence"] = conv

    (OUT / "deep_summary.json").write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT / 'deep_summary.json'}")

if __name__ == "__main__":
    analyze_all()
