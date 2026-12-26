"""Historical statistics on the original 186 rows only. Use analysis_revision.py for revised results."""
from paths import DATA_DIR, json_safe
import json, os
import numpy as np
from scipy.stats import spearmanr
from scipy.integrate import quad



def S_kane(u):
    """Exact Kane trajectory-averaging suppression factor:
    S(u) = (2/pi) int_0^pi cos^2(t) / (1 + u sin^2(t))^(5/2) dt."""
    if u <= 0:
        return 1.0
    val, _ = quad(lambda t: np.cos(t)**2 / (1.0 + u * np.sin(t)**2)**2.5, 0.0, np.pi, epsabs=1e-12, epsrel=1e-10)
    return float((2.0 / np.pi) * val)

def load_refined():
    rows = []
    for fname, tag in [
        ("suite1a_phi0_fine.json", "MgO_phi0"),
        ("suite1b_phi45_fine.json", "MgO_phi45"),
        ("suite2_ablation_fine.json", "ablation_Eg_d"),
    ]:
        p = os.path.join(DATA_DIR, fname)
        for r in json.load(open(p)):
            ff = r["fit_full"]; fu = r["fit_undr"]; fa = r.get("fit_adia", {})
            if not (ff.get("resolved") and fu.get("resolved")): continue
            sig0 = ff.get("sigma_F0", np.nan)
            if sig0 is None or not np.isfinite(sig0) or sig0 <= 0: continue
            tp = r["params"]
            dP = ff["P"] - r["eg0_ev"]
            dPa = (fa["P"] - r["eg0_ev"]) if fa.get("resolved") else np.nan
            dPu = fu["P"] - r["eg0_ev"]
            eg_w = r["eg0_ev"] / r["omega_ev"]
            xi_F = tp["xi_F"]
            eta_R = tp["eta_R"]
            w_over_eg = r["omega_ev"] / r["eg0_ev"]
            chi_kane = (eta_R**2 / (1.0 - w_over_eg**2)) * S_kane(4.0 * xi_F**2)
            chi_kane_asymp = (4.0 / (3.0 * np.pi)) * (eta_R**2 / xi_F) if xi_F > 0 else np.nan
            # Also effective angle-aware chi_kane_eff using exact S_kane
            row = dict(
                tag=tag, lam_nm=r["lam_nm"], omega_ev=r["omega_ev"], phi_deg=r["phi_deg"],
                F0=r["F0"], F_VA=r["F_V_per_A"], eg0_ev=r["eg0_ev"], vsp_ev=r["vsp_ev"],
                d0=tp["d0"], mu=tp["mu"], eg_over_w=eg_w, pop_end=r["pop_end"],
                P=ff["P"], dP=dP, abs_dP=abs(dP), dP_rel=abs(dP)/r["eg0_ev"],
                dP_signed_rel=dP/r["eg0_ev"], dPa=dPa, dPu=dPu,
                dP_inter=(r["fit_inter"]["P"] - r["eg0_ev"]) if (r.get("fit_inter") and r["fit_inter"].get("resolved")) else np.nan,
                sig0=sig0, z=abs(dP)/sig0, za=abs(dPa)/sig0 if np.isfinite(dPa) else np.nan,
                fail=int(abs(dP) > sig0), fail_005=int(abs(dP) > 0.5*sig0), fail_020=int(abs(dP) > 2.0*sig0),
                fail_a=int(abs(dPa) > sig0) if np.isfinite(dPa) else 0,
                phase_slip=int(ff.get("phase_slip", False)), rmse=ff["rmse"], dPhi_fu=r["rms_dphi_fu"],
                dPhi_au=r["rms_dphi_au"], n_harm=ff["n_harm"],
                chi_kane=chi_kane, dE_kane_ev=chi_kane*r["eg0_ev"],
                chi_kane_asymp=chi_kane_asymp,
                Xi_kane=(chi_kane*r["eg0_ev"])/sig0,
                Xi_AS_eff=abs(tp["dE_AS_eff_ev"])/sig0,
                Xi_ad_eff=abs(tp["dE_ad_eff_ev"])/sig0,
                Xi_AS0=abs(tp["dE_AS0_ev"])/sig0,
                Xi_etaR2=(tp["eta_R2"]*r["eg0_ev"])/sig0,
                Xi_etaP=(tp["eta_P"]*r["eg0_ev"])/sig0,
                Xi_Fbl=tp["F_bloch"],
                mp_low=int(eg_w < 5.5),
            )
            for k in ["gamma_K", "inv_gamma_K", "F_bloch", "eta_R", "eta_R2", "xi_F", "eta_P",
                      "chi_AS0", "chi_AS_static0", "chi_AS_eff", "chi_ad_eff", "chi_AS_tun",
                      "chi_Fl0", "w_LZ", "mp_det", "dE_AS_eff_ev", "dE_ad_eff_ev", "dE_AS0_ev"]:
                row[k] = tp[k]
            rows.append(row)
    return rows

def roc_auc(y, s):
    y = np.asarray(y, int); s = np.asarray(s, float)
    ok = np.isfinite(s); y, s = y[ok], s[ok]
    n1 = int(np.sum(y == 1)); n0 = int(np.sum(y == 0))
    if n1 == 0 or n0 == 0: return np.nan
    order = np.argsort(s); ranks = np.empty_like(order, dtype=float)
    ss = s[order]; i = 0
    while i < len(ss):
        j = i
        while j + 1 < len(ss) and ss[j+1] == ss[i]: j += 1
        ranks[order[i:j+1]] = 0.5*(i+j) + 1.0
        i = j + 1
    auc = (np.sum(ranks[y == 1]) - n1*(n1+1)/2.0) / (n1*n0)
    # Historical comparison allowed either sign. analysis_revision.roc fixes the direction.
    return float(max(auc, 1.0 - auc))

def best_ba(y, s):
    y = np.asarray(y, int); s = np.asarray(s, float)
    ok = np.isfinite(s); y, s = y[ok], s[ok]
    best = (0.0, np.nan)
    for thr in np.unique(s):
        for sgn in (1, -1):
            pred = (s >= thr) if sgn == 1 else (s <= thr)
            tp = np.sum((pred==1)&(y==1)); fn = np.sum((pred==0)&(y==1))
            tn = np.sum((pred==0)&(y==0)); fp = np.sum((pred==1)&(y==0))
            if tp+fn==0 or tn+fp==0: continue
            ba = 0.5*(tp/(tp+fn) + tn/(tn+fp))
            if ba > best[0]: best = (float(ba), float(thr*sgn))
    return best

def print_table(rows, title, target_col="dP_rel", fail_col="fail", z_col="z"):
    print(f"\n==================== {title} (N={len(rows)}, fail={sum(r[fail_col] for r in rows)}) ====================")
    print(f"Control max|P_undr-P0| = {max(abs(r['dPu']) for r in rows):.4e} eV (median={np.median([abs(r['dPu']) for r in rows]):.4e} eV)")
    y = np.array([r[fail_col] for r in rows])
    tval = np.array([abs(r[target_col]) for r in rows])
    zval = np.array([r[z_col] for r in rows])
    keys = [
        ("chi_AS_eff", "traj-avg AC-Stark"),
        ("chi_ad_eff", "traj-avg ad. Rabi"),
        ("chi_kane",   "analytic Kane S(4xi^2)"),
        ("chi_AS0",    "Gamma AC-Stark/BS"),
        ("chi_Fl0",    "Gamma 2-lvl Floquet"),
        ("eta_R",      "Rabi/Eg = F*d0/Eg"),
        ("eta_R2",     "(F*d0/Eg)^2"),
        ("w_LZ",       "LZ exp(-pi*Eg/4Fd)"),
        ("inv_gamma_K","1/gamma_K"),
        ("eta_P",      "U_p/Eg"),
        ("F_bloch",    "Bloch/Floquet F*a/w"),
        ("xi_F",       "Rabi/w = F*d0/w"),
        ("pop_end",    "CB pop_end (diag)"),
        ("Xi_AS_eff",  "dE_AS_eff/sig0"),
        ("Xi_ad_eff",  "dE_ad_eff/sig0"),
        ("Xi_kane",    "dE_Kane/sig0"),
        ("Xi_AS0",     "dE_AS0/sig0"),
        ("Xi_etaR2",   "etaR2*Eg/sig0"),
        ("Xi_etaP",    "Up/sig0"),
    ]
    print(f"{'Parameter':14s} {'rho(|dP|/Eg)':>12s} {'R2_loglog':>10s} {'R2_id':>8s} {'slope':>7s} {'AUC':>7s} {'BalAcc':>7s} {'thr':>9s} {'rho(z)':>8s}")
    out = {}
    for k, _ in keys:
        x = np.array([abs(r[k]) if r[k] is not None and np.isfinite(r[k]) else np.nan for r in rows])
        ok = np.isfinite(x) & (x > 0) & np.isfinite(tval) & (tval > 0)
        if np.sum(ok) < 5: continue
        rho = float(spearmanr(x[ok], tval[ok]).statistic)
        okz = np.isfinite(x) & np.isfinite(zval)
        rhoz = float(spearmanr(x[okz], zval[okz]).statistic)
        lx, ly = np.log10(x[ok]), np.log10(tval[ok])
        sl, ic = np.polyfit(lx, ly, 1)
        r2ll = float(1.0 - np.sum((ly - (sl*lx+ic))**2) / np.sum((ly - np.mean(ly))**2))
        # Direct zero-free-parameter R^2 for y = x (only meaningful for chi_* predictors!)
        r2id = float(1.0 - np.sum((tval[ok] - x[ok])**2) / np.sum((tval[ok] - np.mean(tval[ok]))**2)) if k.startswith("chi_") else np.nan
        auc = roc_auc(y, x)
        ba, thr = best_ba(y, x)
        out[k] = dict(rho=rho, r2_loglog=r2ll, r2_identity=r2id, slope=float(sl), intercept=float(ic), auc=auc, bal_acc=ba, thr=thr, rho_z=rhoz)
        id_s = f"{r2id:8.4f}" if np.isfinite(r2id) else "     ---"
        print(f"{k:14s} {rho:+12.4f} {r2ll:10.4f} {id_s} {sl:7.3f} {auc:7.4f} {ba:7.4f} {thr:9.3e} {rhoz:+8.4f}")
    return out

def main():
    rows = load_refined()
    print(f"Loaded {len(rows)} refined points.")
    res = {}
    res["all"] = print_table(rows, "ALL REFINED (Suite 1a + 1b + 2)")
    off_res = [r for r in rows if r["eg_over_w"] >= 5.5 and r["pop_end"] < 0.25 and r["phase_slip"] == 0]
    res["off_resonant_clean"] = print_table(off_res, "OFF-RESONANT TUNNELING (Eg0/w >= 5.5, pop < 0.25, no slip)")
    res["off_resonant_adia"] = print_table(off_res, "ADIABATIC-STARK CONTROL vs PREDICTORS (Eg0/w>=5.5, pop<0.25)", target_col="dPa", fail_col="fail_a", z_col="za")
    # Zero-free-parameter check on dPa vs dE_AS_eff (in eV!)
    x_e = np.array([r["dE_AS_eff_ev"] for r in off_res])
    y_a = np.array([r["dPa"] for r in off_res])
    y_f = np.array([r["dP"] for r in off_res])
    sl_a, ic_a = np.polyfit(x_e, y_a, 1)
    r2_a_lin = 1.0 - np.sum((y_a - (sl_a*x_e + ic_a))**2) / np.sum((y_a - np.mean(y_a))**2)
    r2_a_zero = 1.0 - np.sum((y_a - x_e)**2) / np.sum((y_a - np.mean(y_a))**2)
    r2_f_zero = 1.0 - np.sum((y_f - x_e)**2) / np.sum((y_f - np.mean(y_f))**2)
    print(f"\n[ZERO-FREE-PARAM CHECK on off-resonant clean, N={len(off_res)}]")
    print(f"  P_adia - P0 vs dE_AS_eff: slope={sl_a:.4f}, intercept={ic_a:+.4f} eV, R2_lin={r2_a_lin:.4f}, R2(y=x)={r2_a_zero:.4f}, median_ratio={np.median(y_a/x_e):.4f}")
    sl_f, ic_f = np.polyfit(x_e, y_f, 1)
    r2_f_lin = 1.0 - np.sum((y_f - (sl_f*x_e + ic_f))**2) / np.sum((y_f - np.mean(y_f))**2)
    print(f"  P_full - P0 vs dE_AS_eff: slope={sl_f:.4f}, intercept={ic_f:+.4f} eV, R2_lin={r2_f_lin:.4f}, R2(y=x)={r2_f_zero:.4f}, median_ratio={np.median(y_f/x_e):.4f}")
    # Also check analytic Kane formula!
    xk = np.array([r["dE_kane_ev"] for r in off_res])
    sl_k, ic_k = np.polyfit(xk, y_a, 1)
    r2_k = 1.0 - np.sum((y_a - (sl_k*xk + ic_k))**2) / np.sum((y_a - np.mean(y_a))**2)
    print(f"  P_adia - P0 vs dE_Kane  : slope={sl_k:.4f}, intercept={ic_k:+.4f} eV, R2_lin={r2_k:.4f}, median_ratio={np.median(y_a/xk):.4f}")
    res["zero_param"] = dict(
        slope_a=float(sl_a), intercept_a=float(ic_a), r2_a_lin=float(r2_a_lin), r2_a_id=float(r2_a_zero),
        slope_f=float(sl_f), intercept_f=float(ic_f), r2_f_lin=float(r2_f_lin), r2_f_id=float(r2_f_zero),
        med_ratio_a=float(np.median(y_a/x_e)), med_ratio_f=float(np.median(y_f/x_e)),
        slope_k=float(sl_k), r2_k_lin=float(r2_k), med_ratio_k=float(np.median(y_a/xk)),
    )

    # Check sigma_Phi sensitivity (0.05, 0.10, 0.20 rad)!
    print("\n[SENSITIVITY to phase uncertainty sigma_Phi]")
    for sp, fc, mult in [(0.05, "fail_005", 0.5), (0.10, "fail", 1.0), (0.20, "fail_020", 2.0)]:
        y = np.array([r[fc] for r in off_res])
        s = np.array([r["Xi_AS_eff"] / mult for r in off_res])
        ba, thr = best_ba(y, s)
        print(f"  sigma_Phi={sp:.2f} rad: fail={int(np.sum(y))}/{len(y)}, AUC={roc_auc(y,s):.4f}, BalAcc={ba:.4f}, thr(Xi_AS_eff)={thr:.3f}")

    # Leave-one-wavelength-out & leave-one-variant-out CV for Xi_AS_eff!
    print("\n[LEAVE-ONE-OUT CROSS-VALIDATION for Xi_AS_eff (off-resonant clean)]")
    lams = sorted(set(r["lam_nm"] for r in off_res))
    accs = []
    for lam in lams:
        tr = [r for r in off_res if r["lam_nm"] != lam]
        te = [r for r in off_res if r["lam_nm"] == lam]
        if len(te) == 0: continue
        _, thr = best_ba([r["fail"] for r in tr], [r["Xi_AS_eff"] for r in tr])
        pred = [int(r["Xi_AS_eff"] >= thr) for r in te]
        acc = np.mean([int(p == r["fail"]) for p, r in zip(pred, te)])
        accs.append(acc)
        print(f"  hold out lam={lam:4d} nm (N={len(te):2d}): thr={thr:.3f}, acc={acc:.3f}")
    print(f"  Mean LOWO accuracy = {np.mean(accs):.3f}")

    # Low-order multiphoton resonance enhancement check (Eg0/w < 5.5 vs >= 5.5)
    mp = [r for r in rows if r["eg_over_w"] < 5.5 and r["pop_end"] < 0.25 and r["phase_slip"] == 0]
    if mp:
        rat_mp = np.median([abs(r["dP"]) / max(r["dE_AS_eff_ev"], 1e-6) for r in mp])
        rat_or = np.median([abs(r["dP"]) / max(r["dE_AS_eff_ev"], 1e-6) for r in off_res])
        print(f"\n[MULTIPHOTON RESONANCE AMPLIFICATION] median |dP|/dE_AS_eff: Eg0/w<5.5 (N={len(mp)}) = {rat_mp:.3f} vs Eg0/w>=5.5 (N={len(off_res)}) = {rat_or:.3f}")
        res["mp_ratio"] = dict(mp=float(rat_mp), off_res=float(rat_or), n_mp=len(mp), n_or=len(off_res))

    # Saturation / depletion regime check (pop >= 0.20 vs pop < 0.20 in off-resonant)
    hi_p = [r for r in rows if r["eg_over_w"] >= 5.5 and r["pop_end"] >= 0.20 and r["phase_slip"] == 0]
    if hi_p:
        rat_hp = np.median([abs(r["dP"]) / max(r["dE_AS_eff_ev"], 1e-6) for r in hi_p])
        print(f"[HIGH-EXCITATION DEPLETION] median |dP|/dE_AS_eff: pop>=0.20 (N={len(hi_p)}) = {rat_hp:.3f}")

    # Separate breakdown by crystal angle phi = 0 vs 45 (Suite 1a vs 1b)
    for tag in ["MgO_phi0", "MgO_phi45", "ablation_Eg_d"]:
        sub = [r for r in off_res if r["tag"] == tag]
        if len(sub) >= 5:
            y = np.array([r["fail"] for r in sub])
            s = np.array([r["Xi_AS_eff"] for r in sub])
            ba, thr = best_ba(y, s)
            ratios = [r["dP"]/r["dE_AS_eff_ev"] for r in sub]
            print(f"  Subset {tag:14s} (N={len(sub):2d}): AUC={roc_auc(y,s):.4f}, BalAcc={ba:.4f}, thr={thr:.3f}, med(dP/dE_AS_eff)={np.median(ratios):.3f}")

    with open(f"{DATA_DIR}/deep_collapse_analysis.json", "w") as f:
        json.dump(json_safe(res), f, indent=2, allow_nan=False)

if __name__ == "__main__":
    main()
