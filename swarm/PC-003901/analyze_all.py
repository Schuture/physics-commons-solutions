#!/usr/bin/env python3
"""
Master statistical analysis & figure generator for PC-003901:
Tests every piece of the amorphous mismatch free energy / energy decomposition
on the exact 2D swap soft-sphere liquid of Guiselin, Tarjus & Berthier (2022, arXiv:2201.10183).
Saves submission/PC-003901/rfot_ups_data.json and figures/*.png.
"""
import glob, json, math, os, sys
import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_rfot as ar

WORK = "./.tmp/rfot-ups/prod"
OUT_JSON = "submission/PC-003901/rfot_ups_data.json"
FIG_DIR = "submission/PC-003901/figures"


def load_hess():
    hp = f"{WORK}/hess_all.json"
    if os.path.exists(hp):
        raw = json.load(open(hp))
        return {str(float(k)): v for k, v in raw.items()}
    return {}


def main():
    res = {
        "bulk_L8": {},
        "cav_N576": {},
        "is_N576": {},
        "is_N1024": {},
        "hess_N576": load_hess(),
        "decomposition": {},
    }

    for p in sorted(glob.glob(f"{WORK}/bulk_L8_T*.jsonl")):
        d = ar.analyze_pt_file(p)
        T = str(d["meta"]["T"])
        res["bulk_L8"][T] = d

    for p in sorted(glob.glob(f"{WORK}/cav_N576_T*_R*.jsonl")):
        d = ar.analyze_pt_file(p)
        T = str(d["meta"]["T"]); R = int(round(d["meta"]["R"]))
        res["cav_N576"][f"T{T}_R{R}"] = d

    for p in sorted(glob.glob(f"{WORK}/is_N576_T*.jsonl")):
        if p.endswith(".hess.jsonl"):
            continue
        d = ar.analyze_is_swap(p)
        T = str(d["meta"]["T"])
        res["is_N576"][T] = d

    for p in sorted(glob.glob(f"{WORK}/is_N1024_T*.jsonl")):
        if p.endswith(".hess.jsonl"):
            continue
        d = ar.analyze_is_swap(p)
        T = str(d["meta"]["T"])
        res["is_N1024"][T] = d

    # Key helper to fetch R entry regardless of "2" vs "2.0"
    def get_R(d, r):
        rf = float(r)
        ri = str(int(round(rf))) if abs(rf - round(rf)) < 1e-9 else None
        if ri is not None and ri in d:
            return d[ri]
        return d.get(str(r)) or d.get(str(rf))

    Ts = sorted(set(res["is_N576"].keys()) | set(res["bulk_L8"].keys()), key=float)
    print("=== FULL TEMPERATURE DECOMPOSITION ===", flush=True)
    for Ts_k in Ts:
        T = float(Ts_k)
        row = {"T": T}
        b = res["bulk_L8"].get(Ts_k)
        c2 = res["cav_N576"].get(f"T{Ts_k}_R2")
        c4 = res["cav_N576"].get(f"T{Ts_k}_R4")
        isn = res["is_N576"].get(Ts_k)
        hn = res["hess_N576"].get(Ts_k)

        if b:
            row["bulk_eps_pool"] = b["pooled"]["eps_star"]
            row["bulk_eps_pool_se"] = b["pooled_jk_se_eps"]
            row["bulk_eps_pc"] = b["per_cfg_eps_mean"]
            row["bulk_eps_pc_se"] = b["per_cfg_eps_se"]
            row["bulk_dQ_asym"] = b["pooled"]["dQ_asym"]
            row["bulk_dQ_branch"] = b["pooled"]["dQ"]
            row["bulk_Sigma_raw"] = b["per_cfg_eps_mean"] / T
            row["bulk_Sigma_dQ"] = b["per_cfg_eps_mean"] * b["pooled"]["dQ_asym"] / T
            row["bulk_dU_per_N"] = b["pooled"]["dU_hi_lo"] / 64.0
            row["bulk_pt_min"] = b["pt_acc_min"]
            row["bulk_rt"] = b["round_trips_mean"]
            row["bulk_sh"] = b["split_half_eps"]

        if c2 and c4:
            e2p, se2p = c2["per_cfg_eps_mean"], c2["per_cfg_eps_se"]
            e4p, se4p = c4["per_cfg_eps_mean"], c4["per_cfg_eps_se"]
            dq2a, dq4a = c2["pooled"]["dQ_asym"], c4["pooled"]["dQ_asym"]
            dq2b, dq4b = c2["pooled"]["dQ"], c4["pooled"]["dQ"]
            row["Ups_GTB_pc"] = 2.0 * (e2p - e4p)
            row["Ups_GTB_pc_se"] = 2.0 * math.hypot(se2p, se4p)
            row["Ups_GTB_pc_over_T"] = row["Ups_GTB_pc"] / T
            row["Ups_GTB_dQasym_pc"] = 2.0 * (e2p * dq2a - e4p * dq4a)
            row["Ups_GTB_dQasym_pc_se"] = 2.0 * math.hypot(se2p * dq2a, se4p * dq4a)
            row["Ups_GTB_dQasym_over_T"] = row["Ups_GTB_dQasym_pc"] / T
            row["Ups_GTB_dQbr_pc"] = 2.0 * (e2p * dq2b - e4p * dq4b)
            # Pooled comparison
            e2o, se2o = c2["pooled"]["eps_star"], c2["pooled_jk_se_eps"]
            e4o, se4o = c4["pooled"]["eps_star"], c4["pooled_jk_se_eps"]
            row["Ups_GTB_pool"] = 2.0 * (e2o - e4o)
            row["Ups_GTB_pool_se"] = 2.0 * math.hypot(se2o, se4o)
            row["Sigma_GTB_pc"] = (2.0 * e4p - e2p) / T

        if b:
            eb, seb = b["per_cfg_eps_mean"], b["per_cfg_eps_se"]
            dqba = b["pooled"]["dQ_asym"]
            ub = b["pooled"]["dU_hi_lo"] / 64.0
            for R, c in [(2, c2), (4, c4)]:
                if not c:
                    continue
                ec, sec = c["per_cfg_eps_mean"], c["per_cfg_eps_se"]
                dqa = c["pooled"]["dQ_asym"]
                Re = c["radial"]["R_eff_int"]
                Rt = c["radial"]["R_eff_tanh"]
                w = c["radial"]["w_tanh"]
                row[f"cav_R{R}_eps_pc"] = ec
                row[f"cav_R{R}_eps_pc_se"] = sec
                row[f"cav_R{R}_eps_pool"] = c["pooled"]["eps_star"]
                row[f"cav_R{R}_eps_pool_se"] = c["pooled_jk_se_eps"]
                row[f"cav_R{R}_dQ_asym"] = dqa
                row[f"cav_R{R}_Q_asym"] = [c["pooled"]["Q_asym_lo"], c["pooled"]["Q_asym_hi"]]
                row[f"cav_R{R}_dQ_branch"] = c["pooled"]["dQ"]
                row[f"cav_R{R}_Reff_int"] = Re
                row[f"cav_R{R}_Reff_tanh"] = Rt
                row[f"cav_R{R}_w_tanh"] = w
                row[f"cav_R{R}_far_dq"] = c["radial"]["far_dq_mean"]
                row[f"cav_R{R}_pt_min"] = c["pt_acc_min"]
                row[f"cav_R{R}_rt"] = c["round_trips_mean"]
                row[f"cav_R{R}_sh"] = c["split_half_eps"]
                # Single-radius bulk-subtracted tension
                row[f"Ups_app_R{R}"] = 0.5 * R * (ec - eb)
                row[f"Ups_app_R{R}_se"] = 0.5 * R * math.hypot(sec, seb)
                row[f"Ups_app_dQasym_R{R}"] = 0.5 * R * (ec * dqa - eb * dqba)
                row[f"Ups_app_dQasym_R{R}_se"] = 0.5 * R * math.hypot(sec * dqa, seb * dqba)
                # Halo-subtracted geometric tension (raw & dQ_asym corrected, both Reff_int and Reff_tanh)
                if Re > 0 and not math.isnan(Re):
                    row[f"Ups_geom_raw_R{R}"] = (R * R * ec - Re * Re * eb) / (2.0 * Re)
                    row[f"Ups_geom_dQasym_R{R}"] = (R * R * ec * dqa - Re * Re * eb * dqba) / (2.0 * Re)
                    row[f"halo_share_R{R}"] = (Re * Re - R * R) * eb / max(R * R * (ec - eb), 1e-12)
                if Rt > 0 and not math.isnan(Rt):
                    row[f"Ups_geom_tanh_raw_R{R}"] = (R * R * ec - Rt * Rt * eb) / (2.0 * Rt)
                    row[f"Ups_geom_tanh_dQasym_R{R}"] = (R * R * ec * dqa - Rt * Rt * eb * dqba) / (2.0 * Rt)
                # Finite-T excess energy
                row[f"cav_R{R}_dU"] = c["pooled"]["dU_hi_lo"]
                row[f"Ups_U_R{R}"] = (c["pooled"]["dU_hi_lo"] - math.pi * R * R * ub) / (2.0 * math.pi * R)

        if isn:
            Rs = sorted(float(k) for k in isn["by_R"])
            dEs = [get_R(isn["by_R"], r)["dE_IS_mean"] for r in Rs]
            dE_ses = [get_R(isn["by_R"], r)["dE_IS_se"] for r in Rs]
            Ecs = [get_R(isn["by_R"], r)["Ecross_mean"] for r in Rs]
            Ess = [get_R(isn["by_R"], r)["Es_Cam_mean"] for r in Rs]
            # Power law dE_IS = 2*pi*Y * R^theta
            popt, pcov = curve_fit(lambda r, A, th: A * r**th, Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.5, 1.0])
            row["IS_theta_dE"] = float(popt[1])
            row["IS_theta_dE_se"] = float(math.sqrt(pcov[1, 1]))
            # Cammarota fixed theta=1 + curvature offset: dE_IS = 2*pi*Y_inf*R - c
            popt1, pcov1 = curve_fit(lambda r, yinf, c0: 2.0 * math.pi * yinf * r - c0, Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.1, 0.5])
            row["IS_Y_inf"] = float(popt1[0])
            row["IS_Y_inf_se"] = float(math.sqrt(pcov1[0, 0]))
            row["IS_curv_c"] = float(popt1[1])
            row["IS_curv_c_se"] = float(math.sqrt(pcov1[1, 1]))
            # Also Cammarota raw Es power law & curvature fit
            poptc, pcovc = curve_fit(lambda r, A, th: A * r**th, Rs, Ess, p0=[1.0, 1.0])
            row["Cam_theta_Es"] = float(poptc[1])
            row["Cam_theta_Es_se"] = float(math.sqrt(pcovc[1, 1]))
            # Also Cammarota 1-parameter Y_inf*R - delta*R^0.5 (2D analog of 0904.1522 Eq. 1: theta=1, omega=0.5)
            popt_om, pcov_om = curve_fit(lambda r, yinf, d0: 2.0 * math.pi * yinf * r - d0 * np.sqrt(r), Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.2, 0.5])
            row["IS_Y_inf_om05"] = float(popt_om[0])
            row["IS_Y_inf_om05_se"] = float(math.sqrt(pcov_om[0, 0]))
            row["IS_delta_om05"] = float(popt_om[1])
            for r in (2, 3, 4, 5, 6, 8):
                vr = get_R(isn["by_R"], r)
                if vr:
                    row[f"IS_Y_R{r}"] = vr["Y_IS_over_2piR"]
                    row[f"IS_Y_R{r}_se"] = vr["dE_IS_se"] / (2.0 * math.pi * r)
                    row[f"Cam_Y_R{r}"] = vr["Es_Cam_mean"] / (2.0 * math.pi * r)
                    row[f"Ec_Y_R{r}"] = vr["Ecross_mean"] / (2.0 * math.pi * r)
                    row[f"IS_dr_w_R{r}"] = vr["dr_width_sig"]
                    row[f"IS_dr_bg_R{r}"] = vr.get("dr_bg", float("nan"))

        if hn:
            for r in (2, 4, 8):
                hr = get_R(hn, r)
                if hr:
                    row[f"dF_vib_R{r}"] = hr["dF_vib_mean"]
                    row[f"dF_vib_R{r}_se"] = hr["dF_vib_se"]
                    row[f"dS_vib_R{r}"] = hr["dS_vib_mean"]
                    row[f"Ups_harm_R{r}"] = hr["dF_harm_mean"] / (2.0 * math.pi * r)
                    row[f"Ups_dE_sub_R{r}"] = hr["dE_IS_mean"] / (2.0 * math.pi * r)
                    row[f"Ups_vib_R{r}"] = hr["dF_vib_mean"] / (2.0 * math.pi * r)
                    row[f"hess_max_nneg_R{r}"] = hr["max_n_neg"]

        res["decomposition"][Ts_k] = row
        msg = f"T={T:.3f}"
        if "Ups_GTB_pc" in row:
            msg += (f" | GTB={row['Ups_GTB_pc']:.4f}±{row['Ups_GTB_pc_se']:.4f} (/T={row['Ups_GTB_pc_over_T']:.3f})"
                    f" | GTB_dQ={row['Ups_GTB_dQasym_pc']:.4f}±{row['Ups_GTB_dQasym_pc_se']:.4f}"
                    f" | appR2={row['Ups_app_R2']:.4f} (dQ={row['Ups_app_dQasym_R2']:.4f}, geom={row.get('Ups_geom_dQasym_R2', float('nan')):.4f})"
                    f" | appR4={row['Ups_app_R4']:.4f} (dQ={row['Ups_app_dQasym_R4']:.4f}, geom={row.get('Ups_geom_dQasym_R4', float('nan')):.4f})")
        if "IS_Y_R8" in row:
            msg += f" | IS_R8={row['IS_Y_R8']:.4f} (Yinf={row['IS_Y_inf']:.4f}, th={row['IS_theta_dE']:.3f}) | Cam_R8={row['Cam_Y_R8']:.4f}"
        if "Ups_harm_R8" in row:
            msg += f" | harm_R8={row['Ups_harm_R8']:.4f} (vib={row['Ups_vib_R8']:.4f})"
        print(" ", msg, flush=True)

    # Also check +1 size N=1024 IS comparison and save compact JSON (drop huge raw radial? Keep!)
    for Ts_k, d1024 in sorted(res["is_N1024"].items(), key=lambda kv: float(kv[0])):
        print(f"=== +1 SIZE IS N=1024 T={Ts_k} (psi6={d1024['meta']['psi6_mean']:.4f}, fmax={d1024['meta']['fmax_max']:.1e}) ===")
        for rk in sorted(d1024["by_R"], key=float):
            v = d1024["by_R"][rk]
            print(f"  R={rk}: dE_IS/2piR={v['Y_IS_over_2piR']:.4f}±{v['dE_IS_se']/(2*math.pi*float(rk)):.4f} (Cam={v['Es_Cam_mean']/(2*math.pi*float(rk)):.4f}, Ec={v['Ecross_mean']/(2*math.pi*float(rk)):.4f})")

    # Print screened |dphi|<0.02 IS summary
    print("=== IS |dphi|<0.02 SCREENED CHECK ===")
    for Ts_k in sorted(res["is_N576"], key=float):
        d = res["is_N576"][Ts_k]["by_R"]
        parts = []
        for rk in ("2", "4", "8"):
            v = get_R(d, rk)
            if v:
                parts.append(f"R={rk}: all={v['dE_IS_mean']:.3f}±{v['dE_IS_se']:.3f}, scr(n={v['dE_IS_screened_n']})={v['dE_IS_screened_mean']:.3f}±{v['dE_IS_screened_se']:.3f}, dphi0={v['dE_IS_dphi0']:.3f}")
        print(f"  T={Ts_k}: " + " | ".join(parts))

    # Print per-file convergence summary (pt_min, rt, sh, psi6)
    print("=== CONVERGENCE / SPLIT-HALF ===")
    for label, grp in [("bulk", res["bulk_L8"]), ("cav", res["cav_N576"])]:
        for k, d in sorted(grp.items()):
            print(f"  {label} {k}: M={d['M']}, pool={d['pooled']['eps_star']:.4f}±{d['pooled_jk_se_eps']:.4f}, pc={d['per_cfg_eps_mean']:.4f}±{d['per_cfg_eps_se']:.4f}, dQa={d['pooled']['dQ_asym']:.3f}, dQb={d['pooled']['dQ']:.3f}, pt_min={d['pt_acc_min']:.3f}, rt={d['round_trips_mean']:.1f}, sh={[round(x,4) for x in d['split_half_eps']]}, psi6_max={d['psi6_max']:.4f}")

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"[done] saved {OUT_JSON}", flush=True)

    # Figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(FIG_DIR, exist_ok=True)
    dec = res["decomposition"]
    Ts_f = sorted([float(k) for k in dec])

    def ser(key, err_key=None):
        xs, ys, es = [], [], []
        for t in Ts_f:
            r = dec[str(t)]
            if key in r and r[key] is not None and not math.isnan(r[key]):
                xs.append(t); ys.append(r[key])
                es.append(r.get(err_key, 0.0) if err_key else 0.0)
        return xs, ys, es

    # Fig 1: Unified mismatch tension vs T (energy vs harmonic FE vs cavity FE)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
    ax = axes[0]
    for k, ek, lbl, mk, col in [
        ("Cam_Y_R8", None, r"$E_s^{\rm Cam}/(2\pi R)$ ($R=8$, incl. $E_{\rm cross}$)", "s:", "tab:gray"),
        ("IS_Y_R8", "IS_Y_R8_se", r"$\Delta E_{\rm IS}/(2\pi R)$ ($R=8$, cross-sub)", "o-", "tab:red"),
        ("IS_Y_inf", "IS_Y_inf_se", r"$Y_\infty^{\rm IS}$ ($\Delta E_{\rm IS}=2\pi Y_\infty R-c$)", "^--", "tab:orange"),
        ("Ups_harm_R8", None, r"$\Upsilon_{\rm harm}$ ($R=8$, $\Delta E_{\rm IS}+\Delta F_{\rm vib}$)", "D-", "tab:purple"),
        ("Ups_GTB_pc", "Ups_GTB_pc_se", r"$\Upsilon_{\rm GTB}$ raw Eq. (12) ($R=2,4$)", "v-", "tab:blue"),
        ("Ups_GTB_dQasym_pc", "Ups_GTB_dQasym_pc_se", r"$\Upsilon_{\rm GTB}^{\Delta Q}$ ($\Delta Q_{\rm asym}$-corr.)", "P--", "tab:cyan"),
        ("Ups_app_R4", "Ups_app_R4_se", r"$\Upsilon_{\rm app}(R=4)$ bulk-sub", "x-", "tab:green"),
    ]:
        xs, ys, es = ser(k, ek)
        if xs:
            if ek:
                ax.errorbar(xs, ys, yerr=es, fmt=mk, color=col, label=lbl, capsize=3, ms=5.5, lw=1.6)
            else:
                ax.plot(xs, ys, mk, color=col, label=lbl, ms=5.5, lw=1.6)
    ax.axvline(0.115, color="k", ls=":", lw=0.9, alpha=0.5, label=r"$T_{\rm mct}=0.115$")
    ax.set_xlabel("$T$")
    ax.set_ylabel(r"Mismatch tension $\Upsilon(T)$ per unit perimeter")
    ax.set_title("A. Energy vs free-energy mismatch estimators")
    ax.set_ylim(-0.06, 0.45)
    ax.legend(fontsize=6.5, frameon=True, loc="upper right")
    ax.grid(alpha=0.25)

    ax = axes[1]
    for k, lbl, mk, col in [
        ("IS_Y_R8", r"$\Delta E_{\rm IS}/(2\pi R T)$ ($R=8$)", "o-", "tab:red"),
        ("Ups_harm_R8", r"$\Upsilon_{\rm harm}/T$ ($R=8$)", "D-", "tab:purple"),
        ("Ups_GTB_pc", r"$\Upsilon_{\rm GTB}/T$ raw", "v-", "tab:blue"),
        ("Ups_GTB_dQasym_pc", r"$\Upsilon_{\rm GTB}^{\Delta Q}/T$", "P--", "tab:cyan"),
        ("Ups_app_R4", r"$\Upsilon_{\rm app}(R=4)/T$", "x-", "tab:green"),
    ]:
        xs, ys, _ = ser(k)
        if xs:
            ax.plot(xs, [y/x for x, y in zip(xs, ys)], mk, color=col, label=lbl, ms=5.5, lw=1.6)
    ax.axvline(0.115, color="k", ls=":", lw=0.9, alpha=0.5)
    ax.set_xlabel("$T$")
    ax.set_ylabel(r"$\Upsilon(T) / T$")
    ax.set_title(r"B. Test of $\Upsilon \propto T$ (horizontal = proportional to $T$)")
    ax.legend(fontsize=7.6, frameon=True)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/ups_vs_T.png", dpi=150)
    plt.close(fig)

    # Fig 2: Cavity radial overlap profiles q_hi - q_lo across T=0.20, 0.115, 0.07
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    for ax, R in zip(axes, (2, 4)):
        for t in ("0.2", "0.115", "0.07"):
            k = f"T{t}_R{R}"
            if k in res["cav_N576"]:
                rd = res["cav_N576"][k]["radial"]
                ax.plot(rd["r"], rd["dq_r"], lw=1.7,
                        label=f"$T={float(t):.3f}$ ($R_{{\\rm eff}}={rd['R_eff_int']:.2f}, w={rd['w_tanh']:.2f}$)")
        ax.axvline(R, color="k", ls="--", lw=1.0, label=f"nominal $R={R}$")
        ax.set_xlabel("$r$")
        ax.set_ylabel(r"$q_{\rm hi}(r) - q_{\rm lo}(r)$")
        ax.set_title(f"Cavity overlap profile ($R={R}$, $N=576$)")
        ax.set_xlim(0, R + 4.0)
        ax.set_ylim(-0.05, 0.90)
        ax.legend(fontsize=7.5, frameon=True)
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/radial_profiles.png", dpi=150)
    plt.close(fig)

    # Fig 3: IS mismatch energy dE_IS/(2piR) vs R (+ N=1024 overlay) & E_cross dilution
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))
    ax = axes[0]
    cmap = plt.cm.viridis(np.linspace(0.1, 0.92, len(res["is_N576"])))
    for col, (tk, isn) in zip(cmap, sorted(res["is_N576"].items(), key=lambda kv: -float(kv[0]))):
        Rs = sorted(float(k) for k in isn["by_R"])
        ys = [get_R(isn["by_R"], r)["Y_IS_over_2piR"] for r in Rs]
        es = [get_R(isn["by_R"], r)["dE_IS_se"] / (2.0 * math.pi * r) for r in Rs]
        ax.errorbar(Rs, ys, yerr=es, fmt="o-", color=col, capsize=3, ms=5, label=f"$T={float(tk):.3f}$ ($N=576$)")
    if "0.07" in res["is_N1024"]:
        d10 = res["is_N1024"]["0.07"]
        Rs = sorted(float(k) for k in d10["by_R"])
        ys = [get_R(d10["by_R"], r)["Y_IS_over_2piR"] for r in Rs]
        es = [get_R(d10["by_R"], r)["dE_IS_se"] / (2.0 * math.pi * r) for r in Rs]
        ax.errorbar(Rs, ys, yerr=es, fmt="s--", color="k", capsize=3, ms=4.5, label="$T=0.070$ ($N=1024$)")
    ax.set_xlabel("$R$")
    ax.set_ylabel(r"$\Delta E_{\rm IS}(R) / (2\pi R)$")
    ax.set_title("A. Cross-bond-subtracted IS mismatch tension vs $R$")
    ax.set_ylim(0.04, 0.355)
    ax.legend(fontsize=7.0, frameon=True, ncol=2, loc="upper left")
    ax.grid(alpha=0.25)

    ax = axes[1]
    xs_is = sorted([float(k) for k in res["is_N576"]])
    ys_de = [dec[str(t)]["IS_Y_R8"] for t in xs_is]
    ys_ec = [dec[str(t)]["Ec_Y_R8"] for t in xs_is]
    ys_cam = [dec[str(t)]["Cam_Y_R8"] for t in xs_is]
    ax.plot(xs_is, ys_cam, "s:", color="tab:gray", lw=1.7, label=r"Cammarota $E_s^{\rm Cam}/(2\pi R)$")
    ax.plot(xs_is, ys_ec, "^--", color="tab:brown", lw=1.7, label=r"Pure cross-bond $E_{\rm cross}/(2\pi R)$")
    ax.plot(xs_is, ys_de, "o-", color="tab:red", lw=1.8, label=r"Excess $\Delta E_{\rm IS}/(2\pi R)$")
    if all("Ups_vib_R8" in dec[str(t)] for t in xs_is):
        ys_vb = [dec[str(t)]["Ups_vib_R8"] for t in xs_is]
        ys_hm = [dec[str(t)]["Ups_harm_R8"] for t in xs_is]
        ax.plot(xs_is, ys_vb, "v-.", color="tab:blue", lw=1.5, label=r"Harmonic $\Delta F_{\rm vib}/(2\pi R)$")
        ax.plot(xs_is, ys_hm, "D-", color="tab:purple", lw=1.7, label=r"$\Upsilon_{\rm harm}$ ($n=12$ subset)")
    ax.set_xlabel("$T$")
    ax.set_ylabel("Contribution per unit perimeter ($R=8$)")
    ax.set_title(r"B. Breakdown of $E_s^{\rm Cam} = \Delta E_{\rm IS} + E_{\rm cross}$ and $\Delta F_{\rm vib}$")
    ax.legend(fontsize=7.1, frameon=True)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/is_scaling.png", dpi=150)
    plt.close(fig)
    print(f"[done] saved figures to {FIG_DIR}/", flush=True)


if __name__ == "__main__":
    main()
