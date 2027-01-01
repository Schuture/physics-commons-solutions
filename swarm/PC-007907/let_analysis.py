#!/usr/bin/env python3
"""
Pointwise Local Energy Transfer (LET) intermittency & boundary-localization audit (PC-007907).
Computes the pointwise cylindrical LET proxy (Sorriso-Valvo et al. 2018 / Marino & Sorriso-Valvo 2023):
    LET_tot(t, tau)    = -0.5 * (Y^tot_perp(t, tau) . e_lperp) / l_perp
    LET_res(t, tau)    = -0.5 * (Y_res_perp(t, tau) . e_lperp) / l_perp
    LET_noncol(t, tau) = -0.5 * (Y_noncol_perp(t, tau) . e_lperp) / l_perp
conditioned on QQ (quiet-quiet), BD (switchback boundary-crossing), and SS (switchback interior)
at fixed inertial-range lags across PSP E1 (tau=60s), SolO (tau=240s), and Wind (tau=600s).
"""
import json
import os
import numpy as np
import pandas as pd

from psp_solo_analysis import load_psp_spc_day, load_solo_day, MU0, MP
from wind_analysis import load_wind_day, classify_interval

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def compute_let_arrays(B, V, n, Vrel_vec, z_arr, dt_sec, tau_sec, zc=0.25, sin_th_min=0.05):
    step = int(round(tau_sec / dt_sec))
    n0 = float(np.mean(n))
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b = B * conv
    ell_vec = -Vrel_vec * tau_sec
    ell_mag = float(np.linalg.norm(ell_vec))

    dV = V[step:] - V[:-step]
    db = b[step:] - b[:-step]
    B_mid = 0.5 * (B[step:] + B[:-step])
    B_mid_mag = np.linalg.norm(B_mid, axis=1)
    vb = B_mid_mag > 1e-6
    e_B = np.zeros_like(B_mid)
    e_B[vb] = B_mid[vb] / B_mid_mag[vb, None]

    lp_vec = ell_vec[None, :] - (e_B @ ell_vec)[:, None] * e_B
    lp_mag = np.linalg.norm(lp_vec, axis=1)
    vlp = vb & (lp_mag > sin_th_min * ell_mag)  # avoid singular l_perp -> 0 division in pointwise LET
    e_lp = np.zeros_like(lp_vec)
    e_lp[vlp] = lp_vec[vlp] / lp_mag[vlp, None]

    db2 = np.sum(db**2, axis=1)
    dv2 = np.sum(dV**2, axis=1)
    dvdb = np.sum(dV * db, axis=1)
    Y_res = ((dvdb / (db2 + 1e-30)) * (dv2 - db2))[:, None] * db
    dv_orth = dV - (dvdb / (db2 + 1e-30))[:, None] * db
    Y_noncol = (dv2 + db2)[:, None] * dv_orth
    Y_tot = Y_res + Y_noncol

    def to_let(vec):
        vp = vec - np.sum(vec * e_B, axis=1)[:, None] * e_B
        return -0.5 * np.sum(vp * e_lp, axis=1) / (lp_mag + 1e-30) * 1e6

    let_tot = to_let(Y_tot)
    let_res = to_let(Y_res)
    let_non = to_let(Y_noncol)
    s1 = z_arr[:-step] > zc
    s2 = z_arr[step:] > zc
    return dict(
        vlp=vlp, QQ=vlp & (~s1) & (~s2), BD=vlp & (s1 ^ s2), SS=vlp & s1 & s2,
        tot=let_tot, res=let_res, noncol=let_non,
    )


def summarize_let(buckets):
    out = {}
    all_t = np.concatenate(buckets["ALL"]["tot"])
    all_n = np.concatenate(buckets["ALL"]["noncol"])
    sig_t = float(np.std(all_t))
    sig_n = float(np.std(all_n))
    for mk in ["QQ", "BD", "SS", "ALL"]:
        t = np.concatenate(buckets[mk]["tot"])
        r = np.concatenate(buckets[mk]["res"])
        n = np.concatenate(buckets[mk]["noncol"])
        def stats(arr, ref_sig):
            m = float(np.mean(arr))
            sd = float(np.std(arr))
            rms = float(np.sqrt(np.mean(arr**2)))
            kurt = float(np.mean(((arr - m) / (sd + 1e-30))**4))
            ext = float(np.mean(np.abs(arr) > 3.0 * ref_sig))
            return dict(mean=m, rms=rms, abs_mean=float(np.mean(np.abs(arr))),
                        frac_pos=float(np.mean(arr > 0)), kurtosis=kurt, frac_gt_3sig_global=ext)
        out[mk] = dict(
            n_samples=int(len(t)),
            frac_samples=float(len(t) / max(len(all_t), 1)),
            LET_tot=stats(t, sig_t),
            LET_res=stats(r, sig_t),
            LET_noncol=stats(n, sig_n),
        )
    # Fraction of global extreme noncollinear events (|LET_noncol| > 3*sigma_global) occurring in BD / SS / QQ
    n_ext_all = sum(int(np.sum(np.abs(np.concatenate(buckets[mk]["noncol"])) > 3.0 * sig_n)) for mk in ["QQ", "BD", "SS"])
    out["extreme_3sig_noncol_location_share"] = {
        mk: float(np.sum(np.abs(np.concatenate(buckets[mk]["noncol"])) > 3.0 * sig_n) / max(n_ext_all, 1))
        for mk in ["QQ", "BD", "SS"]
    }
    return out


def main():
    results = {}

    # 1. PSP E1 (tau = 60s, dt = 3s)
    b_e1 = {mk: {"tot": [], "res": [], "noncol": []} for mk in ["QQ", "BD", "SS", "ALL"]}
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        df = load_psp_spc_day(d, dt_sec=3)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub[cols].notna().all(axis=1).mean()) < 0.75: continue
            sub = sub.interpolate(limit=4).dropna(subset=cols)
            if len(sub) < 0.75 * len(df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]) or len(sub) < 300: continue
            B = sub[["BR", "BT", "BN"]].values
            V = sub[["VR", "VT", "VN"]].values
            Vsc = sub[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = sub["n"].values
            B_bg = np.median(B, axis=0)
            B_bg /= np.linalg.norm(B_bg) + 1e-12
            z = 0.5 * (1.0 - np.clip((B @ B_bg) / (np.linalg.norm(B, axis=1) + 1e-12), -1, 1))
            res = compute_let_arrays(B, V, n, np.mean(V - Vsc, axis=0), z, 3, 60)
            for mk, m in [("QQ", res["QQ"]), ("BD", res["BD"]), ("SS", res["SS"]), ("ALL", res["vlp"])]:
                if np.any(m):
                    for k in ["tot", "res", "noncol"]:
                        b_e1[mk][k].append(res[k][m])
    results["PSP_E1_tau60s"] = summarize_let(b_e1)

    # 2. Solar Orbiter (tau = 240s, dt = 4s) + sin(theta_vB) cutoff sensitivity (0.05, 0.25, 0.50)
    solo_sin_cutoffs = [0.05, 0.25, 0.50]
    b_so_by_cut = {c: {mk: {"tot": [], "res": [], "noncol": []} for mk in ["QQ", "BD", "SS", "ALL"]} for c in solo_sin_cutoffs}
    for d in ["20220227", "20220228", "20220301", "20220302", "20220303", "20220304",
              "20220323", "20220324", "20220325", "20220326", "20220327", "20220328", "20220329"]:
        df = load_solo_day(d, dt_sec=4)
        if df is None: continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub_raw = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub_raw[cols].notna().all(axis=1).mean()) < 0.75: continue
            sub = sub_raw.interpolate(limit=4).dropna(subset=cols)
            if len(sub) < 0.75 * len(sub_raw) or len(sub) < 300: continue
            B = sub[["BR", "BT", "BN"]].values
            V = sub[["VR", "VT", "VN"]].values
            Vsc = sub[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = sub["n"].values
            B_bg = np.median(B, axis=0)
            B_bg /= np.linalg.norm(B_bg) + 1e-12
            z = 0.5 * (1.0 - np.clip((B @ B_bg) / (np.linalg.norm(B, axis=1) + 1e-12), -1, 1))
            for sc_cut in solo_sin_cutoffs:
                res = compute_let_arrays(B, V, n, np.mean(V - Vsc, axis=0), z, 4, 240, sin_th_min=sc_cut)
                for mk, m in [("QQ", res["QQ"]), ("BD", res["BD"]), ("SS", res["SS"]), ("ALL", res["vlp"])]:
                    if np.any(m):
                        for k in ["tot", "res", "noncol"]:
                            b_so_by_cut[sc_cut][mk][k].append(res[k][m])
    results["SOLO_2022_tau240s"] = summarize_let(b_so_by_cut[0.05])
    results["SOLO_2022_tau240s_sin_th_sensitivity"] = {
        f"sin_gt_{c:.2f}": {
            mk: dict(
                n_samples=s[mk]["n_samples"],
                LET_noncol_mean=s[mk]["LET_noncol"]["mean"],
                LET_noncol_abs_mean=s[mk]["LET_noncol"]["abs_mean"],
                LET_tot_mean=s[mk]["LET_tot"]["mean"],
            )
            for mk in ["QQ", "BD", "SS", "ALL"]
        }
        for c in solo_sin_cutoffs
        for s in [summarize_let(b_so_by_cut[c])]
    }

    # 3. Wind 1 au (tau = 600s, dt = 10s, exact 61 qualified intervals)
    df_w = pd.read_csv(os.path.join(OUT_DIR, "wind_intervals_summary.csv"))
    b_wi = {mk: {"tot": [], "res": [], "noncol": []} for mk in ["QQ", "BD", "SS", "ALL"]}
    cache = {}
    for _, row in df_w.iterrows():
        d_str = str(int(row["date"]))
        h0 = int(row["h0"])
        if d_str not in cache:
            cache[d_str] = load_wind_day(d_str, dt_sec=10)
        dfd = cache[d_str]
        t0 = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0) & (dfd.index < t0 + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=True)
        if meta is None: continue
        d = meta["df"]
        B = d[["Bx", "By", "Bz"]].values
        V = d[["Vx", "Vy", "Vz"]].values
        n = d["n"].values
        res = compute_let_arrays(B, V, n, np.mean(V, axis=0), meta["z_arr"], 10, 600)
        for mk, m in [("QQ", res["QQ"]), ("BD", res["BD"]), ("SS", res["SS"]), ("ALL", res["vlp"])]:
            if np.any(m):
                for k in ["tot", "res", "noncol"]:
                    b_wi[mk][k].append(res[k][m])
    results["WIND_1au_tau600s"] = summarize_let(b_wi)

    with open(os.path.join(OUT_DIR, "let_results.json"), "w") as f:
        json.dump(results, f, indent=2)

    for tag, d in results.items():
        if "extreme_3sig_noncol_location_share" not in d:
            print(f"\n=== {tag} ===")
            print(json.dumps(d, indent=2))
            continue
        print(f"\n=== LET Intermittency Profile: {tag} ===")
        print("  Extreme (>3sig) noncollinear LET share:", {k: round(v*100, 1) for k, v in d["extreme_3sig_noncol_location_share"].items()})
        for mk in ["QQ", "BD", "SS", "ALL"]:
            v = d[mk]
            print(f"  {mk:3s} (f={v['frac_samples']:.3f}, N={v['n_samples']:7d}): "
                  f"LET_tot mean={v['LET_tot']['mean']:+9.0f} |LET|={v['LET_tot']['abs_mean']:8.0f} kurt={v['LET_tot']['kurtosis']:6.1f} | "
                  f"LET_noncol mean={v['LET_noncol']['mean']:+9.0f} |LET|={v['LET_noncol']['abs_mean']:8.0f} >3sig={v['LET_noncol']['frac_gt_3sig_global']*100:4.1f}%")


if __name__ == "__main__":
    main()
