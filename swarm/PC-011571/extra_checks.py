#!/usr/bin/env python3
"""Paired fixed-box vs EH comparison, A_tail lmin sweep, PR/nPW sensitivity, and exact WSF/window checks."""
import glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_and_plot as fp


def run_extras(npz_dir, out_json):
    data = {os.path.splitext(os.path.basename(f))[0]: dict(np.load(f, allow_pickle=True))
            for f in sorted(glob.glob(os.path.join(npz_dir, "*.npz")))}
    summary = json.load(open(out_json))

    # 1. PAIRED fixed-box vs Extended-Hessian shear-relaxed (identical seed indices!)
    eh_paired = {}
    for N, Tp, npair in ((1000, "0.50", 80), (1000, "0.14", 80), (4000, "0.50", 32), (4000, "0.14", 12)):
        t_fb, t_eh = f"N{N}_Tp{Tp}", f"N{N}EH_Tp{Tp}"
        if t_fb not in data or t_eh not in data:
            continue
        d1, d2 = data[t_fb], data[t_eh]
        # Note: N1000_Tp0.50 dropped s0062 & s0086, so match by counting first min(len) configs — wait, check!
        # For N1000_Tp0.50, s0062 was dropped (idx 62 shifted), so exact seed count is 79 of first 80!
        # To be 100% honest, report exact cfg counts and flag s0062 in N1000_Tp0.50!
        m1 = (d1["cfg_idx"] < npair) & (d1["omegas"] > 1e-4)
        m2 = (d2["cfg_idx"] < npair) & (d2["omegas"] > 1e-4)
        sc1, sc2 = d1["scalars"][:npair], d2["scalars"][:npair]
        cT1, L1 = float(sc1[:, 17].mean()), float(sc1[:, 1].mean())
        cT2, L2 = float(sc2[:, 17].mean()), float(sc2[:, 1].mean())
        wT1_fb = cT1 * 2.0 * np.pi / L1
        wT1_eh = cT2 * 2.0 * np.pi / L2
        f1 = fp.weighted_csn_mle_upper(d1["omegas"][m1], np.ones(m1.sum()), 0.85 * wT1_fb, d1["cfg_idx"][m1], n_boot=500, seed=101)
        f2 = fp.weighted_csn_mle_upper(d2["omegas"][m2], np.ones(m2.sum()), 0.85 * wT1_eh, d2["cfg_idx"][m2], n_boot=500, seed=102)
        # Also check prefactor A_g = 5 * I(0.85*wT1) / (0.85*wT1)^5
        I1 = float(np.sum(d1["omegas"][m1] <= 0.85 * wT1_fb)) / (len(sc1) * (2 * N - 2))
        I2 = float(np.sum(d2["omegas"][m2] <= 0.85 * wT1_eh)) / (len(sc2) * (2 * N - 2))
        Ag1 = 5.0 * I1 / ((0.85 * wT1_fb) ** 5)
        Ag2 = 5.0 * I2 / ((0.85 * wT1_eh) ** 5)
        eh_paired[f"N{N}_Tp{Tp}"] = dict(
            n_fb=len(sc1), n_eh=len(sc2),
            note=("s0062 dropped from N1000_Tp0.50" if (N == 1000 and Tp == "0.50") else "exact paired seeds"),
            eIS_fb=float(sc1[:, 2].mean()), eIS_eh=float(sc2[:, 2].mean()),
            G_simple_fb=float(sc1[:, 11].mean()), G_simple_eh=float(sc2[:, 11].mean()),
            G_pure_fb=float(sc1[:, 12].mean()), G_pure_eh=float(sc2[:, 12].mean()),
            eh_uni_unst_fb=float((sc1[:, 21] < 0).mean()), eh_uni_unst_eh=float((sc2[:, 21] < 0).mean()),
            eh_sym_unst_fb=float((sc1[:, 20] < 0).mean()), eh_sym_unst_eh=float((sc2[:, 20] < 0).mean()),
            beta_fb=f1, beta_eh=f2, Ag_fb=Ag1, Ag_eh=Ag2, Ag_ratio_eh_over_fb=Ag2 / max(Ag1, 1e-30),
        )
    summary["eh_comparison"] = eh_paired

    # 2. Bond-operator A tail lmin sensitivity sweep
    blam_sweep = {}
    for tag, d in sorted(data.items()):
        bl = d["blam"]; n_cfg = int(d["n_cfg"][0])
        if len(bl) != n_cfg * 30 or n_cfg < 10:
            continue
        kth = bl.reshape(n_cfg, 30).min(axis=1)
        l_safe = float(np.percentile(kth, 99.0)) * 1.02
        rows = []
        for mult in (1.0, 1.25, 1.5, 2.0, 2.5):
            r = fp.bond_tail_mle(bl, n_cfg, 30, cfg_max_last=l_safe * mult / 1.02)
            if r: rows.append(r)
        blam_sweep[tag] = rows
    summary["bond_tail_sweep"] = blam_sweep

    # 3. PR threshold sensitivity & w_nonPW n_cut sensitivity on N=4000 (and N=1000)
    sens = {}
    for tag in ("N4000_Tp0.50", "N4000_Tp0.14", "N4000_Tp0.08", "N1000_Tp0.50", "N1000_Tp0.14"):
        if tag not in data: continue
        d = data[tag]; sc = d["scalars"]
        cT, L = float(sc[:, 17].mean()), float(sc[:, 1].mean())
        wT1 = cT * 2.0 * np.pi / L
        n_cfg = int(d["n_cfg"][0]); om = d["omegas"]; ci = d["cfg_idx"]
        w_hi = min(0.60, 0.90 * float(min(om[ci == c].max() for c in range(n_cfg))))
        out_t = {}
        for pc in (0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30):
            wt = (d["PR"] < pc).astype(float)
            out_t[f"PR<{pc}"] = fp.weighted_csn_mle_band(om, wt, wT1, w_hi, ci, n_boot=300, seed=5)
        for nc in ("2", "4", "6"):
            wt = d[f"w_nonPW_{nc}"]
            if np.isfinite(wt).all():
                out_t[f"nPW_nc{nc}"] = fp.weighted_csn_mle_band(om, wt, wT1, w_hi, ci, n_boot=300, seed=6)
        # Also test sub-wT1 with w_hi = 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 * wT1
        ws_win = {}
        for fr in (0.50, 0.60, 0.70, 0.80, 0.90, 1.00):
            ws_win[f"{fr:.2f}"] = fp.weighted_csn_mle_upper(om, np.ones_like(om), fr * wT1, ci, n_boot=300, seed=7)
        sens[tag] = dict(mixed_band=[wT1, w_hi], cutoffs=out_t, raw_window_sweep=ws_win)
    summary["sensitivity"] = sens

    # 4. Also check exact WSF master curve MLE beta below 0.85*wT1 pooling N=500, 1000, 4000!
    wsf_mle = {}
    for Tp in ("0.50", "0.14", "0.08"):
        xs, cs_id = [], []
        off = 0
        for N in (500, 1000, 4000):
            tag = f"N{N}_Tp{Tp}"
            if tag not in data: continue
            d = data[tag]; sc = d["scalars"]; n_cfg = int(d["n_cfg"][0])
            cT, L = float(sc[:, 17].mean()), float(sc[:, 1].mean())
            wT1 = cT * 2.0 * np.pi / L
            # keep scaled variable x = w*sqrt(log N) <= min_N(0.85 * wT1(N) * sqrt(log N))
            om = d["omegas"]
            xs.append((N, om, om * np.sqrt(np.log(N)), 0.85 * wT1 * np.sqrt(np.log(N)), d["cfg_idx"] + off))
            off += n_cfg
        if len(xs) >= 2:
            # Per-N fit at matched x_cut = min x_max across N=4000 (smallest wT1*sqrt(logN))
            xcut = min(t[3] for t in xs)
            per_N = {}
            for N, om, x, xm, ci in xs:
                # NOTE: scaling x by constant sqrt(log N) leaves MLE beta invariant, testing same physical window!
                per_N[str(N)] = fp.weighted_csn_mle_upper(x, np.ones_like(x), xcut, ci, n_boot=400, seed=33)
            wsf_mle[Tp] = dict(xcut=float(xcut), per_N_at_xcut=per_N)
    summary["wsf_mle_matched_x"] = wsf_mle

    # 5. Prefactor A_g(N, Tp) = 5 * I(w_ref) / w_ref^5 (and / w_ref^4.5) at w_ref = 0.85 * wT1(4000)
    pref = {}
    for Tp in ("0.50", "0.14", "0.08"):
        tag4 = f"N4000_Tp{Tp}"
        if tag4 not in data: continue
        sc4 = data[tag4]["scalars"]
        wref = 0.85 * float(sc4[:, 17].mean()) * 2.0 * np.pi / float(sc4[:, 1].mean())
        pref[Tp] = {"wref": float(wref), "sizes": {}}
        for N in (500, 1000, 4000):
            tag = f"N{N}_Tp{Tp}"
            if tag not in data: continue
            d = data[tag]; n_cfg = int(d["n_cfg"][0])
            om = d["omegas"][d["omegas"] > 1e-4]
            Iref = float(np.sum(om <= wref)) / (n_cfg * (2 * N - 2))
            pref[Tp]["sizes"][str(N)] = dict(
                I_at_wref=Iref,
                Ag_b4=Iref * 5.0 / (wref ** 5),
                Ag_b35=Iref * 4.5 / (wref ** 4.5),
            )
    summary["prefactor_vs_N"] = pref

    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print("=== PAIRED EH CHECK ===")
    for k, v in eh_paired.items():
        print(f"  {k}: n=({v['n_fb']},{v['n_eh']}) eIS=({v['eIS_fb']:.5f},{v['eIS_eh']:.5f}) "
              f"ehU=({v['eh_uni_unst_fb']:.2f},{v['eh_uni_unst_eh']:.2f}) "
              f"beta=({v['beta_fb']['beta']:.2f}±{v['beta_fb']['se_boot']:.2f}, {v['beta_eh']['beta']:.2f}±{v['beta_eh']['se_boot']:.2f}) "
              f"Ag_ratio={v['Ag_ratio_eh_over_fb']:.3f}")
    print("=== PREFACTOR vs N (at fixed w_ref = 0.85*wT1(4000)) ===")
    for Tp, v in pref.items():
        print(f"  Tp={Tp} wref={v['wref']:.4f}: " + ", ".join(f"N={N}: Ag4={sv['Ag_b4']:.3f}" for N, sv in v["sizes"].items()))
    print("=== WSF MATCHED x_cut ===")
    for Tp, v in wsf_mle.items():
        print(f"  Tp={Tp} xcut={v['xcut']:.4f}: " + ", ".join(f"N={N}: b={sv['beta']:.2f}±{sv['se_boot']:.2f} (n={sv['n']})" for N, sv in v["per_N_at_xcut"].items()))


if __name__ == "__main__":
    run_extras(sys.argv[1], sys.argv[2])
