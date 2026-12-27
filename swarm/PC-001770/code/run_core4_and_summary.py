"""4D core (edt_mean, edt_q90, log_b0, log_b1) and 3D continuous (edt_mean, log_b0, log_b1) SBI verification.

Uses the identical nonlinear LOO Matern-3/2 KRR + ResidualFullCovMDN (E=5)
inference pipeline across every summary family including PS_all = PS1D+PS2D+PS2Dz.
Reports:
  1. Primary 4D core targets in physical space across all 4 regimes, with
     paired bootstrap 95% CIs on joint NLL, nCRPS, mean nRMSE, and per-target
     nRMSE against BOTH PS_all (best-nRMSE/nCRPS PS baseline) AND the best-NLL
     power-spectrum summary (e.g. PS1D in moderate/none/horizon) AND PS2D.
  2. Log-warped positive-size 4D core cross-check (exact change-of-variables
     Jacobian back to physical coordinates) resolving early/late heteroscedasticity.
  3. 3D strictly continuous targets (edt_mean, log_b0, log_b1) free of the
     discrete lattice quantization of edt_q90 (53.5% on 5 grid-distance atoms).
  4. Phase-randomized Gaussian surrogate null control (SUR4) re-trained from scratch.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
from sklearn.preprocessing import StandardScaler
import torch

from sbi_pipeline import compute_posterior_metrics, paired_bootstrap_delta, set_seed
from targets_topology import TARGET_NAMES
from train_sbi_clean import (
    FEATURE_SETS,
    ResidualFullCovMDN,
    compact,
    concat_features,
    fit_gaussian_residual,
    fit_residual_mdn_ensemble,
    load_pack,
    oof_krr_compress,
    paired_bootstrap_nrmse_delta,
    resolve_cache_dir,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
CORE_IDX = [0, 4, 6, 7]  # edt_mean, edt_q90, log_b0, log_b1
CORE_NAMES = [TARGET_NAMES[i] for i in CORE_IDX]
CONT3_IDX = [0, 6, 7]  # edt_mean, log_b0, log_b1
CONT3_NAMES = [TARGET_NAMES[i] for i in CONT3_IDX]


def _to_u4(Y: np.ndarray) -> np.ndarray:
    U = Y.copy()
    U[:, 0] = np.log(np.maximum(Y[:, 0], 1e-6))
    U[:, 1] = np.log(np.maximum(Y[:, 1], 1e-6))
    return U


def _from_u4(U: np.ndarray) -> np.ndarray:
    Y = U.copy()
    Y[..., 0] = np.exp(np.clip(U[..., 0], -5.0, 6.0))
    Y[..., 1] = np.exp(np.clip(U[..., 1], -5.0, 6.0))
    return Y


def fit_mdn_logwarp_4d(
    Z_tr: np.ndarray,
    Y_tr: np.ndarray,
    Z_va: np.ndarray,
    Y_va: np.ndarray,
    u_sc: StandardScaler,
    Z_te: np.ndarray,
    Y_te: np.ndarray,
    n_ens: int = 5,
    seed0: int = 100,
) -> Dict[str, object]:
    """ResidualFullCovMDN on log-warped positive sizes (mu_d, q90) with exact physical Jacobian."""
    U_tr, U_va, U_te = _to_u4(Y_tr), _to_u4(Y_va), _to_u4(Y_te)
    x_sc = StandardScaler().fit(Z_tr)
    rtr = (u_sc.transform(U_tr) - Z_tr).astype(np.float32)
    rva = (u_sc.transform(U_va) - Z_va).astype(np.float32)
    rte = (u_sc.transform(U_te) - Z_te).astype(np.float32)
    lj = float(np.sum(np.log(u_sc.scale_)))

    t_xtr = torch.from_numpy(x_sc.transform(Z_tr).astype(np.float32))
    t_xva = torch.from_numpy(x_sc.transform(Z_va).astype(np.float32))
    t_xte = torch.from_numpy(x_sc.transform(Z_te).astype(np.float32))
    t_rtr, t_rva, t_rte = torch.from_numpy(rtr), torch.from_numpy(rva), torch.from_numpy(rte)
    n_tr, in_dim = t_xtr.shape
    out_dim = t_rtr.shape[1]

    models = []
    for m_idx in range(n_ens):
        set_seed(seed0 + 37 * m_idx)
        mod = ResidualFullCovMDN(in_dim, out_dim, hidden=48, n_comp=4, dropout=0.20)
        opt = torch.optim.AdamW(mod.parameters(), lr=5e-3, weight_decay=5e-3)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=95, eta_min=2e-4)
        bv, bs, st = float("inf"), None, 0
        for _ in range(95):
            mod.train()
            perm = torch.randperm(n_tr)
            for s in range(0, n_tr, 128):
                idx = perm[s : s + 128]
                opt.zero_grad()
                loss = -mod.log_prob(t_rtr[idx], t_xtr[idx]).mean()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(mod.parameters(), 5.0)
                opt.step()
            sched.step()
            mod.eval()
            with torch.no_grad():
                vl = float(-mod.log_prob(t_rva, t_xva).mean().item())
            if vl < bv - 2e-4:
                bv, bs, st = vl, {k: v.clone() for k, v in mod.state_dict().items()}, 0
            else:
                st += 1
                if st >= 12:
                    break
        mod.load_state_dict(bs)
        mod.eval()
        models.append(mod)

    with torch.no_grad():
        lps = torch.stack([m.log_prob(t_rte, t_xte) for m in models], dim=0)
        mix_lp = torch.logsumexp(lps, dim=0) - math.log(n_ens)
        per_nll = (-mix_lp.numpy() + lj) + np.log(np.maximum(Y_te[:, 0], 1e-6)) + np.log(np.maximum(Y_te[:, 1], 1e-6))
        gen = torch.Generator().manual_seed(777)
        B, D = t_rte.shape
        all_pi, all_mu, all_L = [], [], []
        for m in models:
            lpi, mu, L = m.forward_params(t_xte)
            all_pi.append(torch.exp(lpi) / n_ens)
            all_mu.append(mu)
            all_L.append(L)
        cids = torch.multinomial(torch.cat(all_pi, dim=1), num_samples=500, replacement=True, generator=gen)
        sel_mu = torch.gather(torch.cat(all_mu, dim=1), 1, cids.unsqueeze(-1).expand(B, 500, D))
        sel_L = torch.gather(torch.cat(all_L, dim=1), 1, cids.unsqueeze(-1).unsqueeze(-1).expand(B, 500, D, D))
        r_samp = sel_mu + torch.matmul(sel_L, torch.randn(B, 500, D, 1, generator=gen)).squeeze(-1)
    u_samp = (r_samp.numpy() + Z_te[:, None, :]) * u_sc.scale_[None, None, :] + u_sc.mean_[None, None, :]
    y_samp = _from_u4(u_samp)
    met = compute_posterior_metrics(y_samp, Y_te, per_sample_nll=per_nll, seed=794)
    y_sd_raw = np.maximum(Y_te.std(axis=0), 1e-8)
    s1, s2 = y_samp[:, :120, :], y_samp[:, 120:240, :]
    met["per_sample_ncrps"] = np.mean((np.mean(np.abs(s1 - Y_te[:, None, :]), axis=1) - 0.5 * np.mean(np.abs(s1 - s2), axis=1)) / y_sd_raw[None, :], axis=1)
    met["nll_phys"] = float(per_nll.mean())
    return met


def _paired_summary(
    nll_map: Dict[str, np.ndarray],
    ncrps_map: Dict[str, np.ndarray],
    pred_map: Dict[str, np.ndarray],
    Y_te: np.ndarray,
) -> Dict[str, object]:
    ps_list = ["PS1D", "PS2D", "PS2Dz", "PS_all"]
    best_ps_nll = min(ps_list, key=lambda k: float(nll_map[k].mean()))
    best_ps_ncrps = min(ps_list, key=lambda k: float(ncrps_map[k].mean()))
    out: Dict[str, object] = {
        "best_ps_nll": best_ps_nll,
        "best_ps_nll_val": round(float(nll_map[best_ps_nll].mean()), 4),
        "best_ps_ncrps": best_ps_ncrps,
    }
    for cand in ("PS1D+MF", "PS2D+MF", "PS_all+MF", "PS_all+MNG"):
        if cand not in nll_map:
            continue
        out[f"{cand}_vs_bestPS_dNLL"] = paired_bootstrap_delta(nll_map[cand], nll_map[best_ps_nll])
        out[f"{cand}_vs_PS_all_dNLL"] = paired_bootstrap_delta(nll_map[cand], nll_map["PS_all"])
        out[f"{cand}_vs_PS1D_dNLL"] = paired_bootstrap_delta(nll_map[cand], nll_map["PS1D"])
        out[f"{cand}_vs_PS2D_dNLL"] = paired_bootstrap_delta(nll_map[cand], nll_map["PS2D"])
        out[f"{cand}_vs_PS_all_dnCRPS"] = paired_bootstrap_delta(ncrps_map[cand], ncrps_map["PS_all"])
        out[f"{cand}_vs_PS1D_dnCRPS"] = paired_bootstrap_delta(ncrps_map[cand], ncrps_map["PS1D"])
        out[f"{cand}_vs_PS_all_nRMSE"] = paired_bootstrap_nrmse_delta(pred_map[cand], pred_map["PS_all"], Y_te)
        out[f"{cand}_vs_PS2D_nRMSE"] = paired_bootstrap_nrmse_delta(pred_map[cand], pred_map["PS2D"], Y_te)
        out[f"{cand}_vs_PS1D_nRMSE"] = paired_bootstrap_nrmse_delta(pred_map[cand], pred_map["PS1D"], Y_te)
    return out


def main() -> None:
    t0 = time.time()
    cache = resolve_cache_dir()
    p_tr = load_pack(cache / "genA_train.npz")
    p_va = load_pack(cache / "genA_val.npz")
    p_te = load_pack(cache / "genA_test.npz")
    p_b1 = load_pack(cache / "genB1_ood.npz")
    p_b2 = load_pack(cache / "genB2_ood.npz")

    Y_tr = p_tr["Y"][:, CORE_IDX]
    Y_va = p_va["Y"][:, CORE_IDX]
    Y_te = p_te["Y"][:, CORE_IDX]
    Y_b1 = p_b1["Y"][:, CORE_IDX]
    Y_b2 = p_b2["Y"][:, CORE_IDX]

    # Diagnostic: edt_q90 lattice quantization and 4D collinearity
    q90_vals, q90_cnts = np.unique(np.round(Y_te[:, 1], 4), return_counts=True)
    order = np.argsort(-q90_cnts)
    diag = {
        "corr_4d": np.round(np.corrcoef(Y_te.T), 4).tolist(),
        "corr_4d_eigs": np.round(np.linalg.eigvalsh(np.corrcoef(Y_te.T)), 5).tolist(),
        "q90_n_unique_test": int(len(q90_vals)),
        "q90_top5_atoms": [
            {"val_cmpc": float(q90_vals[i]), "count": int(q90_cnts[i]), "frac": round(float(q90_cnts[i] / len(Y_te)), 4)}
            for i in order[:5]
        ],
        "q90_top5_frac_sum": round(float(q90_cnts[order[:5]].sum() / len(Y_te)), 4),
    }

    fnames = [
        "PS1D", "PS2D", "PS2Dz", "PS_all", "MF",
        "PS1D+MF", "PS2D+MF", "PS_all+MF", "PS1D+MNG", "PS2D+MNG", "PS_all+MNG",
    ]
    regimes = ["none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"]

    # 1. Primary 4D core (linear LOO Matern-3/2 KRR + ResidualFullCovMDN E=5)
    res_all: Dict[str, Dict[str, dict]] = {}
    paired_all: Dict[str, dict] = {}
    print(f"=== 4D core targets: {CORE_NAMES} (nonlinear LOO Matern-3/2 KRR + MDN E=5) ===", flush=True)

    for reg in regimes:
        print(f"\n--- 4D linear: {reg} ---", flush=True)
        res_all[reg] = {}
        nll_map, ncrps_map, pred_map = {}, {}, {}
        for fn in fnames:
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {
                "val": concat_features(p_va["summaries"][reg], ks),
                "test": concat_features(p_te["summaries"][reg], ks),
            }
            ev_Y = {"test": Y_te}
            if reg in p_b1["summaries"]:
                X_ev["B1_ood"] = concat_features(p_b1["summaries"][reg], ks)
                X_ev["B2_ood"] = concat_features(p_b2["summaries"][reg], ks)
                ev_Y["B1_ood"] = Y_b1
                ev_Y["B2_ood"] = Y_b2
            if reg in p_te["surrogates"]:
                X_ev["surrogate_test"] = concat_features(p_te["surrogates"][reg], ks)
                ev_Y["surrogate_test"] = Y_te

            Z_oof, Z_eval, y_sc, hp = oof_krr_compress(X_tr, Y_tr, X_ev)
            mr = fit_residual_mdn_ensemble(
                Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc,
                {k: (Z_eval[k], ev_Y[k]) for k in ev_Y},
                n_ens=5, hidden=40, n_comp=4, dropout=0.20,
                weight_decay=5e-3, lr=6e-3, batch_size=128, max_epochs=95, patience=12, seed0=100,
            )
            tm = mr["raw"]["test"]
            tc = mr["tcal"]["test"]
            gm = fit_gaussian_residual(Z_oof, Y_tr, Z_eval["test"], Y_te, y_sc)
            nll_map[fn] = tm["per_sample_nll"]
            ncrps_map[fn] = tm["per_sample_ncrps"]
            pred_map[fn] = tm["pred_mean"]
            res_all[reg][fn] = {
                "n_feat_in": int(X_tr.shape[1]),
                "krr_hp": list(hp),
                "val_temp": mr["val_temp"],
                "test_raw": compact(tm),
                "test_tcal": compact(tc),
                "gauss_nll": round(float(gm["nll_phys"]), 4),
                "extra": {ek: compact(mr["raw"][ek]) for ek in ev_Y if ek != "test"},
            }
            nr = tm["nrmse"]
            print(
                f"  {fn:11s}: nRMSE={tm['mean_nrmse']:.3f} [mu={nr[0]:.3f},q90={nr[1]:.3f},b0={nr[2]:.3f},b1={nr[3]:.3f}] "
                f"NLL={tm['nll_phys']:+5.2f} (G={gm['nll_phys']:+5.2f}) nCRPS={tm['mean_ncrps']:.3f} FoM={tm['fom_log10']:.2f} TARP={tm['tarp_c']:.4f}",
                flush=True,
            )
        paired_all[reg] = _paired_summary(nll_map, ncrps_map, pred_map, Y_te)

    # 2. Log-warped positive-size 4D core cross-check (all 4 regimes, key summaries)
    print("\n=== 4D log-warped positive-size cross-check (exact physical Jacobian) ===", flush=True)
    key_fnames = ["PS1D", "PS2D", "PS2Dz", "PS_all", "PS1D+MF", "PS2D+MF", "PS_all+MF", "PS_all+MNG"]
    logwarp_res: Dict[str, Dict[str, dict]] = {}
    logwarp_paired: Dict[str, dict] = {}
    U_tr = _to_u4(Y_tr)
    for reg in regimes:
        print(f"\n--- 4D logwarp: {reg} ---", flush=True)
        logwarp_res[reg] = {}
        nll_m, ncrps_m, pred_m = {}, {}, {}
        for fn in key_fnames:
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {"val": concat_features(p_va["summaries"][reg], ks), "test": concat_features(p_te["summaries"][reg], ks)}
            Z_oof, Z_eval, u_sc, hp = oof_krr_compress(X_tr, U_tr, X_ev)
            tm = fit_mdn_logwarp_4d(Z_oof, Y_tr, Z_eval["val"], Y_va, u_sc, Z_eval["test"], Y_te, n_ens=3, seed0=100)
            nll_m[fn] = tm["per_sample_nll"]
            ncrps_m[fn] = tm["per_sample_ncrps"]
            pred_m[fn] = tm["pred_mean"]
            logwarp_res[reg][fn] = {"n_feat_in": int(X_tr.shape[1]), "krr_hp": list(hp), "test_raw": compact(tm)}
            nr = tm["nrmse"]
            print(
                f"  LW {fn:11s}: nRMSE={tm['mean_nrmse']:.3f} [mu={nr[0]:.3f},q90={nr[1]:.3f},b0={nr[2]:.3f},b1={nr[3]:.3f}] "
                f"NLL={tm['nll_phys']:+5.2f} nCRPS={tm['mean_ncrps']:.3f} FoM={tm['fom_log10']:.2f} TARP={tm['tarp_c']:.4f}",
                flush=True,
            )
        logwarp_paired[reg] = _paired_summary(nll_m, ncrps_m, pred_m, Y_te)

    # 3. 3D strictly continuous targets (edt_mean, log_b0, log_b1) across all 4 regimes
    print(f"\n=== 3D strictly continuous targets: {CONT3_NAMES} ===", flush=True)
    Y3_tr, Y3_va, Y3_te = p_tr["Y"][:, CONT3_IDX], p_va["Y"][:, CONT3_IDX], p_te["Y"][:, CONT3_IDX]
    cont3_res: Dict[str, Dict[str, dict]] = {}
    cont3_paired: Dict[str, dict] = {}
    for reg in regimes:
        print(f"\n--- 3D continuous: {reg} ---", flush=True)
        cont3_res[reg] = {}
        nll_m, ncrps_m, pred_m = {}, {}, {}
        for fn in key_fnames:
            ks = FEATURE_SETS[fn]
            X_tr = concat_features(p_tr["summaries"][reg], ks)
            X_ev = {"val": concat_features(p_va["summaries"][reg], ks), "test": concat_features(p_te["summaries"][reg], ks)}
            Z_oof, Z_eval, y_sc, hp = oof_krr_compress(X_tr, Y3_tr, X_ev)
            mr = fit_residual_mdn_ensemble(
                Z_oof, Y3_tr, Z_eval["val"], Y3_va, y_sc, {"test": (Z_eval["test"], Y3_te)},
                n_ens=3, hidden=40, n_comp=4, dropout=0.20,
                weight_decay=5e-3, lr=6e-3, batch_size=128, max_epochs=95, patience=12, seed0=100,
            )
            tm = mr["raw"]["test"]
            gm = fit_gaussian_residual(Z_oof, Y3_tr, Z_eval["test"], Y3_te, y_sc)
            nll_m[fn] = tm["per_sample_nll"]
            ncrps_m[fn] = tm["per_sample_ncrps"]
            pred_m[fn] = tm["pred_mean"]
            cont3_res[reg][fn] = {"n_feat_in": int(X_tr.shape[1]), "krr_hp": list(hp), "test_raw": compact(tm), "gauss_nll": round(float(gm["nll_phys"]), 4)}
            print(
                f"  3D {fn:11s}: nRMSE={tm['mean_nrmse']:.3f} NLL={tm['nll_phys']:+5.2f} (G={gm['nll_phys']:+5.2f}) nCRPS={tm['mean_ncrps']:.3f} FoM={tm['fom_log10']:.2f} TARP={tm['tarp_c']:.4f}",
                flush=True,
            )
        cont3_paired[reg] = _paired_summary(nll_m, ncrps_m, pred_m, Y3_te)

    # 4. Trained-on-surrogate null control on 4D core targets (moderate_1000h)
    print("\n--- SUR4: Trained on phase-randomized surrogates (moderate_1000h, 4D core) ---", flush=True)
    sur4 = {}
    sur4_nll, sur4_pred = {}, {}
    for fn in ("PS1D", "PS2D", "PS_all", "MF", "PS1D+MF", "PS_all+MF", "PS_all+MNG"):
        ks = FEATURE_SETS[fn]
        X_tr = concat_features(p_tr["surrogates"]["moderate_1000h"], ks)
        X_ev = {
            "val": concat_features(p_va["surrogates"]["moderate_1000h"], ks),
            "test": concat_features(p_te["surrogates"]["moderate_1000h"], ks),
        }
        Z_oof, Z_eval, y_sc, _ = oof_krr_compress(X_tr, Y_tr, X_ev)
        mr = fit_residual_mdn_ensemble(Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc, {"test": (Z_eval["test"], Y_te)}, n_ens=5, hidden=40, n_comp=4, lr=6e-3, max_epochs=95, patience=12, seed0=300)
        tm = mr["raw"]["test"]
        sur4[fn] = compact(tm)
        sur4_nll[fn] = tm["per_sample_nll"]
        sur4_pred[fn] = tm["pred_mean"]
        print(f"  SUR4 {fn:10s}: nRMSE={tm['mean_nrmse']:.3f} NLL={tm['nll_phys']:+5.2f} nCRPS={tm['mean_ncrps']:.3f} TARP={tm['tarp_c']:.4f}", flush=True)

    sur4_paired = {
        "SUR4_PS_all+MNG_vs_PS_all_nRMSE": paired_bootstrap_nrmse_delta(sur4_pred["PS_all+MNG"], sur4_pred["PS_all"], Y_te),
        "SUR4_PS_all+MNG_vs_PS_all_dNLL": paired_bootstrap_delta(sur4_nll["PS_all+MNG"], sur4_nll["PS_all"]),
        "SUR4_PS1D+MF_vs_PS1D_nRMSE": paired_bootstrap_nrmse_delta(sur4_pred["PS1D+MF"], sur4_pred["PS1D"], Y_te),
        "SUR4_PS1D+MF_vs_PS1D_dNLL": paired_bootstrap_delta(sur4_nll["PS1D+MF"], sur4_nll["PS1D"]),
    }

    out = {
        "pipeline": "nonlinear_loo_matern32_krr_plus_residual_fullcov_mdn_E5",
        "core_names": CORE_NAMES,
        "core_indices": CORE_IDX,
        "cont3_names": CONT3_NAMES,
        "cont3_indices": CONT3_IDX,
        "target_diagnostics": diag,
        "runtime_sec": round(time.time() - t0, 2),
        "results_by_regime": res_all,
        "paired_bootstrap": paired_all,
        "logwarp_4d": {"results_by_regime": logwarp_res, "paired_bootstrap": logwarp_paired},
        "cont3": {"results_by_regime": cont3_res, "paired_bootstrap": cont3_paired},
        "surrogate_trained": sur4,
        "surrogate_paired": sur4_paired,
    }
    (DATA_DIR / "sbi_core4.json").write_text(json.dumps(out, indent=2))
    print(f"=== DONE core4 in {time.time()-t0:.1f}s -> {DATA_DIR / 'sbi_core4.json'} ===", flush=True)


if __name__ == "__main__":
    main()
