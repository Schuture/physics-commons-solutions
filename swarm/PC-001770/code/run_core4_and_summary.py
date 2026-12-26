"""Non-collinear 4D core target (edt_mean, edt_q90, log_b0, log_b1) SBI verification.

Directly tests joint 4D NLL (free of the 0.0008 near-singular eigenvalue created by
collinear q75/q90/q95 targets in 8D), marginal CRPS, TARP calibration, log10 FoM,
and paired bootstrap significance of joint NLL and MSE improvements across all
4 observing regimes, plus phase-randomized surrogates and OOD B1/B2.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from sbi_pipeline import paired_bootstrap_delta
from targets_topology import TARGET_NAMES
from train_sbi_clean import (
    CACHE_FALLBACK,
    CACHE_PRIMARY,
    FEATURE_SETS,
    compact,
    concat_features,
    fit_residual_mdn_ensemble,
    load_pack,
    oof_ridge_compress,
    resolve_cache_dir,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
CORE_IDX = [0, 4, 6, 7]  # edt_mean, edt_q90, log_b0, log_b1
CORE_NAMES = [TARGET_NAMES[i] for i in CORE_IDX]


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
    y_sd = np.maximum(Y_te.std(axis=0), 1e-8)

    fnames = ["PS1D", "PS2D", "PS2Dz", "MF", "Betti", "EDTproxy", "BandWST", "PS1D+MF", "PS2D+MF", "PS1D+MNG", "PS2D+MNG"]
    regimes = ["none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"]

    res_all: Dict[str, Dict[str, dict]] = {}
    paired_all: Dict[str, dict] = {}
    print(f"=== 4D non-collinear core targets: {CORE_NAMES} ===", flush=True)

    for reg in regimes:
        print(f"\n--- {reg} ---", flush=True)
        res_all[reg] = {}
        nll_map, sq_map = {}, {}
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

            Z_oof, Z_eval, y_sc = oof_ridge_compress(X_tr, Y_tr, X_ev, n_splits=5, seed=42)
            mr = fit_residual_mdn_ensemble(
                Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc,
                {k: (Z_eval[k], ev_Y[k]) for k in ev_Y},
                n_ens=5, hidden=40, n_comp=4, dropout=0.20,
                weight_decay=5e-3, lr=5e-3, batch_size=128, max_epochs=130, patience=16, seed0=100,
            )
            tm = mr["raw"]["test"]
            tc = mr["tcal"]["test"]
            nll_map[fn] = tm["per_sample_nll"]
            sq_map[fn] = np.mean(((tm["pred_mean"] - Y_te) / y_sd) ** 2, axis=1)
            res_all[reg][fn] = {
                "n_feat_in": int(X_tr.shape[1]),
                "val_temp": mr["val_temp"],
                "test_raw": compact(tm),
                "test_tcal": compact(tc),
                "extra": {ek: compact(mr["raw"][ek]) for ek in ev_Y if ek != "test"},
            }
            print(
                f"  {fn:10s}: nRMSE={tm['mean_nrmse']:.3f} R2={tm['mean_r2']:.3f} "
                f"NLL={tm['nll_phys']:5.2f} (tc={tc['nll_phys']:5.2f}) nCRPS={tm['mean_ncrps']:.3f} "
                f"FoM={tm['fom_log10']:5.2f} TARP_C={tm['tarp_c']:.3f}",
                flush=True,
            )

        paired_all[reg] = {
            "PS1D+MF_vs_PS2D_dNLL": paired_bootstrap_delta(nll_map["PS1D+MF"], nll_map["PS2D"]),
            "PS1D+MF_vs_PS2Dz_dNLL": paired_bootstrap_delta(nll_map["PS1D+MF"], nll_map["PS2Dz"]),
            "PS2D+MF_vs_PS2D_dNLL": paired_bootstrap_delta(nll_map["PS2D+MF"], nll_map["PS2D"]),
            "PS2D+MNG_vs_PS2D_dNLL": paired_bootstrap_delta(nll_map["PS2D+MNG"], nll_map["PS2D"]),
            "PS1D+MF_vs_PS2D_dnMSE": paired_bootstrap_delta(sq_map["PS1D+MF"], sq_map["PS2D"]),
            "PS2D+MNG_vs_PS2D_dnMSE": paired_bootstrap_delta(sq_map["PS2D+MNG"], sq_map["PS2D"]),
        }

    # Trained-on-surrogate check on 4D core targets (moderate_1000h)
    sur4 = {}
    for fn in ("PS1D", "PS2D", "MF", "PS1D+MF", "PS2D+MNG"):
        ks = FEATURE_SETS[fn]
        X_tr = concat_features(p_tr["surrogates"]["moderate_1000h"], ks)
        X_ev = {
            "val": concat_features(p_va["surrogates"]["moderate_1000h"], ks),
            "test": concat_features(p_te["surrogates"]["moderate_1000h"], ks),
        }
        Z_oof, Z_eval, y_sc = oof_ridge_compress(X_tr, Y_tr, X_ev, n_splits=5, seed=42)
        mr = fit_residual_mdn_ensemble(Z_oof, Y_tr, Z_eval["val"], Y_va, y_sc, {"test": (Z_eval["test"], Y_te)}, n_ens=5, hidden=40, n_comp=4, seed0=300)
        tm = mr["raw"]["test"]
        sur4[fn] = compact(tm)
        print(f"  SUR4 {fn:10s}: nRMSE={tm['mean_nrmse']:.3f} NLL={tm['nll_phys']:5.2f} nCRPS={tm['mean_ncrps']:.3f} TARP_C={tm['tarp_c']:.3f}", flush=True)

    # Residual covariance min-eigenvalue diagnostic explaining 8D vs 4D NLL
    out = {
        "core_names": CORE_NAMES,
        "core_indices": CORE_IDX,
        "runtime_sec": round(time.time() - t0, 2),
        "results_by_regime": res_all,
        "paired_bootstrap": paired_all,
        "surrogate_trained": sur4,
    }
    (DATA_DIR / "sbi_core4.json").write_text(json.dumps(out, indent=2))
    print(f"=== DONE core4 in {time.time()-t0:.1f}s -> {DATA_DIR / 'sbi_core4.json'} ===", flush=True)


if __name__ == "__main__":
    main()
