#!/usr/bin/env python3
"""Replay the detector variations and extract the ancillary benchmark rows.

The CP-channel records in extra_ceilings.json and the last two Poisson
tests in final_checks.json are archived numerical inputs. This script
extracts the entries used in §§1.5 and 2.3. The SHiP variation table uses
a separate mixing from the sensitivity variations in osc_fisher_mle.main.
"""

import json

import numpy as np
from scipy.integrate import quad
import osc_fisher_mle as osc
from window_reach import DATA, CFG


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def cp_peaks():
    extra = read("extra_ceilings")
    ship = read("revision_checks")["ship_Aab_tau_ceilings"]
    ww = read("hnl_ceilings")["bw_W_decay"]
    for o in ("NH", "IH"):
        for row in ship:
            if row["ord"] == o and row["y_min"] == 1.0 and row["L_min"] == 35.0:
                print("SHiP", o, row["mode"], row["max_SNR"])
        print(
            "FCC-ee",
            o,
            max(x["maxSNR"] for x in extra["fccee_fine_eta"] if x["ord"] == o and x["y"] >= 1.0),
        )
        for collider in ("HL-LHC", "FCC-hh"):
            rows = [
                r
                for r in extra["bw_W_mumu"]
                if r["collider"] == collider and r["ord"] == o and r["y"] >= 1.0
            ]
            m = max(rows, key=lambda r: r["SNR_opt_eps01"])
            e = max(
                r["max_SNR_ee"]
                for r in ww
                if r["collider"] == collider and r["ordering"] == o and r["im_w"] >= 1.0
            )
            print(
                collider,
                o,
                "muons",
                m["SNR_opt_eps01"],
                "electrons",
                e,
                "muons k=1 ideal efficiency",
                m["SNR_k1_eps1"],
            )
        bell = max(
            (r for r in extra["bw_B_belle2"] if r["ord"] == o and r["y"] >= 1.0),
            key=lambda r: r["SNR_opt"],
        )
        print("Belle II", o, bell["M"], bell["U2"], bell["N_inc"], bell["SNR_opt"])


def benchmark():
    v = osc.limiting_cases()
    for key, value in read("osc_fisher_summary")["limits"].items():
        np.testing.assert_allclose(v[key], value, atol=1.0e-14, rtol=1.0e-10)
    scale = 1.0 / (v["beta_gamma"] * osc.HBAR_C_GEV_M)
    decay = lambda L: np.exp(-v["Gamma_ueV"] * 1.0e-15 * scale * L)
    lo, hi = v["L_min_m"], v["L_max_m"]
    norm = quad(decay, lo, hi)[0]
    contrast = quad(decay, lo, hi, weight="cos", wvar=0.01e-9 * scale, epsabs=1.0e-13)[0] / norm
    lnv = (1.0 - contrast) / 2.0
    np.testing.assert_allclose(lnv, v["P_LNV_finite"], atol=1.0e-12, rtol=0)
    print("10 meV weighted numerical integral", lnv)


def variations():
    original = read("supplement_checks")["ship_var_U2_3e8"]
    with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
        ld = f["ship_logdM"]
    settings = [
        ("N_pot", 6.0e20),
        ("N_pot", 2.0e20),
        ("L_min_L_max", (5.0, 55.0)),
        ("sigma_L", 0.01),
        ("sigma_L", 0.50),
        ("sigma_p", 0.005),
        ("sigma_p", 0.05),
        ("D_ship", 0.2),
        ("D_ship", 0.6),
    ]
    for key, value in settings:
        changed = (
            {"L_min": value[0], "L_max": value[1]} if isinstance(value, tuple) else {key: value}
        )
        cr, maj, direct, nev, _ = osc.make_grid_map(
            "SHiP", "IH", 0.50, [1.0], [np.log10(3.0e-8)], ld, dict(CFG, **changed)
        )
        select = (cr <= 0.2) & (maj >= 3) & (direct >= 3)
        gaps = 10.0 ** ld[select[0, 0]]
        (row,) = [r for r in original[key] if r["val"] == str(value)]
        np.testing.assert_allclose([gaps.min(), gaps.max()], row["dM_range_eV"], atol=0)
        np.testing.assert_allclose(
            [nev.item(), cr[select].min()], [row["N_exp"], row["min_CR"]], atol=0
        )
        print("SHiP", key, value, "yield", nev.item(), "edges", gaps.min(), gaps.max())


def archival_mle():
    results = read("osc_fisher_summary")["mle_validation"]
    extra = read("final_checks")
    for k in ("fccee_true_washed_out", "fccee_resolved_finebin"):
        r = extra[k]
        results.append(
            dict(r["mle"], unbinned_CR_over_dM=r["CR_unb"], SNR_vs_Maj=r["SNR_M"], SNR_vs_Dir=None)
        )
    columns = (
        "dM_true_eV",
        "N_exp",
        "sigma_CR_over_dM",
        "unbinned_CR_over_dM",
        "SNR_vs_Maj",
        "SNR_vs_Dir",
        "MLE_MAD_sigma_over_dM",
        "MLE_RMSE_over_dM",
        "catastrophic_alias_frac",
    )
    print(*columns)
    for r in results:
        print(*(r[k] for k in columns))


if __name__ == "__main__":
    cp_peaks()
    benchmark()
    variations()
    archival_mle()
