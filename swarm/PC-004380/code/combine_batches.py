"""Combine 8 independent MC batches from qed_mc main_batches mode into:
  1. mc_main.json (exact same schema as single-run main mode, combined over all 8 batches)
  2. paired_diff_stats.json (paired-difference means and estimated batch SEs across all 8 independent
     batches for key scheme differences, separating correlated modeling deltas from MC stat noise!).
"""
import json
import math
import os
import sys
import numpy as np

QUARKS = ("u", "d", "s", "c", "b")
FLAVORS = ("u", "d", "s", "c", "b", "mu", "tau")


def combine_obs_from_rows(rows_by_f: dict, scheme: str, sel: str):
    sig = {f: rows_by_f[f]["results"][scheme][sel][0] for f in FLAVORS}
    afb = {f: rows_by_f[f]["results"][scheme][sel][2] for f in FLAVORS}
    ptau = rows_by_f["tau"]["results"][scheme][sel][4]
    pfb_tau = rows_by_f["tau"]["results"][scheme][sel][6]
    sh = sum(sig[q] for q in QUARKS)
    return {
        "sigma_had_nb": sh,
        "sigma_mu_nb": sig["mu"],
        "R_b": sig["b"] / sh if sh > 0 else 0.0,
        "R_c": sig["c"] / sh if sh > 0 else 0.0,
        "R_mu": sh / sig["mu"] if sig["mu"] > 0 else 0.0,
        "AFB_b": afb["b"],
        "AFB_c": afb["c"],
        "AFB_mu": afb["mu"],
        "P_tau": ptau,
        "AFB_pol_tau": pfb_tau,
    }


def main():
    in_path = sys.argv[1]
    out_main = sys.argv[2]
    out_diff = sys.argv[3]
    rows = json.load(open(in_path))
    by_f = {}
    for r in rows:
        by_f.setdefault(r["flavor"], []).append(r)

    n_b = len(by_f["mu"])
    assert all(len(by_f[f]) == n_b for f in FLAVORS), "Unequal batch counts across flavors"
    schemes = list(by_f["mu"][0]["results"].keys())
    sels = list(by_f["mu"][0]["results"][schemes[0]].keys())

    # Combine batches into exact inverse-equal-weight average (same N per batch!)
    combined = []
    for f in FLAVORS:
        bs = by_f[f]
        res_comb = {}
        for sc in schemes:
            res_comb[sc] = {}
            for sl in sels:
                # For sigma: mean over batches; dsig = sqrt(sum dsig_b^2)/B (matches exact N_tot = B*N_b!)
                # The legacy columns are single-curve proxies. See central_batch_se below.
                sigs = np.array([b["results"][sc][sl][0] for b in bs])
                dsigs = np.array([b["results"][sc][sl][1] for b in bs])
                afbs = np.array([b["results"][sc][sl][2] for b in bs])
                dafbs = np.array([b["results"][sc][sl][3] for b in bs])
                ps = np.array([b["results"][sc][sl][4] for b in bs])
                dps = np.array([b["results"][sc][sl][5] for b in bs])
                pfbs = np.array([b["results"][sc][sl][6] for b in bs])

                sig_m = float(sigs.mean())
                dsig_an = float(np.sqrt(np.sum(dsigs**2)) / n_b)
                # Exact weighted ratio combination: sum(sig_b * afb_b) / sum(sig_b)
                wsum = float(np.sum(sigs))
                if wsum != 0.0:
                    afb_m = float(np.sum(sigs * afbs) / wsum)
                    p_m = float(np.sum(sigs * ps) / wsum)
                    pfb_m = float(np.sum(sigs * pfbs) / wsum)
                else:
                    afb_m = p_m = pfb_m = 0.0
                dafb_an = float(np.sqrt(np.sum((sigs * dafbs)**2)) / max(1e-30, abs(wsum)))
                dp_an = float(np.sqrt(np.sum((sigs * dps)**2)) / max(1e-30, abs(wsum)))
                res_comb[sc][sl] = [sig_m, dsig_an, afb_m, dafb_an, p_m, dp_an, pfb_m]

        entry = {
            "flavor": f,
            "rts": bs[0]["rts"],
            "eps": bs[0]["eps"],
            "n_events": int(sum(b["n_events"] for b in bs)),
            "n_batches": n_b,
            "m_b": bs[0]["m_b"],
            "m_c": bs[0]["m_c"],
            "m_q": bs[0]["m_q"],
            "mean_nI_ge2": float(np.mean([b["mean_nI_ge2"] for b in bs])),
            "mean_nF_ge2": float(np.mean([b["mean_nF_ge2"] for b in bs])),
            "results": res_comb,
        }
        if f == "tau" and "tau_hists" in bs[0]:
            th_comb = {}
            for sc in schemes:
                arr = np.mean([np.array(b["tau_hists"][sc], dtype=float) for b in bs], axis=0)
                th_comb[sc] = arr.tolist()
            entry["tau_hists"] = th_comb
        combined.append(entry)

    with open(out_main, "w") as fp:
        json.dump(combined, fp, indent=2)

    # Paired-difference statistics across the n_b independent batches!
    pairs = [
        ("CEEX2_minus_CEEX1", "CEEX2", "CEEX1"),
        ("CEEX2_minus_noIFI", "CEEX2", "CEEX2_noIFI"),
        ("CEEX2_minus_EEX3", "CEEX2", "EEX3"),
        ("EEX3_minus_EEX2", "EEX3", "EEX2"),
        ("EEX2_minus_EEX1", "EEX2", "EEX1"),
        ("CEEX2_minus_noFSR", "CEEX2", "CEEX2_noFSR"),
        ("CEEX2_minus_noISR", "CEEX2", "CEEX2_noISR"),
        ("CEEX1_minus_noGreco", "CEEX1", "CEEX1_noGreco"),
        ("CEEX2_minus_noResShift", "CEEX2", "CEEX2_noResShift"),
        ("CEEX2_minus_FO1", "CEEX2", "FO1"),
    ]
    obs_keys = ("sigma_had_nb", "sigma_mu_nb", "R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu", "P_tau", "AFB_pol_tau")
    diff_out = {"n_batches": n_b, "n_events_per_flavor": int(sum(b["n_events"] for b in by_f["mu"])), "diffs": {}}
    for sl in sels:
        diff_out["diffs"][sl] = {}
        for pname, sc_a, sc_b in pairs:
            arr_a = {k: [] for k in obs_keys}
            arr_b = {k: [] for k in obs_keys}
            for ib in range(n_b):
                rbf = {f: by_f[f][ib] for f in FLAVORS}
                oa = combine_obs_from_rows(rbf, sc_a, sl)
                ob = combine_obs_from_rows(rbf, sc_b, sl)
                for k in obs_keys:
                    arr_a[k].append(oa[k])
                    arr_b[k].append(ob[k])
            diff_out["diffs"][sl][pname] = {}
            for k in obs_keys:
                d = np.array(arr_a[k]) - np.array(arr_b[k])
                # Sample mean and estimated SE of the mean across n_b independent batches!
                m = float(d.mean())
                se = float(d.std(ddof=1) / math.sqrt(n_b))
                snr = abs(m) / se if se > 0 else 0.0
                diff_out["diffs"][sl][pname][k] = {"mean": m, "se": se, "snr": snr}

    # Also save empirical batch SE for the CEEX2 central values themselves!
    diff_out["central_batch_se"] = {}
    for sl in sels:
        diff_out["central_batch_se"][sl] = {}
        for k in obs_keys:
            vals = [combine_obs_from_rows({f: by_f[f][ib] for f in FLAVORS}, "CEEX2", sl)[k] for ib in range(n_b)]
            diff_out["central_batch_se"][sl][k] = {
                "mean": float(np.mean(vals)),
                "se": float(np.std(vals, ddof=1) / math.sqrt(n_b)),
            }

    with open(out_diff, "w") as fp:
        json.dump(diff_out, fp, indent=2)
    print(f"Combined {n_b} batches/flavor ({diff_out['n_events_per_flavor']} events/flavor) -> {out_main}, {out_diff}")


if __name__ == "__main__":
    main()
