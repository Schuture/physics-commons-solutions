#!/usr/bin/env python3
"""Refresh the original dynamical and follow-up files from the revised table.

The primary direct data are in results_review.json. Use the reduced solver for
auxiliary no-Z sectors and extra temperatures in the older output schema.
"""
from review_points import HERE, G0_PH, contour, load, run_table, save, selected
from reduced_kernel import Kernel


def reference_rows():
    if not (HERE / "results_review.json").exists():
        run_table()
    rows = load("results_review.json")["table"]
    if {r["n"]: r["selection_row"] for r in rows} != selected():
        raise ValueError("Static selection has changed. Regenerate results_review.json first.")
    return rows


def dynamical_records():
    records = []
    for r in reference_rows():
        n = r["n"]
        k = Kernel(contour(r["hartree"], **r["pair_grid"]))
        rec = dict(n=n, tag="best_gapped", D0=r["D0"], ne=r["ne"], topo=r["topology"],
                   n_pts=r["n_pts"], Bk2=r["avg_Bk2"], rho_pair=r["rho_pair"],
                   avg_delta_meV=r["avg_delta_meV"], evals={})
        for name, g in (("const_g0", G0_PH), ("inv_n_norm4", G0_PH * (4. / n))):
            ev = {}
            for T in (.1, .5, 2.):
                plain, dressed = {}, {}
                for m in (0, 1, -1):
                    p = k.solve(T=T, g=g, m=m, with_Z=False)
                    plain[str(m)] = p["mu_noZ"]
                    if T == .1 and name == "const_g0":
                        z = r["g0"][str(m)]
                    elif T == .1 and m == 1:
                        z = r["four_g0_over_n"]
                    else:
                        z = k.solve(T=T, g=g, m=m)
                    dressed[str(m)] = z["mu_Z"]
                best = max(dressed, key=dressed.get)
                ev[f"{T}K"] = dict(noZ=plain, with_Z=dressed, best_m=int(best),
                                   with_Z_best=dressed[best], Nh=p["Nh"],
                                   Lam_O0=p["Lambda_actual_over_O0"])
            rec["evals"][name] = ev
        print("Dynamical record", n, rec["evals"]["const_g0"]["0.1K"]["with_Z_best"],
              flush=True)
        records.append(rec)
    return records


def temperature_records():
    out = []
    for r in reference_rows():
        vals = {f"{p['T_K']}K": dict(mu_Z=p["mu_Z"], Nh=p["Nh"],
                Lam_O0=p["Lambda_actual_over_O0"]) for p in sorted(
                    r["temperatures"] + r["extra_temperatures"], key=lambda p: p["T_K"])}
        tc = r["crossing"]
        out.append(dict(n=r["n"], D0=r["D0"], ne=r["ne"], m=1, cap=280,
                        Tc_Z_K_est=tc["log_interpolated_K"] if tc else None,
                        bracket=tc, original_temperature_grid_crossing=r["coarse_crossing"],
                        vals=vals))
    return out


DYN_NOTE = ("dynamical_realistic uses the static lambda0 selections (damped n=20), "
            "positive frequency cap 180 and best_m ranked with Z. See results_review.json. "
            "grid/n_*.json contains the wider comparison including single contours. "
            "Other fields are auxiliary original data. Supersede original Anderson "
            "thick-stack results with results_n20_surface_clean.json.")
TEMP_NOTE = ("dyn_Tc_brackets uses the same fields as the 0.1 K rows in results_review.json. "
             "A null estimate means that the sampled temperatures did not bracket a "
             "downward crossing. Other fields are auxiliary original data. Use "
             "results_n20_surface_clean.json for thick-stack results.")


def main():
    d = load("results_dynamical.json")
    d.update(note=DYN_NOTE, dynamical_realistic=dynamical_records())
    f = load("results_followup.json")
    f.update(note=TEMP_NOTE, dyn_Tc_brackets=temperature_records())
    save("results_dynamical.json", d)
    save("results_followup.json", f)


if __name__ == "__main__":
    main()
