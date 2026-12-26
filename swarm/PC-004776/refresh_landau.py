#!/usr/bin/env python3
"""
Refresh the Landau-approximation entries in benchmarks.json and uncertainty_budget.json
using the corrected finite-T l=0 Landau definition (p_eff^2 = (d tau/d rho)_T),
and verify the updated Landau/RPA ratios.
"""

import json
import pathlib
import sys
import skyrme_eos as eos
import fast_rpa as frpa

DATA = pathlib.Path(__file__).resolve().parent / "data"

# 1. Refresh benchmarks.json duan_urban_cc_benchmark[*].models[*].energies[*].nue_landau_wm
bp = DATA / "benchmarks.json"
bd = json.loads(bp.read_text())
print("Refreshing Landau entries in benchmarks.json...")
for cond, blk in bd["duan_urban_cc_benchmark"].items():
    c = blk["cond"]
    mu_e = blk["mu_e"]
    for nm, md in blk["models"].items():
        st = eos.compute_eos(eos.get_skyrme(nm), c["rho"], c["T"], c["Yp"])
        for E_str, ed in md["energies"].items():
            E = float(E_str)
            rl = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "Landau", True, "exact", 12, 40, 40)
            old = ed["nue_landau_wm"]
            ed["nue_landau_wm"] = rl["kappa_star_cm"]
            if E == 20.0:
                print(f"  cond({cond}) {nm:6s} E=20: old_L/R={old/ed['nue_rpa_wm']:.3f} -> new_L/R={rl['kappa_star_cm']/ed['nue_rpa_wm']:.3f}")
bp.write_text(json.dumps(bd, indent=2))

# 2. Refresh uncertainty_budget.json budget_E20[*].approx_vars.Landau and summary[*].rpa_vs_landau_rel
up = DATA / "uncertainty_budget.json"
ud = json.loads(up.read_text())
print("\nRefreshing Landau entries in uncertainty_budget.json...")
for row in ud["budget_E20"]:
    pt = row["point"]
    p3 = eos.get_skyrme("Sky3s")
    st = eos.compute_eos(p3, pt["rho"], pt["T"], pt["Yp"])
    mu_e = eos.solve_mu_lepton(pt["rho"] * pt["Ye"], pt["T"], eos.M_E)
    E = float(row["E_nu"])
    nc_nu = frpa.nc_scattering_opacity_fast(st, E, "Landau", True, False, 12, 36, 36)
    nc_an = frpa.nc_scattering_opacity_fast(st, E, "Landau", True, True, 12, 36, 36)
    cc_nu = frpa.cc_absorption_opacity_fast(st, E, mu_e, False, "Landau", True, "exact", 12, 36, 36)
    cc_an = frpa.cc_absorption_opacity_fast(st, E, mu_e, True, "Landau", True, "exact", 12, 36, 36)
    lv = row["approx_vars"]["Landau"]
    old_nc = lv["nc_tr_nu"]
    lv["nc_tr_nu"] = nc_nu["kappa_tr_cm"]
    lv["nc_tr_nubar"] = nc_an["kappa_tr_cm"]
    lv["nc_mean_w"] = nc_nu["mean_omega"]
    lv["cc_star_nue"] = cc_nu["kappa_star_cm"]
    lv["cc_star_nuebar"] = cc_an["kappa_star_cm"]
    lv["cc_abs_nue"] = cc_nu["kappa_abs_cm"]
    lv["cc_abs_nuebar"] = cc_an["kappa_abs_cm"]
    for ch in ("nc_tr_nu", "nc_tr_nubar", "cc_star_nue", "cc_star_nuebar"):
        r0 = row["summary"][ch]["Sky3s_val_cm"]
        l0 = lv[ch]
        row["summary"][ch]["rpa_vs_landau_rel"] = (r0 - l0) / max(l0, 1e-30)
    print(f"  {pt['label']:18s}: nc_L old={old_nc:.3e} -> new={lv['nc_tr_nu']:.3e} (RPA={row['summary']['nc_tr_nu']['Sky3s_val_cm']:.3e}, RPA/L={row['summary']['nc_tr_nu']['rpa_vs_landau_rel']*100:+.1f}%)  "
          f"cc_nue RPA/L={row['summary']['cc_star_nue']['rpa_vs_landau_rel']*100:+.1f}%  cc_an RPA/L={row['summary']['cc_star_nuebar']['rpa_vs_landau_rel']*100:+.1f}%")
up.write_text(json.dumps(ud, indent=2))
print("\nDone refreshing Landau entries.")
