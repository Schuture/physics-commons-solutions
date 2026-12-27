#!/usr/bin/env python3
"""
Supplementary calculations for the screened sharp-wall comparison.
1. Linearized contrasts along approximate Lindemann boundaries, from
   Skinner-Fogler fluid and harmonic crystal calculations.
2. Classical moduli and the deep-reentrant Cauchy limit.
3. Local defect relaxations at small M in neutral cells at fixed box size.
   See defect_scaling.py for larger cells and the actual density rescaling.
4. Isolated circular disk versus isolated slab in the dilute limit.
"""

import importlib.util
import json
import math
import os
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import integrate, optimize

_spec = importlib.util.spec_from_file_location("pbd", os.path.join(os.path.dirname(__file__), "phase_boundary_defects.py"))
pbd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pbd)

I0_EXACT = float(7 * mp.zeta(3) / (mp.pi ** 2))


from radial_kernel import v_sc_real as v_sc_real_unit


def exact_isolated_sigma_sb_zero():
    """
    Estimate the x -> 0^+ limit of the stripe-to-disk crossing.
    Compare energy per unit minority area of:
      - isolated circular bubble of radius R/d: min_R (2/R) * (sigma - sigma_eff_bub(R/d))
      - isolated stripe of width w/d:           min_w (2/w) * (sigma - sigma_eff_str(w/d))
    where sigma_eff_str(w) = I0 - g(w), with g(w) = pi * sum_{r>=0} exp(-(r+0.5)*pi*w) / ((r+0.5)*pi)^3.
    """
    r_idx = np.arange(0, 120, dtype=np.float64)
    c = (r_idx + 0.5) * math.pi

    def sig_eff_stripe(w):
        # Only the m=0 term g(w) remains as Lp diverges at fixed x*Lp=w.
        return I0_EXACT - math.pi * float(np.sum(np.exp(-np.minimum(c * w, 700.0)) / (c ** 3)))

    def sig_eff_bubble(R):
        def ib(h):
            t = h / (2.0 * R)
            tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
            return h * v_sc_real_unit(h) * tv / (4.0 * R)
        pts = [2.0 * R] if 2.0 * R < 40.0 else []
        val, _ = integrate.quad(ib, 0.0, 40.0, points=pts, epsabs=1e-13, epsrel=1e-13, limit=300)
        return float(val)

    def min_bub(sig):
        res = optimize.minimize_scalar(lambda lr: (2.0 / math.exp(lr)) * (sig - sig_eff_bubble(math.exp(lr))),
                                       bounds=(math.log(0.2), math.log(30.0)), method="bounded", options={"xatol": 1e-7})
        return float(res.fun), float(math.exp(res.x))

    def min_str(sig):
        res = optimize.minimize_scalar(lambda lw: (2.0 / math.exp(lw)) * (sig - sig_eff_stripe(math.exp(lw))),
                                       bounds=(math.log(0.1), math.log(30.0)), method="bounded", options={"xatol": 1e-7})
        return float(res.fun), float(math.exp(res.x))

    sig_sb = float(optimize.brentq(lambda s: min_str(s)[0] - min_bub(s)[0], 0.5, 0.84, xtol=1e-10))
    es, ws = min_str(sig_sb)
    eb, Rb = min_bub(sig_sb)
    return {
        "sigma_sb_x0": sig_sb, "energy_per_minority_area": es,
        "w_stripe_over_d": ws, "R_bubble_over_d": Rb,
        "check_diff": es - eb,
    }


# The same finite-cell baseline is used in check_defect_crossover.py.
relaxed_defect_ewald = pbd.relaxed_defect_ewald


def maxwell_and_mh_at_crossing(d_val, rs_guess_list):
    """Evaluate local density derivatives at approximate boundary points.

    These are linearized contrasts. The Lindemann points need not be
    energy crossings, and no common tangent is asserted.
    """
    def analyze_rs(rs, tag):
        n = 1.0 / (math.pi * rs ** 2)
        a = ((4.0 / 3.0) ** 0.25) / math.sqrt(n)
        wc = pbd.wc_phonons_and_lindemann(rs, d_val, N_bz=16)
        ef, rv = pbd.fl_var_minimize(rs, d_val, 0.0)
        v0 = 0.0 if np.isinf(d_val) else 2.0 * math.pi * d_val
        # Local central differences, with the fluid reoptimized at each point.
        dn = 0.01 * n
        def f_wc_at(nn):
            rr = 1.0 / math.sqrt(math.pi * nn)
            return nn * pbd.wc_phonons_and_lindemann(rr, d_val, N_bz=16)["e_wc"]
        def f_fl_at(nn):
            rr = 1.0 / math.sqrt(math.pi * nn)
            # Re-minimize cleanly using rv as initial hint
            lo = max(1.0, rv * 0.92)
            hi = min(40.0, max(lo + 0.05, rv * 1.08))
            r = optimize.minimize_scalar(lambda x: pbd.fl_var_energy(rr, d_val, x, 0.0), bounds=(lo, hi), method="bounded", options={"xatol": 1e-4})
            return nn * float(r.fun)

        fw0, fwp, fwm = f_wc_at(n), f_wc_at(n + dn), f_wc_at(n - dn)
        mu_wc = (fwp - fwm) / (2.0 * dn)
        ic_wc = (fwp - 2.0 * fw0 + fwm) / (dn ** 2)
        ff0, ffp, ffm = f_fl_at(n), f_fl_at(n + dn), f_fl_at(n - dn)
        mu_fl = (ffp - ffm) / (2.0 * dn)
        ic_fl = (ffp - 2.0 * ff0 + ffm) / (dn ** 2)

        # Gate-shifted curvature estimates for finite d:
        ic_wc_t = ic_wc + v0
        ic_fl_t = ic_fl + v0
        dmu = mu_fl - mu_wc
        # One common convention for both the reported contrast and
        # the benchmark tension. Do not mix in remote quadratic tangencies.
        dn_M = None
        sigma_c_sharp = None
        if not math.isinf(d_val) and min(ic_wc_t, ic_fl_t) > 0:
            dn_M = abs(dmu) / (0.5 * (ic_wc_t + ic_fl_t))
            sigma_c_sharp = I0_EXACT * d_val**2 * dn_M**2

        Cs_s, Cb_MH, Cb_tot = pbd.classical_moduli(rs, d_val)
        l_sc = (Cs_s + Cb_MH) / (4.0 * math.pi * n ** 2)
        alpha_MH = 0.0 if Cb_tot is None else Cs_s / (Cs_s + Cb_tot)
        # |dmu|*n*a has the units of a line tension.
        return {
            "tag": tag, "d": None if np.isinf(d_val) else float(d_val), "r_s": float(rs),
            "a": float(a), "d_over_a": None if np.isinf(d_val) else float(d_val / a), "n": float(n),
            "e_wc": wc["e_wc"], "e_fl": ef, "rs_var_opt": rv, "e_diff": wc["e_wc"] - ef,
            "mu_wc": mu_wc, "mu_fl": mu_fl, "dmu": dmu,
            "ic_wc": ic_wc, "ic_fl": ic_fl, "v_sc_0": v0,
            "ic_wc_tilde": ic_wc_t, "ic_fl_tilde": ic_fl_t,
            "dn_M": dn_M, "dn_M_over_n": None if dn_M is None else dn_M / n,
            "dn_M_linearized_over_n": None if dn_M is None else dn_M / n,
            "sigma_c_sharp": sigma_c_sharp,
            "sigma_0_dmu_na": abs(dmu) * n * a,
            "sigma_c_over_sigma0_dmu_na": None if (sigma_c_sharp is None or abs(dmu) == 0) else sigma_c_sharp / (abs(dmu) * n * a),
            "Cs": Cs_s, "Cb_MH_bare": Cb_MH, "Cb_MH_tot": Cb_tot, "Cb_tot_over_Cs": None if Cb_tot is None else Cb_tot / Cs_s,
            "l_sc": l_sc, "l_sc_over_d": None if np.isinf(d_val) else l_sc / d_val,
            "d_plus_l_sc_over_d": None if np.isinf(d_val) else (d_val + l_sc) / d_val,
            "alpha_MH": alpha_MH,
        }

    # Evaluate at the supplied rounded Lindemann points.
    results = []
    for tag, rs in rs_guess_list:
        results.append(analyze_rs(rs, tag))
    return results


def main():
    out = {}

    print("=== 1. Isolated stripe-vs-bubble boundary sigma_sb(0^+) ===")
    iso = exact_isolated_sigma_sb_zero()
    print(f"  sigma_sb(0^+) = {iso['sigma_sb_x0']:.8f}, w_s/d = {iso['w_stripe_over_d']:.5f}, R_b/d = {iso['R_bubble_over_d']:.5f}, e/x = {iso['energy_per_minority_area']:.6f}")
    out["isolated_sigma_sb_x0"] = iso

    print("\n=== 2. Corrected Matus-Holder (C_b^MH = 2*B_Cl) deep reentrant scaling ===")
    mh_deep = []
    for rd in [10.0, 2.0, 1.0, 0.8, 0.5, 0.3, 0.2, 0.15, 0.12]:
        d_val = 40.0
        rs_val = d_val / rd
        n = 1.0 / (math.pi * rs_val ** 2)
        a = ((4.0 / 3.0) ** 0.25) / math.sqrt(n)
        Cs, Cb_MH, Cb_tot = pbd.classical_moduli(rs_val, d_val)
        l_sc = (Cs + Cb_MH) / (4.0 * math.pi * n ** 2)
        alpha = Cs / (Cs + Cb_tot)
        mh_deep.append({
            "rd": rd, "d_over_a": d_val / a, "rs": rs_val,
            "Cs": Cs, "Cb_MH_bare": Cb_MH, "Cb_MH_tot": Cb_tot,
            "Cb_tot_over_Cs": Cb_tot / Cs, "l_sc_over_d": l_sc / d_val,
            "alpha_MH": alpha,
        })
        print(f"  rd={rd:5.2f} (d/a={d_val/a:.3f}): Cb_tot/Cs={Cb_tot/Cs:7.4f}, l_sc/d={l_sc/d_val:+.6f}, alpha={alpha:.6f}")
    out["mh_deep_reentrant"] = mh_deep

    print("\n=== 3. Linearized contrasts along the Lindemann boundary ===")
    pts_spec = [
        (float("inf"), [("upper_inf", 30.1)]),
        (200.0, [("upper_d200", 29.85), ("reent_d200", 560.11)]),
        (100.0, [("upper_d100", 30.13), ("reent_d100", 236.03)]),
        (60.0,  [("upper_d60",  30.88), ("reent_d60",  117.99)]),
        (45.0,  [("upper_d45",  32.25), ("reent_d45",   75.36)]),
        (40.0,  [("upper_d40",  33.79), ("reent_d40",   60.42)]),
        (36.0,  [("upper_d36",  38.85), ("reent_d36",   44.76)]),
    ]
    all_mb = []
    for d_val, gl in pts_spec:
        res = maxwell_and_mh_at_crossing(d_val, gl)
        for r in res:
            all_mb.append(r)
            sc = f"{r['sigma_c_sharp']:.2e}" if r['sigma_c_sharp'] is not None else "   None "
            dn_l = f"{r['dn_M_linearized_over_n']:.4f}" if r['dn_M_linearized_over_n'] is not None else "  None"
            rat = f"{r['sigma_c_over_sigma0_dmu_na']:.3e}" if r['sigma_c_over_sigma0_dmu_na'] is not None else "   None  "
            lscd = f"{r['l_sc_over_d']:+.4f}" if r['l_sc_over_d'] is not None else "  None "
            print(f"  {r['tag']:11s} rs={r['r_s']:6.2f} d/a={str(round(r['d_over_a'],3)) if r['d_over_a'] else 'inf':>5s}: "
                  f"e_wc-fl={r['e_diff']:+.2e}, dmu={r['dmu']:+.2e}, ic_t=({r['ic_wc_tilde']:6.1f},{r['ic_fl_tilde']:6.1f}), "
                  f"dnM_lin/n={dn_l}, sig_c={sc}, sig_c/(|dmu|na)={rat}, l_sc/d={lscd}, alpha={r['alpha_MH']:.4f}")
    out["boundary_maxwell_mh"] = all_mb

    print("\n=== 4. Finite supercell relaxed vacancy & interstitial energies (units of 1/a) ===")
    defs = []
    # At d/a=0.5, the M=8 radial cutoff is too short. Use Ewald in the table.
    rv_real = relaxed_defect_ewald(0.5, "vacancy", M=8, force_ewald=False)
    rv_ew = relaxed_defect_ewald(0.5, "vacancy", M=8, force_ewald=True)
    out["cutoff_example_M8"] = {"short_real_space": rv_real, "ewald": rv_ew}
    print(f"  Cross-check d/a=0.5 vac M=8: real={rv_real['E_relaxed']:.8f} (err {rv_real['perf_err']:+.1e}) vs ewald={rv_ew['E_relaxed']:.8f} (err {rv_ew['perf_err']:+.1e})")
    for da in [0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, float("inf")]:
        dv = relaxed_defect_ewald(da, "vacancy", M=8, force_ewald=(da > 0.35))
        dit = relaxed_defect_ewald(da, "interstitial_tri", M=8, force_ewald=(da > 0.35))
        dic = relaxed_defect_ewald(da, "interstitial_cen", M=8, force_ewald=(da > 0.35))
        defs.extend([dv, dit, dic])
        das = f"{da:4.1f}" if not np.isinf(da) else " inf"
        print(f"  d/a={das}: vac={dv['E_relaxed']:.5f} (unrel={dv['E_unrel']:.5f}, err={dv['perf_err']:+.1e}) | "
              f"int_tri={dit['E_relaxed']:.5f} | int_cen={dic['E_relaxed']:.5f} (unrel={dic['E_unrel']:.5f})")
    out["classical_defects_clean"] = defs

    # Finite-size check M=6,8,10 at d/a = 0.5, 1.0, inf
    fsc = []
    for da in [0.5, 1.0, float("inf")]:
        for M in [6, 8, 10]:
            dv = relaxed_defect_ewald(da, "vacancy", M=M, force_ewald=True)
            dic = relaxed_defect_ewald(da, "interstitial_cen", M=M, force_ewald=True)
            fsc.append({"d_over_a": None if np.isinf(da) else da, "M": M, "vac": dv["E_relaxed"], "int_cen": dic["E_relaxed"], "perf_err": dv["perf_err"]})
            das = f"{da:3.1f}" if not np.isinf(da) else "inf"
            print(f"  FS d/a={das} M={M:2d}: vac={dv['E_relaxed']:.6f}, int_cen={dic['E_relaxed']:.6f}")
    out["defect_finite_size"] = fsc

    target = Path(__file__).resolve().parent / "data" / "refine_boundary_and_defects.json"
    target.parent.mkdir(exist_ok=True)
    with target.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nSaved {target}")


if __name__ == "__main__":
    main()
