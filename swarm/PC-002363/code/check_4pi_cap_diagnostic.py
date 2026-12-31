#!/usr/bin/env python3
"""
Controlled physical-cap diagnostic for Axis-4 open-4pi coupled-channel models:
Tests how imposing a physical upper bound on the integrated unobserved scalar radiative yield
BR(J/psi -> gamma [4pi]_S) <= 1000 x 10^{-5} (1.0%, comparable to the total inclusive
experimental BR(J/psi -> gamma 4pi) ~ 0.6-1.0%) affects fit quality, pole spectrum, and
concentration metrics in A4_4pi_NP4/NP5/NP6_scat and A4_4pi_CDD_NP4_scat.

Runs strictly nested embeddings (NP4_cap -> NP5_cap -> NP6_cap) plus multi-start perturbations
from the reconverged unconstrained Axis-4 fits on <= 2 CPU cores, saving reproducible theta
vectors and diagnostics to data/fourpi_cap_diagnostic.json.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import count_first_sheet_poles
from model_fitting import eval_br_channel_full
from run_ablation import _make_model, _build_nested_inits, _kmat_to_cdd_inits
from run_bootstrap_and_glueball import _extract_poles_with_phase, compute_concentration_all_cuts


def eval_br_4pi_full(mod, theta):
    return eval_br_channel_full(mod, theta, ch_idx=2)


def _fit_capped_one(mname, spec, theta0, b_cap, seed, extra_inits=None):
    t0 = time.time()
    mod = _make_model(spec)
    lo, hi = mod.get_bounds()
    th0 = np.clip(np.asarray(theta0, dtype=np.float64), lo + 1e-4, hi - 1e-4)
    rng = np.random.default_rng(seed)
    sigma_cap = 20.0

    def res_capped(th):
        r = mod.residuals(th)
        br4 = eval_br_4pi_full(mod, th)
        pen = max(0.0, br4 - b_cap) / sigma_cap
        return np.append(r, pen)

    inits = [th0.copy()]
    if extra_inits:
        for ei in extra_inits:
            inits.append(np.clip(np.asarray(ei, dtype=np.float64), lo + 1e-4, hi - 1e-4))
    for scale_n2 in (0.4, 0.15, 0.0):
        t = th0.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        aS[2, :] *= scale_n2
        t[mod.slices["aS"]] = aS.ravel()
        inits.append(np.clip(t, lo + 1e-4, hi - 1e-4))
    for _ in range(6):
        t = th0.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        aS[2, :] *= rng.uniform(0.0, 0.45)
        aS += rng.normal(0.0, 30.0, aS.shape)
        t[mod.slices["aS"]] = aS.ravel()
        t[mod.slices["gS"]] += rng.normal(0.0, 0.25, mod.np_S * mod.nch)
        inits.append(np.clip(t, lo + 1e-4, hi - 1e-4))

    cands = []
    for ti in inits:
        try:
            sol = least_squares(
                res_capped, ti, bounds=(lo, hi), method="trf", x_scale="jac",
                ftol=1e-6, xtol=1e-6, gtol=1e-6, max_nfev=140
            )
            if np.isfinite(sol.cost):
                cands.append((float(2.0 * sol.cost), sol.x.copy()))
        except Exception:
            continue
    cands.sort(key=lambda x: x[0])

    # Deduplicate top 2 distinct candidates and polish
    distinct = []
    for c_val, xv in cands:
        if all(abs(c_val - cd) > 0.25 or np.linalg.norm(xv - xd) / (np.linalg.norm(xd) + 1e-8) > 1e-2 for cd, xd in distinct):
            distinct.append((c_val, xv))
        if len(distinct) >= 2:
            break

    best = None
    for _, x0 in distinct:
        try:
            sol = least_squares(
                res_capped, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=450
            )
            x = sol.x.copy()
            bd = mod.chi2_breakdown(x)
            br4 = eval_br_4pi_full(mod, x)
            p = mod.unpack(x)
            is_cdd = (mod.model_type == "cdd")
            w_std = count_first_sheet_poles(
                mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"],
                p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
                re_range=(1.0, 2.5), im_range=(0.01, 0.50), n_edge=120,
                is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
            )
            w_wide = count_first_sheet_poles(
                mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"],
                p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
                re_range=(0.3, 3.2), im_range=(0.005, 1.50), n_edge=180,
                is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
            )
            w_D = count_first_sheet_poles(
                mod.masses_D, mod.Js_D, mod.sL, p["gD"], p["m2D"],
                p["c0D"], p["c1D"], p["c2D"], mod.n_bg,
                re_range=(1.0, 2.5), im_range=(0.01, 0.50), n_edge=120
            )
            obs = mod.eval_observables(x)
            unw_err = float(np.max(np.abs((obs["sc_S_ph"] - obs["sc_S_ph"][0]) - (mod.sc_S_ph - mod.sc_S_ph[0]))))
            causal = (abs(w_std) < 0.08 and abs(w_wide) < 0.08 and abs(w_D) < 0.08 and unw_err < 65.0)
            if causal and br4 <= b_cap + 60.0:
                if best is None or bd["total"] < best["chi2_data"]:
                    poles = _extract_poles_with_phase(mod, x, fast_grid=False)
                    conc_all = compute_concentration_all_cuts(poles)
                    bic_d = float(bd["total"] + mod.n_params * np.log(mod.n_data))
                    best = {
                        "model": mname,
                        "spec": spec,
                        "cap_1e5": b_cap,
                        "elapsed_s": round(time.time() - t0, 1),
                        "chi2_data": float(bd["total"]),
                        "chi2_besiii": float(bd["besiii_total"]),
                        "chi2_sc": float(bd["sc_S_ph"] + bd["sc_S_eta"]),
                        "chi2_dof": float(bd["total"] / mod.dof),
                        "BIC_data": bic_d,
                        "BR_4pi_full_1e5": float(br4),
                        "S_winding_wide_box": float(w_wide),
                        "D_winding_std_box": float(w_D),
                        "max_sc_S_unwrapped_err_deg": float(unw_err),
                        "poles": poles,
                        "concentration_by_cut": conc_all,
                        "theta": x.tolist(),
                    }
        except Exception:
            continue
    return best


def _run_pair(args):
    return _fit_capped_one(*args)


def main():
    t_all = time.time()
    with open(os.path.join(DATA_DIR, "ablation_results.json")) as f:
        ab = json.load(f)

    b_cap = 1000.0
    out = {"cap_BR_4pi_1e5": b_cap, "models": {}}

    # Wave 1: NP4_cap and CDD_cap in parallel on 2 cores
    mod_cdd = _make_model(ab["A4_4pi_CDD_NP4_scat"]["spec"])
    cdd_extra = _kmat_to_cdd_inits(ab["A4_4pi_NP4_scat"]["spec"], ab["A4_4pi_NP4_scat"]["theta"], mod_cdd, 9010, n_trials=3)
    w1_tasks = [
        ("A4_4pi_NP4_scat", ab["A4_4pi_NP4_scat"]["spec"], ab["A4_4pi_NP4_scat"]["theta"], b_cap, 9000, None),
        ("A4_4pi_CDD_NP4_scat", ab["A4_4pi_CDD_NP4_scat"]["spec"], ab["A4_4pi_CDD_NP4_scat"]["theta"], b_cap, 9006, cdd_extra),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_run_pair, w1_tasks):
            assert res is not None, "Capped diagnostic Wave-1 fit failed!"
            out["models"][res["model"]] = res

    # Wave 2: NP5_cap strictly nested from NP4_cap + unconstrained NP5
    mod5 = _make_model(ab["A4_4pi_NP5_scat"]["spec"])
    inits5 = _build_nested_inits(
        ab["A4_4pi_NP4_scat"]["spec"], out["models"]["A4_4pi_NP4_scat"]["theta"], mod5,
        [[1.021], [1.371], [1.741], [2.151]], 9002, perts=(0.02, 0.15)
    )
    res5 = _fit_capped_one("A4_4pi_NP5_scat", ab["A4_4pi_NP5_scat"]["spec"], ab["A4_4pi_NP5_scat"]["theta"], b_cap, 9002, extra_inits=inits5)
    assert res5 is not None, "Capped diagnostic NP5 fit failed!"
    out["models"]["A4_4pi_NP5_scat"] = res5

    # Wave 3: NP6_cap strictly nested from NP5_cap + unconstrained NP6
    mod6 = _make_model(ab["A4_4pi_NP6_scat"]["spec"])
    inits6 = _build_nested_inits(
        ab["A4_4pi_NP5_scat"]["spec"], out["models"]["A4_4pi_NP5_scat"]["theta"], mod6,
        [[1.021], [1.351], [1.781], [2.251]], 9004, perts=(0.02, 0.15)
    )
    res6 = _fit_capped_one("A4_4pi_NP6_scat", ab["A4_4pi_NP6_scat"]["spec"], ab["A4_4pi_NP6_scat"]["theta"], b_cap, 9004, extra_inits=inits6)
    assert res6 is not None, "Capped diagnostic NP6 fit failed!"
    out["models"]["A4_4pi_NP6_scat"] = res6

    for m in ("A4_4pi_NP4_scat", "A4_4pi_NP5_scat", "A4_4pi_NP6_scat", "A4_4pi_CDD_NP4_scat"):
        res = out["models"][m]
        c520 = res["concentration_by_cut"]["520"]
        cnon = res["concentration_by_cut"]["none"]
        print(
            f"[{m:20s} cap={b_cap:.0f}] {res['elapsed_s']:4.1f}s | "
            f"chi2={res['chi2_data']:6.2f} (BES={res['chi2_besiii']:5.1f}, sc={res['chi2_sc']:5.1f}, c2/dof={res['chi2_dof']:.3f}, BIC={res['BIC_data']:.1f}) | "
            f"BR4pi={res['BR_4pi_full_1e5']:6.1f} | "
            f"520(K={c520['n_poles_in_window']}): W0={c520['W0_raw']['C_max']:.3f}/{c520['W0_raw']['N_eff']:.2f}[{c520['W0_raw']['dominant_M_MeV']:.0f}] "
            f"Wgg={c520['W_ggam_E1']['C_max']:.3f}/{c520['W_ggam_E1']['N_eff']:.2f} | "
            f"none(K={cnon['n_poles_in_window']}): W0={cnon['W0_raw']['C_max']:.3f}/{cnon['W0_raw']['N_eff']:.2f}[{cnon['W0_raw']['dominant_M_MeV']:.0f}] "
            f"Wgg={cnon['W_ggam_E1']['C_max']:.3f}/{cnon['W_ggam_E1']['N_eff']:.2f}[{cnon['W_ggam_E1']['dominant_M_MeV']:.0f}]",
            flush=True,
        )

    out_path = os.path.join(DATA_DIR, "fourpi_cap_diagnostic.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
