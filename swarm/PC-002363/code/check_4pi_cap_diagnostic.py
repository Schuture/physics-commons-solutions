#!/usr/bin/env python3
"""
Controlled physical-cap diagnostic for Axis-4 open-4pi coupled-channel models:
Tests how imposing a physical upper bound on the integrated unobserved scalar radiative yield
BR(J/psi -> gamma [4pi]_S) <= 1000 x 10^{-5} (1.0%, comparable to the total inclusive
experimental BR(J/psi -> gamma 4pi) ~ 0.6-1.0%) affects fit quality, pole spectrum, and
concentration metrics in A4_4pi_NP4/NP5/NP6_scat and A4_4pi_CDD_NP4_scat.

Runs strictly on <= 2 CPU cores and saves reproducible theta vectors and diagnostics to
data/fourpi_cap_diagnostic.json without modifying any of the 27 canonical ablation models.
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
from numba import njit
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import eval_K_matrix, _inv_small, count_first_sheet_poles
from model_fitting import N_JPSI
from run_ablation import _make_model
from run_bootstrap_and_glueball import _extract_poles_with_phase, compute_concentration_all_cuts


@njit(cache=True)
def _eval_br_4pi_kmat(ss, I_loop, w_arr, g, m2, c0, c1, c2, n_bg, a_num, Egam, p2):
    npts = len(ss)
    nch = g.shape[1]
    n_num = a_num.shape[0]
    n_ord = a_num.shape[1]
    acc = 0.0
    for idx in range(npts):
        s = complex(ss[idx], 0.0)
        K = eval_K_matrix(s, g, m2, c0, c1, c2, n_bg)
        A = np.eye(nch, dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                A[i, j] -= K[i, j] * I_loop[j, idx]
        Ainv = _inv_small(A)
        T2 = np.zeros(nch, dtype=np.complex128)
        for i in range(nch):
            for k in range(nch):
                T2[i] += Ainv[i, k] * K[k, 2]
        w = w_arr[idx]
        Tch = np.empty(n_ord, dtype=np.float64)
        Tch[0] = 1.0
        if n_ord > 1:
            Tch[1] = w
        for k in range(2, n_ord):
            Tch[k] = 2.0 * w * Tch[k - 1] - Tch[k - 2]
        v = 0.0 + 0.0j
        for c in range(n_num):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tch[k]
            v += nc * T2[c]
        a2 = Egam[idx] * v
        acc += p2[idx] * (a2.real * a2.real + a2.imag * a2.imag)
    return acc / N_JPSI * 1e5


@njit(cache=True)
def _eval_br_4pi_cdd(ss, I_loop, w_arr, g, m2, C0, L1, a_num, Egam, p2):
    npts = len(ss)
    nch = g.shape[1]
    npol = g.shape[0]
    n_num = a_num.shape[0]
    n_ord = a_num.shape[1]
    C1 = np.zeros((nch, nch), dtype=np.float64)
    for i in range(nch):
        for j in range(nch):
            s0 = 0.0
            for k in range(nch):
                s0 += L1[i, k] * L1[j, k]
            C1[i, j] = s0
    acc = 0.0
    for idx in range(npts):
        s = ss[idx]
        D = np.empty((nch, nch), dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                D[i, j] = C0[i, j] - C1[i, j] * s
            D[i, i] -= I_loop[i, idx]
        for r in range(npol):
            denom = m2[r] - s
            for i in range(nch):
                gi = g[r, i]
                for j in range(nch):
                    D[i, j] -= gi * g[r, j] / denom
        T = _inv_small(D)
        w = w_arr[idx]
        Tch = np.empty(n_ord, dtype=np.float64)
        Tch[0] = 1.0
        if n_ord > 1:
            Tch[1] = w
        for k in range(2, n_ord):
            Tch[k] = 2.0 * w * Tch[k - 1] - Tch[k - 2]
        v = 0.0 + 0.0j
        for c in range(n_num):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tch[k]
            v += nc * T[c, 2]
        a2 = Egam[idx] * v
        acc += p2[idx] * (a2.real * a2.real + a2.imag * a2.imag)
    return acc / N_JPSI * 1e5


def eval_br_4pi_full(mod, theta):
    p = mod.unpack(theta)
    p2 = 0.5 * np.sqrt(np.maximum(mod.s_arr - 4.0 * mod.masses[2] ** 2, 0.0))
    if mod.model_type == "cdd":
        return float(_eval_br_4pi_cdd(
            mod.s_arr, mod.I_loop_S, mod.w_arr,
            p["gS"], p["m2S"], p["L0S"], p["L1S"], p["aS"], mod.Egam, p2
        ))
    return float(_eval_br_4pi_kmat(
        mod.s_arr, mod.I_loop_S, mod.w_arr,
        p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg, p["aS"], mod.Egam, p2
    ))


def _fit_capped_one(args):
    mname, spec, theta0, b_cap, seed = args
    t0 = time.time()
    mod = _make_model(spec)
    lo, hi = mod.get_bounds()
    th0 = np.array(theta0, dtype=np.float64)
    rng = np.random.default_rng(seed)
    sigma_cap = 20.0

    def res_capped(th):
        r = mod.residuals(th)
        br4 = eval_br_4pi_full(mod, th)
        pen = max(0.0, br4 - b_cap) / sigma_cap
        return np.append(r, pen)

    inits = [th0.copy()]
    for scale_n2 in (0.3, 0.1, 0.0):
        t = th0.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        aS[2, :] *= scale_n2
        t[mod.slices["aS"]] = aS.ravel()
        inits.append(np.clip(t, lo + 1e-4, hi - 1e-4))
    for _ in range(8):
        t = th0.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        aS[2, :] *= rng.uniform(0.0, 0.4)
        aS += rng.normal(0.0, 30.0, aS.shape)
        t[mod.slices["aS"]] = aS.ravel()
        t[mod.slices["gS"]] += rng.normal(0.0, 0.25, mod.np_S * mod.nch)
        inits.append(np.clip(t, lo + 1e-4, hi - 1e-4))

    cands = []
    for ti in inits:
        try:
            sol = least_squares(
                res_capped, ti, bounds=(lo, hi), method="trf", x_scale="jac",
                ftol=1e-7, xtol=1e-7, gtol=1e-7, max_nfev=150
            )
            cands.append((float(2.0 * sol.cost), sol.x.copy()))
        except Exception:
            continue
    cands.sort(key=lambda x: x[0])

    best = None
    for _, x0 in cands[:4]:
        try:
            sol = least_squares(
                res_capped, x0, bounds=(lo, hi), method="trf", x_scale="jac",
                ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=300
            )
            x = sol.x
            bd = mod.chi2_breakdown(x)
            br4 = eval_br_4pi_full(mod, x)
            p = mod.unpack(x)
            is_cdd = (mod.model_type == "cdd")
            w_wide = count_first_sheet_poles(
                mod.masses, mod.Js_S, mod.sL, p["gS"], p["m2S"],
                p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
                re_range=(0.3, 3.2), im_range=(0.005, 1.50), n_edge=160,
                is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"]
            )
            obs = mod.eval_observables(x)
            unw_err = float(np.max(np.abs((obs["sc_S_ph"] - obs["sc_S_ph"][0]) - (mod.sc_S_ph - mod.sc_S_ph[0]))))
            causal = (abs(w_wide) < 0.08 and unw_err < 65.0)
            if causal and br4 <= b_cap + 60.0:
                if best is None or bd["total"] < best["chi2_data"]:
                    poles = _extract_poles_with_phase(mod, x, fast_grid=False)
                    conc_all = compute_concentration_all_cuts(poles)
                    best = {
                        "model": mname,
                        "spec": spec,
                        "cap_1e5": b_cap,
                        "elapsed_s": round(time.time() - t0, 1),
                        "chi2_data": float(bd["total"]),
                        "chi2_besiii": float(bd["besiii_total"]),
                        "chi2_sc": float(bd["sc_S_ph"] + bd["sc_S_eta"]),
                        "chi2_dof": float(bd["total"] / mod.dof),
                        "BR_4pi_full_1e5": float(br4),
                        "S_winding_wide_box": float(w_wide),
                        "max_sc_S_unwrapped_err_deg": float(unw_err),
                        "poles": poles,
                        "concentration_by_cut": conc_all,
                        "theta": x.tolist(),
                    }
        except Exception:
            continue
    return best


def main():
    t_all = time.time()
    with open(os.path.join(DATA_DIR, "ablation_results.json")) as f:
        ab = json.load(f)

    models = ("A4_4pi_NP4_scat", "A4_4pi_NP5_scat", "A4_4pi_NP6_scat", "A4_4pi_CDD_NP4_scat")
    b_cap = 1000.0
    tasks = [(m, ab[m]["spec"], ab[m]["theta"], b_cap, 9000 + 2 * i) for i, m in enumerate(models)]

    out = {"cap_BR_4pi_1e5": b_cap, "models": {}}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_fit_capped_one, tasks):
            assert res is not None, "Capped diagnostic fit failed!"
            m = res["model"]
            out["models"][m] = res
            c520 = res["concentration_by_cut"]["520"]
            cnon = res["concentration_by_cut"]["none"]
            print(
                f"[{m:20s} cap={b_cap:.0f}] {res['elapsed_s']:4.1f}s | "
                f"chi2={res['chi2_data']:6.2f} (BES={res['chi2_besiii']:5.1f}, sc={res['chi2_sc']:5.1f}, c2/dof={res['chi2_dof']:.3f}) | "
                f"BR4pi={res['BR_4pi_full_1e5']:6.1f} | "
                f"520: W0={c520['W0_raw']['C_max']:.3f}/{c520['W0_raw']['N_eff']:.2f}[{c520['W0_raw']['dominant_M_MeV']:.0f}] "
                f"Wgg={c520['W_ggam_E1']['C_max']:.3f}/{c520['W_ggam_E1']['N_eff']:.2f} | "
                f"none: W0={cnon['W0_raw']['C_max']:.3f}/{cnon['W0_raw']['N_eff']:.2f}[{cnon['W0_raw']['dominant_M_MeV']:.0f}] "
                f"Wgg={cnon['W_ggam_E1']['C_max']:.3f}/{cnon['W_ggam_E1']['N_eff']:.2f}[{cnon['W_ggam_E1']['dominant_M_MeV']:.0f}]",
                flush=True,
            )

    out_path = os.path.join(DATA_DIR, "fourpi_cap_diagnostic.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
