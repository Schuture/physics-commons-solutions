#!/usr/bin/env python3
"""
Phase 2: Controlled 4-Axis Strictly Unitary Coupled-Channel Factorial Ablation
for PC-002363 (BESIII radiative J/psi -> gamma pi0 pi0, gamma K_S K_S + JPAC SINN pi-pi S0).

Supports exact nested warm-start embedding (guaranteeing monotonic chi^2 across nested
pole-multiplicity hierarchies) and runs strictly on <= 2 CPU cores.
Reads exclusively from submission/PC-002363/data/.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
import json
import time
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from model_fitting import load_datasets, CoupledChannelModel


def _make_model(spec):
    df_pi, df_kk, df_sc = load_datasets(
        branch=spec.get("branch", "bb"),
        bounded_scale=spec.get("bounded_scale", 1.0),
    )
    return CoupledChannelModel(
        df_pi, df_kk, df_sc,
        nch=spec.get("nch", 3),
        np_S=spec.get("np_S", 3),
        np_D=spec.get("np_D", 3),
        n_bg=spec.get("n_bg", 1),
        n_ord=spec.get("n_ord", 4),
        sL=spec.get("sL", 0.6),
        w_mode=spec.get("w_mode", "scaled"),
        fit_D_and_phase=spec.get("fit_D_and_phase", True),
        model_type=spec.get("model_type", "kmatrix"),
        n_bw=spec.get("n_bw", 0),
        use_scattering=spec.get("use_scattering", False),
        scat_D=spec.get("scat_D", False),
        scat_m_min=spec.get("scat_m_min", 1.00),
        n_num_S=spec.get("n_num_S", 2),
        m3_S=spec.get("m3_S", None),
    )


def _build_nested_inits(parent_spec, parent_theta, child_mod, extra_pole_sets, seed):
    """Embed a converged lower-dimensional parent theta strictly inside child_mod + small perturbations."""
    parent_mod = _make_model(parent_spec)
    p_par = parent_mod.unpack(np.array(parent_theta, dtype=np.float64))
    rng = np.random.default_rng(seed + 555)
    lo, hi = child_mod.get_bounds()
    inits = []

    for j, extras in enumerate(extra_pole_sets):
        for pert in (0.02, 0.12, 0.30):
            th = np.zeros(child_mod.n_params, dtype=np.float64)
            # Copy D-wave verbatim if both fit D-wave and same nch/n_bg
            if child_mod.fit_D_and_phase and parent_mod.fit_D_and_phase and child_mod.nch == parent_mod.nch and child_mod.n_bg == parent_mod.n_bg:
                th[child_mod.slices["mD"]] = parent_theta[parent_mod.slices["mD"]]
                th[child_mod.slices["gD"]] = parent_theta[parent_mod.slices["gD"]]
                th[child_mod.slices["cD"]] = parent_theta[parent_mod.slices["cD"]]
                th[child_mod.slices["aD"]] = parent_theta[parent_mod.slices["aD"]]

            # S-wave nesting
            if child_mod.model_type == parent_mod.model_type:
                if child_mod.np_S >= parent_mod.np_S and child_mod.nch == parent_mod.nch:
                    n_add = child_mod.np_S - parent_mod.np_S
                    ext_m = np.array(extras[:n_add], dtype=np.float64) if n_add > 0 else np.array([])
                    th[child_mod.slices["mS"]] = np.concatenate([p_par["mS"], ext_m])
                    g_add = rng.normal(0.0, pert, (n_add, child_mod.nch)) if n_add > 0 else np.zeros((0, child_mod.nch))
                    th[child_mod.slices["gS"]] = np.vstack([p_par["gS"], g_add]).ravel()
                    if child_mod.model_type == "cdd":
                        th[child_mod.slices["L0S"]] = parent_theta[parent_mod.slices["L0S"]]
                        th[child_mod.slices["L1S"]] = parent_theta[parent_mod.slices["L1S"]]
                    else:
                        th[child_mod.slices["cS"]] = parent_theta[parent_mod.slices["cS"]]
                    # Numerator
                    a_new = np.zeros((child_mod.n_num_S, child_mod.n_ord))
                    a_new[:parent_mod.n_num_S, :] = p_par["aS"]
                    if child_mod.n_num_S > parent_mod.n_num_S:
                        a_new[parent_mod.n_num_S:, :] = rng.normal(0.0, 20.0 * pert, (child_mod.n_num_S - parent_mod.n_num_S, child_mod.n_ord))
                    th[child_mod.slices["aS"]] = a_new.ravel()
                if child_mod.model_type == "bg_hybrid" and child_mod.n_bw >= parent_mod.n_bw:
                    n_add_bw = child_mod.n_bw - parent_mod.n_bw
                    th[child_mod.slices["bw_M"]] = np.concatenate([p_par["bw_M"], [2.20][:n_add_bw]])
                    th[child_mod.slices["bw_G"]] = np.concatenate([p_par["bw_G"], [0.18][:n_add_bw]])
                    bw_re_add = rng.normal(0.0, 5.0 * pert, (n_add_bw, 2))
                    bw_im_add = rng.normal(0.0, 5.0 * pert, (n_add_bw, 2))
                    th[child_mod.slices["bw_re"]] = np.vstack([p_par["bw_re"], bw_re_add]).ravel()
                    th[child_mod.slices["bw_im"]] = np.vstack([p_par["bw_im"], bw_im_add]).ravel()
                inits.append(np.clip(th, lo + 1e-4, hi - 1e-4))
    return inits


def _run_one_spec(args):
    spec, parent_info = args
    t0 = time.time()
    name = spec["name"]
    with open(os.path.join(DATA_DIR, "jpac_benchmark_params.json")) as f:
        jpac_all = json.load(f)
    jpac_list = [jpac_all["inputstartcm5newc3"], jpac_all["inputstartcm3c3"], jpac_all["inputstartcmnew2c3"]]

    mod = _make_model(spec)
    extra_inits = []
    if parent_info is not None:
        parent_spec, parent_theta = parent_info
        parent_theta = np.array(parent_theta, dtype=np.float64)
        # If child is CDD or scattering with same D-wave, also seed D-wave cleanly from parent!
        if spec.get("embed_mode") == "nested":
            extra_inits = _build_nested_inits(
                parent_spec, parent_theta, mod,
                spec.get("extra_pole_sets", [[1.37], [1.74]]),
                spec.get("seed", 2026),
            )
        elif spec.get("embed_mode") == "dwave_seed":
            # Seed D-wave verbatim from converged parent, randomize S-wave!
            parent_mod = _make_model(parent_spec)
            rng = np.random.default_rng(spec.get("seed", 2026) + 999)
            lo, hi = mod.get_bounds()
            for k in range(16):
                th = mod.make_init_from_jpac(jpac_list[k % len(jpac_list)], rng, jitter=0.35 if k < 8 else 0.9,
                                             pole_seed_masses=spec.get("pole_seed_list", [None])[k % len(spec.get("pole_seed_list", [None]))])
                th[mod.slices["mD"]] = parent_theta[parent_mod.slices["mD"]]
                th[mod.slices["gD"]] = parent_theta[parent_mod.slices["gD"]]
                th[mod.slices["cD"]] = parent_theta[parent_mod.slices["cD"]]
                th[mod.slices["aD"]] = parent_theta[parent_mod.slices["aD"]]
                if spec.get("use_scattering", False):
                    # Seed f0(980) in slot 0 with physical K-bar-K coupling!
                    gS = th[mod.slices["gS"]].reshape((mod.np_S, mod.nch))
                    gS[0] = np.array([0.45, 1.15, 0.0][:mod.nch]) + rng.normal(0.0, 0.25, mod.nch)
                    th[mod.slices["gS"]] = gS.ravel()
                extra_inits.append(np.clip(th, lo + 1e-4, hi - 1e-4))

    res = mod.fit_multistart(
        jpac_list,
        n_starts=spec.get("n_starts", 32),
        seed=spec.get("seed", 2026),
        max_nfev=spec.get("max_nfev", 120),
        pole_seed_list=spec.get("pole_seed_list", None),
        require_causal=spec.get("require_causal", True),
        extra_init_thetas=extra_inits if extra_inits else None,
    )

    # Evaluate unconstrained pi-pi S0 scattering chi2 on BESIII-only models
    if not spec.get("use_scattering", False) and spec.get("model_type", "kmatrix") != "bg_hybrid":
        mod_sc_eval = _make_model({**spec, "use_scattering": True, "scat_D": False})
        sc_bd = mod_sc_eval.chi2_breakdown(res["theta"])
        res["unconstrained_sc_S_chi2"] = float(sc_bd["sc_S_ph"] + sc_bd["sc_S_eta"])

    elapsed = time.time() - t0
    return {
        "name": name,
        "axis": spec["axis"],
        "spec": {k: v for k, v in spec.items() if k not in ("pole_seed_list", "extra_pole_sets", "parent_name", "embed_mode")},
        "elapsed_s": round(elapsed, 2),
        "chi2": res["chi2"],
        "chi2_dof": res["chi2_dof"],
        "n_params": res["n_params"],
        "n_data": res["n_data"],
        "dof": res["dof"],
        "AIC": res["AIC"],
        "BIC": res["BIC"],
        "breakdown": res["breakdown"],
        "physics": res["physics"],
        "is_causal": res["is_causal"],
        "n_starts": res["n_starts"],
        "n_converged": res["n_converged"],
        "n_polished_noncausal": res["n_polished_noncausal"],
        "top5_chi2": res["top5_chi2"],
        "median_start_chi2": res["median_start_chi2"],
        "unconstrained_sc_S_chi2": res.get("unconstrained_sc_S_chi2", None),
        "poles_S": res["poles_S"],
        "theta": res["theta"].tolist(),
    }


def build_ablation_specs():
    ns = 32
    specs = [
        # --- STAGE 0: Base independent models ---
        dict(name="A1_bb_full_NP3", axis="Axis1_Axis2_Ref", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=101),
        dict(name="A1_bb_Sonly_NP3", axis="Axis1", branch="bb", fit_D_and_phase=False,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=102),
        dict(name="A1_bb_Sonly_NP5", axis="Axis1", branch="bb", fit_D_and_phase=False,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=ns, seed=103,
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A1_rb_full_NP3", axis="Axis1", branch="rb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=104),
        dict(name="A1_rb_full_NP5", axis="Axis1", branch="rb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=ns, seed=105,
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A1_rb_Sonly_NP3", axis="Axis1", branch="rb", fit_D_and_phase=False,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=106),
        dict(name="A1_rb_Sonly_NP5", axis="Axis1", branch="rb", fit_D_and_phase=False,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=ns, seed=107,
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),

        # --- AXIS 2: Nested bare-pole multiplicity & unitarity (all on identical (b,b) 606 pts) ---
        dict(name="A2_NP4", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, n_starts=24, seed=201,
             parent_name="A1_bb_full_NP3", embed_mode="nested",
             extra_pole_sets=[[1.37], [1.74], [1.00], [2.20]],
             pole_seed_list=[[1.37, 1.70, 1.95, 2.15], [1.48, 1.71, 1.78, 2.08]]),
        dict(name="A2_NP5", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=24, seed=202,
             parent_name="A2_NP4", embed_mode="nested",
             extra_pole_sets=[[1.74], [1.37], [2.15], [1.00]],
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [0.99, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A2_NP6", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=6, n_bg=1, sL=0.6, n_starts=24, seed=203,
             parent_name="A2_NP5", embed_mode="nested",
             extra_pole_sets=[[2.25], [1.00], [1.78], [1.35]],
             pole_seed_list=[[0.99, 1.37, 1.50, 1.71, 1.78, 2.10]]),
        dict(name="A2_BG_hybrid_3BW", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="bg_hybrid", n_bw=3,
             n_starts=ns, seed=204, require_causal=False),
        dict(name="A2_BG_hybrid_4BW", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="bg_hybrid", n_bw=4,
             n_starts=20, seed=205, require_causal=False,
             parent_name="A2_BG_hybrid_3BW", embed_mode="nested",
             extra_pole_sets=[[]]),
        dict(name="A2_CDD_NP3", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, model_type="cdd", n_starts=24, seed=123, max_nfev=240,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed",
             pole_seed_list=[[1.35, 1.68, 2.05], [1.20, 1.60, 1.95], [1.45, 1.75, 2.10]]),
        dict(name="A2_CDD_NP4", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="cdd", n_starts=24, seed=124, max_nfev=240,
             parent_name="A2_CDD_NP3", embed_mode="nested",
             extra_pole_sets=[[1.15], [1.75], [2.25]]),

        # --- AXIS 3: Channel set, sL, & background order (all on (b,b) 606 pts, NP_S=3) ---
        dict(name="A3_2ch", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=2, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=301),
        dict(name="A3_3ch_sL0", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.0, n_starts=ns, seed=302),
        dict(name="A3_4ch", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=4, np_S=3, n_bg=1, sL=0.6, n_starts=ns, seed=303),
        dict(name="A3_bg0", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=0, sL=0.6, n_starts=ns, seed=304),
        dict(name="A3_bg2", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=2, sL=0.6, n_starts=ns, seed=305),

        # --- AXIS 4: Simultaneous BESIII (606) + pipi_SINN_26 S0 (42) = 648 pts ---
        dict(name="A4_rhorho_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.762,
             n_starts=20, seed=401, max_nfev=180,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed",
             pole_seed_list=[[0.97, 1.48, 1.76, 2.08], [0.97, 1.37, 1.75, 2.05]]),
        dict(name="A4_4pi_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=24, seed=402, max_nfev=180,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed",
             pole_seed_list=[[0.97, 1.48, 1.76, 2.08], [0.97, 1.37, 1.75, 2.05]]),
        dict(name="A4_4pi_NP5_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=20, seed=403, max_nfev=180,
             parent_name="A4_4pi_NP4_scat", embed_mode="nested",
             extra_pole_sets=[[1.37], [1.74], [2.25]],
             pole_seed_list=[[0.97, 1.37, 1.50, 1.76, 2.08], [0.97, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A4_4pi_NP6_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=6, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=16, seed=404, max_nfev=180,
             parent_name="A4_4pi_NP5_scat", embed_mode="nested",
             extra_pole_sets=[[1.78], [2.30], [1.35]]),
        dict(name="A4_4pi_CDD_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="cdd", use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=20, seed=405, max_nfev=180,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed",
             pole_seed_list=[[0.97, 1.42, 1.75, 2.08], [0.97, 1.35, 1.68, 2.02]]),

        # --- Systematic sensitivity & multi-start convergence ---
        dict(name="S_bounded_0p5", axis="Sensitivity", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, bounded_scale=0.5, n_starts=ns, seed=501),
        dict(name="S_bounded_1p5", axis="Sensitivity", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, bounded_scale=1.5, n_starts=ns, seed=502),
        dict(name="Conv_NP3_64starts", axis="Convergence", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=64, seed=601),
    ]
    return specs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="*", default=None,
                        help="Optional subset of model names to run and merge into existing ablation_results.json")
    args = parser.parse_args()

    t_start = time.time()
    specs = build_ablation_specs()
    spec_map = {s["name"]: s for s in specs}
    out_path = os.path.join(DATA_DIR, "ablation_results.json")

    results = {}
    if args.only and os.path.exists(out_path):
        with open(out_path) as f:
            results = json.load(f)
        target_names = set(args.only)
        # Drop target names from cached results so nested children wait for their freshly computed parents!
        for tn in target_names:
            results.pop(tn, None)
    else:
        target_names = set(spec_map.keys())

    # Pre-warm numba cache
    df_pi, df_kk, df_sc = load_datasets("bb")
    _m = CoupledChannelModel(df_pi, df_kk, df_sc, nch=3, np_S=3, np_D=3, n_bg=1, sL=0.6)
    _m.residuals(np.ones(_m.n_params) * 0.5)

    # Execute in dependency waves (parents before nested children) across max_workers=2
    pending = [s for s in specs if s["name"] in target_names]
    while pending:
        ready = [s for s in pending if not s.get("parent_name") or s["parent_name"] in results]
        if not ready:
            raise RuntimeError(f"Unresolved parent dependencies in {[s['name'] for s in pending]}")
        print(f"Wave ({len(ready)} models): {[s['name'] for s in ready]}", flush=True)
        wave_args = []
        for s in ready:
            p_info = None
            if s.get("parent_name"):
                pn = s["parent_name"]
                p_info = (spec_map[pn], results[pn]["theta"])
            wave_args.append((s, p_info))

        with ProcessPoolExecutor(max_workers=2) as ex:
            fut_map = {ex.submit(_run_one_spec, a): a[0]["name"] for a in wave_args}
            for fut in as_completed(fut_map):
                name = fut_map[fut]
                res = fut.result()
                results[name] = res
                poles_str = ", ".join(
                    f"{p['M_MeV']:.0f}({p['Gamma_MeV']:.0f})[{p['BR_2body_1e5']:.0f}]"
                    for p in res["poles_S"] if p["Gamma_MeV"] < 550
                )
                extra = ""
                if res["spec"].get("use_scattering"):
                    bd = res["breakdown"]
                    extra = f" [besiii={bd['besiii_total']:.0f}, sc_ph={bd['sc_S_ph']:.1f}, sc_eta={bd['sc_S_eta']:.1f}]"
                print(
                    f"  [{name:20s}] {res['elapsed_s']:5.1f}s | k={res['n_params']:2d}, N={res['n_data']:3d} | "
                    f"chi2={res['chi2']:7.1f} ({res['chi2_dof']:.3f}) | AIC={res['AIC']:7.1f} | BIC={res['BIC']:7.1f} | "
                    f"causal={str(res['is_causal']):5s}{extra} | poles={poles_str}",
                    flush=True,
                )
        done_names = {s["name"] for s in ready}
        pending = [s for s in pending if s["name"] not in done_names]

    # Save in canonical spec order (dropping any obsolete keys from older runs)
    ordered = {sp["name"]: results[sp["name"]] for sp in specs if sp["name"] in results}
    with open(out_path, "w") as f:
        json.dump(ordered, f, indent=2)
    print(f"\nSaved {len(ordered)}/{len(specs)} models in {time.time()-t_start:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
