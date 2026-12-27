"""Ultra-fast final uniform lmax=6505 verification for PC-014142 (~2.5 min on 4 cores)."""

from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
if (ROOT / "submission" / "PC-003797").is_dir():
    sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from ede_stageB_opt import SPECS, build_pars
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2
from verify_and_summarize import EDE_REF, K_SUPP, LOGT_GRID, Z_SUPP, fast_kids_eval


def _run_one_boost(args):
    lt, k_arr, z_arr = args
    os.environ["OMP_NUM_THREADS"] = "1"
    p = dict(EDE_REF)
    p.update({"output": "mPk", "lensing": "no", "non linear": "hmcode", "P_k_max_1/Mpc": 20.0, "z_max_pk": 6.0})
    p.pop("l_max_scalars", None)
    if lt is None:
        p["hmcode_version"] = "2020"
        p.pop("log10T_heat_hmcode", None)
    else:
        p["hmcode_version"] = "2020_baryonic_feedback"
        p["log10T_heat_hmcode"] = float(lt)
    c = Class(); c.set(p); c.compute()
    pk = np.array([[float(c.pk(float(k), float(z))) for k in k_arr] for z in z_arr])
    c.struct_cleanup(); c.empty()
    return lt, pk


def _worker(args):
    e, kb, boosts, lcdm_pk_supp, lcdm_nl_over_lin, k_ref_r = args
    os.environ["OMP_NUM_THREADS"] = "1"
    t0 = time.time()
    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    tag, model, vec = e["tag"], e["model"], np.array(e["vec"], dtype=float)
    c = Class(); c.set(build_pars(model, vec, lmax=6505, high_prec=False)); c.compute()
    comp = suite.evaluate_components(c, lmax=6505, profile_cal=True)
    c2_pactl = float(comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"])
    c2_spt = float(comp["spt_d1"] + comp["prior_spt"])
    c2_desi = float(suite.desi_dr2.chi2(c))
    c2_pp = float(suite.pp.chi2(c))
    c2_pps = float(suite.pps.chi2(c))
    h = float(c.h()); Om = float(c.Omega_m()); s8 = float(c.sigma8())
    S8 = float(s8 * (Om / 0.3) ** 0.5); rs = float(c.rs_drag())
    c2_des_g = float(s8_prior_chi2(S8, "DES_Y6"))
    c2_kids_g = float(s8_prior_chi2(S8, "KiDS_Legacy"))

    bg = c.get_background()
    z_bg = bg["z"][::-1]; chi_bg = bg["comov. dist."][::-1]; H_bg = bg["H [1/Mpc]"][::-1]
    z = kl.z_int
    chi = np.interp(z, z_bg, chi_bg); H_z = np.interp(z, z_bg, H_bg)
    dchi = np.empty_like(chi)
    dchi[0] = 0.5 * (chi[1] - chi[0]); dchi[-1] = 0.5 * (chi[-1] - chi[-2]); dchi[1:-1] = 0.5 * (chi[2:] - chi[:-2])
    H0_Mpc = h / 299792.458 * 100.0
    p0_ref = float(c.pk_lin(0.01, 0.0))
    D_z = np.array([np.sqrt(max(float(c.pk_lin(0.01, float(zz))), 1e-30) / p0_ref) for zz in z])
    pk_dmo = np.array([[float(c.pk(float(k), float(zz))) for k in kb] for zz in z])
    pk_lin = np.array([[float(c.pk_lin(float(k), float(zz))) for k in kb] for zz in z])

    c2_dmo, a_dmo, pulls_dmo = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_dmo, want_pulls=True)
    best_bf = (1e9, 7.8, 0.0)
    for lt, bmat in boosts.items():
        cb, ab, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_dmo * bmat)
        if cb < best_bf[0]:
            best_bf = (cb, float(lt), ab)
    c2_bf, logT_bf, a_bf = best_bf
    pk_bf = pk_dmo * boosts[logT_bf]
    _, _, pulls_bf = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, want_pulls=True)

    ln_kr = np.log(k_ref_r); ln_kb = np.log(kb)
    nl_lin_interp = np.array([np.exp(np.interp(ln_kb, ln_kr, np.log(np.maximum(lcdm_nl_over_lin[iz], 1e-40)))) for iz in range(len(z))])
    c2_rat, a_rat, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_lin * nl_lin_interp)
    c2_lin, a_lin, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_lin)

    L = kl.nz_chol[0]
    def obj_dz(u):
        if np.any(np.abs(u) > 4.0): return 1e12
        cb, _, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, dz=L @ u)
        return cb + float(u @ u)
    res_dz = minimize(obj_dz, np.zeros(6), method="Powell", options={"xtol": 0.05, "ftol": 0.02, "maxiter": 3, "maxfev": 80})
    dz_cand = L @ res_dz.x
    c_dz, a_dz, _ = fast_kids_eval(kl, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf, dz=dz_cand)
    c2_dz_prior = float(kl.dz_prior_chi2(dz_cand))
    c2_bf_dz = float(c_dz + c2_dz_prior)
    if c2_bf_dz >= c2_bf:
        c2_bf_dz, a_dz, dz_cand, c2_dz_prior = float(c2_bf), float(a_bf), np.zeros(6), 0.0

    # 12k Bessel check on same z grid (fast, zero extra CLASS calls!)
    kl12 = KiDSLegacyXiPM(n_ell=150, n_ell_fine=12000, n_z_int=88)
    c2_dmo_12, _, _ = fast_kids_eval(kl12, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_dmo)
    c2_bf_12, _, _ = fast_kids_eval(kl12, chi, H_z, dchi, H0_Mpc, Om, D_z, kb, pk_bf)

    supp_vs_lcdm = {
        f"z={zz:.1f}": [round(float(c.pk_lin(float(kh * h), float(zz)) / lcdm_pk_supp[iz, ik]), 4) for ik, kh in enumerate(K_SUPP)]
        for iz, zz in enumerate(Z_SUPP)
    }
    supp_vs_G0zero = None
    if model == "EDE_IDM":
        vec0 = vec.copy(); vec0[SPECS[model][0].index("log10_G0")] = -30.0
        p0 = build_pars(model, vec0, lmax=6505, high_prec=False)
        p0["Gamma_0_nadm"] = 0.0; p0.pop("l_max_scalars", None); p0["output"] = "mPk"; p0["lensing"] = "no"
        c0 = Class(); c0.set(p0); c0.compute()
        supp_vs_G0zero = {
            f"z={zz:.1f}": [round(float(c.pk_lin(float(kh * h), float(zz)) / c0.pk_lin(float(kh * c0.h()), float(zz))), 4) for kh in K_SUPP]
            for zz in Z_SUPP
        }
        c0.struct_cleanup(); c0.empty()

    c.struct_cleanup(); c.empty()
    tot_bf = c2_pactl + c2_desi + c2_pps + c2_bf
    return {
        "tag": tag, "model": model, "dataset_opt": e["dataset"], "k_params": len(SPECS[model][0]),
        "params": {k: float(v) for k, v in zip(SPECS[model][0], vec)},
        "H0": round(h * 100.0, 3), "Om": round(Om, 5), "s8": round(s8, 5), "S8": round(S8, 5), "rs_drag": round(rs, 4),
        "c2_pactl": round(c2_pactl, 3), "c2_spt": round(c2_spt, 3),
        "c2_desi": round(c2_desi, 3), "c2_pp": round(c2_pp, 3), "c2_pps": round(c2_pps, 3),
        "c2_kids_dmo": round(c2_dmo, 3), "a_dmo": round(a_dmo, 4), "c2_kids_dmo_12k": round(c2_dmo_12, 3),
        "c2_kids_bf": round(c2_bf, 3), "logT_bf": logT_bf, "a_bf": round(a_bf, 4), "c2_kids_bf_12k": round(c2_bf_12, 3),
        "c2_kids_bf_dz": round(c2_bf_dz, 3), "a_bf_dz": round(a_dz, 4), "dz_prior_chi2": round(c2_dz_prior, 3),
        "dz_best": [round(float(x), 5) for x in dz_cand],
        "c2_kids_rat": round(c2_rat, 3), "a_rat": round(a_rat, 4),
        "c2_kids_lin": round(c2_lin, 3), "a_lin": round(a_lin, 4),
        "c2_des_g": round(c2_des_g, 3), "c2_kids_g": round(c2_kids_g, 3),
        "tot_pp_base": round(c2_pactl + c2_desi + c2_pp, 3),
        "tot_pps_kids_bf": round(tot_bf, 3),
        "tot_pps_kids_dmo": round(c2_pactl + c2_desi + c2_pps + c2_dmo, 3),
        "tot_spa_pps_kids_bf": round(tot_bf + c2_spt, 3),
        "tot_pps_desy6": round(c2_pactl + c2_desi + c2_pps + c2_des_g, 3),
        "H0_tension_sigma": round((h * 100.0 - 73.04) / 1.04, 2),
        "S8_DESY6_sigma": round((S8 - 0.789) / 0.012, 2),
        "cal": {k: round(float(comp[k]), 4) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "spt_d1", "prior_spt", "A_planck", "A_act", "P_act") if k in comp},
        "auto_pulls_dmo": pulls_dmo, "auto_pulls_bf": pulls_bf,
        "k_supp_hMpc": K_SUPP.tolist(), "supp_vs_lcdm": supp_vs_lcdm, "supp_vs_G0zero": supp_vs_G0zero,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t0 = time.time()
    os.environ["OMP_NUM_THREADS"] = "1"
    kl0 = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    kb = np.geomspace(1e-4, 20.0, 130)
    z_arr = kl0.z_int

    print("Step 1: Computing HMCode2020 baryonic boost grid ONCE across 4 cores...", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        b_res = dict(ex.map(_run_one_boost, [(None, kb, z_arr)] + [(lt, kb, z_arr) for lt in LOGT_GRID]))
    pk0 = b_res[None]
    boosts = {float(lt): b_res[lt] / np.maximum(pk0, 1e-40) for lt in LOGT_GRID}
    print(f"  Boost grid ready in {time.time()-t0:.1f}s", flush=True)

    stageb_dir = HERE / "stageB"
    entries = []
    for stem in ("LCDM_BASE", "EDE_PPS_KIDS", "EDE_IDM_PPS_KIDS", "EDE_IDM_PPS_DESY6"):
        d = json.loads((stageb_dir / f"{stem}.json").read_text())
        names = SPECS[d["model"]][0]
        entries.append({"tag": stem, "model": d["model"], "dataset": d.get("dataset", ""), "vec": [float(d["params"][k]) for k in names]})
    lb = json.loads((stageb_dir / "LCDM_BASE.json").read_text())["params"]
    entries.append({"tag": "LCDM_h682", "model": "LCDM", "dataset": "BASE_PPS_KIDS_CHECK",
                    "vec": [lb["omega_b"] + 0.00005, lb["omega_cdm"] - 0.0008, 0.6820, lb["ln10As"] - 0.002, lb["n_s"] + 0.002, lb["tau_reio"]]})
    ep = json.loads((stageb_dir / "EDE_PPS_KIDS.json").read_text())["params"]
    for label, lg0 in [("EDE_IDM_atEDE_G3e8", float(np.log10(3e-8))), ("EDE_IDM_atEDE_G6e8", float(np.log10(6e-8))), ("EDE_IDM_atEDE_G1e7", -7.0)]:
        entries.append({"tag": label, "model": "EDE_IDM", "dataset": "MATCHED_AT_EDE_OPT",
                        "vec": [ep["omega_b"], ep["omega_cdm"], ep["h"], ep["ln10As"], ep["n_s"], ep["tau_reio"], ep["f_ede"], ep["log10_ac"], ep["theta_i"], 0.05, lg0]})

    # LCDM reference pk_lin & nl/lin
    c_ref = Class(); c_ref.set(build_pars("LCDM", np.array(entries[0]["vec"]), lmax=6505, high_prec=False)); c_ref.compute()
    lh = float(c_ref.h())
    lcdm_pk_supp = np.array([[float(c_ref.pk_lin(float(kh * lh), float(zz))) for kh in K_SUPP] for zz in Z_SUPP])
    lcdm_nl_over_lin = np.array([[float(c_ref.pk(float(k), float(zz))) / max(float(c_ref.pk_lin(float(k), float(zz))), 1e-40) for k in kb] for zz in z_arr])
    c_ref.struct_cleanup(); c_ref.empty()
    print(f"Step 2: Verifying {len(entries)} models across 4 cores (elapsed {time.time()-t0:.1f}s)...", flush=True)

    results = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker, (e, kb, boosts, lcdm_pk_supp, lcdm_nl_over_lin, kb)) for e in entries]
        for f in as_completed(futs):
            r = f.result()
            results[r["tag"]] = r
            print(
                f"[{r['tag']:19s}] ({r['elapsed_s']:5.1f}s) H0={r['H0']:6.2f} S8={r['S8']:.4f} rs={r['rs_drag']:6.2f} | "
                f"PACL={r['c2_pactl']:6.2f} SPT={r['c2_spt']:6.2f} DESI={r['c2_desi']:5.2f} PPS={r['c2_pps']:7.2f} | "
                f"dmo={r['c2_kids_dmo']:6.2f} bf={r['c2_kids_bf']:6.2f}(T={r['logT_bf']},dz={r['c2_kids_bf_dz']:.2f},12k={r['c2_kids_bf_12k']:.2f}) rat={r['c2_kids_rat']:6.2f} | "
                f"TOT_bf={r['tot_pps_kids_bf']:7.2f} DESg={r['c2_des_g']:5.2f} TOT_DY6={r['tot_pps_desy6']:7.2f}",
                flush=True,
            )

    out = {"elapsed_s": round(time.time() - t0, 1), "models": results}
    out_path = HERE / "final_verified.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE: Wrote {out_path} in {out['elapsed_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
