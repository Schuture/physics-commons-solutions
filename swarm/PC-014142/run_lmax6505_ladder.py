"""Exact l_max_scalars=6505 apples-to-apples ablation & residual check for PC-014142.

Re-evaluates LCDM_BASE + fixed-EDE comparison ladder (EDE, EDE+NADM N=0.05,
EDE+mnu, EDE+dcdm) at FULL l_max_scalars=6505, SPT-3G D1, KiDS-Legacy DR5 357-pt
xi_pm across ALL 3 nonlinear prescriptions (HMCode2020 DMO, exact baryonic-boost
HMCode2020 profiled over log10T_AGN in {7.3, 7.6, 7.8, 8.0, 8.3}, AND linear-ratio
P_nl^LCDM * P_lin^model/P_lin^LCDM!), plus per-bin xi_pm pulls (bins 1-6) and
linear P(k,z)/P_EDE(k,z) suppression curves at z = 0, 0.3, 0.7, 1.2, 2.0.
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / ".tmp").is_dir():
    ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if (ROOT / ".tmp" / "pc003797").is_dir():
    sys.path.insert(0, str(ROOT / ".tmp" / "pc003797"))
if (ROOT / "submission" / "PC-003797").is_dir():
    sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid, kids_chi2_with_boost
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2


def main():
    t0 = time.time()
    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=120, n_ell_fine=6000)
    kl12 = KiDSLegacyXiPM(n_ell=160, n_ell_fine=12000)

    lcdm_best = json.loads((HERE / "stageB" / "LCDM_BASE.json").read_text())["params"]
    ede_base = {
        "omega_b": 0.02265, "h": 0.718, "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.988, "tau_reio": 0.060,
        "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
        "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.11,
        "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
        "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
        "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
        "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
    }
    ede_boost_ref = dict(ede_base); ede_boost_ref["omega_cdm"] = 0.131
    k_b, z_b, boosts = compute_baryon_boost_grid(kl, ede_boost_ref, logT_grid=(7.3, 7.6, 7.8, 8.0, 8.3))

    # Build EDE-only linear & nonlinear reference for 'ratio' prescription
    p_er = dict(ede_boost_ref)
    p_er.update({"output": "mPk", "lensing": "no", "non linear": "hmcode", "hmcode_version": "2020", "P_k_max_1/Mpc": 20.0, "z_max_pk": 6.0})
    cer = Class(); cer.set(p_er); cer.compute()
    ede_nl_over_lin = np.array([[cer.pk(float(k), float(z)) / cer.pk_lin(float(k), float(z)) for k in k_b] for z in z_b])
    k_pk = np.array([0.01, 0.05, 0.1, 0.3, 0.5, 1.0, 2.0, 5.0])
    z_pk = [0.0, 0.3, 0.7, 1.2, 2.0]
    pk_ede_lin = {z: np.array([cer.pk_lin(float(k), z) for k in k_pk]) for z in z_pk}
    cer.struct_cleanup(); cer.empty()

    # Exact models at l_max_scalars=6505 (including N_idr-only Gamma_0=0 control)
    configs = [
        ("LCDM_opt", {**lcdm_best, "A_s": float(np.exp(lcdm_best["ln10As"]) * 1e-10), "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611}),
        ("EDE_base", {**ede_base, "omega_cdm": 0.131}),
        ("EDE+DR_N0.05_G0", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 0.0, "idr_nature": "fluid"}),
        ("EDE+NADM_N0.05_G1e-8", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 1e-8, "idr_nature": "fluid"}),
        ("EDE+NADM_N0.05_G3e-8", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 3e-8, "idr_nature": "fluid"}),
        ("EDE+NADM_N0.05_G6e-8", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 6e-8, "idr_nature": "fluid"}),
        ("EDE+NADM_N0.05_G1e-7", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 1e-7, "idr_nature": "fluid"}),
        ("EDE+NADM_N0.05_G2e-7", {**ede_base, "omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": 0.05, "Gamma_0_nadm": 2e-7, "idr_nature": "fluid"}),
        ("EDE+mnu_0.15", {**ede_base, "omega_cdm": 0.131, "m_ncdm": 0.15}),
        ("EDE+mnu_0.25", {**ede_base, "omega_cdm": 0.131, "m_ncdm": 0.25}),
        ("EDE+dcdm_G2.0", {**ede_base, "omega_cdm": 0.0, "omega_ini_dcdm": 0.131, "Gamma_dcdm": 2.0}),
        ("EDE+dcdm_G5.0", {**ede_base, "omega_cdm": 0.0, "omega_ini_dcdm": 0.131, "Gamma_dcdm": 5.0}),
        ("EDE+dcdm_G10.0", {**ede_base, "omega_cdm": 0.0, "omega_ini_dcdm": 0.131, "Gamma_dcdm": 10.0}),
    ]
    rows = []
    for name, p in configs:
        p = {k: v for k, v in p.items() if k != "ln10As"}
        p.update({"output": "tCl,pCl,lCl,mPk", "lensing": "yes", "l_max_scalars": 6505, "P_k_max_1/Mpc": 20.0, "z_max_pk": 6.0, "non linear": "hmcode", "hmcode_version": "2020"})
        t1 = time.time()
        c = Class(); c.set(p); c.compute()
        comp = suite.evaluate_components(c, lmax=6505, profile_cal=True)
        c2_pactl = comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"]
        c2_spt = comp["spt_d1"] + comp["prior_spt"]
        c2_desi = comp["desi_dr2"]; c2_pp = comp["pantheon_plus"]; c2_pps = comp["pantheon_plus_shoes"]
        c2_dmo, a_dmo, _ = kl.chi2_profile_aia(c, pk_mode="nonlinear")
        c2_rat, a_rat, _ = kl.chi2_profile_aia(c, pk_mode="ratio", pk_ref_ratio=(k_b, z_b, ede_nl_over_lin))
        c2_lin, a_lin, _ = kl.chi2_profile_aia(c, pk_mode="linear")
        best_bf = (1e9, 7.8, 0.0, None)
        for lt, bmat in boosts.items():
            cb, ab, xi = kids_chi2_with_boost(kl, c, k_b, z_b, bmat)
            if cb < best_bf[0]:
                best_bf = (cb, lt, ab, xi)
        # Also evaluate exact canonical logT=7.8 pulls per auto bin (1,1)...(6,6)
        c2_78, a_78, xi_78 = kids_chi2_with_boost(kl, c, k_b, z_b, boosts[7.8])
        sig = np.sqrt(np.diag(kl.cov))
        pull = (kl.data_vec - xi_78) / sig
        auto_pulls = {}
        for b in range(1, 7):
            mp = (kl.bin1_p[kl.mask_p] == b) & (kl.bin2_p[kl.mask_p] == b)
            mm = (kl.bin1_m[kl.mask_m] == b) & (kl.bin2_m[kl.mask_m] == b)
            auto_pulls[f"bin{b}_p"] = round(float(np.mean(pull[kl._is_plus][mp])), 3)
            auto_pulls[f"bin{b}_m"] = round(float(np.mean(pull[~kl._is_plus][mm])), 3)
        # Check n_ell_fine=12000 on first three & key N=0.05 G=6e-8
        c2_dmo_12k = None
        if name in ("LCDM_opt", "EDE_base", "EDE+DR_N0.05_G0", "EDE+NADM_N0.05_G6e-8"):
            c2_dmo_12k, _, _ = kl12.chi2_profile_aia(c, pk_mode="nonlinear")
        pk_sup = {f"z={z}": [round(float(c.pk_lin(float(k), z) / pk_ede_lin[z][ik]), 4) for ik, k in enumerate(k_pk)] for z in z_pk}
        s8 = float(c.sigma8()); Om = float(c.Omega_m()); S8 = float(s8 * (Om / 0.3) ** 0.5)
        c.struct_cleanup(); c.empty()
        row = dict(
            name=name, dt_s=round(time.time() - t1, 1), h=round(p["h"], 4), Om=round(Om, 4), s8=round(s8, 4), S8=round(S8, 4),
            c2_pactl=round(c2_pactl, 2), c2_act=round(comp["act_dr6"], 2), c2_plik=round(comp["plik_cut"], 2),
            c2_lens=round(comp["lensing"], 2), c2_spt=round(c2_spt, 2), c2_desi=round(c2_desi, 2),
            c2_pp=round(c2_pp, 2), c2_pps=round(c2_pps, 2),
            c2_kids_dmo=round(c2_dmo, 2), c2_kids_dmo_12k=round(c2_dmo_12k, 2) if c2_dmo_12k else None,
            c2_kids_bf=round(best_bf[0], 2), logT_bf=best_bf[1], a_bf=round(best_bf[2], 2),
            c2_kids_78=round(c2_78, 2), c2_kids_rat=round(c2_rat, 2), c2_kids_lin=round(c2_lin, 2),
            c2_des_g=round(s8_prior_chi2(S8, "DES_Y6"), 2), c2_kids_g=round(s8_prior_chi2(S8, "KiDS_Legacy"), 2),
            auto_pulls_78=auto_pulls, k_pk=k_pk.tolist(), pk_over_ede=pk_sup,
        )
        rows.append(row)
        print(f"  [{name:22s}] ({row['dt_s']:4.1f}s) S8={S8:.4f} | PACL={c2_pactl:6.2f}(ACT={comp['act_dr6']:5.1f}) SPT={c2_spt:5.1f} DESI={c2_desi:4.1f} PPS={c2_pps:6.1f} | dmo={c2_dmo:5.1f} bf={best_bf[0]:5.1f}(T={best_bf[1]}) rat={c2_rat:5.1f} | DESg={row['c2_des_g']:4.1f} | p1/p6={auto_pulls['bin1_p']:+.2f}/{auto_pulls['bin6_p']:+.2f}", flush=True)
    out = HERE / "ladder_lmax6505.json"
    out.write_text(json.dumps(dict(runtime_s=round(time.time() - t0, 1), rows=rows), indent=2))
    print(f"Saved {out} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
