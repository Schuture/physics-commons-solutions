#!/usr/bin/env python3
"""
Generate compiled hadronic interaction model baselines for p-Air collisions at
E_0 = 10^18.7 eV (sqrt(s_NN) ~ 97.0 TeV) using chromo 0.11.0.

Reproduces Pierre Auger Collaboration arXiv:2607.22323 Table I across all 6 main
models (EposLHCR, EposLHC, QGSJetIII, QGSJetII04, Sibyll23e, Sibyll23d) plus
Sibyll23eStarMixed (muon-enhanced rho0/baryon model, arXiv:2404.02636), performs
event-by-event verification of Theorem 1 bounds, computes diffractive vs.
nondiffractive decompositions, tracks N-convergence checkpoints, and saves compact
event banks for exact energy-conserving deformation analysis.

Usage:
  python3 generate_baselines.py --model Sibyll23d --nev 100000 --bank-nev 15000 --seed 101
"""
import argparse
import json
import os
import time
import numpy as np
import chromo

from analytic_bounds import zeta_min_exact, zeta_max_exact

E0_GEV = 10.0 ** (18.7 - 9.0)  # 10^18.7 eV = 5.011872336e9 GeV
EM_PIDS = np.array([22, 11, -11, 111, 221], dtype=np.int64)
NU_PIDS = np.array([12, -12, 14, -14, 16, -16], dtype=np.int64)
BARYON_PIDS = np.array([2212, -2212, 2112, -2112, 3122, -3122, 3222, 3212, 3112, 3312, 3322], dtype=np.int64)

MODEL_MAP = {
    "EposLHCR": chromo.models.EposLHCR,
    "EposLHC": chromo.models.EposLHC,
    "QGSJetIII": chromo.models.QGSJetIII,
    "QGSJetII04": chromo.models.QGSJetII04,
    "Sibyll23e": chromo.models.Sibyll23e,
    "Sibyll23d": chromo.models.Sibyll23d,
    "Sibyll23eStarMixed": chromo.models.Sibyll23eStarMixed,
}

# Auger 2607.22323 Table I (and 4-digit alpha_had from Fig. 13)
AUGER_TABLE1 = {
    "EposLHCR":   {"ln_km": -6.53, "ln_k": -1.27, "a_had": 0.8108, "z_had": 1.86, "z_EM": 0.64, "Xmax": 807.27, "ln_Nmu": 16.7068},
    "EposLHC":    {"ln_km": -6.94, "ln_k": -1.44, "a_had": 0.7928, "z_had": 2.01, "z_EM": 0.70, "Xmax": 789.69, "ln_Nmu": 16.5577},
    "QGSJetIII":  {"ln_km": -7.11, "ln_k": -1.56, "a_had": 0.7900, "z_had": 2.15, "z_EM": 0.78, "Xmax": 787.11, "ln_Nmu": 16.4865},
    "QGSJetII04": {"ln_km": -7.31, "ln_k": -1.69, "a_had": 0.7866, "z_had": 2.25, "z_EM": 0.85, "Xmax": 775.32, "ln_Nmu": 16.4828},
    "Sibyll23e":  {"ln_km": -6.69, "ln_k": -1.16, "a_had": 0.8144, "z_had": 1.78, "z_EM": 0.61, "Xmax": 800.07, "ln_Nmu": 16.5332},
    "Sibyll23d":  {"ln_km": -6.73, "ln_k": -1.15, "a_had": 0.8146, "z_had": 1.77, "z_EM": 0.61, "Xmax": 799.45, "ln_Nmu": 16.5522},
}


def compute_stats(arr_dict, mask=None):
    """Mean and standard error for all 5 Auger variables + auxiliary quantities."""
    out = {}
    if mask is not None:
        n = int(np.sum(mask))
        out["n"] = n
        out["frac"] = float(n / len(mask))
        if n == 0:
            return out
        sel = lambda a: a[mask]
    else:
        n = len(arr_dict["a_had"])
        out["n"] = n
        out["frac"] = 1.0
        sel = lambda a: a

    for k in ["ln_km", "ln_k", "a_had", "z_had", "z_EM", "eta_had", "eta_EM", "kel", "m_tot", "m_had", "m_EM", "alpha1", "xi_est"]:
        v = sel(arr_dict[k])
        out[k] = float(np.mean(v))
        out[k + "_se"] = float(np.std(v, ddof=1) / np.sqrt(n)) if n > 1 else 0.0
    return out


def run_model(model_name: str, nev: int, bank_nev: int, seed: int, out_dir: str, bank_dir: str, pi0_stable: bool = True):
    t0 = time.time()
    air = chromo.util.CompositeTarget([("N", 0.78), ("O", 0.22)])
    kin = chromo.kinematics.FixedTarget(E0_GEV, "proton", air)
    cls = MODEL_MAP[model_name]
    gen = cls(kin, seed=seed)
    # Seed chromo's Pythia8DecayHandler (used by QGSJet) deterministically when active
    if hasattr(gen, "_activate_decay_handler") and getattr(gen, "_decay_handler", None) is not None:
        try:
            gen._activate_decay_handler(on=False)
            gen._activate_decay_handler(on=True, seed=seed)
        except Exception as e:
            print(f"[{model_name}] warning seeding decay handler: {e}")
    if pi0_stable:
        try:
            gen.set_stable(111, True)  # CONEX convention: pi0 handed undecayed to EM sector
        except Exception as e:
            print(f"[{model_name}] warning set_stable(111): {e}")

    t_init = time.time() - t0
    # EPOS samples events from .inelastic (ionudi=1, CORSIKA transport sigma);
    # Sibyll & QGSJet sample particle-producing p-A events from .prod.
    order = ("inelastic", "prod", "total") if model_name.startswith("Epos") else ("prod", "inelastic", "total")
    sigma_inel = None
    try:
        cs = gen.cross_section()
        for attr in order:
            val = getattr(cs, attr, np.nan)
            if np.isfinite(val) and val > 0.0:
                sigma_inel = float(val)
                break
    except Exception:
        sigma_inel = None

    # Preallocate event-level arrays
    ln_km = np.empty(nev, dtype=np.float64)
    ln_k = np.empty(nev, dtype=np.float64)
    a_had = np.empty(nev, dtype=np.float64)
    z_had = np.empty(nev, dtype=np.float64)
    z_EM = np.empty(nev, dtype=np.float64)
    eta_had = np.empty(nev, dtype=np.float64)
    eta_EM = np.empty(nev, dtype=np.float64)
    kel_arr = np.empty(nev, dtype=np.float64)
    m_tot_arr = np.empty(nev, dtype=np.float64)
    m_had_arr = np.empty(nev, dtype=np.float64)
    m_EM_arr = np.empty(nev, dtype=np.float64)
    dgap_arr = np.empty(nev, dtype=np.float64)
    alpha1_arr = np.empty(nev, dtype=np.float64)
    lead_pid_arr = np.empty(nev, dtype=np.int64)
    sum_x_arr = np.empty(nev, dtype=np.float64)

    # Exact Theorem 1 bound audit accumulators
    max_viol_zh_lo = -1e9
    max_viol_zh_hi = -1e9
    max_viol_ze_lo = -1e9
    max_viol_ze_hi = -1e9
    max_viol_ztot_lnk = -1e9
    tightness_zh = np.empty(nev, dtype=np.float64)

    # Compact particle bank for first bank_nev events (for exact deformations)
    bank_x = []
    bank_is_em = []
    bank_eta = []
    bank_pid = []
    bank_offsets = [0]

    # Energy-sector species fractions (summed across events)
    e_pion_chg = 0.0
    e_kaon = 0.0
    e_baryon = 0.0
    e_pi0 = 0.0
    e_other_em = 0.0
    n_lead_baryon = 0
    n_lead_em = 0

    t_gen0 = time.time()
    count = 0
    for ev in gen(nev):
        fs = ev.final_state()
        pids_all = fs.pid
        en_all = fs.en
        eta_all = fs.eta

        # Exclude nuclear target fragments (|pid| >= 1e8), neutrinos, and muons
        mask = (
            (np.abs(pids_all) < 100000000)
            & (~np.isin(pids_all, NU_PIDS))
            & (np.abs(pids_all) != 13)
            & (en_all > 0.0)
        )
        pids = pids_all[mask]
        en = en_all[mask]
        eta = eta_all[mask]
        if len(en) == 0:
            continue

        x = en / E0_GEV
        sx = float(np.sum(x))
        # Use exact normalized fractions x_norm = x / sx for strict simplex bounds (sx ~ 0.9997-1.0002)
        # Keep raw x for Auger variables (check difference: < 0.03%!)
        is_em = np.isin(pids, EM_PIDS)
        is_had = ~is_em

        xh = x[is_had]
        xe = x[is_em]
        etah = eta[is_had]
        etae = eta[is_em]

        ah = float(np.sum(xh))
        ae = float(np.sum(xe))
        zh = float(-np.sum(xh * np.log(xh))) if len(xh) > 0 else 0.0
        ze = float(-np.sum(xe * np.log(xe))) if len(xe) > 0 else 0.0

        idx_lead = int(np.argmax(x))
        kel = float(x[idx_lead])
        lpid = int(pids[idx_lead])
        mt = len(x)
        mh = len(xh)
        me = len(xe)

        # Pseudorapidity energy flow (clip non-finite eta to beam rapidity ~ ln(2*E0/m_p) = 23.09)
        y_beam = np.log(2.0 * E0_GEV / 0.938272)
        etah_f = np.where(np.isfinite(etah), np.clip(etah, -5.0, y_beam), y_beam)
        etae_f = np.where(np.isfinite(etae), np.clip(etae, -5.0, y_beam), y_beam)
        eh_flow = float(np.sum(xh * etah_f)) if mh > 0 else 0.0
        ee_flow = float(np.sum(xe * etae_f)) if me > 0 else 0.0

        # Largest lab-frame pseudorapidity gap among particles with E > 0.5 GeV
        fin = np.isfinite(eta) & (en > 0.5)
        if np.sum(fin) >= 2:
            et_sorted = np.sort(eta[fin])
            dgap = float(np.max(np.diff(et_sorted)))
        else:
            dgap = 0.0

        # Muon predictor alpha1 = sum x_i^0.93 (Cazon et al. 2602.22105 Eq. 2)
        a1 = float(np.sum(xh ** 0.93)) if mh > 0 else 0.0

        ln_km[count] = np.log(kel / mt)
        ln_k[count] = np.log(kel)
        a_had[count] = ah
        z_had[count] = zh
        z_EM[count] = ze
        eta_had[count] = eh_flow
        eta_EM[count] = ee_flow
        kel_arr[count] = kel
        m_tot_arr[count] = mt
        m_had_arr[count] = mh
        m_EM_arr[count] = me
        dgap_arr[count] = dgap
        alpha1_arr[count] = a1
        lead_pid_arr[count] = lpid
        sum_x_arr[count] = sx

        # Verify exact Theorem 1 bounds on normalized x_norm = x / sx
        x_n = x / sx
        xh_n = x_n[is_had]
        xe_n = x_n[is_em]
        ah_n = float(np.sum(xh_n))
        ae_n = float(np.sum(xe_n))
        zh_n = float(-np.sum(xh_n * np.log(xh_n))) if mh > 0 else 0.0
        ze_n = float(-np.sum(xe_n * np.log(xe_n))) if me > 0 else 0.0
        kh_n = float(np.max(xh_n)) if mh > 0 else 0.0
        ke_n = float(np.max(xe_n)) if me > 0 else 0.0
        kel_n = float(np.max(x_n))

        lo_h = zeta_min_exact(ah_n, kh_n)
        hi_h = zeta_max_exact(ah_n, kh_n, mh)
        lo_e = zeta_min_exact(ae_n, ke_n)
        hi_e = zeta_max_exact(ae_n, ke_n, me)
        max_viol_zh_lo = max(max_viol_zh_lo, lo_h - zh_n)
        max_viol_zh_hi = max(max_viol_zh_hi, zh_n - hi_h)
        max_viol_ze_lo = max(max_viol_ze_lo, lo_e - ze_n)
        max_viol_ze_hi = max(max_viol_ze_hi, ze_n - hi_e)
        max_viol_ztot_lnk = max(max_viol_ztot_lnk, (-np.log(kel_n)) - (zh_n + ze_n))
        tightness_zh[count] = (zh_n - lo_h) / (hi_h - lo_h) if (hi_h - lo_h) > 1e-12 else 0.0

        # Species energy budget
        apids = np.abs(pids)
        e_pion_chg += float(np.sum(x[apids == 211]))
        e_kaon += float(np.sum(x[(apids == 321) | (apids == 130) | (apids == 310)]))
        e_baryon += float(np.sum(x[np.isin(pids, BARYON_PIDS)]))
        e_pi0 += float(np.sum(x[pids == 111]))
        e_other_em += float(np.sum(x[is_em & (pids != 111)]))
        if lpid in BARYON_PIDS:
            n_lead_baryon += 1
        if lpid in EM_PIDS:
            n_lead_em += 1

        # Save into compact particle bank (normalized so sum x = 1.0 to float64 precision)
        if count < bank_nev:
            bank_x.append(x_n.astype(np.float64))
            bank_is_em.append(is_em.astype(np.bool_))
            bank_eta.append(np.where(np.isfinite(eta), np.clip(eta, -5.0, y_beam), y_beam).astype(np.float32))
            bank_pid.append(pids.astype(np.int32))
            bank_offsets.append(bank_offsets[-1] + len(x_n))

        count += 1

    t_gen = time.time() - t_gen0

    # Trim to actual count
    sl = slice(0, count)
    ln_km, ln_k, a_had, z_had, z_EM = ln_km[sl], ln_k[sl], a_had[sl], z_had[sl], z_EM[sl]
    eta_had, eta_EM, kel_arr, m_tot_arr = eta_had[sl], eta_EM[sl], kel_arr[sl], m_tot_arr[sl]
    m_had_arr, m_EM_arr, dgap_arr, alpha1_arr = m_had_arr[sl], m_EM_arr[sl], dgap_arr[sl], alpha1_arr[sl]
    sum_x_arr, tightness_zh = sum_x_arr[sl], tightness_zh[sl]

    # Compute Cazon et al. PRD 112 (2025) 043016 (2504.08610) Eq. (16) xi estimator,
    # shifted by -0.3 * 58 = -17.4 g/cm^2 from E0=10^19 eV to E0=10^18.7 eV
    # (note: 2607.22323 Eq. (4) omits factor lambda_r=37 on the 9.6*omega term)
    valid_em = (1.0 - a_had) > 1e-6
    mean_z_over_aem = float(np.mean(z_EM[valid_em] / (1.0 - a_had[valid_em])))
    omega = -0.140 * mean_z_over_aem + 1.09
    xi_est = (917.0 - 17.4) + (73.0 - 48.0 * mean_z_over_aem) * a_had + (5.0 * mean_z_over_aem - 40.0) * z_had - 37.0 * z_EM

    data_dict = {
        "ln_km": ln_km, "ln_k": ln_k, "a_had": a_had, "z_had": z_had, "z_EM": z_EM,
        "eta_had": eta_had, "eta_EM": eta_EM, "kel": kel_arr, "m_tot": m_tot_arr,
        "m_had": m_had_arr, "m_EM": m_EM_arr, "alpha1": alpha1_arr, "xi_est": xi_est,
    }

    # Convergence checkpoints
    checkpoints = {}
    for n_cp in [1000, 3000, 10000, 30000, 100000]:
        if count >= n_cp:
            sub = {k: v[:n_cp] for k, v in data_dict.items()}
            checkpoints[str(n_cp)] = compute_stats(sub)

    # Diffractive vs nondiffractive decompositions (multiple physical cuts for robustness)
    m_td90 = kel_arr > 0.90
    m_td95 = kel_arr > 0.95
    m_diff4 = (dgap_arr > 4.0) | m_td90
    m_pd_dd4 = (dgap_arr > 4.0) & (~m_td90)
    m_nd4 = ~m_diff4

    decomp = {
        "TD_kel90": compute_stats(data_dict, m_td90),
        "TD_kel95": compute_stats(data_dict, m_td95),
        "PD_DD_gap4": compute_stats(data_dict, m_pd_dd4),
        "Diff_gap4_or_kel90": compute_stats(data_dict, m_diff4),
        "ND_gap4": compute_stats(data_dict, m_nd4),
        "Diff_gap3p5_or_kel90": compute_stats(data_dict, (dgap_arr > 3.5) | m_td90),
        "ND_gap3p5": compute_stats(data_dict, ~((dgap_arr > 3.5) | m_td90)),
        "Diff_gap5_or_kel90": compute_stats(data_dict, (dgap_arr > 5.0) | m_td90),
        "ND_gap5": compute_stats(data_dict, ~((dgap_arr > 5.0) | m_td90)),
    }

    summary = {
        "model": model_name,
        "pi0_stable": pi0_stable,
        "nev": count,
        "seed": seed,
        "init_sec": round(t_init, 3),
        "gen_sec": round(t_gen, 3),
        "rate_ev_s": round(count / max(t_gen, 1e-6), 2),
        "sigma_inel_pAir_mb": round(sigma_inel, 2) if sigma_inel is not None else None,
        "mean_sum_x": float(np.mean(sum_x_arr)),
        "omega_cazon": float(omega),
        "all": compute_stats(data_dict),
        "auger_table1_ref": AUGER_TABLE1.get(model_name),
        "checkpoints": checkpoints,
        "decomposition": decomp,
        "species_energy_fracs": {
            "pi_pm": float(e_pion_chg / count),
            "kaons": float(e_kaon / count),
            "baryons": float(e_baryon / count),
            "pi0": float(e_pi0 / count),
            "other_em": float(e_other_em / count),
            "lead_baryon_frac": float(n_lead_baryon / count),
            "lead_em_frac": float(n_lead_em / count),
        },
        "theorem1_audit": {
            "max_viol_zh_lo": float(max_viol_zh_lo),
            "max_viol_zh_hi": float(max_viol_zh_hi),
            "max_viol_ze_lo": float(max_viol_ze_lo),
            "max_viol_ze_hi": float(max_viol_ze_hi),
            "max_viol_ztot_lnk": float(max_viol_ztot_lnk),
            "all_bounds_satisfied": bool(
                max(max_viol_zh_lo, max_viol_zh_hi, max_viol_ze_lo, max_viol_ze_hi, max_viol_ztot_lnk) < 1e-11
            ),
            "mean_zh_tightness": float(np.mean(tightness_zh)),
        },
    }

    os.makedirs(out_dir, exist_ok=True)
    tag = f"{model_name}_s{seed}" + ("" if pi0_stable else "_pi0dec")
    out_json = os.path.join(out_dir, f"baseline_{tag}.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2, allow_nan=False)

    if bank_nev > 0 and len(bank_x) > 0:
        os.makedirs(bank_dir, exist_ok=True)
        bank_path = os.path.join(bank_dir, f"bank_{tag}.npz")
        n_b = len(bank_x)
        x_cat = np.concatenate(bank_x).astype(np.float32)
        em_cat = np.concatenate(bank_is_em).astype(np.bool_)
        np.savez_compressed(
            bank_path,
            x=x_cat,
            is_em=np.packbits(em_cat),
            n_part=np.array([len(x_cat)], dtype=np.int64),
            offsets=np.array(bank_offsets, dtype=np.int32),
            dgap=dgap_arr[:n_b].astype(np.float32),
            kel=kel_arr[:n_b].astype(np.float32),
        )

    a = summary["all"]
    print(
        f"[{model_name:18s}] N={count:6d} ({t_gen:5.1f}s) | "
        f"ln(k/m)={a['ln_km']:.3f}±{a['ln_km_se']:.3f} | "
        f"ln(k)={a['ln_k']:.3f}±{a['ln_k_se']:.3f} | "
        f"a_had={a['a_had']:.4f}±{a['a_had_se']:.4f} | "
        f"z_had={a['z_had']:.3f}±{a['z_had_se']:.3f} | "
        f"z_EM={a['z_EM']:.3f}±{a['z_EM_se']:.3f} | "
        f"f_diff4={decomp['Diff_gap4_or_kel90']['frac']:.3f} | "
        f"Thm1OK={summary['theorem1_audit']['all_bounds_satisfied']}"
    )
    if model_name in AUGER_TABLE1:
        r = AUGER_TABLE1[model_name]
        print(
            f"   Auger Table I     :                   | "
            f"ln(k/m)={r['ln_km']:.3f}       | "
            f"ln(k)={r['ln_k']:.3f}       | "
            f"a_had={r['a_had']:.4f}        | "
            f"z_had={r['z_had']:.3f}       | "
            f"z_EM={r['z_EM']:.3f}"
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True, choices=list(MODEL_MAP.keys()))
    ap.add_argument("--nev", type=int, default=10000)
    ap.add_argument("--bank-nev", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=101)
    ap.add_argument("--out-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "baselines"))
    ap.add_argument("--bank-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "banks"))
    ap.add_argument("--pi0-decayed", action="store_true")
    args = ap.parse_args()
    run_model(args.model, args.nev, args.bank_nev, args.seed, args.out_dir, args.bank_dir, pi0_stable=(not args.pi0_decayed))


if __name__ == "__main__":
    main()
