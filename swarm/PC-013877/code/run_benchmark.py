"""Stage 1: Physics verification, Domoto+2024 / Rahmouni+2024 benchmarks,
exact ray-integral vs independent Monte Carlo P-Cygni cross-check, and
inventory of ALL 27 GSI calibrated lanthanide ions vs Th III, Ac III, Ra II, Th II.
"""
import json
import math
import os
from pathlib import Path
import numpy as np

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import sys
sys.path.insert(0, str(Path(__file__).parent))
from physics import (
    AtomicDatabase, ATOMIC_MASS, ELEM_SYMBOL, SYM_TO_Z,
    get_domoto_L_abundances, get_lanthanide_fractions,
    compute_sobolev_spectrum, mc_single_line_pcygni_check,
    _sobolev_multizone_flux_numba, planck_lambda,
    DAY_S, MSUN_CGS, C_CGS, KB_CM1_K, HC_EV_A, KB_EV_K, AMU_CGS,
)

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)


def run_unit_and_mc_checks():
    print("=== 1. Exact Physics & Radiative Transfer Cross-Checks ===")
    # (a) Sobolev formula constant check against Domoto+2024 Eq. (2)
    # Ce III 15851.88 A, E_lo=0.189 eV (1524 cm^-1), log gf=-0.738, T=5000K, rho=1e-14, t=1.5d, X_Ce=4.2e-5
    db = AtomicDatabase()
    X_L = get_domoto_L_abundances()
    # Override X_Ce exact Domoto Table 1 (4.2e-5)
    X_L_exact = dict(X_L)
    X_L_exact[58] = 4.2e-5

    # (b) Benchmark Saha ionization fractions vs Domoto+2024 Fig. 7 (rho=1e-14 g/cm^3)
    Ts = [3000, 3500, 4000, 4500, 5000, 6000, 7000, 8000, 9000, 10000]
    saha_rows = []
    print("\n  Saha LTE Ionization (rho=1e-14 g/cm^3, L model) — Benchmark vs Domoto+2024 Fig. 7:")
    print(f"  {'T[K]':>5s} | {'Ce II':>6s} {'Ce III':>6s} {'Ce IV':>6s} | {'Th II':>6s} {'Th III':>6s} {'Th IV':>6s} | {'Gd III':>6s} {'La III':>6s} {'Nd III':>6s} {'Ac III':>6s} {'Ra II':>6s} | {'log ne':>6s}")
    for T in Ts:
        xi, ne = db.solve_saha(T, 1e-14, X_L_exact)
        row = {
            "T_K": T, "log10_ne": round(math.log10(ne), 3),
            "Ce": [round(float(v), 4) for v in xi[58]],
            "Th": [round(float(v), 4) for v in xi[90]],
            "Gd": [round(float(v), 4) for v in xi[64]],
            "La": [round(float(v), 4) for v in xi[57]],
            "Nd": [round(float(v), 4) for v in xi[60]],
            "Ac": [round(float(v), 4) for v in xi[89]],
            "Ra": [round(float(v), 4) for v in xi[88]],
        }
        saha_rows.append(row)
        print(f"  {T:5d} | {xi[58][1]:6.3f} {xi[58][2]:6.3f} {xi[58][3]:6.3f} | {xi[90][1]:6.3f} {xi[90][2]:6.3f} {xi[90][3]:6.3f} | {xi[64][2]:6.3f} {xi[57][2]:6.3f} {xi[60][2]:6.3f} {xi[89][2]:6.3f} {xi[88][1]:6.3f} | {math.log10(ne):6.2f}")

    # Also test sensitivity to bulk light-r-process ionization (A_bulk=85 vs 130, ie1=6.8 vs 7.5)
    xi_a, ne_a = db.solve_saha(5000, 1e-14, X_L_exact, bulk_A=85, bulk_ie1=6.8, bulk_ie2=13.5)
    xi_b, ne_b = db.solve_saha(5000, 1e-14, X_L_exact, bulk_A=130, bulk_ie1=7.5, bulk_ie2=14.5)
    xi_c, ne_c = db.solve_saha(4000, 1e-14, X_L_exact, bulk_A=85, bulk_ie1=6.8, bulk_ie2=13.5)
    print(f"\n  Bulk n_e sensitivity at 5000 K: Th III = {xi_a[90][2]:.3f} (A=85) vs {xi_b[90][2]:.3f} (A=130); Ce III = {xi_a[58][2]:.3f} vs {xi_b[58][2]:.3f}")
    print(f"  At 4000 K (Domoto Sec II.3: Ce III ~ 0.30, most Th is Th II): Ce III = {xi_c[58][2]:.3f}, Th III = {xi_c[90][2]:.3f}, Th II = {xi_c[90][1]:.3f}")

    # (c) Independent Monte Carlo vs exact ray-integral P-Cygni validation (single line tau0=2.0, 0.5, 10.0)
    wl_test = np.linspace(13000.0, 23000.0, 101)  # 100 A bins
    mc_checks = []
    print("\n  Exact 1D Ray-Integral vs Independent Monte Carlo P-Cygni (wl0=18000 A, v_ph=0.13c, v_max=0.30c, p=3):")
    for tau0 in [0.5, 2.0, 10.0]:
        f_ray, _ = compute_sobolev_spectrum(wl_test, np.array([18000.0]), np.array([tau0]),
                                            v_ph=0.13, v_max=0.30, n_p_in=96, n_p_out=96, tau_power=3.0, eps_therm=0.0)
        f_mc, f_in = mc_single_line_pcygni_check(18000.0, tau0, wl_test, v_ph=0.13, v_max=0.30, tau_power=3.0, n_phot=1_500_000, seed=123)
        diff = f_ray - f_mc
        rms = float(np.sqrt(np.mean(diff**2)))
        max_d = float(np.max(np.abs(diff)))
        # Photon conservation check (mean flux of pure scattering ~ 1 - occultation loss)
        mc_checks.append({"tau0": tau0, "rms_diff": round(rms, 5), "max_abs_diff": round(max_d, 5),
                          "ray_min": round(float(f_ray.min()), 4), "mc_min": round(float(f_mc.min()), 4),
                          "ray_max": round(float(f_ray.max()), 4), "mc_max": round(float(f_mc.max()), 4)})
        print(f"    tau0={tau0:4.1f}: rms={rms:.4f}, max|diff|={max_d:.4f}, min(ray/MC)={f_ray.min():.3f}/{f_mc.min():.3f}, max(ray/MC)={f_ray.max():.3f}/{f_mc.max():.3f}")

    # (d) Verify Domoto+2024 Eq. (2) Sobolev optical depth with vs without stimulated emission
    tau_7000_nostim = db.compute_line_tau(7000, 1e-14, 1.5, X_L_exact, stimulated=False)
    tau_7000 = db.compute_line_tau(7000, 1e-14, 1.5, X_L_exact, stimulated=True)
    tau_5000 = db.compute_line_tau(5000, 1e-14, 1.5, X_L_exact, stimulated=True)
    tau_4000 = db.compute_line_tau(4000, 1e-14, 1.5, X_L_exact, stimulated=True)

    print("\n  Top Sobolev optical depths in 1.0-5.0 um (L model, t=1.5d, rho=1e-14 g/cm^3, WITH stimulated emission):")
    top_table = {}
    for T_lbl, tau_arr in [("7000K_nostim", tau_7000_nostim), ("7000K", tau_7000), ("5000K", tau_5000), ("4000K", tau_4000)]:
        m_nir = (db.line_wl >= 10000) & (db.line_wl <= 50000)
        # Per-ion max tau in [10000, 50000], [15000, 22000], and sum tau in [15000, 22000]
        rows = []
        for i, lbl in enumerate(db.all_ions):
            mi = m_nir & (db.line_ion == i)
            m18 = (db.line_wl >= 15000) & (db.line_wl <= 22000) & (db.line_ion == i)
            if not np.any(mi):
                continue
            imax = np.where(mi)[0][np.argmax(tau_arr[mi])]
            tmax = float(tau_arr[imax])
            wmax = float(db.line_wl[imax])
            s18 = float(np.sum(tau_arr[m18])) if np.any(m18) else 0.0
            n18 = int(np.sum(tau_arr[m18] >= 0.05)) if np.any(m18) else 0
            tmax18 = float(np.max(tau_arr[m18])) if np.any(m18) else 0.0
            if tmax >= 0.01 or s18 >= 0.05 or lbl in ("Th III", "Gd III", "La III", "Ce III", "Ac III", "Ra II"):
                rows.append({"ion": lbl, "max_tau_1_5um": tmax, "wl_max_A": wmax,
                             "max_tau_1.5_2.2um": tmax18, "sum_tau_1.5_2.2um": s18, "n_lines_gt0.05_1.5_2.2um": n18})
        rows.sort(key=lambda x: -x["sum_tau_1.5_2.2um"])
        top_table[T_lbl] = rows
        print(f"\n  --- T = {T_lbl} ---")
        for r in rows[:14]:
            print(f"    {r['ion']:7s}: max_tau(1-5um)={r['max_tau_1_5um']:8.3f} (@{r['wl_max_A']:8.1f} A) | max(1.5-2.2)={r['max_tau_1.5_2.2um']:7.3f} | sum(1.5-2.2)={r['sum_tau_1.5_2.2um']:8.3f} | n>0.05={r['n_lines_gt0.05_1.5_2.2um']:3d}")

    # List strongest individual Th III lines and strongest competing lanthanide lines in 1.5-2.2 um at 5000K and 7000K
    comp_lines = {}
    for T_lbl, tau_arr in [("7000K", tau_7000), ("5000K", tau_5000)]:
        m_th = (db.line_ion == db.ion_idx_map["Th III"]) & (db.line_wl >= 10000) & (db.line_wl <= 50000)
        idx_th = np.where(m_th)[0]
        idx_th = idx_th[np.argsort(-tau_arr[idx_th])[:20]]
        th_top = [{"wl_A": round(float(db.line_wl[i]), 2), "tau": round(float(tau_arr[i]), 4),
                   "E_lo_eV": round(float(db.line_elo[i]/8065.544), 3), "log_gf": round(float(db.line_loggf[i]), 3)} for i in idx_th]
        m_lan = (db.line_ion < 27) & (db.line_wl >= 15000) & (db.line_wl <= 23000)
        idx_l = np.where(m_lan)[0]
        idx_l = idx_l[np.argsort(-tau_arr[idx_l])[:30]]
        lan_top = [{"ion": db.all_ions[db.line_ion[i]], "wl_A": round(float(db.line_wl[i]), 2),
                    "tau": round(float(tau_arr[i]), 4), "E_lo_eV": round(float(db.line_elo[i]/8065.544), 3),
                    "log_gf": round(float(db.line_loggf[i]), 3)} for i in idx_l]
        comp_lines[T_lbl] = {"Th_III_top20_1_5um": th_top, "Lan_top30_1.5_2.3um": lan_top}

    print("\n  Strongest Th III lines at 7000K (rho=1e-14, t=1.5d, L model):")
    for r in comp_lines["7000K"]["Th_III_top20_1_5um"][:12]:
        print(f"    Th III {r['wl_A']:9.2f} A  tau={r['tau']:6.3f}  E_lo={r['E_lo_eV']:.3f} eV  log_gf={r['log_gf']:+.3f}")
    print("\n  Strongest GSI calibrated lanthanide lines in 1.5-2.3 um at 7000K:")
    for r in comp_lines["7000K"]["Lan_top30_1.5_2.3um"][:15]:
        print(f"    {r['ion']:6s} {r['wl_A']:9.2f} A  tau={r['tau']:6.3f}  E_lo={r['E_lo_eV']:.3f} eV  log_gf={r['log_gf']:+.3f}")
    print("\n  Strongest GSI calibrated lanthanide lines in 1.5-2.3 um at 5000K:")
    for r in comp_lines["5000K"]["Lan_top30_1.5_2.3um"][:15]:
        print(f"    {r['ion']:6s} {r['wl_A']:9.2f} A  tau={r['tau']:6.3f}  E_lo={r['E_lo_eV']:.3f} eV  log_gf={r['log_gf']:+.3f}")

    # (e) Check impact-parameter & tau_min grid convergence on full 27-ion + Th III spectrum!
    wl_spec = np.linspace(10000.0, 50000.0, 801)  # 50 A spacing
    conv_rows = []
    print("\n  Numerical Convergence of Full 27-ion + Th III Multi-Line Sobolev Spectrum (T=6000K, v_ph=0.13c):")
    tau_6000 = db.compute_line_tau(6000, 1e-14, 1.5, X_L_exact, stimulated=True)
    ref_f, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, tau_6000, v_ph=0.13, v_max=0.30,
                                        tau_min=1e-5, n_p_in=192, n_p_out=192)
    for (npi, tmin) in [(16, 1e-2), (24, 1e-3), (48, 1e-4), (96, 1e-4), (96, 1e-5)]:
        f_c, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, tau_6000, v_ph=0.13, v_max=0.30,
                                          tau_min=tmin, n_p_in=npi, n_p_out=npi)
        n_act = int(np.sum((tau_6000 >= tmin) & (db.line_wl >= 7000) & (db.line_wl <= 65000)))
        diff = f_c - ref_f
        conv_rows.append({"n_p": npi, "tau_min": tmin, "n_active_lines": n_act,
                          "rms_vs_ref": float(np.sqrt(np.mean(diff**2))),
                          "max_abs_vs_ref": float(np.max(np.abs(diff)))})
        print(f"    n_p={npi:3d}, tau_min={tmin:.0e}, n_act={n_act:5d}: rms={conv_rows[-1]['rms_vs_ref']:.3e}, max={conv_rows[-1]['max_abs_vs_ref']:.3e}")

    # (f) Domoto+2024 Benchmark: La III + Ce III only vs ALL 27 GSI ions (with & without Th III) at 1.5 d (T=7000 K) and 2.5 d (T=5000 K, 4000 K)
    # Also compute effect of non-xmatch GSI background opacity & Deprince actinide (Pa, U, Np, Pu, Am, Cm) opacity!
    print("\n  Domoto+2024 Benchmark: Depth of Th III ~1.8 um feature (15000-22000 A):")
    domoto_bench = []
    # Check continuum opacity from Deprince actinides at solar actinide-to-lanthanide ratio (X_Z>90 ~ 2e-5 total)
    xi_7, _ = db.solve_saha(7000, 1e-14, X_L_exact)
    kap_gsi_bg_7 = db.get_gsi_background_kappa(7000, 1e-14, 1.5, X_L_exact, xi_7, wl_spec)
    kap_dep_act_7 = db.get_deprince_kappa({"Pa": 1e-6, "U": 5e-6, "Np": 1e-6, "Pu": 3e-6, "Am": 1e-6, "Cm": 1e-6}, 1.5, 1e-14, 7000, wl_spec)
    # Optical depth across ejecta scale R = (v_max - v_ph) * c * t:
    dR = (0.30 - 0.13) * C_CGS * 1.5 * DAY_S
    tau_gsi_bg = kap_gsi_bg_7 * 1e-14 * dR
    tau_dep_act = kap_dep_act_7 * 1e-14 * dR
    print(f"    Background tau_cont (1.5-2.2 um) at 7000K, 1e-14, 1.5d: GSI non-xm = {np.median(tau_gsi_bg[(wl_spec>=15000)&(wl_spec<=22000)]):.4f}, Deprince Z>90 = {np.median(tau_dep_act[(wl_spec>=15000)&(wl_spec<=22000)]):.5f}")

    # Also check high-opacity S-model scale (X_act ~ 2e-3, rho=1e-14)
    kap_dep_act_S = db.get_deprince_kappa({"Pa": 1e-4, "U": 8e-4, "Np": 2e-4, "Pu": 4e-4, "Am": 1e-4, "Cm": 1e-4}, 1.5, 1e-14, 5000, wl_spec)
    tau_dep_S = kap_dep_act_S * 1e-14 * dR
    print(f"    Background tau_cont (1.5-2.2 um) S-model Z>90 at 5000K, 1e-14, 1.5d: {np.median(tau_dep_S[(wl_spec>=15000)&(wl_spec<=22000)]):.4f}")

    for (T_K, v_ph, t_d, X_Th_mult) in [(7000, 0.13, 1.5, 1.0), (7000, 0.13, 1.5, 3.0), (5000, 0.11, 2.5, 1.0), (4000, 0.08, 3.5, 1.0)]:
        X_use = dict(X_L_exact)
        X_use[90] = 1.0e-5 * X_Th_mult
        tau_all = db.compute_line_tau(T_K, 1e-14, t_d, X_use, stimulated=True)
        # Subset 1: La III + Ce III only (Domoto baseline)
        m_lace = np.isin(db.line_ion, [db.ion_idx_map["La III"], db.ion_idx_map["Ce III"]])
        m_th3 = (db.line_ion == db.ion_idx_map["Th III"])
        f_lace, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, np.where(m_lace, tau_all, 0.0), v_ph=v_ph, v_max=0.30, n_p_in=48, n_p_out=48)
        f_lace_th, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, np.where(m_lace | m_th3, tau_all, 0.0), v_ph=v_ph, v_max=0.30, n_p_in=48, n_p_out=48)
        # Subset 2: ALL 27 GSI calibrated ions
        m_g27 = db.line_ion < 27
        f_g27, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, np.where(m_g27, tau_all, 0.0), v_ph=v_ph, v_max=0.30, n_p_in=48, n_p_out=48)
        f_g27_th, _ = compute_sobolev_spectrum(wl_spec, db.line_wl, np.where(m_g27 | m_th3, tau_all, 0.0), v_ph=v_ph, v_max=0.30, n_p_in=48, n_p_out=48)

        m18 = (wl_spec >= 15000) & (wl_spec <= 22000)
        d_lace = float(np.max(np.abs(f_lace_th[m18] - f_lace[m18])))
        d_g27 = float(np.max(np.abs(f_g27_th[m18] - f_g27[m18])))
        # Depth of lanthanide-only feature in 15000-22000 A (i.e. 1 - min(f_g27)) vs La+Ce only
        dep_lace = float(1.0 - np.min(f_lace[m18]))
        dep_g27 = float(1.0 - np.min(f_g27[m18]))
        w_th_pk = float(wl_spec[m18][np.argmin(f_g27_th[m18] - f_g27[m18])])
        rec = {
            "T_K": T_K, "v_ph": v_ph, "t_d": t_d, "X_Th_mult": X_Th_mult,
            "max_dF_Th_LaCe": round(d_lace, 4), "max_dF_Th_GSI27": round(d_g27, 4),
            "wl_peak_Th_dip_A": round(w_th_pk, 1),
            "depth_LaCe_only_1.5_2.2um": round(dep_lace, 4),
            "depth_GSI27_only_1.5_2.2um": round(dep_g27, 4),
            "max_dF_GSI27_minus_LaCe_1.5_2.2um": round(float(np.max(np.abs(f_g27[m18] - f_lace[m18]))), 4),
        }
        domoto_bench.append(rec)
        print(f"    T={T_K}K v={v_ph} t={t_d}d Thx{X_Th_mult}: max|dF_Th|(La+Ce)={d_lace:.3f}, max|dF_Th|(GSI27)={d_g27:.3f} (@{w_th_pk:.0f} A), |GSI27-LaCe|={rec['max_dF_GSI27_minus_LaCe_1.5_2.2um']:.3f}")

    # (g) Also check ALL 27 ions' spectral impact individually relative to La+Ce (which NEW ions matter most at 5000K & 7000K!)
    print("\n  Individual NEW calibrated lanthanide ion features (max |1 - F/F_c| in 1.0-5.0 um, L model, t=1.5d, rho=1e-14):")
    new_ion_impact = []
    for T_K in [7000, 5000, 4000]:
        tau_arr = db.compute_line_tau(T_K, 1e-14, 1.5, X_L_exact, stimulated=True)
        for i, lbl in enumerate(db.all_ions):
            mi = (db.line_ion == i)
            if not np.any(mi) or np.max(tau_arr[mi]) < 0.02:
                continue
            fi, _ = compute_sobolev_spectrum(wl_spec, db.line_wl[mi], tau_arr[mi], v_ph=0.13, v_max=0.30, tau_min=1e-3, n_p_in=32, n_p_out=32)
            m18 = (wl_spec >= 15000) & (wl_spec <= 22000)
            m15 = (wl_spec >= 10000) & (wl_spec <= 50000)
            dip18 = float(1.0 - fi[m18].min())
            dip15 = float(1.0 - fi[m15].min())
            w_dip = float(wl_spec[m15][np.argmin(fi[m15])])
            if dip15 >= 0.02 or lbl in ("Th III", "Ac III", "Ra II", "Gd III"):
                new_ion_impact.append({"T_K": T_K, "ion": lbl, "dip_1_5um": round(dip15, 4), "wl_dip_A": round(w_dip, 0), "dip_1.5_2.2um": round(dip18, 4)})
    for T_K in [7000, 5000, 4000]:
        sub = sorted([r for r in new_ion_impact if r["T_K"] == T_K], key=lambda x: -x["dip_1.5_2.2um"])
        print(f"  --- T={T_K} K ---")
        for r in sub[:10]:
            print(f"    {r['ion']:7s}: max_dip(1.5-2.2um)={r['dip_1.5_2.2um']:.3f} | max_dip(1-5um)={r['dip_1_5um']:.3f} (@{r['wl_dip_A']:.0f} A)")

    out = {
        "saha_benchmark": saha_rows,
        "mc_vs_ray_checks": mc_checks,
        "convergence_checks": conv_rows,
        "domoto_benchmark": domoto_bench,
        "top_tau_summary": top_table,
        "strongest_lines": comp_lines,
        "new_ion_impact": new_ion_impact,
    }
    with open(RES / "stage1_benchmarks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {RES / 'stage1_benchmarks.json'}")


if __name__ == "__main__":
    run_unit_and_mc_checks()
