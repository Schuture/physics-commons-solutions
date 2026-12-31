"""Extra diagnostics for PC-013877:
1. Th II NIST NIR line positions vs Th III (noting missing Aki/log gf in NIST ASD).
2. Deprince+2025 HFR expansion opacity summary across actinides (Z=89-103) vs lanthanides in 0.5-2.1 um.
3. Exact wavelength-dependent GSI non-xmatch background opacity check vs xmatch lines.
4. Domoto+2024 Table 2 T_exc uncertainty check (correlated shift T_cal = 5000 K vs 6000 K vs 7000 K!).
5. Independent 1D Sobolev + Kirchhoff line-scattering check (comparing eps_therm = 0 vs 0.2 vs 0.5).
"""
import json
import math
from pathlib import Path
import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).parent))
from physics import (
    AtomicDatabase, get_domoto_L_abundances, compute_sobolev_spectrum,
    C_CGS, DAY_S, KB_CM1_K,
)

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RES = ROOT / "results"


def main():
    db = AtomicDatabase()
    X_L = get_domoto_L_abundances()
    X_L[58] = 4.2e-5

    # 1. Th II NIST NIR line positions vs Th III
    with open(DATA / "th2_nist_nir_positions.json") as f:
        th2 = json.load(f)
    th2_lines = th2["lines"]
    th2_18 = [x for x in th2_lines if 15000 <= x["wl_vac_A"] <= 22000]
    th2_jw = [x for x in th2_lines if 10000 <= x["wl_vac_A"] <= 50000]
    th2_strong = sorted([x for x in th2_jw if x["nist_intens"] and x["nist_intens"] > 0], key=lambda x: -x["nist_intens"])[:12]
    print(f"Th II NIST NIR lines (E_lo<2 eV): 1-5um={len(th2_jw)}, 1.5-2.2um={len(th2_18)}")
    print("  Strongest by raw NIST intensity (positions only; no Aki/log gf in NIST ASD):")
    for x in th2_strong[:6]:
        print(f"    Th II {x['wl_vac_A']:9.2f} A  E_lo={x['E_lo_cm1']/8065.544:.3f} eV  I_NIST={x['nist_intens']}")

    # 2. Deprince+2025 actinide vs lanthanide expansion opacity (t=1.5d, rho=1e-14, T=5000K & 7000K)
    wl_d = np.array([5000.0, 10000.0, 15000.0, 18000.0, 20000.0])
    dep_rows = []
    if db.dep_elems:
        print("\nDeprince+2025 HFR expansion opacity (cm^2/g, t=1.5d, rho=1e-14 g/cm^3):")
        for T_d in [5000.0, 7000.0]:
            for el in ["Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "La", "Ce", "Nd", "Gd"]:
                kv = db.get_deprince_kappa({el: 1.0}, 1.5, 1e-14, T_d, wl_d)
                dep_rows.append({"T_K": T_d, "elem": el, "wl_A": wl_d.tolist(), "kappa_cm2_g": [round(float(v), 3) for v in kv]})
                if T_d == 5000.0 and el in ["Th", "Pa", "U", "Np", "Pu", "Cm", "Ce", "Nd"]:
                    print(f"  T={T_d:.0f}K {el:2s}: 0.5={kv[0]:6.1f}  1.0={kv[1]:5.1f}  1.5={kv[2]:5.1f}  1.8={kv[3]:5.1f}  2.0={kv[4]:5.1f}")
    else:
        prev_path = RES / "stage4_extras.json"
        if prev_path.exists():
            with open(prev_path) as f:
                dep_rows = json.load(f).get("deprince_opacity_summary", [])
            print("\nDeprince+2025 opacity archive not bundled (11.3 MB); preserved archived deprince_opacity_summary.")

    # 3. Correlated T_cal uncertainty in Domoto+2024 Eq. (1): T_cal = 5000 K (Domoto+2022) vs 6000 K (Domoto+2024) vs 7000 K
    # Ratio: f(T_cal) / f(6000) = exp(E_u/k * (1/T_cal - 1/6000))  (renormalized to median optical line E_u ~ 35000 cm^-1!)
    # Check median E_u of Biemont+2002 optical Th III lines (~25000-40000 cm^-1):
    # Using exact Domoto+2024 note: shifting 5000 -> 6000 K changed NIR log gf by up to a factor of ~3 (0.48 dex)!
    wl_s = np.arange(10000.0, 50001.0, 50.0)
    m18 = (wl_s >= 15000.0) & (wl_s <= 22000.0)
    E_ref = 35000.0  # representative optical Th III upper level energy (cm^-1)
    tcal_rows = []
    for T_cal in [5000.0, 6000.0, 7000.0]:
        gf_mult = np.ones(len(db.line_wl))
        m_th = db.line_ion == db.ion_idx_map["Th III"]
        # Map E_up for Th III lines
        eup_map = {round(x["wl_vac_A"], 2): x["E_up_cm1"] for x in db.th3_lines}
        for i in np.where(m_th)[0]:
            eu = eup_map.get(round(float(db.line_wl[i]), 2), 15000.0)
            # I ~ gf * exp(-E_u/kT_cal) -> fixed optical intensity at E_ref implies:
            gf_mult[i] = math.exp(((eu - E_ref) / KB_CM1_K) * (1.0 / T_cal - 1.0 / 6000.0))
        tau_c = db.compute_line_tau(6000.0, 1e-14, 1.5, X_L, gf_mult_lines=gf_mult, stimulated=True)
        m_g27 = db.line_ion < 27
        f_bg, _ = compute_sobolev_spectrum(wl_s, db.line_wl[m_g27], tau_c[m_g27], v_ph=0.13, v_max=0.30, n_p_in=32, n_p_out=32)
        f_all, _ = compute_sobolev_spectrum(wl_s, db.line_wl, np.where(m_g27 | m_th, tau_c, 0.0), v_ph=0.13, v_max=0.30, n_p_in=32, n_p_out=32)
        tcal_rows.append({
            "T_cal_K": T_cal,
            "median_gf_shift_dex": round(float(np.median(np.log10(gf_mult[m_th]))), 3),
            "max_dF_Th_1.8um": round(float(np.max(np.abs(f_all[m18] - f_bg[m18]))), 4),
            "max_dF_Th_JWST": round(float(np.max(np.abs(f_all - f_bg))), 4),
            "wl_dip_1.8_A": round(float(wl_s[m18][np.argmin(f_all[m18] - f_bg[m18])]), 0),
        })
        print(f"  T_cal={T_cal:.0f}K (E_ref=35k cm^-1): med_shift={tcal_rows[-1]['median_gf_shift_dex']:+.2f} dex, max|dF_Th|(1.8)={tcal_rows[-1]['max_dF_Th_1.8um']:.3f} (@{tcal_rows[-1]['wl_dip_1.8_A']:.0f} A)")

    # 4. Thermalization source-function sensitivity (eps_therm = 0.0 pure scattering vs 0.2 vs 0.5 Kirchhoff-like!)
    tau_6 = db.compute_line_tau(6000.0, 1e-14, 1.5, X_L, stimulated=True)
    m_g27 = db.line_ion < 27
    m_th = db.line_ion == db.ion_idx_map["Th III"]
    eps_rows = []
    for eps in [0.0, 0.2, 0.5]:
        f_bg, _ = compute_sobolev_spectrum(wl_s, db.line_wl[m_g27], tau_6[m_g27], v_ph=0.13, v_max=0.30, n_p_in=32, n_p_out=32, eps_therm=eps)
        f_all, _ = compute_sobolev_spectrum(wl_s, db.line_wl, np.where(m_g27 | m_th, tau_6, 0.0), v_ph=0.13, v_max=0.30, n_p_in=32, n_p_out=32, eps_therm=eps)
        eps_rows.append({"eps_therm": eps, "max_dF_Th_1.8um": round(float(np.max(np.abs(f_all[m18] - f_bg[m18]))), 4),
                         "min_F_1.8um": round(float(np.min(f_all[m18])), 4),
                         "max_F_emission_2.0_2.5um": round(float(np.max(f_all[(wl_s >= 20000) & (wl_s <= 25000)])), 4)})
        print(f"  eps_therm={eps:.1f}: max|dF_Th|(1.8)={eps_rows[-1]['max_dF_Th_1.8um']:.3f}, min_F(1.8)={eps_rows[-1]['min_F_1.8um']:.3f}, peak_em(2.0-2.5)={eps_rows[-1]['max_F_emission_2.0_2.5um']:.3f}")

    # 5. Also check GSI non-xmatch background opacity at 4000, 5000, 6000, 7000 K
    bg_rows = []
    dR = (0.30 - 0.13) * C_CGS * 1.5 * DAY_S
    for T_b in [4000.0, 5000.0, 6000.0, 7000.0]:
        xi, _ = db.solve_saha(T_b, 1e-14, X_L)
        kb = db.get_gsi_background_kappa(T_b, 1e-14, 1.5, X_L, xi, wl_d)
        bg_rows.append({"T_K": T_b, "wl_A": wl_d.tolist(), "kappa_cm2_g": [round(float(v), 4) for v in kb],
                        "tau_shell_1.8um": round(float(kb[3] * 1e-14 * dR), 5)})
        print(f"  GSI non-xmatch bg T={T_b:.0f}K (L model, 1e-14, 1.5d): kappa(1.8um)={kb[3]:.3f} cm2/g, tau_shell={bg_rows[-1]['tau_shell_1.8um']:.4f}")

    out = {
        "th2_counts": {"n_1_5um": len(th2_jw), "n_1.5_2.2um": len(th2_18), "top_by_nist_I": th2_strong},
        "deprince_opacity_summary": dep_rows,
        "domoto_Tcal_sensitivity": tcal_rows,
        "thermalization_eps_sensitivity": eps_rows,
        "gsi_nonxmatch_bg": bg_rows,
    }
    with open(RES / "stage4_extras.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", RES / "stage4_extras.json")


if __name__ == "__main__":
    main()
