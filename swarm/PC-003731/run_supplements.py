"""Targeted physical supplements and adversarial self-checks for PC-003731:
  1. BSk24 n=0.080 SC-HF slab (SO=False and SO=True, period a optimized over 0.92, 1.00, 1.08 * a_etf)
     and SLy4 n=0.076, 0.078, 0.080 SC-HF slab SO=True vs SO=False (pinning down SO shift right at drip onset).
  2. Adversarial check of slab_bloch_spectrum SO=True non-monotonicity / parity degeneracy at BSk24 n=0.078:
     check ev(kp2) curves directly on a dense kp2 grid AND cross-check against smooth delta_pair=0.05 MeV
     and exact SO=True vs SO=False energy/potential decomposition.
  3. Non-SC vs SC at identical a=a_sc for BSk24 n=0.076, 0.078, 0.080 + Koopmans/Hellmann-Feynman self-consistency check.
  4. Consistent Coulomb Slater exchange (drop_coul_ex=False in BOTH inhom cell and uniform reference) check
     on BSk24 n=0.078, 0.080, 0.082 and SLy4 n=0.076, 0.078, 0.080 (ETF).
  5. Warm-start check of BSk26 n=0.048..0.054 sphere vs rod (checking Stage 1 cold-start artifact).
  6. SV-sym34 n=0.058, 0.062 SC-HF slab SO=True vs SO=False check.
  7. Quick BSk24/SLy4 SC-HF slab convergence right at drip onset (BSk24 n=0.078, 0.080).
"""

import json, os, sys, time
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces, skyrme_bulk_thermo, electron_thermo, E2, M_N, M_P, M_E, Q_NBETA
from etf_pasta import optimize_etf_geom, eval_etf_cell
from bloch_proton import _periodic_1d_interp, slab_bloch_spectrum, self_consistent_slab_hf

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def beta_eq_uniform_with_coul_ex(f, n_bar):
    """Exact beta-equilibrium uniform matter WITH proton Slater exchange."""
    c_ex = -E2 * (3.0 / np.pi) ** (1.0 / 3.0)
    def res(yp):
        nn = (1.0 - yp) * n_bar
        np_ = yp * n_bar
        _, mun, mup, _ = skyrme_bulk_thermo(f, nn, np_)
        mup_ex = mup + c_ex * np_ ** (1.0 / 3.0)
        mue = electron_thermo(np_)[2]
        return mun - mup_ex + (M_N - M_P) - mue
    yp = brentq(res, 1e-6, 0.45, xtol=1e-12)
    nn = (1.0 - yp) * n_bar
    np_ = yp * n_bar
    eps_n, _, _, _ = skyrme_bulk_thermo(f, nn, np_)
    eps_e, _, _ = electron_thermo(np_)
    eps_ex = 0.75 * c_ex * np_ ** (4.0 / 3.0)
    e = (eps_n + eps_ex + eps_e) / n_bar - yp * (M_N - M_P)
    return float(e), float(yp)


def compact_sc(sc):
    keep = {k: v for k, v in sc.items() if not isinstance(v, np.ndarray)}
    keep["np_min"] = float(np.min(sc["np_"]))
    keep["np_max"] = float(np.max(sc["np_"]))
    keep["nn_min"] = float(np.min(sc["nn"]))
    keep["nn_max"] = float(np.max(sc["nn"]))
    return keep


def main():
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    forces = get_forces()
    out = {
        "sc_so_drip_onset": [],
        "so_adversarial_check": {},
        "nonsc_vs_sc_same_a": [],
        "coul_ex_check": [],
        "bsk26_low_n_check": [],
        "svsym34_so_check": [],
    }

    # 1. BSk24 n=0.080 and SLy4 n=0.076, 0.078, 0.080 SC-HF slab (SO=False & True)
    print("=== 1. SC-HF Slab SO Toggle Near Drip Onset ===")
    targets = [
        ("BSk24", 0.078, (1.00,)),
        ("BSk24", 0.080, (0.92, 1.00, 1.08)),
        ("SLy4", 0.076, (1.00,)),
        ("SLy4", 0.078, (0.92, 1.00, 1.08)),
        ("SLy4", 0.080, (1.00,)),
        ("RATP", 0.080, (1.00,)),
        ("RATP", 0.084, (1.00,)),
        ("BSk26", 0.080, (1.00,)),
        ("BSk26", 0.082, (1.00,)),
    ]
    for name, n_t, facs in targets:
        f = forces[name]
        rows = s1["etf_scans"][name]
        r = min(rows, key=lambda x: abs(x["n_bar"] - n_t))
        nb = r["n_bar"]
        gd = r["geoms"]["slab"]
        det_s = eval_etf_cell(f, "slab", nb, gd["params"], n_pts=140, kind="cosws", return_details=True) if gd.get("is_inhom") else None
        a_etf = float(np.clip(2.0 * det_s["R"] if det_s is not None else 20.0, 14.0, 28.0))
        N_z = 96
        for so in (False, True):
            best = None
            for fac in facs:
                a_try = a_etf * fac
                z_try = np.arange(N_z) * (a_try / N_z)
                if det_s is not None:
                    inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], z_try * (det_s["R"] / (0.5 * a_try)))
                    inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], z_try * (det_s["R"] / (0.5 * a_try)))
                    inn *= (1 - det_s["Yp"]) * nb / np.mean(inn)
                    inp *= det_s["Yp"] * nb / np.mean(inp)
                else:
                    inn, inp = None, None
                sc = self_consistent_slab_hf(
                    f, nb, a_try, init_nn=inn, init_np=inp,
                    M_pw=18, N_z=N_z, N_kz=16, N_kp=12,
                    include_so=so, max_iter=90, mix=0.40, tol=2e-6
                )
                if best is None or sc["e"] < best["e"]:
                    best = sc
            pb = best["proton_bloch"]
            rec = compact_sc(best)
            rec["e_uniform"] = r["uniform"]["e"]
            rec["de_u_keV"] = float((best["e"] - r["uniform"]["e"]) * 1e3)
            out["sc_so_drip_onset"].append(rec)
            print(f"  {name:5s} n={nb:.3f} SO={str(so):5s} a={best['a']:5.2f} conv={str(best['converged']):5s} "
                  f"de_u={rec['de_u_keV']:+6.2f}keV Yp={best['Yp']:.4f} mup-UR={pb['mu_p_minus_UR']:+6.3f} "
                  f"npR={pb['np_R_tot']:.5f}(ab={pb['np_R_above']:.5f}) npc/np={pb['npc_z_over_np']:.4f} bw={pb['top_occ_bw']:.3f}")

            # 3. Non-SC vs SC at identical a=a_sc for BSk24 n=0.076, 0.078, 0.080
            if name == "BSk24" and not so and det_s is not None and nb in (0.078, 0.080):
                # Re-eval ETF cell with R fixed? Or just rescale ETF profile to a_sc preserving norm
                z_c = np.arange(N_z) * (best["a"] / N_z)
                Bz_e = _periodic_1d_interp(det_s["xi"], det_s["Bp"], det_s["R"], z_c * (det_s["R"] / (0.5 * best["a"])))
                Uz_e = _periodic_1d_interp(det_s["xi"], det_s["Up"], det_s["R"], z_c * (det_s["R"] / (0.5 * best["a"])))
                Wz_e = _periodic_1d_interp(det_s["xi"], det_s["Wp"], det_s["R"], z_c * (det_s["R"] / (0.5 * best["a"])))
                ns = slab_bloch_spectrum(best["a"], Bz_e, Uz_e, det_s["Yp"] * nb, W_z=Wz_e,
                                         include_so=False, M_pw=18, N_kz=16, N_kp=12)
                out["nonsc_vs_sc_same_a"].append(dict(
                    force=name, n_bar=nb, a=best["a"],
                    nonsc_mup_UR=ns["mu_p_minus_UR"], sc_mup_UR=pb["mu_p_minus_UR"],
                    nonsc_npR=ns["np_R_tot"], sc_npR=pb["np_R_tot"],
                    nonsc_ab=ns["np_R_above"], sc_ab=pb["np_R_above"],
                    nonsc_npc=ns["npc_z_over_np"], sc_npc=pb["npc_z_over_np"],
                ))

    # 2. Adversarial check of SO=True non-monotonicity / parity degeneracy at BSk24 n=0.078
    print("\n=== 2. Adversarial SO=True Check (BSk24 n=0.078) ===")
    f24 = forces["BSk24"]
    r78 = min(s1["etf_scans"]["BSk24"], key=lambda x: abs(x["n_bar"] - 0.078))
    det78 = eval_etf_cell(f24, "slab", 0.078, r78["geoms"]["slab"]["params"], n_pts=140, kind="cosws", return_details=True)
    a78 = 2.0 * det78["R"]
    Nz = 96
    zg = np.arange(Nz) * (a78 / Nz)
    inn = _periodic_1d_interp(det78["xi"], det78["nn"], det78["R"], zg)
    inp = _periodic_1d_interp(det78["xi"], det78["np_"], det78["R"], zg)
    sc_no = self_consistent_slab_hf(f24, 0.078, a78, init_nn=inn, init_np=inp, M_pw=18, N_z=Nz, N_kz=16, N_kp=12, include_so=False, max_iter=90, mix=0.40, tol=2e-6)
    sc_so = self_consistent_slab_hf(f24, 0.078, a78, init_nn=inn, init_np=inp, M_pw=18, N_z=Nz, N_kz=16, N_kp=12, include_so=True, max_iter=90, mix=0.40, tol=2e-6)
    # Check directly on sc_so's converged potential: SO=True vs SO=False (FIXED potential!) + smooth delta_pair=0.05!
    np_t = sc_so["Yp"] * 0.078
    sp_fixed_no = slab_bloch_spectrum(a78, sc_so["Bp"], sc_so["Up"], np_t, W_z=sc_so["Wp"], include_so=False, M_pw=18, N_kz=20, N_kp=12, n_sub=4)
    sp_fixed_so = slab_bloch_spectrum(a78, sc_so["Bp"], sc_so["Up"], np_t, W_z=sc_so["Wp"], include_so=True, M_pw=18, N_kz=20, N_kp=12, n_sub=4)
    sp_smooth_so = slab_bloch_spectrum(a78, sc_so["Bp"], sc_so["Up"], np_t, W_z=sc_so["Wp"], include_so=True, M_pw=18, N_kz=20, N_kp=36, delta_pair=0.05)
    # Also test W_z scaled by 0.5, 1.0, and check parity degeneracy s=+1 vs s=-1 & monotonicity of ev(kp2)
    m_idx = np.arange(-18, 19); G = (2 * np.pi / a78) * m_idx
    diff = (m_idx[:, None] - m_idx[None, :]) % Nz
    Bm = (np.fft.fft(sc_so["Bp"]) / Nz)[diff]
    Um = (np.fft.fft(sc_so["Up"]) / Nz)[diff]
    Wm = (np.fft.fft(sc_so["Wp"]) / Nz)[diff]
    kz0 = 0.5 * (np.pi / a78) / 16
    kG = kz0 + G
    Kmat = (kG[:, None] * kG[None, :]) * Bm + Um
    kp2_scan = np.linspace(0.0, 0.25, 26)
    nonmono_bands = []
    max_s_asym = 0.0
    for ib in range(12):
        ep = [np.linalg.eigvalsh(0.5 * ((Kmat + k2 * Bm + np.sqrt(k2) * Wm) + (Kmat + k2 * Bm + np.sqrt(k2) * Wm).conj().T))[ib] for k2 in kp2_scan]
        em = [np.linalg.eigvalsh(0.5 * ((Kmat + k2 * Bm - np.sqrt(k2) * Wm) + (Kmat + k2 * Bm - np.sqrt(k2) * Wm).conj().T))[ib] for k2 in kp2_scan]
        ep, em = np.array(ep), np.array(em)
        max_s_asym = max(max_s_asym, float(np.max(np.abs(ep - em))))
        if np.any(np.diff(ep) <= 0):
            nonmono_bands.append(dict(band=ib, min_diff=float(np.min(np.diff(ep))), e0=float(ep[0]), emin=float(np.min(ep))))
    # Also check exact matrix element difference between sc_no and sc_so U_p(R), U_p(0), a, np_max
    adv = dict(
        a=a78,
        max_s_asymmetry_MeV=max_s_asym,
        nonmono_bands_kz0=nonmono_bands,
        sc_no_e=sc_no["e"], sc_so_e=sc_so["e"],
        sc_no_Yp=sc_no["Yp"], sc_so_Yp=sc_so["Yp"],
        sc_no_UR=float(sc_no["Up"][Nz//2]), sc_so_UR=float(sc_so["Up"][Nz//2]),
        sc_no_U0=float(sc_no["Up"][0]), sc_so_U0=float(sc_so["Up"][0]),
        sc_no_mup=sc_no["proton_bloch"]["mu_p"], sc_so_mup=sc_so["proton_bloch"]["mu_p"],
        sc_no_mup_UR=sc_no["proton_bloch"]["mu_p_minus_UR"], sc_so_mup_UR=sc_so["proton_bloch"]["mu_p_minus_UR"],
        sc_no_npR=sc_no["proton_bloch"]["np_R_tot"], sc_so_npR=sc_so["proton_bloch"]["np_R_tot"],
        sc_no_npc=sc_no["proton_bloch"]["npc_z_over_np"], sc_so_npc=sc_so["proton_bloch"]["npc_z_over_np"],
        max_abs_Wp=float(np.max(np.abs(sc_so["Wp"]))),
        sc_so_fixed_pot_SO_False=dict(mup_UR=sp_fixed_no["mu_p_minus_UR"], npR=sp_fixed_no["np_R_tot"], npc=sp_fixed_no["npc_z_over_np"]),
        sc_so_fixed_pot_SO_True=dict(mup_UR=sp_fixed_so["mu_p_minus_UR"], npR=sp_fixed_so["np_R_tot"], npc=sp_fixed_so["npc_z_over_np"]),
        sc_so_smooth_dp005_SO_True=dict(mup_UR=sp_smooth_so["mu_p_minus_UR"], npR=sp_smooth_so["np_R_tot"], npc=sp_smooth_so["npc_z_over_np"]),
    )
    out["so_adversarial_check"] = adv
    print(json.dumps(adv, indent=2))

    # 4. Consistent Coulomb Slater exchange check (drop_coul_ex=False in BOTH cell and uniform!)
    print("\n=== 4. Consistent Coulomb Slater Exchange Check (ETF) ===")
    for name, nlist in [("BSk24", [0.076, 0.078, 0.080, 0.082]), ("SLy4", [0.076, 0.078, 0.080])]:
        f_no = forces[name]
        f_ex = replace(f_no, drop_coul_ex=False)
        for nb in nlist:
            eu_no = min(r for r in s1["etf_scans"][name] if abs(r["n_bar"] - nb) < 1e-4)["uniform"]["e"]
            eu_ex, yp_ex = beta_eq_uniform_with_coul_ex(f_ex, nb)
            d_no = optimize_etf_geom(f_no, "slab", nb, n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
            d_ex = optimize_etf_geom(f_ex, "slab", nb, init_params=d_no.get("params"), n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
            rec = dict(
                force=name, n_bar=nb,
                de_u_no_keV=float((d_no["e"] - eu_no) * 1e3),
                de_u_ex_keV=float((d_ex["e"] - eu_ex) * 1e3),
                gap_no=float(d_no["classical_drip_gap"]),
                gap_ex=float(d_ex["classical_drip_gap"]),
                np_dil_no=float(d_no["np_dil"]),
                np_dil_ex=float(d_ex["np_dil"]),
                R_no=float(d_no["R"]), R_ex=float(d_ex["R"]),
            )
            out["coul_ex_check"].append(rec)
            print(f"  {name:5s} n={nb:.3f}: de_u={rec['de_u_no_keV']:+6.2f} -> {rec['de_u_ex_keV']:+6.2f} keV | gap={rec['gap_no']:+6.3f} -> {rec['gap_ex']:+6.3f} MeV")

    # 5. BSk26 low-n warm-start check (sphere vs rod at 0.046..0.056)
    print("\n=== 5. BSk26 Low-n Warm-Start Check (sphere vs rod) ===")
    f26 = forces["BSk26"]
    prev_sp = None
    for nb in (0.056, 0.054, 0.052, 0.050, 0.048, 0.046):
        r = min(s1["etf_scans"]["BSk26"], key=lambda x: abs(x["n_bar"] - nb))
        if prev_sp is None and r["geoms"]["sphere"].get("is_inhom"):
            prev_sp = r["geoms"]["sphere"]["params"]
        d_sp = optimize_etf_geom(f26, "sphere", nb, init_params=prev_sp, n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
        if d_sp.get("is_inhom"):
            prev_sp = d_sp["params"]
        e_ro = r["geoms"]["rod"]["e"] if r["geoms"]["rod"].get("is_inhom") else 999.0
        rec = dict(n_bar=nb, e_sp_new=float(d_sp["e"]), e_sp_old=float(r["geoms"]["sphere"]["e"]),
                   e_rod=float(e_ro), winner_new="sphere" if d_sp["e"] < e_ro else "rod",
                   de_sp_minus_rod_keV=float((d_sp["e"] - e_ro) * 1e3))
        out["bsk26_low_n_check"].append(rec)
        print(f"  BSk26 n={nb:.3f}: sp_new-rod={rec['de_sp_minus_rod_keV']:+6.2f} keV -> {rec['winner_new']}")

    # 6. SV-sym34 SO=True vs False check at n=0.058, 0.062
    print("\n=== 6. SV-sym34 SO Toggle Check ===")
    fsv = forces["SV-sym34"]
    for nb in (0.058, 0.062):
        for so in (False, True):
            sc = self_consistent_slab_hf(fsv, nb, 24.0, M_pw=18, N_z=96, N_kz=16, N_kp=12,
                                         include_so=so, max_iter=80, mix=0.40, tol=2e-6)
            pb = sc["proton_bloch"]
            rec = dict(n_bar=nb, include_so=so, a=24.0, e=sc["e"], mup_UR=pb["mu_p_minus_UR"],
                       npR=pb["np_R_tot"], ab=pb["np_R_above"], npc=pb["npc_z_over_np"], conv=sc["converged"])
            out["svsym34_so_check"].append(rec)
            print(f"  SV-sym34 n={nb:.3f} SO={str(so):5s}: mup-UR={rec['mup_UR']:+.3f} npR={rec['npR']:.5f} ab={rec['ab']:.5f} npc={rec['npc']:.4f}")

    out_path = os.path.join(DATA_DIR, "supplements.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=1)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
