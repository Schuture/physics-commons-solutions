"""Round-2 RATP cross-checks (0.082-0.087 fm^-3) and profile-robustness audit
of SkMs, NRAPR, and SV-sym34 for PC-003731:
  1. SoftD ETF scan (slab, tube, bubble) + Floquet-Bloch for RATP at 0.082-0.087 fm^-3.
  2. Frozen-ETF Bloch on cosws competing slab/tube/bubble cells of RATP (0.083-0.087 fm^-3),
     including 2D include_so toggle and 3D-BCC N_k=4 check on the 0.086 bubble.
  3. Direct proton Strutinsky-Integral e_SI (Eq. 10 of arXiv:2309.01591) for RATP
     sphere and slab at 0.080, 0.083, 0.084, 0.085 fm^-3.
  4. SoftD ETF + Floquet-Bloch robustness audit for SkMs, NRAPR, and SV-sym34
     (plus cosws 3D-BCC sphere checks for SkMs and NRAPR and StrD/SoftD/cosws scan
     for SV-sym34).
  5. Full 1D SC-HF slabs (SO=False and SO=True) at 0.082-0.086 fm^-3 and full 2D
     hexagonal SC-HF tubes (SO=False and variationally consistent ETF-SO mean-field
     rearrangement) at 0.083-0.086 fm^-3, plus higher-cutoff (G_cut=2.0, N_grid=36,
     N_k=5) convergence checks at 0.084, 0.085, 0.086 fm^-3.
  6. Full 2D hexagonal SC-HF rods (ETF-SO mean-field rearrangement) for SkMs
     (0.070-0.074 fm^-3) and NRAPR (0.066-0.070 fm^-3), plus 2.0/36/5 convergence
     checks, confirming their finite drip windows survive full 2D self-consistency.
  7. 3D-BCC N_k=3,4,5 convergence checks on SV-sym34 spheres (0.062, 0.064),
     RATP SoftD 0.086 & cosws 0.087 bubbles, SLy4 SoftD 0.080 bubble, and BSk26
     SoftD 0.083/0.085 bubbles, plus SC-HF cell-size variational relaxation
     (R/R_etf in [0.90, 1.10]) for RATP 0.084-0.085, BSk24 0.080, BSk26 0.083,
     SLy4 0.079, SkMs 0.070 rod, and NRAPR 0.066 rod, and consistent Coulomb
     Slater exchange on RATP/BSk24 slab-vs-tube-vs-bubble competition.

Supports --part 1, --part 2, --part rod_sc, --part bcc_nk5, --part cell_relax, --merge, or --part all (default, used by reproduce.sh).
"""

import argparse, json, os, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces, beta_eq_uniform, skyrme_fields_and_etf
from etf_pasta import optimize_etf_geom, eval_etf_cell, build_densities, _geom_vol_jac
from bloch_proton import (
    _periodic_1d_interp, slab_bloch_spectrum, self_consistent_slab_hf,
    pasta2d_bloch_spectrum, sphere_ws_radial_bands, pasta3d_bcc_bloch_spectrum,
    self_consistent_tube_2d_hf,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def run_part1(forces, ft, s1):
    res = {}
    f_ratp = forces["RATP"]

    # 1a. SoftD ETF scan for RATP at 0.082-0.087 (slab, tube, bubble) + Bloch
    print("=== [1a] RATP SoftD ETF scan + Bloch (0.082-0.087) ===")
    prev = {g: None for g in ("slab", "tube", "bubble")}
    ratp_softd_rows = []
    ratp_softd_bloch = []
    for nb in [0.082, 0.083, 0.084, 0.085, 0.086, 0.087]:
        eu = float(beta_eq_uniform(f_ratp, nb)["e"])
        gdict = {}
        dets = {}
        best_g, best_e = "uniform", eu
        for g in ("slab", "tube", "bubble"):
            d = optimize_etf_geom(f_ratp, g, nb, init_params=prev[g], n_pts=60,
                                  final_n_pts=140, kind="softd", include_so=True)
            if d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.02:
                prev[g] = d["params"]
            dets[g] = d
            gdict[g] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}
            if d.get("converged") and d.get("is_inhom") and d["e"] < best_e:
                best_g, best_e = g, float(d["e"])
        ratp_softd_rows.append(dict(
            n_bar=nb, e_uniform=eu, winner=best_g,
            de_u_keV=float((best_e - eu) * 1e3), geoms=gdict,
        ))
        msg = " ".join(
            f"{g[0]}:{(gdict[g]['e'] - eu) * 1e3:+.3f}(g={gdict[g].get('classical_drip_gap', 0):+.3f})"
            for g in ("slab", "tube", "bubble") if gdict[g].get("is_inhom")
        )
        print(f"  SoftD RATP n={nb:.3f} win={best_g:7s} de_u={(best_e - eu) * 1e3:+6.3f}keV | {msg}")
        if nb >= 0.083:
            for g in ("slab", "tube", "bubble"):
                d = dets[g]
                if not (d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.002):
                    continue
                if g == "slab":
                    a = 2.0 * d["R"]; Nz = 96; zg = np.arange(Nz) * (a / Nz)
                    Bp_z = _periodic_1d_interp(d["xi"], d["Bp"], d["R"], zg)
                    Up_z = _periodic_1d_interp(d["xi"], d["Up"], d["R"], zg)
                    Wp_z = _periodic_1d_interp(d["xi"], d["Wp"], d["R"], zg)
                    sb = slab_bloch_spectrum(a, Bp_z, Up_z, d["Yp"] * nb, W_z=Wp_z,
                                             include_so=True, M_pw=18, N_kz=16, N_kp=12)
                    rec = dict(
                        force="RATP", n_bar=nb, geom="slab", profile="softd",
                        de_u_keV=float((d["e"] - eu) * 1e3),
                        etf_classical_gap=float(d["classical_drip_gap"]),
                        mu_p_minus_Udil=float(sb["mu_p_minus_UR"]),
                        np_dil_tot=float(sb["np_R_tot"]),
                        np_dil_above=float(sb["np_R_above"]),
                        Z_above_frac=float(sb["Z_above_frac"]),
                        top_occ_bw=float(sb["top_occ_bw"]),
                    )
                elif g == "tube":
                    sb = pasta2d_bloch_spectrum(f_ratp, d, lattice="hex", G_cut=2.2,
                                                N_grid=44, N_k=6, N_kz=16)
                    rec = dict(
                        force="RATP", n_bar=nb, geom="tube", profile="softd",
                        de_u_keV=float((d["e"] - eu) * 1e3),
                        etf_classical_gap=float(d["classical_drip_gap"]),
                        mu_p_minus_Udil=float(sb["mu_p_minus_Usaddle"]),
                        np_dil_tot=float(sb["np_dil_tot"]),
                        np_dil_above=float(sb["np_dil_above"]),
                        Z_above_frac=float(sb["Z_above_frac"]),
                        top_occ_bw=float(sb["top_occ_bw"]),
                    )
                else:
                    sb = pasta3d_bcc_bloch_spectrum(f_ratp, d, G_cut=1.45, N_grid=20, N_k=3)
                    rec = dict(
                        force="RATP", n_bar=nb, geom="bubble", profile="softd",
                        de_u_keV=float((d["e"] - eu) * 1e3),
                        etf_classical_gap=float(d["classical_drip_gap"]),
                        mu_p_minus_Udil=float(sb["mu_p_minus_Usaddle"]),
                        np_dil_tot=float(sb["np_dil_tot"]),
                        np_dil_above=float(sb["np_dil_above"]),
                        Z_above_frac=float(sb["Z_above_frac"]),
                        top_occ_bw=float(sb["top_occ_bw"]),
                    )
                ratp_softd_bloch.append(rec)
                print(f"     SoftD Bloch {g:6s}: de_u={rec['de_u_keV']:+6.3f} mup-U={rec['mu_p_minus_Udil']:+.4f} "
                      f"np={rec['np_dil_tot']:.5f} ab={rec['np_dil_above']:.2e} Zab={rec['Z_above_frac']:.5f} bw={rec['top_occ_bw']:.3f}")
    res["ratp_softd_scan"] = ratp_softd_rows
    res["ratp_softd_bloch"] = ratp_softd_bloch

    # 1b. Frozen-ETF Bloch on cosws fine_transitions RATP slab, tube, bubble (0.083-0.087)
    print("\n=== [1b] RATP cosws competing slab/tube/bubble frozen-ETF Bloch (0.083-0.087) ===")
    cosws_comp = []
    for row in ft["fine_scans"]["RATP"]:
        nb = row["n_bar"]
        eu = float(row["e_uniform"])
        for g in ("slab", "tube", "bubble"):
            gd = row["geoms"][g]
            if not gd.get("is_inhom"):
                continue
            det = eval_etf_cell(f_ratp, g, nb, gd["params"], n_pts=140, kind="cosws",
                                include_so=True, return_details=True)
            if g == "slab":
                a = 2.0 * det["R"]; Nz = 96; zg = np.arange(Nz) * (a / Nz)
                Bp_z = _periodic_1d_interp(det["xi"], det["Bp"], det["R"], zg)
                Up_z = _periodic_1d_interp(det["xi"], det["Up"], det["R"], zg)
                Wp_z = _periodic_1d_interp(det["xi"], det["Wp"], det["R"], zg)
                sb = slab_bloch_spectrum(a, Bp_z, Up_z, det["Yp"] * nb, W_z=Wp_z,
                                         include_so=True, M_pw=18, N_kz=16, N_kp=12)
                rec = dict(
                    n_bar=nb, geom="slab", de_u_keV=float((det["e"] - eu) * 1e3),
                    cl_gap=float(det["classical_drip_gap"]),
                    mup_Udil=float(sb["mu_p_minus_UR"]),
                    np_dil_tot=float(sb["np_R_tot"]),
                    np_dil_above=float(sb["np_R_above"]),
                    Z_above_frac=float(sb["Z_above_frac"]),
                    top_occ_bw=float(sb["top_occ_bw"]),
                )
                print(f"  cosws RATP n={nb:.3f} slab  : de_u={rec['de_u_keV']:+6.3f} cl={rec['cl_gap']:+.3f} "
                      f"mup-UR={rec['mup_Udil']:+.4f} npR={rec['np_dil_tot']:.5f} ab={rec['np_dil_above']:.2e}")
            elif g == "tube":
                sb = pasta2d_bloch_spectrum(f_ratp, det, lattice="hex", G_cut=2.2,
                                            N_grid=44, N_k=6, N_kz=16, include_so=False)
                sb_so = pasta2d_bloch_spectrum(f_ratp, det, lattice="hex", G_cut=2.2,
                                               N_grid=44, N_k=6, N_kz=16, include_so=True)
                rec = dict(
                    n_bar=nb, geom="tube", de_u_keV=float((det["e"] - eu) * 1e3),
                    cl_gap=float(det["classical_drip_gap"]),
                    mup_Uc_soF=float(sb["mu_p_minus_Usaddle"]),
                    mup_Uc_soT=float(sb_so["mu_p_minus_Usaddle"]),
                    np_cav_tot=float(sb["np_dil_tot"]),
                    np_cav_above=float(sb["np_dil_above"]),
                    Z_above_frac=float(sb["Z_above_frac"]),
                    top_occ_bw=float(sb["top_occ_bw"]),
                )
                print(f"  cosws RATP n={nb:.3f} tube  : de_u={rec['de_u_keV']:+6.3f} cl={rec['cl_gap']:+.3f} "
                      f"mup-Uc={rec['mup_Uc_soF']:+.4f}(soT:{rec['mup_Uc_soT']:+.4f}) np0={rec['np_cav_tot']:.5f} ab={rec['np_cav_above']:.2e}")
            else:
                sb = pasta3d_bcc_bloch_spectrum(f_ratp, det, G_cut=1.45, N_grid=20, N_k=3)
                rec = dict(
                    n_bar=nb, geom="bubble", de_u_keV=float((det["e"] - eu) * 1e3),
                    cl_gap=float(det["classical_drip_gap"]),
                    mup_Uc=float(sb["mu_p_minus_Usaddle"]),
                    np_cav_tot=float(sb["np_dil_tot"]),
                    np_cav_above=float(sb["np_dil_above"]),
                    Z_above_frac=float(sb["Z_above_frac"]),
                    top_occ_bw=float(sb["top_occ_bw"]),
                )
                if abs(nb - 0.086) < 1e-4:
                    sb4 = pasta3d_bcc_bloch_spectrum(f_ratp, det, G_cut=1.45, N_grid=20, N_k=4)
                    rec["mup_Uc_Nk4"] = float(sb4["mu_p_minus_Usaddle"])
                    rec["np_cav_above_Nk4"] = float(sb4["np_dil_above"])
                    rec["Z_above_frac_Nk4"] = float(sb4["Z_above_frac"])
                print(f"  cosws RATP n={nb:.3f} bubble: de_u={rec['de_u_keV']:+6.3f} cl={rec['cl_gap']:+.3f} "
                      f"mup-Uc={rec['mup_Uc']:+.4f} np0={rec['np_cav_tot']:.5f} ab={rec['np_cav_above']:.2e}"
                      + (f" [Nk4:{rec['mup_Uc_Nk4']:+.4f}, ab={rec['np_cav_above_Nk4']:.2e}]" if "mup_Uc_Nk4" in rec else ""))
            cosws_comp.append(rec)
    res["ratp_cosws_competing_bloch"] = cosws_comp

    # 1c. RATP Strutinsky-Integral e_SI for sphere & slab at 0.080, 0.083, 0.084, 0.085
    print("\n=== [1c] RATP Strutinsky-Integral e_SI ===")
    si_list = []
    for nb in [0.080, 0.083, 0.084, 0.085]:
        for g in ("sphere", "slab"):
            if g == "slab" and nb >= 0.083:
                r = [x for x in ft["fine_scans"]["RATP"] if abs(x["n_bar"] - nb) < 1e-4][0]
                det = eval_etf_cell(f_ratp, "slab", nb, r["geoms"]["slab"]["params"],
                                    n_pts=140, kind="cosws", include_so=True, return_details=True)
            else:
                det = optimize_etf_geom(f_ratp, g, nb, n_pts=60, final_n_pts=140,
                                        kind="cosws", include_so=True)
                if not det.get("is_inhom"):
                    continue
            nn_, dnn_, d2nn_, np__, dnp_, d2np_, _, _ = build_densities(
                g, det["xi"], det["wt"], det["R"], nb, det["Yp"],
                det["nBn"], det["Cn"], det["an"], det["nBp"], det["Cp"], det["ap"], kind="cosws",
            )
            _, _, Bp, _, Wp, _, tp, _, Jp = skyrme_fields_and_etf(
                f_ratp, g, det["xi"], nn_, dnn_, d2nn_, np__, dnp_, d2np_, include_so=True
            )
            _, jac = _geom_vol_jac(g, det["xi"], det["R"])
            I_etf = float(np.sum(det["wt"] * jac * (Bp * tp + det["Up"] * np__ + Wp * Jp)))
            A_cell = det["A"]
            if g == "sphere":
                R = det["R"]; Nr = 160; dr = R / Nr
                rv = (np.arange(Nr) + 0.5) * dr; rh = np.arange(1, Nr) * dr
                xi_e = np.concatenate([[0.0], det["xi"], [R]])
                csB = CubicSpline(xi_e, np.concatenate([[det["Bp"][0]], det["Bp"], [det["Bp"][-1]]]),
                                  bc_type=((1, 0), (1, 0)))
                csU = CubicSpline(xi_e, np.concatenate([[det["Up"][0]], det["Up"], [det["Up"][-1]]]),
                                  bc_type=((1, 0), (1, 0)))
                Br, Ur, Bh = csB(rv), csU(rv), csB(rh); wv = rv * rv * dr; sw = np.sqrt(wv)
                Z_t = det["Z"]; esums = {}
                for bc in ("neumann", "dirichlet"):
                    lvs = []
                    for ell in range(11):
                        main = np.zeros(Nr); off = -(rh * rh * Bh) / dr
                        main[:-1] += rh * rh * Bh / dr; main[1:] += rh * rh * Bh / dr
                        if bc == "dirichlet":
                            main[-1] += R * R * float(csB(R)) * 2.0 / dr
                        main += (ell * (ell + 1) * Br + rv * rv * Ur) * dr
                        ev = eigh_tridiagonal(main / wv, off / (sw[:-1] * sw[1:]), eigvals_only=True)
                        for nr in range(8):
                            lvs.append((float(ev[nr]), 2 * (2 * ell + 1)))
                    lvs.sort(key=lambda t: t[0])
                    zrem, es = Z_t, 0.0
                    for e, deg in lvs:
                        if zrem <= 0:
                            break
                        tk = min(zrem, deg); es += tk * e; zrem -= tk
                    esums[bc] = es
                e_si_N = (esums["neumann"] - I_etf) / A_cell * 1e3
                e_si_D = (esums["dirichlet"] - I_etf) / A_cell * 1e3
                rec = dict(force="RATP", n_bar=nb, geom="sphere", Z=float(Z_t),
                           e_si_N_keV=float(e_si_N), e_si_D_keV=float(e_si_D),
                           e_si_mid_keV=float(0.5 * (e_si_N + e_si_D)))
                print(f"  RATP n={nb:.3f} sphere: e_si_N={e_si_N:+.3f}, e_si_D={e_si_D:+.3f} keV/nuc")
            else:
                a = 2.0 * det["R"]; Nz = 96; zg = np.arange(Nz) * (a / Nz)
                Bp_z = _periodic_1d_interp(det["xi"], det["Bp"], det["R"], zg)
                Up_z = _periodic_1d_interp(det["xi"], det["Up"], det["R"], zg)
                Wp_z = _periodic_1d_interp(det["xi"], det["Wp"], det["R"], zg)
                sp_no = slab_bloch_spectrum(a, Bp_z, Up_z, det["Yp"] * nb, W_z=Wp_z,
                                            include_so=False, M_pw=18, N_kz=16, N_kp=12,
                                            return_states=True, compute_mobility=False)
                sp_so = slab_bloch_spectrum(a, Bp_z, Up_z, det["Yp"] * nb, W_z=Wp_z,
                                            include_so=True, M_pw=18, N_kz=16, N_kp=12,
                                            return_states=True, compute_mobility=False)
                esum_no = (a / Nz) * float(np.sum(Bp_z * sp_no["tau_z"] + Up_z * sp_no["n_z"]))
                esum_so = (a / Nz) * float(np.sum(Bp_z * sp_so["tau_z"] + Up_z * sp_so["n_z"] + Wp_z * sp_so["J_z"]))
                rec = dict(force="RATP", n_bar=nb, geom="slab",
                           e_si_noSO_keV=float((esum_no - I_etf) / A_cell * 1e3),
                           e_si_SO_keV=float((esum_so - I_etf) / A_cell * 1e3))
                print(f"  RATP n={nb:.3f} slab  : e_si_noSO={rec['e_si_noSO_keV']:+.3f}, e_si_SO={rec['e_si_SO_keV']:+.3f} keV/nuc")
            si_list.append(rec)
    res["ratp_strutinsky_si"] = si_list

    # 1d. Profile-robustness audit of SkMs, NRAPR, SV-sym34 (SoftD + Bloch + sphere fallback)
    print("\n=== [1d] SoftD + Bloch audit of SkMs, NRAPR, SV-sym34 ===")
    other_softd = {}
    other_bloch = []
    for name, nlist, geoms in [
        ("SkMs", [0.066, 0.068, 0.070, 0.072, 0.074, 0.076], ("sphere", "rod", "slab", "tube")),
        ("NRAPR", [0.064, 0.066, 0.068, 0.070, 0.072], ("sphere", "rod", "slab", "tube")),
    ]:
        f = forces[name]
        prev = {g: None for g in geoms}
        rows = []
        print(f"  SoftD {name}:")
        for nb in nlist:
            eu = float(beta_eq_uniform(f, nb)["e"])
            gdict = {}; dets = {}
            best_g, best_e = "uniform", eu
            for g in geoms:
                d = optimize_etf_geom(f, g, nb, init_params=prev[g], n_pts=60,
                                      final_n_pts=140, kind="softd", include_so=True)
                if d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.02:
                    prev[g] = d["params"]
                dets[g] = d
                gdict[g] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}
                if d.get("converged") and d.get("is_inhom") and d["e"] < best_e:
                    best_g, best_e = g, float(d["e"])
            rows.append(dict(n_bar=nb, e_uniform=eu, winner=best_g,
                             de_u_keV=float((best_e - eu) * 1e3), geoms=gdict))
            msg = " ".join(
                f"{g[:3]}:{(gdict[g]['e'] - eu) * 1e3:+.2f}(g={gdict[g].get('classical_drip_gap', 0):+.2f})"
                for g in geoms if gdict[g].get("is_inhom")
            )
            print(f"    n={nb:.3f} win={best_g:7s} de_u={(best_e - eu) * 1e3:+6.2f}keV | {msg}")
            if best_g in ("sphere", "rod") and ((name == "SkMs" and nb >= 0.070) or (name == "NRAPR" and nb >= 0.066)):
                det = dets[best_g]
                if best_g == "rod":
                    sb = pasta2d_bloch_spectrum(f, det, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                else:
                    sb = pasta3d_bcc_bloch_spectrum(f, det, G_cut=1.45, N_grid=20, N_k=3)
                rec = dict(force=name, profile="softd", n_bar=nb, geom=best_g,
                           de_u_keV=float((det["e"] - eu) * 1e3),
                           mup_minus_Us=float(sb["mu_p_minus_Usaddle"]),
                           np_dil_tot=float(sb["np_dil_tot"]),
                           np_dil_above=float(sb["np_dil_above"]),
                           Z_above_frac=float(sb["Z_above_frac"]))
                other_bloch.append(rec)
                print(f"      -> SoftD Bloch {best_g}: mup-U={rec['mup_minus_Us']:+.4f} ab={rec['np_dil_above']:.2e} Zab={rec['Z_above_frac']:.4f}")
        other_softd[name] = rows

    # Cosws 3D-BCC sphere check for SkMs & NRAPR (confirming drip even if SI disfavors rod)
    sphere_fallback = []
    for name, nlist in [("SkMs", [0.070, 0.072, 0.074]), ("NRAPR", [0.066, 0.068, 0.070])]:
        f = forces[name]
        for nb in nlist:
            r = min(s1["etf_scans"][name], key=lambda x: abs(x["n_bar"] - nb))
            det = eval_etf_cell(f, "sphere", nb, r["geoms"]["sphere"]["params"],
                                n_pts=140, kind="cosws", include_so=True, return_details=True)
            s3 = pasta3d_bcc_bloch_spectrum(f, det, G_cut=1.45, N_grid=20, N_k=3)
            rec = dict(force=name, profile="cosws", n_bar=nb, geom="sphere",
                       de_u_keV=float((det["e"] - r["uniform"]["e"]) * 1e3),
                       cl_gap=float(det["classical_drip_gap"]),
                       mup_minus_Us=float(s3["mu_p_minus_Usaddle"]),
                       np_dil_tot=float(s3["np_dil_tot"]),
                       np_dil_above=float(s3["np_dil_above"]),
                       Z_above_frac=float(s3["Z_above_frac"]))
            sphere_fallback.append(rec)
            print(f"  cosws {name:5s} sph n={nb:.3f}: de_u={rec['de_u_keV']:+6.2f}keV BCC mup-U={rec['mup_minus_Us']:+.4f} ab={rec['np_dil_above']:.2e}")

    # SV-sym34 fine 3-profile sphere comparison (cosws, softd, strd; 0.060-0.065)
    sv_profiles = {}
    f_sv = forces["SV-sym34"]
    for kind in ("cosws", "softd", "strd"):
        prev = None
        pts = {}
        for nb in [0.056, 0.058, 0.060, 0.061, 0.062, 0.063, 0.064, 0.065, 0.066]:
            eu = float(beta_eq_uniform(f_sv, nb)["e"])
            d = optimize_etf_geom(f_sv, "sphere", nb, init_params=prev, n_pts=60,
                                  final_n_pts=140, kind=kind, include_so=True)
            if d.get("is_inhom") and d["e"] < eu + 0.005:
                prev = d["params"]
            pts[nb] = (d, eu)
        for nb in [0.065, 0.064, 0.063, 0.062, 0.061, 0.060]:
            d0, eu = pts[nb]
            nxt = round(nb + 0.001, 3)
            if nxt in pts and pts[nxt][0].get("is_inhom"):
                d1 = optimize_etf_geom(f_sv, "sphere", nb, init_params=pts[nxt][0]["params"],
                                       n_pts=60, final_n_pts=140, kind=kind, include_so=True)
                if d1.get("is_inhom") and d1["e"] < d0["e"]:
                    pts[nb] = (d1, eu)
        rows_sv = []
        for nb in [0.060, 0.061, 0.062, 0.063, 0.064, 0.065]:
            d, eu = pts[nb]
            s3 = pasta3d_bcc_bloch_spectrum(f_sv, d, G_cut=1.45, N_grid=20, N_k=3)
            rec = dict(
                n_bar=nb, profile=kind, de_u_keV=float((d["e"] - eu) * 1e3),
                R=float(d["R"]), Z=float(d["Z"]), cl_gap=float(d["classical_drip_gap"]),
                mup_minus_Us=float(s3["mu_p_minus_Usaddle"]),
                np_dil_tot=float(s3["np_dil_tot"]),
                np_dil_above=float(s3["np_dil_above"]),
                Z_above_frac=float(s3["Z_above_frac"]),
            )
            rows_sv.append(rec)
            print(f"  SV-sym34 {kind:5s} sph n={nb:.3f}: de_u={rec['de_u_keV']:+6.2f}keV cl={rec['cl_gap']:+.3f} "
                  f"BCC mup-U={rec['mup_minus_Us']:+.4f} ab={rec['np_dil_above']:.2e}")
        sv_profiles[kind] = rows_sv

    res["other_forces_softd_audit"] = other_softd
    res["other_forces_softd_bloch"] = other_bloch
    res["sphere_fallback_bloch"] = sphere_fallback
    res["svsym34_three_profile_audit"] = sv_profiles
    return res


def run_part2(forces, ft):
    res = {}
    f_ratp = forces["RATP"]

    # 2a. RATP 1D SC-HF slabs (SO=False and SO=True) at 0.082-0.086
    print("=== [2a] RATP 1D SC-HF slabs (0.082-0.086) ===")
    slab_list = []
    for nb in [0.082, 0.083, 0.084, 0.085, 0.086]:
        if nb == 0.082:
            eu = float(beta_eq_uniform(f_ratp, nb)["e"])
            det_s = optimize_etf_geom(f_ratp, "slab", nb, n_pts=60, final_n_pts=140,
                                      kind="cosws", include_so=True)
        else:
            row = [r for r in ft["fine_scans"]["RATP"] if abs(r["n_bar"] - nb) < 1e-4][0]
            eu = float(row["e_uniform"])
            det_s = eval_etf_cell(f_ratp, "slab", nb, row["geoms"]["slab"]["params"],
                                  n_pts=140, kind="cosws", return_details=True)
        a_etf = 2.0 * det_s["R"]
        Nz = 96
        z_g = np.arange(Nz) * (a_etf / Nz)
        inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], z_g)
        inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], z_g)
        for so in (False, True):
            sc = self_consistent_slab_hf(
                f_ratp, nb, a_etf, init_nn=inn, init_np=inp,
                M_pw=18, N_z=Nz, N_kz=16, N_kp=12,
                include_so=so, max_iter=90, mix=0.40, tol=2e-6,
            )
            pb = sc["proton_bloch"]
            rec = dict(
                force="RATP", n_bar=nb, include_so=so, a=float(sc["a"]),
                converged=bool(sc["converged"]), de_u_keV=float((sc["e"] - eu) * 1e3),
                etf_de_u_keV=float((det_s["e"] - eu) * 1e3),
                Yp=float(sc["Yp"]), mup_UR=float(pb["mu_p_minus_UR"]),
                npR_tot=float(pb["np_R_tot"]), npR_above=float(pb["np_R_above"]),
                Z_above_frac=float(pb["Z_above_frac"]),
                npc_over_np=float(pb["npc_z_over_np"]), top_occ_bw=float(pb["top_occ_bw"]),
            )
            slab_list.append(rec)
            print(f"  RATP slab n={nb:.3f} SO={str(so):5s}: conv={str(rec['converged']):5s} "
                  f"de_u={rec['de_u_keV']:+6.3f}keV (ETF {rec['etf_de_u_keV']:+6.3f}) "
                  f"mup-UR={rec['mup_UR']:+.4f} npR={rec['npR_tot']:.5f} ab={rec['npR_above']:.2e} bw={rec['top_occ_bw']:.3f}")
    res["ratp_sc_slab"] = slab_list

    # 2b. RATP 2D-hex SC-HF tubes (SO=False and ETF-SO) at 0.083-0.086
    print("\n=== [2b] RATP 2D-hex SC-HF tubes (SO=False and ETF-SO, 0.083-0.086) ===")
    tube_no_so = []
    tube_etf_so = []
    for nb in [0.083, 0.084, 0.085, 0.086]:
        row = [r for r in ft["fine_scans"]["RATP"] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f_ratp, "tube", nb, row["geoms"]["tube"]["params"],
                            n_pts=140, kind="cosws", return_details=True)
        out_f = self_consistent_tube_2d_hf(f_ratp, det, G_cut=1.8, N_grid=32, N_k=4,
                                           max_iter=85, mix=0.35, tol=2e-6, include_so_etf=False)
        out_f["etf_de_u_keV"] = float((det["e"] - row["e_uniform"]) * 1e3)
        tube_no_so.append(out_f)
        print(f"  RATP tube n={nb:.3f} SO=False : conv={str(out_f['converged']):5s} "
              f"de_u={out_f['de_u_keV']:+6.3f}keV (ETF {out_f['etf_de_u_keV']:+6.3f}) "
              f"mup-Uc={out_f['mu_p_minus_Ucav']:+.4f} np0={out_f['np_cav_tot']:.5f} ab={out_f['np_cav_above']:.2e} tr={out_f['trace_relerr']:.2e}")

        out_t = self_consistent_tube_2d_hf(f_ratp, det, G_cut=1.8, N_grid=32, N_k=4,
                                           max_iter=85, mix=0.35, tol=2e-6, include_so_etf=True)
        out_t["etf_de_u_keV"] = float((det["e"] - row["e_uniform"]) * 1e3)
        tube_etf_so.append(out_t)
        print(f"  RATP tube n={nb:.3f} ETF-SO   : conv={str(out_t['converged']):5s} "
              f"de_u={out_t['de_u_keV']:+6.3f}keV (ETF {out_t['etf_de_u_keV']:+6.3f}) "
              f"mup-Uc={out_t['mu_p_minus_Ucav']:+.4f} np0={out_t['np_cav_tot']:.5f} ab={out_t['np_cav_above']:.2e} tr={out_t['trace_relerr']:.2e}")
    res["ratp_sc_tube_2d_hf"] = tube_no_so
    res["ratp_sc_tube_2d_hf_so_etf"] = tube_etf_so

    # 2c. Higher-cutoff convergence checks (G_cut=2.0, N_grid=36, N_k=5) at 0.084, 0.085, 0.086
    print("\n=== [2c] Higher-cutoff 2D SC-HF ETF-SO checks (2.0/36/5) ===")
    conv_hi = []
    for nb in [0.084, 0.085, 0.086]:
        row = [r for r in ft["fine_scans"]["RATP"] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f_ratp, "tube", nb, row["geoms"]["tube"]["params"],
                            n_pts=140, kind="cosws", return_details=True)
        out_hi = self_consistent_tube_2d_hf(f_ratp, det, G_cut=2.0, N_grid=36, N_k=5,
                                            max_iter=55, mix=0.35, tol=2e-6, include_so_etf=True)
        out_hi["etf_de_u_keV"] = float((det["e"] - row["e_uniform"]) * 1e3)
        conv_hi.append(out_hi)
        print(f"  RATP tube n={nb:.3f} (2.0/36/5, nG={out_hi['nG']}): conv={out_hi['converged']} "
              f"de_u={out_hi['de_u_keV']:+.3f}keV mup-Uc={out_hi['mu_p_minus_Ucav']:+.4f} "
              f"np0={out_hi['np_cav_tot']:.5f} ab={out_hi['np_cav_above']:.2e} tr={out_hi['trace_relerr']:.2e}")
    res["ratp_sc_tube_2d_conv_hi"] = conv_hi
    return res


def run_rod_sc(forces, s1):
    print("\n=== [3] Full 2D-hex SC-HF rods (ETF-SO) for SkMs & NRAPR ===")
    rod_sc = []
    for name, nlist in [("SkMs", [0.070, 0.072, 0.074]), ("NRAPR", [0.066, 0.068, 0.070])]:
        f = forces[name]
        for nb in nlist:
            r = min(s1["etf_scans"][name], key=lambda x: abs(x["n_bar"] - nb))
            det = eval_etf_cell(f, "rod", nb, r["geoms"]["rod"]["params"],
                                n_pts=140, kind="cosws", include_so=True, return_details=True)
            out_r = self_consistent_tube_2d_hf(f, det, G_cut=1.8, N_grid=32, N_k=4,
                                               max_iter=75, mix=0.35, tol=2e-6, include_so_etf=True)
            out_r["etf_de_u_keV"] = float((det["e"] - r["uniform"]["e"]) * 1e3)
            out_r["mu_p_minus_Usaddle"] = out_r["mu_p_minus_Ucav"]
            out_r["np_saddle_tot"] = out_r["np_cav_tot"]
            out_r["np_saddle_above"] = out_r["np_cav_above"]
            rod_sc.append(out_r)
            print(f"  {name:5s} rod n={nb:.3f} (ETF-SO): conv={str(out_r['converged']):5s} "
                  f"de_u={out_r['de_u_keV']:+6.2f}keV (ETF {out_r['etf_de_u_keV']:+6.2f}) "
                  f"mup-Us={out_r['mu_p_minus_Usaddle']:+.4f} np_s={out_r['np_saddle_tot']:.5f} "
                  f"ab={out_r['np_saddle_above']:.2e} tr={out_r['trace_relerr']:.2e}")
    rod_conv = []
    for name, nb in [("SkMs", 0.070), ("NRAPR", 0.066)]:
        f = forces[name]
        r = min(s1["etf_scans"][name], key=lambda x: abs(x["n_bar"] - nb))
        det = eval_etf_cell(f, "rod", nb, r["geoms"]["rod"]["params"],
                            n_pts=140, kind="cosws", include_so=True, return_details=True)
        out_hi = self_consistent_tube_2d_hf(f, det, G_cut=2.0, N_grid=36, N_k=5,
                                            max_iter=55, mix=0.35, tol=2e-6, include_so_etf=True)
        out_hi["etf_de_u_keV"] = float((det["e"] - r["uniform"]["e"]) * 1e3)
        out_hi["mu_p_minus_Usaddle"] = out_hi["mu_p_minus_Ucav"]
        out_hi["np_saddle_tot"] = out_hi["np_cav_tot"]
        out_hi["np_saddle_above"] = out_hi["np_cav_above"]
        rod_conv.append(out_hi)
        print(f"  {name:5s} rod n={nb:.3f} (2.0/36/5, nG={out_hi['nG']}): conv={str(out_hi['converged']):5s} "
              f"de_u={out_hi['de_u_keV']:+6.2f}keV mup-Us={out_hi['mu_p_minus_Usaddle']:+.4f} "
              f"np_s={out_hi['np_saddle_tot']:.5f} ab={out_hi['np_saddle_above']:.2e} tr={out_hi['trace_relerr']:.2e}")
    return {"rod_sc_2d_hf_so_etf": rod_sc, "rod_sc_2d_conv_hi": rod_conv}


def run_bcc_nk5(forces, ft, s1, rev, ratp_softd_scan):
    print("\n=== [4] 3D-BCC N_k=3,4,5 convergence checks ===")
    rows = []
    # SV-sym34 cosws spheres 0.062, 0.064
    for nb in (0.062, 0.064):
        r = min(s1["etf_scans"]["SV-sym34"], key=lambda x: abs(x["n_bar"] - nb))
        det = eval_etf_cell(forces["SV-sym34"], "sphere", nb, r["geoms"]["sphere"]["params"],
                            n_pts=140, kind="cosws", include_so=True, return_details=True)
        for Nk in (3, 4, 5):
            s3 = pasta3d_bcc_bloch_spectrum(forces["SV-sym34"], det, G_cut=1.45, N_grid=20, N_k=Nk)
            rows.append(dict(force="SV-sym34", geom="sphere", profile="cosws", n_bar=nb, N_k=Nk,
                             mup_U=float(s3["mu_p_minus_Usaddle"]), np_dil=float(s3["np_dil_tot"]),
                             ab=float(s3["np_dil_above"]), Zab=float(s3["Z_above_frac"]), bw=float(s3["top_occ_bw"])))
    # RATP SoftD bubble 0.086
    r86 = [r for r in ratp_softd_scan if abs(r["n_bar"] - 0.086) < 1e-4][0]
    det86 = eval_etf_cell(forces["RATP"], "bubble", 0.086, r86["geoms"]["bubble"]["params"],
                          n_pts=140, kind="softd", include_so=True, return_details=True)
    for Nk in (3, 4, 5):
        s3 = pasta3d_bcc_bloch_spectrum(forces["RATP"], det86, G_cut=1.45, N_grid=20, N_k=Nk)
        rows.append(dict(force="RATP", geom="bubble", profile="softd", n_bar=0.086, N_k=Nk,
                         mup_U=float(s3["mu_p_minus_Usaddle"]), np_dil=float(s3["np_dil_tot"]),
                         ab=float(s3["np_dil_above"]), Zab=float(s3["Z_above_frac"]), bw=float(s3["top_occ_bw"])))
    # RATP cosws bubble 0.087
    r87 = [r for r in ft["fine_scans"]["RATP"] if abs(r["n_bar"] - 0.087) < 1e-4][0]
    det87 = eval_etf_cell(forces["RATP"], "bubble", 0.087, r87["geoms"]["bubble"]["params"],
                          n_pts=140, kind="cosws", include_so=True, return_details=True)
    for Nk in (3, 4, 5):
        s3 = pasta3d_bcc_bloch_spectrum(forces["RATP"], det87, G_cut=1.45, N_grid=20, N_k=Nk)
        rows.append(dict(force="RATP", geom="bubble", profile="cosws", n_bar=0.087, N_k=Nk,
                         mup_U=float(s3["mu_p_minus_Usaddle"]), np_dil=float(s3["np_dil_tot"]),
                         ab=float(s3["np_dil_above"]), Zab=float(s3["Z_above_frac"]), bw=float(s3["top_occ_bw"])))
    # SLy4 SoftD bubble 0.080 & BSk26 SoftD bubble 0.083, 0.085
    for name, nb in [("SLy4", 0.080), ("BSk26", 0.083), ("BSk26", 0.085)]:
        rb = [r for r in rev["softd_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
        detb = eval_etf_cell(forces[name], "bubble", nb, rb["geoms"]["bubble"]["params"],
                             n_pts=140, kind="softd", include_so=True, return_details=True)
        for Nk in (3, 4, 5):
            s3 = pasta3d_bcc_bloch_spectrum(forces[name], detb, G_cut=1.45, N_grid=20, N_k=Nk)
            rows.append(dict(force=name, geom="bubble", profile="softd", n_bar=nb, N_k=Nk,
                             mup_U=float(s3["mu_p_minus_Usaddle"]), np_dil=float(s3["np_dil_tot"]),
                             ab=float(s3["np_dil_above"]), Zab=float(s3["Z_above_frac"]), bw=float(s3["top_occ_bw"])))
    for x in rows:
        print(f"  {x['force']:8s} {x['profile']:5s} {x['geom']:6s} n={x['n_bar']:.3f} Nk={x['N_k']}: mup-U={x['mup_U']:+.4f} ab={x['ab']:.2e} Zab={x['Zab']:.4f}")
    return {"bcc_nk5_conv": rows}


def run_cell_relax(forces, ft):
    print("\n=== [5] SC-HF cell-size variational relaxation (R/R_etf = 0.90..1.10) ===")
    out_list = []
    for name, nlist in [("RATP", [0.084, 0.085]), ("BSk24", [0.080]), ("BSk26", [0.083]), ("SLy4", [0.079])]:
        f = forces[name]
        for nb in nlist:
            row = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
            eu = float(row["e_uniform"])
            det_s = eval_etf_cell(f, "slab", nb, row["geoms"]["slab"]["params"], n_pts=140, kind="cosws", return_details=True)
            a0 = 2.0 * det_s["R"]; Nz = 96
            s_rows = []
            for fac in (0.90, 0.95, 1.00, 1.05, 1.10):
                a_try = a0 * fac
                zg = np.arange(Nz) * (a_try / Nz)
                inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], zg * (det_s["R"] / (0.5 * a_try)))
                inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], zg * (det_s["R"] / (0.5 * a_try)))
                inn *= (1 - det_s["Yp"]) * nb / np.mean(inn)
                inp *= det_s["Yp"] * nb / np.mean(inp)
                sc = self_consistent_slab_hf(f, nb, a_try, init_nn=inn, init_np=inp, M_pw=18, N_z=Nz,
                                             N_kz=16, N_kp=12, include_so=True, max_iter=90, mix=0.40, tol=2e-6)
                pb = sc["proton_bloch"]
                s_rows.append(dict(fac=fac, a=float(a_try), conv=bool(sc["converged"]),
                                   de_u_keV=float((sc["e"] - eu) * 1e3), mup_UR=float(pb["mu_p_minus_UR"]), ab=float(pb["np_R_above"])))
            det_t = eval_etf_cell(f, "tube", nb, row["geoms"]["tube"]["params"], n_pts=140, kind="cosws", return_details=True)
            R0 = float(det_t["R"])
            t_rows = []
            for fac in (0.90, 0.95, 1.00, 1.05, 1.10):
                det_sc = dict(det_t); det_sc["R"] = R0 * fac; det_sc["xi"] = det_t["xi"] * fac
                ot = self_consistent_tube_2d_hf(f, det_sc, G_cut=1.8, N_grid=32, N_k=4,
                                                max_iter=75, mix=0.35, tol=2e-6, include_so_etf=True)
                t_rows.append(dict(fac=fac, R=float(R0 * fac), conv=bool(ot["converged"]),
                                   de_u_keV=float(ot["de_u_keV"]), mup_Uc=float(ot["mu_p_minus_Ucav"]), ab=float(ot["np_cav_above"])))
            out_list.append(dict(force=name, n_bar=nb, slab=s_rows, tube=t_rows))
    return {"cell_size_relaxation": out_list}


def run_coul_ex_and_rod_relax(forces, ft, s1):
    from dataclasses import replace
    from run_supplements import beta_eq_uniform_with_coul_ex
    coul_rows = []
    for name, nlist in [("RATP", [0.083, 0.084, 0.085, 0.086]), ("BSk24", [0.079, 0.080, 0.081])]:
        f_ex = replace(forces[name], drop_coul_ex=False)
        for nb in nlist:
            r_no = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
            eu_ex, _ = beta_eq_uniform_with_coul_ex(f_ex, nb)
            ge = {}
            for g in ("slab", "tube", "bubble"):
                d = optimize_etf_geom(f_ex, g, nb, init_params=r_no["geoms"][g].get("params"),
                                      n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
                ge[g] = dict(de_u_keV=float((d["e"] - eu_ex) * 1e3), gap=float(d["classical_drip_gap"]),
                             is_inhom=bool(d["is_inhom"]))
                if g == "tube" and d["is_inhom"]:
                    sb = pasta2d_bloch_spectrum(f_ex, d, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                    ge[g]["bloch_mup_Uc"] = float(sb["mu_p_minus_Usaddle"])
                    ge[g]["bloch_ab"] = float(sb["np_dil_above"])
            win = min(("slab", "tube", "bubble"), key=lambda g: ge[g]["de_u_keV"] if ge[g]["is_inhom"] else 999)
            if ge[win]["de_u_keV"] > 0:
                win = "uniform"
            coul_rows.append(dict(force=name, n_bar=nb, winner_ex=win, winner_no=r_no["winner"], geoms=ge,
                                  slab_minus_tube_ex_keV=float(ge["slab"]["de_u_keV"] - ge["tube"]["de_u_keV"]),
                                  slab_minus_tube_no_keV=float((r_no["geoms"]["slab"]["e"] - r_no["geoms"]["tube"]["e"]) * 1e3)))
    rod_rel = []
    for name, nb in [("SkMs", 0.070), ("NRAPR", 0.066)]:
        f = forces[name]
        r = min(s1["etf_scans"][name], key=lambda x: abs(x["n_bar"] - nb))
        det = eval_etf_cell(f, "rod", nb, r["geoms"]["rod"]["params"], n_pts=140, kind="cosws", include_so=True, return_details=True)
        R0 = float(det["R"]); r_rows = []
        for fac in (0.90, 0.95, 1.00, 1.05, 1.10):
            det_sc = dict(det); det_sc["R"] = R0 * fac; det_sc["xi"] = det["xi"] * fac
            ot = self_consistent_tube_2d_hf(f, det_sc, G_cut=1.8, N_grid=32, N_k=4, max_iter=75, mix=0.35, tol=2e-6, include_so_etf=True)
            r_rows.append(dict(fac=fac, R=float(R0 * fac), conv=bool(ot["converged"]),
                               de_u_keV=float(ot["de_u_keV"]), mup_Us=float(ot["mu_p_minus_Ucav"]), ab=float(ot["np_cav_above"])))
        rod_rel.append(dict(force=name, n_bar=nb, rod=r_rows))
    return {"coul_ex_phase_comp": coul_rows, "rod_cell_relax": rod_rel}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["1", "2", "rod_sc", "bcc_nk5", "cell_relax", "merge", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    out_path = os.path.join(DATA_DIR, "ratp_checks.json")
    p1_path = os.path.join(DATA_DIR, "_ratp_part1.json")
    p2_path = os.path.join(DATA_DIR, "_ratp_part2.json")

    if args.part == "merge":
        out = {}
        with open(p1_path) as fp:
            out.update(json.load(fp))
        with open(p2_path) as fp:
            out.update(json.load(fp))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        os.remove(p1_path)
        os.remove(p2_path)
        print(f"Merged into {out_path} ({os.path.getsize(out_path)/1024:.1f} KB)")
        return

    forces = get_forces()
    with open(os.path.join(DATA_DIR, "fine_transitions.json")) as fp:
        ft = json.load(fp)
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    with open(os.path.join(DATA_DIR, "revision_checks.json")) as fp:
        rev = json.load(fp)

    if args.part == "1":
        out = run_part1(forces, ft, s1)
        with open(p1_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {p1_path} in {time.time() - t0:.1f}s")
    elif args.part == "2":
        out = run_part2(forces, ft)
        with open(p2_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {p2_path} in {time.time() - t0:.1f}s")
    elif args.part == "rod_sc":
        out = json.load(open(out_path)) if os.path.exists(out_path) else {}
        out.update(run_rod_sc(forces, s1))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Updated {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time() - t0:.1f}s")
    elif args.part == "bcc_nk5":
        out = json.load(open(out_path)) if os.path.exists(out_path) else {}
        out.update(run_bcc_nk5(forces, ft, s1, rev, out["ratp_softd_scan"]))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Updated {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time() - t0:.1f}s")
    elif args.part == "cell_relax":
        out = json.load(open(out_path)) if os.path.exists(out_path) else {}
        out.update(run_cell_relax(forces, ft))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Updated {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time() - t0:.1f}s")
    else:
        out = {}
        out.update(run_part1(forces, ft, s1))
        out.update(run_part2(forces, ft))
        out.update(run_rod_sc(forces, s1))
        out.update(run_bcc_nk5(forces, ft, s1, rev, out["ratp_softd_scan"]))
        out.update(run_cell_relax(forces, ft))
        out.update(run_coul_ex_and_rod_relax(forces, ft, s1))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
