"""Targeted verification and uncertainty checks addressing peer review points
for PC-003731:
  1. SoftD profile (Eqs. 14, 16 of Shchechilin et al. 2024, arXiv:2404.04020)
     comparison against cosws in 2nd-order ETF (BSk24, BSk26, SLy4) plus 2D-hex
     and 3D-BCC Floquet-Bloch on SoftD inverted phases.
  2. Full 2D hexagonal self-consistent Skyrme HF + Floquet-Bloch (SO=False) for
     winning tube phases (BSk24, BSk26, SLy4, RATP), directly compared against
     1D self-consistent slab HF + Bloch at identical densities (incl. BSk24
     0.079, BSk26 0.083-0.084, SLy4 0.079) plus cutoff/k-mesh convergence check.
  3. Direct literature comparison against arXiv:2309.01591 and arXiv:2404.04020:
     cell-border potential U_p(xi=R) vs cavity-center U_p(xi=0) in inverted
     phases, include_so in 2D frozen-ETF field construction, and non-SC vs
     SC-HF (SO=Off/On) density/potential decomposition in BSk24 slabs.
  4. Threshold sub-barrier tunneling bandwidths for SkMs (2D-hex rod), NRAPR
     (2D-hex rod), and SV-sym34 (3D-BCC sphere & radial WS).

Supports --part 1, --part 2, or --part all (default) so parts can be run
sequentially (reproduce.sh) or merged from parallel runs.
"""

import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import get_forces, beta_eq_uniform
from etf_pasta import profile_f_d1_d2, optimize_etf_geom, eval_etf_cell
from bloch_proton import (
    _periodic_1d_interp, slab_bloch_spectrum, self_consistent_slab_hf,
    pasta2d_bloch_spectrum, sphere_ws_radial_bands, pasta3d_bcc_bloch_spectrum,
    self_consistent_tube_2d_hf
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def run_part1(forces, ft):
    res = {}

    # 1a. SoftD analytic derivative verification
    xi_t = np.linspace(0.5, 11.5, 25)
    f0, f1, f2 = profile_f_d1_d2(xi_t, 12.0, 6.3, 0.72, kind="softd")
    h = 1e-5
    fp, _, _ = profile_f_d1_d2(xi_t + h, 12.0, 6.3, 0.72, kind="softd")
    fm, _, _ = profile_f_d1_d2(xi_t - h, 12.0, 6.3, 0.72, kind="softd")
    res["softd_deriv_check"] = dict(
        err_d1=float(np.max(np.abs(f1 - (fp - fm) / (2.0 * h)))),
        err_d2=float(np.max(np.abs(f2 - (fp - 2.0 * f0 + fm) / (h * h)))),
    )
    print(f"[1a] SoftD deriv check: d1={res['softd_deriv_check']['err_d1']:.2e}, d2={res['softd_deriv_check']['err_d2']:.2e}")

    # 1b. Cell-border U_p(R) vs cavity-center U_p(0) on winning inverted phases (2309.01591 / 2404.04020 comparison)
    cb_list = []
    for name in ("BSk24", "BSk26", "SLy4", "RATP"):
        f = forces[name]
        for row in ft["fine_scans"][name]:
            g = row["winner"]
            if g not in ("tube", "bubble"):
                continue
            nb = row["n_bar"]
            det = eval_etf_cell(f, g, nb, row["geoms"][g]["params"], n_pts=140, kind="cosws", return_details=True)
            sb = [x for x in ft["winning_inverted_bloch"] if x["force"] == name and abs(x["n_bar"] - nb) < 1e-4 and x["geom"] == g][0]
            U_cav = float(det["Up"][0])
            U_border = float(det["Up"][-1])
            mup_bloch = float(sb["mu_p"])
            rec = dict(
                force=name, n_bar=nb, geom=g,
                mup_bloch_minus_Uborder=float(mup_bloch - U_border),
                mup_bloch_minus_Ucav=float(sb["mu_p_minus_Usaddle"]),
                cl_mup_minus_Uborder=float(det["mu_p_beta"] - U_border),
                cl_mup_minus_Ucav=float(det["classical_drip_gap"]),
                np_cav_tot=float(sb["np_dil_tot"]),
                np_cav_above=float(sb["np_dil_above"]),
            )
            cb_list.append(rec)
    res["cell_border_vs_cavity"] = cb_list
    print(f"[1b] Cell-border vs cavity-center computed for {len(cb_list)} winning inverted points.")

    # 1c. Effect of include_so=True vs False in 2D frozen-ETF Bloch field construction
    so2d_list = []
    for name, nb in [("BSk24", 0.080), ("BSk24", 0.081), ("BSk26", 0.084), ("BSk26", 0.085), ("SLy4", 0.079), ("SLy4", 0.080), ("RATP", 0.086)]:
        f = forces[name]
        row = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f, "tube", nb, row["geoms"]["tube"]["params"], n_pts=140, kind="cosws", include_so=True, return_details=True)
        s_f = pasta2d_bloch_spectrum(f, det, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16, include_so=False)
        s_t = pasta2d_bloch_spectrum(f, det, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16, include_so=True)
        so2d_list.append(dict(
            force=name, n_bar=nb,
            mup_Uc_soF=float(s_f["mu_p_minus_Usaddle"]),
            mup_Uc_soT=float(s_t["mu_p_minus_Usaddle"]),
            shift_MeV=float(s_t["mu_p_minus_Usaddle"] - s_f["mu_p_minus_Usaddle"]),
            ab_soF=float(s_f["np_dil_above"]), ab_soT=float(s_t["np_dil_above"]),
        ))
    res["tube_so_in_U_check"] = so2d_list
    print(f"[1c] 2D frozen-ETF include_so check done ({len(so2d_list)} pts).")

    # 1d. SoftD profile ETF scan (slab, tube, bubble) + Bloch on SoftD winning inverted phases
    softd_scans = {}
    softd_bloch = []
    specs = {
        "BSk24": [0.078, 0.079, 0.080, 0.081, 0.082],
        "BSk26": [0.082, 0.083, 0.084, 0.085, 0.086],
        "SLy4":  [0.078, 0.079, 0.080, 0.081],
    }
    for name, nlist in specs.items():
        f = forces[name]
        prev = {g: None for g in ("slab", "tube", "bubble")}
        rows = []
        print(f"[1d] SoftD ETF scan: {name}")
        for nb in nlist:
            eu = float(beta_eq_uniform(f, nb)["e"])
            gdict = {}
            best_g, best_e, best_d = "uniform", eu, None
            for g in ("slab", "tube", "bubble"):
                d = optimize_etf_geom(f, g, nb, init_params=prev[g], n_pts=60, final_n_pts=140, kind="softd", include_so=True)
                if d.get("converged") and d.get("is_inhom") and d["e"] < eu + 0.02:
                    prev[g] = d["params"]
                gdict[g] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}
                if d.get("converged") and d.get("is_inhom") and d["e"] < best_e:
                    best_g, best_e, best_d = g, float(d["e"]), d
            rows.append(dict(n_bar=nb, e_uniform=eu, winner=best_g, de_u_keV=float((best_e - eu) * 1e3), geoms=gdict))
            print(f"  SoftD {name} n={nb:.3f} win={best_g:7s} de_u={(best_e-eu)*1e3:+6.2f}keV | "
                  + " ".join(f"{g[0]}:{(gdict[g]['e']-eu)*1e3:+.2f}(g={gdict[g].get('classical_drip_gap',0):+.2f})"
                             for g in ("slab", "tube", "bubble") if gdict[g].get("is_inhom")))
            if best_g in ("tube", "bubble") and best_d is not None:
                if best_g == "tube":
                    sb = pasta2d_bloch_spectrum(f, best_d, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                else:
                    sb = pasta3d_bcc_bloch_spectrum(f, best_d, G_cut=1.45, N_grid=20, N_k=3)
                sb["profile"] = "softd"
                sb["de_u_keV"] = float((best_e - eu) * 1e3)
                sb["etf_classical_gap"] = float(best_d["classical_drip_gap"])
                softd_bloch.append(sb)
                print(f"     -> SoftD Bloch {best_g}: mup-Uc={sb['mu_p_minus_Usaddle']:+.3f} np0={sb['np_dil_tot']:.5f}(ab={sb['np_dil_above']:.5f}) bw={sb['top_occ_bw']:.3f}")
        softd_scans[name] = rows
    res["softd_scans"] = softd_scans
    res["softd_inverted_bloch"] = softd_bloch

    # 1e. Point 3: threshold bandwidths for SkMs (rod), NRAPR (rod), SV-sym34 (sphere)
    bw_list = []
    print("[1e] Threshold bandwidths (Point 3):")
    for name, geom, nlist in [
        ("SkMs", "rod", [0.066, 0.067, 0.068, 0.069]),
        ("NRAPR", "rod", [0.062, 0.063, 0.064, 0.065]),
        ("SV-sym34", "sphere", [0.058, 0.060, 0.061, 0.062, 0.063]),
    ]:
        f = forces[name]
        prev = None
        for nb in nlist:
            det = optimize_etf_geom(f, geom, nb, init_params=prev, n_pts=60, final_n_pts=140, kind="cosws", include_so=True)
            if det.get("is_inhom"):
                prev = det["params"]
            if geom == "rod":
                s2 = pasta2d_bloch_spectrum(f, det, lattice="hex", G_cut=2.2, N_grid=44, N_k=6, N_kz=16)
                rec = dict(
                    force=name, geom=geom, n_bar=nb,
                    mup_minus_Us=float(s2["mu_p_minus_Usaddle"]),
                    np_dil_tot=float(s2["np_dil_tot"]),
                    np_dil_above=float(s2["np_dil_above"]),
                    top_occ_bw=float(s2["top_occ_bw"]),
                    npc_over_np=float(s2["npc_perp_over_np"]),
                )
            else:
                sws = sphere_ws_radial_bands(det, l_max=10, N_r=160)
                s3 = pasta3d_bcc_bloch_spectrum(f, det, G_cut=1.45, N_grid=20, N_k=3)
                rec = dict(
                    force=name, geom=geom, n_bar=nb,
                    mup_minus_Us=float(s3["mu_p_minus_Usaddle"]),
                    np_dil_tot=float(s3["np_dil_tot"]),
                    np_dil_above=float(s3["np_dil_above"]),
                    top_occ_bw=float(s3["top_occ_bw"]),
                    npc_over_np=float(s3["npc_over_np"]),
                    ws_mup_UN=float(sws["neumann"]["mu_p_minus_Udil"]),
                    ws_mup_UD=float(sws["dirichlet"]["mu_p_minus_Udil"]),
                    ws_bw=float(sws["neumann"]["last_level_bw"]),
                )
            bw_list.append(rec)
            print(f"  {name:8s} {geom:6s} n={nb:.3f}: mup-U={rec['mup_minus_Us']:+.3f} ab={rec['np_dil_above']:.5f} bw={rec['top_occ_bw']:.3f} npc={rec['npc_over_np']:.4f}")
    res["threshold_bandwidths"] = bw_list

    # 1f. StrD sphere drip-onset check for BSk24 (0.076-0.078) and BSk26 (0.078-0.080) vs 2309.01591 Table 2
    strd_sph = []
    print("[1f] StrD sphere drip onset (vs 2309.01591 Table 2):")
    for name, nlist in [("BSk24", [0.076, 0.077, 0.078]), ("BSk26", [0.078, 0.079, 0.080])]:
        f = forces[name]
        prev = None
        for nb in nlist:
            d = optimize_etf_geom(f, "sphere", nb, init_params=prev, n_pts=60, final_n_pts=140, kind="strd", include_so=True)
            if d.get("is_inhom"):
                prev = d["params"]
            sws = sphere_ws_radial_bands(d, l_max=10, N_r=160)
            rec = dict(
                force=name, n_bar=nb, profile="strd",
                de_u_keV=float(d["de_from_uniform"] * 1e3),
                cl_gap=float(d["classical_drip_gap"]),
                ws_mup_UN=float(sws["neumann"]["mu_p_minus_Udil"]),
                ws_mup_UD=float(sws["dirichlet"]["mu_p_minus_Udil"]),
            )
            strd_sph.append(rec)
            print(f"  StrD {name} sph n={nb:.3f}: cl_gap={rec['cl_gap']:+.2f} WS_N={rec['ws_mup_UN']:+.3f} WS_D={rec['ws_mup_UD']:+.3f}")
    res["strd_sphere_drip_check"] = strd_sph
    # 1g. 3D-BCC N_k=5 convergence check on BSk24 bubble n=0.082 (extending fine_transitions.json N_k=3,4)
    f24 = forces["BSk24"]
    r82 = [r for r in ft["fine_scans"]["BSk24"] if abs(r["n_bar"] - 0.082) < 1e-4][0]
    det82 = eval_etf_cell(f24, "bubble", 0.082, r82["geoms"]["bubble"]["params"], n_pts=140, kind="cosws", return_details=True)
    b_nk5 = pasta3d_bcc_bloch_spectrum(f24, det82, G_cut=1.45, N_grid=20, N_k=5)
    res["bsk24_bubble_nk5_conv"] = dict(
        force="BSk24", geom="bubble", n_bar=0.082, G_cut=1.45, N_grid=20, N_k=5,
        nG=b_nk5["nG"], n_k_ibz=b_nk5["n_k_ibz"],
        mup_Ucav=float(b_nk5["mu_p_minus_Usaddle"]),
        np_cav=float(b_nk5["np_dil_tot"]),
        ab=float(b_nk5["np_dil_above"]),
        bw=float(b_nk5["top_occ_bw"]),
    )
    print(f"[1g] BSk24 bubble n=0.082 N_k=5: mup-Uc={b_nk5['mu_p_minus_Usaddle']:+.5f} np0={b_nk5['np_dil_tot']:.6f} ab={b_nk5['np_dil_above']:.6f} bw={b_nk5['top_occ_bw']:.4f}")
    return res


def run_part2(forces, ft):
    res = {}

    # 2a. SC-HF slabs at transition points (BSk24 0.079, BSk26 0.083, 0.084, SLy4 0.079)
    slab_tr = []
    print("[2a] SC-HF slabs at transition points:")
    for name, nb in [("BSk24", 0.079), ("BSk26", 0.083), ("BSk26", 0.084), ("SLy4", 0.079)]:
        f = forces[name]
        row = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
        eu = float(row["e_uniform"])
        det_s = eval_etf_cell(f, "slab", nb, row["geoms"]["slab"]["params"], n_pts=140, kind="cosws", return_details=True)
        a_etf = 2.0 * det_s["R"]
        Nz = 96
        z_g = np.arange(Nz) * (a_etf / Nz)
        inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], z_g)
        inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], z_g)
        for so in (False, True):
            sc = self_consistent_slab_hf(
                f, nb, a_etf, init_nn=inn, init_np=inp,
                M_pw=18, N_z=Nz, N_kz=16, N_kp=12,
                include_so=so, max_iter=90, mix=0.40, tol=2e-6
            )
            pb = sc["proton_bloch"]
            rec = dict(
                force=name, n_bar=nb, include_so=so, a=float(sc["a"]),
                converged=bool(sc["converged"]), de_u_keV=float((sc["e"] - eu) * 1e3),
                Yp=float(sc["Yp"]), mup_UR=float(pb["mu_p_minus_UR"]),
                npR_tot=float(pb["np_R_tot"]), npR_above=float(pb["np_R_above"]),
                npc_over_np=float(pb["npc_z_over_np"]), top_occ_bw=float(pb["top_occ_bw"]),
            )
            slab_tr.append(rec)
            print(f"  {name:5s} n={nb:.3f} SO={str(so):5s}: de_u={rec['de_u_keV']:+6.2f}keV mup-UR={rec['mup_UR']:+.3f} ab={rec['npR_above']:.5f} bw={rec['top_occ_bw']:.3f}")
    res["sc_slab_transitions"] = slab_tr

    # 2b. Full 2D hexagonal SC-HF + Bloch (SO=False) for winning tubes + convergence check
    tube_sc = []
    print("[2b] Full 2D-hex SC-HF + Bloch (SO=False) for winning tubes:")
    for name, nb in [
        ("BSk24", 0.079), ("BSk24", 0.080), ("BSk24", 0.081),
        ("BSk26", 0.083), ("BSk26", 0.084), ("BSk26", 0.085),
        ("SLy4", 0.079), ("SLy4", 0.080), ("RATP", 0.086),
    ]:
        f = forces[name]
        row = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f, "tube", nb, row["geoms"]["tube"]["params"], n_pts=140, kind="cosws", return_details=True)
        out_t = self_consistent_tube_2d_hf(f, det, G_cut=1.8, N_grid=32, N_k=4, max_iter=85, mix=0.35, tol=2e-6)
        out_t["etf_de_u_keV"] = float((det["e"] - row["e_uniform"]) * 1e3)
        tube_sc.append(out_t)
        print(f"  {name:5s} n={nb:.3f}: conv={str(out_t['converged']):5s} de_u={out_t['de_u_keV']:+6.2f}keV (ETF {out_t['etf_de_u_keV']:+6.2f}) "
              f"mup-Uc={out_t['mu_p_minus_Ucav']:+.3f} np0={out_t['np_cav_tot']:.5f}(ab={out_t['np_cav_above']:.5f}) tr={out_t['trace_relerr']:.2e}")
    res["sc_tube_2d_hf"] = tube_sc

    # 2c. Convergence check on BSk24 n=0.080 2D-hex SC-HF tube beyond relied-on (1.8/32/4 -> 2.0/36/5)
    f24 = forces["BSk24"]
    r80 = [r for r in ft["fine_scans"]["BSk24"] if abs(r["n_bar"] - 0.080) < 1e-4][0]
    det80 = eval_etf_cell(f24, "tube", 0.080, r80["geoms"]["tube"]["params"], n_pts=140, kind="cosws", return_details=True)
    conv_hi = self_consistent_tube_2d_hf(f24, det80, G_cut=2.0, N_grid=36, N_k=5, max_iter=35, mix=0.35, tol=2e-6)
    res["sc_tube_2d_conv_hi"] = conv_hi
    print(f"[2c] 2D SC-HF conv (2.0/36/5, nG={conv_hi['nG']}): de_u={conv_hi['de_u_keV']:+.2f}keV mup-Uc={conv_hi['mu_p_minus_Ucav']:+.4f} np0={conv_hi['np_cav_tot']:.5f} ab={conv_hi['np_cav_above']:.5f}")

    # 2d. Non-SC ETF vs SC-HF (SO=Off/On) density & potential decomposition for BSk24 slab 0.078, 0.080
    decomp = []
    for nb in (0.078, 0.080):
        row = [r for r in ft["fine_scans"]["BSk24"] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f24, "slab", nb, row["geoms"]["slab"]["params"], n_pts=140, kind="cosws", return_details=True)
        a = 2.0 * det["R"]; Nz = 96; zg = np.arange(Nz) * (a / Nz); iR = Nz // 2
        nn_e = _periodic_1d_interp(det["xi"], det["nn"], det["R"], zg)
        np_e = _periodic_1d_interp(det["xi"], det["np_"], det["R"], zg)
        Bp_e = _periodic_1d_interp(det["xi"], det["Bp"], det["R"], zg)
        Up_e = _periodic_1d_interp(det["xi"], det["Up"], det["R"], zg)
        ns = slab_bloch_spectrum(a, Bp_e, Up_e, det["Yp"] * nb, include_so=False, M_pw=18, N_kz=16, N_kp=12)
        sc_off = self_consistent_slab_hf(f24, nb, a, init_nn=nn_e, init_np=np_e, M_pw=18, N_z=Nz, N_kz=16, N_kp=12, include_so=False, max_iter=90, mix=0.40, tol=2e-6)
        sc_on = self_consistent_slab_hf(f24, nb, a, init_nn=nn_e, init_np=np_e, M_pw=18, N_z=Nz, N_kz=16, N_kp=12, include_so=True, max_iter=90, mix=0.40, tol=2e-6)
        decomp.append(dict(
            n_bar=nb, a=float(a),
            etf_mup_UR=float(ns["mu_p_minus_UR"]), etf_nnR=float(nn_e[iR]), etf_UR=float(Up_e[iR]),
            sc_off_mup_UR=float(sc_off["proton_bloch"]["mu_p_minus_UR"]), sc_off_nnR=float(sc_off["nn"][iR]), sc_off_UR=float(sc_off["Up"][iR]),
            sc_on_mup_UR=float(sc_on["proton_bloch"]["mu_p_minus_UR"]), sc_on_nnR=float(sc_on["nn"][iR]), sc_on_UR=float(sc_on["Up"][iR]),
        ))
    res["bsk24_slab_sc_so_decomp"] = decomp

    # 2e. FD verification of ETF-SO mean-field functional derivative + 2D-hex SC-HF tubes with ETF-SO
    f24_so = forces["BSk24"]
    L_t = 20.0; N_t = 256; z_t = np.arange(N_t) * (L_t / N_t); dz_t = L_t / N_t
    G_t = (2.0 * np.pi / L_t) * (np.fft.fftfreq(N_t) * N_t)
    def _d1_t(arr): return np.real(np.fft.ifft(1j * G_t * np.fft.fft(arr)))
    nn_t = 0.075 + 0.015 * np.cos(2.0 * np.pi * z_t / L_t)
    np_t = 0.0025 + 0.0020 * np.cos(2.0 * np.pi * z_t / L_t)
    phi_t = np.sin(2.0 * np.pi * z_t / L_t) + 0.5 * np.cos(4.0 * np.pi * z_t / L_t)
    def _E_so_t(nna, npa):
        n = nna + npa; dnn, dnp = _d1_t(nna), _d1_t(npa); dn = dnn + dnp
        Bn = f24_so.hb2_2mn + 0.25*f24_so.t1*((1+0.5*f24_so.x1)*n-(0.5+f24_so.x1)*nna)+0.25*(f24_so.c2_plus*n+f24_so.c2_minus*nna)+0.25*f24_so.t4*n**f24_so.beta*((1+0.5*f24_so.x4)*n-(0.5+f24_so.x4)*nna)+0.25*f24_so.t5*n**f24_so.gamma*((1+0.5*f24_so.x5)*n+(0.5+f24_so.x5)*nna)
        Bp = f24_so.hb2_2mp + 0.25*f24_so.t1*((1+0.5*f24_so.x1)*n-(0.5+f24_so.x1)*npa)+0.25*(f24_so.c2_plus*n+f24_so.c2_minus*npa)+0.25*f24_so.t4*n**f24_so.beta*((1+0.5*f24_so.x4)*n-(0.5+f24_so.x4)*npa)+0.25*f24_so.t5*n**f24_so.gamma*((1+0.5*f24_so.x5)*n+(0.5+f24_so.x5)*npa)
        Wn, Wp = f24_so.b4*dn + f24_so.b4p*dnn, f24_so.b4*dn + f24_so.b4p*dnp
        return float(dz_t * np.sum(-0.5 * (nna * Wn**2 / Bn + npa * Wp**2 / Bp)))
    n_t = nn_t + np_t; dnn_t, dnp_t = _d1_t(nn_t), _d1_t(np_t); dn_t = dnn_t + dnp_t
    Bn_t = f24_so.hb2_2mn + 0.25*f24_so.t1*((1+0.5*f24_so.x1)*n_t-(0.5+f24_so.x1)*nn_t)+0.25*(f24_so.c2_plus*n_t+f24_so.c2_minus*nn_t)+0.25*f24_so.t4*n_t**f24_so.beta*((1+0.5*f24_so.x4)*n_t-(0.5+f24_so.x4)*nn_t)+0.25*f24_so.t5*n_t**f24_so.gamma*((1+0.5*f24_so.x5)*n_t+(0.5+f24_so.x5)*nn_t)
    Bp_t = f24_so.hb2_2mp + 0.25*f24_so.t1*((1+0.5*f24_so.x1)*n_t-(0.5+f24_so.x1)*np_t)+0.25*(f24_so.c2_plus*n_t+f24_so.c2_minus*np_t)+0.25*f24_so.t4*n_t**f24_so.beta*((1+0.5*f24_so.x4)*n_t-(0.5+f24_so.x4)*np_t)+0.25*f24_so.t5*n_t**f24_so.gamma*((1+0.5*f24_so.x5)*n_t+(0.5+f24_so.x5)*np_t)
    Wn_t, Wp_t = f24_so.b4*dn_t + f24_so.b4p*dnn_t, f24_so.b4*dn_t + f24_so.b4p*dnp_t
    divJn_t, divJp_t = _d1_t(-(nn_t/Bn_t)*Wn_t), _d1_t(-(np_t/Bp_t)*Wp_t); divJ_t = divJn_t + divJp_t
    cn_t = 0.25*f24_so.t1*(1+0.5*f24_so.x1)+0.25*f24_so.c2_plus; cq_t = -0.25*f24_so.t1*(0.5+f24_so.x1)+0.25*f24_so.c2_minus
    a4_t, b4c_t = 0.25*f24_so.t4*(1+0.5*f24_so.x4), -0.25*f24_so.t4*(0.5+f24_so.x4)
    a5_t, b5c_t = 0.25*f24_so.t5*(1+0.5*f24_so.x5), 0.25*f24_so.t5*(0.5+f24_so.x5)
    dBn_dnn_t = cn_t+cq_t + a4_t*(f24_so.beta+1)*n_t**f24_so.beta + b4c_t*(f24_so.beta*n_t**(f24_so.beta-1)*nn_t + n_t**f24_so.beta) + a5_t*(f24_so.gamma+1)*n_t**f24_so.gamma + b5c_t*(f24_so.gamma*n_t**(f24_so.gamma-1)*nn_t + n_t**f24_so.gamma)
    dBn_dnp_t = cn_t + a4_t*(f24_so.beta+1)*n_t**f24_so.beta + b4c_t*(f24_so.beta*n_t**(f24_so.beta-1)*nn_t) + a5_t*(f24_so.gamma+1)*n_t**f24_so.gamma + b5c_t*(f24_so.gamma*n_t**(f24_so.gamma-1)*nn_t)
    dBp_dnp_t = cn_t+cq_t + a4_t*(f24_so.beta+1)*n_t**f24_so.beta + b4c_t*(f24_so.beta*n_t**(f24_so.beta-1)*np_t + n_t**f24_so.beta) + a5_t*(f24_so.gamma+1)*n_t**f24_so.gamma + b5c_t*(f24_so.gamma*n_t**(f24_so.gamma-1)*np_t + n_t**f24_so.gamma)
    dBp_dnn_t = cn_t + a4_t*(f24_so.beta+1)*n_t**f24_so.beta + b4c_t*(f24_so.beta*n_t**(f24_so.beta-1)*np_t) + a5_t*(f24_so.gamma+1)*n_t**f24_so.gamma + b5c_t*(f24_so.gamma*n_t**(f24_so.gamma-1)*np_t)
    dUn_t = -(f24_so.b4*divJ_t+f24_so.b4p*divJn_t) - 0.5*Wn_t**2/Bn_t + 0.5*nn_t*Wn_t**2/Bn_t**2*dBn_dnn_t + 0.5*np_t*Wp_t**2/Bp_t**2*dBp_dnn_t
    dUp_t = -(f24_so.b4*divJ_t+f24_so.b4p*divJp_t) - 0.5*Wp_t**2/Bp_t + 0.5*nn_t*Wn_t**2/Bn_t**2*dBn_dnp_t + 0.5*np_t*Wp_t**2/Bp_t**2*dBp_dnp_t
    h_t = 1e-6
    fd_n_t = (_E_so_t(nn_t+h_t*phi_t, np_t) - _E_so_t(nn_t-h_t*phi_t, np_t)) / (2.0*h_t)
    fd_p_t = (_E_so_t(nn_t, np_t+h_t*phi_t) - _E_so_t(nn_t, np_t-h_t*phi_t)) / (2.0*h_t)
    res["etf_so_fd_check"] = dict(
        err_n=float(abs(dz_t*np.sum(dUn_t*phi_t) - fd_n_t) / abs(fd_n_t)),
        err_p=float(abs(dz_t*np.sum(dUp_t*phi_t) - fd_p_t) / abs(fd_p_t)),
    )
    tube_so = []
    print("[2e] 2D-hex SC-HF tubes with ETF-SO mean-field rearrangement:")
    for name, nb in [("BSk24", 0.079), ("BSk24", 0.080), ("BSk24", 0.081), ("BSk26", 0.083), ("BSk26", 0.084), ("BSk26", 0.085), ("SLy4", 0.079), ("SLy4", 0.080)]:
        f = forces[name]
        row = [r for r in ft["fine_scans"][name] if abs(r["n_bar"] - nb) < 1e-4][0]
        det = eval_etf_cell(f, "tube", nb, row["geoms"]["tube"]["params"], n_pts=140, kind="cosws", return_details=True)
        out_t = self_consistent_tube_2d_hf(f, det, G_cut=1.8, N_grid=32, N_k=4, max_iter=65, mix=0.35, tol=2e-6, include_so_etf=True)
        out_t["etf_de_u_keV"] = float((det["e"] - row["e_uniform"]) * 1e3)
        tube_so.append(out_t)
        print(f"  {name:5s} n={nb:.3f} (ETF-SO): de_u={out_t['de_u_keV']:+6.2f}keV mup-Uc={out_t['mu_p_minus_Ucav']:+.3f} ab={out_t['np_cav_above']:.6f}")
    res["sc_tube_2d_hf_so_etf"] = tube_so

    # 2f. Direct proton Strutinsky-Integral shell correction e_SI = E_p^SI / A (Eq. 10 of 2309.01591)
    from skyrme import skyrme_fields_and_etf
    from etf_pasta import build_densities, _geom_vol_jac
    from scipy.interpolate import CubicSpline
    from scipy.linalg import eigh_tridiagonal
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    si_list = []
    for name, nlist in [("BSk24", [0.066, 0.074, 0.076, 0.078]), ("BSk26", [0.074, 0.078, 0.080, 0.082])]:
        f = forces[name]
        for nb in nlist:
            r = min(s1["etf_scans"][name], key=lambda x: abs(x["n_bar"] - nb))
            nb_e = r["n_bar"]
            for g in ("sphere", "slab"):
                gd = r["geoms"][g]
                if not gd.get("is_inhom"):
                    continue
                det = eval_etf_cell(f, g, nb_e, gd["params"], n_pts=140, kind="cosws", include_so=True, return_details=True)
                nn_, dnn_, d2nn_, np__, dnp_, d2np_, _, _ = build_densities(
                    g, det["xi"], det["wt"], det["R"], nb_e, det["Yp"],
                    det["nBn"], det["Cn"], det["an"], det["nBp"], det["Cp"], det["ap"], kind="cosws"
                )
                _, _, Bp, _, Wp, _, tp, _, Jp = skyrme_fields_and_etf(f, g, det["xi"], nn_, dnn_, d2nn_, np__, dnp_, d2np_, include_so=True)
                _, jac = _geom_vol_jac(g, det["xi"], det["R"])
                I_etf = float(np.sum(det["wt"] * jac * (Bp * tp + det["Up"] * np__ + Wp * Jp)))
                A_cell = det["A"]
                if g == "sphere":
                    R = det["R"]; Nr = 160; dr = R / Nr; rv = (np.arange(Nr) + 0.5) * dr; rh = np.arange(1, Nr) * dr
                    xi_e = np.concatenate([[0.0], det["xi"], [R]])
                    csB = CubicSpline(xi_e, np.concatenate([[det["Bp"][0]], det["Bp"], [det["Bp"][-1]]]), bc_type=((1, 0), (1, 0)))
                    csU = CubicSpline(xi_e, np.concatenate([[det["Up"][0]], det["Up"], [det["Up"][-1]]]), bc_type=((1, 0), (1, 0)))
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
                    si_list.append(dict(force=name, n_bar=nb_e, geom="sphere", Z=Z_t,
                                        e_si_N_keV=float(e_si_N), e_si_D_keV=float(e_si_D),
                                        e_si_mid_keV=float(0.5 * (e_si_N + e_si_D))))
                else:
                    a = 2.0 * det["R"]; Nz = 96; zg = np.arange(Nz) * (a / Nz)
                    Bp_z = _periodic_1d_interp(det["xi"], det["Bp"], det["R"], zg)
                    Up_z = _periodic_1d_interp(det["xi"], det["Up"], det["R"], zg)
                    Wp_z = _periodic_1d_interp(det["xi"], det["Wp"], det["R"], zg)
                    sp_no = slab_bloch_spectrum(a, Bp_z, Up_z, det["Yp"] * nb_e, W_z=Wp_z, include_so=False, M_pw=18, N_kz=16, N_kp=12, return_states=True, compute_mobility=False)
                    sp_so = slab_bloch_spectrum(a, Bp_z, Up_z, det["Yp"] * nb_e, W_z=Wp_z, include_so=True, M_pw=18, N_kz=16, N_kp=12, return_states=True, compute_mobility=False)
                    esum_no = (a / Nz) * float(np.sum(Bp_z * sp_no["tau_z"] + Up_z * sp_no["n_z"]))
                    esum_so = (a / Nz) * float(np.sum(Bp_z * sp_so["tau_z"] + Up_z * sp_so["n_z"] + Wp_z * sp_so["J_z"]))
                    si_list.append(dict(force=name, n_bar=nb_e, geom="slab",
                                        e_si_noSO_keV=float((esum_no - I_etf) / A_cell * 1e3),
                                        e_si_SO_keV=float((esum_so - I_etf) / A_cell * 1e3)))
    res["strutinsky_si"] = si_list
    return res


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["1", "2", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    forces = get_forces()
    with open(os.path.join(DATA_DIR, "fine_transitions.json")) as fp:
        ft = json.load(fp)

    out_path = os.path.join(DATA_DIR, "revision_checks.json")
    if args.part == "1":
        out = run_part1(forces, ft)
        p1 = os.path.join(DATA_DIR, "_rev_part1.json")
        with open(p1, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {p1} in {time.time()-t0:.1f}s")
    elif args.part == "2":
        out = run_part2(forces, ft)
        p2 = os.path.join(DATA_DIR, "_rev_part2.json")
        with open(p2, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {p2} in {time.time()-t0:.1f}s")
    else:
        out = {}
        out.update(run_part1(forces, ft))
        out.update(run_part2(forces, ft))
        with open(out_path, "w") as fp:
            json.dump(out, fp, indent=1)
        print(f"Saved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
