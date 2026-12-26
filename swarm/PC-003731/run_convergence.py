"""Convergence tables (with one size beyond relied on!) and limiting-case
verification battery for PC-003731.

Tests:
  1. Limiting-case analytic checks (GL Coulomb, FFT Coulomb, BCC Madelung,
     Mathieu transfer matrix, 1D/2D free gas + sum-rule mobility, 3D HO WS,
     thermodynamic pressure P = n^2 de/dn vs P_bg + P_e, functional derivative dE/dn_q).
  2. ETF quadrature convergence (n_pts = 40, 80, 140, 220, 320).
  3. 1D slab Floquet-Bloch convergence (M_pw, N_kz, N_kp) — non-SC & SC HF+Bloch.
  4. 2D hexagonal rod Floquet-Bloch convergence (G_cut, N_k, N_kz).
  5. Spherical WS radial convergence (N_r, l_max).
  6. 3D BCC Floquet-Bloch convergence (G_cut, N_k).
"""

import json, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrme import (
    get_forces, ws_coulomb, E2, HBAR2_2MP, SkyrmeForce,
    skyrme_fields_and_etf, skyrme_U_from_densities
)
from etf_pasta import eval_etf_cell, _gl_grid
from bloch_proton import (
    _periodic_1d_interp, _slab_coulomb_fft, slab_bloch_spectrum,
    self_consistent_slab_hf, pasta2d_bloch_spectrum,
    sphere_ws_radial_bands, pasta3d_bcc_bloch_spectrum
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def main():
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "stage1_etf.json")) as fp:
        s1 = json.load(fp)
    forces = get_forces()
    f_b24 = forces["BSk24"]
    f_sly4 = forces["SLy4"]

    out = {"limiting_cases": {}, "etf_grid": [], "slab_pw": [], "slab_k": [],
           "slab_sc_pw": [], "pasta2d_G": [], "pasta2d_k": [], "ws_radial": [],
           "pasta3d_G": [], "thermo_P": []}

    print("=== 1. Limiting-Case Analytic Checks ===")
    # 1a. GL Coulomb
    lc = {}
    xi, wt = _gl_grid(12.0, 140)
    for geom in ("sphere", "rod", "slab"):
        np_ = 0.05 * np.exp(-(xi / 4.0) ** 2)
        vol = {"sphere": 4 * np.pi / 3 * 12**3, "rod": np.pi * 12**2, "slab": 24.0}[geom]
        jac = {"sphere": 4 * np.pi * xi**2, "rod": 2 * np.pi * xi, "slab": 2 * np.ones_like(xi)}[geom]
        ne = np.sum(wt * jac * np_) / vol
        En, _, Vc, _, _ = ws_coulomb(geom, xi, wt, np_, ne, drop_coul_ex=True, R=12.0)
        Eh = 0.5 * np.sum(wt * jac * Vc * (np_ - ne))
        lc[f"coulomb_{geom}_relerr"] = float(abs(En - Eh) / En)
    # 1b. Slab FFT vs WS Coulomb
    z = np.arange(128) * (24.0 / 128)
    z_m = ((z + 12.0) % 24.0) - 12.0
    np_z = 0.05 * np.exp(-(z_m / 4.0) ** 2)
    _, E_fft = _slab_coulomb_fft(24.0, np_z, drop_coul_ex=True)
    ne_z = np.mean(np_z)
    E_ws, _, _, _, _ = ws_coulomb("slab", xi, wt, 0.05 * np.exp(-(xi / 4.0) ** 2), ne_z, drop_coul_ex=True, R=12.0)
    lc["slab_fft_vs_ws_coulomb_relerr"] = float(abs(E_fft - E_ws) / E_ws)
    # 1c. BCC Madelung constant
    a_cub = 20.0; N = 32; sig = 0.8
    a1 = 0.5 * a_cub * np.array([-1, 1, 1.]); a2 = 0.5 * a_cub * np.array([1, -1, 1.]); a3 = 0.5 * a_cub * np.array([1, 1, -1.])
    b1 = (2 * np.pi / a_cub) * np.array([0, 1, 1.]); b2 = (2 * np.pi / a_cub) * np.array([1, 0, 1.]); b3 = (2 * np.pi / a_cub) * np.array([1, 1, 0.])
    s = np.arange(N) / N; u1, u2, u3 = np.meshgrid(s, s, s, indexing="ij")
    rx = u1 * a1[0] + u2 * a2[0] + u3 * a3[0]; ry = u1 * a1[1] + u2 * a2[1] + u3 * a3[1]; rz = u1 * a1[2] + u2 * a2[2] + u3 * a3[2]
    r2 = np.full_like(rx, 1e18)
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                r2 = np.minimum(r2, (rx - (i * a1[0] + j * a2[0] + k * a3[0]))**2 + (ry - (i * a1[1] + j * a2[1] + k * a3[1]))**2 + (rz - (i * a1[2] + j * a2[2] + k * a3[2]))**2)
    rho = np.exp(-r2 / (2 * sig**2))
    vol = 0.5 * a_cub**3; rho /= (np.mean(rho) * vol)
    m = np.fft.fftfreq(N) * N; M1, M2, M3 = np.meshgrid(m, m, m, indexing="ij")
    G2 = (M1 * b1[0] + M2 * b2[0] + M3 * b3[0])**2 + (M1 * b1[1] + M2 * b2[1] + M3 * b3[1])**2 + (M1 * b1[2] + M2 * b2[2] + M3 * b3[2])**2
    rh = np.fft.fftn(rho) / N**3
    vh = np.zeros_like(rh); nz = G2 > 1e-12; vh[nz] = 4 * np.pi * E2 * rh[nz] / G2[nz]
    vc = np.real(np.fft.ifftn(vh) * N**3)
    Etot = 0.5 * (vol / N**3) * np.sum(vc * (rho - np.mean(rho)))
    R_ws_b = (3 * vol / (4 * np.pi)) ** (1 / 3)
    alpha_m = (Etot - E2 / (2 * np.sqrt(np.pi) * sig) - 2 * np.pi * E2 * sig**2 / vol) / (E2 / R_ws_b)
    lc["bcc_madelung"] = float(alpha_m)
    lc["bcc_madelung_err"] = float(abs(alpha_m + 0.895929255682))
    # 1d. Mathieu Floquet-Bloch exact band edges vs RK45 transfer matrix
    a_m = 16.0; V0 = 15.0; Nz = 128
    zm = np.arange(Nz) * (a_m / Nz)
    sm = slab_bloch_spectrum(a_m, np.full(Nz, HBAR2_2MP), -V0 * np.cos(2 * np.pi * zm / a_m), 0.005, M_pw=24, N_kz=40, N_kp=24)
    def tm_tr(E):
        def ode(x, y):
            return [y[1], (-V0 * np.cos(2 * np.pi * x / a_m) - E) / HBAR2_2MP * y[0],
                    y[3], (-V0 * np.cos(2 * np.pi * x / a_m) - E) / HBAR2_2MP * y[2]]
        sol = solve_ivp(ode, [0, a_m], [1, 0, 0, 1], rtol=1e-12, atol=1e-14, max_step=0.05)
        return float(0.5 * (sol.y[0, -1] + sol.y[3, -1]))
    lc["mathieu_b0_min_tr_err"] = float(abs(tm_tr(sm["band_min"][0]) - 1.0))
    lc["mathieu_b0_max_tr_err"] = float(abs(tm_tr(sm["band_max"][0]) + 1.0))
    lc["mathieu_b1_min_tr_err"] = float(abs(tm_tr(sm["band_min"][1]) + 1.0))
    lc["mathieu_b1_max_tr_err"] = float(abs(tm_tr(sm["band_max"][1]) - 1.0))
    # 1e. Free gas 1D slab & 2D hex
    f0 = SkyrmeForce(name="FREE", t0=0, t1=0, t2=0, t3=0, x0=0, x1=0, x2=0, x3=0, alpha=0.2, b4=0, b4p=0, use_avg_mass=True)
    eF_1 = HBAR2_2MP * (3 * np.pi**2 * 0.005) ** (2 / 3)
    s1f = slab_bloch_spectrum(20.0, np.full(128, HBAR2_2MP), np.zeros(128), 0.005, M_pw=20, N_kz=120, N_kp=72)
    lc["free_slab_dmu_MeV"] = float(s1f["mu_p"] - eF_1)
    lc["free_slab_npc_over_np"] = float(s1f["npc_z_over_np"])
    lc["free_slab_Z_above"] = float(s1f["Z_above_frac"])
    xi0, wt0 = _gl_grid(10.0, 60)
    det_f = dict(geom="rod", n_bar=0.06, Yp=0.005 / 0.06, R=10.0, xi=xi0, wt=wt0,
                 nn=np.full_like(xi0, 0.055), np_=np.full_like(xi0, 0.005),
                 Bp=np.full_like(xi0, f0.hb2_2mp), Up=np.zeros_like(xi0))
    s2f = pasta2d_bloch_spectrum(f0, det_f, lattice="hex", G_cut=1.4, N_grid=32, N_k=6, N_kz=24)
    lc["free_2d_dmu_MeV"] = float(s2f["mu_p"] - f0.hb2_2mp * (3 * np.pi**2 * 0.005) ** (2 / 3))
    lc["free_2d_npc_ratio_err"] = float(abs(s2f["npc_perp_over_np"] - HBAR2_2MP / f0.hb2_2mp))
    # 1f. Spherical WS 3D HO
    k_ho = 0.5; hbw = 2.0 * np.sqrt(HBAR2_2MP * k_ho)
    r_ho = np.linspace(0.01, 17.99, 200)
    det_ho = dict(geom="sphere", n_bar=0.01, Yp=2.0 / (0.01 * 4 * np.pi / 3 * 18**3), R=18.0,
                  xi=r_ho, wt=np.ones_like(r_ho), nn=np.zeros_like(r_ho), np_=np.zeros_like(r_ho),
                  Bp=np.full_like(r_ho, HBAR2_2MP), Up=k_ho * r_ho**2)
    sho = sphere_ws_radial_bands(det_ho, l_max=2, N_r=160)
    lc["ho3d_1s_err_MeV"] = float(abs(sho["neumann"]["mu_p"] - 1.5 * hbw))
    # 1g. Functional derivative dE/dn_q for SLy4 & BSk24
    xi_fd = np.linspace(0.0, 12.0, 2401); dx = xi_fd[1] - xi_fd[0]
    w_fd = np.full_like(xi_fd, dx); w_fd[0] *= 0.5; w_fd[-1] *= 0.5
    nn_fd = 0.04 + 0.06 * np.exp(-(xi_fd / 5.0)**2)
    dnn_fd = -0.12 * (xi_fd / 25.0) * np.exp(-(xi_fd / 5.0)**2)
    d2nn_fd = -0.12 / 25.0 * (1 - 2 * (xi_fd / 5.0)**2) * np.exp(-(xi_fd / 5.0)**2)
    np_fd = 0.002 + 0.04 * np.exp(-(xi_fd / 4.5)**2)
    dnp_fd = -0.08 * (xi_fd / 20.25) * np.exp(-(xi_fd / 4.5)**2)
    d2np_fd = -0.08 / 20.25 * (1 - 2 * (xi_fd / 4.5)**2) * np.exp(-(xi_fd / 4.5)**2)
    phi = np.sin(np.pi * xi_fd / 12.0)**2 * np.exp(-((xi_fd - 3.0) / 1.5)**2)
    dphi = np.gradient(phi, dx, edge_order=2)
    for fn in ("SLy4", "BSk24"):
        ff = forces[fn]
        _, _, _, _, _, tn, tp, _, _ = skyrme_fields_and_etf(ff, "slab", xi_fd, nn_fd, dnn_fd, d2nn_fd, np_fd, dnp_fd, d2np_fd, include_so=False)
        Un, Up = skyrme_U_from_densities(ff, "slab", xi_fd, nn_fd, dnn_fd, d2nn_fd, np_fd, dnp_fd, d2np_fd, tn, tp, np.zeros_like(xi_fd), np.zeros_like(xi_fd))
        def E_ft(nna, dnna, npa, dnpa):
            n = nna + npa; dn = dnna + dnpa; tau = tn + tp
            Bna = ff.hb2_2mn + 0.25 * ff.t1 * ((1 + 0.5 * ff.x1) * n - (0.5 + ff.x1) * nna) + 0.25 * (ff.c2_plus * n + ff.c2_minus * nna)
            Bpa = ff.hb2_2mp + 0.25 * ff.t1 * ((1 + 0.5 * ff.x1) * n - (0.5 + ff.x1) * npa) + 0.25 * (ff.c2_plus * n + ff.c2_minus * npa)
            if ff.t4 != 0:
                Bna += 0.25 * ff.t4 * n**ff.beta * ((1 + 0.5 * ff.x4) * n - (0.5 + ff.x4) * nna)
                Bpa += 0.25 * ff.t4 * n**ff.beta * ((1 + 0.5 * ff.x4) * n - (0.5 + ff.x4) * npa)
            if ff.t5 != 0:
                Bna += 0.25 * ff.t5 * n**ff.gamma * ((1 + 0.5 * ff.x5) * n + (0.5 + ff.x5) * nna)
                Bpa += 0.25 * ff.t5 * n**ff.gamma * ((1 + 0.5 * ff.x5) * n + (0.5 + ff.x5) * npa)
            e = Bna * tn + Bpa * tp + 0.5 * ff.t0 * ((1 + 0.5 * ff.x0) * n**2 - (0.5 + ff.x0) * (nna**2 + npa**2))
            e += 0.25 * ff.t1 * (0.75 * (1 + 0.5 * ff.x1) * dn**2 - 0.75 * (0.5 + ff.x1) * (dnna**2 + dnpa**2))
            e += 0.25 * (-0.25 * ff.c2_plus * dn**2 - 0.25 * ff.c2_minus * (dnna**2 + dnpa**2))
            e += (ff.t3 / 12.0) * n**ff.alpha * ((1 + 0.5 * ff.x3) * n**2 - (0.5 + ff.x3) * (nna**2 + npa**2))
            if ff.t4 != 0:
                e += 0.25 * ff.t4 * n**ff.beta * (0.75 * (1 + 0.5 * ff.x4) * dn**2 - 0.75 * (0.5 + ff.x4) * (dnna**2 + dnpa**2))
                e += (ff.beta / 8.0) * ff.t4 * n**(ff.beta - 1) * ((1 + 0.5 * ff.x4) * n * dn**2 - (0.5 + ff.x4) * dn * (nna * dnna + npa * dnpa))
            if ff.t5 != 0:
                e += 0.25 * ff.t5 * n**ff.gamma * (-0.25 * (1 + 0.5 * ff.x5) * dn**2 - 0.25 * (0.5 + ff.x5) * (dnna**2 + dnpa**2))
            return float(np.sum(w_fd * e))
        h = 1e-6
        dEn = (E_ft(nn_fd + h * phi, dnn_fd + h * dphi, np_fd, dnp_fd) - E_ft(nn_fd - h * phi, dnn_fd - h * dphi, np_fd, dnp_fd)) / (2 * h)
        dEp = (E_ft(nn_fd, dnn_fd, np_fd + h * phi, dnp_fd + h * dphi) - E_ft(nn_fd, dnn_fd, np_fd - h * phi, dnp_fd - h * dphi)) / (2 * h)
        lc[f"func_deriv_{fn}_n_relerr"] = float(abs(np.sum(w_fd * Un * phi) - dEn) / abs(dEn))
        lc[f"func_deriv_{fn}_p_relerr"] = float(abs(np.sum(w_fd * Up * phi) - dEp) / abs(dEp))
    out["limiting_cases"] = lc
    print(json.dumps(lc, indent=2))

    # --- Pick benchmark BSk24 slab, rod, sphere rows near drip/transition ---
    b24_rows = s1["etf_scans"]["BSk24"]
    r_slab = min([r for r in b24_rows if r["geoms"]["slab"].get("is_inhom")], key=lambda r: abs(r["n_bar"] - 0.074))
    r_rod = min([r for r in b24_rows if r["geoms"]["rod"].get("is_inhom")], key=lambda r: abs(r["n_bar"] - 0.072))
    r_sph = min([r for r in b24_rows if r["geoms"]["sphere"].get("is_inhom")], key=lambda r: abs(r["n_bar"] - 0.070))

    print("\n=== 2. ETF Quadrature Convergence (BSk24 slab n=%.3f) ===" % r_slab["n_bar"])
    p_s = r_slab["geoms"]["slab"]["params"]
    for npts in (40, 80, 140, 220, 320):
        d = eval_etf_cell(f_b24, "slab", r_slab["n_bar"], p_s, n_pts=npts, kind="cosws", return_details=True)
        rec = dict(n_pts=npts, e=d["e"], e_c=d["e_c"], np_dil=d["np_dil"], gap=d["classical_drip_gap"])
        out["etf_grid"].append(rec)
        print(f"  n_pts={npts:3d}: e={d['e']:.9f}  e_c={d['e_c']:.9f}  gap={d['classical_drip_gap']:+.6f}")

    # Thermodynamic pressure consistency check for BSk24 (and SLy4) on winner curve
    print("\n=== 2b. Thermodynamic Pressure Consistency (n^2 de/dn vs P_bg + P_e) ===")
    for fn in ("BSk24", "SLy4"):
        rs = s1["etf_scans"][fn]
        for i in range(2, len(rs) - 2):
            if rs[i]["winner"] == "uniform" or rs[i - 1]["winner"] != rs[i]["winner"] or rs[i + 1]["winner"] != rs[i]["winner"]:
                continue
            g = rs[i]["winner"]
            dn_l = rs[i]["n_bar"] - rs[i - 1]["n_bar"]
            dn_r = rs[i + 1]["n_bar"] - rs[i]["n_bar"]
            # Second-order nonuniform finite diff de/dn
            e_m, e_0, e_p = rs[i - 1]["e_winner"], rs[i]["e_winner"], rs[i + 1]["e_winner"]
            dedn = (-dn_r / (dn_l * (dn_l + dn_r)) * e_m
                    + (dn_r - dn_l) / (dn_l * dn_r) * e_0
                    + dn_l / (dn_r * (dn_l + dn_r)) * e_p)
            P_fd = rs[i]["n_bar"] ** 2 * dedn
            P_bg = rs[i]["geoms"][g]["P_bg_plus_e"]
            rec = dict(force=fn, n_bar=rs[i]["n_bar"], geom=g, P_fd=float(P_fd), P_bg=float(P_bg),
                       relerr=float(abs(P_fd - P_bg) / abs(P_fd)))
            out["thermo_P"].append(rec)
            print(f"  {fn:5s} n={rs[i]['n_bar']:.3f} ({g:6s}): P_fd={P_fd:.5f}  P_bg+Pe={P_bg:.5f}  relerr={rec['relerr']:.3%}")

    # 3. 1D slab Floquet-Bloch convergence (M_pw, N_kz, N_kp)
    det_s = eval_etf_cell(f_b24, "slab", r_slab["n_bar"], p_s, n_pts=140, kind="cosws", return_details=True)
    a_s = 2.0 * det_s["R"]
    Nz_big = 256
    z_big = np.arange(Nz_big) * (a_s / Nz_big)
    Bz = _periodic_1d_interp(det_s["xi"], det_s["Bp"], det_s["R"], z_big)
    Uz = _periodic_1d_interp(det_s["xi"], det_s["Up"], det_s["R"], z_big)
    Wz = _periodic_1d_interp(det_s["xi"], det_s["Wp"], det_s["R"], z_big)
    np_t = det_s["Yp"] * det_s["n_bar"]
    print(f"\n=== 3a. 1D Slab Plane-Wave Convergence (BSk24 n={r_slab['n_bar']:.3f}) ===")
    for M_pw in (12, 16, 20, 28, 36, 48):
        sp = slab_bloch_spectrum(a_s, Bz, Uz, np_t, W_z=Wz, include_so=True, M_pw=M_pw, N_kz=24, N_kp=20)
        rec = dict(M_pw=M_pw, mu_p=sp["mu_p"], mup_UR=sp["mu_p_minus_UR"],
                   npR_tot=sp["np_R_tot"], npR_ab=sp["np_R_above"], npR_tl=sp["np_R_tail"],
                   Z_ab=sp["Z_above_frac"], npc=sp["npc_z_over_np"], bw=sp["top_occ_bw"])
        out["slab_pw"].append(rec)
        print(f"  M={M_pw:2d}: mup-UR={sp['mu_p_minus_UR']:+.6f} npR={sp['np_R_tot']:.6f} ab={sp['np_R_above']:.6f} npc/np={sp['npc_z_over_np']:.5f} bw={sp['top_occ_bw']:.6f}")

    print(f"\n=== 3b. 1D Slab k-mesh & n_sub Convergence (BSk24 n={r_slab['n_bar']:.3f}, M=20) ===")
    for Nkz, nsub in [(12, 2), (16, 2), (16, 4), (24, 4), (32, 4), (48, 4), (32, 8)]:
        sp = slab_bloch_spectrum(a_s, Bz, Uz, np_t, W_z=Wz, include_so=True, M_pw=20, N_kz=Nkz, N_kp=12, n_sub=nsub)
        rec = dict(N_kz=Nkz, n_sub=nsub, mu_p=sp["mu_p"], mup_UR=sp["mu_p_minus_UR"],
                   npR_tot=sp["np_R_tot"], npR_ab=sp["np_R_above"], npR_tl=sp["np_R_tail"],
                   Z_ab=sp["Z_above_frac"], npc=sp["npc_z_over_np"])
        out["slab_k"].append(rec)
        print(f"  Nkz={Nkz:2d} n_sub={nsub:2d}: mup-UR={sp['mu_p_minus_UR']:+.6f} npR={sp['np_R_tot']:.6f} ab={sp['np_R_above']:.6f} npc/np={sp['npc_z_over_np']:.5f}")

    print(f"\n=== 3c. SC Slab HF+Bloch Cutoff Convergence (BSk24 n={r_slab['n_bar']:.3f}) ===")
    for M_pw, Nz, Nkz, Nkp in [(14, 96, 14, 14), (20, 128, 20, 18), (28, 160, 28, 24)]:
        zg = np.arange(Nz) * (a_s / Nz)
        inn = _periodic_1d_interp(det_s["xi"], det_s["nn"], det_s["R"], zg)
        inp = _periodic_1d_interp(det_s["xi"], det_s["np_"], det_s["R"], zg)
        sc = self_consistent_slab_hf(f_b24, r_slab["n_bar"], a_s, init_nn=inn, init_np=inp,
                                     M_pw=M_pw, N_z=Nz, N_kz=Nkz, N_kp=Nkp, include_so=True,
                                     max_iter=90, mix=0.25, tol=2e-7)
        pb = sc["proton_bloch"]
        rec = dict(M_pw=M_pw, N_z=Nz, N_kz=Nkz, N_kp=Nkp, e=sc["e"], Yp=sc["Yp"],
                   mup_UR=pb["mu_p_minus_UR"], npR_tot=pb["np_R_tot"],
                   npR_ab=pb["np_R_above"], npR_tl=pb["np_R_tail"], npc=pb["npc_z_over_np"])
        out["slab_sc_pw"].append(rec)
        print(f"  M={M_pw:2d} Nz={Nz:3d} Nkz={Nkz:2d} Nkp={Nkp:2d}: e={sc['e']:.6f} mup-UR={pb['mu_p_minus_UR']:+.5f} npR={pb['np_R_tot']:.5f} ab={pb['np_R_above']:.5f} npc={pb['npc_z_over_np']:.4f}")

    # 4. 2D hexagonal rod convergence
    det_r = eval_etf_cell(f_b24, "rod", r_rod["n_bar"], r_rod["geoms"]["rod"]["params"], n_pts=140, kind="cosws", return_details=True)
    print(f"\n=== 4a. 2D Hex Rod G_cut Convergence (BSk24 n={r_rod['n_bar']:.3f}) ===")
    for Gc, Ng in [(1.6, 36), (1.9, 40), (2.2, 44), (2.6, 48), (3.0, 56)]:
        s2 = pasta2d_bloch_spectrum(f_b24, det_r, lattice="hex", G_cut=Gc, N_grid=Ng, N_k=6, N_kz=14)
        rec = dict(G_cut=Gc, N_grid=Ng, nG=s2["nG"], mu_p=s2["mu_p"], mup_Us=s2["mu_p_minus_Usaddle"],
                   npd=s2["np_dil_tot"], npd_ab=s2["np_dil_above"], npd_tl=s2["np_dil_tail"],
                   Z_ab=s2["Z_above_frac"], npc=s2["npc_perp_over_np"], bw=s2["top_occ_bw"])
        out["pasta2d_G"].append(rec)
        print(f"  Gcut={Gc:.1f} nG={s2['nG']:3d}: mup-Us={s2['mu_p_minus_Usaddle']:+.5f} npd={s2['np_dil_tot']:.6f} ab={s2['np_dil_above']:.6f} npc={s2['npc_perp_over_np']:.4f} bw={s2['top_occ_bw']:.4f}")

    print(f"\n=== 4b. 2D Hex Rod k-mesh Convergence (BSk24 n={r_rod['n_bar']:.3f}, Gcut=2.2) ===")
    for Nk, Nkz in [(4, 10), (6, 14), (8, 18), (10, 22)]:
        s2 = pasta2d_bloch_spectrum(f_b24, det_r, lattice="hex", G_cut=2.2, N_grid=44, N_k=Nk, N_kz=Nkz)
        rec = dict(N_k=Nk, N_kz=Nkz, mu_p=s2["mu_p"], mup_Us=s2["mu_p_minus_Usaddle"],
                   npd=s2["np_dil_tot"], npd_ab=s2["np_dil_above"], npd_tl=s2["np_dil_tail"],
                   Z_ab=s2["Z_above_frac"], npc=s2["npc_perp_over_np"])
        out["pasta2d_k"].append(rec)
        print(f"  Nk={Nk:2d} Nkz={Nkz:2d}: mup-Us={s2['mu_p_minus_Usaddle']:+.5f} npd={s2['np_dil_tot']:.6f} ab={s2['np_dil_above']:.6f} npc={s2['npc_perp_over_np']:.4f}")

    # 5. Spherical WS radial convergence
    det_sp = eval_etf_cell(f_b24, "sphere", r_sph["n_bar"], r_sph["geoms"]["sphere"]["params"], n_pts=140, kind="cosws", return_details=True)
    print(f"\n=== 5. Spherical WS Radial Convergence (BSk24 n={r_sph['n_bar']:.3f}) ===")
    for Nr, lm in [(80, 8), (160, 10), (320, 12), (480, 14)]:
        sws = sphere_ws_radial_bands(det_sp, l_max=lm, N_r=Nr)
        rec = dict(N_r=Nr, l_max=lm, mu_N=sws["neumann"]["mu_p"], mu_D=sws["dirichlet"]["mu_p"],
                   mup_Ud_N=sws["neumann"]["mu_p_minus_Udil"], bw=sws["neumann"]["last_level_bw"],
                   npR_N=sws["neumann"]["np_R_tot"], npR_ab_N=sws["neumann"]["np_R_above"])
        out["ws_radial"].append(rec)
        print(f"  Nr={Nr:3d} lmax={lm:2d}: mup-Ud_N={rec['mup_Ud_N']:+.5f} bw={rec['bw']:.5f} npR_N={rec['npR_N']:.6f}")

    # 6. 3D BCC convergence (at highest inhomogeneous sphere or bubble density)
    print(f"\n=== 6. 3D BCC Convergence (BSk24 sphere n={r_sph['n_bar']:.3f}) ===")
    for Gc, Ng, Nk in [(1.1, 16, 2), (1.3, 18, 3), (1.45, 20, 3), (1.65, 22, 3), (1.45, 20, 4)]:
        s3 = pasta3d_bcc_bloch_spectrum(f_b24, det_sp, G_cut=Gc, N_grid=Ng, N_k=Nk)
        rec = dict(G_cut=Gc, N_grid=Ng, N_k=Nk, nG=s3["nG"], n_k_ibz=s3["n_k_ibz"],
                   mup_Us=s3["mu_p_minus_Usaddle"], npd=s3["np_dil_tot"],
                   npd_ab=s3["np_dil_above"], npd_tl=s3["np_dil_tail"],
                   Z_ab=s3["Z_above_frac"], bw=s3["top_occ_bw"])
        out["pasta3d_G"].append(rec)
        print(f"  Gcut={Gc:.2f} Ng={Ng:2d} Nk={Nk} (nG={s3['nG']:3d}): mup-Us={rec['mup_Us']:+.4f} npd={rec['npd']:.6f} ab={rec['npd_ab']:.6f} bw={rec['bw']:.4f}")

    out_path = os.path.join(DATA_DIR, "convergence.json")
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=1)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
