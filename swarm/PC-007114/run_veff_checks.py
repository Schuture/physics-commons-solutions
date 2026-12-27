#!/usr/bin/env python3
"""Extended static self-energy (V_eff) verification suite for H3S and Mg2IrH6.

Computes and saves `data/veff_extended_checks.json`:
  1. Exact PBE96 GGA exchange-correlation subtraction (dyn_chi_pbe / stat_w_chi_pbe)
     across all four raw crystal-RPA H3S cases (plus sm=0.5 eV check, variational
     finite-difference verification of v_xc^PBE[n(r), |grad n(r)|], and crystal LDA/PBE96
     check on the fine N_G=43, n_bands=16 kernel with Ne=136, eps=1e-11).
  2. Complete q-mesh convergence (n_q = 6, 8, 10) of dyn_qp_disp and dyn_chi_qp on H3S akashi4_anh.
  3. Exact nonlinear real-axis on-shell QSGW subtraction V_eff^QSGW(e) = Re Sigma_C(e, w=e)
     via multi-pole spectral continuation of W_C(e,e',i*nu) on H3S (akashi4_anh, bp_anchored_anh)
     and Mg2IrH6 (A_mb2.5_eps5, A_mb2.5_eps5_bozNF, C_wpc1.5), plus eta-broadening sensitivity
     (eta = 0.05, 0.15, 0.30 eV), validating linearized dyn_qp_disp.
"""
import os, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from h3s_model_rpa import H3SPlaneWaveModel, pbe96_exc_density, pbe96_vxc_grid, generate_mp_mesh_ibz
from full_bw_eliashberg import FullBandwidthEliashberg, build_energy_grid, HA_TO_EV, HA_TO_K
from run_h3s_fixed import make_W_tail_callable, make_bp_anchored_tail_callable
from run_mg2irh6 import make_spliced_dos, make_bozier_nf_dos_eV
from run_mg2irh6_clean import build_exact_binned_grid, make_segs
from run_mg2irh6_fixed import interp_W_band_aligned, make_W_func_mg_tail

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def compute_onshell_qsgw_data(solver, T_K, eta_eV=0.15):
    """Multi-pole real-axis continuation of W_C(e,e',i*nu) -> exact Hedin Re Sigma_C(e, w=e)."""
    nu_fit = np.concatenate([[0.0], np.geomspace(1e-3, 80.0, 90)])
    dW = solver.W_func(nu_fit) - solver.V_inst[None, :, :]
    Omegas = np.geomspace(0.005, 50.0, 22)
    A = -2.0 * Omegas[None, :] / (nu_fit[:, None] ** 2 + Omegas[None, :] ** 2)
    reg = 1e-8 * np.trace(A.T @ A) / len(Omegas)
    pinv = np.linalg.solve(A.T @ A + reg * np.eye(len(Omegas)), A.T)
    R = np.tensordot(pinv, dW, axes=([1], [0]))
    dW_rec = np.tensordot(A, R, axes=([1], [0]))
    fit_err_eV = float(np.max(np.abs(dW_rec - dW)) * HA_TO_EV)

    beta = HA_TO_K / T_K
    e = solver.e
    wtN = solver.wtN
    f0 = 1.0 / (np.exp(np.clip(beta * e, -500, 500)) + 1.0)
    eta = eta_eV / HA_TO_EV
    sig_x = -(solver.V_inst @ (wtN * f0))

    def re_sigma_c(w_vec):
        d_occ = w_vec[None, :, None] + Omegas[:, None, None] - e[None, None, :]
        d_un = w_vec[None, :, None] - Omegas[:, None, None] - e[None, None, :]
        K_occ = d_occ / (d_occ ** 2 + eta ** 2)
        K_un = d_un / (d_un ** 2 + eta ** 2)
        return sig_x + np.einsum("pab,pab,b->a", R, K_occ, wtN * f0) + np.einsum("pab,pab,b->a", R, K_un, wtN * (1.0 - f0))

    sig_w0 = re_sigma_c(np.zeros_like(e))
    dw = 1e-4
    dSw_pole = (re_sigma_c(np.full_like(e, dw)) - re_sigma_c(np.full_like(e, -dw))) / (2.0 * dw)
    sig_onshell = re_sigma_c(e)

    # Cross-check against exact sparse-IR Matsubara G0W0 (W_ph = 0)
    ir = solver._build_ir(T_K)
    dWC_tau, Wph_tau, V_inst = solver._kernels_tau(ir, "dyn")
    wnF = ir["wnF"][:, None]
    G0 = 1.0 / (1j * wnF - e[None, :])
    S_ir = solver._sigma_from_G(ir, G0, f0, Wph_tau * 0.0, dWC_tau, V_inst, keep_chi=True)
    w1, w2 = ir["wnF"][0], ir["wnF"][1]
    chi_ir_0 = S_ir[0].real - (S_ir[1].real - S_ir[0].real) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
    dSw_ir = (S_ir[0].imag / w1) - (S_ir[1].imag / w2 - S_ir[0].imag / w1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
    m5 = np.abs(e * HA_TO_EV) <= 5.0
    return {
        "fit_err_eV": round(fit_err_eV, 5),
        "chi_ir_vs_pole_err_pm5_eV": round(float(np.max(np.abs(sig_w0[m5] - chi_ir_0[m5])) * HA_TO_EV), 5),
        "dSw_ef_pole": round(float(np.interp(0.0, e, dSw_pole)), 4),
        "dSw_ef_ir": round(float(np.interp(0.0, e, dSw_ir)), 4),
        "sig_w0": sig_w0,
        "sig_onshell": sig_onshell,
        "dSw_pole": dSw_pole,
    }


def verify_pbe_variational(m, nk=12, Nfft=24):
    """Verify v_xc^PBE = delta E_xc / delta n by smooth finite-difference perturbation."""
    B_unit = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], dtype=float)
    G_frac = np.rint(np.linalg.solve(B_unit.T, m.G_int.T).T).astype(int)
    _, _, k_full, _, _, _ = generate_mp_mesh_ibz(nk, m.B)
    k_use = m.fold_to_ws(k_full)[0]
    evals, evecs = m.solve_k_batch(k_use)
    occ = 1.0 / (np.exp(np.clip((evals - m.ef) / (200.0 / HA_TO_K), -500, 500)) + 1.0)
    g0, g1, g2 = G_frac[:, 0] % Nfft, G_frac[:, 1] % Nfft, G_frac[:, 2] % Nfft
    n_r = np.zeros((Nfft, Nfft, Nfft), dtype=float)
    Nk = len(k_use)
    for ik in range(Nk):
        for ib in range(m.n_bands):
            w_occ = 2.0 * occ[ik, ib] / (Nk * m.V_prim)
            if w_occ < 1e-12:
                continue
            psi_G = np.zeros((Nfft, Nfft, Nfft), dtype=complex)
            psi_G[g0, g1, g2] = evecs[ik, :, ib]
            n_r += w_occ * (np.abs(np.fft.ifftn(psi_G) * (Nfft ** 3)) ** 2)
    vxc = pbe96_vxc_grid(n_r, m.B)
    rng = np.random.default_rng(42)
    dn_G = np.zeros((Nfft, Nfft, Nfft), dtype=complex)
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in range(-2, 3):
                dn_G[i % Nfft, j % Nfft, k % Nfft] = rng.normal() + 1j * rng.normal()
    dn = np.fft.ifftn(dn_G).real
    dn /= np.max(np.abs(dn))
    freqs = np.fft.fftfreq(Nfft) * Nfft
    m0, m1, m2 = np.meshgrid(freqs, freqs, freqs, indexing="ij")
    Gx = m0 * m.B[0, 0] + m1 * m.B[1, 0] + m2 * m.B[2, 0]
    Gy = m0 * m.B[0, 1] + m1 * m.B[1, 1] + m2 * m.B[2, 1]
    Gz = m0 * m.B[0, 2] + m1 * m.B[1, 2] + m2 * m.B[2, 2]
    nyq = (np.abs(m0) == Nfft // 2) | (np.abs(m1) == Nfft // 2) | (np.abs(m2) == Nfft // 2)
    Gx, Gy, Gz = np.where(nyq, 0.0, Gx), np.where(nyq, 0.0, Gy), np.where(nyq, 0.0, Gz)
    def Exc(na):
        nG = np.fft.fftn(na)
        g = np.fft.ifftn(1j * Gx * nG).real ** 2 + np.fft.ifftn(1j * Gy * nG).real ** 2 + np.fft.ifftn(1j * Gz * nG).real ** 2
        return float(np.mean(pbe96_exc_density(na, g)) * m.V_prim)
    eps = 1e-5
    dE_fd = (Exc(n_r + eps * dn) - Exc(n_r - eps * dn)) / (2.0 * eps)
    dE_an = float(np.mean(vxc * dn) * m.V_prim)
    return {"dE_fd": dE_fd, "dE_an": dE_an, "rel_err": abs(dE_fd - dE_an) / abs(dE_fd)}


def main():
    t0 = time.time()
    out = {}

    # 1. Exact PBE96 GGA V_xc on H3S (all 4 raw crystal-RPA cases + sm=0.5 check)
    print("=== 1. H3S Exact PBE96 GGA V_xc ===", flush=True)
    e_h, w_h = build_energy_grid(-26.0, 34.0, n_fine=36, n_coarse=64, ef_win_eV=1.0)
    e_h_eV = e_h * HA_TO_EV
    anh_h = np.load(os.path.join(DATA_DIR, "H3S_200GPa_anh_a2f.npz"))
    har_h = np.load(os.path.join(DATA_DIR, "H3S_200GPa_har_a2f.npz"))
    boz_W_h = np.load(os.path.join(DATA_DIR, "bozier_H3S_200GPa_W.npz"))

    m_ak4 = H3SPlaneWaveModel(model="akashi4", g2_ham=18, g2_eps=4, n_bands=12, fold_ws=True)
    m_ak3 = H3SPlaneWaveModel(model="akashi3", g2_ham=18, g2_eps=4, n_bands=12, fold_ws=True)
    out["pbe_variational_check"] = verify_pbe_variational(m_ak4)
    print(f"  PBE variational rel_err = {out['pbe_variational_check']['rel_err']:.2e}", flush=True)

    vxc_pbe_ak4_08, d_pbe4_08 = m_ak4.compute_pbe_vxc_isoenergy(e_h_eV, nk=12, Nfft=24, smear_eV=0.8)
    vxc_pbe_ak4_05, d_pbe4_05 = m_ak4.compute_pbe_vxc_isoenergy(e_h_eV, nk=12, Nfft=24, smear_eV=0.5)
    vxc_pbe_ak3_08, d_pbe3_08 = m_ak3.compute_pbe_vxc_isoenergy(e_h_eV, nk=12, Nfft=24, smear_eV=0.8)
    out["pbe_vxc_diag"] = {"akashi4_sm08": d_pbe4_08, "akashi4_sm05": d_pbe4_05, "akashi3_sm08": d_pbe3_08}

    out["h3s_pbe"] = {}
    pbe_specs = [
        ("akashi4_anh",          "ws18_ak4_q12.npz",     anh_h, vxc_pbe_ak4_08, 195.44),
        ("akashi4_har",          "ws18_ak4_q12.npz",     har_h, vxc_pbe_ak4_08, 242.10),
        ("akashi3_anh",          "ws18_ak3_q12.npz",     anh_h, vxc_pbe_ak3_08, 207.46),
        ("akashi4_nlf_anh",      "ws18_ak4_q12_nlf.npz", anh_h, vxc_pbe_ak4_08, 247.96),
        ("akashi4_anh_sm05",     "ws18_ak4_q12.npz",     anh_h, vxc_pbe_ak4_05, 195.44),
    ]
    for cname, kfn, ph, veff, sn in pbe_specs:
        k = np.load(os.path.join(DATA_DIR, "h3s_kernels", kfn))
        N_sp = np.interp(e_h_eV, k["e_dos_eV"], k["dos_dense_spin_Ha"])
        NF_h = float(np.interp(0.0, k["e_dos_eV"], k["dos_dense_spin_Ha"]))
        Wf, Vm, _ = make_W_tail_callable(k["nu_Ha"], k["W_ee_Ha"], k["V_ee_Ha"], k["e_src_eV"], e_h_eV)
        s = FullBandwidthEliashberg(e_h, w_h, N_sp, ph["w_meV"], ph["a2f"], Wf, Vm, N_F_Ha=NF_h, wmax_ir=20.0, eps_ir=1e-10, veff_custom=veff)
        ts, is_ = s.find_tc("stat", "stat_w_chi_lda", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        td, id_ = s.find_tc("dyn", "dyn_chi_lda", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        out["h3s_pbe"][cname] = {
            "stat_w_chi_pbe": {"Tc_K": round(ts, 2), **is_},
            "dyn_chi_pbe": {"Tc_K": round(td, 2), **id_},
        }
        print(f"  [{cname:17s}] stat_pbe={ts:6.2f} dyn_pbe={td:6.2f} ({100*(td-sn)/sn:+.1f}% vs sn / {100*(td-ts)/ts:+.1f}% vs stat_pbe, m*_el={id_['mstar_el']:.3f})", flush=True)

    # 1b. Crystal LDA & PBE96 GGA V_xc on the fine N_G=43, n_bands=16 kernel (Ne=136, eps=1e-11)
    print("\n=== 1b. H3S Fine N_G=43, n_bands=16 Crystal LDA & PBE96 V_xc ===", flush=True)
    e_hf, w_hf = build_energy_grid(-26.0, 34.0, n_fine=48, n_coarse=88, ef_win_eV=1.0)
    e_hf_eV = e_hf * HA_TO_EV
    m_ak4_b16 = H3SPlaneWaveModel(model="akashi4", g2_ham=18, g2_eps=6, n_bands=16, fold_ws=True)
    vxc_lda_b16, d_lda_b16 = m_ak4_b16.compute_lda_vxc_isoenergy(e_hf_eV, nk=10, Nfft=24, smear_eV=0.8)
    vxc_pbe_b16, d_pbe_b16 = m_ak4_b16.compute_pbe_vxc_isoenergy(e_hf_eV, nk=10, Nfft=24, smear_eV=0.8)
    kf = np.load(os.path.join(DATA_DIR, "h3s_kernels", "ws18_ak4_q10_g6_b16.npz"))
    N_spf = np.interp(e_hf_eV, kf["e_dos_eV"], kf["dos_dense_spin_Ha"])
    NF_hf = float(np.interp(0.0, kf["e_dos_eV"], kf["dos_dense_spin_Ha"]))
    Wff, Vmf, _ = make_W_tail_callable(kf["nu_Ha"], kf["W_ee_Ha"], kf["V_ee_Ha"], kf["e_src_eV"], e_hf_eV)
    sn_f = 186.25
    out["h3s_fine_g6_b16_vxc"] = {"lda_diag": d_lda_b16, "pbe_diag": d_pbe_b16, "stat_no_chi_Tc_K": sn_f}
    for xctag, veff in [("lda", vxc_lda_b16), ("pbe", vxc_pbe_b16)]:
        sf = FullBandwidthEliashberg(e_hf, w_hf, N_spf, anh_h["w_meV"], anh_h["a2f"], Wff, Vmf, N_F_Ha=NF_hf, wmax_ir=25.0, eps_ir=1e-11, veff_custom=veff)
        ts, is_ = sf.find_tc("stat", "stat_w_chi_lda", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        td, id_ = sf.find_tc("dyn", "dyn_chi_lda", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        out["h3s_fine_g6_b16_vxc"][f"stat_w_chi_{xctag}"] = {"Tc_K": round(ts, 2), **is_}
        out["h3s_fine_g6_b16_vxc"][f"dyn_chi_{xctag}"] = {"Tc_K": round(td, 2), **id_}
        print(f"  [g6_b16 {xctag:3s}] stat={ts:6.2f} dyn={td:6.2f} ({100*(td-sn_f)/sn_f:+.1f}% vs sn / {100*(td-ts)/ts:+.1f}% vs stat_{xctag}, m*_el={id_['mstar_el']:.3f})", flush=True)

    # 2. Complete q-mesh convergence (n_q = 6, 8, 10) for dyn_qp_disp & dyn_chi_qp on H3S akashi4_anh
    print("\n=== 2. H3S q-mesh (n_q=6,8,10) dyn_qp_disp & dyn_chi_qp ===", flush=True)
    out["h3s_qmesh_qp"] = {}
    h3s_saved = json.load(open(os.path.join(DATA_DIR, "h3s_fixed_results.json")))
    for qtag, kfn in [("conv_q6", "ws18_ak4_q6.npz"), ("conv_q8", "ws18_ak4_q8.npz"), ("conv_q10", "ws18_ak4_q10.npz")]:
        k = np.load(os.path.join(DATA_DIR, "h3s_kernels", kfn))
        N_sp = np.interp(e_h_eV, k["e_dos_eV"], k["dos_dense_spin_Ha"])
        NF_h = float(np.interp(0.0, k["e_dos_eV"], k["dos_dense_spin_Ha"]))
        Wf, Vm, _ = make_W_tail_callable(k["nu_Ha"], k["W_ee_Ha"], k["V_ee_Ha"], k["e_src_eV"], e_h_eV)
        s = FullBandwidthEliashberg(e_h, w_h, N_sp, anh_h["w_meV"], anh_h["a2f"], Wf, Vm, N_F_Ha=NF_h, wmax_ir=20.0, eps_ir=1e-10)
        tq, iq_ = s.find_tc("dyn", "dyn_qp_disp", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        to, io_ = s.find_tc("dyn", "dyn_chi_qp", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        sn = h3s_saved[qtag]["stat_no_chi"]["Tc_K"]
        out["h3s_qmesh_qp"][qtag] = {
            "stat_no_chi_Tc_K": sn,
            "dyn_qp_disp": {"Tc_K": round(tq, 2), **iq_},
            "dyn_chi_qp": {"Tc_K": round(to, 2), **io_},
        }
        print(f"  [{qtag:10s}] sn={sn:6.2f} qp_disp={tq:6.2f} ({100*(tq-sn)/sn:+.1f}%) chi_qp={to:6.2f} ({100*(to-sn)/sn:+.1f}%)", flush=True)

    # 3. Exact nonlinear real-axis on-shell QSGW verification on H3S and Mg2IrH6
    print("\n=== 3. Exact nonlinear real-axis on-shell QSGW check ===", flush=True)
    out["qsgw_onshell"] = {}
    k12 = np.load(os.path.join(DATA_DIR, "h3s_kernels", "ws18_ak4_q12.npz"))
    N_12 = np.interp(e_h_eV, k12["e_dos_eV"], k12["dos_dense_spin_Ha"])
    NF_12 = float(np.interp(0.0, k12["e_dos_eV"], k12["dos_dense_spin_Ha"]))
    Wf_ak, Vm_ak, _ = make_W_tail_callable(k12["nu_Ha"], k12["W_ee_Ha"], k12["V_ee_Ha"], k12["e_src_eV"], e_h_eV)
    Wf_bp, Vm_bp, _, _ = make_bp_anchored_tail_callable(k12["nu_Ha"], k12["W_ee_Ha"], k12["V_ee_Ha"], k12["e_src_eV"], boz_W_h["W_eV"] / HA_TO_EV, boz_W_h["e_eV"], e_h_eV)

    for lbl, Wf, Vm, sn in [("H3S_akashi4_anh", Wf_ak, Vm_ak, 195.44), ("H3S_bp_anchored_anh", Wf_bp, Vm_bp, 182.01)]:
        s0 = FullBandwidthEliashberg(e_h, w_h, N_12, anh_h["w_meV"], anh_h["a2f"], Wf, Vm, N_F_Ha=NF_12, wmax_ir=20.0, eps_ir=1e-10)
        qd = compute_onshell_qsgw_data(s0, 170.0)
        veff_raw = qd["sig_onshell"] - np.interp(0.0, e_h, qd["sig_onshell"])
        s = FullBandwidthEliashberg(e_h, w_h, N_12, anh_h["w_meV"], anh_h["a2f"], Wf, Vm, N_F_Ha=NF_12, wmax_ir=20.0, eps_ir=1e-10, veff_custom=veff_raw, qsgw_onshell_data=qd)
        t_lin, i_lin = s.find_tc("dyn", "dyn_qp_disp", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        t_sc, i_sc = s.find_tc("dyn", "dyn_qsgw_sc", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        t_raw, i_raw = s.find_tc("dyn", "dyn_chi_lda", T_lo=40.0, T_hi=450.0, tol_K=0.1)
        out["qsgw_onshell"][lbl] = {
            "diag": {k: v for k, v in qd.items() if not isinstance(v, np.ndarray)},
            "stat_no_chi_Tc_K": sn,
            "dyn_qp_disp": {"Tc_K": round(t_lin, 2), **i_lin},
            "dyn_qsgw_sc": {"Tc_K": round(t_sc, 2), **i_sc},
            "dyn_qsgw_raw": {"Tc_K": round(t_raw, 2), **i_raw},
        }
        print(f"  [{lbl:22s}] lin={t_lin:6.2f} ({100*(t_lin-sn)/sn:+.1f}%) | NL_sc={t_sc:6.2f} ({100*(t_sc-sn)/sn:+.1f}%) | raw={t_raw:6.2f} ({100*(t_raw-sn)/sn:+.1f}%, m*el={i_raw['mstar_el']:.3f})", flush=True)

    har_m = np.load(os.path.join(DATA_DIR, "Mg2IrH6_har_a2f.npz"))
    boz_W_m = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_W.npz"))
    boz_dos_m = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_dos_clean.npz"))
    sanna_dos = np.load(os.path.join(DATA_DIR, "sanna_Mg2IrH6_dos.npz"))
    e_ref_full = np.linspace(-12.5, 15.0, 27501)
    N_sanna_ref = make_spliced_dos(e_ref_full, sanna_dos, boz_dos_m, restore_t2g=True) / HA_TO_EV
    N_bozNF_ref, _ = make_bozier_nf_dos_eV(e_ref_full, sanna_dos, boz_dos_m, target_nf_spin=1.675)
    dos_fns = {
        "sanna": lambda e: np.interp(e, e_ref_full, N_sanna_ref, left=0.0, right=0.0),
        "bozNF": lambda e: np.interp(e, e_ref_full, N_bozNF_ref, left=0.0, right=0.0),
    }
    e_m, w_m, N_san = build_exact_binned_grid(make_segs("std"), dos_fns["sanna"])
    _, _, N_boz = build_exact_binned_grid(make_segs("std"), dos_fns["bozNF"])
    em_eV = e_m * HA_TO_EV
    W_sm = interp_W_band_aligned(boz_W_m["e_eV"], boz_W_m["W_eV"], em_eV, smooth_px=1.5)

    for lbl, mod, wpc, dkey, sn in [
        ("Mg2IrH6_A_mb2.5_eps5", "two_comp_rpa", None, "sanna", 61.53),
        ("Mg2IrH6_A_mb2.5_eps5_bozNF", "two_comp_rpa", None, "bozNF", 68.25),
        ("Mg2IrH6_C_wpc1.5", "two_pole_gpp", 1.5, "sanna", 61.53),
    ]:
        N_use = N_san if dkey == "sanna" else N_boz
        NF_use = float(dos_fns[dkey](np.array([0.0]))[0] * HA_TO_EV)
        Wf_m, Vb_m, _ = make_W_func_mg_tail(em_eV, W_sm, 2.5, 5.0, model=mod, q_mode="energy_dep", w_pc_eV=wpc)
        s0 = FullBandwidthEliashberg(e_m, w_m, N_use, har_m["w_meV"], har_m["a2f"], Wf_m, Vb_m, N_F_Ha=NF_use, wmax_ir=12.0, eps_ir=1e-10)
        qd = compute_onshell_qsgw_data(s0, 80.0)
        veff_raw = qd["sig_onshell"] - np.interp(0.0, e_m, qd["sig_onshell"])
        s = FullBandwidthEliashberg(e_m, w_m, N_use, har_m["w_meV"], har_m["a2f"], Wf_m, Vb_m, N_F_Ha=NF_use, wmax_ir=12.0, eps_ir=1e-10, veff_custom=veff_raw, qsgw_onshell_data=qd)
        t_lin, i_lin = s.find_tc("dyn", "dyn_qp_disp", T_lo=5.0, T_hi=280.0, tol_K=0.1)
        t_sc, i_sc = s.find_tc("dyn", "dyn_qsgw_sc", T_lo=5.0, T_hi=280.0, tol_K=0.1)
        t_raw, i_raw = s.find_tc("dyn", "dyn_chi_lda", T_lo=5.0, T_hi=280.0, tol_K=0.1)
        out["qsgw_onshell"][lbl] = {
            "diag": {k: v for k, v in qd.items() if not isinstance(v, np.ndarray)},
            "stat_no_chi_Tc_K": sn,
            "dyn_qp_disp": {"Tc_K": round(t_lin, 2), **i_lin},
            "dyn_qsgw_sc": {"Tc_K": round(t_sc, 2), **i_sc},
            "dyn_qsgw_raw": {"Tc_K": round(t_raw, 2), **i_raw},
        }
        print(f"  [{lbl:26s}] lin={t_lin:6.2f} ({100*(t_lin-sn)/sn:+.1f}%) | NL_sc={t_sc:6.2f} ({100*(t_sc-sn)/sn:+.1f}%) | raw={t_raw:6.2f} ({100*(t_raw-sn)/sn:+.1f}%, m*el={i_raw['mstar_el']:.3f})", flush=True)

    # 3b. Real-axis broadening (eta) sensitivity check for nonlinear QSGW (eta = 0.05, 0.30 eV)
    print("\n=== 3b. QSGW real-axis broadening sensitivity (eta = 0.05, 0.30 eV) ===", flush=True)
    out["qsgw_eta_sensitivity"] = {}
    s0_h3s = FullBandwidthEliashberg(e_h, w_h, N_12, anh_h["w_meV"], anh_h["a2f"], Wf_ak, Vm_ak, N_F_Ha=NF_12, wmax_ir=20.0, eps_ir=1e-10)
    Wf_m0, Vb_m0, _ = make_W_func_mg_tail(em_eV, W_sm, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    NF_san = float(dos_fns["sanna"](np.array([0.0]))[0] * HA_TO_EV)
    s0_mg = FullBandwidthEliashberg(e_m, w_m, N_san, har_m["w_meV"], har_m["a2f"], Wf_m0, Vb_m0, N_F_Ha=NF_san, wmax_ir=12.0, eps_ir=1e-10)
    for lbl, s_base, e_arr, w_arr, N_arr, ph_arr, W_fn, V_arr, NF_val, wmax_v, T_ref, T_lo, T_hi in [
        ("H3S_akashi4_anh", s0_h3s, e_h, w_h, N_12, anh_h, Wf_ak, Vm_ak, NF_12, 20.0, 170.0, 40.0, 450.0),
        ("Mg2IrH6_A_mb2.5_eps5", s0_mg, e_m, w_m, N_san, har_m, Wf_m0, Vb_m0, NF_san, 12.0, 80.0, 5.0, 280.0),
    ]:
        out["qsgw_eta_sensitivity"][lbl] = {}
        for eta_v in [0.05, 0.30]:
            qd = compute_onshell_qsgw_data(s_base, T_ref, eta_eV=eta_v)
            veff_raw = qd["sig_onshell"] - np.interp(0.0, e_arr, qd["sig_onshell"])
            s = FullBandwidthEliashberg(e_arr, w_arr, N_arr, ph_arr["w_meV"], ph_arr["a2f"], W_fn, V_arr, N_F_Ha=NF_val, wmax_ir=wmax_v, eps_ir=1e-10, veff_custom=veff_raw, qsgw_onshell_data=qd)
            t_sc, i_sc = s.find_tc("dyn", "dyn_qsgw_sc", T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
            t_rw, i_rw = s.find_tc("dyn", "dyn_chi_lda", T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
            key = f"eta_{eta_v:.2f}eV"
            out["qsgw_eta_sensitivity"][lbl][key] = {
                "chi_ir_vs_pole_err_pm5_eV": qd["chi_ir_vs_pole_err_pm5_eV"],
                "dyn_qsgw_sc": {"Tc_K": round(t_sc, 2), **i_sc},
                "dyn_qsgw_raw": {"Tc_K": round(t_rw, 2), **i_rw},
            }
            print(f"  [{lbl:22s} {key}] chi_err={qd['chi_ir_vs_pole_err_pm5_eV']*1e3:.3f} meV, sc={t_sc:6.2f} K, raw={t_rw:6.2f} K", flush=True)

    out["elapsed_total_s"] = round(time.time() - t0, 1)
    out_path = os.path.join(DATA_DIR, "veff_extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone extended V_eff checks in {out['elapsed_total_s']} s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
