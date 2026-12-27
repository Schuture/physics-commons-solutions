"""
Convergence tables (nk, Lambda, SCF tol, n_theta, Q), true vacuum bipolaron
(E_b, xi_pair, m_B with full 2D direct verification), and reference comparison
with arXiv:2607.18757 for PC-006871.
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve as lsolve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solver_core import (
    PolarGWModel,
    get_ir_basis,
    make_radial_grid,
    build_coulomb_log_matrix,
    delta_f3_tau,
    f3_nu,
    fermi_dist,
    fermi_tau_ref,
    MSTAR,
    EPS_INF,
    W_TO,
    W_LO,
    EH_K,
    EH_MEV,
    A0_CM,
    A0_NM,
)
from nambu_stiffness import solve_linearized_gap_direct, solve_nambu_state, compute_phase_stiffness
from bipolaron_pair import solve_vacuum_gap_and_mass, verify_mB_direct_2d

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "ref"))
os.makedirs(OUT_DIR, exist_ok=True)
ZETA_32 = 2.612375348685488


def build_polaron_tuned(T_K=0.25, mu_eff_K=-2.0, nk=240, lam=1e8, eps_ir=1e-12, tol=1e-7, max_iter=150, include_fock=True, m_and=10, k_mu_ref_K=1.5):
    """Tuned vacuum polaron solver with larger Anderson history and fixed radial momentum grid."""
    T = T_K / EH_K
    beta = 1.0 / T
    mu_eff = mu_eff_K / EH_K
    ir = get_ir_basis(beta, lam=lam, eps=eps_ir)

    k_lo = np.sqrt(2.0 * MSTAR * W_LO)
    k_to = np.sqrt(2.0 * MSTAR * W_TO)
    k_mu_energy = max(abs(mu_eff), T) if k_mu_ref_K is None else max(float(k_mu_ref_K) / EH_K, T)
    k_mu = np.sqrt(2.0 * MSTAR * k_mu_energy)
    k_min = min(k_mu * 1e-2, 1e-4)
    k_max = max(25.0 * k_lo[-1], 4.0)
    scales = [(sc, 4.0, 0.45) for sc in k_lo] + [(k_to[0], 2.0, 0.5), (k_mu, 4.0, 0.45)]
    k, wk = make_radial_grid(scales, k_min=k_min, k_max=k_max, n_pts=nk)
    eps_k = k**2 / (2.0 * MSTAR)

    M0 = build_coulomb_log_matrix(k, k, wk, ell=0)
    M1 = build_coulomb_log_matrix(k, k, wk, ell=1)
    dF3_tF = delta_f3_tau(ir.tauF, beta, W_TO, W_LO)
    fac_tF = (4.0 * np.pi / EPS_INF) * dF3_tF[:, None]
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    VC1 = (4.0 * np.pi / EPS_INF) * M1

    Sig_rel = np.zeros((len(ir.wF), nk), dtype=np.complex128)
    E_pol = 0.0
    hist_x, hist_f = [], []
    conv = False
    res = 1.0
    n_val = 0.0
    damping = 0.5
    for it in range(1, max_iter + 1):
        xi_ref = eps_k - mu_eff + Sig_rel[0].real
        G_w = 1.0 / (1j * ir.wF[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
        G_ref_w = 1.0 / (1j * ir.wF[:, None] - xi_ref[None, :])
        n_k = fermi_dist(xi_ref, beta) + ir.mats_sum_F(G_w - G_ref_w)
        n_val = float((1.0 / np.pi**2) * np.sum(k**2 * wk * n_k))
        Sig_x = -(VC0 @ n_k) if include_fock else np.zeros(nk)
        G_tF = fermi_tau_ref(xi_ref, ir.tauF, beta) + ir.wF_to_tauF(G_w - G_ref_w)
        Sig_raw = Sig_x[None, :] + ir.tauF_to_wF(-fac_tF * (G_tF @ M0.T))
        E_pol_new = float(Sig_raw[0, 0].real)
        Sig_new = Sig_raw - E_pol_new
        xc = np.concatenate([Sig_rel.real.ravel(), Sig_rel.imag.ravel()])
        gc = np.concatenate([Sig_new.real.ravel(), Sig_new.imag.ravel()])
        fc = gc - xc
        res = float(np.max(np.abs(fc)))
        if res < tol and it >= 3:
            Sig_rel = Sig_new
            E_pol = E_pol_new
            conv = True
            break
        hist_x.append(xc)
        hist_f.append(fc)
        if len(hist_x) > m_and + 1:
            hist_x.pop(0)
            hist_f.pop(0)
        if len(hist_x) >= 2:
            dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(len(hist_f) - 1)])
            dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(len(hist_x) - 1)])
            try:
                gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                gamma = lsolve(gram, dF.T @ hist_f[-1], assume_a="pos")
                xn = hist_x[-1] + damping * hist_f[-1] - (dX + damping * dF) @ gamma
            except Exception:
                xn = xc + 0.1 * fc
        else:
            xn = xc + 0.1 * fc
        sz = Sig_rel.size
        Sig_rel = (xn[:sz] + 1j * xn[sz:]).reshape(Sig_rel.shape)
        E_pol = E_pol_new

    G_w = 1.0 / (1j * ir.wF[:, None] - (eps_k[None, :] - mu_eff + Sig_rel))
    w = ir.wF
    Z_w_0 = float(1.0 - Sig_rel[0, 0].imag / w[0])
    m_fit = (k > 0) & (k < 0.25 * k_lo[0])
    Z_k_0 = float(1.0 + np.polyfit(eps_k[m_fit], Sig_rel[0, m_fit].real, 2)[1])
    FW_even = 0.5 * (f3_nu(w[:, None] - w[None, :]) + f3_nu(w[:, None] + w[None, :])) * ir.W_mats_F[None, :]
    FW_odd = 0.5 * (f3_nu(w[:, None] - w[None, :]) - f3_nu(w[:, None] + w[None, :])) * ir.W_mats_F[None, :]
    return {
        "T_K": T_K, "T": T, "beta": beta, "mu_eff_K": mu_eff_K, "mu_eff": mu_eff,
        "ir": ir, "k": k, "wk": wk, "eps_k": eps_k, "M0": M0, "M1": M1, "VC0": VC0, "VC1": VC1,
        "FW_even": FW_even, "FW_odd": FW_odd, "dF3_tF": dF3_tF,
        "Sig_rel": Sig_rel, "G_w": G_w, "E_pol": E_pol, "mu_phys": mu_eff + E_pol, "n_val": n_val,
        "Z_w_0": Z_w_0, "Z_k_0": Z_k_0, "mp_ratio": Z_w_0 / Z_k_0,
        "converged": conv, "iters": it, "res": res,
    }


def run_bipolaron_at_T(T_K, lam=1e8, nk=240, include_fock=True, tol=1e-10, h=0.02):
    """Find lam=1 bound state at temperature T_K and compute E_b, xi_pair, m_B."""
    p0 = build_polaron_tuned(T_K=T_K, mu_eff_K=0.0, nk=nk, lam=lam, tol=tol, include_fock=include_fock)
    def f_lam(me_K):
        p = build_polaron_tuned(T_K=T_K, mu_eff_K=me_K, nk=nk, lam=lam, tol=tol, include_fock=include_fock)
        return solve_vacuum_gap_and_mass(p, compute_mass=False)["lam"] - 1.0
    # Bracket carefully
    me_hi = -0.05
    me_lo = -3.0
    fhi = f_lam(me_hi)
    flo = f_lam(me_lo)
    if flo > 0:
        me_lo = -8.0
        flo = f_lam(me_lo)
    if not (fhi > 0 > flo):
        return {"T_K": T_K, "lam_ir": lam, "found": False, "f_hi": float(fhi), "f_lo": float(flo), "p0_conv": p0["converged"]}
    me_star = float(brentq(f_lam, me_lo, me_hi, xtol=1e-5, maxiter=25))
    ps = build_polaron_tuned(T_K=T_K, mu_eff_K=me_star, nk=nk, lam=lam, tol=tol, include_fock=include_fock)
    rs = solve_vacuum_gap_and_mass(ps, compute_mass=True)
    # Full finite-difference dlam/dmu_phys (includes dSig_rel/dmu and dE_pol/dmu)
    pp = build_polaron_tuned(T_K=T_K, mu_eff_K=me_star + h, nk=nk, lam=lam, tol=tol, include_fock=include_fock)
    pm = build_polaron_tuned(T_K=T_K, mu_eff_K=me_star - h, nk=nk, lam=lam, tol=tol, include_fock=include_fock)
    lp = solve_vacuum_gap_and_mass(pp, compute_mass=False)["lam"]
    lm = solve_vacuum_gap_and_mass(pm, compute_mass=False)["lam"]
    dlam_dmu_phys_fd = (lp - lm) / (pp["mu_phys"] - pm["mu_phys"])
    dme_dmuphys_fd = (2.0 * h / EH_K) / (pp["mu_phys"] - pm["mu_phys"])
    mB_fd = dlam_dmu_phys_fd / (-4.0 * rs["dlam_Q2_tot"])
    # Also compute bare-polaron-fixed-Epol shift vs exact E_b
    Eb_exact_K = 2.0 * (p0["mu_phys"] - ps["mu_phys"]) * EH_K
    Eb_Zw_K = -2.0 * me_star / ps["Z_w_0"]
    # Also independent 2D direct finite-Q check + convergence in n_theta and Q
    Q_t = 0.002
    l0 = verify_mB_direct_2d(ps, 0.0, n_theta=12, tol=1e-6)
    lQ = verify_mB_direct_2d(ps, Q_t, n_theta=12, tol=1e-6)
    dlam_Q2_2d = (lQ - l0) / (Q_t**2)
    mB_2d_Zw = (ps["Z_w_0"] * rs["dlam_dmu"]) / (-4.0 * dlam_Q2_2d)
    mB_2d_fd = dlam_dmu_phys_fd / (-4.0 * dlam_Q2_2d)
    return {
        "T_K": T_K, "lam_ir": lam, "nk": nk, "include_fock": include_fock, "found": True,
        "p0_conv": bool(p0["converged"]), "ps_conv": bool(ps["converged"]), "ps_res": float(ps["res"]),
        "n_at_0_cm3": float(p0["n_val"] / A0_CM**3),
        "n_at_star_cm3": float(ps["n_val"] / A0_CM**3),
        "mu_eff_star_K": me_star,
        "Eb_exact_K": float(Eb_exact_K),
        "Eb_Zw_K": float(Eb_Zw_K),
        "xi_pair_nm": float(rs["xi_pair_nm"]),
        "E_pol_meV": float(ps["E_pol"] * EH_MEV),
        "Z_w": float(ps["Z_w_0"]),
        "Z_k": float(ps["Z_k_0"]),
        "mp_ratio": float(ps["mp_ratio"]),
        "dme_dmuphys_fd": float(dme_dmuphys_fd),
        "dlam_Q2_dir": float(rs["dlam_Q2_dir"]),
        "dlam_Q2_ind": float(rs["dlam_Q2_ind"]),
        "dlam_Q2_tot": float(rs["dlam_Q2_tot"]),
        "dlam_Q2_2d": float(dlam_Q2_2d),
        "dlam_Q2_ratio_2d_pert": float(dlam_Q2_2d / rs["dlam_Q2_tot"]),
        "mB_over_2mstar_Zw_pert": float(rs["mB_over_2mstar"]),
        "mB_over_2mstar_Zw_2d": float(mB_2d_Zw / (2.0 * MSTAR)),
        "mB_over_2mstar_fd_pert": float(mB_fd / (2.0 * MSTAR)),
        "mB_over_2mstar_fd_2d": float(mB_2d_fd / (2.0 * MSTAR)),
        "mB_over_2mp_Zw_pert": float(rs["mB_over_2mp"]),
        "TBEC_over_TF_bare_Zw": float(0.218035 / rs["mB_over_2mstar"]),
        "TBEC_over_TFstar_Zw": float(0.218035 * ps["Z_w_0"] / rs["mB_over_2mstar"]),
        "TBEC_over_TF_bare_fd": float(0.218035 / (mB_fd / (2.0 * MSTAR))),
        "TBEC_over_TFstar_fd": float(0.218035 * ps["Z_w_0"] / (mB_fd / (2.0 * MSTAR))),
        "_ps": ps,
    }


def main():
    t0 = time.time()
    out = {"conv_nk": [], "conv_lam": [], "conv_tol": [], "bipolaron_runs": [], "bipolaron_2d_conv": [], "ref_comparison": []}

    print("=== 1. Convergence Tables at n = 1e16 cm^-3, T = 0.70 K (frozen-SigN Nambu GV) ===", flush=True)
    for nk in [180, 240, 320, 420]:
        m = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=nk, lam=1e9, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        lam_lin = solve_linearized_gap_direct(m, ns, tol=1e-5)
        sc = solve_nambu_state(m, ns_init=ns, tol=1e-6, max_iter=120, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m, sc, tol=1e-8, max_iter=150, damping=0.5)
        rec = {
            "nk": nk, "Z_kF": float(ns["Z_kF"]), "lam_lin": float(lam_lin),
            "mu_eff_K": float(sc["mu_eff"] * EH_K), "Delta_0_K": float(sc["Delta_0"] * EH_K),
            "gap_min_K": float(sc["gap_min"] * EH_K), "xi_pair_nm": float(sc["xi_pair_nm"]),
            "rho_bub_ratio": float(st["rho_bub_ratio"]), "rho_lad_ratio": float(st["rho_lad_ratio"]),
            "phi_tauF_rel_err": float(sc["phi_tauF_rel_err"]), "sc_conv": bool(sc["converged"]),
        }
        out["conv_nk"].append(rec)
        print(f"  nk={nk:3d}: Z={rec['Z_kF']:.5f} lam={rec['lam_lin']:.5f} D0={rec['Delta_0_K']:.4f}K xi={rec['xi_pair_nm']:.3f}nm bub={rec['rho_bub_ratio']:.5f} lad={rec['rho_lad_ratio']:.5f} tauF={rec['phi_tauF_rel_err']:.1e}", flush=True)

    for lam_ir in [1e8, 1e9, 1e10]:
        m = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=240, lam=lam_ir, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        lam_lin = solve_linearized_gap_direct(m, ns, tol=1e-5)
        sc = solve_nambu_state(m, ns_init=ns, tol=1e-6, max_iter=120, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m, sc, tol=1e-8, max_iter=150, damping=0.5)
        rec = {
            "lam_ir": float(lam_ir), "NwF": int(len(m.ir.wF)), "Z_kF": float(ns["Z_kF"]), "lam_lin": float(lam_lin),
            "Delta_0_K": float(sc["Delta_0"] * EH_K), "xi_pair_nm": float(sc["xi_pair_nm"]),
            "rho_bub_ratio": float(st["rho_bub_ratio"]), "rho_lad_ratio": float(st["rho_lad_ratio"]),
            "phi_tauF_rel_err": float(sc["phi_tauF_rel_err"]), "sc_conv": bool(sc["converged"]),
        }
        out["conv_lam"].append(rec)
        print(f"  lam={lam_ir:.0e} (NwF={rec['NwF']}): Z={rec['Z_kF']:.5f} lam={rec['lam_lin']:.5f} D0={rec['Delta_0_K']:.4f}K bub={rec['rho_bub_ratio']:.5f} lad={rec['rho_lad_ratio']:.5f} tauF={rec['phi_tauF_rel_err']:.1e}", flush=True)

    m_t = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=240, lam=1e9, eps_ir=1e-12)
    ns_t = m_t.solve_normal_state(method="GV", tol=1e-8, damping=0.5)
    for tol in [1e-5, 1e-6, 1e-7, 1e-8]:
        sc = solve_nambu_state(m_t, ns_init=ns_t, tol=tol, max_iter=150, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m_t, sc, tol=min(tol * 0.1, 1e-8), max_iter=150, damping=0.5)
        rec = {
            "tol": float(tol), "iters": int(sc["iters"]), "res": float(sc["res"]), "sc_conv": bool(sc["converged"]),
            "Delta_0_K": float(sc["Delta_0"] * EH_K), "rho_lad_ratio": float(st["rho_lad_ratio"]),
        }
        out["conv_tol"].append(rec)
        print(f"  tol={tol:.0e}: it={rec['iters']:3d} c={int(rec['sc_conv'])} res={rec['res']:.1e} D0={rec['Delta_0_K']:.5f}K lad={rec['rho_lad_ratio']:.6f}", flush=True)

    print("\n=== 2. Vacuum Bipolaron (E_b, xi_pair, m_B) & 2D Direct Verification ===", flush=True)
    ps_for_conv = None
    for T_K, lam_ir, inc_f in [(0.50, 1e8, True), (0.50, 1e8, False), (0.35, 1e8, True)]:
        rec = run_bipolaron_at_T(T_K=T_K, lam=lam_ir, nk=240, include_fock=inc_f)
        ps_tmp = rec.pop("_ps", None)
        if T_K == 0.35 and inc_f and ps_tmp is not None:
            ps_for_conv = ps_tmp
        elif T_K == 0.50 and inc_f and ps_for_conv is None:
            ps_for_conv = ps_tmp
        out["bipolaron_runs"].append(rec)
        if rec.get("found"):
            print(
                f"  T={T_K:.2f}K fock={int(inc_f)} lam={lam_ir:.0e} c={int(rec['ps_conv'])} n*={rec['n_at_star_cm3']:.2e}: "
                f"me*={rec['mu_eff_star_K']:.3f}K Eb_ex={rec['Eb_exact_K']:.3f}K Eb_Zw={rec['Eb_Zw_K']:.3f}K xi={rec['xi_pair_nm']:.2f}nm "
                f"Zw={rec['Z_w']:.4f} mp*={rec['mp_ratio']:.4f} dme/dmup={rec['dme_dmuphys_fd']:.3f} "
                f"mB/2m*(Zw_p={rec['mB_over_2mstar_Zw_pert']:.4f}, Zw_2d={rec['mB_over_2mstar_Zw_2d']:.4f}, fd_p={rec['mB_over_2mstar_fd_pert']:.4f}, 2d/p={rec['dlam_Q2_ratio_2d_pert']:.4f})",
                flush=True,
            )
        else:
            print(f"  T={T_K:.2f}K fock={int(inc_f)}: NOT FOUND ({rec})", flush=True)

    if ps_for_conv is not None:
        print(f"\n=== 3. 2D Direct Finite-Q Convergence (T={ps_for_conv['T_K']:.2f} K) ===", flush=True)
        rs_c = solve_vacuum_gap_and_mass(ps_for_conv, compute_mass=True)
        for n_th in [8, 12, 16]:
            l0 = verify_mB_direct_2d(ps_for_conv, 0.0, n_theta=n_th, tol=1e-6)
            for Q_v in ([0.001, 0.002, 0.004] if n_th == 12 else [0.002]):
                lQ = verify_mB_direct_2d(ps_for_conv, Q_v, n_theta=n_th, tol=1e-6)
                d2 = (lQ - l0) / (Q_v**2)
                rec = {
                    "n_theta": n_th, "Q_val": Q_v, "lam0": float(l0), "lamQ": float(lQ),
                    "dlam_Q2_2d": float(d2), "dlam_Q2_pert": float(rs_c["dlam_Q2_tot"]),
                    "ratio_2d_pert": float(d2 / rs_c["dlam_Q2_tot"]),
                }
                out["bipolaron_2d_conv"].append(rec)
                print(f"  n_theta={n_th:2d} Q={Q_v:.3f}: dlam_Q2_2d={d2:+.4e} (pert={rs_c['dlam_Q2_tot']:+.4e}, ratio={rec['ratio_2d_pert']:.4f})", flush=True)

    if os.path.isdir(REF_DIR) and os.path.isfile(os.path.join(REF_DIR, "efstar_line.csv")):
        print("\n=== 4. Reference Comparison vs arXiv:2607.18757 (ref/efstar_line.csv & z_scan.csv) ===", flush=True)
        ef_rows = list(csv.DictReader(open(os.path.join(REF_DIR, "efstar_line.csv"))))
        z_rows = list(csv.DictReader(open(os.path.join(REF_DIR, "z_scan.csv"))))
        for target_n in [1.58489319246e13, 7.94328234724e13, 3.98107170553e14, 1.99526231497e15, 1e16, 5.01187233627e16, 2.51188643151e17, 1.25892541179e18]:
            ef_m = min(ef_rows, key=lambda r: abs(np.log10(float(r["n_cm3"]) / target_n)))
            z_gw0 = min([r for r in z_rows if r["method"] == "GW0"], key=lambda r: abs(np.log10(float(r["n_cm3"]) / target_n)))
            z_sc = min([r for r in z_rows if r["method"] == "scGW"], key=lambda r: abs(np.log10(float(r["n_cm3"]) / target_n)))
            t_ref = float(ef_m["tc_K"])
            m_r = PolarGWModel(n_cm3=float(ef_m["n_cm3"]), T_K=t_ref, nk=240, lam=1e9 if t_ref >= 0.3 else 1e8, eps_ir=1e-12)
            ns_r = m_r.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
            lam_r = solve_linearized_gap_direct(m_r, ns_r, tol=1e-5)
            rec = {
                "n_cm3": float(ef_m["n_cm3"]), "T_pair_ref_scGW_K": t_ref,
                "E_F_ref_K": float(ef_m["E_F_K"]), "E_F_star_ref_K": float(ef_m["E_F_star_K"]),
                "Z_kF_ref_scGW_at_Tpair": float(ef_m["Z_kF_i0"]),
                "Z_kF_our_GV_at_Tpair": float(ns_r["Z_kF"]),
                "Z_pct_diff": float(100.0 * (ns_r["Z_kF"] - float(ef_m["Z_kF_i0"])) / float(ef_m["Z_kF_i0"])),
                "lam_our_GV_at_Tpair_ref": float(lam_r),
                "Z_kF_ref_GW0_T1K": float(z_gw0["Z_kF"]) if abs(np.log10(target_n / 1e16)) < 0.01 else float("nan"),
            }
            out["ref_comparison"].append(rec)
            print(f"  n={rec['n_cm3']:.2e} T_ref={t_ref:.4f}K: Z_ref={rec['Z_kF_ref_scGW_at_Tpair']:.4f} Z_GV={rec['Z_kF_our_GV_at_Tpair']:.4f} ({rec['Z_pct_diff']:+.2f}%) lam_GV={rec['lam_our_GV_at_Tpair_ref']:.4f}", flush=True)

    with open(os.path.join(OUT_DIR, "suite_2.json"), "w") as f:
        json.dump(out, f, indent=2)
    for name, rows in [
        ("conv_nk.csv", out["conv_nk"]),
        ("conv_lam.csv", out["conv_lam"]),
        ("conv_tol.csv", out["conv_tol"]),
        ("bipolaron_runs_ir.csv", out["bipolaron_runs"]),
        ("bipolaron_2d_conv_ir.csv", out["bipolaron_2d_conv"]),
        ("ref_comparison.csv", out["ref_comparison"]),
    ]:
        if rows:
            with open(os.path.join(OUT_DIR, name), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
    print(f"\nDONE! Saved to {OUT_DIR}/suite_2.json & CSVs. Total elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
