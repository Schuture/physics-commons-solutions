"""
Fast finishing script for PC-006871: fills in n=3e15 (seeded), n=1e17, n=1e18,
convergence tables (nk=180,240,320,420; lam=1e8,1e9,1e10; tol=1e-5..1e-8),
bipolaron (T=0.50 fock=1/0 + T=0.38 fock=1 + 2D finite-Q check), and saves
clean JSON + CSV artifacts into submission/PC-006871/.
"""
import csv, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solver_core import PolarGWModel, get_ir_basis, MSTAR, EPS_INF, EH_K, A0_CM, A0_NM
from nambu_stiffness import solve_linearized_gap_direct, solve_nambu_state, compute_phase_stiffness
from run_suite_1 import find_T_pair_GV, interp_phi, run_n_T_point, static_bcs_galilean_check
from run_suite_2 import run_bipolaron_at_T
from bipolaron_pair import solve_vacuum_gap_and_mass, verify_mB_direct_2d

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "submission", "PC-006871"))
REF_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "ref"))
os.makedirs(OUT_DIR, exist_ok=True)
ZETA_32 = 2.612375348685488
EPS0 = EPS_INF * float(np.prod((np.array([21.80, 55.72, 102.14]) / np.array([1.24, 22.39, 73.24])) ** 2))


def main():
    t0 = time.time()
    out = {}

    # 1. Anchor n=1e16, T=0.70 K (frozen) and seed n=3e15, 1e17, 1e18 cleanly!
    print("=== 1. Density Scan Completion (n=3e15 seeded, 1e17, 1e18) ===", flush=True)
    m16 = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=240, lam=1e9, eps_ir=1e-12)
    ns16 = m16.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
    sc16 = solve_nambu_state(m16, ns_init=ns16, tol=1e-6, max_iter=120, damping=0.35, update_SigN=False)

    def make_seed(n_c, T_K, lam_u, amp_K):
        m = PolarGWModel(n_cm3=n_c, T_K=T_K, nk=240, lam=lam_u, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        _, pv = solve_linearized_gap_direct(m, ns, tol=1e-5, return_vec=True)
        p0 = max(abs(float(pv[0, 0])), 1e-12)
        return (amp_K / EH_K) * (pv / p0) * np.sign(float(pv[0, 0]) + 1e-30)

    extra_rows = []
    # n=3e15: T_pair = 0.5281 K (already computed in task-618)
    for n_c, t_pair, fracs, amp0_K in [
        (3e15, 0.5281, [0.85, 0.70], 0.55),
        (1e17, 1.7973, [0.85, 0.70, 0.52], 1.8),
        (1e18, None,   [0.85, 0.70, 0.52], 3.5),
    ]:
        if t_pair is None:
            t_pair = find_T_pair_GV(n_c, 2.5, 5.5, nk=240, lam=1e9, eps_ir=1e-12)
        print(f"  n={n_c:.0e}: T_pair_GV={t_pair:.4f} K", flush=True)
        prev_p = None
        for frac in fracs:
            T_K = float(frac * t_pair)
            lam_u = 1e9 if T_K >= 0.40 else 1e8
            if prev_p is None:
                pi = make_seed(n_c, T_K, lam_u, amp0_K)
            else:
                pi = interp_phi(prev_p[0], prev_p[1], get_ir_basis(EH_K / T_K, lam=lam_u, eps=1e-12).wF)
            row, pair_p = run_n_T_point(n_c, T_K, nk=240, lam=lam_u, eps_ir=1e-12, update_SigN=False, phi_init=pi, tol=1e-6, max_iter=120)
            extra_rows.append(row)
            if row["sc_conv"] and row["Phi_0_K"] > 1e-3 and row["phi_tauF_rel_err"] < 1e-2:
                prev_p = pair_p
            print(
                f"    T={T_K:.3f}K ({T_K/t_pair:.2f}Tp): c={int(row['sc_conv'])} tauF={row['phi_tauF_rel_err']:.1e} "
                f"me={row['mu_eff_K']:+.3f}K D0={row['Delta_0_K']:.3f}K xi={row['xi_pair_nm']:.2f}nm "
                f"bcs={row['rho_bcs_ratio']:.3f} bub={row['rho_bub_ratio']:.4f} lad={row['rho_lad_ratio']:.4f} "
                f"(lc={int(row['conv_ladder'])}) Txy(dB)={row['Txy_dB_K']:.4f}K Txy(xi)={row['Txy_xi_K']:.4f}K",
                flush=True,
            )
    out["extra_density_rows"] = extra_rows

    # 2. Convergence tables at n=1e16, T=0.70 K (frozen-SigN)
    print("\n=== 2. Convergence Tables (n=1e16, T=0.70 K) ===", flush=True)
    conv_nk = []
    for nk in [180, 240, 320, 420]:
        m = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=nk, lam=1e9, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        lam_lin = solve_linearized_gap_direct(m, ns, tol=1e-5)
        sc = solve_nambu_state(m, ns_init=ns, tol=1e-6, max_iter=120, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m, sc, tol=1e-8, max_iter=150)
        rec = {
            "nk": nk, "Z_kF": float(ns["Z_kF"]), "lam_lin": float(lam_lin),
            "mu_eff_K": float(sc["mu_eff"] * EH_K), "Delta_0_K": float(sc["Delta_0"] * EH_K),
            "xi_pair_nm": float(sc["xi_pair_nm"]), "rho_bub_ratio": float(st["rho_bub_ratio"]),
            "rho_lad_ratio": float(st["rho_lad_ratio"]), "tauF": float(sc["phi_tauF_rel_err"]), "c": bool(sc["converged"]),
        }
        conv_nk.append(rec)
        print(f"  nk={nk:3d}: Z={rec['Z_kF']:.5f} lam={rec['lam_lin']:.5f} D0={rec['Delta_0_K']:.4f}K xi={rec['xi_pair_nm']:.3f}nm bub={rec['rho_bub_ratio']:.5f} lad={rec['rho_lad_ratio']:.5f}", flush=True)
    out["conv_nk"] = conv_nk

    conv_lam = []
    for lam_ir in [1e8, 1e9, 1e10]:
        m = PolarGWModel(n_cm3=1e16, T_K=0.70, nk=240, lam=lam_ir, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        lam_lin = solve_linearized_gap_direct(m, ns, tol=1e-5)
        sc = solve_nambu_state(m, ns_init=ns, tol=1e-6, max_iter=120, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m, sc, tol=1e-8, max_iter=150)
        rec = {
            "lam_ir": float(lam_ir), "NwF": int(len(m.ir.wF)), "Z_kF": float(ns["Z_kF"]), "lam_lin": float(lam_lin),
            "Delta_0_K": float(sc["Delta_0"] * EH_K), "rho_lad_ratio": float(st["rho_lad_ratio"]), "c": bool(sc["converged"]),
        }
        conv_lam.append(rec)
        print(f"  lam={lam_ir:.0e} (NwF={rec['NwF']}): Z={rec['Z_kF']:.5f} lam={rec['lam_lin']:.5f} D0={rec['Delta_0_K']:.4f}K lad={rec['rho_lad_ratio']:.5f}", flush=True)
    out["conv_lam"] = conv_lam

    conv_tol = []
    for tol in [1e-5, 1e-6, 1e-7, 1e-8]:
        sc = solve_nambu_state(m16, ns_init=ns16, tol=tol, max_iter=150, damping=0.35, update_SigN=False)
        st = compute_phase_stiffness(m16, sc, tol=min(tol * 0.1, 1e-8), max_iter=150)
        rec = {"tol": float(tol), "iters": int(sc["iters"]), "res": float(sc["res"]), "Delta_0_K": float(sc["Delta_0"] * EH_K), "rho_lad_ratio": float(st["rho_lad_ratio"]), "c": bool(sc["converged"])}
        conv_tol.append(rec)
        print(f"  tol={tol:.0e}: it={rec['iters']:3d} c={int(rec['c'])} D0={rec['Delta_0_K']:.5f}K lad={rec['rho_lad_ratio']:.6f}", flush=True)
    out["conv_tol"] = conv_tol

    # 3. Bipolaron (T=0.50 K fock=1/0, T=0.38 K fock=1) + 2D direct convergence
    print("\n=== 3. Bipolaron (E_b, xi_pair, m_B) + 2D Direct Verification ===", flush=True)
    bip = []
    ps_c = None
    for T_K, lam_ir, inc_f in [(0.50, 1e8, True), (0.50, 1e8, False), (0.38, 1e8, True)]:
        rec = run_bipolaron_at_T(T_K=T_K, lam=lam_ir, nk=240, include_fock=inc_f)
        ps_t = rec.pop("_ps", None)
        if T_K == 0.50 and inc_f and ps_t is not None:
            ps_c = ps_t
        bip.append(rec)
        if rec.get("found"):
            print(
                f"  T={T_K:.2f}K fock={int(inc_f)} n*={rec['n_at_star_cm3']:.2e}: me*={rec['mu_eff_star_K']:.3f}K "
                f"Eb_ex={rec['Eb_exact_K']:.3f}K Eb_Zw={rec['Eb_Zw_K']:.3f}K xi={rec['xi_pair_nm']:.2f}nm Zw={rec['Z_w']:.4f} mp*={rec['mp_ratio']:.4f} "
                f"mB/2m*(Zw_p={rec['mB_over_2mstar_Zw_pert']:.4f}, Zw_2d={rec['mB_over_2mstar_Zw_2d']:.4f}, fd_p={rec['mB_over_2mstar_fd_pert']:.4f}, 2d/p={rec['dlam_Q2_ratio_2d_pert']:.4f})",
                flush=True,
            )
    out["bipolaron_runs"] = bip

    conv_2d = []
    if ps_c is not None:
        rs_c = solve_vacuum_gap_and_mass(ps_c, compute_mass=True)
        for n_th in [8, 12, 16]:
            l0 = verify_mB_direct_2d(ps_c, 0.0, n_theta=n_th, tol=1e-6)
            for Q_v in ([0.001, 0.002, 0.004] if n_th == 12 else [0.002]):
                lQ = verify_mB_direct_2d(ps_c, Q_v, n_theta=n_th, tol=1e-6)
                d2 = (lQ - l0) / (Q_v**2)
                rec = {"n_theta": n_th, "Q_val": Q_v, "dlam_Q2_2d": float(d2), "dlam_Q2_pert": float(rs_c["dlam_Q2_tot"]), "ratio": float(d2 / rs_c["dlam_Q2_tot"])}
                conv_2d.append(rec)
                print(f"  2D n_th={n_th:2d} Q={Q_v:.3f}: ratio={rec['ratio']:.4f}", flush=True)
    out["bipolaron_2d_conv"] = conv_2d

    # Save JSON + CSVs
    with open(os.path.join(OUT_DIR, "finish_suite.json"), "w") as f:
        json.dump(out, f, indent=2)
    for name, rows in [
        ("extra_density_rows.csv", extra_rows),
        ("conv_nk.csv", conv_nk),
        ("conv_lam.csv", conv_lam),
        ("conv_tol.csv", conv_tol),
        ("bipolaron_runs.csv", bip),
        ("bipolaron_2d_conv.csv", conv_2d),
    ]:
        if rows:
            with open(os.path.join(OUT_DIR, name), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
    print(f"\nDONE! Elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
