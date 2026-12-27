"""
Revision suite for PC-006871:
  1. Fixed-grid pole-subtracted direct-Lorentzian vacuum bipolaron scan
     (T = 0.50 K down to T = 0.00 K) with direct 2D finite-Q verification,
     eliminating the moving-grid artifact in finite-difference m_B and the
     low-T sparse-IR tau ringing instability.
  2. Momentum-grid (nk = 240, 340, 440, 640), frequency-grid (n_ex = 30, 45, 60),
     and FD-step (h_K = 0.01, 0.02, 0.04 K) convergence tables at T = 0.38, 0.20, 0.16 K,
     plus 2D angular/Q convergence at T = 0.16 K and bare-G0 thermal Pauli-blocking check.
  3. Pole-subtracted direct-Lorentzian low-T Nambu-Gor'kov and Ward-consistent
     phase stiffness down to T = 0.15 K at n = 1e16 cm^-3 (both frozen-SigN and
     full self-consistent Nambu-Gor'kov) and n = 3e16, 3e15, 1e15 cm^-3.
  4. Optional `--part checks` suite reproducing the direct-Lorentzian normal-state
     Ward check (n_ex = 45, 75, 110), low-T stiffness convergence (n_ex = 45, 75, 110
     at T = 0.15 K full Nambu with tau_1 vertex check; nk = 240, 340, 440 at T = 0.20 K),
     and (when sparse_ir is installed) analytic pole-subtraction and fixed-grid IR
     bipolaron cross-checks.

Runs on 1 CPU core by default (OMP_NUM_THREADS=1) and writes clean CSV + JSON
files directly into the directory containing this script.
"""
import argparse
import csv
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solver_core import (
    MSTAR,
    EPS_INF,
    W_TO,
    W_LO,
    EH_K,
    A0_CM,
    f3_nu,
    make_smooth_w_grid,
)
from bipolaron_pair import (
    make_fixed_bipolaron_kgrid,
    solve_vacuum_gap_and_mass,
    verify_mB_direct_2d,
    run_bipolaron_direct_at_T,
)
from nambu_stiffness import solve_nambu_stiffness_direct

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
ZETA_32 = 2.612375348685488
EPS0 = EPS_INF * float(np.prod((np.array([21.80, 55.72, 102.14]) / np.array([1.24, 22.39, 73.24])) ** 2))


def sanitize_json(obj):
    """Recursively replace non-finite floats (NaN/Inf) with None for strict RFC 8259 JSON."""
    if isinstance(obj, float):
        return obj if np.isfinite(obj) else None
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return v if np.isfinite(v) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    return obj


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def run_bare_g0_thermal_check(nk=340, n_ex=45, mu_K=-0.65):
    """Verify thermal Pauli-blocking reduction of apparent m_B(T) for bare G0 (exact T=0 value = 1)."""
    k, wk, M0, M1 = make_fixed_bipolaron_kgrid(nk=nk, k_mu_ref_K=1.5)
    VC0 = (4.0 * np.pi / EPS_INF) * M0
    VC1 = (4.0 * np.pi / EPS_INF) * M1
    eps_k = k**2 / (2.0 * MSTAR)
    rows = []
    for T_K in [0.50, 0.38, 0.30, 0.20, 0.16, 0.10, 0.05, 0.00]:
        beta = None if T_K == 0.0 else (EH_K / T_K)
        w, W_mats = make_smooth_w_grid(beta=beta, n_ex=n_ex, w_max=50000.0)

        class _FreqAdapter:
            pass

        ir_d = _FreqAdapter()
        ir_d.wF = w
        ir_d.W_mats_F = W_mats
        pol_b = {
            "T_K": T_K, "mu_eff": mu_K / EH_K, "ir": ir_d, "k": k, "wk": wk, "eps_k": eps_k,
            "M0": M0, "M1": M1, "VC0": VC0, "VC1": VC1,
            "FW_even": 0.5 * (f3_nu(w[:, None] - w[None, :]) + f3_nu(w[:, None] + w[None, :])) * W_mats[None, :],
            "FW_odd": 0.5 * (f3_nu(w[:, None] - w[None, :]) - f3_nu(w[:, None] + w[None, :])) * W_mats[None, :],
            "Sig_rel": np.zeros((len(w), len(k)), dtype=np.complex128), "Z_w_0": 1.0, "mp_ratio": 1.0,
        }
        rb = solve_vacuum_gap_and_mass(pol_b, mu_eff_override=mu_K / EH_K, compute_mass=True, use_bare=True)
        rows.append({
            "T_K": T_K, "mu_K": mu_K,
            "abs_mu_over_T": float(abs(mu_K) / T_K) if T_K > 0 else float("inf"),
            "mB_over_2mstar_bareG0": float(rb["mB_over_2mstar"]),
        })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["all", "bipolaron", "stiffness", "checks"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    suite_path = os.path.join(OUT_DIR, "revision_suite.json")
    out = {}
    if args.part in ("bipolaron", "stiffness") and os.path.isfile(suite_path):
        try:
            with open(suite_path) as f:
                out = json.load(f)
        except Exception:
            out = {}

    if args.part in ("all", "bipolaron"):
        print("=== 1. Fixed-grid Pole-Subtracted Vacuum Bipolaron T-scan (0.50 K -> 0.00 K, nk=340) ===", flush=True)
        t_scan = []
        ps16, rs16 = None, None
        for T_K in [0.50, 0.38, 0.30, 0.25, 0.20, 0.16, 0.15, 0.10, 0.05, 0.00]:
            rec, ps, rs = run_bipolaron_direct_at_T(
                T_K, nk=340, n_ex=45, h_K=0.02, do_2d=(T_K in (0.38, 0.20, 0.16, 0.00)), Q_t=0.001
            )
            t_scan.append(rec)
            if T_K == 0.16:
                ps16, rs16 = ps, rs
            print(
                f"  T={T_K:4.2f}K: n*={rec['n_at_star_cm3']:.2e} me*={rec['mu_eff_star_K']:.4f}K "
                f"Eb_ex={rec['Eb_exact_K']:.4f}K Eb_Zw={rec['Eb_Zw_K']:.4f}K xi={rec['xi_pair_nm']:.2f}nm "
                f"mp*={rec['mp_ratio']:.4f} mB_Zw={rec['mB_over_2mstar_Zw_pert']:.4f} "
                f"mB_fd={rec['mB_over_2mstar_fd_pert']:.4f}",
                flush=True,
            )
        out["bipolaron_runs"] = t_scan
        write_csv(os.path.join(OUT_DIR, "bipolaron_runs.csv"), t_scan)

        print("\n=== 2. Fixed-grid Bipolaron Convergence (nk, n_ex, h_K) ===", flush=True)
        nk_conv = []
        for T_K in [0.38, 0.20, 0.16]:
            for nk in [240, 340, 440, 640]:
                rec, _, _ = run_bipolaron_direct_at_T(T_K, nk=nk, n_ex=45, h_K=0.02, do_2d=False)
                nk_conv.append(rec)
                print(
                    f"  T={T_K:.2f}K nk={nk:3d}: me*={rec['mu_eff_star_K']:.4f}K "
                    f"mB_Zw={rec['mB_over_2mstar_Zw_pert']:.4f} mB_fd={rec['mB_over_2mstar_fd_pert']:.4f}",
                    flush=True,
                )
        for n_ex, h_K in [(30, 0.02), (45, 0.01), (45, 0.04), (60, 0.02)]:
            rec, _, _ = run_bipolaron_direct_at_T(0.16, nk=340, n_ex=n_ex, h_K=h_K, do_2d=False)
            nk_conv.append(rec)
            print(
                f"  T=0.16K n_ex={n_ex:2d} h={h_K:.2f}K: "
                f"mB_Zw={rec['mB_over_2mstar_Zw_pert']:.4f} mB_fd={rec['mB_over_2mstar_fd_pert']:.4f}",
                flush=True,
            )
        out["bipolaron_nk_conv"] = nk_conv
        write_csv(os.path.join(OUT_DIR, "bipolaron_nk_conv.csv"), nk_conv)

        print("\n=== 3. Direct 2D Finite-Q Convergence at T=0.16 K ===", flush=True)
        conv_2d = []
        if ps16 is not None:
            for n_th in [8, 12, 16]:
                l0 = verify_mB_direct_2d(ps16, 0.0, n_theta=n_th, tol=1e-7)
                for Q_v in ([0.0005, 0.001, 0.002, 0.004] if n_th == 12 else [0.001]):
                    lQ = verify_mB_direct_2d(ps16, Q_v, n_theta=n_th, tol=1e-7)
                    d2 = (lQ - l0) / (Q_v**2)
                    rec = {
                        "T_K": 0.16, "n_theta": n_th, "Q_val": Q_v,
                        "dlam_Q2_2d": float(d2), "dlam_Q2_pert": float(rs16["dlam_Q2_tot"]),
                        "ratio": float(d2 / rs16["dlam_Q2_tot"]),
                    }
                    conv_2d.append(rec)
                    print(f"  2D T=0.16K n_th={n_th:2d} Q={Q_v:.4f}: ratio={rec['ratio']:.5f}", flush=True)
        out["bipolaron_2d_conv_T0p16"] = conv_2d
        # Combine with T=0.50 K 2D rows from finish_suite.json (if present) when writing bipolaron_2d_conv.csv
        rows_2d_csv = []
        fin_path = os.path.join(OUT_DIR, "finish_suite.json")
        if os.path.isfile(fin_path):
            try:
                fin_data = json.load(open(fin_path))
                for r0 in fin_data.get("bipolaron_2d_conv", []):
                    rows_2d_csv.append({
                        "T_K": 0.5,
                        "n_theta": r0["n_theta"],
                        "Q_val": r0["Q_val"],
                        "dlam_Q2_2d": r0["dlam_Q2_2d"],
                        "dlam_Q2_pert": r0["dlam_Q2_pert"],
                        "ratio": r0["ratio"],
                    })
            except Exception:
                pass
        rows_2d_csv.extend(conv_2d)
        write_csv(os.path.join(OUT_DIR, "bipolaron_2d_conv.csv"), rows_2d_csv)

        print("\n=== 4. Bare-G0 Thermal Pauli-Blocking Diagnostic ===", flush=True)
        bare_rows = run_bare_g0_thermal_check()
        out["bare_g0_thermal"] = bare_rows
        for r in bare_rows:
            print(f"  T={r['T_K']:.2f}K: mB/(2m*)_bareG0 = {r['mB_over_2mstar_bareG0']:.5f}", flush=True)

    if args.part in ("all", "stiffness"):
        print("\n=== 5. Low-T Pole-Subtracted Nambu-Gor'kov Phase Stiffness ===", flush=True)
        stiff_rows = []
        # n = 1e16: frozen down to 0.15 K (n_ex=75) and full at 0.35, 0.20, 0.15 K
        pw, pk, pp = None, None, None
        saved = {}
        for T_K in [0.70, 0.50, 0.40, 0.35, 0.30, 0.25, 0.20, 0.15]:
            r = solve_nambu_stiffness_direct(1e16, T_K, nk=240, n_ex=75, update_SigN=False, phi_init=pp, w_prev=pw, k_prev=pk)
            pw, pk, pp = r.pop("_w"), r.pop("_k"), r.pop("_Phi")
            saved[T_K] = (pw, pk, pp)
            stiff_rows.append(r)
            print(f"  [frz 1e16] T={T_K:.3f}K lad={r['rho_lad_ratio']:.5f} (1/lad={r['inv_rho_lad_ratio']:.4f}) Txy(dB)={r['Txy_dB_K']:.4f}K", flush=True)
        for T_K in [0.35, 0.20, 0.15]:
            pw, pk, pp = saved[T_K]
            r = solve_nambu_stiffness_direct(1e16, T_K, nk=240, n_ex=75, update_SigN=True, phi_init=pp, w_prev=pw, k_prev=pk)
            r.pop("_w"); r.pop("_k"); r.pop("_Phi")
            stiff_rows.append(r)
            print(f"  [FULL 1e16] T={T_K:.3f}K lad={r['rho_lad_ratio']:.5f} (1/lad={r['inv_rho_lad_ratio']:.4f}) Txy(dB)={r['Txy_dB_K']:.4f}K", flush=True)
        # Other ultradilute densities: 3e16, 3e15, 1e15
        for n_c, Ts in [(3e16, [0.603, 0.35, 0.25]), (3e15, [0.37, 0.20, 0.15]), (1e15, [0.20, 0.15])]:
            pw, pk, pp = None, None, None
            for T_K in Ts:
                r = solve_nambu_stiffness_direct(n_c, T_K, nk=240, n_ex=75, update_SigN=False, phi_init=pp, w_prev=pw, k_prev=pk)
                pw, pk, pp = r.pop("_w"), r.pop("_k"), r.pop("_Phi")
                stiff_rows.append(r)
                print(f"  [frz {n_c:.0e}] T={T_K:.3f}K lad={r['rho_lad_ratio']:.5f} (1/lad={r['inv_rho_lad_ratio']:.4f}) Txy(dB)={r['Txy_dB_K']:.4f}K", flush=True)
        out["lowT_stiffness"] = stiff_rows
        write_csv(os.path.join(OUT_DIR, "lowT_stiffness.csv"), stiff_rows)

    if args.part == "checks":
        chk = {}
        print("=== C1. Direct-Lorentzian Normal-State Ward Check (n=1e16, T=1.0 K) ===", flush=True)
        ward_rows = []
        for n_ex in [45, 75, 110]:
            r = solve_nambu_stiffness_direct(1e16, 1.0, nk=240, n_ex=n_ex, update_SigN=False, phi_init="NORMAL")
            r.pop("_w"); r.pop("_k"); r.pop("_Phi")
            ward_rows.append({"n_ex": n_ex, "Nw": r["Nw"], "rho_bub_ratio": r["rho_bub_ratio"], "rho_lad_ratio": r["rho_lad_ratio"], "res_ladder": r["res_ladder"]})
            print(f"  n_ex={n_ex:3d} (Nw={r['Nw']:4d}): bub={r['rho_bub_ratio']:+.5f} lad={r['rho_lad_ratio']:+.4e}", flush=True)
        chk["normal_ward_direct"] = ward_rows

        print("\n=== C2. Low-T Stiffness n_ex Convergence & tau_1 Vertex Check (n=1e16, T=0.15 K, full) ===", flush=True)
        nex_rows = []
        for n_ex in [45, 75, 110]:
            r = solve_nambu_stiffness_direct(1e16, 0.15, nk=240, n_ex=n_ex, update_SigN=True, compute_v03=(n_ex == 75))
            r.pop("_w"); r.pop("_k"); r.pop("_Phi")
            nex_rows.append(r)
            extra = f" v03={r['rho_v03_ratio']:.5f} (tau1_diff={100*r['tau1_rel_diff']:.4f}%)" if "rho_v03_ratio" in r else ""
            print(f"  n_ex={n_ex:3d} (Nw={r['Nw']:4d}): lad={r['rho_lad_ratio']:.5f} (1/lad={r['inv_rho_lad_ratio']:.4f}) Txy(dB)={r['Txy_dB_K']:.5f}K{extra}", flush=True)
        chk["stiff_nex_T0p15_full"] = nex_rows

        print("\n=== C3. Low-T Stiffness nk Convergence (n=1e16, T=0.20 K, frozen, n_ex=45) ===", flush=True)
        nk_rows = []
        for nk in [240, 340, 440]:
            r = solve_nambu_stiffness_direct(1e16, 0.20, nk=nk, n_ex=45, update_SigN=False)
            r.pop("_w"); r.pop("_k"); r.pop("_Phi")
            nk_rows.append(r)
            print(f"  nk={nk:3d}: D0={r['Delta_0_K']:.4f}K xi={r['xi_pair_nm']:.3f}nm lad={r['rho_lad_ratio']:.5f}", flush=True)
        chk["stiff_nk_T0p20_frozen"] = nk_rows

        from solver_core import sparse_ir as _sir
        if _sir is not None:
            from solver_core import PolarGWModel, sig_dyn_pole_exact, fermi_tau_ref
            from nambu_stiffness import sig_dyn_G1ref_exact_03, _G1_0_tauF
            from run_suite_2 import run_bipolaron_at_T

            print("\n=== C4. Analytic Pole Subtraction vs Sparse-IR (G0V & G1_ref) ===", flush=True)
            m = PolarGWModel(n_cm3=1e16, T_K=1.0, nk=240, lam=1e9, eps_ir=1e-12)
            xi = m.eps_k - m.EF
            w = m.ir.wF
            G0_tF = fermi_tau_ref(xi, m.ir.tauF, m.beta)
            fac_tF = (4.0 * np.pi / m.eps_inf) * m.dF3_tauF[:, None]
            Sig_IR = m.ir.tauF_to_wF(-fac_tF * (G0_tF @ m.M_coul_0.T))
            VC0 = (4.0 * np.pi / m.eps_inf) * m.M_coul_0
            Sig_ex = sig_dyn_pole_exact(w, xi, m.beta) @ VC0.T
            g0v_abs = float(np.max(np.abs(Sig_ex - Sig_IR)))
            g0v_rel = float(g0v_abs / np.max(np.abs(Sig_IR)))
            phi_r = np.full_like(xi, 1.0 / EH_K)
            E_r = np.sqrt(xi**2 + phi_r**2)
            v_b = m.k / m.mstar
            G1_unit_ref = (E_r[None, :]**2 - w[:, None]**2) / ((w[:, None]**2 + E_r[None, :]**2)**2)
            G1_0_tF = _G1_0_tauF(m, v_b[None, :] * G1_unit_ref, {"xi_tilde": xi[None, :], "Phi_w": phi_r[None, :]}) / v_b[None, :]
            S0_IR = m.ir.tauF_to_wF(-fac_tF * (G1_0_tF @ m.M_coul_1.T)).real
            S0_ex, _ = sig_dyn_G1ref_exact_03(w, xi, E_r, m.beta)
            VC1 = (4.0 * np.pi / m.eps_inf) * m.M_coul_1
            g1_abs = float(np.max(np.abs(S0_ex @ VC1.T - S0_IR)))
            g1_rel = float(g1_abs / np.max(np.abs(S0_IR)))
            chk["pole_sub_vs_IR"] = {"G0V_abs_Ha": g0v_abs, "G0V_rel": g0v_rel, "G1ref_S0_abs": g1_abs, "G1ref_S0_rel": g1_rel}
            print(f"  G0V rel={g0v_rel:.3e}, G1_ref S0 rel={g1_rel:.3e}", flush=True)

            print("\n=== C5. Fixed-grid IR vs Direct-Lorentzian Bipolaron (T=0.38 K, nk=340) ===", flush=True)
            rec_ir = run_bipolaron_at_T(T_K=0.38, lam=1e8, nk=340, include_fock=True, tol=1e-10, h=0.02)
            rec_ir.pop("_ps", None)
            rec_dir, _, _ = run_bipolaron_direct_at_T(0.38, nk=340, n_ex=45, h_K=0.02, do_2d=False)
            chk["bipolaron_ir_vs_direct_T0p38"] = {"IR": rec_ir, "Direct": rec_dir}
            print(f"  IR: mB_Zw={rec_ir['mB_over_2mstar_Zw_pert']:.5f}, mB_fd={rec_ir['mB_over_2mstar_fd_pert']:.5f} | "
                  f"Direct: mB_Zw={rec_dir['mB_over_2mstar_Zw_pert']:.5f}, mB_fd={rec_dir['mB_over_2mstar_fd_pert']:.5f}", flush=True)

        with open(os.path.join(OUT_DIR, "revision_checks.json"), "w") as f:
            json.dump(sanitize_json(chk), f, indent=2, allow_nan=False)
        print(f"\nCHECKS DONE! Elapsed: {time.time() - t0:.1f}s", flush=True)
        return

    with open(suite_path, "w") as f:
        json.dump(sanitize_json(out), f, indent=2, allow_nan=False)
    print(f"\nDONE! Elapsed: {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
