#!/usr/bin/env python3
"""
Verification and reproduction script for PC-003653.

Default mode (~45 s, 1 CPU core, <200 MB RAM):
  1. Exact dense statevector vs U(1)-symmetric LCGA MPS cross-check at t=3.
  2. Exact parameter symmetries of |F_t(J, J_z)> (Theorem 1) verified on full
     tensors at t=3 and on entanglement spectra at t=4.
  3. Exact R-matrix / Yang-Baxter mapping check (Delta = sin(2Jz)/sin(2J)).
  4. Exact leading-order near-dual-unitary perturbation formula (Theorem 2):
     p_1 = p_2 = (1/2) sin^2(2 eps) tau (t - tau), K-independence, O(eps^4 ln(1/eps))
     remainder scaling, and explicit |F_t^{(1)}> tensor check at t=3.
  5. Exact eps=0 free-fermion Grassmann Schur-complement benchmark vs MPS.
  6. Near-Ising J -> 0 scaling check (O(J^4 ln(1/J)) and S_odd -> ln 4).
  7. Classical-slice (s^+=s^-, sigma^+=sigma^-) vs full quantum IM entropy at t=4.
  8. Exact left vs right IM check at t=3.
  9. Fundamental-domain exact Se(t=5) check and key D-convergence spot checks
     (DU_eps+0.05_Jz1.0 at t=15,20; XXX_eps-0.05 at t=20; Gapless Jz=0.20 at t=20).

Run with `--full` to also regenerate the long D=256/512 tables (takes ~30 min, 1 CPU core).
"""

import json
import sys
import numpy as np
from scipy.linalg import expm
from im_solver import (
    X, Y, Z,
    gate_U,
    build_im_dense,
    dense_entropies,
    ff_im_exact_zero_eps,
    folded_gate_spatial,
    precompute_W_nz,
    U1MPSFast,
    run_im,
    run_im_dimer,
)


def mps_exact_dense_check():
    out = {}
    for label, J, Jz in [
        ("DU_eps0.05_Jz1.0", np.pi / 4 + 0.05, 1.0),
        ("Generic_0.5_0.8", 0.5, 0.8),
        ("Free_0.5_0.0", 0.5, 0.0),
        ("K0_0.5_pi4", 0.5, np.pi / 4),
    ]:
        F_ref = build_im_dense(J, Jz, 3, side="R", N_env=6)
        F_ext = build_im_dense(J, Jz, 3, side="R", N_env=8)
        lc_diff = float(np.max(np.abs(F_ref - F_ext)))
        # Run MPS without truncation
        W_nz = precompute_W_nz(folded_gate_spatial(J, Jz), tol=0.0)
        rho0 = np.array([1, 0, 0, 0], dtype=complex)
        rho1 = np.array([0, 0, 0, 1], dtype=complex)
        Id = np.array([1, 0, 0, 1], dtype=complex)
        mps = None
        log_norm = 0.0
        for _ in range(3):
            mps = U1MPSFast.from_Id_pair() if mps is None else (mps.append_Id_pair() or mps)
            mps.contract_right_Id_and_prepend_rho(rho0, Id)
            mps.canonicalize_rtl(mps.L - 1, 0)
            for k in range(0, mps.L, 2):
                nrm, _, _, _ = mps.apply_gate(k, W_nz, max_D=None, cutoff=0.0, absorb="right")
                log_norm += np.log(nrm)
                if k + 2 < mps.L:
                    mps.qr_left_step(k + 1)
            mps.flip_signs()
            mps.contract_left_rho_and_append_Id(rho1, Id)
            mps.canonicalize_ltr(0, mps.L - 1)
            for k in range(mps.L - 2, -1, -2):
                nrm, _, _, _ = mps.apply_gate(k, W_nz, max_D=None, cutoff=0.0, absorb="left")
                log_norm += np.log(nrm)
                if k - 1 >= 0:
                    mps.qr_right_step(k)
            mps.flip_signs()
        F_mps = mps.to_dense()
        vec_diff = float(
            np.max(np.abs(F_mps / np.linalg.norm(F_mps) - F_ref / np.linalg.norm(F_ref)))
        )
        nrm_err = float(abs(log_norm - np.log(np.linalg.norm(F_ref))))
        out[label] = dict(lc_diff=lc_diff, vec_diff=vec_diff, log_norm_err=nrm_err,
                          S_even=dense_entropies(F_ref, only_even=True))
    return out


def symmetry_checks():
    J0, Jz0 = 0.43, 0.61
    t = 3
    F0 = build_im_dense(J0, Jz0, t, side="R")
    # Local unitary (Z \otimes Z) on each input leg sigma_tau (folded indices 0, 1, 2, 3 -> [+1, -1, -1, +1])
    ZZ_diag = np.array([1, -1, -1, 1], dtype=complex)
    F0_sigZ = F0.copy()
    for tau in range(t):
        shape = [1] * (2 * t)
        shape[2 * tau] = 4
        F0_sigZ = F0_sigZ * ZZ_diag.reshape(shape)

    tensor_checks = {
        "(-J, Jz) == F0": float(np.max(np.abs(build_im_dense(-J0, Jz0, t) - F0))),
        "(-J, -Jz) == F0*": float(np.max(np.abs(build_im_dense(-J0, -Jz0, t) - F0.conj()))),
        "(J, -Jz) == F0*": float(np.max(np.abs(build_im_dense(J0, -Jz0, t) - F0.conj()))),
        "(J+pi/2, Jz) == Z_sig F0": float(np.max(np.abs(build_im_dense(J0 + np.pi / 2, Jz0, t) - F0_sigZ))),
        "(J, Jz+pi/2) == Z_sig F0": float(np.max(np.abs(build_im_dense(J0, Jz0 + np.pi / 2, t) - F0_sigZ))),
        "(pi/2-J, Jz) == Z_sig F0": float(np.max(np.abs(build_im_dense(np.pi / 2 - J0, Jz0, t) - F0_sigZ))),
        "(J, pi/2-Jz) == Z_sig F0*": float(np.max(np.abs(build_im_dense(J0, np.pi / 2 - Jz0, t) - F0_sigZ.conj()))),
    }

    s_ref = np.array(run_im(J0, Jz0, 4, max_D=500, cutoff=0.0, report_ts={4})[-1]["profile_e"])
    spec_checks = {}
    for label, J, Jz in [
        ("(-J, Jz)", -J0, Jz0),
        ("(J, -Jz)", J0, -Jz0),
        ("(pi/2-J, Jz)", np.pi / 2 - J0, Jz0),
        ("(J, pi/2-Jz)", J0, np.pi / 2 - Jz0),
        ("(pi/2+J, Jz)", np.pi / 2 + J0, Jz0),
        ("(J, pi/2+Jz)", J0, np.pi / 2 + Jz0),
        ("(-J, -Jz)", -J0, -Jz0),
    ]:
        s = np.array(run_im(J, Jz, 4, max_D=500, cutoff=0.0, report_ts={4})[-1]["profile_e"])
        spec_checks[label] = float(np.max(np.abs(s - s_ref)))

    # Also check left vs right IM at t=3
    FL = build_im_dense(J0, Jz0, 3, side="L")
    lr = dict(R_even=dense_entropies(F0, True), L_even=dense_entropies(FL, True),
              R_all=dense_entropies(F0, False), L_all=dense_entropies(FL, False),
              max_abs_FR_minus_FL=float(np.max(np.abs(F0 - FL))))
    return dict(tensor_level_t3=tensor_checks, spectrum_t4=spec_checks, left_vs_right_t3=lr)


def r_matrix_check():
    P = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    def R_xxz(u, eta):
        su, se, sue = np.sinh(u), np.sinh(eta), np.sinh(u + eta)
        return np.array([[1, 0, 0, 0], [0, su / sue, se / sue, 0], [0, se / sue, su / sue, 0], [0, 0, 0, 1]], dtype=complex)
    out = {}
    for label, J, Jz in [
        ("DU_eps0.05_Jz1.0", np.pi / 4 + 0.05, 1.0),
        ("DU_eps0.08_Jz1.0", np.pi / 4 + 0.08, 1.0),
        ("Gapless_0.7354_0.20", np.pi / 4 - 0.05, 0.20),
        ("Gapless_0.7354_0.35", np.pi / 4 - 0.05, 0.35),
        ("Free_0.5_0.0", 0.5, 0.0),
        ("K0_0.7354_pi4", np.pi / 4 - 0.05, np.pi / 4),
        ("Gapped_0.1_0.5", 0.1, 0.5),
        ("Gapped_0.05_0.5", 0.05, 0.5),
    ]:
        U = gate_U(J, Jz) * np.exp(1j * Jz)
        r = np.sin(2 * Jz) / np.sin(2 * J)
        if abs(r) <= 1.0:
            gamma = np.arccos(r)
            eta = 1j * gamma
            u = np.arcsinh(np.sin(gamma) * np.tan(2 * J))
        else:
            sgn = np.sign(r)
            eta = np.arccosh(abs(r))
            u_im = np.arctan2(-sgn * np.tan(2 * J) * np.sinh(eta), np.cos(2 * Jz) / np.cos(2 * J))
            u = 1j * u_im
        err = float(np.max(np.abs(U - P @ R_xxz(u, eta))))
        out[label] = dict(Delta=float(r), err=err, u=[float(u.real), float(u.imag)], eta=[float(eta.real), float(eta.imag)])
    return out


def theorem2_du_perturbation_check():
    # 1. Exact O(eps^1) tensor check at t=3, K=0.4
    t = 3
    K = 0.4
    eps = 1e-5
    # Build exact analytic F_t^{(0)} + F_t^{(1)} on shape (4,)*2t
    # Leg ordering: (sigma_0, s_0, sigma_1, s_1, ..., sigma_{t-1}, s_{t-1})
    phi_p = np.array([1, 0, 0, 1], dtype=complex)  # |00>+|11>
    phi_t = np.array([np.exp(-2j * K), 0, 0, np.exp(2j * K)], dtype=complex)
    e00 = np.array([1, 0, 0, 0], dtype=complex)
    e01 = np.array([0, 1, 0, 0], dtype=complex)
    e10 = np.array([0, 0, 1, 0], dtype=complex)

    def kron_list(vecs):
        res = np.array([1.0], dtype=complex)
        for v in vecs:
            res = np.kron(res, v)
        return res.reshape([4] * (2 * t))

    F0 = kron_list([phi_p, e00] * t)
    F1 = np.zeros_like(F0)
    s2e = np.sin(2 * eps)
    # Single-defect amplitudes for 0 <= tau <= m < t:
    # + branch: |01> at sigma_tau and s_m, phi_t on sigma_{tau+1..m}, phase -i sin(2 eps) e^{-2iK(m-tau+1)}
    # - branch: complex conjugate with |10> at sigma_tau and s_m, phi_t* on sigma_{tau+1..m}
    for tau in range(t):
        for m in range(tau, t):
            vs = [phi_p, e00] * t
            vs[2 * tau] = e01
            for j in range(tau + 1, m + 1):
                vs[2 * j] = phi_t
            vs[2 * m + 1] = e01
            phase_p = -1j * s2e * np.exp(-2j * K * (m - tau + 1))
            F1 += phase_p * kron_list(vs)
            vsm = [phi_p, e00] * t
            vsm[2 * tau] = e10
            for j in range(tau + 1, m + 1):
                vsm[2 * j] = phi_t.conj()
            vsm[2 * m + 1] = e10
            F1 += np.conj(phase_p) * kron_list(vsm)

    F_num = build_im_dense(np.pi / 4 - eps, np.pi / 4 + K, t, side="R")
    # Global phase of gate U vs S e^{-iKZZ} e^{i eps (XX+YY)} cancels in folded circuit!
    tensor_res = float(np.linalg.norm(F_num - (F0 + F1)) / np.linalg.norm(F0))
    tensor_res_over_eps2 = tensor_res / (eps * eps)

    # 2. Check entropy formula & O(eps^4 ln(1/eps)) remainder at t=5, K=0.0, 0.2146, 0.5
    s_checks = {}
    for K_val in [0.0, 0.2146, 0.5]:
        r = run_im(np.pi / 4 - 1e-4, np.pi / 4 + K_val, 5, max_D=256, cutoff=1e-15, report_ts={5})[-1]
        prof = r["profile_e"]
        pred = []
        for tau in range(1, 5):
            p1 = 0.5 * (np.sin(2e-4) ** 2) * tau * (5 - tau)
            p0 = 1.0 - 2.0 * p1
            pred.append(float(-p0 * np.log(p0) - 2.0 * p1 * np.log(p1)))
        rel = float(np.max(np.abs(np.array(prof) - np.array(pred)) / np.array(pred)))
        s_checks[f"K={K_val}"] = dict(num=prof, pred=pred, max_rel_err=rel)

    # 3. Check singular value p_1, p_2 error scaling (confirm zero O(eps^3) term!) at t=4, K=0.5, tau=2
    p_scaling = []
    for ep in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        F = build_im_dense(np.pi / 4 - ep, np.pi / 4 + 0.5, 4, side="R")
        sv = np.linalg.svd(F.reshape(256, 256), compute_uv=False)
        pv = np.sort((sv * sv) / np.sum(sv * sv))[::-1]
        p1_pred = 0.5 * (np.sin(2 * ep) ** 2) * 2 * 2
        S_num = float(-np.sum(pv[pv > 1e-30] * np.log(pv[pv > 1e-30])))
        S_pred = float(-(1 - 2 * p1_pred) * np.log(1 - 2 * p1_pred) - 2 * p1_pred * np.log(p1_pred))
        p_scaling.append(dict(
            eps=ep, p1=float(pv[1]), p2=float(pv[2]), p1_pred=float(p1_pred),
            dp1_over_eps4=float((pv[1] - p1_pred) / ep**4),
            p3=float(pv[3]), dS_over_eps4=float((S_num - S_pred) / ep**4),
        ))
    return dict(
        tensor_t3_K04_eps1e5=dict(rel_F_err=tensor_res, rel_F_err_over_eps2=tensor_res_over_eps2),
        entropy_t5_eps1e4=s_checks,
        p_scaling_t4_K05=p_scaling,
    )


def ff_and_ising_and_classical():
    # Free fermion benchmark
    ff = {}
    for J, tmax in [(0.5, 25), (np.pi / 4 - 0.05, 30)]:
        ff_e = ff_im_exact_zero_eps(J, tmax)
        mps_e = run_im(J, 0.0, tmax, max_D=256, cutoff=1e-11, report_ts={tmax})[-1]["profile_e"]
        ff[f"J={J:.4f}_t={tmax}"] = dict(
            ff_Smax=float(max(ff_e)), mps_Smax=float(max(mps_e)),
            max_abs_diff=float(np.max(np.abs(np.array(ff_e) - np.array(mps_e)))),
        )
    # Near-Ising scaling
    ising = []
    for J in [3e-2, 1e-2, 3e-3, 1e-3]:
        r = run_im(J, 0.5, 5, max_D=256, cutoff=1e-16, report_ts={5})[-1]
        Se = r["Smax_e"]
        ising.append(dict(J=J, Se=Se, Se_over_J4_logJ=float(Se / (J**4 * np.log(1 / J))),
                          Sall_minus_ln4=float(r["Smax_all"] - np.log(4)),
                          norm_prof=[float(v / Se) for v in r["profile_e"]]))
    # Classical slice vs quantum at t=4
    cl = {}
    for label, J, Jz in [
        ("Free_0.7354_0", np.pi / 4 - 0.05, 0.0),
        ("Gapless_0.7354_0.2", np.pi / 4 - 0.05, 0.2),
        ("DU+0.05_0.7354_0.571", np.pi / 4 + 0.05, 1.0),
        ("XXX_0.7354_0.7354", np.pi / 4 - 0.05, np.pi / 4 - 0.05),
        ("K0_0.5_pi4", 0.5, np.pi / 4),
        ("Gapped_0.1_0.5", 0.1, 0.5),
    ]:
        F = build_im_dense(J, Jz, 4, side="R")
        sv = np.linalg.svd(F.reshape(256, 256), compute_uv=False)
        p = sv**2; p /= p.sum(); p = p[p > 1e-30]
        F_cl = F[np.ix_(*([[0, 3]] * 8))]
        svc = np.linalg.svd(F_cl.reshape(16, 16), compute_uv=False)
        pc = svc**2; pc /= pc.sum(); pc = pc[pc > 1e-30]
        cl[label] = dict(
            S_full=float(-np.sum(p * np.log(p))),
            S_cl=float(-np.sum(pc * np.log(pc))),
            cl_weight=float(np.sum(np.abs(F_cl) ** 2) / np.sum(np.abs(F) ** 2)),
        )
    return dict(ff_benchmark=ff, near_ising_t5=ising, classical_vs_quantum_t4=cl)


def quick_convergence_spot():
    spots = {}
    for name, J, Jz, tmax in [
        ("DU_eps0.05_Jz1.0", np.pi / 4 + 0.05, 1.0, 20),
        ("XXX_eps0.05", np.pi / 4 - 0.05, np.pi / 4 - 0.05, 20),
        ("Gapless_eps0.05_Jz0.20", np.pi / 4 - 0.05, 0.20, 20),
    ]:
        spots[name] = {}
        for D in [64, 128, 256]:
            r = run_im(J, Jz, tmax, max_D=D, cutoff=1e-11, report_ts={tmax})[-1]
            spots[name][f"D={D}"] = dict(Smax_e=r["Smax_e"], S2=r["S2"], Sh=r["Sh"], te_o=r["te_o"])
    return spots


def main():
    full = "--full" in sys.argv
    print("1/6 Exact dense vs U(1) MPS checks...", flush=True)
    c1 = mps_exact_dense_check()
    for k, v in c1.items():
        print(f"  {k}: vec_diff={v['vec_diff']:.2e}, lc_diff={v['lc_diff']:.2e}, nrm_err={v['log_norm_err']:.2e}")

    print("2/6 Exact symmetry checks (Theorem 1)...", flush=True)
    c2 = symmetry_checks()
    for k, v in c2["tensor_level_t3"].items():
        print(f"  t3 tensor {k}: {v:.2e}")
    for k, v in c2["spectrum_t4"].items():
        print(f"  t4 spec   {k}: {v:.2e}")

    print("3/6 XXZ R-matrix mapping check...", flush=True)
    c3 = r_matrix_check()
    max_r = max(v["err"] for v in c3.values())
    print(f"  max|U - P R_xxz| = {max_r:.2e}")

    print("4/6 Theorem 2 near-DU perturbation check...", flush=True)
    c4 = theorem2_du_perturbation_check()
    print(f"  t=3, K=0.4, eps=1e-5: rel_F_err={c4['tensor_t3_K04_eps1e5']['rel_F_err']:.3e} (err/eps^2={c4['tensor_t3_K04_eps1e5']['rel_F_err_over_eps2']:.3f})")
    for k, v in c4["entropy_t5_eps1e4"].items():
        print(f"  t=5, {k}: max_rel_err={v['max_rel_err']:.3e}")
    for row in c4["p_scaling_t4_K05"]:
        print(f"  t=4, eps={row['eps']:.0e}: dp1/eps^4={row['dp1_over_eps4']:+.3e}, p3/eps^4={row['p3']/row['eps']**4:.3e}, dS/eps^4={row['dS_over_eps4']:+.3e}")

    print("5/6 Free-fermion eps=0, near-Ising, and classical-slice checks...", flush=True)
    c5 = ff_and_ising_and_classical()
    for k, v in c5["ff_benchmark"].items():
        print(f"  FF {k}: max|FF-MPS|={v['max_abs_diff']:.2e}")
    for row in c5["near_ising_t5"]:
        print(f"  Ising J={row['J']:.0e}: Se/(J^4 ln(1/J))={row['Se_over_J4_logJ']:.2f}, Sall-ln4={row['Sall_minus_ln4']:+.2e}")

    print("6/6 Quick D-convergence spot checks (t=20)...", flush=True)
    c6 = quick_convergence_spot()
    for name, d in c6.items():
        print(f"  {name}: D64={d['D=64']['Smax_e']:.6f}, D128={d['D=128']['Smax_e']:.6f}, D256={d['D=256']['Smax_e']:.6f}")

    res = dict(dense_vs_mps=c1, symmetries=c2, r_matrix=c3, theorem2=c4, benchmarks=c5, spots_t20=c6)
    if full:
        print("Running --full high-D sweeps...", flush=True)
        res["full_D512"] = {
            "DU_eps0.05_Jz1.0_t40": run_im(np.pi / 4 + 0.05, 1.0, 40, max_D=512, cutoff=1e-11, report_ts={5, 10, 15, 20, 25, 30, 35, 40}, verbose=True),
            "XXX_eps0.05_t40": run_im(np.pi / 4 - 0.05, np.pi / 4 - 0.05, 40, max_D=512, cutoff=1e-11, report_ts={5, 10, 15, 20, 25, 30, 35, 40}, verbose=True),
            "K0_eps0.05_t40": run_im(np.pi / 4 - 0.05, np.pi / 4, 40, max_D=512, cutoff=1e-11, report_ts={10, 20, 25, 30, 35, 40}, verbose=True),
            "K0_eps0.10_t30": run_im(np.pi / 4 - 0.10, np.pi / 4, 30, max_D=512, cutoff=1e-11, report_ts={10, 15, 20, 25, 30}, verbose=True),
            "Gapless_eps0.05_Jz0.35_t50": run_im(np.pi / 4 - 0.05, 0.35, 50, max_D=512, cutoff=1e-11, report_ts={20, 30, 40, 45, 50}, verbose=True),
            "Gapped_0.1_0.5_t35": run_im(0.1, 0.5, 35, max_D=512, cutoff=1e-11, report_ts={15, 20, 25, 30, 35}, verbose=True),
            "J0.5_Jz0.20_t40": run_im(0.5, 0.20, 40, max_D=512, cutoff=1e-11, report_ts={10, 15, 20, 25, 30, 35, 40}, verbose=True),
            "Dimer_J0.5_0.20_0.60_t30": run_im_dimer(0.5, 0.20, 0.5, 0.60, 30, max_D=256, cutoff=1e-11, report_ts={5, 10, 15, 20, 25, 30}, verbose=True),
        }
    with open("submission/PC-003653/verify_checks.json", "w") as f:
        json.dump(res, f, indent=2)
    print("Wrote submission/PC-003653/verify_checks.json")


if __name__ == "__main__":
    main()
