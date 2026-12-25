#!/usr/bin/env python3
"""Diagnostic: verify form factors numerically + run Bi2Se3 multi-channel Eliashberg."""
import numpy as np
import dirac_rpa as dr
import eliashberg as el


def verify_form_factors():
    print("=== Direct 4-band verification of F_c(p, p', x) ===")
    M, vp, vz = 0.15, 3.33, 2.26
    p, pp = 0.35, 0.25
    # Test isotropic rescaled coordinates (set vp=vz=1)
    rng = np.random.default_rng(42)
    # Build random pairs (k, k') with fixed cos(alpha) = x
    for x in [-0.7, 0.0, 0.6]:
        # Take n_s random orthonormal frames
        n_s = 2000
        # Random unit vector u1
        u1 = rng.normal(size=(n_s, 3))
        u1 /= np.linalg.norm(u1, axis=1, keepdims=True)
        # Random perp unit vector u2
        v = rng.normal(size=(n_s, 3))
        v -= np.sum(v * u1, axis=1, keepdims=True) * u1
        u2 = v / np.linalg.norm(v, axis=1, keepdims=True)
        up = x * u1 + np.sqrt(1 - x**2) * u2
        k1 = p * u1
        k2 = pp * up
        L = dr.overlap_matrix_vec(k1, k2, M, 1.0, 1.0)
        Ld = np.conj(np.swapaxes(L, -1, -2))
        SX, SY, SZ = dr._SX, dr._SY, dr._SZ

        def proj_val(d1, d2):
            # d1, d2: (n_s, 3) -> mean( (1/2) Tr[ (d1.s) L (d2.s) L^dag ] ) / mean( |d1|^2 )
            D1 = d1[:, 0, None, None]*SX + d1[:, 1, None, None]*SY + d1[:, 2, None, None]*SZ
            D2 = d2[:, 0, None, None]*SX + d2[:, 1, None, None]*SY + d2[:, 2, None, None]*SZ
            num = 0.5 * np.einsum("iab,ibc,icd,ida->i", D1, L, D2, Ld).real
            return np.mean(num) / np.mean(np.sum(d1 * d1, axis=1))

        # A1g
        f_a1g = np.mean(0.5 * np.einsum("iab,iba->i", L, Ld).real)
        # A1u (Fu-Berg Delta_2): d(k) = (-kx, -ky, kz)/k
        d1_a1u = np.column_stack([-u1[:, 0], -u1[:, 1], u1[:, 2]])
        d2_a1u = np.column_stack([-up[:, 0], -up[:, 1], up[:, 2]])
        f_a1u = proj_val(d1_a1u, d2_a1u)
        # A2u (Fu-Berg Delta_3): d(k) = (-ky, kx, 0)/k
        d1_a2u = np.column_stack([-u1[:, 1], u1[:, 0], np.zeros(n_s)])
        d2_a2u = np.column_stack([-up[:, 1], up[:, 0], np.zeros(n_s)])
        f_a2u = proj_val(d1_a2u, d2_a2u)
        # Eu (Fu-Berg Delta_4x): d(k) = (kz, 0, kx)/k
        d1_eu = np.column_stack([u1[:, 2], np.zeros(n_s), u1[:, 0]])
        d2_eu = np.column_stack([up[:, 2], np.zeros(n_s), up[:, 0]])
        f_eu = proj_val(d1_eu, d2_eu)

        sol = el.DiracEliashbergSolver(1.4e20, M=M, vp=1.0, vz=1.0, n_k_pol=16, n_x_pol=16)
        an_a1g = float(sol._channel_form_factor(p, pp, np.array([x]), "A1g")[0])
        an_a1u = float(sol._channel_form_factor(p, pp, np.array([x]), "A1u")[0])
        an_a2u = float(sol._channel_form_factor(p, pp, np.array([x]), "A2u")[0])
        an_eu  = float(sol._channel_form_factor(p, pp, np.array([x]), "Eu")[0])
        print(f"  x={x:+.1f} | A1g: {f_a1g:.5f} vs {an_a1g:.5f} | A1u: {f_a1u:.5f} vs {an_a1u:.5f} | A2u: {f_a2u:.5f} vs {an_a2u:.5f} | Eu4: {f_eu:.5f} vs {an_eu:.5f}")


def run_diag():
    T38 = 3.8 * dr.KB_EV
    print("\n=== Bi2Se3 at n=1.4e20 cm^-3, T=3.8 K (WBF2015, M=0.15, vp=3.33, vz=2.26) ===")
    for cut in [1.0, 15.0]:
        print(f"\n--- Cutoff E_cut = w_cut = {cut:.1f} * E_F ---")
        print(f"{'mode':13s} {'ch':5s} {'lam':>9s} {'lam_min':>9s} {'Z(kF,0)':>8s} {'W0':>7s} {'Winf':>7s}")
        for mode in ["full", "plasmon_only", "phonon_only", "static_inf", "static_0", "no_interband"]:
            sol = el.DiracEliashbergSolver(1.4e20, M=0.15, vp=3.33, vz=2.26, dset=dr.DIELEC_WBF2015, mode=mode)
            chs = ["A1g", "A1u", "A2u", "Eu"] if mode in ("full", "plasmon_only", "phonon_only") else ["A1g", "A1u"]
            for ch in chs:
                lam, info = sol.solve(T38, channel=ch, E_cut_EF=cut, w_cut_EF=cut,
                                      M_disc=16, n_log=32, n_xi=14, n_ang=24,
                                      include_Z=True, include_chi=False, return_details=True)
                print(f"{mode:13s} {ch:5s} {lam:+9.5f} {info['lam_min']:+9.5f} {info['Z_kF0']:8.4f} {info['W_kF_0']:7.4f} {info['W_kF_inf']:7.4f}")

    # Test include_chi=True and hubbard_G=True at cut=15 and cut=1
    print("\n--- Sensitivity: chi (Hartree-Fock/self-energy) and Hubbard G(q) at n=1.4e20, T=3.8K ---")
    for label, mode, inc_chi, hub in [
        ("plasmon_chi", "plasmon_only", True, False),
        ("full_chi", "full", True, False),
        ("plasmon_hubG", "plasmon_only", False, True),
        ("full_hubG", "full", False, True),
    ]:
        sol = el.DiracEliashbergSolver(1.4e20, M=0.15, vp=3.33, vz=2.26, dset=dr.DIELEC_WBF2015, mode=mode, hubbard_G=hub)
        for cut in [1.0, 15.0]:
            lam, info = sol.solve(T38, channel="A1g", E_cut_EF=cut, w_cut_EF=cut,
                                  M_disc=16, n_log=32, n_xi=14, n_ang=24,
                                  include_Z=True, include_chi=inc_chi, return_details=True)
            print(f"  {label:14s} cut={cut:4.1f}: lam={lam:+9.5f}, Z={info['Z_kF0']:.4f}, m*/m={info['m_renorm']:.4f}")


if __name__ == "__main__":
    verify_form_factors()
    run_diag()
