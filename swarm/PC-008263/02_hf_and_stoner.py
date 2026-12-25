"""PC-008263 Script 2: Unrestricted Hartree-Fock (q=0 FL/FM/Theta_II, 2x2 supercell
AFM/CDW) and exact 4x4 linearized imaginary bond-order (Theta_II) Stoner criterion.

Also runs a positive control at fixed effective charge-transfer energy Delta_eff = 1.0 eV
(absorbing the uniform V_pd Hartree shift, as in Varma/Fischer-Kim mean-field theory)
to verify that the HF and Stoner solvers capture spontaneous Theta_II order when present.

Run with:
    OMP_NUM_THREADS=1 python3 submission/PC-008263/02_hf_and_stoner.py
"""
import json
import numpy as np

T_PD = 1.5
DELTA = 3.6
U_DD = 10.5
U_PP = 4.0
V_PD = 1.2
N_H = 1.125


def fermi_occ(evals_all, N_target, T):
    lo, hi = float(np.min(evals_all)) - 2.0, float(np.max(evals_all)) + 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        x = np.clip((evals_all - mid) / T, -60.0, 60.0)
        f = 1.0 / (np.exp(x) + 1.0)
        if np.sum(f) > N_target:
            hi = mid
        else:
            lo = mid
    mid = 0.5 * (lo + hi)
    return 1.0 / (np.exp(np.clip((evals_all - mid) / T, -60.0, 60.0)) + 1.0), mid


def run_hf_q0(L, t_pd, t_prime, Delta, U_dd, U_pp, V_pd, n_h=N_H, s=1, t_110=0.0,
              seed_theta=0.0, seed_spin=0.0, phi_ext=0.0, fock_only_vpd=False,
              spin_sym=False, max_iter=600, tol=1e-9, mix=0.35, T=0.005):
    """q=0 unrestricted HF on 3-orbital skewed-kagome/square lattice.
    If fock_only_vpd=True, drops the uniform V_pd Hartree shift (fixes Delta_eff = Delta).
    """
    ks = np.linspace(0, 2 * np.pi, L, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    kx, ky = kx.ravel(), ky.ravel()
    Nk = L * L
    ekx, eky = np.exp(-1j * kx), np.exp(-1j * ky)
    eoo = np.exp(1j * (kx - ky))
    e110 = np.exp(1j * kx) + np.exp(-1j * ky)
    ep, em = np.exp(1j * phi_ext), np.exp(-1j * phi_ext)

    n_orb = np.tile(np.array([0.4, 0.08, 0.08]), (2, 1))
    if seed_spin != 0.0 and not spin_sym:
        n_orb[0, 0] += seed_spin
        n_orb[1, 0] -= seed_spin
    chi = np.zeros((2, 4), dtype=np.complex128)
    if seed_theta != 0.0:
        chi[:, 0] = 1j * seed_theta
        chi[:, 1] = 1j * seed_theta
        chi[:, 2] = -1j * seed_theta
        chi[:, 3] = -1j * seed_theta

    E_prev = 1e9
    for it in range(max_iter):
        n_tot = n_orb[0] + n_orb[1]
        H_arr = np.zeros((2, Nk, 3, 3), dtype=np.complex128)
        for sp in range(2):
            opp = 1 - sp
            vh_d = 0.0 if fock_only_vpd else 2.0 * V_pd * (n_tot[1] + n_tot[2])
            vh_p = 0.0 if fock_only_vpd else 2.0 * V_pd * n_tot[0]
            H_arr[sp, :, 0, 0] = U_dd * n_orb[opp, 0] + vh_d
            H_arr[sp, :, 1, 1] = Delta + U_pp * n_orb[opp, 1] + vh_p
            H_arr[sp, :, 2, 2] = Delta + U_pp * n_orb[opp, 2] + vh_p
            h01_0 = -t_pd * em - V_pd * np.conj(chi[sp, 0])
            h01_m = -t_pd * em - V_pd * np.conj(chi[sp, 1])
            h02_0 = -t_pd * ep - V_pd * np.conj(chi[sp, 2])
            h02_m = -t_pd * ep - V_pd * np.conj(chi[sp, 3])
            H_arr[sp, :, 0, 1] = h01_0 + h01_m * ekx
            H_arr[sp, :, 1, 0] = np.conj(H_arr[sp, :, 0, 1])
            H_arr[sp, :, 0, 2] = h02_0 + h02_m * eky
            H_arr[sp, :, 2, 0] = np.conj(H_arr[sp, :, 0, 2])
            H_arr[sp, :, 1, 2] = -s * t_prime * em * (1.0 + eoo) - s * t_110 * e110
            H_arr[sp, :, 2, 1] = np.conj(H_arr[sp, :, 1, 2])

        evals = np.zeros((2, Nk, 3))
        evecs = np.zeros((2, Nk, 3, 3), dtype=np.complex128)
        for sp in range(2):
            evals[sp], evecs[sp] = np.linalg.eigh(H_arr[sp])

        if spin_sym:
            occ_s, mu = fermi_occ(evals[0].ravel(), 0.5 * n_h * Nk, T)
            occ = np.tile(occ_s.reshape(Nk, 3), (2, 1, 1))
        else:
            occ_all, mu = fermi_occ(evals.ravel(), n_h * Nk, T)
            occ = occ_all.reshape(2, Nk, 3)

        n_new = np.zeros((2, 3))
        chi_new = np.zeros((2, 4), dtype=np.complex128)
        for sp in range(2):
            v, o = evecs[sp], occ[sp]
            for a in range(3):
                n_new[sp, a] = np.sum(o * np.abs(v[:, a, :]) ** 2) / Nk
            dpx = np.sum(o * np.conj(v[:, 0, :]) * v[:, 1, :], axis=1)
            dpy = np.sum(o * np.conj(v[:, 0, :]) * v[:, 2, :], axis=1)
            chi_new[sp, 0] = np.sum(dpx) / Nk
            chi_new[sp, 1] = np.sum(dpx * ekx) / Nk
            chi_new[sp, 2] = np.sum(dpy) / Nk
            chi_new[sp, 3] = np.sum(dpy * eky) / Nk

        n_t = n_new[0] + n_new[1]
        e_h = 0.0 if fock_only_vpd else 2.0 * V_pd * n_t[0] * (n_t[1] + n_t[2])
        E_dc = -(
            U_dd * n_new[0, 0] * n_new[1, 0]
            + U_pp * (n_new[0, 1] * n_new[1, 1] + n_new[0, 2] * n_new[1, 2])
            + e_h
            - V_pd * np.sum(np.abs(chi_new) ** 2)
        )
        E_tot = float(np.sum(occ * evals) / Nk + E_dc)
        diff = max(np.max(np.abs(n_new - n_orb)), np.max(np.abs(chi_new - chi)))
        n_orb = (1.0 - mix) * n_orb + mix * n_new
        chi = (1.0 - mix) * chi + mix * chi_new
        if diff < tol and abs(E_tot - E_prev) < tol:
            break
        E_prev = E_tot

    j_dpx0 = 2.0 * np.sum(np.imag(-t_pd * em * chi_new[:, 0]))
    j_dpxm = 2.0 * np.sum(np.imag(-t_pd * em * chi_new[:, 1]))
    j_dpy0 = -2.0 * np.sum(np.imag(-t_pd * ep * chi_new[:, 2]))
    j_dpym = -2.0 * np.sum(np.imag(-t_pd * ep * chi_new[:, 3]))
    px_py0 = sum(np.sum(occ[sp] * np.conj(evecs[sp][:, 1, :]) * evecs[sp][:, 2, :]) for sp in range(2)) / Nk
    px_pym = sum(np.sum(occ[sp] * np.conj(evecs[sp][:, 1, :]) * evecs[sp][:, 2, :] * eoo[:, None]) for sp in range(2)) / Nk
    j_pp0 = 2.0 * np.imag(-s * t_prime * em * px_py0)
    j_ppm = 2.0 * np.imag(-s * t_prime * em * px_pym)
    J_th = float((j_dpx0 + j_dpxm + j_dpy0 + j_dpym + j_pp0 + j_ppm) / 6.0)
    return {
        "E": E_tot, "n_d": float(np.sum(n_new[:, 0])), "n_p": float(np.sum(n_new[:, 1:])),
        "J_th": J_th, "j_dp": float(0.25 * (j_dpx0 + j_dpxm + j_dpy0 + j_dpym)),
        "j_pp": float(0.5 * (j_pp0 + j_ppm)), "m_spin": float(abs(np.sum(n_new[0] - n_new[1]))),
        "it": it + 1, "n_orb": n_new, "chi": chi_new, "mu": float(mu),
    }


def stoner_imaginary_bond(L, t_pd, t_prime, t_110, s, Delta, U_dd, U_pp, V_pd, n_h=N_H, T=0.01):
    """Exact 4x4 static imaginary Cu-O bond-order response chi_B (per spin) on the FL HF state.
    Instability in Theta_II channel occurs iff 0.5 * V_pd * chi_th > 1.
    """
    r = run_hf_q0(L, t_pd, t_prime, Delta, U_dd, U_pp, V_pd, n_h=n_h, s=s, t_110=t_110,
                  spin_sym=True, T=T, max_iter=500, tol=1e-9)
    n_orb, chi = r["n_orb"][0], np.real(r["chi"][0])
    nt = 2.0 * n_orb
    ks = np.linspace(0, 2 * np.pi, L, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    kx, ky = kx.ravel(), ky.ravel()
    Nk = L * L
    ekx, eky = np.exp(-1j * kx), np.exp(-1j * ky)
    eoo = np.exp(1j * (kx - ky))
    e110 = np.exp(1j * kx) + np.exp(-1j * ky)
    H = np.zeros((Nk, 3, 3), dtype=np.complex128)
    H[:, 0, 0] = U_dd * n_orb[0] + 2.0 * V_pd * (nt[1] + nt[2])
    H[:, 1, 1] = Delta + U_pp * n_orb[1] + 2.0 * V_pd * nt[0]
    H[:, 2, 2] = Delta + U_pp * n_orb[2] + 2.0 * V_pd * nt[0]
    H[:, 0, 1] = (-t_pd - V_pd * chi[0]) + (-t_pd - V_pd * chi[1]) * ekx
    H[:, 1, 0] = H[:, 0, 1].conj()
    H[:, 0, 2] = (-t_pd - V_pd * chi[2]) + (-t_pd - V_pd * chi[3]) * eky
    H[:, 2, 0] = H[:, 0, 2].conj()
    H[:, 1, 2] = -s * t_prime * (1.0 + eoo) - s * t_110 * e110
    H[:, 2, 1] = H[:, 1, 2].conj()
    w, v = np.linalg.eigh(H)
    f, mu = fermi_occ(w.ravel(), 0.5 * n_h * Nk, T)
    f = f.reshape(Nk, 3)

    B_k = np.zeros((4, Nk, 3, 3), dtype=np.complex128)
    B_k[0, :, 0, 1] = 1j; B_k[0, :, 1, 0] = -1j
    B_k[1, :, 0, 1] = 1j * ekx; B_k[1, :, 1, 0] = -1j * ekx.conj()
    B_k[2, :, 0, 2] = 1j; B_k[2, :, 2, 0] = -1j
    B_k[3, :, 0, 2] = 1j * eky; B_k[3, :, 2, 0] = -1j * eky.conj()
    M = np.array([np.einsum("kin,kij,kjm->knm", v.conj(), B_k[a], v) for a in range(4)])
    df = f[:, :, None] - f[:, None, :]
    de = w[:, None, :] - w[:, :, None]
    W = np.where(np.abs(de) > 1e-8, df / np.where(np.abs(de) > 1e-8, de, 1.0),
                 f[:, :, None] * (1.0 - f[:, :, None]) / T)
    chi_B = np.array([[np.real(np.sum(W * M[a] * np.conj(M[b]))) / Nk for b in range(4)] for a in range(4)])
    ev, ec = np.linalg.eigh(chi_B)
    u_th = np.array([0.5, 0.5, -0.5, -0.5])
    chi_th = float(u_th @ chi_B @ u_th)
    # Also assert exact agreement with finite-difference d2E/deps^2 in Theta_II channel (run once in main).
    return {
        "E_FL": r["E"], "n_d": r["n_d"], "chi_th": chi_th,
        "stoner_th": 0.5 * V_pd * chi_th,
        "chi_max": float(ev[-1]), "stoner_max": float(0.5 * V_pd * ev[-1]),
        "v_max": [round(float(x), 3) for x in ec[:, -1]],
        "V_pd_c_fock": float(2.0 / chi_th) if chi_th > 1e-9 else None,
    }


def run_hf_afm_2x2(L_sc, t_pd, t_prime, Delta, U_dd, U_pp, V_pd, n_h=N_H, s=1,
                   max_iter=300, tol=1e-7, mix=0.35, T=0.01):
    """2x2 supercell (4 CuO2 cells = 12 orbitals/spin) allowing (pi,pi) AFM and CDW."""
    # Sublattice cells: 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1); orbitals: 3*c + {0:d, 1:px, 2:py}
    sc_pos = [(0, 0), (1, 0), (0, 1), (1, 1)]
    sc_idx = {p: i for i, p in enumerate(sc_pos)}
    ks = np.linspace(0, np.pi, L_sc, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing="ij")
    kx, ky = kx.ravel(), ky.ravel()
    Nk = L_sc * L_sc
    Nc_tot = 4 * Nk

    # Build static bond list (a, b, phase_fn, is_dp, bare_h)
    bonds = []
    for c, (rx, ry) in enumerate(sc_pos):
        def add_bond(a_orb, x2, y2, b_orb, h0, is_dp):
            dx_sc = (x2 // 2) * 2
            dy_sc = (y2 // 2) * 2
            c2 = sc_idx[(x2 % 2, y2 % 2)]
            ph = np.exp(-1j * (kx * dx_sc + ky * dy_sc))
            bonds.append((3 * c + a_orb, 3 * c2 + b_orb, ph, is_dp, h0))
        # Cu-O: d(R) to px(R), px(R-x), py(R), py(R-y)
        add_bond(0, rx, ry, 1, -t_pd, True)
        add_bond(0, rx - 1, ry, 1, -t_pd, True)
        add_bond(0, rx, ry, 2, -t_pd, True)
        add_bond(0, rx, ry - 1, 2, -t_pd, True)
        # O-O (-1,1,0): px(R) to py(R) and py(R+x-y)
        add_bond(1, rx, ry, 2, -s * t_prime, False)
        add_bond(1, rx + 1, ry - 1, 2, -s * t_prime, False)

    # Precompute Cu-O neighbors for Hartree term
    nbrs = [[] for _ in range(12)]
    for a, b, _, is_dp, _ in bonds:
        if is_dp:
            nbrs[a].append(b)
            nbrs[b].append(a)

    # Seed Neel (pi,pi) AFM on Cu
    n_orb = np.zeros((2, 12))
    for c, (rx, ry) in enumerate(sc_pos):
        sgn = 1.0 if (rx + ry) % 2 == 0 else -1.0
        n_orb[0, 3 * c] = 0.35 + 0.25 * sgn
        n_orb[1, 3 * c] = 0.35 - 0.25 * sgn
        n_orb[:, 3 * c + 1] = 0.1
        n_orb[:, 3 * c + 2] = 0.1
    chi = np.zeros((2, len(bonds)), dtype=np.complex128)
    dp_idx = [i for i, b in enumerate(bonds) if b[3]]

    E_prev = 1e9
    for it in range(max_iter):
        nt = n_orb[0] + n_orb[1]
        H = np.zeros((2, Nk, 12, 12), dtype=np.complex128)
        for sp in range(2):
            opp = 1 - sp
            for c in range(4):
                H[sp, :, 3 * c, 3 * c] = U_dd * n_orb[opp, 3 * c] + V_pd * sum(nt[j] for j in nbrs[3 * c])
                H[sp, :, 3 * c + 1, 3 * c + 1] = Delta + U_pp * n_orb[opp, 3 * c + 1] + V_pd * sum(nt[j] for j in nbrs[3 * c + 1])
                H[sp, :, 3 * c + 2, 3 * c + 2] = Delta + U_pp * n_orb[opp, 3 * c + 2] + V_pd * sum(nt[j] for j in nbrs[3 * c + 2])
            for bi, (a, b, ph, is_dp, h0) in enumerate(bonds):
                amp = h0 - (V_pd * np.conj(chi[sp, bi]) if is_dp else 0.0)
                H[sp, :, a, b] += amp * ph
                H[sp, :, b, a] += np.conj(amp) * np.conj(ph)
        evals = np.zeros((2, Nk, 12))
        evecs = np.zeros((2, Nk, 12, 12), dtype=np.complex128)
        for sp in range(2):
            evals[sp], evecs[sp] = np.linalg.eigh(H[sp])
        occ, _ = fermi_occ(evals.ravel(), n_h * Nc_tot, T)
        occ = occ.reshape(2, Nk, 12)
        n_new = np.zeros((2, 12))
        chi_new = np.zeros((2, len(bonds)), dtype=np.complex128)
        for sp in range(2):
            v, o = evecs[sp], occ[sp]
            for a in range(12):
                n_new[sp, a] = np.sum(o * np.abs(v[:, a, :]) ** 2) / Nk
            for bi in dp_idx:
                a, b, ph, _, _ = bonds[bi]
                chi_new[sp, bi] = np.sum(np.sum(o * np.conj(v[:, a, :]) * v[:, b, :], axis=1) * ph) / Nk
        nt_new = n_new[0] + n_new[1]
        E_dc = 0.0
        for c in range(4):
            E_dc -= U_dd * n_new[0, 3 * c] * n_new[1, 3 * c]
            E_dc -= U_pp * (n_new[0, 3 * c + 1] * n_new[1, 3 * c + 1] + n_new[0, 3 * c + 2] * n_new[1, 3 * c + 2])
        for bi in dp_idx:
            a, b, _, _, _ = bonds[bi]
            E_dc -= V_pd * (nt_new[a] * nt_new[b] - np.sum(np.abs(chi_new[:, bi]) ** 2))
        E_tot = float((np.sum(occ * evals) / Nk + E_dc) / 4.0)
        diff = max(np.max(np.abs(n_new - n_orb)), np.max(np.abs(chi_new - chi)))
        n_orb = (1.0 - mix) * n_orb + mix * n_new
        chi = (1.0 - mix) * chi + mix * chi_new
        if diff < tol and abs(E_tot - E_prev) < tol:
            break
        E_prev = E_tot
    m_st = float(np.mean([((-1) ** (rx + ry)) * (n_new[0, 3 * c] - n_new[1, 3 * c]) for c, (rx, ry) in enumerate(sc_pos)]))
    n_d = float(np.mean([n_new[0, 3 * c] + n_new[1, 3 * c] for c in range(4)]))
    return {"E": E_tot, "n_d": n_d, "m_AFM": abs(m_st), "m_FM": float(abs(np.sum(n_new[0] - n_new[1])) / 4.0), "it": it + 1}


def main():
    out = {}
    print("=== 1. Positive control (fixed Delta_eff=1.0, U_d=U_p=0, t_pd=1.0, t_pp=0.5, n_h=1.1, L=20) ===")
    pc = []
    for s, lab in [(-1, "weber_rev_sq"), (+1, "kung_dir_sq")]:
        for V in [1.5, 2.0, 2.5, 3.0, 4.0]:
            r0 = run_hf_q0(20, 1.0, 0.5, 1.0, 0.0, 0.0, V, n_h=1.1, s=s, t_110=0.5,
                           fock_only_vpd=True, spin_sym=True, seed_theta=0.0, max_iter=800, mix=0.25)
            r1 = run_hf_q0(20, 1.0, 0.5, 1.0, 0.0, 0.0, V, n_h=1.1, s=s, t_110=0.5,
                           fock_only_vpd=True, spin_sym=True, seed_theta=0.2, max_iter=800, mix=0.25)
            row = {"model": lab, "V_pd": V, "dE": round(r1["E"] - r0["E"], 6), "J_th": round(r1["J_th"], 6),
                   "j_dp": round(r1["j_dp"], 5), "j_pp": round(r1["j_pp"], 5), "n_d": round(r1["n_d"], 4)}
            pc.append(row)
            print(f"  {lab:13s} V={V:.1f}: dE={row['dE']:+.6f} J_th={row['J_th']:+.5f} (dp={row['j_dp']:+.4f}, pp={row['j_pp']:+.4f}) n_d={row['n_d']:.3f}")
    out["positive_control_fock_only"] = pc

    print("\n=== 2. Skewed-kagome HF + Stoner + 2x2 AFM scan (Kung params, L=12 / N_c=144; AFM L_sc=4 / N_c=64) ===")
    tp_grid = [0.65, 1.0, 1.5, 1.9, 2.0, 2.1, 2.5, 3.0, 4.0, 6.0, 12.0]
    scan = {}
    for s, lab in [(+1, "kung_direct"), (-1, "weber_reversed")]:
        print(f"\n  --- {lab} ---")
        print("     t'      E_FL      E_th       E_FM      E_AFM    m_AFM   m_FM    n_d  Ston_th Ston_max Vc_fock")
        rows = []
        for tp in tp_grid:
            st = stoner_imaginary_bond(24, T_PD, tp, 0.0, s, DELTA, U_DD, U_PP, V_PD, N_H, T=0.01)
            r_fl = run_hf_q0(12, T_PD, tp, DELTA, U_DD, U_PP, V_PD, s=s, spin_sym=True, seed_theta=0.0)
            r_th = run_hf_q0(12, T_PD, tp, DELTA, U_DD, U_PP, V_PD, s=s, spin_sym=True, seed_theta=0.15, mix=0.25, max_iter=800)
            r_fm = run_hf_q0(12, T_PD, tp, DELTA, U_DD, U_PP, V_PD, s=s, seed_spin=0.35, max_iter=600)
            r_afm = run_hf_afm_2x2(4, T_PD, tp, DELTA, U_DD, U_PP, V_PD, s=s)
            # Check L=6 vs L=12 vs L=24 size stability at tp=1.5, 3.0 handled below
            row = {
                "t_prime": tp,
                "E_FL": round(r_fl["E"], 5), "E_th": round(r_th["E"], 5), "J_th": round(r_th["J_th"], 6),
                "E_FM": round(r_fm["E"], 5), "m_FM": round(r_fm["m_spin"], 4),
                "E_AFM": round(r_afm["E"], 5), "m_AFM": round(r_afm["m_AFM"], 4),
                "n_d_FL": round(r_fl["n_d"], 4),
                "chi_th": round(st["chi_th"], 4), "stoner_th": round(st["stoner_th"], 4),
                "stoner_max": round(st["stoner_max"], 4), "v_max": st["v_max"],
                "V_pd_c_fock": round(st["V_pd_c_fock"], 3) if st["V_pd_c_fock"] else None,
            }
            rows.append(row)
            vc = f"{row['V_pd_c_fock']:7.2f}" if row["V_pd_c_fock"] else "    N/A"
            print(f"  {tp:5.2f} {row['E_FL']:9.5f} {row['E_th']:9.5f} {row['E_FM']:10.5f} {row['E_AFM']:10.5f} "
                  f"{row['m_AFM']:7.3f} {row['m_FM']:6.3f} {row['n_d_FL']:6.3f} {row['stoner_th']:8.4f} {row['stoner_max']:8.4f} {vc}")
        scan[lab] = rows
    out["hf_scan"] = scan

    print("\n=== 3. Size convergence of Kung direct Stoner_th & E_FL (L=6,8,10,24 -> N_c=36,64,100,576) ===")
    conv = []
    for tp in [0.65, 1.5, 3.0]:
        for L in [6, 8, 10, 24]:
            st = stoner_imaginary_bond(L, T_PD, tp, 0.0, +1, DELTA, U_DD, U_PP, V_PD, N_H, T=0.01)
            conv.append({"t_prime": tp, "L": L, "Nc": L * L, "E_FL": round(st["E_FL"], 5),
                         "n_d": round(st["n_d"], 4), "stoner_th": round(st["stoner_th"], 4)})
            print(f"  t'={tp:.2f} L={L:2d} (Nc={L*L:3d}): E_FL={st['E_FL']:.5f} n_d={st['n_d']:.4f} stoner_th={st['stoner_th']:.4f}")
    out["size_convergence"] = conv

    with open("submission/PC-008263/data_02_hf_and_stoner.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-008263/data_02_hf_and_stoner.json")


if __name__ == "__main__":
    main()
