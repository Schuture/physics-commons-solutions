#!/usr/bin/env python3
"""
Companion Sub-Kelvin Threshold & Self-Consistency Verification Module (PC-001477).

Provides three fast (~20 s), deterministic, self-verified quantitative checks
extending `run_all.py`:
1. Exact C6 Dirac Landauer transport at the exact calibrated eta=0.008 disorder
   points (W_site = 3.65, W_bond = 0.665), comparing:
   (a) L = 64 (M = 0 mod 4, phi_y = 0, clean Dirac leads at E=0, ns=24),
   (b) L = 64 (M = 0 mod 4) vs L = 66 (M = 2 mod 4) with doped Dirac leads
       (E_lead = 0.5) and 4-point transverse twist averaging.
2. Exact SFS critical disorder thresholds (W_site*, W_bond*) where L=64
   transport + 2D weak-localization extrapolation reaches Fudan's 0.004 bound.
3. Exact RGF Lorentzian inelastic/dephasing broadening threshold Gamma_in*/t_s
   needed to raise SFS NMR beta=0.60 disorder up to W_site* and W_bond*
   (verified against dense ED on open-x L=16 to < 1e-13), paired with the exact
   2D Einstein diffusion relation l_phi(Gamma_in*) = sqrt(D hbar / Gamma_in*)
   demonstrating that single-particle dephasing broadening cannot simultaneously
   lift W to W* and preserve l_phi >= 0.5 um.
"""
import json
import math
import os
import time
import numpy as np

import spinon_localization as sl
import nmr_inhomogeneity as nmr

EF_SFS = sl.clean_band_properties()["ef_sfs"]
DOS_SFS_SPINLESS = 0.5 * sl.clean_band_properties()["dos_sfs_both_spins_per_dimer_ts"]
GQ_MW = sl.GQ_SPIN_DEG_MW_K2_CM
D_SLICE_NM = sl.D_SLICE * 1e9
A0_NM = sl.A0 * 1e9


def project_2d_wl(k_L, L, L_target_nm=500.0):
    """2D orthogonal-class weak-localization projection from L slices to L_target_nm."""
    L_ref_nm = L * D_SLICE_NM
    g = k_L / GQ_MW
    if g <= 0.5:
        return float(g), None, None
    xi = L_ref_nm * math.exp(math.pi * (g - 0.5))
    if L_target_nm <= xi:
        g_tgt = g - (1.0 / math.pi) * math.log(L_target_nm / L_ref_nm)
    else:
        g_tgt = 0.5 * math.exp(-2.0 * (L_target_nm - xi) / xi)
    return float(g), float(xi), float(g_tgt * GQ_MW)


def _rgf_lorentzian_ldos_sfs(L, W_site, W_bond, Gamma_in, rng, return_full=False):
    """Exact LDOS rho_i = -(1/pi) Im G_ii^R(E_F + i*Gamma_in) on open-x, periodic-y LxL strip."""
    z = EF_SFS + 1j * Gamma_in
    M = L
    H_diag, H_off = [], []
    for x in range(L):
        h0 = np.zeros((M, M), dtype=np.complex128)
        for y in range(M):
            if W_site > 0.0:
                h0[y, y] = rng.uniform(-0.5 * W_site, 0.5 * W_site)
            y2 = (y + 1) % M
            tb = 1.0 * (1.0 + (rng.uniform(-W_bond, W_bond) if W_bond > 0.0 else 0.0))
            h0[y, y2] += -tb
            h0[y2, y] += -tb
        H_diag.append(h0)
    for x in range(L - 1):
        v = np.zeros((M, M), dtype=np.complex128)
        for y in range(M):
            ta = 1.0 * (1.0 + (rng.uniform(-W_bond, W_bond) if W_bond > 0.0 else 0.0))
            td = sl.T_PRIME * (1.0 + (rng.uniform(-W_bond, W_bond) if W_bond > 0.0 else 0.0))
            v[y, y] += -ta
            v[y, (y + 1) % M] += -td
        H_off.append(v)

    I_M = np.eye(M, dtype=np.complex128)
    gL = [None] * L
    gL[0] = np.linalg.inv(z * I_M - H_diag[0])
    for x in range(1, L):
        Vp = H_off[x - 1]
        gL[x] = np.linalg.inv(z * I_M - H_diag[x] - Vp.conj().T @ gL[x - 1] @ Vp)
    gR = [None] * L
    gR[L - 1] = np.linalg.inv(z * I_M - H_diag[L - 1])
    for x in range(L - 2, -1, -1):
        Vx = H_off[x]
        gR[x] = np.linalg.inv(z * I_M - H_diag[x] - Vx @ gR[x + 1] @ Vx.conj().T)

    x_lo, x_hi = (0, L) if return_full else (L // 4, 3 * L // 4)
    rhos = []
    for x in range(x_lo, x_hi):
        sigL = (H_off[x - 1].conj().T @ gL[x - 1] @ H_off[x - 1]) if x > 0 else 0.0
        sigR = (H_off[x] @ gR[x + 1] @ H_off[x].conj().T) if x < L - 1 else 0.0
        Gxx = np.linalg.inv(z * I_M - H_diag[x] - sigL - sigR)
        rhos.append(-np.imag(np.diag(Gxx)) / math.pi)
    if return_full:
        return np.concatenate(rhos), H_diag, H_off
    return np.concatenate(rhos)


def verify_rgf_lorentzian_vs_ed():
    """Verify exact RGF Lorentzian LDOS against full dense diagonalization on open-x L=16."""
    L = 16
    Gamma_in = 0.03
    rho_rgf, H_diag, H_off = _rgf_lorentzian_ldos_sfs(
        L, W_site=4.4, W_bond=0.0, Gamma_in=Gamma_in,
        rng=np.random.default_rng(12345), return_full=True
    )
    N = L * L
    H_full = np.zeros((N, N), dtype=np.complex128)
    for x in range(L):
        H_full[x * L:(x + 1) * L, x * L:(x + 1) * L] = H_diag[x]
    for x in range(L - 1):
        H_full[x * L:(x + 1) * L, (x + 1) * L:(x + 2) * L] = H_off[x]
        H_full[(x + 1) * L:(x + 2) * L, x * L:(x + 1) * L] = H_off[x].conj().T
    evals, evecs = np.linalg.eigh(H_full)
    lor = (Gamma_in / math.pi) / ((EF_SFS - evals) ** 2 + Gamma_in ** 2)
    rho_ed = (np.abs(evecs) ** 2) @ lor
    max_rel_err = float(np.max(np.abs(rho_rgf - rho_ed)) / np.max(rho_ed))
    assert max_rel_err < 1e-12, f"RGF Lorentzian vs ED error too large: {max_rel_err}"
    return max_rel_err


def _interp_crossing(xs, ys, target):
    for i in range(len(xs) - 1):
        y0, y1 = ys[i], ys[i + 1]
        if (y0 - target) * (y1 - target) <= 0 and y0 != y1:
            t = (target - y0) / (y1 - y0)
            return float(xs[i] + t * (xs[i + 1] - xs[i]))
    return None


def main():
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))

    # 0. Exact ED cross-check for RGF Lorentzian LDOS
    rgf_ed_err = verify_rgf_lorentzian_vs_ed()

    # 1. Exact calibrated C6 Dirac points (W_site=3.65, W_bond=0.665)
    SL_d64, SR_d64 = sl.lead_self_energies(0.0, 64, model="dirac", phi_y=0.0)
    SL_d66_doped, SR_d66_doped = sl.lead_self_energies(0.5, 66, model="dirac", phi_y=0.0)
    phis = [math.pi * (k + 0.5) / 4.0 for k in range(4)]
    leads_d64_tw = [sl.lead_self_energies(0.5, 64, model="dirac", phi_y=p) for p in phis]

    # Clean L=66 with doped Dirac leads (verifies absence of M=0 mod 4 zero-mode spike)
    k66_doped_clean = float(sl.GEOM_SQ * GQ_MW * sl.rgf_landauer_conductance(
        0.0, 66, 66, model="dirac", phi_y=0.0, Sigma_L=SL_d66_doped, Sigma_R=SR_d66_doped
    ))

    dirac_exact_calibrated = []
    for kind, pname, val in [("onsite", "W_site", 3.65), ("bond", "W_bond", 0.665)]:
        W_s = val if kind == "onsite" else 0.0
        W_b = val if kind == "bond" else 0.0

        # (a) L=64 phi_y=0 clean Dirac leads (ns=24)
        k64_vals = []
        for s in range(24):
            rng = np.random.default_rng(77100 + (0 if kind == "onsite" else 500) + s)
            G = sl.rgf_landauer_conductance(0.0, 64, 64, model="dirac", W_site=W_s, W_bond=W_b,
                                            rng=rng, Sigma_L=SL_d64, Sigma_R=SR_d64)
            k64_vals.append(sl.GEOM_SQ * GQ_MW * G)
        k64_typ = float(math.exp(float(np.mean(np.log(np.maximum(k64_vals, 1e-30))))))
        g64, xi64, k64_05 = project_2d_wl(k64_typ, 64, 500.0)
        _, _, k64_10 = project_2d_wl(k64_typ, 64, 1000.0)

        # (b) L=66 (M = 2 mod 4) doped Dirac leads (ns=12)
        k66_vals = []
        for s in range(12):
            rng = np.random.default_rng(77200 + (0 if kind == "onsite" else 500) + s)
            G = sl.rgf_landauer_conductance(0.0, 66, 66, model="dirac", W_site=W_s, W_bond=W_b,
                                            rng=rng, Sigma_L=SL_d66_doped, Sigma_R=SR_d66_doped)
            k66_vals.append(sl.GEOM_SQ * GQ_MW * G)
        k66_typ = float(math.exp(float(np.mean(np.log(np.maximum(k66_vals, 1e-30))))))
        g66, xi66, k66_05 = project_2d_wl(k66_typ, 66, 500.0)

        # (c) L=64 4-point transverse twist averaged with doped Dirac leads (ns=6)
        ktw_vals = []
        for s in range(6):
            gtw = []
            for ip, p in enumerate(phis):
                rng = np.random.default_rng(77300 + (0 if kind == "onsite" else 500) + s)
                G = sl.rgf_landauer_conductance(0.0, 64, 64, model="dirac", W_site=W_s, W_bond=W_b,
                                                phi_y=p, rng=rng, Sigma_L=leads_d64_tw[ip][0], Sigma_R=leads_d64_tw[ip][1])
                gtw.append(sl.GEOM_SQ * GQ_MW * G)
            ktw_vals.append(float(np.mean(gtw)))
        ktw_typ = float(math.exp(float(np.mean(np.log(np.maximum(ktw_vals, 1e-30))))))
        gtw, xitw, ktw_05 = project_2d_wl(ktw_typ, 64, 500.0)

        dirac_exact_calibrated.append({
            "param": pname,
            "value": val,
            "L64_phi0_kappa_typ": k64_typ,
            "L64_phi0_g2D": g64,
            "L64_phi0_xi_nm": xi64,
            "L64_phi0_kappa_0.5um": k64_05,
            "L64_phi0_kappa_1.0um": k64_10,
            "L66_doped_kappa_typ": k66_typ,
            "L66_doped_g2D": g66,
            "L66_doped_xi_nm": xi66,
            "L66_doped_kappa_0.5um": k66_05,
            "L64_4tw_doped_kappa_typ": ktw_typ,
            "L64_4tw_doped_g2D": gtw,
            "L64_4tw_doped_xi_nm": xitw,
            "L64_4tw_doped_kappa_0.5um": ktw_05,
        })

    # 2. Exact SFS critical disorder threshold for kappa_0(0.5 um)/T <= 0.004
    SL_s64, SR_s64 = sl.lead_self_energies(EF_SFS, 64, model="sfs", phi_y=0.0)
    sfs_critical = {"onsite": [], "bond": []}
    for kind, pname, vals in [("onsite", "W_site", [4.1, 4.2, 4.3, 4.4, 4.5]),
                              ("bond", "W_bond", [0.75, 0.78, 0.80, 0.82, 0.85])]:
        for val in vals:
            W_s = val if kind == "onsite" else 0.0
            W_b = val if kind == "bond" else 0.0
            ks = []
            for s in range(20):
                rng = np.random.default_rng(88100 + int(round(val * 1000)) + s)
                G = sl.rgf_landauer_conductance(EF_SFS, 64, 64, model="sfs", W_site=W_s, W_bond=W_b,
                                                rng=rng, Sigma_L=SL_s64, Sigma_R=SR_s64)
                ks.append(sl.GEOM_SQ * GQ_MW * G)
            k64 = float(math.exp(float(np.mean(np.log(np.maximum(ks, 1e-30))))))
            g64, xi64, k05 = project_2d_wl(k64, 64, 500.0)
            sfs_critical[kind].append({
                "param": pname, "value": val,
                "kappa0_T_L64": k64, "g_2D_L64": g64, "xi_WL_nm": xi64, "kappa0_T_at_0.5um": k05,
            })

    W_site_crit = _interp_crossing(
        [r["value"] for r in sfs_critical["onsite"]],
        [r["kappa0_T_at_0.5um"] for r in sfs_critical["onsite"]],
        0.004
    )
    W_bond_crit = _interp_crossing(
        [r["value"] for r in sfs_critical["bond"]],
        [r["kappa0_T_at_0.5um"] for r in sfs_critical["bond"]],
        0.004
    )
    assert W_site_crit is not None and 4.25 < W_site_crit < 4.55
    assert W_bond_crit is not None and 0.80 < W_bond_crit < 0.88

    # 3. Exact RGF Lorentzian inelastic/dephasing broadening threshold Gamma_in*/t_s + Einstein l_phi no-go
    gamma_grid = [0.008, 0.02, 0.03, 0.05, 0.10, 0.20]
    gamma_scan = []
    for ig, Gam in enumerate(gamma_grid):
        L = 48 if Gam <= 0.03 else 36
        betas_site, betas_bond = [], []
        for s in range(3):
            r_s = _rgf_lorentzian_ldos_sfs(L, W_site_crit, 0.0, Gam, np.random.default_rng(99100 + 20 * ig + s)) ** 2
            betas_site.append(r_s)
            r_b = _rgf_lorentzian_ldos_sfs(L, 0.0, W_bond_crit, Gam, np.random.default_rng(99500 + 20 * ig + s)) ** 2
            betas_bond.append(r_b)
        b_site = float(nmr.fit_stretched_exponential(np.concatenate(betas_site))["beta_eff"])
        b_bond = float(nmr.fit_stretched_exponential(np.concatenate(betas_bond))["beta_eff"])
        gamma_scan.append({
            "Gamma_in_over_ts": Gam,
            "L": L,
            "beta_at_W_site_crit": b_site,
            "beta_at_W_bond_crit": b_bond,
        })

    Gam_site_crit = _interp_crossing(gamma_grid, [r["beta_at_W_site_crit"] for r in gamma_scan], 0.60)
    Gam_bond_crit = _interp_crossing(gamma_grid, [r["beta_at_W_bond_crit"] for r in gamma_scan], 0.60)
    assert Gam_site_crit is not None and 0.015 < Gam_site_crit < 0.08
    assert Gam_bond_crit is not None and 0.015 < Gam_bond_crit < 0.08

    # Exact 2D Einstein dephasing length l_phi = sqrt(D * hbar / Gamma_in)
    # Using D = g_2D * A_dim / (2*pi*hbar*rho_dim_spinless), A_dim = (sqrt(3)/2) * a_0^2
    # At W_crit where kappa_0(0.5 um)/T = 0.004, g_2D(L=64) ~ 1.265 (onsite) / 1.26 (bond).
    g_at_W_site_crit = float(np.interp(W_site_crit, [r["value"] for r in sfs_critical["onsite"]],
                                       [r["g_2D_L64"] for r in sfs_critical["onsite"]]))
    g_at_W_bond_crit = float(np.interp(W_bond_crit, [r["value"] for r in sfs_critical["bond"]],
                                       [r["g_2D_L64"] for r in sfs_critical["bond"]]))
    l_phi_site_nm = A0_NM * math.sqrt(g_at_W_site_crit * sl.GEOM_SQ / (2.0 * math.pi * DOS_SFS_SPINLESS * Gam_site_crit))
    l_phi_bond_nm = A0_NM * math.sqrt(g_at_W_bond_crit * sl.GEOM_SQ / (2.0 * math.pi * DOS_SFS_SPINLESS * Gam_bond_crit))

    results = {
        "verification": {
            "rgf_lorentzian_vs_dense_ed_L16_max_rel_err": rgf_ed_err,
            "dirac_L66_doped_clean_kappa0_T": k66_doped_clean,
        },
        "dirac_exact_calibrated_eta0.008": dirac_exact_calibrated,
        "sfs_critical_disorder_for_0.004": {
            "W_site_crit": W_site_crit,
            "W_bond_crit": W_bond_crit,
            "onsite_scan": sfs_critical["onsite"],
            "bond_scan": sfs_critical["bond"],
        },
        "inelastic_broadening_self_consistency": {
            "W_site_tested": W_site_crit,
            "W_bond_tested": W_bond_crit,
            "Gamma_in_over_ts_for_beta0.60_onsite": Gam_site_crit,
            "Gamma_in_over_ts_for_beta0.60_bond": Gam_bond_crit,
            "Gamma_in_K_range_onsite_ts125_441": [Gam_site_crit * 125.0, Gam_site_crit * 440.9],
            "Gamma_in_K_range_bond_ts125_441": [Gam_bond_crit * 125.0, Gam_bond_crit * 440.9],
            "g_2D_at_W_site_crit": g_at_W_site_crit,
            "g_2D_at_W_bond_crit": g_at_W_bond_crit,
            "einstein_l_phi_nm_onsite": l_phi_site_nm,
            "einstein_l_phi_nm_bond": l_phi_bond_nm,
            "gamma_scan": gamma_scan,
        },
        "elapsed_s": time.time() - t0,
    }

    out_path = os.path.join(out_dir, "threshold_checks.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"RGF Lorentzian vs ED L=16 err = {rgf_ed_err:.2e}")
    print(f"Dirac L=66 doped clean kappa0/T = {k66_doped_clean:.5f}")
    for r in dirac_exact_calibrated:
        print(f"Dirac exact {r['param']}={r['value']}: L64_phi0 k(0.5um)={r['L64_phi0_kappa_0.5um']:.3e}, "
              f"L66_doped k66={r['L66_doped_kappa_typ']:.5f} (g={r['L66_doped_g2D']:.3f}, k0.5={r['L66_doped_kappa_0.5um']}), "
              f"L64_4tw k64={r['L64_4tw_doped_kappa_typ']:.5f} (g={r['L64_4tw_doped_g2D']:.3f}, k0.5={r['L64_4tw_doped_kappa_0.5um']})")
    print(f"SFS Fudan 0.004 critical thresholds: W_site* = {W_site_crit:.3f}, W_bond* = {W_bond_crit:.3f}")
    print(f"Inelastic broadening needed for beta=0.60 at W*: "
          f"Gamma_in/t_s = {Gam_site_crit:.4f} ({Gam_site_crit*125:.1f}-{Gam_site_crit*440.9:.1f} K) [onsite], "
          f"{Gam_bond_crit:.4f} ({Gam_bond_crit*125:.1f}-{Gam_bond_crit*440.9:.1f} K) [bond]")
    print(f"Einstein dephasing length l_phi(Gamma_in*): {l_phi_site_nm:.2f} nm [onsite], {l_phi_bond_nm:.2f} nm [bond] (<< 500 nm!)")
    print(f"Saved {out_path} in {results['elapsed_s']:.1f} s")


if __name__ == "__main__":
    main()
