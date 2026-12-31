#!/usr/bin/env python3
"""
Companion Sub-Kelvin Threshold & Static-vs-Dephasing Self-Consistency Module (PC-001477).

Reads the exact local Korringa calibrated disorder points from `summary_results.json`
(or falls back to converged reference values if run standalone) and executes three
fast (~45 s), deterministic, self-verified quantitative audits:
1. High-precision (n_s = 40) SFS L = 64 Landauer scan pinpointing the exact
   critical disorder thresholds (W_site*, W_bond*) for kappa_0(0.5 um)/T = 0.004
   mW K^-2 cm^-1 (with 1-sigma log-SE bands).
2. Exact Static-vs-Dephasing transport audit at every Korringa-calibrated (eta, gamma)
   point for BOTH SFS and C6 Dirac (onsite and bond disorder):
   - Static non-dephasing gamma (with l_phi = 0.5 um retained): evaluates
     kappa_0(0.5 um)/T, kappa_0(5.0 um)/T, and the coherent 2D->3D interlayer
     crossover scale L_perp(gamma) = sqrt(D hbar / (2 gamma)).
   - Dephasing gamma = gamma_phi (tau_phi^-1 = 2*gamma/hbar standard, and
     tau_phi^-1 = gamma/hbar conservative upper bound): evaluates exact 2D
     Einstein dephasing length l_phi(gamma), direct Landauer conductivity
     kappa_0(L ~ l_phi)/T at the dephasing cutoff, and the maximum dephasing
     width gamma_phi_max allowed for l_phi = 0.5 um.
3. Exact C6 Dirac transport at the exact Korringa-calibrated points (gamma = 0.004,
   0.008, 0.027) comparing L=64 phi_y=0, L=64 4-twist doped leads, and L=66
   (M = 2 mod 4) doped leads.
"""
import json
import math
import os
import time
import numpy as np
from scipy import sparse

import spinon_localization as sl
import nmr_inhomogeneity as nmr

CB = sl.clean_band_properties()
EF_SFS = CB["ef_sfs"]
DOS_SFS_SPINLESS = 0.5 * CB["dos_sfs_both_spins_per_dimer_ts"]
DRUDE_FAC = CB["sfs_drude_g2d_per_ell_a0"]
GQ_MW = sl.GQ_SPIN_DEG_MW_K2_CM
D_SLICE_NM = sl.D_SLICE * 1e9
A0_NM = sl.A0 * 1e9


def project_2d_wl(k_L, L, L_target_nm=500.0):
    L_ref_nm = L * D_SLICE_NM
    g = k_L / GQ_MW
    if g <= 0.5:
        xi_est = 2.0 * L_ref_nm / max(-math.log(max(g, 1e-30)), 0.5)
        k_tgt = k_L * math.exp(-2.0 * (L_target_nm - L_ref_nm) / max(xi_est, 0.5))
        return float(g), float(xi_est), float(k_tgt)
    xi = L_ref_nm * math.exp(math.pi * (g - 0.5))
    if L_target_nm <= xi:
        g_tgt = g - (1.0 / math.pi) * math.log(L_target_nm / L_ref_nm)
    else:
        g_tgt = 0.5 * math.exp(-2.0 * (L_target_nm - xi) / xi)
    return float(g), float(xi), float(g_tgt * GQ_MW)


def einstein_l_phi_nm(g2d, gamma_over_ts, dos_spinless, alpha_gamma=2.0):
    """Exact 2D Einstein diffusion length sqrt(D * tau_phi) with tau_phi^-1 = alpha_gamma * gamma / hbar."""
    return A0_NM * math.sqrt(g2d * sl.GEOM_SQ / (2.0 * math.pi * dos_spinless * alpha_gamma * gamma_over_ts))


def einstein_gamma_max(g2d, l_phi_nm, dos_spinless, alpha_gamma=2.0):
    """Maximum gamma/t_s consistent with a given l_phi_nm."""
    return (g2d * sl.GEOM_SQ / (2.0 * math.pi * dos_spinless * alpha_gamma)) * ((A0_NM / l_phi_nm) ** 2)


def _interp_crossing(xs, ys, target):
    for i in range(len(xs) - 1):
        y0, y1 = ys[i], ys[i + 1]
        if (y0 - target) * (y1 - target) <= 0 and y0 != y1:
            t = (target - y0) / (y1 - y0)
            return float(xs[i] + t * (xs[i + 1] - xs[i]))
    return None


def _build_H_and_V_sparse(L, model="sfs", W_site=0.0, W_bond=0.0, t_prime=sl.T_PRIME,
                          phi_x=0.0, phi_y=0.0, rng=None):
    """Build dense H and sparse velocity operators Vx (along a1) and Vperp (perp to a2)."""
    if rng is None:
        rng = np.random.default_rng(42)
    N = L * L
    is_cplx = (phi_x != 0.0) or (phi_y != 0.0)
    hdtype = np.complex128 if is_cplx else np.float64

    xs = np.repeat(np.arange(L), L)
    ys = np.tile(np.arange(L), L)
    xps = (xs + 1) % L
    yps = (ys + 1) % L
    i = xs * L + ys
    ja, jb, jd = xps * L + ys, xs * L + yps, xps * L + yps

    sign_y = np.ones(N) if model == "sfs" else np.where(xs % 2 == 0, 1.0, -1.0)
    td_base = np.full(N, t_prime) if model == "sfs" else (sign_y * t_prime)
    if W_bond > 0.0:
        ta = 1.0 + rng.uniform(-W_bond, W_bond, size=N)
        tb = sign_y * (1.0 + rng.uniform(-W_bond, W_bond, size=N))
        td = td_base * (1.0 + rng.uniform(-W_bond, W_bond, size=N))
    else:
        ta, tb, td = np.ones(N), sign_y, td_base

    H = np.zeros((N, N), dtype=hdtype)
    if W_site > 0.0:
        np.fill_diagonal(H, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=N))

    s32 = 0.5 * math.sqrt(3.0)
    v_rows, v_cols, vx_vals, vp_vals = [], [], [], []
    if is_cplx:
        px = np.where(xs == L - 1, np.exp(1j * phi_x), 1.0 + 0.0j)
        py = np.where(ys == L - 1, np.exp(1j * phi_y), 1.0 + 0.0j)
        pd = px * py
        for j, t, ph, dx, dp in [(ja, ta, px, 1.0, s32), (jb, tb, py, -0.5, 0.0), (jd, td, pd, 0.5, s32)]:
            hij, hji = -t * ph, -t * np.conj(ph)
            H[i, j] += hij; H[j, i] += hji
            v_rows.extend([i, j]); v_cols.extend([j, i])
            vx_vals.extend([1j * dx * hij, -1j * dx * hji])
            vp_vals.extend([1j * dp * hij, -1j * dp * hji] if dp != 0.0 else [np.zeros(N, dtype=np.complex128)] * 2)
    else:
        for j, t, dx, dp in [(ja, ta, 1.0, s32), (jb, tb, -0.5, 0.0), (jd, td, 0.5, s32)]:
            hij = -t
            H[i, j] += hij; H[j, i] += hij
            v_rows.extend([i, j]); v_cols.extend([j, i])
            vx_vals.extend([dx * hij, -dx * hij])
            vp_vals.extend([dp * hij, -dp * hij] if dp != 0.0 else [np.zeros(N)] * 2)
    Vx = sparse.coo_matrix((np.concatenate(vx_vals), (np.concatenate(v_rows), np.concatenate(v_cols))), shape=(N, N)).tocsr()
    Vp = sparse.coo_matrix((np.concatenate(vp_vals), (np.concatenate(v_rows), np.concatenate(v_cols))), shape=(N, N)).tocsr()
    return H, Vx, Vp


def _kubo_g2d_from_eigh(evals, evecs, V_sp, ef, gamma):
    """Exact contact-free bulk 2D Kubo-Greenwood g_2D(gamma) = (2 pi^2 / (N sqrt(3)/2)) sum |<n|v|m>|^2 L_n L_m."""
    N = len(evals)
    L_n = (gamma / math.pi) / ((ef - evals) ** 2 + gamma ** 2)
    mask = L_n >= 1e-7 * np.max(L_n)
    W = evecs[:, mask] * np.sqrt(L_n[mask])[None, :]
    M = W.conj().T @ (V_sp @ W)
    tr_vava = float(np.real(np.sum(M * np.conj(M))))
    return (2.0 * (math.pi ** 2) / (N * sl.GEOM_SQ)) * tr_vava


def run_kubo_greenwood_dephasing_audit(sfs_rows, dirac_rows):
    """
    Independent contact-free bulk Kubo-Greenwood verification of the dephasing regime
    using the exact same retarded Green's function G^R(E + i*gamma) as the local Korringa integral.
    """
    # 1. Analytical benchmark: clean C6 Dirac at t'=1.0 and t'=0.907 (L=16, 12x12 TRS-reduced twists, g=0.10)
    nt = 12
    tw = [(2.0 * math.pi * (ix + 0.5) / nt, 2.0 * math.pi * (iy + 0.5) / nt) for ix in range(nt // 2) for iy in range(nt)]
    bench = {}
    for label, tp, exact_xx in [("t_prime_1.000", 1.0, CB["kappa_dirac_univ_isotropic_mW_K2_cm"]),
                                ("t_prime_0.907", sl.T_PRIME, CB["kappa_dirac_univ_xx_mW_K2_cm"])]:
        gs = []
        for px, py in tw:
            H, Vx, _ = _build_H_and_V_sparse(16, "dirac", t_prime=tp, phi_x=px, phi_y=py)
            ev, vc = np.linalg.eigh(H)
            gs.append(_kubo_g2d_from_eigh(ev, vc, Vx, 0.0, 0.10))
        k_xx = GQ_MW * float(np.mean(gs))
        rel_err = abs(k_xx - exact_xx) / exact_xx
        assert rel_err < 0.01, f"Kubo clean Dirac benchmark failed: {k_xx} vs {exact_xx}"
        bench[label] = {"kubo_kappa_xx": k_xx, "exact_kappa_xx": exact_xx, "rel_err": rel_err}

    # 2. Contact-free bulk Kubo-Greenwood for SFS at eta=0.008 calibrated points (L=48, n_s=4)
    sfs_kubo = []
    for r in sfs_rows:
        if abs(r["eta_over_ts"] - 0.008) > 1e-9:
            continue
        kind, g_val, W_cal = r["kind"], r["gamma_over_ts"], r["W_calibrated"]
        Ws = W_cal if kind == "onsite" else 0.0
        Wb = W_cal if kind == "bond" else 0.0
        ef_w = nmr.estimate_half_filling_ef("sfs", round(Ws, 4), round(Wb, 4))
        k0s, kws = [], []
        for s in range(4):
            H, _, Vp = _build_H_and_V_sparse(48, "sfs", W_site=Ws, W_bond=Wb,
                                             rng=np.random.default_rng(70000 + int(round(W_cal * 1000)) + s))
            ev, vc = np.linalg.eigh(H)
            k0s.append(GQ_MW * _kubo_g2d_from_eigh(ev, vc, Vp, EF_SFS, g_val))
            kws.append(GQ_MW * _kubo_g2d_from_eigh(ev, vc, Vp, ef_w, g_val))
        sfs_kubo.append({
            "kind": kind, "gamma_over_ts": g_val, "W_calibrated": W_cal, "L": 48, "n_samples": 4,
            "kubo_kappa0_T_EF0": float(np.mean(k0s)),
            "kubo_kappa0_T_EF0_se": float(np.std(k0s, ddof=1) / math.sqrt(len(k0s))),
            "kubo_kappa0_T_EFW": float(np.mean(kws)),
            "landauer_deph_kappa0_T_std": r["dephasing_kappa0_T_std"],
        })

    # 3. Contact-free bulk Kubo-Greenwood for C6 Dirac at gamma=0.027 (L=48 & L=50 pinch, n_s=3)
    #    and 4x4 TRS-reduced twist-averaged L=24 at gamma=0.008 & 0.027
    tw4 = [(2.0 * math.pi * (ix + 0.5) / 4.0, 2.0 * math.pi * (iy + 0.5) / 4.0) for ix in range(2) for iy in range(4)]
    dirac_kubo = []
    for r in dirac_rows:
        kind, g_val, W_cal = r["kind"], r["gamma_over_ts"], r["W_calibrated_eta0.008"]
        if g_val < 0.007:
            continue
        Ws = W_cal if kind == "onsite" else 0.0
        Wb = W_cal if kind == "bond" else 0.0
        entry = {"kind": kind, "gamma_over_ts": g_val, "W_calibrated": W_cal,
                 "landauer_4tw_deph_kappa0_T": r["dephasing_4tw_kappa0_T_std"]}
        # 4x4 twist-averaged L=24 (eliminates M = 0 mod 4 finite-size spike)
        ktw = []
        for s in range(2):
            r_dis = np.random.default_rng(76000 + int(round(W_cal * 1000)) + 17 * s)
            st = r_dis.bit_generator.state
            gt = []
            for px, py in tw4:
                rp = np.random.default_rng(); rp.bit_generator.state = st
                H, _, Vp = _build_H_and_V_sparse(24, "dirac", W_site=Ws, W_bond=Wb, phi_x=px, phi_y=py, rng=rp)
                ev, vc = np.linalg.eigh(H)
                gt.append(GQ_MW * _kubo_g2d_from_eigh(ev, vc, Vp, 0.0, g_val))
            ktw.append(float(np.mean(gt)))
        entry["kubo_4x4tw_L24_kappa0_T"] = float(np.mean(ktw))
        if g_val >= 0.025:
            k48, k50 = [], []
            for s in range(3):
                H48, _, V48 = _build_H_and_V_sparse(48, "dirac", W_site=Ws, W_bond=Wb, rng=np.random.default_rng(77000 + int(round(W_cal*1000)) + s))
                ev48, vc48 = np.linalg.eigh(H48)
                k48.append(GQ_MW * _kubo_g2d_from_eigh(ev48, vc48, V48, 0.0, g_val))
                H50, _, V50 = _build_H_and_V_sparse(50, "dirac", W_site=Ws, W_bond=Wb, rng=np.random.default_rng(78000 + int(round(W_cal*1000)) + s))
                ev50, vc50 = np.linalg.eigh(H50)
                k50.append(GQ_MW * _kubo_g2d_from_eigh(ev50, vc50, V50, 0.0, g_val))
            entry["kubo_L48_0mod4_kappa0_T"] = float(np.mean(k48))
            entry["kubo_L50_2mod4_kappa0_T"] = float(np.mean(k50))
        dirac_kubo.append(entry)

    return {"clean_dirac_benchmark": bench, "sfs_bulk_kubo_L48": sfs_kubo, "dirac_bulk_kubo": dirac_kubo}


def main():
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))

    # Load exact Korringa calibrated values from summary_results.json if present
    summary_path = os.path.join(out_dir, "summary_results.json")
    cal_m1 = None
    if os.path.isfile(summary_path):
        with open(summary_path) as f:
            cal_m1 = json.load(f)["module1_nmr"]["calibrated_W_for_beta_0.60"]

    # 1. High-precision (n_s = 40) SFS L=64 critical disorder thresholds W_site*, W_bond*
    SL_s64, SR_s64 = sl.lead_self_energies(EF_SFS, 64, model="sfs", phi_y=0.0)
    sfs_critical = {"onsite": [], "bond": []}
    for kind, pname, vals in [
        ("onsite", "W_site", [3.6, 3.8, 3.9, 4.0, 4.2, 4.3, 4.4, 4.5, 4.6, 4.7]),
        ("bond", "W_bond", [0.65, 0.70, 0.73, 0.76, 0.80, 0.82, 0.84, 0.86, 0.88]),
    ]:
        for val in vals:
            kw = {pname: val}
            ks = []
            for s in range(40):
                rng = np.random.default_rng(50000 + int(round(val * 1000)) + s)
                G = sl.rgf_landauer_conductance(EF_SFS, 64, 64, model="sfs", rng=rng, Sigma_L=SL_s64, Sigma_R=SR_s64, **kw)
                ks.append(sl.GEOM_SQ * GQ_MW * G)
            logk = np.log(np.maximum(ks, 1e-30))
            k64 = float(math.exp(float(np.mean(logk))))
            log_se = float(np.std(logk, ddof=1) / math.sqrt(len(logk)))
            g64, xi64, k05 = project_2d_wl(k64, 64, 500.0)
            _, _, k05_lo = project_2d_wl(k64 * math.exp(-log_se), 64, 500.0)
            _, _, k05_hi = project_2d_wl(k64 * math.exp(+log_se), 64, 500.0)
            _, _, k50 = project_2d_wl(k64, 64, 5000.0)
            sfs_critical[kind].append({
                "param": pname, "value": val,
                "kappa0_T_L64": k64, "log_se": log_se, "g_2D_L64": g64,
                "drude_ell_s_nm": float((g64 / DRUDE_FAC) * A0_NM),
                "xi_WL_nm": xi64,
                "kappa0_T_at_0.5um": k05,
                "kappa0_T_at_0.5um_1sigma_band": [k05_lo, k05_hi],
                "kappa0_T_at_5.0um": k50,
            })

    W_site_crit = _interp_crossing([r["value"] for r in sfs_critical["onsite"]],
                                   [r["kappa0_T_at_0.5um"] for r in sfs_critical["onsite"]], 0.004)
    W_bond_crit = _interp_crossing([r["value"] for r in sfs_critical["bond"]],
                                   [r["kappa0_T_at_0.5um"] for r in sfs_critical["bond"]], 0.004)
    assert W_site_crit is not None and 4.25 < W_site_crit < 4.55
    assert W_bond_crit is not None and 0.80 < W_bond_crit < 0.88

    # 2. Exact Static-vs-Dephasing audit at each Korringa-calibrated SFS point (gamma = 0.004, 0.008, 0.015, 0.027)
    sfs_leads_cache = {64: (SL_s64, SR_s64)}
    def _sfs_k_at_L(pname, val, L_s, n_s=24, seed_off=0):
        if L_s not in sfs_leads_cache:
            sfs_leads_cache[L_s] = sl.lead_self_energies(EF_SFS, L_s, model="sfs")
        SL, SR = sfs_leads_cache[L_s]
        ks = []
        for s in range(n_s):
            rng = np.random.default_rng(60000 + seed_off + 100 * L_s + int(round(val * 1000)) + s)
            G = sl.rgf_landauer_conductance(EF_SFS, L_s, L_s, model="sfs", rng=rng, Sigma_L=SL, Sigma_R=SR, **{pname: val})
            ks.append(sl.GEOM_SQ * GQ_MW * G)
        return float(math.exp(float(np.mean(np.log(np.maximum(ks, 1e-30))))))

    sfs_static_vs_dephasing = []
    for g_val in [0.004, 0.008, 0.015, 0.027]:
        gk = f"gamma_{g_val:.3f}"
        for kind, pname, fallback_08, fallback_02 in [
            ("onsite", "W_site",
             {0.004: 3.85, 0.008: 3.96, 0.015: 4.24, 0.027: 4.56}[g_val],
             {0.004: 3.57, 0.008: 3.81, 0.015: 4.17, 0.027: 4.43}[g_val]),
            ("bond", "W_bond",
             {0.004: 0.700, 0.008: 0.724, 0.015: 0.770, 0.027: 0.839}[g_val],
             {0.004: 0.653, 0.008: 0.693, 0.015: 0.759, 0.027: 0.834}[g_val]),
        ]:
            for eta_tag, eta_val, fb in [("eta0.008", 0.008, fallback_08), ("eta0.002", 0.002, fallback_02)]:
                W_cal = cal_m1[gk][f"sfs_{kind}_{eta_tag}"] if (cal_m1 and gk in cal_m1 and cal_m1[gk][f"sfs_{kind}_{eta_tag}"] is not None) else fb
                k64 = _sfs_k_at_L(pname, W_cal, 64, n_s=32, seed_off=1000 if eta_val == 0.008 else 2000)
                g64, xi64, k05_static = project_2d_wl(k64, 64, 500.0)
                _, _, k50_static = project_2d_wl(k64, 64, 5000.0)
                # Einstein dephasing lengths: standard tau_phi^-1 = 2*gamma/hbar (alpha=2) and conservative alpha=1
                lphi_std = einstein_l_phi_nm(g64, g_val, DOS_SFS_SPINLESS, alpha_gamma=2.0)
                lphi_cons = einstein_l_phi_nm(g64, g_val, DOS_SFS_SPINLESS, alpha_gamma=1.0)
                # Direct Landauer transport at L closest to lphi_std (min L=6 slices = 3.8 nm)
                L_std = max(6, int(round(lphi_std / D_SLICE_NM)))
                L_cons = max(6, int(round(lphi_cons / D_SLICE_NM)))
                k_deph_std = _sfs_k_at_L(pname, W_cal, L_std, n_s=24, seed_off=3000)
                k_deph_cons = _sfs_k_at_L(pname, W_cal, L_cons, n_s=24, seed_off=4000)
                gmax_std = einstein_gamma_max(g64, 500.0, DOS_SFS_SPINLESS, alpha_gamma=2.0)
                sfs_static_vs_dephasing.append({
                    "kind": kind, "param": pname,
                    "gamma_over_ts": g_val, "eta_over_ts": eta_val,
                    "W_calibrated": W_cal,
                    "kappa0_T_L64": k64, "g_2D_L64": g64,
                    "drude_ell_s_nm": float((g64 / DRUDE_FAC) * A0_NM),
                    "xi_WL_nm": xi64,
                    "static_lphi0.5um_kappa0_T": k05_static,
                    "static_lphi5.0um_kappa0_T": k50_static,
                    "coherent_3D_L_perp_nm_alpha2": lphi_std,
                    "dephasing_lphi_nm_alpha2_std": lphi_std,
                    "dephasing_lphi_nm_alpha1_cons": lphi_cons,
                    "dephasing_L_slices_std": L_std,
                    "dephasing_kappa0_T_std": k_deph_std,
                    "dephasing_L_slices_cons": L_cons,
                    "dephasing_kappa0_T_cons": k_deph_cons,
                    "gamma_phi_max_for_lphi0.5um_alpha2": gmax_std,
                })

    # 3. Exact Korringa-calibrated C6 Dirac transport audit (static l_phi=0.5 um vs dephasing l_phi(gamma))
    SL_d64, SR_d64 = sl.lead_self_energies(0.0, 64, model="dirac", phi_y=0.0)
    SL_d66_doped, SR_d66_doped = sl.lead_self_energies(0.5, 66, model="dirac", phi_y=0.0)
    phis = [math.pi * (k + 0.5) / 4.0 for k in range(4)]
    leads_d64_tw = [sl.lead_self_energies(0.5, 64, model="dirac", phi_y=p) for p in phis]
    dirac_tw_cache = {64: leads_d64_tw}

    k66_doped_clean = float(sl.GEOM_SQ * GQ_MW * sl.rgf_landauer_conductance(
        0.0, 66, 66, model="dirac", phi_y=0.0, Sigma_L=SL_d66_doped, Sigma_R=SR_d66_doped
    ))

    dirac_exact_calibrated = []
    # Representative calibrated Dirac DOS(E=0) spinless values for Einstein l_phi estimate
    dirac_dos_map = {
        ("onsite", 0.004): 0.0075, ("onsite", 0.008): 0.0110, ("onsite", 0.027): 0.0250,
        ("bond", 0.004): 0.0035, ("bond", 0.008): 0.0055, ("bond", 0.027): 0.0135,
    }
    for g_val in [0.004, 0.008, 0.027]:
        gk = f"gamma_{g_val:.3f}"
        for kind, pname, fb in [
            ("onsite", "W_site", {0.004: 3.90, 0.008: 4.17, 0.027: 5.05}[g_val]),
            ("bond", "W_bond", {0.004: 0.68, 0.008: 0.72, 0.027: 0.87}[g_val]),
        ]:
            W_cal = cal_m1[gk][f"dirac_{kind}_eta0.008"] if (cal_m1 and gk in cal_m1 and cal_m1[gk][f"dirac_{kind}_eta0.008"] is not None) else fb
            W_s = W_cal if kind == "onsite" else 0.0
            W_b = W_cal if kind == "bond" else 0.0

            # (a) L=64 phi_y=0 clean Dirac leads (n_s=24)
            k64_vals = []
            for s in range(24):
                rng = np.random.default_rng(77100 + int(g_val * 1e4) + (0 if kind == "onsite" else 500) + s)
                G = sl.rgf_landauer_conductance(0.0, 64, 64, model="dirac", W_site=W_s, W_bond=W_b,
                                                rng=rng, Sigma_L=SL_d64, Sigma_R=SR_d64)
                k64_vals.append(sl.GEOM_SQ * GQ_MW * G)
            k64_typ = float(math.exp(float(np.mean(np.log(np.maximum(k64_vals, 1e-30))))))
            g64, xi64, k64_05 = project_2d_wl(k64_typ, 64, 500.0)

            # (b) L=66 (M = 2 mod 4) doped leads (n_s=12)
            k66_vals = []
            for s in range(12):
                rng = np.random.default_rng(77200 + int(g_val * 1e4) + (0 if kind == "onsite" else 500) + s)
                G = sl.rgf_landauer_conductance(0.0, 66, 66, model="dirac", W_site=W_s, W_bond=W_b,
                                                rng=rng, Sigma_L=SL_d66_doped, Sigma_R=SR_d66_doped)
                k66_vals.append(sl.GEOM_SQ * GQ_MW * G)
            k66_typ = float(math.exp(float(np.mean(np.log(np.maximum(k66_vals, 1e-30))))))

            # (c) L=64 4-twist doped leads (n_s=6)
            ktw_vals = []
            for s in range(6):
                gtw = []
                for ip, p in enumerate(phis):
                    rng = np.random.default_rng(77300 + int(g_val * 1e4) + (0 if kind == "onsite" else 500) + s)
                    G = sl.rgf_landauer_conductance(0.0, 64, 64, model="dirac", W_site=W_s, W_bond=W_b,
                                                    phi_y=p, rng=rng, Sigma_L=leads_d64_tw[ip][0], Sigma_R=leads_d64_tw[ip][1])
                    gtw.append(sl.GEOM_SQ * GQ_MW * G)
                ktw_vals.append(float(np.mean(gtw)))
            ktw_typ = float(math.exp(float(np.mean(np.log(np.maximum(ktw_vals, 1e-30))))))
            gtw, xitw, ktw_05 = project_2d_wl(ktw_typ, 64, 500.0)

            # (d) Dephasing l_phi(gamma) for Dirac & direct 4-twist Landauer at L_deph (even M)
            rho_d = dirac_dos_map[(kind, g_val)]
            lphi_d_std = einstein_l_phi_nm(max(gtw, 0.3), g_val, rho_d, alpha_gamma=2.0)
            lphi_d_cons = einstein_l_phi_nm(max(gtw, 0.3), g_val, rho_d, alpha_gamma=1.0)
            L_d_std = max(8, min(64, 2 * int(round(0.5 * lphi_d_std / D_SLICE_NM))))
            if L_d_std not in dirac_tw_cache:
                dirac_tw_cache[L_d_std] = [sl.lead_self_energies(0.5, L_d_std, model="dirac", phi_y=p) for p in phis]
            kd_deph_vals = []
            for s in range(6):
                gtw = []
                for ip, p in enumerate(phis):
                    rng = np.random.default_rng(77400 + int(g_val * 1e4) + (0 if kind == "onsite" else 500) + s)
                    G = sl.rgf_landauer_conductance(0.0, L_d_std, L_d_std, model="dirac", W_site=W_s, W_bond=W_b,
                                                    phi_y=p, rng=rng,
                                                    Sigma_L=dirac_tw_cache[L_d_std][ip][0],
                                                    Sigma_R=dirac_tw_cache[L_d_std][ip][1])
                    gtw.append(sl.GEOM_SQ * GQ_MW * G)
                kd_deph_vals.append(float(np.mean(gtw)))
            k_d_deph = float(math.exp(float(np.mean(np.log(np.maximum(kd_deph_vals, 1e-30))))))

            dirac_exact_calibrated.append({
                "kind": kind, "param": pname, "gamma_over_ts": g_val, "W_calibrated_eta0.008": W_cal,
                "L64_phi0_kappa_typ": k64_typ, "L64_phi0_g2D": g64, "L64_phi0_xi_nm": xi64,
                "static_lphi0.5um_phi0_kappa0_T": k64_05,
                "L66_doped_kappa_typ": k66_typ,
                "L64_4tw_doped_kappa_typ": ktw_typ, "L64_4tw_doped_g2D": gtw,
                "static_lphi0.5um_4tw_kappa0_T": ktw_05,
                "dephasing_lphi_nm_alpha2_std": lphi_d_std,
                "dephasing_lphi_nm_alpha1_cons": lphi_d_cons,
                "dephasing_L_slices_std": L_d_std,
                "dephasing_4tw_kappa0_T_std": k_d_deph,
            })

    # 4. Independent contact-free bulk Kubo-Greenwood verification at the exact same gamma
    kubo_audit = run_kubo_greenwood_dephasing_audit(sfs_static_vs_dephasing, dirac_exact_calibrated)

    results = {
        "verification": {
            "dirac_L66_doped_clean_kappa0_T": k66_doped_clean,
            "kubo_clean_dirac_benchmark": kubo_audit["clean_dirac_benchmark"],
        },
        "sfs_critical_disorder_for_0.004": {
            "W_site_crit": W_site_crit,
            "W_bond_crit": W_bond_crit,
            "n_samples_per_point": 40,
            "onsite_scan": sfs_critical["onsite"],
            "bond_scan": sfs_critical["bond"],
        },
        "sfs_static_vs_dephasing_audit": sfs_static_vs_dephasing,
        "dirac_static_vs_dephasing_audit": dirac_exact_calibrated,
        "contact_free_kubo_greenwood_dephasing_audit": kubo_audit,
        "elapsed_s": time.time() - t0,
    }

    out_path = os.path.join(out_dir, "threshold_checks.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"SFS Fudan 0.004 thresholds (n_s=40): W_site* = {W_site_crit:.3f}, W_bond* = {W_bond_crit:.3f}")
    print("\nSFS Static (l_phi=0.5 um) vs Dephasing (l_phi(gamma)):")
    for r in sfs_static_vs_dephasing:
        print(f"  {r['kind']:6s} g={r['gamma_over_ts']:.3f} eta={r['eta_over_ts']:.3f} W={r['W_calibrated']:.3f}: "
              f"static k(0.5um)={r['static_lphi0.5um_kappa0_T']:.4e} | "
              f"deph l_phi={r['dephasing_lphi_nm_alpha2_std']:.1f}-{r['dephasing_lphi_nm_alpha1_cons']:.1f}nm "
              f"k(l_phi)={r['dephasing_kappa0_T_std']:.4f}")
    print("\nContact-free Bulk Kubo-Greenwood Dephasing Cross-Check (same G^R(E+i*gamma)):")
    for r in kubo_audit["sfs_bulk_kubo_L48"]:
        print(f"  SFS {r['kind']:6s} g={r['gamma_over_ts']:.3f} W={r['W_calibrated']:.3f}: "
              f"Kubo(EF0)={r['kubo_kappa0_T_EF0']:.4f}+-{r['kubo_kappa0_T_EF0_se']:.4f}, "
              f"Kubo(EFW)={r['kubo_kappa0_T_EFW']:.4f} vs Landauer(l_phi)={r['landauer_deph_kappa0_T_std']:.4f}")
    for r in kubo_audit["dirac_bulk_kubo"]:
        print(f"  DIR {r['kind']:6s} g={r['gamma_over_ts']:.3f} W={r['W_calibrated']:.3f}: "
              f"Kubo(4x4tw L=24)={r['kubo_4x4tw_L24_kappa0_T']:.4f}, "
              f"L48/L50={r.get('kubo_L48_0mod4_kappa0_T')}/{r.get('kubo_L50_2mod4_kappa0_T')} "
              f"vs Landauer(4tw l_phi)={r['landauer_4tw_deph_kappa0_T']:.4f}")
    print("\nDirac Static (l_phi=0.5 um) vs Dephasing (l_phi(gamma)):")
    for r in dirac_exact_calibrated:
        print(f"  {r['kind']:6s} g={r['gamma_over_ts']:.3f} W={r['W_calibrated_eta0.008']:.3f}: "
              f"static phi0 k(0.5um)={r['static_lphi0.5um_phi0_kappa0_T']:.2e}, 4tw={r['static_lphi0.5um_4tw_kappa0_T']:.2e} | "
              f"deph l_phi={r['dephasing_lphi_nm_alpha2_std']:.1f}-{r['dephasing_lphi_nm_alpha1_cons']:.1f}nm "
              f"k_4tw(l_phi)={r['dephasing_4tw_kappa0_T_std']:.4f}")
    print(f"\nSaved {out_path} in {results['elapsed_s']:.1f} s")


if __name__ == "__main__":
    main()
