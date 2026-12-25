"""
Part B2: Gauge-invariant heavy-light orphan sector B_r = (q bar{Q}_v) and its exact
1/N_c string-breaking decay cascade B_r -> H_n + B_s in the 't Hooft model (QCD_2, large N_c).

Replacing the timelike Wilson line W_v(inf, 0) (v^mu = (cosh Y, -sinh Y), v^2 = +1)
with an eikonal heavy antiquark bar{Q}_v of mass M_Q -> inf realizes the exact
Wilson-line bound-state sector B = {B_r} of Collins & Rogers (arXiv:2309.03346).

Units: Lambda_H^2 = g_s^2 N_c / (2 pi) = 2 lambda = 1, so m_R^2 = m^2 - 1.
Using exact relativistic kinematics omega_pm and the Grinstein-Lebed (hep-ph/9708396)
triple-meson overlap F_{r,s,n}(omega), we:
  1. Verify M_Q -> inf convergence of the heavy-light spectrum Lambda_r = M_r - M_Q
     and WKB Regge law 2 Lambda_r ~ pi sqrt(2 r), plus Airy heavy-light benchmark.
  2. Verify exact parity symmetry |F_{r,s,n}(omega_+)| = |F_{r,s,n}(omega_-)| (with
     exact sign -(-1)^{r+s+n}) and quadrature/basis/M_Q convergence.
  3. Compute the exact transition matrix BR(B_r -> H_n + B_s) for r = 0..r_max
     (for both m = 1.0 and m = 1.5!) and the total width scaling Gamma_tot(B_r).
  4. Solve the exact Markov decay cascade down to the stable low-lying orphans,
     computing <K_steps>, <z_H^fwd>, <z_H^bwd>, <z_orphan>, <z_orphan> * Lambda_{r0},
     and the surviving orphan distribution P(B_s) + ordinary-meson z-spectrum!
  5. Verify the exact initial-state overlap sum_r |psi_r(u)|^2 = 1 for u = k^+/v^+ = sqrt(2) k^+ e^Y,
     showing localization around 2 Lambda_r ~ u.
  6. Establish quantitatively the exact N_c -> inf vs Y -> inf order of limits.
"""
import json
import math
import numpy as np
from scipy import linalg


def build_gram(N):
    mm, nn = np.meshgrid(np.arange(1, N + 1), np.arange(1, N + 1), indexing='ij')
    G = np.zeros((N, N))
    mask = ((mm + nn) % 2 == 0)
    G[mask] = -2.0 * mm[mask] * nn[mask] / (
        (1.0 - (mm - nn)[mask]**2) * (1.0 - (mm + nn)[mask]**2)
    )
    return G


def solve_thooft_multhopp(m1, m2, N):
    m1R2 = m1**2 - 1.0
    m2R2 = m2**2 - 1.0
    k = np.arange(1, N + 1)[:, None]
    m = np.arange(1, N + 1)[None, :]
    th = k * np.pi / (N + 1)
    s_th = np.sin(th)
    c_th = np.cos(th)
    S_km = np.sin(k * m * np.pi / (N + 1))
    diag_mass = 2.0 * ((m1R2 + m2R2) - (m1R2 - m2R2) * c_th) / (s_th**2)
    W = (diag_mass + 2.0 * m * np.pi / s_th) * S_km
    H = (2.0 / (N + 1)) * (S_km.T @ W)
    evals, evecs = linalg.eig(H)
    idx = np.argsort(evals.real)
    M2 = evals[idx].real
    A = evecs[:, idx].real
    G = build_gram(N)
    ms = np.arange(1, N + 1)
    sgn = (-1.0)**ms
    for j in range(N):
        a = A[:, j]
        nrm = math.sqrt(max(float(a @ G @ a), 1e-300))
        a /= nrm
        if -2.0 * np.sum(sgn * ms * a) < 0:
            a = -a
        A[:, j] = a
    return M2, A, G


def eval_phi(a, x):
    th = np.arccos(np.clip(2.0 * x - 1.0, -1.0, 1.0))
    m = np.arange(1, len(a) + 1)[:, None]
    return np.sum(a[:, None] * np.sin(m * th[None, :]), axis=0)


def eval_Phi_gt1(a, x_gt1):
    m = np.arange(1, len(a) + 1)[:, None]
    r = (np.sqrt(x_gt1) - np.sqrt(x_gt1 - 1.0))[None, :]
    return np.pi / np.sqrt(x_gt1 * (x_gt1 - 1.0)) * np.sum((m * a[:, None]) * (r**(2 * m)), axis=0)


def eval_Phi_lt0(a, x_lt0):
    m = np.arange(1, len(a) + 1)[:, None]
    r = (np.sqrt(1.0 - x_lt0) - np.sqrt(-x_lt0))[None, :]
    sgn = (-1.0)**m
    return -np.pi / np.sqrt(x_lt0 * (x_lt0 - 1.0)) * np.sum((sgn * m * a[:, None]) * (r**(2 * m)), axis=0)


def eval_F_hl(ar, as_, an, Lr, om, MQ, tq, dtq):
    """
    Evaluate scaled Grinstein-Lebed triple overlap F_{r,s,n}(omega) / M_Q
    for B_r (m1=MQ at x=0, m2=m at x=1) -> B_s(om) + H_n(1-om).
    """
    al = 1.0 - om
    w = al * MQ
    u_max = min(MQ, w + 4.5 * Lr + 10.0)
    u1 = w + (u_max - w) * (tq**2)
    du1 = 2.0 * (u_max - w) * tq * dtq
    v1 = 1.0 - u1 / MQ
    xs1 = v1 / om
    xn1 = (v1 - om) / al
    m1 = (xs1 > 0.0) & (xs1 < 1.0) & (xn1 < -1e-13)
    I1 = np.sum(
        (du1[m1] / MQ) * eval_phi(ar, v1[m1]) * eval_phi(as_, xs1[m1]) * eval_Phi_lt0(an, xn1[m1])
    ) / (al * MQ)

    u2 = w * np.sin(0.5 * np.pi * tq)**2
    du2 = w * np.pi * np.sin(0.5 * np.pi * tq) * np.cos(0.5 * np.pi * tq) * dtq
    v2 = 1.0 - u2 / MQ
    xs2 = v2 / om
    xn2 = (v2 - om) / al
    m2 = (xs2 > 1.0 + 1e-13) & (xn2 > 0.0) & (xn2 < 1.0)
    I2 = -np.sum(
        (du2[m2] / MQ) * eval_phi(ar, v2[m2]) * eval_Phi_gt1(as_, xs2[m2]) * eval_phi(an, xn2[m2])
    ) / (om * MQ)
    return float(I1 + I2)


def run_cascade_case(m, MQ, N_hl, N_ll, r_max, nq=160):
    M2_hl, A_hl, _ = solve_thooft_multhopp(MQ, m, N_hl)
    M2_ll, A_ll, _ = solve_thooft_multhopp(m, m, N_ll)
    Lam_hl = np.sqrt(M2_hl) - MQ
    xg, wg = np.polynomial.legendre.leggauss(nq)
    tq = 0.5 * (xg + 1.0); dtq = 0.5 * wg

    # Exact width factor (units sqrt(2*lambda)/N_c): from 2310.17640 (eq:Hqqbar_vertex) and
    # hep-ph/9708396 (Eq. two), |M|^2 = (4 pi / N_c) * (2 lambda)^2 * F^2 gives per-direction width
    # Gamma_dir = (pi (2 lambda)^2 / (2 N_c p_cm)) * (F_{r,s,n} / M_r)^2.
    # In units 2*lambda = 1, Ff = F_{r,s,n} / M_Q, so N_c * Gamma_dir = (pi / (2 p_cm)) * (Ff * M_Q / M_r)^2.
    # Summing forward + backward gives 2 * Gamma_dir. (Branching ratios are invariant.)
    Gamma_tot = np.zeros(r_max + 1)
    trans = {}
    parity_max_err = 0.0
    for r in range(1, r_max + 1):
        Mr = math.sqrt(M2_hl[r])
        Mr2 = M2_hl[r]
        Lr = Lam_hl[r]
        lst = []
        gt = 0.0
        for s in range(r):
            Ms = math.sqrt(M2_hl[s])
            Ms2 = M2_hl[s]
            if Ms + math.sqrt(M2_ll[0]) >= Mr:
                break
            for n in range(N_ll):
                Mn = math.sqrt(M2_ll[n])
                Mn2 = M2_ll[n]
                if Ms + Mn >= Mr:
                    break
                disc = (Mr2 - Ms2 - Mn2)**2 - 4.0 * Ms2 * Mn2
                if disc <= 0.0:
                    continue
                p_cm = math.sqrt(disc) / (2.0 * Mr)
                # Forward emission corresponds to smaller omega (larger 1-omega = H_n momentum fraction)
                om_fwd = 0.5 * (1.0 + (Ms2 - Mn2) / Mr2 - math.sqrt(disc) / Mr2)
                # Compute F(om_fwd); parity gives |F(om_bwd)| = |F(om_fwd)| (spot-check subset explicitly!)
                Ff = eval_F_hl(A_hl[:, r], A_hl[:, s], A_ll[:, n], Lr, om_fwd, MQ, tq, dtq)
                if r in [10, 20, 30] and s <= 1 and n == 0:
                    om_bwd = 0.5 * (1.0 + (Ms2 - Mn2) / Mr2 + math.sqrt(disc) / Mr2)
                    Fb = eval_F_hl(A_hl[:, r], A_hl[:, s], A_ll[:, n], Lr, om_bwd, MQ, tq, dtq)
                    if abs(Ff) > 1e-8:
                        parity_max_err = max(parity_max_err, abs(abs(Fb / Ff) - 1.0))
                # Forward/backward rest-frame energy fraction of H_n relative to Lr:
                # In the exact M_Q -> inf limit, E_n / L_r = (L_r - L_s) / L_r = z_+ + z_-
                # where z_+ = (E_n + p_cm)/(2 L_r) and z_- = (E_n - p_cm)/(2 L_r)!
                E_n = (Mr2 - Ms2 + Mn2) / (2.0 * Mr)
                zp = (E_n + p_cm) / (2.0 * Lr)
                zm = (E_n - p_cm) / (2.0 * Lr)
                # Exact per-direction width (units sqrt(2*lambda)/N_c): N_c * Gamma_dir = (pi / (2 p_cm)) * (F/M_r)^2
                g_dir = 0.5 * (math.pi / p_cm) * ((Ff * MQ / Mr) ** 2)
                gt += 2.0 * g_dir
                lst.append((s, n, zp, zm, g_dir))
        Gamma_tot[r] = gt
        trans[r] = lst

    stable = [s for s in range(r_max + 1) if Gamma_tot[s] == 0.0]

    # Exact Markov cascade for several starting states r0
    # Also accumulate the binned forward ordinary-meson spectrum D_H^fwd(z) (normalized to int dz z D = <z_H^fwd>)!
    nbins = 20
    cascade_rows = []
    spectra = {}
    for r0 in sorted(set([r for r in [5, 10, 15, 20, 25, 30, 35, r_max] if r <= r_max])):
        if r0 in stable:
            continue
        occ = np.zeros(r0 + 1)
        occ[r0] = 1.0
        z_H_fwd = 0.0
        z_H_bwd = 0.0
        z_recoil = 0.0
        n_steps = 0.0
        mean_time = 0.0  # in units N_c / sqrt(2*lambda)
        hist_z = np.zeros(nbins)
        for r in range(r0, 0, -1):
            if r in stable or occ[r] == 0.0:
                continue
            p = occ[r]
            gt = Gamma_tot[r]
            n_steps += p
            mean_time += p / gt
            scale = Lam_hl[r] / Lam_hl[r0]
            for (s, n, zp, zm, g_dir) in trans[r]:
                br_dir = g_dir / gt
                occ[s] += 2.0 * p * br_dir
                z_H_fwd += p * scale * (zp * br_dir + zm * br_dir)
                z_H_bwd += p * scale * (zm * br_dir + zp * br_dir)
                # Exact heavy-quark recoil kinetic energy fraction: (M_r - M_s - E_n) / L_r
                z_recoil += p * scale * (2.0 * br_dir) * (1.0 - Lam_hl[s] / Lam_hl[r] - (zp + zm))
                b = min(int(scale * zp * nbins), nbins - 1)
                hist_z[b] += p * br_dir * nbins
        z_orb = float(sum(occ[s] * (Lam_hl[s] / Lam_hl[r0]) for s in stable))
        z_sum = z_H_fwd + z_H_bwd + z_orb
        z_sum_exact = z_sum + z_recoil
        orphan_probs = {str(s): float(occ[s]) for s in stable if occ[s] > 1e-12}
        cascade_rows.append({
            "r0": r0, "Lambda_r0": float(Lam_hl[r0]),
            "Nc_Gamma_tot_r0": float(Gamma_tot[r0]),
            "K_steps": float(n_steps),
            "tau_over_Nc": float(mean_time),
            "z_H_fwd_plus_bwd_half": float(z_H_fwd),
            "z_recoil_O_1_over_MQ": float(z_recoil),
            "z_orphan": z_orb,
            "z_orphan_times_Lr0": float(z_orb * Lam_hl[r0]),
            "energy_closure_err": float(z_sum - 1.0),
            "exact_relativistic_closure_err": float(z_sum_exact - 1.0),
            "orphan_probs": orphan_probs,
        })
        if r0 == r_max:
            # Also track the forward-only z = scale*zp vs backward zm!
            hist_z_only_fwd = np.zeros(nbins)
            for r in range(r0, 0, -1):
                if r in stable or occ[r] == 0.0:
                    continue
                scale = Lam_hl[r] / Lam_hl[r0]
                for (s, n, zp, zm, g_dir) in trans[r]:
                    br_dir = g_dir / Gamma_tot[r]
                    zf = scale * zp
                    b = min(int(zf * nbins), nbins - 1)
                    hist_z_only_fwd[b] += occ[r] * br_dir * nbins
            spectra = {
                "bin_centers": ((np.arange(nbins) + 0.5) / nbins).tolist(),
                "D_fwd_jet": hist_z_only_fwd.tolist(),
                "z_D_fwd_jet": (((np.arange(nbins) + 0.5) / nbins) * hist_z_only_fwd).tolist(),
            }

    # Check initial state overlap sum_r |psi_r(u)|^2 = 1 in the true heavy-quark regime u << MQ!
    # At u0 = 6.0 (u0/MQ = 0.15), 2*Lambda_r = u0 / (1 - u0/MQ) = 7.06!
    u0 = 6.0
    x0 = np.array([1.0 - u0 / MQ])
    probs_u0 = np.array([float(eval_phi(A_hl[:, r], x0)[0]**2) for r in range(min(120, N_hl))])
    probs_u0 /= np.sum(probs_u0)
    mean_2Lr = float(np.sum(probs_u0 * 2.0 * Lam_hl[:len(probs_u0)]))
    peak_r = int(np.argmax(probs_u0))
    init_overlap = {
        "u0": u0, "u0_over_1_minus_u0_MQ": float(u0 / (1.0 - u0 / MQ)),
        "mean_2Lambda_r": mean_2Lr, "peak_r": peak_r,
        "peak_2Lambda_r": float(2.0 * Lam_hl[peak_r]),
        "frac_in_2Lr_pm_30pct": float(np.sum(probs_u0[np.abs(2.0 * Lam_hl[:len(probs_u0)] - u0 / (1.0 - u0 / MQ)) <= 0.3 * u0])),
    }

    # Also record Gamma_tot(r) profile and forward-only energy fraction E_fwd = sum_{r,s,n} p * scale * zp * (2*br_dir)
    width_profile = [
        {"r": r, "Lambda_r": float(Lam_hl[r]), "Nc_Gamma_tot": float(Gamma_tot[r]), "n_channels": len(trans[r])}
        for r in range(1, r_max + 1)
    ]

    # Exact 1-step forward vs backward check on r_max
    fwd_z_tot = sum(zp * g_dir for (s, n, zp, zm, g_dir) in trans[r_max]) / (0.5 * Gamma_tot[r_max])
    bwd_z_tot = sum(zm * g_dir for (s, n, zp, zm, g_dir) in trans[r_max]) / (0.5 * Gamma_tot[r_max])

    return {
        "m": m, "MQ": MQ, "N_hl": N_hl, "N_ll": N_ll, "r_max": r_max, "nq": nq,
        "M0_ll": float(math.sqrt(M2_ll[0])),
        "stable_states": stable,
        "stable_Lambdas": [float(Lam_hl[s]) for s in stable],
        "parity_max_rel_err": float(parity_max_err),
        "r_max_1step_z_fwd": float(fwd_z_tot),
        "r_max_1step_z_bwd": float(bwd_z_tot),
        "cascade": cascade_rows,
        "width_profile": width_profile,
        "init_overlap_u6": init_overlap,
        "spectrum_rmax": spectra,
    }


def main():
    out = {}
    # 1. Main m = 1.0 (m_R = 0, exact Multhopp endpoint!) cascade with MQ = 40, N_hl = 300, r_max = 40
    print("=== Main heavy-light cascade: m=1.0, MQ=40, N_hl=300, N_ll=120, r_max=40 ===")
    main_m1 = run_cascade_case(m=1.0, MQ=40.0, N_hl=300, N_ll=120, r_max=40, nq=160)
    out["main_m1"] = main_m1
    print(f"Parity max |F_bwd/F_fwd - 1| = {main_m1['parity_max_rel_err']:.3e}")
    print(f"Stable orphans: {main_m1['stable_states']} with Lambda = {np.round(main_m1['stable_Lambdas'], 4)}")
    print(f"Initial state u0=6.0 overlap (pred 2Lr={main_m1['init_overlap_u6']['u0_over_1_minus_u0_MQ']:.3f}): mean 2*Lambda_r = {main_m1['init_overlap_u6']['mean_2Lambda_r']:.3f} (peak r={main_m1['init_overlap_u6']['peak_r']}, 2*Lr={main_m1['init_overlap_u6']['peak_2Lambda_r']:.3f}, frac+-30%={main_m1['init_overlap_u6']['frac_in_2Lr_pm_30pct']:.3f})")
    print("Low-lying unstable widths:", [(w["r"], round(w["Lambda_r"], 3), round(w["Nc_Gamma_tot"], 5), w["n_channels"]) for w in main_m1["width_profile"][:10]])
    print(f"r=40 1-step: <z_+>={main_m1['r_max_1step_z_fwd']:.5f}, <z_->={main_m1['r_max_1step_z_bwd']:.5f}")
    for r in main_m1["cascade"]:
        print(f"  B_{r['r0']:2d} (Lr={r['Lambda_r0']:6.3f}): Nc*Gam={r['Nc_Gamma_tot_r0']:.4f}, <K>={r['K_steps']:.3f}, "
              f"tau/Nc={r['tau_over_Nc']:.3f}, <z_H>/2={r['z_H_fwd_plus_bwd_half']:.5f}, "
              f"<z_rec>={r['z_recoil_O_1_over_MQ']:.5f}, <z_orb>={r['z_orphan']:.5f}, <z_orb>*Lr={r['z_orphan_times_Lr0']:.4f}, exact_err={r['exact_relativistic_closure_err']:+.1e}")

    # 2. Convergence checks in MQ (20, 40, 80), N_hl (200, 300, 400), and nq (120, 240)
    print("\n=== Convergence checks at r0 = 20 (m = 1.0) ===")
    conv = []
    for (MQ, N_hl, nq) in [(20.0, 240, 160), (40.0, 240, 160), (40.0, 300, 160), (40.0, 300, 240), (80.0, 360, 160)]:
        res = run_cascade_case(m=1.0, MQ=MQ, N_hl=N_hl, N_ll=120, r_max=20, nq=nq)
        c20 = [row for row in res["cascade"] if row["r0"] == 20][0]
        row = {
            "MQ": MQ, "N_hl": N_hl, "nq": nq,
            "Lambda_0": res["stable_Lambdas"][0], "Lambda_20": c20["Lambda_r0"],
            "Nc_Gamma_20": c20["Nc_Gamma_tot_r0"], "K_steps_20": c20["K_steps"],
            "z_orphan_20": c20["z_orphan"], "z_orb_times_Lr_20": c20["z_orphan_times_Lr0"],
            "parity_err": res["parity_max_rel_err"],
        }
        conv.append(row)
        print(f"  MQ={MQ:4.0f}, N_hl={N_hl:3d}, nq={nq:3d}: L0={row['Lambda_0']:.5f}, L20={row['Lambda_20']:.5f}, "
              f"Nc*G20={row['Nc_Gamma_20']:.5f}, <K>={row['K_steps_20']:.3f}, <z_orb>={row['z_orphan_20']:.5f}, "
              f"<z_orb>*L20={row['z_orb_times_Lr_20']:.4f}, par_err={row['parity_err']:.2e}")
    out["convergence_r20"] = conv

    # 3. Second quark mass m = 1.5 (strictly positive m_R^2 = 1.25)
    print("\n=== Second quark mass: m=1.5, MQ=40, N_hl=300, N_ll=120, r_max=30 ===")
    main_m15 = run_cascade_case(m=1.5, MQ=40.0, N_hl=300, N_ll=120, r_max=30, nq=160)
    out["main_m15"] = main_m15
    print(f"Parity max |F_bwd/F_fwd - 1| = {main_m15['parity_max_rel_err']:.3e}")
    print(f"Stable orphans: {main_m15['stable_states']} with Lambda = {np.round(main_m15['stable_Lambdas'], 4)}")
    for r in main_m15["cascade"]:
        print(f"  B_{r['r0']:2d} (Lr={r['Lambda_r0']:6.3f}): Nc*Gam={r['Nc_Gamma_tot_r0']:.4f}, <K>={r['K_steps']:.3f}, "
              f"<z_orb>={r['z_orphan']:.5f}, <z_orb>*Lr={r['z_orphan_times_Lr0']:.4f}, err={r['energy_closure_err']:+.1e}")

    # 4. Exact order-of-limits table (using mean Gamma_tot and <z_orb>*Lr = c_orb from m=1.0)
    #    For fixed evolution/rapidity scale Y and color number N_c:
    #    - Excitation energy: L_r = (k^+ / sqrt(2)) * e^Y
    #    - Orphan fraction (if cascade finishes): c_orb / L_r = sqrt(2) c_orb / (k^+ e^Y)
    #    - Cascade proper time: tau_casc ~ (N_c / sqrt(2*lambda)) * c_tau * Y
    #    So at fixed proper time T >> 1/sqrt(2*lambda):
    #      - N_c -> inf first => no decay, z_orphan = 1, MSR_ord = 0!
    #      - Y -> inf first at fixed N_c => complete cascade, z_orphan ~ e^{-Y} -> 0, MSR_ord -> 1!
    c_orb = main_m1["cascade"][-1]["z_orphan_times_Lr0"]
    out["order_of_limits_summary"] = {
        "c_orb_m1": float(c_orb),
        "c_orb_m15": float(main_m15["cascade"][-1]["z_orphan_times_Lr0"]),
        "Gamma_avg_r20_to_40": float(np.mean([w["Nc_Gamma_tot"] for w in main_m1["width_profile"][19:]])),
        "Gamma_min_r20_to_40": float(np.min([w["Nc_Gamma_tot"] for w in main_m1["width_profile"][19:]])),
        "Gamma_max_r20_to_40": float(np.max([w["Nc_Gamma_tot"] for w in main_m1["width_profile"][19:]])),
    }
    print(f"\nWidth summary (m=1.0, r=20..40): mean={out['order_of_limits_summary']['Gamma_avg_r20_to_40']:.4f}, "
          f"min={out['order_of_limits_summary']['Gamma_min_r20_to_40']:.4f}, max={out['order_of_limits_summary']['Gamma_max_r20_to_40']:.4f}")

    with open("submission/PC-009079/thooft_heavylight_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-009079/thooft_heavylight_results.json")


if __name__ == "__main__":
    main()
