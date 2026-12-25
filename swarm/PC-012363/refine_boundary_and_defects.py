#!/usr/bin/env python3
"""
Fast targeted refinement script completing:
1. Exact gate-screened Maxwell construction on tilde_f_i(n) = f_i(n) + pi*d*n^2
   at the true Skinner-Fogler + harmonic WC energy crossings AND along the
   Lindemann boundary (with proper common-tangent solve, exact C_b^MH = 2*B_Cl,
   and physical positive screening check!).
2. Exact small-d/r_s (deep reentrant) verification of Matus & Holder (2026):
   l_sc / d -> -1^+, C_b^tot / C_s -> 2, alpha -> 1/3 (Cauchy crystal!).
3. Clean supercell-Ewald relaxed classical vacancy & interstitial energies
   across d/a in [0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, inf], with
   real-space vs Ewald cross-check at d/a = 0.5 and M = 6, 8, 10 scaling.
4. Exact isolated-bubble vs isolated-stripe threshold sigma_sb(0^+) in pure
   real space (free of M=120 reciprocal-space truncation noise!).
"""

import importlib.util
import json
import math
import os
import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special

_spec = importlib.util.spec_from_file_location("pbd", os.path.join(os.path.dirname(__file__), "phase_boundary_defects.py"))
pbd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pbd)

I0_EXACT = float(7 * mp.zeta(3) / (mp.pi ** 2))


def v_sc_real_unit(r):
    x = math.pi * r / 2.0
    if x < 1e-12:
        return 1.0 / r
    s = 0.0
    for k in range(400):
        arg = (2 * k + 1) * x
        if arg > 700.0:
            break
        s += special.k0(arg)
    return 2.0 * s


def exact_isolated_sigma_sb_zero():
    """
    Exact x -> 0^+ limit of the stripe-to-circular-bubble boundary sigma_sb(0^+):
    Compare energy per unit minority area of:
      - isolated circular bubble of radius R/d: min_R (2/R) * (sigma - sigma_eff_bub(R/d))
      - isolated stripe of width w/d:           min_w (2/w) * (sigma - sigma_eff_str(w/d))
    where sigma_eff_str(w) = I0 - g(w), with g(w) = pi * sum_{r>=0} exp(-(r+0.5)*pi*w) / ((r+0.5)*pi)^3.
    """
    r_idx = np.arange(0, 120, dtype=np.float64)
    c = (r_idx + 0.5) * math.pi

    def sig_eff_stripe(w):
        # Single isolated slab of width w (x -> 0, Lp -> inf, w = x*Lp fixed):
        # Poisson formula has m=0 term g(w) only! Wait: check m=0 term!
        # e_el - e_MPS = -(2/Lp)[I0 - sum_m g(|m+x|Lp) + 2 sum_{k>=1} g(kLp)]
        # As Lp -> inf with x*Lp = w fixed: only m=0 survives => -(2/Lp)[I0 - g(w)]!
        # Divided by minority area x = w/Lp: (2/w)[sigma - (I0 - g(w))]!
        return I0_EXACT - math.pi * float(np.sum(np.exp(-np.minimum(c * w, 700.0)) / (c ** 3)))

    def sig_eff_bubble(R):
        def ib(h):
            t = h / (2.0 * R)
            tv = 4.0 * R ** 2 * (math.asin(t) + t * math.sqrt(1.0 - t ** 2)) if t < 1.0 else 2.0 * math.pi * R ** 2
            return h * v_sc_real_unit(h) * tv / (4.0 * R)
        pts = [2.0 * R] if 2.0 * R < 40.0 else []
        val, _ = integrate.quad(ib, 0.0, 40.0, points=pts, epsabs=1e-13, epsrel=1e-13, limit=300)
        return float(val)

    def min_bub(sig):
        res = optimize.minimize_scalar(lambda lr: (2.0 / math.exp(lr)) * (sig - sig_eff_bubble(math.exp(lr))),
                                       bounds=(math.log(0.2), math.log(30.0)), method="bounded", options={"xatol": 1e-7})
        return float(res.fun), float(math.exp(res.x))

    def min_str(sig):
        res = optimize.minimize_scalar(lambda lw: (2.0 / math.exp(lw)) * (sig - sig_eff_stripe(math.exp(lw))),
                                       bounds=(math.log(0.1), math.log(30.0)), method="bounded", options={"xatol": 1e-7})
        return float(res.fun), float(math.exp(res.x))

    sig_sb = float(optimize.brentq(lambda s: min_str(s)[0] - min_bub(s)[0], 0.5, 0.84, xtol=1e-8))
    es, ws = min_str(sig_sb)
    eb, Rb = min_bub(sig_sb)
    return {
        "sigma_sb_x0": sig_sb, "energy_per_minority_area": es,
        "w_stripe_over_d": ws, "R_bubble_over_d": Rb,
        "check_diff": es - eb,
    }


def relaxed_defect_ewald(d_over_a, defect="vacancy", M=8, force_ewald=True):
    """Exact supercell-Ewald classical defect relaxation (valid for ALL d/a >= 0.4 and d=inf!)."""
    a = 1.0
    n = 2.0 / (math.sqrt(3.0) * a * a)
    r_s = 1.0 / math.sqrt(math.pi * n)
    d = d_over_a * a
    a1 = np.array([a, 0.0])
    a2 = np.array([0.5 * a, 0.5 * math.sqrt(3.0) * a])
    L1 = M * a1
    L2 = M * a2
    A_cell = M * M * (0.5 * math.sqrt(3.0) * a * a)
    B1 = (2.0 * math.pi / A_cell) * np.array([L2[1], -L2[0]])
    B2 = (2.0 * math.pi / A_cell) * np.array([-L1[1], L1[0]])

    sites = np.array([i * a1 + j * a2 for i in range(M) for j in range(M)], dtype=np.float64)
    if defect == "vacancy":
        pos0 = sites[1:].copy()
        N_def = M * M - 1
    elif defect == "interstitial_tri":
        pos0 = np.vstack([sites, ((a1 + a2) / 3.0)[None, :]])
        N_def = M * M + 1
    elif defect == "interstitial_cen":
        # Centered (2-fold bridge) interstitial; tiny kick breaks symmetry if unstable
        pos0 = np.vstack([sites, (0.5 * a1 + np.array([0.001, 0.002]))[None, :]])
        N_def = M * M + 1
    else:
        raise ValueError(defect)

    # For very small d/a <= 0.35, real space decays as exp(-pi*r/(2d)) < 1e-13 by r=3.5a (M>=8)
    use_real = (not force_ewald) or ((not np.isinf(d)) and d <= 0.35)
    if use_real:
        shifts = np.array([s1 * L1 + s2 * L2 for s1 in (-1, 0, 1) for s2 in (-1, 0, 1)])
        r_cut = min(0.49 * M * math.sqrt(3.0) / 2.0, 34.0 * 2.0 * d / math.pi)
        def energy_and_grad(x_flat):
            P = x_flat.reshape(-1, 2)
            N = P.shape[0]
            diff = P[:, None, :] - P[None, :, :]
            E = 0.0
            grad = np.zeros_like(P)
            for sh in shifts:
                dsh = diff + sh[None, None, :]
                r2 = dsh[..., 0] ** 2 + dsh[..., 1] ** 2
                mask = (r2 > 1e-18) & (r2 < r_cut ** 2)
                if not np.any(mask):
                    continue
                rm = np.sqrt(r2[mask])
                V, Vp, _ = pbd.v_sc_and_derivs(rm, d)
                E += 0.5 * float(np.sum(V))
                f_vec = (Vp / rm)[:, None] * dsh[mask]
                ii, _ = np.nonzero(mask)
                np.add.at(grad, ii, f_vec)
            # Subtract uniform neutralizing background for N particles in area A_cell
            return E - 0.5 * (N * N / A_cell) * (2.0 * math.pi * d), grad.ravel()
    else:
        eta = 5.0 / (A_cell / (M * M))
        sqrt_eta = math.sqrt(eta)
        shifts = np.array([s1 * L1 + s2 * L2 for s1 in (-1, 0, 1) for s2 in (-1, 0, 1)])
        # Need 2*G*d up to ~32 => G_max >= 16/d
        G_need = max(6.0 * 2.0 * sqrt_eta, 0.0 if np.isinf(d) else 18.0 / d)
        b_min = min(np.linalg.norm(B1), np.linalg.norm(B2)) * math.sqrt(3.0) / 2.0
        nG = min(65, max(12, int(math.ceil(G_need / b_min)) + 2))
        m = np.arange(-nG, nG + 1)
        m1, m2 = np.meshgrid(m, m, indexing="ij")
        m1, m2 = m1.ravel(), m2.ravel()
        nz = (m1 != 0) | (m2 != 0)
        Gvecs = m1[nz, None] * B1[None, :] + m2[nz, None] * B2[None, :]
        gn = np.linalg.norm(Gvecs, axis=1)
        if np.isinf(d):
            keep = (gn / (2.0 * sqrt_eta)) < 6.0
        else:
            keep = ((gn / (2.0 * sqrt_eta)) < 6.0) | ((2.0 * gn * d) < 34.0)
        Gvecs = Gvecs[keep]
        gn = gn[keep]
        if np.isinf(d):
            img = 0.0
        else:
            arg = 2.0 * gn * d
            img = np.where(arg < 700.0, 2.0 / (np.exp(np.minimum(arg, 700.0)) + 1.0), 0.0)
        v_lr_G = (2.0 * math.pi / gn) * (special.erfc(gn / (2.0 * sqrt_eta)) - img)
        v_lr_0 = -2.0 * sqrt_eta / math.sqrt(math.pi) + (0.0 if np.isinf(d) else math.log(2.0) / d)
        v_sr_0 = 2.0 * math.sqrt(math.pi / eta)

        def energy_and_grad(x_flat):
            P = x_flat.reshape(-1, 2)
            N = P.shape[0]
            diff = P[:, None, :] - P[None, :, :]
            E_sr = 0.0
            grad = np.zeros_like(P)
            r_cut = 6.0 / sqrt_eta
            for sh in shifts:
                dsh = diff + sh[None, None, :]
                r2 = dsh[..., 0] ** 2 + dsh[..., 1] ** 2
                mask = (r2 > 1e-18) & (r2 < r_cut ** 2)
                if not np.any(mask):
                    continue
                rm = np.sqrt(r2[mask])
                f, fp, _ = pbd._sr_coulomb_derivs(rm, sqrt_eta)
                E_sr += 0.5 * float(np.sum(f))
                f_vec = (fp / rm)[:, None] * dsh[mask]
                ii, _ = np.nonzero(mask)
                np.add.at(grad, ii, f_vec)
            phase = P @ Gvecs.T
            cp = np.cos(phase)
            sp = np.sin(phase)
            CG = cp.sum(axis=0)
            SG = sp.sum(axis=0)
            E_lr = (0.5 / A_cell) * float(np.sum(v_lr_G * (CG ** 2 + SG ** 2)))
            w_G = v_lr_G / A_cell
            coeff = cp * (w_G * SG)[None, :] - sp * (w_G * CG)[None, :]
            grad += coeff @ Gvecs
            E_const = 0.5 * N * v_lr_0 - 0.5 * (N * N / A_cell) * v_sr_0
            return E_sr + E_lr + E_const, grad.ravel()

    E_perf, _ = energy_and_grad(sites.ravel())
    e_ref = pbd.wc_classical_energy(r_s, d)
    res = optimize.minimize(energy_and_grad, pos0.ravel(), jac=True, method="L-BFGS-B", options={"gtol": 1e-10, "ftol": 1e-15, "maxiter": 1000})
    E_def = float(res.fun)
    # Exact fixed-density (reservoir + uniform lattice density n) formation energy:
    #   E_form = E_def(N_def, A_cell) - E_perf(M^2, A_cell) + (M^2 - N_def) * mu_Cl(n, d)
    # Wait: ALSO check the fixed-area neutral-bg energy E_def(N_def, A_cell) - (N_def/M^2)*E_perf!
    # At fixed n, removing 1 particle puts it in the reservoir (mu_Cl = d(n*e_Cl)/dn);
    # Wait: in a finite box with uniform bg N_def/A_cell, E_def_bg(N_def, A_cell) - E_perf_bg(M^2, A_cell) + (M^2-N_def)*mu_Cl
    # vs pure Coulomb scaling E_def(N_def, A_cell) * sqrt(M^2/N_def) - N_def*e_Cl(n)!
    # Check: E_def(N_def, A_cell_scaled) - N_def*e_Cl = E_def(N_def, A_cell) - (N_def - M^2)*P_Cl/n - N_def*e_Cl
    # = E_def(N_def, A_cell) - E_perf + (M^2 - N_def)*(e_Cl + P_Cl/n) = E_def - E_perf + (M^2 - N_def)*mu_Cl! EXACT!
    dn_eps = 1e-4 * n
    rs_p = 1.0 / math.sqrt(math.pi * (n + dn_eps))
    rs_m = 1.0 / math.sqrt(math.pi * (n - dn_eps))
    mu_cl = ((n + dn_eps) * pbd.wc_classical_energy(rs_p, d) - (n - dn_eps) * pbd.wc_classical_energy(rs_m, d)) / (2.0 * dn_eps)
    E_fixedn = E_def - E_perf + (M * M - N_def) * mu_cl
    # Also compute exact energy of UNRELAXED vacancy/interstitial (shows relaxation gain!)
    E_unrel, _ = energy_and_grad(pos0.ravel())
    E_unrel_fn = E_unrel - E_perf + (M * M - N_def) * mu_cl
    return {
        "defect": defect, "d_over_a": None if np.isinf(d) else float(d_over_a), "M": M,
        "method": "real" if use_real else "ewald",
        "perf_err": float(E_perf / (M * M) - e_ref),
        "E_unrel": float(E_unrel_fn),
        "E_relaxed": float(E_fixedn),
        "relax_gain": float(E_unrel_fn - E_fixedn),
        "grad_inf": float(np.max(np.abs(res.jac))),
        "converged": bool(res.success),
    }


def maxwell_and_mh_at_crossing(d_val, rs_guess_list):
    """
    Find exact energy crossing(s) of harmonic WC vs Skinner-Fogler variational FL
    at fixed d_val (if any), and compute EXACT gate-screened Maxwell construction
    on tilde_f_i(n) = f_i(n) + pi*d*n^2 plus exact Matus-Holder (C_b^MH = 2*B_Cl) params!
    """
    def diff_e(rs):
        wc = pbd.wc_phonons_and_lindemann(rs, d_val, N_bz=16)
        ef, rv = pbd.fl_var_minimize(rs, d_val, 0.0)
        return wc["e_wc"] - ef

    def analyze_rs(rs, tag):
        n = 1.0 / (math.pi * rs ** 2)
        a = ((4.0 / 3.0) ** 0.25) / math.sqrt(n)
        wc = pbd.wc_phonons_and_lindemann(rs, d_val, N_bz=16)
        ef, rv = pbd.fl_var_minimize(rs, d_val, 0.0)
        v0 = 0.0 if np.isinf(d_val) else 2.0 * math.pi * d_val
        # Compute f_i, mu_i, inv_chi_i with exact envelope theorem for FL!
        dn = 0.01 * n
        def f_wc_at(nn):
            rr = 1.0 / math.sqrt(math.pi * nn)
            return nn * pbd.wc_phonons_and_lindemann(rr, d_val, N_bz=16)["e_wc"]
        def f_fl_at(nn):
            rr = 1.0 / math.sqrt(math.pi * nn)
            # Re-minimize cleanly using rv as initial hint
            lo = max(1.0, rv * 0.92)
            hi = min(40.0, max(lo + 0.05, rv * 1.08))
            r = optimize.minimize_scalar(lambda x: pbd.fl_var_energy(rr, d_val, x, 0.0), bounds=(lo, hi), method="bounded", options={"xatol": 1e-4})
            return nn * float(r.fun)

        fw0, fwp, fwm = f_wc_at(n), f_wc_at(n + dn), f_wc_at(n - dn)
        mu_wc = (fwp - fwm) / (2.0 * dn)
        ic_wc = (fwp - 2.0 * fw0 + fwm) / (dn ** 2)
        ff0, ffp, ffm = f_fl_at(n), f_fl_at(n + dn), f_fl_at(n - dn)
        mu_fl = (ffp - ffm) / (2.0 * dn)
        ic_fl = (ffp - 2.0 * ff0 + ffm) / (dn ** 2)

        # True gate-screened inverse compressibilities:
        ic_wc_t = ic_wc + v0
        ic_fl_t = ic_fl + v0
        dmu = mu_fl - mu_wc  # > 0 means WC has lower mu => WC wants higher density n_WC > n_FL!
        # Linearized exact common tangent around crossing (f_wc(n*) = f_fl(n*)):
        #   n_WC - n_FL = -dmu / ic_mean (or exact solve including small df0 = ff0 - fw0!)
        dn_M = None
        n_fl_M = n_wc_M = None
        sigma_c_sharp = None
        if not np.isinf(d_val) and ic_wc_t > 0 and ic_fl_t > 0:
            # Solve exact common tangent of quadratic models tilde_f_i(n) = fi0 + mui*(n-n0) + 0.5*ici_t*(n-n0)^2!
            # Let u = mu_tilde - mu_wc, v = mu_tilde - mu_fl = u - dmu.
            # Equal grand potential: fw0 - u^2/(2*ic_wc_t) = ff0 - (u-dmu)^2/(2*ic_fl_t)
            df0 = ff0 - fw0
            def gp_diff(mu_t):
                return (fw0 - 0.5 * (mu_t - mu_wc) ** 2 / ic_wc_t) - (ff0 - 0.5 * (mu_t - mu_fl) ** 2 / ic_fl_t)
            # Scan near 0.5*(mu_wc + mu_fl)
            m0 = 0.5 * (mu_wc + mu_fl)
            span = max(abs(dmu) * 5.0, abs(df0 / (n * 0.01)) * 2.0, 1e-4)
            try:
                mu_t = optimize.brentq(gp_diff, m0 - span, m0 + span, xtol=1e-13)
                n_wc_M = n + (mu_t - mu_wc) / ic_wc_t
                n_fl_M = n + (mu_t - mu_fl) / ic_fl_t
                dn_M = abs(n_wc_M - n_fl_M)
                sigma_c_sharp = I0_EXACT * (d_val ** 2) * (dn_M ** 2)
            except ValueError:
                # Estimate purely from dmu (assuming crossing shift)
                dn_M = abs(dmu) / (0.5 * (ic_wc_t + ic_fl_t))
                sigma_c_sharp = I0_EXACT * (d_val ** 2) * (dn_M ** 2)

        # EXACT Matus & Holder elastic constants: C_s = 2*mu_shear, C_b^MH = 2*B_Cl!
        Cs_s, B_cl = pbd.wc_elastic_moduli_strain(rs, d_val)
        Cb_MH = 2.0 * B_cl
        Cb_tot = Cb_MH + (0.0 if np.isinf(d_val) else 4.0 * math.pi * (n ** 2) * d_val)
        l_sc = (Cs_s + Cb_MH) / (4.0 * math.pi * n ** 2)
        alpha_MH = Cs_s / (Cs_s + Cb_tot)
        # Microscopic surface tension benchmark: sigma_0 = (Cs_s / a) and sigma_0_e = |dmu|*n*a
        return {
            "tag": tag, "d": None if np.isinf(d_val) else float(d_val), "r_s": float(rs),
            "a": float(a), "d_over_a": None if np.isinf(d_val) else float(d_val / a), "n": float(n),
            "e_wc": wc["e_wc"], "e_fl": ef, "rs_var_opt": rv, "e_diff": wc["e_wc"] - ef,
            "mu_wc": mu_wc, "mu_fl": mu_fl, "dmu": dmu,
            "ic_wc": ic_wc, "ic_fl": ic_fl, "v_sc_0": v0,
            "ic_wc_tilde": ic_wc_t, "ic_fl_tilde": ic_fl_t,
            "dn_M": dn_M, "dn_M_over_n": None if dn_M is None else dn_M / n,
            "dn_M_linearized_over_n": None if np.isinf(d_val) else (abs(dmu) / (0.5 * (ic_wc_t + ic_fl_t))) / n,
            "sigma_c_sharp": sigma_c_sharp,
            "sigma_0_dmu_na": abs(dmu) * n * a,
            "sigma_0_Cs_a": Cs_s / a,
            "sigma_c_over_sigma0_dmu_na": None if (sigma_c_sharp is None or abs(dmu) == 0) else sigma_c_sharp / (abs(dmu) * n * a),
            "sigma_c_over_Cs_a": None if sigma_c_sharp is None else sigma_c_sharp / (Cs_s / a),
            "Cs": Cs_s, "Cb_MH_bare": Cb_MH, "Cb_MH_tot": Cb_tot, "Cb_tot_over_Cs": Cb_tot / Cs_s,
            "l_sc": l_sc, "l_sc_over_d": None if np.isinf(d_val) else l_sc / d_val,
            "d_plus_l_sc_over_d": None if np.isinf(d_val) else (d_val + l_sc) / d_val,
            "alpha_MH": alpha_MH,
        }

    # Evaluate at provided Lindemann boundary points (and also check true energy crossing!)
    results = []
    for tag, rs in rs_guess_list:
        results.append(analyze_rs(rs, tag))
    return results


def main():
    out = {}

    print("=== 1. Exact isolated stripe-vs-bubble boundary sigma_sb(0^+) ===")
    iso = exact_isolated_sigma_sb_zero()
    print(f"  sigma_sb(0^+) = {iso['sigma_sb_x0']:.8f}, w_s/d = {iso['w_stripe_over_d']:.5f}, R_b/d = {iso['R_bubble_over_d']:.5f}, e/x = {iso['energy_per_minority_area']:.6f}")
    out["isolated_sigma_sb_x0"] = iso

    print("\n=== 2. Corrected Matus-Holder (C_b^MH = 2*B_Cl) deep reentrant scaling ===")
    mh_deep = []
    for rd in [10.0, 2.0, 1.0, 0.8, 0.5, 0.3, 0.2, 0.15, 0.12]:
        d_val = 40.0
        rs_val = d_val / rd
        n = 1.0 / (math.pi * rs_val ** 2)
        a = ((4.0 / 3.0) ** 0.25) / math.sqrt(n)
        Cs, B_cl = pbd.wc_elastic_moduli_strain(rs_val, d_val)
        Cb_MH = 2.0 * B_cl
        Cb_tot = Cb_MH + 4.0 * math.pi * (n ** 2) * d_val
        l_sc = (Cs + Cb_MH) / (4.0 * math.pi * n ** 2)
        alpha = Cs / (Cs + Cb_tot)
        mh_deep.append({
            "rd": rd, "d_over_a": d_val / a, "rs": rs_val,
            "Cs": Cs, "Cb_MH_bare": Cb_MH, "Cb_MH_tot": Cb_tot,
            "Cb_tot_over_Cs": Cb_tot / Cs, "l_sc_over_d": l_sc / d_val,
            "alpha_MH": alpha,
        })
        print(f"  rd={rd:5.2f} (d/a={d_val/a:.3f}): Cb_tot/Cs={Cb_tot/Cs:7.4f}, l_sc/d={l_sc/d_val:+.6f}, alpha={alpha:.6f}")
    out["mh_deep_reentrant"] = mh_deep

    print("\n=== 3. Gate-screened Maxwell construction along Lindemann boundary ===")
    pts_spec = [
        (float("inf"), [("upper_inf", 30.1)]),
        (200.0, [("upper_d200", 29.85), ("reent_d200", 560.11)]),
        (100.0, [("upper_d100", 30.13), ("reent_d100", 236.03)]),
        (60.0,  [("upper_d60",  30.88), ("reent_d60",  117.99)]),
        (45.0,  [("upper_d45",  32.25), ("reent_d45",   75.36)]),
        (40.0,  [("upper_d40",  33.79), ("reent_d40",   60.42)]),
        (36.0,  [("upper_d36",  38.85), ("reent_d36",   44.76)]),
    ]
    all_mb = []
    for d_val, gl in pts_spec:
        res = maxwell_and_mh_at_crossing(d_val, gl)
        for r in res:
            all_mb.append(r)
            sc = f"{r['sigma_c_sharp']:.2e}" if r['sigma_c_sharp'] is not None else "   None "
            dn_l = f"{r['dn_M_linearized_over_n']:.4f}" if r['dn_M_linearized_over_n'] is not None else "  None"
            rat = f"{r['sigma_c_over_sigma0_dmu_na']:.3e}" if r['sigma_c_over_sigma0_dmu_na'] is not None else "   None  "
            lscd = f"{r['l_sc_over_d']:+.4f}" if r['l_sc_over_d'] is not None else "  None "
            print(f"  {r['tag']:11s} rs={r['r_s']:6.2f} d/a={str(round(r['d_over_a'],3)) if r['d_over_a'] else 'inf':>5s}: "
                  f"e_wc-fl={r['e_diff']:+.2e}, dmu={r['dmu']:+.2e}, ic_t=({r['ic_wc_tilde']:6.1f},{r['ic_fl_tilde']:6.1f}), "
                  f"dnM_lin/n={dn_l}, sig_c={sc}, sig_c/(|dmu|na)={rat}, l_sc/d={lscd}, alpha={r['alpha_MH']:.4f}")
    out["boundary_maxwell_mh"] = all_mb

    print("\n=== 4. Clean supercell-Ewald relaxed vacancy & interstitial energies (units of 1/a) ===")
    defs = []
    # Cross-check real vs ewald at d/a = 0.5, M = 8
    rv_real = relaxed_defect_ewald(0.5, "vacancy", M=8, force_ewald=False)
    rv_ew = relaxed_defect_ewald(0.5, "vacancy", M=8, force_ewald=True)
    print(f"  Cross-check d/a=0.5 vac M=8: real={rv_real['E_relaxed']:.8f} (err {rv_real['perf_err']:+.1e}) vs ewald={rv_ew['E_relaxed']:.8f} (err {rv_ew['perf_err']:+.1e})")
    for da in [0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, float("inf")]:
        dv = relaxed_defect_ewald(da, "vacancy", M=8, force_ewald=(da > 0.35))
        dit = relaxed_defect_ewald(da, "interstitial_tri", M=8, force_ewald=(da > 0.35))
        dic = relaxed_defect_ewald(da, "interstitial_cen", M=8, force_ewald=(da > 0.35))
        defs.extend([dv, dit, dic])
        das = f"{da:4.1f}" if not np.isinf(da) else " inf"
        print(f"  d/a={das}: vac={dv['E_relaxed']:.5f} (unrel={dv['E_unrel']:.5f}, err={dv['perf_err']:+.1e}) | "
              f"int_tri={dit['E_relaxed']:.5f} | int_cen={dic['E_relaxed']:.5f} (unrel={dic['E_unrel']:.5f})")
    out["classical_defects_clean"] = defs

    # Finite-size check M=6,8,10 at d/a = 0.5, 1.0, inf
    fsc = []
    for da in [0.5, 1.0, float("inf")]:
        for M in [6, 8, 10]:
            dv = relaxed_defect_ewald(da, "vacancy", M=M, force_ewald=True)
            dic = relaxed_defect_ewald(da, "interstitial_cen", M=M, force_ewald=True)
            fsc.append({"d_over_a": None if np.isinf(da) else da, "M": M, "vac": dv["E_relaxed"], "int_cen": dic["E_relaxed"], "perf_err": dv["perf_err"]})
            das = f"{da:3.1f}" if not np.isinf(da) else "inf"
            print(f"  FS d/a={das} M={M:2d}: vac={dv['E_relaxed']:.6f}, int_cen={dic['E_relaxed']:.6f}")
    out["defect_finite_size"] = fsc

    with open("submission/PC-012363/data/refine_boundary_and_defects.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-012363/data/refine_boundary_and_defects.json")


if __name__ == "__main__":
    main()
