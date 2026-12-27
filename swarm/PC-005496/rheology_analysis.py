"""Rheological analysis & constitutive-model comparison for Fluid 1 (2.8 MDa PIB)
and Fluid 2 (1.27 MDa PIB) digitized from arXiv:2607.10973v3.

Tests:
1. Exact analytical zero-shear first-moment ratios for continuous Zimm Eq. (D1),
   discrete theta-Zimm, and discrete Rouse spectra, alongside an explicit unconstrained
   2-mode linear counterexample showing that general linear superposition can yield
   lambda_z / lambda_{N1,0} ~ 10.
2. Hu et al. (2026) 2-mode fit vs M-mode Prony/Zimm spectra on G', G'' (SAOS).
3. Steady simple shear: Oldroyd-B, FENE-CR, mFENE-CR, FENE-P, Giesekus, and 2-mode / M-mode
   mFENE-CR / FENE-P / Giesekus on eta(gdot) and Psi_1(gdot).
4. Steady uniaxial extension (CaBER): eta_ext(epsdot) for all models.
"""
import csv
import json
import math
import os
import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.special import zeta

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def load_csv(name):
    with open(os.path.join(DATA_DIR, name)) as f:
        rows = list(csv.DictReader(f))
    return (
        np.array([float(r["x"]) for r in rows]),
        np.array([float(r["y"]) for r in rows]),
        np.array([float(r.get("y_err", 0.0)) for r in rows]),
    )


# ------------------------------------------------------------------------------
# Exact steady viscometric & extensional functions
# ------------------------------------------------------------------------------
def carreau_eta(gdot, eta0, eta_inf, lam_ca, n):
    return eta_inf + (eta0 - eta_inf) * (1.0 + (lam_ca * gdot) ** 2) ** (0.5 * (n - 1.0))


def fene_cr_shear(gdot, eta_p, lam, L):
    """Exact steady simple shear for FENE-CR (Chilcott & Rallison 1988; F = 1/(1 - trA/L^2))."""
    # Using exact convention of Mahapatra et al. (2025) / Hu et al. (2026):
    # F(A) = (L^2 - 3) / (L^2 - trA).
    # In steady shear: A_yy = A_zz = 1, A_xy = Wi/F, A_xx = 1 + 2 Wi^2 / F^2.
    # Thus trA - 3 = 2 Wi^2 / F^2, and F = (L^2 - 3) / (L^2 - 3 - 2 Wi^2 / F^2)
    # => F - 1 = 2 Wi^2 / ((L^2 - 3) F) => F^2 - F - 2 Wi^2/(L^2 - 3) = 0
    Wi = lam * gdot
    b = L ** 2 - 3.0
    F = 0.5 * (1.0 + np.sqrt(1.0 + 8.0 * Wi ** 2 / b))
    tau_xy = eta_p * gdot  # constant polymer viscosity!
    N1 = 2.0 * eta_p * lam * gdot ** 2 / F
    Psi1 = np.where(gdot > 0, N1 / gdot ** 2, 2.0 * eta_p * lam)
    return tau_xy, N1, Psi1, F


def fene_p_shear(gdot, eta_p, lam, L):
    """Exact steady simple shear for FENE-P (F = (L^2 - 3)/(L^2 - trA), tau_p = (eta_p/lam)*(F*A - I))."""
    # A_yy = A_zz = 1/F, A_xy = Wi / F^2, A_xx = (1 + 2 Wi^2 / F^2) / F.
    # trA = (3 + 2 Wi^2 / F^2) / F.
    # F = (L^2 - 3) / (L^2 - (3 + 2 Wi^2 / F^2) / F)
    # => L^2 F - 3 - 2 Wi^2 / F^2 = L^2 - 3 => L^2 F^3 - L^2 F^2 - 2 Wi^2 = 0.
    # Wait: check! At Wi=0: F=1. Yes! F^3 - F^2 - 2 Wi^2 / L^2 = 0!
    Wi = np.asarray(gdot, dtype=float) * lam
    c = 2.0 * Wi ** 2 / (L ** 2)
    F = np.ones_like(Wi)
    for i, ci in enumerate(c.flat):
        if ci == 0.0:
            F.flat[i] = 1.0
        else:
            # Newton on f(F) = F^3 - F^2 - ci = 0, F > 1
            f_val = max(1.0, ci ** (1.0 / 3.0) + 0.5)
            for _ in range(40):
                res = f_val ** 3 - f_val ** 2 - ci
                df = 3.0 * f_val ** 2 - 2.0 * f_val
                step = res / df
                f_val -= step
                if abs(step) < 1e-13 * f_val:
                    break
            F.flat[i] = f_val
    eta_pol = eta_p / F  # tau_xy = (eta_p/lam)*F*A_xy = eta_p*gdot/F
    N1 = 2.0 * eta_p * lam * (np.asarray(gdot, dtype=float) ** 2) / (F ** 2)
    Psi1 = N1 / np.maximum(np.asarray(gdot, dtype=float) ** 2, 1e-30)
    return eta_pol, N1, Psi1, F


def giesekus_shear(gdot, eta_p, lam, alpha):
    """Exact Bird-Armstrong-Hassager steady simple shear solution for Giesekus fluid."""
    g = np.asarray(gdot, dtype=float)
    Wi = lam * g
    if alpha <= 0.0:
        return np.full_like(g, eta_p), 2.0 * eta_p * lam * g ** 2, np.full_like(g, 2.0 * eta_p * lam)
    # Standard closed form (Bird et al. Vol. 1, Eq. 7.3-12..15)
    disc = np.sqrt(1.0 + 16.0 * alpha * (1.0 - alpha) * Wi ** 2)
    chi = np.sqrt((disc - 1.0) / np.maximum(8.0 * alpha * (1.0 - alpha) * Wi ** 2, 1e-30))
    # Handle Wi -> 0 smoothly
    small = Wi < 1e-4
    chi = np.where(small, 1.0 - 2.0 * alpha * (1.0 - alpha) * Wi ** 2, chi)
    f = (1.0 - chi) / (1.0 + (1.0 - 2.0 * alpha) * chi)
    eta_pol = eta_p * ((1.0 - f) ** 2) / (1.0 + (1.0 - 2.0 * alpha) * f)
    # Wait: check limit Wi->0: f ~ 2*alpha*(1-alpha)*Wi^2/(2-2*alpha) = alpha*Wi^2; eta -> eta_p!
    Psi1 = 2.0 * eta_p * lam * f * (1.0 - alpha * f) / np.maximum(alpha * (1.0 - f) * Wi ** 2, 1e-30)
    # Better compute via direct Newton on dimensionless stress T = (lam/eta_p) tau_p!
    # T + alpha T^2 + Wi*(-D T - T D^T) = 0? No: A - I + alpha(A-I)^2 - Wi(L A + A L^T) = 0 with L_12 = 1.
    eta_out = np.zeros_like(g)
    Psi1_out = np.zeros_like(g)
    for i, w in enumerate(Wi.flat):
        if w < 1e-6:
            eta_out.flat[i] = eta_p
            Psi1_out.flat[i] = 2.0 * eta_p * lam
            continue
        # Solve 3x3 algebraic system for (Txx, Tyy, Txy) where T = A - I:
        # Txx + alpha*(Txx^2 + Txy^2) - 2*w*Txy = 0
        # Tyy + alpha*(Tyy^2 + Txy^2) = 0
        # Txy + alpha*Txy*(Txx + Tyy) - w*(1 + Tyy) = 0
        def res_fn(v):
            txx, tyy, txy = v
            return [
                txx + alpha * (txx ** 2 + txy ** 2) - 2.0 * w * txy,
                tyy + alpha * (tyy ** 2 + txy ** 2),
                txy + alpha * txy * (txx + tyy) - w * (1.0 + tyy),
            ]
        # continuation from small w
        txx0, tyy0, txy0 = 0.0, 0.0, 0.0
        nsteps = max(1, int(np.ceil(np.log10(max(w, 1e-3)) * 6 + 6)))
        ws = np.geomspace(min(w, 0.05), w, nsteps) if w > 0.05 else [w]
        sol_v = np.array([txx0, tyy0, txy0])
        for ws_i in ws:
            def rf(v):
                txx, tyy, txy = v
                return [
                    txx + alpha * (txx ** 2 + txy ** 2) - 2.0 * ws_i * txy,
                    tyy + alpha * (tyy ** 2 + txy ** 2),
                    txy + alpha * txy * (txx + tyy) - ws_i * (1.0 + tyy),
                ]
            sol = least_squares(rf, sol_v, ftol=1e-13, xtol=1e-13, gtol=1e-13)
            sol_v = sol.x
        txx, tyy, txy = sol_v
        eta_out.flat[i] = eta_p * txy / w
        Psi1_out.flat[i] = eta_p * lam * (txx - tyy) / (w ** 2)
    N1_out = Psi1_out * g ** 2
    return eta_out, N1_out, Psi1_out


def fene_cr_uniaxial_ext(epsdot, eta_p, lam, L):
    """Exact steady uniaxial extensional viscosity eta_p,ext(epsdot) for FENE-CR."""
    b = L ** 2 - 3.0
    out = np.zeros_like(epsdot, dtype=float)
    for i, ed in enumerate(np.asarray(epsdot, dtype=float).flat):
        Wi = lam * ed
        # F(A) = (L^2 - 3)/(L^2 - A_xx - 2 A_yy)
        # F*A_xx - F - 2*Wi*A_xx = 0 => A_xx = F / (F - 2*Wi)
        # F*A_yy - F + Wi*A_yy = 0 => A_yy = F / (F + Wi)
        # Requires F > 2*Wi and trA < L^2.
        def g(F):
            axx = F / (F - 2.0 * Wi)
            ayy = F / (F + Wi)
            trA = axx + 2.0 * ayy
            return F * (L ** 2 - trA) - b
        lo = max(1.0, 2.0 * Wi + 1e-10)
        hi = max(lo * 2.0, 10.0 * (1.0 + Wi))
        while g(hi) < 0:
            hi *= 2.0
        if g(lo) > 0:
            # Find root near 1
            F = lo
        else:
            F = brentq(g, lo, hi, xtol=1e-13)
        axx = F / (F - 2.0 * Wi)
        ayy = F / (F + Wi)
        if ed == 0.0:
            out.flat[i] = 3.0 * eta_p
        else:
            out.flat[i] = (eta_p / (lam * ed)) * F * (axx - ayy)
    return out


def fene_p_uniaxial_ext(epsdot, eta_p, lam, L):
    """Exact steady uniaxial extensional viscosity eta_p,ext(epsdot) for FENE-P."""
    b = L ** 2 - 3.0
    out = np.zeros_like(epsdot, dtype=float)
    for i, ed in enumerate(np.asarray(epsdot, dtype=float).flat):
        Wi = lam * ed
        def g(F):
            axx = 1.0 / (F - 2.0 * Wi)
            ayy = 1.0 / (F + Wi)
            trA = axx + 2.0 * ayy
            return F * (L ** 2 - trA) - b
        lo = max(2.0 * Wi + 1e-10, 1e-10)
        hi = max(lo * 2.0, 10.0 * (1.0 + Wi))
        while g(hi) < 0:
            hi *= 2.0
        F = brentq(g, lo, hi, xtol=1e-13)
        axx = 1.0 / (F - 2.0 * Wi)
        ayy = 1.0 / (F + Wi)
        if ed == 0.0:
            out.flat[i] = 3.0 * eta_p
        else:
            out.flat[i] = (eta_p / (lam * ed)) * F * (axx - ayy)
    return out


def giesekus_uniaxial_ext(epsdot, eta_p, lam, alpha):
    """Exact steady uniaxial extensional viscosity for Giesekus."""
    out = np.zeros_like(epsdot, dtype=float)
    for i, ed in enumerate(np.asarray(epsdot, dtype=float).flat):
        w = lam * ed
        if w == 0.0:
            out.flat[i] = 3.0 * eta_p
            continue
        # Txx + alpha*Txx^2 - 2*w*(1 + Txx) = 0
        # Tyy + alpha*Tyy^2 + w*(1 + Tyy) = 0
        if alpha == 0.0:
            if w >= 0.5:
                out.flat[i] = np.inf
                continue
            txx = 2.0 * w / (1.0 - 2.0 * w)
            tyy = -w / (1.0 + w)
        else:
            a = alpha
            b1 = 1.0 - 2.0 * w
            txx = (-b1 + math.sqrt(b1 * b1 + 8.0 * a * w)) / (2.0 * a)
            b2 = 1.0 + w
            tyy = (-b2 + math.sqrt(b2 * b2 - 4.0 * a * w)) / (2.0 * a)
        out.flat[i] = (eta_p / w) * (txx - tyy)
    return out


def maxwell_saos(omega, eta_p_list, lam_list):
    Gp = np.zeros_like(omega, dtype=float)
    Gpp_p = np.zeros_like(omega, dtype=float)
    for ep, lk in zip(eta_p_list, lam_list):
        ol = omega * lk
        denom = 1.0 + ol ** 2
        Gp += (ep / lk) * ol ** 2 / denom
        Gpp_p += (ep / lk) * ol / denom
    return Gp, Gpp_p


def zimm_d1_saos(omega, eta_p, lam_z, chi=0.33):
    ol = omega * lam_z
    Gp_mod = eta_p / lam_z
    ang = chi * np.arctan(ol)
    fac = ol / (1.0 + ol ** 2) ** (0.5 * chi)
    return Gp_mod * fac * np.sin(ang), Gp_mod * fac * np.cos(ang)


def fit_prony_saos(omega_gp, Gp_exp, omega_gpp, Gpp_p_exp, M, lam_bounds=(1e-4, 2.0)):
    """Fit M-mode Maxwell spectrum to (G', G'' - eta_s*omega) in log space."""
    w_all = np.concatenate([omega_gp, omega_gpp])
    y_all = np.log10(np.concatenate([Gp_exp, np.maximum(Gpp_p_exp, 1e-4)]))
    # Initialize log-spaced relaxation times
    lam_init = np.geomspace(lam_bounds[0] * 10, lam_bounds[1] * 0.25, M)
    ep_init = np.full(M, max(np.median(Gpp_p_exp / omega_gpp), 0.1) / M)
    p0 = np.concatenate([np.log10(ep_init), np.log10(lam_init)])
    lb = np.concatenate([np.full(M, -4.0), np.full(M, np.log10(lam_bounds[0]))])
    ub = np.concatenate([np.full(M, 0.5), np.full(M, np.log10(lam_bounds[1]))])

    def res(p):
        ep = 10.0 ** p[:M]
        lk = 10.0 ** p[M:]
        gp, _ = maxwell_saos(omega_gp, ep, lk)
        _, gppp = maxwell_saos(omega_gpp, ep, lk)
        pred = np.log10(np.maximum(np.concatenate([gp, gppp]), 1e-8))
        return pred - y_all

    sol = least_squares(res, p0, bounds=(lb, ub), ftol=1e-12, xtol=1e-12, max_nfev=5000)
    ep = 10.0 ** sol.x[:M]
    lk = 10.0 ** sol.x[M:]
    order = np.argsort(lk)[::-1]
    ep, lk = ep[order], lk[order]
    rmse_log = float(np.sqrt(np.mean(sol.fun ** 2)))
    return ep, lk, rmse_log


def main():
    report = {}

    # ------------------------------------------------------------------
    # FLUID 1: 0.5 wt.% 2.8 MDa PIB
    # ------------------------------------------------------------------
    f1 = dict(eta0=2.284, eta_inf=1.0, eta_s=1.45, eta_p=0.804, lam_ca=0.4, n=0.919,
              lam_z=0.227, lam_caber=0.224, lam_N1=0.0228, L=36.0, chi=0.33,
              lam_2m=[0.0889, 0.0106], ep_2m=[0.463, 0.235])

    # Load Fluid 1 digitized data
    w_gp, gp1, _ = load_csv("f1_Gp.csv")
    w_gpp, gpp1, _ = load_csv("f1_Gpp.csv")
    # Exclude single high-omega outlier in Fig 2C (omega > 300 rad/s, G' drops by factor 3)
    mask_gp = w_gp < 300.0
    w_gp_clean, gp1_clean = w_gp[mask_gp], gp1[mask_gp]
    # Polymer loss modulus G''_p = G'' - eta_s * omega (using eta_s = 1.45 or high-freq floor)
    g_eta_s, eta_slv1, _ = load_csv("f1_eta_slv.csv")
    eta_s_meas = float(np.median(eta_slv1))
    gpp_p_1 = gpp1 - eta_s_meas * w_gpp
    mask_gpp = (gpp_p_1 > 0.05) & (w_gpp < 300.0)
    w_gpp_clean, gpp_p_1_clean = w_gpp[mask_gpp], gpp_p_1[mask_gpp]

    g_eta, eta1, _ = load_csv("f1_eta_sol.csv")
    g_psi, psi1, err_psi1 = load_csv("f1_Psi1.csv")
    # Filter legend dot at (18.86, 0.2705)
    mask_psi = psi1 < 0.20
    g_psi, psi1, err_psi1 = g_psi[mask_psi], psi1[mask_psi], err_psi1[mask_psi]
    ed_exp, eta_ext_exp, _ = load_csv("f1_eta_ext_exp.csv")

    print("=== FLUID 1 (2.8 MDa PIB, 0.5 wt.%) ===")
    print(f"Digitized solvent eta_s median = {eta_s_meas:.4f} Pa s (text states 1.45 Pa s)")
    print(f"Note eta0 - eta_s = {f1['eta0'] - f1['eta_s']:.3f} Pa s vs text eta_p = {f1['eta_p']:.3f} Pa s")
    print(f"Clean SAOS pts: G'={len(w_gp_clean)}, G''_p={len(w_gpp_clean)}; Psi1 pts={len(g_psi)}")

    # 1. Exact zero-shear first-moment ratios for Zimm Eq. (D1), discrete theta-Zimm & Rouse
    #    (plus explicit unconstrained 2-mode linear counterexample)
    print("\n--- Exact Zero-Shear Moment Ratios lambda_{N1,0} / lambda_z ---")
    lam_N1_zimm_D1 = f1["chi"] * f1["lam_z"]
    print(f"  Continuous Zimm Eq.(D1) (chi=0.33): lambda_N1,0 = chi*lam_z = {lam_N1_zimm_D1:.4f} s (ratio={f1['chi']:.3f})")
    zimm_modes = {}
    for M in [1, 2, 4, 8, 16, 64]:
        k = np.arange(1, M + 1, dtype=float)
        lk = f1["lam_z"] * k ** (-1.5)  # theta-solvent Zimm (3*nu = 1.5)
        w_k = lk / np.sum(lk)
        bar1 = float(np.sum(w_k * lk))
        zimm_modes[M] = bar1
        print(f"  Discrete theta-Zimm (M={M:2d}, lam_k ~ k^-3/2): lam_N1,0 = {bar1:.4f} s (ratio={bar1/f1['lam_z']:.4f})")
    zimm_inf_ratio = float(zeta(3.0) / zeta(1.5))
    print(f"  Discrete theta-Zimm (M->inf)                 : ratio = zeta(3)/zeta(3/2) = {zimm_inf_ratio:.6f}")
    rouse_modes = {}
    for M in [1, 2, 4, 8, 16, 64]:
        k = np.arange(1, M + 1, dtype=float)
        lk = f1["lam_z"] * k ** (-2.0)  # Rouse (alpha=2)
        w_k = lk / np.sum(lk)
        bar1 = float(np.sum(w_k * lk))
        rouse_modes[M] = bar1
        print(f"  Discrete Rouse      (M={M:2d}, lam_k ~ k^-2  ): lam_N1,0 = {bar1:.4f} s (ratio={bar1/f1['lam_z']:.4f})")
    rouse_inf_ratio = float(zeta(4.0) / zeta(2.0))
    print(f"  Discrete Rouse      (M->inf)                 : ratio = pi^2/15           = {rouse_inf_ratio:.6f}")

    # Explicit unconstrained 2-mode linear counterexample: 10% of eta_p at 0.227 s, 90% at 0.0001 s
    ce_w = [0.10, 0.90]
    ce_lam = [f1["lam_z"], 1e-4]
    ce_ep = [w * f1["eta_p"] for w in ce_w]
    ce_bar1 = float(sum(e * l for e, l in zip(ce_ep, ce_lam)) / sum(ce_ep))
    gp_ce, _ = maxwell_saos(w_gp_clean, ce_ep, ce_lam)
    _, gppp_ce = maxwell_saos(w_gpp_clean, ce_ep, ce_lam)
    ce_saos_logrmse = float(np.sqrt(np.mean(np.concatenate([
        np.log10(gp_ce) - np.log10(gp1_clean),
        np.log10(gppp_ce) - np.log10(gpp_p_1_clean),
    ]) ** 2)))
    print(f"  Unconstrained 2-mode linear example (10% @ 0.227 s, 90% @ 1e-4 s): "
          f"lam_N1,0 = {ce_bar1:.5f} s (lam_z/lam_N1,0 = {f1['lam_z']/ce_bar1:.2f}, F1 SAOS logRMSE = {ce_saos_logrmse:.4f})")
    # Model-free linear viscoelastic lower bound from measured low-frequency G'(w):
    # For ANY nonnegative linear relaxation spectrum, G'(w) = sum_k eta_k lam_k w^2 / (1 + w^2 lam_k^2)
    # <= w^2 * eta_{p,0} * lam_{N1,0} => lam_{N1,0} >= max_w G'(w) / (eta_{p,0} * w^2).
    f1_lb_stated = float(np.max(gp1_clean / (f1["eta_p"] * w_gp_clean ** 2)))
    f1_lb_w = float(w_gp_clean[int(np.argmax(gp1_clean / (f1["eta_p"] * w_gp_clean ** 2)))])
    f1_lb_maxep = float(np.max(gp1_clean / ((f1["eta0"] - eta_s_meas) * w_gp_clean ** 2)))
    ce_gp_at_w0 = float(maxwell_saos(np.array([f1_lb_w]), ce_ep, ce_lam)[0][0])
    print(f"  Model-free SAOS bound lam_N1,0 >= G'(w)/(eta_p*w^2) at w={f1_lb_w:.3f} rad/s: "
          f">={f1_lb_stated:.4f} s (eta_p=0.804) or >={f1_lb_maxep:.4f} s (eta0-eta_s_meas=0.873); "
          f"10%/90% example gives G'({f1_lb_w:.3f})={ce_gp_at_w0:.4f} Pa vs exp {float(gp1_clean[0]):.4f} Pa")

    # 2. Check Hu et al. 2-mode & fit M=1,2,3,4,5 Prony spectra to SAOS (G', G''_p)
    print("\n--- SAOS Prony Fits (Fluid 1, log10 RMSE on G' and G''_p) ---")
    saos_models = {}
    gp_hu2, gppp_hu2 = maxwell_saos(w_gp_clean, f1["ep_2m"], f1["lam_2m"])
    _, gppp_hu2_all = maxwell_saos(w_gpp_clean, f1["ep_2m"], f1["lam_2m"])
    rmse_hu2 = float(np.sqrt(np.mean(np.concatenate([
        np.log10(gp_hu2) - np.log10(gp1_clean),
        np.log10(gppp_hu2_all) - np.log10(gpp_p_1_clean)
    ]) ** 2)))
    bar1_hu2 = float(np.sum(np.array(f1["ep_2m"]) * np.array(f1["lam_2m"])) / np.sum(f1["ep_2m"]))
    print(f"  Hu 2-mode (Fig.12): sum(ep)={sum(f1['ep_2m']):.3f}, lam_1={f1['lam_2m'][0]:.4f}, lam_2={f1['lam_2m'][1]:.4f}, "
          f"lam_bar1={bar1_hu2:.4f} s, logRMSE={rmse_hu2:.4f}")
    saos_models["hu_2mode"] = dict(ep=f1["ep_2m"], lam=f1["lam_2m"], bar1=bar1_hu2, rmse_log=rmse_hu2)

    # Zimm D1 RMSE
    gp_zd, _ = zimm_d1_saos(w_gp_clean, f1["eta0"] - eta_s_meas, f1["lam_z"], f1["chi"])
    _, gppp_zd = zimm_d1_saos(w_gpp_clean, f1["eta0"] - eta_s_meas, f1["lam_z"], f1["chi"])
    rmse_zd = float(np.sqrt(np.mean(np.concatenate([
        np.log10(gp_zd) - np.log10(gp1_clean),
        np.log10(gppp_zd) - np.log10(gpp_p_1_clean)
    ]) ** 2)))
    print(f"  Zimm Eq.(D1)      : ep={f1['eta0']-eta_s_meas:.3f}, lam_z={f1['lam_z']:.4f}, chi={f1['chi']}, "
          f"lam_bar1={lam_N1_zimm_D1:.4f} s, logRMSE={rmse_zd:.4f}")

    for M in [1, 2, 3, 4]:
        ep_m, lk_m, rmse_m = fit_prony_saos(w_gp_clean, gp1_clean, w_gpp_clean, gpp_p_1_clean, M, lam_bounds=(5e-4, 1.0))
        bar1_m = float(np.sum(ep_m * lk_m) / np.sum(ep_m))
        saos_models[f"prony_{M}"] = dict(ep=ep_m.tolist(), lam=lk_m.tolist(), sum_ep=float(np.sum(ep_m)),
                                         bar1=bar1_m, rmse_log=rmse_m)
        print(f"  Prony M={M}         : sum(ep)={np.sum(ep_m):.3f}, lam={np.round(lk_m, 4).tolist()}, "
              f"ep={np.round(ep_m, 3).tolist()}, lam_bar1={bar1_m:.4f} s, logRMSE={rmse_m:.4f}")

    # 3. Compare steady shear Psi_1(gdot) & eta(gdot) across models!
    print("\n--- Steady Shear Psi_1(gdot) Comparison (Fluid 1, gdot >= 80 s^-1 where N1 transducer is clean) ---")
    mask_hi = g_psi >= 80.0
    g_hi, psi_hi = g_psi[mask_hi], psi1[mask_hi]
    print(f"  Exp Psi1 at gdot=[86, 159, 300, 550, 990] ~ interp: {np.round(np.interp([86, 159, 300, 550, 990], g_hi, psi_hi), 4).tolist()}")

    def psi_stats(name, psi_pred, eta_pred_hi=None):
        rel = (psi_pred - psi_hi) / psi_hi
        print(f"  {name:32s}: pred(86..990)={[round(float(x),4) for x in np.interp([86, 159, 300, 550, 990], g_hi, psi_pred)]} "
              f"mean_ratio={np.mean(psi_pred/psi_hi):.2f}x  logRMSE={np.sqrt(np.mean(np.log10(psi_pred/psi_hi)**2)):.3f}")

    _, _, psi_ob_lz = f1["eta_p"], None, np.full_like(g_hi, 2.0 * f1["eta_p"] * f1["lam_z"])
    psi_stats("Oldroyd-B (lam_z=0.227)", psi_ob_lz)
    _, _, psi_fcr_lz, _ = fene_cr_shear(g_hi, f1["eta_p"], f1["lam_z"], f1["L"])
    psi_stats("mFENE-CR (lam_z, L=36)", psi_fcr_lz)
    _, _, psi_fcr_lN1, _ = fene_cr_shear(g_hi, f1["eta_p"], f1["lam_N1"], f1["L"])
    psi_stats("mFENE-CR (lam_N1, L=36)", psi_fcr_lN1)
    _, _, psi_fp_lz, _ = fene_p_shear(g_hi, f1["eta_p"], f1["lam_z"], f1["L"])
    psi_stats("FENE-P (lam_z, L=36)", psi_fp_lz)
    # Hu 2-mode mFENE-CR (same L=36 per mode)
    psi_hu2 = sum(fene_cr_shear(g_hi, ep, lk, f1["L"])[2] for ep, lk in zip(f1["ep_2m"], f1["lam_2m"]))
    psi_stats("Hu 2-mode FENE-CR (L=36)", psi_hu2)
    # Prony-3 mFENE-CR (L=36) and FENE-P (L=36)
    p3 = saos_models["prony_3"]
    psi_p3_fcr = sum(fene_cr_shear(g_hi, ep, lk, f1["L"])[2] for ep, lk in zip(p3["ep"], p3["lam"]))
    psi_stats("Prony-3 FENE-CR (L=36)", psi_p3_fcr)
    psi_p3_fp = sum(fene_p_shear(g_hi, ep, lk, f1["L"])[2] for ep, lk in zip(p3["ep"], p3["lam"]))
    psi_stats("Prony-3 FENE-P (L=36)", psi_p3_fp)
    # Giesekus (single-mode lam_z=0.227): fit alpha_G to Psi_1(gdot >= 80)!
    def gies_res(x):
        a = 10.0 ** x[0]
        _, _, pp = giesekus_shear(g_hi, f1["eta_p"], f1["lam_z"], a)
        return np.log10(pp) - np.log10(psi_hi)
    sol_g = least_squares(gies_res, [-2.0], bounds=([-5.0], [-0.3]))
    alpha_fit = float(10.0 ** sol_g.x[0])
    eta_g, _, psi_g = giesekus_shear(g_hi, f1["eta_p"], f1["lam_z"], alpha_fit)
    psi_stats(f"Giesekus (lam_z, a={alpha_fit:.4f})", psi_g)
    # Check Giesekus shear viscosity vs measured eta(gdot)
    eta_g_all, _, _ = giesekus_shear(g_eta, f1["eta_p"], f1["lam_z"], alpha_fit)
    eta_g_tot = eta_s_meas + eta_g_all
    eta_fp_all, _, _, _ = fene_p_shear(g_eta, f1["eta_p"], f1["lam_z"], f1["L"])
    eta_fp_tot = eta_s_meas + eta_fp_all
    print(f"  Total eta(gdot) RMSE [Pa s]: Giesekus(lam_z,a={alpha_fit:.4f})={np.sqrt(np.mean((eta_g_tot-eta1)**2)):.4f}, "
          f"FENE-P(lam_z,L=36)={np.sqrt(np.mean((eta_fp_tot-eta1)**2)):.4f}, "
          f"Carreau={np.sqrt(np.mean((carreau_eta(g_eta,f1['eta0'],f1['eta_inf'],f1['lam_ca'],f1['n'])-eta1)**2)):.4f}")

    # 3b. Fit Giesekus alpha jointly to Prony-3 SAOS + Psi_1(gdot>=80) + eta(gdot)
    # Note: linear SAOS of Giesekus is IDENTICAL to Maxwell/Prony regardless of alpha!
    def p3g_res(x):
        a = 10.0 ** x[0]
        pp = sum(giesekus_shear(g_hi, ep, lk, a)[2] for ep, lk in zip(p3["ep"], p3["lam"]))
        return np.log10(pp) - np.log10(psi_hi)
    sol_p3g = least_squares(p3g_res, [-2.0], bounds=([-5.0], [-0.3]))
    alpha_p3 = float(10.0 ** sol_p3g.x[0])
    psi_p3g = sum(giesekus_shear(g_hi, ep, lk, alpha_p3)[2] for ep, lk in zip(p3["ep"], p3["lam"]))
    psi_stats(f"Prony-3 Giesekus (a={alpha_p3:.4f})", psi_p3g)

    # 3c. Fit FENE-P with effective single-mode (lam_z, L_eff) to Psi_1(gdot>=80)
    def fpp_res(x):
        L_e = x[0]
        _, _, pp, _ = fene_p_shear(g_hi, f1["eta_p"], f1["lam_z"], L_e)
        return np.log10(pp) - np.log10(psi_hi)
    sol_fpp = least_squares(fpp_res, [15.0], bounds=([3.0], [100.0]))
    L_eff_fp = float(sol_fpp.x[0])
    _, _, psi_fpp, _ = fene_p_shear(g_hi, f1["eta_p"], f1["lam_z"], L_eff_fp)
    psi_stats(f"FENE-P (lam_z, L_fit={L_eff_fp:.2f})", psi_fpp)
    # Also check FENE-CR with lam_z and fitted L!
    def fcr_res(x):
        L_e = x[0]
        _, _, pp, _ = fene_cr_shear(g_hi, f1["eta_p"], f1["lam_z"], L_e)
        return np.log10(pp) - np.log10(psi_hi)
    sol_fcr = least_squares(fcr_res, [15.0], bounds=([3.0], [100.0]))
    L_eff_fcr = float(sol_fcr.x[0])
    _, _, psi_fcr_fit, _ = fene_cr_shear(g_hi, f1["eta_p"], f1["lam_z"], L_eff_fcr)
    psi_stats(f"FENE-CR (lam_z, L_fit={L_eff_fcr:.2f})", psi_fcr_fit)

    # 3d. KEY TEST: Jointly check CaBER uniaxial extensional viscosity!
    # Experimental CaBER shows rapid strain hardening at epsdot ~ 2.80 s^-1 (rising from 39 to 286 Pa s)
    ed_test = np.array([0.5, 1.0, 2.0, 2.2, 2.8, 3.0, 5.0, 10.0, 20.0, 30.0])
    print("\n--- Uniaxial Extensional Viscosity eta_ext(epsdot) [Pa s] (Exp jumps vertically at epsdot ~ 2.80 s^-1) ---")
    models_ext = {
        "mFENE-CR(lam_z=0.227, L=36)": 3 * f1["eta_s"] + fene_cr_uniaxial_ext(ed_test, f1["eta_p"], f1["lam_z"], f1["L"]),
        "mFENE-CR(lam_N1=0.0228, L=36)": 3 * f1["eta_s"] + fene_cr_uniaxial_ext(ed_test, f1["eta_p"], f1["lam_N1"], f1["L"]),
        "FENE-P(lam_z=0.227, L=36)": 3 * f1["eta_s"] + fene_p_uniaxial_ext(ed_test, f1["eta_p"], f1["lam_z"], f1["L"]),
        f"Giesekus(lam_z, a={alpha_fit:.4f})": 3 * f1["eta_s"] + giesekus_uniaxial_ext(ed_test, f1["eta_p"], f1["lam_z"], alpha_fit),
        "Hu 2-mode FENE-CR(L=36)": 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(ed_test, ep, lk, f1["L"]) for ep, lk in zip(f1["ep_2m"], f1["lam_2m"])),
        "Prony-3 FENE-CR(L=36)": 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(ed_test, ep, lk, f1["L"]) for ep, lk in zip(p3["ep"], p3["lam"])),
        f"Prony-3 Giesekus(a={alpha_p3:.4f})": 3 * f1["eta_s"] + sum(giesekus_uniaxial_ext(ed_test, ep, lk, alpha_p3) for ep, lk in zip(p3["ep"], p3["lam"])),
        "Zimm-4 FENE-CR(L=36)": 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(ed_test, f1["eta_p"] * (k**-1.5)/sum(j**-1.5 for j in range(1,5)), f1["lam_z"]*(k**-1.5), f1["L"]) for k in range(1,5)),
        f"FENE-P(lam_z, L_fit={L_eff_fp:.1f})": 3 * f1["eta_s"] + fene_p_uniaxial_ext(ed_test, f1["eta_p"], f1["lam_z"], L_eff_fp),
    }
    print("  epsdot [1/s]                 :", [f"{x:6.1f}" for x in ed_test])
    for nm, vals in models_ext.items():
        print(f"  {nm:30s}:", [f"{v:6.0f}" for v in vals])

    # 3e. Check steady-shear Giesekus with alpha_fit: does it match BOTH Psi1 AND CaBER onset (epsdot ~ 2.2-2.8 s^-1)?!
    # Also check effective FENE-P/Giesekus with L=36 on F1 AND F2!
    # Compute Giesekus eta_ext plateau = 3*eta_s + 2*eta_p / alpha!
    print(f"\n  Giesekus(lam_z, a={alpha_fit:.4f}) extensional plateau = {3*f1['eta_s'] + 2*f1['eta_p']/alpha_fit:.1f} Pa s (vs FENE-CR L=36 plateau ~ {3*f1['eta_s'] + 2*f1['eta_p']*f1['L']**2:.1f} Pa s)")

    # 3f. Check Fluid 2 (1.27 MDa PIB)
    print("\n=== FLUID 2 (1.27 MDa PIB, 0.52 wt.%) ===")
    f2 = dict(eta0=2.0, eta_s=1.2, eta_p=0.8, lam_ca=0.814, n=0.968,
              lam_z=0.137, L=24.0, chi=0.33)
    g2_psi, psi2, err_psi2 = load_csv("f2_Psi1.csv")
    w2_gp, gp2, _ = load_csv("f2_Gp.csv")
    w2_gpp, gpp_p_2, _ = load_csv("f2_Gpp.csv")
    mask2 = (w2_gp < 300.0)
    w2_gp_c, gp2_c = w2_gp[mask2], gp2[mask2]
    mask2b = (w2_gpp < 300.0) & (gpp_p_2 > 0.05)
    w2_gpp_c, gpp_p_2_c = w2_gpp[mask2b], gpp_p_2[mask2b]

    print(f"  Digitized Psi1 (gdot={np.round(g2_psi,0).tolist()}): {np.round(psi2,4).tolist()}")
    lam_N1_2_peak = float(np.max(psi2) / (2 * f2["eta_p"]))
    lam_N1_2_hi = float(psi2[-1] / (2 * f2["eta_p"]))
    lam_N1_2_ls = float(np.sum(psi2 * g2_psi**4) / (2 * f2["eta_p"] * np.sum(g2_psi**4)))
    print(f"  Fluid 2 lam_N1: peak={lam_N1_2_peak:.4f} s ({lam_N1_2_peak/f2['lam_z']:.3f} lam_z), "
          f"high-gdot={lam_N1_2_hi:.4f} s ({lam_N1_2_hi/f2['lam_z']:.3f} lam_z), "
          f"N1-LSQ={lam_N1_2_ls:.4f} s ({lam_N1_2_ls/f2['lam_z']:.3f} lam_z)")

    f2_lb_stated = float(np.max(gp2_c / (f2["eta_p"] * w2_gp_c ** 2)))
    f2_lb_w = float(w2_gp_c[int(np.argmax(gp2_c / (f2["eta_p"] * w2_gp_c ** 2)))])
    print(f"  Fluid 2 model-free SAOS bound lam_N1,0 >= G'(w)/(eta_p*w^2) = {f2_lb_stated:.4f} s at w={f2_lb_w:.3f} rad/s")

    # Fit Prony-2 and Prony-3 to Fluid 2 SAOS
    f2_models = {}
    for M in [1, 2, 3]:
        ep_m, lk_m, rmse_m = fit_prony_saos(w2_gp_c, gp2_c, w2_gpp_c, gpp_p_2_c, M, lam_bounds=(5e-4, 1.0))
        bar1_m = float(np.sum(ep_m * lk_m) / np.sum(ep_m))
        f2_models[f"prony_{M}"] = dict(ep=ep_m.tolist(), lam=lk_m.tolist(), sum_ep=float(np.sum(ep_m)),
                                       bar1=bar1_m, rmse_log=rmse_m)
        print(f"  F2 Prony M={M}: sum(ep)={np.sum(ep_m):.3f}, lam={np.round(lk_m,4).tolist()}, "
              f"ep={np.round(ep_m,3).tolist()}, lam_bar1={bar1_m:.4f} s, logRMSE={rmse_m:.4f}")

    # Check Fluid 2 Prony-3 lower-bound sensitivity (lam_min=1e-6 vs 5e-4)
    ep_u, lk_u, rmse_u = fit_prony_saos(w2_gp_c, gp2_c, w2_gpp_c, gpp_p_2_c, 3, lam_bounds=(1e-6, 1.0))
    f2_p3_unconstrained = {"ep": ep_u.tolist(), "lam": lk_u.tolist(), "rmse_log": rmse_u}
    print(f"  F2 Prony M=3 (lam_min=1e-6): lam={np.round(lk_u, 6).tolist()}, ep={np.round(ep_u, 4).tolist()}, logRMSE={rmse_u:.6f}")

    # Fit Giesekus alpha to Fluid 2 Psi1 (gdot >= 150 s^-1)
    mask2h = g2_psi >= 150.0
    def g2_res(x):
        a = 10.0 ** x[0]
        _, _, pp = giesekus_shear(g2_psi[mask2h], f2["eta_p"], f2["lam_z"], a)
        return np.log10(pp) - np.log10(psi2[mask2h])
    sol_g2 = least_squares(g2_res, [-2.0], bounds=([-5.0], [-0.3]))
    alpha2_fit = float(10.0 ** sol_g2.x[0])
    _, _, pp2 = giesekus_shear(g2_psi[mask2h], f2["eta_p"], f2["lam_z"], alpha2_fit)
    print(f"  F2 Giesekus(lam_z=0.137, a={alpha2_fit:.4f}): Psi1 logRMSE={np.sqrt(np.mean((np.log10(pp2)-np.log10(psi2[mask2h]))**2)):.3f}")

    # Fit FENE-P with lam_z and free L_eff on F2
    def fp2_res(x):
        _, _, pp, _ = fene_p_shear(g2_psi[mask2h], f2["eta_p"], f2["lam_z"], x[0])
        return np.log10(pp) - np.log10(psi2[mask2h])
    sol_fp2 = least_squares(fp2_res, [12.0], bounds=([3.0], [100.0]))
    L_eff_fp2 = float(sol_fp2.x[0])
    print(f"  F2 FENE-P(lam_z=0.137, L_fit={L_eff_fp2:.2f}): Psi1 logRMSE={np.sqrt(np.mean(sol_fp2.fun**2)):.3f}")

    # Save JSON summary
    report = {
        "fluid1": {
            "params": f1, "eta_s_meas": eta_s_meas,
            "zimm_D1_lam_N1_0": lam_N1_zimm_D1,
            "discrete_theta_zimm_bar1": zimm_modes,
            "discrete_rouse_bar1": rouse_modes,
            "exact_asymptotic_limits": {
                "zimm_D1_ratio": f1["chi"],
                "theta_zimm_ratio": zimm_inf_ratio,
                "rouse_ratio": rouse_inf_ratio,
            },
            "linear_2mode_counterexample": {
                "weights": ce_w, "lam": ce_lam, "ep": ce_ep,
                "lam_N1_0": ce_bar1, "lam_z_over_lam_N1_0": float(f1["lam_z"] / ce_bar1),
                "f1_saos_logrmse": ce_saos_logrmse,
                "gp_at_lowest_w": ce_gp_at_w0,
            },
            "model_free_saos_lower_bound": {
                "omega_rad_s": f1_lb_w, "Gp_Pa": float(gp1_clean[0]),
                "lam_N1_0_lb_stated_ep": f1_lb_stated,
                "lam_N1_0_lb_max_ep": f1_lb_maxep,
            },
            "saos_models": saos_models,
            "giesekus_alpha_fit": alpha_fit,
            "prony3_giesekus_alpha_fit": alpha_p3,
            "fenep_L_fit": L_eff_fp,
            "fenecr_L_fit": L_eff_fcr,
        },
        "fluid2": {
            "params": f2,
            "lam_N1_peak": lam_N1_2_peak,
            "lam_N1_high": lam_N1_2_hi,
            "lam_N1_lsq": lam_N1_2_ls,
            "model_free_saos_lower_bound": {
                "omega_rad_s": f2_lb_w, "Gp_Pa": float(gp2_c[0]),
                "lam_N1_0_lb_stated_ep": f2_lb_stated,
            },
            "saos_models": f2_models,
            "prony3_unconstrained_check": f2_p3_unconstrained,
            "giesekus_alpha_fit": alpha2_fit,
            "fenep_L_fit": L_eff_fp2,
        },
    }
    with open(os.path.join(OUT_DIR, "data", "rheology_fits.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("\nSaved data/rheology_fits.json")


if __name__ == "__main__":
    main()
