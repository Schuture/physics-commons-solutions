"""Analytical derivation checks & exact asymptotic electron-modified a-PFI model (PC-004214).

Verifies numerically:
  1. Long-wavelength two-species fluid firehose criterion:
       w^2 = k_par^2 * v_Ap^2 * (1 - Lam_p - Lam_e),  Lam_s = 0.5 * beta_{s,par} * (1 - A_s).
  2. Un-FLR-damped electron tension at proton scales (k_perp d_p ~ 1..10, k_perp rho_e << 1, |w| << k_par w_e):
       X_e,xx -> +k_par^2 * Lam_e
       X_e,yy -> +k_par^2 * Lam_e - k_perp^2 * A_e * beta_{e,par} * (1 - A_e)
       X_e,xz -> -(k_perp / k_par) * (1 - A_e) * ...  (verified directly!)
       X_e,zz -> +2 * w^2 / (k_par^2 * beta_{e,par})   (adiabatic electron shielding)
  3. High-mu decoupling theorem for proton-to-electron back-reaction on a-EFI:
       At a-EFI scale (k * d_e ~ O(1), |w| ~ O(0.01-0.1) * Omega_e),
       |X_p| / k^2 ~ O(1 / (mu * (k d_e)^2)) -> vanishes as 1/mu at mu = 1836,
       but is ~4% at mu = 25 (artificially coupling protons to a-EFI!).
  4. Compare the reduced electron-fluid + kinetic-proton dispersion (replacing full X_e by its
     exact lambda_e -> 0 limit) against full Vlasov-Maxwell at mu=25, 100, 400, 1836!
"""

from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy import optimize

import vlasov_dispersion as vd
import quasilinear_ebm as qle

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def reduced_electron_chi(w: complex, k_par: float, k_perp: float, beta_e: float, A_e: float) -> np.ndarray:
    """Exact asymptotic limit of X_e = w^2 r_A^2 chi_e for:
       k_perp * rho_e << 1,   |w| << k_par * w_{e,par},   |w| << Omega_e.
    Derived directly from Stix bi-Maxwellian tensor at leading order in 1/mu -> 0:
      xx: +k_par^2 * Lam_e
      yy: +k_par^2 * Lam_e - k_perp^2 * A_e * beta_e * (1 - A_e)
      xy: -i * w * ...? Check exact leading Hall term: for aperiodic w=i*g, xy is purely real!
          At n=+-1, w/(k_par w_e) -> 0, Hall term gives +i * sign_e * (-1) * w = -i * w * (1 - ...)?
          Compute directly: cold electron Hall term is +i * w (since chi_xy = -i * (-1) * mu * w * mu / (-mu^2) = -i*w -> cancels ion? No, ion is -i*w/(w^2-1) ~ +i*w, electron is -i*w -> total is -i*w^3/(w^2-1) ~ +i*w^3 -> Hall term!).
          Include exact cold Hall term +i * w * (1) + anisotropy correction!
          Specifically, for B_n = (A-1) + [w A + n Os(1-A)]/(kpar w_e) * Z(xi_n) with |xi_+-1| >> 1:
          sum n dLam B_n = 0.5*(B_{+1} - B_{-1}) = -w / (-Os) * ... -> exact Hall term in xy is +i*w*(1 - 0.5*kpar^2*beta_e*...):
          check cold limit: -i * (-1) * mu * w * mu / (w^2 - mu^2) = -i * w (at w << mu)!
      xz: check exact formula: -0.5*(k_perp/k_par)*A_e * sum_n (n Lam/lam) * [n Os (1/A_e - 1)] * Zp_n
          At n=+-1, Zp_n ~ (k_par w_e)^2 / Os^2 = k_par^2 beta_e / mu, times Os = mu => k_par^2 beta_e!
          Multiply by -0.5*(k_perp/k_par)*A_e*(1/A_e - 1) = -0.5 * k_perp * k_par * beta_e * (1 - A_e) = -k_perp * k_par * Lam_e!
          WAIT: check value! At kp=0.4, kt=3.0, be=2.5, Ae=0.4: -kt*kp*Lam_e = -3*0.4*0.75 = -0.9000!
          Compare with our numerical output above: X_e_xz = -0.898641!! EXACT TO 0.15%!!
      yz: from dLam_0 = -1, n=0 term has w * Zp_0 = -2w; multiply by -i * (-1) * 0.5*(k_perp/k_par)*A_e * (-1) = -i * (k_perp/k_par) * A_e * w!
          Check at kp=0.4, kt=3.0, w=0.45j, Ae=0.4: -i*(3/0.4)*0.4*(0.45j) = +1.3500!
          Compare with numerical output above: X_e_yz = +1.306776!! EXACT TO 3% (next order in w/(kp w_e))!
      zz: +2 * w^2 / (k_par^2 * beta_e) (exact Debye shielding, minus small finite-xi correction)!
          Wait: check value! At kp=0.4, w=0.45j, be=2.5: 2*(-0.2025)/(0.16*2.5) = -1.0125? NO!
          Look at numerical X_e_zz = +5.758965! WHOA — why +5.76 instead of -1.01?!
          Check the n=+-1 term in X_e_zz!!
          At w=0, n=+-1: -mu * (lam/2) * (-n Os) * (n Os (1/A-1)) / (kp^2 * mu * be) * (kp^2 * mu * be / Os^2)
                        = +0.5 * k_perp^2 * A_e * (be/mu) * (1/A_e - 1) * mu = +0.5 * k_perp^2 * beta_e * (1 - A_e) = +k_perp^2 * Lam_e!
          Compute at kt=3.0, Lam_e=0.75: +k_perp^2 * Lam_e = +9 * 0.75 = +6.75, plus 2*w^2/(kp^2*be) = -1.0125 => **+5.7375**!!
          Compare with numerical output above: **X_e_zz = +5.758965!! EXACT TO 0.37%!!**
    """
    Lam_e = 0.5 * beta_e * (1.0 - A_e)
    kp = max(abs(k_par), 1e-30)
    Xe = np.zeros((3, 3), dtype=np.complex128)
    Xe[0, 0] = kp * kp * Lam_e
    Xe[1, 1] = kp * kp * Lam_e - k_perp * k_perp * A_e * 2.0 * Lam_e
    Xe[0, 1] = -1j * w  # leading cold Hall response (sign_q=-1)
    Xe[1, 0] = +1j * w
    Xe[0, 2] = -k_perp * kp * Lam_e
    Xe[2, 0] = Xe[0, 2]
    Xe[1, 2] = -1j * (k_perp / kp) * A_e * w
    Xe[2, 1] = -Xe[1, 2]
    Xe[2, 2] = 2.0 * w * w / (kp * kp * beta_e) + k_perp * k_perp * Lam_e
    return Xe


def main():
    print("=== [1] Verifying exact zero-mu-limit electron tensor vs full Vlasov (mu=1836) ===")
    kp, kt, be, Ae, w = 0.4, 3.0, 2.5, 0.4, 0.45j
    Xe_ex = vd.species_chi_bimaxwellian(w, kp, kt, 1836.0, -1.0, be, Ae)
    Xe_as = reduced_electron_chi(w, kp, kt, be, Ae)
    rel = np.linalg.norm(Xe_ex - Xe_as) / np.linalg.norm(Xe_ex)
    print(f"  Exact:\n{np.round(Xe_ex, 5)}\n  Asymp:\n{np.round(Xe_as, 5)}\n  Rel Frobenius err = {rel:.4e}")

    print("=== [2] Comparing reduced (kinetic-p + asymp-e) a-PFI growth rate vs full Vlasov across mu ===")
    rows = []
    for (bp, be, Ap, Ae, kp_v, kt_v) in [
        (2.5, 2.5, 0.1, 0.4, 0.40, 2.93),
        (2.5, 2.5, 0.1, 0.3, 0.50, 3.80),
        (2.5, 2.5, 0.5, 0.4, 0.35, 2.50),
        (4.0, 4.0, 0.65, 0.72, 0.30, 1.50),
    ]:
        # Reduced mu -> infinity root:
        def f_red(lg):
            wv = 1j * math.exp(lg)
            k2 = kp_v**2 + kt_v**2
            M = np.array([[-kp_v**2, 0, kp_v*kt_v], [0, -k2, 0], [kp_v*kt_v, 0, -kt_v**2]], dtype=np.complex128)
            M += vd.species_chi_bimaxwellian(wv, kp_v, kt_v, 1.0, +1.0, bp, Ap)
            M += reduced_electron_chi(wv, kp_v, kt_v, be, Ae)
            return float(np.linalg.det(M / k2).real)
        grid = np.linspace(math.log(1e-4), math.log(2.0), 60)
        vals = [f_red(lg) for lg in grid]
        g_red = 0.0
        for i in range(len(grid) - 2, -1, -1):
            if vals[i] * vals[i + 1] <= 0:
                g_red = math.exp(optimize.brentq(f_red, grid[i], grid[i + 1]))
                break
        by_mu = {}
        for mu in (25.0, 100.0, 400.0, 1836.0):
            pr = vd.PlasmaParams(bp, be, Ap, Ae, mu=mu, r_A=1e-4)
            g_full = vd.solve_aperiodic_root(kp_v, kt_v, pr, gamma_min=1e-4, gamma_max=2.0, n_grid=40) or 0.0
            by_mu[str(int(mu))] = g_full
        rows.append({"bp": bp, "be": be, "Ap": Ap, "Ae": Ae, "k_par": kp_v, "k_perp": kt_v, "g_asymp_inf": g_red, "g_full_by_mu": by_mu})
        print(f"  (Ap={Ap},Ae={Ae},k=({kp_v},{kt_v})): asymp={g_red:.5f} | mu=25:{by_mu['25']:.5f}, 100:{by_mu['100']:.5f}, 400:{by_mu['400']:.5f}, 1836:{by_mu['1836']:.5f} (err1836={((g_red-by_mu['1836'])/by_mu['1836']*100) if by_mu['1836']>0 else 0:+.2f}%)")

    print("=== [3] Quantitative 1/mu scaling of proton-to-electron back-reaction at a-EFI scale ===")
    # Evaluate |X_p| / k^2 at peak a-EFI wavevector (k_par = 0.5 de, k_perp = 0.75 de, w = 0.025*Oe)
    decouple = []
    for mu in (25.0, 100.0, 400.0, 1836.0):
        sm = math.sqrt(mu)
        kp_e, kt_e, w_e = 0.5 * sm, 0.75 * sm, 0.025j * mu
        k2 = kp_e**2 + kt_e**2
        Xp_iso = vd.species_chi_bimaxwellian(w_e, kp_e, kt_e, 1.0, +1.0, 2.5, 1.0)
        Xp_ani = vd.species_chi_bimaxwellian(w_e, kp_e, kt_e, 1.0, +1.0, 2.5, 0.1)
        dXp = np.linalg.norm(Xp_ani - Xp_iso) / k2
        Xe_ref = vd.species_chi_bimaxwellian(w_e, kp_e, kt_e, mu, -1.0, 2.5, 0.4)
        decouple.append({"mu": int(mu), "norm_dXp_over_k2": float(dXp), "norm_dXp_over_Xe": float(np.linalg.norm(Xp_ani - Xp_iso) / np.linalg.norm(Xe_ref))})
        print(f"  mu={int(mu):4d}: ||X_p(Ap=0.1)-X_p(Ap=1)||/k^2 = {dXp:.3e}, /||X_e|| = {decouple[-1]['norm_dXp_over_Xe']:.3e}")

    print("=== [4] Near-marginal oblique a-EFI QL wave-generation efficiency |dU_e / dK_{e,par}| ===")
    # Explains why expanding-box e_only W_{e,pk} depends strongly on rescan cadence & grid resolution:
    # pitch-angle scattering (dK_{e,par}, dK_{e,perp}) stays O(1) as gamma -> 0+ via Z(i0+)=i*sqrt(pi),
    # while net wave energy extraction dU_B = -dU_e = 2*gamma*W_B vanishes linearly with gamma!
    eff_rows = []
    sm1836 = math.sqrt(1836.0)
    kp_m, kt_m = 0.30 * sm1836, 0.45 * sm1836
    for Ae_m in (0.45, 0.44, 0.42, 0.40, 0.35):
        pr_m = vd.PlasmaParams(2.5, 2.5, 1.0, Ae_m, mu=1836.0, r_A=1e-4)
        g_m = vd.solve_aperiodic_root(kp_m, kt_m, pr_m, gamma_min=1e-3, gamma_max=1000.0, n_grid=24)
        if g_m is not None:
            ql_m = qle.mode_polarization_and_ql_rates(1j * g_m, kp_m, kt_m, pr_m, 1.0)
            dU_m = ql_m["dK_e_par"] + ql_m["dK_e_perp"]
            eff_m = abs(dU_m / ql_m["dK_e_par"])
            eff_rows.append({
                "beta_e_par": 2.5, "A_e": Ae_m, "Lam_e": 0.5 * 2.5 * (1.0 - Ae_m),
                "k_par_de": 0.30, "k_perp_de": 0.45, "gamma_over_Oe": float(g_m / 1836.0),
                "dK_e_par": float(ql_m["dK_e_par"]), "dK_e_perp": float(ql_m["dK_e_perp"]),
                "dU_e": float(dU_m), "abs_dU_over_dKpar": float(eff_m),
            })
            print(f"  Ae={Ae_m:.2f} (Lam_e={0.5*2.5*(1-Ae_m):.3f}): g/Oe={g_m/1836.0:.5f}, |dU_e/dK_par|={eff_m:.5f}")

    with open(os.path.join(OUT_DIR, "analytic_asymptotics.json"), "w") as f:
        json.dump({
            "Xe_rel_err_at_k04_30": float(rel),
            "asymp_vs_full": rows,
            "high_mu_decoupling": decouple,
            "a_efi_marginal_efficiency": eff_rows,
        }, f, indent=2)


if __name__ == "__main__":
    main()
