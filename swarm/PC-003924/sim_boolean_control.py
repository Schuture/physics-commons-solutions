#!/usr/bin/env python3
"""
Exact stereological derivation (Theorem 2) and Boolean overlap merging control for
chord-length coarsening in dilute-to-moderate thermal avalanche fields.

1. Evaluates the exact mean chord length <ell>(S_c) = 4 A(S_c) / P(S_c) for power-law
   avalanche area distribution P(S) ~ S^(-tau_tilde) on [1, S_c] with perimeter
   p(S) ~ S^(alpha_bp), confirming Regimes I, II, III.
2. Tests whether Boolean overlap merging M(phi) = phi / ((1-phi)*(-ln(1-phi))) on a
   PURE power law R(x) ~ x^(1/z) can explain Scalliet et al. (2022) T=0.095 curvature c2.
3. Monte Carlo 512x512 lattice check recovering z_true=6.0 after dividing out M(phi).
"""
import json, math, os
import numpy as np
from scipy import integrate


def stereo_mean_chord_integral(Sc, tau_tilde, alpha_bp):
    A = integrate.quad(lambda S: S**(1.0 - tau_tilde), 1.0, Sc, limit=200)[0]
    P = integrate.quad(lambda S: 4.0 * S**(alpha_bp - tau_tilde), 1.0, Sc, limit=200)[0]
    return 4.0 * A / P


def eff_slope_S(Sc, tau_tilde, alpha_bp):
    eps = 1e-3
    l1 = math.log(stereo_mean_chord_integral(Sc * math.exp(-eps), tau_tilde, alpha_bp))
    l2 = math.log(stereo_mean_chord_integral(Sc * math.exp(+eps), tau_tilde, alpha_bp))
    return (l2 - l1) / (2.0 * eps)


def lcgav_integral(Sc, tau_tilde):
    num = integrate.quad(lambda S: S**(1.5 - tau_tilde), 1.0, Sc, limit=200)[0]
    den = integrate.quad(lambda S: S**(1.0 - tau_tilde), 1.0, Sc, limit=200)[0]
    return num / den


def eff_slope_lcgav_S(Sc, tau_tilde):
    eps = 1e-3
    l1 = math.log(lcgav_integral(Sc * math.exp(-eps), tau_tilde))
    l2 = math.log(lcgav_integral(Sc * math.exp(+eps), tau_tilde))
    return (l2 - l1) / (2.0 * eps)


def M_bool_exact(phi):
    return phi / ((1.0 - phi) * (-math.log(1.0 - phi)))


def simulate_disks(R, phi_t, L, rng):
    eta = -math.log(1.0 - phi_t)
    n_disks = int(rng.poisson(eta * L * L / (math.pi * R * R)))
    mob = np.zeros((L, L), dtype=bool)
    ri = int(math.ceil(R))
    yy, xx = np.ogrid[-ri:ri + 1, -ri:ri + 1]
    mask = (xx * xx + yy * yy) <= R * R
    dys, dxs = np.where(mask)
    dys -= ri; dxs -= ri
    for cx, cy in zip(rng.integers(0, L, size=n_disks), rng.integers(0, L, size=n_disks)):
        mob[(cy + dys) % L, (cx + dxs) % L] = True
    A = float(mob.sum())
    if A == 0:
        return 0.0, 0.0
    P = float((mob != np.roll(mob, 1, axis=0)).sum() + (mob != np.roll(mob, 1, axis=1)).sum())
    return A / (L * L), 4.0 * A / P


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    # 1. Theorem 2 regimes table
    thm2 = []
    for label, tau_t, alpha in [
        ("Compact smooth (alpha=0.50, tau=1.30)", 1.30, 0.50),
        ("EPM rough (alpha=0.77, tau=1.35)", 1.35, 0.77),
        ("EPM pers-field (alpha=0.77, tau=2.00)", 2.00, 0.77),
        ("Steep Reg II (alpha=0.50, tau=1.75)", 1.75, 0.50),
        ("UV-dom Reg III (alpha=0.50, tau=2.15)", 2.15, 0.50),
    ]:
        if tau_t < 1.0 + alpha:
            reg, asym = "I", 1.0 - alpha
        elif tau_t < 2.0:
            reg, asym = "II", 2.0 - tau_t
        else:
            reg, asym = "III", 0.0
        slopes = {str(sc): eff_slope_S(sc, tau_t, alpha) for sc in [20, 100, 500, 10000, 1000000]}
        thm2.append({"label": label, "tau_tilde": tau_t, "alpha_bp": alpha, "regime": reg, "asym_slope": asym, "slopes": slopes})
        print(f"  {label:40s} Reg {reg} asym={asym:.3f} | S_c=100:{slopes['100']:.3f}, 500:{slopes['500']:.3f}, 1e6:{slopes['1000000']:.3f}")

    # 1b. Theorem 2 finite-Sc exponent sweep across tau_tilde (alpha_bp=0.77, 1/sigma=1.75)
    thm2_sweep = []
    alpha_ref, inv_sig_ref = 0.77, 1.75
    for tau_t in [1.30, 1.45, 1.60, 1.70, 1.77, 1.85, 1.95, 2.00, 2.05, 2.15]:
        if tau_t < 1.0 + alpha_ref:
            reg, asym_nu = "I", (1.0 - alpha_ref) * inv_sig_ref
        elif tau_t < 2.0:
            reg, asym_nu = "II", (2.0 - tau_t) * inv_sig_ref
        else:
            reg, asym_nu = "III", 0.0
        nu_50 = eff_slope_S(50.0, tau_t, alpha_ref) * inv_sig_ref
        nu_200 = eff_slope_S(200.0, tau_t, alpha_ref) * inv_sig_ref
        nu_500 = eff_slope_S(500.0, tau_t, alpha_ref) * inv_sig_ref
        nu_gav_200 = eff_slope_lcgav_S(200.0, tau_t) * inv_sig_ref
        thm2_sweep.append({
            "tau_tilde": tau_t, "alpha_bp": alpha_ref, "inv_sigma": inv_sig_ref,
            "regime": reg, "asym_nu_chord": asym_nu,
            "nu_chord_Sc50": nu_50, "nu_chord_Sc200": nu_200, "nu_chord_Sc500": nu_500,
            "nu_gav_Sc200": nu_gav_200, "ratio_gav_over_chord_Sc200": nu_gav_200 / nu_200,
        })

    # 2. Analytic Boolean merging bias on pure PL(z_true) on Scalliet T=0.095 window
    xs = np.geomspace(8.84e-5, 0.1536, 37)
    lx, u = np.log(xs), -np.log(xs)
    sc = lx - lx.mean()
    beta = 0.6
    analytic_pl = {}
    for z_true in [4.0, 5.0, 6.0, 7.0, 8.0, 10.0]:
        eta = xs**beta
        Mb = (np.exp(eta) - 1.0) / eta
        ly = np.log(1.3 * (xs / xs[0])**(1.0 / z_true) * Mb)
        c2 = float(np.polyfit(sc, ly, 2)[0])
        b_pl, a_pl = np.polyfit(lx, ly, 1)
        rms_pl = float(np.sqrt(np.mean((ly - (a_pl + b_pl * lx))**2)))
        sl_e, a_ef = np.polyfit(np.log(u), ly, 1)
        rms_ef = float(np.sqrt(np.mean((ly - (a_ef + sl_e * np.log(u)))**2)))
        dchi2 = float((np.sum((ly - (a_ef + sl_e * np.log(u)))**2) - np.sum((ly - (a_pl + b_pl * lx))**2)) / 0.02**2)
        analytic_pl[str(z_true)] = {"c2": c2, "z_fit": float(1.0 / b_pl), "rms_pl": rms_pl, "nu_fit": float(-sl_e), "rms_ef": rms_ef, "dchi2_epm_minus_pl_2pct": dchi2}

    # 3. Lattice MC Boolean disk test (R ~ x^(1/6), phi = 1 - exp(-x^0.6), L=512, 8 reps/pt)
    rng = np.random.default_rng(2026)
    xs_mc = np.geomspace(1e-4, 0.154, 14)
    ells, phis = [], []
    for x in xs_mc:
        R = 2.5 * (x / 1e-4)**(1.0 / 6.0)
        phi_t = 1.0 - math.exp(-(x**0.6))
        pa_l, el_l = zip(*(simulate_disks(R, phi_t, 512, rng) for _ in range(8)))
        phis.append(float(np.mean(pa_l))); ells.append(float(np.mean(el_l)))
    phis, ells = np.array(phis), np.array(ells)
    Mb_mc = np.array([M_bool_exact(p) for p in phis])
    lxm, lym, lymd, um = np.log(xs_mc), np.log(ells), np.log(ells / Mb_mc), -np.log(xs_mc)
    scm = lxm - lxm.mean()
    mc_res = {
        "x": xs_mc.tolist(), "phi": phis.tolist(), "ell": ells.tolist(), "ell_demerged": (ells / Mb_mc).tolist(),
        "raw_c2": float(np.polyfit(scm, lym, 2)[0]),
        "raw_z": float(1.0 / np.polyfit(lxm, lym, 1)[0]),
        "raw_rms_pl": float(np.sqrt(np.mean((lym - np.polyval(np.polyfit(lxm, lym, 1), lxm))**2))),
        "raw_nu": float(-np.polyfit(np.log(um), lym, 1)[0]),
        "raw_rms_epm": float(np.sqrt(np.mean((lym - np.polyval(np.polyfit(np.log(um), lym, 1), np.log(um)))**2))),
        "demerged_c2": float(np.polyfit(scm, lymd, 2)[0]),
        "demerged_z": float(1.0 / np.polyfit(lxm, lymd, 1)[0]),
        "demerged_rms_pl": float(np.sqrt(np.mean((lymd - np.polyval(np.polyfit(lxm, lymd, 1), lxm))**2))),
    }
    print(f"  MC Boolean PL(z=6): raw z={mc_res['raw_z']:.2f} (c2={mc_res['raw_c2']:+.5f}) -> demerged z={mc_res['demerged_z']:.2f} (c2={mc_res['demerged_c2']:+.5f})")
    json.dump({"theorem2": thm2, "theorem2_tau_sweep": thm2_sweep, "analytic_pure_pl_with_merging": analytic_pl, "mc_boolean_disks": mc_res},
              open(os.path.join(base, "data", "boolean_control.json"), "w"), indent=2)


if __name__ == "__main__":
    main()
