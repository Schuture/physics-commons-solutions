"""Independent exact analytical 3-layer planar anisotropic Green's function
and Lifshitz reflection cross-check for piecewise-constant slab models
(M0_bulk, M1_graphene_step, M3_fumagalli_aniso, M3b_fumagalli_iso, M5_uniform_aniso).

Used to cross-verify the finite-volume Takahashi/Usmani tridiagonal solver
in vpb_aniso_solver.py at constant (PB/DH) screening kappa_b in the core and
zero screening in the excluded interfacial layers of thickness h_i on each side.

Geometry (symmetric about z=0):
  |z| > h/2:           wall permittivity eps_w (isotropic Laplace)
  h_c/2 < |z| < h/2:   dead layer (eps_par_i, eps_perp_i), kappa_i = 0
  |z| < h_c/2:         core (eps_par_c, eps_perp_c), kv2_c = eps_b * kD^2
where h_c = h - 2 * h_i.
"""

from __future__ import annotations
import numpy as np
from scipy.special import roots_legendre
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dielectric_models import bjerrum_nm, debye_nm, eps_bulk_gp
from vpb_aniso_solver import _solve_tridiag_green_and_logdet, _transfer_reflection_half_slit


def exact_3layer_reflection_and_G00(
    k: float, h_nm: float, h_i: float, eps_w: float,
    ep_i: float, ez_i: float, ep_c: float, ez_c: float, kv2_c: float
) -> tuple[float, float, float]:
    """Return (R_midplane, q_c, G_hat_00_minus_G_free) for exact 3-layer slab.

    At z = h/2 (dead-layer/wall interface), continuity of phi and eps_perp dphi/dz
    with decaying wall mode e^{-k(z - h/2)} yields reflection coefficient in dead layer:
        r_iw = (ez_i * q_i - eps_w * k) / (ez_i * q_i + eps_w * k)  (or -1 if eps_w=inf)
    where q_i = sqrt(ep_i / ez_i) * k.

    Propagating through dead layer of thickness h_i gives the effective surface
    admittance Y_i = -(ez_i * phi'(h_c/2)) / phi(h_c/2) at the core/dead-layer boundary:
        phi(z) = e^{-q_i (z - h_c/2)} + r_iw e^{-2 q_i h_i} e^{+q_i (z - h_c/2)}
        => Y_i = ez_i * q_i * (1 - r_iw e^{-2 q_i h_i}) / (1 + r_iw e^{-2 q_i h_i}).
    (Check: h_i = 0 => Y_i = eps_w * k! EXACT!)

    At core/dead-layer boundary z = h_c/2, continuity gives the reflection coefficient
    of core wave e^{q_c (z - h_c/2)} into e^{-q_c (z - h_c/2)}:
        r_eff = (ez_c * q_c - Y_i) / (ez_c * q_c + Y_i).
    Therefore at midplane z = 0:
        R_mid = r_eff * exp(-q_c * h_c)
        G_hat(0,0) - G_free = (1 / (2 * ez_c * q_c)) * 2 * R_mid / (1 - R_mid).
    Check sign for metal wall (eps_w = inf, h_i = 0):
        Y_i = inf => r_eff = -1 => R_mid = -e^{-q_c h} => G_00 - G_free < 0 (attractive!).
    Check sign for low-eps wall (eps_w = 4, eps_c = 78, h_i = 0, kD=0):
        Y_i = 4k => r_eff = (78-4)/(78+4) = +gamma => R_mid = +gamma e^{-kh} => G_00 - G_free > 0 (repulsive!).
    """
    h_c = h_nm - 2.0 * h_i
    q_c = float(np.sqrt((ep_c * k**2 + kv2_c) / ez_c))
    if h_i <= 0.0:
        Y_i = np.inf if np.isinf(eps_w) else eps_w * k
    else:
        q_i = float(np.sqrt(ep_i / ez_i) * k)
        if k == 0.0:
            Y_i = 0.0
        else:
            r_iw = -1.0 if np.isinf(eps_w) else (ez_i * q_i - eps_w * k) / (ez_i * q_i + eps_w * k)
            ex_i = np.exp(-2.0 * q_i * h_i)
            Y_i = ez_i * q_i * (1.0 - r_iw * ex_i) / (1.0 + r_iw * ex_i)

    if np.isinf(Y_i):
        r_eff = -1.0
    else:
        r_eff = (ez_c * q_c - Y_i) / (ez_c * q_c + Y_i)
    R_mid = float(r_eff * np.exp(-q_c * h_c))
    G_ex = float((1.0 / (ez_c * q_c)) * R_mid / (1.0 - R_mid))
    return R_mid, q_c, G_ex


def compare_exact_vs_fv():
    """Compare exact analytical 3-layer integrals (u_img_mid, Pi_fl) against
    the finite-volume tridiagonal solver for sharp Fumagalli anisotropic and
    isotropic dead layers (h_i = 0.71 nm, eps_perp,i = 2.1, eps_w = 4.0).
    """
    c_M = 0.1
    eb = eps_bulk_gp(c_M, "NaCl")
    lD = debye_nm(c_M, eb)
    kD = 1.0 / lD
    lB_vac = bjerrum_nm(1.0)
    h_nm = 3.0
    h_i = 0.71
    ew = 4.0
    kv2_c = eb * kD**2

    nodes, weights = roots_legendre(96)
    k_max = 40.0
    ks = 0.5 * k_max * (nodes + 1.0)
    ws = 0.5 * k_max * weights

    print("=== EXACT ANALYTIC 3-LAYER vs FINITE-VOLUME (c=0.1 M, h=3.0 nm, h_i=0.71 nm, ew=4.0) ===")
    for label, ep_i in [("Fumagalli_aniso (ep_i=eps_b, ez_i=2.1)", eb),
                        ("Fumagalli_iso   (ep_i=2.1,   ez_i=2.1)", 2.1)]:
        ez_i = 2.1
        u_ana = 0.0
        Pi_fl_ana = 0.0
        for kv, wv in zip(ks, ws):
            Rm, qc, Gex = exact_3layer_reflection_and_G00(kv, h_nm, h_i, ew, ep_i, ez_i, eb, eb, kv2_c)
            u_ana += wv * kv * Gex
            Pi_fl_ana -= wv * kv * qc * (Rm**2 / (1.0 - Rm**2)) / (2.0 * np.pi)
        u_ana *= lB_vac

        # Compare against finite-volume solver with exact piecewise layers on aligned grid
        # h = 3.0, h_i = 0.71 -> use dz = 0.01 (n_z = 300: 71 dead-layer cells, 158 core cells, 71 dead-layer cells!)
        n_z = 300
        dz = h_nm / n_z
        zc = -0.5 * h_nm + (np.arange(n_z) + 0.5) * dz
        zf = -0.5 * h_nm + np.arange(n_z + 1) * dz
        dc = 0.5 * h_nm - np.abs(zc)
        df = 0.5 * h_nm - np.abs(zf)
        ep_c = np.where(dc < h_i, ep_i, eb)
        ez_f = np.where(df < h_i - 1e-12, ez_i, np.where(df > h_i + 1e-12, eb, 2.0 / (1.0 / ez_i + 1.0 / eb)))
        kv2 = np.where(dc < h_i, 0.0, kv2_c)
        u_fv = 0.0
        Pi_fl_fv = 0.0
        for kv, wv in zip(ks, ws):
            db = ep_c * kv**2 + kv2
            gd, _ = _solve_tridiag_green_and_logdet(dz, ez_f, db, kv, ew)
            gl = 1.0 / np.sqrt(4.0 * eb * db[n_z // 2] + (db[n_z // 2] * dz)**2)
            u_fv += wv * kv * (0.5 * (gd[n_z // 2 - 1] + gd[n_z // 2]) - gl)
            Rm, qe = _transfer_reflection_half_slit(dz, ez_f, db, kv, ew)
            Pi_fl_fv -= wv * kv * qe * (Rm**2 / (1.0 - Rm**2)) / (2.0 * np.pi)
        u_fv *= lB_vac

        print(f"  {label}:")
        print(f"    u_img_mid: exact={u_ana:.8e}, FV(dz=0.01)={u_fv:.8e}, rel_err={abs(u_fv-u_ana)/abs(u_ana):.2e}")
        print(f"    Pi_fl:     exact={Pi_fl_ana:.8e}, FV(dz=0.01)={Pi_fl_fv:.8e}, rel_err={abs(Pi_fl_fv-Pi_fl_ana)/abs(Pi_fl_ana):.2e}")

    # Also highlight the EXACT eps_par_i sensitivity of u_img_mid and Pi_fl across h = 2..6 nm!
    print("\n=== EXACT 3-LAYER ANISOTROPY EFFECT (ep_i = eps_b vs ep_i = 2.1, ez_i = 2.1, h_i = 0.71 nm, ew = 4.0) ===")
    for h in [2.0, 2.5, 3.0, 4.0, 5.0, 6.0]:
        vals = {}
        for tag, ep_i in [("aniso", eb), ("iso", 2.1)]:
            ua, pa = 0.0, 0.0
            for kv, wv in zip(ks, ws):
                Rm, qc, Gex = exact_3layer_reflection_and_G00(kv, h, h_i, ew, ep_i, 2.1, eb, eb, kv2_c)
                ua += wv * kv * Gex
                pa -= wv * kv * qc * (Rm**2 / (1.0 - Rm**2)) / (2.0 * np.pi)
            vals[tag] = (ua * lB_vac, pa)
        print(f"  h={h:.1f} nm: u_img(aniso/iso)=({vals['aniso'][0]:.3e} / {vals['iso'][0]:.3e}), "
              f"ratio={vals['aniso'][0]/vals['iso'][0]:.3f}; Pi_fl(aniso/iso)=({vals['aniso'][1]:.3e} / {vals['iso'][1]:.3e}), ratio={vals['aniso'][1]/vals['iso'][1]:.3f}")


if __name__ == "__main__":
    compare_exact_vs_fv()
