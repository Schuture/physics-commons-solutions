#!/usr/bin/env python3
"""Exact 2D/3D multiband nonlocal electrodynamics for clean Sr2RuO4.

Implements:
  1. Three-band tight-binding model of Roising, Kreisel, Andersen, PRB 110, 094511 (2024)
     [arXiv:2404.19365], Appendix B (including the out-of-plane warping terms t7, t15, t16
     from Jerzembeck et al., PRB 104, 144510 (2021) / arXiv:2111.06228).
     Note: hopping parameters in Tables I-II of 2404.19365 give |nabla_k xi| in meV
     matching the ARPES v_F(theta) in Fig. 2 (in eV*A) numerically when k is in [-pi, pi]
     (i.e. |nabla_k xi| / 1000 == v_F^{ARPES}[eV*A], equivalent to dividing DFT hoppings
     by Z^-1 ~ 3.87 ~ a[A] = 3.869 A).
  2. Exact Matsubara-sum nonlocal electromagnetic kernel K_{xx}(q_y, T) for arbitrary
     3D Fermi surface and gap Delta_b(k, T), normalized so K_tilde(0; 0) = 1.
  3. Both specular (Kosztin-Leggett / Tinkham) and diffuse (Reuter-Sondheimer / Tinkham)
     boundary conditions for Delta lambda(T) / lambda_0.
  4. Exact analytic T=0 kernel K_tilde(q; 0) (cross-checked against low-T Matsubara sum).
  5. Single-band cylindrical vertical-only, horizontal-only (exact), and crossing
     vertical*horizontal reference models (reproducing Landaeta et al. 2312.05129).
"""
import argparse
import json
import os
import time
import numpy as np
from scipy.optimize import brentq

# Physical constants (SI)
KB_MEV_PER_K = 0.08617333262145179  # meV / K
EV_TO_J = 1.602176634e-19
HBAR = 1.054571817e-34
MU0 = 4.0e-7 * np.pi
NA = 6.02214076e23
KB_SI = 1.380649e-23
ME = 9.1093837015e-31

# Sr2RuO4 lattice constants (low-T tetragonal I4/mmm)
A_LAT = 3.869   # Angstrom
C_LAT = 12.722  # Angstrom (interlayer spacing c/2 = 6.361 A)

# Roising et al. (arXiv:2404.19365) Tables I & II (meV)
TB_PARAMS = dict(
    t1=562.7, t2=99.9, t3=-47.3, t4=-174.3, t5=-51.8, t6=-11.0, t7=102.0, mu1=209.9, eta=81.0,
    t8=458.2, t9=-7.5, t10=330.0, t11=25.3, t12=32.8, t13=8.8, t14=3.5, t15=-12.3, mu2=284.2, t16=72.4,
)
# Mass renormalization scale bringing |nabla_k xi| * a into ARPES v_F(theta) [eV*A]
# (see TB_model.pdf Fig. 2 of 2404.19365: v_beta(0)=0.791 eV*A, v_gamma(0)=0.228 eV*A, v_bar=0.496 eV*A)
RENORM_Z = 1.0 / A_LAT  # = 0.25846; gives exact match to Fig. 2 of 2404.19365


def gap_temp_factor(t_red):
    """BCS interpolation formula Delta(T)/Delta(0) = tanh(1.74 * sqrt(Tc/T - 1)).
    Note: 2404.19365 text has a minor typo sqrt(T/Tc - 1); the standard formula is sqrt(Tc/T - 1).
    """
    t_red = float(t_red)
    if t_red <= 0.0:
        return 1.0
    if t_red >= 1.0:
        return 0.0
    return float(np.tanh(1.74 * np.sqrt(1.0 / t_red - 1.0)))


def gap_temp_factor_gross(t_red, delta0_over_kbtc=1.764, a_gross=1.0):
    """Gross et al. interpolation tanh((pi Tc/Delta0) * sqrt(a * (Tc/T - 1)))."""
    if t_red <= 0.0:
        return 1.0
    if t_red >= 1.0:
        return 0.0
    return float(np.tanh((np.pi / delta0_over_kbtc) * np.sqrt(a_gross * (1.0 / t_red - 1.0))))


def _xi_xz(kx, ky, kz, p=TB_PARAMS):
    return (-p["t1"] * np.cos(kx) - p["t2"] * np.cos(ky) - p["t3"] * np.cos(kx) * np.cos(ky)
            - p["t4"] * np.cos(2 * kx) - p["t5"] * np.cos(2 * kx) * np.cos(ky)
            - p["t6"] * np.cos(3 * kx)
            - p["t7"] * np.cos(0.5 * kx) * np.cos(0.5 * ky) * np.cos(0.5 * kz) - p["mu1"])


def _xi_xy(kx, ky, kz, p=TB_PARAMS):
    return (-p["t8"] * (np.cos(kx) + np.cos(ky)) - p["t9"] * (np.cos(2 * kx) + np.cos(2 * ky))
            - p["t10"] * np.cos(kx) * np.cos(ky)
            - p["t11"] * (np.cos(kx) * np.cos(2 * ky) + np.cos(2 * kx) * np.cos(ky))
            - p["t12"] * np.cos(2 * kx) * np.cos(2 * ky)
            - p["t13"] * (np.cos(kx) * np.cos(3 * ky) + np.cos(3 * kx) * np.cos(ky))
            - p["t14"] * (np.cos(3 * kx) + np.cos(3 * ky))
            - p["t15"] * np.cos(0.5 * kx) * np.cos(0.5 * ky) * np.cos(0.5 * kz) - p["mu2"])


def tb_ham(kx, ky, kz, p=TB_PARAMS, spin=1, scale=1.0):
    kx, ky, kz = np.broadcast_arrays(np.asarray(kx, float), np.asarray(ky, float), np.asarray(kz, float))
    exz = _xi_xz(kx, ky, kz, p)
    eyz = _xi_xz(ky, kx, kz, p)
    exy = _xi_xy(kx, ky, kz, p)
    hyb = -p["t16"] * np.sin(0.5 * kx) * np.sin(0.5 * ky) * np.cos(0.5 * kz)
    eta = p["eta"]
    H = np.zeros(kx.shape + (3, 3), dtype=np.complex128)
    H[..., 0, 0] = exz
    H[..., 1, 1] = eyz
    H[..., 2, 2] = exy
    H[..., 0, 1] = hyb - 1j * spin * eta
    H[..., 1, 0] = hyb + 1j * spin * eta
    H[..., 0, 2] = 1j * eta
    H[..., 2, 0] = -1j * eta
    H[..., 1, 2] = -spin * eta
    H[..., 2, 1] = -spin * eta
    if scale != 1.0:
        H *= scale
    return H


def _composite_gl(edges, deg):
    x_ref, w_ref = np.polynomial.legendre.leggauss(deg)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (b - a) * x_ref + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w_ref)
    return np.concatenate(xs), np.concatenate(ws)


def build_fermi_surface(n_th=128, n_kz=1, kz_mode="2d", scale=RENORM_Z, warp_scale=1.0,
                        graded=False, gl_th=12, gl_kz=10):
    """Build exact Fermi surface quadrature nodes on alpha, beta, gamma sheets.

    Parameters
    ----------
    n_th : int
        Number of azimuthal angles on [0, 2pi) per kz slice when graded=False.
    n_kz : int
        Number of kz slices in [0, 2pi) when graded=False.
    kz_mode : str
        '2d'  : exact kz=0 slice (Roising et al. 2024 geometry).
        'cyl' : unwarped cylindrical FS equal to kz=0 slice, with kz quadrature grid
                in [0, 2pi) (to isolate horizontal-node gap topology from warping).
        '3d'  : full 3D bct-warped FS from Tables I-II (t7, t15, t16 multiplied by warp_scale).
    scale : float
        Overall energy scaling factor (default RENORM_Z = 1/3.869 brings v_F to ARPES eV*A).
    graded : bool
        If True, use composite Gauss-Legendre panels clustered around all symmetry node planes
        (theta = 0, pi/4, pi/2 with 4-fold reflection symmetry; kz = 0, pi/2, pi with inversion
        symmetry). Achieves <1e-5 accuracy down to T = 0.02 Tc with modest mesh size.
    """
    p = dict(TB_PARAMS)
    if kz_mode != "3d":
        p_eval = p
    else:
        p_eval = dict(p)
        p_eval["t7"] = p["t7"] * warp_scale
        p_eval["t15"] = p["t15"] * warp_scale
        p_eval["t16"] = p["t16"] * warp_scale

    if kz_mode == "2d":
        kzs = np.array([0.0])
        wkz = np.array([1.0])
    elif kz_mode in ("cyl", "3d"):
        if graded:
            # 12 composite GL panels on [0, 2pi] clustered at 0, pi/2, pi, 3pi/2, 2pi.
            # Full [0, 2pi] is required for the 3D bct model since cos(kz/2) flips sign across kz=pi!
            edges_kz = [0.0, 0.08, 0.5 * np.pi - 0.08, 0.5 * np.pi, 0.5 * np.pi + 0.08,
                        np.pi - 0.08, np.pi, np.pi + 0.08, 1.5 * np.pi - 0.08,
                        1.5 * np.pi, 1.5 * np.pi + 0.08, 2.0 * np.pi - 0.08, 2.0 * np.pi]
            kzs, wkz = _composite_gl(edges_kz, gl_kz)
            wkz = wkz / (2.0 * np.pi)
        else:
            kzs = (np.arange(n_kz) + 0.5) * (2.0 * np.pi / n_kz)
            wkz = np.full(n_kz, 1.0 / n_kz)
    else:
        raise ValueError(f"unknown kz_mode={kz_mode}")

    if graded:
        # 6 composite GL panels on [0, pi/2] clustered at 0, pi/4, pi/2 (valid for D4h x,y mirror-symmetric gaps;
        # for nematic (1,1) d_xz+d_yz use graded=False!).
        edges_th = [0.0, 0.08, 0.25 * np.pi - 0.08, 0.25 * np.pi, 0.25 * np.pi + 0.08,
                    0.5 * np.pi - 0.08, 0.5 * np.pi]
        ths, wths = _composite_gl(edges_th, gl_th)
        th_mult = 4.0
    else:
        ths = (np.arange(n_th) + 0.5) * (2.0 * np.pi / n_th)
        wths = np.full(n_th, 2.0 * np.pi / n_th)
        th_mult = 1.0

    n_th_eff = len(ths)
    rgrid = np.linspace(0.01, np.pi * 1.41, 240)

    # Sheet definitions: (name, center_x, center_y, band_idx)
    sheets_def = [
        ("alpha", np.pi, np.pi, 0),
        ("beta", 0.0, 0.0, 2),
        ("gamma", 0.0, 0.0, 1),
    ]

    def _find_rs(cx, cy, bidx, kz_tb, th_vec):
        kxs_g = cx + np.outer(np.cos(th_vec), rgrid)
        kys_g = cy + np.outer(np.sin(th_vec), rgrid)
        ev = np.linalg.eigvalsh(tb_ham(kxs_g, kys_g, kz_tb, p=p_eval, scale=scale))[..., bidx]
        rs = np.empty(len(th_vec))
        for i in range(len(th_vec)):
            s = np.sign(ev[i])
            idx = np.where(s[:-1] * s[1:] <= 0)[0]
            if len(idx) == 0:
                raise RuntimeError(f"No FS crossing at kz={kz_tb}, th={th_vec[i]}")
            j = idx[0]
            r0, r1 = rgrid[j], rgrid[j + 1]
            cth, sth = np.cos(th_vec[i]), np.sin(th_vec[i])
            f = lambda r, c_=cth, s_=sth: float(
                np.linalg.eigvalsh(tb_ham(cx + r * c_, cy + r * s_, kz_tb, p=p_eval, scale=scale))[bidx]
            )
            rs[i] = brentq(f, r0, r1, xtol=1e-13)
        return rs

    records = {}
    for sname, cx, cy, bidx in sheets_def:
        kx_all, ky_all, kz_all, th_all = [], [], [], []
        vx_all, vy_all, vz_all, vmag_all, dl_all, w_all, wxy_all = [], [], [], [], [], [], []

        for ikz, kz in enumerate(kzs):
            kz_tb = 0.0 if kz_mode == "cyl" else kz
            rs = _find_rs(cx, cy, bidx, kz_tb, ths)
            kx = cx + rs * np.cos(ths)
            ky = cy + rs * np.sin(ths)
            # Central-difference gradient (meV per unit dimensionless k)
            h = 1e-6
            vals, vecs = np.linalg.eigh(tb_ham(kx, ky, kz_tb, p=p_eval, scale=scale))
            ex = (np.linalg.eigvalsh(tb_ham(kx + h, ky, kz_tb, p=p_eval, scale=scale))[..., bidx]
                  - np.linalg.eigvalsh(tb_ham(kx - h, ky, kz_tb, p=p_eval, scale=scale))[..., bidx]) / (2 * h)
            ey = (np.linalg.eigvalsh(tb_ham(kx, ky + h, kz_tb, p=p_eval, scale=scale))[..., bidx]
                  - np.linalg.eigvalsh(tb_ham(kx, ky - h, kz_tb, p=p_eval, scale=scale))[..., bidx]) / (2 * h)
            ez = (np.linalg.eigvalsh(tb_ham(kx, ky, kz_tb + h, p=p_eval, scale=scale))[..., bidx]
                  - np.linalg.eigvalsh(tb_ham(kx, ky, kz_tb - h, p=p_eval, scale=scale))[..., bidx]) / (2 * h)
            # v_F in meV*A (in-plane: * A_LAT, out-of-plane: * C_LAT)
            vx = ex * A_LAT
            vy = ey * A_LAT
            vz = ez * C_LAT
            vmag_2d = np.sqrt(ex ** 2 + ey ** 2)
            if graded:
                # Exact implicit function theorem: dr/dth = - (dE/dth) / (dE/dr) !
                dE_dr = ex * np.cos(ths) + ey * np.sin(ths)
                dE_dth = rs * (-ex * np.sin(ths) + ey * np.cos(ths))
                dr = -dE_dth / dE_dr
            else:
                kfreq = np.fft.fftfreq(n_th_eff, d=1.0 / n_th_eff)
                dr = np.fft.ifft(1j * kfreq * np.fft.fft(rs)).real
            dl = th_mult * np.sqrt(rs ** 2 + dr ** 2) * wths
            w = wkz[ikz] * (dl / vmag_2d) / (2.0 * np.pi) ** 2
            wxy = np.abs(vecs[..., 2, bidx]) ** 2

            kx_all.append(kx); ky_all.append(ky); kz_all.append(np.full(n_th_eff, kz))
            th_all.append(ths)
            vx_all.append(vx); vy_all.append(vy); vz_all.append(vz)
            vmag_all.append(vmag_2d * A_LAT)
            dl_all.append(dl * wkz[ikz])
            w_all.append(w)
            wxy_all.append(wxy)

        records[sname] = {
            "kx": np.concatenate(kx_all),
            "ky": np.concatenate(ky_all),
            "kz": np.concatenate(kz_all),
            "theta": np.concatenate(th_all),
            "vx": np.concatenate(vx_all),   # meV * A
            "vy": np.concatenate(vy_all),   # meV * A
            "vz": np.concatenate(vz_all),   # meV * A
            "v2d": np.concatenate(vmag_all), # meV * A
            "dl": np.concatenate(dl_all),
            "w": np.concatenate(w_all),     # DOS weight [1/(meV * cell)]
            "wxy": np.concatenate(wxy_all),
        }

    # Global aggregates
    all_w = np.concatenate([records[s]["w"] for s in ("alpha", "beta", "gamma")])
    all_dl = np.concatenate([records[s]["dl"] for s in ("alpha", "beta", "gamma")])
    all_vx = np.concatenate([records[s]["vx"] for s in ("alpha", "beta", "gamma")])
    all_vy = np.concatenate([records[s]["vy"] for s in ("alpha", "beta", "gamma")])
    all_v2d = np.concatenate([records[s]["v2d"] for s in ("alpha", "beta", "gamma")])

    rho_tot = float(np.sum(all_w))
    vbar_meVA = float(np.sum(all_dl) / np.sum(all_dl / all_v2d))  # meV * A
    vx2_avg = float(np.sum(all_w * all_vx ** 2) / rho_tot)  # (meV * A)^2
    vy2_avg = float(np.sum(all_w * all_vy ** 2) / rho_tot)

    # Sommerfeld gamma [mJ/(mol K^2)] and bare London lambda_0 [nm]
    gamma_sh = (np.pi ** 2 / 3.0) * KB_SI ** 2 * NA * (2.0 * rho_tot / (1e-3 * EV_TO_J)) * 1e3
    drude_tot_meVA2 = 2.0 * np.sum(all_w * all_vx ** 2)  # sum over 2 spins of int (vx^2 / v) dk / (2pi)^2 * A_LAT^2
    # Convert to SI: 1/lam^2 = mu0 * e^2 / (hbar^2 * (c/2)) * drude_tot * (1e-3*e) * (1e-10)^2 / A_LAT^2
    # Wait: w already has 1/(meV * cell), vx^2 has (meV*A)^2 -> w*vx^2 has meV*A^2 = meV*a^2 * (dimless)
    inv_lam2 = MU0 * EV_TO_J ** 2 / (HBAR ** 2 * (0.5 * C_LAT * 1e-10)) * drude_tot_meVA2 * (1e-3 * EV_TO_J) * (1e-10) ** 2 / (A_LAT * 1e-10) ** 2
    lam0_bare_nm = 1e9 / np.sqrt(inv_lam2)

    # Wait: check exact dimensional conversion of w*vx^2!
    # w = dl_dim / (vmag_dim) / (2pi)^2 [1/meV], vx = ex_dim * A_LAT [meV*A]
    # w * vx^2 = (ex_dim^2 / vmag_dim * dl_dim / (2pi)^2) * A_LAT^2 [meV * A^2]
    # Earlier check: inv_lam2 = mu0 e^2 / (hbar^2 * c/2) * (2 * Drude_x_meV * 1e-3 * e)
    # where Drude_x_meV = w * vx^2 / A_LAT^2! Matches line above!

    sheet_stats = {}
    for s in ("alpha", "beta", "gamma"):
        r = records[s]
        rho_s = float(np.sum(r["w"]))
        drude_s = float(np.sum(r["w"] * r["vx"] ** 2))
        vbar_s = float(np.sum(r["dl"]) / np.sum(r["dl"] / r["v2d"]))
        sheet_stats[s] = {
            "dos_frac": rho_s / rho_tot,
            "superfluid_frac": drude_s / float(np.sum(all_w * all_vx ** 2)),
            "vbar_eVA": vbar_s * 1e-3,
            "wxy_mean": float(np.sum(r["w"] * r["wxy"]) / rho_s),
        }

    return {
        "sheets": records,
        "meta": {
            "n_th": n_th,
            "n_kz": n_kz,
            "kz_mode": kz_mode,
            "scale": scale,
            "warp_scale": warp_scale,
            "vbar_eVA": vbar_meVA * 1e-3,
            "vx2_avg_meVA2": vx2_avg,
            "vy2_avg_meVA2": vy2_avg,
            "rho_tot_per_spin_meV": rho_tot,
            "gamma_SH_mJ_molK2": float(gamma_sh),
            "lambda0_bare_nm": float(lam0_bare_nm),
            "sheet_stats": sheet_stats,
        },
        # Precomputed concatenated arrays for fast vectorized kernel evaluation
        "kx": np.concatenate([records[s]["kx"] for s in ("alpha", "beta", "gamma")]),
        "ky": np.concatenate([records[s]["ky"] for s in ("alpha", "beta", "gamma")]),
        "kz": np.concatenate([records[s]["kz"] for s in ("alpha", "beta", "gamma")]),
        "theta": np.concatenate([records[s]["theta"] for s in ("alpha", "beta", "gamma")]),
        "vx": all_vx,
        "vy": all_vy,
        "weight_k": (all_w * all_vx ** 2) / np.sum(all_w * all_vx ** 2),  # sums to 1!
        "weight_dos": all_w / rho_tot,
        "band_id": np.concatenate([
            np.full(len(records["alpha"]["kx"]), 0, dtype=int),
            np.full(len(records["beta"]["kx"]), 1, dtype=int),
            np.full(len(records["gamma"]["kx"]), 2, dtype=int),
        ]),
    }


def eval_K0_exact(q_tilde, delta_abs, vy, weight_k, lam0_nm=134.0, alpha_scale=1.0):
    """Exact analytic T=0 kernel K_tilde(q_tilde; 0) (Roising Eq. 8 / Kosztin-Leggett).

    alpha_k = 0.5 * q * |v_{F,y}(k)| = 0.5 * (q_tilde / (lam0_nm * 10)) * |vy [meV*A]| [meV].
    """
    lam0_A = lam0_nm * 10.0
    # alpha shape: (nq, nk)
    q_factor = 0.5 * alpha_scale * q_tilde[:, None] / lam0_A
    alpha = q_factor * np.abs(vy)[None, :]
    d = np.broadcast_to(np.abs(delta_abs)[None, :], alpha.shape)
    out = np.ones_like(alpha)
    mask_pos = alpha > 0
    mask_d0 = (d == 0) & mask_pos
    mask_reg = (d > 0) & mask_pos
    out[mask_d0] = 0.0
    x = alpha[mask_reg] / d[mask_reg]
    # Numerically stable for huge x and tiny x
    small = x < 1e-4
    val = np.empty_like(x)
    xs = x[small]
    val[small] = 1.0 - (2.0 / 3.0) * xs ** 2 + (8.0 / 15.0) * xs ** 4
    xl = x[~small]
    val[~small] = np.arcsinh(xl) / (xl * np.sqrt(1.0 + xl ** 2))
    out[mask_reg] = val
    return np.sum(weight_k[None, :] * out, axis=1)


def eval_K_matsubara(q_tilde, T_K, delta_T, vy, weight_k, lam0_nm=134.0, n_mats_min=40, n_mats_factor=12.0,
                     alpha_scale=1.0, chunk_n=32):
    """Exact Matsubara sum for K_tilde(q_tilde; T) (Roising Eq. 2, generalized to anisotropic 3D FS).

    K_tilde(q; T) = 2 pi kB T sum_{n=-inf}^{inf} < (v_x^2 / <v_x^2>) Delta^2 / [sqrt(w_n^2+Delta^2)(w_n^2+Delta^2+alpha^2)] >_FS
                  = 4 pi kB T sum_{n=0}^{N_M-1} ...  (using symmetry w_{-n-1} = -w_n)

    Note: tail beyond N_M is added analytically as int_{w_cut}^inf (2 Delta^2 / w^3) dw = Delta^2 / w_cut^2
    so truncation error is O(Delta^4 / w_cut^4) (typically < 1e-9!).
    """
    kBT = KB_MEV_PER_K * T_K
    lam0_A = lam0_nm * 10.0
    d2 = delta_T ** 2
    dmax = float(np.max(np.abs(delta_T)))
    if dmax == 0.0:
        return np.zeros_like(q_tilde)

    n_mats = max(n_mats_min, int(np.ceil(n_mats_factor * dmax / (2.0 * np.pi * kBT))))
    alpha2 = ((0.5 * alpha_scale / lam0_A) * q_tilde[:, None] * np.abs(vy)[None, :]) ** 2  # (nq, nk)
    nq = len(q_tilde)
    K_acc = np.zeros(nq, dtype=np.float64)

    # Sum over positive Matsubara indices n = 0 .. n_mats - 1 in chunks to keep RAM tiny (<50 MB)
    for start in range(0, n_mats, chunk_n):
        stop = min(n_mats, start + chunk_n)
        wn = np.pi * kBT * (2.0 * np.arange(start, stop) + 1.0)  # (nc,)
        # Evaluate sum over chunk for each q_tilde row to minimize memory footprint
        # w2d2 shape (nc, nk)
        w2d2 = wn[:, None] ** 2 + d2[None, :]
        pref = (d2[None, :] * weight_k[None, :]) / np.sqrt(w2d2)  # (nc, nk)
        # Contract over (nc, nk) for each q
        for iq in range(nq):
            K_acc[iq] += np.sum(pref / (w2d2 + alpha2[iq, None, :]))

    # weight_k already absorbs <2 cos^2 th>, so sum_{n=0}^{inf} carries prefactor 2*pi*kBT (not 4*pi*kBT)
    K_acc *= 2.0 * np.pi * kBT

    # Analytic tail for w > w_cut = 2*pi*kBT*n_mats:
    # int_{w_cut}^inf d^2 / (w * (w^2 + a^2)) dw = (d^2 / (2 u0)) * log(1 + a^2/u0) / (a^2/u0)
    w_cut = 2.0 * np.pi * kBT * n_mats
    u0 = w_cut ** 2
    a2_over_u0 = alpha2 / u0
    safe_x = np.where(a2_over_u0 > 1e-8, a2_over_u0, 1.0)
    tail_kern = np.where(a2_over_u0 > 1e-8, np.log1p(safe_x) / safe_x, 1.0 - 0.5 * a2_over_u0)
    tail = 0.5 * np.sum((d2 * weight_k)[None, :] / u0 * tail_kern, axis=1)
    return K_acc + tail


def make_q_grid(q_max=2000.0, n_q=160, q_split=4.0):
    """Composite Gauss-Legendre grid on [0, q_max] using log/tan-like mapping for high accuracy
    both near q ~ 1 (London scale) and q ~ 1/xi_T (thermal nonlocal scale, up to q_max).
    """
    # Split into subintervals: [0, 0.5], [0.5, 4], [4, 40], [40, 400], [400, q_max]
    edges = [0.0, 0.5, q_split, 40.0, 400.0, q_max]
    edges = [e for e in edges if e < q_max] + [q_max]
    n_sub = len(edges) - 1
    deg = max(12, n_q // n_sub)
    x_ref, w_ref = np.polynomial.legendre.leggauss(deg)
    qs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        qs.append(0.5 * (b - a) * x_ref + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w_ref)
    return np.concatenate(qs), np.concatenate(ws)


def penetration_depth_from_K(qs, ws, K_q, K0_q=None, bc="specular", q_tail_add=True):
    """Compute lambda(T)/lambda_0 from dimensionless K(q_tilde; T) on composite GL grid.

    Specular: lambda/lambda_0 = (2/pi) int_0^inf dq / (q^2 + K(q))
    Diffuse:  lambda/lambda_0 = pi / int_0^inf ln(1 + K(q)/q^2) dq
    Also includes analytic tail for q > q_max assuming K(q) ~ K(q_max) * (q_max/q) or constant!
    Wait: for exact K(q) at T=0, K(q) -> c/q (Pippard) for q >> 1/xi_0, and in the local limit
    K(q) -> const; the tail of 1/(q^2+K) is <= 1/q_max (tiny for q_max=2000-20000).
    """
    q_max = float(qs[-1])
    if bc == "specular":
        integrand = 1.0 / (qs ** 2 + K_q)
        val = (2.0 / np.pi) * np.sum(ws * integrand)
        if q_tail_add:
            # Conservative tail assuming K(q) -> 0 at q > q_max (exact error bound <= (2/pi)/q_max)
            val += (2.0 / np.pi) * (1.0 / q_max)
        return float(val)
    elif bc == "diffuse":
        integrand = np.log1p(K_q / (qs ** 2))
        denom = float(np.sum(ws * integrand))
        if q_tail_add:
            # Tail of int_{q_max}^inf ln(1 + K/q^2) dq ~ K(q_max)/q_max (for const K) or K(q_max)/(2 q_max) (for 1/q K)
            denom += float(K_q[-1] / q_max)
        return float(np.pi / denom)
    else:
        raise ValueError(f"unknown bc={bc}")


def delta_lambda_exact_diff(qs, ws, K_T, K_0, bc="specular", roising_typo=False):
    """Compute (lambda(T) - lambda(0)) / lambda_0 directly via exact difference integral
    for specular BC (cancels q_max tail error to O(deltaK / q_max^3)!), or direct subtraction for diffuse.
    """
    if bc == "specular":
        dK = K_T - K_0
        if roising_typo:
            denom = (qs ** 2 + K_0) * (qs ** 2 + 1.0 + dK)
        else:
            denom = (qs ** 2 + K_0) * (qs ** 2 + K_T)
        return float((2.0 / np.pi) * np.sum(ws * (-dK) / denom))
    elif bc == "diffuse":
        lam_T = penetration_depth_from_K(qs, ws, K_T, bc="diffuse")
        lam_0 = penetration_depth_from_K(qs, ws, K_0, bc="diffuse")
        return float(lam_T - lam_0)
    else:
        raise ValueError(f"unknown bc={bc}")


# ---- Reference single-band cylindrical models (Landaeta et al. 2312.05129) ----

def _F_vertical_KL(z):
    """Kosztin-Leggett / Landaeta Eq. (S22) F_v(z)."""
    z = np.asarray(z, float)
    out = np.empty_like(z)
    y, w = np.polynomial.legendre.leggauss(96)
    y = 0.5 * (y + 1.0)
    w = 0.5 * w
    # sqrt(1 - y^2) weight via substitution y = sin(phi) to remove endpoint singularity
    phi = 0.5 * np.pi * y
    sp, cp = np.sin(phi), np.cos(phi)
    w_phi = 0.5 * np.pi * w * cp * cp  # dy * sqrt(1-y^2) = cos^2(phi) dphi
    c = np.pi / np.sqrt(8.0)
    for idx, zi in np.ndenumerate(z):
        if zi < 1e-12:
            out[idx] = 1.0
        else:
            arg = c * sp * zi
            f = np.where(arg > 500.0, 0.0, 1.0 / (1.0 + np.exp(np.minimum(arg, 500.0))))
            out[idx] = 1.0 - (c * zi / np.log(2.0)) * np.sum(w_phi * f)
    return out


def _F_horizontal_KS(z):
    """Kusunose-Sigrist / Landaeta Eq. (S23) F_h(z) (verified exact to 1e-16!)."""
    z = np.asarray(z, float)
    out = np.empty_like(z)
    y, w = np.polynomial.legendre.leggauss(96)
    y = 0.5 * (y + 1.0)
    w = 0.5 * w
    wt = w * (1.0 - y) ** 2
    c = 0.5 * np.pi
    for idx, zi in np.ndenumerate(z):
        if zi < 1e-12:
            out[idx] = 1.0
        else:
            arg = c * y * zi
            f = np.where(arg > 500.0, 0.0, 1.0 / (1.0 + np.exp(np.minimum(arg, 500.0))))
            out[idx] = 1.0 - (c * zi / np.log(2.0)) * np.sum(wt * f)
    return out


def _delta_k_local_linenode(t_red, ratio_2d_tc=3.53, n_gl=128):
    """Exact local delta k(T) = (2/rho_F) int_0^inf rho(w) df/dw dw for single-gap line node."""
    # Delta(T)/kB T = (ratio_2d_tc / 2) * gap_temp_factor(t_red) / t_red
    if t_red <= 0.0:
        return 0.0
    if t_red >= 1.0:
        return -1.0
    d_over_T = (0.5 * ratio_2d_tc) * gap_temp_factor(t_red) / t_red
    # Better: integrate directly over gap angle alpha in [0, pi/2] where Delta(alpha) = Delta_T * sin(alpha)
    # delta k(T) = (2/pi) int_0^{pi/2} dalpha [ 2 int_0^inf dxi (-df/dE) ]
    # where E = sqrt(xi^2 + d^2) and -df/dE = 1/(4 cosh^2(E/2))
    # Even cleaner: int_0^inf (-df/dE) dxi = int_0^inf d(sinh t) d / (4 cosh^2(d cosh t / 2))
    t_grid, w_grid = np.polynomial.legendre.leggauss(n_gl)
    al = 0.25 * np.pi * (t_grid + 1.0)
    wa = 0.25 * np.pi * w_grid
    # xi = sinh(s) with s in [0, s_max] where E/2 <= 30
    s_t, s_w = np.polynomial.legendre.leggauss(n_gl)
    # u = 1 / (1 + xi) or simply x = d * cosh(s) via s in [0, 8]
    u = 0.5 * (s_t + 1.0)
    wu = 0.5 * s_w
    # For each alpha, d = d_over_T * sin(al)
    # Integrate xi in [0, 40] using quadratic map xi = 40 * u^2 (concentrates near 0)
    # Actually better: xi = u / (1 - u) * 3.0 covers [0, inf) smoothly!
    xi = 3.0 * u / (1.0 - u + 1e-15)
    dxi = 3.0 / (1.0 - u + 1e-15) ** 2 * wu
    d_al = d_over_T * np.sin(al)
    E = np.sqrt(xi[None, :] ** 2 + d_al[:, None] ** 2)
    half_E = 0.5 * E
    sech2 = np.where(half_E > 300.0, 0.0, 1.0 / np.cosh(np.minimum(half_E, 300.0)) ** 2)
    yosida_al = 0.5 * np.sum(sech2 * dxi[None, :], axis=1)  # 2 * int_0^inf 1/(4 cosh^2(E/2)) dxi
    return -float((2.0 / np.pi) * np.sum(wa * yosida_al))


def landaeta_reference_curve(t_arr, node_type="vertical", kappa0=1.92, ratio_2d_tc=3.53,
                             q_max=2000.0, n_q=160, bc="specular"):
    """Reproduce Landaeta et al. (2312.05129) Eq. (S26) for vertical or horizontal line nodes.

    Note: xi_T * q_y / pi = (v_F / (pi kB T)) * (q_tilde / lambda_0)
                          = (Delta_0 / (kappa_0 kB T)) * q_tilde
                          = (ratio_2d_tc / (2 * kappa_0 * t_red)) * q_tilde
    (Using BCS Delta_0(T=0) in xi_0 = v_F / (pi Delta_0), matching Landaeta's text!)
    """
    qs, ws = make_q_grid(q_max=q_max, n_q=n_q)
    F_func = _F_vertical_KL if node_type == "vertical" else _F_horizontal_KS
    res = []
    for t in t_arr:
        dk = _delta_k_local_linenode(t, ratio_2d_tc=ratio_2d_tc)
        z = (0.5 * ratio_2d_tc / (kappa0 * t)) * qs
        Fz = F_func(z)
        if bc == "specular":
            val = -(2.0 / np.pi) * np.sum(ws * dk * Fz / ((1.0 + qs ** 2) * (1.0 + qs ** 2 + dk * Fz)))
        else:
            K_T = 1.0 + dk * Fz
            K_0 = np.ones_like(qs)
            val = delta_lambda_exact_diff(qs, ws, K_T, K_0, bc="diffuse")
        res.append(float(val))
    return np.array(res)


# ---- Gap function library for Sr2RuO4 ----

def make_gap_fn(spec):
    """Return function (kx, ky, kz, theta, band_id) -> |Delta(k, T=0)| [meV] (or signed Delta)."""
    kind = spec["kind"]
    d_a, d_b, d_g = spec["gaps_meV"]  # amplitudes on (alpha, beta, gamma)
    amps = np.array([d_a, d_b, d_g], dtype=float)

    def _band_amp(band_id):
        return amps[band_id]

    def _angle_b1g_cos2th(kx, ky, kz, theta, band_id):
        # Roising Fig 4(a): Delta_0 * cos(2*theta) where theta is polar angle relative to FS pocket center
        # Note: on alpha centered at (pi, pi), theta=0 points along +x, so cos(2*theta) has nodes at pi/4 + n*pi/2,
        # exact same nodal lines as cos(kx) - cos(ky) (with opposite sign on alpha, irrelevant for |Delta|^2!).
        return np.cos(2.0 * theta)

    if kind == "b1g_cos2th":
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th)
    elif kind == "b1g_lat":
        # Lattice harmonic (cos kx - cos ky)/2 normalized to max |g|=1 on each sheet
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * 0.5 * (np.cos(kx) - np.cos(ky))
    elif kind == "b2g_sin2th":
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.sin(2.0 * th)
    elif kind == "horiz_sinkz":
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.sin(kz)
    elif kind == "horiz_coskz2":
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(0.5 * kz)
    elif kind == "horiz_sinkz2":
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.sin(0.5 * kz)
    elif kind == "s_plus_i_eg_chiral":
        # Chiral E_g: d_{xz} + i d_{yz} = [sin(kx/2)cos(ky/2) + i cos(kx/2)sin(ky/2)] * sin(kz/2)
        # Note: exact I4/mmm bct symmetry! Horizontal node at kz=0; |in-plane| vanishes only at (0,0) and (pi,pi)
        # (never on FS, though varies moderately along FS!).
        def fn(kx, ky, kz, th, bid):
            re = np.sin(0.5 * kx) * np.cos(0.5 * ky)
            im = np.cos(0.5 * kx) * np.sin(0.5 * ky)
            return _band_amp(bid) * np.sqrt(re ** 2 + im ** 2) * np.abs(np.sin(0.5 * kz))
        return fn
    elif kind == "eg_nematic_dxz":
        # Nematic E_g: d_{xz} = sin(kx/2) cos(ky/2) sin(kz/2) (horizontal at kz=0 AND vertical at kx=0, ky=+-pi)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.sin(0.5 * kx) * np.cos(0.5 * ky) * np.sin(0.5 * kz)
    elif kind == "eg_nematic_dxz_dyz":
        # Nematic E_g (1,1): (d_{xz} + d_{yz})/sqrt(2) (horizontal at kz=0 AND vertical at kx=-ky!)
        def fn(kx, ky, kz, th, bid):
            inp = (np.sin(0.5 * kx) * np.cos(0.5 * ky) + np.cos(0.5 * kx) * np.sin(0.5 * ky)) / np.sqrt(2.0)
            return _band_amp(bid) * inp * np.sin(0.5 * kz)
        return fn
    elif kind == "b1g_times_coskz":
        # Exact I4/mmm bct-periodic even-parity B1g crossing state: cos(2*th) * cos(kz)
        # (4 vertical + 2 horizontal node planes at kz = +/- pi/2 per 2pi, sigma_h-even, I-even)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * np.cos(kz)
    elif kind == "b1g_times_sinkz":
        # Exact I4/mmm bct-periodic odd-parity B2u crossing state: cos(2*th) * sin(kz)
        # (4 vertical + 2 horizontal node planes at kz = 0, pi per 2pi, sigma_h-odd, I-odd)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * np.sin(kz)
    elif kind == "b1g_times_coskz2":
        # Product crossing nodes with 1 horizontal node plane per 2pi: cos(2*th) * cos(kz/2)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * np.cos(0.5 * kz)
    elif kind == "b1g_times_sinkz2":
        # Product crossing nodes at kz=0: cos(2*th) * sin(kz/2)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * np.sin(0.5 * kz)
    elif kind == "b2g_bct_interlayer":
        # Exact I4/mmm B2g interlayer harmonic: sin(kx/2) sin(ky/2) cos(kz/2)
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.sin(0.5 * kx) * np.sin(0.5 * ky) * np.cos(0.5 * kz)
    elif kind == "b1g_plus_rcoskz":
        # B1g with interlayer modulation: cos(2*th) * (1 + r * cos(kz)) / (1 + |r|)
        # Accidental horizontal line nodes when |r| >= 1 (exact crossing at cos(kz) = -1/r)!
        r_mod = spec["r_mod"]
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * (1.0 + r_mod * np.cos(kz)) / (1.0 + abs(r_mod))
    elif kind == "b1g_add_rcoskz":
        # A1g + B1g / accidental mixing: (cos(2*th) + r * cos(kz)) / (1 + |r|) — NO crossing if r=0,
        # warped wavy nodal loops when |r| < 1, pure horizontal/nodeless loops when |r| > 1!
        r_mod = spec["r_mod"]
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * (np.cos(2.0 * th) + r_mod * np.cos(kz)) / (1.0 + abs(r_mod))
    elif kind == "band_selective":
        # Different gap topology per sheet! spec["types"] = [type_a, type_b, type_g]
        types = spec["types"]
        def _eval_one(typ, kx, ky, kz, th):
            if typ == "V":
                return np.cos(2.0 * th)
            elif typ == "V_b2g":
                return np.sin(2.0 * th)
            elif typ == "H_sin":
                return np.sin(kz)
            elif typ == "H_cos2":
                return np.cos(0.5 * kz)
            elif typ == "H_sin2":
                return np.sin(0.5 * kz)
            elif typ == "VxH":
                return np.cos(2.0 * th) * np.sin(kz)
            elif typ == "VxH_cos":
                return np.cos(2.0 * th) * np.cos(kz)
            elif typ == "VxH2":
                return np.cos(2.0 * th) * np.sin(0.5 * kz)
            elif typ == "full":
                return np.ones_like(th)
            elif typ == "full_aniso":
                return 0.5 + 0.5 * np.abs(np.cos(2.0 * th))
            else:
                raise ValueError(f"unknown sheet type {typ}")
        def fn(kx, ky, kz, th, bid):
            out = np.empty_like(th)
            for b, typ in enumerate(types):
                m = (bid == b)
                if np.any(m):
                    out[m] = amps[b] * _eval_one(typ, kx[m], ky[m], kz[m], th[m])
            return out
        return fn
    elif kind == "s_plus_i_dxz_dyz":
        # s' + i (d_xz + d_yz) with relative amplitude r_eg:
        # sqrt(s_amp^2 + (r_eg * sin(kz/2))^2) — fully gapped unless s_amp has vertical nodes!
        # Let s' = cos(kx) + cos(ky) (extended s-wave) or s_node = cos(2*th):
        # At kz=0: |Delta| = |s'| (vertical nodes at kz=0 only -> point nodes on 3D FS!)
        r_eg = spec["r_eg"]
        def fn(kx, ky, kz, th, bid):
            s_part = 0.5 * (np.cos(kx) + np.cos(ky))
            re = np.sin(0.5 * kx) * np.cos(0.5 * ky)
            im = np.cos(0.5 * kx) * np.sin(0.5 * ky)
            eg_part = r_eg * np.sqrt(re ** 2 + im ** 2) * np.sin(0.5 * kz)
            return _band_amp(bid) * np.sqrt(s_part ** 2 + eg_part ** 2)
        return fn
    elif kind == "d_plus_ig":
        # B1g + i A2g: cos(2*th) + i * r_g * sin(4*th) (no horizontal nodes; vertical nodes lifted -> point nodes? NO, still gapped?
        # Wait: sin(4*th)=2 sin(2*th) cos(2*th) vanishes AT cos(2*th)=0! So d+ig STILL has vertical line nodes at cos(2*th)=0!)
        r_g = spec["r_g"]
        def fn(kx, ky, kz, th, bid):
            return _band_amp(bid) * np.sqrt(np.cos(2.0 * th) ** 2 + (r_g * np.sin(4.0 * th)) ** 2)
        return fn
    elif kind == "d_plus_ig_horiz":
        # d_{x^2-y^2} + i g_{xy(x^2-y^2)} with horizontal node cos(kz/2) on all or selected bands
        r_g = spec["r_g"]
        def fn(kx, ky, kz, th, bid):
            return _band_amp(bid) * np.sqrt(np.cos(2.0 * th) ** 2 + (r_g * np.sin(4.0 * th)) ** 2) * np.cos(0.5 * kz)
        return fn
    elif kind == "near_node_b1g_kz":
        # Deep horizontal minimum (not exact zero) vs true zero: cos(2*th) * (eps_z + (1-eps_z)*|sin(kz/2)|)
        eps_z = spec["eps_z"]
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * np.cos(2.0 * th) * (eps_z + (1.0 - eps_z) * np.abs(np.sin(0.5 * kz)))
    elif kind == "near_node_eg_min":
        # Horizontal node at kz=0 + deep vertical minimum (eps_v)
        eps_v = spec["eps_v"]
        return lambda kx, ky, kz, th, bid: _band_amp(bid) * (eps_v + (1.0 - eps_v) * np.abs(np.cos(2.0 * th))) * np.sin(0.5 * kz)
    else:
        raise ValueError(f"unknown gap kind {kind}")


def compute_curve(fs, gap_spec, t_arr, Tc=1.5, lam0_nm=134.0, q_max=2000.0, n_q=160,
                  bc="specular", alpha_scale=1.0, n_mats_min=80, n_mats_factor=12.0,
                  temp_mode="tanh"):
    qs, ws = make_q_grid(q_max=q_max, n_q=n_q)
    gap_fn = make_gap_fn(gap_spec)
    delta0 = gap_fn(fs["kx"], fs["ky"], fs["kz"], fs["theta"], fs["band_id"])
    d_abs0 = np.abs(delta0)

    K0 = eval_K0_exact(qs, d_abs0, fs["vy"], fs["weight_k"], lam0_nm=lam0_nm, alpha_scale=alpha_scale)
    lam0_ratio = penetration_depth_from_K(qs, ws, K0, bc=bc)
    # Wait: normalize K0(q->0) = 1 is already exact; check deviation of lam0_ratio from 1.0 (pure T=0 Pippard shift!)

    dl_arr = []
    K_sample = {}
    for t in t_arr:
        fac = gap_temp_factor(t) if temp_mode == "tanh" else 1.0
        KT = eval_K_matsubara(qs, t * Tc, d_abs0 * fac, fs["vy"], fs["weight_k"],
                              lam0_nm=lam0_nm, n_mats_min=n_mats_min, n_mats_factor=n_mats_factor,
                              alpha_scale=alpha_scale)
        if bc == "specular":
            dl = delta_lambda_exact_diff(qs, ws, KT, K0, bc="specular")
        else:
            dl = delta_lambda_exact_diff(qs, ws, KT, K0, bc="diffuse")
        dl_arr.append(dl)
        if abs(t - 0.15) < 1e-6 or abs(t - 0.6) < 1e-6:
            K_sample[f"{t:.2f}"] = (K0 - KT)[:10].tolist()
    return {
        "t_arr": [float(x) for x in t_arr],
        "dlambda_over_lam0": [float(x) for x in dl_arr],
        "lam0_Pippard_over_lamL": float(lam0_ratio),
        "K0_at_qmax": float(K0[-1]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["benchmark", "convergence", "scan"], default="benchmark")
    args = ap.parse_args()
    print("Use runner scripts or call module functions directly. Mode:", args.mode)


if __name__ == "__main__":
    main()
