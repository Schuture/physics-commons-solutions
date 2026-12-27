#!/usr/bin/env python3
"""
Master self-contained reproduction script for PC-008020:
"Superconductivity of La0.8Ca0.2NiO2 at a dx2-y2-band hole density where cuprates are overdoped"

Reproduces all numerical tables, limiting-case checks, and convergence tables
(including one size/cutoff beyond reported production values) and writes
submission/PC-008020/summary_results.json.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-008020/run_all.py
"""
import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

from flex_engine import make_wn_pos, run_flex_generic, compute_chi0_dd
from ed_engine import (
    solve_hubbard_ed,
    build_emery_2x2_hole_tmat,
    build_emery_ni2o7_hole_tmat,
    build_ds_cluster_tmat,
    compute_dwave_pair_corr_ed,
)

# ==================== PUBLISHED AB INITIO PARAMETERS ====================
# Sun et al. (arXiv:2403.07344, Sci. Adv. 2025, Table S1, eV) for La0.8Sr0.2NiO2
SUN2025_EV = dict(
    td100=-0.384, td110=0.053, td200=-0.057,
    Eds=1.077, ts100=0.004, ts110=-0.050, ts101=-0.199, ts111=0.077, ts001=-0.126,
    tds100=0.088, tds200=0.028,
)
T_SUN = 0.384
SUN2025_T = {k: v / T_SUN for k, v in SUN2025_EV.items()}

# Botana & Norman (arXiv:1908.10946, PRX 2020, Table I & II, eV)
BN2020_LANIO2_1B = dict(t0=0.249, t1=-0.368, t2=0.092, t3=-0.043, t4=-0.248, t5=0.067)
BN2020_CACUO2_1B = dict(t0=0.201, t1=-0.460, t2=0.099, t3=-0.073, t4=-0.221, t5=0.050)
BN2020_CACUO2_DP = dict(Delta_pd=2.69, t_pd=1.20, t_pp=0.53)
BN2020_LANIO2_DP = dict(Delta_pd=4.39, t_pd=1.23, t_pp=0.59)


# ==================== MODULE 1: 3D LUTTINGER & ARPES k_z ====================
def sun_bands_3d(kx, ky, kz, p=SUN2025_EV, dEds=0.0, scale_V=1.0):
    cx, cy, cz = np.cos(kx), np.cos(ky), np.cos(kz)
    c2x, c2y = np.cos(2.0 * kx), np.cos(2.0 * ky)
    ed = 2.0 * p["td100"] * (cx + cy) + 4.0 * p["td110"] * cx * cy + 2.0 * p["td200"] * (c2x + c2y)
    es = (
        p["Eds"] + dEds
        + 2.0 * p["ts100"] * (cx + cy) + 2.0 * p["ts001"] * cz
        + 4.0 * p["ts110"] * cx * cy + 4.0 * p["ts101"] * (cx + cy) * cz
        + 8.0 * p["ts111"] * cx * cy * cz
    )
    v_xy = scale_V * (2.0 * p["tds100"] * (cx - cy) + 2.0 * p["tds200"] * (c2x - c2y))
    v2 = (v_xy ** 2) * 2.0 * (1.0 + cz)
    avg, diff = 0.5 * (ed + es), 0.5 * (ed - es)
    rad = np.sqrt(diff ** 2 + v2)
    srad = np.where(rad > 1e-15, rad, 1.0)
    wdm = np.where(rad > 1e-15, 0.5 * (1.0 - diff / srad), np.where(diff <= 0, 1.0, 0.0))
    return avg - rad, avg + rad, wdm, 1.0 - wdm


def bn_band_3d(kx, ky, kz, p):
    cx, cy = np.cos(kx), np.cos(ky)
    wt = 0.25 * (cx - cy) ** 2
    return (
        p["t0"] + 2.0 * p["t1"] * (cx + cy) + 4.0 * p["t2"] * cx * cy
        + 2.0 * p["t3"] * (np.cos(2.0 * kx) + np.cos(2.0 * ky))
        + p["t4"] * wt * np.cos(kz) + p["t5"] * wt * np.cos(2.0 * kz)
    )


def extract_luttinger_mdc(A_2d, kxy):
    k_ext = np.concatenate([kxy - 2 * np.pi, kxy, kxy + 2 * np.pi])
    interp = RegularGridInterpolator((k_ext, k_ext), np.tile(A_2d, (3, 3)), method="linear")
    n_th = 64
    thetas = (np.arange(n_th) + 0.5) * (np.pi / 4.0 / n_th)
    area_oct = 0.0
    for th in thetas:
        rs = np.linspace(0.05, np.pi / np.cos(th), 200)
        pts = np.column_stack([np.pi - rs * np.cos(th), np.pi - rs * np.sin(th)])
        r_kf = rs[np.argmax(interp(pts))]
        area_oct += 0.5 * (r_kf ** 2) * (np.pi / 4.0 / n_th)
    return float(2.0 * (8.0 * area_oct) / ((2.0 * np.pi) ** 2))


def analyze_luttinger_modelA(x, nxy=128, nz=64, do_arpes=True):
    kxy = (np.arange(nxy) + 0.5) * (2.0 * np.pi / nxy)
    kz = (np.arange(nz) + 0.5) * (2.0 * np.pi / nz)
    KX, KY, KZ = np.meshgrid(kxy, kxy, kz, indexing="ij")
    em, ep, wdm, wdp = sun_bands_3d(KX, KY, KZ)
    mu = brentq(lambda m: 2.0 * ((em < m).mean() + (ep < m).mean()) - (1.0 - x), -3.0, 3.0, xtol=1e-12)
    om, op = (em < mu), (ep < mu)
    ne_a = 2.0 * float((om & (wdm >= 0.5)).mean() + (op & (wdp >= 0.5)).mean())
    ne_b = 2.0 * float((om & (wdm < 0.5)).mean() + (op & (wdp < 0.5)).mean())
    nh_a = 2.0 - ne_a
    nh_d_orb = 2.0 - 2.0 * float((om * wdm).mean() + (op * wdp).mean())
    ns_orb = 2.0 * float((om * (1.0 - wdm)).mean() + (op * (1.0 - wdp)).mean())

    KX2, KY2 = np.meshgrid(kxy, kxy, indexing="ij")
    slices = {}
    for kf in [0.0, 0.5, 1.0]:
        em2, ep2, wdm2, wdp2 = sun_bands_3d(KX2, KY2, np.full_like(KX2, kf * np.pi))
        om2, op2 = (em2 < mu), (ep2 < mu)
        slices[f"{kf:.1f}pi"] = float(2.0 - 2.0 * ((om2 & (wdm2 >= 0.5)).mean() + (op2 & (wdp2 >= 0.5)).mean()))

    arpes = {}
    if do_arpes:
        eta = 0.025
        Ad_EF = (wdm * eta / ((em - mu) ** 2 + eta ** 2) + wdp * eta / ((ep - mu) ** 2 + eta ** 2)) / np.pi
        for kz0_f in [0.0, 0.5, 1.0]:
            kz0 = kz0_f * np.pi
            for lam_A in [4.0, 6.0, 10.0]:
                dkz = 3.39 / lam_A
                dk = np.angle(np.exp(1j * (kz - kz0)))
                w_kz = (dkz / np.pi) / (dk ** 2 + dkz ** 2)
                for sh in [-2 * np.pi, 2 * np.pi]:
                    w_kz += (dkz / np.pi) / ((dk + sh) ** 2 + dkz ** 2)
                w_kz /= w_kz.sum()
                arpes[f"kz0={kz0_f:.1f}pi_lam={lam_A:.0f}A"] = extract_luttinger_mdc(np.tensordot(Ad_EF, w_kz, axes=([2], [0])), kxy)

    em_X0, _, _, _ = sun_bands_3d(np.pi, 0.0, 0.0)
    em_Xpi, _, _, _ = sun_bands_3d(np.pi, 0.0, np.pi)
    return dict(
        x=x, mu=float(mu), nh_a_3d=nh_a, ne_b_3d=ne_b,
        sum_rule_err=float((nh_a - ne_b) - (1.0 + x)),
        nh_d_orb=nh_d_orb, ns_orb=ns_orb,
        slices=slices, E_X0_minus_mu=float(em_X0 - mu), E_Xpi_minus_mu=float(em_Xpi - mu),
        arpes=arpes,
    )


def analyze_luttinger_modelB(p_dict, nh_list, nxy=128, nz=64):
    kxy = (np.arange(nxy) + 0.5) * (2.0 * np.pi / nxy)
    kz = (np.arange(nz) + 0.5) * (2.0 * np.pi / nz)
    KX, KY, KZ = np.meshgrid(kxy, kxy, kz, indexing="ij")
    ek = bn_band_3d(KX, KY, KZ, p_dict)
    KX2, KY2 = np.meshgrid(kxy, kxy, indexing="ij")
    out = []
    for nh in nh_list:
        mu = brentq(lambda m: 2.0 * (ek < m).mean() - (2.0 - nh), -3.0, 3.0, xtol=1e-12)
        nh0 = float(2.0 - 2.0 * (bn_band_3d(KX2, KY2, 0.0, p_dict) < mu).mean())
        nhp = float(2.0 - 2.0 * (bn_band_3d(KX2, KY2, np.pi, p_dict) < mu).mean())
        out.append(dict(nh_3d=nh, nh_kz0=nh0, nh_kzpi=nhp, span=nhp - nh0))
    return out


# ==================== MODULE 2 & 3A: FLEX WRAPPERS ====================
def emery_H0_eigs(KX, KY, Delta_pd, t_pd=1.3, t_pp=0.6):
    sx, sy = np.sin(0.5 * KX), np.sin(0.5 * KY)
    H = np.zeros(KX.shape + (3, 3), dtype=np.float64)
    H[..., 0, 0] = Delta_pd
    H[..., 0, 1] = H[..., 1, 0] = 2.0 * t_pd * sx
    H[..., 0, 2] = H[..., 2, 0] = 2.0 * t_pd * sy
    H[..., 1, 2] = H[..., 2, 1] = 4.0 * t_pp * sx * sy
    evals, evecs = np.linalg.eigh(H)
    return evals, evecs[..., 0, :] ** 2, sx, sy


def run_1band_flex(t_eff, t_p, t_pp, U, beta, p, Nx=48, Nw=256):
    k = np.arange(Nx) * (2.0 * np.pi / Nx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    ek = (
        -2.0 * t_eff * (np.cos(KX) + np.cos(KY))
        - 4.0 * t_p * np.cos(KX) * np.cos(KY)
        - 2.0 * t_pp * (np.cos(2.0 * KX) + np.cos(2.0 * KY))
    )
    d_form = np.cos(KX) - np.cos(KY)
    wn_pos = make_wn_pos(Nw, beta)

    def build(mu, Sig_pos):
        d0 = 1j * wn_pos[None, None, :] + mu - ek[..., None]
        G0, G = 1.0 / d0, 1.0 / (d0 - Sig_pos)
        f0 = 1.0 / (np.exp(np.clip(beta * (ek - mu), -500, 500)) + 1.0)
        nd = 2.0 * float(np.mean(f0)) + (4.0 / beta) * float(np.mean(np.sum(np.real(G - G0), axis=-1)))
        return G, nd, dict(nd=nd)

    r = run_flex_generic(build, U=U, beta=beta, target_n_tot=1.0 - p, d_form_k=d_form, k_shape=(Nx, Nx), Nw=Nw)
    return dict(p=p, lam_d=r["lam_d"], alpha_S=r["alpha_S"], Z_AN=r["Z_inv_AN"], Z_N=r["Z_inv_N"], conv=r["converged"])


def run_3d_ds_flex_point(U, beta, x, Nxy=24, Nz=12, Nw=256, scale_V=1.0, dEds=0.0):
    kxy = np.arange(Nxy) * (2.0 * np.pi / Nxy)
    kz = np.arange(Nz) * (2.0 * np.pi / Nz)
    KX, KY, KZ = np.meshgrid(kxy, kxy, kz, indexing="ij")
    cx, cy, cz = np.cos(KX), np.cos(KY), np.cos(KZ)
    c2x, c2y = np.cos(2.0 * KX), np.cos(2.0 * KY)
    p = SUN2025_T
    ed = 2.0 * p["td100"] * (cx + cy) + 4.0 * p["td110"] * cx * cy + 2.0 * p["td200"] * (c2x + c2y)
    es = (
        p["Eds"] + dEds
        + 2.0 * p["ts100"] * (cx + cy) + 2.0 * p["ts001"] * cz
        + 4.0 * p["ts110"] * cx * cy + 4.0 * p["ts101"] * (cx + cy) * cz
        + 8.0 * p["ts111"] * cx * cy * cz
    )
    v_xy = scale_V * (2.0 * p["tds100"] * (cx - cy) + 2.0 * p["tds200"] * (c2x - c2y))
    v2 = (v_xy ** 2) * 2.0 * (1.0 + cz)
    avg, diff = 0.5 * (ed + es), 0.5 * (ed - es)
    rad = np.sqrt(diff ** 2 + v2)
    em, ep = avg - rad, avg + rad
    srad = np.where(rad > 1e-15, rad, 1.0)
    wdm = np.where(rad > 1e-15, 0.5 * (1.0 - diff / srad), np.where(diff <= 0, 1.0, 0.0))
    wdp = 1.0 - wdm
    d_form = cx - cy
    wn_pos = make_wn_pos(Nw, beta)

    def build(mu, Sig_pos):
        z = 1j * wn_pos[None, None, None, :] + mu
        inv_gs0 = z - es[..., None]
        denom0 = z - ed[..., None] - v2[..., None] / inv_gs0
        G0_dd, G_dd = 1.0 / denom0, 1.0 / (denom0 - Sig_pos)
        fm = 1.0 / (np.exp(np.clip(beta * (em - mu), -500, 500)) + 1.0)
        fp = 1.0 / (np.exp(np.clip(beta * (ep - mu), -500, 500)) + 1.0)
        nd0 = 2.0 * float(np.mean(fm * wdm + fp * wdp))
        ns0 = 2.0 * float(np.mean(fm * (1.0 - wdm) + fp * (1.0 - wdp)))
        dG = G_dd - G0_dd
        nd = nd0 + (4.0 / beta) * float(np.mean(np.sum(np.real(dG), axis=-1)))
        ns = ns0 + (4.0 / beta) * float(np.mean(np.sum(np.real((v2[..., None] / (inv_gs0 ** 2)) * dG), axis=-1)))
        return G_dd, nd + ns, dict(nd=nd, ns=ns)

    r = run_flex_generic(build, U=U, beta=beta, target_n_tot=1.0 - x, d_form_k=d_form, k_shape=(Nxy, Nxy, Nz), Nw=Nw)
    return dict(
        x=x, nh_d=2.0 - r["extra"]["nd"], ns=r["extra"]["ns"],
        lam_d=r["lam_d"], alpha_S=r["alpha_S"], Z_AN=r["Z_inv_AN"], Z_N=r["Z_inv_N"], conv=r["converged"]
    )


def run_2d_swave_ds_point(U, beta, nd_target, V_swave=1.0, target_ns=0.10, Nx=32, Nw=256):
    k = np.arange(Nx) * (2.0 * np.pi / Nx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    cx, cy = np.cos(KX), np.cos(KY)
    ed = -2.0 * (cx + cy) - 4.0 * (-0.15) * cx * cy
    es_base = -2.0 * 0.5 * (cx + cy)
    v2 = (-2.0 * V_swave * (cx + cy)) ** 2
    d_form = cx - cy
    wn_pos = make_wn_pos(Nw, beta)
    n_tot_t = nd_target + target_ns

    def find_eps_s(eps_s):
        es = es_base + eps_s
        avg, diff = 0.5 * (ed + es), 0.5 * (ed - es)
        rad = np.sqrt(diff ** 2 + v2)
        em, ep = avg - rad, avg + rad
        srad = np.where(rad > 1e-15, rad, 1.0)
        wdm = np.where(rad > 1e-15, 0.5 * (1.0 - diff / srad), np.where(diff <= 0, 1.0, 0.0))
        mu0 = brentq(
            lambda m: 2.0 * (
                (1.0 / (np.exp(np.clip(beta * (em - m), -500, 500)) + 1.0)).mean()
                + (1.0 / (np.exp(np.clip(beta * (ep - m), -500, 500)) + 1.0)).mean()
            ) - n_tot_t, -10, 10
        )
        fm = 1.0 / (np.exp(np.clip(beta * (em - mu0), -500, 500)) + 1.0)
        fp = 1.0 / (np.exp(np.clip(beta * (ep - mu0), -500, 500)) + 1.0)
        return 2.0 * float(np.mean(fm * (1.0 - wdm) + fp * wdm)) - target_ns

    es = es_base + brentq(find_eps_s, -2.0, 12.0, xtol=1e-4)
    avg, diff = 0.5 * (ed + es), 0.5 * (ed - es)
    rad = np.sqrt(diff ** 2 + v2)
    em, ep = avg - rad, avg + rad
    srad = np.where(rad > 1e-15, rad, 1.0)
    wdm = np.where(rad > 1e-15, 0.5 * (1.0 - diff / srad), np.where(diff <= 0, 1.0, 0.0))
    wdp = 1.0 - wdm

    def build(mu, Sig_pos):
        z = 1j * wn_pos[None, None, :] + mu
        inv_gs0 = z - es[..., None]
        denom0 = z - ed[..., None] - v2[..., None] / inv_gs0
        G0_dd, G_dd = 1.0 / denom0, 1.0 / (denom0 - Sig_pos)
        fm = 1.0 / (np.exp(np.clip(beta * (em - mu), -500, 500)) + 1.0)
        fp = 1.0 / (np.exp(np.clip(beta * (ep - mu), -500, 500)) + 1.0)
        nd0 = 2.0 * float(np.mean(fm * wdm + fp * wdp))
        ns0 = 2.0 * float(np.mean(fm * (1.0 - wdm) + fp * (1.0 - wdp)))
        dG = G_dd - G0_dd
        nd = nd0 + (4.0 / beta) * float(np.mean(np.sum(np.real(dG), axis=-1)))
        ns = ns0 + (4.0 / beta) * float(np.mean(np.sum(np.real((v2[..., None] / (inv_gs0 ** 2)) * dG), axis=-1)))
        return G_dd, nd + ns, dict(nd=nd, ns=ns)

    r = run_flex_generic(build, U=U, beta=beta, target_n_tot=n_tot_t, d_form_k=d_form, k_shape=(Nx, Nx), Nw=Nw)
    return dict(p_d=1.0 - r["extra"]["nd"], ns=r["extra"]["ns"], lam_d=r["lam_d"], alpha_S=r["alpha_S"], conv=r["converged"])


def run_emery_flex_point(Delta_pd, U_d, T_eV, p, t_pd=1.3, t_pp=0.6, Nx=48, Nw=256, dc_mode="zero_static"):
    k = np.arange(Nx) * (2.0 * np.pi / Nx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    evals, wd, sx, sy = emery_H0_eigs(KX, KY, Delta_pd, t_pd=t_pd, t_pp=t_pp)
    E_AB, wd_AB = evals[..., 2], wd[..., 2]
    W_AB = float(np.max(E_AB) - np.min(E_AB))
    vx, vy = 2.0 * t_pd * sx, 2.0 * t_pd * sy
    v2_sum, h_xy = vx ** 2 + vy ** 2, 4.0 * t_pp * sx * sy
    cross = 2.0 * vx * vy * h_xy
    d_form = np.cos(KX) - np.cos(KY)
    beta = 1.0 / T_eV
    wn_pos = make_wn_pos(Nw, beta)

    def build(mu, Sig_pos):
        z = 1j * wn_pos[None, None, :] + mu
        den_pp = z ** 2 - (h_xy[..., None]) ** 2
        hyb = (v2_sum[..., None] * z + cross[..., None]) / den_pp
        neg_dhyb = (v2_sum[..., None] * (z ** 2 + (h_xy[..., None]) ** 2) + 2.0 * cross[..., None] * z) / (den_pp ** 2)
        denom0 = z - Delta_pd - hyb
        G0_dd, G_dd = 1.0 / denom0, 1.0 / (denom0 - Sig_pos)
        f_b = 1.0 / (np.exp(np.clip(beta * (evals - mu), -500, 500)) + 1.0)
        nd0 = 2.0 * float(np.mean(np.sum(f_b * wd, axis=-1)))
        np0 = 2.0 * float(np.mean(np.sum(f_b * (1.0 - wd), axis=-1)))
        dG = G_dd - G0_dd
        nd = nd0 + (4.0 / beta) * float(np.mean(np.sum(np.real(dG), axis=-1)))
        np_t = np0 + (4.0 / beta) * float(np.mean(np.sum(np.real(neg_dhyb * dG), axis=-1)))
        return G_dd, nd + np_t, dict(nd=nd, np=np_t, nh_d=2.0 - nd, nh_p=4.0 - np_t)

    r = run_flex_generic(build, U=U_d, beta=beta, target_n_tot=5.0 - p, d_form_k=d_form, k_shape=(Nx, Nx), Nw=Nw, dc_mode=dc_mode)
    w0 = np.pi / beta
    mstar_k = 1.0 - wd_AB * (np.imag(r["Sigma"][..., 0]) / w0)
    E_ren = E_AB - r["mu"] + wd_AB * np.real(r["Sigma"][..., 0])
    fs_w = np.exp(-0.5 * (E_ren / (0.04 * W_AB)) ** 2)
    fs_w /= np.sum(fs_w)
    return dict(
        p=p, W_AB=W_AB, lam_d=r["lam_d"], alpha_S=r["alpha_S"],
        nh_d=r["extra"]["nh_d"], nh_p=r["extra"]["nh_p"],
        wd_FS=float(np.sum(fs_w * wd_AB)),
        mstar_FS=float(np.sum(fs_w * mstar_k)),
        mstar_AN=float(mstar_k[Nx // 2, 0]),
        mstar_N=float(mstar_k[Nx // 4, Nx // 4]),
        conv=r["converged"],
    )


def main():
    t0 = time.time()
    out = {}

    print("=== [1] LIMITING-CASE CHECKS ===")
    # 1a. Exact Lindhard chi0(q,0)
    Nx, beta = 16, 10.0
    k = np.arange(Nx) * (2.0 * np.pi / Nx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    ek = -2.0 * (np.cos(KX) + np.cos(KY)) + 0.6 * np.cos(KX) * np.cos(KY)
    mu0 = -0.5
    fk = 1.0 / (np.exp(beta * (ek - mu0)) + 1.0)
    chi_ex = np.zeros((Nx, Nx))
    for iqx in range(Nx):
        for iqy in range(Nx):
            ekq = np.roll(np.roll(ek, -iqx, axis=0), -iqy, axis=1)
            fkq = np.roll(np.roll(fk, -iqx, axis=0), -iqy, axis=1)
            de = ekq - ek
            chi_ex[iqx, iqy] = np.mean(np.where(np.abs(de) > 1e-10, -(fkq - fk) / np.where(np.abs(de) > 1e-10, de, 1.0), beta * fk * (1.0 - fk)))
    lindhard_errs = {}
    for Nw in [128, 256, 512, 1024]:
        wn = make_wn_pos(Nw, beta)
        G0 = 1.0 / (1j * wn[None, None, :] + mu0 - ek[..., None])
        lindhard_errs[str(Nw)] = float(np.max(np.abs(compute_chi0_dd(G0, beta)[..., 0] - chi_ex)))

    # 1b. Emery Delta_pd -> 40 eV vs 1-band Hubbard
    k32 = np.arange(32) * (2.0 * np.pi / 32)
    KX32, KY32 = np.meshgrid(k32, k32, indexing="ij")
    ev_l, wd_l, _, _ = emery_H0_eigs(KX32, KY32, 40.0, t_pd=1.3, t_pp=0.0)
    t_eff_l = float((ev_l[16, 16, 2] - ev_l[0, 0, 2]) / 8.0)
    wd_avg_l = float(np.mean(wd_l[..., 2]))
    r_em_l = run_emery_flex_point(40.0, 4.5 * t_eff_l / (wd_avg_l ** 2), 0.05 * t_eff_l, 0.20, t_pd=1.3, t_pp=0.0, Nx=32, Nw=256)
    r_1b_l = run_1band_flex(t_eff_l, 0.0, 0.0, 4.5 * t_eff_l, 1.0 / (0.05 * t_eff_l), 0.20, Nx=32, Nw=256)

    # 1c. 3D d-s (V=0, dEds=20) vs 2D 1-band Hubbard
    r_3d_l = run_3d_ds_flex_point(4.5, 20.0, 0.20, Nxy=24, Nz=8, Nw=256, scale_V=0.0, dEds=20.0)
    r_2d_l = run_1band_flex(1.0, -SUN2025_T["td110"], -SUN2025_T["td200"], 4.5, 20.0, 0.20, Nx=24, Nw=256)

    # 1d. 2x2 Ni4O8 ED 1-hole Bloch & U=0 5-hole sum check
    H_em = build_emery_2x2_hole_tmat(4.4, t_pd=1.3, t_pp=0.6)
    e1 = np.sort(np.linalg.eigvalsh(H_em))
    k2 = np.array([0.0, np.pi])
    KX2, KY2 = np.meshgrid(k2, k2, indexing="ij")
    ev_e2, _, _, _ = emery_H0_eigs(KX2, KY2, 4.4, t_pd=1.3, t_pp=0.6)
    ed_bloch_err = float(np.max(np.abs(e1 - np.sort((-ev_e2 + 4.4).ravel()))))
    r_ed0 = solve_hubbard_ed(H_em, np.zeros(12), [], 3, 2, k_eigs=1)
    ed_free_err = float(abs(r_ed0["E0"] - (np.sum(e1[:3]) + np.sum(e1[:2]))))

    # 1e. Exact 2-site spin-singlet vs spin-triplet pair-operator unit test on 2x2 cluster
    # Construct pure singlet/triplet on bond (0,1) in (N_up=1, N_dn=1) sector of 2x2 cluster
    b_1 = np.array([1, 2, 4, 8], dtype=np.int32)
    psi_s = np.zeros((4, 4), dtype=np.float64)
    psi_s[0, 1] = psi_s[1, 0] = 1.0 / np.sqrt(2.0)
    psi_t = np.zeros((4, 4), dtype=np.float64)
    psi_t[0, 1] = 1.0 / np.sqrt(2.0)
    psi_t[1, 0] = -1.0 / np.sqrt(2.0)
    # On 2x2 PBC, bond (0,1) appears twice (+x from 0->1 and 1->0), norm_factor=1/sqrt(2*4)
    # so Delta_d |singlet_{0,1}> = (2 / sqrt(4)) |0> = 1.0 |0> -> P_d = 1.0; triplet -> 0.0
    pd_singlet_test = compute_dwave_pair_corr_ed(dict(psi=psi_s, b_up=b_1, b_dn=b_1), 2, 2)
    pd_triplet_test = compute_dwave_pair_corr_ed(dict(psi=psi_t, b_up=b_1, b_dn=b_1), 2, 2)

    out["limiting_checks"] = dict(
        lindhard_max_err=lindhard_errs,
        emery_to_1band_rel_diff=abs(r_em_l["lam_d"] - r_1b_l["lam_d"]) / r_1b_l["lam_d"],
        ds3d_to_2d_abs_diff=abs(r_3d_l["lam_d"] - r_2d_l["lam_d"]),
        ed_1hole_bloch_err=ed_bloch_err,
        ed_u0_5hole_err=ed_free_err,
        ed_pd_singlet_err=abs(pd_singlet_test - 1.0),
        ed_pd_triplet_val=pd_triplet_test,
    )
    print("  Limiting checks:", json.dumps(out["limiting_checks"], indent=2))

    print("\n=== [2] MECHANISM (iii): 3D LUTTINGER, k_z DISPERSION & ARPES BROADENING ===")
    m1_conv = []
    for nxy, nz in [(64, 32), (128, 64), (192, 96)]:
        m1_conv.append(dict(grid=f"{nxy}x{nxy}x{nz}", **analyze_luttinger_modelA(0.20, nxy=nxy, nz=nz, do_arpes=True)))
    # +1 beyond for exact 3D count (256^2x128)
    m1_conv.append(dict(grid="256x256x128", **analyze_luttinger_modelA(0.20, nxy=256, nz=128, do_arpes=False)))
    m1_doping = [analyze_luttinger_modelA(x, nxy=128, nz=64, do_arpes=(x in (0.0, 0.20))) for x in [0.00, 0.10, 0.18, 0.20, 0.23, 0.27, 0.30]]
    m1_bn_ni = analyze_luttinger_modelB(BN2020_LANIO2_1B, [1.035, 1.200, 1.225, 1.270])
    m1_bn_cu = analyze_luttinger_modelB(BN2020_CACUO2_1B, [1.150, 1.200, 1.250])
    out["mechanism_iii"] = dict(convergence=m1_conv, sun2025_doping=m1_doping, bn2020_lanio2=m1_bn_ni, bn2020_cacuo2=m1_bn_cu)
    print(f"  x=0.20 (128^2x64): nh_a_3D={m1_doping[3]['nh_a_3d']:.4f}, ne_b={m1_doping[3]['ne_b_3d']:.4f}, nh_d_orb={m1_doping[3]['nh_d_orb']:.4f}, slices={m1_doping[3]['slices']}")

    print("\n=== [3] MECHANISM (ii): 3D d-s FLEX (REALISTIC d-WAVE V_ds vs V_ds=0 vs 2D s-WAVE BENCHMARK) ===")
    ds3d_v1 = [run_3d_ds_flex_point(4.5, 20.0, x, Nxy=24, Nz=12, Nw=256, scale_V=1.0) for x in [0.06, 0.14, 0.20, 0.23, 0.26, 0.30]]
    ds3d_v0 = [run_3d_ds_flex_point(4.5, 20.0, x, Nxy=24, Nz=12, Nw=256, scale_V=0.0) for x in [0.06, 0.14, 0.20, 0.23, 0.26, 0.30]]
    ds3d_u6 = [
        dict(x=x, v1=run_3d_ds_flex_point(6.0, 20.0, x, Nxy=24, Nz=12, Nw=256, scale_V=1.0),
             v0=run_3d_ds_flex_point(6.0, 20.0, x, Nxy=24, Nz=12, Nw=256, scale_V=0.0))
        for x in [0.20, 0.26]
    ]
    # 3D FLEX convergence (+1 in Nk: 32^2x16; +1 in Nw: 512; reuse already-computed 24^2x12_Nw256)
    ds3d_conv = []
    for Nxy, Nz, Nw in [(16, 8, 256), (24, 12, 128), (24, 12, 256), (24, 12, 512), (32, 16, 256)]:
        if (Nxy, Nz, Nw) == (24, 12, 256):
            rv1, rv0 = ds3d_v1[2], ds3d_v0[2]
        else:
            rv1 = run_3d_ds_flex_point(4.5, 20.0, 0.20, Nxy=Nxy, Nz=Nz, Nw=Nw, scale_V=1.0)
            rv0 = run_3d_ds_flex_point(4.5, 20.0, 0.20, Nxy=Nxy, Nz=Nz, Nw=Nw, scale_V=0.0)
        ds3d_conv.append(dict(grid=f"{Nxy}x{Nxy}x{Nz}_Nw{Nw}", lam_v1=rv1["lam_d"], lam_v0=rv0["lam_d"], pct_change=(rv1["lam_d"]/rv0["lam_d"]-1)*100))

    # Jiang (2209.05151) unphysical 2D s-wave V benchmark
    swave_v0 = [run_1band_flex(1.0, -0.15, 0.0, 4.5, 20.0, p, Nx=32, Nw=256) for p in [0.18, 0.24, 0.28]]
    swave_v1 = [run_2d_swave_ds_point(4.5, 20.0, nd_t, V_swave=1.0, target_ns=0.10, Nx=32, Nw=256) for nd_t in [0.80, 0.75, 0.70]]

    # Strong-coupling 2x3 (12-orbital) d-s ED direct spin-singlet d-wave pair correlation P_d
    ed_ds = []
    U_12 = np.array([8.0] * 6 + [0.0] * 6, dtype=np.float64)
    for Ne in [4, 5, 6]:
        nu, nd = (Ne + 1) // 2, Ne // 2
        row = dict(Ne=Ne, models=[])
        for name, V, sym, eps_s in [
            ("Pure d (V=0)", 0.0, "dwave", 10.0),
            ("Realistic d-wave V=0.23", 0.23, "dwave", 2.8),
            ("Enhanced d-wave V=0.45", 0.45, "dwave", 3.0),
            ("Unphysical s-wave V=1.00", 1.00, "swave", 3.8),
        ]:
            res = solve_hubbard_ed(build_ds_cluster_tmat(2, 3, -0.15, eps_s, 0.5, V, sym), U_12, [], nu, nd, k_eigs=1)
            row["models"].append(dict(name=name, n_d=float(np.mean(res["n_orb"][:6])), n_s=float(np.mean(res["n_orb"][6:])), P_d=compute_dwave_pair_corr_ed(res, 2, 3)))
        ed_ds.append(row)

    out["mechanism_ii"] = dict(
        ds3d_u45_v1=ds3d_v1, ds3d_u45_v0=ds3d_v0, ds3d_u60=ds3d_u6,
        convergence=ds3d_conv, swave_v0_ref=swave_v0, swave_v1_jiang=swave_v1, ed_2x3_Pd=ed_ds,
    )
    print(f"  3D d-s at x=0.20 (24^2x12, Nw=256): V=1 lam={ds3d_v1[2]['lam_d']:.5f} vs V=0 lam={ds3d_v0[2]['lam_d']:.5f} ({(ds3d_v1[2]['lam_d']/ds3d_v0[2]['lam_d']-1)*100:+.2f}%)")

    print("\n=== [4] MECHANISM (i): 3-ORBITAL EMERY FLEX + STRONG-COUPLING 2x2 Ni4O8 ED ===")
    p_em = [0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.34]
    # Compute exact antibonding bandwidths W_AB dynamically from Botana & Norman (1908.10946 Table II)
    k48 = np.arange(48) * (2.0 * np.pi / 48)
    KX48, KY48 = np.meshgrid(k48, k48, indexing="ij")
    ev_cu48, _, _, _ = emery_H0_eigs(KX48, KY48, **BN2020_CACUO2_DP)
    ev_ni48, _, _, _ = emery_H0_eigs(KX48, KY48, **BN2020_LANIO2_DP)
    W_cu = float(np.max(ev_cu48[..., 2]) - np.min(ev_cu48[..., 2]))
    W_ni = float(np.max(ev_ni48[..., 2]) - np.min(ev_ni48[..., 2]))
    T_cu = 0.0030 * W_cu
    T_ni = 0.0030 * W_ni

    # Verify exact ARPES-range mass-enhancement calibration at p=0.20, T/W_AB=0.0045 (m*_FS = 2.787 for both)
    cal_cu20 = run_emery_flex_point(2.69, 2.432, 0.0045 * W_cu, 0.20, t_pd=1.20, t_pp=0.53, Nx=48, Nw=256)
    cal_ni20 = run_emery_flex_point(4.39, 1.659, 0.0045 * W_ni, 0.20, t_pd=1.23, t_pp=0.59, Nx=48, Nw=256)

    # Protocol 3: Botana & Norman (1908.10946 Table II) exact Wannier parameters, exact T/W_AB = 0.0030, 48^2, Nw=512
    bn_cu = [run_emery_flex_point(2.69, 2.432, T_cu, p, t_pd=1.20, t_pp=0.53, Nx=48, Nw=512) for p in p_em]
    bn_ni_sameU = [run_emery_flex_point(4.39, 2.432, T_ni, p, t_pd=1.23, t_pp=0.59, Nx=48, Nw=512) for p in p_em]
    bn_ni_cal = [run_emery_flex_point(4.39, 1.659, T_ni, p, t_pd=1.23, t_pp=0.59, Nx=48, Nw=512) for p in p_em]
    # hartree_diff DC sensitivity check at p = 0.26
    dc_check = dict(
        cu_hdiff=run_emery_flex_point(2.69, 2.432, T_cu, 0.26, t_pd=1.20, t_pp=0.53, Nx=48, Nw=512, dc_mode="hartree_diff"),
        ni_sameU_hdiff=run_emery_flex_point(4.39, 2.432, T_ni, 0.26, t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff"),
        ni_cal_hdiff=run_emery_flex_point(4.39, 1.659, T_ni, 0.26, t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff"),
    )
    # Protocol 1 & 2 generic Emery Delta_pd sweep at p=0.18, 0.22, 0.26, 0.30 (48^2, Nw=256), exact W_AB
    W_gen = {}
    for D in [2.7, 4.4, 6.5]:
        ev_g, _, _, _ = emery_H0_eigs(KX48, KY48, D, t_pd=1.3, t_pp=0.6)
        W_gen[D] = float(np.max(ev_g[..., 2]) - np.min(ev_g[..., 2]))
    U_cal_gen = {2.7: 2.850, 4.4: 1.827, 6.5: 1.206}
    gen_cal = {str(D): [run_emery_flex_point(D, U_cal_gen[D], 0.0045 * W_gen[D], p, t_pd=1.3, t_pp=0.6, Nx=48, Nw=256) for p in [0.18, 0.22, 0.26, 0.30]] for D in [2.7, 4.4, 6.5]}
    gen_fixU = {str(D): [run_emery_flex_point(D, 3.00, 0.0045 * W_gen[D], p, t_pd=1.3, t_pp=0.6, Nx=48, Nw=256) for p in [0.18, 0.22, 0.26, 0.30]] for D in [2.7, 4.4, 6.5]}

    # Emery FLEX convergence (+1 in Nk: 64^2; +1 in Nw: 1024; reuse already-computed 48^2_Nw512)
    em_conv = []
    for Nx, Nw in [(32, 256), (48, 256), (48, 512), (48, 1024), (64, 512)]:
        if (Nx, Nw) == (48, 512):
            rc, rn_s, rn_c = bn_cu[4], bn_ni_sameU[4], bn_ni_cal[4]
        else:
            rc = run_emery_flex_point(2.69, 2.432, T_cu, 0.26, t_pd=1.20, t_pp=0.53, Nx=Nx, Nw=Nw)
            rn_s = run_emery_flex_point(4.39, 2.432, T_ni, 0.26, t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)
            rn_c = run_emery_flex_point(4.39, 1.659, T_ni, 0.26, t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)
        em_conv.append(dict(
            grid=f"{Nx}x{Nx}_Nw{Nw}",
            lam_cu=rc["lam_d"], lam_ni_sameU=rn_s["lam_d"], lam_ni_cal=rn_c["lam_d"],
            pct_sameU=(rn_s["lam_d"]/rc["lam_d"]-1)*100, pct_cal=(rn_c["lam_d"]/rc["lam_d"]-1)*100,
        ))

    def interp_crossing(rows, lam_thr):
        # Find overdoped crossing (searching from high p downward where lam_d decreases monotonically)
        for a, b in zip(rows[:-1], rows[1:]):
            if a["lam_d"] >= lam_thr >= b["lam_d"]:
                return float(a["p"] + (lam_thr - a["lam_d"]) / (b["lam_d"] - a["lam_d"]) * (b["p"] - a["p"]))
        return None

    crossings = dict(
        p060_cu=interp_crossing(bn_cu, 0.60),
        p060_ni_sameU=interp_crossing(bn_ni_sameU, 0.60),
        p060_ni_cal=interp_crossing(bn_ni_cal, 0.60),
        p050_cu=interp_crossing(bn_cu, 0.50),
        p050_ni_sameU=interp_crossing(bn_ni_sameU, 0.50),
        p050_ni_cal=interp_crossing(bn_ni_cal, 0.50),
    )

    # Strong-coupling ED: Ni2O7 (9-orb) and 2x2 Ni4O8 (12-orb) across Delta_pd
    ed_ni2o7 = []
    U_dim = np.array([8.0, 8.0] + [0.0] * 7)
    for Dpd in [2.7, 4.4, 5.5, 7.0, 9.0]:
        H = build_emery_ni2o7_hole_tmat(Dpd, 1.3, 0.6)
        r2 = solve_hubbard_ed(H, U_dim, [], 1, 1)
        r3 = solve_hubbard_ed(H, U_dim, [], 2, 1)
        r4 = solve_hubbard_ed(H, U_dim, [], 2, 2)
        nd2, nd3, nd4 = float(np.mean(r2["n_orb"][:2])), float(np.mean(r3["n_orb"][:2])), float(np.mean(r4["n_orb"][:2]))
        ed_ni2o7.append(dict(Dpd=Dpd, nh_d2=nd2, nh_d3=nd3, nh_d4=nd4, fd23=2*(nd3-nd2), fd34=2*(nd4-nd3)))

    ed_ni4o8 = {}
    for U_p, V_pd, tag in [(0.0, 0.0, "Up0_Vpd0"), (3.0, 0.0, "Up3_Vpd0"), (3.0, 1.0, "Up3_Vpd1")]:
        U_v = np.array([8.0] * 4 + [U_p] * 8)
        V_p = []
        if V_pd > 0:
            for x in range(2):
                for y in range(2):
                    d = x + 2 * y
                    for ox in [4 + x + 2 * y, 4 + ((x - 1) % 2) + 2 * y]:
                        V_p.append((d, ox, V_pd))
                    for oy in [8 + x + 2 * y, 8 + x + 2 * ((y - 1) % 2)]:
                        V_p.append((d, oy, V_pd))
        rows = []
        for Dpd in [2.7, 3.5, 4.4, 5.5, 7.0, 9.0]:
            H = build_emery_2x2_hole_tmat(Dpd, 1.3, 0.6)
            r4 = solve_hubbard_ed(H, U_v, V_p, 2, 2)
            r5 = solve_hubbard_ed(H, U_v, V_p, 3, 2)
            r6 = solve_hubbard_ed(H, U_v, V_p, 3, 3)
            nd4, nd5, nd6 = float(np.mean(r4["n_orb"][:4])), float(np.mean(r5["n_orb"][:4])), float(np.mean(r6["n_orb"][:4]))
            rows.append(dict(
                Dpd=Dpd, nh_d4=nd4, nh_d5=nd5, nh_d6=nd6,
                fd45=4*(nd5-nd4), fd56=4*(nd6-nd5), docc5=float(np.mean(r5["docc"][:4]))
            ))
        ed_ni4o8[tag] = rows

    out["mechanism_i"] = dict(
        exact_T_eV=dict(CaCuO2=T_cu, LaNiO2=T_ni, W_AB_CaCuO2=W_cu, W_AB_LaNiO2=W_ni),
        calibration_check=dict(CaCuO2_mstar_FS=cal_cu20["mstar_FS"], LaNiO2_mstar_FS=cal_ni20["mstar_FS"]),
        crossings=crossings,
        bn2020_cacuo2=bn_cu, bn2020_lanio2_sameU=bn_ni_sameU, bn2020_lanio2_cal=bn_ni_cal,
        dc_check_p026=dc_check, generic_cal=gen_cal, generic_fixU=gen_fixU,
        convergence=em_conv, ed_ni2o7=ed_ni2o7, ed_ni4o8=ed_ni4o8,
    )
    out["runtime_sec"] = time.time() - t0

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_sec']:.1f}s.")


if __name__ == "__main__":
    main()
