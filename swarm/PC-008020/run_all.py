#!/usr/bin/env python3
"""
Master self-contained reproduction script for PC-008020:
"Superconductivity of La0.8Ca0.2NiO2 at a dx2-y2-band hole density where cuprates are overdoped"

Reproduces all numerical tables, controls (including hybridized 3D alpha-branch,
whole lower-band, pure beta-removal, and equal-physical-temperature Emery FLEX
controls), limiting-case checks, and convergence tables (including one size/cutoff
beyond reported production values), and writes summary_results.json in this folder.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 run_all.py [--jobs 1]
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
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


def _run_call(fn_args_kwargs):
    fn, args, kwargs = fn_args_kwargs
    return fn(*args, **kwargs)


def run_batch(tasks, jobs=1):
    """Run a list of (fn, args, kwargs) tuples sequentially or with a process pool."""
    if jobs <= 1 or len(tasks) <= 1:
        return [_run_call(t) for t in tasks]
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(_run_call, tasks))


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


def _sun_3d_arrays(Nxy, Nz, scale_V=1.0, dEds=0.0):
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
    return ed, es, v2, em, ep, wdm, wdp, d_form


def run_3d_ds_flex_point(U, beta, x, Nxy=24, Nz=12, Nw=256, scale_V=1.0, dEds=0.0):
    ed, es, v2, em, ep, wdm, wdp, d_form = _sun_3d_arrays(Nxy, Nz, scale_V=scale_V, dEds=dEds)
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

    # Interacting quasiparticle beta-pocket filling (Re H_eff = [[ed + Re Sigma(w0), V], [V*, es]])
    mu = r["mu"]
    ed_eff = ed + np.real(r["Sigma"][..., 0])
    avg_e, diff_e = 0.5 * (ed_eff + es), 0.5 * (ed_eff - es)
    rad_e = np.sqrt(diff_e ** 2 + v2)
    em_e = avg_e - rad_e
    srad_e = np.where(rad_e > 1e-15, rad_e, 1.0)
    wdm_e = np.where(rad_e > 1e-15, 0.5 * (1.0 - diff_e / srad_e), np.where(diff_e <= 0, 1.0, 0.0))
    fm_e = 1.0 / (np.exp(np.clip(beta * (em_e - mu), -500, 500)) + 1.0)
    ne_b_lutt = 2.0 * float(np.mean((wdm_e < 0.5) * fm_e))
    ne_a_lutt = (1.0 - x) - ne_b_lutt

    return dict(
        x=x, nh_d=2.0 - r["extra"]["nd"], ns=r["extra"]["ns"],
        ne_b_lutt=ne_b_lutt, ne_a_lutt=ne_a_lutt,
        lam_d=r["lam_d"], alpha_S=r["alpha_S"], Z_AN=r["Z_inv_AN"], Z_N=r["Z_inv_N"], conv=r["converged"],
    )


def run_3d_ds_control_point(U, beta, x, mode="alpha_branch", Nxy=24, Nz=12, Nw=256, target_n=None):
    """
    Isolated beta-pocket / alpha-dispersion controls on the hybridized Sun2025 3D model:
      - 'alpha_branch': 1-band 3D FLEX on the d-like alpha branch of the hybridized model
                        (removes beta pocket and s-weight; U acts on the whole alpha band).
                        Defaults to non-interacting beta=20 alpha-branch filling ne_a^(0)
                        unless target_n is specified (e.g., interacting ne_a_lutt).
      - 'lower_band':   1-band 3D FLEX on the whole lower hybridized band E_-(k) at n = 1 - x
                        (U acts on the whole lower band).
      - 'no_beta':      2-orbital 3D d-s FLEX lifting eps_s -> eps_s + 10 solely on the
                        wdm < 0.5 region (removes only the A-point beta pocket while preserving
                        the hybridized alpha dispersion and its orbital d-weight w_d(k) < 1).
    """
    ed, es, v2, em, ep, wdm, wdp, d_form = _sun_3d_arrays(Nxy, Nz, scale_V=1.0, dEds=0.0)
    wn_pos = make_wn_pos(Nw, beta)

    if target_n is None:
        if mode == "lower_band":
            target_n = 1.0 - x
        else:
            def ntot0(m):
                fm = 1.0 / (np.exp(np.clip(beta * (em - m), -500, 500)) + 1.0)
                fp = 1.0 / (np.exp(np.clip(beta * (ep - m), -500, 500)) + 1.0)
                return 2.0 * float(np.mean(fm + fp))
            mu0 = brentq(lambda m: ntot0(m) - (1.0 - x), -10.0, 10.0, xtol=1e-10)
            fm0 = 1.0 / (np.exp(np.clip(beta * (em - mu0), -500, 500)) + 1.0)
            fp0 = 1.0 / (np.exp(np.clip(beta * (ep - mu0), -500, 500)) + 1.0)
            target_n = 2.0 * float(np.mean(np.where(wdm >= 0.5, fm0, fp0)))

    if mode in ("alpha_branch", "lower_band"):
        ek = np.where(wdm >= 0.5, em, ep) if mode == "alpha_branch" else em

        def build(mu, Sig_pos):
            d0 = 1j * wn_pos[None, None, None, :] + mu - ek[..., None]
            G0, G = 1.0 / d0, 1.0 / (d0 - Sig_pos)
            f0 = 1.0 / (np.exp(np.clip(beta * (ek - mu), -500, 500)) + 1.0)
            nd = 2.0 * float(np.mean(f0)) + (4.0 / beta) * float(np.mean(np.sum(np.real(G - G0), axis=-1)))
            return G, nd, dict(nd=nd)

        r = run_flex_generic(build, U=U, beta=beta, target_n_tot=target_n, d_form_k=d_form, k_shape=(Nxy, Nxy, Nz), Nw=Nw)
        return dict(
            x=x, mode=mode, target_n=float(target_n),
            lam_d=r["lam_d"], alpha_S=r["alpha_S"], Z_AN=r["Z_inv_AN"], Z_N=r["Z_inv_N"], conv=r["converged"],
        )
    elif mode == "no_beta":
        es_nb = np.where(wdm < 0.5, es + 10.0, es)
        avg2, diff2 = 0.5 * (ed + es_nb), 0.5 * (ed - es_nb)
        rad2 = np.sqrt(diff2 ** 2 + v2)
        em2, ep2 = avg2 - rad2, avg2 + rad2
        srad2 = np.where(rad2 > 1e-15, rad2, 1.0)
        wdm2 = np.where(rad2 > 1e-15, 0.5 * (1.0 - diff2 / srad2), np.where(diff2 <= 0, 1.0, 0.0))
        wdp2 = 1.0 - wdm2

        def build_nb(mu, Sig_pos):
            z = 1j * wn_pos[None, None, None, :] + mu
            inv_gs0 = z - es_nb[..., None]
            denom0 = z - ed[..., None] - v2[..., None] / inv_gs0
            G0_dd, G_dd = 1.0 / denom0, 1.0 / (denom0 - Sig_pos)
            fm = 1.0 / (np.exp(np.clip(beta * (em2 - mu), -500, 500)) + 1.0)
            fp = 1.0 / (np.exp(np.clip(beta * (ep2 - mu), -500, 500)) + 1.0)
            nd0 = 2.0 * float(np.mean(fm * wdm2 + fp * wdp2))
            ns0 = 2.0 * float(np.mean(fm * (1.0 - wdm2) + fp * (1.0 - wdp2)))
            dG = G_dd - G0_dd
            nd = nd0 + (4.0 / beta) * float(np.mean(np.sum(np.real(dG), axis=-1)))
            ns = ns0 + (4.0 / beta) * float(np.mean(np.sum(np.real((v2[..., None] / (inv_gs0 ** 2)) * dG), axis=-1)))
            return G_dd, nd + ns, dict(nd=nd, ns=ns)

        r = run_flex_generic(build_nb, U=U, beta=beta, target_n_tot=target_n, d_form_k=d_form, k_shape=(Nxy, Nxy, Nz), Nw=Nw)
        return dict(
            x=x, mode=mode, target_n=float(target_n),
            nh_d=2.0 - r["extra"]["nd"], ns=r["extra"]["ns"],
            lam_d=r["lam_d"], alpha_S=r["alpha_S"], Z_AN=r["Z_inv_AN"], Z_N=r["Z_inv_N"], conv=r["converged"],
        )
    else:
        raise ValueError(f"Unknown mode: {mode}")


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
        p=p, W_AB=W_AB, T_eV=float(T_eV), U_d=float(U_d),
        lam_d=r["lam_d"], alpha_S=r["alpha_S"],
        nh_d=r["extra"]["nh_d"], nh_p=r["extra"]["nh_p"],
        wd_FS=float(np.sum(fs_w * wd_AB)),
        mstar_FS=float(np.sum(fs_w * mstar_k)),
        mstar_AN=float(mstar_k[Nx // 2, 0]),
        mstar_N=float(mstar_k[Nx // 4, Nx // 4]),
        conv=r["converged"],
    )


def main():
    parser = argparse.ArgumentParser(description="Reproduce all PC-008020 numerical results.")
    parser.add_argument("--jobs", type=int, default=1, help="Number of worker processes (default: 1).")
    args = parser.parse_args()
    jobs = max(1, int(args.jobs))

    t0 = time.time()
    out = {}

    print(f"=== [1] LIMITING-CASE CHECKS (jobs={jobs}) ===")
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

    # 1b & 1c. Emery Delta_pd -> 40 eV vs 1-band Hubbard; 3D d-s (V=0, dEds=20) vs 2D 1-band
    k32 = np.arange(32) * (2.0 * np.pi / 32)
    KX32, KY32 = np.meshgrid(k32, k32, indexing="ij")
    ev_l, wd_l, _, _ = emery_H0_eigs(KX32, KY32, 40.0, t_pd=1.3, t_pp=0.0)
    t_eff_l = float((ev_l[16, 16, 2] - ev_l[0, 0, 2]) / 8.0)
    wd_avg_l = float(np.mean(wd_l[..., 2]))
    r_em_l, r_1b_l, r_3d_l, r_2d_l = run_batch([
        (run_emery_flex_point, (40.0, 4.5 * t_eff_l / (wd_avg_l ** 2), 0.05 * t_eff_l, 0.20), dict(t_pd=1.3, t_pp=0.0, Nx=32, Nw=256)),
        (run_1band_flex, (t_eff_l, 0.0, 0.0, 4.5 * t_eff_l, 1.0 / (0.05 * t_eff_l), 0.20), dict(Nx=32, Nw=256)),
        (run_3d_ds_flex_point, (4.5, 20.0, 0.20), dict(Nxy=24, Nz=8, Nw=256, scale_V=0.0, dEds=20.0)),
        (run_1band_flex, (1.0, -SUN2025_T["td110"], -SUN2025_T["td200"], 4.5, 20.0, 0.20), dict(Nx=24, Nw=256)),
    ], jobs=jobs)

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
    b_1 = np.array([1, 2, 4, 8], dtype=np.int32)
    psi_s = np.zeros((4, 4), dtype=np.float64)
    psi_s[0, 1] = psi_s[1, 0] = 1.0 / np.sqrt(2.0)
    psi_t = np.zeros((4, 4), dtype=np.float64)
    psi_t[0, 1] = 1.0 / np.sqrt(2.0)
    psi_t[1, 0] = -1.0 / np.sqrt(2.0)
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
    m1_conv.append(dict(grid="256x256x128", **analyze_luttinger_modelA(0.20, nxy=256, nz=128, do_arpes=False)))
    m1_doping = [analyze_luttinger_modelA(x, nxy=128, nz=64, do_arpes=(x in (0.0, 0.20))) for x in [0.00, 0.10, 0.18, 0.20, 0.23, 0.27, 0.30]]
    m1_bn_ni = analyze_luttinger_modelB(BN2020_LANIO2_1B, [1.035, 1.200, 1.225, 1.270])
    m1_bn_cu = analyze_luttinger_modelB(BN2020_CACUO2_1B, [1.150, 1.200, 1.250])
    out["mechanism_iii"] = dict(convergence=m1_conv, sun2025_doping=m1_doping, bn2020_lanio2=m1_bn_ni, bn2020_cacuo2=m1_bn_cu)
    print(f"  x=0.20 (128^2x64): nh_a_3D={m1_doping[3]['nh_a_3d']:.4f}, ne_b={m1_doping[3]['ne_b_3d']:.4f}, nh_d_orb={m1_doping[3]['nh_d_orb']:.4f}, slices={m1_doping[3]['slices']}")

    print("\n=== [3] MECHANISM (ii): 3D d-s FLEX + ISOLATED ALPHA-BRANCH / LOWER-BAND / NO-BETA CONTROLS ===")
    x_u45 = [0.06, 0.14, 0.20, 0.23, 0.26, 0.30]
    x_ctrl = [0.14, 0.20, 0.26, 0.30]

    # Diagnostic: max Ni d_{x^2-y^2} orbital weight on the occupied A-point beta pocket at x=0.20 (24^2x12)
    _, _, _, em24, ep24, wdm24, _, _ = _sun_3d_arrays(24, 12, scale_V=1.0, dEds=0.0)
    mu0_20 = brentq(
        lambda m: 2.0 * float(np.mean(
            1.0 / (np.exp(np.clip(20.0 * (em24 - m), -500, 500)) + 1.0)
            + 1.0 / (np.exp(np.clip(20.0 * (ep24 - m), -500, 500)) + 1.0)
        )) - 0.80, -10.0, 10.0, xtol=1e-10
    )
    max_wd_beta_occ = float(np.max(wdm24[(wdm24 < 0.5) & (em24 < mu0_20 + 0.5)]))

    # Batch U=4.5 primary + controls (v1, v0, alpha_branch at ne_a^(0), lower_band at 1-x)
    tasks_u45 = []
    for x in x_u45:
        tasks_u45.append((run_3d_ds_flex_point, (4.5, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=1.0)))
    for x in x_u45:
        tasks_u45.append((run_3d_ds_flex_point, (4.5, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=0.0)))
    for x in x_u45:
        tasks_u45.append((run_3d_ds_control_point, (4.5, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256)))
    for x in x_u45:
        tasks_u45.append((run_3d_ds_control_point, (4.5, 20.0, x), dict(mode="lower_band", Nxy=24, Nz=12, Nw=256)))
    res_u45 = run_batch(tasks_u45, jobs=jobs)
    n_x45 = len(x_u45)
    ds3d_v1 = res_u45[0:n_x45]
    ds3d_v0 = res_u45[n_x45:2 * n_x45]
    ds3d_alpha_b = res_u45[2 * n_x45:3 * n_x45]
    ds3d_lower_b = res_u45[3 * n_x45:4 * n_x45]
    v1_by_x = {r["x"]: r for r in ds3d_v1}

    # U=4.5 interacting-alpha-filling controls (alpha_branch and no_beta matched to ne_a_lutt)
    tasks_u45_int = []
    for x in x_ctrl:
        ne_a_int = v1_by_x[x]["ne_a_lutt"]
        tasks_u45_int.append((run_3d_ds_control_point, (4.5, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
        tasks_u45_int.append((run_3d_ds_control_point, (4.5, 20.0, x), dict(mode="no_beta", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
    res_u45_int = run_batch(tasks_u45_int, jobs=jobs)
    ds3d_u45_alpha_int = res_u45_int[0::2]
    ds3d_u45_nobeta_int = res_u45_int[1::2]

    # U=6.0 sweep across x = [0.14, 0.20, 0.26, 0.30] with v1, v0, alpha_branch, lower_band
    tasks_u60 = []
    for x in x_ctrl:
        tasks_u60.append((run_3d_ds_flex_point, (6.0, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=1.0)))
        tasks_u60.append((run_3d_ds_flex_point, (6.0, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=0.0)))
        tasks_u60.append((run_3d_ds_control_point, (6.0, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256)))
        tasks_u60.append((run_3d_ds_control_point, (6.0, 20.0, x), dict(mode="lower_band", Nxy=24, Nz=12, Nw=256)))
    res_u60 = run_batch(tasks_u60, jobs=jobs)
    u60_v1 = res_u60[0::4]
    u60_v0 = res_u60[1::4]
    u60_ab = res_u60[2::4]
    u60_lb = res_u60[3::4]

    tasks_u60_int = []
    for i, x in enumerate(x_ctrl):
        ne_a_int = u60_v1[i]["ne_a_lutt"]
        tasks_u60_int.append((run_3d_ds_control_point, (6.0, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
        tasks_u60_int.append((run_3d_ds_control_point, (6.0, 20.0, x), dict(mode="no_beta", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
    res_u60_int = run_batch(tasks_u60_int, jobs=jobs)
    ds3d_u60 = [
        dict(
            x=x, v1=u60_v1[i], v0=u60_v0[i],
            alpha_branch=u60_ab[i], lower_band=u60_lb[i],
            alpha_branch_int=res_u60_int[2 * i], no_beta_int=res_u60_int[2 * i + 1],
        )
        for i, x in enumerate(x_ctrl)
    ]

    # 3D FLEX convergence (+1 in Nk: 32^2x16; +1 in Nw: 512; reuse already-computed 24^2x12_Nw256)
    conv_grids_3d = [(16, 8, 256), (24, 12, 128), (24, 12, 256), (24, 12, 512), (32, 16, 256)]
    conv_tasks_3d = []
    for Nxy, Nz, Nw in conv_grids_3d:
        if (Nxy, Nz, Nw) != (24, 12, 256):
            conv_tasks_3d.append((run_3d_ds_flex_point, (4.5, 20.0, 0.20), dict(Nxy=Nxy, Nz=Nz, Nw=Nw, scale_V=1.0)))
            conv_tasks_3d.append((run_3d_ds_flex_point, (4.5, 20.0, 0.20), dict(Nxy=Nxy, Nz=Nz, Nw=Nw, scale_V=0.0)))
            conv_tasks_3d.append((run_3d_ds_control_point, (4.5, 20.0, 0.20), dict(mode="alpha_branch", Nxy=Nxy, Nz=Nz, Nw=Nw)))
            conv_tasks_3d.append((run_3d_ds_control_point, (4.5, 20.0, 0.20), dict(mode="lower_band", Nxy=Nxy, Nz=Nz, Nw=Nw)))
    conv_res_3d = run_batch(conv_tasks_3d, jobs=jobs)
    ds3d_conv = []
    ptr = 0
    for Nxy, Nz, Nw in conv_grids_3d:
        if (Nxy, Nz, Nw) == (24, 12, 256):
            rv1, rv0, rab, rlb = ds3d_v1[2], ds3d_v0[2], ds3d_alpha_b[2], ds3d_lower_b[2]
        else:
            rv1, rv0, rab, rlb = conv_res_3d[ptr:ptr + 4]
            ptr += 4
        ds3d_conv.append(dict(
            grid=f"{Nxy}x{Nxy}x{Nz}_Nw{Nw}",
            lam_v1=rv1["lam_d"], lam_v0=rv0["lam_d"],
            lam_alpha_branch=rab["lam_d"], lam_lower_band=rlb["lam_d"],
            pct_change=(rv1["lam_d"] / rv0["lam_d"] - 1.0) * 100.0,
            pct_vs_alpha_branch=(rv1["lam_d"] / rab["lam_d"] - 1.0) * 100.0,
            pct_vs_lower_band=(rv1["lam_d"] / rlb["lam_d"] - 1.0) * 100.0,
        ))

    # Jiang (2209.05151) unphysical 2D s-wave V benchmark
    swave_tasks = (
        [(run_1band_flex, (1.0, -0.15, 0.0, 4.5, 20.0, p), dict(Nx=32, Nw=256)) for p in [0.18, 0.24, 0.28]]
        + [(run_2d_swave_ds_point, (4.5, 20.0, nd_t), dict(V_swave=1.0, target_ns=0.10, Nx=32, Nw=256)) for nd_t in [0.80, 0.75, 0.70]]
    )
    swave_res = run_batch(swave_tasks, jobs=jobs)
    swave_v0 = swave_res[:3]
    swave_v1 = swave_res[3:]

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
        max_wd_beta_occ_x020=max_wd_beta_occ,
        ds3d_u45_v1=ds3d_v1, ds3d_u45_v0=ds3d_v0,
        ds3d_u45_alpha_branch=ds3d_alpha_b, ds3d_u45_lower_band=ds3d_lower_b,
        ds3d_u45_alpha_branch_int=ds3d_u45_alpha_int, ds3d_u45_no_beta_int=ds3d_u45_nobeta_int,
        ds3d_u60=ds3d_u60,
        convergence=ds3d_conv, swave_v0_ref=swave_v0, swave_v1_jiang=swave_v1, ed_2x3_Pd=ed_ds,
    )
    print(
        f"  3D d-s x=0.20 U=4.5: hyb={ds3d_v1[2]['lam_d']:.5f} vs V=0={ds3d_v0[2]['lam_d']:.5f} "
        f"({(ds3d_v1[2]['lam_d']/ds3d_v0[2]['lam_d']-1)*100:+.2f}%), "
        f"alpha_branch={ds3d_alpha_b[2]['lam_d']:.5f} ({(ds3d_v1[2]['lam_d']/ds3d_alpha_b[2]['lam_d']-1)*100:+.2f}%), "
        f"lower_band={ds3d_lower_b[2]['lam_d']:.5f} ({(ds3d_v1[2]['lam_d']/ds3d_lower_b[2]['lam_d']-1)*100:+.2f}%)"
    )

    print("\n=== [4] MECHANISM (i): 3-ORBITAL EMERY FLEX (MATCHED T/W_AB AND EQUAL PHYSICAL T) + 2x2 Ni4O8 ED ===")
    p_em = [0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.34]
    k48 = np.arange(48) * (2.0 * np.pi / 48)
    KX48, KY48 = np.meshgrid(k48, k48, indexing="ij")
    ev_cu48, _, _, _ = emery_H0_eigs(KX48, KY48, **BN2020_CACUO2_DP)
    ev_ni48, _, _, _ = emery_H0_eigs(KX48, KY48, **BN2020_LANIO2_DP)
    W_cu = float(np.max(ev_cu48[..., 2]) - np.min(ev_cu48[..., 2]))
    W_ni = float(np.max(ev_ni48[..., 2]) - np.min(ev_ni48[..., 2]))
    T_cu = 0.0030 * W_cu
    T_ni = 0.0030 * W_ni

    # Verify exact ARPES-range mass-enhancement calibration at p=0.20, T/W_AB=0.0045 (m*_FS = 2.787 for both)
    cal_cu20, cal_ni20 = run_batch([
        (run_emery_flex_point, (2.69, 2.432, 0.0045 * W_cu, 0.20), dict(t_pd=1.20, t_pp=0.53, Nx=48, Nw=256)),
        (run_emery_flex_point, (4.39, 1.659, 0.0045 * W_ni, 0.20), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=256)),
    ], jobs=jobs)

    # Protocol 3: Botana & Norman (1908.10946 Table II) exact Wannier parameters, 48^2, Nw=512:
    # (a) matched T/W_AB = 0.0030 (T_cu = 9.363 meV, T_ni = 7.827 meV)
    # (b) equal physical T = T_cu = 9.363 meV for LaNiO2 (both sameU = 2.432 eV and cal = 1.659 eV)
    # (c) equal physical T = T_cu = 9.363 meV with LaNiO2 U_d = 1.7019 eV recalibrated to match CaCuO2 m*_FS at p=0.22
    p_eqT_match = [0.22, 0.26, 0.30, 0.34]
    U_ni_eqT_match = 1.7019
    bn_tasks = (
        [(run_emery_flex_point, (2.69, 2.432, T_cu, p), dict(t_pd=1.20, t_pp=0.53, Nx=48, Nw=512)) for p in p_em]
        + [(run_emery_flex_point, (4.39, 2.432, T_ni, p), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)) for p in p_em]
        + [(run_emery_flex_point, (4.39, 1.659, T_ni, p), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)) for p in p_em]
        + [(run_emery_flex_point, (4.39, 2.432, T_cu, p), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)) for p in p_em]
        + [(run_emery_flex_point, (4.39, 1.659, T_cu, p), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)) for p in p_em]
        + [(run_emery_flex_point, (4.39, U_ni_eqT_match, T_cu, p), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)) for p in p_eqT_match]
        + [
            (run_emery_flex_point, (2.69, 2.432, T_cu, 0.26), dict(t_pd=1.20, t_pp=0.53, Nx=48, Nw=512, dc_mode="hartree_diff")),
            (run_emery_flex_point, (4.39, 2.432, T_ni, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff")),
            (run_emery_flex_point, (4.39, 1.659, T_ni, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff")),
        ]
    )
    bn_res = run_batch(bn_tasks, jobs=jobs)
    np_em = len(p_em)
    bn_cu = bn_res[0:np_em]
    bn_ni_sameU = bn_res[np_em:2 * np_em]
    bn_ni_cal = bn_res[2 * np_em:3 * np_em]
    bn_ni_sameU_eqT = bn_res[3 * np_em:4 * np_em]
    bn_ni_cal_eqT = bn_res[4 * np_em:5 * np_em]
    bn_ni_cal_eqT_matched = bn_res[5 * np_em:5 * np_em + len(p_eqT_match)]
    dc_base = 5 * np_em + len(p_eqT_match)
    dc_check = dict(
        cu_hdiff=bn_res[dc_base],
        ni_sameU_hdiff=bn_res[dc_base + 1],
        ni_cal_hdiff=bn_res[dc_base + 2],
    )

    # Generic Emery Delta_pd sweep at p=0.18, 0.22, 0.26, 0.30 (48^2, Nw=256), plus equal physical T check at p=0.26
    W_gen = {}
    for D in [2.7, 4.4, 6.5]:
        ev_g, _, _, _ = emery_H0_eigs(KX48, KY48, D, t_pd=1.3, t_pp=0.6)
        W_gen[D] = float(np.max(ev_g[..., 2]) - np.min(ev_g[..., 2]))
    U_cal_gen = {2.7: 2.850, 4.4: 1.827, 6.5: 1.206}
    T_gen27 = 0.0045 * W_gen[2.7]
    gen_tasks = []
    for D in [2.7, 4.4, 6.5]:
        for p in [0.18, 0.22, 0.26, 0.30]:
            gen_tasks.append((run_emery_flex_point, (D, U_cal_gen[D], 0.0045 * W_gen[D], p), dict(t_pd=1.3, t_pp=0.6, Nx=48, Nw=256)))
    for D in [2.7, 4.4, 6.5]:
        for p in [0.18, 0.22, 0.26, 0.30]:
            gen_tasks.append((run_emery_flex_point, (D, 3.00, 0.0045 * W_gen[D], p), dict(t_pd=1.3, t_pp=0.6, Nx=48, Nw=256)))
    for D in [4.4, 6.5]:
        gen_tasks.append((run_emery_flex_point, (D, U_cal_gen[D], T_gen27, 0.26), dict(t_pd=1.3, t_pp=0.6, Nx=48, Nw=256)))
        gen_tasks.append((run_emery_flex_point, (D, 3.00, T_gen27, 0.26), dict(t_pd=1.3, t_pp=0.6, Nx=48, Nw=256)))
    gen_res = run_batch(gen_tasks, jobs=jobs)
    gen_cal = {str(D): gen_res[4 * i:4 * (i + 1)] for i, D in enumerate([2.7, 4.4, 6.5])}
    gen_fixU = {str(D): gen_res[12 + 4 * i:12 + 4 * (i + 1)] for i, D in enumerate([2.7, 4.4, 6.5])}
    generic_eqT_p026 = {
        "T_eV": float(T_gen27),
        "cal": {"2.7": gen_cal["2.7"][2], "4.4": gen_res[24], "6.5": gen_res[26]},
        "fixU": {"2.7": gen_fixU["2.7"][2], "4.4": gen_res[25], "6.5": gen_res[27]},
    }

    # Emery FLEX convergence (+1 in Nk: 64^2; +1 in Nw: 1024; both matched T/W_AB and equal physical T_cu)
    conv_grids_em = [(32, 256), (48, 256), (48, 512), (48, 1024), (64, 512)]
    em_conv_tasks = []
    for Nx, Nw in conv_grids_em:
        if (Nx, Nw) != (48, 512):
            em_conv_tasks.append((run_emery_flex_point, (2.69, 2.432, T_cu, 0.26), dict(t_pd=1.20, t_pp=0.53, Nx=Nx, Nw=Nw)))
            em_conv_tasks.append((run_emery_flex_point, (4.39, 2.432, T_ni, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)))
            em_conv_tasks.append((run_emery_flex_point, (4.39, 1.659, T_ni, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)))
            em_conv_tasks.append((run_emery_flex_point, (4.39, 2.432, T_cu, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)))
            em_conv_tasks.append((run_emery_flex_point, (4.39, 1.659, T_cu, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=Nx, Nw=Nw)))
    em_conv_res = run_batch(em_conv_tasks, jobs=jobs)
    em_conv = []
    ptr = 0
    for Nx, Nw in conv_grids_em:
        if (Nx, Nw) == (48, 512):
            rc, rn_s, rn_c, rn_s_eqT, rn_c_eqT = bn_cu[4], bn_ni_sameU[4], bn_ni_cal[4], bn_ni_sameU_eqT[4], bn_ni_cal_eqT[4]
        else:
            rc, rn_s, rn_c, rn_s_eqT, rn_c_eqT = em_conv_res[ptr:ptr + 5]
            ptr += 5
        em_conv.append(dict(
            grid=f"{Nx}x{Nx}_Nw{Nw}",
            lam_cu=rc["lam_d"],
            lam_ni_sameU=rn_s["lam_d"], lam_ni_cal=rn_c["lam_d"],
            pct_sameU=(rn_s["lam_d"] / rc["lam_d"] - 1.0) * 100.0,
            pct_cal=(rn_c["lam_d"] / rc["lam_d"] - 1.0) * 100.0,
            lam_ni_sameU_eqT=rn_s_eqT["lam_d"], lam_ni_cal_eqT=rn_c_eqT["lam_d"],
            pct_sameU_eqT=(rn_s_eqT["lam_d"] / rc["lam_d"] - 1.0) * 100.0,
            pct_cal_eqT=(rn_c_eqT["lam_d"] / rc["lam_d"] - 1.0) * 100.0,
        ))

    def interp_crossing(rows, lam_thr):
        for a, b in zip(rows[:-1], rows[1:]):
            if a["lam_d"] >= lam_thr >= b["lam_d"]:
                return float(a["p"] + (lam_thr - a["lam_d"]) / (b["lam_d"] - a["lam_d"]) * (b["p"] - a["p"]))
        return None

    crossings = dict(
        p060_cu=interp_crossing(bn_cu, 0.60),
        p060_ni_sameU=interp_crossing(bn_ni_sameU, 0.60),
        p060_ni_cal=interp_crossing(bn_ni_cal, 0.60),
        p060_ni_sameU_eqT=interp_crossing(bn_ni_sameU_eqT, 0.60),
        p060_ni_cal_eqT=interp_crossing(bn_ni_cal_eqT, 0.60),
        p050_cu=interp_crossing(bn_cu, 0.50),
        p050_ni_sameU=interp_crossing(bn_ni_sameU, 0.50),
        p050_ni_cal=interp_crossing(bn_ni_cal, 0.50),
        p050_ni_sameU_eqT=interp_crossing(bn_ni_sameU_eqT, 0.50),
        p050_ni_cal_eqT=interp_crossing(bn_ni_cal_eqT, 0.50),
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
        ed_ni2o7.append(dict(Dpd=Dpd, nh_d2=nd2, nh_d3=nd3, nh_d4=nd4, fd23=2 * (nd3 - nd2), fd34=2 * (nd4 - nd3)))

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
                fd45=4 * (nd5 - nd4), fd56=4 * (nd6 - nd5), docc5=float(np.mean(r5["docc"][:4]))
            ))
        ed_ni4o8[tag] = rows

    out["mechanism_i"] = dict(
        exact_T_eV=dict(CaCuO2=T_cu, LaNiO2=T_ni, W_AB_CaCuO2=W_cu, W_AB_LaNiO2=W_ni),
        calibration_check=dict(
            CaCuO2_mstar_FS=cal_cu20["mstar_FS"],
            LaNiO2_mstar_FS=cal_ni20["mstar_FS"],
            CaCuO2_p022_Tcu_mstar_FS=bn_cu[3]["mstar_FS"],
            LaNiO2_p022_Tcu_U17019_mstar_FS=bn_ni_cal_eqT_matched[0]["mstar_FS"],
        ),
        crossings=crossings,
        bn2020_cacuo2=bn_cu,
        bn2020_lanio2_sameU=bn_ni_sameU,
        bn2020_lanio2_cal=bn_ni_cal,
        bn2020_lanio2_sameU_eqT=bn_ni_sameU_eqT,
        bn2020_lanio2_cal_eqT=bn_ni_cal_eqT,
        bn2020_lanio2_cal_eqT_matched=bn_ni_cal_eqT_matched,
        dc_check_p026=dc_check,
        generic_cal=gen_cal,
        generic_fixU=gen_fixU,
        generic_eqT_p026=generic_eqT_p026,
        convergence=em_conv,
        ed_ni2o7=ed_ni2o7,
        ed_ni4o8=ed_ni4o8,
    )
    out["runtime_sec"] = time.time() - t0
    out["jobs_used"] = jobs

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['runtime_sec']:.1f}s.")


if __name__ == "__main__":
    main()
