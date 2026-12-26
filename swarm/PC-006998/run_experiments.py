"""End-to-end reproducible experiment suite for PC-006998:
Unified parameter-free analytical modeling of cosmic void auto-correlations
xi_vv^s(s, mu) and void-galaxy cross-correlations xi_vg^s(s, mu) in redshift space.

Runs cleanly on 1 CPU core (OMP_NUM_THREADS=1, NUMBA_NUM_THREADS=1).
Experiments:
  - Exp 0: 5 analytic limit checks + 4 theory convergence + 4 simulation convergence tables
  - Exp 1: Fiducial 24-box PM12 ensemble (6.29 (h^-1 Gpc)^3): Case A & B xi_vv^s, xi_vg^s,
           Desjacques+08 velocity bias, exclusion-induced quadrupole, baselines comparison
  - Exp 2: Biased galaxy tracers (b_g ~ 1.8, 12 PM12 boxes): Chuang+17 beta_v = f/b_g test
  - Exp 3: Joint (f, epsilon_AP) parameter recovery + mismatched-fiducial AP tests
           (Omega_m^fid = 0.25, 0.35 vs true 0.30) with Hartlap-corrected mock covariance
  - Exp 4: Out-of-sample cosmologies (Omega_m=0.25/sigma8=0.70, Omega_m=0.35/sigma8=0.90)
           and second void-finder setting (R_G=10, delta_th=-0.38, R_ex=22), zero refitting

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
      python3 -u submission/PC-006998/run_experiments.py
"""

from __future__ import annotations

import json
import multiprocessing
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

N_WORKERS = 3
M_MC_PROD = 65536
_SPAWN_CTX = multiprocessing.get_context("spawn")

import numpy as np
from scipy import fft, special

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import cosmology_and_theory as ct
import kac_rice as kr
import sim_and_measure as sm

Z_OUT = 0.5
S_EDGES = np.linspace(0.0, 90.0, 19)  # 18 bins, ds = 5 h^-1 Mpc
S_CENTERS = 0.5 * (S_EDGES[:-1] + S_EDGES[1:])
N_MU_MEAS = 20

# Fiducial cosmology & void finder
FID_COSMO_CFG = dict(Om0=0.30, Ob0=0.049, h=0.677, ns=0.967, sigma8=0.81)
FID_FINDER = dict(R_G=8.0, delta_th=-0.40, R_ex=18.0)


def _bin_avg_multipoles_2d(s_edges: np.ndarray, fn_2d, n_sub_s: int = 3, n_mu: int = 16, hard_ex: float = 0.0):
    """Exact volume-weighted bin-averaged Legendre multipoles (xi_0, xi_2, xi_4)."""
    xm, wm = np.polynomial.legendre.leggauss(n_mu)
    mu = 0.5 * (xm + 1.0)
    wmu = 0.5 * wm
    L0 = np.ones_like(mu)
    L2 = special.eval_legendre(2, mu)
    L4 = special.eval_legendre(4, mu)
    n_s = s_edges.size - 1
    x0 = np.zeros(n_s); x2 = np.zeros(n_s); x4 = np.zeros(n_s)
    # Gauss-Legendre in s within each radial bin weighted by s^2 (exact spherical shell volume avg!)
    xs, ws = np.polynomial.legendre.leggauss(n_sub_s)
    for ib in range(n_s):
        a, b = s_edges[ib], s_edges[ib + 1]
        # Split panel at hard_ex if inside bin (avoids ringing on sharp step!)
        if hard_ex > 0.0 and a < hard_ex < b:
            panels = [(a, hard_ex), (hard_ex, b)]
        else:
            panels = [(a, b)]
        w_tot = 0.0; v0 = 0.0; v2 = 0.0; v4 = 0.0
        for pa, pb in panels:
            half = 0.5 * (pb - pa); mid = 0.5 * (pa + pb)
            ss = mid + half * xs
            ww = half * ws * (ss ** 2)
            for s_v, w_v in zip(ss, ww):
                if hard_ex > 0.0 and s_v < hard_ex:
                    xi_m = np.full_like(mu, -1.0)
                else:
                    xi_m = np.asarray(fn_2d(s_v * np.sqrt(1.0 - mu ** 2), s_v * mu), dtype=float)
                v0 += w_v * float(np.sum(xi_m * wmu * L0))
                v2 += w_v * 5.0 * float(np.sum(xi_m * wmu * L2))
                v4 += w_v * 9.0 * float(np.sum(xi_m * wmu * L4))
                w_tot += w_v
        x0[ib] = v0 / w_tot; x2[ib] = v2 / w_tot; x4[ib] = v4 / w_tot
    return x0, x2, x4


def _cov_and_chi2(data_mat: np.ndarray, model_vec: np.ndarray, idx_use: np.ndarray) -> tuple[float, int, np.ndarray, np.ndarray]:
    """Compute Hartlap-corrected chi^2 of mean vector vs model using independent box ensemble.

    data_mat: shape (M_box, n_data). Returns (chi2_of_mean, dof, mean_vec, inv_cov_mean_hartlap).
    """
    M = data_mat.shape[0]
    D = data_mat[:, idx_use]
    mean = np.mean(D, axis=0)
    cov_1 = np.cov(D, rowvar=False, ddof=1)
    p = len(idx_use)
    cov_1 = 0.5 * (cov_1 + cov_1.T)
    # Tiny ridge only if degenerate
    diag_med = float(np.median(np.diag(cov_1)))
    if diag_med > 0:
        cov_1 += 1e-8 * diag_med * np.eye(p)
    hartlap = (M - p - 2.0) / (M - 1.0)
    inv_cov_1 = hartlap * np.linalg.inv(cov_1)
    inv_cov_mean = M * inv_cov_1
    diff = mean - model_vec[idx_use]
    chi2 = float(diff @ (inv_cov_mean @ diff))
    return chi2, p, mean, inv_cov_mean


def _run_one_box(cosmo: ct.FlatLCDM, N: int, L: float, z: float, n_steps: int, seed: int, finder: dict, mode: str = "pm", dm_stride: int = 25, ap_pairs: list | None = None):
    pos, vel = sm.run_pm_sim(cosmo, N=N, L=L, z_out=z, z_init=19.0, n_steps=n_steps, seed=seed, mode=mode)
    dsm_r, vsm_r = sm.smooth_density_and_vel(pos, vel, N, L, R_G=finder["R_G"])
    vc_r, _, vv_r = sm.find_gaussian_spherical_voids(dsm_r, L, delta_th=finder["delta_th"], R_ex=finder["R_ex"], vel_sm=vsm_r)
    vc_a = vc_r.copy(); vc_a[:, 2] = (vc_a[:, 2] + vv_r[:, 2]) % L
    pos_s = pos.copy(); pos_s[:, 2] = (pos_s[:, 2] + vel[:, 2]) % L
    dsm_s, _ = sm.smooth_density_and_vel(pos_s, None, N, L, R_G=finder["R_G"])
    vc_s, _, _ = sm.find_gaussian_spherical_voids(dsm_s, L, delta_th=finder["delta_th"], R_ex=finder["R_ex"])

    # Real-space correlations & velocities
    _, vv_r0, _, _ = sm.measure_xi_s_mu_and_multipoles(vc_r, vc_r, L, S_EDGES, 10, True)
    sub_r = pos[::dm_stride]; sub_vr = vel[::dm_stride]
    sub_s = pos_s[::dm_stride]
    _, vg_r0, _, _ = sm.measure_xi_s_mu_and_multipoles(vc_r, sub_r, L, S_EDGES, 10, False)
    c_vg, vs_vg, _ = sm._pair_vel_profile(vc_r.astype(np.float64), vv_r.astype(np.float64), sub_r.astype(np.float64), sub_vr.astype(np.float64), L, S_EDGES, False)
    v_vg = np.where(c_vg > 0, vs_vg / np.maximum(c_vg, 1), 0.0)
    c_vv, vs_vv, _ = sm._pair_vel_profile(vc_r.astype(np.float64), vv_r.astype(np.float64), vc_r.astype(np.float64), vv_r.astype(np.float64), L, S_EDGES, True)
    v_vv = np.where(c_vv > 0, vs_vv / np.maximum(c_vv, 1), 0.0)

    # Redshift-space multipoles
    _, vvA0, vvA2, vvA4 = sm.measure_xi_s_mu_and_multipoles(vc_a, vc_a, L, S_EDGES, N_MU_MEAS, True)
    _, vvB0, vvB2, vvB4 = sm.measure_xi_s_mu_and_multipoles(vc_s, vc_s, L, S_EDGES, N_MU_MEAS, True)
    _, vgA0, vgA2, vgA4 = sm.measure_xi_s_mu_and_multipoles(vc_a, sub_s, L, S_EDGES, N_MU_MEAS, False)
    _, vgB0, vgB2, vgB4 = sm.measure_xi_s_mu_and_multipoles(vc_s, sub_s, L, S_EDGES, N_MU_MEAS, False)

    out = {
        "n_A": len(vc_r), "n_B": len(vc_s),
        "sig0_r": float(np.std(dsm_r)), "sig0_s": float(np.std(dsm_s)),
        "sig_v": float(np.std(vv_r)),
        "vv_r0": vv_r0, "vg_r0": vg_r0, "v_vg": v_vg, "v_vv": v_vv,
        "vvA0": vvA0, "vvA2": vvA2, "vvA4": vvA4,
        "vvB0": vvB0, "vvB2": vvB2, "vvB4": vvB4,
        "vgA0": vgA0, "vgA2": vgA2, "vgA4": vgA4,
        "vgB0": vgB0, "vgB2": vgB2, "vgB4": vgB4,
    }
    if ap_pairs:
        out["ap"] = {}
        for label, qp, ql in ap_pairs:
            _, a0, a2, _ = sm.measure_xi_s_mu_aniso_ap(vc_a, vc_a, L, S_EDGES, qp, ql, N_MU_MEAS, True)
            _, b0, b2, _ = sm.measure_xi_s_mu_aniso_ap(vc_s, vc_s, L, S_EDGES, qp, ql, N_MU_MEAS, True)
            _, c0, c2, _ = sm.measure_xi_s_mu_aniso_ap(vc_a, sub_s, L, S_EDGES, qp, ql, N_MU_MEAS, False)
            _, d0, d2, _ = sm.measure_xi_s_mu_aniso_ap(vc_s, sub_s, L, S_EDGES, qp, ql, N_MU_MEAS, False)
            out["ap"][label] = {"vvA0": a0, "vvA2": a2, "vvB0": b0, "vvB2": b2, "vgA0": c0, "vgA2": c2, "vgB0": d0, "vgB2": d2}
    return out


# ---------------------------------------------------------------------------
# Exp 0: Analytic Limits & Numerical Convergence Tables
# ---------------------------------------------------------------------------

def _worker_box(args):
    cosmo_cfg, N, L, z, n_steps, seed, finder, mode, dm_stride, ap_pairs = args
    c = ct.FlatLCDM(**cosmo_cfg)
    return _run_one_box(c, N, L, z, n_steps, seed, finder, mode=mode, dm_stride=dm_stride, ap_pairs=ap_pairs)


def _worker_exp2(args):
    cosmo_cfg, finder_g, seed_sim, seed_tr = args
    c = ct.FlatLCDM(**cosmo_cfg)
    pos, vel = sm.run_pm_sim(c, N=128, L=640.0, z_out=Z_OUT, z_init=19.0, n_steps=12, seed=seed_sim, mode="pm")
    pos_g, vel_g, bg_m = sm.sample_biased_tracers(pos, vel, 128, 640.0, b_g_target=1.45, n_tracers=300000, seed=seed_tr, smooth_R=4.0)
    dsm_r, vsm_r = sm.smooth_density_and_vel(pos_g, vel_g, 128, 640.0, R_G=finder_g["R_G"])
    vc_r, _, vv_r = sm.find_gaussian_spherical_voids(dsm_r, 640.0, delta_th=finder_g["delta_th"], R_ex=finder_g["R_ex"], vel_sm=vsm_r)
    vc_a = vc_r.copy(); vc_a[:, 2] = (vc_a[:, 2] + vv_r[:, 2]) % 640.0
    pos_gs = pos_g.copy(); pos_gs[:, 2] = (pos_gs[:, 2] + vel_g[:, 2]) % 640.0
    dsm_s, _ = sm.smooth_density_and_vel(pos_gs, None, 128, 640.0, R_G=finder_g["R_G"])
    vc_s, _, _ = sm.find_gaussian_spherical_voids(dsm_s, 640.0, delta_th=finder_g["delta_th"], R_ex=finder_g["R_ex"])
    _, a0, a2, _ = sm.measure_xi_s_mu_and_multipoles(vc_a, vc_a, 640.0, S_EDGES, N_MU_MEAS, True)
    _, b0, b2, _ = sm.measure_xi_s_mu_and_multipoles(vc_s, vc_s, 640.0, S_EDGES, N_MU_MEAS, True)
    sub_gs = pos_gs[::3]
    _, c0, c2, _ = sm.measure_xi_s_mu_and_multipoles(vc_a, sub_gs, 640.0, S_EDGES, N_MU_MEAS, False)
    _, d0, d2, _ = sm.measure_xi_s_mu_and_multipoles(vc_s, sub_gs, 640.0, S_EDGES, N_MU_MEAS, False)
    return bg_m, len(vc_r), len(vc_s), a0, a2, b0, b2, c0, c2, d0, d2


def run_exp0(cosmo: ct.FlatLCDM) -> dict:
    print("[Exp 0] Analytic limits & convergence tables...")
    t0 = time.time()
    m = ct.UnifiedVoidModel(cosmo, z=Z_OUT, **FID_FINDER, b_g=1.0)
    pred = kr.KacRiceVoidPredictor(m, m_mc=M_MC_PROD, n_mu_k=24, n_k=280, b_each=0.9)

    # Limit 1: f -> 0
    m0 = ct.UnifiedVoidModel(cosmo, z=Z_OUT, **FID_FINDER, b_g=1.0)
    m0.f = 0.0
    sp = np.array([10.0, 20.0, 30.0, 50.0]); sl = np.array([15.0, 20.0, 10.0, 30.0])
    lim1_vv = float(np.max(np.abs(m0.xi_vv_s_caseA(sp, sl) - m0.xi_vv_r(np.hypot(sp, sl)))))
    lim1_vg = float(np.max(np.abs(m0.xi_vg_s_caseA(sp, sl) - m0.xi_vg_r(np.hypot(sp, sl)))))

    # Limit 2: Pure hard sphere + constant sigma_vv -> exact erf
    m_hs = ct.UnifiedVoidModel(cosmo, z=Z_OUT, **FID_FINDER, b_g=1.0, use_py=False)
    m_hs._xi_vv_unex_tab[:] = 0.0
    sig_c = 5.0
    sp_t = np.array([0.0, 10.0, 15.0, 17.8, 25.0, 35.0])
    sl_t = np.array([15.0, 20.0, 12.0, 5.0, 10.0, 20.0])
    num_hs = m_hs.xi_vv_s_caseA(sp_t, sl_t, const_sigma=sig_c, zero_v12=True, y_half=70.0, n_quad=180)
    ana_hs = np.array([
        -0.5 * (special.erf((np.sqrt(m_hs.R_ex ** 2 - p ** 2) - l) / (np.sqrt(2.0) * sig_c))
                + special.erf((np.sqrt(m_hs.R_ex ** 2 - p ** 2) + l) / (np.sqrt(2.0) * sig_c)))
        if p < m_hs.R_ex else 0.0
        for p, l in zip(sp_t, sl_t)
    ])
    lim2_err = float(np.max(np.abs(num_hs - ana_hs)))

    # Limit 3: R_ex -> 0, s = 100 h^-1 Mpc -> linear Kaiser ratio
    m_k = ct.UnifiedVoidModel(cosmo, z=Z_OUT, R_G=8.0, delta_th=-0.40, R_ex=0.0, use_py=False)
    m_k.bv_k = np.full_like(m_k.k, m_k.b_v_lin)
    m_k.W_vel = np.ones_like(m_k.k)
    m_k.sigma_v_1d = m_k.sigma_m_1d
    m_k._precompute_radial_tables()
    s_k = np.array([80.0, 100.0])
    x0_sm, x2_sm, _ = m_k.multipoles_from_2d(s_k, lambda p, l: m_k.xi_vv_s_caseA(p, l, include_exclusion=False, y_half=90.0, n_quad=160), n_mu=16)
    x0_ka, x2_ka, _ = m_k.xi_vv_kaiser_multipoles(s_k)
    lim3 = {
        "s100_xi0_sm": round(float(x0_sm[1]), 6), "s100_xi0_kaiser": round(float(x0_ka[1]), 6),
        "s100_xi0_rel": round(float(abs(x0_sm[1] - x0_ka[1]) / abs(x0_ka[1])), 4),
        "s100_xi2_sm": round(float(x2_sm[1]), 6), "s100_xi2_kaiser": round(float(x2_ka[1]), 6),
    }

    # Limit 4: Exact Case A pair-count conservation along s_para (split at +-y0)
    y0 = np.sqrt(m.R_ex ** 2 - 12.0 ** 2)
    sl_f = np.concatenate([np.linspace(-180, -y0 - 1e-6, 260), np.linspace(-y0 + 1e-6, y0 - 1e-6, 80), np.linspace(y0 + 1e-6, 180, 260)])
    ir = float(np.trapezoid(m.xi_vv_r(np.hypot(12.0, sl_f)), sl_f))
    is_ = float(np.trapezoid(m.xi_vv_s_caseA(np.full_like(sl_f, 12.0), sl_f, y_half=90.0, n_quad=180), sl_f))
    lim4_rel = float(abs(is_ - ir) / abs(ir))

    # Limit 5: Pure 3D Gaussian field check (4 independent 128^3 boxes, ZERO nonlinear gravity!)
    g_x0 = []
    N, L = 128, 640.0
    kx, ky, kz = sm._kgrid_rfft(N, L)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    k = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
    Pk = np.zeros_like(k, dtype=np.float32)
    mk = k > 0
    Pk[mk] = cosmo.Pk_lin(k[mk].astype(np.float64), Z_OUT).astype(np.float32)
    WG = np.exp(-0.5 * (k * 8.0) ** 2).astype(np.float32)
    for sd in (701, 702, 703, 704):
        rng = np.random.default_rng(sd)
        dkg = fft.rfftn(rng.standard_normal((N, N, N), dtype=np.float32), workers=1) * np.sqrt(Pk * (N ** 3 / L ** 3)).astype(np.float32)
        dkg[0, 0, 0] = 0.0
        dsm = fft.irfftn(dkg * WG, s=(N, N, N), workers=1)
        vc, _, _ = sm.find_gaussian_spherical_voids(dsm, L, delta_th=m.delta_th_L, R_ex=0.0)
        _, x0g, _, _ = sm.measure_xi_s_mu_and_multipoles(vc, vc, L, S_EDGES, 10, True)
        g_x0.append(x0g)
    g_mean = np.mean(g_x0, axis=0)
    g_se = np.std(g_x0, axis=0, ddof=1) / np.sqrt(4)
    g_th = np.array([float(np.mean(np.interp(np.linspace(S_EDGES[i] + 0.5, S_EDGES[i + 1] - 0.5, 3), pred._r_kr, pred._xi_iso_L_tab, left=-1.0, right=0.0))) for i in range(len(S_CENTERS))])
    lim5_rows = [
        {"s": float(S_CENTERS[i]), "sim": round(float(g_mean[i]), 4), "se": round(float(g_se[i]), 4), "kr": round(float(g_th[i]), 4)}
        for i in (2, 3, 4, 5, 6, 8, 10, 12)
    ]

    # --- Theory convergence tables (production bolded; last row one step beyond!) ---
    c_mmc = []
    for mmc in (8192, 16384, 32768, 65536, 131072):
        pr = kr.KacRiceVoidPredictor(m, m_mc=mmc, n_mu_k=24, n_k=280, b_each=0.9)
        c_mmc.append({
            "m_mc": mmc,
            "xi_pk_iso_22p5": round(float(pr.xi_vv_pk_iso(np.array([22.5]))[0]), 5),
            "xi_pk_iso_32p5": round(float(pr.xi_vv_pk_iso(np.array([32.5]))[0]), 5),
            "xi_pk_s_27p5_mu0p7": round(float(pr.xi_vv_pk_s(27.5 * np.sqrt(1 - 0.49), 27.5 * 0.7, eulerian_adv=False)), 5),
        })

    c_nq = []
    for nq in (80, 140, 220, 320):
        v = float(pred.xi_vv_s_caseA_kr(np.array([15.0]), np.array([15.0]), y_half=65.0, n_quad=nq)[0])
        c_nq.append({"n_quad": nq, "xi_vv_A_15_15": round(v, 7)})

    c_nk = []
    for nk in (160, 280, 480):
        pr = kr.KacRiceVoidPredictor(m, m_mc=M_MC_PROD, n_mu_k=24, n_k=nk, b_each=0.9)
        c_nk.append({"n_k": nk, "xi_pk_s_27p5_mu0p7": round(float(pr.xi_vv_pk_s(27.5 * np.sqrt(1 - 0.49), 27.5 * 0.7, eulerian_adv=False)), 6)})

    # --- Simulation convergence tables: N (64, 128, 192, 256), L (400, 640, 960), steps (2LPT, 6, 12, 24) ---
    c_N = []
    for N_t in (64, 128, 192, 256):
        stride = max(1, (N_t ** 3) // 80000)
        b = _run_one_box(cosmo, N_t, 640.0, Z_OUT, 12, 101, FID_FINDER, mode="pm", dm_stride=stride)
        c_N.append({
            "N": N_t, "dx": round(640.0 / N_t, 2), "n_A": b["n_A"], "n_B": b["n_B"],
            "sig0_r": round(b["sig0_r"], 4), "sig_v": round(b["sig_v"], 3),
            "vvA0_22p5": round(float(b["vvA0"][4]), 4), "vvB2_27p5": round(float(b["vvB2"][5]), 4),
            "vgA0_17p5": round(float(b["vgA0"][3]), 4),
        })
        print(f"  [Conv N={N_t}] n_A={b['n_A']} sig_v={b['sig_v']:.3f} vgA0_17p5={b['vgA0'][3]:+.3f}")

    c_L = []
    for L_t, N_t in ((400.0, 80), (640.0, 128), (960.0, 192)):
        stride = max(1, (N_t ** 3) // 80000)
        b = _run_one_box(cosmo, N_t, L_t, Z_OUT, 12, 202, FID_FINDER, mode="pm", dm_stride=stride)
        c_L.append({
            "L": L_t, "N": N_t, "n_A_density": round(b["n_A"] / L_t ** 3, 7),
            "sig_v": round(b["sig_v"], 3), "vvA0_22p5": round(float(b["vvA0"][4]), 4),
            "vgA0_17p5": round(float(b["vgA0"][3]), 4),
        })

    c_steps = []
    for lab, md, ns in (("2LPT", "2lpt", 0), ("PM6", "pm", 6), ("PM12", "pm", 12), ("PM24", "pm", 24)):
        b = _run_one_box(cosmo, 128, 640.0, Z_OUT, ns, 101, FID_FINDER, mode=md, dm_stride=25)
        c_steps.append({
            "scheme": lab, "n_A": b["n_A"], "n_B": b["n_B"], "sig_v": round(b["sig_v"], 3),
            "vvA0_22p5": round(float(b["vvA0"][4]), 4), "vvB2_27p5": round(float(b["vvB2"][5]), 4),
            "vgA0_17p5": round(float(b["vgA0"][3]), 4),
        })

    out = {
        "analytic_limits": {
            "f_to_0_vv_max_abs": lim1_vv, "f_to_0_vg_max_abs": lim1_vg,
            "hard_sphere_erfc_max_abs": lim2_err,
            "kaiser_limit": lim3,
            "pair_conservation_1d_rel": lim4_rel,
            "pure_gaussian_4box_vs_kacrice": lim5_rows,
        },
        "convergence": {"m_mc": c_mmc, "n_quad": c_nq, "n_k": c_nk, "N_mesh": c_N, "L_box": c_L, "pm_steps": c_steps},
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 0] Done in {out['runtime_s']:.1f}s | HS erfc={lim2_err:.1e} | pair cons={lim4_rel:.2e}")
    return out


# ---------------------------------------------------------------------------
# Helper: evaluate all 4 unified theoretical predictions for a given (cosmo, finder, b_g)
# ---------------------------------------------------------------------------

def _eval_unified_predictions(cosmo: ct.FlatLCDM, z: float, finder: dict, b_g: float = 1.0, m_mc: int = M_MC_PROD):
    m = ct.UnifiedVoidModel(cosmo, z=z, **finder, b_g=b_g, use_py=True)
    pred = kr.KacRiceVoidPredictor(m, m_mc=m_mc, n_mu_k=20, n_k=260, b_each=0.9)
    # 1. Unified Case A xi_vv^s (Kac-Rice + R_ex + Desjacques+08 streaming)
    vvA0, vvA2, vvA4 = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: pred.xi_vv_s_caseA_kr(p, l, y_half=65.0, n_quad=140), n_sub_s=3, n_mu=14)
    # 2. Case A xi_vv^s WITHOUT hard-sphere exclusion (isolates exclusion-induced quadrupole!)
    vvA0_nox, vvA2_nox, _ = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: pred.xi_vv_s_caseA_kr(p, l, include_exclusion=False, y_half=65.0, n_quad=140), n_sub_s=3, n_mu=14)
    # 3. Unified Case B xi_vv^s (aniso Kac-Rice + sharp s-space R_ex; Chuang+17: no z-space +1 advection on n_v^s!)
    vvB0, vvB2, vvB4 = _bin_avg_multipoles_2d(
        S_EDGES,
        lambda p, l: np.array([pred.xi_vv_pk_s(float(pp), float(ll), eulerian_adv=False) for pp, ll in zip(np.atleast_1d(p), np.atleast_1d(l))]),
        n_sub_s=2, n_mu=10, hard_ex=finder["R_ex"],
    )
    vvB0_adv, vvB2_adv, _ = _bin_avg_multipoles_2d(
        S_EDGES,
        lambda p, l: np.array([pred.xi_vv_pk_s(float(pp), float(ll), eulerian_adv=True) for pp, ll in zip(np.atleast_1d(p), np.atleast_1d(l))]),
        n_sub_s=2, n_mu=10, hard_ex=finder["R_ex"],
    )
    # 4. Unified Case A xi_vg^s (spherical expansion + streaming, zero M/Q!)
    vgA0, vgA2, vgA4 = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: m.xi_vg_s_caseA(p, l, y_half=65.0, n_quad=140), n_sub_s=2, n_mu=14)
    # 5. Unified Case B xi_vg^s (monopole-stretched aniso Gaussian cond. + sigma_m_1d streaming!)
    vgB0, vgB2, vgB4 = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: pred.xi_vg_s_caseB_eul(p, l, sigma_sm=m.sigma_m_1d, y_half=40.0, n_quad=60), n_sub_s=2, n_mu=12)
    # Baselines:
    k0_A, k2_A, k4_A = m.xi_vv_kaiser_multipoles(S_CENTERS, b_v=m.b_v_lin, beta_override=m.f / m.b_v_lin)
    k0_B, k2_B, k4_B = m.xi_vv_kaiser_multipoles(S_CENTERS, b_v=m.b_vs_lin, beta_override=m.f / m.b_g)
    oldA0, oldA2, _ = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: m.xi_vv_s_caseA(p, l, y_half=65.0, n_quad=120), n_sub_s=2, n_mu=10)
    # Real-space predictions
    vv_r_th = np.where(S_CENTERS < finder["R_ex"], -1.0, pred.xi_vv_pk_iso(S_CENTERS))
    vg_r_th = m.xi_vg_r(S_CENTERS)
    v_vg_th = m.v_vg_r(S_CENTERS)
    v_vv_th = m.v12_vv_r(S_CENTERS)
    # Naive unfiltered Gaussian-smoothed velocity dispersion (without Desjacques+08 k^2 correction)
    sig_v_naive = float(np.sqrt((m.f ** 2 / 3.0) * m.sig_m1_sq))

    return m, pred, {
        "vvA0": vvA0, "vvA2": vvA2, "vvA4": vvA4,
        "vvA0_nox": vvA0_nox, "vvA2_nox": vvA2_nox,
        "vvB0": vvB0, "vvB2": vvB2, "vvB4": vvB4,
        "vvB0_adv": vvB0_adv, "vvB2_adv": vvB2_adv,
        "vgA0": vgA0, "vgA2": vgA2, "vgA4": vgA4,
        "vgB0": vgB0, "vgB2": vgB2, "vgB4": vgB4,
        "kaiser_A0": k0_A, "kaiser_A2": k2_A,
        "chuang17_B0": k0_B, "chuang17_B2": k2_B,
        "old_bv2_A0": oldA0, "old_bv2_A2": oldA2,
        "vv_r": vv_r_th, "vg_r": vg_r_th, "v_vg": v_vg_th, "v_vv": v_vv_th,
        "sig_v_desjacques": m.sigma_v_1d, "sig_v_naive_WG": sig_v_naive,
    }


# ---------------------------------------------------------------------------
# Exp 1 + Exp 3: 24-box Fiducial PM12 Ensemble + AP Parameter Recovery
# ---------------------------------------------------------------------------

def run_exp1_and_exp3(cosmo: ct.FlatLCDM) -> tuple[dict, dict, dict]:
    print("[Exp 1 & 3] 24-box PM12 fiducial ensemble (6.29 (h^-1 Gpc)^3) + AP recovery...")
    t0 = time.time()
    c_low = ct.FlatLCDM(Om0=0.25, Ob0=0.049, h=0.677, ns=0.967, sigma8=0.81)
    c_hi = ct.FlatLCDM(Om0=0.35, Ob0=0.049, h=0.677, ns=0.967, sigma8=0.81)
    qp_lo, ql_lo = cosmo.ap_alphas(Z_OUT, c_low)
    qp_hi, ql_hi = cosmo.ap_alphas(Z_OUT, c_hi)
    eps_true_lo = (ql_lo / qp_lo) ** (1.0 / 3.0) - 1.0
    eps_true_hi = (ql_hi / qp_hi) ** (1.0 / 3.0) - 1.0
    ap_pairs = [("fid_025", qp_lo, ql_lo), ("fid_035", qp_hi, ql_hi)]

    with ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=_SPAWN_CTX) as ex:
        jobs = [(FID_COSMO_CFG, 128, 640.0, Z_OUT, 12, 1000 + i, FID_FINDER, "pm", 25, ap_pairs) for i in range(24)]
        boxes = list(ex.map(_worker_box, jobs))
    print(f"  Completed 24/24 PM12 boxes on {N_WORKERS} workers ({time.time() - t0:.1f}s)")

    m, pred, th = _eval_unified_predictions(cosmo, Z_OUT, FID_FINDER, b_g=1.0, m_mc=M_MC_PROD)

    def stack(key): return np.array([b[key] for b in boxes])
    keys_save = ["vv_r0", "vg_r0", "v_vg", "v_vv", "vvA0", "vvA2", "vvA4", "vvB0", "vvB2", "vvB4", "vgA0", "vgA2", "vgA4", "vgB0", "vgB2", "vgB4"]
    means = {k: np.mean(stack(k), axis=0) for k in keys_save}
    ses = {k: np.std(stack(k), axis=0, ddof=1) / np.sqrt(len(boxes)) for k in keys_save}

    # Exact chi^2/dof over fitting windows:
    # vv: s in [20, 85] (bins 4..16); vg: s in [15, 75] (bins 3..14)
    idx_vv = np.arange(4, 17)
    idx_vg = np.arange(3, 15)
    stats = {}
    for lab, mk, tk, idxs in [
        ("vvA0", "vvA0", "vvA0", idx_vv), ("vvA2", "vvA2", "vvA2", idx_vv),
        ("vvA_kaiser0", "vvA0", "kaiser_A0", idx_vv), ("vvA_kaiser2", "vvA2", "kaiser_A2", idx_vv),
        ("vvA_old0", "vvA0", "old_bv2_A0", idx_vv),
        ("vvB0", "vvB0", "vvB0", idx_vv), ("vvB2", "vvB2", "vvB2", idx_vv),
        ("vvB0_adv", "vvB0", "vvB0_adv", idx_vv), ("vvB2_adv", "vvB2", "vvB2_adv", idx_vv),
        ("vvB_chuang0", "vvB0", "chuang17_B0", idx_vv), ("vvB_chuang2", "vvB2", "chuang17_B2", idx_vv),
        ("vgA0", "vgA0", "vgA0", idx_vg), ("vgA2", "vgA2", "vgA2", idx_vg),
        ("vgB0", "vgB0", "vgB0", idx_vg), ("vgB2", "vgB2", "vgB2", idx_vg),
    ]:
        c2, dof, _, _ = _cov_and_chi2(stack(mk), th[tk], idxs)
        stats[lab] = {"chi2_24box_mean": round(c2, 2), "dof": int(dof), "chi2_per_dof": round(c2 / dof, 2), "chi2_per_box_approx": round(c2 / 24.0, 2)}

    # Covariance convergence table (M = 16, 20, 24 — strictly > p + 2 = 12 so Hartlap > 0!)
    cov_conv = []
    for M_sub in (16, 20, 24):
        c2a, dof, _, _ = _cov_and_chi2(stack("vvA0")[:M_sub], th["vvA0"], np.arange(4, 14))
        c2b, _, _, _ = _cov_and_chi2(stack("vvB2")[:M_sub], th["vvB2"], np.arange(4, 14))
        s_diag = np.mean(np.std(stack("vvA0")[:M_sub, 4:14], axis=0, ddof=1))
        cov_conv.append({"M_box": M_sub, "mean_1box_std_vvA0": round(float(s_diag), 5), "chi2_vvA0_1box": round(c2a / M_sub, 2), "chi2_vvB2_1box": round(c2b / M_sub, 2)})

    # Exclusion-induced quadrupole quantification & large-scale sign flip
    exp1 = {
        "n_boxes": 24, "total_vol_gpc3_h3": round(24 * 640.0 ** 3 / 1e9, 2),
        "s_centers": S_CENTERS.tolist(),
        "void_stats": {
            "N_A_mean": round(float(np.mean([b["n_A"] for b in boxes])), 1),
            "N_A_theory": round(m.n_eff * 640.0 ** 3, 1),
            "N_B_mean": round(float(np.mean([b["n_B"] for b in boxes])), 1),
            "N_B_theory": round(m.n_eff_s * 640.0 ** 3, 1),
            "sig0_r_mean": round(float(np.mean([b["sig0_r"] for b in boxes])), 4), "sig0_r_lin": round(m.sig0, 4),
            "sig0_s_mean": round(float(np.mean([b["sig0_s"] for b in boxes])), 4), "sig0_s_lin": round(m.sig0_s, 4),
            "sig_v_mean": round(float(np.mean([b["sig_v"] for b in boxes])), 3),
            "sig_v_desjacques": round(m.sigma_v_1d, 3),
            "sig_v_naive_WG": round(float(th["sig_v_naive_WG"]), 3),
            "b_v_lin": round(m.b_v_lin, 3), "b_vs_lin": round(m.b_vs_lin, 3),
            "beta_A": round(m.f / m.b_v_lin, 3), "beta_B": round(m.f / m.b_g, 3),
        },
        "measured_mean": {k: [round(float(x), 5) for x in v] for k, v in means.items()},
        "measured_se": {k: [round(float(x), 5) for x in v] for k, v in ses.items()},
        "theory": {k: [round(float(x), 5) for x in v] for k, v in th.items() if isinstance(v, np.ndarray)},
        "chi2_summary": stats,
        "cov_convergence": cov_conv,
    }

    # --- Exp 3: Fast exact (f, eps_AP) recovery on (s in [25, 80] for vv, [20, 75] for vg) ---
    # Parameterize AP distortion (alpha=1, eps) -> q_perp = 1/(1+eps), q_para = (1+eps)^2!
    # Wait: verify our ap_alphas convention: xi_fid(s_fid) = xi_true(q_perp*s_fid_perp, q_para*s_fid_para)
    # with eps = (q_para/q_perp)^(1/3) - 1 => q_perp = (1+eps)^(-1), q_para = (1+eps)^2!
    print("[Exp 3] Running (f, eps_AP) parameter recovery & mismatched-fiducial AP tests...")
    f_true = cosmo.f(Z_OUT)
    f_grid = np.linspace(0.35, 1.15, 17)
    eps_grid = np.linspace(-0.08, 0.08, 17)

    # Precompute 2D theory templates for (f, eps) on vg_A (fastest & cleanest RSD+AP!) and vv_A!
    # For vg_A and vv_A, ONLY f (scaling v and sigma linearly!) and (q_perp, q_para) change — SUPER FAST!
    idx_vg_fit = np.arange(4, 15)  # s in [20, 75]
    idx_vv_fit = np.arange(5, 16)  # s in [25, 80]
    def make_template_vgA(f_val, eps_val):
        qp = (1.0 + eps_val) ** (-1.0); ql = (1.0 + eps_val) ** 2
        m_tmp = ct.FlatLCDM(**FID_COSMO_CFG)
        mod = ct.UnifiedVoidModel(m_tmp, z=Z_OUT, **FID_FINDER, b_g=1.0)
        # Override growth rate f directly while keeping linear P(k) fixed (standard f*sigma_8 / AP test!)
        scale_f = f_val / f_true
        mod.f = f_val; mod.sigma_v_1d *= scale_f; mod.sigma_m_1d *= scale_f
        mod._v_vm_r_tab = mod._v_vm_r_tab * scale_f
        mod._psi_vm_perp = mod._psi_vm_perp * (scale_f ** 2)
        mod._psi_vm_para = mod._psi_vm_para * (scale_f ** 2)
        x0, x2, _ = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: mod.xi_vg_s_caseA(p * qp, l * ql, y_half=65.0, n_quad=120), n_sub_s=2, n_mu=12)
        return np.concatenate([x0[idx_vg_fit], x2[idx_vg_fit]])

    def make_template_vvA(f_val, eps_val):
        qp = (1.0 + eps_val) ** (-1.0); ql = (1.0 + eps_val) ** 2
        scale_f = f_val / f_true
        # Precompute with fixed Kac-Rice iso table (exact Case A real-space clustering!)
        def fn(p, l):
            # Evaluate streaming at (p*qp, l*ql) with velocities scaled by scale_f
            pp, ll = p * qp, l * ql
            sp_f = np.asarray(pp, dtype=float).ravel(); sl_f = np.asarray(ll, dtype=float).ravel()
            out = np.empty_like(sp_f)
            xi_gl, wi_gl = np.polynomial.legendre.leggauss(120)
            for i in range(sp_f.size):
                pv, lv = sp_f[i], sl_f[i]
                panels = []
                lo_a, hi_a = lv - 65.0, lv + 65.0
                if pv < m.R_ex:
                    y0 = np.sqrt(max(m.R_ex ** 2 - pv ** 2, 0.0))
                    pts = sorted([lo_a, hi_a] + [c for c in (-y0, y0) if lo_a < c < hi_a])
                    for a, b in zip(pts[:-1], pts[1:]):
                        if abs(0.5 * (a + b)) >= y0 - 1e-12:
                            panels.append((a, b))
                else:
                    panels.append((lo_a, hi_a))
                acc = 0.0
                for a, b in panels:
                    half = 0.5 * (b - a); mid = 0.5 * (a + b)
                    rp = mid + half * xi_gl; w = half * wi_gl
                    rr = np.hypot(pv, rp); mur = np.where(rr > 1e-12, rp / rr, 0.0)
                    xr = pred.xi_vv_pk_iso(rr)
                    vr = mur * m.v12_vv_r(rr) * scale_f
                    sg = m.sigma_vv_para(rr, mur) * scale_f
                    G = np.exp(-0.5 * ((lv - rp - vr) / sg) ** 2) / (np.sqrt(2.0 * np.pi) * sg)
                    acc += float(np.sum(w * (1.0 + xr) * G))
                out[i] = acc - 1.0
            return out.reshape(np.shape(pp))
        x0, x2, _ = _bin_avg_multipoles_2d(S_EDGES, fn, n_sub_s=2, n_mu=10)
        return np.concatenate([x0[idx_vv_fit], x2[idx_vv_fit]])

    # Build fine 2D template grids (13x17 for vgA so deps=0.002 matches eps_sigma_24~0.0013!)
    fg_vg = np.linspace(0.54, 0.96, 15)   # df = 0.03
    eg_vg = np.linspace(-0.016, 0.016, 17)  # deps = 0.002
    fg_vv = np.linspace(0.45, 1.15, 15)   # df = 0.05
    eg_vv = np.linspace(-0.06, 0.06, 13)  # deps = 0.01
    al_lo = (qp_lo ** 2 * ql_lo) ** (1.0 / 3.0)
    al_hi = (qp_hi ** 2 * ql_hi) ** (1.0 / 3.0)

    def build_vgA_grid(alpha_fix: float, fg: np.ndarray, eg: np.ndarray):
        T = np.empty((fg.size, eg.size, 2 * idx_vg_fit.size))
        mb = ct.UnifiedVoidModel(cosmo, z=Z_OUT, **FID_FINDER, b_g=1.0)
        for fi, fv in enumerate(fg):
            sf_ = fv / f_true
            mf = ct.UnifiedVoidModel(cosmo, z=Z_OUT, **FID_FINDER, b_g=1.0)
            mf.f = fv; mf.sigma_v_1d = mb.sigma_v_1d * sf_; mf.sigma_m_1d = mb.sigma_m_1d * sf_
            mf._v_vm_r_tab = mb._v_vm_r_tab * sf_
            mf._psi_vm_perp = mb._psi_vm_perp * sf_ ** 2
            mf._psi_vm_para = mb._psi_vm_para * sf_ ** 2
            for ei, ev in enumerate(eg):
                qp = alpha_fix * (1.0 + ev) ** (-1.0); ql = alpha_fix * (1.0 + ev) ** 2
                x0, x2, _ = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: mf.xi_vg_s_caseA(p * qp, l * ql, y_half=65.0, n_quad=120), n_sub_s=2, n_mu=12)
                T[fi, ei] = np.concatenate([x0[idx_vg_fit], x2[idx_vg_fit]])
        return T

    T_vgA = build_vgA_grid(1.0, fg_vg, eg_vg)
    T_vgA_lo = build_vgA_grid(al_lo, fg_vg, eg_vg)
    T_vgA_hi = build_vgA_grid(al_hi, fg_vg, eg_vg)
    T_vgA_on_vv = build_vgA_grid(1.0, fg_vv, eg_vv)
    T_vvA = np.empty((fg_vv.size, eg_vv.size, 2 * idx_vv_fit.size))
    for fi, fv in enumerate(fg_vv):
        for ei, ev in enumerate(eg_vv):
            T_vvA[fi, ei] = make_template_vvA(fv, ev)

    # Fair AP-aware Kaiser baseline grid on vvA (wrong model control WITH AP scaling!)
    def _kaiser_2d(p, l, fv):
        s_val = np.hypot(p, l)
        mu_s = np.where(s_val > 1e-12, l / s_val, 0.0)
        x0, x2, x4 = m.xi_vv_kaiser_multipoles(s_val, b_v=m.b_v_lin, beta_override=fv / m.b_v_lin)
        return x0 + x2 * special.eval_legendre(2, mu_s) + x4 * special.eval_legendre(4, mu_s)

    T_kai = np.empty((fg_vv.size, eg_vv.size, 2 * idx_vv_fit.size))
    for fi, fv in enumerate(fg_vv):
        for ei, ev in enumerate(eg_vv):
            qp = (1.0 + ev) ** (-1.0); ql = (1.0 + ev) ** 2
            x0, x2, _ = _bin_avg_multipoles_2d(S_EDGES, lambda p, l: _kaiser_2d(p * qp, l * ql, fv), n_sub_s=2, n_mu=10)
            T_kai[fi, ei] = np.concatenate([x0[idx_vv_fit], x2[idx_vv_fit]])

    def fit_2d_grid(data_mat: np.ndarray, T_grid: np.ndarray, fg: np.ndarray, eg: np.ndarray, f_t: float, e_t: float, label: str, return_surface: bool = False) -> dict:
        M = data_mat.shape[0]
        p = data_mat.shape[1]
        mean = np.mean(data_mat, axis=0)
        cov1 = np.cov(data_mat, rowvar=False, ddof=1)
        cov1 = 0.5 * (cov1 + cov1.T) + 1e-8 * float(np.median(np.diag(cov1))) * np.eye(p)
        hartlap = (M - p - 2.0) / (M - 1.0)
        icov_m = M * hartlap * np.linalg.inv(cov1)
        chi2 = np.empty((fg.size, eg.size))
        for fi in range(fg.size):
            for ei in range(eg.size):
                d = mean - T_grid[fi, ei]
                chi2[fi, ei] = float(d @ (icov_m @ d))
        from scipy.interpolate import RectBivariateSpline
        sp_c2 = RectBivariateSpline(fg, eg, chi2)
        ff = np.linspace(fg[0], fg[-1], 161)
        ee = np.linspace(eg[0], eg[-1], 161)
        c2_f = sp_c2(ff, ee)
        bi, bj = np.unravel_index(np.argmin(c2_f), c2_f.shape)
        f_best, e_best = float(ff[bi]), float(ee[bj])
        c2_min = float(c2_f[bi, bj])
        L = np.exp(-0.5 * np.maximum(c2_f - c2_min, 0.0))
        pf = np.sum(L, axis=1); pf /= np.sum(pf)
        pe = np.sum(L, axis=0); pe /= np.sum(pe)
        f_std = float(np.sqrt(np.sum(pf * (ff - np.sum(pf * ff)) ** 2)))
        e_std = float(np.sqrt(np.sum(pe * (ee - np.sum(pe * ee)) ** 2)))
        out_d = {
            "label": label, "f_true": round(f_t, 4), "eps_true": round(e_t, 4),
            "f_best": round(f_best, 4), "f_sigma_24": round(f_std, 4), "f_bias_sig24": round((f_best - f_t) / max(f_std, 1e-6), 2),
            "f_bias_sig1box": round((f_best - f_t) / max(f_std * np.sqrt(M), 1e-6), 2),
            "eps_best": round(e_best, 5), "eps_sigma_24": round(e_std, 5), "eps_bias_sig24": round((e_best - e_t) / max(e_std, 1e-6), 2),
            "eps_bias_sig1box": round((e_best - e_t) / max(e_std * np.sqrt(M), 1e-6), 2),
            "chi2_min": round(c2_min, 2), "dof": int(p - 2),
            "at_bound": bool(bi in (0, ff.size - 1) or bj in (0, ee.size - 1)),
        }
        if return_surface:
            out_d["surface"] = {"fg": fg.tolist(), "eg": eg.tolist(), "chi2": np.round(chi2, 3).tolist()}
        return out_d

    # Build data matrices for fiducial + mismatched AP cosmologies (0.25, 0.35)!
    d_vgA_0 = np.hstack([stack("vgA0")[:, idx_vg_fit], stack("vgA2")[:, idx_vg_fit]])
    d_vvA_0 = np.hstack([stack("vvA0")[:, idx_vv_fit], stack("vvA2")[:, idx_vv_fit]])
    d_vgA_lo = np.hstack([np.array([b["ap"]["fid_025"]["vgA0"][idx_vg_fit] for b in boxes]),
                          np.array([b["ap"]["fid_025"]["vgA2"][idx_vg_fit] for b in boxes])])
    d_vgA_hi = np.hstack([np.array([b["ap"]["fid_035"]["vgA0"][idx_vg_fit] for b in boxes]),
                          np.array([b["ap"]["fid_035"]["vgA2"][idx_vg_fit] for b in boxes])])
    sl_vg = np.array([0, 2, 4, 6, 8])  # s=22.5,32.5,42.5,52.5,62.5 (10 params: 0,2)
    sl_vv = np.array([0, 2, 4, 6, 8])  # s=27.5,37.5,47.5,57.5,67.5
    idx_10_vg = np.concatenate([sl_vg, sl_vg + idx_vg_fit.size])
    idx_10_vv = np.concatenate([sl_vv, sl_vv + idx_vv_fit.size])
    # s_min sensitivity on vgA (s>=22.5, s>=32.5, s>=42.5)
    sl_vg_30 = np.array([2, 4, 6, 8])  # p=8
    sl_vg_40 = np.array([4, 6, 8, 10]) # p=8
    idx_8_vg30 = np.concatenate([sl_vg_30, sl_vg_30 + idx_vg_fit.size])
    idx_8_vg40 = np.concatenate([sl_vg_40, sl_vg_40 + idx_vg_fit.size])
    # Joint (p=14: 3 bins of vvA (6) + 4 bins of vgA (8))
    sl_v3 = np.array([0, 3, 6])
    sl_g4 = np.array([0, 2, 4, 6])
    idx_jv = np.concatenate([sl_v3, sl_v3 + idx_vv_fit.size])
    idx_jg = np.concatenate([sl_g4, sl_g4 + idx_vg_fit.size])
    d_joint = np.hstack([d_vvA_0[:, idx_jv], d_vgA_0[:, idx_jg]])
    T_joint = np.concatenate([T_vvA[:, :, idx_jv], T_vgA_on_vv[:, :, idx_jg]], axis=2)
    idx_q_vg = sl_vg + idx_vg_fit.size

    # 1D growth-rate sensitivity of Case B opposite-sign quadrupole vvB2 at fixed eps=0
    fg_b = np.linspace(0.45, 1.05, 7)
    sl_vb = np.array([0, 2, 4, 6, 8])  # s=27.5..67.5 (p=5, Hartlap=0.78!)
    c2_b = []
    vb2_data = stack("vvB2")[:, idx_vv_fit[sl_vb]]
    vb2_mean = np.mean(vb2_data, axis=0)
    vb2_cov = np.cov(vb2_data, rowvar=False, ddof=1)
    vb2_icov = 24.0 * ((24.0 - 5.0 - 2.0) / 23.0) * np.linalg.inv(vb2_cov)
    for fv in fg_b:
        c_tmp = ct.FlatLCDM(**FID_COSMO_CFG)
        mb_ = ct.UnifiedVoidModel(c_tmp, z=Z_OUT, **FID_FINDER, b_g=1.0)
        mb_.f = float(fv); mb_.beta_g = float(fv); mb_._compute_case_b_stats()
        pr_b = kr.KacRiceVoidPredictor(mb_, m_mc=32768, n_mu_k=16, n_k=220, b_each=0.9)
        _, b2_t, _ = _bin_avg_multipoles_2d(
            S_EDGES,
            lambda p, l: np.array([pr_b.xi_vv_pk_s(float(pp), float(ll), eulerian_adv=False) for pp, ll in zip(np.atleast_1d(p), np.atleast_1d(l))]),
            n_sub_s=2, n_mu=8, hard_ex=FID_FINDER["R_ex"],
        )
        d_b = vb2_mean - b2_t[idx_vv_fit[sl_vb]]
        c2_b.append(float(d_b @ (vb2_icov @ d_b)))
    c2_b = np.array(c2_b)
    from scipy.interpolate import CubicSpline
    cs_b = CubicSpline(fg_b, c2_b)
    ff_b = np.linspace(fg_b[0], fg_b[-1], 241)
    cb_f = cs_b(ff_b)
    bi_b = int(np.argmin(cb_f))
    Lb = np.exp(-0.5 * np.maximum(cb_f - cb_f[bi_b], 0.0)); Lb /= np.sum(Lb)
    fb_best = float(ff_b[bi_b]); fb_std = float(np.sqrt(np.sum(Lb * (ff_b - np.sum(Lb * ff_b)) ** 2)))
    vvB2_1d = {
        "label": "vvB2_quad_1D_f_only", "f_true": round(f_true, 4), "f_best": round(fb_best, 4),
        "f_sigma_24": round(fb_std, 4), "f_bias_sig24": round((fb_best - f_true) / max(fb_std, 1e-6), 2),
        "f_bias_sig1box": round((fb_best - f_true) / max(fb_std * np.sqrt(24.0), 1e-6), 2),
        "chi2_min": round(float(cb_f[bi_b]), 2), "dof": 4,
    }

    exp3 = {
        "hartlap_note": "M=24 independent boxes; Hartlap factor (M-p-2)/(M-1) applied to every inverse covariance.",
        "fits": [
            fit_2d_grid(d_vgA_0[:, idx_10_vg], T_vgA[:, :, idx_10_vg], fg_vg, eg_vg, f_true, 0.0, "vgA_0_2_true_cosmo", return_surface=True),
            fit_2d_grid(d_vgA_0[:, idx_8_vg30], T_vgA[:, :, idx_8_vg30], fg_vg, eg_vg, f_true, 0.0, "vgA_0_2_smin32p5"),
            fit_2d_grid(d_vgA_0[:, idx_8_vg40], T_vgA[:, :, idx_8_vg40], fg_vg, eg_vg, f_true, 0.0, "vgA_0_2_smin42p5"),
            fit_2d_grid(d_vgA_0[:, idx_q_vg], T_vgA[:, :, idx_q_vg], fg_vg, eg_vg, f_true, 0.0, "vgA_quad_only_true"),
            fit_2d_grid(d_vvA_0[:, idx_10_vv], T_vvA[:, :, idx_10_vv], fg_vv, eg_vv, f_true, 0.0, "vvA_0_2_true_cosmo"),
            fit_2d_grid(d_joint, T_joint, fg_vv, eg_vv, f_true, 0.0, "joint_vvA_vgA_true"),
            fit_2d_grid(d_vgA_lo[:, idx_10_vg], T_vgA_lo[:, :, idx_10_vg], fg_vg, eg_vg, f_true, eps_true_lo, "vgA_mismatched_OmFid025", return_surface=True),
            fit_2d_grid(d_vgA_hi[:, idx_10_vg], T_vgA_hi[:, :, idx_10_vg], fg_vg, eg_vg, f_true, eps_true_hi, "vgA_mismatched_OmFid035", return_surface=True),
            fit_2d_grid(d_vvA_0[:, idx_10_vv], T_kai[:, :, idx_10_vv], fg_vv, eg_vv, f_true, 0.0, "baseline_naive_Kaiser_vvA"),
        ],
        "vvB2_1d_fit": vvB2_1d,
        "eps_true_fid025": round(float(eps_true_lo), 5),
        "eps_true_fid035": round(float(eps_true_hi), 5),
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 1 & 3] Done in {exp3['runtime_s']:.1f}s")
    return exp1, exp3, th


# ---------------------------------------------------------------------------
# Exp 2: Biased Galaxy Tracers (b_g ~ 1.8) — Chuang+2017 beta_v = f/b_g test
# ---------------------------------------------------------------------------

def run_exp2(cosmo: ct.FlatLCDM) -> dict:
    print("[Exp 2] Biased galaxy tracers (12 PM12 boxes) — Chuang+17 beta_v=f/b_g test...")
    t0 = time.time()
    finder_g = dict(R_G=8.0, delta_th=-0.50, R_ex=18.0)
    bgs, nA, nB = [], [], []
    xA0, xA2, xB0, xB2, xgA0, xgA2, xgB0, xgB2 = [], [], [], [], [], [], [], []
    with ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=_SPAWN_CTX) as ex:
        jobs2 = [(FID_COSMO_CFG, finder_g, 1000 + i, 5000 + i) for i in range(12)]
        res2 = list(ex.map(_worker_exp2, jobs2))
    for bg_m, na, nb, a0, a2, b0, b2, c0, c2, d0, d2 in res2:
        bgs.append(bg_m); nA.append(na); nB.append(nb)
        xA0.append(a0); xA2.append(a2); xB0.append(b0); xB2.append(b2)
        xgA0.append(c0); xgA2.append(c2); xgB0.append(d0); xgB2.append(d2)
    bg_mean = float(np.mean(bgs))
    m_g, _, th_g = _eval_unified_predictions(cosmo, Z_OUT, finder_g, b_g=bg_mean, m_mc=M_MC_PROD)
    idx_fit2 = np.arange(5, 13)  # 8 bins (safe Hartlap for M=12)
    c2_exp2 = {}
    for lab, mat in [("vvA0", xA0), ("vvA2", xA2), ("vvB0", xB0), ("vvB2", xB2), ("vgA0", xgA0), ("vgA2", xgA2), ("vgB0", xgB0), ("vgB2", xgB2)]:
        c2v, dofv, _, _ = _cov_and_chi2(np.array(mat), th_g[lab], idx_fit2)
        c2_exp2[lab] = {"chi2_12box": round(c2v, 2), "dof": int(dofv), "chi2_per_dof": round(c2v / dofv, 2), "chi2_1box": round(c2v / 12.0, 2)}
    out = {
        "n_boxes": 12, "b_g_meas_mean": round(bg_mean, 3), "b_g_meas_std": round(float(np.std(bgs)), 3),
        "finder": finder_g,
        "N_A_mean": round(float(np.mean(nA)), 1), "N_A_theory": round(m_g.n_eff * 640.0 ** 3, 1),
        "N_B_mean": round(float(np.mean(nB)), 1), "N_B_theory": round(m_g.n_eff_s * 640.0 ** 3, 1),
        "b_v_lin": round(m_g.b_v_lin, 3), "b_vs_lin": round(m_g.b_vs_lin, 3),
        "beta_A_theory": round(m_g.f / m_g.b_v_lin, 3), "beta_B_chuang17": round(m_g.f / bg_mean, 3),
        "chi2_summary": c2_exp2,
        "s_centers": S_CENTERS.tolist(),
        "measured_mean": {
            "vvA0": [round(float(x), 5) for x in np.mean(xA0, 0)], "vvA2": [round(float(x), 5) for x in np.mean(xA2, 0)],
            "vvB0": [round(float(x), 5) for x in np.mean(xB0, 0)], "vvB2": [round(float(x), 5) for x in np.mean(xB2, 0)],
            "vgA0": [round(float(x), 5) for x in np.mean(xgA0, 0)], "vgA2": [round(float(x), 5) for x in np.mean(xgA2, 0)],
            "vgB0": [round(float(x), 5) for x in np.mean(xgB0, 0)], "vgB2": [round(float(x), 5) for x in np.mean(xgB2, 0)],
        },
        "measured_se": {
            "vvA0": [round(float(x), 5) for x in np.std(xA0, 0, ddof=1) / np.sqrt(12)],
            "vvA2": [round(float(x), 5) for x in np.std(xA2, 0, ddof=1) / np.sqrt(12)],
            "vvB0": [round(float(x), 5) for x in np.std(xB0, 0, ddof=1) / np.sqrt(12)],
            "vvB2": [round(float(x), 5) for x in np.std(xB2, 0, ddof=1) / np.sqrt(12)],
            "vgA0": [round(float(x), 5) for x in np.std(xgA0, 0, ddof=1) / np.sqrt(12)],
            "vgA2": [round(float(x), 5) for x in np.std(xgA2, 0, ddof=1) / np.sqrt(12)],
            "vgB0": [round(float(x), 5) for x in np.std(xgB0, 0, ddof=1) / np.sqrt(12)],
            "vgB2": [round(float(x), 5) for x in np.std(xgB2, 0, ddof=1) / np.sqrt(12)],
        },
        "theory": {k: [round(float(x), 5) for x in v] for k, v in th_g.items() if isinstance(v, np.ndarray)},
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"[Exp 2] Done in {out['runtime_s']:.1f}s | b_g={bg_mean:.3f}, N_A={out['N_A_mean']}/{out['N_A_theory']}, N_B={out['N_B_mean']}/{out['N_B_theory']}")
    return out


# ---------------------------------------------------------------------------
# Exp 4: Out-of-Sample Cosmologies & Second Void-Finder Setting (zero refit!)
# ---------------------------------------------------------------------------

def run_exp4() -> dict:
    print("[Exp 4] Out-of-sample cosmologies & second finder (12 PM12 boxes each)...")
    t0 = time.time()
    specs = [
        ("Om025_sig070", dict(Om0=0.25, Ob0=0.049, h=0.677, ns=0.967, sigma8=0.70), dict(R_G=8.0, delta_th=-0.35, R_ex=18.0), 3000),
        ("Om035_sig090", dict(Om0=0.35, Ob0=0.049, h=0.677, ns=0.967, sigma8=0.90), dict(R_G=8.0, delta_th=-0.45, R_ex=18.0), 4000),
        ("fid_RG10_Rex22", FID_COSMO_CFG, dict(R_G=10.0, delta_th=-0.35, R_ex=22.0), 1000),
    ]
    out = {}
    for name, ccfg, fcfg, sbase in specs:
        c = ct.FlatLCDM(**ccfg)
        with ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=_SPAWN_CTX) as ex:
            jobs4 = [(ccfg, 128, 640.0, Z_OUT, 12, sbase + i, fcfg, "pm", 25, None) for i in range(12)]
            bxs = list(ex.map(_worker_box, jobs4))
        m, _, th = _eval_unified_predictions(c, Z_OUT, fcfg, b_g=1.0, m_mc=M_MC_PROD)
        idx_fit = np.arange(5, 13)  # 8 bins (safe Hartlap for M=12!)
        summary_c2 = {}
        for k in ("vvA0", "vvA2", "vvB0", "vvB2", "vgA0", "vgA2", "vgB0", "vgB2"):
            mat = np.array([b[k] for b in bxs])
            c2, dof, _, _ = _cov_and_chi2(mat, th[k], idx_fit)
            summary_c2[k] = {"chi2_12box": round(c2, 2), "dof": int(dof), "chi2_per_dof": round(c2 / dof, 2), "chi2_1box": round(c2 / 12.0, 2)}
        out[name] = {
            "cosmo": ccfg, "finder": fcfg, "f_true": round(c.f(Z_OUT), 4),
            "N_A_mean": round(float(np.mean([b["n_A"] for b in bxs])), 1), "N_A_theory": round(m.n_eff * 640.0 ** 3, 1),
            "N_B_mean": round(float(np.mean([b["n_B"] for b in bxs])), 1), "N_B_theory": round(m.n_eff_s * 640.0 ** 3, 1),
            "sig_v_mean": round(float(np.mean([b["sig_v"] for b in bxs])), 3), "sig_v_theory": round(m.sigma_v_1d, 3),
            "chi2_summary": summary_c2,
            "s_centers": S_CENTERS.tolist(),
            "measured_mean": {k: [round(float(x), 5) for x in np.mean([b[k] for b in bxs], 0)] for k in ("vvA0", "vvA2", "vvB0", "vvB2", "vgA0", "vgA2", "vgB0", "vgB2")},
            "measured_se": {k: [round(float(x), 5) for x in np.std([b[k] for b in bxs], 0, ddof=1) / np.sqrt(12)] for k in ("vvA0", "vvA2", "vvB0", "vvB2", "vgA0", "vgA2", "vgB0", "vgB2")},
            "theory": {k: [round(float(x), 5) for x in th[k]] for k in ("vvA0", "vvA2", "vvB0", "vvB2", "vgA0", "vgA2", "vgB0", "vgB2")},
        }
        print(f"  {name}: N_A={out[name]['N_A_mean']}/{out[name]['N_A_theory']} sig_v={out[name]['sig_v_mean']}/{out[name]['sig_v_theory']} vgA2 chi2/dof={summary_c2['vgA2']['chi2_per_dof']} vvB2 chi2/dof={summary_c2['vvB2']['chi2_per_dof']}")
    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def main():
    t_all = time.time()
    cosmo = ct.FlatLCDM(**FID_COSMO_CFG)
    exp0 = run_exp0(cosmo)
    exp1, exp3, _ = run_exp1_and_exp3(cosmo)
    exp2 = run_exp2(cosmo)
    exp4 = run_exp4()
    res = {
        "meta": {"problem_id": "PC-006998", "z_out": Z_OUT, "fid_cosmo": FID_COSMO_CFG, "fid_finder": FID_FINDER, "total_runtime_s": round(time.time() - t_all, 2)},
        "exp0_limits_convergence": exp0,
        "exp1_fiducial_24box": exp1,
        "exp2_biased_tracers": exp2,
        "exp3_parameter_recovery": exp3,
        "exp4_out_of_sample": exp4,
    }
    out_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"ALL DONE in {res['meta']['total_runtime_s']:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
