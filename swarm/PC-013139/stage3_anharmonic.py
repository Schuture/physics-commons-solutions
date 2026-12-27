"""Stage 3: Anharmonic finite-T free-energy barriers via:
1. Umbrella Sampling + exact self-consistent WHAM along:
   (a) linear unstable-mode projection s = (r - r_IS) . v0_sad (exact unit Jacobian ||grad s|| = 1!)
   (b) smooth curvilinear MEP Path CV s(r), z(r) with exact Fixman metric factor <||grad s||>
   with flat-bottom spectator cage wall (zero force inside r_cage) + sensitivity sweeps in
   (r_cage, R_active, k_cage, z_max).
2. Low-T harmonic-limit validation: confirm delta F_anh(T) = Delta F_TST,anh(T) - Delta F_harm(T) -> 0 as T -> 0.
3. Finite-T String Method (active-core mean positions in Voronoi/umbrella windows) comparing
   MFEP at finite T vs T=0 MEP.
4. Bennett-Chandler reactive flux transmission coefficient kappa_BC(T) from saddle umbrella ensemble.

Exact TST formula (CV with Jacobian ||grad s||):
  Gamma_TST(T) = sqrt(T / (2*pi)) * <||grad s||>_{s=s^dag} * exp(-F(s^dag)/T) / int_{s < s^dag} exp(-F(s)/T) ds
  Delta F_TST(T; t_0) = -T * ln(Gamma_TST(T) * t_0)
  delta F_anh(T)      = Delta F_TST(T; t_0) - Delta F_harm(T; t_0)   [strictly independent of t_0!]
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import sys
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL

EXC_DIR = os.path.join(os.environ.get("PC_TMP_DIR", os.path.abspath(os.path.join(_DIR, "..", ".tmp", "PC-013139"))), "excitations")
DATA_DIR = os.path.join(_DIR, "data")


def solve_wham(samples_list, s0_list, ks_list, T, n_bins=80, max_iter=5000, tol=1e-9):
    """Exact self-consistent WHAM for 1D harmonic umbrella biases U_k(s) = 0.5*ks_k*(s-s0_k)^2.
    Returns bin_centers, prob_density P(s) (normalized integral=1), F(s) = -T*ln P(s), ds, overlap_min.
    """
    beta = 1.0 / T
    all_s = np.concatenate(samples_list)
    smin = float(np.min(all_s))
    smax = float(np.max(all_s))
    pad = 1e-6 * max(1.0, smax - smin)
    edges = np.linspace(smin - pad, smax + pad, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    ds = float(edges[1] - edges[0])

    K = len(samples_list)
    counts = np.zeros((K, n_bins), dtype=np.float64)
    Nk = np.zeros(K, dtype=np.float64)
    overlaps = []
    for k, sk in enumerate(samples_list):
        h, _ = np.histogram(sk, bins=edges)
        counts[k] = h
        Nk[k] = len(sk)
    for k in range(K - 1):
        # Histogram overlap coefficient between adjacent windows
        p1 = counts[k] / max(1.0, Nk[k])
        p2 = counts[k + 1] / max(1.0, Nk[k + 1])
        overlaps.append(float(np.sum(np.minimum(p1, p2))))
    hist_tot = np.sum(counts, axis=0)
    valid = hist_tot > 0
    # Bias matrix B[k, b] = beta * 0.5 * ks_k * (centers[b] - s0_k)^2
    s0_arr = np.array(s0_list, dtype=np.float64)[:, None]
    ks_arr = np.array(ks_list, dtype=np.float64)[:, None]
    B = beta * 0.5 * ks_arr * (centers[None, :] - s0_arr) ** 2

    f = np.zeros(K, dtype=np.float64)
    log_ht = np.where(valid, np.log(np.maximum(hist_tot, 1.0)), -np.inf)
    log_Nk = np.log(Nk)
    for _ in range(max_iter):
        # log_denom[b] = logsumexp_k (log(Nk) + f_k - B_{k,b})
        M = (log_Nk + f)[:, None] - B
        mmax = np.max(M, axis=0)
        log_denom = mmax + np.log(np.sum(np.exp(M - mmax[None, :]), axis=0))
        log_p = np.where(valid, log_ht - log_denom, -np.inf)
        # Normalize
        lpmax = np.max(log_p[valid])
        log_Z = lpmax + np.log(np.sum(np.exp(log_p[valid] - lpmax)))
        log_p -= log_Z
        # Update f_k = -logsumexp_b (log_p[b] - B_{k,b})
        W = log_p[None, valid] - B[:, valid]
        wmax = np.max(W, axis=1)
        f_new = -(wmax + np.log(np.sum(np.exp(W - wmax[:, None]), axis=1)))
        f_new -= f_new[0]
        if np.max(np.abs(f_new - f)) < tol:
            f = f_new
            break
        f = f_new
    prob = np.where(valid, np.exp(log_p), 0.0)
    P_dens = prob / ds
    F = np.where(prob > 0, -T * np.log(np.maximum(P_dens, 1e-300)), np.nan)
    return centers, P_dens, F, ds, float(min(overlaps) if overlaps else 1.0), valid


def tst_from_pmf(centers, P_dens, F, ds, T, s_is_hint, s_sad_hint, gsn_at_sad=1.0):
    """Compute exact TST rate and free-energy barrier from 1D PMF.
    Locates the barrier maximum in [0.4*s_sad + 0.6*s_is, 1.35*s_sad - 0.35*s_is]
    using local quadratic smoothing around the peak bin to suppress bin noise.
    """
    span = s_sad_hint - s_is_hint
    lo = s_is_hint + 0.35 * span
    hi = s_sad_hint + 0.35 * span
    if lo > hi:
        lo, hi = hi, lo
    mask_sad = (centers >= lo) & (centers <= hi) & np.isfinite(F)
    if np.sum(mask_sad) < 3:
        return None
    idxs = np.where(mask_sad)[0]
    i_peak_local = int(np.argmax(F[idxs]))
    i_peak = int(idxs[i_peak_local])
    # Quadratic fit on peak +-2 bins if finite
    j0, j1 = max(0, i_peak - 2), min(len(centers), i_peak + 3)
    pts = [j for j in range(j0, j1) if np.isfinite(F[j])]
    if len(pts) >= 3:
        x = centers[pts] - centers[i_peak]
        y = F[pts]
        c = np.polyfit(x, y, 2)
        if c[0] < 0:
            x_star = np.clip(-c[1] / (2.0 * c[0]), x[0], x[-1])
            F_sad = float(np.polyval(c, x_star))
            s_sad = float(centers[i_peak] + x_star)
        else:
            F_sad = float(F[i_peak])
            s_sad = float(centers[i_peak])
    else:
        F_sad = float(F[i_peak])
        s_sad = float(centers[i_peak])

    # Reactant integral: sum P_dens(s)*ds over reactant side s < s_sad (and within reasonable IS window)
    if span >= 0:
        react = (centers < s_sad) & np.isfinite(F)
    else:
        react = (centers > s_sad) & np.isfinite(F)
    if np.sum(react) < 2:
        return None
    F_min_is = float(np.min(F[react]))
    # Compute log(int_{IS} exp(-(F - F_min_is)/T) ds)
    Z_is = float(np.sum(np.exp(-(F[react] - F_min_is) / T)) * ds)
    log_gamma = (
        0.5 * np.log(T / (2.0 * np.pi))
        + np.log(max(gsn_at_sad, 1e-12))
        - (F_sad - F_min_is) / T
        - np.log(max(Z_is, 1e-300))
    )
    return {
        "log_gamma_tst": float(log_gamma),
        "dF_pmf_peak": float(F_sad - F_min_is),
        "s_sad_pmf": float(s_sad),
        "s_is_pmf": float(centers[react][np.argmin(F[react])]),
        "Z_is": float(Z_is),
    }


def load_excitation(tag, exc_idx):
    d = np.load(os.path.join(EXC_DIR, f"{tag}_payloads.npz"))
    meta = d[f"meta_{exc_idx}"]
    return {
        "sigma": d["sigma"], "L": float(d["L"]), "N": int(d["N"]), "T_par": float(d["T"]), "seed": int(d["seed"]),
        "eid": int(meta[0]), "dE_f": float(meta[1]), "dE_b": float(meta[2]),
        "log_nu_eff": float(meta[3]), "lam0_sad": float(meta[4]),
        "n_p": int(meta[5]), "V_pr": float(meta[6]), "delta_max": float(meta[7]),
        "icore": int(meta[8]),
        "r_start": d[f"r_start_{exc_idx}"], "r_sad": d[f"r_sad_{exc_idx}"], "r_end": d[f"r_end_{exc_idx}"],
        "v0": d[f"v0_{exc_idx}"], "imgs": d[f"imgs_{exc_idx}"], "ens": d[f"ens_{exc_idx}"],
    }


def run_umbrella_one(job):
    (tag, exc_idx, T_meas, cv_mode, n_win, n_eq, n_prod, sample_every,
     R_active, r_cage, k_cage, z_max, k_z, ks_scale, run_bc, run_string, dt) = job
    t0 = time.time()
    ex = load_excitation(tag, exc_idx)
    N = ex["N"]
    s = PolyIPL(N=N, rho=0.58, seed=ex["seed"] * 10007 + exc_idx * 131 + int(round(T_meas * 1000)) + cv_mode * 17)
    s.set_sigma(ex["sigma"])
    r_start = ex["r_start"]
    r_sad = ex["r_sad"]
    r_end = ex["r_end"]
    v0 = ex["v0"].copy()
    v0 -= np.mean(v0, axis=0, keepdims=True)
    v0 /= np.linalg.norm(v0)
    # Orient v0 from start toward end
    chord = s.mic(r_sad - r_start)
    chord -= np.mean(chord, axis=0, keepdims=True)
    if np.sum(v0 * chord) < 0:
        v0 = -v0
    cos_v0_chord = float(np.sum(v0 * chord) / max(1e-12, np.linalg.norm(chord)))

    # Build aligned MEP relative to r_start (COM-removed)
    imgs = ex["imgs"]
    M = imgs.shape[0]
    path_disp = np.empty_like(imgs)
    for m in range(M):
        dd = s.mic(imgs[m] - r_start)
        dd -= np.mean(dd, axis=0, keepdims=True)
        path_disp[m] = dd
    # Normalized arc-length xi_m
    seg = np.linalg.norm(np.diff(path_disp, axis=0).reshape(M - 1, -1), axis=1)
    arc = np.concatenate(([0.0], np.cumsum(seg)))
    arc_len = float(arc[-1])
    path_xi = arc / max(1e-12, arc_len)
    # Find saddle image index
    s_sad_lin = float(np.sum(chord * v0))
    m_sad = int(np.argmin(np.linalg.norm((imgs - r_sad).reshape(M, -1), axis=1)))
    if m_sad == 0 or m_sad == M - 1:
        m_sad = int(np.argmax(ex["ens"]))
    xi_sad = float(path_xi[m_sad])

    # Active-core mask: particles within R_active of icore OR moving > 0.08 along MEP
    dr_max_p = np.max(np.linalg.norm(path_disp, axis=2), axis=0)
    d_core = np.linalg.norm(s.mic(r_start - r_start[ex["icore"]]), axis=1)
    active_mask = (d_core < R_active) | (dr_max_p > 0.08)
    spec_mask = (~active_mask).astype(np.int32) if (r_cage > 0 and k_cage > 0) else None

    if cv_mode == 0:
        # Linear projection along v0 (if badly aligned with chord, switch to chord direction!)
        use_dir = v0 if abs(cos_v0_chord) > 0.55 else (chord / max(1e-12, np.linalg.norm(chord)))
        s_sad_hint = float(np.sum(chord * use_dir))
        s_lo = -0.35 * s_sad_hint
        s_hi = 1.25 * s_sad_hint
        s0_list = np.linspace(s_lo, s_hi, n_win)
        ds_win = float(s0_list[1] - s0_list[0])
        # Choose k_s so Gaussian width sqrt(T/k_s) ~ 0.9 * ds_win AND strong enough to hold barrier curvature |lam0|
        k_s_base = max(T_meas / (0.85 * ds_win) ** 2, 1.8 * abs(ex["lam0_sad"]))
        k_s = ks_scale * k_s_base
        ks_list = [k_s] * n_win
        p_weights = None
        alpha_path = 0.0
    else:
        # Active-zone Path CV (weights = 1 on active_mask particles only)
        p_weights = active_mask.astype(np.float64)
        # Spacing d^2 between adjacent images on active_mask
        diffs = np.diff(path_disp, axis=0)
        d2_adj = np.sum((diffs * p_weights[None, :, None]) ** 2, axis=(1, 2))
        mean_d2 = float(np.mean(d2_adj[d2_adj > 0])) if np.any(d2_adj > 0) else 0.01
        alpha_path = 2.3 / max(mean_d2, 1e-4)  # standard Branduardi choice lambda * <d^2> ~ 2.3
        s_lo = 0.0
        s_hi = min(1.0, xi_sad + 0.25 * xi_sad)
        s_sad_hint = xi_sad
        # Ensure adjacent umbrella overlap even for sharp barriers (cap at 36 windows)
        k_s_min_curv = ks_scale * 1.4 * abs(ex["lam0_sad"]) * (arc_len ** 2)
        sig_min = np.sqrt(T_meas / max(k_s_min_curv, 1e-6))
        n_win_need = int(np.ceil((s_hi - s_lo) / max(1e-4, 1.9 * sig_min))) + 1
        n_win_eff = int(np.clip(max(n_win, n_win_need), n_win, 36))
        s0_list = np.linspace(s_lo, s_hi, n_win_eff)
        ds_win = float(s0_list[1] - s0_list[0])
        k_s = ks_scale * max(T_meas / (0.85 * ds_win) ** 2, 1.4 * abs(ex["lam0_sad"]) * (arc_len ** 2))
        ks_list = [k_s] * n_win_eff
        use_dir = None

    # Optional Finite-T String Method before umbrella (only if run_string and cv_mode==1)
    string_rms_shift = float("nan")
    if run_string and cv_mode == 1:
        # 5 iterations of mean-position refinement in n_str=11 windows along path
        p_cur = path_disp.copy()
        n_str = 11
        str_idx = np.linspace(0, M - 1, n_str).astype(int)
        p_str = p_cur[str_idx].copy()
        xi_str = np.linspace(0.0, 1.0, n_str)
        for it in range(4):
            p_new = p_str.copy()
            for j in range(1, n_str - 1):
                s.set_pos(r_start + p_str[j])
                _, _, _, r_avg, _ = s.run_umbrella_md(
                    n_eq // 2, n_prod // 3, sample_every, dt, T_meas, 0.5,
                    mode=1, r_ref=r_start, s0=float(xi_str[j]), k_s=float(k_s),
                    t_hat=None, path_imgs=p_str, path_xi=xi_str, p_weights=p_weights,
                    alpha_path=alpha_path, z_max=z_max, k_z=k_z,
                    spec_mask=spec_mask, r_cage=r_cage, k_cage=k_cage,
                    reset_vel=1, return_r_avg=True
                )
                r_avg -= np.mean(r_avg, axis=0, keepdims=True)
                # Update only active core particles smoothly with conservative mixing
                p_new[j][active_mask] = 0.7 * p_str[j][active_mask] + 0.3 * r_avg[active_mask]
            # Reparametrize by arc length on active particles
            dseg = np.sqrt(np.sum((np.diff(p_new, axis=0) * p_weights[None, :, None]) ** 2, axis=(1, 2)))
            cl = np.concatenate(([0.0], np.cumsum(dseg)))
            cl /= max(1e-12, cl[-1])
            for a_i in range(N):
                for c_i in range(3):
                    p_str[:, a_i, c_i] = np.interp(xi_str, cl, p_new[:, a_i, c_i])
        # Compute RMS shift of finite-T string vs T=0 MEP on active particles
        orig_str = path_disp[str_idx]
        diff_s = (p_str - orig_str) * active_mask[None, :, None]
        string_rms_shift = float(np.sqrt(np.mean(np.sum(diff_s ** 2, axis=(1, 2)))))
        path_disp = p_str
        path_xi = xi_str
        # Recompute alpha_path
        diffs = np.diff(path_disp, axis=0)
        d2_adj = np.sum((diffs * p_weights[None, :, None]) ** 2, axis=(1, 2))
        alpha_path = 2.3 / max(float(np.mean(d2_adj[d2_adj > 0])), 1e-4)

    # Umbrella sampling across windows (split into first/second halves for error bar!)
    s_samples = []
    s_h1, s_h2 = [], []
    gsn_near_sad = []
    cage_hits_list = []
    z_means = []
    saddle_pos_snap = None
    best_sad_dist = 1e9

    for k, s0 in enumerate(s0_list):
        # Start near the closest MEP image to s0
        if cv_mode == 0:
            frac = np.clip(s0 / max(1e-12, s_sad_hint), 0.0, 1.0)
            m_init = int(np.argmin(np.abs(np.sum(path_disp * use_dir[None, :, :], axis=(1, 2)) - s0)))
        else:
            m_init = int(np.argmin(np.abs(path_xi - s0)))
        s.set_pos(r_start + path_disp[m_init])
        os_arr, oz_arr, ou_arr, _, ch = s.run_umbrella_md(
            n_eq, n_prod, sample_every, dt, T_meas, 0.5,
            mode=cv_mode, r_ref=r_start, s0=float(s0), k_s=float(k_s),
            t_hat=use_dir,
            path_imgs=path_disp if cv_mode == 1 else None,
            path_xi=path_xi if cv_mode == 1 else None,
            p_weights=p_weights if cv_mode == 1 else None,
            alpha_path=alpha_path, z_max=z_max, k_z=k_z,
            spec_mask=spec_mask, r_cage=r_cage, k_cage=k_cage,
            reset_vel=1, return_r_avg=False
        )
        s_samples.append(os_arr)
        half = len(os_arr) // 2
        s_h1.append(os_arr[:half])
        s_h2.append(os_arr[half:])
        cage_hits_list.append(ch)
        z_means.append(float(np.mean(oz_arr)))
        if cv_mode == 1 and abs(s0 - s_sad_hint) < ds_win:
            gsn_near_sad.extend(ou_arr.tolist())
        if abs(s0 - s_sad_hint) < best_sad_dist:
            best_sad_dist = abs(s0 - s_sad_hint)
            saddle_pos_snap = s.get_pos()

    gsn_sad = float(np.mean(gsn_near_sad)) if (cv_mode == 1 and gsn_near_sad) else 1.0

    # Solve WHAM (full + split halves for statistical uncertainty!)
    centers, P_dens, F, ds, ov_min, valid = solve_wham(s_samples, s0_list, ks_list, T_meas, n_bins=72)
    tst_full = tst_from_pmf(centers, P_dens, F, ds, T_meas, 0.0, s_sad_hint, gsn_at_sad=gsn_sad)
    c1, P1, F1, ds1, _, _ = solve_wham(s_h1, s0_list, ks_list, T_meas, n_bins=72)
    tst_h1 = tst_from_pmf(c1, P1, F1, ds1, T_meas, 0.0, s_sad_hint, gsn_at_sad=gsn_sad)
    c2, P2, F2, ds2, _, _ = solve_wham(s_h2, s0_list, ks_list, T_meas, n_bins=72)
    tst_h2 = tst_from_pmf(c2, P2, F2, ds2, T_meas, 0.0, s_sad_hint, gsn_at_sad=gsn_sad)

    # Harmonic reference (strictly same units: log_gamma_harm = log_nu_eff - dE_f / T_meas)
    log_gamma_harm = ex["log_nu_eff"] - ex["dE_f"] / T_meas
    if tst_full is not None:
        log_gamma_tst = tst_full["log_gamma_tst"]
        # t_0-INVARIANT anharmonic free-energy correction:
        # delta F_anh = Delta F_TST - Delta F_harm = -T_meas * (log_gamma_tst - log_gamma_harm)
        delta_F_anh = -T_meas * (log_gamma_tst - log_gamma_harm)
        delta_S_anh = log_gamma_tst - log_gamma_harm
        # Split-half SE estimate on delta_F_anh
        if tst_h1 is not None and tst_h2 is not None:
            dF1 = -T_meas * (tst_h1["log_gamma_tst"] - log_gamma_harm)
            dF2 = -T_meas * (tst_h2["log_gamma_tst"] - log_gamma_harm)
            dF_se = 0.5 * abs(dF1 - dF2)
        else:
            dF_se = float("nan")
    else:
        log_gamma_tst = delta_F_anh = delta_S_anh = dF_se = float("nan")

    # Optional Bennett-Chandler transmission coefficient kappa_BC(T)
    kappa_bc = float("nan")
    kappa_se = float("nan")
    if run_bc and saddle_pos_snap is not None and cv_mode == 0:
        # Sample 120 decorrelated saddle configs from the saddle window and shoot unbiased MD
        s_sad_use = tst_full["s_sad_pmf"] if tst_full is not None else s_sad_hint
        n_traj = 120
        n_bc_steps = 400  # 4.0 time units at dt=0.01
        bc_every = 10
        num_t = np.zeros(n_bc_steps // bc_every)
        den = 0.0
        s.set_pos(saddle_pos_snap)
        for tr_i in range(n_traj):
            # Equilibrate briefly at s = s_sad_use to decorrelate saddle sample
            s.run_umbrella_md(150, 50, 50, dt, T_meas, 0.5,
                              mode=0, r_ref=r_start, s0=float(s_sad_use), k_s=float(k_s),
                              t_hat=use_dir, spec_mask=spec_mask, r_cage=r_cage, k_cage=k_cage, reset_vel=0)
            snap = s.get_pos()
            sdot0, s_t = s.run_bc_traj(n_bc_steps, bc_every, dt, T_meas, 0.5, r_start, use_dir)
            if sdot0 > 0:
                den += sdot0
            num_t += sdot0 * (s_t > s_sad_use).astype(np.float64)
            s.set_pos(snap)
        if den > 0:
            k_t = num_t / den
            # Plateau average over t in [1.5, 4.0] (indices 15..40)
            kappa_bc = float(np.mean(k_t[len(k_t) // 3:]))
            kappa_se = float(np.std(k_t[len(k_t) // 3:]))

    wall = time.time() - t0
    return {
        "tag": tag, "N": N, "T_par": ex["T_par"], "T_meas": float(T_meas), "seed": ex["seed"], "eid": ex["eid"],
        "cv_mode": cv_mode, "cos_v0_chord": cos_v0_chord,
        "dE_f": ex["dE_f"], "dE_b": ex["dE_b"], "log_nu_eff": ex["log_nu_eff"],
        "lam0_sad": ex["lam0_sad"], "n_p": ex["n_p"], "V_pr": ex["V_pr"], "delta_max": ex["delta_max"],
        "log_gamma_harm": float(log_gamma_harm),
        "log_gamma_tst": float(log_gamma_tst),
        "delta_F_anh": float(delta_F_anh),
        "delta_S_anh": float(delta_S_anh),
        "dF_se": float(dF_se),
        "dF_pmf_peak": float(tst_full["dF_pmf_peak"]) if tst_full else float("nan"),
        "s_sad_pmf": float(tst_full["s_sad_pmf"]) if tst_full else float("nan"),
        "s_sad_hint": float(s_sad_hint),
        "gsn_sad": float(gsn_sad),
        "ov_min": float(ov_min),
        "cage_hits_mean": float(np.mean(cage_hits_list)),
        "cage_hits_max": float(np.max(cage_hits_list)),
        "z_mean_max": float(np.max(z_means)),
        "n_active": int(np.sum(active_mask)),
        "R_active": R_active, "r_cage": r_cage, "k_cage": k_cage,
        "string_rms_shift": string_rms_shift,
        "kappa_bc": kappa_bc, "kappa_se": kappa_se,
        "wall": wall,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs_json", type=str, default="")
    ap.add_argument("--out", type=str, default="anharmonic.json")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    with open(args.jobs_json) as f:
        jobs = json.load(f)
    print(f"=== Stage 3 Anharmonic US+WHAM: {len(jobs)} jobs (workers={args.workers}) ===", flush=True)
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(run_umbrella_one, jobs):
            results.append(r)
            print(f"  {r['tag']} e={r['eid']} T={r['T_meas']:.2f} cv={r['cv_mode']}: "
                  f"dE={r['dE_f']:.2f} dF_anh={r['delta_F_anh']:+.3f}±{r['dF_se']:.3f} "
                  f"ov={r['ov_min']:.2f} cage={r['cage_hits_mean']:.2f} kBC={r['kappa_bc']:.2f} ({r['wall']:.1f}s)", flush=True)
    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Stage 3 done in {time.time() - t0:.1f}s. Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
