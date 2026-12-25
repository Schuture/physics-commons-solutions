#!/usr/bin/env python3
"""Analysis of elementary activated rearrangement core size vs xi_PTS(T)
for SSV2D (d=2, rho=1.01) and SSV3D (d=3, rho=1.02).

Reads outputs produced by exc_core.cpp:
  <prefix>_events.csv, <prefix>_particles.txt, <prefix>_dipoles.txt, <prefix>_equil.csv
and computes:
  - Falk-Langer D^2_min(r) (with sensitivity to neighbor cutoff & center choice)
  - Dipolar far-field fits (bare r^{-(d-1)}, periodic-box Green's function, empirical dipole)
  - Multiple core-radius definitions (D2_50, D2_80, D2_rms, D2_PR, dr_cross, excess_80, raw PR)
  - Saddle-displacement vs IS-to-IS comparison & pre-split cascade inflation
  - Non-string vs string stratification & thermal-MD vs ASEER cross-check
  - Fixed-E, E_min(T), E_a(T) (parabolic, Arrhenius-below-Tg, gap-shifted) scaling
  - Direct comparison against published SSV2D xi_PTS(T) (arXiv:1805.09035 figureS1c.pdf)
    with configuration-level bootstrap 95% confidence intervals.
"""
import argparse, glob, json, math, os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import curve_fit

# Published SSV2D xi_PTS(T) extracted directly from vector PDF arXiv:1805.09035 figureS1c.pdf
# (Berthier, Charbonneau, Ninarello, Ozawa & Yaida, Nat. Commun. 10, 1508 (2019))
SSV2D_XI_PTS = {
    0.4000: {"xi_fit": 1.3476, "xi_th": 1.5020, "xi_peak": 1.7307},
    0.2000: {"xi_fit": 1.9186, "xi_th": 1.9330, "xi_peak": 2.1177},
    0.1400: {"xi_fit": 2.1346, "xi_th": 2.2020, "xi_peak": 2.4244},
    0.1010: {"xi_fit": 2.7341, "xi_th": 2.6910, "xi_peak": 2.9607},
    0.0700: {"xi_fit": 3.5421, "xi_th": 3.3210, "xi_peak": 3.4750},
    0.0500: {"xi_fit": 4.4890, "xi_th": 4.1170, "xi_peak": 4.2901},
    0.0390: {"xi_fit": 5.4819, "xi_th": 5.0320, "xi_peak": 5.2358},
    0.0350: {"xi_fit": 6.0705, "xi_th": 5.6210, "xi_peak": 5.7370},
    0.0330: {"xi_fit": 6.2276, "xi_th": 5.7620, "xi_peak": 5.9216},
    0.0315: {"xi_fit": 6.5058, "xi_th": 6.0730, "xi_peak": 6.3220},
    0.0280: {"xi_fit": 6.9142, "xi_th": 6.4790, "xi_peak": 6.6530},
}

def ssv2d_ea_parabolic(T):
    # Ozawa et al. JCP 2019 (arXiv:1905.08179) Table I: log10(tau_o)=2.40, T_o=1.006, C=0.25
    # Berthier et al. Nat. Commun. 2019 (arXiv:1805.09035): tau_0(T_onset=0.25)=2592 MC steps
    ln_ratio = 0.25 * (1.006 / T - 1.0) ** 2 + math.log(10.0 ** 2.40 / 2592.0)
    return max(0.0, T * ln_ratio)

def ssv2d_ea_arrh_tg(T):
    # Below T_g=0.082, Arrhenius lower bound at tau(T_g)/tau_0 = 10^12 -> E_a = 0.082 * 12*ln(10) = 2.266
    if T <= 0.082:
        return 0.082 * 12.0 * math.log(10.0)
    return ssv2d_ea_parabolic(T)

def ssv3d_ea_parabolic(T):
    # Ozawa et al. JCP 2019 Table I: log10(tau_o)=3.02, T_o=0.266, C=3.15, T_K=0.0386
    return max(0.0, T * 3.15 * (0.266 / T - 1.0) ** 2)

def ssv3d_sconf(T):
    dt = T - 0.0386
    return (1.495 * dt - 1.92 * dt * dt) / T if dt > 0 else np.nan

def min_img(d, L):
    return d - L * np.round(d / L)

def load_particle_blocks(path, dim, header_tag="#EVENT"):
    blocks = []
    if not os.path.exists(path):
        return blocks
    expected_cols = 1 + 2 * dim if header_tag == "#DIPOLE" else 1 + 3 * dim
    with open(path, "r") as f:
        cur_meta = None
        cur_rows = []
        cur_N = None
        for line in f:
            if line.startswith(header_tag):
                if cur_meta is not None and cur_N is not None and len(cur_rows) == cur_N:
                    blocks.append((cur_meta, np.asarray(cur_rows, dtype=np.float64)))
                cur_meta = line.strip().split()
                cur_N = int(cur_meta[5]) if header_tag == "#DIPOLE" else int(cur_meta[4])
                cur_rows = []
            elif cur_meta is not None and line.strip():
                parts = line.split()
                if len(parts) == expected_cols:
                    cur_rows.append([float(x) for x in parts])
        if cur_meta is not None and cur_N is not None and len(cur_rows) == cur_N:
            blocks.append((cur_meta, np.asarray(cur_rows, dtype=np.float64)))
    return blocks

def compute_d2min(r0, dr, L, rcut=1.5):
    """Exact Falk-Langer D^2_min for every particle i using neighbors within rcut."""
    N, dim = r0.shape
    tree = cKDTree(np.mod(r0, L), boxsize=L)
    pairs = tree.query_pairs(rcut, output_type="ndarray")
    adj = [[] for _ in range(N)]
    if len(pairs) > 0:
        for i, j in pairs:
            adj[i].append(j)
            adj[j].append(i)
    r1 = r0 + dr
    d2 = np.zeros(N, dtype=np.float64)
    for i in range(N):
        nb = adj[i]
        if len(nb) < dim + 1:
            continue
        nb = np.asarray(nb, dtype=np.int64)
        dx0 = min_img(r0[nb] - r0[i], L)          # (m, d)
        dx1 = min_img(r1[nb] - r1[i], L)          # (m, d)
        # Solve min_J || dx1 - dx0 @ J.T ||^2 => X = dx0.T @ dx0, Y = dx1.T @ dx0, J = Y @ inv(X)
        X = dx0.T @ dx0
        Y = dx1.T @ dx0
        det = np.linalg.det(X)
        if abs(det) < 1e-12:
            d2[i] = float(np.mean(np.sum((dx1 - dx0) ** 2, axis=1)))
            continue
        J = Y @ np.linalg.inv(X)
        resid = dx1 - (dx0 @ J.T)
        d2[i] = float(np.mean(np.sum(resid ** 2, axis=1)))
    return d2

def periodic_dipole_profile(L, dim, r_vals, grid=128):
    """Isotropic periodic-box Eshelby force-dipole Green's function magnitude |u(r)| (normalized at r=1).
    Evaluated numerically in Fourier space for a unit force dipole along x_0 at origin.
    """
    # Use Poisson ratio nu = 0.35 (typical soft-sphere glass; insensitive for radial exponent)
    # In k-space, G_ij(k) = (1/k^2)[delta_ij - c * k_i k_j / k^2], c = 1/(2(1-nu)).
    # Dipole tensor P_jl = delta_j0 delta_l0 => u_i(k) ~ i k_0 G_i0(k).
    nu = 0.35
    c_nu = 1.0 / (2.0 * (1.0 - nu))
    if dim == 2:
        g = min(grid, 128)
        k1 = 2.0 * np.pi * np.fft.fftfreq(g, d=L / g)
        kx, ky = np.meshgrid(k1, k1, indexing="ij")
        k2 = kx * kx + ky * ky
        k2_s = np.where(k2 == 0, 1.0, k2)
        ux_k = 1j * kx * (1.0 - c_nu * kx * kx / k2_s) / k2_s
        uy_k = 1j * kx * (-c_nu * kx * ky / k2_s) / k2_s
        ux_k[0, 0] = 0.0; uy_k[0, 0] = 0.0
        # Mild Gaussian regularization at grid spacing to avoid Nyquist ringing
        sig = 0.4 * (L / g)
        filt = np.exp(-0.5 * sig * sig * k2)
        ux = np.fft.ifft2(ux_k * filt).real
        uy = np.fft.ifft2(uy_k * filt).real
        umag = np.sqrt(ux * ux + uy * uy)
        xs = np.fft.fftfreq(g, d=1.0 / g) * (L / g)
        xx, yy = np.meshgrid(xs, xs, indexing="ij")
        rr = np.sqrt(xx * xx + yy * yy)
    else:
        g = 48
        k1 = 2.0 * np.pi * np.fft.fftfreq(g, d=L / g)
        kx, ky, kz = np.meshgrid(k1, k1, k1, indexing="ij")
        k2 = kx * kx + ky * ky + kz * kz
        k2_s = np.where(k2 == 0, 1.0, k2)
        ux_k = 1j * kx * (1.0 - c_nu * kx * kx / k2_s) / k2_s
        uy_k = 1j * kx * (-c_nu * kx * ky / k2_s) / k2_s
        uz_k = 1j * kx * (-c_nu * kx * kz / k2_s) / k2_s
        ux_k[0,0,0] = 0; uy_k[0,0,0] = 0; uz_k[0,0,0] = 0
        sig = 0.5 * (L / g)
        filt = np.exp(-0.5 * sig * sig * k2)
        ux = np.fft.ifftn(ux_k * filt).real
        uy = np.fft.ifftn(uy_k * filt).real
        uz = np.fft.ifftn(uz_k * filt).real
        umag = np.sqrt(ux * ux + uy * uy + uz * uz)
        xs = np.fft.fftfreq(g, d=1.0 / g) * (L / g)
        xx, yy, zz = np.meshgrid(xs, xs, xs, indexing="ij")
        rr = np.sqrt(xx * xx + yy * yy + zz * zz)
    # Angularly average |u(r)| in radial shells
    rb = np.linspace(0.0, 0.5 * L, 60)
    rc = 0.5 * (rb[:-1] + rb[1:])
    prof = np.zeros_like(rc)
    rflat = rr.ravel(); uflat = umag.ravel()
    idx = np.digitize(rflat, rb) - 1
    for b in range(len(rc)):
        m = (idx == b)
        if np.any(m):
            prof[b] = float(np.median(uflat[m]))
    valid = (prof > 0) & (rc > 0.8)
    # Interpolate in log-log where positive
    out = np.interp(r_vals, rc[valid], prof[valid], left=prof[valid][0], right=prof[valid][-1])
    # Normalize to 1 at r = 2.5
    norm_ref = np.interp(2.5, rc[valid], prof[valid])
    return out / max(norm_ref, 1e-30)

def event_core_metrics(r0, dr, L, rho, dim, d2, center_mode="d2max", rcut_rmax_frac=0.38, g_dip_cache=None):
    """Compute multiple independent core-radius metrics for a single displacement field dr."""
    N = r0.shape[0]
    dr2 = np.sum(dr ** 2, axis=1)
    drmag = np.sqrt(dr2)
    omega_d = math.pi if dim == 2 else (4.0 * math.pi / 3.0)

    if center_mode == "d2max":
        ic = int(np.argmax(d2))
        rc0 = r0[ic]
    elif center_mode == "drmax":
        ic = int(np.argmax(drmag))
        rc0 = r0[ic]
    else: # dr4-weighted circular mean around argmax
        ic = int(np.argmax(drmag))
        dv = min_img(r0 - r0[ic], L)
        w = dr2 ** 2
        wsum = float(np.sum(w))
        rc0 = r0[ic] + (np.sum(dv * w[:, None], axis=0) / wsum if wsum > 0 else 0.0)

    rr = np.linalg.norm(min_img(r0 - rc0, L), axis=1)

    # Outer floor subtraction for D^2_min (tiny non-affine far-field elastic noise)
    m_bg = (rr >= 0.35 * L) & (rr <= 0.49 * L)
    d2_floor = float(np.median(d2[m_bg])) if np.sum(m_bg) >= 10 else 0.0
    d2_ex = np.maximum(0.0, d2 - d2_floor)

    # Cutoff for moment sums (prevents periodic boundary distortion)
    rmax_cut = rcut_rmax_frac * L
    m_cut = rr <= rmax_cut
    order = np.argsort(rr[m_cut])
    rs = rr[m_cut][order]
    ds = d2_ex[m_cut][order]
    dsum = float(np.sum(ds))
    if dsum > 0:
        csum = np.cumsum(ds) / dsum
        r_d2_50 = float(rs[min(np.searchsorted(csum, 0.50), len(rs) - 1)])
        r_d2_80 = float(rs[min(np.searchsorted(csum, 0.80), len(rs) - 1)])
        r_d2_90 = float(rs[min(np.searchsorted(csum, 0.90), len(rs) - 1)])
        r_d2_rms = float(math.sqrt(np.sum(rs * rs * ds) / dsum))
    else:
        r_d2_50 = r_d2_80 = r_d2_90 = r_d2_rms = np.nan

    # Also raw D2 without floor subtraction
    dsum_raw = float(np.sum(d2[m_cut]))
    r_d2_raw_rms = float(math.sqrt(np.sum((rr[m_cut] ** 2) * d2[m_cut]) / dsum_raw)) if dsum_raw > 0 else np.nan

    # Participation-ratio volume & radius for both D2_min and raw |dr|
    d2_4 = float(np.sum(d2_ex ** 2))
    V_d2 = (float(np.sum(d2_ex)) ** 2 / d2_4) if d2_4 > 0 else np.nan
    r_d2_pr = (V_d2 / (rho * omega_d)) ** (1.0 / dim) if (np.isfinite(V_d2) and V_d2 > 0) else np.nan

    dr_4 = float(np.sum(dr2 ** 2))
    V_pr = (float(np.sum(dr2)) ** 2 / dr_4) if dr_4 > 0 else np.nan
    r_pr = (V_pr / (rho * omega_d)) ** (1.0 / dim) if (np.isfinite(V_pr) and V_pr > 0) else np.nan

    # Dipolar far-field fit in outer annulus r in [max(3.5, 0.16*L), 0.43*L]
    # Fit both bare A * r^{-(d-1)} and periodic-box Green's function A_p * g_dip(r)
    r_fit_lo = max(3.0, 0.16 * L) if dim == 2 else max(2.5, 0.22 * L)
    r_fit_hi = 0.43 * L
    m_fit = (rr >= r_fit_lo) & (rr <= r_fit_hi) & (drmag > 0)
    if np.sum(m_fit) >= 15:
        gf_bare = rr[m_fit] ** (-(dim - 1))
        # Log-median ratio is ultra-robust against localized secondary soft spots in the far field!
        A_bare = float(np.median(drmag[m_fit] / gf_bare))
        if g_dip_cache is not None:
            gf_per = np.interp(rr[m_fit], g_dip_cache[0], g_dip_cache[1])
            A_per = float(np.median(drmag[m_fit] / np.maximum(gf_per, 1e-12)))
            ff_sq = (A_per * np.interp(rr, g_dip_cache[0], g_dip_cache[1])) ** 2
        else:
            A_per = A_bare
            ff_sq = (A_bare * (np.maximum(rr, 0.5) ** (-(dim - 1)))) ** 2

        # Radial profile of |dr(r)| / (A_bare * r^{-(d-1)}) -> find crossover where ratio drops below 1.5 and 2.0
        rb = np.arange(0.5, 0.45 * L, 0.5)
        rc_b = 0.5 * (rb[:-1] + rb[1:])
        ratio_prof = np.full(len(rc_b), np.nan)
        for bi in range(len(rc_b)):
            mb = (rr >= rb[bi]) & (rr < rb[bi + 1])
            if np.sum(mb) >= 3:
                denom = A_per * (np.interp(rc_b[bi], g_dip_cache[0], g_dip_cache[1]) if g_dip_cache is not None else rc_b[bi] ** (-(dim - 1)))
                if denom > 1e-15:
                    ratio_prof[bi] = float(np.median(drmag[mb])) / denom
        def first_below(thr):
            for bi in range(len(rc_b)):
                if rc_b[bi] >= 0.75 and np.isfinite(ratio_prof[bi]) and ratio_prof[bi] < thr:
                    return float(rc_b[bi])
            return np.nan
        r_cross_1p5 = first_below(1.5)
        r_cross_2p0 = first_below(2.0)

        # Core excess squared displacement = max(0, |dr_i|^2 - ff_sq)
        ex_sq = np.maximum(0.0, dr2 - ff_sq)
        es = ex_sq[m_cut][order]
        esum = float(np.sum(es))
        if esum > 0:
            ec = np.cumsum(es) / esum
            r_ex_50 = float(rs[min(np.searchsorted(ec, 0.50), len(rs) - 1)])
            r_ex_80 = float(rs[min(np.searchsorted(ec, 0.80), len(rs) - 1)])
            r_ex_rms = float(math.sqrt(np.sum(rs * rs * es) / esum))
        else:
            r_ex_50 = r_ex_80 = r_ex_rms = np.nan
    else:
        A_bare = A_per = r_cross_1p5 = r_cross_2p0 = r_ex_50 = r_ex_80 = r_ex_rms = np.nan

    return {
        "r_d2_50": r_d2_50, "r_d2_80": r_d2_80, "r_d2_90": r_d2_90,
        "r_d2_rms": r_d2_rms, "r_d2_raw_rms": r_d2_raw_rms,
        "r_d2_pr": r_d2_pr, "V_d2": V_d2,
        "r_pr": r_pr, "V_pr": V_pr,
        "A_ff_bare": A_bare, "A_ff_per": A_per,
        "r_cross_1p5": r_cross_1p5, "r_cross_2p0": r_cross_2p0,
        "r_ex_50": r_ex_50, "r_ex_80": r_ex_80, "r_ex_rms": r_ex_rms,
        "d2_floor": d2_floor, "d2_max": float(np.max(d2)),
        "d2_tot": float(np.sum(d2_ex)),
    }

def process_run_prefix(prefix, dim, rho, rcut_fl=1.5):
    ev_path = prefix + "_events.csv"
    pt_path = prefix + "_particles.txt"
    dp_path = prefix + "_dipoles.txt"
    eq_path = prefix + "_equil.csv"
    df_ev = pd.read_csv(ev_path)
    df_eq = pd.read_csv(eq_path)
    T = float(df_eq["T"].iloc[0])
    N = int(df_eq["N"].iloc[0])
    L = float(df_eq["L"].iloc[0])

    # Precompute periodic dipole Green's function for this box size L
    r_grid = np.linspace(0.4, 0.5 * L, 200)
    g_dip = periodic_dipole_profile(L, dim, r_grid)
    g_cache = (r_grid, g_dip)

    # Analyze empirical dipole response baseline (|u_dip(r)| and D^2_min,dip(r))
    dip_blocks = load_particle_blocks(dp_path, dim, "#DIPOLE")
    dip_rb = np.arange(0.5, 0.5 * L, 0.5)
    dip_rc = 0.5 * (dip_rb[:-1] + dip_rb[1:])
    dip_umag = [[] for _ in range(len(dip_rc))]
    dip_d2 = [[] for _ in range(len(dip_rc))]
    dip_metrics = []
    for meta, arr in dip_blocks:
        # columns: sigma, r0 (d), du/f0 (d)
        pa, pb = int(meta[3]), int(meta[4])
        r0 = arr[:, 1:1 + dim]
        du = arr[:, 1 + dim:1 + 2 * dim]
        # Dipole midpoint
        rc_mid = r0[pa] + 0.5 * min_img(r0[pb] - r0[pa], L)
        rr = np.linalg.norm(min_img(r0 - rc_mid, L), axis=1)
        um = np.linalg.norm(du, axis=1)
        d2d = compute_d2min(r0, du, L, rcut=rcut_fl)
        dip_metrics.append(event_core_metrics(r0, du, L, rho, dim, d2d, center_mode="drmax", g_dip_cache=g_cache))
        idx = np.digitize(rr, dip_rb) - 1
        for bi in range(len(dip_rc)):
            m = (idx == bi)
            if np.any(m):
                dip_umag[bi].extend(um[m].tolist())
                dip_d2[bi].extend(d2d[m].tolist())
    dip_profile = {
        "r": dip_rc.tolist(),
        "u_med": [float(np.median(v)) if v else np.nan for v in dip_umag],
        "d2_med": [float(np.median(v)) if v else np.nan for v in dip_d2],
        "r_d2_50_med": float(np.nanmedian([m["r_d2_50"] for m in dip_metrics])) if dip_metrics else np.nan,
        "r_d2_80_med": float(np.nanmedian([m["r_d2_80"] for m in dip_metrics])) if dip_metrics else np.nan,
        "r_d2_rms_med": float(np.nanmedian([m["r_d2_rms"] for m in dip_metrics])) if dip_metrics else np.nan,
        "r_pr_med": float(np.nanmedian([m["r_pr"] for m in dip_metrics])) if dip_metrics else np.nan,
        "r_cross_1p5_med": float(np.nanmedian([m["r_cross_1p5"] for m in dip_metrics])) if dip_metrics else np.nan,
    }

    # Measure far-field power-law slope of |u_dip(r)|
    valid_dp = [(r, u) for r, u in zip(dip_profile["r"], dip_profile["u_med"]) if np.isfinite(u) and u > 0 and max(2.5, 0.14*L) <= r <= 0.36*L]
    if len(valid_dp) >= 4:
        lr = np.log([x[0] for x in valid_dp]); lu = np.log([x[1] for x in valid_dp])
        dip_profile["far_field_slope"] = float(np.polyfit(lr, lu, 1)[0])
    else:
        dip_profile["far_field_slope"] = np.nan

    # Analyze dumped particle fields for events
    ev_map = df_ev.set_index("ev_id").to_dict(orient="index")
    pt_blocks = load_particle_blocks(pt_path, dim, "#EVENT")
    field_rows = []
    # Also store averaged normalized radial profiles in energy bands
    rad_rb = np.arange(0.0, 0.45 * L + 0.5, 0.5)
    rad_rc = 0.5 * (rad_rb[:-1] + rad_rb[1:])
    ev_profiles = []

    for meta, arr in pt_blocks:
        ev_id = int(meta[1])
        if ev_id not in ev_map:
            continue
        er = ev_map[ev_id]
        r0 = arr[:, 1:1 + dim]
        dr_is = arr[:, 1 + dim:1 + 2 * dim]
        dr_sad = arr[:, 1 + 2 * dim:1 + 3 * dim]

        d2_is = compute_d2min(r0, dr_is, L, rcut=rcut_fl)
        d2_sad = compute_d2min(r0, dr_sad, L, rcut=rcut_fl)

        m_is = event_core_metrics(r0, dr_is, L, rho, dim, d2_is, center_mode="d2max", g_dip_cache=g_cache)
        m_is_drmax = event_core_metrics(r0, dr_is, L, rho, dim, d2_is, center_mode="drmax", g_dip_cache=g_cache)
        m_sad = event_core_metrics(r0, dr_sad, L, rho, dim, d2_sad, center_mode="d2max", g_dip_cache=g_cache)

        # Store radial profile centered at d2max
        ic = int(np.argmax(d2_is))
        rr = np.linalg.norm(min_img(r0 - r0[ic], L), axis=1)
        drm = np.linalg.norm(dr_is, axis=1)
        idx = np.digitize(rr, rad_rb) - 1
        u_prof = np.array([float(np.median(drm[idx == b])) if np.any(idx == b) else np.nan for b in range(len(rad_rc))])
        d2_prof = np.array([float(np.median(d2_is[idx == b])) if np.any(idx == b) else np.nan for b in range(len(rad_rc))])
        ev_profiles.append((er["E_bar_f"], er["single_peak"], er["n_string"], er["source"], u_prof, d2_prof))

        row = {
            "ev_id": ev_id, "cfg_id": int(er["cfg_id"]),
            "cfg_uid": f"{os.path.basename(prefix)}_c{int(er['cfg_id'])}",
            "prefix_tag": os.path.basename(prefix),
            "T": T, "N": N, "L": L,
            "source": er["source"], "E_bar_f": float(er["E_bar_f"]), "E_bar_b": float(er["E_bar_b"]),
            "dE_IS": float(er["dE_IS"]), "neb_conv": int(er["neb_conv"]),
            "single_peak": int(er["single_peak"]), "saddle_ver": int(er["saddle_ver"]),
            "n_splits": int(er["n_splits"]), "n_string": int(er["n_string"]),
            "dr_norm2": float(er["dr_norm2"]), "dr_max": float(er["dr_max"]), "V_pr_all": float(er["V_pr"]),
            "dr_sad_norm2": float(er["dr_sad_norm2"]), "dr_sad_max": float(er["dr_sad_max"]),
            "pre_norm2": float(er["pre_norm2"]), "pre_V_pr": float(er["pre_V_pr"]),
            "spring_comp": float(er["spring_comp"]),
        }
        for k, v in m_is.items():
            row[k] = v
        row["r_d2_50_drmax"] = m_is_drmax["r_d2_50"]
        row["r_d2_80_drmax"] = m_is_drmax["r_d2_80"]
        row["r_d2_rms_drmax"] = m_is_drmax["r_d2_rms"]
        row["sad_r_d2_50"] = m_sad["r_d2_50"]
        row["sad_r_d2_80"] = m_sad["r_d2_80"]
        row["sad_r_d2_rms"] = m_sad["r_d2_rms"]
        row["sad_r_d2_pr"] = m_sad["r_d2_pr"]
        row["sad_r_pr"] = m_sad["r_pr"]
        row["sad_r_cross_1p5"] = m_sad["r_cross_1p5"]
        field_rows.append(row)

    df_fields = pd.DataFrame(field_rows)
    return df_eq, df_ev, df_fields, dip_profile, (rad_rc, ev_profiles)

def bootstrap_median_ci(vals, cfg_ids, n_boot=500, seed=0):
    """Cluster-bootstrap by configuration id so intra-config correlation is respected."""
    vals = np.asarray(vals, dtype=np.float64)
    cfg_ids = np.asarray(cfg_ids)
    m = np.isfinite(vals)
    vals, cfg_ids = vals[m], cfg_ids[m]
    if len(vals) == 0:
        return (np.nan, np.nan, np.nan, 0)
    uniq = np.unique(cfg_ids)
    med = float(np.median(vals))
    if len(uniq) < 2:
        return (med, np.nan, np.nan, int(len(vals)))
    groups = [vals[cfg_ids == c] for c in uniq]
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        pick = rng.integers(0, len(groups), size=len(groups))
        sample = np.concatenate([groups[i] for i in pick])
        boots[b] = np.median(sample)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return (med, float(lo), float(hi), int(len(vals)))

def summarize_slice(df, metric_cols):
    out = {}
    cid_col = "cfg_uid" if "cfg_uid" in df.columns else "cfg_id"
    for c in metric_cols:
        med, lo, hi, n = bootstrap_median_ci(df[c].values, df[cid_col].values)
        out[c] = {"med": med, "ci_lo": lo, "ci_hi": hi, "n": n}
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dim", type=int, required=True)
    ap.add_argument("--rho", type=float, required=True)
    ap.add_argument("--prefixes", nargs="+", required=True)
    ap.add_argument("--rcut_fl", type=float, default=1.5)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--out_csv", required=True)
    args = ap.parse_args()

    all_eq, all_ev, all_fd = [], [], []
    dip_summary = {}
    rad_summary = {}
    for pref in args.prefixes:
        if not os.path.exists(pref + "_events.csv"):
            print(f"Skipping missing {pref}")
            continue
        df_eq, df_ev, df_fd, dip_prof, (rad_rc, ev_profs) = process_run_prefix(pref, args.dim, args.rho, args.rcut_fl)
        T = float(df_eq["T"].iloc[0]); N = int(df_eq["N"].iloc[0])
        key = f"N{N}_T{T:.4f}"
        all_eq.append(df_eq)
        df_ev = df_ev.copy(); df_ev["T"] = T; df_ev["N"] = N
        df_ev["cfg_uid"] = [f"{os.path.basename(pref)}_c{int(c)}" for c in df_ev["cfg_id"]]
        df_ev["prefix_tag"] = os.path.basename(pref)
        all_ev.append(df_ev)
        all_fd.append(df_fd)
        if dip_blocks:
            dip_summary[key] = dip_prof
        # Average normalized radial profiles for elementary non-string events in E_bar_f in [1.0, 2.5] and overall
        elem_ns = [p for p in ev_profs if p[1] == 1 and p[2] == 0 and p[3] == "aseer"]
        if elem_ns:
            u_arr = np.array([p[4] for p in elem_ns])
            d2_arr = np.array([p[5] for p in elem_ns])
            # Normalize each event by its r=0 value (max along first 3 bins)
            u_norm = u_arr / np.maximum(np.nanmax(u_arr[:, :3], axis=1, keepdims=True), 1e-12)
            d2_norm = d2_arr / np.maximum(np.nanmax(d2_arr[:, :3], axis=1, keepdims=True), 1e-12)
            rad_summary[key] = {
                "r": rad_rc.tolist(),
                "n_ev": len(elem_ns),
                "u_norm_med": [float(np.nanmedian(u_norm[:, j])) if np.any(np.isfinite(u_norm[:, j])) else np.nan for j in range(len(rad_rc))],
                "d2_norm_med": [float(np.nanmedian(d2_norm[:, j])) if np.any(np.isfinite(d2_norm[:, j])) else np.nan for j in range(len(rad_rc))],
            }
        print(f"Processed {key}: eq_cfgs={len(df_eq)}, events={len(df_ev)}, fields={len(df_fd)}, dip_slope={dip_prof['far_field_slope']:.3f}")

    eq_df = pd.concat(all_eq, ignore_index=True)
    ev_df = pd.concat(all_ev, ignore_index=True)
    fd_df = pd.concat(all_fd, ignore_index=True)
    fd_df.to_csv(args.out_csv, index=False)

    metrics = [
        "r_d2_50", "r_d2_80", "r_d2_rms", "r_d2_pr", "r_pr",
        "r_cross_1p5", "r_cross_2p0", "r_ex_80", "r_ex_rms",
        "r_d2_50_drmax", "r_d2_80_drmax", "r_d2_rms_drmax",
        "sad_r_d2_50", "sad_r_d2_80", "sad_r_d2_rms", "sad_r_d2_pr", "sad_r_pr", "sad_r_cross_1p5",
    ]

    summary = {"dim": args.dim, "rho": args.rho, "rcut_fl": args.rcut_fl, "groups": {}, "dipoles": dip_summary, "radial_profiles": rad_summary}

    for (N, T), g_fd in fd_df.groupby(["N", "T"]):
        g_ev = ev_df[(ev_df["N"] == N) & (ev_df["T"] == T)]
        g_eq = eq_df[(eq_df["N"] == N) & (eq_df["T"] == T)]
        # Elementary ASEER events (single peak, saddle verified preferred but check both)
        e_aseer = g_fd[(g_fd["source"] == "aseer") & (g_fd["single_peak"] == 1) & (g_fd["E_bar_f"] > 1e-4)]
        e_ns = e_aseer[e_aseer["n_string"] == 0]
        e_str = e_aseer[e_aseer["n_string"] > 0]
        e_ver = e_ns[e_ns["saddle_ver"] == 1]
        e_th = g_fd[(g_fd["source"] == "thermal_md") & (g_fd["single_peak"] == 1) & (g_fd["E_bar_f"] > 1e-4)]

        # Energy stats from ALL events in ev_df (unbiased catalog!)
        ev_elem = g_ev[(g_ev["source"] == "aseer") & (g_ev["single_peak"] == 1) & (g_ev["E_bar_f"] > 1e-4)]
        ev_ns = ev_elem[ev_elem["n_string"] == 0]
        # Per-config minimum barrier E_min
        per_cfg_emin = ev_elem.groupby("cfg_uid")["E_bar_f"].min().values if len(ev_elem) else np.array([])
        E_min_med = float(np.median(per_cfg_emin)) if len(per_cfg_emin) else np.nan
        E_q10 = float(np.quantile(ev_elem["E_bar_f"], 0.10)) if len(ev_elem) else np.nan
        E_q50 = float(np.quantile(ev_elem["E_bar_f"], 0.50)) if len(ev_elem) else np.nan

        if args.dim == 2:
            Ea_para = ssv2d_ea_parabolic(T)
            Ea_arrh = ssv2d_ea_arrh_tg(T)
            xi_info = SSV2D_XI_PTS.get(round(T, 4), None)
        else:
            Ea_para = ssv3d_ea_parabolic(T)
            Ea_arrh = Ea_para
            xi_info = {"S_conf": ssv3d_sconf(T)}

        # Energy slices on elementary non-string events
        slices = {
            "all_elem_ns": e_ns,
            "verified_elem_ns": e_ver,
            "all_elem_inc_str": e_aseer,
            "elem_strings": e_str,
            "thermal_md_elem": e_th,
            "E_low_q20": e_ns[e_ns["E_bar_f"] <= np.quantile(e_ns["E_bar_f"], 0.20)] if len(e_ns) >= 5 else e_ns,
            "E_fixed_0p5_1p2": e_ns[(e_ns["E_bar_f"] >= 0.5) & (e_ns["E_bar_f"] <= 1.2)],
            "E_fixed_1p2_2p5": e_ns[(e_ns["E_bar_f"] >= 1.2) & (e_ns["E_bar_f"] <= 2.5)],
            "E_fixed_2p5_4p5": e_ns[(e_ns["E_bar_f"] >= 2.5) & (e_ns["E_bar_f"] <= 4.5)],
            "E_fixed_4p5_8p0": e_ns[(e_ns["E_bar_f"] >= 4.5) & (e_ns["E_bar_f"] <= 8.0)],
            "E_near_Ea_para": e_ns[(e_ns["E_bar_f"] >= 0.75 * max(Ea_para, 0.4)) & (e_ns["E_bar_f"] <= 1.25 * max(Ea_para, 0.4))],
            "E_near_Ea_arrh": e_ns[(e_ns["E_bar_f"] >= 0.75 * max(Ea_arrh, 0.4)) & (e_ns["E_bar_f"] <= 1.25 * max(Ea_arrh, 0.4))],
        }
        # Cascade inflation ratio from ev_df where n_splits > 0
        ev_sp = g_ev[(g_ev["source"] == "aseer") & (g_ev["n_splits"] > 0) & (g_ev["V_pr"] > 0)]
        casc = {
            "frac_split": float(np.mean(g_ev[g_ev["source"] == "aseer"]["n_splits"] > 0)) if len(g_ev) else np.nan,
            "frac_single_peak": float(np.mean(g_ev[g_ev["source"] == "aseer"]["single_peak"] == 1)) if len(g_ev) else np.nan,
            "frac_saddle_ver": float(np.mean(ev_elem["saddle_ver"] == 1)) if len(ev_elem) else np.nan,
            "frac_string": float(np.mean(ev_elem["n_string"] > 0)) if len(ev_elem) else np.nan,
            "median_V_ratio_pre_post": float(np.median(ev_sp["pre_V_pr"] / ev_sp["V_pr"])) if len(ev_sp) else np.nan,
            "median_dr2_ratio_pre_post": float(np.median(ev_sp["pre_norm2"] / np.maximum(ev_sp["dr_norm2"], 1e-12))) if len(ev_sp) else np.nan,
        }
        key = f"N{int(N)}_T{float(T):.4f}"
        # Exclude thermal_md-only configs (empty dipole / max_pushes=0) from ASEER n_cfgs & G_shear mean when ASEER cfgs exist
        g_eq_aseer = g_eq[g_eq["n_pairs"].notna() & (g_eq["n_unique"] > 0)]
        g_eq_stat = g_eq_aseer if len(g_eq_aseer) > 0 else g_eq
        summary["groups"][key] = {
            "N": int(N), "T": float(T), "n_cfgs": int(len(g_eq_stat)),
            "E_eq_h1": float(g_eq_stat["E_eq_first_half"].mean()),
            "E_eq_h2": float(g_eq_stat["E_eq_second_half"].mean()),
            "E_IS": float(g_eq_stat["E_IS"].mean()),
            "G_shear": float(g_eq_stat["G_shear"].mean()),
            "acc_disp": float(g_eq_stat["acc_disp"].mean()),
            "acc_swap": float(g_eq_stat["acc_swap"].mean()),
            "n_events_total": int(len(g_ev)),
            "n_events_elem": int(len(ev_elem)),
            "E_min_med": E_min_med, "E_q10": E_q10, "E_q50": E_q50,
            "Ea_para": Ea_para, "Ea_arrh": Ea_arrh,
            "xi_info": xi_info,
            "cascade_stats": casc,
            "E_delta_corr": {
                "n": int(len(ev_ns)),
                "E_vals_q": [float(x) for x in np.quantile(ev_ns["E_bar_f"], [0.1, 0.25, 0.5, 0.75, 0.9])] if len(ev_ns) >= 5 else [],
                "delta_q": [float(x) for x in np.quantile(ev_ns["dr_max"], [0.1, 0.25, 0.5, 0.75, 0.9])] if len(ev_ns) >= 5 else [],
                "V_pr_q": [float(x) for x in np.quantile(ev_ns["V_pr"], [0.1, 0.25, 0.5, 0.75, 0.9])] if len(ev_ns) >= 5 else [],
            },
            "slices": {sname: summarize_slice(sdf, metrics) for sname, sdf in slices.items()},
        }

    with open(args.out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {args.out_json} and {args.out_csv}")

if __name__ == "__main__":
    main()
