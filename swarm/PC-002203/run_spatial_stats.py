#!/usr/bin/env python3
"""
Part 1: Global Spherical Spatial Statistics of EM, HIMU, and Primordial Oceanic Hotspots.

Tests EM (143Nd/144Nd), HIMU (206Pb/204Pb, 208Pb*/206Pb*), and primordial (3He/4He)
distributions against:
  - 12 global S-wave + 3 P-wave tomography models across 9 depths (400-2800 km)
  - Cottaar & Lekic (2016)-style k-means LLSVP vote maps & -0.75 RMS LLSVP vote maps
  - Signed LLSVP interior vs margin distances (|dist| and signed dist)
  - Atlas of the Underworld (100 subducted slabs, depth- & age-stratified)
  - Yu & Garnero (2018) ULVZ database (strictly conditioned on seismically sampled CMB)
  - Buoyancy flux Q and hemisphere/latitude (DUPAL confounding & partial correlations)
  - Rigorous SO(3) uniform spherical rotation nulls (convergence ladder up to N_rot = 10^5)
    AND exact 180-step latitude-preserving zonal rotation nulls
  - Full sensitivity matrix: threshold sweeps, 4 plume definitions, surface vs 4 advected CMB
    roots, leave-one-hotspot-out jackknife (incl. Jackson 2018 no-Bermuda subset), and
    Stracke et al. (2022) 4,549-sample OIB median/quantile/rarefied robustness.

Single-threaded execution (OMP_NUM_THREADS=1). Reproducible with fixed RNG seeds.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, mannwhitneyu, fisher_exact, rankdata, t as tdist

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

def latlon_to_xyz(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)

def xyz_to_grid2_idx(xyz):
    lat = np.rad2deg(np.arcsin(np.clip(xyz[..., 2], -1.0, 1.0)))
    lon = np.rad2deg(np.arctan2(xyz[..., 1], xyz[..., 0]))
    iy = np.clip(np.round((lat + 89.0) / 2.0).astype(int), 0, 89)
    ix = np.mod(np.round((lon + 179.0) / 2.0).astype(int), 180)
    return iy, ix

def grid_lookup_2deg(grid2d, lats, lons):
    iy = np.clip(np.round((lats + 89.0) / 2.0).astype(int), 0, 89)
    ix = np.mod(np.round((lons + 179.0) / 2.0).astype(int), 180)
    return grid2d[iy, ix]

def signed_dist_to_mask_km(mask2d, lats_2, lons_2, R_km=3480.0):
    LA, LO = np.meshgrid(lats_2, lons_2, indexing="ij")
    xyz_all = latlon_to_xyz(LA, LO).reshape(-1, 3)
    m = mask2d.astype(bool)
    up = np.roll(m, -1, axis=0); up[-1, :] = m[-1, :]
    dn = np.roll(m,  1, axis=0); dn[0, :]  = m[0, :]
    lf = np.roll(m,  1, axis=1)
    rt = np.roll(m, -1, axis=1)
    bdy = (m & (~up | ~dn | ~lf | ~rt)) | (~m & (up | dn | lf | rt))
    xyz_bdy = xyz_all[bdy.ravel()]
    dots = np.clip(xyz_all @ xyz_bdy.T, -1.0, 1.0)
    dist_km = (np.arccos(dots.max(axis=1)) * R_km).reshape(m.shape)
    dist_km[m] *= -1.0
    return dist_km

def random_so3_matrices(n, rng):
    """Exact Haar-uniform random rotations in SO(3) (Shoemake 1992 unit quaternions)."""
    u1 = rng.random(n)
    u2 = rng.random(n) * 2.0 * np.pi
    u3 = rng.random(n) * 2.0 * np.pi
    s1 = np.sqrt(1.0 - u1)
    s2 = np.sqrt(u1)
    q0 = s1 * np.sin(u2)
    q1 = s1 * np.cos(u2)
    q2 = s2 * np.sin(u3)
    q3 = s2 * np.cos(u3)
    R = np.empty((n, 3, 3), dtype=np.float64)
    R[:, 0, 0] = 1 - 2 * (q2*q2 + q3*q3)
    R[:, 0, 1] = 2 * (q1*q2 - q0*q3)
    R[:, 0, 2] = 2 * (q1*q3 + q0*q2)
    R[:, 1, 0] = 2 * (q1*q2 + q0*q3)
    R[:, 1, 1] = 1 - 2 * (q1*q1 + q3*q3)
    R[:, 1, 2] = 2 * (q2*q3 - q0*q1)
    R[:, 2, 0] = 2 * (q1*q3 - q0*q2)
    R[:, 2, 1] = 2 * (q2*q3 + q0*q1)
    R[:, 2, 2] = 1 - 2 * (q1*q1 + q2*q2)
    return R

def fast_spearman_batch(y_vec, X_mat):
    """Vectorized Spearman rank correlation of 1D y_vec against every row of X_mat (K, M).
    Uses exact rankdata for y_vec and tie-safe average ranks when ties exist (e.g. integer vote maps),
    or exact argsort ranks for continuous fields."""
    yr = rankdata(y_vec)
    yc = yr - yr.mean()
    yn = np.linalg.norm(yc)
    # Check if X_mat has significant ties (e.g. discrete vote map)
    if np.issubdtype(X_mat.dtype, np.integer) or np.unique(X_mat[0]).size < X_mat.shape[1] * 0.85:
        Xr = np.apply_along_axis(rankdata, 1, X_mat)
    else:
        order = np.argsort(X_mat, axis=1)
        Xr = np.empty_like(order, dtype=np.float64)
        rows = np.arange(X_mat.shape[0])[:, None]
        Xr[rows, order] = np.arange(X_mat.shape[1], dtype=np.float64)
    Xc = Xr - Xr.mean(axis=1, keepdims=True)
    Xn = np.linalg.norm(Xc, axis=1)
    return (Xc @ yc) / np.maximum(1e-12, Xn * yn)

def partial_spearman(x, y, z):
    xr = rankdata(x); yr = rankdata(y)
    if z.ndim == 1:
        Z = np.column_stack([np.ones(len(x)), rankdata(z)])
    else:
        Z = np.column_stack([np.ones(len(x))] + [rankdata(z[:, j]) for j in range(z.shape[1])])
    bx = np.linalg.lstsq(Z, xr, rcond=None)[0]
    by = np.linalg.lstsq(Z, yr, rcond=None)[0]
    rx = xr - Z @ bx
    ry = yr - Z @ by
    r = float(pearsonr(rx, ry).statistic)
    k = Z.shape[1] - 1
    df_t = len(x) - 2 - k
    tval = r * np.sqrt(df_t / max(1e-12, 1.0 - r*r))
    p_adj = float(2.0 * tdist.sf(abs(tval), df_t))
    return r, p_adj

def main():
    t0 = time.time()
    df = pd.read_csv(os.path.join(BASE_DIR, "hotspots_master.csv"))
    st_raw = pd.read_csv(os.path.join(BASE_DIR, "stracke_oib_compact.csv.gz"))
    slabs = pd.read_csv(os.path.join(BASE_DIR, "atlas_slabs.csv"))
    tomo_path = os.path.join(BASE_DIR, "tomo_ulvz_compact.npz")
    if not os.path.isfile(tomo_path):
        raise FileNotFoundError(
            f"Missing {tomo_path}. Rebuild it from versioned public sources with: "
            f"python3 {os.path.join(BASE_DIR, 'build_tomo_ulvz.py')}"
        )
    tz = np.load(tomo_path, allow_pickle=True)

    oc = df[df["setting"] == "oceanic"].copy().reset_index(drop=True)
    lat2, lon2 = tz["lat_2deg"], tz["lon_2deg"]
    depths = tz["depths"]
    s_names = [str(x) for x in tz["s_names"]]
    p_names = [str(x) for x in tz["p_names"]]
    s_z = tz["s_z"]              # (12, 9, 90, 180)
    p_z = tz["p_z"]              # (3, 9, 90, 180)
    s_mean_z = tz["s_mean_z"]    # (9, 90, 180)
    p_mean_z = tz["p_mean_z"]    # (9, 90, 180)
    llsvp_km = tz["llsvp_vote_kmeans"]          # (90, 180)
    llsvp_r75 = tz["llsvp_vote_rms075"][-1]     # (90, 180) at 2800 km
    slab_svote = tz["slab_svote_rms075"]        # (9, 90, 180)
    slab_pvote = tz["slab_pvote_rms075"]        # (9, 90, 180)
    # Lower-mantle LLSVP composite average (2000, 2400, 2650, 2800 km)
    s_lm_avg = s_mean_z[5:9].mean(axis=0)       # (90, 180)

    # Signed spherical distance maps for multi-model vote thresholds
    dist_km_maps = {}
    cos_w2 = np.broadcast_to(np.cos(np.deg2rad(lat2))[:, None], (90, 180))
    llsvp_area_fracs = {}
    for vthr in [4, 5, 6, 7, 8]:
        m_km = llsvp_km >= vthr
        dist_km_maps[f"km_v{vthr}"] = signed_dist_to_mask_km(m_km, lat2, lon2, R_km=3480.0)
        llsvp_area_fracs[f"km_v{vthr}"] = float(cos_w2[m_km].sum() / cos_w2.sum())
    m_r75_6 = llsvp_r75 >= 6
    dist_km_maps["r75_v6"] = signed_dist_to_mask_km(m_r75_6, lat2, lon2, R_km=3480.0)
    llsvp_area_fracs["r75_v6"] = float(cos_w2[m_r75_6].sum() / cos_w2.sum())

    # Extract features cleanly into a dict then concat once (avoids pandas fragmentation warning)
    extra_cols = {}
    coord_sets = {
        "surf": ("lat_surf", "lon_surf"),
        "cmb_mean4": ("lat_cmb_mean4", "lon_cmb_mean4"),
        "cmb_SMEAN2": ("lat_cmb_SMEAN2", "lon_cmb_SMEAN2"),
        "cmb_S40RTS": ("lat_cmb_S40RTS", "lon_cmb_S40RTS"),
        "cmb_SEMUCB": ("lat_cmb_SEMUCB", "lon_cmb_SEMUCB"),
        "cmb_TX2016": ("lat_cmb_TX2016", "lon_cmb_TX2016"),
    }
    for cname, (lac, loc) in coord_sets.items():
        la, lo = oc[lac].to_numpy(), oc[loc].to_numpy()
        extra_cols[f"vote_km_{cname}"] = grid_lookup_2deg(llsvp_km, la, lo)
        extra_cols[f"vote_r75_{cname}"] = grid_lookup_2deg(llsvp_r75, la, lo)
        extra_cols[f"sz_2650_{cname}"] = grid_lookup_2deg(s_mean_z[7], la, lo)
        extra_cols[f"sz_2800_{cname}"] = grid_lookup_2deg(s_mean_z[8], la, lo)
        extra_cols[f"sz_2000_{cname}"] = grid_lookup_2deg(s_mean_z[5], la, lo)
        extra_cols[f"sz_lm_{cname}"] = grid_lookup_2deg(s_lm_avg, la, lo)
        extra_cols[f"dist_km6_{cname}"] = grid_lookup_2deg(dist_km_maps["km_v6"], la, lo)

    # All 9 depths at cmb_mean4 and surf
    la_c, lo_c = oc["lat_cmb_mean4"].to_numpy(), oc["lon_cmb_mean4"].to_numpy()
    la_s, lo_s = oc["lat_surf"].to_numpy(), oc["lon_surf"].to_numpy()
    for di, d in enumerate(depths):
        extra_cols[f"sz_{int(d)}_cmb"] = grid_lookup_2deg(s_mean_z[di], la_c, lo_c)
        extra_cols[f"sz_{int(d)}_surf"] = grid_lookup_2deg(s_mean_z[di], la_s, lo_s)
        extra_cols[f"pz_{int(d)}_cmb"] = grid_lookup_2deg(p_mean_z[di], la_c, lo_c)
        extra_cols[f"pz_{int(d)}_surf"] = grid_lookup_2deg(p_mean_z[di], la_s, lo_s)

    # Atlas of the Underworld slab distances & KDEs
    xyz_cmb = latlon_to_xyz(la_c, lo_c)
    xyz_srf = latlon_to_xyz(la_s, lo_s)
    slab_subsets = {
        "all_100": slabs,
        "mtz_lt800": slabs[slabs["mid_depth_km"] < 800],
        "mid_800_1800": slabs[(slabs["mid_depth_km"] >= 800) & (slabs["mid_depth_km"] < 1800)],
        "deep_base_ge2400": slabs[slabs["base_depth_km"] >= 2400],
        "old_ge150Ma": slabs[slabs["age_base_mean_Ma"] >= 150],
        "young_lt100Ma": slabs[slabs["age_base_mean_Ma"] < 100],
        "orogen_linked": slabs[slabs["orogen_linked"] == 1],
        "non_orogen": slabs[slabs["orogen_linked"] == 0],
    }
    # Precompute 2-deg slab distance/KDE global grids for SO(3) null testing!
    LA2, LO2 = np.meshgrid(lat2, lon2, indexing="ij")
    xyz_grid2 = latlon_to_xyz(LA2, LO2).reshape(-1, 3)
    slab_mindeg_grids = {}
    for tname, sub in slab_subsets.items():
        s_xyz = latlon_to_xyz(sub["mid_lat"].to_numpy(), sub["mid_lon"].to_numpy())
        ang_c = np.rad2deg(np.arccos(np.clip(xyz_cmb @ s_xyz.T, -1, 1)))
        ang_s = np.rad2deg(np.arccos(np.clip(xyz_srf @ s_xyz.T, -1, 1)))
        extra_cols[f"slab_{tname}_mindeg_cmb"] = ang_c.min(axis=1)
        extra_cols[f"slab_{tname}_mindeg_surf"] = ang_s.min(axis=1)
        extra_cols[f"slab_{tname}_kde15_cmb"] = np.exp(-0.5 * (ang_c / 15.0) ** 2).sum(axis=1)
        if tname in ("all_100", "mtz_lt800", "deep_base_ge2400"):
            g_ang = np.rad2deg(np.arccos(np.clip(xyz_grid2 @ s_xyz.T, -1, 1))).min(axis=1).reshape(90, 180)
            slab_mindeg_grids[tname] = g_ang.astype(np.float32)

    # Sampling-controlled ULVZ lookup (Yu & Garnero 2018)
    ulat, ulon = tz["ulvz_lat"], tz["ulvz_lon"]
    ULA, ULO = np.meshgrid(ulat, ulon, indexing="ij")
    u_xyz = latlon_to_xyz(ULA, ULO).reshape(-1, 3)
    u_yes = (tz["ulvz_yes"] > 0).ravel()
    u_no  = (tz["ulvz_no"] > 0).ravel()
    u_may = (tz["ulvz_may"] > 0).ravel()
    u_samp = u_yes | u_no | u_may
    cos_u = np.broadcast_to(np.cos(np.deg2rad(ulat))[:, None], (180, 360)).ravel()
    ulvz_area_sampled = float(cos_u[u_samp].sum() / cos_u.sum())
    ulvz_area_yes_given_samp = float(cos_u[u_yes].sum() / cos_u[u_samp].sum())

    dots_u_cmb = xyz_cmb @ u_xyz.T
    dots_u_srf = xyz_srf @ u_xyz.T
    for rdeg in [3, 5, 8, 10]:
        ct = np.cos(np.deg2rad(float(rdeg)))
        for tag, dots_u in [("cmb", dots_u_cmb), ("surf", dots_u_srf)]:
            in_r = dots_u >= ct
            extra_cols[f"ulvz_samp_{tag}_{rdeg}"] = (in_r & u_samp[None, :]).any(axis=1).astype(int)
            extra_cols[f"ulvz_yes_{tag}_{rdeg}"]  = (in_r & u_yes[None, :]).any(axis=1).astype(int)
            extra_cols[f"ulvz_strictno_{tag}_{rdeg}"] = ((in_r & u_no[None, :]).any(axis=1) & ~(in_r & u_yes[None, :]).any(axis=1)).astype(int)
    oc = pd.concat([oc, pd.DataFrame(extra_cols, index=oc.index)], axis=1)

    results = {
        "metadata": {
            "n_oceanic_total": int(len(oc)),
            "n_oceanic_nd": int(oc["em_nd143144"].notna().sum()),
            "n_oceanic_pb": int(oc["himu_pb206204"].notna().sum()),
            "n_oceanic_both_nd_pb": int((oc["em_nd143144"].notna() & oc["himu_pb206204"].notna()).sum()),
            "n_oceanic_he": int(oc["he34_max"].notna().sum()),
            "llsvp_area_fracs": llsvp_area_fracs,
            "ulvz_cmb_area_sampled": ulvz_area_sampled,
            "ulvz_cmb_area_yes_given_sampled": ulvz_area_yes_given_samp,
        }
    }

    m_nd = oc["em_nd143144"].notna().to_numpy()
    m_pb = oc["himu_pb206204"].notna().to_numpy()
    m_both = m_nd & m_pb
    m_he = oc["he34_max"].notna().to_numpy()
    y_nd = oc.loc[m_nd, "em_nd143144"].to_numpy()
    y_pb = oc.loc[m_pb, "himu_pb206204"].to_numpy()
    y_nd_b = oc.loc[m_both, "em_nd143144"].to_numpy()
    y_pb_b = oc.loc[m_both, "himu_pb206204"].to_numpy()
    y_he = oc.loc[m_he, "he34_max"].to_numpy()

    # =========================================================================
    # 1. SO(3) CONVERGENCE LADDER (1e3, 5e3, 2e4, 5e4, 1e5) + EXACT ZONAL NULL
    # =========================================================================
    print("=== [1] Running SO(3) Rotation Null Convergence Ladder (up to N_rot=100,000) ===")
    iy_c, ix_c = xyz_to_grid2_idx(xyz_cmb)
    obs_fields = {
        "sz_2650": s_mean_z[7],
        "sz_2800": s_mean_z[8],
        "sz_2000": s_mean_z[5],
        "sz_lm": s_lm_avg,
        "vote_km": llsvp_km,
        "dist_km6": dist_km_maps["km_v6"],
        "slab_all": slab_mindeg_grids["all_100"],
        "slab_mtz": slab_mindeg_grids["mtz_lt800"],
        "slab_deep": slab_mindeg_grids["deep_base_ge2400"],
    }
    obs_vals = {k: g[iy_c, ix_c].astype(np.float64) for k, g in obs_fields.items()}

    # Observed test statistics
    # Sign convention: A_EM > 0 means EM (low Nd) is enriched in slow LLSVP / negative dist / high vote
    #                  A_HIMU > 0 means HIMU (high Pb) is enriched in slow LLSVP / negative dist / high vote
    field_sign = {
        "sz_2650": +1.0, "sz_2800": +1.0, "sz_2000": +1.0, "sz_lm": +1.0,
        "vote_km": -1.0, "dist_km6": +1.0,
        "slab_all": -1.0, "slab_mtz": -1.0, "slab_deep": -1.0, # smaller slab dist = closer to slab!
    }
    # For slab_*: A_EM > 0 means EM (low Nd) is CLOSER to slabs (smaller mindeg => positive rho(Nd, mindeg) => sign=+1!)
    # Wait: let's be crystal clear with explicit signs!
    #   For velocity/dist (LLSVP = negative): EM-in-LLSVP => Nd positively correlated with field (+rho), HIMU-in-LLSVP => Pb negatively correlated (-rho).
    #   For vote_km (LLSVP = positive): EM-in-LLSVP => Nd negatively correlated (-rho), HIMU-in-LLSVP => Pb positively correlated (+rho).
    #   For slab_mindeg (near slab = small): EM-near-slab => Nd positively correlated (+rho), HIMU-near-slab => Pb negatively correlated (-rho).
    # So sign_EM = +1 for sz_*, dist_km6, slab_* and -1 for vote_km; sign_HIMU = -sign_EM!
    sign_em = {
        "sz_2650": +1.0, "sz_2800": +1.0, "sz_2000": +1.0, "sz_lm": +1.0,
        "vote_km": -1.0, "dist_km6": +1.0,
        "slab_all": +1.0, "slab_mtz": +1.0, "slab_deep": +1.0,
    }

    # Generate 100,000 Haar-uniform SO(3) rotations in chunks of 20,000 to keep peak RAM tiny (<150 MB)!
    N_MAX = 100000
    LADDER = [1000, 5000, 20000, 50000, 100000]
    rng = np.random.default_rng(20261227)

    # Groups for Test A (absolute CMB placement over LLSVP vote_km >= 6 and sz_2650)
    abs_groups = {
        "ALL_OCEANIC": np.ones(len(oc), dtype=bool),
        "EM_all": (oc["em_nd143144"] <= 0.512630).fillna(False).to_numpy(),
        "HIMU_ge20": (oc["himu_pb206204"] >= 20.0).fillna(False).to_numpy(),
        "HIMU_ge205": (oc["himu_pb206204"] >= 20.5).fillna(False).to_numpy(),
        "HIMU_ge195": (oc["himu_pb206204"] >= 19.5).fillna(False).to_numpy(),
        "HIMU_only": ((oc["himu_pb206204"] >= 20.0) & (oc["em_nd143144"] > 0.512630)).fillna(False).to_numpy(),
        "EM_only": ((oc["em_nd143144"] <= 0.512630) & (oc["himu_pb206204"] < 20.0)).fillna(False).to_numpy(),
        "Depleted": ((oc["em_nd143144"] > 0.512630) & (oc["himu_pb206204"] < 20.0)).fillna(False).to_numpy(),
        "PLUME_J21_HIMU": ((oc["himu_pb206204"] >= 20.0) & (oc["plume_J21"] == 1)).fillna(False).to_numpy(),
        "NOPLUME_J21_HIMU": ((oc["himu_pb206204"] >= 20.0) & (oc["plume_J21"] == 0)).fillna(False).to_numpy(),
        "PLUME_FR15_HIMU": ((oc["himu_pb206204"] >= 20.0) & (oc["plume_FR15"] == 1)).fillna(False).to_numpy(),
        "NOPLUME_FR15_HIMU": ((oc["himu_pb206204"] >= 20.0) & (oc["plume_FR15"] == 0)).fillna(False).to_numpy(),
    }

    # Store per-rotation scalar test statistics for convergence ladder!
    null_abs_frac = {g: np.empty(N_MAX, dtype=np.float32) for g in abs_groups}
    null_abs_sz26 = {g: np.empty(N_MAX, dtype=np.float32) for g in abs_groups}
    null_corr_em = {k: np.empty(N_MAX, dtype=np.float32) for k in obs_fields}
    null_corr_hi = {k: np.empty(N_MAX, dtype=np.float32) for k in obs_fields}
    null_delta = {k: np.empty(N_MAX, dtype=np.float32) for k in obs_fields}

    CHUNK = 10000
    for c0 in range(0, N_MAX, CHUNK):
        c1 = min(N_MAX, c0 + CHUNK)
        R = random_so3_matrices(c1 - c0, rng)
        rot_xyz = np.einsum("rij,nj->rni", R, xyz_cmb)
        riy, rix = xyz_to_grid2_idx(rot_xyz)

        vkm_c = llsvp_km[riy, rix]
        sz26_c = s_mean_z[7][riy, rix]
        for g, gm in abs_groups.items():
            null_abs_frac[g][c0:c1] = (vkm_c[:, gm] >= 6).mean(axis=1)
            null_abs_sz26[g][c0:c1] = sz26_c[:, gm].mean(axis=1)

        for k, grid in obs_fields.items():
            vals_c = grid[riy, rix]
            se = sign_em[k]
            sh = -se
            r_em = se * fast_spearman_batch(y_nd, vals_c[:, m_nd])
            r_hi = sh * fast_spearman_batch(y_pb, vals_c[:, m_pb])
            r_em_b = se * fast_spearman_batch(y_nd_b, vals_c[:, m_both])
            r_hi_b = sh * fast_spearman_batch(y_pb_b, vals_c[:, m_both])
            null_corr_em[k][c0:c1] = r_em
            null_corr_hi[k][c0:c1] = r_hi
            null_delta[k][c0:c1] = r_em_b - r_hi_b

    # Exact 180-step latitude-preserving zonal shift null (2-deg steps across 360 deg!)
    # Use exact tie-safe rankdata on all 180 shifts and compare against identity shift s=0 with 1e-12 tol
    # so floating-point roundoff never drops s=0 from the numerator.
    ix_c0 = np.mod(np.round((lo_c + 179.0) / 2.0).astype(int), 180)
    zonal_res = {}
    def exact_spearman_rows(y_vec, X_mat):
        yr = rankdata(y_vec); yc = yr - yr.mean(); yn = np.linalg.norm(yc)
        Xr = np.apply_along_axis(rankdata, 1, X_mat)
        Xc = Xr - Xr.mean(axis=1, keepdims=True)
        Xn = np.linalg.norm(Xc, axis=1)
        return (Xc @ yc) / np.maximum(1e-12, Xn * yn)

    for k, grid in obs_fields.items():
        z_mat = np.array([grid[iy_c, (ix_c0 + s) % 180] for s in range(180)], dtype=np.float64)
        se = sign_em[k]; sh = -se
        z_em = se * exact_spearman_rows(y_nd, z_mat[:, m_nd])
        z_hi = sh * exact_spearman_rows(y_pb, z_mat[:, m_pb])
        z_em_b = se * exact_spearman_rows(y_nd_b, z_mat[:, m_both])
        z_hi_b = sh * exact_spearman_rows(y_pb_b, z_mat[:, m_both])
        z_del = z_em_b - z_hi_b

        o_em = float(z_em[0])
        o_hi = float(z_hi[0])
        o_em_b = float(z_em_b[0])
        o_hi_b = float(z_hi_b[0])
        o_del = float(z_del[0])
        tol = 1e-12
        zonal_res[k] = {
            "A_EM": o_em,
            "p_zonal_EM_1s": float(np.mean(z_em >= o_em - tol)),
            "p_zonal_EM_2s": float(np.mean(np.abs(z_em) >= abs(o_em) - tol)),
            "A_HIMU": o_hi,
            "p_zonal_HIMU_1s": float(np.mean(z_hi >= o_hi - tol)),
            "p_zonal_HIMU_2s": float(np.mean(np.abs(z_hi) >= abs(o_hi) - tol)),
            "A_EM_common44": o_em_b,
            "A_HIMU_common44": o_hi_b,
            "Delta_A": o_del,
            "p_zonal_Delta_1s": float(np.mean(z_del >= o_del - tol)),
            "p_zonal_Delta_2s": float(np.mean(np.abs(z_del) >= abs(o_del) - tol)),
        }

    # Summarize Test A (Absolute placement) at N_rot = 50,000 and 100,000
    test_a_summary = {}
    for g, gm in abs_groups.items():
        o_fr = float((obs_vals["vote_km"][gm] >= 6).mean())
        o_s26 = float(obs_vals["sz_2650"][gm].mean())
        p_fr_50k = float((np.sum(null_abs_frac[g][:50000] >= o_fr) + 1) / 50001)
        p_fr_100k = float((np.sum(null_abs_frac[g] >= o_fr) + 1) / (N_MAX + 1))
        p_s26_50k = float((np.sum(null_abs_sz26[g][:50000] <= o_s26) + 1) / 50001)
        p_s26_100k = float((np.sum(null_abs_sz26[g] <= o_s26) + 1) / (N_MAX + 1))
        test_a_summary[g] = {
            "n": int(gm.sum()),
            "in_llsvp_v6_count": int((obs_vals["vote_km"][gm] >= 6).sum()),
            "in_llsvp_v6_frac": o_fr,
            "null_llsvp_frac_mean": float(null_abs_frac[g].mean()),
            "p_SO3_frac_50k": p_fr_50k,
            "p_SO3_frac_100k": p_fr_100k,
            "mean_sz_2650": o_s26,
            "null_sz_2650_sd": float(null_abs_sz26[g].std()),
            "p_SO3_sz2650_50k": p_s26_50k,
            "p_SO3_sz2650_100k": p_s26_100k,
        }
    results["test_A_absolute_llsvp_placement"] = test_a_summary

    # Summarize Test B (Conditional correlation + Paired difference) + Convergence Ladder
    test_b_summary = {}
    conv_ladder = {}
    for k in obs_fields:
        se = sign_em[k]; sh = -se
        o_em = float(se * spearmanr(y_nd, obs_vals[k][m_nd]).statistic)
        o_hi = float(sh * spearmanr(y_pb, obs_vals[k][m_pb]).statistic)
        p_naive_em = float(spearmanr(y_nd, obs_vals[k][m_nd]).pvalue)
        p_naive_hi = float(spearmanr(y_pb, obs_vals[k][m_pb]).pvalue)
        o_em_b = float(se * spearmanr(y_nd_b, obs_vals[k][m_both]).statistic)
        o_hi_b = float(sh * spearmanr(y_pb_b, obs_vals[k][m_both]).statistic)
        o_del = o_em_b - o_hi_b

        test_b_summary[k] = {
            "A_EM": o_em,
            "p_naive_EM_2s": p_naive_em,
            "p_SO3_EM_1s_50k": float((np.sum(null_corr_em[k][:50000] >= o_em) + 1) / 50001),
            "p_SO3_EM_2s_50k": float((np.sum(np.abs(null_corr_em[k][:50000]) >= abs(o_em)) + 1) / 50001),
            "p_SO3_EM_1s_100k": float((np.sum(null_corr_em[k] >= o_em) + 1) / (N_MAX + 1)),
            "p_SO3_EM_2s_100k": float((np.sum(np.abs(null_corr_em[k]) >= abs(o_em)) + 1) / (N_MAX + 1)),
            "p_zonal_EM_1s": zonal_res[k]["p_zonal_EM_1s"],
            "p_zonal_EM_2s": zonal_res[k]["p_zonal_EM_2s"],
            "A_HIMU": o_hi,
            "p_naive_HIMU_2s": p_naive_hi,
            "p_SO3_HIMU_2s_50k": float((np.sum(np.abs(null_corr_hi[k][:50000]) >= abs(o_hi)) + 1) / 50001),
            "p_SO3_HIMU_2s_100k": float((np.sum(np.abs(null_corr_hi[k]) >= abs(o_hi)) + 1) / (N_MAX + 1)),
            "p_zonal_HIMU_2s": zonal_res[k]["p_zonal_HIMU_2s"],
            "A_EM_common44": o_em_b,
            "A_HIMU_common44": o_hi_b,
            "Delta_A": o_del,
            "p_SO3_Delta_1s_50k": float((np.sum(null_delta[k][:50000] >= o_del) + 1) / 50001),
            "p_SO3_Delta_2s_50k": float((np.sum(np.abs(null_delta[k][:50000]) >= abs(o_del)) + 1) / 50001),
            "p_SO3_Delta_1s_100k": float((np.sum(null_delta[k] >= o_del) + 1) / (N_MAX + 1)),
            "p_SO3_Delta_2s_100k": float((np.sum(np.abs(null_delta[k]) >= abs(o_del)) + 1) / (N_MAX + 1)),
            "p_zonal_Delta_1s": zonal_res[k]["p_zonal_Delta_1s"],
        }
        if k in ("sz_2650", "sz_2000", "vote_km", "dist_km6"):
            conv_ladder[k] = {}
            for nr in LADDER:
                conv_ladder[k][str(nr)] = {
                    "p_EM_1s": float((np.sum(null_corr_em[k][:nr] >= o_em) + 1) / (nr + 1)),
                    "p_EM_2s": float((np.sum(np.abs(null_corr_em[k][:nr]) >= abs(o_em)) + 1) / (nr + 1)),
                    "p_HIMU_2s": float((np.sum(np.abs(null_corr_hi[k][:nr]) >= abs(o_hi)) + 1) / (nr + 1)),
                    "p_Delta_1s": float((np.sum(null_delta[k][:nr] >= o_del) + 1) / (nr + 1)),
                    "p_Delta_2s": float((np.sum(np.abs(null_delta[k][:nr]) >= abs(o_del)) + 1) / (nr + 1)),
                    "null_EM_sd": float(null_corr_em[k][:nr].std()),
                    "null_Delta_sd": float(null_delta[k][:nr].std()),
                }
    results["test_B_conditional_and_paired_SO3_zonal"] = test_b_summary
    results["convergence_SO3_ladder"] = conv_ladder

    # =========================================================================
    # 2. DEPTH PROFILE (400-2800 km) & ALL 12 INDIVIDUAL S-WAVE + 3 P-WAVE MODELS
    # =========================================================================
    depth_prof = []
    for di, d in enumerate(depths):
        sc = oc[f"sz_{int(d)}_cmb"].to_numpy()
        ss = oc[f"sz_{int(d)}_surf"].to_numpy()
        pc = oc[f"pz_{int(d)}_cmb"].to_numpy()
        depth_prof.append({
            "depth_km": float(d),
            "S_cmb_A_EM": float(spearmanr(y_nd, sc[m_nd]).statistic),
            "S_cmb_p_EM": float(spearmanr(y_nd, sc[m_nd]).pvalue),
            "S_cmb_A_HIMU": float(-spearmanr(y_pb, sc[m_pb]).statistic),
            "S_cmb_p_HIMU": float(spearmanr(y_pb, sc[m_pb]).pvalue),
            "S_surf_A_EM": float(spearmanr(y_nd, ss[m_nd]).statistic),
            "S_surf_p_EM": float(spearmanr(y_nd, ss[m_nd]).pvalue),
            "S_surf_A_HIMU": float(-spearmanr(y_pb, ss[m_pb]).statistic),
            "S_surf_p_HIMU": float(spearmanr(y_pb, ss[m_pb]).pvalue),
            "P_cmb_A_EM": float(spearmanr(y_nd, pc[m_nd]).statistic),
            "P_cmb_A_HIMU": float(-spearmanr(y_pb, pc[m_pb]).statistic),
        })
    results["depth_profile_400_2800km"] = depth_prof

    indiv_models = []
    for mi, mname in enumerate(s_names):
        v26 = s_z[mi, 7][iy_c, ix_c]
        v28 = s_z[mi, 8][iy_c, ix_c]
        v20 = s_z[mi, 5][iy_c, ix_c]
        indiv_models.append({
            "model": mname, "wave": "S",
            "A_EM_2650": float(spearmanr(y_nd, v26[m_nd]).statistic),
            "p_EM_2650": float(spearmanr(y_nd, v26[m_nd]).pvalue),
            "A_HIMU_2650": float(-spearmanr(y_pb, v26[m_pb]).statistic),
            "p_HIMU_2650": float(spearmanr(y_pb, v26[m_pb]).pvalue),
            "A_EM_2800": float(spearmanr(y_nd, v28[m_nd]).statistic),
            "p_EM_2800": float(spearmanr(y_nd, v28[m_nd]).pvalue),
            "A_HIMU_2800": float(-spearmanr(y_pb, v28[m_pb]).statistic),
            "p_HIMU_2800": float(spearmanr(y_pb, v28[m_pb]).pvalue),
            "A_EM_2000": float(spearmanr(y_nd, v20[m_nd]).statistic),
            "A_HIMU_2000": float(-spearmanr(y_pb, v20[m_pb]).statistic),
        })
    for mi, mname in enumerate(p_names):
        v20 = p_z[mi, 5][iy_c, ix_c]; v26 = p_z[mi, 7][iy_c, ix_c]; v28 = p_z[mi, 8][iy_c, ix_c]
        indiv_models.append({
            "model": mname, "wave": "P",
            "A_EM_2650": float(spearmanr(y_nd, v26[m_nd]).statistic),
            "p_EM_2650": float(spearmanr(y_nd, v26[m_nd]).pvalue),
            "A_HIMU_2650": float(-spearmanr(y_pb, v26[m_pb]).statistic),
            "p_HIMU_2650": float(spearmanr(y_pb, v26[m_pb]).pvalue),
            "A_EM_2800": float(spearmanr(y_nd, v28[m_nd]).statistic),
            "p_EM_2800": float(spearmanr(y_nd, v28[m_nd]).pvalue),
            "A_HIMU_2800": float(-spearmanr(y_pb, v28[m_pb]).statistic),
            "p_HIMU_2800": float(spearmanr(y_pb, v28[m_pb]).pvalue),
            "A_EM_2000": float(spearmanr(y_nd, v20[m_nd]).statistic),
            "A_HIMU_2000": float(-spearmanr(y_pb, v20[m_pb]).statistic),
        })
    results["individual_15_tomography_models"] = indiv_models

    # =========================================================================
    # 3. COORDINATE SENSITIVITY (SURFACE vs ALL 4 ADVECTED CMB ROOTS)
    # =========================================================================
    coord_sens = {}
    for cname in coord_sets:
        v26 = oc[f"sz_2650_{cname}"].to_numpy()
        vkm = oc[f"vote_km_{cname}"].to_numpy()
        d6  = oc[f"dist_km6_{cname}"].to_numpy()
        coord_sens[cname] = {
            "A_EM_sz2650": float(spearmanr(y_nd, v26[m_nd]).statistic),
            "p_EM_sz2650": float(spearmanr(y_nd, v26[m_nd]).pvalue),
            "A_HIMU_sz2650": float(-spearmanr(y_pb, v26[m_pb]).statistic),
            "p_HIMU_sz2650": float(spearmanr(y_pb, v26[m_pb]).pvalue),
            "A_EM_voteKM": float(-spearmanr(y_nd, vkm[m_nd]).statistic),
            "p_EM_voteKM": float(spearmanr(y_nd, vkm[m_nd]).pvalue),
            "A_HIMU_voteKM": float(spearmanr(y_pb, vkm[m_pb]).statistic),
            "p_HIMU_voteKM": float(spearmanr(y_pb, vkm[m_pb]).pvalue),
            "A_EM_distKM6": float(spearmanr(y_nd, d6[m_nd]).statistic),
            "A_HIMU_distKM6": float(-spearmanr(y_pb, d6[m_pb]).statistic),
        }
    results["coordinate_sensitivity_surf_vs_4cmb"] = coord_sens

    # =========================================================================
    # 4. DEFINITION & THRESHOLD SWEEPS + ALL 4 PLUME CLASSIFICATIONS
    # =========================================================================
    thresh_sweep = {"HIMU": {}, "EM": {}}
    in_j21 = (oc["dist_llsvp_mean4_km"] <= 500.0).to_numpy()
    in_v6  = (oc["vote_km_cmb_mean4"] >= 6).to_numpy()
    for pthr in [19.5, 20.0, 20.5]:
        hi = (oc["himu_pb206204"] >= pthr).to_numpy()
        res_t = {}
        for ltag, lmask in [("J21_500km", in_j21), ("VoteKM_ge6", in_v6)]:
            a = int((hi & lmask & m_pb).sum()); b = int((hi & ~lmask & m_pb).sum())
            c = int((~hi & lmask & m_pb).sum()); d = int((~hi & ~lmask & m_pb).sum())
            _, pf = fisher_exact([[a, b], [c, d]])
            res_t[ltag] = {"in_pos": a, "in_tot": a+c, "out_pos": b, "out_tot": b+d,
                           "rate_in": a/max(1, a+c), "rate_out": b/max(1, b+d), "fisher_p": float(pf)}
        thresh_sweep["HIMU"][f"Pb_ge_{pthr}"] = res_t
    for nthr in [0.51255, 0.51260, 0.512630, 0.51265]:
        em = (oc["em_nd143144"] <= nthr).to_numpy()
        res_t = {}
        for ltag, lmask in [("J21_500km", in_j21), ("VoteKM_ge6", in_v6)]:
            a = int((em & lmask & m_nd).sum()); b = int((em & ~lmask & m_nd).sum())
            c = int((~em & lmask & m_nd).sum()); d = int((~em & ~lmask & m_nd).sum())
            _, pf = fisher_exact([[a, b], [c, d]])
            res_t[ltag] = {"in_pos": a, "in_tot": a+c, "out_pos": b, "out_tot": b+d,
                           "rate_in": a/max(1, a+c), "rate_out": b/max(1, b+d), "fisher_p": float(pf)}
        thresh_sweep["EM"][f"Nd_le_{nthr}"] = res_t
    results["threshold_sensitivity"] = thresh_sweep

    # All 4 plume classifications (plume vs non-plume!)
    plume_strat = {}
    for pcol in ["plume_J21", "plume_FR15", "plume_B1", "plume_B2"]:
        plume_strat[pcol] = {}
        for pval, plab in [(1, "plume"), (0, "no_plume")]:
            sub = oc[oc[pcol] == pval]
            sub_nd = sub[sub["em_nd143144"].notna()]
            sub_pb = sub[sub["himu_pb206204"].notna()]
            plume_strat[pcol][plab] = {
                "n_total": int(len(sub)),
                "n_in_J21_LLSVP": int((sub["dist_llsvp_mean4_km"] <= 500).sum()),
                "n_in_VoteKM6": int((sub["vote_km_cmb_mean4"] >= 6).sum()),
                "em_rate": float((sub_nd["em_nd143144"] <= 0.512630).mean()) if len(sub_nd) else np.nan,
                "em_count": int((sub_nd["em_nd143144"] <= 0.512630).sum()),
                "himu20_rate": float((sub_pb["himu_pb206204"] >= 20.0).mean()) if len(sub_pb) else np.nan,
                "himu20_count": int((sub_pb["himu_pb206204"] >= 20.0).sum()),
                "himu20_in_LLSVP_J21": int(((sub_pb["himu_pb206204"] >= 20.0) & (sub_pb["dist_llsvp_mean4_km"] <= 500)).sum()),
                "A_EM_sz2650": float(spearmanr(sub_nd["em_nd143144"], sub_nd["sz_2650_cmb_mean4"]).statistic) if len(sub_nd) >= 5 else np.nan,
                "A_HIMU_sz2650": float(-spearmanr(sub_pb["himu_pb206204"], sub_pb["sz_2650_cmb_mean4"]).statistic) if len(sub_pb) >= 5 else np.nan,
                "med_Q": float(sub["buoyancy_flux_Mgs"].median()) if len(sub) else np.nan,
            }
    results["plume_4criteria_stratification"] = plume_strat

    # Southern non-plume LLSVP contrast (13 inside vs. 2 outside LLSVPs; exact permutation test)
    from itertools import combinations
    s_np = oc[(oc["plume_J21"] == 0) & (oc["lat_cmb_mean4"] <= 16.0) & oc["em_nd143144"].notna()]
    s_np_in = s_np.loc[s_np["dist_llsvp_mean4_km"] <= 500.0, "em_nd143144"].to_numpy()
    s_np_out = s_np.loc[s_np["dist_llsvp_mean4_km"] > 500.0, "em_nd143144"].to_numpy()
    obs_np_diff = float(s_np_out.mean() - s_np_in.mean())
    all_np = np.concatenate([s_np_in, s_np_out])
    n_np_tot, n_np_out = len(all_np), len(s_np_out)
    perm_diffs = np.array([
        all_np[list(idx)].mean() - np.delete(all_np, list(idx)).mean()
        for idx in combinations(range(n_np_tot), n_np_out)
    ], dtype=np.float64)
    results["southern_noplume_llsvp_contrast"] = {
        "n_in": int(len(s_np_in)),
        "n_out": int(len(s_np_out)),
        "mean_nd_in": float(s_np_in.mean()),
        "mean_nd_out": float(s_np_out.mean()),
        "diff_out_minus_in": obs_np_diff,
        "em_in_count": int((s_np_in <= 0.512630).sum()),
        "em_out_count": int((s_np_out <= 0.512630).sum()),
        "n_permutations": int(len(perm_diffs)),
        "exact_perm_p_1s": float(np.mean(perm_diffs >= obs_np_diff - 1e-15)),
        "exact_perm_p_2s": float(np.mean(np.abs(perm_diffs) >= abs(obs_np_diff) - 1e-15)),  # two-sided |diff| >= |obs_diff|
    }

    # =========================================================================
    # 5. PARTIAL CORRELATIONS (LATITUDE, LLSVP, BUOYANCY FLUX, SLABS) & MARGIN vs INTERIOR
    # =========================================================================
    partials = {}
    for target, tsign, tlabel in [
        ("em_nd143144", +1.0, "EM_low_Nd"),
        ("himu_pb206204", -1.0, "HIMU_high_Pb"),
        ("he34_max", -1.0, "Primordial_high_3He"),
    ]:
        # Note: tsign makes positive correlation mean "enriched in LLSVP (negative sz_2650)"
        sub = oc[[target, "sz_2650_cmb_mean4", "sz_2800_cmb_mean4", "vote_km_cmb_mean4",
                  "dist_llsvp_mean4_km", "lat_cmb_mean4", "buoyancy_flux_Mgs", "plume_J21",
                  "slab_all_100_mindeg_cmb", "slab_mtz_lt800_mindeg_surf", "slab_deep_base_ge2400_mindeg_cmb"]].dropna()
        y = sub[target].to_numpy()
        # Raw & partial correlations
        r_sz26, p_sz26 = spearmanr(y, sub["sz_2650_cmb_mean4"])
        r_vkm, p_vkm = spearmanr(y, sub["vote_km_cmb_mean4"])
        r_lat, p_lat = spearmanr(y, sub["lat_cmb_mean4"])
        r_q, p_q = spearmanr(y, sub["buoyancy_flux_Mgs"])
        r_slab, p_slab = spearmanr(y, sub["slab_all_100_mindeg_cmb"])

        r_sz26_lat, p_sz26_lat = partial_spearman(y, sub["sz_2650_cmb_mean4"].values, sub["lat_cmb_mean4"].values)
        r_sz26_lq, p_sz26_lq = partial_spearman(y, sub["sz_2650_cmb_mean4"].values, sub[["lat_cmb_mean4", "buoyancy_flux_Mgs"]].values)
        r_sz26_lqp, p_sz26_lqp = partial_spearman(y, sub["sz_2650_cmb_mean4"].values, sub[["lat_cmb_mean4", "buoyancy_flux_Mgs", "plume_J21"]].values)
        r_vkm_lat, p_vkm_lat = partial_spearman(y, sub["vote_km_cmb_mean4"].values, sub["lat_cmb_mean4"].values)
        r_lat_sz26, p_lat_sz26 = partial_spearman(y, sub["lat_cmb_mean4"].values, sub["sz_2650_cmb_mean4"].values)
        r_slab_sz26, p_slab_sz26 = partial_spearman(y, sub["slab_all_100_mindeg_cmb"].values, sub["sz_2650_cmb_mean4"].values)
        r_q_sz26, p_q_sz26 = partial_spearman(y, sub["buoyancy_flux_Mgs"].values, sub["sz_2650_cmb_mean4"].values)

        partials[tlabel] = {
            "n": int(len(sub)),
            "raw_rho_sz2650": float(r_sz26), "raw_p_sz2650": float(p_sz26),
            "partial_sz2650_ctrl_lat": {"rho": r_sz26_lat, "p": p_sz26_lat},
            "partial_sz2650_ctrl_lat_Q": {"rho": r_sz26_lq, "p": p_sz26_lq},
            "partial_sz2650_ctrl_lat_Q_plume": {"rho": r_sz26_lqp, "p": p_sz26_lqp},
            "raw_rho_voteKM": float(r_vkm), "raw_p_voteKM": float(p_vkm),
            "partial_voteKM_ctrl_lat": {"rho": r_vkm_lat, "p": p_vkm_lat},
            "raw_rho_lat": float(r_lat), "raw_p_lat": float(p_lat),
            "partial_lat_ctrl_sz2650": {"rho": r_lat_sz26, "p": p_lat_sz26},
            "raw_rho_Q": float(r_q), "raw_p_Q": float(p_q),
            "partial_Q_ctrl_sz2650": {"rho": r_q_sz26, "p": p_q_sz26},
            "raw_rho_slab_all": float(r_slab), "raw_p_slab_all": float(p_slab),
            "partial_slab_all_ctrl_sz2650": {"rho": r_slab_sz26, "p": p_slab_sz26},
        }
    results["partial_correlations"] = partials

    # Margin vs interior test strictly within LLSVPs (dist_llsvp <= 500 km AND vote_km >= 6)
    margin_test = {}
    for ltag, lsub in [("dist_le_500", oc[oc["dist_llsvp_mean4_km"] <= 500]), ("vote_km_ge_6", oc[oc["vote_km_cmb_mean4"] >= 6])]:
        margin_test[ltag] = {}
        for col in ["em_nd143144", "himu_pb206204", "he34_max"]:
            s = lsub[[col, "dist_llsvp_mean4_km", "dist_km6_cmb_mean4", "sz_2800_cmb_mean4"]].dropna()
            r_sd, p_sd = spearmanr(s[col], s["dist_llsvp_mean4_km"])
            r_ad, p_ad = spearmanr(s[col], np.abs(s["dist_llsvp_mean4_km"]))
            r_k6, p_k6 = spearmanr(s[col], np.abs(s["dist_km6_cmb_mean4"]))
            margin_test[ltag][col] = {
                "n": int(len(s)),
                "signed_dist_J21": {"rho": float(r_sd), "p": float(p_sd)},
                "abs_margin_dist_J21": {"rho": float(r_ad), "p": float(p_ad)},
                "abs_margin_dist_KM6": {"rho": float(r_k6), "p": float(p_k6)},
            }
    results["margin_vs_interior_within_llsvp"] = margin_test

    # 4-Class comparison (EM-only, HIMU-only, Both, Depleted)
    sub4 = oc[m_both].copy()
    sub4["chem_class"] = "Depleted"
    sub4.loc[(sub4["em_nd143144"] <= 0.512630) & (sub4["himu_pb206204"] < 20.0), "chem_class"] = "EM_only"
    sub4.loc[(sub4["em_nd143144"] > 0.512630) & (sub4["himu_pb206204"] >= 20.0), "chem_class"] = "HIMU_only"
    sub4.loc[(sub4["em_nd143144"] <= 0.512630) & (sub4["himu_pb206204"] >= 20.0), "chem_class"] = "Both_EM_HIMU"
    class_stats = {}
    for cls, g in sub4.groupby("chem_class"):
        class_stats[cls] = {
            "n": int(len(g)),
            "hotspots": g["abbr"].tolist(),
            "med_dist_llsvp_km": float(g["dist_llsvp_mean4_km"].median()),
            "med_sz_2650": float(g["sz_2650_cmb_mean4"].median()),
            "med_lat_cmb": float(g["lat_cmb_mean4"].median()),
            "med_Q_Mgs": float(g["buoyancy_flux_Mgs"].median()),
            "mean_Q_Mgs": float(g["buoyancy_flux_Mgs"].mean()),
            "med_he34": float(g["he34_max"].median()) if g["he34_max"].notna().any() else np.nan,
        }
    # Explicit Mann-Whitney test of buoyancy flux Q: EM_only vs HIMU_only & EM vs non-EM & HIMU vs non-HIMU
    q_em_only = sub4.loc[sub4["chem_class"] == "EM_only", "buoyancy_flux_Mgs"]
    q_hi_only = sub4.loc[sub4["chem_class"] == "HIMU_only", "buoyancy_flux_Mgs"]
    q_dep     = sub4.loc[sub4["chem_class"] == "Depleted", "buoyancy_flux_Mgs"]
    class_stats["MW_Q_EMonly_vs_HIMUonly_p"] = float(mannwhitneyu(q_em_only, q_hi_only).pvalue)
    class_stats["MW_Q_EMonly_vs_Depleted_p"] = float(mannwhitneyu(q_em_only, q_dep).pvalue)
    class_stats["MW_Q_HIMUonly_vs_Depleted_p"] = float(mannwhitneyu(q_hi_only, q_dep).pvalue)
    results["four_class_summary"] = class_stats

    # =========================================================================
    # 6. ATLAS OF THE UNDERWORLD DEPTH- & AGE-STRATIFIED SLAB TESTS
    # =========================================================================
    slab_tests = {}
    for tname in slab_subsets:
        col_c = f"slab_{tname}_mindeg_cmb"
        col_s = f"slab_{tname}_mindeg_surf"
        r_nd_c, p_nd_c = spearmanr(y_nd, oc.loc[m_nd, col_c])
        r_pb_c, p_pb_c = spearmanr(y_pb, oc.loc[m_pb, col_c])
        r_nd_s, p_nd_s = spearmanr(y_nd, oc.loc[m_nd, col_s])
        r_pb_s, p_pb_s = spearmanr(y_pb, oc.loc[m_pb, col_s])
        # Partial controlling for sz_2650
        r_nd_p, p_nd_p = partial_spearman(y_nd, oc.loc[m_nd, col_c].values, oc.loc[m_nd, "sz_2650_cmb_mean4"].values)
        r_pb_p, p_pb_p = partial_spearman(y_pb, oc.loc[m_pb, col_c].values, oc.loc[m_pb, "sz_2650_cmb_mean4"].values)
        slab_tests[tname] = {
            "n_slabs": int(len(slab_subsets[tname])),
            "cmb_Nd_rho": float(r_nd_c), "cmb_Nd_p": float(p_nd_c),
            "cmb_Pb_rho": float(r_pb_c), "cmb_Pb_p": float(p_pb_c),
            "surf_Nd_rho": float(r_nd_s), "surf_Nd_p": float(p_nd_s),
            "surf_Pb_rho": float(r_pb_s), "surf_Pb_p": float(p_pb_s),
            "cmb_Nd_ctrl_LLSVP": {"rho": r_nd_p, "p": p_nd_p},
            "cmb_Pb_ctrl_LLSVP": {"rho": r_pb_p, "p": p_pb_p},
        }
    results["atlas_slab_tests"] = slab_tests

    # =========================================================================
    # 7. SAMPLING-CONTROLLED ULVZ TESTS (YU & GARNERO 2018)
    # =========================================================================
    ulvz_res = {}
    for tag in ["cmb", "surf"]:
        ulvz_res[tag] = {}
        for rdeg in [3, 5, 8, 10]:
            samp = oc[oc[f"ulvz_samp_{tag}_{rdeg}"] == 1]
            yes = samp[f"ulvz_yes_{tag}_{rdeg}"] == 1
            # HIMU
            sp = samp[samp["himu_pb206204"].notna()]
            yp = yes.loc[sp.index]
            hi = sp["himu_pb206204"] >= 20.0
            a, b = int((hi & yp).sum()), int((hi & ~yp).sum())
            c, d = int((~hi & yp).sum()), int((~hi & ~yp).sum())
            _, pf_hi = fisher_exact([[a, b], [c, d]])
            vy = sp.loc[yp, "himu_pb206204"]; vn = sp.loc[~yp, "himu_pb206204"]
            p_mw_hi = float(mannwhitneyu(vy, vn).pvalue) if (len(vy) >= 2 and len(vn) >= 2) else np.nan
            # EM
            sn = samp[samp["em_nd143144"].notna()]
            yn = yes.loc[sn.index]
            em = sn["em_nd143144"] <= 0.512630
            ae, be = int((em & yn).sum()), int((em & ~yn).sum())
            ce, de = int((~em & yn).sum()), int((~em & ~yn).sum())
            _, pf_em = fisher_exact([[ae, be], [ce, de]])
            vye = sn.loc[yn, "em_nd143144"]; vne = sn.loc[~yn, "em_nd143144"]
            p_mw_em = float(mannwhitneyu(vye, vne).pvalue) if (len(vye) >= 2 and len(vne) >= 2) else np.nan
            ulvz_res[tag][f"r_{rdeg}deg"] = {
                "n_sampled_total": int(len(samp)),
                "frac_himu_sampled": float(len(sp[hi]) / max(1, (oc["himu_pb206204"] >= 20.0).sum())),
                "HIMU20_yes": a, "HIMU20_sampled": a+b, "nonHIMU_yes": c, "nonHIMU_sampled": c+d,
                "HIMU_fisher_p": float(pf_hi), "HIMU_MW_p": p_mw_hi,
                "HIMU_medPb_yes": float(vy.median()) if len(vy) else np.nan,
                "HIMU_medPb_no": float(vn.median()) if len(vn) else np.nan,
                "EM_yes": ae, "EM_sampled": ae+be, "nonEM_yes": ce, "nonEM_sampled": ce+de,
                "EM_fisher_p": float(pf_em), "EM_MW_p": p_mw_em,
            }
    results["ulvz_sampling_controlled"] = ulvz_res

    # =========================================================================
    # 8. LEAVE-ONE-HOTSPOT-OUT JACKKNIFE & JACKSON 2018 (NO-BERMUDA) CHECK
    # =========================================================================
    loo_em, loo_hi, loo_del = [], [], []
    key_drop = {}
    for i in range(len(oc)):
        ab = oc.loc[i, "abbr"]
        keep = np.ones(len(oc), dtype=bool); keep[i] = False
        mn = m_nd & keep; mp = m_pb & keep; mb = m_both & keep
        a_em = float(spearmanr(oc.loc[mn, "em_nd143144"], oc.loc[mn, "sz_2650_cmb_mean4"]).statistic)
        a_hi = float(-spearmanr(oc.loc[mp, "himu_pb206204"], oc.loc[mp, "sz_2650_cmb_mean4"]).statistic)
        a_em_b = float(spearmanr(oc.loc[mb, "em_nd143144"], oc.loc[mb, "sz_2650_cmb_mean4"]).statistic)
        a_hi_b = float(-spearmanr(oc.loc[mb, "himu_pb206204"], oc.loc[mb, "sz_2650_cmb_mean4"]).statistic)
        loo_em.append(a_em); loo_hi.append(a_hi); loo_del.append(a_em_b - a_hi_b)
        if ab in ("BE", "BG", "SH", "MD", "TR", "SA", "HW", "IC"):
            p_hi = float(spearmanr(oc.loc[mp, "himu_pb206204"], oc.loc[mp, "sz_2650_cmb_mean4"]).pvalue)
            key_drop[ab] = {"hotspot": oc.loc[i, "hotspot"], "A_EM_sz2650": a_em, "A_HIMU_sz2650": a_hi, "p_HIMU_sz2650": p_hi, "Delta_A": a_em_b - a_hi_b}
    # Also drop BOTH Bermuda and Baja simultaneously (all far-from-LLSVP HIMU!)
    keep_no_bb = ~oc["abbr"].isin(["BE", "BG"]).to_numpy()
    mn = m_nd & keep_no_bb; mp = m_pb & keep_no_bb; mb = m_both & keep_no_bb
    key_drop["drop_BE_and_BG"] = {
        "A_EM_sz2650": float(spearmanr(oc.loc[mn, "em_nd143144"], oc.loc[mn, "sz_2650_cmb_mean4"]).statistic),
        "A_HIMU_sz2650": float(-spearmanr(oc.loc[mp, "himu_pb206204"], oc.loc[mp, "sz_2650_cmb_mean4"]).statistic),
        "p_HIMU_sz2650": float(spearmanr(oc.loc[mp, "himu_pb206204"], oc.loc[mp, "sz_2650_cmb_mean4"]).pvalue),
        "Delta_A": float(spearmanr(oc.loc[mb, "em_nd143144"], oc.loc[mb, "sz_2650_cmb_mean4"]).statistic + spearmanr(oc.loc[mb, "himu_pb206204"], oc.loc[mb, "sz_2650_cmb_mean4"]).statistic),
    }
    results["leave_one_out_jackknife"] = {
        "A_EM_range": [float(np.min(loo_em)), float(np.max(loo_em))],
        "A_HIMU_range": [float(np.min(loo_hi)), float(np.max(loo_hi))],
        "Delta_A_range": [float(np.min(loo_del)), float(np.max(loo_del))],
        "key_drops": key_drop,
    }

    # =========================================================================
    # 9. STRACKE ET AL. (2022) 4,549-SAMPLE OIB ROBUSTNESS (RAREFIED + SAMPLE-LEVEL)
    # =========================================================================
    st_hot = oc[oc["stracke_n_pb"].notna()].copy()
    w_q = st_hot["buoyancy_flux_Mgs"].to_numpy()
    w_q = w_q / w_q.sum()
    stracke_metrics = {}
    for col in [
        "stracke_nd_min", "stracke_nd_q05", "stracke_nd_q10", "stracke_nd_med",
        "stracke_nd_rare10_min", "stracke_nd_rare20_min", "stracke_em_frac",
        "stracke_pb_max", "stracke_pb_q95", "stracke_pb_q90", "stracke_pb_med",
        "stracke_pb_rare10_max", "stracke_pb_rare20_max", "stracke_himu_frac_195", "stracke_himu_frac_200", "stracke_himu_frac_205",
    ]:
        s = st_hot[[col, "sz_2650_cmb_mean4", "dist_llsvp_mean4_km", "lat_cmb_mean4", "buoyancy_flux_Mgs"]].dropna()
        r_s, p_s = spearmanr(s[col], s["sz_2650_cmb_mean4"])
        r_l, p_l = spearmanr(s[col], s["lat_cmb_mean4"])
        r_q, p_q = spearmanr(s[col], s["buoyancy_flux_Mgs"])
        stracke_metrics[col] = {
            "n_hotspots": int(len(s)),
            "rho_sz2650": float(r_s), "p_sz2650": float(p_s),
            "rho_lat": float(r_l), "p_lat": float(p_l),
            "rho_Q": float(r_q), "p_Q": float(p_q),
        }
    # Prevalence & trace element geochemistry on full 4,549 OIB samples
    st_prev = {
        "n_samples_total": int(len(st_raw)),
        "n_hotspots_matched": int(len(st_hot)),
        "unweighted_EM_frac": float((st_raw["iso143Nd144Nd"] <= 0.512630).mean()),
        "unweighted_HIMU20_frac": float((st_raw["iso206Pb204Pb"] >= 20.0).mean()),
        "unweighted_HIMU205_frac": float((st_raw["iso206Pb204Pb"] >= 20.5).mean()),
        "flux_weighted_EM_frac": float((w_q * st_hot["stracke_em_frac"]).sum()),
        "flux_weighted_HIMU20_frac": float((w_q * st_hot["stracke_himu_frac_200"]).sum()),
        "flux_weighted_HIMU205_frac": float((w_q * st_hot["stracke_himu_frac_205"]).sum()),
        "equal_hotspot_EM_frac": float(st_hot["stracke_em_frac"].mean()),
        "equal_hotspot_HIMU20_frac": float(st_hot["stracke_himu_frac_200"].mean()),
        "equal_hotspot_HIMU205_frac": float(st_hot["stracke_himu_frac_205"].mean()),
    }
    trace_chem = {}
    for cname, mask in [
        ("EM_samples", (st_raw["iso143Nd144Nd"] <= 0.512630) & (st_raw["iso206Pb204Pb"] < 20.0)),
        ("HIMU_samples", (st_raw["iso206Pb204Pb"] >= 20.0) & (st_raw["iso143Nd144Nd"] > 0.512630)),
        ("HIMU_extreme", st_raw["iso206Pb204Pb"] >= 20.5),
        ("Depleted_OIB", (st_raw["iso143Nd144Nd"] > 0.512630) & (st_raw["iso206Pb204Pb"] < 20.0)),
    ]:
        g = st_raw[mask]
        nb_u = (g["NB"] / g["U"]).replace([np.inf, -np.inf], np.nan).dropna()
        ce_pb = (g["CE"] / g["PB"]).replace([np.inf, -np.inf], np.nan).dropna()
        trace_chem[cname] = {
            "n": int(len(g)),
            "med_TiO2": float(g["TIO2"].median()),
            "med_Nb_U": float(nb_u.median()),
            "med_Ce_Pb": float(ce_pb.median()),
            "med_208star_206star": float(g["pb208star_206star"].median()),
        }
    results["stracke2022_robustness"] = {
        "prevalence": st_prev,
        "trace_geochemistry": trace_chem,
        "hotspot_correlations": stracke_metrics,
    }

    # Save enriched oceanic hotspot table + JSON results
    oc.to_csv(os.path.join(RES_DIR, "oceanic_hotspots_enriched.csv"), index=False)
    out_json = os.path.join(RES_DIR, "spatial_stats.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)

    elapsed = time.time() - t0
    print(f"Completed run_spatial_stats.py in {elapsed:.1f}s -> {out_json}")

    # Print crisp verification summary
    print("\n=== SUMMARY: TEST A (ABSOLUTE LLSVP PLACEMENT, N_rot=100,000) ===")
    for g in ["ALL_OCEANIC", "EM_all", "EM_only", "HIMU_ge20", "HIMU_only", "HIMU_ge205", "DEPLETED" if "DEPLETED" in test_a_summary else "Depleted", "PLUME_J21_HIMU", "NOPLUME_J21_HIMU"]:
        r = test_a_summary[g]
        print(f"  {g:18s} (N={r['n']:2d}): in_LLSVP={100*r['in_llsvp_v6_frac']:5.1f}% (p_SO3={r['p_SO3_frac_100k']:.4f}) | mean_sz2650={r['mean_sz_2650']:+.2f} (p_SO3={r['p_SO3_sz2650_100k']:.5f})")

    print("\n=== SUMMARY: TEST B (CONDITIONAL & PAIRED DIFF, N_rot=100,000 & ZONAL) ===")
    for k in ["sz_2000", "sz_2650", "sz_2800", "sz_lm", "vote_km", "dist_km6", "slab_all", "slab_mtz", "slab_deep"]:
        r = test_b_summary[k]
        print(f"  {k:10s} | A_EM={r['A_EM']:+.3f} (p_SO3_1s={r['p_SO3_EM_1s_100k']:.4f}, 2s={r['p_SO3_EM_2s_100k']:.4f}, Zonal_2s={r['p_zonal_EM_2s']:.4f}) | A_HIMU={r['A_HIMU']:+.3f} (p_SO3_2s={r['p_SO3_HIMU_2s_100k']:.4f}) | Delta={r['Delta_A']:+.3f} (p_SO3_1s={r['p_SO3_Delta_1s_100k']:.4f}, 2s={r['p_SO3_Delta_2s_100k']:.4f})")

    print("\n=== SUMMARY: SO(3) CONVERGENCE LADDER (sz_2650) ===")
    for nr in LADDER:
        c = conv_ladder["sz_2650"][str(nr)]
        print(f"  N_rot={nr:6d}: p_EM_1s={c['p_EM_1s']:.5f}, p_EM_2s={c['p_EM_2s']:.5f}, p_HIMU_2s={c['p_HIMU_2s']:.5f}, p_Delta_1s={c['p_Delta_1s']:.5f}, null_EM_sd={c['null_EM_sd']:.5f}")

    print("\n=== SUMMARY: LEAVE-ONE-OUT & DROP BE+BG ===")
    print("  Jackknife ranges:", results["leave_one_out_jackknife"]["A_EM_range"], results["leave_one_out_jackknife"]["A_HIMU_range"], results["leave_one_out_jackknife"]["Delta_A_range"])
    print("  Drop BE & BG:", results["leave_one_out_jackknife"]["key_drops"]["drop_BE_and_BG"])

if __name__ == "__main__":
    main()
