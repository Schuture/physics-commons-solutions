#!/usr/bin/env python3
"""
Self-contained reproduction script for PC-002790:
"Statistical reality and physical origin of gigaparsec-scale gamma-ray burst structures (HCBGW & GGR)"

Reads only local data files in the same directory:
  - grb542.dat (exact N=542 spectroscopic GRB catalog from Horvath+2024/2025/2026)
  - swift_grb_2026_clean.csv (N=2044 Swift GRBs through Oct 2026, 428 clean spec-z, 52 post-Aug-2022)
  - GRB262z04s45U262.csv & GRB280z04mr5csak280.csv (Horvath et al. 2026 quasi-cubic 3D coordinates from GRBSpherical2025)

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 reproduce_pc002790.py --pillar all
  (or --pillar 1, --pillar 2, --pillar 2_exact, --pillar 2_l001, --pillar 3_diag, --pillar 345 individually; use --merge to update an existing JSON)
"""
import argparse, csv, json, os, time
import numpy as np
import healpy as hp
from numba import njit, prange
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import spherical_jn, eval_legendre
from scipy.stats import (
    binom, binomtest, chi2, fisher_exact, hypergeom, ks_2samp, kstest, mannwhitneyu, norm
)
from astropy.coordinates import SkyCoord
import astropy.units as u

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

HERE = os.path.dirname(os.path.abspath(__file__))

# ==============================================================================
# DATA LOADERS (LOCAL SELF-CONTAINED)
# ==============================================================================
def load_grb542():
    return np.loadtxt(os.path.join(HERE, "grb542.dat"))


def load_swift_clean():
    rows = []
    with open(os.path.join(HERE, "swift_grb_2026_clean.csv"), newline="") as f:
        for r in csv.DictReader(f):
            zs = float(r["z_spec"]) if r["z_spec"] != "" else np.nan
            rows.append((
                r["grb"], int(r["yymmdd"]), float(r["ra_deg"]), float(r["dec_deg"]),
                float(r["l_deg"]), float(r["b_deg"]), float(r["elat_deg"]), zs, r["tel_hemi"]
            ))
    l_deg = np.array([x[4] for x in rows])
    b_deg = np.array([x[5] for x in rows])
    lr, br = np.deg2rad(l_deg), np.deg2rad(b_deg)
    xyz = np.column_stack([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)])
    return {
        "grb": [x[0] for x in rows],
        "yymmdd": np.array([x[1] for x in rows], dtype=np.int32),
        "ra": np.array([x[2] for x in rows]),
        "dec": np.array([x[3] for x in rows]),
        "l": l_deg, "b": b_deg,
        "elat": np.array([x[6] for x in rows]),
        "z_spec": np.array([x[7] for x in rows]),
        "tel_hemi": np.array([x[8] for x in rows]),
        "xyz": xyz,
    }


# ==============================================================================
# PILLAR 1: SPHERICAL-CAP (n, A) EXACT REPLICATION & GLOBAL LEE
# ==============================================================================
@njit
def filter_maximal_bitsets(bits_u64, counts):
    M, W = bits_u64.shape
    keep = np.empty(M, dtype=np.int32)
    nkeep = 0
    for i in range(M):
        ci = counts[i]
        is_sub = False
        for k in range(nkeep):
            j = keep[k]
            if counts[j] <= ci:
                break
            sub_ok = True
            for w in range(W):
                if (bits_u64[i, w] & bits_u64[j, w]) != bits_u64[i, w]:
                    sub_ok = False
                    break
            if sub_ok:
                is_sub = True
                break
        if not is_sub:
            keep[nkeep] = i
            nkeep += 1
    return keep[:nkeep]


def build_maximal_caps(xyz, nside, cap_vals):
    npix = hp.nside2npix(nside)
    hx, hy, hz = hp.pix2vec(nside, np.arange(npix), nest=True)
    dots = xyz @ np.vstack([hx, hy, hz])
    N = xyz.shape[0]
    nwords = (N + 63) // 64
    pad = nwords * 64 - N
    cap_group_start = [0]; caps_offsets = [0]; caps_members = []
    for cap in cap_vals:
        inside = (dots >= (1.0 - cap / 2.0))
        ins_pad = np.vstack([inside, np.zeros((pad, npix), dtype=bool)]) if pad > 0 else inside
        pb = np.packbits(ins_pad.T, axis=1, bitorder="little")
        u64 = np.ascontiguousarray(pb).view(np.uint64)
        u64_uniq, uidx = np.unique(u64, axis=0, return_index=True)
        cnts = inside[:, uidx].sum(axis=0).astype(np.int32)
        ord_desc = np.argsort(-cnts)
        keep = filter_maximal_bitsets(np.ascontiguousarray(u64_uniq[ord_desc]), np.ascontiguousarray(cnts[ord_desc]))
        uidx_s = uidx[ord_desc]
        for k in keep:
            mem = np.flatnonzero(inside[:, uidx_s[k]]).astype(np.int32)
            if len(mem) >= 2:
                caps_members.append(mem)
                caps_offsets.append(caps_offsets[-1] + len(mem))
        cap_group_start.append(len(caps_offsets) - 1)
    mf = np.concatenate(caps_members) if caps_members else np.empty(0, dtype=np.int32)
    return np.array(cap_group_start, np.int32), np.array(caps_offsets, np.int32), mf


@njit
def compute_K_exact(rank_of_grb, N, n_max, cap_group_start, caps_offsets, members_flat):
    ncap = len(cap_group_start) - 1
    K_out = np.zeros((n_max - 1, ncap), dtype=np.int16)
    mask_buf = np.zeros(N, dtype=np.uint8)
    arr = np.empty(N, dtype=np.int32)
    min_span = np.empty(N + 2, dtype=np.int32)
    tmp_K = np.empty(n_max + 1, dtype=np.int32)
    for ci in range(ncap):
        for c in range(N + 2):
            min_span[c] = N + 1
        for s in range(cap_group_start[ci], cap_group_start[ci + 1]):
            o0, o1 = caps_offsets[s], caps_offsets[s + 1]
            m = o1 - o0
            if m < 2:
                continue
            if m >= 24:
                for j in range(o0, o1):
                    mask_buf[rank_of_grb[members_flat[j]]] = 1
                cnt = 0
                for r in range(N):
                    if mask_buf[r]:
                        arr[cnt] = r; mask_buf[r] = 0; cnt += 1
            else:
                for j in range(m):
                    val = rank_of_grb[members_flat[o0 + j]]
                    k = j - 1
                    while k >= 0 and arr[k] > val:
                        arr[k + 1] = arr[k]; k -= 1
                    arr[k + 1] = val
            c_top = m if m < n_max else n_max
            for c in range(c_top, 1, -1):
                ms = min_span[c]
                if ms <= c:
                    break
                step = c - 1
                best_here = ms if ms <= n_max + 1 else n_max + 1
                for i in range(m - step):
                    sp = arr[i + step] - arr[i] + 1
                    if sp < best_here:
                        best_here = sp
                if best_here < ms:
                    min_span[c] = best_here
        for n in range(n_max + 1):
            tmp_K[n] = 0
        for c in range(2, N + 1):
            sp = min_span[c]
            if sp <= n_max and c > tmp_K[sp]:
                tmp_K[sp] = c
        cur = 0
        for n in range(2, n_max + 1):
            if tmp_K[n] > cur:
                cur = tmp_K[n]
            K_out[n - 2, ci] = cur
    return K_out


@njit(parallel=True)
def run_mc_caps(N, n_max, n_mc, seed, cgs, co, mf, bootstrap_with_repl=False):
    ncap = len(cgs) - 1
    out = np.empty((n_mc, n_max - 1, ncap), dtype=np.int16)
    for t in prange(n_mc):
        state = np.uint64(seed) + np.uint64(t + 1) * np.uint64(0x9E3779B97F4A7C15)
        if not bootstrap_with_repl:
            perm = np.arange(N, dtype=np.int32)
            for i in range(N - 1, 0, -1):
                state = state + np.uint64(0x9E3779B97F4A7C15)
                z = state
                z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                z = z ^ (z >> np.uint64(31))
                j = int(z % np.uint64(i + 1))
                tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp
            K = compute_K_exact(perm, N, n_max, cgs, co, mf)
        else:
            keys = np.empty(N, dtype=np.uint64)
            for i in range(N):
                state = state + np.uint64(0x9E3779B97F4A7C15)
                z = state
                z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                z = z ^ (z >> np.uint64(31))
                z_idx = z % np.uint64(N)
                state = state + np.uint64(0x9E3779B97F4A7C15)
                z2 = state
                z2 = (z2 ^ (z2 >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                z2 = (z2 ^ (z2 >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                z2 = z2 ^ (z2 >> np.uint64(31))
                keys[i] = (z_idx << np.uint64(32)) | (z2 & np.uint64(0xFFFFFFFF))
            order = np.argsort(keys)
            rank_arr = np.empty(N, dtype=np.int32)
            for r in range(N):
                rank_arr[order[r]] = r
            K = compute_K_exact(rank_arr, N, n_max, cgs, co, mf)
        for ni in range(n_max - 1):
            for ci in range(ncap):
                out[t, ni, ci] = K[ni, ci]
    return out


def eval_cap_lee(K_obs, K_mc, cap_vals):
    n_mc, n_rows, n_cols = K_mc.shape
    min_p_mc = np.ones(n_mc, dtype=np.float64)
    p_pw = np.ones((n_rows, n_cols), dtype=np.float64)
    p_pw_raw = np.ones((n_rows, n_cols), dtype=np.float64)
    denom = float(n_mc + 1)
    for ni in range(n_rows):
        for ci in range(n_cols):
            col = K_mc[:, ni, ci]; ko = int(K_obs[ni, ci])
            mx = max(int(col.max()), ko)
            cnts = np.bincount(col, minlength=mx + 1)
            p_pw_raw[ni, ci] = np.cumsum(cnts[::-1])[::-1][ko] / float(n_mc)
            cnts_p = cnts.copy(); cnts_p[ko] += 1
            surv_p = np.cumsum(cnts_p[::-1])[::-1] / denom
            p_pw[ni, ci] = surv_p[ko]
            min_p_mc = np.minimum(min_p_mc, surv_p[col])
    mi = np.unravel_index(np.argmin(p_pw), p_pw.shape)
    obs_min = float(p_pw[mi])
    p_wy = float((1 + np.sum(min_p_mc <= obs_min + 1e-15)) / denom)
    mu = K_mc.mean(axis=0); sd = np.maximum(K_mc.std(axis=0), 1e-6)
    Zo = (K_obs - mu) / sd
    zi = np.unravel_index(np.argmax(Zo), Zo.shape)
    zmax = float(Zo[zi])
    zmc = ((K_mc - mu[None, :, :]) / sd[None, :, :]).max(axis=(1, 2))
    pz = float((1 + np.sum(zmc >= zmax - 1e-12)) / denom)
    return {
        "n_mc": int(n_mc), "min_p_pw": obs_min, "min_p_pw_raw": float(p_pw_raw[mi]),
        "best_n": int(mi[0] + 2), "best_cap_pi": float(cap_vals[mi[1]]), "best_K": int(K_obs[mi]),
        "p_global_wy": p_wy, "eff_trials_wy": round(p_wy / max(obs_min, 1e-12), 2),
        "Z_max": round(zmax, 3), "Z_best_n": int(zi[0] + 2), "Z_best_cap_pi": float(cap_vals[zi[1]]),
        "p_global_Z": pz, "min_p_mc": min_p_mc, "zmc": zmc,
    }


def run_pillar1():
    t0 = time.time()
    d = load_grb542()
    nh = d[d[:, 3] >= 0]; nh = nh[np.argsort(nh[:, 0], kind="mergesort")]
    sh = d[d[:, 3] <= 0]; sh = sh[np.argsort(sh[:, 0], kind="mergesort")]
    xyz_nh, xyz_sh = nh[:, 1:4].astype(np.float64), sh[:, 1:4].astype(np.float64)
    N_nh, N_sh = len(xyz_nh), len(xyz_sh)
    cap01 = np.round(np.arange(0.02, 1.201, 0.01), 2)
    cap02 = np.round(np.arange(0.02, 1.201, 0.02), 2)
    cap04 = np.round(np.arange(0.02, 1.181, 0.04), 2)
    res = {}

    # Exact Horvath Nside=64, 119 caps (N_MC=500)
    cgs_n64, co_n64, mf_n64 = build_maximal_caps(xyz_nh, 64, cap01)
    cgs_s64, co_s64, mf_s64 = build_maximal_caps(xyz_sh, 64, cap01)
    Ko_n64 = compute_K_exact(np.arange(N_nh, dtype=np.int32), N_nh, 200, cgs_n64, co_n64, mf_n64)
    Ko_s64 = compute_K_exact(np.arange(N_sh, dtype=np.int32), N_sh, 120, cgs_s64, co_s64, mf_s64)
    Kmc_n64 = run_mc_caps(N_nh, 200, 500, 202601, cgs_n64, co_n64, mf_n64, False)
    Kmc_s64 = run_mc_caps(N_sh, 120, 500, 202602, cgs_s64, co_s64, mf_s64, False)
    rn24 = eval_cap_lee(Ko_n64[:119, :], Kmc_n64[:, :119, :], cap01)
    rn25 = eval_cap_lee(Ko_n64, Kmc_n64, cap01)
    rs24 = eval_cap_lee(Ko_s64, Kmc_s64, cap01)
    obs2 = min(rn24["min_p_pw"], rs24["min_p_pw"])
    p2_wy = float((1 + np.sum(np.minimum(rn24["min_p_mc"], rs24["min_p_mc"]) <= obs2 + 1e-15)) / 501.0)
    p2_z = float((1 + np.sum(np.maximum(rn24["zmc"], rs24["zmc"]) >= max(rn24["Z_max"], rs24["Z_max"]) - 1e-12)) / 501.0)
    for x in (rn24, rn25, rs24):
        x.pop("min_p_mc"); x.pop("zmc")
    def _spot(Ko, Kmc, n, ci):
        ko = int(Ko[n - 2, ci]); col = Kmc[:, n - 2, ci]
        return {"K": ko, "p_pw_raw": float(np.mean(col >= ko)), "p_pw_pool": float((1 + np.sum(col >= ko)) / (len(col) + 1)),
                "mc_mean": round(float(col.mean()), 2), "mc_std": round(float(col.std()), 2)}
    res["headline_pointwise_Nside64_119caps"] = {
        "NH_n5_A0.02pi": _spot(Ko_n64, Kmc_n64, 5, 0),
        "NH_n104_A0.62pi_HCBGW24": _spot(Ko_n64, Kmc_n64, 104, 60),
        "NH_n108_A0.62pi_HCBGW24": _spot(Ko_n64, Kmc_n64, 108, 60),
        "NH_n175_A0.72pi_HCBGW25": _spot(Ko_n64, Kmc_n64, 175, 70),
        "SH_n19_A0.14pi_GGR": _spot(Ko_s64, Kmc_s64, 19, 12),
        "SH_n71_A0.22pi_GGR_ext": _spot(Ko_s64, Kmc_s64, 71, 20),
    }
    res["exact_Nside64_119caps"] = {"NH24": rn24, "NH25": rn25, "SH24": rs24, "Both24_wy": p2_wy, "Both24_Z": p2_z}

    # N_MC convergence (500..2000) + bootstrap at Nside=32, 60 caps
    cgs_n32, co_n32, mf_n32 = build_maximal_caps(xyz_nh, 32, cap02)
    cgs_s32, co_s32, mf_s32 = build_maximal_caps(xyz_sh, 32, cap02)
    Ko_n32 = compute_K_exact(np.arange(N_nh, dtype=np.int32), N_nh, 200, cgs_n32, co_n32, mf_n32)
    Ko_s32 = compute_K_exact(np.arange(N_sh, dtype=np.int32), N_sh, 120, cgs_s32, co_s32, mf_s32)
    Kmc_n32 = run_mc_caps(N_nh, 200, 2000, 202611, cgs_n32, co_n32, mf_n32, False)
    Kmc_s32 = run_mc_caps(N_sh, 120, 2000, 202612, cgs_s32, co_s32, mf_s32, False)
    conv_nmc = []
    for m in [500, 1000, 2000]:
        a = eval_cap_lee(Ko_n32[:119, :], Kmc_n32[:m, :119, :], cap02)
        b = eval_cap_lee(Ko_n32, Kmc_n32[:m, :, :], cap02)
        c = eval_cap_lee(Ko_s32, Kmc_s32[:m, :, :], cap02)
        p2 = float((1 + np.sum(np.minimum(a["min_p_mc"], c["min_p_mc"]) <= min(a["min_p_pw"], c["min_p_pw"]) + 1e-15)) / (m + 1))
        conv_nmc.append({"N_MC": m, "NH24_wy": a["p_global_wy"], "NH24_Z": a["p_global_Z"],
                         "NH25_wy": b["p_global_wy"], "SH24_wy": c["p_global_wy"], "Both24_wy": p2})
    res["convergence_N_MC_Nside32"] = conv_nmc

    Kboot = run_mc_caps(N_nh, 200, 2000, 202699, cgs_n32, co_n32, mf_n32, True)
    rb24 = eval_cap_lee(Ko_n32[:119, :], Kboot[:, :119, :], cap02); rb24.pop("min_p_mc"); rb24.pop("zmc")
    rb25 = eval_cap_lee(Ko_n32, Kboot, cap02); rb25.pop("min_p_mc"); rb25.pop("zmc")
    res["bootstrap_with_repl"] = {"NH24": rb24, "NH25": rb25}

    # Nside convergence: 16, 32, 64, 128 (one step beyond 64!)
    conv_ns = []
    for ns in [16, 32, 64, 128]:
        cgs_x, co_x, mf_x = build_maximal_caps(xyz_nh, ns, cap04)
        Ko_x = compute_K_exact(np.arange(N_nh, dtype=np.int32), N_nh, 120, cgs_x, co_x, mf_x)
        Kmc_x = run_mc_caps(N_nh, 120, 500, 7777, cgs_x, co_x, mf_x, False)
        rx = eval_cap_lee(Ko_x, Kmc_x, cap04); rx.pop("min_p_mc"); rx.pop("zmc")
        rx["Nside"] = ns; rx["K_104_062"] = int(Ko_x[102, 15])
        conv_ns.append(rx)
    res["convergence_Nside"] = conv_ns

    # Limiting cases + exact bit-for-bit brute-force verification against all HEALPix pixels
    def _bf_check(xyz_, nmax_, seed_bf):
        npix16 = hp.nside2npix(16)
        hx16, hy16, hz16 = hp.pix2vec(16, np.arange(npix16), nest=True)
        dots16 = xyz_ @ np.vstack([hx16, hy16, hz16])
        caps_bf = np.array([0.02, 0.14, 0.22, 0.62, 0.72])
        cgs_b, co_b, mf_b = build_maximal_caps(xyz_, 16, caps_bf)
        N_ = len(xyz_)
        max_d = 0
        rng_b = np.random.default_rng(seed_bf)
        for perm_ in [np.arange(N_, dtype=np.int32), rng_b.permutation(N_).astype(np.int32)]:
            Kf = compute_K_exact(perm_, N_, nmax_, cgs_b, co_b, mf_b)
            order = np.argsort(perm_)
            for ci_, cv_ in enumerate(caps_bf):
                ins = (dots16[order] >= (1.0 - cv_ / 2.0)).astype(np.int16)
                csum = np.vstack([np.zeros((1, npix16), dtype=np.int16), np.cumsum(ins, axis=0)])
                for n_ in range(2, nmax_ + 1):
                    kb = int((csum[n_:] - csum[:-n_]).max())
                    d_ = abs(int(Kf[n_ - 2, ci_]) - kb)
                    if d_ > max_d: max_d = d_
        return max_d
    bf_max_diff = max(_bf_check(xyz_nh, 120, 101), _bf_check(xyz_nh, 200, 102),
                      _bf_check(xyz_sh, 120, 103), _bf_check(xyz_sh, 200, 104))

    rng = np.random.default_rng(12345)
    p_hyp = float(hypergeom.sf(68, N_nh, 136, 104))
    p_mc50 = float(np.mean([np.sum(rng.permutation(N_nh)[:104] < 136) >= 69 for _ in range(50000)]))
    ref = Kmc_n32[200:, :119, :]; mu_r = ref.mean(0); sd_r = np.maximum(ref.std(0), 1e-6)
    zref = ((ref - mu_r) / sd_r).max(axis=(1, 2))
    pnull = np.array([(1 + np.sum(zref >= float(((Kmc_n32[i, :119, :] - mu_r) / sd_r).max()))) / (len(ref) + 1) for i in range(200)])
    ks_s, ks_p = kstest(pnull, "uniform")
    res["limiting_cases"] = {
        "bruteforce_max_abs_diff_8cases": int(bf_max_diff),
        "hypergeom_exact": p_hyp, "hypergeom_mc50k": p_mc50,
        "null_mean_p": float(pnull.mean()), "null_frac_lt_005": float(np.mean(pnull < 0.05)),
        "null_frac_lt_010": float(np.mean(pnull < 0.10)), "null_ks_stat": float(ks_s), "null_ks_p": float(ks_p),
    }
    res["runtime_s"] = round(time.time() - t0, 1)
    return res


# ==============================================================================
# PILLAR 2: 3D VOLUMETRIC SPHERES (HORVATH & BAGOLY MAY 2026, arXiv:2604.13712)
# ==============================================================================
@njit
def build_hemi_grid(l_step, sign_z):
    coords = np.arange(-1.0, 1.0 + 1e-9, l_step)
    z_coords = np.arange(0.0, 1.0 + 1e-9, l_step) if sign_z > 0 else np.arange(-1.0, 0.0 + 1e-9, l_step)
    cnt = 0
    for x in coords:
        for y in coords:
            rxy2 = x * x + y * y
            if rxy2 > 1.0 + 1e-9: continue
            for z in z_coords:
                if rxy2 + z * z <= 1.0 + 1e-9: cnt += 1
    out = np.empty((cnt, 3), dtype=np.float64)
    k = 0
    for x in coords:
        for y in coords:
            rxy2 = x * x + y * y
            if rxy2 > 1.0 + 1e-9: continue
            for z in z_coords:
                if rxy2 + z * z <= 1.0 + 1e-9:
                    out[k, 0] = x; out[k, 1] = y; out[k, 2] = z; k += 1
    return out


@njit
def compute_KV_fast(grid, pts, dv_hemi, nV):
    M, N = grid.shape[0], pts.shape[0]
    K_max = np.zeros(nV, dtype=np.int16)
    r_max = (0.5 * nV * dv_hemi) ** (1.0 / 3.0)
    r2_max = r_max * r_max
    inv_dv = 2.0 / dv_hemi
    hist = np.empty(nV, dtype=np.int16)
    for m in range(M):
        gx, gy, gz = grid[m, 0], grid[m, 1], grid[m, 2]
        for v in range(nV): hist[v] = 0
        for i in range(N):
            dx = gx - pts[i, 0]; dy = gy - pts[i, 1]; dz = gz - pts[i, 2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 <= r2_max:
                val = d2 * np.sqrt(d2) * inv_dv
                idx = int(val)
                if val > 0.0 and val == float(idx): idx -= 1
                if idx < 0: idx = 0
                if idx < nV: hist[idx] += 1
        c = np.int16(0)
        for v in range(nV):
            c += hist[v]
            if c > K_max[v]: K_max[v] = c
    return K_max


@njit(parallel=True)
def run_mc_3d_fast(grid, xyz, r_vals, dv_hemi, nV, n_mc, seed, bootstrap_with_repl=False):
    N = xyz.shape[0]
    out = np.empty((n_mc, nV), dtype=np.int16)
    for t in prange(n_mc):
        state = np.uint64(seed) + np.uint64(t + 1) * np.uint64(0x9E3779B97F4A7C15)
        pts = np.empty((N, 3), dtype=np.float64)
        if not bootstrap_with_repl:
            perm = np.arange(N, dtype=np.int32)
            for i in range(N - 1, 0, -1):
                state = state + np.uint64(0x9E3779B97F4A7C15)
                z = state
                z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                z = z ^ (z >> np.uint64(31))
                j = int(z % np.uint64(i + 1))
                tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp
            for i in range(N):
                rv = r_vals[perm[i]]
                pts[i, 0] = xyz[i, 0] * rv; pts[i, 1] = xyz[i, 1] * rv; pts[i, 2] = xyz[i, 2] * rv
        else:
            for i in range(N):
                state = state + np.uint64(0x9E3779B97F4A7C15)
                z = state
                z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
                z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
                z = z ^ (z >> np.uint64(31))
                rv = r_vals[int(z % np.uint64(N))]
                pts[i, 0] = xyz[i, 0] * rv; pts[i, 1] = xyz[i, 1] * rv; pts[i, 2] = xyz[i, 2] * rv
        K = compute_KV_fast(grid, pts, dv_hemi, nV)
        for v in range(nV): out[t, v] = K[v]
    return out


def eval_3d_lee(K_obs, K_mc, V_grid, v_lo=0.001, v_hi=0.50):
    idxs = np.flatnonzero((V_grid >= v_lo - 1e-12) & (V_grid <= v_hi + 1e-12))
    so, sm = K_obs[idxs], K_mc[:, idxs]
    n_mc, nV = sm.shape; denom = float(n_mc + 1)
    min_p_mc = np.ones(n_mc); p_pw = np.ones(nV); p_pw_raw = np.ones(nV)
    for j in range(nV):
        col = sm[:, j]; ko = int(so[j]); mx = max(int(col.max()), ko)
        cnts = np.bincount(col, minlength=mx + 1)
        p_pw_raw[j] = np.cumsum(cnts[::-1])[::-1][ko] / float(n_mc)
        cp = cnts.copy(); cp[ko] += 1
        sp = np.cumsum(cp[::-1])[::-1] / denom
        p_pw[j] = sp[ko]; min_p_mc = np.minimum(min_p_mc, sp[col])
    bi = int(np.argmin(p_pw)); obs_min = float(p_pw[bi])
    p_wy = float((1 + np.sum(min_p_mc <= obs_min + 1e-15)) / denom)
    mu = sm.mean(0); sd = np.maximum(sm.std(0), 1e-6)
    Zo = (so - mu) / sd; zi = int(np.argmax(Zo)); zmax = float(Zo[zi])
    zmc = ((sm - mu[None, :]) / sd[None, :]).max(axis=1)
    pz = float((1 + np.sum(zmc >= zmax - 1e-12)) / denom)
    vb = float(V_grid[idxs[bi]])
    return {
        "n_mc": int(n_mc), "best_V_hemi": round(vb, 5), "best_R": round((0.5 * vb) ** (1.0 / 3.0), 4),
        "best_K": int(so[bi]), "best_MC_mean": round(float(mu[bi]), 2), "best_MC_std": round(float(sd[bi]), 2),
        "min_p_pw": obs_min, "min_p_pw_raw": float(p_pw_raw[bi]), "p_global_wy": p_wy,
        "eff_trials_wy": round(p_wy / max(obs_min, 1e-12), 2), "Z_max": round(zmax, 3), "p_global_Z": pz,
        "min_p_mc": min_p_mc, "zmc": zmc,
    }


def run_pillar2():
    t0 = time.time()
    d542 = load_grb542(); sw = load_swift_clean()
    nh = d542[d542[:, 3] >= 0]; nh = nh[np.argsort(nh[:, 0])]
    sh = d542[d542[:, 3] <= 0]; sh = sh[np.argsort(sh[:, 0])]
    z_nh, xyz_nh = nh[:, 0], nh[:, 1:4].astype(np.float64)
    z_sh, xyz_sh = sh[:, 0], sh[:, 1:4].astype(np.float64)
    r_nh = ((np.arange(len(z_nh)) + 0.5) / len(z_nh)) ** (1.0 / 3.0)
    r_sh = ((np.arange(len(z_sh)) + 0.5) / len(z_sh)) ** (1.0 / 3.0)
    dv = 0.001; nV = 500; V_main = np.arange(1, nV + 1) * dv
    res = {}

    # Main l=0.04 run (N_MC=2000, NH + SH)
    g_nh, g_sh = build_hemi_grid(0.04, +1), build_hemi_grid(0.04, -1)
    Ko_nh = compute_KV_fast(g_nh, xyz_nh * r_nh[:, None], dv, nV)
    Ko_sh = compute_KV_fast(g_sh, xyz_sh * r_sh[:, None], dv, nV)
    Kmc_nh = run_mc_3d_fast(g_nh, xyz_nh, r_nh, dv, nV, 2000, 202611, False)
    Kmc_sh = run_mc_3d_fast(g_sh, xyz_sh, r_sh, dv, nV, 2000, 202612, False)
    rn = eval_3d_lee(Ko_nh, Kmc_nh, V_main); rs = eval_3d_lee(Ko_sh, Kmc_sh, V_main)
    rn_band = eval_3d_lee(Ko_nh, Kmc_nh, V_main, 0.25, 0.35); rn_band.pop("min_p_mc"); rn_band.pop("zmc")
    p2_wy = float((1 + np.sum(np.minimum(rn["min_p_mc"], rs["min_p_mc"]) <= min(rn["min_p_pw"], rs["min_p_pw"]) + 1e-15)) / 2001.0)
    p2_z = float((1 + np.sum(np.maximum(rn["zmc"], rs["zmc"]) >= max(rn["Z_max"], rs["Z_max"]) - 1e-12)) / 2001.0)
    rn.pop("min_p_mc"); rn.pop("zmc"); rs.pop("min_p_mc"); rs.pop("zmc")
    # Identify exact best center at V_hemi=0.286 (R=0.52293) on l=0.04
    pts_nh = xyz_nh * r_nh[:, None]
    R286 = (0.5 * 0.286) ** (1.0 / 3.0)
    cnts_286 = np.sum(np.sum((g_nh[:, None, :] - pts_nh[None, :, :]) ** 2, axis=2) <= R286 ** 2, axis=1)
    ib_286 = int(np.argmax(cnts_286))
    best_center_l004 = [round(float(x), 4) for x in g_nh[ib_286]]
    res["main_l004_N2000"] = {"NH": rn, "SH": rs, "Both_wy": p2_wy, "Both_Z": p2_z,
                              "NH_band_V025_035": rn_band, "best_center_V0286_l004": best_center_l004,
                              "K_at_V0286_l004": int(cnts_286[ib_286])}
    # Null uniformity calibration (200 pseudo-nulls from Kmc_nh against remaining 1800)
    ref2 = Kmc_nh[200:]; mu2 = ref2.mean(0); sd2 = np.maximum(ref2.std(0), 1e-6)
    zref2 = ((ref2 - mu2) / sd2).max(axis=1)
    pnull2 = np.array([(1 + np.sum(zref2 >= float(((Kmc_nh[i] - mu2) / sd2).max()))) / (len(ref2) + 1) for i in range(200)])
    ks2_s, ks2_p = kstest(pnull2, "uniform")
    res["null_uniformity_calibration_l004"] = {
        "n_pseudo": 200, "mean_p_global": round(float(pnull2.mean()), 4),
        "frac_lt_005": round(float(np.mean(pnull2 < 0.05)), 4),
        "frac_lt_010": round(float(np.mean(pnull2 < 0.10)), 4),
        "ks_stat": round(float(ks2_s), 4), "ks_p": round(float(ks2_p), 4),
    }

    # N_MC convergence up to 10,000 at l=0.05 (one size beyond 5,000!)
    g05 = build_hemi_grid(0.05, +1)
    Ko05 = compute_KV_fast(g05, xyz_nh * r_nh[:, None], dv, nV)
    Kmc05 = run_mc_3d_fast(g05, xyz_nh, r_nh, dv, nV, 10000, 999001, False)
    res["convergence_N_MC_l005"] = []
    for m in [500, 1000, 2000, 5000, 10000]:
        rm = eval_3d_lee(Ko05, Kmc05[:m], V_main); rm.pop("min_p_mc"); rm.pop("zmc")
        res["convergence_N_MC_l005"].append(rm)

    # Grid-spacing convergence l in {0.08, 0.06, 0.05, 0.04, 0.03} (one size beyond 0.04!)
    res["convergence_grid_spacing"] = []
    for ls in [0.08, 0.06, 0.05, 0.04, 0.03]:
        gl = build_hemi_grid(ls, +1)
        Kol = compute_KV_fast(gl, xyz_nh * r_nh[:, None], dv, nV)
        nmc = 1000 if ls == 0.03 else 2000
        Kmcl = run_mc_3d_fast(gl, xyz_nh, r_nh, dv, nV, nmc, 202677, False)
        rl = eval_3d_lee(Kol, Kmcl, V_main); rl.pop("min_p_mc"); rl.pop("zmc")
        rl["l_step"] = ls; rl["M_grid"] = int(len(gl)); rl["K_obs_at_V0286"] = int(Kol[285])
        res["convergence_grid_spacing"].append(rl)

    # Small-scale SH 4-burst cluster, bootstrap with replacement, lognorm radial transform
    g_shf = build_hemi_grid(0.03, -1); V_sm = np.arange(1, 101) * 0.0001
    Ko_sm = compute_KV_fast(g_shf, xyz_sh * r_sh[:, None], 0.0001, 100)
    Kmc_sm = run_mc_3d_fast(g_shf, xyz_sh, r_sh, 0.0001, 100, 2000, 202633, False)
    rsm = eval_3d_lee(Ko_sm, Kmc_sm, V_sm, 0.0001, 0.010); rsm.pop("min_p_mc"); rsm.pop("zmc")
    res["SH_small_scale"] = rsm

    Kboot = run_mc_3d_fast(g_nh, xyz_nh, r_nh, dv, nV, 2000, 202644, True)
    rbt = eval_3d_lee(Ko_nh, Kboot, V_main); rbt.pop("min_p_mc"); rbt.pop("zmc")
    res["NH_bootstrap_with_repl"] = rbt

    r_ln = norm.cdf(np.log(z_nh), np.log(z_nh).mean(), np.log(z_nh).std()) ** (1.0 / 3.0)
    Ko_ln = compute_KV_fast(g_nh, xyz_nh * r_ln[:, None], dv, nV)
    Kmc_ln = run_mc_3d_fast(g_nh, xyz_nh, r_ln, dv, nV, 2000, 202655, False)
    rln = eval_3d_lee(Ko_ln, Kmc_ln, V_main); rln.pop("min_p_mc"); rln.pop("zmc")
    res["NH_lognorm_radial"] = rln

    # Stratified (|b| x Dec) non-factorizable shuffle check at l=0.05
    l_nh = np.rad2deg(np.arctan2(xyz_nh[:, 1], xyz_nh[:, 0])) % 360.0
    b_nh = np.rad2deg(np.arcsin(np.clip(xyz_nh[:, 2], -1, 1)))
    dec_nh = SkyCoord(l=l_nh * u.deg, b=b_nh * u.deg, frame="galactic").icrs.dec.deg
    strata = ((b_nh >= 35.0).astype(int) * 2 + (dec_nh >= 20.0).astype(int))
    sidxs = [np.flatnonzero(strata == s) for s in range(4)]
    rng = np.random.default_rng(202655)
    Kmc_st = np.empty((2000, nV), dtype=np.int16)
    for t in range(2000):
        rs_ = r_nh.copy()
        for ix in sidxs: rs_[ix] = r_nh[rng.permutation(ix)]
        Kmc_st[t] = compute_KV_fast(g05, xyz_nh * rs_[:, None], dv, nV)
    rst = eval_3d_lee(Ko05, Kmc_st, V_main); rst.pop("min_p_mc"); rst.pop("zmc")
    res["NH_stratified_b_dec_l005"] = rst

    # Updated combined N=594 sample (542 + 52 post-Aug-2022 Swift)
    mp = (~np.isnan(sw["z_spec"])) & (sw["yymmdd"] > 220831)
    d_post = np.column_stack([sw["z_spec"][mp], sw["xyz"][mp]])
    d594 = np.vstack([d542, d_post])
    nh594 = d594[d594[:, 3] >= 0]; nh594 = nh594[np.argsort(nh594[:, 0])]
    sh594 = d594[d594[:, 3] <= 0]; sh594 = sh594[np.argsort(sh594[:, 0])]
    r_n5 = ((np.arange(len(nh594)) + 0.5) / len(nh594)) ** (1.0 / 3.0)
    r_s5 = ((np.arange(len(sh594)) + 0.5) / len(sh594)) ** (1.0 / 3.0)
    rn5 = eval_3d_lee(compute_KV_fast(g_nh, nh594[:, 1:4] * r_n5[:, None], dv, nV),
                      run_mc_3d_fast(g_nh, nh594[:, 1:4], r_n5, dv, nV, 2000, 202688, False), V_main)
    rs5 = eval_3d_lee(compute_KV_fast(g_sh, sh594[:, 1:4] * r_s5[:, None], dv, nV),
                      run_mc_3d_fast(g_sh, sh594[:, 1:4], r_s5, dv, nV, 2000, 202689, False), V_main)
    p2_594 = float((1 + np.sum(np.minimum(rn5["min_p_mc"], rs5["min_p_mc"]) <= min(rn5["min_p_pw"], rs5["min_p_pw"]) + 1e-15)) / 2001.0)
    rn5.pop("min_p_mc"); rn5.pop("zmc"); rs5.pop("min_p_mc"); rs5.pop("zmc")
    res["updated_N594"] = {"N": int(len(d594)), "NH": rn5, "SH": rs5, "Both_wy": p2_594}

    res["runtime_s"] = round(time.time() - t0, 1)
    return res


# ==============================================================================
# PILLAR 2B: DIRECT REPRODUCTION OF HORVATH ET AL. (2026, arXiv:2604.13712)
#            FROM GRBSpherical2025 + GRID-ORIGIN SENSITIVITY AUDIT
# ==============================================================================
def load_horvath_2604():
    nh_pts, nh_r = [], []
    with open(os.path.join(HERE, "GRB262z04s45U262.csv"), newline="") as f:
        for r in csv.DictReader(f):
            nh_pts.append([float(r["gx"]), float(r["gy"]), float(r["gz"])])
            nh_r.append(float(r["tavU"]))
    nh_pts = np.array(nh_pts, dtype=np.float64)
    nh_r = np.array(nh_r, dtype=np.float64)
    nh_u = nh_pts / nh_r[:, None]

    sh_pts, sh_r, sh_z, sh_l, sh_b = [], [], [], [], []
    with open(os.path.join(HERE, "GRB280z04mr5csak280.csv"), newline="") as f:
        for r in csv.DictReader(f):
            sh_pts.append([float(r["gx"]), float(r["gy"]), float(r["gz"])])
            sh_r.append(float(r["jor"]))
            sh_z.append(float(r["z542"]))
            sh_l.append(float(r["gal"]))
            sh_b.append(float(r["gab"]))
    sh_pts = np.array(sh_pts, dtype=np.float64)
    sh_r = np.array(sh_r, dtype=np.float64)
    sh_u = sh_pts / sh_r[:, None]
    return {
        "nh_pts": nh_pts, "nh_r": nh_r, "nh_u": nh_u,
        "sh_pts": sh_pts, "sh_r": sh_r, "sh_u": sh_u,
        "sh_z": np.array(sh_z, dtype=np.float64),
        "sh_l": np.array(sh_l, dtype=np.float64),
        "sh_b": np.array(sh_b, dtype=np.float64),
    }


@njit
def build_horvath_cone_grid(l_step, cone_only=True):
    # Matches GRBSpherical2025 cul76253.csv convention: integer multiples of l_step,
    # z >= l_step, r < 1, and (when cone_only=True) |b| > 45 deg (z > sqrt(x^2 + y^2)).
    nmax = int(np.floor(1.0 / l_step + 1e-9))
    cnt = 0
    for ix in range(-nmax, nmax + 1):
        x = ix * l_step
        for iy in range(-nmax, nmax + 1):
            y = iy * l_step
            rxy2 = x * x + y * y
            if rxy2 >= 1.0 - 1e-9: continue
            rxy = np.sqrt(rxy2)
            for iz in range(1, nmax + 1):
                z = iz * l_step
                if rxy2 + z * z >= 1.0 - 1e-9: continue
                if cone_only and z <= rxy + 1e-9: continue
                cnt += 1
    out = np.empty((cnt, 3), dtype=np.float64)
    k = 0
    for ix in range(-nmax, nmax + 1):
        x = ix * l_step
        for iy in range(-nmax, nmax + 1):
            y = iy * l_step
            rxy2 = x * x + y * y
            if rxy2 >= 1.0 - 1e-9: continue
            rxy = np.sqrt(rxy2)
            for iz in range(1, nmax + 1):
                z = iz * l_step
                if rxy2 + z * z >= 1.0 - 1e-9: continue
                if cone_only and z <= rxy + 1e-9: continue
                out[k, 0] = x; out[k, 1] = y; out[k, 2] = z; k += 1
    return out


@njit
def build_hemi_grid_shifted(l_step, sign_z, ox, oy, oz):
    coords_x = np.arange(-1.0 + ox * l_step, 1.0 + 1e-9, l_step)
    coords_y = np.arange(-1.0 + oy * l_step, 1.0 + 1e-9, l_step)
    if sign_z > 0:
        coords_z = np.arange(0.0 + oz * l_step, 1.0 + 1e-9, l_step)
    else:
        coords_z = np.arange(-1.0 + oz * l_step, 0.0 + 1e-9, l_step)
    cnt = 0
    for x in coords_x:
        for y in coords_y:
            rxy2 = x * x + y * y
            if rxy2 > 1.0 + 1e-9: continue
            for z in coords_z:
                if rxy2 + z * z <= 1.0 + 1e-9: cnt += 1
    out = np.empty((cnt, 3), dtype=np.float64)
    k = 0
    for x in coords_x:
        for y in coords_y:
            rxy2 = x * x + y * y
            if rxy2 > 1.0 + 1e-9: continue
            for z in coords_z:
                if rxy2 + z * z <= 1.0 + 1e-9:
                    out[k, 0] = x; out[k, 1] = y; out[k, 2] = z; k += 1
    return out


@njit
def compute_K_gr2(grid, pts, dgr2, nG, flip_z=False):
    # Exact GRBSpherical2025 test: count GRBs with squared distance rig2 < gr2
    M, N = grid.shape[0], pts.shape[0]
    K_max = np.zeros(nG, dtype=np.int16)
    max_gr2 = nG * dgr2
    inv_d = 1.0 / dgr2
    hist = np.empty(nG, dtype=np.int16)
    for m in range(M):
        gx, gy, gz = grid[m, 0], grid[m, 1], grid[m, 2]
        if flip_z:
            gz = -gz
        for g in range(nG): hist[g] = 0
        for i in range(N):
            dx = pts[i, 0] - gx; dy = pts[i, 1] - gy; dz = pts[i, 2] - gz
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < max_gr2:
                idx = int(d2 * inv_d)
                if idx < 0: idx = 0
                if idx < nG: hist[idx] += 1
        c = np.int16(0)
        for g in range(nG):
            c += hist[g]
            if c > K_max[g]: K_max[g] = c
    return K_max


@njit(parallel=True)
def run_mc_gr2(grid, uvec, rvals, dgr2, nG, n_mc, seed, flip_z=False):
    N = uvec.shape[0]
    out = np.empty((n_mc, nG), dtype=np.int16)
    for t in prange(n_mc):
        state = np.uint64(seed) + np.uint64(t + 1) * np.uint64(0x9E3779B97F4A7C15)
        perm = np.arange(N, dtype=np.int32)
        for i in range(N - 1, 0, -1):
            state = state + np.uint64(0x9E3779B97F4A7C15)
            z = state
            z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
            z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
            z = z ^ (z >> np.uint64(31))
            j = int(z % np.uint64(i + 1))
            tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp
        pts = np.empty((N, 3), dtype=np.float64)
        for i in range(N):
            rv = rvals[perm[i]]
            pts[i, 0] = uvec[i, 0] * rv; pts[i, 1] = uvec[i, 1] * rv; pts[i, 2] = uvec[i, 2] * rv
        K = compute_K_gr2(grid, pts, dgr2, nG, flip_z)
        for g in range(nG): out[t, g] = K[g]
    return out


@njit
def check_horvath_l001_obs(pts):
    nmax = 100
    nG = 500
    K_max = np.zeros(nG, dtype=np.int16)
    hist = np.empty(nG, dtype=np.int16)
    N = pts.shape[0]
    cnt_grid = 0
    for ix in range(-70, 71):
        x = ix * 0.01
        for iy in range(-70, 71):
            y = iy * 0.01
            rxy2 = x * x + y * y
            if rxy2 >= 0.50: continue
            rxy = np.sqrt(rxy2)
            for iz in range(1, nmax):
                z = iz * 0.01
                if z < rxy - 1e-12: continue
                if rxy2 + z * z >= 1.0 - 1e-12: continue
                cnt_grid += 1
                for g in range(nG): hist[g] = 0
                for i in range(N):
                    dx = pts[i, 0] - x; dy = pts[i, 1] - y; dz = pts[i, 2] - z
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 < 0.500:
                        idx = int(d2 * 1000.0)
                        if idx < nG: hist[idx] += 1
                c = np.int16(0)
                for g in range(nG):
                    c += hist[g]
                    if c > K_max[g]: K_max[g] = c
    return cnt_grid, K_max


def eval_gr2_lee(K_obs, K_mc, G_grid, g_lo=0.001, g_hi=0.500):
    idxs = np.flatnonzero((G_grid >= g_lo - 1e-12) & (G_grid <= g_hi + 1e-12))
    so, sm = K_obs[idxs], K_mc[:, idxs]
    n_mc, nV = sm.shape; denom = float(n_mc + 1)
    min_p_mc = np.ones(n_mc); p_pw = np.ones(nV); p_pw_raw = np.ones(nV)
    for j in range(nV):
        col = sm[:, j]; ko = int(so[j]); mx = max(int(col.max()), ko)
        cnts = np.bincount(col, minlength=mx + 1)
        p_pw_raw[j] = np.cumsum(cnts[::-1])[::-1][ko] / float(n_mc)
        cp = cnts.copy(); cp[ko] += 1
        sp = np.cumsum(cp[::-1])[::-1] / denom
        p_pw[j] = sp[ko]; min_p_mc = np.minimum(min_p_mc, sp[col])
    bi = int(np.argmin(p_pw)); obs_min = float(p_pw[bi])
    p_wy = float((1 + np.sum(min_p_mc <= obs_min + 1e-15)) / denom)
    mu = sm.mean(0); sd = np.maximum(sm.std(0), 1e-6)
    Zo = (so - mu) / sd; zi = int(np.argmax(Zo)); zmax = float(Zo[zi])
    zmc = ((sm - mu[None, :]) / sd[None, :]).max(axis=1)
    pz = float((1 + np.sum(zmc >= zmax - 1e-12)) / denom)
    gb = float(G_grid[idxs[bi]])
    return {
        "n_mc": int(n_mc), "best_gr2": round(gb, 5), "best_R": round(float(np.sqrt(gb)), 5),
        "best_V_hemi_equiv": round(float(2.0 * (gb ** 1.5)), 5),
        "best_K": int(so[bi]), "best_MC_mean": round(float(mu[bi]), 2), "best_MC_std": round(float(sd[bi]), 2),
        "min_p_pw": obs_min, "min_p_pw_raw": float(p_pw_raw[bi]), "p_global_wy": p_wy,
        "eff_trials_wy": round(p_wy / max(obs_min, 1e-12), 2), "Z_max": round(zmax, 3), "p_global_Z": pz,
        "min_p_mc": min_p_mc, "zmc": zmc,
    }


def run_pillar2_exact():
    t0 = time.time()
    hv = load_horvath_2604()
    d542 = load_grb542()
    sw = load_swift_clean()
    nh542 = d542[d542[:, 3] >= 0]; nh542 = nh542[np.argsort(nh542[:, 0])]
    u_nh, r_nh, pts_nh = hv["nh_u"], hv["nh_r"], hv["nh_pts"]
    u_sh, r_sh, pts_sh = hv["sh_u"], hv["sh_r"], hv["sh_pts"]
    G_main = np.arange(1, 501) * 0.001
    G_sm = np.arange(1, 101) * 0.0001
    res = {"horvath_2604_exact": {}, "rank_grid_origin_sensitivity": []}
    hx = res["horvath_2604_exact"]

    # 1. Exact SH Table 2 5-burst pairwise distance verification
    pub_tab2 = np.array([
        [0.0, 0.0562, 0.0901, 0.0503, 0.0482],
        [0.0562, 0.0, 0.1355, 0.0818, 0.0719],
        [0.0901, 0.1355, 0.0, 0.0679, 0.0826],
        [0.0503, 0.0818, 0.0679, 0.0, 0.0148],
        [0.0482, 0.0719, 0.0826, 0.0148, 0.0],
    ])
    t_zs = [1.1715, 1.2622, 1.3485, 1.434, 1.4436]
    ix5 = [int(np.argmin(np.abs(hv["sh_z"] - tz))) for tz in t_zs]
    sub5 = pts_sh[ix5]
    dmat5 = np.sqrt(np.sum((sub5[:, None, :] - sub5[None, :, :]) ** 2, axis=2))
    ang_050822_050318 = float(np.rad2deg(np.arccos(np.clip(np.dot(u_sh[ix5[3]], u_sh[ix5[4]]), -1.0, 1.0))))
    tri = np.triu_indices(5, 1)
    hx["sh_table2_pairwise_check"] = {
        "max_abs_diff": round(float(np.max(np.abs(np.round(dmat5[tri], 4) - pub_tab2[tri]))), 5),
        "rmse": round(float(np.sqrt(np.mean((dmat5[tri] - pub_tab2[tri]) ** 2))), 6),
        "ang_sep_050822_050318_deg": round(ang_050822_050318, 3),
    }

    # 2. Observed NH K at l=0.01 (arXiv:2608.29687 spacing, M=612,643 in |b|>=45 cone)
    ng01, Ko01 = check_horvath_l001_obs(pts_nh)
    hx["l001_observed_check"] = {
        "M_grid_cone": int(ng01),
        "K_gr2_0268": int(Ko01[267]), "K_gr2_0269": int(Ko01[268]),
        "K_gr2_0270": int(Ko01[269]), "K_gr2_0271": int(Ko01[270]), "K_gr2_0274": int(Ko01[273]),
    }

    # 3. Main exact reproduction on l=0.02 |b|>45 cone (M=76,189; verified max|dK|=0 vs cul76253.csv), N_MC=2000
    g02 = build_horvath_cone_grid(0.02, True)
    Ko_nh = compute_K_gr2(g02, pts_nh, 0.001, 500, False)
    Ko_sh = compute_K_gr2(g02, pts_sh, 0.001, 500, True)
    Kmc_nh = run_mc_gr2(g02, u_nh, r_nh, 0.001, 500, 2000, 202631, False)
    Kmc_sh = run_mc_gr2(g02, u_sh, r_sh, 0.001, 500, 2000, 202632, True)
    rn = eval_gr2_lee(Ko_nh, Kmc_nh, G_main)
    rs = eval_gr2_lee(Ko_sh, Kmc_sh, G_main)
    rn_band = eval_gr2_lee(Ko_nh, Kmc_nh, G_main, 0.25, 0.35); rn_band.pop("min_p_mc"); rn_band.pop("zmc")
    p2_wy = float((1 + np.sum(np.minimum(rn["min_p_mc"], rs["min_p_mc"]) <= min(rn["min_p_pw"], rs["min_p_pw"]) + 1e-15)) / 2001.0)
    p2_z = float((1 + np.sum(np.maximum(rn["zmc"], rs["zmc"]) >= max(rn["Z_max"], rs["Z_max"]) - 1e-12)) / 2001.0)
    rn.pop("min_p_mc"); rn.pop("zmc"); rs.pop("min_p_mc"); rs.pop("zmc")
    headline_nh = {}
    for idx in [267, 268, 269, 273]:
        col = Kmc_nh[:, idx]; ko = int(Ko_nh[idx])
        headline_nh[f"gr2_{G_main[idx]:.3f}"] = {
            "K": ko, "mc_mean": round(float(col.mean()), 2), "mc_std": round(float(col.std()), 2),
            "p_gt": round(float(np.mean(col > ko)), 5), "p_ge": round(float(np.mean(col >= ko)), 5),
            "p_pool": round(float((1 + np.sum(col >= ko)) / 2001.0), 5),
        }
    cnt268 = np.sum(np.sum((g02[:, None, :] - pts_nh[None, :, :]) ** 2, axis=2) < 0.268, axis=1)
    c268_horv = g02[int(np.argmax(cnt268))]
    # SH fine small-scale [0.0001, 0.010] (N_MC=2000) targeting Table 2 / 4-burst cluster
    Ko_sh_sm = compute_K_gr2(g02, pts_sh, 0.0001, 100, True)
    Kmc_sh_sm = run_mc_gr2(g02, u_sh, r_sh, 0.0001, 100, 2000, 202633, True)
    rsm = eval_gr2_lee(Ko_sh_sm, Kmc_sh_sm, G_sm, 0.0001, 0.010); rsm.pop("min_p_mc"); rsm.pop("zmc")
    headline_sh_sm = {}
    for idx in [18, 19, 20, 21, 22, 23]:
        col = Kmc_sh_sm[:, idx]; ko = int(Ko_sh_sm[idx])
        headline_sh_sm[f"gr2_{G_sm[idx]:.4f}"] = {
            "K": ko, "mc_mean": round(float(col.mean()), 2), "mc_std": round(float(col.std()), 2),
            "p_ge": round(float(np.mean(col >= ko)), 5), "p_pool": round(float((1 + np.sum(col >= ko)) / 2001.0), 5),
        }
    hx["main_l002_cone_N2000"] = {
        "M_grid_cone": int(len(g02)),
        "NH": rn, "SH": rs, "Both_wy": p2_wy, "Both_Z": p2_z,
        "NH_band_gr2_025_035": rn_band,
        "NH_headline_gr2": headline_nh,
        "NH_best_center_gr2_0268_horv": [round(float(x), 4) for x in c268_horv],
        "NH_best_center_gr2_0268_gal": [round(float(c268_horv[1]), 4), round(float(c268_horv[0]), 4), round(float(c268_horv[2]), 4)],
        "SH_small_scale_0001_0010": rsm,
        "SH_small_scale_headline": headline_sh_sm,
    }
    print("  [2_exact] main l=0.02 cone N_MC=2000 done (%.1fs): NH WY=%.4f SH WY=%.4f Both WY=%.4f" % (
        time.time() - t0, rn["p_global_wy"], rs["p_global_wy"], p2_wy), flush=True)

    # 4. Polar-cone (|b|>45 deg) vs full-hemisphere sensitivity at l=0.03 (N_MC=1000)
    cone_vs_full = {}
    for label, cone_flag in [("cone_l003", True), ("full_l003", False)]:
        g3 = build_horvath_cone_grid(0.03, cone_flag)
        rn3 = eval_gr2_lee(compute_K_gr2(g3, pts_nh, 0.001, 500, False),
                           run_mc_gr2(g3, u_nh, r_nh, 0.001, 500, 1000, 202621, False), G_main)
        rs3 = eval_gr2_lee(compute_K_gr2(g3, pts_sh, 0.001, 500, True),
                           run_mc_gr2(g3, u_sh, r_sh, 0.001, 500, 1000, 202622, True), G_main)
        p2_3w = float((1 + np.sum(np.minimum(rn3["min_p_mc"], rs3["min_p_mc"]) <= min(rn3["min_p_pw"], rs3["min_p_pw"]) + 1e-15)) / 1001.0)
        p2_3z = float((1 + np.sum(np.maximum(rn3["zmc"], rs3["zmc"]) >= max(rn3["Z_max"], rs3["Z_max"]) - 1e-12)) / 1001.0)
        rn3.pop("min_p_mc"); rn3.pop("zmc"); rs3.pop("min_p_mc"); rs3.pop("zmc")
        cone_vs_full[label] = {"M_grid": int(len(g3)), "NH": rn3, "SH": rs3, "Both_wy": p2_3w, "Both_Z": p2_3z}
    hx["cone_vs_full_l003_N1000"] = cone_vs_full
    print("  [2_exact] cone vs full l=0.03 done (%.1fs)" % (time.time() - t0), flush=True)

    # 5. Lattice spacing convergence on Horvath exact NH (cone |b|>45 deg, l in {0.06, 0.04, 0.03})
    conv_h = []
    for ls in [0.06, 0.04, 0.03]:
        gl = build_horvath_cone_grid(ls, True)
        Kol = compute_K_gr2(gl, pts_nh, 0.001, 500, False)
        Kmcl = run_mc_gr2(gl, u_nh, r_nh, 0.001, 500, 1000, 202631, False)
        rl = eval_gr2_lee(Kol, Kmcl, G_main); rl.pop("min_p_mc"); rl.pop("zmc")
        rl["l_step"] = ls; rl["M_grid"] = int(len(gl)); rl["K_at_gr2_0268"] = int(Kol[267])
        conv_h.append(rl)
    hx["convergence_grid_spacing_cone"] = conv_h

    # 6. Blind post-2022 OOS test on Horvath exact gr2=0.268 sphere (K_disc=125/262)
    mp = (~np.isnan(sw["z_spec"])) & (sw["yymmdd"] > 220831)
    mp_nh = mp & (sw["b"] >= 0.0); mp_sh = mp & (sw["b"] < 0.0)
    zp_nh = sw["z_spec"][mp_nh]; zp_sh = sw["z_spec"][mp_sh]
    lr_n, br_n = np.deg2rad(sw["l"][mp_nh]), np.deg2rad(sw["b"][mp_nh])
    u_post_nh = np.column_stack([np.cos(br_n) * np.sin(lr_n), np.cos(br_n) * np.cos(lr_n), np.sin(br_n)])
    lr_s, br_s = np.deg2rad(sw["l"][mp_sh]), np.deg2rad(sw["b"][mp_sh])
    u_post_sh = np.column_stack([np.cos(br_s) * np.sin(lr_s), np.cos(br_s) * np.cos(lr_s), np.sin(br_s)])
    rng_h = np.random.default_rng(2026445)
    in_null_h = np.empty(10000, dtype=np.int32)
    for t in range(10000):
        ps = u_nh * r_nh[rng_h.permutation(len(r_nh))][:, None]
        in_null_h[t] = int(np.sum(np.sum((ps - c268_horv[None, :]) ** 2, axis=1) < 0.268))
    f_null_h = float(in_null_h.mean() / len(r_nh))
    f_h1_h = float(int(Ko_nh[267]) / len(r_nh))
    r_post_nh_h = np.interp(zp_nh, nh542[:, 0], r_nh)
    k_post_h = int(np.sum(np.sum((u_post_nh * r_post_nh_h[:, None] - c268_horv[None, :]) ** 2, axis=1) < 0.268))
    perm_post_h = np.empty(10000, dtype=np.int32)
    for t in range(10000):
        ps = u_post_nh * r_post_nh_h[rng_h.permutation(len(r_post_nh_h))][:, None]
        perm_post_h[t] = int(np.sum(np.sum((ps - c268_horv[None, :]) ** 2, axis=1) < 0.268))
    hx["blind_oos_post2022_gr2_0268"] = {
        "K_disc": int(Ko_nh[267]), "N_disc": int(len(r_nh)),
        "f_H1": round(f_h1_h, 4), "f_null_542": round(f_null_h, 4),
        "k": k_post_h, "n": int(len(zp_nh)),
        "p_exc_vs_542null": round(float(binomtest(k_post_h, len(zp_nh), f_null_h, alternative="greater").pvalue), 4),
        "p_le_k_H1": round(float(binom.cdf(k_post_h, len(zp_nh), f_h1_h)), 4),
        "BF10": round(float(binom.pmf(k_post_h, len(zp_nh), f_h1_h) / max(binom.pmf(k_post_h, len(zp_nh), f_null_h), 1e-300)), 3),
        "perm_null_mean": round(float(perm_post_h.mean()), 2),
        "p_perm_exact": round(float((1 + np.sum(perm_post_h >= k_post_h)) / 10001.0), 4),
    }

    # 7. Updated combined N=594 scan on Horvath exact quasi-cubic mapping (l=0.02 cone, N_MC=1000)
    r_post_sh_h = np.interp(zp_sh, hv["sh_z"], r_sh)
    u_nh5 = np.vstack([u_nh, u_post_nh]); r_nh5 = np.concatenate([r_nh, r_post_nh_h])
    u_sh5 = np.vstack([u_sh, u_post_sh]); r_sh5 = np.concatenate([r_sh, r_post_sh_h])
    rn5 = eval_gr2_lee(compute_K_gr2(g02, u_nh5 * r_nh5[:, None], 0.001, 500, False),
                       run_mc_gr2(g02, u_nh5, r_nh5, 0.001, 500, 1000, 202651, False), G_main)
    rs5 = eval_gr2_lee(compute_K_gr2(g02, u_sh5 * r_sh5[:, None], 0.001, 500, True),
                       run_mc_gr2(g02, u_sh5, r_sh5, 0.001, 500, 1000, 202652, True), G_main)
    p2_5w = float((1 + np.sum(np.minimum(rn5["min_p_mc"], rs5["min_p_mc"]) <= min(rn5["min_p_pw"], rs5["min_p_pw"]) + 1e-15)) / 1001.0)
    p2_5z = float((1 + np.sum(np.maximum(rn5["zmc"], rs5["zmc"]) >= max(rn5["Z_max"], rs5["Z_max"]) - 1e-12)) / 1001.0)
    rn5.pop("min_p_mc"); rn5.pop("zmc"); rs5.pop("min_p_mc"); rs5.pop("zmc")
    hx["updated_N594_l002_cone_N1000"] = {"N": int(len(r_nh5) + len(r_sh5)), "NH": rn5, "SH": rs5, "Both_wy": p2_5w, "Both_Z": p2_5z}
    print("  [2_exact] updated N=594 done (%.1fs): NH WY=%.4f SH WY=%.4f Both WY=%.4f" % (
        time.time() - t0, rn5["p_global_wy"], rs5["p_global_wy"], p2_5w), flush=True)

    # 8. Three-way selection decomposition on Horvath exact gr2=0.268 (K_obs=125, l=0.02 cone)
    has_z = ~np.isnan(sw["z_spec"])
    sin_elat = np.abs(np.sin(np.deg2rad(sw["elat"])))
    sin_b = np.abs(np.sin(np.deg2rad(sw["b"])))
    sin_dec = np.sin(np.deg2rad(sw["dec"]))
    c_ecl = float(minimize(lambda c: 1e12 if c[0] <= -0.99 else -np.sum(np.log((1.0 + c[0] * sin_elat) / (1.0 + 0.5 * c[0]))), [0.3], method="Nelder-Mead").x[0])
    X_full = np.column_stack([np.ones(len(has_z)), sin_b, sin_b ** 2, sin_dec, np.abs(sin_dec), sin_elat])
    yv = has_z.astype(float)
    w_full = minimize(lambda w: np.sum(np.logaddexp(0.0, X_full @ w) - yv * (X_full @ w)), np.zeros(6),
                      jac=lambda w: X_full.T @ (1.0 / (1.0 + np.exp(-np.clip(X_full @ w, -30, 30))) - yv), method="BFGS").x
    nside = 64; npix = hp.nside2npix(nside)
    lp, bp = hp.pix2ang(nside, np.arange(npix), nest=True, lonlat=True); mnh = bp >= 0
    sc_nh = SkyCoord(l=lp[mnh] * u.deg, b=bp[mnh] * u.deg, frame="galactic")
    sb_g = np.sin(np.deg2rad(bp[mnh]))
    sel_g = np.abs(np.sin(np.deg2rad(sc_nh.barycentrictrueecliptic.lat.deg)))
    sd_g = np.sin(np.deg2rad(sc_nh.icrs.dec.deg))
    p_fwd = (1.0 + c_ecl * sel_g) / (1.0 + np.exp(-(w_full[0] + w_full[1] * sb_g + w_full[2] * sb_g ** 2 + w_full[3] * sd_g + w_full[4] * np.abs(sd_g) + w_full[5] * sel_g)))
    p_fwd /= p_fwd.sum()
    lr_p, br_p = np.deg2rad(lp[mnh]), np.deg2rad(bp[mnh])
    hnh_horv = np.column_stack([np.cos(br_p) * np.sin(lr_p), np.cos(br_p) * np.cos(lr_p), np.sin(br_p)])
    rng_d = np.random.default_rng(2026777)
    K_iso_h = np.empty((300, 500), dtype=np.int16)
    K_fwd_h = np.empty((300, 500), dtype=np.int16)
    for ti in range(300):
        uz = rng_d.uniform(0.0, 1.0, len(r_nh))
        ph = rng_d.uniform(0.0, 2.0 * np.pi, len(r_nh))
        sxy = np.sqrt(1.0 - uz * uz)
        pts_i = np.column_stack([sxy * np.sin(ph), sxy * np.cos(ph), uz]) * r_nh[:, None]
        K_iso_h[ti] = compute_K_gr2(g02, pts_i, 0.001, 500, False)
        pix_i = rng_d.choice(len(hnh_horv), size=len(r_nh), replace=True, p=p_fwd)
        pts_f = hnh_horv[pix_i] * r_nh[:, None]
        K_fwd_h[ti] = compute_K_gr2(g02, pts_f, 0.001, 500, False)
    r_iso_h = eval_gr2_lee(Ko_nh, K_iso_h, G_main); r_iso_h.pop("min_p_mc"); r_iso_h.pop("zmc")
    r_fwd_h = eval_gr2_lee(Ko_nh, K_fwd_h, G_main); r_fwd_h.pop("min_p_mc"); r_fwd_h.pop("zmc")
    mu_iso_h, sd_iso_h = float(K_iso_h[:, 267].mean()), float(K_iso_h[:, 267].std())
    mu_fwd_h, sd_fwd_h = float(K_fwd_h[:, 267].mean()), float(K_fwd_h[:, 267].std())
    mu_emp_h, sd_emp_h = float(Kmc_nh[:, 267].mean()), float(Kmc_nh[:, 267].std())
    kobs_h = int(Ko_nh[267])
    hx["selection_decomposition_gr2_0268"] = {
        "K_obs": kobs_h,
        "iso_mean": round(mu_iso_h, 2), "iso_std": round(sd_iso_h, 2), "iso_p_glob_wy": r_iso_h["p_global_wy"],
        "fwd_mean": round(mu_fwd_h, 2), "fwd_std": round(sd_fwd_h, 2), "fwd_p_glob_wy": r_fwd_h["p_global_wy"],
        "emp_mean": round(mu_emp_h, 2), "emp_std": round(sd_emp_h, 2), "emp_p_glob_wy": rn["p_global_wy"],
        "frac_excess_from_fwd_sel_pct": round(100.0 * (mu_fwd_h - mu_iso_h) / max(kobs_h - mu_iso_h, 1e-6), 1),
        "frac_excess_from_2d_sky_pct": round(100.0 * (mu_emp_h - mu_iso_h) / max(kobs_h - mu_iso_h, 1e-6), 1),
        "fwd_share_of_2d_sky_shift_pct": round(100.0 * (mu_fwd_h - mu_iso_h) / max(mu_emp_h - mu_iso_h, 1e-6), 1),
    }

    # 9. Grid-origin sensitivity audit on the rank-based NH scan (l in {0.08, 0.06, 0.05, 0.04})
    xyz_nh_rank = nh542[:, 1:4].astype(np.float64)
    r_nh_rank = ((np.arange(len(nh542)) + 0.5) / len(nh542)) ** (1.0 / 3.0)
    pts_nh_rank = xyz_nh_rank * r_nh_rank[:, None]
    dv = 0.001; nV = 500; V_main = np.arange(1, nV + 1) * dv
    for ls in [0.08, 0.06, 0.05, 0.04]:
        for tag, (ox, oy, oz) in [("unshifted", (0.0, 0.0, 0.0)),
                                  ("half_step", (0.5, 0.5, 0.5)),
                                  ("quarter_step", (0.25, 0.5, 0.75))]:
            gs = build_hemi_grid_shifted(ls, +1, ox, oy, oz)
            Kos = compute_KV_fast(gs, pts_nh_rank, dv, nV)
            Kmcs = run_mc_3d_fast(gs, xyz_nh_rank, r_nh_rank, dv, nV, 1000, 202677, False)
            rs_o = eval_3d_lee(Kos, Kmcs, V_main); rs_o.pop("min_p_mc"); rs_o.pop("zmc")
            rs_o["l_step"] = ls; rs_o["origin_tag"] = tag; rs_o["origin_frac"] = [ox, oy, oz]
            rs_o["M_grid"] = int(len(gs)); rs_o["K_obs_at_V0286"] = int(Kos[285])
            res["rank_grid_origin_sensitivity"].append(rs_o)

    res["runtime_s"] = round(time.time() - t0, 1)
    return res


# ==============================================================================
# PILLARS 3, 4, 5: SELECTION, NEP-NGP RIDGE, BLIND OOS, PLANCK 2018 LCDM
# ==============================================================================
H0, Om0, Ob0, ns, sigma8_target, c_km = 67.4, 0.315, 0.0493, 0.965, 0.811, 299792.458
h = H0 / 100.0; Ol0 = 1.0 - Om0


def comoving_distance_Mpc(z):
    return (c_km / H0) * quad(lambda zp: 1.0 / np.sqrt(Om0 * (1.0 + zp) ** 3 + Ol0), 0.0, float(z), epsrel=1e-10)[0]


def linear_growth_factor(z):
    def D_u(a):
        E = lambda ap: np.sqrt(Om0 / ap ** 3 + Ol0)
        return E(a) * quad(lambda ap: 1.0 / (ap * E(ap)) ** 3, 1e-8, a, epsrel=1e-10)[0]
    return D_u(1.0 / (1.0 + float(z))) / D_u(1.0)


def eisenstein_hu_T(k):
    k = np.asarray(k, dtype=np.float64)
    om0h2, ob0h2 = Om0 * h * h, Ob0 * h * h
    fb = Ob0 / Om0; fc = 1.0 - fb; t27 = 2.7255 / 2.7
    zeq = 2.50e4 * om0h2 * t27 ** (-4); keq = 7.46e-2 * om0h2 * t27 ** (-2)
    b1 = 0.313 * om0h2 ** (-0.419) * (1.0 + 0.607 * om0h2 ** 0.674)
    b2 = 0.238 * om0h2 ** 0.223
    zd = 1291.0 * (om0h2 ** 0.251 / (1.0 + 0.659 * om0h2 ** 0.828)) * (1.0 + b1 * ob0h2 ** b2)
    Rd = 31.5 * ob0h2 * t27 ** (-4) * (1000.0 / zd); Req = 31.5 * ob0h2 * t27 ** (-4) * (1000.0 / zeq)
    s = (2.0 / (3.0 * keq)) * np.sqrt(6.0 / Req) * np.log((np.sqrt(1.0 + Rd) + np.sqrt(Rd + Req)) / (1.0 + np.sqrt(Req)))
    ksilk = 1.6 * ob0h2 ** 0.52 * om0h2 ** 0.73 * (1.0 + (10.4 * om0h2) ** (-0.95))
    a1 = (46.9 * om0h2) ** 0.670 * (1.0 + (32.1 * om0h2) ** (-0.532))
    a2 = (12.0 * om0h2) ** 0.424 * (1.0 + (45.0 * om0h2) ** (-0.582))
    ac = a1 ** (-fb) * a2 ** (-fb ** 3)
    bb1 = 0.944 / (1.0 + (458.0 * om0h2) ** (-0.708)); bb2 = (0.395 * om0h2) ** (-0.0266)
    bc = 1.0 / (1.0 + bb1 * (fc ** bb2 - 1.0))
    def T0(k_, alpha_c, beta_c):
        q_ = k_ / (13.41 * keq)
        C = 14.2 / alpha_c + 386.0 / (1.0 + 69.9 * q_ ** 1.08)
        return np.log(np.e + 1.8 * beta_c * q_) / (np.log(np.e + 1.8 * beta_c * q_) + C * q_ ** 2)
    f = 1.0 / (1.0 + (k * s / 5.4) ** 4)
    Tc = f * T0(k, 1.0, bc) + (1.0 - f) * T0(k, ac, bc)
    y = (1.0 + zeq) / (1.0 + zd)
    Gy = y * (-6.0 * np.sqrt(1.0 + y) + (2.0 + 3.0 * y) * np.log((np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0)))
    ab = 2.07 * keq * s * (1.0 + Rd) ** (-0.75) * Gy
    bb = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * om0h2) ** 2 + 1.0)
    bnode = 8.41 * om0h2 ** 0.435
    stilde = s / (1.0 + (bnode / (k * s)) ** 3) ** (1.0 / 3.0)
    Tb = (T0(k, 1.0, 1.0) / (1.0 + (k * s / 5.2) ** 2) + ab / (1.0 + (bb / (k * s)) ** 3) * np.exp(-(k / ksilk) ** 1.4)) * np.sinc(k * stilde / np.pi)
    return fb * Tb + fc * Tc


def build_power_spectrum(dk_lin=1e-5, k_split=0.06, nk_hi=500):
    k = np.concatenate([np.arange(1e-5, k_split, dk_lin), np.geomspace(k_split, 20.0, nk_hi)[1:]])
    P_un = (k ** ns) * (eisenstein_hu_T(k) ** 2)
    x8 = k * (8.0 / h)
    W8 = 3.0 * (np.sin(x8) - x8 * np.cos(x8)) / (x8 ** 3)
    var8 = np.trapezoid((k ** 2 * P_un / (2.0 * np.pi ** 2)) * W8 ** 2, k)
    return k, (sigma8_target ** 2 / var8) * P_un


def sigma_tophat_sphere(R, z, k, P0):
    x = k * R
    W = np.where(x < 1e-4, 1.0 - x ** 2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
    return float(linear_growth_factor(z) * np.sqrt(np.trapezoid((k ** 2 * P0 / (2.0 * np.pi ** 2)) * W ** 2, k)))


def sigma_conical_cap_shell(r1, r2, cos_th, z_eff, k, P0, l_max=45, nr=260, k_cut=0.04):
    m = k <= k_cut; km, Pm = k[m], P0[m]
    V = (2.0 * np.pi / 3.0) * (1.0 - cos_th) * (r2 ** 3 - r1 ** 3)
    I_ang = np.zeros(l_max + 1); I_ang[0] = 1.0 - cos_th
    for l in range(1, l_max + 1):
        I_ang[l] = (eval_legendre(l - 1, cos_th) - eval_legendre(l + 1, cos_th)) / (2.0 * l + 1.0)
    gx, gw = np.polynomial.legendre.leggauss(nr)
    rp = 0.5 * (r2 - r1) * gx + 0.5 * (r2 + r1); rw = 0.5 * (r2 - r1) * gw * (rp ** 2)
    kr = km[:, None] * rp[None, :]
    W2 = np.zeros_like(km); pref = 2.0 * np.pi / V
    for l in range(l_max + 1):
        if abs(I_ang[l]) < 1e-14: continue
        W2 += (2.0 * l + 1.0) * (pref * I_ang[l] * (spherical_jn(l, kr) @ rw)) ** 2
    return float(linear_growth_factor(z_eff) * np.sqrt(np.trapezoid((km ** 2 * Pm / (2.0 * np.pi ** 2)) * W2, km))), float(V)


@njit
def ks_2d_numba(x1, y1, x2, y2):
    n1, n2 = len(x1), len(x2); inv1, inv2 = 1.0 / n1, 1.0 / n2; Dmax = 0.0
    for src in range(2):
        nl = n1 if src == 0 else n2
        for k in range(nl):
            x0 = x1[k] if src == 0 else x2[k]; y0 = y1[k] if src == 0 else y2[k]
            a1 = b1 = c1 = d1 = 0; a2 = b2 = c2 = d2 = 0
            for i in range(n1):
                dx, dy = x1[i] - x0, y1[i] - y0
                if dx >= 0.0:
                    if dy >= 0.0: a1 += 1
                    if dy <= 0.0: b1 += 1
                if dx <= 0.0:
                    if dy >= 0.0: c1 += 1
                    if dy <= 0.0: d1 += 1
            for i in range(n2):
                dx, dy = x2[i] - x0, y2[i] - y0
                if dx >= 0.0:
                    if dy >= 0.0: a2 += 1
                    if dy <= 0.0: b2 += 1
                if dx <= 0.0:
                    if dy >= 0.0: c2 += 1
                    if dy <= 0.0: d2 += 1
            dm = max(max(abs(a1 * inv1 - a2 * inv2), abs(b1 * inv1 - b2 * inv2)),
                     max(abs(c1 * inv1 - c2 * inv2), abs(d1 * inv1 - d2 * inv2)))
            if dm > Dmax: Dmax = dm
    return Dmax


def run_pillars345():
    t0 = time.time()
    sw = load_swift_clean(); d542 = load_grb542()
    has_z = ~np.isnan(sw["z_spec"])
    sin_elat = np.abs(np.sin(np.deg2rad(sw["elat"])))
    sin_b = np.abs(np.sin(np.deg2rad(sw["b"])))
    sin_dec = np.sin(np.deg2rad(sw["dec"]))
    out = {}

    # Pillar 3: BAT ecliptic modulation, logistic completeness, NEP-NGP ridge, dipole, 2D-KS
    res_ecl = minimize(lambda c: 1e12 if c[0] <= -0.99 else -np.sum(np.log((1.0 + c[0] * sin_elat) / (1.0 + 0.5 * c[0]))), [0.3], method="Nelder-Mead")
    c_ecl = float(res_ecl.x[0]); lr_ecl = float(-2.0 * res_ecl.fun)
    def fit_lr(Xm, yv):
        r = minimize(lambda w: np.sum(np.logaddexp(0.0, Xm @ w) - yv * (Xm @ w)), np.zeros(Xm.shape[1]),
                     jac=lambda w: Xm.T @ (1.0 / (1.0 + np.exp(-np.clip(Xm @ w, -30, 30))) - yv), method="BFGS")
        return r.x, float(r.fun)
    X_full = np.column_stack([np.ones(len(has_z)), sin_b, sin_b ** 2, sin_dec, np.abs(sin_dec), sin_elat])
    yv = has_z.astype(float)
    _, nll0 = fit_lr(X_full[:, :1], yv)
    w_b, nllb = fit_lr(X_full[:, :3], yv)
    w_full, nllf = fit_lr(X_full, yv)

    # NEP-NGP selection ridge predicted 0.62pi cap center vs HCBGW-24 (98.1, +61.2)
    nside = 64; npix = hp.nside2npix(nside)
    lp, bp = hp.pix2ang(nside, np.arange(npix), nest=True, lonlat=True); mnh = bp >= 0
    sc_nh = SkyCoord(l=lp[mnh] * u.deg, b=bp[mnh] * u.deg, frame="galactic")
    sb_g = np.sin(np.deg2rad(bp[mnh]))
    sel_g = np.abs(np.sin(np.deg2rad(sc_nh.barycentrictrueecliptic.lat.deg)))
    p_sig = (1.0 + c_ecl * sel_g) / (1.0 + np.exp(-(w_b[0] + w_b[1] * sb_g + w_b[2] * sb_g ** 2)))
    l16, b16 = hp.pix2ang(16, np.arange(hp.nside2npix(16)), nest=True, lonlat=True); m16 = b16 >= 0
    c16 = np.vstack(hp.pix2vec(16, np.arange(hp.nside2npix(16))[m16], nest=True))
    hnh = np.vstack(hp.pix2vec(nside, np.arange(npix)[mnh], nest=True))
    cap_f = ((c16.T @ hnh >= 1.0 - 0.62 / 2.0) @ p_sig) / p_sig.sum()
    bi_sel = int(np.argmax(cap_f))
    c_obs = SkyCoord(l=98.1 * u.deg, b=61.2 * u.deg, frame="galactic")
    c_sel = SkyCoord(l=l16[m16][bi_sel] * u.deg, b=b16[m16][bi_sel] * u.deg, frame="galactic")

    # BAT NH Rayleigh longitude dipole toward NEP
    m_bat_nh = sw["b"] >= 0
    l_bnh = np.deg2rad(sw["l"][m_bat_nh])
    R_bat = float(np.hypot(np.cos(l_bnh).mean(), np.sin(l_bnh).mean()))
    l_bat = float(np.rad2deg(np.arctan2(np.sin(l_bnh).mean(), np.cos(l_bnh).mean())) % 360.0)
    p_ray_bat = float(np.exp(-len(l_bnh) * R_bat ** 2))
    m_bat_noz = m_bat_nh & (~has_z)
    l_noz = np.deg2rad(sw["l"][m_bat_noz])
    R_noz = float(np.hypot(np.cos(l_noz).mean(), np.sin(l_noz).mean()))
    l_noz_m = float(np.rad2deg(np.arctan2(np.sin(l_noz).mean(), np.cos(l_noz).mean())) % 360.0)
    p_ray_noz = float(np.exp(-len(l_noz) * R_noz ** 2))

    # Telescope-hemisphere redshift distribution & 2D-KS 9-slice test
    m_nt = has_z & (sw["tel_hemi"] == "NorthTel"); m_st = has_z & (sw["tel_hemi"] == "SouthTel")
    p_mw_tel = float(mannwhitneyu(sw["z_spec"][m_nt], sw["z_spec"][m_st]).pvalue)
    p_ks_tel = float(ks_2samp(sw["z_spec"][m_nt], sw["z_spec"][m_st]).pvalue)

    z542 = d542[:, 0]; xyz542 = d542[:, 1:4]
    l542 = np.rad2deg(np.arctan2(xyz542[:, 1], xyz542[:, 0])) % 360.0
    b542 = np.rad2deg(np.arcsin(np.clip(xyz542[:, 2], -1, 1)))
    ord5 = np.argsort(z542); lo, bo = l542[ord5], np.sin(np.deg2rad(b542[ord5]))
    edges = np.linspace(0, len(z542), 10, dtype=int)
    D_obs_sl = []
    for s_i in range(9):
        in_s = np.zeros(len(z542), dtype=bool); in_s[edges[s_i]:edges[s_i + 1]] = True
        D_obs_sl.append(float(ks_2d_numba(lo[in_s], bo[in_s], lo[~in_s], bo[~in_s])))
    rng = np.random.default_rng(2026)
    max_D_mc = np.empty(2000)
    for t in range(2000):
        pm = rng.permutation(len(z542)); lp_, bp_ = lo[pm], bo[pm]; mx = 0.0
        for s_i in range(9):
            in_s = np.zeros(len(z542), dtype=bool); in_s[edges[s_i]:edges[s_i + 1]] = True
            dv_ = ks_2d_numba(lp_[in_s], bp_[in_s], lp_[~in_s], bp_[~in_s])
            if dv_ > mx: mx = dv_
        max_D_mc[t] = mx
    p_2dks_glob = float((1 + np.sum(max_D_mc >= max(D_obs_sl))) / 2001.0)

    # Spherical-harmonic l=1,2 sky-redshift factorization F-tests (N=542 full, N=262 NH, Swift spec-z)
    def sph_z_ftest(z_, xyz_):
        y_ = np.log10(1.0 + z_)
        x_, yv_, zv_ = xyz_[:, 0], xyz_[:, 1], xyz_[:, 2]
        X0 = np.ones((len(y_), 1))
        X1 = np.column_stack([X0, x_, yv_, zv_])
        X2 = np.column_stack([X1, 3*zv_**2 - 1, x_*zv_, yv_*zv_, x_**2 - yv_**2, 2*x_*yv_])
        rss0 = float(np.sum((y_ - y_.mean()) ** 2))
        b1 = np.linalg.lstsq(X1, y_, rcond=None)[0]; rss1 = float(np.sum((y_ - X1 @ b1) ** 2))
        b2 = np.linalg.lstsq(X2, y_, rcond=None)[0]; rss2 = float(np.sum((y_ - X2 @ b2) ** 2))
        from scipy.stats import f as f_dist
        F1 = ((rss0 - rss1) / 3.0) / (rss1 / (len(y_) - 4))
        F2 = ((rss0 - rss2) / 8.0) / (rss2 / (len(y_) - 9))
        return {"N": int(len(y_)), "l1_F": round(float(F1), 4), "l1_p": round(float(f_dist.sf(F1, 3, len(y_) - 4)), 4),
                "l12_F": round(float(F2), 4), "l12_p": round(float(f_dist.sf(F2, 8, len(y_) - 9)), 4)}
    nh542_tmp = d542[d542[:, 3] >= 0]
    sph_tests = {
        "grb542_allsky": sph_z_ftest(d542[:, 0], d542[:, 1:4]),
        "grb542_NH": sph_z_ftest(nh542_tmp[:, 0], nh542_tmp[:, 1:4]),
        "swift_specz": sph_z_ftest(sw["z_spec"][has_z], sw["xyz"][has_z]),
    }

    # Naive isotropic vs parametric forward-selection vs empirical sky-fixed null decomposition at V=0.286 (BOTH l=0.05 and l=0.04!)
    nh_s = d542[d542[:, 3] >= 0]; nh_s = nh_s[np.argsort(nh_s[:, 0])]
    xyz_nh5 = nh_s[:, 1:4].astype(np.float64)
    r_nh5 = ((np.arange(len(nh_s)) + 0.5) / len(nh_s)) ** (1.0 / 3.0)
    dv_d = 0.001; nV_d = 500; V_d = np.arange(1, nV_d + 1) * dv_d
    # Build NH forward-selection probability distribution on Nside=64 pixels (full 5-param logistic * BAT ecliptic)
    sd_g = np.sin(np.deg2rad(sc_nh.icrs.dec.deg))
    p_fwd = (1.0 + c_ecl * sel_g) / (1.0 + np.exp(-(w_full[0] + w_full[1]*sb_g + w_full[2]*sb_g**2 + w_full[3]*sd_g + w_full[4]*np.abs(sd_g) + w_full[5]*sel_g)))
    p_fwd /= p_fwd.sum()
    hnh_T = hnh.T  # (npix_nh, 3)
    rng_sel = np.random.default_rng(2026345)
    v286_decomp = {}
    for l_tag, l_val in [("l005", 0.05), ("l004", 0.04)]:
        g_d = build_hemi_grid(l_val, +1)
        Ko_d = compute_KV_fast(g_d, xyz_nh5 * r_nh5[:, None], dv_d, nV_d)
        k_obs_286 = int(Ko_d[285])
        # 1. Naive isotropic NH (1000 mocks)
        K_iso = np.empty((1000, nV_d), dtype=np.int16)
        for ti in range(1000):
            u_z = rng_sel.uniform(0.0, 1.0, len(nh_s))
            phi = rng_sel.uniform(0.0, 2.0 * np.pi, len(nh_s))
            s_xy = np.sqrt(1.0 - u_z * u_z)
            pts_i = np.column_stack([s_xy * np.cos(phi), s_xy * np.sin(phi), u_z]) * r_nh5[:, None]
            K_iso[ti] = compute_KV_fast(g_d, pts_i, dv_d, nV_d)
        r_iso = eval_3d_lee(Ko_d, K_iso, V_d); r_iso.pop("min_p_mc"); r_iso.pop("zmc")
        # 2. Forward BAT + smooth optical selection (300 mocks)
        K_fwd = np.empty((300, nV_d), dtype=np.int16)
        for ti in range(300):
            pix_i = rng_sel.choice(len(hnh_T), size=len(nh_s), replace=True, p=p_fwd)
            pts_f = hnh_T[pix_i] * r_nh5[:, None]
            K_fwd[ti] = compute_KV_fast(g_d, pts_f, dv_d, nV_d)
        r_fwd = eval_3d_lee(Ko_d, K_fwd, V_d); r_fwd.pop("min_p_mc"); r_fwd.pop("zmc")
        # 3. Empirical sky-fixed shuffle (2000 mocks)
        K_emp = run_mc_3d_fast(g_d, xyz_nh5, r_nh5, dv_d, nV_d, 2000, 202611, False)
        r_emp = eval_3d_lee(Ko_d, K_emp, V_d); r_emp.pop("min_p_mc"); r_emp.pop("zmc")
        mu_iso, sd_iso = float(K_iso[:, 285].mean()), float(K_iso[:, 285].std())
        mu_fwd, sd_fwd = float(K_fwd[:, 285].mean()), float(K_fwd[:, 285].std())
        mu_emp, sd_emp = float(K_emp[:, 285].mean()), float(K_emp[:, 285].std())
        v286_decomp[l_tag] = {
            "l_step": l_val, "K_obs_V0286": k_obs_286,
            "iso_mean_286": round(mu_iso, 2), "iso_std_286": round(sd_iso, 2),
            "iso_p_glob_wy": r_iso["p_global_wy"], "iso_p_glob_Z": r_iso["p_global_Z"], "iso_Zmax": r_iso["Z_max"],
            "fwd_mean_286": round(mu_fwd, 2), "fwd_std_286": round(sd_fwd, 2), "fwd_p_glob_wy": r_fwd["p_global_wy"],
            "emp_mean_286": round(mu_emp, 2), "emp_std_286": round(sd_emp, 2),
            "emp_p_pw_286": round(float((1 + np.sum(K_emp[:, 285] >= k_obs_286)) / 2001.0), 4),
            "emp_p_glob_wy": r_emp["p_global_wy"], "emp_p_glob_Z": r_emp["p_global_Z"],
            "frac_excess_from_fwd_sel_pct": round(100.0 * (mu_fwd - mu_iso) / max(k_obs_286 - mu_iso, 1e-6), 1),
            "frac_excess_from_2d_sky_pct": round(100.0 * (mu_emp - mu_iso) / max(k_obs_286 - mu_iso, 1e-6), 1),
            "fwd_share_of_2d_sky_shift_pct": round(100.0 * (mu_fwd - mu_iso) / max(mu_emp - mu_iso, 1e-6), 1),
        }

    out["pillar3_selection"] = {
        "bat_ecl_ratio": round(1.0 + c_ecl, 3), "bat_ecl_p": float(chi2.sf(lr_ecl, 1)),
        "bat_NH_rayleigh": {"N": int(len(l_bnh)), "R": round(R_bat, 4), "l_deg": round(l_bat, 1), "p": p_ray_bat},
        "bat_NH_noz_rayleigh": {"N": int(len(l_noz)), "R": round(R_noz, 4), "l_deg": round(l_noz_m, 1), "p": p_ray_noz},
        "gal_lat_completeness_LR": round(2.0 * (nll0 - nllb), 2), "gal_lat_p": float(chi2.sf(2.0 * (nll0 - nllb), 2)),
        "dec_ecl_beyond_b_LR": round(2.0 * (nllb - nllf), 2), "dec_ecl_beyond_b_p": float(chi2.sf(2.0 * (nllb - nllf), 3)),
        "nep_ngp_predicted_cap": {"l_deg": round(float(l16[m16][bi_sel]), 1), "b_deg": round(float(b16[m16][bi_sel]), 1),
                                  "frac": round(float(cap_f[bi_sel]), 4), "sep_from_HCBGW24_deg": round(float(c_sel.separation(c_obs).deg), 2)},
        "telescope_z": {"North_N": int(m_nt.sum()), "North_med": round(float(np.median(sw["z_spec"][m_nt])), 3),
                        "South_N": int(m_st.sum()), "South_med": round(float(np.median(sw["z_spec"][m_st])), 3),
                        "MW_p": round(p_mw_tel, 4), "KS_p": round(p_ks_tel, 4)},
        "spherical_harmonic_l1_l2_z": sph_tests,
        "V0286_selection_decomposition": v286_decomp,
        "ks_2d_9slice_global_p": p_2dks_glob, "ks_2d_max_D": round(max(D_obs_sl), 4),
    }

    # Pillar 4: Blind Post-Aug-2022 OOS test (caps + exact l=0.04 3D sphere footprint)
    nh542 = d542[d542[:, 3] >= 0]; nh542 = nh542[np.argsort(nh542[:, 0])]
    sh542 = d542[d542[:, 3] <= 0]; sh542 = sh542[np.argsort(sh542[:, 0])]
    hx, hy, hz = hp.pix2vec(nside, np.arange(npix), nest=True); hxyz = np.vstack([hx, hy, hz])
    mp = has_z & (sw["yymmdd"] > 220831)
    zp, xyzp = sw["z_spec"][mp], sw["xyz"][mp]
    zp_nh, xyzp_nh = zp[xyzp[:, 2] >= 0], xyzp[xyzp[:, 2] >= 0]
    zp_sh, xyzp_sh = zp[xyzp[:, 2] < 0], xyzp[xyzp[:, 2] < 0]
    ks_z_oos = ks_2samp(nh542[:, 0], zp_nh)
    oos_list = []
    for name, z1, z2, cpi, zd, xyzd, zo, xyzo in [
        ("HCBGW-2014", 1.6, 2.1, 0.50, nh542[:, 0], nh542[:, 1:4], zp_nh, xyzp_nh),
        ("HCBGW-2024", 0.938, 2.101, 0.62, nh542[:, 0], nh542[:, 1:4], zp_nh, xyzp_nh),
        ("HCBGW-2025", 0.33, 2.43, 0.70, nh542[:, 0], nh542[:, 1:4], zp_nh, xyzp_nh),
        ("GGR-2024", 0.748, 0.8595, 0.14, sh542[:, 0], sh542[:, 1:4], zp_sh, xyzp_sh),
        ("GGR-ext-2024", 0.553, 1.155, 0.22, sh542[:, 0], sh542[:, 1:4], zp_sh, xyzp_sh),
    ]:
        ct = 1.0 - cpi / 2.0; in_zd = (zd >= z1) & (zd <= z2); in_cd = (xyzd @ hxyz) >= ct
        bp_ = int(np.argmax(in_cd[in_zd].sum(0))); bvec = hxyz[:, bp_]
        Kd, Nd = int(in_cd[in_zd, bp_].sum()), int(in_zd.sum())
        f_sky = float(in_cd[:, bp_].mean()); f_in = Kd / Nd
        in_zo = (zo >= z1) & (zo <= z2); in_co = (xyzo @ bvec) >= ct
        ko, no = int((in_zo & in_co).sum()), int(in_zo.sum())
        k_out = int((~in_zo & in_co).sum()); n_out = int((~in_zo).sum())
        p_exc = float(binomtest(ko, no, f_sky, alternative="greater").pvalue) if no > 0 else 1.0
        p_fish = float(fisher_exact([[ko, no - ko], [k_out, n_out - k_out]], alternative="greater")[1]) if no > 0 else 1.0
        p_le_h1 = float(binom.cdf(ko, no, f_in)) if no > 0 else 1.0
        bf10 = float(binom.pmf(ko, no, f_in) / max(binom.pmf(ko, no, f_sky), 1e-300)) if no > 0 else 1.0
        oos_list.append({
            "name": name, "disc": [Kd, Nd, round(f_in, 4), round(f_sky, 4)],
            "oos": [ko, no, round(p_exc, 4), round(p_fish, 4), round(p_le_h1, 4), round(bf10, 3)],
        })

    # Exact Pillar 2 l=0.04 discovery 3D sphere footprint (V_hemi=0.286, R=0.52293, center=[-0.04, 0.20, 0.48], K=126/262)
    g04_oos = build_hemi_grid(0.04, +1)
    r_nh542 = ((np.arange(len(nh542)) + 0.5) / len(nh542)) ** (1.0 / 3.0)
    pts542 = nh542[:, 1:4] * r_nh542[:, None]
    R_disc = (0.5 * 0.286) ** (1.0 / 3.0)
    cnt542 = np.sum(np.sum((g04_oos[:, None, :] - pts542[None, :, :]) ** 2, axis=2) <= R_disc ** 2, axis=1)
    c_disc = g04_oos[int(np.argmax(cnt542))]
    K_disc_3d = int(cnt542.max()); f_h1_3d = K_disc_3d / float(len(nh542))
    # Null sky probability for this fixed 3D sphere under N=542 sky-fixed shuffles (5000 shuffles)
    rng_3d = np.random.default_rng(2026444)
    in_542_null = np.empty(5000, dtype=np.int32)
    for t in range(5000):
        pts_s = nh542[:, 1:4] * r_nh542[rng_3d.permutation(len(nh542))][:, None]
        in_542_null[t] = int(np.sum(np.sum((pts_s - c_disc[None, :]) ** 2, axis=1) <= R_disc ** 2))
    f_null_542 = float(in_542_null.mean() / len(nh542))
    # (a) Discovery-CDF mapping for post-2022 NH bursts
    ranks_disc = np.searchsorted(nh542[:, 0], zp_nh, side="right")
    r_p_disc = ((ranks_disc + 0.5) / (len(nh542) + 1.0)) ** (1.0 / 3.0)
    k_oos_disc = int(np.sum(np.sum((xyzp_nh * r_p_disc[:, None] - c_disc[None, :]) ** 2, axis=1) <= R_disc ** 2))
    p_exc_disc = float(binomtest(k_oos_disc, len(zp_nh), f_null_542, alternative="greater").pvalue)
    p_leh1_disc = float(binom.cdf(k_oos_disc, len(zp_nh), f_h1_3d))
    bf10_disc = float(binom.pmf(k_oos_disc, len(zp_nh), f_h1_3d) / max(binom.pmf(k_oos_disc, len(zp_nh), f_null_542), 1e-300))
    # (b) Own-rank CDF mapping: BOTH exact conditional permutation p-value (5000 shuffles of xyzp_nh) AND unconditional binomial vs 542-sky null!
    ord_p = np.argsort(zp_nh)
    r_p_own = np.empty(len(zp_nh)); r_p_own[ord_p] = ((np.arange(len(zp_nh)) + 0.5) / len(zp_nh)) ** (1.0 / 3.0)
    k_oos_own = int(np.sum(np.sum((xyzp_nh * r_p_own[:, None] - c_disc[None, :]) ** 2, axis=1) <= R_disc ** 2))
    perm_own = np.empty(5000, dtype=np.int32)
    for t in range(5000):
        pts_o = xyzp_nh * r_p_own[rng_3d.permutation(len(zp_nh))][:, None]
        perm_own[t] = int(np.sum(np.sum((pts_o - c_disc[None, :]) ** 2, axis=1) <= R_disc ** 2))
    p_perm_own = float((1 + np.sum(perm_own >= k_oos_own)) / 5001.0)
    p_binom_own_vs542 = float(binomtest(k_oos_own, len(zp_nh), f_null_542, alternative="greater").pvalue)
    p_leh1_own = float(binom.cdf(k_oos_own, len(zp_nh), f_h1_3d))
    bf10_own_vs542 = float(binom.pmf(k_oos_own, len(zp_nh), f_h1_3d) / max(binom.pmf(k_oos_own, len(zp_nh), f_null_542), 1e-300))

    sphere3d_oos = {
        "footprint": {"l_step": 0.04, "V_hemi": 0.286, "R": round(float(R_disc), 5),
                      "center": [round(float(x), 4) for x in c_disc],
                      "K_disc": K_disc_3d, "N_disc": int(len(nh542)), "f_H1": round(f_h1_3d, 4), "f_null_542": round(f_null_542, 4)},
        "disc_cdf": {"k": k_oos_disc, "n": int(len(zp_nh)), "p_exc_vs_542null": round(p_exc_disc, 4),
                     "p_le_k_H1": round(p_leh1_disc, 4), "BF10": round(bf10_disc, 3)},
        "own_rank_cdf": {"k": k_oos_own, "n": int(len(zp_nh)),
                         "perm_null_mean": round(float(perm_own.mean()), 2), "p_perm_exact": round(p_perm_own, 4),
                         "p_binom_vs_542null": round(p_binom_own_vs542, 4), "p_le_k_H1": round(p_leh1_own, 4),
                         "BF10_vs_542null": round(bf10_own_vs542, 3)},
    }
    out["pillar4_oos"] = {
        "N_post": int(len(zp)), "N_NH": int(len(zp_nh)), "N_SH": int(len(zp_sh)),
        "ks_z_542_vs_post22_NH": {"med_542": round(float(np.median(nh542[:, 0])), 3),
                                  "med_post22": round(float(np.median(zp_nh)), 3),
                                  "KS_D": round(float(ks_z_oos.statistic), 4), "KS_p": round(float(ks_z_oos.pvalue), 4)},
        "tests": oos_list, "sphere3d_HCBGW2026_test": sphere3d_oos,
    }

    # Pillar 5: Planck 2018 LCDM cosmic variance vs shot noise + convergence table (aligned at exact z_mid=1.5195!)
    k_g, P0_g = build_power_spectrum(dk_lin=1e-5, k_split=0.06, nk_hi=500)
    sig8 = sigma_tophat_sphere(8.0 / h, 0.0, k_g, P0_g)
    s_th = sigma_tophat_sphere(100.0, 0.0, k_g, P0_g)
    s_co, _ = sigma_conical_cap_shell(0.0, 100.0, -1.0, 0.0, k_g, P0_g, l_max=10, nr=120, k_cut=0.5)
    r1_24, r2_24 = comoving_distance_Mpc(0.938), comoving_distance_Mpc(2.101)
    z_mid_24 = 0.5 * (0.938 + 2.101)
    conv_w = []
    for dk_, lm_, nr_, kc_ in [(5e-5, 20, 120, 0.02), (2e-5, 30, 200, 0.03), (1e-5, 40, 250, 0.04), (5e-6, 55, 320, 0.055)]:
        kk, PP = build_power_spectrum(dk_lin=dk_, k_split=max(kc_, 0.06))
        sm, vv = sigma_conical_cap_shell(r1_24, r2_24, 1.0 - 0.31, z_mid_24, kk, PP, l_max=lm_, nr=nr_, k_cut=kc_)
        sm_eq = sigma_tophat_sphere((3.0 * vv / (4.0 * np.pi)) ** (1.0 / 3.0), z_mid_24, kk, PP)
        conv_w.append({"dk": dk_, "l_max": lm_, "nr": nr_, "k_cut": kc_, "z_mid": z_mid_24, "sigma_m": sm, "sigma_m_equiv_sphere": sm_eq})
    fmap = {x["name"]: x["disc"] for x in oos_list}
    gh_x, gh_w = np.polynomial.hermite.hermgauss(31)
    gh_w = gh_w / np.sqrt(np.pi)
    structs = []
    for sn, z1, z2, cpi, Kd, Nd, f0, kc_ in [
        ("HCBGW-2014", 1.6, 2.1, 0.50, fmap["HCBGW-2014"][0], fmap["HCBGW-2014"][1], fmap["HCBGW-2014"][3], 0.04),
        ("HCBGW-2024", 0.938, 2.101, 0.62, fmap["HCBGW-2024"][0], fmap["HCBGW-2024"][1], fmap["HCBGW-2024"][3], 0.04),
        ("HCBGW-2025", 0.33, 2.43, 0.70, fmap["HCBGW-2025"][0], fmap["HCBGW-2025"][1], fmap["HCBGW-2025"][3], 0.04),
        ("HCBGW-2026_3D", 0.50, 2.50, 0.62, K_disc_3d, int(len(nh542)), f_null_542, 0.04),
        ("GGR-2024", 0.748, 0.8595, 0.14, fmap["GGR-2024"][0], fmap["GGR-2024"][1], fmap["GGR-2024"][3], 0.06),
    ]:
        r1, r2 = comoving_distance_Mpc(z1), comoving_distance_Mpc(z2)
        sm, Vm = sigma_conical_cap_shell(r1, r2, 1.0 - cpi / 2.0, 0.5 * (z1 + z2), k_g, P0_g, l_max=45, nr=260, k_cut=kc_)
        EK = Nd * f0; d_obs = (Kd - EK) / EK; s_shot = np.sqrt((1.0 - f0) / EK)
        # Marginal likelihood ratio Z_LCDM(b=2) / Z_0
        z0 = binom.pmf(Kd, Nd, f0)
        ps = np.clip(f0 * (1.0 + np.sqrt(2.0) * (2.0 * sm) * gh_x), 1e-9, 1.0 - 1e-9)
        z_lc = float(np.sum(gh_w * binom.pmf(Kd, Nd, ps)))
        structs.append({"name": sn, "V_Gpc3": round(Vm / 1e9, 2), "R_eff_Mpc": round((3 * Vm / (4 * np.pi)) ** (1 / 3), 1),
                        "sigma_m": sm, "delta_obs": round(d_obs, 4), "sigma_shot": round(s_shot, 4),
                        "delta_over_2sigm": round(d_obs / (2 * sm), 1), "delta_over_4sigm": round(d_obs / (4 * sm), 1),
                        "shot_over_2sigm": round(s_shot / (2 * sm), 1), "Z_lcdm_over_Z0": round(z_lc / max(z0, 1e-300), 6)})
    out["pillar5_lcdm"] = {"sigma8_check": sig8, "R100_rel_diff": abs(s_th - s_co) / s_th, "convergence": conv_w, "structures": structs}
    out["runtime_s"] = round(time.time() - t0, 1)
    return out


def run_pillar2_l001():
    """+1 resolution step beyond GRBSpherical2025 l=0.02: exact l=0.01 polar-cone grid (M=612,099, matching arXiv:2608.29687 spacing)."""
    t0 = time.time()
    hv = load_horvath_2604()
    u_nh, r_nh, pts_nh = hv["nh_u"], hv["nh_r"], hv["nh_pts"]
    u_sh, r_sh, pts_sh = hv["sh_u"], hv["sh_r"], hv["sh_pts"]
    G_main = np.arange(1, 501) * 0.001
    G_sm = np.arange(1, 101) * 0.0001
    g01 = build_horvath_cone_grid(0.01, True)
    Ko_nh = compute_K_gr2(g01, pts_nh, 0.001, 500, False)
    Ko_sh = compute_K_gr2(g01, pts_sh, 0.001, 500, True)
    Kmc_nh = run_mc_gr2(g01, u_nh, r_nh, 0.001, 500, 500, 202691, False)
    Kmc_sh = run_mc_gr2(g01, u_sh, r_sh, 0.001, 500, 500, 202692, True)
    rn = eval_gr2_lee(Ko_nh, Kmc_nh, G_main)
    rs = eval_gr2_lee(Ko_sh, Kmc_sh, G_main)
    rn_band = eval_gr2_lee(Ko_nh, Kmc_nh, G_main, 0.25, 0.35); rn_band.pop("min_p_mc"); rn_band.pop("zmc")
    p2_wy = float((1 + np.sum(np.minimum(rn["min_p_mc"], rs["min_p_mc"]) <= min(rn["min_p_pw"], rs["min_p_pw"]) + 1e-15)) / 501.0)
    p2_z = float((1 + np.sum(np.maximum(rn["zmc"], rs["zmc"]) >= max(rn["Z_max"], rs["Z_max"]) - 1e-12)) / 501.0)
    rn.pop("min_p_mc"); rn.pop("zmc"); rs.pop("min_p_mc"); rs.pop("zmc")
    headline_nh = {}
    for idx in [267, 268, 269, 270, 273]:
        col = Kmc_nh[:, idx]; ko = int(Ko_nh[idx])
        headline_nh[f"gr2_{G_main[idx]:.3f}"] = {
            "K": ko, "mc_mean": round(float(col.mean()), 2), "mc_std": round(float(col.std()), 2),
            "p_gt": round(float(np.mean(col > ko)), 5), "p_ge": round(float(np.mean(col >= ko)), 5),
            "p_pool": round(float((1 + np.sum(col >= ko)) / 501.0), 5),
        }
    Ko_sh_sm = compute_K_gr2(g01, pts_sh, 0.0001, 100, True)
    Kmc_sh_sm = run_mc_gr2(g01, u_sh, r_sh, 0.0001, 100, 500, 202693, True)
    rsm = eval_gr2_lee(Ko_sh_sm, Kmc_sh_sm, G_sm, 0.0001, 0.010); rsm.pop("min_p_mc"); rsm.pop("zmc")
    headline_sh_sm = {}
    for idx in [18, 19, 20, 21, 22, 23]:
        col = Kmc_sh_sm[:, idx]; ko = int(Ko_sh_sm[idx])
        headline_sh_sm[f"gr2_{G_sm[idx]:.4f}"] = {
            "K": ko, "mc_mean": round(float(col.mean()), 2), "mc_std": round(float(col.std()), 2),
            "p_ge": round(float(np.mean(col >= ko)), 5), "p_pool": round(float((1 + np.sum(col >= ko)) / 501.0), 5),
        }
    return {
        "l_step": 0.01, "M_grid_cone": int(len(g01)),
        "NH": rn, "SH": rs, "Both_wy": p2_wy, "Both_Z": p2_z,
        "NH_band_gr2_025_035": rn_band,
        "NH_headline_gr2": headline_nh,
        "SH_small_scale_0001_0010": rsm,
        "SH_small_scale_headline": headline_sh_sm,
        "runtime_s": round(time.time() - t0, 1),
    }


def run_pillar3_2d_diag():
    """Diagnostic decomposition of the 2D angular sky-fixed shift:
    (1) N-vs-S ecliptic asymmetry in Swift BAT (2-param continuous BAT * |b|-extinction),
    (2) Disjoint non-redshift Swift BAT triggers (N=855) * smooth |b|-extinction via exact
        duplicate-free rejection sampling, and 2D cap comparison against Swift spec-z and grb542."""
    t0 = time.time()
    hv = load_horvath_2604()
    sw = load_swift_clean()
    d542 = load_grb542()
    nh542 = d542[d542[:, 3] >= 0]; nh542 = nh542[np.argsort(nh542[:, 0])]
    has_z = ~np.isnan(sw["z_spec"])
    sin_b = np.abs(np.sin(np.deg2rad(sw["b"])))
    X_b = np.column_stack([np.ones(len(has_z)), sin_b, sin_b ** 2])
    yv = has_z.astype(float)
    w_b = minimize(lambda w: np.sum(np.logaddexp(0.0, X_b @ w) - yv * (X_b @ w)), np.zeros(3),
                   jac=lambda w: X_b.T @ (1.0 / (1.0 + np.exp(-np.clip(X_b @ w, -30, 30))) - yv), method="BFGS").x
    p_opt_sw = 1.0 / (1.0 + np.exp(-(X_b @ w_b)))

    # 1. N-vs-S ecliptic pole asymmetry in all N=2044 Swift BAT detections
    nside = 64; npix = hp.nside2npix(nside)
    lp, bp = hp.pix2ang(nside, np.arange(npix), nest=True, lonlat=True); mnh = bp >= 0
    sc_all = SkyCoord(l=lp * u.deg, b=bp * u.deg, frame="galactic")
    s_el_all = np.sin(np.deg2rad(sc_all.barycentrictrueecliptic.lat.deg))
    s_el_sw = np.sin(np.deg2rad(sw["elat"]))
    r_sym = minimize(lambda p: -np.sum(p[0] * np.abs(s_el_sw)) + len(s_el_sw) * np.log(np.mean(np.exp(p[0] * np.abs(s_el_all)))), [0.3])
    r_asym = minimize(lambda p: -np.sum(p[0] * s_el_sw + p[1] * np.abs(s_el_sw)) + len(s_el_sw) * np.log(np.mean(np.exp(p[0] * s_el_all + p[1] * np.abs(s_el_all)))), [0.0, 0.3])
    p0, p1 = float(r_asym.x[0]), float(r_asym.x[1])
    lr_ns = float(2.0 * (r_sym.fun - r_asym.fun))
    p_ns = float(chi2.sf(lr_ns, 1))

    # High-latitude (b>=30) disjoint non-z NH BAT Rayleigh longitude dipole
    m_hi_noz = (sw["b"] >= 30.0) & (~has_z)
    l_hi = np.deg2rad(sw["l"][m_hi_noz])
    R_hi = float(np.hypot(np.cos(l_hi).mean(), np.sin(l_hi).mean()))
    l_hi_m = float(np.rad2deg(np.arctan2(np.sin(l_hi).mean(), np.cos(l_hi).mean())) % 360.0)
    p_hi = float(np.exp(-len(l_hi) * R_hi ** 2))

    # 2. 2D HCBGW-2024 cap (98.1, +61.2, 0.62*pi) across populations
    l0, b0 = np.deg2rad(98.1), np.deg2rad(61.2)
    v0 = np.array([np.cos(b0) * np.cos(l0), np.cos(b0) * np.sin(l0), np.sin(b0)])
    ct = 1.0 - 0.62 / 2.0
    m_noz = (sw["b"] >= 0.0) & (~has_z)
    m_sw_z = (sw["b"] >= 0.0) & has_z
    m_pre_z = m_sw_z & (sw["yymmdd"] <= 220831)
    m_post_z = m_sw_z & (sw["yymmdd"] > 220831)
    p_noz = p_opt_sw[m_noz]; p_noz /= p_noz.sum()
    u_noz_gal = sw["xyz"][m_noz]
    f_noz_raw = float(np.mean((u_noz_gal @ v0) >= ct))
    f_noz_ext = float(np.sum(p_noz * ((u_noz_gal @ v0) >= ct)))
    k_sw_z, n_sw_z = int(np.sum((sw["xyz"][m_sw_z] @ v0) >= ct)), int(m_sw_z.sum())
    k_pre_z, n_pre_z = int(np.sum((sw["xyz"][m_pre_z] @ v0) >= ct)), int(m_pre_z.sum())
    k_post_z, n_post_z = int(np.sum((sw["xyz"][m_post_z] @ v0) >= ct)), int(m_post_z.sum())
    k_542, n_542 = int(np.sum((nh542[:, 1:4] @ v0) >= ct)), int(len(nh542))

    # 3. 3D sphere null shifts under (a) 2-param asymmetric BAT*ext (continuous) and
    #    (b) exact duplicate-free rejection sampling from disjoint N=855 BAT_noz * P_opt(|sin b|)
    s_el_nh = s_el_all[mnh]; sb_nh = np.sin(np.deg2rad(bp[mnh]))
    p_cont2 = np.exp(p0 * s_el_nh + p1 * np.abs(s_el_nh)) / (1.0 + np.exp(-(w_b[0] + w_b[1] * sb_nh + w_b[2] * sb_nh ** 2)))
    p_cont2 /= p_cont2.sum()
    lr_p, br_p = np.deg2rad(lp[mnh]), np.deg2rad(bp[mnh])
    hnh_horv = np.column_stack([np.cos(br_p) * np.sin(lr_p), np.cos(br_p) * np.cos(lr_p), np.sin(br_p)])
    hnh_gal = np.column_stack([np.cos(br_p) * np.cos(lr_p), np.cos(br_p) * np.sin(lr_p), np.sin(br_p)])
    lr_n, br_n = np.deg2rad(sw["l"][m_noz]), np.deg2rad(sw["b"][m_noz])
    u_noz_horv = np.column_stack([np.cos(br_n) * np.sin(lr_n), np.cos(br_n) * np.cos(lr_n), np.sin(br_n)])
    acc_p = p_opt_sw[m_noz] / p_opt_sw[m_noz].max()

    rng = np.random.default_rng(2026901)
    g02 = build_horvath_cone_grid(0.02, True)
    G_main = np.arange(1, 501) * 0.001
    Ko_h = compute_K_gr2(g02, hv["nh_pts"], 0.001, 500, False)
    K_c2_h = np.empty((500, 500), dtype=np.int16)
    K_rj_h = np.empty((500, 500), dtype=np.int16)
    for t in range(500):
        pix = rng.choice(len(hnh_horv), size=len(hv["nh_r"]), replace=True, p=p_cont2)
        K_c2_h[t] = compute_K_gr2(g02, hnh_horv[pix] * hv["nh_r"][:, None], 0.001, 500, False)
        while True:
            acc = np.flatnonzero(rng.random(len(acc_p)) < acc_p)
            if len(acc) >= len(hv["nh_r"]): break
        ix = rng.choice(acc, size=len(hv["nh_r"]), replace=False)
        K_rj_h[t] = compute_K_gr2(g02, u_noz_horv[ix] * hv["nh_r"][:, None], 0.001, 500, False)
    rc2_h = eval_gr2_lee(Ko_h, K_c2_h, G_main); rc2_h.pop("min_p_mc"); rc2_h.pop("zmc")
    rrj_h = eval_gr2_lee(Ko_h, K_rj_h, G_main); rrj_h.pop("min_p_mc"); rrj_h.pop("zmc")

    # Also on rank-based l=0.04 sphere (V_hemi=0.286, K_obs=126, 300 mocks)
    g04 = build_hemi_grid(0.04, +1)
    r_rank = ((np.arange(len(nh542)) + 0.5) / len(nh542)) ** (1.0 / 3.0)
    V_main = np.arange(1, 501) * 0.001
    Ko_r = compute_KV_fast(g04, nh542[:, 1:4] * r_rank[:, None], 0.001, 500)
    K_c2_r = np.empty((300, 500), dtype=np.int16)
    K_rj_r = np.empty((300, 500), dtype=np.int16)
    for t in range(300):
        pix = rng.choice(len(hnh_gal), size=len(r_rank), replace=True, p=p_cont2)
        K_c2_r[t] = compute_KV_fast(g04, hnh_gal[pix] * r_rank[:, None], 0.001, 500)
        while True:
            acc = np.flatnonzero(rng.random(len(acc_p)) < acc_p)
            if len(acc) >= len(r_rank): break
        ix = rng.choice(acc, size=len(r_rank), replace=False)
        K_rj_r[t] = compute_KV_fast(g04, u_noz_gal[ix] * r_rank[:, None], 0.001, 500)
    rc2_r = eval_3d_lee(Ko_r, K_c2_r, V_main); rc2_r.pop("min_p_mc"); rc2_r.pop("zmc")
    rrj_r = eval_3d_lee(Ko_r, K_rj_r, V_main); rrj_r.pop("min_p_mc"); rrj_r.pop("zmc")

    return {
        "bat_ecl_ns_asymmetry": {
            "N_elat_pos": int(np.sum(sw["elat"] > 0)), "N_elat_neg": int(np.sum(sw["elat"] < 0)),
            "NEP_over_plane": round(float(np.exp(p0 + p1)), 3), "SEP_over_plane": round(float(np.exp(-p0 + p1)), 3),
            "LR_ns": round(lr_ns, 2), "p_ns": p_ns,
        },
        "bat_NH_bge30_noz_rayleigh": {"N": int(len(l_hi)), "l_deg": round(l_hi_m, 1), "R": round(R_hi, 4), "p": p_hi},
        "cap_HCBGW24_2d_comparison": {
            "iso_area_frac": 0.31,
            "bat_noz_raw_frac": round(f_noz_raw, 4),
            "bat_noz_ext_weighted_frac": round(f_noz_ext, 4),
            "swift_NH_specz": {"k": k_sw_z, "n": n_sw_z, "frac": round(k_sw_z / n_sw_z, 4),
                               "p_binom_2sided_vs_bat_noz_ext": round(float(binomtest(k_sw_z, n_sw_z, f_noz_ext).pvalue), 4)},
            "swift_NH_specz_pre22": {"k": k_pre_z, "n": n_pre_z, "frac": round(k_pre_z / n_pre_z, 4)},
            "swift_NH_specz_post22": {"k": k_post_z, "n": n_post_z, "frac": round(k_post_z / n_post_z, 4)},
            "grb542_NH": {"k": k_542, "n": n_542, "frac": round(k_542 / n_542, 4),
                          "p_binom_2sided_vs_bat_noz_ext": round(float(binomtest(k_542, n_542, f_noz_ext).pvalue), 4),
                          "p_binom_greater_vs_bat_noz_ext": round(float(binomtest(k_542, n_542, f_noz_ext, alternative="greater").pvalue), 4)},
        },
        "horvath_gr2_0268_l002_N500": {
            "K_obs": int(Ko_h[267]),
            "asym_2param_mean": round(float(K_c2_h[:, 267].mean()), 2), "asym_2param_std": round(float(K_c2_h[:, 267].std()), 2),
            "asym_2param_p_wy": rc2_h["p_global_wy"], "asym_2param_p_Z": rc2_h["p_global_Z"],
            "disjoint_bat_noz_rej_mean": round(float(K_rj_h[:, 267].mean()), 2), "disjoint_bat_noz_rej_std": round(float(K_rj_h[:, 267].std()), 2),
            "disjoint_bat_noz_rej_p_wy": rrj_h["p_global_wy"], "disjoint_bat_noz_rej_p_Z": rrj_h["p_global_Z"],
            "expected_accepted_pool": round(float(acc_p.sum()), 1),
        },
        "rank_V0286_l004_N300": {
            "K_obs": int(Ko_r[285]),
            "asym_2param_mean": round(float(K_c2_r[:, 285].mean()), 2), "asym_2param_std": round(float(K_c2_r[:, 285].std()), 2),
            "asym_2param_p_wy": rc2_r["p_global_wy"], "asym_2param_p_Z": rc2_r["p_global_Z"],
            "disjoint_bat_noz_rej_mean": round(float(K_rj_r[:, 285].mean()), 2), "disjoint_bat_noz_rej_std": round(float(K_rj_r[:, 285].std()), 2),
            "disjoint_bat_noz_rej_p_wy": rrj_r["p_global_wy"], "disjoint_bat_noz_rej_p_Z": rrj_r["p_global_Z"],
        },
        "runtime_s": round(time.time() - t0, 1),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pillar", choices=["all", "1", "2", "2_exact", "2_l001", "3_diag", "345"], default="all")
    ap.add_argument("--out", default=os.path.join(HERE, "results_pc002790.json"))
    ap.add_argument("--merge", action="store_true", help="Merge updated pillar(s) into existing --out JSON")
    args = ap.parse_args()
    res = {}
    if args.merge and os.path.isfile(args.out):
        with open(args.out) as f:
            res = json.load(f)
    if args.pillar in ("all", "345"):
        res["pillar345"] = run_pillars345()
        print("Pillars 3-5 done in", res["pillar345"]["runtime_s"], "s", flush=True)
    if args.pillar in ("all", "3_diag"):
        res["pillar3_2d_diag"] = run_pillar3_2d_diag()
        print("Pillar 3 2D angular diagnostic done in", res["pillar3_2d_diag"]["runtime_s"], "s", flush=True)
    if args.pillar in ("all", "2"):
        res["pillar2"] = run_pillar2()
        print("Pillar 2 (rank-based) done in", res["pillar2"]["runtime_s"], "s", flush=True)
    if args.pillar in ("all", "2_exact"):
        res["pillar2_exact"] = run_pillar2_exact()
        print("Pillar 2 exact (arXiv:2604.13712 + origin audit) done in", res["pillar2_exact"]["runtime_s"], "s", flush=True)
    if args.pillar in ("all", "2_l001"):
        res["pillar2_exact_l001"] = run_pillar2_l001()
        print("Pillar 2 exact l=0.01 (arXiv:2608.29687 spacing) done in", res["pillar2_exact_l001"]["runtime_s"], "s", flush=True)
    if args.pillar in ("all", "1"):
        res["pillar1"] = run_pillar1()
        print("Pillar 1 done in", res["pillar1"]["runtime_s"], "s", flush=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("Wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
