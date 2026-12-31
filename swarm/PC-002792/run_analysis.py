#!/usr/bin/env python3
"""
PC-002792: Persistent-homology Betti-number loop and component anomalies in
Planck CMB excursion sets.

Reproduces all topological verifications, exact interior vs mask-bridging
relative loop decomposition (b_1 = b_{1,int} + b_{1,rel}), converged
N_sim=20,000 (N_side=16,32), N_sim=5,000 (N_side=64), and N_sim=2,000
(N_side=128) isotropic Gaussian LCDM + phase-randomized observed-C_l +
variance-matched ensembles, discrete non-Gaussian tail vs Gaussian z-score
quantification, joint multi-scale/multi-threshold look-elsewhere p-values,
Cold-Spot ablation, PR3/PR4 cross-method & half-mission noise systematics,
mask-preprocessing ablations, and Galactic hemisphere local-vs-global
standardization tests (Pranav & Buchert 2025).

Primary analysis suite using the smooth-then-degrade common mask
(mask_common_sm{fwhm}_ns{nside} < 0.9), plus mask-preprocessing ablations.
For the Pranav (2022, Appendix A.2) degrade-then-smooth mask null suite and
NILC Southern-hemisphere diagnostic, see run_degfirst_mask_analysis.py.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  PYTHONUSERBASE=$PWD/.local python3 run_analysis.py
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
local_sp = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(local_sp) and local_sp not in sys.path:
    sys.path.insert(0, local_sp)

import numpy as np
import healpy as hp
import numba as nb
import gudhi
from scipy.spatial import ConvexHull
from scipy.stats import skew, kurtosis, chi2, poisson

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "results_summary.json")

NUS = np.linspace(-3.0, 3.0, 13)  # -3.0, -2.5, ..., +3.0 (exact Pranav 2022 levels!)
IDX_B0 = np.arange(6, 13)         # nu in [0.0, +3.0] (7 levels, matching Pranav k_{b0}=[0:6])
IDX_B1 = np.arange(0, 7)          # nu in [-3.0, 0.0] (7 levels, matching Pranav k_{b1}=[-6:0])
IDX_EC = np.arange(0, 13)         # nu in [-3.0, +3.0] (13 levels)

# CMB Cold Spot center (Vielva et al. 2004; Planck 2018 VII): (l, b) = (209 deg, -57 deg)
CS_VEC = hp.ang2vec(np.radians(90.0 - (-57.0)), np.radians(209.0))


def build_triangulation_with_dual(nside):
    """Convex-hull triangulation of HEALPix pixel centers on S^2 + dual edge graph."""
    npix = hp.nside2npix(nside)
    pts = np.vstack(hp.pix2vec(nside, np.arange(npix))).T
    hull = ConvexHull(pts)
    tris = hull.simplices.astype(np.int32)
    F = len(tris)
    assert F == 2 * npix - 4
    e01 = np.sort(tris[:, [0, 1]], axis=1)
    e12 = np.sort(tris[:, [1, 2]], axis=1)
    e20 = np.sort(tris[:, [2, 0]], axis=1)
    all_e = np.vstack([e01, e12, e20])
    tri_ids = np.tile(np.arange(F, dtype=np.int32), 3)
    keys = all_e[:, 0].astype(np.int64) * npix + all_e[:, 1].astype(np.int64)
    order = np.argsort(keys)
    keys_s = keys[order]
    assert np.all(keys_s[0::2] == keys_s[1::2])
    edges = all_e[order[0::2]].astype(np.int32)
    dual_edges = np.column_stack([tri_ids[order[0::2]], tri_ids[order[1::2]]]).astype(np.int32)
    assert len(edges) == 3 * npix - 6
    return tris, edges, dual_edges


@nb.njit(cache=True)
def _uf_find(parent, x):
    root = x
    while parent[root] != root:
        root = parent[root]
    while parent[x] != root:
        nxt = parent[x]
        parent[x] = root
        x = nxt
    return root


@nb.njit(cache=True)
def count_mask_components(mask_bool, edges):
    """Exact number of connected components of the masked subcomplex M in the S^2 triangulation."""
    V = len(mask_bool)
    parent = np.arange(V, dtype=np.int32)
    for i in range(len(edges)):
        u = edges[i, 0]; v = edges[i, 1]
        if mask_bool[u] and mask_bool[v]:
            ru = _uf_find(parent, u); rv = _uf_find(parent, v)
            if ru != rv:
                parent[rv] = ru
    cnt = 0
    for i in range(V):
        if mask_bool[i] and _uf_find(parent, i) == i:
            cnt += 1
    return cnt


@nb.njit(cache=True)
def fast_relative_betti_s2(vals, mask_bool, tris, edges, dual_edges, nus):
    """Exact relative persistent homology Betti numbers b_0, b_1 (= b1_int + b1_rel), b_2
    of (E(nu) cup M, M) on triangulated S^2 via Primal 0D + Alexander-Dual 0D Union-Find."""
    V = len(vals)
    E = len(edges)
    F = len(tris)
    K = len(nus)
    INF_G = -1e9
    EPS_INF = INF_G + 1e3

    g = np.empty(V, dtype=np.float64)
    for i in range(V):
        g[i] = INF_G if mask_bool[i] else -vals[i]

    e_val = np.empty(E, dtype=np.float64)
    for i in range(E):
        u = edges[i, 0]; v = edges[i, 1]
        gu = g[u]; gv = g[v]
        e_val[i] = gu if gu >= gv else gv

    e_ord = np.argsort(e_val)
    parent = np.arange(V, dtype=np.int32)
    birth = g.copy()
    t_arr = -nus

    b0 = np.zeros(K, dtype=np.int32)
    b1_rel = np.zeros(K, dtype=np.int32)

    for idx in range(E):
        ei = e_ord[idx]
        u = edges[ei, 0]; v = edges[ei, 1]
        ru = _uf_find(parent, u); rv = _uf_find(parent, v)
        if ru != rv:
            if birth[ru] < birth[rv] or (birth[ru] == birth[rv] and ru < rv):
                elder, younger = ru, rv
            else:
                elder, younger = rv, ru
            parent[younger] = elder
            b_y = birth[younger]
            d_y = e_val[ei]
            if b_y < EPS_INF:
                if d_y > EPS_INF:
                    for k in range(K):
                        if d_y <= t_arr[k]:
                            b1_rel[k] += 1
            else:
                if d_y > b_y:
                    for k in range(K):
                        if b_y <= t_arr[k] and t_arr[k] < d_y:
                            b0[k] += 1

    root0 = _uf_find(parent, 0)
    if birth[root0] >= EPS_INF:
        b_r = birth[root0]
        for k in range(K):
            if b_r <= t_arr[k]:
                b0[k] += 1

    t_val = np.empty(F, dtype=np.float64)
    for i in range(F):
        g0 = g[tris[i, 0]]; g1 = g[tris[i, 1]]; g2 = g[tris[i, 2]]
        m = g0 if g0 >= g1 else g1
        t_val[i] = m if m >= g2 else g2

    d_ord = np.argsort(-e_val)
    d_parent = np.arange(F, dtype=np.int32)
    d_birth = t_val.copy()

    b1_int = np.zeros(K, dtype=np.int32)
    b2 = np.zeros(K, dtype=np.int32)

    for idx in range(E):
        ei = d_ord[idx]
        t0 = dual_edges[ei, 0]; t1 = dual_edges[ei, 1]
        r0 = _uf_find(d_parent, t0); r1 = _uf_find(d_parent, t1)
        if r0 != r1:
            if d_birth[r0] > d_birth[r1] or (d_birth[r0] == d_birth[r1] and r0 < r1):
                elder, younger = r0, r1
            else:
                elder, younger = r1, r0
            d_parent[younger] = elder
            b1_pair = e_val[ei]
            d1_pair = d_birth[younger]
            if b1_pair < EPS_INF:
                if d1_pair > EPS_INF:
                    for k in range(K):
                        if d1_pair <= t_arr[k]:
                            b2[k] += 1
            else:
                if d1_pair > b1_pair:
                    for k in range(K):
                        if b1_pair <= t_arr[k] and t_arr[k] < d1_pair:
                            b1_int[k] += 1

    root_d = _uf_find(d_parent, 0)
    b2_ess = d_birth[root_d]
    if b2_ess >= EPS_INF:
        for k in range(K):
            if b2_ess <= t_arr[k]:
                b2[k] += 1

    return b0, b1_int + b1_rel, b2, b1_int, b1_rel


def gudhi_relative_betti_verify(vals, mask_bool, tris, nus):
    """Independent GUDHI SimplexTree reference implementation of Pranav (2019, 2022) Eq. 4."""
    INF_G = -1e9
    EPS_INF = INF_G + 1e3
    g = -vals.astype(np.float64).copy()
    g[mask_bool] = INF_G
    st = gudhi.SimplexTree()
    st.insert_batch(tris.T, np.full(len(tris), -1e10))
    for v in range(len(g)):
        st.assign_filtration([v], g[v])
    st.make_filtration_non_decreasing()
    st.compute_persistence(homology_coeff_field=2, min_persistence=-1.0)
    dgm0 = st.persistence_intervals_in_dimension(0)
    dgm1 = st.persistence_intervals_in_dimension(1)
    dgm2 = st.persistence_intervals_in_dimension(2)
    b0 = np.zeros(len(nus), dtype=np.int32)
    b1_int = np.zeros(len(nus), dtype=np.int32)
    b1_rel = np.zeros(len(nus), dtype=np.int32)
    b2 = np.zeros(len(nus), dtype=np.int32)
    if len(dgm0) > 0:
        b, d = dgm0[:, 0], dgm0[:, 1]; is_m = b < EPS_INF
        for i, nu in enumerate(nus):
            t = -nu
            b0[i] = np.sum((~is_m) & (b <= t) & (d > t))
            b1_rel[i] = np.sum(is_m & (d > EPS_INF) & (d <= t))
    if len(dgm1) > 0:
        b, d = dgm1[:, 0], dgm1[:, 1]; is_m = b < EPS_INF
        for i, nu in enumerate(nus):
            t = -nu
            b1_int[i] = np.sum((~is_m) & (b <= t) & (d > t))
            b2[i] += np.sum(is_m & (d > EPS_INF) & (d <= t))
    if len(dgm2) > 0:
        b, d = dgm2[:, 0], dgm2[:, 1]; is_m = b < EPS_INF
        for i, nu in enumerate(nus):
            t = -nu
            b2[i] += np.sum((~is_m) & (b <= t) & (d > t))
    return b0, b1_int + b1_rel, b2, b1_int, b1_rel


def direct_relative_euler(vals, mask_bool, tris, edges, nus):
    """Independent simplicial Euler characteristic V - E + F of relative pair (E(nu) cup M, M)."""
    ec = np.zeros(len(nus), dtype=np.int32)
    for i, nu in enumerate(nus):
        in_EM = mask_bool | (vals >= nu)
        nV = int(np.sum((~mask_bool) & (vals >= nu)))
        e_in = in_EM[edges[:, 0]] & in_EM[edges[:, 1]]
        e_M = mask_bool[edges[:, 0]] & mask_bool[edges[:, 1]]
        t_in = in_EM[tris[:, 0]] & in_EM[tris[:, 1]] & in_EM[tris[:, 2]]
        t_M = mask_bool[tris[:, 0]] & mask_bool[tris[:, 1]] & mask_bool[tris[:, 2]]
        ec[i] = nV - int(np.sum(e_in & (~e_M))) + int(np.sum(t_in & (~t_M)))
    return ec


def mahalanobis_stats(obs_vec, sim_mat):
    """Compute theoretical and empirical Mahalanobis chi^2 p-values (using pseudoinverse for zero-var bins)."""
    mu = sim_mat.mean(axis=0)
    cov = np.cov(sim_mat, rowvar=False)
    # Handle any zero-variance bins cleanly via eigenvalue cutoff
    evals, evecs = np.linalg.eigh(cov)
    keep = evals > 1e-10 * max(evals.max(), 1.0)
    dof = int(np.sum(keep))
    cov_inv = (evecs[:, keep] * (1.0 / evals[keep])) @ evecs[:, keep].T
    diff_sim = sim_mat - mu[None, :]
    d2_sim = np.einsum("ij,jk,ik->i", diff_sim, cov_inv, diff_sim)
    diff_obs = obs_vec - mu
    d2_obs = float(diff_obs @ cov_inv @ diff_obs)
    p_theo = float(chi2.sf(d2_obs, df=dof))
    p_emp = float(np.mean(d2_sim >= d2_obs))
    return {"d2_obs": d2_obs, "dof": dof, "p_theo": p_theo, "p_emp": p_emp}


def two_sided_emp_p(obs_val, sim_arr):
    """Exact discrete two-sided empirical p-value 2*min(P(X>=obs), P(X<=obs)) capped at 1, plus one-sided upper/lower."""
    p_hi = float(np.mean(sim_arr >= obs_val))
    p_lo = float(np.mean(sim_arr <= obs_val))
    return {"p_upper": p_hi, "p_lower": p_lo, "p_twosided": min(1.0, 2.0 * min(p_hi, p_lo))}


def main():
    t0 = time.time()
    results = {
        "limiting_cases": {},
        "mask_topology_theorem": {},
        "real_maps_all_scales": {},
        "single_scale_ensembles": {},
        "joint_multiscale_lee": {},
        "convergence_tables": {},
        "ablations_coldspot_mask_noise": {},
        "hemisphere_normalization_test": {},
    }

    bundle = np.load(os.path.join(DATA_DIR, "planck_multiscale_bundle.npz"))
    with open(os.path.join(DATA_DIR, "metadata.json")) as f:
        meta = json.load(f)
    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    obs_tt = np.loadtxt(os.path.join(DATA_DIR, "planck_tt_full.txt"))

    LMAX_MAX = 512
    Cl_th = np.zeros(LMAX_MAX + 1)
    ells_th = th[:LMAX_MAX - 1, 0].astype(int)
    Cl_th[ells_th] = th[:LMAX_MAX - 1, 1] * (2.0 * np.pi) / (ells_th * (ells_th + 1))

    Cl_obs = np.zeros(LMAX_MAX + 1)
    ells_o = obs_tt[:LMAX_MAX - 1, 0].astype(int)
    Cl_obs[ells_o] = obs_tt[:LMAX_MAX - 1, 1] * (2.0 * np.pi) / (ells_o * (ells_o + 1))

    # Build triangulations for all 4 scales
    SCALES = [(16, 640), (32, 320), (64, 160), (128, 80)]
    tri_cache = {}
    mask_cache = {}
    for nside, fwhm in SCALES:
        tris, edges, dedges = build_triangulation_with_dual(nside)
        tri_cache[nside] = (tris, edges, dedges)
        mk = bundle[f"mask_common_sm{fwhm}_ns{nside}"] < 0.9
        mask_cache[nside] = mk

    # =========================================================================
    # 0. LIMITING-CASE & TOPOLOGICAL VERIFICATION
    # =========================================================================
    print("=== [0] Verifying Exact Relative Persistent Homology Against GUDHI & Euler-Poincare ===", flush=True)
    # 0a. Exact match vs GUDHI and direct Euler-Poincare at N_side=16, 32, 64 (masked & unmasked!)
    for nside, fwhm in [(16, 640), (32, 320), (64, 160)]:
        tris, edges, dedges = tri_cache[nside]
        mk = mask_cache[nside]; unm = ~mk
        m = bundle[f"pr3_smica_sm{fwhm}_ns{nside}"].astype(np.float64)
        z = (m - m[unm].mean()) / m[unm].std()
        b0, b1, b2, b1i, b1r = fast_relative_betti_s2(z, mk, tris, edges, dedges, NUS)
        g0, g1, g2, g1i, g1r = gudhi_relative_betti_verify(z, mk, tris, NUS)
        ec_dir = direct_relative_euler(z, mk, tris, edges, NUS)
        assert np.array_equal(b0, g0) and np.array_equal(b1, g1) and np.array_equal(b2, g2)
        assert np.array_equal(b1i, g1i) and np.array_equal(b1r, g1r)
        assert np.array_equal(b0 - b1 + b2, ec_dir)
        # Also full S^2 (empty mask) check
        empty = np.zeros(len(z), dtype=bool)
        f0, f1, f2, _, _ = fast_relative_betti_s2(z, empty, tris, edges, dedges, NUS)
        gf0, gf1, gf2, _, _ = gudhi_relative_betti_verify(z, empty, tris, NUS)
        assert np.array_equal(f0, gf0) and np.array_equal(f1, gf1) and np.array_equal(f2, gf2)
    # 0b. Pure analytical Adler-Taylor Euler Characteristic limiting case on unmasked S^2 (isotropic Gaussian field):
    # E[EC(nu)] = 2*(1 - Phi(nu)) + (1 / sqrt(2*pi)) * (sigma_1^2 / sigma_0^2) * nu * exp(-nu^2/2)
    # Wait: on unit sphere S^2 (area 4*pi, Euler char 2):
    # E[chi(E(nu))] = 2 * Phi(-nu) + (4*pi / (2*pi)^{3/2}) * (sigma_1^2 / (2 * sigma_0^2)) * nu * exp(-nu^2/2)
    # Note: for isotropic field on S^2, E[|grad f|^2] = sigma_1^2 = sum (2l+1)/(4pi) l(l+1) C_l, so variance of ONE derivative component is sigma_1^2 / 2!
    # Thus GKF formula: E[chi(E(nu))] = 2 * (1 - Phi(nu)) + (1/sqrt(2*pi)) * (sigma_1^2 / sigma_0^2) * nu * exp(-nu^2/2)!
    from scipy.special import erfc
    ns_gkf, fw_gkf = 64, 160
    bl_gkf = hp.gauss_beam(np.radians(fw_gkf / 60.0), lmax=191)
    ells_g = np.arange(2, 192)
    Cl_g = Cl_th[2:192] * (bl_gkf[2:192]**2)
    sig0_sq = float(np.sum((2 * ells_g + 1) / (4 * np.pi) * Cl_g))
    sig1_sq = float(np.sum((2 * ells_g + 1) / (4 * np.pi) * ells_g * (ells_g + 1) * Cl_g))
    ec_gkf_exact = 2.0 * (0.5 * erfc(NUS / np.sqrt(2.0))) + (sig1_sq / sig0_sq) * NUS * np.exp(-0.5 * NUS**2) / np.sqrt(2.0 * np.pi)
    # Compare with 500 unmasked N_side=64 Gaussian sims!
    np.random.seed(20260500)
    tris64, edges64, dedges64 = tri_cache[64]
    empty64 = np.zeros(hp.nside2npix(64), dtype=bool)
    ec_mc_sum = np.zeros(len(NUS))
    Cl_gen64 = np.zeros(192); Cl_gen64[2:] = Cl_g
    for _ in range(400):
        ms = hp.synfast(Cl_gen64, 64, lmax=191, pixwin=False, new=True)
        z = (ms - ms.mean()) / ms.std()
        a0, a1, a2, _, _ = fast_relative_betti_s2(z, empty64, tris64, edges64, dedges64, NUS)
        ec_mc_sum += (a0 - a1 + a2)
    ec_mc_mean = ec_mc_sum / 400.0
    # Relative error at peak |nu|=1.0 (idx 4 and 8)
    gkf_rel_err_nu1 = float(abs(ec_mc_mean[8] - ec_gkf_exact[8]) / abs(ec_gkf_exact[8]))
    results["limiting_cases"] = {
        "exact_match_vs_GUDHI_ns16_32_64_masked_and_full": True,
        "exact_match_vs_direct_Euler_Poincare": True,
        "GKF_unmasked_S2_ns64_nu1_exact": float(ec_gkf_exact[8]),
        "GKF_unmasked_S2_ns64_nu1_MC400": float(ec_mc_mean[8]),
        "GKF_rel_err_at_nu1": gkf_rel_err_nu1,
        "spectral_ratio_sig1sq_over_sig0sq_ns64": float(sig1_sq / sig0_sq),
    }
    print(f"  PASSED! Exact match vs GUDHI & Euler-Poincare; GKF at N_side=64 nu=+1: exact={ec_gkf_exact[8]:.2f} vs MC={ec_mc_mean[8]:.2f} (rel err={gkf_rel_err_nu1:.3f})", flush=True)

    # =========================================================================
    # 1. EXACT MASK TOPOLOGY THEOREM & ALL REAL MAPS ACROSS ALL 4 SCALES
    # =========================================================================
    print("\n=== [1] Mask Topology Theorem & All Real Planck PR3/PR4 Maps ===", flush=True)
    for nside, fwhm in SCALES:
        tris, edges, dedges = tri_cache[nside]
        mk = mask_cache[nside]; unm = ~mk
        n_comp = int(count_mask_components(mk, edges))
        # Also check degrade-first mask and thresholds t in [0.5, 0.8, 0.9, 0.95]
        thresh_scan = {}
        mk_raw = bundle[f"mask_common_sm{fwhm}_ns{nside}"]
        for thr in [0.5, 0.8, 0.9, 0.95]:
            mb = mk_raw < thr
            thresh_scan[f"t_{thr}"] = {
                "f_unm_pct": float(100.0 * (~mb).mean()),
                "n_mask_comp": int(count_mask_components(mb, edges)),
                "b1_rel_floor": int(count_mask_components(mb, edges) - 1),
            }
        mk_df = bundle[f"mask_common_degfirst_sm{fwhm}_ns{nside}"] < 0.9
        results["mask_topology_theorem"][f"ns{nside}"] = {
            "fwhm_arcmin": fwhm,
            "f_unm_pct_t09": float(100.0 * unm.mean()),
            "n_mask_comp_t09": n_comp,
            "b1_rel_floor_t09": n_comp - 1,
            "degfirst_f_unm_pct_t09": float(100.0 * (~mk_df).mean()),
            "degfirst_n_mask_comp_t09": int(count_mask_components(mk_df, edges)),
            "threshold_scan": thresh_scan,
        }
        print(f"  N_side={nside:3d} (FWHM={fwhm:3d}'): f_unm={100*unm.mean():5.2f}%, N_mask_comp={n_comp:3d} -> deterministic b1_rel floor = {n_comp-1:3d} (deg-first floor={int(count_mask_components(mk_df, edges))-1})", flush=True)

        # Compute exact relative Betti numbers for EVERY available real Planck map
        scale_maps = {}
        for mname in meta["maps"]:
            m = bundle[f"{mname}_sm{fwhm}_ns{nside}"].astype(np.float64)
            mu, sd = float(m[unm].mean()), float(m[unm].std())
            z = (m - mu) / sd
            b0, b1, b2, b1i, b1r = fast_relative_betti_s2(z, mk, tris, edges, dedges, NUS)
            ec = b0 - b1 + b2
            scale_maps[mname] = {
                "rms_uK": sd,
                "b0": b0.tolist(), "b1": b1.tolist(), "b2": b2.tolist(),
                "b1_int": b1i.tolist(), "b1_rel": b1r.tolist(), "ec": ec.tolist(),
            }
        results["real_maps_all_scales"][f"ns{nside}"] = scale_maps

    # =========================================================================
    # 2. CONVERGED SINGLE-SCALE & PHASE-RANDOMIZED ENSEMBLES
    #    N_side=16, 32: N_sim=20,000 LCDM + 10,000 PhaseRand_PlanckCl
    #    N_side=64:     N_sim=5,000  LCDM + 2,000  PhaseRand_PlanckCl
    #    N_side=128:    N_sim=2,000  LCDM + 1,000  PhaseRand_PlanckCl
    # =========================================================================
    print("\n=== [2] Running Converged LCDM & Phase-Randomized Planck-Cl Ensembles ===", flush=True)
    SIM_COUNTS = {
        16: (20_000, 10_000),
        32: (20_000, 10_000),
        64: (5_000, 2_000),
        128: (2_000, 1_000),
    }

    for nside, fwhm in SCALES:
        t_s = time.time()
        tris, edges, dedges = tri_cache[nside]
        mk = mask_cache[nside]; unm = ~mk
        n_lcdm, n_pr = SIM_COUNTS[nside]
        lmax_g = min(3 * nside * 2, LMAX_MAX)
        bl = hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax_g)
        scale_res = {}

        # Compute spectral ratio sigma_1 / sigma_0 for LCDM vs Planck Cl_obs at this smoothing scale!
        el = np.arange(2, lmax_g + 1)
        for lbl, Cl_src in [("LCDM", Cl_th), ("Planck_Cl_obs", Cl_obs)]:
            c_sm = Cl_src[2:lmax_g+1] * (bl[2:lmax_g+1]**2)
            s0 = float(np.sqrt(np.sum((2*el+1)/(4*np.pi) * c_sm)))
            s1 = float(np.sqrt(np.sum((2*el+1)/(4*np.pi) * el*(el+1) * c_sm)))
            scale_res[f"theory_sigma0_{lbl}"] = s0
            scale_res[f"theory_sigma1_over_sigma0_{lbl}"] = float(s1 / s0)

        for ens_name, Cl_src, N_S, seed in [
            ("LCDM_Gaussian", Cl_th, n_lcdm, 20260600 + nside),
            ("PhaseRand_PlanckCl", Cl_obs, n_pr, 20260700 + nside),
        ]:
            np.random.seed(seed)
            Cl_sm = Cl_src[:lmax_g + 1] * (bl**2)
            b0_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1i_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            b1r_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            ec_s = np.empty((N_S, len(NUS)), dtype=np.int32)
            rms_s = np.empty(N_S, dtype=np.float64)

            for k in range(N_S):
                ms = hp.synfast(Cl_sm, nside, lmax=lmax_g, pixwin=False, new=True)
                mu, sd = float(ms[unm].mean()), float(ms[unm].std())
                rms_s[k] = sd
                z = (ms - mu) / sd
                a0, a1, a2, a1i, a1r = fast_relative_betti_s2(z, mk, tris, edges, dedges, NUS)
                b0_s[k] = a0; b1_s[k] = a1; b1i_s[k] = a1i; b1r_s[k] = a1r; ec_s[k] = a0 - a1 + a2

            # Compute per-threshold stats + real map comparisons + single-scale LEE + Mahalanobis chi^2!
            ens_out = {
                "N_sim": N_S,
                "rms_mean": float(rms_s.mean()), "rms_std": float(rms_s.std()),
                "b0_mean": b0_s.mean(axis=0).tolist(), "b0_std": b0_s.std(axis=0).tolist(),
                "b1_mean": b1_s.mean(axis=0).tolist(), "b1_std": b1_s.std(axis=0).tolist(),
                "b1_int_mean": b1i_s.mean(axis=0).tolist(), "b1_int_std": b1i_s.std(axis=0).tolist(),
                "b1_rel_mean": b1r_s.mean(axis=0).tolist(), "b1_rel_std": b1r_s.std(axis=0).tolist(),
                "b1_skew": [float(skew(b1_s[:, j])) for j in range(len(NUS))],
                "b1_int_var_over_mean": [float(b1i_s[:, j].var() / max(b1i_s[:, j].mean(), 1e-9)) for j in range(len(NUS))],
                "ec_mean": ec_s.mean(axis=0).tolist(), "ec_std": ec_s.std(axis=0).tolist(),
                "maps_eval": {},
            }

            # Evaluate Poisson goodness-of-fit on b1 vs shifted Poisson on b1_int at nu=-2.5 (idx 1) for ns=32
            if nside == 32:
                v_tot = b1_s[:, 1]
                v_int = b1i_s[:, 1]
                # Compare variance-to-mean ratio (Fano factor): Poisson has F=1.0!
                ens_out["nu_m2p5_fano_total_b1"] = float(v_tot.var() / v_tot.mean())
                ens_out["nu_m2p5_fano_interior_b1"] = float(v_int.var() / v_int.mean())
                ens_out["nu_m2p5_b1_min"] = int(v_tot.min())
                ens_out["nu_m2p5_b1_int_pmf"] = {str(c): float(np.mean(v_int == c)) for c in range(0, 15)}

            # Single-scale look-elsewhere across all 7 thresholds of b_0 (nu>=0) and 7 thresholds of b_1 (nu<=0)!
            # Compute discrete two-sided empirical p for every simulation at every bin
            def min_p_across_bins(sim_sub):
                N, M = sim_sub.shape
                min_p = np.ones(N, dtype=np.float64)
                for j in range(M):
                    col = sim_sub[:, j]
                    # Fast discrete upper & lower tail probabilities via unique counts
                    vals_u, counts_u = np.unique(col, return_counts=True)
                    cdf_le = np.cumsum(counts_u) / N
                    cdf_ge = np.cumsum(counts_u[::-1])[::-1] / N
                    p2_u = np.minimum(1.0, 2.0 * np.minimum(cdf_le, cdf_ge))
                    idx_map = np.searchsorted(vals_u, col)
                    np.minimum(min_p, p2_u[idx_map], out=min_p)
                return min_p

            min_p_b0 = min_p_across_bins(b0_s[:, IDX_B0])
            min_p_b1 = min_p_across_bins(b1_s[:, IDX_B1])
            min_p_both = np.minimum(min_p_b0, min_p_b1)

            for mname, mdat in results["real_maps_all_scales"][f"ns{nside}"].items():
                if mname in ("pr3_smica_hm1", "pr3_smica_hm2") and ens_name != "LCDM_Gaussian":
                    continue
                b0_o = np.array(mdat["b0"], dtype=np.int32)
                b1_o = np.array(mdat["b1"], dtype=np.int32)
                ec_o = np.array(mdat["ec"], dtype=np.int32)

                # Key threshold diagnostics
                z_b0 = [(float(b0_o[j] - b0_s[:, j].mean()) / max(float(b0_s[:, j].std()), 1e-9)) for j in IDX_B0]
                z_b1 = [(float(b1_o[j] - b1_s[:, j].mean()) / max(float(b1_s[:, j].std()), 1e-9)) for j in IDX_B1]
                p2_b0 = [two_sided_emp_p(b0_o[j], b0_s[:, j])["p_twosided"] for j in IDX_B0]
                p2_b1 = [two_sided_emp_p(b1_o[j], b1_s[:, j])["p_twosided"] for j in IDX_B1]
                min_p0_o = float(min(p2_b0)); best_nu0 = float(NUS[IDX_B0[int(np.argmin(p2_b0))]])
                min_p1_o = float(min(p2_b1)); best_nu1 = float(NUS[IDX_B1[int(np.argmin(p2_b1))]])

                m_out = {
                    "b0_z_max_abs": float(max(z_b0, key=abs)),
                    "b0_best_nu": best_nu0, "b0_p2_min": min_p0_o,
                    "b0_p_LEE_scale": float(np.mean(min_p_b0 <= min_p0_o)),
                    "b1_z_max_abs": float(max(z_b1, key=abs)),
                    "b1_best_nu": best_nu1, "b1_p2_min": min_p1_o,
                    "b1_p_LEE_scale": float(np.mean(min_p_b1 <= min_p1_o)),
                    "both_p_LEE_scale": float(np.mean(min_p_both <= min(min_p0_o, min_p1_o))),
                    "chi2_b0": mahalanobis_stats(b0_o[IDX_B0], b0_s[:, IDX_B0]),
                    "chi2_b1": mahalanobis_stats(b1_o[IDX_B1], b1_s[:, IDX_B1]),
                    "chi2_ec": mahalanobis_stats(ec_o[IDX_EC], ec_s[:, IDX_EC]),
                    # Specific headline bins from Pranav (2022):
                    "nu_m3p0_b1": {"obs": int(b1_o[0]), "z": float(z_b1[0]), **two_sided_emp_p(b1_o[0], b1_s[:, 0])},
                    "nu_m2p5_b1": {"obs": int(b1_o[1]), "z": float(z_b1[1]), **two_sided_emp_p(b1_o[1], b1_s[:, 1])},
                    "nu_m2p0_b1": {"obs": int(b1_o[2]), "z": float(z_b1[2]), **two_sided_emp_p(b1_o[2], b1_s[:, 2])},
                    "nu_p0p5_b0": {"obs": int(b0_o[7]), "z": float(z_b0[1]), **two_sided_emp_p(b0_o[7], b0_s[:, 7])},
                }
                ens_out["maps_eval"][mname] = m_out

            # Variance-matched subset test inside LCDM_Gaussian at N_side=16, 32!
            if ens_name == "LCDM_Gaussian" and nside in (16, 32):
                rms_obs = results["real_maps_all_scales"][f"ns{nside}"]["pr3_smica"]["rms_uK"]
                # Subset of pure LCDM realizations with |rms - rms_obs| / rms_obs <= 0.08 (and also low-variance bottom 10%)
                in_band = np.abs(rms_s - rms_obs) / rms_obs <= 0.08
                low10 = rms_s <= np.quantile(rms_s, 0.10)
                hi10 = rms_s >= np.quantile(rms_s, 0.90)
                b1_sm_m25 = results["real_maps_all_scales"][f"ns{nside}"]["pr3_smica"]["b1"][1]
                ens_out["variance_conditioning"] = {
                    "obs_rms_uK": rms_obs,
                    "obs_rms_p_lower": float(np.mean(rms_s <= rms_obs)),
                    "corr_rms_vs_b1_m2p5": float(np.corrcoef(rms_s, b1_s[:, 1])[0, 1]),
                    "corr_rms_vs_b1_m2p0": float(np.corrcoef(rms_s, b1_s[:, 2])[0, 1]),
                    "band_N": int(in_band.sum()),
                    "band_b1_m2p5_mean": float(b1_s[in_band, 1].mean()),
                    "band_b1_m2p5_std": float(b1_s[in_band, 1].std()),
                    "band_p_upper_smica_m2p5": float(np.mean(b1_s[in_band, 1] >= b1_sm_m25)),
                    "low10_rms_b1_m2p5_mean": float(b1_s[low10, 1].mean()),
                    "hi10_rms_b1_m2p5_mean": float(b1_s[hi10, 1].mean()),
                    "low10_rms_b1_m2p0_mean": float(b1_s[low10, 2].mean()),
                    "hi10_rms_b1_m2p0_mean": float(b1_s[hi10, 2].mean()),
                }

            # Convergence table over N_sim for N_side=16, 32 (operating point 10,000, verified at 20,000!)
            if ens_name == "LCDM_Gaussian" and nside in (16, 32):
                conv_rows = []
                b1_sm = np.array(results["real_maps_all_scales"][f"ns{nside}"]["pr3_smica"]["b1"], dtype=np.int32)
                for ns_c in [300, 600, 2000, 5000, 10000, 20000]:
                    sub = b1_s[:ns_c]
                    c_chi2 = mahalanobis_stats(b1_sm[IDX_B1], sub[:, IDX_B1])
                    z25 = float((b1_sm[1] - sub[:, 1].mean()) / sub[:, 1].std())
                    p25 = float(np.mean(sub[:, 1] >= b1_sm[1]))
                    z30 = float((b1_sm[0] - sub[:, 0].mean()) / sub[:, 0].std())
                    p30 = float(np.mean(sub[:, 0] >= b1_sm[0]))
                    conv_rows.append({
                        "N_sim": ns_c,
                        "b1_m2p5_mean": float(sub[:, 1].mean()), "b1_m2p5_std": float(sub[:, 1].std()),
                        "smica_z_m2p5": z25, "smica_p_upper_m2p5": p25,
                        "smica_z_m3p0": z30, "smica_p_upper_m3p0": p30,
                        "chi2_b1_p_theo": c_chi2["p_theo"], "chi2_b1_p_emp": c_chi2["p_emp"],
                    })
                results["convergence_tables"][f"ns{nside}_LCDM"] = conv_rows

            scale_res[ens_name] = ens_out
            sm_ev = ens_out["maps_eval"]["pr3_smica"]
            print(f"  [ns={nside:3d} {ens_name:18s} N={N_S:5d}] SMICA: b1(-2.5)={sm_ev['nu_m2p5_b1']['obs']} (z={sm_ev['nu_m2p5_b1']['z']:+.2f}, p_up={sm_ev['nu_m2p5_b1']['p_upper']:.4f}), chi2_b1 p_emp={sm_ev['chi2_b1']['p_emp']:.4f}, b0(0.5)={sm_ev['nu_p0p5_b0']['obs']} (z={sm_ev['nu_p0p5_b0']['z']:+.2f}), scale_LEE={sm_ev['both_p_LEE_scale']:.4f}", flush=True)
            if "pr4_sevem" in ens_out["maps_eval"]:
                p4_ev = ens_out["maps_eval"]["pr4_sevem"]
                print(f"  [ns={nside:3d} {ens_name:18s} N={N_S:5d}] PR4_SEVEM: b1(-2.5)={p4_ev['nu_m2p5_b1']['obs']} (z={p4_ev['nu_m2p5_b1']['z']:+.2f}, p_up={p4_ev['nu_m2p5_b1']['p_upper']:.4f}), chi2_b1 p_emp={p4_ev['chi2_b1']['p_emp']:.4f}, scale_LEE={p4_ev['both_p_LEE_scale']:.4f}", flush=True)

        results["single_scale_ensembles"][f"ns{nside}"] = scale_res
        print(f"  Finished N_side={nside} in {time.time()-t_s:.1f}s", flush=True)

    # =========================================================================
    # 3. JOINT MULTI-SCALE CORRELATED LOOK-ELSEWHERE (N_sim=2,000 across ALL 4 SCALES!)
    # =========================================================================
    print("\n=== [3] Joint Multi-Scale Correlated Look-Elsewhere (4 scales x 14 bins, N_sim=2,000) ===", flush=True)
    t_j = time.time()
    N_JOINT = 2_000
    np.random.seed(20260800)
    # Draw ONE underlying a_lm realization up to lmax=384 and smooth/evaluate at ALL 4 scales (16, 32, 64, 128)!
    lmax_j = 384
    bls_j = {ns: hp.gauss_beam(np.radians(fw / 60.0), lmax=lmax_j) for ns, fw in SCALES}
    # Store 14 features per scale (7 b0 + 7 b1) -> 56 total bins!
    feat_sims = np.empty((N_JOINT, 56), dtype=np.int32)
    for k in range(N_JOINT):
        alm = hp.synalm(Cl_th[:lmax_j + 1], lmax=lmax_j, new=True)
        for s_idx, (nside, fwhm) in enumerate(SCALES):
            tris, edges, dedges = tri_cache[nside]
            mk = mask_cache[nside]; unm = ~mk
            ms = hp.alm2map(hp.almxfl(alm, bls_j[nside]), nside)
            z = (ms - ms[unm].mean()) / ms[unm].std()
            a0, a1, a2, _, _ = fast_relative_betti_s2(z, mk, tris, edges, dedges, NUS)
            feat_sims[k, s_idx*14:s_idx*14+7] = a0[IDX_B0]
            feat_sims[k, s_idx*14+7:s_idx*14+14] = a1[IDX_B1]

    # Compute exact discrete two-sided p for every sim across all 56 bins AND min_p per sim!
    min_p_joint_sim = np.ones(N_JOINT, dtype=np.float64)
    bin_lookup = []
    for j in range(56):
        col = feat_sims[:, j]
        vu, cu = np.unique(col, return_counts=True)
        cdf_le = np.cumsum(cu) / N_JOINT
        cdf_ge = np.cumsum(cu[::-1])[::-1] / N_JOINT
        p2_u = np.minimum(1.0, 2.0 * np.minimum(cdf_le, cdf_ge))
        bin_lookup.append((col,))
        np.minimum(min_p_joint_sim, p2_u[np.searchsorted(vu, col)], out=min_p_joint_sim)

    joint_maps = {}
    for mname in meta["maps"]:
        if mname in ("pr3_smica_hm1", "pr3_smica_hm2"):
            continue
        obs_56 = np.empty(56, dtype=np.int32)
        for s_idx, (nside, _) in enumerate(SCALES):
            md = results["real_maps_all_scales"][f"ns{nside}"][mname]
            obs_56[s_idx*14:s_idx*14+7] = np.array(md["b0"])[IDX_B0]
            obs_56[s_idx*14+7:s_idx*14+14] = np.array(md["b1"])[IDX_B1]
        p2_obs = np.array([two_sided_emp_p(obs_56[j], feat_sims[:, j])["p_twosided"] for j in range(56)])
        jbest = int(np.argmin(p2_obs))
        s_best, b_best = divmod(jbest, 14)
        ns_best = SCALES[s_best][0]
        kind_best = "b0" if b_best < 7 else "b1"
        nu_best = float(NUS[IDX_B0[b_best]] if b_best < 7 else NUS[IDX_B1[b_best - 7]])
        pmin_o = float(p2_obs[jbest])
        plee_global = float(np.mean(min_p_joint_sim <= pmin_o))
        joint_maps[mname] = {
            "best_nside": ns_best, "best_kind": kind_best, "best_nu": nu_best,
            "p2_local_min": pmin_o, "p_LEE_global_56bins": plee_global,
            "N_eff_56bins": float(plee_global / max(pmin_o, 1e-6)),
        }
        print(f"  [Joint 56-bin LEE {mname:15s}] best=ns{ns_best} {kind_best}(nu={nu_best:+.1f}) p2_loc={pmin_o:.4f} -> p_LEE_global={plee_global:.4f}", flush=True)
    results["joint_multiscale_lee"] = {"N_sim": N_JOINT, "n_bins": 56, "maps": joint_maps}
    print(f"  Finished joint multi-scale LEE in {time.time()-t_j:.1f}s", flush=True)

    # =========================================================================
    # 4. ABLATIONS: COLD SPOT MASKING, MASK PREPROCESSING, AND HALF-MISSION NOISE
    # =========================================================================
    print("\n=== [4] Ablations: Cold Spot, Mask Preprocessing, and Real Planck HM Noise ===", flush=True)
    # 4a. Cold Spot ablation at N_side=16 (640') and N_side=32 (320') with R=10 deg and 15 deg mask!
    cs_ablation = {}
    for nside, fwhm in [(16, 640), (32, 320)]:
        tris, edges, dedges = tri_cache[nside]
        mk_base = mask_cache[nside]
        vecs = np.vstack(hp.pix2vec(nside, np.arange(hp.nside2npix(nside)))).T
        ang_cs = np.degrees(np.arccos(np.clip(vecs @ CS_VEC, -1.0, 1.0)))
        cs_ablation[f"ns{nside}"] = {}
        lmax_g = 3 * nside * 2
        bl = hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax_g)
        Cl_sm = Cl_th[:lmax_g + 1] * (bl**2)
        for rad_deg in [0.0, 10.0, 15.0]:
            mk_cs = mk_base | (ang_cs <= rad_deg) if rad_deg > 0 else mk_base
            unm_cs = ~mk_cs
            # Real SMICA (and PR4 SEVEM if available)
            obs_dict = {}
            for mn in ["pr3_smica", "pr4_sevem"]:
                if mn not in meta["maps"]: continue
                m = bundle[f"{mn}_sm{fwhm}_ns{nside}"].astype(np.float64)
                z = (m - m[unm_cs].mean()) / m[unm_cs].std()
                _, b1, _, b1i, b1r = fast_relative_betti_s2(z, mk_cs, tris, edges, dedges, NUS)
                obs_dict[mn] = {"b1_m3p0": int(b1[0]), "b1i_m3p0": int(b1i[0]), "b1_m2p5": int(b1[1]), "b1i_m2p5": int(b1i[1]), "b1r_m2p5": int(b1r[1])}
            # 3,000 LCDM sims with the EXACT same mask!
            np.random.seed(20260900 + nside + int(rad_deg))
            N_CS = 3_000
            b1_cs = np.empty((N_CS, 2), dtype=np.int32)
            for k in range(N_CS):
                ms = hp.synfast(Cl_sm, nside, lmax=lmax_g, pixwin=False, new=True)
                z = (ms - ms[unm_cs].mean()) / ms[unm_cs].std()
                _, a1, _, _, _ = fast_relative_betti_s2(z, mk_cs, tris, edges, dedges, NUS[:2])
                b1_cs[k] = a1
            sm_d = obs_dict["pr3_smica"]
            cs_ablation[f"ns{nside}"][f"R_{int(rad_deg)}deg"] = {
                "f_unm_pct": float(100.0 * unm_cs.mean()),
                "n_mask_comp": int(count_mask_components(mk_cs, edges)),
                "sim_b1_m3p0_mean": float(b1_cs[:, 0].mean()), "sim_b1_m3p0_std": float(b1_cs[:, 0].std()),
                "sim_b1_m2p5_mean": float(b1_cs[:, 1].mean()), "sim_b1_m2p5_std": float(b1_cs[:, 1].std()),
                "smica_p_up_m3p0": float(np.mean(b1_cs[:, 0] >= sm_d["b1_m3p0"])),
                "smica_p_up_m2p5": float(np.mean(b1_cs[:, 1] >= sm_d["b1_m2p5"])),
                "smica_z_m2p5": float((sm_d["b1_m2p5"] - b1_cs[:, 1].mean()) / max(b1_cs[:, 1].std(), 1e-9)),
                "obs": obs_dict,
            }
            print(f"  [ColdSpot ns={nside} R={rad_deg:4.1f}°] SMICA b1(-3.0)={sm_d['b1_m3p0']}({sm_d['b1i_m3p0']}+rel), p={np.mean(b1_cs[:,0]>=sm_d['b1_m3p0']):.4f} | b1(-2.5)={sm_d['b1_m2p5']}({sm_d['b1i_m2p5']}+rel), z={(sm_d['b1_m2p5']-b1_cs[:,1].mean())/b1_cs[:,1].std():+.2f}, p={np.mean(b1_cs[:,1]>=sm_d['b1_m2p5']):.4f}", flush=True)

    # 4b. Mask preprocessing & threshold ablation at N_side=32 (320') on PR3 SMICA & PR4 SEVEM
    mask_ablation_ns32 = {}
    tris32, edges32, dedges32 = tri_cache[32]
    for mk_key, mk_arr in [
        ("smooth_then_deg_t0.5", bundle["mask_common_sm320_ns32"] < 0.5),
        ("smooth_then_deg_t0.8", bundle["mask_common_sm320_ns32"] < 0.8),
        ("smooth_then_deg_t0.9", bundle["mask_common_sm320_ns32"] < 0.9),
        ("smooth_then_deg_t0.95", bundle["mask_common_sm320_ns32"] < 0.95),
        ("deg_then_smooth_t0.9", bundle["mask_common_degfirst_sm320_ns32"] < 0.9),
        ("unsmoothed_ud_t0.9", bundle["mask_common_ud_ns32"] < 0.9),
    ]:
        unm_m = ~mk_arr
        row = {"f_unm_pct": float(100.0 * unm_m.mean()), "n_mask_comp": int(count_mask_components(mk_arr, edges32))}
        for mn in ["pr3_smica", "pr3_sevem", "pr4_sevem"]:
            if mn not in meta["maps"]: continue
            m = bundle[f"{mn}_sm320_ns32"].astype(np.float64)
            z = (m - m[unm_m].mean()) / m[unm_m].std()
            _, b1, _, b1i, b1r = fast_relative_betti_s2(z, mk_arr, tris32, edges32, dedges32, NUS[:3])
            row[mn] = {"b1_m2p5": int(b1[1]), "b1_int_m2p5": int(b1i[1]), "b1_rel_m2p5": int(b1r[1])}
        mask_ablation_ns32[mk_key] = row

    # 4c. Real Planck Half-Mission Noise Injection Test at N_side=32 (320') and N_side=128 (80')
    hm_noise_test = {}
    if "pr3_smica_hm1" in meta["maps"] and "pr3_smica_hm2" in meta["maps"]:
        for nside, fwhm in [(32, 320), (128, 80)]:
            tris, edges, dedges = tri_cache[nside]
            mk = mask_cache[nside]; unm = ~mk
            noise_map = 0.5 * (bundle[f"pr3_smica_hm1_sm{fwhm}_ns{nside}"].astype(np.float64)
                             - bundle[f"pr3_smica_hm2_sm{fwhm}_ns{nside}"].astype(np.float64))
            m_full = bundle[f"pr3_smica_sm{fwhm}_ns{nside}"].astype(np.float64)
            # Measure RMS of noise vs CMB signal at this scale
            noise_rms = float(noise_map[unm].std())
            sig_rms = float(m_full[unm].std())
            # Add +/- noise_map to 500 LCDM sims (paired comparison!)
            np.random.seed(20261000 + nside)
            lmax_g = min(3 * nside * 2, LMAX_MAX)
            Cl_sm = Cl_th[:lmax_g + 1] * (hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax_g)**2)
            N_NT = 500 if nside == 32 else 200
            db0 = np.empty((N_NT, len(NUS))); db1 = np.empty((N_NT, len(NUS)))
            for k in range(N_NT):
                ms = hp.synfast(Cl_sm, nside, lmax=lmax_g, pixwin=False, new=True)
                sgn = 1.0 if (k % 2 == 0) else -1.0
                ms_n = ms + sgn * noise_map
                z0 = (ms - ms[unm].mean()) / ms[unm].std()
                z1 = (ms_n - ms_n[unm].mean()) / ms_n[unm].std()
                a0, a1, _, _, _ = fast_relative_betti_s2(z0, mk, tris, edges, dedges, NUS)
                c0, c1, _, _, _ = fast_relative_betti_s2(z1, mk, tris, edges, dedges, NUS)
                db0[k] = c0 - a0; db1[k] = c1 - a1
            hm_noise_test[f"ns{nside}"] = {
                "noise_rms_uK": noise_rms, "signal_rms_uK": sig_rms, "noise_to_signal_rms": float(noise_rms / sig_rms),
                "mean_abs_delta_b0_p0p5": float(np.mean(np.abs(db0[:, 7]))),
                "mean_delta_b0_p0p5": float(np.mean(db0[:, 7])),
                "mean_abs_delta_b1_m2p5": float(np.mean(np.abs(db1[:, 1]))),
                "mean_delta_b1_m2p5": float(np.mean(db1[:, 1])),
                "frac_unchanged_b1_m2p5": float(np.mean(db1[:, 1] == 0)),
            }
            print(f"  [HM Noise ns={nside:3d}] noise_rms={noise_rms:.4f} uK (N/S={noise_rms/sig_rms:.2e}), mean|db1(-2.5)|={np.mean(np.abs(db1[:,1])):.4f}, frac_unchanged={np.mean(db1[:,1]==0):.3f}", flush=True)

    results["ablations_coldspot_mask_noise"] = {
        "coldspot_ablation": cs_ablation,
        "mask_preprocessing_ns32": mask_ablation_ns32,
        "hm_noise_injection": hm_noise_test,
    }

    # =========================================================================
    # 5. HEMISPHERICAL LOCAL-VS-GLOBAL STANDARDIZATION TEST (Pranav & Buchert 2025)
    # =========================================================================
    print("\n=== [5] Galactic Hemisphere Local-vs-Global Normalization Test (Pranav & Buchert 2025) ===", flush=True)
    hemi_res = {}
    for nside, fwhm, n_h in [(32, 320, 5_000), (128, 80, 1_000)]:
        tris, edges, dedges = tri_cache[nside]
        mk_full = mask_cache[nside]; unm_full = ~mk_full
        theta, _ = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)))
        is_north = theta < (0.5 * np.pi)
        mk_N = mk_full | (~is_north)
        mk_S = mk_full | is_north
        unm_N = ~mk_N; unm_S = ~mk_S

        # Real maps (SMICA, Commander, NILC, SEVEM, PR4 SEVEM)
        real_h = {}
        for mn in ["pr3_smica", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]:
            if mn not in meta["maps"]: continue
            m = bundle[f"{mn}_sm{fwhm}_ns{nside}"].astype(np.float64)
            mu_f, sd_f = float(m[unm_full].mean()), float(m[unm_full].std())
            mu_N, sd_N = float(m[unm_N].mean()), float(m[unm_N].std())
            mu_S, sd_S = float(m[unm_S].mean()), float(m[unm_S].std())
            z_g = (m - mu_f) / sd_f
            z_Nl = (m - mu_N) / sd_N
            z_Sl = (m - mu_S) / sd_S
            N_loc = fast_relative_betti_s2(z_Nl, mk_N, tris, edges, dedges, NUS)
            N_glo = fast_relative_betti_s2(z_g, mk_N, tris, edges, dedges, NUS)
            S_loc = fast_relative_betti_s2(z_Sl, mk_S, tris, edges, dedges, NUS)
            S_glo = fast_relative_betti_s2(z_g, mk_S, tris, edges, dedges, NUS)
            real_h[mn] = {
                "sd_full": sd_f, "sd_N": sd_N, "sd_S": sd_S, "ratio_sdN_sdS": float(sd_N / sd_S),
                "N_local": {"b0": N_loc[0].tolist(), "b1": N_loc[1].tolist()},
                "N_global": {"b0": N_glo[0].tolist(), "b1": N_glo[1].tolist()},
                "S_local": {"b0": S_loc[0].tolist(), "b1": S_loc[1].tolist()},
                "S_global": {"b0": S_glo[0].tolist(), "b1": S_glo[1].tolist()},
            }

        # Run n_h isotropic LCDM sims evaluating BOTH local and global normalization in N and S!
        np.random.seed(20261100 + nside)
        lmax_g = min(3 * nside * 2, LMAX_MAX)
        Cl_sm = Cl_th[:lmax_g + 1] * (hp.gauss_beam(np.radians(fwhm / 60.0), lmax=lmax_g)**2)
        sim_h = {k: np.empty((n_h, len(NUS)), dtype=np.int32) for k in ["N_loc_b0", "N_glo_b0", "S_loc_b0", "S_glo_b0", "N_loc_b1", "N_glo_b1", "S_loc_b1", "S_glo_b1"]}
        sd_rat_sim = np.empty(n_h)
        for k in range(n_h):
            ms = hp.synfast(Cl_sm, nside, lmax=lmax_g, pixwin=False, new=True)
            mf, sf = float(ms[unm_full].mean()), float(ms[unm_full].std())
            mN, sN = float(ms[unm_N].mean()), float(ms[unm_N].std())
            mS, sS = float(ms[unm_S].mean()), float(ms[unm_S].std())
            sd_rat_sim[k] = sN / sS
            zg = (ms - mf) / sf
            a0, a1, _, _, _ = fast_relative_betti_s2((ms - mN) / sN, mk_N, tris, edges, dedges, NUS)
            sim_h["N_loc_b0"][k] = a0; sim_h["N_loc_b1"][k] = a1
            a0, a1, _, _, _ = fast_relative_betti_s2(zg, mk_N, tris, edges, dedges, NUS)
            sim_h["N_glo_b0"][k] = a0; sim_h["N_glo_b1"][k] = a1
            a0, a1, _, _, _ = fast_relative_betti_s2((ms - mS) / sS, mk_S, tris, edges, dedges, NUS)
            sim_h["S_loc_b0"][k] = a0; sim_h["S_loc_b1"][k] = a1
            a0, a1, _, _, _ = fast_relative_betti_s2(zg, mk_S, tris, edges, dedges, NUS)
            sim_h["S_glo_b0"][k] = a0; sim_h["S_glo_b1"][k] = a1

        # Evaluate SMICA (and PR4 SEVEM) local vs global z-scores & exact p-values, PLUS correlation of S_glo_b1(-2.5) with sd_S/sd_full!
        sm = real_h["pr3_smica"]
        # Key Pranav & Buchert (2025) claims:
        # (a) N_side=128 (80'): North local b0 max z ~ 3.5-4 sigma vs global decreases
        # (b) N_side=32 (320'): South global b1(-2.5) > 4 sigma vs South local consistent!
        eval_h = {}
        for mn, md in real_h.items():
            e_m = {"ratio_sdN_sdS": md["ratio_sdN_sdS"], "p_ratio_sdN_sdS": float(np.mean(sd_rat_sim <= md["ratio_sdN_sdS"]))}
            for hem in ["N", "S"]:
                for mode in ["loc", "glo"]:
                    mk_full_lbl = "local" if mode == "loc" else "global"
                    b0_o = np.array(md[f"{hem}_{mk_full_lbl}"]["b0"])
                    b1_o = np.array(md[f"{hem}_{mk_full_lbl}"]["b1"])
                    s0 = sim_h[f"{hem}_{mode}_b0"]; s1 = sim_h[f"{hem}_{mode}_b1"]
                    z0 = [(float(b0_o[j] - s0[:, j].mean()) / max(float(s0[:, j].std()), 1e-9)) for j in IDX_B0]
                    z1 = [(float(b1_o[j] - s1[:, j].mean()) / max(float(s1[:, j].std()), 1e-9)) for j in IDX_B1]
                    p0 = [two_sided_emp_p(b0_o[j], s0[:, j])["p_twosided"] for j in IDX_B0]
                    p1 = [two_sided_emp_p(b1_o[j], s1[:, j])["p_twosided"] for j in IDX_B1]
                    e_m[f"{hem}_{mode}"] = {
                        "b0_max_abs_z": float(max(z0, key=abs)), "b0_min_p2": float(min(p0)),
                        "b0_p0p5_z": float(z0[1]), "b0_p0p5_p2": float(p0[1]),
                        "b1_max_abs_z": float(max(z1, key=abs)), "b1_min_p2": float(min(p1)),
                        "b1_m2p5_obs": int(b1_o[1]), "b1_m2p5_z": float(z1[1]), "b1_m2p5_p_up": float(np.mean(s1[:, 1] >= b1_o[1])),
                    }
            eval_h[mn] = e_m

        # Condition pure LCDM sims on observed variance asymmetry ratio (sd_N / sd_S <= obs) to see if S_glo_b1(-2.5) shift is reproduced!
        sm_rat = sm["ratio_sdN_sdS"]
        low_rat = sd_rat_sim <= sm_rat
        hemi_res[f"ns{nside}"] = {
            "N_sim": n_h,
            "corr_sdN_over_sdS_vs_S_glo_b1_m2p5": float(np.corrcoef(sd_rat_sim, sim_h["S_glo_b1"][:, 1])[0, 1]),
            "corr_sdN_over_sdS_vs_S_loc_b1_m2p5": float(np.corrcoef(sd_rat_sim, sim_h["S_loc_b1"][:, 1])[0, 1]),
            "cond_asym_N": int(low_rat.sum()),
            "uncond_S_glo_b1_m2p5_mean": float(sim_h["S_glo_b1"][:, 1].mean()),
            "cond_asym_S_glo_b1_m2p5_mean": float(sim_h["S_glo_b1"][low_rat, 1].mean()) if low_rat.sum() > 10 else None,
            "cond_asym_p_up_smica_S_glo_b1_m2p5": float(np.mean(sim_h["S_glo_b1"][low_rat, 1] >= sm["S_global"]["b1"][1])) if low_rat.sum() > 10 else None,
            "maps_eval": eval_h,
        }
        esm = eval_h["pr3_smica"]
        print(f"  [Hemi ns={nside:3d}] sd_N/sd_S={esm['ratio_sdN_sdS']:.3f} (p={esm['p_ratio_sdN_sdS']:.4f}) | S_loc b1(-2.5) z={esm['S_loc']['b1_m2p5_z']:+.2f} (p={esm['S_loc']['b1_m2p5_p_up']:.4f}) -> S_glo b1(-2.5) z={esm['S_glo']['b1_m2p5_z']:+.2f} (p={esm['S_glo']['b1_m2p5_p_up']:.4f}) | N_loc b0 max|z|={esm['N_loc']['b0_max_abs_z']:+.2f} -> N_glo max|z|={esm['N_glo']['b0_max_abs_z']:+.2f}", flush=True)

    results["hemisphere_normalization_test"] = hemi_res
    results["runtime_seconds"] = float(time.time() - t0)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL DONE in {results['runtime_seconds']:.1f}s -> saved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
