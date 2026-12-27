"""
Core nearest-neighbor (NN) clustering, methodological audit of Julio+2026 (2611.16687),
exact correlated finite-sample null distributions, hierarchy of dynamical/geometric nulls
(Isotropic, VPOS Watson-girdle, Exact-Radius Individual Orbital Planes, Full 6D Integrated
Phase-Randomized Orbits in MW and MW+LMC), and survey-footprint / faint-end decomposition.
"""
import math
import numpy as np
from numba import njit
from scipy.interpolate import UnivariateSpline
from scipy.stats import gaussian_kde

from coords_and_data import X_SUN_GALCEN, R_ICRS_TO_GAL, R_ICRS_TO_GALCEN

# Precompute rotation matrix from Galactocentric -> Galactic (for fast heliocentric |b| check)
R_GC_TO_GAL = np.ascontiguousarray(R_ICRS_TO_GAL @ R_ICRS_TO_GALCEN.T, dtype=np.float64)
R_GC_TO_ICRS = np.ascontiguousarray(R_ICRS_TO_GALCEN.T, dtype=np.float64)


@njit
def helio_b_deg_single(x, y, z, xsun, R_gc2gal):
    dx = x - xsun[0]
    dy = y - xsun[1]
    dz = z - xsun[2]
    gz = R_gc2gal[2, 0] * dx + R_gc2gal[2, 1] * dy + R_gc2gal[2, 2] * dz
    d = math.sqrt(dx * dx + dy * dy + dz * dz + 1e-12)
    s = gz / d
    if s > 1.0: s = 1.0
    if s < -1.0: s = -1.0
    return math.asin(s) * 57.29577951308232


@njit
def helio_radec_single(x, y, z, xsun, R_gc2icrs):
    dx = x - xsun[0]
    dy = y - xsun[1]
    dz = z - xsun[2]
    # R_ICRS_TO_GALCEN maps ICRS -> GC, so transpose (R_gc2icrs) maps GC -> ICRS
    ix = R_gc2icrs[0, 0] * dx + R_gc2icrs[0, 1] * dy + R_gc2icrs[0, 2] * dz
    iy = R_gc2icrs[1, 0] * dx + R_gc2icrs[1, 1] * dy + R_gc2icrs[1, 2] * dz
    iz = R_gc2icrs[2, 0] * dx + R_gc2icrs[2, 1] * dy + R_gc2icrs[2, 2] * dz
    d = math.sqrt(ix * ix + iy * iy + iz * iz + 1e-12)
    s = iz / d
    if s > 1.0: s = 1.0
    if s < -1.0: s = -1.0
    dec = math.asin(s) * 57.29577951308232
    ra = math.atan2(iy, ix) * 57.29577951308232
    if ra < 0.0:
        ra += 360.0
    return ra, dec


@njit
def compute_internal_nn_batch(coords_batch):
    """
    coords_batch: (M, N, 3) float64
    Returns:
      nn_dist: (M, N) distance to nearest neighbor j != i
      nn_idx:  (M, N) index j != i of nearest neighbor
    """
    M = coords_batch.shape[0]
    N = coords_batch.shape[1]
    nn_dist = np.empty((M, N), dtype=np.float64)
    nn_idx = np.empty((M, N), dtype=np.int32)
    for m in range(M):
        for i in range(N):
            xi = coords_batch[m, i, 0]
            yi = coords_batch[m, i, 1]
            zi = coords_batch[m, i, 2]
            best_d2 = 1e30
            best_j = -1
            for j in range(N):
                if j == i:
                    continue
                dx = xi - coords_batch[m, j, 0]
                dy = yi - coords_batch[m, j, 1]
                dz = zi - coords_batch[m, j, 2]
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < best_d2:
                    best_d2 = d2
                    best_j = j
            nn_dist[m, i] = math.sqrt(best_d2)
            nn_idx[m, i] = best_j
    return nn_dist, nn_idx


@njit
def compute_fixed_target_pvals(obs_coords, obs_nn_dist, null_coords):
    """
    Julio+2026 fixed-target NN p-values:
    For each observed target i, compute min distance to all K points in null_coords[m, :, :]
    (where K=N reproduces will_it_pair bug, K=N-1 is proper).
    Returns p_vals (N,).
    """
    N = obs_coords.shape[0]
    M = null_coords.shape[0]
    K = null_coords.shape[1]
    p_vals = np.empty(N, dtype=np.float64)
    for i in range(N):
        xi, yi, zi = obs_coords[i, 0], obs_coords[i, 1], obs_coords[i, 2]
        d_obs2 = obs_nn_dist[i] * obs_nn_dist[i]
        cnt = 0
        for m in range(M):
            min_d2 = 1e30
            for k in range(K):
                dx = xi - null_coords[m, k, 0]
                dy = yi - null_coords[m, k, 1]
                dz = zi - null_coords[m, k, 2]
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < min_d2:
                    min_d2 = d2
            if min_d2 < d_obs2:
                cnt += 1
        p_vals[i] = cnt / float(M)
    return p_vals


@njit
def summarize_pair_stats_batch(pvals_batch, nn_idx_batch, nn_dist_batch, p_thresh=0.25):
    """
    Given pvals_batch (M, N), nn_idx_batch (M, N), nn_dist_batch (M, N), compute per-realization:
      - n_p_lt: count of satellites with P_i < p_thresh
      - n_assoc: count of unique satellites participating in >=1 pair where at least one member has P < p_thresh
      - eff: n_assoc / N (exact pairing efficiency definition of Julio+2026)
      - n_pairs: number of unique undirected pairs (i, j) where (j == nn(i) and P_i < p_thresh) or (i == nn(j) and P_j < p_thresh)
      - mean_p: mean(P_i)
      - ks_plus: max_k (k/N - P_(k)) (one-sided KS excess of small P-values)
      - fisher_t: -2 * sum(ln(max(P_i, 1e-5)))
      - mean_ln_d: mean(ln(d_nn))
    """
    M = pvals_batch.shape[0]
    N = pvals_batch.shape[1]
    n_p_lt = np.empty(M, dtype=np.int32)
    n_assoc = np.empty(M, dtype=np.int32)
    eff = np.empty(M, dtype=np.float64)
    n_pairs = np.empty(M, dtype=np.int32)
    mean_p = np.empty(M, dtype=np.float64)
    ks_plus = np.empty(M, dtype=np.float64)
    fisher_t = np.empty(M, dtype=np.float64)
    mean_ln_d = np.empty(M, dtype=np.float64)

    for m in range(M):
        in_assoc = np.zeros(N, dtype=np.int8)
        cnt_p = 0
        cnt_pairs = 0
        sum_p = 0.0
        sum_f = 0.0
        sum_lnd = 0.0

        # Also track sorted p-values for KS+
        ps = np.empty(N, dtype=np.float64)
        for i in range(N):
            pi = pvals_batch[m, i]
            ps[i] = pi
            sum_p += pi
            pclip = pi if pi > 1e-5 else 1e-5
            sum_f += -2.0 * math.log(pclip)
            sum_lnd += math.log(nn_dist_batch[m, i] + 1e-12)
            if pi < p_thresh:
                cnt_p += 1
                j = nn_idx_batch[m, i]
                in_assoc[i] = 1
                in_assoc[j] = 1

        # Unique undirected pairs: edge {i, j} present if (j==nn[i] and P[i]<th) or (i==nn[j] and P[j]<th)
        for i in range(N):
            if pvals_batch[m, i] < p_thresh:
                j = nn_idx_batch[m, i]
                # Avoid double-counting reciprocal pairs where both P[i]<th and P[j]<th
                if nn_idx_batch[m, j] == i and pvals_batch[m, j] < p_thresh:
                    if i < j:
                        cnt_pairs += 1
                else:
                    cnt_pairs += 1

        ps.sort()
        ks = 0.0
        for k in range(N):
            diff = (k + 1) / float(N) - ps[k]
            if diff > ks:
                ks = diff

        na = 0
        for i in range(N):
            na += in_assoc[i]

        n_p_lt[m] = cnt_p
        n_assoc[m] = na
        eff[m] = na / float(N)
        n_pairs[m] = cnt_pairs
        mean_p[m] = sum_p / float(N)
        ks_plus[m] = ks
        fisher_t[m] = sum_f
        mean_ln_d[m] = sum_lnd / float(N)

    return n_p_lt, n_assoc, eff, n_pairs, mean_p, ks_plus, fisher_t, mean_ln_d


def compute_rank_pvals_against_reference(test_nn_dist, ref_nn_dist_sorted, is_self=False):
    """
    Evaluate per-satellite NN P-values for test_nn_dist (M_test, N) against
    column-sorted reference NN distances ref_nn_dist_sorted (M_ref, N).
    If is_self=True (test IS ref), applies exact leave-one-out rank correction so
    marginal distribution of P_i is exact Uniform{0, 1/(M-1), ..., 1}.
    """
    M_test, N = test_nn_dist.shape
    M_ref = ref_nn_dist_sorted.shape[0]
    pvals = np.empty((M_test, N), dtype=np.float64)
    for i in range(N):
        col_ref = ref_nn_dist_sorted[:, i]
        # searchsorted(side='left') gives count of ref elements strictly < d
        cnt = np.searchsorted(col_ref, test_nn_dist[:, i], side='left')
        if is_self:
            pvals[:, i] = cnt / float(M_ref - 1)
        else:
            pvals[:, i] = cnt / float(M_ref)
    return pvals


def fit_radial_sampler(radii, method, rng, size):
    """Draw radial distances matching observed radii via 'exact', 'spline' (will_it_pair), or 'kde'."""
    if method == 'exact':
        # size must be (M, N) with N == len(radii)
        M, N = size
        return np.broadcast_to(radii[None, :], (M, N)).copy()
    r_sorted = np.sort(radii)
    n = len(r_sorted)
    if method == 'spline':
        cdf_obs = np.arange(1, n + 1) / float(n)
        spl = UnivariateSpline(r_sorted, cdf_obs, s=0.001 * n)
        r_grid = np.linspace(r_sorted[0], r_sorted[-1], 1000)
        cdf_grid = np.maximum.accumulate(np.clip(spl(r_grid), 0.0, 1.0))
        span = cdf_grid[-1] - cdf_grid[0]
        if span > 0:
            cdf_grid = (cdf_grid - cdf_grid[0]) / span
        u = rng.uniform(0.0, 1.0, size=size)
        return np.interp(u, cdf_grid, r_grid)
    elif method == 'kde':
        kde = gaussian_kde(r_sorted)
        tot = int(np.prod(size))
        samples = kde.resample(tot, seed=int(rng.integers(0, 2**31 - 1))).flatten()
        # Reflect negative/out-of-range values
        samples = np.clip(np.abs(samples), max(1.0, r_sorted[0] * 0.5), 350.0)
        return samples.reshape(size)
    else:
        raise ValueError(f"Unknown radial method: {method}")


@njit
def _sample_directions_masked(radii_mat, b_cut_deg, mask_mode, watson_kappa, vpos_basis,
                              xsun, R_gc2gal, seed):
    """
    Fast Numba generator of (M, N, 3) Cartesian positions given radial matrix radii_mat (M, N).
    mask_mode:
      0 = no mask (e.g. M31)
      1 = Galactocentric |b_gc| > b_cut_deg (reproduces will_it_pair bug)
      2 = Heliocentric |b| > b_cut_deg (physically correct MW mask)
      3 = Northern Galactic Hemisphere only (heliocentric b > +b_cut_deg)
      4 = Southern Galactic Hemisphere only (heliocentric b < -b_cut_deg)
    If watson_kappa > 0, draws directions from Watson girdle distribution
      p(u) propto exp(-watson_kappa * (u . n_vpos)^2)
    where vpos_basis is (3, 3) orthonormal matrix with rows [e1, e2, n_vpos].
    """
    np.random.seed(seed)
    M, N = radii_mat.shape
    out = np.empty((M, N, 3), dtype=np.float64)
    sin_bcut = math.sin(b_cut_deg * math.pi / 180.0)

    for m in range(M):
        for i in range(N):
            r = radii_mat[m, i]
            while True:
                # Draw unit vector
                if watson_kappa <= 0.0:
                    cz = 2.0 * np.random.random() - 1.0
                    sz = math.sqrt(max(0.0, 1.0 - cz * cz))
                    phi = 2.0 * math.pi * np.random.random()
                    ux = sz * math.cos(phi)
                    uy = sz * math.sin(phi)
                    uz = cz
                else:
                    # Rejection sampling for Watson girdle p(cz) propto exp(-kappa * cz^2) on [-1,1]
                    while True:
                        cz = 2.0 * np.random.random() - 1.0
                        if np.random.random() < math.exp(-watson_kappa * cz * cz):
                            break
                    sz = math.sqrt(max(0.0, 1.0 - cz * cz))
                    phi = 2.0 * math.pi * np.random.random()
                    a1 = sz * math.cos(phi)
                    a2 = sz * math.sin(phi)
                    a3 = cz
                    ux = a1 * vpos_basis[0, 0] + a2 * vpos_basis[1, 0] + a3 * vpos_basis[2, 0]
                    uy = a1 * vpos_basis[0, 1] + a2 * vpos_basis[1, 1] + a3 * vpos_basis[2, 1]
                    uz = a1 * vpos_basis[0, 2] + a2 * vpos_basis[1, 2] + a3 * vpos_basis[2, 2]

                x = r * ux
                y = r * uy
                z = r * uz

                if mask_mode == 0:
                    break
                elif mask_mode == 1:
                    if abs(uz) > sin_bcut:
                        break
                elif mask_mode == 2:
                    bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                    if abs(bdeg) > b_cut_deg:
                        break
                elif mask_mode == 3:
                    bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                    if bdeg > b_cut_deg:
                        break
                elif mask_mode == 4:
                    bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                    if bdeg < -b_cut_deg:
                        break

            out[m, i, 0] = x
            out[m, i, 1] = y
            out[m, i, 2] = z
    return out


@njit
def is_in_des_footprint(ra_deg, dec_deg, b_deg):
    """
    DES Y3/Y6 ~5,000 deg^2 survey footprint (Drlica-Wagner+2020 Fig. 1):
      - Southern Galactic cap (b < -26 deg), Dec in [-66, +4] deg
      - Wrapped RA in [-55, +90] deg, narrowing northward to match DES Y3 (~5000 deg^2)
    """
    if b_deg > -26.0:
        return False
    if dec_deg < -66.0 or dec_deg > 4.0:
        return False
    ra_w = ra_deg - 360.0 if ra_deg > 180.0 else ra_deg
    if dec_deg < -38.0:
        # Southern DES lobe: RA_w in [-55, +90] deg
        return (ra_w >= -55.0) and (ra_w <= 90.0)
    else:
        # Northern DES lobe (Dec in [-38, +4]): RA_w in [-35, +85], excluding NE corner
        if ra_w < -35.0 or ra_w > 85.0:
            return False
        if dec_deg > -18.0 and (ra_w < -20.0 or ra_w > 62.0):
            return False
        return True


@njit
def is_in_sdss_ngc(ra_deg, dec_deg, b_deg):
    """SDSS North Galactic Cap footprint (~7500 deg^2): b > 25, RA in [110, 265], Dec in [-4, 70]."""
    return (b_deg > 25.0) and (ra_deg >= 110.0) and (ra_deg <= 265.0) and (dec_deg >= -4.0) and (dec_deg <= 70.0)


@njit
def sample_footprint_weighted(radii_mat, b_cut_deg, w_des, w_south_other, w_sdss_ngc, w_north_other,
                              xsun, R_gc2gal, R_gc2icrs, seed, des_only=False):
    """
    Generate (M, N, 3) positions matching exact radii_mat with survey-footprint relative surface density weights:
      - DES zone (inside DES polygon, |b|>b_cut): weight w_des
      - Other Southern DECam/DELVE/SMASH (dec < 0, not DES, |b|>b_cut): weight w_south_other
      - SDSS North Galactic Cap (b > 25, SDSS NGC): weight w_sdss_ngc
      - Remaining Northern / PS1 sky (dec >= 0, not DES, not SDSS NGC, |b|>b_cut): weight w_north_other
    If des_only=True, restricts strictly to the uniform DES footprint!
    """
    np.random.seed(seed)
    M, N = radii_mat.shape
    out = np.empty((M, N, 3), dtype=np.float64)
    w_max = max(max(w_des, w_south_other), max(w_sdss_ngc, w_north_other))

    for m in range(M):
        for i in range(N):
            r = radii_mat[m, i]
            while True:
                cz = 2.0 * np.random.random() - 1.0
                sz = math.sqrt(max(0.0, 1.0 - cz * cz))
                phi = 2.0 * math.pi * np.random.random()
                x = r * sz * math.cos(phi)
                y = r * sz * math.sin(phi)
                z = r * cz
                bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                if abs(bdeg) <= b_cut_deg:
                    continue
                ra, dec = helio_radec_single(x, y, z, xsun, R_gc2icrs)
                in_des = is_in_des_footprint(ra, dec, bdeg)
                if des_only:
                    if in_des:
                        break
                    else:
                        continue
                if in_des:
                    w = w_des
                elif is_in_sdss_ngc(ra, dec, bdeg):
                    w = w_sdss_ngc
                elif dec < 0.0:
                    w = w_south_other
                else:
                    w = w_north_other
                if np.random.random() * w_max < w:
                    break
            out[m, i, 0] = x
            out[m, i, 1] = y
            out[m, i, 2] = z
    return out


@njit
def sample_vpos_footprint_combined(radii_mat, b_cut_deg, watson_kappa, vpos_basis,
                                   w_des, w_south_other, w_sdss_ngc, w_north_other,
                                   xsun, R_gc2gal, R_gc2icrs, seed):
    """
    Combined anisotropic VPOS Watson-girdle + multi-survey footprint null:
      p(u) propto exp(-kappa * (u . n_vpos)^2) * w_survey(ra, dec, b) * I(|b| > b_cut_deg)
    Tests joint spatial VPOS flattening + optical survey depth inhomogeneity.
    """
    np.random.seed(seed)
    M, N = radii_mat.shape
    out = np.empty((M, N, 3), dtype=np.float64)
    w_max = max(max(w_des, w_south_other), max(w_sdss_ngc, w_north_other))

    for m in range(M):
        for i in range(N):
            r = radii_mat[m, i]
            while True:
                # Draw from Watson girdle
                if watson_kappa <= 0.0:
                    cz = 2.0 * np.random.random() - 1.0
                    sz = math.sqrt(max(0.0, 1.0 - cz * cz))
                    phi = 2.0 * math.pi * np.random.random()
                    ux, uy, uz = sz * math.cos(phi), sz * math.sin(phi), cz
                else:
                    while True:
                        cz = 2.0 * np.random.random() - 1.0
                        if np.random.random() < math.exp(-watson_kappa * cz * cz):
                            break
                    sz = math.sqrt(max(0.0, 1.0 - cz * cz))
                    phi = 2.0 * math.pi * np.random.random()
                    a1, a2, a3 = sz * math.cos(phi), sz * math.sin(phi), cz
                    ux = a1 * vpos_basis[0, 0] + a2 * vpos_basis[1, 0] + a3 * vpos_basis[2, 0]
                    uy = a1 * vpos_basis[0, 1] + a2 * vpos_basis[1, 1] + a3 * vpos_basis[2, 1]
                    uz = a1 * vpos_basis[0, 2] + a2 * vpos_basis[1, 2] + a3 * vpos_basis[2, 2]

                x, y, z = r * ux, r * uy, r * uz
                bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                if abs(bdeg) <= b_cut_deg:
                    continue
                ra, dec = helio_radec_single(x, y, z, xsun, R_gc2icrs)
                if is_in_des_footprint(ra, dec, bdeg):
                    w = w_des
                elif is_in_sdss_ngc(ra, dec, bdeg):
                    w = w_sdss_ngc
                elif dec < 0.0:
                    w = w_south_other
                else:
                    w = w_north_other
                if np.random.random() * w_max < w:
                    break
            out[m, i, 0] = x
            out[m, i, 1] = y
            out[m, i, 2] = z
    return out


@njit
def sample_orbplane_exact_radius(obs_pos, Lhat, M, b_cut_deg, xsun, R_gc2gal, seed):
    """
    Null 3 (OrbPlane-exactR):
    For each satellite i, rotate its position vector r_i by a uniformly random phase angle phi in [0, 2pi)
    STRICTLY within its own instantaneous orbital plane (perp to Lhat_i), keeping its EXACT Galactocentric
    radius r_i fixed! Applies heliocentric |b| > b_cut_deg rejection (with safety fallback if an orbit
    lies almost completely inside |b| < b_cut_deg, e.g. equatorial orbit).
    """
    np.random.seed(seed)
    N = obs_pos.shape[0]
    out = np.empty((M, N, 3), dtype=np.float64)

    # Precompute orthonormal basis (u_i, v_i) in each satellite's orbital plane
    u_vec = np.empty((N, 3), dtype=np.float64)
    v_vec = np.empty((N, 3), dtype=np.float64)
    r_mag = np.empty(N, dtype=np.float64)
    for i in range(N):
        px, py, pz = obs_pos[i, 0], obs_pos[i, 1], obs_pos[i, 2]
        r = math.sqrt(px * px + py * py + pz * pz)
        r_mag[i] = r
        ux, uy, uz = px / r, py / r, pz / r
        lx, ly, lz = Lhat[i, 0], Lhat[i, 1], Lhat[i, 2]
        # v = Lhat x u (guaranteed perp to both Lhat and u since r . L = 0)
        vx = ly * uz - lz * uy
        vy = lz * ux - lx * uz
        vz = lx * uy - ly * ux
        vn = math.sqrt(vx * vx + vy * vy + vz * vz + 1e-12)
        u_vec[i, 0], u_vec[i, 1], u_vec[i, 2] = ux, uy, uz
        v_vec[i, 0], v_vec[i, 1], v_vec[i, 2] = vx / vn, vy / vn, vz / vn

    for m in range(M):
        for i in range(N):
            r = r_mag[i]
            ux, uy, uz = u_vec[i, 0], u_vec[i, 1], u_vec[i, 2]
            vx, vy, vz = v_vec[i, 0], v_vec[i, 1], v_vec[i, 2]
            tries = 0
            while True:
                phi = 2.0 * math.pi * np.random.random()
                cp, sp = math.cos(phi), math.sin(phi)
                x = r * (cp * ux + sp * vx)
                y = r * (cp * uy + sp * vy)
                z = r * (cp * uz + sp * vz)
                if b_cut_deg <= 0.0:
                    break
                bdeg = helio_b_deg_single(x, y, z, xsun, R_gc2gal)
                if abs(bdeg) > b_cut_deg or tries > 200:
                    break
                tries += 1
            out[m, i, 0] = x
            out[m, i, 1] = y
            out[m, i, 2] = z
    return out


@njit
def sample_orbdyn_phase_random(orbit_bank, valid_counts, M, seed):
    """
    Null 4/5 (OrbDyn-MW / OrbDyn-MWLMC):
    orbit_bank: (N, T_max, 3) array of valid MW-centric positions along each satellite's
      integrated 6D orbit (filtered to r <= 350 kpc and |b| > b_cut_deg).
    valid_counts: (N,) number of valid time samples for satellite i.
    Draws M independent realizations sampling each satellite i uniformly from its valid orbit samples.
    """
    np.random.seed(seed)
    N = orbit_bank.shape[0]
    out = np.empty((M, N, 3), dtype=np.float64)
    for m in range(M):
        for i in range(N):
            k = int(np.random.random() * valid_counts[i])
            if k >= valid_counts[i]:
                k = valid_counts[i] - 1
            out[m, i, 0] = orbit_bank[i, k, 0]
            out[m, i, 1] = orbit_bank[i, k, 1]
            out[m, i, 2] = orbit_bank[i, k, 2]
    return out


def compute_vpos_inertia(coords, reduced=True):
    """
    Compute (reduced or unweighted) inertia tensor of coords (N, 3).
    Returns:
      c_over_a, b_over_a, basis_3x3 (rows [e_major, e_inter, e_minor=normal])
    """
    if reduced:
        r = np.linalg.norm(coords, axis=1, keepdims=True)
        u = coords / np.maximum(r, 1e-12)
        T = (u.T @ u) / len(coords)
    else:
        T = (coords.T @ coords) / len(coords)
    evals, evecs = np.linalg.eigh(T)  # ascending: c^2 <= b^2 <= a^2
    evals = np.maximum(evals, 1e-12)
    c, b, a = np.sqrt(evals[0]), np.sqrt(evals[1]), np.sqrt(evals[2])
    # Rows: [e_major, e_inter, e_minor]
    basis = np.vstack([evecs[:, 2], evecs[:, 1], evecs[:, 0]])
    return c / a, b / a, basis


def calibrate_watson_kappa(obs_coords, b_cut_deg=15.0, mask_mode=2, seed=101):
    """
    Calibrate Watson girdle concentration kappa so median reduced c/a of simulated
    VPOS-flattened samples matches observed reduced c/a (using exact radii + sky mask).
    """
    target_ca, _, basis = compute_vpos_inertia(obs_coords, reduced=True)
    radii = np.linalg.norm(obs_coords, axis=1)
    M_cal = 2000
    rmat = np.broadcast_to(radii[None, :], (M_cal, len(radii))).copy()

    def med_ca(kappa):
        pts = _sample_directions_masked(rmat, b_cut_deg, mask_mode, kappa, basis, X_SUN_GALCEN, R_GC_TO_GAL, seed)
        # Vectorized reduced inertia tensor
        u = pts / np.maximum(np.linalg.norm(pts, axis=2, keepdims=True), 1e-12)
        T = np.einsum('mni,mnj->mij', u, u) / len(radii)
        evals = np.linalg.eigvalsh(T)
        ca = np.sqrt(np.maximum(evals[:, 0], 1e-12) / np.maximum(evals[:, 2], 1e-12))
        return float(np.median(ca))

    ca_iso = med_ca(0.0)
    if target_ca >= ca_iso:
        return 0.0, target_ca, ca_iso, basis

    lo, hi = 0.0, 20.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if med_ca(mid) > target_ca:
            lo = mid
        else:
            hi = mid
    kappa_star = 0.5 * (lo + hi)
    return kappa_star, target_ca, med_ca(kappa_star), basis


def calibrate_watson_kappa_with_fp(obs_coords, w_des, w_south_other, w_sdss_ngc, w_north_other,
                                   b_cut_deg=15.0, seed=111):
    """
    Jointly calibrate Watson girdle concentration kappa INSIDE the FP2 survey-footprint
    weighted sampler so median simulated reduced c/a matches observed reduced c/a
    WITHOUT double-counting polar flattening!
    """
    target_ca, _, basis = compute_vpos_inertia(obs_coords, reduced=True)
    radii = np.linalg.norm(obs_coords, axis=1)
    M_cal = 2000
    rmat = np.broadcast_to(radii[None, :], (M_cal, len(radii))).copy()

    def med_ca(kappa):
        pts = sample_vpos_footprint_combined(
            rmat, b_cut_deg, kappa, basis, w_des, w_south_other, w_sdss_ngc, w_north_other,
            X_SUN_GALCEN, R_GC_TO_GAL, R_GC_TO_ICRS, seed
        )
        u = pts / np.maximum(np.linalg.norm(pts, axis=2, keepdims=True), 1e-12)
        T = np.einsum('mni,mnj->mij', u, u) / len(radii)
        evals = np.linalg.eigvalsh(T)
        ca = np.sqrt(np.maximum(evals[:, 0], 1e-12) / np.maximum(evals[:, 2], 1e-12))
        return float(np.median(ca))

    ca_fp0 = med_ca(0.0)
    if target_ca >= ca_fp0:
        return 0.0, target_ca, ca_fp0, basis

    lo, hi = 0.0, 20.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if med_ca(mid) > target_ca:
            lo = mid
        else:
            hi = mid
    kappa_star = 0.5 * (lo + hi)
    return kappa_star, target_ca, med_ca(kappa_star), basis


def evaluate_obs_vs_null(obs_coords, null_coords, ref_coords_for_iso=None, p_thresh=0.25):
    """
    Complete statistical evaluation of obs_coords (N, 3) against null_coords (M, N, 3):
      1. Direct test vs null_coords (exact leave-one-out rank P-values under null itself)
      2. If ref_coords_for_iso is provided (M_ref, N, 3), ALSO evaluates BOTH obs and null_coords
         on the common isotropic P-value scale (measuring how much isotropic pairing efficiency
         the null produces all by itself!).
    """
    # Observed internal NN
    obs_d, obs_j = compute_internal_nn_batch(obs_coords[None, :, :])
    obs_d, obs_j = obs_d[0], obs_j[0]

    # Null internal NN
    null_d, null_j = compute_internal_nn_batch(null_coords)
    null_d_sorted = np.sort(null_d, axis=0)

    # 1. Self-calibrated (exact test vs this null)
    p_obs_self = compute_rank_pvals_against_reference(obs_d[None, :], null_d_sorted, is_self=False)[0]
    p_null_self = compute_rank_pvals_against_reference(null_d, null_d_sorted, is_self=True)

    obs_s = summarize_pair_stats_batch(p_obs_self[None, :], obs_j[None, :], obs_d[None, :], p_thresh)
    nul_s = summarize_pair_stats_batch(p_null_self, null_j, null_d, p_thresh)

    names = ['n_p_lt', 'n_assoc', 'eff', 'n_pairs', 'mean_p', 'ks_plus', 'fisher_t', 'mean_ln_d']
    out = {'self_calibrated': {}, 'per_sat_p_self': p_obs_self, 'obs_nn_dist': obs_d, 'obs_nn_idx': obs_j}
    for idx, nm in enumerate(names):
        oval = float(obs_s[idx][0])
        nvec = nul_s[idx].astype(np.float64)
        # One-sided excess p-value (smaller mean_p and mean_ln_d = more clustered; larger others = more clustered)
        if nm in ('mean_p', 'mean_ln_d'):
            p_emp = float((np.sum(nvec <= oval) + 1) / (len(nvec) + 1))
        else:
            p_emp = float((np.sum(nvec >= oval) + 1) / (len(nvec) + 1))
        out['self_calibrated'][nm] = {
            'obs': oval,
            'null_mean': float(np.mean(nvec)),
            'null_sd': float(np.std(nvec, ddof=1)),
            'null_med': float(np.median(nvec)),
            'null_p95': float(np.percentile(nvec, 5 if nm in ('mean_p', 'mean_ln_d') else 95)),
            'z_score': float((oval - np.mean(nvec)) / max(np.std(nvec, ddof=1), 1e-12)),
            'p_emp': p_emp,
        }

    # 2. Common isotropic-reference scale (how much of the isotropic excess does this null explain?)
    if ref_coords_for_iso is not None:
        iso_d, _ = compute_internal_nn_batch(ref_coords_for_iso)
        iso_d_sorted = np.sort(iso_d, axis=0)
        p_obs_iso = compute_rank_pvals_against_reference(obs_d[None, :], iso_d_sorted, is_self=False)[0]
        p_null_iso = compute_rank_pvals_against_reference(null_d, iso_d_sorted, is_self=False)
        obs_si = summarize_pair_stats_batch(p_obs_iso[None, :], obs_j[None, :], obs_d[None, :], p_thresh)
        nul_si = summarize_pair_stats_batch(p_null_iso, null_j, null_d, p_thresh)
        out['iso_scale'] = {}
        out['per_sat_p_iso'] = p_obs_iso
        for idx, nm in enumerate(names):
            oval = float(obs_si[idx][0])
            nvec = nul_si[idx].astype(np.float64)
            if nm in ('mean_p', 'mean_ln_d'):
                p_emp = float((np.sum(nvec <= oval) + 1) / (len(nvec) + 1))
            else:
                p_emp = float((np.sum(nvec >= oval) + 1) / (len(nvec) + 1))
            out['iso_scale'][nm] = {
                'obs': oval,
                'null_mean': float(np.mean(nvec)),
                'null_sd': float(np.std(nvec, ddof=1)),
                'null_med': float(np.median(nvec)),
                'p_emp': p_emp,
            }
    return out
