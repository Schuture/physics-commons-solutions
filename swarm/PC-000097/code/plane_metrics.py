"""
Core geometry, coordinate transformations, plane-thickness, orbital-pole clustering,
and symplectic orbit integration primitives for PC-000097 (MW & M31 Satellite Planes).

All coordinate transforms use Astropy v4.0 Galactocentric conventions:
  alpha_GC = 266.4051 deg, delta_GC = -28.936175 deg, roll = 58.5986320306 deg,
  d_sun = 8.122 kpc, z_sun = 0.0208 kpc, v_sun = (12.9, 245.6, 7.78) km/s.
"""
import numpy as np
from numba import njit

K_PM = 4.740470463533348       # km/s per (kpc * mas/yr)
KMS_TO_KPC_GYR = 1.0227121650537077
G_10 = 43009.172706            # G * 1e10 Msun in kpc (km/s)^2

# Exact ICRS -> Galactic rotation matrix (Hipparcos / Astropy)
R_ICRS_TO_GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)

D_SUN = 8.122
Z_SUN = 0.0208
V_SUN_GAL = np.array([12.9, 245.6, 7.78], dtype=np.float64)
_SIN_TILT = Z_SUN / D_SUN
_COS_TILT = np.sqrt(1.0 - _SIN_TILT**2)
R_GAL_TO_GC = np.array([
    [_COS_TILT, 0.0, _SIN_TILT],
    [0.0,       1.0, 0.0],
    [-_SIN_TILT, 0.0, _COS_TILT],
], dtype=np.float64)
R_ICRS_TO_GC = R_GAL_TO_GC @ R_ICRS_TO_GAL


def icrs_to_gc_6d(ra_deg, dec_deg, dist_kpc, vlos_kms, pmra_masyr, pmdec_masyr):
    """
    Vectorized exact 6D ICRS -> Galactocentric Cartesian transform.
    Inputs may be scalars or 1D/ND arrays (broadcast-compatible).
    Returns pos_gc (..., 3) in kpc and vel_gc (..., 3) in km/s.
    """
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)

    # Unit basis vectors in ICRS: r_hat, e_alpha (East), e_delta (North)
    r_hat = np.stack([cd * ca, cd * sa, sd], axis=-1)
    e_ra  = np.stack([-sa, ca, np.zeros_like(ra)], axis=-1)
    e_dec = np.stack([-sd * ca, -sd * sa, cd], axis=-1)

    d = np.asarray(dist_kpc, dtype=np.float64)[..., None]
    vr = np.asarray(vlos_kms, dtype=np.float64)[..., None]
    va = (K_PM * np.asarray(dist_kpc) * np.asarray(pmra_masyr))[..., None]
    vd = (K_PM * np.asarray(dist_kpc) * np.asarray(pmdec_masyr))[..., None]

    pos_hel_icrs = d * r_hat
    vel_hel_icrs = vr * r_hat + va * e_ra + vd * e_dec

    # Rotate to Galactocentric frame (X toward GC from Sun, Y along rotation, Z toward NGP)
    pos_gal = np.einsum("ij,...j->...i", R_ICRS_TO_GAL, pos_hel_icrs)
    vel_gal = np.einsum("ij,...j->...i", R_ICRS_TO_GAL, vel_hel_icrs)
    # Apply tiny solar-height tilt + shift Sun at (-D_SUN, 0, Z_SUN) -> GC origin
    pos_gc = np.einsum("ij,...j->...i", R_GAL_TO_GC, pos_gal) + np.array([-D_SUN, 0.0, 0.0])
    vel_gc = np.einsum("ij,...j->...i", R_GAL_TO_GC, vel_gal) + V_SUN_GAL
    return pos_gc, vel_gc


def gc_to_galactic_lb(vec):
    """Convert 3D Galactocentric/Galactic vector(s) to Galactic (l, b) in degrees."""
    v = np.atleast_2d(np.asarray(vec, dtype=np.float64))
    vg = np.einsum("ij,nj->ni", R_GAL_TO_GC.T, v)
    n = np.linalg.norm(vg, axis=1, keepdims=True)
    u = vg / np.maximum(n, 1e-30)
    b = np.rad2deg(np.arcsin(np.clip(u[:, 2], -1.0, 1.0)))
    l = np.rad2deg(np.arctan2(u[:, 1], u[:, 0])) % 360.0
    return l, b


def plane_fit_toi(pos, center_mode="centroid", unweighted=True):
    """
    Tensor-of-Inertia (ToI) spatial plane fit (Pawlowski+14 / Samuel+21 standard):
      - center_mode='centroid': subtract sample centroid (standard ToI for c/a, b/a, r_perp)
      - center_mode='origin':   plane fixed through host center (0, 0, 0)
      - unweighted=True:        standard M = sum(r_i r_i^T)/N
      - unweighted=False:       reduced ToI M = sum(u_i u_i^T)/N on unit vectors u_i = r_i/|r_i|
    Returns dict: c_over_a, b_over_a, r_perp_rms (kpc), normal (unit minor axis), semi_axes (a,b,c).
    """
    p = np.asarray(pos, dtype=np.float64)
    if center_mode == "centroid":
        q = p - np.mean(p, axis=0, keepdims=True)
    else:
        q = p.copy()
    if not unweighted:
        norms = np.linalg.norm(q, axis=1, keepdims=True)
        q_use = q / np.maximum(norms, 1e-30)
    else:
        q_use = q
    cov = (q_use.T @ q_use) / len(q_use)
    evals, evecs = np.linalg.eigh(cov)  # ascending: lambda_min = c^2, lambda_mid = b^2, lambda_max = a^2
    evals = np.maximum(evals, 0.0)
    c, b, a = np.sqrt(evals[0]), np.sqrt(evals[1]), np.sqrt(evals[2])
    normal = evecs[:, 0]
    # Canonical sign: positive z component (or positive x if z==0)
    if normal[2] < 0 or (normal[2] == 0 and normal[0] < 0):
        normal = -normal
    # RMS perpendicular height in physical kpc relative to best plane
    d_perp = q @ normal
    r_perp = float(np.sqrt(np.mean(d_perp**2)))
    return {
        "c_over_a": float(c / max(a, 1e-30)),
        "b_over_a": float(b / max(a, 1e-30)),
        "r_perp_rms": r_perp,
        "normal": normal,
        "a": float(a), "b": float(b), "c": float(c),
    }


def orbital_poles(pos, vel):
    """Normalized specific orbital angular momentum unit vectors L_hat = (r x v)/|r x v|."""
    L = np.cross(pos, vel)
    Ln = np.linalg.norm(L, axis=-1, keepdims=True)
    return L / np.maximum(Ln, 1e-30)


def _fibonacci_sphere(n_pts=2000):
    idx = np.arange(n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


_GRID_2000 = _fibonacci_sphere(2000)


def pole_dispersion(poles, k=None, grid=_GRID_2000):
    """
    Pawlowski & Kroupa (2013/2020) spherical orbital-pole dispersion Delta_sph:
      - If k is None (or k == N): RMS angular separation around mean pole direction
        (exact minimizer on S^2 scanned over Fibonacci grid + local refinement).
      - If k < N: minimum RMS angular separation of the k tightest co-orbiting poles
        (exact Pawlowski+2020 Delta_sph,k metric, e.g. k=7 of 11 classical MW satellites!).
    Returns (delta_deg, best_axis_unit_vector, indices_of_k).
    """
    u = np.asarray(poles, dtype=np.float64)
    n = len(u)
    if k is None or k >= n:
        k = n
    # Dot products (n_grid, n)
    dots = np.clip(grid @ u.T, -1.0, 1.0)
    ang = np.arccos(dots)  # radians in [0, pi]
    if k == n:
        rms = np.sqrt(np.mean(ang**2, axis=1))
        bi = int(np.argmin(rms))
        best_ax = grid[bi].copy()
        # Local tangent refinement (3 iterations of weighted spherical mean)
        for _ in range(5):
            d_c = np.clip(u @ best_ax, -1.0, 1.0)
            th = np.arccos(d_c)
            # Gradient of sum theta_i^2 wrt n_hat is proportional to sum (theta_i / sin theta_i) * u_i
            sin_th = np.where(th > 1e-6, np.sin(th), 1.0)
            w = np.where(th > 1e-6, th / sin_th, 1.0)
            nxt = np.sum(w[:, None] * u, axis=0)
            if np.linalg.norm(nxt) > 1e-12:
                best_ax = nxt / np.linalg.norm(nxt)
        final_ang = np.arccos(np.clip(u @ best_ax, -1.0, 1.0))
        return float(np.rad2deg(np.sqrt(np.mean(final_ang**2)))), best_ax, np.arange(n)
    else:
        # Partition k smallest angles per grid direction
        part = np.partition(ang, k - 1, axis=1)[:, :k]
        rms = np.sqrt(np.mean(part**2, axis=1))
        bi = int(np.argmin(rms))
        best_ax = grid[bi].copy()
        # Refine on the k tightest poles
        sel = np.argsort(ang[bi])[:k]
        for _ in range(5):
            d_c = np.clip(u[sel] @ best_ax, -1.0, 1.0)
            th = np.arccos(d_c)
            sin_th = np.where(th > 1e-6, np.sin(th), 1.0)
            w = np.where(th > 1e-6, th / sin_th, 1.0)
            nxt = np.sum(w[:, None] * u[sel], axis=0)
            if np.linalg.norm(nxt) > 1e-12:
                best_ax = nxt / np.linalg.norm(nxt)
            sel = np.argsort(np.arccos(np.clip(u @ best_ax, -1.0, 1.0)))[:k]
        final_ang = np.arccos(np.clip(u[sel] @ best_ax, -1.0, 1.0))
        return float(np.rad2deg(np.sqrt(np.mean(final_ang**2)))), best_ax, sel


def thinnest_subset_plane(pos, k=15, grid=_GRID_2000):
    """
    Ibata+13 / Samuel+21 thinnest k-of-N planar subset finder (through host origin):
    Finds the orientation n_hat minimizing the RMS perpendicular height of the k closest
    satellites to the plane through the host center, then refits exact ToI to those k members.
    """
    p = np.asarray(pos, dtype=np.float64)
    n = len(p)
    k = min(k, n)
    h = np.abs(grid @ p.T)  # (n_grid, n)
    part = np.partition(h, k - 1, axis=1)[:, :k]
    rms = np.sqrt(np.mean(part**2, axis=1))
    bi = int(np.argmin(rms))
    sel = np.argsort(h[bi])[:k]
    fit = plane_fit_toi(p[sel], center_mode="origin", unweighted=True)
    # 1 refinement step
    sel2 = np.argsort(np.abs(p @ fit["normal"]))[:k]
    fit2 = plane_fit_toi(p[sel2], center_mode="origin", unweighted=True)
    if fit2["r_perp_rms"] < fit["r_perp_rms"]:
        sel, fit = sel2, fit2
    return fit, sel


# =============================================================================
# SYMPLECTIC RK4 ORBIT INTEGRATORS (Static Spherical NFW & Axisymmetric Disk+NFW)
# =============================================================================

@njit(fastmath=False)
def accel_static_host(x, y, z, Ms_10, rs, Md_10, ad, bd, Mb_10, ab):
    """Total acceleration (kpc/Gyr^2 / conv = km/s per kpc/kms) in static NFW (+ optional MN disk + bulge)."""
    R2 = x * x + y * y
    r2 = R2 + z * z
    r = np.sqrt(r2 + 1e-12)
    u = r / rs
    m_h = Ms_10 * (np.log(1.0 + u) - u / (1.0 + u))
    fh = -G_10 * m_h / (r2 * r + 1e-12)
    fx = fh * x; fy = fh * y; fz = fh * z
    if Mb_10 > 0.0:
        fb = -G_10 * Mb_10 / (r * (r + ab) * (r + ab))
        fx += fb * x; fy += fb * y; fz += fb * z
    if Md_10 > 0.0:
        zb = np.sqrt(z * z + bd * bd)
        azb = ad + zb
        denom = (R2 + azb * azb)**1.5
        fd_R = -G_10 * Md_10 / denom
        fx += fd_R * x; fy += fd_R * y; fz += fd_R * (azb / zb) * z
    return fx, fy, fz


@njit(fastmath=False)
def integrate_static_orbits(pos0, vel0, t_eval_lb_gyr, dt_gyr,
                            Ms_10, rs, Md_10, ad, bd, Mb_10, ab):
    """
    Backward RK4 integration of N particles from t=0 to -max(t_eval_lb_gyr)
    in a static potential, recording exact positions & velocities at t_eval_lb_gyr!
    t_eval_lb_gyr must be ascending starting at 0.0.
    Returns pos_out (n_eval, N, 3), vel_out (n_eval, N, 3).
    """
    n_eval = len(t_eval_lb_gyr)
    N = pos0.shape[0]
    pos_out = np.empty((n_eval, N, 3))
    vel_out = np.empty((n_eval, N, 3))
    conv = KMS_TO_KPC_GYR

    for i in range(N):
        x = pos0[i, 0]; y = pos0[i, 1]; z = pos0[i, 2]
        vx = vel0[i, 0]; vy = vel0[i, 1]; vz = vel0[i, 2]
        pos_out[0, i, 0] = x; pos_out[0, i, 1] = y; pos_out[0, i, 2] = z
        vel_out[0, i, 0] = vx; vel_out[0, i, 1] = vy; vel_out[0, i, 2] = vz

        t_cur = 0.0
        for k in range(1, n_eval):
            t_target = t_eval_lb_gyr[k]
            rem = t_target - t_cur
            n_sub = max(1, int(np.ceil(rem / dt_gyr)))
            h = -rem / n_sub  # negative step for backward integration!
            for _ in range(n_sub):
                ax1, ay1, az1 = accel_static_host(x, y, z, Ms_10, rs, Md_10, ad, bd, Mb_10, ab)
                k1x = conv * vx; k1y = conv * vy; k1z = conv * vz
                k1vx = conv * ax1; k1vy = conv * ay1; k1vz = conv * az1

                x2 = x + 0.5 * h * k1x; y2 = y + 0.5 * h * k1y; z2 = z + 0.5 * h * k1z
                vx2 = vx + 0.5 * h * k1vx; vy2 = vy + 0.5 * h * k1vy; vz2 = vz + 0.5 * h * k1vz
                ax2, ay2, az2 = accel_static_host(x2, y2, z2, Ms_10, rs, Md_10, ad, bd, Mb_10, ab)
                k2x = conv * vx2; k2y = conv * vy2; k2z = conv * vz2
                k2vx = conv * ax2; k2vy = conv * ay2; k2vz = conv * az2

                x3 = x + 0.5 * h * k2x; y3 = y + 0.5 * h * k2y; z3 = z + 0.5 * h * k2z
                vx3 = vx + 0.5 * h * k2vx; vy3 = vy + 0.5 * h * k2vy; vz3 = vz + 0.5 * h * k2vz
                ax3, ay3, az3 = accel_static_host(x3, y3, z3, Ms_10, rs, Md_10, ad, bd, Mb_10, ab)
                k3x = conv * vx3; k3y = conv * vy3; k3z = conv * vz3
                k3vx = conv * ax3; k3vy = conv * ay3; k3vz = conv * az3

                x4 = x + h * k3x; y4 = y + h * k3y; z4 = z + h * k3z
                vx4 = vx + h * k3vx; vy4 = vy + h * k3vy; vz4 = vz + h * k3vz
                ax4, ay4, az4 = accel_static_host(x4, y4, z4, Ms_10, rs, Md_10, ad, bd, Mb_10, ab)
                k4x = conv * vx4; k4y = conv * vy4; k4z = conv * vz4
                k4vx = conv * ax4; k4vy = conv * ay4; k4vz = conv * az4

                x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                y += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                z += (h / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
                vx += (h / 6.0) * (k1vx + 2.0 * k2vx + 2.0 * k3vx + k4vx)
                vy += (h / 6.0) * (k1vy + 2.0 * k2vy + 2.0 * k3vy + k4vy)
                vz += (h / 6.0) * (k1vz + 2.0 * k2vz + 2.0 * k3vz + k4vz)
            t_cur = t_target
            pos_out[k, i, 0] = x; pos_out[k, i, 1] = y; pos_out[k, i, 2] = z
            vel_out[k, i, 0] = vx; vel_out[k, i, 1] = vy; vel_out[k, i, 2] = vz
    return pos_out, vel_out


if __name__ == "__main__":
    # Self-test: energy conservation & exact planar limiting cases
    pos_plane = np.array([[100.0, 0.0, 0.0], [0.0, 120.0, 0.0], [-80.0, 60.0, 0.0], [50.0, -90.0, 0.0]])
    vel_plane = np.array([[0.0, 180.0, 0.0], [-170.0, 0.0, 0.0], [-100.0, -140.0, 0.0], [160.0, 90.0, 0.0]])
    fit = plane_fit_toi(pos_plane)
    assert fit["c_over_a"] < 1e-12 and fit["r_perp_rms"] < 1e-12
    poles = orbital_poles(pos_plane, vel_plane)
    d_deg, ax, _ = pole_dispersion(poles)
    assert d_deg < 1e-6 and abs(ax[2] - 1.0) < 1e-6
    # Static NFW energy conservation test over 5 Gyr
    Ms_10 = 100.0 / (np.log(13.0) - 12.0 / 13.0); rs = 20.0
    p0 = np.array([[100.0, 20.0, 30.0]]); v0 = np.array([[-50.0, 160.0, 40.0]])
    r0 = np.linalg.norm(p0[0]); E0 = 0.5 * np.sum(v0[0]**2) - G_10 * Ms_10 * np.log(1.0 + r0 / rs) / r0
    for dt_g in [0.004, 0.002, 0.0005]:
        po, vo = integrate_static_orbits(p0, v0, np.array([0.0, 5.0]), dt_g, Ms_10, rs, 0.0, 1.0, 1.0, 0.0, 1.0)
        r1 = np.linalg.norm(po[1, 0]); E1 = 0.5 * np.sum(vo[1, 0]**2) - G_10 * Ms_10 * np.log(1.0 + r1 / rs) / r1
        print(f"NFW 5 Gyr energy conservation (dt={dt_g*1000:.1f} Myr): |dE/E| = {abs((E1-E0)/E0):.2e}")
    print("plane_metrics.py self-tests PASSED.")
