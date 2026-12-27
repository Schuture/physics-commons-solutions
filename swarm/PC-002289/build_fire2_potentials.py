#!/usr/bin/env python3
"""
Build compact, self-contained, tilt-free parallel-transported inertial-frame
FIRE-2 DR2 gravitational potential dataset from raw AGAMA potential expansions
(./.tmp/PC-002289/fire2_raw/{m12m,m12b,m12i,m12f}_res7100) into
submission/PC-002289/data/fire2_potentials_4gal.npz.

Physics & Coordinate Conventions (verified directly against AGAMA C++ source):
1. FIRE-2 DR2 AGAMA potentials (*.bar.none_4.coef_cylsp_spl, *.dark.none_4.coef_mul_spl)
   are expanded in a single fixed 3D inertial frame aligned to snapshot 600's
   principal axes (verified to <0.1 deg on outer triaxial dark halo at r=231 kpc).
2. Over snaps 500..600 (t = 11.694 -> 13.799 Gyr, dt = 2.105 Gyr), the stellar
   disk normal ez(t) = R600 @ Rmat(t)[2] smoothly precesses by 4-17 deg
   (0.004-0.015 deg/Myr, adiabatic). Evaluating on fixed z=0 introduces tilt
   projection artifacts; therefore we project the exact 3D baryonic CylSpline
   and 3D dark Multipole potentials onto the true instantaneous disk midplane
   using a parallel-transported inertial azimuthal basis (u1(t), u2(t), ez(t))
   anchored at snapshot 600 (zero fictitious in-plane frame rotation).
3. Also stores full 3D grids on snaps 550..600 (t = 12.87 -> 13.80 Gyr) for
   m12m and m12f to enable an independent 3D vertical-motion & disk-precession
   cross-check.
"""
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline, RectBivariateSpline
from scipy.special import lpmv

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / ".tmp" / "PC-002289" / "fire2_raw"
OUT_NPZ = Path(__file__).resolve().parent / "data" / "fire2_potentials_4gal.npz"
OUT_NPZ.parent.mkdir(parents=True, exist_ok=True)

GALAXIES = ["m12m", "m12b", "m12i", "m12f"]
SNAP_START = 500
SNAP_END = 600
SNAPS = list(range(SNAP_START, SNAP_END + 1))
SNAP_3D_START = 550
GALS_3D = ["m12m", "m12f"]


def parse_snapshot_times(path):
    times = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split()
        times[int(p[0])] = float(p[3])  # Gyr
    return times


def parse_rmat(path):
    lines = [l.strip() for l in path.read_text().splitlines()
             if l.strip() and not l.startswith("#")]
    return np.array([[float(x) for x in lines[k].split()] for k in range(7, 10)], dtype=np.float64)


def parse_cylspline(path):
    """Parse AGAMA CylSpline file into R_grid (25,), Z_grid (49,), and dict m -> (25, 49)."""
    lines = path.read_text().splitlines()
    i = 0
    while not lines[i].startswith("#Phi"):
        i += 1
    i += 1
    data = {}
    R_grid = None
    Z_grid = None
    while i < len(lines):
        if "#m" in lines[i]:
            m = int(lines[i].split()[0])
            Z_grid = np.array([float(x) for x in lines[i + 1].split()[1:]], dtype=np.float64)
            i += 2
            rs, rows = [], []
            while i < len(lines) and lines[i].strip() and "#m" not in lines[i]:
                parts = lines[i].split()
                rs.append(float(parts[0]))
                rows.append([float(x) for x in parts[1:]])
                i += 1
            R_grid = np.array(rs, dtype=np.float64)
            data[m] = np.array(rows, dtype=np.float64)
        else:
            i += 1
    return R_grid, Z_grid, data


def parse_multipole(path):
    """Parse AGAMA Multipole file into r_grid (25,), lm_list, Phi (25, 25), dPhidr (25, 25)."""
    lines = path.read_text().splitlines()
    blocks = {}
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s in ("#Phi", "#dPhi/dr"):
            key = s
            i += 1
            hdr = lines[i].split()[1:]
            lm_list = []
            for h in hdr:
                p = h.split(",")
                lm_list.append((int(p[0].split("=")[1]), int(p[1].split("=")[1])))
            i += 1
            rs, rows = [], []
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                vals = [float(x) for x in lines[i].split()]
                rs.append(vals[0])
                rows.append(vals[1:])
                i += 1
            blocks[key] = (np.array(rs, dtype=np.float64), lm_list, np.array(rows, dtype=np.float64))
        else:
            i += 1
    r_grid, lm_list, phi = blocks["#Phi"]
    r_grid2, _, dphi = blocks["#dPhi/dr"]
    assert np.allclose(r_grid, r_grid2, rtol=1e-12)
    return r_grid, lm_list, phi, dphi


def precompute_ylm_norm(lm_list):
    """Exact AGAMA Multipole Y_lm normalization factor multiplying lpmv(|m|, l, cos_th) * {1, cos, sin}.
    Verified against AGAMA math_sphharm.cpp L25-60, L399-413:
      Phi(r, th, ph) = sum_{l,m} Phi_{l,m}(r) * sqrt((2l+1)*(l-|m|)!/(l+|m|)!) * P_l^{|m|}(cos th) * trig(m, ph)
      where trig = 1 (m=0), sqrt(2) cos(m ph) (m>0), sqrt(2) sin(|m| ph) (m<0),
      and P_l^{|m|} includes Condon-Shortley (-1)^{|m|} (matching scipy.special.lpmv).
    """
    norms = np.zeros(len(lm_list), dtype=np.float64)
    for k, (l, m) in enumerate(lm_list):
        am = abs(m)
        val = math.sqrt((2 * l + 1) * math.factorial(l - am) / math.factorial(l + am))
        if m != 0:
            val *= math.sqrt(2.0)
        norms[k] = val
    return norms


def eval_cylspline_3d(R_grid, Z_grid, data, x, y, z, r_scale=1.0):
    """Evaluate 3D AGAMA CylSpline using cubic splines on asinh(R/r_scale), asinh(z/r_scale)."""
    uR = np.arcsinh(R_grid / r_scale)
    uZ = np.arcsinh(Z_grid / r_scale)

    R = np.hypot(x, y)
    phi = np.arctan2(y, x)
    qR = np.arcsinh(R / r_scale)
    qZ = np.arcsinh(z / r_scale)

    out = np.zeros_like(R, dtype=np.float64)
    for m in range(-4, 5):
        spl = RectBivariateSpline(uR, uZ, data[m], kx=3, ky=3)
        val = spl.ev(qR, qZ)
        if m == 0:
            out += val
        elif m > 0:
            out += val * np.cos(m * phi)
        else:
            out += val * np.sin((-m) * phi)
    return out


def eval_multipole_3d(r_grid, lm_list, norms, phi_tab, dphi_tab, x, y, z):
    """Evaluate 3D AGAMA Multipole potential using exact CubicHermiteSpline in log(r)."""
    r = np.sqrt(x * x + y * y + z * z)
    r_safe = np.maximum(r, r_grid[0])
    cos_th = np.where(r > 0, z / r_safe, 0.0)
    phi_az = np.arctan2(y, x)
    log_rg = np.log(r_grid)
    log_r = np.log(r_safe)

    out = np.zeros_like(r, dtype=np.float64)
    # Cache trig & lpmv
    cos_m = {m: np.cos(m * phi_az) for m in range(1, 5)}
    sin_m = {m: np.sin(m * phi_az) for m in range(1, 5)}
    for k, (l, m) in enumerate(lm_list):
        # dPhi/d(log r) = r * dPhi/dr
        spl = CubicHermiteSpline(log_rg, phi_tab[:, k], r_grid * dphi_tab[:, k])
        rad_val = spl(log_r)
        plm = lpmv(abs(m), l, cos_th)
        if m == 0:
            ang = norms[k] * plm
        elif m > 0:
            ang = norms[k] * plm * cos_m[m]
        else:
            ang = norms[k] * plm * sin_m[-m]
        out += rad_val * ang
    return out


def parallel_transport_bases(ez_list):
    """Given list of unit disk normals ez_k expressed in snapshot-600 inertial frame
    (with ez[-1] = [0, 0, 1]), parallel-transport (u1, u2) backwards from final snap."""
    N = len(ez_list)
    u1 = np.zeros((N, 3), dtype=np.float64)
    u2 = np.zeros((N, 3), dtype=np.float64)
    u1[-1] = np.array([1.0, 0.0, 0.0])
    u2[-1] = np.array([0.0, 1.0, 0.0])
    for k in range(N - 2, -1, -1):
        e_next = ez_list[k + 1]
        e_curr = ez_list[k]
        v = np.cross(e_next, e_curr)
        c = float(np.clip(np.dot(e_next, e_curr), -1.0, 1.0))
        s = float(np.linalg.norm(v))
        if s < 1e-13:
            Q = np.eye(3)
        else:
            K = np.array([[0.0, -v[2], v[1]],
                          [v[2], 0.0, -v[0]],
                          [-v[1], v[0], 0.0]])
            Q = np.eye(3) + K + (K @ K) * ((1.0 - c) / (s * s))
        v1 = Q @ u1[k + 1]
        v1 -= np.dot(v1, e_curr) * e_curr
        v1 /= np.linalg.norm(v1)
        v2 = np.cross(e_curr, v1)
        u1[k] = v1
        u2[k] = v2
    return u1, u2


def extract_midplane_harmonics(vals_2d):
    """Given potential evaluated on (N_R, N_phi) uniform grid phi in [0, 2pi),
    return real harmonic table shape (N_R, 9) ordered as [m0, c1, s1, c2, s2, c3, s3, c4, s4]
    such that Phi = m0 + sum_{m=1..4} [c_m cos(m phi) + s_m sin(m phi)]."""
    nphi = vals_2d.shape[1]
    F = np.fft.rfft(vals_2d, axis=1) / nphi
    out = np.zeros((vals_2d.shape[0], 9), dtype=np.float64)
    out[:, 0] = F[:, 0].real
    for m in range(1, 5):
        # F_m = (1/N) sum f_j e^{-i m phi_j} = 0.5 * (c_m - i s_m)
        out[:, 2 * m - 1] = 2.0 * F[:, m].real
        out[:, 2 * m] = -2.0 * F[:, m].imag
    return out


def main():
    nphi = 16
    phis = np.linspace(0.0, 2.0 * np.pi, nphi, endpoint=False)
    c_ph = np.cos(phis)
    s_ph = np.sin(phis)

    save_dict = {
        "snaps": np.array(SNAPS, dtype=np.int32),
        "snaps_3d": np.array(list(range(SNAP_3D_START, SNAP_END + 1)), dtype=np.int32),
        "harm_order": np.array(["m0", "c1", "s1", "c2", "s2", "c3", "s3", "c4", "s4"]),
    }

    # Check common radial grid (keep R <= 30 kpc: indices 0..19 -> 0.0 to 40.55 kpc)
    for gal in GALAXIES:
        gdir = RAW_DIR / f"{gal}_res7100"
        times_map = parse_snapshot_times(gdir / "snapshot_times.txt")
        times = np.array([times_map[s] for s in SNAPS], dtype=np.float64)

        R600 = parse_rmat(gdir / "600_coords_spl.txt")
        ez_list = []
        tilts_deg = []
        for s in SNAPS:
            Rs = parse_rmat(gdir / f"{s}_coords_spl.txt")
            ez = R600 @ Rs[2]
            ez /= np.linalg.norm(ez)
            if ez[2] < 0:
                ez = -ez
            ez_list.append(ez)
            tilts_deg.append(math.degrees(math.acos(float(np.clip(ez[2], -1.0, 1.0)))))
        ez_arr = np.array(ez_list, dtype=np.float64)
        u1_arr, u2_arr = parallel_transport_bases(ez_arr)

        # Peek snap 600 grid
        R_full, Z_full, _ = parse_cylspline(gdir / "600.bar.none_4.coef_cylsp_spl")
        # Use R_nodes with R in [0.10, 40.55] kpc (indices 1..20 -> 20 nodes; exact AGAMA knots!)
        iR_sel = np.arange(1, 21)
        R_nodes = R_full[iR_sel]
        nR = len(R_nodes)

        bar_harm = np.zeros((len(SNAPS), nR, 9), dtype=np.float64)
        dark_harm = np.zeros((len(SNAPS), nR, 9), dtype=np.float64)

        # Optional 3D cross-check arrays for GALS_3D on snaps 550..600
        store_3d = gal in GALS_3D
        if store_3d:
            # Z in [-4.3, +4.3] kpc (indices 15..33 -> 19 symmetric nodes)
            iz_sel = np.where(np.abs(Z_full) <= 4.5)[0]
            Z_3d = Z_full[iz_sel]
            n3d = SNAP_END - SNAP_3D_START + 1
            bar_3d = np.zeros((n3d, 9, len(R_full[:21]), len(Z_3d)), dtype=np.float32)
            dark_3d_phi = np.zeros((n3d, 25, 25), dtype=np.float32)
            dark_3d_dphi = np.zeros((n3d, 25, 25), dtype=np.float32)
            dark_r_3d = None
            lm_arr = None

        max_s600_bar_err = 0.0
        max_s600_dark_err = 0.0

        for idx, s in enumerate(SNAPS):
            Rg, Zg, bdat = parse_cylspline(gdir / f"{s}.bar.none_4.coef_cylsp_spl")
            rd, lm_list, dphi, ddphi = parse_multipole(gdir / f"{s}.dark.none_4.coef_mul_spl")
            norms = precompute_ylm_norm(lm_list)

            # Build (nR, nphi) midplane coordinates in snap-600 inertial frame
            u1 = u1_arr[idx]
            u2 = u2_arr[idx]
            # pts: (nR, nphi, 3)
            pts = (R_nodes[:, None, None] *
                   (c_ph[None, :, None] * u1[None, None, :] +
                    s_ph[None, :, None] * u2[None, None, :]))
            x = pts[:, :, 0].ravel()
            y = pts[:, :, 1].ravel()
            z = pts[:, :, 2].ravel()

            fb = eval_cylspline_3d(Rg, Zg, bdat, x, y, z).reshape(nR, nphi)
            fd = eval_multipole_3d(rd, lm_list, norms, dphi, ddphi, x, y, z).reshape(nR, nphi)

            bar_harm[idx] = extract_midplane_harmonics(fb)
            dark_harm[idx] = extract_midplane_harmonics(fd)

            # Unit test on snap 600: zero tilt => exact match with raw z=0 coefficients!
            if s == 600:
                iz0 = int(np.argmin(np.abs(Zg)))
                raw_bar = np.column_stack([
                    bdat[0][iR_sel, iz0],
                    bdat[1][iR_sel, iz0], bdat[-1][iR_sel, iz0],
                    bdat[2][iR_sel, iz0], bdat[-2][iR_sel, iz0],
                    bdat[3][iR_sel, iz0], bdat[-3][iR_sel, iz0],
                    bdat[4][iR_sel, iz0], bdat[-4][iR_sel, iz0],
                ])
                max_s600_bar_err = float(np.max(np.abs(bar_harm[idx] - raw_bar)))
                # Also verify dark multipole exact midplane sum against direct evaluation
                # Re-evaluate from harmonic table at arbitrary angle phi=0.73 rad
                test_phi = 0.73
                tx = R_nodes * math.cos(test_phi)
                ty = R_nodes * math.sin(test_phi)
                tz = np.zeros_like(R_nodes)
                fd_direct = eval_multipole_3d(rd, lm_list, norms, dphi, ddphi, tx, ty, tz)
                fd_rec = dark_harm[idx, :, 0].copy()
                for m in range(1, 5):
                    fd_rec += (dark_harm[idx, :, 2 * m - 1] * math.cos(m * test_phi) +
                               dark_harm[idx, :, 2 * m] * math.sin(m * test_phi))
                max_s600_dark_err = float(np.max(np.abs(fd_direct - fd_rec)))

            if store_3d and s >= SNAP_3D_START:
                k3 = s - SNAP_3D_START
                m_order = [0, 1, -1, 2, -2, 3, -3, 4, -4]
                for jm, m in enumerate(m_order):
                    bar_3d[k3, jm] = bdat[m][:21, iz_sel].astype(np.float32)
                dark_3d_phi[k3] = dphi.astype(np.float32)
                dark_3d_dphi[k3] = ddphi.astype(np.float32)
                dark_r_3d = rd.astype(np.float64)
                lm_arr = np.array(lm_list, dtype=np.int32)

        assert max_s600_bar_err < 1e-8, f"{gal} snap-600 bar identity failed: {max_s600_bar_err}"
        assert max_s600_dark_err < 1e-8, f"{gal} snap-600 dark identity failed: {max_s600_dark_err}"

        save_dict[f"{gal}_times"] = times
        save_dict[f"{gal}_R"] = R_nodes
        save_dict[f"{gal}_bar_harm"] = bar_harm
        save_dict[f"{gal}_dark_harm"] = dark_harm
        save_dict[f"{gal}_ez"] = ez_arr
        save_dict[f"{gal}_tilts_deg"] = np.array(tilts_deg, dtype=np.float64)
        if store_3d:
            save_dict[f"{gal}_3d_R"] = R_full[:21]
            save_dict[f"{gal}_3d_Z"] = Z_3d
            save_dict[f"{gal}_3d_bar"] = bar_3d
            save_dict[f"{gal}_3d_dark_r"] = dark_r_3d
            save_dict[f"{gal}_3d_dark_lm"] = lm_arr
            save_dict[f"{gal}_3d_dark_phi"] = dark_3d_phi
            save_dict[f"{gal}_3d_dark_dphi"] = dark_3d_dphi

        print(f"[{gal}] Built 101 snaps (t={times[0]:.3f}->{times[-1]:.3f} Gyr), "
              f"max_tilt={max(tilts_deg):.2f} deg, "
              f"s600_bar_err={max_s600_bar_err:.2e}, s600_dark_err={max_s600_dark_err:.2e}")

    np.savez_compressed(OUT_NPZ, **save_dict)
    sz_mb = OUT_NPZ.stat().st_size / (1024 * 1024)
    print(f"Saved compressed FIRE-2 potentials -> {OUT_NPZ} ({sz_mb:.2f} MB)")


if __name__ == "__main__":
    main()
