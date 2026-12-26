#!/usr/bin/env python3
"""3D magnetic null finder (Greene-Poincare / Haynes-Parnell 2007),
separator tracer (fan-ring bisection, Haynes-Parnell 2010 / Glocer 2016),
and AMR field-line / connectivity tools for Vlasiator 6D 'FHA' snapshots.
"""
import numpy as np
from numba import njit
from scipy.ndimage import gaussian_filter

RE = 6371e3
NX0, NY0, NZ0 = 128, 92, 92
XMIN, XMAX = -704e6, 320e6
YMIN, YMAX = -368e6, 368e6
ZMIN, ZMAX = -368e6, 368e6


def build_ref3_grid(d):
    """Return dense uniform ref=3 (dx=1000 km) arrays (B in nT, fr, cn) and origin (x0,y0,z0,h)."""
    m = d["ref"] == 3
    ix, iy, iz = d["ix"][m].astype(np.int64), d["iy"][m].astype(np.int64), d["iz"][m].astype(np.int64)
    i0, i1 = int(ix.min()), int(ix.max())
    j0, j1 = int(iy.min()), int(iy.max())
    k0, k1 = int(iz.min()), int(iz.max())
    shape = (i1 - i0 + 1, j1 - j0 + 1, k1 - k0 + 1)
    h = 1e6  # 1000 km
    B = np.full(shape + (3,), np.nan, dtype=np.float64)
    fr = np.full(shape, np.nan, dtype=np.float64)
    cn = np.full(shape, -1, dtype=np.int8)
    B[ix - i0, iy - j0, iz - k0] = d["B"][m].astype(np.float64) * 1e9
    fr[ix - i0, iy - j0, iz - k0] = d["fr"][m].astype(np.float64)
    cn[ix - i0, iy - j0, iz - k0] = d["cn"][m].astype(np.int8)
    meta = {"x0": XMIN + (i0 + 0.5) * h, "y0": YMIN + (j0 + 0.5) * h, "z0": ZMIN + (k0 + 0.5) * h, "h": h,
            "i0": i0, "j0": j0, "k0": k0}
    out = {"B": B, "fr": fr, "cn": cn, "meta": meta}
    if "E" in d:
        E = np.full(shape + (3,), np.nan, dtype=np.float64)
        V = np.full(shape + (3,), np.nan, dtype=np.float64)
        rho = np.full(shape, np.nan, dtype=np.float64)
        E[ix - i0, iy - j0, iz - k0] = d["E"][m].astype(np.float64) * 1e3  # mV/m
        V[ix - i0, iy - j0, iz - k0] = d["V"][m].astype(np.float64) * 1e-3  # km/s
        rho[ix - i0, iy - j0, iz - k0] = d["rho"][m].astype(np.float64) * 1e-6  # cm^-3
        out["E"], out["V"], out["rho"] = E, V, rho
    return out


def build_composite_grid(d, level=2, x_range=(0.0, 14.0), y_range=(-14.0, 14.0), z_range=(-14.0, 14.0)):
    """Resample AMR snapshot onto a uniform grid at resolution dx = 8000 / 2**level km.
    Every cell center inherits the value of its finest containing AMR cell (exact parent/child lookup).
    """
    h = 8e6 / (1 << level)
    i0 = int(np.floor((x_range[0] * RE - XMIN) / h))
    i1 = int(np.ceil((x_range[1] * RE - XMIN) / h))
    j0 = int(np.floor((y_range[0] * RE - YMIN) / h))
    j1 = int(np.ceil((y_range[1] * RE - YMIN) / h))
    k0 = int(np.floor((z_range[0] * RE - ZMIN) / h))
    k1 = int(np.ceil((z_range[1] * RE - ZMIN) / h))
    nx, ny, nz = i1 - i0 + 1, j1 - j0 + 1, k1 - k0 + 1
    B = np.full((nx, ny, nz, 3), np.nan, dtype=np.float64)
    fr = np.zeros((nx, ny, nz), dtype=np.float64)
    cn = np.full((nx, ny, nz), -1, dtype=np.int8)
    has_plasma = "E" in d
    E = np.full((nx, ny, nz, 3), np.nan, dtype=np.float64) if has_plasma else None
    V = np.full((nx, ny, nz, 3), np.nan, dtype=np.float64) if has_plasma else None

    refs = d["ref"]
    ix_all, iy_all, iz_all = d["ix"].astype(np.int64), d["iy"].astype(np.int64), d["iz"].astype(np.int64)
    B_all = d["B"].astype(np.float64) * 1e9
    fr_all = d["fr"].astype(np.float64)
    cn_all = d["cn"].astype(np.int8)

    # Paint from coarsest to finest so finest wins!
    for r in range(4):
        m = refs == r
        if not np.any(m):
            continue
        if r <= level:
            fac = 1 << (level - r)
            # Each cell at level r fills a fac^3 block on target grid
            ii = ix_all[m] * fac - i0
            jj = iy_all[m] * fac - j0
            kk = iz_all[m] * fac - k0
            for di in range(fac):
                for dj in range(fac):
                    for dk in range(fac):
                        a, b, c = ii + di, jj + dj, kk + dk
                        ok = (a >= 0) & (a < nx) & (b >= 0) & (b < ny) & (c >= 0) & (c < nz)
                        if np.any(ok):
                            B[a[ok], b[ok], c[ok]] = B_all[m][ok]
                            fr[a[ok], b[ok], c[ok]] = fr_all[m][ok]
                            cn[a[ok], b[ok], c[ok]] = cn_all[m][ok]
                            if has_plasma:
                                E[a[ok], b[ok], c[ok]] = d["E"][m][ok].astype(np.float64) * 1e3
                                V[a[ok], b[ok], c[ok]] = d["V"][m][ok].astype(np.float64) * 1e-3
        else:
            # r > level: average child cells falling into each target cell
            fac = 1 << (r - level)
            a = ix_all[m] // fac - i0
            b = iy_all[m] // fac - j0
            c = iz_all[m] // fac - k0
            ok = (a >= 0) & (a < nx) & (b >= 0) & (b < ny) & (c >= 0) & (c < nz)
            if not np.any(ok):
                continue
            a, b, c = a[ok], b[ok], c[ok]
            lin = (a * ny + b) * nz + c
            cnt = np.bincount(lin, minlength=nx * ny * nz)
            nzmask = cnt > 0
            for comp in range(3):
                val = np.bincount(lin, weights=B_all[m][ok, comp], minlength=nx * ny * nz)
                B.reshape(-1, 3)[nzmask, comp] = val[nzmask] / cnt[nzmask]
            val_fr = np.bincount(lin, weights=fr_all[m][ok], minlength=nx * ny * nz)
            fr.ravel()[nzmask] = val_fr[nzmask] / cnt[nzmask]
            # Mode/first for cn
            cn.ravel()[lin] = cn_all[m][ok]
            if has_plasma:
                for comp in range(3):
                    val = np.bincount(lin, weights=d["E"][m][ok, comp].astype(np.float64) * 1e3, minlength=nx * ny * nz)
                    E.reshape(-1, 3)[nzmask, comp] = val[nzmask] / cnt[nzmask]
                    val = np.bincount(lin, weights=d["V"][m][ok, comp].astype(np.float64) * 1e-3, minlength=nx * ny * nz)
                    V.reshape(-1, 3)[nzmask, comp] = val[nzmask] / cnt[nzmask]

    meta = {"x0": XMIN + (i0 + 0.5) * h, "y0": YMIN + (j0 + 0.5) * h, "z0": ZMIN + (k0 + 0.5) * h, "h": h,
            "i0": i0, "j0": j0, "k0": k0, "level": level}
    out = {"B": B, "fr": fr, "cn": cn, "meta": meta}
    if has_plasma:
        out["E"], out["V"] = E, V
    return out


def smooth_B_nan(B, sigma):
    """Normalized Gaussian smoothing ignoring NaNs (preserves NaN mask)."""
    if sigma <= 0:
        return B
    valid = np.isfinite(B[..., 0]).astype(np.float64)
    w = gaussian_filter(valid, sigma=sigma, mode="nearest")
    out = np.full_like(B, np.nan)
    ok = (valid > 0.5) & (w > 1e-6)
    for c in range(3):
        arr = np.where(valid > 0.5, B[..., c], 0.0)
        sm = gaussian_filter(arr, sigma=sigma, mode="nearest")
        out[..., c][ok] = sm[ok] / w[ok]
    return out


@njit
def _solid_angle(a, b, c):
    la = np.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    lb = np.sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2])
    lc = np.sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2])
    if la == 0.0 or lb == 0.0 or lc == 0.0:
        return 0.0
    num = (a[0] * (b[1] * c[2] - b[2] * c[1])
           - a[1] * (b[0] * c[2] - b[2] * c[0])
           + a[2] * (b[0] * c[1] - b[1] * c[0]))
    den = (la * lb * lc
           + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) * lc
           + (a[0] * c[0] + a[1] * c[1] + a[2] * c[2]) * lb
           + (b[0] * c[0] + b[1] * c[1] + b[2] * c[2]) * la)
    return 2.0 * np.arctan2(num, den)


@njit
def _trilinear_val_jac(c, u, v, w):
    f = np.empty(3)
    J = np.empty((3, 3))
    for p in range(3):
        c00 = c[0, p] * (1.0 - u) + c[1, p] * u
        c10 = c[3, p] * (1.0 - u) + c[2, p] * u
        c01 = c[4, p] * (1.0 - u) + c[5, p] * u
        c11 = c[7, p] * (1.0 - u) + c[6, p] * u
        c0 = c00 * (1.0 - v) + c10 * v
        c1 = c01 * (1.0 - v) + c11 * v
        f[p] = c0 * (1.0 - w) + c1 * w
        dc00 = c[1, p] - c[0, p]
        dc10 = c[2, p] - c[3, p]
        dc01 = c[5, p] - c[4, p]
        dc11 = c[6, p] - c[7, p]
        J[p, 0] = (dc00 * (1.0 - v) + dc10 * v) * (1.0 - w) + (dc01 * (1.0 - v) + dc11 * v) * w
        J[p, 1] = (c10 - c00) * (1.0 - w) + (c11 - c01) * w
        J[p, 2] = c1 - c0
    return f, J


@njit
def _find_nulls_numba(Bgrid, x0, y0, z0, h):
    nx, ny, nz, _ = Bgrid.shape
    tris = np.array([
        [0, 3, 2], [0, 2, 1],
        [4, 5, 6], [4, 6, 7],
        [0, 1, 5], [0, 5, 4],
        [3, 7, 6], [3, 6, 2],
        [0, 4, 7], [0, 7, 3],
        [1, 2, 6], [1, 6, 5],
    ], dtype=np.int64)
    # Output rows: x, y, z, deg, i, j, k, J(9 entries)
    max_n = 4000
    out = np.empty((max_n, 17), dtype=np.float64)
    nfound = 0
    c = np.empty((8, 3))
    # 27 seeds (3x3x3) for thorough multi-start damped Newton across ALL sign-change cubes
    n_s = 27
    seeds = np.empty((n_s, 3), dtype=np.float64)
    idx_s = 0
    vals_s = (0.2, 0.5, 0.8)
    for su in range(3):
        for sv in range(3):
            for sw in range(3):
                seeds[idx_s, 0] = vals_s[su]
                seeds[idx_s, 1] = vals_s[sv]
                seeds[idx_s, 2] = vals_s[sw]
                idx_s += 1
    # Opposite-diagonal outward-oriented triangulation (corners 0:(0,0,0),1:(1,0,0),2:(1,1,0),3:(0,1,0),
    # 4:(0,0,1),5:(1,0,1),6:(1,1,1),7:(0,1,1))
    tris_alt = np.array([
        [0, 3, 1], [1, 3, 2],
        [4, 5, 7], [5, 6, 7],
        [0, 1, 4], [1, 5, 4],
        [3, 6, 2], [3, 7, 6],
        [0, 4, 3], [3, 4, 7],
        [1, 2, 5], [2, 6, 5],
    ], dtype=np.int64)
    cell_roots = np.empty((8, 3), dtype=np.float64)
    for i in range(nx - 1):
        for j in range(ny - 1):
            for k in range(nz - 1):
                c[0] = Bgrid[i, j, k]; c[1] = Bgrid[i + 1, j, k]
                c[2] = Bgrid[i + 1, j + 1, k]; c[3] = Bgrid[i, j + 1, k]
                c[4] = Bgrid[i, j, k + 1]; c[5] = Bgrid[i + 1, j, k + 1]
                c[6] = Bgrid[i + 1, j + 1, k + 1]; c[7] = Bgrid[i, j + 1, k + 1]
                ok_v = True
                for m in range(8):
                    if not (np.isfinite(c[m, 0]) and np.isfinite(c[m, 1]) and np.isfinite(c[m, 2])):
                        ok_v = False
                        break
                if not ok_v:
                    continue
                hpx = hnx = hpy = hny = hpz = hnz = False
                for m in range(8):
                    if c[m, 0] >= 0.0: hpx = True
                    if c[m, 0] <= 0.0: hnx = True
                    if c[m, 1] >= 0.0: hpy = True
                    if c[m, 1] <= 0.0: hny = True
                    if c[m, 2] >= 0.0: hpz = True
                    if c[m, 2] <= 0.0: hnz = True
                if not (hpx and hnx and hpy and hny and hpz and hnz):
                    continue
                tot = 0.0
                tot_alt = 0.0
                for t in range(12):
                    tot += _solid_angle(c[tris[t, 0]], c[tris[t, 1]], c[tris[t, 2]])
                    tot_alt += _solid_angle(c[tris_alt[t, 0]], c[tris_alt[t, 1]], c[tris_alt[t, 2]])
                deg = tot / (4.0 * np.pi)
                deg_alt = tot_alt / (4.0 * np.pi)
                # Do NOT skip |deg| < 0.5: fixed-diagonal triangulations miss real trilinear
                # nulls in thin current sheets (and paired nulls inside a single cube)!
                n_cell = 0
                for sidx in range(n_s):
                    u, v, w = seeds[sidx, 0], seeds[sidx, 1], seeds[sidx, 2]
                    for it in range(40):
                        f, J = _trilinear_val_jac(c, u, v, w)
                        fn2 = f[0] * f[0] + f[1] * f[1] + f[2] * f[2]
                        if fn2 < 1e-12:
                            if -0.01 <= u <= 1.01 and -0.01 <= v <= 1.01 and -0.01 <= w <= 1.01:
                                is_dup = False
                                for q in range(n_cell):
                                    du_ = u - cell_roots[q, 0]
                                    dv_ = v - cell_roots[q, 1]
                                    dw_ = w - cell_roots[q, 2]
                                    if du_ * du_ + dv_ * dv_ + dw_ * dw_ < 0.05 * 0.05:
                                        is_dup = True
                                        break
                                if (not is_dup) and n_cell < 8 and nfound < max_n:
                                    cell_roots[n_cell, 0] = u
                                    cell_roots[n_cell, 1] = v
                                    cell_roots[n_cell, 2] = w
                                    n_cell += 1
                                    out[nfound, 0] = x0 + (i + u) * h
                                    out[nfound, 1] = y0 + (j + v) * h
                                    out[nfound, 2] = z0 + (k + w) * h
                                    out[nfound, 3] = deg
                                    out[nfound, 4] = float(i)
                                    out[nfound, 5] = float(j)
                                    out[nfound, 6] = float(k)
                                    for r_ in range(3):
                                        for c_ in range(3):
                                            out[nfound, 7 + 3 * r_ + c_] = J[r_, c_] / h
                                    out[nfound, 16] = deg_alt
                                    nfound += 1
                            break
                        det = (J[0, 0] * (J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1])
                               - J[0, 1] * (J[1, 0] * J[2, 2] - J[1, 2] * J[2, 0])
                               + J[0, 2] * (J[1, 0] * J[2, 1] - J[1, 1] * J[2, 0]))
                        if abs(det) < 1e-14:
                            break
                        # Solve J * d = -f
                        du = -((J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]) * f[0]
                               + (J[0, 2] * J[2, 1] - J[0, 1] * J[2, 2]) * f[1]
                               + (J[0, 1] * J[1, 2] - J[0, 2] * J[1, 1]) * f[2]) / det
                        dv = -((J[1, 2] * J[2, 0] - J[1, 0] * J[2, 2]) * f[0]
                               + (J[0, 0] * J[2, 2] - J[0, 2] * J[2, 0]) * f[1]
                               + (J[0, 2] * J[1, 0] - J[0, 0] * J[1, 2]) * f[2]) / det
                        dw = -((J[1, 0] * J[2, 1] - J[1, 1] * J[2, 0]) * f[0]
                               + (J[0, 1] * J[2, 0] - J[0, 0] * J[2, 1]) * f[1]
                               + (J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]) * f[2]) / det
                        # Backtracking damping line search
                        alpha = 1.0
                        accepted = False
                        for _ls in range(6):
                            un = u + alpha * du
                            vn = v + alpha * dv
                            wn = w + alpha * dw
                            if -0.5 <= un <= 1.5 and -0.5 <= vn <= 1.5 and -0.5 <= wn <= 1.5:
                                fnew, _Jn = _trilinear_val_jac(c, un, vn, wn)
                                if fnew[0] * fnew[0] + fnew[1] * fnew[1] + fnew[2] * fnew[2] < fn2:
                                    u, v, w = un, vn, wn
                                    accepted = True
                                    break
                            alpha *= 0.5
                        if not accepted:
                            break
    return out[:nfound]


@njit
def _sor_clean_divB_numba(B, h, n_iter=400, omega=1.75):
    nx, ny, nz, _ = B.shape
    valid = np.zeros((nx, ny, nz), dtype=np.int8)
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                if np.isfinite(B[i, j, k, 0]) and np.isfinite(B[i, j, k, 1]) and np.isfinite(B[i, j, k, 2]):
                    valid[i, j, k] = 1
    interior = np.zeros((nx, ny, nz), dtype=np.int8)
    divb = np.zeros((nx, ny, nz), dtype=np.float64)
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(1, nz - 1):
                if (valid[i, j, k] and valid[i - 1, j, k] and valid[i + 1, j, k]
                        and valid[i, j - 1, k] and valid[i, j + 1, k]
                        and valid[i, j, k - 1] and valid[i, j, k + 1]):
                    interior[i, j, k] = 1
                    divb[i, j, k] = (
                        (B[i + 1, j, k, 0] - B[i - 1, j, k, 0])
                        + (B[i, j + 1, k, 1] - B[i, j - 1, k, 1])
                        + (B[i, j, k + 1, 2] - B[i, j, k - 1, 2])
                    ) / (2.0 * h)
    phi = np.zeros((nx, ny, nz), dtype=np.float64)
    h2 = h * h
    for _it in range(n_iter):
        for color in range(2):
            for i in range(1, nx - 1):
                for j in range(1, ny - 1):
                    for k in range(1, nz - 1):
                        if ((i + j + k) & 1) == color and interior[i, j, k]:
                            rhs = (phi[i + 1, j, k] + phi[i - 1, j, k]
                                   + phi[i, j + 1, k] + phi[i, j - 1, k]
                                   + phi[i, j, k + 1] + phi[i, j, k - 1]
                                   - h2 * divb[i, j, k]) / 6.0
                            phi[i, j, k] = (1.0 - omega) * phi[i, j, k] + omega * rhs
    Bc = B.copy()
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(1, nz - 1):
                if interior[i, j, k]:
                    Bc[i, j, k, 0] -= (phi[i + 1, j, k] - phi[i - 1, j, k]) / (2.0 * h)
                    Bc[i, j, k, 1] -= (phi[i, j + 1, k] - phi[i, j - 1, k]) / (2.0 * h)
                    Bc[i, j, k, 2] -= (phi[i, j, k + 1] - phi[i, j, k - 1]) / (2.0 * h)
    return Bc, interior


def clean_divB_sor(B, h, n_iter=400, omega=1.75):
    """Masked 3D red-black SOR solenoidal projection B_clean = B - grad(phi), lap(phi)=div(B).
    Returns (B_clean, stats_dict).
    """
    Bc, interior = _sor_clean_divB_numba(B, float(h), int(n_iter), float(omega))
    def _div_rel(arr):
        dx = (arr[2:, 1:-1, 1:-1, 0] - arr[:-2, 1:-1, 1:-1, 0]) / (2.0 * h)
        dy = (arr[1:-1, 2:, 1:-1, 1] - arr[1:-1, :-2, 1:-1, 1]) / (2.0 * h)
        dz = (arr[1:-1, 1:-1, 2:, 2] - arr[1:-1, 1:-1, :-2, 2]) / (2.0 * h)
        den = np.abs(dx) + np.abs(dy) + np.abs(dz)
        m = (interior[1:-1, 1:-1, 1:-1] > 0) & np.isfinite(den) & (den > 1e-6)
        return float(np.median(np.abs(dx + dy + dz)[m] / den[m])) if np.any(m) else float("nan")
    m_int = interior > 0
    dB = np.linalg.norm(Bc[m_int] - B[m_int], axis=-1) if np.any(m_int) else np.zeros(1)
    return Bc, {
        "divB_before_med": _div_rel(B),
        "divB_after_med": _div_rel(Bc),
        "dB_med_nT": float(np.median(dB)),
        "dB_p95_nT": float(np.percentile(dB, 95)),
    }


def find_nulls(grid, sigma=0.0):
    """Find and classify all 3D magnetic nulls on a uniform grid dict."""
    B = smooth_B_nan(grid["B"], sigma) if sigma > 0 else grid["B"]
    m = grid["meta"]
    raw = _find_nulls_numba(B, m["x0"], m["y0"], m["z0"], m["h"])
    nulls = []
    for row in raw:
        pos = row[:3].copy()
        deg = float(row[3])
        deg_alt = float(row[16])
        i, j, k = int(row[4]), int(row[5]), int(row[6])
        J = row[7:16].reshape(3, 3)  # nT / m
        det = float(np.linalg.det(J))
        tr = float(np.trace(J))
        frob = float(np.linalg.norm(J))
        evals_raw = np.linalg.eigvals(J)
        type_raw = "A" if det > 0 else "B"
        # Project out trace (tiny divB residual ~1%) solely for unambiguous A/B & X/O classification
        J_df = J - (tr / 3.0) * np.eye(3)
        evals, evecs = np.linalg.eig(J_df)
        re = np.real(evals)
        n_pos = int(np.sum(re > 0))
        if n_pos == 1:
            # Type A (negative null: 2 incoming fan, 1 outgoing spine, det > 0)
            s_idx = int(np.argmax(re))
            ntype = "A"
            sign_label = -1
        elif n_pos == 2:
            # Type B (positive null: 2 outgoing fan, 1 incoming spine, det < 0)
            s_idx = int(np.argmin(re))
            ntype = "B"
            sign_label = +1
        else:
            s_idx = int(np.argmax(np.abs(re)))
            ntype = "A" if det > 0 else "B"
            sign_label = -1 if det > 0 else +1
        f_idx = [q for q in range(3) if q != s_idx]
        spine = np.real(evecs[:, s_idx])
        spine /= np.linalg.norm(spine)
        # Distinguish hyperbolic (X-type, 3 real eigenvalues) vs elliptic (O-type spiral, complex pair)
        if np.all(np.abs(np.imag(evals[f_idx])) > 1e-18):
            e1 = np.real(evecs[:, f_idx[0]])
            e2 = np.imag(evecs[:, f_idx[0]])
            is_spiral = True
            geom_type = "O_spiral" if abs(np.imag(evals[f_idx[0]])) > abs(np.real(evals[f_idx[0]])) else "X_weak_spiral"
        else:
            e1 = np.real(evecs[:, f_idx[0]])
            e2 = np.real(evecs[:, f_idx[1]])
            is_spiral = False
            geom_type = "X_real"
        e1 = e1 / np.linalg.norm(e1)
        e2 = e2 - np.dot(e2, e1) * e1
        e2 = e2 / np.linalg.norm(e2)
        # Ensure we use the exact real fan plane orthogonal to left eigenvector of spine!
        levals, levecs = np.linalg.eig(J_df.T)
        ls_idx = int(np.argmin(np.abs(levals - evals[s_idx])))
        fnorm = np.real(levecs[:, ls_idx])
        fnorm /= np.linalg.norm(fnorm)
        tmp = np.array([1.0, 0.0, 0.0]) if abs(fnorm[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        u1 = np.cross(fnorm, tmp); u1 /= np.linalg.norm(u1)
        u2 = np.cross(fnorm, u1); u2 /= np.linalg.norm(u2)

        fr_loc = float(np.nanmax(grid["fr"][i:i + 2, j:j + 2, k:k + 2]))
        cn_loc = np.unique(grid["cn"][i:i + 2, j:j + 2, k:k + 2]).tolist()
        nulls.append({
            "pos": pos,
            "pos_RE": pos / RE,
            "deg": deg,
            "deg_alt": deg_alt,
            "det_sign": int(np.sign(det)),
            "type_raw": type_raw,
            "flip_AB": bool(ntype != type_raw),
            "type": ntype,
            "geom": geom_type,
            "sign": sign_label,
            "spiral": is_spiral,
            "divB_rel": abs(tr) / (frob + 1e-30),
            "gradB_nT_per_Mm": frob * 1e6,
            "evals": evals_raw,
            "spine": spine,
            "fan_normal": fnorm,
            "fan_u1": u1,
            "fan_u2": u2,
            "fr_local": fr_loc,
            "cn_local": cn_loc,
        })
    # Deduplicate nulls closer than 0.25*h (rare boundary double-hits)
    dedup = []
    for n in sorted(nulls, key=lambda x: -x["gradB_nT_per_Mm"]):
        if all(np.linalg.norm(n["pos"] - q["pos"]) > 0.25 * m["h"] for q in dedup):
            dedup.append(n)
    return dedup


@njit
def interp_B(Bgrid, x0, y0, z0, h, x, y, z):
    fx = (x - x0) / h
    fy = (y - y0) / h
    fz = (z - z0) / h
    nx, ny, nz, _ = Bgrid.shape
    if fx < 0.0 or fy < 0.0 or fz < 0.0 or fx >= nx - 1 or fy >= ny - 1 or fz >= nz - 1:
        return np.nan, np.nan, np.nan
    i = int(fx); j = int(fy); k = int(fz)
    u = fx - i; v = fy - j; w = fz - k
    out = np.empty(3)
    for p in range(3):
        c000 = Bgrid[i, j, k, p]; c100 = Bgrid[i + 1, j, k, p]
        c010 = Bgrid[i, j + 1, k, p]; c110 = Bgrid[i + 1, j + 1, k, p]
        c001 = Bgrid[i, j, k + 1, p]; c101 = Bgrid[i + 1, j, k + 1, p]
        c011 = Bgrid[i, j + 1, k + 1, p]; c111 = Bgrid[i + 1, j + 1, k + 1, p]
        if not (np.isfinite(c000) and np.isfinite(c100) and np.isfinite(c010) and np.isfinite(c110)
                and np.isfinite(c001) and np.isfinite(c101) and np.isfinite(c011) and np.isfinite(c111)):
            return np.nan, np.nan, np.nan
        c00 = c000 * (1 - u) + c100 * u
        c10 = c010 * (1 - u) + c110 * u
        c01 = c001 * (1 - u) + c101 * u
        c11 = c011 * (1 - u) + c111 * u
        c0 = c00 * (1 - v) + c10 * v
        c1 = c01 * (1 - v) + c11 * v
        out[p] = c0 * (1 - w) + c1 * w
    return out[0], out[1], out[2]


@njit
def trace_line_rk4(Bgrid, x0, y0, z0, h, px, py, pz, sgn, ds, max_steps, r_earth,
                   null_pos, target_types, hit_r, src_idx):
    """Trace unit-b field line with RK4.
    Returns (outcome, target_idx, min_dist, end_x, end_y, end_z, steps):
      outcome: 1 = hit target null, 2 = Earth north (z>0), 3 = Earth south (z<0),
               4 = left box z>0, 5 = left box z<0, 6 = nan/boundary, 0 = max_steps
    """
    x, y, z = px, py, pz
    nnull = null_pos.shape[0]
    best_idx = -1
    best_d = 1e30
    for step in range(max_steps):
        # Check Earth inner boundary
        r2 = x * x + y * y + z * z
        if r2 <= r_earth * r_earth:
            return (2 if z >= 0.0 else 3), best_idx, best_d, x, y, z, step
        # Check target null hits
        if step > 5:
            for q in range(nnull):
                if q == src_idx or target_types[q] == 0:
                    continue
                dx = x - null_pos[q, 0]
                dy = y - null_pos[q, 1]
                dz = z - null_pos[q, 2]
                d = np.sqrt(dx * dx + dy * dy + dz * dz)
                if d < best_d:
                    best_d = d
                    best_idx = q
                if d <= hit_r:
                    return 1, q, d, x, y, z, step
        # Adaptive step near nulls
        bx, by, bz = interp_B(Bgrid, x0, y0, z0, h, x, y, z)
        if not np.isfinite(bx):
            return (4 if z >= 0.0 else 5), best_idx, best_d, x, y, z, step
        bm = np.sqrt(bx * bx + by * by + bz * bz)
        if bm < 1e-9:
            return 6, best_idx, best_d, x, y, z, step
        # RK4 unit-b
        k1x, k1y, k1z = sgn * bx / bm, sgn * by / bm, sgn * bz / bm
        b2x, b2y, b2z = interp_B(Bgrid, x0, y0, z0, h, x + 0.5 * ds * k1x, y + 0.5 * ds * k1y, z + 0.5 * ds * k1z)
        if not np.isfinite(b2x):
            return (4 if z >= 0.0 else 5), best_idx, best_d, x, y, z, step
        b2m = np.sqrt(b2x * b2x + b2y * b2y + b2z * b2z)
        if b2m < 1e-9:
            return 6, best_idx, best_d, x, y, z, step
        k2x, k2y, k2z = sgn * b2x / b2m, sgn * b2y / b2m, sgn * b2z / b2m
        b3x, b3y, b3z = interp_B(Bgrid, x0, y0, z0, h, x + 0.5 * ds * k2x, y + 0.5 * ds * k2y, z + 0.5 * ds * k2z)
        if not np.isfinite(b3x):
            return (4 if z >= 0.0 else 5), best_idx, best_d, x, y, z, step
        b3m = np.sqrt(b3x * b3x + b3y * b3y + b3z * b3z)
        if b3m < 1e-9:
            return 6, best_idx, best_d, x, y, z, step
        k3x, k3y, k3z = sgn * b3x / b3m, sgn * b3y / b3m, sgn * b3z / b3m
        b4x, b4y, b4z = interp_B(Bgrid, x0, y0, z0, h, x + ds * k3x, y + ds * k3y, z + ds * k3z)
        if not np.isfinite(b4x):
            return (4 if z >= 0.0 else 5), best_idx, best_d, x, y, z, step
        b4m = np.sqrt(b4x * b4x + b4y * b4y + b4z * b4z)
        if b4m < 1e-9:
            return 6, best_idx, best_d, x, y, z, step
        k4x, k4y, k4z = sgn * b4x / b4m, sgn * b4y / b4m, sgn * b4z / b4m
        x += (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        y += (ds / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        z += (ds / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
    return 0, best_idx, best_d, x, y, z, max_steps


@njit
def _shoot_ring_numba(B, x0, y0, z0, h, spos, u1, u2, r0, thetas, sgn, ds, max_steps,
                      r_earth, null_pos, target_mask, hit_r, src_idx):
    n = thetas.shape[0]
    labels = np.empty(n, dtype=np.int64)
    t_idx = np.empty(n, dtype=np.int64)
    min_d = np.empty(n, dtype=np.float64)
    ends = np.empty((n, 3), dtype=np.float64)
    for k in range(n):
        th = thetas[k]
        ct = np.cos(th); st = np.sin(th)
        px = spos[0] + r0 * (ct * u1[0] + st * u2[0])
        py = spos[1] + r0 * (ct * u1[1] + st * u2[1])
        pz = spos[2] + r0 * (ct * u1[2] + st * u2[2])
        oc, qi, dm, ex, ey, ez, _st = trace_line_rk4(
            B, x0, y0, z0, h, px, py, pz, sgn, ds, max_steps, r_earth, null_pos, target_mask, hit_r, src_idx
        )
        labels[k] = oc; t_idx[k] = qi; min_d[k] = dm
        ends[k, 0] = ex; ends[k, 1] = ey; ends[k, 2] = ez
    return labels, t_idx, min_d, ends


def trace_separators(grid, nulls, n_ring=180, r0_fac=0.15, hit_fac=0.35, ds_fac=0.2,
                     max_steps=1500, sigma=0.0, r_earth=4.8 * RE, bidirectional=True):
    """Find separators connecting Type B (+, outgoing fan) nulls to Type A (-, incoming fan) nulls
    using fan-ring connectivity jump bisection + footpoint-jump detection (Haynes & Parnell 2010).
    """
    B = smooth_B_nan(grid["B"], sigma) if sigma > 0 else grid["B"]
    m = grid["meta"]
    h = m["h"]
    null_pos = np.array([n["pos"] for n in nulls], dtype=np.float64) if nulls else np.zeros((0, 3))
    types_A = np.array([1 if n["type"] == "A" else 0 for n in nulls], dtype=np.int8)
    types_B = np.array([1 if n["type"] == "B" else 0 for n in nulls], dtype=np.int8)
    r0 = r0_fac * h
    hit_r = hit_fac * h
    ds = ds_fac * h
    seps = []

    def _run_dir(src_type, target_mask, sgn):
        for src_idx, src in enumerate(nulls):
            if src["type"] != src_type:
                continue
            thetas = np.linspace(0.0, 2.0 * np.pi, n_ring, endpoint=False)

            def shoot(th):
                p = src["pos"] + r0 * (np.cos(th) * src["fan_u1"] + np.sin(th) * src["fan_u2"])
                return trace_line_rk4(B, m["x0"], m["y0"], m["z0"], h, p[0], p[1], p[2],
                                      sgn, ds, max_steps, r_earth, null_pos, target_mask, hit_r, src_idx)

            labels, t_idx, min_d, ends = _shoot_ring_numba(
                B, m["x0"], m["y0"], m["z0"], h, src["pos"], src["fan_u1"], src["fan_u2"],
                r0, thetas, sgn, ds, max_steps, r_earth, null_pos, target_mask, hit_r, src_idx
            )
            # Direct hits
            for k in range(n_ring):
                if labels[k] == 1:
                    b_idx = src_idx if src_type == "B" else int(t_idx[k])
                    a_idx = int(t_idx[k]) if src_type == "B" else src_idx
                    dup = any(s["B"] == b_idx and s["A"] == a_idx and
                              ((s["dir"] == src_type and abs((s["theta"] - thetas[k] + np.pi) % (2 * np.pi) - np.pi) < 0.12)
                               or s["dir"] != src_type) for s in seps)
                    if not dup:
                        seps.append({"B": b_idx, "A": a_idx, "dir": src_type,
                                     "theta": float(thetas[k]), "min_d_dx": float(min_d[k] / h),
                                     "method": "direct",
                                     "ds_fac": float(ds_fac), "max_steps": int(max_steps),
                                     "hit_fac": float(hit_fac), "r_earth": float(r_earth),
                                     "seed": src["pos"] + r0 * (np.cos(thetas[k]) * src["fan_u1"] + np.sin(thetas[k]) * src["fan_u2"])})
            # Bisect either connectivity-label jumps OR large footpoint jumps (> 2.0*h)
            for k in range(n_ring):
                k2 = (k + 1) % n_ring
                end_jump = np.linalg.norm(ends[k] - ends[k2]) > 2.0 * h
                if labels[k] != labels[k2] or end_jump:
                    a = float(thetas[k])
                    b = float(thetas[k2]) if k2 > k else float(thetas[k2]) + 2.0 * np.pi
                    la = int(labels[k])
                    ea = ends[k]
                    best = None
                    for _ in range(20):
                        mid = 0.5 * (a + b)
                        rm = shoot(mid)
                        if rm[0] == 1:
                            best = (mid, int(rm[1]), float(rm[2] / h))
                            break
                        if rm[1] >= 0 and (best is None or rm[2] / h < best[2]):
                            best = (mid, int(rm[1]), float(rm[2] / h))
                        em = np.array([rm[3], rm[4], rm[5]])
                        if rm[0] == la and np.linalg.norm(em - ea) < np.linalg.norm(em - ends[k2]):
                            a = mid
                            ea = em
                        else:
                            b = mid
                    if best is not None and best[2] < 0.75:
                        th_b = float(best[0] % (2 * np.pi))
                        b_idx = src_idx if src_type == "B" else best[1]
                        a_idx = best[1] if src_type == "B" else src_idx
                        dup = any(s["B"] == b_idx and s["A"] == a_idx and
                                  ((s["dir"] == src_type and abs((s["theta"] - th_b + np.pi) % (2 * np.pi) - np.pi) < 0.12)
                                   or s["dir"] != src_type) for s in seps)
                        if not dup:
                            seps.append({"B": b_idx, "A": a_idx, "dir": src_type,
                                         "theta": th_b, "min_d_dx": best[2], "method": "bisect",
                                         "ds_fac": float(ds_fac), "max_steps": int(max_steps),
                                         "hit_fac": float(hit_fac), "r_earth": float(r_earth),
                                         "seed": src["pos"] + r0 * (np.cos(th_b) * src["fan_u1"] + np.sin(th_b) * src["fan_u2"])})

    _run_dir("B", types_A, +1.0)
    if bidirectional:
        _run_dir("A", types_B, -1.0)
    return seps


def trace_curve(grid, p0, sgn=+1.0, ds_fac=0.2, max_steps=1500, stop_r_earth=4.8 * RE, sigma=0.0):
    B = smooth_B_nan(grid["B"], sigma) if sigma > 0 else grid["B"]
    m = grid["meta"]
    h = m["h"]
    ds = ds_fac * h
    pts = [np.array(p0, dtype=np.float64)]
    x, y, z = float(p0[0]), float(p0[1]), float(p0[2])
    for _ in range(max_steps):
        if x * x + y * y + z * z <= stop_r_earth * stop_r_earth:
            break
        bx, by, bz = interp_B(B, m["x0"], m["y0"], m["z0"], h, x, y, z)
        if not np.isfinite(bx):
            break
        bm = np.sqrt(bx * bx + by * by + bz * bz)
        if bm < 1e-9:
            break
        k1 = sgn * np.array([bx, by, bz]) / bm
        b2 = np.array(interp_B(B, m["x0"], m["y0"], m["z0"], h, *(np.array([x, y, z]) + 0.5 * ds * k1)))
        if not np.isfinite(b2[0]) or np.linalg.norm(b2) < 1e-9:
            break
        k2 = sgn * b2 / np.linalg.norm(b2)
        b3 = np.array(interp_B(B, m["x0"], m["y0"], m["z0"], h, *(np.array([x, y, z]) + 0.5 * ds * k2)))
        if not np.isfinite(b3[0]) or np.linalg.norm(b3) < 1e-9:
            break
        k3 = sgn * b3 / np.linalg.norm(b3)
        b4 = np.array(interp_B(B, m["x0"], m["y0"], m["z0"], h, *(np.array([x, y, z]) + ds * k3)))
        if not np.isfinite(b4[0]) or np.linalg.norm(b4) < 1e-9:
            break
        k4 = sgn * b4 / np.linalg.norm(b4)
        p_new = np.array([x, y, z]) + (ds / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        x, y, z = float(p_new[0]), float(p_new[1]), float(p_new[2])
        pts.append(p_new)
    return np.array(pts)
