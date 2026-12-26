"""
Pure-NumPy HEALPix (RING & NESTED), coordinate transforms, FITS binary-table
reader, and cut-sky dipole/template least-squares fitting utilities.
Zero dependency on healpy or astropy.
"""
import numpy as np
import re

# ICRS -> Galactic rotation matrix (Hipparcos/Perryman 1997 / Astropy standard)
_R_ICRS_TO_GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
], dtype=np.float64)

# ICRS -> J2000 Ecliptic (obliquity eps = 23.4392911111 deg)
_EPS_ECL = np.deg2rad(23.43929111111111)
_R_ICRS_TO_ECL = np.array([
    [1.0, 0.0, 0.0],
    [0.0, np.cos(_EPS_ECL), np.sin(_EPS_ECL)],
    [0.0, -np.sin(_EPS_ECL), np.cos(_EPS_ECL)],
], dtype=np.float64)
_R_GAL_TO_ECL = _R_ICRS_TO_ECL @ _R_ICRS_TO_GAL.T

# CMB dipole (Planck 2018 / Bashir et al. 2025)
CMB_LON_DEG = 264.021
CMB_LAT_DEG = 48.253
CMB_VEL_KMS = 369.82
C_KMS = 299792.458
CMB_BETA = CMB_VEL_KMS / C_KMS


def dir2vec(lon_deg, lat_deg):
    lon = np.deg2rad(np.asarray(lon_deg, dtype=np.float64))
    lat = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    cl = np.cos(lat)
    return np.stack([cl * np.cos(lon), cl * np.sin(lon), np.sin(lat)], axis=-1)


def vec2dir(vec):
    v = np.asarray(vec, dtype=np.float64)
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    v = v / norm
    lat = np.rad2deg(np.arcsin(np.clip(v[..., 2], -1.0, 1.0)))
    lon = np.mod(np.rad2deg(np.arctan2(v[..., 1], v[..., 0])), 360.0)
    return lon, lat


def equatorial_to_galactic(ra_deg, dec_deg):
    v = dir2vec(ra_deg, dec_deg)
    vg = v @ _R_ICRS_TO_GAL.T
    return vec2dir(vg)


def galactic_to_equatorial(glon_deg, glat_deg):
    v = dir2vec(glon_deg, glat_deg)
    ve = v @ _R_ICRS_TO_GAL
    return vec2dir(ve)


def galactic_to_ecliptic(glon_deg, glat_deg):
    v = dir2vec(glon_deg, glat_deg)
    vec = v @ _R_GAL_TO_ECL.T
    return vec2dir(vec)


def equatorial_to_ecliptic(ra_deg, dec_deg):
    v = dir2vec(ra_deg, dec_deg)
    vec = v @ _R_ICRS_TO_ECL.T
    return vec2dir(vec)


def nside2npix(nside):
    return 12 * nside * nside


def ang2pix_ring(nside, lon_deg, lat_deg):
    """Exact Górski et al. (2005) HEALPix RING pixel indexing."""
    phi = np.mod(np.deg2rad(np.asarray(lon_deg, dtype=np.float64)), 2.0 * np.pi)
    z = np.sin(np.deg2rad(np.asarray(lat_deg, dtype=np.float64)))
    za = np.abs(z)
    tt = np.mod(phi, 2.0 * np.pi) * (2.0 / np.pi)  # in [0, 4)

    scalar = np.ndim(phi) == 0 and np.ndim(z) == 0
    z = np.atleast_1d(z)
    za = np.atleast_1d(za)
    tt = np.atleast_1d(tt)

    npix = 12 * nside * nside
    ncap = 2 * nside * (nside - 1)
    ipix = np.empty(z.shape, dtype=np.int64)

    eq = za <= (2.0 / 3.0)
    if np.any(eq):
        ze = z[eq]
        tte = tt[eq]
        temp1 = nside * (0.5 + tte)
        temp2 = nside * ze * 0.75
        jp = np.floor(temp1 - temp2).astype(np.int64)
        jm = np.floor(temp1 + temp2).astype(np.int64)
        ir = nside + 1 + jp - jm  # in {1, 2*nside+1}
        kshift = 1 - (ir & 1)
        ip = (jp + jm - nside + kshift + 1) // 2
        ip = np.mod(ip, 4 * nside)
        ipix[eq] = ncap + (ir - 1) * (4 * nside) + ip

    pol = ~eq
    if np.any(pol):
        zp = z[pol]
        zap = za[pol]
        ttp = tt[pol]
        tp = ttp - np.floor(ttp)
        tmp = nside * np.sqrt(np.maximum(3.0 * (1.0 - zap), 0.0))
        jp = np.floor(tp * tmp).astype(np.int64)
        jm = np.floor((1.0 - tp) * tmp).astype(np.int64)
        ir = jp + jm + 1
        ip = np.floor(ttp * ir).astype(np.int64)
        ip = np.mod(ip, 4 * ir)
        north = zp > 0
        out = np.empty_like(ir)
        out[north] = 2 * ir[north] * (ir[north] - 1) + ip[north]
        out[~north] = npix - 2 * ir[~north] * (ir[~north] + 1) + ip[~north]
        ipix[pol] = out

    return int(ipix[0]) if scalar else ipix


def pix2ang_ring(nside, ipix=None):
    """Exact Górski et al. (2005) HEALPix RING pixel centers (lon_deg, lat_deg)."""
    npix = 12 * nside * nside
    ncap = 2 * nside * (nside - 1)
    if ipix is None:
        p = np.arange(npix, dtype=np.int64)
    else:
        p = np.atleast_1d(np.asarray(ipix, dtype=np.int64))
    z = np.empty(p.shape, dtype=np.float64)
    phi = np.empty(p.shape, dtype=np.float64)
    fact2 = 4.0 / npix
    fact1 = (nside << 1) * fact2

    n = p < ncap
    if np.any(n):
        pn = p[n] + 1
        iph = (pn - 1) // 2
        iring = (1 + np.floor(np.sqrt(1.0 + 2.0 * (pn - 1))).astype(np.int64)) // 2
        # Verify exact ring using quadratic boundary
        while True:
            too_hi = 2 * iring * (iring - 1) >= pn
            too_lo = 2 * iring * (iring + 1) < pn
            if not (np.any(too_hi) or np.any(too_lo)):
                break
            iring[too_hi] -= 1
            iring[too_lo] += 1
        iphi = pn - 2 * iring * (iring - 1)
        z[n] = 1.0 - (iring * iring) * fact2
        phi[n] = (iphi - 0.5) * (0.5 * np.pi / iring)

    e = (p >= ncap) & (p < npix - ncap)
    if np.any(e):
        ip = p[e] - ncap
        iring = ip // (4 * nside) + nside
        iphi = (ip % (4 * nside)) + 1
        fodd = np.where((iring + nside) & 1, 1.0, 0.5)
        nl2 = 2 * nside
        z[e] = (nl2 - iring) * fact1
        phi[e] = (iphi - fodd) * (np.pi / nl2)

    s = p >= (npix - ncap)
    if np.any(s):
        ps = npix - p[s]
        iring = (1 + np.floor(np.sqrt(2.0 * ps - 1.0)).astype(np.int64)) // 2
        while True:
            too_hi = 2 * iring * (iring - 1) >= ps
            too_lo = 2 * iring * (iring + 1) < ps
            if not (np.any(too_hi) or np.any(too_lo)):
                break
            iring[too_hi] -= 1
            iring[too_lo] += 1
        iphi = 4 * iring + 1 - (ps - 2 * iring * (iring - 1))
        z[s] = -1.0 + (iring * iring) * fact2
        phi[s] = (iphi - 0.5) * (0.5 * np.pi / iring)

    lon = np.mod(np.rad2deg(phi), 360.0)
    lat = np.rad2deg(np.arcsin(np.clip(z, -1.0, 1.0)))
    return lon, lat


def pix2vec_ring(nside, ipix=None):
    lon, lat = pix2ang_ring(nside, ipix)
    return dir2vec(lon, lat)


# HEALPix NESTED <-> RING conversion using exact base-pixel geometry
_JRLL = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4], dtype=np.int64)
_JPLL = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7], dtype=np.int64)

_UTAB = np.zeros(256, dtype=np.int64)
_CTAB = np.zeros(256, dtype=np.int64)
for _i in range(256):
    _CTAB[_i] = (
        ((_i & 0x01) << 0) | ((_i & 0x02) << 1) | ((_i & 0x04) << 2) |
        ((_i & 0x08) << 3) | ((_i & 0x10) << 4) | ((_i & 0x20) << 5) |
        ((_i & 0x40) << 6) | ((_i & 0x80) << 7)
    )
    _UTAB[_i] = (
        ((_i & 0x01) >> 0) | ((_i & 0x04) >> 1) | ((_i & 0x10) >> 2) |
        ((_i & 0x40) >> 3) | ((_i & 0x02) << 3) | ((_i & 0x08) << 2) |
        ((_i & 0x20) << 1) | ((_i & 0x80) << 0)
    )


def _xyf2ring(nside, ix, iy, face):
    nl4 = 4 * nside
    ncap = 2 * nside * (nside - 1)
    npix = 12 * nside * nside
    jr = (_JRLL[face] * nside) - ix - iy - 1
    out = np.empty_like(jr)

    north = jr < nside
    if np.any(north):
        jrn = jr[north]
        nr = jrn
        n_before = 2 * jrn * (jrn - 1)
        kshift = np.zeros_like(jrn)
        jp = (_JPLL[face[north]] * nr + ix[north] - iy[north] + 1 + kshift) // 2
        jp = np.where(jp > nl4, jp - nl4, jp)
        jp = np.where(jp < 1, jp + nl4, jp)
        out[north] = n_before + jp - 1

    south = jr > 3 * nside
    if np.any(south):
        jrs = jr[south]
        nr = nl4 - jrs
        n_before = npix - 2 * (nr + 1) * nr
        kshift = np.zeros_like(jrs)
        jp = (_JPLL[face[south]] * nr + ix[south] - iy[south] + 1 + kshift) // 2
        jp = np.where(jp > nl4, jp - nl4, jp)
        jp = np.where(jp < 1, jp + nl4, jp)
        out[south] = n_before + jp - 1

    eq = (~north) & (~south)
    if np.any(eq):
        jre = jr[eq]
        nr = nside
        n_before = ncap + (jre - nside) * nl4
        kshift = (jre - nside) & 1
        jp = (_JPLL[face[eq]] * nr + ix[eq] - iy[eq] + 1 + kshift) // 2
        jp = np.where(jp > nl4, jp - nl4, jp)
        jp = np.where(jp < 1, jp + nl4, jp)
        out[eq] = n_before + jp - 1

    return out


def _spread_bits(x):
    lo = x & 0xFF
    hi = (x >> 8) & 0xFF
    return _CTAB[lo] | (_CTAB[hi] << 16)


def _compact_bits(raw):
    # Extract even bits from up to 32-bit int
    a = raw & 0x55555555
    a = (a | (a >> 1)) & 0x33333333
    a = (a | (a >> 2)) & 0x0F0F0F0F
    a = (a | (a >> 4)) & 0x00FF00FF
    a = (a | (a >> 8)) & 0x0000FFFF
    return a


def nest2ring(nside, ipix_nest):
    p = np.asarray(ipix_nest, dtype=np.int64)
    npface = nside * nside
    face = p // npface
    ipf = p % npface
    ix = _compact_bits(ipf)
    iy = _compact_bits(ipf >> 1)
    return _xyf2ring(nside, ix, iy, face)


def ring2nest(nside, ipix_ring):
    p = np.asarray(ipix_ring, dtype=np.int64)
    npix = 12 * nside * nside
    ncap = 2 * nside * (nside - 1)
    nl2 = 2 * nside
    nl4 = 4 * nside

    # Convert ring -> (ix, iy, face) using HEALPix Libsharp formulas
    face = np.empty_like(p)
    ix = np.empty_like(p)
    iy = np.empty_like(p)

    n = p < ncap
    if np.any(n):
        pn = p[n] + 1
        iring = (1 + np.floor(np.sqrt(2.0 * pn - 1.0)).astype(np.int64)) // 2
        while True:
            hi = 2 * iring * (iring - 1) >= pn
            lo = 2 * iring * (iring + 1) < pn
            if not (np.any(hi) or np.any(lo)):
                break
            iring[hi] -= 1
            iring[lo] += 1
        iphi = pn - 2 * iring * (iring - 1)
        tmp = (iphi - 1) // iring
        face[n] = tmp
        jm = iring
        jp = (iphi - 1) % jm
        ix[n] = nside - jm + jp
        iy[n] = nside - 1 - jp

    e = (p >= ncap) & (p < npix - ncap)

    s = p >= (npix - ncap)
    if np.any(s):
        ps = npix - p[s]
        iring = (1 + np.floor(np.sqrt(2.0 * ps - 1.0)).astype(np.int64)) // 2
        while True:
            hi = 2 * iring * (iring - 1) >= ps
            lo = 2 * iring * (iring + 1) < ps
            if not (np.any(hi) or np.any(lo)):
                break
            iring[hi] -= 1
            iring[lo] += 1
        iphi = 4 * iring + 1 - (ps - 2 * iring * (iring - 1))
        jm = iring
        tmp = (iphi - 1) // jm
        face[s] = 8 + tmp
        jp = (iphi - 1) % jm
        ix[s] = jp
        iy[s] = jm - 1 - jp

    # Equatorial exact inverse of _xyf2ring
    if np.any(e):
        ip = p[e] - ncap
        iring = ip // nl4 + nside  # jr in [nside, 3*nside]
        iphi = ip % nl4  # in [0, nl4-1]
        ire = iring - nside  # 0..2*nside
        ksh = (iring - nside) & 1
        s2 = 2 * iphi + 1 - ksh  # 0..8*nside-1
        f_out = np.empty_like(ip)
        ix_out = np.empty_like(ip)
        iy_out = np.empty_like(ip)
        found = np.zeros(ip.shape, dtype=bool)
        for f in range(12):
            ss = (_JRLL[f] - 1) * nside - 1 - ire
            dd = ((s2 - _JPLL[f] * nside + 4 * nside) % (8 * nside)) - 4 * nside
            ixf = (ss + dd) // 2
            iyf = (ss - dd) // 2
            ok = (~found) & (ixf >= 0) & (ixf < nside) & (iyf >= 0) & (iyf < nside) & (((ss + dd) & 1) == 0)
            if np.any(ok):
                f_out[ok] = f
                ix_out[ok] = ixf[ok]
                iy_out[ok] = iyf[ok]
                found[ok] = True
        assert np.all(found), 'ring2nest equatorial inverse failed'
        face[e] = f_out
        ix[e] = ix_out
        iy[e] = iy_out

    return face * (nside * nside) + _spread_bits(ix) + (_spread_bits(iy) << 1)


def read_healpix_fits(path, field_index=0):
    """Pure-Python reader for HEALPix FITS BINTABLE (returns map, nside, ordering, field_name)."""
    with open(path, 'rb') as f:
        # Skip primary HDU
        while True:
            hdr = f.read(2880)
            cards = [hdr[i:i+80].decode('ascii', errors='replace') for i in range(0, 2880, 80)]
            if any(c.startswith('END') and c[3:4] in (' ', '') for c in cards):
                break
        # Read extension header
        ext_cards = []
        while True:
            hdr = f.read(2880)
            cards = [hdr[i:i+80].decode('ascii', errors='replace') for i in range(0, 2880, 80)]
            ext_cards.extend(cards)
            if any(c.startswith('END') and c[3:4] in (' ', '') for c in cards):
                break
        meta = {}
        for c in ext_cards:
            if '=' in c[:10]:
                k = c[:8].strip()
                v = c[10:].split('/')[0].strip().strip("'").strip()
                meta[k] = v
        naxis1 = int(meta['NAXIS1'])
        naxis2 = int(meta['NAXIS2'])
        tfields = int(meta['TFIELDS'])
        nside = int(meta['NSIDE'])
        ordering = meta.get('ORDERING', 'RING').upper()
        # Parse field formats and offsets
        offsets = []
        cur = 0
        types = []
        names = []
        counts = []
        fmt_map = {'E': ('>f4', 4), 'D': ('>f8', 8), 'J': ('>i4', 4), 'I': ('>i2', 2), 'K': ('>i8', 8), 'B': ('u1', 1)}
        for i in range(1, tfields + 1):
            tform = meta[f'TFORM{i}']
            m = re.match(r'(\d*)([A-Z])', tform)
            cnt = int(m.group(1)) if m.group(1) else 1
            code = m.group(2)
            dt, sz = fmt_map[code]
            offsets.append(cur)
            types.append(dt)
            counts.append(cnt)
            names.append(meta.get(f'TTYPE{i}', f'COL{i}'))
            cur += cnt * sz
        assert cur == naxis1, f'Row size mismatch: {cur} != {naxis1}'
        raw = f.read(naxis1 * naxis2)
    # Build structured dtype
    if isinstance(field_index, str):
        idx = [n.upper() for n in names].index(field_index.upper())
    else:
        idx = field_index
    dt = np.dtype({'names': ['val'], 'formats': [np.dtype((types[idx], (counts[idx],))) if counts[idx] > 1 else np.dtype(types[idx])],
                   'offsets': [offsets[idx]], 'itemsize': naxis1})
    arr = np.frombuffer(raw, dtype=dt, count=naxis2)['val'].astype(np.float64).ravel()
    assert len(arr) == 12 * nside * nside, f'Got {len(arr)} != {12*nside*nside}'
    return arr, nside, ordering, names[idx]


def ud_grade_ring(m, nside_out):
    """Exact area-averaged downgrade (or nearest-neighbor upgrade) of RING map via NESTED ordering."""
    npix_in = len(m)
    nside_in = int(round(np.sqrt(npix_in / 12)))
    assert 12 * nside_in * nside_in == npix_in
    if nside_in == nside_out:
        return m.copy()
    p_nest = ring2nest(nside_in, np.arange(npix_in))
    m_nest = np.empty_like(m, dtype=np.float64)
    m_nest[p_nest] = m
    if nside_in > nside_out:
        fac = (nside_in // nside_out) ** 2
        m_out_nest = np.nanmean(m_nest.reshape(-1, fac), axis=1)
    else:
        fac = (nside_out // nside_in) ** 2
        m_out_nest = np.repeat(m_nest, fac)
    p_ring = nest2ring(nside_out, np.arange(12 * nside_out * nside_out))
    m_out = np.empty_like(m_out_nest)
    m_out[p_ring] = m_out_nest
    return m_out


def real_ylm(l, m, vec):
    """Real orthonormal-style angular basis (unnormalized dipole = x, y, z; l=2,3 standard real harmonics)."""
    x, y, z = vec[:, 0], vec[:, 1], vec[:, 2]
    if l == 0:
        return np.ones_like(z)
    if l == 1:
        return [x, y, z][m]
    if l == 2:
        return [
            0.5 * (3 * z * z - 1),
            np.sqrt(3) * x * z,
            np.sqrt(3) * y * z,
            0.5 * np.sqrt(3) * (x * x - y * y),
            np.sqrt(3) * x * y,
        ][m]
    if l == 3:
        r2 = x * x + y * y
        return [
            0.5 * z * (5 * z * z - 3),
            x * (5 * z * z - 1),
            y * (5 * z * z - 1),
            z * (x * x - y * y),
            2 * x * y * z,
            x * (x * x - 3 * y * y),
            y * (3 * x * x - y * y),
        ][m]
    raise ValueError(f'Unsupported l={l}')


def fit_dipole_lstsq(density_map, mask, weights=None, templates=None, lmax=1):
    """
    Fit N(n_p) = N0 + D . n_p + [l=2,3] + sum_k alpha_k T_k(n_p) on unmasked pixels.
    Returns dict with N0, D_vec (normalized by N0), D_amp, D_lon, D_lat,
    cov_D, cond, chi2_dof, coeffs, cov_coeffs.
    """
    good = (mask > 0) & np.isfinite(density_map)
    if weights is not None:
        good &= np.isfinite(weights) & (weights > 0)
    npix = len(density_map)
    nside = int(round(np.sqrt(npix / 12)))
    vec = pix2vec_ring(nside)[good]
    y = density_map[good].astype(np.float64)
    w = np.ones_like(y) if weights is None else weights[good].astype(np.float64)

    cols = [np.ones(len(y)), vec[:, 0], vec[:, 1], vec[:, 2]]
    names = ['N0', 'Dx', 'Dy', 'Dz']
    if lmax >= 2:
        for m in range(5):
            cols.append(real_ylm(2, m, vec))
            names.append(f'Q{m}')
    if lmax >= 3:
        for m in range(7):
            cols.append(real_ylm(3, m, vec))
            names.append(f'O{m}')
    if templates is not None:
        for tname, tmap in templates.items():
            tval = tmap[good].astype(np.float64)
            cols.append(tval)
            names.append(tname)

    X = np.column_stack(cols)
    sw = np.sqrt(w)
    Xw = X * sw[:, None]
    yw = y * sw

    # Condition number of design matrix
    cond = float(np.linalg.cond(Xw))
    xtx = Xw.T @ Xw
    xty = Xw.T @ yw
    theta = np.linalg.solve(xtx, xty)
    resid = y - X @ theta
    dof = len(y) - len(theta)
    s2 = float(np.sum(w * resid * resid) / dof)
    cov = s2 * np.linalg.inv(xtx)
    chi2_red_poisson = float(np.sum(resid * resid / np.maximum(X @ theta, 1e-6)) / dof)

    N0 = float(theta[0])
    dvec_raw = theta[1:4]
    D_vec = dvec_raw / N0
    D_amp = float(np.linalg.norm(D_vec))
    D_lon, D_lat = vec2dir(D_vec)
    # Propagate covariance of D = d/N0 via Jacobian
    J = np.zeros((3, 4))
    J[:, 0] = -dvec_raw / (N0 * N0)
    J[:, 1:4] = np.eye(3) / N0
    cov_D = J @ cov[:4, :4] @ J.T
    u_d = D_vec / max(D_amp, 1e-30)
    sigma_D_amp = float(np.sqrt(max(u_d @ cov_D @ u_d, 0.0)))

    return {
        'names': names,
        'theta': theta,
        'cov': cov,
        'N0': N0,
        'D_vec': D_vec,
        'D_amp': D_amp,
        'sigma_D_amp': sigma_D_amp,
        'D_lon': float(D_lon),
        'D_lat': float(D_lat),
        'cov_D': cov_D,
        'cond': cond,
        'dof': dof,
        'resid_var': s2,
        'chi2_dof_poisson': chi2_red_poisson,
        'npix_good': int(np.sum(good)),
    }


def self_test():
    # 1. Coordinate round-trip & CMB dipole check
    ra, dec = galactic_to_equatorial(CMB_LON_DEG, CMB_LAT_DEG)
    l2, b2 = equatorial_to_galactic(ra, dec)
    assert abs((l2 - CMB_LON_DEG + 180) % 360 - 180) < 1e-9 and abs(b2 - CMB_LAT_DEG) < 1e-9
    # LMC check: RA=80.894, Dec=-69.756 -> l=280.465, b=-32.889
    lmc_l, lmc_b = equatorial_to_galactic(80.894, -69.756)
    assert abs(lmc_l - 280.465) < 0.05 and abs(lmc_b - (-32.889)) < 0.05
    # Ecliptic North Pole: RA=270, Dec=66.5607 -> elat=90
    _, el = equatorial_to_ecliptic(270.0, 66.5607089)
    assert abs(el - 90.0) < 1e-4

    # 2. HEALPix RING <-> NESTED exact bijection for nside=1, 2, 4, 8, 16
    for ns in (1, 2, 4, 8, 16):
        p = np.arange(12 * ns * ns)
        pn = ring2nest(ns, p)
        assert len(np.unique(pn)) == 12 * ns * ns, f'ring2nest not bijective at nside={ns}'
        p2 = nest2ring(ns, pn)
        assert np.array_equal(p, p2), f'nest2ring(ring2nest) mismatch at nside={ns}'
        lon, lat = pix2ang_ring(ns, p)
        p3 = ang2pix_ring(ns, lon, lat)
        assert np.array_equal(p, p3), f'ang2pix(pix2ang) mismatch at nside={ns}'

    # 3. Synthetic dipole recovery test (full sky + |b|>30 cut)
    ns = 32
    lon, lat = pix2ang_ring(ns)
    v = pix2vec_ring(ns)
    D_true = 0.0155 * dir2vec(CMB_LON_DEG, CMB_LAT_DEG)
    T_star = np.exp(-np.abs(lat) / 25.0)
    m = 30.0 * (1.0 + v @ D_true) + 4.0 * T_star
    mask = (np.abs(lat) > 30.0).astype(np.float64)
    res_raw = fit_dipole_lstsq(m, mask)
    assert res_raw['D_amp'] != 0.0155  # biased by star template!
    res_clean = fit_dipole_lstsq(m, mask, templates={'star': T_star})
    assert np.linalg.norm(res_clean['D_vec'] - D_true) < 1e-10, res_clean['D_vec'] - D_true
    assert abs(res_clean['theta'][-1] - 4.0) < 1e-10, res_clean['theta'][-1]

    print('healpix_utils self_test PASSED!')


if __name__ == '__main__':
    self_test()
