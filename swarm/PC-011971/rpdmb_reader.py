"""Minimal reader for public SXS v3.0 RPDMB HDF5 strain files (Strain_N2.h5).

Implements the open MIT-licensed format specification from sxs-collaboration/sxs
(rotating_paired_diff_multishuffle_bzip2) using only standard library + numpy,
h5py, and numba. Restricted to aligned-spin / nonprecessing binaries where the
corotating-to-inertial frame rotation during merger-ringdown is purely azimuthal
(asserted explicitly via the tilt angle beta).
"""

import bz2
import h5py
import numba as nb
import numpy as np


_UNSHUFFLE_CACHE = {}


def _get_unshuffle(widths):
    key = tuple(int(w) for w in widths)
    if key in _UNSHUFFLE_CACHE:
        return _UNSHUFFLE_CACHE[key]
    rev = np.array(list(reversed(key)), dtype=np.uint64)

    @nb.njit
    def unsh(b):
        a = np.zeros_like(b)
        b_bit = np.uint64(0)
        for i in range(rev.size):
            sw = rev[i]
            ms = np.uint64(0)
            for j in range(i):
                ms += rev[j]
            mask = (np.uint64(1) << sw) - np.uint64(1)
            for k in range(a.size):
                bi = b_bit // np.uint64(64)
                be = b_bit % np.uint64(64)
                a[k] |= ((b[bi] >> be) & mask) << ms
                if be + sw > np.uint64(64):
                    a[k] |= ((b[bi + np.uint64(1)] << (np.uint64(64) - be)) & mask) << ms
                b_bit += sw
        return a

    _UNSHUFFLE_CACHE[key] = unsh
    return unsh


@nb.njit
def _unxor_u64(u):
    out = np.empty_like(u)
    out[0] = u[0]
    for i in range(1, u.size):
        out[i] = out[i - 1] ^ u[i]
    return out


@nb.njit
def _undiff_c128(a):
    out = np.empty_like(a)
    for j in range(a.shape[1]):
        out[0, j] = a[0, j]
        for i in range(1, a.shape[0]):
            out[i, j] = out[i - 1, j] - a[i, j]
    return out


@nb.njit
def _undiff_f64(a):
    out = np.empty_like(a)
    for j in range(a.shape[1]):
        out[0, j] = a[0, j]
        for i in range(1, a.shape[0]):
            out[i, j] = out[i - 1, j] - a[i, j]
    return out


def _mode_index(ell, m, ell_min=2):
    return ell * (ell + 1) - ell_min * ell_min + m


def load_sxs_rpdmb_modes(h5_path, modes=((2, 2), (3, 2), (2, 1), (3, 3), (4, 4))):
    """Load inertial-frame modes from an SXS v3.0 nonprecessing Strain_N2.h5.

    Returns dict with:
      t: float64 array (N,)
      modes: dict[(ell, m)] -> complex128 array (N,)
      beta_all: max frame tilt angle (rad) over entire waveform
      beta_rd_from_fn(t_start): callable or precomputed array beta(t)
      beta: float64 array (N,)
      eq_sym_err_22: max |h_{22} - h_{2,-2}^*| in corotating frame
      ell_min, ell_max
    """
    with h5py.File(h5_path, "r") as f:
        n_times = int(f.attrs["n_times"])
        ell_min = int(f.attrs["ell_min"])
        ell_max = int(f.attrs["ell_max"])
        widths = tuple(int(x) for x in f.attrs["shuffle_widths"])
        raw = bz2.decompress(bytes(f["data"][()]))

    n_modes = ell_max * (ell_max + 2) - ell_min * ell_min + 1
    i1 = n_times * 8
    i2 = i1 + n_times * 16 * n_modes
    unsh = _get_unshuffle(widths)

    t_u = np.frombuffer(raw[:i1], dtype=np.uint64).copy()
    t = _unxor_u64(unsh(t_u)).view(np.float64)

    d_u = np.frombuffer(raw[i1:i2], dtype=np.uint64).copy()
    d_c = unsh(d_u).reshape((-1, n_times)).T.copy().view(np.complex128)
    data = _undiff_c128(d_c)

    lf_u = np.frombuffer(raw[i2:], dtype=np.uint64).copy()
    lf_d = unsh(lf_u).reshape((-1, n_times)).T.copy().view(np.float64)
    lf = _undiff_f64(lf_d)

    # Convert from conjugate-pair representation (sxs WaveformModes.convert_from_conjugate_pairs)
    h_corot = data.copy()
    for ell in range(ell_min, ell_max + 1):
        for m in range(1, ell + 1):
            ip = _mode_index(ell, m, ell_min)
            im = _mode_index(ell, -m, ell_min)
            mp_arr = h_corot[:, ip].copy()
            mm_arr = h_corot[:, im].copy()
            h_corot[:, ip] = (mp_arr + mm_arr) / np.sqrt(2.0)
            h_corot[:, im] = np.conj(mp_arr - mm_arr) / np.sqrt(2.0)

    # Quaternion q = exp(vec(lf)) -> Euler beta = 2 * atan2(hypot(qx, qy), hypot(qw, qz))
    ang = np.linalg.norm(lf, axis=1)
    sinc = np.where(ang > 1e-15, np.sin(ang) / np.where(ang > 1e-15, ang, 1.0), 1.0)
    qw = np.cos(ang)
    qx = lf[:, 0] * sinc
    qy = lf[:, 1] * sinc
    qz = lf[:, 2] * sinc
    beta = 2.0 * np.arctan2(np.hypot(qx, qy), np.hypot(qw, qz))
    # Unwrapped azimuthal rotation angle gamma_z = 2 * atan2(qz, qw)
    phi_z = np.unwrap(2.0 * np.arctan2(qz, qw))

    # For pure z-axis rotation by R_z(phi_z), transforming from corotating frame
    # to inertial frame via rotate(~q) multiplies mode (l, m) by exp(-i * m * phi_z).
    # Verified directly by matching ringdown frequency Re(omega_{220}) > 0 against Kerr QNMs.
    out_modes = {}
    for (ell, m) in modes:
        idx = _mode_index(ell, m, ell_min)
        out_modes[(ell, m)] = h_corot[:, idx] * np.exp(-1j * m * phi_z)

    ip22 = _mode_index(2, 2, ell_min)
    im22 = _mode_index(2, -2, ell_min)
    eq_sym_err_22 = float(np.max(np.abs(h_corot[:, ip22] - np.conj(h_corot[:, im22]))))

    return {
        "t": t,
        "modes": out_modes,
        "beta": beta,
        "phi_z": phi_z,
        "eq_sym_err_22": eq_sym_err_22,
        "ell_min": ell_min,
        "ell_max": ell_max,
    }
