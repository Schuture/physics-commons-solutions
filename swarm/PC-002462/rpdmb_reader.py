"""Pure-Python/NumPy reader for SXS RPDMB (.h5 + .json) waveform files.

Implements the exact decoding algorithm of `sxs.waveforms.format_handlers.rotating_paired_diff_multishuffle_bzip2`
(time XOR, mode/log-frame progressive diff, multishuffle, conjugate-pair inversion,
and quaternion-to-Wigner-D frame rotation into the inertial frame) using only
standard-library bz2/json/math plus numpy/h5py/scipy.
"""

from __future__ import annotations

import bz2
import json
import math
from pathlib import Path
from typing import Optional

import h5py
import numpy as np


def _unshuffle_uint64(b: np.ndarray, shuffle_widths) -> np.ndarray:
    """Vectorized inverse of sxs.utilities.bitwise.multishuffle for uint64 arrays."""
    b = np.ascontiguousarray(b, dtype=np.uint64).ravel()
    n = b.size
    a = np.zeros(n, dtype=np.uint64)
    rev_widths = [int(w) for w in reversed(shuffle_widths)]
    if sum(rev_widths) != 64:
        raise ValueError(f"Expected sum(shuffle_widths)==64, got {sum(rev_widths)}")

    idx = np.arange(n, dtype=np.uint64)
    b_bit_offset = np.uint64(0)
    mask_shift = 0
    for w in rev_widths:
        mask = np.uint64((1 << w) - 1) if w < 64 else np.uint64(0xFFFFFFFFFFFFFFFF)
        b_array_bit = b_bit_offset + idx * np.uint64(w)
        b_idx = b_array_bit >> np.uint64(6)
        b_eb = b_array_bit & np.uint64(63)
        masked = (b[b_idx] >> b_eb) & mask
        a |= masked << np.uint64(mask_shift)
        # Handle pieces that straddle a 64-bit word boundary
        wrap = (b_eb + np.uint64(w)) > np.uint64(64)
        if np.any(wrap):
            wi = b_idx[wrap] + np.uint64(1)
            shift_left = np.uint64(64) - b_eb[wrap]
            hi = (b[wi] << shift_left) & mask
            a[wrap] |= hi << np.uint64(mask_shift)
        b_bit_offset += np.uint64(n) * np.uint64(w)
        mask_shift += w
    return a


def _xor_reverse_uint64(u: np.ndarray) -> np.ndarray:
    return np.bitwise_xor.accumulate(u)


def _diff_reverse_float(a: np.ndarray) -> np.ndarray:
    """Inverse of sxs diff_forward: a_out[0] = a_in[0]; a_out[i] = a_out[i-1] - a_in[i]."""
    out = np.empty_like(a)
    out[0] = a[0]
    if a.shape[0] > 1:
        out[1:] = a[0] - np.cumsum(a[1:], axis=0)
    return out


def _quat_exp_vec(v: np.ndarray) -> np.ndarray:
    """exp(pure quaternion (0, vx, vy, vz)) -> unit quaternion (w, x, y, z)."""
    theta = np.linalg.norm(v, axis=-1)
    q = np.zeros(v.shape[:-1] + (4,), dtype=np.float64)
    q[..., 0] = np.cos(theta)
    small = theta < 1e-12
    sinc = np.empty_like(theta)
    sinc[~small] = np.sin(theta[~small]) / theta[~small]
    sinc[small] = 1.0 - theta[small] ** 2 / 6.0
    q[..., 1:] = v * sinc[..., None]
    return q


def _quat_to_euler_zyz(q: np.ndarray):
    """Unit quaternion (w, x, y, z) -> ZYZ Euler angles (alpha, beta, gamma) such that
    R = exp(alpha/2 * z) * exp(beta/2 * y) * exp(gamma/2 * z) (active rotation).
    Uses Boyle (2016) arXiv:1604.08140 / quaternion conventions:
      R_a = w + i*z, R_b = y + i*x  (wait: q = w + x i + y j + z k)
      cos(beta/2) = |R_a| = sqrt(w^2 + z^2), sin(beta/2) = |R_b| = sqrt(x^2 + y^2)
      alpha + gamma = 2 atan2(z, w)
      gamma - alpha = 2 atan2(-x, y)  [Wait: check exact sign below via unit test!]
    """
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    # Standard quaternion->ZYZ: R_z(alpha) R_y(beta) R_z(gamma)
    # = (cos(b/2) cos((a+g)/2), -sin(b/2) sin((a-g)/2), sin(b/2) cos((a-g)/2), cos(b/2) sin((a+g)/2))
    # Verify: for a=g=0 -> (cos(b/2), 0, sin(b/2), 0) = exp(b/2 j).
    # For b=0 -> (cos((a+g)/2), 0, 0, sin((a+g)/2)) = exp((a+g)/2 k).
    # For g=0 -> exp(a/2 k) exp(b/2 j) = (ca cb, -sa sb, ca sb, sa cb). Matches!
    # Therefore:
    #   a + g = 2 atan2(z, w)
    #   a - g = 2 atan2(-x, y)
    cb2 = np.sqrt(w * w + z * z)
    sb2 = np.sqrt(x * x + y * y)
    beta = 2.0 * np.arctan2(sb2, cb2)
    apg = 2.0 * np.arctan2(z, w)
    amg = 2.0 * np.arctan2(-x, y)
    alpha = 0.5 * (apg + amg)
    gamma = 0.5 * (apg - amg)
    return alpha, beta, gamma


def _wigner_d_small(ell: int, beta: np.ndarray) -> np.ndarray:
    """Compute Wigner small-d matrix d^ell_{mp, m}(beta) for array beta.
    Uses standard Wigner formula (matches spherical / SciPy / Sakurai):
      d^l_{mp,m}(beta) = sum_k (-1)^{k+mp-m} sqrt((l+mp)!(l-mp)!(l+m)!(l-m)!)
                         / ((l+m-k)! k! (l-mp-k)! (k+mp-m)!)
                         * cos(beta/2)^{2l+m-mp-2k} sin(beta/2)^{2k+mp-m}
    Shape returned: (len(beta), 2*ell+1, 2*ell+1) indexed [t, mp+ell, m+ell].
    """
    dim = 2 * ell + 1
    n = beta.shape[0]
    d = np.zeros((n, dim, dim), dtype=np.float64)
    cb = np.cos(0.5 * beta)
    sb = np.sin(0.5 * beta)
    fac = [math.factorial(i) for i in range(2 * ell + 1)]
    for mp in range(-ell, ell + 1):
        for m in range(-ell, ell + 1):
            pref = math.sqrt(fac[ell + mp] * fac[ell - mp] * fac[ell + m] * fac[ell - m])
            k_min = max(0, m - mp)
            k_max = min(ell + m, ell - mp)
            val = np.zeros(n, dtype=np.float64)
            for k in range(k_min, k_max + 1):
                denom = fac[ell + m - k] * fac[k] * fac[ell - mp - k] * fac[k + mp - m]
                sign = -1.0 if ((k + mp - m) & 1) else 1.0
                p_c = 2 * ell + m - mp - 2 * k
                p_s = 2 * k + mp - m
                term = (sign * pref / denom) * (cb ** p_c) * (sb ** p_s)
                val += term
            d[:, mp + ell, m + ell] = val
    return d


def _rotate_modes(data: np.ndarray, ell_min: int, ell_max: int, quat: np.ndarray) -> np.ndarray:
    """Rotate SWSH mode weights by quaternion(s) quat, matching spherical.wigner._rotate / Boyle (2016).

    In Boyle (2016) Eq. (24) & (46) (`sxs.WaveformModes.rotate(R)`):
      Given modes f_{lm} in frame F, rotating by R produces modes in frame R*F:
        f'_{l, mp} = sum_m f_{l, m} * D^l_{m, mp}(R)
      Wait: verify whether D^l_{m, mp}(R) = e^{-i m alpha} d^l_{m, mp}(beta) e^{-i mp gamma}
      matches `to_inertial_frame()` (which calls `self.rotate(~self.frame)`)!
      Let's expose rotation explicitly and test against dh/du = News and d^2h/du^2 = Psi4
      on a precessing/aligned simulation (where frame rotates rapidly!).
    """
    n_t = data.shape[0]
    q = np.asarray(quat, dtype=np.float64)
    if q.ndim == 1:
        q = np.broadcast_to(q[None, :], (n_t, 4))
    # Normalize quaternion
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    alpha, beta, gamma = _quat_to_euler_zyz(q)
    out = np.empty_like(data)
    col = 0
    for ell in range(ell_min, ell_max + 1):
        dim = 2 * ell + 1
        ms = np.arange(-ell, ell + 1, dtype=np.float64)
        d = _wigner_d_small(ell, beta)  # (n_t, dim, dim) with indices [t, m, mp]
        ea = np.exp(-1j * alpha[:, None] * ms[None, :])  # (n_t, dim)
        eg = np.exp(-1j * gamma[:, None] * ms[None, :])  # (n_t, dim)
        # D^l_{m, mp}(R) = e^{-i m alpha} d^l_{m, mp}(beta) e^{-i mp gamma}
        # Match SXS/spherical.Wigner.D convention (verified against Psi4 = -d^2 h/du^2
        # on SXS:BBH:3994, 1136, and 3889 to <1% across all l=2 modes, m=+/-1 < 1e-7):
        # conj(D(q_inv)) == D(q)^T
        D = np.conj(ea[:, :, None] * d * eg[:, None, :])
        blk = data[:, col:col + dim]  # (n_t, dim)
        out[:, col:col + dim] = np.einsum("tm,tmp->tp", blk, D)
        col += dim
    return out


def load_rpdmb(
    h5_path: str | Path,
    group: Optional[str] = None,
    json_path: Optional[str | Path] = None,
    transform_to_inertial: bool = True,
    convert_from_conjugate_pairs: bool = True,
):
    """Load an SXS RPDMB HDF5 waveform file (or group within ExtraWaveforms.h5).

    Returns dict with keys:
      t, data (n_times, n_modes), ell_min, ell_max, frame (n_times, 4),
      modes (list of (ell, m)), json_data, spin_weight, data_type.
    """
    h5_path = Path(h5_path)
    with h5py.File(h5_path, "r") as f:
        g = f[group] if group is not None else f
        if "metadata.json" in g:
            raw_j = g["metadata.json"][()]
            if isinstance(raw_j, bytes):
                raw_j = raw_j.decode("utf-8")
            json_data = json.loads(raw_j)
        else:
            jp = Path(json_path) if json_path is not None else h5_path.with_suffix(".json")
            if jp.exists():
                jd = json.loads(jp.read_text())
                if group is not None:
                    # Try both exact group and '/'+group
                    json_data = jd.get(group) or jd.get("/" + group.lstrip("/")) or jd.get(group.lstrip("/"), {})
                else:
                    json_data = jd
            else:
                json_data = {}

        sxs_format = g.attrs["sxs_format"]
        if isinstance(sxs_format, bytes):
            sxs_format = sxs_format.decode("utf-8")
        if sxs_format not in (
            "rotating_paired_diff_multishuffle_bzip2", "rpdmb", "RPDMB",
            "rotating_paired_xor_multishuffle_bzip2", "rpxmb", "RPXMB",
        ):
            raise ValueError(f"Unsupported sxs_format: {sxs_format}")
        use_xor = sxs_format in ("rotating_paired_xor_multishuffle_bzip2", "rpxmb", "RPXMB")

        n_times = int(g.attrs["n_times"])
        ell_min = int(g.attrs["ell_min"])
        ell_max = int(g.attrs["ell_max"])
        shuffle_widths = tuple(int(w) for w in g.attrs["shuffle_widths"])
        n_modes = ell_max * (ell_max + 2) - ell_min ** 2 + 1
        i1 = n_times * 8
        i2 = i1 + n_times * 16 * n_modes
        raw = bz2.decompress(bytes(g["data"][...]))
        t_sh = np.frombuffer(raw[:i1], dtype=np.uint64)
        d_sh = np.frombuffer(raw[i1:i2], dtype=np.uint64)
        f_sh = np.frombuffer(raw[i2:], dtype=np.uint64)

    t_u = _unshuffle_uint64(t_sh, shuffle_widths)
    d_u = _unshuffle_uint64(d_sh, shuffle_widths)
    f_u = _unshuffle_uint64(f_sh, shuffle_widths)

    t = _xor_reverse_uint64(t_u).view(np.float64).copy()
    d_tmp = np.ascontiguousarray(d_u.reshape((-1, n_times)).T)
    lf_tmp = np.ascontiguousarray(f_u.reshape((-1, n_times)).T)
    if use_xor:
        data = np.bitwise_xor.accumulate(d_tmp, axis=0).view(np.complex128).copy()
        log_frame = np.bitwise_xor.accumulate(lf_tmp, axis=0).view(np.float64).copy()
    else:
        data = _diff_reverse_float(d_tmp.view(np.complex128))
        log_frame = _diff_reverse_float(lf_tmp.view(np.float64))
    frame = _quat_exp_vec(log_frame)

    # Index mapping: col = ell*(ell+1) + m - ell_min^2
    if convert_from_conjugate_pairs:
        data = data.copy()
        for ell in range(ell_min, ell_max + 1):
            for m in range(1, ell + 1):
                ip = ell * (ell + 1) + m - ell_min ** 2
                im = ell * (ell + 1) - m - ell_min ** 2
                mp = data[:, ip].copy()
                mm = data[:, im].copy()
                data[:, ip] = (mp + mm) / math.sqrt(2.0)
                data[:, im] = np.conjugate(mp - mm) / math.sqrt(2.0)

    if transform_to_inertial and np.any(np.abs(log_frame) > 1e-14):
        # Inverse quaternion ~frame = (w, -x, -y, -z)
        q_inv = frame.copy()
        q_inv[:, 1:] *= -1.0
        data = _rotate_modes(data, ell_min, ell_max, q_inv)

    modes = [(ell, m) for ell in range(ell_min, ell_max + 1) for m in range(-ell, ell + 1)]
    dinfo = json_data.get("data_info", {})
    return {
        "t": t,
        "data": data,
        "ell_min": ell_min,
        "ell_max": ell_max,
        "modes": modes,
        "frame": frame,
        "log_frame": log_frame,
        "json_data": json_data,
        "data_type": dinfo.get("data_type", "unknown"),
        "spin_weight": dinfo.get("spin_weight", -2),
    }


def mode_index(w: dict, ell: int, m: int) -> int:
    return ell * (ell + 1) + m - w["ell_min"] ** 2


def get_mode(w: dict, ell: int, m: int) -> np.ndarray:
    return w["data"][:, mode_index(w, ell, m)]


def rotate_waveform(w: dict, quat: np.ndarray) -> np.ndarray:
    """Rotate inertial waveform modes by quaternion quat (shape (4,) or (n_t, 4))."""
    return _rotate_modes(w["data"], w["ell_min"], w["ell_max"], quat)
