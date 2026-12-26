#!/usr/bin/env python3
"""
resample_bin.py - Resample a dynamo.c binary checkpoint (L1, M1, Nr1) onto any
target spectral resolution (L2, M2, Nr2) using exact Chebyshev polynomial interpolation
in radius (via DCT / Vandermonde on Chebyshev Gauss-Lobatto nodes).
"""
import struct, sys
import numpy as np


def cheb_interp_matrix(Nr_in, Nr_out):
    """Exact spectral interpolation matrix from x_in (GL) to x_out (GL) on [-1,1]."""
    x_in = np.cos(np.pi * np.arange(Nr_in) / (Nr_in - 1))
    x_out = np.cos(np.pi * np.arange(Nr_out) / (Nr_out - 1))
    # Barycentric Chebyshev interpolation weights
    w = np.ones(Nr_in)
    w[0] = 0.5; w[-1] = 0.5
    w *= (-1.0) ** np.arange(Nr_in)
    M = np.zeros((Nr_out, Nr_in))
    for i, xo in enumerate(x_out):
        diff = xo - x_in
        hit = np.where(np.abs(diff) < 1e-14)[0]
        if len(hit) > 0:
            M[i, hit[0]] = 1.0
        else:
            t = w / diff
            M[i, :] = t / np.sum(t)
    return M


def resample_checkpoint(in_path, out_path, L_out, M_out, Nr_out, add_T_noise=0.0, add_B_noise=0.0, seed=7):
    with open(in_path, "rb") as f:
        L1, M1, Nr1, nlm1, step = struct.unpack("<5i", f.read(20))
        t_val, eta = struct.unpack("<2d", f.read(16))
        data = np.frombuffer(f.read(), dtype=np.complex128)
    nfields = len(data) // (nlm1 * Nr1)
    assert nfields in (6, 7) and len(data) == nfields * nlm1 * Nr1
    fields = data.reshape(nfields, nlm1, Nr1)

    ms1 = np.zeros(M1 + 1, dtype=int)
    off = 0
    for m in range(M1 + 1):
        ms1[m] = off; off += L1 - m + 1
    ms2 = np.zeros(M_out + 1, dtype=int)
    off = 0
    for m in range(M_out + 1):
        ms2[m] = off; off += L_out - m + 1
    nlm2 = off

    Mat = cheb_interp_matrix(Nr1, Nr_out)
    out = np.zeros((nfields, nlm2, Nr_out), dtype=np.complex128)
    for m in range(min(M1, M_out) + 1):
        for l in range(m, min(L1, L_out) + 1):
            k1 = ms1[m] + (l - m)
            k2 = ms2[m] + (l - m)
            out[:, k2, :] = fields[:, k1, :] @ Mat.T

    if add_T_noise > 0 or add_B_noise > 0:
        rng = np.random.default_rng(seed)
        xf = 0.5 * (1.0 + np.cos(np.pi * np.arange(Nr_out) / (Nr_out - 1)))
        env = np.sin(np.pi * xf)
        for m in range(1, min(M_out, 8) + 1):
            for l in range(m, min(L_out, 9) + 1):
                k2 = ms2[m] + (l - m)
                if add_T_noise > 0:
                    out[5, k2, :] += (rng.uniform(-0.5, 0.5) + 1j * rng.uniform(-0.5, 0.5)) * (add_T_noise / np.sqrt(l)) * env
                if add_B_noise > 0:
                    out[3, k2, :] += (rng.uniform(-0.5, 0.5) + 1j * rng.uniform(-0.5, 0.5)) * (add_B_noise / np.sqrt(l)) * (0.4 + 0.6 * env)

    with open(out_path, "wb") as f:
        f.write(struct.pack("<5i", L_out, M_out, Nr_out, nlm2, 0))
        f.write(struct.pack("<2d", 0.0, eta))
        f.write(out.astype(np.complex128).tobytes())
    print(f"Resampled {in_path} ({L1},{M1},{Nr1}) -> {out_path} ({L_out},{M_out},{Nr_out}), nf={nfields}, eta={eta}")


if __name__ == "__main__":
    if len(sys.argv) < 6:
        print("Usage: resample_bin.py in.bin out.bin L_out M_out Nr_out")
        sys.exit(1)
    resample_checkpoint(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
