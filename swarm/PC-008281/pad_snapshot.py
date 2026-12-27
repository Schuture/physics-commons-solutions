#!/usr/bin/env python3
"""
pad_snapshot.py — Exact spectral zero-padding of a rot_dns binary snapshot from N_in^3 to N_out^3.
Preserves exact physical velocity field, divergence-free constraint, and Hermitian symmetry.
"""
import sys
import struct
import numpy as np


def pad_snap(in_path, out_path, N_out):
    with open(in_path, "rb") as f:
        N_in, kmax_in = struct.unpack("2i", f.read(8))
        Omega, = struct.unpack("d", f.read(8))
        raw = np.frombuffer(f.read(), dtype=np.float64)

    nzc_in = N_in // 2 + 1
    kvec_in = [i if i <= N_in // 2 else i - N_in for i in range(N_in)]
    kmax_in2 = kmax_in * kmax_in

    # Read active modes into dict keyed by (kx, ky, kz)
    modes = {}
    pos = 0
    for ix in range(N_in):
        kx = kvec_in[ix]
        for iy in range(N_in):
            ky = kvec_in[iy]
            for iz in range(nzc_in):
                k2 = kx * kx + ky * ky + iz * iz
                if 0 < k2 <= kmax_in2:
                    modes[(kx, ky, iz)] = raw[pos:pos + 6].copy()
                    pos += 6
    assert pos == len(raw), f"Read {pos} doubles, expected {len(raw)}"

    kmax_out = (N_out - 1) // 3
    kmax_out2 = kmax_out * kmax_out
    nzc_out = N_out // 2 + 1
    kvec_out = [i if i <= N_out // 2 else i - N_out for i in range(N_out)]

    zeros = np.zeros(6, dtype=np.float64)
    out_chunks = []
    n_copied = 0
    for ix in range(N_out):
        kx = kvec_out[ix]
        for iy in range(N_out):
            ky = kvec_out[iy]
            for iz in range(nzc_out):
                k2 = kx * kx + ky * ky + iz * iz
                if 0 < k2 <= kmax_out2:
                    val = modes.get((kx, ky, iz), None)
                    if val is not None:
                        out_chunks.append(val)
                        n_copied += 1
                    else:
                        out_chunks.append(zeros)
    out_arr = np.concatenate(out_chunks)
    with open(out_path, "wb") as f:
        f.write(struct.pack("2i", N_out, kmax_out))
        f.write(struct.pack("d", Omega))
        f.write(out_arr.tobytes())
    print(f"Padded {in_path} (N={N_in}, kmax={kmax_in}) -> {out_path} (N={N_out}, kmax={kmax_out}): copied {n_copied} active modes.")


if __name__ == "__main__":
    pad_snap(sys.argv[1], sys.argv[2], int(sys.argv[3]))
