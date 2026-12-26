"""Vectorized form of one-site BP for a regular graph with equal bond sizes.

Used for conditioned measurements, and for the additional norm-message
test in run_layer_check.py. The QR/SVD gate code is unchanged. Messages
have indices (ket, bra), as in bp_qa.GraphTNS.
"""
import numpy as np


def solve(tns, max_iter, tol, damping, site_ops, init_msgs):
    """Return the same quantities as run_bp for diagonal PSD site operators.

    For the output on leg k, apply messages on legs < k to the ket and
    messages on legs > k to the conjugate bra. Contracting these two arrays
    sums all the required indices. This contracts M directly in place of
    absorbing its two square roots separately. The ordering of sites and
    edges, simultaneous (Jacobi) update and trace normalization are unchanged.
    """
    n = tns.n
    z = len(tns.adj[0])
    d = tns.tensors[0].shape[1]
    assert all(a.shape == (2,) + (d,) * z for a in tns.tensors)
    edges = [(u, v) for u in range(n) for v in tns.adj[u]]
    idx = {e: k for k, e in enumerate(edges)}
    incoming = np.array([idx[v, u] for u, v in edges]).reshape(n, z)
    m = np.stack([init_msgs[e] for e in edges])
    m = (m + m.conj().swapaxes(-1, -2)) * 0.5
    m /= np.trace(m, axis1=-2, axis2=-1).real[:, None, None]
    a = np.stack(tns.tensors)
    bra = a.conj().reshape(n, -1, d)
    for u, op in site_ops.items():
        assert op.shape == (2,) and np.min(op) >= 0
        a[u] *= op.reshape((2,) + (1,) * z)
    ket = np.moveaxis(a, 1, -1).reshape(n, d, -1)

    for it in range(1, max_iter + 1):
        inc = m[incoming]
        # At k, prefix[k] has axis order (site, k, ..., z-1, spin, 0, ..., k-1).
        prefix = [ket]
        for k in range(z - 1):
            prefix.append((prefix[-1].swapaxes(1, 2) @ inc[:, k]).reshape(n, d, -1))
        # suffix starts with the physical leg and ends with virtual leg z-1.
        suffix = bra
        out = np.empty((n, z, d, d), dtype=m.dtype)
        for k in range(z - 1, -1, -1):
            out[:, k] = prefix[k] @ suffix
            if k:
                suffix = (inc[:, k] @ suffix.swapaxes(1, 2)).reshape(n, -1, d)
        out = out.reshape(-1, d, d)
        out = 0.5 * (out + out.conj().swapaxes(-1, -2))
        tr = np.trace(out, axis1=-2, axis2=-1).real
        if not (tr > 1.e-300).all():
            raise ArithmeticError("Degenerate outgoing message")
        out /= tr[:, None, None]
        if damping:
            out = (1 - damping) * out + damping * m
            out /= np.trace(out, axis1=-2, axis2=-1).real[:, None, None]
        diff = float(np.max(np.linalg.norm(out - m, axis=(1, 2))))
        m = out
        if diff < tol:
            break
    return dict(zip(edges, m)), it, diff
