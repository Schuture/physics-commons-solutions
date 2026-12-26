"""Independent Python construction from positions for the two zero-strain models.

This code uses all pairs (blocked by first particle), solves for the cutoff
polynomial from three boundary conditions and differentiates powers directly.
It does not use a cell list or the C++ Hessian or elastic-force files.
"""

import io
import struct
from zipfile import ZipFile
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from reproduce import ROOT


def read_coordinates(label, cid, archive=ROOT / "configurations.zip"):
    with ZipFile(archive) as z:
        data = io.BytesIO(z.read(f"{label}/c{cid}.cfg"))
    n, model, L, gamma = struct.unpack("<iidd", data.read(24))
    if gamma != 0.0 or model not in [0, 1]:
        raise ValueError("expected an undeformed square periodic box")
    cfg = dict(N=n, mtype=model, L=L, gamma=gamma)
    for field in ("x", "y", "sigma", "type"):
        dtype = np.dtype("<i4" if field == "type" else "<f8")
        cfg[field] = np.frombuffer(data.read(n * dtype.itemsize), dtype=dtype)
        if len(cfg[field]) != n:
            raise ValueError("truncated coordinate file")
    if data.read(1):
        raise ValueError("trailing bytes")
    return cfg


def smooth_powers(ka):
    rc = 2.5 if ka else 1.25
    raw = {-12: 4.0, -6: -4.0} if ka else {-12: 1.0}

    def at_cut(p):
        return np.array([rc**p, p * rc ** (p - 1), p * (p - 1) * rc ** (p - 2)])

    target = -sum(a * at_cut(p) for p, a in raw.items())
    mat = np.column_stack([at_cut(p) for p in (0, 2, 4)])
    raw.update(zip((0, 2, 4), np.linalg.solve(mat, target)))
    err = np.max(abs(sum(a * at_cut(p) for p, a in raw.items())))
    return raw, rc, float(err)


def all_nearby_pairs(cfg, max_distance):
    x, y, L = cfg["x"], cfg["y"], cfg["L"]
    n = len(x)
    candidates = []
    for k in range(0, n, 64):
        dx = x[k : k + 64, None] - x
        dy = y[k : k + 64, None] - y
        dx -= L * np.rint(dx / L)
        dy -= L * np.rint(dy / L)
        ii, j = np.nonzero(dx * dx + dy * dy < max_distance**2)
        ii += k
        ok = ii < j
        candidates.append(np.column_stack((ii[ok], j[ok])))
    return np.concatenate(candidates).T


def reconstruct(cfg, finite_difference=False):
    n, L = cfg["N"], cfg["L"]
    ka = cfg["mtype"] == 1
    coeff, cut, cut_err = smooth_powers(ka)
    radii = cfg["sigma"]
    i, j = all_nearby_pairs(cfg, cut * max(radii) + 0.005)
    q = np.column_stack([cfg["x"], cfg["y"]])
    d = q[i] - q[j]
    d -= L * np.rint(d / L)
    if ka:
        t = cfg["type"][i] + cfg["type"][j]
        sigma = np.array([1.0, 0.8, 0.88])[t]
        eps = np.array([1.0, 1.5, 0.5])[t]
    else:
        sigma = 0.5 * (radii[i] + radii[j]) * (1 - 0.2 * np.abs(radii[i] - radii[j]))
        eps = np.ones(len(i))

    def pair_data(z):
        r = np.linalg.norm(z, axis=1)
        x = r / sigma
        mask = eps * (x < cut)
        val = mask * sum(a * x**p for p, a in coeff.items())
        slope = mask * sum(a * p * x ** (p - 1) for p, a in coeff.items()) / sigma
        curve = mask * sum(a * p * (p - 1) * x ** (p - 2) for p, a in coeff.items()) / sigma**2
        return val, slope, curve, r

    # The incidence matrix maps coordinates to relative displacements.
    t = np.arange(len(i))
    inc = sparse.csr_matrix(
        (np.repeat([1.0, -1.0], len(t)), (np.tile(t, 2), np.r_[i, j])), shape=(len(t), n)
    )
    val, vr, vrr, r = pair_data(d)
    u = d / r[:, None]
    grad = inc.T @ (vr[:, None] * u)

    def blocks(a, b):
        return (vrr - vr / r) * u[:, a] * u[:, b] + (vr / r if a == b else 0.0)

    hxx, hxy, hyy = blocks(0, 0), blocks(0, 1), blocks(1, 1)

    def assemble(diag):
        return inc.T @ sparse.diags(diag) @ inc

    xx, xy, yy = map(assemble, (hxx, hxy, hyy))
    order = np.arange(2 * n).reshape(2, n).T.ravel()
    H = sparse.bmat([[xx, xy], [xy, yy]], format="csr")[order, :][:, order].tocsr()
    Xi = (inc.T @ (np.column_stack([hxx, hxy]) * d[:, 1, None])).ravel()
    XiP = (inc.T @ (0.5 * vrr[:, None] * d)).ravel()
    ga = (hxx * d[:, 1] ** 2).sum() / L**2
    kaff = ((vrr * r - vr) * r).sum() / (4.0 * L**2)
    # Pin the last particle here (the production analysis pins the first).
    responses = spsolve(H[:-2, :-2].tocsc(), np.column_stack((Xi, XiP))[:-2])
    G = ga - Xi[:-2] @ responses[:, 0] / L**2
    K = kaff - XiP[:-2] @ responses[:, 1] / L**2
    info = dict(
        u_per_N=val.sum() / n,
        P=-(vr * r).sum() / (2.0 * L**2),
        sxy=(vr * u[:, 0] * d[:, 1]).sum() / L**2,
        fmax=abs(grad).max(),
        G_aff=ga,
        K_aff=kaff,
        G=G,
        K=K,
        cutoff_error=cut_err,
    )
    if finite_difference:
        # Centered differences of Cartesian gradients in a physical frame.
        def gradient(z):
            _, v, _, r_z = pair_data(z)
            return (inc.T @ ((v / r_z)[:, None] * z)).ravel()

        step = 1e-6
        v = np.random.default_rng(2041).standard_normal(q.shape)

        def derivative(path):
            return (gradient(path(step)) - gradient(path(-step))) / (2 * step)

        def rel(delta, analytic):
            return np.linalg.norm(delta - analytic) / np.linalg.norm(analytic)

        info["H_fd_rel"] = rel(derivative(lambda t: d + t * (inc @ v)), H @ v.ravel())
        shear = np.column_stack((d[:, 1], np.zeros(len(d))))
        info["Xi_fd_rel"] = rel(derivative(lambda t: d + t * shear), Xi)
        info["XiP_fd_rel"] = rel(derivative(lambda t: d * np.sqrt(1.0 + t)), XiP)
    return H, Xi, XiP, info
