"""Periodic neighbor shells for cells with direct vectors stored as rows."""
from collections import Counter
from itertools import product
import numpy as np


def neighbors(cell, centers, radius):
    """List the vectors to all images within radius, including images of self."""
    h = np.asarray(cell, float)
    inv = np.linalg.inv(h)
    f = np.asarray(centers, float) @ inv
    bound = np.floor(0.5 + radius * np.linalg.norm(inv, axis=0) + 1e-10).astype(int)
    shifts = np.array(list(product(*(range(-k, k+1) for k in bound)))) @ h
    for fi in f:
        df = f - fi
        base = (df - np.rint(df)) @ h
        v = (base[:, None, :] + shifts[None, :, :]).reshape(-1, 3)
        r2 = np.einsum('ij,ij->i', v, v)
        yield v[(r2 > 1e-14) & (r2 < radius*radius)]


def q_local(v):
    """Q_l from the addition theorem, averaged over ordered bond pairs."""
    if len(v) == 0:
        return 0., 0.
    u = v / np.linalg.norm(v, axis=1)[:, None]
    x = np.clip(u @ u.T, -1, 1)**2
    p4 = ((35*x - 30)*x + 3)/8
    p6 = (((231*x - 315)*x + 105)*x - 5)/16
    return np.sqrt(max(0., p4.mean())), np.sqrt(max(0., p6.mean()))


def steinhardt(cell, cent, rcut=4.8):
    rows = [(len(v), *q_local(v)) for v in neighbors(cell, cent, rcut)]
    return tuple(float(x) for x in np.mean(rows, axis=0))


def site_type(v, cutoff):
    """Classify only clean fcc/hcp common-neighbor graphs.

    Each of the 12 bonds must have 4 common neighbors. Among those 4
    the two common edges can be disjoint (421) or connected (422).
    """
    if len(v) != 12:
        return 'other'
    bonds = np.linalg.norm(v[:, None] - v[None, :], axis=2) < cutoff
    np.fill_diagonal(bonds, False)
    if not (bonds.sum(axis=1) == 4).all():
        return 'other'
    # Number of incident edges at each common neighbor within that subgraph
    adj = bonds.astype(int)
    deg = (adj @ adj) * adj
    if not (deg.sum(axis=1) == 4).all():
        return 'other'
    connected = int((deg.max(axis=1) == 2).sum())
    return {0: 'fcc', 6: 'hcp'}.get(connected, 'other')


def shell(cell, centers, factor=1.20):
    """Topology and local bond order at a volume-scaled first-shell cutoff."""
    v = np.linalg.det(cell) / len(centers)
    d = (v * np.sqrt(2.))**(1./3)
    cutoff = factor * d
    vs = list(neighbors(cell, centers, cutoff))
    c = Counter(site_type(t, cutoff) for t in vs)
    q4, q6 = np.mean([q_local(t) for t in vs], axis=0)
    return dict(cutoff_A=float(cutoff), fcc=c['fcc'], hcp=c['hcp'], other=c['other'],
                cn=float(np.mean([len(t) for t in vs])), q4=float(q4), q6=float(q6))


def log_shape_change(h0, h1):
    """Largest absolute log principal stretch with the uniform dilation removed."""
    # Cartesian row vectors transform by right multiplication by inv(H0) H1.
    e = np.log(np.linalg.svd(np.linalg.solve(h0, h1), compute_uv=False))
    return float(np.max(np.abs(e - e.mean())))


def check_ideal():
    fcc_h = np.eye(3) * np.sqrt(2.)
    fcc = np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]]) @ fcc_h / 2
    hcp_h = np.diag([1, np.sqrt(3.), np.sqrt(8./3)])
    hcp = np.array([[0, 0, 0], [.5, .5, 0], [.5, 1./6, .5], [0, 2./3, .5]]) @ hcp_h
    bcc_h = np.eye(3)
    bcc = np.array([[0, 0, 0], [.5, .5, .5]])
    # Large unimodular shear checks image bounds in an equivalent skew basis.
    transform = np.array([[1, 0, 0], [2, 1, 0], [-1, 1, 1]])
    for h, x, tag, q in [(fcc_h, fcc, 'fcc', [.190941, .574524]),
                         (hcp_h, hcp, 'hcp', [.097222, .484762]),
                         (bcc_h, bcc, 'other', None)]:
        for ref in [h, transform @ h]:
            out = shell(ref, x)
            if out[tag] != len(x):
                raise ValueError((tag, out))
            if q is not None:
                np.testing.assert_allclose([out['q4'], out['q6']], q, atol=2e-6)
        print('Ideal', tag if q is not None else 'bcc', out)
    if log_shape_change(fcc_h, 1.1*fcc_h) > 1e-12:
        raise ValueError('volume removed incorrectly')


if __name__ == '__main__':
    check_ideal()
