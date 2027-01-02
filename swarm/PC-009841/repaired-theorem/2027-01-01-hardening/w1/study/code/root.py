"""Planted regular roots and moving columns. These are finite algebra tests.

We solve for the active lengths using M and Y (no likelihood weighting).
Directions live in a real orthonormal frame of the skew matrices.
"""
from types import SimpleNamespace
import numpy as np
from scipy.linalg import expm
from jets import Jet, const, cat, vec, cvec, realify, solve

norm = np.linalg.norm


def skew_basis(m):
    items = []
    for i in range(m):
        for j in range(i+1):
            e = np.zeros((m, m), complex)
            e[i, j] = 1
            if i != j:
                items.append((e-e.T)/np.sqrt(2))
                items.append(1j*(e+e.T)/np.sqrt(2))
            else:
                items.append(1j*e)
    return np.stack(items)


def basis(a, rng):
    # Positive diagonal in reduced QR, with random orthonormal completion.
    shape = (a.shape[0], a.shape[0]-a.shape[1])
    b = rng.normal(size=shape) + 1j*rng.normal(size=shape)
    q, r = np.linalg.qr(np.hstack([a, b]))
    signs = np.sign(np.diag(r).real)
    return q * signs


def place(U, ref, A, direct=False):
    """Return H and the value and differential of the field equation."""
    m = ref.m
    Hv = realify(U)
    HT = (Hv * ref.sectors) @ Hv.T
    if direct:
        R = ref.t * np.exp(-ref.t * np.abs(A)**2)
        inv = ref.click/(1-R)
    else:
        R = ref.t*(-ref.t*(A.re*A.re+A.im*A.im)).exp()
        inv = (1-R).power(-1) * ref.click
    M = inv*A
    B = M-ref.c*A
    gain = 2*ref.t*R*inv*inv
    x, y = (A.real, A.imag) if direct else (A.re, A.im)
    ab = -gain*x*y * np.eye(m)
    aa = (inv-ref.c-gain*x*x)*np.eye(m)
    bb = (inv-ref.c-gain*y*y)*np.eye(m)
    D = np.block([[aa, ab], [ab, bb]]) if direct else cat(
        [cat([aa, ab], 1), cat([ab, bb], 1)], 0)
    return SimpleNamespace(A=A, M=M, B=B, H=HT, D=D, J=np.eye(2*m)-HT@D,
                           F=vec(A) - HT@vec(B))


def branch(U, ref):
    """Finite re-solve for finite differences only."""
    A = ref.A.copy()
    for _ in range(8):
        h = place(U, ref, A, True)
        if norm(h.F) < 1e-13:
            return A
        A -= cvec(np.linalg.solve(h.J, h.F))
    raise ArithmeticError("local branch failed")


def frame(U, ref, A):
    M = A*ref.click/(1-ref.t*np.exp(-ref.t*abs(A)**2))
    P = U[:, ref.k:] @ U[:, ref.k:].conj().T
    Z = P @ M
    q, r = np.linalg.qr(np.hstack([A, M, Z]))
    e = q * np.sign(r.diagonal().real)
    return np.hstack([Z/np.sqrt(ref.m), (~ref.click)*A/np.sqrt(ref.m), e])


def bundle(U, ref):
    """Independently solve the implicit system in the square-free algebra.
    Derivatives of the field equation are taken in all skew directions,
    and those of the Gram-Schmidt procedure by the product rule.
    """
    A = const(ref.A, U.n)
    for d in range(1, U.n.bit_length()):
        h = place(U, ref, A)
        idx = [i for i in range(U.n) if i.bit_count() == d]
        step = -np.linalg.inv(h.J.a[0]) @ h.F.a[idx]
        A.a[idx] += step[:, :ref.m] + 1j*step[:, ref.m:]
    h = place(U, ref, A)
    assert np.max(np.abs(h.F.a))/(1+np.max(abs(A.a))) < 2e-10
    m = ref.m
    eye = np.eye(2*m)
    P = U[:, ref.k:] @ U[:, ref.k:].H
    Z, V = P @ h.M, (~ref.click) * A

    def act(y):
        # m by m^2 matrix of skew actions
        return y.map(lambda z: np.einsum("lij,tjv->til", ref.X, z))

    dA = cvec(solve(h.J, vec(act(A)) - h.H @ vec(act(h.B))))
    dM = cvec((h.D + ref.c*eye) @ vec(dA))
    dZ = act(Z) + P @ (dM-act(h.M))
    e, de = [], []
    for col, dcol in [(A, dA), (h.M, dM), (Z, dZ)]:
        for b, db in zip(e, de):
            # derivative of b (b* col)
            dcol = dcol-db*(b.H@col)-b*((col.H @ db).map(np.conj) + b.H @ dcol)
            col = col-b*(b.H@col)
        v = (col.H@col).re.power(-0.5)
        col = col*v
        dcol = (dcol-col*(col.H@dcol).re)*v
        e.append(col)
        de.append(dcol)
    C = [Z/np.sqrt(m), V/np.sqrt(m)] + e
    dC = [dZ/np.sqrt(m), (~ref.click)*dA/np.sqrt(m)] + de

    def pack(cols):
        return Jet(np.stack([c.a.reshape(U.n, -1) for c in cols], axis=-1))

    R = pack([act(b) for b in C]).H @ pack(dC)
    T = (R.H - R).T/m  # eta(C_i C_j*) = (conj R_ij - R_ji)/m
    h.eta, h.P, h.e, h.C, h.dC = T, P, e, C, dC
    h.p0 = T[0:1, 1:2]
    h.omega = [T[0:1, i:i+1]*T[i:i+1, 1:2]/h.p0 for i in range(2, 5)]
    return h


def planted(m=6, seed=8759, trial=0, k=None):
    # Tilts are freely chosen in this finite check.
    rng = np.random.default_rng(seed)
    k = m//2 if k is None else k
    assert m >= 5 and k >= 2
    v, c, nu = 0.126, 0.55, 1.
    t, lam = 1-v, np.sqrt(nu/(1+nu))
    X = skew_basis(m)
    s = np.r_[np.full(k, lam), np.zeros(m-k), np.full(k, -lam), np.zeros(m-k)]
    sectors = (s-v)/(t-c*(s-v))
    for tries in range(3000):
        click = np.zeros((m,1), dtype=bool)
        click[rng.choice(m, min(3, m//2), replace=False)] = True
        A = (rng.normal(size=(m,1))+1j*rng.normal(size=(m,1))) * 0.29
        M = click*A/(1-t*np.exp(-t*abs(A)**2))
        Y = v*M+t*A
        # U* M = (a, ib, ..., c, ...),  U*Y=lambda(a, -ib, ..., 0, ...).
        active = norm(Y)**2/lam**2
        diff = np.vdot(M, Y).real/lam
        squares = np.array([(active+diff)/2, (active-diff)/2, norm(M)**2-active])
        if min(squares)<0.05:
            continue
        a, b, w = np.sqrt(squares)
        B = np.zeros((m,2), dtype=complex)
        B[[0,1,k], :] = [[a, lam*a], [1j*b, -1j*lam*b], [w,0]]
        U = basis(np.hstack([M,Y]), rng) @ basis(B, rng).conj().T
        ref = SimpleNamespace(m=m, k=k, X=X, t=t, c=c, A=A, click=click, nu=nu,
                              U=U, sectors=sectors, lam=lam, attempts=tries+1)
        core = place(U, ref, A, True)
        assert norm(core.F)<5e-13
        if np.linalg.norm(np.linalg.inv(core.J), 2) > 14:
            continue
        h = bundle(const(U, 1), ref)
        if abs(h.p0.a.item()) < 0.01 or max(abs(q.a.item()) for q in h.omega)>2.:
            continue
        if trial:
            trial -= 1
            continue
        ref.h = h
        ref.C = frame(U, ref, A)
        ref.P0 = ref.C[:, 2:] @ ref.C[:, 2:].conj().T
        ref.P3 = ref.C[:, -1:] @ ref.C[:, -1:].conj().T
        return ref
    raise ArithmeticError("no finite test point met the margins")


def phase(U, ref, A, theta, phi):
    C = frame(U, ref, A)[:, 2:]
    p0, p3 = C @ C.conj().T, C[:, 2:] @ C[:, 2:].conj().T
    return (p0 + (np.exp(-1j*phi)-1)*p3 + np.exp(-1j*theta)*(np.eye(ref.m)-p0)) @ U


if __name__ == "__main__":
    for m in (5, 6, 7, 8, 9, 10):
        ref = planted(m)
        print(m, ref.attempts, "pivot", ref.h.p0.a.item(),
              "centers", [np.round(a.a.item(), 5) for a in ref.h.omega])
