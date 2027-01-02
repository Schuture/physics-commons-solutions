"""Independent finite Fock, root-branch, measure and Fourier checks.

This does not simulate a Haar-typical record or prove any probability rate.
"""
import argparse
import itertools
import time
import numpy as np
from scipy.linalg import expm
from root import planted, phase, bundle, branch, place, frame, norm
from jets import const
from fock import state, words, selected, dg


def assert_small(x, tol=1e-10):
    assert np.isfinite(x) and x < tol, (x, tol)
    return x


def differential(ref, n, eps=2e-6):
    m, U, X, h = ref.m, ref.U, ref.X, ref.h
    ket = state(U, ref, n)
    # Independent central differences of columns, divergence and full
    # phase map on the m^2-dimensional graph over Haar measure.
    a, b = .103, -.071
    translated = phase(U, ref, ref.A, a, b)
    assert_small(norm(phase(translated, ref, ref.A, -a, -b)-U))
    assert_small(norm(place(translated, ref, ref.A, True).F))
    eta = np.zeros((5, 5), complex)
    err1 = err2 = 0.
    column_directions = []
    for l, x in enumerate(X):
        pair = []
        for sign in [1, -1]:
            g = expm(sign*eps*x) @ U
            A = branch(g, ref)
            C = frame(g, ref, A)
            E = np.einsum("xi,ij,jy->xy", C.conj().T, x.conj().T, C).T
            pair.append((C, E, phase(g, ref, A, a, b), state(g, ref, n)))
        dc, de, ds, df = [(p-q)/(2*eps) for p, q in zip(*pair)]
        err1 = max(err1, norm(df-dg(x, ket, m, n)))
        err2 = max(err2, max(norm(dc[:,i]-h.dC[i].a[0,:,l]) for i in range(5)))
        eta -= de/m
        column_directions.append((ds @ translated.conj().T).ravel())
    diff = X.reshape(len(X),-1).conj() @ np.array(column_directions).T
    Jt = place(translated, ref, ref.A, True).J
    logratio = np.linalg.slogdet(Jt)[1]-np.linalg.slogdet(h.J.a[0])[1]
    deterror = abs(np.linalg.slogdet(diff.real)[1]-logratio)
    assert_small(err1, 2e-7)
    assert_small(err2, 2e-6)
    assert_small(norm(eta-h.eta.a[0]), 2e-6)
    assert_small(norm(diff.imag), 2e-6)
    assert_small(deterror, 2e-5)
    # Both centers must be continuous in the operator-norm phase distance.
    # No uniform assertion is inferred from this small sample.
    slopes = []
    for u in (1e-3, 1e-5, 1e-7):
        V = phase(U, ref, ref.A, u, -u)
        h1 = bundle(const(V,1),ref)
        slopes.append(max(abs((sum(h1.omega)-sum(h.omega)).a.item()),
                          abs((h1.omega[2]-h.omega[2]).a.item()))/(2*u))
    return err1, err2, norm(eta-h.eta.a[0]), logratio, deterror, slopes


def algebra(ref, n):
    h, m = ref.h, ref.m
    ket = state(ref.U,ref,n)
    post = selected(ref,n)
    def a(E,x=ket):
        return dg(E,x,m,n)
    def dy(u,v):
        return np.outer(u,np.conj(v))
    g, v, *cols = ref.C.T
    null = D = 0.
    A = dy(g,v)
    for d in cols:
        B, C, F = dy(g,d), dy(d,v), dy(d,d)
        for E in [A,B,C]:
            null = max(null,norm(a(E.conj().T)[post]))
        # Two-body cancellation, including the reversed operator order.
        first = a(F,a(A))-a(C,a(B))
        second = a(F@A-C@B)
        D = max(D,norm(first-second))
    casimir = sum(norm(a(E))**2 for E in ref.X)
    assert_small(abs(casimir - n*(n+m-1)*norm(ket)**2))
    # The projector must not be inserted before the final operation.
    comm = norm(post*a(ref.P3)-a(ref.P3,ket*post))
    assert_small(null)
    assert_small(D)
    return null, D, comm


def fourier(ref, n, j=2):
    U, m = ref.U, ref.m
    x = state(U,ref,n)
    post = selected(ref,n)
    omega0, omega3 = sum(ref.h.omega).a.item(), ref.h.omega[2].a.item()
    # On a finite spectrum use exact discrete inversion on {0,...,n}.
    # These test windows need not have W2 widths.
    levels = np.arange(n+1)/m
    w0 = np.exp(-(.43*np.abs(np.arange(n+1)-n//2))**4)
    w3 = np.exp(-(.68*np.arange(n+1))**4)
    def coeff(y):
        return np.fft.fft(y)/(n+1)
    q0, q3 = (1-w0)/(levels-omega0)**j, (1-w3)/(levels-omega3)**j
    def apply_power(y,P,omega):
        for _ in range(j):
            y = dg(P,y,m,n)/m-omega*y
        return y
    def weight(P, table, y):
        H = np.column_stack([dg(P,col,m,n) for col in np.eye(len(y))])
        d, B = np.linalg.eigh(H)
        assert_small(norm(np.rint(d)-d), 1e-9)
        return B @ (table[np.rint(d).astype(int)]*(B.conj().T@y))
    target = (x-weight(ref.P0,w0,weight(ref.P3,w3,x)))[post]
    right = np.zeros_like(x)
    wrong = np.zeros_like(x)
    h0, a0, a3 = coeff(w0), coeff(q0), coeff(q3)
    for k, l in itertools.product(range(n+1),repeat=2):
        theta, phi = 2*np.pi*np.array([k,l])/(n+1)
        g = phase(U, ref, ref.A, theta, -phi)
        tmp = bundle(const(g,1),ref)
        shifted = np.exp(1j*n*theta)*state(g,ref,n)
        # In the countercheck change only the center of the operator.
        # The quotient remains the one obtained by inversion at U.
        if not l:
            right += a0[k]*apply_power(shifted,ref.P0,omega0)
            wrong += a0[k]*apply_power(shifted,ref.P0,sum(tmp.omega).a.item())
        right += h0[k]*a3[l]*apply_power(shifted,ref.P3,omega3)
        wrong += h0[k]*a3[l]*apply_power(shifted,ref.P3,tmp.omega[2].a.item())
    err = norm(right[post]-target)
    assert_small(err,2e-8)
    return err, norm(wrong[post]-target), norm(target)


def adjoint(ref, n):
    # In a U(1) flow integrate with uniform angle. All data in this test are
    # trigonometric polynomials, sampled above twice the degree of every product.
    M = 128
    s = 2*np.pi*np.arange(M)/M
    i = np.flatnonzero(ref.click)[0]
    selected_words = np.array(words(ref.m,n))[selected(ref,n)]
    levels = (selected_words == i).sum(axis=1)
    f = np.exp(1j*s[:,None]*levels) * state(ref.U,ref,n)[selected(ref,n)]
    g = f*(1.2*np.exp(2j*s)+np.sin(s)+.3j)[:,None]
    b = (.8+.2j+np.exp(-2j*s)+.6*np.exp(1j*s))[:,None]
    chi = (.5+.3*np.cos(3*s))[:,None]
    def d(y):
        return np.fft.ifft(1j*np.fft.fftfreq(M,1/M)[:,None]*np.fft.fft(y,axis=0), axis=0)/ref.m
    def ip(a,u):
        return np.vdot(a,u)/M
    def L(y):
        return b*d(y)
    def star(y):
        return -np.conj(b)*d(y)-np.conj(d(b))*y
    residual = ip(g,L(f))-ip(star(g),f)
    wrong = ip(g,L(f))-ip(-np.conj(b)*d(g),f)
    B = ip(chi*star(g),chi*star(g))-ip(chi*L(g),chi*L(g))
    C = ip(g,chi*chi*(L(star(g))-star(L(g))))
    boundary = ip(g,L(chi*chi)*star(g)+np.conj(b)*d(chi*chi)*L(g))
    assert_small(abs(residual))
    assert_small(abs(B-C-boundary))
    return abs(residual), abs(wrong), abs(B-C-boundary), abs(boundary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, nargs="+", default=[5,6,7,8,9,10])
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--seed", type=int, default=8759)
    args = p.parse_args()
    start = time.monotonic()
    for m in args.m:
        ref = planted(m,args.seed)
        print("m",m,"n",args.n,"attempts",ref.attempts)
        a, b, c, d, e, slopes = differential(ref,args.n)
        print("  ket, column, eta derivative errors %.2e %.2e %.2e" % (a,b,c))
        print("  log density ratio %.6g  abs Jacobian log error %.2e" % (d,e))
        print("  center slopes at 1e-3, 1e-5, 1e-7", " ".join("%.6g"%q for q in slopes))
        print("  null, D residual %.2e %.2e  projector commutator %.3g" % algebra(ref,args.n))
        print("  adjoint residual %.2e omitted divergence %.3g  localized residual %.2e boundary %.3g" %
              adjoint(ref,args.n))
        print("  Fourier error %.2e swapped center error %.3g target %.3g" %
              fourier(ref,args.n), flush=True)
    print(f"elapsed {time.monotonic()-start:.2f}s")


if __name__ == "__main__":
    main()
