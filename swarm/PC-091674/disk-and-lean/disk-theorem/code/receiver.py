"""Direct finite field checks for the compressed angular receiver.

These computations check the discrete Fourier phases and the leading
linear system, without using asymptotic estimates or modelling photon noise.
A random complex value is used in place of each f_{j,a}, with negative
orders conjugated. Integer autocorrelation coefficients are transformed
to the half-integer grid before subtraction.
"""
from math import comb, sqrt, pi
import numpy as np

rng = np.random.default_rng(840238)


def nearest_parity(x, j):
    return x + (j-x) % 2


def leading(i,a,j,b):
    return (sqrt((i+1)*(j+1)/(i+j+1))*comb(i,(i-a)//2)*
            comb(j,(j-b)//2)/comb(i+j,(i+j-a-b)//2))


def test(u, s, groups):
    p = 4*s+1
    e = u % 2
    j, l = (u+1)//2, u//2
    rho = u**(3/8) if e else 1.
    fields = {}
    def amp(z, a):
        assert abs(a) <= z and (z-a) % 2 == 0
        if (z, abs(a)) not in fields:
            fields[z, abs(a)] = rng.normal()+1j*(a != 0)*rng.normal()
        v = fields[z, abs(a)]
        return v.conjugate() if a < 0 else v

    size = 2*p*groups - int(not e)
    rows = []
    maxerr = 0.0
    for g in range(groups):
        first = not g and not e
        N = 2*p-int(first)
        theta = 2*pi*np.arange(N)/N
        n_modes = p+s if first else 3*s+1
        v = np.arange(n_modes)
        freq = np.arange(p) + (0 if first else .5)
        M = np.exp(-1j*np.outer(freq,theta))
        a0 = nearest_parity(-(n_modes-1) if first else g*p-s, j)
        b0 = 2*(g*p-s)+e-a0
        aa = a0+2*v
        bb = b0+2*v
        A = np.array([amp(j,a) for a in aa])
        if first:
            intensities = abs(A @ np.exp(1j*np.outer(v,theta)))**2/N
            data = M @ intensities / p
        else:
            B = np.array([amp(l,b) for b in bb])
            phase = 1j**g
            rawA = phase*A @ np.exp(1j*np.outer(v-s+.5,theta))
            rawB = rho*B.conj() @ np.exp(-1j*np.outer(v,theta))
            intensities = abs(rawA+rawB)**2/N
            I = np.zeros(N,complex)
            for a in v:
                for b in v:
                    I[(a-b) % N] += A[a]*A[b].conj()
                    I[(b-a) % N] += rho**2*B[a].conj()*B[b]
            predicted = np.fft.ifft(I)
            assert np.max(abs(predicted.imag)) < 1e-10
            data = M @ (intensities-predicted.real)/(rho*phase*p)
        for n in range(p):
            expected = 0j
            y = np.zeros(size,complex)
            count = 0
            for a in v:
                for b in v:
                    ia = int(aa[a])
                    ib = int(-aa[b] if first else bb[b])
                    x = amp(j,ia)*amp(l,ib)
                    d = a-b if first else a+b-s
                    r = g*p+d
                    assert ia+ib == 2*r+e
                    sign = 1
                    if d == n:
                        count += 1
                    elif first and d == n-N:
                        pass
                    elif not first and (d+1+n) % N == 0:
                        x = x.conjugate()
                        sign = (-1)**g
                        r = -r-e
                    else:
                        continue
                    expected += x*sign/p
                    conjugate = r < 0
                    r = r if r >= 0 else -r-e
                    if r >= p*groups:
                        continue
                    c = sign*leading(j,ia,l,ib)/p
                    col = 2*r-int(not e and r > 0)
                    y[col] += c
                    if r or e:
                        y[col+1] += (-1j if conjugate else 1j)*c
            assert count >= s+1
            maxerr = max(maxerr,abs(expected-data[n]))
            rows.append(y.real)
            if not first or n:
                rows.append(y.imag)
    mat = np.stack(rows)
    assert mat.shape == (size, size) and maxerr < 1e-10
    assert abs(mat.diagonal()).min() > 0
    assert (np.count_nonzero(mat,axis=1) <= 2).all()
    diag = np.diag(mat)
    cross = mat-np.diag(diag)
    assert np.all(cross*cross.T <= 0)
    sv = np.linalg.svd(mat,compute_uv=False)
    assert sv[-1] > .01
    print(f"{u:5}  {p:2d}  {size:3d}   {maxerr:8.2e}   {sv[-1]:.5f}   {sv[0]:.5f}")


if __name__ == "__main__":
    print("degree p  rows  phase err  min sv    max sv")
    for s in [1,2,4,7]:
        p = 4*s+1
        m = (p+1)**2
        for j in [m,m+1]:
            test(j,s,3)

