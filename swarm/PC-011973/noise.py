"""Finite-record Gaussian likelihood for a one-sided strain PSD.

Compute C = T + B B.T. T is Toeplitz for the PSD flattened *temporarily*
below a join frequency. B adds the positive remainder there, including
the large sub-band wall. No taper, periodic boundary condition on the
record, eigenvalue floor, or in-band PSD cap is used.

The long-record option uses the symmetric Gohberg-Semencul identity for
T^{-1}; short records can instead use an explicit Cholesky whitener.
"""
import math
from functools import lru_cache

import numpy as np
from scipy.fft import dct, next_fast_len, rfft, irfft
from scipy.linalg import toeplitz, solve_triangular, solve_toeplitz, cholesky
from scipy.special import roots_legendre
from scipy.sparse.linalg import LinearOperator, cg


@lru_cache(maxsize=128)
def nodes(n):
    return roots_legendre(n)


def components(det, n, T, cap=1e12, fl=None, refine=1, confusion=True):
    """Return T first column and B, in units of S_ref*f_Ny, and unit scale.

    Evaluate the cosine integral by a padded DCT-I (trapezoidal weights).
    Oversample low-frequency corrections separately using positive quadrature.
    The lengths of the quadrature grid and the analyzed record differ.
    """
    fl = det.f_low_default if fl is None else fl
    fny = (n-1)/(2*T)
    if fl >= fny:
        raise ValueError("The selected time sampling has no in-band Nyquist range")
    # Select a monotone part of the noise wall. When the record is very
    # long, join closer to fl to limit the number of trigonometric columns.
    fc = (1e-3 if det.is_lisa else (6. if det.name.startswith("ET") else
                                    8. if det.name.startswith("CE") else 15.))
    fc = min(fny, max(fl, min(fc, fl + 3./T)))
    ref = float(det.psd(1e-2 if det.is_lisa else 100., confusion))
    low = float(det.psd(fc, confusion))/ref
    if low > cap:
        raise ValueError("Use a larger sub-band wall or a higher join")
    # Align the kink in the base spectrum as closely as possible with
    # a frequency sample. Minimum 32-fold padding and 64 bins below fc.
    pad = max(32, int(math.ceil(32/(T*fc))))*refine
    nf = next_fast_len(pad*(n-1), real=True)
    f = np.linspace(0., fny, nf+1)
    g = det.psd(np.maximum(f,fc), confusion)/ref
    # Integral divided by fny. DCT-I uses half weight at each endpoint
    # after division by 2*nf. Zero lag equals 1 for a unit flat PSD.
    r = (dct(g, type=1, overwrite_x=True)[:n]/(2*nf)).copy()
    t = np.linspace(-0.5*T,0.5*T,n)
    cols = []
    def add(ff, ww):
        angle = (2*np.pi*t[:,None])*ff
        cols.extend((np.cos(angle)*ww, np.sin(angle)*ww))
    if fl > 0:
        x, w = nodes(int(math.ceil(10+4*fl*T))*refine)
        add((x+1)*fl/2, np.sqrt((cap-low)*w*fl/(2*fny)))
    if fc > fl:
        # Resolve the sharp cryogenic roll-off starting at 2 Hz. Split at
        # tabulated knots on the ground. First compress this quadrature
        # using a Legendre expansion of the low-band Fourier functions.
        if det.is_lisa:
            knots = np.geomspace(fl,fc,9)
            order = 12*refine
        else:
            knots = np.r_[fl,det.fg[(det.fg>fl)&(det.fg<fc)],fc]
            order = 3*refine
        x,w = nodes(order)
        ff = (knots[:-1,None]+np.diff(knots)[:,None]*(x+1)/2).ravel()
        W = (np.diff(knots)[:,None]*w/2).ravel()*(det.psd(ff,confusion)/ref-low)
        if np.min(W) < -1e-11*np.max(W):
            raise ValueError("Expected a positive low-band correction")
        # Gaussian quadrature for the discrete positive measure via QR
        # in a polynomial basis and diagonalization of multiplication by f.
        # Integrates polynomials through degree 2*k-1.
        k = min(len(ff),int(math.ceil(12+4*(fc-fl)*T))*refine)
        a = (ff-fl)/(fc-fl)*2-1
        Q = np.linalg.qr(np.sqrt(np.maximum(0.,W))[:,None] *
                         np.polynomial.legendre.legvander(a,k-1))[0]
        xx, V = np.linalg.eigh(Q.T @ (a[:,None]*Q))
        add(fl + (xx+1)*(fc-fl)/2, np.abs(V[0])*math.sqrt(W.sum()/fny))
    B = np.column_stack(cols)
    # Exploit the small time-bandwidth product before any large solve.
    U,s,_ = np.linalg.svd(B,full_matrices=False)
    keep = s>1e-13
    pre = det.psd(np.maximum(fc,np.linspace(0.,fny,n+1)),confusion)/ref
    return r,U[:,keep]*s[keep],math.sqrt(ref*fny)/det.network_snr_factor,pre


def inverse_column(r, pre):
    """T^{-1} e_0. Use FFT products for long records. Check actual residual."""
    n = len(r)
    e = np.zeros(n)
    e[0] = 1.
    if n <= 2048:
        return solve_toeplitz(r,e,check_finite=False)
    kernel = rfft(np.r_[r,0.,r[:0:-1]]).real
    def multiply(v):
        return irfft(kernel*rfft(v,n=2*n))[:n]
    def precondition(v):
        return irfft(rfft(v,n=2*n)/pre)[:n]
    A = LinearOperator((n,n),matvec=multiply,dtype=float)
    M = LinearOperator((n,n),matvec=precondition,dtype=float)
    x,info = cg(A,e,M=M,maxiter=150,rtol=1e-12,atol=0.)
    if info or np.linalg.norm(multiply(x)-e)>2e-9:
        raise ArithmeticError("First inverse column did not converge")
    return x


class Dense:
    """Whiten by L^{-1} followed by (I+(L^{-1}B)(L^{-1}B)^T)^{-1/2}."""
    def __init__(self, r, B, scale, pre):
        L = cholesky(toeplitz(r),lower=True,check_finite=False)
        A = solve_triangular(L,np.eye(len(r)),lower=True,check_finite=False)
        U,s,_ = np.linalg.svd(A@B,full_matrices=False)
        self.scale = scale
        self.W = (A-(U*(1-1/np.hypot(1.,s)))@(U.T@A))/scale
        self.N = len(r)
    def whiten(self,x):
        return self.W@x
    def gram(self,X):
        w = self.whiten(X)
        return w.T@w
    def snr(self,x):
        return float(np.linalg.norm(self.whiten(x)))


class Fast:
    """Long records. Work with small Gram matrices rather than W itself.

    If x=T^{-1} e_0 then T^{-1}=P P^T-Q Q^T, where P,Q are lower
    triangular Toeplitz with columns x and (0,x_{n-1},...,x_1), divided
    by sqrt(x_0). T and B are in the same scaled units. For stability use
    min_a ||X-Ba||_{T^{-1}}^2 + ||a||^2, solving in rescaled coordinates.
    """
    def __init__(self, r, B, scale, pre):
        n = len(r)
        self.N = n
        self.scale = scale
        x = inverse_column(r,pre)
        self.nfft = next_fast_len(2*n,real=True)
        self.cols = rfft(np.stack([x,np.r_[0.,x[:0:-1]]],axis=1)/math.sqrt(x[0]),
                         n=self.nfft,axis=0)
        norm = np.hypot(1.,np.linalg.norm(B,axis=0))
        self.B = B/norm
        self.pen = 1/norm
        self.PB,self.QB = self.factors(self.B)
        H = self.PB.T@self.PB-self.QB.T@self.QB+np.diag(self.pen**2)
        self.Hinv = np.linalg.inv(H)

    def factors(self,X):
        # Apply transposed triangular factors by reversed linear convolution.
        ft = rfft(X[::-1],n=self.nfft,axis=0)
        return tuple(irfft(ft*c[:,None],n=self.nfft,axis=0)[:self.N][::-1]
                     for c in self.cols.T)

    def gram(self,X):
        P,Q = self.factors(X/self.scale)
        coef = self.Hinv @ (self.PB.T@P - self.QB.T@Q)
        P -= self.PB@coef
        Q -= self.QB@coef
        a = self.pen[:,None]*coef
        return P.T@P-Q.T@Q+a.T@a

    def snr(self,x):
        return math.sqrt(float(self.gram(x[:,None])[0,0]))
