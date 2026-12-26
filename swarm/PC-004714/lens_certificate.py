#!/usr/bin/env python3
"""Integer Fourier enclosure for the two inputs in lens_test.md.

Only standard-library integer and rational operations enter the test.
The packet here is unnormalized. The common normalization cancels when
its output norm is divided by its input norm. See lens_test.md for the
sampling, arithmetic and power-norm error estimates.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt

N = 2**16
S = 2**64
DEGREE = 36


def scaled_pi():
    """Compute floor(S*pi) via Machin's identity and alternating bounds."""
    def atan_inv_bounds(a):
        lo = sum(Q((-1)**k, (2*k+1)*a**(2*k+1)) for k in range(24))
        return lo, lo + Q(1, 49*a**49)

    p, pp = atan_inv_bounds(5)
    q, qq = atan_inv_bounds(239)
    low, high = 16*p - 4*qq, 16*pp - 4*q
    assert 3 < low < high < 4
    assert int(S*low) == int(S*high)
    return int(S*low)


PI_S = scaled_pi()


def unit(turns):
    """exp(2*pi*i*turns/S) in coordinates scaled by S."""
    r = (turns + S//2) % S - S//2
    theta = (2*PI_S*r)//S
    assert abs(theta) < 4*S
    a, b = S, 0
    for k in range(DEGREE, 0, -1):
        a, b = S - (theta*b)//(k*S), (theta*a)//(k*S)
    return a, b


def lens_samples():
    """ell(j/N - 1/2), with W^2 = 40000/3 and F = 100."""
    z = [None]*N
    for j in range(N//2 + 1):
        d = j - N//2
        # Floor the square root. Dropping 100 whole turns is exact.
        s2 = (S*S*(30000*N*N + 40000*d*d))//(3*N*N)
        z[j] = z[(-j) % N] = unit(-isqrt(s2))
    return z


def normalized_fft(z):
    """In-place radix-2 forward FFT with a factor 1/2 per butterfly."""
    assert len(z) == N and S % N == 0
    roots = [unit(-k*(S//N)) for k in range(N//2)]
    rev = 0
    for i in range(1, N):
        bit = N//2
        while rev & bit:
            rev ^= bit
            bit //= 2
        rev ^= bit
        if i < rev:
            z[i], z[rev] = z[rev], z[i]
    half = 1
    while half < N:
        step = N//(2*half)
        for j in range(half):
            u, v = roots[j*step]
            for i in range(j, N, 2*half):
                a, b = z[i]
                c, d = z[i+half]
                x, y = (u*c-v*d)//S, (u*d+v*c)//S
                z[i] = (a+x)//2, (b+y)//2
                z[i+half] = (a-x)//2, (b-y)//2
        half *= 2
    # Change the coordinate origin by -1/2.
    for j in range(1, N, 2):
        a, b = z[j]
        z[j] = -a, -b


def check():
    """Return an upper bound on the ratio, as an exact fraction."""
    if not __debug__:
        raise RuntimeError("Run the certificate with Python assertions enabled.")
    assert N == 65536 and S == 2**64 and DEGREE == 36
    assert 4**(DEGREE+1)*S < factorial(DEGREE+1)
    z = lens_samples()
    normalized_fft(z)
    # Spectrum of exp(2*pi*i*100*x)*cos(pi*(x+1/3))**30
    terms = [(100+j, comb(30, 15+j), unit((S*j)//3)) for j in range(-15, 16)]
    assert sum(w for _, w, _ in terms) == 2**30
    normal_lo = packet_hi = input_lo = 0

    def gamma_floor(m):
        # gamma_m = sqrt(40000-3*m^2)/200
        return isqrt(S*S*(40000-3*m*m))

    for n, w, _ in terms:
        input_lo += gamma_floor(n)*w*w
    for m in range(-115, 116):
        gm = gamma_floor(m)
        a, b = z[m % N]
        normal_lo += gm*(a*a+b*b)
        x, y = 0, 0
        for n, w, (c, d) in terms:
            a, b = z[(m-n) % N]
            x += w*(a*c-b*d)
            y += w*(a*d+b*c)
        packet_hi += (gm+1)*(x*x+y*y)
    normal_lo = Q(normal_lo, 200*S*S**2)
    packet_hi = Q(packet_hi, 200*S*(S**2 * 2**30)**2)
    input_lo = Q(input_lo, 200*S*2**60)
    assert normal_lo > Q("0.9754")**2
    assert packet_hi < Q("0.001171")**2
    assert input_lo > Q("0.226")**2

    # Absolute power-norm error for either output. The coefficient error
    # combines the alias sum and at most 6000 units of integer roundoff.
    err = 16*(Q(4*3410, (N-230)**2) + Q(6000, S))
    assert err < Q("0.000052")
    bound = (Q("0.001171")+err)/(Q("0.226")*(Q("0.9754")-err))
    assert bound < Q("0.0056")
    return bound


if __name__ == "__main__":
    bound = check()
    print("Integer Fourier enclosure passed for N = 65536.")
    print("s_min / s_max <=", bound, "< 0.0056")
