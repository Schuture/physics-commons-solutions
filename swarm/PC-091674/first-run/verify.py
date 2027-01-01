#!/usr/bin/env python3
"""Independent polynomial checks of the finite certificates.

Run with assertions (python3 -B verify.py). No third-party libraries.
This uses the design witnesses, elementary monomial integration, and validated
upper square roots. It does not assume the normal equations are optimal.
"""
from csv import DictReader
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from bounds import bounds
from camera_factor import camera_entry, camera_residuals
from receiver import upper_sqrt

HERE = Path(__file__).resolve().parent
O = F(0)
U = F(1)


def root(x):
    y = upper_sqrt(x)
    assert type(y) is F and y >= 0 and y*y >= x
    return y


def times(p, scale):
    return [z*scale for z in p]


def plus(p, q):
    out = [O]*max(len(p), len(q))
    for poly in (p, q):
        for j, z in enumerate(poly):
            out[j] += z
    return out


def product(p, q):
    out = [O]*(len(p)+len(q)-1)
    for j, x in enumerate(p):
        if x:
            for k, y in enumerate(q):
                if y:
                    out[j+k] += x*y
    return out


def combine(coeff, polys):
    assert len(coeff) == len(polys)
    out = [O]
    for c, p in zip(coeff, polys):
        if c:
            out = plus(out, times(p, c))
    return out


def derivative(p):
    return [j*z for j, z in enumerate(p) if j]


def integral(p, measure, shift=0):
    total = O
    for j, v in enumerate(p):
        if not v:
            continue
        d = j+shift
        if measure == "unit" or (measure == "lambda" and d % 2 == 0):
            total += v/(d+1)
        elif measure == "nu" and d % 2 == 0:
            total += v*F(comb(d, d//2), 2**d)
    return total


def generate(degree):
    """Legendre P and ordinary Chebyshev T computed by three-term recurrences."""
    P = [[U], [O, U]]
    T = [[U], [O, U]]
    for k in range(1, degree):
        P.append(plus(times([O]+P[k], F(2*k+1, k+1)), times(P[k-1], -F(k, k+1))))
        T.append(plus(times([O]+T[k], F(2)), times(T[k-1], -U)))
    return P, T


def cheb_norm(p, T):
    v = p[:]
    z = O
    for j in reversed(range(len(v))):
        if v[j]:
            a = v[j]/T[j][j]
            z += abs(a)
            v = plus(v, times(T[j], -a))
    assert all(x == O for x in v)
    return z


def check_quantum_upper(m, delta, tau, cert, bench=False, alignment=O):
    assert cert["m"] == m and cert["delta"] == delta and cert["tau"] == tau
    L = cert["degree"]
    P, T = generate(max(m, 2*L))
    modes = cert["modes"]
    W, p = cert["P_weights"], cert["probabilities"]
    assert len(W) == m and all(len(row) == m+1 for row in W)
    assert len(p) == m and min(p) > 0
    if bench:
        assert p == [F(1,100), F(66,100), F(33,100), F(67,100)]
    else:
        assert sum(p) == 1 and alignment == 0
    ns, eps, cap, poly = [], [], [], []
    for j, row in enumerate(modes):
        assert all(a == 0 for k, a in enumerate(row) if (k-j) % 2)
        # Remove the common (-i)^j phase from the optical pupil function.
        mode = combine([x*(-1)**(abs(k-j)//2) for k, x in enumerate(row)], P[:len(row)])
        ns.append(integral(product(mode, mode), "lambda"))
        e = root(ns[-1])*(delta**(L+1)/factorial(L+1)+alignment)
        f = [integral(mode, "lambda", d)*delta**d*(-1)**(abs(j-d)//2)/factorial(d)
             for d in range(L+1)]
        eps.append(e)
        cap.append(cheb_norm(f, T)+e)
        poly.append(f)
    z = [[U]]
    err = [O]
    second = [O]
    for j in range(1, m+1):
        a, b = j//2, (j+1)//2
        r = F(1 if j == 1 else 2)
        z.append(times(product(poly[a], poly[b]), r))
        err.append(r*(eps[a]*cap[b]+eps[b]*cap[a]))
        if a == b:
            second.append(r*r*ns[a]*cap[b]**2)
        else:
            second.append((r/2)**2*(ns[a]*cap[b]**2+ns[b]*cap[a]**2))
    risk, variance = O, O
    for j, row in enumerate(W, start=1):
        bias = cheb_norm(plus(combine(row, z), times(P[j], -U)), T)
        bias += sum(abs(x)*e for x, e in zip(row, err))
        assert bias == cert["P_bias"][j-1]
        risk += (2*j+1)*bias**2
        variance += (2*j+1)*sum(row[l]**2*second[l]/p[l-1] for l in range(1, m+1))
    assert risk == cert["bias_squared"] and variance == cert["variance_numerator"]
    assert risk+variance/cert["sufficient_n"] <= tau**2


def check_quantum_lower(m, delta, tau, cert):
    L = cert["degree"]
    P, T = generate(L+m)
    Fmat = cert["bilinear"]
    H = T[m]
    nh = [integral(product(t, t), "nu") for t in T]
    R = [[integral(product(H, product(t, s)), "nu") for t in T] for s in T[:L+1]]
    skew, val = O, O
    for j in range(L+m+1):
        for i in range(L+1):
            if j <= L:
                assert Fmat[i][j]+Fmat[j][i] == R[i][j]
                assert (i+j-m) % 2 == 0 or not Fmat[i][j]
                e = Fmat[i][j]-R[i][j]/2
                skew += e**2/(nh[i]*nh[j])
            else:
                skew += 2*(R[i][j]/2)**2/(nh[i]*nh[j])
        if j <= L:
            d = combine([Fmat[i][j]/nh[i] for i in range(L+1)], T[:L+1])
            # B_L D T_j, up to the common phase for this column.
            parity = (m-j) % 2
            y = [delta**l*(-1)**(l//2)*integral(d, "nu", l)/factorial(l)
                 for l in range(L+1)]
            assert not any(q for l, q in enumerate(y) if (l-parity) % 2)
            val += integral(product(y, y), "lambda")/nh[j]
    assert val == cert["taylor_norm_squared"] and skew == cert["skew_norm_squared"]
    info = 5*(root(val)+delta**(L+1)/factorial(L+1)*(F(1, 2)+root(skew)))**2
    slope = (2*m+1)*integral(product(P[m], H), "nu")**2
    assert slope == cert["target_slope_squared"] and info == cert["fisher_bound"]
    assert slope > tau**2*(10+(cert["necessary"]-1)*info)



def parts(H):
    """g(z), g'(z), [g(z)+g(z-1)]' on 0<=z<=1 via ordinary products."""
    g = product(H, [U, -U])
    shift = [sum(H[l]*comb(l, j)*(-1)**(l-j) for l in range(j, len(H)))
             for j in range(len(H))]
    return g, derivative(g), derivative(plus(g, [O]+shift))


def mixed(a, b):
    # The products have the same parity, so double the positive half.
    def pair(j):
        return integral(product(a[j], b[j]), "unit")
    return 2*pair(0), 2*pair(1), pair(2)


def check_camera_upper(m, delta, tau, cert):
    L = cert["degree"]
    P, T = generate(L)
    z = cert["z"]
    t = delta/2
    s = (1+t*t)/(1-t*t)
    assert z >= delta and s*s == 1+z*z
    c0 = (1-z/s)/2
    c1 = (1+2*z*z)/(4*z*s)-F(1, 2)
    err = (2*delta)**(L+1)/factorial(L+1)*(L+2)*root(2*c0+4*c1)
    C = max(F(64, 25), 2/(1-2*delta/3)**2)
    filters = cert["filters"]
    W, const = cert["P_weights"], cert["P_const"]
    assert len(W) == len(const) == len(filters) == m
    vals = [parts([O]*l+[U]) for l in range(L+1)]
    risk, variance = O, O
    for j in range(1, m+1):
        row = W[j-1]
        assert len(row) == m and all(not x for k, x in enumerate(row, 1) if (k-j) % 2)
        test = combine([x*(-1)**(abs(k-j)//2) for k, x in enumerate(row, 1)], filters)
        assert all(not x for k, x in enumerate(test) if (k-j) % 2)
        assert len(test) <= L+1
        a = parts(test)
        _, base, fold = mixed(a, a)
        sq = c0*base+c1*fold
        response = [const[j-1]]+[O]*L
        for l in range(j % 2, L+1, 2):
            _, base, fold = mixed(a, vals[l])
            response[l] += ((2*delta)**l/factorial(l)*(-1)**(abs(l-j)//2)
                            *(c0*base+c1*fold))
        bias = cheb_norm(plus(response, times(P[j], -U)), T)+root(sq)*err
        risk += (2*j+1)*bias**2
        variance += (2*j+1)*C*sq
    assert risk == cert["bias_squared"] and variance == cert["variance_numerator"]
    assert risk+variance/cert["sufficient"] <= tau**2


def check_camera_lower(m, delta, tau, cert):
    L = cert["degree"]
    P, T = generate(m)
    H = combine(cert["b"], T)
    assert integral(H, "nu") == 0
    B = cheb_norm(H, T)
    slope = (2*m+1)*integral(product(H, P[m]), "nu")**2
    z = 2*delta/3
    c0 = (1-z/(1+z*z/2))/2
    c1 = (1+2*z*z)/(4*z*(1+z*z/2-z**4/8))-F(1, 2)
    truncated = [integral(H, "nu", l)*(2*delta)**l/factorial(l)*(-1)**(l//2)
                 for l in range(L+1)]
    assert not any(x for l, x in enumerate(truncated) if (l-m) % 2)
    a = parts(truncated)
    g, base, fold = mixed(a, a)
    remainder = B*(2*delta)**(L+1)/factorial(L+1)
    dn = root(c0*base+c1*fold)+(L+2)*remainder*root(2*c0+4*c1)
    gn = root(g)+remainder*root(F(2))
    info = F(5, 4)*(dn+gn*delta/z)**2/(1-delta**2)
    assert slope == cert["target_slope_squared"] and info == cert["fisher_bound"]
    assert slope > tau**2*(10*B*B+(cert["necessary"]-1)*info)


def check_residuals():
    max_degree = 16
    tests = [parts([O]*i+[U]) for i in range(max_degree+1)]
    for i in range(1, max_degree+1):
        for j in range(1, max_degree+1):
            if (i-j) % 2:
                assert camera_entry(i, j) == (0, 0)
            else:
                assert camera_entry(i, j) == mixed(tests[i], tests[j])[1:]
    for d in (F(1, 10), F(1, 4), F(1, 2**128)):
        r = camera_residuals(max_degree, d)
        # Classical Gram-Schmidt in actual polynomial coordinates.
        _, T = generate(max_degree)
        vectors = []
        for i in range(1, max_degree+1):
            v = T[i][:]
            v[0] = O
            for j in range(1+(1-i) % 2, i, 2):
                q, q2 = vectors[j-1]
                _, base, fold = mixed(parts(v), parts(q))
                v = plus(v, times(q, -(base+fold/d)/q2))
            _, base, fold = mixed(parts(v), parts(v))
            v2 = base+fold/d
            vectors.append((v, v2))
            assert 2*v2 == r[i]


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    check_residuals()
    print("Exact camera Gram and residual checks passed through degree 16.")
    for name in ("quarter.csv", "tenth.csv"):
        count = 0
        with (HERE/name).open() as handle:
            for row in DictReader(handle):
                m, d, tau = int(row["m"]), F(row["Delta"]), F(row["tau"])
                assert m == count+1 and tau == F(1, 10)
                assert d == (F(1, 4) if name == "quarter.csv" else F(1, 10))
                assert "0" not in (row["D_lower"], row["Q_lower"])
                r = bounds(m, d, tau)
                for key, fn, field in (
                        ("quantum_lower", check_quantum_lower, "Q_lower"),
                        ("quantum_upper", check_quantum_upper, "Q_upper"),
                        ("camera_lower", check_camera_lower, "D_lower"),
                        ("camera_upper", check_camera_upper, "D_upper")):
                    fn(m, d, tau, r[key])
                    assert int(row[field]) == r[key].get(
                        "necessary", r[key].get("sufficient_n", r[key].get("sufficient")))
                ratio = int(row["D_lower"])//int(row["Q_upper"])
                assert int(row["minimum_D_over_Q_rounded_down"]) == ratio
                count += 1
        assert count == 10
        print(name, "passed monomial verification for all four bounds at each of 10 orders.")


if __name__ == "__main__":
    main()

