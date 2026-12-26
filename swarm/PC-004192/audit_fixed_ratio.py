"""Read-only check of Section 4.1 and fixed_ratio_certificate.json.

Uses only the Python standard library. The checks use rational arithmetic,
the normalized Gegenbauer recurrence and polynomial interpolation. This
script does not import the certificate generator or the numerical kernels.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
# Four times the SO(32) channel matrix P in Section 2.1.
P4 = [[62, 62, 2, 4,  4, 1984],
      [30, 30, 2, 4,  4,    0],
      [ 0,  0, 2, 4,  4,    0],
      [ 0,  0,-4, 4,  4,    0],
      [-30,30, 0, 4, -4,    0],
      [ 0,  0, 0, 4, -4,    0]]


def require(condition, description):
    if not condition:
        raise ValueError(description)


def solve(matrix, rhs):
    """Square rational system, used for color and polynomial coefficients."""
    n = len(rhs)
    m = [list(map(F, row)) + [F(x)] for row, x in zip(matrix, rhs)]
    for i in range(n):
        j = next(j for j in range(i, n) if m[j][i])
        m[j], m[i] = m[i], m[j]
        m[i] = [x / m[i][i] for x in m[i]]
        for k in range(n):
            if k != i:
                m[k] = [x - m[k][i]*y for x, y in zip(m[k], m[i])]
    return [row[-1] for row in m]


def angular(j):
    """Normalized (D=10) P_j(1+2y) modulo y^3, from the 3-term recurrence."""
    prev = [F(1), F(0), F(0)]
    if j == 0:
        return prev
    cur = [F(1), F(2), F(0)]
    for i in range(1, j):
        xcur = [cur[0], cur[1] + 2*cur[0], cur[2] + 2*cur[1]]
        prev, cur = cur, [((2*i+7)*v - i*w)/(i+7) for v, w in zip(xcur, prev)]
    return cur


def heavy(rows, j, z):
    """Compute z^4 W from P^T W = q where q acts in the trace basis."""
    g = angular(j)
    q = [F(0)]*6
    for family, k, r, a, b in rows:
        # Polynomial division by (1+y)^(k+1) in increasing powers of y.
        crossed = []
        for i in range(r+1):
            crossed.append((-1)**k*g[i] -
                           sum(comb(k+1, i-h)*crossed[h] for h in range(i)))
        for offset, x in [(0, a), (3, b)]:
            weight = x*z**(4-k-r)
            if family == 'U':
                q[offset+1] += weight*g[r]
                q[offset+2] += weight*(-1)**j*crossed[r]
            else:
                q[offset] += weight*(g[r] + crossed[r])
    return solve(zip(*P4), [4*x for x in q])


def verify_channel(rows, index, report):
    start = int(index >= 4)
    j0 = report['J_tail']
    require(report['R'] == index+1 and j0 >= start and (j0-start) % 2 == 0,
            'spin range')
    require(report['L0'] == j0*(j0+7), 'shift')
    tail = report['shifted_coefficients_ascending']
    require(set(tail) == {'C', 'B' if index == 5 else 'delta'}, 'tail test')
    for j in range(start, j0+5, 2):
        # k>=2, k+r<=4. Thus z^4 W has degree <=2 in z. Recover it
        # from three points in the shifted variable v=z-1.
        x, y, z = [heavy(rows, j, m)[index] for m in (1, 2, 3)]
        A = (x-2*y+z)/2
        B, C = y-x-A, x
        delta = 4*A*C-B*B
        require(A == F(report['A']) > 0, 'leading coefficient')
        if j < j0:
            low = report['low_spins'][str(j)]
            require([B, C, delta] == [F(low[k]) for k in ('B', 'C', 'delta')],
                    'low-spin value')
            require(C >= 0 and (B >= 0 or delta >= 0), 'low-spin sign')
        else:
            # The degree in L=J(J+7) is <=0,1,2 for A,B,C respectively
            # since the angular coefficients through r=2 have degree <=r.
            # Three distinct values therefore also fix 4AC-B^2 exactly.
            shift = j*(j+7) - report['L0']
            for key, data in tail.items():
                coeff = list(map(F, data))
                require(1 <= len(coeff) <= 3 and min(coeff) >= 0, 'tail signs')
                val = sum(a*shift**k for k, a in enumerate(coeff))
                require({'B': B, 'C': C, 'delta': delta}[key] == val, 'tail values')


def verify_ir(rows):
    # Evaluate the homogeneous degree-d terms of the regular polynomials
    # with u=1. The coefficient of s^k is the original s^k u^(d-k) term.
    # In this basis the output order is (A_Z3^2, A_Z5, B_1, B_Z3, B_Z5).
    total = [F(0)]*5
    for family, k, r, a, b in rows:
        d = k+r
        samples = []
        for s in range(d+1):
            u = 1 if family == 'U' else -s-1
            h, p = s+u, s*u
            q = h*h-p
            samples.append([-2*a*h*h*p if d == 4 else 0,
                            2*a*h*q if d == 3 else 0,
                            b*h**d, -2*b*p*h**(d-2),
                            -2*b*p*q if d == 4 else 0])
        vandermonde = [[s**i for i in range(d+1)] for s in range(d+1)]
        for i, values in enumerate(zip(*samples)):
            total[i] += solve(vandermonde, values)[k]
    require(total == [1092, 2466, 21017, -9254, -19182], 'IR coefficients')

    # Independently enclose both zetas between a rounded partial sum
    # and that sum plus rounding allowance and the integral tail.
    n, scale = 100000, 10**22
    def bounds(power):
        lo = F(sum(scale // (i**power) for i in range(1, n+1)), scale)
        return lo, lo + F(n, scale) + F(1, (power-1)*n**(power-1))
    l3, h3 = bounds(3)
    l5, h5 = bounds(5)
    a, b, c, e, f = total
    require(c+e*l3+f*l5 < 0, 'B negative')
    lo = (a*l3*l3+b*l5)/(-c-e*h3-f*h5)
    hi = (a*h3*h3+b*h5)/(-c-e*l3-f*l5)
    require(F('0.41361044') < lo < hi < F('0.41361045'), 'quotient')


def main():
    data = json.loads((HERE/'fixed_ratio_certificate.json').read_text(encoding='utf-8'))
    rows = []
    for line in (HERE/'solution.md').read_text(encoding='utf-8').splitlines():
        if line.startswith(('| U |', '| V |')):
            row = [x.strip().replace('−', '-') for x in line.strip('|').split('|')]
            rows.append([row[0], *map(int, row[1:])])
    require(len(rows) == 10 and rows == data['multipliers'], 'multipliers')
    require(all(k >= 2 and r >= 0 and k+r <= 4 for _, k, r, _, _ in rows), 'degree')
    require(len(data['channels']) == 6, 'six channels')
    for i, channel in enumerate(data['channels']):
        verify_channel(rows, i, channel)
    verify_ir(rows)
    print('Verified the table, all six sign checks and 0.41361044 < A/(-B) < 0.41361045.')


if __name__ == '__main__':
    main()
