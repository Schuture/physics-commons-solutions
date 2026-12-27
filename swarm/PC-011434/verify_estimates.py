#!/usr/bin/env python3
"""Small exact checks for §§3–7. No billiard hypothesis is tested here."""

from fractions import Fraction as F
from math import isclose, log, tanh


def check_exponents():
    p, beta, beta_prime, alpha = 4, F(1, 5), F(1, 4), F(1, 3)
    xi, gamma = F(4, 5), F(1, 25)
    assert 0 < beta < F(1, p)
    assert beta < beta_prime < alpha
    assert alpha * beta < beta_prime  # summability in (6.7)
    weight_gain = xi * (alpha - beta_prime)
    domain_gain = xi * (F(1, p) - beta)
    assert gamma <= min(weight_gain, domain_gain)
    assert 1 - 2 * gamma > 0
    print(f"Weight comparison exponent {weight_gain}, domain exponent {domain_gain}, gamma {gamma}")
    # In (7.4), 3h - g has mass 2 and centered size at most (3+1)r/2.
    assert F(3 + 1, 2) == 3 - 1
    assert isclose(tanh(log(9) / 4), 0.5, abs_tol=1e-15)
    print("Diameter bound log(9), projective contraction factor at most 1/2")


def check_fold(k):
    a, b = F(1, (k + 1) ** 2), F(1, k**2)
    legs = 2 * k**5
    # Each straight leg in the target has increments 1/legs, (b^2-a^2)/2.
    target_length_squared = 1 + (legs * (b**2 - a**2) / 2) ** 2
    variation = legs * (b - a)
    weighted_upper = b * (1 + variation)
    # Constants for the infinite layer sum in §5.3. On this layer
    # J lies in (a,b), and [J]_(1/3) <= (b-a)^(2/3).
    assert b <= 4*a
    assert 2*(1+b-a) <= 4
    assert (b-a)**2 <= 4*b**3
    assert target_length_squared <= 17
    assert variation == F(2 * k**3 * (2*k + 1), (k + 1)**2)
    assert weighted_upper <= 5
    print(f"{k:4}  {float(variation):15.6f}  {float(weighted_upper):17.6f}")


def perimeter(rectangles):
    """Input rectangles have disjoint closures in each list."""
    return sum(2 * (right - left + height) for left, right, height in rectangles)


def area(rectangles):
    return sum((right - left) * height for left, right, height in rectangles)


def intersection_area(a, b):
    # All rectangles have their lower edge on the x-axis.
    return sum(max(0, min(x2, z2) - max(x1, z1)) * min(y, w)
               for x1, x2, y in a for z1, z2, w in b)


def check_domains(n):
    # Squares of side 2^(-j-2), lower left corner (2^(-j), 0).
    d = [(F(1, 2**j), F(5, 2**(j+2)), F(1, 2**(j+2)))
         for j in range(1, n+1)]
    scale, shift = F(3, 4), F(1, 2**(n+3))

    def inverse(offset):
        return [((x1-offset)/scale, (x2-offset)/scale, h)
                for x1, x2, h in d]

    e1, e2 = inverse(0), inverse(shift)
    for rectangles in (d, e1, e2):
        assert all(0 < l < r < 1 and 0 < h < 1 for l, r, h in rectangles)
        assert all(a[0] > b[1] for a, b in zip(rectangles, rectangles[1:]))
        assert sum(h > shift for _, _, h in rectangles) == n
    p = perimeter(d)
    assert p == 1 - F(1, 2**n)
    loss = area(e1) + area(e2) - 2 * intersection_area(e1, e2)
    ratio_p = scale * perimeter(e1) / p
    ratio_loss = scale * loss / (shift * p)
    assert perimeter(e1) == perimeter(e2)
    assert ratio_p == F(7, 8) and ratio_loss == F(1, 2)
    print(f"{n:4}  {str(ratio_p):>18}  {str(ratio_loss):>22}")


def main():
    check_exponents()
    print("Fold in (3.1)")
    print("   k              V_k        b*(1+V_k)")
    for k in (4, 16, 64, 128):
        check_fold(k)
    print("Shrinking squares in §5.3")
    print("   J   w*Per(E_i)/Per(D)   w*area(diff)/(h*Per(D))")
    for n in (1, 8, 32, 128):
        check_domains(n)
    print("All model checks passed.")


if __name__ == "__main__":
    main()
