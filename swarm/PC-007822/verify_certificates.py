"""Small arithmetic checks accompanying the proofs in solution.md.

Uses the Python standard library only. The finite-window conclusions here
use the mode indices in Eq. (9), not a simulated spectrum. The final check
treats the stored Fourier coefficients as exact decimal numbers. It is a
gap check, not a certificate of harmonic equality for the two-band fit.
"""

from fractions import Fraction as F
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


def allowed_bins(cycles, omega):
    """Possible bins in both real components, after continuous Hann projection."""
    b = F(cycles, 1) / omega
    assert b.denominator == 1
    b = int(b)
    forced = {sign * cycles + r for sign in (-1, 1) for r in (-1, 0, 1)}
    assert not forced.intersection({-b, b})
    shifted = {m + r for m in forced.union({-b, b}) for r in (-1, 0, 1)}
    higher = {k for k in shifted if k >= 2*cycles and k % cycles == 0}
    return {"cycles": cycles, "omega": str(omega), "forced": sorted(forced),
            "cyclotron_abs": b, "possible_bins": sorted(shifted),
            "possible_positive_higher_harmonic_bins": sorted(higher)}


def pulse_certificate():
    bad = allowed_bins(4, F(1, 2))
    good = allowed_bins(10, F(2, 5))
    assert bad["possible_positive_higher_harmonic_bins"] == [8]
    assert good["possible_positive_higher_harmonic_bins"] == []
    # m/(m-8) times the coefficient of -(Ax+i Ay) in units of 1/sqrt(5).
    terms = []
    for m in bad["forced"]:
        sign = 1 if m > 0 else -1
        c = F(1, 2) if abs(m) == 4 else F(-1, 4)
        terms.append(F(m, m-8)*c*(1 + F(sign, 2)))
    r = sum(terms)
    assert r == F(217, 2145)
    bad.update({"free_sum_times_sqrt5": str(r),
                "four_cycle_n2_norm": float(r) / (2 * math.pi * math.sqrt(10))})

    # Delta=1, V=cos(G x)+sin(2G x)/2, G=sqrt(2*pi), T=50*pi.
    # The bound squared is 9*lambda^2 * (2/pi) * (1+50*pi)^2.
    # Use 3.14 < pi < 22/7 so even the last comparison is rational.
    lam = F(1, 10**8)
    pi_lo, pi_hi = F(314, 100), F(22, 7)
    upper_squared = 9 * lam**2 * (2 / pi_lo) * (1 + 50 * pi_hi)**2
    threshold = F(379, 10**8)
    assert upper_squared < threshold**2 < F(1, 10**5)**2
    assert 1 - 3*lam > F(1, 2)
    good.update({"lambda": str(lam), "gap_lower": str(1 - 3*lam),
                 "combined_error_strict_upper": float(threshold), "epsilon": 1e-5,
                 "rhs_Eq3_pair": float(lam)*3*math.sqrt(2/math.pi)*(1 + 50*math.pi)})
    return {"four_cycle": bad, "ten_cycle": good}


def multiply(z, w):
    """Complex multiplication with exact rational coordinates."""
    return z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0]


def circle_grid(divisor, degree):
    """Rational points with covering radius <= 1/divisor in angle.

    The parameter t=j/divisor covers [-1,1]. The angle 2*arctan(t) has
    derivative at most 2. Antipodal points cover the second semicircle.
    """
    points = set()
    for j in range(-divisor, divisor+1):
        t = F(j, divisor)
        x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        assert x*x + y*y == 1
        points.update(((x, y), (-x, -y)))
    grid = []
    for point in sorted(points):
        powers = {0: (F(1), F(0))}
        for i in range(1, degree+1):
            c, s = multiply(powers[i-1], point)
            powers[i] = c, s
            powers[-i] = c, -s
        grid.append(powers)
    return grid


def fit_gap_certificate():
    """Prove d_z > 0 along the interpolation to the stored fit in Sec. 5.1."""
    fit = json.loads((HERE / "theorem3a_exact.json").read_text(), parse_float=F)
    modes = fit["modes"]
    count = len(modes)
    th = fit["theta_star"]
    assert len(th) == 6 * count == 72
    assert fit["M0_base"] == 4 and fit["is_break"] == F(35, 100)
    # Parameters are ordered by Pauli coordinate, then cos/sin, then mode.
    cc, ss = th[4*count:5*count], th[5*count:]
    base_min = 1 - fit["is_break"]
    derivative_bound = 2 + fit["is_break"] + sum(
        (abs(x) + abs(y)) * (abs(c) + abs(s))
        for (x, y), c, s in zip(modes, cc, ss)
    )
    divisor = 16
    g = circle_grid(divisor, max(abs(m) for mode in modes for m in mode))
    grid_min = None
    for X in g:
        for Y in g:
            z = 3 - X[1][0] - Y[1][0] + fit["is_break"] * X[1][1]
            for (u, v), c, s in zip(modes, cc, ss):
                ca, sa = multiply(X[u], Y[v])
                z += c*ca + s*sa
            if grid_min is None or z < grid_min:
                grid_min = z
    # Bound between nodes by the sum of the partial-derivative bounds.
    # At each k the interpolation in theta is affine.
    lower = min(base_min, grid_min - derivative_bound / divisor)
    assert lower > F(1, 2)
    return {"grid_per_angle": len(g), "angular_cover_radius": str(F(1, divisor)),
            "dz_fitted_grid_min": str(grid_min), "sum_derivative_bound": str(derivative_bound),
            "dz_path_lower": str(lower), "gap_path_lower_decimal": float(2*lower)}


def scalar_check():
    # Section 5: ||d|| >= 7/16, then use the triangle inequality.
    base = F(7, 16)
    amp = F(15, 100)
    scalar_gap = 2 * (base - F(18, 10)*amp)
    target_gap = 2 * (base - F(35, 100))
    assert scalar_gap > 0 and target_gap > 0
    # The lower energy at (0,0) exceeds the upper at (pi,0) for amplitude 1.5.
    assert F(39, 20) - 1 > 0 and (2*F(39, 20) - 1)**2 > 5
    return {"scalar_shift_amp": float(amp), "scalar_gap_lower": float(scalar_gap),
            "broken_inversion_target_gap_lower": float(target_gap),
            "old_amp_indirect_gap_upper": math.sqrt(5) - 2.9}


if __name__ == "__main__":
    data = {"pulse": pulse_certificate(), "fit": fit_gap_certificate(), "scalar": scalar_check()}
    (HERE / "certificates.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Exact mode-support and perturbation checks passed.")
    print("Section 5.1 path gap exceeds 1. Lower bound:", data["fit"]["gap_path_lower_decimal"])
    print("Wrote certificates.json")
