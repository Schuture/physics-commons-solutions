"""Independent exact checks for CERTIFICATE.md, using only the Python standard library.

The first two checks are rational arithmetic. The third only compares
recorded numerical data to the hypotheses of the analytic continuation
bound. It is not an interval validation of the South Pole shooting.
"""
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path


def cosh_log(n):
    return (n + F(1, n))/2


def sinh_log(n):
    return (n - F(1, n))/2


def cut_example():
    # Normalized actions I/(4 pi^2) are (real,imaginary) pairs.
    N = 1024
    final_radius = cosh_log(N)
    final_velocity = sinh_log(N)
    assert final_radius**2 - final_velocity**2 == 1
    totals, radii, scalar_ratios = [], [], []
    for n in (N-2, N-1):
        C = cosh_log(n)
        S = sinh_log(n)
        assert C*C - S*S == 1
        leg_a = (C**3 - 1, F(0))
        leg_h = (-C**3, S**3)
        leg_d = (F(0), final_velocity**3 - S**3)
        total = tuple(sum(parts) for parts in zip(leg_a, leg_h, leg_d))
        assert total == (-1, final_velocity**3)
        totals.append(total)
        radii.append(S)
        # chi_h / chi in the m^2=2 linear test-field example.
        scalar_ratios.append((1/(1+C), -final_velocity/(1+C)))
    assert 0 < radii[0] < radii[1] < final_radius
    assert totals[0] == totals[1] and scalar_ratios[0] != scalar_ratios[1]
    print("Same pure dS final radius", final_radius, "and identical total action")
    print("Distinct EAdS radii", *radii)
    print("Distinct linear field ratios at the same two cuts")


def outer_sector():
    # All inequalities are rounded outwards. See solution.md §3.2
    # for the regular ODE and CERTIFICATE.md for the continuation argument.
    r = F(7, 50)
    assert sum(F(2**j, factorial(j)) for j in range(6)) > 1/r  # exp(-2) < r
    length = 2*r
    Umin, Umax, Pmax, Qmax = F(45,100), F(55,100), F(15), F(16)
    Dmax, Tmax = F(21), F(9)
    assert (4*Pmax + r*Qmax)/3 < Dmax
    assert 1/Umin**2 + r**2*(Dmax**2 + F(20,9)*Pmax**2)/6 < Tmax
    assert r**6*Tmax < F(1,10000)
    # Re sqrt(1+z^6 T)>0 on this disk, so |1+sqrt|>1, |S|<9.
    Smax = Tmax
    dU = length*3*r**5*Smax*Umax
    dP = length*Qmax
    dQ = length*27*r**4*Smax*Dmax
    assert dU < F(1,1000) and dP < F(9,2) and dQ < F(3,5)
    assert F(48,100)-dU > Umin and F(50,100)+dU < Umax
    assert 9-dP > 0 and 10+dP < Pmax
    assert 12-dQ > 0 and 14+dQ < Qmax
    print("Exact segment bounds for |delta U|, |delta P|, |delta Q|:", dU, dP, dQ)


def compare_shot():
    path = Path(__file__).with_name("data_two_legs.json")
    # Parse the printed decimals exactly. Their physical accuracy remains numerical.
    data = json.loads(path.read_text(encoding="utf-8"), parse_float=F)
    shot = data["shot"]["outer_initial_data"]
    assert 0 < shot["z0"] < F(7,50) and shot["h"][0] > 0
    for key, low, high in (("U", F(48,100), F(50,100)), ("P", 9, 10), ("Q", 12, 14)):
        norm2 = sum(x*x for x in shot[key])
        assert low**2 < norm2 < high**2
        print(f"Numerical initial |{key}| = {float(norm2)**0.5:.8g} in ({low}, {high})")


if __name__ == "__main__":
    cut_example()
    outer_sector()
    compare_shot()
