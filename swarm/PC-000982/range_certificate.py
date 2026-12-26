"""Exact rational counterexample for the inference discussed in section 4.4.

Run with Python's standard library. For each of the three data rows, two
affine force fields have identical on-resonance profiles in all three
components, but opposite nonzero drift coefficients. These are illustrative
local systems, with no assumption that either is a physical Kerr model.
"""
from fractions import Fraction as Q
import json
from pathlib import Path


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def check_ranges():
    src = Path(__file__).resolve().parent / "data/pc000982_science_results.json"
    rows = json.loads(src.read_text(), parse_float=Q)["resonance_2609_flux_ranges"]
    if [row["resonance"] for row in rows] != ["3:1", "2:1", "3:2"]:
        raise ValueError("Unexpected table rows.")
    F, w = (-1, -1, -1), (-1, 0, 0)
    alpha = dot(w, F)
    for row in rows:
        percents = tuple(row[key] for key in ("energy_percent", "Lz_percent", "Q_percent"))
        R = [x/200 for x in percents]
        if not all(0 < x < 1 for x in R):
            raise ValueError("This example needs a sign-preserving sinusoid.")
        eta = R[0]
        g = [-x/(2*eta) for x in R]
        c = dot(w, g)
        for sign in (1, -1):
            B = [(sign*gi, 0, 0) for gi in g]
            h = [dot(gradient, F) for gradient in B]
            d = dot(w, h)
            for i in range(3):
                # At J = 0 the force is F_i + k_i cos(chi) for every chi.
                k = 2*eta*(g[i] + dot(B[i], (0, 0, 0)))
                if k != -R[i]:
                    raise ArithmeticError("On-resonance profiles disagree.")
                low, high = sorted((abs(F[i]-k), abs(F[i]+k)))
                if 200*(high-low)/(high+low) != percents[i]:
                    raise ArithmeticError("Peak-to-trough normalization changed.")
                # Work in units of 2*pi. The real single mode has s=1.
                action = dot(B[i], g)
                feedback = -(h[i]*c + g[i]*d)/alpha
                C_scaled = (action + feedback)/abs(alpha)
                if C_scaled != -sign*R[i]/(4*eta):
                    raise ArithmeticError("Coefficient mismatch.")
        print(row["resonance"], "equal profiles, opposite C_E/(2*pi) = -1/4 and +1/4")


if __name__ == "__main__":
    check_ranges()
