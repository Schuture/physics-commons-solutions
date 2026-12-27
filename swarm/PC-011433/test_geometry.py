"""Small deterministic checks for the geometric steps in solution.md.

Run with python3 -B test_geometry.py in the submission directory.
"""

import itertools
import math
import unittest

from verify_billiards import (
    DriveBeltStadium,
    cusp_excursion_time,
    quadrature_correlation,
    smooth_bump,
)

import numpy as np


def state(a, angle, angular_momentum):
    p = np.array([math.cos(angle), math.sin(angle)])
    return a * p + angular_momentum * np.array([p[1], -p[0]]), p


class GeometryTests(unittest.TestCase):
    def test_diameter_box_edges(self):
        # Times include the first return, odd and even numbers of reflections.
        # Exercise both signs at all edges, without using the disk propagator.
        for R, r, phi in (
            (1.0, 0.3, math.pi / 2 + 1.0e-4),
            (2.0, 0.1, math.pi - 1.0e-4),
            (0.75, 0.749, 2.5),
            (1.0, 0.3, 2.5),
        ):
            table = DriveBeltStadium(R, r, phi)
            alpha = phi - math.pi / 2
            c1 = alpha * R / 16
            for m in (1, 2, 7, 30):
                t = 2 * m * R
                for core in (False, True):
                    a, beta, z = (
                        (R / 3, alpha / 4, 0.5) if core else (3 * R / 4, 3 * alpha / 4, 1.0)
                    )
                    for sa, sb, sl, direction in itertools.product((-1, 1), repeat=4):
                        q, p = state(
                            sa * a, direction * math.pi / 2 + sb * beta, sl * z * c1 * R / t
                        )
                        q1, p1, hits, other, err = table.flow_one(q, p, t)
                        self.assertEqual(hits, m)
                        self.assertFalse(other)
                        self.assertLess(err, 1.0e-11 * R)
                        if core:
                            self.assertAlmostEqual(
                                float(table.eval_fm(q, p, t, c1)), 1.0, places=11
                            )
                            self.assertAlmostEqual(
                                float(table.eval_fm(q1, p1, t, c1)), 1.0, places=11
                            )

    def test_all_boundary_pieces(self):
        # A solver which silently used the large disk for every launch would
        # fail the small-cap and two tangent-midpoint cases.
        table = DriveBeltStadium()
        for impact, normal in (
            (np.array([-table.R, 0.0]), np.array([-1.0, 0.0])),
            (np.array([table.d + table.r, 0.0]), np.array([1.0, 0.0])),
            ((table.pR_top + table.pr_top) / 2, table.n_top),
            ((table.pR_bot + table.pr_bot) / 2, table.n_bot),
        ):
            length = np.linalg.norm(impact)
            p0 = impact / length
            reflected = p0 - 2 * np.dot(normal, p0) * normal
            q1, p1, n, other, _ = table.flow_one(np.zeros(2), p0, length + 0.01)
            self.assertEqual(n, 1)
            self.assertEqual(other, impact[0] > 0)
            np.testing.assert_allclose(p1, reflected, atol=1.0e-12, rtol=0)
            np.testing.assert_allclose(q1, impact + 0.01 * reflected, atol=1.0e-12, rtol=0)

    def test_polygon_core(self):
        # Two different rotation numbers for s=5 check the ordering of vertices.
        for s, j in ((3, 1), (4, 1), (5, 1), (5, 2)):
            R = 1.25
            margin = 0.1
            table = DriveBeltStadium(R, 0.4, math.pi * (1 - 1 / s) + margin)
            psi = math.pi / 2 - j * math.pi / s
            h = R * math.cos(psi)
            L0 = R * math.sin(psi)
            c_star = h * h * min(margin / 16, 1 / (12 * math.tan(psi)))
            theta0 = math.pi / s + psi
            hits = 17 * s
            t = 2 * hits * h
            for a, b, sign_L in itertools.product((-1, 1), repeat=3):
                q, p = state(a * h / 3, theta0 + b * margin / 4, L0 + sign_L * c_star / (2 * t))
                q1, p1, n, other, err = table.flow_one(q, p, t)
                self.assertFalse(other)
                self.assertEqual(n, hits)
                self.assertLess(err, 1.0e-10)
                self.assertLess(abs(np.dot(q1, p1)), h / 2)
                self.assertLess(
                    abs(math.remainder(math.atan2(p1[1], p1[0]) - theta0, 2 * math.pi)), margin / 2
                )

    def test_cutoff_transition(self):
        for b in (0.75, 1.0):
            x = np.linspace(0.5, b, 65)
            total = smooth_bump(x, 0.5, b) + smooth_bump(0.5 + b - x, 0.5, b)
            np.testing.assert_allclose(total, np.ones_like(x), atol=1.0e-14, rtol=0)

    def test_rescale_table_and_time(self):
        # A common length and time rescaling preserves the normalized
        # correlation. The quadrature function returns time times correlation.
        base = DriveBeltStadium()
        for m in (1, 3, 640):
            reference = quadrature_correlation(base, m, 32)
            for scale in (0.2, 3.75):
                table = DriveBeltStadium(scale * base.R, scale * base.r, base.phi)
                value = quadrature_correlation(table, m, 32)
                self.assertAlmostEqual(value / scale, reference, places=13)

    def test_direct_integral(self):
        # Check §5.1 by integrating f and its product directly in (a,beta,L).
        # Track individual rays to time t without using the overlap formula,
        # the analytic mean, or the angular recurrence.
        table = DriveBeltStadium()
        R, alpha = table.R, table.alpha
        c1 = alpha * R / 16
        nodes, weights = np.polynomial.legendre.leggauss(16)

        def grid(inner, outer):
            ends = np.array([-outer, -inner, inner, outer])
            halves = np.diff(ends) / 2
            mids = (ends[:-1] + ends[1:]) / 2
            return (mids[:, None] + np.outer(halves, nodes)).ravel(), np.outer(
                halves, weights
            ).ravel()

        a, wa = grid(R / 2, 3 * R / 4)
        beta, wb = grid(alpha / 2, 3 * alpha / 4)
        a, beta = (x.ravel() for x in np.meshgrid(a, beta, indexing="ij"))
        w = np.outer(wa, wb).ravel()
        # Reflection in the horizontal axis exchanges the two windows.
        p0 = np.column_stack([-np.sin(beta), np.cos(beta)])
        for m in (1, 3):
            t = 2 * m * R
            limit = c1 * R / t
            mean = product = 0.0
            for L, wl in zip(*grid(limit / 2, limit)):
                q = a[:, None] * p0 + L * np.column_stack([p0[:, 1], -p0[:, 0]])
                p = p0.copy()
                f = table.eval_fm(q, p, t, c1)
                left = np.full(len(q), t)
                for _ in range(m):
                    b = (p * q).sum(axis=1)
                    tau = -b + np.sqrt(b * b + R * R - (q * q).sum(axis=1))
                    self.assertTrue(np.all((tau > 0) & (tau < left)))
                    q += tau[:, None] * p
                    left -= tau
                    self.assertTrue(np.all(np.abs(np.arctan2(q[:, 1], q[:, 0])) > table.theta_join))
                    p -= (2 * (q * p).sum(axis=1) / R**2)[:, None] * q
                    p /= np.linalg.norm(p, axis=1)[:, None]
                q += left[:, None] * p
                self.assertLess(np.max(np.linalg.norm(q, axis=1)), R)
                g = table.eval_fm(q, p, t, c1)
                mean += wl * (w @ f)
                product += wl * (w @ (f * g))
            scale = 1 / (math.pi * table.area)
            direct = t * (scale * product - (scale * mean) ** 2)
            self.assertLess(abs(direct - quadrature_correlation(table, m, 64)), 3e-9)

    def test_straight_unfolding(self):
        # Check the known comparison case in §3 by explicitly reversing
        # vertical velocity at each flat hit, including the orbit with vx=0.
        length, R = 2.7, 0.8
        for m in (1, 3, 8):
            T = 4 * m * R
            for i, j, k, direction in itertools.product((-1, 1), (-1, 1), (-1, 0, 1), (-1, 1)):
                x, y = length / 2 + i * length / 6, j * R / 3
                vx = k * length / (24 * T)
                vy = direction * math.sqrt(1 - vx * vx)
                unfolded = (y + R + vy * T) % (4 * R)
                folded = R - abs(unfolded - 2 * R)
                left = T
                for _ in range(2 * m):
                    wall = math.copysign(R, vy)
                    dt = (wall - y) / vy
                    self.assertTrue(0 < dt < left)
                    x, y, vy, left = x + vx * dt, wall, -vy, left - dt
                    self.assertTrue(0 < x < length)
                x, y = x + vx * left, y + vy * left
                self.assertAlmostEqual(y, folded, places=12)
                self.assertLess(abs(x - length / 2), length / 4)
                self.assertLess(abs(y), R / 2)

    def test_symmetric_cusp_midpoint(self):
        # Direct solution for an excursion with just two mirror-image hits.
        # After the first half-chord the horizontal speed is 2d/(1+d^2).
        def f(x):
            return math.exp(-1 / x)

        def derivative(x):
            return f(x) / x**2

        x, mouth = 0.35, 0.6
        time, hits, _ = cusp_excursion_time(f, derivative, mouth, x, inflection=0.5)
        d = derivative(x)
        self.assertEqual(hits, 2)
        self.assertAlmostEqual(time, 2 * f(x) + (mouth - x) * (1 + d * d) / d, places=13)


if __name__ == "__main__":
    unittest.main()
