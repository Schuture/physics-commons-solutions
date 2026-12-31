"""Unit tests for the scaled-up PC-011566 analysis helpers."""
import math
import os
import unittest

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np

import analyze_scaled as sc


class TestScaledMethods(unittest.TestCase):
    def test_clopper_pearson_and_garwood(self):
        lo, hi = sc.clopper_pearson(0, 100)
        self.assertEqual(lo, 0.0)
        self.assertAlmostEqual(hi, 1.0 - 0.025 ** (1.0 / 100.0), places=8)
        lo2, hi2 = sc.clopper_pearson(5, 100)
        self.assertLess(lo2, 0.05)
        self.assertGreater(hi2, 0.05)
        glo, ghi = sc.garwood_ci(0)
        self.assertEqual(glo, 0.0)
        self.assertAlmostEqual(ghi, -math.log(0.025), places=8)

    def test_exact_delta0_tilted_quartic_double_well(self):
        # Construct an exact symmetric quartic double well V0(s) = 16*Vb*(u*(1-u))^2, u=s/L,
        # then add a linear tilt +c*s so classical asymmetry is nonzero.
        # The avoided-crossing Delta_0 MUST recover the exact symmetric splitting of V0(s)!
        L, Vb, lam = 1.0, 0.15, 0.04
        s = np.linspace(0.0, L, 13)
        u = s / L
        V0 = 16.0 * Vb * (u * (1.0 - u)) ** 2
        dV0 = 32.0 * Vb * u * (1.0 - u) * (1.0 - 2.0 * u) / L
        row_sym = {}
        row_tilt = {}
        tilt = 0.03
        for i in range(13):
            row_sym[f"s{i}"] = float(s[i])
            row_sym[f"V{i}"] = float(V0[i])
            row_sym[f"dV{i}"] = float(dV0[i])
            row_tilt[f"s{i}"] = float(s[i])
            row_tilt[f"V{i}"] = float(V0[i] + tilt * s[i])
            row_tilt[f"dV{i}"] = float(dV0[i] + tilt)
        d0_sym, _, wkb_sym = sc.exact_delta0_and_wkb(row_sym, lam, size=400)
        d0_tilt, _, wkb_tilt = sc.exact_delta0_and_wkb(row_tilt, lam, size=400)
        # Note: endpoint dV[0]=dV[-1]=0 sets boundary slope slightly differently on tilted spline,
        # so check tight agreement (< 3%) and exact analytic WKB action:
        # int_0^L sqrt(2*16*Vb)*u*(1-u) ds = 4*sqrt(2*Vb)*L/6
        wkb_exact = (4.0 * math.sqrt(2.0 * Vb) * L / 6.0) / lam
        self.assertAlmostEqual(wkb_sym, wkb_exact, delta=1e-3)
        self.assertAlmostEqual(d0_sym, d0_tilt, delta=0.03 * d0_sym)

    def test_ji_integral_domain_and_positivity(self):
        spec_d = dict(chi_c_med=300.0, w_D=14.0, rho=0.58, A4_dof=2e-5, w_fit_hi=2.8)
        lam = 0.025
        W = lam * ((lam * 300.0 / 96.0) ** (1.0 / 3.0))
        # Outside domain E_hi >= W must return None
        self.assertIsNone(sc.ji_integral(spec_d, lam, 0.1 * W, 1.0 * W, 1e-4 * W, 1.5))
        self.assertIsNone(sc.ji_integral(spec_d, lam, 1e-4 * W, 0.5 * W, 1e-4 * W, 1.5))
        # Valid domain returns positive density
        res = sc.ji_integral(spec_d, lam, 0.05 * W, 0.70 * W, 1e-4 * W, 1.5)
        self.assertIsNotNone(res)
        self.assertGreater(res["n0_band"], 0.0)


if __name__ == "__main__":
    unittest.main()
