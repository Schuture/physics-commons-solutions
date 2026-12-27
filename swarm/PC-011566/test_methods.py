"""Small regression cases that exercise nonempty bands and rejected energies."""
import math
import os
import unittest

os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
import numpy as np

import analyze_tls_v2 as modes
import dw_micro_analysis as paths


class TestMethods(unittest.TestCase):
    def setUp(self):
        self.s = modes.scales(0.0156, 300.0)
        self.spectrum = dict(A4_dof=1.1e-5, w_D=14.0, rho=0.58, w_fit_hi=2.8,
                             f_c_band_per_u0=2.0)
        self.lo = self.s["E_thr"]/2
        self.hi = self.s["E_thr"]

    def test_repeated_sign_and_configuration(self):
        # Reversal is the same mode, but a different configuration is separate.
        z = np.array([[1., 0.], [-1., 0.], [0., 1.], [1., 0.]])
        rows = [dict(cfg=c) for c in (0, 0, 0, 1)]
        keep, rep, _ = modes.dedup(rows, z)
        self.assertEqual(keep, [0, 2, 3])
        self.assertEqual(rep, [0, 0, 2, 3])

    def test_wedge_normalization(self):
        # Four in the frequency interval, one band hit. The extra hit
        # above the frequency interval and a repeated hit must not count.
        cfg = dict(w_D=10., w_T1=2., N=500, rho=0.58, e_IS=1.,
                   M_over_rho=1., n_neg=0)
        z = np.eye(5)[[0, 1, 2, 3, 4, 0]]
        rows = [dict(cfg=0, seed=i, omega_h=1., below_T1=True, chi=100.,
                     in_I=(i != 4), in_band=i in (0, 4, 5),
                     old_x=1., old_chi=100., x=(1.68 if i in (0, 4, 5) else 1.),
                     x_fd=1., old_success=True)
                for i in range(len(z))]
        e = modes.spectral_summary("example", 1, [cfg], rows, z, z)
        self.assertEqual((e["n_unique"], e["n_in_I"], e["n_band_in_I"]), (5, 4, 1))
        width = math.sqrt(3) - math.sqrt(8/3)
        area = width*(0.16**2-0.04**2)/2
        expected = math.sqrt(3)*0.08*(1/area)/(4/0.12)
        self.assertAlmostEqual(e["f_c_band_per_u0"]*0.08, expected)

    def test_domain(self):
        for edge in (self.s["W"], 1.01*self.s["W"], self.s["Delta_min"]):
            with self.assertRaises(ValueError):
                modes.density_factors(self.spectrum, self.s, edge)
        with self.assertRaises(ValueError):
            modes.prediction_bin(self.spectrum, self.s, self.lo, self.s["W"])
        with self.assertRaises(ValueError):
            modes.prediction_bin(dict(self.spectrum, w_D=4.), self.s, self.lo, self.hi)
        # A small but positive logarithm stays small, with no imposed floor.
        valid = modes.density_factors(self.spectrum, self.s, self.s["W"]/1.01)
        self.assertAlmostEqual(valid["log_WE"], math.log(1.01))

    def test_positive_bin(self):
        # A synthetic nonzero f makes energy mismatches visible even when
        # the real sample has an empty numerator at every preparation.
        result = modes.prediction_bin(self.spectrum, self.s, self.lo, self.hi)
        count = 4000
        e = self.lo + (np.arange(count)+0.5)*(self.hi-self.lo)/count
        log_we = np.log(self.s["W"]/e)
        w0 = (0.0156*300*log_we/2)**(1/3)
        predicted = 0.58*1.1e-5*w0**4 * (2*w0/14) * np.log(2*e/self.s["Delta_min"])
        expected = np.mean(predicted/(6*0.0156*log_we**2))
        self.assertGreater(expected, 0)
        self.assertAlmostEqual(result["n0_band"]/expected, 1, places=8)

    def test_missing_support(self):
        for slope in (None, 0.0):
            spec = dict(self.spectrum, f_c_band_per_u0=slope)
            result = modes.prediction_bin(spec, self.s, self.lo, self.hi)
            self.assertEqual(result["n0_band"], slope)

    def test_half_open_bin_and_filter(self):
        dmin = self.s["Delta_min"]
        basic = dict(gap500=self.lo, weight500=0.8, dE=self.hi, gap_detilt500=dmin)
        rows = [basic, dict(basic, gap500=self.hi), dict(basic, dE=self.hi+1e-5),
                dict(basic, gap_detilt500=0.5*dmin), dict(basic, weight500=0.05)]
        self.assertEqual(paths.count_bin(rows, self.lo, self.hi, dmin),
                         dict(gap_only=4, screened=2, after_cutoff=1))


if __name__ == "__main__":
    unittest.main()
