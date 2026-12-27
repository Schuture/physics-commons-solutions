#!/usr/bin/env python3
"""Numerical regression tests for the three review requests. No simulation required."""
import csv
import json
import math
from pathlib import Path
from statistics import mean
import unittest

import numpy as np
from scipy import signal

import analyze_transfer as analysis
import theory
from project_paths import RESULTS
from run_partE_followup import xcorr_asym
from verify_claims import step_errors


def load(name):
    return json.loads(Path(RESULTS, name + ".json").read_text())


BASE = "bp_0.1_200__peak_exc__3.0__4ms"


def avalanche_records(obj):
    """Find records by validity or result keys independently of the updater."""
    if isinstance(obj, dict):
        if obj.get("valid") or "gamma_pred" in obj or "dcc" in obj:
            yield obj
        for val in obj.values():
            yield from avalanche_records(val)
    elif isinstance(obj, list):
        for val in obj:
            yield from avalanche_records(val)


class FitTests(unittest.TestCase):
    def test_direction_and_domain(self):
        predict = analysis.crackling_relation
        self.assertEqual(predict(1.5, 2.0, 2.0), (2.0, 0.0))
        self.assertEqual(predict(2.0, 1.5, 1.0), (0.5, 0.5))
        self.assertEqual(predict(1.5, 2, 2.25), (2.0, 0.25))
        for alpha, tau in [(1, 2), (1.05, 2), (0.95, 2), (2, 1),
                           (math.nan, 2), (2, math.inf)]:
            self.assertTrue(all(map(math.isnan, predict(alpha, tau, 1))))
        pred, dcc = predict(1.5, 2.0, math.nan)
        self.assertEqual(pred, 2.0)
        self.assertTrue(math.isnan(dcc))

    def test_conditional_fit_and_marginal_assignment(self):
        # Deterministic conditional size D^2. The finite, gapped marginals
        # need not be power laws. Test the direction of both code paths.
        levels = np.arange(2, 10)
        d = np.repeat(levels, np.rint(3000 / levels**2).astype(int))
        fit = analysis.avalanche_metrics(d**2, d, {})
        self.assertAlmostEqual(fit["gamma_fit"], 2.0)
        self.assertAlmostEqual(fit["gamma_pred"] * (fit["alpha"] - 1), fit["tau"] - 1)
        self.assertAlmostEqual(fit["dcc"], abs(fit["gamma_pred"] - 2))

    def test_field_leads_at_negative_lag(self):
        # Compare FFT implementation with explicit overlap-normalized products.
        x = np.array([0, 2, 5, 0, 3, 1, 6, 2, 1], dtype=float)
        y = np.array([4, 2, 0, 3, 1, 6, 2, 1, 0], dtype=float)
        r = xcorr_asym(x, y, max_lag=3)
        for k in (1, 2, 3):
            direct = np.mean((x[k:] - x.mean()) * (y[:-k] - y.mean()))
            self.assertAlmostEqual(r[3 - k], direct / (x.std() * y.std()))

    def test_causal_startup(self):
        x = np.full(1000, 80.)
        for mode in ("syn_40", "bp_causal_4_40"):
            steady = analysis.apply_filter_1d(x, mode)
            zero = analysis.apply_filter_1d(x, mode, initial="zero")
            self.assertLess(np.ptp(steady), 1e-9)
            self.assertGreater(np.ptp(zero), 1.0)

    def test_single_mode_acf(self):
        # The closed form must solve the covariance recursion, even at
        # the removable singularity m=a. Swap poles only after normalizing.
        k = np.arange(31)
        for m, a in [(0., .85), (.85, .9), (.95, .95), (.99, .9)]:
            c = theory.ar1_exp_filter_acf(k, m, a)
            expected = a * c[:-1] + (1 - a)**2 * m**k[1:] / (1 - a*m)
            np.testing.assert_allclose(c[1:], expected, atol=1e-13, rtol=0)
            swapped = theory.ar1_exp_filter_acf(k, a, m)
            np.testing.assert_allclose(c / c[0], swapped / swapped[0], atol=1e-13, rtol=0)

    def test_independent_exceedance(self):
        self.assertAlmostEqual(theory.thresholded_bivariate_exceedance_ratio(0.0, 3.0), 1.0)


class RecordTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.A = load("partA_msweep")
        cls.B = load("partB_controls")
        cls.C = load("partC_convergence")
        cls.D = load("partD_lif2d")
        cls.E = load("partE_followup")
        cls.F = load("partF_thm2b_limits")
        cls.ms = [0, 0.85, 0.90, 0.95, 0.98, 0.99, 0.995]
        cls.groups = {m: [r for r in cls.A if r["meta"]["m_target"] == m] for m in cls.ms}

    def check_relation(self, d):
        a, t, g = d["alpha"], d["tau"], d["gamma_fit"]
        p, delta = d["gamma_pred"], d["dcc"]
        available = math.isfinite(a) and math.isfinite(t) and a > 1.05 and t > 1
        if available:
            # Cross-multiply instead of using the production helper.
            self.assertAlmostEqual(p * (a - 1.0), t - 1.0, places=12)
        else:
            self.assertTrue(math.isnan(p))
        if available and math.isfinite(g):
            self.assertAlmostEqual(delta, abs(g - p), places=12)
        else:
            self.assertTrue(math.isnan(delta))

    def test_all_predictions_and_mismatches(self):
        for part, count in [(self.A, 558), (self.B, 356), (self.C, 159), (self.D, 96)]:
            records = list(avalanche_records(part))
            self.assertEqual(len(records), count)
            for d in records:
                self.check_relation(d)
        self.assertEqual(len(self.C["T_conv"]), 10)
        for r in self.C["T_conv"]:
            for prefix in ("lfp_aval_", "spk_aval_"):
                self.check_relation({k[len(prefix):]: v for k, v in r.items() if k.startswith(prefix)})

    def test_fit_table_and_exclusions(self):
        roots = {"partA_msweep.json": self.A, "partB_controls.json": self.B,
                 "partC_convergence.json": self.C, "partD_lif2d.json": self.D}
        with Path(RESULTS, "crackling.csv").open(newline="") as f:
            entries = list(csv.DictReader(f))
        self.assertEqual(len(entries), 1189)
        self.assertEqual(len({(d["file"], d["path"], d["prefix"]) for d in entries}), 1189)
        self.assertEqual(sum(bool(d["gamma_pred"]) for d in entries), 1053)
        self.assertEqual(sum(bool(d["dcc"]) for d in entries), 1035)
        for d in entries:
            source = roots[d["file"]]
            for part in d["path"].strip("/").split("/"):
                source = source[int(part)] if isinstance(source, list) else source[part]
            for key in ("n_aval", "n_gamma_D", "alpha", "tau", "gamma_fit", "gamma_pred", "dcc"):
                value = source[d["prefix"] + key]
                if math.isfinite(value):
                    self.assertEqual(float(d[key]), value)
                else:
                    self.assertEqual(d[key], "")
            self.assertEqual(bool(d["dcc"]), d["status"] == "used")
            if d["formal_ratio"]:
                a, t, r = map(float, (d["alpha"], d["tau"], d["formal_ratio"]))
                self.assertAlmostEqual(r * (a - 1), t - 1, places=12)
                if d["gamma_fit"]:
                    self.assertEqual(float(d["formal_abs_diff"]), abs(r - float(d["gamma_fit"])))
            else:
                self.assertFalse(d["alpha"] and d["tau"] and float(d["alpha"]) != 1)

    def test_lif_diagnostic_copies(self):
        self.assertEqual(set(self.F["partD_diagnostics"]), {r["tag"] for r in self.D})
        checked = 0
        for r in self.D:
            for proxy, key in zip(("spike_lfp", "abs_curr", "net_curr"), ("spk", "abs", "net")):
                for kernel, suffix in (("no_overlap", "tile"), ("unscreened_1r", "1r")):
                    d = r["lfp_thr"][proxy][kernel]["bp01_200_3SD"].get("dcc")
                    copy = self.F["partD_diagnostics"][r["tag"]][f"dcc_{key}_{suffix}"]
                    self.assertTrue(d == copy or (math.isnan(d) and math.isnan(copy)))
                    checked += 1
        self.assertEqual(checked, 42)

    def test_seed_means(self):
        self.assertEqual([len(rs) for rs in self.groups.values()], [3, 2, 2, 3, 2, 3, 2])
        grid = lambda r: r["spikes"]["raster64_grid"]["aval_4ms"]
        field = lambda r: r["lfp_thr"]["unscreened_1r"][BASE]
        tile = lambda r: r["lfp_thr"]["no_overlap"][BASE]
        for get, expected in [
            (grid, [.23293, .21469, .13604, .08571, .05824, .04032, .03272]),
            (field, [1.22416, .87843, .82539, .84230, .91494, 1.10031, .91447]),
            (tile, [math.nan, math.nan, .88567, .19591, .05315, .06234, .05621]),
        ]:
            actual = [mean(get(r)["dcc"] for r in self.groups[m]) for m in self.ms]
            np.testing.assert_allclose(actual, expected, rtol=0, atol=5.1e-6, equal_nan=True)
        # Averaging the signed disagreements first would understate this DCC.
        gaps = [grid(r)["gamma_pred"] - grid(r)["gamma_fit"] for r in self.groups[0.995]]
        self.assertLess(abs(mean(gaps)), mean(map(abs, gaps)))

    def test_sensitivity_controls_and_convergence(self):
        r = next(r for r in self.A if r["tag"] == "A_m0.950_s41")
        field = r["lfp_thr"]["unscreened_1r"]
        keys = [BASE, BASE.replace("peak_exc", "thr_cross"), "synbp_10_0.1_200__peak_exc__3.0__4ms"]
        np.testing.assert_allclose([field[k]["dcc"] for k in keys],
                                   [.84142, .52756, 1.48359], rtol=0, atol=5.1e-6)
        cases = [(self.B["low_rate"], [1.442, 2.001, 2.384, 1.595]),
                 (self.C["L_conv"], [.722, .666, 1.041, .852, 1.035, 1.318, .749, .342])]
        for rows, numbers in cases:
            vals = [r["lfp_thr"]["unscreened_1r"][BASE]["dcc"] for r in rows]
            np.testing.assert_allclose(vals, numbers, rtol=0, atol=.0005)
        vals = [r["lfp_aval_dcc"] for r in self.C["T_conv"]]
        np.testing.assert_allclose(vals, [.393, .692, .702, .772, .868, .474, .418, .890, .844, .926],
                                   rtol=0, atol=.0005)

    def test_lif_coverage(self):
        recurrent = [r for r in self.D if r["meta"]["JE"] and r["meta"]["dt_ms"] == 0.5]
        self.assertEqual(len(recurrent), 5)
        for proxy, expected in [("spike_lfp", [1.819, 1.909, 2.652, 2.673]),
                                ("abs_curr", [6.676, 11.958]), ("net_curr", [5.697, 6.282])]:
            vals = [r["lfp_thr"][proxy]["unscreened_1r"]["bp01_200_3SD"]["dcc"] for r in recurrent]
            np.testing.assert_allclose([v for v in vals if math.isfinite(v)], expected,
                                       atol=.0005, rtol=0)

    def test_negative_lag_maxima(self):
        for series, expected in [("thm2b_xcorr", [.01199419, .02335518, .02720422]),
                                 ("thm2b_xcorr_steady", [.01191426, .02346536, .02682810])]:
            rows = self.E[series]
            self.assertEqual([r["m"] for r in rows], [0, .85, .90, .95, .99])
            errors = []
            for key, target in zip(("pop_A", "raster64", "sub_640"), expected):
                vals = [(abs(r[f][key]["mr_neg"] - r["m"]), r["m"], f, key)
                        for r in rows for f in ("syn_40", "bp_causal_4_40")]
                self.assertAlmostEqual(max(vals)[0], target, places=7)
                errors.extend(vals)
            self.assertEqual(len(errors), 30)
            self.assertEqual(max(errors)[1:], (.85, "bp_causal_4_40", "sub_640"))
        saved = self.E["thm2b_xcorr"][1]["bp_causal_4_40"]["sub_640"]["mr_neg"]
        self.assertAlmostEqual(saved, .8227957827494857, places=7)

    def test_field_leading_gain(self):
        # Check the saved finite impulse sums directly against the transfer
        # functions evaluated at z^{-1}=m, including the m=0 first tap.
        for name, by_m in self.F["H_at_minv"].items():
            for key, archived in by_m.items():
                m = float(key)
                if name == "syn_40":
                    a = np.exp(-2 / 40)
                    expected = (1 - a) / (1 - a*m)
                else:
                    edges = [float(x) for x in name.split("_")[-2:]]
                    sos = signal.butter(2, edges, fs=500, btype="bandpass", output="sos")
                    v = np.array([1.0, m, m**2])
                    expected = np.prod((sos[:, :3] @ v) / (sos[:, 3:] @ v))
                self.assertAlmostEqual(archived, expected, places=8)

    def test_step_targets(self):
        errors = step_errors(self.groups, self.E["high_snr_perturb"])
        np.testing.assert_allclose(errors["none"], [9.4, 14.2, 9.2, 6.7], atol=.05, rtol=0)
        np.testing.assert_allclose(errors["raster64_grid"], [37.8, 39.1, 37.2, 25.8],
                                   atol=.05, rtol=0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
