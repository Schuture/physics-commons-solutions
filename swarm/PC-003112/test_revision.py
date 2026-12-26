"""Small independent consistency and rejection tests. No certificate is edited."""
import json
import unittest
from types import SimpleNamespace

import rational_checks as rc  # limits library threads first
import cert_core as cc
import lemma4_exact
import numpy as np
import sympy as sp


SCHEDULE = json.loads((rc.HERE / "schedule.json").read_text())


def matrix(row):
    """Convert the checker integer layout to a numeric Hermitian matrix."""
    row = np.asarray(row, dtype=float)
    m = np.diag(row[:4]).astype(complex)
    m[rc.TRIU] = row[4:10] + 1j*row[10:]
    return m + np.triu(m, 1).conj().T


class CertificateTests(unittest.TestCase):
    def test_missing_archive(self):
        for index in rc.RESTORED:
            name = f"slice_{index:02d}.npz"
            files = [p for p in rc.HERE.glob("slice_*.npz") if p.name != name]
            subset = SimpleNamespace(glob=lambda pattern: files)
            with self.assertRaisesRegex(AssertionError, name):
                rc.inventory(subset, SCHEDULE)

    def test_endpoint_gap(self):
        schedule = list(SCHEDULE)
        schedule[26] = dict(schedule[26], r_lo="0.195000000000001")
        with self.assertRaises(AssertionError):
            rc.inventory(rc.HERE, schedule)

    def test_cap_too_small(self):
        schedule = list(SCHEDULE)
        schedule[0] = dict(schedule[0], ec="0.3999")
        with self.assertRaises(AssertionError):
            rc.inventory(rc.HERE, schedule)

    def test_damaged_witness(self):
        sl = SCHEDULE[2]
        coords, h = rc.mesh(sl)
        dirs = rc.axes_for(sl["poly"], [(rc.dec(sl["axy"]), rc.dec(sl["bz"]))])
        with np.load(rc.HERE/"slice_02.npz", allow_pickle=False) as f:
            data = {name: f[name] for name in f if name.endswith("_0")}

        def check(record):
            rc.check_vertex(sl, coords[0], h[0], dirs, record, 0)

        check(data)
        sig = data["sig_0"].copy()
        sig[0, 0] = -1e-3
        with self.assertRaises(AssertionError):
            check(dict(data, sig_0=sig))
        signs = data["S_0"].copy()
        signs[data["sig_0"][:, :4].sum(axis=1).argmax(), 0] ^= 128
        with self.assertRaisesRegex(AssertionError, "moment bound"):
            check(dict(data, S_0=signs))
        r = data["R0_0"].copy()
        r[0] += 1e-3
        with self.assertRaisesRegex(AssertionError, "matrix bound"):
            check(dict(data, R0_0=r))

    def test_schur_pivots_vs_exact_minors(self):
        # Compare the integer update with Sylvester's criterion in SymPy.
        rng = np.random.default_rng(717)
        counts = [0, 0]
        for _ in range(16):
            row = rng.integers(-4, 5, size=16).tolist()
            for i in range(4):
                row[i] += 12
            m = sp.Matrix(4, 4, lambda i, j: row[i] if i == j else 0)
            for k, (i, j) in enumerate(zip(*rc.TRIU)):
                m[i, j] = row[k+4] + sp.I*row[k+10]
                m[j, i] = row[k+4] - sp.I*row[k+10]
            for shift in (0, 4, 10):
                z = m - shift*sp.eye(4)
                expected = all(z[:k,:k].det() > 0 for k in (1, 2, 3, 4))
                counts[int(expected)] += 1
                try:
                    rc.positive4(row, shift)
                except AssertionError:
                    self.assertFalse(expected)
                else:
                    self.assertTrue(expected)
        self.assertGreater(min(counts), 0)

    def test_integer_targets_vs_matrix_products(self):
        # Compare both kinds of vertex and both sets of directions, including
        # complex z, against the separate block construction in cert_core.py.
        for i in (0, *rc.RESTORED, 60):
            sl = SCHEDULE[i]
            coords, h2 = rc.mesh(sl)
            with np.load(rc.HERE/f"slice_{i:02d}.npz", allow_pickle=False) as data:
                for v in (0, len(coords)-1):
                    x, y = coords[v]
                    rotation = rc.rotation(data[f"U_{v}"])
                    ur, ui, unorm = rotation
                    u = (ur.astype(float) + 1j*ui.astype(float)) / float(unorm)**.5
                    raw, _ = cc.make_M_raw(
                        x/rc.D, y/rc.D, h2[v]**.5/rc.D, sl["kind"], float(sl["r_hi"]),
                        float(sl["r_lo"]), mu=float(sl.get("mu", 0)), ec=float(sl.get("ec", 0)))
                    direct = u.conj().T @ raw @ u / np.trace(raw)
                    for endpoint in (rc.isqrt(3*rc.D**2), rc.isqrt(3*rc.D**2)+1):
                        packed, den = rc.target(sl, coords[v], h2[v], rotation, endpoint)
                        self.assertTrue(all(type(k) is int for k in packed.flat))
                        self.assertIs(type(den), int)
                        rebuilt = sum(np.kron(p, matrix(row)/float(den)) for p, row in
                                      zip((cc.I2, cc.SX, cc.SY, cc.SZ), packed)) / 2
                        np.testing.assert_allclose(rebuilt, direct, atol=2e-15, rtol=0)

    def test_integer_lemma_counts(self):
        table = [lemma4_exact.certify(*s) for s in lemma4_exact.used_specs(SCHEDULE)]
        self.assertEqual(len(table), 11)
        self.assertEqual(sum(n+p for n, p, _ in table), 2174)
        self.assertEqual(max(d for _, _, d in table), 14)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    unittest.main(verbosity=2)
