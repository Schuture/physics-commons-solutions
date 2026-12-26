#!/usr/bin/env python3
"""Small checks of the saved records and of the diffusion implementation.

Use the three calculation scripts to regenerate the actual records. This script
also checks a manufactured BVP and directly recomputes wall-site controls.
"""

from pathlib import Path
import json
import math
import numpy as np
from scipy.integrate import quad

import htl_transport_bvp as wall
import local_current as local


HERE = Path(__file__).resolve().parent


def require(test, label):
    if not test:
        raise AssertionError(label)


def test_diffusion():
    # Exact solution n(z)=3-z^2 on [-1,1], satisfying both Robin conditions.
    z = np.linspace(-1, 1, 41)
    D = vw = 0.2
    n = 3 - z * z
    K1, K5 = 2 * np.ones_like(z), np.ones_like(z)
    rate = 0.2 * (1 + z)
    gamma_M = rate * K1 / 2
    S1 = z * z
    S0 = 2 * D - 2 * vw * z + rate * n + 4 * D * z
    sol = wall.solve_diffusion_bvp_fd(z, S0, S1, K1, K5, gamma_M, D, vw)
    np.testing.assert_allclose(sol["nL"], n, rtol=0, atol=2e-12)
    print("Quadratic diffusion solution and Robin conditions passed")


def test_sites():
    sm = wall.sm_top_thermal_masses()
    z = 0.05 * np.array([-2.0, -0.8, -0.6, 0.0, 0.2, 1.0])
    m, mp, mpp, tp, tpp = wall.wall_profile(z, 0.05, 70.0, 0.15)

    def sample(mode="full_mix", sign=1, vw=0.1, mR=sm["mR"]):
        return wall.wall_frame_moments_and_sources(
            z, m, mp, sign * tp, sign * tpp, mpp, 100.0, vw, sm["mL"], mR, mode=mode, reg_mode="all"
        )

    plus, minus = sample(), sample(sign=-1)
    static = sample(vw=0.0)
    equal = sample(mR=sm["mL"])
    equal_ref = sample(mode="sc_htl", mR=sm["mL"])
    for name in wall.REGULATORS:
        for key in ("S0", "S1", "K1", "K5"):
            np.testing.assert_allclose(equal[name][key], equal_ref[name][key], atol=1e-11, rtol=1e-12)
            sign = -1 if key.startswith("S") else 1
            np.testing.assert_allclose(plus[name][key], sign * minus[name][key], rtol=1e-12, atol=1e-11)
            if sign == -1:
                require(np.any(plus[name][key] != 0), "vacuous phase test")
                require(np.all(static[name][key] == 0), "static model source")
    print("Equal thermal masses, phase reversal and zero wall velocity passed")


def test_htl():
    def f(e, p):
        return np.array(wall.htl_derivs_real(e, p, 59.0))

    for k, E in [(0.1, 80.0), (40.0, 95.0), (145.0, 170.0)]:
        de, dp = E * 1e-5, max(1.0, k) * 1e-5
        derivs = f(E, k)
        for approx, analytic in (
            ((f(E + de, k) - f(E - de, k))[:2] / (2 * de), derivs[[2, 4]]),
            ((f(E, k + dp) - f(E, k - dp))[:2] / (2 * dp), derivs[[3, 5]]),
        ):
            np.testing.assert_allclose(approx, analytic, rtol=2e-7, atol=2e-9)
        # Compare to a Lorentz transform of A^mu, varying only wall k_z.
        vw, c = 0.1, -0.37
        gw = 1 / math.sqrt(1 - vw * vw)
        Ewall, pwall = gw * (E - vw * c * k), gw * (c * k - vw * E)
        dz = max(1.0, abs(pwall)) * 1e-5

        def boosted(pz):
            en = gw * (Ewall + vw * pz)
            longitudinal = gw * (pz + vw * Ewall)
            radial = math.sqrt(k**2 * (1 - c * c) + longitudinal**2)
            a, b = f(en, radial)[:2]
            b *= longitudinal / radial
            return gw * np.array([a - vw * b, b - vw * a])

        deriv = (boosted(pwall + dz) - boosted(pwall - dz)) / (2 * dz)
        q0p, qzp, qz = wall._longitudinal(E, k, c, Ewall, pwall, gw, vw, 59.0, derivs)
        np.testing.assert_allclose([q0p, qzp], deriv, rtol=3e-6, atol=3e-8)
        np.testing.assert_allclose(qz, boosted(pwall)[1], rtol=1e-9, atol=1e-10)
    print("HTL energy, momentum and boosted longitudinal derivatives passed")


def test_symbolic_records():
    data = json.loads((HERE / "sympy_verification.json").read_text())
    require(set(data["emt_shift"]) == {"1", "-1"}, "missing spin")
    for checks in [*data["emt_shift"].values(), data["current_identities"]]:
        require(len(checks) > 0 and all(x == 0 for x in checks.values()), "algebraic residual")
    for checks in data["emt_shift"].values():
        require(checks["basis_exchange"] == checks["basis_shift_residual"] == 0, "basis conversion")
    example = data["statistical_example"]
    require(example["F2_LL_plus"] == example["F2_LL_odd"] == "1/4", "statistical example")
    require(example["F2_LL_minus"] == "-1/4", "statistical example phase reversal")
    inv = data["inverse_polynomials"]
    require(inv["G2_odd_sigma2_witness"] == "-35/2662", "off-diagonal witness")
    require(inv["G2_odd_sigma2_residual"] == 0, "second-order coefficient")
    for name in ("G1_transpose", "G2_transpose", "G2_odd_identity", "G2_odd_sigma1", "G2_odd_sigma3"):
        require(inv[name] == 0, name)
    jets = data["jet_checks"]
    require(len(jets) == 8 and all(v["checks"] == "pass" for v in jets.values()), "Taylor examples")
    for moving, ex in ((False, "0"), (True, "17564/5929741")):
        row = jets[f"s=1,moving={moving},equilibrium_kernel=True"]
        require(row["F2_LL_odd"] == ex, "statistical example")
    print("Saved shell substitution, inverse and statistical checks passed")


def test_local_functions():
    # Compare Im X_R to the discontinuity in Sec. 3.3 on both energy signs.
    for k in (0.3, 1.0, 4.5):
        E = k * np.array([-2.0, -0.9, 0.0, 0.4, 0.99, 1.01, 2.0])
        dp, dm, r0, rs, *_ = local.factors(E, k, local.BATH_INPUTS)
        for h in (-1, 1):
            expected = 2 * local.G_R + np.pi * local.V / (2 * k) * (1 - h * E / k) * (abs(E) < k)
            np.testing.assert_allclose((r0 - h * rs).imag, expected, atol=1e-12)
        mirror = local.factors(-E, k, local.BATH_INPUTS)
        np.testing.assert_allclose([dp, dm], np.conj([mirror[1], mirror[0]]), rtol=1e-12)

    # Differentiate the spin matrix directly by varying k_z at fixed k_x.
    # This also differentiates the helicity projectors. The comparison tests
    # the angular reduction used by local_current.py without its derivative code.
    I2 = np.eye(2)
    Z = np.diag([1.0, -1.0])
    X = np.array([[0.0, 1.0], [1.0, 0.0]])
    for E, k in ((0.7 + 0.3j, 0.45), (0.9 + 1.0j, 1.5), (0.3 + 0.4j, 0.01)):
        dp, dm, _, rs, _, _, r0k, rsk = local.factors(E, k, local.BATH_INPUTS)
        target = ((r0k - rsk) / dp**2 - (r0k + rsk) / dm**2 - 4 * rs / (k * dp * dm)) / 3
        average = 0j
        for mu, weight in zip(*np.polynomial.legendre.leggauss(4)):
            kz, kx = k * mu, k * math.sqrt(1 - mu * mu)
            sigma = (kx * X + kz * Z) / k
            W = (I2 + sigma) / (2 * dp) + (I2 - sigma) / (2 * dm)

            def right(q):
                p = math.hypot(q, kx)
                a, b = local.vector(E, p, local.V)[:2]
                return (a + 2j * local.G_R) * I2 - b * (kx * X + q * Z) / p

            step = 1e-5 * max(k, 0.1)
            dX = (right(kz + step) - right(kz - step)) / (2 * step)
            average += weight * np.trace(Z @ W @ dX @ W) / 2
        np.testing.assert_allclose(average, target, rtol=2e-8, atol=1e-10)
    print("Cut discontinuity, energy reflection and helicity projector derivative passed")


def test_local_records():
    data = json.loads((HERE / "local_current.json").read_text())
    rows = data["rows"]
    for row in rows:
        require(
            math.isclose(row["K_n"], row["K_n_H"] + row["K_n_Hprime"], abs_tol=1e-12),
            "statistical term omitted",
        )
    for col in ("K_n", "K_j"):
        require(abs(rows[-1][col] - rows[-4][col]) < 2e-6, "energy path and resolution")
        require(abs(rows[-1][col] - rows[3][col]) < 0.0004, "radial cutoff check")
    energy = data["energy_checks"]
    require(tuple(energy["k_over_T"]) == local.PROBES, "missing contour probes")
    require(max(energy["max_abs_errors_before_radial_measure"].values()) < 1e-8, "energy check")

    # Free spatial check in GeV using an adaptive quadrature and Eq. (4.15).
    T, m = data["T_GeV"], data["m_D_GeV"]

    def radial(k):
        w = math.hypot(m, k)
        f = 1 / (math.exp(w / T) + 1)
        return k**2 * (f * (1 - f) / (T * w**2) + f / w**3)

    value = m * m / (2 * math.pi**2) * quad(radial, 0.0, 60 * T, epsabs=1e-12, epsrel=1e-11)[0]
    for saved in data["free_spatial_control"].values():
        require(math.isclose(saved, value, abs_tol=1e-7), "free radial integral")
    print(f"Local current records and independent free integral {value:.8f} GeV^2 passed")


def test_records():
    out = json.loads((HERE / "numerical_results.json").read_text())
    rows, params = out["rows"], out["parameters"]
    require(params == wall.PARAMETERS, "parameter mismatch")
    require(out["inputs"] == wall.sm_top_thermal_masses(params["T_GeV"]), "thermal masses")
    keys = [(r["nz"], r["nk_input"], r["n_ct"]) for r in rows]
    require(tuple(keys) == wall.CASES, "missing or reordered grid")
    residuals = []
    for row in rows:
        zT = np.linspace(params["z_min_T"], params["z_max_T"], row["nz"])
        wp = 1 / np.cosh(zT / params["Lw_T"]) ** 2
        nactive = int((wp > params["rel_wall_cut"] * wp.max()).sum())
        require(row["n_p_actual"] == 4 * max(row["nk_input"] // 4, 8), "radial order")
        for model in ("sc_htl", "full_mix"):
            samp = row[model]["sampling"]
            require(samp["active"] == nactive, "active count")
            require(samp["evaluated"] == nactive + 2, "missing sites or endpoints")
        for reg in wall.REGULATORS:
            ref, alt = row["sc_htl"][reg], row["full_mix"][reg]
            residuals.extend(r["max_residual_over_max_source"] for r in (ref, alt))
            for N, label in (("N_sym", "R_percent"), ("N_to_zero", "R_to_zero_percent")):
                val = 100 * (alt[N] - ref[N]) / ref[N]
                require(
                    math.isclose(val, row[label][reg], rel_tol=1e-12, abs_tol=1e-11),
                    "bad matched percentage",
                )
    require(max(residuals) < 1e-8, "linear solve residual")
    require(json.loads(json.dumps(wall.changes(rows))) == out["changes"], "grid differences")
    for key in ("R_percent", "R_to_zero_percent"):
        A = rows[keys.index((1161, 28, 16))][key]["complex_re"]
        B = rows[keys.index((1161, 48, 24))][key]["complex_re"]
        require(A > 0 > B, "expected sign reversal absent")
    for key in wall.CONTROL_CASES:
        row = rows[keys.index(key)]
        ctrl = row["complex_re_flux_control"]
        ref, alt = ctrl["sc_htl"], ctrl["full_mix"]
        for solver in (ref, alt):
            require(solver["max_rms_residual"] <= solver["tol"], "collocation accuracy")
        val = 100 * (alt["N_to_zero"] - ref["N_to_zero"]) / ref["N_to_zero"]
        require(math.isclose(val, ctrl["R_to_zero_percent"], abs_tol=1e-10), "collocation ratio")
        delta = val - row["R_to_zero_percent"]["complex_re"]
        require(
            abs(delta) < 0.004 and math.isclose(delta, ctrl["change_vs_fd_to_zero_pp"], abs_tol=1e-10),
            "fixed-source solver comparison",
        )
    print("Direct wall sampling, matched denominators, grid differences and sign test passed")
    print(f"Largest algebraic residual relative to maximum source {max(residuals):.3e}")


if __name__ == "__main__":
    test_symbolic_records()
    test_local_functions()
    test_local_records()
    test_diffusion()
    test_sites()
    test_htl()
    test_records()
