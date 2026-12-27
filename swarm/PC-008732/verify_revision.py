#!/usr/bin/env python3
"""Read-only cross-checks for PC-008732, independent of the data generators.

Requires mpmath. Run from any directory. Input files are read next to this
script. The analytical arguments for the signs and root counts are in
solution.md, Sections 2 and 4. The tests check the reported model values.
"""
import json
from pathlib import Path

import mpmath as mp


def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(), parse_float=mp.mpf)


def close(stored, calculated, tol="1e-14"):
    a, b = mp.mpf(stored), mp.mpf(calculated)
    if not (abs(a - b) <= mp.mpf(tol) * max(mp.mpf(1), abs(b))):
        raise AssertionError(f"stored {a} vs calculated {b}")


def thermal(data):
    # Direct primitive of the *finite* interval kernel in exponential form.
    # w = [1 + z - exp(-u) - z exp(u)] / (1 - z), z = exp(-T).
    for row in data["interval_to_half_line"]:
        z = mp.exp(-row["T"])
        integral = (mp.exp(-1) + (2 - mp.e) * z) / (1 - z)
        close(row["delta_K"], integral, "1e-16")
        close(row["abs_error"], mp.exp(-1) - integral, "1e-13")
    for row in data["point_values"]:
        loss = mp.exp(-2 * mp.pi * mp.mpf(row["y_over_beta"]))
        close(row["weight"], 1 - loss)
        close(row["deficit"], loss)
    for row in data["boxes_beta_delta_E_R_1"]:
        loss = mp.exp(-row["u_min"]) - mp.exp(-row["u_max"])
        close(row["beta_delta_E_minus_delta_K"], loss)
        close(row["delta_K"], 1 - loss)

    # 2 sin^2(2 pi t) = 1 - cos(4 pi t). Integrate against exp(-u).
    displacement = data["free_scalar_displacement"]
    loss = (mp.exp(-mp.mpf("0.1")) - mp.exp(-mp.mpf("1.1"))) * (
        1 - (1 / (1 - 4j * mp.pi)).real
    )
    close(displacement["deficit"], loss)
    close(displacement["delta_K"], 1 - loss)
    if not loss > mp.mpf("0.5"):
        raise AssertionError("expected order-one deficit for the local unitary")
    print("Thermal intervals and half-line checked. Displacement deficit", mp.nstr(loss, 10))


def shells(data):
    # Solve the *outward* equation (1.4) by bisection on the horizon mass.
    # The data generator instead inverts each junction going inward.
    G, beta = mp.mpf("0.01"), 4 * mp.pi
    M = 1 / (2 * G)
    radii = [mp.mpf(4) / 3, mp.mpf(2), mp.mpf(4)]

    def lapse(r, m):
        return mp.sqrt(1 - 2 * G * m / r)

    for name, charges in [("annulus_only", [1, 0, 0]), ("all_three", [1, 0.25, 0.5])]:
        case = data[name]
        # Differentiating each outward step at zero proper mass adds e_i/beta.
        slope = -sum(charges)
        close(case["dS_B"], slope)
        close(case["beta_c_dBY_minus"], slope + charges[0])
        for row in case["rows"]:
            t = mp.mpf(row["amplitude"])
            masses = [t * e / (beta * lapse(r, M)) for r, e in zip(radii, charges)]

            def outward(start):
                m = start
                interior = []
                for r, mu in zip(radii, masses):
                    n = lapse(r, m)
                    if n <= G * mu / r:
                        raise AssertionError("junction on wrong branch")
                    m += mu * n - G * mu**2 / (2 * r)
                    interior.append(m)
                return interior[0], interior[-1] - M

            lo, hi = M - 1, M
            if not outward(lo)[1] < 0 < outward(hi)[1]:
                raise AssertionError("horizon mass is not bracketed")
            for _ in range(160):
                mid = (lo + hi) / 2
                if outward(mid)[1] > 0:
                    hi = mid
                else:
                    lo = mid
            B = (lo + hi) / 2
            inner, residual = outward(B)
            close(residual, 0, "1e-45")
            ds = mp.pi * ((2 * G * B)**2 - 1) / (G * t)
            n0 = lapse(2, M)
            # Rationalized difference in Brown-York energies at r=2.
            db = beta * n0 * 2 * (inner - M) / (t * (lapse(2, inner) + n0))
            close(row["delta_S_B_per_amplitude"], ds)
            close(row["beta_c_delta_BY_minus_per_amplitude"], db)
            close(row["gap_if_annulus_omitted"], db - ds)
            close(row["abs_full_law_residual"], abs(ds - slope))
        print(name, "outward junction checks passed. Linear slopes", slope, slope + charges[0])


def correlations(data):
    # The product reference has each level-one probability 1/3. Thus
    # K_W = log(2) (n_A+n_R) + const, with unchanged expectation.
    if data["reference_ninths"] != [4, 2, 2, 1] or data["perturbed_ninths"] != [5, 1, 1, 2]:
        raise AssertionError("unexpected register states")
    change = 5 * mp.log(mp.mpf(4) / 5) / 9
    close(data["delta_S_A"], 0)
    close(data["delta_S_R"], 0)
    close(data["delta_S_W"], change)
    close(data["relative_entropy_W"], -change)
    close(data["delta_mutual_information"], -change)
    print("Fixed-marginal entropy change", mp.nstr(change, 10))


def radial_mergers(qes):
    # Solve S_a = S_aa = 0 in both variables, without the one-dimensional
    # reduction or the critical polynomial of the data generator.
    def solve(entropy, a0, b0):
        def equations(a, b):
            return tuple(mp.diff(lambda x: entropy(x, b), a, n) for n in (1, 2))

        return mp.findroot(equations, (a0, b0), tol=mp.mpf("1e-32"))

    k = mp.mpf("0.05")
    jt = next(r for r in qes["model_A_JT_critical_cutoff"] if r["kappa_JT"] == k)
    a, b = solve(lambda x, y: mp.cosh(x) + 2 * k * mp.log(mp.sinh((y-x)/2)),
                 mp.sqrt(2 * k), mp.sqrt(8 * k))
    close(jt["rho_c_crit"], b, "1e-19")
    close(jt["rho_a_star"], a, "1e-19")
    g = mp.mpf("0.01")
    schw = next(r for r in qes["model_B_schw_swave_critical_xb"] if r["gamma"] == g)

    def entropy(x, y):
        # x and y are offsets from the horizon. Use the tortoise separation
        # and the endpoint lapses instead of subtracting Kruskal coordinates.
        sep = y - x + mp.log(y / x)
        lapses = mp.sqrt(x * y / ((1 + x) * (1 + y)))
        return (1 + x)**2 + g * mp.log(16 * lapses * mp.sinh(sep / 4)**2)

    a, b = solve(entropy, g / 2, 2 * g)
    close(schw["xb_crit_swave"], 1 + b, "1e-19")
    close(schw["xa_star"], 1 + a, "1e-17")
    print("Direct radial merger checks passed at k=0.05 and gamma=0.01")


if __name__ == "__main__":
    with mp.workdps(60):
        wedge = read("wedge_results.json")
        thermal(wedge["thermal_half_line"])
        shells(wedge["shells"])
        correlations(wedge["correlation_example"])
        radial_mergers(read("qes_results.json"))

