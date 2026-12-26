"""Finite-pulse checks for PC-007822, in units hbar=e=m*=omega_c0=ell_B=1.

Run with python3 verify_pulse_windows.py. Requires NumPy and hhg_solver.py.
Computes continuous Hann coefficients from the exact mode expansion and
checks the sampled calculation against the original RK4 + rFFT pipeline.
The data are *raw*, with no subtraction of the linear response of a sample.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

import hhg_solver as hs


ORDERS = (2, 3, 4, 5, 7)
REVIEW = dict(omega=0.5, E0=0.5, eps=0.5, n_cyc=4)
ORIGINAL = dict(omega=0.37, E0=1.0, eps=0.5, n_cyc=10)
COMMENSURATE = dict(omega=0.4, E0=1.0, eps=0.5, n_cyc=10)


def kohn_modes(pulse: dict, nu: int):
    """Return (bin, amplitude) pairs of Jx + i Jy on the pulse interval.

    Bin b denotes exp(2 pi i b t/T). The first six terms are forced,
    the last is the homogeneous cyclotron transient enforcing J(0)=0.
    These test pulses have no *forcing* mode at the cyclotron frequency.
    The free mode can still coincide with a *recorded* harmonic.
    """
    w, E0, eps, N = (pulse[k] for k in ("omega", "E0", "eps", "n_cyc"))
    if nu == 0:
        return np.zeros(7), np.zeros(7)
    b = np.sign(nu) * N / w
    bins, weights = [], []
    amp = E0 / (w * np.sqrt(1 + eps**2))
    for sign in (-1, 1):
        for shift, c in ((-1, -0.25), (0, 0.5), (1, -0.25)):
            m = sign * N + shift
            if np.isclose(m, b, rtol=0.0, atol=1e-12):
                raise ValueError("Cyclotron resonance with a forcing mode is outside this check.")
            # Coefficient of -(Ax + i Ay), including polarization normalization.
            a = amp * (1 + sign * eps) * c / 2
            bins.append(m)
            weights.append((abs(nu) / (2 * np.pi)) * m * a / (m - b))
    return np.array(bins + [b]), np.array(weights + [-sum(weights)])


def exact_samples(pulse: dict, nu: int, nt: int) -> np.ndarray:
    """Exact current on the original endpoint-excluded grid, up to roundoff."""
    bins, weights = kohn_modes(pulse, nu)
    z = np.exp((2j * np.pi / nt) * np.outer(np.arange(nt), bins)) @ weights
    return np.column_stack((z.real, z.imag))


def hann_transform(offset):
    """Integral from 0 to 1 of 2 sin^2(pi u) exp(2 pi i offset u) du."""
    def uniform(x):
        # Exact orthogonality at nonzero integer offsets.
        return np.where(x == np.rint(x), (x == 0.0).astype(float),
                        np.exp(1j * np.pi * x) * np.sinc(x))
    return uniform(offset) - 0.5 * (uniform(offset - 1) + uniform(offset + 1))


def continuous(pulse: dict, nu: int, orders=ORDERS) -> np.ndarray:
    """Continuous Hann-windowed [Jx,Jy] using a negative Fourier exponent."""
    bins, weights = kohn_modes(pulse, nu)
    k = pulse["n_cyc"] * np.asarray(orders)[:, None]
    z = hann_transform(bins[None, :] - k) @ weights
    z_conj = hann_transform(-bins[None, :] - k) @ weights.conj()
    return np.column_stack(((z + z_conj) / 2, (z - z_conj) / (2j)))


def sampled(pulse: dict, currents: np.ndarray, orders=ORDERS, periodic=False) -> np.ndarray:
    """Hann sum divided by sum of weights. Default is the original symmetric Hann."""
    nt = len(currents)
    ncyc = pulse["n_cyc"]
    k = np.array(orders) * ncyc
    if np.max(k) >= nt / 2:
        raise ValueError("Record only bins below the Nyquist frequency.")
    w = np.hanning(nt + 1)[:-1] if periodic else np.hanning(nt)
    return np.fft.rfft(currents * w[:, None], axis=0)[k] / w.sum()


def rk4_test(pulse, nt):
    """Use both fillings and the original code path, including sample_harmonics."""
    _, ef, T = hs.make_smooth_pulse(**pulse)
    ts = np.linspace(0, T, nt, endpoint=False)
    w, N = pulse["omega"], pulse["n_cyc"]
    currents = [np.column_stack(hs.solve_kohn_ode(ef, ts, nu, sgn_B=1))
                for nu in (1, 2)]
    delta = currents[1] - currents[0]
    exact = exact_samples(pulse, 2, nt) - exact_samples(pulse, 1, nt)
    dk = []
    for j in delta.T:
        orders, spec = hs.harmonic_spectrum(ts, j, w, window="hann")
        dk.append(hs.sample_harmonics(orders, spec, [2])[2])
    dk = np.array(dk)
    np.testing.assert_allclose(dk, sampled(pulse, delta, (2,))[0], atol=1e-14, rtol=0)
    d_exact = sampled(pulse, exact, (2,))[0]
    d_periodic = sampled(pulse, exact, (2,), periodic=True)[0]
    dt = T / nt
    # Independent direct projection with the *other* normalization, 1/nt.
    dk_over_nt = np.mean(delta * (np.hanning(nt) * np.exp(-2j * w * ts))[:, None], axis=0)
    np.testing.assert_allclose(dk_over_nt, dk * ((nt-1)/(2*nt)), atol=1e-14, rtol=0)
    return {
        "Nt": nt, "dt": dt, "fft_index": 2*N,
        "rk4_delta2_xy_re_im": [[float(x.real), float(x.imag)] for x in dk],
        "rk4_symmetric_hann_over_weight_sum": float(np.linalg.norm(dk)),
        "rk4_symmetric_hann_over_Nt": float(np.linalg.norm(dk_over_nt)),
        "exact_samples_symmetric_hann_over_weight_sum": float(np.linalg.norm(d_exact)),
        "exact_samples_periodic_hann_over_weight_sum": float(np.linalg.norm(d_periodic)),
        "rk4_bin_error_norm_at_same_window": float(np.linalg.norm(dk - d_exact)),
        "rk4_max_time_error_norm": float(np.linalg.norm(exact - delta, axis=1).max()),
    }


def grid_test(template: dict, nt=600):
    """Absolute complex-vector errors for nu1=+1, nu2=+2, for each pulse and order."""
    rows = []
    for eps in (0., 0.5, 1.):
        for E0 in (1., 1.5):
            p = dict(template, eps=eps, E0=E0)
            Fs = {}
            for nu in (1, 2):
                exact = exact_samples(p, nu, nt)
                Fs[nu] = {
                    "continuous_hann": continuous(p, nu),
                    "symmetric_hann": sampled(p, exact),
                    "periodic_hann": sampled(p, exact, periodic=True),
                }
            for name in Fs[1]:
                x = Fs[2][name] - Fs[1][name]
                for n, d12, l1, l2 in zip(ORDERS, x, Fs[1][name], Fs[2][name]):
                    rows.append(dict(eps=eps, E0=E0, n=n, window=name,
                                     LL1=float(np.linalg.norm(l1)), LL2=float(np.linalg.norm(l2)),
                                     pair=float(np.linalg.norm(d12))))
    maxima = {}
    for window in Fs[1]:
        block = [r for r in rows if r["window"] == window]
        peak = max(block, key=lambda r: r["pair"])
        maxima[window] = {
            "L12": peak["pair"], "max_individual": max(max(r["LL1"], r["LL2"]) for r in block),
            "max_at_eps_E0_n": [peak["eps"], peak["E0"], peak["n"]] if peak["pair"] > 1e-14 else None,
        }
    return dict(omega=template["omega"], n_cyc=template["n_cyc"], Nt=nt,
                orders=ORDERS, maxima=maxima, rows=rows)


def review_fraction():
    """For the four-cycle pulse compute the rational part of the free-mode coefficient.

    The factor 1/sqrt(5) from the pulse and 1/(2 pi) from the density
    are excluded. For the vector harmonic norm there is also 1/sqrt(2).
    """
    total = Fraction(0)
    for sign in (-1, 1):
        for shift, c in ((-1, -1), (0, 2), (1, -1)):
            m = sign * 4 + shift
            total += Fraction(m, m - 8) * Fraction(c, 4) * (1 + Fraction(sign, 2))
    return total


def run():
    s = review_fraction()
    assert s == Fraction(217, 2145)
    analytic = float(s) / (2 * np.pi * np.sqrt(10))
    cont = continuous(REVIEW, 2) - continuous(REVIEW, 1)
    np.testing.assert_allclose(cont[0], [-analytic / np.sqrt(2), 1j*analytic / np.sqrt(2)],
                               rtol=0, atol=1e-16)
    series = [rk4_test(REVIEW, nt) for nt in (300, 600, 1200, 2400, 4800)]
    assert series[-1]["rk4_bin_error_norm_at_same_window"] < 1e-10
    for row in series:
        assert abs(row["exact_samples_periodic_hann_over_weight_sum"] - analytic) < 1e-14
    original = grid_test(ORIGINAL)
    commensurate = grid_test(COMMENSURATE)
    assert max(r["max_individual"] for r in original["maxima"].values()) < 5e-6
    assert commensurate["maxima"]["continuous_hann"]["L12"] == 0
    assert commensurate["maxima"]["periodic_hann"]["L12"] < 1e-14
    # Independent RK4 check of the closed-form current for both field signs.
    rk_checks = []
    for p in (ORIGINAL, COMMENSURATE):
        _, ef, T = hs.make_smooth_pulse(**p)
        nt = 4800
        ts = np.linspace(0, T, nt, endpoint=False)
        for nu in (-2, 2):
            jr = np.column_stack(hs.solve_kohn_ode(ef, ts, nu, sgn_B=int(np.sign(nu))))
            je = exact_samples(p, nu, nt)
            err = float(np.max(np.linalg.norm(jr - je, axis=1)))
            assert err < 1e-7
            rk_checks.append({"drive": p, "nu": nu, "Nt": nt, "max_time_error": err})
    return {
        "units": "hbar=e=m*=omega_c0=ell_B=1",
        "pair": [1, 2], "norm": "Euclidean in the two complex Cartesian amplitudes",
        "windows": "symmetric=np.hanning(Nt); periodic=np.hanning(Nt+1)[:-1]; endpoint excluded",
        "review_case": {"drive": REVIEW, "rational_sum": str(s),
                        "continuous_Hann_L12_n2": analytic,
                        "continuous_Hann_over_T_n2": analytic/2,
                        "convergence": series},
        "off_grid_scan": original,
        "commensurate_scan": commensurate,
        "rk4_vs_mode_expansion": rk_checks,
    }


if __name__ == "__main__":
    data = run()
    dest = Path(__file__).with_name("pulse_windows.json")
    dest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Review case, limit for continuous normalized Hann:",
          data["review_case"]["continuous_Hann_L12_n2"])
    for row in data["review_case"]["convergence"]:
        print("Nt={Nt:4d}  RK4/sum(w)={rk4_symmetric_hann_over_weight_sum:.10g}  "
              "RK4/Nt={rk4_symmetric_hann_over_Nt:.10g}  "
              "bin error={rk4_bin_error_norm_at_same_window:.3g}".format(**row))
    for key in ("off_grid_scan", "commensurate_scan"):
        print(key, data[key]["maxima"])
    print("Wrote", dest.name)
