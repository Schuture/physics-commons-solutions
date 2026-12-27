#!/usr/bin/env python3
"""Verify the exact time-averaged two-step Cauchy-Schwarz + AM-GM Hermite flux bound
and cross-check the inertial-range assumptions on the staged KREHM simulation spectra.
"""
import os
import numpy as np
import pandas as pd


def check_exact_two_step_bound():
    """Verify the discrete two-step AM-GM inequality on adversarial sequences
    (including strongly alternating E_m) and verify exact non-asymptotic integral bounds.
    """
    rng = np.random.default_rng(12345)
    for trial in range(200):
        M = 200
        gmin = 0.5
        gm = gmin + rng.exponential(1.0, size=M + 1)
        logE = rng.uniform(-6.0, 6.0, size=M + 1)
        if trial % 2 == 0:
            logE[::2] += 4.0
            logE[1::2] -= 4.0
        E = np.exp(logE)
        Dperp = gm * E
        Dpar = rng.exponential(0.1, size=M + 1) * E
        Gamma = np.cumsum((Dperp + Dpar)[::-1])[::-1]

        vthe = 1.0
        eta_max = 0.25
        m_arr = np.arange(M + 1, dtype=float)
        kz_eff = np.zeros(M + 1)
        kz_eff[3:] = (1.0 - eta_max) * Gamma[3:] / (
            np.sqrt(2.0 * m_arr[3:]) * vthe * np.sqrt(E[3:] * E[2:M])
        )
        A = np.sqrt(2.0 * m_arr) * vthe * kz_eff / (1.0 - eta_max)
        for m in range(3, M):
            rhs = Gamma[m - 1] / (1.0 + 2.0 * gmin / A[m])
            assert Gamma[m + 1] <= rhs * (1.0 + 1e-12), f"Failed trial={trial} m={m}"

    for c in [0.05, 0.2, 0.5, 1.0, 2.5]:
        for m0 in [2, 10, 48]:
            for K in [1, 10, 50, 200]:
                m = m0 + 2 * K
                js = m0 + 2 * np.arange(K) + 1
                lhs = np.sum(np.log(1.0 + c / np.sqrt(js)))
                u1, u0 = np.sqrt(m + 1.0), np.sqrt(m0 + 1.0)
                rhs_int = c * (u1 - u0) - 0.5 * c**2 * np.log((u1 + 0.5 * c) / (u0 + 0.5 * c))
                x0 = c / np.sqrt(m0 + 1.0)
                c_eff = c * (np.log(1.0 + x0) / x0)
                rhs_pure = c_eff * (u1 - u0)
                assert lhs >= rhs_int - 1e-12
                assert lhs >= rhs_pure - 1e-12

    print("PASS: Exact two-step AM-GM bound verified on 200 adversarial sequences and all integral bounds.")

    # Illustrate exponent sensitivity to k_{z,eff}(m) ~ k0 * m^alpha
    k0, gmin, vthe, eta = 2.0 * np.pi, 1.0, 1.0, 0.0
    m0, K = 10, 500
    js = m0 + 2 * np.arange(K) + 1
    print("\nExponent test for k_{z,eff}(m) = k0 * m^alpha (m0=10, m=1010):")
    for alpha in [0.0, 0.2, 0.4]:
        A = np.sqrt(2.0 * js) * vthe * (k0 * js**alpha) / (1.0 - eta)
        exact_sum = float(np.sum(np.log(1.0 + 2.0 * gmin / A)))
        p = 0.5 - alpha
        leading = (gmin * (1.0 - eta) / (np.sqrt(2.0) * vthe * k0 * p)) * (
            (m0 + 2 * K + 1.0) ** p - (m0 + 1.0) ** p
        )
        print(f"  alpha={alpha:.1f} -> exp(-c m^{p:.1f}): exact_sum={exact_sum:.4f}, leading_integral={leading:.4f}")


def check_simulation_spectra(data_dir="data"):
    """Evaluate the exact two-step bound inputs and empirical ratios on staged spectra."""
    cases = [
        ("e015_bal_M256", 48, 120, 1.0),
        ("e015_bal_M512", 64, 224, 1.0),
        ("e015_bal_N32_nup1e13_M256", 32, 100, 1.0),
        ("e015_imb_M256", 32, 100, 1.0),
        ("e015_bal_ou_M128", 12, 50, 1.0),
        ("e015_bal_rho005_M128", 12, 50, 1.0),
        ("b100_bal_M128", 12, 50, 10.0),
    ]
    print("\nStaged simulation spectra check:")
    for name, mlo, mhi, vthe in cases:
        path = os.path.join(data_dir, f"{name}_hermite.csv")
        if not os.path.exists(path):
            continue
        hm = pd.read_csv(path)
        m = hm["m"].values
        Em = hm["Em"].values
        Gm = hm["Gamma_m"].values
        Glin = hm["Gamma_lin"].values
        Gnl = hm["Gamma_nl"].values
        Dperp = hm["Dperp_m"].values
        Dpar = hm["Dpar_m"].values
        sel = (m >= mlo) & (m <= mhi)
        sel_s = (m[1:] >= mlo) & (m[1:] <= mhi)

        gmin = float(np.min(Dperp[sel] / Em[sel]))
        gmed = float(np.median(Dperp[sel] / Em[sel]))
        eta_max = float(np.max(Gnl[sel] / Gm[sel]))
        eratio = Em[:-1][sel_s] / Em[1:][sel_s]
        nz_lin = (Glin[1:][sel_s] / np.sqrt(Em[1:][sel_s] * Em[:-1][sel_s])) / (
            np.sqrt(2.0 * m[1:][sel_s]) * 2.0 * np.pi * vthe
        )
        nz_max = float(np.max(nz_lin))
        c = np.sqrt(2.0) * (1.0 - eta_max) * gmin / (2.0 * np.pi * vthe * nz_max)
        x0 = c / np.sqrt(mlo + 1.0)
        c_eff = c * np.log(1.0 + x0) / x0
        bound_ratio = float(np.exp(-c_eff * (np.sqrt(mhi + 1.0) - np.sqrt(mlo + 1.0))))
        actual_ratio = float(Gm[mhi] / Gm[mlo])
        G_ss = np.cumsum((Dperp + Dpar)[::-1])[::-1]
        ss_ratio = float(G_ss[mhi] / G_ss[mlo])
        assert (mhi - mlo) % 2 == 0, "Expected even step count mhi - mlo"
        assert actual_ratio <= bound_ratio * (1.0 + 1e-9), f"Bound violated on {name}"
        assert ss_ratio <= bound_ratio * (1.0 + 1e-9), f"Steady-state bound violated on {name}"

        print(
            f"  {name:26s} [{mlo:2d},{mhi:3d}]: E_{{m-1}}/E_m={np.median(eratio):.3f} [{np.min(eratio):.3f},{np.max(eratio):.3f}] | "
            f"gp_min={gmin:.3f} (med={gmed:.3f}) | eta_max={eta_max:+.3f} | nz_lin_max={nz_max:.3f} | "
            f"G_hi/G_lo={actual_ratio:.4f} (ss={ss_ratio:.4f}) <= bound={bound_ratio:.4f}"
        )


if __name__ == "__main__":
    check_exact_two_step_bound()
    script_dir = os.path.dirname(os.path.abspath(__file__))
    check_simulation_spectra(os.path.join(script_dir, "data"))
