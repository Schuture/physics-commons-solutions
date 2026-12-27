#!/usr/bin/env python3
"""Recompute the two review comparisons. Run with python3 review_checks.py.

Internal masses are in GeV. The independent variable for the near-Adler
search is x=s/M^2. Energies in the JSON are in MeV. Pairs [m, hG]
denote E=m-i*hG. The residue below is for the s variable in MeV^2.
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import analyze_chiral_poles as acp
import su3_chpt_iam as iam


HERE = Path(__file__).resolve().parent
F, MU = 0.080, 0.770
L = iam.LEC_SETS["GNP02_fit"]["L"]
SHEETS = dict(zip(("I", "II", "III", "IV", "V", "VI", "VII", "VIII"),
                  ("000", "100", "110", "010", "111", "011", "001", "101")))
X2 = 2/9
BRACKET = (0.20, 0.36)


def coordinates(E):
    return [E.real * 1000, -E.imag * 1000]


def solve_checked(fn, guess, scale=1.0):
    """Solve for a lower-half-plane resonance, checking the residual."""
    root = acp.find_root_2d(fn, guess)
    if root is None:
        root = acp.find_root_2d(fn, 1.01 * guess)
    assert root is not None and root.real > 0 and root.imag < 0
    assert abs(fn(root)) < 1e-10 * scale
    return root


def prior_comparison():
    # External inputs are the rounded pole coordinates in Oller,
    # arXiv:1909.00370, Sec. 3.4, p. 32, referring to hep-ph/9809337.
    out = {}
    for rep, quoted, seed in (("1", 400-250j, .31-.145j),
                              ("8_s", 500-350j, .42-.325j)):
        pole = solve_checked(lambda E: acp.chiral_iam_denom_irrep(
            E, F, L, MU, rep, 1), seed)
        got = pole * 1000
        diff = got - quoted
        out[rep] = dict(oller_review_approx_m_hG_MeV=[quoted.real, -quoted.imag],
                        iam_V_m_hG_MeV=coordinates(pole),
                        iam_minus_quoted_Re_Im_MeV=[diff.real, diff.imag])
        print(f"{rep:3s}  IAM V {got:.6f},  Oller-Oset approx. {quoted},  "
              f"difference {diff:.0f} MeV")
    return out


def check_mass_limit(m, n):
    """Compare the exact equal-mass construction with the original full matrix.

    Centered averages of the unequal-mass GNP02 calculation at +/- delta
    suppress the linear splitting. Keep away from the new crossed cuts.
    """
    M = m / 1000
    out = []
    for s in ((0.5*M)**2, (.312-.145j)**2):
        target = iam.T2_T4_matrix_I0J0(s, M, M, M, F, L, MU, n)
        row = dict(s_GeV2=[s.real, s.imag], centered_relative_errors={})
        for delta in (1e-3, 3e-4, 1e-4):
            pair = []
            for K in (M*(1-delta), M*(1+delta)):
                pair.append(iam.T2_T4_matrix_I0J0(
                    s, M, K, iam.gmo_eta_mass(M, K), F, L, MU, n))
            errors = [float(np.max(abs(a-(b+c)/2)) / np.max(abs(a)))
                      for a, b, c in zip(target, *pair)]
            row["centered_relative_errors"][str(delta)] = errors
        assert max(errors) < 2e-7
        out.append(row)
    return out


def one_mass(m, n, diagnostic=False, step=1e-4):
    M = m / 1000
    unit = M**2 / (16*math.pi*F**2)

    @lru_cache(maxsize=256)
    def waves(x):
        return iam.equal_mass_irreps(x*M**2, M, F, L, MU, n)

    def matrix(x, eps):
        # Unreduced denominator, divided by a *constant* to avoid tiny
        # determinants. The below-threshold phase space is +i sqrt(4/x-1).
        t2, t4 = waves(x)
        s = x*M**2
        rotation = iam.O_SU3.T @ np.diag(eps) @ iam.O_SU3
        den = (np.diag(t2-t4) + 2j*iam.sigma_pq(s, M, M) *
               (t2[:, None] * rotation * t2[None, :])) / unit
        assert np.max(abs(den.imag)) < 1e-12
        return den.real

    poles = {}
    for label, bits in SHEETS.items():
        eps = tuple(map(int, bits))

        def det(x):
            return np.linalg.det(matrix(x, eps))

        endpoints = [det(x) for x in BRACKET]
        assert endpoints[0] * endpoints[1] < 0
        xp = brentq(det, *BRACKET, xtol=1e-15)
        s = xp*M**2
        E = math.sqrt(xp)*m
        assert X2 < xp < 4
        # Direct check on the original channel-basis determinant.
        T2, T4 = iam.T2_T4_matrix_I0J0(s, M, M, M, F, L, MU, n)
        check = iam.iam_denom_M_det(T2, T4, s, [(M, M)]*3, eps) / unit**3
        assert abs(check) < 1e-12
        # Simple pole test. D is real symmetric here. For a unit null
        # vector v, Res_s(t_11) = (t2_1*v_1)^2 / (v^T (dD/ds) v).
        w, vectors = np.linalg.eigh(matrix(xp, eps))
        idx = np.argmin(abs(w))
        v = vectors[:, idx]
        gap = min(abs(np.delete(w, idx)))
        assert abs(w[idx]) < 1e-12 and gap > .1
        h = 1e-5
        slope = v @ (matrix(xp+h, eps) - matrix(xp-h, eps)) @ v / (2*h)
        numerator = (waves(xp)[0][0].real * v[0])**2
        residue = numerator*m*m/(slope*unit)
        assert slope > 1 and numerator > 0 and abs(v[0]) > .99
        poles[label] = dict(eps=bits, E_MeV=E, E_over_M0=E/m, x=xp,
                            bracket_scaled_det=endpoints,
                            abs_scaled_det_at_root=abs(check),
                            min_other_abs_eigenvalue=gap,
                            scaled_slope_x=slope, numerator_11=numerator,
                            residue_11_MeV2=residue)

    def denom(E):
        s = E*E
        a, b = iam.equal_mass_irreps(s, M, F, L, MU, n)
        return a[0]-b[0]+2j*iam.sigma_pq(s, M, M)*a[0]**2

    broad = solve_checked(denom, .312-.145j)
    es = [p["E_MeV"] for p in poles.values()]
    row = dict(M0_MeV=m, n_gl=n, E2_MeV=math.sqrt(X2)*m,
               threshold_MeV=2*m, min_max_E_MeV=[min(es), max(es)],
               subthreshold=poles, broad_V_m_hG_MeV=coordinates(broad))
    if diagnostic:
        # Scalar mIAM diagnostic ONLY for the decoupled V singlet.
        # Gomez Nicola, Pelaez & Rios, arXiv:0712.2763, Eqs. (14),(16),
        # with x replacing s throughout. Use x_A to NLO.
        def b(x):
            return waves(x)[1][0].real
        dx = step
        da = 1.5 * unit
        db = (b(X2-2*dx) - 8*b(X2-dx) + 8*b(X2+dx) - b(X2+2*dx))/(12*dx)
        b2 = b(X2)
        xa = X2 - b2/da

        def shift(x):
            return b2 - (X2-xa)*(x-X2)*(da-db)/(x-xa)

        xp = poles["V"]["x"]
        assert 0 < xa < X2 < xp
        # At the plain-IAM pole the mIAM denominator equals shift(xp).
        assert abs(shift(xp)) > 0.1*abs(b2)
        modified = solve_checked(lambda E: denom(E)+shift((E/M)**2), broad)
        row["singlet_mIAM_check"] = dict(
            derivative_step_x=dx, E_A_NLO_MeV=math.sqrt(xa)*m, t4_at_x2=b2,
            A_at_plain_spurious_pole=shift(xp),
            broad_V_m_hG_MeV=coordinates(modified),
            abs_change_broad_MeV=abs(modified-broad)*1000)
        row["equal_mass_cross_check"] = check_mass_limit(m, n)
    return row


def main():
    prior = prior_comparison()
    rows = []
    conv = {}
    for mass in (50, 20, 10, 5, 2, 1):
        row = one_mass(mass, 48, mass in (20, 5))
        rows.append(row)
        lo, hi = row["min_max_E_MeV"]
        res = row["subthreshold"]["V"]["residue_11_MeV2"]
        re, hg = row["broad_V_m_hG_MeV"]
        print(f"M={mass:2} MeV  Adler artifact [{lo:.10f}, {hi:.10f}] MeV"
              f"  V residue {res:.6g} MeV^2  V broad {re:.6f}-{hg:.6f}i MeV")
        if mass in (20, 5):
            summary = {}
            for n in (16, 24, 32, 64, 96):
                other = one_mass(mass, n, diagnostic=n==96, step=5e-5)
                err = max(abs(other["subthreshold"][lab]["E_MeV"] -
                              row["subthreshold"][lab]["E_MeV"]) for lab in SHEETS)
                be = math.dist(other["broad_V_m_hG_MeV"], row["broad_V_m_hG_MeV"])
                summary[str(n)] = dict(max_abs_subthreshold_change_MeV=err,
                                       abs_broad_change_MeV=be)
            conv[str(mass)] = summary
            assert err < 1e-10 and be < 1e-6
            ref = row["singlet_mIAM_check"]["abs_change_broad_MeV"]
            test = other["singlet_mIAM_check"]["abs_change_broad_MeV"]
            summary["96"].update(abs_mIAM_shift_MeV=test, derivative_step_x=5e-5,
                                 change_in_shift_MeV=abs(ref-test))
            assert abs(ref-test)<1e-11
            print("  mIAM diagnostic", row["singlet_mIAM_check"])
            print("  quadrature changes vs 48", summary)
    data = dict(LECs="GNP02_fit", mu_MeV=1000*MU, F0_MeV=1000*F,
                convention="Energy pairs [m, hG] mean m - i hG. Differences use [Re, Im].",
                Oller_Oset=prior, x_variable="s/M0^2", x2=X2,
                x_bracket=BRACKET, equal_mass=rows,
                quadrature_changes_from_n48=conv)
    (HERE / "review_checks.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
