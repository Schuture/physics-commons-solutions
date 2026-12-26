#!/usr/bin/env python3
"""Kerr mode-pair samples and dispersion examples for PC-006921.

Run directly to write results_part4_5.json. No data from previous runs
are read. The full runner uses these same functions.
"""

import json
from pathlib import Path

import mpmath as mp

MODES = (
    (0, 1, 1, "0.8"),
    (0, 1, 1, "0.95"),
    (-1, 1, 1, "0.8"),
    (-2, 2, 2, "0.8"),
    (-2, 2, 1, "0.8"),
    (-2, 2, 2, "0.95"),
)
FRACTIONS = ("0.20", "0.50", "0.85", "0.99", "1.01", "1.25")


def low_frequency_kerr(mst_solve):
    """Bautista, Huang & Kim (2411.03382), Eqs. (12), (22) and (23)."""
    q = mp.mpf("0.6")
    kap = mp.sqrt(1 - q**2)
    eps = mp.mpf("1e-4")
    rows = []
    for m in (-2, -1, 0, 1, 2):
        o = mst_solve(-2, 2, m, q, eps, nmax=30)
        u = m * q
        b5 = u * (u**2 + 4 * kap**2) * (u**2 + kap**2) / 900
        if m == 0:
            b6 = -(kap**4) * (1 + kap) / 225
        else:
            b6 = (
                45 * mp.pi * kap**2 * u**3
                + 36 * kap**4 * (mp.pi * u - 1)
                - 9 * mp.pi * u * (4 * kap**4 + u**4 + 5 * kap**2 * u**2) / mp.tanh(mp.pi * u / kap)
                + (
                    q**2
                    * (9 * mp.pi * m**3 * q - 20 * m**2 + 5 * (m**4 - 5 * m**2 + 4) * q**2 + 95)
                    - 115
                )
                * u**2
            ) / 8100
        series = -2 * (b5 * eps**5 + b6 * eps**6)
        rows.append(
            dict(
                m=m,
                T_mst=mp.nstr(o["T"], 12),
                T_2411=mp.nstr(series, 12),
                ratio=mp.nstr(o["T"] / series, 10),
                err=mp.nstr(o["err"], 4),
            )
        )
    return rows


def mode_pair(mst_solve, s, l, m, q_text, frac, nmax, seeds=(None, None)):
    """Return the +|m| and -|m| members even for a counter-rotating probe."""
    q = mp.mpf(q_text)
    ec = m * q / (1 + mp.sqrt(1 - q * q))
    eps = mp.mpf(frac) * ec
    pair = []
    for az, seed in zip((m, -m), seeds):
        out = mst_solve(s, l, az, q, eps, nmax=nmax, nu_seed=seed)
        if out["err"] > mp.mpf("1e-20") or not mp.isfinite(out["T"]):
            raise ArithmeticError(f"Check flux at {(s, l, az, q_text, frac)}")
        pair.append(out)
    return ec, eps, pair


def kerr_checks(mst_solve):
    """All 6 x 6 target pairs. A failed solve stops the run instead of being skipped."""
    checks = []
    with mp.workdps(40):
        low = low_frequency_kerr(mst_solve)
        for s, l, m, q_text in MODES:
            rows = []
            for frac in FRACTIONS:
                ec, eps, pair = mode_pair(mst_solve, s, l, m, q_text, frac, 40)
                p, n = (o["T"] for o in pair)
                if n <= 0 or ((p < 0) != (mp.mpf(frac) < 1)):
                    raise ArithmeticError(f"Unexpected flux sign at {(s, l, m, q_text, frac)}")
                row = dict(
                    eps=mp.nstr(eps, 14),
                    frac=frac,
                    T_p=mp.nstr(p, 13),
                    T_m=mp.nstr(n, 13),
                    T_sum=mp.nstr(p + n, 13),
                    err_max=mp.nstr(max(o["err"] for o in pair), 5),
                    pos=bool(p + n > 0),
                )
                # Repeat the mid-band and highest sample of each mode pair.
                # Recreate q and epsilon at the new precision as well.
                if frac in ("0.50", "1.25"):
                    with mp.workdps(55):
                        _, _, fine = mode_pair(
                            mst_solve, s, l, m, q_text, frac, 55, tuple(o["nu"] for o in pair)
                        )
                        row["refinement"] = dict(
                            max_rel_change_T=mp.nstr(
                                max(abs(a["T"] / b["T"] - 1) for a, b in zip(pair, fine)), 5
                            ),
                            abs_change_sum=mp.nstr(abs(p + n - sum(o["T"] for o in fine)), 5),
                            err_max=mp.nstr(max(o["err"] for o in fine), 5),
                        )
                rows.append(row)
            checks.append(
                dict(
                    s=s,
                    l=l,
                    m=m,
                    chi=q_text,
                    eps_c=mp.nstr(ec, 14),
                    all_pos=all(r["pos"] for r in rows),
                    rows=rows,
                )
            )
            print(
                f"Kerr {(s, l, m, q_text)}: {len(rows)} pairs, "
                f"positive sums = {sum(r['pos'] for r in rows)}, "
                f"sum at 0.50 = {rows[1]['T_sum']}",
                flush=True,
            )
        q95 = mp.mpf("0.95")
        factors = dict(m2=float(1 + 3 * q95**2), m1=float(1 - 3 * q95**2 / 4))
    return dict(
        check_2411_eq22=low, symmetric_positivity_checks=checks, paper_2612_eq171_chi095=factors
    )


def spectral_examples():
    """Sec. 3 examples. The surrounding mp.workdps context sets precision."""
    lam, c, rs = mp.mpf(10), mp.mpf(1), mp.mpf(1)
    ws = [mp.mpf("1e-3"), mp.mpf("1e-4"), mp.mpf("1e-5")]
    sr = {}
    sr["fixed_constant"] = [
        dict(w=mp.nstr(w, 4), re=mp.nstr(c * mp.log((lam**2 - w**2) / w**2), 14)) for w in ws
    ]
    sr["naive_onshell"] = [
        dict(
            w=mp.nstr(w, 4),
            re_over_w=mp.nstr(c * mp.log((lam**2 - w**2) / w**2), 14),
            rem_over_w=mp.nstr(c * mp.log1p(-(w**2) / lam**2), 6),
        )
        for w in ws
    ]
    sr["s_channel_only"] = [
        dict(w=mp.nstr(w, 4), re_minus_static_over_w=mp.nstr(c * mp.log((lam - w) / w), 14))
        for w in ws
    ]
    sr["symmetric_linear"] = [
        dict(
            w=mp.nstr(w, 4),
            re_minus_static_over_w2=mp.nstr(c * mp.log((lam - w) / (lam + w)) / w, 14),
        )
        for w in ws
    ]

    def gaussian(x):
        return mp.exp(-((x / lam) ** 2))

    def signed_integrand(x):
        return 2 * c * (1 - 2 * (x / lam) ** 2) * gaussian(x)

    cuts = [0, lam, 5 * lam, mp.inf]
    root = lam / mp.sqrt(2)
    ghost = mp.quad(signed_integrand, cuts)
    pos = mp.quad(signed_integrand, [0, root])
    neg = -mp.quad(signed_integrand, [root, 5 * lam, mp.inf])
    sr["ghost_LO"] = dict(chi_0=mp.nstr(ghost, 8), I_pos=mp.nstr(pos, 18), I_neg=mp.nstr(neg, 18))
    a1 = mp.pi * rs
    a2 = 2 * a1 / (mp.sqrt(mp.pi) * lam) + 2 / lam**2
    nlo = mp.quad(lambda x: 2 * c * (1 + a1 * x - a2 * x**2) * gaussian(x), cuts)
    sr["ghost_NLO_s0"] = dict(a2=mp.nstr(a2, 16), chi_0=mp.nstr(nlo, 8))

    v = mp.mpf("0.37")
    der = mp.quad(lambda x: -2 * v**2 * c / ((x**2 + v**2) * (1 + x**2 / lam**2)), cuts)
    closed = -mp.pi * c * lam * v / (lam + v)
    shift = mp.mpf("0.5")
    sr["derivative_p1"] = dict(
        eucl_num=mp.nstr(der, 20),
        eucl_closed=mp.nstr(closed, 20),
        diff=mp.nstr(abs(der - closed), 5),
        kerr_corot_Re_chi0=mp.nstr(-mp.pi * c * lam * shift**2 / (lam**2 + shift**2), 16),
    )

    # expm1 avoids loss of the O(x^2) term at small x.
    def half_integrand(x):
        u = (x / lam) ** 2
        if u == 0:
            return 2 * c / lam**2
        return (2 * c / lam**2) * (mp.expm1(-u) / u + 2 * mp.exp(-u))

    half = mp.quad(half_integrand, cuts)
    sr["half_int_positive"] = dict(leading_real_coeff=mp.nstr(half, 8))

    # On 0<x<=b impose detailed balance. Above b keep only the positive
    # mass branch, so neither integral uses masses with mu^2 < 0.
    beta, b = mp.mpf(2), mp.mpf("0.5")
    base = mp.quad(lambda x: 2 * c * gaussian(x), cuts)

    def paired_integrand(x):
        if x == 0:
            return 2 * c
        return 2 * c * gaussian(x) * (-1 / mp.expm1(-beta * x) - 1 / mp.expm1(beta * x))

    paired = mp.quad(paired_integrand, [0, b]) + mp.quad(
        lambda x: 2 * c * gaussian(x), [b, lam, 5 * lam, mp.inf]
    )
    sr["detailed_balance_pair"] = dict(
        I_pair=mp.nstr(paired, 20), I_base=mp.nstr(base, 20), diff=mp.nstr(abs(paired - base), 5)
    )

    # Determine A from an analytic absorption integral and a bump quadrature.
    # Check the paired integral separately on different panels.
    lo, mid, width = mp.mpf("0.1"), mp.mpf("0.25"), mp.mpf("0.03")

    def bump(x):
        return mp.exp(-(((x - mid) / width) ** 2))

    unit = mp.quad(lambda x: 2 * bump(x) / x, [lo, mid, b])
    amp = c * lam * mp.sqrt(mp.pi) / unit
    total = (
        mp.quad(lambda x: 2 * c * gaussian(x), [0, lo])
        + mp.quad(
            lambda x: 2 * (c * gaussian(x) - amp * bump(x) / x),
            [lo, mid - 2 * width, mid + width, b],
        )
        + mp.quad(lambda x: 2 * c * gaussian(x), [b, 2 * lam, mp.inf])
    )
    sr["below_threshold_caveat"] = dict(
        I_Ws=mp.nstr(base, 16),
        A_sol=mp.nstr(amp, 16),
        chi_0=mp.nstr(total, 8),
        Im_chi_025=mp.nstr(mp.pi * (c * mid * gaussian(mid) - amp), 12),
    )
    residuals = [ghost, pos - neg, nlo, der - closed, half, paired - base, total]
    if not all(abs(v) < mp.mpf("1e-35") for v in residuals):
        raise ArithmeticError(f"Check the spectral quadratures: {residuals}")
    return sr


def run(mst_solve):
    results = {"kerr": kerr_checks(mst_solve), "spectral_tests": {}}
    for dps in (50, 80):
        with mp.workdps(dps):
            sr = spectral_examples()
            results["spectral_tests"][f"dps_{dps}"] = sr
            print(
                f"dps={dps}, signed moment = {sr['ghost_LO']['chi_0']}, "
                f"half-integer coefficient = {sr['half_int_positive']['leading_real_coeff']}, "
                f"emission example = {sr['below_threshold_caveat']['chi_0']}",
                flush=True,
            )
    out = Path(__file__).resolve().with_name("results_part4_5.json")
    out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Saved {out.name}", flush=True)
    return results


if __name__ == "__main__":
    from verify_pc006921 import mst_solve

    run(mst_solve)
