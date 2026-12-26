#!/usr/bin/env python3
"""PC-004999. Reproduce the symbolic checks, canonical fit and threshold diagnostics.

Run with Python 3, mpmath and SymPy.  All inputs are included below.  The default
output is results_data.json beside this file.  Use --check to compare without
writing.  The benchmark is a fixed point, not the result of a new search.
"""
import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import mpmath as mp
import sympy as sp

if __package__:
    from . import row_spaces
else:
    import row_spaces


# Numerical inputs for Sections 5 and 6.  Treat decimals as strings until the
# requested working precision is set.  The six *effective* ratios are the
# coefficients of the row polynomials in the originally fitted numerical
# matrices.  They are not the superpotential ratios (see benchmark()).
TAU_BF = ("-0.47462628480304647", "0.9234481320858098")
FIT_RATIOS = (
    "-44.1292867494265", "748.7076925875951", "0.008503577317622342",
    "0.041585820417791464", "-11.646702528532796", "-0.01497191316178569",
)
RATIO_NAMES = ("bu1_over_au", "bu2_over_au", "gu_over_au",
               "bd_over_ad", "gd1_over_ad", "gd2_over_ad")
CANONICAL_NAMES = ("bu1c_over_auc", "bu2c_over_auc", "guc_over_auc",
                   "bdc_over_adc", "gd1c_over_adc", "gd2c_over_adc")
KU, KD = (1, 5, 6), (2, 4, 6)
# Table 1 of arXiv:2505.20395v2.  mt and mb set the two scales separately.
OBS_NAMES = ("mu_mc", "mc_mt", "md_ms", "ms_mb", "s12sq", "s13sq", "s23sq", "delta_pi")
TARGET = ("0.00193", "0.00282", "0.0505", "0.0182", "0.0508", "0.0000122", "0.00161", "0.385")
SIGMA = ("0.00060", "0.00012", "0.0062", "0.0010", "0.0003", "0.0000009", "0.00005", "0.017")
MT, MB, VEV, TAN_BETA = "87.5", "0.97", "174", "10"
SCAN_BH = -12
RE_S = 2


def trace(M):
    return sum(M[i, i] for i in range(M.rows))


def parts(z):
    return [float(z.real), float(z.imag)]


def verify(condition, message):
    if not condition:
        raise AssertionError(message)


def eta(tau, N=180):
    q = mp.exp(2j * mp.pi * tau)
    p = mp.mpc(1)
    qn = q
    for _ in range(1, N + 1):
        p *= (1 - qn)
        qn *= q
    return mp.exp(1j * mp.pi * tau / 12) * p


def E_ser(k, tau, N=180):
    q = mp.exp(2j * mp.pi * tau)
    norm = {2: -24, 4: 240, 6: -504}[k]
    s = mp.mpc(1)
    qn = q
    for n in range(1, N + 1):
        sig = 0
        r = int(n ** 0.5)
        for d in range(1, r + 1):
            if n % d == 0:
                sig += d ** (k - 1)
                if d * d != n:
                    sig += (n // d) ** (k - 1)
        s += norm * sig * qn
        qn *= q
    return s


def A4_Y2(tau, N=180):
    w = mp.exp(2j * mp.pi / 3)
    l1 = -E_ser(2, tau / 3, N=N) / 24
    l2 = -E_ser(2, (tau + 1) / 3, N=N) / 24
    l3 = -E_ser(2, (tau + 2) / 3, N=N) / 24
    l0 = -E_ser(2, 3 * tau, N=N) / 24
    Y1 = l1 + l2 + l3 - 27 * l0
    Y2 = -2 * (l1 + w ** 2 * l2 + w * l3)
    Y3 = -2 * (l1 + w * l2 + w ** 2 * l3)
    return Y1, Y2, Y3


def A4_PT_mat(tau, g, kind, N=180):
    Y1, Y2, Y3 = A4_Y2(tau, N=N)
    Y4_1 = Y1 ** 2 - Y2 * Y3
    Y4_2 = Y3 ** 2 - Y1 * Y2
    Y4_3 = Y2 ** 2 - Y1 * Y3
    s6_1 = Y1 ** 2 + 2 * Y2 * Y3
    s6_2 = Y3 ** 2 + 2 * Y1 * Y2
    Y6 = [s6_1 * Y1, s6_1 * Y2, s6_1 * Y3]
    Y6p = [s6_2 * Y3, s6_2 * Y1, s6_2 * Y2]
    if kind == "2212":
        Yt = [Y6[i] + g * Y6p[i] for i in range(3)]
        return mp.matrix([[Yt[0], Yt[2], Yt[1]], [Y4_2, Y4_1, Y4_3], [Y3, Y2, Y1]])
    elif kind == "2306":
        Yt = [g * Y6[i] + Y6p[i] for i in range(3)]
        return mp.matrix([[Yt[2], Yt[1], Yt[0]], [Y4_3, Y4_2, Y4_1], [Y3, Y2, Y1]])
    raise ValueError(kind)


def y1_S4p(tau, N=180):
    h1, h2, h4 = (eta(m*tau, N=N) for m in (1, 2, 4))
    e1 = h4**4 / h2**2
    e2 = h2**10 / (h4**4 * h1**4)
    e3 = h2**4 / h1**2
    return e2, 2 * mp.sqrt(2) * e3, 4 * e1


def forms_S4p(tau, N=180):
    return triplet_polynomials(*y1_S4p(tau, N=N))


def triplet_polynomials(x, w, z):
    """Section 5.1 in variables satisfying w^2 = 2 x z."""
    e4 = x ** 4 + 14 * x ** 2 * z ** 2 + z ** 4
    e6 = x ** 6 - 33 * x ** 4 * z ** 2 - 33 * x ** 2 * z ** 4 + z ** 6
    y3_1h = w * (x ** 2 - z ** 2)  # = 2*sqrt(2)*eta(tau)^6
    Y1_3hp = [x, w, z]
    Y2_3 = [-w * z, (-x ** 2 + z ** 2) / 2, x * w]
    Y3_3hp = [x * (-x ** 2 / 5 + z ** 2), 2 * w * (x ** 2 + z ** 2) / 5, z * (x ** 2 - z ** 2 / 5)]
    Y3_3h = [z * (3 * x ** 2 + z ** 2), -4 * x * w * z, x * (x ** 2 + 3 * z ** 2)]
    Y4_3 = [w * z * (-7 * x ** 2 - z ** 2), x ** 4 - z ** 4, x * w * (x ** 2 + 7 * z ** 2)]
    return {
        "E4": e4, "E6": e6, "Y3_1h": y3_1h,
        "Y1_3hp": Y1_3hp, "Y2_3": Y2_3, "Y3_3hp": Y3_3hp, "Y3_3h": Y3_3h, "Y4_3": Y4_3,
        "Y5_a": [e4 * c for c in Y1_3hp],
        "Y5_b": [y3_1h * c for c in Y2_3],
        "Y6p": [y3_1h * c for c in Y3_3hp],
        "Y6_a": [e4 * c for c in Y2_3],
        "Y6_b": [y3_1h * c for c in Y3_3h],
    }


def prow(v):
    return [v[2], -v[1], v[0]]


def Yu_Yd_S4p(tau, bu1, bu2, gu, bd, gd1, gd2, au=1, ad=1, N=180):
    """Holomorphic row polynomials. Apply physical_rows separately for masses."""
    F = forms_S4p(tau, N=N)
    Yu = mp.matrix([
        [au * c for c in prow(F["Y1_3hp"])],
        [au * (bu1 * prow(F["Y5_a"])[j] + bu2 * prow(F["Y5_b"])[j]) for j in range(3)],
        [au * gu * c for c in prow(F["Y6p"])],
    ])
    Yd = mp.matrix([
        [ad * c for c in prow(F["Y2_3"])],
        [ad * bd * c for c in prow(F["Y4_3"])],
        [ad * (gd1 * prow(F["Y6_a"])[j] + gd2 * prow(F["Y6_b"])[j]) for j in range(3)],
    ])
    return Yu, Yd


def svd_ckm_mp(Yu, Yd):
    """High-precision SVD of 3x3 complex matrices via Hermitian eigendecomposition."""
    def eig_sorted(M):
        H = M.H * M
        vals, vecs = mp.eigh(H)
        # Ensure ascending real eigenvalues
        idx = sorted(range(3), key=lambda i: mp.re(vals[i]))
        s = [mp.sqrt(max(mp.re(vals[i]), mp.mpf(0))) for i in idx]
        V = mp.matrix([[vecs[r, c] for c in idx] for r in range(3)])
        return s, V

    su, Vu = eig_sorted(Yu)
    sd, Vd = eig_sorted(Yd)
    V = Vu.H * Vd
    Vus, Vcb, Vub = abs(V[0, 1]), abs(V[1, 2]), abs(V[0, 2])
    J = mp.im(V[0, 1] * V[1, 2] * mp.conj(V[0, 2]) * mp.conj(V[1, 1]))
    s13 = Vub
    c13 = mp.sqrt(1 - s13 ** 2)
    s12 = Vus / c13
    c12 = mp.sqrt(1 - s12 ** 2)
    s23 = Vcb / c13
    c23 = mp.sqrt(1 - s23 ** 2)
    cos_d = (abs(V[1, 0]) ** 2 - s12 ** 2 * c23 ** 2 - c12 ** 2 * s23 ** 2 * s13 ** 2) / (
        2 * s12 * c12 * s23 * c23 * s13
    )
    sin_d = J / (s12 * c12 * s23 * c23 * s13 * c13 ** 2)
    delta_deg = mp.atan2(sin_d, cos_d) * 180 / mp.pi
    return su, sd, V, J, delta_deg


def theta_constants_2606(tau, M=30):
    th = []
    for i in range(1, 5):
        s = mp.mpc(0)
        for n in range(-M, M + 1):
            s += mp.exp(4j * mp.pi * tau * (n + mp.mpf(i - 1) / 4) ** 2)
        th.append(s)
    vth = []
    for i in range(1, 9):
        s = mp.mpc(0)
        for n in range(-M, M + 1):
            s += mp.exp(8j * mp.pi * tau * (n + mp.mpf(i - 1) / 8) ** 2)
        vth.append(s)
    return th, vth


def Y_2606_H2_H5(tau, M=30):
    t, v = theta_constants_2606(tau, M=M)
    y60 = [
        -4 * (v[0] + v[4]) * (v[2] + v[6]) * (v[3] * v[5] + v[1] * v[7]),
        (v[1] ** 2 + v[3] ** 2 + v[5] ** 2 + v[7] ** 2) * (v[0] + v[4]) ** 2
        + 2 * (v[2] + v[6]) ** 2 * (v[1] * v[5] + v[3] * v[7]),
        4 * (v[2] * v[4] - v[0] * v[6]) * (v[0] * v[2] - v[4] * v[6]),
        (v[0] ** 2 - v[4] ** 2) ** 2 - (v[2] ** 2 - v[6] ** 2) ** 2,
        -2 * (v[1] * v[5] + v[3] * v[7]) * (v[0] + v[4]) ** 2
        - (v[2] + v[6]) ** 2 * (v[1] ** 2 + v[3] ** 2 + v[5] ** 2 + v[7] ** 2),
        -4 * (v[0] + v[4]) * (v[2] + v[6]) * (v[1] * v[3] + v[5] * v[7]),
    ]
    y64 = [
        mp.sqrt(2) * (t[0] ** 2 * (t[1] * v[3] + t[3] * v[5])
                      + t[2] * (t[1] + t[3]) * t[0] * (v[1] + v[7])
                      + t[2] ** 2 * (t[3] * v[3] + t[1] * v[5])),
        mp.sqrt(2) * (t[1] * (t[0] ** 2 * v[7] + t[2] * t[0] * (v[3] + v[5]) + t[2] ** 2 * v[1])
                      + t[3] * (t[0] ** 2 * v[1] + t[2] * t[0] * (v[3] + v[5]) + t[2] ** 2 * v[7])),
        (t[2] ** 3 - t[0] ** 2 * t[2]) * (v[0] - v[4]) - t[0] * (t[1] ** 2 - t[3] ** 2) * (v[2] - v[6]),
        (t[0] * t[2] ** 2 - t[0] ** 3) * (v[0] - v[4]) - t[2] * (t[1] ** 2 - t[3] ** 2) * (v[2] - v[6]),
        mp.sqrt(2) * (t[1] + t[3]) * (t[2] * (t[1] * v[3] + t[3] * v[5]) + t[0] * (t[1] * v[1] + t[3] * v[7])),
        -mp.sqrt(2) * (t[1] + t[3]) * (t[0] * (t[3] * v[3] + t[1] * v[5]) + t[2] * (t[3] * v[1] + t[1] * v[7])),
    ]
    H2 = mp.matrix([
        [-y60[0], -y60[5], mp.sqrt(2) * y60[4]],
        [mp.sqrt(2) * y60[2], mp.sqrt(2) * y60[3], 0],
        [y60[5], y60[0], mp.sqrt(2) * y60[1]],
    ])
    H5 = mp.matrix([
        [-mp.sqrt(2) * y64[2], 0, mp.sqrt(2) * y64[3]],
        [y64[4], -mp.sqrt(2) * y64[0], -y64[5]],
        [-y64[5], -mp.sqrt(2) * y64[1], y64[4]],
    ])
    return H2, H5


def physical_rows(tau, Yu_hol, Yd_hol, Y_dil=1):
    """At fixed moduli, return e^(K0/2) times the canonically rescaled Yukawas.

    If alpha already contains the common 1/sqrt(Y_dil), pass Y_dil=1.
    Q is a weight-one triplet.  Right-handed fields label rows.
    """
    y = 2 * tau.imag
    verify(y > 0 and Y_dil > 0, "kinetic terms must be positive")
    return tuple(mp.diag([mp.sqrt(y ** k / Y_dil) for k in weights]) * M
                 for M, weights in ((Yu_hol, KU), (Yd_hol, KD)))


def observables(su, sd, V, delta_deg):
    s13sq = abs(V[0, 2]) ** 2
    c13sq = 1 - s13sq
    return (su[0] / su[1], su[1] / su[2], sd[0] / sd[1], sd[1] / sd[2],
            abs(V[0, 1]) ** 2 / c13sq, s13sq, abs(V[1, 2]) ** 2 / c13sq, delta_deg / 180)


def vevs():
    t = mp.mpf(TAN_BETA)
    vd = mp.mpf(VEV) / mp.sqrt(1 + t * t)
    return vd * t, vd


@dataclass
class Point:
    tau: mp.mpc
    y: mp.mpf
    ratios: tuple
    au: mp.mpf  # alpha_u (common positive dilaton factor absorbed)
    ad: mp.mpf
    hol: tuple  # same reduced convention
    phys: tuple
    su: list
    sd: list
    V: mp.matrix
    J: mp.mpf
    delta: mp.mpf
    obs: tuple
    pulls: tuple
    chi2: mp.mpf
    det: mp.mpc
    coeff: mp.mpf
    hol_err: mp.mpf
    phys_err: mp.mpf


def benchmark(N=180):
    """Reparameterize the fixed fit and match the top and bottom masses.

    Recompute each scale using a physical singular value with unit reduced
    alpha.  No fit result is read back from the output JSON.
    """
    t = mp.mpc(*TAU_BF)
    y = 2 * t.imag
    effective = tuple(map(mp.mpf, FIT_RATIOS))
    # Ratios to the first row, separately for up and down.
    r = tuple(v / mp.sqrt(y ** power)
              for v, power in zip(effective, (4, 4, 5, 2, 4, 4)))
    _, b2, gu, bd, _, gd2 = r
    vu, vd = vevs()
    unit = physical_rows(t, *Yu_Yd_S4p(t, *r, N=N))
    su0, sd0, *_ = svd_ckm_mp(*unit)
    au = mp.sign(b2 * gu * bd * gd2) * mp.mpf(MT) / (vu * su0[-1])
    ad = mp.mpf(MB) / (vd * sd0[-1])
    hol = Yu_Yd_S4p(t, *r, au=au, ad=ad, N=N)
    phys = physical_rows(t, *hol)
    su, sd, V, J, delta = svd_ckm_mp(*phys)
    obs = observables(su, sd, V, delta)
    pulls = tuple((v - mp.mpf(m)) / mp.mpf(s) for v, m, s in zip(obs, TARGET, SIGMA))
    chi2 = sum(z * z for z in pulls)
    coeff = mp.mpf(288)**2 / 5 * au**3 * ad**3 * b2 * gu * bd * gd2
    exact = coeff * eta(t, N=N)**48
    det = mp.det(phys[0] * phys[1])
    hol_err = abs(mp.det(hol[0] * hol[1]) / exact - 1)
    phys_err = abs(det / (y**12 * exact) - 1)
    return Point(t, y, r, au, ad, hol, phys, su, sd, V, J, delta, obs, pulls, chi2,
                 det, coeff, hol_err, phys_err)


def check_fit(p, mod_err):
    """Checks that would fail if the row factors were omitted or applied twice."""
    t, y, r = p.tau, p.y, p.ratios
    vu, vd = vevs()
    effective = (r[0] * y**2, r[1] * y**2, r[2] * y**2 * mp.sqrt(y),
                 r[3] * y, r[4] * y**2, r[5] * y**2)
    old = tuple(map(mp.mpf, FIT_RATIOS))
    verify(max(abs(x / z - 1) for x, z in zip(effective, old)) < mp.mpf("1e-45"),
           "inverse map of the six ratios")
    # Negative control only.  Treating the old matrix coefficients as
    # superpotential ratios puts the row factors in a second time.
    bad = physical_rows(t, *Yu_Yd_S4p(t, *old))
    bu, bd, bV, _, bdelta = svd_ckm_mp(*bad)
    bad_obs = observables(bu, bd, bV, bdelta)
    verify(mp.mpf(".00894") < bad_obs[0] < mp.mpf(".00896") and
           mp.mpf(".000826") < bad_obs[1] < mp.mpf(".000828"), "negative control")
    # The actual matrices must agree entry by entry with the effective fit.
    auc, adc = p.au * mp.sqrt(y), p.ad * y
    fit = Yu_Yd_S4p(t, *old, au=auc, ad=adc)
    matrix_err = max(mp.norm(a - b) / mp.norm(b) for a, b in zip(p.phys, fit))
    # Undo absorption of the common factor and use the full SUGRA prescription.
    Y = 2 * RE_S + 3 * mp.log(y) / (8 * mp.pi**2)
    awu, awd = mp.sqrt(Y) * p.au, mp.sqrt(Y) * p.ad
    full = Yu_Yd_S4p(t, *r, au=awu, ad=awd)
    full_phys = physical_rows(t, *full, Y_dil=Y)
    full_err = max(mp.norm(a - b) / mp.norm(b) for a, b in zip(p.phys, full_phys))
    full_det_err = abs(p.det / (mp.det(full[0] * full[1]) * y**12 / Y**3) - 1)
    # Independent linear algebra route: direct SVD, no normal equations.
    direct_u, direct_d = (mp.svd(M, compute_uv=False) for M in p.phys)
    s_err = max(abs(values[2 - i] / s[i] - 1)
                for values, s in ((direct_u, p.su), (direct_d, p.sd)) for i in range(3))
    verify(max(mod_err, matrix_err, full_err, full_det_err, p.phys_err, p.hol_err)
           < mp.mpf("1e-40"), "modular or determinant check")
    verify(s_err < mp.mpf("1e-40"), "direct singular values")
    verify(p.chi2 < mp.mpf("2e-21") and p.J > 0 and p.coeff > 0, "fit, J or sign")
    verify(abs(vu * p.su[-1] - mp.mpf(MT)) < mp.mpf("1e-42") and
           abs(vd * p.sd[-1] - mp.mpf(MB)) < mp.mpf("1e-42"), "mass scales")
    verify(abs(t) > 1 and abs(t.real) < mp.mpf("0.5"), "fundamental domain")
    return {
        "re_tau": float(t.real), "im_tau": float(t.imag), "y": float(y),
        "abs_tau": float(abs(t)), "abs_q": float(mp.exp(-2 * mp.pi * t.imag)),
        "weights_u": KU, "weights_d": KD,
        "normalization": "au, ad absorb 1/sqrt(Y). Ratios are superpotential ratios.",
        "au": float(p.au), "ad": float(p.ad), **dict(zip(RATIO_NAMES, map(float, r))),
        "input_decimals": {
            "tau": TAU_BF, "au": mp.nstr(p.au, 32), "ad": mp.nstr(p.ad, 32),
            **{name: mp.nstr(x, 32) for name, x in zip(RATIO_NAMES, r)},
        },
        "unabsorbed": {"Re_S": RE_S, "delta_GS": -3, "Y": float(Y),
                       "alpha_u_W": float(awu), "alpha_d_W": float(awd)},
        "canonical_first_row": {"au_c": float(auc), "ad_c": float(adc)},
        "canonical_kQ1_ratios": dict(zip(CANONICAL_NAMES, map(float, effective))),
        "max_relative_matrix_error_vs_effective_fit": float(matrix_err),
        "max_relative_matrix_error_vs_full_K": float(full_err),
        "control_old_ratios_with_row_factors": dict(zip(OBS_NAMES, map(float, bad_obs))),
        "v_GeV": float(VEV), "tan_beta": float(TAN_BETA),
        "m_t_GeV": float(vu * p.su[-1]), "m_b_GeV": float(vd * p.sd[-1]),
        "physical_Yukawas_su": list(map(float, p.su)), "physical_Yukawas_sd": list(map(float, p.sd)),
        "direct_SVD_max_sv_rel_err": float(s_err),
        "observable_order": OBS_NAMES, "obs_2505_Table1": list(map(float, p.obs)),
        "target_2505_Table1": list(map(float, TARGET)), "sigma_2505_Table1": list(map(float, SIGMA)),
        "pulls": list(map(float, p.pulls)), "chi2_mp50": float(p.chi2),
        "Vus": float(abs(p.V[0, 1])), "Vcb": float(abs(p.V[1, 2])),
        "Vub": float(abs(p.V[0, 2])), "delta_CKM_deg": float(p.delta), "J_CP": float(p.J),
        "max_S_T_err_mp50": float(mod_err),
        "det_YuYd_coeff_sign": int(mp.sign(p.coeff)),
        "det_YuYd_holomorphic_rel_err_mp50": float(p.hol_err),
        "det_YuYd_canonical_rel_err_mp50": float(p.phys_err),
        "det_canonical_vs_full_holomorphic_times_y12_over_Y3": float(full_det_err),
    }


def refit_check():
    """Solve the eight local fit equations directly in superpotential coordinates.

    The seed is the earlier starting point converted to these coordinates and
    rounded. The two overall scales cancel from all eight equations.
    """
    with mp.workdps(42):
        seed = tuple(map(mp.mpf, (
            "-0.47574037", "0.92381798", "-12.923716", "219.50657", "0.0018344966",
            "0.022739331", "-3.4566468", "-0.0044763414",
        )))

        def pulls(*v):
            t = mp.mpc(*v[:2])
            hol = Yu_Yd_S4p(t, *v[2:], N=30)
            su, sd, V, _, delta = svd_ckm_mp(*physical_rows(t, *hol))
            obs = observables(su, sd, V, delta)
            return tuple((x - mp.mpf(mu))/mp.mpf(s) for x, mu, s in zip(obs, TARGET, SIGMA))

        solution = mp.findroot(pulls, seed, tol=mp.mpf("1e-29"), maxsteps=12)
        verify(max(map(abs, pulls(*solution))) < mp.mpf("1e-20"), "local refit residual")
        p = benchmark()
        previous = (p.tau.real, p.tau.imag) + p.ratios
        distance = max(abs(x/y - 1) for x, y in zip(solution, previous))
        verify(distance < mp.mpf("1e-10"), "local refit vs benchmark")
        print("Local canonical refit passed. Maximum relative parameter change =",
              mp.nstr(distance, 6))


def convergence():
    # At fixed dps change the product cutoff.  At large cutoff change dps.
    # Reparse decimal inputs and rematch the two masses on each run.
    rows = []
    with mp.workdps(100):
        ref = benchmark(300)
    for dps, N in [(50, 4), (50, 8), (50, 16), (30, 60), (30, 120),
                   (50, 120), (50, 180), (80, 240)]:
        with mp.workdps(dps):
            p = benchmark(N)
        with mp.workdps(100):
            row = {
                "dps": dps, "N_terms": N,
                "rel_err_holomorphic_identity": float(p.hol_err),
                "rel_err_det_identity": float(p.phys_err),
                "rel_err_det_vs_ref": float(abs(p.det / ref.det - 1)),
                "rel_err_J_vs_ref": float(abs(p.J / ref.J - 1)),
                "abs_err_delta_deg_vs_ref": float(abs(p.delta - ref.delta)),
                "max_abs_obs_diff_vs_ref": float(max(abs(a - b) for a, b in zip(p.obs, ref.obs))),
            }
            if N >= 60:
                verify(max(v for k, v in row.items() if k not in ("dps", "N_terms"))
                       < 10**(-dps + 12), "benchmark convergence")
            rows.append(row)
    return rows


def anomaly_embedding():
    """Use the fields in Section 5.3 directly, including the stated e^c weights.

    Each record lists (dimension of flavor representation, determinant exponent,
    modular weight, 2T3 with multiplicity, 2T2 with multiplicity, SM dimension, 6Y).
    Determinant exponents already include the entire flavor representation.
    """
    fields = (
        [(3, 0, 1, 2, 3, 6, 1)]  # Q
        + [(1, n, k, 1, 0, 3, -4) for n, k in zip((9, 9, 6), KU)]
        + [(1, 0, k, 1, 0, 3, 2) for k in KD]
        + [(1, n, k, 0, 1, 2, -3) for n, k in ((9, 2), (0, 0), (0, 0))]
        + [(1, 0, k, 0, 0, 1, 6) for k in (2, 1, 1)]
        + [(1, 0, 0, 0, 1, 2, h) for h in (3, -3)]
    )
    a3, a2, ay = sp.Integer(3), sp.Integer(2), sp.Integer(0)
    n3, n2, ny = 0, 0, sp.Integer(0)
    for d, n, k, t3, t2, dim, h in fields:
        ty = sp.Rational(2 * dim * h**2, 36)
        coeff = d * (k - sp.Rational(1, 2))
        a3 += coeff * t3
        a2 += coeff * t2
        ay += coeff * ty
        n3 += t3 * n
        n2 += t2 * n
        ny += ty * n
    verify((a3, a2, ay, n3, n2, ny) == (27, 6, 40, 24, 9, 73), "anomaly sums")
    dgs = -3
    b3, b2, by = a3 + dgs, a2 + dgs, ay + sp.Rational(5, 3) * dgs
    verify((n3 + b3) % 12 == (n2 + b2) % 12 == (ny + by) % 12 == 0, "finite anomalies")
    verify((36 * (ny + by)) % 12 == 0, "integer hypercharge")
    return {
        "k_W": 1, "k_Hu": 0, "k_Hd": 0, "k_Q": 1, "k_uc": KU, "k_dc": KD,
        "k_L": [2, 0, 0], "k_ec": [2, 1, 1], "n_L": [9, 0, 0], "n_ec": [0, 0, 0],
        "delta_GS": dgs, "hidden": {"C_h": 3, "B_tilde_h": 0, "kappa_h": 1},
        "SU3_c": {"A_3": int(a3), "n_3_mod12": n3 % 12, "B_tilde_3": int(b3),
                  "check_13b": bool((n3 + b3) % 12 == 0)},
        "SU2_L": {"A_2": int(a2), "n_2_mod12": n2 % 12, "B_tilde_2": int(b2),
                  "check_13b": bool((n2 + b2) % 12 == 0)},
        "U1_Y_GUT": {"A_Y": int(ay), "B_tilde_Y": int(by), "kappa_Y": "5/3",
                     "sum_2Y2_m_n_lift": int(ny), "sum_2Y2_m_n_mod12": int(ny % 12),
                     "check_Y_mod12": bool((ny + by) % 12 == 0),
                     "A_1": int(sp.Rational(3, 5) * ay), "B_tilde_1": int(sp.Rational(3, 5) * by),
                     "n_6Y": int(36 * ny), "B_tilde_6Y": int(36 * by)},
    }


@dataclass(frozen=True)
class Threshold:
    """Color and pure hidden sectors, unit levels, trivial finite characters.

    K_Y=48 is the comparison texture only.  k_W=1 in both illustrations.
    """
    K_Y: int
    B3: int
    dGS: int
    Ch: int
    Bh: int

    def check(self):
        if self.K_Y not in (24, 48) or self.Ch != 3:
            raise ValueError("outside the two level-one examples")
        if any(type(k) is not int for k in (self.K_Y, self.B3, self.dGS, self.Ch, self.Bh)):
            raise ValueError("these examples have integer thresholds")
        if self.B3 - self.dGS != self.K_Y + 3:
            raise ValueError("color continuous anomaly")
        if self.Bh - self.dGS != self.Ch:
            raise ValueError("hidden continuous anomaly")
        if self.B3 % 12 or self.Bh % 12:
            raise ValueError("nontrivial color or hidden eta multiplier")
        if self.K_Y - self.B3 + self.Bh:
            raise ValueError("uncancelled eta power in A_SG")

    def record(self):
        self.check()
        return {
            "K_Y": self.K_Y, "C_h": self.Ch, "B_tilde_h": self.Bh, "delta_GS": self.dGS,
            "B_tilde_3": self.B3, "A_3": self.K_Y + 3, "A_h": self.Ch,
            "n_3_mod12": 0, "n_h_mod12": 0,
            "color_continuous_residual": self.B3 - self.dGS - (self.K_Y + 3),
            "hidden_continuous_residual": self.Bh - self.dGS - self.Ch,
            "color_finite_mod12": self.B3 % 12, "hidden_finite_mod12": self.Bh % 12,
            "condensate_character_exponent_mod12": (-self.Bh // self.Ch) % 12,
            "eta2_power_in_A_SG": self.K_Y - self.B3 + self.Bh,
        }


def threshold(Bh, K_Y=24):
    c = Threshold(K_Y, K_Y + Bh, Bh - 3, 3, Bh)
    c.check()
    return c


def check_guards():
    # Negative tests. Perturb just one type of constraint at a time.
    # The family b=1 satisfies both continuous tests but fails both characters.
    for bad, expected in [(Threshold(24, 36, -3, 3, 0), "color continuous"),
                          (Threshold(24, 24, -3, 3, 12), "hidden continuous"),
                          (Threshold(24, 25, -2, 3, 1), "nontrivial")]:
        try:
            bad.check()
        except ValueError as e:
            verify(str(e).startswith(expected), "unexpected rejection")
        else:
            raise AssertionError("accepted inconsistent anomaly coefficients")


@dataclass
class SoftTerms:
    coeffs: Threshold
    y: mp.mpf
    Y: mp.mpf
    Re_f3: mp.mpf
    Re_fh: mp.mpf
    FS: mp.mpc
    Ft: mp.mpc
    tree: mp.mpc
    partial: mp.mpc
    kl: mp.mpc
    residual: mp.mpf

    def record(self):
        # F^I = -exp(K/2) Wbar R^I. The F and M values here have this
        # common factor stripped off.  Use the branch with -M positive at b=0.
        verify(all(M.real < 0 for M in (self.tree, self.partial, self.kl)), "gluino sign")
        return {
            **self.coeffs.record(), "Y": float(self.Y), "Re_f3": float(self.Re_f3),
            "Re_fh": float(self.Re_fh), "abs_Ft_over_FS": float(abs(self.Ft / self.FS)),
            "dth_tree": float(3 * mp.arg(-self.tree)),
            "dth_KL_tau_only": float(3 * mp.arg(-self.partial)),
            "dth_KL_both_F": float(3 * mp.arg(-self.kl)),
            "max_algebra_residual": float(self.residual),
        }


def sugra_F_and_M3(tau, S_re, c, N=180):
    """Compute both components by matrix inversion, checking the closed forms.

    'partial' repeats the earlier tau-only Kähler correction for comparison.
    'kl' includes K_S as well. These are specified mass combinations and
    exclude additional thresholds, running and a model of stabilization.
    """
    c.check()
    a = mp.mpf(c.dGS) / (8 * mp.pi**2)
    y = 2 * mp.im(tau)
    Y = 2 * S_re - a * mp.log(y)
    ln_eta2 = 2 * mp.log(abs(eta(tau, N=N)))
    Re_f3 = S_re + c.B3 * ln_eta2 / (8 * mp.pi**2)
    Re_fh = S_re + c.Bh * ln_eta2 / (8 * mp.pi**2)
    verify(y > 0 and Y > 0 and 1 - a/Y > 0 and min(Re_f3, Re_fh) > 0, "kinetic terms")
    KS = -1 / Y
    Kt = 1j / y * (1 - a/Y)
    K = mp.matrix([
        [1 / Y**2, -1j * a / (y * Y**2)],
        [1j * a / (y * Y**2), (1 - a/Y + (a/Y)**2) / y**2],
    ])
    e2 = E_ser(2, tau, N=N)
    hat = e2 - 6 / (mp.pi * y)
    GS = KS - 8 * mp.pi**2 / c.Ch
    Gt = Kt - 1j * mp.pi * c.Bh / (6 * c.Ch) * e2
    # K_{I Jbar} conj(R^J) = G_I
    G = mp.matrix([GS, Gt])
    Rbar = mp.lu_solve(K, G)
    FS, Ft = (mp.conj(v) for v in Rbar)
    tree = FS + 1j * c.B3 / (48 * mp.pi) * e2 * Ft
    c3 = 3 - 6
    partial = FS + Ft * (1j * c.B3 / (48 * mp.pi) * hat + 1j * a / y
                         + 1j * c3 * a / (8 * mp.pi**2 * y * Y))
    # Matter metrics Z_i = y^(-k_i). In these level-one examples
    # sum_i 2 T_i k_i = A_3 - c_3. The sum includes gauge multiplicities.
    weighted = c.K_Y + 3 - c3
    kl = tree - (c3 * (KS * FS + Kt * Ft) + 1j * weighted / y * Ft) / (8 * mp.pi**2)
    factor = mp.pi * c.Bh * y**2 / (6 * c.Ch * (1 - a/Y))
    errors = (
        mp.norm(K * Rbar - G), abs(Ft - 1j * factor * mp.conj(hat)),
        abs(FS + 1j * a / y * Ft - Y**2 * GS),
        abs(kl - (partial + c3 * FS / (8 * mp.pi**2 * Y))),
        abs(kl - ((1 + c3/(8 * mp.pi**2 * Y)) * Y**2 * GS
                  - c.B3 / (48 * mp.pi) * factor * abs(hat)**2)),
    )
    residual = max(errors)
    verify(residual < mp.power(10, -mp.mp.dps + 10), "auxiliary fields or mass contraction")
    return SoftTerms(c, y, Y, Re_f3, Re_fh, FS, Ft, tree, partial, kl, residual)


def threshold_at_benchmark(p, b):
    c = threshold(b)
    r = sugra_F_and_M3(p.tau, RE_S, c)
    # Under S: tau'=-1/tau, S'=S-a log(tau).  The normalized F-components
    # transform as a tangent vector.  Test the combined mass, including K_S.
    a = mp.mpf(c.dGS) / (8 * mp.pi**2)
    t = p.tau
    rt = sugra_F_and_M3(-1/t, RE_S - a * mp.log(abs(t)), c)
    err = max(abs(rt.FS - r.FS + a * r.Ft / t), abs(rt.Ft - r.Ft / t**2),
              abs(rt.kl - r.kl), abs(rt.Y - r.Y))
    verify(err < mp.mpf("1e-40"), "modular S check of both F-components")
    row = {
        **r.record(), "max_modular_S_residual": float(err),
        "modular_S_image": {
            "tau": parts(-1/t), "Re_S": float(RE_S - a * mp.log(abs(t))),
            "dth_tree": float(3*mp.arg(-rt.tree)),
            "dth_KL_tau_only": float(3*mp.arg(-rt.partial)),
            "dth_KL_both_F": float(3*mp.arg(-rt.kl)),
        },
    }
    if b:
        verify(abs(3*mp.arg(-rt.partial) - 3*mp.arg(-r.partial)) > mp.mpf("1e-10"),
               "truncated expression accidentally unchanged at modular image")
    if b == 0:
        verify(max(abs(r.Ft), abs(r.tree.imag), abs(r.kl.imag)) < mp.mpf("1e-40"),
               "threshold-free alignment")
    return row


def soft_traces(p, h):
    """Retain just the derivative of the holomorphic row polynomials.

    The displacement is real, so the factors y^(k/2) are held fixed.
    Re-evaluating the fit or differentiating its ratios here would be wrong.
    """
    yp = Yu_Yd_S4p(p.tau + h, *p.ratios, au=p.au, ad=p.ad)
    ym = Yu_Yd_S4p(p.tau - h, *p.ratios, au=p.au, ad=p.ad)
    diff = [(P - M) / (2 * h) for P, M in zip(yp, ym)]
    du, dd = physical_rows(p.tau, *diff)
    U, D = p.phys
    hu, hd = p.hol
    mu, md = du * U**(-1), dd * D**(-1)
    exact = 2j * mp.pi * E_ser(2, p.tau)
    eu, ed = (abs(trace(m) / exact - 1) for m in (mu, md))
    tu, td = trace(mp.diag(KU) * mu), trace(mp.diag(KD) * md)
    # U^dagger U and D^(-1) dd act on Q, whereas dd D^(-1) acts on d^c.
    rg = trace((U.H * U) * (D**(-1) * dd))
    # Diagonal row factors cancel in the first two traces and in D^-1 dd.
    row_err = max(abs(tu - trace(mp.diag(KU) * diff[0] * hu**(-1))),
                  abs(td - trace(mp.diag(KD) * diff[1] * hd**(-1))),
                  abs(rg - trace((U.H * U) * (hd**(-1) * diff[1]))))
    verify(max(eu, ed) < mp.mpf("1e-18") and row_err < mp.mpf("1e-38"), "Yukawa derivatives")
    # Single-row replacement by the Serre derivative gives a weight-14
    # cusp form, hence zero. Verify all six diagonal identities independently.
    diag_err = max(abs(m[i, i] - exact*k[i]/12)
                   for m, k in ((mu, KU), (md, KD)) for i in range(3))
    cu = du - 1j/p.y * mp.diag(KU) * U
    cd = dd - 1j/p.y * mp.diag(KD) * D
    connected = trace(mp.diag(KU)*cu*U**(-1)) + trace(mp.diag(KD)*cd*D**(-1))
    connected_rg = trace((U.H * U) * (D**(-1) * cd))
    expected = (1j * mp.pi / 6 * (E_ser(2, p.tau) - 6/(mp.pi*p.y))
                * sum(k*k for k in KU + KD))
    verify(max(diag_err, abs(connected-expected)) < mp.mpf("1e-17"), "Serre derivative")
    return tu, td, rg, eu, ed, row_err, diag_err, connected, connected_rg


def loop_proxies(p, r):
    """The two single-insertion estimates of Section 6.2, not a soft spectrum."""
    coarse = soft_traces(p, mp.mpf("1e-12"))
    fine = soft_traces(p, mp.mpf("1e-15"))
    tu, td, rg, eu, ed, row_err, diag_err, connected, connected_rg = fine
    drift = max(abs(v / w - 1) for v, w in zip(coarse[:3], (tu, td, rg)))
    verify(drift < mp.mpf("1e-20") and max(eu, ed) < mp.mpf("1e-26"),
           "trace stability or logarithmic determinant derivative")
    # Use the same physical Yukawas across threshold illustrations by fixing
    # the two reduced scales.  The definition of alpha_W then involves sqrt(Y).
    rm = 2 * r.Re_f3 * r.Ft / r.tree
    split = abs(r.Ft / p.y)**2
    alpha_s = mp.mpf("0.04")
    log_ratio = 32
    e1 = alpha_s / (3 * mp.pi) * split * abs(mp.im(rm * (tu + td)))
    e2 = alpha_s / (3 * mp.pi) * log_ratio / (16 * mp.pi**2) * abs(mp.im(rm * rg))
    # Sensitivity check at fixed |M_3|. Replace the gluino phase by the
    # aligned phase in Eq. (2) and use the metric connection in the trilinear.
    # The universal trilinear then gives only a real trace in each contraction.
    aligned = -2 * r.Re_f3 * r.Ft / abs(r.tree)
    split_aligned = alpha_s / (3 * mp.pi) * split * abs(mp.im(aligned * connected))
    rg_aligned = (alpha_s / (3 * mp.pi) * log_ratio / (16 * mp.pi**2)
                  * abs(mp.im(aligned * connected_rg)))
    verify(diag_err < mp.mpf("1e-24") and split_aligned < mp.mpf("1e-28"),
           "aligned weighted-trace cancellation")
    return {
        **r.coeffs.record(), "Re_S": RE_S, "Re_f3": float(r.Re_f3),
        "alpha_s": float(alpha_s), "log_scale_ratio": log_ratio,
        "h": 1e-15, "h_check": 1e-12, "trace_max_rel_change": float(drift),
        "jacobi_rel_err_u": float(eu), "jacobi_rel_err_d": float(ed),
        "max_abs_row_cancellation_error": float(row_err),
        "wtr_u": parts(tu), "wtr_d": parts(td), "rg_tr_Qspace": parts(rg),
        "Ft_over_M3_tree": parts(rm), "abs_Ft_over_M3": float(abs(rm)),
        "dm2_over_m32sq_per_k": float(split),
        "est_1loop_nondeg_weight": float(e1), "est_2loop_RG_YuDagYu": float(e2),
        "connection_check": {
            "convention": "phase aligned, magnitude of M3 held fixed to its tree value",
            "max_abs_diagonal_Serre_error": float(diag_err),
            "sum_squared_row_weights": sum(k*k for k in KU + KD),
            "r_parallel": parts(aligned), "weighted_trace_sum": parts(connected),
            "rg_trace": parts(connected_rg),
            "split_insertion_abs_residual": float(split_aligned),
            "rg_insertion_abs": float(rg_aligned),
        },
    }


def radiation(p):
    check_guards()
    rows = [threshold_at_benchmark(p, b) for b in (0, SCAN_BH, 12, -36)]
    compare = mp.mpc("-0.286", "1.096")
    comparison = [sugra_F_and_M3(compare, RE_S, threshold(b, K_Y=48)).record()
                  for b in (0, SCAN_BH)]
    scan = []
    c = threshold(SCAN_BH)
    for twice_t in range(2, 12):
        t = mp.mpc("0.25", mp.mpf(twice_t) / 2)
        r = sugra_F_and_M3(t, RE_S, c)
        scan.append({**r.record(), "Im_tau": float(t.imag),
                     "abs_q": float(mp.exp(-2 * mp.pi * t.imag)),
                     "eps_N16": float(mp.exp(-mp.pi * t.imag / 8)),
                     "dm2_over_m32sq_per_k": float(abs(r.Ft / r.y)**2)})
    r = sugra_F_and_M3(p.tau, RE_S, c)
    loops = loop_proxies(p, r)
    e4, e6 = E_ser(4, p.tau), E_ser(6, p.tau)
    gm = p.y**12 * e4**3 * mp.conj(e6**2)
    bounded = e4**3 * mp.conj(e6**2) / (abs(e4)**6 + abs(e6)**4)
    verify(abs(bounded) <= mp.mpf("0.5"), "bounded GM term")
    print(f"    b={SCAN_BH}: tree={float(3*mp.arg(-r.tree)):+.6e}, "
          f"tau-only={float(3*mp.arg(-r.partial)):+.6e}, both={float(3*mp.arg(-r.kl)):+.2e}")
    print(f"    insertion estimates: {loops['est_1loop_nondeg_weight']:.5e}, "
          f"{loops['est_2loop_RG_YuDagYu']:.5e}")
    correction = loops["connection_check"]
    print(f"    with metric connection and aligned phase: "
          f"split residual={correction['split_insertion_abs_residual']:.2e}, "
          f"RG={correction['rg_insertion_abs']:.5e}")
    return {
        "Re_S": RE_S, "constant_in_f": 0,
        "angle_convention": "radians. KL_tau_only = earlier truncated formula, KL_both_F includes K_S.",
        "sugra_tau_bf_ReS2": rows,
        "comparison_KY48": {"tau": parts(compare), "rows": comparison},
        "cusp_Re_tau": 0.25,
        "cusp_decoupling_Bh_m12_dGS_m15_B3_12": scan,
        "loop_Ftau_Bh_m12_dGS_m15_B3_12": loops,
        "giudice_masiero_tau_bf": {
            "y12_E4_3_E6bar_2_abs": float(abs(gm)),
            "y12_E4_3_E6bar_2_arg_rad": float(mp.arg(gm)),
            "minus3_arg_f_GM_rad": float(-3 * mp.arg(gm)),
            "minus3_arg_1_plus_f_GM_rad": float(-3 * mp.arg(1 + gm)),
            "bounded_abs": float(abs(bounded)),
            "bounded_minus3_arg_1_plus_f_rad": float(-3 * mp.arg(1 + bounded)),
        },
    }


def compute():
    mp.mp.dps = 50
    out = {}

    # ------------------------------------------------------------------
    # PART 1: Theorem 1 finite integer check for 0 <= K <= 24
    # ------------------------------------------------------------------
    dim1_eta_only = []
    for K in range(0, 25):
        for n in range(0, 12):
            sols = [
                (a, b, c)
                for a in range(K // 4 + 1)
                for b in range((K - 4 * a) // 6 + 1)
                if (c := K - 4 * a - 6 * b) >= 0 and (c % 12 == n)
            ]
            if len(sols) == 1 and sols[0] == (0, 0, K):
                dim1_eta_only.append((K, n))
    assert dim1_eta_only == [(K, K) for K in range(12)]
    out["theorem1_check"] = {"range_K": [0, 24], "exact_eta_only_pairs": dim1_eta_only}
    print("[1] Theorem 1 check passed: unique pure-eta spaces in 0<=K<=24 are precisely (K, K) for 0<=K<=11.")

    # ------------------------------------------------------------------
    # PART 2: Symbolic proofs (A_4 2212.13336, A_4 2306.05730, SL(2,Z) 2505.20395, S'_4 new model)
    # ------------------------------------------------------------------
    Y1s, Y2s, Y3s, gs = sp.symbols("Y1 Y2 Y3 g")
    def red_A4(expr):
        p = sp.Poly(sp.expand(expr), Y2s)
        res = 0
        for (deg,), c in p.terms():
            q, r = divmod(deg, 2)
            res += c * (-2 * Y1s * Y3s) ** q * Y2s ** r
        return sp.expand(res)

    s6_1 = Y1s ** 2 + 2 * Y2s * Y3s
    s6_2 = Y3s ** 2 + 2 * Y1s * Y2s
    Y4s = [Y1s ** 2 - Y2s * Y3s, Y3s ** 2 - Y1s * Y2s, Y2s ** 2 - Y1s * Y3s]
    Y6s = [s6_1 * Y1s, s6_1 * Y2s, s6_1 * Y3s]
    Y6ps = [s6_2 * Y3s, s6_2 * Y1s, s6_2 * Y2s]
    M2212 = sp.Matrix([
        [Y6s[0] + gs * Y6ps[0], Y6s[2] + gs * Y6ps[2], Y6s[1] + gs * Y6ps[1]],
        [Y4s[1], Y4s[0], Y4s[2]],
        [Y3s, Y2s, Y1s],
    ])
    M2306 = sp.Matrix([
        [gs * Y6s[2] + Y6ps[2], gs * Y6s[1] + Y6ps[1], gs * Y6s[0] + Y6ps[0]],
        [Y4s[2], Y4s[1], Y4s[0]],
        [Y3s, Y2s, Y1s],
    ])
    M1905 = sp.Matrix([[Y1s, Y3s, Y2s], [Y2s, Y1s, Y3s], [Y3s, Y2s, Y1s]])
    e6_A4 = Y1s**3 + Y2s**3 + Y3s**3 - 3*Y1s*Y2s*Y3s
    assert sp.expand(M1905.det() - e6_A4) == 0
    assert red_A4(M2212.det() - s6_1 ** 3) == 0
    assert red_A4(M2306.det() + s6_2 ** 3) == 0

    E4s, E6s = sp.symbols("E4 E6")
    M2505 = sp.Matrix([
        [E4s, E6s, E4s ** 2],
        [E6s, E4s ** 2, E4s * E6s],
        [E4s ** 2, E4s * E6s, (441 * E4s ** 3 + 250 * E6s ** 2) / 691],
    ])
    assert sp.expand(M2505.det() + sp.Rational(250, 691) * (E4s ** 3 - E6s ** 2) ** 2) == 0

    # Check the constant tensor, determinant character and CP convention.
    # On S and T, chi_3 = i. Thus rho_9 = -i rho_0 on each generator.
    a, b = sp.Rational(1, 2), 1/sp.sqrt(2)
    P = sp.Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
    S0 = -sp.I*sp.Matrix([[a, b, a], [b, 0, -b], [a, -b, a]])
    T0 = sp.diag(1, sp.I, -1)
    assert S0**2 == (S0*T0)**3 == -sp.eye(3)
    for gen in (S0, T0):
        Q = -sp.I * gen
        assert Q.det() == 1 and Q.T * P * Q == P
        assert gen.conjugate() * gen == sp.eye(3)
        for n, m in ((9, 0), (6, 3), (0, 9)):
            assert sp.I**(n//3) * Q.T * P * (sp.I**(m//3)*gen) == P

    # Section 5. The polynomial basis and the numerical basis share the
    # same definitions. The row-space test constructs all allowed vectors
    # independently from generator equations over the rationals.
    x, w, z, b1, b2, g1, g2 = sp.symbols("x w z b1 b2 g1 g2")
    f = triplet_polynomials(x, w, z)
    h, e4, e6 = f["Y3_1h"], f["E4"], f["E6"]

    def reduced(expr):
        # Remainder after w^2 = 2 x z
        return sp.rem(sp.expand(expr), w**2 - 2*x*z, w)

    half = sp.Rational(1, 2)
    rot = {x: (x + z)*half + w/sp.sqrt(2), w: (x - z)/sp.sqrt(2),
           z: (x + z)*half - w/sp.sqrt(2)}
    shift = {x: x, w: sp.I*w, z: -z}
    for form, Sphase, Tphase in ((e4, 1, 1), (e6, -1, 1), (h, 1, sp.I)):
        # The common -i in rho_0(S) is factored out here.
        assert reduced(form.subs(rot, simultaneous=True) - Sphase*form) == 0
        assert reduced(form.subs(shift, simultaneous=True) - Tphase*form) == 0

    def row(name):
        return sp.Matrix([prow(f[name])])

    def detrows(*rows):
        return sp.Matrix.vstack(*rows).det()

    up = (row("Y1_3hp"), b1*row("Y5_a") + b2*row("Y5_b"), row("Y6p"))
    down = (row("Y2_3"), row("Y4_3"), g1*row("Y6_a") + g2*row("Y6_b"))
    d_u, d_d = detrows(*up), detrows(*down)
    d_cmp = detrows(row("Y1_3hp"), row("Y2_3"), g1*row("Y6_a") + g2*row("Y6_b"))
    assert reduced(d_u + sp.Rational(9, 10)*b2*h**4) == 0
    assert reduced(d_d + sp.Rational(9, 2)*g2*h**4) == 0
    assert reduced(d_cmp + half*g2*h*e6) == 0
    assert (2*sp.sqrt(2))**4 * sp.Rational(-9, 10) == sp.Rational(-288, 5)
    assert (2*sp.sqrt(2))**4 * sp.Rational(-9, 2) == -288

    # Section 6.2. D_k = 6/(pi i) d/dtau - k E2 is a graded derivation.
    # D_1 X = 5 V_3 by the (3,0) row space and the first constant term.
    def serre(expr):
        return sum(5*c*sp.diff(expr, v) for c, v in zip(f["Y3_3hp"], (x, w, z)))

    assert reduced(serre(w**2 - 2*x*z)) == 0
    assert reduced(serre(e4) + 4*e6) == reduced(serre(e6) + 6*e4**2) == 0
    for sector in (up, down):
        for i in range(3):
            changed = list(sector)
            changed[i] = sector[i].applyfunc(serre)
            assert reduced(detrows(*changed)) == 0

    t = row_spaces.t
    f = triplet_polynomials(sp.Integer(1), sp.sqrt(2)*t, t**2)
    out["row_spaces"] = row_spaces.certificate({
        (1, 0): [f["Y1_3hp"]], (2, 9): [f["Y2_3"]],
        (3, 0): [f["Y3_3hp"]], (3, 6): [f["Y3_3h"]], (4, 9): [f["Y4_3"]],
        (5, 0): [f["Y5_a"], f["Y5_b"]], (6, 3): [f["Y6p"]],
        (6, 9): [f["Y6_a"], f["Y6_b"]],
    })
    print("[2] Polynomial determinants and exact row spaces checked.")

    # ------------------------------------------------------------------
    # PART 3: High-precision numerical audit of published models
    # ------------------------------------------------------------------
    audit = {}
    # 1905.13421
    tau_1905 = mp.mpc("-0.038", "1.05")
    y1, y2, y3 = A4_Y2(tau_1905)
    det_1905_d = mp.det(mp.matrix([[y1, y3, y2], [y2, y1, y3], [y3, y2, y1]]))
    e6_1905 = E_ser(6, tau_1905)
    audit["1905.13421"] = {
        "tau": [float(mp.re(tau_1905)), float(mp.im(tau_1905))],
        "det_Yd_over_E6_err": float(abs(det_1905_d / e6_1905 - 1)),
        "arg_det_Yd_rad": float(mp.arg(det_1905_d)),
        "arg_det_Yd_deg": float(mp.arg(det_1905_d) * 180 / mp.pi),
    }

    # 2212.13336 (Table 2: real g_d=-1.94, g_u=17.83)
    omega = mp.exp(2j * mp.pi / 3)
    tau_2212 = omega + mp.mpc("0.03188", "0.02151")
    dd_2212 = mp.det(A4_PT_mat(tau_2212, mp.mpf("-1.94"), "2212"))
    du_2212 = mp.det(A4_PT_mat(tau_2212, mp.mpf("17.83"), "2212"))
    e4_2212 = E_ser(4, tau_2212)
    audit["2212.13336"] = {
        "tau": [float(mp.re(tau_2212)), float(mp.im(tau_2212))],
        "det_Yd_over_E4_3_err": float(abs(dd_2212 / e4_2212 ** 3 - 1)),
        "det_Yu_over_E4_3_err": float(abs(du_2212 / e4_2212 ** 3 - 1)),
        "arg_det_YuYd_rad": float(mp.arg(dd_2212 * du_2212)),
        "arg_det_YuYd_deg": float(mp.arg(dd_2212 * du_2212) * 180 / mp.pi),
    }

    # 2306.05730 (Table 2: real g_d=-0.70, g_u=-11.8)
    tau_2306 = mp.mpc("-0.493", "2.459")
    dd_2306 = mp.det(A4_PT_mat(tau_2306, mp.mpf("-0.70"), "2306"))
    du_2306 = mp.det(A4_PT_mat(tau_2306, mp.mpf("-11.8"), "2306"))
    e24_2306 = eta(tau_2306) ** 24
    # CKM observables from the rounded inputs of Table 2
    y_t2 = 2 * mp.im(tau_2306)
    Md_2306 = mp.diag([1, mp.mpf("3.33") / y_t2, mp.mpf("0.98") / y_t2 ** 2]) * A4_PT_mat(tau_2306, mp.mpf("-0.70"), "2306")
    Mu_2306 = mp.diag([1, mp.mpf("2.43") / y_t2, mp.mpf("1.07") / y_t2 ** 2]) * A4_PT_mat(tau_2306, mp.mpf("-11.8"), "2306")
    _, _, V23, J23, _ = svd_ckm_mp(Mu_2306, Md_2306)
    audit["2306.05730_Table2"] = {
        "tau": [float(mp.re(tau_2306)), float(mp.im(tau_2306))],
        "det_Yd_over_pos1728eta24_err": float(abs(dd_2306 / (1728 * e24_2306) - 1)),
        "det_Yu_over_pos1728eta24_err": float(abs(du_2306 / (1728 * e24_2306) - 1)),
        "Vus": float(abs(V23[0, 1])),
        "Vcb": float(abs(V23[1, 2])),
        "Vub": float(abs(V23[0, 2])),
        "J_CP": float(J23),
    }

    # 2505.20395 (best-fit tau = -0.286 + 1.096i)
    tau_2505 = mp.mpc("-0.286", "1.096")
    e4_2505, e6_2505 = E_ser(4, tau_2505), E_ser(6, tau_2505)
    M_2505_num = mp.matrix([
        [e4_2505, e6_2505, e4_2505 ** 2],
        [e6_2505, e4_2505 ** 2, e4_2505 * e6_2505],
        [e4_2505 ** 2, e4_2505 * e6_2505, (441 * e4_2505 ** 3 + 250 * e6_2505 ** 2) / 691],
    ])
    exact_2505 = -mp.mpf(250) * (1728 ** 2) / 691 * eta(tau_2505) ** 48
    audit["2505.20395"] = {
        "tau": [float(mp.re(tau_2505)), float(mp.im(tau_2505))],
        "det_over_exact_Delta2_err": float(abs(mp.det(M_2505_num) / exact_2505 - 1)),
    }

    # 2606.25027 H2 and H5
    tau_2606 = mp.mpc("0.21", "1.37")
    H2, H5 = Y_2606_H2_H5(tau_2606, M=30)
    e12_2606 = eta(tau_2606) ** 12
    audit["2606.25027"] = {
        "tau_test": [0.21, 1.37],
        "det_H2_over_32eta12_err": float(abs(mp.det(H2) / (32 * e12_2606) - 1)),
        "det_H5_over_32eta12_err": float(abs(mp.det(H5) / (32 * e12_2606) - 1)),
    }

    # 2006.10722 Model VII/VIII down sector: row 0 = Y^(1)_{3hat'}, row 1 = Y^(2)_3, row 2 = Y^(6)_{3,a,b}
    tau_2006 = mp.mpc("0.0617", "1.5127")
    F_2006 = forms_S4p(tau_2006)
    e6_eta6 = F_2006["E6"] * eta(tau_2006) ** 6
    M2006_d1 = mp.matrix([prow(F_2006["Y1_3hp"]), prow(F_2006["Y2_3"]), prow(F_2006["Y6_a"])])
    M2006_d2 = mp.matrix([prow(F_2006["Y1_3hp"]), prow(F_2006["Y2_3"]), prow(F_2006["Y6_b"])])
    r2006_1 = mp.det(M2006_d1) / e6_eta6
    r2006_2 = mp.det(M2006_d2) / e6_eta6
    # Test the same normalization at a second tau.
    tau_2006b = mp.mpc("-0.31", "1.95")
    F_2006b = forms_S4p(tau_2006b)
    e6_eta6b = F_2006b["E6"] * eta(tau_2006b) ** 6
    r2006_1b = mp.det(mp.matrix([prow(F_2006b["Y1_3hp"]), prow(F_2006b["Y2_3"]), prow(F_2006b["Y6_a"])])) / e6_eta6b
    r2006_2b = mp.det(mp.matrix([prow(F_2006b["Y1_3hp"]), prow(F_2006b["Y2_3"]), prow(F_2006b["Y6_b"])])) / e6_eta6b
    audit["2006.10722_VII_VIII_Md"] = {
        "tau_VIII": [0.0617, 1.5127],
        "det_d1_over_E6eta6": float(mp.re(r2006_1)),
        "det_d2_over_neg_sqrt2_E6eta6_err": float(abs(r2006_2 / (-mp.sqrt(2)) - 1)),
        "constancy_err_1": float(abs(r2006_1 - r2006_1b)),
        "constancy_err_2": float(abs(r2006_2 - r2006_2b)),
        "arg_E6_at_tau_VIII_rad": float(mp.arg(F_2006["E6"])),
        "arg_E6eta6_at_tau_VIII_rad": float(mp.arg(e6_eta6)),
    }
    # Leading powers of |q|^(1/N). Include the common power of H3.
    cusp = [
        (8, (3, 1, 0)), (16, (6, 2, 0)), (16, (5, 2, 1)),
        (16, (7, 1, 0)), (16, (5, 3, 0)),
    ]
    verify(all(2*sum(powers) == N for N, powers in cusp), "cusp orders")
    audit["2606.25027"]["levels_and_powers_H1_to_H5"] = cusp
    for model, result in audit.items():
        for key, val in result.items():
            if "_err" in key:
                verify(val < 1e-40, f"{model} {key}")
    verify(max(abs(r2006_1), abs(r2006_1b)) < mp.mpf("1e-40"), "repeated row")
    out["published_model_audit"] = audit
    print("[3] Published model audit passed (all 6 models).")

    p = benchmark()
    tau_bf = p.tau
    # Numerical modular transformations of the ten displayed triplets.
    s2 = mp.sqrt(2)
    rhoS = -1j * mp.matrix([[mp.mpf("0.5"), 1 / s2, mp.mpf("0.5")], [1 / s2, 0, -1 / s2], [mp.mpf("0.5"), -1 / s2, mp.mpf("0.5")]])
    rhoT = mp.diag([1, 1j, -1])
    Fa, FT, FS = forms_S4p(tau_bf), forms_S4p(tau_bf + 1), forms_S4p(-1 / tau_bf)
    x, w, z = y1_S4p(tau_bf)
    scalars = {
        "E4_rel_err": abs(Fa["E4"] / E_ser(4, tau_bf) - 1),
        "E6_rel_err": abs(Fa["E6"] / E_ser(6, tau_bf) - 1),
        "h_rel_err": abs(Fa["Y3_1h"] / (2*s2*eta(tau_bf)**6) - 1),
        "quadratic_abs_err": abs(w**2 - 2*x*z),
    }
    verify(max(scalars.values()) < mp.mpf("1e-40"), "level-4 scalar identities")
    max_mod_err = mp.mpf(0)
    for name, k, nt in [
        ("Y1_3hp", 1, 0), ("Y2_3", 2, 9), ("Y3_3hp", 3, 0), ("Y3_3h", 3, 6),
        ("Y4_3", 4, 9), ("Y5_a", 5, 0), ("Y5_b", 5, 0), ("Y6p", 6, 3), ("Y6_a", 6, 9), ("Y6_b", 6, 9),
    ]:
        va, vT, vS = mp.matrix(Fa[name]), mp.matrix(FT[name]), mp.matrix(FS[name])
        eT = max(abs(z) for z in (vT - mp.exp(1j * mp.pi * nt / 6) * rhoT * va))
        eS = max(abs(z) for z in (vS - (tau_bf ** k) * ((-1j) ** nt) * rhoS * va))
        max_mod_err = max(max_mod_err, eT, eS)

    out["S4p_benchmark"] = check_fit(p, max_mod_err)
    out["S4p_benchmark"]["scalar_tests"] = {key: float(val) for key, val in scalars.items()}
    print(f"[4] Canonical fit: chi^2={float(p.chi2):.6e}, J={float(p.J):.7e}, "
          f"delta={float(p.delta):.6f} deg, physical determinant error={float(p.phys_err):.2e}")
    out["convergence_reference"] = {"dps": 100, "N_terms": 300}
    out["convergence_table"] = convergence()
    print("[5] Precision and product-cutoff checks passed.")

    out["full_SM_anomaly_embedding"] = anomaly_embedding()
    print("[6] Continuous and finite anomalies checked for the stated spectrum.")

    out["radiative_and_UV_audit"] = radiation(p)
    print("[7] Threshold, cusp, soft-term and Higgs checks passed.")

    return out


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O to run the symbolic checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify stored JSON without replacing it")
    parser.add_argument("--refit", action="store_true", help="also check a local canonical refit")
    args = parser.parse_args()
    path = Path(__file__).resolve().with_name("results_data.json")
    data = compute()
    if args.refit:
        refit_check()
    serialized = json.dumps(data, indent=2, allow_nan=False) + "\n"
    if args.check:
        verify(json.loads(serialized) == json.loads(path.read_text()), "stored data differ")
        print("Recomputed results agree with results_data.json.")
    else:
        path.write_text(serialized)
        print("Wrote results_data.json.")


if __name__ == "__main__":
    main()
